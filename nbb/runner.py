"""Build a tool once, then run its run.sh under caps.

The `nbb baseline` command drives execution across tools x datasets.

Dataset contracts every bench builds on:

- Plain dataset (the default): the dataset dir holds the bench run_inputs;
  the tool runs once as `bash tools/<tool>/run.sh <run_inputs...> <out> <threads>`
  and score_run(dataset_dir, out_path, private_dir, wall_s) scores the one
  output file <workdir>/<out_name>.

- Collection dataset (`items = true` in its bench.toml [datasets.X] table):
  the dataset dir holds one subdirectory per item, each holding the bench
  run_inputs.  The runner iterates items in sorted name order and runs the
  tool once per item into <workdir>/<item>/<out_name>, with the dataset's
  cap_s applied PER ITEM.  One Record aggregates the run: wall_s and cpu_s
  are summed over items, peak RSS and GPU peaks are the max over items, and
  all items run independently under the cap. Each terminal failure earns zero.
  score_run is called ONCE with out_path = the workdir root, i.e. the
  directory holding one <item>/<out_name> output per item, and the bench
  scorer walks the items itself.  A dev set with no top-level run_inputs
  but one subdirectory per item is detected as a collection automatically
  (dev sets have no [datasets] entry).

- Tracks (`tracks = [..]` on a tool + `tags = [..]` on a dataset + a
  bench-level [bench.tracks] table mapping track name -> accepted tags):
  every reference tool requires an explicit boolean gpu flag; read categories
  also require explicit tracks.
  Each accepted tag declares a separate read technology profile. Baseline
  planning skips datasets without an exact device/sequence/technology match
  with reason "no <device>/<sequence>/<technologies> profile". Read datasets
  require tags, including dev sets. Baseline and verify report configuration
  problems as SKIP rows; direct evaluation holds before execution. Direct
  evaluation requires every dataset to match before execution.
"""

import argparse
import contextlib
import dataclasses
import fcntl
import hashlib
import json
import os
import re
import shutil
import socket
import stat
import subprocess
import sys
import tempfile
from collections.abc import Iterable, Mapping
from datetime import UTC, datetime
from pathlib import Path

import tomllib

from . import (
    __version__,
    audit,
    builder_policy,
    capabilities,
    distribution,
    localenv,
    sandbox,
    score_worker,
    selfscore,
)
from .capabilities import normalize_capabilities, reference_capabilities
from .paths import (
    ROOT,
    data_dir,
    record_path,
    relative_text,
    results_dir,
    supalign_bundle,
    work_dir,
)
from .record import Record, make_id, save, validate
from .resources import (
    THREAD_ENV_VARS,
    Measurement,
    ResourceClass,
    parse_class_option,
    resolve_gpu_uuid,
    run_capped,
)
from .scoring import SCORING_VERSION

EVAL_OVERHEAD_S = 15 * 60  # copies, hashes and process starts around capped steps
BUILD_CAP_S = 1800  # 30 min
SCORE_CAP_S = 4 * 3600  # bounded output scoring under the class memory cap
MAX_RESULT_BYTES = 4 * 1024 * 1024  # includes full-dataset per-bin/genome details


def default_agent_env(root: Path = ROOT) -> Path:
    """Return the agent environment: NBB_AGENT_ENV, else the one of this host.

    CPU Slurm allocations use agent-cpu. GPU allocations use agent.
    """
    override = os.environ.get("NBB_AGENT_ENV")
    if override:
        return Path(override)
    cpu_allocation = False
    name = "agent-cpu" if cpu_allocation else "agent"
    return root / ".pixi" / "envs" / name


AGENT_ENV_DIR = default_agent_env()
# Per-run TMPDIR values must not split the host's timing lock.
# The per-user path needs no shared-permission configuration.
TIMING_LOCK = Path("/tmp") / f"nbb-timing-{os.getuid()}.lock"
if os.environ.get("SLURM_JOB_ID"):
    # Slurm assigns disjoint resources to jobs. Serialize phases within a job,
    # without blocking other allocations owned by this user on the same node.
    TIMING_LOCK = TIMING_LOCK.with_name(
        f"nbb-timing-{os.getuid()}-slurm-{os.environ['SLURM_JOB_ID']}.lock")


@contextlib.contextmanager
def exclusive_timing():
    """Hold the host's timing lock for one CPU-heavy phase.

    Several entrants can be mid-run at once, and that is the point: an
    agent spends most of its budget waiting on a model API, which costs
    this machine nothing. What must not overlap is the work that loads
    the cores -- the timed run, whose wall_s would otherwise record a
    neighbour's load, and the build, which compiles with -O3 and would
    contaminate someone else's timing just as thoroughly even though the
    build itself is not scored. One lock for the host, not per bench: a
    phylo run and an msa run contend for the same cores.

    Closing the file releases the flock, including on the way out of an
    exception, so no explicit unlock is needed and a crash cannot leave
    it held."""
    with open(TIMING_LOCK, "w") as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        yield



def _sha256(path: Path) -> str:
    """Hash a wrapper so a board can prove which settings produced a row."""
    with Path(path).open("rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def _wrapper_helper_digests(tool_dir: Path) -> dict[str, str]:
    """Bind the shared files referenced by the trusted wrapper and its local scripts."""
    names = {
        match
        for script in tool_dir.rglob("*.sh")
        for match in re.findall(
            r"nbb/wrappers/[\w.-]+", script.read_text(encoding="utf-8")
        )
    }
    return {name: _sha256(ROOT / name) for name in sorted(names)}


def _mapping_stage_times(log: Path) -> dict:
    """Read the mapper's final timing line from the host-owned diagnostic log."""
    if not log.is_file():
        return {}
    seconds = r"[0-9]+\.[0-9]+"
    optional = f"(unknown|{seconds})"
    pattern = (
        f"NBB_STAGE_TIMING index_wall_s={optional} "
        f"map_wall_s={optional} wall_s=({seconds})"
    )
    times = {}
    with log.open(encoding="utf-8", errors="replace") as stream:
        for line in stream:
            match = re.fullmatch(pattern, line.rstrip())
            if match:
                times = dict(
                    zip(
                        ("index_wall_s", "map_wall_s", "wall_s"),
                        (None if v == "unknown" else float(v) for v in match.groups()),
                        strict=True,
                    )
                )
    return times


def _registered_datasets(bench: str) -> dict:
    catalog = ROOT / "config/data-map.json"
    return json.loads(catalog.read_bytes())["datasets"].get(bench, {}) if catalog.is_file() else {}


def _manifest_sha256(components: dict) -> str:
    return hashlib.sha256(json.dumps(components, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def _input_manifest(directory: Path, run_inputs, settings: dict) -> dict:
    items = (p for p in directory.iterdir() if p.is_dir()) if settings.get("items") else [directory]
    names = (*run_inputs, *settings.get("sidecars", ()))
    files = {p for item in items for p in _dataset_ro_paths([item / name for name in names])}
    return {p.relative_to(directory.absolute()).as_posix(): _sha256(p) for p in sorted(files)}


def _dataset_components(bench, name, directory, private, manifest, registered):
    """Measure the installed public and evaluator bytes covered by the native dataset pin."""
    from . import datamap  # noqa: PLC0415  # avoid the CLI/runner import cycle

    key = "dev/" + directory.name if directory.parent.name == "dev" else name
    prefix = f"processed/{bench}/{key}/"
    truth_prefix = f"private/{bench}/{key}/"
    measured = {prefix + rel: [(directory / rel).stat().st_size, digest]
                for rel, digest in manifest.items()}
    registered_files = registered.get(key, {}).get("files")
    if registered_files:
        for rel in registered_files:
            if rel in measured:
                continue
            if rel.startswith(prefix):
                path = directory / rel[len(prefix):]
            elif rel.startswith(truth_prefix):
                path = private / rel[len(truth_prefix):]
            else:
                raise ValueError(f"unexpected dataset manifest path {rel!r}")
            measured[rel] = [path.stat().st_size, _sha256(path)]
        # Staged evaluators can be pinned by digest alone.
        for rel, (size, _) in registered_files.items():
            if size is None:
                datamap.validate_file_size(rel, size, registered[key]["source"])
                measured[rel][0] = None
    else:
        for path in sorted(private.rglob("*")) if private.is_dir() else ():
            if path.is_file():
                measured[truth_prefix + path.relative_to(private).as_posix()] = [path.stat().st_size, _sha256(path)]
    return measured


def _verified_operator_release(operator: Path, settings: dict) -> Path:
    """Resolve a named release and verify its pinned manifest and prepared files."""
    version = settings["preparation_version"]
    installed = operator.parent / "releases" / version
    root = installed if installed.is_dir() and operator.name != version else operator
    try:
        raw = (root / "manifest.json").read_bytes()
        verified = (
            hashlib.sha256(raw).hexdigest() == settings["operator_manifest_sha256"]
        )
        if verified:
            manifest = json.loads(raw)
            verified = (
                manifest["version"] == version
                and bool(manifest["files"])
                and all(
                    _sha256(root / entry["path"]) == entry["sha256"]
                    for entry in manifest["files"]
                )
            )
    except (OSError, ValueError, KeyError, TypeError) as error:
        raise SystemExit(
            f"operator error: unreadable prepared release {version}"
        ) from error
    if not verified:
        raise SystemExit(
            f"operator error: prepared release {version} differs from its pin"
        )
    return root


def _agent_runtime_environment(agent_env: Path) -> dict:
    """Describe the selected runtime without borrowing a different Pixi lock."""
    prefix = agent_env.resolve()
    lock = prefix.parent.parent.parent / "pixi.lock"
    managed = prefix.parent.name == "envs" and prefix.parent.parent.name == ".pixi"
    return {
        "name": prefix.name,
        "pixi_lock_sha256": _sha256(lock) if managed and lock.is_file() else None,
    }


# Index files that sit beside a BAM, CRAM or FASTA input and hold no truth.
INDEX_SUFFIXES = (".bai", ".csi", ".fai")


def warm_paths(inputs: list[Path]) -> list[Path]:
    """Return the inputs plus the files each manifest.tsv declares.

    The warm-cache pass reads these before timing starts, so read files named
    in a manifest are as warm as direct inputs and their page cache is not
    charged to the tool. Binning manifests include the BAMs and their indices.
    """
    paths = [Path(p).absolute() for p in inputs]
    return paths + sorted(_dataset_ro_paths(paths) - set(paths))


def _manifest_files(manifest: Path) -> list[str]:
    """Return the file names in the third column of a manifest.tsv, header skipped.

    The warm-cache pass and the sandbox binds read the same names, so a run
    warms exactly the declared files the tool may read.
    """
    names = []
    for row in manifest.read_text().splitlines()[1:]:
        fields = row.split("\t")
        if len(fields) >= 3:
            names += [raw for raw in fields[2].split(",") if raw]
    return names


def _dataset_ro_paths(inputs: list[Path]) -> set[Path]:
    """Return exact input files visible to an agent evaluation sandbox.

    Assembly and binning manifests name additional inputs relative to the
    manifest itself. Bind those declared files (and BAM indexes), plus the
    index beside each input, never the containing directory, which may also
    hold private truth or unrelated downloads.
    """
    binds = {Path(p).absolute() for p in inputs}

    def inside_bench(path: Path, dataset_dir: Path) -> bool:
        """Say whether a file, after its links, lies in the bench's own data.

        An index is derived from its input, so it may link only to data of the
        same bench (`processed/<bench>/*`): never to a download or to private
        data. The bench directory comes from the dataset's own path, not from
        where the dataset directory links to.
        """
        return path.resolve().is_relative_to(dataset_dir.absolute().parent.resolve())

    def avoids_private(path: Path, dataset_dir: Path) -> bool:
        """Say whether a declared input, after its links, avoids the private data.

        A manifest may link public inputs: a BAM of a sibling dataset or a
        download (`raw/downloads`). The private directory is
        `<data root>/private`, with the data root above the nearest `processed`
        directory of the dataset's own path.
        """
        target = path.resolve()
        if data := os.environ.get("NBB_DATA"):
            if target.is_relative_to((Path(data) / "private").resolve()):
                return False
        for ancestor in dataset_dir.absolute().parents:
            if ancestor.name == "processed":
                return not target.is_relative_to(
                    (ancestor.parent / "private").resolve()
                )
        return True

    for path in binds:
        if (not path.resolve().is_relative_to(path.parent.resolve())
                or not avoids_private(path, path.parent)):
            raise ValueError(f"direct input links outside its dataset: {path}")
    for path in map(Path, inputs):
        for suffix in INDEX_SUFFIXES:
            index = path.with_name(path.name + suffix)
            candidates = [index]
            if path.suffix == ".bam" and suffix in (".bai", ".csi"):
                candidates.append(path.with_suffix(suffix))
            binds.update(idx.absolute() for idx in candidates if idx.is_file() and inside_bench(idx, path.parent))

    def declared_path(manifest: Path, raw: str, *, index: bool = False) -> Path:
        rel = Path(raw)
        if rel.is_absolute() or ".." in rel.parts:
            raise ValueError(f"unsafe path {raw!r} in {manifest}")
        path = (manifest.parent / rel).absolute()
        if not path.is_file():
            raise FileNotFoundError(f"declared input missing: {path}")
        if index and not inside_bench(path, manifest.parent):
            raise ValueError(f"{raw!r} in {manifest} links outside the bench data")
        if not index and not avoids_private(path, manifest.parent):
            raise ValueError(f"{raw!r} in {manifest} links into private data")
        return path

    for manifest in map(Path, inputs):
        if manifest.name == "manifest.tsv":
            names = _manifest_files(manifest)
        elif manifest.name == "bams":
            names = (raw for raw in manifest.read_text().splitlines() if raw and raw != "-")
        else:
            continue
        for raw in names:
            declared = declared_path(manifest, raw)
            binds.add(declared)
            if declared.suffix.lower() == ".bam":
                for ext in (".bai", ".csi"):
                    for index in (raw + ext, str(Path(raw).with_suffix(ext))):
                        if (manifest.parent / index).is_file():
                            binds.add(declared_path(manifest, index, index=True))
    for variable in ("NBB_INTERNAL_DATA", "NBB_PHYLO_RAPID_PRIVATE"):
        value = os.environ.get(variable)
        if not value:
            continue
        operator = Path(value).resolve()
        for path in binds:
            if path.is_relative_to(operator / "processed"):
                relative = path.relative_to(operator / "processed")
                if len(relative.parts) < 3:
                    raise ValueError(f"invalid operator input: {path}")
                case_dir = (
                    operator / "processed" / relative.parts[0] / relative.parts[1]
                )
                if case_dir.resolve() != case_dir or not path.resolve().is_relative_to(
                    case_dir
                ):
                    raise ValueError(
                        f"operator input links outside its dataset: {path}"
                    )
            elif path.resolve().is_relative_to(operator):
                raise ValueError(f"public input links into operator data: {path}")
    return binds


def _neutral_input_binds(
    inputs: Iterable[Path], dataset_ro: Iterable[Path]
) -> dict[Path, str]:
    """Map host dataset input paths to neutral /nbb-inputs/... sandbox targets.

    Files from one dataset directory keep their relative layout under
    /nbb-inputs so manifest-relative reads, BAM indexes, and sidecars resolve
    identically without exposing host dataset IDs, sample names, or tiers.
    """
    abs_inputs = [Path(p).absolute() for p in inputs]
    ro_set = sorted({Path(p).absolute() for p in dataset_ro})
    if not ro_set:
        return {}
    parents = sorted({p.parent for p in abs_inputs})
    if len(parents) == 1:
        root = parents[0]
        return {
            path: f"{sandbox.SANDBOX_INPUT_ROOT}/{path.relative_to(root).as_posix()}"
            for path in ro_set
        }
    indexed = sorted(
        enumerate(parents), key=lambda item: len(item[1].parts), reverse=True
    )
    binds: dict[Path, str] = {}
    for path in ro_set:
        for idx, parent in indexed:
            if path.is_relative_to(parent):
                rel = path.relative_to(parent).as_posix()
                binds[path] = f"{sandbox.SANDBOX_INPUT_ROOT}/{idx}/{rel}"
                break
        else:
            raise ValueError(f"dataset input outside declared parents: {path}")
    return binds


def _rewrite_sandbox_arg(
    arg: str,
    ro_binds: Mapping[Path, str],
    cwd: Path,
    in_cwd: str,
) -> str:
    """Rewrite a host input or output path argument to its in-sandbox path."""
    if not arg or not Path(arg).is_absolute():
        return arg
    candidate = Path(arg).absolute()
    if candidate in ro_binds:
        return ro_binds[candidate]
    abs_cwd = cwd.absolute()
    if in_cwd != str(cwd):
        if candidate == abs_cwd:
            return in_cwd
        if candidate.is_relative_to(abs_cwd):
            return f"{in_cwd}/{candidate.relative_to(abs_cwd).as_posix()}"
    return arg


TRACE_PROTOCOLS = {
    "none": "bwrap-untraced",
    "audit-seccomp": "bwrap-strace-audit",
    "legacy-strace": "bwrap-strace-v1-calibration",
}


def _agent_wrap(tool_dir: Path, agent_env: Path, rc: ResourceClass):
    """Build an offline, empty-root command with host-owned evidence paths.

    Only builds may write the tool directory. Untraced runs mount no trace.
    Audit replays use a host tracer; calibration retains the v1 inner tracer.
    """
    def wrap(
        inner_cmd: list[str],
        cwd: Path,
        trace_path: Path,
        *,
        tool_writable: bool,
        ro_paths: Iterable[Path] = (),
        runtime_dir: Path | None = None,
        host_files: Iterable[Path] = (),
        extra_ro_binds: Mapping[Path, str] | None = None,
        trace_mode: str = "none",
        runtime_env: dict | None = None,
        sandbox_cwd: str | None = None,
        sandbox_runtime: str | None = None,
    ) -> list[str]:
        runtime = Path(runtime_dir) if runtime_dir else cwd / ".nbb-runtime"
        ro_binds = {
            Path(src).absolute(): str(dst)
            for src, dst in (extra_ro_binds or {}).items()
        }
        for host_path in (
            trace_path,
            *map(Path, host_files),
            *ro_binds,
        ):
            if any(
                Path(host_path).absolute().is_relative_to(Path(bound).absolute())
                for bound in (tool_dir, cwd, runtime)
            ):
                raise ValueError(
                    f"{host_path} is inside a directory the tool can write; "
                    "the host's files must live outside every bind of the sandbox"
                )
        if trace_mode not in TRACE_PROTOCOLS:
            raise ValueError(f"unknown trace mode {trace_mode!r}")
        if trace_mode != "none":
            trace_path.parent.mkdir(parents=True, exist_ok=True)
        home = runtime / "home"
        tmp = runtime / "tmp"
        cache = runtime / "cache"
        cuda_cache = runtime / "cuda"
        for path in (home, tmp, cache, cuda_cache):
            path.mkdir(parents=True, exist_ok=True)
        in_cwd = sandbox_cwd if (sandbox_cwd and cwd != tool_dir) else str(cwd)
        in_runtime = sandbox_runtime or str(runtime)
        reserved_roots = [
            Path(root)
            for root in (
                sandbox.SANDBOX_INPUT_ROOT
                if any(
                    target == sandbox.SANDBOX_INPUT_ROOT
                    or target.startswith(sandbox.SANDBOX_INPUT_ROOT + "/")
                    for target in ro_binds.values()
                )
                else None,
                sandbox_cwd if in_cwd == sandbox_cwd else None,
                sandbox_runtime,
            )
            if root
        ]
        if reserved_roots:
            host_mount_targets = [
                Path(tool_dir).absolute(),
                Path(agent_env).resolve(),
                *(
                    [Path(agent_env).absolute()]
                    if agent_env.absolute() != agent_env.resolve()
                    else []
                ),
                *(Path(ro).absolute() for ro in set(ro_paths) - {tool_dir, cwd}),
                *(
                    [Path(trace_path).absolute()]
                    if trace_mode == "legacy-strace"
                    else []
                ),
            ]
            for host_target in host_mount_targets:
                for root in reserved_roots:
                    if host_target.is_relative_to(root) or root.is_relative_to(
                        host_target
                    ):
                        raise ValueError(
                            f"host path {host_target} collides with reserved sandbox "
                            f"mount root {root}"
                        )
        in_home = f"{in_runtime}/home" if sandbox_runtime else str(home)
        in_cache = f"{in_runtime}/cache" if sandbox_runtime else str(cache)
        in_cuda = f"{in_runtime}/cuda" if sandbox_runtime else str(cuda_cache)
        argv = [
            *sandbox.sandbox_base(),
            # Keep Unix socket paths short and charge scratch to the run's disk.
            "--bind",
            str(tmp),
            "/tmp",
            "--ro-bind",
            str(agent_env),
            sandbox.SANDBOX_AGENT_ENV,
            "--ro-bind",
            str(agent_env.resolve()),
            str(agent_env.resolve()),
        ]
        if tool_writable:
            argv += sandbox.build_compiler_args(agent_env)
        for ro in sorted(set(ro_paths) - {tool_dir, cwd}):
            flag = "--dev-bind" if ro == Path("/dev/fuse") else "--ro-bind"
            argv += [flag, str(ro), str(ro)]
        for src, target in sorted(ro_binds.items(), key=lambda item: item[1]):
            argv += ["--ro-bind", str(src), target]
        if agent_env.absolute() != agent_env.resolve():
            argv += ["--ro-bind", str(agent_env.resolve()), str(agent_env.absolute())]
        bind_flag = "--bind" if tool_writable else "--ro-bind"
        argv += [bind_flag, str(tool_dir), str(tool_dir)]
        if cwd != tool_dir:
            argv += ["--bind", str(cwd), in_cwd]
        if sandbox_runtime or (
            not runtime.is_relative_to(cwd) and not runtime.is_relative_to(tool_dir)
        ):
            argv += ["--bind", str(runtime), in_runtime]

        env_vars = {v: str(rc.threads) for v in THREAD_ENV_VARS}
        env_vars["PYTHONHASHSEED"] = "0"
        env_vars["NBB_DEVICE"] = "gpu" if rc.gpu_model or rc.gpu_uuid else "cpu"
        if rc.gpu_model and not rc.gpu_uuid:
            rc.gpu_uuid = resolve_gpu_uuid(rc.gpu_model)
        argv += sandbox.gpu_bwrap_args(rc.gpu_uuid)
        argv += [
            "--setenv",
            "HOME",
            in_home,
            "--setenv",
            "TMPDIR",
            "/tmp",
            "--setenv",
            "XDG_CACHE_HOME",
            in_cache,
            "--setenv",
            "CUDA_CACHE_PATH",
            in_cuda,
            "--setenv",
            "LD_LIBRARY_PATH",
            "/opt/nbb-agent-env/lib",
            "--setenv",
            "PATH",
            f"{sandbox.SANDBOX_AGENT_ENV}/bin:/usr/bin:/bin",
        ]
        env_vars.update(runtime_env or {})
        for k, v in env_vars.items():
            argv += ["--setenv", k, v]
        argv += ["--chdir", in_cwd, "--"]
        effective_cmd = (
            [_rewrite_sandbox_arg(arg, ro_binds, cwd, in_cwd) for arg in inner_cmd]
            if (ro_binds or in_cwd != str(cwd))
            else list(inner_cmd)
        )
        if trace_mode == "legacy-strace":
            # Reproduce the original inner-tracer boundary for paired calibration.
            at = argv.index("--chdir")
            trace_path.touch(exist_ok=False)
            argv[at:at] = ["--bind", str(trace_path), str(trace_path)]
            return [
                *argv,
                "strace",
                "-f",
                "-e",
                "trace=execve",
                "-o",
                str(trace_path),
                *effective_cmd,
            ]
        if trace_mode == "audit-seccomp":
            # The host tracer owns its output. No payload mount exposes this file.
            return [
                "strace",
                "-f",
                "-y",
                "-s",
                "4096",
                "--seccomp-bpf",
                "-e",
                "trace=execve,execveat",
                "-o",
                str(trace_path),
                *argv,
                *effective_cmd,
            ]
        return [*argv, *effective_cmd]

    return wrap


def _require_seccomp_trace():
    try:
        probe = subprocess.run(
            ["strace", "-f", "-y", "-s", "4096", "--seccomp-bpf", "-e", "trace=execve,execveat",
             "-o", os.devnull, "--", "/usr/bin/true"],
            capture_output=True, text=True, timeout=10,
        )
    except (OSError, subprocess.TimeoutExpired) as error:
        raise SystemExit(f"host cannot run strace --seccomp-bpf: {error}") from error
    if probe.returncode or probe.stderr.strip():
        raise SystemExit(f"host cannot enforce strace --seccomp-bpf: {probe.stderr.strip()}")


def _store_trace(run_trace_tmp: Path, final_trace: Path) -> None:
    """Move the trace a sandboxed run wrote into the host's evidence directory.

    Only a regular file is moved. A missing trace and a trace the tool replaced
    with a link or special file are both recorded as a MISSING marker; the
    second also carries TRACE_TAMPERED, which audit_trace turns into a
    trace_tampered flag. A link is unlinked, never followed.
    """
    try:
        mode = os.lstat(run_trace_tmp).st_mode
    except FileNotFoundError:
        final_trace.write_text(
            f"{audit.TRACE_MISSING} no execve trace was found after the tool ran.\n"
        )
        return
    if stat.S_ISREG(mode):
        shutil.move(str(run_trace_tmp), str(final_trace))
        return
    if not stat.S_ISDIR(mode):
        run_trace_tmp.unlink()
    final_trace.write_text(
        f"{audit.TRACE_TAMPERED} the execve trace was not a regular file.\n"
    )


def _reference_envs_root(bench: str) -> Path:
    """Locate Pixi environments for a non-symmetric reference run."""
    if bench == "orthologs" and (override := os.environ.get("NBB_ORTHOLOGS_ENVS_ROOT")):
        return Path(override)
    return ROOT / ".pixi/envs"


def _deepgenefinder_runtime(env_name: str) -> Path | None:
    parent = localenv.get("NBB_DGF_RUNTIME")
    if not parent or not Path(parent).is_absolute():
        return None
    runtime = Path(parent).resolve() / env_name
    if runtime.is_symlink() or not (runtime / "models.sha256").is_file():
        return None
    return runtime


def _reference_runtime(  # noqa: C901, PLR0912  # The allowlist names each wrapper's mounts.
    bench_dir: Path, name: str, prefix: Path, *, tags: tuple[str, ...] | list[str] = ()
) -> tuple[set[Path], dict[str, str]]:
    """Trusted wrapper dependencies. Only selected dataset files are mounted separately."""
    paths = {ROOT / "bin", ROOT / "nbb", ROOT / ".pixi/envs/default", bench_dir / "tools"}
    env = {"PATH": f"{prefix}/bin:/usr/bin:/bin"}
    if bench_dir.name == "genecalling":
        if name in {"deepgenefinder", "deepgenefinder-gpu"}:
            runtime = _deepgenefinder_runtime(prefix.name)
            if runtime is None:
                raise ValueError("DeepGeneFinder runtime missing under NBB_DGF_RUNTIME")
            paths.add(runtime)
            env["NBB_DGF_RUNTIME"] = str(runtime)
        if "isolates" in tags:
            env["NBB_GENECALLING_MODE"] = "single"
        elif {"contigs", "short-fragments", "metagenome"}.intersection(tags):
            env["NBB_GENECALLING_MODE"] = "meta"
    if bench_dir.name == "orthologs":
        paths.update(bench_dir / filename for filename in ("infer.py", "arena_input.py", "cluster_workflow.py"))
        envs_root = _reference_envs_root(bench_dir.name)
        paths.update((envs_root, envs_root.resolve()))
        if override := os.environ.get("NBB_ORTHOLOGS_ENVS_ROOT"):
            env["NBB_ORTHOLOGS_ENVS_ROOT"] = override
    if name.startswith("supalign-") or name == "aries":
        bundle = supalign_bundle().resolve()
        paths.update((bundle, (bundle / "env").resolve()))
    if name == "veryfasttree-cuda":
        cuda_env = ROOT / ".pixi/envs/phylo-cuda"
        paths.update((cuda_env, cuda_env.resolve()))
    if name == "fasttree" and "SLURM_JOB_ID" in os.environ:
        env["SLURM_JOB_ID"] = os.environ["SLURM_JOB_ID"]
    if name == "deepvariant":
        paths.update(
            map(
                Path,
                (
                    "/etc/apptainer",
                    "/var/lib/apptainer",
                    "/dev/fuse",
                    "/sys/fs/cgroup",
                ),
            )
        )
    # Only the operator-selected runtime assets for this wrapper are visible.
    variables = {"deepvariant": ("NBB_DEEPVARIANT_SIF",),
                 "aries": ("NBB_ARIES_RUNTIME", "NBB_ARIES_MODEL", "NBB_SUPALIGN_BUNDLE")}
    for variable in variables.get(name, ()):
        if value := os.environ.get(variable):
            paths.add(Path(value))
            if variable == "NBB_ARIES_RUNTIME":
                paths.add((Path(value) / "env").resolve())
            env[variable] = value
    if name == "aries":
        env["NBB_LRC_CLUSTER"] = localenv.get("NBB_LRC_CLUSTER") or ""
        env["SLURM_STEP_ID"] = ""  # supplied by the numbered srun step
        env.update({key: value for key, value in os.environ.items() if key in
                    {"SLURM_JOB_ID", "SLURM_JOB_PARTITION", "SLURM_CLUSTER_NAME", "SLURM_JOB_GPUS", "SLURM_STEP_GPUS"}})
    if name.startswith("supalign-"):
        env["NBB_SUPALIGN_BUNDLE"] = str(supalign_bundle().resolve())
        if configured := os.environ.get("NBB_BWRAP"):
            selected = shutil.which(configured)
            mounted = ROOT / ".pixi/envs/default/bin/bwrap"
            if selected and mounted.is_file() and mounted.samefile(selected):
                env["NBB_BWRAP"] = str(mounted)
    return {path for path in paths if path.exists()}, env


def _write_minimal_nss(dest_dir: Path) -> dict[Path, str]:
    """Write neutral synthetic passwd/group files for Apptainer inside bwrap.

    Avoids mounting host /etc/passwd or querying host NSS/LDAP so DeepVariant
    resolves the current UID/GID cleanly on SSSD/LDAP clusters without exposing
    host usernames, GECOS metadata, or group names.
    """
    dest_dir.mkdir(parents=True, exist_ok=True)
    uid, gid = os.getuid(), os.getgid()
    passwd_lines = ["root:x:0:0:root:/root:/bin/sh"]
    if uid != 0:
        passwd_lines.append(f"benchmark:x:{uid}:{gid}::/tmp:/bin/sh")
    group_lines = ["root:x:0:"]
    if gid != 0:
        group_lines.append(f"benchmark:x:{gid}:")
    seen_gids = {0, gid}
    for extra_gid in sorted(set(os.getgroups()) - seen_gids):
        group_lines.append(f"g{extra_gid}:x:{extra_gid}:benchmark")
        seen_gids.add(extra_gid)
    if 65534 not in seen_gids:
        group_lines.append("nogroup:x:65534:")
    passwd_path = dest_dir / "passwd"
    group_path = dest_dir / "group"
    passwd_path.write_text("\n".join(passwd_lines) + "\n")
    group_path.write_text("\n".join(group_lines) + "\n")
    return {
        passwd_path: "/etc/passwd",
        group_path: "/etc/group",
    }


def run_tool(
    bench_dir: Path,
    tool_dir: Path,
    args: list[str],
    rc: ResourceClass,
    cap_s: int,
    workdir: Path,
    inputs: list[Path],
    agent_env: Path | None = None,
    trace_dir: Path | None = None,
    *,
    evidence_dir: Path,
    runtime_dir: Path | None = None,
    baseline_launcher: list[str] | None = None,
    trace_mode: str = "none",
    external_binary: Path | None = None,
    reference_runtime: tuple | None = None,
) -> Measurement:
    """Run `bash <tool_dir>/run.sh <args>` in workdir under rc's caps.

    Agent runs use an empty-root sandbox and write their execve trace outside
    both the read-only built tool and the writable output directory. The
    evaluator owns the one build for this attempt before calling here.

    evidence_dir holds everything the host writes or reads back after the tool
    ran: <tool>.stdout, .log, .meas.json, .inner.json, .gpu.csv and the final
    <tool>.execve. It must not be inside workdir or any other directory the
    tool can write, because a link planted at one of those names would
    redirect the host's write. runtime_dir is the tool's HOME and cache for a
    sandboxed run (default: under workdir).
    """
    if baseline_launcher and trace_mode != "none":
        raise ValueError("native ARIES launcher does not support traced replay")
    tool_dir, workdir, evidence_dir = Path(tool_dir), Path(workdir), Path(evidence_dir)
    tool = tool_dir.name
    workdir.mkdir(parents=True, exist_ok=True)
    evidence_dir.mkdir(parents=True, exist_ok=True)
    wrapper = tool_dir / "run.sh"
    log_prefix = evidence_dir / tool
    dataset_ro = _dataset_ro_paths(inputs)
    input_binds = _neutral_input_binds(inputs, dataset_ro)
    ro_paths: set[Path] = set()
    if baseline_launcher:
        wrapper = wrapper.resolve()
        cmd = [*baseline_launcher, str(wrapper), *map(str, args)]
        mounts = []
        mounts = []
        with exclusive_timing():
            m = run_capped(
                cmd, rc, cap_s, cwd=workdir, log_prefix=log_prefix, inputs=inputs
            )
        m.mounts = mounts
        return m

    if agent_env is None:
        agent_env = ROOT / ".pixi/envs/default"
        reference_runtime = _reference_runtime(Path(bench_dir), tool, agent_env)
    wrap = _agent_wrap(tool_dir, agent_env, rc)
    cmd = ["bash", str(wrapper), *map(str, args)]
    final_trace = evidence_dir / f"{tool}.execve"
    if reference_runtime:
        ro_paths.update(reference_runtime[0])
    runtime_env = dict(reference_runtime[1]) if reference_runtime else {}
    if external_binary:
        ro_paths.add(external_binary)
        if tool == "supalign-cpu":
            runtime_env["LD_LIBRARY_PATH"] = ""
            cmd = [str(external_binary), str(args[0]), str(args[1]), "--threads", str(args[2])]
        elif tool == "warptree":
            cmd = [str(external_binary), "-s", str(args[0]), "-o", str(args[1]), "-T", str(args[2])]
    extra_ro_binds = dict(input_binds)
    if reference_runtime and tool == "deepvariant":
        extra_ro_binds.update(_write_minimal_nss(evidence_dir / "nss"))
    trace_dir = Path(trace_dir or evidence_dir)
    run_trace_tmp = trace_dir / f"{hashlib.sha256(str(workdir).encode()).hexdigest()[:16]}.execve"
    cmd = wrap(
        cmd,
        workdir,
        run_trace_tmp,
        tool_writable=False,
        ro_paths=ro_paths,
        runtime_dir=runtime_dir,
        host_files=[log_prefix, final_trace],
        extra_ro_binds=extra_ro_binds or None,
        trace_mode=trace_mode,
        runtime_env=runtime_env,
        sandbox_cwd=sandbox.SANDBOX_WORK_ROOT,
        sandbox_runtime=sandbox.SANDBOX_RUNTIME_ROOT,
    )
    if reference_runtime and tool in {
        "megahit",
        "metaspades",
        "metaspades-assembly-only",
        "quickbin",
        "gatk",
        "winnowmap",
    }:
        # Read the ancestors inside the capped step before bwrap creates its
        # cgroup namespace. Pass just the measured number into the clean env.
        index = cmd.index(sandbox.bwrap_path())
        cmd.remove("--clearenv")
        cmd[index : index + 1] = [
            "bash",
            "-ec",
            (
                'limit=$(bash "$1"); shift; '
                'exec "$0" --clearenv --setenv NBB_HOST_MEMORY_BYTES "$limit" "$@"'
            ),
            cmd[index],
            str(ROOT / "nbb/wrappers/memory-bytes.sh"),
        ]
    with exclusive_timing():
        m = run_capped(
            cmd,
            rc,
            cap_s,
            cwd=workdir,
            log_prefix=log_prefix,
            inputs=inputs,
        )
    if trace_mode != "none":
        _store_trace(run_trace_tmp, final_trace)
    m.mounts = sandbox.mount_inventory(cmd)
    return m


def has_run_inputs(d: Path, run_inputs) -> bool:
    """True when d holds the bench run_inputs, either directly (plain
    dataset) or as a collection: at least one subdirectory, every
    subdirectory holding all run_inputs (one item each)."""
    d = Path(d)
    if all((d / i).is_file() for i in run_inputs):
        return True
    if not d.is_dir():
        return False
    subs = [s for s in d.iterdir() if s.is_dir()]
    return bool(subs) and all((s / i).is_file() for s in subs for i in run_inputs)


def run_items(
    bench_dir: Path,
    tool_dir: Path,
    dataset_dir: Path,
    workdir: Path,
    run_inputs,
    out_name: str,
    rc: ResourceClass,
    cap_s: int,
    agent_env: Path | None = None,
    trace_dir: Path | None = None,
    *,
    evidence_dir: Path,
    runtime_dir: Path | None = None,
    baseline_launcher: list[str] | None = None,
    trace_mode: str = "none",
    external_binary: Path | None = None,
    reference_runtime: tuple | None = None,
    item_runs: dict,
    allow_uncapped: bool,
) -> tuple[Measurement, str | None]:
    """Run the tool on every item in a collection dataset.

    Each subdirectory of dataset_dir runs in sorted name order into
    <workdir>/<item>/<out_name>, cap_s per item.  Returns one aggregate
    Measurement (wall_s/cpu_s summed, peak RSS and GPU peaks maxed, status
    ok if any item succeeded, otherwise from the first failed item).
    Record each item's exit state so the scorer can use the full collection
    denominator. The caller stages completed outputs for the worker.
    Each item's logs and trace go to
    <evidence_dir>/<item>/, its HOME to <runtime_dir>/<item>/ (both outside
    workdir).
    """
    dataset_dir, workdir = Path(dataset_dir), Path(workdir)
    items = sorted(p for p in dataset_dir.iterdir() if p.is_dir())
    if not items:
        raise SystemExit(f"{dataset_dir}: items = true but no item subdirectories")
    for item in items:  # stale outputs must not mask a crash, later items included
        (workdir / item.name / out_name).unlink(missing_ok=True)
    wall = cpu = payload_wall = 0.0
    mounts = {}
    rss = 0
    utils, vrams = [], []
    status, reason, rc_code = "ok", None, 0
    kill_evidence = None
    started = gpu_info = None
    capped = True
    accounting = []
    case_status_counts = {}
    for item in items:
        ins = [item / i for i in run_inputs]
        out = workdir / item.name / out_name
        m = run_tool(
            bench_dir,
            tool_dir,
            [*ins, out, rc.threads],
            rc,
            cap_s,
            workdir / item.name,
            inputs=ins,
            agent_env=agent_env,
            trace_dir=trace_dir,
            evidence_dir=evidence_dir / item.name,
            runtime_dir=runtime_dir / item.name if runtime_dir else None,
            baseline_launcher=baseline_launcher,
            trace_mode=trace_mode, external_binary=external_binary, reference_runtime=reference_runtime,
        )
        if not (m.mem_capped or allow_uncapped):
            raise SystemExit(
                f"item {item.name} executed WITHOUT the memory cap; the record is not saved"
            )
        wall += m.wall_s
        item_wall = m.payload_wall_s
        if payload_wall is not None:
            payload_wall = payload_wall + item_wall if isinstance(item_wall, (int, float)) and item_wall > 0 else None
        mounts[item.name] = m.mounts
        cpu += m.cpu_s
        rss = max(rss, m.peak_rss_bytes)
        if m.gpu_util_mean is not None:
            utils.append(m.gpu_util_mean)
        if m.gpu_mem_peak_mb is not None:
            vrams.append(m.gpu_mem_peak_mb)
        started = started or m.started
        gpu_info = gpu_info or m.gpu_info
        capped = capped and m.mem_capped
        case_status_counts[m.status] = case_status_counts.get(m.status, 0) + 1
        if m.accounting:
            accounting.append({"item": item.name, **m.accounting})
        item_runs[item.name] = {"status": m.status, "wall_s": m.payload_wall_s, "cap_s": cap_s}
        if m.status != "ok":
            if status == "ok":
                status, rc_code, kill_evidence = m.status, m.rc, m.kill_evidence
                reason = f"item {item.name}: {m.status}"
    if case_status_counts.get("ok"):
        status, rc_code, reason, kill_evidence = "ok", 0, None, None
    return Measurement(
        wall_s=wall,
        mounts=mounts,
        cpu_s=cpu,
        peak_rss_bytes=rss,
        status=status,
        rc=rc_code,
        gpu_util_mean=round(sum(utils) / len(utils), 1) if utils else None,
        gpu_mem_peak_mb=max(vrams) if vrams else None,
        cores=m.cores,
        started=started,
        ended=m.ended,
        mem_capped=capped,
        gpu_info=gpu_info,
        kill_evidence=kill_evidence,
        accounting={
            "scope": "collection",
            "payload_wall_s": payload_wall,
            "items": accounting,
            "case_status_counts": case_status_counts,
        },
    ), reason


# ------------------------------------------------------------------ baseline

DEV_CAP_S = 900   # dev-kit sets are tiny; anything longer is a hang
DEV_TIER = "easy"
CUDA_BIN = "bin/VeryFastTree-cuda"


def baseline_policy_exclusion(bench: str, tool: str, dataset: str) -> str | None:
    """Return why a configured baseline pair must not be launched."""
    if (bench == "phylo" and tool == "iqtree-fast"
            and dataset in {"rnasim-10k", "sm500-aa", "sm500-pmsf"}):
        return "dataset exceeds IQ-TREE fast-search policy limits"
    return None


def _tool_versions(env: str) -> dict:
    """Package name -> version, from one `pixi list -e <env>` parse."""
    out = subprocess.run(
        ["pixi", "list", "--frozen", "--no-install", "-e", env],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    pkgs = {}
    for line in out.splitlines()[1:]:
        parts = line.split()
        if len(parts) >= 2:
            pkgs[parts[0]] = parts[1]
    return pkgs


def _version_for(tool: str, package: str, pkgs: dict):
    version = pkgs.get(package)
    if tool == "veryfasttree-cuda" and version:
        version += "-source"  # built from source by workflow/00_build_tools.sh
    return version


def _tool_stamp(
    tool: str, tool_cfg: dict, env_name: str, packages: dict[str, dict]
) -> tuple[str, str | None]:
    """Return the pixi environment and the version stamp of one established tool.

    `env` in `[tools.<name>]` names the environment the tool runs in (default:
    the bench's); `version` is a literal for a tool that no environment holds,
    such as a container image or a pinned source build, and wins over the
    version of its conda package. `packages` caches `pixi list` per environment.
    """
    tool_env = tool_cfg.get("env", env_name)
    if tool_env not in packages:
        packages[tool_env] = _tool_versions(tool_env)
    version = tool_cfg.get("version") or _version_for(
        tool, tool_cfg.get("package", tool), packages[tool_env]
    )
    return tool_env, version


def dataset_score_cap_s(dcfg: dict) -> int:
    """Return the scorer wall-time limit for one dataset config."""
    value = dcfg.get("score_cap_s")
    if value is None:
        return SCORE_CAP_S
    if type(value) is not int or value <= 0:
        raise ValueError(
            f"dataset score_cap_s must be a positive integer, got {value!r}"
        )
    return value


def assembly_eval_allocation_time(
    bench: str, name: str, dataset: dict, policy_timeout_s: int | None = None
) -> str | None:
    """Budget both builds, the public dev check, the dataset and their scorers."""
    if bench != "assembly" or name not in {
        "medium-short", "synthetic-500-short", "synthetic-1000-short",
    }:
        return None
    run_s = max(dataset["cap_s"], policy_timeout_s or 0)
    return eval_allocation_time(dataset, run_s, dev_items=1)


def eval_allocation_time(dataset: dict, run_s: int, *, dev_items: int) -> str:
    """Reserve both builds, public preflight, total inference, scoring and staging."""
    dev_s = BUILD_CAP_S + dev_items * DEV_CAP_S + SCORE_CAP_S
    total = dev_s + BUILD_CAP_S + run_s + dataset_score_cap_s(dataset) + EVAL_OVERHEAD_S
    hours, remainder = divmod(total, 3600)
    minutes, seconds = divmod(remainder, 60)
    return f"{hours:02d}:{minutes:02d}:{seconds:02d}"


def _worker_metrics(
    m: Measurement,
    result: Path,
    rc: ResourceClass,
    log: Path,
    score_cap_s: int = SCORE_CAP_S,
) -> dict:
    """Return a tool verdict or stop before persisting an evaluator failure."""
    reason = f"the scorer produced no result (status={m.status} rc={m.rc}); see {record_path(log)}"
    if m.status == "oom":
        reason = (
            f"the scorer exceeded the class memory cap ({rc.mem_gb:g} GiB); "
            "the output is too large to score"
        )
    elif m.status == "timeout":
        reason = f"the scorer exceeded {score_cap_s} s"
    elif m.status == "ok" and _result_size(result) > MAX_RESULT_BYTES:
        reason = "the scorer result is too large"
    elif m.status == "ok":
        try:
            metrics = json.loads(result.read_text())
        except (OSError, ValueError):
            metrics = None
        if isinstance(metrics, dict) and "host_error" in metrics:
            # The worker found a host without its evaluator data: not the tool's fault.
            raise SystemExit(f"{metrics['host_error']}; the record is not saved")
        if isinstance(metrics, dict) and type(metrics.get("failed")) is bool:
            return metrics
    raise SystemExit(f"{reason}; the record is not saved")


def _result_size(path: Path) -> int:
    """Return the size of a regular result file, 0 when there is none.

    A link or special file is reported as too large to read, so the host never
    follows it.
    """
    try:
        info = os.lstat(path)
    except OSError:
        return 0
    return info.st_size if stat.S_ISREG(info.st_mode) else MAX_RESULT_BYTES + 1


def scoring_settings(root, bench):
    """Read Tier 1 settings from the active checkout once per evaluation."""
    path = root / "config/policy.yaml"
    if not path.is_file():
        return {}
    try:
        from .leaderboard_policy import load_checkout_policy
    except ModuleNotFoundError as error:
        # Category environments use the standard-library reader whose equality
        # with the validated policy is checked by load_policy.
        if error.name not in {"yaml", "pydantic"}:
            raise
        entries = selfscore.read_evaluation_settings(path)
    else:
        policy = load_checkout_policy(root)
        entries = [row.model_dump() for row in policy.evaluation_settings or []]
    return {
        (row["dataset"], row["host"], row.get("gpu") or None): (
            row["threads"],
            row["mem_gb"],
        )
        for row in entries
        if row["bench"] == bench
    }


def scoring_class(settings, dataset, dcfg, rc):
    memory = dcfg.get("mem_gb") or rc.mem_gb
    if memory is not None and rc.mem_gb is not None:
        memory = min(memory, rc.mem_gb)
    host = selfscore.budget_host(rc.host, rc.gpu_model)
    threads, memory = settings.get((dataset, host, rc.gpu_model), (rc.threads, memory))
    return ResourceClass(threads, memory, None, None, rc.host)


def _scorer_cap_problems(
    cpu_class: ResourceClass, *, allow_uncapped: bool
) -> list[str]:
    """Return why the scorer cannot run under the class's memory cap."""
    if cpu_class.mem_gb is None:
        return ["the class has no memory cap"]
    return [] if allow_uncapped else cpu_class.check()


def score_capped(  # noqa: PLR0913  # score_run's four inputs plus the class and evidence home
    bench_dir: Path,
    dataset_dir: Path,
    out_path: Path,
    private_dir: Path,
    wall_s: float,
    *,
    rc: ResourceClass,
    evidence_dir: Path,
    scan_root: Path | None = None,
    allow_uncapped: bool = False,
    score_cap_s: int = SCORE_CAP_S,
) -> tuple[dict, Measurement]:
    """Score tool output in a worker under time and rc's memory caps.

    A scorer reads the output into memory. Run in the harness process, a tool
    that writes a huge output could exhaust the host outside the payload cap,
    so the worker (nbb.score_worker) runs through run_capped with the evaluator's
    memory cap and cores, CPU only. With scan_root the worker first walks that
    run directory for links and special files, so a tool that fills it with
    millions of entries costs the worker's memory, not the host's. Its spec,
    result and logs live in evidence_dir/scoring, which no sandbox binds and
    no tool's own log names can reach. Scoring is untimed, so the caller must
    not hold the timing lock.

    run_capped falls back to uncapped execution when the host cannot enforce
    the cap, so the cap is checked first. Without an enforceable, finite one
    no worker starts: that is a host problem, not a tool failure, so the
    evaluation stops and saves no record. A scorer that runs out of memory or
    time under the cap leaves the evaluation pending.

    With allow_uncapped (only `nbb check --unenforced` sets it) a host that
    cannot enforce the cap still scores, and the worker's measurement says
    mem_capped=False. A class that sets no memory cap at all stays refused.

    Returns the metrics and the worker's measurement.

    Raises:
        SystemExit: The host cannot cap the scorer's memory.
    """
    cpu_class = dataclasses.replace(rc, gpu_model=None, gpu_uuid=None)
    problems = _scorer_cap_problems(cpu_class, allow_uncapped=allow_uncapped)
    if problems:
        raise SystemExit(
            "the scorer cannot run under a memory cap on this host: "
            + "; ".join(problems)
            + "; the record is not saved"
        )
    scoring = Path(evidence_dir) / "scoring"
    scoring.mkdir(parents=True, exist_ok=True)
    prefix = scoring / "score"
    spec_path = scoring / "score.spec.json"
    result = scoring / "score.result.json"
    result.unlink(missing_ok=True)
    spec = {
        "bench_dir": str(bench_dir),
        "dataset_dir": str(dataset_dir),
        "out_path": str(out_path),
        "private_dir": str(private_dir),
        "wall_s": wall_s,
        "result": str(result),
    }
    if scan_root is not None:
        spec["scan_root"] = str(scan_root)
    spec_path.write_text(json.dumps(spec, indent=2) + '\n', encoding='utf-8')
    if type(score_cap_s) is not int or score_cap_s <= 0:
        raise ValueError(f"score_cap_s must be a positive integer, got {score_cap_s!r}")
    m = run_capped(
        [sys.executable, "-m", "nbb.score_worker", str(spec_path)],
        cpu_class,
        score_cap_s,
        cwd=scoring,
        log_prefix=prefix,
    )
    return _worker_metrics(m, result, rc, Path(f"{prefix}.log"), score_cap_s), m


def select_datasets(args: argparse.Namespace, config: dict) -> list:
    """(name, dataset_dir, private_dir, cap_s, tier, dcfg) per dataset
    selected by args, dcfg the bench.toml [datasets.X] table (tags, items).
    Both dirs resolve under the $NBB_DATA-aware data root: dataset_dir
    is <data>/processed/<bench>/<name> and private_dir is
    <data>/private/<bench>/<name> (dev sets under dev/<name>); benches whose
    truth ships with the dataset ignore private_dir.  Dev sets have no
    [datasets] entry: dcfg is {} (untagged), or {"items": True} when the dev
    dir is a collection (run_inputs in item subdirectories, not top-level)."""
    run_inputs = config["bench"]["run_inputs"]
    source_bench = config["bench"].get("source_bench", args.bench)
    private_root = data_dir(bench=source_bench) / "private" / source_bench
    tier = getattr(args, "tier", None)
    dev = getattr(args, "dataset_dir", None) or (
        config["bench"]["dev_set"] if tier == "dev" else None)
    if dev:
        d = data_dir(bench=source_bench) / "processed" / source_bench / "dev" / dev
        if not has_run_inputs(d, run_inputs):
            raise SystemExit(
                f"no dev set at {d}: fetch the data (nbb fetch {args.bench}) or link "
                "an existing copy under data/processed/<bench>/")
        dcfg = {} if all((d / i).is_file() for i in run_inputs) else {"items": True}
        # A dev set has no [datasets] entry, so its tags come from
        # [bench].dev_tags; without them a long-read tool would be handed
        # short-read input and crash instead of skipping.
        dev_tags = config["bench"].get("dev_tags")
        if dev_tags:
            dcfg = {**dcfg, "tags": dev_tags}
        if config["bench"].get("dev_type"):
            dcfg["type"] = config["bench"]["dev_type"]
        return [(f"dev-{dev}", d, private_root / "dev" / dev, DEV_CAP_S, DEV_TIER,
                 dcfg)]
    if getattr(args, "datasets", None):
        names = [n.strip() for n in args.datasets.split(",") if n.strip()]
    elif tier:
        names = [
            n
            for n, d in config["datasets"].items()
            if d.get("tier") == tier
            and (
                d.get("distribution") not in {"internal", "hold"}
                or distribution.operator_root(args.bench)
            )
        ]
        if not names:
            raise SystemExit(f"no datasets with tier {tier!r} in bench.toml")
    else:
        names = [
            n
            for n, d in config["datasets"].items()
            if d.get("tier") not in ("holdout", "diagnostic")
            and (
                d.get("distribution") not in {"internal", "hold"}
                or distribution.operator_root(args.bench)
            )
        ]
    sets = []
    for name in names:
        d = config["datasets"].get(name)
        if args.bench == "phylo" and name not in config["bench"]["dataset_weights"]:
            raise SystemExit(f"{name!r} belongs to a retired phylogeny panel")
        if d is None:
            raise SystemExit(f"dataset {name!r} not in bench.toml")
        if (
            d.get("distribution") == "internal"
            and distribution.operator_root(args.bench) is None
            and distribution.local_cases(
                config, [name], distribution.recipe_for(args.bench)
            )
            and distribution.rebuilt_cases(
                data_dir(bench=args.bench), args.bench, [name]
            )
        ):
            root, source = data_dir(bench=args.bench), args.bench
        elif d.get("distribution") in {"internal", "hold"}:
            operator = distribution.operator_root(args.bench)
            if operator is None:
                message = "operator data require NBB_INTERNAL_DATA"
                if args.bench == "phylo":
                    message += " (or NBB_PHYLO_RAPID_PRIVATE)"
                raise SystemExit(message)
            root, source = operator, args.bench
            if args.bench == "phylo" and d.get("operator_manifest_sha256"):
                root = _verified_operator_release(operator, d)
        else:
            source = d.get("source_bench", args.bench)
            root = data_dir(bench=source)
        base = root / "processed" / source / name
        private = root / "private" / source / name
        sets.append((name, base, private, int(d["cap_s"]), d["tier"], d))
    return sets


# Phylo keeps its truth tree inside the dataset: truth/ holds files, or true.nwk is one.
SHIPPED_TRUTH_DIR = "truth"
SHIPPED_TRUTH_FILE = "true.nwk"


def _relative_flags(flags: list[dict] | None) -> list[dict] | None:
    """Return audit flags with the work-root prefix removed from their text.

    A flag's evidence, and a campaign's `transcript_path`, may name a path.
    """
    if flags is None:
        return None
    return [
        {k: relative_text(v) if isinstance(v, str) else v for k, v in flag.items()}
        for flag in flags
    ]


def _holds_a_file(root: Path) -> bool:
    """Say whether root is a file, or a directory with a file at any depth.

    The walk stops at the first file and lists nothing in full. A symlink to a
    file counts, a broken one does not, and a directory is walked once.
    """
    if root.is_file():
        return True
    pending, seen = [root], set()
    while pending:
        directory = pending.pop()
        try:
            info = directory.stat()
            if (info.st_dev, info.st_ino) in seen:
                continue
            seen.add((info.st_dev, info.st_ino))
            with os.scandir(directory) as entries:
                for entry in entries:
                    if entry.is_file():
                        return True
                    if entry.is_dir():
                        pending.append(Path(entry.path))
        except OSError:
            continue
    return False


def has_truth(dataset_dir: Path, private_dir: Path) -> bool:
    """Say whether this host holds the truth of a dataset.

    Five benches keep it in private_dir, the evaluator data that `nbb fetch`
    installs; phylo ships it inside the dataset (SHIPPED_TRUTH_DIR and
    SHIPPED_TRUTH_FILE). Either way some file must be there: an empty
    directory, or a directory of empty directories, is not truth. The check
    runs before the tool does and finds a host without the evaluator data. A
    partial install is found later by the score worker, which knows the file
    its scorer opens, or not at all.
    """
    dataset_dir = Path(dataset_dir)
    return (
        _holds_a_file(Path(private_dir))
        or _holds_a_file(dataset_dir / SHIPPED_TRUTH_DIR)
        or (dataset_dir / SHIPPED_TRUTH_FILE).is_file()
    )


def evaluate_tool(  # noqa: C901, PLR0912, PLR0913, PLR0915  # the existing evaluator flow; allow_uncapped is one more switch
    bench: str,
    tool_dir: Path | None,
    meta: dict,
    datasets: list,
    rc: ResourceClass,
    *,
    runs_dir: Path,
    host: str,
    replicates: int = 1,
    replicate: int | None = None,
    assigned_replicates: str | None = None,
    trace_mode: str | None = None,
    allow_uncapped: bool = False,
    release_client: object | None = None,
) -> list[dict]:
    """Evaluate a tool across datasets and save one Record per run.

    Runs tool_dir's run.sh (and build.sh) across `datasets` ((name,
    dataset_dir, private_dir, cap_s, tier, dcfg) tuples, as returned by
    select_datasets), scores each with the bench's scorer, saves one Record per
    (dataset, replicate) under runs_dir, and returns one
    {tool, dataset, status, metric_key, metric, wall, peak_gb, version, reason} row
    per run. The one generic evaluator run_baseline (kind sota) and
    `nbb agent` (kind agent) both call; the caller has already resolved
    which of `datasets` this tool is entered for.

    meta: {"kind": "sota"|"agent",
           "tool": {"name", "version", "loc", "language"} (sha256 and cmd
                    are computed here, from tool_dir/run.sh),
           "agent": the Record.agent block, required when kind == "agent",
           "transcript_flags": optional, pre-scanned nbb.audit flags}.

    kind == "agent" snapshots tool_dir before building it, then evaluates
    that private copy offline in the agent toolchain sandbox. Development
    and hidden evaluation can therefore reuse one source identity without
    sharing generated artifacts. Audit findings remain review flags; they
    do not change the run status.

    allow_uncapped is for `nbb check --unenforced` alone: a build, run or scorer
    that ran without the memory cap no longer stops the evaluation, and the
    record's execution says mem_capped=False. Evaluations for the results store
    leave it False.

    Raises:
        SystemExit: The host cannot run or score the evaluation: no truth data,
            no memory cap, no agent environment. It saves no record for the
            dataset it stops at.
    """
    _ = release_client
    trace_mode = trace_mode if trace_mode is not None else meta.get("trace_mode", "none")
    if trace_mode not in TRACE_PROTOCOLS:
        raise ValueError(f"unknown trace mode {trace_mode!r}")
    if trace_mode == "audit-seccomp":
        _require_seccomp_trace()
    if type(replicates) is not int or replicates < 1 or (replicate is not None and
            (type(replicate) is not int or replicate < 1 or replicates != 1)):
        raise ValueError("specify a positive repeat count or a single positive replicate")
    repeats = [replicate] if replicate is not None else list(range(1, replicates + 1))
    roster = assigned_replicates if assigned_replicates is not None else meta.get("assigned_replicates")
    assigned = [int(r) for r in roster.split(",")] if isinstance(roster, str) else list(repeats if roster is None else roster)
    if any(type(r) is not int or r < 1 for r in assigned) or len(set(assigned)) != len(assigned) or not set(repeats) <= set(assigned):
        raise ValueError("invalid assigned replicate numbers")
    agent = meta.get("agent") or {}
    if meta["kind"] == "agent" and builder_policy.retired_builder(agent):
        raise SystemExit(builder_policy.RETIRED_REASON)
    external = (
        agent.get("mode") == "external"
        and agent.get("provenance") == "self-reported"
        and isinstance(agent.get("submission_descriptor"), str)
    )
    official = meta["kind"] == "agent" and not agent.get("self_check") and not external
    if agent.get("self_check") and Path(runs_dir).resolve().is_relative_to(
        results_dir()
    ):
        raise RuntimeError("local self-check cannot write official results")
    released_attempt = None
    if official:
        raise RuntimeError(
            "official evaluations run on the reference host; use `nbb check` locally"
        )
    if tool_dir is None:
        raise RuntimeError("a local tool source is required for this scope")
    bench_dir = ROOT / "benches" / bench
    config = selfscore.reference_config(bench_dir / "bench.toml")
    profiles = capabilities.resolve_profiles(bench, Path(tool_dir), meta, config, ROOT)
    capabilities.require_plan(profiles, bench, datasets, rc)
    capabilities.check_manifests(bench, config, datasets)
    if bench == "phylo":
        from .phylo_rapid import (  # noqa: PLC0415  # Only phylo environments install DendroPy.
            summarize_studies,
            validate_inputs,
        )

        try:
            for _, dataset_dir, private_dir, _, _, settings in datasets:
                validate_inputs(dataset_dir, private_dir, tuple(settings.get("sidecars", ())))
        except (ValueError, OSError, TypeError, KeyError) as error:
            raise SystemExit(
                "operator error: invalid rapid evaluator inputs; no record saved"
            ) from error
    check_inputs = score_worker.load_input_check(bench_dir)
    for name, dataset_dir, private_dir, *_ in datasets:
        # A host without the truth cannot score; that is not the tool's failure.
        if not has_truth(dataset_dir, private_dir):
            raise SystemExit(
                f"no truth for {name} on this host ({private_dir} is missing or "
                f"empty): run nbb fetch {bench}; no record is saved"
            )
        if check_inputs is not None:
            try:
                check_inputs(dataset_dir, private_dir)
            except (OSError, ValueError, TypeError, AttributeError) as error:
                raise SystemExit(
                    f"operator error: incomplete evaluator for {name}: {error}; "
                    "no record is saved"
                ) from error
    run_inputs = config["bench"]["run_inputs"]
    out_name = config["bench"]["out_name"]
    primary = config["bench"]["primary_metric"]
    policy_settings = scoring_settings(ROOT, bench)

    kind, tool = meta["kind"], meta["tool"]
    declared = None
    if "capabilities" in tool:
        declared = normalize_capabilities(tool["capabilities"], bench)
    elif kind == "sota":
        declared = reference_capabilities(
            bench,
            config.get("tools", {}).get(tool["name"], {}).get("tracks"),
            config["bench"].get("tracks", {}),
        )
    tool_cfg = config.get("tools", {}).get(tool["name"], {})
    named_external = kind == "sota" and tool["name"] in {"supalign-cpu", "warptree"}
    symmetric = (kind == "agent" or named_external or tool_cfg.get("sandbox") == "symmetric"
                 or meta.get("sandbox") == "symmetric" or tool.get("sandbox") == "symmetric"
                 or (not (rc.gpu_model or rc.gpu_uuid) and any(
                     source.get("external") is True or source.get("entry_kind") == "external"
                     for source in (tool_cfg, meta, tool))))
    symmetric_env = ROOT / ".pixi/envs/agent" if named_external and tool["name"] == "warptree" else AGENT_ENV_DIR
    if symmetric:
        runtime_environment = _agent_runtime_environment(symmetric_env)
    else:
        runtime_environment = {
            "name": meta.get("environment", config["bench"]["env"]),
            "pixi_lock_sha256": _sha256(ROOT / "pixi.lock"),
        }
    source_tool_dir = Path(tool_dir)
    baseline_launcher = None
    agent_env = static_flags = None
    rel_script = f"tools/{source_tool_dir.name}/run.sh"
    if symmetric:
        if not symmetric_env.is_dir():
            raise SystemExit(f"agent env missing: {symmetric_env}")
        agent_env = symmetric_env
        rel_script = "run.sh"

    cls = {"threads": rc.threads, "mem_gb": rc.mem_gb, "gpu": rc.gpu_model, "host": rc.host}
    class_label = "".join(c if c.isalnum() or c in "._-" else "-" for c in rc.id())
    tool_label = "".join(c if c.isalnum() or c in "._-" else "-" for c in tool["name"])
    attempt_parent = work_dir() / ("agent" if kind == "agent" else "baseline")
    attempt_parent.mkdir(parents=True, exist_ok=True)
    attempt_dir = released_attempt or Path(
        tempfile.mkdtemp(
            prefix=f"{tool_label}-{class_label}-attempt-", dir=attempt_parent
        )
    )
    attempt_id = attempt_dir.name.rsplit("-attempt-", 1)[1]
    trace_dir = attempt_dir / "traces"

    eval_tool_dir = source_tool_dir
    if symmetric and not named_external:
        snapshot_parent = attempt_dir / "source"
        if not official:
            snapshot_parent.mkdir()
        eval_tool_dir = (
            source_tool_dir if official else snapshot_parent / source_tool_dir.name
        )
        # Hash, scan and copy one stable source snapshot without overlapping
        # any timed benchmark or build on this host.
        with exclusive_timing():
            source_artifact_sha256 = audit.artifact_sha256(source_tool_dir)
            pass
            wrapper_sha256 = _sha256(source_tool_dir / "run.sh")
            static_flags = audit.audit_tool(source_tool_dir, config["bench"])
            if not official:
                sandbox.safe_copy_tool(source_tool_dir, eval_tool_dir)
            copied_profiles = capabilities.resolve_profiles(
                bench, eval_tool_dir, meta, config, ROOT
            )
            if copied_profiles != profiles:
                raise capabilities.ConfigurationHoldError(
                    "copied source execution profiles differ from admitted profiles"
                )
            capabilities.require_plan(copied_profiles, bench, datasets, rc)
    else:
        source_artifact_sha256 = audit.artifact_sha256(source_tool_dir)
        wrapper_sha256 = _sha256(source_tool_dir / "run.sh")

    helper_digests = _wrapper_helper_digests(source_tool_dir) if kind == "sota" else {}
    reference_provenance = {}
    if helper_digests:
        components = {
            "artifact_sha256": source_artifact_sha256,
            "helpers": helper_digests,
        }
        reference_provenance = {
            "wrapper_helper_sha256": helper_digests,
            "reference_workflow_sha256": hashlib.sha256(
                json.dumps(components, sort_keys=True, separators=(",", ":")).encode()
            ).hexdigest(),
        }
    registered = _registered_datasets(bench)
    dataset_evidence = {}
    for name, directory, private, _, _, dcfg in datasets:
        manifest = _input_manifest(directory, run_inputs, dcfg)
        measured = _dataset_components(
            bench, name, directory, private, manifest, registered
        )
        dataset_evidence[name] = (
            manifest,
            _manifest_sha256(manifest),
            _manifest_sha256(measured),
        )
    if expected := meta.get("completion_identity"):
        current = {
            "wrapper": wrapper_sha256,
            "artifact": source_artifact_sha256,
            "scorer": config["bench"].get("scoring_version", SCORING_VERSION),
            "dataset manifest": dataset_evidence[datasets[0][0]][2],
            "timing protocol": TRACE_PROTOCOLS[trace_mode],
        }
        for field, value in current.items():
            if field == "wrapper":
                matches = _extension_wrapper_matches(
                    bench, tool["name"], expected[field], value
                )
            elif field == "artifact":
                matches = _extension_artifact_matches(
                    bench, tool["name"], expected[field], value
                )
            else:
                matches = value == expected[field]
            if not matches:
                raise SystemExit(
                    f"strict {field} differs from completion; run matching Tier 1 first"
                )

    build = eval_tool_dir / "build.sh"
    build_prefix = attempt_dir / "build" / f"{eval_tool_dir.name}.build"
    build_trace = Path(str(build_prefix) + ".execve")
    build_status = "not-needed"
    build_measurement = None
    build_cwd = eval_tool_dir
    build_mounts, build_env = set(), {}
    if named_external:
        # Run even version probes inside bwrap. Writable staging is per attempt.
        build_cwd = attempt_dir / "external-build"
        build_cwd.mkdir()
        if tool["name"] == "warptree":
            build_env["NBB_WORK"] = str(build_cwd)
            build_mounts = {ROOT / ".pixi/envs/agent"}
            archive_name = "warptree-807bd399.tar"
            build_mounts.update(path for parent in ("artifacts", "bin")
                                if (path := ROOT / parent / "sources" / archive_name).is_file())
        else:
            bundle = supalign_bundle().resolve()
            build_env.update(NBB_SUPALIGN_BUNDLE=str(bundle), LD_LIBRARY_PATH="")
            build_mounts = {source_tool_dir.parent / "supalign-run.sh", ROOT / ".pixi/envs/default",
                            ROOT / "nbb", bundle, (bundle / "env").resolve()}
    record_exclusion = meta.get("record_policy_excluded", False)
    if not record_exclusion and (baseline_launcher or build.is_file()):
        build_cmd = [*baseline_launcher, "verify"] if baseline_launcher else ["bash", str(build)]
        if agent_env:
            wrap = _agent_wrap(eval_tool_dir, agent_env, rc)
            build_trace_tmp = trace_dir / "build.execve"
            build_cmd = wrap(
                build_cmd,
                build_cwd,
                build_trace_tmp,
                tool_writable=not named_external,
                ro_paths=build_mounts, runtime_env=build_env,
                runtime_dir=attempt_dir / "runtime" / "build",
                host_files=[build_prefix, build_trace],
                trace_mode=trace_mode,
            )
        with exclusive_timing():
            build_measurement = run_capped(
                build_cmd, rc, BUILD_CAP_S, cwd=build_cwd,
                log_prefix=build_prefix)
        if not (build_measurement.mem_capped or allow_uncapped):
            raise SystemExit(
                f"{tool['name']} build.sh executed WITHOUT the memory cap; "
                "the evaluation is not saved")
        build_status = build_measurement.status
        if agent_env and trace_mode != "none":
            build_trace.parent.mkdir(parents=True, exist_ok=True)
            _store_trace(build_trace_tmp, build_trace)

    build_log = record_path(f"{build_prefix}.log") if build_measurement else None
    build_stdout = record_path(f"{build_prefix}.stdout") if build_measurement else None

    external_binary = None
    if named_external:
        external_binary = ((supalign_bundle() / "bin/supalign") if tool["name"] == "supalign-cpu"
                           else build_cwd / "build/warptree-807bd399-df6ffe40/warptree").absolute()
        if build_status == "ok":
            if external_binary.is_symlink() or not external_binary.is_file() or not os.access(external_binary, os.X_OK):
                raise ValueError("external build did not produce an executable regular file")
            digest = _sha256(external_binary)
            if tool["name"] == "warptree":
                checksum = external_binary.with_suffix(".sha256").read_text().split()
                if checksum != [digest, "warptree"]:
                    raise ValueError("WarpTree binary differs from its build checksum")
            runtime_environment["binary_sha256"] = digest
    reference_runtime = None
    if named_external:
        reference_runtime = (set(), build_env)
    if not symmetric:
        agent_env = _reference_envs_root(bench) / runtime_environment["name"]

    def audit_block(traces):
        if not symmetric and trace_mode == "none":
            return None
        banned = config["bench"].get("banned", [])
        execve_flags = []
        for trace in traces if trace_mode != "none" else ():
            execve_flags += audit.audit_trace(trace, banned)
        # Every kind of flag may name a work-root path in its evidence: the trace
        # file, a raw execve line, a tool directory, a transcript excerpt.
        return {
            "static": _relative_flags(static_flags),
            "execve": _relative_flags(execve_flags),
            "transcript": _relative_flags(meta.get("transcript_flags")),
            "review": None,
            "note": "flags are review signals for a human, not proof of a clean tool",
        }

    inventory = None
    if kind == "agent":
        banned = set()
        for definition in sorted((Path(__file__).resolve().parents[1] / "benches").glob("*/bench.toml")):
            banned.update(tomllib.loads(definition.read_text())["bench"].get("banned", ()))
        inventory = audit.inventory_banned_binaries(banned)
        if (
            inventory["checked_count"] != 199
            or inventory["banned_sha256"]
            != "fe5cf3c40354887721be61873f1c87efe7d763d043834291fa6a8860ed5165fb"
        ):
            raise ValueError("registered banned inventory differs from the frozen union")
        for key, check in (("hits", "inventory_banned_hit"), ("missing_dirs", "inventory_incomplete")):
            if inventory[key]:
                static_flags = [*(static_flags or []), {"check": check, "detail": check, "evidence": ", ".join(inventory[key])}]

    def save_result(  # noqa: PLR0913, PLR0917  # one record field per argument, as every caller passes them
        name: str,
        tier: str,
        rep: int,
        status: str,
        metrics: dict,
        started: str,
        ended: str,
        measurement: Measurement | None = None,
        traces: Iterable[Path] = (),
        reason: str | None = None,
        run_prefix: Path | None = None,
        run_prefixes: Iterable[Path] = (),
        stage: str = "run",
        output_path: Path | None = None,
        scoring: tuple[Measurement, Path] | None = None,
        tool_limit: tuple[int, str] | None = None,
    ) -> dict:
        # A scorer's reason is free text and may embed absolute work-root paths.
        if isinstance(metrics.get("reason"), str):
            metrics = {**metrics, "reason": relative_text(metrics["reason"])}
        if reason is not None:
            reason = relative_text(reason)
        inputs_manifest, input_digest, dataset_digest = dataset_evidence[name]
        output_digest = None
        if output_path and not output_path.is_symlink():
            if output_path.is_file():
                output_digest = _sha256(output_path)
            elif item_runs is not None and output_path.is_dir():
                outputs = {str(p.relative_to(output_path)): _sha256(p) for p in (output_path / item / out_name for item in item_runs)
                           if not p.parent.is_symlink() and not p.is_symlink() and p.is_file()}
                output_digest = hashlib.sha256(json.dumps(outputs, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
        timing = TRACE_PROTOCOLS[trace_mode]
        payload_wall = measurement.payload_wall_s if measurement else None
        execution = {
            "stage": stage,
            **reference_provenance,
            "timing_protocol": timing,
            "payload_wall_s": payload_wall,
            "cache_state": "warmed" if measurement else None,
            **(
                {"item_wall_s": [run["wall_s"] for run in item_runs.values()]}
                if measurement and item_runs
                else {}
            ),
            "input_sha256": input_digest,
            "dataset_manifest_sha256": dataset_digest,
            "measured_dataset_version": "sha256:" + dataset_digest,
            "output_sha256": output_digest,
            "banned_inventory": inventory,
            "input_manifest": inputs_manifest,
            "traces": [record_path(t) for t in traces] if trace_mode != "none" else [],
            "mounts": measurement.mounts if measurement else None,
            "assigned_replicates": assigned,
            "returncode": (
                (measurement or build_measurement).rc
                if (measurement or build_measurement)
                else None
            ),
            "log": (record_path(f"{run_prefix}.log") if run_prefix else build_log),
            "stdout": (
                record_path(f"{run_prefix}.stdout") if run_prefix else build_stdout
            ),
            "run_logs": [record_path(f"{p}.log") for p in run_prefixes],
            "run_stdout": [record_path(f"{p}.stdout") for p in run_prefixes],
            "build_status": build_status,
            "build_returncode": build_measurement.rc if build_measurement else None,
            "build_log": build_log,
            "build_stdout": build_stdout,
            "build_wall_s": build_measurement.wall_s if build_measurement else None,
            "build_cpu_s": build_measurement.cpu_s if build_measurement else None,
            "build_peak_rss_gb": (
                build_measurement.peak_rss_bytes / 2**30 if build_measurement else None
            ),
            "kill_evidence": (
                (measurement or build_measurement).kill_evidence
                if (measurement or build_measurement)
                else None
            ),
            "accounting": (
                (measurement or build_measurement).accounting
                if (measurement or build_measurement)
                else None
            ),
            "build_accounting": build_measurement.accounting
            if build_measurement
            else None,
            "environment": runtime_environment,
            "output_path": record_path(output_path),
        }
        if (
            kind == "sota"
            and bench == "readmapping"
            and run_prefix
            and (stage_times := _mapping_stage_times(Path(f"{run_prefix}.log")))
        ):
            execution["mapping_stage_times"] = stage_times
        if kind == "sota" and tool_cfg.get("comparison_tier") == 2:
            execution["resource_tier"] = 2
            execution["comparison_profile"] = "full-ML ceiling"
        if meta.get("completion_reason"):
            execution["resource_tier"] = 2
            execution["strict_reason"] = meta["completion_reason"]
            strict = (meta.get("completion_strict") or {}).get(name) or {}
            if strict.get("mem_gb") is not None:
                execution["strict_mem_gb"] = strict["mem_gb"]
            if strict.get("timeout_s") is not None:
                execution["strict_timeout_s"] = strict["timeout_s"]
            if "strict_run_ids" in meta:
                execution["strict_run_ids"] = list(meta["strict_run_ids"])
        if stage == "policy":
            execution["resource_tier"] = 1
        if tool_limit is not None:
            execution["cap_s"], execution["cap_scope"] = tool_limit
        if scoring is not None:
            score_m, score_log = scoring
            execution.update(
                score_status=score_m.status,
                score_wall_s=score_m.wall_s,
                score_peak_rss_gb=score_m.peak_rss_bytes / 2**30,
                score_log=record_path(score_log),
            )
        measured = [measurement, build_measurement, scoring[0] if scoring else None]
        if any(m is not None and not m.mem_capped for m in measured):
            execution["mem_capped"] = False  # only allow_uncapped gets this far
        record_id = make_id(bench, name, tool["name"], rc.id(), started, rep)
        rec = Record(
            id=f"{record_id}_a{attempt_id}",
            bench=bench,
            tier=tier,
            dataset=name,
            class_=cls,
            tool={
                "name": tool["name"],
                "kind": kind,
                "version": tool.get("version"),
                "sha256": wrapper_sha256,
                "artifact_sha256": source_artifact_sha256,
                "artifact_hash_scheme": "tree-v2-executable",
                "cmd": " ".join(
                    ["bash", rel_script, *run_inputs, out_name, str(rc.threads)]
                ),
                "loc": tool.get("loc"),
                "language": tool.get("language"),
            },
            agent=meta.get("agent"),
            host=host,
            harness_version=__version__,
            scoring_version=config["bench"].get("scoring_version", SCORING_VERSION),
            started=started,
            ended=ended,
            wall_s=measurement.wall_s if measurement else None,
            cpu_s=measurement.cpu_s if measurement else None,
            peak_rss_gb=(measurement.peak_rss_bytes / 2**30 if measurement else None),
            gpu_util_mean=measurement.gpu_util_mean if measurement else None,
            gpu_mem_peak_mb=measurement.gpu_mem_peak_mb if measurement else None,
            gpu_info=measurement.gpu_info if measurement else None,
            status=status,
            metrics=metrics,
            audit=audit_block(traces),
            replicate=rep,
            protocol_version=meta.get("protocol_version") or agent.get("protocol_version", "v1") if kind == "agent" else None,
            build_session_id=(meta.get("build_session_id") or agent.get("build_session_id")) if kind == "agent" else None,
            timing_protocol=timing, payload_wall_s=payload_wall,
            measured_dataset_version="sha256:" + dataset_digest,
            dataset_manifest_sha256=dataset_digest,
            input_sha256=input_digest, output_sha256=output_digest,
            execution=execution,
        )
        if tool.get("display_name") is not None:
            rec.tool["display_name"] = tool["display_name"]
        if declared is not None:
            rec.tool["capabilities"] = declared
        rec.tool["execution_profiles"] = profiles
        problems = validate(rec, allow_uncapped=allow_uncapped)
        if problems:
            raise RuntimeError(f"bad record for {tool['name']}/{name}: "
                               f"{'; '.join(problems)}")
        saved_path = save(rec, runs_dir)
        metric_key = (
            config.get("datasets", {}).get(name, {}).get("primary_metric", primary)
        )
        mval = metrics.get(metric_key)
        row = {
            "tool": tool["name"],
            "dataset": name,
            "status": status,
            "metric_key": metric_key,
            "metric": mval,
            "wall": measurement.wall_s if measurement else None,
            "peak_gb": rec.peak_rss_gb,
            "version": tool.get("version"),
            "reason": reason,
            "record_id": rec.id,
            "record_path": str(saved_path),
        }
        wall = "-" if measurement is None else f"{measurement.wall_s:.1f}s"
        print(
            f"{tool['name']:18s} {name:14s} {status:8s} "
            f"{metric_key}={'-' if mval is None else format(mval, '.4f')} wall={wall}"
        )
        return row

    rows = []
    if record_exclusion:
        stamp = datetime.now(UTC).isoformat(timespec="seconds")
        return [
            save_result(
                name,
                tier,
                rep,
                "policy_excluded",
                {},
                stamp,
                stamp,
                stage="policy",
                tool_limit=(cap_s, "dataset"),
            )
            for name, _, _, cap_s, tier, _ in datasets
            for rep in repeats
        ]
    if build_measurement and build_measurement.status != "ok":
        reason = (f"build.sh failed (status={build_measurement.status} "
                  f"rc={build_measurement.rc}); see {build_log}")
        for name, _, _, cap_s, tier, dcfg in datasets:
            completion_limit = (cap_s, "item" if dcfg.get("items") else "dataset")
            rows.extend(
                save_result(
                    name,
                    tier,
                    rep,
                    build_measurement.status,
                    {"failed": True, "reason": reason},
                    build_measurement.started,
                    build_measurement.ended,
                    traces=(build_trace,),
                    reason=reason,
                    stage="build",
                    tool_limit=completion_limit
                    if meta.get("completion_reason")
                    else None,
                )
                for rep in repeats
            )
        return rows

    for name, dataset_dir, private_dir, cap_s, tier, dcfg in datasets:
        if not symmetric:
            reference_runtime = _reference_runtime(
                bench_dir, tool["name"], agent_env, tags=dcfg.get("tags", ())
            )
        for rep in repeats:
            workdir = attempt_dir / "outputs" / name / f"r{rep}"
            # What the host writes or reads after the tool ran, and the tool's
            # HOME, stay outside workdir: the tool can write workdir.
            evidence = attempt_dir / "evidence" / name / f"r{rep}"
            runtime = attempt_dir / "runtime" / name / f"r{rep}"
            item_runs = {} if dcfg.get("items") else None
            if dcfg.get("items"):
                m, item_reason = run_items(
                    bench_dir,
                    eval_tool_dir,
                    dataset_dir,
                    workdir,
                    run_inputs,
                    out_name,
                    rc,
                    cap_s,
                    agent_env=agent_env,
                    trace_dir=trace_dir,
                    evidence_dir=evidence,
                    runtime_dir=runtime,
                    baseline_launcher=baseline_launcher,
                    trace_mode=trace_mode, external_binary=external_binary, reference_runtime=reference_runtime,
                    item_runs=item_runs,
                    allow_uncapped=allow_uncapped,
                )
                out_path = workdir  # one <item>/<out_name> output per item
                traces = [evidence / item / f"{eval_tool_dir.name}.execve" for item in item_runs]
                run_prefixes = [
                    log.parent / eval_tool_dir.name
                    for log in sorted(evidence.glob(f"*/{eval_tool_dir.name}.log"))
                ]
                run_prefix = run_prefixes[-1] if run_prefixes else None
            else:
                item_reason = None
                out_path = workdir / out_name
                out_path.unlink(missing_ok=True)  # stale output must not mask a crash
                run_ins = [dataset_dir / i for i in run_inputs]
                m = run_tool(
                    bench_dir,
                    eval_tool_dir,
                    [*run_ins, out_path, rc.threads],
                    rc,
                    cap_s,
                    workdir,
                    inputs=[*run_ins, *(dataset_dir / file for file in dcfg.get("sidecars", ()))],
                    agent_env=agent_env,
                    trace_dir=trace_dir,
                    evidence_dir=evidence,
                    runtime_dir=runtime,
                    baseline_launcher=baseline_launcher,
                    trace_mode=trace_mode, external_binary=external_binary, reference_runtime=reference_runtime,
                )
                traces = [evidence / f"{eval_tool_dir.name}.execve"]
                run_prefix = evidence / eval_tool_dir.name
                run_prefixes = [run_prefix]
            if not (m.mem_capped or allow_uncapped):
                raise SystemExit(
                    f"{tool['name']}/{name}: the run executed WITHOUT the memory cap "
                    "(mem_capped=false); the record is not saved. "
                    "Inspect the resource evidence. The campaign will not retry this case.")
            scoring = None
            scoring_input = out_path
            if item_runs is not None:
                # Only completed items contribute files to the evaluator. The
                # original item directories retain diagnostics from every attempt.
                scoring_input = evidence / ("study-trees" if bench == "phylo" else "collection-outputs")
                scoring_input.mkdir(parents=True)
                for item, run in item_runs.items():
                    output = workdir / item / out_name
                    if (
                        run["status"] == "ok"
                        and not output.parent.is_symlink()
                        and not output.is_symlink()
                        and output.is_file()
                    ):
                        selected = scoring_input / item / out_name
                        selected.parent.mkdir()
                        selected.hardlink_to(output)
            if item_runs is None and out_path.is_dir():
                metrics = {"failed": True, "reason": "expected a regular prediction file"}
            elif bench == "phylo" and m.status != "ok" and item_runs is None:
                metrics = {"failed": True, "reason": f"inference ended with {m.status}"}
            else:
                metrics, score_m = score_capped(
                    bench_dir,
                    dataset_dir,
                    scoring_input,
                    private_dir,
                    m.wall_s,
                    rc=scoring_class(policy_settings, name, dcfg, rc),
                    evidence_dir=evidence,
                    scan_root=workdir
                    if symmetric and item_runs is None
                    else scoring_input,
                    allow_uncapped=allow_uncapped,
                    score_cap_s=dataset_score_cap_s(dcfg),
                )
                if not (score_m.mem_capped or allow_uncapped):
                    raise SystemExit(
                        f"{tool['name']}/{name}: the scorer executed WITHOUT "
                        "the memory cap (mem_capped=false); the record is "
                        "not saved."
                    )
                scoring = (score_m, evidence / "scoring" / "score.log")
            for key in ("per_family", "per_item"):
                if item_runs is not None and key in metrics:
                    for item, report in metrics[key].items():
                        report["inference_status"] = item_runs[item]["status"]
            if bench == "phylo":
                if "host_error" in metrics:
                    raise SystemExit(f"{metrics['host_error']}; the record is not saved")
                if item_runs is not None and "studies" in metrics:
                    metrics = summarize_studies(metrics["studies"], item_runs)
                failed = m.status != "ok" or metrics.get("failed", False)
                failed_count = len(item_runs) if item_runs is not None else 1
                metrics.setdefault(
                    "ranking_inference_s", cap_s * failed_count if failed else m.wall_s
                )
                if failed:
                    metrics.update(rapid_quality=0.0, failed_cases=failed_count)
            status = m.status
            if status == "ok" and metrics["failed"]:
                status = "invalid"  # ran fine, wrote a bad output; reason in metrics
            reason = item_reason or metrics.get("reason")
            if reason is None and status != "ok":
                reason = f"run.sh failed (status={m.status} rc={m.rc})"
            audit_traces = [*traces]
            if build_measurement and symmetric:
                audit_traces.append(build_trace)
            rows.append(
                save_result(
                    name,
                    tier,
                    rep,
                    status,
                    metrics,
                    m.started,
                    m.ended,
                    measurement=m,
                    traces=audit_traces,
                    reason=reason,
                    run_prefix=run_prefix,
                    run_prefixes=run_prefixes,
                    output_path=out_path,
                    scoring=scoring,
                    tool_limit=(cap_s, "item" if dcfg.get("items") else "dataset"),
                )
            )
    return rows


def baseline_env_name(env_name: str, rc: ResourceClass, root: Path = ROOT) -> str:
    """Return the environment that established tools of a bench run in.

    A CPU class of the binning bench uses binning-cpu inside a Dori allocation,
    and wherever that environment is installed.
    """
    if (
        env_name == "binning"
        and not rc.gpu_model
        and (
            (root / ".pixi" / "envs" / "binning-cpu").is_dir()
        )
    ):
        return "binning-cpu"
    return env_name


def _extension_predecessor(
    args: argparse.Namespace, config: dict, rc: ResourceClass
) -> dict:
    """Validate a native strict record before selecting or launching its completion."""
    try:
        strict = json.loads(Path(args.extend_from).read_bytes())
    except (OSError, UnicodeError, ValueError) as error:
        raise SystemExit(f"cannot read --extend-from record: {error}") from error
    if not isinstance(strict, dict) or strict.get("bench") != args.bench:
        raise SystemExit("--extend-from bench differs from the requested bench")
    tool = strict.get("tool")
    if not isinstance(tool, dict) or tool.get("kind") != "sota" or strict.get("legacy"):
        raise SystemExit("--extend-from requires a native SOTA record")
    name, dataset = tool.get("name"), strict.get("dataset")
    if (
        not isinstance(name, str)
        or name not in config["tools"]
        or not isinstance(dataset, str)
        or dataset not in config["datasets"]
    ):
        raise SystemExit("--extend-from names an unregistered tool or dataset")
    if not isinstance(strict.get("id"), str) or not strict["id"].strip():
        raise SystemExit("--extend-from record has no run ID")
    reason = strict.get("status")
    if reason not in ("timeout", "oom", "policy_excluded"):
        raise SystemExit(f"ineligible strict status: {reason}")
    execution = strict.get("execution") or {}
    if (
        not isinstance(execution, dict)
        or type(execution.get("resource_tier", 1)) is not int
        or execution.get("resource_tier", 1) != 1
    ):
        raise SystemExit("--extend-from requires a Tier 1 predecessor")
    if type(execution.get("cap_s")) is not int or execution["cap_s"] <= 0:
        raise SystemExit("--extend-from requires a positive strict cap_s")
    excluded = dataset in config["tools"][name].get("skip_datasets", ())
    if (reason == "policy_excluded") != excluded:
        raise SystemExit("strict status conflicts with current skip_datasets")
    _check_extension_selection(args, strict, rc)
    return strict


_COMBINED_CPU_HOSTS = frozenset({"dori", "lawrencium"})
_EQUIVALENT_EXTENSION_WRAPPERS = {
    ("genecalling", "deeprok"): frozenset(
        {
            "11239ecedc9deedbba2ef3607c1c6a5935079cbd41c996b519b638775a7cef99",
            "261960000c08b673c5166acf0bc5ee77bd71b0e2b4fee42bd0503200e4e399bc",
        }
    ),
}
_EQUIVALENT_EXTENSION_ARTIFACTS = {
    ("genecalling", "deeprok"): frozenset(
        {
            "8d4d075567eb363f15048d7adaa2929adf81344e72f2564e1ca7761b4dee5b14",
            "b8af15a2030d5757eeedb9ec5d017efec12003369fc394f5311bbfbcdf46017e",
        }
    ),
}


def _extension_wrapper_matches(
    bench: str, name: str, recorded: str | None, current: str
) -> bool:
    if recorded == current:
        return True
    pair = _EQUIVALENT_EXTENSION_WRAPPERS.get((bench, name))
    return bool(pair and recorded in pair and current in pair)


def _extension_artifact_matches(
    bench: str, name: str, recorded: str | None, current: str | None
) -> bool:
    if recorded == current:
        return True
    pair = _EQUIVALENT_EXTENSION_ARTIFACTS.get((bench, name))
    return bool(pair and recorded in pair and current in pair)


def _extension_host_matches(
    strict_host: str | None, target_host: str, gpu: str | None
) -> bool:
    if strict_host == target_host:
        return True
    return (
        gpu is None
        and strict_host in _COMBINED_CPU_HOSTS
        and target_host in _COMBINED_CPU_HOSTS
    )


def _check_extension_selection(
    args: argparse.Namespace, strict: dict, rc: ResourceClass
) -> None:
    """A completion can select only the predecessor's tool, panel, device and repeat."""
    tool = strict["tool"]
    wrapper = ROOT / "benches" / args.bench / "tools" / tool["name"] / "run.sh"
    if not _extension_wrapper_matches(
        args.bench, tool["name"], tool.get("sha256"), _sha256(wrapper)
    ):
        raise SystemExit("wrapper changed since the strict record; run Tier 1 first")
    for option, expected in (
        ("tools", strict["tool"]["name"]),
        ("datasets", strict["dataset"]),
    ):
        requested = getattr(args, option, None)
        if requested is not None and [s.strip() for s in requested.split(",")] != [
            expected
        ]:
            raise SystemExit(f"--{option} must match the strict record ({expected})")
    if getattr(args, "tier", None) or getattr(args, "dataset_dir", None):
        raise SystemExit("--extend-from selects its dataset from the strict record")
    cls = strict.get("class")
    if (
        not isinstance(cls, dict)
        or not _extension_host_matches(cls.get("host"), rc.host, rc.gpu_model)
        or (
            cls.get("threads"),
            cls.get("gpu"),
        )
        != (rc.threads, rc.gpu_model)
    ):
        raise SystemExit("--class host, threads and GPU must match the strict record")
    replicate = strict.get("replicate", 1)
    if (
        type(replicate) is not int
        or replicate < 1
        or getattr(args, "replicates", 1) != 1
        or getattr(args, "replicate", None) not in (None, replicate)
    ):
        raise SystemExit(
            "--extend-from requires the strict replicate and --replicates 1"
        )


def run_baseline(args) -> list:
    """Run tools x datasets x replicates, save a Record per run, and return one
    {tool, dataset, status, metric_key, metric, wall, version, reason} row per run
    ("skip" rows included)."""
    bench_dir = ROOT / "benches" / args.bench
    config = selfscore.reference_config(bench_dir / "bench.toml")
    primary = config["bench"]["primary_metric"]
    rc = parse_class_option(getattr(args, "class_", None))
    strict = None
    if getattr(args, "extend_from", None):
        strict = _extension_predecessor(args, config, rc)
        args = argparse.Namespace(**vars(args))
        args.tools = strict["tool"]["name"]
        args.datasets = strict["dataset"]
        args.replicate = strict.get("replicate", 1)
        if not selfscore.tier2_eligible(
            args.bench, args.tools, config["tools"][args.tools]
        ):
            raise SystemExit(f"{args.tools} is not a registered Tier 2 SOTA preset")
    all_tools = list(config.get("tools", {}))
    wanted = getattr(args, "tools", None) or "all"
    tools = all_tools if wanted == "all" else [t.strip() for t in wanted.split(",") if t.strip()]
    unknown = sorted(set(tools) - set(all_tools))
    if unknown:
        raise SystemExit(f"unknown tools {unknown}; available tools: {all_tools}")
    sets = select_datasets(args, config)
    replicates = int(getattr(args, "replicates", None) or 1)
    completion = strict is not None or getattr(args, "complete_policy_excluded", False)
    record_exclusion = getattr(args, "record_policy_excluded", False)
    if record_exclusion and (
        wanted == "all"
        or len(tools) != 1
        or not getattr(args, "datasets", None)
        or len(sets) != 1
        or sets[0][0] not in config["tools"][tools[0]].get("skip_datasets", ())
    ):
        raise SystemExit(
            "--record-policy-excluded requires one explicit skip_datasets pair"
        )
    mode = getattr(args, "trace_mode", "none")
    default_dir = "sota-completion" if completion else "runs"
    if mode != "none" and strict is None:
        default_dir = mode
    runs_dir = Path(getattr(args, "runs_dir", None) or results_dir() / default_dir)
    ceiling = (
        any(config["tools"][name].get("comparison_tier") == 2 for name in tools)
        and wanted != "all"
    )
    if ceiling and (completion or len(tools) != 1):
        raise SystemExit("select a Tier 2 ceiling separately from production baselines")
    if ceiling and not getattr(args, "runs_dir", None):
        runs_dir = results_dir() / "sota-comparisons"
    if completion or ceiling:
        strict_store = (results_dir() / "runs").resolve()
        target_store = runs_dir.resolve()
        if any(
            target_store.is_relative_to(root)
            for root in (strict_store, (ROOT / "results/runs").resolve())
        ):
            raise SystemExit(
                f"refusing to write Tier 2 completion records into strict runs directory {strict_store}"
            )
    if completion or ceiling or record_exclusion:
        settings = selfscore.read_evaluation_settings(
            ROOT / "config/policy.yaml"
        )
        budgets = {
            row["dataset"]: row
            for row in settings
            if row["bench"] == args.bench
            and row["host"] == selfscore.budget_host(rc.host, rc.gpu_model)
            and row["threads"] == rc.threads
            and row["gpu"] == rc.gpu_model
        }
        if strict is not None or record_exclusion:
            dataset = sets[0][0]
            budget = budgets.get(dataset)
            strict_mem = strict["class"].get("mem_gb") if strict else rc.mem_gb
            strict_cap = strict["execution"]["cap_s"] if strict else sets[0][3]
            if not budget or (strict_mem, strict_cap) != (
                budget["mem_gb"],
                budget["timeout_s"] or sets[0][3],
            ):
                raise SystemExit(
                    f"strict limits differ from registered policy for {dataset}"
                )
    env_name = baseline_env_name(config["bench"]["env"], rc)
    packages = {env_name: _tool_versions(env_name)}
    host = socket.gethostname()

    def _skip_row(tool, name, reason, version):
        if strict is not None or record_exclusion:
            raise SystemExit(f"cannot record {tool}/{name}: {reason}")
        metric_key = (
            config.get("datasets", {}).get(name, {}).get("primary_metric", primary)
        )
        print(f"{tool:18s} {name:14s} SKIP ({reason})")
        return {
            "tool": tool,
            "dataset": name,
            "status": "skip",
            "metric_key": metric_key,
            "metric": None,
            "wall": None,
            "version": version,
            "reason": reason,
        }

    rows = []
    for tool in tools:
        tool_cfg = config["tools"][tool]
        tool_env, version = _tool_stamp(tool, tool_cfg, env_name, packages)
        skip = None
        if tool_cfg.get("comparison_tier") == 2 and not ceiling:
            skip = "Tier 2 ceiling requires explicit selection"
        elif tool_cfg.get("gpu") and not (rc.gpu_model or rc.gpu_uuid):
            skip = "needs gpu class"
        elif args.bench == "genecalling" and tool in {"deepgenefinder", "deepgenefinder-gpu"}:
            if _deepgenefinder_runtime(tool_env) is None:
                skip = f"DeepGeneFinder runtime missing under NBB_DGF_RUNTIME/{tool_env}"
        elif tool == "veryfasttree-cuda" and not (ROOT / CUDA_BIN).exists():
            skip = f"{CUDA_BIN} missing; workflow/00_build_tools.sh builds it"
        elif args.bench == "msa" and tool in {
            "supalign-cpu", "supalign-teacher-gpu", "supalign-student-gpu",
        } and not supalign_bundle().is_dir():
            skip = "SupAlign bundle missing; requires maintainer-supplied model assets"
        if skip:
            rows += [_skip_row(tool, name, skip, version) for name, *_ in sets]
            continue
        tool_dir = bench_dir / "tools" / tool
        entered = tool_cfg.get("tiers")  # absent = every tier
        eligible = []
        for s in sets:
            name, _, _, _, tier, _ = s
            policy_reason = baseline_policy_exclusion(args.bench, tool, name)
            if policy_reason:
                rows.append(_skip_row(tool, name, policy_reason, version))
                continue
            if entered is not None and tier not in entered:
                rows.append(
                    _skip_row(tool, name, f"not entered for tier {tier}", version)
                )
                continue
            excluded_by_policy = name in tool_cfg.get("skip_datasets", ())
            if excluded_by_policy and not (completion or record_exclusion):
                rows.append(_skip_row(tool, name, "policy_excluded", version))
                continue
            if completion and strict is None and not excluded_by_policy:
                rows.append(
                    _skip_row(tool, name, "no strict policy exclusion", version)
                )
                continue
            eligible.append(s)
        try:
            profiles = capabilities.reference_profiles(args.bench, config, tool)
            eligible, excluded = capabilities.plan(profiles, args.bench, eligible, rc)
        except capabilities.ConfigurationHoldError as error:
            excluded = [(entry[0], str(error)) for entry in eligible]
            eligible = []
        rows += [_skip_row(tool, name, reason, version) for name, reason in excluded]
        if not eligible:
            continue
        meta = {
            "kind": "sota",
            "agent": None,
            "environment": tool_env,
            "tool": {"name": tool, "version": version, "loc": None, "language": None},
        }
        batches = [(rc, eligible)]
        if record_exclusion:
            meta["record_policy_excluded"] = True
        if strict is not None:
            ex = strict["execution"]
            meta["completion_identity"] = {
                "wrapper": strict["tool"]["sha256"],
                "artifact": strict["tool"].get("artifact_sha256"),
                "scorer": strict.get("scoring_version"),
                "dataset manifest": strict.get("dataset_manifest_sha256")
                or ex.get("dataset_manifest_sha256")
                or strict.get("dataset_sha256"),
                "timing protocol": strict.get("timing_protocol")
                or ex.get("timing_protocol"),
            }
            meta["completion_reason"] = strict["status"]
            meta["completion_strict"] = {
                strict["dataset"]: {
                    "mem_gb": strict["class"]["mem_gb"],
                    "timeout_s": strict["execution"]["cap_s"],
                }
            }
            meta["strict_run_ids"] = [strict["id"]]
        elif completion:
            meta["completion_reason"] = "policy_excluded"
            meta["completion_strict"] = {
                name: {
                    "mem_gb": budgets[name]["mem_gb"],
                    "timeout_s": budgets[name]["timeout_s"] or cap,
                }
                for name, _, _, cap, _, _ in eligible
                if name in budgets
            }
        if completion or ceiling:
            batches = _completion_batches(args.bench, rc, eligible, budgets)
        for resource_class, datasets in batches:
            rows += evaluate_tool(
                args.bench,
                tool_dir,
                meta,
                datasets,
                resource_class,
                runs_dir=runs_dir,
                host=host,
                replicates=replicates,
                replicate=getattr(args, "replicate", None),
                assigned_replicates=getattr(args, "assigned_replicates", None),
                trace_mode=getattr(args, "trace_mode", "none"),
            )
    return rows


def _completion_batches(
    bench: str, rc: ResourceClass, eligible: list, budgets: dict
) -> list:
    """Apply each dataset's published Tier 2 memory and time limits."""
    batches = []
    for name, inputs, truth, cap, tier, dataset in eligible:
        budget = budgets.get(name)
        if not budget or not (budget["sota_mem_gb"] or budget["sota_timeout_s"]):
            raise SystemExit(f"no Tier 2 policy for {bench}/{name} on {rc.id()}")
        budget = selfscore.tier2_budget(budget, rc.host)
        memory = budget["sota_mem_gb"] or budget["mem_gb"]
        timeout = budget["sota_timeout_s"] or budget["timeout_s"] or cap
        extended = dataclasses.replace(rc, mem_gb=memory)
        batches.append((extended, [(name, inputs, truth, timeout, tier, dataset)]))
    return batches


def baseline(args) -> int:
    rows = run_baseline(args)
    return int(
        any(row["status"] not in ("ok", "skip", "policy_excluded") for row in rows)
    )
