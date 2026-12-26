"""nbb command line interface."""

import argparse
import contextlib
import itertools
import json
import os
import re
import shutil
import socket
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path
from typing import NamedTuple

import tomllib

from . import (
    __version__,
    audit,
    bundle,
    capabilities,
    distribution,
    localenv,
    runner,
    sandbox,
    selfscore,
    standings,
    submission,
)
from .hf_data import human_size as _human_size
from .paths import (
    EXIT_SETUP,
    ROOT,
    data_dir,
    has_python,
    resolve_record_path,
    work_dir,
)
from .resources import (
    ResourceClass,
    parse_class_option,
    resolve_gpu_uuid,
)


def _fail(message: str) -> int:
    print(message, file=sys.stderr)
    return EXIT_SETUP


def _pinned_sources(config):
    """Yield (dataset, filename, nbytes, sha256) per pinned source in bench.toml.

    Supports both conventions: source_urls/source_bytes/source_sha256 parallel
    arrays (homology, orthologs), or archive + bytes + sha256 (phylo). The
    local file lives at <data>/raw/downloads/<filename> (the url or archive
    basename). Datasets without a source (simulated sets) yield nothing.
    """
    for name, d in config.get("datasets", {}).items():
        if d.get("source_urls"):
            for url, nbytes, sha in zip(d["source_urls"], d.get("source_bytes", []),
                                        d.get("source_sha256", [])):
                yield name, url.rsplit("/", 1)[-1], nbytes, sha
        elif d.get("archive"):
            yield name, Path(d["archive"]).name, d.get("bytes"), d.get("sha256")


def _check_pins(bench: str) -> int:
    """`nbb fetch <bench> --check`: verify every pinned source without
    downloading or preparing anything.  Exit 2 on any mismatch, 0 when
    files are only absent."""
    import hashlib

    bench_toml = ROOT / "benches" / bench / "bench.toml"
    if not bench_toml.is_file():
        return _fail(f"no bench config: {bench_toml}")
    with open(bench_toml, "rb") as fh:
        config = tomllib.load(fh)
    downloads = data_dir(bench=bench) / "raw" / "downloads"
    digests = {}  # local path -> sha256, so datasets sharing a source hash once
    counts = {"ok": 0, "absent": 0, "MISMATCH": 0}
    print(
        f"{bench}: checking raw rebuild sources only. "
        f"Run nbb fetch {bench} to verify the prepared bundle."
    )
    for dataset, fname, nbytes, sha in _pinned_sources(config):
        path = downloads / fname
        if not path.is_file():
            verdict, detail = "absent", f"would download {nbytes} bytes"
        elif path.stat().st_size != nbytes:
            verdict = "MISMATCH"
            detail = f"size {path.stat().st_size} != pinned {nbytes}"
        else:
            if path not in digests:
                with open(path, "rb") as f:
                    digests[path] = hashlib.file_digest(f, "sha256").hexdigest()
            if digests[path] == sha:
                verdict, detail = "ok", f"{nbytes} bytes, sha256 ok"
            else:
                verdict = "MISMATCH"
                detail = f"sha256 {digests[path][:16]}... != pinned {sha[:16]}..."
        counts[verdict] += 1
        print(f"{verdict:8s} {dataset}: {fname} ({detail})")
    total = sum(counts.values())
    print(f"{total} pinned sources: {counts['ok']} ok, {counts['absent']} absent, "
          f"{counts['MISMATCH']} mismatch")
    return 2 if counts["MISMATCH"] else 0


DEFAULT_DATA_URL = "https://dl.newlineages.com/biocode-arena"


class DataPins(NamedTuple):
    """The prepared-data release a bench pins and the hashes of its two catalogs."""

    release: str
    catalog_sha256: str
    evaluator_sha256: str


def _data_pins(bench: str) -> DataPins:
    """Read a bench's data pins from bench.toml; raise ValueError if one is missing."""
    with (ROOT / "benches" / bench / "bench.toml").open("rb") as fh:
        section = tomllib.load(fh)["bench"]
    keys = ("data_release", "data_catalog_sha256", "data_evaluator_sha256")
    for key in keys:
        if key not in section:
            raise ValueError(
                f"bench.toml has no {key}; "
                f"build the data with nbb fetch {bench} --rebuild"
            )
    return DataPins(*(section[key] for key in keys))


def _install_bundle(
    bench: str,
    *,
    keep_parts: bool,
    download_workers: int = 1,
    pins: DataPins | None = None,
    mirror: str = DEFAULT_DATA_URL,
) -> str:
    """Install and verify one bench's pinned bundle; return its summary line.

    Both catalogs must hash to the pins in bench.toml before anything is
    parsed or downloaded. The release is ready only when `bundle.verify`
    finds every input and evaluator file. The release's download cache is
    removed afterwards unless keep_parts.
    """
    pins = pins or _data_pins(bench)
    base = os.environ.get("NBB_DATA_URL", mirror).rstrip("/")
    source, evaluator = bundle.catalog_sources(base, pins.release)
    root = data_dir(bench=bench)
    bundle.fetch(
        source,
        root,
        expected_sha256=pins.catalog_sha256,
        download_workers=download_workers,
    )
    bundle.fetch(
        os.environ.get("NBB_EVALUATOR_CATALOG") or evaluator,
        root,
        expected_sha256=pins.evaluator_sha256,
        download_workers=download_workers,
    )
    manifest = json.loads(
        (root / ".nbb" / "manifests" / f"{pins.release}.json").read_text()
    )
    missing = bundle.verify(manifest, root)
    if missing:
        raise ValueError(f"{len(missing)} manifest files missing or invalid")
    cache = root / ".nbb" / "downloads" / bundle.manifest_sha256(manifest)
    if not keep_parts and cache.is_dir() and not cache.is_symlink():
        shutil.rmtree(cache)
    sizes = {"input": 0, "truth": 0}
    for entry in manifest["files"]:
        sizes[entry["role"]] += entry["size"]
    return (
        f"{bench} {pins.release} input {_human_size(sizes['input'])} "
        f"evaluator {_human_size(sizes['truth'])} verified"
    )


def _install_bundles(benches: list[str], *, keep_parts: bool, download_workers: int = 1) -> int:
    """Install each bench's bundle in order; stop at the first failure."""
    for bench in benches:
        try:
            print(_install_bundle(bench, keep_parts=keep_parts,
                                  download_workers=download_workers), flush=True)
        except (ValueError, OSError, KeyError, tarfile.TarError) as exc:  # noqa: PERF203  # name the failing bench and stop
            print(f"fetch failed: {bench}: {exc}", file=sys.stderr)
            return 1
    roots = {data_dir(bench=bench) for bench in benches}
    destination = str(next(iter(roots))) if len(roots) == 1 else "configured data roots"
    print(f"fetch done: {len(benches)} categories in {destination}")
    return 0


def _has_data_release(bench: str) -> bool:
    """Say whether bench.toml names a data release; its other pins are not checked."""
    with (ROOT / "benches" / bench / "bench.toml").open("rb") as fh:
        return "data_release" in tomllib.load(fh)["bench"]


def _released_benches(benches: list[str]) -> list[str]:
    """Keep the benches that pin a data release; say how to build the others."""
    for bench in benches:
        if not _has_data_release(bench):
            print(
                f"fetch skipped: {bench} has no data release; "
                f"build it with nbb fetch {bench} --rebuild",
                flush=True,
            )
    return [bench for bench in benches if _has_data_release(bench)]


def _rebuild_bench(bench: str) -> int:
    """Run a bench's workflow scripts in name order; return the first failure."""
    workflow = ROOT / "benches" / bench / "workflow"
    if not workflow.is_dir():
        return _fail(f"no workflow directory: {workflow}")
    if bench == "homology":
        scripts = [workflow / "01_prepare_v2.py"]
        if not scripts[0].is_file():
            return _fail(f"missing rebuild workflow: {scripts[0]}")
    else:
        scripts = sorted(
            p for p in workflow.iterdir() if p.is_file() and p.suffix in (".sh", ".py")
        )
        if not scripts:
            return _fail(f"no *.sh or *.py scripts in {workflow}")
    env = dict(os.environ)
    with (ROOT / "benches" / bench / "bench.toml").open("rb") as stream:
        datasets = tomllib.load(stream).get("datasets", {})
    # The phylogeny source workflow rebuilds only public anchors and dev inputs.
    contains_private = bench != "phylo" and any(
        d.get("distribution") in {"internal", "hold"} for d in datasets.values()
    )
    destination = (
        distribution.operator_root(bench) if contains_private else data_dir(bench=bench)
    )
    if destination is None:
        return _fail(
            "maintainer rebuild requires a separate NBB_INTERNAL_DATA root. "
            "Install the public bundle with nbb fetch."
        )
    if contains_private and destination == data_dir(bench=bench).resolve():
        return _fail(
            "NBB_INTERNAL_DATA and the public NBB_DATA installation "
            "must be separate for a rebuild"
        )
    env["NBB_PUBLIC_DATA"] = str(data_dir(bench=bench).resolve())
    env["NBB_DATA"] = str(destination)
    for script in scripts:
        # .sh through bash, .py through the interpreter running the CLI
        # (the bench env's python under `pixi run -e <env>`).
        interp = ["bash"] if script.suffix == ".sh" else [sys.executable]
        print(f"[nbb fetch] {script.relative_to(ROOT)}", flush=True)
        code = subprocess.run(
            [*interp, str(script)], env=env, cwd=ROOT, check=False
        ).returncode
        if code != 0:
            print(f"[nbb fetch] {script.name} exited {code}", file=sys.stderr)
            return code
    return 0


def _public_source_bench(bench: str) -> str:
    """Return the category providing this suite's public release."""
    with (ROOT / "benches" / bench / "bench.toml").open("rb") as stream:
        return tomllib.load(stream)["bench"].get("source_bench", bench)


def cmd_list_categories(args: argparse.Namespace) -> int:
    """List public data options from this checkout without contacting a mirror."""
    from . import datamap  # noqa: PLC0415  # datamap imports this CLI's mirror URL

    if args.benches:
        return _fail("use nbb fetch --list without category names")
    configs = datamap.bench_configs(ROOT)
    manifest = ROOT / "kit/recipes/public-rebuild-recipes.json"
    recipes = json.loads(manifest.read_bytes()) if manifest.is_file() else {}
    print(f"{'Category':16} {'Pixi env':16} {'Pinned public bundle':36} Recipe")
    for name, config in configs.items():
        bench = config["bench"]
        source = bench.get("source_bench", name)
        release = configs[source]["bench"].get("data_release", "none")
        recipe = "yes" if distribution.local_source_cases(source) else "no"
        print(f"{name:16} {bench['env']:16} {release:36} {recipe}")
    print(
        "Use `pixi run --locked python -m nbb data list` "
        "and `nbb data install CATEGORY`."
    )
    if recipes:
        print("See recipes with pixi run --locked python kit/recipes/rebuild.py --list")
    return 0


def cmd_fetch(args: argparse.Namespace) -> int:
    """`nbb fetch BENCH...`: install pinned prepared data, or rebuild or check it."""
    if not args.benches:
        return _fail("choose one or more categories or run nbb fetch --list")
    available = sorted(p.parent.name for p in ROOT.glob("benches/*/bench.toml"))
    benches = available if "all" in args.benches else list(dict.fromkeys(args.benches))
    for bench in benches:
        if bench not in available:
            return _fail(f"no bench config: {ROOT / 'benches' / bench / 'bench.toml'}")
    if not args.rebuild:
        benches = list(dict.fromkeys(_public_source_bench(bench) for bench in benches))
    if args.check:
        return max(_check_pins(bench) for bench in benches)
    if args.rebuild:
        for bench in benches:
            code = _rebuild_bench(bench)
            if code != 0:
                return code
        return 0
    if "all" in args.benches:
        benches = _released_benches(benches)
    return _install_bundles(benches, keep_parts=args.keep_parts,
                            download_workers=args.download_workers)


def cmd_data(args: argparse.Namespace) -> int:
    """Load the kit recipe helpers only for public dataset commands."""
    from . import public_data  # noqa: PLC0415  # datamap uses this module's catalog URL

    return public_data.run(args)


def cmd_baseline(args: argparse.Namespace) -> int:
    """Avoid launching tools whose measurements the runner cannot save."""
    if not args.record_policy_excluded:
        try:
            problems = parse_class_option(args.class_).check()
        except ValueError as error:
            return _fail(str(error))
        if problems:
            return _fail(
                f"baseline requires enforced resources. Run nbb doctor {args.bench}. "
                + "; ".join(problems)
            )
    return runner.baseline(args) or 0


def _run_dev_set(
    bench: str,
    config: dict,
    tool_dir: Path,
    meta: dict,
    rc: ResourceClass,
    runs_dir: Path,
    *,
    allow_uncapped: bool = False,
    release_client: object | None = None,
) -> list[dict]:
    """Build the tool and run it on the public dev set, as the preflight does."""
    dev = runner.select_datasets(argparse.Namespace(bench=bench, tier="dev"), config)
    return runner.evaluate_tool(
        bench,
        tool_dir,
        meta,
        dev,
        rc,
        runs_dir=runs_dir,
        host=socket.gethostname(),
        replicates=1,
        allow_uncapped=allow_uncapped,
        release_client=release_client,
    )


def _preflight(  # noqa: PLR0913, PLR0917  # Existing evaluator arguments plus the explicit trusted client.
    bench: str,
    config: dict,
    tool_dir: Path,
    meta: dict,
    datasets: list,
    rc: ResourceClass,
    runs_dir: Path,
    release_client: object | None = None,
) -> list[dict]:
    """Run the public dev kit through the evaluator before hidden inputs."""
    dev = runner.select_datasets(argparse.Namespace(bench=bench, tier="dev"), config)
    dev_paths = {path for _, path, *_ in dev}
    if all(path in dev_paths for _, path, *_ in datasets):
        return []
    return _run_dev_set(
        bench, config, tool_dir, meta, rc, runs_dir, release_client=release_client
    )


def _rows_failed(rows):
    return any(row["status"] not in ("ok", "skip") for row in rows)


def _evaluate_sets(
    bench: str,
    tool_dir: Path,
    meta: dict,
    sets: list,
    rc: ResourceClass,
    runs_dir: Path,
    *,
    allow_uncapped: bool = False,
) -> list[dict]:
    """Run the tool on benchmark datasets (as `select_datasets` returns them)."""
    return runner.evaluate_tool(
        bench,
        tool_dir,
        meta,
        sets,
        rc,
        runs_dir=runs_dir,
        host=socket.gethostname(),
        replicates=1,
        allow_uncapped=allow_uncapped,
    )


def _core_names(bench: str, config: dict, datasets: str | None = None) -> list[str]:
    """Return the core datasets of a bench; raise ValueError when they cannot be run.

    The tiers come from config/policy.yaml through a strict
    reader, because a category environment has no YAML parser.
    """
    policy = ROOT / "config" / "policy.yaml"
    operator = distribution.operator_root(bench)
    tiers = selfscore.read_core_tiers(policy)
    eligible = (
        selfscore.core_dataset_names(config, tiers, include_internal=True)
        if operator is not None and datasets is not None
        else selfscore.local_dataset_names(config, tiers)
    )
    if not eligible:
        raise ValueError(f"{bench} has no ranked datasets available in this kit")
    names = eligible
    if datasets is not None:
        names = [name.strip() for name in datasets.split(",")]
        if len(set(names)) != len(names) or not set(names).issubset(eligible):
            raise ValueError("--datasets needs distinct available ranked IDs")
    if operator is not None:
        for name in names:
            visibility = config["datasets"][name].get("distribution", "public")
            if visibility not in {"internal", "public"}:
                raise ValueError(f"{name}: dataset is not released for replay")
            if datasets is None and visibility == "internal":
                raise ValueError("Unset NBB_INTERNAL_DATA for a local check")
    elif distribution.local_source_cases(bench) and not distribution.rebuilt_cases(
        data_dir(bench=bench), bench, names
    ):
        raise ValueError(f"Incomplete public rebuild. Run nbb data verify {bench}")
    for name in names:
        selected = runner.select_datasets(
            argparse.Namespace(bench=bench, datasets=name), config
        )
        path = selected[0][1]
        if not runner.has_run_inputs(path, config["bench"]["run_inputs"]):
            raise ValueError(f"Missing {name} at {path}. Run nbb data install {bench}")
    return names


def _row_line(row: dict) -> str:
    """Format one evaluator row: name, status, metric, wall seconds, peak RSS."""
    value = "-" if row["metric"] is None else f"{row['metric']:.4f}"
    wall = "-" if row["wall"] is None else f"{row['wall']:.1f}s"
    peak = "-" if row.get("peak_gb") is None else f"{row['peak_gb']:.1f} GB"
    return (
        f"{row['dataset']:16s} {row['status']:8s} "
        f"{row['metric_key']}={value}  {wall}  {peak}"
    )


class Validation(NamedTuple):
    """What `nbb submission validate` finds in one descriptor."""

    errors: list[str]
    warnings: list[str]
    summary: str  # the last line: "<n> errors" or "valid: ..."


def _check_json(
    args: argparse.Namespace,
    class_id: str,
    rows: list[tuple[dict, str, float | None]],
    runs_dir: Path,
    *,
    passed: bool,
    quality: float | None,
    validation: Validation | None = None,
) -> str:
    """Build the one JSON line `nbb check --json` prints.

    With a validation (`--report`), its errors and warnings join the object.
    """
    datasets = [
        {
            "name": row["dataset"],
            "tier": tier,
            "status": row["status"],
            "metric_key": row["metric_key"],
            "metric": row["metric"],
            "wall_s": row["wall"],
            "peak_gb": row.get("peak_gb"),
            "quality": score,
        }
        for row, tier, score in rows
    ]
    summary = {
        "result": "passed" if passed else "failed",
        "bench": args.bench,
        "tool_dir": str(Path(args.tool_dir).resolve()),
        "class": class_id,
        "quality": quality,
        "datasets": datasets,
        "records": str(runs_dir),
    }
    if validation is not None:
        summary["validation"] = {
            "errors": validation.errors,
            "warnings": validation.warnings,
        }
    return json.dumps(summary)


def _print_check(
    rows: list[dict],
    core_rows: list[dict],
    quality: float | None,
    n_core: int,
    class_id: str,
    *,
    enforced: bool,
) -> None:
    """Print one line per run, the failure details, and the quality line."""
    for row in rows:
        print(_row_line(row))
        if row["status"] != "ok" and row.get("record_path"):
            record = json.loads(Path(row["record_path"]).read_text())
            log = (record.get("execution") or {}).get("log")
            if log:
                log = resolve_record_path(log)
            print(f"  reason: {row.get('reason')}\n  log: {log}")
    if n_core:
        scored = sum(1 for row in core_rows if row["status"] == "ok")
        text = "n/a" if quality is None else f"{quality:.1f}"
        caps = "caps enforced" if enforced else "caps not enforced"
        print(
            f"quality {text} · {scored} of {n_core} core datasets · {class_id} · {caps}"
        )


def _setup_error(args: argparse.Namespace, reason: str) -> int:
    """Report a problem that stops `nbb check` before the tool runs; exit 2.

    With --json stdout gets one object, result "setup-error", so a caller can
    tell a host problem from a failing tool. The reason also goes to stderr.
    """
    print(reason, file=sys.stderr)
    if args.json:
        print(
            json.dumps(
                {
                    "result": "setup-error",
                    "bench": args.bench,
                    "tool_dir": str(Path(args.tool_dir).resolve()),
                    "reason": reason,
                }
            )
        )
    return EXIT_SETUP


def _run_checks(
    args: argparse.Namespace,
    config: dict,
    tool_dir: Path,
    rc: ResourceClass,
    runs_dir: Path,
    core_names: list[str],
    core_classes: dict[str, ResourceClass] | None = None,
    *,
    allow_uncapped: bool = False,
) -> tuple[list[dict], list[dict]]:
    """Run the dev set and, if it passes and core datasets are wanted, those.

    allow_uncapped lets the evaluator run where the host cannot enforce the caps.
    """
    declared = submission.tool_capabilities(tool_dir, args.bench)
    meta = {
        "kind": "agent",
        "tool": {
            "name": tool_dir.name,
            "version": "self-check",
            "loc": None,
            "language": None,
            **({"capabilities": declared} if declared is not None else {}),
            **submission.execution_metadata(tool_dir, args.bench),
        },
        "agent": {"mode": "agent", "context": "none", "self_check": True},
        "trace_mode": getattr(args, "trace_mode", "none"),
        "transcript_flags": [],
    }
    profiles = capabilities.resolve_profiles(args.bench, tool_dir, meta, config, ROOT)
    eligible_core = []
    for name in core_names:
        selected = runner.select_datasets(
            argparse.Namespace(bench=args.bench, datasets=name), config
        )
        selected_rc = core_classes.get(name, rc) if core_classes else rc
        accepted, excluded = capabilities.plan(
            profiles, args.bench, selected, selected_rc
        )
        if getattr(args, "datasets", None) is not None and excluded:
            raise capabilities.ConfigurationHoldError(f"{name}: {excluded[0][1]}")
        eligible_core.extend(entry[0] for entry in accepted)
        for excluded_name, reason in excluded:
            print(
                f"configuration exclusion: {excluded_name}: {reason}", file=sys.stderr
            )
    if core_names and not eligible_core:
        raise capabilities.ConfigurationHoldError("no compatible core datasets")
    core_names = eligible_core
    # The evaluator prints one line per run; --json keeps stdout to one object.
    with (
        contextlib.redirect_stdout(sys.stderr)
        if args.json
        else contextlib.nullcontext()
    ):
        dev_name = "dev/" + config["bench"]["dev_set"]
        dev_dcfg: dict = {}
        if config["bench"].get("dev_tags"):
            dev_dcfg["tags"] = config["bench"]["dev_tags"]
        if config["bench"].get("dev_type"):
            dev_dcfg["type"] = config["bench"]["dev_type"]
        dev_accepted, dev_excluded = capabilities.plan(
            profiles,
            args.bench,
            [(dev_name, None, None, None, "dev", dev_dcfg)],
            rc,
        )
        if dev_accepted or not core_names:
            dev_rows = _run_dev_set(
                args.bench,
                config,
                tool_dir,
                meta,
                rc,
                runs_dir,
                allow_uncapped=allow_uncapped,
            )
            dev_ok = bool(dev_rows) and all(row["status"] == "ok" for row in dev_rows)
        else:
            for excluded_name, reason in dev_excluded:
                print(f"preflight skipped ({excluded_name}): {reason}", file=sys.stderr)
            dev_rows = []
            dev_ok = True
        if not (core_names and dev_ok):
            return dev_rows, []
        core_sets = runner.select_datasets(
            argparse.Namespace(bench=args.bench, datasets=",".join(core_names)),
            config,
        )
        core_rows: list[dict] = []
        for _, group in itertools.groupby(
            core_sets,
            key=lambda item: (
                core_classes.get(item[0], rc) if core_classes else rc
            ).id(),
        ):
            batch = list(group)
            ds_rc = core_classes.get(batch[0][0], rc) if core_classes else rc
            core_rows.extend(
                _evaluate_sets(
                    args.bench,
                    tool_dir,
                    meta,
                    batch,
                    ds_rc,
                    runs_dir,
                    allow_uncapped=allow_uncapped,
                )
            )
        return dev_rows, core_rows


def _policy_core_classes(bench: str, core_names: list[str]) -> dict[str, ResourceClass]:
    """Return the CPU class that the policy sets for each core dataset, on this host.

    Raises:
        OSError: The policy file cannot be read.
        ValueError: The policy is outside the restricted syntax, or a core
            dataset has no CPU class in it.
    """
    policy = ROOT / "config" / "policy.yaml"
    classes = selfscore.read_cpu_classes(policy, bench, socket.gethostname())
    for name in core_names:
        if name not in classes:
            raise ValueError(
                f"the policy has no CPU class for {bench}/{name}; pass --class"
            )
    return {name: ResourceClass.parse(classes[name]) for name in core_names}


def _report_problem(descriptor_path: Path, tool_dir: Path, bench: str) -> str | None:
    """Say why the descriptor cannot take the self_test of this check, or None.

    The descriptor must load, be for this bench, and name the checked directory
    by its tool_path, so a self_test never lands in the wrong descriptor.
    """
    try:
        descriptor = submission.load(descriptor_path)
        descriptor_bench, _ = submission.catalog_name(descriptor)
        declared = submission.tool_directory(descriptor_path, descriptor)
    except (OSError, ValueError) as exc:
        return f"cannot report into {descriptor_path}: {exc}"
    if descriptor_bench != bench:
        return f"{descriptor_path} is for {descriptor_bench}, not {bench}"
    return _tool_path_problem(descriptor_path, declared, tool_dir)


def _tool_path_problem(
    descriptor_path: Path, declared: Path, tool_dir: Path
) -> str | None:
    """Say why the descriptor's tool_path names another directory than tool_dir."""
    if declared.resolve() == tool_dir.resolve():
        return None
    return f"tool_path of {descriptor_path} names {declared}, not {tool_dir}"


def _unenforceable(classes: list[ResourceClass]) -> list[str]:
    """Return why this host cannot enforce the given classes, without repeats."""
    return list(dict.fromkeys(p for rc in classes for p in rc.check()))


def _local_rebuild_cases(bench: str, datasets: str) -> bool:
    """Recognize named cases in the dedicated root used by a local rebuild."""
    if distribution.operator_root(bench) is not None:
        return False
    names = [name.strip() for name in datasets.split(",")]
    sources = distribution.local_source_cases(bench)
    if not sources or not set(names).issubset(sources):
        return False
    return distribution.rebuilt_cases(data_dir(bench=bench), bench, names)


def _datasets_class_problem(bench: str, datasets: str) -> str | None:
    """Return why --datasets cannot run without an explicit enforced --class."""
    if _local_rebuild_cases(bench, datasets):
        return None
    names = [name.strip() for name in datasets.split(",")]
    sources = distribution.local_source_cases(bench)
    if (
        distribution.operator_root(bench) is None
        and sources
        and set(names).issubset(sources)
    ):
        return (
            f"Incomplete public rebuild at {data_dir(bench=bench)}. "
            f"Set NBB_DATA or run nbb data install {bench}"
        )
    return "--datasets requires an explicit enforced --class"


def _check_setup(args: argparse.Namespace, tool_dir: Path) -> str | None:
    """Return why the check cannot start, or None; nothing here runs the tool."""
    bench_toml = ROOT / "benches" / args.bench / "bench.toml"
    datasets_problem = (
        _datasets_class_problem(args.bench, args.datasets)
        if args.datasets is not None and (not args.class_ or args.unenforced)
        else None
    )
    checks = [
        (not (tool_dir / "run.sh").is_file(), f"no run.sh in {tool_dir}"),
        (bool(args.report) and not args.core, "--report needs --core"),
        (datasets_problem is not None, datasets_problem or ""),
        (
            bool(args.report) and not Path(args.report).is_file(),
            f"no descriptor to report into: {args.report}",
        ),
        (not bench_toml.is_file(), f"no bench config: {bench_toml}"),
        (
            not has_python(runner.AGENT_ENV_DIR),
            (
                f"agent env missing: {runner.AGENT_ENV_DIR}"
                f" (pixi install --locked -e {runner.AGENT_ENV_DIR.name})"
            ),
        ),
    ]
    for failed, message in checks:
        if failed:
            return message
    try:
        submission.tool_capabilities(tool_dir, args.bench)
    except ValueError as error:
        return str(error)
    if args.report:
        problem = _report_problem(Path(args.report), tool_dir, args.bench)
        if problem is not None:
            return problem
    with bench_toml.open("rb") as fh:
        config = tomllib.load(fh)
    if not (args.core or args.datasets is not None):
        try:
            runner.select_datasets(
                argparse.Namespace(bench=args.bench, tier="dev"), config
            )
        except SystemExit as exc:  # the dev set is not installed
            return str(exc.code)
    return None


def cmd_check(args: argparse.Namespace) -> int:
    """Run a tool on the dev set, and with --core on every core dataset.

    Records stay out of the results store. Exit 0 when every run is ok, 1 when
    one is not, 2 when the check cannot start (a setup problem of the host).
    """
    tool_dir = Path(args.tool_dir).resolve()
    try:
        problem = _check_setup(args, tool_dir)
    except (OSError, ValueError) as error:
        return _setup_error(args, str(error))
    if problem is not None:
        return _setup_error(args, problem)
    with (ROOT / "benches" / args.bench / "bench.toml").open("rb") as fh:
        config = tomllib.load(fh)
    try:
        core_names = (
            _core_names(args.bench, config, args.datasets)
            if args.core or args.datasets is not None
            else []
        )
        core_classes = (
            _policy_core_classes(args.bench, core_names)
            if core_names and args.class_ is None
            else {}
        )
    except capabilities.ConfigurationHoldError as exc:
        _setup_error(args, str(exc))
        return capabilities.EXIT_CONFIGURATION_HOLD
    except (OSError, ValueError) as exc:
        return _setup_error(args, str(exc))
    try:
        rc = parse_class_option(args.class_)
    except ValueError as exc:
        return _setup_error(args, str(exc))
    if args.report and (rc.gpu_model or rc.gpu_uuid):
        _setup_error(args, "configuration hold: submission reports require a CPU class")
        return capabilities.EXIT_CONFIGURATION_HOLD
    try:
        unenforceable = _unenforceable([rc, *core_classes.values()])
    except ValueError as error:
        return _setup_error(args, str(error))
    if unenforceable and not args.unenforced:
        return _setup_error(
            args, "cannot enforce resources: " + "; ".join(unenforceable)
        )
    if unenforceable:
        print(
            "warning: caps not enforced: " + "; ".join(unenforceable), file=sys.stderr
        )
    enforced = not unenforceable
    if rc.gpu_model:
        try:
            rc.gpu_uuid = resolve_gpu_uuid(rc.gpu_model)
        except (RuntimeError, OSError, subprocess.SubprocessError) as exc:
            return _setup_error(args, str(exc))
    distinct_core_ids = list(
        dict.fromkeys(
            (core_classes.get(name, rc) if core_classes else rc).id()
            for name in core_names
        )
    )
    class_id = ", ".join(distinct_core_ids) if distinct_core_ids else rc.id()
    check_root = work_dir() / "check"
    check_root.mkdir(parents=True, exist_ok=True)
    check_dir = Path(tempfile.mkdtemp(prefix=f"{args.bench}-", dir=check_root))
    runs_dir = check_dir / "runs"
    try:
        dev_rows, core_rows = _run_checks(
            args,
            config,
            tool_dir,
            rc,
            runs_dir,
            core_names,
            core_classes,
            allow_uncapped=not enforced,
        )
    except capabilities.ConfigurationHoldError as exc:
        _setup_error(args, str(exc))
        return capabilities.EXIT_CONFIGURATION_HOLD
    except SystemExit as exc:
        # evaluate_tool and select_datasets abort with a message when the host cannot
        # run the tool (no memory cap, missing data); that is not a tool failure.
        if not isinstance(exc.code, str):
            raise
        return _setup_error(args, exc.code)
    all_rows = dev_rows + core_rows
    passed = bool(all_rows) and all(row["status"] == "ok" for row in all_rows)
    quality = (
        selfscore.category_quality(core_rows, config, core_names=core_names)
        if args.core
        else None
    )
    validation = None
    if args.report and passed:
        source_bench = config["bench"].get("source_bench", args.bench)
        manifest_config = config
        if source_bench != args.bench:
            with (ROOT / "benches" / source_bench / "bench.toml").open("rb") as stream:
                manifest_config = tomllib.load(stream)
        self_test = selfscore.build_self_test(
            config,
            tool_dir,
            class_id,
            core_rows,
            nbb_commit=selfscore.repo_commit(ROOT),
            data_manifests={
                args.bench: selfscore.installed_manifest_sha256(
                    manifest_config, data_dir(bench=source_bench)
                )
            },
            enforced=enforced,
            core_names=core_names,
        )
        selfscore.write_self_test(Path(args.report), self_test)
        try:
            validation = _validation(Path(args.report))
        except (OSError, ValueError) as exc:
            return _fail(str(exc))
    accepted = passed and not (validation and validation.errors)
    if args.json:
        scores = [(row, "dev", None) for row in dev_rows] + [
            (
                row,
                config["datasets"][row["dataset"]]["tier"],
                selfscore.dataset_quality(row),
            )
            for row in core_rows
        ]
        print(
            _check_json(
                args,
                class_id,
                scores,
                runs_dir,
                passed=accepted,
                quality=quality,
                validation=validation,
            )
        )
    else:
        _print_check(
            dev_rows + core_rows,
            core_rows,
            quality,
            len(core_names),
            class_id,
            enforced=enforced,
        )
        print(f"check {'passed' if passed else 'failed'}; records: {runs_dir}")
        if validation is not None:
            _print_validation(validation)
    return 0 if accepted else 1


def _standing_label(row: dict) -> str:
    """Label a standings row; an established tool carries its kind."""
    return (
        f"established: {row['label']}" if row["kind"] == "established" else row["label"]
    )


def cmd_standings(args: argparse.Namespace) -> int:
    """Print a category's Software Ranking; place --quality by quality alone."""
    if not (ROOT / "benches" / args.bench / "bench.toml").is_file():
        return _fail(f"no bench config: {ROOT / 'benches' / args.bench / 'bench.toml'}")
    try:
        result, digest = standings.feed_standings(
            args.feed or standings.default_feed(), args.bench
        )
    except (standings.StandingsError, OSError, ValueError) as exc:
        return _fail(f"standings failed: {exc}")
    rows = result["rows"]
    rank = ranked_of = None
    if args.quality is not None:
        with (ROOT / "benches" / args.bench / "bench.toml").open("rb") as stream:
            config = tomllib.load(stream)
        policy = ROOT / "config" / "policy.yaml"
        if not selfscore.public_matches_official(
            config, selfscore.read_core_tiers(policy)
        ):
            return _fail(
                "the public self-check and official ranking use different panels. "
                "Omit --quality to view standings."
            )
        rank, ranked_of = standings.quality_placement(args.quality, rows)
    if args.json:
        payload = dict(result)
        if args.top is not None:
            payload["rows"] = rows[: args.top]
        if rank is not None:
            payload["rank"] = rank
        if getattr(args, "targets", False):
            payload["targets"] = standings.admission_targets(rows)
        print(json.dumps(payload))
        return 0
    print(f"feed {result['generated_at'] or 'unknown'} · sha256 {digest[:12]}")
    limit = 10 if args.top is None else args.top
    for row in rows[:limit]:
        quality = "-" if row["quality"] is None else f"{row['quality']:.1f}"
        combined = "-" if row["combined"] is None else f"{row['combined']:.1f}"
        scores = f"{combined:>5}  {quality:>5}"
        print(f"{row['rank']:>3d}  {scores}  {_standing_label(row)}")
    if rank is not None:
        print(
            f"quality {args.quality:.12g} would rank {rank} of {ranked_of} by quality"
        )
        if getattr(args, "wall_s", None) is not None:
            eligible, reason = standings.meets_listing_criteria(
                args.quality, args.wall_s, rows
            )
            verdict = "meets threshold" if eligible else "below threshold"
            print(f"local estimate: {verdict} ({reason})")
    if getattr(args, "targets", False):
        targets = standings.admission_targets(rows)
        if targets is None:
            print("listing targets unavailable. Rank 1 needs Quality and wall time.")
        else:
            print(
                f"rank 1 by Combined: quality {targets['best_quality']:.12g} "
                f"and wall_s {targets['quality_path_max_wall_s']:.12g}s"
            )
            for path in ("quality", "speed"):
                minimum = targets[f"{path}_path_min_quality"]
                maximum = targets[f"{path}_path_max_wall_s"]
                if minimum is None:
                    print("quality path unavailable. The leader scores 100.")
                    continue
                operator = ">" if path == "quality" and minimum == 0 else ">="
                print(
                    f"{path} path: quality {operator} {minimum:.12g} "
                    f"and wall_s <= {maximum:.12g}s"
                )
    return 0






AGENT_PATH_FIELDS = (
    "submission_descriptor",
    "source_development_receipt",
    "prompt_path",
    "repair_prompt_path",
    "frozen_submission_manifest",
)
AGENT_PATH_LISTS = ("source_development_receipts",)  # campaign producers write a list
BUILDER_PATH_FIELDS = ("development_receipt",)  # and one receipt per builder
























def _doctor_data_status(
    bench: str,
    config: dict,
    data_root: Path,
    *,
    policy_tiers: list[str] | None,
    host_cpu_datasets: set[str] | None,
) -> tuple[bool, str]:
    """Return `(data_ok, detail)` separating processed readiness from raw pins."""
    downloads = data_root / "raw" / "downloads"
    pins = [
        (downloads / fname, nbytes) for _, fname, nbytes, _ in _pinned_sources(config)
    ]
    raw_present = sum(
        1 for path, nbytes in pins if path.is_file() and path.stat().st_size == nbytes
    )
    release = config["bench"].get("data_release")
    bundle_ready = (
        bool(release) and (data_root / ".nbb" / "ready" / f"{release}.json").is_file()
    )
    if bundle_ready:
        if distribution.local_source_cases(bench):
            detail = (
                f"legacy prepared bundle {release} at {data_root}; "
                "remove it or use a fresh --output directory with "
                f"nbb data install {bench}"
            )
            return False, detail
        manifest = data_root / ".nbb" / "manifests" / f"{release}.json"
        if not manifest.is_file():
            return False, f"invalid bundle manifest, run nbb data install {bench}"
        return True, f"data bundle {release} ready"

    operator = distribution.operator_root(bench)
    roots = [r for r in (data_root, operator) if r is not None]
    dev_set = config["bench"].get("dev_set")
    dev_ok = (
        True
        if not dev_set
        else any((r / "processed" / bench / "dev" / dev_set).is_dir() for r in roots)
    )
    if policy_tiers is None:
        expected = list(config.get("datasets", {}))
    elif operator is not None:
        expected = selfscore.core_dataset_names(
            config, policy_tiers, include_internal=True
        )
    else:
        expected = selfscore.local_dataset_names(config, policy_tiers)
    if not expected:
        return False, "no ranked datasets available in this kit"
    required_receipts = [f"dev/{dev_set}", *expected] if dev_set else list(expected)
    local_receipt_ok = False
    if operator is None and distribution.local_source_cases(bench):
        if not distribution.rebuilt_cases(data_root, bench, required_receipts):
            return (
                False,
                f"incomplete install at {data_root}, run nbb data install {bench}",
            )
        local_receipt_ok = True
    proc_present = {
        name
        for name in expected
        if any((r / "processed" / bench / name).is_dir() for r in roots)
    }
    raw_note = (
        "local receipt verified"
        if local_receipt_ok
        else (
            f"raw rebuild pins {raw_present}/{len(pins)}"
            if pins
            else "workflow-generated only"
        )
    )
    if proc_present:
        total = len(expected)
        if dev_ok and len(proc_present) == total:
            return True, f"processed {total}/{total} ready, {raw_note}"
        if dev_ok and host_cpu_datasets and host_cpu_datasets.issubset(proc_present):
            local_n = len(host_cpu_datasets)
            remote_n = total - local_n
            summary = (
                f"processed {len(proc_present)}/{total} "
                f"({local_n}/{local_n} local, {remote_n} remote), {raw_note}"
            )
            return True, summary
        dev_tag = "dev ok" if dev_ok else "dev missing"
        return (
            False,
            f"processed {len(proc_present)}/{total} ({dev_tag}), {raw_note}",
        )
    raw_ok = bool(pins) and raw_present == len(pins)
    return (
        raw_ok,
        f"raw pins {raw_present}/{len(pins)}"
        + ("" if pins else " (workflow-generated only)"),
    )


def _doctor_env_status(
    bench_name: str, env: str, *, has_cuda: bool
) -> tuple[bool, str]:
    """Return `(env_ok, detail)` checking category and required scorer envs."""
    envs_dir = ROOT / ".pixi" / "envs"
    if bench_name == "binning":
        if has_python(envs_dir / env):
            return True, "env installed"
        if has_python(envs_dir / "binning-cpu"):
            return True, "env installed (binning-cpu)"
        recommended = env if has_cuda else "binning-cpu"
        return False, f"env missing: pixi install --locked -e {recommended}"
    required = (
        (env, "variantcalling-happy") if bench_name == "variantcalling" else (env,)
    )
    missing = [name for name in required if not has_python(envs_dir / name)]
    if not missing:
        return True, "env installed"
    flags = " ".join(f"-e {name}" for name in missing)
    return False, f"env missing: pixi install --locked {flags}"


def cmd_doctor(args) -> int:
    """Check local prerequisites and, by default, resource enforcement."""
    import ctypes

    def line(name, ok, detail=""):
        print(f"{'ok' if ok else 'absent':8s} {name}" + (f" ({detail})" if detail else ""))

    resource = parse_class_option(None)
    policy_path = ROOT / "config" / "policy.yaml"
    policy_tiers: list[str] | None = None
    host_cpu_by_bench: dict[str, set[str]] = {}
    if policy_path.is_file():
        policy_tiers = selfscore.read_core_tiers(policy_path)
        for entry in selfscore.read_evaluation_settings(policy_path):
            bench = entry["bench"]
            if entry.get("gpu") is not None or (args.bench and bench != args.bench):
                continue
            resource.threads = max(resource.threads, entry["threads"])
            if entry.get("host") == resource.host:
                host_cpu_by_bench.setdefault(bench, set()).add(entry["dataset"])

    try:
        problems = resource.check()
    except ValueError as error:
        line("CPU selection", False, str(error))
        return EXIT_SETUP
    taskset = shutil.which("taskset")
    line("taskset", bool(taskset), taskset or "install util-linux")
    line(
        f"systemd user scope, memory delegation and {resource.threads} CPUs",
        not problems,
        "; ".join(problems),
    )
    peak = Path(f"/sys/fs/cgroup/user.slice/user-{os.getuid()}.slice/memory.peak")
    line("cgroup memory.peak", peak.is_file(), str(peak))
    enforce = not problems and peak.is_file()
    gpus = []
    if shutil.which("nvidia-smi"):
        try:
            out = subprocess.run(["nvidia-smi", "--query-gpu=name", "--format=csv,noheader"],
                                 capture_output=True, text=True, timeout=30)
            if out.returncode == 0:
                gpus = [
                    name.strip() for name in out.stdout.splitlines() if name.strip()
                ]
        except (OSError, subprocess.TimeoutExpired):
            pass
    line("nvidia-smi (optional for CPU runs)", bool(gpus), ", ".join(gpus))
    try:
        cuda = ctypes.CDLL("libcuda.so.1").cuInit(0) == 0
    except OSError:
        cuda = False
    line("CUDA driver (optional for CPU runs)", cuda)
    bwrap, failure = sandbox.bwrap_path(), sandbox.probe_bwrap()
    line(
        "bubblewrap sandbox",
        failure is None,
        bwrap
        if failure is None
        else (f"{bwrap}: {failure}. Check NBB_BWRAP and user namespace permissions"),
    )
    agent_ok = has_python(runner.AGENT_ENV_DIR)
    line(
        f"agent env (pixi install --locked -e {runner.AGENT_ENV_DIR.name})",
        agent_ok,
        str(runner.AGENT_ENV_DIR),
    )

    ready, total = 0, 0
    for bench_toml in sorted(ROOT.glob("benches/*/bench.toml")):
        bench_name = bench_toml.parent.name
        if args.bench and bench_name != args.bench:
            continue
        with open(bench_toml, "rb") as fh:
            config = tomllib.load(fh)
        env = config["bench"]["env"]
        env_ok, env_text = _doctor_env_status(bench_name, env, has_cuda=cuda)
        try:
            data_ok, data_text = _doctor_data_status(
                bench_name,
                config,
                data_dir(bench=bench_name),
                policy_tiers=policy_tiers,
                host_cpu_datasets=host_cpu_by_bench.get(bench_name),
            )
        except (OSError, ValueError) as error:
            data_ok, data_text = False, str(error)
        total += 1
        ready += env_ok and data_ok
        line(
            f"bench {bench_name}",
            env_ok and data_ok,
            f"{env_text}, {data_text}",
        )
    local_ok = bool(taskset) and failure is None and agent_ok and ready == total > 0
    if not local_ok:
        verdict = "missing local prerequisites"
    elif enforce:
        verdict = "ready to enforce resource classes"
    elif args.unenforced:
        verdict = "ready for local checks without enforced resource classes"
    else:
        verdict = "CANNOT enforce resource classes"
        print("For local testing only, add --unenforced to nbb doctor and nbb check.")
    print(f"doctor verdict: {verdict}; {ready}/{total} benches have their env and data")
    return 0 if local_ok and (enforce or args.unenforced) else EXIT_SETUP


_UPSTREAM = re.compile(r"(https://[^@\s]+)@([0-9a-f]{40})(?::(.+))?")


def _builder(value: str) -> dict:
    """Parse MODEL[:EFFORT]."""
    model, colon, effort = value.rpartition(":")
    # A local model tag such as qwen3:32b is part of the model ID.
    if not colon or re.fullmatch(
        r"\d+(?:\.\d+)?[bm](?:[-.]\S+)?", effort, re.IGNORECASE
    ):
        model, effort = value, ""
    if not model.strip():
        raise ValueError(f"--builder {value!r} needs a model name")
    return {"model": model, "effort": effort or None}


def _harness(value: str) -> dict:
    """Parse NAME@VERSION."""
    name, _, version = value.partition("@")
    if not name or not version:
        raise ValueError(f"--harness {value!r} must look like NAME@VERSION")
    return {"name": name, "version": version}


def _upstream(value: str | None) -> dict | None:
    """Parse URL@COMMIT[:PATH]; None when no upstream was given."""
    if value is None:
        return None
    match = _UPSTREAM.fullmatch(value)
    if match is None:
        raise ValueError(
            f"--upstream {value!r} must look like https://HOST/REPO@COMMIT[:PATH]"
        )
    return {"repo": match[1], "commit": match[2], "path": match[3] or "."}


def _seconds(hours: float, flag: str, *, positive: bool) -> int:
    """Convert hours to whole seconds; the value must be above 0 or at least 0."""
    if hours < 0 or (positive and hours == 0):
        raise ValueError(f"{flag} must be {'above' if positive else 'at least'} 0")
    return round(hours * 3600)


def _new_descriptor(args: argparse.Namespace, tool_dir: Path) -> dict:
    """Build a schema-2 descriptor from the `submission init` options."""
    descriptor = {
        "schema_version": submission.SCHEMA_VERSION,
        "catalog_key": f"{args.bench}/agent/{args.name}",
        "tool_path": args.tool_path,
        "artifact_sha256": audit.artifact_sha256(tool_dir),
        "builders": [_builder(value) for value in args.builder],
        "harness": _harness(args.harness),
        "development": {
            "budget_s": _seconds(args.budget_h, "--budget-h", positive=True),
            "used_s": _seconds(args.used_h, "--used-h", positive=False),
            "network": args.net,
            "data": args.data,
        },
        "license": args.license,
        "device": "cpu",
        "upstream": _upstream(args.upstream),
    }
    for key in ("summary", "algorithm"):
        if getattr(args, key) is not None:
            descriptor[key] = getattr(args, key)
    return descriptor


def cmd_submission_init(args: argparse.Namespace) -> int:
    """`nbb submission init`: write DIR/biocode-arena.json for the tool DIR/PATH."""
    if not (ROOT / "benches" / args.bench / "bench.toml").is_file():
        return _fail(f"no bench config: {ROOT / 'benches' / args.bench / 'bench.toml'}")
    if not submission.is_valid_name(args.name):
        return _fail(f"name {args.name!r} must match [a-z0-9][a-z0-9._-]{{0,63}}")
    conflict = submission.name_conflict(args.bench, args.name, ROOT)
    if conflict is not None:
        return _fail(conflict)
    path = Path(args.repo) / submission.DESCRIPTOR_NAME
    try:
        tool_dir = submission.tool_directory(path, {"tool_path": args.tool_path})
    except ValueError as exc:
        return _fail(str(exc))
    if not (tool_dir / "run.sh").is_file():
        return _fail(f"no run.sh in {tool_dir}")
    if path.exists():
        return _fail(f"{path} already exists; not overwriting it")
    try:
        descriptor = _new_descriptor(args, tool_dir)
    except ValueError as exc:
        return _fail(str(exc))
    path.write_text(json.dumps(descriptor, indent=2) + "\n", encoding="utf-8")
    print(path)
    return 0


def cmd_submission_validate(args: argparse.Namespace) -> int:
    """`nbb submission validate`: list what stops a descriptor from being submitted."""
    return _validate_descriptor(Path(args.descriptor))


def _validate_descriptor(path: Path) -> int:
    """Print the errors and warnings of the descriptor at path; return the exit code.

    Exit 0 when valid, 1 when it has errors, 2 when it cannot be read or its
    bench is unknown.
    """
    try:
        validation = _validation(path)
    except (OSError, ValueError) as exc:
        return _fail(str(exc))
    _print_validation(validation)
    return 1 if validation.errors else 0


def _print_validation(validation: Validation) -> None:
    """Print a validation: error lines, warning lines, then its summary line."""
    for error in validation.errors:
        print(f"error: {error}")
    for warning in validation.warnings:
        print(f"warning: {warning}")
    print(validation.summary)


def _validation(path: Path) -> Validation:
    """Find what stops the descriptor at path from being submitted.

    The bench and the name come from its catalog_key, the tool directory from
    its tool_path.

    Raises:
        OSError: The descriptor cannot be read.
        ValueError: It is not a JSON object, its catalog_key is malformed, or
            its bench is unknown.
    """
    descriptor = submission.load(path)
    bench, name = submission.catalog_name(descriptor)
    if not (ROOT / "benches" / bench / "bench.toml").is_file():
        raise ValueError(f"no bench config: {ROOT / 'benches' / bench / 'bench.toml'}")
    try:
        tool_dir = submission.tool_directory(path, descriptor)
    except ValueError as exc:
        return Validation([str(exc)], [], "1 errors")
    errors = submission.problems(descriptor, tool_dir, bench, name)
    # origin/main, not this checkout: a new file here cannot vouch for its name.
    conflict = submission.name_conflict(bench, name, ROOT, ref="origin/main")
    if conflict is not None:
        errors.insert(0, conflict)
    warnings = submission.warnings(descriptor, tool_dir, bench)
    if errors:
        return Validation(errors, warnings, f"{len(errors)} errors")
    quality = (descriptor.get("self_test") or {}).get("quality")
    text = f"{quality:.1f}" if isinstance(quality, (int, float)) else "n/a"
    summary = (
        f"valid: {bench}/{name} · artifact {descriptor['artifact_sha256'][:8]} "
        f"· self_test quality {text}"
    )
    return Validation([], warnings, summary)


def main(argv=None):
    localenv.load()
    parser = argparse.ArgumentParser(prog="nbb", description="BioCode Arena benchmark harness")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    data = sub.add_parser("data", help="list, install, or verify one or more benchmark categories")
    modes = data.add_subparsers(dest="action", required=True)
    data.set_defaults(func=cmd_data)
    listing = modes.add_parser("list", help="show coverage and transfer sizes offline")
    listing.add_argument("category", nargs="?")
    install = modes.add_parser("install", help="install one or more benchmark categories and verify them")
    install.add_argument(
        "categories",
        nargs="+",
        metavar="CATEGORY",
        help="one or more category names, or 'all' for every category",
    )
    install.add_argument(
        "--output",
        type=Path,
        help="base directory for per-category data roots (<output>/<category>)",
    )
    verify = modes.add_parser(
        "verify", help="check installed data offline without running tools"
    )
    verify.add_argument(
        "categories",
        nargs="+",
        metavar="CATEGORY",
        help="one or more category names, or 'all' for every category",
    )
    verify.add_argument(
        "--output",
        type=Path,
        help="base directory for per-category data roots (<output>/<category>)",
    )

    p = sub.add_parser(
        "fetch",
        help="list categories or rebuild selected public datasets from upstream sources",
    )
    p.add_argument("benches", nargs="*", metavar="BENCH")
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--list", action="store_const", dest="func", const=cmd_list_categories)
    mode.add_argument("--rebuild", action="store_true")
    mode.add_argument("--check", action="store_true")
    p.add_argument("--keep-parts", action="store_true")
    p.add_argument("--download-workers", type=int, choices=range(1, 9), default=1)
    p.set_defaults(func=cmd_fetch)

    p = sub.add_parser("baseline", help="run established baseline tools locally for comparison")
    p.add_argument("bench")
    p.add_argument("--tools", help="comma list, or 'all' for every baseline in bench.toml")
    g = p.add_mutually_exclusive_group()
    g.add_argument("--datasets", help="comma list of dataset IDs")
    g.add_argument("--tier", choices=["dev", "easy", "medium", "hard"])
    p.add_argument("--dataset-dir", dest="dataset_dir", metavar="NAME")
    p.add_argument("--class", dest="class_", help="resource class to enforce (default 8c-64g@<this host>)")
    p.add_argument("--replicates", type=int, default=1)
    p.add_argument("--replicate", type=int)
    p.add_argument("--assigned-replicates", help=argparse.SUPPRESS)
    p.add_argument("--trace-mode", choices=runner.TRACE_PROTOCOLS, default="none")
    p.add_argument("--runs-dir", dest="runs_dir")
    p.add_argument("--complete-policy-excluded", action="store_true", help=argparse.SUPPRESS)
    p.add_argument("--extend-from", type=Path, help=argparse.SUPPRESS)
    p.add_argument("--record-policy-excluded", action="store_true", help=argparse.SUPPRESS)
    p.set_defaults(func=cmd_baseline)

    p = sub.add_parser(
        "check",
        help="score a tool on dev and core datasets and optionally write biocode-arena.json",
    )
    p.add_argument("bench")
    p.add_argument("tool_dir", metavar="TOOL_DIR")
    p.add_argument(
        "--class",
        dest="class_",
        help="override the default 8c-64g dev class and per-dataset ranked CPU classes",
    )
    p.add_argument(
        "--core",
        action="store_true",
        help="run dev plus ranked datasets available through nbb data install",
    )
    p.add_argument(
        "--datasets",
        metavar="CASE[,CASE...]",
        help="score named ranked cases (may be combined with --core --report)",
    )
    p.add_argument("--json", action="store_true", help="print one JSON summary line")
    p.add_argument("--report", metavar="DESCRIPTOR", help="write self_test into biocode-arena.json and validate")
    p.add_argument("--unenforced", action="store_true", help="run without systemd caps when unsupported")
    p.add_argument("--trace-mode", choices=runner.TRACE_PROTOCOLS, default="none")
    p.set_defaults(func=cmd_check)

    p = sub.add_parser(
        "standings",
        help="show live Software Ranking and check two-path Speed/Quality submission thresholds",
    )
    p.add_argument("bench")
    p.add_argument("--feed", metavar="PATH_OR_URL")
    p.add_argument("--top", type=int, default=None)
    p.add_argument("--quality", type=float)
    p.add_argument("--wall-s", type=float)
    p.add_argument("--targets", action="store_true")
    p.add_argument("--json", action="store_true")
    p.set_defaults(func=cmd_standings)

    p = sub.add_parser("submission", help="create and validate a tool submission descriptor")
    actions = p.add_subparsers(dest="submission_command", required=True)
    q = actions.add_parser("init", help="write DIR/biocode-arena.json for DIR/PATH")
    q.add_argument("bench")
    q.add_argument("name")
    q.add_argument("--repo", required=True, metavar="DIR")
    q.add_argument("--tool-path", required=True, metavar="PATH")
    q.add_argument("--builder", action="append", required=True, metavar="MODEL[:EFFORT]")
    q.add_argument("--harness", required=True, metavar="NAME@VERSION")
    q.add_argument("--budget-h", type=float, required=True)
    q.add_argument("--used-h", type=float, required=True)
    q.add_argument("--net", required=True, choices=submission.NETWORKS)
    q.add_argument("--data", required=True)
    q.add_argument("--license", required=True)
    q.add_argument("--upstream", metavar="URL@COMMIT[:PATH]")
    q.add_argument("--summary")
    q.add_argument("--algorithm")
    q.set_defaults(func=cmd_submission_init)
    q = actions.add_parser("validate", help="validate a biocode-arena.json descriptor and tool directory")
    q.add_argument("descriptor", metavar="DESCRIPTOR")
    q.set_defaults(func=cmd_submission_validate)

    categories = sorted(path.parent.name for path in ROOT.glob("benches/*/bench.toml"))
    p = sub.add_parser("doctor", help="check bubblewrap, cgroup limits, environments, and data")
    p.add_argument("bench", nargs="?", choices=categories)
    p.add_argument(
        "--unenforced",
        action="store_true",
        help="allow missing resource controls but still require the sandbox",
    )
    p.set_defaults(func=cmd_doctor)

    args = parser.parse_args(argv)
    raise SystemExit(args.func(args) or 0)


if __name__ == "__main__":
    main()
