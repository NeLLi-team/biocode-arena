"""Resource-capped execution for nbb benchmark runs.

Enforcement model, measured on nelli-gpu (cgroups v2, user slice with
"cpu memory pids" delegated, no cpuset):

- CPU pin: taskset -c INSIDE the systemd scope.  systemd -p AllowedCPUs is
  silently ignored for users (cpuset not delegated), and taskset outside
  systemd-run is dropped when systemd re-spawns the payload.
- Thread count: CPUQuota only throttles, so thread env vars carry the count.
- Memory: the runner re-execs inside a `systemd-run --user --scope
  -p Delegate=yes` scope, moves itself into a "runner" leaf cgroup, enables
  +memory on the scope, and creates a capped "payload" child cgroup for the
  tool.  payload/memory.peak is the truth for tree RSS; GNU time max-RSS
  under-reports process trees (max over children, not the sum).
- CPU quota and process count: the scope also enables +cpu and +pids when it
  lists them, and the payload gets cpu.max = <threads> cores and a fixed
  pids.max.  A tool can change its own taskset mask; it cannot raise a cgroup
  limit set above it.  A compliant tool on N pinned cores never reaches the
  quota, so timing does not change.
- Never ulimit -v: it breaks CUDA, the JVM, and arena allocators.
- Wall cap: GNU timeout --kill-after=60 inside the child cgroup.
"""

import argparse
import json
import math
import os
import re
import shutil
import socket
import subprocess
import sys
import time
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass
from datetime import datetime
from functools import cache
from pathlib import Path

THREAD_ENV_VARS = (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "RAYON_NUM_THREADS",
    "POLARS_MAX_THREADS",
)
WARM_CHUNK = 1 << 24  # 16 MB reads for the warm-cache pass
CGROUP_ROOT = Path("/sys/fs/cgroup")
PROC_SELF_CGROUP = Path("/proc/self/cgroup")
CPU_PERIOD_US = 100_000  # cpu.max period; the quota is threads * one period
PAYLOAD_PIDS_MAX = 4096  # far above any tool's process tree, below a fork bomb
DEFAULT_CLASS = "8c-64g"  # the class of a `--class` option left out, on this host
# Properties of the systemd scope that holds a payload. ResourceClass.check()
# probes with the same list, so it fails exactly when the real launch would.
# ManagedOOMPreference=omit: systemd-oomd kills on PSI memory PRESSURE, not on
# usage, so it will kill a payload that never approaches its cgroup cap --
# measured, SemiBin2 at 32.8 GB of a 64 GB cap, killed for "77.05% > 50.00% for
# > 20s with reclaim activity". A memory-churning tool drives pressure up even
# with plenty of RAM free, so the kill lands on whichever benchmark is working
# hardest and is not reproducible. This harness enforces its own memory cap;
# oomd second-guessing it only makes runs vanish. systemd before 247 does not
# know the property, and then no capped run can start.
SCOPE_PROPERTIES = ("Delegate=yes", "ManagedOOMPreference=omit")


class GpuBusyError(RuntimeError):
    """Another process uses the GPU, so a timed run on it would be unfair."""


def _now() -> str:
    return datetime.now().astimezone().isoformat(timespec="seconds")


def _available_cores() -> set[int]:
    """Validate an optional taskset CPU list against the process allocation."""
    allowed = os.sched_getaffinity(0)
    override = os.environ.get("NBB_CORES")
    if not override:
        return allowed
    selected: set[int] = set()
    for item in override.split(","):
        match = re.fullmatch(r"([0-9]+)(?:-([0-9]+)(?::([0-9]+))?)?", item)
        if not match:
            raise ValueError(f"invalid NBB_CORES entry {item!r}")
        first = int(match[1])
        last = int(match[2] or first)
        step = int(match[3] or 1)
        if first > last or step == 0:
            raise ValueError(f"invalid NBB_CORES range {item!r}")
        for cpu in range(first, last + 1, step):
            if cpu not in allowed:
                raise ValueError(f"NBB_CORES selects CPU {cpu} outside the allocation")
            selected.add(cpu)
    return selected


def pick_cores(threads: int) -> str:
    """Select at most the class's CPU count from the allocated CPUs."""
    cores = _available_cores()
    override = os.environ.get("NBB_CORES")
    if override and len(cores) <= threads:
        return override
    return ",".join(map(str, sorted(cores)[:threads]))


def parse_class_option(value: str | None) -> "ResourceClass":
    """Turn a user-supplied `--class` value into a ResourceClass.

    None means DEFAULT_CLASS on this host, and a value without `@` gets this
    host. Stored classes (campaign plans, the leaderboard policy) go through
    ResourceClass.parse, which needs the host: a bare class in a frozen plan
    would mean another machine on each machine that read it.

    Raises:
        ValueError: The value is not a resource class.
    """
    if value is None:
        value = DEFAULT_CLASS
    if "@" not in value:
        value = f"{value}@{socket.gethostname()}"
    return ResourceClass.parse(value)


def _use_dori_slurm(rc: "ResourceClass") -> bool:
    """Standalone harness runs locally via systemd user scopes."""
    return False


@dataclass
class ResourceClass:
    threads: int
    mem_gb: float | None
    gpu_model: str | None
    gpu_uuid: str | None  # not in the class string; filled by the caller
    host: str

    @classmethod
    def parse(cls, s: str) -> "ResourceClass":
        """Parse "8c-64g@nelli-gpu" or "8c-64g-rtxpro6000@nelli-gpu".

        Mem "?" means uncapped (None). The host is required: a class that is
        stored or compared must mean the same on every machine.
        """
        try:
            left, host = s.split("@")
        except ValueError:
            raise ValueError(f"bad resource class {s!r}: need exactly one @") from None
        if not host:
            raise ValueError(f"bad resource class {s!r}: missing host after @")
        parts = left.split("-", 2)
        if len(parts) < 2 or not parts[0].endswith("c") or not parts[1].endswith("g"):
            raise ValueError(
                f"bad resource class {s!r}: want <N>c-<M|?>g[-<gpumodel>]@<host>"
            )
        threads = int(parts[0][:-1])
        mem = parts[1][:-1]
        mem_gb = None if mem == "?" else int(mem)
        gpu_model = parts[2] if len(parts) == 3 else None
        return cls(threads=threads, mem_gb=mem_gb, gpu_model=gpu_model, gpu_uuid=None, host=host)

    def id(self) -> str:
        if self.mem_gb is None:
            mem = "?"
        elif float(self.mem_gb).is_integer():
            mem = str(int(self.mem_gb))
        else:
            mem = str(self.mem_gb)
        gpu = f"-{self.gpu_model}" if self.gpu_model else ""
        return f"{self.threads}c-{mem}g{gpu}@{self.host}"

    def check(self) -> list[str]:
        """Problems that stop this box from enforcing the class ([] = enforceable)."""
        if _use_dori_slurm(self):
            return []
        problems = []
        ctrl = Path(f"/sys/fs/cgroup/user.slice/user-{os.getuid()}.slice/cgroup.controllers")
        try:
            if "memory" not in ctrl.read_text().split():
                problems.append(f"memory controller not delegated in {ctrl}")
        except OSError as e:
            problems.append(f"cannot read {ctrl}: {e}")
        if shutil.which("taskset") is None:
            problems.append("taskset not found")
        available = len(_available_cores())
        if available < self.threads:
            problems.append(f"{available} CPUs available, class needs {self.threads}")
        probe = _systemd_scope(["true"])
        try:
            p = subprocess.run(
                probe, capture_output=True, text=True, timeout=30, check=False
            )
            if p.returncode != 0:
                problems.append(
                    f"{' '.join(probe[: probe.index('--quiet')])} failed "
                    f"rc={p.returncode}: {p.stderr.strip()}"
                )
        except (OSError, subprocess.TimeoutExpired) as e:
            problems.append(f"systemd-run probe failed: {e}")
        host = socket.gethostname()
        if host != self.host:
            problems.append(f"host is {host}, class wants {self.host}")
        return problems


@dataclass
class Measurement:
    wall_s: float
    cpu_s: float
    peak_rss_bytes: int          # cgroup memory.peak of the payload tree
    status: str                  # "ok" | "timeout" | "oom" | "crash"
    rc: int                      # payload exit code (negative = killed by signal)
    gpu_util_mean: float | None
    gpu_mem_peak_mb: int | None
    cores: str
    started: str
    ended: str
    mem_capped: bool             # False when the systemd-run fallback ran uncapped
    gpu_info: dict | None = None  # static GPU facts; outer-only, never in the inner json
    kill_evidence: dict | None = None  # why a non-ok payload died; None when it exited 0
    accounting: dict | None = None  # backend, measurement boundary, scheduler/cap evidence

    mounts: list | dict | None = None

    @property
    def payload_wall_s(self):
        return (self.accounting or {}).get("payload_wall_s", self.wall_s)


_SIGNALS = {9: "SIGKILL", 15: "SIGTERM", 6: "SIGABRT", 11: "SIGSEGV", 7: "SIGBUS"}


def _kill_evidence(payload_cg, code: int) -> dict:
    """Why a payload died, read at the moment it died.

    rc=-9 with no cgroup oom_kill is exactly the case this exists for: the
    record said "crash" and nothing more, so nothing could separate a tool
    fault from the machine intervening (systemd-oomd acts on memory
    pressure, not on the cgroup cap, and leaves no mark on the cgroup).

    The cgroup reads are local files and always run. The journal probe
    runs ONLY for that unexplained-SIGKILL case, and reports a count for
    THIS scope, never journal text: those lines carry other processes'
    command lines and would be a leak in a file anyone may read. Matching
    the scope also stops the misattribution this collector exists to
    prevent -- an unrelated oomd kill in the same minute is not evidence
    about this payload. Every probe is best-effort and must never raise;
    it runs while already reporting a failure."""
    ev: dict = {}
    if code < 0:
        ev["signal"] = _SIGNALS.get(-code, f"signal {-code}")
    oom_kill = None
    if payload_cg is not None:
        for name in ("memory.events", "memory.events.local"):
            try:
                ev[name] = {k: int(v) for k, _, v in
                            (l.partition(" ") for l in
                             (payload_cg / name).read_text().splitlines())}
            except (OSError, ValueError):
                pass
        oom_kill = ev.get("memory.events", {}).get("oom_kill")
        try:  # the cap, to compare against the Measurement's peak_rss_bytes
            ev["memory.max"] = (payload_cg / "memory.max").read_text().strip()
        except OSError:
            pass
    if code == -9 and oom_kill == 0:
        ev["unexplained_sigkill"] = True
        try:
            # The transient scope, not the "runner" leaf below it: the leaf
            # name is shared by every run and would match nothing useful.
            parts = Path("/proc/self/cgroup").read_text().strip().split("/")
            scope = next((c for c in reversed(parts) if c.endswith(".scope")), "")
            ev["scope"] = scope or "unknown"
            # No --user: systemd-oomd is a system service and logs there,
            # which is why a --user probe reported zero while oomd was in
            # fact killing this very scope. Select it by syslog identifier,
            # not by grepping for "oomd": the message body is "Killed
            # /user.slice/...", which does not contain the daemon's name.
            out = subprocess.run(
                ["journalctl", "-S", "-10min", "--no-pager", "-o", "cat",
                 "-n", "2000", "-t", "systemd-oomd"],
                capture_output=True, text=True, timeout=15, errors="replace")
            # journalctl -g exits 1 when nothing matched; that is an answer,
            # not a failure, and the two must not look alike.
            ev["oomd_probe"] = ("ok" if out.returncode in (0, 1)
                                else f"failed rc={out.returncode}")
            # Count only lines naming THIS scope: an oomd kill elsewhere in
            # the same minute says nothing about this payload, and reading
            # one as evidence is the misattribution this probe exists to
            # prevent.
            ev["oomd_killed_this_scope"] = sum(
                1 for l in out.stdout.splitlines() if scope and scope in l)
        except (OSError, subprocess.SubprocessError):
            ev["oomd_probe"] = "failed"
    return ev


def _reduce_gpu_csv(path: Path) -> tuple[float | None, int | None]:
    utils, mems = [], []
    try:
        lines = path.read_text().splitlines()
    except OSError:
        return None, None
    for line in lines:
        try:
            u, m = line.split(",")
            utils.append(float(u))
            mems.append(int(m))
        except ValueError:
            continue
    if not utils:
        return None, None
    return round(sum(utils) / len(utils), 1), max(mems)


def resolve_gpu_uuid(model: str) -> str:
    """Resolve a matching GPU, honoring an exact NBB_GPU_UUID override.

    Case-insensitive substring match with non-alphanumerics dropped, so
    "rtxpro6000" matches "RTX PRO 6000 ...".  A name containing "pro" only
    matches a token that also contains "pro": "a6000" picks the RTX A6000,
    never a PRO 6000 row. Without an override, select the first match.
    """
    requested = os.environ.get("NBB_GPU_UUID")
    out = subprocess.run(
        ["nvidia-smi", "--query-gpu=uuid,name,index", "--format=csv,noheader"],
        capture_output=True, text=True, timeout=30, check=True).stdout
    token = "".join(c for c in model.lower() if c.isalnum())
    for line in out.splitlines():
        parts = [p.strip() for p in line.split(",")]
        if len(parts) < 2:
            continue
        if requested is not None and parts[0] != requested:
            continue
        name = "".join(c for c in parts[1].lower() if c.isalnum())
        if token in name and ("pro" not in name or "pro" in token):
            return parts[0]
        if requested is not None:
            raise RuntimeError(
                f"NBB_GPU_UUID={requested!r}: GPU {parts[1]!r} "
                f"does not match model {model!r}"
            )
    if requested is not None:
        raise RuntimeError(f"NBB_GPU_UUID={requested!r} is not reported by nvidia-smi")
    raise RuntimeError(f"no GPU matches model {model!r}; nvidia-smi reports:\n{out}")


# FP32 lanes per SM by compute capability: cuda_cores is DERIVED as
# sm_count * lanes (84 * 128 = 10752 for the RTX A6000, matching NVIDIA's
# published count); a capability outside the table leaves cuda_cores None.
_FP32_LANES_PER_SM = {(7, 0): 64, (7, 5): 64, (8, 0): 64, (8, 6): 128, (8, 7): 128,
                      (8, 9): 128, (9, 0): 128, (10, 0): 128, (12, 0): 128}

# Runs in a subprocess with CUDA_VISIBLE_DEVICES pinned, so device index 0 IS
# the run's card; attrs: 16 = MULTIPROCESSOR_COUNT, 75/76 = cc major/minor.
_CU_PROBE = """\
import ctypes, json, sys
cu = ctypes.CDLL("libcuda.so.1")
dev, sm, major, minor = (ctypes.c_int() for _ in range(4))
rcs = [cu.cuInit(0), cu.cuDeviceGet(ctypes.byref(dev), 0)]
rcs += [cu.cuDeviceGetAttribute(ctypes.byref(out), attr, dev)
        for out, attr in ((sm, 16), (major, 75), (minor, 76))]
if any(rcs):
    sys.exit(1)
print(json.dumps([sm.value, major.value, minor.value]))
"""


@contextmanager
def sample_gpu(
    uuid: str | None, path: Path, *, allow_shared: bool = False
) -> Iterator[None]:
    """Check GPU occupancy and sample utilization outside the measured scope."""
    if not uuid:
        yield
        return
    busy = subprocess.run(
        ["nvidia-smi", "-i", uuid, "--query-compute-apps=pid", "--format=csv,noheader"],
        capture_output=True,
        text=True,
        timeout=30,
        check=True,
    )
    pids = busy.stdout.split()
    if pids and not allow_shared:
        raise GpuBusyError(
            f"refusing to start: foreign pids on GPU {uuid}: {', '.join(pids)}"
        )
    with path.open("wb") as output:
        sampler = subprocess.Popen(
            [
                "nvidia-smi",
                "-i",
                uuid,
                "--query-gpu=utilization.gpu,memory.used",
                "--format=csv,noheader,nounits",
                "-l",
                "1",
            ],
            stdout=output,
            stderr=subprocess.DEVNULL,
        )
        try:
            yield
        finally:
            sampler.terminate()
            sampler.wait()


def gpu_static_info(uuid: str) -> dict | None:
    """Static facts of the GPU at uuid.  Never raises - telemetry must not
    crash a run: the CUDA-driver probe failing degrades to the nvidia-smi
    facts (sm_count and cuda_cores None), and nvidia-smi failing returns None."""
    try:
        out = subprocess.run(
            ["nvidia-smi", "-i", uuid,
             "--query-gpu=name,memory.total,compute_cap,driver_version",
             "--format=csv,noheader,nounits"],
            capture_output=True, text=True, timeout=30, check=True).stdout
        name, mem_mib, cc, driver = (p.strip() for p in out.strip().split(","))
        info = {"name": name, "vram_total_gb": round(float(mem_mib) / 1024, 1),
                "sm_count": None, "compute_cap": cc, "cuda_cores": None,
                "driver_version": driver}
    except Exception:
        return None
    try:
        env = dict(os.environ, CUDA_VISIBLE_DEVICES=uuid)  # uuid pinning ignores device order
        probe = subprocess.run([sys.executable, "-c", _CU_PROBE], env=env,
                               capture_output=True, text=True, timeout=30)
        sm, major, minor = json.loads(probe.stdout)
        info["sm_count"] = sm
        info["compute_cap"] = f"{major}.{minor}"
        lanes = _FP32_LANES_PER_SM.get((major, minor))
        info["cuda_cores"] = None if lanes is None else sm * lanes
    except Exception:
        pass
    return info


def _systemd_scope(command: list[str]) -> list[str]:
    """Return the systemd-run command line that runs command in a payload scope."""
    properties = [arg for value in SCOPE_PROPERTIES for arg in ("-p", value)]
    controller = os.environ.get("NBB_CONTROLLER_UNIT")
    if controller:
        properties.extend(["-p", f"BindsTo={controller}", "-p", f"After={controller}"])
    return ["systemd-run", "--user", "--scope", *properties, "--quiet", "--", *command]


@cache
def _warn_uncapped(problems: tuple[str, ...]) -> None:
    """Report each distinct failure once while still probing every step."""
    print(
        "nbb: WARNING: running WITHOUT the memory cap. "
        "Peak RSS can under-report process trees. " + "; ".join(problems),
        file=sys.stderr,
        flush=True,
    )


def run_capped(  # noqa: PLR0912, PLR0913, PLR0915  # retain the existing runner API and flow
    cmd: list[str],
    rc: ResourceClass,
    cap_s: int,
    cwd: Path,
    log_prefix: Path,
    inputs: list[Path] | None = None,
    *,
    allow_shared_gpu: bool = False,
    oom_group: bool = True,
) -> Measurement:
    """Run cmd under rc's caps.

    Writes <log_prefix>.stdout, .log, .inner.json, .meas.json (and .gpu.csv for
    GPU classes). Local agent development disables
    oom_group so a child OOM need not kill its parent; Slurm keeps its own policy.

    The host writes some of these after the tool ran and reads .meas.json back,
    so log_prefix must be in a directory the tool cannot write (never its
    working directory): a link planted at one of these names would redirect the
    host's write.
    """
    if _use_dori_slurm(rc):
        raise RuntimeError('Slurm dispatch is not enabled in the standalone harness')
    log_prefix = Path(log_prefix)
    log_prefix.parent.mkdir(parents=True, exist_ok=True)
    cores = pick_cores(rc.threads)

    if rc.gpu_model and not rc.gpu_uuid:
        rc.gpu_uuid = resolve_gpu_uuid(rc.gpu_model)
    env_vars = {v: str(rc.threads) for v in THREAD_ENV_VARS}
    env_vars["PYTHONHASHSEED"] = "0"
    if rc.gpu_uuid:
        env_vars["CUDA_DEVICE_ORDER"] = "PCI_BUS_ID"
        env_vars["CUDA_VISIBLE_DEVICES"] = rc.gpu_uuid
    else:
        env_vars["CUDA_VISIBLE_DEVICES"] = ""

    spec_path = Path(f"{log_prefix}.inner.json")
    out_path = Path(f"{log_prefix}.meas.json")
    out_path.unlink(missing_ok=True)
    problems = rc.check()
    spec = {
        "cmd": [str(c) for c in cmd],
        "cores": cores,
        "env": env_vars,
        "mem_bytes": None if rc.mem_gb is None else int(rc.mem_gb * 2**30),
        "cap_s": int(cap_s),
        "cwd": str(cwd),
        "threads": rc.threads,
        "log_prefix": str(log_prefix),
        "inputs": [str(p) for p in (inputs or [])],
        "out": str(out_path),
        "cgroup": not problems,
        "oom_group": oom_group,
    }
    spec_path.write_text(json.dumps(spec, indent=1))

    inner = [sys.executable, "-m", "nbb.resources", "--inner", str(spec_path)]
    if problems:
        _warn_uncapped(tuple(problems))
        argv = inner
    else:
        argv = _systemd_scope(inner)

    env = dict(os.environ)
    pkg_root = str(Path(__file__).resolve().parent.parent)
    env["PYTHONPATH"] = pkg_root + (
        os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")

    gpu_csv = Path(f"{log_prefix}.gpu.csv")
    with sample_gpu(rc.gpu_uuid, gpu_csv, allow_shared=allow_shared_gpu):
        t0 = time.monotonic()
        started = _now()
        outer = subprocess.run(argv, env=env)
    outer_wall = time.monotonic() - t0  # cross-check only; the inner wall is primary

    if out_path.exists():
        m = Measurement(**json.loads(out_path.read_text()))
    else:  # inner never reported: all we have is the outer clock
        m = Measurement(wall_s=round(outer_wall, 3), cpu_s=0.0, peak_rss_bytes=0,
                        status="crash", rc=outer.returncode, gpu_util_mean=None,
                        gpu_mem_peak_mb=None, cores=cores, started=started,
                        ended=_now(), mem_capped=False)
    if rc.gpu_uuid:
        m.gpu_util_mean, m.gpu_mem_peak_mb = _reduce_gpu_csv(gpu_csv)
        m.gpu_info = gpu_static_info(rc.gpu_uuid)
    return m


# ---------------------------------------------------------------- inner re-exec

def _make_payload_cgroup(
    mem_bytes: int | None,
    threads: int,
    *,
    oom_group: bool = True,
    cgroup_root: Path = CGROUP_ROOT,
    proc_cgroup: Path = PROC_SELF_CGROUP,
) -> Path:
    """Create the capped payload cgroup the tool will run in.

    A cgroup with member processes cannot enable child controllers, so first
    move ourselves into a "runner" leaf, then enable +memory (and +cpu and
    +pids when the scope lists them) on the now process-free scope, then
    create the "payload" leaf.  The payload gets cpu.max = threads cores and
    pids.max = PAYLOAD_PIDS_MAX; a controller the scope does not list is
    skipped.

    The roots are parameters so a test can point them at a fake cgroup tree.
    """
    rel = next(
        line for line in proc_cgroup.read_text().splitlines() if line.startswith("0::")
    )[3:]
    scope = cgroup_root / rel.lstrip("/")
    runner = scope / "runner"
    runner.mkdir(exist_ok=True)
    (runner / "cgroup.procs").write_text("0")
    listed = (scope / "cgroup.controllers").read_text().split()
    limited = [name for name in ("cpu", "pids") if name in listed]
    (scope / "cgroup.subtree_control").write_text(
        " ".join(f"+{name}" for name in ("memory", *limited))
    )
    payload = scope / "payload"
    payload.mkdir(exist_ok=True)
    if mem_bytes is not None:
        (payload / "memory.max").write_text(str(mem_bytes))
        swp = payload / "memory.swap.max"
        if swp.exists():
            swp.write_text("0")  # no swap escape: hit the cap -> OOM, not thrash
    grp = payload / "memory.oom.group"
    if grp.exists():
        grp.write_text(str(int(oom_group)))
    if "cpu" in limited:
        (payload / "cpu.max").write_text(f"{threads * CPU_PERIOD_US} {CPU_PERIOD_US}")
    if "pids" in limited:
        (payload / "pids.max").write_text(str(PAYLOAD_PIDS_MAX))
    # ManagedOOMPreference=omit on the scope is not enough: systemd writes
    # user.oomd_omit on the SCOPE's cgroup, a manually created child does
    # not inherit it, and the cgroup systemd-oomd names in its kill line is
    # this payload leaf. Measured: a scope carrying the preference still had
    # its payload killed ("Killed .../scope/payload due to memory pressure
    # ... 83.62% > 50.00%"). Set the attribute where oomd actually looks.
    for cg in (payload, runner):
        try:
            os.setxattr(cg, b"user.oomd_omit", b"1")
        except OSError:
            pass  # not fatal: the run proceeds, it is just eligible again
    return payload


def _warm_cache(paths: list[str]) -> None:
    """Read every input once so page cache is warm before timing starts."""
    from .runner import _dataset_ro_paths
    files = set()
    for path in map(Path, paths):
        if path.is_dir():
            files.update(p for p in path.rglob("*") if p.suffix in {".bam", ".bai", ".csi"}
                         and p.is_file() and p.resolve().is_relative_to(path.resolve()))
        else:
            files.update(_dataset_ro_paths([path]))
    for p in sorted(files):
        with p.open("rb") as f:
            while f.read(WARM_CHUNK):
                pass


CONTAINER_USAGE_FILE = ".nbb-container-usage.json"
CONTAINER_USAGE_MAX_BYTES = 4096


def _clear_container_usage(cwd: Path) -> None:
    """Remove a report left by an earlier run in the same working directory."""
    (cwd / CONTAINER_USAGE_FILE).unlink(missing_ok=True)


def _container_usage(cwd: Path) -> tuple[int, float]:
    """Read a controller-owned report of out-of-cgroup container usage.

    The caller supplies the controller evidence directory. Reject malformed
    counters before adding them to the measured payload cgroup totals.
    """
    path = cwd / CONTAINER_USAGE_FILE
    if not path.exists() and not path.is_symlink():
        return 0, 0.0
    if (
        path.is_symlink()
        or not path.is_file()
        or path.stat().st_size > CONTAINER_USAGE_MAX_BYTES
    ):
        raise ValueError(f"container usage report {path} is not a small regular file")
    report = json.loads(path.read_text())
    values = [report.get("peak_rss_gb"), report.get("cpu_s")]
    if any(
        isinstance(v, bool)
        or not isinstance(v, int | float)
        or not math.isfinite(v)
        or v < 0
        for v in values
    ):
        raise ValueError(f"container usage report {path} needs non-negative numbers")
    return int(values[0] * 2**30), float(values[1])


def _inner_main(spec_path: str) -> int:
    spec = json.loads(Path(spec_path).read_text())
    log_prefix = spec["log_prefix"]
    res = {"wall_s": 0.0, "cpu_s": 0.0, "peak_rss_bytes": 0, "status": "crash",
           "rc": -1, "gpu_util_mean": None, "gpu_mem_peak_mb": None,
           "cores": spec["cores"], "started": _now(), "ended": _now(),
           "mem_capped": False}
    try:
        payload_cg = None
        if spec["cgroup"]:
            payload_cg = _make_payload_cgroup(
                spec["mem_bytes"], spec["threads"], oom_group=spec["oom_group"]
            )
            res["mem_capped"] = True
        _warm_cache(spec["inputs"])

        argv = (["taskset", "-c", spec["cores"], "env"]
                + [f"{k}={v}" for k, v in spec["env"].items()]
                + ["timeout", "--kill-after=60", str(spec["cap_s"])]
                + spec["cmd"])
        preexec = None
        if payload_cg is not None:
            procs = payload_cg / "cgroup.procs"

            def preexec():  # after fork, before exec: enter the capped cgroup
                with open(procs, "w") as f:
                    f.write("0")

        evidence_dir = Path(log_prefix).parent.resolve()
        workdir = Path(spec["cwd"]).resolve()
        separate_evidence = not evidence_dir.is_relative_to(workdir)
        if separate_evidence:
            _clear_container_usage(evidence_dir)
        res["started"] = _now()
        t0 = time.monotonic()
        with open(f"{log_prefix}.stdout", "wb") as so, open(f"{log_prefix}.log", "wb") as se:
            p = subprocess.Popen(argv, cwd=spec["cwd"], stdout=so, stderr=se,
                                 preexec_fn=preexec)
            code = p.wait()
        wall = time.monotonic() - t0
        res["ended"] = _now()
        res["wall_s"] = round(wall, 3)
        res["rc"] = code

        oom_kill = 0
        if payload_cg is not None:
            res["peak_rss_bytes"] = int((payload_cg / "memory.peak").read_text())
            events = {
                key: int(value)
                for key, value in (
                    line.split()
                    for line in (payload_cg / "memory.events").read_text().splitlines()
                )
            }
            oom_kill = events.get("oom_kill", 0)
            group_policy = payload_cg / "memory.oom.group"
            res["accounting"] = {
                "memory.events": events,
                "memory.oom.group": int(group_policy.read_text())
                if group_policy.exists()
                else None,
            }
            for line in (payload_cg / "cpu.stat").read_text().splitlines():
                k, _, v = line.partition(" ")
                if k == "usage_usec":
                    res["cpu_s"] = round(int(v) / 1e6, 3)
        else:  # uncapped fallback: rusage max-over-children, NOT the tree sum
            import resource
            ru = resource.getrusage(resource.RUSAGE_CHILDREN)
            res["peak_rss_bytes"] = ru.ru_maxrss * 1024
            res["cpu_s"] = round(ru.ru_utime + ru.ru_stime, 3)
        if separate_evidence:
            container_rss, container_cpu_s = _container_usage(evidence_dir)
            res["peak_rss_bytes"] += container_rss
            res["cpu_s"] = round(res["cpu_s"] + container_cpu_s, 3)
        if (workdir / CONTAINER_USAGE_FILE).exists() and not (
            separate_evidence and (evidence_dir / CONTAINER_USAGE_FILE).exists()
        ):
            # A legacy wrapper requested supplementary container accounting, but
            # the controller has no independent measurement of those resources.
            res["mem_capped"] = False
            res.setdefault("accounting", {})["container_usage"] = "unverified"

        if oom_kill > 0 and spec["oom_group"]:
            res["status"] = "oom"
        elif code == 124 or (code in (137, -9) and wall >= spec["cap_s"]):
            res["status"] = "timeout"
        elif oom_kill > 0 and code in (137, -9):
            res["status"] = "oom"
        elif code == 0:
            res["status"] = "ok"
        else:
            res["status"] = "crash"
        if res["status"] != "ok":
            res["kill_evidence"] = _kill_evidence(payload_cg, code)
    except Exception:
        import traceback
        traceback.print_exc()
    finally:
        Path(spec["out"]).write_text(json.dumps(res))
    return 0  # exit 0 always: the parent reads the json, not our exit code


if __name__ == "__main__":
    ap = argparse.ArgumentParser(prog="nbb.resources")
    ap.add_argument("--inner", required=True, help="json args file written by run_capped")
    sys.exit(_inner_main(ap.parse_args().inner))
