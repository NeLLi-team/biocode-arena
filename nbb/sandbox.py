"""Bubblewrap evaluation sandbox primitives for local tool benchmarking."""

import os
import re
import shutil
import subprocess
from functools import cache
from pathlib import Path

from .paths import ROOT

NVIDIA_GPU_INFO = Path("/proc/driver/nvidia/gpus")
SANDBOX_AGENT_ENV = "/opt/nbb-agent-env"
SANDBOX_INPUT_ROOT = "/nbb-inputs"
SANDBOX_WORK_ROOT = "/nbb-work"
SANDBOX_RUNTIME_ROOT = "/nbb-runtime"
RESERVED_DIR = ".nbb"

SYSTEM_BWRAP = Path("/usr/bin/bwrap")
PIXI_BWRAP = ROOT / ".pixi/envs/default/bin/bwrap"
BWRAP_PROBE_TIMEOUT_S = 10

BWRAP_ARGS = [
    "--die-with-parent",
    "--unshare-all",
    "--ro-bind",
    "/usr",
    "/usr",
    "--symlink",
    "usr/lib",
    "/lib",
    "--symlink",
    "usr/lib64",
    "/lib64",
    "--symlink",
    "usr/bin",
    "/bin",
    "--symlink",
    "usr/sbin",
    "/sbin",
    "--dev",
    "/dev",
    "--proc",
    "/proc",
]


@cache
def _default_bwrap(system: Path, bundled: Path) -> str:
    """Probe once per process, even for panels with thousands of sandboxes."""
    if not bundled.is_file():
        return str(system) if system.exists() else "bwrap"
    if system.is_file() and probe_bwrap(str(system)) is None:
        return str(system)
    return str(bundled)


def bwrap_path() -> str:
    """Honor the explicit binary even if its sandbox probe fails."""
    return os.environ.get("NBB_BWRAP") or _default_bwrap(SYSTEM_BWRAP, PIXI_BWRAP)


def bwrap_base(binary: str | None = None) -> list[str]:
    """Return the base empty-root bubblewrap command and flags."""
    argv = [binary or bwrap_path(), *BWRAP_ARGS]
    for name in ("awk", "which"):
        command = Path("/usr/bin") / name
        if not command.is_symlink():
            continue
        link = command.readlink()
        target = command.resolve()
        if link.parent == Path("/etc/alternatives") and target.is_relative_to("/usr"):
            argv += ["--symlink", str(target), str(link)]
    return argv


def sandbox_base(binary: str | None = None) -> list[str]:
    """Return bwrap flags with cleared environment and private empty /tmp."""
    return [*bwrap_base(binary), "--clearenv", "--tmpfs", "/tmp"]


def build_compiler_args(agent_env: Path) -> list[str]:
    """Pin C++ builds to the selected toolchain prefix when g++ is present."""
    if os.access(agent_env / "bin/g++", os.X_OK) and Path("/usr/bin/g++").is_file():
        return ["--ro-bind", "/dev/null", "/usr/bin/g++"]
    return []


def mount_inventory(argv: list[str]) -> list[dict]:
    """Record mount modes and endpoints up to bwrap's command separator."""
    mounts = []
    for i, flag in enumerate(argv):
        if flag == "--":
            break
        if flag in {
            "--bind",
            "--bind-try",
            "--ro-bind",
            "--ro-bind-try",
            "--dev-bind",
            "--dev-bind-try",
            "--symlink",
        }:
            mounts.append({"mode": flag, "source": argv[i + 1], "target": argv[i + 2]})
        elif flag in {"--dev", "--proc", "--tmpfs"}:
            mounts.append({"mode": flag, "target": argv[i + 1]})
    return mounts


def probe_bwrap(binary: str | None = None) -> str | None:
    """Verify bubblewrap can launch /usr/bin/true inside sandbox_base()."""
    argv = [*sandbox_base(binary), "/usr/bin/true"]
    try:
        done = subprocess.run(
            argv,
            capture_output=True,
            text=True,
            timeout=BWRAP_PROBE_TIMEOUT_S,
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired) as error:
        return str(error)
    if done.returncode == 0:
        return None
    lines = done.stderr.strip().splitlines()
    return lines[0] if lines else f"exit status {done.returncode}"


def _allocated_device_node(gpu_uuid: str) -> str:
    """Resolve NVIDIA device minor for a specific GPU UUID."""
    for path in NVIDIA_GPU_INFO.glob("*/information"):
        try:
            lines = path.read_text().splitlines()
        except PermissionError:
            continue
        fields = {}
        for line in lines:
            key, _, value = line.partition(":")
            fields[key.strip()] = value.strip()
        if fields.get("GPU UUID") == gpu_uuid:
            minor = fields.get("Device Minor", "")
            if re.fullmatch(r"[0-9]+", minor):
                return f"/dev/nvidia{minor}"
    raise RuntimeError(f"cannot resolve GPU device minor for {gpu_uuid}")


def gpu_bwrap_args(gpu_uuid: str | None) -> list[str]:
    """Bind local NVIDIA device nodes when a GPU UUID is requested."""
    argv = ["--setenv", "CUDA_VISIBLE_DEVICES", gpu_uuid or ""]
    if not gpu_uuid:
        return argv
    devices = [
        str(node)
        for node in sorted(Path("/dev").glob("nvidia*"))
        if node.is_char_device()
    ]
    for node in devices:
        argv += ["--dev-bind", node, node]
    return [*argv, "--setenv", "CUDA_DEVICE_ORDER", "PCI_BUS_ID"]


def safe_copy_tool(tool_src: Path, dest: Path) -> None:
    """Copy a tool directory while rejecting symlinks and special files."""
    tool_src = Path(tool_src)
    if tool_src.is_symlink():
        raise ValueError(f"refusing to copy a symlinked tool directory: {tool_src}")
    for path in tool_src.rglob("*"):
        rel = path.relative_to(tool_src)
        if RESERVED_DIR in rel.parts:
            continue
        if path.is_symlink():
            raise ValueError(f"refusing to evaluate a tool containing a symlink: {rel}")
        if not path.is_file() and not path.is_dir():
            raise ValueError(f"refusing to copy a special file in tool: {rel}")
    shutil.copytree(tool_src, dest, ignore=shutil.ignore_patterns(RESERVED_DIR))
