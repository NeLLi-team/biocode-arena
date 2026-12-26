"""Shared repository paths and exit status constants."""

import os
from pathlib import Path

import tomllib

from nbb import localenv

# Repo root is two levels up from this file (root/nbb/paths.py).
ROOT = Path(__file__).resolve().parents[1]

# Exit statuses shared by `nbb check`, `nbb eval` and the watcher that runs them.
EXIT_SETUP = 2  # the command could not start: a host or usage problem, not the tool
EXIT_DEV_PREFLIGHT_FAILED = 3  # nbb eval: the tool failed the dev set


def work_dir(root: Path | None = None) -> Path:
    """Site-local scratch; kept outside the frozen source on compute clusters."""
    return Path(os.environ.get("NBB_WORK", (root or ROOT) / "work")).resolve()


def results_dir(root: Path | None = None) -> Path:
    """Keep durable records outside frozen source when a run selects a store."""
    return Path(os.environ.get("NBB_RESULTS", (root or ROOT) / "results")).resolve()


def data_dir(root: Path | None = None, *, bench: str | None = None) -> Path:
    """Find data via NBB_DATA, site config or <root>/data/<bench>.

    NBB_DATA_CONFIG selects a TOML file with schema_version = 1 and
    [benchmarks.<name>].data_root entries. Relative roots are relative to that
    file. A root may use environment variables, such as $NBB_LRC_PROJECT; they
    come from the environment or config/local.env. An explicit config must name
    the benchmark; a typo must not silently download data into the checkout.
    NBB_DATA retains its single-root override.
    """
    env = os.environ.get("NBB_DATA")
    if env:
        return Path(env)
    config_name = os.environ.get("NBB_DATA_CONFIG")
    if not config_name:
        base = (root or ROOT) / "data"
        return base / bench if bench else base
    config_path = Path(config_name).expanduser().resolve()
    return configured_data_dir(config_path, bench)


def supalign_bundle(root: Path | None = None) -> Path:
    """Find the operator's private SupAlign files independently of public MSA data."""
    override = localenv.get("NBB_SUPALIGN_BUNDLE")
    if override:
        path = Path(override).expanduser()
        if not path.is_absolute():
            raise ValueError("NBB_SUPALIGN_BUNDLE must be an absolute path")
        return path
    return data_dir(root, bench="msa") / "models/supalign/55ec0d74"


def configured_data_dir(config_path: Path, bench: str | None) -> Path:
    """Read a category root from the named site configuration."""
    with config_path.open("rb") as stream:
        config = tomllib.load(stream)
    if config.get("schema_version") != 1:
        raise ValueError(f"unsupported dataset config schema: {config_path}")
    if bench is None:
        raise ValueError("a benchmark name is required with NBB_DATA_CONFIG")
    sections = config.get("benchmarks", {})
    entry = sections.get(bench, {}) if isinstance(sections, dict) else None
    value = entry.get("data_root") if isinstance(entry, dict) else None
    if not isinstance(value, str) or not value.strip():
        raise ValueError(
            f"no data_root for benchmark {bench!r} in {config_path}. "
            f"Set data_root under [benchmarks.{bench}]"
        )
    localenv.load()
    expanded = os.path.expandvars(value)
    if "$" in expanded:
        raise ValueError(
            f"set the environment variable used by data_root of {bench!r}: {value}"
        )
    path = Path(expanded).expanduser()
    return path if path.is_absolute() else (config_path.parent / path).resolve()


def has_python(prefix: Path) -> bool:
    """Pixi creates the prefix before installing the environment's Python."""
    python = prefix / "bin/python"
    return python.is_file() and os.access(python, os.X_OK)


def bench_env_bin(repo: Path, env: str, *, cpu: bool) -> Path:
    """Return installed executables for a category and its device class."""
    name = "binning-cpu" if cpu and env == "binning" else env
    return repo / ".pixi" / "envs" / name / "bin"


def record_path(path: Path | str | None, work: Path | None = None) -> str | None:
    """Return path as a run record stores it.

    A path under the work directory (work, default work_dir()) becomes a POSIX
    path relative to it, so the record does not name this machine's layout. Any
    other path stays as it is, and None stays None. The path is not resolved:
    a symlink in it stays, and a path that climbs out with `..` stays absolute.
    """
    if path is None:
        return None
    root = work_dir() if work is None else Path(work)
    try:
        relative = Path(path).relative_to(root)
    except ValueError:
        return str(path)
    if not relative.parts or ".." in relative.parts:
        return str(path)
    return relative.as_posix()


def resolve_record_path(value: str, work: Path | None = None) -> Path:
    """Return the path that a recorded value names.

    A relative value lies under work (default work_dir()); an absolute value,
    as older records hold, is the path itself.
    """
    path = Path(value)
    if path.is_absolute():
        return path
    return (work_dir() if work is None else Path(work)) / path


def relative_text(text: str, work: Path | None = None) -> str:
    """Return text with the work directory prefix removed from every path in it.

    Free text, such as a scorer's reason or a raw execve line, embeds absolute
    paths that record_path cannot reach. The prefix includes the final `/`, so a
    directory with a similar name stays as it is.
    """
    root = work_dir() if work is None else Path(work)
    return text.replace(f"{root}/", "")
