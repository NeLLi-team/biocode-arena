"""Read machine-specific settings from the untracked `config/local.env`.

Each machine lists its host paths and cluster names there as `KEY=VALUE`
lines, so tracked files hold no private values. The file never overrides a
variable that the process environment already sets.
"""

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LOCAL_ENV = ROOT / "config" / "local.env"


def load() -> None:
    """Add the variables of `config/local.env` to `os.environ` when unset.

    `NBB_LOCAL_ENV` names another file. A missing file is not an error. Lines
    are `KEY=VALUE` with no shell expansion; blank lines and `#` comments are
    skipped, and one pair of surrounding quotes is removed from a value.
    """
    path = Path(os.environ.get("NBB_LOCAL_ENV") or LOCAL_ENV)
    if not path.is_file():
        return
    for line in path.read_text(encoding="utf-8").splitlines():
        text = line.strip().removeprefix("export ")
        if not text or text.startswith("#") or "=" not in text:
            continue
        key, _, value = text.partition("=")
        value = value.strip()
        if len(value) >= 2 and value[0] == value[-1] and value[0] in "\"'":
            value = value[1:-1]
        os.environ.setdefault(key.strip(), value)


def get(name: str) -> str | None:
    """Return a setting from the environment or `config/local.env`, or None."""
    load()
    return os.environ.get(name) or None


def require(name: str) -> str:
    """Return a setting, or fail with the place where to define it."""
    value = get(name)
    if value is None:
        raise RuntimeError(f"set {name} in config/local.env or the environment")
    return value
