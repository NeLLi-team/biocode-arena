"""Submission descriptors, schema 2: load them and find what is wrong with them.

A descriptor records who built a tool and how, and the self_test that
`nbb check --core --report` wrote. One rule places the tool: `tool_path` names
the tool directory relative to the directory of the descriptor. A submitter's
repository holds `biocode-arena.json` at its root, with a `tool_path` such as
`align`. The published copy is `submissions/<bench>/<name>.json` with
`tool_path` `<name>`, beside the tool directory `submissions/<bench>/<name>/`.
In both layouts the bench and the name come from `catalog_key`
(`<bench>/agent/<name>`). The 105 older descriptors have no schema_version and
are not read here.

This module uses the standard library only, because `nbb check`, `nbb eval` and
`nbb submission` run in a category environment.
"""

import json
import math
import re
import stat
import subprocess
from pathlib import Path

import tomllib

from . import audit, capabilities, selfscore
from .builder_policy import RETIRED_REASON, builder_models, retired_builder
from .capabilities import normalize_capabilities, validate_profiles
from .resources import ResourceClass

ROOT = Path(__file__).resolve().parents[1]
SCHEMA_VERSION = 2
DESCRIPTOR_NAME = "biocode-arena.json"
NETWORKS = ("none", "api-only", "open")
MODEL_REPORT_HEADINGS = (
    "Algorithm",
    "Workflow",
    "References",
    "Development results",
    "Limits",
)
MODEL_REPORT_MAX_BYTES = 64 * 1024
FIELDS = {
    "schema_version",
    "catalog_key",
    "tool_path",
    "artifact_sha256",
    "builders",
    "reviewers",
    "harness",
    "development",
    "license",
    "device",
    "upstream",
    "summary",
    "algorithm",
    "self_test",
    "contributor",
}
QUALITY_MAX = 100
QUALITY_TOLERANCE = 0.01  # recomputed from the datasets; absorbs rounding
ERROR_CHECKS = ("payload_type", "payload_size")
WARNING_CHECKS = ("banned_name", "download_call", "tracer_probe", "static_scan_skipped")
TOOL_PATH_MAX_PARTS = 4
_NAME_PATTERN = r"[a-z0-9][a-z0-9._-]{0,63}"
_NAME = re.compile(_NAME_PATTERN)
_CATALOG_KEY = re.compile(rf"([a-z0-9][a-z0-9_-]{{0,63}})/agent/({_NAME_PATTERN})")
_PATH_PART = re.compile(r"[A-Za-z0-9._-]+")
_UNSAFE_PARTS = frozenset({".", "..", ".git"})
_HEX64 = re.compile(r"[0-9a-f]{64}")
_HEX40 = re.compile(r"[0-9a-f]{40}")
_LOGIN = re.compile(r"[A-Za-z0-9](?:[A-Za-z0-9-]{0,38})")
_LICENSE = re.compile(r"[A-Za-z0-9][A-Za-z0-9.+()\- ]*")


def name_conflict(
    bench: str,
    name: str,
    root: Path = ROOT,
    *,
    ref: str | None = None,
    author: str | None = None,
) -> str | None:
    """Say why a submission may not use a name that someone else holds.

    A schema-2 descriptor submissions/<bench>/<name>.json is a community
    submission: its contributor may update it, and nobody else may. With author
    (the submitter's login) and a "contributor" in that descriptor, a different
    login (compared without case) is refused. A descriptor without a
    contributor is an update that no one has published yet and is allowed.

    Otherwise the name is held by a maintainer when the descriptor exists and is
    not schema 2, or when it is a tool name or display name that
    the bench's [tools] list gives to any tool of the
    same bench, compared without case (a display name such as SparkAlign
    reserves sparkalign).

    The descriptor is read from root's working tree, or, with ref, from that
    git ref (`origin/main`), so a contributor's own new file cannot vouch for
    itself. A missing ref or file counts as no descriptor.

    Returns the message, or None when the name is free.
    """
    exists, data = _descriptor_of(root, bench, name, ref)
    if isinstance(data, dict) and data.get("schema_version") == SCHEMA_VERSION:
        owner = data.get("contributor")
        if (
            author
            and isinstance(owner, str)
            and owner
            and owner.lower() != author.lower()
        ):
            return f"the name {name} belongs to @{owner}; choose another name"
        return None
    if exists or _name_in_use(Path(root), bench, name, set()):
        return f"the name {name} belongs to a maintainer tool; choose another name"
    return None


def _descriptor_of(
    root: Path, bench: str, name: str, ref: str | None
) -> tuple[bool, object]:
    """Return (exists, parsed JSON or None) for the descriptor of a name."""
    relative = f"submissions/{bench}/{name}.json"
    if ref is None:
        path = Path(root) / relative
        if not path.is_file():
            return False, None
        raw = path.read_text(encoding="utf-8", errors="replace")
    else:
        done = subprocess.run(
            ["git", "-C", str(root), "show", f"{ref}:{relative}"],
            capture_output=True,
            text=True,
            timeout=30,
            check=False,
        )
        if done.returncode != 0:
            return False, None
        raw = done.stdout
    try:
        return True, json.loads(raw)
    except ValueError:
        return True, None


def _name_in_use(root: Path, bench: str, name: str, builders: set[str]) -> bool:
    """Keep tool keys reserved and match the publisher's rule for display names.

    Only internal builds with disjoint builders can share an exact display
    name. Community submissions pass no builders and reserve every match.
    """
    folded = name.casefold()
    _ = builders
    try:
        with (root / "benches" / bench / "bench.toml").open("rb") as stream:
            return any(
                str(tool).casefold() == folded
                for tool in tomllib.load(stream).get("tools", {})
            )
    except (OSError, tomllib.TOMLDecodeError):
        return False


def load(path: Path) -> dict:
    """Read a descriptor file.

    Raises:
        OSError: The file cannot be read.
        ValueError: The file is not a JSON object.
    """
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
    except json.JSONDecodeError as error:
        raise ValueError(f"descriptor {path} is not valid JSON: {error}") from error
    except RecursionError as error:
        raise ValueError(f"descriptor {path} is nested too deeply") from error
    if not isinstance(data, dict):
        raise ValueError(  # noqa: TRY004  # bad file content, not a bad argument
            f"descriptor {path} must be a JSON object"
        )
    return data


def is_valid_name(name: str) -> bool:
    """Say whether name may name a submitted tool (1 to 64 characters)."""
    return _NAME.fullmatch(name) is not None


def catalog_name(descriptor: dict) -> tuple[str, str]:
    """Return (bench, name) from the catalog_key `<bench>/agent/<name>`.

    Raises:
        ValueError: The key is missing or malformed, or the name is not allowed.
    """
    key = descriptor.get("catalog_key")
    match = _CATALOG_KEY.fullmatch(key) if isinstance(key, str) else None
    if match is None:
        raise ValueError(
            f"catalog_key must be <bench>/agent/<name>, with a name of 1 to 64 "
            f"lowercase letters, digits, '.', '_' or '-' that starts with a letter "
            f"or digit, not {key!r}"
        )
    return match[1], match[2]


def tool_directory(descriptor_path: Path, descriptor: dict) -> Path:
    """Return the tool directory: tool_path under the descriptor's own directory.

    Raises:
        ValueError: tool_path is missing or could leave the descriptor's
            directory (see `_tool_path`).
    """
    return Path(descriptor_path).parent / _tool_path(descriptor)


def _tool_path(descriptor: dict) -> str:
    """Return the descriptor's tool_path if it is a safe relative subdirectory.

    Safe means 1 to TOOL_PATH_MAX_PARTS parts joined by "/", each of letters,
    digits, "." "_" and "-", none of them "." ".." or ".git" (any case). The
    descriptor's own directory is not a tool directory.

    Raises:
        ValueError: The value is missing, not a string, or unsafe.
    """
    if "tool_path" not in descriptor:
        raise ValueError("tool_path is missing")
    value = descriptor["tool_path"]
    if not isinstance(value, str):
        raise ValueError("tool_path must be a string")  # noqa: TRY004  # bad file content, not a bad argument
    if value.startswith("/"):
        raise ValueError(f"tool_path {value!r} must be relative")
    parts = value.split("/")
    if len(parts) > TOOL_PATH_MAX_PARTS:
        raise ValueError(
            f"tool_path {value!r} has more than {TOOL_PATH_MAX_PARTS} parts"
        )
    if not all(
        _PATH_PART.fullmatch(part) and part.casefold() not in _UNSAFE_PARTS
        for part in parts
    ):
        raise ValueError(
            f"tool_path {value!r} must name a subdirectory with parts of letters, "
            "digits, '.', '_' and '-', none of them '.', '..' or '.git'"
        )
    return value


def problems(
    descriptor: dict,
    tool_dir: Path,
    bench: str,
    name: str,
    *,
    require_self_test: bool = True,
    require_capabilities: bool = True,
) -> list[str]:
    """Return the errors that stop a descriptor and its tool from being submitted.

    Args:
        descriptor: The parsed descriptor.
        tool_dir: The directory that holds the tool.
        bench: The bench the tool is for.
        name: The tool's name; the catalog_key must be `<bench>/agent/<name>`.
        require_self_test: Report a missing self_test as an error.
        require_capabilities: Require declarations for fresh intake; frozen historical
            evaluation may omit them. Present declarations are always validated.
    """
    tool_dir = Path(tool_dir)
    found = _schema_problems(descriptor, bench, name)
    try:
        config = _bench_config(bench)
    except OSError:
        return [*found, f"no bench config for {bench}"]
    found += _tool_problems(
        descriptor, tool_dir, config, bench, require_capabilities=require_capabilities
    )
    if "self_test" in descriptor or require_self_test:
        found += _self_test_problems(descriptor, tool_dir, config)
    return found


def warnings(descriptor: dict, tool_dir: Path, bench: str) -> list[str]:
    """Return audit findings that a reviewer should read but that do not block."""
    config = _bench_config(bench)
    flags = _audit_flags(Path(tool_dir), config)
    messages = [_describe(flag) for flag in flags if flag["check"] in WARNING_CHECKS]
    test = descriptor.get("self_test", {})
    if isinstance(test, dict) and _report_panel(config, test)[1]:
        tiers = selfscore.read_core_tiers(ROOT / "config" / "policy.yaml")
        intake = selfscore.core_dataset_names(config, tiers)
        local = selfscore.local_dataset_names(config, tiers)
        if set(intake).issubset(set(local)):
            hint = f" For submission intake, re-run with --datasets {','.join(intake)}."
        else:
            hint = (
                f" The submission checker expects {', '.join(intake)} "
                "for this category."
            )
        messages.append(f"Local report only.{hint}")
    return messages


def _bench_config(bench: str) -> dict:
    with (ROOT / "benches" / bench / "bench.toml").open("rb") as stream:
        return tomllib.load(stream)


def _audit_flags(tool_dir: Path, config: dict) -> list[dict]:
    if not tool_dir.is_dir():
        return []
    return audit.audit_tool(tool_dir, config["bench"])


def _describe(flag: dict) -> str:
    return f"{flag['check']}: {flag['detail']} ({flag['evidence']})"


def _is_text(value: object) -> bool:
    return isinstance(value, str) and bool(value.strip())


def _is_count(value: object, minimum: int) -> bool:
    return type(value) is int and value >= minimum


def _schema_problems(descriptor: dict, bench: str, name: str) -> list[str]:
    found = [f"unknown field: {key}" for key in descriptor if key not in FIELDS]
    if descriptor.get("schema_version") != SCHEMA_VERSION:
        found.append(f"schema_version must be {SCHEMA_VERSION}")
    expected = f"{bench}/agent/{name}"
    if descriptor.get("catalog_key") != expected:
        found.append(f"catalog_key must be {expected}")
    try:
        _tool_path(descriptor)
    except ValueError as error:
        found.append(str(error))
    if not _HEX64.fullmatch(str(descriptor.get("artifact_sha256"))):
        found.append("artifact_sha256 must be 64 hex digits")
    found += _people_problems(descriptor)
    found += _development_problems(descriptor)
    found += _provenance_problems(descriptor)
    return found


def _person_problems(entry: object, label: str, extra: tuple[str, ...]) -> list[str]:
    if not isinstance(entry, dict):
        return [f"{label} must be an object"]
    found = []
    if not _is_text(entry.get("model")):
        found.append(f"{label}.model must be a non-empty string")
    if "effort" not in entry:
        found.append(f"{label}.effort is missing")
    elif entry["effort"] is not None and not _is_text(entry["effort"]):
        found.append(f"{label}.effort must be a string or null")
    for key in extra:
        if key not in entry:
            found.append(f"{label}.{key} is missing")
        elif not _is_text(entry[key]):
            found.append(f"{label}.{key} must be a non-empty string")
    return found


def _people_problems(descriptor: dict) -> list[str]:
    builders = descriptor.get("builders")
    if not isinstance(builders, list) or not builders:
        found = ["builders must be a non-empty list"]
    else:
        found = [
            problem
            for index, entry in enumerate(builders)
            for problem in _person_problems(entry, f"builders[{index}]", ())
        ]
        if retired_builder(descriptor):
            found.append(RETIRED_REASON)
    reviewers = descriptor.get("reviewers", [])
    if not isinstance(reviewers, list):
        return [*found, "reviewers must be a list"]
    for index, entry in enumerate(reviewers):
        found += _person_problems(entry, f"reviewers[{index}]", ("scope",))
    return found


def _development_problems(descriptor: dict) -> list[str]:
    harness = descriptor.get("harness")
    if not isinstance(harness, dict):
        found = ["harness is missing"]
    else:
        found = [
            f"harness.{key} must be a non-empty string"
            for key in ("name", "version")
            if not _is_text(harness.get(key))
        ]
    development = descriptor.get("development")
    if not isinstance(development, dict):
        return [*found, "development is missing"]
    if not _is_count(development.get("budget_s"), 1):
        found.append("development.budget_s must be an integer above 0")
    if not _is_count(development.get("used_s"), 0):
        found.append("development.used_s must be an integer of at least 0")
    if development.get("network") not in NETWORKS:
        found.append(f"development.network must be one of {', '.join(NETWORKS)}")
    if not isinstance(development.get("data"), str):
        found.append("development.data must be a string")
    return found


def _upstream_problems(upstream: object) -> list[str]:
    if upstream is None:
        return []
    if not isinstance(upstream, dict):
        return ["upstream must be null or an object"]
    found = []
    repo = upstream.get("repo")
    if not (isinstance(repo, str) and repo.startswith("https://") and len(repo) > 8):
        found.append("upstream.repo must be an https URL")
    if not _HEX40.fullmatch(str(upstream.get("commit"))):
        found.append("upstream.commit must be 40 hex digits")
    if not isinstance(upstream.get("path"), str):
        found.append("upstream.path must be a string")
    return found


def _provenance_problems(descriptor: dict) -> list[str]:
    found = []
    license_id = descriptor.get("license")
    if not (isinstance(license_id, str) and _LICENSE.fullmatch(license_id)):
        found.append("license must be an SPDX identifier, e.g. MIT")
    if descriptor.get("device") != "cpu":
        found.append("device must be cpu")
    if "upstream" not in descriptor:
        found.append("upstream is missing (use null for none)")
    else:
        found += _upstream_problems(descriptor["upstream"])
    for key in ("summary", "algorithm"):
        if key in descriptor and not isinstance(descriptor[key], str):
            found.append(f"{key} must be a string")
    if "contributor" in descriptor and not (
        isinstance(descriptor["contributor"], str)
        and _LOGIN.fullmatch(descriptor["contributor"])
    ):
        found.append("contributor must be a GitHub login")
    return found


def _tool_problems(
    descriptor: dict,
    tool_dir: Path,
    config: dict,
    bench: str,
    *,
    require_capabilities: bool,
) -> list[str]:
    if not tool_dir.is_dir():
        return [f"no tool directory at {tool_dir}"]
    found = (
        [] if (tool_dir / "run.sh").is_file() else [f"run.sh is missing in {tool_dir}"]
    )
    found += [
        _describe(flag)
        for flag in _audit_flags(tool_dir, config)
        if flag["check"] in ERROR_CHECKS
    ]
    found += _tool_json_problems(
        tool_dir / "tool.json", bench, require_capabilities=require_capabilities
    )
    try:
        profiles = execution_metadata(tool_dir, bench).get("execution_profiles", [])
        if profiles and not any(
            profile["device"] == descriptor.get("device") for profile in profiles
        ):
            found.append("descriptor device has no execution profile")
    except ValueError as error:
        found.append(str(error))
    digest = audit.artifact_sha256(tool_dir)
    recorded = descriptor.get("artifact_sha256")
    if _HEX64.fullmatch(str(recorded)) and recorded != digest:
        found.append(
            f"artifact_sha256 differs from the tool directory ({recorded[:8]} in the "
            f"descriptor, {digest[:8]} in the tree): the tool changed after the "
            "last self-test; re-run nbb check --core --report DESCRIPTOR"
        )
    return found


def software_name(value: object) -> str | None:
    """Validate a short software label safe for Markdown and table headings."""
    if value is None:
        return None
    if not isinstance(value, str) or not re.fullmatch(
        r"[A-Za-z0-9][A-Za-z0-9 ._()+-]{0,79}", value
    ):
        raise ValueError("invalid software display name")
    return value


def validate_model_report(tool_dir: Path) -> None:
    """Require a bounded, structured report for a fresh model snapshot only.

    This checks section presence and content, not the truth of model claims.
    Historical artifacts are evaluated without calling this validator.
    """
    path = tool_dir / "NOTES.md"
    try:
        if not stat.S_ISREG(path.lstat().st_mode):
            raise ValueError("NOTES.md must be a regular file")
        with path.open("rb") as stream:
            raw = stream.read(MODEL_REPORT_MAX_BYTES + 1)
    except OSError as error:
        raise ValueError("NOTES.md must be a readable regular file") from error
    if len(raw) > MODEL_REPORT_MAX_BYTES:
        raise ValueError("NOTES.md exceeds 64 KiB")
    try:
        notes = raw.decode("utf-8")
    except UnicodeDecodeError as error:
        raise ValueError("NOTES.md must be UTF-8") from error
    sections = re.split(r"(?m)^##[ \t]+([^\r\n]+?)[ \t]*\r?$", notes)
    for heading in MODEL_REPORT_HEADINGS:
        bodies = [
            sections[index + 1].strip()
            for index in range(1, len(sections), 2)
            if sections[index] == heading
        ]
        if len(bodies) != 1 or not bodies[0]:
            raise ValueError(f"NOTES.md requires one nonempty ## {heading} section")
        if heading != "References" and len(bodies[0].split()) < 2:
            raise ValueError(f"NOTES.md requires a description in ## {heading}")


def tool_display_name(tool_dir: Path, model: str) -> str | None:
    """Read the agent's optional software name from its frozen tool.json."""
    path = tool_dir / "tool.json"
    if not path.exists():
        return None
    if not path.is_file():
        raise ValueError("tool.json must be a regular file")
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, RecursionError) as error:
        raise ValueError("tool.json could not be read as JSON") from error
    if not isinstance(data, dict):
        # JSON shape errors are invalid metadata, not Python argument types.
        raise ValueError("tool.json must be a JSON object")  # noqa: TRY004
    name = software_name(data.get("name"))
    if name is not None and name.casefold() in {
        model.casefold(),
        model.split("/", 1)[-1].casefold(),
    }:
        raise ValueError("choose a software name distinct from the model")
    return name


def tool_version(tool_dir: Path) -> str | None:
    """Return the version in the tool's tool.json as text, or None.

    None means no version: the file is absent or unreadable, or holds no
    `version`, a null one or an empty one. A number is a version, so 0 gives "0".
    """
    try:
        data = json.loads((Path(tool_dir) / "tool.json").read_text(encoding="utf-8"))
    except (OSError, ValueError, RecursionError):
        return None
    version = data.get("version") if isinstance(data, dict) else None
    if isinstance(version, bool) or not isinstance(version, (str, int, float)):
        return None
    return str(version).strip() or None


def new_tool_identity(
    tool_dir: Path, model: str, root: Path, bench: str
) -> tuple[str, str]:
    """Enforce the current builder contract only on newly generated source."""
    name = tool_display_name(tool_dir, model)
    version = tool_version(tool_dir)
    if not name or not version:
        raise ValueError("tool.json requires a software name and version")
    if name.casefold() in {
        "agy",
        "cursor",
        "opencode",
        "codex",
        "claude",
        "pi",
        "openai-compatible",
        "example",
    }:
        raise ValueError("choose a distinct software name in tool.json")
    descriptor = root / "submissions" / bench / f"{name.casefold()}.json"
    builders = builder_models([{"model": model}])
    if descriptor.is_file() or _name_in_use(root, bench, name, builders):
        raise ValueError(f"tool.json name {name} is already in use in {bench}")
    for entry in ("run.sh", "build.sh"):
        path = tool_dir / entry
        if (entry == "run.sh" or path.exists()) and (
            not path.is_file() or not path.stat().st_mode & stat.S_IXUSR
        ):
            raise ValueError(f"{entry} must be an executable file")
    return name, version


def tool_capabilities(
    tool_dir: Path, bench: str, *, required: bool = False
) -> dict[str, list[str]] | None:
    """Read support from frozen metadata; absent historical declarations are unknown."""
    path = tool_dir / "tool.json"
    if not (path.exists() or path.is_symlink()):
        if required:
            raise ValueError("tool.json capabilities is required")
        return None
    if not path.is_file() or path.is_symlink():
        raise ValueError("tool.json must be a regular file")
    try:
        metadata = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError, RecursionError) as error:
        raise ValueError("tool.json could not be read as JSON") from error
    if not isinstance(metadata, dict):
        raise ValueError("tool.json must be a JSON object")  # noqa: TRY004  # Invalid JSON value.
    if "capabilities" not in metadata and not required:
        return None
    return normalize_capabilities(metadata.get("capabilities"), bench)


def _tool_json_problems(
    path: Path, bench: str, *, require_capabilities: bool
) -> list[str]:
    """Check metadata, requiring a support declaration only for fresh intake."""
    if not (path.exists() or path.is_symlink()):
        return (
            ["tool.json execution_profiles is required"] if require_capabilities else []
        )
    if not path.is_file():
        return ["tool.json must be a regular file"]
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as error:
        return [f"tool.json is not valid JSON: {error}"]
    except RecursionError:
        return ["tool.json is nested too deeply"]
    return _tool_json_shape_problems(
        data, bench, require_capabilities=require_capabilities
    )


def _tool_json_shape_problems(
    data: object, bench: str, *, require_capabilities: bool
) -> list[str]:
    if not isinstance(data, dict):
        return ["tool.json must be a JSON object"]
    version = data.get("version")  # absent and null both mean no version
    is_text_or_number = isinstance(version, (str, int, float)) and not isinstance(
        version, bool
    )
    found = []
    if version is not None and not is_text_or_number:
        found.append("tool.json version must be a string, a number or null")
    if require_capabilities or "execution_profiles" in data:
        try:
            validate_profiles(data.get("execution_profiles"), bench)
        except ValueError as error:
            found.append(f"tool.json {error}")
    if "capabilities" in data:
        try:
            normalize_capabilities(data.get("capabilities"), bench)
        except ValueError as error:
            found.append(f"tool.json {error}")
    return found


def _is_finite(value: object) -> bool:
    """Say whether value is a finite int or float; never raises.

    A JSON integer such as 10**400 is an int that math.isfinite cannot convert.
    """
    if type(value) not in (int, float):
        return False
    try:
        return math.isfinite(value)
    except OverflowError:
        return False


ENTRY_KEYS = ("status", "metric_key", "metric", "wall_s", "peak_gb")


def _entry_problems(name: str, entry: dict, primary: str) -> list[str]:
    """Check one dataset entry of a self_test: every field present and sane."""
    label = f"self_test.datasets.{name}"
    found = [f"{label}.{key} is missing" for key in ENTRY_KEYS if key not in entry]
    status = entry.get("status")
    if "status" in entry and not isinstance(status, str):
        found.append(f"{label}.status must be a string")
    if "metric_key" in entry and entry["metric_key"] != primary:
        found.append(f"{label}.metric_key must be {primary}")
    if "metric" in entry:
        metric = entry["metric"]
        failed = status in selfscore.MEASURED_FAILURES
        if not (_is_finite(metric) or (metric is None and failed)):
            found.append(
                f"{label}.metric must be a finite number "
                "(null only for a measured failure)"
            )
    for key in ("wall_s", "peak_gb"):
        value = entry.get(key)
        if value is not None and not (_is_finite(value) and value >= 0):
            found.append(f"{label}.{key} must be a finite number of at least 0 or null")
    return found


def _quality_problems(
    test: dict, core: list[str], config: dict, *, entries_ok: bool
) -> list[str]:
    """Check self_test.quality, and against the datasets when they are sound."""
    quality = test.get("quality")
    if selfscore.primary_direction(config) != "higher":
        return [] if quality is None else ["self_test.quality must be null here"]
    if not (_is_finite(quality) and 0 <= quality <= QUALITY_MAX):
        return [f"self_test.quality must be a finite number from 0 to {QUALITY_MAX}"]
    if not entries_ok:
        return []
    rows = [
        {
            "dataset": name,
            "status": test["datasets"][name]["status"],
            "metric": test["datasets"][name]["metric"],
        }
        for name in core
        if name in test["datasets"]
    ]
    expected = selfscore.category_quality(rows, config, core_names=core)
    if expected is None or abs(quality - expected) <= QUALITY_TOLERANCE:
        return []
    message = f"self_test.quality {quality} does not match the {expected:.1f} "
    return [
        message + "recomputed from its datasets. Re-create the self-test with the "
        "current kit using nbb check BENCH TOOL --core --report DESCRIPTOR."
    ]


def _report_panel(config: dict, test: dict) -> tuple[list[str], bool]:
    """Preserve submission checks and identify reports from a distinct local panel."""
    tiers = selfscore.read_core_tiers(ROOT / "config" / "policy.yaml")
    intake = selfscore.core_dataset_names(config, tiers)
    local = selfscore.local_dataset_names(config, tiers)
    scores = test.get("datasets", {})
    excluded = test.get("configuration_exclusions", [])
    if (
        not local
        or local == intake
        or (
            isinstance(scores, dict)
            and isinstance(excluded, list)
            and all(name in scores or name in excluded for name in intake)
            and set(scores).isdisjoint(set(local) - set(intake))
        )
    ):
        return intake, False
    return local, True


def _self_test_problems(descriptor: dict, tool_dir: Path, config: dict) -> list[str]:
    if "self_test" not in descriptor:
        return ["self_test is missing; run nbb check --core --report DESCRIPTOR"]
    test = descriptor["self_test"]
    if not isinstance(test, dict):
        return ["self_test must be an object"]
    found = []
    if tool_dir.is_dir() and test.get("artifact_sha256") != audit.artifact_sha256(
        tool_dir
    ):
        found.append(
            "self_test.artifact_sha256 differs from the tool directory; "
            "re-run nbb check --core --report after the last change"
        )
    try:
        core, local_only = _report_panel(config, test)
    except (OSError, ValueError) as error:
        return [*found, f"cannot read the core datasets: {error}"]
    exclusions = test.get("configuration_exclusions", [])
    allowed_exclusions = []
    if exclusions:
        try:
            bench = descriptor["catalog_key"].split("/")[0]
            profiles = capabilities.resolve_profiles(
                bench, tool_dir, {"kind": "agent", "tool": {}}, config, ROOT
            )
            selected = [
                (name, None, None, None, None, config["datasets"][name])
                for name in core
            ]
            _, excluded = capabilities.plan(
                profiles, bench, selected, ResourceClass(1, 1, None, None, "check")
            )
            allowed_exclusions = [name for name, _ in excluded]
        except (OSError, ValueError, KeyError) as error:
            found.append(f"cannot validate configuration exclusions: {error}")
        if exclusions != allowed_exclusions:
            found.append(
                "self_test.configuration_exclusions differ from execution profiles"
            )
    datasets = test.get("datasets")
    scored = datasets if isinstance(datasets, dict) else {}
    if local_only:
        found += [
            f"self_test.datasets has an unexpected dataset {name}"
            for name in sorted(scored.keys() - set(core))
        ]
    found += [
        f"self_test.datasets is missing core dataset {name}"
        for name in core
        if not isinstance(scored.get(name), dict) and name not in allowed_exclusions
    ]
    primary = config["bench"]["primary_metric"]
    entries = [
        problem
        for name in core
        if isinstance(scored.get(name), dict)
        for problem in _entry_problems(
            name, scored[name], config["datasets"][name].get("primary_metric", primary)
        )
    ]
    found += entries
    complete = all(
        isinstance(scored.get(name), dict) or name in allowed_exclusions
        for name in core
    )
    return found + _quality_problems(
        test, core, config, entries_ok=complete and not entries
    )


def execution_metadata(tool_dir: Path, bench: str, *, required: bool = False) -> dict:
    """Read fresh profiles unchanged; historical metadata may omit them."""
    path = tool_dir / "tool.json"
    if not path.exists() and not required:
        return {}
    if path.is_symlink() or not path.is_file():
        raise ValueError("tool.json must be a regular file with execution_profiles")
    try:
        metadata = json.loads(path.read_text(encoding="utf-8"))
    except (ValueError, RecursionError) as error:
        raise ValueError("tool.json is not valid JSON") from error
    if not isinstance(metadata, dict):
        raise ValueError("tool.json must be an object")  # noqa: TRY004  # Invalid submitted JSON.
    if "execution_profiles" not in metadata and not required:
        return {}
    return {
        "execution_profiles": validate_profiles(
            metadata.get("execution_profiles"), bench
        )
    }
