"""Self-score of a tool on the core datasets of one bench.

This module reads the policy and bench.toml and writes the self_test record of
a submission descriptor. It uses the standard library only, because `nbb check`
runs in a category environment that has neither PyYAML nor Pydantic.
"""

import json
import os
import re
import subprocess
from collections.abc import Callable
from datetime import datetime, timezone
from math import fsum
from pathlib import Path

import tomllib

from . import audit, bundle, distribution

_CORE_TIERS_LINE = re.compile(
    r"^core_tiers: \[([^\]#\n]*)\][ \t]*(?:#.*)?$", re.MULTILINE
)
_TIER_NAME = re.compile(r"[a-z][a-z0-9-]*")
SETTING_KEYS = (
    "bench",
    "dataset",
    "host",
    "threads",
    "mem_gb",
    "gpu",
    "timeout_s",
    "sota_mem_gb",
    "sota_timeout_s",
    "dori_sota_mem_gb",
    "dori_sota_timeout_s",
    "note",
)
_REQUIRED_SETTING_KEYS = SETTING_KEYS[:5]
_SETTINGS_KEY = "evaluation_settings:"
_SETTING_ITEM = re.compile(r" *-[ ]+\{([^{}#]*)\}[ \t]*(?:#.*)?")
# A plain YAML scalar: no quotes, commas, braces, brackets, `#` or `:`; it may
# not start with an indicator, but `-` starts one when a non-space follows.
_PLAIN_VALUE = re.compile(r"(?:[^\s'\",{}\[\]#:&*!|>%@`?-]|-(?=\S))[^'\",{}\[\]#:]*")
_TOP_LEVEL_KEY = re.compile(r"[A-Za-z_][A-Za-z0-9_-]*:")
_NAME_PATTERNS = {
    "bench": re.compile(r"[a-z0-9_-]+"),
    "dataset": re.compile(r"[A-Za-z0-9_-]+"),
    "host": re.compile(r"[A-Za-z0-9_.-]+"),
}
_COUNT = re.compile(r"[1-9][0-9]*")
_WHOLE_GIB = re.compile(r"([1-9][0-9]*)(?:\.0+)?")
_NULL_VALUES = ("", "null", "Null", "NULL", "~")
DESCRIPTOR_INDENT = 2
MEASURED_FAILURES = ("crash", "invalid", "oom", "timeout")


def read_core_tiers(policy_path: Path) -> list[str]:
    """Read core_tiers from the policy file without a YAML parser.

    The file must hold exactly one flow-style line, `core_tiers: [easy, hard]`,
    at the start of a line. Any other spelling (block list, quotes, a second
    line, an empty list) raises ValueError, so a change to the file's shape
    cannot pass unnoticed. nbb.leaderboard_policy.load_policy rejects a file
    that this reader reads differently from PyYAML.

    Raises:
        ValueError: The line is missing, repeated, or malformed.
    """
    text = Path(policy_path).read_text(encoding="utf-8")
    matches = _CORE_TIERS_LINE.findall(text)
    if len(matches) != 1:
        raise ValueError(
            f"{policy_path} must hold exactly one line like `core_tiers: [easy, hard]`"
        )
    tiers = [tier.strip() for tier in matches[0].split(",")]
    if not all(_TIER_NAME.fullmatch(tier) for tier in tiers):
        raise ValueError(f"core_tiers in {policy_path} has a malformed tier: {tiers!r}")
    return tiers


def budget_host(host: str, gpu: str | None) -> str:
    """Look up shared CPU limits without changing the measured execution host."""
    return "lawrencium" if host == "dori" and gpu is None else host


def tier2_budget(setting: dict, host: str) -> dict:
    """Apply a registered Dori CPU extension without changing the strict class."""
    if host != "dori" or setting.get("gpu") or not setting.get("dori_sota_mem_gb"):
        return setting
    return {
        **setting,
        "sota_mem_gb": setting["dori_sota_mem_gb"],
        "sota_timeout_s": setting["dori_sota_timeout_s"],
    }


def reference_config(path: Path) -> dict:
    """Load a released benchmark plus any new maintainer comparison tools."""
    config = tomllib.loads(path.read_text(encoding="utf-8"))
    extra = path.with_name("comparisons.toml")
    if extra.is_file():
        additions = tomllib.loads(extra.read_text(encoding="utf-8"))
        tools = config.setdefault("tools", {})
        if set(additions) != {"tools"} or tools.keys() & additions["tools"].keys():
            raise ValueError(f"{extra} may only add new tools")
        tools.update(additions["tools"])
    return config


def tier2_eligible(bench: str, name: str, tool: dict) -> bool:
    """Allow production voters and explicitly registered comparison presets."""
    return tool.get("b_voter") is True or (
        (bench, name)
        in {
            ("genecalling", "deeprok-gpu"),
            ("genecalling", "deeprok-meta"),
            ("homology", "hhblits"),
            ("homology", "last-sens"),
            ("homology", "psiblast"),
            ("homology", "pyhmmer"),
        }
        and tool.get("b_voter") is False
        and tool.get("runtime_reference") is False
    )


def read_cpu_classes(policy_path: Path, bench: str, host: str) -> dict[str, str]:
    """Read per-dataset CPU resource class strings for a bench from the policy file.

    A CPU entry is an evaluation_settings entry without a GPU. The class takes
    host, not the entry's own host: the check runs on the contributor's machine.
    Returns `{dataset: f"{threads}c-{mem_gb}g@{host}"}`.

    Raises:
        ValueError: An entry is outside the restricted syntax, or two CPU
            entries name the same bench and dataset.
    """
    classes: dict[str, str] = {}
    seen: set[tuple[str, str]] = set()
    for entry in read_evaluation_settings(policy_path):
        if entry["gpu"] is not None:
            continue
        pair = (entry["bench"], entry["dataset"])
        if pair in seen:
            raise ValueError(
                f"duplicate CPU evaluation_settings for {pair[0]}/{pair[1]}"
                f" in {policy_path}"
            )
        seen.add(pair)
        if entry["bench"] == bench:
            classes[entry["dataset"]] = f"{entry['threads']}c-{entry['mem_gb']}g@{host}"
    return classes


def read_evaluation_settings(policy_path: Path) -> list[dict]:
    """Read the evaluation_settings of the policy file without a YAML parser.

    The key is optional and at column 0. Its value is `[]` or a block in which
    each line that is not blank or a comment is one entry, a single-line flow
    mapping `- {key: value, ...}` with an optional trailing `# comment`. The
    keys come from SETTING_KEYS, in any order and without repeats; bench,
    dataset, host, threads and mem_gb are required. A value is a plain scalar:
    no quotes, commas, braces, brackets, `#` or `:`. `threads` and `timeout_s`
    are positive integers and `mem_gb` is a positive whole number of GiB
    (`64` or `64.0`). The Tier 2 limits follow the same number formats and
    may be empty, `null` or `~`. `gpu` and `note` may be empty, `null` or `~`.
    nbb.leaderboard_policy.load_policy rejects a file that this reader reads
    differently from PyYAML.

    Returns:
        One dict per entry with every key of SETTING_KEYS: the numbers as int,
        and absent optional fields as None.

    Raises:
        ValueError: The key is repeated or has another value, or an entry is
            outside the syntax; the message names the line.
    """
    lines = Path(policy_path).read_text(encoding="utf-8").splitlines()
    starts = [n for n, line in enumerate(lines) if line.startswith(_SETTINGS_KEY)]
    if not starts:
        return []
    if len(starts) > 1:
        raise ValueError(f"{policy_path}: {_SETTINGS_KEY[:-1]} appears twice")
    first = starts[0]
    inline = re.sub(r"(?:^|[ \t])#.*$", "", lines[first][len(_SETTINGS_KEY) :]).strip()
    if inline not in ("", "[]"):
        raise ValueError(
            f"{policy_path}: line {first + 1}: evaluation_settings must be `[]` "
            "or a block of one-line entries"
        )
    entries = []
    for number, line in enumerate(lines[first + 1 :], start=first + 2):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        if _TOP_LEVEL_KEY.match(line):
            break
        if line[:1] not in (" ", "\t", "-"):
            raise ValueError(
                f"{policy_path}: line {number}: neither an entry nor a top-level "
                f"key: {line.strip()!r}"
            )
        if inline == "[]":
            raise ValueError(
                f"{policy_path}: line {number}: evaluation_settings is `[]`, "
                "yet an entry follows"
            )
        entries.append(_read_setting(policy_path, number, line))
    return entries


def _read_setting(policy_path: Path, number: int, line: str) -> dict:
    """Parse one evaluation_settings line; raise ValueError naming it."""

    def fail(problem: str) -> ValueError:
        return ValueError(f"{policy_path}: line {number}: {problem}: {line.strip()!r}")

    match = _SETTING_ITEM.fullmatch(line)
    if match is None:
        raise fail("malformed evaluation_settings entry, want `- {key: value, ...}`")
    raw: dict[str, str] = {}
    for part in match[1].split(","):
        key, colon, value = part.partition(":")
        key, value = key.strip(), value.strip()
        if not colon or not key:
            raise fail("malformed evaluation_settings entry, want `key: value` pairs")
        if key not in SETTING_KEYS:
            raise fail(f"unknown key {key}")
        if key in raw:
            raise fail(f"the entry repeats the key {key}")
        raw[key] = value
    for key in _REQUIRED_SETTING_KEYS:
        if not raw.get(key):
            raise fail(f"missing {key}")
    entry: dict = dict.fromkeys(SETTING_KEYS)
    for key, value in raw.items():
        entry[key] = _setting_value(key, value, fail)
    memory, timeout = entry["sota_mem_gb"], entry["sota_timeout_s"]
    if memory is not None and memory < entry["mem_gb"]:
        raise fail("sota_mem_gb must be at least mem_gb")
    if timeout is not None:
        if entry["timeout_s"] is None:
            raise fail("sota_timeout_s requires timeout_s")
        if timeout < entry["timeout_s"]:
            raise fail("sota_timeout_s must be at least timeout_s")
    if entry["host"] == "lawrencium":
        if memory is not None and memory > 480:
            raise fail("Lawrencium sota_mem_gb exceeds 480 GiB")
        if timeout is not None and timeout > 252000:
            raise fail("Lawrencium sota_timeout_s exceeds 252000 seconds")
    dori_memory = entry["dori_sota_mem_gb"]
    dori_timeout = entry["dori_sota_timeout_s"]
    if dori_memory is not None or dori_timeout is not None:
        if entry["host"] != "lawrencium" or entry["gpu"]:
            raise fail("Dori Tier 2 limits require a shared CPU class")
        if memory is None or dori_memory is None or dori_memory < memory:
            raise fail("dori_sota_mem_gb must meet the registered sota_mem_gb")
        if timeout is None or dori_timeout is None or dori_timeout < timeout:
            raise fail("dori_sota_timeout_s must meet the registered sota_timeout_s")
    return entry


def _setting_value(
    key: str, value: str, fail: Callable[[str], ValueError]
) -> str | int | None:
    """Convert one raw value of an entry; raise through fail when it is bad."""
    if key in _NAME_PATTERNS:
        if not _NAME_PATTERNS[key].fullmatch(value):
            raise fail(f"{key} must match {_NAME_PATTERNS[key].pattern}, got {value!r}")
        return value
    if (
        key.removeprefix("dori_") in ("sota_mem_gb", "sota_timeout_s")
        and value in _NULL_VALUES
    ):
        return None
    if key in (
        "threads",
        "timeout_s",
        "sota_timeout_s",
        "dori_sota_mem_gb",
        "dori_sota_timeout_s",
    ):
        if not _COUNT.fullmatch(value):
            raise fail(f"{key} must be a positive integer, got {value!r}")
        return int(value)
    if key in ("mem_gb", "sota_mem_gb"):
        whole = _WHOLE_GIB.fullmatch(value)
        if whole is None:
            raise fail(f"{key} must be a positive whole number of GiB, got {value!r}")
        return int(whole[1])
    if value in _NULL_VALUES:
        return None
    if not _PLAIN_VALUE.fullmatch(value):
        raise fail(f"{key} must be a plain value without quotes or punctuation")
    return value


def core_dataset_names(
    config: dict, tiers: list[str], *, include_internal: bool = False
) -> list[str]:
    """Return the submission checker's cases or the full official panel."""
    return [
        name
        for name, entry in config.get("datasets", {}).items()
        if (
            entry.get("tier") in tiers
            or (not include_internal and entry.get("public_check"))
        )
        and (include_internal or entry.get("distribution", "public") == "public")
    ]


def local_dataset_names(config: dict, tiers: list[str]) -> list[str]:
    """Select only the ranked cases offered by the public installer."""
    ranked = core_dataset_names(config, tiers, include_internal=True)
    recipe = distribution.recipe_for(config["bench"]["name"])
    return distribution.local_cases(config, ranked, recipe)


def public_matches_official(config: dict, tiers: list[str]) -> bool:
    """Say whether the public score and official score cover the same cases."""
    if config["bench"]["name"] == "homology":
        # mmseqs-1m-v2-1k still uses public-digest target sampling locally.
        return False
    return local_dataset_names(config, tiers) == core_dataset_names(
        config, tiers, include_internal=True
    )


def primary_direction(config: dict) -> str | None:
    """Return the direction of the primary metric from [[bench.report_metrics]]."""
    primary = config["bench"]["primary_metric"]
    for metric in config["bench"].get("report_metrics", []):
        if metric.get("key") == primary:
            return metric.get("direction")
    return None


def dataset_quality(row: dict) -> float:
    """Score one core dataset from 0 to 100.

    A successful run gets 100 times its primary metric clipped to [0, 1]. A
    measured failure (MEASURED_FAILURES) gets 0.
    """
    if row["status"] != "ok" or row["metric"] is None:
        return 0.0
    return 100.0 * min(max(float(row["metric"]), 0.0), 1.0)


def category_quality(
    rows: list[dict], config: dict, *, core_names: list[str] | None = None
) -> float | None:
    """Return weighted panel Quality or the local mean for an unranked selection."""
    if primary_direction(config) != "higher":
        return None
    names = core_names if core_names is not None else [row.get("dataset") for row in rows]
    if not names:
        return None

    tier_mass = {"easy": 1, "medium": 3, "hard": 6}
    datasets = config.get("datasets", {})
    primary = {
        name: entry["ranking_weight"]
        for name, entry in datasets.items()
        if entry.get("tier") in tier_mass and (entry.get("ranking_weight") or 0) > 0
    }
    weights = {name: primary[name] for name in names if name in primary}
    if not weights:
        selected = set(names)
        return sum(
            dataset_quality(row) for row in rows if row.get("dataset") in selected
        ) / len(names)

    if len(weights) < len(primary):
        tier_totals = dict.fromkeys(tier_mass, 0.0)
        for name, weight in weights.items():
            tier_totals[datasets[name]["tier"]] += weight
        for name, weight in weights.items():
            tier = datasets[name]["tier"]
            weights[name] = tier_mass[tier] * weight / tier_totals[tier]

    earned = fsum(
        weights[row["dataset"]] * (dataset_quality(row) / 100.0)
        for row in rows
        if row.get("dataset") in weights
    )
    return 100.0 * (earned / fsum(weights.values()))


def cpu_model(cpuinfo: Path = Path("/proc/cpuinfo")) -> str:
    """Return the first `model name` of the host CPU, or "unknown"."""
    try:
        lines = cpuinfo.read_text(encoding="utf-8").splitlines()
    except OSError:
        return "unknown"
    for line in lines:
        if line.startswith("model name"):
            return line.partition(":")[2].strip()
    return "unknown"


def _commit_receipt(path: Path) -> str | None:
    if path.is_symlink() or not path.is_file():
        return None
    try:
        with path.open("rb") as stream:
            match = re.fullmatch(rb"([0-9a-f]{40}|[0-9a-f]{64})\n?", stream.read(66))
    except OSError:
        return None
    return match[1].decode("ascii") if match else None


def repo_commit(root: Path) -> str | None:
    """Identify the harness in a pinned run, a public kit or a Git checkout."""
    root = root.resolve()
    pinned = os.environ.get("NBB_PINNED_SOURCE")
    if pinned and Path(pinned).resolve() == root:
        return _commit_receipt(root.parent / "source-commit")
    kit_source = root / "KIT_SOURCE"
    if kit_source.exists() or kit_source.is_symlink():
        return _commit_receipt(kit_source)
    if not (root / ".git").exists():
        return None
    try:
        done = subprocess.run(
            ["git", "-C", str(root), "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            timeout=30,
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired):
        return None
    return done.stdout.strip() if done.returncode == 0 else None


def installed_manifest_sha256(config: dict, data_root: Path) -> str | None:
    """Return the manifest digest of the bench's installed data release, or None."""
    release = config["bench"].get("data_release")
    if release:
        path = data_root / ".nbb" / "manifests" / f"{release}.json"
        try:
            return bundle.manifest_sha256(json.loads(path.read_text(encoding="utf-8")))
        except (OSError, ValueError):
            pass
    receipt = data_root / ".nbb" / "public-rebuild.json"
    try:
        payload = json.loads(receipt.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    cases = payload.get("cases") if isinstance(payload, dict) else None
    if (
        isinstance(cases, dict)
        and bool(cases)
        and all(isinstance(entry, dict) and bool(entry) for entry in cases.values())
    ):
        return bundle.manifest_sha256(payload)
    return None


def build_self_test(
    config: dict,
    tool_dir: Path,
    resource_class: str,
    core_rows: list[dict],
    *,
    nbb_commit: str | None,
    data_manifests: dict[str, str | None],
    enforced: bool,
    core_names: list[str] | None = None,
) -> dict:
    """Assemble the self_test object of a submission descriptor.

    Args:
        config: The parsed bench.toml.
        tool_dir: The tool directory that was scored.
        resource_class: The class id the check named.
        core_rows: One evaluator row per core dataset.
        nbb_commit: The harness commit, or None when its identity is unavailable.
        data_manifests: Bench name mapped to the installed manifest digest.
        enforced: Whether the host enforced the caps of every checked class.
    """
    return {
        "nbb_commit": nbb_commit,
        "checked_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "resource_class": ", ".join(
            f"{class_id.strip().partition('@')[0]}@local"
            for class_id in resource_class.split(",")
        ),
        "cpu_model": cpu_model(),
        "enforced": enforced,
        "artifact_sha256": audit.artifact_sha256(tool_dir),
        "data_manifests": data_manifests,
        "quality": category_quality(core_rows, config, core_names=core_names),
        "configuration_exclusions": [
            name
            for name in (core_names or [])
            if name not in {row["dataset"] for row in core_rows}
        ],
        "datasets": {
            row["dataset"]: {
                "status": row["status"],
                "metric_key": row["metric_key"],
                "metric": row["metric"],
                "wall_s": row["wall"],
                "peak_gb": row.get("peak_gb"),
            }
            for row in core_rows
        },
    }


def write_self_test(descriptor: Path, self_test: dict) -> None:
    """Put self_test into the descriptor file and keep every other key in place.

    The key is added at the end, or replaced where it stands. The descriptor's
    artifact_sha256 takes the hash of the tree that was scored, so an edit to
    the tool needs only a new self-test. The file is rewritten through a
    temporary file so an interrupted run leaves the old one.

    Raises:
        FileNotFoundError: The descriptor does not exist.
    """
    descriptor = Path(descriptor)
    data = json.loads(descriptor.read_text(encoding="utf-8"))
    data["artifact_sha256"] = self_test["artifact_sha256"]
    data["self_test"] = self_test
    temporary = descriptor.with_name(descriptor.name + ".tmp")
    temporary.write_text(
        json.dumps(data, indent=DESCRIPTOR_INDENT) + "\n", encoding="utf-8"
    )
    temporary.replace(descriptor)
