"""Load the leaderboard policy and check it against the benchmark definitions."""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterable, Mapping
from pathlib import Path

import tomllib

import yaml
from pydantic import ValidationError

from nbb import selfscore
from nbb.leaderboard_policy_model import EvaluationSetting, LeaderboardPolicy
from nbb.resources import ResourceClass

SYNTAX_DOC = "docs/reference/leaderboard-policy.md"
READER_HOST = "reader-host"  # any host: the readers and the loader get the same one


class UniqueKeyLoader(yaml.SafeLoader):
    """YAML loader that rejects a mapping with a repeated key."""

    def construct_mapping(self, node: yaml.MappingNode, deep: bool = False) -> dict:  # noqa: FBT001, FBT002  # overrides the PyYAML signature
        """Build the mapping, raising ConstructorError on a duplicate key."""
        seen = set()
        for key_node, _ in node.value:
            key = self.construct_object(key_node, deep=True)
            try:
                repeated = key in seen
            except TypeError:  # a sequence or a mapping as a key
                raise yaml.constructor.ConstructorError(
                    problem=f"unhashable key {key!r}", problem_mark=key_node.start_mark
                ) from None
            if repeated:
                raise yaml.constructor.ConstructorError(
                    problem=f"duplicate key {key!r}", problem_mark=key_node.start_mark
                )
            seen.add(key)
        return super().construct_mapping(node, deep=deep)


def load_checkout_policy(root: Path) -> LeaderboardPolicy:
    """Validate a checkout's leaderboard policy against its dataset definitions."""
    benchmarks = {}
    for catalog in sorted((root / "benches").glob("*/bench.toml")):
        with catalog.open("rb") as stream:
            datasets = tomllib.load(stream).get("datasets", {})
        benchmarks[catalog.parent.name] = {
            "datasets": [{**row, "id": name} for name, row in datasets.items()]
        }
    return load_policy(root / "config/policy.yaml", benchmarks)


def load_policy(path: Path, benchmarks: Mapping[str, Mapping]) -> LeaderboardPolicy:
    """Parse the policy file and check it against the benchmark definitions.

    Args:
        path: YAML policy file.
        benchmarks: Benchmark id mapped to its definition. A definition has a
            `datasets` list of mappings with `id`, `tier`, and optional
            `distribution` and `origin_label` (checked when a tier is ranked).

    Returns:
        The validated policy.

    Raises:
        ValueError: The file does not match the schema, a core tier is unused,
            a dataset pair is unknown or duplicated, or the file
            is outside the restricted syntax that nbb.selfscore can read.
    """
    # UniqueKeyLoader subclasses SafeLoader. On malformed text PyYAML raises
    # open-ended classes (OverflowError, IndexError, AttributeError and more),
    # and each one means a bad file, so the parse step catches them all.
    try:
        document = yaml.load(path.read_text(encoding="utf-8"), Loader=UniqueKeyLoader)
    except Exception as error:
        raise ValueError(f"invalid leaderboard policy {path}: {error}") from error
    try:
        policy = LeaderboardPolicy.model_validate(document)
    except ValidationError as error:
        raise ValueError(f"invalid leaderboard policy {path}: {error}") from error
    datasets = {}
    for bench, definition in benchmarks.items():
        for dataset in definition["datasets"]:
            name, tier = dataset["id"], dataset["tier"]
            if tier in policy.core_tiers and (
                dataset.get("distribution") == "hold"
                or dataset.get("origin_label") == "Source unconfirmed"
            ):
                raise ValueError(
                    f"core dataset {bench}/{name} is held or source-unconfirmed"
                )
            datasets[bench, name] = tier
    check_core_tiers(policy.core_tiers, set(datasets.values()))
    check_settings(policy, datasets)
    check_restricted_syntax(path, policy)
    return policy


def check_restricted_syntax(path: Path, policy: LeaderboardPolicy) -> None:
    """Raise ValueError unless the standard-library readers read the file as PyYAML did.

    `nbb check` runs without PyYAML and reads the core tiers and the CPU classes
    with nbb.selfscore. A file that those readers refuse, or read differently,
    would give a contributor another class than the watcher runs.
    """
    settings = policy.evaluation_settings or []
    try:
        tiers = selfscore.read_core_tiers(path)
        entries = selfscore.read_evaluation_settings(path)
        classes = {
            bench: selfscore.read_cpu_classes(path, bench, READER_HOST)
            for bench in {s.bench for s in settings}
        }
    except ValueError as error:
        raise ValueError(
            f"policy {path} must follow the restricted syntax in {SYNTAX_DOC}: {error}"
        ) from error
    expected_classes = {
        bench: {
            s.dataset: ResourceClass(s.threads, s.mem_gb, None, None, READER_HOST).id()
            for s in settings
            if s.bench == bench and not s.gpu
        }
        for bench in classes
    }
    if (
        tiers != list(policy.core_tiers)
        or entries != [_setting_entry(s) for s in settings]
        or classes != expected_classes
    ):
        raise ValueError(
            f"policy {path} must follow the restricted syntax in {SYNTAX_DOC}: "
            "the standard-library reader reads it differently from the YAML loader"
        )


def _setting_entry(setting: EvaluationSetting) -> dict:
    """Return a setting in the form of nbb.selfscore.read_evaluation_settings."""
    extended = setting.sota_mem_gb
    memory = setting.mem_gb
    return {
        "bench": setting.bench,
        "dataset": setting.dataset,
        "host": setting.host,
        "threads": setting.threads,
        "mem_gb": int(memory) if float(memory).is_integer() else memory,
        "gpu": setting.gpu or None,
        "timeout_s": setting.timeout_s,
        "sota_mem_gb": int(extended)
        if extended is not None and extended.is_integer()
        else extended,
        "sota_timeout_s": setting.sota_timeout_s,
        "dori_sota_mem_gb": setting.dori_sota_mem_gb,
        "dori_sota_timeout_s": setting.dori_sota_timeout_s,
        "note": setting.note,
    }


def check_core_tiers(core_tiers: Iterable[str], used_tiers: set[str]) -> None:
    """Raise ValueError when a core tier is not the tier of any dataset."""
    for tier in core_tiers:
        if tier not in used_tiers:
            raise ValueError(f"core tier {tier!r} is not used by any dataset")


def check_settings(
    policy: LeaderboardPolicy, datasets: Mapping[tuple[str, str], str]
) -> None:
    """Reject unknown datasets and repeated CPU or exact GPU model settings."""
    settings = policy.evaluation_settings or []
    for setting in settings:
        if (setting.bench, setting.dataset) not in datasets:
            pair = (setting.bench, setting.dataset)
            raise ValueError(f"evaluation setting for unknown dataset {pair}")
    devices = Counter((s.bench, s.dataset, s.gpu or None) for s in settings)
    for key, count in devices.items():
        if count > 1:
            raise ValueError(f"duplicate evaluation setting for {key}")
    for setting in settings:
        if setting.mem_gb <= 0:
            raise ValueError(f"mem_gb must be above 0 for {setting.bench}")
        memory, timeout = setting.sota_mem_gb, setting.sota_timeout_s
        if memory is not None and (memory <= 0 or memory < setting.mem_gb):
            raise ValueError("sota_mem_gb must be positive and at least mem_gb")
        if timeout is not None:
            if setting.timeout_s is None:
                raise ValueError("sota_timeout_s requires timeout_s")
            if timeout < setting.timeout_s:
                raise ValueError("sota_timeout_s must be at least timeout_s")
        if setting.host == "lawrencium":
            if memory is not None and memory > 480:
                raise ValueError("Lawrencium sota_mem_gb exceeds 480 GiB")
            if timeout is not None and timeout > 252000:
                raise ValueError("Lawrencium sota_timeout_s exceeds 252000 seconds")
