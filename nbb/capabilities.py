"""Validate execution combinations and refuse incompatible assignments."""

import csv
import json
import re
from pathlib import Path

from .audit import artifact_sha256
from .resources import ResourceClass

__all__ = [
    "DEVICES",
    "EXIT_CONFIGURATION_HOLD",
    "READ_CATEGORIES",
    "READ_TECHNOLOGIES",
    "SEQUENCE_TYPES",
    "ConfigurationHoldError",
    "check_manifests",
    "dataset_sequence",
    "load_qualifications",
    "match_public_qualification",
    "match_qualification",
    "normalize_capabilities",
    "plan",
    "reference_capabilities",
    "reference_profiles",
    "require_plan",
    "resolve_profiles",
    "validate_bindings",
    "validate_profiles",
    "validate_qualifications",
]

SEQUENCE_TYPES = {
    "assembly": ("dna",),
    "readmapping": ("dna",),
    "variantcalling": ("dna",),
    "genecalling": ("dna",),
    "binning": ("dna",),
    "msa": ("protein",),
    "homology": ("protein",),
    "clustering": ("protein",),
    "orthologs": ("protein",),
    "phylo": ("dna", "protein"),
}
READ_TECHNOLOGIES = ("illumina", "ont", "hifi")
READ_CATEGORIES = frozenset({"assembly", "readmapping", "variantcalling"})
DEVICES = ("cpu", "gpu")
EXIT_CONFIGURATION_HOLD = 4


def normalize_capabilities(value: object, bench: str) -> dict[str, list[str]]:
    """Require category-specific arrays and return ordered, distinct values.

    Raises:
        ValueError: The declaration is missing, malformed or outside the contract.
    """
    if not isinstance(value, dict):
        raise ValueError("capabilities must be an object")  # noqa: TRY004  # Invalid JSON value.
    if bench not in SEQUENCE_TYPES:
        raise ValueError(f"capabilities: unknown category {bench}")
    allowed = {"sequence_types": SEQUENCE_TYPES[bench]}
    if bench in READ_CATEGORIES:
        allowed["read_technologies"] = READ_TECHNOLOGIES
    if value.keys() - allowed.keys():
        raise ValueError(f"capabilities: unknown or irrelevant keys for {bench}")
    normalized = {}
    for key, choices in allowed.items():
        entries = value.get(key)
        if not isinstance(entries, list) or not entries:
            raise ValueError(f"capabilities.{key} must be a nonempty array")
        if any(not isinstance(entry, str) or entry not in choices for entry in entries):
            raise ValueError(
                f"capabilities.{key} must contain only {', '.join(choices)}"
            )
        normalized[key] = [choice for choice in choices if choice in entries]
    return normalized


def reference_capabilities(
    bench: str, tracks: object, track_tags: dict
) -> dict[str, list[str]] | None:
    """Use explicit reference tracks or the category's sequence input contract.

    Missing or unrecognized read tracks leave support unknown. Dataset results
    and the scheduler's default of running all datasets supply no declaration.
    """
    if bench not in SEQUENCE_TYPES:
        return None
    declared = {"sequence_types": list(SEQUENCE_TYPES[bench])}
    if bench in READ_CATEGORIES:
        if not isinstance(tracks, list) or not tracks:
            return None
        technologies = []
        for track in tracks:
            tags = track_tags.get(track) if isinstance(track, str) else None
            if (
                not isinstance(tags, list)
                or not tags
                or any(tag not in READ_TECHNOLOGIES for tag in tags)
            ):
                return None
            technologies.extend(tags)
        declared["read_technologies"] = technologies
    return normalize_capabilities(declared, bench)


class ConfigurationHoldError(ValueError):
    """The requested assignment lacks explicit compatible execution support."""


def validate_profiles(value: object, bench: str) -> list[dict]:
    """Validate exact combinations without altering the declared bytes or ordering."""
    if bench not in SEQUENCE_TYPES:
        raise ConfigurationHoldError(f"unknown category {bench!r}")
    if not isinstance(value, list) or not value:
        raise ConfigurationHoldError("execution_profiles must be a nonempty array")
    fields = {"device", "sequence_type"}
    if bench in READ_CATEGORIES:
        fields.add("read_technologies")
    for profile in value:
        if not isinstance(profile, dict) or profile.keys() != fields:
            raise ConfigurationHoldError(
                f"execution_profiles require exactly {sorted(fields)}"
            )
        if profile["device"] not in DEVICES:
            raise ConfigurationHoldError("execution_profiles.device must be cpu or gpu")
        if profile["sequence_type"] not in SEQUENCE_TYPES[bench]:
            raise ConfigurationHoldError(f"invalid sequence_type for {bench}")
        if bench in READ_CATEGORIES:
            _read_set(profile["read_technologies"])
    return value


def resolve_profiles(
    bench: str, tool_dir: Path, meta: dict, config: dict, root: Path
) -> list[dict]:
    """Resolve source declarations or reviewed bindings to the complete artifact."""
    if meta["kind"] == "sota":
        return reference_profiles(bench, config, meta["tool"]["name"])
    metadata = _tool_metadata(tool_dir)
    if "execution_profiles" in metadata:
        profiles = validate_profiles(metadata["execution_profiles"], bench)
        recorded = meta["tool"].get("execution_profiles", profiles)
        if recorded != profiles:
            raise ConfigurationHoldError(
                "source and recorded execution_profiles differ"
            )
        _require_compatible_declarations(metadata, profiles, bench)
        return profiles
    binding_path = root / "benches" / bench / "execution-profiles.json"
    if not binding_path.is_file():
        raise ConfigurationHoldError(
            "unknown execution support: no profiles or artifact binding"
        )
    digest = artifact_sha256(tool_dir)
    try:
        bindings = json.loads(binding_path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as error:
        raise ConfigurationHoldError(
            "capability bindings are not valid JSON"
        ) from error
    validate_bindings(bindings, bench)
    matches = [entry for entry in bindings if entry["artifact_sha256"] == digest]
    if len(matches) != 1 or matches[0].get("bench") != bench:
        raise ConfigurationHoldError(
            "unknown execution support: no unique full-artifact binding"
        )
    profiles = validate_profiles(matches[0].get("profiles"), bench)
    _require_compatible_declarations(metadata, profiles, bench)
    return profiles


def _require_compatible_declarations(
    metadata: dict, profiles: list[dict], bench: str
) -> None:
    """Apply the same source declaration limit to explicit and bound profiles."""
    if "capabilities" in metadata:
        try:
            old = normalize_capabilities(metadata["capabilities"], bench)
        except ValueError as error:
            raise ConfigurationHoldError(
                f"invalid historical declaration: {error}"
            ) from error
        if any(
            profile["sequence_type"] not in old["sequence_types"]
            or not set(profile.get("read_technologies", [])).issubset(
                old.get("read_technologies", [])
            )
            for profile in profiles
        ):
            raise ConfigurationHoldError(
                "execution profiles exceed historical declaration"
            )


def reference_profiles(bench: str, config: dict, name: str) -> list[dict]:
    """Require explicit reference device and exact track combinations."""
    tool = config.get("tools", {}).get(name, {})
    if type(tool.get("gpu")) is not bool:
        raise ConfigurationHoldError(f"unknown execution device for reference {name}")
    device = "gpu" if tool["gpu"] else "cpu"
    profiles = []
    if bench in READ_CATEGORIES:
        tracks = tool.get("tracks")
        if not isinstance(tracks, list) or not tracks:
            raise ConfigurationHoldError(f"unknown read support for reference {name}")
        for track in tracks:
            tags = (
                config["bench"].get("tracks", {}).get(track)
                if isinstance(track, str)
                else None
            )
            # A track lists alternative technologies, not a hybrid input promise.
            technologies = _read_set(tags)
            for technology in READ_TECHNOLOGIES:
                if technology not in technologies:
                    continue
                profiles.append(
                    {
                        "device": device,
                        "sequence_type": "dna",
                        "read_technologies": [technology],
                    }
                )
    else:
        profiles = [
            {"device": device, "sequence_type": sequence}
            for sequence in SEQUENCE_TYPES.get(bench, ())
        ]
    if device == "cpu" and tool.get("gpu_capable") is True:
        profiles += [{**profile, "device": "gpu"} for profile in profiles]
    return validate_profiles(profiles, bench)


def plan(
    profiles: list[dict], bench: str, datasets: list, rc: ResourceClass
) -> tuple[list, list[tuple[str, str]]]:
    """Partition datasets by exact device, sequence and read requirements."""
    profiles = validate_profiles(profiles, bench)
    device = "gpu" if rc.gpu_model or rc.gpu_uuid else "cpu"
    eligible, excluded = [], []
    for dataset in datasets:
        name, _, _, _, _, config = dataset
        sequence = dataset_sequence(bench, config)
        reads = (
            _read_set(config.get("tags")) if bench in READ_CATEGORIES else frozenset()
        )
        if any(
            profile["device"] == device
            and profile["sequence_type"] == sequence
            and frozenset(profile.get("read_technologies", [])) == reads
            for profile in profiles
        ):
            eligible.append(dataset)
        else:
            excluded.append(
                (
                    name,
                    (
                        f"no {device}/{sequence}/"
                        f"{','.join(sorted(reads)) or 'sequence'} profile"
                    ),
                )
            )
    return eligible, excluded


def require_plan(
    profiles: list[dict], bench: str, datasets: list, rc: ResourceClass
) -> list:
    """Reject the whole explicit batch before any execution side effect."""
    eligible, excluded = plan(profiles, bench, datasets, rc)
    if excluded or not eligible:
        raise ConfigurationHoldError(
            "configuration hold: "
            + (
                "; ".join(f"{name}: {reason}" for name, reason in excluded)
                or "no compatible datasets"
            )
        )
    return eligible


def dataset_sequence(bench: str, config: dict) -> str:
    """Translate the phylogeny input vocabulary at one boundary."""
    if bench == "phylo":
        value = config.get("type")
        if value not in ("aa", "dna"):
            raise ConfigurationHoldError("phylo dataset requires type dna or aa")
        return "protein" if value == "aa" else "dna"
    return SEQUENCE_TYPES[bench][0]


def check_manifests(bench: str, config: dict, datasets: list) -> None:
    """Cross-check small manifest metadata only when manifest.tsv is an input."""
    if (
        bench not in {"assembly", "readmapping"}
        or "manifest.tsv" not in config["bench"]["run_inputs"]
    ):
        return
    for name, directory, _, _, _, dataset_config in datasets:
        expected = _read_set(dataset_config.get("tags"))
        try:
            with (directory / "manifest.tsv").open(
                encoding="utf-8", newline=""
            ) as handle:
                rows = csv.DictReader(handle, delimiter="\t")
                fields = rows.fieldnames or []
                technologies = [row.get("tech") for row in rows]
        except (OSError, UnicodeError, csv.Error) as error:
            raise ConfigurationHoldError(
                f"{name}: cannot read manifest.tsv: {error}"
            ) from error
        if "tech" not in fields:
            raise ConfigurationHoldError(f"{name}: manifest lacks tech")
        actual = _read_set(technologies, distinct=False)
        if actual != expected:
            raise ConfigurationHoldError(
                f"{name}: manifest technology differs from dataset tags"
            )


def _read_set(value: object, *, distinct: bool = True) -> frozenset[str]:
    if (
        not isinstance(value, list)
        or not value
        or any(
            not isinstance(item, str) or item not in READ_TECHNOLOGIES for item in value
        )
    ):
        raise ConfigurationHoldError(
            "read_technologies/tags require illumina, ont or hifi"
        )
    if distinct and len(set(value)) != len(value):
        raise ConfigurationHoldError("read_technologies/tags must be distinct")
    return frozenset(value)


def validate_bindings(value: object, bench: str) -> list[dict]:
    """Validate the tracked binding shape and reject ambiguous artifact keys."""
    if not isinstance(value, list):
        raise ConfigurationHoldError("capability bindings must be an array")
    seen = set()
    for entry in value:
        if not isinstance(entry, dict) or entry.keys() != {
            "bench",
            "artifact_sha256",
            "profiles",
            "note",
        }:
            raise ConfigurationHoldError("invalid capability binding fields")
        digest = entry["artifact_sha256"]
        if (
            not isinstance(digest, str)
            or not re.fullmatch(r"[a-f0-9]{64}", digest)
            or digest in seen
        ):
            raise ConfigurationHoldError(
                "capability binding requires unique full artifact SHA"
            )
        if (
            entry["bench"] != bench
            or not isinstance(entry["note"], str)
            or not entry["note"].strip()
        ):
            raise ConfigurationHoldError(
                "capability binding requires benchmark and evidence note"
            )
        validate_profiles(entry["profiles"], bench)
        seen.add(digest)
    return value


def validate_qualifications(value: object) -> list[dict]:
    """Validate exact immutable assignment and native-record qualifications."""
    if not isinstance(value, list):
        raise ConfigurationHoldError("assignment qualifications must be an array")
    seen = set()
    for entry in value:
        if not isinstance(entry, dict) or entry.keys() - {
            "historical_public_records"
        } != {
            "manifest_sha256",
            "case_id",
            "artifact_sha256",
            "native_record_sha256",
            "native_record_ids",
            "reason",
        }:
            raise ConfigurationHoldError("invalid assignment qualification fields")
        identifiers = entry["native_record_ids"]
        hashes = entry["native_record_sha256"]
        if not isinstance(identifiers, list) or any(
            not isinstance(identifier, str) or not identifier
            for identifier in identifiers
        ):
            raise ConfigurationHoldError("qualification requires native record IDs")
        if (
            not isinstance(hashes, list)
            or any(not isinstance(digest, str) for digest in hashes)
            or len(hashes) != len(set(hashes))
            or len(hashes) != len(identifiers)
        ):
            raise ConfigurationHoldError(
                "qualification requires distinct native record SHAs"
            )
        for digest in [entry["manifest_sha256"], entry["artifact_sha256"], *hashes]:
            if not isinstance(digest, str) or not re.fullmatch(r"[a-f0-9]{64}", digest):
                raise ConfigurationHoldError(
                    "qualification requires full SHA256 values"
                )
        key = (entry["manifest_sha256"], entry["case_id"])
        if (
            not isinstance(entry["case_id"], str)
            or not entry["case_id"]
            or key in seen
            or entry["reason"] != "configuration_error"
        ):
            raise ConfigurationHoldError(
                "invalid or duplicate assignment qualification"
            )
        _validate_public_bindings(
            entry.get("historical_public_records", []), identifiers
        )
        seen.add(key)
    return value


def load_qualifications(path: Path) -> list[dict]:
    """Load the tracked, reviewed assignment sidecar, with no private path lookup."""
    return validate_qualifications(json.loads(path.read_text(encoding="utf-8")))


def match_qualification(
    qualifications: list[dict],
    *,
    artifact_sha256: str,
    native_id: str,
    native_sha256: str,
    manifest_sha256: str | None = None,
    case_id: str | None = None,
) -> dict | None:
    """Match actual immutable native bytes, optionally cross-checking assignment.

    Public builds use the reviewed sidecar's manifest/case binding because old
    native records lack those fields. Campaign audits supply both actual keys.
    Never pass a record's self-supplied exclusion flag as evidence.
    """
    matches = [
        entry
        for entry in qualifications
        if entry["artifact_sha256"] == artifact_sha256
        and (native_id, native_sha256)
        in zip(entry["native_record_ids"], entry["native_record_sha256"], strict=True)
        and (manifest_sha256 is None or entry["manifest_sha256"] == manifest_sha256)
        and (case_id is None or entry["case_id"] == case_id)
    ]
    if len(matches) > 1:
        raise ConfigurationHoldError("ambiguous native assignment qualification")
    return matches[0] if matches else None


def _tool_metadata(tool_dir: Path) -> dict:
    """Read frozen tool metadata without accepting a link or malformed JSON."""
    path = tool_dir / "tool.json"
    if not path.exists() and not path.is_symlink():
        return {}
    if path.is_symlink() or not path.is_file():
        raise ConfigurationHoldError("tool.json must be a regular file")
    try:
        metadata = json.loads(path.read_text(encoding="utf-8"))
    except (ValueError, RecursionError) as error:
        raise ConfigurationHoldError("tool.json is not valid JSON") from error
    if not isinstance(metadata, dict):
        raise ConfigurationHoldError("tool.json must be an object")
    return metadata


def match_public_qualification(
    qualifications: list[dict],
    *,
    artifact_sha256: str,
    public_id: str,
    public_sha256: str,
) -> dict | None:
    """Match reviewed historical public bytes, never a native record digest.

    Hash the entire public object as UTF-8 JSON with ensure_ascii=False,
    sort_keys=True and separators=(",", ":"). Remove no fields.
    """
    matches = [
        entry
        for entry in qualifications
        if entry["artifact_sha256"] == artifact_sha256
        and {"id": public_id, "sha256": public_sha256}
        in entry.get("historical_public_records", [])
    ]
    if len(matches) > 1:
        raise ConfigurationHoldError("ambiguous historical public qualification")
    return matches[0] if matches else None


def _validate_public_bindings(bindings: object, native_ids: list[str]) -> None:
    """Validate public pins independently and require a known native identity."""
    if not isinstance(bindings, list):
        raise ConfigurationHoldError("historical_public_records must be an array")
    seen = set()
    for binding in bindings:
        if not isinstance(binding, dict) or binding.keys() != {"id", "sha256"}:
            raise ConfigurationHoldError("invalid historical public record fields")
        identifier, digest = binding["id"], binding["sha256"]
        if (
            not isinstance(identifier, str)
            or identifier not in native_ids
            or identifier in seen
        ):
            raise ConfigurationHoldError(
                "unknown or duplicate historical public record ID"
            )
        if not isinstance(digest, str) or not re.fullmatch(r"[a-f0-9]{64}", digest):
            raise ConfigurationHoldError("historical public record requires SHA256")
        seen.add(identifier)
