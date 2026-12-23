"""Run records: one JSON file per benchmark run."""

import json
from dataclasses import asdict, dataclass, fields
from datetime import datetime
from pathlib import Path

from .capabilities import normalize_capabilities, validate_profiles

STATUSES = (
    "ok",
    "timeout",
    "oom",
    "crash",
    "invalid",
    "unsupported",
    "policy_excluded",
)

# Ids double as filenames, so they stay portable across shells and filesystems.
_ID_CHARS = set("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789._-")

_RESOURCE_FIELDS = ("wall_s", "cpu_s", "peak_rss_gb", "gpu_util_mean", "gpu_mem_peak_mb")


@dataclass
class Record:
    id: str
    bench: str
    tier: str
    dataset: str
    # Serialized as "class"; "class" is reserved in Python, hence the underscore.
    class_: dict
    tool: dict
    agent: dict | None
    host: str
    harness_version: str
    scoring_version: str
    started: str
    ended: str | None
    wall_s: float | None
    cpu_s: float | None
    peak_rss_gb: float | None
    gpu_util_mean: float | None
    gpu_mem_peak_mb: float | None
    status: str
    metrics: dict
    audit: dict | None
    legacy: bool = False
    legacy_source: str | None = None
    replicate: int = 1
    gpu_info: dict | None = None  # static GPU facts (nbb.resources.gpu_static_info)
    execution: dict | None = None  # run/build return codes, logs, and failure evidence

    protocol_version: str | None = None
    build_session_id: str | None = None
    timing_protocol: str | None = None
    payload_wall_s: float | None = None
    input_sha256: str | None = None
    dataset_manifest_sha256: str | None = None
    output_sha256: str | None = None
    measured_dataset_version: str | None = None

_FIELD_NAMES = {f.name for f in fields(Record)}


def _sanitize(text: str) -> str:
    return "".join(c if c in _ID_CHARS else "-" for c in text)


def make_id(bench, dataset, tool_name, class_id, started, replicate=1) -> str:
    stamp = datetime.fromisoformat(started).strftime("%Y%m%dT%H%M%S")
    raw = f"{stamp}_{bench}_{dataset}_{tool_name}_{class_id}"
    if int(replicate) != 1:
        raw += f"_r{int(replicate)}"
    return _sanitize(raw)


def class_id(cls: dict) -> str:
    mem = cls.get("mem_gb")
    out = f"{cls.get('threads')}c-{'?' if mem is None else mem}g"
    gpu = cls.get("gpu")
    if gpu:
        out += "-" + "".join(c for c in str(gpu).lower() if c.isalnum())
    return f"{out}@{cls.get('host')}"


def to_dict(record: Record) -> dict:
    d = asdict(record)
    # Historical records retain their original field set when round-tripped.
    for key in ("protocol_version", "build_session_id", "timing_protocol", "payload_wall_s",
                "input_sha256", "dataset_manifest_sha256", "output_sha256", "measured_dataset_version"):
        if d[key] is None:
            del d[key]
    d["class"] = d.pop("class_")
    return d


def from_dict(d: dict) -> Record:
    d = dict(d)
    if "class" in d:
        d["class_"] = d.pop("class")
    # Unknown keys are dropped so older/richer files still load.
    return Record(**{k: v for k, v in d.items() if k in _FIELD_NAMES})


def _external_problems(agent: dict) -> list[str]:
    """Problems of the agent block of a tool built outside this harness.

    Such a record is a claim by its contributor: the block must carry the
    self-reported builders, harness and development, and say so.
    """
    problems = []
    builders = agent.get("builders")
    if (
        not isinstance(builders, list)
        or not builders
        or not all(isinstance(b, dict) and b.get("model") for b in builders)
    ):
        problems.append("external agent needs builders, each with a model")
    harness = agent.get("harness")
    if (
        not isinstance(harness, dict)
        or not harness.get("name")
        or not harness.get("version")
    ):
        problems.append("external agent needs a harness with name and version")
    if not isinstance(agent.get("development"), dict):
        problems.append("external agent needs a development block")
    if agent.get("provenance") != "self-reported":
        problems.append("external agent provenance must be self-reported")
    if "contributor" not in agent:
        problems.append("external agent needs a contributor key (null when unknown)")
    return problems


def _execution_problems(
    execution: object, *, status: str, allow_uncapped: bool
) -> list[str]:
    """Return what is wrong with a record's execution block."""
    if not isinstance(execution, dict):
        return ["execution must be a dict or null"]
    problems = []
    if status == "policy_excluded":
        if (
            execution.get("stage") != "policy"
            or execution.get("resource_tier") != 1
            or execution.get("cap_scope") != "dataset"
            or type(execution.get("cap_s")) is not int
            or execution["cap_s"] <= 0
        ):
            problems.append(
                "policy exclusion needs a Tier 1 policy stage and positive dataset cap"
            )
    elif execution.get("stage") not in ("build", "run"):
        problems.append("execution.stage must be build or run")
    if execution.get("mem_capped") is False and not allow_uncapped:
        problems.append(
            "execution.mem_capped is false: the run had no memory cap "
            "and cannot enter the results store"
        )
    return problems


def validate(record: Record, *, allow_uncapped: bool = False) -> list[str]:  # noqa: C901, PLR0912  # the existing field checks, one branch each
    """Return what is wrong with a record; empty means it may enter a store.

    Every path into the results store validates first: a local evaluation, a
    campaign import, a legacy import. A record that says its run had no memory
    cap (`execution.mem_capped` false) is refused unless allow_uncapped; only
    `nbb check --unenforced` sets that, for records that stay under its work dir.
    """
    problems = []
    for name in ("id", "bench", "tier", "dataset", "host", "harness_version",
                 "scoring_version", "started", "status"):
        if not getattr(record, name, None):
            problems.append(f"missing required field: {name}")
    if (not isinstance(record.class_, dict) or record.class_.get("threads") is None
            or not record.class_.get("host")):
        problems.append("class must be a dict with threads and host")
    tool = record.tool if isinstance(record.tool, dict) else {}
    if not tool.get("name") or not tool.get("kind"):
        problems.append("tool must have name and kind")
    elif tool["kind"] not in ("sota", "agent"):
        problems.append(f"bad tool kind: {tool['kind']}")
    if "capabilities" in tool:
        try:
            normalize_capabilities(tool["capabilities"], record.bench)
        except ValueError as error:
            problems.append(f"tool.{error}")
    if "execution_profiles" in tool:
        try:
            validate_profiles(tool["execution_profiles"], record.bench)
        except ValueError as error:
            problems.append(f"tool.{error}")
    if not isinstance(record.metrics, dict):
        problems.append("missing required field: metrics")
    if record.status and record.status not in STATUSES:
        problems.append(f"bad status: {record.status}")
    for name in _RESOURCE_FIELDS:
        value = getattr(record, name)
        if value is not None and value < 0:
            problems.append(f"negative {name}")
    if type(record.replicate) is not int or record.replicate < 1:
        problems.append("replicate must be >= 1")
    if record.protocol_version == "2.0":
        problems.extend(development_problems(record.agent or {}, record.build_session_id))
        if record.execution and record.timing_protocol not in {"bwrap-untraced", "bwrap-strace-audit"}:
            problems.append("invalid protocol 2.0 inference timing")
    if isinstance(record.execution, dict):
        for field in ("timing_protocol", "payload_wall_s", "input_sha256", "output_sha256",
                      "dataset_manifest_sha256", "measured_dataset_version"):
            top = getattr(record, field)
            if field in record.execution and top is not None and top != record.execution[field]:
                problems.append(f"{field} differs between record and execution")
    if record.status == "policy_excluded" and (
        tool.get("kind") != "sota" or record.execution is None
    ):
        problems.append("policy exclusion requires a SOTA tool and execution evidence")
    if record.execution is not None:
        problems += _execution_problems(
            record.execution, status=record.status, allow_uncapped=allow_uncapped
        )
    if tool.get("kind") == "agent" and not record.legacy and record.agent is None:
        problems.append("agent block required for tool.kind == agent unless legacy")
    if isinstance(record.agent, dict) and record.agent.get("mode") == "external":
        problems += _external_problems(record.agent)
    return problems


def development_problems(builder: dict, session: str | None) -> list[str]:
    """Validate the evidence retained by a protocol 2.0 build."""
    expected = {"protocol_version": "2.0", "net": "api-only", "budget_s": 10800,
                "attempts": 1, "reuse_published": False, "build_session_id": session}
    problems = [f"invalid protocol 2.0 agent.{field}" for field, value in expected.items()
                if value is None or type(builder.get(field)) is not type(value) or builder[field] != value]
    sessions = builder.get("build_sessions")
    if (not isinstance(sessions, list) or len(sessions) != 3 or
            not all(isinstance(s, str) and s.strip() for s in sessions) or
            len(set(sessions)) != 3 or session not in sessions):
        problems.append("invalid protocol 2.0 build session roster")
    return problems


def save(record: Record, runs_dir: Path) -> Path:
    runs_dir = Path(runs_dir)
    runs_dir.mkdir(parents=True, exist_ok=True)
    path = runs_dir / f"{record.id}.json"
    content = json.dumps(to_dict(record), indent=2, sort_keys=True) + "\n"
    # Saving the identical record again is a no-op; anything else is a collision.
    if path.exists() and path.read_text() != content:
        raise FileExistsError(f"refusing to overwrite {path} with different content")
    path.write_text(content)
    return path


def load_all(runs_dir: Path) -> list[Record]:
    runs_dir = Path(runs_dir)
    if not runs_dir.is_dir():
        return []
    records = []
    for path in sorted(runs_dir.glob("*.json")):
        if not path.is_file():
            continue
        try:
            data = json.loads(path.read_text())
        except (json.JSONDecodeError, UnicodeDecodeError):
            continue
        if isinstance(data, dict):
            records.append(from_dict(data))
    return records
