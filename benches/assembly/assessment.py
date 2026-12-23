"""Validate corrected assembly blocks and measure full-library read support."""

import csv
import hashlib
import json
import subprocess
from collections.abc import Iterable
from pathlib import Path

OVERLAP_CORRECTION = {
    "id": "final-trimmed-mappings-v1",
    "module_sha256": "a19a810d1c9b2069f331bb66a419ac49cba9eff0bfbd4aeddb53b7e975b13fe4",
    "caller_sha256": "02b70e3f5047e8adcbdd7fcede773061cd73fd794e3ed824464eb43180d9a45b",
}


class InvalidOutputError(ValueError):
    """The submitted assembly is missing or malformed."""


class ReadLibraryError(ValueError):
    """A pinned input library or its primary alignment count is inconsistent."""


def load_corrected_blocks(path: Path, fields: dict) -> dict:
    """Require exact, versioned QUAST blocks matching its reported sum and max."""
    try:
        captured = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as error:
        raise ValueError(f"corrected block receipt unavailable: {path}") from error
    if (
        captured.get("schema") != "assembly-corrected-blocks-v1"
        or captured.get("quast_version") != "5.3.0"
        or captured.get("overlap_correction") != OVERLAP_CORRECTION
        or captured.get("strict_na") is not True
        or captured.get("linear_references") is not True
    ):
        raise ValueError("corrected block evaluation policy differs")
    assemblies = captured.get("assemblies")
    if not isinstance(assemblies, list) or len(assemblies) != 1:
        raise ValueError("corrected blocks require exactly one assembly")
    assembly = assemblies[0]
    lengths = assembly.get("lengths")
    if not isinstance(lengths, list) or any(
        type(length) is not int or length < 0 for length in lengths
    ):
        raise ValueError("invalid corrected block lengths")
    if (
        sum(lengths) != fields["total_aligned_length"]
        or max(lengths, default=0) != (fields["largest_alignment"] or 0)
        or sum(lengths) > fields["total_length"]
    ):
        raise ValueError("corrected block lengths differ from QUAST report")
    if assembly.get("snapshot") != "assessed-contigs-0.fa":
        raise ValueError("corrected block assembly identity is missing")
    snapshot = path.parent / assembly["snapshot"]
    with snapshot.open("rb") as handle:
        digest = hashlib.file_digest(handle, "sha256").hexdigest()
    if digest != assembly.get("sha256"):
        raise ValueError("corrected block assembly identity differs")
    assembly["snapshot_path"] = snapshot
    return assembly


def count_primary_sam(lines: Iterable[str]) -> dict[str, int]:
    """Count reads, including both mates and unmapped records, exactly once."""
    total = mapped = 0
    for line in lines:
        if line.startswith("@"):
            continue
        columns = line.rstrip("\n").split("\t")
        if len(columns) < 11:
            raise ValueError("malformed SAM record")
        try:
            flag = int(columns[1])
        except ValueError as error:
            raise ValueError("invalid SAM flag") from error
        if flag < 0:
            raise ValueError("negative SAM flag")
        if flag & (0x100 | 0x800):
            continue
        total += 1
        mapped += not bool(flag & 0x4)
    return {"mapped_reads": mapped, "total_reads": total}


def fasta_records(path):
    """Stream FASTA records, rejecting empty, repeated or malformed contigs."""
    names = set()
    name, parts = None, []
    with Path(path).open("rb") as stream:
        for raw in stream:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(b">"):
                if name is not None:
                    if not parts:
                        raise ValueError("empty FASTA record")
                    yield name, b"".join(parts)
                ids = line[1:].split()
                if not ids or ids[0] in names:
                    raise ValueError("empty or duplicate FASTA ID")
                names.add(ids[0])
                name, parts = ids[0].decode(), []
            elif name is None or line.upper().strip(b"ACGTRYSWKMBDHVN"):
                raise ValueError("invalid DNA FASTA")
            else:
                parts.append(line)
    if not parts:
        raise ValueError("empty FASTA")
    yield name, b"".join(parts)


def filter_contigs(source: Path, destination: Path, env: dict[str, str]) -> None:
    """Keep the same >=500-bp assembly for QUAST and read-back mapping."""
    try:
        # Check the complete prediction, including contigs below the QUAST cutoff.
        for _ in fasta_records(source):
            pass
    except ValueError as error:
        raise InvalidOutputError(str(error)) from error
    command = ["seqkit", "seq", "--min-len", "500", "-o", str(destination), str(source)]
    with destination.with_suffix(".filter.log").open("w", encoding="utf-8") as log:
        completed = subprocess.run(
            command, env=env, stdout=log, stderr=log, check=False
        )
    if completed.returncode != 0 or destination.stat().st_size == 0:
        raise InvalidOutputError("no valid contigs of at least 500 bp")


def map_reads(
    dataset_dir: Path,
    target: Path,
    private_dir: Path,
    *,
    total_bases: int,
    threads: int,
    env: dict[str, str],
) -> dict:
    """Stream one full library through minimap2; preserve counts and its command."""
    with (dataset_dir / "manifest.tsv").open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if len(rows) != 1:
        raise ReadLibraryError("read-back mapping requires one manifest sample")
    presets = {"illumina": "sr", "hifi": "map-hifi", "ont": "map-ont"}
    tech = rows[0]["tech"]
    if tech not in presets:
        raise ReadLibraryError(f"unsupported read-back technology: {tech}")
    preset = presets[tech]
    reads = [dataset_dir / name for name in rows[0]["files"].split(",")]
    if len(reads) != (2 if tech == "illumina" else 1):
        raise ReadLibraryError(f"read-back file count differs for {tech}")
    command = [
        "minimap2",
        "-a",
        "-x",
        preset,
        "--secondary=no",
        "-I",
        str(total_bases + 1),
        "-t",
        str(max(1, threads - 2)),
        str(target),
        *(str(path) for path in reads),
    ]
    counts = _run_mapper(command, target.parent / "read-back.log", env)
    expected = _expected_reads(private_dir)
    if counts["total_reads"] == 0 or (
        expected is not None and counts["total_reads"] != expected
    ):
        raise ReadLibraryError(
            f"read-back primary count differs: {counts['total_reads']} != {expected}"
        )
    receipt = {
        **counts,
        "command": command,
        "preset": preset,
        "expected_reads": expected,
    }
    (target.parent / "read-back.json").write_text(
        json.dumps(receipt, indent=2) + "\n", encoding="utf-8"
    )
    return {
        **counts,
        "reads_mapped_fraction": counts["mapped_reads"] / counts["total_reads"],
        "read_mapping_preset": preset,
    }


def _run_mapper(
    command: list[str], log_path: Path, env: dict[str, str]
) -> dict[str, int]:
    """Drain SAM without storing a large alignment file or leaving a child running."""
    with (
        log_path.open("w", encoding="utf-8") as log,
        subprocess.Popen(
            command,
            env=env,
            stdout=subprocess.PIPE,
            stderr=log,
            text=True,
        ) as process,
    ):
        assert process.stdout is not None
        try:
            counts = count_primary_sam(process.stdout)
        except (OSError, ValueError):
            process.kill()
            process.wait()
            raise
        if process.wait() != 0:
            raise ValueError(f"read-back mapper failed; see {log_path}")
    return counts


def _expected_reads(private_dir: Path) -> int | None:
    """Normalize verified paired or single-library prepared read counts.

    Older releases without this receipt use SAM totals.
    """
    path = private_dir / "prepared.json"
    if not path.is_file():
        return None
    receipt = json.loads(path.read_text(encoding="utf-8"))
    stats = receipt.get("read_stats", {})
    if not stats:
        return None
    if not isinstance(stats, dict):
        raise ReadLibraryError("invalid prepared read counts")
    if "R1" in stats or "R2" in stats:
        if "reads" in stats or not all(
            isinstance(stats.get(mate), dict) for mate in ("R1", "R2")
        ):
            raise ReadLibraryError("incomplete or ambiguous paired read counts")
        counts = [
            _positive_read_count(stats[mate].get("reads")) for mate in ("R1", "R2")
        ]
        if counts[0] != counts[1]:
            raise ReadLibraryError("paired read counts differ")
        return sum(counts)
    reads = stats.get("reads")
    if isinstance(reads, dict):
        reads = reads.get("reads")
    return _positive_read_count(reads)


def _positive_read_count(value: object) -> int:
    """Reject booleans, coercions and empty libraries at the receipt boundary."""
    if type(value) is not int or value <= 0:
        raise ReadLibraryError("prepared read count must be a positive integer")
    return value
