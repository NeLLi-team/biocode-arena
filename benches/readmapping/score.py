"""Score each read/mate using its first primary record, including unmapped firsts.

All-placement F1 includes every MAPQ. Confidence diagnostics use tied AP
with 255 ranked last. See docs/reference/metrics.md for placement and
sequence validation and the fixed sampling protocol.
"""

import gzip
import random
import re
import zlib
from contextlib import contextmanager
from array import array
from dataclasses import dataclass
from pathlib import Path
from typing import NamedTuple

import numpy as np

__all__ = ["EvaluatorError", "InvalidOutputError", "cigar_lengths", "score_run"]

HIGH_MAPQ = 30
MAPQ_LEVELS = 256
MIN_SAM_FIELDS = 11
FLAG_PROPER_PAIR = 0x2
FLAG_UNMAPPED = 0x4
FLAG_REVERSE = 0x10
FLAG_FIRST_IN_PAIR = 0x40
FLAG_SECOND_IN_PAIR = 0x80
FLAG_NOT_PRIMARY = 0x100 | 0x800
MATE_SUFFIXES = ("/1", "/2")
TRUTH_COLUMNS = ("pair", "mate", "contig", "start0", "end0", "strand", "eligible")
METRIC_KEYS = (
    "f1",
    "precision",
    "recall",
    "f1_mapq20",
    "ap_mapq",
    "oracle_f1",
    "frac_mapped",
    "frac_pair_ok",
)

_IUPAC = re.compile(rb"[ACGTRYSWKMBDHVN]+", re.IGNORECASE)
_QUALITY = re.compile(rb"[!-~]+")
_CIGAR = re.compile(r"(?:[0-9]+[MIDNSHP=X])+")
_CIGAR_OPERATION = re.compile(r"([0-9]+)([MIDNSHP=X])")
# Operation letters in SAM order: H only first or last, S only at the ends
# with at most H outside it.
_CLIPPING_ORDER = re.compile(r"H?S?[^HS]*S?H?")
_REFERENCE_OPERATIONS = frozenset("MDN=X")
_QUERY_OPERATIONS = frozenset("MIS=X")


class InvalidOutputError(ValueError):
    """A SAM record contradicts the input or its CIGAR."""


class EvaluatorError(RuntimeError):
    """A required reference, FASTQ or truth file is missing or malformed."""


@contextmanager
def evaluator_input():
    try:
        yield
    except (OSError, EOFError, zlib.error, ValueError, IndexError) as error:
        raise EvaluatorError(str(error)) from error


class SamRecord(NamedTuple):
    """The SAM columns that scoring reads.

    ``ref_length`` is the number of reference bases of the alignment; it is None
    for an unmapped record and for a mapped record with CIGAR ``*``.
    """

    name: str
    flag: int
    contig: str
    pos: int
    mapq: int
    ref_length: int | None
    query_length: int = 0
    aligned: int = 0


@dataclass(frozen=True, slots=True)
class Truth:
    """Origin of every read, as arrays indexed by ``2 * (pair - 1) + (mate - 1)``.

    ``contig`` holds -1 where the index has no truth row. A single-end dataset
    (long reads) has truth rows for mate 1 only, so every odd index is empty.
    """

    contig_codes: dict[str, int]
    contig: np.ndarray
    start: np.ndarray
    end: np.ndarray
    is_reverse: np.ndarray
    is_eligible: np.ndarray
    is_single_end: bool


@dataclass(slots=True)
class Tally:
    """What the output says about each read, indexed like ``Truth``."""

    is_mapped: np.ndarray
    is_correct: np.ndarray
    is_proper: np.ndarray
    mapq: np.ndarray
    is_seen: np.ndarray
    n_records: int = 0
    n_matched: int = 0
    n_duplicates: int = 0
    n_unknown: int = 0

    @classmethod
    def empty(cls, n_reads: int) -> "Tally":
        """Return a tally of ``n_reads`` reads with no output seen yet."""
        return cls(
            is_mapped=np.zeros(n_reads, dtype=bool),
            is_correct=np.zeros(n_reads, dtype=bool),
            is_proper=np.zeros(n_reads, dtype=bool),
            mapq=np.zeros(n_reads, dtype=np.uint8),
            is_seen=np.zeros(n_reads, dtype=bool),
        )

    def add(self, record: SamRecord, truth: Truth) -> None:
        """Count one SAM record; the first primary record of a read wins."""
        self.n_records += 1
        if record.flag & FLAG_NOT_PRIMARY:
            return
        key = read_key(record, len(truth.contig), is_single_end=truth.is_single_end)
        if key is None:
            self.n_unknown += 1
            return
        self.n_matched += 1
        if self.is_seen[key]:
            self.n_duplicates += 1
            return
        self.is_seen[key] = True
        if record.flag & FLAG_UNMAPPED:
            return
        self.is_mapped[key] = True
        self.mapq[key] = record.mapq
        self.is_proper[key] = bool(record.flag & FLAG_PROPER_PAIR)
        self.is_correct[key] = matches_truth(record, truth, key)


def score_run(
    dataset_dir: Path,
    out_path: Path,
    private_dir: Path,
    wall_s: float,  # noqa: ARG001  # signature fixed by the harness; time is not scored
) -> dict:
    """Validate SAM placements, replay sampled CIGARs and score eligible reads."""
    with evaluator_input():
        truth = load_truth(Path(private_dir) / "truth.tsv")
        references = load_reference(Path(dataset_dir) / "ref.fa")
        files = read_files(Path(dataset_dir), truth.is_single_end)
        lengths = np.zeros(len(truth.contig), dtype=np.int32)
        for key, sequence in input_reads(files, truth):
            if lengths[key]:
                raise EvaluatorError("duplicate evaluator FASTQ read")
            lengths[key] = len(sequence)
        if np.any(lengths[truth.contig >= 0] == 0):
            raise EvaluatorError("input FASTQ does not cover truth reads")
    try:
        tally = tally_records(Path(out_path), truth, references, lengths)
    except InvalidOutputError:
        raise
    except (OSError, ValueError) as error:
        return failure(f"cannot read {out_path}: {error}")
    mapped = np.flatnonzero(tally.is_mapped)
    selected = random.Random(42).sample(range(len(mapped)), min(1000, len(mapped)))
    keys = {int(mapped[i]) for i in selected}
    with evaluator_input():
        queries = (
            {k: seq for k, seq in input_reads(files, truth) if k in keys}
            if keys
            else {}
        )
        if queries.keys() != keys:
            raise EvaluatorError("sampled read missing from evaluator FASTQ")
    try:
        replay_n = (
            verify_sample(Path(out_path), truth, queries, references) if keys else 0
        )
    except InvalidOutputError:
        raise
    except (OSError, ValueError) as error:
        return failure(f"cannot read {out_path}: {error}")
    if tally.n_records == 0:
        return failure(f"no alignment records in {out_path}")
    if tally.n_matched == 0:
        return failure(
            "no record names a read of the input (read names are r<N>/1 and r<N>/2)"
        )
    metrics = summarize(truth, tally)
    strata = Path(private_dir) / "strata.tsv"
    if strata.is_file():
        with evaluator_input():
            metrics.update(panel_metrics(strata, truth, tally))
    return {**metrics, "cigar_replay_n": replay_n, "failed": False, "reason": None}


def load_reference(path):
    refs = {}
    sequence = None
    with path.open("rb") as stream:
        for raw in stream:
            line = raw.strip()
            if line.startswith(b">"):
                fields = line[1:].split()
                if not fields:
                    raise ValueError("empty reference identifier")
                name = fields[0].decode()
                if name in refs:
                    raise ValueError(f"duplicate reference {name}")
                sequence = refs[name] = bytearray()
            elif line:
                if sequence is None:
                    raise ValueError("reference bases precede the first identifier")
                if not _IUPAC.fullmatch(line):
                    raise EvaluatorError(f"invalid reference bases in {name}")
                sequence.extend(line.upper())
    if not refs or not all(refs.values()):
        raise ValueError("empty reference sequence")
    return refs


def read_files(directory, single_end):
    manifest = directory / "manifest.tsv"
    lines = manifest.read_text().splitlines()
    if len(lines) != 2 or lines[0].split("\t") != ["sample", "tech", "files"]:
        raise EvaluatorError(f"invalid evaluator manifest: {manifest}")
    fields = lines[1].split("\t")
    if (
        len(fields) != 3
        or not all(fields)
        or fields[1] not in {"illumina", "hifi", "ont"}
    ):
        raise EvaluatorError(f"invalid evaluator manifest row: {manifest}")
    if (fields[1] == "illumina") == single_end:
        raise EvaluatorError(
            f"evaluator manifest technology and truth mates disagree: {manifest}"
        )
    names = fields[2].split(",")
    if (
        len(set(names)) != len(names)
        or len(names) != (1 if single_end else 2)
        or any(
            not name or Path(name).is_absolute() or ".." in Path(name).parts
            for name in names
        )
    ):
        raise EvaluatorError(f"invalid evaluator FASTQ list: {manifest}")
    return [directory / name for name in names]


def input_reads(files, truth):
    for mate, path in enumerate(files):
        opener = gzip.open if path.suffix == ".gz" else open
        with opener(path, "rb") as stream:
            suffix = str(mate + 1).encode()
            for header in stream:
                sequence = stream.readline().rstrip(b"\r\n").upper()
                plus = stream.readline()
                quality = stream.readline().rstrip(b"\r\n")
                name = header.split(maxsplit=1)[0] if header.strip() else b""
                stem, slash, mate_suffix = name.partition(b"/")
                if (
                    not stem.startswith(b"@r")
                    or not stem[2:].isdigit()
                    or (slash and mate_suffix != suffix)
                    or not _IUPAC.fullmatch(sequence)
                    or not _QUALITY.fullmatch(quality)
                    or not plus.startswith(b"+")
                    or len(quality) != len(sequence)
                ):
                    raise EvaluatorError(f"invalid evaluator FASTQ in {path.name}")
                key = 2 * (int(stem[2:]) - 1) + mate
                if not 0 <= key < len(truth.contig) or truth.contig[key] < 0:
                    raise EvaluatorError(f"unknown evaluator read {name!r}")
                yield key, sequence


def verify_sample(sam, truth, queries, references):
    replay_n = 0
    with sam.open() as stream:
        for line in stream:
            if line.startswith("@") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            flag = int(fields[1])
            if flag & FLAG_NOT_PRIMARY:
                continue
            record = SamRecord(
                fields[0], flag, fields[2], int(fields[3]), int(fields[4]), None
            )
            key = read_key(record, len(truth.contig), is_single_end=truth.is_single_end)
            if key not in queries:
                continue
            query = queries.pop(key)
            if fields[5] != "*":
                verify_alignment(fields, flag, query, references[record.contig])
                replay_n += 1
            if not queries:
                break
    return replay_n


def verify_alignment(fields, flag, query, reference):
    if flag & FLAG_REVERSE:
        query = query.translate(bytes.maketrans(b"ACGTRYMKBDHV", b"TGCAYRKMVHDB"))[::-1]
    operations = [(int(n), op) for n, op in _CIGAR_OPERATION.findall(fields[5])]
    left = operations[0][0] if operations[0][1] == "H" else 0
    end = len(query) - (operations[-1][0] if operations[-1][1] == "H" else 0)
    if fields[9] != "*" and fields[9].upper().encode() != query[left:end]:
        raise InvalidOutputError("SAM SEQ differs from oriented input read")
    q, r = 0, int(fields[3]) - 1
    low = high = 0
    has_m = False
    for n, op in operations:
        if op in "M=X":
            has_m |= op == "M"
            for a, b in zip(query[q : q + n], reference[r : r + n], strict=True):
                unambiguous = a in b"ACGT" and b in b"ACGT"
                if unambiguous and ((op == "=" and a != b) or (op == "X" and a == b)):
                    raise InvalidOutputError("CIGAR match/mismatch contradicts reference")
                if a != b:
                    low += 1
                    high += 1
                elif not unambiguous:
                    high += 1
        elif op in "ID":
            low += n
            high += n
        if op in "HMIS=X":
            q += n
        if op in "MDN=X":
            r += n
    tags = [tag for tag in fields[11:] if tag.startswith("NM:")]
    if tags:
        if len(tags) != 1 or not re.fullmatch(r"NM:i:[+]?[0-9]+", tags[0]):
            raise InvalidOutputError("duplicate or malformed NM tag")
        if has_m and int(tags[0][5:]) not in (low, high):
            raise InvalidOutputError(f"NM disagrees with CIGAR edit totals {low} and {high}")


def panel_metrics(path: Path, truth: Truth, tally: Tally) -> dict:
    """Report fixed-threshold placement recall within each panel stratum."""
    labels = ("genome", "interior", "boundary", "flank", "control")
    groups = np.zeros(len(truth.contig), dtype=np.uint8)
    with path.open() as stream:
        if stream.readline().split() != [
            "pair",
            "mate",
            "family",
            "stratum",
            "unique31",
        ]:
            raise ValueError(f"invalid panel audit header in {path}")
        for line in stream:
            pair, mate, _, label, _ = line.rstrip().split("\t")
            key = 2 * (int(pair) - 1) + int(mate) - 1
            if not 0 <= key < len(groups) or truth.contig[key] < 0 or groups[key]:
                raise ValueError(f"invalid or duplicate panel audit key {pair}/{mate}")
            groups[key] = 1 + labels.index(label)
    valid = truth.contig >= 0
    if not np.array_equal(groups > 0, valid):
        raise ValueError("panel audit does not cover the truth rows")
    confident = tally.is_mapped & (tally.mapq >= 20) & (tally.mapq != 255)
    correct = confident & tally.is_correct
    eligible = truth.is_eligible
    metrics = {"recall_q20": _ratio((correct & eligible).sum(), eligible.sum())}
    for code, label in enumerate(labels, 1):
        selected = groups == code
        if selected.any():
            subset = selected & eligible
            count = int(subset.sum())
            metrics[f"{label}_eligible"] = count
            metrics[f"{label}_recall_q20"] = (
                float((subset & correct).sum()) / count if count else None
            )
    if not (groups == 1).any():
        unresolved = valid & ~eligible
        count = int(unresolved.sum())
        metrics["unresolved_reported_q20"] = (
            float((unresolved & confident).sum()) / count if count else None
        )
    return metrics


def cigar_lengths(cigar: str) -> tuple[int, int]:
    """Return the reference and read base counts of a CIGAR other than ``*``.

    Raises:
        ValueError: The CIGAR is empty, has text that is not an operation,
            has an operation of length 0, or places H or S away from the ends.
    """
    if cigar.endswith("M") and cigar[:-1].isascii() and cigar[:-1].isdigit():
        operations = [(int(cigar[:-1]), "M")]
    elif _CIGAR.fullmatch(cigar):
        operations = [(int(n), op) for n, op in _CIGAR_OPERATION.findall(cigar)]
    else:
        raise ValueError(f"CIGAR {cigar[:40]!r} is not a list of operations")
    if any(length == 0 for length, _ in operations):
        raise ValueError(f"CIGAR {cigar[:40]!r} has an operation of length 0")
    if not _CLIPPING_ORDER.fullmatch("".join(op for _, op in operations)):
        raise ValueError(
            f"CIGAR {cigar[:40]!r} has clipping away from the ends: H may only be "
            "first or last, S only next to the ends or to an H at the end"
        )
    reference = sum(n for n, op in operations if op in _REFERENCE_OPERATIONS)
    query = sum(n for n, op in operations if op in _QUERY_OPERATIONS)
    return reference, query


def load_truth(path: Path) -> Truth:
    """Read ``truth.tsv`` into arrays indexed by read key.

    Raises:
        ValueError: The header is not ``TRUTH_COLUMNS``.
    """
    codes: dict[str, int] = {}
    pair, mate, contig, start, end = (array("q") for _ in range(5))
    is_reverse, is_eligible = array("b"), array("b")
    with path.open(encoding="utf-8") as handle:
        header = handle.readline().split()
        if tuple(header) != TRUTH_COLUMNS:
            raise ValueError(f"{path}: header is {header}, want {TRUTH_COLUMNS}")
        for line in handle:
            fields = line.split("\t")
            pair.append(int(fields[0]))
            mate.append(int(fields[1]))
            contig.append(codes.setdefault(fields[2], len(codes)))
            start.append(int(fields[3]))
            end.append(int(fields[4]))
            is_reverse.append(fields[5] == "-")
            is_eligible.append(int(fields[6]) == 1)
    keys = 2 * (np.frombuffer(pair, dtype=np.int64) - 1)
    keys += np.frombuffer(mate, dtype=np.int64) - 1
    n_reads = 2 * int(np.frombuffer(pair, dtype=np.int64).max())
    return Truth(
        contig_codes=codes,
        contig=_spread(keys, np.frombuffer(contig, np.int64), n_reads, np.int32, -1),
        start=_spread(keys, np.frombuffer(start, np.int64), n_reads, np.int64, 0),
        end=_spread(keys, np.frombuffer(end, np.int64), n_reads, np.int64, 0),
        is_reverse=_spread(keys, np.frombuffer(is_reverse, np.int8), n_reads, bool, 0),
        is_eligible=_spread(
            keys, np.frombuffer(is_eligible, np.int8), n_reads, bool, 0
        ),
        is_single_end=not (np.frombuffer(mate, dtype=np.int64) == 2).any(),
    )


def tally_records(sam_path: Path, truth: Truth, references, lengths) -> Tally:
    """Stream a SAM file and tally what it says about every read.

    Raises:
        OSError: The file cannot be opened.
        ValueError: A record line is malformed; the message names the line.
    """
    tally = Tally.empty(len(truth.contig))
    with sam_path.open(encoding="utf-8", errors="replace") as handle:
        for line_no, line in enumerate(handle, start=1):
            if line.startswith("@") or not line.strip():
                continue
            record = parse_record(line, line_no)
            if not record.flag & FLAG_UNMAPPED and (
                record.contig not in references
                or record.pos < 1
                or record.pos - 1 + max(1, record.ref_length or 0)
                > len(references[record.contig])
            ):
                raise InvalidOutputError(f"line {line_no}: placement outside reference")
            if record.ref_length is not None:
                key = read_key(
                    record, len(truth.contig), is_single_end=truth.is_single_end
                )
                if key is not None and record.query_length != lengths[key]:
                    raise InvalidOutputError(
                        f"line {line_no}: CIGAR length differs from input read"
                    )
            tally.add(record, truth)
    return tally


def parse_record(line: str, line_no: int) -> SamRecord:
    """Parse and validate the columns of one SAM line that scoring reads.

    Raises:
        ValueError: The line has too few fields, a non-integer FLAG, POS or
            MAPQ, a MAPQ outside 0-255, or is a mapped record that breaks the
            rules in the module docstring. The message names the line.
    """
    fields = line.split("\t", MIN_SAM_FIELDS)
    if len(fields) < MIN_SAM_FIELDS:
        raise ValueError(
            f"line {line_no}: expected {MIN_SAM_FIELDS} tab-separated SAM fields, "
            f"got {len(fields)}"
        )
    try:
        flag, pos, mapq = int(fields[1]), int(fields[3]), int(fields[4])
    except ValueError as error:
        raise ValueError(
            f"line {line_no}: FLAG, POS and MAPQ must be integers: {line[:80]!r}"
        ) from error
    if not 0 <= mapq < MAPQ_LEVELS:
        raise ValueError(f"line {line_no}: MAPQ {mapq} is outside 0-255")
    ref_length = None
    aligned = query_length = 0
    if not flag & FLAG_UNMAPPED:
        try:
            cigar = fields[5]
            if cigar == "*" and pos < 1:
                raise InvalidOutputError(f"line {line_no}: placement outside reference")
            ref_length = mapped_reference_length(pos, cigar=cigar, seq=fields[9])
            if cigar != "*":
                for size, op in _CIGAR_OPERATION.findall(cigar):
                    if op in "HMIS=X":
                        query_length += int(size)
                    if op in "M=X":
                        aligned += int(size)
        except InvalidOutputError:
            raise
        except ValueError as error:
            raise ValueError(f"line {line_no}: {error}") from error
    return SamRecord(
        fields[0], flag, fields[2], pos, mapq, ref_length, query_length, aligned
    )


def mapped_reference_length(pos: int, *, cigar: str, seq: str) -> int | None:
    """Check the placement columns of a mapped record; return its reference span.

    Returns:
        The reference bases of the alignment, None for CIGAR ``*``.

    Raises:
        ValueError: POS is below 1, the CIGAR is malformed, or SEQ is not ``*``
            and its length differs from the read bases of the CIGAR.
    """
    if pos < 1:
        raise ValueError(f"mapped record has POS {pos}; POS is 1-based, 0 is unmapped")
    if cigar == "*":
        return None
    reference, query = cigar_lengths(cigar)
    if seq != "*" and len(seq) != query:
        raise ValueError(f"SEQ has {len(seq)} bases but CIGAR {cigar!r} has {query}")
    return reference


def read_key(
    record: SamRecord, n_reads: int, *, is_single_end: bool = False
) -> int | None:
    """Return the truth index of the read a record names, None if unknown.

    The read is ``r<pair>``, with ``/1`` or ``/2`` optional. For pairs the mate
    comes from the flags 0x40 and 0x80, else from the name suffix. A single-end
    read is mate 1 whatever the flags say, and only ``/1`` is a valid suffix.
    """
    name = record.name
    suffix = name[-2:] if name[-2:] in MATE_SUFFIXES else ""
    stem = name[: len(name) - len(suffix)]
    if stem[:1] != "r" or not stem[1:].isdigit() or int(stem[1:]) < 1:
        return None
    if is_single_end:
        mate = 0 if suffix in ("", "/1") else None
    elif record.flag & FLAG_FIRST_IN_PAIR:
        mate = 0
    elif record.flag & FLAG_SECOND_IN_PAIR:
        mate = 1
    elif suffix:
        mate = int(suffix[1]) - 1
    else:
        mate = None
    if mate is None:
        return None
    key = 2 * (int(stem[1:]) - 1) + mate
    return key if key < n_reads else None


def matches_truth(record: SamRecord, truth: Truth, key: int) -> bool:
    """Say whether a mapped record sits on the origin of read ``key``."""
    code = truth.contig_codes.get(record.contig, -1)
    if code < 0 or code != truth.contig[key]:
        return False
    if bool(record.flag & FLAG_REVERSE) != truth.is_reverse[key]:
        return False
    length = record.ref_length
    if (
        length is None
        or record.aligned * 2 < record.query_length
        or (not truth.is_single_end and record.aligned < 25)
    ):
        return False
    start = record.pos - 1
    truth_start, truth_end = int(truth.start[key]), int(truth.end[key])
    overlap = min(start + length, truth_end) - max(start, truth_start)
    union = length + (truth_end - truth_start) - overlap
    return overlap > 0 and 2 * overlap >= union


def summarize(truth: Truth, tally: Tally) -> dict:
    """Compute the report metrics from a finished tally."""
    n_reads = int(truth.is_eligible.sum())
    n_excluded = int((truth.contig >= 0).sum()) - n_reads
    mapped = tally.is_mapped & truth.is_eligible
    correct = tally.is_correct & truth.is_eligible
    correct_by_mapq = np.bincount(tally.mapq[correct], minlength=MAPQ_LEVELS)
    wrong_by_mapq = np.bincount(tally.mapq[mapped & ~correct], minlength=MAPQ_LEVELS)
    # Counts of reads with MAPQ >= t, for every t.
    correct_from = np.cumsum(correct_by_mapq[::-1])[::-1]
    reported_from = np.cumsum((correct_by_mapq + wrong_by_mapq)[::-1])[::-1]
    f1_from = (
        2
        * (correct_from[:255] - correct_by_mapq[255])
        / np.maximum(1, reported_from[:255] - reported_from[255] + n_reads)
    )
    is_observed = (correct_by_mapq + wrong_by_mapq)[:255] > 0
    best = int(np.argmax(np.where(is_observed, f1_from, -1.0)))
    reported_30 = reported_from[HIGH_MAPQ] - reported_from[255]
    wrong_30 = wrong_by_mapq[HIGH_MAPQ:255].sum()
    available = np.arange(254, -1, -1)
    order = np.append(available, 255)
    counts = correct_by_mapq + wrong_by_mapq
    ranked = counts[order].cumsum()
    precision = correct_by_mapq[order].cumsum() / np.maximum(1, ranked)
    bins = {}
    for label, lo, hi in (
        ("0", 0, 0),
        ("1-9", 1, 9),
        ("10-19", 10, 19),
        ("20-39", 20, 39),
        ("40-59", 40, 59),
        ("60+", 60, 254),
        ("255", 255, 255),
    ):
        count = int(counts[lo : hi + 1].sum())
        errors = int(wrong_by_mapq[lo : hi + 1].sum())
        bins[label] = {
            "count": count,
            "errors": errors,
            "error_rate": errors / count if count else None,
        }
    return {
        "f1": _ratio(2 * correct_from[0], reported_from[0] + n_reads),
        "f1_mapq20": _ratio(
            2 * correct_by_mapq[20:255].sum(), n_reads + counts[20:255].sum()
        ),
        "ap_mapq": _ratio(np.dot(correct_by_mapq[order], precision), n_reads),
        "mapq255_fraction": _ratio(
            (tally.is_mapped & (tally.mapq == 255)).sum(), tally.is_mapped.sum()
        ),
        "mapq_bins": bins,
        "oracle_f1": float(f1_from[best]) if is_observed.any() else 0.0,
        "precision": _ratio(correct_from[0], reported_from[0]),
        "recall": _ratio(correct_from[0], n_reads),
        "wrong_q30": _ratio(wrong_30, reported_30),
        "frac_mapped": _ratio(mapped.sum(), n_reads),
        "frac_pair_ok": None
        if truth.is_single_end
        else _fraction_pairs_ok(truth, tally, correct),
        "mapq_threshold": best if is_observed.any() else 0,
        "n_reads": n_reads,
        "n_excluded": n_excluded,
        "n_dup_records": tally.n_duplicates,
        "n_unknown_records": tally.n_unknown,
    }


def failure(reason: str) -> dict:
    """Return the metrics of an output that cannot be scored."""
    return {
        **dict.fromkeys(METRIC_KEYS, 0.0),
        "wrong_q30": None,
        "recall_q20": None,
        "interior_recall_q20": None,
        "mapq255_fraction": None,
        "cigar_replay_n": 0,
        "failed": True,
        "reason": reason,
    }


def _fraction_pairs_ok(truth: Truth, tally: Tally, correct: np.ndarray) -> float:
    """Return the share of eligible pairs with both mates correct and proper."""
    eligible = truth.is_eligible
    is_eligible_pair = eligible[0::2] & eligible[1::2]
    is_ok = (
        correct[0::2] & correct[1::2] & tally.is_proper[0::2] & tally.is_proper[1::2]
    )
    return _ratio((is_ok & is_eligible_pair).sum(), is_eligible_pair.sum())


def _ratio(numerator: float, denominator: float) -> float:
    """Return numerator / denominator, or 0.0 when the denominator is 0."""
    return float(numerator) / float(denominator) if denominator else 0.0


def _spread(
    keys: np.ndarray, values: np.ndarray, n_reads: int, dtype: type, fill: int
) -> np.ndarray:
    """Return ``n_reads`` entries of ``fill`` with ``values`` placed at ``keys``."""
    spread = np.full(n_reads, fill, dtype=dtype)
    spread[keys] = values
    return spread
