"""Assembly quality from sparse primary minimap2 chains, scorer 5.0.0."""

import math
import os
import sqlite3
import subprocess
from collections.abc import Iterable, Iterator
from contextlib import closing
from dataclasses import dataclass
from itertools import groupby
from pathlib import Path
from tempfile import TemporaryDirectory

from benches.assembly import sparse_index
from benches.assembly.assessment import InvalidOutputError
from benches.assembly.exact_v2 import score as exact_control
from benches.assembly.sparse_index import EvaluatorError, json_sha, sha
from nbb.paths import ROOT

# Historical report replay and fungal sensitivity retain their published imports.
parse_report = exact_control.parse_report
accuracy = exact_control.accuracy
score_bacterial_sensitivity = exact_control.score_bacterial_sensitivity

SCORING_VERSION = "5.0.0"
SCORER_DEPENDENCIES = (
    "benches/assembly/exact_v2/score.py",
    "benches/assembly/sparse_index.py",
    "benches/assembly/assessment.py",
)

MIN_CONTIG_LEN = 500
MIN_CIRCULAR_TARGET_LEN = 2000
CIRCULAR_EDGE_TOL = 2000
DECOY_END_PAD_BP = 200
CONTIGUITY_EXPONENT = 1.5


@dataclass
class _QueryAccum:
    """Accumulators updated across ordered query chains."""

    placed: int = 0
    gross: int = 0
    blocks: int = 0
    errors: float = 0.0
    decoy_bp: int = 0
    query_excess: int = 0
    raw_log_t: float = 0.0


def is_decoy_target(target: str) -> bool:
    """Return True when target belongs to the fungal decoy namespace."""
    return target.startswith("d") and "." in target


def retained_chains(
    lines: Iterable[str],
) -> Iterator[tuple[str, int, int, int, str, str, int, int, float, int]]:
    """Validate mapper output before filtering primary and split primary chains."""
    for line in lines:
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 12:
            raise EvaluatorError("incomplete minimap2 PAF row")
        query, qlen, qa, qb, strand, target, tlen, ta, tb, matches, span, _ = fields[
            :12
        ]
        chain_type = next(
            (tag[5:] for tag in fields[12:] if tag.startswith("tp:A:")), None
        )
        if chain_type in ("S", "i"):
            continue
        if chain_type not in ("P", "I") or strand not in ("+", "-"):
            raise EvaluatorError("invalid minimap2 PAF type or strand")
        qlen_i, qa_i, qb_i, ta_i, tb_i, tlen_i = map(int, (qlen, qa, qb, ta, tb, tlen))
        matches_i, span_i = int(matches), int(span)
        if not (
            0 <= qa_i < qb_i <= qlen_i
            and 0 <= ta_i < tb_i <= tlen_i
            and 0 <= matches_i <= span_i
            and span_i > 0
        ):
            raise EvaluatorError("invalid minimap2 PAF coordinates or counts")
        dv = next(
            (float(tag[5:]) for tag in fields[12:] if tag.startswith("dv:f:")), None
        )
        if dv is None:
            dv = 1.0 - matches_i / span_i
        if not 0.0 <= dv <= 1.0:
            raise EvaluatorError("invalid minimap2 chain divergence")
        if qb_i - qa_i >= 200 and dv <= 0.1:
            yield query, qlen_i, qa_i, qb_i, target, strand, ta_i, tb_i, dv, tlen_i


def log_credit(length: int, target_length: int) -> float:
    """Return log-scaled contiguity credit per base in [0, 1] relative to target."""
    if length <= MIN_CONTIG_LEN:
        return 0.0
    if target_length <= MIN_CONTIG_LEN:
        return 1.0
    ratio = math.log(length / MIN_CONTIG_LEN) / math.log(target_length / MIN_CONTIG_LEN)
    return min(1.0, ratio)


def block_credit(length: int, target_length: int) -> float:
    """Credit each placed base in a consistent block by log-scaled target fraction."""
    if length <= MIN_CONTIG_LEN:
        return 0.0
    return length * log_credit(length, target_length)


def circular_gap(
    strand: str,
    last_ta: int,
    last_tb: int,
    ta: int,
    tb: int,
    tlen: int,
) -> int | None:
    """Return circular origin target gap when adjacent same-strand chains wrap 0."""
    if tlen < MIN_CIRCULAR_TARGET_LEN:
        return None
    if strand == "+":
        tail = tlen - last_tb
        if 0 <= tail <= CIRCULAR_EDGE_TOL and 0 <= ta <= CIRCULAR_EDGE_TOL:
            return tail + ta
        return None
    tail = tlen - tb
    if 0 <= last_ta <= CIRCULAR_EDGE_TOL and 0 <= tail <= CIRCULAR_EDGE_TOL:
        return last_ta + tail
    return None


def _transition(
    previous: tuple[int, str, str, int, int, bool],
    current: tuple[int, str, str, int, int, int, bool],
    wrapped_targets: set[str],
) -> tuple[bool, bool]:
    """Return (is_gross, split_block) between two adjacent clipped chains."""
    end, last_ref, last_strand, last_ta, last_tb, _ = previous
    qa, ref, strand, ta, tb, tlen, cur_decoy = current
    if (ref, strand) != (last_ref, last_strand):
        return True, True
    qgap = qa - end
    tgap = ta - last_tb if strand == "+" else last_ta - tb
    delta = abs(qgap - tgap)
    if not cur_decoy and ref not in wrapped_targets:
        circ_tgap = circular_gap(strand, last_ta, last_tb, ta, tb, tlen)
        if circ_tgap is not None and abs(qgap - circ_tgap) < delta:
            delta = abs(qgap - circ_tgap)
            if delta <= 1000:
                wrapped_targets.add(ref)
    return delta > 1000, delta > 200 or qgap > 1000


def _clip_overlap(
    prev_end: int, qa: int, qb: int, strand: str, ta: int, tb: int
) -> tuple[int, int, int] | None:
    """Trim overlapping prefix from a subsequent chain or return None if nested."""
    overlap = max(0, prev_end - qa)
    if overlap >= qb - qa:
        return None
    trim = round(overlap * (tb - ta) / (qb - qa))
    qa += overlap
    if strand == "+":
        return qa, ta + trim, tb
    return qa, ta, tb - trim


def _process_query_group(
    group: Iterable[tuple],
    db: sqlite3.Connection,
    state: _QueryAccum,
) -> None:
    """Clip per-query chains, handle circular wraps and decoys, and save intervals."""
    previous: tuple[int, str, str, int, int, bool] | None = None
    block = block_target_len = 0
    wrapped_targets: set[str] = set()
    qlen = q_ref_placed = q_decoy_placed = 0
    first_decoy_qa: int | None = None
    last_decoy_qb = 0

    for _, row_qlen, raw_qa, qb, ref, strand, raw_ta, raw_tb, dv, tlen in group:
        qlen = row_qlen
        cur_decoy = is_decoy_target(ref)
        qa, ta, tb = raw_qa, raw_ta, raw_tb
        if previous is not None:
            clipped = _clip_overlap(previous[0], qa, qb, strand, ta, tb)
            if clipped is None:
                continue
            qa, ta, tb = clipped
            is_gross, split_block = _transition(
                previous,
                (qa, ref, strand, ta, tb, tlen, cur_decoy),
                wrapped_targets,
            )
            if is_gross and (not cur_decoy or not previous[5]):
                state.gross += 1
            if split_block and not previous[5] and block > 0:
                state.raw_log_t += block_credit(block, block_target_len)
                state.blocks += 1
                block = 0

        size = qb - qa
        if cur_decoy:
            if first_decoy_qa is None:
                first_decoy_qa = qa
            last_decoy_qb = max(last_decoy_qb, qb)
            q_decoy_placed += size
        else:
            q_ref_placed += size
            block_target_len = tlen
            block += size
            state.placed += size
            state.errors += size * dv
            state.query_excess += max(0, size - (tb - ta))
            db.execute("INSERT INTO intervals VALUES (?,?,?)", (ref, ta, tb))
        previous = (qb, ref, strand, ta, tb, cur_decoy)

    if block > 0:
        state.raw_log_t += block_credit(block, block_target_len)
        state.blocks += 1

    if q_ref_placed == 0 and q_decoy_placed > 0:
        end_gap = (first_decoy_qa or 0) + max(0, qlen - last_decoy_qb)
        pad = min(DECOY_END_PAD_BP, end_gap)
        state.decoy_bp += (
            q_decoy_placed + pad if q_decoy_placed >= 0.8 * qlen else q_decoy_placed
        )


def chain_metrics(
    lines: Iterable[str], db: sqlite3.Connection, total: int, reference: int
) -> dict:
    """Clip in query order, then take interval coverage in target order on disk."""
    db.execute("CREATE TABLE hits (q, qlen, qa, qb, ref, strand, ta, tb, dv, tlen)")
    db.execute("CREATE TABLE intervals (ref, start, end)")
    db.executemany(
        "INSERT INTO hits VALUES (?,?,?,?,?,?,?,?,?,?)", retained_chains(lines)
    )
    hits = db.execute(
        "SELECT * FROM hits ORDER BY q, qa, qb DESC, ref, strand, ta, tb, dv"
    )
    state = _QueryAccum()
    for _, group in groupby(hits, key=lambda row: row[0]):
        _process_query_group(group, db, state)

    covered = target_span_sum = 0
    intervals = db.execute("SELECT * FROM intervals ORDER BY ref, start, end")
    for _, group in groupby(intervals, key=lambda row: row[0]):
        right = 0
        for _, start, end in group:
            target_span_sum += max(0, end - start)
            covered += max(0, end - max(start, right))
            right = max(right, end)

    if state.placed > total or covered > reference:
        raise EvaluatorError("minimap2 chains exceed the assembly or reference length")

    effective_total = max(0, total - state.decoy_bp)
    target_overlap = max(0, target_span_sum - covered)
    excess_bp = target_overlap + state.query_excess
    nonredundant = max(0, state.placed - excess_bp)

    fraction = covered / reference if reference else 0.0
    duplication = target_span_sum / covered if covered else 0.0
    divergence = state.errors / state.placed if state.placed else 0.0
    breaks_per_mb = state.gross * 1e6 / nonredundant if nonredundant else 0.0
    f_breaks = 1.0 / (1.0 + breaks_per_mb / 10.0)
    f_dup = max(0.0, 1.0 - max(0.0, duplication - 1.0)) if covered else 0.0
    accuracy = fraction * f_breaks * f_dup

    placement_eff = nonredundant / effective_total if effective_total else 0.0
    j_log_t = (
        min(1.0, max(0.0, state.raw_log_t - excess_bp) / nonredundant)
        if nonredundant > 0
        else 0.0
    )
    contiguity = placement_eff * (j_log_t**CONTIGUITY_EXPONENT)

    return {
        "asm_quality": accuracy * contiguity,
        "chain_accuracy": accuracy,
        "chain_contiguity": contiguity,
        "chain_reference_fraction": fraction,
        "chain_duplication_ratio": duplication,
        "chain_divergence": divergence,
        "chain_gross_breaks": state.gross,
        "chain_placed_bp": state.placed,
        "chain_covered_bp": covered,
        "chain_block_count": state.blocks,
    }


def score_run(
    dataset_dir: Path,  # noqa: ARG001  # Fixed nbb scorer signature.
    out_path: Path,
    private_dir: Path,
    wall_s: float | None,  # noqa: ARG001  # Original time stays in the run record.
) -> dict:
    """Return metrics and their receipt without altering assembler run time."""
    output = Path(out_path)
    if not output.is_file():
        raise InvalidOutputError("no contigs written")
    threads = min(16, len(os.sched_getaffinity(0)))
    with TemporaryDirectory(
        prefix="assembly-score-", dir=os.environ.get("SLURM_TMPDIR")
    ) as directory:
        scratch = Path(directory)
        query = scratch / "query.fa"
        with query.open("wb") as stream:
            try:
                digest, lengths = sparse_index.write_fasta(
                    output, stream, reference=False
                )
            except ValueError as exc:
                raise InvalidOutputError(str(exc)) from exc
        total = sum(length * count for length, count in lengths.items())
        n = sum(lengths.values())
        n50 = cumulative = 0
        for length in sorted(lengths, reverse=True):
            cumulative += length * lengths[length]
            if 2 * cumulative >= total:
                n50 = length
                break

        try:
            mapper = sparse_index.mapper_identity()
            index, truth = sparse_index.reference_index(
                Path(private_dir), mapper, threads, scratch
            )
            with closing(sqlite3.connect(scratch / "chains.sqlite")) as db:
                db.execute("PRAGMA temp_store=FILE")
                if n:
                    cmd = [
                        sparse_index.MAPPER,
                        *sparse_index.MAP_FLAGS,
                        "-t",
                        str(threads),
                        index,
                        query,
                    ]
                    with subprocess.Popen(
                        cmd, stdout=subprocess.PIPE, text=True
                    ) as proc:
                        metrics = chain_metrics(
                            proc.stdout, db, total, truth["reference_bp"]
                        )
                        if proc.wait() != 0:
                            raise EvaluatorError(
                                f"minimap2 mapping failed (rc={proc.returncode})"
                            )
                else:
                    metrics = chain_metrics((), db, total, truth["reference_bp"])
        except (OSError, subprocess.SubprocessError, ValueError, sqlite3.Error) as exc:
            raise EvaluatorError(str(exc)) from exc

    metrics.update(
        failed=False,
        reason=None,
        assembly_scoring_version=SCORING_VERSION,
        n_contigs=n,
        n50=n50,
        total_length=total,
        mean_contig_length=total / n if n else 0.0,
    )
    files = ("benches/assembly/score.py", *SCORER_DEPENDENCIES)
    source = json_sha({name: sha(ROOT / name) for name in files})
    receipt = {
        **mapper,
        **truth,
        "output_sha256": digest,
        "score_source_sha256": source,
        "recipe_sha256": json_sha([SCORING_VERSION, source, mapper]),
        "metrics_sha256": json_sha(metrics),
    }
    metrics["assembly_receipt"] = {**receipt, "receipt_sha256": json_sha(receipt)}
    return metrics
