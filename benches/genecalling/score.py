"""Gene-calling scorer for exact CDS coordinates and exact stop matches.

`out_path` is the run directory that holds one `<item>/out.gff3` per item;
`dataset_dir` holds `<item>/genome.fna` and `private_dir` holds
`<item>/truth.tsv` (and `starts.tsv` for items with experimentally verified
starts). The module reads the standard library only, because the harness
runs it in a capped worker inside category environments.

Truth rows are `contig left right strand kind`, 1-based and inclusive, with
the stop codon inside the interval. `kind` is `cds` (a complete gene),
`cds5p` (its stop is on the contig but its start was cut off) or `ignore`
(pseudogene, programmed frameshift, annotation exception, multi-segment CDS,
or a gene whose stop lies beyond a contig end). The 3' end (stop) of a gene
is `right` on the plus strand and `left` on the minus strand.

A predicted CDS row is valid when its contig exists, 1 <= left <= right <=
contig length, the strand is + or -, and its length is a multiple of 3.
Per item:

* A valid row whose 3' end lies within two bases of a contig end without a
  stop codon is open and leaves every count. The extra rows of a repeated
  (contig, strand, stop) are false positives, also inside an ignore region.
* A row is a true positive when its (contig, strand, stop) equals that of a
  `cds` or `cds5p` truth gene, covers at least half its evaluable span, and
  meets the upstream ORF and length limits. An unmatched row with at least half
  its length inside `ignore` intervals of the same strand leaves every count.
* precision = TP / (TP + other valid rows + invalid rows);
  recall = TP / truth genes of kind cds or cds5p; f1 is their harmonic mean.
* exact_precision, exact_recall and exact_f1 use the same denominators. A
  stop counts once when any eligible call matches the annotated 5' coordinate
  or reaches a truncated 5' contig edge in frame.
* start_acc = share of true positives on `cds` genes with the truth start.
* start_acc_exp = the same over the genes of `starts.tsv` (verified starts)
  whose stop was matched; None for an item without that file.
* Every false positive falls in one class by its overlap (MIN_OVERLAP_NT or
  more bases) with truth genes of any kind: wrong_end when it overlaps a gene
  on the same strand in the same reading frame but ends at another stop (a
  stop read through, or a premature stop such as a wrong genetic code),
  shadow when it overlaps a gene in another frame or on the other strand (or
  repeats a stop that already matched), orphan when it overlaps no gene. The
  three rates divide by the precision denominator, so precision plus the
  three rates is one minus the share of invalid rows.

Dataset metrics are the mean over items. An item with no output, no CDS
row, or more than 20 percent invalid rows contributes zero to the item mean.
"""

import bisect
from collections import Counter, defaultdict
from collections.abc import Collection, Iterable
from dataclasses import asdict, dataclass
from pathlib import Path

SCORING_VERSION = "3.0.0"
OUT_NAME = "out.gff3"
STOP_CODONS = frozenset({"TAA", "TAG", "TGA"})
STOPS_BY_TABLE = {
    1: STOP_CODONS,
    11: STOP_CODONS,
    4: {"TAA", "TAG"},
    25: {"TAA", "TAG"},
    15: {"TAA", "TGA"},
    16: {"TAA", "TGA"},
}
COUNTED_KINDS = frozenset({"cds", "cds5p"})
OPEN_END_SLACK = 2
IGNORE_FRACTION = 0.5
MIN_OVERLAP_NT = 30
MAX_INVALID_FRACTION = 0.2
GFF_COLUMNS = 8
MAX_EXAMPLES = 3
COMPLEMENT = str.maketrans("ACGT", "TGCA")


class ScoreError(ValueError):
    """The tool output of one item cannot be scored."""


@dataclass(frozen=True, slots=True)
class Gene:
    """One CDS interval, 1-based and inclusive, with the stop codon inside."""

    contig: str
    left: int
    right: int
    strand: str
    kind: str = "cds"
    transl_table: int = 11

    @property
    def stop(self) -> int:
        """Coordinate of the 3' end."""
        return self.right if self.strand == "+" else self.left

    @property
    def start(self) -> int:
        """Coordinate of the 5' end."""
        return self.left if self.strand == "+" else self.right

    @property
    def key(self) -> tuple[str, str, int]:
        """What a prediction must share with a truth gene to match it."""
        return (self.contig, self.strand, self.stop)


@dataclass(frozen=True, slots=True)
class Predictions:
    """The CDS rows of one output file."""

    valid: list[Gene]
    n_invalid: int
    invalid_examples: list[str]


@dataclass(frozen=True, slots=True)
class ItemScore:
    """Metrics of one item."""

    exact_precision: float
    exact_recall: float
    exact_f1: float
    n_exact: int
    precision: float
    recall: float
    f1: float
    start_acc: float
    start_acc_exp: float | None
    verified_start_recovery: float | None
    wrong_end_rate: float
    shadow_rate: float
    orphan_rate: float
    n_truth: int
    n_predicted: int
    n_matched: int
    n_verified: int
    n_overextended: int
    n_rejected_upstream_length: int
    n_rejected_upstream_stop: int
    f1_cap_150: float
    f1_cap_125: float


@dataclass(slots=True)
class ExtensionCounts:
    """Closed upstream calls and matches at the two report-only caps."""

    overextended: int = 0
    rejected_length: int = 0
    rejected_stop: int = 0
    matched_cap_150: int = 0
    matched_cap_125: int = 0
    n_exact: int = 0


class IntervalIndex:
    """Genes grouped by contig (and strand), with overlap queries."""

    def __init__(self, genes: Iterable[Gene], *, by_strand: bool) -> None:
        """Index the genes; `by_strand` keeps the two strands apart."""
        self._by_strand = by_strand
        groups: dict[tuple[str, ...], list[Gene]] = {}
        for gene in genes:
            groups.setdefault(self._group(gene), []).append(gene)
        self._genes = {k: sorted(v, key=_left) for k, v in groups.items()}
        self._lefts = {k: [g.left for g in v] for k, v in self._genes.items()}
        self._reach = {k: _running_max(v) for k, v in self._genes.items()}

    def _group(self, gene: Gene) -> tuple[str, ...]:
        return (gene.contig, gene.strand) if self._by_strand else (gene.contig,)

    def overlapping(self, gene: Gene) -> list[tuple[Gene, int, int]]:
        """Return (indexed gene, left, right) of each overlap, clipped to `gene`."""
        key = self._group(gene)
        genes = self._genes.get(key, [])
        found = []
        i = bisect.bisect_right(self._lefts.get(key, []), gene.right) - 1
        while i >= 0 and self._reach[key][i] >= gene.left:
            other = genes[i]
            if other.right >= gene.left:
                left, right = max(other.left, gene.left), min(other.right, gene.right)
                found.append((other, left, right))
            i -= 1
        return found

    def covered_fraction(self, gene: Gene) -> float:
        """Return the share of `gene` that the indexed genes cover."""
        covered, edge = 0, 0
        for left, right in sorted((lo, hi) for _, lo, hi in self.overlapping(gene)):
            first_new = max(left, edge + 1)
            if right >= first_new:
                covered += right - first_new + 1
                edge = right
        return covered / (gene.right - gene.left + 1)


def _left(gene: Gene) -> int:
    return gene.left


def _running_max(genes: list[Gene]) -> list[int]:
    reach, best = [], 0
    for gene in genes:
        best = max(best, gene.right)
        reach.append(best)
    return reach


def read_genome(path: Path) -> dict[str, str]:
    """Return contig name -> upper-case sequence of a FASTA file."""
    contigs: dict[str, list[str]] = {}
    name = None
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                contigs[name] = []
            elif name is not None:
                contigs[name].append(line.strip().upper())
    return {name: "".join(parts) for name, parts in contigs.items()}


class EvaluatorError(ValueError):
    """The evaluator lacks the annotations required to score this panel."""


def read_genes(path: Path) -> list[Gene]:
    """Read a truth.tsv or starts.tsv file; `kind` defaults to cds."""
    lines = path.read_text(encoding="utf-8").splitlines()
    header = lines[0].split("\t")
    genes = []
    for line in lines[1:]:
        row = dict(zip(header, line.split("\t"), strict=True))
        raw_table = row.get("transl_table", "11")
        try:
            table = int(raw_table)
        except ValueError as error:
            raise EvaluatorError(
                f"{path}: invalid transl_table {raw_table!r}"
            ) from error
        if table not in STOPS_BY_TABLE:
            raise EvaluatorError(f"{path}: unsupported transl_table {table}")
        genes.append(
            Gene(
                row["contig"],
                int(row["left"]),
                int(row["right"]),
                row["strand"],
                row.get("kind", "cds"),
                table,
            )
        )
    return genes


def parse_cds(fields: list[str], lengths: dict[str, int]) -> Gene | None:
    """Return the gene of a GFF3 CDS row, or None when the row is invalid."""
    contig, strand = fields[0], fields[6]
    try:
        left, right = int(fields[3]), int(fields[4])
    except ValueError:
        return None
    length = lengths.get(contig)
    if length is None or strand not in ("+", "-"):
        return None
    if not 1 <= left <= right <= length or (right - left + 1) % 3:
        return None
    return Gene(contig, left, right, strand, "pred")


def read_predictions(path: Path, lengths: dict[str, int]) -> Predictions:
    """Read the CDS rows of a GFF3 file; other features and comments are skipped."""
    valid, examples, n_invalid = [], [], 0
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) >= GFF_COLUMNS and fields[2] != "CDS":
                continue
            gene = parse_cds(fields, lengths) if len(fields) >= GFF_COLUMNS else None
            if gene is not None:
                valid.append(gene)
                continue
            n_invalid += 1
            if len(examples) < MAX_EXAMPLES:
                examples.append(line.strip()[:80])
    return Predictions(valid, n_invalid, examples)


def infer_stop_codons(truth: list[Gene], genome: dict[str, str]) -> frozenset[str]:
    """Remove internal-only stops observed in complete, whole-codon truth CDSs."""
    terminal, internal = Counter(), Counter()
    for gene in truth:
        length = gene.right - gene.left + 1
        if gene.kind != "cds" or length < 6 or length % 3:
            continue
        seq = genome[gene.contig][gene.left - 1 : gene.right]
        if gene.strand == "-":
            seq = seq[::-1].translate(COMPLEMENT)
        terminal[seq[-3:]] += 1
        for offset in range(3, len(seq) - 3, 3):
            codon = seq[offset : offset + 3]
            if codon in STOP_CODONS:
                internal[codon] += 1
    return frozenset(c for c in STOP_CODONS if terminal[c] or not internal[c])


def is_open_three_prime(
    gene: Gene, sequence: str, stops: Collection[str] = STOP_CODONS
) -> bool:
    """Say whether a prediction runs off a contig end before a stop codon."""
    if gene.strand == "+":
        if len(sequence) - gene.right > OPEN_END_SLACK:
            return False
        codon = sequence[gene.right - 3 : gene.right]
    else:
        if gene.left - 1 > OPEN_END_SLACK:
            return False
        codon = sequence[gene.left - 1 : gene.left + 2][::-1].translate(COMPLEMENT)
    return codon not in stops


def _is_exact_match(call: Gene, target: Gene, sequence: str) -> bool:
    """Check the evaluable 5' coordinate of an eligible same-stop prediction."""
    if target.kind == "cds5p":
        if target.strand == "+" and target.left <= 3:
            return call.left <= 3
        if target.strand == "-" and len(sequence) - target.right <= 2:
            return len(sequence) - call.right <= 2
    return call.start == target.start


def _select_stop_match(
    calls: list[Gene],
    target: Gene,
    verified_starts: list[int],
    sequence: str,
    stops: Collection[str],
    counts: ExtensionCounts,
) -> int | None:
    """Return the winning ordinal, counting each closed extension once."""
    bounds = [target.start, *verified_starts]
    ref_start = min(bounds) if target.strand == "+" else max(bounds)
    ref_len = abs(target.stop - ref_start) + 1
    open_start = target.kind == "cds5p" and (
        target.left <= 3 if target.strand == "+" else len(sequence) - target.right <= 2
    )
    candidates = []
    for ordinal, call in enumerate(calls):
        span = call.right - call.left + 1
        ext = span - ref_len
        if ext > 0 and not open_start:
            counts.overextended += 1
            if ext % 3:
                raise EvaluatorError(
                    f"{target.key}: closed reference start is out of frame"
                )
            if ext > ref_len:
                counts.rejected_length += 1
                continue
            upstream = (
                sequence[call.left - 1 : ref_start - 1]
                if target.strand == "+"
                else sequence[ref_start : call.right][::-1].translate(COMPLEMENT)
            )
            if any(upstream[i : i + 3] in stops for i in range(0, ext, 3)):
                counts.rejected_stop += 1
                continue
        overlap = min(target.right, call.right) - max(target.left, call.left) + 1
        if 2 * overlap >= target.right - target.left + 1:
            candidates.append(
                (max(ext, 0), -overlap, -span, call.left, call.right, ordinal)
            )
    if not candidates:
        return None
    counts.n_exact += any(
        _is_exact_match(calls[ordinal], target, sequence) for *_, ordinal in candidates
    )
    extension, *_, winner = min(candidates)
    # The winner has the smallest extension. If it exceeds a tighter cap, so
    # does every candidate for this stop. The prediction denominator is fixed.
    counts.matched_cap_150 += open_start or 2 * extension <= ref_len
    counts.matched_cap_125 += open_start or 4 * extension <= ref_len
    return winner


def sort_predictions(
    predictions: list[Gene],
    genome: dict[str, str],
    counted: dict[tuple[str, str, int], Gene],
    ignore: IntervalIndex,
    starts: list[Gene] | None,
    inferred_stops: frozenset[str] | None,
) -> tuple[dict[tuple[str, str, int], Gene], list[Gene], ExtensionCounts]:
    """Select one eligible call per stop, using stable coordinate and input order."""
    groups = defaultdict(list)
    for call in predictions:
        target = counted.get(call.key)
        table = target.transl_table if target else 11
        stops = STOPS_BY_TABLE[table] if inferred_stops is None else inferred_stops
        if not is_open_three_prime(call, genome[call.contig], stops):
            groups[call.key].append(call)
    verified = defaultdict(list)
    for gene in starts or ():
        verified[gene.key].append(gene.start)
    counts = ExtensionCounts()
    matched, false_positives = {}, []
    for key, calls in groups.items():
        target = counted.get(key)
        if target is None:
            winner = next(
                (
                    i
                    for i, c in enumerate(calls)
                    if ignore.covered_fraction(c) >= IGNORE_FRACTION
                ),
                None,
            )
        else:
            stops = (
                STOPS_BY_TABLE[target.transl_table]
                if inferred_stops is None
                else inferred_stops
            )
            winner = _select_stop_match(
                calls, target, verified[key], genome[target.contig], stops, counts
            )
            if winner is not None:
                matched[key] = calls[winner]
        false_positives.extend(c for i, c in enumerate(calls) if i != winner)
    return matched, false_positives, counts


def share(hits: float, total: float) -> float:
    """Return hits / total, or 0.0 for an empty total."""
    return hits / total if total else 0.0


def score_item(
    genome: dict[str, str],
    truth: list[Gene],
    starts: list[Gene] | None,
    predictions: Predictions,
    inferred_stops: frozenset[str] | None = None,
) -> ItemScore:
    """Score the predictions of one item against its truth."""
    counted = {g.key: g for g in truth if g.kind in COUNTED_KINDS}
    ignore = IntervalIndex((g for g in truth if g.kind == "ignore"), by_strand=True)
    truth_index = IntervalIndex(truth, by_strand=False)
    matched, false_positives, counts = sort_predictions(
        predictions.valid, genome, counted, ignore, starts, inferred_stops
    )
    n_predicted = len(matched) + len(false_positives) + predictions.n_invalid
    precision = share(len(matched), n_predicted)
    recall = share(len(matched), len(counted))
    f1 = share(2 * precision * recall, precision + recall)
    complete = [key for key in matched if counted[key].kind == "cds"]
    start_hits = sum(matched[k].start == counted[k].start for k in complete)
    n_exact = counts.n_exact
    exact_precision = share(n_exact, n_predicted)
    exact_recall = share(n_exact, len(counted))
    classes = Counter(
        classify_false_positive(row, truth_index) for row in false_positives
    )
    return ItemScore(
        exact_precision,
        exact_recall,
        share(2 * exact_precision * exact_recall, exact_precision + exact_recall),
        n_exact,
        precision,
        recall,
        f1,
        share(start_hits, len(complete)),
        verified_start_accuracy(starts, matched),
        verified_start_recovery(starts, matched),
        share(classes["wrong_end"], n_predicted),
        share(classes["shadow"], n_predicted),
        share(classes["orphan"], n_predicted),
        len(counted),
        n_predicted,
        len(matched),
        len(starts or []),
        counts.overextended,
        counts.rejected_length,
        counts.rejected_stop,
        share(2 * counts.matched_cap_150, n_predicted + len(counted)),
        share(2 * counts.matched_cap_125, n_predicted + len(counted)),
    )


def classify_false_positive(row: Gene, index: IntervalIndex) -> str:
    """Return wrong_end, shadow or orphan for a false positive."""
    hits = [
        other
        for other, left, right in index.overlapping(row)
        if right - left + 1 >= MIN_OVERLAP_NT
    ]
    if not hits:
        return "orphan"
    if any(
        other.strand == row.strand
        and other.stop % 3 == row.stop % 3
        and other.stop != row.stop
        for other in hits
    ):
        return "wrong_end"
    return "shadow"


def verified_start_accuracy(
    starts: list[Gene] | None, matched: dict[tuple[str, str, int], Gene]
) -> float | None:
    """Return the share of verified genes with a matched stop and the right start."""
    if starts is None:
        return None
    found = [gene for gene in starts if gene.key in matched]
    return share(sum(matched[g.key].start == g.start for g in found), len(found))


def verified_start_recovery(
    starts: list[Gene] | None, matched: dict[tuple[str, str, int], Gene]
) -> float | None:
    """Fraction of distinct verified intervals recovered by selected stop matches."""
    if not starts:
        return None
    verified = {(g.key, g.start) for g in starts}
    recovered = {(key, call.start) for key, call in matched.items()}
    return len(verified & recovered) / len(verified)


def checked_predictions(output, lengths, item):
    if not output.is_file() or output.stat().st_size == 0:
        raise ScoreError(f"item {item}: no {OUT_NAME} written")
    predictions = read_predictions(output, lengths)
    total = len(predictions.valid) + predictions.n_invalid
    if total == 0:
        raise ScoreError(f"item {item}: {OUT_NAME} holds no CDS rows")
    if predictions.n_invalid / total > MAX_INVALID_FRACTION:
        raise ScoreError(
            f"item {item}: {predictions.n_invalid} of {total} CDS rows are invalid, "
            f"for example {predictions.invalid_examples}"
        )
    return predictions


def score_one(dataset_dir: Path, out_path: Path, private_dir: Path, item: str) -> dict:
    """Read one item and preserve its truth denominators on a prediction failure."""
    genome = read_genome(dataset_dir / item / "genome.fna")
    truth_path = private_dir / item / "truth.tsv"
    truth = read_genes(truth_path)
    with truth_path.open(encoding="utf-8") as handle:
        has_table = "transl_table" in handle.readline().rstrip("\r\n").split("\t")
    inferred = None if has_table else infer_stop_codons(truth, genome)
    starts_path = private_dir / item / "starts.tsv"
    starts = read_genes(starts_path) if starts_path.is_file() else None
    lengths = {name: len(seq) for name, seq in genome.items()}
    reason = None
    try:
        predictions = checked_predictions(out_path / item / OUT_NAME, lengths, item)
    except ScoreError as error:
        reason = str(error)
        predictions = Predictions([], 0, [])
    metrics = score_item(genome, truth, starts, predictions, inferred)
    report = asdict(metrics)
    if reason is not None:
        for key in ("wrong_end_rate", "shadow_rate", "orphan_rate"):
            report[key] = None
    return {
        **report,
        "truth_has_transl_table": has_table,
        "inferred_stop_codons": sorted(inferred) if inferred is not None else [],
        "failed": reason is not None,
        "reason": reason,
    }


def mean(values: list[float]) -> float | None:
    """Return the arithmetic mean, or None for an empty list."""
    return sum(values) / len(values) if values else None


def score_run(
    dataset_dir: Path,
    out_path: Path,
    private_dir: Path,
    wall_s: float | None,  # noqa: ARG001  # fixed harness signature; speed is not scored
) -> dict:
    """Return per-item evidence and fixed-denominator means over the collection."""
    dataset_dir, out_path, private_dir = map(Path, (dataset_dir, out_path, private_dir))
    items = sorted(d.name for d in dataset_dir.iterdir() if d.is_dir())
    if not items:
        raise ValueError(f"{dataset_dir}: no item subdirectories")
    per_item = {
        item: score_one(dataset_dir, out_path, private_dir, item) for item in items
    }
    failed = all(row["failed"] for row in per_item.values())
    reasons = [row["reason"] for row in per_item.values() if row["failed"]]
    averages = {}
    for key in ItemScore.__dataclass_fields__:
        if key.startswith("n_"):
            continue
        values = [row[key] for row in per_item.values() if row[key] is not None]
        averages[key] = mean(values)
    return {
        "failed": failed,
        "reason": "; ".join(reasons) or None,
        "expected": len(items),
        "evaluated": len(items),
        "quality_fixed_denominator": 1,
        "failed_cases": len(reasons),
        "n_overextended": sum(r["n_overextended"] for r in per_item.values()),
        "n_rejected_upstream_length": sum(
            r["n_rejected_upstream_length"] for r in per_item.values()
        ),
        "n_rejected_upstream_stop": sum(
            r["n_rejected_upstream_stop"] for r in per_item.values()
        ),
        "per_item": per_item,
        **averages,
    }
