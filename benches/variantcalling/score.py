"""Germline variant-calling scorer: hap.py 0.3.15 with the vcfeval engine.

Inputs
  dataset_dir/ref.fa, ref.fa.fai   the chr20 reference the tool received
  out_path                         the tool's VCF (see validate_vcf)
  private_dir/truth.vcf.gz (+ .tbi)  GIAB truth records on chr20
  private_dir/confident.bed        scoring regions; calls outside them are
                                   unknown (hap.py QUERY.UNK), not false

Invalid predictions raise InvalidOutputError. Corrupt evaluator inputs leave scoring
pending. The prediction VCF requires at least one record, one sample, chr20 only, sorted, GT present, no symbolic ALT, and REF
bases equal to the FASTA. A valid output goes through hap.py in its own pixi
environment (Python 2.7 does not share the harness environment). The metrics
come from the PASS rows of hap.py's summary: a record with FILTER "PASS" or "."
counts, any other FILTER stays out of the score.

Metrics
  snp_f1, indel_f1   F1 of the SNP and INDEL rows; 0 when a type has no TP
  f1                 their mean, the primary metric: the roughly 15 percent of
                     truth records that are indels carry half the weight
  snp_precision, snp_recall, indel_precision, indel_recall
                     per-class precision and recall from the PASS rows
  precision, recall  SNP and INDEL counts pooled
  gt_err_rate        sites called with the wrong genotype (hap.py FP.gt) per
                     truth TP
  n_truth, snp_n_truth, indel_n_truth
                     pooled and per-class truth records inside scoring regions
  snp_truth_tp, snp_query_tp, snp_query_fp, snp_fp_gt,
  indel_truth_tp, indel_query_tp, indel_query_fp, indel_fp_gt
                     raw per-class PASS counts from hap.py for class pooling
"""

import csv
import os
import re
import gzip
import zlib
import subprocess
import tempfile
import tomllib
from collections.abc import Iterable, Iterator, Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import IO

ROOT = Path(__file__).resolve().parents[2]
HAPPY_ENV = ROOT / ".pixi" / "envs" / "variantcalling-happy"
CONTIG = "chr20"
REF_ALLELE = re.compile(r"[ACGTNacgtn]+")
MAX_HAPPY_THREADS = 8
RTG_MEM = "8g"  # rtg sizes its heap from host RAM, not from the cgroup cap
VARIANT_TYPES = ("SNP", "INDEL")

ALT_ALLELE = re.compile(r"[ACGTNacgtn]+|\*")
GENOTYPE = re.compile(r"(\.|[0-9]+)([/|](\.|[0-9]+))*")


class EvaluatorError(ValueError):
    """Invalid host input prevents evaluation."""


class InvalidOutputError(ValueError):
    """The tool's output breaks the VCF contract and cannot be scored."""


@dataclass(frozen=True, slots=True)
class Record:
    """The fields of one VCF data line that the contract checks."""

    position: int
    ref: str
    alts: tuple[str, ...]
    genotype: str


@dataclass(frozen=True, slots=True)
class Counts:
    """Truth and query counts of one variant type, read from a hap.py row."""

    truth_total: int
    truth_tp: int
    query_tp: int
    query_fp: int
    fp_gt: int

    @classmethod
    def from_row(cls, row: Mapping[str, str]) -> "Counts":
        """Build the counts of a PASS summary row.

        hap.py reports no query TP column: it is the query total minus the
        false and unknown records.
        """
        query_tp = (
            int(row["QUERY.TOTAL"]) - int(row["QUERY.FP"]) - int(row["QUERY.UNK"])
        )
        return cls(
            truth_total=int(row["TRUTH.TOTAL"]),
            truth_tp=int(row["TRUTH.TP"]),
            query_tp=query_tp,
            query_fp=int(row["QUERY.FP"]),
            fp_gt=int(row["FP.gt"]),
        )

    def __add__(self, other: "Counts") -> "Counts":
        return Counts(
            self.truth_total + other.truth_total,
            self.truth_tp + other.truth_tp,
            self.query_tp + other.query_tp,
            self.query_fp + other.query_fp,
            self.fp_gt + other.fp_gt,
        )

    @property
    def precision(self) -> float:
        """Query TP over called records; 0 when the query has no records."""
        return _ratio(self.query_tp, self.query_tp + self.query_fp)

    @property
    def recall(self) -> float:
        """Truth TP over truth records."""
        return _ratio(self.truth_tp, self.truth_total)

    @property
    def f1(self) -> float:
        """Harmonic mean of precision and recall; 0 when both are 0."""
        return _ratio(2 * self.precision * self.recall, self.precision + self.recall)


def score_run(
    dataset_dir: Path | str,
    out_path: Path | str,
    private_dir: Path | str,
    wall_s: float,  # noqa: ARG001  # part of the harness scorer interface
) -> dict:
    """Score one VCF against the GIAB truth; see the module docstring."""
    dataset_dir, out_path, private_dir = map(Path, (dataset_dir, out_path, private_dir))
    try:
        reference = read_contig(dataset_dir / "ref.fa", CONTIG)
    except UnicodeError as error:
        raise EvaluatorError("invalid reference FASTA encoding") from error
    truth = private_dir / "truth.vcf.gz"
    if not truth.is_file():
        raise FileNotFoundError(2, "missing truth VCF", str(truth))
    try:
        validate_vcf(truth, reference)
    except (InvalidOutputError, OSError, EOFError, zlib.error, UnicodeError) as error:
        raise EvaluatorError(f"corrupt truth VCF: {error}") from error
    validate_vcf(out_path, reference)
    with tempfile.TemporaryDirectory(dir=out_path.parent, prefix="score-") as scratch:
        rows = run_happy(dataset_dir, out_path, private_dir, Path(scratch))
    catalog = Path(__file__).with_name("bench.toml")
    datasets = (
        tomllib.loads(catalog.read_text())["datasets"] if catalog.is_file() else {}
    )
    release = datasets.get(dataset_dir.name, {}).get("truth_release")
    return {**summarize(rows), "failed": False, "truth_release": release}


def read_contig(fasta: Path, name: str) -> str:
    """Return the sequence of one FASTA record as a single string."""
    records = set()
    lines = []
    current = None
    has_bases = False
    with fasta.open(encoding="ascii") as handle:
        for raw in handle:
            line = raw.strip()
            if line.startswith(">"):
                if current is not None and not has_bases:
                    raise EvaluatorError(f"empty reference contig {current}")
                has_bases = False
                names = line[1:].split()
                if not names or names[0] in records:
                    raise EvaluatorError("empty or duplicate reference identifier")
                current = names[0]
                records.add(current)
            elif line:
                if current is None or not REF_ALLELE.fullmatch(line):
                    raise EvaluatorError("invalid reference FASTA sequence")
                has_bases = True
                if current == name:
                    lines.append(line.upper())
    if current is not None and not has_bases:
        raise EvaluatorError(f"empty reference contig {current}")
    if not lines:
        raise EvaluatorError(f"missing or empty reference contig {name}")
    return "".join(lines)


def validate_vcf(vcf: Path, reference: str) -> None:
    """Check every REF against its complete in-bounds reference span."""
    if not vcf.is_file() or vcf.stat().st_size == 0:
        raise InvalidOutputError(f"{vcf.name} is missing or empty")
    n_records = 0
    for record in _read_records(vcf):
        n_records += 1
        start = record.position - 1
        end = start + len(record.ref)
        if not REF_ALLELE.fullmatch(record.ref) or not 0 <= start < end <= len(
            reference
        ):
            raise InvalidOutputError(
                f"invalid REF or out-of-bounds REF span at {record.position}"
            )
        if reference[start:end].upper() != record.ref.upper():
            raise InvalidOutputError(f"REF differs from the FASTA at {record.position}")
    if n_records == 0:
        raise InvalidOutputError("no variant records")


def summarize(rows: Iterable[Mapping[str, str]]) -> dict[str, float]:
    """Turn the rows of hap.py's summary.csv into the report metrics."""
    counts = {
        row["Type"]: Counts.from_row(row) for row in rows if row["Filter"] == "PASS"
    }
    snp, indel = (counts[name] for name in VARIANT_TYPES)
    pooled = snp + indel
    return {
        "f1": (snp.f1 + indel.f1) / 2,
        "snp_f1": snp.f1,
        "indel_f1": indel.f1,
        "snp_precision": snp.precision,
        "snp_recall": snp.recall,
        "indel_precision": indel.precision,
        "indel_recall": indel.recall,
        "precision": pooled.precision,
        "recall": pooled.recall,
        "gt_err_rate": _ratio(pooled.fp_gt, pooled.truth_tp),
        "n_truth": pooled.truth_total,
        "snp_n_truth": snp.truth_total,
        "indel_n_truth": indel.truth_total,
        "snp_truth_tp": snp.truth_tp,
        "snp_query_tp": snp.query_tp,
        "snp_query_fp": snp.query_fp,
        "snp_fp_gt": snp.fp_gt,
        "indel_truth_tp": indel.truth_tp,
        "indel_query_tp": indel.query_tp,
        "indel_query_fp": indel.query_fp,
        "indel_fp_gt": indel.fp_gt,
    }


def run_happy(
    dataset_dir: Path, vcf: Path, private_dir: Path, scratch: Path
) -> list[dict[str, str]]:
    """Compress and index the VCF, run hap.py, and return its summary rows.

    Raises:
        RuntimeError: A tool step failed; the message ends with its output.
    """
    bin_dir = HAPPY_ENV / "bin"
    env = {
        **os.environ,
        "PATH": f"{bin_dir}{os.pathsep}{os.environ['PATH']}",
        "RTG_MEM": RTG_MEM,
        "TMPDIR": str(scratch),
    }
    query = scratch / "query.vcf.gz"
    with query.open("wb") as handle:
        _run([bin_dir / "bgzip", "-c", vcf], env, stdout=handle)
    _run([bin_dir / "tabix", "-p", "vcf", query], env)
    prefix = scratch / "happy"
    threads = min(MAX_HAPPY_THREADS, len(os.sched_getaffinity(0)))
    _run(
        [
            bin_dir / "hap.py",
            private_dir / "truth.vcf.gz",
            query,
            "-f", private_dir / "confident.bed",
            "-r", dataset_dir / "ref.fa",
            "-o", prefix,
            "--engine=vcfeval",
            "--threads", threads,
            "--no-roc",
        ],
        env,
    )  # fmt: skip
    with prefix.with_name("happy.summary.csv").open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def _run(
    command: list, env: Mapping[str, str], *, stdout: int | IO[bytes] = subprocess.PIPE
) -> None:
    """Run one scorer step, raising RuntimeError with its stderr on failure."""
    done = subprocess.run(
        [str(part) for part in command],
        env=env,
        stdout=stdout,
        stderr=subprocess.PIPE,
        text=True,
        check=False,
    )
    if done.returncode != 0:
        raise RuntimeError(
            f"{Path(str(command[0])).name} exited {done.returncode}: "
            f"{done.stderr[-1500:]}"
        )


def _read_records(vcf: Path) -> Iterator[Record]:
    """Yield the checked data lines of a VCF, streaming; see validate_vcf."""
    has_column_header = False
    last_position = 0
    try:
        opener = gzip.open if vcf.suffix == ".gz" else open
        with opener(vcf, "rt", encoding="utf-8") as handle:
            for line_no, raw in enumerate(handle, start=1):
                line = raw.rstrip("\n")
                if line.startswith("##"):
                    continue
                if line.startswith("#"):
                    _check_column_header(line)
                    has_column_header = True
                    continue
                if not has_column_header:
                    raise InvalidOutputError(
                        f"line {line_no}: a record comes before the #CHROM line"
                    )
                record = _parse_record(line, line_no)
                if record.position < last_position:
                    raise InvalidOutputError(
                        f"line {line_no}: position {record.position} follows "
                        f"{last_position}; the VCF is not sorted"
                    )
                last_position = record.position
                yield record
    except UnicodeDecodeError as error:
        raise InvalidOutputError(f"{vcf.name} is not UTF-8 text: {error}") from error
    if not has_column_header:
        raise InvalidOutputError("no #CHROM header line")


def _check_column_header(line: str) -> None:
    """Require the #CHROM line to name exactly one sample column."""
    n_samples = len(line.split("\t")) - 9
    if line.split("\t")[:9] != [
        "#CHROM",
        "POS",
        "ID",
        "REF",
        "ALT",
        "QUAL",
        "FILTER",
        "INFO",
        "FORMAT",
    ]:
        raise InvalidOutputError("invalid VCF column header")
    if n_samples != 1:
        raise InvalidOutputError(
            f"the VCF needs exactly one sample column, found {n_samples}"
        )


def _parse_record(line: str, line_no: int) -> Record:
    """Parse and check one data line, raising InvalidOutputError on a breach."""
    fields = line.split("\t")
    if len(fields) != 10:
        raise InvalidOutputError(
            f"line {line_no}: expected 10 tab-separated fields, found {len(fields)}"
        )
    contig, pos, _, ref, alt, _, _, _, record_format, sample = fields
    if contig != CONTIG:
        raise InvalidOutputError(f"line {line_no}: contig {contig!r} is not {CONTIG}")
    if not re.fullmatch(r"[0-9]+", pos):
        raise InvalidOutputError(f"line {line_no}: invalid position {pos!r}")
    alts = () if alt == "." else tuple(alt.split(","))
    for allele in alts:
        if not ALT_ALLELE.fullmatch(allele):
            raise InvalidOutputError(
                f"line {line_no}: symbolic or invalid ALT allele {allele!r}"
            )
    if record_format.split(":")[0] != "GT":
        raise InvalidOutputError(f"line {line_no}: FORMAT must start with GT")
    genotype = sample.split(":")[0]
    _check_genotype(genotype, len(alts), line_no)
    return Record(int(pos), ref, alts, genotype)


def _check_genotype(genotype: str, n_alts: int, line_no: int) -> None:
    """Require a well-formed genotype whose indexes name existing alleles."""
    if not GENOTYPE.fullmatch(genotype):
        raise InvalidOutputError(f"line {line_no}: malformed genotype {genotype!r}")
    indexes = [int(part) for part in re.split(r"[/|]", genotype) if part != "."]
    if any(index > n_alts for index in indexes):
        raise InvalidOutputError(
            f"line {line_no}: genotype {genotype!r} names a missing ALT allele"
        )


def _ratio(numerator: float, denominator: float) -> float:
    """Return numerator / denominator, or 0 for an empty denominator."""
    return numerator / denominator if denominator else 0.0
