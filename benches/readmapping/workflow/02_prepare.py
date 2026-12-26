"""Simulate the readmapping datasets: reference, reads and truth.

Short-read datasets (Illumina pairs) are built in five steps. For every such
dataset in ``SPECS`` this script

1. rewrites the pinned reference with opaque contig names ``ctg1``, ``ctg2`` and
   so on, upper case, non-ACGTN bases as N, 80 columns;
2. builds a diploid donor genome: random SNPs and small indels from
   ``mason_variator``, or the HG002 GIAB v4.2.1 small variants for the hard set;
3. simulates Illumina read pairs from the donor with ``mason_simulator``, which
   also writes the true alignment of every read in reference coordinates;
4. shuffles the pairs with a seeded permutation (mason writes them grouped by
   contig and haplotype, which would reveal the origin) and renames them
   ``r<pair>/1`` and ``r<pair>/2``;
5. writes the tool-visible files and the private truth.

A short-read dataset can keep chosen contigs of its reference only
(``Spec.contigs``).

Long-read datasets (ONT, HiFi) share the reference and the donor variants of
``dmel-pe150`` (same ``mason_variator`` seed and rates). The script applies the
variants to each contig itself, which gives two haplotype sequences and the map
from haplotype positions back to reference positions, and simulates single-end
reads from the haplotypes with PBSIM3. PBSIM3 reports the haplotype interval of
every read in a MAF file; the script lifts it through the variants, so the truth
is the reference interval of the read. The reads are shuffled and renamed
``r<N>`` like the short reads. HiFi reads (``pass_num`` above 1) are made the
way a sequencer makes them: PBSIM3 writes ``pass_num`` subreads for each ZMW
into a BAM file, ``samtools merge`` joins the BAM files of all haplotypes, and
``ccs`` calls one consensus read per ZMW and keeps those of predicted accuracy
0.99 (Q20) or more. The truth of a consensus read is the template interval of
its ZMW, which is the same for every pass.

Outputs under ``$NBB_DATA``::

    processed/readmapping/<name>/ref.fa manifest.tsv
        reads_1.fastq.gz reads_2.fastq.gz     (Illumina)
        reads.fastq.gz                        (ONT, HiFi)
    private/readmapping/<name>/truth.tsv
    private/readmapping/<name>.recipe.txt

``manifest.tsv`` is the input of every tool: a header ``sample tech files`` and
one row, with ``tech`` one of ``illumina``, ``ont`` and ``hifi`` and ``files`` a
comma list relative to the dataset directory. Every run writes it, also for a
dataset whose reads exist, and leaves the reads alone.

``<name>.recipe.txt`` stamps the last complete build with the spec of the
dataset and the module constants that shape its output. A run skips a dataset
whose files exist and whose stamp equals the current recipe; any other dataset
is rebuilt, so a new recipe replaces data of an old one. The stamp sits beside
the private directory because the dev kit copies that directory to the model.

``truth.tsv`` has one row per read: ``pair mate contig start0 end0 strand
eligible``. Long reads have only mate 1 rows. A read is not eligible when its
true alignment has no CIGAR, when half or more of its bases are inserted or
clipped, when its true interval is empty, or when it touches an N base of the
reference; the scorer leaves such reads out of every denominator. The dev set
``dev/mini`` is shown to a model together with its truth, so ``processed``
never holds a file that the hidden sets do not hold.

Run as ``python benches/readmapping/workflow/02_prepare.py`` after
``01_fetch.py``; ``nbb fetch readmapping --rebuild`` does both. Reads and truth
are deterministic for the pinned simulator version, seeds and thread count.
Pass dataset names to build only those. PBSIM3 and ``mason_variator`` run on one
thread, so their output depends on the seed only. ``ccs`` runs on
``CONSENSUS_THREADS`` threads; it calls every ZMW on its own, and the script
sorts the consensus reads by haplotype and ZMW, so the thread count does not
change the reads.
"""

import gzip
import logging
import os
import re
import shutil
import subprocess
import sys
from collections.abc import Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass
from itertools import chain, islice, zip_longest
from pathlib import Path
from typing import NamedTuple, TextIO

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)

ROOT = Path(__file__).resolve().parents[3]
DATA = Path(os.environ.get("NBB_DATA") or ROOT / "data")
DOWNLOADS = DATA / "raw" / "downloads"
PROCESSED = DATA / "processed" / "readmapping"
PRIVATE = DATA / "private" / "readmapping"
WORK = DATA / "tmp" / "readmapping"
ENV_BIN = ROOT / ".pixi" / "envs" / "readmapping" / "bin"
PBSIM_MODELS = ENV_BIN.parent / "data"

READ_PREFIX = "r"
FASTA_WIDTH = 80
SIMULATOR_THREADS = 8  # mason output depends on the thread count, so it is pinned
GZIP_LEVEL = 6
CHUNK_BYTES = 1 << 26
FLAG_UNMAPPED = 0x4
FLAG_REVERSE = 0x10
FLAG_FIRST_IN_PAIR = 0x40
MAX_UNALIGNED_FRACTION = 0.5
FASTQ_LINES_PER_RECORD = 4
VCF_SAMPLE = "simulated"
NO_CONTIG = "*"
SHORT_READ_FILES = ("reads_1.fastq.gz", "reads_2.fastq.gz")
LONG_READ_FILES = ("reads.fastq.gz",)
HAPLOTYPES_PER_CONTIG = 2  # mason_variator --num-haplotypes
PBSIM_ID_PREFIX = "S"
HIFI_MIN_RQ = 0.99  # ccs: predicted accuracy of a HiFi read, Q20
CONSENSUS_THREADS = 8
MAF_FIELDS = 6  # s <name> <start> <size> <strand> <source size>; then the bases
MAF_BLOCK_LINES = 2  # the template line and the read line

_CIGAR_OPERATION = re.compile(r"(\d+)([MIDNSHP=X])")
_NON_ACGTN = re.compile(r"[^ACGTN]")
_N_RUN = re.compile(r"N+")
_PLAIN_BASES = re.compile(r"[ACGT]+")
_CCS_NAME = re.compile(rf"{PBSIM_ID_PREFIX}(\d+)/(\d+)/ccs")
_PASS_NAME = re.compile(rf"{PBSIM_ID_PREFIX}(\d+)/(\d+)/(\d+)")


@dataclass(frozen=True, slots=True)
class Spec:
    """Parameters of one simulated dataset; seeds and rates are part of the pin.

    ``reference`` is the gzipped FASTA that makes the reference; ``contigs`` keeps
    only the contigs with these source names (all when empty).
    """

    name: str
    reference: str
    n_pairs: int
    read_length: int
    fragment_mean: int
    fragment_sd: int
    mismatch_scale: float
    seed: int
    snp_rate: float = 0.0
    indel_rate: float = 0.0
    indel_error_rate: float = 0.00005
    donor_vcf: str | None = None
    contigs: tuple[str, ...] = ()

    @property
    def tech(self) -> str:
        """Sequencing technology named in the manifest."""
        return "illumina"

    @property
    def sources(self) -> tuple[str, ...]:
        """File names under ``raw/downloads`` that the dataset reads."""
        extra = [] if self.donor_vcf is None else [self.donor_vcf]
        return (self.reference, *extra)

    @property
    def read_files(self) -> tuple[str, ...]:
        """Read files of the dataset directory, in manifest order."""
        return SHORT_READ_FILES


@dataclass(frozen=True, slots=True)
class LongSpec:
    """Parameters of one simulated long-read dataset.

    ``depth`` is the coverage of the reference; PBSIM3 gets half of it for each
    of the two haplotypes. The donor variants come from ``mason_variator`` with
    ``donor_seed``, so a dataset can share a donor with another one. With
    ``pass_num`` above 1 PBSIM3 writes that many subreads for each read, and the
    dataset holds the ``ccs`` consensus of them.
    """

    name: str
    reference: str
    tech: str
    depth: float
    length_mean: int
    length_sd: int
    length_min: int
    model: str
    accuracy_mean: float
    seed: int
    donor_seed: int
    snp_rate: float
    indel_rate: float
    pass_num: int = 1

    @property
    def read_files(self) -> tuple[str, ...]:
        """Read files of the dataset directory, in manifest order."""
        return LONG_READ_FILES

    @property
    def sources(self) -> tuple[str, ...]:
        """File names under ``raw/downloads`` that the dataset reads."""
        return (self.reference,)


SPECS = (
    Spec(
        name="dev/mini",
        reference="GCF_000146045.2_R64_genomic.fna.gz",
        n_pairs=300_000,
        read_length=100,
        fragment_mean=350,
        fragment_sd=100,
        mismatch_scale=4.0,
        seed=1101,
        snp_rate=0.02,
        indel_rate=0.003,
        indel_error_rate=0.0005,
    ),
    Spec(
        name="ecoli-pe150",
        reference="GCF_000005845.2_ASM584v2_genomic.fna.gz",
        n_pairs=600_000,
        read_length=150,
        fragment_mean=400,
        fragment_sd=80,
        mismatch_scale=2.5,
        seed=1201,
        snp_rate=0.001,
        indel_rate=0.0001,
    ),
    Spec(
        name="dmel-pe150",
        reference="GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.fna.gz",
        n_pairs=5_000_000,
        read_length=150,
        fragment_mean=350,
        fragment_sd=100,
        mismatch_scale=3.5,
        seed=1301,
        snp_rate=0.005,
        indel_rate=0.0005,
        indel_error_rate=0.0005,
    ),
    Spec(
        name="chr20-pe150",
        reference="chr20.fa.gz",
        n_pairs=4_300_000,
        read_length=150,
        fragment_mean=400,
        fragment_sd=80,
        mismatch_scale=2.5,
        seed=1401,
        donor_vcf="HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz",
    ),
    LongSpec(
        name="dmel-ont",
        reference="GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.fna.gz",
        tech="ont",
        depth=5.0,
        length_mean=15_000,
        length_sd=10_000,
        length_min=1_000,
        model="ERRHMM-ONT-HQ.model",
        accuracy_mean=0.99,
        seed=1501,
        donor_seed=1301,
        snp_rate=0.005,
        indel_rate=0.0005,
    ),
    LongSpec(
        name="dmel-hifi",
        reference="GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.fna.gz",
        tech="hifi",
        depth=5.0,
        length_mean=15_000,
        length_sd=3_000,
        length_min=1_000,
        model="ERRHMM-SEQUEL.model",
        accuracy_mean=0.90,
        seed=1601,
        donor_seed=1301,
        snp_rate=0.005,
        indel_rate=0.0005,
        pass_num=10,
    ),
    Spec(
        name="maize-pe100",
        reference="GCF_902167145.1_Zm-B73-REFERENCE-NAM-5.0_genomic.fna.gz",
        n_pairs=3_750_000,
        read_length=100,
        fragment_mean=350,
        fragment_sd=100,
        mismatch_scale=3.5,
        seed=1801,
        snp_rate=0.01,
        indel_rate=0.001,
        indel_error_rate=0.0005,
        contigs=("NC_050105.1",),
    ),
    Spec(
        name="divergent-pe150",
        reference="GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.fna.gz",
        n_pairs=4_800_000,
        read_length=150,
        fragment_mean=350,
        fragment_sd=100,
        mismatch_scale=3.5,
        seed=1901,
        snp_rate=0.03,
        indel_rate=0.003,
        indel_error_rate=0.0005,
    ),
)


@dataclass(frozen=True, slots=True)
class Reference:
    """A rewritten reference: names, lengths and the runs of N bases.

    Run coordinates are global: the contig offset plus the position.
    """

    source_names: list[str]
    lengths: list[int]
    run_starts: np.ndarray
    run_ends: np.ndarray

    @property
    def names(self) -> list[str]:
        """Opaque contig names in file order."""
        return [f"ctg{i}" for i in range(1, len(self.lengths) + 1)]

    @property
    def offsets(self) -> np.ndarray:
        """Start of every contig in the concatenation of all contigs."""
        return np.concatenate(([0], np.cumsum(self.lengths)[:-1])).astype(np.int64)


class TruthRecord(NamedTuple):
    """One record of the mason truth SAM, with the read named by index."""

    pair: int
    mate: int
    is_reverse: bool
    contig: int
    pos: int
    cigar: str
    is_mapped: bool


@dataclass(frozen=True, slots=True)
class PairTruth:
    """True alignment of every mate of every read, as ``(n_pairs, n_mates)`` arrays.

    Pairs have two mates; a single-end (long) read is a pair with one mate.
    """

    contig: np.ndarray
    start: np.ndarray
    end: np.ndarray
    is_reverse: np.ndarray
    is_eligible: np.ndarray

    @classmethod
    def empty(cls, n_pairs: int, n_mates: int = 2) -> "PairTruth":
        """Return a truth of ``n_pairs`` pairs with no read filled in."""
        shape = (n_pairs, n_mates)
        return cls(
            contig=np.full(shape, -1, dtype=np.int32),
            start=np.zeros(shape, dtype=np.int64),
            end=np.zeros(shape, dtype=np.int64),
            is_reverse=np.zeros(shape, dtype=bool),
            is_eligible=np.zeros(shape, dtype=bool),
        )

    def store(self, record: TruthRecord) -> None:
        """Store the true alignment of one read."""
        index = (record.pair, record.mate)
        self.is_reverse[index] = record.is_reverse
        if not record.is_mapped or record.cigar == "*":
            return
        length, read_length, unaligned = cigar_extent(record.cigar)
        self.contig[index] = record.contig
        self.start[index] = record.pos - 1
        self.end[index] = record.pos - 1 + length
        self.is_eligible[index] = unaligned < MAX_UNALIGNED_FRACTION * read_length


class Change(NamedTuple):
    """One donor variant on one haplotype, as in a VCF record (0-based position)."""

    pos0: int
    ref: str
    alt: str


class MafRead(NamedTuple):
    """One PBSIM3 read: its name, template interval and strand."""

    name: str
    start: int
    end: int
    is_reverse: bool


class PlacedRead(NamedTuple):
    """A read of the raw FASTQ and the haplotype (position in the list) it came from."""

    haplotype: int
    alignment: MafRead


class ConsensusRead(NamedTuple):
    """One ``ccs`` read: the haplotype (from 0) and ZMW it came from, its bases."""

    haplotype: int
    zmw: int
    sequence: str
    quality: str


@dataclass(frozen=True, slots=True)
class Haplotype:
    """A haplotype sequence and its aligned blocks against the reference.

    Block ``k`` covers haplotype positions ``hap_starts[k]`` onwards and
    reference positions ``ref_starts[k]`` onwards for ``lengths[k]`` bases, with
    substitutions inside the block. What lies between two blocks is an insertion
    (haplotype bases), a deletion (reference bases) or both. The first block is
    kept even when it is empty.
    """

    sequence: str
    hap_starts: np.ndarray
    ref_starts: np.ndarray
    lengths: np.ndarray
    ref_length: int

    def lift(self, start: np.ndarray, end: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Map half-open haplotype intervals to reference intervals.

        A boundary inside an inserted run moves to the anchor: a start to the end
        of the block before the insertion, an end to the start of the block after
        it. An interval that spans a deletion keeps the deleted bases. An interval
        made of inserted bases only comes out empty.
        """
        return self._lift_start(start), self._lift_end(end)

    def _lift_start(self, start: np.ndarray) -> np.ndarray:
        block = np.maximum(np.searchsorted(self.hap_starts, start, side="right") - 1, 0)
        offset = start - self.hap_starts[block]
        is_aligned = offset < self.lengths[block]
        return self.ref_starts[block] + np.where(
            is_aligned, offset, self.lengths[block]
        )

    def _lift_end(self, end: np.ndarray) -> np.ndarray:
        last = end - 1
        block = np.maximum(np.searchsorted(self.hap_starts, last, side="right") - 1, 0)
        offset = last - self.hap_starts[block]
        is_aligned = offset < self.lengths[block]
        next_start = np.append(self.ref_starts[1:], self.ref_length)[block]
        return np.where(is_aligned, self.ref_starts[block] + offset + 1, next_start)


def main(argv: list[str] | None = None) -> int:
    """Build the named datasets, or every dataset when none is named."""
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    wanted = set(sys.argv[1:] if argv is None else argv)
    try:
        for spec in SPECS:
            if not wanted or spec.name in wanted:
                build_dataset(spec)
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        logger.error("prepare failed: %s", error)
        return 1
    return 0


def build_dataset(spec: Spec | LongSpec) -> None:
    """Build one dataset unless a build of its current recipe is complete.

    A dataset is complete when its reference, reads and truth exist and its
    recipe stamp equals ``recipe_text(spec)``. A dataset with a missing output,
    no stamp, or the stamp of another recipe is rebuilt from scratch. The
    stamp is dropped before a rebuild and written after it, so it never
    outlives a build that failed. ``manifest.tsv`` is written in every case: it
    holds no simulated data.
    """
    processed, private = PROCESSED / spec.name, PRIVATE / spec.name
    outputs = [
        processed / "ref.fa",
        *(processed / name for name in spec.read_files),
        private / "truth.tsv",
    ]
    stamp, recipe = recipe_path(spec), recipe_text(spec)
    has_outputs = all(path.is_file() and path.stat().st_size > 0 for path in outputs)
    if has_outputs and stamp.is_file() and stamp.read_text(encoding="utf-8") == recipe:
        logger.info("%s: complete, skipping", spec.name)
    else:
        stamp.unlink(missing_ok=True)
        work = WORK / spec.name
        shutil.rmtree(work, ignore_errors=True)
        work.mkdir(parents=True)
        processed.mkdir(parents=True, exist_ok=True)
        private.mkdir(parents=True, exist_ok=True)
        if isinstance(spec, LongSpec):
            build_long_reads(spec, work, processed, private)
        else:
            build_short_reads(spec, work, processed, private)
        shutil.copyfile(work / "ref.fa", processed / "ref.fa")
        shutil.rmtree(work)
        stamp.write_text(recipe, encoding="utf-8")
    (processed / "manifest.tsv").write_text(manifest_text(spec), encoding="ascii")
    logger.info("%s: ready", spec.name)


def recipe_path(spec: Spec | LongSpec) -> Path:
    """Return the file that stamps the last complete build of a dataset.

    It sits beside the private directory of the dataset, not in it: the dev kit
    copies that whole directory to the model, and the recipe is not for the model.
    """
    return PRIVATE / f"{spec.name}.recipe.txt"


def recipe_text(spec: Spec | LongSpec) -> str:
    """Return the recipe of a dataset: its spec and the constants the build uses.

    The spec holds the seeds, rates and sizes. The constants shape the reads,
    the reference or the truth too but belong to no spec, so a change to one of
    them must rebuild the datasets as well.
    """
    constants = {
        "FASTA_WIDTH": FASTA_WIDTH,
        "GZIP_LEVEL": GZIP_LEVEL,
        "HAPLOTYPES_PER_CONTIG": HAPLOTYPES_PER_CONTIG,
        "HIFI_MIN_RQ": HIFI_MIN_RQ,
        "MAX_UNALIGNED_FRACTION": MAX_UNALIGNED_FRACTION,
        "READ_PREFIX": READ_PREFIX,
        "SIMULATOR_THREADS": SIMULATOR_THREADS,
    }
    return f"{spec!r}\n{constants!r}\n"


def manifest_text(spec: Spec | LongSpec) -> str:
    """Return ``manifest.tsv``: the tool input that names technology and files."""
    sample = spec.name.rpartition("/")[2]
    files = ",".join(spec.read_files)
    return f"sample\ttech\tfiles\n{sample}\t{spec.tech}\t{files}\n"


def build_short_reads(spec: Spec, work: Path, processed: Path, private: Path) -> None:
    """Simulate read pairs with mason and write the shuffled reads and truth."""
    reference = write_reference(
        DOWNLOADS / spec.reference, work / "ref.fa", spec.contigs
    )
    simulate_reads(spec, reference, work)
    with (work / "truth.sam").open(encoding="utf-8") as lines:
        truth = read_truth_sam(lines, reference, spec.n_pairs)
    order = np.random.default_rng(spec.seed).permutation(spec.n_pairs)
    for mate in (1, 2):
        write_shuffled_fastq(
            work / f"raw_{mate}.fq", order, mate, processed / f"reads_{mate}.fastq.gz"
        )
    write_truth(truth, reference, order, private / "truth.tsv")


def build_long_reads(
    spec: LongSpec, work: Path, processed: Path, private: Path
) -> None:
    """Simulate long reads from donor haplotypes; the truth is on the reference."""
    reference = write_reference(DOWNLOADS / spec.reference, work / "ref.fa")
    haplotypes = make_haplotypes(spec, work)
    write_haplotype_fasta(haplotypes, work / "haplotypes.fa")
    (work / "pbsim").mkdir()
    options = pbsim_options(spec, work / "haplotypes.fa", work / "pbsim" / "sd")
    run_tool("pbsim", options, quiet=False, log=work / "pbsim.log")
    prefix = work / "pbsim" / "sd"
    if spec.pass_num > 1:
        consensus = call_consensus(work / "pbsim", work)
        truth = read_hifi_output(prefix, haplotypes, consensus, work / "raw.fq")
    else:
        truth = read_pbsim_output(prefix, haplotypes, work / "raw.fq")
    order = np.random.default_rng(spec.seed).permutation(len(truth.contig))
    write_shuffled_fastq(work / "raw.fq", order, None, processed / spec.read_files[0])
    write_truth(truth, reference, order, private / "truth.tsv")


def make_haplotypes(spec: LongSpec, work: Path) -> list[tuple[int, Haplotype]]:
    """Make the donor variants and apply them to every contig of ``ref.fa``.

    Returns ``(contig code, haplotype)`` pairs, both haplotypes of a contig in a
    row and contigs in file order.
    """
    donor = work / "donor.vcf"
    options = donor_options(
        work / "ref.fa",
        donor,
        seed=spec.donor_seed,
        snp_rate=spec.snp_rate,
        indel_rate=spec.indel_rate,
    )
    run_tool("mason_variator", options)
    with donor.open(encoding="utf-8") as lines:
        changes = parse_donor_changes(lines)
    haplotypes: list[tuple[int, Haplotype]] = []
    with (work / "ref.fa").open(encoding="ascii") as lines:
        for code, (header, sequence) in enumerate(read_fasta(lines)):
            per_haplotype = changes.get(header, ([], []))
            haplotypes.extend(
                (code, build_haplotype(sequence, haplotype_changes))
                for haplotype_changes in per_haplotype
            )
    return haplotypes


def pbsim_options(spec: LongSpec, genome: Path, prefix: Path) -> dict[str, object]:
    """Return the PBSIM3 options: whole-genome reads from the haplotype FASTA.

    Every haplotype is a sequence of its own, so each gets half of the depth.
    """
    options: dict[str, object] = {
        "strategy": "wgs",
        "method": "errhmm",
        "errhmm": PBSIM_MODELS / spec.model,
        "genome": genome,
        "depth": spec.depth / HAPLOTYPES_PER_CONTIG,
        "length-mean": spec.length_mean,
        "length-sd": spec.length_sd,
        "length-min": spec.length_min,
        "accuracy-mean": spec.accuracy_mean,
        "prefix": prefix,
        "id-prefix": PBSIM_ID_PREFIX,
        "seed": spec.seed,
    }
    if spec.pass_num > 1:
        options["pass-num"] = spec.pass_num
    return options


def write_reference(
    source: Path, destination: Path, contigs: Sequence[str] = ()
) -> Reference:
    """Rewrite a gzipped FASTA with opaque names and a clean alphabet.

    ``contigs`` keeps only the contigs with these names (the first word of the
    header).

    Raises:
        ValueError: A named contig is not in the source.
    """
    wanted = set(contigs)
    source_names: list[str] = []
    lengths: list[int] = []
    runs: list[tuple[int, int]] = []
    offset = 0
    with (
        gzip.open(source, "rt", encoding="ascii") as lines,
        destination.open("w", encoding="ascii") as output,
    ):
        for header, raw_sequence in read_fasta(lines):
            name = header.split()[0]
            if wanted and name not in wanted:
                continue
            sequence = _NON_ACGTN.sub("N", raw_sequence.upper())
            source_names.append(name)
            lengths.append(len(sequence))
            runs.extend((offset + a, offset + b) for a, b in n_runs(sequence))
            offset += len(sequence)
            write_fasta_record(output, f"ctg{len(lengths)}", sequence)
    if wanted - set(source_names):
        raise ValueError(f"no contig named {sorted(wanted - set(source_names))}")
    return Reference(
        source_names,
        lengths,
        np.array([a for a, _ in runs], dtype=np.int64),
        np.array([b for _, b in runs], dtype=np.int64),
    )


def write_fasta_record(output: TextIO, name: str, sequence: str) -> None:
    """Write one FASTA record with the sequence wrapped at 80 columns."""
    output.write(f">{name}\n")
    output.writelines(
        sequence[start : start + FASTA_WIDTH] + "\n"
        for start in range(0, len(sequence), FASTA_WIDTH)
    )


def read_fasta(lines: Iterable[str]) -> Iterator[tuple[str, str]]:
    """Yield ``(header, sequence)`` per record; the header has no ``>``."""
    header = None
    parts: list[str] = []
    for line in lines:
        if line.startswith(">"):
            if header is not None:
                yield header, "".join(parts)
            header, parts = line[1:].strip(), []
        else:
            parts.append(line.strip())
    if header is not None:
        yield header, "".join(parts)


def n_runs(sequence: str) -> list[tuple[int, int]]:
    """Return the ``[start, end)`` interval of every run of N bases."""
    return [(match.start(), match.end()) for match in _N_RUN.finditer(sequence)]


def simulate_reads(spec: Spec, reference: Reference, work: Path) -> None:
    """Make the donor genome, then FASTQ for both mates and true alignments."""
    donor = work / "donor.vcf"
    if spec.donor_vcf is None:
        options = donor_options(
            work / "ref.fa",
            donor,
            seed=spec.seed,
            snp_rate=spec.snp_rate,
            indel_rate=spec.indel_rate,
        )
        run_tool("mason_variator", options)
    else:
        rename = dict(zip(reference.source_names, reference.names, strict=True))
        rng = np.random.default_rng(spec.seed)
        with gzip.open(DOWNLOADS / spec.donor_vcf, "rt", encoding="utf-8") as source:
            lines = convert_donor_vcf(source, rename, reference, rng)
            donor.write_text("".join(lines), encoding="utf-8")
    options = {
        "ir": work / "ref.fa",
        "iv": donor,
        "n": spec.n_pairs,
        "o": work / "raw_1.fq",
        "or": work / "raw_2.fq",
        "oa": work / "truth.sam",
        "seed": spec.seed,
        "num-threads": SIMULATOR_THREADS,
        "read-name-prefix": READ_PREFIX,
        "illumina-read-length": spec.read_length,
        "fragment-mean-size": spec.fragment_mean,
        "fragment-size-std-dev": spec.fragment_sd,
        "illumina-prob-mismatch-scale": spec.mismatch_scale,
        "illumina-prob-insert": spec.indel_error_rate,
        "illumina-prob-deletion": spec.indel_error_rate,
    }
    run_tool("mason_simulator", options)


def donor_options(
    reference: Path, donor: Path, *, seed: int, snp_rate: float, indel_rate: float
) -> dict[str, object]:
    """Return the mason_variator options for a random diploid donor."""
    return {
        "ir": reference,
        "ov": donor,
        "n": HAPLOTYPES_PER_CONTIG,
        "snp-rate": snp_rate,
        "small-indel-rate": indel_rate,
        "sv-indel-rate": 0,
        "sv-inversion-rate": 0,
        "sv-translocation-rate": 0,
        "sv-duplication-rate": 0,
        "seed": seed,
    }


def run_tool(
    program: str,
    options: Mapping[str, object],
    *,
    quiet: bool = True,
    log: Path | None = None,
) -> None:
    """Run a program of the readmapping environment with ``--name value`` options.

    One-letter names get a single dash, which mason's ``-n`` and ``-ir`` need.
    ``quiet`` adds mason's ``-q``; PBSIM3 has no such flag. Output goes to
    ``log``, or is dropped.
    """
    arguments = [
        part
        for name, value in options.items()
        for part in (f"-{name}" if len(name) < 3 else f"--{name}", str(value))
    ]
    run_program(program, [*(["-q"] if quiet else []), *arguments], log=log)


def run_program(
    program: str, arguments: Sequence[str], *, log: Path | None = None
) -> None:
    """Run a program of the readmapping environment; output goes to ``log`` or away."""
    resolved = shutil.which(program) or str(ENV_BIN / program)
    logger.info("run: %s %s", program, " ".join(arguments))
    command = [resolved, *arguments]
    if log is None:
        subprocess.run(command, check=True, stdout=subprocess.DEVNULL)
        return
    with log.open("wb") as handle:
        subprocess.run(command, check=True, stdout=handle, stderr=subprocess.STDOUT)


def convert_donor_vcf(
    lines: Iterable[str],
    rename: Mapping[str, str],
    reference: Reference,
    rng: np.random.Generator,
) -> Iterator[str]:
    """Turn a one-sample benchmark VCF into the VCF that mason reads.

    Only records on contigs in ``rename`` with plain A/C/G/T alleles and at
    least one alternative allele survive, on the new contig names. A record
    that overlaps the previous kept record is dropped. An unphased genotype
    gets a random phase, so heterozygous alleles do not all sit on one haplotype.
    """
    yield "##fileformat=VCFv4.1\n"
    yield '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    for name, length in zip(reference.names, reference.lengths, strict=True):
        yield f"##contig=<ID={name},length={length}>\n"
    yield f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{VCF_SAMPLE}\n"
    last_end: dict[str, int] = {}
    for line in lines:
        fields = line.rstrip("\n").split("\t")
        if line.startswith("#") or fields[0] not in rename:
            continue
        contig, pos = rename[fields[0]], int(fields[1])
        ref, alts = fields[3], fields[4].split(",")
        genotype = donor_genotype(fields[9].split(":")[0], rng)
        if (
            genotype is None
            or not is_plain(ref, alts)
            or pos <= last_end.get(contig, 0)
        ):
            continue
        last_end[contig] = pos + len(ref) - 1
        alleles = ",".join(alts)
        yield f"{contig}\t{pos}\t.\t{ref}\t{alleles}\t.\tPASS\t.\tGT\t{genotype}\n"


def donor_genotype(genotype: str, rng: np.random.Generator) -> str | None:
    """Return a phased diploid genotype, None when no allele is alternative."""
    is_phased = "|" in genotype
    alleles = genotype.replace("|", "/").split("/")
    if len(alleles) != 2 or not all(allele.isdigit() for allele in alleles):
        return None
    first, second = alleles
    if first == second == "0":
        return None
    if not is_phased and first != second and rng.random() < 0.5:
        first, second = second, first
    return f"{first}|{second}"


def is_plain(ref: str, alts: list[str]) -> bool:
    """Say whether every allele is a non-empty string of A, C, G and T."""
    return all(_PLAIN_BASES.fullmatch(allele) for allele in [ref, *alts])


def cigar_extent(cigar: str) -> tuple[int, int, int]:
    """Return reference length, read length and inserted plus clipped bases."""
    reference = read = unaligned = 0
    for count, operation in _CIGAR_OPERATION.findall(cigar):
        n = int(count)
        if operation in "MDN=X":
            reference += n
        if operation in "MIS=X":
            read += n
        if operation in "IS":
            unaligned += n
    return reference, read, unaligned


def read_truth_sam(
    lines: Iterable[str], reference: Reference, n_pairs: int
) -> PairTruth:
    """Collect the true alignment of every read from a mason SAM file.

    Raises:
        ValueError: A read is missing or listed twice, or a name is unexpected.
    """
    codes = {name: code for code, name in enumerate(reference.names)}
    truth = PairTruth.empty(n_pairs)
    seen = np.zeros((n_pairs, 2), dtype=bool)
    for line in lines:
        if line.startswith("@"):
            continue
        record = parse_truth_record(line, codes, n_pairs)
        if seen[record.pair, record.mate]:
            raise ValueError(f"pair {record.pair + 1} appears twice in the truth SAM")
        seen[record.pair, record.mate] = True
        truth.store(record)
    if not seen.all():
        raise ValueError(f"truth SAM misses {int((~seen).sum())} reads")
    return truth


def parse_truth_record(
    line: str, contig_codes: Mapping[str, int], n_pairs: int
) -> TruthRecord:
    """Parse a mason SAM line; the read is named ``r<pair>``, mate from the flags.

    A name with a ``/<mate>`` suffix is accepted if the suffix agrees with the flags.
    """
    name, flag_text, contig, pos, _mapq, cigar = line.split("\t", 6)[:6]
    flag = int(flag_text)
    stem, _, mate_text = name.partition("/")
    mate = 0 if flag & FLAG_FIRST_IN_PAIR else 1
    if not stem.startswith(READ_PREFIX) or not stem[1:].isdigit():
        raise ValueError(f"unexpected read name {name!r}")
    pair = int(stem[1:]) - 1
    if not 0 <= pair < n_pairs or (mate_text and mate_text != str(mate + 1)):
        raise ValueError(f"read name {name!r} does not match its flags or the pairs")
    code = contig_codes.get(contig, -1)
    return TruthRecord(
        pair=pair,
        mate=mate,
        is_reverse=bool(flag & FLAG_REVERSE),
        contig=code,
        pos=int(pos),
        cigar=cigar,
        is_mapped=not flag & FLAG_UNMAPPED and code >= 0,
    )


def overlaps_n_run(
    start: np.ndarray, end: np.ndarray, run_starts: np.ndarray, run_ends: np.ndarray
) -> np.ndarray:
    """Say for each ``[start, end)`` interval whether it touches a run of N.

    All coordinates are global (contig offset plus position). The runs must be
    sorted and disjoint, so the last run that starts before ``end`` is the one
    with the largest end among the runs that can overlap.
    """
    if len(run_starts) == 0:
        return np.zeros(len(start), dtype=bool)
    last = np.searchsorted(run_starts, end, side="left") - 1
    return (last >= 0) & (run_ends[np.maximum(last, 0)] > start)


def eligible_after_n_check(truth: PairTruth, reference: Reference) -> np.ndarray:
    """Return the eligibility of every read once N-overlapping reads are removed."""
    shift = reference.offsets[np.maximum(truth.contig, 0)]
    touches_n = overlaps_n_run(
        (truth.start + shift).ravel(),
        (truth.end + shift).ravel(),
        reference.run_starts,
        reference.run_ends,
    ).reshape(truth.contig.shape)
    return truth.is_eligible & ~touches_n


def write_truth(
    truth: PairTruth, reference: Reference, order: np.ndarray, destination: Path
) -> None:
    """Write ``truth.tsv`` with pairs in shuffled order, new pair ids from 1."""
    # Index -1 (no contig) picks the last entry.
    names = np.array([*reference.names, NO_CONTIG])
    eligible = eligible_after_n_check(truth, reference)[order]
    n_pairs, n_mates = eligible.shape
    rows = pd.DataFrame(
        {
            "pair": np.repeat(np.arange(1, n_pairs + 1), n_mates),
            "mate": np.tile(np.arange(1, n_mates + 1), n_pairs),
            "contig": names[truth.contig[order].ravel()],
            "start0": truth.start[order].ravel(),
            "end0": truth.end[order].ravel(),
            "strand": np.where(truth.is_reverse[order].ravel(), "-", "+"),
            "eligible": eligible.ravel().astype(np.int8),
        }
    )
    partial = destination.with_name(destination.name + ".part")
    rows.to_csv(partial, sep="\t", index=False)
    partial.replace(destination)
    logger.info("truth: %d reads, %d ineligible", len(rows), int((~eligible).sum()))


def record_offsets(path: Path, data: bytes) -> np.ndarray:
    """Return the byte offset of every 4-line FASTQ record, then the file size.

    Raises:
        ValueError: The file does not hold whole 4-line records.
    """
    if not data.endswith(b"\n"):
        raise ValueError(f"{path} does not hold whole 4-line records")
    newlines: list[np.ndarray] = []
    view = np.frombuffer(data, dtype=np.uint8)
    for start in range(0, len(view), CHUNK_BYTES):
        is_newline = view[start : start + CHUNK_BYTES] == ord("\n")
        newlines.append(np.flatnonzero(is_newline) + start)
    ends = np.concatenate(newlines)
    if len(ends) % FASTQ_LINES_PER_RECORD:
        raise ValueError(f"{path} does not hold whole 4-line records")
    last_lines = ends[FASTQ_LINES_PER_RECORD - 1 :: FASTQ_LINES_PER_RECORD]
    return np.concatenate(([0], last_lines + 1))


def write_shuffled_fastq(
    source: Path, order: np.ndarray, mate: int | None, destination: Path
) -> None:
    """Write the records of ``source`` in ``order`` as a gzipped FASTQ.

    Record ``order[j]`` becomes ``r<j + 1>/<mate>``, or ``r<j + 1>`` for a
    single-end read (``mate`` None). The gzip header carries no name or time, so
    the same input gives the same bytes.

    Raises:
        ValueError: ``source`` does not hold the reads ``r1`` to ``r<n>`` in order.
    """
    # Read one mate sequentially. Random file-backed reads stall on shared disks.
    data = source.read_bytes()
    offsets = record_offsets(source, data)
    tail = "" if mate is None else f"/{mate}"
    if len(offsets) - 1 != len(order):
        raise ValueError(f"{source} has {len(offsets) - 1} records, want {len(order)}")
    partial = destination.with_name(destination.name + ".part")
    with (
        partial.open("wb") as raw,
        gzip.GzipFile(
            filename="", fileobj=raw, mode="wb", compresslevel=GZIP_LEVEL, mtime=0
        ) as output,
    ):
        for new_id, old in enumerate(order.tolist(), start=1):
            record = data[offsets[old] : offsets[old + 1]]
            header_end = record.index(b"\n")
            if record[:header_end] != f"@{READ_PREFIX}{old + 1}{tail}".encode():
                raise ValueError(f"{source}: record {old} is {record[:header_end]!r}")
            output.write(f"@{READ_PREFIX}{new_id}{tail}".encode() + record[header_end:])
    partial.replace(destination)


def parse_donor_changes(
    lines: Iterable[str],
) -> dict[str, tuple[list[Change], list[Change]]]:
    """Read a mason_variator VCF into the changes of each haplotype of each contig.

    The genotype ``a|b`` names the ALT allele (1-based) that haplotype 1 and
    haplotype 2 carry; 0 means the reference allele. Changes are sorted by position.
    """
    changes: dict[str, tuple[list[Change], list[Change]]] = {}
    for line in lines:
        if line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        contig, alts = fields[0], fields[4].split(",")
        alleles = fields[9].split(":")[0].split("|")
        per_haplotype = changes.setdefault(contig, ([], []))
        for haplotype, allele in enumerate(map(int, alleles)):
            if allele > 0:
                change = Change(int(fields[1]) - 1, fields[3], alts[allele - 1])
                per_haplotype[haplotype].append(change)
    for per_haplotype in changes.values():
        for haplotype_changes in per_haplotype:
            haplotype_changes.sort(key=lambda change: change.pos0)
    return changes


def build_haplotype(reference: str, changes: Iterable[Change]) -> Haplotype:
    """Apply changes to a contig; keep the blocks that map it back.

    The shared prefix and suffix of REF and ALT are trimmed first, so an indel is
    the bases that differ and a SNP stays inside its block. A SNP and an insertion
    on the same anchor base both apply, as in ``mason_variator``. A change that
    starts inside the bases that the one before it changed is skipped; of two
    changes that start together, the one that spans more reference bases wins.

    Raises:
        ValueError: A change does not agree with the reference bases at its position.
    """
    trimmed = sorted(
        ((trim_change(change), change) for change in changes),
        key=lambda item: (item[0][0], -item[0][1]),
    )
    pieces: list[str] = []
    blocks: list[tuple[int, int, int]] = []  # hap start, reference start, length
    ref_pos = hap_pos = 0
    block_hap = block_ref = 0
    for (low, high, inserted), change in trimmed:
        if low < ref_pos:
            continue
        found = reference[change.pos0 : change.pos0 + len(change.ref)]
        if found != change.ref:
            raise ValueError(
                f"change at {change.pos0 + 1} expects {change.ref!r}, "
                f"the contig has {found!r}"
            )
        pieces.append(reference[ref_pos:low])
        hap_pos += low - ref_pos
        is_indel = len(inserted) != high - low
        if is_indel and (hap_pos > block_hap or not blocks):
            blocks.append((block_hap, block_ref, hap_pos - block_hap))
        pieces.append(inserted)
        hap_pos += len(inserted)
        ref_pos = high
        if is_indel:
            block_hap, block_ref = hap_pos, high
    pieces.append(reference[ref_pos:])
    hap_pos += len(reference) - ref_pos
    if hap_pos > block_hap or not blocks:
        blocks.append((block_hap, block_ref, hap_pos - block_hap))
    hap_starts, ref_starts, lengths = (
        np.array(column, dtype=np.int64) for column in zip(*blocks, strict=True)
    )
    return Haplotype("".join(pieces), hap_starts, ref_starts, lengths, len(reference))


def trim_change(change: Change) -> tuple[int, int, str]:
    """Return the reference interval and inserted bases of a change.

    REF and ALT lose their shared prefix and suffix. The interval is 0-based and
    half-open, and the bases replace it on the haplotype.
    """
    prefix = len(os.path.commonprefix([change.ref, change.alt]))
    rest_ref, rest_alt = change.ref[prefix:], change.alt[prefix:]
    suffix = len(os.path.commonprefix([rest_ref[::-1], rest_alt[::-1]]))
    low = change.pos0 + prefix
    return (
        low,
        change.pos0 + len(change.ref) - suffix,
        rest_alt[: len(rest_alt) - suffix],
    )


def write_haplotype_fasta(
    haplotypes: Sequence[tuple[int, Haplotype]], destination: Path
) -> None:
    """Write every haplotype as ``>seq<N>``, N counting from 1 in file order.

    PBSIM3 numbers its output files by the position of the sequence in the FASTA.
    """
    with destination.open("w", encoding="ascii") as output:
        for number, (_, haplotype) in enumerate(haplotypes, start=1):
            write_fasta_record(output, f"seq{number}", haplotype.sequence)


def parse_maf(lines: Iterable[str]) -> Iterator[MafRead]:
    """Yield the template interval and read strand of every block of a PBSIM3 MAF.

    A block is an ``a`` line, the template ``s`` line and the read ``s`` line. The
    template line always reads ``+`` and gives the 0-based start and the aligned
    length on the template; the read line gives the strand of the read.

    Raises:
        ValueError: A block does not hold exactly two ``s`` lines.
    """
    block: list[list[str]] = []
    for line in chain(lines, ["a"]):
        if line.startswith("a"):
            if block:
                yield maf_read(block)
            block = []
        elif line.startswith("s "):
            block.append(line.split(None, MAF_FIELDS)[:MAF_FIELDS])


def maf_read(block: list[list[str]]) -> MafRead:
    """Return the read of a MAF block made of a template and a read line."""
    if len(block) != MAF_BLOCK_LINES:
        raise ValueError(
            f"MAF block has {len(block)} s lines, want a template and a read"
        )
    template, read = block
    start = int(template[2])
    return MafRead(read[1], start, start + int(template[3]), read[4] == "-")


def read_pbsim_output(
    prefix: Path, haplotypes: Sequence[tuple[int, Haplotype]], raw_fastq: Path
) -> PairTruth:
    """Collect PBSIM3 reads, lift their intervals and write them to ``raw_fastq``.

    PBSIM3 wrote ``<prefix>_<NNNN>.fq.gz`` and ``.maf.gz`` for the NNNN-th
    haplotype. The reads are named ``r<N>`` in the order of the files and the
    truth rows follow that order. A haplotype without files had no read.

    Raises:
        ValueError: FASTQ and MAF of a sequence do not list the same reads, or
            PBSIM3 wrote no read at all.
        FileNotFoundError: Only one of the two files of a sequence exists.
    """
    placed: list[PlacedRead] = []
    with raw_fastq.open("w", encoding="ascii") as raw:
        for index in range(1, len(haplotypes) + 1):
            fastq = prefix.with_name(f"{prefix.name}_{index:04d}.fq.gz")
            maf = fastq.with_name(fastq.name.replace(".fq.gz", ".maf.gz"))
            if not fastq.exists() and not maf.exists():
                continue
            alignments = copy_reads_with_alignments(fastq, maf, raw, len(placed))
            placed.extend(PlacedRead(index - 1, a) for a in alignments)
    if not placed:
        raise ValueError(f"PBSIM3 wrote no reads under {prefix}")
    return lift_reads(placed, haplotypes)


def lift_reads(
    placed: Sequence[PlacedRead], haplotypes: Sequence[tuple[int, Haplotype]]
) -> PairTruth:
    """Return the reference interval of every read, in the order of ``placed``."""
    haplotype = np.array([read.haplotype for read in placed], dtype=np.int64)
    start = np.array([read.alignment.start for read in placed], dtype=np.int64)
    end = np.array([read.alignment.end for read in placed], dtype=np.int64)
    for index in np.unique(haplotype):
        is_from = haplotype == index
        start[is_from], end[is_from] = haplotypes[index][1].lift(
            start[is_from], end[is_from]
        )
    truth = PairTruth.empty(len(placed), n_mates=1)
    codes = np.array([code for code, _ in haplotypes], dtype=np.int32)
    truth.contig[:, 0] = codes[haplotype]
    truth.start[:, 0] = start
    truth.end[:, 0] = end
    truth.is_reverse[:, 0] = [read.alignment.is_reverse for read in placed]
    truth.is_eligible[:, 0] = end > start
    return truth


MERGE_BATCH_SIZE = 64


def _merge_bams(
    bams: Sequence[Path],
    output: Path,
    work: Path,
    *,
    batch_size: int = MERGE_BATCH_SIZE,
) -> None:
    """Merge BAMs in bounded batches so low open-file limits still succeed."""
    current = list(bams)
    round_idx = 0
    owned: set[Path] = set()
    try:
        while len(current) > batch_size:
            next_round: list[Path] = []
            for batch_idx in range(0, len(current), batch_size):
                chunk = current[batch_idx : batch_idx + batch_size]
                if len(chunk) == 1:
                    next_round.append(chunk[0])
                    continue
                slot = batch_idx // batch_size
                batch_fofn = work / f"bams.r{round_idx}.{slot}.fofn"
                batch_out = work / f"subreads.r{round_idx}.{slot}.bam"
                batch_fofn.write_text(
                    "".join(f"{bam}\n" for bam in chunk), encoding="utf-8"
                )
                run_program(
                    "samtools", ["merge", "-f", "-b", str(batch_fofn), str(batch_out)]
                )
                owned.add(batch_out)
                next_round.append(batch_out)
            keep = set(next_round)
            for prev_bam in current:
                if prev_bam in owned and prev_bam not in keep:
                    prev_bam.unlink(missing_ok=True)
                    owned.discard(prev_bam)
            current = next_round
            round_idx += 1
        fofn = work / "bams.fofn"
        fofn.write_text("".join(f"{bam}\n" for bam in current), encoding="utf-8")
        run_program("samtools", ["merge", "-f", "-b", str(fofn), str(output)])
    finally:
        for temp_bam in owned:
            temp_bam.unlink(missing_ok=True)


def call_consensus(pbsim_dir: Path, work: Path) -> Path:
    """Merge the subread BAM files of PBSIM3 and call HiFi reads with ``ccs``.

    Returns the gzipped FASTQ of consensus reads of predicted accuracy
    ``HIFI_MIN_RQ`` or more. ``ccs`` writes its report to ``work``; it is logged.

    Raises:
        ValueError: PBSIM3 wrote no BAM file.
    """
    bams = sorted(pbsim_dir.glob("sd_*.bam"))
    if not bams:
        raise ValueError(f"PBSIM3 wrote no subread BAM files under {pbsim_dir}")
    subreads = work / "subreads.bam"
    consensus, report = work / "ccs.fastq.gz", work / "ccs_report.txt"
    _merge_bams(bams, subreads, work)
    run_program(
        "ccs",
        [
            "--min-rq",
            str(HIFI_MIN_RQ),
            "--num-threads",
            str(CONSENSUS_THREADS),
            "--report-file",
            str(report),
            str(subreads),
            str(consensus),
        ],
        log=work / "ccs.log",
    )
    logger.info("ccs report:\n%s", report.read_text(encoding="utf-8"))
    return consensus


def read_hifi_output(
    prefix: Path,
    haplotypes: Sequence[tuple[int, Haplotype]],
    consensus: Path,
    raw_fastq: Path,
) -> PairTruth:
    """Write the consensus reads to ``raw_fastq`` and lift their template intervals.

    ``ccs`` names a read ``S<N>/<zmw>/ccs``: ZMW ``zmw`` of the N-th haplotype.
    PBSIM3 wrote the passes of that ZMW as ``S<N>/<zmw>/0``, ``/1`` and so on to
    ``<prefix>_<NNNN>.maf.gz``, all with the same template interval and strand,
    and the consensus keeps the strand of its passes. The reads are named
    ``r<N>`` in the order of haplotype and ZMW, so the output does not depend on
    the order in which ``ccs`` finished them. A ZMW that ``ccs`` dropped has no read.

    Raises:
        ValueError: A read name is not one of ``ccs``, a read has no template in
            the MAF files, or the FASTQ holds no read.
    """
    templates = read_pass_zero_templates(prefix, len(haplotypes))
    reads = sorted(read_consensus(consensus))
    if not reads:
        raise ValueError(f"{consensus} holds no consensus reads")
    placed: list[PlacedRead] = []
    with raw_fastq.open("w", encoding="ascii") as raw:
        for number, read in enumerate(reads, start=1):
            template = templates.get((read.haplotype, read.zmw))
            if template is None:
                name = f"{PBSIM_ID_PREFIX}{read.haplotype + 1}/{read.zmw}/ccs"
                raise ValueError(f"{consensus}: read {name} has no template in the MAF")
            raw.write(f"@{READ_PREFIX}{number}\n{read.sequence}\n+\n{read.quality}\n")
            placed.append(PlacedRead(read.haplotype, template))
    return lift_reads(placed, haplotypes)


def read_pass_zero_templates(
    prefix: Path, n_haplotypes: int
) -> dict[tuple[int, int], MafRead]:
    """Return the template interval of each ZMW, from the MAF block of its pass 0.

    Keys are (haplotype from 0, ZMW). A haplotype without a MAF file had no read.

    Raises:
        ValueError: A read name is not ``S<N>/<zmw>/<pass>`` with N the number of
            the file.
    """
    templates: dict[tuple[int, int], MafRead] = {}
    for index in range(1, n_haplotypes + 1):
        maf = prefix.with_name(f"{prefix.name}_{index:04d}.maf.gz")
        if not maf.exists():
            continue
        with gzip.open(maf, "rt", encoding="ascii") as blocks:
            for alignment in parse_maf(blocks):
                match = _PASS_NAME.fullmatch(alignment.name)
                if match is None or int(match.group(1)) != index:
                    raise ValueError(f"{maf}: unexpected read name {alignment.name!r}")
                if int(match.group(3)) == 0:
                    templates[(index - 1, int(match.group(2)))] = alignment
    return templates


def read_consensus(path: Path) -> Iterator[ConsensusRead]:
    """Yield the reads of a ``ccs`` FASTQ.

    Raises:
        ValueError: A read name is not ``S<N>/<zmw>/ccs``.
    """
    with gzip.open(path, "rt", encoding="ascii") as handle:
        for record in iter(lambda: list(islice(handle, FASTQ_LINES_PER_RECORD)), []):
            name = record[0][1:].split()[0]
            match = _CCS_NAME.fullmatch(name)
            if match is None:
                raise ValueError(f"{path}: unexpected consensus read name {name!r}")
            yield ConsensusRead(
                int(match.group(1)) - 1,
                int(match.group(2)),
                record[1].strip(),
                record[3].strip(),
            )


def copy_reads_with_alignments(
    fastq: Path, maf: Path, raw: TextIO, n_before: int
) -> list[MafRead]:
    """Append the reads of one PBSIM3 sequence to ``raw``; return their alignments.

    Read ``j`` of the sequence is written as ``r<n_before + j>``.

    Raises:
        ValueError: The FASTQ and the MAF name different reads or a different
            number of reads.
    """
    alignments: list[MafRead] = []
    with (
        gzip.open(fastq, "rt", encoding="ascii") as reads,
        gzip.open(maf, "rt", encoding="ascii") as blocks,
    ):
        records = iter(lambda: list(islice(reads, FASTQ_LINES_PER_RECORD)), [])
        pairs = zip_longest(records, parse_maf(blocks))
        for number, (record, alignment) in enumerate(pairs, start=n_before + 1):
            if record is None or alignment is None:
                raise ValueError(
                    f"{fastq}: FASTQ and MAF hold different numbers of reads"
                )
            name = record[0][1:].split()[0]
            if name != alignment.name:
                raise ValueError(
                    f"{fastq}: FASTQ read {name} is not MAF read {alignment.name}"
                )
            raw.write(f"@{READ_PREFIX}{number}\n{record[1]}+\n{record[3]}")
            alignments.append(alignment)
    return alignments


if __name__ == "__main__":
    sys.exit(main())
