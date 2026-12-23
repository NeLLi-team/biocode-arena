#!/usr/bin/env python3
"""Build the variantcalling datasets from the verified downloads.

Step 2 of `nbb fetch variantcalling --rebuild`, after 01_fetch.py:

    python benches/variantcalling/workflow/02_prepare.py

Reads the pinned file names from bench.toml (never written) and builds, under
$NBB_DATA (default <repo>/data):

    processed/variantcalling/<dataset>/reads.bam  reads.bam.bai   what a tool sees
                                       ref.fa     ref.fa.fai
    processed/variantcalling/dev/mini/ ...                         the dev kit
    private/variantcalling/<dataset>/truth.vcf.gz  .tbi  confident.bed
    private/variantcalling/dev/mini/   ...
    private/variantcalling/prepared.json   SHA-256 of every prepared file
    private/variantcalling/read-name.key   secret of the opaque read names

The datasets are chr20 of Genome in a Bottle samples, scored against the GIAB
truth sets. Core 3x3 Latin square (GIAB HG001/HG002/HG005 x Illumina/HiFi/ONT,
standardized to ~30x non-duplicate depth over full confident regions, NIST
v4.2.1 truth; HG002 excludes the 1 Mb dev window):

    chr20-illumina-hg001-easy     HG001 Illumina ~30x, v4.2.1 minus difficult
    chr20-illumina-hg002-medium   HG002 Illumina ~30x, v4.2.1 full confident
    chr20-illumina-hg005-hard     HG005 Illumina ~30x, v4.2.1 difficult only
    chr20-hifi-hg001-medium       HG001 HiFi Sequel II ~30x, v4.2.1 full
    chr20-hifi-hg002-hard         HG002 HiFi Sequel II ~30x, v4.2.1 difficult
    chr20-hifi-hg005-easy         HG005 HiFi Sequel II ~30x, v4.2.1 easy
    chr20-ont-hg001-hard          HG001 ONT R10.4.1 SUP ~30x, v4.2.1 difficult
    chr20-ont-hg002-easy          HG002 ONT R10.4.1 SUP ~30x, v4.2.1 easy
    chr20-ont-hg005-medium        HG005 ONT R10.4.1 SUP ~30x, v4.2.1 full

Diagnostics include full-confident rescore views of the six Easy/Hard cases
(hardlinking their parent BAMs when present), HG002 v5.0q draft-truth
comparisons on the three HG002 cases, three deterministic 10x subsamples of
HG002 Illumina in difficult regions, the retired 7-dataset legacy panel, and
dev/mini (HG002 chr20:10,000,000-11,000,000 against v4.2.1).

A tool never sees a sample name. Each BAM is rewritten read by read: @PG lines
go, the source @RG lines become one @RG with ID rg1, SM S1 and the PL of the
dataset's reads (ILLUMINA, PACBIO or ONT; a BAM without an @RG gets one), the RG
and PG tags of every read follow (every read ends up in rg1), and every read name
becomes a keyed digest of itself (BLAKE2b, 16 hex digits), so the instrument, run
and flowcell fields of the source names cannot lead to the public BAM; both mates
of a pair keep one shared name. The PL is the platform signal of the tools:
PL:PACBIO or PL:ONT marks long reads, anything else short Illumina reads. The key
is 32 bytes. Operator builds (NBB_RECIPE_KEY_DIR unset) create the key at
private/variantcalling/read-name.key with mode 0600. Only holders of that key
can reproduce the names. Public rebuilds use a deterministic public key.
The BAM bytes differ from the download, so prepared.json holds
the SHA-256 of the prepared files. The reference is chr20
of the GRCh38 no-alt analysis set with a bare ">chr20" header. A finished BAM is
kept on a rerun only when prepared.json records, for that dataset, the SHA-256
fingerprint of the current read-name key (never the key); a BAM that was written
under another key, under no key or under an older version of this script is
rewritten on its own, and so is the dev slice that is cut from the hard BAM.

    python benches/variantcalling/workflow/02_prepare.py --datasets chr20-hifi

builds only the named datasets and leaves every other dataset, the dev kit and
the rest of prepared.json as they are; without --datasets every dataset and the
dev kit are built.
"""

import argparse
import gzip
import hashlib
import json
import logging
import os
import re
import secrets
import shutil
import subprocess
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

import tomllib

logger = logging.getLogger(__name__)

HERE = Path(__file__).resolve()
BENCH_DIR = HERE.parents[1]
ROOT = HERE.parents[3]
DATA = Path(os.environ.get("NBB_DATA") or ROOT / "data")
RAW = DATA / "raw" / "downloads"
PROCESSED = DATA / "processed" / "variantcalling"
PRIVATE = DATA / "private" / "variantcalling"
WORK = DATA / "tmp" / "variantcalling"
ENV_BIN = ROOT / ".pixi" / "envs" / "variantcalling" / "bin"

CONTIG = "chr20"
CONTIG_LENGTH = 64_444_167
REFERENCE_GZ = "GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz"
DEV_REGION = "chr20:10000000-11000000"  # samtools: 1-based, inclusive
DEV_WINDOW_BED = "chr20\t9999999\t11000000\n"  # the same window, BED
ILLUMINA = "ILLUMINA"
SAMPLE_NAME = re.compile(r"HG00\d")
BASE_COLUMNS = (9, 10)  # SEQ and QUAL of a SAM read, 0-based
STRIPPED_TAG_PREFIXES = frozenset(
    {
        "PG:",
        "RG:",
        "HP:",
        "PS:",
        "PC:",
        "MI:",
        "MM:",
        "ML:",
        "Mm:",
        "Ml:",
        "MN:",
        "fn:",
        "pi:",
        "st:",
    }
)
READ_NAME_KEY_FILE = "read-name.key"
FINGERPRINT_KEY = "read_name_key_sha256"
READ_NAME_KEY_BYTES = 32  # BLAKE2b takes keys of up to 64 bytes
READ_NAME_DIGEST_BYTES = 8  # 16 hex digits
KEPT_HEADER_PREFIXES = (
    "##fileformat",
    "##FILTER",
    "##FORMAT=<ID=GT,",
    f"##contig=<ID={CONTIG},",
)
DEV_DATASET = "dev/mini"
DATASET_FILES = ("reads.bam", "reads.bam.bai", "ref.fa", "ref.fa.fai")
TRUTH_FILES = ("truth.vcf.gz", "truth.vcf.gz.tbi", "confident.bed")
EASY_STRATUM = "GRCh38_notinalllowmapandsegdupregions.bed.gz"
DIFFICULT_STRATUM = "GRCh38_alldifficultregions.bed.gz"
V421 = "_GRCh38_1_22_v4.2.1_benchmark"
V50_VCF = "HG002_GRCh38_v5.0q_smvar.vcf.gz"
V50_BED = "HG002_GRCh38_v5.0q_smvar.benchmark.bed"
BAM = "{}.novaseq.pcr-free.35x.dedup.grch38_no_alt.chr20.bam"
HIFI_BAM = "HG003.SPRQ.pacbio.GRCh38.nov2024.chr20.bam"
ONT_BAM = "HG003_UL_R1041_Guppy6_sup_2_GRCh38.pass.chr20.bam"
ILLUMINA_30X_BAM = "{}.novaseq.pcr-free.30x.dedup.grch38.bam#chr20"
H1_BAM = "HG001.GRCh38.haplotagged.bam#chr20"
H2_BAM = "HG002.SequelII.merged_15kb_20kb.pbmm2.GRCh38.haplotag.10x.bam#chr20"
H3_BAM = "HG005.GRCh38.haplotagged.bam#chr20"
O1_BAM = "calls.sorted.bam#chr20-HG001-PAW79146"
O2_BAM = "calls.sorted.bam#chr20-HG002-PAW71238"
O3_BAM = "calls.sorted.bam#chr20-HG005-PAW88001"


@dataclass(frozen=True, slots=True)
class Tier:
    """The source files and scoring rule of one dataset.

    subsample is the SEED.FRACTION argument of samtools view -s, applied to the
    source reads; None keeps every read. stratum_mode selects whether stratum
    is intersected with (Hard/legacy Easy) or subtracted from (Easy) the truth
    BED. bam_from hardlinks reads.bam (+ .bai) from an already-prepared parent
    dataset so rescore diagnostics do not duplicate BAM bytes.
    """

    dataset: str
    bam: str
    truth_vcf: str
    truth_bed: str
    stratum: str | None = None
    stratum_mode: Literal["intersect", "subtract"] = "intersect"
    drops_dev_window: bool = False
    platform: str = ILLUMINA
    subsample: str | None = None
    bam_from: str | None = None


TIERS = (
    # Core 9-dataset Latin square (GIAB HG001/HG002/HG005 x Illumina/HiFi/ONT, ~30x).
    Tier(
        "chr20-illumina-hg001-easy",
        ILLUMINA_30X_BAM.format("HG001"),
        f"HG001{V421}.vcf.gz",
        f"HG001{V421}.bed",
        stratum=DIFFICULT_STRATUM,
        stratum_mode="subtract",
        subsample="42.9109",
    ),
    Tier(
        "chr20-illumina-hg002-medium",
        ILLUMINA_30X_BAM.format("HG002"),
        f"HG002{V421}.vcf.gz",
        f"HG002{V421}_noinconsistent.bed",
        drops_dev_window=True,
        subsample="42.9031",
    ),
    Tier(
        "chr20-illumina-hg005-hard",
        ILLUMINA_30X_BAM.format("HG005"),
        f"HG005{V421}.vcf.gz",
        f"HG005{V421}.bed",
        stratum=DIFFICULT_STRATUM,
        stratum_mode="intersect",
        subsample="42.8998",
    ),
    Tier(
        "chr20-hifi-hg001-medium",
        H1_BAM,
        f"HG001{V421}.vcf.gz",
        f"HG001{V421}.bed",
        platform="PACBIO",
        subsample="42.4188",
    ),
    Tier(
        "chr20-hifi-hg002-hard",
        H2_BAM,
        f"HG002{V421}.vcf.gz",
        f"HG002{V421}_noinconsistent.bed",
        stratum=DIFFICULT_STRATUM,
        stratum_mode="intersect",
        drops_dev_window=True,
        platform="PACBIO",
        subsample="42.5547",
    ),
    Tier(
        "chr20-hifi-hg005-easy",
        H3_BAM,
        f"HG005{V421}.vcf.gz",
        f"HG005{V421}.bed",
        stratum=DIFFICULT_STRATUM,
        stratum_mode="subtract",
        platform="PACBIO",
        subsample="42.6053",
    ),
    Tier(
        "chr20-ont-hg001-hard",
        O1_BAM,
        f"HG001{V421}.vcf.gz",
        f"HG001{V421}.bed",
        stratum=DIFFICULT_STRATUM,
        stratum_mode="intersect",
        platform="ONT",
        subsample="42.9390",
    ),
    Tier(
        "chr20-ont-hg002-easy",
        O2_BAM,
        f"HG002{V421}.vcf.gz",
        f"HG002{V421}_noinconsistent.bed",
        stratum=DIFFICULT_STRATUM,
        stratum_mode="subtract",
        drops_dev_window=True,
        platform="ONT",
        subsample="42.6654",
    ),
    Tier(
        "chr20-ont-hg005-medium",
        O3_BAM,
        f"HG005{V421}.vcf.gz",
        f"HG005{V421}.bed",
        platform="ONT",
    ),
    # Diagnostic full-confident rescore views for the six Easy/Hard core cases.
    Tier(
        "chr20-illumina-hg001-full",
        ILLUMINA_30X_BAM.format("HG001"),
        f"HG001{V421}.vcf.gz",
        f"HG001{V421}.bed",
        subsample="42.9109",
        bam_from="chr20-illumina-hg001-easy",
    ),
    Tier(
        "chr20-illumina-hg005-full",
        ILLUMINA_30X_BAM.format("HG005"),
        f"HG005{V421}.vcf.gz",
        f"HG005{V421}.bed",
        subsample="42.8998",
        bam_from="chr20-illumina-hg005-hard",
    ),
    Tier(
        "chr20-hifi-hg002-full",
        H2_BAM,
        f"HG002{V421}.vcf.gz",
        f"HG002{V421}_noinconsistent.bed",
        drops_dev_window=True,
        platform="PACBIO",
        subsample="42.5547",
        bam_from="chr20-hifi-hg002-hard",
    ),
    Tier(
        "chr20-hifi-hg005-full",
        H3_BAM,
        f"HG005{V421}.vcf.gz",
        f"HG005{V421}.bed",
        platform="PACBIO",
        subsample="42.6053",
        bam_from="chr20-hifi-hg005-easy",
    ),
    Tier(
        "chr20-ont-hg001-full",
        O1_BAM,
        f"HG001{V421}.vcf.gz",
        f"HG001{V421}.bed",
        platform="ONT",
        subsample="42.9390",
        bam_from="chr20-ont-hg001-hard",
    ),
    Tier(
        "chr20-ont-hg002-full",
        O2_BAM,
        f"HG002{V421}.vcf.gz",
        f"HG002{V421}_noinconsistent.bed",
        drops_dev_window=True,
        platform="ONT",
        subsample="42.6654",
        bam_from="chr20-ont-hg002-easy",
    ),
    # Diagnostic HG002 GIAB v5.0q draft-truth comparisons on the three HG002 core cases.
    Tier(
        "chr20-illumina-hg002-v50q",
        ILLUMINA_30X_BAM.format("HG002"),
        V50_VCF,
        V50_BED,
        drops_dev_window=True,
        subsample="42.9031",
        bam_from="chr20-illumina-hg002-medium",
    ),
    Tier(
        "chr20-hifi-hg002-v50q",
        H2_BAM,
        V50_VCF,
        V50_BED,
        stratum=DIFFICULT_STRATUM,
        stratum_mode="intersect",
        drops_dev_window=True,
        platform="PACBIO",
        subsample="42.5547",
        bam_from="chr20-hifi-hg002-hard",
    ),
    Tier(
        "chr20-ont-hg002-v50q",
        O2_BAM,
        V50_VCF,
        V50_BED,
        stratum=DIFFICULT_STRATUM,
        stratum_mode="subtract",
        drops_dev_window=True,
        platform="ONT",
        subsample="42.6654",
        bam_from="chr20-ont-hg002-easy",
    ),
    # Diagnostic 3x deterministic 10x subsamples of HG002 Illumina in difficult regions.
    Tier(
        "chr20-illumina-hg002-10x-s1",
        ILLUMINA_30X_BAM.format("HG002"),
        f"HG002{V421}.vcf.gz",
        f"HG002{V421}_noinconsistent.bed",
        stratum=DIFFICULT_STRATUM,
        stratum_mode="intersect",
        drops_dev_window=True,
        subsample="42.3010",
    ),
    Tier(
        "chr20-illumina-hg002-10x-s2",
        ILLUMINA_30X_BAM.format("HG002"),
        f"HG002{V421}.vcf.gz",
        f"HG002{V421}_noinconsistent.bed",
        stratum=DIFFICULT_STRATUM,
        stratum_mode="intersect",
        drops_dev_window=True,
        subsample="43.3010",
    ),
    Tier(
        "chr20-illumina-hg002-10x-s3",
        ILLUMINA_30X_BAM.format("HG002"),
        f"HG002{V421}.vcf.gz",
        f"HG002{V421}_noinconsistent.bed",
        stratum=DIFFICULT_STRATUM,
        stratum_mode="intersect",
        drops_dev_window=True,
        subsample="44.3010",
    ),
    # Retired legacy 7-dataset panel (kept as diagnostic for provenance & rebuilds).
    Tier(
        "chr20-easy",
        BAM.format("HG003"),
        f"HG003{V421}.vcf.gz",
        f"HG003{V421}_noinconsistent.bed",
        stratum=EASY_STRATUM,
    ),
    Tier(
        "chr20-medium",
        BAM.format("HG004"),
        f"HG004{V421}.vcf.gz",
        f"HG004{V421}_noinconsistent.bed",
    ),
    Tier(
        "chr20-hard",
        BAM.format("HG002"),
        V50_VCF,
        V50_BED,
        drops_dev_window=True,
    ),
    Tier(
        "chr20-hifi",
        HIFI_BAM,
        f"HG003{V421}.vcf.gz",
        f"HG003{V421}_noinconsistent.bed",
        platform="PACBIO",
    ),
    Tier(
        "chr20-ont",
        ONT_BAM,
        f"HG003{V421}.vcf.gz",
        f"HG003{V421}_noinconsistent.bed",
        platform="ONT",
    ),
    Tier(
        "chr20-difficult",
        BAM.format("HG002"),
        V50_VCF,
        V50_BED,
        stratum=DIFFICULT_STRATUM,
        drops_dev_window=True,
    ),
    Tier(
        "chr20-difficult-10x",
        BAM.format("HG002"),
        V50_VCF,
        V50_BED,
        stratum=DIFFICULT_STRATUM,
        drops_dev_window=True,
        subsample="42.25",
    ),
)
DEV_TRUTH_VCF = f"HG002{V421}.vcf.gz"
DEV_TRUTH_BED = f"HG002{V421}_noinconsistent.bed"


def main(argv: Sequence[str] | None = None) -> int:
    """Build the reference, the tiers and, for a full build, the dev kit."""
    args = parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    tiers = select_tiers(args.datasets)
    check_downloads(tiers)
    WORK.mkdir(parents=True, exist_ok=True)
    reference = build_reference()
    key = read_name_key(Path(os.environ.get("NBB_RECIPE_KEY_DIR") or PRIVATE))
    names = [tier.dataset for tier in tiers]
    for tier in tiers:
        build_tier(tier, reference, key)
    if args.datasets is None or DEV_DATASET in args.datasets:
        build_dev(reference)
        names.append(DEV_DATASET)
    check_processed_tree(names)
    write_manifest(key, names)
    return 0


def parse_args(argv: Sequence[str] | None) -> argparse.Namespace:
    """Read the command line; --datasets limits the build to the named datasets."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--datasets",
        nargs="+",
        choices=[DEV_DATASET, *(tier.dataset for tier in TIERS)],
        help="build selected datasets and prerequisites (default: all)",
    )
    return parser.parse_args(argv)


def select_tiers(names: Sequence[str] | None) -> tuple[Tier, ...]:
    """Return the tiers called names, in tier order; every tier when names is None."""
    if names is None:
        return TIERS
    selected = set(names)
    if DEV_DATASET in selected:
        selected.add("chr20-hard")  # The dev window is cut from its sanitized BAM.
    return tuple(tier for tier in TIERS if tier.dataset in selected)


def check_downloads(tiers: Sequence[Tier]) -> None:
    """Require every file that the tiers pin in raw/downloads at its pinned size.

    Raises:
        FileNotFoundError: A pinned file is missing or has the wrong size.
    """
    with (BENCH_DIR / "bench.toml").open("rb") as handle:
        datasets = tomllib.load(handle)["datasets"]
    for tier in tiers:
        dataset = datasets[tier.dataset]
        for url, size_bytes in zip(
            dataset["source_urls"], dataset["source_bytes"], strict=True
        ):
            path = RAW / url.rsplit("/", 1)[-1]
            if not path.is_file() or path.stat().st_size != size_bytes:
                raise FileNotFoundError(f"{path} is missing or not {size_bytes} bytes")


def build_reference() -> Path:
    """Cut chr20 out of the analysis set and index it; return the FASTA."""
    target = WORK / "chr20.fa"
    with (
        gzip.open(RAW / REFERENCE_GZ, "rt", encoding="ascii") as source,
        target.open("w", encoding="ascii") as sink,
    ):
        in_contig = False
        for line in source:
            if line.startswith(">"):
                if in_contig:
                    break
                in_contig = line[1:].split()[0] == CONTIG
                if in_contig:
                    sink.write(f">{CONTIG}\n")
            elif in_contig:
                sink.write(line)
    run_tool("samtools", "faidx", target)
    fields = (WORK / "chr20.fa.fai").read_text(encoding="ascii").split("\t")
    if fields[:2] != [CONTIG, str(CONTIG_LENGTH)]:
        raise ValueError(f"unexpected reference index line: {fields[:2]}")
    return target


def build_tier(tier: Tier, reference: Path, key: bytes) -> None:
    """Build the tool inputs and the truth of one dataset."""
    logger.info("building %s", tier.dataset)
    dataset_dir = PROCESSED / tier.dataset
    private_dir = PRIVATE / tier.dataset
    dataset_dir.mkdir(parents=True, exist_ok=True)
    private_dir.mkdir(parents=True, exist_ok=True)
    install_reference(reference, dataset_dir)
    if tier.bam_from is not None and bam_is_current(
        tier.bam_from, PROCESSED / tier.bam_from, key
    ):
        link_bam(PROCESSED / tier.bam_from, tier.dataset, dataset_dir, key)
    else:
        ensure_bam(
            RAW / tier.bam,
            tier.dataset,
            dataset_dir,
            key,
            platform=tier.platform,
            subsample=tier.subsample,
        )
    write_truth_vcf(RAW / tier.truth_vcf, CONTIG, private_dir)
    regions = chr20_regions(RAW / tier.truth_bed)
    if tier.stratum is not None:
        mask = chr20_regions(RAW / tier.stratum)
        regions = (
            subtract(regions, mask)
            if tier.stratum_mode == "subtract"
            else intersect(regions, mask)
        )
    if tier.drops_dev_window:
        regions = subtract(regions, DEV_WINDOW_BED)
    (private_dir / "confident.bed").write_text(regions, encoding="ascii")


def build_dev(reference: Path) -> None:
    """Cut the dev slice out of the hard tier's BAM and pair it with v4.2.1."""
    logger.info("building dev/mini")
    dataset_dir = PROCESSED / DEV_DATASET
    private_dir = PRIVATE / DEV_DATASET
    dataset_dir.mkdir(parents=True, exist_ok=True)
    private_dir.mkdir(parents=True, exist_ok=True)
    install_reference(reference, dataset_dir)
    bam = dataset_dir / "reads.bam"
    run_tool(
        "samtools", "view", "-b", "--no-PG", "-o", bam,
        PROCESSED / "chr20-hard" / "reads.bam", DEV_REGION,
    )  # fmt: skip
    run_tool("samtools", "index", bam)
    write_truth_vcf(RAW / DEV_TRUTH_VCF, DEV_REGION, private_dir)
    regions = intersect(chr20_regions(RAW / DEV_TRUTH_BED), DEV_WINDOW_BED)
    (private_dir / "confident.bed").write_text(regions, encoding="ascii")


def install_reference(reference: Path, dataset_dir: Path) -> None:
    """Copy the FASTA and its index next to the reads."""
    shutil.copyfile(reference, dataset_dir / "ref.fa")
    shutil.copyfile(reference.with_name("chr20.fa.fai"), dataset_dir / "ref.fa.fai")


def link_bam(parent_dir: Path, dataset: str, dataset_dir: Path, key: bytes) -> None:
    """Hardlink a parent dataset's prepared BAM and index (copy fallback)."""
    if (
        bam_is_current(dataset, dataset_dir, key)
        and (dataset_dir / "reads.bam").stat().st_ino
        == (parent_dir / "reads.bam").stat().st_ino
    ):
        logger.info("%s: BAM hardlink kept under current read-name key", dataset)
        return
    forget_key_fingerprint(dataset)
    for name in ("reads.bam", "reads.bam.bai"):
        src = parent_dir / name
        dst = dataset_dir / name
        dst.unlink(missing_ok=True)
        try:
            os.link(src, dst)
        except OSError:
            shutil.copyfile(src, dst)
    record_key_fingerprint(dataset, key)


def ensure_bam(
    source: Path,
    dataset: str,
    dataset_dir: Path,
    key: bytes,
    *,
    platform: str = ILLUMINA,
    subsample: str | None = None,
) -> None:
    """Sanitize the BAM of a dataset unless the one in place was written under key.

    A kept BAM must have names made with the current key: the index alone does not
    say so, because an earlier version of this script used another key.
    """
    if bam_is_current(dataset, dataset_dir, key):
        logger.info("%s: BAM kept, written under the current read-name key", dataset)
        return
    forget_key_fingerprint(dataset)
    install_bam(
        source,
        dataset_dir,
        key,
        platform=platform,
        subsample=subsample,
    )
    record_key_fingerprint(dataset, key)


def key_fingerprint(key: bytes) -> str:
    """Return the SHA-256 of the key; it tells keys apart and cannot give one back."""
    return hashlib.sha256(key).hexdigest()


def bam_is_current(dataset: str, dataset_dir: Path, key: bytes) -> bool:
    """Say whether dataset_dir holds a BAM and index written under key."""
    names = ("reads.bam", "reads.bam.bai")
    if not all((dataset_dir / name).is_file() for name in names):
        return False
    entry = load_manifest().get("datasets", {}).get(dataset, {})
    return entry.get(FINGERPRINT_KEY) == key_fingerprint(key)


def record_key_fingerprint(dataset: str, key: bytes) -> None:
    """Record in prepared.json that the BAM of dataset was written under key."""
    manifest = load_manifest()
    entry = manifest.setdefault("datasets", {}).setdefault(dataset, {})
    entry[FINGERPRINT_KEY] = key_fingerprint(key)
    save_manifest(manifest)


def forget_key_fingerprint(dataset: str) -> None:
    """Remove the recorded key fingerprint of dataset before its BAM is replaced.

    The BAM and its index are replaced one after the other. An interruption between
    the two must not leave a new BAM beside an old index under a fingerprint that
    still matches, so the fingerprint goes first and comes back after both files.
    """
    manifest = load_manifest()
    entry = manifest.get("datasets", {}).get(dataset, {})
    if entry.pop(FINGERPRINT_KEY, None) is not None:
        save_manifest(manifest)


def load_manifest() -> dict:
    """Return prepared.json; an empty manifest when it is missing or unreadable.

    An earlier version wrote the file in place, so a stopped run can leave it
    truncated. An empty manifest records no fingerprint, so every BAM is rewritten
    and the next save replaces the broken file.
    """
    path = PRIVATE / "prepared.json"
    if not path.is_file():
        return {}
    try:
        manifest = json.loads(path.read_text(encoding="utf-8"))
    except ValueError as error:  # JSONDecodeError and UnicodeDecodeError
        return unreadable_manifest(str(error))
    if not isinstance(manifest, dict):
        return unreadable_manifest("it is not a JSON object")
    return manifest


def unreadable_manifest(reason: str) -> dict:
    """Warn on stderr that prepared.json cannot be used and return an empty manifest."""
    logger.warning(
        "prepared.json is unreadable (%s); treating it as empty, rewriting every BAM",
        reason,
    )
    return {}


def save_manifest(manifest: dict) -> None:
    """Write prepared.json through a temporary file, so an interrupt keeps it whole."""
    PRIVATE.mkdir(parents=True, exist_ok=True)
    path = PRIVATE / "prepared.json"
    staged = path.with_name(path.name + ".tmp")
    staged.write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    staged.replace(path)


def install_bam(
    source: Path,
    dataset_dir: Path,
    key: bytes,
    *,
    platform: str = ILLUMINA,
    subsample: str | None = None,
) -> None:
    """Sanitize a downloaded BAM into dataset_dir and index it."""
    staged = WORK / f"{dataset_dir.name}.reads.bam"
    n_reads = sanitize_bam(
        source,
        staged,
        key,
        platform=platform,
        subsample=subsample,
    )
    run_tool("samtools", "index", staged)
    logger.info("%s: %d reads written", dataset_dir.name, n_reads)
    staged.replace(dataset_dir / "reads.bam")
    staged.with_name(staged.name + ".bai").replace(dataset_dir / "reads.bam.bai")


def sanitize_bam(
    source: Path,
    target: Path,
    key: bytes,
    *,
    platform: str = ILLUMINA,
    subsample: str | None = None,
) -> int:
    """Rewrite a BAM without sample names, phasing/modbase tags, or program lines.

    The source @RG lines go. One neutral @RG for the platform (PL) comes after the
    last header line, so a BAM with several read groups, or with none, ends up
    with exactly one. All source @SQ lines are preserved so mate-reference fields
    remain valid against chr20-only references. With subsample (SEED.FRACTION, as
    samtools view -s reads it) only that fraction of the read names is kept, both
    mates of a pair or neither, chosen from the source names so that the private
    key plays no part.

    Raises:
        ValueError: A sample name survives in an output line.
        RuntimeError: samtools fails on either side of the pipe.
    """
    sampling = ["-s", subsample] if subsample else []
    reader = subprocess.Popen(
        [tool("samtools"), "view", "-h", "--no-PG", "-@", "4", *sampling, str(source)],
        stdout=subprocess.PIPE,
        text=True,
        encoding="ascii",
    )
    writer = subprocess.Popen(
        [tool("samtools"), "view", "-b", "--no-PG", "-@", "8", "-o", str(target), "-"],
        stdin=subprocess.PIPE,
        text=True,
        encoding="ascii",
    )
    assert reader.stdout is not None  # both pipes are requested above
    assert writer.stdin is not None  # both pipes are requested above
    n_reads = 0
    in_header = True
    for line in reader.stdout:
        if in_header and not line.startswith("@"):
            writer.stdin.write(read_group_line(platform))
            in_header = False
        clean = clean_line(line, key)
        if not clean:
            continue
        if leaks_sample_name(clean):
            raise ValueError(f"sample name left in {clean[:200]!r}")
        writer.stdin.write(clean)
        n_reads += not line.startswith("@")
    writer.stdin.close()
    if reader.wait() != 0 or writer.wait() != 0:
        raise RuntimeError(f"samtools failed while rewriting {source.name}")
    return n_reads


def clean_line(line: str, key: bytes) -> str:
    """Rewrite one SAM line for publication.

    A header line loses its program and read group records (sanitize_bam adds the
    neutral read group back). A read line gets an opaque name, drops PG, phasing
    (HP/PS/PC/MI), modified-base (MM/ML/Mm/Ml/MN) and Dorado provenance
    (fn/pi/st) tags, and joins read group rg1.
    """
    if line.startswith(("@PG", "@RG")):
        return ""
    if line.startswith("@"):
        return line
    cols = line.rstrip("\n").split("\t")
    qname = opaque_name(cols[0], key)
    tags: list[str] = []
    has_rg = False
    for tag in cols[11:]:
        prefix = tag[:3]
        if prefix == "RG:":
            if not has_rg:
                tags.append("RG:Z:rg1")
                has_rg = True
            continue
        if prefix in STRIPPED_TAG_PREFIXES:
            continue
        tags.append(tag)
    if not has_rg:
        tags.append("RG:Z:rg1")
    return "\t".join([qname, *cols[1:11], *tags]) + "\n"


def leaks_sample_name(line: str) -> bool:
    """Say whether a SAM line names a sample.

    The bases and base qualities of a read are not searched: the quality alphabet
    of nanopore reads is wide, and a run such as HG0003 turns up there by chance.
    """
    if line.startswith("@"):
        return SAMPLE_NAME.search(line) is not None
    fields = line.split("\t")
    searched = [field for i, field in enumerate(fields) if i not in BASE_COLUMNS]
    return SAMPLE_NAME.search("\t".join(searched)) is not None


def read_group_line(platform: str) -> str:
    """Return the one neutral @RG line, with PL set to the platform of the reads."""
    return f"@RG\tID:rg1\tPL:{platform}\tLB:lib1\tSM:S1\n"


def opaque_name(qname: str, key: bytes) -> str:
    """Return the keyed BLAKE2b digest of a read name as 16 hex digits.

    The digest depends on the name and the key alone, so both mates of a pair get
    the same opaque name and no counter or sort order is needed.
    """
    digest = hashlib.blake2b(
        qname.encode("ascii"), digest_size=READ_NAME_DIGEST_BYTES, key=key
    )
    return digest.hexdigest()


def read_name_key(private_dir: Path) -> bytes:
    """Return the secret key of the opaque read names; create it on first use.

    The key is 32 bytes from secrets.token_bytes in private_dir/read-name.key,
    mode 0600. It is written to a private temporary file and linked into place,
    which fails when another writer got there first, so two writers cannot race
    and a reader never sees a half-written key.

    Raises:
        ValueError: The key file does not hold exactly 32 bytes.
    """
    private_dir.mkdir(parents=True, exist_ok=True)
    path = private_dir / READ_NAME_KEY_FILE
    if not path.exists():
        staged = path.with_name(f"{path.name}.{secrets.token_hex(4)}.tmp")
        descriptor = os.open(staged, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
        with os.fdopen(descriptor, "wb") as handle:
            handle.write(secrets.token_bytes(READ_NAME_KEY_BYTES))
        try:
            os.link(staged, path)
        except FileExistsError:
            logger.info("another writer created %s first", path)
        finally:
            staged.unlink()
    key = path.read_bytes()
    if len(key) != READ_NAME_KEY_BYTES:
        raise ValueError(f"{path} holds {len(key)} bytes, want {READ_NAME_KEY_BYTES}")
    return key


def write_truth_vcf(source: Path, region: str, private_dir: Path) -> None:
    """Write the truth records of one region as an anonymous, indexed VCF."""
    records = run_tool("bcftools", "view", "--no-version", "-t", region, source)
    target = private_dir / "truth.vcf"
    target.write_text(anonymize_truth(records), encoding="ascii")
    run_tool("bgzip", "-f", target)
    run_tool("tabix", "-f", "-p", "vcf", private_dir / "truth.vcf.gz")


def anonymize_truth(vcf_text: str) -> str:
    """Keep contig, FILTER and GT only, and name the sample S1.

    The dev kit shows its truth to the tool developer. The source headers and
    INFO fields name the sample, the sequencing platforms and the callsets.
    """
    lines = []
    for line in vcf_text.splitlines():
        if line.startswith("##"):
            if line.startswith(KEPT_HEADER_PREFIXES):
                lines.append(line)
        elif line.startswith("#"):
            lines.append("\t".join([*line.split("\t")[:9], "S1"]))
        else:
            fields = line.split("\t")
            lines.append("\t".join([*fields[:7], ".", "GT", fields[9].split(":")[0]]))
    return "\n".join(lines) + "\n"


def chr20_regions(bed: Path) -> str:
    """Return the chr20 lines of a plain or gzipped BED."""
    opener = gzip.open if bed.suffix == ".gz" else open
    with opener(bed, "rt", encoding="ascii") as handle:
        return "".join(line for line in handle if line.split("\t", 1)[0] == CONTIG)


def intersect(regions: str, other: str) -> str:
    """Return the sorted, merged intersection of two BED texts."""
    return merged(bedtools("intersect", regions, other))


def subtract(regions: str, other: str) -> str:
    """Return regions without the intervals of other, sorted."""
    return bedtools("subtract", regions, other)


def bedtools(verb: str, first: str, second: str) -> str:
    """Run a two-input bedtools verb on BED texts; return the sorted result.

    bedtools intersect does not emit its records in coordinate order.
    """
    first_path, second_path = WORK / "a.bed", WORK / "b.bed"
    first_path.write_text(first, encoding="ascii")
    second_path.write_text(second, encoding="ascii")
    out = run_tool("bedtools", verb, "-a", first_path, "-b", second_path)
    rows = sorted(
        (line.split("\t") for line in out.splitlines()),
        key=lambda fields: (int(fields[1]), int(fields[2])),
    )
    return "".join("\t".join(fields) + "\n" for fields in rows)


def merged(regions: str) -> str:
    """Merge touching and overlapping intervals of a sorted BED text."""
    path = WORK / "c.bed"
    path.write_text(regions, encoding="ascii")
    return run_tool("bedtools", "merge", "-i", path)


def check_processed_tree(datasets: Sequence[str]) -> None:
    """Require that tools see only reads and reference files in the datasets.

    Raises:
        ValueError: A dataset directory holds a file outside DATASET_FILES.
    """
    for directory in [PROCESSED / dataset for dataset in datasets]:
        names = sorted(path.name for path in directory.iterdir())
        if names != sorted(DATASET_FILES):
            raise ValueError(f"{directory} holds {names}, want {sorted(DATASET_FILES)}")


def write_manifest(key: bytes, datasets: Sequence[str]) -> None:
    """Record the sources, size and SHA-256 of every prepared file of datasets.

    The file is prepared.json under private/. The BAM bytes differ from the
    download because the rewrite changes them, so this hash is the check of
    record for the prepared files. Each dataset also holds the fingerprint of the
    read-name key its BAM was written under (see bam_is_current). The entries of
    datasets that are not named stay as they are.
    """
    manifest = load_manifest()
    tools = manifest.setdefault("tools", {})
    tools["samtools"] = run_tool("samtools", "--version").splitlines()[0]
    tools["bedtools"] = run_tool("bedtools", "--version").strip()
    tools["bcftools"] = run_tool("bcftools", "--version").splitlines()[0]
    entries = manifest.setdefault("datasets", {})
    for name in datasets:
        files = [PROCESSED / name / f for f in DATASET_FILES]
        files += [PRIVATE / name / f for f in TRUTH_FILES]
        entries[name] = {
            FINGERPRINT_KEY: key_fingerprint(key),
            "sources": source_names(name),
            "files": {str(path.relative_to(DATA)): describe(path) for path in files},
        }
        subsample = next((t.subsample for t in TIERS if t.dataset == name), None)
        if subsample:
            entries[name]["subsample"] = subsample
    save_manifest(manifest)


def source_names(dataset: str) -> list[str]:
    """Return the downloaded file names that a dataset is built from."""
    if dataset == DEV_DATASET:
        return [BAM.format("HG002"), DEV_TRUTH_VCF, DEV_TRUTH_BED]
    tier = next(tier for tier in TIERS if tier.dataset == dataset)
    stratum = [tier.stratum] if tier.stratum else []
    return [tier.bam, tier.truth_vcf, tier.truth_bed, *stratum]


def describe(path: Path) -> dict[str, int | str]:
    """Return the byte size and SHA-256 of a file."""
    with path.open("rb") as handle:
        digest = hashlib.file_digest(handle, "sha256").hexdigest()
    return {"bytes": path.stat().st_size, "sha256": digest}


def tool(name: str) -> str:
    """Return the path of a program in the variantcalling environment."""
    return str(ENV_BIN / name)


def run_tool(name: str, *args: str | Path) -> str:
    """Run an environment program and return its standard output.

    Raises:
        RuntimeError: The program exits nonzero; the message ends with its stderr.
    """
    done = subprocess.run(
        [tool(name), *map(str, args)],
        check=False,
        capture_output=True,
        text=True,
        encoding="ascii",
    )
    if done.returncode != 0:
        raise RuntimeError(f"{name} exited {done.returncode}: {done.stderr[-1500:]}")
    return done.stdout


if __name__ == "__main__":
    raise SystemExit(main())
