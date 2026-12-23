"""Variant-calling scorer against hand-computed cases on a 400 bp chr20.

The truth holds three SNPs (A50C het, G100T hom, G200T het) and one insertion
(C150CGG het). The "mixed" query reproduces the two het SNPs, calls G100T with
the wrong genotype, calls a false SNP at 250 and misses the insertion. By hand:

* SNP: truth 3, TP 2, FN 1, query 4, FP 2 (one of them a genotype error).
  precision 2/4, recall 2/3, F1 4/7.
* INDEL: truth 1, TP 0, FN 1, no calls, so every INDEL metric is 0.
* f1 = (4/7 + 0) / 2, pooled precision 2/4, pooled recall 2/4,
  gt_err_rate = 1 genotype FP / 2 truth TP, n_truth = 4.

The hap.py cases run the real scorer and skip when its pixi environment is not
installed.
"""

import importlib.util
import subprocess
from pathlib import Path

import pytest

BENCH_DIR = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("nbb_vc_score", BENCH_DIR / "score.py")
assert _spec is not None
assert _spec.loader is not None
score = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(score)

HAPPY_BIN = score.HAPPY_ENV / "bin"
needs_happy = pytest.mark.skipif(
    not (HAPPY_BIN / "hap.py").is_file(),
    reason="pixi environment variantcalling-happy is not installed",
)

REFERENCE = (
    "GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCGCTTAAGGGTTAAGTAAGTGT"
    "GATGCATACGCCTTTACTTGCTGTGTCCACCCCATCGGACTGGCATTTTTATTACACTCAGAAACAGAACTCGGGTAATT"
    "TTGACAGGTCACGCAGAGGCGCGCCCTCCTGAAGTGCGTGGACACTCGCTATGAATCTCTGATTTACCCACTCTGCCAAA"
    "CTCCAGCGCGGTCAGTTCCATCACCCTAAGTAACCGAATAATGCGTTCGCTCTATTGACTACGACGCGCTCATTCCCTTG"
    "TCGGAGAGTTATGGAACAAGGACGCTGTCTGAGACTAGAAGACAGATAGTGCACACGACCGGCGTCGGAGAAACTCTATT"
)[:400]
HEADER = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chr20,length=400>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
)
TWO_SAMPLE_HEADER = HEADER.rstrip("\n") + "\tS2\n"
A50C = "chr20\t50\t.\tA\tC\t50\tPASS\t.\tGT\t{gt}\n"
G100T = "chr20\t100\t.\tG\tT\t50\tPASS\t.\tGT\t{gt}\n"
C150CGG = "chr20\t150\t.\tC\tCGG\t50\tPASS\t.\tGT\t{gt}\n"
G200T = "chr20\t200\t.\tG\tT\t50\tPASS\t.\tGT\t{gt}\n"
G250T = "chr20\t250\t.\tG\tT\t50\tPASS\t.\tGT\t{gt}\n"

TRUTH_VCF = (
    HEADER
    + A50C.format(gt="0|1")
    + G100T.format(gt="1|1")
    + C150CGG.format(gt="1|0")
    + G200T.format(gt="0|1")
)
MIXED_QUERY = (
    HEADER
    + A50C.format(gt="0/1")
    + G100T.format(gt="0/1")
    + G200T.format(gt="0/1")
    + G250T.format(gt="1/1")
)
PERFECT_QUERY = (
    HEADER
    + A50C.format(gt="0/1")
    + G100T.format(gt="1/1")
    + C150CGG.format(gt="1/0")
    + G200T.format(gt="0/1")
)

SUMMARY_ROWS = [
    {
        "Type": "INDEL", "Filter": "ALL", "TRUTH.TOTAL": "1", "TRUTH.TP": "0",
        "TRUTH.FN": "1", "QUERY.TOTAL": "0", "QUERY.FP": "0", "QUERY.UNK": "0",
        "FP.gt": "0",
    },
    {
        "Type": "INDEL", "Filter": "PASS", "TRUTH.TOTAL": "1", "TRUTH.TP": "0",
        "TRUTH.FN": "1", "QUERY.TOTAL": "0", "QUERY.FP": "0", "QUERY.UNK": "0",
        "FP.gt": "0",
    },
    {
        "Type": "SNP", "Filter": "ALL", "TRUTH.TOTAL": "9", "TRUTH.TP": "9",
        "TRUTH.FN": "0", "QUERY.TOTAL": "9", "QUERY.FP": "0", "QUERY.UNK": "0",
        "FP.gt": "0",
    },
    {
        "Type": "SNP", "Filter": "PASS", "TRUTH.TOTAL": "3", "TRUTH.TP": "2",
        "TRUTH.FN": "1", "QUERY.TOTAL": "4", "QUERY.FP": "2", "QUERY.UNK": "0",
        "FP.gt": "1",
    },
]  # fmt: skip


def write_vcf(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


def many_snps(n_records: int, wrong_ref_at: tuple[int, ...]) -> str:
    """n_records SNPs on an all-A contig; REF is C at the listed positions."""
    lines = []
    for pos in range(1, n_records + 1):
        ref = "C" if pos in wrong_ref_at else "A"
        lines.append(f"chr20\t{pos}\t.\t{ref}\tG\t50\t.\t.\tGT\t0/1\n")
    return HEADER + "".join(lines)


def build_dataset(tmp_path: Path, query_text: str) -> tuple[Path, Path, Path]:
    """Write ref.fa, truth and the confident BED; return dataset, query, private."""
    dataset = tmp_path / "dataset"
    private = tmp_path / "private"
    dataset.mkdir()
    private.mkdir()
    fasta = dataset / "ref.fa"
    fasta.write_text(">chr20\n" + REFERENCE + "\n", encoding="utf-8")
    subprocess.run([HAPPY_BIN / "samtools", "faidx", fasta], check=True)
    truth = write_vcf(private / "truth.vcf", TRUTH_VCF)
    subprocess.run([HAPPY_BIN / "bgzip", "-f", truth], check=True)
    subprocess.run(
        [HAPPY_BIN / "tabix", "-f", "-p", "vcf", truth.with_name("truth.vcf.gz")],
        check=True,
    )
    (private / "confident.bed").write_text("chr20\t0\t400\n", encoding="utf-8")
    query = write_vcf(tmp_path / "out.vcf", query_text)
    return dataset, query, private


def test_read_contig_joins_fasta_lines(tmp_path):
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">chr20 description\nACGT\nAC\n>chr21\nTTTT\n", encoding="utf-8")

    assert score.read_contig(fasta, "chr20") == "ACGTAC"


def test_validate_vcf_accepts_unphased_phased_and_multiallelic(tmp_path):
    text = (
        HEADER
        + A50C.format(gt="0/1")
        + G100T.format(gt="1|1")
        + "chr20\t200\t.\tG\tT,A\t50\t.\t.\tGT\t1/2\n"
        + "chr20\t250\t.\tG\tT\t.\tLowQual\t.\tGT:DP\t./.:3\n"
        + "chr20\t300\t.\tT\t.\t12\tRefCall\t.\tGT\t0/0\n"
    )

    score.validate_vcf(write_vcf(tmp_path / "out.vcf", text), REFERENCE)


@pytest.mark.parametrize(
    ("text", "reason"),
    [
        ("", "empty"),
        ("##fileformat=VCFv4.2\n", "#CHROM"),
        (HEADER, "no variant records"),
        (HEADER + "chr1\t50\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n", "contig"),
        (
            HEADER + G100T.format(gt="0/1") + A50C.format(gt="0/1"),
            "not sorted",
        ),
        (
            HEADER + "chr20\t50\t.\tA\t<DEL>\t50\tPASS\t.\tGT\t0/1\n",
            "symbolic",
        ),
        (
            HEADER + "chr20\t50\t.\tA\tC\t50\tPASS\t.\tDP\t7\n",
            "GT",
        ),
        (
            TWO_SAMPLE_HEADER + "chr20\t50\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\t0/1\n",
            "one sample",
        ),
        (
            HEADER + "chr20\t50\t.\tA\tC\t50\tPASS\t.\tGT\t0/2\n",
            "genotype",
        ),
        (
            HEADER + "chr20\t50\t.\tA\t.\t50\tPASS\t.\tGT\t0/1\n",
            "genotype",
        ),
        (
            HEADER + "chr20\t50\t.\tC\tG\t50\tPASS\t.\tGT\t0/1\n",
            "REF",
        ),
        (
            HEADER + "chr20\tfifty\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n",
            "position",
        ),
    ],
    ids=[
        "empty-file", "no-chrom-line", "no-records", "wrong-contig", "unsorted",
        "symbolic-alt", "missing-gt", "two-samples", "gt-index-out-of-range",
        "gt-on-missing-alt", "ref-mismatch", "bad-position",
    ],
)  # fmt: skip
def test_validate_vcf_rejects_malformed_output(tmp_path, text, reason):
    with pytest.raises(score.InvalidOutputError, match=reason):
        score.validate_vcf(write_vcf(tmp_path / "out.vcf", text), REFERENCE)


def test_validate_vcf_rejects_one_ref_mismatch_in_a_thousand(tmp_path):
    vcf = write_vcf(tmp_path / "out.vcf", many_snps(1000, wrong_ref_at=(5,)))

    with pytest.raises(score.InvalidOutputError, match="REF"):
        score.validate_vcf(vcf, "A" * 2000)


def test_validate_vcf_rejects_two_ref_mismatches_in_a_thousand(tmp_path):
    vcf = write_vcf(tmp_path / "out.vcf", many_snps(1000, wrong_ref_at=(5, 9)))

    with pytest.raises(score.InvalidOutputError, match="REF"):
        score.validate_vcf(vcf, "A" * 2000)


def test_validate_vcf_ignores_reference_case(tmp_path):
    vcf = write_vcf(tmp_path / "out.vcf", HEADER + A50C.format(gt="0/1"))

    score.validate_vcf(vcf, REFERENCE.lower())


def test_summarize_hand_computed_counts():
    metrics = score.summarize(SUMMARY_ROWS)

    assert metrics == {
        "f1": pytest.approx(2 / 7),
        "snp_f1": pytest.approx(4 / 7),
        "snp_precision": 0.5,
        "snp_recall": pytest.approx(2 / 3),
        "indel_precision": 0.0,
        "indel_recall": 0.0,
        "indel_f1": 0.0,
        "precision": pytest.approx(0.5),
        "recall": pytest.approx(0.5),
        "gt_err_rate": pytest.approx(0.5),
        "n_truth": 4,
        "snp_n_truth": 3,
        "indel_n_truth": 1,
        "snp_truth_tp": 2,
        "snp_query_tp": 2,
        "snp_query_fp": 2,
        "snp_fp_gt": 1,
        "indel_truth_tp": 0,
        "indel_query_tp": 0,
        "indel_query_fp": 0,
        "indel_fp_gt": 0,
    }


def test_dev_score_summarize_matches_score_summarize():
    dev_spec = importlib.util.spec_from_file_location(
        "nbb_vc_dev_score", BENCH_DIR / "dev_score.py"
    )
    assert dev_spec is not None
    assert dev_spec.loader is not None
    dev_score = importlib.util.module_from_spec(dev_spec)
    dev_spec.loader.exec_module(dev_score)

    assert dev_score.summarize(SUMMARY_ROWS) == score.summarize(SUMMARY_ROWS)


@needs_happy
def test_score_run_mixed_query_matches_hand_computed_metrics(tmp_path):
    dataset, query, private = build_dataset(tmp_path, MIXED_QUERY)

    metrics = score.score_run(dataset, query, private, 12.0)

    assert metrics["failed"] is False
    assert metrics["snp_f1"] == pytest.approx(4 / 7, abs=1e-6)
    assert metrics["indel_f1"] == 0.0
    assert metrics["f1"] == pytest.approx(2 / 7, abs=1e-6)
    assert metrics["precision"] == pytest.approx(0.5)
    assert metrics["recall"] == pytest.approx(0.5)
    assert metrics["gt_err_rate"] == pytest.approx(0.5)
    assert metrics["n_truth"] == 4
    assert metrics["snp_n_truth"] == 3
    assert metrics["indel_n_truth"] == 1
    assert metrics["snp_truth_tp"] == 2
    assert metrics["snp_query_tp"] == 2
    assert metrics["snp_query_fp"] == 2
    assert metrics["snp_fp_gt"] == 1
    assert metrics["indel_truth_tp"] == 0
    assert metrics["indel_query_tp"] == 0
    assert metrics["indel_query_fp"] == 0
    assert metrics["indel_fp_gt"] == 0


@needs_happy
def test_score_run_exact_query_scores_one(tmp_path):
    dataset, query, private = build_dataset(tmp_path, PERFECT_QUERY)

    metrics = score.score_run(dataset, query, private, 12.0)

    assert metrics["failed"] is False
    assert metrics["f1"] == pytest.approx(1.0)
    assert metrics["gt_err_rate"] == 0.0


@needs_happy
def test_score_run_ignores_calls_outside_the_confident_regions(tmp_path):
    dataset, query, private = build_dataset(tmp_path, MIXED_QUERY)
    (private / "confident.bed").write_text("chr20\t0\t230\n", encoding="utf-8")

    metrics = score.score_run(dataset, query, private, 12.0)

    assert metrics["snp_f1"] == pytest.approx(2 / 3, abs=1e-6)
    assert metrics["precision"] == pytest.approx(2 / 3, abs=1e-6)


@needs_happy
def test_score_run_reports_invalid_output_as_failed(tmp_path):
    dataset, query, private = build_dataset(tmp_path, "not a vcf\n")

    with pytest.raises(score.InvalidOutputError):
        score.score_run(dataset, query, private, 12.0)


def test_score_run_reports_a_missing_output_as_failed(tmp_path):
    (tmp_path / "ref.fa").write_text(">chr20\n" + REFERENCE + "\n", encoding="utf-8")

    import gzip

    with gzip.open(tmp_path / "truth.vcf.gz", "wt") as stream:
        stream.write(TRUTH_VCF)
    with pytest.raises(score.InvalidOutputError):
        score.score_run(tmp_path, tmp_path / "out.vcf", tmp_path, 1.0)


@pytest.mark.parametrize(("pos", "ref"), [(401, ""), (400, "TT"), (0, "A"), (4, "?")])
def test_strict_reference_span(tmp_path, pos, ref):
    vcf = write_vcf(
        tmp_path / "pred", HEADER + f"chr20\t{pos}\t.\t{ref}\tG\t50\t.\t.\tGT\t0/1\n"
    )
    with pytest.raises(score.InvalidOutputError):
        score.validate_vcf(vcf, REFERENCE)


def test_bad_truth_precedes_invalid_prediction(tmp_path):
    import gzip

    (tmp_path / "ref.fa").write_text(">chr20\n" + REFERENCE + "\n")
    with gzip.open(tmp_path / "truth.vcf.gz", "wt") as stream:
        stream.write("corrupt\n")
    with pytest.raises(ValueError) as info:
        score.score_run(tmp_path, tmp_path / "missing.vcf", tmp_path, 1)
    assert not isinstance(info.value, score.InvalidOutputError)


def test_non_ascii_vcf_position_and_genotype(tmp_path):
    path = tmp_path / "pred.vcf"
    path.write_text(PERFECT_QUERY.replace("chr20\t50\t", "chr20\t²\t"))
    with pytest.raises(score.InvalidOutputError):
        score.validate_vcf(path, REFERENCE)
    path.write_text(PERFECT_QUERY.replace("0/1", "0/١"))
    with pytest.raises(score.InvalidOutputError):
        score.validate_vcf(path, REFERENCE)


def test_corrupt_deflate_block_is_a_worker_host_error(tmp_path):
    import gzip
    import json
    import sys

    raw = bytearray(gzip.compress(TRUTH_VCF.encode(), mtime=0))
    raw[10] = 7  # reserved DEFLATE block type
    (tmp_path / "truth.vcf.gz").write_bytes(raw)
    (tmp_path / "ref.fa").write_text(">chr20\n" + REFERENCE + "\n")
    spec, result = tmp_path / "spec", tmp_path / "result"
    spec.write_text(
        json.dumps(
            dict(
                bench_dir=str(BENCH_DIR),
                dataset_dir=str(tmp_path),
                private_dir=str(tmp_path),
                out_path=str(tmp_path / "out.vcf"),
                wall_s=1,
                result=str(result),
            )
        )
    )
    subprocess.run([sys.executable, "-m", "nbb.score_worker", str(spec)], check=True)
    metrics = json.loads(result.read_bytes())
    assert (
        list(metrics) == ["host_error"] and "corrupt truth VCF" in metrics["host_error"]
    )
