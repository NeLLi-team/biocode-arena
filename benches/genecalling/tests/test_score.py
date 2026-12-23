"""Gene-calling scorer checks against a hand-computed synthetic genome.

Contig c000001 (540 nt) holds three 90-nt genes: G1 on the plus strand at
31..120, G2 on the minus strand at 131..220 and G3 on the plus strand at
251..340. Everything else is poly-A, so no stop codon ends at a contig end by
accident. Truth rows are `contig left right strand kind`; a prediction is a
GFF3 CDS row. Every expected number below is worked out by hand in the test
that uses it.
"""

import importlib.util
from pathlib import Path

import pytest

_spec = importlib.util.spec_from_file_location(
    "nbb_genecalling_score", Path(__file__).resolve().parents[1] / "score.py"
)
assert _spec is not None
assert _spec.loader is not None
_module = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_module)
score_run = _module.score_run

PLUS_GENE = "ATG" + "GCT" * 28 + "TAA"
MINUS_GENE = PLUS_GENE[::-1].translate(str.maketrans("ACGT", "TGCA"))
GENOME = "A" * 30 + PLUS_GENE + "A" * 10 + MINUS_GENE + "A" * 30 + PLUS_GENE + "A" * 200
G1, G2, G3 = (
    ("c000001", 31, 120, "+"),
    ("c000001", 131, 220, "-"),
    ("c000001", 251, 340, "+"),
)
TRUTH_ALL = [(*gene, "cds") for gene in (G1, G2, G3)]
PERFECT = [G1, G2, G3]


def gff(rows):
    """Format (contig, left, right, strand) rows as GFF3 CDS lines."""
    lines = ["##gff-version 3"]
    lines += [
        f"{c}\ttool\tCDS\t{a}\t{b}\t.\t{s}\t0\tID=x{n}"
        for n, (c, a, b, s) in enumerate(rows)
    ]
    return "\n".join(lines) + "\n"


def tsv(header, rows):
    """Format tab-separated rows under a header line."""
    return (
        "\n".join(["\t".join(header)] + ["\t".join(map(str, r)) for r in rows]) + "\n"
    )


def write_item(root, name, *, genome=GENOME, truth, starts=None, out=None):
    """Create dataset, private and output files for one item; return the roots."""
    dataset, private, work = root / "data", root / "private", root / "work"
    (dataset / name).mkdir(parents=True, exist_ok=True)
    (private / name).mkdir(parents=True, exist_ok=True)
    (dataset / name / "genome.fna").write_text(
        f">c000001\n{genome}\n", encoding="utf-8"
    )
    (private / name / "truth.tsv").write_text(
        tsv(
            ("contig", "left", "right", "strand", "kind", "transl_table"),
            [(*r, 11) for r in truth],
        ),
        encoding="utf-8",
    )
    if starts is not None:
        (private / name / "starts.tsv").write_text(
            tsv(("contig", "left", "right", "strand"), starts), encoding="utf-8"
        )
    if out is not None:
        (work / name).mkdir(parents=True, exist_ok=True)
        (work / name / "out.gff3").write_text(out, encoding="utf-8")
    return dataset, work, private


def run(
    tmp_path, *, truth=TRUTH_ALL, rows=PERFECT, starts=None, genome=GENOME, text=None
):
    """Score one item whose output holds `rows` (or the raw text `text`)."""
    out = gff(rows) if text is None else text
    dataset, work, private = write_item(
        tmp_path, "s01", genome=genome, truth=truth, starts=starts, out=out
    )
    return score_run(dataset, work, private, 1.0)


def test_score_run_perfect_prediction_scores_one(tmp_path):
    metrics = run(tmp_path)

    assert metrics["failed"] is False
    assert metrics["f1"] == pytest.approx(1.0)
    assert metrics["precision"] == pytest.approx(1.0)
    assert metrics["recall"] == pytest.approx(1.0)
    assert metrics["start_acc"] == pytest.approx(1.0)
    assert metrics["orphan_rate"] == pytest.approx(0.0)
    assert metrics["shadow_rate"] == pytest.approx(0.0)


def test_score_run_wrong_start_keeps_f1_and_lowers_start_accuracy(tmp_path):
    rows = [("c000001", 37, 120, "+"), G2, G3]

    metrics = run(tmp_path, rows=rows)

    assert metrics["f1"] == pytest.approx(1.0)
    assert metrics["start_acc"] == pytest.approx(2 / 3)


def test_score_run_minus_strand_stop_is_the_left_end(tmp_path):
    rows = [G1, ("c000001", 131, 214, "-"), G3]

    metrics = run(tmp_path, rows=rows)

    assert metrics["recall"] == pytest.approx(1.0)
    assert metrics["start_acc"] == pytest.approx(2 / 3)


def test_score_run_minus_strand_gene_with_the_right_start_but_another_stop_is_a_miss(
    tmp_path,
):
    rows = [G1, ("c000001", 134, 220, "-"), G3]

    metrics = run(tmp_path, rows=rows)

    assert metrics["recall"] == pytest.approx(2 / 3)
    assert metrics["precision"] == pytest.approx(2 / 3)


def test_score_run_start_accuracy_skips_genes_cut_at_the_five_prime_end(tmp_path):
    truth = [(*G1, "cds5p"), (*G2, "cds"), (*G3, "cds")]
    rows = [("c000001", 37, 120, "+"), G2, ("c000001", 257, 340, "+")]

    metrics = run(tmp_path, truth=truth, rows=rows)

    assert metrics["recall"] == pytest.approx(1.0)
    assert metrics["start_acc"] == pytest.approx(0.5)


def test_score_run_missed_gene_lowers_recall_only(tmp_path):
    metrics = run(tmp_path, rows=[G1, G2])

    assert metrics["precision"] == pytest.approx(1.0)
    assert metrics["recall"] == pytest.approx(2 / 3)
    assert metrics["f1"] == pytest.approx(0.8)


def test_score_run_orphan_prediction_lowers_precision(tmp_path):
    rows = [*PERFECT, ("c000001", 401, 490, "+")]

    metrics = run(tmp_path, rows=rows)

    assert metrics["precision"] == pytest.approx(0.75)
    assert metrics["recall"] == pytest.approx(1.0)
    assert metrics["f1"] == pytest.approx(6 / 7)
    assert metrics["orphan_rate"] == pytest.approx(0.25)
    assert metrics["shadow_rate"] == pytest.approx(0.0)


def test_score_run_opposite_strand_prediction_over_a_gene_is_a_shadow(tmp_path):
    rows = [*PERFECT, ("c000001", 31, 120, "-")]

    metrics = run(tmp_path, rows=rows)

    assert metrics["precision"] == pytest.approx(0.75)
    assert metrics["shadow_rate"] == pytest.approx(0.25)
    assert metrics["orphan_rate"] == pytest.approx(0.0)


def test_score_run_second_row_with_the_same_stop_is_a_false_positive(tmp_path):
    rows = [G1, ("c000001", 37, 120, "+"), G2, G3]

    metrics = run(tmp_path, rows=rows)

    assert metrics["precision"] == pytest.approx(0.75)
    assert metrics["recall"] == pytest.approx(1.0)
    assert metrics["start_acc"] == pytest.approx(1.0)
    assert metrics["shadow_rate"] == pytest.approx(0.25)
    assert metrics["wrong_end_rate"] == pytest.approx(0.0)


def test_score_run_same_frame_prediction_with_another_stop_is_a_wrong_end(tmp_path):
    rows = [*PERFECT, ("c000001", 31, 105, "+")]

    metrics = run(tmp_path, rows=rows)

    assert metrics["precision"] == pytest.approx(0.75)
    assert metrics["wrong_end_rate"] == pytest.approx(0.25)
    assert metrics["shadow_rate"] == pytest.approx(0.0)
    assert metrics["orphan_rate"] == pytest.approx(0.0)


def test_score_run_other_frame_prediction_on_the_same_strand_is_a_shadow(tmp_path):
    rows = [*PERFECT, ("c000001", 32, 109, "+")]

    metrics = run(tmp_path, rows=rows)

    assert metrics["shadow_rate"] == pytest.approx(0.25)
    assert metrics["wrong_end_rate"] == pytest.approx(0.0)


def test_score_run_overlap_below_thirty_bases_leaves_an_orphan(tmp_path):
    rows = [*PERFECT, ("c000001", 92, 151, "+")]

    metrics = run(tmp_path, rows=rows)

    assert metrics["orphan_rate"] == pytest.approx(0.25)
    assert metrics["wrong_end_rate"] == pytest.approx(0.0)


def test_score_run_repeated_stop_inside_an_ignore_region_is_still_a_false_positive(
    tmp_path,
):
    truth = [(*G1, "cds"), ("c000001", 25, 130, "+", "ignore")]

    metrics = run(tmp_path, truth=truth, rows=[G1, G1, G1])

    assert metrics["precision"] == pytest.approx(1 / 3)
    assert metrics["recall"] == pytest.approx(1.0)
    assert metrics["f1"] == pytest.approx(0.5)


def test_score_run_repeated_stop_with_other_start_in_ignore_region_is_a_false_positive(
    tmp_path,
):
    truth = [(*G1, "cds"), ("c000001", 25, 120, "+", "ignore")]
    rows = [G1, ("c000001", 37, 120, "+")]

    metrics = run(tmp_path, truth=truth, rows=rows)

    assert metrics["precision"] == pytest.approx(0.5)
    assert metrics["shadow_rate"] == pytest.approx(0.5)


def test_score_run_different_stops_inside_an_ignore_region_both_stay_hidden(tmp_path):
    truth = [(*G1, "cds"), (*G2, "ignore")]
    rows = [G1, ("c000001", 131, 220, "-"), ("c000001", 134, 220, "-")]

    metrics = run(tmp_path, truth=truth, rows=rows)

    assert metrics["precision"] == pytest.approx(1.0)
    assert metrics["exact_f1"] == 1


@pytest.mark.parametrize("ignored", [G2, G3], ids=["minus", "plus"])
def test_score_run_repeats_of_an_ignored_prediction_are_false_positives(
    tmp_path, ignored
):
    truth = [(*G1, "cds"), (*ignored, "ignore")]

    metrics = run(tmp_path, truth=truth, rows=[G1, ignored, ignored, ignored])

    assert metrics["precision"] == pytest.approx(1 / 3)
    assert metrics["recall"] == pytest.approx(1.0)
    assert metrics["f1"] == pytest.approx(0.5)


@pytest.mark.parametrize(
    ("ignored", "other_start"),
    [(G2, ("c000001", 131, 214, "-")), (G3, ("c000001", 257, 340, "+"))],
    ids=["minus", "plus"],
)
def test_score_run_repeat_with_another_start_of_an_ignored_stop_is_a_false_positive(
    tmp_path, ignored, other_start
):
    truth = [(*G1, "cds"), (*ignored, "ignore")]

    metrics = run(tmp_path, truth=truth, rows=[G1, ignored, other_start])

    assert metrics["precision"] == pytest.approx(0.5)
    assert metrics["f1"] == pytest.approx(2 / 3)


def test_score_run_ignored_truth_gene_leaves_both_counts(tmp_path):
    truth = [(*G1, "cds"), (*G2, "ignore"), (*G3, "cds")]

    metrics = run(tmp_path, truth=truth)

    assert metrics["precision"] == pytest.approx(1.0)
    assert metrics["recall"] == pytest.approx(1.0)


def test_score_run_prediction_over_an_ignore_region_is_not_a_false_positive(tmp_path):
    truth = [(*G1, "cds"), (*G2, "ignore"), (*G3, "cds")]
    rows = [G1, ("c000001", 134, 220, "-"), ("c000001", 125, 214, "-"), G3]

    metrics = run(tmp_path, truth=truth, rows=rows)

    assert metrics["precision"] == pytest.approx(1.0)
    assert metrics["recall"] == pytest.approx(1.0)


def test_score_run_ignore_region_needs_half_the_prediction_to_hide_it(tmp_path):
    truth = [(*G1, "cds"), (*G2, "ignore"), (*G3, "cds")]
    rows = [G1, G3, ("c000001", 192, 281, "-")]

    metrics = run(tmp_path, truth=truth, rows=rows)

    assert metrics["precision"] == pytest.approx(2 / 3)


def test_score_run_prediction_open_at_the_three_prime_contig_end_is_not_counted(
    tmp_path,
):
    open_gene = "A" * 10 + "ATG" + "GCT" * 29
    genome = "A" * 30 + PLUS_GENE + "A" * 10 + open_gene
    truth = [("c000001", 31, 120, "+", "cds")]
    rows = [G1, ("c000001", 141, 230, "+")]

    metrics = run(tmp_path, truth=truth, rows=rows, genome=genome)

    assert metrics["precision"] == pytest.approx(1.0)
    assert metrics["recall"] == pytest.approx(1.0)
    assert metrics["exact_f1"] == 1


def test_score_run_prediction_ending_in_a_stop_at_the_contig_end_is_counted(tmp_path):
    genome = PLUS_GENE + "A" * 10 + PLUS_GENE
    truth = [("c000001", 1, 90, "+", "cds")]
    rows = [("c000001", 1, 90, "+"), ("c000001", 101, 190, "+")]

    metrics = run(tmp_path, truth=truth, rows=rows, genome=genome)

    assert metrics["precision"] == pytest.approx(0.5)


@pytest.mark.parametrize(
    "bad_row",
    [
        ("zz", 31, 120, "+"),
        ("c000001", 31, 121, "+"),
        ("c000001", 500, 545, "+"),
        ("c000001", 120, 31, "+"),
    ],
)
def test_score_run_invalid_row_is_a_false_positive(tmp_path, bad_row):
    orphans = [("c000001", 401, 490, "+"), ("c000001", 421, 510, "+")]

    metrics = run(tmp_path, rows=[*PERFECT, *orphans, bad_row])

    assert metrics["failed"] is False
    assert metrics["precision"] == pytest.approx(0.5)
    assert metrics["exact_precision"] == 0.5
    assert metrics["exact_recall"] == 1
    assert metrics["exact_f1"] == pytest.approx(2 / 3)


def test_score_run_more_than_a_fifth_invalid_rows_fails(tmp_path):
    metrics = run(tmp_path, rows=[*PERFECT, ("zz", 1, 3, "+")])

    assert metrics["failed"] is True
    assert "invalid" in metrics["reason"]


def test_score_run_missing_output_fails_and_names_the_item(tmp_path):
    dataset, work, private = write_item(tmp_path, "s01", truth=TRUTH_ALL)

    metrics = score_run(dataset, work, private, 1.0)

    assert metrics["failed"] is True
    assert "s01" in metrics["reason"]


@pytest.mark.parametrize("text", ["", "##gff-version 3\n# nothing\n"])
def test_score_run_output_without_cds_rows_fails(tmp_path, text):
    metrics = run(tmp_path, text=text)

    assert metrics["failed"] is True


def test_score_run_skips_comments_other_features_and_fasta_tail(tmp_path):
    body = gff(PERFECT)
    gene_row = "c000001\ttool\tgene\t31\t120\t.\t+\t.\tID=g\n"
    tail = "##FASTA\n>c000001\nACGT\n"

    metrics = run(tmp_path, text=body + gene_row + tail)

    assert metrics["f1"] == pytest.approx(1.0)


def test_score_run_start_accuracy_on_verified_genes_uses_the_verified_start(tmp_path):
    starts = [G1, G2, G3]
    rows = [G1, G2, ("c000001", 257, 340, "+")]

    metrics = run(tmp_path, rows=rows, starts=starts)

    assert metrics["start_acc_exp"] == pytest.approx(2 / 3)


def test_score_run_verified_genes_without_a_stop_match_are_left_out_of_start_accuracy(
    tmp_path,
):
    metrics = run(tmp_path, rows=[G1, G2], starts=[G1, G3])

    assert metrics["start_acc_exp"] == pytest.approx(1.0)


def test_score_run_start_accuracy_on_verified_genes_is_none_without_verified_starts(
    tmp_path,
):
    metrics = run(tmp_path)

    assert metrics["start_acc_exp"] is None


def test_score_run_macro_averages_over_items(tmp_path):
    write_item(tmp_path, "s01", truth=TRUTH_ALL, out=gff(PERFECT))
    dataset, work, private = write_item(
        tmp_path, "s02", truth=TRUTH_ALL, out=gff([G1, G2])
    )

    metrics = score_run(dataset, work, private, 1.0)

    assert metrics["recall"] == pytest.approx((1.0 + 2 / 3) / 2)
    assert metrics["f1"] == pytest.approx((1.0 + 0.8) / 2)


def test_score_run_keeps_failed_item_in_denominator(tmp_path):
    write_item(tmp_path, "s01", truth=TRUTH_ALL, starts=[G1], out=gff(PERFECT))
    dataset, work, private = write_item(tmp_path, "s02", truth=TRUTH_ALL, starts=[G1])

    metrics = score_run(dataset, work, private, 1.0)

    assert not metrics["failed"]
    assert (metrics["failed_cases"], metrics["evaluated"], metrics["expected"]) == (1, 2, 2)
    assert metrics["f1"] == metrics["verified_start_recovery"] == 0.5
    assert metrics["per_item"]["s02"]["failed"]


def test_unverified_item_does_not_dilute_verified_start_recovery(tmp_path):
    write_item(tmp_path, "s01", truth=TRUTH_ALL, starts=[G1], out=gff(PERFECT))
    dataset, work, private = write_item(tmp_path, "s02", truth=TRUTH_ALL, out=gff(PERFECT))

    metrics = score_run(dataset, work, private, 1.0)

    assert metrics["f1"] == 1.0
    assert metrics["verified_start_recovery"] == 1.0


@pytest.mark.parametrize("call", [(118, 120, "+"), (31, 120, "-"), (32, 121, "+")])
def test_truth_bounded_stop(tmp_path, call):
    assert run(tmp_path, truth=[(*G1, "cds")], rows=[("c000001", *call)])["f1"] == 0


def test_duplicate_stop_selects_one_verified_start(tmp_path):
    short = ("c000001", 37, 120, "+")
    for rows in ([short, G1], [G1, short]):
        m = run(tmp_path, truth=[(*G1, "cds")], rows=rows, starts=[short])
        assert m["precision"] == 0.5
        assert m["start_acc"] == 1
        assert m["verified_start_recovery"] == 0
        assert m["per_item"]["s01"]["n_truth"] == 1


@pytest.mark.parametrize(
    ("strand", "truth", "pred"), [("+", (1, 100), (5, 97)), ("-", (11, 110), (14, 106))]
)
def test_cropped_stop_frame(tmp_path, strand, truth, pred):
    metrics = run(
        tmp_path,
        truth=[("c000001", *truth, strand, "cds5p")],
        rows=[("c000001", *pred, strand)],
    )
    assert metrics["wrong_end_rate"] == 1 and metrics["f1"] == 0


@pytest.mark.parametrize(("table", "is_open"), [(11, False), (4, True), (25, True)])
def test_table_specific_three_prime(table, is_open):
    gene = _module.Gene("c", 1, 9, "+", "cds")
    stops = _module.STOPS_BY_TABLE[table]
    assert _module.is_open_three_prime(gene, "ATGAAATGA", stops) is is_open


@pytest.mark.parametrize(
    ("gene", "start", "beyond"),
    [
        (G1, 25, 22),
        (G1, 37, 28),
        (G2, 226, 229),
        (G2, 214, 223),
    ],
)
def test_verified_closed_boundary(tmp_path, gene, start, beyond):
    def call(position):
        c, left, right, strand = gene
        return (
            (c, position, right, strand)
            if strand == "+"
            else (c, left, position, strand)
        )

    m = run(tmp_path, truth=[(*gene, "cds")], starts=[call(start)], rows=[call(start)])
    assert m["f1"] == m["verified_start_recovery"] == 1
    m = run(tmp_path, truth=[(*gene, "cds")], starts=[call(start)], rows=[call(beyond)])
    assert m["f1"] == 1
    assert m["verified_start_recovery"] == 0
    assert m["n_overextended"] == m["per_item"]["s01"]["n_overextended"] == 1


@pytest.mark.parametrize(
    ("strand", "half", "under"),
    [("+", (76, 120), (79, 120)), ("-", (31, 75), (31, 72))],
)
def test_inclusive_half_coverage_on_both_strands(tmp_path, strand, half, under):
    truth = [("c000001", 31, 120, strand, "cds")]
    for bounds, score in [(half, 1), (under, 0)]:
        assert (
            run(tmp_path, truth=truth, rows=[("c000001", *bounds, strand)])["f1"]
            == score
        )


def test_legacy_truth_without_transl_table_and_invalid_table_error(tmp_path):
    d, w, p = write_item(tmp_path, "s01", truth=TRUTH_ALL, out=gff(PERFECT))
    (p / "s01/truth.tsv").write_text(
        tsv(("contig", "left", "right", "strand", "kind"), TRUTH_ALL)
    )
    m = score_run(d, w, p, 0)
    assert m["f1"] == 1.0
    assert m["per_item"]["s01"]["truth_has_transl_table"] is False
    assert m["per_item"]["s01"]["inferred_stop_codons"] == ["TAA", "TAG", "TGA"]
    (p / "s01/truth.tsv").write_text(
        "contig\tleft\tright\tstrand\tkind\ttransl_table\nc000001\t31\t120\t+\tcds\t99\n"
    )
    with pytest.raises(_module.EvaluatorError, match="unsupported transl_table"):
        score_run(d, w, p, 0)


def test_failed_calls_do_not_dilute_error_rates(tmp_path):
    d, w, p = write_item(tmp_path, "s01", truth=TRUTH_ALL)
    assert score_run(d, w, p, 0)["orphan_rate"] is None
    write_item(tmp_path, "s02", truth=TRUTH_ALL, out=gff([("c000001", 400, 423, "+")]))
    m = score_run(d, w, p, 0)
    assert m["orphan_rate"] == 1 and m["per_item"]["s01"]["orphan_rate"] is None


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize(
    ("extension", "stop", "scores", "rejected"),
    [
        (9, False, (1, 1, 1), (0, 0)),
        (18, False, (1, 1, 0), (0, 0)),
        (36, False, (1, 0, 0), (0, 0)),
        (39, False, (0, 0, 0), (1, 0)),
        (9, True, (0, 0, 0), (0, 1)),
    ],
)
def test_upstream_extension_and_inclusive_caps(
    tmp_path, strand, extension, stop, scores, rejected
):
    upstream = "GCT" * 12 + ("TGA" if stop else "GCT")
    body = "ATG" + "GCT" * 10 + "TAA"
    genome = upstream + body
    if strand == "+":
        truth, call = (40, 75), (40 - extension, 75)
    else:
        genome = genome[::-1].translate(_module.COMPLEMENT)
        truth, call = (1, 36), (1, 36 + extension)
    c = "c000001"
    metrics = run(
        tmp_path,
        truth=[(c, *truth, strand, "cds")],
        rows=[(c, *call, strand)],
        genome=genome,
    )
    for m in (metrics, metrics["per_item"]["s01"]):
        assert m["exact_f1"] == m["exact_precision"] == m["exact_recall"] == 0
        assert (m["f1"], m["f1_cap_150"], m["f1_cap_125"]) == scores
        assert (
            m["n_rejected_upstream_length"],
            m["n_rejected_upstream_stop"],
        ) == rejected
        assert m["n_overextended"] == 1


@pytest.mark.parametrize(
    ("recoded", "other_stop"),
    [("TGA", "TAG"), ("TAG", "TGA")],
    ids=["code4-and-code25", "recoded-phages"],
)
@pytest.mark.parametrize("strand", ["+", "-"])
def test_inferred_code_at_extensions_and_unmatched_edge(
    tmp_path, recoded, other_stop, strand
):
    # A stop at the first codon is not internal evidence. The terminal TAA also
    # occurs internally, so terminal evidence must win. The last call is open.
    genome = (
        other_stop + recoded + other_stop + recoded + "TAA" + "TAA" + "CCC" + recoded
    )
    truth = [(7, 18)]
    calls = [(4, 18), (1, 18), (19, 24)]
    if strand == "-":
        genome = genome[::-1].translate(_module.COMPLEMENT)
        truth = [(25 - hi, 25 - lo) for lo, hi in truth]
        calls = [(25 - hi, 25 - lo) for lo, hi in calls]
    rows = [("c000001", *bounds, strand, "cds") for bounds in truth]
    ds, out, private = write_item(
        tmp_path,
        "s01",
        genome=genome,
        truth=rows,
        out=gff([("c000001", *bounds, strand) for bounds in calls]),
    )
    (private / "s01/truth.tsv").write_text(
        tsv(("contig", "left", "right", "strand", "kind"), rows)
    )
    item = score_run(ds, out, private, 0)["per_item"]["s01"]
    assert item["inferred_stop_codons"] == sorted(["TAA", other_stop])
    assert (
        item["n_matched"],
        item["n_predicted"],
        item["n_rejected_upstream_stop"],
    ) == (1, 2, 1)


def test_replay_preserves_old_winner_and_start_numerators(tmp_path):
    # In 2.0.0 only G1 matched. Its duplicate and the G2 extension were shadows.
    # Include a wrong end and orphan to check all error denominators.
    extended1, extended2 = ("c000001", 28, 120, "+"), ("c000001", 131, 223, "-")
    rows = [
        extended1,
        G1,
        extended2,
        ("c000001", 31, 105, "+"),
        ("c000001", 401, 490, "+"),
    ]
    m = run(tmp_path, rows=rows, starts=[G1, G2])["per_item"]["s01"]
    assert (m["n_predicted"], m["n_truth"], m["n_overextended"]) == (5, 3, 2)
    assert m["wrong_end_rate"] == m["orphan_rate"] == 1 / 5
    assert m["n_matched"] == 2
    assert m["shadow_rate"] == 1 / 5
    assert m["verified_start_recovery"] == m["start_acc_exp"] == m["start_acc"] == 1 / 2


def test_closed_extension_requires_an_in_frame_reference_start(tmp_path):
    # The prediction is whole codons; a malformed verified boundary is not.
    with pytest.raises(_module.EvaluatorError, match="frame"):
        run(
            tmp_path,
            truth=[(*G1, "cds")],
            rows=[("c000001", 25, 120, "+")],
            starts=[("c000001", 29, 120, "+")],
        )


def test_explicit_table_controls_extension_and_unmatched_edge_uses_table_11(tmp_path):
    # TGA occurs only upstream and at an unmatched edge. With these truth
    # sequences alone all three stops would be retained.
    genome = "TGAGCTATGGCTTAAGCTTGA"
    c = "c000001"
    truth = (c, 7, 15, "+", "cds")
    ds, out, private = write_item(
        tmp_path,
        "s01",
        genome=genome,
        truth=[truth],
        out=gff([(c, 1, 15, "+"), (c, 16, 21, "+")]),
    )
    (private / "s01/truth.tsv").write_text(
        tsv(
            ("contig", "left", "right", "strand", "kind", "transl_table"), [(*truth, 4)]
        )
    )
    item = score_run(ds, out, private, 0)["per_item"]["s01"]
    assert item["inferred_stop_codons"] == []
    assert (item["n_matched"], item["n_predicted"]) == (1, 2)


def test_extension_scan_stops_at_outermost_verified_start(tmp_path):
    # The TGA between the verified start and RefSeq is outside the extension.
    c = "c000001"
    metrics = run(
        tmp_path,
        genome="GCTATGTGAATGAAATAA",
        truth=[(c, 10, 18, "+", "cds")],
        starts=[(c, 4, 18, "+")],
        rows=[(c, 1, 18, "+")],
    )
    assert metrics["f1"] == 1
    assert metrics["verified_start_recovery"] == 0


@pytest.mark.parametrize(
    ("rows", "n_exact", "exact_p", "exact_r", "exact_f"),
    [
        (PERFECT, 3, 1, 1, 1),
        ([("c000001", 37, 120, "+"), G2, G3], 2, 2 / 3, 2 / 3, 2 / 3),
        ([G1, ("c000001", 131, 214, "-"), G3], 2, 2 / 3, 2 / 3, 2 / 3),
        ([("c000001", 1, 120, "+"), G2, G3], 2, 2 / 3, 2 / 3, 2 / 3),
        ([("c000001", 37, 120, "+"), G1, G2, G3], 3, 3 / 4, 1, 6 / 7),
        ([G1, G2], 2, 1, 2 / 3, 4 / 5),
    ],
)
def test_exact_coordinates(tmp_path, rows, n_exact, exact_p, exact_r, exact_f):
    metrics = run(tmp_path, rows=rows)
    item = metrics["per_item"]["s01"]
    assert item["n_exact"] == n_exact
    for key, expected in zip(
        ("precision", "recall", "f1"), (exact_p, exact_r, exact_f), strict=True
    ):
        assert (
            item["exact_" + key] == metrics["exact_" + key] == pytest.approx(expected)
        )
        assert 0 <= metrics["exact_" + key] <= metrics[key] <= 1


@pytest.mark.parametrize(("left", "exact"), [(3, 1), (60, 0), (93, 0)])
def test_partial_gene_requires_evaluable_stop_match(tmp_path, left, exact):
    metrics = run(
        tmp_path,
        truth=[("c000001", 1, 119, "+", "cds5p")],
        rows=[("c000001", left, 119, "+")],
    )
    assert metrics["f1"] == int(left <= 60)
    assert metrics["per_item"]["s01"]["n_exact"] == exact
    assert (
        metrics["exact_precision"]
        == metrics["exact_recall"]
        == metrics["exact_f1"]
        == exact
    )


def test_exact_macro_includes_failed_item(tmp_path):
    write_item(tmp_path, "good", truth=TRUTH_ALL, out=gff([G1, G2]))
    dataset, work, private = write_item(tmp_path, "missing", truth=[(*G1, "cds")])
    metrics = score_run(dataset, work, private, 1.0)
    assert metrics["per_item"]["missing"]["n_exact"] == 0
    assert metrics["exact_precision"] == 0.5
    assert metrics["exact_recall"] == pytest.approx(1 / 3)
    assert metrics["exact_f1"] == pytest.approx(0.4)


@pytest.mark.parametrize(("right", "exact"), [(538, 1), (481, 0)])
def test_partial_minus_edge_requires_maximal_call(tmp_path, right, exact):
    metrics = run(
        tmp_path,
        truth=[("c000001", 422, 540, "-", "cds5p")],
        rows=[("c000001", 422, right, "-")],
    )
    assert metrics["f1"] == 1
    assert metrics["exact_f1"] == exact


@pytest.mark.parametrize(
    ("gene", "internal"),
    [(G1, ("c000001", 37, 120, "+")), (G2, ("c000001", 131, 214, "-"))],
)
def test_internal_partial_requires_annotated_boundary(tmp_path, gene, internal):
    for call, exact in [(gene, 1), (internal, 0)]:
        metrics = run(tmp_path, truth=[(*gene, "cds5p")], rows=[call])
        assert metrics["f1"] == 1
        assert metrics["exact_f1"] == exact


@pytest.mark.parametrize("verified_first", [True, False])
def test_exact_duplicate_preserves_verified_winner(tmp_path, verified_first):
    upstream = ("c000001", 25, 120, "+")
    rows = [upstream, G1] if verified_first else [G1, upstream]
    m = run(tmp_path, truth=[(*G1, "cds")], starts=[upstream], rows=rows)
    assert m["per_item"]["s01"]["n_exact"] == 1
    assert m["exact_f1"] == m["f1"] == pytest.approx(2 / 3)
    assert m["start_acc"] == 0
    assert m["start_acc_exp"] == m["verified_start_recovery"] == 1
    assert m["shadow_rate"] == 0.5
