"""Exercise GradeBins quality, retained v3 diagnostics and score-worker failures."""

import importlib.util
import itertools
import tempfile
from pathlib import Path

import pytest

from nbb.score_worker import load_scorer

_spec = importlib.util.spec_from_file_location(
    "nbb_binning_score", Path(__file__).resolve().parents[1] / "score.py")
_module = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_module)
score_run = _module.score_run


def run(contigs, truth_rows, bins_rows):
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        with open(d / "contigs.fna", "w") as fh:
            for name, length in contigs:
                fh.write(f">{name}\n" + "A" * length + "\n")
        with open(d / "truth.tsv", "w") as fh:
            fh.write("contig\tgenome\tlength\tpurity\tn_reads\tambiguous\n")
            for c, g, amb in truth_rows:
                fh.write(f"{c}\t{g}\t0\t1.0\t100\t{amb}\n")
        with open(d / "bins.tsv", "w") as fh:
            fh.write("".join(f"{c}\t{bn}\n" for c, bn in bins_rows))
        return score_run(d, d / "bins.tsv", d, 1.0)


def test_one_clean_bin():
    # one genome of 100 kb in one clean bin
    r = run([("c1", 100000)], [("c1", "A", 0)], [("c1", "b1")])
    assert r["bins_high"] == 1 and r["bins_chimeric"] == 0
    assert r["overshoot_pooled_pct"] == 0.0 and r["missing_pooled_pct"] == 0.0
    assert r["per_genome"]["A"]["true_bp"] == 100000
    assert r["hq_bins_per_genome"] == 1.0


def test_merged_bin_is_chimeric_and_both_genomes_count():
    # genome A 100 kb, genome B 100 kb, both in one bin: chimeric, and BOTH
    # genomes must appear in the overshoot statistics
    r = run([("a1", 100000), ("b1", 100000)],
            [("a1", "A", 0), ("b1", "B", 0)],
            [("a1", "x"), ("b1", "x")])
    assert r["bins_chimeric"] == 1, r["bins_chimeric"]
    assert r["bins_high"] == 0
    assert r["genomes_with_a_bin"] == 2
    assert r["overshoot_pooled_pct"] == 100.0, r["overshoot_pooled_pct"]
    assert r["per_genome"]["A"]["best_bin_is_chimeric"] is True


def test_under_threshold_overshoot_still_counted():
    # 9% foreign is under the threshold: not chimeric, overshoot still counted
    r = run([("a1", 100000), ("b1", 10000), ("b2", 90000)],
            [("a1", "A", 0), ("b1", "B", 0), ("b2", "B", 0)],
            [("a1", "x"), ("b1", "x"), ("b2", "y")])
    assert r["bins_chimeric"] == 0, r["bins_chimeric"]
    assert r["per_genome"]["A"]["overshoot_pct"] == 10.0, r["per_genome"]["A"]["overshoot_pct"]
    assert r["per_genome"]["B"]["missing_pct"] == 10.0, r["per_genome"]["B"]["missing_pct"]


def test_half_binned_genome_is_medium():
    # half a genome binned: medium, missing 50%
    r = run([("a1", 50000), ("a2", 50000)], [("a1", "A", 0), ("a2", "A", 0)],
            [("a1", "x")])
    assert r["bins_medium"] == 1 and r["per_genome"]["A"]["missing_pct"] == 50.0


def test_ambiguous_foreign_contigs_dilute_the_bin():
    # An ambiguous winner without sufficient unambiguous sequence is ineligible.
    r = run(
        [("a1", 100000), ("n1", 100000)],
        [("a1", "A", 0), ("n1", "N", 1)],
        [("a1", "x"), ("n1", "x")],
    )
    assert r["n_contigs_in_gold"] == 1 and r["bins_high"] == 0


def test_lengths_come_from_assembly():
    # contig lengths come from the assembly, not the truth file
    r = run([("a1", 123450)], [("a1", "A", 0)], [("a1", "x")])
    assert r["per_genome"]["A"]["true_bp"] == 123450


def test_contiguity_rewards_long_correct_contigs() -> None:
    """Equal HQ recovery receives less credit when its contigs are shorter."""
    whole = run([("a", 100000)], [("a", "A", 0)], [("a", "x")])
    contigs = [(f"a{i}", 10000) for i in range(10)]
    split = run(
        contigs, [(c, "A", 0) for c, _ in contigs], [(c, "x") for c, _ in contigs]
    )
    assert whole["hq_bins_per_genome"] == split["hq_bins_per_genome"] == 1
    assert whole["hq_contiguity_per_genome"] == 1
    assert split["hq_contiguity_per_genome"] == 0.2
    assert split["per_bin"]["x"]["n50"] == 10000
    assert split["per_bin"]["x"]["n_contigs"] == 10
    assert split["per_bin"]["x"]["total_length"] == 100000


def test_unknown_sequence_cannot_inflate_contiguity() -> None:
    """Ignored truth sequence still dilutes the new full-bin denominator."""
    r = run(
        [("a", 100000), ("unknown", 100000)],
        [("a", "A", 0)],
        [("a", "x"), ("unknown", "x")],
    )
    assert r["bins_high"] == 0
    assert r["hq_bins_per_genome"] == 0
    assert r["hq_contiguity_per_genome"] == 0
    assert r["per_bin"]["x"]["total_length"] == 200000


def test_unrecovered_genome_remains_in_contiguity_denominator() -> None:
    """Unbinned truth genomes contribute zero without changing HQ definitions."""
    r = run(
        [("a", 100000), ("b", 100000)], [("a", "A", 0), ("b", "B", 0)], [("a", "x")]
    )
    assert r["hq_bins_per_genome"] == 0.5
    assert r["hq_contiguity_per_genome"] == 0.5


def test_foreign_sequence_dilutes_target_bin() -> None:
    """A small foreign contribution retains legacy HQ but loses contiguity credit."""
    r = run(
        [("a", 100000), ("b", 5000), ("b_rest", 95000)],
        [("a", "A", 0), ("b", "B", 0), ("b_rest", "B", 0)],
        [("a", "x"), ("b", "x")],
    )
    assert r["bins_high"] == 1
    assert r["per_bin"]["x"]["contiguity"] == 100000 / 105000
    assert r["hq_contiguity_per_genome"] == (100000 / 105000) / 2


def test_ambiguous_and_unknown_only_bins_have_structure() -> None:
    """Truth eligibility affects quality, while every measurable bin has lengths."""
    r = run(
        [("a", 100000), ("ambiguous", 100000), ("unknown", 3000)],
        [("a", "A", 0), ("ambiguous", "N", 1)],
        [("a", "x"), ("ambiguous", "x"), ("unknown", "y")],
    )
    assert r["bins_high"] == 0
    assert r["hq_contiguity_per_genome"] == 0
    assert r["unscored_bin_structure"]["y"] == {
        "n_contigs": 1,
        "total_length": 3000,
        "n50": 3000,
        "contiguity": 0.0,
    }


def test_duplicate_assignments_invalidate_output() -> None:
    """Repeated contigs cannot count their bases twice in a bin."""
    with pytest.raises(_module.InvalidOutputError, match="repeated contig"):
        run([("a", 100000)], [("a", "A", 0)], [("a", "wrong"), ("a", "x"), ("a", "x")])


def test_dropping_correct_short_contigs_cannot_improve_score() -> None:
    """The full truth denominator prevents gaming the HQ completeness margin."""
    contigs = [("long", 460000), *((f"short{i}", 5000) for i in range(8))]
    truth = [(name, "A", 0) for name, _ in contigs]
    full = run(contigs, truth, [(name, "x") for name, _ in contigs])
    dropped = run(contigs, truth, [("long", "x")])
    assert full["hq_bins_per_genome"] == dropped["hq_bins_per_genome"] == 1
    assert dropped["hq_contiguity_per_genome"] <= full["hq_contiguity_per_genome"]
    assert full["hq_contiguity_per_genome"] == 0.928
    assert dropped["hq_contiguity_per_genome"] == 0.92


def test_truth_floor_noise_and_ambiguity(tmp_path):
    import pytest

    rows = [
        ("a", "A", 100000, 1, 0),
        ("b", "A", 20000, 0.8, 1),
        ("s", "tiny", 1000, 1, 0),
        ("n", "BACKGROUND", 2000, 0.9, 1),
        ("u", "UNASSIGNED", 1000, 0, 1),
    ]
    (tmp_path / "contigs.fna").write_text(
        "".join(f">{c}\n" + "A" * length + "\n" for c, _, length, _, _ in rows)
    )
    (tmp_path / "truth.tsv").write_text(
        "contig\tgenome\tlength\tpurity\tn_reads\tambiguous\n"
        + "".join(
            f"{c}\t{g}\t{length}\t{p}\t100\t{amb}\n" for c, g, length, p, amb in rows
        )
    )
    bins = tmp_path / "bins.tsv"
    bins.write_text("".join(f"{c}\tx\n" for c, *_ in rows))
    m = score_run(tmp_path, bins, tmp_path, 1)
    b = m["per_bin"]["x"]
    assert m["n_genomes"] == 2
    assert m["v3_n_genomes"] == m["bins_high"] == 1
    assert b["completeness_of_dominant"] == 1
    assert b["ambiguous_bp"] == 22000
    assert b["foreign_known_bp"] == 1000
    assert b["estimated_contamination"] == pytest.approx(8 / 124)
    assert b["strict_contamination_upper_bound"] == pytest.approx(24 / 124)
    assert m["hq_recovery_strict_bound"] == m["hq_recovery_200kb"] == 0
    assert m["singleton_bin_hq_count"] == 0
    bins.write_text("")
    with pytest.raises(_module.InvalidOutputError, match="no assignments"):
        score_run(tmp_path, bins, tmp_path, 1)


def test_truth_floor_and_unknown_contig():
    result = run([("a", 99999)], [("a", "A", 0)], [("a", "x")])
    assert result["n_genomes"] == result["n_bins_scored"] == 1
    assert result["v3_n_genomes"] == result["v3_n_bins_scored"] == 0
    assert result["n_contigs_in_gold"] == result["n_contigs_scored"] == 1
    assert result["v3_n_contigs_in_gold"] == result["v3_n_contigs_scored"] == 0
    with pytest.raises(_module.InvalidOutputError, match="unknown"):
        run([("a", 100000)], [("a", "A", 0)], [("absent", "x")])


def test_exact_target_tie_uses_lexicographic_genome():
    rows = [("z", "Z", 0), ("a", "A", 0)]
    for order in (rows, rows[::-1]):
        m = run(
            [(c, 200000) for c, _, _ in order], order, [(c, "x") for c, _, _ in order]
        )
        assert m["tied_bins"] == 1
        assert m["score_points"] == 0
        assert m["per_bin"]["x"]["dominant"] == "A"
        assert m["hq_recovery_200kb"] == 0
    m = run(
        [("a", 200000), ("b", 100000)],
        [("a", "A", 0), ("b", "B", 0)],
        [("a", "x"), ("b", "y")],
    )
    assert m["hq_bins_per_genome"] == m["hq_recovery_200kb"] == 1
    assert m["singleton_bin_hq_count"] == 2


def test_purity_changes_weight_but_not_physical_length_threshold(tmp_path):
    (tmp_path / "contigs.fna").write_text(
        ">whole\n" + "A" * 100000 + "\n>part\n" + "A" * 2100 + "\n>other\nA\n"
    )
    (tmp_path / "truth.tsv").write_text(
        "contig\tgenome\tpurity\tambiguous\nwhole\tg\t1\t0\npart\tg\t0.9\t1\nother\th\t1\t0\n"
    )
    bins = tmp_path / "bins.tsv"
    bins.write_text("part\tx\nother\ty\n")
    result = score_run(tmp_path, bins, tmp_path, 0)
    assert result["per_bin"]["x"]["contiguity"] == pytest.approx(
        1890 * 2100 / (50000 * 102100)
    )


def test_large_singleton_partition_worker_sidecar(tmp_path):
    import json
    import subprocess
    import sys

    from nbb.runner import MAX_RESULT_BYTES

    n = 41029
    (tmp_path / "contigs.fna").write_text(
        ">c0\n" + "A" * 100000 + "\n" + "".join(f">c{i}\nA\n" for i in range(1, n))
    )
    (tmp_path / "truth.tsv").write_text(
        "contig\tgenome\tpurity\tambiguous\nc0\tg\t1\t0\n"
    )
    bins = tmp_path / "bins.tsv"
    bins.write_text("".join(f"c{i}\tb{i}\n" for i in range(n)))
    result = tmp_path / "result.json"
    spec = tmp_path / "spec.json"
    spec.write_text(
        json.dumps(
            dict(
                bench_dir=str(Path(__file__).resolve().parents[1]),
                dataset_dir=str(tmp_path),
                private_dir=str(tmp_path),
                out_path=str(bins),
                result=str(result),
                wall_s=0,
            )
        )
    )
    subprocess.run([sys.executable, "-m", "nbb.score_worker", str(spec)], check=True)
    assert result.stat().st_size < MAX_RESULT_BYTES
    m = json.loads(result.read_bytes())
    assert m["failed"] is False and m["per_bin_truncated"]
    assert m["per_bin_total"] == n and list(m["per_bin"]) == ["b0"]
    assert m["unscored_bin_structure"] == {}
    details = json.loads((tmp_path / "binning-per-bin.json").read_bytes())
    assert (
        len(details["per_bin"]) == n and len(details["unscored_bin_structure"]) == n - 1
    )


def test_gradebins_partition_and_losses():
    contigs = [("a", 50), ("b", 50), ("c", 10)]
    truth = [("a", "A", 0), ("b", "A", 0), ("c", "B", 0)]
    perfect = run(contigs, truth, [("a", "x"), ("b", "x"), ("c", "y")])
    assert perfect["scoring_version"] == perfect["binning_scoring_version"] == "4.0.0"
    assert perfect["total_score"] == 2
    assert perfect["normalized_total_score"] == perfect["hq_recovery"] == 1
    assert perfect["n_hq"] == perfect["n_clean_hq"] == 2
    for tier in ("UHQ", "VHQ", "HQ"):
        assert perfect[f"n_{tier}"] == perfect["tier_counts"][tier] == 2
        assert perfect["tier_bp"][tier] == 110
    for kind in ("hq", "ideal_hq_sources"):
        assert perfect[f"{kind}_median_n50_bp"] == 30
        assert perfect[f"{kind}_median_l50_contigs"] == 1
        assert perfect[f"{kind}_median_contigs"] == 1.5
    split = run(contigs, truth, [("a", "x"), ("b", "y")])
    assert split["score_points"] == split["split_loss_points"] == 25
    assert split["missing_loss_points"] == 50
    assert split["n_MQ"] == 2
    assert split["best_bin_only_points"] == 12.5
    assert split["best_dominant_f1_pct"] == pytest.approx(100 / 3)
    assert split["singleton_points"] == 75
    assert split["unbinned_singleton_uplift_points"] == 50
    assert split["hq_median_n50_bp"] is None


def test_eligible_and_physical_coverage():
    r = run(
        list(zip("abcdefg", [90, 100, 10, 20, 30, 40, 10], strict=True)),
        [
            ("a", "A", 0),
            ("b", "B", 0),
            ("c", "A", 1),
            ("d", "UNASSIGNED", 0),
            ("e", "", 0),
            ("g", "Noise_Label", 0),
            ("absent", "C", 0),
        ],
        [("a", "x"), ("b", "y"), ("c", "x"), ("d", "z"), ("g", "z")],
    )
    assert r["score_points"] == 100
    assert r["pessimistic_score_points"] == 62.5
    assert r["n_genomes"] == r["n_contigs_in_gold"] == r["n_contigs_scored"] == 2
    assert r["n_bins_scored"] == 2
    assert r["n_bins_unscored"] == r["n_partially_labelled_bins"] == 1
    assert r["n_bins_emitted"] == 3
    assert r["physical_contigs"] == 7
    assert r["physical_assembly_bp"] == 300
    assert r["physical_assigned_bp"] == 230
    assert r["assigned_bp"] == r["assembly_bp"] == 190
    assert r["unlabelled_assigned_bp"] == 40
    assert r["unscored_bin_bp"] == 30
    assert r["unlabelled_assigned_contigs"] == 3
    assert r["label_coverage_pct"] == pytest.approx(19000 / 300)
    assert r["assigned_label_coverage_pct"] == pytest.approx(19000 / 230)
    assert r["physical_contig_recovery_pct"] == pytest.approx(500 / 7)
    assert r["clean_hq_recovery"] == 0.5
    assert r["clean_bins"] == r["n_clean_hq"] == 1
    assert r["clean_bins_pct"] == pytest.approx(100 / 3)
    assert r["clean_bp_pct"] == pytest.approx(10000 / 230)


def test_known_foreign_penalty_and_native_weights():
    r = run(
        [("a", 96), ("b", 4)], [("a", "A", 0), ("b", "B", 0)], [("a", "x"), ("b", "x")]
    )
    assert r["normalized_total_score"] == pytest.approx(0.32)
    assert r["n_hq"] == r["hq_with_foreign_bp"] == 1
    assert r["n_clean_hq"] == 0
    assert r["foreign_bp_in_hq"] == 4
    assert r["contamination_score_pct"] == r["foreign_assigned_pct"] == 4
    assert r["completeness_score_pct"] == 96
    assert [r[f"penalty_{k}_points"] for k in (1, 2, 5, 10)] == pytest.approx(
        [46.08, 42.32, 32, 18]
    )
    assert r["missing_loss_points"] == 50
    assert r["contamination_loss_points"] == pytest.approx(18)
    assert r["score_points"] + sum(
        r[k + "_loss_points"] for k in ("missing", "split", "contamination")
    ) == pytest.approx(100.0, abs=1e-12)
    # Java rounding uses half-up, float32 and int saturation.
    assert _module._native_weight(1, 2, 1) == 1
    n = 2**24 + 1
    report = _module._gradebins(
        {"a": 3 * n, "b": n}, {"a": "A", "b": "B"}, {"a": "mixed", "b": "mixed"}
    )
    assert report["foreign_assigned_pct"] == 25
    assert report["contamination_score_pct"] == 100 * (n - 1) / (4 * n)
    assert _module._native_weight(1, 1, 2**31) == 2**31 - 1


@pytest.mark.parametrize(
    ("complete", "foreign", "tier"),
    [
        (99, 1, "UHQ"),
        (99, 2, "VHQ"),
        (95, 2, "VHQ"),
        (95, 3, "HQ"),
        (91, 4, "HQ"),
        (90, 4, "MQ"),
        (95, 5, "MQ"),
        (50, 9, "MQ"),
        (49, 9, "LQ"),
        (20, 1, "LQ"),
        (19, 1, "VLQ"),
        (99, 10, "HCN"),
    ],
)
def test_gradebins_tier_boundaries(complete, foreign, tier):
    r = run(
        [
            ("a", complete * (100 - foreign)),
            ("b", complete * foreign),
            ("rest", (100 - complete) * (100 - foreign)),
        ],
        [("a", "A", 0), ("rest", "A", 0), ("b", "B", 0)],
        [("a", "x"), ("b", "x")],
    )
    assert r["tier_counts"][tier] == r["n_" + tier] == 1
    assert r["tier_bp"][tier] == complete * 100
    if tier == "VLQ":
        assert r["n_LQ"] == 1


@pytest.mark.parametrize(
    "payload",
    [
        b"",
        b"# none\n",
        b"contig\tbin\n",
        b"a\t\n",
        b"a\tx\na\ty\n",
        b"a\tx\ta\n",
        b"absent\ty\n",
        b"a\tx \n",
        b"a\tbad\x00id\n",
        b"a\t\xff\n",
        b"u\tz\n",
        None,
        "symlink",
    ],
)
def test_invalid_assignments_are_tool_failures(tmp_path, payload):
    (tmp_path / "contigs.fna").write_text(">a\nA\n>u\nNN\n")
    truth = tmp_path / "truth.tsv"
    truth.write_text("contig\tgenome\tpurity\tambiguous\na\tA\t1\t0\n")
    output = tmp_path / "bins.tsv"
    if payload == "symlink":
        output.symlink_to(truth)
    elif payload is not None:
        output.write_bytes(payload)
    with pytest.raises(_module.InvalidOutputError):
        score_run(tmp_path, output, tmp_path, None)


@pytest.mark.parametrize(
    ("file", "content"),
    [
        ("contigs.fna", None),
        ("contigs.fna", ""),
        ("contigs.fna", "AAA\n>a\nA\n"),
        ("contigs.fna", ">\nAA\n"),
        ("contigs.fna", ">a\nA\n>a\nA\n"),
        ("contigs.fna", ">a\n"),
        ("truth.tsv", None),
        ("truth.tsv", "bad header\n"),
        ("truth.tsv", "contig\tgenome\tpurity\tambiguous\n"),
        ("truth.tsv", "contig\tgenome\tpurity\tambiguous\na\tA\t1\t2\n"),
        ("truth.tsv", "contig\tgenome\tpurity\tambiguous\na\tA\t1\t0\na\tB\t1\t0\n"),
    ],
)
def test_invalid_evaluator_is_host_error(tmp_path, file, content):
    (tmp_path / "contigs.fna").write_text(">a\nA\n")
    (tmp_path / "truth.tsv").write_text(
        "contig\tgenome\tpurity\tambiguous\na\tA\t1\t0\n"
    )
    if content is None:
        (tmp_path / file).unlink()
    else:
        (tmp_path / file).write_text(content)
    worker = load_scorer(Path(__file__).resolve().parents[1])
    assert file in worker(tmp_path, tmp_path / "bins.tsv", tmp_path, None)["host_error"]


def test_tied_bin_assigns_losses_to_lexicographic_source():
    # The two sources have different available lengths, making the tie break visible.
    report = run(
        [("b", 25), ("a", 25), ("other", 25)],
        [("b", "B", 0), ("a", "A", 0), ("other", "A", 0)],
        [("b", "mixed"), ("a", "mixed")],
    )
    assert report["tied_bins"] == 1
    assert report["score_points"] == report["split_loss_points"] == 0
    assert report["missing_loss_points"] == 87.5
    assert report["contamination_loss_points"] == 12.5


def test_loss_closure_over_small_partitions():
    truth = {"a": "A", "b": "A", "c": "B", "d": "B"}
    lengths = dict(zip(truth, [2, 11, 1, 4], strict=True))
    fields = (
        "score_points",
        "missing_loss_points",
        "split_loss_points",
        "contamination_loss_points",
    )
    for names in itertools.product(("", "x", "y", "z"), repeat=len(truth)):
        pred = {c: b for c, b in zip(truth, names, strict=True) if b}
        if pred:
            report = _module._gradebins(lengths, truth, pred)
            assert all(report[key] >= 0 for key in fields)
            assert sum(report[key] for key in fields) == pytest.approx(100.0, abs=1e-12)


# Rows are (source, assembly bp, purity, ambiguous, predicted bin).
def _write_parity_fixture(directory, case):
    if case == "float32":
        rows = [
            ("A", 2**24 + 1, 0.65, 0, "mixed"),
            ("A", 1, 1, 0, None),
            ("B", 1, 1, 0, "mixed"),
        ]
    elif case == "tiers":
        rows = []
        for i, (complete, foreign) in enumerate(
            [(99, 1), (95, 2), (91, 4), (90, 0), (95, 5)]
        ):
            # Exact percentages of available source bp and eligible bin bp.
            rows.extend(
                [
                    (f"A{i}", complete * (100 - foreign), 1, 0, f"bin{i}"),
                    (f"A{i}", (100 - complete) * (100 - foreign), 1, 0, None),
                ]
            )
            if foreign:
                rows.append(("donor", complete * foreign, 1, 0, f"bin{i}"))
    elif case == "ties-and-unlabelled":
        rows = [
            ("A", 90, 1, 0, "partial"),
            ("A", 10, 0.5, 1, "partial"),
            ("D", 50, 1, 0, "clean"),
            ("C", 25, 1, 0, "tie"),
            ("B", 25, 1, 0, "tie"),
            ("B", 5, 1, 0, "split"),
            ("B", 20, 1, 0, None),
        ]
    else:
        raise ValueError(case)
    with (
        (directory / "contigs.fna").open("w") as fasta,
        (directory / "truth.tsv").open("w") as truth,
        (directory / "bins.tsv").open("w") as bins,
    ):
        truth.write("contig\tgenome\tlength\tpurity\tn_reads\tambiguous\n")
        for i, (source, length, purity, ambiguous, bin_id) in enumerate(rows):
            fasta.write(f">c{i}\n" + "A" * length + "\n")
            truth.write(f"c{i}\t{source}\t{length}\t{purity}\t100\t{ambiguous}\n")
            if bin_id is not None:
                bins.write(f"c{i}\t{bin_id}\n")


# Frozen from Juan's kit_adapter.score_run; see
# benches/binning/tests/gradebins-v4-parity.json for input and scorer hashes.
# CI needs only the three fixtures above.
JUAN_GOLDENS = {
    "float32": {
        "normalized_total_score": 0.49999964237223793,
        "score_points": 49.99996423722379,
        "missing_loss_points": 50.00000596046359,
        "split_loss_points": 0.0,
        "contamination_loss_points": 2.9802312617732696e-05,
        "tier_counts": {
            "UHQ": 1,
            "VHQ": 1,
            "HQ": 1,
            "MQ": 0,
            "LQ": 0,
            "VLQ": 0,
            "HCN": 0,
        },
        "completeness_score_pct": 99.99997019768294,
        "contamination_score_pct": 5.9604634117251494e-06,
        "best_dominant_f1_pct": 49.99999701976812,
        "tied_bins": 0,
        "n_clean_hq": 0,
        "clean_hq_recovery": 0.0,
        "pessimistic_normalized_total_score": 0.49999964237223793,
        "assembly_bp": 16777219,
    },
    "tiers": {
        "normalized_total_score": 0.5683666666666666,
        "score_points": 56.83666666666666,
        "missing_loss_points": 26.279999999999998,
        "split_loss_points": 0.0,
        "contamination_loss_points": 16.883333333333336,
        "tier_counts": {
            "UHQ": 1,
            "VHQ": 2,
            "HQ": 3,
            "MQ": 2,
            "LQ": 0,
            "VLQ": 0,
            "HCN": 0,
        },
        "completeness_score_pct": 86.468514661112,
        "contamination_score_pct": 2.2592533247876943,
        "best_dominant_f1_pct": 79.77444685388348,
        "tied_bins": 0,
        "n_clean_hq": 0,
        "clean_hq_recovery": 0.0,
        "pessimistic_normalized_total_score": 0.5683666666666666,
        "assembly_bp": 49928,
    },
    "ties-and-unlabelled": {
        "normalized_total_score": 0.5025,
        "score_points": 50.24999999999999,
        "missing_loss_points": 41.0,
        "split_loss_points": 2.5,
        "contamination_loss_points": 6.25,
        "tier_counts": {
            "UHQ": 2,
            "VHQ": 2,
            "HQ": 2,
            "MQ": 0,
            "LQ": 1,
            "VLQ": 1,
            "HCN": 1,
        },
        "completeness_score_pct": 71.62790697674419,
        "contamination_score_pct": 11.627906976744185,
        "best_dominant_f1_pct": 62.5,
        "tied_bins": 1,
        "n_clean_hq": 1,
        "clean_hq_recovery": 0.25,
        "pessimistic_normalized_total_score": 0.315,
        "assembly_bp": 215,
    },
}


@pytest.mark.parametrize("case", JUAN_GOLDENS)
def test_gradebins_matches_juan_adapter(tmp_path, case):
    _write_parity_fixture(tmp_path, case)
    report = score_run(tmp_path, tmp_path / "bins.tsv", tmp_path, None)
    for key, expected in JUAN_GOLDENS[case].items():
        if isinstance(expected, float):
            assert report[key] == pytest.approx(expected, abs=1e-12, rel=0), key
        else:
            assert report[key] == expected, key


def test_saved_crlf_assignments(tmp_path):
    (tmp_path / "contigs.fna").write_bytes(b">c\r\nAAAA\r\n")
    (tmp_path / "truth.tsv").write_bytes(
        b"contig\tgenome\tpurity\tambiguous\r\nc\tA\t1\t0\r\n"
    )
    bins = tmp_path / "bins.tsv"
    bins.write_bytes(b"contig\tbin\r\nc\tx\r\n")
    assert score_run(tmp_path, bins, tmp_path, None)["normalized_total_score"] == 1


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__]))
