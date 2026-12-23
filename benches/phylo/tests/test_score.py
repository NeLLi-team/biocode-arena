"""Analytical rapid scoring and private collection boundary checks."""

import json
from pathlib import Path

import pytest
import tomllib

from nbb.phylo_rapid import EvaluatorError, InvalidOutputError, score_run, score_tree, summarize_studies, validate_inputs

FOCAL = {
    "schema_version": 1,
    "quartets": [
        {
            "edge_id": "edge",
            "taxa": ["a", "b", "c", "d"],
            "true_resolution": 0,
            "alternative_resolution": 1,
        }
    ],
}


def test_topology_only_public_split_recall(tmp_path):
    truth, estimate = tmp_path / "true.nwk", tmp_path / "out.nwk"
    truth.write_text("((a:1,b:1):1,(c:1,d:1):1);")
    estimate.write_text("(d:0,(b:0,a:0):0,c:0);")
    assert score_tree(truth, estimate)["rapid_quality"] == 1
    estimate.write_text("(a,b,c,d);")
    assert score_tree(truth, estimate)["rapid_quality"] == 0
    estimate.write_text("((A,b),(c,d));")
    with pytest.raises(InvalidOutputError):
        score_tree(truth, estimate)
    estimate.write_text("((a,a),(c,d));")
    with pytest.raises(InvalidOutputError):
        score_tree(truth, estimate)


def test_focal_alternatives_and_operator_errors(tmp_path):
    truth, estimate, focal = (
        tmp_path / name for name in ("true.nwk", "out.nwk", "focal.json")
    )
    truth.write_text("((a,b),(c,d));")
    focal.write_text(json.dumps(FOCAL))
    estimate.write_text("((a,c),(b,d));")
    assert score_tree(truth, estimate, focal)["quartet_counts"]["wrong_1"] == 1
    estimate.write_text("((a,d),(b,c));")
    assert score_tree(truth, estimate, focal)["quartet_counts"]["wrong_2"] == 1
    estimate.write_text("(a,b,c,d);")
    assert score_tree(truth, estimate, focal)["quartet_counts"]["unresolved"] == 1
    truth.write_text("((a,c),(b,d));")
    with pytest.raises(ValueError, match="operator"):
        score_tree(truth, estimate, focal)


def test_nonregular_or_malformed_tree_is_a_case_failure(tmp_path):
    truth, estimate = tmp_path / "truth", tmp_path / "estimate"
    truth.write_text("((a,b),(c,d));")
    estimate.symlink_to(truth)
    with pytest.raises(InvalidOutputError):
        score_tree(truth, estimate)
    estimate.unlink()
    estimate.write_text("(a,b,[unfinished")
    with pytest.raises(InvalidOutputError):
        score_tree(truth, estimate)


def test_single_internal_alignment_requires_and_scores_private_focal_truth(tmp_path):
    inputs = tmp_path / "jgi-medium-protein"
    inputs.mkdir()
    (inputs / "msa.fasta").write_text(">a\nAC\n>b\nCT\n>c\nGA\n>d\nTA\n")
    private = tmp_path / "evaluator"
    private.mkdir()
    (private / "true.nwk").write_text("((a,b),(c,d));")
    output = tmp_path / "tree"
    output.write_text("((a,b),(c,d));")
    with pytest.raises(ValueError, match="operator"):
        validate_inputs(inputs, private)
    (private / "focal.json").write_text(json.dumps(FOCAL))
    scores = score_run(inputs, output, private, 5)
    assert scores["focal_recovery"] == scores["rapid_quality"] == 1


def test_nine_ranked_datasets_and_supermatrix_contract():

    with (Path(__file__).parents[1] / "bench.toml").open("rb") as stream:
        config = tomllib.load(stream)
    cases = config["datasets"]
    assert config["bench"]["dataset_weights"] == {
        key: dataset["ranking_weight"]
        for key, dataset in config["datasets"].items()
        if dataset.get("ranking_weight")
    }
    assert [
        sum(ds["tier"] == tier for ds in cases.values())
        for tier in ("easy", "medium", "hard")
    ] == [2, 3, 4]
    assert cases["jgi-hard-supermatrix"]["sidecars"] == ["loci.tsv"]
    assert (
        sum(
            cases[name]["cap_s"] * (3 if cases[name].get("items") else 1)
            for name in config["bench"]["dataset_weights"]
        )
        == 22 * 3600
    )


def test_unrooted_splits_and_induced_quartet_on_different_tip_orders(tmp_path):
    truth, estimate, focal = (
        tmp_path / n for n in ("true.nwk", "out.nwk", "focal.json")
    )
    truth.write_text("(((a,b),e),(c,d));")
    estimate.write_text("(e,((d,c),(b,a)));")
    focal.write_text(json.dumps(FOCAL))
    assert score_tree(truth, estimate, focal)["rapid_quality"] == 1
    estimate.write_text("((a,b),e,c,d);")
    score = score_tree(truth, estimate, focal)
    assert score["true_split_recall"] == 0.5
    assert score["rapid_quality"] == 0.75


@pytest.mark.parametrize("last", [3, 5])
def test_supermatrix_boundaries_must_cover_alignment(tmp_path, last):
    inputs = tmp_path / "jgi-hard-supermatrix"
    inputs.mkdir()
    private = tmp_path / "eval"
    private.mkdir()
    (private / "true.nwk").write_text("((a,b),(c,d));")
    (private / "focal.json").write_text(json.dumps(FOCAL))
    (inputs / "msa.fasta").write_text("".join(f">{name}\nACGT\n" for name in "abcd"))
    sidecar = inputs / "loci.tsv"
    sidecar.write_text(f"locus\tstart\tend\np1\t1\t2\np2\t3\t{last}\n")
    with pytest.raises(ValueError, match="locus"):
        validate_inputs(inputs, private, ("loci.tsv",))
    sidecar.write_text("locus\tstart\tend\np1\t1\t2\np2\t3\t4\n")
    validate_inputs(inputs, private, ("loci.tsv",))


def test_reference_error_in_worker_is_an_operator_failure(tmp_path):
    dataset = tmp_path / "jgi-hard-protein"
    dataset.mkdir()
    private = tmp_path / "private"
    private.mkdir()
    (private / "true.nwk").write_text("((a,b),(c,d));")
    # Missing focal metadata is an evaluator fault even if the tool produced a tree.
    estimated = tmp_path / "estimated"
    estimated.write_text("((a,b),(c,d));")
    from nbb.score_worker import load_scorer
    worker = load_scorer(Path(__file__).resolve().parents[1])
    with pytest.raises(EvaluatorError):
        score_run(dataset, estimated, private, 0.25)
    result = worker(dataset, estimated, private, 0.25)
    assert "host_error" in result
    assert "failed" not in result
    (private / "focal.json").write_text(json.dumps(FOCAL))
    result = score_run(dataset, estimated, private, 0.25)
    assert result["focal_recovery"] == 1
    assert "quartet_counts" not in result


@pytest.mark.parametrize("tail", [" (", " trailing", " [unfinished"])
def test_incomplete_suffix_invalidates_only_the_estimate(tmp_path, tail):
    truth = tmp_path / "true.nwk"
    estimated = tmp_path / "out.nwk"
    newick = "((a,b),(c,d));"
    truth.write_text(newick)
    estimated.write_text(newick + tail)
    with pytest.raises(InvalidOutputError):
        score_run(tmp_path, estimated, tmp_path, 1)
    from nbb.score_worker import load_scorer
    worker = load_scorer(Path(__file__).resolve().parents[1])
    assert worker(tmp_path, estimated, tmp_path, 1)["failed"] is True
    truth.write_text(newick + tail)
    with pytest.raises(EvaluatorError):
        score_run(tmp_path, estimated, tmp_path, 1)


def test_trailing_nested_comment_and_quoted_semicolon_are_valid(tmp_path):
    tree = tmp_path / "true.nwk"
    tree.write_text("(('a;b',b),(c,d)); [comment [with ;] after tree]")
    assert score_tree(tree, tree)["rapid_quality"] == 1


def test_empirical_scores_weight_studies_and_charge_failed_items(tmp_path):
    dataset = tmp_path / "inputs" / "published-hard-empirical-phylogenies"
    private = tmp_path / "private" / dataset.name
    output = tmp_path / "estimates"
    names = ["empirical-coleman", "empirical-kay", "empirical-martijn"]
    runs = {}
    for name in names:
        (dataset / name).mkdir(parents=True)
        (private / name).mkdir(parents=True)
        (output / name).mkdir(parents=True)
        (dataset / name / "msa.fasta").write_text(
            "".join(f">{n}\nWY\n" for n in "abcde")
        )
        (private / name / "true.nwk").write_text("((a,b),e,(c,d));")
        groups = {"first": ["a", "b"]}
        if name == "empirical-kay":
            groups["second"] = ["c", "d"]
        (private / name / "critical-groups.json").write_text(json.dumps(groups))
        (output / name / "out.nwk").write_text("((a,b),c,d,e);")
        runs[name] = {"status": "ok", "wall_s": 2, "cap_s": 3600}
    validate_inputs(dataset, private)
    runs["empirical-coleman"]["status"] = "timeout"
    scores = score_run(dataset, output, private, 6)
    result = summarize_studies(scores["studies"], runs)
    assert result["rapid_quality"] == pytest.approx(
        (0 + (2 / 3 + 1 / 2) / 2 + (2 / 3 + 1) / 2) / 3
    )
    assert result["ranking_inference_s"] == 3604
    assert result["failed_cases"] == 1
    assert not result["failed"]
    (private / "empirical-kay/critical-groups.json").write_text('{"bad":["a","c"]}')
    with pytest.raises(ValueError, match="operator"):
        validate_inputs(dataset, private)


@pytest.mark.parametrize(
    ("estimate", "quality", "nrf", "extra", "unresolved", "resolved"),
    [
        ("((a,b),(c,d));", 1, 0, 0, 0, 1),
        ("(a,b,c,d);", 1 / 6, 1, 0, 1, 0),
        ("((a,d),(b,c));", 0, 1, 1, 0, 1),
    ],
)
def test_full_tree_and_focal_null(
    tmp_path, estimate, quality, nrf, extra, unresolved, resolved
):
    ref, pred, focal = [tmp_path / n for n in ("truth", "out", "focal")]
    ref.write_text("((a,b),(c,d));")
    pred.write_text(estimate)
    focal.write_text(json.dumps(FOCAL))
    m = score_tree(ref, pred, focal)
    assert m["rapid_quality"] == quality
    assert m["full_tree_nrf"] == 1 - m["bipartition_f1"] == nrf
    assert m["resolved_fraction"] == resolved
    assert (
        m["extra_incorrect_splits"] == extra
        and m["focal_unresolved_count"] == unresolved
    )


def test_two_stars_have_zero_symmetric_distance(tmp_path):
    tree = tmp_path / "star.nwk"
    tree.write_text("(a,b,c,d);")
    assert score_tree(tree,tree)["full_tree_nrf"] == 0
