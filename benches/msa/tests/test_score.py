"""MSA scorer sanity against a hand-computed 2-family fixture.

famA (s1..s4) has three core columns and one lowercase column: the test
alignment reproduces core columns 1 and 2 exactly, shifts s3's D out of
core column 3, and the lowercase column 4 must not score.  famB (t1..t4)
has a reference covering only t1 and t2 (the scorer restricts to that
subset; t3 and t4 are ignored) and a test alignment reproducing both core
columns, written in non-input order.  A residue edit in famA's out.afa is
the integrity failure.  Run directly
(python3 benches/msa/tests/test_score.py) or via pytest."""

import importlib.util
import tempfile
from pathlib import Path

_spec = importlib.util.spec_from_file_location(
    "nbb_msa_score", Path(__file__).resolve().parents[1] / "score.py")
_module = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_module)
score_run = _module.score_run

IN_A = ">s1\nACDE\n>s2\nACDF\n>s3\nCDG\n>s4\nAC\n"
# Reference famA, 4 columns: col1 AA-A (core, 3 residues), col2 CCCC
# (core, 4), col3 DDD- (core, 3), col4 efg- (lowercase, never scored).
REF_A = ">s1\nACDe\n>s2\nACDf\n>s3\n.CDg\n>s4\nAC..\n"
# Test famA, 5 columns: cols 1 and 2 perfect; s3's D sits in test col 4
# while s1/s2's D sit in test col 3 (the shifted column); E/F land in
# test col 4 and G in col 5, so scoring col4 of the reference would
# change both Q and TC - the expected values below pin that it does not.
OUT_A = ">s1\nACDE-\n>s2\nACDF-\n>s3\n-C-DG\n>s4\nAC---\n"

IN_B = ">t1\nMKV\n>t2\nMKI\n>t3\nMKL\n>t4\nKV\n"
# Reference famB covers only t1 and t2: col1 MM (core), col2 KK (core),
# col3 vi (lowercase).
REF_B = ">t1\nMKv\n>t2\nMKi\n"
# Test famB aligns all four input sequences (extra ones ignored by the
# scorer), in an order that is not the input order.
OUT_B = ">t4\n-K-V\n>t3\nMKL-\n>t2\nMKI-\n>t1\nMKV-\n"


def _score(out_a=OUT_A, out_b=OUT_B, wall_s=2.0):
    with tempfile.TemporaryDirectory() as tmp:
        dataset = Path(tmp) / "dataset"
        private = Path(tmp) / "private"
        outdir = Path(tmp) / "work"
        for fam, fasta_in, fasta_ref, fasta_out in (
                ("famA", IN_A, REF_A, out_a), ("famB", IN_B, REF_B, out_b)):
            (dataset / fam).mkdir(parents=True)
            (private / fam).mkdir(parents=True)
            (outdir / fam).mkdir(parents=True)
            (dataset / fam / "in.fasta").write_text(fasta_in)
            (private / fam / "ref.fasta").write_text(fasta_ref)
            (outdir / fam / "out.afa").write_text(fasta_out)
        return score_run(dataset, outdir, private, wall_s)


def test_sp_tc_exact():
    r = _score()
    assert not r["failed"]
    # famA pairs per core column: col1 residues s1/s2/s4 all in test col 1
    # -> C(3,2) = 3 of 3; col2 all four in test col 2 -> 6 of 6; col3 s1/s2
    # in test col 3 but s3 in col 4 -> C(2,2) = 1 of 3; lowercase col4
    # adds nothing.  Q_A = (3+6+1)/(3+6+3) = 10/12 = 5/6.
    # famB (t1, t2 only): col1 1 of 1, col2 1 of 1 -> Q_B = 2/2 = 1.
    # sp = mean(5/6, 1) = 11/12.
    assert abs(r["sp"] - 11 / 12) < 1e-12
    # famA core columns: col1 and col2 reproduced, col3 split over two test
    # columns -> TC_A = 2/3.  famB: both core columns reproduced -> TC_B
    # = 2/2 = 1.  tc = mean(2/3, 1) = 5/6.
    assert abs(r["tc"] - 5 / 6) < 1e-12
    assert r["n_families"] == 2
    # cols_ref = famA 3 core columns + famB 2 core columns = 5.
    assert r["cols_ref"] == 5


def test_changed_residue_fails():
    # s2's third residue D -> E: ungapped out.afa residues differ from
    # in.fasta, an integrity failure naming the item and the sequence.
    r = _score(out_a=OUT_A.replace("ACDF-", "ACEF-"))
    assert not r["failed"]
    assert (r["failed_cases"], r["expected"], r["evaluated"]) == (1, 2, 2)
    assert r["per_family"]["famA"]["failed"]
    assert r["sp"] == r["tc"] == 0.5
    assert "famA" in r["reason"] and "s2" in r["reason"]
    assert "differ" in r["reason"]


if __name__ == "__main__":
    for name, func in sorted(list(globals().items())):
        if name.startswith("test_") and callable(func):
            func()
            print(f"{name} ok")
    print("PASS")


def test_reverse_sp_cross_column_joins(tmp_path):
    ref = ">a\nA-\n>b\nA-\n>c\n-C\n>d\n-C\n"
    inputs = ref.replace("-", "")
    for dirname, filename, contents in [
        ("data", "in.fasta", inputs),
        ("private", "ref.fasta", ref),
        ("work", "out.afa", ref),
    ]:
        family = tmp_path / dirname / "f"
        family.mkdir(parents=True)
        (family / filename).write_text(contents)

    def score():
        return score_run(tmp_path / "data", tmp_path / "work", tmp_path / "private", 1)

    exact = score()
    assert exact["reverse_sp"] == exact["tc"] == exact["sp"] == 1
    out = tmp_path / "work/f/out.afa"
    out.write_text(inputs)
    merged = score()
    assert merged["reverse_sp"] == 1 / 3
    assert merged["tc"] == merged["sp"] == 1
    assert merged["per_family"]["f"]["predicted_pairs"] == 6
    out.write_text(">a\nA---\n>b\n-A--\n>c\n--C-\n>d\n---C\n")
    assert score()["reverse_sp"] == 0
    out.write_text(">a\n---\n")
    assert score()["per_family"]["f"]["tc"] == 0


def test_family_validation_raises_for_ragged_ungapped_and_edited_rows(tmp_path):
    import pytest

    pred = tmp_path / "out.afa"
    inputs = {"a": "AA", "b": "A"}
    for payload in (">a\nAA\n>b\nA\n", ">a\n--\n>b\n--\n", ">a\nAG\n>b\nA-\n"):
        pred.write_text(payload)
        with pytest.raises(_module.InvalidOutputError):
            _module._prediction(pred,inputs)
