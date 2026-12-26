"""Behavioral tests for Homology v2 scorer (benches/homology/score.py).

Verifies symmetric multi-domain + SCOPe `.0` pair classification, self-accession
exclusion in numerators and denominators, homologous-fold exceptions (including
c.5), empty-fold ignored real pairs, exact expected tie handling for both AUC1
and CVE, E-value ranking with 0.0 underflow tie-breaking, and strict contract
enforcement (4,000-hit budget, contiguous blocks, finite values).
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import math
import random
import tempfile
from pathlib import Path
from typing import ClassVar

import pytest

_SPEC = importlib.util.spec_from_file_location(
    "nbb_homology_score",
    Path(__file__).resolve().parents[1] / "score.py",
)
assert _SPEC is not None
assert _SPEC.loader is not None
_MOD = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(_MOD)
def score_run(*args, **kwargs):
    return _MOD.score_run_detailed(*args, **kwargs)[0]


score_run_detailed = _MOD.score_run_detailed
oracle_ceilings = _MOD.oracle_ceilings

HEADER = ("id", "families", "superfamilies", "folds", "kind", "accession")


def test_empty_decoy_rows_share_storage(tmp_path: Path) -> None:
    """Millions of unlabelled decoys need only one immutable row value."""
    path = tmp_path / "truth.tsv"
    header = "\t".join(HEADER) + "\n"
    path.write_text(
        header + "a\t\t\t\tdecoy\t\nb\t\t\t\tdecoy\t\nc\t\t\t\tdecoy\tACC\n"
    )
    meta = _MOD.TruthMeta(4000, ".0", {})
    rows = _MOD.read_truth(path, meta)
    assert rows["a"] is rows["b"]
    assert rows["a"].accession == ""
    assert rows["c"].accession == "ACC"
    path.write_text(header + "a\tfamily\t\t\tdecoy\t\n")
    with pytest.raises(ValueError, match="empty labels"):
        _MOD.read_truth(path, meta)


def _run_fixture(
    *,
    queries: list[str],
    db_ids: list[str],
    truth_rows: list[tuple[str, str, str, str, str, str]],
    hits: list[tuple[str, str, str, str]],
    meta: dict | None = None,
    wall_s: float | None = 2.0,
    detailed: bool = False,
) -> dict | tuple[dict, dict]:
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        ds = root / "dataset"
        priv = root / "private"
        ds.mkdir()
        priv.mkdir()
        (ds / "queries.faa").write_text(
            "".join(f">{q}\nMKVLVTGANG\n" for q in queries),
            encoding="utf-8",
        )
        (ds / "db.faa").write_text(
            "".join(f">{t}\nMKVLVTGANG\n" for t in db_ids),
            encoding="utf-8",
        )
        lines = ["\t".join(HEADER) + "\n"] + ["\t".join(r) + "\n" for r in truth_rows]
        (priv / "truth.tsv").write_text("".join(lines), encoding="utf-8")
        (priv / "truth_meta.json").write_text(
            json.dumps(meta or {}),
            encoding="utf-8",
        )
        out = root / "hits.tsv"
        out.write_text(
            "".join("\t".join(h) + "\n" for h in hits),
            encoding="utf-8",
        )
        scorer = score_run_detailed if detailed else score_run
        return scorer(ds, out, priv, wall_s)


def test_multidomain_and_dot0_symmetric_classifier() -> None:
    """Verify SCOPe .0, mixed multi-domain, self-accession, and fold exceptions."""
    meta = {
        "max_hits_per_query": 4000,
        "unclassified_family_suffix": ".0",
        "homologous_fold_groups": [
            ["b.66", "b.67", "b.68", "b.69", "b.70"],
            ["c.2", "c.3", "c.4", "c.5", "c.27", "c.28", "c.30", "c.31"],
        ],
    }
    truth = [
        # Queries (q1 shares parent accession P1 with t_self)
        ("q1", "a.1.1.1;b.1.1.0", "a.1.1;b.1.1", "a.1;b.1", "real", "P1"),
        ("q2", "a.1.1.1;a.1.1.0", "a.1.1", "a.1", "real", "P2"),
        ("q3", "c.2.1.1", "c.2.1", "c.2", "real", "P3"),
        # DB targets
        ("t_self", "a.1.1.1;z.9.9.9", "a.1.1;z.9.9", "a.1;z.9", "real", "P1"),
        ("t_fam", "a.1.1.1;z.9.9.9", "a.1.1;z.9.9", "a.1;z.9", "real", "P10"),
        ("t_a2", "a.1.1.2", "a.1.1", "a.1", "real", "P11"),
        ("t_b2", "b.1.1.2", "b.1.1", "b.1", "real", "P12"),
        ("t_a2_b0", "a.1.1.2;b.1.1.0", "a.1.1;b.1.1", "a.1;b.1", "real", "P13"),
        ("t_fold", "a.1.2.1", "a.1.2", "a.1", "real", "P14"),
        ("t_c5", "c.5.1.1", "c.5.1", "c.5", "real", "P15"),
        ("t_c2_fam", "c.2.1.1", "c.2.1", "c.2", "real", "P16"),
        ("t_decoy", "", "", "", "decoy", ""),
        ("t_trap", "", "", "", "trap", ""),
    ]
    db_ids = [r[0] for r in truth if r[0].startswith("t_")]
    hits = [
        # q1 hits: self-accession skipped, then t_fam (fam+hom), t_a2 (sf+hom),
        # t_b2 (hom only; B.0 on query side makes sf ambiguous!), t_a2_b0 (hom only;
        # shared B has .0 so sf is ambiguous!), t_fold (fold), then t_trap (FP).
        ("q1", "t_self", "1e-90", "300"),
        ("q1", "t_fam", "1e-50", "200"),
        ("q1", "t_a2", "1e-40", "160"),
        ("q1", "t_b2", "1e-30", "140"),
        ("q1", "t_a2_b0", "1e-20", "120"),
        ("q1", "t_fold", "1e-10", "80"),
        ("q1", "t_trap", "1e-05", "50"),
        # q2 = {a.1.1.1, a.1.1.0}: t_a2 is ambiguous (q2 has .0 in a.1.1).
        # Family TPs: t_self, t_fam (2). Superfamily TPs: 0 (all ambiguous).
        # Homolog TPs: t_self, t_fam, t_a2, t_a2_b0 (4).
        ("q2", "t_self", "1e-50", "200"),
        ("q2", "t_fam", "1e-45", "190"),
        ("q2", "t_a2", "1e-35", "150"),
        ("q2", "t_decoy", "1e-10", "70"),
        # q3 = c.2.1.1: t_c5 is in Rossmann exception group (c.2..c.5), so hitting
        # t_c5 first must be ignored (neither FP nor Fold TP).
        ("q3", "t_c5", "1e-20", "110"),
        ("q3", "t_c2_fam", "1e-15", "95"),
        ("q3", "t_decoy", "1e-05", "40"),
    ]
    res = _run_fixture(
        queries=["q1", "q2", "q3"],
        db_ids=db_ids,
        truth_rows=truth,
        hits=hits,
        meta=meta,
    )
    assert not res["failed"], res
    # Family: q1 -> 1/1 (t_self excluded), q2 -> 2/2, q3 -> 1/1 -> mean 1.0
    assert math.isclose(res["auc1_family"], 1.0, abs_tol=1e-12)
    # Superfamily: q1 -> 1/1 (t_a2 only), q2/q3 excluded -> mean 1.0
    assert math.isclose(res["auc1_superfamily"], 1.0, abs_tol=1e-12)
    # Fold: q1 -> 1/1 (t_fold), q2 -> 0/1, q3 excluded (t_c5 ignored) -> mean 0.5
    assert math.isclose(res["auc1_fold"], 0.5, abs_tol=1e-12)
    # Homolog: q1 -> 4/4, q2 -> 3/4, q3 -> 1/1 -> mean (1 + 0.75 + 1)/3
    assert math.isclose(res["auc1_homolog"], (1.0 + 0.75 + 1.0) / 3.0, abs_tol=1e-12)
    # Trap first-FP fraction: q1=1, q2=0, q3=0 -> 1/3
    assert math.isclose(res["trap_first_fp_frac"], 1.0 / 3.0, abs_tol=1e-12)


def test_empty_fold_real_pairs_ignored() -> None:
    """Real pairs with empty fold set (unverified Pfam) are ignored, not FP."""
    truth = [
        ("q1", "PF0001", "CL0001", "", "real", "Q1"),
        ("t_other_clan", "PF0002", "CL0002", "", "real", "T1"),
        ("t_tp", "PF0001", "CL0001", "", "real", "T2"),
        ("t_decoy", "", "", "", "decoy", ""),
    ]
    hits = [
        ("q1", "t_other_clan", "1e-30", "130"),
        ("q1", "t_tp", "1e-20", "100"),
        ("q1", "t_decoy", "1e-05", "40"),
    ]
    res = _run_fixture(
        queries=["q1"],
        db_ids=["t_other_clan", "t_tp", "t_decoy"],
        truth_rows=truth,
        hits=hits,
    )
    assert not res["failed"], res
    assert math.isclose(res["auc1_homolog"], 1.0, abs_tol=1e-12)
    assert math.isclose(res["auc1_family"], 1.0, abs_tol=1e-12)


def test_detailed_per_query_values_match_aggregates() -> None:
    """Per-query AUC1 values average to the aggregates; ineligible levels are None."""
    truth = [
        ("q1", "PF0001", "CL0001", "", "real", "Q1"),
        ("q2", "PF0003", "CL0003", "", "real", "Q2"),
        ("t1", "PF0001", "CL0001", "", "real", "T1"),
        ("t2", "PF0001", "CL0001", "", "real", "T2"),
        ("t3", "PF0003", "CL0003", "", "real", "T3"),
        ("t_decoy", "", "", "", "decoy", ""),
    ]
    hits = [
        ("q1", "t1", "1e-20", "100"),
        ("q1", "t_decoy", "1e-05", "40"),
        ("q1", "t2", "1e-02", "20"),
        ("q2", "t3", "1e-10", "60"),
    ]
    res, per_query = _run_fixture(
        queries=["q1", "q2"],
        db_ids=["t1", "t2", "t3", "t_decoy"],
        truth_rows=truth,
        hits=hits,
        detailed=True,
    )
    assert not res["failed"], res
    assert per_query["q1"]["auc1_family"] == pytest.approx(0.5)
    assert per_query["q2"]["auc1_family"] == pytest.approx(1.0)
    assert per_query["q1"]["auc1_fold"] is None
    assert res["auc1_family"] == pytest.approx(0.75)


def test_expected_tie_math_auc1_and_cve_agree() -> None:
    """Tied (2 TP, 2 FP) gives AUC1=1/3, CVE area=1/3, and recall@EPQ1=2/3."""
    truth = [
        ("q1", "f1", "s1", "l1", "real", "Q1"),
        ("t1", "f1", "s1", "l1", "real", "T1"),
        ("t2", "f1", "s1", "l1", "real", "T2"),
        ("d1", "", "", "", "decoy", ""),
        ("d2", "", "", "", "trap", ""),
    ]
    # All 4 hits tied at identical (evalue, bitscore); verify order invariance.
    hits_a = [
        ("q1", "t1", "1e-10", "50"),
        ("q1", "t2", "1e-10", "50"),
        ("q1", "d1", "1e-10", "50"),
        ("q1", "d2", "1e-10", "50"),
    ]
    hits_b = list(reversed(hits_a))
    res_a = _run_fixture(
        queries=["q1"],
        db_ids=["t1", "t2", "d1", "d2"],
        truth_rows=truth,
        hits=hits_a,
    )
    res_b = _run_fixture(
        queries=["q1"],
        db_ids=["t1", "t2", "d1", "d2"],
        truth_rows=truth,
        hits=hits_b,
    )
    assert not res_a["failed"]
    assert not res_b["failed"]
    # Expected TPs before 1st FP = 2 / (2 + 1) = 2/3 -> AUC1 = 1/3
    assert math.isclose(res_a["auc1_homolog"], 1.0 / 3.0, abs_tol=1e-12)
    assert math.isclose(res_b["auc1_homolog"], 1.0 / 3.0, abs_tol=1e-12)
    # Discrete expected CVE over EPQ in [0, 1]: area = 1/3, recall@EPQ1 = 2/3.
    assert math.isclose(res_a["cve_auc_epq1"], 1.0 / 3.0, abs_tol=1e-12)
    assert math.isclose(res_b["cve_auc_epq1"], 1.0 / 3.0, abs_tol=1e-12)
    assert math.isclose(res_a["cve_epq1"], 2.0 / 3.0, abs_tol=1e-12)
    assert math.isclose(res_a["cve_epq001"], 1.0 / 3.0, abs_tol=1e-12)
    # Fractional trap first-FP share: 1 trap / 2 FPs in first-FP tie group = 0.5
    assert math.isclose(res_a["trap_first_fp_frac"], 0.5, abs_tol=1e-12)


def test_cve_flat_extension_and_evalue_zero_tiebreak() -> None:
    """E=0.0 tie-breaks by bitscore desc; short output extends flat to EPQ=1."""
    truth = [
        ("q1", "f1", "s1", "l1", "real", "Q1"),
        ("q2", "f2", "s2", "l2", "real", "Q2"),
        ("t1", "f1", "s1", "l1", "real", "T1"),
        ("t2", "f2", "s2", "l2", "real", "T2"),
        ("d1", "", "", "", "decoy", ""),
    ]
    # q1 reports t1 at E=0.0, bs=400 and d1 at E=0.0, bs=100;
    # q2 reports nothing. Total FPs = 1 across 2 eligible queries (EPQ = 0.5).
    hits = [
        ("q1", "t1", "0.0", "400"),
        ("q1", "d1", "0.0", "100"),
    ]
    res = _run_fixture(
        queries=["q1", "q2"],
        db_ids=["t1", "t2", "d1"],
        truth_rows=truth,
        hits=hits,
    )
    assert not res["failed"], res
    # Re-sorted by (ev, -bs): t1 beats d1 -> q1 AUC1 = 1.0, q2 = 0.0 -> 0.5
    assert math.isclose(res["auc1_homolog"], 0.5, abs_tol=1e-12)
    # CVE: recall=0.5 at FP=0..1, extends flat to EPQ=1.0 -> area = 0.5
    assert math.isclose(res["cve_auc_epq1"], 0.5, abs_tol=1e-12)
    assert math.isclose(res["cve_epq001"], 0.5, abs_tol=1e-12)
    assert math.isclose(res["cve_epq1"], 0.5, abs_tol=1e-12)
    # Empirical FPEPQ at E<=0.01: 1 FP (E=0.0) / 2 queries = 0.5
    assert math.isclose(res["fpepq_e001"], 0.5, abs_tol=1e-12)


def test_cve_tp_only_jump_between_fps() -> None:
    """TP-only groups between FPs raise recall@EPQ1 under discrete convention."""
    truth = [
        ("q1", "f1", "s1", "l1", "real", "Q1"),
        ("t1", "f1", "s1", "l1", "real", "T1"),
        ("t2", "f1", "s1", "l1", "real", "T2"),
        ("d1", "", "", "", "decoy", ""),
        ("d2", "", "", "", "decoy", ""),
    ]
    # Order: t1 (0 FP), d1 (1st FP), t2 (still <= 1 FP!), d2 (2nd FP)
    hits = [
        ("q1", "t1", "1e-30", "120"),
        ("q1", "d1", "1e-20", "100"),
        ("q1", "t2", "1e-10", "80"),
        ("q1", "d2", "1e-05", "50"),
    ]
    res = _run_fixture(
        queries=["q1"],
        db_ids=["t1", "t2", "d1", "d2"],
        truth_rows=truth,
        hits=hits,
    )
    assert not res["failed"], res
    assert math.isclose(res["auc1_homolog"], 0.5, abs_tol=1e-12)
    assert math.isclose(res["cve_auc_epq1"], 0.5, abs_tol=1e-12)
    assert math.isclose(res["cve_epq1"], 1.0, abs_tol=1e-12)


def test_strict_contract_enforcement() -> None:
    """Reject >max_hits, non-contiguous blocks, unknown self target, bad floats."""
    truth = [
        ("q1", "f1", "s1", "l1", "real", "Q1"),
        ("q2", "f1", "s1", "l1", "real", "Q2"),
        ("t1", "f1", "s1", "l1", "real", "T1"),
        ("t2", "f1", "s1", "l1", "real", "T2"),
        ("t3", "f1", "s1", "l1", "real", "T3"),
    ]
    db = ["t1", "t2", "t3"]

    # Budget violation (>2 hits/query)
    res_cap = _run_fixture(
        queries=["q1", "q2"],
        db_ids=db,
        truth_rows=truth,
        hits=[
            ("q1", "t1", "1e-30", "120"),
            ("q1", "t2", "1e-20", "100"),
            ("q1", "t3", "1e-10", "80"),
        ],
        meta={"max_hits_per_query": 2},
    )
    assert res_cap["failed"]
    assert "budget" in res_cap["reason"].lower()

    # Non-contiguous blocks
    res_noncontig = _run_fixture(
        queries=["q1", "q2"],
        db_ids=db,
        truth_rows=truth,
        hits=[
            ("q1", "t1", "1e-30", "120"),
            ("q2", "t1", "1e-30", "120"),
            ("q1", "t2", "1e-20", "100"),
        ],
    )
    assert res_noncontig["failed"]
    assert "contiguous" in res_noncontig["reason"].lower()

    # Emitting q1 -> q1 when q1 is absent from db.faa must fail validation.
    res_self_absent = _run_fixture(
        queries=["q1"],
        db_ids=db,
        truth_rows=truth,
        hits=[("q1", "q1", "0.0", "500")],
    )
    assert res_self_absent["failed"]
    assert "unknown target" in res_self_absent["reason"].lower()

    # NaN / inf / negative evalue
    for bad_ev, bad_bs in [("nan", "50"), ("1e-5", "inf"), ("-0.1", "50")]:
        res_bad = _run_fixture(
            queries=["q1"],
            db_ids=db,
            truth_rows=truth,
            hits=[("q1", "t1", bad_ev, bad_bs)],
        )
        assert res_bad["failed"], (bad_ev, bad_bs)


def test_cve_heap_pruning_matches_unpruned_random() -> None:
    """Verify (N_elig+1)-FP heap pruning matches unpruned CVE with heavy ties."""
    rng = random.Random(2026)
    n_q = 6
    queries = [f"q{i}" for i in range(n_q)]
    truth = [(f"q{i}", f"f{i}", f"s{i}", f"l{i}", "real", f"Q{i}") for i in range(n_q)]
    db: list[str] = []
    for i in range(n_q):
        for k in range(3):
            tid = f"t{i}_{k}"
            db.append(tid)
            truth.append((tid, f"f{i}", f"s{i}", f"l{i}", "real", f"T{i}_{k}"))
    for d in range(15):
        did = f"d{d}"
        db.append(did)
        truth.append((did, "", "", "", "decoy", ""))

    # Generate 18 hits/query with coarse E-values & bitscores to force many ties.
    ev_pool = ["0.0", "1e-10", "1e-5", "0.01", "0.1", "1.0", "10.0"]
    bs_pool = ["100", "50", "50", "30"]
    hits = [
        (q, tid, rng.choice(ev_pool), rng.choice(bs_pool))
        for q in queries
        for tid in rng.sample(db, 18)
    ]

    hits.sort(key=lambda h: (h[0], float(h[2]), -float(h[3])))
    res = _run_fixture(queries=queries, db_ids=db, truth_rows=truth, hits=hits)
    assert not res["failed"], res

    # Brute-force unpruned reference on identical hits (cross-fold targets are FPs too).
    hom_denoms = dict.fromkeys(queries, 3)
    unpruned = _MOD._CveTracker(hom_denoms)
    unpruned.cap = 10**9
    for q, tid, ev_s, bs_s in hits:
        is_tp = tid.startswith(f"t{q[1:]}_")
        is_fp = not is_tp
        unpruned.record(
            ev=float(ev_s), bs=float(bs_s), query=q, is_hom_tp=is_tp, is_fp=is_fp
        )
    ref_auc, ref_001, ref_1 = _MOD._compute_cve(unpruned)
    assert math.isclose(res["cve_auc_epq1"], ref_auc, abs_tol=1e-12)
    assert math.isclose(res["cve_epq001"], ref_001, abs_tol=1e-12)
    assert math.isclose(res["cve_epq1"], ref_1, abs_tol=1e-12)


def test_non_real_truth_row_rejects_labels() -> None:
    """Decoy, trap, and probe rows must carry empty family/sf/fold labels."""
    with pytest.raises(ValueError, match="empty labels"):
        _run_fixture(
            queries=["q1"],
            db_ids=["d1"],
            truth_rows=[
                ("q1", "f1", "s1", "l1", "real", ""),
                ("d1", "f1", "s1", "l1", "decoy", ""),
            ],
            hits=[("q1", "d1", "1e-5", "40")],
        )


def test_cve_tracker_compacts_adversarial_decreasing_evalues() -> None:
    """Decreasing-E-value FP streams must stay memory-bounded and exact."""
    hom_denoms = {f"q{i}": 1 for i in range(100)}
    tracker = _MOD._CveTracker(hom_denoms)
    unpruned = _MOD._CveTracker(hom_denoms)
    unpruned.cap = 10**9

    # Feed 25,000 strictly decreasing FPs + 50 TPs so heap cutoff tightens continuously.
    for idx in range(25000):
        ev = float(25000 - idx)
        bs = 10.0 + idx * 0.001
        q = f"q{idx % 100}"
        tracker.record(ev=ev, bs=bs, query=q, is_hom_tp=False, is_fp=True)
        unpruned.record(ev=ev, bs=bs, query=q, is_hom_tp=False, is_fp=True)
    for i in range(50):
        tracker.record(ev=0.5, bs=80.0, query=f"q{i}", is_hom_tp=True, is_fp=False)
        unpruned.record(ev=0.5, bs=80.0, query=f"q{i}", is_hom_tp=True, is_fp=False)

    assert len(tracker.retained) <= 5000
    assert _MOD._compute_cve(tracker) == pytest.approx(
        _MOD._compute_cve(unpruned), abs=1e-12
    )


def test_oracle_ceilings_cap_possible_hits(tmp_path: Path) -> None:
    """A query with more true hits than the budget has ceiling budget / possible."""
    ds = tmp_path / "dataset"
    priv = tmp_path / "private"
    ds.mkdir()
    priv.mkdir()
    targets = [f"t{i}" for i in range(4)]
    (ds / "queries.faa").write_text(">q1\nMKV\n>q2\nMKV\n", encoding="utf-8")
    (ds / "db.faa").write_text(
        "".join(f">{t}\nMKV\n" for t in targets), encoding="utf-8"
    )
    rows = [
        ("q1", "a.1.1.1", "a.1.1", "a.1", "real", "Q1"),
        ("q2", "b.1.1.1", "b.1.1", "b.1", "real", "Q2"),
        ("t0", "a.1.1.1", "a.1.1", "a.1", "real", "T0"),
        ("t1", "a.1.1.1", "a.1.1", "a.1", "real", "T1"),
        ("t2", "a.1.1.1", "a.1.1", "a.1", "real", "T2"),
        ("t3", "b.1.1.1", "b.1.1", "b.1", "real", "T3"),
    ]
    lines = ["\t".join(HEADER) + "\n"] + ["\t".join(r) + "\n" for r in rows]
    (priv / "truth.tsv").write_text("".join(lines), encoding="utf-8")
    (priv / "truth_meta.json").write_text(
        json.dumps({"max_hits_per_query": 2}), encoding="utf-8"
    )
    ceilings = oracle_ceilings(ds, priv)
    # q1: 3 family hits, budget 2 -> 2/3; q2: 1 hit -> 1.0; mean 5/6.
    assert ceilings["auc1_family"] == pytest.approx(5 / 6)
    assert ceilings["auc1_fold"] is None
    assert ceilings["n_eligible_auc1_family"] == 2
    assert ceilings["n_eligible_auc1_fold"] == 0
    assert ceilings["n_real_queries"] == 2


def test_non_utf8_hits_are_a_failed_run(tmp_path: Path) -> None:
    """Invalid bytes in hits.tsv give a failed result, not an exception."""
    ds = tmp_path / "dataset"
    priv = tmp_path / "private"
    ds.mkdir()
    priv.mkdir()
    (ds / "queries.faa").write_text(">q1\nMKV\n", encoding="utf-8")
    (ds / "db.faa").write_text(">t1\nMKV\n", encoding="utf-8")
    rows = [("q1", "a.1.1.1", "a.1.1", "a.1", "real", "Q1")]
    rows.append(("t1", "a.1.1.1", "a.1.1", "a.1", "real", "T1"))
    lines = ["\t".join(HEADER) + "\n"] + ["\t".join(r) + "\n" for r in rows]
    (priv / "truth.tsv").write_text("".join(lines), encoding="utf-8")
    (priv / "truth_meta.json").write_text("{}", encoding="utf-8")
    hits = tmp_path / "hits.tsv"
    hits.write_bytes(b"q1\tt1\t1e-5\t40\xff\n")
    res = score_run(ds, hits, priv, 1.0)
    assert res["failed"]
    assert "UTF-8" in res["reason"]


def _bare_case(tmp_path: Path) -> tuple[Path, Path, Path]:
    """Write a one-query case whose private directory has truth.tsv only."""
    ds = tmp_path / "dataset"
    priv = tmp_path / "private"
    ds.mkdir()
    priv.mkdir()
    (ds / "queries.faa").write_text(">q1\nMKV\n", encoding="utf-8")
    (ds / "db.faa").write_text(">t1\nMKV\n", encoding="utf-8")
    rows = [
        ("q1", "a.1.1.1", "a.1.1", "a.1", "real", "Q1"),
        ("t1", "a.1.1.1", "a.1.1", "a.1", "real", "T1"),
    ]
    lines = ["\t".join(HEADER) + "\n"] + ["\t".join(r) + "\n" for r in rows]
    (priv / "truth.tsv").write_text("".join(lines), encoding="utf-8")
    hits = tmp_path / "hits.tsv"
    hits.write_text("q1\tt1\t1e-5\t40\n", encoding="utf-8")
    return ds, priv, hits


def test_missing_truth_meta_is_an_error_not_a_default(tmp_path: Path) -> None:
    """An evaluator without truth_meta.json must not fall back to defaults."""
    ds, priv, hits = _bare_case(tmp_path)
    with pytest.raises(FileNotFoundError, match=r"truth_meta\.json"):
        score_run(ds, hits, priv, 1.0)
    with pytest.raises(FileNotFoundError, match=r"truth_meta\.json"):
        oracle_ceilings(ds, priv)
    (priv / "truth_meta.json").write_text("{}", encoding="utf-8")
    assert score_run(ds, hits, priv, 1.0)["auc1_family"] == 1.0


def _two_family_case(tmp_path: Path, *, truth_rows: int) -> tuple[Path, Path, Path]:
    """One query, two same-family database targets; truth may omit the second."""
    ds = tmp_path / "dataset"
    priv = tmp_path / "private"
    ds.mkdir(parents=True)
    priv.mkdir(parents=True)
    (ds / "queries.faa").write_text(">q1\nMKV\n", encoding="utf-8")
    (ds / "db.faa").write_text(">t1\nMKV\n>t2\nMKV\n", encoding="utf-8")
    rows = [
        ("q1", "a.1.1.1", "a.1.1", "a.1", "real", "Q1"),
        ("t1", "a.1.1.1", "a.1.1", "a.1", "real", "T1"),
        ("t2", "a.1.1.1", "a.1.1", "a.1", "real", "T2"),
    ][:truth_rows]
    lines = ["\t".join(HEADER) + "\n"] + ["\t".join(r) + "\n" for r in rows]
    (priv / "truth.tsv").write_text("".join(lines), encoding="utf-8")
    (priv / "truth_meta.json").write_text("{}", encoding="utf-8")
    hits = tmp_path / "hits.tsv"
    hits.write_text("q1\tt1\t1e-5\t40\n", encoding="utf-8")
    return ds, priv, hits


def test_database_ids_without_a_truth_row_cannot_inflate_the_score(
    tmp_path: Path,
) -> None:
    """Dropping a target from truth.tsv used to raise AUC1 from 0.5 to 1.0."""
    ds, priv, hits = _two_family_case(tmp_path, truth_rows=3)
    assert score_run(ds, hits, priv, 1.0)["auc1_family"] == 0.5
    ds, priv, hits = _two_family_case(tmp_path / "short", truth_rows=2)
    with pytest.raises(FileNotFoundError, match=r"lacks 1 database ID") as raised:
        score_run(ds, hits, priv, 1.0)
    assert Path(raised.value.filename).parent == priv
    with pytest.raises(FileNotFoundError, match=r"lacks 1 database ID"):
        oracle_ceilings(ds, priv)


def test_extra_truth_rows_are_allowed_for_a_database_slice(tmp_path: Path) -> None:
    """The 1M slice shares the truth of its 6.75M parent."""
    ds, priv, hits = _two_family_case(tmp_path, truth_rows=3)
    (ds / "db.faa").write_text(">t1\nMKV\n", encoding="utf-8")
    assert score_run(ds, hits, priv, 1.0)["auc1_family"] == 1.0


def test_scorer_declares_its_generation() -> None:
    assert _MOD.SCORING_VERSION == "2.1.0"


def _receipt_case(tmp_path: Path) -> tuple[Path, Path]:
    ds, priv, _ = _two_family_case(tmp_path, truth_rows=3)
    _MOD.write_receipt(ds, priv)
    return ds, priv


def test_receipt_lists_hashes_sizes_and_counts_of_the_four_files(
    tmp_path: Path,
) -> None:
    ds, priv = _receipt_case(tmp_path)
    receipt = json.loads((priv / "completeness.json").read_text(encoding="utf-8"))
    assert receipt["scorer_version"] == "2.0.0"
    assert receipt["n_ids"] == {"queries": 1, "db": 2, "truth": 3}
    assert set(receipt["files"]) == {
        "queries.faa",
        "db.faa",
        "truth.tsv",
        "truth_meta.json",
    }
    assert receipt["files"]["db.faa"]["size"] == (ds / "db.faa").stat().st_size
    assert len(receipt["files"]["truth.tsv"]["sha256"]) == 64
    _MOD.check_inputs(ds, priv)


def test_a_missing_database_id_is_rejected_when_the_receipt_is_built(
    tmp_path: Path,
) -> None:
    ds, priv, _ = _two_family_case(tmp_path, truth_rows=2)
    with pytest.raises(FileNotFoundError, match="lacks 1 database ID"):
        _MOD.write_receipt(ds, priv)
    assert not (priv / "completeness.json").exists()


def test_a_missing_query_is_rejected_when_the_receipt_is_built(tmp_path: Path) -> None:
    ds, priv, _ = _two_family_case(tmp_path, truth_rows=3)
    (ds / "queries.faa").write_text(">q1\nMKV\n>q9\nMKV\n>q8\nMKV\n", encoding="utf-8")
    with pytest.raises(FileNotFoundError, match="lacks 2 queries"):
        _MOD.write_receipt(ds, priv)


def test_a_truncated_truth_row_is_rejected_when_the_receipt_is_built(
    tmp_path: Path,
) -> None:
    ds, priv, _ = _two_family_case(tmp_path, truth_rows=3)
    with (priv / "truth.tsv").open("a", encoding="utf-8") as handle:
        handle.write("t3\n")
    with pytest.raises(ValueError, match="expected 6 columns"):
        _MOD.write_receipt(ds, priv)


def test_ids_follow_the_scorers_whitespace_rules(tmp_path: Path) -> None:
    """Padding around a truth ID is stripped by the scorer and by the receipt alike."""
    ds, priv, hits = _two_family_case(tmp_path, truth_rows=3)
    rows = (priv / "truth.tsv").read_text(encoding="utf-8").replace("q1\t", "q1 \t", 1)
    (priv / "truth.tsv").write_text(rows, encoding="utf-8")
    _MOD.write_receipt(ds, priv)
    _MOD.check_inputs(ds, priv)
    assert score_run(ds, hits, priv, 1.0)["auc1_family"] == 0.5


@pytest.mark.parametrize(
    "name", ["queries.faa", "db.faa", "truth.tsv", "truth_meta.json"]
)
def test_check_inputs_refuses_a_size_that_differs_from_the_receipt(
    tmp_path: Path, name: str
) -> None:
    ds, priv = _receipt_case(tmp_path)
    path = (priv if name.startswith("truth") else ds) / name
    path.write_bytes(path.read_bytes() + b" ")
    with pytest.raises(FileNotFoundError, match="differs in size"):
        _MOD.check_inputs(ds, priv)


@pytest.mark.parametrize(
    "missing",
    [
        ("dataset", "queries.faa"),
        ("dataset", "db.faa"),
        ("private", "truth.tsv"),
        ("private", "truth_meta.json"),
        ("private", "completeness.json"),
    ],
)
def test_check_inputs_requires_the_files_and_the_receipt(
    tmp_path: Path, missing: tuple[str, str]
) -> None:
    ds, priv = _receipt_case(tmp_path)
    (tmp_path / missing[0] / missing[1]).unlink()
    with pytest.raises(FileNotFoundError, match="evaluator is incomplete"):
        _MOD.check_inputs(ds, priv)


def test_check_inputs_refuses_a_receipt_of_another_scorer_generation(
    tmp_path: Path,
) -> None:
    ds, priv = _receipt_case(tmp_path)
    receipt = json.loads((priv / "completeness.json").read_text(encoding="utf-8"))
    receipt["scorer_version"] = "1.2.0"
    (priv / "completeness.json").write_text(json.dumps(receipt), encoding="utf-8")
    with pytest.raises(FileNotFoundError, match="scorer"):
        _MOD.check_inputs(ds, priv)


def test_check_inputs_does_not_read_the_large_files(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    ds, priv = _receipt_case(tmp_path)

    def forbidden(*args: object, **kwargs: object) -> None:
        raise AssertionError("the pre-run check read a case file")

    for name in ("read_truth", "_read_db_ids", "_read_query_ids", "load_evaluator"):
        monkeypatch.setattr(_MOD, name, forbidden)
    _MOD.check_inputs(ds, priv)


class _CountingRecorded:
    """Counts how often each case file is opened by the validating reader."""

    opened: ClassVar[list[str]] = []


def test_each_file_is_read_once_and_hashed_in_that_read(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    ds, priv, _ = _two_family_case(tmp_path, truth_rows=3)
    real = _MOD._Recorded

    class Spy(real):
        def __init__(self, path: Path) -> None:
            _CountingRecorded.opened.append(Path(path).name)
            super().__init__(path)

    _CountingRecorded.opened.clear()
    monkeypatch.setattr(_MOD, "_Recorded", Spy)
    receipt = _MOD.build_receipt(ds, priv)
    assert sorted(_CountingRecorded.opened) == [
        "db.faa",
        "queries.faa",
        "truth.tsv",
        "truth_meta.json",
    ]
    for name, path in (("db.faa", ds / "db.faa"), ("truth.tsv", priv / "truth.tsv")):
        assert (
            receipt["files"][name]["sha256"]
            == hashlib.sha256(path.read_bytes()).hexdigest()
        )


def test_a_file_that_changes_while_it_is_validated_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    ds, priv, _ = _two_family_case(tmp_path, truth_rows=3)
    real = _MOD._read_db_ids

    def grow_after_reading(path: Path) -> set[str]:
        ids = real(path)
        with (priv / "truth.tsv").open("a", encoding="utf-8") as handle:
            handle.write("t9\ta.1.1.1\ta.1.1\ta.1\treal\tT9\n")
        return ids

    monkeypatch.setattr(_MOD, "_read_db_ids", grow_after_reading)
    with pytest.raises(ValueError, match="changed while it was validated"):
        _MOD.build_receipt(ds, priv)


def test_operator_cases_are_hashed_before_a_run_and_public_ones_use_sizes(
    tmp_path: Path,
) -> None:
    """The caller says which: a same-size change passes size mode, not hash mode."""
    ds, priv, _ = _two_family_case(tmp_path, truth_rows=3)
    _MOD.write_receipt(ds, priv)
    receipt = json.loads((priv / "completeness.json").read_text(encoding="utf-8"))
    assert "check" not in receipt
    truth = (priv / "truth.tsv").read_text(encoding="utf-8")
    assert "\treal\t" in truth
    (priv / "truth.tsv").write_text(
        truth.replace("\treal\t", "\txxxx\t", 1), encoding="utf-8"
    )
    _MOD.check_inputs(ds, priv)
    _MOD.check_inputs(ds, priv, full_hash=False)
    with pytest.raises(FileNotFoundError, match="differs from its completeness"):
        _MOD.check_inputs(ds, priv, full_hash=True)


def test_an_operator_receipt_without_hashes_is_refused(tmp_path: Path) -> None:
    """A receipt from before the hash rule (sizes only, no check field) cannot pass."""
    ds, priv, _ = _two_family_case(tmp_path, truth_rows=3)
    _MOD.write_receipt(ds, priv)
    path = priv / "completeness.json"
    receipt = json.loads(path.read_text(encoding="utf-8"))
    for listed in receipt["files"].values():
        del listed["sha256"]
    path.write_text(json.dumps(receipt), encoding="utf-8")
    _MOD.check_inputs(ds, priv, full_hash=False)
    with pytest.raises(FileNotFoundError, match="differs from its completeness"):
        _MOD.check_inputs(ds, priv, full_hash=True)


def test_two_writers_cannot_corrupt_the_published_receipt(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Each writer has its own temporary file; one finishing mid-way is harmless."""
    ds, priv, _ = _two_family_case(tmp_path, truth_rows=3)
    real_replace = Path.replace
    nested: list[int] = []

    def replace_after_a_second_writer(self: Path, target: Path) -> Path:
        if not nested:
            nested.append(1)
            _MOD.write_receipt(ds, priv)  # a second writer publishes first
        return real_replace(self, target)

    monkeypatch.setattr(Path, "replace", replace_after_a_second_writer)
    _MOD.write_receipt(ds, priv)
    monkeypatch.undo()
    json.loads((priv / "completeness.json").read_text(encoding="utf-8"))
    assert sorted(p.name for p in priv.iterdir()) == [
        "completeness.json",
        "truth.tsv",
        "truth_meta.json",
    ]


def test_a_receipt_is_replaced_atomically_without_temp_files(tmp_path: Path) -> None:
    ds, priv, _ = _two_family_case(tmp_path, truth_rows=3)
    _MOD.write_receipt(ds, priv)
    first = (priv / "completeness.json").read_bytes()
    _MOD.write_receipt(ds, priv)
    assert (priv / "completeness.json").read_bytes() == first
    assert sorted(p.name for p in priv.iterdir()) == [
        "completeness.json",
        "truth.tsv",
        "truth_meta.json",
    ]


@pytest.mark.parametrize("n", [2, 5000])
def test_capped_family_oracle(n):
    ids = [f"t{i}" for i in range(n)]
    m = _run_fixture(
        queries=["q"],
        db_ids=ids,
        truth_rows=[(t, "PF1", "CL0001", "", "real", t) for t in ["q", *ids]],
        hits=[("q", t, "0", "10") for t in ids[:4000]],
    )
    assert m["oracle_ceiling_family"] == m["auc1_family"] == min(n, 4000) / n


@pytest.mark.parametrize(
    ("clans", "cross"), [("CL0002", 0), ("CL0002;PF003", 1), ("CL0001;CL0002", 1)]
)
def test_cross_clan_and_neutral_recall(clans, cross):
    rows = [
        ("q", "PF1", "CL0001", "", "real", "q"),
        ("p", "PF1", "CL0001", "", "real", "p"),
        ("bg", "PF2;PF003", clans, "", "real", "bg"),
        ("d", "", "", "", "decoy", "d"),
    ]
    m = _run_fixture(
        queries=["q"],
        db_ids=["p", "bg", "d"],
        truth_rows=rows,
        hits=[("q", "d", "0", "99"), ("q", "bg", "1", "98"), ("q", "p", "2", "97")],
    )
    assert m["auc1_family"] == 0
    assert m["pfam_neutral_capped_recall"] == 1 and m["pfam_neutral_order_independent"]
    assert m["auc1_cross_clan"] == cross


@pytest.mark.parametrize(
    "scores", [[("2", "20"), ("1", "10")], [("1", "10"), ("1", "20")]]
)
def test_nonmonotone_hit_blocks_are_invalid(scores):
    rows = [(x, "PF1", "CL1", "", "real", x) for x in ("q", "a", "b")]
    m = _run_fixture(
        queries=["q"],
        db_ids=["a", "b"],
        truth_rows=rows,
        hits=[("q", t, *score) for t, score in zip(["a", "b"], scores)],
    )
    assert m["failed"] and "out of order" in m["reason"]


def test_invalid_hits_raise_and_scope_retains_real_negatives(tmp_path):
    ds, priv, pred = _bare_case(tmp_path)
    (priv / "truth_meta.json").write_text("{}")
    pred.write_bytes(b"")
    with pytest.raises(_MOD.InvalidOutputError):
        _MOD.score_run(ds, pred, priv, 1)
    rows = [
        ("q", "f1", "s1", "l1", "real", "q"),
        ("p", "f1", "s1", "l1", "real", "p"),
        ("n", "f2", "s2", "l2", "real", "n"),
    ]
    m = _run_fixture(
        queries=["q"],
        db_ids=["n", "p"],
        truth_rows=rows,
        hits=[("q", "n", "0", "10"), ("q", "p", "1", "10")],
    )
    assert m["auc1_family"] == m["auc1_decoy_free_family"] == 0
    rows.append(("d", "", "", "", "decoy", "d"))
    m = _run_fixture(
        queries=["q"],
        db_ids=["d", "n", "p"],
        truth_rows=rows,
        hits=[("q", "d", "0", "11"), ("q", "n", "0", "10"), ("q", "p", "1", "10")],
    )
    assert m["auc1_decoy_free_family"] == 0
    assert m["pfam_neutral_capped_recall"] is None


def test_reporting_budget_excludes_self_accessions():
    rows = [
        (t, "f1", "s1", "l1", "real", acc)
        for t, acc in (("q", "A"), ("self", "A"), ("other", "B"))
    ]
    metrics = _run_fixture(
        queries=["q"],
        db_ids=["self", "other"],
        truth_rows=rows,
        hits=[("q", "self", "0", "20"), ("q", "other", "1", "10")],
        meta={"max_hits_per_query": 1},
    )
    assert metrics["auc1_family"] == metrics["oracle_ceiling_family"] == 1
