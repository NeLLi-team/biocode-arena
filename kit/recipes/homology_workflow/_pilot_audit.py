"""Automated anti-gaming, leakage, and oracle-ceiling auditor for pilot datasets.

Checks every built dataset under `data/processed/homology-v2-pilot/<ds>` and
`data/private/homology-v2-pilot/<ds>` for:
- Structural consistency (all query/db IDs present in truth, 20 standard AAs).
- Exact 8-mer overlap between queries and `decoy` / `trap` targets.
- Terminal `M`, length quantiles, and AA composition parity between positive
  targets and negative (`decoy` + `trap` or non-query-SF) targets.
- Sequence-only classifier ROC-AUC (logistic regression on standardized length,
  starts_with_M, ends_with_M, 20 AA frequencies, Shannon entropy, and max
  20-aa window low-complexity fraction; 5-fold CV via numpy ridge/logistic).
- Exact oracle ceilings at `max_hits_per_query = 4000` using score denominators.
"""

from __future__ import annotations

import math
import random
import sys
from collections import Counter
from pathlib import Path

import numpy as np

from _pilot_common import STANDARD_AA_STR, parse_fasta, write_json

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT / "benches" / "homology"))
import score  # noqa: E402

AA_IDX = {aa: i for i, aa in enumerate(STANDARD_AA_STR)}


def _seq_features(seq: str) -> list[float]:
    n = max(1, len(seq))
    counts = [0.0] * 20
    for ch in seq:
        idx = AA_IDX.get(ch)
        if idx is not None:
            counts[idx] += 1.0
    freqs = [c / n for c in counts]
    ent = -sum(p * math.log2(p) for p in freqs if p > 0.0)
    # Local 25-aa window minimum entropy (captures compositional bias patches).
    min_w_ent = ent
    if len(seq) >= 25:
        step = max(5, len(seq) // 20)
        for pos in range(0, len(seq) - 24, step):
            win = seq[pos : pos + 25]
            wc = Counter(win)
            went = -sum((c / 25.0) * math.log2(c / 25.0) for c in wc.values())
            min_w_ent = min(min_w_ent, went)
    return [
        float(len(seq)),
        1.0 if seq.startswith("M") else 0.0,
        1.0 if seq.endswith("M") else 0.0,
        ent,
        min_w_ent,
        *freqs,
    ]


def _roc_auc(y_true: np.ndarray, y_score: np.ndarray) -> float:
    order = np.argsort(y_score, kind="mergesort")
    y_sorted = y_true[order]
    n_pos = int(np.sum(y_sorted == 1))
    n_neg = int(np.sum(y_sorted == 0))
    if n_pos == 0 or n_neg == 0:
        return 0.5
    ranks = np.arange(1, len(y_sorted) + 1, dtype=np.float64)
    # Average ranks for ties
    scores_s = y_score[order]
    i = 0
    while i < len(scores_s):
        j = i + 1
        while j < len(scores_s) and scores_s[j] == scores_s[i]:
            j += 1
        if j - i > 1:
            ranks[i:j] = 0.5 * (ranks[i] + ranks[j - 1])
        i = j
    sum_pos_ranks = float(np.sum(ranks[y_sorted == 1]))
    return (sum_pos_ranks - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg)


def _cv_logreg_auc(x_mat: np.ndarray, y_vec: np.ndarray, seed: int = 42) -> float:
    """5-fold CV L2-regularized logistic regression ROC-AUC in pure NumPy."""
    rng = np.random.default_rng(seed)
    idx = rng.permutation(len(y_vec))
    folds = np.array_split(idx, 5)
    oof = np.zeros(len(y_vec), dtype=np.float64)
    for fi in range(5):
        val_i = folds[fi]
        tr_i = np.concatenate([folds[k] for k in range(5) if k != fi])
        x_tr, y_tr = x_mat[tr_i], y_vec[tr_i]
        x_va = x_mat[val_i]
        mu = x_tr.mean(axis=0)
        sd = x_tr.std(axis=0)
        sd[sd < 1e-8] = 1.0
        z_tr = (x_tr - mu) / sd
        z_va = (x_va - mu) / sd
        # Newton-Raphson / IRLS with L2 penalty = 1.0 (converges in ~8 steps)
        d = z_tr.shape[1]
        z_tr_b = np.hstack([z_tr, np.ones((len(z_tr), 1))])
        z_va_b = np.hstack([z_va, np.ones((len(z_va), 1))])
        w = np.zeros(d + 1, dtype=np.float64)
        reg = np.eye(d + 1, dtype=np.float64) * 1.0
        reg[-1, -1] = 0.0
        for _ in range(10):
            logits = np.clip(z_tr_b @ w, -25.0, 25.0)
            p = 1.0 / (1.0 + np.exp(-logits))
            wt = np.maximum(p * (1.0 - p), 1e-6)
            grad = z_tr_b.T @ (p - y_tr) + reg @ w
            hess = (z_tr_b.T * wt) @ z_tr_b + reg
            step = np.linalg.solve(hess, grad)
            w -= step
            if float(np.max(np.abs(step))) < 1e-5:
                break
        oof[val_i] = z_va_b @ w
    return _roc_auc(y_vec, oof)


def _check_kmer_leakage(
    q_seqs: list[tuple[str, str, str]],
    neg_seqs: list[str],
    k: int = 8,
    max_neg_sample: int = 20000,
) -> dict[str, object]:
    q_kmers: set[str] = set()
    for _, _, seq in q_seqs:
        for i in range(len(seq) - k + 1):
            q_kmers.add(seq[i : i + k])
    rng = random.Random(123)
    sample = (
        rng.sample(neg_seqs, max_neg_sample)
        if len(neg_seqs) > max_neg_sample
        else neg_seqs
    )
    hits = 0
    for seq in sample:
        if any(seq[i : i + k] in q_kmers for i in range(len(seq) - k + 1)):
            hits += 1
    return {
        "k": k,
        "sampled_negs": len(sample),
        "negs_with_exact_kmer_hit": hits,
        "frac": round(hits / max(1, len(sample)), 6),
    }


def _summary_stats(seqs: list[str]) -> dict[str, float]:
    lens = sorted(len(s) for s in seqs)
    n = max(1, len(seqs))
    return {
        "n": float(len(seqs)),
        "len_p10": float(lens[len(lens) // 10]) if lens else 0.0,
        "len_p50": float(lens[len(lens) // 2]) if lens else 0.0,
        "len_p90": float(lens[(len(lens) * 9) // 10]) if lens else 0.0,
        "starts_with_M": round(sum(s.startswith("M") for s in seqs) / n, 4),
        "ends_with_M": round(sum(s.endswith("M") for s in seqs) / n, 4),
    }


STRICT_STANDARD_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
LEGACY_PROTEIN_ALLOWED = frozenset("ACDEFGHIKLMNPQRSTVWYXBZJUO")


def _validate_fasta_records(
    recs: list[tuple[str, str, str]],
    label: str,
    *,
    strict_standard_aa: bool = True,
) -> list[str]:
    seen: set[str] = set()
    ids: list[str] = []
    for ident, _, seq in recs:
        if ident in seen:
            raise ValueError(f"{label}: duplicate FASTA id {ident!r}")
        if not seq:
            raise ValueError(f"{label}: empty protein sequence for {ident!r}")
        if strict_standard_aa:
            if not set(seq).issubset(STRICT_STANDARD_AA):
                raise ValueError(
                    f"{label}: non-standard AA in strict dataset for {ident!r}"
                )
        elif not set(seq.upper()).issubset(LEGACY_PROTEIN_ALLOWED):
            raise ValueError(f"{label}: invalid protein sequence for {ident!r}")
        seen.add(ident)
        ids.append(ident)
    return ids


def _partition_db_seqs(
    db_recs: list[tuple[str, str, str]],
    truth: dict[str, score.TruthRow],
    q_sfs: set[str],
) -> tuple[list[str], list[str], list[str], list[str]]:
    pos_seqs: list[str] = []
    neg_seqs: list[str] = []
    clean_neg_seqs: list[str] = []
    trap_seqs: list[str] = []
    for tid, _, seq in db_recs:
        row = truth[tid]
        if row.kind == "decoy":
            neg_seqs.append(seq)
            clean_neg_seqs.append(seq)
        elif row.kind == "trap":
            neg_seqs.append(seq)
            trap_seqs.append(seq)
        elif row.kind == "real":
            if row.sig.sfs & q_sfs:
                pos_seqs.append(seq)
            elif row.sig.folds:
                neg_seqs.append(seq)
                clean_neg_seqs.append(seq)
    return pos_seqs, neg_seqs, clean_neg_seqs, trap_seqs


def audit_dataset(
    proc_dir: Path,
    priv_dir: Path,
    *,
    strict_standard_aa: bool = True,
) -> dict[str, object]:
    """Run full anti-gaming, oracle-ceiling, and integrity audit on one dataset."""
    meta = score.read_meta(priv_dir / "truth_meta.json")
    truth = score.read_truth(priv_dir / "truth.tsv", meta)
    q_recs = parse_fasta(proc_dir / "queries.faa")
    db_recs = parse_fasta(proc_dir / "db.faa")

    q_ids = _validate_fasta_records(
        q_recs,
        f"{proc_dir.name}/queries.faa",
        strict_standard_aa=strict_standard_aa,
    )
    db_ids = set(
        _validate_fasta_records(
            db_recs,
            f"{proc_dir.name}/db.faa",
            strict_standard_aa=strict_standard_aa,
        )
    )
    denoms = score.compute_denominators(q_ids, db_ids, truth, meta)

    q_sfs = {sf for q in q_ids for sf in truth[q].sig.sfs}
    pos_seqs, neg_seqs, clean_neg_seqs, trap_seqs = _partition_db_seqs(
        db_recs, truth, q_sfs
    )

    rng = random.Random(42)
    n_sample = min(6000, len(pos_seqs), len(neg_seqs))
    cls_auc: float | None = None
    if n_sample >= 200:
        p_sub = rng.sample(pos_seqs, n_sample)
        n_sub = rng.sample(neg_seqs, n_sample)
        x_mat = np.asarray([_seq_features(s) for s in p_sub + n_sub], dtype=np.float64)
        y_vec = np.asarray([1] * n_sample + [0] * n_sample, dtype=np.float64)
        cls_auc = round(_cv_logreg_auc(x_mat, y_vec), 4)

    cap = meta.max_hits_per_query
    hom_denoms = [denoms[q][3] for q in q_ids if denoms[q][3] > 0]
    fam_denoms = [denoms[q][0] for q in q_ids if denoms[q][0] > 0]
    sf_denoms = [denoms[q][1] for q in q_ids if denoms[q][1] > 0]
    fold_denoms = [denoms[q][2] for q in q_ids if denoms[q][2] > 0]

    def _oracle(vals: list[int]) -> float | None:
        if not vals:
            return None
        return round(sum(min(v, cap) / v for v in vals) / len(vals), 4)

    report: dict[str, object] = {
        "dataset": proc_dir.name,
        "strict_standard_aa": strict_standard_aa,
        "n_queries": len(q_recs),
        "n_db": len(db_recs),
        "n_eligible": {
            "homolog": len(hom_denoms),
            "family": len(fam_denoms),
            "superfamily": len(sf_denoms),
            "fold": len(fold_denoms),
        },
        "oracle_ceiling_at_4000": {
            "homolog": _oracle(hom_denoms),
            "family": _oracle(fam_denoms),
            "superfamily": _oracle(sf_denoms),
            "fold": _oracle(fold_denoms),
        },
        "pos_stats": _summary_stats(pos_seqs),
        "neg_stats": _summary_stats(neg_seqs),
        "seq_only_logreg_roc_auc": cls_auc,
        "exact_8mer_leak_vs_clean_neg": _check_kmer_leakage(q_recs, clean_neg_seqs)
        if clean_neg_seqs
        else None,
        "exact_8mer_leak_vs_trap": _check_kmer_leakage(q_recs, trap_seqs)
        if trap_seqs
        else None,
    }
    write_json(priv_dir / "audit.json", report)
    return report
