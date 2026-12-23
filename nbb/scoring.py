"""Board scoring. UTILITY_VERSION identifies the composite formula.

Formulas from docs/reference/scoring.md:
  A = clip(q / q_best, 0, 1.25); 0 unless status == ok and q_best > 0
  t_star = min wall over sota ok-runs with A >= 0.95 (near-best anchors)
  S = clip(0.5 + 0.5 * log2(t_star / wall) / log2(8), 0, 1)
  U = A * (0.7 + 0.3 * S) if A >= 0.9 else 0.7 * A; 0 unless status == ok
  C uses effective dataset weights when supplied. Otherwise it is
  0.10 * easy + 0.30 * medium + 0.60 * hard. Holdout is reported
  separately. Tiers outside easy/medium/hard are kept out of C, BioFast
  and the speed geomean.
With several replicates the MEDIAN replicate by U represents the tool on
a dataset (docs/reference/scoring.md: "the median replicate by U"); an even count takes
the lower of the two middle values, so the reported number is always a
real observed run, never an interpolation.
"""

from __future__ import annotations

import math
from statistics import fmean
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .record import Record

SCORING_VERSION = "1.2.0"
UTILITY_VERSION = "1.3.0"
TIER_WEIGHTS = {"easy": 0.10, "medium": 0.30, "hard": 0.60}
A_CAP = 1.25
GATE = 0.9        # below this accuracy, speed earns no credit
NEAR_BEST = 0.95  # anchors this close to q_best define t_star


def q(record: Record, primary_key: str | dict[str, str]) -> float | None:
    """Read the primary metric selected for the record's dataset."""
    key = primary_key[record.dataset] if isinstance(primary_key, dict) else primary_key
    return record.metrics.get(key)


def _clip(x, lo, hi):
    return max(lo, min(hi, x))


def _rapid_phylogeny(record: Record) -> bool:
    """Identify the native rapid metric contract, including scored failures."""
    return (
        getattr(record, "bench", None) == "phylo" and "rapid_quality" in record.metrics
    )


def ranking_time(record):
    """Use the ranking time recorded for rapid alignments."""
    if _rapid_phylogeny(record):
        if "ranking_inference_s" in record.metrics:
            return record.metrics["ranking_inference_s"]
        if record.metrics.get("failed_cases"):
            return None
    return record.wall_s


def anchor_stats(sota_records, dataset, primary_key):
    """(q_best, t_star) for one dataset, from the sota anchors."""
    ok = [
        (record, quality)
        for record in sota_records
        if record.dataset == dataset
        and record.status == "ok"
        and (quality := q(record, primary_key)) is not None
        and not (_rapid_phylogeny(record) and failed_rapid_reference(record.metrics))
    ]
    if not ok:
        return None, None
    q_best = max(quality for _, quality in ok)
    if q_best <= 0:
        return q_best, None
    near = [
        wall for record, quality in ok
        if quality / q_best >= NEAR_BEST and (wall := ranking_time(record)) is not None
    ]
    return q_best, (min(near) if near else None)


def failed_rapid_reference(metrics: dict) -> bool:
    """Require every assigned study to succeed in a rapid reference."""
    return bool(metrics.get("failed_cases"))


def score_record(record, q_best, t_star, primary_key):
    qv = q(record, primary_key)
    if record.status != "ok" or qv is None or q_best is None or q_best <= 0:
        a = 0.0
    else:
        a = _clip(qv / q_best, 0.0, A_CAP)
    wall = ranking_time(record)
    if t_star and wall and t_star > 0 and wall > 0:
        # log2(8) == 3: parity gives S = 0.5, an 8x speedup saturates at 1.0.
        s = _clip(0.5 + 0.5 * math.log2(t_star / wall) / 3.0, 0.0, 1.0)
    else:
        s = 0.0
    if record.status != "ok":
        if _rapid_phylogeny(record):
            s = 0.0
        u = 0.0
    elif a >= GATE:
        u = a * (0.7 + 0.3 * s)
    else:
        u = 0.7 * a
    return {"q": qv, "A": a, "S": s, "U": u, "wall": record.wall_s, "ranking_wall": wall, "status": record.status}


def score_tool(records_for_tool, sota_records, primary_key, tiers_by_dataset, dataset_weights=None):
    """Score one tool on one board. Pure and deterministic.

    tiers_by_dataset maps every dataset of the board to its tier; a dataset
    with no record for the tool counts U = 0.  With several replicates the
    median replicate by U represents the tool on each dataset; an even
    count takes the lower of the two middle values, so the reported number
    is always a real observed run, never an interpolation.
    """
    if records_for_tool and getattr(records_for_tool[0], "bench", None) == "phylo":
        version = records_for_tool[0].scoring_version
        if any(record.scoring_version != version for record in records_for_tool):
            raise ValueError("a phylogeny board requires one scoring version")
        sota_records = [
            record
            for record in sota_records
            if record.bench == "phylo" and record.scoring_version == version
        ]
    datasets = sorted(tiers_by_dataset)
    rows = {}
    ratios = {}
    fast = {1: 0, 2: 0}
    n_anchored = 0
    for dataset in datasets:
        q_best, t_star = anchor_stats(sota_records, dataset, primary_key)
        if (
            tiers_by_dataset[dataset] in TIER_WEIGHTS
            and q_best is not None
            and q_best > 0
        ):
            n_anchored += 1
        mine = sorted((r for r in records_for_tool if r.dataset == dataset),
                      key=lambda r: (r.replicate, r.id))
        if not mine:
            rows[dataset] = {"q": None, "A": 0.0, "S": 0.0, "U": 0.0,
                             "wall": None, "status": "missing"}
            continue
        # With several replicates, the median one by U represents the
        # tool (failed replicates count with U = 0); an even count takes
        # the lower of the two middle values, so the reported number is
        # always a real observed run, never an interpolation.
        scored = sorted((score_record(r, q_best, t_star, primary_key) for r in mine),
                        key=lambda x: x["U"])
        row = scored[(len(scored) - 1) // 2]
        rows[dataset] = row
        if tiers_by_dataset[dataset] not in TIER_WEIGHTS:
            continue  # Auxiliary tiers never enter the speed statistics.
        if row["A"] >= GATE and row["ranking_wall"] and t_star:
            ratios[dataset] = t_star / row["ranking_wall"]
            for p in (1, 2):
                if row["ranking_wall"] <= t_star / p:
                    fast[p] += 1

    per_tier = {}
    for dataset in datasets:
        per_tier.setdefault(tiers_by_dataset[dataset], []).append(rows[dataset]["U"])
    tiers = {tier: fmean(per_tier[tier]) if tier in per_tier else None for tier in TIER_WEIGHTS}
    partial = None in tiers.values()
    if dataset_weights is None:
        weights = {
            name: TIER_WEIGHTS[tier] / len(per_tier[tier])
            for name, tier in tiers_by_dataset.items() if tier in TIER_WEIGHTS
        }
    else:
        weights = {
            name: dataset_weights[name] for name, tier in tiers_by_dataset.items()
            if tier in TIER_WEIGHTS and dataset_weights.get(name, 0) > 0
        }
        total = sum(weights.values())
        weights = {name: weight / total for name, weight in weights.items()}
    c = sum(weight * rows[name]["U"] for name, weight in weights.items())
    timed = [(weights[name], ratio) for name, ratio in ratios.items() if name in weights]
    speed_geomean = None
    if timed:
        speed_geomean = math.exp(
            math.fsum(weight * math.log(ratio) for weight, ratio in timed)
            / math.fsum(weight for weight, _ in timed)
        )
    n = sum(1 for d in datasets if tiers_by_dataset[d] in TIER_WEIGHTS) or 1
    first = records_for_tool[0].tool if records_for_tool else {}
    return {
        "tool": first.get("name"),
        "kind": first.get("kind"),
        "scoring_version": SCORING_VERSION,
        "datasets": rows,
        "tiers": tiers,
        "C": c,
        "holdout": fmean(per_tier["holdout"]) if "holdout" in per_tier else None,
        "partial": partial,
        "unranked": n_anchored == 0,
        "biofast1": fast[1] / n,
        "biofast2": fast[2] / n,
        "speed_geomean": speed_geomean,
        "speed_coverage": len(timed),
    }


def weighted_summary(summary: dict, weights: dict[str, float], version: str) -> dict:
    """Combine declared ranking units; absent units contribute zero."""
    if not weights or any(weight <= 0 for weight in weights.values()):
        raise ValueError("dataset weights must be positive")
    rows = summary["datasets"]
    composite = sum(
        weight * rows.get(name, {}).get("U", 0.0) for name, weight in weights.items()
    ) / sum(weights.values())
    partial = any(
        rows.get(name, {}).get("status", "missing") == "missing" for name in weights
    )
    return {**summary, "C": composite, "partial": partial, "scoring_version": version}
