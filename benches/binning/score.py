"""GradeBins assembly-relative quality and purity-weighted v3 diagnostics."""

import collections
import json
import os
import statistics
import struct
from math import floor, fsum, isfinite
from pathlib import Path
from typing import NamedTuple

from nbb.contiguity import MAX_LENGTH, MIN_LENGTH, n50

CHIMERIC_THRESHOLD = 0.10
SCORING_VERSION = "4.0.0"


class EvaluatorError(ValueError):
    """The host could not supply valid assembly lengths or truth."""


def contig_lengths(path: Path) -> dict[str, int]:
    """Read physical lengths, rejecting malformed or empty FASTA records."""
    lens = {}
    name = None
    with path.open(encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                fields = line[1:].split(maxsplit=1)
                if not fields or fields[0] in lens:
                    raise ValueError("missing or duplicate assembly ID")
                name = fields[0]
                lens[name] = 0
            elif line.strip():
                if name is None:
                    raise ValueError("sequence before the first record")
                lens[name] += len(line.strip())
    if not lens or not all(lens.values()):
        raise ValueError("empty assembly or contig")
    return lens


SCALE = 10_000
NOISE = {"noise", "noise_label", "background"}


class Attribution(NamedTuple):
    genome: str
    purity: int
    ambiguous: bool

    @property
    def assigned(self):
        return (
            self.genome not in ("", "UNASSIGNED") and self.genome.lower() not in NOISE
        )


class InvalidOutputError(ValueError):
    """A predicted contig assignment is invalid."""


def load_truth(path: Path, lens: dict) -> dict[str, Attribution]:
    """Read kit attributions. Sequence lengths always come from the assembly."""
    truth = {}
    seen = set()
    with path.open(encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        if header not in (
            ["contig", "genome", "purity", "ambiguous"],
            ["contig", "genome", "length", "purity", "n_reads", "ambiguous"],
        ):
            raise ValueError("invalid truth header")
        purity_index = header.index("purity")
        for line in fh:
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != len(header) or fields[-1] not in ("0", "1"):
                raise ValueError("malformed truth row")
            c, source = fields[:2]
            if not c or c != c.strip() or c in seen or source != source.strip():
                raise ValueError("invalid or repeated truth ID")
            seen.add(c)
            purity = float(fields[purity_index])
            if not isfinite(purity) or not 0 <= purity <= 1:
                raise ValueError("invalid truth purity")
            if c in lens:
                truth[c] = Attribution(source, round(purity * SCALE), fields[-1] == "1")
    return truth


def load_bins(path: Path, lens: dict) -> dict[str, str]:
    """Reject invalid submissions before counting any bases."""
    if path.is_symlink() or not path.is_file():
        raise InvalidOutputError("missing or nonregular bins.tsv")
    assignments = {}
    first = True
    with path.open(encoding="utf-8") as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.split("\t" if "\t" in line else ",")
            if first and [p.lower() for p in parts] in (
                ["contig", "bin"],
                ["contig", "bin_id"],
            ):
                first = False
                continue
            first = False
            if len(parts) != 2:
                raise InvalidOutputError("expected contig and bin ID")
            contig, bin_id = parts
            if not bin_id or bin_id != bin_id.strip() or not bin_id.isprintable():
                raise InvalidOutputError("invalid bin ID")
            if contig not in lens or contig in assignments:
                raise InvalidOutputError("unknown or repeated contig")
            assignments[contig] = bin_id
    if not assignments:
        raise InvalidOutputError("no assignments in bins.tsv")
    return assignments


def pct(a, b):
    return round(100.0 * a / b, 4) if b else 0.0


def dist(values):
    if not values:
        return {"mean": 0.0, "median": 0.0, "p90": 0.0, "p99": 0.0, "max": 0.0}
    s = sorted(values)

    def at(q):          # linear interpolation between order statistics, as numpy.percentile
        i = (len(s) - 1) * q
        lo = int(i)
        hi = min(lo + 1, len(s) - 1)
        return s[lo] + (s[hi] - s[lo]) * (i - lo)

    return {"mean": round(statistics.mean(s), 3), "median": round(at(0.5), 3),
            "p90": round(at(0.9), 3), "p99": round(at(0.99), 3), "max": round(s[-1], 3)}


def _ari_bp(pred, truth, lens):
    """bp-weighted adjusted Rand index over the assigned, gold-standard
    contigs; 1.0 when the pair index is degenerate (both partitions
    trivial), matching sklearn's convention."""
    cell = collections.Counter()
    row = collections.Counter()
    col = collections.Counter()
    n = 0
    for c, b in pred.items():
        g = truth.get(c)
        if g is None:
            continue
        w = lens[c]
        cell[(g, b)] += w
        row[g] += w
        col[b] += w
        n += w

    def comb2(x):
        return x * (x - 1) // 2

    index = sum(comb2(v) for v in cell.values())
    sum_rows = sum(comb2(v) for v in row.values())
    sum_cols = sum(comb2(v) for v in col.values())
    total = comb2(n)
    if not total:
        return 0.0
    expected = sum_rows * sum_cols / total
    max_index = (sum_rows + sum_cols) / 2
    if max_index == expected:
        return 1.0
    return round((index - expected) / (max_index - expected), 6)


HQ_TIERS = ("UHQ", "VHQ", "HQ")
TIERS = (*HQ_TIERS, "MQ", "LQ", "VLQ", "HCN")
PARENTS = {"UHQ": ("VHQ", "HQ"), "VHQ": ("HQ",), "VLQ": ("LQ",)}


def _tier(tp: int, available: int, size: int) -> str:
    correct, foreign = 100 * tp, 100 * (size - tp)
    if foreign >= 10 * size:
        return "HCN"
    if correct >= 99 * available and foreign <= size:
        return "UHQ"
    if correct >= 95 * available and foreign <= 2 * size:
        return "VHQ"
    if correct > 90 * available and foreign < 5 * size:
        return "HQ"
    if correct >= 50 * available:
        return "MQ"
    return "LQ" if correct >= 20 * available else "VLQ"


def _f32(value: float) -> float:
    return struct.unpack("f", struct.pack("f", value))[0]


def _native_weight(numerator: int, denominator: int, weight: int) -> int:
    """Emulate GradeBins' Java Math.round(float fraction * long weight)."""
    fraction = _f32(_f32(numerator) / _f32(denominator))
    return min(2**31 - 1, floor(_f32(fraction * _f32(weight)) + 0.5))


def _structure(lengths: list[int]) -> dict:
    total = sum(lengths)
    cumulative = 0
    for count, length in enumerate(sorted(lengths, reverse=True), 1):
        cumulative += length
        if 2 * cumulative >= total:
            return {"n50_bp": length, "l50_contigs": count, "contigs": len(lengths)}
    raise ValueError("empty partition")


def _bin_quality(tp: int, available: int, size: int, penalty: int = 5) -> float:
    """Square the penalized completeness after clipping its exact numerator."""
    credit = max(0, tp * size - penalty * (size - tp) * available)
    return (credit / (available * size)) ** 2


def _grade_bin(counts: dict, available: dict, lengths: list[int], unknown: int) -> dict:
    tp = max(counts.values())
    leaders = [g for g, bp in counts.items() if bp == tp]
    source = min(leaders)
    total = available[source]
    size = sum(counts.values())
    foreign = size - tp
    native_foreign = _native_weight(foreign, size, size)
    return {
        "source": source,
        "tp": tp,
        "size": size,
        "foreign": foreign,
        "available": total,
        "tie": len(leaders) > 1,
        "tier": _tier(tp, total, size),
        "clean": not (unknown or foreign),
        "native_foreign": native_foreign,
        "native_complete": _native_weight(tp, total, size - native_foreign),
        "score": _bin_quality(tp, total, size),
        "partially_labelled": bool(unknown),
        "pessimistic": _bin_quality(tp, total, size + unknown),
        **_structure(lengths),
    }


def _source_losses(total: int, bins: list[dict]) -> tuple[float, float, float]:
    captured = sum(b["tp"] for b in bins)
    squares = sum(b["tp"] ** 2 for b in bins)
    # Work in integers before division, including at the clipping boundary.
    contamination = []
    for b in bins:
        perfect = b["tp"] * b["size"]
        credit = max(0, perfect - 5 * b["foreign"] * total)
        contamination.append((perfect**2 - credit**2) / (total * b["size"]) ** 2)
    return (
        (total**2 - captured**2) / total**2,
        (captured**2 - squares) / total**2,
        fsum(contamination),
    )


def _quality_summary(bins: list[dict], available: dict) -> dict:
    dominated = collections.defaultdict(list)
    best_f1 = collections.defaultdict(float)
    for b in bins:
        source = b["source"]
        dominated[source].append(b)
        best_f1[source] = max(
            best_f1[source], 2 * b["tp"] / (available[source] + b["size"])
        )
    n = len(available)
    total_score = fsum(fsum(b["score"] for b in rows) for rows in dominated.values())
    losses = [_source_losses(total, dominated[g]) for g, total in available.items()]
    loss_names = (
        "missing_loss_points",
        "split_loss_points",
        "contamination_loss_points",
    )
    pessimistic = total_score
    if any(b["partially_labelled"] for b in bins):
        pessimistic = fsum(b["pessimistic"] for b in bins)
    pessimistic /= n
    return {
        "total_score": total_score,
        "normalized_total_score": total_score / n,
        "score_points": 100 * (total_score / n),
        "pessimistic_normalized_total_score": pessimistic,
        "pessimistic_score_points": 100 * pessimistic,
        **{
            name: 100 * (fsum(values) / n)
            for name, values in zip(loss_names, zip(*losses, strict=True), strict=True)
        },
        "best_dominant_f1_pct": 100 * fsum(best_f1.values()) / n,
        "best_bin_only_points": 100
        * fsum(
            max((b["score"] for b in rows), default=0) for rows in dominated.values()
        )
        / n,
        **{
            f"penalty_{k}_points": 100
            * fsum(_bin_quality(b["tp"], b["available"], b["size"], k) for b in bins)
            / n
            for k in (1, 2, 5, 10)
        },
    }


def _tier_summary(bins: list[dict], source_lengths: dict) -> dict:
    counts = dict.fromkeys(TIERS, 0)
    bases = dict.fromkeys(TIERS, 0)
    for b in bins:
        for tier in (b["tier"], *PARENTS.get(b["tier"], ())):
            counts[tier] += 1
            bases[tier] += b["size"]
    hq = [b for b in bins if b["tier"] in HQ_TIERS]
    sources = {b["source"] for b in hq}
    n_clean_hq = len({b["source"] for b in hq if b["clean"]})
    ideal = [_structure(source_lengths[g]) for g in sources]
    return {
        "tier_counts": counts,
        "tier_bp": bases,
        **{f"n_{tier}": count for tier, count in counts.items()},
        "n_hq": len(hq),
        "hq_recovery": len(sources) / len(source_lengths),
        "n_clean_hq": n_clean_hq,
        "clean_hq_recovery": n_clean_hq / len(source_lengths),
        "foreign_bp_in_hq": sum(b["foreign"] for b in hq),
        "hq_with_foreign_bp": sum(b["foreign"] > 0 for b in hq),
        **{
            f"{name}_median_{field}": statistics.median(b[field] for b in rows)
            if rows
            else None
            for name, rows in (("hq", hq), ("ideal_hq_sources", ideal))
            for field in ("n50_bp", "l50_contigs", "contigs")
        },
    }


def _coverage(
    lens: dict, pred: dict, eligible: dict, bins: dict, unknown: dict
) -> dict:
    unscored = unknown.keys() - bins.keys()
    assigned_bp = sum(lens[c] for c in pred)
    physical_bp = sum(lens.values())
    assembly_bp = sum(lens[c] for c in eligible)
    assigned = sum(b["size"] for b in bins.values())
    n_scored = sum(c in eligible for c in pred)
    clean = [b for b in bins.values() if b["clean"]]
    emitted = len(bins) + len(unscored)
    return {
        "assignments": len(pred),
        "n_contigs_in_gold": len(eligible),
        "n_contigs_scored": n_scored,
        "physical_contigs": len(lens),
        "physical_assembly_bp": physical_bp,
        "physical_assigned_bp": assigned_bp,
        "physical_sequence_recovery_pct": 100 * assigned_bp / physical_bp,
        "physical_contig_recovery_pct": 100 * len(pred) / len(lens),
        "label_coverage_pct": 100 * assembly_bp / physical_bp,
        "label_contig_coverage_pct": 100 * len(eligible) / len(lens),
        "assigned_label_coverage_pct": 100 * assigned / assigned_bp,
        "unlabelled_assigned_bp": assigned_bp - assigned,
        "unlabelled_assigned_contigs": len(pred) - n_scored,
        "n_bins_emitted": emitted,
        "n_bins_scored": len(bins),
        "n_bins": len(bins),
        "n_bins_unscored": len(unscored),
        "unscored_bin_bp": sum(unknown[b] for b in unscored),
        "n_partially_labelled_bins": len(unknown) - len(unscored),
        "assembly_bp": assembly_bp,
        "assigned_bp": assigned,
        "sequence_recovery_pct": 100 * assigned / assembly_bp,
        "contig_recovery_pct": 100 * n_scored / len(eligible),
        "bad_contigs_pct": 100
        * sum(
            eligible[c] != bins[name]["source"]
            for c, name in pred.items()
            if c in eligible
        )
        / n_scored,
        "clean_bins": len(clean),
        "clean_bins_pct": 100 * len(clean) / emitted,
        "clean_bp_pct": 100 * sum(b["size"] for b in clean) / assigned_bp,
    }


def _gradebins(lens: dict, eligible: dict, pred: dict) -> dict:
    source_lengths = collections.defaultdict(list)
    for c, g in eligible.items():
        source_lengths[g].append(lens[c])
    available = {g: sum(lengths) for g, lengths in source_lengths.items()}
    counts = collections.defaultdict(collections.Counter)
    bin_lengths = collections.defaultdict(list)
    unknown = collections.Counter()
    for c, name in pred.items():
        if c in eligible:
            counts[name][eligible[c]] += lens[c]
            bin_lengths[name].append(lens[c])
        else:
            unknown[name] += lens[c]
    if not counts:
        raise InvalidOutputError("No assignment overlaps eligible truth")
    bins = {
        name: _grade_bin(overlaps, available, bin_lengths[name], unknown[name])
        for name, overlaps in counts.items()
    }
    coverage = _coverage(lens, pred, eligible, bins, unknown)
    rows = list(bins.values())
    singleton = {c: (lens[c] / available[g]) ** 2 for c, g in eligible.items()}
    n = len(available)
    foreign = sum(b["foreign"] for b in rows)
    return {
        **coverage,
        **_tier_summary(rows, source_lengths),
        **_quality_summary(rows, available),
        "scoring_version": SCORING_VERSION,
        "n_genomes": n,
        "tied_bins": sum(b["tie"] for b in rows),
        "foreign_bp": foreign,
        "foreign_assigned_pct": 100 * foreign / coverage["assigned_bp"],
        "completeness_score_pct": 100
        * sum(b["native_complete"] for b in rows)
        / coverage["assembly_bp"],
        "contamination_score_pct": 100
        * sum(b["native_foreign"] for b in rows)
        / coverage["assembly_bp"],
        "singleton_points": 100 * fsum(singleton.values()) / n,
        "unbinned_singleton_uplift_points": 100
        * fsum(v for c, v in singleton.items() if c not in pred)
        / n,
    }


def score_run(
    dataset_dir: Path, out_path: Path, private_dir: Path, wall_s: float | None
) -> dict:
    """Score out_path (bins.tsv: contig, bin) against
    private_dir/truth.tsv, with contig lengths from
    dataset_dir/contigs.fna.  wall_s is unused: the record already
    carries the measured wall time and no metric derives from it."""
    dataset_dir, out_path = Path(dataset_dir), Path(out_path)
    try:
        lens = contig_lengths(dataset_dir / "contigs.fna")
    except (OSError, ValueError) as error:
        raise EvaluatorError(f"contigs.fna: {error}") from error
    try:
        truth = load_truth(Path(private_dir) / "truth.tsv", lens)
    except (OSError, ValueError) as error:
        raise EvaluatorError(f"truth.tsv: {error}") from error
    labelled = {
        c: row.genome for c, row in truth.items() if row.assigned and not row.ambiguous
    }
    if not labelled:
        raise EvaluatorError("truth.tsv: no eligible contigs after filtering")
    try:
        pred = load_bins(out_path, lens)
    except (OSError, UnicodeError) as error:
        raise InvalidOutputError("unreadable bins.tsv") from error
    grade = _gradebins(lens, labelled, pred)

    floor_bp = collections.Counter()
    credit = {}
    for c, row in truth.items():
        if row.assigned:
            credit[c] = lens[c] * row.purity
            if not row.ambiguous:
                floor_bp[row.genome] += lens[c]
    eligible = {g for g, bp in floor_bp.items() if bp >= 100_000}
    large = {g for g in eligible if floor_bp[g] >= 200_000}
    genome_units = collections.Counter()
    owners = {}
    for c, units in credit.items():
        g = truth[c].genome
        if g in eligible and units:
            genome_units[g] += units
            owners[c] = g
    genome_size = {g: units / SCALE for g, units in genome_units.items()}
    groups = collections.defaultdict(list)
    for c, b in pred.items():
        groups[b].append(c)
    bins_report, overlap, bin_size = {}, {}, {}
    high, strict_high, large_high = set(), set(), set()
    tiers = collections.Counter()
    for b, contigs in groups.items():
        weights = collections.Counter()
        certain = collections.Counter()
        unassigned = ambiguous = noise = 0
        total = sum(lens[c] for c in contigs)
        for c in contigs:
            row = truth.get(c)
            if c in owners:
                weights[owners[c]] += credit[c]
            if row is None or row.genome in ("", "UNASSIGNED"):
                unassigned += lens[c]
            elif row.purity < SCALE:
                ambiguous += lens[c]
            elif not row.assigned:
                noise += lens[c]
            else:
                certain[row.genome] += lens[c]
        bin_size[b] = total
        overlap[b] = {g: units / SCALE for g, units in weights.items()}
        dom = min(weights, key=lambda g: (-weights[g], g)) if weights else None
        units = weights[dom]
        target_bp = units / SCALE
        foreign = total - target_bp
        known = noise + sum(certain.values()) - certain[dom]
        strict_bp = known + ambiguous + unassigned
        comp = units / genome_units[dom] if units else 0.0
        contamination = foreign / total if total else None
        strict = strict_bp / total if total else None
        tier = "background"
        if units:
            if 10 * (total * SCALE - units) >= total * SCALE:
                tier = "chimeric"
            elif 10 * units > 9 * genome_units[dom]:
                tier = "high"
                high.add(dom)
                if 10 * strict_bp < total:
                    strict_high.add(dom)
            else:
                tier = "medium" if comp >= 0.5 else "low"
        # The higher floor changes target selection as well as the denominator.
        large_targets = large.intersection(weights)
        if large_targets:
            g = min(large_targets, key=lambda g: (-weights[g], g))
            if 10 * weights[g] > 9 * max(genome_units[g], total * SCALE):
                large_high.add(g)
        tiers[tier] += 1
        bins_report[b] = {
            "dominant": dom,
            "bin_bp": total,
            "tp_bp": target_bp,
            "foreign_bp": foreign,
            "n_genomes": len(weights),
            "completeness_of_dominant": comp,
            "foreign_frac": contamination,
            "estimated_contamination": contamination,
            "strict_contamination_upper_bound": strict,
            "foreign_known_bp": known,
            "ambiguous_bp": ambiguous,
            "unassigned_bp": unassigned,
            "tier": tier,
        }
    singleton_high = {
        g
        for c, g in owners.items()
        if 10 * credit[c] > 9 * max(genome_units[g], lens[c] * SCALE)
    }
    # per genome, every genome with a best bin
    best = {}
    for b, v in overlap.items():
        for g, bp in v.items():
            if bp > best.get(g, (None, 0))[1]:
                best[g] = (b, bp)
    genomes_report, over_pct, miss_pct = {}, [], []
    tot_fp = tot_fn = tot_size = 0
    recovered = 0
    for g, size in genome_size.items():
        b, tp = best.get(g, (None, 0))
        fp = (bin_size[b] - tp) if b else 0
        fn = size - tp
        tot_fp += fp
        tot_fn += fn
        tot_size += size
        if b:
            over_pct.append(100.0 * fp / size)
            miss_pct.append(100.0 * fn / size)
            recovered += 1
        genomes_report[g] = {
            "hq_recovered": g in high,
            "true_bp": size,
            "best_bin": b,
            "captured_bp": tp,
            "overshoot_bp": fp,
            "missing_bp": fn,
            "completeness": round(tp / size, 4),
            "overshoot_pct": pct(fp, size),
            "missing_pct": pct(fn, size),
            "best_bin_is_chimeric": bool(b and bins_report[b]["tier"] == "chimeric"),
        }

    structure = bin_contiguity(pred, owners, lens, bins_report, genome_size, credit)
    best_contiguity = collections.defaultdict(float)
    for b, report in bins_report.items():
        report.update(structure[b])
        if report["tier"] == "high":
            g = report["dominant"]
            best_contiguity[g] = max(best_contiguity[g], report["contiguity"])
    for g, report in genomes_report.items():
        report["hq_contiguity"] = best_contiguity[g]
    high_bins = [report for report in bins_report.values() if report["tier"] == "high"]

    unscored_structure = {
        b: report
        for b, report in structure.items()
        if bins_report[b]["dominant"] is None
    }
    truncated = len(bins_report) > 1000
    if truncated and (detail_dir := os.environ.get("NBB_SCORE_DETAIL_DIR")):
        with (Path(detail_dir) / "binning-per-bin.json").open("w") as stream:
            json.dump(
                {"per_bin": bins_report, "unscored_bin_structure": unscored_structure},
                stream,
            )

    return {
        "failed": False,
        "reason": None,
        "chimeric_threshold": CHIMERIC_THRESHOLD,
        **grade,
        "v3_n_genomes": len(genome_size),
        "v3_n_bins_scored": len(groups) - tiers["background"],
        "v3_n_contigs_in_gold": len(owners),
        "v3_n_contigs_scored": sum(c in owners for c in pred),
        "bins_high": len(high),
        "bins_medium": tiers["medium"],
        "bins_low": tiers["low"],
        "bins_chimeric": tiers["chimeric"],
        "hq_bins_per_genome": len(high) / len(eligible) if eligible else 0.0,
        "hq_recovery_200kb": len(large_high) / len(large) if large else 0.0,
        "hq_recovery_strict_bound": len(strict_high) / len(eligible)
        if eligible
        else 0.0,
        "hq_count_strict_bound": len(strict_high),
        "singleton_bin_hq_count": len(singleton_high),
        "hq_contiguity_per_genome": sum(best_contiguity.values()) / len(eligible)
        if eligible
        else 0.0,
        "binning_scoring_version": SCORING_VERSION,
        "hq_contigs_median": dist([report["n_contigs"] for report in high_bins])[
            "median"
        ],
        "hq_bases_median": dist([report["total_length"] for report in high_bins])[
            "median"
        ],
        "hq_n50_median": dist([report["n50"] for report in high_bins])["median"],
        "hq_n50_distribution": dist(
            [
                report["n50"]
                for report in bins_report.values()
                if report["tier"] == "high"
            ]
        ),
        "unscored_bin_structure": {} if truncated else unscored_structure,
        "genomes_with_a_bin": recovered,
        "overshoot_pooled_pct": pct(tot_fp, tot_size),
        "missing_pooled_pct": pct(tot_fn, tot_size),
        "overshoot_pct_distribution": dist(over_pct),
        "missing_pct_distribution": dist(miss_pct),
        "ari_bp": _ari_bp(pred, owners, lens),
        "bins_background": tiers["background"],
        "per_bin_total": len(bins_report),
        "per_bin_truncated": truncated,
        "per_bin": {b: r for b, r in bins_report.items() if r["tier"] == "high"}
        if truncated
        else bins_report,
        "per_genome": genomes_report,
    }


def bin_contiguity(
    pred: dict[str, str],
    truth: dict[str, str],
    lens: dict[str, int],
    bins_report: dict[str, dict],
    genome_size: dict[str, float],
    credit: dict[str, int],
) -> dict[str, dict]:
    """Describe every measurable bin, crediting only its dominant truth contigs."""
    lengths = collections.defaultdict(list)
    weighted_units = collections.Counter()
    for contig, bin_name in pred.items():
        if contig not in lens:
            continue
        length = lens[contig]
        lengths[bin_name].append(length)
        dominant = bins_report.get(bin_name, {}).get("dominant")
        if dominant is not None and truth.get(contig) == dominant:
            if length >= MIN_LENGTH:
                weighted_units[bin_name] += credit[contig] * min(length, MAX_LENGTH)
    structure = {}
    for bin_name, bin_lengths in lengths.items():
        total = sum(bin_lengths)
        report = bins_report.get(bin_name)
        denominator = total
        if report is not None and report["dominant"] is not None:
            denominator += genome_size[report["dominant"]] - report["tp_bp"]
        structure[bin_name] = {
            "n_contigs": len(bin_lengths),
            "total_length": total,
            "n50": n50(bin_lengths),
            "contiguity": weighted_units[bin_name] / (SCALE * MAX_LENGTH * denominator)
            if denominator
            else 0.0,
        }
    return structure
