"""Score a rapid phylogeny against its generating topology and prespecified edges."""

import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path
from statistics import fmean

import dendropy


EMPIRICAL_DATASET = "published-hard-empirical-phylogenies"
EMPIRICAL_STUDIES = ("empirical-coleman", "empirical-kay", "empirical-martijn")


def _truth_files(dataset: Path, private: Path) -> tuple[Path, Path | None]:
    if dataset.parent.name == EMPIRICAL_DATASET:
        return private / "true.nwk", None
    if dataset.name.startswith("jgi-"):
        return private / "true.nwk", private / "focal.json"
    for truth in (dataset / "truth/true.nwk", dataset / "true.nwk"):
        if truth.is_file():
            return truth, None
    return private / "true.nwk", None


def validate_inputs(
    dataset_dir: Path, private_dir: Path, sidecars: tuple[str, ...] = ()
) -> None:
    """Reject defective operator data before inference, including incomplete partitions."""
    if dataset_dir.name == EMPIRICAL_DATASET:
        for directory in (dataset_dir, private_dir):
            if {p.name for p in directory.iterdir() if p.is_dir()} != set(
                EMPIRICAL_STUDIES
            ):
                raise EvaluatorError(
                    "operator error: empirical collection requires all three studies"
                )
        for name in EMPIRICAL_STUDIES:
            validate_inputs(dataset_dir / name, private_dir / name)
        return
    truth_path, focal = _truth_files(dataset_dir, private_dir)
    truth = _read_truth(truth_path)
    labels = []
    widths = []
    with (dataset_dir / "msa.fasta").open(encoding="utf-8") as stream:
        for line in stream:
            if line.startswith(">"):
                name = line[1:].split()
                if not name or (focal and len(name) != 1):
                    raise EvaluatorError("operator error: expected a sequence identifier")
                labels.append(name[0])
                widths.append(0)
            elif line.strip():
                if not widths:
                    raise EvaluatorError("operator error: missing FASTA header")
                widths[-1] += len(line.strip())
    if (
        len(set(widths)) != 1
        or not widths[0]
        or len(set(labels)) != len(labels)
        or set(labels) != _leaves(truth)
    ):
        raise EvaluatorError(
            "operator error: rectangular alignment and exact truth taxa required"
        )
    bits = _taxon_bits(truth)
    splits = _split_masks(truth, bits)
    if focal:
        _quartets(focal, bits, splits)
    if dataset_dir.parent.name == EMPIRICAL_DATASET:
        _critical_splits(private_dir, bits, splits)
    if "loci.tsv" in sidecars:
        with (dataset_dir / "loci.tsv").open(encoding="utf-8") as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            if reader.fieldnames != ["locus", "start", "end"]:
                raise EvaluatorError("operator error: invalid locus header")
            loci = list(reader)
        stop = 0
        names = set()
        for row in loci:
            if None in row or None in row.values():
                raise EvaluatorError("operator error: invalid locus row")
            name, start, end = row["locus"], int(row["start"]), int(row["end"])
            if not name or name in names or start != stop + 1 or end < start:
                raise EvaluatorError("operator error: invalid locus boundaries")
            names.add(name)
            stop = end
        if len(loci) < 2 or stop != widths[0]:
            raise EvaluatorError("operator error: incomplete locus boundaries")


def score_run(
    dataset_dir: Path, out_path: Path, private_dir: Path, wall_s: float
) -> dict:
    """Score one alignment; the runner measures and records inference separately."""
    dataset_dir, private_dir = Path(dataset_dir), Path(private_dir)
    truth, focal = _truth_files(dataset_dir, private_dir)
    if dataset_dir.name == EMPIRICAL_DATASET:
        return _score_studies(Path(out_path), private_dir)
    scores = score_tree(truth, Path(out_path), focal)
    scores.pop("quartet_counts", None)
    return scores


def _critical_splits(private: Path, bits: dict, reference: set[int]) -> list[int]:
    """Check each declared group against an unrooted edge of the published tree."""
    try:
        groups = json.loads((private / "critical-groups.json").read_bytes())
    except (OSError, ValueError) as error:
        raise EvaluatorError(
            "operator error: unreadable empirical critical groups"
        ) from error
    if not isinstance(groups, dict) or not groups:
        raise EvaluatorError("operator error: missing empirical critical groups")
    full = (1 << len(bits)) - 1
    splits = []
    for names in groups.values():
        if (
            not isinstance(names, list)
            or not all(isinstance(name, str) and name in bits for name in names)
            or len(names) != len(set(names))
        ):
            raise EvaluatorError("operator error: invalid empirical group members")
        side = sum(bits[name] for name in names)
        split = full ^ side if side & 1 else side
        if split not in reference:
            raise EvaluatorError(
                "operator error: empirical group absent from published tree"
            )
        if split in splits:
            raise EvaluatorError("operator error: duplicate empirical group split")
        splits.append(split)
    return splits


def _score_studies(out: Path, private: Path) -> dict:
    """Give each study one vote, including failed or unresolved estimates."""
    studies = {}
    for name in EMPIRICAL_STUDIES:
        directory = private / name
        truth = _read_truth(directory / "true.nwk")
        bits = _taxon_bits(truth)
        reference = _split_masks(truth, bits)
        groups = _critical_splits(directory, bits, reference)
        estimated = _estimated_splits(out / name / "out.nwk", bits)
        if estimated is None:
            studies[name] = {"status": "invalid", "rapid_quality": 0.0}
            continue
        shared = len(reference & estimated)
        agreement = 2 * shared / (len(reference) + len(estimated))
        recovery = sum(split in estimated for split in groups) / len(groups)
        studies[name] = {"status": "ok", "rapid_quality": (agreement + recovery) / 2}
    return summarize_studies(studies)


def apply_study_runs(studies: dict, item_runs: dict) -> float:
    """Attach inference outcomes to study reports and return their total charged time."""
    charged = 0.0
    for name, study in studies.items():
        run = item_runs[name]
        if run["status"] != "ok":
            study.update(status=run["status"], rapid_quality=0.0)
        study["inference_s"] = run["wall_s"]
        study["ranking_inference_s"] = (
            run["wall_s"] if study["status"] == "ok" else run["cap_s"]
        )
        charged += study["ranking_inference_s"]
    return charged


def summarize_studies(studies: dict, item_runs: dict | None = None) -> dict:
    """Combine study scores with the runner's independent exit states and times."""
    if item_runs is not None:
        studies = {name: dict(studies[name]) for name in EMPIRICAL_STUDIES}
        charged = apply_study_runs(studies, item_runs)
    failed = sum(study["status"] != "ok" for study in studies.values())
    metrics = {
        "failed": failed == len(studies),
        "failed_cases": failed,
        "rapid_quality": fmean(study["rapid_quality"] for study in studies.values()),
        "studies": studies,
        "reason": "no valid empirical study output" if failed == len(studies) else None,
    }
    if item_runs is not None:
        metrics["ranking_inference_s"] = charged
    return metrics


def _estimated_splits(path: Path, bits: dict) -> set[int] | None:
    if path.parent.is_symlink() or path.is_symlink() or not path.is_file():
        return None
    try:
        tree = _read_tree(path)
    except (OSError, ValueError):
        return None
    if _leaves(tree) != bits.keys():
        return None
    return _split_masks(tree, bits)


class EvaluatorError(ValueError):
    """An operator reference file is missing or invalid."""


class InvalidOutputError(ValueError):
    """A submitted tree is unreadable or has the wrong taxon set."""


def score_tree(
    truth_path: Path, estimated_path: Path, focal_path: Path | None = None
) -> dict:
    """Score exact unrooted splitting and induced quartet topologies."""
    truth = _read_truth(truth_path)
    bits = _taxon_bits(truth)
    reference = _split_masks(truth, bits)
    quartets = _quartets(focal_path, bits, reference) if focal_path else []
    if estimated_path.is_symlink() or not estimated_path.is_file():
        raise InvalidOutputError("missing or invalid estimated tree")
    try:
        tree = _read_tree(estimated_path)
    except (OSError, ValueError) as error:
        raise InvalidOutputError("invalid estimated Newick") from error
    if _leaves(tree) != bits.keys():
        raise InvalidOutputError("estimated leaf set differs from input")
    estimated = _split_masks(tree, bits)
    shared = len(reference & estimated)
    total = len(reference) + len(estimated)
    f1 = 2 * shared / total if total else 1.0
    recall = shared / len(reference) if reference else float(not estimated)
    max_splits = max(0, len(bits) - 3)
    result = {
        "failed": False,
        "reason": None,
        "rapid_quality": recall,
        "true_split_recall": recall,
        "extra_incorrect_splits": len(estimated) - shared,
        "full_tree_nrf": 1.0 - f1,
        "bipartition_precision": shared / len(estimated)
        if estimated
        else float(not reference),
        "bipartition_recall": recall,
        "bipartition_f1": f1,
        "resolved_fraction": len(estimated) / max_splits if max_splits else 0.0,
        "focal_unresolved_count": 0,
        "failed_cases": 0,
    }
    if quartets:
        counts = Counter(
            dict.fromkeys(("correct", "unresolved", "wrong_1", "wrong_2"), 0)
        )
        edge_votes = defaultdict(list)
        for edge, quartet, expected, alternative in quartets:
            found = _resolution(estimated, quartet)
            edge_votes[edge].append(1 / 3 if found == -1 else float(found == expected))
            counts[
                {expected: "correct", alternative: "wrong_1", -1: "unresolved"}.get(
                    found, "wrong_2"
                )
            ] += 1
        focal = fmean(fmean(votes) for votes in edge_votes.values())
        result.update(
            focal_recovery=focal,
            focal_accuracy=focal,
            focal_unresolved_count=counts["unresolved"],
            rapid_quality=(recall + focal) / 2,
            quartet_counts=dict(counts),
        )
    return result


def _read_tree(path: Path) -> dendropy.Tree:
    text = path.read_text(encoding="utf-8")
    # DendroPy discards an unfinished final tree or comment at EOF. A final
    # marker tree makes that boundary explicit without stripping quoted labels
    # or comments from the submitted Newick.
    marker = "~" * (text.count("~") + 1)  # impossible as a label in the input
    old_limit = sys.getrecursionlimit()
    try:
        sys.setrecursionlimit(max(old_limit, 20000))
        trees = dendropy.TreeList.get(
            data=f"{text}\n'{marker}';",
            schema="newick",
            taxon_namespace=dendropy.TaxonNamespace(is_case_sensitive=True),
            case_sensitive_taxon_labels=True,
            preserve_underscores=True,
        )
    except (
        ValueError,
        dendropy.utility.error.DataParseError,
        RecursionError,
    ) as error:
        raise ValueError("invalid Newick") from error
    finally:
        sys.setrecursionlimit(old_limit)
    if len(trees) != 2 or not trees[1].seed_node.is_leaf():
        raise ValueError("expected one complete Newick tree")
    final_taxon = trees[1].seed_node.taxon
    if final_taxon is None or final_taxon.label != marker:
        raise ValueError("expected one Newick tree")
    tree = trees[0]
    labels = [
        node.taxon.label for node in tree.leaf_node_iter() if node.taxon is not None
    ]
    if len(labels) != len(list(tree.leaf_node_iter())) or len(labels) != len(
        set(labels)
    ):
        raise ValueError("missing or duplicate leaves")
    return tree


def _read_truth(path: Path) -> dendropy.Tree:
    try:
        return _read_tree(path)
    except (OSError, ValueError) as error:
        raise EvaluatorError("operator error: unreadable true tree") from error


def _leaves(tree: dendropy.Tree) -> set[str]:
    return {node.taxon.label for node in tree.leaf_node_iter()}


def _taxon_bits(tree: dendropy.Tree) -> dict[str, int]:
    return {label: 1 << i for i, label in enumerate(sorted(_leaves(tree)))}


def _split_masks(tree: dendropy.Tree, bits: dict[str, int]) -> set[int]:
    """Orient each nontrivial split away from a fixed tip, independent of rooting."""
    full = (1 << len(bits)) - 1
    descendants = {}
    splits = set()
    for node in tree.postorder_node_iter():
        if node.is_leaf():
            side = bits[node.taxon.label]
        else:
            side = 0
            for child in node.child_node_iter():
                side |= descendants.pop(child)
        descendants[node] = side
        if 1 < side.bit_count() < len(bits) - 1:
            splits.add(full ^ side if side & 1 else side)
    return splits


def _resolution(splits: set[int], quartet: tuple[int, ...]) -> int:
    a, b, c, d = quartet
    all_four = a | b | c | d
    for split in splits:
        part = split & all_four
        if part.bit_count() == 2:
            if not part & a:
                part = all_four ^ part
            return 0 if part & b else 1 if part & c else 2
    return -1


def _quartets(path: Path, bits: dict[str, int], splits: set[int]) -> list:
    try:
        metadata = json.loads(path.read_text(encoding="utf-8"))
        if metadata["schema_version"] != 1 or not metadata["quartets"]:
            raise ValueError("empty or unknown schema")
        checked = []
        seen = set()
        for row in metadata["quartets"]:
            names, edge = row["taxa"], row["edge_id"]
            expected, alternative = (
                row["true_resolution"],
                row["alternative_resolution"],
            )
            key = (edge, frozenset(names))
            if (
                len(names) != 4
                or len(key[1]) != 4
                or key in seen
                or not isinstance(edge, str)
                or not edge
                or alternative not in (0, 1, 2)
                or expected not in (0, 1, 2)
                or alternative == expected
            ):
                raise ValueError("invalid or duplicate focal quartet")
            quartet = tuple(bits[name] for name in names)
            if _resolution(splits, quartet) != expected:
                raise ValueError("focal relationship disagrees with truth")
            seen.add(key)
            checked.append((edge, quartet, expected, alternative))
    except (OSError, ValueError, TypeError, KeyError) as error:
        raise EvaluatorError("operator error: invalid focal metadata") from error
    return checked
