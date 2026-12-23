"""Score orthogroup co-membership at a specified ancestral root, including in-paralogs.

The closed-world mode treats every unmasked outsider as a negative for the focal
family. Open-world mode restricts outsiders to proteins listed in the truth.
This module is self-contained so agent sandboxes can import or execute it beside
only the supplied development data.
"""

import argparse
import json
import re
import tarfile
from collections import Counter, defaultdict
from collections.abc import Iterable, Iterator
from contextlib import contextmanager
from math import comb
from pathlib import Path
from typing import BinaryIO

FLAT_FASTA_RE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*\.faa")


def _rows(path: Path, columns: int) -> Iterator[list[str]]:
    with path.open(encoding="utf-8") as stream:
        for line_no, line in enumerate(stream, start=1):
            fields = line.rstrip("\n").split("\t")
            if len(fields) != columns or any(
                not field or any(char.isspace() for char in field) for field in fields
            ):
                raise ValueError(
                    f"{path}:{line_no}: expected {columns} tab-delimited identifier(s)"
                )
            yield fields


def _read_ids(path: Path) -> set[str]:
    genes = set()
    for (gene,) in _rows(path, 1):
        if gene in genes:
            raise ValueError(f"{path}: duplicate input protein {gene!r}")
        genes.add(gene)
    if not genes:
        raise ValueError(f"{path}: empty input universe")
    return genes


def _membership(path: Path, universe: set[str]) -> dict[str, str]:
    groups = {}
    for group, gene in _rows(path, 2):
        if gene not in universe or gene in groups:
            raise ValueError(f"{path}: unknown or repeated protein {gene!r}")
        groups[gene] = group
    return groups


class InvalidOutputError(ValueError):
    """A submitted partition does not cover the input exactly once."""


def _partition(path: Path, universe: set[str]) -> dict[str, str]:
    try:
        predicted = _membership(path, universe)
    except ValueError as error:
        raise InvalidOutputError(str(error)) from error
    missing = len(universe) - len(predicted)
    if missing:
        raise InvalidOutputError(f"predicted partition missing {missing} input protein(s)")
    return predicted


def _read_uncertain(
    path: Path | None, groups: set[str], universe: set[str]
) -> dict[str, set[str]]:
    masks: dict[str, set[str]] = defaultdict(set)
    if path is None:
        return masks
    for group, gene in _rows(path, 2):
        if group not in groups or gene not in universe or gene in masks[group]:
            raise ValueError(
                f"{path}: unknown or repeated uncertainty assignment {(group, gene)!r}"
            )
        masks[group].add(gene)
    return masks


def score(
    truth: dict[str, str],
    predicted: dict[str, str],
    masks: dict[str, set[str]],
    *,
    open_world: bool,
) -> dict[str, str | float | int]:
    """Aggregate family-weighted counts without enumerating protein pairs."""
    return _score_families(
        truth, predicted, masks, _certain_families(truth, masks), open_world=open_world
    )


def _certain_families(
    truth: dict[str, str], masks: dict[str, set[str]]
) -> dict[str, set[str]]:
    families: dict[str, set[str]] = defaultdict(set)
    for gene, family in truth.items():
        families[family].add(gene)
    for family, members in families.items():
        members.difference_update(masks.get(family, ()))
    if not any(len(members) >= 2 for members in families.values()):
        raise ValueError("no reference family contains two certain proteins")
    return families


def _score_families(
    truth: dict[str, str],
    predicted: dict[str, str],
    masks: dict[str, set[str]],
    families: dict[str, set[str]],
    *,
    open_world: bool,
) -> dict[str, str | float | int]:
    eligible = truth.keys() if open_world else predicted.keys()
    sizes = Counter(predicted[gene] for gene in eligible)
    full_sizes = Counter(predicted.values())
    curated = {g for members in families.values() for g in members}
    curated_sizes = Counter(predicted[g] for g in curated)
    background = Counter(predicted[g] for g in predicted.keys() - truth.keys())
    precision_curated = precision_all = recall_bc = macro_sum = 0.0
    weighted_tp = weighted_fp = weighted_fn = 0.0
    exact = split_only = fused_only = split_and_fused = excluded = 0
    for family, certain in families.items():
        mask = masks.get(family, set())
        size = len(certain)
        overlap = Counter(predicted[gene] for gene in certain)
        masked_curated = Counter(predicted[g] for g in mask if g in curated)
        for group, count in overlap.items():
            precision_curated += count**2 / (
                curated_sizes[group] - masked_curated[group]
            )
            precision_all += count**2 / full_sizes[group]
            recall_bc += count**2 / size
        if size < 2:
            excluded += 1
            continue
        masked = Counter(predicted[gene] for gene in mask if gene in eligible)
        tp = sum(comb(count, 2) for count in overlap.values())
        fp = sum(
            count * (sizes[group] - masked[group] - count)
            for group, count in overlap.items()
        )
        macro_sum += 2 * tp / (tp + fp + comb(size, 2))
        weighted_tp += tp / (size - 1)
        weighted_fp += fp / (size - 1)
        weighted_fn += (comb(size, 2) - tp) / (size - 1)
        split, fused = len(overlap) > 1, fp > 0
        exact += not (split or fused)
        split_only += split and not fused
        fused_only += fused and not split
        split_and_fused += split and fused
    scored = len(families) - excluded
    precision_curated /= len(curated)
    precision_all /= len(curated)
    recall_bc /= len(curated)
    return {
        "scorer_version": "1.1.0",
        "bcubed_precision_curated": precision_curated,
        "bcubed_recall_curated": recall_bc,
        "bcubed_f1_curated": 2
        * precision_curated
        * recall_bc
        / (precision_curated + recall_bc),
        "bcubed_precision_all": precision_all,
        "bcubed_recall_all": recall_bc,
        "bcubed_f1_all": 2 * precision_all * recall_bc / (precision_all + recall_bc),
        "macro_f1": macro_sum / scored,
        "background_cluster_stats": {
            "background_proteins": sum(background.values()),
            "clusters": len(background),
            "cluster_size_histogram": {
                str(size): count
                for size, count in sorted(
                    Counter(full_sizes[g] for g in background).items()
                )
            },
            "singleton_clusters": sum(full_sizes[g] == 1 for g in background),
            "all_singletons": sum(n == 1 for n in full_sizes.values()),
        },
        "evaluation_mode": "open-world" if open_world else "closed-world",
        "weighted_pair_f1": 2
        * weighted_tp
        / (2 * weighted_tp + weighted_fp + weighted_fn),
        "weighted_pair_precision": weighted_tp / (weighted_tp + weighted_fp)
        if weighted_tp + weighted_fp > 0
        else 0.0,
        "weighted_pair_recall": weighted_tp / (weighted_tp + weighted_fn),
        "weighted_tp": weighted_tp,
        "weighted_fp": weighted_fp,
        "weighted_fn": weighted_fn,
        "input_proteins": len(predicted),
        "truth_proteins": len(truth),
        "predicted_groups": len(set(predicted.values())),
        "reference_families_scored": scored,
        "reference_families_excluded_lt2": excluded,
        "reference_families_exact": exact,
        "reference_families_split_only": split_only,
        "reference_families_fused_only": fused_only,
        "reference_families_split_and_fused": split_and_fused,
    }


@contextmanager
def _archive_members(archive: Path) -> Iterator[tarfile.TarFile]:
    """Open an uncompressed tar after checking every member type and name."""
    with tarfile.open(archive, mode="r:") as reader:
        seen = set()
        for member in reader:
            if (
                member.type not in (tarfile.REGTYPE, tarfile.AREGTYPE)
                or member.sparse is not None
                or FLAT_FASTA_RE.fullmatch(member.name) is None
                or member.name in seen
                or member.size < 0
            ):
                raise ValueError(f"Unsafe or repeated archive member {member.name!r}")
            seen.add(member.name)
        if not seen:
            raise ValueError("No FASTA members in archive")
        yield reader


def _fasta_streams(archive: Path) -> Iterator[tuple[str, BinaryIO]]:
    """Yield one checked read stream per regular FASTA archive member."""
    with _archive_members(archive) as reader:
        for member in reader.getmembers():
            stream = reader.extractfile(member)
            if stream is None:
                raise ValueError(f"Unreadable archive member {member.name!r}")
            with stream:
                yield member.name, stream


def _add_fasta_ids(lines: Iterable[bytes], name: str, proteins: set[str]) -> None:
    count = 0
    for raw in lines:
        if not raw.startswith(b">"):
            continue
        header = raw[1:].decode("utf-8").split(None, 1)
        if not header or header[0] in proteins:
            raise ValueError(f"{name}: empty or repeated public FASTA ID")
        proteins.add(header[0])
        count += 1
    if count == 0:
        raise ValueError(f"{name}: no public FASTA IDs")


def _public_ids(dataset: Path) -> set[str]:
    proteins: set[str] = set()
    archive = dataset / "proteomes.tar"
    proteomes = dataset / "proteomes"
    if archive.exists():
        if proteomes.exists():
            raise ValueError("Dataset has both proteomes.tar and a proteomes directory")
        for name, stream in _fasta_streams(archive):
            _add_fasta_ids(stream, name, proteins)
        return proteins
    for fasta in sorted(proteomes.glob("*.faa")):
        with fasta.open("rb") as handle:
            _add_fasta_ids(handle, str(fasta), proteins)
    return proteins


def _open_world(path: Path) -> bool:
    if not path.exists():
        return False
    config = json.loads(path.read_text(encoding="utf-8"))
    match config:
        case {"open_world": bool() as open_world}:
            return open_world
        case _:
            raise ValueError(f"{path}: expected an open_world boolean")


def score_run(
    dataset_dir: Path,
    out_path: Path,
    private_dir: Path,
    wall_s: float | None,  # noqa: ARG001  # Arena signature, score is time-independent.
) -> dict[str, str | float | int | None]:
    """Score arena predictions. Invalid reference data raise evaluator errors."""
    private = Path(private_dir)
    universe = _read_ids(private / "ids.txt")
    public_ids = _public_ids(Path(dataset_dir))
    if universe != public_ids:
        raise ValueError(
            "private ids.txt disagrees with public FASTA: "
            f"{len(public_ids - universe)} missing, {len(universe - public_ids)} extra"
        )
    truth = _membership(private / "truth.tsv", universe)
    uncertain = private / "uncertain.tsv"
    masks = _read_uncertain(
        uncertain if uncertain.exists() else None, set(truth.values()), universe
    )
    families = _certain_families(truth, masks)
    open_world = _open_world(private / "scoring.json")
    try:
        predicted = _partition(Path(out_path), universe)
    except OSError as error:
        raise InvalidOutputError(str(error)) from error
    scores = _score_families(truth, predicted, masks, families, open_world=open_world)
    return {**scores, "failed": False, "reason": None}


def main() -> int:
    """Validate the predicted partition and print JSON scores on a 0 to 1 scale."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_id_file", type=Path)
    parser.add_argument("truth_tsv", type=Path)
    parser.add_argument("pred_tsv", type=Path)
    parser.add_argument("--uncertain", type=Path)
    parser.add_argument("--open-world", action="store_true")
    args = parser.parse_args()
    try:
        universe = _read_ids(args.input_id_file)
        truth = _membership(args.truth_tsv, universe)
        predicted = _partition(args.pred_tsv, universe)
        masks = _read_uncertain(args.uncertain, set(truth.values()), universe)
        scores = score(truth, predicted, masks, open_world=args.open_world)
    except (ValueError, OSError) as error:
        parser.error(str(error))
    print(json.dumps(scores, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
