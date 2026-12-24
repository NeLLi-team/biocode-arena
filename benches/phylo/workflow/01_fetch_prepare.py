#!/usr/bin/env python3
"""Fetch pinned upstream archives and prepare public phylogeny benchmark panels."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import logging
import os
import random
import re
import shutil
import subprocess
import tarfile
import time
import zipfile
from collections import defaultdict
from pathlib import Path

import dendropy
import tomllib
from Bio import AlignIO, SeqIO

logger = logging.getLogger(__name__)

WORKFLOW_DIR = Path(__file__).resolve().parent
BENCH_DIR = WORKFLOW_DIR.parent
ROOT = BENCH_DIR.parents[1]
USER_AGENT = "biocode-arena/1.0"
ALL_DATASETS = ("dev/mini", "ft2-aa1250", "published-hard-empirical-phylogenies")
DEV_MINI_SPEC = (
    60,
    42,
    "DNA",
    "GTR{1.2,3.5,0.8,0.9,4.1}+F{0.3,0.2,0.2,0.3}+G4{0.6}",
    800,
)
FT2_CITATION = (
    "Price MN, Dehal PS, Arkin AP (2010) FastTree 2 - approximately "
    "maximum-likelihood trees for large alignments. PLoS ONE 5:e9490. "
    "doi:10.1371/journal.pone.0009490"
)
KAY_TRIO = (
    ("nuclear", "n", "Heimdallarchaeia", 103, 6),
    ("mitochondrial", "m", "Alphaproteobacteria_excluding_Magnetococcales", 103, 38),
    ("plastid", "p", "five_cyanobacteria_excluding_Gloeobacter", 26, 5),
)


def sha256_file(path: Path) -> str:
    """Return the hex SHA-256 digest of a file."""
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _source_name(url: str) -> str:
    """Derive local archive filename matching kit/recipes/rebuild.py."""
    return url.rsplit("/", 1)[-1].split("?", 1)[0]


def load_pins(requested: list[str]) -> dict[str, tuple[str, int, str]]:
    """Read and deduplicate pinned archive metadata from bench.toml."""
    cfg = tomllib.loads((BENCH_DIR / "bench.toml").read_text(encoding="utf-8"))
    pins: dict[str, tuple[str, int, str]] = {}
    for name in requested:
        row = cfg["dev"]["mini"] if name == "dev/mini" else cfg["datasets"][name]
        for url, size, digest in zip(
            row["source_urls"], row["source_bytes"], row["source_sha256"], strict=True
        ):
            fname = _source_name(url)
            pin = (url.partition("#")[0], int(size), digest)
            if fname in pins and pins[fname] != pin:
                raise ValueError(f"conflicting bench.toml pins for {fname}")
            pins[fname] = pin
    return pins


def _resume_curl(fname: str, url: str, part: Path, size: int) -> None:
    """Stream url into part with progress-aware resume retries."""
    max_stalls, max_attempts, stalls = 8, 200, 0
    for _ in range(max_attempts):
        before = part.stat().st_size if part.is_file() else 0
        proc = subprocess.run(
            [
                "curl",
                "-fL",
                "-C",
                "-",
                "--connect-timeout",
                "30",
                "--speed-limit",
                "1024",
                "--speed-time",
                "120",
                "-A",
                USER_AGENT,
                "-sS",
                "-o",
                str(part),
                url,
            ],
            check=False,
        )
        after = part.stat().st_size if part.is_file() else 0
        if after == size:
            return
        if proc.returncode == 33 or after > size:
            part.unlink(missing_ok=True)
            after = 0
        if after > before:
            stalls, delay = 0, 2
        else:
            stalls += 1
            if stalls >= max_stalls:
                raise ValueError(
                    f"{fname}: download stalled after {max_stalls} failed attempts"
                )
            delay = min(30, 5 * stalls)
        logger.warning(
            "Retrying %s (%d/%d bytes, curl exit %d) in %ds",
            fname,
            after,
            size,
            proc.returncode,
            delay,
        )
        time.sleep(delay)
    raise ValueError(f"{fname}: download exceeded {max_attempts} resume attempts")


def fetch_source(raw_dir: Path, fname: str, url: str, size: int, expected: str) -> Path:
    """Verify a cached upstream source or download it with resume and SHA-256 check."""
    raw_dir.mkdir(parents=True, exist_ok=True)
    target = raw_dir / fname
    if target.is_file():
        if target.stat().st_size != size or sha256_file(target) != expected:
            raise ValueError(
                f"{fname}: cached file differs from pin "
                f"({size} bytes, {expected[:12]}...)"
            )
        return target
    part = raw_dir / f"{fname}.part"
    if part.is_file():
        part_size = part.stat().st_size
        if part_size == size and sha256_file(part) == expected:
            part.replace(target)
            return target
        if part_size >= size:
            part.unlink()
    logger.info("Downloading %s (%d bytes)", fname, size)
    _resume_curl(fname, url, part, size)
    got_size = part.stat().st_size
    got_sha = sha256_file(part)
    if got_size != size or got_sha != expected:
        part.unlink(missing_ok=True)
        raise ValueError(
            f"{fname}: downloaded {got_size} bytes ({got_sha[:12]}...), "
            f"expected {size} bytes ({expected[:12]}...)"
        )
    part.replace(target)
    return target


def prepare_dir(target: Path, *, overwrite: bool) -> None:
    """Create a clean output directory without overwriting unowned data."""
    if target.exists():
        if not overwrite:
            raise FileExistsError(
                f"{target}: destination already exists; pass --overwrite to replace"
            )
        shutil.rmtree(target)
    target.mkdir(parents=True, exist_ok=True)


def write_tree(tree: dendropy.Tree, path: Path) -> None:
    """Write an unrooted Newick tree without internal node labels."""
    tree.write(
        path=str(path),
        schema="newick",
        suppress_rooting=True,
        suppress_internal_node_labels=True,
    )


def rename_opaque(
    records: list[tuple[str, str]], tree: dendropy.Tree
) -> dict[str, str]:
    """Map source taxon names to opaque T000001.. IDs in record order."""
    ids = {name: f"T{idx + 1:06d}" for idx, (name, _) in enumerate(records)}
    tips = [leaf.taxon.label for leaf in tree.leaf_node_iter()]
    if len(ids) != len(records) or len(set(tips)) != len(tips):
        raise ValueError("duplicate taxon names in alignment or tree")
    if set(ids) != set(tips):
        raise ValueError("alignment and tree taxon sets differ")
    if len({len(seq) for _, seq in records}) != 1:
        raise ValueError("alignment sequences differ in length")
    for leaf in tree.leaf_node_iter():
        leaf.taxon.label = ids[leaf.taxon.label]
    return ids


def _iqtree_bin() -> Path:
    """Locate iqtree3 in the locked phylo Pixi environment or on PATH."""
    candidate = ROOT / ".pixi" / "envs" / "phylo" / "bin" / "iqtree3"
    if candidate.is_file():
        return candidate
    found = shutil.which("iqtree3")
    if found is not None:
        return Path(found)
    raise FileNotFoundError("iqtree3 not found; install pixi environment 'phylo'")


def prepare_dev_mini(data_root: Path, ar53_path: Path, *, overwrite: bool) -> None:
    """Build dev/mini from a seeded 60-tip GTDB r232 subtree and AliSim."""
    tips_n, seed, seqtype, model, length = DEV_MINI_SPEC
    out = data_root / "processed" / "phylo" / "dev" / "mini"
    prepare_dir(out, overwrite=overwrite)
    tree = dendropy.Tree.get(
        path=str(ar53_path), schema="newick", preserve_underscores=True
    )
    keep = random.Random(seed).sample(list(tree.taxon_namespace), tips_n)
    tree.retain_taxa(keep)
    for idx, leaf in enumerate(tree.leaf_node_iter()):
        leaf.taxon.label = f"T{idx + 1:06d}"
    write_tree(tree, out / "true.nwk")
    prefix = out / "alisim"
    subprocess.run(
        [
            str(_iqtree_bin()),
            "--alisim",
            str(prefix),
            "-t",
            str(out / "true.nwk"),
            "-m",
            model,
            "--length",
            str(length),
            "--seqtype",
            seqtype,
            "-seed",
            str(seed),
            "-redo",
            "-af",
            "fasta",
        ],
        check=True,
        stdout=subprocess.DEVNULL,
    )
    recs = list(SeqIO.parse(str(prefix) + ".fa", "fasta"))
    if {r.id for r in recs} != {leaf.taxon.label for leaf in tree.leaf_node_iter()}:
        raise ValueError("dev/mini: AliSim output taxa differ from tree")
    (out / "msa.fasta").write_text(
        "".join(f">{r.id}\n{r.seq}\n" for r in recs), encoding="utf-8"
    )
    for suffix in (".fa", ".unaligned.fa"):
        Path(str(prefix) + suffix).unlink(missing_ok=True)
    (out / "true.nwk.log").unlink(missing_ok=True)
    logger.info("Built phylo/dev/mini (%d taxa x %d sites)", len(recs), length)


def prepare_ft2(
    data_root: Path, archive: Path, source_url: str, *, overwrite: bool
) -> None:
    """Build ft2-aa1250 directly from pinned aa1250.tar.gz."""
    out = data_root / "processed" / "phylo" / "ft2-aa1250"
    prepare_dir(out, overwrite=overwrite)
    with tarfile.open(archive, "r:gz") as tar:
        aln_reader = tar.extractfile("COG1024.sim.p")
        tree_reader = tar.extractfile("COG1024.sim.trim.tree")
        if aln_reader is None or tree_reader is None:
            raise ValueError("aa1250.tar.gz missing expected COG1024 members")
        aln_text = aln_reader.read().decode("utf-8")
        tree_text = tree_reader.read().decode("utf-8")
    fix = str.maketrans("?.", "--")
    records = [
        (r.id, str(r.seq).upper().translate(fix))
        for r in AlignIO.read(io.StringIO(aln_text), "phylip")
    ]
    tree = dendropy.Tree.get(data=tree_text, schema="newick", preserve_underscores=True)
    ids = rename_opaque(records, tree)
    if len(ids) != 1250:
        raise ValueError(f"ft2-aa1250: expected 1250 taxa, got {len(ids)}")
    truth_dir = out / "truth"
    truth_dir.mkdir(parents=True, exist_ok=True)
    (out / "msa.fasta").write_text(
        "".join(f">{ids[name]}\n{seq}\n" for name, seq in records), encoding="utf-8"
    )
    write_tree(tree, truth_dir / "true.nwk")
    (truth_dir / "name_map.tsv").write_text(
        "".join(f"{name}\t{tid}\n" for name, tid in ids.items()), encoding="utf-8"
    )
    n_sites = len(records[0][1])
    gaps = sum(seq.count("-") for _, seq in records)
    stats = {
        "dataset": "ft2-aa1250",
        "type": "aa",
        "n_taxa": len(records),
        "n_sites": n_sites,
        "gap_fraction": round(gaps / (len(records) * n_sites), 4),
        "source_url": source_url,
        "citation": FT2_CITATION,
    }
    (out / "stats.json").write_text(json.dumps(stats, indent=1), encoding="utf-8")
    logger.info("Built phylo/ft2-aa1250 (%d taxa x %d sites)", len(records), n_sites)


def _unrooted_splits(tree: dendropy.Tree, names: set[str]) -> set[frozenset[str]]:
    """Return canonical nontrivial bipartitions of an unrooted tree."""
    result: set[frozenset[str]] = set()
    for node in tree.preorder_node_iter():
        side = frozenset(leaf.taxon.label for leaf in node.leaf_iter())
        if 1 < len(side) < len(names) - 1:
            comp = frozenset(names - side)
            result.add(min(side, comp, key=lambda s: (len(s), sorted(s))))
    return result


def _canonical_split(group: set[str], names: set[str]) -> frozenset[str]:
    side = frozenset(group)
    comp = frozenset(names - side)
    return min(side, comp, key=lambda s: (len(s), sorted(s)))


def _write_empirical_study(
    data_root: Path,
    tag: str,
    records: list[tuple[str, str]],
    ref_tree: dendropy.Tree,
    groups: dict[str, list[str]],
) -> None:
    """Sort taxa deterministically by SHA-256 and write one empirical study."""
    ordered = sorted(
        records,
        key=lambda row: hashlib.sha256(f"{tag}/{row[0]}".encode()).digest(),
    )
    names = rename_opaque(ordered, ref_tree)
    base = "published-hard-empirical-phylogenies"
    proc_dir = data_root / "processed" / "phylo" / base / tag
    priv_dir = data_root / "private" / "phylo" / base / tag
    proc_dir.mkdir(parents=True, exist_ok=True)
    priv_dir.mkdir(parents=True, exist_ok=True)
    (proc_dir / "msa.fasta").write_text(
        "".join(f">{names[n]}\n{seq}\n" for n, seq in ordered), encoding="utf-8"
    )
    write_tree(ref_tree, priv_dir / "true.nwk")
    (priv_dir / "name_map.tsv").write_text(
        "source_tip\tarena_tip\n"
        + "".join(f"{n}\t{tid}\n" for n, tid in names.items()),
        encoding="utf-8",
    )
    mapped = {g: sorted(names[t] for t in members) for g, members in groups.items()}
    (priv_dir / "critical-groups.json").write_text(
        json.dumps(mapped, indent=2) + "\n", encoding="utf-8"
    )
    logger.info(
        "Built %s/%s (%d taxa, %d groups)", base, tag, len(ordered), len(mapped)
    )


def _build_coleman(data_root: Path, focal_zip: Path, species_table: Path) -> None:
    """Prepare empirical-coleman from Coleman et al. (2021) Figshare deposits."""
    with zipfile.ZipFile(focal_zip) as archive:
        fa_text = archive.read(
            "FocalAnalysis/bac_species_tree_concatenation.fasta"
        ).decode("utf-8")
        tre_text = archive.read("FocalAnalysis/bac_species_tree.tre").decode("utf-8")
    records = [(r.id, str(r.seq)) for r in SeqIO.parse(io.StringIO(fa_text), "fasta")]
    tree = dendropy.Tree.get(data=tre_text, schema="newick", preserve_underscores=True)
    names = {name for name, _ in records}
    ref_splits = _unrooted_splits(tree, names)
    phyla: dict[str, set[str]] = defaultdict(set)
    with species_table.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            phylum = next(
                s[3:] for s in row["GTDB Taxonomy"].split(";") if s.startswith("p__")
            )
            phyla[phylum].add(row["ShortCode"])
    groups = {
        k: sorted(v)
        for k, v in phyla.items()
        if len(v) > 1 and _canonical_split(v, names) in ref_splits
    }
    if len(records) != 265 or len(groups) != 40:
        raise ValueError(
            f"empirical-coleman: expected 265 taxa / 40 groups, "
            f"got {len(records)} / {len(groups)}"
        )
    _write_empirical_study(data_root, "empirical-coleman", records, tree, groups)


def _build_martijn(data_root: Path, aln_gz: Path) -> None:
    """Prepare empirical-martijn from Dryad/Zenodo alignment and digitized Fig. 11."""
    fa_text = gzip.decompress(aln_gz.read_bytes()).decode("utf-8")
    records = [(r.id, str(r.seq)) for r in SeqIO.parse(io.StringIO(fa_text), "fasta")]
    ref_meta = json.loads(
        (WORKFLOW_DIR / "martijn_fig11_ref.json").read_text(encoding="utf-8")
    )
    tree = dendropy.Tree.get(
        data=ref_meta["newick"], schema="newick", preserve_underscores=True
    )
    groups = ref_meta["critical_groups"]
    if len(records) != 87 or len(groups) != 3:
        raise ValueError(
            f"empirical-martijn: expected 87 taxa / 3 groups, "
            f"got {len(records)} / {len(groups)}"
        )
    _write_empirical_study(data_root, "empirical-martijn", records, tree, groups)


def _parse_kay_blocks(path: Path) -> tuple[list[dict[str, str]], list[int]]:
    """Parse sequential PHYLIP partitions from Kay et al. (2025) concatenation.phy."""
    lines = iter(
        line.strip()
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    )
    blocks: list[dict[str, str]] = []
    widths: list[int] = []
    for header in lines:
        count, sites = map(int, header.split())
        rows: dict[str, str] = {}
        for _ in range(count):
            label, sequence = next(lines).split()
            if label in rows or len(sequence) != sites:
                raise ValueError(f"empirical-kay: invalid PHYLIP row for {label}")
            rows[label] = sequence
        blocks.append(rows)
        widths.append(sites)
    return blocks, widths


def _build_kay(data_root: Path, concat_phy: Path, tree_nwk: Path) -> None:
    """Prepare empirical-kay from Kay et al. (2025) Bristol deposits."""
    blocks, widths = _parse_kay_blocks(concat_phy)
    names = set().union(*blocks)
    tree = dendropy.Tree.get(
        path=str(tree_nwk), schema="newick", preserve_underscores=True
    )
    for node in tree.preorder_node_iter():
        if not node.is_leaf():
            node.label = None
        node.edge.length = None
    records = [
        (
            name,
            "".join(
                block.get(name, "-" * width)
                for block, width in zip(blocks, widths, strict=True)
            ),
        )
        for name in sorted(names)
    ]
    desc = {
        frozenset(leaf.taxon.label for leaf in node.leaf_iter()): node
        for node in tree.preorder_node_iter()
    }
    groups: dict[str, list[str]] = {}
    for comp, code, sister_name, expected, sister_n in KAY_TRIO:
        members = frozenset(n for n in names if re.match(code + r"[A-Z]", n))
        sisters = desc[members].sibling_nodes()
        if len(sisters) != 1 or len(members) != expected:
            raise ValueError(f"empirical-kay: unexpected {comp} clade structure")
        sister = frozenset(leaf.taxon.label for leaf in sisters[0].leaf_iter())
        if len(sister) != sister_n:
            raise ValueError(f"empirical-kay: unexpected {sister_name} sister size")
        groups[comp] = sorted(members)
        groups[sister_name] = sorted(sister)
        groups[f"{comp}__plus__{sister_name}"] = sorted(members | sister)
    if len(records) != 455 or sum(widths) != 15702:
        raise ValueError("empirical-kay: unexpected supermatrix dimensions")
    _write_empirical_study(data_root, "empirical-kay", records, tree, groups)


def prepare_empirical(
    data_root: Path, archives: dict[str, Path], *, overwrite: bool
) -> None:
    """Build published-hard-empirical-phylogenies (Coleman, Martijn, Kay)."""
    base = "published-hard-empirical-phylogenies"
    for role in ("processed", "private"):
        prepare_dir(data_root / role / "phylo" / base, overwrite=overwrite)
    _build_coleman(
        data_root,
        archives["23855054#FocalAnalysis.zip"],
        archives["25398545#SpeciesTable.tsv"],
    )
    _build_martijn(
        data_root,
        archives["content#alphaproteobacteria_mitochondria_stationarytrimmed.aln.gz"],
    )
    _build_kay(
        data_root,
        archives["concatenation.phy"],
        archives["calibrated_tree_readable.nwk"],
    )


def prepare_datasets(
    requested: list[str], data_root: Path, *, overwrite: bool = False
) -> None:
    """Fetch pinned sources and build requested public phylogeny datasets."""
    pins = load_pins(requested)
    raw_dir = data_root / "raw" / "downloads"
    archives = {
        fname: fetch_source(raw_dir, fname, url, size, digest)
        for fname, (url, size, digest) in sorted(pins.items())
    }
    if "dev/mini" in requested:
        prepare_dev_mini(data_root, archives["ar53_r232.tree"], overwrite=overwrite)
    if "ft2-aa1250" in requested:
        prepare_ft2(
            data_root,
            archives["aa1250.tar.gz"],
            pins["aa1250.tar.gz"][0],
            overwrite=overwrite,
        )
    if "published-hard-empirical-phylogenies" in requested:
        prepare_empirical(data_root, archives, overwrite=overwrite)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse CLI arguments."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--datasets",
        nargs="+",
        choices=ALL_DATASETS,
        default=list(ALL_DATASETS),
        help="Phylogeny datasets to prepare from original upstream sources.",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Replace existing prepared dataset directories.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    """Entry point."""
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    args = parse_args(argv)
    data_root = Path(os.environ.get("NBB_DATA") or ROOT / "data").expanduser().resolve()
    prepare_datasets(
        list(dict.fromkeys(args.datasets)), data_root, overwrite=args.overwrite
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
