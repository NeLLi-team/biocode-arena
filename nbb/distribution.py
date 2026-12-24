"""Dataset release membership and selection of the separate operator installation."""

import json
import os
from fnmatch import fnmatchcase
from pathlib import Path

import tomllib

from kit.recipes import rebuild

from . import hf_data

ROOT = Path(__file__).resolve().parents[1]


def recipe_for(bench: str) -> dict:
    """Read the pinned source definitions for installation and local tests."""
    recipes = rebuild.RECIPES / "public-rebuild-recipes.json"
    return json.loads(recipes.read_bytes()).get(bench, {})


def local_source_cases(bench: str) -> set[str]:
    """Return dataset IDs provided by either a pinned upstream recipe or HF."""
    recipe = recipe_for(bench)
    return set(recipe.get("datasets", {})) | set(hf_data.hf_cases_for(bench))


def local_cases(
    config: dict,
    ranked: list[str],
    recipe: dict,
    hf_cases: dict | None = None,
) -> list[str]:
    """Intersect the ranked panel with public upstream and HF transports."""
    hosted = (
        hf_data.hf_cases_for(config["bench"]["name"]) if hf_cases is None else hf_cases
    )
    available = []
    for name in ranked:
        row = config["datasets"][name]
        if (
            row.get("distribution") == "hold"
            or row.get("origin_label") == "Source unconfirmed"
        ):
            continue
        if name in hosted:
            if row.get("source_urls") and name not in recipe.get("datasets", {}):
                continue
            available.append(name)
            continue
        if (
            row.get("preparation") == "staged"
            or row.get("release_history") == "operator_only"
        ):
            continue
        public = row.get("distribution") == "public"
        rebuildable = (
            row.get("distribution") == "internal"
            and row.get("release_history") == "no_pinned_release_rebuild_from_upstream"
        )
        if recipe and (public or rebuildable) and name in recipe["datasets"]:
            available.append(name)
    return available


def rebuilt_cases(root: Path, bench: str, names: list[str]) -> bool:
    """Require completed receipts in a dedicated local rebuild directory."""
    try:
        rebuild.check_operator_overlap(root.resolve())
        cases = json.loads((root / rebuild.MARKER).read_bytes())["cases"]
        for name in names:
            files = cases.get(f"{bench}/{name}")
            if not isinstance(files, dict) or not files:
                return False
    except (OSError, ValueError, KeyError, TypeError, AttributeError):
        return False
    return True


# File layouts of the public evaluator and tool contracts, relative to a case.
# Item names consume one path component. Wildcards never cross directories.
PUBLIC_FILES = {
    "assembly": (
        ("manifest.tsv", "*.fastq.gz", "*.fq.gz"),
        ("refs/*.fna", "prepared.json"),
    ),
    "binning": (
        ("contigs.fna", "depth.tsv", "bams", "bam/*.bam", "bam/*.bam.bai"),
        ("truth.tsv",),
    ),
    "orthologs": (
        ("proteomes.tar",),
        ("ids.txt", "truth.tsv", "uncertain.tsv", "scoring.json"),
    ),
    "genecalling": (("*/genome.fna",), ("*/truth.tsv", "*/starts.tsv")),
    "homology": (
        ("queries.faa", "db.faa"),
        ("truth.tsv", "truth_meta.json", "completeness.json"),
    ),
    "msa": (("*/in.fasta",), ("*/ref.fasta", "provenance.json")),
    "phylo": (
        (
            "msa.fasta",
            "loci.tsv",
            "stats.json",
            "true.nwk",
            "true.nwk.log",
            "truth/true.nwk",
            "truth/name_map.tsv",
            "*/msa.fasta",
        ),
        (
            "true.nwk",
            "focal.json",
            "*/true.nwk",
            "*/name_map.tsv",
            "*/critical-groups.json",
        ),
    ),
    "readmapping": (
        ("ref.fa", "manifest.tsv", "*.fastq.gz"),
        ("truth.tsv", "id-crosswalk.tsv"),
    ),
    "variantcalling": (
        ("ref.fa", "ref.fa.fai", "reads.bam", "reads.bam.bai"),
        ("truth.vcf.gz", "truth.vcf.gz.tbi", "confident.bed"),
    ),
}


def configuration(bench: str) -> dict:
    """Read the release authority for a real source category."""
    if bench not in PUBLIC_FILES:
        raise ValueError(f"no public data contract for category {bench!r}")
    with (ROOT / "benches" / bench / "bench.toml").open("rb") as stream:
        return tomllib.load(stream)


def public_file(parts: tuple[str, ...], config: dict) -> bool:
    """Require explicit public dataset membership and a recognized file shape."""
    if len(parts) < 4:
        return False
    role, bench, case, *relative = parts
    if role not in ("processed", "private") or bench not in PUBLIC_FILES:
        return False
    if case == "dev":
        allowed = config["bench"].get("public_dev_sets", [config["bench"]["dev_set"]])
        if len(relative) < 2 or relative.pop(0) not in allowed:
            return False
    elif config.get("datasets", {}).get(case, {}).get("distribution") != "public":
        return False
    for pattern in PUBLIC_FILES[bench][role == "private"]:
        glob = pattern.split("/")
        if len(glob) == len(relative) and all(
            fnmatchcase(name, mask) for name, mask in zip(relative, glob, strict=True)
        ):
            return True
    return False


def operator_root(bench: str) -> Path | None:
    """Return the operator-selected root, including the existing rapid alias."""
    path = os.environ.get("NBB_INTERNAL_DATA")
    if not path and bench == "phylo":
        path = os.environ.get("NBB_PHYLO_RAPID_PRIVATE")
    return Path(path).expanduser().resolve() if path else None
