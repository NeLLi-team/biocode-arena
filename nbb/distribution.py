"""Dataset release membership and selection of the separate operator installation."""

import os
from fnmatch import fnmatchcase
from pathlib import Path

import tomllib

ROOT = Path(__file__).resolve().parents[1]

# File layouts of the public evaluator and tool contracts, relative to a case.
# Item names consume one path component. Wildcards never cross directories.
PUBLIC_FILES = {
    "assembly": (("manifest.tsv", "*.fastq.gz"), ("refs/*.fna", "prepared.json")),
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
            "stats.json",
            "true.nwk",
            "true.nwk.log",
            "truth/true.nwk",
            "truth/name_map.tsv",
        ),
        ("true.nwk",),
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
