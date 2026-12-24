#!/usr/bin/env python3
"""Fetch pinned upstream sources and prepare public assembly panels and refs."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import logging
import os
import shutil
import subprocess
import tempfile
import time
import zipfile
from pathlib import Path

import tomllib

logger = logging.getLogger(__name__)

BENCH_DIR = Path(__file__).resolve().parents[1]
ROOT = BENCH_DIR.parents[1]
SEED = 11
MINI_BASES = 200_000_000
COMPLETE_SUFFIX = "_complete_genome.fasta"
EASY_BUILDS: dict[str, tuple[str, str, str]] = {
    "easy-short": ("easy-short", "d6300-even", "illumina"),
    "easy-long": ("easy-long", "d6322-hmw", "ont"),
    "dev/mini": ("easy-short", "d6300-mini", "illumina"),
}
MEDIUM_DATASETS = ("medium-short", "medium-ont", "medium-hifi")
ALL_DATASETS = ("dev/mini", "easy-short", "easy-long", *MEDIUM_DATASETS)
VALID_DNA = frozenset("ACGTRYSWKMBDHVN")


def sha256_file(path: Path) -> str:
    """Return the hex SHA-256 digest of a file."""
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _seqkit_bin() -> Path:
    """Locate seqkit in the locked assembly Pixi environment or on PATH."""
    candidate = ROOT / ".pixi" / "envs" / "assembly" / "bin" / "seqkit"
    if candidate.is_file():
        return candidate
    found = shutil.which("seqkit")
    if found is not None:
        return Path(found)
    raise FileNotFoundError("seqkit not found; install pixi environment 'assembly'")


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


def fetch_verified(raw_dir: Path, url: str, size: int, expected: str) -> Path:
    """Verify a cached raw source or fetch it with resume and SHA-256 check."""
    raw_dir.mkdir(parents=True, exist_ok=True)
    fname = url.rsplit("/", 1)[-1]
    target = raw_dir / fname
    if target.is_file():
        if target.stat().st_size != size or sha256_file(target) != expected:
            raise ValueError(f"{fname}: cached file differs from pin")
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
    if part.stat().st_size != size or sha256_file(part) != expected:
        part.unlink(missing_ok=True)
        raise ValueError(f"{fname}: downloaded bytes differ from bench.toml pin")
    part.replace(target)
    return target


def link_or_copy(src: Path, dst: Path) -> None:
    """Place a regular file at dst using a hardlink when possible."""
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists() or dst.is_symlink():
        dst.unlink()
    try:
        os.link(src, dst)
    except OSError:
        shutil.copy2(src, dst)


def prepare_dir(target: Path, *, overwrite: bool) -> None:
    """Create a clean output directory without overwriting unowned data."""
    if target.exists():
        if not overwrite:
            raise FileExistsError(
                f"{target}: destination already exists; pass --overwrite to replace"
            )
        shutil.rmtree(target)
    target.mkdir(parents=True, exist_ok=True)


def extract_zymo_refs(zip_path: Path, refs_dir: Path) -> None:
    """Extract only closed bacterial *_complete_genome.fasta references."""
    refs_dir.mkdir(parents=True, exist_ok=True)
    kept = 0
    with zipfile.ZipFile(zip_path) as archive:
        for member in sorted(archive.namelist()):
            base = member.rsplit("/", 1)[-1]
            if base.endswith(COMPLETE_SUFFIX):
                name = base[: -len(COMPLETE_SUFFIX)]
                (refs_dir / f"{name}.fna").write_bytes(archive.read(member))
                kept += 1
    if not kept:
        raise ValueError(f"{zip_path}: no *{COMPLETE_SUFFIX} members found")


def _seqkit_stats(seqkit: Path, paths: list[Path]) -> list[tuple[int, int]]:
    out = subprocess.run(
        [str(seqkit), "stats", "-T", *map(str, paths)],
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    rows = [line.split("\t") for line in out.splitlines()[1:] if line]
    return [(int(r[3].replace(",", "")), int(r[4].replace(",", ""))) for r in rows]


def build_mini_reads(r1: Path, r2: Path, out_dir: Path) -> list[str]:
    """Subsample 0.2 Gbp (seed 11) from the paired D6300 MiSeq reads."""
    seqkit = _seqkit_bin()
    (n1, b1), (n2, b2) = _seqkit_stats(seqkit, [r1, r2])
    if n1 != n2:
        raise ValueError(f"easy-short pair out of sync: {n1} vs {n2}")
    prob = MINI_BASES / (b1 + b2)
    outs = [out_dir / "reads_1.fastq.gz", out_dir / "reads_2.fastq.gz"]
    for src, dst in zip((r1, r2), outs, strict=True):
        subprocess.run(
            [
                str(seqkit),
                "sample",
                "-p",
                f"{prob:.6f}",
                "-s",
                str(SEED),
                "-o",
                str(dst),
                str(src),
            ],
            check=True,
            capture_output=True,
        )
    return [o.name for o in outs]


def normalize_reference(source: Path, destination: Path, genome: str) -> None:
    """Normalize a RefSeq FASTA.gz into anonymous gNNNN_cMMMM contigs."""
    contigs = contig_bases = 0
    with (
        gzip.open(source, "rt", encoding="utf-8") as handle,
        destination.open("w", encoding="utf-8") as out,
    ):
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if contigs > 0 and contig_bases == 0:
                    raise ValueError(f"empty FASTA contig in {source}")
                contigs += 1
                contig_bases = 0
                out.write(f">{genome}_c{contigs:04d}\n")
                continue
            upper = line.upper()
            if contigs == 0 or set(upper) - VALID_DNA:
                raise ValueError(f"invalid FASTA sequence in {source}")
            out.write(upper + "\n")
            contig_bases += len(upper)
    if contig_bases == 0:
        raise ValueError(f"empty FASTA in {source}")


def prepare_easy(
    requested: list[str], data_root: Path, datasets: dict, *, overwrite: bool
) -> None:
    """Prepare requested easy-short, easy-long, and dev/mini panels."""
    raw_dir = data_root / "raw" / "downloads"
    needed_sources = {EASY_BUILDS[name][0] for name in requested if name in EASY_BUILDS}
    bundles: dict[str, Path] = {}
    fastqs: dict[str, list[Path]] = {}
    for src_name in sorted(needed_sources):
        row = datasets[src_name]
        rows = list(
            zip(
                row["source_urls"],
                row["source_bytes"],
                row["source_sha256"],
                strict=True,
            )
        )
        zips = [r for r in rows if r[0].endswith(".zip")]
        if len(zips) != 1:
            raise ValueError(f"{src_name}: expected one .zip reference bundle")
        bundles[src_name] = fetch_verified(
            raw_dir, zips[0][0], int(zips[0][1]), zips[0][2]
        )
        fastqs[src_name] = [
            fetch_verified(raw_dir, url, int(sz), sha)
            for url, sz, sha in rows
            if not url.endswith(".zip")
        ]

    for name in requested:
        if name not in EASY_BUILDS:
            continue
        src_name, sample, tech = EASY_BUILDS[name]
        proc_dir = data_root / "processed" / "assembly" / name
        priv_dir = data_root / "private" / "assembly" / name
        prepare_dir(proc_dir, overwrite=overwrite)
        prepare_dir(priv_dir, overwrite=overwrite)
        if name == "dev/mini":
            files = build_mini_reads(fastqs[src_name][0], fastqs[src_name][1], proc_dir)
        else:
            files = []
            for src in fastqs[src_name]:
                link_or_copy(src, proc_dir / src.name)
                files.append(src.name)
        (proc_dir / "manifest.tsv").write_text(
            f"sample\ttech\tfiles\n{sample}\t{tech}\t{','.join(files)}\n",
            encoding="utf-8",
        )
        extract_zymo_refs(bundles[src_name], priv_dir / "refs")
        logger.info("Built assembly/%s", name)


def prepare_medium_refs(
    requested: list[str], data_root: Path, datasets: dict, *, overwrite: bool
) -> None:
    """Fetch and normalize the 23 NCBI RefSeq references for assembly/medium-*."""
    medium_req = [name for name in requested if name in MEDIUM_DATASETS]
    if not medium_req:
        return
    raw_dir = data_root / "raw" / "downloads"
    pins = datasets[medium_req[0]]
    sources = [
        fetch_verified(raw_dir, url, int(sz), sha)
        for url, sz, sha in zip(
            pins["source_urls"],
            pins["source_bytes"],
            pins["source_sha256"],
            strict=True,
        )
    ]
    with tempfile.TemporaryDirectory(dir=raw_dir, prefix=".asm-refs-") as stage:
        stage_dir = Path(stage)
        built_refs: list[Path] = []
        for idx, src in enumerate(sources, 1):
            genome = f"g{idx:04d}"
            ref_path = stage_dir / f"{genome}.fna"
            normalize_reference(src, ref_path, genome)
            built_refs.append(ref_path)
        for name in medium_req:
            refs_dir = data_root / "private" / "assembly" / name / "refs"
            prepare_dir(refs_dir, overwrite=overwrite)
            for ref_path in built_refs:
                link_or_copy(ref_path, refs_dir / ref_path.name)
            logger.info("Built assembly/%s refs (%d genomes)", name, len(built_refs))


def prepare_datasets(
    requested: list[str], data_root: Path, *, overwrite: bool = False
) -> None:
    """Download pinned sources and prepare requested assembly upstream files."""
    cfg = tomllib.loads((BENCH_DIR / "bench.toml").read_text(encoding="utf-8"))
    datasets = cfg["datasets"]
    prepare_easy(requested, data_root, datasets, overwrite=overwrite)
    prepare_medium_refs(requested, data_root, datasets, overwrite=overwrite)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse CLI arguments."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--datasets",
        nargs="+",
        choices=ALL_DATASETS,
        default=list(ALL_DATASETS),
        help="Assembly datasets to prepare from pinned upstream sources.",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Replace existing prepared dataset or reference directories.",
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
