#!/usr/bin/env python3
"""Download and verify the pinned variantcalling sources.

Step 1 of `nbb fetch variantcalling --rebuild`; 02_prepare.py runs next.

    python benches/variantcalling/workflow/01_fetch.py

Reads every source pin (URL, bytes, SHA-256) from benches/variantcalling/
bench.toml, which this script never writes, and puts each file under
$NBB_DATA/raw/downloads/<basename>. A file that is already there with the
pinned size and SHA-256 is kept. Full downloads resume where they stopped;
remote whole-genome BAMs tagged with a `#chr20` fragment are sliced directly
to chr20 via `samtools view -X` using an isolated temporary `.bai`. Every file
moves to its final name only after the checksum matches. Sources are public
GIAB / Google Genomics / ONT Open Data chr20 alignments, GIAB NIST v4.2.1 /
v5.0q truth sets and v3.6 stratifications, and the GRCh38 no-alt reference.

    python benches/variantcalling/workflow/01_fetch.py --datasets chr20-hifi

fetches only the files that the named datasets pin.
"""

import argparse
import hashlib
import logging
import os
import shutil
import subprocess
import tempfile
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import tomllib

logger = logging.getLogger(__name__)

HERE = Path(__file__).resolve()
BENCH_DIR = HERE.parents[1]
ROOT = HERE.parents[3]
DATA = Path(os.environ.get("NBB_DATA") or ROOT / "data")
RAW = DATA / "raw" / "downloads"
ENV_BIN = ROOT / ".pixi" / "envs" / "variantcalling" / "bin"
MAX_ATTEMPTS = 5


@dataclass(frozen=True, slots=True)
class Source:
    """One pinned download or remote chr20 BAM slice."""

    url: str
    size_bytes: int
    sha256: str

    @property
    def name(self) -> str:
        """The file name under raw/downloads."""
        return self.url.rsplit("/", 1)[-1]

    @property
    def remote_url(self) -> str:
        """The network URL without any local #fragment."""
        return self.url.partition("#")[0]

    @property
    def slice_region(self) -> str | None:
        """Region to slice remotely via samtools, or None for a full download."""
        fragment = self.url.partition("#")[2]
        if fragment == "chr20" or fragment.startswith("chr20-"):
            return "chr20"
        return None


def main(argv: Sequence[str] | None = None) -> int:
    """Fetch every pinned source that is missing or does not match its pin."""
    args = parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    RAW.mkdir(parents=True, exist_ok=True)
    for source in pinned_sources(args.datasets):
        target = RAW / source.name
        if is_verified(target, source):
            logger.info("have %s (sha256 ok)", source.name)
            continue
        download(source, target)
    return 0


def parse_args(argv: Sequence[str] | None) -> argparse.Namespace:
    """Read the command line; --datasets limits the fetch to the named datasets."""
    with (BENCH_DIR / "bench.toml").open("rb") as handle:
        datasets = tomllib.load(handle)["datasets"]
    known = [
        name for name, row in datasets.items() if row.get("preparation") != "staged"
    ]
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--datasets",
        nargs="+",
        choices=known,
        help="fetch only the sources of these datasets (default: all)",
    )
    return parser.parse_args(argv)


def pinned_sources(names: Sequence[str] | None) -> list[Source]:
    """Return the unique source pins of the named datasets, or of all in bench.toml."""
    with (BENCH_DIR / "bench.toml").open("rb") as handle:
        datasets = tomllib.load(handle)["datasets"]
    workflows = {
        k: row for k, row in datasets.items() if row.get("preparation") != "staged"
    }
    chosen = workflows.values() if names is None else [workflows[n] for n in names]
    sources: dict[str, Source] = {}
    for dataset in chosen:
        triples = zip(
            dataset["source_urls"],
            dataset["source_bytes"],
            dataset["source_sha256"],
            strict=True,
        )
        for url, size_bytes, sha256 in triples:
            candidate = Source(url, size_bytes, sha256)
            existing = sources.get(candidate.name)
            if existing is not None and existing != candidate:
                raise ValueError(
                    f"conflicting source pins for local name {candidate.name!r}: "
                    f"{existing} vs {candidate}"
                )
            sources.setdefault(candidate.name, candidate)
    return list(sources.values())


def is_verified(path: Path, source: Source) -> bool:
    """Say whether path holds exactly the pinned bytes."""
    if not path.is_file() or path.stat().st_size != source.size_bytes:
        return False
    return sha256_of(path) == source.sha256


def sha256_of(path: Path) -> str:
    """Return the hex SHA-256 of a file."""
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def samtools_bin() -> str:
    """Return the path of samtools in the variantcalling env or on PATH."""
    candidate = ENV_BIN / "samtools"
    if candidate.is_file():
        return str(candidate)
    found = shutil.which("samtools")
    if found is None:
        raise FileNotFoundError(
            f"samtools not found in {ENV_BIN} or on PATH (install variantcalling env)"
        )
    return found


def download(source: Source, target: Path) -> None:
    """Fetch a full file or remote chr20 BAM slice, verify pin, and rename into place.

    Raises:
        RuntimeError: The file still differs from its pin after MAX_ATTEMPTS.
    """
    if source.slice_region is not None:
        slice_remote_bam(source, target)
        return
    part = target.with_name(target.name + ".part")
    logger.info("downloading %s (%.0f MB)", source.name, source.size_bytes / 1e6)
    for attempt in range(1, MAX_ATTEMPTS + 1):
        subprocess.run(
            ["curl", "-fL", "-C", "-", "--retry", "10", "--retry-delay", "15",
             "-sS", "-o", str(part), source.remote_url],
            check=False,
        )  # fmt: skip
        if part.is_file() and part.stat().st_size == source.size_bytes:
            break
        logger.warning("transfer of %s incomplete (attempt %d)", source.name, attempt)
    else:
        raise RuntimeError(f"{source.name}: size never reached {source.size_bytes}")
    digest = sha256_of(part)
    if digest != source.sha256:
        part.unlink()
        raise RuntimeError(
            f"{source.name}: sha256 {digest} differs from the pin {source.sha256}"
        )
    part.replace(target)
    logger.info("fetched %s, sha256 ok", source.name)


def slice_remote_bam(source: Source, target: Path) -> None:
    """Slice a remote WGS BAM to source.slice_region using an isolated local .bai.

    Downloading the .bai into a per-call temporary directory and passing it via
    `samtools view -X` prevents basename collisions (such as multiple ONT
    flowcells named calls.sorted.bam) and leaves no stray index files behind.
    """
    assert source.slice_region is not None
    part = target.with_name(target.name + ".part")
    bai_url = f"{source.remote_url}.bai"
    logger.info(
        "slicing %s from %s (%.0f MB)",
        source.slice_region,
        source.name,
        source.size_bytes / 1e6,
    )
    samtools = samtools_bin()
    with tempfile.TemporaryDirectory(dir=target.parent, prefix=".slice-") as tmp:
        bai = Path(tmp) / "remote.bai"
        for attempt in range(1, MAX_ATTEMPTS + 1):
            part.unlink(missing_ok=True)
            if not bai.is_file() or bai.stat().st_size == 0:
                idx = subprocess.run(
                    [
                        "curl", "-fL", "--retry", "10", "--retry-delay", "15",
                        "-sS", "-o", str(bai), bai_url,
                    ],
                    check=False,
                )  # fmt: skip
                if idx.returncode != 0 or not bai.is_file() or bai.stat().st_size == 0:
                    bai.unlink(missing_ok=True)
                    logger.warning(
                        "index fetch for %s failed (attempt %d)", source.name, attempt
                    )
                    continue
            done = subprocess.run(
                [
                    samtools, "view", "-b", "--no-PG", "-@", "1", "-X", "-o", str(part),
                    source.remote_url, str(bai), source.slice_region,
                ],
                cwd=tmp,
                check=False,
            )  # fmt: skip
            if (
                done.returncode == 0
                and part.is_file()
                and part.stat().st_size == source.size_bytes
            ):
                break
            logger.warning("slice of %s incomplete (attempt %d)", source.name, attempt)
        else:
            part.unlink(missing_ok=True)
            raise RuntimeError(
                f"{source.name}: sliced size never reached {source.size_bytes}"
            )
    digest = sha256_of(part)
    if digest != source.sha256:
        part.unlink()
        raise RuntimeError(
            f"{source.name}: sha256 {digest} differs from the pin {source.sha256}"
        )
    part.replace(target)
    logger.info("sliced %s, sha256 ok", source.name)


if __name__ == "__main__":
    raise SystemExit(main())
