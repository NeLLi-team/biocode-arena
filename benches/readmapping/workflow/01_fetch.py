"""Download and verify the pinned readmapping sources.

Reads ``source_urls``, ``source_bytes`` and ``source_sha256`` from the
``[datasets.*]`` tables and from ``[dev.mini]`` of ``benches/readmapping/
bench.toml`` (this script never writes that file). Each file lands in
``$NBB_DATA/raw/downloads/<basename>``. A file that exists is verified, not
downloaded again. A download goes to a temporary name and is renamed only after
its size and SHA-256 match the pin.

Run as ``python benches/readmapping/workflow/01_fetch.py``; ``nbb fetch
readmapping --rebuild`` runs it first.
"""

import hashlib
import logging
import os
import sys
import tempfile
import urllib.request
from pathlib import Path
from typing import NamedTuple

import tomllib

logger = logging.getLogger(__name__)

BENCH_DIR = Path(__file__).resolve().parents[1]
CHUNK_BYTES = 1 << 22
DOWNLOAD_ATTEMPTS = 3


class Source(NamedTuple):
    """One pinned download."""

    url: str
    nbytes: int
    sha256: str

    @property
    def filename(self) -> str:
        """Name under ``raw/downloads``: the last URL path segment."""
        return self.url.rsplit("/", 1)[-1].split("?")[0]


def main() -> int:
    """Fetch and verify every pinned source; return the exit code."""
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    downloads = Path(os.environ["NBB_DATA"]) / "raw" / "downloads"
    downloads.mkdir(parents=True, exist_ok=True)
    try:
        for source in sorted(load_sources(BENCH_DIR / "bench.toml").values()):
            ensure_source(source, downloads)
    except (OSError, ValueError) as error:
        logger.error("fetch failed: %s", error)
        return 1
    return 0


def load_sources(bench_toml: Path) -> dict[str, Source]:
    """Return the pinned sources of the bench by file name.

    Raises:
        ValueError: Two pins name one file with different bytes.
    """
    with bench_toml.open("rb") as handle:
        config = tomllib.load(handle)
    tables = [*config["datasets"].values(), *config["dev"].values()]
    sources: dict[str, Source] = {}
    for table in tables:
        pins = zip(
            table.get("source_urls", []),
            table.get("source_bytes", []),
            table.get("source_sha256", []),
            strict=True,
        )
        for url, nbytes, sha256 in pins:
            source = Source(url, int(nbytes), sha256)
            if sources.setdefault(source.filename, source) != source:
                raise ValueError(f"two pins disagree about {source.filename}")
    return sources


def ensure_source(source: Source, downloads: Path) -> None:
    """Make ``downloads/<filename>`` exist and match its pin."""
    path = downloads / source.filename
    if not path.is_file():
        download(source, path)
    else:
        verify(source, path)
    logger.info("verified %s: %d bytes", source.filename, source.nbytes)


def download(source: Source, path: Path) -> None:
    """Download a source to ``path`` through a temporary file."""
    for attempt in range(1, DOWNLOAD_ATTEMPTS + 1):
        logger.info("%s: downloading (attempt %d)", source.filename, attempt)
        with tempfile.NamedTemporaryFile(
            dir=path.parent, suffix=".part", delete=False
        ) as handle:
            partial = Path(handle.name)
        try:
            with (
                urllib.request.urlopen(source.url, timeout=120) as response,
                partial.open("wb") as stream,
            ):
                while chunk := response.read(CHUNK_BYTES):
                    stream.write(chunk)
            verify(source, partial)
            mask = os.umask(0)
            os.umask(mask)
            os.chmod(partial, 0o666 & ~mask)
            partial.replace(path)
        except (OSError, ValueError):
            if attempt == DOWNLOAD_ATTEMPTS:
                raise
        else:
            return
        finally:
            partial.unlink(missing_ok=True)


def verify(source: Source, path: Path) -> None:
    """Check size and SHA-256 of a downloaded file against its pin.

    Raises:
        ValueError: The file differs from the pin.
    """
    size = path.stat().st_size
    if size != source.nbytes:
        raise ValueError(
            f"{path}: {size} bytes, bench.toml pins {source.nbytes}; "
            "delete the file and rerun"
        )
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(CHUNK_BYTES):
            digest.update(chunk)
    if digest.hexdigest() != source.sha256:
        raise ValueError(
            f"{path}: sha256 {digest.hexdigest()}, bench.toml pins {source.sha256}"
        )


if __name__ == "__main__":
    sys.exit(main())
