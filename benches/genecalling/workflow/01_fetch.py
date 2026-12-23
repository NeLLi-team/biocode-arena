"""Fetch the pinned raw sources of the genecalling bench.

`nbb fetch genecalling --rebuild` runs this script and then 02_prepare.py.
It reads the source pins of bench.toml (the `[datasets.*]` tables and the dev
set `[dev.mini]`; it never writes that file) and puts every file in
`$NBB_DATA/raw/downloads/` under the last path component of its URL, after
checking its size and SHA-256. A file that is already there and matches is
kept. A URL may end in a `#fragment`, which names the local file and is not
sent to the server: the five StartLink-exp files are all called
`verified.gff`, so their fragments keep the local names apart.
`--datasets code25` fetches only the files that the named datasets pin
(`dev/mini` names the development set).
"""

import argparse
import hashlib
import os
import sys
import time
import urllib.request
from collections.abc import Iterator, Sequence
from dataclasses import dataclass
from pathlib import Path

import tomllib

BENCH_TOML = Path(__file__).resolve().parents[1] / "bench.toml"
CHUNK_BYTES = 1 << 20
ATTEMPTS = 4
TIMEOUT_S = 120


@dataclass(frozen=True, slots=True)
class Pin:
    """One pinned download."""

    url: str
    nbytes: int
    sha256: str

    @property
    def filename(self) -> str:
        """The local file name: the last path component of the URL."""
        return self.url.rsplit("/", 1)[-1]


def read_pins(config: dict, names: Sequence[str] | None = None) -> Iterator[Pin]:
    """Yield the pins of the named datasets, or of the dev set and every dataset."""
    tables = {"dev/mini": config["dev"]["mini"]}
    tables.update(
        (key, row)
        for key, row in config["datasets"].items()
        if row.get("preparation") != "staged"
    )
    unknown = [name for name in names or [] if name not in tables]
    if unknown:
        raise ValueError(f"unknown dataset {unknown}; choose from {sorted(tables)}")
    for name in names or tables:
        table = tables[name]
        yield from (
            Pin(*fields)
            for fields in zip(
                table["source_urls"],
                table["source_bytes"],
                table["source_sha256"],
                strict=True,
            )
        )


def sha256_of(path: Path) -> str:
    """Return the SHA-256 of a file, read in chunks."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(CHUNK_BYTES):
            digest.update(chunk)
    return digest.hexdigest()


def matches(path: Path, pin: Pin) -> bool:
    """Say whether a file has the pinned size and SHA-256."""
    return (
        path.is_file()
        and path.stat().st_size == pin.nbytes
        and sha256_of(path) == pin.sha256
    )


def download(pin: Pin, target: Path) -> None:
    """Download a pin to `target`, retrying; the file appears only when complete."""
    partial = target.with_name(target.name + ".part")
    url = pin.url.partition("#")[0]
    for attempt in range(ATTEMPTS):
        try:
            with (
                urllib.request.urlopen(url, timeout=TIMEOUT_S) as response,
                partial.open("wb") as out,
            ):
                while chunk := response.read(CHUNK_BYTES):
                    out.write(chunk)
            break
        except OSError as err:  # the retry loop needs its handler
            if attempt == ATTEMPTS - 1:
                raise
            print(f"retrying {url}: {err}", file=sys.stderr)
            time.sleep(2**attempt)
    if not matches(partial, pin):
        partial.unlink()
        raise ValueError(f"{url}: downloaded bytes do not match the pinned size/sha256")
    partial.rename(target)


def parse_args(argv: Sequence[str] | None) -> argparse.Namespace:
    """Parse the command line; --datasets limits the fetch to the named datasets."""
    with BENCH_TOML.open("rb") as handle:
        datasets = tomllib.load(handle)["datasets"]
    known = [
        "dev/mini",
        *(name for name, row in datasets.items() if row.get("preparation") != "staged"),
    ]
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--datasets",
        nargs="+",
        choices=known,
        help="fetch only the sources of these datasets (default: all)",
    )
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    """Fetch every pinned file that is missing, and verify the rest."""
    args = parse_args(argv)
    with BENCH_TOML.open("rb") as handle:
        config = tomllib.load(handle)
    downloads = Path(os.environ["NBB_DATA"]) / "raw" / "downloads"
    downloads.mkdir(parents=True, exist_ok=True)
    pins = list(read_pins(config, args.datasets))
    for pin in pins:
        target = downloads / pin.filename
        if matches(target, pin):
            continue
        if target.exists():
            raise ValueError(f"{target} exists but does not match its pin")
        print(f"downloading {pin.filename} ({pin.nbytes} bytes)", flush=True)
        download(pin, target)
    print(f"fetch done: {len(pins)} pinned files verified in {downloads}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
