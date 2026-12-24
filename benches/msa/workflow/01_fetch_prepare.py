#!/usr/bin/env python3
"""Fetch pinned upstream archives and prepare public MSA benchmark panels."""

from __future__ import annotations

import argparse
import hashlib
import io
import logging
import os
import re
import shutil
import subprocess
import sys
import tarfile
from dataclasses import dataclass
from pathlib import Path
from typing import NamedTuple

import tomllib

BENCH_DIR = Path(__file__).resolve().parents[1]
ROOT = BENCH_DIR.parents[1]
if str(BENCH_DIR) not in sys.path:
    sys.path.insert(0, str(BENCH_DIR))

from score import (  # noqa: E402  # Load verified staged scorer.
    GAPS,
    _family_q_tc,
    _read_afa,
    _ungapped,
)

logger = logging.getLogger(__name__)

USER_AGENT = "biocode-arena/1.0"
SAFE_MEMBER = re.compile(r"[a-zA-Z0-9_][a-zA-Z0-9_.-]*")
N_DEV_FAMILIES = 8
BALIBASE_DATASETS: dict[str, tuple[tuple[str, ...], int]] = {
    "balibase-rv11-rv12": (("BB11", "BB12"), 82),
    "balibase-rv20-rv50": (("BB20", "BB30", "BB40", "BB50"), 136),
}
EDGAR_DATASETS: dict[str, tuple[str, int]] = {
    "prefab4": ("prefab4", 1681),
    "sabre": ("sabre", 423),
    "oxbench": ("ox", 395),
}
ALL_DATASETS = ("dev/mini", *BALIBASE_DATASETS, *EDGAR_DATASETS)
RV_DIRS = frozenset({"RV11", "RV12", "RV20", "RV30", "RV40", "RV50"})
KNOWN_BALIBASE_DIFFS = frozenset(
    {
        ("BB20002", "ABL_DROME"),
        ("BB40002", "APP1_SCHPO"),
    }
)


class FamilyBlobs(NamedTuple):
    """Raw input and reference FASTA payloads indexed by family ID."""

    inputs: dict[str, bytes]
    refs: dict[str, bytes]


@dataclass(frozen=True)
class WriteOptions:
    """Dataset write policy options."""

    allow_input_gaps: bool
    overwrite: bool = False
    upstream_tfa: dict[str, bytes] | None = None


def sha256_file(path: Path) -> str:
    """Return the hex SHA-256 digest of a file."""
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def load_archive_pins(requested: list[str]) -> dict[str, tuple[str, int, str]]:
    """Read and deduplicate pinned archive metadata for requested datasets."""
    cfg = tomllib.loads((BENCH_DIR / "bench.toml").read_text(encoding="utf-8"))
    datasets = cfg["datasets"]
    pins: dict[str, tuple[str, int, str]] = {}
    for name in requested:
        key = "balibase-rv11-rv12" if name == "dev/mini" else name
        row = datasets[key]
        for url, size, digest in zip(
            row["source_urls"], row["source_bytes"], row["source_sha256"], strict=True
        ):
            fname = url.rsplit("/", 1)[-1].split("?", 1)[0]
            pin = (url, int(size), digest)
            if fname in pins and pins[fname] != pin:
                raise ValueError(f"conflicting bench.toml pins for {fname}")
            pins[fname] = pin
    return pins


def fetch_archive(
    raw_dir: Path, fname: str, url: str, size: int, expected: str
) -> Path:
    """Verify a cached archive or fetch it with resume and checksum validation."""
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
    logger.info("Downloading %s (%d bytes)", fname, size)
    subprocess.run(
        [
            "curl",
            "-fL",
            "-C",
            "-",
            "--retry",
            "5",
            "--retry-delay",
            "10",
            "-A",
            USER_AGENT,
            "-sS",
            "-o",
            str(part),
            url,
        ],
        check=True,
    )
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


def read_drive5_collections(
    archive_bytes: bytes, collections: set[str]
) -> dict[str, FamilyBlobs]:
    """Extract selected drive5 bench1.0 in/ and ref/ members into memory."""
    found = {col: FamilyBlobs({}, {}) for col in collections}
    with tarfile.open(fileobj=io.BytesIO(archive_bytes), mode="r|gz") as tar:
        for member in tar:
            parts = member.name.split("/")
            if (
                len(parts) < 3
                or parts[0] != "bench1.0"
                or parts[1] not in collections
                or parts[2] not in ("in", "ref")
            ):
                continue
            if len(parts) == 3 and member.isdir():
                continue
            if (
                len(parts) != 4
                or not member.isfile()
                or not SAFE_MEMBER.fullmatch(parts[3])
            ):
                raise ValueError(f"unexpected archive member {member.name!r}")
            reader = tar.extractfile(member)
            if reader is None:
                raise ValueError(f"unreadable archive member {member.name!r}")
            with reader:
                target = (
                    found[parts[1]].inputs if parts[2] == "in" else found[parts[1]].refs
                )
                target[parts[3]] = reader.read()
    return found


def read_balibase_upstream(archive_bytes: bytes) -> dict[str, bytes]:
    """Read upstream bb3_release/RV*/BB*.tfa inputs for cross-checking."""
    upstream: dict[str, bytes] = {}
    with tarfile.open(fileobj=io.BytesIO(archive_bytes), mode="r|gz") as tar:
        for member in tar:
            parts = member.name.split("/")
            if (
                len(parts) != 3
                or parts[0] != "bb3_release"
                or parts[1] not in RV_DIRS
                or not parts[2].endswith(".tfa")
                or not member.isfile()
            ):
                continue
            fam = parts[2].removesuffix(".tfa")
            if fam.startswith("BB") and not fam.startswith("BBS"):
                reader = tar.extractfile(member)
                if reader is None:
                    raise ValueError(f"unreadable archive member {member.name!r}")
                with reader:
                    upstream[fam] = reader.read()
    return upstream


def validate_family(
    inputs: Path, truth: Path, family: str, *, allow_input_gaps: bool
) -> None:
    """Validate input/reference consistency against the native MSA scorer."""
    sequences = dict(_read_afa(inputs))
    if not allow_input_gaps and any(
        not row or any(ch in GAPS for ch in row) for row in sequences.values()
    ):
        raise ValueError(f"{family}: empty or gapped input")
    refs = _read_afa(truth)
    for name, row in refs:
        if name not in sequences or _ungapped(row) != sequences[name].upper():
            raise ValueError(f"{family}: reference differs from input for {name}")
    _, pairs, _, columns, _ = _family_q_tc(
        {name: row.upper() for name, row in refs}, refs, family
    )
    if not pairs or not columns:
        raise ValueError(f"{family}: reference contains no scored core")


def balibase_diffs(
    family: str, in_path: Path, upstream_tfa: bytes
) -> set[tuple[str, str]]:
    """Compare drive5 bali3 sequences against upstream bb3_release."""
    in_seqs = dict(_read_afa(in_path))
    tfa_seqs: dict[str, str] = {}
    current: str | None = None
    chunks: list[str] = []
    for raw_line in upstream_tfa.decode("utf-8").splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current is not None:
                tfa_seqs[current] = "".join(chunks)
            current = line[1:].replace(",", " ").split()[0]
            chunks = []
        else:
            chunks.append(line)
    if current is not None:
        tfa_seqs[current] = "".join(chunks)

    diffs = {(family, seq_id) for seq_id in set(in_seqs) ^ set(tfa_seqs)}
    for seq_id in set(in_seqs) & set(tfa_seqs):
        if in_seqs[seq_id].upper() != _ungapped(tfa_seqs[seq_id]):
            diffs.add((family, seq_id))
    unexpected = diffs - KNOWN_BALIBASE_DIFFS
    if unexpected:
        raise ValueError(
            f"{family}: unexpected divergence vs bb3_release: {sorted(unexpected)[:5]}"
        )
    return diffs


def prepare_target_dir(target: Path, *, overwrite: bool) -> None:
    """Create a clean dataset target directory without clobbering unowned files."""
    if target.exists():
        if not overwrite:
            raise FileExistsError(
                f"{target}: destination already exists; pass --overwrite to replace"
            )
        shutil.rmtree(target)
    target.mkdir(parents=True, exist_ok=True)


def write_dataset(
    data_root: Path,
    dataset: str,
    families: list[str],
    blobs: FamilyBlobs,
    options: WriteOptions,
) -> set[tuple[str, str]]:
    """Write one prepared dataset directory and validate every family."""
    proc_dir = data_root / "processed" / "msa" / dataset
    priv_dir = data_root / "private" / "msa" / dataset
    for target in (proc_dir, priv_dir):
        prepare_target_dir(target, overwrite=options.overwrite)

    diffs: set[tuple[str, str]] = set()
    for fam in families:
        in_path = proc_dir / fam / "in.fasta"
        ref_path = priv_dir / fam / "ref.fasta"
        in_path.parent.mkdir(parents=True, exist_ok=True)
        ref_path.parent.mkdir(parents=True, exist_ok=True)
        in_path.write_bytes(blobs.inputs[fam])
        ref_path.write_bytes(blobs.refs[fam])
        validate_family(
            in_path, ref_path, fam, allow_input_gaps=options.allow_input_gaps
        )
        if options.upstream_tfa is not None:
            if fam not in options.upstream_tfa:
                raise ValueError(f"{fam}: missing from upstream bb3_release")
            diffs |= balibase_diffs(fam, in_path, options.upstream_tfa[fam])
    logger.info("Built %s (%d families)", dataset, len(families))
    return diffs


def prepare_balibase(
    requested: list[str],
    data_root: Path,
    blobs: FamilyBlobs,
    upstream_tfa: dict[str, bytes],
    *,
    overwrite: bool,
) -> None:
    """Build requested BAliBASE 3 panels and verify known upstream diffs."""
    all_bb = sorted(
        fam
        for fam in blobs.inputs
        if fam.startswith("BB") and not fam.startswith("BBS")
    )
    expected_total = sum(count for _, count in BALIBASE_DATASETS.values())
    if len(all_bb) != expected_total:
        raise ValueError(
            f"expected {expected_total} BB families in bali3, got {len(all_bb)}"
        )

    by_dataset = {
        name: [fam for fam in all_bb if fam.startswith(prefixes)]
        for name, (prefixes, _) in BALIBASE_DATASETS.items()
    }
    for name, (_, count) in BALIBASE_DATASETS.items():
        if len(by_dataset[name]) != count:
            raise ValueError(
                f"{name}: expected {count} families, got {len(by_dataset[name])}"
            )
    dev_fams = [
        fam for fam in by_dataset["balibase-rv11-rv12"] if fam.startswith("BB11")
    ][:N_DEV_FAMILIES]
    if len(dev_fams) != N_DEV_FAMILIES:
        raise ValueError(f"dev/mini needs {N_DEV_FAMILIES} RV11 families")

    members = {"dev/mini": dev_fams, **by_dataset}
    options = WriteOptions(
        allow_input_gaps=True, overwrite=overwrite, upstream_tfa=upstream_tfa
    )
    seen_diffs: set[tuple[str, str]] = set()
    for name in requested:
        if name in members:
            seen_diffs |= write_dataset(data_root, name, members[name], blobs, options)
    if (
        set(BALIBASE_DATASETS).issubset(requested)
        and seen_diffs != KNOWN_BALIBASE_DIFFS
    ):
        raise ValueError(
            f"BAliBASE cross-check diffs {sorted(seen_diffs)} "
            f"!= {sorted(KNOWN_BALIBASE_DIFFS)}"
        )


def prepare_edgar(
    requested: list[str],
    data_root: Path,
    extracted: dict[str, FamilyBlobs],
    *,
    overwrite: bool,
) -> None:
    """Build requested drive5 bench1.0 panels (PREFAB4, SABRE, OXBench)."""
    options = WriteOptions(allow_input_gaps=False, overwrite=overwrite)
    for name in requested:
        if name not in EDGAR_DATASETS:
            continue
        col, count = EDGAR_DATASETS[name]
        blobs = extracted[col]
        if len(blobs.inputs) != count or set(blobs.inputs) != set(blobs.refs):
            raise ValueError(
                f"{name}: expected {count} matching input/ref families, "
                f"got {len(blobs.inputs)} inputs and {len(blobs.refs)} refs"
            )
        write_dataset(data_root, name, sorted(blobs.inputs), blobs, options)


def prepare_datasets(
    requested: list[str], data_root: Path, *, overwrite: bool = False
) -> None:
    """Download pinned archives and build every requested public MSA dataset."""
    pins = load_archive_pins(requested)
    raw_dir = data_root / "raw" / "downloads"
    archives = {
        fname: fetch_archive(raw_dir, fname, url, size, digest)
        for fname, (url, size, digest) in sorted(pins.items())
    }
    want_balibase = any(
        name in BALIBASE_DATASETS or name == "dev/mini" for name in requested
    )
    collections = {
        EDGAR_DATASETS[name][0] for name in requested if name in EDGAR_DATASETS
    }
    if want_balibase:
        collections.add("bali3")

    extracted = read_drive5_collections(
        archives["bench.tar.gz"].read_bytes(), collections
    )
    if want_balibase:
        upstream_tfa = read_balibase_upstream(
            archives["BAliBASE_R1-5.tar.gz"].read_bytes()
        )
        prepare_balibase(
            requested,
            data_root,
            extracted["bali3"],
            upstream_tfa,
            overwrite=overwrite,
        )
    prepare_edgar(requested, data_root, extracted, overwrite=overwrite)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse CLI arguments."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--datasets",
        nargs="+",
        choices=ALL_DATASETS,
        default=list(ALL_DATASETS),
        help="MSA datasets to prepare (default: all public upstream panels).",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Replace existing prepared MSA dataset directories.",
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
