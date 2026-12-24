"""Prepare the sparse mapper's FASTAs and verified evaluator-owned index."""

import errno
import fcntl
import hashlib
import json
import os
import subprocess
import zipfile
from collections import Counter
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import BinaryIO

from nbb import localenv
from nbb.paths import ROOT, data_dir, work_dir

MAPPER = ROOT / ".pixi/envs/assembly/bin/minimap2"
MAPPER_VERSION = "2.31-r1302"
# bin/minimap2 from the locked bioconda linux-64 2.31-h118bc1c_0 package.
MAPPER_SHA256 = "b6c81294dc0b68b2f54f8e2f6f3ad6be71a40bccc47a6e244ecebc73bae9501d"
PRESET = ("-x", "asm10", "-k19", "-w100")
INDEX_FLAGS = (*PRESET, "-I12G")
# -g 1000 -r 1000,1000 splits chains across large (~1 kb+) indels while keeping
# compatibility with warm assembly-index-v3 .mmi files.
MAP_FLAGS = (*PRESET, "--secondary=no", "-g", "1000", "-r", "1000,1000")
LEGACY_MAP_FLAGS = (*PRESET, "--secondary=no")
MIN_QUERY_LEN = 500
DNA = b"ACGTRYSWKMBDHVNacgtryswkmbdhvn"

# Pinned Zymo mock-community bacterial reference digests -> verified fungal
# decoy archives (filename, archive SHA-256, ((member filename, contig count), ...)).
ZYMO_DECOY_PANELS: dict[str, tuple[str, str, tuple[tuple[str, int], ...]]] = {
    "8f3ae11e848b53f989a19c7ab466b0c3685f5218ae6b489abe1eddb15eea50d6": (
        "ZymoBIOMICS.STD.refseq.v2.zip",
        "a66d2085982647d8891d36059a7c996c85aee4eb79b8786071f3e3b87a787566",
        (
            ("Saccharomyces_cerevisiae_draft_genome.fasta", 51),
            ("Cryptococcus_neoformans_draft_genome.fasta", 7154),
        ),
    ),
    "1f4a6d77b33b915f057c1106d3ea7858533bf5d4ffbcba688aa980167f5a21f3": (
        "D6322.refseq.zip",
        "d5191835caf7dac23d65c53f09cb1522c947ceddcca8a1d9b47b4276f3cb7182",
        (("Saccharomyces_cerevisiae_draft_genome.fasta", 51),),
    ),
}


class EvaluatorError(ValueError):
    """An unusable truth, index or mapper cannot produce an assembly verdict."""


def sha(path: Path) -> str:
    """Return the hex SHA-256 digest of a regular file."""
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def json_sha(value: object) -> str:
    """Return the SHA-256 digest of canonically sorted compact JSON."""
    encoded = json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(encoded.encode()).hexdigest()


def _read_header(
    raw: bytes,
    stream: BinaryIO,
    digest: "hashlib._Hash",
    *,
    reference: bool,
    line_start: bool,
) -> tuple[bytes, bool]:
    """Read the rest of a FASTA header line, hashing every byte."""
    header_text = raw[1:]
    has_id = bool(header_text.strip())
    while not line_start:
        tail = stream.readline(1 << 20)
        digest.update(tail)
        line_start = not tail or tail.endswith(b"\n")
        has_id = has_id or bool(tail.strip())
        if reference:
            header_text += tail
    if not has_id:
        raise ValueError("empty FASTA ID")
    return header_text, line_start


def _append_bases(
    raw: bytes,
    length: int | None,
    pending: list[bytes],
    out: BinaryIO,
    query_header: bytes,
    *,
    flushed: bool,
) -> tuple[int | None, bool]:
    """Validate one sequence line and emit or buffer bases without seeking."""
    bases = raw.rstrip(b"\r\n")
    if not bases:
        return length, flushed
    if length is None or bases.translate(None, DNA):
        raise ValueError("invalid DNA FASTA")
    chunk = bases.upper() + b"\n"
    length += len(bases)
    if flushed:
        out.write(chunk)
        return length, True
    pending.append(chunk)
    if length >= MIN_QUERY_LEN:
        out.write(query_header)
        out.writelines(pending)
        pending.clear()
        return length, True
    return length, False


def write_fasta(source: Path, out: BinaryIO, *, reference: bool) -> tuple[str, Counter]:
    """Validate every base, stream retained records and hash the original bytes.

    Sequence lines can exceed the buffer size. A short query (<500 bp) is held
    in memory until it crosses the threshold so no seek or truncate is issued.
    """
    digest = hashlib.sha256()
    lengths: Counter[int] = Counter()
    prefix = (
        b"r" + os.fsencode(source.name).hex().encode() + b"." if reference else b"q"
    )
    seen: set[bytes] = set()
    length: int | None = None
    ordinal = 0
    pending: list[bytes] = []
    flushed = False
    line_start = True
    with source.open("rb") as stream:
        while True:
            raw = stream.readline(1 << 20)
            digest.update(raw)
            header = line_start and raw.startswith(b">")
            line_start = raw.endswith(b"\n")
            if not (header or not raw):
                length, flushed = _append_bases(
                    raw,
                    length,
                    pending,
                    out,
                    b">" + prefix + str(ordinal).encode() + b"\n",
                    flushed=flushed,
                )
                continue
            if length == 0:
                raise ValueError("empty FASTA record")
            if length is not None and (reference or length >= MIN_QUERY_LEN):
                lengths[length] += 1
                ordinal += 1
            pending.clear()
            flushed = False
            if not raw:
                break
            header_text, line_start = _read_header(
                raw, stream, digest, reference=reference, line_start=line_start
            )
            if reference:
                name = header_text.split(None, 1)[0]
                if name in seen:
                    raise ValueError(f"duplicate reference ID in {source.name}")
                seen.add(name)
                out.write(b">" + prefix + name.hex().encode() + b"\n")
                flushed = True
            length = 0
    if reference and not lengths:
        raise ValueError("empty reference FASTA")
    return digest.hexdigest(), lengths


def write_decoy_fasta(
    data: bytes, filename: str, expected_contigs: int, out: BinaryIO
) -> None:
    """Validate a decoy FASTA payload and emit d<hex>.<id> namespaced records."""
    prefix = b"d" + os.fsencode(filename).hex().encode() + b"."
    seen: set[bytes] = set()
    has_bases = False
    record_open = False
    for raw in data.splitlines():
        line = raw.rstrip(b"\r\n")
        if not line:
            continue
        if line.startswith(b">"):
            if record_open and not has_bases:
                raise EvaluatorError(f"empty decoy FASTA record in {filename}")
            parts = line[1:].split(None, 1)
            if not parts or parts[0] in seen:
                raise EvaluatorError(f"empty or duplicate decoy ID in {filename}")
            seen.add(parts[0])
            out.write(b">" + prefix + parts[0].hex().encode() + b"\n")
            record_open = True
            has_bases = False
        else:
            if not record_open or line.translate(None, DNA):
                raise EvaluatorError(f"invalid DNA in decoy FASTA {filename}")
            out.write(line.upper() + b"\n")
            has_bases = True
    if not record_open or not has_bases:
        raise EvaluatorError(f"empty decoy FASTA: {filename}")
    if len(seen) != expected_contigs:
        raise EvaluatorError(
            f"unexpected decoy contig count in {filename}: "
            f"{len(seen)} != {expected_contigs}"
        )


def _zymo_archive_candidates(private: Path) -> list[Path]:
    """Return directories to search for pinned Zymo fungal decoy archives."""
    configured = os.environ.get("NBB_ZYMO_ARCHIVE_DIR") or localenv.get(
        "NBB_ZYMO_ARCHIVE_DIR"
    )
    if configured:
        return [Path(configured).expanduser()]
    candidates: list[Path] = []
    parents = private.resolve().parents
    if len(parents) > 2:
        data_root = parents[2]
        candidates.extend(
            [
                data_root / "raw" / "downloads",
                data_root / "raw" / "assembly",
                data_root / "releases" / "assembly-v5-archives-265704",
            ]
        )
    candidates.extend(
        [
            ROOT / "data" / "raw" / "downloads",
            ROOT / "data" / "raw" / "assembly",
            ROOT / "data" / "releases" / "assembly-v5-archives-265704",
        ]
    )
    try:
        bench_root = data_dir(bench="assembly")
    except ValueError:
        bench_root = None
    if bench_root is not None:
        candidates.extend(
            [
                bench_root / "raw" / "downloads",
                bench_root / "raw" / "assembly",
                bench_root / "releases" / "assembly-v5-archives-265704",
            ]
        )
    seen: set[Path] = set()
    ordered: list[Path] = []
    for path in candidates:
        if path not in seen:
            seen.add(path)
            ordered.append(path)
    return ordered


def _resolve_zymo_archive(filename: str, expected_sha: str, private: Path) -> Path:
    """Locate and verify a pinned Zymo fungal decoy archive."""
    searched = _zymo_archive_candidates(private)
    for directory in searched:
        candidate = directory / filename
        if candidate.is_file():
            actual = sha(candidate)
            if actual != expected_sha:
                raise EvaluatorError(
                    f"Zymo decoy archive SHA-256 mismatch at {candidate}: "
                    f"{actual} != {expected_sha}"
                )
            return candidate
    roots = ", ".join(str(p) for p in searched)
    raise EvaluatorError(
        f"missing pinned Zymo decoy archive {filename} "
        f"(set NBB_ZYMO_ARCHIVE_DIR; searched: {roots})"
    )


def _append_zymo_decoys(
    panel: tuple[str, str, tuple[tuple[str, int], ...]],
    private: Path,
    stream: BinaryIO,
) -> None:
    """Extract and append verified fungal decoy sequences to the joined reference."""
    filename, expected_sha, members = panel
    archive = _resolve_zymo_archive(filename, expected_sha, private)
    with zipfile.ZipFile(archive) as bundle:
        names = bundle.namelist()
        for member_name, expected_contigs in members:
            matches = [name for name in names if Path(name).name == member_name]
            if len(matches) != 1:
                raise EvaluatorError(f"expected one {member_name} in {archive}")
            write_decoy_fasta(
                bundle.read(matches[0]), member_name, expected_contigs, stream
            )


def mapper_identity() -> dict:
    """Verify the pinned minimap2 binary and return its recipe identity."""
    digest = sha(MAPPER)
    if digest != MAPPER_SHA256:
        raise EvaluatorError("minimap2 executable differs from the pinned SHA-256")
    version = subprocess.check_output([MAPPER, "--version"], text=True).strip()
    if version != MAPPER_VERSION:
        raise EvaluatorError(f"expected minimap2 {MAPPER_VERSION}, got {version}")
    return {
        "mapper_version": version,
        "mapper_sha256": digest,
        "index_flags": list(INDEX_FLAGS),
        "map_flags": list(MAP_FLAGS),
    }


def _index_mapper(mapper: dict) -> dict:
    """Subset of mapper identity that affects minimap2 -d index construction."""
    return {k: mapper[k] for k in ("mapper_version", "mapper_sha256", "index_flags")}


@contextmanager
def cache_lock(source_key: str, scratch: Path) -> Iterator[Path]:
    """Lock the shared assembly index cache, falling back to private scratch."""
    cache = work_dir() / "assembly-index-v3"
    try:
        cache.mkdir(mode=0o700, parents=True, exist_ok=True)
        lock = (cache / (source_key + ".lock")).open("a")
    except OSError as exc:
        if exc.errno not in (errno.EACCES, errno.EROFS, errno.EPERM):
            raise
        # Single-call private scratch is already exclusive.
        yield scratch
        return
    with lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        yield cache


def cached_receipt(path: Path, key: str) -> dict:
    """Return a verified cached receipt dict or an empty dict on miss."""
    try:
        stored = json.loads(path.read_bytes())
        info = stored["receipt"]
        if isinstance(info, dict) and stored["sha256"] == json_sha([key, info]):
            return info
    except (FileNotFoundError, ValueError, KeyError, TypeError):
        pass
    return {}


def write_receipt(path: Path, key: str, info: dict, stage: Path) -> None:
    """Atomically write a keyed receipt JSON into the shared cache."""
    pending = stage / "pending.json"
    pending.write_text(json.dumps({"receipt": info, "sha256": json_sha([key, info])}))
    pending.replace(path)


def _verified_legacy_index(
    cache: Path, truth_digest: str, index_mapper: dict
) -> tuple[Path, str] | None:
    """Reuse an already-verified v3/v4 .mmi when index flags and truth match."""
    legacy_mapper = {**index_mapper, "map_flags": list(LEGACY_MAP_FLAGS)}
    legacy_key = json_sha([truth_digest, legacy_mapper])
    legacy_index = cache / (legacy_key + ".mmi")
    expected = cached_receipt(legacy_index.with_suffix(".index.json"), legacy_key).get(
        "index_sha256"
    )
    if expected and legacy_index.is_file() and sha(legacy_index) == expected:
        return legacy_index, expected
    return None


def build_index(index: Path, key: str, joined: Path, threads: int, stage: Path) -> str:
    """Build or reuse a verified minimap2 index for one canonical truth FASTA."""
    # Different original FASTAs (e.g. changed descriptions) can yield the very
    # same namespaced truth. Serialize and verify by that canonical identity.
    with index.with_suffix(".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        manifest = index.with_suffix(".index.json")
        expected = cached_receipt(manifest, key).get("index_sha256")
        if expected and index.is_file() and sha(index) == expected:
            return expected
        built = stage / "index.mmi"
        subprocess.run(
            [MAPPER, *INDEX_FLAGS, "-t", str(threads), "-d", built, joined], check=True
        )
        if built.stat().st_size == 0:
            raise EvaluatorError("minimap2 produced an empty index")
        digest = sha(built)
        built.replace(index)
        write_receipt(manifest, key, {"index_sha256": digest}, stage)
        return digest


def reference_index(
    private: Path, mapper: dict, threads: int, scratch: Path
) -> tuple[Path, dict]:
    """Return a verified minimap2 index and truth metadata for one private dir."""
    refs = sorted((private / "refs").glob("*.fna"))
    if not refs:
        raise EvaluatorError(f"no reference genomes under {private}/refs")
    sources = {ref.name: sha(ref) for ref in refs}
    source_digest = json_sha(sources)
    decoy_panel = ZYMO_DECOY_PANELS.get(source_digest)
    decoy_pin = decoy_panel[1] if decoy_panel else None
    idx_mapper = _index_mapper(mapper)
    # The source lookup avoids joining and renaming multi-GB truth on warm runs.
    source_key = json_sha([source_digest, idx_mapper, sha(Path(__file__)), decoy_pin])
    with cache_lock(source_key, scratch) as cache:
        manifest = cache / (source_key + ".json")
        info = cached_receipt(manifest, source_key)
        if info:
            truth_sha = info["namespaced_truth_sha256"]
            for candidate in (
                cache / (json_sha([truth_sha, idx_mapper]) + ".mmi"),
                cache
                / (
                    json_sha(
                        [truth_sha, {**idx_mapper, "map_flags": list(LEGACY_MAP_FLAGS)}]
                    )
                    + ".mmi"
                ),
            ):
                if candidate.is_file() and sha(candidate) == info["index_sha256"]:
                    return candidate, info

        joined = scratch / "reference.fa"
        bases = 0
        with joined.open("wb") as stream:
            for ref in refs:
                try:
                    digest, counts = write_fasta(ref, stream, reference=True)
                except ValueError as exc:
                    raise EvaluatorError(f"{ref.name}: {exc}") from exc
                if digest != sources[ref.name]:
                    raise EvaluatorError(
                        f"reference changed while indexing: {ref.name}"
                    )
                bases += sum(length * count for length, count in counts.items())
            if decoy_panel is not None:
                _append_zymo_decoys(decoy_panel, private, stream)
        truth_digest = sha(joined)
        legacy = _verified_legacy_index(cache, truth_digest, idx_mapper)
        if legacy is not None:
            index, index_sha = legacy
            with TemporaryDirectory(dir=cache) as directory:
                info = {
                    "reference_sources_sha256": source_digest,
                    "reference_bp": bases,
                    "namespaced_truth_sha256": truth_digest,
                    "index_sha256": index_sha,
                }
                write_receipt(manifest, source_key, info, Path(directory))
            joined.unlink()
            return index, info

        key = json_sha([truth_digest, idx_mapper])
        index = cache / (key + ".mmi")
        with TemporaryDirectory(dir=cache) as directory:
            stage = Path(directory)
            info = {
                "reference_sources_sha256": source_digest,
                "reference_bp": bases,
                "namespaced_truth_sha256": truth_digest,
                "index_sha256": build_index(index, key, joined, threads, stage),
            }
            write_receipt(manifest, source_key, info, stage)
        joined.unlink()
        return index, info
