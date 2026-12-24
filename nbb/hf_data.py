"""Fetch and verify commit-pinned Hugging Face reference datasets via curl."""

from __future__ import annotations

import hashlib
import json
import logging
import os
import re
import shutil
import subprocess
import tempfile
import time
from collections.abc import Sequence
from pathlib import Path

from .paths import ROOT

__all__ = [
    "DEFAULT_HF_URL",
    "MANIFEST_PATH",
    "download_object",
    "expected_dataset_files",
    "fetch_raw_file",
    "hf_cases_for",
    "human_size",
    "install_datasets",
    "load_manifest",
    "resolve_url",
    "sha256_file",
    "transfer_objects",
    "verify_datasets",
]

logger = logging.getLogger(__name__)

MANIFEST_PATH = ROOT / "kit" / "recipes" / "hf-reference-manifest.json"
DEFAULT_HF_URL = "https://huggingface.co/datasets"
USER_AGENT = "biocode-arena/1.0"
MAX_STALLS = 20
MAX_ATTEMPTS = 400
BASE_BACKOFF_S = 5.0
MAX_RETRY_AFTER_S = 120.0
_HEX40 = re.compile(r"[0-9a-f]{40}")
_HEX64 = re.compile(r"[0-9a-f]{64}")
_PERMANENT_HTTP = frozenset({400, 401, 404, 410})

HashCache = dict[tuple[int, int, int, int], str]


def sha256_file(path: Path, hash_cache: HashCache | None = None) -> str:
    """Return the hex SHA-256 digest of a file, reusing cached inode digests."""
    stat = path.stat()
    key = (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns)
    if hash_cache is not None and key in hash_cache:
        return hash_cache[key]
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    if hash_cache is not None:
        hash_cache[key] = digest
    return digest


def load_manifest(path: Path | None = None) -> dict:
    """Read the commit-pinned HF reference manifest, or empty dict if absent."""
    target = path or MANIFEST_PATH
    if not target.is_file():
        return {}
    return json.loads(target.read_text(encoding="utf-8"))


def _validate_commit(commit: object) -> str:
    """Require a 40-character lowercase hex commit SHA."""
    value = str(commit)
    if not _HEX40.fullmatch(value):
        raise ValueError(f"invalid HF manifest commit SHA: {value!r}")
    return value


def _validate_sha256(digest: object) -> str:
    """Require a 64-character lowercase hex SHA-256 digest."""
    value = str(digest)
    if not _HEX64.fullmatch(value):
        raise ValueError(f"invalid HF manifest SHA-256: {value!r}")
    return value


def _validate_meta(repo_path: str, meta: dict) -> tuple[int, str]:
    """Validate one manifest object record's size and digest."""
    size = int(meta["bytes"])
    if size <= 0:
        raise ValueError(f"invalid byte size for {repo_path!r}: {size}")
    return size, _validate_sha256(meta["sha256"])


def _validate_rel_path(rel_path: str) -> Path:
    """Reject empty, absolute, or escaping relative paths from manifests."""
    path = Path(rel_path)
    if (
        not rel_path
        or path.is_absolute()
        or not path.parts
        or any(part in {"", ".", ".."} for part in path.parts)
    ):
        raise ValueError(f"unsafe manifest path: {rel_path!r}")
    return path


def _validate_target_path(rel_path: str, bench: str, name: str) -> Path:
    """Confine manifest writes to the named dataset's tree or raw/downloads."""
    rel = _validate_rel_path(rel_path)
    name_parts = Path(name).parts
    if rel.parts[:2] == ("raw", "downloads") and len(rel.parts) == 3:
        return rel
    expected_prefix = (bench, *name_parts)
    if (
        rel.parts[0] in {"processed", "private"}
        and rel.parts[1 : 1 + len(expected_prefix)] == expected_prefix
        and len(rel.parts) > 1 + len(expected_prefix)
    ):
        return rel
    raise ValueError(f"{bench}/{name}: target path escapes dataset root: {rel_path!r}")


def _is_dataset_entry(entry: dict) -> bool:
    """Return True when an entry restores processed or private dataset files."""
    files = entry.get("files", {})
    return any(rel.startswith(("processed/", "private/")) for rel in files)


def hf_cases_for(bench: str, manifest: dict | None = None) -> dict[str, dict]:
    """Return full HF-hosted dataset entries for one category."""
    data = load_manifest() if manifest is None else manifest
    entries = data.get("datasets", {}).get(bench, {})
    return {name: row for name, row in entries.items() if _is_dataset_entry(row)}


def expected_dataset_files(
    bench: str, name: str, manifest: dict | None = None
) -> dict[str, str]:
    """Return validated processed/private target paths and SHA-256 digests."""
    data = load_manifest() if manifest is None else manifest
    objects = data.get("objects", {})
    row = data.get("datasets", {}).get(bench, {}).get(name)
    if not row:
        raise ValueError(f"{bench}/{name}: absent from HF reference manifest")
    expected: dict[str, str] = {}
    for target_rel, repo_path in sorted(row.get("files", {}).items()):
        rel = _validate_target_path(target_rel, bench, name)
        _, digest = _validate_meta(repo_path, objects[repo_path])
        if rel.parts[0] in {"processed", "private"}:
            expected[rel.as_posix()] = digest
    return expected


def transfer_objects(
    bench: str, names: Sequence[str], manifest: dict | None = None
) -> dict[str, tuple[int, str]]:
    """Return unique (bytes, sha256) objects required for selected datasets."""
    data = load_manifest() if manifest is None else manifest
    objects = data.get("objects", {})
    entries = data.get("datasets", {}).get(bench, {})
    needed: dict[str, tuple[int, str]] = {}
    for name in names:
        row = entries.get(name)
        if not row:
            continue
        for repo_path in row.get("files", {}).values():
            needed[repo_path] = _validate_meta(repo_path, objects[repo_path])
    return needed


def resolve_url(repo_id: str, commit: str, repo_path: str) -> str:
    """Build the commit-pinned HTTPS resolve URL for one HF repository file."""
    checked_commit = _validate_commit(commit)
    rel = _validate_rel_path(repo_path).as_posix()
    base = os.environ.get("NBB_HF_URL", DEFAULT_HF_URL).rstrip("/")
    return f"{base}/{repo_id}/resolve/{checked_commit}/{rel}"


def _last_http_status(headers_path: Path) -> int | None:
    """Parse the final HTTP status code from curl's dumped response headers."""
    if not headers_path.is_file():
        return None
    status: int | None = None
    for line in headers_path.read_text(
        encoding="latin-1", errors="ignore"
    ).splitlines():
        if line.upper().startswith("HTTP/"):
            parts = line.split()
            if len(parts) >= 2 and parts[1].isdigit():
                status = int(parts[1])
    return status


def _retry_after_seconds(headers_path: Path, stalls: int) -> float:
    """Parse Retry-After header when present, otherwise use exponential backoff."""
    if headers_path.is_file():
        for line in reversed(
            headers_path.read_text(encoding="latin-1", errors="ignore").splitlines()
        ):
            if line.lower().startswith("retry-after:"):
                raw = line.split(":", 1)[1].strip()
                if raw.isdigit():
                    return min(MAX_RETRY_AFTER_S, max(1.0, float(raw)))
    return min(60.0, BASE_BACKOFF_S * (2 ** max(0, stalls - 1)))


def _matches(
    path: Path,
    expected_bytes: int,
    expected_sha256: str,
    hash_cache: HashCache | None = None,
) -> bool:
    """Return True when path is a regular file with exact size and SHA-256."""
    return (
        path.is_file()
        and not path.is_symlink()
        and path.stat().st_size == expected_bytes
        and sha256_file(path, hash_cache) == expected_sha256
    )


def _promote_finished_part(
    part: Path, dest: Path, expected_bytes: int, expected_sha256: str
) -> bool:
    """Promote an already-complete valid .part file or discard corrupt oversize ones."""
    if not part.is_file() or part.is_symlink():
        return False
    part_size = part.stat().st_size
    if part_size == expected_bytes:
        if sha256_file(part) == expected_sha256:
            part.replace(dest)
            return True
        part.unlink()
    elif part_size > expected_bytes:
        part.unlink()
    return False


def _curl_resume_once(url: str, part: Path, headers_path: Path) -> int:
    """Invoke curl once with resume and stall timeout; return its exit code."""
    headers_path.unlink(missing_ok=True)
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
            "-D",
            str(headers_path),
            "-o",
            str(part),
            url,
        ],
        check=False,
    )
    return proc.returncode


def _download_with_resume(
    url: str, part: Path, headers_path: Path, expected_bytes: int, label: str
) -> None:
    """Stream url into part until expected_bytes arrive or stalls exhaust."""
    stalls = 0
    for _ in range(MAX_ATTEMPTS):
        before = part.stat().st_size if part.is_file() else 0
        rc = _curl_resume_once(url, part, headers_path)
        after = part.stat().st_size if part.is_file() else 0
        if after == expected_bytes:
            return
        if rc == 0:
            part.unlink(missing_ok=True)
            raise ValueError(
                f"{url}: downloaded {after} bytes, expected {expected_bytes} bytes"
            )
        status = _last_http_status(headers_path)
        if status in _PERMANENT_HTTP:
            part.unlink(missing_ok=True)
            raise ValueError(f"permanent HTTP {status} downloading {url}")
        if rc == 33 or status == 416 or after > expected_bytes:
            part.unlink(missing_ok=True)
            after = 0
        if after > before:
            stalls = 0
            delay = 2.0
        else:
            stalls += 1
            if stalls >= MAX_STALLS:
                raise ValueError(
                    f"failed to download {url} after {MAX_STALLS} stalled attempts"
                )
            delay = _retry_after_seconds(headers_path, stalls)
        logger.warning(
            "Retrying %s (%d/%d bytes, exit %d) in %.0fs",
            label,
            after,
            expected_bytes,
            rc,
            delay,
        )
        time.sleep(delay)
    raise ValueError(f"failed to download {url} after {MAX_ATTEMPTS} resume attempts")


def download_object(
    url: str, dest: Path, expected_bytes: int, expected_sha256: str
) -> None:
    """Download one object with curl resume, Retry-After backoff, and SHA-256 check."""
    checked_sha = _validate_sha256(expected_sha256)
    dest.parent.mkdir(parents=True, exist_ok=True)
    if _matches(dest, expected_bytes, checked_sha):
        return
    part = dest.with_name(dest.name + ".part")
    if _promote_finished_part(part, dest, expected_bytes, checked_sha):
        return
    with tempfile.TemporaryDirectory(dir=dest.parent, prefix=".hf-hdr-") as tmp_dir:
        _download_with_resume(
            url, part, Path(tmp_dir) / "headers.txt", expected_bytes, dest.name
        )
    got_sha = sha256_file(part)
    if got_sha != checked_sha:
        part.unlink(missing_ok=True)
        raise ValueError(
            f"{url}: expected SHA-256 {checked_sha[:12]}..., got {got_sha[:12]}..."
        )
    part.replace(dest)


def _link_or_copy(src: Path, dst: Path) -> None:
    """Place a regular file at dst using a hardlink when possible."""
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists() or dst.is_symlink():
        dst.unlink()
    try:
        os.link(src, dst)
    except OSError:
        shutil.copy2(src, dst)


def human_size(nbytes: int) -> str:
    """Format a byte count with decimal units, e.g. 2.8 MB."""
    size = float(nbytes)
    for unit in ("B", "KB", "MB", "GB"):
        if size < 1000:
            return f"{size:.0f} B" if unit == "B" else f"{size:.1f} {unit}"
        size /= 1000
    return f"{size:.1f} TB"


def _cache_blob(
    data_root: Path,
    repo_id: str,
    commit: str,
    repo_path: str,
    meta: dict,
    hash_cache: HashCache | None = None,
) -> Path:
    """Download one unique HF object into the SHA-256 deduplicated raw cache."""
    expected_bytes, expected_sha256 = _validate_meta(repo_path, meta)
    blob = (
        data_root / "raw" / "downloads" / "hf" / expected_sha256[:2] / expected_sha256
    )
    if not _matches(blob, expected_bytes, expected_sha256, hash_cache):
        url = resolve_url(repo_id, commit, repo_path)
        logger.info("Fetching %s (%s)", repo_path, human_size(expected_bytes))
        download_object(url, blob, expected_bytes, expected_sha256)
    return blob


def install_datasets(
    bench: str,
    names: Sequence[str],
    data_root: Path,
    *,
    manifest: dict | None = None,
    hash_cache: HashCache | None = None,
) -> dict[str, dict[str, str]]:
    """Fetch deduplicated HF objects and restore requested dataset files."""
    data = load_manifest() if manifest is None else manifest
    repo_id = str(data["repo_id"])
    commit = _validate_commit(data["commit"])
    objects = data["objects"]
    entries = data.get("datasets", {}).get(bench, {})
    cache = {} if hash_cache is None else hash_cache
    restored: dict[str, dict[str, str]] = {}
    for name in names:
        row = entries.get(name)
        if not row:
            raise ValueError(f"{bench}/{name}: absent from HF reference manifest")
        file_digests: dict[str, str] = {}
        for target_rel, repo_path in sorted(row["files"].items()):
            rel = _validate_target_path(target_rel, bench, name)
            expected_bytes, expected_sha = _validate_meta(repo_path, objects[repo_path])
            blob = _cache_blob(
                data_root, repo_id, commit, repo_path, objects[repo_path], cache
            )
            dst = data_root / rel
            if not _matches(dst, expected_bytes, expected_sha, cache):
                _link_or_copy(blob, dst)
            if rel.parts[0] in {"processed", "private"}:
                file_digests[rel.as_posix()] = expected_sha
        restored[f"{bench}/{name}"] = file_digests
    return restored


def verify_datasets(
    bench: str,
    names: Sequence[str],
    data_root: Path,
    *,
    manifest: dict | None = None,
    hash_cache: HashCache | None = None,
) -> bool:
    """Verify every HF-restored file for the named datasets against manifest pins."""
    data = load_manifest() if manifest is None else manifest
    objects = data.get("objects", {})
    entries = data.get("datasets", {}).get(bench, {})
    cache = {} if hash_cache is None else hash_cache
    valid = True
    for name in names:
        row = entries.get(name)
        if not row:
            return False
        for target_rel, repo_path in sorted(row["files"].items()):
            rel = _validate_target_path(target_rel, bench, name)
            expected_bytes, expected_sha = _validate_meta(repo_path, objects[repo_path])
            dst = data_root / rel
            ok = _matches(dst, expected_bytes, expected_sha, cache)
            if not ok:
                print(f"{'MISMATCH':8s} {target_rel}")
                valid = False
    return valid


def fetch_raw_file(
    data_root: Path,
    filename: str,
    expected_bytes: int,
    expected_sha256: str,
    *,
    manifest: dict | None = None,
) -> Path:
    """Fetch one pinned raw archive file from HF without clobbering mismatches."""
    checked_sha = _validate_sha256(expected_sha256)
    data = load_manifest() if manifest is None else manifest
    repo_id = str(data["repo_id"])
    commit = _validate_commit(data["commit"])
    objects = data.get("objects", {})
    match_path = next(
        (
            repo_path
            for repo_path, meta in objects.items()
            if str(meta["sha256"]) == checked_sha
            and int(meta["bytes"]) == expected_bytes
        ),
        None,
    )
    if match_path is None:
        raise ValueError(
            f"{filename}: digest {checked_sha[:12]}... absent from HF manifest"
        )
    target = data_root / "raw" / "downloads" / Path(filename).name
    if target.exists() or target.is_symlink():
        if _matches(target, expected_bytes, checked_sha):
            return target
        raise ValueError(f"cached source checksum mismatch for {filename}")
    blob = _cache_blob(data_root, repo_id, commit, match_path, objects[match_path])
    _link_or_copy(blob, target)
    return target
