"""Transfer prepared inputs and evaluator data without rebuilding datasets."""

from __future__ import annotations

import argparse
import base64
import fcntl
import gzip
import hashlib
import http.client
import io
import json
import netrc
import os
import re
import shutil
import ssl
import tarfile
import time
import uuid
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import contextmanager, nullcontext
from pathlib import Path, PurePosixPath
from urllib.error import HTTPError, URLError
from urllib.parse import urljoin, urlparse
from urllib.request import Request, urlopen

from nbb import distribution

PREVIEW_HOST = "biocode-arena-downloads.newlineages.com"
PREVIEW_URL = f"https://{PREVIEW_HOST}/data"
PART_BYTES = 256 * 1024 * 1024
CHUNK_BYTES = 1024 * 1024
CATALOG_MAX_BYTES = 64 * 1024 * 1024  # a catalog lists files and parts, not data


def canonical_json(value: dict) -> bytes:
    return (json.dumps(value, sort_keys=True, separators=(",", ":")) + "\n").encode()


def manifest_sha256(manifest: dict) -> str:
    return hashlib.sha256(canonical_json(manifest)).hexdigest()


def _identifier(value: str) -> str:
    if not isinstance(value, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", value):
        raise ValueError(f"invalid identifier: {value!r}")
    return value


def _relative(value: str) -> PurePosixPath:
    path = PurePosixPath(value)
    if (not value or "\\" in value or path.is_absolute()
            or any(part in (".", "..", "") for part in value.split("/"))):
        raise ValueError(f"unsafe relative path: {value!r}")
    return path


def _role(path: str, bench: str) -> str:
    parts = _relative(path).parts
    if len(parts) < 3 or parts[1] != bench or parts[0] not in ("processed", "private"):
        raise ValueError(f"file is outside the benchmark data directories: {path}")
    return (
        "truth"
        if parts[0] == "private" or (bench == "phylo" and "truth" in parts[2:-1])
        else "input"
    )


def _manifest(value: dict) -> dict:
    if value.get("schema_version") != 1:
        raise ValueError("unsupported manifest schema")
    _identifier(value["bundle_id"])
    bench = _identifier(value["bench"])
    config = distribution.configuration(bench)
    seen = set()
    for entry in value["files"]:
        path = entry["path"]
        if path in seen or _role(path, bench) != entry["role"]:
            raise ValueError(f"duplicate path or incorrect role: {path}")
        if not distribution.public_file(_relative(path).parts, config):
            raise ValueError(f"dataset file is outside the public release: {path}")
        seen.add(path)
        if type(entry["size"]) is not int or entry["size"] < 0:
            raise ValueError(f"invalid file size: {path}")
        if not re.fullmatch(r"[a-f0-9]{64}", entry["sha256"]):
            raise ValueError(f"invalid SHA256: {path}")
    if not seen:
        raise ValueError("empty manifest")
    if {entry["role"] for entry in value["files"]} != {"input", "truth"}:
        raise ValueError("manifest must include both inputs and evaluator data")
    return value


def _digest(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _matches(path: Path, entry: dict) -> bool:
    return path.is_file() and path.stat().st_size == entry["size"] and _digest(path) == entry["sha256"]


def _destination(root: Path, name: str) -> Path:
    path = root.joinpath(*_relative(name).parts)
    for candidate in (path, *path.parents):
        if candidate == root:
            break
        if candidate.is_symlink():
            raise ValueError(f"destination contains a symlink: {candidate}")
    return path


@contextmanager
def _atomic_output(path: Path):
    """Publish a file with the destination's normal umask/default-ACL policy."""
    temporary = path.parent / f".nbb-{uuid.uuid4().hex}.tmp"
    # Exclusive ordinary creation honors umask and inherited ACLs. A
    # NamedTemporaryFile forces 0600, which survives the final rename.
    stream = temporary.open("xb")
    try:
        with stream:
            yield temporary, stream
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def _atomic_json(path: Path, value: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with _atomic_output(path) as (_, stream):
        stream.write(canonical_json(value))


class _PartsWriter:
    """Archive sink that bounds each download and hashes its actual bytes."""

    def __init__(self, directory: Path, role: str, part_bytes: int, compression: str):
        self.directory, self.role, self.part_bytes = directory, role, part_bytes
        self.extension = "tar.gz" if compression == "gzip" else "tar"
        self.parts = []
        self.stream = None
        self.size = 0

    def write(self, data: bytes) -> int:
        total = len(data)
        while data:
            if self.stream is None:
                name = f"{self.role}.{self.extension}.part-{len(self.parts):04d}"
                self.stream = (self.directory / name).open("xb")
                self.part = {"name": name}
                self.sha = hashlib.sha256()
                self.size = 0
            block = data[:self.part_bytes - self.size]
            self.stream.write(block)
            self.sha.update(block)
            self.size += len(block)
            data = data[len(block):]
            if self.size == self.part_bytes:
                self.close()
        return total

    def close(self) -> None:
        if self.stream is not None:
            self.stream.close()
            self.part.update(size=self.size, sha256=self.sha.hexdigest())
            self.parts.append(self.part)
            self.stream = None


class _HashingReader:
    def __init__(self, stream):
        self.stream = stream
        self.sha = hashlib.sha256()

    def read(self, size: int) -> bytes:
        data = self.stream.read(size)
        self.sha.update(data)
        return data


def create(bench: str, data_root: Path, output: Path, bundle_id: str,
           part_bytes: int = PART_BYTES, compression: str = "none") -> dict:
    """Write separate public and operator catalogs; archive only prepared files."""
    return create_from_roots(
        bench, [data_root], output, bundle_id, part_bytes, compression
    )


def create_from_roots(
    bench: str,
    data_roots: list[Path],
    output: Path,
    bundle_id: str,
    part_bytes: int = PART_BYTES,
    compression: str = "none",
) -> dict:
    """Package disjoint prepared trees with the stock catalogs and archive format."""
    bench, bundle_id = _identifier(bench), _identifier(bundle_id)
    if not 0 < part_bytes <= PART_BYTES:
        raise ValueError("part size must be between 1 byte and 256 MiB")
    if compression not in ("none", "gzip"):
        raise ValueError("compression must be none or gzip")
    sources = [
        source
        for data_root in data_roots
        for source in _prepared_sources(bench, data_root)
    ]
    if len({name for name, _, _ in sources}) != len(sources):
        raise ValueError("duplicate archive path across prepared roots")
    if not sources or not any(role == "input" for _, _, role in sources):
        raise ValueError(f"no prepared inputs found for {bench}")
    manifest = {"schema_version": 1, "bundle_id": bundle_id, "bench": bench, "files": []}
    catalogs = {}
    for role, visibility in (("input", "public"), ("truth", "operator")):
        directory = output / visibility / bundle_id
        directory.mkdir(parents=True, exist_ok=False, mode=0o700 if role == "truth" else 0o755)
        writer = _PartsWriter(directory, role, part_bytes, compression)
        try:
            output_stream = (gzip.GzipFile(fileobj=writer, mode="wb", filename="", mtime=0, compresslevel=1)
                             if compression == "gzip" else nullcontext(writer))
            with output_stream as compressed:
                with tarfile.open(fileobj=compressed, mode="w|") as archive:
                    for name, source, file_role in sources:
                        if file_role != role:
                            continue
                        info = tarfile.TarInfo(name)
                        info.size = source.stat().st_size
                        info.mode = 0o644
                        with source.open("rb") as stream:
                            reader = _HashingReader(stream)
                            archive.addfile(info, reader)
                        manifest["files"].append({"path": name, "role": role,
                            "size": info.size, "sha256": reader.sha.hexdigest()})
        finally:
            writer.close()
        catalogs[visibility] = {"schema_version": 1, "role": role, "parts": writer.parts}
    manifest["files"].sort(key=lambda entry: entry["path"])
    _manifest(manifest)
    for visibility, catalog in catalogs.items():
        directory = output / visibility / bundle_id
        catalog.update(manifest=manifest, manifest_sha256=manifest_sha256(manifest))
        _atomic_json(directory / "manifest.json", manifest)
        _atomic_json(directory / "catalog.json", catalog)
        (directory / "SHA256SUMS").write_text("".join(
            f"{part['sha256']}  {part['name']}\n" for part in catalog["parts"]))
    return {visibility: str(output / visibility / bundle_id / "catalog.json") for visibility in catalogs}


def _prepared_sources(bench: str, data_root: Path) -> list[tuple[str, Path, str]]:
    """Select one tree with the existing prepared-file role and link checks."""
    sources = []
    config = distribution.configuration(bench)
    root = data_root.resolve(strict=True)
    for base in (root / "processed" / bench, root / "private" / bench):
        if base.is_symlink():
            raise ValueError(f"benchmark directory must not be a symlink: {base}")
        if not base.exists():
            continue
        for path in sorted(base.rglob("*")):
            if path.is_dir():
                if path.is_symlink():
                    raise ValueError(f"directory symlinks are unsupported: {path}")
                continue
            name = path.relative_to(root).as_posix()
            parts = _relative(name).parts
            if not distribution.public_file(parts, config):
                continue
            role = _role(name, bench)
            resolved = path.resolve(strict=True)
            target = resolved.relative_to(root).as_posix()
            if not resolved.is_file():
                raise ValueError(f"not a regular input file: {path}")
            if target != name:
                if target.startswith("raw/"):
                    entry = config["datasets"].get(parts[2], {})
                    pins = dict(
                        zip(
                            entry.get("source_urls", []),
                            entry.get("source_sha256", []),
                            strict=True,
                        )
                    )
                    allowed = {
                        sha
                        for url, sha in pins.items()
                        if Path(urlparse(url).path).name == resolved.name
                    }
                    if (
                        role != "input"
                        or not allowed
                        or _digest(resolved) not in allowed
                    ):
                        raise ValueError(
                            f"input link is outside pinned public source data: {name}"
                        )
                elif (
                    not distribution.public_file(_relative(target).parts, config)
                    or _role(target, bench) != role
                ):
                    raise ValueError(f"link is outside public {role} data: {name}")
            sources.append((name, resolved, role))
    return sources


@contextmanager
def _open(source: str):
    if urlparse(source).scheme in ("http", "https", "file"):
        request = (
            Request(source, headers={"User-Agent": "biocode-arena-bundle/1"})
            if urlparse(source).scheme in ("http", "https")
            else source
        )
        auth = os.environ.get("NBB_DOWNLOAD_NETRC")
        if (
            isinstance(request, Request)
            and request.type == "https"
            and request.host == PREVIEW_HOST
        ):
            if not auth:
                raise ValueError(
                    "set NBB_DOWNLOAD_NETRC to the private preview login file"
                )
            path = Path(auth).expanduser()
            if path.stat().st_mode & 0o077:
                raise ValueError("protect NBB_DOWNLOAD_NETRC with chmod 600")
            try:
                username, _, password = netrc.netrc(str(path)).hosts[PREVIEW_HOST]
            except (netrc.NetrcParseError, KeyError) as error:
                raise ValueError(f"invalid preview login for {PREVIEW_HOST}") from error
            encoded = base64.b64encode(f"{username}:{password}".encode()).decode(
                "ascii"
            )
            request.add_unredirected_header("Authorization", f"Basic {encoded}")
        with urlopen(request, timeout=60) as stream:
            yield stream
    elif urlparse(source).scheme:
        raise ValueError(f"unsupported source scheme: {source}")
    else:
        with Path(source).open("rb") as stream:
            yield stream


class _PartsReader(io.RawIOBase):
    def __init__(self, paths: list[Path]):
        self.paths = iter(paths)
        self.stream = None

    def readable(self) -> bool:
        return True

    def readinto(self, buffer) -> int:
        while True:
            if self.stream is None:
                path = next(self.paths, None)
                if path is None:
                    return 0
                self.stream = path.open("rb")
            count = self.stream.readinto(buffer)
            if count:
                return count
            self.stream.close()
            self.stream = None

    def close(self) -> None:
        if self.stream is not None:
            self.stream.close()
        super().close()


@contextmanager
def _bundle_lock(root: Path, bench: str):
    # Versions of one benchmark share destination paths, so they share a lock.
    path = _destination(root, f".nbb/locks/{bench}.lock")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a") as stream:
        fcntl.flock(stream, fcntl.LOCK_EX)
        yield


def _verify(manifest: dict, root: Path) -> list[str]:
    manifest_path = _destination(root, f".nbb/manifests/{manifest['bundle_id']}.json")
    if manifest_path.exists() and manifest_path.read_bytes() != canonical_json(manifest):
        raise ValueError("bundle ID already installed with a different manifest")
    ready = _destination(root, f".nbb/ready/{manifest['bundle_id']}.json")
    ready.unlink(missing_ok=True)
    missing = [entry["path"] for entry in manifest["files"]
               if not _matches(_destination(root, entry["path"]), entry)]
    if not missing:
        _atomic_json(manifest_path, manifest)
        _atomic_json(ready, {"bundle_id": manifest["bundle_id"],
                             "manifest_sha256": manifest_sha256(manifest)})
    return missing


def verify(manifest: dict, data_root: Path) -> list[str]:
    """Write readiness only after verifying every input and evaluator file."""
    manifest = _manifest(manifest)
    root = data_root.resolve()
    with _bundle_lock(root, manifest["bench"]):
        return _verify(manifest, root)


def check_installation(
    root: Path, bench: str, release: str, expected_digest: str
) -> None:
    """Check installed bytes against an independent release pin without writing."""
    path = _destination(root, f".nbb/manifests/{release}.json")
    if not path.is_file():
        raise ValueError(f"missing {release} at {root}, run nbb data install {bench}")
    if _digest(path) != expected_digest:
        raise ValueError(f"{release} manifest checksum mismatch")
    manifest = _manifest(json.loads(path.read_bytes()))
    if manifest["bench"] != bench or manifest["bundle_id"] != release:
        raise ValueError(f"wrong release for {bench}")
    expected = set()
    for entry in manifest["files"]:
        file = _destination(root, entry["path"])
        if not _matches(file, entry):
            raise ValueError(f"missing or changed file {entry['path']}")
        expected.add(file)
    for role in ("processed", "private"):
        for file in (root / role / bench).rglob("*"):
            if file.is_symlink() or (file.is_file() and file not in expected):
                raise ValueError(f"unexpected file {file.relative_to(root)}")


def _retry_transfer(operation):
    """Retry interrupted transfers without bypassing checksum validation."""
    for attempt in range(3):
        try:
            return operation()
        except (URLError, http.client.HTTPException, ConnectionError, TimeoutError, ssl.SSLError) as exc:
            if isinstance(exc, HTTPError) and exc.code not in (408, 429) and not 500 <= exc.code < 600:
                raise
            if attempt == 2:
                raise
            time.sleep(15)


def catalog_sources(base: str, release: str) -> tuple[str, str]:
    """Locate published catalogs or use the same locally staged pack layout."""
    input_base = base
    if (
        not urlparse(base).scheme
        and (Path(base) / "public" / release / "catalog.json").is_file()
    ):
        input_base = f"{base}/public"
    return (
        f"{input_base}/{release}/catalog.json",
        f"{base}/operator/{release}/catalog.json",
    )


def _read_catalog(catalog_source: str, expected_sha256: str | None) -> dict:
    """Read the catalog bytes once and check them against a pinned SHA-256.

    The check runs before the bytes are parsed, so a catalog that differs from
    the reviewed one cannot name a manifest or a download.
    """
    def read():
        with _open(catalog_source) as stream:
            return stream.read(CATALOG_MAX_BYTES + 1)

    raw = _retry_transfer(read)
    if len(raw) > CATALOG_MAX_BYTES:
        raise ValueError(f"catalog is larger than {CATALOG_MAX_BYTES} bytes")
    if (
        expected_sha256 is not None
        and hashlib.sha256(raw).hexdigest() != expected_sha256
    ):
        raise ValueError("catalog checksum mismatch")
    return json.loads(raw)


def fetch(
    catalog_source: str,
    data_root: Path,
    cache_dir: Path | None = None,
    expected_sha256: str | None = None,
    download_workers: int = 1,
) -> list[str]:
    """Install one catalog; safe to repeat after a partial download or transfer.

    With expected_sha256 the catalog file itself must hash to that value. The
    manifest digest inside a catalog only proves the catalog agrees with
    itself, so a pin from a reviewed source is what authenticates it.
    """
    if type(download_workers) is not int or not 1 <= download_workers <= 8:
        raise ValueError("download_workers must be between 1 and 8")
    catalog = _read_catalog(catalog_source, expected_sha256)
    if catalog.get("schema_version") != 1 or catalog.get("role") not in ("input", "truth"):
        raise ValueError("unsupported bundle catalog")
    manifest = _manifest(catalog["manifest"])
    digest = manifest_sha256(manifest)
    if digest != catalog["manifest_sha256"]:
        raise ValueError("manifest checksum mismatch")
    root = data_root.resolve()
    with _bundle_lock(root, manifest["bench"]):
        return _install(catalog_source, catalog, root, cache_dir, download_workers)


def fetch_snapshot(root: Path, name: str, size: int, sha256: str) -> None:
    """Restore an archived public source only if it matches its original pin."""
    target = _destination(root, f"raw/downloads/{_identifier(name)}")
    entry = {"size": size, "sha256": sha256}
    if target.exists():
        if not _matches(target, entry):
            raise ValueError(f"cached source checksum mismatch for {name}")
        return
    base = os.environ.get("NBB_DATA_URL", PREVIEW_URL).rstrip("/")
    target.parent.mkdir(parents=True, exist_ok=True)
    print(f"Downloading pinned snapshot of {name}", flush=True)
    with _atomic_output(target) as (temp, stream):
        with _open(f"{base}/sources/{sha256}") as source:
            stream.write(source.read(size + 1))
        stream.flush()
        if not _matches(temp, entry):
            raise ValueError(f"source snapshot checksum mismatch for {name}")


def _download_part(catalog_source: str, cache: Path, part: dict) -> None:
    _retry_transfer(lambda: _download_part_once(catalog_source, cache, part))


def _download_part_once(catalog_source: str, cache: Path, part: dict) -> None:
    """Publish a cached part only after its size and checksum match the catalog."""
    name = part["name"]
    target = _destination(cache, name)
    if _matches(target, part):
        return
    source = (urljoin(catalog_source, name) if urlparse(catalog_source).scheme
              else str(Path(catalog_source).parent / name))
    temporary = _destination(cache, name + ".partial")
    try:
        # Prepare the local file before opening a response: creating a file on
        # shared storage can take longer than the remote server's idle timeout.
        with temporary.open("wb") as outgoing, _open(source) as incoming:
            remaining = part["size"]
            sha = hashlib.sha256()
            while block := incoming.read(min(CHUNK_BYTES, remaining + 1)):
                if len(block) > remaining:
                    raise ValueError(f"archive part exceeds declared size: {name}")
                outgoing.write(block)
                sha.update(block)
                remaining -= len(block)
        if remaining or sha.hexdigest() != part["sha256"]:
            raise ValueError(f"archive part checksum or size mismatch: {name}")
        temporary.replace(target)
    finally:
        temporary.unlink(missing_ok=True)


def _install(catalog_source: str, catalog: dict, root: Path, cache_dir: Path | None,
             download_workers: int = 1) -> list[str]:
    manifest = catalog["manifest"]
    digest = catalog["manifest_sha256"]
    root.mkdir(parents=True, exist_ok=True)
    manifest_path = _destination(root, f".nbb/manifests/{manifest['bundle_id']}.json")
    if manifest_path.exists() and manifest_path.read_bytes() != canonical_json(manifest):
        raise ValueError("bundle ID already installed with a different manifest")
    ready = _destination(root, f".nbb/ready/{manifest['bundle_id']}.json")
    ready.unlink(missing_ok=True)
    cache = (_destination(cache_dir.resolve(), f"{digest}/{catalog['role']}") if cache_dir
             else _destination(root, f".nbb/downloads/{digest}/{catalog['role']}"))
    cache.mkdir(parents=True, exist_ok=True)
    paths, names = [], set()
    for part in catalog["parts"]:
        name = _identifier(part["name"])
        if name in names:
            raise ValueError(f"invalid or repeated archive part: {name}")
        names.add(name)
        if type(part["size"]) is not int or not 0 < part["size"] <= PART_BYTES:
            raise ValueError(f"invalid archive part size: {name}")
        paths.append(_destination(cache, name))
    # Validate all names before starting concurrent writes; the benchmark lock
    # prevents another installer from sharing these temporary files.
    if download_workers == 1:
        for part in catalog["parts"]:
            _download_part(catalog_source, cache, part)
    else:
        with ThreadPoolExecutor(max_workers=download_workers) as pool:
            pending = [pool.submit(_download_part, catalog_source, cache, part)
                       for part in catalog["parts"]]
            try:
                for future in as_completed(pending):
                    future.result()
            except BaseException:
                for future in pending:
                    future.cancel()
                raise
    expected = {entry["path"]: entry for entry in manifest["files"] if entry["role"] == catalog["role"]}
    seen = set()
    with _PartsReader(paths) as raw, io.BufferedReader(raw) as stream:
        with tarfile.open(fileobj=stream, mode="r|*") as archive:
            for member in archive:
                _relative(member.name)
                if not member.isfile() or member.name not in expected or member.name in seen:
                    raise ValueError(f"unexpected or unsafe archive member: {member.name}")
                entry = expected[member.name]
                if member.size != entry["size"]:
                    raise ValueError(f"archive member size mismatch: {member.name}")
                seen.add(member.name)
                target = _destination(root, member.name)
                target.parent.mkdir(parents=True, exist_ok=True)
                with _atomic_output(target) as (temporary, outgoing):
                    with archive.extractfile(member) as incoming:
                        shutil.copyfileobj(incoming, outgoing, CHUNK_BYTES)
                    outgoing.flush()
                    if not _matches(temporary, entry):
                        raise ValueError(f"file checksum mismatch: {member.name}")
                    if target.exists() and not _matches(target, entry):
                        raise ValueError(f"refusing to overwrite different prepared data: {member.name}")
    if seen != expected.keys():
        raise ValueError("archive is missing manifest files")
    _atomic_json(manifest_path, manifest)
    return _verify(manifest, root)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    make = commands.add_parser("create", help="package public inputs and operator evaluator data")
    make.add_argument("--bench", required=True)
    make.add_argument("--data-root", required=True, type=Path)
    make.add_argument("--output", required=True, type=Path)
    make.add_argument("--bundle-id", required=True)
    make.add_argument("--compression", choices=("none", "gzip"), default="none")
    get = commands.add_parser("fetch", help="download or install a local catalog")
    get.add_argument("--catalog", required=True)
    get.add_argument("--data-root", required=True, type=Path)
    get.add_argument("--cache-dir", type=Path)
    check = commands.add_parser("verify", help="verify all files and record readiness")
    check.add_argument("--manifest", required=True, type=Path)
    check.add_argument("--data-root", required=True, type=Path)
    args = parser.parse_args(argv)
    try:
        if args.command == "create":
            print(json.dumps(create(args.bench, args.data_root, args.output, args.bundle_id,
                                    compression=args.compression), indent=2))
            return 0
        if args.command == "fetch":
            missing = fetch(args.catalog, args.data_root, args.cache_dir)
        else:
            missing = verify(json.loads(args.manifest.read_text()), args.data_root)
        if missing:
            print(f"Not ready: {len(missing)} manifest files missing or invalid. Install the matching input and evaluator catalogs.")
            return 1 if args.command == "verify" else 0
        print("Ready: all prepared inputs and evaluator files verified.")
        return 0
    except (ValueError, OSError, KeyError, tarfile.TarError) as exc:
        parser.exit(2, f"bundle: {exc}\n")


if __name__ == "__main__":
    raise SystemExit(main())
