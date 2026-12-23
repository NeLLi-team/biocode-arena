"""Map every benchmark dataset to its source and files, and check a site against it.

`config/data-map.json` lists, for each dataset that a `benches/*/bench.toml`
declares and for each public development set, where its files come from and
each file's size and SHA-256. Public datasets and development sets come from
the category's pinned public release; internal and held datasets come from the
operator tree. `build` writes the map; `check` compares a site's data roots
with it and lists every dataset that is missing, incomplete, different or
stale.
"""

import argparse
import hashlib
import json
import os
import re
import sys
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path, PurePosixPath

import tomllib

from nbb import bundle, distribution
from nbb.cli import DEFAULT_DATA_URL
from nbb.paths import ROOT, data_dir

SCHEMA_VERSION = 1
MAP_PATH = ROOT / "config" / "data-map.json"
RELEASE = "release"
OPERATOR = "operator"
STAGED = "staged"
PIN_KEYS = ("data_release", "data_catalog_sha256", "data_evaluator_sha256")
CHUNK_BYTES = 1024 * 1024
# json.dumps(indent=1) splits a [size, "sha256"] pair over four lines.
FILE_ENTRY = re.compile(r'\[\n\s+(\d+|null),\n\s+("[0-9a-f]{64}")\n\s+\]')


@dataclass(frozen=True)
class FileEntry:
    """One expected file: a data-root-relative path, its size and SHA-256."""

    path: str
    size: int | None
    sha256: str


@dataclass(frozen=True)
class DatasetStatus:
    """The result of checking one dataset at a site."""

    bench: str
    dataset: str
    source: str
    status: str
    n_ok: int
    n_files: int
    size: int | None


def bench_configs(root: Path = ROOT) -> dict[str, dict]:
    """Return every category's bench.toml, keyed by category name."""
    configs = {}
    for path in sorted((root / "benches").glob("*/bench.toml")):
        with path.open("rb") as stream:
            configs[path.parent.name] = tomllib.load(stream)
    return configs


def release_manifest(bench: str, config: dict, base: str) -> dict:
    """Return the file manifest of the category's pinned public release.

    The input catalog must hash to its pin; its manifest lists the input and
    the evaluator files of the release.
    """
    pins = config["bench"]
    source, _ = bundle.catalog_sources(base, pins["data_release"])
    catalog = bundle._read_catalog(source, pins["data_catalog_sha256"])  # noqa: SLF001  # the pinned-catalog reader that nbb fetch uses
    if catalog["manifest"]["bench"] != bench:
        raise ValueError(
            f"release of {bench} names category {catalog['manifest']['bench']}"
        )
    return catalog["manifest"]


def dataset_key(path: str) -> tuple[str, str]:
    """Return (category, dataset) of a safe data-root-relative file path.

    Development sets are keyed `dev/<name>`.
    """
    parts = PurePosixPath(path).parts
    unsafe = path.startswith("/") or any(p in (".", "..") for p in parts)
    if unsafe or len(parts) < 4 or parts[0] not in ("processed", "private"):
        raise ValueError(f"not a dataset file path: {path}")
    if parts[2] == "dev":
        return parts[1], f"dev/{parts[3]}"
    return parts[1], parts[2]


def read_operator_files(sizes_tsv: Path, sha256_txt: Path) -> list[FileEntry]:
    """Join the sizes from `find -printf` (size TAB path) with `sha256sum` output.

    Both list the same paths relative to the operator root.
    """
    sizes = {}
    for line in sizes_tsv.read_text(encoding="utf-8").splitlines():
        size, path = line.split("\t", 1)
        sizes[path] = int(size)
    digests = {}
    for line in sha256_txt.read_text(encoding="utf-8").splitlines():
        digest, path = line.split("  ", 1)
        digests[path] = digest
    unmatched = sorted(set(sizes) ^ set(digests))
    if unmatched:
        raise ValueError(
            f"{len(unmatched)} paths are in only one of the size and checksum "
            f"lists, first {unmatched[0]}"
        )
    return [FileEntry(path, sizes[path], digests[path]) for path in sorted(sizes)]


def operator_release_pin(dataset: dict) -> dict | None:
    """Identify a separately installed operator inventory declared by the category."""
    if "operator_manifest_sha256" not in dataset:
        return None
    if dataset.get("distribution") not in {"internal", "hold"}:
        raise ValueError("operator release cannot supply a public dataset")
    return {
        "version": dataset["preparation_version"],
        "manifest_sha256": dataset["operator_manifest_sha256"],
    }


def operator_release_files(configs: dict, roots: dict[str, Path]) -> list[FileEntry]:
    """Read only pinned manifests and files of their own declared operator datasets."""
    declarations = {}
    for bench, config in configs.items():
        for name, dataset in config["datasets"].items():
            pin = operator_release_pin(dataset)
            if pin:
                declarations.setdefault(pin["version"], {})[(bench, name)] = pin[
                    "manifest_sha256"
                ]
    if set(roots) != set(declarations):
        raise ValueError(f"expected operator releases {sorted(declarations)}")
    files = []
    for version, root in roots.items():
        raw = (root / "manifest.json").read_bytes()
        digests = set(declarations[version].values())
        if digests != {hashlib.sha256(raw).hexdigest()}:
            raise ValueError(f"{version}: operator manifest digest differs")
        manifest = json.loads(raw)
        if manifest["version"] != version:
            raise ValueError(f"{version}: operator manifest version differs")
        for entry in manifest["files"]:
            if dataset_key(entry["path"]) not in declarations[version]:
                raise ValueError(f"{version}: file outside declared datasets")
            validate_file_size(entry["path"], entry["size"], OPERATOR)
            files.append(FileEntry(entry["path"], entry["size"], entry["sha256"]))
    return files


def build_map(
    configs: dict[str, dict],
    manifests: dict[str, dict],
    operator_files: Iterable[FileEntry],
    operator_source: str,
) -> tuple[dict, list[str]]:
    """Return the data map and the operator paths that no declared dataset claims.

    Separately staged sets take their inventory from the operator. Public release
    sets and development sets take theirs from the pinned release manifest.
    """
    files_by_key = release_files(manifests)
    unclaimed = []
    for file in operator_files:
        try:
            key = (OPERATOR, *dataset_key(file.path))
        except ValueError:
            unclaimed.append(file.path)
            continue
        files_by_key.setdefault(key, []).append(file)
    datasets: dict[str, dict] = {}
    for bench, config in configs.items():
        for name in sorted(declared_names(config)):
            source = dataset_source(config, name)
            inventory = OPERATOR if source == STAGED else source
            files = files_by_key.pop((inventory, bench, name), [])
            if inventory == OPERATOR:
                for file in files:
                    validate_file_size(file.path, file.size, source)
            pin = operator_release_pin(config["datasets"].get(name, {}))
            datasets.setdefault(bench, {})[name] = {
                **({"operator_release": pin} if pin else {}),
                "source": source,
                "files": {f.path: [f.size, f.sha256] for f in files},
            }
    unclaimed += [
        f.path
        for key, files in files_by_key.items()
        if key[0] == OPERATOR
        for f in files
    ]
    data_map = {
        "schema_version": SCHEMA_VERSION,
        "operator_source": operator_source,
        "releases": {b: release_pins(c) for b, c in configs.items()},
        "datasets": datasets,
    }
    return data_map, sorted(unclaimed)


def local_public_manifest(bench: str, config: dict, root: Path) -> dict:
    """Build a release-shaped manifest from a local prepared public data root."""
    files = []
    for role in ("processed", "private"):
        base = root / role / bench
        if not base.is_dir():
            continue
        for path in sorted(base.rglob("*")):
            if not path.is_file():
                continue
            rel = path.relative_to(root).as_posix()
            if distribution.public_file(PurePosixPath(rel).parts, config):
                files.append(
                    {
                        "path": rel,
                        "size": path.stat().st_size,
                        "sha256": file_sha256(path),
                    }
                )
    return {"bench": bench, "files": files}


def release_files(manifests: dict[str, dict]) -> dict[tuple, list[FileEntry]]:
    """Group the files of each release manifest by (RELEASE, category, dataset)."""
    files_by_key: dict[tuple, list[FileEntry]] = {}
    for bench, manifest in manifests.items():
        for entry in manifest["files"]:
            key = (RELEASE, *dataset_key(entry["path"]))
            if key[1] != bench:
                raise ValueError(f"release of {bench} holds {entry['path']}")
            file = FileEntry(entry["path"], entry["size"], entry["sha256"])
            validate_file_size(file.path, file.size, RELEASE)
            files_by_key.setdefault(key, []).append(file)
    return files_by_key


def release_pins(config: dict) -> dict[str, str]:
    """Return a category's release name and catalog pins from its bench.toml."""
    return {key: config["bench"][key] for key in PIN_KEYS if key in config["bench"]}


def declared_names(config: dict) -> set[str]:
    """Return a category's datasets and public development sets (`dev/<name>`)."""
    bench = config["bench"]
    dev_sets = bench.get("public_dev_sets", [bench["dev_set"]])
    return {f"dev/{name}" for name in dev_sets} | set(config.get("datasets", {}))


def dataset_source(config: dict, name: str) -> str:
    """Return where a dataset's files come from: the release or the operator tree."""
    if name.startswith("dev/"):
        return RELEASE
    dataset = config["datasets"][name]
    if dataset["distribution"] != "public":
        return OPERATOR
    if (
        dataset.get("preparation") == "staged"
        and dataset.get("release_history") == "operator_only"
    ):
        return STAGED
    return RELEASE


def validate_file_size(path: str, size: int | None, source: str) -> None:
    """Only staged evaluator files may be pinned by checksum alone."""
    if size is None and source == STAGED and path.startswith("private/"):
        return
    if type(size) is not int or size < 0:
        raise ValueError(f"invalid file size for {path}")


def write_map(data_map: dict, path: Path) -> None:
    """Write the map sorted, with each file's [size, sha256] on its path's line."""
    text = json.dumps(data_map, indent=1, sort_keys=True)
    text = FILE_ENTRY.sub(r"[\1, \2]", text)
    path.write_text(text + "\n", encoding="utf-8")


def load_map(path: Path) -> dict:
    """Read a data map; refuse another schema or a file outside its dataset."""
    data_map = json.loads(path.read_text(encoding="utf-8"))
    if data_map.get("schema_version") != SCHEMA_VERSION:
        raise ValueError(f"unsupported data map schema in {path}")
    for bench, datasets in data_map["datasets"].items():
        for name, dataset in datasets.items():
            if dataset["source"] not in (RELEASE, OPERATOR, STAGED):
                raise ValueError(f"unknown source of {bench}/{name}")
            for file_path, (size, _) in dataset["files"].items():
                if dataset_key(file_path) != (bench, name):
                    raise ValueError(f"{file_path} is outside {bench}/{name}")
                validate_file_size(file_path, size, dataset["source"])
    return data_map


def _installed_release_digest(root: Path) -> str | None:
    """A missing or unreadable receipt cannot certify the mapped release."""
    try:
        return file_sha256(root / "manifest.json")
    except OSError:
        return None


def check_site(
    data_map: dict,
    configs: dict[str, dict],
    roots: dict[str, Path],
    operator_root: Path | None,
    *,
    verify_hash: bool,
    operator_releases: dict[str, Path] | None = None,
) -> list[DatasetStatus]:
    """Check every mapped and every declared dataset at one site.

    roots maps each category to its public data root. See `dataset_status` for
    the file statuses; before them come `unmapped` (declared but not in the
    map), `undeclared` (mapped but no longer declared) and `stale` (the source
    or the release pins in the map differ from the bench.toml).
    """
    manifest_digests = {
        version: _installed_release_digest(path)
        for version, path in (operator_releases or {}).items()
    }
    statuses = []
    for bench in sorted(set(data_map["datasets"]) | set(configs)):
        mapped = data_map["datasets"].get(bench, {})
        config = configs.get(bench)
        declared = declared_names(config) if config else set()
        for name in sorted(set(mapped) | declared):
            if name not in mapped:
                statuses.append(DatasetStatus(bench, name, "-", "unmapped", 0, 0, 0))
                continue
            dataset = mapped[name]
            source = dataset["source"]
            root = operator_root if source == OPERATOR else roots.get(bench)
            if pin := dataset.get("operator_release"):
                root = (operator_releases or {}).get(pin["version"])
            status = dataset_status(dataset["files"], root, verify_hash=verify_hash)
            if (
                pin
                and root is not None
                and status[0] == "ok"
                and manifest_digests[pin["version"]] != pin["manifest_sha256"]
            ):
                status = ("different", *status[1:])
            if name not in declared:
                status = ("undeclared", *status[1:])
            elif is_stale(data_map, config, bench, name):
                status = ("stale", *status[1:])
            size = total_file_size(dataset["files"])
            statuses.append(DatasetStatus(bench, name, source, *status, size))
    return statuses


def is_stale(data_map: dict, config: dict, bench: str, name: str) -> bool:
    """Return whether a mapped dataset's source or release pins are outdated."""
    source = data_map["datasets"][bench][name]["source"]
    if source != dataset_source(config, name) or data_map["datasets"][bench][name].get(
        "operator_release"
    ) != operator_release_pin(config["datasets"].get(name, {})):
        return True
    mapped_pins = data_map["releases"].get(bench)
    return source == RELEASE and mapped_pins != release_pins(config)


def total_file_size(files: dict) -> int | None:
    """Return the complete byte count when every inventory entry supplies a size."""
    sizes = [size for size, _ in files.values()]
    return None if None in sizes else sum(sizes)


def dataset_status(
    files: dict[str, list], root: Path | None, *, verify_hash: bool
) -> tuple[str, int, int]:
    """Return (status, files that match, files expected) for one dataset.

    Status is `ok`, `missing` (no file present), `incomplete` (some files
    absent), `different` (a size or, with verify_hash, a checksum differs),
    `unreadable` (a file could not be read), `no-source` (the map lists no
    files) or `no-root` (operator data without an operator root).
    """
    if not files:
        return "no-source", 0, 0
    if root is None:
        return "no-root", 0, len(files)
    n_ok, n_present, n_unreadable = count_files(files, root, verify_hash=verify_hash)
    if n_ok == len(files):
        status = "ok"
    elif n_unreadable:
        status = "unreadable"
    elif n_present == 0:
        status = "missing"
    elif n_present < len(files):
        status = "incomplete"
    else:
        status = "different"
    return status, n_ok, len(files)


def count_files(
    files: dict[str, list], root: Path, *, verify_hash: bool
) -> tuple[int, int, int]:
    """Return how many files match, are present and could not be read."""
    n_ok = n_present = n_unreadable = 0
    for path, (size, digest) in files.items():
        target = root / path
        try:
            if not target.is_file():
                continue
            n_present += 1
            if size is None:
                same = file_sha256(target) == digest
            else:
                same = target.stat().st_size == size and (
                    not verify_hash or file_sha256(target) == digest
                )
        except OSError:
            n_unreadable += 1
            continue
        n_ok += same
    return n_ok, n_present, n_unreadable


def file_sha256(path: Path) -> str:
    """Return the SHA-256 hex digest of a file."""
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        while block := stream.read(CHUNK_BYTES):
            digest.update(block)
    return digest.hexdigest()


def site_roots(configs: dict[str, dict]) -> dict[str, Path]:
    """Return each category's public data root as nbb fetch resolves it."""
    return {bench: data_dir(bench=bench) for bench in configs}


def print_report(statuses: list[DatasetStatus]) -> None:
    """Print one tab-separated line per dataset, then a count per status."""
    print("bench\tdataset\tsource\tstatus\tfiles_ok\tfiles\tGB")
    for s in statuses:
        line = [s.bench, s.dataset, s.source, s.status, s.n_ok, s.n_files]
        gb = "unknown" if s.size is None else f"{s.size / 1e9:.2f}"
        print("\t".join(map(str, [*line, gb])))
    counts: dict[str, int] = {}
    for s in statuses:
        counts[s.status] = counts.get(s.status, 0) + 1
    summary = ", ".join(f"{n} {status}" for status, n in sorted(counts.items()))
    print(f"# {len(statuses)} datasets: {summary}", file=sys.stderr)


def main(argv: list[str] | None = None) -> int:
    """Run `build` or `check`; check exits 1 when any dataset is not ok."""
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    build = commands.add_parser("build", help="write the data map")
    build.add_argument("--operator-sizes", required=True, type=Path)
    build.add_argument("--operator-sha256", required=True, type=Path)
    build.add_argument("--operator-source", required=True)
    build.add_argument("--output", type=Path, default=MAP_PATH)
    check = commands.add_parser("check", help="check this site's data against the map")
    check.add_argument("--map", type=Path, default=MAP_PATH)
    check.add_argument("--operator-root", type=Path)
    check.add_argument("--hash", action="store_true", help="also compare SHA-256")
    for command in (build, check):
        command.add_argument(
            "--operator-release",
            action="append",
            default=[],
            metavar="VERSION=PATH",
            help="root of a separately installed operator release (repeatable)",
        )
    args = parser.parse_args(argv)
    operator_releases = {}
    for value in args.operator_release:
        version, separator, root = value.partition("=")
        if not separator or not version or not root or version in operator_releases:
            parser.error("--operator-release requires a unique VERSION=PATH")
        operator_releases[version] = Path(root)
    configs = bench_configs()
    if args.command == "build":
        base = os.environ.get("NBB_DATA_URL", DEFAULT_DATA_URL).rstrip("/")
        manifests = {
            b: (
                release_manifest(b, c, base)
                if "data_release" in c["bench"]
                else local_public_manifest(b, c, data_dir(bench=b))
            )
            for b, c in configs.items()
        }
        files = read_operator_files(args.operator_sizes, args.operator_sha256)
        versioned = operator_release_files(configs, operator_releases)
        if {f.path for f in files}.intersection(f.path for f in versioned):
            raise ValueError("duplicate file across operator installations")
        files.extend(versioned)
        data_map, unclaimed = build_map(configs, manifests, files, args.operator_source)
        write_map(data_map, args.output)
        for path in unclaimed:
            print(f"unclaimed operator file: {path}", file=sys.stderr)
        return 0
    internal = os.environ.get("NBB_INTERNAL_DATA")
    operator_root = args.operator_root or (Path(internal) if internal else None)
    statuses = check_site(
        load_map(args.map),
        configs,
        site_roots(configs),
        operator_root,
        verify_hash=args.hash,
        operator_releases=operator_releases,
    )
    print_report(statuses)
    return 0 if all(s.status == "ok" for s in statuses) else 1


if __name__ == "__main__":
    raise SystemExit(main())
