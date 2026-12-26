#!/usr/bin/env python3
"""Check pinned public sources and rebuild selected Arena datasets."""

import argparse
import fcntl
import hashlib
import json
import logging
import os
import shutil
import subprocess
import sys
import tempfile
from collections.abc import Generator, Iterator, Sequence
from contextlib import contextmanager
from pathlib import Path
from types import ModuleType

import tomllib

RECIPES = Path(__file__).resolve().parent
ROOT = RECIPES.parents[1]


def workflow_path(name: str) -> Path:
    """Locate a workflow in the maintainer tree or the pinned release layout."""
    path = Path(name)
    if (
        path.parent == Path("benches/homology/workflow")
        and (RECIPES / "homology_workflow" / path.name).is_file()
    ):
        return RECIPES / "homology_workflow" / path.name
    return ROOT / path


def digest(
    path: Path, hash_cache: dict[tuple[int, int, int, int], str] | None = None
) -> str:
    """Hash a file without loading the archive into memory, caching by inode."""
    stat = path.stat()
    key = (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns)
    if hash_cache is not None and key in hash_cache:
        return hash_cache[key]
    with path.open("rb") as stream:
        value = hashlib.file_digest(stream, "sha256").hexdigest()
    if hash_cache is not None:
        hash_cache[key] = value
    return value


def check_workflows(recipe: dict, stage: Path | None = None) -> bool:
    """Report workflow hashes and copy the exact verified bytes when staging."""
    valid = True
    for name, expected in recipe["workflow_files"].items():
        path = workflow_path(name)
        payload = path.read_bytes() if path.is_file() else None
        matches = (
            payload is not None and hashlib.sha256(payload).hexdigest() == expected
        )
        status = "ok" if matches else "MISMATCH"
        print(f"{status:8s} {path.relative_to(ROOT)}", flush=True)
        valid &= matches
        if matches and stage is not None:
            destination = stage / name
            destination.parent.mkdir(parents=True, exist_ok=True)
            destination.write_bytes(payload)
    return valid


def check_archives(
    rows: dict,
    data_root: Path,
    *,
    required_suffixes: tuple[str, ...] = (),
    require_all: bool = False,
) -> bool:
    """Check each distinct archive pin once, including shared source files."""
    pins = dict.fromkeys(
        pin
        for row in rows.values()
        for pin in zip(
            row["source_urls"], row["source_bytes"], row["source_sha256"], strict=True
        )
    )
    valid = True
    for url, size, expected in pins:
        name = url.rsplit("/", 1)[-1].split("?", 1)[0]
        path = data_root / "raw/downloads" / name
        if not path.exists():
            if require_all or name.endswith(required_suffixes):
                status = "MISSING"
                valid = False
            else:
                status = "absent"
        elif (
            path.is_file() and path.stat().st_size == size and digest(path) == expected
        ):
            status = "ok"
        else:
            status = "MISMATCH"
            valid = False
        print(f"{status:8s} {name}")
    return valid


def stage_definition(
    bench: str, recipe: dict, rows: dict, destination: Path | None = None
) -> None:
    """Project selected native rows and restore only the declared recipe fields."""
    config = tomllib.loads(
        (ROOT / "benches" / bench / "bench.toml").read_text(encoding="utf-8")
    )
    # Both fetchers expect these tables even when no dev inputs were selected.
    lines = ["[datasets]", "[dev]"]
    tables = {("dev", "mini"): {}} if bench == "genecalling" else {}
    for name, pins in rows.items():
        source = recipe.get("dev_source", name) if name.startswith("dev/") else name
        if source.startswith("dev/"):
            table, key = "dev", source.split("/")[1]
        else:
            table, key = "datasets", source
        row = config[table][key]
        policies = [row]
        if name.startswith("dev/"):
            policies.append(config.get("dev", {}).get(name.removeprefix("dev/"), {}))
        if any(
            policy.get("distribution") == "hold"
            or policy.get("preparation") == "staged"
            or policy.get("origin_label") == "Source unconfirmed"
            or policy.get("release_history") == "operator_only"
            for policy in policies
        ):
            raise ValueError(f"{bench}/{name}: held or staged dataset")
        projected = row.get("distribution") == "internal" and "source_urls" not in row
        if any(
            row.get(field) != value
            for field, value in pins.items()
            if field in row or not projected
        ):
            raise ValueError(f"{bench}/{name}: recipe differs from bench.toml")
        # Restricted rows in the kit retain the tier and distribution only
        # among the fields used here. Preparation uses the verified source pins.
        metadata = {
            field: row[field] for field in ("tier", "distribution") if field in row
        }
        tables[table, key] = metadata | pins
    for (table, key), values in tables.items():
        lines.append(f"[{table}.{json.dumps(key)}]")
        lines.extend(
            f"{field} = {json.dumps(value, ensure_ascii=False)}"
            for field, value in values.items()
        )
    if destination is not None:
        destination.write_text("\n".join(lines) + "\n", encoding="utf-8")


def commands(bench: str, names: list[str]) -> Iterator[list[str]]:
    """Translate public case IDs to native workflow steps in dependency order."""
    if bench == "homology":
        steps = []
        if {"dev/mini-v2", "scope40-v2-heldout"}.intersection(names):
            yield ["01_fetch_prepare.py", "--inputs", "scope"]
            steps.append("mini-v2")
        if any(name.startswith("mmseqs-") for name in names):
            yield ["01_fetch_prepare.py", "--inputs", "mmseqs"]
            steps.append("mmseqs-v2-1k")
        if "mmseqs-1m-v2-1k" in names:
            steps.append("mmseqs-1m-v2-1k")
        yield ["homology_public.py", "--datasets", *steps]
    elif bench in {"assembly", "msa", "phylo"}:
        yield ["01_fetch_prepare.py", "--overwrite", "--datasets", *names]
    elif bench == "orthologs":
        yield ["01_fetch_prepare.py", "--datasets", *names]
    elif bench == "readmapping":
        yield ["01_fetch.py"]
        yield ["02_prepare.py", *names]
    else:
        # The staged definition limits the variant fetcher, including the
        # chr20-hard prerequisite when the dev slice is requested.
        fetch_args = ["--datasets", *names] if bench == "genecalling" else []
        yield ["01_fetch.py", *fetch_args]
        yield ["02_prepare.py", "--datasets", *names]


# The upstream URLs for these two genecalling annotations now serve different
# bytes. Restore only their original, public recipe pins before native fetching.
ARCHIVED = {
    "6e4d7592f48fd560fc87771592290fc7f08e3984b4f0dadd9109fb2fc431ef22",
    "8613a343b982099ce11dee17e0f754bd6929d58d78d446b92e927bdc3ea2b09a",
}


def _hf_module() -> ModuleType:
    """Import nbb.hf_data whether invoked as module or standalone script."""
    if str(ROOT) not in sys.path:
        sys.path.insert(0, str(ROOT))
    from nbb import hf_data  # noqa: PLC0415  # standalone script in the kit

    return hf_data


def archived_sources(rows: dict, root: Path) -> None:
    """Prime the dedicated raw cache with frozen upstream snapshots from HF."""
    for row in rows.values():
        for url, size, sha in zip(
            row["source_urls"], row["source_bytes"], row["source_sha256"], strict=True
        ):
            if sha in ARCHIVED:
                _hf_module().fetch_raw_file(root, url.rsplit("/", 1)[-1], size, sha)


def run_recipe(bench: str, recipe: dict, rows: dict, data_root: Path) -> None:
    """Run native workflows from a private temporary copy of the selected recipe."""
    with tempfile.TemporaryDirectory(prefix="arena-rebuild-") as directory:
        stage = Path(directory)
        if not check_workflows(recipe, stage):
            raise ValueError(f"{bench}: workflow verification failed")
        bench_dir = stage / "benches" / bench
        stage_definition(bench, recipe, rows, bench_dir / "bench.toml")
        archived_sources(rows, data_root)
        (stage / ".pixi").symlink_to(ROOT / ".pixi", target_is_directory=True)
        env = {**os.environ, "NBB_DATA": str(data_root), "PYTHONPATH": str(ROOT)}
        if bench in {"homology", "variantcalling"}:
            # Public identifiers are reproducible across fresh roots. Keep their
            # keys outside the data tree used by native operator workflows.
            keys = stage / "public-ids"
            keys.mkdir()
            filenames = (
                ("salt", "salt-v2") if bench == "homology" else ("read-name.key",)
            )
            for name in filenames:
                value = hashlib.sha256(
                    f"arena-public-rebuild-v1/{bench}/{name}".encode()
                )
                (keys / name).write_bytes(
                    value.digest()
                    if name == "read-name.key"
                    else value.hexdigest().encode()
                )
            env["NBB_RECIPE_KEY_DIR"] = str(keys)
        if bench == "homology":
            # Intermediate FASTAs can share inodes with installed cases.
            # Withdraw all affected receipts before the first workflow writes.
            for name in rows:
                receipt = data_root / "private/homology" / name / "completeness.json"
                receipt.unlink(missing_ok=True)
            env["NBB_PUBLIC_DATA"] = str(data_root)
            env["PYTHONPATH"] = os.pathsep.join(
                map(str, (bench_dir / "workflow", bench_dir, ROOT))
            )
        for script, *args in commands(bench, list(rows)):
            folder = (
                stage / "kit/recipes"
                if script == "homology_public.py"
                else bench_dir / "workflow"
            )
            subprocess.run(
                [sys.executable, folder / script, *args],
                cwd=stage,
                env=env,
                check=True,
            )


MARKER = Path(".nbb/public-rebuild.json")
OPERATOR_KEYS = ("variantcalling/read-name.key", "homology/salt", "homology/salt-v2")


def prepared_files(
    root: Path,
    bench: str,
    name: str,
    *,
    hash_cache: dict[tuple[int, int, int, int], str] | None = None,
) -> dict[str, str]:
    """Fingerprint the prepared inputs and evaluator files of a completed case."""
    hashes = {}
    proc = root / "processed" / bench / name
    embedded_phylo_truth = bench == "phylo" and any(
        (proc / rel).is_file() for rel in ("truth/true.nwk", "true.nwk")
    )
    for role in ("processed", "private"):
        directory = root / role / bench / name
        files = sorted(path for path in directory.rglob("*") if path.is_file())
        if not files:
            if role == "private" and embedded_phylo_truth:
                continue
            raise ValueError(f"{bench}/{name}: no prepared files in {role}")
        hashes.update(
            (str(path.relative_to(root)), digest(path, hash_cache)) for path in files
        )
    return hashes


def check_operator_overlap(root: Path) -> None:
    """Check configured operator paths before creating a destination."""
    for variable in ("NBB_INTERNAL_DATA", "NBB_PHYLO_RAPID_PRIVATE"):
        if value := os.environ.get(variable):
            operator = Path(value).expanduser().resolve()
            if root.is_relative_to(operator) or operator.is_relative_to(root):
                raise ValueError(f"data root overlaps {variable}")
    if any((root / "private" / key).exists() for key in OPERATOR_KEYS):
        raise ValueError("data root contains an operator key")


def validate_destination(root: Path) -> None:
    """Reject data that belong to a bundle or an operator installation."""
    if not root.exists():
        return
    check_operator_overlap(root)
    if any(path.is_symlink() for path in root.rglob("*")):
        raise ValueError("public rebuild root contains a symlink")
    if (root / MARKER).is_file():
        return
    if any((root / ".nbb/manifests").glob("*.json")):
        raise ValueError("data root contains installed bundle manifests")
    if any(path.name != "raw" for path in root.iterdir()) or (
        (root / "raw").exists()
        and any(
            path.name != "downloads" or not path.is_dir()
            for path in (root / "raw").iterdir()
        )
    ):
        raise ValueError(
            "use an empty or marked public rebuild root, or a raw/downloads cache"
        )


def write_marker(
    marker: Path, cases: dict, *, recipe_sha256: str | None = None
) -> None:
    """Publish the complete case inventory in one rename while locked."""
    temporary = marker.with_suffix(".tmp")
    receipt = {"cases": cases}
    if recipe_sha256:
        receipt["recipe_sha256"] = recipe_sha256
    temporary.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    temporary.replace(marker)


@contextmanager
def locked_destination(root: Path) -> Generator[tuple[Path, dict]]:
    """Admit one writer at a time to a dedicated public rebuild installation."""
    # The directory lock serializes first-time admission, before .nbb exists.
    check_operator_overlap(root)
    root.mkdir(parents=True, exist_ok=True)
    fd = os.open(root, os.O_RDONLY | os.O_DIRECTORY)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
        validate_destination(root)
        marker = root / MARKER
        marker.parent.mkdir(exist_ok=True)
        with (marker.parent / "public-rebuild.lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            if not marker.exists():
                write_marker(marker, {})
            yield marker, json.loads(marker.read_bytes())
    finally:
        os.close(fd)


def _expand_upstream_names(bench: str, rows: dict, root: Path) -> set[str]:
    """Expand coupled upstream build prerequisites for one category."""
    names = set(rows)
    if bench == "homology":
        scope = {"dev/mini-v2", "scope40-v2-heldout"}
        parent = {"mmseqs-sub-v2-1k", "mmseqs-full-v2-1k"}
        child = "mmseqs-1m-v2-1k"
        if names & scope:
            names.update(scope)
        if names & parent or child in names:
            names.update(parent)
            if (root / "processed/homology" / child).exists():
                names.add(child)
    if bench == "variantcalling" and "dev/mini" in names:
        names.add("chr20-hard")
    return names


def _check_existing_cases(
    bench: str,
    names: Sequence[str],
    root: Path,
    cases: dict,
    hash_cache: dict[tuple[int, int, int, int], str],
) -> None:
    """Refuse to overwrite unrecorded or modified destination directories."""
    for name in names:
        key = f"{bench}/{name}"
        if key not in cases and any(
            (root / role / bench / name).exists() for role in ("processed", "private")
        ):
            raise ValueError(
                f"{key}: unrecorded files already exist in destination; "
                "inspect or use a fresh data directory"
            )
        if (
            cases.get(key)
            and prepared_files(root, bench, name, hash_cache=hash_cache) != cases[key]
        ):
            raise ValueError(
                f"{key}: prepared file digest mismatch; inspect or use a fresh"
                " data directory to rebuild"
            )


def _clear_interrupted_case(root: Path, bench: str, name: str) -> None:
    """Remove partial files left by a previously interrupted install."""
    for role in ("processed", "private"):
        directory = root / role / bench / name
        if directory.exists():
            shutil.rmtree(directory)


def _install_hf_only_cases(
    bench: str,
    hf_only: Sequence[str],
    root: Path,
    marker: Path,
    cases: dict,
    hash_cache: dict[tuple[int, int, int, int], str],
) -> None:
    """Install HF-only cases incrementally, preserving completed receipts."""
    hf_data = _hf_module()
    for name in hf_only:
        key = f"{bench}/{name}"
        expected = hf_data.expected_dataset_files(bench, name)
        if cases.get(key):
            if not expected or cases[key] == expected:
                continue
            raise ValueError(
                f"{key}: recorded HF inventory differs from current manifest; "
                "use a fresh data directory"
            )
        if key in cases and cases[key] is None:
            _clear_interrupted_case(root, bench, name)
        cases[key] = None
        write_marker(marker, cases)
        hf_data.install_datasets(bench, [name], root, hash_cache=hash_cache)
        actual = prepared_files(root, bench, name, hash_cache=hash_cache)
        if expected and actual != expected:
            raise ValueError(f"{key}: installed HF inventory differs from manifest")
        cases[key] = actual
        write_marker(marker, cases)


def rebuild_cases(
    bench: str,
    recipe: dict,
    rows: dict,
    root: Path,
    *,
    hf_names: Sequence[str] = (),
) -> None:
    """Install HF cases, rebuild upstream cases, and record every output."""
    with locked_destination(root) as (marker, receipt):
        cases = receipt["cases"]
        hash_cache: dict[tuple[int, int, int, int], str] = {}
        names = _expand_upstream_names(bench, rows, root)
        upstream_rows = (
            {name: pins for name, pins in recipe["datasets"].items() if name in names}
            if rows and recipe
            else {}
        )
        if upstream_rows:
            stage_definition(bench, recipe, upstream_rows)
        all_names = list(dict.fromkeys([*hf_names, *upstream_rows]))
        _check_existing_cases(bench, all_names, root, cases, hash_cache)
        hf_only = [name for name in hf_names if name not in upstream_rows]
        _install_hf_only_cases(bench, hf_only, root, marker, cases, hash_cache)
        if not upstream_rows:
            return
        hybrid_hf = [name for name in hf_names if name in upstream_rows]
        upstream_list = list(upstream_rows)
        # Only the final, atomic receipt permits reuse. An interrupted install
        # or a change in the selection, sources or environment forces a rebuild.
        inputs = [
            bench,
            recipe,
            upstream_list,
            hf_names,
            digest(ROOT / "pixi.lock"),
            digest(ROOT / "benches" / bench / "bench.toml"),
            digest(RECIPES / "hf-reference-manifest.json"),
        ]
        signature = hashlib.sha256(
            json.dumps(inputs, sort_keys=True).encode()
        ).hexdigest()
        if (
            receipt.get("recipe_sha256") == signature
            and all(cases.get(f"{bench}/{name}") for name in upstream_list)
            and check_archives(upstream_rows, root, require_all=True)
        ):
            if not check_workflows(recipe):
                raise ValueError(f"{bench}: workflow verification failed")
            print(f"Reusing verified {bench} build", flush=True)
            return
        for name in upstream_list:
            key = f"{bench}/{name}"
            if key in cases and cases[key] is None:
                _clear_interrupted_case(root, bench, name)
        # An interrupted run must never leave a success claim for changed files.
        cases.update((f"{bench}/{name}", None) for name in upstream_list)
        write_marker(marker, cases)
        if hybrid_hf:
            _hf_module().install_datasets(bench, hybrid_hf, root, hash_cache=hash_cache)
        run_recipe(bench, recipe, upstream_rows, root)
        for name in upstream_list:
            cases[f"{bench}/{name}"] = prepared_files(
                root, bench, name, hash_cache=hash_cache
            )
        write_marker(marker, cases, recipe_sha256=signature)


def selected_cases(
    recipes: dict, benches: Sequence[str], wanted: set[str]
) -> Iterator[tuple[str, dict, dict, list[str]]]:
    """Resolve requested IDs across pinned upstream recipes and HF manifest."""
    hf_data = _hf_module()
    hf_by_bench = {
        bench: hf_data.hf_cases_for(bench) for bench in dict.fromkeys(benches)
    }
    known_benches = set(recipes) | {
        bench for bench, items in hf_by_bench.items() if items
    }
    if unknown := set(benches) - known_benches:
        raise ValueError(f"unknown benchmark(s): {', '.join(sorted(unknown))}")
    known = {
        name
        for bench in benches
        for name in (
            *recipes.get(bench, {}).get("datasets", {}),
            *hf_by_bench.get(bench, {}),
        )
    }
    if unknown := wanted - known:
        raise ValueError(f"unsupported dataset(s): {', '.join(sorted(unknown))}")
    for bench in dict.fromkeys(benches):
        recipe = recipes.get(bench, {})
        rows = {
            name: pins
            for name, pins in recipe.get("datasets", {}).items()
            if not wanted or name in wanted
        }
        hf_names = [
            name for name in hf_by_bench.get(bench, {}) if not wanted or name in wanted
        ]
        if rows or hf_names:
            yield bench, recipe, rows, hf_names


def check_cases(
    bench: str,
    recipe: dict,
    rows: dict,
    root: Path,
    *,
    require_prepared: bool,
    hf_names: Sequence[str] = (),
) -> bool:
    """Verify definitions, workflows, downloads, HF objects, and prepared outputs."""
    valid = True
    hash_cache: dict[tuple[int, int, int, int], str] = {}
    if rows and recipe:
        stage_definition(bench, recipe, rows)
        valid &= check_workflows(recipe)
        required_suffixes = (
            (".zip",) if bench == "assembly" and require_prepared else ()
        )
        valid &= check_archives(rows, root, required_suffixes=required_suffixes)
    hf_data = _hf_module()
    if hf_names and require_prepared:
        valid &= hf_data.verify_datasets(
            bench, list(hf_names), root, hash_cache=hash_cache
        )
    marker = root / MARKER
    cases = json.loads(marker.read_bytes())["cases"] if marker.is_file() else {}
    hf_only = set(hf_names) - set(rows)
    for name in dict.fromkeys([*hf_names, *rows]):
        key = f"{bench}/{name}"
        if key not in cases and not require_prepared:
            continue
        actual = prepared_files(root, bench, name, hash_cache=hash_cache)
        if not cases.get(key) or cases[key] != actual:
            raise ValueError(f"{key}: prepared file digest mismatch or missing rebuild")
        if name in hf_only and require_prepared:
            expected = hf_data.expected_dataset_files(bench, name)
            if expected and actual != expected:
                raise ValueError(f"{key}: installed HF inventory differs from manifest")
    return valid


def main(argv: Sequence[str] | None = None) -> int:
    """List recipes, check workflow and archive hashes, or run one recipe."""
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    recipes = json.loads((RECIPES / "public-rebuild-recipes.json").read_bytes())
    hf_data = _hf_module()
    hf_benches = {
        bench
        for bench in hf_data.load_manifest().get("datasets", {})
        if hf_data.hf_cases_for(bench)
    }
    all_benches = sorted(set(recipes) | hf_benches)
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument(
        "--list", action="store_true", help="list supported categories and dataset IDs"
    )
    modes.add_argument(
        "--check",
        nargs="*",
        metavar="BENCH",
        help="check selected categories (default: all)",
    )
    modes.add_argument(
        "--run",
        choices=all_benches,
        metavar="BENCH",
        help="fetch and prepare public cases",
    )
    parser.add_argument("--datasets", nargs="+", metavar="NAME")
    parser.add_argument("--data-root", type=Path)
    parser.add_argument("--json", action="store_true", help="list datasets as JSON")
    parser.add_argument(
        "--verify-prepared",
        action="store_true",
        help="require hashes for each selected case",
    )
    args = parser.parse_args(argv)
    if args.verify_prepared and args.check is None:
        parser.error("--verify-prepared requires --check")
    if args.list:
        if args.datasets or args.data_root:
            parser.error("--datasets and --data-root apply to --check and --run")
        listing = {
            bench: list(
                dict.fromkeys(
                    [
                        *recipes.get(bench, {}).get("datasets", {}),
                        *hf_data.hf_cases_for(bench),
                    ]
                )
            )
            for bench in all_benches
        }
        print(
            json.dumps(listing, indent=2)
            if args.json
            else "\n".join(
                f"{bench}: {' '.join(names)}" for bench, names in listing.items()
            )
        )
        return 0
    if args.json:
        parser.error("--json requires --list")
    if args.run and args.data_root is None:
        parser.error("--run requires --data-root")
    from nbb import paths  # noqa: PLC0415  # _hf_module sets the script path.

    benches = [args.run] if args.run else args.check or all_benches
    try:
        selection = list(selected_cases(recipes, benches, set(args.datasets or ())))
    except ValueError as error:
        parser.error(str(error))
    valid = True
    for bench, recipe, rows, hf_names in selection:
        try:
            data_root = (args.data_root or paths.data_dir(bench=bench)).resolve()
            if args.run:
                rebuild_cases(bench, recipe, rows, data_root, hf_names=hf_names)
                continue
            valid &= check_cases(
                bench,
                recipe,
                rows,
                data_root,
                require_prepared=args.verify_prepared,
                hf_names=hf_names,
            )
        except (OSError, KeyError, ValueError, subprocess.CalledProcessError) as error:
            parser.exit(2, f"rebuild: {error}\n")
    return 0 if valid else 2


if __name__ == "__main__":
    raise SystemExit(main())
