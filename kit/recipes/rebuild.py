#!/usr/bin/env python3
"""Check pinned public sources and rebuild selected Arena datasets."""

import argparse
import fcntl
import hashlib
import json
import os
import subprocess
import sys
import tempfile
from collections.abc import Iterator, Sequence
from contextlib import contextmanager
from pathlib import Path

import tomllib

RECIPES = Path(__file__).resolve().parent
ROOT = RECIPES.parents[1]


def workflow_path(name: str) -> Path:
    """Locate a workflow in the maintainer tree or the pinned release layout."""
    path = Path(name)
    if path.parent == Path("benches/homology/workflow") and (
        RECIPES / "homology_workflow" / path.name
    ).is_file():
        return RECIPES / "homology_workflow" / path.name
    return ROOT / path


def digest(path: Path) -> str:
    """Hash a file without loading the archive into memory."""
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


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


def check_archives(rows: dict, data_root: Path) -> bool:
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
    elif bench == "msa":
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


def archived_sources(rows: dict, root: Path) -> None:
    """Prime the dedicated raw cache with explicitly archived recipe files."""
    for row in rows.values():
        for url, size, sha in zip(
            row["source_urls"], row["source_bytes"], row["source_sha256"], strict=True
        ):
            if sha in ARCHIVED:
                if str(ROOT) not in sys.path:
                    sys.path.insert(0, str(ROOT))
                from nbb import bundle  # noqa: PLC0415  # standalone script in the kit

                bundle.fetch_snapshot(root, url.rsplit("/", 1)[-1], size, sha)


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


def prepared_files(root: Path, bench: str, name: str) -> dict[str, str]:
    """Fingerprint the prepared inputs and evaluator files of a completed case."""
    hashes = {}
    for role in ("processed", "private"):
        directory = root / role / bench / name
        files = sorted(path for path in directory.rglob("*") if path.is_file())
        if not files:
            raise ValueError(f"{bench}/{name}: no prepared files in {role}")
        hashes.update((str(path.relative_to(root)), digest(path)) for path in files)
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


def write_marker(marker: Path, cases: dict) -> None:
    """Publish the complete case inventory in one rename while locked."""
    temporary = marker.with_suffix(".tmp")
    temporary.write_text(
        json.dumps({"cases": cases}, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    temporary.replace(marker)


@contextmanager
def locked_destination(root: Path) -> Iterator[tuple[Path, dict]]:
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
            cases = json.loads(marker.read_bytes())["cases"] if marker.exists() else {}
            if not marker.exists():
                write_marker(marker, cases)
            yield marker, cases
    finally:
        os.close(fd)


def rebuild_cases(bench: str, recipe: dict, rows: dict, root: Path) -> None:
    """Rebuild requested cases and record every output the workflows refresh."""
    with locked_destination(root) as (marker, cases):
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
        rows = {
            name: pins for name, pins in recipe["datasets"].items() if name in names
        }
        stage_definition(bench, recipe, rows)
        for name in rows:
            key = f"{bench}/{name}"
            if key not in cases and any(
                (root / role / bench / name).exists()
                for role in ("processed", "private")
            ):
                raise ValueError(
                    f"{key}: unrecorded files already exist in destination; "
                    "inspect or use a fresh --data-root"
                )
            if cases.get(key) and prepared_files(root, bench, name) != cases[key]:
                raise ValueError(
                    f"{key}: prepared file digest mismatch; inspect or use a fresh"
                    " --data-root to rebuild"
                )
        # An interrupted run must never leave a success claim for changed files.
        cases.update((f"{bench}/{name}", None) for name in rows)
        write_marker(marker, cases)
        run_recipe(bench, recipe, rows, root)
        for name in rows:
            cases[f"{bench}/{name}"] = prepared_files(root, bench, name)
        write_marker(marker, cases)


def selected_cases(
    recipes: dict, benches: Sequence[str], wanted: set[str]
) -> Iterator[tuple[str, dict, dict]]:
    """Resolve requested IDs within the selected public categories."""
    if unknown := set(benches) - recipes.keys():
        raise ValueError(f"unknown benchmark(s): {', '.join(sorted(unknown))}")
    known = {name for bench in benches for name in recipes[bench]["datasets"]}
    if unknown := wanted - known:
        raise ValueError(f"unsupported dataset(s): {', '.join(sorted(unknown))}")
    for bench in dict.fromkeys(benches):
        recipe = recipes[bench]
        rows = {
            name: pins
            for name, pins in recipe["datasets"].items()
            if not wanted or name in wanted
        }
        if rows:
            yield bench, recipe, rows


def check_cases(
    bench: str, recipe: dict, rows: dict, root: Path, *, require_prepared: bool
) -> bool:
    """Verify the definition, workflows, cached downloads and prepared outputs."""
    stage_definition(bench, recipe, rows)
    valid = check_workflows(recipe)
    valid &= check_archives(rows, root)
    marker = root / MARKER
    cases = json.loads(marker.read_bytes())["cases"] if marker.is_file() else {}
    for name in rows:
        key = f"{bench}/{name}"
        if key not in cases and not require_prepared:
            continue
        if not cases.get(key) or cases[key] != prepared_files(root, bench, name):
            raise ValueError(f"{key}: prepared file digest mismatch or missing rebuild")
    return valid


def main(argv: Sequence[str] | None = None) -> int:
    """List recipes, check workflow and archive hashes, or run one recipe."""
    recipes = json.loads((RECIPES / "public-rebuild-recipes.json").read_bytes())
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
        "--run", choices=recipes, metavar="BENCH", help="fetch and prepare public cases"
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
        listing = {bench: list(recipe["datasets"]) for bench, recipe in recipes.items()}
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
    data_root = (
        args.data_root or Path(os.environ.get("NBB_DATA") or ROOT / "data")
    ).resolve()
    benches = [args.run] if args.run else args.check or list(recipes)
    try:
        selection = list(selected_cases(recipes, benches, set(args.datasets or ())))
    except ValueError as error:
        parser.error(str(error))
    valid = True
    for bench, recipe, rows in selection:
        try:
            if args.run:
                rebuild_cases(bench, recipe, rows, data_root)
                continue
            valid &= check_cases(
                bench, recipe, rows, data_root, require_prepared=args.verify_prepared
            )
        except (OSError, KeyError, ValueError, subprocess.CalledProcessError) as error:
            parser.exit(2, f"rebuild: {error}\n")
    return 0 if valid else 2


if __name__ == "__main__":
    raise SystemExit(main())
