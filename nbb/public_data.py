"""Plan, install and verify the public subset of one Arena category."""

import argparse
import gzip
import json
import os
import subprocess
import sys
import tarfile
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path

from kit.recipes import rebuild

from . import bundle, cli, datamap, runner, selfscore
from .cli import DEFAULT_DATA_URL, DataPins, _human_size, _install_bundle
from .paths import ROOT, data_dir

# Transport metadata for reviewed archives containing current ranked cases.
# Each pair is the independent canonical manifest SHA-256 and total part bytes.
# The data-map conformance test checks membership and digests without a network.
PREPARED = {
    "assembly-public-20261125-v1": (
        "fc595943d62f46c191df44dde29fb5be4a39c91c34dbc42e873bc69ce0d17cdb",
        18530129920,
    ),
    "msa-public-20261125-v1": (
        "cc8968b9577deba7e06270fbf5a7e87f99a8cb718ccfbb73eba25ba186a6db81",
        37201920,
    ),
    "phylo-public-20261125-v1": (
        "2f8648c5c25d5df513faadc1f11d7e15ba2d199df49fa25bdf090ce746171c1c",
        110407680,
    ),
}

# This transport is limited to the preview. Keep the harness release and
# official evaluation definitions intact until the archive is published.
PREVIEW_CATEGORIES: set[str] = set()
ORTHOLOGS = DataPins(
    "orthologs-public-20261220-v1",
    "df1f3061d8958a47b94354877615423fec5e741b345142d784667ca92bf0a183",
    "741dd04bde8390a574b34b492e5d2a3e61b3455f833e5a968f595dd8d7c8bf12",
)


@dataclass(frozen=True)
class Panel:
    """Keep dev, ranked IDs and the selected public subset distinct."""

    bench: str
    config: dict
    ranked: list[str]
    available: list[str]
    recipe: dict
    release: str

    @property
    def cases(self) -> list[str]:
        """Return the check fixture and public ranked IDs, in policy order."""
        return ["dev/" + self.config["bench"]["dev_set"], *self.available]

    @property
    def coverage(self) -> str:
        """Show case count, independent of the official weights."""
        return f"{len(self.available)}/{len(self.ranked)}"

    @property
    def rows(self) -> dict:
        """Select the recipe rows needed for the local check."""
        return {case: self.recipe["datasets"][case] for case in self.cases}

    def pins(self) -> DataPins:
        """Use the native catalog pins or the kit-only Orthologs transport."""
        return ORTHOLOGS if self.bench == "orthologs" else cli._data_pins(self.bench)  # noqa: SLF001  # reuse fetch's exact release reader

    def transfer(self) -> tuple[str, int]:
        """Return the default source and unique archive transfer size."""
        if self.release in PREPARED:
            return "Prepared", PREPARED[self.release][1]
        if self.recipe:
            sizes = {
                url: size
                for row in self.rows.values()
                for url, size in zip(
                    row["source_urls"], row["source_bytes"], strict=True
                )
            }
            return "Original sources", sum(sizes.values())
        return "Development only", 0


def panels(category: str | None) -> list[Panel]:
    """Project the policy tiers onto reviewed releases and vetted recipes."""
    configs = datamap.bench_configs()
    if category is not None and category not in configs:
        raise ValueError(f"unknown category {category!r}, run nbb data list")
    tiers = selfscore.read_core_tiers(ROOT / "config/policy.yaml")
    recipes = json.loads((rebuild.RECIPES / "public-rebuild-recipes.json").read_bytes())
    result = []
    for bench in [category] if category else configs:
        config = configs[bench]
        ranked = selfscore.core_dataset_names(config, tiers, include_internal=True)
        recipe = recipes.get(bench, {})
        release = (
            ORTHOLOGS.release
            if bench == "orthologs"
            else config["bench"].get("data_release", "")
        )
        available = []
        for name in ranked:
            row = config["datasets"][name]
            if (
                row.get("distribution") not in {"public", "internal"}
                or (
                    row["distribution"] == "internal"
                    and row.get("release_history")
                    != "no_pinned_release_rebuild_from_upstream"
                )
                or row.get("preparation") == "staged"
                or row.get("release_history") == "operator_only"
                or row.get("origin_label") == "Source unconfirmed"
            ):
                continue
            if (recipe and name in recipe["datasets"]) or (
                not recipe and release in PREPARED and row["distribution"] == "public"
            ):
                available.append(name)
        panel = Panel(bench, config, ranked, available, recipe, release)
        if recipe:
            rebuild.stage_definition(bench, recipe, panel.rows)
        result.append(panel)
    return result


def describe(panel: Panel) -> None:
    """Print explicit case IDs for a single category, including any omissions."""
    missing = [name for name in panel.ranked if name not in panel.available]
    cfg = panel.config["bench"]
    print("Builder examples", cfg.get("dev_set_v2", cfg["dev_set"]))
    if panel.available:
        print("Local check fixture", panel.cases[0])
    print("Available ranked IDs", ",".join(panel.available) or "none")
    print("Missing ranked IDs", ",".join(missing) or "none")
    if panel.release in PREPARED:
        print("Prepared", panel.release, _human_size(PREPARED[panel.release][1]))
    if panel.recipe:
        print("Original sources", "kit/recipes/public-rebuild-recipes.json")
    if not panel.available:
        print("Upstream recipe pending.")


def check_read_files(path: Path) -> None:
    """Require a complete read manifest and local filenames."""
    lines = path.read_text().splitlines()
    if len(lines) < 2 or lines[0] != "sample\ttech\tfiles":
        raise ValueError(f"wrong read manifest format at {path}")
    for line in lines[1:]:
        _, _, files = line.split("\t")
        for name in files.split(","):
            if Path(name).name != name or not (path.parent / name).is_file():
                raise ValueError(f"invalid read file in {path}")


def check_input(path: Path) -> None:
    """Check the container or first record of each declared input."""
    if path.suffix == ".tar":
        with tarfile.open(path, "r:") as archive:
            if archive.next() is not None:
                return
    elif path.suffix == ".bam":
        with gzip.open(path, "rb") as stream:
            if stream.read(4) == b"BAM\x01":
                return
    elif path.name == "manifest.tsv":
        check_read_files(path)
        return
    else:
        with path.open("rb") as stream:
            if stream.read(1) == b">" and stream.readline(4096).strip():
                return
    raise ValueError(f"wrong input format at {path}")


def check_layout(panel: Panel, root: Path) -> None:
    """Require all runner inputs and the paired evaluator files of each item."""
    inputs = panel.config["bench"]["run_inputs"]
    for name in panel.cases:
        base = root / "processed" / panel.bench / name
        truth = root / "private" / panel.bench / name
        if not runner.has_run_inputs(base, inputs):
            raise ValueError(f"missing declared inputs in {base}")
        items = (
            [base]
            if (base / inputs[0]).is_file()
            else [d for d in base.iterdir() if d.is_dir()]
        )
        for directory in items:
            for filename in inputs:
                check_input(directory / filename)
            check_evaluator(panel.bench, directory, truth / directory.relative_to(base))


def check_evaluator(bench: str, directory: Path, paired: Path) -> None:
    """Check evaluator layout, including trees stored beside their alignments."""
    if bench == "phylo":
        if not any((directory / p).is_file() for p in ("truth/true.nwk", "true.nwk")):
            raise ValueError(f"missing reference tree in {directory}")
        return
    if bench == "assembly":
        if not any((paired / "refs").glob("*.fna")):
            raise ValueError(f"missing reference genomes in {paired}")
        return
    required = {
        "msa": ("ref.fasta",),
        "orthologs": ("ids.txt", "truth.tsv", "scoring.json"),
        "homology": ("truth.tsv", "truth_meta.json", "completeness.json"),
        "variantcalling": ("truth.vcf.gz", "truth.vcf.gz.tbi", "confident.bed"),
    }.get(bench, ("truth.tsv",))
    for file in required:
        if not (paired / file).is_file():
            raise ValueError(f"missing evaluator file {paired / file}")


def install(panel: Panel, root: Path, *, original: bool) -> None:
    """Run exactly one verified route. Never fall back on a checksum error."""
    if original:
        print(f"Building {panel.bench} from pinned original sources", flush=True)
        subprocess.run(
            [
                "pixi",
                "run",
                "--locked",
                "-e",
                panel.config["bench"]["env"],
                "python",
                "kit/recipes/rebuild.py",
                "--run",
                panel.bench,
                "--datasets",
                *panel.cases,
                "--data-root",
                str(root),
            ],
            cwd=ROOT,
            check=True,
        )
    else:
        pins = panel.pins()
        mirror = (
            bundle.PREVIEW_URL
            if panel.bench in PREVIEW_CATEGORIES
            else DEFAULT_DATA_URL
        )
        print(f"Installing {panel.release}", flush=True)
        print(_install_bundle(panel.bench, keep_parts=False, pins=pins, mirror=mirror))


def show_table(selection: list[Panel]) -> None:
    """Print the same transfer sizes as the guide shipped with the kit."""
    print(
        "| Category | Scorer | Default download | Data version | Transfer | "
        "Ranked IDs available |"
    )
    print("| --- | --- | --- | --- | ---: | ---: |")
    recipe_id = rebuild.digest(rebuild.RECIPES / "public-rebuild-recipes.json")[:12]
    for panel in selection:
        source, size = panel.transfer()
        version = panel.config["bench"]["scoring_version"]
        pin = panel.release if panel.release in PREPARED else recipe_id
        label = f"`{pin}`" if panel.available else "Pending"
        print(
            f"| `{panel.bench}` | {version} | {source} | {label} | "
            f"{_human_size(size)} | {panel.coverage} |"
        )


def check_panel(panel: Panel, args: argparse.Namespace) -> None:
    """Check a dedicated root, choosing one installation type before any writes."""
    if not panel.available:
        raise ValueError(
            "upstream recipe for binning is pending"
        )
    root = data_dir(bench=panel.bench).resolve()
    rebuild.check_operator_overlap(root)
    marker = (root / rebuild.MARKER).is_file()
    manifests = root / ".nbb/manifests"
    original = marker
    if args.action == "install":
        original = (
            args.source == "original" if args.source else panel.release not in PREPARED
        )
    if (original and any(manifests.glob("*.json"))) or (marker and not original):
        raise ValueError(
            "keep prepared releases and original-source rebuilds in separate roots"
        )
    if args.action == "verify" and not marker and not any(manifests.glob("*.json")):
        raise ValueError(
            f"no installed data at {root}. Run nbb data install {panel.bench}"
        )
    if (original and not panel.recipe) or (
        not original and panel.release not in PREPARED
    ):
        raise ValueError(
            f"no such public source for {panel.bench}. Run nbb data list {panel.bench}"
        )
    if args.action == "install":
        install(panel, root, original=original)
    if original:
        rebuild.validate_destination(root)
        if not rebuild.check_cases(
            panel.bench, panel.recipe, panel.rows, root, require_prepared=True
        ):
            raise ValueError("public recipe or archive checksum mismatch")
    else:
        bundle.check_installation(
            root, panel.bench, panel.release, PREPARED[panel.release][0]
        )
    check_layout(panel, root)
    describe(panel)
    source = "original sources, local receipt" if original else "prepared"
    print(f"{panel.bench} verified {panel.coverage} ranked IDs ({source})")


@contextmanager
def _scoped_nbb_data(target: Path | None):
    """Temporarily pin NBB_DATA to target when installing multiple categories."""
    if target is None:
        yield
        return
    previous = os.environ.get("NBB_DATA")
    os.environ["NBB_DATA"] = str(target)
    try:
        yield
    finally:
        if previous is None:
            os.environ.pop("NBB_DATA", None)
        else:
            os.environ["NBB_DATA"] = previous


def _target_root(bench: str, count: int, output: Path | None) -> Path | None:
    if output is not None:
        return output.expanduser().resolve() / bench
    if count > 1:
        return data_dir(bench=None).resolve() / bench
    return None


def run(args: argparse.Namespace) -> int:
    """Handle the public data commands without invoking a model or a benchmark."""
    label = "kit"
    try:
        if args.action == "list":
            category = getattr(args, "category", None)
            label = category or "kit"
            selection = panels(category)
            show_table(selection)
            if category:
                describe(selection[0])
            return 0

        raw_categories = getattr(args, "categories", None)
        if raw_categories is None:
            single = getattr(args, "category", None)
            raw_categories = [single] if single else []
        categories = list(dict.fromkeys(raw_categories))
        if not categories:
            raise ValueError("select one or more categories, or run nbb data list")
        label = ",".join(categories)
        selected = [panels(cat)[0] for cat in categories]
        for panel in selected:
            if not panel.available:
                raise ValueError(
                    f"{panel.bench}: upstream recipe for binning is pending"
                    if panel.bench == "binning"
                    else f"{panel.bench}: no public benchmark datasets available yet"
                )
        output = getattr(args, "output", None)
        for panel in selected:
            label = panel.bench
            target = _target_root(panel.bench, len(selected), output)
            with _scoped_nbb_data(target):
                check_panel(panel, args)
    except (
        ValueError,
        OSError,
        KeyError,
        TypeError,
        EOFError,
        tarfile.TarError,
        subprocess.CalledProcessError,
    ) as error:
        print(
            f"data {args.action} failed for {label}: {error}",
            file=sys.stderr,
        )
        return 2
    return 0
