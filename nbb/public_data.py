"""Plan, install and verify public Arena datasets."""

import argparse
import gzip
import os
import subprocess
import sys
import tarfile
import time
from dataclasses import dataclass, field
from pathlib import Path

from kit.recipes import rebuild

from . import datamap, distribution, hf_data, runner, selfscore
from .paths import ROOT, data_dir


@dataclass(frozen=True)
class Panel:
    """Keep dev, ranked IDs and the selected public subset distinct."""

    bench: str
    config: dict
    ranked: list[str]
    available: list[str]
    recipe: dict
    release: str
    hf_cases: dict = field(default_factory=dict)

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
        """Select the upstream recipe rows needed for the local check."""
        datasets = self.recipe.get("datasets", {})
        return {case: datasets[case] for case in self.cases if case in datasets}

    @property
    def hf_selected(self) -> list[str]:
        """Select the HF-hosted cases needed for the local check."""
        return [case for case in self.cases if case in self.hf_cases]

    @property
    def archived_hf_cases(self) -> list[str]:
        """Return upstream recipe cases that rely on HF-archived source files."""
        return [
            name
            for name, row in self.rows.items()
            if any(sha in rebuild.ARCHIVED for sha in row["source_sha256"])
        ]

    def transfer(self) -> tuple[str, int]:
        """Return the default source label and deduplicated transfer size."""
        upstream_sizes = {
            url: size
            for row in self.rows.values()
            for url, size, sha in zip(
                row["source_urls"],
                row["source_bytes"],
                row["source_sha256"],
                strict=True,
            )
            if sha not in rebuild.ARCHIVED
        }
        hf_names = list(dict.fromkeys([*self.hf_selected, *self.archived_hf_cases]))
        hf_objs = hf_data.transfer_objects(self.bench, hf_names)
        hf_bytes = sum({sha: size for size, sha in hf_objs.values()}.values())
        upstream_bytes = sum(upstream_sizes.values())
        if upstream_sizes and hf_objs:
            return "Upstream + HF", upstream_bytes + hf_bytes
        if hf_objs:
            return "Hugging Face", hf_bytes
        if upstream_sizes:
            return "Original sources", upstream_bytes
        return "Development only", 0


def panels(category: str | None) -> list[Panel]:
    """Project the policy tiers onto reviewed releases and vetted recipes."""
    configs = datamap.bench_configs()
    if category is not None and category not in configs:
        raise ValueError(f"unknown category {category!r}, run nbb data list")
    tiers = selfscore.read_core_tiers(ROOT / "config/policy.yaml")
    manifest = hf_data.load_manifest()
    result = []
    for bench in [category] if category else configs:
        config = configs[bench]
        ranked = selfscore.core_dataset_names(config, tiers, include_internal=True)
        recipe = distribution.recipe_for(bench)
        hosted = hf_data.hf_cases_for(bench, manifest=manifest)
        release = config["bench"].get("data_release", "")
        available = distribution.local_cases(config, ranked, recipe, hf_cases=hosted)
        panel = Panel(bench, config, ranked, available, recipe, release, hosted)
        if recipe and panel.rows:
            rebuild.stage_definition(bench, recipe, panel.rows)
        result.append(panel)
    return result


def describe(panel: Panel) -> None:
    """Print explicit case IDs for a single category, including any omissions."""
    missing = [name for name in panel.ranked if name not in panel.available]
    if panel.available:
        print("Local check fixture", panel.cases[0])
    print("Available ranked IDs", ",".join(panel.available) or "none")
    print("Missing ranked IDs", ",".join(missing) or "none")
    if panel.rows:
        print("Original sources", "kit/recipes/public-rebuild-recipes.json")
    if panel.hf_selected or panel.archived_hf_cases:
        manifest = hf_data.load_manifest()
        repo_id = manifest.get("repo_id", "DOEJGI/biocode-arena-reference")
        commit = str(manifest.get("commit", ""))[:12]
        print("Hugging Face", f"{repo_id}@{commit}")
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


def check_bam_manifest(path: Path) -> None:
    """Require a binning BAM list referencing local BAM/BAI files or '-'."""
    lines = [
        line.strip()
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    if not lines:
        raise ValueError(f"empty BAM manifest at {path}")
    if lines == ["-"]:
        return
    base = path.parent.resolve()
    for rel in lines:
        rel_path = Path(rel)
        if rel_path.is_absolute() or ".." in rel_path.parts:
            raise ValueError(f"unsafe BAM path {rel!r} in {path}")
        bam = (base / rel_path).resolve()
        if not bam.is_relative_to(base) or not bam.is_file() or bam.suffix != ".bam":
            raise ValueError(f"missing BAM {rel!r} in {path}")
        with gzip.open(bam, "rb") as stream:
            if stream.read(4) != b"BAM\x01":
                raise ValueError(f"invalid BAM header at {bam}")
        if not bam.with_name(bam.name + ".bai").is_file():
            raise ValueError(f"missing BAM index for {bam}")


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
    elif path.name == "depth.tsv":
        with path.open("r", encoding="utf-8", errors="ignore") as stream:
            if "\t" in stream.readline(65536):
                return
    elif path.name == "bams":
        check_bam_manifest(path)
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
            check_evaluator(
                panel.bench,
                directory,
                truth / directory.relative_to(base),
                config=panel.config,
            )


def _check_phylo_evaluator(
    directory: Path, paired: Path, config: dict | None = None
) -> None:
    """Check phylogeny evaluator files across empirical, JGI, and embedded layouts."""
    if directory.parent.name == "published-hard-empirical-phylogenies":
        for file in ("true.nwk", "critical-groups.json"):
            if not (paired / file).is_file():
                raise ValueError(f"missing evaluator file {paired / file}")
        return
    if directory.name.startswith("jgi-"):
        for file in ("true.nwk", "focal.json"):
            if not (paired / file).is_file():
                raise ValueError(f"missing evaluator file {paired / file}")
        cfg = config or distribution.configuration("phylo")
        for sidecar in (
            cfg.get("datasets", {}).get(directory.name, {}).get("sidecars", ())
        ):
            if not (directory / sidecar).is_file():
                raise ValueError(f"missing sidecar {directory / sidecar}")
        return
    if not any(
        path.is_file()
        for path in (
            directory / "truth/true.nwk",
            directory / "true.nwk",
            paired / "true.nwk",
        )
    ):
        raise ValueError(f"missing reference tree in {directory}")


def check_evaluator(
    bench: str, directory: Path, paired: Path, *, config: dict | None = None
) -> None:
    """Check evaluator layout, including trees stored beside their alignments."""
    if bench == "phylo":
        _check_phylo_evaluator(directory, paired, config)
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


def install(panel: Panel, root: Path) -> None:
    """Run the verified upstream/HF installer for one category."""
    source_label, size = panel.transfer()
    print(
        f"Installing {panel.bench} in {root} "
        f"({source_label}, {hf_data.human_size(size)})",
        flush=True,
    )
    env_name = panel.config["bench"]["env"] if panel.rows else "default"
    subprocess.run(
        [
            "pixi",
            "run",
            "--locked",
            "-e",
            env_name,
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


def show_table(selection: list[Panel]) -> None:
    """Print the same transfer sizes as the guide shipped with the kit."""
    print(
        "| Category | Scorer | Default download | Data version | Transfer | "
        "Ranked IDs available |"
    )
    print("| --- | --- | --- | --- | ---: | ---: |")
    recipe_id = rebuild.digest(rebuild.RECIPES / "public-rebuild-recipes.json")[:12]
    hf_commit = str(hf_data.load_manifest().get("commit", ""))[:12]
    for panel in selection:
        source, size = panel.transfer()
        version = panel.config["bench"]["scoring_version"]
        if source in {"Hugging Face", "Upstream + HF"} and hf_commit:
            pin = hf_commit
        else:
            pin = recipe_id
        label = f"`{pin}`" if panel.available else "Pending"
        print(
            f"| `{panel.bench}` | {version} | {source} | {label} | "
            f"{hf_data.human_size(size)} | {panel.coverage} |"
        )


def _elapsed(start: float) -> str:
    """Format a completed transfer or check, including hours for long installs."""
    minutes, seconds = divmod(round(time.monotonic() - start), 60)
    hours, minutes = divmod(minutes, 60)
    prefix = f"{hours}h " if hours else ""
    return f"{prefix}{minutes}m {seconds:02d}s"


def check_panel(panel: Panel, root: Path, *, action: str) -> None:
    """Check a dedicated root before any writes and verify the installed data."""
    start = time.monotonic()
    if not panel.available:
        raise ValueError(f"upstream recipe for {panel.bench} is pending")
    rebuild.check_operator_overlap(root)
    marker = (root / rebuild.MARKER).is_file()
    manifests = root / ".nbb/manifests"
    if any(manifests.glob("*.json")):
        raise ValueError(
            f"old prepared bundle at {root}; remove it or pass a fresh --output "
            f"directory to nbb data install {panel.bench}"
        )
    if action == "verify" and not marker:
        raise ValueError(
            f"no installed data at {root}. Run nbb data install {panel.bench}"
        )
    if not (panel.rows or panel.hf_selected):
        raise ValueError(
            f"no such public source for {panel.bench}. Run nbb data list {panel.bench}"
        )
    if action == "install":
        install(panel, root)
    rebuild.validate_destination(root)
    if not rebuild.check_cases(
        panel.bench,
        panel.recipe,
        panel.rows,
        root,
        require_prepared=True,
        hf_names=panel.hf_selected,
    ):
        raise ValueError("public recipe, archive, or HF checksum mismatch")
    check_layout(panel, root)
    describe(panel)
    source_label, _ = panel.transfer()
    print(
        f"{panel.bench} verified {panel.coverage} ranked IDs "
        f"({source_label.lower()}, local receipt) in {_elapsed(start)}",
        flush=True,
    )


def _select_panels(args: argparse.Namespace) -> tuple[str, list[Panel]]:
    """Resolve and validate requested categories for install or verify."""
    categories = list(dict.fromkeys(args.categories))
    if not categories:
        raise ValueError("select one or more categories, or run nbb data list")
    if "all" in categories and len(categories) != 1:
        raise ValueError("use 'all' alone or name individual categories")
    selected = (
        panels(None)
        if categories == ["all"]
        else [panels(cat)[0] for cat in categories]
    )
    if len(selected) > 1 and args.output is None and os.environ.get("NBB_DATA"):
        raise ValueError(
            "NBB_DATA selects a single category. Unset it or pass --output DIR "
            "for multiple categories."
        )
    for panel in selected:
        if not panel.available:
            raise ValueError(
                f"{panel.bench}: no public benchmark datasets available yet"
            )
    return ",".join(categories), selected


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
            else:
                total = sum(panel.transfer()[1] for panel in selection)
                print(f"Total source download: {hf_data.human_size(total)}")
            return 0

        start = time.monotonic()
        label, selected = _select_panels(args)
        output = args.output
        roots = {
            panel.bench: (
                output.expanduser() / panel.bench
                if output
                else data_dir(bench=panel.bench)
            ).resolve()
            for panel in selected
        }
        for index, panel in enumerate(selected, start=1):
            label = panel.bench
            if len(selected) > 1:
                print(f"[{index}/{len(selected)}] {label}", flush=True)
            check_panel(panel, roots[label], action=args.action)
        if len(selected) > 1:
            count = sum(len(panel.available) for panel in selected)
            print(
                f"Verified {count} ranked datasets across {len(selected)} categories "
                f"in {_elapsed(start)}"
            )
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
