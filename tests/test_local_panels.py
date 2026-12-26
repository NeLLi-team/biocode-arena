"""Keep the public install, local score and contributor guides on the same cases."""

import argparse
import gzip
import importlib.util
import re
import shlex
from pathlib import Path

import pytest

from benches.assembly import sparse_index
from kit.recipes import rebuild
from nbb import cli, distribution, hf_data, public_data, runner, selfscore, submission
from nbb.paths import ROOT

PANELS = public_data.panels(None)
TIERS = selfscore.read_core_tiers(ROOT / "config/policy.yaml")


def test_category_guides_match_installer() -> None:
    """Keep both coverage tables and the listed transfer sizes current."""
    readme = (ROOT / "README.md").read_text()
    guide = (ROOT / "docs/datasets.md").read_text()
    for panel in PANELS:
        label = f"`{panel.bench}` | **{panel.coverage}** ·"
        assert readme.count(label) == guide.count(label) == 1
        assert f"](benches/{panel.bench}/README.md)" in readme
        if panel.available:
            source, size = panel.transfer()
            source = "Prepared archive" if source == "Prepared" else source
            assert f"{label} {source} · {cli._human_size(size)} |" in guide
    local = sum(len(panel.available) for panel in PANELS)
    ranked = sum(len(panel.ranked) for panel in PANELS)
    assert f"{local} of {ranked} ranked datasets" in guide
    for page in ("README.md", "AGENTS.md", "docs/datasets.md"):
        path = ROOT / page
        for link in re.findall(r"\]\(([^)]+)\)", path.read_text()):
            if not link.startswith(("https://", "#")):
                assert (path.parent / link.partition("#")[0]).is_file()


def make_install(panel: public_data.Panel, root: Path) -> None:
    """Set up tiny stand-ins for the files the installer hands to the runner."""
    cases = {}
    for name in panel.cases:
        inputs = root / "processed" / panel.bench / name
        inputs.mkdir(parents=True)
        for item in panel.config["bench"]["run_inputs"]:
            (inputs / item).write_text("fixture")
        answers = root / "private" / panel.bench / name
        answers.mkdir(parents=True)
        (answers / "test").write_text("fixture")
        if panel.recipe or panel.hf_selected:
            cases[f"{panel.bench}/{name}"] = rebuild.prepared_files(
                root, panel.bench, name
            )
    if cases:
        marker = root / rebuild.MARKER
        marker.parent.mkdir()
        rebuild.write_marker(marker, cases)


@pytest.mark.parametrize("panel", PANELS, ids=lambda panel: panel.bench)
def test_install_check_and_validation_agree(panel, tmp_path, monkeypatch) -> None:
    """Every local case must resolve from the install and appear in the report."""
    bench, config = panel.bench, panel.config
    root = tmp_path / bench
    monkeypatch.setenv("NBB_DATA", str(root))
    monkeypatch.delenv("NBB_INTERNAL_DATA", raising=False)
    if not panel.available:
        with pytest.raises(ValueError, match="no ranked datasets"):
            cli._core_names(bench, config)
        assert submission._self_test_problems(
            {"self_test": {}}, tmp_path / "tool", config
        )
        return
    make_install(panel, root)
    names = cli._core_names(bench, config)
    assert names == panel.available
    assert set(cli._policy_core_classes(bench, names)) == set(names)
    assert selfscore.public_matches_official(config, TIERS) == (
        names == panel.ranked and bench != "homology"
    )
    selected = runner.select_datasets(
        argparse.Namespace(bench=bench, datasets=",".join(names)), config
    )
    assert [(name, inputs, truth) for name, inputs, truth, *_ in selected] == [
        (name, root / "processed" / bench / name, root / "private" / bench / name)
        for name in names
    ]
    rows = [
        {
            "dataset": name,
            "status": "ok",
            "metric_key": config["datasets"][name].get(
                "primary_metric", config["bench"]["primary_metric"]
            ),
            "metric": 0.75,
            "wall": 1.0,
            "peak_gb": 0.5,
        }
        for name in names
    ]
    tool = tmp_path / "tool"
    tool.mkdir()
    (tool / "run.sh").write_text("#!/bin/sh\n")
    report = selfscore.build_self_test(
        config,
        tool,
        "1c-1g@local",
        rows,
        nbb_commit=None,
        data_manifests={},
        enforced=False,
        core_names=names,
    )
    descriptor = {"self_test": report}
    assert not submission._self_test_problems(descriptor, tool, config)
    intake = selfscore.core_dataset_names(config, TIERS)
    has_local_warning = any(
        "Local report only" in note
        for note in submission.warnings(descriptor, tool, bench)
    )
    assert has_local_warning == (names != intake)
    report["datasets"].pop(names[-1])
    problems = submission._self_test_problems(descriptor, tool, config)
    assert any(f"missing core dataset {names[-1]}" in msg for msg in problems)


def test_local_cases_require_a_completed_rebuild(tmp_path, monkeypatch) -> None:
    """A directory alone cannot authorize a rebuilt or unavailable case."""
    panel = public_data.panels("genecalling")[0]
    monkeypatch.setenv("NBB_DATA", str(tmp_path))
    monkeypatch.delenv("NBB_INTERNAL_DATA", raising=False)
    make_install(panel, tmp_path)
    rebuild.write_marker(tmp_path / rebuild.MARKER, {})
    with pytest.raises(ValueError, match="rebuild"):
        cli._core_names(panel.bench, panel.config)
    with pytest.raises(ValueError, match="rebuild"):
        cli._core_names(panel.bench, panel.config, "soil-metag-long")
    with pytest.raises(ValueError, match="available"):
        cli._core_names(panel.bench, panel.config, "code4")


def test_quickstart_creates_descriptor(tmp_path) -> None:
    """Exercise the example exactly as written, using a temporary tool."""
    readme = (ROOT / "README.md").read_text()
    command = readme.split("python -m nbb submission init ", 1)[1].split("```", 1)[0]
    repo = tmp_path / "my-ortho"
    tool = repo / "orthologs"
    tool.mkdir(parents=True)
    script = tool / "run.sh"
    script.write_text("#!/bin/sh\n")
    script.chmod(0o755)
    args = shlex.split(command.replace("\\\n", "").replace("~/my-ortho", str(repo)))
    with pytest.raises(SystemExit) as result:
        cli.main(["submission", "init", *args])
    assert result.value.code == 0
    assert (repo / "biocode-arena.json").is_file()


def fixture_source(bench: str, recipe: dict, rows: dict, root: Path) -> None:
    """Stand in for network and preprocessing with tiny format fixtures."""
    for name in rows:
        inputs = root / "processed" / bench / name
        truth = root / "private" / bench / name
        inputs.mkdir(parents=True, exist_ok=True)
        truth.mkdir(parents=True, exist_ok=True)
        if bench == "msa":
            (inputs / "f1").mkdir(exist_ok=True)
            (truth / "f1").mkdir(exist_ok=True)
            (inputs / "f1" / "in.fasta").write_text(">a\nACDE\n>b\nACDE\n")
            (truth / "f1" / "ref.fasta").write_text(">a\nACDE\n>b\nACDE\n")
            continue
        if bench == "phylo":
            if name == "published-hard-empirical-phylogenies":
                (inputs / "empirical-coleman").mkdir(exist_ok=True)
                (truth / "empirical-coleman").mkdir(exist_ok=True)
                (inputs / "empirical-coleman" / "msa.fasta").write_text(">T1\nAC\n")
                (truth / "empirical-coleman" / "true.nwk").write_text("(T1,T2);\n")
                (truth / "empirical-coleman" / "critical-groups.json").write_text(
                    "{}\n"
                )
            else:
                (inputs / "msa.fasta").write_text(">T1\nAC\n")
                (inputs / "truth").mkdir(exist_ok=True)
                (inputs / "truth" / "true.nwk").write_text("(T1,T2);\n")
            continue
        if bench == "genecalling":
            (inputs / "genome.fna").write_text(">fixture\n")
        else:
            (inputs / "ref.fa").write_text(">fixture\n")
        if bench == "readmapping":
            (inputs / "manifest.tsv").write_text(
                "sample\ttech\tfiles\nunit\tshort\tfixture.txt\n"
            )
            (inputs / "fixture.txt").touch()
        if bench == "variantcalling":
            (inputs / "reads.bam").write_bytes(gzip.compress(b"BAM\x01"))
            for item in ("truth.vcf.gz", "truth.vcf.gz.tbi", "confident.bed"):
                (truth / item).touch()
        else:
            (truth / "truth.tsv").touch()


def fixture_hf_install(
    bench: str,
    names: list[str],
    root: Path,
    *,
    manifest: dict | None = None,
    hash_cache: dict | None = None,
) -> dict[str, dict[str, str]]:
    """Stand in for Hugging Face downloads with tiny valid layout fixtures."""
    _ = manifest, hash_cache
    for name in names:
        inputs = root / "processed" / bench / name
        truth = root / "private" / bench / name
        inputs.mkdir(parents=True, exist_ok=True)
        truth.mkdir(parents=True, exist_ok=True)
        if bench == "msa":
            (inputs / "f1").mkdir(exist_ok=True)
            (truth / "f1").mkdir(exist_ok=True)
            (inputs / "f1" / "in.fasta").write_text(">a\nACDE\n>b\nACDE\n")
            (truth / "f1" / "ref.fasta").write_text(">a\nACDE\n>b\nACDE\n")
        elif bench == "genecalling":
            (inputs / "genome.fna").write_text(">fixture\n")
            (truth / "truth.tsv").touch()
        elif bench == "phylo":
            (inputs / "msa.fasta").write_text(">T1\nAC\n")
            if name.startswith("jgi-"):
                (truth / "true.nwk").write_text("(T1,T2);\n")
                (truth / "focal.json").write_text("{}\n")
                if name in {"jgi-medium-missing", "jgi-hard-supermatrix"}:
                    (inputs / "loci.tsv").write_text("locus\tstart\tend\nl1\t1\t2\n")
            else:
                (inputs / "truth").mkdir(exist_ok=True)
                (inputs / "truth" / "true.nwk").write_text("(T1,T2);\n")
        elif bench == "binning":
            (inputs / "contigs.fna").write_text(">c1\nACGT\n")
            (inputs / "depth.tsv").write_text("contigName\tcontigLen\nc1\t4\n")
            (inputs / "bam").mkdir(exist_ok=True)
            (inputs / "bam" / "s01.bam").write_bytes(gzip.compress(b"BAM\x01"))
            (inputs / "bam" / "s01.bam.bai").write_bytes(b"BAI\x01")
            (inputs / "bams").write_text("bam/s01.bam\n")
            (truth / "truth.tsv").write_text("contig\tgenome\n")
    return {}


@pytest.mark.parametrize(
    "bench", ["genecalling", "msa", "phylo", "readmapping", "variantcalling"]
)
def test_install_verify_check_round_trip(bench, monkeypatch, tmp_path) -> None:
    """Test public install and verify without fetching upstream content."""
    panel = public_data.panels(bench)[0]
    root = tmp_path / bench
    monkeypatch.setenv("NBB_DATA", str(root))
    monkeypatch.delenv("NBB_INTERNAL_DATA", raising=False)
    monkeypatch.setattr(rebuild, "run_recipe", fixture_source)
    monkeypatch.setattr(hf_data, "install_datasets", fixture_hf_install)
    monkeypatch.setattr(hf_data, "verify_datasets", lambda *_args, **_kw: True)
    monkeypatch.setattr(hf_data, "expected_dataset_files", lambda *_args, **_kw: {})

    def local_recipe(command, *, cwd, check):
        """Run the rebuild entry point in process to isolate the source fixture."""
        assert check
        assert cwd == ROOT
        assert command[command.index("--run") + 1] == bench
        requested = command[
            command.index("--datasets") + 1 : command.index("--data-root")
        ]
        assert requested == panel.cases
        assert command[-1] == str(root)
        rebuild.rebuild_cases(
            bench, panel.recipe, panel.rows, root, hf_names=panel.hf_selected
        )

    with monkeypatch.context() as context:
        context.setattr(public_data.subprocess, "run", local_recipe)
        assert (
            public_data.run(
                argparse.Namespace(
                    action="install", categories=[bench], output=tmp_path
                )
            )
            == 0
        )
    verify = argparse.Namespace(action="verify", categories=[bench], output=tmp_path)
    assert public_data.run(verify) == 0
    assert cli._core_names(bench, panel.config) == panel.available
    assert any(
        "Local report only" in note
        for note in submission.warnings({}, tmp_path / "tool", bench)
    )
    (root / "private" / bench / panel.available[0] / "unexpected").touch()
    assert public_data.run(verify) != 0


def test_reuse_requires_all_pinned_archives(tmp_path: Path) -> None:
    """Ordinary verification can omit raw data, but reuse must check the cache."""
    archive = tmp_path / "raw/downloads/input"
    archive.parent.mkdir(parents=True)
    archive.write_bytes(b"abc")
    pins = {
        "source_urls": ["https://example.test/input?download=1"],
        "source_sha256": [hf_data.sha256_file(archive)],
        "source_bytes": [3],
    }
    rows = {"one": pins, "two": pins}
    assert rebuild.check_archives(rows, tmp_path, require_all=True)
    archive.write_bytes(b"xyz")
    assert not rebuild.check_archives(rows, tmp_path, require_all=True)
    archive.unlink()
    assert rebuild.check_archives(rows, tmp_path)
    assert not rebuild.check_archives(rows, tmp_path, require_all=True)


def test_repeat_install_reuses_only_verified_builds(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Repeat installs skip costly work, detect tampering and honor new recipes."""
    panel = public_data.panels("readmapping")[0]
    builds = []

    def build(bench: str, recipe: dict, rows: dict, root: Path) -> None:
        builds.append(bench)
        fixture_source(bench, recipe, rows, root)

    monkeypatch.setattr(rebuild, "run_recipe", build)
    monkeypatch.setattr(rebuild, "check_archives", lambda *a, **kw: True)
    for _ in range(2):
        rebuild.rebuild_cases(panel.bench, panel.recipe, panel.rows, tmp_path)
    assert builds == ["readmapping"]
    changed = {**panel.recipe, "revision": 2}
    rebuild.rebuild_cases(panel.bench, changed, panel.rows, tmp_path)
    assert builds == ["readmapping", "readmapping"]
    (tmp_path / "processed" / panel.bench / panel.cases[0] / "ref.fa").write_text("x")
    with pytest.raises(ValueError, match="digest mismatch"):
        rebuild.rebuild_cases(panel.bench, changed, panel.rows, tmp_path)
    assert len(builds) == 2


def test_operator_selection_is_separate(tmp_path, monkeypatch) -> None:
    """An explicit benchmark data root still owns its restricted dataset IDs."""
    public = tmp_path / "public"
    operator = tmp_path / "operator"
    monkeypatch.setenv("NBB_DATA", str(public))
    monkeypatch.setenv("NBB_INTERNAL_DATA", str(operator))
    panel = public_data.panels("readmapping")[0]
    make_install(panel, public)
    make_install(panel, operator)
    name = panel.available[0]
    selected = runner.select_datasets(
        argparse.Namespace(bench=panel.bench, datasets=name), panel.config
    )
    assert selected[0][1] == operator / "processed" / panel.bench / name
    assert not cli._local_rebuild_cases(panel.bench, name)
    with pytest.raises(ValueError, match="local check"):
        cli._core_names(panel.bench, panel.config)

    other = public_data.panels("binning")[0]
    case = other.ranked[0]
    inputs = public / "processed" / other.bench / case
    inputs.mkdir(parents=True)
    for item in other.config["bench"]["run_inputs"]:
        (inputs / item).touch()
    assert cli._core_names(other.bench, other.config, case) == [case]


def test_overlapping_roots_do_not_grant_uncapped_replay(tmp_path, monkeypatch) -> None:
    """A local receipt must never relax the caps for an operator selection."""
    panel = public_data.panels("readmapping")[0]
    make_install(panel, tmp_path)
    monkeypatch.setenv("NBB_DATA", str(tmp_path))
    monkeypatch.setenv("NBB_INTERNAL_DATA", str(tmp_path))
    assert not cli._local_rebuild_cases(panel.bench, panel.available[0])
    assert cli._core_names(panel.bench, panel.config, panel.available[0]) == [
        panel.available[0]
    ]


@pytest.mark.parametrize("panel", PANELS, ids=lambda panel: panel.bench)
def test_submission_checker_reports_still_validate(panel, tmp_path) -> None:
    """Keep reports that meet the submission checker's requirements."""
    config = panel.config
    intake = [
        key
        for key, row in config["datasets"].items()
        if (row.get("tier") in TIERS or row.get("public_check"))
        and row.get("distribution", "public") == "public"
    ]
    scores = {
        key: {
            "status": "ok",
            "metric_key": config["datasets"][key].get(
                "primary_metric", config["bench"]["primary_metric"]
            ),
            "metric": 0.5,
            "wall_s": 1.0,
            "peak_gb": 1.0,
        }
        for key in intake
    }
    descriptor = {"self_test": {"datasets": scores, "quality": 50.0}}
    tool = tmp_path / "example"
    assert not submission._self_test_problems(descriptor, tool, config)
    assert not submission.warnings(descriptor, tool, panel.bench)


def test_msa_panel_membership_and_intake_with_diagnostic(tmp_path) -> None:
    """MSA exposes all six ranked panels while intake accepts extra diagnostics."""
    panel = public_data.panels("msa")[0]
    assert panel.available == [
        "balibase-rv11-rv12",
        "balibase-rv20-rv50",
        "jgi-protein-indels-v1",
        "prefab4",
        "sabre",
        "oxbench",
    ]
    intake = selfscore.core_dataset_names(panel.config, TIERS)
    rows = [
        {
            "dataset": name,
            "status": "ok",
            "metric_key": "tc",
            "metric": 0.6,
            "wall": 1.0,
            "peak_gb": 0.5,
        }
        for name in (*intake, "quantest2")
    ]
    tool = tmp_path / "align"
    tool.mkdir()
    (tool / "run.sh").write_text("#!/bin/sh\n")
    report = selfscore.build_self_test(
        panel.config,
        tool,
        "1c-1g@local",
        rows,
        nbb_commit=None,
        data_manifests={},
        enforced=False,
        core_names=intake,
    )
    descriptor = {"self_test": report}
    assert not submission._self_test_problems(descriptor, tool, panel.config)
    assert not submission.warnings(descriptor, tool, "msa")


def test_rebuild_rejects_unrecorded_existing_dataset_dir(tmp_path) -> None:
    """A marked rebuild root refuses to overwrite an unrecorded dataset dir."""
    panel = public_data.panels("msa")[0]
    root = tmp_path / "msa"
    marker = root / rebuild.MARKER
    marker.parent.mkdir(parents=True)
    rebuild.write_marker(marker, {})
    stray = root / "processed" / "msa" / "sabre" / "keep.txt"
    stray.parent.mkdir(parents=True)
    stray.write_text("user data")
    with pytest.raises(ValueError, match="unrecorded files"):
        rebuild.rebuild_cases("msa", panel.recipe, {"sabre": panel.rows["sabre"]}, root)
    assert stray.read_text() == "user data"


def test_doctor_distinguishes_local_and_full_installations(
    tmp_path, monkeypatch
) -> None:
    """A partial local panel alone cannot cover the full six-case operator panel."""
    monkeypatch.setattr(hf_data, "load_manifest", lambda path=None: {})
    panel = public_data.panels("genecalling")[0]
    public = tmp_path / "public"
    monkeypatch.delenv("NBB_INTERNAL_DATA", raising=False)
    make_install(panel, public)

    def ready():
        return cli._doctor_data_status(
            panel.bench,
            panel.config,
            public,
            policy_tiers=TIERS,
            host_cpu_datasets=None,
        )[0]

    assert ready()
    monkeypatch.setenv("NBB_INTERNAL_DATA", str(tmp_path / "operator"))
    assert not ready()


def test_standings_labels_local_comparisons_as_estimates(tmp_path, capsys) -> None:
    """A local threshold comparison cannot approve a submission."""
    feed = tmp_path / "rankings.csv"
    feed.write_text(
        "ranking,category,rank,name,combined,quality,run_time_s\n"
        "software,readmapping,1,Example,80,82,100\n"
    )
    with pytest.raises(SystemExit) as result:
        cli.main(
            [
                "standings",
                "readmapping",
                "--feed",
                str(feed),
                "--quality",
                "84",
                "--wall-s",
                "40",
            ]
        )
    assert result.value.code == 0
    output = capsys.readouterr().out
    assert "local estimate" in output
    assert "meets speed path" in output
    assert "eligible" not in output


def test_binning_hf_only_install_verify_and_bam_checks(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """HF-only binning panels install, verify, and validate BAM manifests."""
    fake_manifest = {
        "schema_version": 1,
        "repo_id": "DOEJGI/biocode-arena-reference",
        "commit": "deadbeef12345678",
        "objects": {
            "binning/dev/mini/contigs.fna": {"bytes": 10, "sha256": "a" * 64},
            "binning/panels/cal50/contigs.fna": {"bytes": 20, "sha256": "b" * 64},
        },
        "datasets": {
            "binning": {
                "dev/mini": {
                    "files": {
                        "processed/binning/dev/mini/contigs.fna": (
                            "binning/dev/mini/contigs.fna"
                        )
                    }
                },
                "il-easy-one": {
                    "files": {
                        "processed/binning/il-easy-one/contigs.fna": (
                            "binning/panels/cal50/contigs.fna"
                        )
                    }
                },
            }
        },
    }
    monkeypatch.setattr(hf_data, "load_manifest", lambda path=None: fake_manifest)
    monkeypatch.setattr(hf_data, "install_datasets", fixture_hf_install)
    monkeypatch.setattr(hf_data, "verify_datasets", lambda *_args, **_kw: True)
    monkeypatch.setattr(hf_data, "expected_dataset_files", lambda *_args, **_kw: {})
    panel = public_data.panels("binning")[0]
    assert panel.available == ["il-easy-one"]
    assert panel.transfer() == ("Hugging Face", 30)

    root = tmp_path / "binning"
    monkeypatch.setenv("NBB_DATA", str(root))
    monkeypatch.delenv("NBB_INTERNAL_DATA", raising=False)
    rebuild.rebuild_cases("binning", {}, {}, root, hf_names=panel.cases)
    assert cli._local_rebuild_cases("binning", "il-easy-one")
    assert cli._core_names("binning", panel.config) == ["il-easy-one"]
    public_data.check_layout(panel, root)

    bams = root / "processed/binning/il-easy-one/bams"
    (root / "processed/binning/il-easy-one/bam/s01.bam.bai").unlink()
    with pytest.raises(ValueError, match="missing BAM index"):
        public_data.check_bam_manifest(bams)
    bams.write_text("-\n")
    public_data.check_bam_manifest(bams)
    bams.write_text("../escape.bam\n")
    with pytest.raises(ValueError, match="unsafe BAM path"):
        public_data.check_bam_manifest(bams)


def test_assembly_hybrid_medium_guard_and_layout(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Hybrid assembly/medium-short requires both HF reads and upstream refs."""
    config = distribution.configuration("assembly")
    recipe = distribution.recipe_for("assembly")
    hf_entry = {
        "medium-short": {
            "files": {
                "processed/assembly/medium-short/manifest.tsv": "m/manifest.tsv",
                "private/assembly/medium-short/prepared.json": "m/prepared.json",
            }
        }
    }
    assert distribution.local_cases(config, ["medium-short"], recipe, hf_cases={}) == []
    assert (
        distribution.local_cases(config, ["medium-short"], {}, hf_cases=hf_entry) == []
    )
    assert distribution.local_cases(
        config, ["medium-short"], recipe, hf_cases=hf_entry
    ) == ["medium-short"]

    def install_medium_hf(
        bench: str,
        names: list[str],
        root: Path,
        *,
        manifest: dict | None = None,
        hash_cache: dict | None = None,
    ) -> dict:
        _ = manifest, hash_cache
        for name in names:
            proc = root / "processed" / bench / name
            priv = root / "private" / bench / name
            proc.mkdir(parents=True, exist_ok=True)
            priv.mkdir(parents=True, exist_ok=True)
            (proc / "reads_1.fq.gz").write_bytes(gzip.compress(b"@r1\nACGT\n+\nIIII\n"))
            (proc / "manifest.tsv").write_text(
                "sample\ttech\tfiles\ns1\tillumina\treads_1.fq.gz\n"
            )
            (priv / "prepared.json").write_text('{"read_stats": {"reads": 1}}\n')
        return {}

    def install_medium_refs(bench: str, _recipe: dict, rows: dict, root: Path) -> None:
        for name in rows:
            refs = root / "private" / bench / name / "refs"
            refs.mkdir(parents=True, exist_ok=True)
            (refs / "g0001.fna").write_text(">g0001_c0001\nACGT\n")

    monkeypatch.setattr(hf_data, "install_datasets", install_medium_hf)
    monkeypatch.setattr(rebuild, "run_recipe", install_medium_refs)
    root = tmp_path / "assembly"
    rebuild.rebuild_cases(
        "assembly",
        recipe,
        {"medium-short": recipe["datasets"]["medium-short"]},
        root,
        hf_names=["medium-short"],
    )
    assert (root / "private/assembly/medium-short/prepared.json").is_file()
    assert (root / "private/assembly/medium-short/refs/g0001.fna").is_file()
    public_data.check_evaluator(
        "assembly",
        root / "processed/assembly/medium-short",
        root / "private/assembly/medium-short",
    )


def test_phylo_evaluator_checks_all_layouts(tmp_path: Path) -> None:
    """Phylo evaluator checks empirical groups, JGI focal/loci, and embedded trees."""
    emp_dir = tmp_path / "proc/published-hard-empirical-phylogenies/empirical-kay"
    emp_priv = tmp_path / "priv/published-hard-empirical-phylogenies/empirical-kay"
    emp_dir.mkdir(parents=True)
    emp_priv.mkdir(parents=True)
    (emp_priv / "true.nwk").write_text("(T1,T2);\n")
    with pytest.raises(ValueError, match=r"critical-groups\.json"):
        public_data.check_evaluator("phylo", emp_dir, emp_priv)
    (emp_priv / "critical-groups.json").write_text("{}\n")
    public_data.check_evaluator("phylo", emp_dir, emp_priv)

    jgi_dir = tmp_path / "proc/jgi-medium-missing"
    jgi_priv = tmp_path / "priv/jgi-medium-missing"
    jgi_dir.mkdir(parents=True)
    jgi_priv.mkdir(parents=True)
    (jgi_priv / "true.nwk").write_text("(T1,T2);\n")
    (jgi_priv / "focal.json").write_text("{}\n")
    with pytest.raises(ValueError, match=r"loci\.tsv"):
        public_data.check_evaluator("phylo", jgi_dir, jgi_priv)
    (jgi_dir / "loci.tsv").write_text("locus\tstart\tend\nl1\t1\t10\n")
    public_data.check_evaluator("phylo", jgi_dir, jgi_priv)


def test_assembly_sparse_index_finds_raw_downloads(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Assembly decoy lookup includes raw/downloads from nbb data install."""
    monkeypatch.delenv("NBB_ZYMO_ARCHIVE_DIR", raising=False)
    private = tmp_path / "private/assembly/easy-short"
    private.mkdir(parents=True)
    candidates = sparse_index._zymo_archive_candidates(private)
    assert tmp_path / "raw/downloads" in candidates


def test_doctor_rejects_null_receipts_and_legacy_bundle(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Doctor rejects interrupted installs and legacy prepared bundles."""
    panel = public_data.panels("msa")[0]
    root = tmp_path / "msa"
    monkeypatch.delenv("NBB_INTERNAL_DATA", raising=False)
    make_install(panel, root)
    rebuild.write_marker(
        root / rebuild.MARKER,
        {f"msa/{name}": None for name in panel.cases},
    )
    ok, msg = cli._doctor_data_status(
        "msa", panel.config, root, policy_tiers=TIERS, host_cpu_datasets=None
    )
    assert not ok
    assert "incomplete install" in msg

    legacy = tmp_path / "legacy"
    release = panel.config["bench"]["data_release"]
    ready = legacy / ".nbb/ready" / f"{release}.json"
    ready.parent.mkdir(parents=True)
    ready.write_text("{}\n")
    ok, msg = cli._doctor_data_status(
        "msa", panel.config, legacy, policy_tiers=TIERS, host_cpu_datasets=None
    )
    assert not ok
    assert "legacy prepared bundle" in msg


def test_interrupted_hf_install_cleans_strays_and_keeps_completed_receipts(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Resuming an interrupted HF install clears strays and preserves prior cases."""
    root = tmp_path / "binning"
    marker = root / rebuild.MARKER
    marker.parent.mkdir(parents=True)
    stray = root / "processed/binning/il-easy-one/stray.txt"
    stray.parent.mkdir(parents=True)
    stray.write_text("leftover")
    rebuild.write_marker(marker, {"binning/il-easy-one": None})
    monkeypatch.setattr(hf_data, "install_datasets", fixture_hf_install)
    monkeypatch.setattr(hf_data, "expected_dataset_files", lambda *_args, **_kw: {})
    rebuild.rebuild_cases("binning", {}, {}, root, hf_names=["il-easy-one"])
    assert not stray.exists()
    recorded = rebuild.json.loads(marker.read_bytes())["cases"]
    assert recorded["binning/il-easy-one"]


def test_check_setup_reports_missing_local_rebuild_for_datasets(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Missing NBB_DATA on --core --datasets reports rebuild error, not --class."""
    tool = tmp_path / "tool"
    tool.mkdir()
    script = tool / "run.sh"
    script.write_text("#!/bin/sh\n", encoding="utf-8")
    script.chmod(0o755)
    descriptor = tmp_path / "biocode-arena.json"
    descriptor.write_text("{}\n", encoding="utf-8")
    monkeypatch.setenv("NBB_DATA", str(tmp_path / "missing-data"))
    monkeypatch.delenv("NBB_INTERNAL_DATA", raising=False)
    args = argparse.Namespace(
        bench="msa",
        tool_dir=str(tool),
        class_=None,
        core=True,
        datasets="balibase-rv11-rv12,balibase-rv20-rv50",
        report=str(descriptor),
        unenforced=False,
    )
    problem = cli._check_setup(args, tool)
    assert problem is not None
    assert "Incomplete public rebuild" in problem
    assert "NBB_DATA" in problem
    assert "--class" not in problem


def test_installed_manifest_sha256_uses_public_rebuild_receipt(tmp_path: Path) -> None:
    """Local public-rebuild installs produce a deterministic manifest digest."""
    panel = public_data.panels("msa")[0]
    assert selfscore.installed_manifest_sha256(panel.config, tmp_path) is None
    marker = tmp_path / rebuild.MARKER
    marker.parent.mkdir(parents=True)
    rebuild.write_marker(marker, {"msa/dev/mini": None})
    assert selfscore.installed_manifest_sha256(panel.config, tmp_path) is None
    rebuild.write_marker(marker, {"msa/dev/mini": {"processed/msa/dev/mini/f": "a"}})
    digest = selfscore.installed_manifest_sha256(panel.config, tmp_path)
    assert isinstance(digest, str)
    assert len(digest) == 64
    assert all(ch in "0123456789abcdef" for ch in digest)


def test_doctor_env_status_supports_binning_cpu_and_variantcalling_happy(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """doctor accepts binning-cpu on CPU hosts and checks variantcalling-happy."""
    monkeypatch.setattr(cli, "ROOT", tmp_path)
    envs = tmp_path / ".pixi" / "envs"
    ok, msg = cli._doctor_env_status("binning", "binning", has_cuda=False)
    assert not ok
    assert "pixi install --locked -e binning-cpu" in msg
    ok_cuda, msg_cuda = cli._doctor_env_status("binning", "binning", has_cuda=True)
    assert not ok_cuda
    assert "pixi install --locked -e binning" in msg_cuda
    (envs / "binning-cpu/bin").mkdir(parents=True)
    assert not cli._doctor_env_status("binning", "binning", has_cuda=False)[0]
    (envs / "binning-cpu/bin/python").symlink_to("/usr/bin/true")
    ok_cpu, msg_cpu = cli._doctor_env_status("binning", "binning", has_cuda=False)
    assert ok_cpu
    assert "binning-cpu" in msg_cpu

    (envs / "variantcalling/bin").mkdir(parents=True)
    (envs / "variantcalling/bin/python").symlink_to("/usr/bin/true")
    ok_vc, msg_vc = cli._doctor_env_status(
        "variantcalling", "variantcalling", has_cuda=False
    )
    assert not ok_vc
    assert "variantcalling-happy" in msg_vc
    (envs / "variantcalling-happy/bin").mkdir(parents=True)
    (envs / "variantcalling-happy/bin/python").symlink_to("/usr/bin/true")
    ok_vc2, msg_vc2 = cli._doctor_env_status(
        "variantcalling", "variantcalling", has_cuda=False
    )
    assert ok_vc2
    assert msg_vc2 == "env installed"


def test_doctor_data_status_reports_local_receipt_verified(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Verified public rebuild installs report local receipt instead of raw pins."""
    panel = public_data.panels("phylo")[0]
    make_install(panel, tmp_path)
    monkeypatch.delenv("NBB_INTERNAL_DATA", raising=False)
    ok, msg = cli._doctor_data_status(
        "phylo", panel.config, tmp_path, policy_tiers=TIERS, host_cpu_datasets=None
    )
    assert ok
    assert "local receipt verified" in msg
    assert "raw rebuild pins" not in msg


def test_submission_warnings_include_actionable_dataset_hints(tmp_path: Path) -> None:
    """Local-only warnings name exact --datasets flags or expected intake fixtures."""
    tool = tmp_path / "tool"
    tool.mkdir()
    (tool / "run.sh").write_text("#!/bin/sh\n", encoding="utf-8")
    phylo_notes = submission.warnings({"self_test": {}}, tool, "phylo")
    assert any(
        "Local report only." in note and "--datasets sate-1000M1,ft2-aa1250" in note
        for note in phylo_notes
    )
    gc_notes = submission.warnings({"self_test": {}}, tool, "genecalling")
    assert any(
        "Local report only." in note and "startlink-k12" in note for note in gc_notes
    )


def test_builder_tag_is_not_a_reasoning_effort() -> None:
    """Model size tags like qwen3:32b stay in model while trailing effort parses."""
    assert cli._builder("qwen3:32b") == {"model": "qwen3:32b", "effort": None}
    assert cli._builder("qwen3:32b:high") == {"model": "qwen3:32b", "effort": "high"}
    assert cli._builder("gpt-6.3-astra:xhigh") == {
        "model": "gpt-6.3-astra",
        "effort": "xhigh",
    }


def test_standings_json_respects_top_and_targets(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """standings --json slices by --top when given and attaches --targets."""
    feed = tmp_path / "rankings.csv"
    feed.write_text(
        "ranking,category,rank,name,kind,model,effort,combined,quality,speed,run_time_s\n"
        "software,msa,1,Leader,ai,model-a,high,90.0,80.0,80.0,100.0\n"
        "software,msa,2,RunnerUp,ai,model-b,high,85.0,78.0,75.0,120.0\n",
        encoding="utf-8",
    )
    with pytest.raises(SystemExit) as stop:
        cli.main(
            [
                "standings",
                "msa",
                "--feed",
                str(feed),
                "--top",
                "1",
                "--targets",
                "--json",
            ]
        )
    assert stop.value.code == 0
    payload = rebuild.json.loads(capsys.readouterr().out)
    assert len(payload["rows"]) == 1
    assert payload["rows"][0]["label"].startswith("Leader")
    assert payload["targets"]["best_quality"] == 80.0
    assert payload["targets"]["speed_path_max_wall_s"] == 50.0

    with pytest.raises(SystemExit) as stop_all:
        cli.main(["standings", "msa", "--feed", str(feed), "--json"])
    assert stop_all.value.code == 0
    payload_all = rebuild.json.loads(capsys.readouterr().out)
    assert len(payload_all["rows"]) == 2
    assert "targets" not in payload_all


def test_readmapping_merge_bams_batches_under_open_file_limit(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Batched BAM merging never exceeds batch_size open files and cleans up temps."""
    path = ROOT / "benches" / "readmapping" / "workflow" / "02_prepare.py"
    spec = importlib.util.spec_from_file_location("rm_prepare", path)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)

    work = tmp_path / "work"
    work.mkdir()
    bams = []
    for idx in range(12):
        bam = tmp_path / f"sd_{idx:04d}.bam"
        bam.write_text(f"bam-{idx}\n", encoding="utf-8")
        bams.append(bam)

    calls: list[list[str]] = []

    def fake_run(program: str, argv: list[str], **_kw: object) -> None:
        assert program == "samtools"
        assert argv[:3] == ["merge", "-f", "-b"]
        fofn = Path(argv[3])
        out = Path(argv[4])
        inputs = fofn.read_text(encoding="utf-8").splitlines()
        assert 1 <= len(inputs) <= 3
        calls.append(inputs)
        merged = "".join(Path(item).read_text(encoding="utf-8") for item in inputs)
        out.write_text(merged, encoding="utf-8")

    monkeypatch.setattr(module, "run_program", fake_run)
    output = work / "subreads.bam"
    module._merge_bams(bams, output, work, batch_size=3)
    assert len(calls) == 6  # r0: 4x3 -> 4; r1: 3 + carry 1 -> 2; final: 2 -> 1
    assert output.read_text(encoding="utf-8") == "".join(
        f"bam-{idx}\n" for idx in range(12)
    )
    assert not list(work.glob("subreads.r*.bam"))
