"""Keep the public install, local score and contributor guides on the same cases."""

import argparse
import gzip
import re
import shlex
from pathlib import Path

import pytest

from kit.recipes import rebuild
from nbb import cli, public_data, runner, selfscore, submission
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
        if panel.recipe:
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
    assert selfscore.public_matches_official(config, TIERS) == (names == panel.ranked)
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
    with pytest.raises(ValueError, match="available"):
        cli._core_names(panel.bench, panel.config, "soil-metag-long")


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
        inputs.mkdir(parents=True)
        truth.mkdir(parents=True)
        if bench == "msa":
            (inputs / "f1").mkdir()
            (truth / "f1").mkdir()
            (inputs / "f1" / "in.fasta").write_text(">a\nACDE\n>b\nACDE\n")
            (truth / "f1" / "ref.fasta").write_text(">a\nACDE\n>b\nACDE\n")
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


@pytest.mark.parametrize(
    "bench", ["genecalling", "msa", "readmapping", "variantcalling"]
)
def test_install_verify_check_round_trip(bench, monkeypatch, tmp_path) -> None:
    """Test public install and verify without fetching upstream content."""
    panel = public_data.panels(bench)[0]
    root = tmp_path / bench
    monkeypatch.setenv("NBB_DATA", str(root))
    monkeypatch.delenv("NBB_INTERNAL_DATA", raising=False)
    monkeypatch.setattr(rebuild, "run_recipe", fixture_source)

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
        rebuild.rebuild_cases(bench, panel.recipe, panel.rows, root)

    with monkeypatch.context() as context:
        context.setattr(public_data.subprocess, "run", local_recipe)
        assert (
            public_data.run(
                argparse.Namespace(
                    action="install", categories=[bench], output=tmp_path, source=None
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
    """MSA exposes five local panels while intake accepts extra diagnostics."""
    panel = public_data.panels("msa")[0]
    assert panel.available == [
        "balibase-rv11-rv12",
        "balibase-rv20-rv50",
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
    """The four local fixtures alone cannot cover the six-case reference panel."""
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
