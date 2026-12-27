"""Hygiene, version, CLI, recipe, and standings tests for BioCode Arena v1.0."""

from __future__ import annotations

import argparse
import subprocess
import sys
import tomllib
from pathlib import Path

import pytest

import nbb
from nbb import cli, standings

ROOT = Path(__file__).resolve().parents[1]
EXPECTED_BENCHES = {
    "assembly",
    "binning",
    "genecalling",
    "homology",
    "msa",
    "orthologs",
    "phylo",
    "readmapping",
    "variantcalling",
}


def test_version_is_1_0():
    assert nbb.__version__ == "1.0.0"
    pyproj = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    pixi = tomllib.loads((ROOT / "pixi.toml").read_text(encoding="utf-8"))
    assert pyproj["project"]["version"] == "1.0.0"
    assert pixi["workspace"]["version"] == "1.0.0"
    done = subprocess.run(
        [sys.executable, "-m", "nbb", "--version"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert done.returncode == 0
    assert done.stdout.strip() == "nbb 1.0.0"


def test_public_repo_structure():
    assert (ROOT / "AGENTS.md").is_file()
    benches = {p.parent.name for p in ROOT.glob("benches/*/bench.toml")}
    assert benches == EXPECTED_BENCHES
    for bench in EXPECTED_BENCHES:
        assert (ROOT / "benches" / bench / "README.md").is_file()
        assert not (ROOT / "benches" / bench / "TASK.md").exists()
        assert not (ROOT / "benches" / bench / "execution-profiles.json").exists()
    for absent in (
        "website",
        ".agents",
        "tasks",
        "KIT_SOURCE",
        "development-sha256.json",
        "benches/clustering",
    ):
        assert not (ROOT / absent).exists(), f"unexpected path present: {absent}"
    assert not list(ROOT.glob("benches/*/work"))
    assert (ROOT / "config/policy.yaml").is_file()
    assert (ROOT / "assets/workflow.svg").is_file()


def test_public_cli_exposes_only_benchmark_subcommands():
    class _Stop(Exception):
        pass

    captured = {}
    orig = argparse.ArgumentParser.parse_args

    def grab(self, *args, **kwargs):
        captured["parser"] = self
        raise _Stop

    argparse.ArgumentParser.parse_args = grab
    try:
        cli.main([])
    except _Stop:
        pass
    finally:
        argparse.ArgumentParser.parse_args = orig

    sub = next(
        a for a in captured["parser"]._actions if isinstance(a, argparse._SubParsersAction)
    )
    assert set(sub.choices) == {
        "data",
        "fetch",
        "baseline",
        "check",
        "standings",
        "submission",
        "doctor",
    }


def test_data_list_and_doctor_run_offline(capsys):
    with pytest.raises(SystemExit) as stop:
        cli.main(["data", "list"])
    assert stop.value.code == 0
    out = capsys.readouterr().out
    for bench in EXPECTED_BENCHES:
        assert f"`{bench}`" in out

    # doctor exits 0 or 2 depending on host cgroup delegation, never crashes.
    with pytest.raises(SystemExit) as doc_stop:
        cli.main(["doctor", "msa"])
    assert doc_stop.value.code in (0, 2)
    doc_out = capsys.readouterr().out
    assert "doctor verdict:" in doc_out
    assert "agent backend" not in doc_out


def test_rebuild_recipes_verify_offline(tmp_path):
    done = subprocess.run(
        [sys.executable, str(ROOT / "kit/recipes/rebuild.py"), "--check", "--data-root", str(tmp_path)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert done.returncode == 0, done.stdout + done.stderr


def test_csv_standings_and_two_path_listing_criteria():
    sample_csv = """\
ranking,category,rank,name,kind,model,effort,combined,quality,speed,run_time_s
model,all,1,ModelA,model,model-a,max,75.0,75.0,75.0,100.0
software,msa,,Leading SOTA,reference,,,66.9,68.6,50.0,75898.5
software,msa,1,FastTool,ai,builder-x,high,90.0,78.9,80.0,100.0
software,msa,2,SlowTool,ai,builder-y,,88.0,95.0,40.0,200.0
software,msa,3,QuickBase,sota,,,70.0,80.0,95.0,25.0
"""
    parsed = standings.parse_rankings_csv(sample_csv, "msa")
    rows = parsed["rows"]
    assert len(rows) == 3
    assert rows[2]["kind"] == "established"
    assert standings.submission_quality_floor(rows) == pytest.approx(71.01)
    targets = standings.admission_targets(rows)
    assert targets is not None
    assert targets["speed_path_min_quality"] == pytest.approx(71.01)
    assert targets["speed_path_max_wall_s"] == 50
    assert targets["quality_path_min_quality"] == pytest.approx(82.845)
    assert targets["quality_path_max_wall_s"] == 100
    assert standings.meets_listing_criteria(71.01, 50, rows)[0]
    assert standings.meets_listing_criteria(82.845, 100, rows)[0]
    assert not standings.meets_listing_criteria(71, 50, rows)[0]
    assert not standings.meets_listing_criteria(81, 50.01, rows)[0]
    assert not standings.meets_listing_criteria(100, 100.01, rows)[0]
    assert not standings.meets_listing_criteria(101, 10, rows)[0]
    assert not standings.meets_listing_criteria(100, None, rows)[0]
    assert not standings.meets_listing_criteria(100, 1, rows[1:])[0]
    rows[0]["wall_s"] = None
    assert standings.submission_quality_floor(rows) == 71.01
    assert not standings.meets_listing_criteria(100, 1, rows)[0]


@pytest.mark.parametrize(
    ("leader", "target", "qualifies"),
    [(80, 84, True), (99, 100, True), (100, 100, False), (0, 0, False)],
)
def test_quality_path_requires_gain(
    leader: float, target: float, *, qualifies: bool
) -> None:
    """A capped target still needs a strict gain at equal runtime."""
    rows = [{"rank": 1, "quality": leader, "wall_s": 100}]
    assert standings.meets_listing_criteria(target, 100, rows)[0] is qualifies
    assert not standings.meets_listing_criteria(target - 0.001, 100, rows)[0]
    assert not standings.meets_listing_criteria(target - 1e-10, 100, rows)[0]
    assert standings.meets_listing_criteria(target, 50, rows)[0]


def test_tied_leaders_use_the_published_order() -> None:
    """Keep the first published row even if the other name sorts first."""
    text = (
        "ranking,category,rank,name,combined,quality,run_time_s\n"
        "software,msa,1,Zebra,80,80,100\n"
        "software,msa,1,Apple,80,81,125\n"
    )
    rows = standings.parse_rankings_csv(text, "msa")["rows"]
    targets = standings.admission_targets(rows)
    assert targets is not None
    assert targets["best_quality"] == 80


def test_standings_cli_shows_exact_targets(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """Show targets and compare measurements against the Combined leader."""
    feed = tmp_path / "ranking.csv"
    feed.write_text(
        "ranking,category,rank,name,combined,quality,run_time_s\n"
        "software,orthologs,1,Leader,80,78.9,100.1\n"
        "software,orthologs,2,Other,70,98,10\n"
    )
    with pytest.raises(SystemExit) as stop:
        cli.main(
            [
                "standings",
                "orthologs",
                "--feed",
                str(feed),
                "--targets",
                "--quality",
                "71.01",
                "--wall-s",
                "50.05",
            ]
        )
    assert stop.value.code == 0
    output = capsys.readouterr().out
    assert "speed path: quality >= 71.01 and wall_s <= 50.05s" in output
    assert "quality path: quality >= 82.845 and wall_s <= 100.1s" in output
    assert "meets speed path" in output


def test_no_private_website_manuscript_or_agent_leaks():
    forbidden = (
        "/home/fschulz",
        "/clusterfs/",
        "biocode-arena-downloads.netrc",
        "biocode-arena-downloads.newlineages.com",
        "NBB_DOWNLOAD_NETRC",
        "NBB_FULL_NETRC",
        "biocode-arena-bot",
        "bester-agentdash",
        "dori:ln009",
        "SKILL.md",
        "CODEX_HOME",
        "CLAUDE_CONFIG_DIR",
        "In agent mode",
        "Pre-publication",
        "preregistration",
        "cborg-coder-ultra",
        "claude-fable",
        "website/leaderboard-policy.yaml",
        "website/catalog.json",
        "website/standings.js",
    )
    # Prune before walking large installations on network filesystems.
    for directory, subdirs, files in ROOT.walk():
        skip = {".git", ".pixi"}
        if directory == ROOT:
            skip.update({"data", "work"})
        subdirs[:] = [name for name in subdirs if name not in skip]
        for name in files:
            path = directory / name
            if name in skip or path == Path(__file__) or not path.is_file():
                continue
            if path.suffix in {".svg", ".lock", ".png", ".gz", ".tar"}:
                continue
            text = path.read_text(encoding="utf-8", errors="ignore")
            for token in forbidden:
                assert token not in text, (
                    f"forbidden token {token!r} in {path.relative_to(ROOT)}"
                )
            assert "nelli-bio-bench" not in text, (
                f"stale 'nelli-bio-bench' reference in {path.relative_to(ROOT)}"
            )
