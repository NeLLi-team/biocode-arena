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


def test_repo_structure_has_no_website_manuscript_or_agent_files():
    benches = {p.parent.name for p in ROOT.glob("benches/*/bench.toml")}
    assert benches == EXPECTED_BENCHES
    for bench in EXPECTED_BENCHES:
        assert (ROOT / "benches" / bench / "README.md").is_file()
        assert not (ROOT / "benches" / bench / "TASK.md").exists()
        assert not (ROOT / "benches" / bench / "execution-profiles.json").exists()
    for absent in (
        "website",
        "AGENTS.md",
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
    sample_csv = "\n".join(
        [
            "ranking,category,rank,name,kind,model,developer,effort,combined,quality,speed,run_time_s",
            "model,all,1,ModelA,model,model-a,Org,max,75.0,75.0,75.0,100.0",
            "software,msa,,Leading SOTA,reference,,,,66.9,68.6,50.0,75898.5",
            "software,msa,1,FastTool,ai,builder-x,Org,high,90.0,95.0,80.0,100.0",
            "software,msa,2,SlowTool,ai,builder-y,Org,,88.0,95.0,40.0,200.0",
            "software,msa,3,QuickBase,sota,,,,70.0,80.0,95.0,25.0",
        ]
    )
    parsed = standings.parse_rankings_csv(sample_csv, "msa")
    rows = parsed["rows"]
    assert len(rows) == 3
    assert rows[2]["kind"] == "established"
    targets = standings.admission_targets(rows)
    assert targets is not None
    assert targets["speed_path_min_quality"] == pytest.approx(85.5)
    assert targets["speed_path_max_wall_s"] == pytest.approx(5.0)
    assert targets["quality_path_min_quality"] == pytest.approx(95.5)
    assert targets["quality_path_max_wall_s"] == pytest.approx(100.0)
    assert standings.meets_listing_criteria(86.0, 4.9, rows)[0]
    assert not standings.meets_listing_criteria(86.0, 6.0, rows)[0]
    assert standings.meets_listing_criteria(95.5, 100.0, rows)[0]
    assert not standings.meets_listing_criteria(96.0, 101.0, rows)[0]
    assert not standings.meets_listing_criteria(80.0, 1.0, rows)[0]


def test_no_private_website_manuscript_or_agent_leaks():
    forbidden = (
        "/home/fschulz",
        "/clusterfs/",
        "biocode-arena-downloads.netrc",
        "NBB_FULL_NETRC",
        "biocode-arena-bot",
        "bester-agentdash",
        "dori:ln009",
        "AGENTS.md",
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
    for path in ROOT.rglob("*"):
        if not path.is_file() or ".git" in path.parts or ".pixi" in path.parts:
            continue
        if path.suffix in {".svg", ".lock", ".png", ".gz", ".tar"} or path == Path(__file__):
            continue
        text = path.read_text(encoding="utf-8", errors="ignore")
        for token in forbidden:
            assert token not in text, f"forbidden token {token!r} in {path.relative_to(ROOT)}"
