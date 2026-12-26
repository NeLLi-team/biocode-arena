"""Exercise the documented local setup without network access or a GPU."""

import argparse
from pathlib import Path
from types import SimpleNamespace

import pytest

from kit.recipes import rebuild
from nbb import cli, paths, public_data, resources, runner, sandbox


def run_cli(*args: str) -> int:
    """Return the exit status that a contributor sees in the shell."""
    with pytest.raises(SystemExit) as stop:
        cli.main(list(args))
    assert isinstance(stop.value.code, int)
    return stop.value.code


@pytest.mark.parametrize("action", ["install", "verify"])
def test_all_uses_the_same_roots_as_one_category(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    action: str,
) -> None:
    """One, several and all categories should work without shell exports."""
    monkeypatch.setattr(paths, "ROOT", tmp_path)
    monkeypatch.delenv("NBB_DATA", raising=False)
    monkeypatch.delenv("NBB_DATA_CONFIG", raising=False)
    visited = {}

    def visit(panel: public_data.Panel, root: Path, *, action: str) -> None:
        assert panel.bench not in visited
        visited[panel.bench] = root

    monkeypatch.setattr(public_data, "check_panel", visit)
    ticks = iter([10, 19949])
    with monkeypatch.context() as clock:
        clock.setattr(public_data, "time", SimpleNamespace(monotonic=ticks.__next__))
        assert run_cli("data", action, "all") == 0
    assert visited == {
        panel.bench: tmp_path / "data" / panel.bench
        for panel in public_data.panels(None)
    }
    assert (
        "70 ranked datasets across 9 categories in 5h 32m 19s"
        in capsys.readouterr().out
    )
    visited.clear()
    assert run_cli("data", action, "msa") == 0
    assert visited == {"msa": paths.data_dir(bench="msa")}
    assert visited["msa"] == tmp_path / "data" / "msa"
    visited.clear()
    assert run_cli("data", action, "msa", "all") == 2
    assert not visited


def test_config_and_explicit_output(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """An explicit output base takes precedence over configured category roots."""
    config = tmp_path / "data.toml"
    config.write_text(
        'schema_version = 1\n[benchmarks.msa]\ndata_root = "one"\n'
        '[benchmarks.phylo]\ndata_root = "two"\n'
    )
    monkeypatch.setenv("NBB_DATA_CONFIG", str(config))
    monkeypatch.delenv("NBB_DATA", raising=False)
    seen = []
    monkeypatch.setattr(
        public_data, "check_panel", lambda panel, root, *, action: seen.append(root)
    )
    assert run_cli("data", "verify", "msa", "phylo") == 0
    assert seen == [tmp_path / "one", tmp_path / "two"]
    monkeypatch.setenv("NBB_DATA", str(tmp_path / "single"))
    assert run_cli("data", "verify", "msa") == 0
    assert seen[-1] == tmp_path / "single"
    assert run_cli("data", "verify", "msa", "phylo") == 2
    assert run_cli("data", "verify", "msa", "phylo", "--output", str(tmp_path)) == 0
    assert seen[-2:] == [tmp_path / "msa", tmp_path / "phylo"]
    assert paths.data_dir(bench="msa") == tmp_path / "single"


def test_incomplete_config_stops_before_any_install(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """Catch a missing later category before starting a long download."""
    config = tmp_path / "data.toml"
    config.write_text('schema_version = 1\n[benchmarks.assembly]\ndata_root = "one"\n')
    monkeypatch.delenv("NBB_DATA", raising=False)
    monkeypatch.setenv("NBB_DATA_CONFIG", str(config))
    seen = []
    monkeypatch.setattr(
        public_data, "check_panel", lambda panel, root, *, action: seen.append(root)
    )
    assert run_cli("data", "install", "assembly", "orthologs") == 2
    assert "no data_root for benchmark 'orthologs'" in capsys.readouterr().err
    assert not seen


@pytest.mark.parametrize("setting", ['benchmarks = "msa"', 'benchmarks.msa = "data"'])
def test_malformed_storage_section_reports_the_expected_table(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    setting: str,
) -> None:
    """A misplaced data root in valid TOML should yield a setup error."""
    config = tmp_path / "data.toml"
    config.write_text(f"schema_version = 1\n{setting}\n")
    monkeypatch.delenv("NBB_DATA", raising=False)
    monkeypatch.setenv("NBB_DATA_CONFIG", str(config))
    assert run_cli("data", "verify", "msa") == 2
    assert "[benchmarks.msa]" in capsys.readouterr().err


def test_selected_dataset_uses_its_policy_class_without_core(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """A named ortholog panel still requires its 16-core class."""
    monkeypatch.setattr(cli, "_check_setup", lambda *args: None)
    monkeypatch.setattr(cli, "_core_names", lambda *args: ["ygob-conserved"])
    monkeypatch.setattr(cli.ResourceClass, "check", lambda self: [self.id()])
    assert (
        run_cli("check", "orthologs", str(tmp_path), "--datasets", "ygob-conserved")
        == 2
    )
    assert "16c-128g" in capsys.readouterr().err


def test_baseline_checks_caps_before_launch(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """Fail a comparison early if the host could never save a valid record."""
    calls = []
    monkeypatch.setattr(runner, "baseline", lambda args: calls.append(args.bench))
    monkeypatch.setattr(cli.ResourceClass, "check", lambda self: ["no delegation"])
    args = ["baseline", "phylo", "--tier", "dev", "--tools", "fasttree"]
    assert run_cli(*args) == 2
    assert not calls
    assert "no delegation" in capsys.readouterr().err
    monkeypatch.setattr(cli.ResourceClass, "check", lambda self: [])
    assert run_cli(*args) == 0
    assert calls == ["phylo"]


def test_recipe_checker_uses_the_category_root(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The standalone offline verifier sees the same roots as the CLI."""
    monkeypatch.setattr(paths, "ROOT", tmp_path)
    monkeypatch.delenv("NBB_DATA", raising=False)
    monkeypatch.delenv("NBB_DATA_CONFIG", raising=False)
    roots = []

    def record_root(bench: str, recipe: dict, rows: dict, root: Path, **kw) -> bool:
        roots.append(root)
        return True

    monkeypatch.setattr(rebuild, "check_cases", record_root)
    assert rebuild.main(["--check", "msa", "--verify-prepared"]) == 0
    assert roots == [tmp_path / "data/msa"]


def test_doctor_checks_the_requested_cpu_class_and_reports_missing_config(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """A partial site configuration should give an actionable setup error."""
    config = tmp_path / "partial.toml"
    config.write_text("schema_version = 1\n")
    monkeypatch.setenv("NBB_DATA_CONFIG", str(config))
    monkeypatch.delenv("NBB_DATA", raising=False)
    monkeypatch.delenv("NBB_CORES", raising=False)
    monkeypatch.setattr(resources.os, "sched_getaffinity", lambda pid: set(range(8)))
    assert run_cli("doctor", "orthologs") == 2
    output = capsys.readouterr().out
    assert "class needs 16" in output
    assert "no data_root for benchmark 'orthologs'" in output


def test_missing_dev_data_points_to_the_public_installer(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A development check needs the same data install as a full panel."""
    monkeypatch.setenv("NBB_DATA", str(tmp_path))
    args = argparse.Namespace(bench="orthologs", tier="dev")
    config = public_data.panels("orthologs")[0].config
    with pytest.raises(SystemExit, match="nbb data install orthologs") as error:
        runner.select_datasets(args, config)
    assert str(tmp_path / "processed/orthologs/dev/mini") in str(error.value)


def test_cpu_agent_and_allocated_cores(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Use the installed CPU toolchain and stay inside a sparse CPU allocation."""
    monkeypatch.delenv("NBB_AGENT_ENV", raising=False)
    monkeypatch.delenv("NBB_CORES", raising=False)
    envs = tmp_path / ".pixi/envs"
    (envs / "agent-cpu/bin").mkdir(parents=True)
    (envs / "agent-cpu/bin/python").symlink_to("/usr/bin/true")
    (envs / "agent/bin").mkdir(parents=True)
    assert runner.default_agent_env(tmp_path) == envs / "agent-cpu"
    (envs / "agent/bin/python").symlink_to("/usr/bin/true")
    assert runner.default_agent_env(tmp_path) == envs / "agent"
    monkeypatch.setenv("NBB_AGENT_ENV", str(tmp_path / "custom"))
    assert runner.default_agent_env(tmp_path) == tmp_path / "custom"
    monkeypatch.setattr(resources.os, "sched_getaffinity", lambda pid: {9, 12, 13})
    assert resources.pick_cores(2) == "9,12"
    assert resources.pick_cores(8) == "9,12,13"
    monkeypatch.setenv("NBB_CORES", "12-13")
    assert resources.pick_cores(2) == "12-13"


def test_cpu_override_counts_only_selected_allocated_cpus(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A CPU mask can narrow the allocation and cannot exceed the class."""
    monkeypatch.setattr(resources.os, "sched_getaffinity", lambda pid: {9, 12, 13})
    monkeypatch.setenv("NBB_CORES", "9,12-13")
    assert resources.pick_cores(2) == "9,12"
    monkeypatch.setenv("NBB_CORES", "12")
    resource = resources.parse_class_option("2c-1g")
    assert any("class needs 2" in issue for issue in resource.check())


@pytest.mark.parametrize("mask", ["bad", "13-12", "9-12", "0", "12-13:0"])
def test_invalid_or_unallocated_override_is_a_setup_error(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], mask: str
) -> None:
    """A bad CPU mask stops even an explicitly local run."""
    monkeypatch.setattr(resources.os, "sched_getaffinity", lambda pid: {9, 12, 13})
    monkeypatch.setenv("NBB_CORES", mask)
    assert run_cli("doctor", "msa", "--unenforced") == 2
    output = capsys.readouterr()
    assert "NBB_CORES" in output.err + output.out


def test_timing_lock_rejects_symlinks(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A lock in a shared temporary directory must never truncate another file."""
    target = tmp_path / "other"
    target.write_bytes(b"unchanged")
    lock = tmp_path / "timing.lock"
    monkeypatch.setattr(runner, "TIMING_LOCK", lock)
    lock.symlink_to(target)
    with pytest.raises(OSError, match=r"timing\.lock"), runner.exclusive_timing():
        pass
    assert target.read_bytes() == b"unchanged"
    lock.unlink()
    with runner.exclusive_timing():
        assert lock.stat().st_mode & 0o077 == 0


def test_repeated_uncapped_steps_warn_once(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """Keep the missing-cap warning visible without repeating it for every item."""
    monkeypatch.delenv("NBB_CORES", raising=False)
    resource = resources.parse_class_option("1c-1g")
    monkeypatch.setattr(resource, "check", lambda: ["missing test scope"])
    for index in range(2):
        result = resources.run_capped(
            ["/usr/bin/true"], resource, 10, tmp_path, tmp_path / str(index)
        )
        assert result.rc == 0
        assert not result.mem_capped
    assert capsys.readouterr().err.count("missing test scope") == 1


def test_bubblewrap_fallback_and_override(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Use the locked binary when the system copy rejects the actual sandbox."""
    system = tmp_path / "system"
    locked = tmp_path / "locked"
    system.write_text('#!/bin/sh\ncase "$*" in *--clearenv*) exit 1;; esac\n')
    locked.write_text("#!/bin/sh\nexit 0\n")
    for path in (system, locked):
        path.chmod(0o755)
    monkeypatch.delenv("NBB_BWRAP", raising=False)
    monkeypatch.setattr(sandbox, "SYSTEM_BWRAP", system)
    monkeypatch.setattr(sandbox, "PIXI_BWRAP", locked)
    assert sandbox.sandbox_base()[0] == str(locked)
    assert sandbox.probe_bwrap() is None
    monkeypatch.setenv("NBB_BWRAP", str(system))
    assert sandbox.sandbox_base()[0] == str(system)
    assert sandbox.probe_bwrap() is not None


def test_doctor_local_mode_still_requires_sandbox_and_data(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """An explicit local check may waive caps alone."""
    (tmp_path / "bin").mkdir()
    (tmp_path / "bin/python").symlink_to("/usr/bin/true")
    monkeypatch.setattr(runner, "AGENT_ENV_DIR", tmp_path)
    monkeypatch.setattr(cli.ResourceClass, "check", lambda self: ["no delegation"])
    monkeypatch.setattr(
        cli.shutil, "which", lambda name: "/bin/taskset" if name == "taskset" else None
    )
    monkeypatch.setattr(cli, "_doctor_env_status", lambda *a, **kw: (True, "ready"))
    monkeypatch.setattr(cli, "_doctor_data_status", lambda *a, **kw: (True, "ready"))
    monkeypatch.setattr(sandbox, "bwrap_path", lambda: "/bin/bwrap")
    monkeypatch.setattr(sandbox, "probe_bwrap", lambda: None)
    assert run_cli("doctor", "msa") == 2
    assert run_cli("doctor", "msa", "--unenforced") == 0
    monkeypatch.setattr(sandbox, "probe_bwrap", lambda: "cannot create namespace")
    assert run_cli("doctor", "msa", "--unenforced") == 2
    monkeypatch.setattr(sandbox, "probe_bwrap", lambda: None)
    monkeypatch.setattr(cli, "_doctor_data_status", lambda *a, **kw: (False, "missing"))
    assert run_cli("doctor", "msa", "--unenforced") == 2
