"""Unit and contract tests for the orthologs benchmark."""

import hashlib
import io
import json
import os
import runpy
import shutil
import subprocess
import sys
import tarfile
from pathlib import Path

import pytest

BENCH_DIR = Path(__file__).resolve().parents[1]
ROOT = BENCH_DIR.parents[1]
for import_path in (str(ROOT), str(BENCH_DIR), str(BENCH_DIR / "workflow")):
    if import_path not in sys.path:
        sys.path.insert(0, import_path)

import arena_input  # noqa: E402
import cluster_workflow  # noqa: E402
import infer  # noqa: E402
from nbb.runner import has_run_inputs  # noqa: E402
from nbb.score_worker import load_scorer  # noqa: E402

SCORER = BENCH_DIR / "score.py"
REFERENCE = [set("abcu"), set("defg"), set("hij"), {"s"}]
UNCERTAIN = [set("uv"), set(), set(), set()]
PREDICTION = [set("abudvz"), set("cef"), {"g"}, set("hij"), {"s"}]


def _write_groups(path: Path, groups: list[set[str]]) -> None:
    path.write_text(
        "".join(
            f"{index}\t{gene}\n"
            for index, genes in enumerate(groups)
            for gene in sorted(genes)
        ),
        encoding="utf-8",
    )


@pytest.fixture
def cli_command(tmp_path: Path) -> list[str]:
    """Create a synthetic partition with split, fusion, exact recovery, and masks."""
    ids, truth, predictions, uncertain = [
        tmp_path / name for name in ("ids", "truth", "pred", "mask")
    ]
    ids.write_text("\n".join(sorted(set.union(*PREDICTION))) + "\n", encoding="utf-8")
    _write_groups(truth, REFERENCE)
    _write_groups(predictions, PREDICTION)
    _write_groups(uncertain, UNCERTAIN)
    return [
        sys.executable,
        str(SCORER),
        str(ids),
        str(truth),
        str(predictions),
        "--uncertain",
        str(uncertain),
    ]


def test_closed_world_exact_counts(cli_command: list[str]) -> None:
    """Verify exact weighted TP/FP/FN and family counts in closed-world mode."""
    scores = json.loads(subprocess.check_output(cli_command, text=True))
    # Family A (certain={a,b,c}, mask={u,v}): {a,b} in group0 (size 6, 2 masked ->
    # 2 FP each), {c} in group1 (size 3 -> 2 FP). TP=1, FP=6, FN=2, div by (3-1)=2.
    # Family B (certain={d,e,f,g}): {d} in group0 (5 FP), {e,f} in group1 (1 FP each
    # -> 2 FP), {g} singleton. TP=1, FP=7, FN=5, div by (4-1)=3.
    # Family C (certain={h,i,j}): exact. TP=3, FP=0, FN=0, div by 2.
    assert scores["weighted_tp"] == pytest.approx(1 / 2 + 1 / 3 + 3 / 2)
    assert scores["weighted_fp"] == pytest.approx(6 / 2 + 7 / 3)
    assert scores["weighted_fn"] == pytest.approx(2 / 2 + 5 / 3)
    assert scores["reference_families_scored"] == 3
    assert scores["reference_families_exact"] == 1
    assert scores["reference_families_split_and_fused"] == 2
    assert scores["reference_families_excluded_lt2"] == 1


def test_open_world_ignores_unlabeled(cli_command: list[str]) -> None:
    """Ignore unlabeled v and z while counting labeled u as an outsider for family B."""
    scores = json.loads(
        subprocess.check_output([*cli_command, "--open-world"], text=True)
    )
    assert scores["weighted_fp"] == pytest.approx(4 / 2 + 5 / 3)
    assert scores["weighted_tp"] == pytest.approx(1 / 2 + 1 / 3 + 3 / 2)


@pytest.mark.parametrize(
    "change", ["missing", "duplicate", "overlap", "unknown", "blank", "malformed"]
)
def test_invalid_partition_rejected(cli_command: list[str], change: str) -> None:
    """Reject incomplete or malformed partitions before scoring."""
    predictions = Path(cli_command[4])
    rows = predictions.read_text(encoding="utf-8").splitlines()
    if change == "missing":
        rows.pop()
    else:
        rows.append(
            {
                "duplicate": rows[0],
                "overlap": "other\ta",
                "unknown": "other\tunknown",
                "blank": "",
                "malformed": "one two",
            }[change]
        )
    predictions.write_text("\n".join(rows) + "\n", encoding="utf-8")
    failed = subprocess.run(cli_command, capture_output=True, text=True, check=False)
    assert failed.returncode != 0
    assert failed.stdout == ""


def test_full_split_scores_zero(cli_command: list[str]) -> None:
    """A complete singleton partition scores zero even with no predicted pairs."""
    genes = Path(cli_command[2]).read_text(encoding="utf-8").splitlines()
    _write_groups(Path(cli_command[4]), [{gene} for gene in genes])
    scores = json.loads(subprocess.check_output(cli_command, text=True))
    assert scores["weighted_pair_f1"] == 0
    assert scores["reference_families_split_only"] == 3


def test_standalone_sandbox_score_py(tmp_path: Path) -> None:
    """score.py works when copied alone into an agent sandbox beside dev/mini."""
    isolated = tmp_path / "sandbox"
    isolated.mkdir()
    standalone = isolated / "score.py"
    shutil.copy2(SCORER, standalone)
    source = tmp_path / "fastas"
    source.mkdir()
    (source / "s01.faa").write_text(">a\nMAA\n", encoding="utf-8")
    (source / "s02.faa").write_text(">b\nMAA\n", encoding="utf-8")
    dev = isolated / "dev" / "mini"
    dev.mkdir(parents=True)
    arena_input.pack(source, dev / "proteomes.tar")
    (dev / "ids.txt").write_text("a\nb\n", encoding="utf-8")
    (dev / "truth.tsv").write_text("f1\ta\nf1\tb\n", encoding="utf-8")
    pred = isolated / "orthogroups.tsv"
    pred.write_text("OG1\ta\nOG1\tb\n", encoding="utf-8")
    score_run = runpy.run_path(str(standalone))["score_run"]
    result = score_run(dev, pred, dev, None)
    assert result["failed"] is False
    assert result["weighted_pair_f1"] == 1.0


@pytest.fixture
def arena_fixture(tmp_path: Path) -> tuple[Path, Path, Path]:
    """Supply a private reference and two public species with FASTA descriptions."""
    proteomes = tmp_path / "public" / "proteomes"
    proteomes.mkdir(parents=True)
    private = tmp_path / "private"
    private.mkdir()
    (proteomes / "one.faa").write_text(
        ">a copy\nMAA\n>z outsider\nMAA\n", encoding="utf-8"
    )
    (proteomes / "two.faa").write_text(">b\nMAA\n", encoding="utf-8")
    (private / "ids.txt").write_text("a\nb\nz\n", encoding="utf-8")
    (private / "truth.tsv").write_text("f\ta\nf\tb\n", encoding="utf-8")
    output = tmp_path / "groups.tsv"
    output.write_text("g\ta\ng\tb\ng\tz\n", encoding="utf-8")
    return proteomes.parent, output, private


@pytest.mark.parametrize(
    "mode", ["default", "explicit_closed", "explicit_open", "masked"]
)
def test_arena_matches_cli(arena_fixture: tuple[Path, Path, Path], mode: str) -> None:
    """Arena scorer matches CLI output across closed, open, and masked modes."""
    public, output, private = arena_fixture
    cli = [
        sys.executable,
        str(SCORER),
        str(private / "ids.txt"),
        str(private / "truth.tsv"),
        str(output),
    ]
    if mode.startswith("explicit"):
        is_open = mode == "explicit_open"
        (private / "scoring.json").write_text(
            json.dumps({"open_world": is_open}), encoding="utf-8"
        )
        if is_open:
            cli.append("--open-world")
    if mode == "masked":
        uncertain = private / "uncertain.tsv"
        uncertain.write_text("f\tz\n", encoding="utf-8")
        cli.extend(["--uncertain", str(uncertain)])
    expected = json.loads(subprocess.check_output(cli, text=True))
    assert load_scorer(BENCH_DIR)(public, output, private, 2.0) == {
        **expected,
        "failed": False,
        "reason": None,
    }


@pytest.mark.parametrize(
    "payload", [None, b"g\ta\n", b"g\ta\ng\ta\n", b"g\tforeign\n", b"\xff"]
)
def test_arena_invalid_prediction(
    arena_fixture: tuple[Path, Path, Path], payload: bytes | None
) -> None:
    """Return arena failure dictionary for invalid or missing outputs."""
    public, output, private = arena_fixture
    output.unlink()
    if payload is not None:
        output.write_bytes(payload)
    scored = load_scorer(BENCH_DIR)(public, output, private, None)
    assert set(scored) == {"failed", "reason"}
    assert scored["failed"]
    assert scored["reason"]


@pytest.mark.parametrize(
    ("file", "contents", "message"),
    [
        ("ids.txt", "a\nb\n", "public FASTA"),
        ("ids.txt", "a\nb\nz\nextra\n", "public FASTA"),
        ("truth.tsv", "f\tforeign\n", "unknown"),
        ("truth.tsv", "f\ta\n", "no reference family"),
        ("uncertain.tsv", "foreign\ta\n", "unknown"),
        ("scoring.json", '{"open_world":"false"}', "boolean"),
        ("scoring.json", "[]", "boolean"),
        ("scoring.json", "{malformed", "line"),
    ],
)
def test_arena_invalid_reference(
    arena_fixture: tuple[Path, Path, Path], file: str, contents: str, message: str
) -> None:
    """Invalid evaluator files raise ValueError even when prediction is missing."""
    public, output, private = arena_fixture
    (private / file).write_text(contents, encoding="utf-8")
    with pytest.raises(ValueError, match=message):
        load_scorer(BENCH_DIR)(public, output.with_name("missing"), private, 0)


def test_archive_contract(tmp_path: Path) -> None:
    """Runner input discovery and scorer accept deterministic proteomes.tar."""
    public = tmp_path / "unpacked"
    source = public / "proteomes"
    source.mkdir(parents=True)
    (source / "taxon01.faa").write_bytes(b">a\r\nMA\r\n")
    (source / "taxon02.faa").write_bytes(b">b with description\nMA\n")
    dataset = tmp_path / "packed"
    dataset.mkdir()
    archive = dataset / "proteomes.tar"
    arena_input.pack(source, archive)
    assert has_run_inputs(dataset, ["proteomes.tar"])
    other = tmp_path / "other.tar"
    arena_input.pack(source, other)
    assert archive.read_bytes() == other.read_bytes()
    restored = tmp_path / "restored"
    arena_input.unpack(archive, restored)
    assert {f.name: f.read_bytes() for f in restored.iterdir()} == {
        f.name: f.read_bytes() for f in source.iterdir()
    }
    private = tmp_path / "private"
    private.mkdir()
    (private / "ids.txt").write_text("a\nb\n", encoding="utf-8")
    pred = private / "truth.tsv"
    pred.write_text("family\ta\nfamily\tb\n", encoding="utf-8")
    score_run = load_scorer(BENCH_DIR)
    assert score_run(dataset, pred, private, None) == score_run(
        public, pred, private, None
    )


@pytest.mark.parametrize(
    ("name", "kind"),
    [
        ("../bad.faa", tarfile.REGTYPE),
        ("/bad.faa", tarfile.REGTYPE),
        ("nested/bad.faa", tarfile.REGTYPE),
        ("bad\\name.faa", tarfile.REGTYPE),
        ("README.txt", tarfile.REGTYPE),
        ("taxon01.faa", tarfile.REGTYPE),
        ("link.faa", tarfile.SYMTYPE),
        ("link.faa", tarfile.LNKTYPE),
        ("fifo.faa", tarfile.FIFOTYPE),
        ("dir.faa", tarfile.DIRTYPE),
    ],
)
def test_reject_unsafe_tar_members(tmp_path: Path, name: str, kind: bytes) -> None:
    """Reject traversal, duplicate, and non-regular archive entries."""
    archive = tmp_path / "bad.tar"
    with tarfile.open(archive, "w:") as tar:
        tar.addfile(tarfile.TarInfo("taxon01.faa"), io.BytesIO())
        member = tarfile.TarInfo(name)
        member.type = kind
        tar.addfile(member)
    target = tmp_path / "unpacked"
    with pytest.raises(ValueError, match="member"):
        arena_input.unpack(archive, target)
    assert not target.exists()


def test_infer_normalize_and_chimeras() -> None:
    """Unassigned proteins and declared Broccoli chimeras become singletons."""
    ids = {"p0": "A", "p1": "B", "p2": "C", "p3": "D"}
    rows = [("OG1", ["p0", "p1"]), ("OG2", ["p1", "p2"])]
    assert infer.normalize(rows, ids, {"p1": {"OG1", "OG2"}}) == [
        ["A"],
        ["B"],
        ["C"],
        ["D"],
    ]
    with pytest.raises(ValueError, match="Undeclared overlap"):
        infer.normalize(rows, ids, {})


def test_proteinortho_cache_override(tmp_path: Path) -> None:
    """Force native filesystem cache when ten or more species are present."""
    stock = tmp_path / "proteinortho"
    stock.write_bytes(b"#!/usr/bin/env perl\nour $sql_min_files = 10;\n")
    cmd_small, receipt_small = infer.proteinortho_cache(stock, 6, tmp_path)
    assert cmd_small == [str(stock)]
    assert "below ten" in receipt_small["policy"]
    orig_hash = infer.PROTEINORTHO_SHA256
    try:
        infer.PROTEINORTHO_SHA256 = hashlib.sha256(stock.read_bytes()).hexdigest()
        cmd_large, receipt_large = infer.proteinortho_cache(stock, 12, tmp_path)
        assert cmd_large[0].endswith("/perl")
        assert "13;" in Path(cmd_large[1]).read_text(encoding="utf-8")
        assert receipt_large["executed_sha256"] != receipt_large["pristine_sha256"]
    finally:
        infer.PROTEINORTHO_SHA256 = orig_hash


def test_cluster_workflow_membership_and_expand() -> None:
    """Validate representative self-assignment and group propagation."""
    calls = cluster_workflow.membership(
        [("p0", "p0"), ("p0", "p1"), ("p2", "p2")], {"p0", "p1", "p2"}
    )
    expanded = cluster_workflow.expand(calls, [("OG1", "p0"), ("OG2", "p2")])
    assert expanded == {"p0": "OG1", "p1": "OG1", "p2": "OG2"}
    with pytest.raises(ValueError, match="representative"):
        cluster_workflow.membership(
            [("p1", "p0"), ("p2", "p1"), ("p2", "p2")], {"p0", "p1", "p2"}
        )


def test_all_tool_wrappers_executable() -> None:
    """Every configured tool has an executable run.sh pinning its adapter digests."""
    arena_sha = hashlib.sha256((BENCH_DIR / "arena_input.py").read_bytes()).hexdigest()
    infer_sha = hashlib.sha256((BENCH_DIR / "infer.py").read_bytes()).hexdigest()
    cluster_sha = hashlib.sha256(
        (BENCH_DIR / "cluster_workflow.py").read_bytes()
    ).hexdigest()
    expected = {*infer.TOOLS, *cluster_workflow.PACKAGES}
    for tool in sorted(expected):
        wrapper = BENCH_DIR / "tools" / tool / "run.sh"
        assert wrapper.is_file(), f"missing wrapper for {tool}"
        assert os.access(wrapper, os.X_OK), f"wrapper not executable: {wrapper}"
        text = wrapper.read_text(encoding="utf-8")
        assert f'run "{tool}"' in text
        assert arena_sha in text
        adapter_sha = infer_sha if tool in infer.TOOLS else cluster_sha
        assert adapter_sha in text


def test_pack_replace_is_atomic_and_respects_umask(tmp_path: Path) -> None:
    """Packing with replace=True overwrites atomically without forcing 0600."""
    source = tmp_path / "src"
    source.mkdir()
    (source / "taxon01.faa").write_text(">a\nAAAA\n", encoding="utf-8")
    archive = tmp_path / "proteomes.tar"
    old_umask = os.umask(0o022)
    try:
        arena_input.pack(source, archive)
        mode = archive.stat().st_mode & 0o777
        assert mode & 0o044, f"expected group/other read under umask 022, got {mode:o}"
        (source / "taxon01.faa").write_text(">a\nCCCC\n", encoding="utf-8")
        with pytest.raises(FileExistsError):
            arena_input.pack(source, archive)
        arena_input.pack(source, archive, replace=True)
    finally:
        os.umask(old_umask)
    restored = tmp_path / "out"
    arena_input.unpack(archive, restored)
    assert (restored / "taxon01.faa").read_text(encoding="utf-8") == ">a\nCCCC\n"


def test_infer_table_handles_large_orthogroup_fields(tmp_path: Path) -> None:
    """Reading OrthoBench-scale orthogroup rows must exceed csv's 128 KiB default."""
    tsv = tmp_path / "groups.tsv"
    huge_members = " ".join(f"p{i:09d}" for i in range(15000))
    assert len(huge_members) > 131072
    tsv.write_text(f"#OG_name\tprotein_names\nOG0\t{huge_members}\n", encoding="utf-8")
    rows = list(infer._table(tsv, ("#OG_name", "protein_names")))
    assert len(rows) == 1
    assert rows[0][0] == "OG0"
    assert len(rows[0][1].split()) == 15000


def test_dev_panel_omits_species_crosswalk_and_writes_scoring_json(
    tmp_path: Path,
) -> None:
    """Dev panels omit taxa.tsv/source-ids.tsv/manifest.json and pin scoring.json."""
    prep = runpy.run_path(str(BENCH_DIR / "workflow/01_fetch_prepare.py"))
    raw = tmp_path / "raw"
    raw.mkdir()
    data = tmp_path / "data"
    spec = prep["PanelSpec"]("dev-mini", Path("dev/mini"), "dev", "dev test", [])
    records = {
        "SpeciesA": [("g1", "MAAA"), ("g2", "MCCC")],
        "SpeciesB": [("g3", "MAAA"), ("g4", "MCCC")],
    }
    truth = {"g1": "F1", "g3": "F1", "g2": "F2", "g4": "F2"}
    prep["save_curated_panel"](spec, data, raw, records, truth, [])
    priv = data / "private/orthologs/dev/mini"
    assert sorted(p.name for p in priv.iterdir()) == [
        "ids.txt",
        "scoring.json",
        "truth.tsv",
    ]
    assert json.loads((priv / "scoring.json").read_text(encoding="utf-8")) == {
        "open_world": False
    }


def test_open_world_dilution_and_macro():
    score = runpy.run_path(str(SCORER))["score"]
    truth = {"a": "f", "b": "f"}
    mixed = dict.fromkeys([*truth, *(str(i) for i in range(98))], "x")
    m = score(truth, mixed, {}, open_world=True)
    assert m["weighted_pair_f1"] == m["bcubed_f1_curated"] == m["macro_f1"] == 1
    assert m["bcubed_precision_all"] == 0.02
    assert m["background_cluster_stats"]["background_proteins"] == 98


def test_macro_weights_small_families_equally_and_singletons_have_self_credit():
    score = runpy.run_path(str(SCORER))["score"]
    truth = dict.fromkeys("abcde", "large") | dict.fromkeys("uv", "small")
    split = truth | {"v": "separate"}
    assert score(truth, split, {}, open_world=True)["macro_f1"] == 0.5
    singleton = score(truth, {g: g for g in truth}, {}, open_world=True)
    assert singleton["weighted_pair_f1"] == singleton["macro_f1"] == 0
    assert singleton["bcubed_precision_curated"] == 1
    merged = score(truth, dict.fromkeys(truth, "all"), {}, open_world=True)
    assert merged["macro_f1"] == pytest.approx((20/30+2/12)/2)


def test_uncertain_and_unknown_cluster_members():
    score = runpy.run_path(str(SCORER))["score"]
    m = score(
        dict.fromkeys("abu", "f"),
        dict.fromkeys("abux", "cluster"),
        {"f": {"u"}},
        open_world=True,
    )
    assert m["bcubed_f1_curated"] == 1
    assert m["bcubed_f1_all"] == pytest.approx(2 / 3)
    assert m["background_cluster_stats"]["cluster_size_histogram"] == {"4": 1}
