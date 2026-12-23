"""Ranked assembly behavior on tiny plain FASTAs and controlled minimap2 chains."""

import hashlib
import io
import json
import math
import os
import random
import sqlite3
import subprocess
import zipfile
from concurrent.futures import ThreadPoolExecutor

import pytest

from benches.assembly import score, sparse_index
from nbb.paths import ROOT
from nbb.score_worker import load_scorer

needs_mapper = pytest.mark.skipif(
    not sparse_index.MAPPER.is_file(), reason="pinned assembly environment unavailable"
)


@pytest.fixture
def panel(tmp_path, monkeypatch):
    monkeypatch.setenv("NBB_WORK", str(tmp_path / "work"))
    monkeypatch.setattr(os, "sched_getaffinity", lambda _: {0})
    refs = tmp_path / "refs"
    refs.mkdir()
    rng = random.Random(47)
    a, b = ["".join(rng.choices("ACGT", k=10000)) for _ in range(2)]
    (refs / "one.fna").write_text(">chr\n" + a + "\n")
    (refs / "two.fna").write_text(">chr\n" + b + "\n")
    output = tmp_path / "contigs.fa"
    output.write_text(">dup\n" + a + "\n>dup\n" + b + "\n")
    return output, a, b


def run(output):
    return score.score_run(output.parent, output, output.parent, 7)


@needs_mapper
def test_real_mapper_split_duplication_and_receipt(panel):
    output, a, b = panel
    good = run(output)
    receipt = good["assembly_receipt"]
    assert good["assembly_scoring_version"] == "5.0.0"
    assert 0 < good["asm_quality"] <= 1
    assert good["n50"] == 10000 and good["n_contigs"] == 2
    assert good["chain_gross_breaks"] == 0
    assert good["chain_reference_fraction"] > 0.95
    assert receipt["output_sha256"] == hashlib.sha256(output.read_bytes()).hexdigest()
    assert receipt["mapper_version"] == "2.31-r1302"
    for key in (
        "recipe_sha256",
        "reference_sources_sha256",
        "namespaced_truth_sha256",
        "index_sha256",
        "mapper_sha256",
        "metrics_sha256",
    ):
        assert len(receipt[key]) == 64
    assert (
        not {"reads_mapped_fraction", "misassemblies", "mismatches_per_100kb"}
        & good.keys()
    )
    output.write_text(">chimera\n" + a + b + "\n")
    split = run(output)
    assert split["chain_gross_breaks"] == 1
    assert 0 < split["asm_quality"] < good["asm_quality"]
    output.write_text(">dup\n" + a + "\n>dup\n" + a + "\n")
    duplicate = run(output)
    assert duplicate["chain_duplication_ratio"] == pytest.approx(2.0, abs=0.02)
    assert duplicate["asm_quality"] < good["asm_quality"]


@pytest.mark.parametrize(
    "raw,total", [(b"", 0), (b">a\nACGT\n", 0), (b">a\n" + b"N" * 900 + b"\n", 900)]
)
@needs_mapper
def test_valid_zero(panel, raw, total):
    output, _, _ = panel
    output.write_bytes(raw)
    metrics = run(output)
    assert metrics["failed"] is False and metrics["asm_quality"] == 0
    assert metrics["chain_placed_bp"] == metrics["chain_covered_bp"] == 0
    assert metrics["total_length"] == total
    json.dumps(metrics, allow_nan=False)


@pytest.mark.parametrize("raw", [None, b"ACGT\n", b">\nAC\n", b">a\n", b">a\nAC*\n"])
def test_invalid_output_has_no_quality(panel, raw):
    output, _, _ = panel
    if raw is None:
        output.unlink()
    else:
        output.write_bytes(raw)
    metrics = load_scorer(ROOT / "benches/assembly")(
        output.parent, output, output.parent, 1
    )
    assert metrics["failed"] and "asm_quality" not in metrics


@pytest.mark.parametrize("pieces", [20, 2, 1])
def test_contiguity_keeps_increasing_past_50kb(pieces):
    size = 1_000_000
    length = size // pieces
    rows = [
        f"q{i}\t{length}\t0\t{length}\t+\tref\t{size}\t{i * length}\t{(i + 1) * length}"
        f"\t{length}\t{length}\t60\ttp:A:P\n"
        for i in range(pieces)
    ]
    with sqlite3.connect(":memory:") as db:
        result = score.chain_metrics(rows, db, size, size)
    expected = (math.log(length / 500) / math.log(size / 500)) ** 1.5
    assert result["chain_accuracy"] == 1
    assert result["chain_contiguity"] == pytest.approx(expected)
    assert result["asm_quality"] == pytest.approx(expected)


def test_target_switch_uses_each_sequences_length_and_limits_insertions():
    rows = [
        "q\t18000\t0\t10000\t+\ta\t20000\t0\t10000\t10000\t10000\t60\ttp:A:P",
        "q\t18000\t10000\t15100\t+\tb\t5000\t0\t5000\t5000\t5100\t60\ttp:A:P",
        "q\t18000\t15100\t17000\t+\tc\t1900\t0\t1900\t1900\t1900\t60\ttp:A:P",
    ]
    with sqlite3.connect(":memory:") as db:
        result = score.chain_metrics(rows, db, 18000, 26900)
    # Placed = 17000, covered = 16900 -> excess_bp = 100, nonredundant = 16900.
    raw = (
        10000 * score.log_credit(10000, 20000)
        + 5100 * score.log_credit(5100, 5000)
        + 1900 * score.log_credit(1900, 1900)
    )
    j = (raw - 100) / 16900
    assert result["chain_contiguity"] == pytest.approx((16900 / 18000) * (j**1.5))


def test_overlap_orientation_gap_ties_and_secondary_order(tmp_path):
    # First overlap trims the high end of a minus chain. The skipped nested
    # chain must not replace the running right edge. A matching 1200-bp gap
    # splits contiguity but is not a gross break. The final reference switch is.
    def hit(qa, qb, ref, strand, ta, tb, tp="P", dv="0.01"):
        return f"q0\t10000\t{qa}\t{qb}\t{strand}\t{ref}\t15000\t{ta}\t{tb}\t999\t1500\t60\ttp:A:{tp}\tdv:f:{dv}\n"

    rows = [
        hit(0, 2000, "a", "-", 9000, 11000),
        hit(300, 1500, "c", "+", 0, 1200),
        hit(1500, 3500, "a", "-", 7500, 9500, "I"),
        hit(1500, 3500, "z", "+", 0, 2000),
        hit(4700, 7000, "a", "-", 4000, 6300),
        hit(7000, 9500, "b", "+", 8000, 10500),
        hit(0, 10000, "z", "+", 0, 10000, "S"),
        hit(0, 10000, "z", "+", 0, 10000, "i"),
    ]
    with sqlite3.connect(":memory:") as db:
        result = score.chain_metrics(rows, db, 10000, 45000)
    with sqlite3.connect(":memory:") as db:
        assert result == score.chain_metrics(reversed(rows), db, 10000, 45000)
    assert result["chain_gross_breaks"] == 1
    assert result["chain_placed_bp"] == result["chain_covered_bp"] == 8300
    assert result["chain_divergence"] == pytest.approx(0.01)
    raw = (
        3500 * score.log_credit(3500, 15000)
        + 2300 * score.log_credit(2300, 15000)
        + 2500 * score.log_credit(2500, 15000)
    )
    j = raw / 8300
    assert result["chain_contiguity"] == pytest.approx((8300 / 10000) * (j**1.5))

    # v5.0.0 reports divergence as a diagnostic without exponential dv scaling.
    accuracy = (8300 / 45000) / (1 + 100000 / 8300)
    assert result["chain_accuracy"] == pytest.approx(accuracy)
    assert result["asm_quality"] == pytest.approx(accuracy * result["chain_contiguity"])


def test_circular_origin_stitching_both_strands_and_single_wrap_limit():
    # Plus strand wrap across origin: [9000, 10000) then [0, 2000) stitches.
    plus_rows = [
        "q0\t3000\t0\t1000\t+\tr1.c\t10000\t9000\t10000\t1000\t1000\t60\ttp:A:P\tdv:f:0",
        "q0\t3000\t1000\t3000\t+\tr1.c\t10000\t0\t2000\t2000\t2000\t60\ttp:A:P\tdv:f:0",
    ]
    with sqlite3.connect(":memory:") as db:
        plus = score.chain_metrics(plus_rows, db, 3000, 10000)
    assert plus["chain_gross_breaks"] == 0
    assert plus["chain_block_count"] == 1
    assert plus["chain_contiguity"] == pytest.approx(
        score.log_credit(3000, 10000) ** 1.5
    )

    # Minus strand wrap across origin: [0, 1000) then [8000, 10000) stitches.
    minus_rows = [
        "q0\t3000\t0\t1000\t-\tr1.c\t10000\t0\t1000\t1000\t1000\t60\ttp:A:P\tdv:f:0",
        "q0\t3000\t1000\t3000\t-\tr1.c\t10000\t8000\t10000\t2000\t2000\t60\ttp:A:P\tdv:f:0",
    ]
    with sqlite3.connect(":memory:") as db:
        minus = score.chain_metrics(minus_rows, db, 3000, 10000)
    assert minus["chain_gross_breaks"] == 0
    assert minus["chain_block_count"] == 1

    # Second origin wrap on the same target in one contig still counts as a break.
    double_wrap = [
        "q0\t13000\t0\t1000\t+\tr1.c\t10000\t9000\t10000\t1000\t1000\t60\ttp:A:P\tdv:f:0",
        "q0\t13000\t1000\t11000\t+\tr1.c\t10000\t0\t10000\t10000\t10000\t60\ttp:A:P\tdv:f:0",
        "q0\t13000\t11000\t13000\t+\tr1.c\t10000\t0\t2000\t2000\t2000\t60\ttp:A:P\tdv:f:0",
    ]
    with sqlite3.connect(":memory:") as db:
        wrapped_twice = score.chain_metrics(double_wrap, db, 13000, 10000)
    assert wrapped_twice["chain_gross_breaks"] == 1


def test_decoy_exclusion_chimera_and_missing_archive(tmp_path, monkeypatch):
    # Pure decoy contig (2000 bp) is excluded from effective assembled length;
    # bacterial contig (10000 bp) achieves full 1.0 quality.
    rows = [
        "q0\t10000\t0\t10000\t+\tr01.c\t10000\t0\t10000\t10000\t10000\t60\ttp:A:P\tdv:f:0",
        "q1\t2000\t100\t1900\t+\td02.s\t50000\t1000\t2800\t1800\t1800\t60\ttp:A:P\tdv:f:0",
    ]
    with sqlite3.connect(":memory:") as db:
        clean = score.chain_metrics(rows, db, 12000, 10000)
    assert clean["chain_gross_breaks"] == 0
    assert clean["chain_contiguity"] == pytest.approx(1.0)
    assert clean["asm_quality"] == pytest.approx(1.0)

    # A bacterial-to-decoy chimera counts as a gross break and is not excluded.
    chimera_rows = [
        "q0\t12000\t0\t10000\t+\tr01.c\t10000\t0\t10000\t10000\t10000\t60\ttp:A:P\tdv:f:0",
        "q0\t12000\t10000\t12000\t+\td02.s\t50000\t1000\t3000\t2000\t2000\t60\ttp:A:P\tdv:f:0",
    ]
    with sqlite3.connect(":memory:") as db:
        chimera = score.chain_metrics(chimera_rows, db, 12000, 10000)
    assert chimera["chain_gross_breaks"] == 1
    assert chimera["asm_quality"] < clean["asm_quality"]

    # An internal 200-bp unplaced gap inside a decoy contig must NOT be padded away.
    internal_gap_rows = [
        "q0\t10000\t0\t10000\t+\tr01.c\t10000\t0\t10000\t10000\t10000\t60\ttp:A:P\tdv:f:0",
        "q1\t1000\t0\t400\t+\td02.s\t50000\t1000\t1400\t400\t400\t60\ttp:A:P\tdv:f:0",
        "q1\t1000\t600\t1000\t+\td02.s\t50000\t1600\t2000\t400\t400\t60\ttp:A:P\tdv:f:0",
    ]
    with sqlite3.connect(":memory:") as db:
        internal_gap = score.chain_metrics(internal_gap_rows, db, 11000, 10000)
    assert internal_gap["chain_contiguity"] == pytest.approx(10000 / 10200)
    assert internal_gap["asm_quality"] < clean["asm_quality"]

    # Missing or corrupt Zymo decoy archive raises EvaluatorError.
    refs = tmp_path / "refs"
    refs.mkdir()
    ref_file = refs / "one.fna"
    ref_file.write_text(">chr\n" + "ACGT" * 500 + "\n")
    ref_digest = sparse_index.json_sha({"one.fna": sparse_index.sha(ref_file)})
    archive_dir = tmp_path / "archives"
    archive_dir.mkdir()
    zip_path = archive_dir / "mock.zip"
    with zipfile.ZipFile(zip_path, "w") as bundle:
        bundle.writestr("fungal.fasta", ">f1\n" + "TGCA" * 300 + "\n")
    zip_sha = sparse_index.sha(zip_path)
    monkeypatch.setitem(
        sparse_index.ZYMO_DECOY_PANELS,
        ref_digest,
        ("mock.zip", zip_sha, (("fungal.fasta", 1),)),
    )
    monkeypatch.setenv("NBB_ZYMO_ARCHIVE_DIR", str(tmp_path / "missing"))
    with pytest.raises(sparse_index.EvaluatorError, match="missing pinned Zymo"):
        sparse_index._resolve_zymo_archive("mock.zip", zip_sha, tmp_path)
    monkeypatch.setenv("NBB_ZYMO_ARCHIVE_DIR", str(archive_dir))
    assert sparse_index._resolve_zymo_archive("mock.zip", zip_sha, tmp_path) == zip_path
    with pytest.raises(sparse_index.EvaluatorError, match="SHA-256 mismatch"):
        sparse_index._resolve_zymo_archive("mock.zip", "0" * 64, tmp_path)


def test_duplicate_contig_with_insertions_and_other_deletions_never_raises_quality():
    base_rows = [
        f"q{i}\t500\t0\t500\t+\tr0.c\t60000\t{i * 550}\t{i * 550 + 501}\t500\t501\t60\ttp:A:P\tdv:f:0"
        for i in range(100)
    ]
    good = "qg\t1050\t0\t1050\t+\tr1.c\t1000\t0\t1000\t1000\t1050\t60\ttp:A:P\tdv:f:0"
    dup = "qg2\t1050\t0\t1050\t+\tr1.c\t1000\t0\t1000\t1000\t1050\t60\ttp:A:P\tdv:f:0"
    with sqlite3.connect(":memory:") as db1, sqlite3.connect(":memory:") as db2:
        once = score.chain_metrics([*base_rows, good], db1, 51050, 61000)
        twice = score.chain_metrics([*base_rows, good, dup], db2, 52100, 61000)
    assert twice["asm_quality"] < once["asm_quality"]


def test_write_fasta_streams_without_seek_or_truncate(tmp_path):
    class NoSeekWriter:
        def __init__(self):
            self.buf = io.BytesIO()

        def write(self, data):
            return self.buf.write(data)

        def writelines(self, lines):
            return self.buf.writelines(lines)

        def seek(self, *_args, **_kwargs):
            raise AssertionError("write_fasta must not seek")

        def truncate(self, *_args, **_kwargs):
            raise AssertionError("write_fasta must not truncate")

    src = tmp_path / "contigs.fa"
    long_seq = "acgt" * 150
    src.write_text(f">short\nACGTACGT\n>keep\n{long_seq}\n>tiny\nGGGG\n")
    sink = NoSeekWriter()
    digest, lengths = sparse_index.write_fasta(src, sink, reference=False)
    assert digest == sparse_index.sha(src)
    assert lengths == {600: 1}
    assert sink.buf.getvalue() == f">q0\n{long_seq.upper()}\n".encode()


@needs_mapper
def test_cache_build_once_repair_and_threads(panel, monkeypatch):
    output, a, _ = panel
    real_run = subprocess.run
    builds = []

    def observe(cmd, *args, **kwargs):
        if "-d" in cmd:
            builds.append(tuple(cmd))
        return real_run(cmd, *args, **kwargs)

    monkeypatch.setattr(subprocess, "run", observe)
    with ThreadPoolExecutor(max_workers=2) as pool:
        cold, warm = list(pool.map(run, [output, output]))
    assert cold == warm and len(builds) == 1
    monkeypatch.setattr(os, "sched_getaffinity", lambda _: {0, 1})
    assert run(output) == cold and len(builds) == 1
    (index,) = (output.parent / "work").rglob("*.mmi")
    index.write_bytes(b"damaged")
    assert run(output) == cold and len(builds) == 2
    ref = output.parent / "refs/one.fna"
    ref.write_text(">chr\n" + a + "C\n")
    assert (
        run(output)["assembly_receipt"]["namespaced_truth_sha256"]
        != cold["assembly_receipt"]["namespaced_truth_sha256"]
    )
    assert len(builds) == 3


@needs_mapper
def test_evaluator_fault_never_becomes_no_hit(panel, monkeypatch):
    output, a, _ = panel
    worker = load_scorer(ROOT / "benches/assembly")
    ref = output.parent / "refs/one.fna"
    ref.write_text(">chr\nAA\n>chr\nGG\n")
    metrics = worker(output.parent, output, output.parent, 1)
    assert "host_error" in metrics and "asm_quality" not in metrics
    ref.write_text(">chr\n" + a + "\n")
    import benches.assembly.sparse_index as index

    fake = output.parent / "minimap2"
    fake.write_text(
        '#!/bin/sh\ncase "$1" in --version) echo 2.31-r1302;; *) exit 3;; esac\n'
    )
    fake.chmod(0o700)
    monkeypatch.setattr(index, "MAPPER", fake)
    monkeypatch.setattr(index, "MAPPER_SHA256", index.sha(fake))
    metrics = worker(output.parent, output, output.parent, 1)
    assert "host_error" in metrics and "asm_quality" not in metrics


@needs_mapper
def test_mapper_with_empty_stdout_and_nonzero_exit_is_an_evaluator_failure(
    panel, monkeypatch
):
    output, _, _ = panel
    mapper = output.parent / "mapper"
    mapper.write_text(
        '#!/bin/sh\ncase " $* " in\n'
        f'  *" -d "*|*" --version "*) exec "{sparse_index.MAPPER}" "$@" ;;\n'
        "  *) exit 7 ;;\nesac\n"
    )
    mapper.chmod(0o700)
    monkeypatch.setattr(sparse_index, "MAPPER", mapper)
    monkeypatch.setattr(sparse_index, "MAPPER_SHA256", sparse_index.sha(mapper))
    result = load_scorer(ROOT / "benches/assembly")(
        output.parent, output, output.parent, 1
    )
    assert (
        "mapping failed (rc=7)" in result["host_error"] and "asm_quality" not in result
    )


@needs_mapper
def test_unwritable_cache_and_independent_build_match(panel, monkeypatch):
    from errno import EROFS
    from pathlib import Path

    output, _, _ = panel
    cold = run(output)
    cache = output.parent / "work/assembly-index-v3"
    orig = Path.mkdir

    def read_only(path, *args, **kwargs):
        if path == cache:
            raise OSError(EROFS, "read-only install")
        return orig(path, *args, **kwargs)

    monkeypatch.setattr(Path, "mkdir", read_only)
    monkeypatch.setattr(os, "sched_getaffinity", lambda _: {0, 1})
    assert run(output) == cold


@needs_mapper
def test_receipt_binds_recipe_and_reported_metrics(panel):
    from benches.assembly.sparse_index import json_sha

    output, _, _ = panel
    result = run(output)
    receipt = result.pop("assembly_receipt")
    assert receipt["metrics_sha256"] == json_sha(result)
    expected = receipt.pop("receipt_sha256")
    assert expected == json_sha(receipt)
    assert receipt["recipe_sha256"] == json_sha(
        [
            result["assembly_scoring_version"],
            receipt["score_source_sha256"],
            {
                key: receipt[key]
                for key in (
                    "mapper_version",
                    "mapper_sha256",
                    "index_flags",
                    "map_flags",
                )
            },
        ]
    )


@needs_mapper
def test_equal_namespaced_truth_shares_index_across_source_manifests(
    panel, monkeypatch
):
    output, a, _ = panel
    real_run = subprocess.run
    builds = []

    def observe(cmd, *args, **kwargs):
        if "-d" in cmd:
            builds.append(tuple(cmd))
        return real_run(cmd, *args, **kwargs)

    monkeypatch.setattr(subprocess, "run", observe)
    first = run(output)["assembly_receipt"]
    (output.parent / "refs/one.fna").write_text(
        ">chr alternate description\n" + a + "\n"
    )
    second = run(output)["assembly_receipt"]
    assert second["reference_sources_sha256"] != first["reference_sources_sha256"]
    assert second["namespaced_truth_sha256"] == first["namespaced_truth_sha256"]
    assert second["index_sha256"] == first["index_sha256"] and len(builds) == 1


@needs_mapper
def test_wrong_mapper_build_is_an_evaluator_error(panel, monkeypatch):
    output, _, _ = panel
    monkeypatch.setattr(sparse_index, "MAPPER_SHA256", "0" * 64)
    metrics = load_scorer(ROOT / "benches/assembly")(
        output.parent, output, output.parent, 1
    )
    assert "pinned SHA-256" in metrics["host_error"] and "asm_quality" not in metrics


@pytest.mark.parametrize("strand", ["+", "-"])
def test_proportional_target_trim_and_discrepant_gap(strand):
    # The second chain overlaps by 400/1000 of its query. Its target span
    # is 1500 bp, so trim 600 bp from its oriented start. The third chain
    # deliberately covers the discarded segment on a separate query.
    def row(q, qa, qb, ta, tb):
        return f"{q}\t8000\t{qa}\t{qb}\t{strand}\tr\t20000\t{ta}\t{tb}\t800\t1500\t60\ttp:A:P\tdv:f:0\n"

    target = [(0, 1000), (5000, 6500), (5000, 5600)]
    if strand == "-":
        target = [(20000 - b, 20000 - a) for a, b in target]
    rows = [
        row("q0", 0, 1000, *target[0]),
        row("q0", 600, 1600, *target[1]),
        row("q1", 0, 600, *target[2]),
    ]
    with sqlite3.connect(":memory:") as db:
        result = score.chain_metrics(rows, db, 2200, 20000)
    assert result["chain_gross_breaks"] == 1
    assert result["chain_placed_bp"] == 2200
    assert result["chain_covered_bp"] == 2500


@needs_mapper
def test_concurrent_workers_on_sealed_output(panel):
    import sys

    output, _, _ = panel

    def launch(number):
        detail = output.parent / f"worker-{number}"
        detail.mkdir()
        result = detail / "score.result.json"
        spec = detail / "spec.json"
        spec.write_text(
            json.dumps(
                {
                    "bench_dir": str(ROOT / "benches/assembly"),
                    "dataset_dir": str(output.parent),
                    "private_dir": str(output.parent),
                    "out_path": str(output),
                    "scan_root": str(output),
                    "result": str(result),
                    "wall_s": 11,
                }
            )
        )
        subprocess.run([sys.executable, "-m", "nbb.score_worker", spec], check=True)
        return json.loads(result.read_bytes())

    with ThreadPoolExecutor(max_workers=2) as pool:
        first, second = list(pool.map(launch, range(2)))
    assert first == second and first["asm_quality"] > 0
    assert len(list((output.parent / "work").rglob("*.mmi"))) == 1
