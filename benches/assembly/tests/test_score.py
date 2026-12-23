"""Assembly scorer sanity against a hand-written MetaQUAST fixture.

MetaQUAST itself is never run here: the fixture is a hand-written
combined_reference/report.tsv in the 5.3.0 layout (label<TAB>value, one
assembly column, unused rows present so the parser must skip them).
Run directly (python3 benches/assembly/tests/test_score.py) or via
pytest."""

import hashlib
import importlib.util
import random
import subprocess
import tempfile
from pathlib import Path
from typing import Any

import pytest

from benches.assembly.score import accuracy, parse_report, score_bacterial_sensitivity

_spec = importlib.util.spec_from_file_location(
    "nbb_assembly_score", Path(__file__).resolve().parents[1] / "exact_v2/score.py")
_module = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_module)
score_run = _module.score_run

REPORT = """\
Assembly\tcontigs
# contigs (>= 0 bp)\t120
# contigs (>= 1000 bp)\t95
# contigs\t100
Largest contig\t1834567
Total length\t39100000
Reference length\t40000000
Genome fraction (%)\t92.5
Duplication ratio\t1.02
NGA50\t250000
Largest alignment\t1234567
Total aligned length\t38000000
# misassemblies\t19
# mismatches per 100 kbp\t120.5
# indels per 100 kbp\t30.25
"""

# Same numbers with the misassembly factor driven past its clamp (500
# misassemblies over 1 Mbp aligned = 500 per Mbp >> 10) and the
# contiguity rows MetaQUAST prints as "-" on fragmented output.
REPORT_CLAMPED = """\
Assembly\tcontigs
Genome fraction (%)\t92.5
# contigs\t100
Duplication ratio\t1.02
NGA50\t-
Total length\t1200000
Total aligned length\t1000000
# misassemblies\t500
# mismatches per 100 kbp\t120.5
# indels per 100 kbp\t30.25
"""


def _write(text):
    tmp = Path(tempfile.mkdtemp())
    path = tmp / "report.tsv"
    path.write_text(text)
    return path


def test_parse_and_accuracy():
    fields = parse_report(_write(REPORT))
    assert fields["genome_fraction"] == 92.5 / 100.0
    assert fields["nga50"] == 250000.0
    assert fields["misassemblies"] == 19.0
    assert fields["duplication_ratio"] == 1.02
    assert fields["mismatches_per_100kb"] == 120.5 + 30.25
    assert fields["largest_alignment"] == 1234567.0
    assert fields["total_aligned_length"] == 38000000.0
    assert fields["total_length"] == 39100000.0
    assert fields["n_contigs"] == 100
    assert fields["mean_contig_length"] == 391000.0
    m = accuracy(fields)
    # Hand-computed: 19 misassemblies / 38 Mbp aligned = 0.5 per Mbp.
    assert abs(m["misassemblies_per_mbp"] - 0.5) < 1e-12
    f_fraction = 92.5 / 100.0
    f_misassemblies = 1.0 / (1.0 + 0.5 / 10.0)  # smooth decay, = 1/1.05
    f_duplication = 1.0 - min(1.0, abs(1.02 - 1.0))
    f_mismatches = 10.0 ** (-(120.5 + 30.25) / 5000.0)
    assert abs(m["factor_genome_fraction"] - f_fraction) < 1e-12
    assert abs(m["factor_misassemblies"] - f_misassemblies) < 1e-12
    assert abs(m["factor_duplication"] - f_duplication) < 1e-12
    assert abs(m["factor_mismatches"] - f_mismatches) < 1e-12
    expected = f_fraction * f_misassemblies * f_duplication * f_mismatches
    assert abs(m["asm_accuracy"] - expected) < 1e-12


def test_parse_report_requires_total_length():
    text = REPORT.replace("Total length\t39100000\n", "")
    with pytest.raises(ValueError, match="total_length"):
        parse_report(_write(text))


def test_parse_report_requires_eligible_contig_count() -> None:
    """Threshold-specific counts cannot replace the min-contig count."""
    text = REPORT.replace("# contigs\t100\n", "")
    with pytest.raises(ValueError, match="n_contigs"):
        parse_report(_write(text))


@pytest.mark.parametrize("count", ["-", "oops", "0", "-1", "nan", "inf", "-inf", "1.5"])
def test_parse_report_rejects_invalid_contig_counts(count: str) -> None:
    """The denominator must be a finite positive integer."""
    text = REPORT.replace("# contigs\t100\n", f"# contigs\t{count}\n")
    with pytest.raises(ValueError, match="n_contigs"):
        parse_report(_write(text))


def test_missing_contigs_failed():
    tmp = Path(tempfile.mkdtemp())
    private = tmp / "private"
    (private / "refs").mkdir(parents=True)
    (private / "refs" / "g1.fna").write_text(">chr1\nACGT\n")
    with pytest.raises(_module.InvalidOutputError, match="no contigs"):
        score_run(tmp, tmp / "contigs.fa", private, 1.0)


def test_existing_assessment_is_preserved(tmp_path: Path) -> None:
    """Rescoring must preserve the previous QUAST evidence directory."""
    (tmp_path / "refs").mkdir()
    (tmp_path / "refs/g.fna").write_text(">g\nACGT\n", encoding="utf-8")
    contigs = tmp_path / "contigs.fa"
    contigs.write_text(">g\nACGT\n", encoding="utf-8")
    (tmp_path / "metaquast").mkdir()
    marker = tmp_path / "metaquast/keep.txt"
    marker.write_text("historical evidence", encoding="utf-8")
    result = score_run(tmp_path, contigs, tmp_path, 1)
    assert result["failed"] is True
    assert "already exists" in result["reason"]
    assert marker.read_text(encoding="utf-8") == "historical evidence"


def test_misassembly_factor_decays_without_flattening():
    fields = parse_report(_write(REPORT_CLAMPED))
    assert fields["nga50"] is None
    assert fields["largest_alignment"] is None  # row absent entirely
    m = accuracy(fields)
    assert m["misassemblies_per_mbp"] == 500.0
    # 500 per Mbp is a wreck, but the factor must stay above zero so two
    # wrecks still rank: 1 / (1 + 500/10) = 1/51.
    assert abs(m["factor_misassemblies"] - 1.0 / 51.0) < 1e-12
    assert m["asm_accuracy"] > 0.0
    assert m["asm_accuracy"] < 0.05


@pytest.mark.parametrize("reference_count", [500, 1000])
def test_reference_arguments_fit_exec_limit(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, reference_count: int
) -> None:
    """Launch the exact selected references without a long absolute argument."""
    private = tmp_path / ("long-private-path-" * 8)
    refs = private / "refs"
    refs.mkdir(parents=True)
    expected = [refs / f"g{index:04}.fna" for index in range(reference_count)]
    for reference in expected:
        reference.write_text(">g\nACGT\n", encoding="utf-8")
    (refs / "excluded.fa").write_text(">extra\nACGT\n", encoding="utf-8")
    (refs / "nested").mkdir()
    (refs / "nested/excluded.fna").write_text(">extra\nACGT\n", encoding="utf-8")
    contigs = tmp_path / "original.fa"
    contigs.write_text(">g\nACGT\n", encoding="utf-8")
    output = tmp_path / "output"
    output.mkdir()
    (output / "contigs.fa").symlink_to(contigs)
    monkeypatch.chdir(tmp_path)
    real_run = subprocess.run

    def filter_fixture(source: Path, destination: Path, env: dict[str, str]) -> None:
        """Keep the test at the launch boundary without invoking seqkit."""
        destination.write_bytes(source.read_bytes())

    def launch_probe(command: list[str], **kwargs: Any) -> subprocess.CompletedProcess:
        """Exercise the kernel argument limit before checking path semantics."""
        argument = command[command.index("-r") + 1]
        real_run(["/bin/true", argument], **(kwargs | {"check": True}))
        cwd = Path(kwargs["cwd"])
        selected = [cwd / name for name in argument.split(",")]
        assert selected == expected
        assert all(path.is_file() for path in selected)
        assert Path(command[2]) == output / "score-contigs.fa"
        assert Path(command[command.index("-o") + 1]) == output / "metaquast"
        return subprocess.CompletedProcess(command, 1)

    monkeypatch.setattr(_module, "filter_contigs", filter_fixture)
    monkeypatch.setattr(_module.subprocess, "run", launch_probe)
    assessment = score_run(tmp_path, Path("output/contigs.fa"), private, 1)
    assert assessment["failed"] is True
    assert "metaquast failed (rc=1" in assessment["reason"]
    assert (output / "metaquast.console.log").is_file()
    assert not (tmp_path / "score-contigs.fa").exists()


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__]))


@pytest.mark.parametrize("strand", ["+", "-"])
def test_competitive_yeast_mask_segments(tmp_path, strand):
    from benches.assembly.yeast_mask import mask_fasta

    source, paf, output = [
        tmp_path / n for n in ("contigs.fa", "map.paf", "bacteria.fa")
    ]
    source.write_text(">mixed\n" + "A" * 500 + "C" * 500 + "G" * 499 + "\n")

    def hit(start, end, target, matches):
        n = end - start
        ops = ([f"{n - matches}X"] if n > matches else []) + [f"{matches}="]
        cigar = "".join(ops if strand == "+" else ops[::-1])
        return f"mixed\t1499\t{start}\t{end}\t{strand}\t{target}\t2000\t0\t{n}\t{matches}\t{n}\t60\tcg:Z:{cigar}\n"

    paf.write_text(
        hit(0, 1000, "fungal", 985)
        + hit(0, 500, "bacterial", 487)
        + hit(1000, 1499, "bacterial", 499)
    )
    mask_fasta(source, paf, {"fungal"}, output)
    assert (
        "".join(s for s in output.read_text().splitlines() if not s.startswith(">"))
        == "A" * 500
    )
    paf.write_text(hit(250, 749, "fungal", 499))
    mask_fasta(source, paf, {"fungal"}, output)
    assert (
        "".join(s for s in output.read_text().splitlines() if not s.startswith(">"))
        == "A" * 500 + "C" * 500 + "G" * 499
    )


@pytest.mark.parametrize(
    "payload", [b"", b"junk", b">a\n" + b"!" * 600 + b"\n", b">a\n"]
)
def test_corrupt_contigs_are_invalid_before_quast(tmp_path, payload):
    refs = tmp_path / "refs"
    refs.mkdir()
    (refs / "g.fna").write_text(">g\nACGT\n")
    candidate = tmp_path / "contigs.fa"
    candidate.write_bytes(payload)
    with pytest.raises(_module.InvalidOutputError):
        score_run(tmp_path, candidate, tmp_path, None)


def test_fungal_archive_authenticates_member_bytes(tmp_path, monkeypatch):
    import hashlib
    import zipfile
    from benches.assembly import yeast_mask

    species = "Saccharomyces_cerevisiae"
    member = "folder/" + species + "_draft_genome.fasta"
    raw = b">s\r\nACGT\r\n"
    archive = tmp_path / "fixture.zip"
    with zipfile.ZipFile(archive, "w") as bundle:
        bundle.writestr(member, raw)
    with pytest.raises(ValueError, match="SHA-256"):
        yeast_mask.archive_references("easy-long", archive, tmp_path)
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    monkeypatch.setitem(yeast_mask.PANELS, "easy-long", (digest, {species: 1}))
    files, receipt = yeast_mask.archive_references("easy-long", archive, tmp_path)
    assert files[species].read_bytes() == raw
    assert receipt == {
        "verified_archive": True,
        "archive_sha256": digest,
        "members": {species: member},
        "member_sha256": {species: hashlib.sha256(raw).hexdigest()},
    }


@pytest.mark.parametrize("competing", [False, True])
def test_yeast_replay_uses_original_bacterial_denominator(
    tmp_path, monkeypatch, competing
):
    """Recover both complete bacterial references after masking a chimeric fungal tail."""
    bin_dir = _module.ROOT / ".pixi/envs/assembly/bin"
    if not all(
        (bin_dir / tool).is_file() for tool in ("metaquast.py", "minimap2", "seqkit")
    ):
        pytest.skip("pinned assembly assessment environment unavailable")
    monkeypatch.setattr(_module.os, "sched_getaffinity", lambda _: {0})
    rng = random.Random(42)
    bacteria = ["".join(rng.choices("ACGT", k=60_000)) for _ in range(2)]
    private = tmp_path / "private"
    refs = private / "refs"
    refs.mkdir(parents=True)
    fungal_ref = tmp_path / "yeast.fa"
    assembly = tmp_path / "mixed.fa"
    expected = bacteria.copy()
    if competing:
        # A 5 kb overlap is 97% fungal and about 97.4% bacterial.
        # Whole-hit fungal identity exceeds 98.6% because its tail is exact.
        def mutate(sequence, count):
            bases = list(sequence)
            for pos in rng.sample(range(60, len(bases) - 60), count):
                bases[pos] = {"A": "C", "C": "G", "G": "T", "T": "A"}[bases[pos]]
            return "".join(bases)

        def oriented(seq, i):
            return seq if i == 0 else seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]

        tails = ["".join(rng.choices("ACGT", k=6000)) for _ in bacteria]
        fungal_ref.write_text(
            "".join(
                f">f{i}\n{mutate(q[-5000:], 150)}{tails[i]}\n"
                for i, q in enumerate(bacteria)
            )
        )
        assembly.write_text(
            "".join(
                f">q{i}\n{oriented(q + tails[i], i)}\n" for i, q in enumerate(bacteria)
            )
        )
        expected = [oriented(q, i) for i, q in enumerate(bacteria)]
        references = [mutate(q, 1560) for q in bacteria]
    else:
        yeast = "".join(rng.choices("ACGT", k=3000))
        fungal_ref.write_text(f">yeast\n{yeast}\n")
        assembly.write_text(f">chimera\n{bacteria[0]}{yeast}\n>pure\n{bacteria[1]}\n")
        references = bacteria
    for i, sequence in enumerate(references):
        (refs / f"genome{i}.fna").write_text(f">r{i}\n{sequence}\n")
    dataset = tmp_path / "easy-long"
    dataset.mkdir()
    (dataset / "manifest.tsv").write_text(
        "sample\ttech\tfiles\nfixture\thifi\treads.fq\n"
    )
    (dataset / "reads.fq").write_text(
        "@read\n" + bacteria[0][:2000] + "\n+\n" + "I" * 2000 + "\n"
    )

    replay = tmp_path / "replay"
    metrics = score_bacterial_sensitivity(
        dataset,
        assembly,
        private,
        replay,
        fungal_refs={"Saccharomyces_cerevisiae": fungal_ref},
        allow_unverified_refs=True,
    )
    assert not metrics["failed"]
    assert metrics["assembly_scoring_version"] == "2.1.0"
    assert metrics["asm_quality"] > 0
    if not competing:
        assert metrics["asm_quality"] == pytest.approx(1.0)
    assert (replay / "bacterial-contigs.fa").read_text().splitlines()[1::2] == expected
    assert metrics["yeast_mask"]["masked_bp"] == (12000 if competing else 3000)
    assert metrics["yeast_mask"]["unaligned_bp"] == 0
    assert metrics["yeast_mask"]["verified_archive"] is False
    assert metrics["yeast_mask"]["retained_bp"] == 120_000
    digest = hashlib.sha256(fungal_ref.read_bytes()).hexdigest()
    assert metrics["yeast_mask"]["member_sha256"] == {
        "Saccharomyces_cerevisiae": digest
    }


def test_unverified_fungal_references_require_explicit_opt_in(tmp_path):
    with pytest.raises(ValueError, match="pinned fungal archive"):
        score_bacterial_sensitivity(
            tmp_path / "easy-long",
            tmp_path / "asm",
            tmp_path,
            tmp_path / "replay",
            fungal_refs={"Saccharomyces_cerevisiae": tmp_path / "draft"},
        )


@pytest.mark.parametrize("strand", ["+", "-"])
def test_interval_identity_indels_and_endpoint_deletions(strand):
    from fractions import Fraction
    from benches.assembly.yeast_mask import _cigar_spans, _identity

    ops = ["2=", "1D", "2=", "1I", "1X", "1D", "2="]
    spans = _cigar_spans(0, 8, strand, "".join(ops if strand == "+" else ops[::-1]))
    assert _identity(spans, 0, 6) == Fraction(4, 7)
    assert _identity(spans, 2, 6) == Fraction(2, 5)
    assert _identity(spans, 6, 8) == Fraction(2, 3)
    assert _identity(spans, 0, 8) == Fraction(6, 10)
    terminal = _cigar_spans(0, 2, strand, "2=1D" if strand == "+" else "1D2=")
    assert _identity(terminal, 0, 2) == Fraction(2, 3)
