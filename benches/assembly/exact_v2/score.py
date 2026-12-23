"""Assess assembly correctness, corrected contiguity and read support.

MetaQUAST 5.3.0 evaluates explicit private references as linear sequences,
splitting corrected blocks at local and extensive misassemblies. The retained
four-factor asm_accuracy formula multiplies genome fraction by misassembly,
duplication and base-error penalties. asm_quality multiplies it by capped
corrected contiguity over all accepted output bases. Both use contigs >=500 bp.
Full-library minimap2 read support is reported separately. Evaluation policy
and the complete formula are in docs/reference/metrics.md.

Missing output, failed assessment or inconsistent receipts return failed=True.
An existing assessment is preserved; rescore into a new evidence directory.
Missing private references raise because that is a harness setup error.
"""

import math
import hashlib
import os
import subprocess
from pathlib import Path

from benches.assembly.assessment import (
    ReadLibraryError,
    InvalidOutputError,
    filter_contigs,
    load_corrected_blocks,
    map_reads,
)
from nbb.contiguity import capped_contiguity

ROOT = Path(__file__).resolve().parents[3]
SCORING_VERSION = "2.1.0"

# combined_reference/report.tsv row label -> metrics key. Values are "-"
# (or the row is absent) when MetaQUAST could not compute them.
ROWS = {
    "Genome fraction (%)": "genome_fraction",
    "NGA50": "nga50",
    "N50": "n50",
    "# misassemblies": "misassemblies",
    "Duplication ratio": "duplication_ratio",
    "# mismatches per 100 kbp": "mismatches",
    "# indels per 100 kbp": "indels",
    "Largest alignment": "largest_alignment",
    "Total aligned length": "total_aligned_length",
    "Total length": "total_length",
    "# contigs": "n_contigs",
}
REQUIRED = (
    "genome_fraction",
    "misassemblies",
    "duplication_ratio",
    "mismatches",
    "indels",
    "total_aligned_length",
    "total_length",
    "n_contigs",
)
OPTIONAL = ("nga50", "largest_alignment", "n50")


def parse_report(path: Path) -> dict:
    """Parse combined_reference/report.tsv for one assembly.

    Return {genome_fraction (0..1 fraction), nga50, misassemblies,
    duplication_ratio, mismatches_per_100kb (mismatches + indels),
    largest_alignment, total_aligned_length, total_length (all contigs of
    at least --min-contig, aligned or not), n_contigs, mean_contig_length
    (total_length / n_contigs, in bp), n50}; nga50/largest_alignment/n50 are
    None when MetaQUAST prints "-" or omits the row.  Raises ValueError
    on a missing or unparseable required row or a contig count that is
    not a finite positive integer.
    """
    raw = {}
    for line in Path(path).read_text().splitlines():
        parts = line.split("\t")
        if len(parts) >= 2 and parts[0] in ROWS:
            raw[ROWS[parts[0]]] = parts[1].strip()
    fields = {}
    for key in REQUIRED:
        if key not in raw:
            raise ValueError(f"{path}: required row for {key!r} missing")
        try:
            fields[key] = float(raw[key])
        except ValueError:
            raise ValueError(f"{path}: bad value {raw[key]!r} for {key!r}")
    n_contigs = fields["n_contigs"]
    if not math.isfinite(n_contigs) or n_contigs <= 0 or not n_contigs.is_integer():
        raise ValueError(f"{path}: bad value {raw['n_contigs']!r} for 'n_contigs'")
    fields["n_contigs"] = int(n_contigs)
    fields["mean_contig_length"] = fields["total_length"] / n_contigs
    for key in OPTIONAL:
        value = raw.get(key, "-")
        fields[key] = None if value == "-" else float(value)
    fields["genome_fraction"] = fields["genome_fraction"] / 100.0
    fields["mismatches_per_100kb"] = fields.pop("mismatches") + fields.pop("indels")
    return fields


def accuracy(fields: dict) -> dict:
    """The bounded-product primary metric and its factors, from
    parse_report fields.  With zero aligned bases misassemblies_per_mbp
    is set to 0 (the genome-fraction factor is already 0)."""
    aligned_mbp = fields["total_aligned_length"] / 1e6
    per_mbp = fields["misassemblies"] / aligned_mbp if aligned_mbp > 0 else 0.0
    f_fraction = fields["genome_fraction"]
    # Smooth decay, not a clamp: a hard 1 - per_mbp/10 sends every assembly
    # above 10 misassemblies per Mbp to exactly 0, which cost all ranking
    # power on the first real run (megahit recovered 79 percent of the
    # genomes yet scored 0.0000).  This halves the factor at 10 per Mbp and
    # keeps ordering everywhere.
    f_misassemblies = 1.0 / (1.0 + per_mbp / 10.0)
    f_duplication = 1.0 - min(1.0, abs(fields["duplication_ratio"] - 1.0))
    f_mismatches = 10.0 ** (-fields["mismatches_per_100kb"] / 5000.0)
    return {
        "misassemblies_per_mbp": per_mbp,
        "factor_genome_fraction": f_fraction,
        "factor_misassemblies": f_misassemblies,
        "factor_duplication": f_duplication,
        "factor_mismatches": f_mismatches,
        "asm_accuracy": f_fraction * f_misassemblies * f_duplication * f_mismatches,
    }


def score_run(dataset_dir: Path, out_path: Path, private_dir: Path,
              wall_s: float | None) -> dict:
    """Score out_path (contigs.fa) against private_dir/refs/*.fna.

    Use MetaQUAST 5.3.0 under <out_path parent>/metaquast. Existing evidence
    is never replaced. Include corrected contiguity, N50 and read support.

    Return accuracy factors, asm_quality, corrected_contiguity and its block
    count, contig count/bases/N50, mapped/total reads and their fraction, plus
    assembly_scoring_version. Bad output or assessment returns failed/reason;
    inconsistent input read counts return host_error and stop record creation.
    """
    out_path = Path(out_path).absolute()
    refs_dir = (Path(private_dir) / "refs").resolve()
    refs = sorted(refs_dir.glob("*.fna"))
    if not refs:
        raise ValueError(f"no reference genomes under {private_dir}/refs "
                         "(run workflow/01_fetch_prepare.py)")
    if not out_path.is_file() or out_path.stat().st_size == 0:
        raise InvalidOutputError("no contigs written")

    quast_dir = out_path.parent / "metaquast"
    if quast_dir.exists():
        return {
            "failed": True,
            "reason": "assessment already exists; use a new output directory",
        }
    log = out_path.parent / "metaquast.console.log"
    env = dict(os.environ)
    envbin = ROOT / ".pixi" / "envs" / "assembly" / "bin"
    if envbin.is_dir():
        env["PATH"] = f"{envbin}:{env.get('PATH', '')}"
    threads = min(16, len(os.sched_getaffinity(0)))
    filtered = out_path.parent / "score-contigs.fa"
    try:
        filter_contigs(out_path, filtered, env)
    except OSError as error:
        return {"failed": True, "reason": str(error)}
    cmd = [
        str(envbin / "python"),
        str(Path(__file__).resolve().parents[1] / "metaquast_blocks.py"),
        str(filtered),
        "-o",
        str(quast_dir),
        "-r",
        ",".join(r.name for r in refs),
        "--unique-mapping",
        "--reuse-combined-alignments",
        "--min-contig",
        "500",
        "--min-identity",
        "90",
        "--no-check",
        "--eukaryote",
        "--strict-NA",
        "--no-plots",
        "--no-html",
        "--no-icarus",
        "--threads",
        str(threads),
    ]
    with open(log, "w") as fh:
        rc = subprocess.run(
            cmd, cwd=refs_dir, env=env, stdout=fh, stderr=subprocess.STDOUT, check=False
        ).returncode
    report = quast_dir / "combined_reference" / "report.tsv"
    if rc != 0 or not report.is_file():
        return {"failed": True,
                "reason": f"metaquast failed (rc={rc}, see {log})"}
    try:
        fields = parse_report(report)
        blocks = load_corrected_blocks(
            quast_dir / "combined_reference/corrected-blocks.json", fields
        )
        contiguity = capped_contiguity(blocks["lengths"], int(fields["total_length"]))
    except (OSError, ValueError) as e:
        return {"failed": True, "reason": str(e)}
    if fields["n50"] is None:
        return {"failed": True, "reason": "N50 missing from QUAST report"}
    try:
        mapping = map_reads(
            Path(dataset_dir),
            blocks["snapshot_path"],
            Path(private_dir),
            total_bases=int(fields["total_length"]),
            threads=threads,
            env=env,
        )
    except ReadLibraryError as error:
        return {"host_error": str(error)}
    except FileNotFoundError:
        raise
    except (OSError, ValueError) as e:
        return {"failed": True, "reason": str(e)}
    out = {"failed": False, "reason": None}
    out.update(fields)
    if out.get("nga50") is None:
        # The combined-reference report carries no NGA50; MetaQUAST writes it
        # per reference genome, which is also how CAMI II reports contiguity.
        # Median across the genomes, so one fragmented member cannot dominate.
        out["nga50"] = _median_nga50(quast_dir)
    out.update(accuracy(fields))
    out.update(mapping)
    out.update(
        {
            "asm_quality": out["asm_accuracy"] * contiguity,
            "corrected_contiguity": contiguity,
            "assembly_scoring_version": SCORING_VERSION,
            "corrected_block_count": len(blocks["lengths"]),
        }
    )
    return out


def _median_nga50(quast_dir: Path) -> float | None:
    """Median NGA50 over summary/TSV/NGA50.tsv (one row per reference)."""
    path = quast_dir / "summary" / "TSV" / "NGA50.tsv"
    if not path.is_file():
        return None
    values = []
    for line in path.read_text().splitlines()[1:]:
        parts = line.split("\t")
        if len(parts) < 2:
            continue
        try:
            values.append(float(parts[1]))
        except ValueError:
            continue  # "-" for a genome with no aligned contigs
    if not values:
        return None
    values.sort()
    mid = len(values) // 2
    return values[mid] if len(values) % 2 else (values[mid - 1] + values[mid]) / 2


def score_bacterial_sensitivity(
    dataset_dir,
    out_path,
    private_dir,
    replay_dir,
    *,
    fungal_refs=None,
    fungal_archive=None,
    allow_unverified_refs=False,
):
    """Score retained bacterial-target fragments into a fresh replay directory.

    Official replays require the pinned ZIP. Synthetic tests may supply FASTAs.
    """
    from benches.assembly.yeast_mask import archive_references, competitive_mask

    panel = Path(dataset_dir).name
    if (fungal_refs is None) == (fungal_archive is None):
        raise ValueError("supply one fungal reference source")
    if fungal_refs is not None and not allow_unverified_refs:
        raise ValueError("official replay requires the pinned fungal archive")
    directory = Path(replay_dir)
    directory.mkdir(parents=True, exist_ok=False)
    receipt = {"panel": panel, "verified_archive": False}
    if fungal_archive is not None:
        fungal_refs, evidence = archive_references(panel, fungal_archive, directory)
        receipt.update(evidence)
    else:
        receipt["member_sha256"] = {}
        for name, path in fungal_refs.items():
            with Path(path).open("rb") as stream:
                receipt["member_sha256"][name] = hashlib.file_digest(
                    stream, "sha256"
                ).hexdigest()
    bacterial = sorted((Path(private_dir) / "refs").glob("*.fna"))
    if not bacterial:
        raise ValueError("missing bacterial references")
    executable = ROOT / ".pixi/envs/assembly/bin/minimap2"
    filtered = directory / "retained-contigs.fa"
    env = {
        **os.environ,
        "PATH": str(executable.parent) + os.pathsep + os.environ.get("PATH", ""),
    }
    filter_contigs(Path(out_path), filtered, env)
    masked, details = competitive_mask(
        panel, filtered, bacterial, fungal_refs, directory, executable
    )
    metrics = (
        score_run(dataset_dir, masked, private_dir, None)
        if details["retained_bp"]
        else {"asm_quality": 0.0, "failed": False}
    )
    return {**metrics, "yeast_mask": {**receipt, **details}}
