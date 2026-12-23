"""Prepare the genecalling datasets from the pinned RefSeq downloads.

`nbb fetch genecalling --rebuild` runs this after 01_fetch.py, which has
verified every file. Run by hand with dataset names, it builds only those
(`02_prepare.py --datasets code25`) and leaves the other directories alone. For the dev
set and each dataset of bench.toml it writes

    $NBB_DATA/processed/genecalling/<dataset>/<item>/genome.fna
    $NBB_DATA/private/genecalling/<dataset>/<item>/truth.tsv
    $NBB_DATA/private/genecalling/<dataset>/<item>/starts.tsv   (verified starts)

The dev set goes to `dev/mini` under both roots. A tool sees only the opaque
`genome.fna`: contigs are renamed c000001, c000002, ... after sorting by
length (longest first) and SHA-256 of the sequence, and items are named i01,
i02, ... in the same way, so no accession, organism or truth order reaches
`processed/`. score.py describes the format of truth.tsv.

Layouts, set per dataset in bench.toml:

* `isolates` (default): one genome per item, whole records.
* `contig-sets`: `genomes_per_item` genomes per item, spread over the items by
  GC content, cut into contigs of `contig_bp_min` to `contig_bp_max` bases (log
  uniform) and reverse-complemented at random, with a fixed `seed`.

Truth comes from the RefSeq GFF3 CDS rows. A CDS is an `ignore` interval
(neither a hit nor a miss) when it is a pseudogene, a programmed frameshift
or other annotation exception, partial, in several segments, not a multiple
of three, not ended by a stop codon of its genetic code, or past the end of
its record (a gene across the origin of a circular genome; both of its parts, the
tail and the part wrapped onto the record start, are masked). A gene cut by a
contig end is `cds5p` when its whole stop codon and at least MIN_PIECE_NT
bases lie on the contig, and `ignore` otherwise.
"""

import argparse
import bisect
import gzip
import hashlib
import math
import os
import random
import shutil
from collections import Counter
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, replace
from pathlib import Path
from urllib.parse import unquote

import tomllib

BENCH_DIR = Path(__file__).resolve().parents[1]
FNA_SUFFIX = "_genomic.fna.gz"
GFF_SUFFIX = "_genomic.gff.gz"
VERIFIED_PREFIX = "verified.gff#"
LINE_WIDTH = 80
MIN_PIECE_NT = 90
DEFAULT_TABLE = "11"
STOPS_BY_TABLE = {
    "1": {"TAA", "TAG", "TGA"},
    "4": {"TAA", "TAG"},
    "11": {"TAA", "TAG", "TGA"},
    "15": {"TAA", "TGA"},
    "16": {"TAA", "TGA"},
    "25": {"TAA", "TAG"},
}
COMPLEMENT = str.maketrans("ACGT", "TGCA")
FLIP = {"+": "-", "-": "+"}
IGNORE_FLAGS = ("pseudo", "exception", "transl_except", "partial")
TRUTH_HEADER = "contig\tleft\tright\tstrand\tkind\ttransl_table\n"
STARTS_HEADER = "contig\tleft\tright\tstrand\n"


@dataclass(frozen=True, slots=True)
class Row:
    """One truth interval: 1-based, inclusive, stop codon included."""

    contig: str
    left: int
    right: int
    strand: str
    kind: str
    transl_table: str = DEFAULT_TABLE

    @property
    def stop(self) -> int:
        """Coordinate of the 3' end."""
        return self.right if self.strand == "+" else self.left


@dataclass(frozen=True, slots=True)
class Piece:
    """A stretch of a source record that becomes one output contig."""

    source: str
    start: int
    end: int
    reverse: bool
    sequence: str
    name: str = ""


@dataclass(frozen=True, slots=True)
class Genome:
    """The records and truth of one assembly; record names carry the accession."""

    accession: str
    records: dict[str, str]
    truth: list[Row]
    reasons: Counter


@dataclass(frozen=True, slots=True)
class Item:
    """One scored unit: named contigs, their truth and their verified starts."""

    contigs: list[tuple[str, str]]
    truth: list[Row]
    starts: list[Row] | None


def reverse_complement(sequence: str) -> str:
    """Return the reverse complement of an upper-case DNA sequence."""
    return sequence[::-1].translate(COMPLEMENT)


def read_fasta(path: Path) -> dict[str, str]:
    """Read a gzipped FASTA file into name -> upper-case sequence."""
    records: dict[str, list[str]] = {}
    name = ""
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                records[name] = []
            else:
                records[name].append(line.strip().upper())
    return {name: "".join(parts) for name, parts in records.items()}


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    """Write records as FASTA with fixed-width lines."""
    with path.open("w", encoding="utf-8") as handle:
        for name, sequence in records:
            handle.write(f">{name}\n")
            for start in range(0, len(sequence), LINE_WIDTH):
                handle.write(sequence[start : start + LINE_WIDTH] + "\n")


def parse_attributes(text: str) -> dict[str, str]:
    """Split a GFF3 attribute column into key -> decoded value."""
    pairs = (item.partition("=") for item in text.split(";") if item)
    return {key: unquote(value) for key, _, value in pairs}


def stop_codon(sequence: str, left: int, right: int, strand: str) -> str:
    """Return the last codon of a CDS on its own strand."""
    if strand == "+":
        return sequence[right - 3 : right]
    return reverse_complement(sequence[left - 1 : left + 2])


def classify_cds(
    segments: list[tuple[int, int, str]], attributes: dict[str, str], sequence: str
) -> tuple[str, str]:
    """Return (kind, reason) for the segments of one CDS feature."""
    reason = ignore_reason(segments, attributes, sequence)
    return ("ignore", reason) if reason else ("cds", "complete")


def ignore_reason(
    segments: list[tuple[int, int, str]], attributes: dict[str, str], sequence: str
) -> str | None:
    """Return why a CDS feature is not scored, or None when it is scored."""
    if len(segments) > 1:
        return "multi-segment"
    left, right, strand = segments[0]
    flag = next((name for name in IGNORE_FLAGS if name in attributes), None)
    stops = STOPS_BY_TABLE.get(attributes.get("transl_table", DEFAULT_TABLE))
    problems = (
        ("wraps-origin", right > len(sequence)),
        (flag or "", flag is not None),
        ("unknown-table", stops is None),
        ("length", (right - left + 1) % 3 != 0),
        ("no-stop", stop_codon(sequence, left, right, strand) not in (stops or ())),
    )
    return next((reason for reason, found in problems if found), None)


def read_truth(path: Path, records: dict[str, str]) -> tuple[list[Row], Counter]:
    """Read a RefSeq GFF3 into truth rows on the record names, with reason counts."""
    features: dict[str, list[tuple[str, int, int, str]]] = {}
    attributes: dict[str, dict[str, str]] = {}
    rows: set[Row] = set()
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#") or len(fields) < 9:
                continue
            attrs = parse_attributes(fields[8])
            left, right = int(fields[3]), int(fields[4])
            if fields[2] == "CDS":
                features.setdefault(attrs["ID"], []).append(
                    (fields[0], left, right, fields[6])
                )
                attributes[attrs["ID"]] = attrs
            elif fields[2] == "pseudogene" or "pseudo" in attrs:
                rows.add(Row(fields[0], left, right, fields[6], "ignore"))
    reasons: Counter = Counter()
    for feature_id, parts in features.items():
        segments = [(left, right, strand) for _, left, right, strand in parts]
        kind, reason = classify_cds(
            segments, attributes[feature_id], records[parts[0][0]]
        )
        reasons[reason] += 1
        table = (
            DEFAULT_TABLE
            if kind == "ignore"
            else attributes[feature_id].get("transl_table", DEFAULT_TABLE)
        )
        rows.update(Row(c, left, right, s, kind, table) for c, left, right, s in parts)
    projected = {
        part for row in rows for part in project_origin(row, len(records[row.contig]))
    }
    return sorted(projected, key=row_order), reasons


def project_origin(row: Row, length: int) -> list[Row]:
    """Split a row that runs past the record end into its tail and wrapped head.

    RefSeq writes a gene across the origin of a circular genome as one feature
    with an end beyond the sequence length; the part beyond it lies at the
    start of the record, on the same strand.
    """
    if row.right <= length:
        return [row]
    return [replace(row, right=length), replace(row, left=1, right=row.right - length)]


def row_order(row: Row) -> tuple[str, int, int, str, str, str]:
    """Sort key of truth rows."""
    return (row.contig, row.left, row.right, row.strand, row.kind, row.transl_table)


def sequence_key(sequence: str) -> tuple[int, str]:
    """Public ordering key: longer first, then SHA-256 of the sequence."""
    return (-len(sequence), hashlib.sha256(sequence.encode()).hexdigest())


def load_genome(downloads: Path, stem: str) -> Genome:
    """Read the FASTA and GFF3 of one assembly; names become `<accession>:<record>`."""
    accession = stem[:15]
    records = read_fasta(downloads / (stem + FNA_SUFFIX))
    rows, reasons = read_truth(downloads / (stem + GFF_SUFFIX), records)
    prefix = f"{accession}:"
    return Genome(
        accession,
        {prefix + name: seq for name, seq in records.items()},
        [replace(row, contig=prefix + row.contig) for row in rows],
        reasons,
    )


def whole_pieces(genome: Genome) -> list[Piece]:
    """Return one forward piece per record of a genome."""
    return [
        Piece(name, 0, len(seq), False, seq) for name, seq in genome.records.items()
    ]


def cut_pieces(genome: Genome, config: dict) -> list[Piece]:
    """Cut every record into contigs with log-uniform lengths, some reversed."""
    low, high = config["contig_bp_min"], config["contig_bp_max"]
    digest = hashlib.sha256("".join(genome.records.values()).encode()).hexdigest()
    rng = random.Random(f"{config['seed']}:{digest}")
    pieces = []
    for name, sequence in genome.records.items():
        start = 0
        while len(sequence) - start >= low:
            length = round(math.exp(rng.uniform(math.log(low), math.log(high))))
            if len(sequence) - start - length < low:
                length = len(sequence) - start
            part = sequence[start : start + length]
            reverse = rng.random() < 0.5
            sequence_out = reverse_complement(part) if reverse else part
            pieces.append(Piece(name, start, start + length, reverse, sequence_out))
            start += length
    return pieces


def name_pieces(pieces: list[Piece]) -> list[Piece]:
    """Order pieces by the public key and give them opaque names."""
    ordered = sorted(pieces, key=lambda piece: sequence_key(piece.sequence))
    return [
        replace(piece, name=f"c{number:06d}")
        for number, piece in enumerate(ordered, start=1)
    ]


def local_interval(piece: Piece, left: int, right: int) -> tuple[int, int] | None:
    """Clip a source interval to a piece; return 1-based piece coordinates."""
    low, high = max(left - 1, piece.start), min(right, piece.end)
    if low >= high:
        return None
    low, high = low - piece.start, high - piece.start
    if piece.reverse:
        size = piece.end - piece.start
        low, high = size - high, size - low
    return low + 1, high


def stop_span(row: Row) -> tuple[int, int]:
    """Return the 0-based half-open source span of the stop codon of a row."""
    if row.strand == "+":
        return row.right - 3, row.right
    return row.left - 1, row.left + 2


def cut_kind(row: Row, piece: Piece, overlap_nt: int) -> str:
    """Return the kind of the piece of a gene that a contig end cut."""
    low, high = stop_span(row)
    holds_stop = piece.start <= low and high <= piece.end
    return "cds5p" if holds_stop and overlap_nt >= MIN_PIECE_NT else "ignore"


def map_row(row: Row, pieces: list[Piece], starts: list[int]) -> list[Row]:
    """Map one source truth row onto the sorted pieces of its record."""
    first = max(bisect.bisect_right(starts, row.left - 1) - 1, 0)
    parts = []
    for piece in pieces[first:]:
        if piece.start >= row.right:
            break
        interval = local_interval(piece, row.left, row.right)
        if interval:
            parts.append((piece, interval))
    size = row.right - row.left + 1
    is_whole = len(parts) == 1 and parts[0][1][1] - parts[0][1][0] + 1 == size
    mapped = []
    for piece, (left, right) in parts:
        kind = row.kind
        if row.kind == "cds" and not is_whole:
            kind = cut_kind(row, piece, right - left + 1)
        strand = FLIP[row.strand] if piece.reverse else row.strand
        mapped.append(Row(piece.name, left, right, strand, kind, row.transl_table))
    return mapped


def map_rows(rows: Iterable[Row], pieces: list[Piece]) -> list[Row]:
    """Map source rows onto named pieces; the result is sorted."""
    by_source: dict[str, list[Piece]] = {}
    for piece in sorted(pieces, key=lambda p: (p.source, p.start)):
        by_source.setdefault(piece.source, []).append(piece)
    starts = {source: [p.start for p in parts] for source, parts in by_source.items()}
    mapped = []
    for row in rows:
        mapped += map_row(
            row, by_source.get(row.contig, []), starts.get(row.contig, [])
        )
    return sorted(mapped, key=row_order)


def read_verified(path: Path, genomes: list[Genome]) -> list[Row]:
    """Read a StartLink-exp verified.gff as rows on the record names of its genome."""
    names = {
        name.partition(":")[2].partition(".")[0]: name
        for genome in genomes
        for name in genome.records
    }
    rows = []
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "CDS":
                continue
            contig = names[fields[0].partition(".")[0]]
            rows.append(Row(contig, int(fields[3]), int(fields[4]), fields[6], "cds"))
    return rows


def build_item(genomes: list[Genome], layout: dict, verified: list[Row] | None) -> Item:
    """Build one item from its genomes: whole records or cut contigs."""
    cutting = layout.get("layout", "isolates") == "contig-sets"
    pieces = []
    for genome in genomes:
        pieces += cut_pieces(genome, layout) if cutting else whole_pieces(genome)
    pieces = name_pieces(pieces)
    truth = map_rows([row for g in genomes for row in g.truth], pieces)
    starts = None if verified is None else map_rows(verified, pieces)
    contigs = [(piece.name, piece.sequence) for piece in pieces]
    return Item(contigs, truth, starts)


def gc_fraction(sequence: str) -> float:
    """Return the G+C fraction of a sequence."""
    return (sequence.count("G") + sequence.count("C")) / max(len(sequence), 1)


def group_genomes(genomes: list[Genome], per_item: int) -> list[list[Genome]]:
    """Spread genomes over items so that every item covers the GC range."""
    ranked = sorted(
        genomes,
        key=lambda g: (
            gc_fraction("".join(g.records.values())),
            sequence_key("".join(g.records.values())),
        ),
    )
    n_items = len(ranked) // per_item
    return [ranked[index::n_items] for index in range(n_items)]


def item_key(item: Item) -> tuple[int, str]:
    """Public ordering key of items: more bases first, then SHA-256 of the FASTA."""
    text = "".join(f">{name}\n{sequence}\n" for name, sequence in item.contigs)
    return sequence_key(text)


def write_item(name: str, item: Item, processed: Path, private: Path) -> None:
    """Write the tool-visible and the private files of one item."""
    (processed / name).mkdir(parents=True)
    (private / name).mkdir(parents=True)
    write_fasta(processed / name / "genome.fna", item.contigs)
    with (private / name / "truth.tsv").open("w", encoding="utf-8") as handle:
        handle.write(TRUTH_HEADER)
        for row in item.truth:
            handle.write(
                f"{row.contig}\t{row.left}\t{row.right}\t{row.strand}\t{row.kind}\t{row.transl_table}\n"
            )
    if item.starts is not None:
        with (private / name / "starts.tsv").open("w", encoding="utf-8") as handle:
            handle.write(STARTS_HEADER)
            for row in item.starts:
                handle.write(f"{row.contig}\t{row.left}\t{row.right}\t{row.strand}\n")


def dataset_stems(table: dict) -> list[str]:
    """Return the sorted file stems (accession and assembly name) of a dataset."""
    names = (url.rsplit("/", 1)[-1] for url in table["source_urls"])
    return sorted(n[: -len(FNA_SUFFIX)] for n in names if n.endswith(FNA_SUFFIX))


def verified_paths(table: dict, downloads: Path) -> list[Path]:
    """Return the downloaded StartLink-exp files that a dataset pins."""
    names = (url.rsplit("/", 1)[-1] for url in table["source_urls"])
    return [downloads / n for n in names if n.startswith(VERIFIED_PREFIX)]


def check_verified(item: Item) -> None:
    """Raise unless every verified start belongs to a complete truth gene."""
    stops = {(r.contig, r.strand, r.stop) for r in item.truth if r.kind == "cds"}
    missing = [
        row
        for row in item.starts or []
        if (row.contig, row.strand, row.stop) not in stops
    ]
    if missing:
        raise ValueError(
            f"{len(missing)} verified genes lack a RefSeq stop: {missing[:3]}"
        )


def build_dataset(table: dict, downloads: Path) -> list[Item]:
    """Build the items of one dataset from its pins, in public order."""
    genomes = [load_genome(downloads, stem) for stem in dataset_stems(table)]
    verified = [
        row
        for path in verified_paths(table, downloads)
        for row in read_verified(path, genomes)
    ]
    if table.get("layout") == "contig-sets":
        groups = group_genomes(genomes, table["genomes_per_item"])
    else:
        groups = [[genome] for genome in genomes]
    items = []
    for group in groups:
        names = {name for genome in group for name in genome.records}
        own = [row for row in verified if row.contig in names]
        item = build_item(group, table, own or None)
        check_verified(item)
        items.append(item)
    return sorted(items, key=item_key)


def summary(name: str, items: list[Item]) -> str:
    """Return one line per item: contigs, bases and truth counts."""
    lines = []
    for number, item in enumerate(items, start=1):
        kinds = Counter(row.kind for row in item.truth)
        bases = sum(len(sequence) for _, sequence in item.contigs)
        starts = 0 if item.starts is None else len(item.starts)
        lines.append(
            f"{name}/i{number:02d}: {len(item.contigs)} contigs, {bases} bases, "
            f"truth {dict(kinds)}, verified starts {starts}"
        )
    return "\n".join(lines)


def prepare(name: str, table: dict, data: Path) -> None:
    """Build one dataset and replace its processed and private directories."""
    items = build_dataset(table, data / "raw" / "downloads")
    processed = data / "processed" / "genecalling" / name
    private = data / "private" / "genecalling" / name
    for root in (processed, private):
        shutil.rmtree(root, ignore_errors=True)
    for number, item in enumerate(items, start=1):
        write_item(f"i{number:02d}", item, processed, private)
    print(summary(name, items), flush=True)


def select_tables(config: dict, names: Sequence[str] | None) -> list[tuple[str, dict]]:
    """Return (name, table) of the named datasets, or of the dev set and all."""
    tables = {"dev/mini": config["dev"]["mini"]}
    tables.update(
        (key, row)
        for key, row in config["datasets"].items()
        if row.get("preparation") != "staged"
    )
    unknown = [name for name in names or [] if name not in tables]
    if unknown:
        raise ValueError(f"unknown dataset {unknown}; choose from {sorted(tables)}")
    return [(name, tables[name]) for name in names or tables]


def parse_args(argv: Sequence[str] | None) -> argparse.Namespace:
    """Parse the command line."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--datasets",
        nargs="+",
        help="build only these datasets (dev/mini or a name of bench.toml) and"
        " leave the others as they are (default: all)",
    )
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    """Prepare the named datasets, or the dev set and every dataset of bench.toml."""
    args = parse_args(argv)
    with (BENCH_DIR / "bench.toml").open("rb") as handle:
        config = tomllib.load(handle)
    data = Path(os.environ["NBB_DATA"])
    for name, table in select_tables(config, args.datasets):
        prepare(name, table, data)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
