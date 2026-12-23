#!/usr/bin/env python3
"""Fetch and prepare the orthologs benchmark datasets and disjoint dev/mini set.

Reads pinned source URLs, byte counts, and SHA-256 digests from
benches/orthologs/bench.toml (never modifies that file), verifies or downloads
all ten raw upstream files into <data>/raw/downloads/, and writes deterministic
proteomes.tar inputs and private evaluator files under <data>/:

    processed/orthologs/dev/mini/proteomes.tar
    private/orthologs/dev/mini/{ids.txt,truth.tsv}
    processed/orthologs/<dataset>/proteomes.tar
    private/orthologs/<dataset>/{ids.txt,truth.tsv[,uncertain.tsv]}
"""

import argparse
import gzip
import hashlib
import itertools
import json
import os
import re
import sys
import tarfile
import tempfile
import urllib.request
from collections import Counter, defaultdict, deque
from dataclasses import dataclass
from pathlib import Path

import tomllib
from Bio import Phylo

HERE = Path(__file__).resolve()
BENCH_DIR = HERE.parents[1]
ROOT = HERE.parents[3]
if str(BENCH_DIR) not in sys.path:
    sys.path.insert(0, str(BENCH_DIR))

import arena_input  # noqa: E402  # Standalone workflow entry point.

YGOB_SPECIES = {
    "Scerevisiae": (11, 21),
    "Skudriavzevii": (9, 23),
    "Klactis": (15,),
    "Egossypii": (16,),
    "Lkluyveri": (18,),
    "Lwaltii": (20,),
}
QFO_PAIR_RE = re.compile(r"\[\{(\d+),(\d+)\},\['([SD])'\]\]")
QFO_ENTRY_RE = re.compile(rb"^<E><OS>([A-Z0-9]+)</OS>.*?<SEQ>([A-Z]+)</SEQ></E>\s*$")
QFO_SOURCE = "https://doi.org/10.5281/zenodo.10517603"
ORTHOBENCH_ARCHIVE = "872d6f30592ab5ff837224db16a514b3f2bb916a.tar.gz"
QFO_VERTEBRATES = {
    "DANRE",
    "ORYLA",
    "LEPOC",
    "HUMAN",
    "BOVIN",
    "CANLF",
    "PANTR",
    "MOUSE",
    "RATNO",
    "CHICK",
    "XENTR",
    "MONDO",
    "GORGO",
}
QFO_BILATERIA = {
    "DROME",
    "CAEEL",
    "ANOGA",
    "TRICA",
    "HUMAN",
    "MOUSE",
    "CHICK",
    "XENTR",
    "DANRE",
    "BRAFL",
    "CIOIN",
    "ORYLA",
}
Records = dict[str, list[tuple[str, str]]]
Group = tuple[str, frozenset[int]]
Evidence = tuple[int, int, str, str]


@dataclass(frozen=True)
class SourcePin:
    """One pinned upstream download from bench.toml."""

    url: str
    filename: str
    nbytes: int
    sha256: str


@dataclass(frozen=True)
class PanelSpec:
    """Metadata recorded alongside a prepared panel."""

    name: str
    rel_dir: Path
    tier: str
    note: str
    source_names: list[str]


def digest(text: str) -> str:
    """Hash a UTF-8 string deterministically."""
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def filehash(path: Path) -> str:
    """Compute SHA-256 digest of a file."""
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def load_source_pins(names: set[str] | None = None) -> dict[str, SourcePin]:
    """Read unique source pins from benches/orthologs/bench.toml."""
    config = tomllib.loads((BENCH_DIR / "bench.toml").read_text(encoding="utf-8"))
    pins: dict[str, SourcePin] = {}
    for name, dataset in config["datasets"].items():
        if names is not None and name not in names:
            continue
        urls = dataset.get("source_urls", [])
        sizes = dataset.get("source_bytes", [])
        hashes = dataset.get("source_sha256", [])
        for url, nbytes, sha in zip(urls, sizes, hashes, strict=True):
            filename = url.rsplit("/", 1)[-1]
            pin = SourcePin(url=url, filename=filename, nbytes=nbytes, sha256=sha)
            existing = pins.get(filename)
            if existing is not None and existing != pin:
                raise ValueError(f"Conflicting source pin for {filename}")
            pins[filename] = pin
    return pins


def ensure_sources(raw_dir: Path, pins: dict[str, SourcePin]) -> None:
    """Download missing raw sources and verify exact byte size and SHA-256."""
    raw_dir.mkdir(parents=True, exist_ok=True)
    for filename, pin in sorted(pins.items()):
        dest = raw_dir / filename
        if dest.is_file():
            if dest.stat().st_size != pin.nbytes or filehash(dest) != pin.sha256:
                raise ValueError(
                    f"Existing raw file failed verification: {dest} "
                    f"(expected {pin.nbytes} bytes, sha256 {pin.sha256})"
                )
            continue
        tmp = raw_dir / f".{filename}.part"
        print(f"[fetch] {pin.url} -> {dest}", flush=True)
        try:
            with (
                urllib.request.urlopen(pin.url, timeout=120) as response,
                tmp.open("wb") as handle,
            ):
                hasher = hashlib.sha256()
                total = 0
                while chunk := response.read(1 << 20):
                    handle.write(chunk)
                    hasher.update(chunk)
                    total += len(chunk)
            if total != pin.nbytes or hasher.hexdigest() != pin.sha256:
                raise ValueError(
                    f"Downloaded {filename} mismatch: got {total} bytes / "
                    f"{hasher.hexdigest()}, expected {pin.nbytes} / {pin.sha256}"
                )
            tmp.replace(dest)
        finally:
            tmp.unlink(missing_ok=True)


def parse_fasta_lines(lines: list[str], label: str) -> dict[str, str]:
    """Parse protein records keyed by the first whitespace-delimited token."""
    records: dict[str, list[str]] = {}
    key = ""
    for line in lines:
        if line.startswith(">"):
            key = line[1:].split()[0]
            if key in records:
                raise ValueError(f"Duplicate FASTA ID {key!r} in {label}")
            records[key] = []
        else:
            records[key].append(line.strip())
    return {name: "".join(chunks) for name, chunks in records.items()}


def parse_fasta_file(path: Path) -> dict[str, str]:
    """Read a FASTA file into an ID-to-sequence dictionary."""
    with path.open(encoding="utf-8") as stream:
        return parse_fasta_lines(stream.readlines(), str(path))


def _write_rows(path: Path, rows: list[tuple[str, str]]) -> None:
    path.write_text(
        "".join(f"{left}\t{right}\n" for left, right in sorted(rows)),
        encoding="utf-8",
    )


def _pack_proteomes(fasta_dir: Path, archive: Path) -> None:
    archive.parent.mkdir(parents=True, exist_ok=True)
    arena_input.pack(fasta_dir, archive, replace=True)


def save_curated_panel(
    spec: PanelSpec,
    data_root: Path,
    raw_dir: Path,
    records: Records,
    truth: dict[str, str],
    masks: list[tuple[str, str]],
) -> None:
    """Write proteomes.tar and private evaluator files for YGOB or OrthoBench."""
    proc_dir = data_root / "processed/orthologs" / spec.rel_dir
    priv_dir = data_root / "private/orthologs" / spec.rel_dir
    proc_dir.mkdir(parents=True, exist_ok=True)
    priv_dir.mkdir(parents=True, exist_ok=True)
    genes = [gene for pairs in records.values() for gene, _ in pairs]
    if len(genes) != len(set(genes)):
        raise ValueError(f"Repeated protein IDs in {spec.name}")
    ids = {gene: "p" + digest(f"{spec.name}/{gene}")[:16] for gene in genes}
    if len(set(ids.values())) != len(ids) or not set(truth).issubset(ids):
        raise ValueError(f"Invalid input-to-truth mapping in {spec.name}")
    taxon_map: list[tuple[str, str]] = []
    clean: Counter[str] = Counter()
    with tempfile.TemporaryDirectory(prefix=f"{spec.name}-") as stage:
        stage_dir = Path(stage)
        for num, (species, entries) in enumerate(sorted(records.items()), start=1):
            taxon_name = f"taxon{num:02d}"
            taxon_map.append((taxon_name, species))
            with (stage_dir / f"{taxon_name}.faa").open(
                "w", encoding="utf-8"
            ) as handle:
                for gene, raw_seq in sorted(entries, key=lambda pair: ids[pair[0]]):
                    clean["terminal_stops_removed"] += int(raw_seq.endswith("*"))
                    seq = raw_seq.removesuffix("*")
                    clean["internal_stops_to_X"] += seq.count("*")
                    seq = seq.replace("*", "X")
                    if not seq or not seq.isascii() or not seq.isalpha():
                        raise ValueError(f"Unexpected protein symbols in {gene}")
                    handle.write(f">{ids[gene]}\n{seq.upper()}\n")
        input_sha = {p.name: filehash(p) for p in sorted(stage_dir.glob("*.faa"))}
        _pack_proteomes(stage_dir, proc_dir / "proteomes.tar")
    (priv_dir / "ids.txt").write_text(
        "".join(f"{pid}\n" for pid in sorted(ids.values())), encoding="utf-8"
    )
    _write_rows(
        priv_dir / "truth.tsv", [(family, ids[gene]) for gene, family in truth.items()]
    )
    (priv_dir / "scoring.json").write_text('{"open_world": false}\n', encoding="utf-8")
    if masks:
        _write_rows(
            priv_dir / "uncertain.tsv",
            [(family, ids[gene]) for family, gene in masks if gene in ids],
        )
    else:
        (priv_dir / "uncertain.tsv").unlink(missing_ok=True)
    if spec.tier == "dev":
        for leaked in ("source-ids.tsv", "taxa.tsv", "manifest.json"):
            (priv_dir / leaked).unlink(missing_ok=True)
        print(
            f"[prepare] {spec.name}: {len(genes)} proteins, "
            f"{len(set(truth.values()))} groups",
            flush=True,
        )
        return
    _write_rows(priv_dir / "source-ids.tsv", list(ids.items()))
    _write_rows(priv_dir / "taxa.tsv", taxon_map)
    manifest = {
        "panel": spec.name,
        "tier": spec.tier,
        "species": len(records),
        "input_proteins": len(genes),
        "truth_proteins": len(truth),
        "reference_groups": len(set(truth.values())),
        "uncertainty_records_with_input": sum(gene in ids for _, gene in masks),
        "uncertainty_records_outside_input": sum(gene not in ids for _, gene in masks),
        "normalization": dict(clean),
        "construction": spec.note,
        "source_sha256": {name: filehash(raw_dir / name) for name in spec.source_names},
        "input_sha256": input_sha,
        "archive_sha256": filehash(proc_dir / "proteomes.tar"),
        "evaluation_sha256": {
            p.name: filehash(p) for p in sorted(priv_dir.glob("*.tsv"))
        },
    }
    (priv_dir / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(
        f"[prepare] {spec.name}: {len(genes)} proteins, "
        f"{len(set(truth.values()))} groups",
        flush=True,
    )


def _ygob_candidates(
    raw_dir: Path, seqs: dict[str, str]
) -> dict[str, list[tuple[str, dict[str, list[str]]]]]:
    candidates: dict[str, list[tuple[str, dict[str, list[str]]]]] = defaultdict(list)
    with (raw_dir / "Pillars.tab").open(encoding="utf-8") as stream:
        for line in stream:
            row = line.rstrip("\n").split("\t")
            if len(row) != 33:
                raise ValueError("Unexpected YGOB pillar width")
            family = row[12]
            if family == "---":
                continue
            copies = {
                species: [row[col] for col in cols if row[col] != "---"]
                for species, cols in YGOB_SPECIES.items()
            }
            if any(gene not in seqs for genes in copies.values() for gene in genes):
                continue
            sizes = [len(genes) for genes in copies.values()]
            if sum(count > 0 for count in sizes) < 3:
                continue
            kind = (
                "multi" if max(sizes) > 1 else ("loss" if min(sizes) == 0 else "single")
            )
            candidates[kind].append((family, copies))
    for pool in candidates.values():
        pool.sort(key=lambda item: digest("ygob-v7-orthogroups-v1/" + item[0]))
    return candidates


def _pillar_sequences(
    selected: list[tuple[str, dict[str, list[str]]]], seqs: dict[str, str]
) -> set[str]:
    return {
        seqs[gene].removesuffix("*").replace("*", "X").upper()
        for _, copies in selected
        for genes in copies.values()
        for gene in genes
    }


def _select_disjoint_dev(
    candidates: dict[str, list[tuple[str, dict[str, list[str]]]]],
    seqs: dict[str, str],
    used_pillars: set[str],
    used_sequences: set[str],
) -> list[tuple[str, dict[str, list[str]]]]:
    """Pick 100 YGOB pillars (40 single, 35 multi, 25 loss) outside ranked sets."""
    quotas = (("single", 40), ("multi", 35), ("loss", 25))
    chosen: list[tuple[str, dict[str, list[str]]]] = []
    for kind, quota in quotas:
        picked = 0
        for family, copies in candidates[kind]:
            if family in used_pillars:
                continue
            pillar_seqs = _pillar_sequences([(family, copies)], seqs)
            if pillar_seqs & used_sequences:
                continue
            chosen.append((family, copies))
            used_pillars.add(family)
            used_sequences.update(pillar_seqs)
            picked += 1
            if picked == quota:
                break
        if picked != quota:
            raise ValueError(f"Insufficient disjoint YGOB {kind} pillars for dev/mini")
    return chosen


def prepare_ygob(raw_dir: Path, data_root: Path, names: set[str] | None = None) -> None:
    """Build ygob-conserved, ygob-retention, and strictly disjoint dev/mini."""
    seqs = parse_fasta_file(raw_dir / "AA.fsa")
    candidates = _ygob_candidates(raw_dir, seqs)
    conserved = candidates["single"][:200]
    retention = candidates["multi"][:240] + candidates["loss"][:160]
    used_pillars = {family for family, _ in conserved + retention}
    used_sequences = _pillar_sequences(conserved + retention, seqs)
    dev_mini = _select_disjoint_dev(candidates, seqs, used_pillars, used_sequences)
    sources = ["README", "Pillars.tab", "AA.fsa"]
    panels = [
        (
            "ygob-conserved",
            Path("ygob-conserved"),
            "easy",
            conserved,
            "200 complete single-copy pillars",
        ),
        (
            "ygob-retention",
            Path("ygob-retention"),
            "medium",
            retention,
            (
                "240 with retained ohnologs and 160 with differential presence "
                "and no retained pair"
            ),
        ),
        (
            "dev-mini",
            Path("dev/mini"),
            "dev",
            dev_mini,
            (
                "100 disjoint pillars (40 single-copy, 35 retained ohnologs, "
                "25 differential loss) sharing no pillars or exact sequences "
                "with ygob-conserved or ygob-retention"
            ),
        ),
    ]
    for name, rel_dir, tier, selected, subset in panels:
        if names is not None and rel_dir.as_posix() not in names:
            continue
        records: Records = defaultdict(list)
        truth: dict[str, str] = {}
        for family, copies in selected:
            for species, genes in copies.items():
                for gene in genes:
                    if gene in truth:
                        raise ValueError(f"Non-partition YGOB gene {gene}")
                    records[species].append((gene, seqs[gene]))
                    truth[gene] = family
        note = (
            "YGOB v7 ancestral-pillar subset of six budding yeasts. Require >=3 "
            "species and sequence availability for all selected pillar entries. "
            "Sample by SHA-256 of ancestral pillar identifier. "
            f"{subset}."
        )
        save_curated_panel(
            PanelSpec(name, rel_dir, tier, note, sources),
            data_root,
            raw_dir,
            records,
            truth,
            [],
        )


def _extract_member_lines(
    reader: tarfile.TarFile, member: tarfile.TarInfo
) -> list[str]:
    stream = reader.extractfile(member)
    if stream is None:
        raise ValueError(f"Unreadable archive member {member.name}")
    return stream.read().decode("utf-8").splitlines()


def _read_orthobench_archive(
    archive: Path,
) -> tuple[Records, dict[str, list[str]], dict[str, list[str]]]:
    records: Records = {}
    refogs: dict[str, list[str]] = {}
    uncertain_rows: dict[str, list[str]] = {}
    with tarfile.open(archive, "r:gz") as reader:
        for member in reader:
            if not member.isfile():
                continue
            parts = Path(member.name).parts
            if "BENCHMARKS" not in parts:
                continue
            sub = parts[parts.index("BENCHMARKS") + 1 :]
            if len(sub) == 2 and sub[0] == "Input" and sub[1].endswith(".fa"):
                lines = _extract_member_lines(reader, member)
                records[sub[1].split(".")[0]] = list(
                    parse_fasta_lines(lines, member.name).items()
                )
            elif (
                len(sub) == 2
                and sub[0] == "RefOGs"
                and sub[1].startswith("RefOG")
                and sub[1].endswith(".txt")
            ):
                refogs[Path(sub[1]).stem] = [
                    line for line in _extract_member_lines(reader, member) if line
                ]
            elif (
                len(sub) == 3
                and sub[0] == "RefOGs"
                and sub[1] == "low_certainty_assignments"
                and sub[2].startswith("RefOG")
                and sub[2].endswith(".txt")
            ):
                uncertain_rows[Path(sub[2]).stem] = [
                    line for line in _extract_member_lines(reader, member) if line
                ]
    return records, refogs, uncertain_rows


def prepare_orthobench(raw_dir: Path, data_root: Path) -> None:
    """Build orthobench-bilateria directly from the pinned Open_Orthobench tarball."""
    records, refogs, uncertain_rows = _read_orthobench_archive(
        raw_dir / ORTHOBENCH_ARCHIVE
    )
    masks = [
        (stem, gene) for stem in sorted(uncertain_rows) for gene in uncertain_rows[stem]
    ]
    uncertain_set = set(masks)
    memberships: dict[str, list[str]] = defaultdict(list)
    for stem in sorted(refogs):
        for gene in refogs[stem]:
            memberships[gene].append(stem)
    truth: dict[str, str] = {}
    for gene, families in memberships.items():
        if len(families) == 1:
            truth[gene] = families[0]
            continue
        certain = [fam for fam in families if (fam, gene) not in uncertain_set]
        if len(certain) != 1:
            raise ValueError(f"Conflicting certain memberships for {gene}")
        truth[gene] = certain[0]
    if (
        len(records),
        sum(map(len, records.values())),
        len(refogs),
        sum(map(len, memberships.values())),
        len(truth),
    ) != (12, 251378, 70, 1945, 1944):
        raise ValueError("Input does not match upstream Open_Orthobench inventory")
    note = (
        "All twelve Open_Orthobench proteomes. Only curated families score. "
        "Remove uncertain membership per focal family. FBpp0309618 occurs in both "
        "RefOG021 (certain) and RefOG068 (uncertain). Keep its certain membership "
        "and its RefOG068-specific mask. Dataset DOI 10.5281/zenodo.4015193, git "
        "revision 872d6f30592ab5ff837224db16a514b3f2bb916a."
    )
    save_curated_panel(
        PanelSpec(
            "orthobench-bilateria",
            Path("orthobench-bilateria"),
            "hard",
            note,
            [ORTHOBENCH_ARCHIVE],
        ),
        data_root,
        raw_dir,
        records,
        truth,
        masks,
    )


def _connected_components(adj: dict[int, dict[int, str]]) -> list[set[int]]:
    seen: set[int] = set()
    components: list[set[int]] = []
    for node in adj:
        if node in seen:
            continue
        comp: set[int] = set()
        queue = deque([node])
        seen.add(node)
        while queue:
            cur = queue.popleft()
            comp.add(cur)
            for nxt in adj[cur]:
                if nxt not in seen:
                    seen.add(nxt)
                    queue.append(nxt)
        components.append(comp)
    return components


def _qfo_pairs(raw_dir: Path, name: str) -> dict[str, list[tuple[int, int, str]]]:
    rows: dict[str, list[tuple[int, int, str]]] = {}
    lines = (
        (raw_dir / f"ReconciledTrees_{name}.drw")
        .read_text(encoding="utf-8")
        .splitlines()
    )
    for line in lines[1:]:
        family = line.split("'", 2)[1]
        hits = QFO_PAIR_RE.findall(line)
        if len(hits) != len(re.findall(r"\[\{\d+,\d+\},", line)):
            raise ValueError(f"Ambiguous pair annotation in {family}")
        rows[family] = [(int(a), int(b), event) for a, b, event in hits]
    return rows


def _qfo_species_sides(
    raw_dir: Path, root_name: str, selected: set[str]
) -> tuple[set[str], set[str]]:
    tree = Phylo.read(raw_dir / "lineage_tree.phyloxml", "phyloxml")
    leaves = [node for node in tree.get_terminals() if node.taxonomy.code in selected]
    crown = tree.common_ancestor(leaves)
    if crown.taxonomy.scientific_name != root_name or len(crown.clades) != 2:
        raise ValueError(f"Wrong species-tree placement for {root_name}")
    left, right = (
        {node.taxonomy.code for node in child.get_terminals()} & selected
        for child in crown.clades
    )
    if not left or not right or left | right != selected or left & right:
        raise ValueError("Root split does not cover the panel taxa")
    return left, right


def _qfo_native_species(raw_dir: Path) -> list[str]:
    text = gzip.decompress((raw_dir / "Summaries.drw.gz").read_bytes()).decode("utf-8")
    genomes = re.findall(
        r"GenomeSummary\(.*?<5LETTERNAME>(\w+)</5LETTERNAME>.*?,(\d+),'Peptide'", text
    )
    return [
        "",
        *itertools.chain.from_iterable(
            itertools.repeat(code, int(count)) for code, count in genomes
        ),
    ]


def _qfo_block_groups(
    adj: dict[int, dict[int, str]],
    component: set[int],
    species: list[str],
    left: set[str],
) -> list[frozenset[int]]:
    side_a = {node for node in component if species[node] in left}
    side_b = component - side_a
    cross = list(itertools.product(side_a, side_b))
    if not cross or any(y not in adj[x] for x, y in cross):
        return []
    pos_adj: dict[int, dict[int, str]] = defaultdict(dict)
    for x, y in cross:
        if adj[x][y] == "S":
            pos_adj[x][y] = "S"
            pos_adj[y][x] = "S"
    groups = [frozenset(comp) for comp in _connected_components(pos_adj)]
    if any(
        y not in pos_adj[x]
        for group in groups
        for x, y in itertools.product(group & side_a, group & side_b)
    ):
        return []
    return groups


def _qfo_curated_groups(
    raw_dir: Path,
    name: str,
    root: str,
    taxa: set[str],
    species: list[str],
    excluded: set[int],
) -> tuple[list[Group], list[Evidence]]:
    left, _ = _qfo_species_sides(raw_dir, root, taxa)
    blocks = []
    for family, pairs in _qfo_pairs(raw_dir, name).items():
        adj: dict[int, dict[int, str]] = defaultdict(dict)
        for a, b, event in pairs:
            if b in adj[a] and adj[a][b] != event:
                raise ValueError("Conflicting pair labels")
            adj[a][b] = event
            adj[b][a] = event
        for full_component in _connected_components(adj):
            component = {node for node in full_component if species[node] in taxa}
            if excluded & component:
                continue
            groups = _qfo_block_groups(adj, component, species, left)
            if groups:
                block = f"{family}-{min(component)}"
                edges = [
                    (a, b, adj[a][b], block)
                    for a in component
                    for b in adj[a]
                    if b in component and a < b
                ]
                blocks.append((block, groups, edges))
    selected: list[Group] = []
    evidence: list[Evidence] = []
    hard = name == "TreeFam-A"
    for block, groups, edges in sorted(blocks, key=lambda row: digest(row[0])):
        if (
            hard
            and len(groups) == 1
            and len({species[i] for i in groups[0]}) == len(groups[0])
        ):
            continue
        selected.extend((f"{block}-{min(group)}", group) for group in groups)
        evidence.extend(edges)
        if hard and sum(len(group) for _, group in selected) >= 1200:
            break
    return selected, evidence


def _qfo_vgnc_groups(
    raw_dir: Path, species: list[str], excluded: set[int]
) -> tuple[list[Group], list[Evidence]]:
    taxa = {"HUMAN", "PANTR", "BOVIN"}
    _qfo_species_sides(raw_dir, "Boreoeutheria", taxa)
    edges: dict[str, set[tuple[int, int]]] = defaultdict(set)
    raw_lines = (
        gzip.decompress((raw_dir / "vgnc-orthologs.txt.gz").read_bytes())
        .decode("utf-8")
        .splitlines()
    )
    for row in raw_lines:
        left_id, right_id, symbol = row.split()
        x, y = sorted((int(left_id), int(right_id)))
        if species[x] in taxa and species[y] in taxa:
            edges[symbol].add((x, y))
    allowed = set(
        json.loads(
            (HERE.with_name("published_vgnc_symbols.json")).read_text(encoding="utf-8")
        )
    )
    groups: list[Group] = []
    proof: list[Evidence] = []
    for symbol, pairs in sorted(edges.items(), key=lambda row: digest(row[0])):
        if symbol not in allowed:
            continue
        genes = frozenset(node for pair in pairs for node in pair)
        if genes & excluded or len(genes) != 3 or {species[i] for i in genes} != taxa:
            continue
        if set(itertools.combinations(sorted(genes), 2)) != pairs:
            continue
        groups.append((symbol, genes))
        proof.extend((a, b, "VGNC", symbol) for a, b in sorted(pairs))
        if len(groups) == 256:
            break
    if {name for name, _ in groups} != allowed:
        raise ValueError("An archived VGNC symbol failed the clique audit")
    return groups, proof


def _qfo_read_proteins(
    raw_dir: Path, wanted: set[int], species: list[str]
) -> dict[int, str]:
    seqs: dict[int, str] = {}
    with (raw_dir / "ServerIndexed.db").open("rb") as handle:
        for index, row in enumerate(handle, 1):
            if index not in wanted:
                continue
            hit = QFO_ENTRY_RE.fullmatch(row)
            if not hit or hit[1].decode("utf-8") != species[index]:
                raise ValueError(f"Unmatched QfO release sequence {index}")
            seqs[index] = hit[2].decode("utf-8")
    if set(seqs) != wanted:
        raise ValueError("Missing selected QfO protein sequences")
    return seqs


@dataclass(frozen=True)
class QfoPanel:
    """Metadata and curated membership for one QfO panel."""

    name: str
    groups: list[Group]
    edges: list[Evidence]
    root: str


def _save_qfo_panel(
    spec: QfoPanel,
    species: list[str],
    seqs: dict[int, str],
    raw_dir: Path,
    data_root: Path,
) -> None:
    panel = spec.name
    groups = spec.groups
    edges = spec.edges
    root = spec.root
    proc_dir = data_root / "processed/orthologs" / panel
    priv_dir = data_root / "private/orthologs" / panel
    proc_dir.mkdir(parents=True, exist_ok=True)
    priv_dir.mkdir(parents=True, exist_ok=True)
    calls = {idx: name for name, genes in groups for idx in genes}
    if len(calls) != sum(len(genes) for _, genes in groups):
        raise ValueError(f"Overlapping curated groups in {panel}")
    selected = set(calls)
    proteins = {idx: "p" + digest(f"{panel}:protein:{idx}")[:16] for idx in selected}
    if len(set(proteins.values())) != len(selected):
        raise ValueError(f"Masked ID collision in {panel}")
    taxa = {species[idx] for idx in selected}
    sides = _qfo_species_sides(raw_dir, root, taxa)
    with tempfile.TemporaryDirectory(prefix=f"{panel}-") as stage:
        stage_dir = Path(stage)
        for taxon in sorted(taxa):
            members = sorted(
                (idx for idx in selected if species[idx] == taxon),
                key=lambda idx: digest(f"{panel}:order:{idx}"),
            )
            fname = "s" + digest(f"{panel}:species:{taxon}")[:10]
            (stage_dir / f"{fname}.faa").write_text(
                "".join(f">{proteins[idx]}\n{seqs[idx]}\n" for idx in members),
                encoding="utf-8",
            )
        fasta_sha = {p.name: filehash(p) for p in sorted(stage_dir.glob("*.faa"))}
        _pack_proteomes(stage_dir, proc_dir / "proteomes.tar")
    ordered = sorted(selected, key=proteins.__getitem__)
    (priv_dir / "ids.txt").write_text(
        "".join(f"{proteins[idx]}\n" for idx in ordered), encoding="utf-8"
    )
    (priv_dir / "truth.tsv").write_text(
        "".join(f"{calls[idx]}\t{proteins[idx]}\n" for idx in ordered), encoding="utf-8"
    )
    (priv_dir / "scoring.json").write_text('{"open_world": false}\n', encoding="utf-8")
    (priv_dir / "uncertain.tsv").unlink(missing_ok=True)
    (priv_dir / "source-ids.tsv").write_text(
        "masked_id\tnative_qfo_id\tspecies\tgroup\n"
        + "".join(
            f"{proteins[idx]}\t{idx}\t{species[idx]}\t{calls[idx]}\n" for idx in ordered
        ),
        encoding="utf-8",
    )
    (priv_dir / "relations.tsv").write_text(
        "native_a\tnative_b\trelation\tsource_block\n"
        + "".join(
            f"{a}\t{b}\t{ev}\t{block}\n"
            for a, b, ev, block in sorted(edges)
            if a in selected and b in selected
        ),
        encoding="utf-8",
    )
    record = {
        "source": QFO_SOURCE,
        "native_release": "2022_02",
        "groups": len(groups),
        "proteins": len(selected),
        "species": sorted(taxa),
        "root": root,
        "root_daughters": [sorted(side) for side in sides],
        "multicopy_groups": sum(
            len({species[idx] for idx in genes}) < len(genes) for _, genes in groups
        ),
        "source_label": "expert-curated mammalian symbol, one-copy restricted control"
        if "vgnc" in panel
        else "crown-spanning subset of expert-labeled reconciled tree relations",
        "members_per_species": dict(Counter(species[idx] for idx in selected)),
        "input_sha256": fasta_sha,
        "archive_sha256": filehash(proc_dir / "proteomes.tar"),
        "evaluation_sha256": {
            p.name: filehash(p) for p in sorted(priv_dir.glob("*.tsv"))
        },
    }
    (priv_dir / "manifest.json").write_text(
        json.dumps(record, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(
        f"[prepare] {panel}: {len(selected)} proteins, {len(groups)} groups",
        flush=True,
    )


def prepare_qfo(raw_dir: Path, data_root: Path, names: set[str] | None = None) -> None:
    """Build the three disjoint QfO panels jointly."""
    species = _qfo_native_species(raw_dir)
    swiss, swiss_edges = _qfo_curated_groups(
        raw_dir, "SwissTrees", "Euteleostomi", QFO_VERTEBRATES, species, set()
    )
    used = {idx for _, genes in swiss for idx in genes}
    vgnc, vgnc_edges = _qfo_vgnc_groups(raw_dir, species, used)
    used.update(idx for _, genes in vgnc for idx in genes)
    treefam, treefam_edges = _qfo_curated_groups(
        raw_dir, "TreeFam-A", "Bilateria", QFO_BILATERIA, species, used
    )
    used.update(idx for _, genes in treefam for idx in genes)
    proteins = _qfo_read_proteins(raw_dir, used, species)
    for spec in (
        QfoPanel("qfo-vgnc-mammals", vgnc, vgnc_edges, "Boreoeutheria"),
        QfoPanel("qfo-swisstree-vertebrates", swiss, swiss_edges, "Euteleostomi"),
        QfoPanel("qfo-treefam-bilateria-v2", treefam, treefam_edges, "Bilateria"),
    ):
        if names is None or spec.name in names:
            _save_qfo_panel(spec, species, proteins, raw_dir, data_root)


def main() -> int:
    """Fetch pinned sources if absent, verify SHA-256s, and prepare all panels."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--data-root",
        type=Path,
        default=Path(os.environ.get("NBB_DATA") or (ROOT / "data")),
    )
    parser.add_argument("--raw-dir", type=Path, default=None)
    config = tomllib.loads((BENCH_DIR / "bench.toml").read_text(encoding="utf-8"))
    parser.add_argument(
        "--datasets", nargs="+", choices=["dev/mini", *config["datasets"]]
    )
    args = parser.parse_args()
    data_root = args.data_root.resolve()
    raw_dir = (args.raw_dir or (data_root / "raw/downloads")).resolve()
    names = set(args.datasets or ["dev/mini", *config["datasets"]])
    sources = names | ({"ygob-conserved"} if "dev/mini" in names else set())
    pins = load_source_pins(sources)
    ensure_sources(raw_dir, pins)
    if sources & {"ygob-conserved", "ygob-retention"}:
        prepare_ygob(raw_dir, data_root, names)
    if "orthobench-bilateria" in names:
        prepare_orthobench(raw_dir, data_root)
    if any(name.startswith("qfo-") for name in names):
        prepare_qfo(raw_dir, data_root, names)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
