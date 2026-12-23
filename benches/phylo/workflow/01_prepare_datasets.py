#!/usr/bin/env python3
"""Prepare the public phylogeny alignments and development sets.

Per manifest row: check the archive (download if missing, verify sha256), read
the two members (alignment, true tree) straight out of it, rename taxa to opaque
ids T000001.. so nobody can look the answer up, upper-case, U->T for
nucleotides, check that alignment and tree carry the same taxa, and write
data/processed/phylo/<name>/{msa.fasta,stats.json,truth/true.nwk,truth/name_map.tsv}.
Dev kit: random subtrees of the GTDB r232 archaeal and bacterial trees
(data/raw/gtdb/, downloaded when missing), sequences simulated on them with
AliSim -> data/processed/phylo/dev/<set>/{msa.fasta,true.nwk} (see DEV).
Rerunnable: outputs that exist are skipped.   .pixi/envs/default/bin/python workflow/01_prepare_datasets.py
"""
import hashlib
import io
import json
import os
import random
import re
import subprocess
import sys
import tarfile
import tomllib
import zipfile

import dendropy
from Bio import AlignIO, SeqIO

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
DATA = os.environ.get("NBB_DATA") or os.path.join(ROOT, "data")


def dpath(rel):
    """Manifest-style data/... path mapped under the data root."""
    assert rel.startswith("data/")
    return os.path.join(DATA, rel[len("data/"):])

IQTREE = os.path.join(ROOT, ".pixi/envs/phylo/bin/iqtree3")
GTDB = {  # GTDB r232 reference trees, the source of every dev-set topology
    "ar53": ("data/raw/gtdb/ar53.tree", "https://data.gtdb.ecogenomic.org/releases/release232/232.0/ar53_r232.tree"),
    "bac120": ("data/raw/gtdb/bac120.tree", "https://data.gtdb.ecogenomic.org/releases/release232/232.0/bac120_r232.tree"),
}
# Illinois Data Bank refuses curl's default user agent
UA = "Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 Chrome/124 Safari/537.36"
# The dev kit handed to agents with its true trees: small sets to debug on, and
# 1k/10k-taxon sets to test accuracy and scaling on data that is not the
# benchmark. name, GTDB tree, tips, seed, AliSim seqtype, model, sites, indel rates
DEV = [
    # "mini" is the quick-check set every bench names dev_set (renamed
    # from "dna" 2026-08-31; same tree seed, model and sites).
    ("mini", "ar53", 60, 42, "DNA", "GTR{1.2,3.5,0.8,0.9,4.1}+F{0.3,0.2,0.2,0.3}+G4{0.6}", 800, None),
    ("aa", "ar53", 60, 42, "AA", "LG+G4{0.8}", 300, None),
    ("dna-1k", "bac120", 1000, 7, "DNA", "GTR{1.0,3.0,0.7,0.8,3.5}+F{0.28,0.22,0.22,0.28}+G4{0.7}", 1500, "0.002,0.002"),
    ("aa-1k", "bac120", 1000, 8, "AA", "LG+G4{0.9}", 400, "0.002,0.002"),
    ("dna-10k", "bac120", 10000, 9, "DNA", "GTR{1.1,3.2,0.8,0.9,3.8}+F{0.3,0.2,0.2,0.3}+G4{0.6}", 1200, None),
]


def fetch(row):
    """Archive path, downloaded if missing; fails on a checksum mismatch."""
    path = dpath(row["archive"])
    if not os.path.exists(path):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        subprocess.run(["curl", "-fL", "-A", UA, "-o", path, row["source_url"]], check=True)
    with open(path, "rb") as f:
        got = hashlib.file_digest(f, "sha256").hexdigest()
    if got != row["sha256"]:
        sys.exit(f"{row['name']}: sha256 of {path} is {got}, manifest says {row['sha256']}")
    return path


def read_members(archive, members):
    """Text of each member, read straight from the archive (nothing extracted)."""
    if archive.endswith(".zip"):
        with zipfile.ZipFile(archive) as z:
            return [z.read(m).decode() for m in members]
    with tarfile.open(archive) as t:
        return [t.extractfile(m).read().decode() for m in members]


def parse_alignment(text, member, seqtype):
    """Ordered (name, seq) pairs: upper case, ?/. -> gap, U -> T for DNA."""
    fix = str.maketrans("?.U", "--T") if seqtype == "dna" else str.maketrans("?.", "--")
    if member.endswith(".p"):
        records = AlignIO.read(io.StringIO(text), "phylip")
    else:
        records = SeqIO.parse(io.StringIO(text), "fasta")
    return [(r.id, str(r.seq).upper().translate(fix)) for r in records]


def write_tree(tree, path):
    tree.write(path=path, schema="newick", suppress_rooting=True,
               suppress_internal_node_labels=True)


def rename(records, tree):
    """Map names to opaque ids in alignment order and apply it to the tree.
    Fails unless alignment and tree carry exactly the same taxa."""
    ids = {name: f"T{i + 1:06d}" for i, (name, _) in enumerate(records)}
    tips = [leaf.taxon.label for leaf in tree.leaf_node_iter()]
    if len(ids) != len(records) or len(set(tips)) != len(tips):
        sys.exit("duplicate taxon names")
    if set(ids) != set(tips):
        sys.exit(f"alignment has {len(ids)} taxa, tree {len(tips)}; "
                 f"they differ in e.g. {sorted(set(ids) ^ set(tips))[:5]}")
    if len({len(seq) for _, seq in records}) != 1:
        sys.exit("sequences differ in length")
    for leaf in tree.leaf_node_iter():
        leaf.taxon.label = ids[leaf.taxon.label]
    return ids


def build(row):
    out = os.path.join(DATA, "processed", "phylo", row["name"])
    if os.path.exists(os.path.join(out, "stats.json")):
        print(f"have {row['name']}", flush=True)
        return
    if not row["archive"]:  # simulated here (see SUPERMATRIX), listed for the record
        return
    archive = fetch(row)
    aln_member, tree_member = row["members"].split(";")
    aln_text, tree_text = read_members(archive, [aln_member, tree_member])
    records = parse_alignment(aln_text, aln_member, row["type"])
    tree = dendropy.Tree.get(data=tree_text, schema="newick", preserve_underscores=True)
    ids = rename(records, tree)
    if len(ids) != int(row["n_taxa_expected"]):
        sys.exit(f"{row['name']}: {len(ids)} taxa, manifest expects {row['n_taxa_expected']}")
    os.makedirs(os.path.join(out, "truth"), exist_ok=True)
    with open(os.path.join(out, "msa.fasta"), "w") as f:
        f.writelines(f">{ids[name]}\n{seq}\n" for name, seq in records)
    write_tree(tree, os.path.join(out, "truth/true.nwk"))
    with open(os.path.join(out, "truth/name_map.tsv"), "w") as f:
        f.writelines(f"{name}\t{tid}\n" for name, tid in ids.items())
    n_sites = len(records[0][1])
    gaps = sum(seq.count("-") for _, seq in records)
    stats = {"dataset": row["name"], "type": row["type"], "n_taxa": len(records),
             "n_sites": n_sites, "gap_fraction": round(gaps / (len(records) * n_sites), 4),
             "source_url": row["source_url"], "citation": row["citation"]}
    with open(os.path.join(out, "stats.json"), "w") as f:  # last: marks the set complete
        json.dump(stats, f, indent=1)
    print(f"done {row['name']}: {stats['n_taxa']} taxa x {n_sites} sites, "
          f"gap fraction {stats['gap_fraction']}", flush=True)


def build_dev():
    """Random GTDB subtrees with AliSim sequences, for the agents' dev kit."""
    trees = {}
    for name, src, tips, seed, seqtype, model, length, indel in DEV:
        out = os.path.join(DATA, "processed", "phylo", "dev", name)
        if os.path.exists(os.path.join(out, "msa.fasta")):
            print(f"have dev/{name}", flush=True)
            continue
        path, url = GTDB[src]
        path = dpath(path)
        if not os.path.exists(path):
            os.makedirs(os.path.dirname(path), exist_ok=True)
            subprocess.run(["curl", "-sL", "-o", path, url], check=True)
        if src not in trees:
            trees[src] = dendropy.Tree.get(path=path, schema="newick", preserve_underscores=True)
        tree = dendropy.Tree(trees[src])
        # sample Taxon objects, not labels: a few GTDB labels occur twice
        keep = random.Random(seed).sample(list(tree.taxon_namespace), tips)
        tree.retain_taxa(keep)
        for i, leaf in enumerate(tree.leaf_node_iter()):
            leaf.taxon.label = f"T{i + 1:06d}"
        os.makedirs(out, exist_ok=True)
        write_tree(tree, os.path.join(out, "true.nwk"))
        prefix = os.path.join(out, "alisim")
        cmd = [IQTREE, "--alisim", prefix, "-t", os.path.join(out, "true.nwk"), "-m", model,
               "--length", str(length), "--seqtype", seqtype, "-seed", str(seed), "-redo", "-af", "fasta"]
        if indel:
            cmd += ["--indel", indel]
        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
        # rewrite AliSim's FASTA (it pads names with spaces) and drop its leftovers
        recs = list(SeqIO.parse(prefix + ".fa", "fasta"))
        if {r.id for r in recs} != {leaf.taxon.label for leaf in tree.leaf_node_iter()}:
            sys.exit(f"dev/{name}: AliSim output names differ from the tree")
        with open(os.path.join(out, "msa.fasta"), "w") as f:
            f.writelines(f">{r.id}\n{r.seq}\n" for r in recs)
        os.remove(prefix + ".fa")
        for extra in (prefix + ".unaligned.fa", os.path.join(out, "true.nwk.log")):
            if os.path.exists(extra):
                os.remove(extra)
        print(f"done dev/{name}: {len(recs)} taxa x {len(recs[0].seq)} sites ({model})", flush=True)


def main():
    bench_toml = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "bench.toml")
    with open(bench_toml, "rb") as f:
        datasets = tomllib.load(f)["datasets"]
    for name, d in datasets.items():
        if d.get("distribution") != "public" or d.get("tier") != "easy":
            continue
        build({"name": name, "type": d["type"], "source_url": d["source_url"],
               "archive": d["archive"], "sha256": d["sha256"],
               "members": ";".join(d["members"]), "n_taxa_expected": d["n_taxa"],
               "citation": d["citation"]})
    build_dev()


if __name__ == "__main__":
    main()
