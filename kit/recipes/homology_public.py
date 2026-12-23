"""Build public SCOPe and MMseqs2 v2 cases from verified upstream sources."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import random
from collections import defaultdict
from collections.abc import Iterator
from pathlib import Path

import score
from _pilot_audit import audit_dataset
from _pilot_common import (
    SCOPE_FOLD_EXCEPTIONS,
    dipeptide_shuffle,
    install_file,
    load_or_create_private_salt,
    mmseqs_id,
    opaque_id,
    parse_all_sccs,
    parse_fasta,
    parse_targetannotation_v2,
    rewrite_mmseqs_truth,
    sccs_levels,
    select_dev_fold_items,
    write_fasta,
    write_json,
    write_truth_v2,
)

RECIPES = Path(__file__).resolve().parent
DATA_ROOT = Path(os.environ["NBB_DATA"])
PROC = DATA_ROOT / "processed/homology"
PRIV = DATA_ROOT / "private/homology"
PUBLIC_ID_DIR = Path(os.environ["NBB_RECIPE_KEY_DIR"])
RAW_DIR = DATA_ROOT / "raw/downloads"
DEV_SET = "mini-v2"
DEFAULT_SEED = 20261130
MMSEQS_1M_TARGETS = 1_000_000
TRUTH_META = {
    "max_hits_per_query": 4000,
    "unclassified_family_suffix": ".0",
    "homologous_fold_groups": SCOPE_FOLD_EXCEPTIONS,
}


def fasta_records(path: Path) -> Iterator[tuple[bytes, bytes]]:
    """Stream complete records without retaining the target database in memory."""
    with path.open("rb") as stream:
        header = stream.readline()
        while header:
            if not header.startswith(b">"):
                raise ValueError(f"invalid FASTA header in {path}")
            lines = []
            for line in stream:
                if line.startswith(b">"):
                    break
                lines.append(line.strip())
            else:
                line = b""
            yield header, b"".join(lines)
            header = line


def subsample_fasta(src: Path, out: Path, *, n_keep: int, seed: str) -> int:
    """Sample ranks in sequence-digest order, independent of anonymized IDs."""
    ranked = sorted(
        (hashlib.sha256(seq.upper()).digest(), i)
        for i, (_, seq) in enumerate(fasta_records(src))
    )
    keep = {index for _, index in random.Random(seed).sample(ranked, n_keep)}
    del ranked
    with out.open("wb") as stream:
        for i, (header, seq) in enumerate(fasta_records(src)):
            if i in keep:
                stream.write(header + seq + b"\n")
    return len(keep)


def released_queries(records: list[tuple[str, str, str]]) -> list[tuple[str, str, str]]:
    """Select the exact released sequences and reject missing or duplicate matches."""
    pins = json.loads((RECIPES / "homology-v2-mmseqs-queries.json").read_bytes())
    wanted = set(pins)
    selected = []
    for record in records:
        digest = hashlib.sha256(record[2].upper().encode()).hexdigest()
        if digest in wanted:
            selected.append((record, digest))
    if (
        len(pins) != 1000
        or len(wanted) != 1000
        or sorted(d for _, d in selected) != pins
    ):
        raise ValueError("expected exactly 1,000 released MMseqs2 query sequences")
    return sorted(record for record, _ in selected)


def build_mini_v2(seed: int = DEFAULT_SEED) -> dict[str, object]:
    """Build the fold-disjoint SCOPe dev split and its complementary heldout set."""
    rng = random.Random(seed)
    salt = load_or_create_private_salt(PUBLIC_ID_DIR / "salt-v2")
    recs = parse_fasta(RAW_DIR / "astral-scopedom-seqres-gd-sel-gs-bib-40-2.08.fa")
    dev_units, dev_items = select_dev_fold_items(recs, rng)
    dev_dids = {item[0] for item in dev_items}

    sf_counts: dict[str, int] = defaultdict(int)
    for _, sccs, _ in dev_items:
        sf_counts[sccs_levels(sccs)[1]] += 1
    eligible_q = [item for item in dev_items if sf_counts[sccs_levels(item[1])[1]] >= 2]
    q_items = rng.sample(eligible_q, min(250, len(eligible_q)))

    q_seqs = [(opaque_id(salt, f"dev_{did}"), seq) for did, _, seq in q_items]
    db_seqs: list[tuple[str, str]] = []
    truth_rows: list[tuple[str, str, str, str, str, str]] = []
    for idx, (did, sccs, seq) in enumerate(dev_items):
        oid = opaque_id(salt, f"dev_{did}")
        fam, sf, fl = sccs_levels(sccs)
        db_seqs.append((oid, seq))
        truth_rows.append((oid, fam, sf, fl, "real", ""))
        d_oid = opaque_id(salt, f"dev_decoy_{idx}_{did}")
        db_seqs.append((d_oid, dipeptide_shuffle(seq, rng)))
        truth_rows.append((d_oid, "", "", "", "decoy", ""))

    q_seqs.sort(key=lambda x: x[0])
    db_seqs.sort(key=lambda x: x[0])
    truth_rows.sort(key=lambda x: x[0])

    proc = PROC / "dev" / DEV_SET
    priv = PRIV / "dev" / DEV_SET
    nq = write_fasta(proc / "queries.faa", q_seqs)
    ndb = write_fasta(proc / "db.faa", db_seqs)
    nt = write_truth_v2(priv / "truth.tsv", truth_rows)
    write_json(priv / "truth_meta.json", TRUTH_META)
    # Emit complementary scope40-v2-heldout strictly excluding dev_units (zero leak).
    nho = _write_scope40_heldout(recs, dev_dids, len(dev_units), salt, seed)
    dev_manifest: dict[str, object] = {
        "dataset": DEV_SET,
        "seed": seed,
        "n_dev_fold_units": len(dev_units),
        "dev_folds_sample": sorted(dev_units)[:10],
        "n_queries": nq,
        "n_db": ndb,
        "n_truth": nt,
        "complementary_scope40_heldout_domains": nho,
    }
    write_json(priv / "manifest.json", dev_manifest)
    return dev_manifest


def _write_scope40_heldout(
    recs: list[tuple[str, str, str]],
    dev_dids: set[str],
    n_dev_units: int,
    salt: bytes,
    seed: int,
) -> int:
    """Write complementary scope40-v2-heldout excluding every dev-set fold."""
    ho_seqs: list[tuple[str, str]] = []
    ho_truth: list[tuple[str, str, str, str, str, str]] = []
    for did, hdr, seq in recs:
        if did in dev_dids:
            continue
        sccs = hdr.split()[1]
        oid = opaque_id(salt, f"scope40_ho_{did}")
        fam, sf, fl = sccs_levels(sccs)
        ho_seqs.append((oid, seq))
        ho_truth.append((oid, fam, sf, fl, "real", ""))
    ho_seqs.sort(key=lambda x: x[0])
    ho_truth.sort(key=lambda x: x[0])
    ho_proc = PROC / "scope40-v2-heldout"
    ho_priv = PRIV / "scope40-v2-heldout"
    nho = write_fasta(ho_proc / "queries.faa", ho_seqs)
    write_fasta(ho_proc / "db.faa", ho_seqs)
    write_truth_v2(ho_priv / "truth.tsv", ho_truth)
    write_json(ho_priv / "truth_meta.json", TRUTH_META)
    ho_manifest: dict[str, object] = {
        "dataset": "scope40-v2-heldout",
        "seed": seed,
        "excluded_dev_fold_units": n_dev_units,
        "n_heldout_folds": len({row[3] for row in ho_truth}),
        "n_queries": nho,
        "n_db": nho,
        "n_truth": nho,
    }
    write_json(ho_priv / "manifest.json", ho_manifest)
    return nho


def build_mmseqs_v2_1k() -> dict[str, object]:
    """Build mmseqs-sub-v2-1k and mmseqs-full-v2-1k from the v1 intermediate sets.

    Both share the 1,000 pinned queries of the public release and carry
    multi-domain truth rebuilt from the raw MMseqs2 annotation files.
    """
    salt = (PUBLIC_ID_DIR / "salt").read_bytes().strip()

    q_by_oid: dict[str, tuple[str, str, str, str]] = {}
    q_multi = 0
    for qid, hdr, _ in parse_fasta(RAW_DIR / "query.fasta"):
        fams, sfs, folds = parse_all_sccs(hdr)
        q_multi += int(";" in fams)
        q_by_oid[mmseqs_id(salt, qid)] = (fams, sfs, folds, qid.rsplit("_", 1)[0])
    t_by_oid, t_multi = parse_targetannotation_v2(
        RAW_DIR / "targetannotation.fasta.gz", salt
    )

    q_recs = parse_fasta(PROC / "mmseqs-sub" / "queries.faa")
    sub_q = released_queries(q_recs)
    manifest: dict[str, object] = {
        "dataset": "mmseqs-v2-1k",
        "q_multidomain": q_multi,
        "t_multidomain": t_multi,
        "slice_1k_queries": len(sub_q),
    }
    for name, intermediate in (
        ("mmseqs-sub-v2-1k", "mmseqs-sub"),
        ("mmseqs-full-v2-1k", "mmseqs-full"),
    ):
        proc, priv = PROC / name, PRIV / name
        write_fasta(proc / "queries.faa", ((r[0], r[2]) for r in sub_q))
        install_file(PROC / intermediate / "db.faa", proc / "db.faa")
        priv.mkdir(parents=True, exist_ok=True)
        counts = rewrite_mmseqs_truth(
            PRIV / intermediate / "truth.tsv", priv / "truth.tsv", q_by_oid, t_by_oid
        )
        write_json(priv / "truth_meta.json", TRUTH_META)
        manifest[f"{name}_counts"] = counts
        write_json(priv / "manifest.json", {**manifest, "dataset": name})
    return manifest


def build_mmseqs_1m_v2(seed: int = DEFAULT_SEED) -> dict[str, object]:
    """Build mmseqs-1m-v2-1k: the mmseqs-sub-v2-1k queries against 1M targets.

    The database is a uniform random 1M-record subset of the mmseqs-sub database
    (same annotated-to-decoy ratio). Truth and truth_meta are those of
    mmseqs-sub-v2-1k; the scorer only counts truth rows present in db.faa.
    Needs mmseqs-v2-1k to be built first.
    """
    parent_proc = PROC / "mmseqs-sub-v2-1k"
    parent_priv = PRIV / "mmseqs-sub-v2-1k"
    for needed in (parent_proc / "queries.faa", parent_priv / "truth.tsv"):
        if not needed.is_file():
            raise SystemExit(f"build mmseqs-v2-1k first: {needed} is missing")
    proc, priv = PROC / "mmseqs-1m-v2-1k", PRIV / "mmseqs-1m-v2-1k"
    install_file(parent_proc / "queries.faa", proc / "queries.faa")
    n_db = subsample_fasta(
        PROC / "mmseqs-sub" / "db.faa",
        proc / "db.faa",
        n_keep=MMSEQS_1M_TARGETS,
        seed=f"{seed}-mmseqs-1m",
    )
    install_file(parent_priv / "truth.tsv", priv / "truth.tsv")
    write_json(priv / "truth_meta.json", TRUTH_META)
    manifest: dict[str, object] = {
        "dataset": "mmseqs-1m-v2-1k",
        "source_db": "mmseqs-sub/db.faa",
        "n_db": n_db,
        "subsample_seed": f"{seed}-mmseqs-1m",
    }
    write_json(priv / "manifest.json", manifest)
    return manifest


def case_dirs(step: str) -> list[tuple[Path, Path]]:
    """The (inputs, evaluator) directories that one build step produces."""
    pub = {
        "mini-v2": [
            (PROC / "dev" / DEV_SET, PRIV / "dev" / DEV_SET),
            (PROC / "scope40-v2-heldout", PRIV / "scope40-v2-heldout"),
        ],
        "mmseqs-v2-1k": [
            (PROC / name, PRIV / name)
            for name in ("mmseqs-sub-v2-1k", "mmseqs-full-v2-1k")
        ],
        "mmseqs-1m-v2-1k": [(PROC / "mmseqs-1m-v2-1k", PRIV / "mmseqs-1m-v2-1k")],
    }
    return pub[step]


def write_receipts(step: str) -> list[Path]:
    """Validate every case of a step exactly, then write their completeness receipts.

    Every query and database ID needs a well-formed truth row under the scorer's
    own parser; one bad case writes no receipt at all. A receipt is written only
    from the validation of the final bytes, under a temporary name and renamed.
    The runner and the release packager rely on these receipts, so no
    probabilistic check runs later.
    """
    cases = case_dirs(step)
    receipts = [score.build_receipt(proc, priv) for proc, priv in cases]
    for (proc, priv), receipt in zip(cases, receipts, strict=True):
        score.write_receipt(proc, priv, receipt)
    return [priv / score.RECEIPT_NAME for _, priv in cases]


def main(argv: list[str] | None = None) -> None:
    """CLI entrypoint: build and audit the requested homology v2 datasets."""
    builders = {
        "mini-v2": build_mini_v2,
        "mmseqs-v2-1k": build_mmseqs_v2_1k,
        "mmseqs-1m-v2-1k": build_mmseqs_1m_v2,
    }
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--datasets", nargs="+", required=True, choices=builders)
    steps = parser.parse_args(argv).datasets
    for step in steps:
        builders[step]()
        if step == "mini-v2":
            for proc, priv in case_dirs(step):
                audit_dataset(proc, priv, strict_standard_aa=False)
        write_receipts(step)


if __name__ == "__main__":
    main()
