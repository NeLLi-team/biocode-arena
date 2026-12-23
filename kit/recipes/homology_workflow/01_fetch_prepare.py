#!/usr/bin/env python3
"""Fetch and prepare the homology bench datasets.

Build all intermediate sets with:

    python3 benches/homology/workflow/01_fetch_prepare.py

Use `--inputs scope` to fetch only the SCOPe archive for v2. Use
`--inputs mmseqs` to fetch and prepare only the MMseqs2 intermediates.

The default builds the intermediate sets that 01_prepare_v2.py cuts the v2 MMseqs2
slices from; the v1 names (scope40-allvsall, mmseqs-sub, mmseqs-full, dev/mini)
are no longer datasets in bench.toml.

Reads the pinned sources from benches/homology/bench.toml (this script
never writes that file), verifies or downloads the four raw files, and
builds under $NBB_DATA (default <repo>/data):

    processed/homology/dev/mini/          queries.faa  db.faa
    processed/homology/scope40-allvsall/  queries.faa  db.faa
    processed/homology/mmseqs-sub/        queries.faa  db.faa
    processed/homology/mmseqs-full/       queries.faa  db.faa
    private/homology/<dataset>/truth.tsv  and  private/homology/salt

Every sampling step uses seed 11. Sequence ids are replaced by salted
opaque ids (same original id -> same opaque id, so self-hits stay
detectable in all-vs-all sets) and headers carry no descriptions, so
tools cannot read SCOP labels or accessions out of the inputs. Output
record order never follows the source files: the astral sets are sorted
by opaque id, mmseqs-sub is shuffled, and mmseqs-full is permuted
through 256 hash buckets, because the raw targetdb keeps annotated and
decoy records in blocks and file position would leak real vs decoy.
"""

import argparse
import gzip
import hashlib
import os
import random
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import tomllib

SEED = 11
N_PROBES = 50
N_MINI_QUERIES = 200
ASTRAL_N = 15177
QUERY_N = 6370
TARGETDB_N = 30430281
N_BUCKETS = 256
# These four upstream decoys were absent from the released full panel after
# collisions in the original 48-bit namespace. Sub-panel sampling precedes this filter.
RELEASED_FULL_OMISSIONS = frozenset(
    {
        "sp|Q83PH4|HEM3_SHIFL",
        "tr|C7TER6|C7TER6_LACRG",
        "tr|I5EU89|I5EU89_ECOLX",
        "tr|I7IPW9|I7IPW9_BABMI",
    }
)

HERE = Path(__file__).resolve()
BENCH_DIR = HERE.parents[1]  # benches/homology
ROOT = HERE.parents[3]  # repo root
DATA = Path(os.environ.get("NBB_DATA") or ROOT / "data")
RAW = Path(os.environ.get("NBB_PUBLIC_DATA") or DATA) / "raw" / "downloads"
PROC = DATA / "processed" / "homology"
PRIV = DATA / "private" / "homology"

EXPECTED_FILES = {
    "astral-scopedom-seqres-gd-sel-gs-bib-40-2.08.fa",
    "query.fasta",
    "targetannotation.fasta.gz",
    "targetdb.fasta.gz",
}

SCCS_RE = re.compile(r"^[a-z]\.\d+\.\d+\.\d+$")


def log(msg):
    print(msg, flush=True)


def check(cond, msg):
    if not cond:
        log(f"FAIL: {msg}")
        sys.exit(1)


def sccs_levels(sccs):
    parts = sccs.split(".")
    return sccs, ".".join(parts[:3]), ".".join(parts[:2])


# ---------- step a: verify the pinned downloads ----------

def load_sources(
    expected: set[str] = EXPECTED_FILES,
) -> dict[str, tuple[str, int, str]]:
    """Read the complete set of pins required by the selected input group."""
    with open(BENCH_DIR / "bench.toml", "rb") as fh:
        cfg = tomllib.load(fh)
    sources = {}
    for ds in cfg["datasets"].values():
        if ds.get("preparation") == "staged" or "source_urls" not in ds:
            continue
        rows = zip(ds["source_urls"], ds["source_bytes"], ds["source_sha256"])
        for url, nbytes, sha in rows:
            fname = url.rsplit("/", 1)[-1].split("?")[0]
            if fname not in expected:
                continue  # raw inputs of the Pfam benchmark are not used here
            pin = (url, int(nbytes), sha)
            check(sources.get(fname, pin) == pin,
                  f"bench.toml pins disagree with themselves for {fname}")
            sources[fname] = pin
    check(
        set(sources) == expected,
        f"bench.toml pins {sorted(sources)}, expected {sorted(expected)}",
    )
    return sources


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_archive(path: Path, nbytes: int, sha: str) -> None:
    """Check both pins before installing a downloaded archive."""
    check(path.stat().st_size == nbytes, f"{path.name}: size differs from pin {nbytes}")
    check(sha256_file(path) == sha, f"{path.name}: sha256 differs from pin {sha}")


def verify_downloads(sources):
    RAW.mkdir(parents=True, exist_ok=True)
    paths = {}
    for fname in sorted(sources):
        url, nbytes, sha = sources[fname]
        path = RAW / fname
        if path.is_file():
            verify_archive(path, nbytes, sha)
        else:
            log(f"{fname}: missing, downloading from {url}")
            with tempfile.NamedTemporaryFile(
                dir=RAW, suffix=".part", delete=False
            ) as handle:
                partial = Path(handle.name)
            try:
                subprocess.run(
                    ["curl", "-fsSL", "--retry", "3", "-o", str(partial), url],
                    check=True,
                )
                verify_archive(partial, nbytes, sha)
                mask = os.umask(0)
                os.umask(mask)
                os.chmod(partial, 0o666 & ~mask)
                partial.replace(path)
            finally:
                partial.unlink(missing_ok=True)
        log(f"verified {fname}: {nbytes} bytes, sha256 {sha[:16]}...")
        paths[fname] = path
    return paths


# ---------- step c: salt and opaque ids ----------

def load_salt():
    PRIV.mkdir(parents=True, exist_ok=True)
    p = Path(os.environ.get("NBB_RECIPE_KEY_DIR") or PRIV) / "salt"
    if p.is_file():
        salt = p.read_text().strip()
        check(len(salt) == 64, f"{p} does not hold 32 bytes as 64 hex chars")
        log(f"salt: reusing {p}")
    else:
        salt = os.urandom(32).hex()
        p.write_text(salt + "\n")
        os.chmod(p, 0o600)
        log(f"salt: created {p}")
    if os.environ.get("NBB_RECIPE_KEY_DIR"):
        return salt
    rc = subprocess.run(["git", "-C", str(ROOT), "check-ignore", "-q", "data"],
                        capture_output=True).returncode
    if rc == 0:
        log("git check-ignore data: ignored, good")
    elif rc == 1:
        check(False, "data/ is NOT gitignored; refusing to write private truth")
    else:
        log("git check-ignore data: not a git checkout, check skipped")
    return salt


def make_opaque(salt):
    prefix = salt.encode()
    width = 24 if os.environ.get("NBB_RECIPE_KEY_DIR") else 12

    def opaque(orig):
        return "s" + hashlib.sha256(prefix + orig.encode()).hexdigest()[:width]

    return opaque


# ---------- FASTA streaming ----------

def fasta_records(path):
    """Yield (id, header, block); header without '>', block = raw sequence
    lines as stored (bytes, normally newline terminated)."""
    if str(path).endswith(".gz"):
        stream = gzip.open(path, "rb")
    else:
        stream = open(path, "rb", buffering=1 << 20)
    with stream:
        header = None
        parts = []
        for line in stream:
            if line.startswith(b">"):
                if header is not None:
                    yield header.split(maxsplit=1)[0], header, b"".join(parts)
                header = line[1:].rstrip(b"\r\n")
                parts = []
            else:
                parts.append(line)
        if header is not None:
            yield header.split(maxsplit=1)[0], header, b"".join(parts)


def write_fasta(path, items):
    n = 0
    with open(path, "wb", buffering=1 << 20) as out:
        for oid, block in items:
            if not block.endswith(b"\n"):
                block += b"\n"
            out.write(b">" + oid.encode() + b"\n" + block)
            n += 1
    return n


def write_truth(path, rows):
    with open(path, "w", buffering=1 << 20) as out:
        out.write("id\tfamily\tsuperfamily\tfold\tkind\n")
        for r in rows:
            out.write("\t".join(r) + "\n")
    return len(rows)


def pick_probes(labeled_ids):
    pool = sorted(labeled_ids)
    check(len(pool) > N_PROBES, "not enough labeled entries to pick probes")
    return set(random.Random(SEED).sample(pool, N_PROBES))


# ---------- step b + d: astral sets ----------

def parse_astral(path):
    ids, sccs_of, seq_of = [], {}, {}
    for _, header, block in fasta_records(path):
        toks = header.decode().split()
        check(len(toks) >= 2, f"astral header without sccs: {header[:60]!r}")
        did, sccs = toks[0], toks[1]
        check(did not in sccs_of, f"duplicate astral id {did}")
        check(SCCS_RE.match(sccs), f"astral sccs not letter.n.n.n: {sccs} ({did})")
        ids.append(did)
        sccs_of[did] = sccs
        seq_of[did] = block
    check(len(ids) == ASTRAL_N,
          f"astral40 has {len(ids)} sequences, expected {ASTRAL_N}")
    classes = sorted({s[0] for s in sccs_of.values()})
    log(f"astral40: {len(ids)} domains, classes {''.join(classes)}")
    return ids, sccs_of, seq_of


def stratified_mini(ids, sccs_of):
    byclass = {}
    for did in ids:
        byclass.setdefault(sccs_of[did][0], []).append(did)
    classes = sorted(byclass)
    total = len(ids)
    quota = {c: N_MINI_QUERIES * len(byclass[c]) // total for c in classes}
    rem = N_MINI_QUERIES - sum(quota.values())
    frac = sorted(classes, reverse=True,
                  key=lambda c: (N_MINI_QUERIES * len(byclass[c]) % total, c))
    for c in frac[:rem]:
        quota[c] += 1
    rng = random.Random(SEED)
    picked = []
    for c in classes:
        picked.extend(rng.sample(sorted(byclass[c]), quota[c]))
    check(len(picked) == N_MINI_QUERIES,
          f"stratified sample has {len(picked)}, wanted {N_MINI_QUERIES}")
    return picked


def build_astral_sets(ids, sccs_of, seq_of, opaque, summaries):
    oid_of, seen = {}, {}
    for did in ids:
        o = opaque(did)
        check(o not in seen, f"opaque id collision in astral40: {seen.get(o)} vs {did}")
        seen[o] = did
        oid_of[did] = o
    probes = pick_probes(ids)
    order = sorted(ids, key=lambda d: oid_of[d])  # scrambles source order
    rows = []
    for did in order:
        if did in probes:
            rows.append((oid_of[did], "", "", "", "probe"))
        else:
            fam, sf, fold = sccs_levels(sccs_of[did])
            rows.append((oid_of[did], fam, sf, fold, "real"))

    mini_q = stratified_mini(ids, sccs_of)
    for name, query_ids in (("dev/mini", mini_q), ("scope40-allvsall", ids)):
        t0 = time.time()
        (PROC / name).mkdir(parents=True, exist_ok=True)
        (PRIV / name).mkdir(parents=True, exist_ok=True)
        qsorted = sorted(query_ids, key=lambda d: oid_of[d])
        nq = write_fasta(PROC / name / "queries.faa",
                         ((oid_of[d], seq_of[d]) for d in qsorted))
        ndb = write_fasta(PROC / name / "db.faa",
                          ((oid_of[d], seq_of[d]) for d in order))
        nt = write_truth(PRIV / name / "truth.tsv", rows)
        summaries.append(dict(name=name, queries=nq, db=ndb, truth=nt,
                              probes=len(probes), decoys=0,
                              wall_s=time.time() - t0))
        log(f"built {name}: {nq} queries, {ndb} db, {nt} truth rows")


# ---------- step e: annotation and targetdb structure ----------

def parse_annotation(path):
    t0 = time.time()
    labels = {}
    for hid, header, _ in fasta_records(path):
        toks = header.decode().split()
        check(len(toks) >= 2 and SCCS_RE.match(toks[1]),
              f"targetannotation header without sccs: {header[:80]!r}; "
              "structure differs from the expected benchmark layout, stopping")
        aid = toks[0]
        check(aid.startswith("annotated_"),
              f"targetannotation id without annotated_ prefix: {aid}, stopping")
        check(aid not in labels, f"duplicate targetannotation id {aid}, stopping")
        labels[aid] = toks[1]
    log(f"targetannotation: {len(labels)} records, all ids distinct, one sccs "
        f"each ({time.time() - t0:.0f} s)")
    return labels


def scan_targetdb(path, labels):
    t0 = time.time()
    total = real_records = prefixed = n_decoys = 0
    seen_annotated = set()
    decoy_samples = []
    rng = random.Random(SEED)
    for hid, header, _ in fasta_records(path):
        total += 1
        sid = hid.decode()
        if sid.startswith("annotated_"):
            prefixed += 1
        if sid in labels:
            real_records += 1
            seen_annotated.add(sid)
        else:
            n_decoys += 1
            if len(decoy_samples) < 20:
                decoy_samples.append(header.decode()[:110])
            else:
                j = rng.randrange(n_decoys)
                if j < 20:
                    decoy_samples[j] = header.decode()[:110]
    log(f"targetdb scan: total={total} real={real_records} decoys={n_decoys} "
        f"annotated_-prefixed={prefixed} ({time.time() - t0:.0f} s)")
    check(total == TARGETDB_N, f"targetdb total {total} != {TARGETDB_N}")
    check(len(seen_annotated) == len(labels),
          f"only {len(seen_annotated)} of {len(labels)} annotated ids occur in "
          "targetdb; annotated ids are not a subset of targetdb ids")
    check(real_records == len(labels),
          f"annotated ids matched {real_records} targetdb records, expected "
          f"{len(labels)} (once each)")
    check(prefixed == real_records,
          f"{prefixed} records carry the annotated_ prefix but only "
          f"{real_records} are in targetannotation; such records would be "
          "counted as decoys, stopping")
    check(n_decoys == total - real_records, "decoy count != total - annotated")
    log(f"gates ok: total == {TARGETDB_N}; annotated subset ok "
        f"({len(labels)}); decoys = total - annotated = {n_decoys}; "
        "no annotated id counted as decoy (prefix and membership agree)")
    ntr = sum(1 for s in decoy_samples if s.startswith("tr|"))
    nsp = sum(1 for s in decoy_samples if s.startswith("sp|"))
    log(f"decoy header pattern, 20 reservoir samples (seed 11): {ntr}/20 tr|, "
        f"{nsp}/20 sp|; plain UniProt headers with no annotated_ prefix and "
        "no SCOP label (reversed decoy sequences)")
    return n_decoys


# ---------- step f prep: queries ----------

def parse_queries(path, labels):
    qids, qlab, qseq = [], {}, {}
    match = differ = absent = 0
    for hid, header, block in fasta_records(path):
        toks = header.decode().split()
        check(len(toks) >= 2 and SCCS_RE.match(toks[1]),
              f"query header without sccs: {header[:80]!r}")
        qid, sccs = toks[0], toks[1]
        check(qid not in qlab, f"duplicate query id {qid}")
        ann = labels.get("annotated_" + qid.rsplit("_", 1)[0])
        if ann is None:
            absent += 1
        elif ann == sccs:
            match += 1
        else:
            differ += 1
        qids.append(qid)
        qlab[qid] = sccs
        qseq[qid] = block
    check(len(qids) == QUERY_N,
          f"query.fasta has {len(qids)} records, expected {QUERY_N}")
    log(f"queries: {len(qids)}; truth labels use the query header sccs; "
        f"targetannotation cross-check by accession: match={match} "
        f"differ={differ} (other domain of the same protein) absent={absent}")
    if absent:
        log(f"  {absent} query ids have no targetannotation entry; they stay "
            "kind=real with their own header sccs")
    return qids, qlab, qseq


# ---------- step f + g: mmseqs sets ----------

def read_bucket(path):
    recs = []
    data = path.read_bytes()
    off = 0
    while off < len(data):
        (n,) = struct.unpack_from("<I", data, off)
        off += 4
        recs.append(data[off:off + n])
        off += n
    return recs


def build_mmseqs_full(tdb_path, labels, probe_ids, qids, qlab, qseq, qoid,
                      n_decoys, opaque, summaries):
    t0 = time.time()
    ds = PROC / "mmseqs-full"
    priv = PRIV / "mmseqs-full"
    ds.mkdir(parents=True, exist_ok=True)
    priv.mkdir(parents=True, exist_ok=True)
    tmp_dir = DATA / "tmp" / "homology_shuffle"
    if tmp_dir.exists():
        shutil.rmtree(tmp_dir)
    tmp_dir.mkdir(parents=True)

    k = len(labels)
    ts = time.time()
    decoy_ordinals = sorted(random.Random(SEED).sample(range(n_decoys), k))
    log(f"sampled {k} of {n_decoys} decoy ordinals for mmseqs-sub "
        f"({time.time() - ts:.0f} s)")

    public = bool(os.environ.get("NBB_RECIPE_KEY_DIR"))
    omitted = set()
    qoid_rev = {qoid[q]: q for q in qids}
    buckets = [open(tmp_dir / f"b{i:03d}", "wb", buffering=1 << 20)
               for i in range(N_BUCKETS)]
    seen_oids = set()
    dropped = []
    sub_decoys = []
    di = si = 0
    n_rows = n_db = kept_real = probes_blanked = 0
    truth_fh = open(priv / "truth.tsv", "w", buffering=1 << 20)
    truth_fh.write("id\tfamily\tsuperfamily\tfold\tkind\n")
    for hid, _, block in fasta_records(tdb_path):
        sid = hid.decode()
        is_real = sid in labels
        o = opaque(sid)
        if not is_real:
            if si < k and di == decoy_ordinals[si]:
                si += 1
                sub_decoys.append((o, sid, block))
            di += 1
        if public and sid in RELEASED_FULL_OMISSIONS:
            omitted.add(sid)
            continue
        okey = int(o[1:], 16)
        if okey in seen_oids or o in qoid_rev:
            dropped.append(("real" if is_real else "decoy", sid))
            continue
        seen_oids.add(okey)
        if is_real:
            kept_real += 1
            if sid in probe_ids:
                probes_blanked += 1
                row = (o, "", "", "", "probe")
            else:
                fam, sf, fold = sccs_levels(labels[sid])
                row = (o, fam, sf, fold, "real")
        else:
            row = (o, "", "", "", "decoy")
        truth_fh.write("\t".join(row) + "\n")
        n_rows += 1
        if not block.endswith(b"\n"):
            block += b"\n"
        rec = b">" + o.encode() + b"\n" + block
        b = buckets[int(o[1:3], 16)]
        b.write(struct.pack("<I", len(rec)))
        b.write(rec)
        n_db += 1
    for b in buckets:
        b.close()
    if public:
        check(
            omitted == RELEASED_FULL_OMISSIONS and not dropped,
            "released full target membership mismatch",
        )
    check(si == k, f"consumed {si} of {k} sampled decoy ordinals")
    check(len(dropped) <= 5,
          f"{len(dropped)} opaque id collisions, far above expectation: "
          f"{dropped[:5]}")
    dropped_probes = sum(1 for _, sid in dropped if sid in probe_ids)
    check(probes_blanked == N_PROBES - dropped_probes,
          f"blanked {probes_blanked} probes, expected {N_PROBES - dropped_probes}")
    if dropped:
        log(f"NOTE: dropped {len(dropped)} record(s) on opaque id collision "
            f"(48-bit ids over {TARGETDB_N} records): {dropped}")
    for q in qids:
        fam, sf, fold = sccs_levels(qlab[q])
        truth_fh.write("\t".join((qoid[q], fam, sf, fold, "real")) + "\n")
        n_rows += 1
    truth_fh.close()

    nq = write_fasta(ds / "queries.faa",
                     ((qoid[q], qseq[q]) for q in sorted(qids, key=qoid.get)))
    ts = time.time()
    rng = random.Random(SEED)
    order = list(range(N_BUCKETS))
    rng.shuffle(order)
    with open(ds / "db.faa", "wb", buffering=1 << 22) as out:
        for bi in order:
            recs = read_bucket(tmp_dir / f"b{bi:03d}")
            rng.shuffle(recs)
            out.writelines(recs)
    shutil.rmtree(tmp_dir)
    log(f"mmseqs-full db.faa written via {N_BUCKETS}-bucket permutation "
        f"({time.time() - ts:.0f} s)")
    summaries.append(dict(name="mmseqs-full", queries=nq, db=n_db,
                          truth=n_rows, probes=probes_blanked,
                          decoys=n_db - kept_real, wall_s=time.time() - t0))
    log(f"built mmseqs-full: {nq} queries, {n_db} db, {n_rows} truth rows")
    return sub_decoys


def build_mmseqs_sub(annot_path, labels, probe_ids, qids, qlab, qseq, qoid,
                     sub_decoys, opaque, summaries):
    t0 = time.time()
    ds = PROC / "mmseqs-sub"
    priv = PRIV / "mmseqs-sub"
    ds.mkdir(parents=True, exist_ok=True)
    priv.mkdir(parents=True, exist_ok=True)

    seen = {qoid[q]: q for q in qids}
    records = []
    rows = []
    dropped = []
    probes_blanked = 0
    for hid, _, block in fasta_records(annot_path):
        sid = hid.decode()
        o = opaque(sid)
        if o in seen:
            dropped.append(("real", sid, seen[o]))
            continue
        seen[o] = sid
        records.append((o, block))
        if sid in probe_ids:
            probes_blanked += 1
            rows.append((o, "", "", "", "probe"))
        else:
            fam, sf, fold = sccs_levels(labels[sid])
            rows.append((o, fam, sf, fold, "real"))
    n_real = len(records)
    n_dec = 0
    for o, sid, block in sub_decoys:
        if o in seen:
            dropped.append(("decoy", sid, seen[o]))
            continue
        seen[o] = sid
        records.append((o, block))
        rows.append((o, "", "", "", "decoy"))
        n_dec += 1
    if os.environ.get("NBB_RECIPE_KEY_DIR"):
        check(not dropped, "released sub target membership mismatch")
    check(len(dropped) <= 5,
          f"{len(dropped)} opaque id collisions in mmseqs-sub: {dropped[:5]}")
    if dropped:
        log(f"NOTE: mmseqs-sub dropped {len(dropped)} record(s) on opaque id "
            f"collision: {dropped}")
    check(abs(n_real - n_dec) <= len(dropped),
          f"sub reals {n_real} vs decoys {n_dec} differ beyond drops")
    check(probes_blanked == sum(1 for r in rows if r[4] == "probe"),
          "probe bookkeeping broken")
    for q in qids:
        fam, sf, fold = sccs_levels(qlab[q])
        rows.append((qoid[q], fam, sf, fold, "real"))
    rng = random.Random(SEED)
    rng.shuffle(records)
    ndb = write_fasta(ds / "db.faa", records)
    nq = write_fasta(ds / "queries.faa",
                     ((qoid[q], qseq[q]) for q in sorted(qids, key=qoid.get)))
    nt = write_truth(priv / "truth.tsv", rows)
    summaries.append(dict(name="mmseqs-sub", queries=nq, db=ndb, truth=nt,
                          probes=probes_blanked, decoys=n_dec,
                          wall_s=time.time() - t0))
    log(f"built mmseqs-sub: {nq} queries, {ndb} db ({n_real} real + {n_dec} "
        f"decoy, shuffled), {nt} truth rows")


# ---------- step h: leak check and summary ----------

def leak_check(orig_ids: list[str], sccs_terms: list[str], names: list[str]) -> None:
    """Sampled leak check: no original id (substring match) and no raw sccs
    string (whole-word match) may appear in any dataset fasta header.
    Headers are pre-extracted per file, so the multi-pattern greps never
    scan sequence lines."""
    t0 = time.time()
    tmp = DATA / "tmp" / "leak_check"
    if tmp.exists():
        shutil.rmtree(tmp)
    tmp.mkdir(parents=True)
    id_list, sccs_list = tmp / "ids.txt", tmp / "sccs.txt"
    id_list.write_text("".join(t + "\n" for t in orig_ids))
    sccs_list.write_text("".join(t + "\n" for t in sccs_terms))
    heads = tmp / "headers.txt"
    for name in names:
        for faa in ("queries.faa", "db.faa"):
            path = PROC / name / faa
            with open(heads, "wb") as out:
                res = subprocess.run(["grep", "-h", "^>", str(path)],
                                     stdout=out)
            check(res.returncode == 0, f"no headers extracted from {path}")
            for flags, plist in ((("-F",), id_list),
                                 (("-F", "-w"), sccs_list)):
                res = subprocess.run(
                    ["grep", "-c", *flags, "-f", str(plist), str(heads)],
                    capture_output=True, text=True)
                check(res.returncode in (0, 1),
                      f"grep -f {plist.name} failed on {path}: {res.stderr}")
                n = int(res.stdout.strip() or 0)
                check(n == 0,
                      f"leak in {path}: {n} header(s) match {plist.name}")
    shutil.rmtree(tmp)
    log(f"leak check: {len(orig_ids)} sampled original ids (substring) + "
        f"{len(sccs_terms)} raw sccs (word) vs headers of {len(names) * 2} "
        f"fasta files: 0 matches ({time.time() - t0:.0f} s)")


def main():
    t_start = time.time()
    log(f"homology fetch+prepare: root {ROOT}, data {DATA}")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--inputs",
        choices=("all", "scope", "mmseqs"),
        default="all",
        help="Fetch SCOPe for v2 or build the MMseqs2 intermediates.",
    )
    inputs = parser.parse_args().inputs
    scope = {"astral-scopedom-seqres-gd-sel-gs-bib-40-2.08.fa"}
    if inputs == "scope":
        verify_downloads(load_sources(scope))
        return
    expected = EXPECTED_FILES - scope if inputs == "mmseqs" else EXPECTED_FILES
    paths = verify_downloads(load_sources(expected))

    salt = load_salt()
    opaque = make_opaque(salt)
    summaries = []

    # astral sets (steps b and d)
    names = ["mmseqs-sub", "mmseqs-full"]
    ids = []
    if inputs == "all":
        names.extend(("dev/mini", "scope40-allvsall"))
        ids, sccs_of, seq_of = parse_astral(
            paths["astral-scopedom-seqres-gd-sel-gs-bib-40-2.08.fa"]
        )
        build_astral_sets(ids, sccs_of, seq_of, opaque, summaries)
        del seq_of

    # step e
    labels = parse_annotation(paths["targetannotation.fasta.gz"])
    n_decoys = scan_targetdb(paths["targetdb.fasta.gz"], labels)

    qids, qlab, qseq = parse_queries(paths["query.fasta"], labels)
    qoid = {}
    rev = {}
    for q in qids:
        o = opaque(q)
        check(o not in rev, f"opaque collision between queries {rev.get(o)} "
                            f"and {q}")
        rev[o] = q
        qoid[q] = o
    probe_ids = pick_probes(labels.keys())

    # steps f and g
    sub_decoys = build_mmseqs_full(
        paths["targetdb.fasta.gz"], labels, probe_ids, qids, qlab, qseq,
        qoid, n_decoys, opaque, summaries)
    build_mmseqs_sub(
        paths["targetannotation.fasta.gz"], labels, probe_ids, qids, qlab,
        qseq, qoid, sub_decoys, opaque, summaries)

    # step h: sampled leak check, 480 original ids + 20 raw sccs strings
    rng = random.Random(SEED)
    orig_ids = rng.sample(sorted(labels), 160) + [
        d[1] for d in rng.sample(sub_decoys, 160)
    ]
    if ids:
        orig_ids.extend(rng.sample(sorted(ids), 160))
    sccs_terms = rng.sample(sorted(set(labels.values())), 20)
    leak_check(orig_ids, sccs_terms, names)

    log("== summary ==")
    log(f"{'dataset':<18} {'queries':>8} {'db':>10} {'truth':>10} "
        f"{'probes':>7} {'decoys':>10} {'build_s':>8}")
    for s in summaries:
        log(f"{s['name']:<18} {s['queries']:>8} {s['db']:>10} {s['truth']:>10} "
            f"{s['probes']:>7} {s['decoys']:>10} {s['wall_s']:>8.0f}")
    log(f"total wall {time.time() - t_start:.0f} s")


if __name__ == "__main__":
    main()
