"""Shared deterministic utilities for Homology v2 pilot dataset generation."""

from __future__ import annotations

import gzip
import hashlib
import hmac
import json
import os
import random
import re
import shutil
import subprocess
from collections import defaultdict
from collections.abc import Iterable, Iterator
from pathlib import Path

STANDARD_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
STANDARD_AA_STR = "ACDEFGHIKLMNPQRSTVWY"
# Swiss-Prot approximate background residue frequencies for linkers/flanks.
BG_AA_WEIGHTS = (
    0.0825,  # A
    0.0138,  # C
    0.0546,  # D
    0.0672,  # E
    0.0386,  # F
    0.0707,  # G
    0.0227,  # H
    0.0591,  # I
    0.0580,  # K
    0.0965,  # L
    0.0241,  # M
    0.0406,  # N
    0.0474,  # P
    0.0393,  # Q
    0.0553,  # R
    0.0665,  # S
    0.0536,  # T
    0.0686,  # V
    0.0110,  # W
    0.0292,  # Y
)

TRUTH_HEADER_V2 = "id\tfamilies\tsuperfamilies\tfolds\tkind\taccession\n"
SCOPE_FOLD_EXCEPTIONS = [
    ["b.66", "b.67", "b.68", "b.69", "b.70"],
    ["c.2", "c.3", "c.4", "c.5", "c.27", "c.28", "c.30", "c.31"],
]
N_BIAS_CLASSES = 5


def stream_gzip_lines(path: Path) -> Iterator[bytes]:
    """Yield the lines of a gzip file as bytes; use pigz when installed.

    A damaged or truncated file raises instead of ending the stream early.
    """
    if shutil.which("pigz") is None:
        with gzip.open(path, "rb") as handle:
            yield from handle
        return
    proc = subprocess.Popen(["pigz", "-dc", str(path)], stdout=subprocess.PIPE)
    try:
        assert proc.stdout is not None
        yield from proc.stdout
    finally:
        if proc.stdout is not None:
            proc.stdout.close()
        rc = proc.wait()
    if rc != 0:
        raise RuntimeError(f"pigz failed with exit code {rc} on {path}")


def load_or_create_private_salt(salt_path: Path) -> bytes:
    """Load or generate a persisted 32-byte private HMAC salt (mode 0600)."""
    salt_path.parent.mkdir(parents=True, exist_ok=True)
    if salt_path.is_file():
        return salt_path.read_bytes().strip()
    raw = os.urandom(32).hex()
    salt_path.write_text(raw + "\n", encoding="utf-8")
    salt_path.chmod(0o600)
    return raw.encode("ascii")


def opaque_id(salt: bytes, key: str, prefix: str = "seq_") -> str:
    """Derive a deterministic 12-hex opaque sequence identifier."""
    digest = hmac.new(salt, key.encode("utf-8"), hashlib.sha256).hexdigest()[:12]
    return f"{prefix}{digest}"


def is_standard_aa(seq: str) -> bool:
    """Return True if sequence is non-empty and uses only the 20 standard AAs."""
    return bool(seq) and set(seq).issubset(STANDARD_AA)


def _euler_dipeptide_shuffle(body: str, rng: random.Random) -> str:
    """Uniform dipeptide-preserving shuffle (Altschul-Erickson + Wilson walk)."""
    if len(body) <= 2:
        return body
    edges: dict[str, list[str]] = defaultdict(list)
    for i in range(len(body) - 1):
        edges[body[i]].append(body[i + 1])

    end = body[-1]
    in_tree: set[str] = {end}
    last_edge: dict[str, str] = {}

    for vert in edges:
        if vert in in_tree:
            continue
        nxt_step: dict[str, str] = {}
        cur = vert
        while cur not in in_tree:
            step = rng.choice(edges[cur])
            nxt_step[cur] = step
            cur = step
        cur = vert
        while cur not in in_tree:
            last_edge[cur] = nxt_step[cur]
            in_tree.add(cur)
            cur = nxt_step[cur]

    ordered: dict[str, list[str]] = {}
    for vert, nbrs in edges.items():
        rem = list(nbrs)
        if vert != end:
            le = last_edge[vert]
            rem.remove(le)
            rng.shuffle(rem)
            rem.append(le)
        else:
            rng.shuffle(rem)
        ordered[vert] = rem

    pos: dict[str, int] = dict.fromkeys(ordered, 0)
    out = [body[0]]
    cur = body[0]
    while cur in ordered and pos[cur] < len(ordered[cur]):
        nxt = ordered[cur][pos[cur]]
        pos[cur] += 1
        out.append(nxt)
        cur = nxt
    return "".join(out)


def dipeptide_shuffle(seq: str, rng: random.Random) -> str:
    """Shuffle sequence preserving exact 1-mer, 2-mer composition and leading M."""
    if len(seq) <= 3:
        return seq
    if seq[0] == "M":
        return "M" + _euler_dipeptide_shuffle(seq[1:], rng)
    return _euler_dipeptide_shuffle(seq, rng)


def random_bg_seq(length: int, rng: random.Random) -> str:
    """Generate an i.i.d. Swiss-Prot-composition background amino-acid string."""
    if length <= 0:
        return ""
    return "".join(rng.choices(STANDARD_AA_STR, weights=BG_AA_WEIGHTS, k=length))


def make_biased_patch(cls_idx: int, length: int, rng: random.Random) -> str:
    """Generate an independent compositional-bias segment from 5 biological classes.

    Classes:
    0: Coiled-coil heptad repeat (hydrophobic a/d, charged/polar b/c/e/f/g)
    1: Q/N/S/G-rich low-complexity disordered patch
    2: Pro/Ala/Gly-rich linker patch
    3: Acidic D/E-rich patch
    4: Hydrophobic TM-like L/I/V/A/F helix patch
    """
    cls = cls_idx % N_BIAS_CLASSES
    if cls == 0:
        hydro = "LVIMAF"
        polar = "EKQRNDSTAG"
        chars = [
            rng.choice(hydro) if (i % 7 in (0, 3)) else rng.choice(polar)
            for i in range(length)
        ]
        return "".join(chars)
    alphabets = (
        ("QNSGTD", (0.30, 0.25, 0.18, 0.15, 0.06, 0.06)),
        ("PAGSVT", (0.34, 0.26, 0.18, 0.10, 0.06, 0.06)),
        ("DEGSKA", (0.36, 0.36, 0.08, 0.08, 0.06, 0.06)),
        ("LIVAFM", (0.30, 0.22, 0.20, 0.14, 0.09, 0.05)),
    )
    alpha, weights = alphabets[cls - 1]
    return "".join(rng.choices(alpha, weights=weights, k=length))


def insert_patch_in_flank(
    flank: str,
    cls_idx: int,
    rng: random.Random,
    patch_min: int = 42,
    patch_max: int = 64,
) -> str:
    """Replace or insert an independent biased patch inside a flank string."""
    plen = rng.randint(patch_min, patch_max)
    patch = make_biased_patch(cls_idx, plen, rng)
    if len(flank) <= plen + 2:
        prefix = "M" if flank.startswith("M") else ""
        return prefix + patch
    start = rng.randint(1 if flank.startswith("M") else 0, len(flank) - plen)
    return flank[:start] + patch + flank[start + plen :]


def write_fasta(path: Path, records: Iterable[tuple[str, str]]) -> int:
    """Write wrapped 80-col FASTA records and return count written."""
    path.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    with path.open("w", encoding="utf-8") as fh:
        for sid, seq in records:
            fh.write(f">{sid}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")
            n += 1
    return n


def write_truth_v2(
    path: Path,
    rows: Iterable[tuple[str, str, str, str, str, str]],
) -> int:
    """Write 6-column Homology v2 truth.tsv and return row count."""
    path.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    with path.open("w", encoding="utf-8") as fh:
        fh.write(TRUTH_HEADER_V2)
        for row in rows:
            fh.write("\t".join(row) + "\n")
            n += 1
    return n


def write_json(path: Path, payload: dict[str, object]) -> None:
    """Write indented JSON file with trailing newline."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def parse_fasta(path: Path) -> list[tuple[str, str, str]]:
    """Read plain FASTA as list of (id, full_header, sequence)."""
    records: list[tuple[str, str, str]] = []
    cur_id: str | None = None
    cur_hdr = ""
    buf: list[str] = []
    with path.open("r", encoding="utf-8") as fh:
        for raw in fh:
            if raw.startswith(">"):
                if cur_id is not None:
                    records.append((cur_id, cur_hdr, "".join(buf)))
                cur_hdr = raw[1:].strip()
                cur_id = cur_hdr.split()[0]
                buf = []
            else:
                buf.append(raw.strip())
    if cur_id is not None:
        records.append((cur_id, cur_hdr, "".join(buf)))
    return records


SCCS_RE = re.compile(r"^[a-z]\.\d+\.\d+\.\d+$")


def sccs_levels(sccs: str) -> tuple[str, str, str]:
    parts = sccs.split(".")
    return sccs, ".".join(parts[:3]), ".".join(parts[:2])


def parse_all_sccs(header: str) -> tuple[str, str, str]:
    """Extract all unique SCOPe sccs tokens before optional '|' from header."""
    pre = header.split("|", 1)[0]
    toks = pre.split()[1:]
    fams: set[str] = set()
    sfs: set[str] = set()
    folds: set[str] = set()
    for tok in toks:
        if SCCS_RE.match(tok):
            fam, sf, fl = sccs_levels(tok)
            fams.add(fam)
            sfs.add(sf)
            folds.add(fl)
    if not fams:
        raise ValueError(f"no valid SCOPe sccs tokens in header: {header[:120]!r}")
    return ";".join(sorted(fams)), ";".join(sorted(sfs)), ";".join(sorted(folds))


def mmseqs_id(salt: bytes, orig: str) -> str:
    """Match the intermediate workflow in either identifier namespace."""
    width = 24 if os.environ.get("NBB_RECIPE_KEY_DIR") else 12
    return "s" + hashlib.sha256(salt + orig.encode("utf-8")).hexdigest()[:width]


def select_dev_fold_items(
    recs: list[tuple[str, str, str]],
    rng: random.Random,
) -> tuple[set[str], list[tuple[str, str, str]]]:
    exc_map = {
        fl: f"EXC_{gid}" for gid, grp in enumerate(SCOPE_FOLD_EXCEPTIONS) for fl in grp
    }
    by_unit: dict[str, list[tuple[str, str, str]]] = defaultdict(list)
    for did, hdr, seq in recs:
        sccs = hdr.split()[1]
        _, _, fl = sccs_levels(sccs)
        by_unit[exc_map.get(fl, fl)].append((did, sccs, seq))

    by_class: dict[str, list[str]] = defaultdict(list)
    for unit in sorted(by_unit):
        if not unit.startswith("EXC_"):
            by_class[unit.split(".")[0]].append(unit)

    dev_units: set[str] = set()
    for units in by_class.values():
        dev_units.update(rng.sample(units, max(1, round(len(units) * 0.10))))
    dev_items = [item for u in sorted(dev_units) for item in by_unit[u]]
    return dev_units, dev_items


def parse_targetannotation_v2(
    path: Path,
    salt: bytes,
) -> tuple[dict[str, tuple[str, str, str, str]], int]:
    """Stream targetannotation.fasta.gz to recover all multi-domain labels."""
    by_oid: dict[str, tuple[str, str, str, str]] = {}
    n_multi = 0
    for raw in stream_gzip_lines(path):
        if not raw.startswith(b">"):
            continue
        hdr = raw[1:].decode("utf-8").strip()
        aid = hdr.split(None, 1)[0]
        fams, sfs, folds = parse_all_sccs(hdr)
        if ";" in fams:
            n_multi += 1
        acc = aid.removeprefix("annotated_")
        by_oid[mmseqs_id(salt, aid)] = (fams, sfs, folds, acc)
    return by_oid, n_multi


def rewrite_mmseqs_truth(
    v1_truth: Path,
    truth_out: Path,
    q_by_oid: dict[str, tuple[str, str, str, str]],
    t_by_oid: dict[str, tuple[str, str, str, str]],
) -> dict[str, int]:
    counts = {"q_matched": 0, "t_matched": 0, "probes_restored": 0, "decoys": 0}
    with (
        v1_truth.open("r", encoding="utf-8") as fin,
        truth_out.open("w", encoding="utf-8") as fout,
    ):
        _ = fin.readline()
        fout.write("id\tfamilies\tsuperfamilies\tfolds\tkind\taccession\n")
        for line in fin:
            parts = line.rstrip("\r\n").split("\t")
            oid, kind = parts[0], parts[4]
            if oid in q_by_oid:
                fams, sfs, folds, acc = q_by_oid[oid]
                fout.write(f"{oid}\t{fams}\t{sfs}\t{folds}\treal\t{acc}\n")
                counts["q_matched"] += 1
            elif oid in t_by_oid:
                fams, sfs, folds, acc = t_by_oid[oid]
                fout.write(f"{oid}\t{fams}\t{sfs}\t{folds}\treal\t{acc}\n")
                counts["t_matched"] += 1
                counts["probes_restored"] += int(kind == "probe")
            elif kind == "decoy":
                fout.write(f"{oid}\t\t\t\tdecoy\t\n")
                counts["decoys"] += 1
            else:
                raise RuntimeError(f"unmatched non-decoy v1 truth row: {oid} ({kind})")
    return counts


def install_file(src: Path, dst: Path) -> None:
    """Place a regular file at dst: a hard link to src, or a copy across filesystems."""
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.unlink(missing_ok=True)
    try:
        os.link(src, dst)
    except OSError:
        shutil.copyfile(src, dst)
