"""Homology v2 scorer: multi-domain AUC1, non-cumulative levels, and CVE retrieval.

Evaluates 4-column search output (`query`, `target`, `evalue`, `bitscore`) against
a 6-column truth table (`id`, `families`, `superfamilies`, `folds`, `kind`,
`accession`) and the required `truth_meta.json`.

Key semantics:
- One symmetric pair classifier governs both hit labels and possible-TP
  denominators, counting distinct database targets (never double-counting
  multi-domain targets) and excluding self-ID and self-accession matches from
  both numerators and denominators.
- Non-cumulative hierarchical levels (Foldseek semantics): curated `family`,
  unambiguous cross-family `superfamily`, cross-superfamily `fold`, plus
  cumulative `homolog` (family + superfamily, including SCOPe `.0` domains).
- Exact expected tie-group math (`t / (f + 1)` for AUC1 and `j * t / (f + 1)`
  for discrete CVE area over EPQ in `[0, 1]`), ranked by `(evalue, -bitscore)`.
- Strict contract enforcement: finite scores, `evalue >= 0`, contiguous query
  blocks, unique `(query, target)` pairs, and a cap on unique nonself hits per query.
"""

from __future__ import annotations

import errno
import hashlib
import heapq
import io
import json
import math
import os
import tempfile
from collections import Counter, defaultdict
from collections.abc import Iterator
from itertools import groupby
from pathlib import Path
from typing import NamedTuple

SCORING_VERSION = "2.1.0"
INPUT_RECEIPT_VERSION = "2.0.0"
KINDS = frozenset({"real", "decoy", "trap", "probe"})
FP_KINDS = frozenset({"decoy", "trap"})
TRUTH_HEADER = ["id", "families", "superfamilies", "folds", "kind", "accession"]
DEFAULT_MAX_HITS = 4000


class _Recorded(io.RawIOBase):
    """A raw file reader that hashes and counts the bytes of the one read."""

    def __init__(self, path: Path) -> None:
        super().__init__()
        self._file = Path(path).open("rb", buffering=0)  # noqa: SIM115
        self.sha = hashlib.sha256()
        self.size = 0
        self.at_eof = False

    def readable(self) -> bool:
        return True

    def readinto(self, buffer: memoryview) -> int:
        count = self._file.readinto(buffer)
        if count:
            self.sha.update(memoryview(buffer)[:count])
            self.size += count
        else:
            self.at_eof = True
        return count

    def close(self) -> None:
        self._file.close()
        super().close()


_recording: dict[Path, _Recorded] | None = None


def _open_case_file(path: Path, *, text: bool) -> io.IOBase:
    """Open a case file for parsing; while a receipt is built, hash it as it is read."""
    if _recording is None:
        return Path(path).open("r", encoding="utf-8") if text else Path(path).open("rb")
    raw = _Recorded(path)
    _recording[Path(path)] = raw
    buffered = io.BufferedReader(raw)
    return io.TextIOWrapper(buffered, encoding="utf-8") if text else buffered


class TruthMeta(NamedTuple):
    """Dataset-level scoring metadata loaded from the required truth_meta.json."""

    max_hits_per_query: int
    unclassified_family_suffix: str | None
    fold_group_of: dict[str, int]


class LabelSig(NamedTuple):
    """Canonical domain-annotation signature of a real protein."""

    curated_fams: frozenset[str]
    dot0_sfs: frozenset[str]
    sfs: frozenset[str]
    folds: frozenset[str]


class TruthRow(NamedTuple):
    """Parsed truth row for one sequence identifier."""

    sig: LabelSig
    kind: str
    accession: str


class PairOutcome(NamedTuple):
    """Symmetric classification of a non-self (query, target) pair."""

    is_fp: bool
    is_trap: bool
    is_fam_tp: bool
    is_sf_tp: bool
    is_fold_tp: bool
    is_hom_tp: bool


class HitRow(NamedTuple):
    """One validated hit inside a single query block."""

    ev: float
    bs: float
    idx: int
    target: str


class InvalidOutputError(ValueError):
    """Raised internally when tool output fails contract validation."""


class _CveTracker:
    """Online FPEPQ counters plus exact (N_elig + 1)-FP cutoff heap for CVE."""

    def __init__(self, hom_denoms: dict[str, int]) -> None:
        self.n_elig = sum(1 for n in hom_denoms.values() if n > 0)
        self.weights = {
            q: 1.0 / (n * self.n_elig) for q, n in hom_denoms.items() if n > 0
        }
        self.cap = self.n_elig + 1
        self.fp_heap: list[tuple[float, float]] = []
        self.retained: list[tuple[float, float, float, bool]] = []
        self._compact_at = max(4096, 4 * self.cap)
        self.c001 = 0
        self.c01 = 0
        self.c1 = 0

    def _compact(self) -> None:
        worst_neg_ev, worst_bs = self.fp_heap[0]
        cutoff = (-worst_neg_ev, -worst_bs)
        self.retained = [r for r in self.retained if (r[0], r[1]) <= cutoff]
        self._compact_at = max(4096, 4 * self.cap, 2 * len(self.retained))

    def record(
        self,
        *,
        ev: float,
        bs: float,
        query: str,
        is_hom_tp: bool,
        is_fp: bool,
    ) -> None:
        if is_fp and ev <= 1.0:
            self.c1 += 1
            if ev <= 0.1:
                self.c01 += 1
                if ev <= 0.01:
                    self.c001 += 1
        w = self.weights.get(query)
        if w is None or not (is_hom_tp or is_fp):
            return
        neg_bs = -bs
        if len(self.fp_heap) >= self.cap:
            worst_neg_ev, worst_bs = self.fp_heap[0]
            worst_key = (-worst_neg_ev, -worst_bs)
            if (ev, neg_bs) > worst_key:
                return
            if is_fp and (ev, neg_bs) < worst_key:
                heapq.heapreplace(self.fp_heap, (-ev, bs))
        elif is_fp:
            heapq.heappush(self.fp_heap, (-ev, bs))
        self.retained.append((ev, neg_bs, w if is_hom_tp else 0.0, is_fp))
        if len(self.fp_heap) >= self.cap and len(self.retained) >= self._compact_at:
            self._compact()


class ParsedResult(NamedTuple):
    """Per-query AUC1 TP counts and streaming CVE/FPEPQ tracker state."""

    query_tps: dict[str, tuple[float, float, float, float]]
    sensitivity_tps: dict[str, tuple[int, float]]
    trap_first_fp: dict[str, float]
    cve: _CveTracker
    file_evalue_monotone: bool
    max_reported_evalue: float | None


LEVELS = ("auc1_family", "auc1_superfamily", "auc1_fold", "auc1_homolog")


def _plural(label: str, count: int) -> str:
    if count == 1:
        return label
    return "queries" if label == "query" else f"{label}s"


def load_evaluator(
    dataset_dir: Path, private_dir: Path
) -> tuple[TruthMeta, dict[str, TruthRow], list[str], set[str]]:
    """Load both FASTAs and both evaluator files; refuse an incomplete evaluator.

    Every query and every database ID needs a truth row; extra truth rows are
    valid (a database slice shares the truth of its parent). Without that check
    a target missing from truth.tsv would silently drop out of the AUC1
    denominators. The failure is a FileNotFoundError under the evaluator
    directory, which the score worker reports as a host error, so no tool
    record is saved.
    """
    dataset_dir, private_dir = Path(dataset_dir), Path(private_dir)
    for path in (
        dataset_dir / "queries.faa",
        dataset_dir / "db.faa",
        private_dir / "truth.tsv",
        private_dir / "truth_meta.json",
    ):
        if not path.is_file():
            raise FileNotFoundError(errno.ENOENT, "evaluator is incomplete", str(path))
    meta = read_meta(private_dir / "truth_meta.json")
    truth = read_truth(private_dir / "truth.tsv", meta)
    queries = _read_query_ids(dataset_dir / "queries.faa")
    db_ids = _read_db_ids(dataset_dir / "db.faa")
    for label, ids in (("query", queries), ("database ID", db_ids)):
        unlabelled = sorted({name for name in ids if name not in truth})
        if unlabelled:
            raise FileNotFoundError(
                errno.ENOENT,
                f"evaluator truth.tsv lacks {len(unlabelled)} "
                f"{_plural(label, len(unlabelled))} (first: {unlabelled[:3]})",
                str(private_dir / "truth.tsv"),
            )
    return meta, truth, queries, db_ids


RECEIPT_NAME = "completeness.json"
RECEIPT_FILES = (
    ("dataset", "queries.faa"),
    ("dataset", "db.faa"),
    ("private", "truth.tsv"),
    ("private", "truth_meta.json"),
)


def _case_files(dataset_dir: Path, private_dir: Path) -> dict[str, Path]:
    bases = {"dataset": Path(dataset_dir), "private": Path(private_dir)}
    return {name: bases[where] / name for where, name in RECEIPT_FILES}


def build_receipt(dataset_dir: Path, private_dir: Path) -> dict[str, object]:
    """Validate a case exactly and return its completeness receipt.

    Uses the scorer's own parsers, so a truncated truth row, a duplicate or bad
    row, and any query or database ID without a truth row (after the scorer's
    whitespace rules) fail here, once, where the bytes are produced. Each file
    is read exactly once: its SHA-256 and size come from the same read that
    validates it, and a file that changed during that read is refused.
    """
    global _recording  # noqa: PLW0603
    files = _case_files(dataset_dir, private_dir)
    _recording = {}
    try:
        _, truth, queries, db_ids = load_evaluator(dataset_dir, private_dir)
        recorded = _recording
    finally:
        _recording = None
    listed = {}
    for name, path in files.items():
        raw = recorded[Path(path)]
        if not raw.at_eof or raw.size != path.stat().st_size:
            raise ValueError(f"{path} changed while it was validated")
        listed[name] = {"sha256": raw.sha.hexdigest(), "size": raw.size}
    return {
        "scorer_version": INPUT_RECEIPT_VERSION,
        "n_ids": {"queries": len(queries), "db": len(db_ids), "truth": len(truth)},
        "files": listed,
    }


def write_receipt(
    dataset_dir: Path, private_dir: Path, receipt: dict[str, object] | None = None
) -> dict[str, object]:
    """Write `completeness.json` into the evaluator directory of a validated case.

    Without a receipt from `build_receipt`, the case is validated first. Each
    writer uses its own temporary file in the same directory, synced and then
    renamed into place, so concurrent writers cannot corrupt the published file.
    """
    receipt = receipt or build_receipt(dataset_dir, private_dir)
    path = Path(private_dir) / RECEIPT_NAME
    handle, name = tempfile.mkstemp(
        dir=path.parent, prefix=f".{RECEIPT_NAME}.", suffix=".tmp"
    )
    try:
        with os.fdopen(handle, "w", encoding="utf-8") as stream:
            stream.write(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
            stream.flush()
            os.fsync(stream.fileno())
        Path(name).replace(path)
    except BaseException:
        Path(name).unlink(missing_ok=True)
        raise
    return receipt


def check_inputs(
    dataset_dir: Path, private_dir: Path, *, full_hash: bool = False
) -> None:
    """Pre-run check used by the runner: deterministic, and cheap for large cases.

    The receipt written by `write_receipt` must exist, name this scorer generation,
    and list the byte size of each of the four case files. With `full_hash` (the
    runner sets it for internal and held datasets, which no release verifies) the
    SHA-256 of every file must also match; those cases are small. For public and
    dev cases the content hashes are enforced when the release is installed, and
    the exact completeness check ran once at build time.
    """
    files = _case_files(dataset_dir, private_dir)
    for path in (*files.values(), Path(private_dir) / RECEIPT_NAME):
        if not path.is_file():
            raise FileNotFoundError(errno.ENOENT, "evaluator is incomplete", str(path))
    receipt_path = Path(private_dir) / RECEIPT_NAME
    receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
    if receipt.get("scorer_version") != INPUT_RECEIPT_VERSION:
        raise FileNotFoundError(
            errno.ENOENT,
            f"completeness receipt is for scorer {receipt.get('scorer_version')!r}",
            str(receipt_path),
        )
    for name, path in files.items():
        listed = (receipt.get("files") or {}).get(name)
        if not listed or listed.get("size") != path.stat().st_size:
            raise FileNotFoundError(
                errno.ENOENT,
                f"{name} differs in size from its completeness receipt",
                str(path),
            )
        if full_hash:
            with path.open("rb") as handle:
                digest = hashlib.file_digest(handle, "sha256").hexdigest()
            if digest != listed.get("sha256"):
                raise FileNotFoundError(
                    errno.ENOENT,
                    f"{name} differs from its completeness receipt (sha256)",
                    str(path),
                )


def score_run(
    dataset_dir: Path,
    out_path: Path,
    private_dir: Path,
    wall_s: float | None,
) -> dict[str, object]:
    """Score hits.tsv against v2 truth and return metrics or an integrity failure."""
    metrics, _ = score_run_detailed(dataset_dir, out_path, private_dir, wall_s)
    if metrics.get("failed"):
        raise InvalidOutputError(str(metrics["reason"]))
    return metrics


def score_run_detailed(
    dataset_dir: Path,
    out_path: Path,
    private_dir: Path,
    wall_s: float | None,
) -> tuple[dict[str, object], dict[str, dict[str, float | None]]]:
    """Return score_run metrics plus per-query AUC1 by level (None: ineligible)."""
    dataset_dir = Path(dataset_dir)
    out_path = Path(out_path)
    private_dir = Path(private_dir)

    meta, truth, queries, db_ids = load_evaluator(dataset_dir, private_dir)

    if not out_path.is_file() or out_path.stat().st_size == 0:
        return {"failed": True, "reason": "no hits written"}, {}

    denominators = compute_denominators(queries, db_ids, truth, meta)
    hom_denoms = {q: denominators[q][3] for q in queries if truth[q].kind == "real"}
    pfam = dataset_dir.name == "pfam38-twilight-multidom" or any(
        clan.startswith("CL") for q in queries for clan in truth[q].sig.sfs
    )
    try:
        parsed = _stream_and_score_hits(
            out_path=out_path,
            qset=set(queries),
            db_ids=db_ids,
            truth=truth,
            meta=meta,
            hom_denoms=hom_denoms,
            pfam=pfam,
        )
    except InvalidOutputError as err:
        return {"failed": True, "reason": str(err)}, {}
    except UnicodeDecodeError as err:
        return {"failed": True, "reason": f"hits file is not valid UTF-8: {err}"}, {}

    return _aggregate_metrics(
        budget=meta.max_hits_per_query,
        pfam=pfam,
        queries=queries,
        truth=truth,
        denominators=denominators,
        parsed=parsed,
        wall_s=wall_s,
    )


def oracle_ceilings(dataset_dir: Path, private_dir: Path) -> dict[str, object]:
    """Best reachable mean AUC1 per level within the hit budget, with eligible counts.

    Returns `<level>` (None when no query is eligible) and `n_eligible_<level>`
    for each level in LEVELS, plus `n_real_queries`.
    """
    meta, truth, queries, db_ids = load_evaluator(dataset_dir, private_dir)
    denominators = compute_denominators(queries, db_ids, truth, meta)
    budget = meta.max_hits_per_query
    ceilings: dict[str, object] = {
        "n_real_queries": sum(truth[q].kind == "real" for q in queries)
    }
    for lvl, level in enumerate(LEVELS):
        possible = [d[lvl] for d in denominators.values() if d[lvl] > 0]
        ceilings[f"n_eligible_{level}"] = len(possible)
        ceilings[level] = (
            sum(min(n, budget) / n for n in possible) / len(possible)
            if possible
            else None
        )
    return ceilings


def read_meta(path: Path) -> TruthMeta:
    """Load the required truth_meta.json into a validated TruthMeta record."""
    if not path.is_file():
        raise FileNotFoundError(errno.ENOENT, "evaluator is incomplete", str(path))
    with _open_case_file(path, text=True) as handle:
        raw = json.loads(handle.read())
    max_hits = int(raw.get("max_hits_per_query", DEFAULT_MAX_HITS))
    if not 1 <= max_hits <= DEFAULT_MAX_HITS:
        raise ValueError(f"{path}: max_hits_per_query must be positive and at most 4000")
    suffix = raw.get("unclassified_family_suffix")
    if suffix is not None and (not isinstance(suffix, str) or not suffix):
        raise ValueError(f"{path}: bad unclassified_family_suffix {suffix!r}")
    fold_group_of: dict[str, int] = {}
    for gid, group in enumerate(raw.get("homologous_fold_groups") or []):
        for fold in group:
            if fold in fold_group_of and fold_group_of[fold] != gid:
                raise ValueError(f"{path}: fold {fold!r} in overlapping groups")
            fold_group_of[fold] = gid
    return TruthMeta(max_hits, suffix, fold_group_of)


def _parse_tokens(field: str) -> frozenset[str]:
    if not field:
        return frozenset()
    return frozenset(tok.strip() for tok in field.split(";") if tok.strip())


def _build_sig(
    fam_field: str,
    sf_field: str,
    fold_field: str,
    meta: TruthMeta,
    line_no: int,
) -> LabelSig:
    fams = _parse_tokens(fam_field)
    sfs = _parse_tokens(sf_field)
    folds = _parse_tokens(fold_field)
    suffix = meta.unclassified_family_suffix
    if suffix is None:
        return LabelSig(fams, frozenset(), sfs, folds)

    curated: set[str] = set()
    dot0_sfs: set[str] = set()
    for fam in fams:
        if fam.endswith(suffix):
            parent_sf = fam[: -len(suffix)]
            if parent_sf not in sfs:
                raise ValueError(
                    f"truth line {line_no}: unclassified family {fam!r} "
                    f"parent {parent_sf!r} absent from superfamilies {sorted(sfs)}"
                )
            dot0_sfs.add(parent_sf)
        else:
            curated.add(fam)
    return LabelSig(frozenset(curated), frozenset(dot0_sfs), sfs, folds)


def read_truth(path: Path, meta: TruthMeta) -> dict[str, TruthRow]:
    """Read a 6-column Homology v2 truth.tsv keyed by sequence identifier."""
    rows: dict[str, TruthRow] = {}
    # The full panel has millions of decoys with the same immutable value.
    empty_decoy = TruthRow(_build_sig("", "", "", meta, 0), "decoy", "")
    with _open_case_file(path, text=True) as fh:
        header_line = fh.readline()
        if not header_line:
            raise ValueError(f"{path}: empty truth file")
        header = [col.strip() for col in header_line.rstrip("\r\n").split("\t")]
        if header != TRUTH_HEADER:
            raise ValueError(f"{path}: header must be {TRUTH_HEADER}, got {header}")
        for line_no, raw in enumerate(fh, start=2):
            if not raw.strip():
                continue
            parts = [part.strip() for part in raw.rstrip("\r\n").split("\t")]
            if len(parts) != 6:
                raise ValueError(f"{path} line {line_no}: expected 6 columns")
            ident, fam_s, sf_s, fold_s, kind, acc = parts
            if kind not in KINDS:
                raise ValueError(f"{path} line {line_no}: bad kind {kind!r}")
            if ident in rows:
                raise ValueError(f"{path} line {line_no}: duplicate id {ident!r}")
            if kind != "real" and (fam_s or sf_s or fold_s):
                raise ValueError(
                    f"{path} line {line_no}: non-real {kind!r} must have empty labels"
                )
            if kind == "decoy" and not acc:
                rows[ident] = empty_decoy
                continue
            sig = _build_sig(fam_s, sf_s, fold_s, meta, line_no)
            rows[ident] = TruthRow(sig, kind, acc)
    return rows


def _read_query_ids(queries_faa: Path) -> list[str]:
    with _open_case_file(queries_faa, text=True) as fh:
        ids = [line[1:].split()[0] for line in fh if line.startswith(">")]
    if not ids:
        raise ValueError(f"no sequences in {queries_faa}")
    return ids


def _read_db_ids(db_faa: Path) -> set[str]:
    with _open_case_file(db_faa, text=False) as fh:
        ids = {
            line[1:].split(None, 1)[0].decode("utf-8")
            for line in fh
            if line.startswith(b">")
        }
    if not ids:
        raise ValueError(f"no sequences in {db_faa}")
    return ids


def _is_self(q_id: str, t_id: str, q_acc: str, t_acc: str) -> bool:
    return t_id == q_id or (bool(q_acc) and q_acc == t_acc)


def _in_same_fold_exception(
    q_folds: frozenset[str],
    t_folds: frozenset[str],
    fold_group_of: dict[str, int],
) -> bool:
    if not fold_group_of:
        return False
    q_groups = {fold_group_of[f] for f in q_folds if f in fold_group_of}
    if not q_groups:
        return False
    return any(fold_group_of.get(f) in q_groups for f in t_folds)


def classify_sigs(
    q_sig: LabelSig,
    t_sig: LabelSig,
    t_kind: str,
    meta: TruthMeta,
) -> PairOutcome:
    """Classify a non-self (query, target) pair symmetrically across all levels."""
    if t_kind in FP_KINDS:
        return PairOutcome(True, t_kind == "trap", False, False, False, False)
    if t_kind != "real":
        return PairOutcome(False, False, False, False, False, False)

    shared_sfs = q_sig.sfs & t_sig.sfs
    shared_fams = q_sig.curated_fams & t_sig.curated_fams
    shared_folds = q_sig.folds & t_sig.folds

    is_hom_tp = bool(shared_sfs)
    is_fam_tp = bool(shared_fams)

    # Non-cumulative superfamily TP: shares >=1 superfamily, no shared curated family,
    # and no unclassified (.0) domain on EITHER side in any shared superfamily.
    has_ambig_sf = any(
        (sf in q_sig.dot0_sfs) or (sf in t_sig.dot0_sfs) for sf in shared_sfs
    )
    is_sf_tp = bool(shared_sfs) and not is_fam_tp and not has_ambig_sf

    # Non-cumulative fold TP: shares >=1 fold and zero superfamilies.
    is_fold_tp = bool(shared_folds) and not shared_sfs

    # Real-real FP only when there is no shared superfamily/family/fold, both fold sets
    # are non-empty, and no pair falls in a homologous-fold exception group.
    is_fp = (
        not shared_sfs
        and not shared_fams
        and bool(q_sig.folds)
        and bool(t_sig.folds)
        and not shared_folds
        and not _in_same_fold_exception(q_sig.folds, t_sig.folds, meta.fold_group_of)
    )
    return PairOutcome(is_fp, False, is_fam_tp, is_sf_tp, is_fold_tp, is_hom_tp)


def _index_db_signatures(
    queries: list[str],
    db_ids: set[str],
    truth: dict[str, TruthRow],
) -> tuple[
    Counter[LabelSig],
    dict[tuple[str, str], set[LabelSig]],
    dict[str, LabelSig],
    dict[str, list[tuple[str, LabelSig]]],
]:
    query_accs = {truth[q].accession for q in queries if truth[q].accession}
    qset = set(queries)
    sig_counts: Counter[LabelSig] = Counter()
    self_id_sigs: dict[str, LabelSig] = {}
    acc_db_sigs: dict[str, list[tuple[str, LabelSig]]] = defaultdict(list)

    for ident, row in truth.items():
        if row.kind != "real" or ident not in db_ids:
            continue
        sig_counts[row.sig] += 1
        if ident in qset:
            self_id_sigs[ident] = row.sig
        if row.accession and row.accession in query_accs:
            acc_db_sigs[row.accession].append((ident, row.sig))

    by_token: dict[tuple[str, str], set[LabelSig]] = defaultdict(set)
    for sig in sig_counts:
        for fam in sig.curated_fams:
            by_token[("f", fam)].add(sig)
        for sf in sig.sfs:
            by_token[("s", sf)].add(sig)
        for fl in sig.folds:
            by_token[("l", fl)].add(sig)
    return sig_counts, by_token, self_id_sigs, acc_db_sigs


def _subtract_self_targets(
    q_id: str,
    qrow: TruthRow,
    counts: tuple[int, int, int, int],
    self_id_sigs: dict[str, LabelSig],
    acc_db_sigs: dict[str, list[tuple[str, LabelSig]]],
    meta: TruthMeta,
) -> tuple[int, int, int, int]:
    excluded: dict[str, LabelSig] = (
        dict(acc_db_sigs.get(qrow.accession, ())) if qrow.accession else {}
    )
    if q_id in self_id_sigs:
        excluded[q_id] = self_id_sigs[q_id]
    fam_n, sf_n, fold_n, hom_n = counts
    for tsig in excluded.values():
        oc = classify_sigs(qrow.sig, tsig, "real", meta)
        fam_n -= int(oc.is_fam_tp)
        sf_n -= int(oc.is_sf_tp)
        fold_n -= int(oc.is_fold_tp)
        hom_n -= int(oc.is_hom_tp)
    return (fam_n, sf_n, fold_n, hom_n)


def compute_denominators(
    queries: list[str],
    db_ids: set[str],
    truth: dict[str, TruthRow],
    meta: TruthMeta,
) -> dict[str, tuple[int, int, int, int]]:
    """Compute exact distinct-target possible TPs per query via signature grouping."""
    sig_counts, by_token, self_id_sigs, acc_db_sigs = _index_db_signatures(
        queries, db_ids, truth
    )
    cache: dict[LabelSig, tuple[int, int, int, int]] = {}
    denominators: dict[str, tuple[int, int, int, int]] = {}

    for q in queries:
        qrow = truth[q]
        if qrow.kind != "real":
            denominators[q] = (0, 0, 0, 0)
            continue
        if qrow.sig not in cache:
            cache[qrow.sig] = _sig_possible_counts(qrow.sig, sig_counts, by_token, meta)
        denominators[q] = _subtract_self_targets(
            q, qrow, cache[qrow.sig], self_id_sigs, acc_db_sigs, meta
        )
    return denominators


def _sig_possible_counts(
    q_sig: LabelSig,
    sig_counts: Counter[LabelSig],
    by_token: dict[tuple[str, str], set[LabelSig]],
    meta: TruthMeta,
) -> tuple[int, int, int, int]:
    candidates: set[LabelSig] = set()
    for f in q_sig.curated_fams:
        candidates.update(by_token.get(("f", f), ()))
    for s in q_sig.sfs:
        candidates.update(by_token.get(("s", s), ()))
    for fl in q_sig.folds:
        candidates.update(by_token.get(("l", fl), ()))

    fam_n = sf_n = fold_n = hom_n = 0
    for t_sig in candidates:
        oc = classify_sigs(q_sig, t_sig, "real", meta)
        cnt = sig_counts[t_sig]
        fam_n += cnt * int(oc.is_fam_tp)
        sf_n += cnt * int(oc.is_sf_tp)
        fold_n += cnt * int(oc.is_fold_tp)
        hom_n += cnt * int(oc.is_hom_tp)
    return (fam_n, sf_n, fold_n, hom_n)


def _parse_hit_line(
    line: str,
    line_no: int,
    qset: set[str],
    db_ids: set[str],
    truth: dict[str, TruthRow],
) -> tuple[str, str, float, float]:
    parts = line.rstrip("\r\n").split("\t")
    if len(parts) != 4:
        raise InvalidOutputError(f"line {line_no}: expected 4 tab-separated columns")
    query, target, ev_s, bs_s = parts
    try:
        ev = float(ev_s)
        bs = float(bs_s)
    except ValueError as err:
        raise InvalidOutputError(
            f"line {line_no}: bad evalue/bitscore {ev_s!r}/{bs_s!r}"
        ) from err
    if not (math.isfinite(ev) and math.isfinite(bs)):
        raise InvalidOutputError(
            f"line {line_no}: non-finite evalue/bitscore {ev_s!r}/{bs_s!r}"
        )
    if ev < 0.0:
        raise InvalidOutputError(f"line {line_no}: negative evalue {ev_s!r}")
    if query not in qset:
        raise InvalidOutputError(f"line {line_no}: unknown query {query!r}")
    if target not in db_ids or target not in truth:
        raise InvalidOutputError(f"line {line_no}: unknown target {target!r}")
    return query, target, ev, bs


def _score_query_block(
    query: str,
    hits: list[HitRow],
    truth: dict[str, TruthRow],
    meta: TruthMeta,
    cve: _CveTracker | None,
) -> tuple[tuple[float, float, float, float], float]:
    """Score one contiguous query block sorted by (evalue asc, bitscore desc)."""
    qrow = truth[query]
    if qrow.kind != "real":
        return ((0.0, 0.0, 0.0, 0.0), 0.0)

    # The reader validates ranking order before grouping.
    tp_fam = tp_sf = tp_fold = tp_hom = 0.0
    stopped = False
    trap_share = 0.0

    for (ev, neg_bs), group_iter in groupby(hits, key=lambda h: (h.ev, -h.bs)):
        g_fam = g_sf = g_fold = g_hom = 0
        g_fp = g_trap = 0
        bs = -neg_bs
        for hit in group_iter:
            trow = truth[hit.target]
            if _is_self(query, hit.target, qrow.accession, trow.accession):
                continue
            oc = classify_sigs(qrow.sig, trow.sig, trow.kind, meta)
            if cve is not None and (oc.is_hom_tp or oc.is_fp):
                cve.record(
                    ev=ev, bs=bs, query=query, is_hom_tp=oc.is_hom_tp, is_fp=oc.is_fp
                )
            if stopped:
                continue
            if oc.is_fp:
                g_fp += 1
                g_trap += int(oc.is_trap)
            else:
                g_fam += int(oc.is_fam_tp)
                g_sf += int(oc.is_sf_tp)
                g_fold += int(oc.is_fold_tp)
                g_hom += int(oc.is_hom_tp)
        if not stopped:
            scale = 1.0 if g_fp == 0 else 1.0 / (g_fp + 1)
            tp_fam += g_fam * scale
            tp_sf += g_sf * scale
            tp_fold += g_fold * scale
            tp_hom += g_hom * scale
            if g_fp > 0:
                trap_share = g_trap / g_fp
                stopped = True

    return ((tp_fam, tp_sf, tp_fold, tp_hom), trap_share)


def _iter_query_blocks(
    *,
    out_path: Path,
    qset: set[str],
    db_ids: set[str],
    truth: dict[str, TruthRow],
    max_hits: int,
    stream_meta: dict[str, object],
) -> Iterator[tuple[str, list[HitRow]]]:
    """Stream-validate hits.tsv and yield one contiguous query block at a time."""
    finished: set[str] = set()
    cur_query: str | None = None
    cur_hits: list[HitRow] = []
    cur_seen: set[str] = set()
    previous = None
    nonself_count = 0
    max_ev: float | None = None
    n_blocks = 0

    with out_path.open("r", encoding="utf-8") as fh:
        for line_no, raw in enumerate(fh, start=1):
            if not raw.strip():
                raise InvalidOutputError(f"line {line_no}: empty line")
            query, target, ev, bs = _parse_hit_line(raw, line_no, qset, db_ids, truth)
            max_ev = ev if max_ev is None or ev > max_ev else max_ev
            if query != cur_query:
                if query in finished:
                    raise InvalidOutputError(
                        f"line {line_no}: hits of {query!r} are not contiguous"
                    )
                if cur_query is not None:
                    n_blocks += 1
                    finished.add(cur_query)
                    yield cur_query, cur_hits
                cur_query, cur_hits, cur_seen, previous = query, [], set(), None
                nonself_count = 0
            if target in cur_seen:
                raise InvalidOutputError(
                    f"line {line_no}: duplicate hit {query} -> {target}"
                )
            cur_seen.add(target)
            if not _is_self(
                query, target, truth[query].accession, truth[target].accession
            ):
                nonself_count += 1
            if nonself_count > max_hits:
                raise InvalidOutputError(
                    f"line {line_no}: {query!r} exceeded hit budget ({max_hits})"
                )
            rank = (ev, -bs)
            if previous is not None and rank < previous:
                raise InvalidOutputError(
                    f"line {line_no}: hits out of order for {query}"
                )
            previous = rank
            cur_hits.append(HitRow(ev, bs, len(cur_hits), target))

    if cur_query is not None:
        n_blocks += 1
        yield cur_query, cur_hits
    if n_blocks == 0:
        raise InvalidOutputError("no hits written")
    stream_meta["ev_monotone"] = True
    stream_meta["max_ev"] = max_ev


def _real_family_hits(query, hits, truth):
    """Neutral recall and expected AUC1 under constructed Pfam clan negatives."""
    q = truth[query]
    neutral = 0
    cross = 0.0
    stopped = False
    for _, group in groupby(hits, key=lambda hit: (hit.ev, -hit.bs)):
        positives = negatives = 0
        for hit in group:
            t = truth[hit.target]
            if t.kind != "real" or _is_self(
                query, hit.target, q.accession, t.accession
            ):
                continue
            if not q.sig.curated_fams.isdisjoint(t.sig.curated_fams):
                positives += 1
            elif (
                not stopped
                and q.sig.sfs
                and t.sig.sfs
                and q.sig.sfs.isdisjoint(t.sig.sfs)
            ):
                # Pfam preparation substitutes a PF accession for a domain
                # without a clan. Every domain on both sides needs a CL accession.
                if all(
                    c.startswith("CL") and c[2:].isdigit()
                    for c in q.sig.sfs | t.sig.sfs
                ):
                    negatives += 1
        neutral += positives
        if not stopped:
            cross += positives / (negatives + 1)
            stopped = negatives > 0
    return neutral, cross


def _stream_and_score_hits(
    *,
    out_path: Path,
    qset: set[str],
    db_ids: set[str],
    truth: dict[str, TruthRow],
    meta: TruthMeta,
    hom_denoms: dict[str, int],
    pfam: bool,
) -> ParsedResult:
    query_tps: dict[str, tuple[float, float, float, float]] = {}
    sensitivity_tps = {}
    trap_first_fp: dict[str, float] = {}
    cve = _CveTracker(hom_denoms)
    stream_meta: dict[str, object] = {"ev_monotone": True, "max_ev": None}

    for query, hits in _iter_query_blocks(
        out_path=out_path,
        qset=qset,
        db_ids=db_ids,
        truth=truth,
        max_hits=meta.max_hits_per_query,
        stream_meta=stream_meta,
    ):
        tps, trap_share = _score_query_block(query, hits, truth, meta, cve)
        if truth[query].kind == "real":
            if pfam:
                sensitivity_tps[query] = _real_family_hits(query, hits, truth)
            else:
                retained = [
                    hit for hit in hits if truth[hit.target].kind not in FP_KINDS
                ]
                real_tps, _ = _score_query_block(query, retained, truth, meta, None)
                sensitivity_tps[query] = (real_tps[0], 0.0)
        query_tps[query] = tps
        trap_first_fp[query] = trap_share

    max_ev = stream_meta["max_ev"]
    return ParsedResult(
        query_tps=query_tps,
        sensitivity_tps=sensitivity_tps,
        trap_first_fp=trap_first_fp,
        cve=cve,
        file_evalue_monotone=bool(stream_meta["ev_monotone"]),
        max_reported_evalue=max_ev if isinstance(max_ev, float) else None,
    )


def _group_cve_deltas(
    retained: list[tuple[float, float, float, bool]],
) -> list[tuple[float, int]]:
    groups: list[tuple[float, int]] = []
    for _, group_iter in groupby(retained, key=lambda h: (h[0], h[1])):
        delta_r = 0.0
        g_fp = 0
        for _, _, w, is_fp in group_iter:
            delta_r += w
            if is_fp:
                g_fp += 1
        groups.append((delta_r, g_fp))
    return groups


def _point_at_fp(
    threshold: int,
    fp_total: int,
    g_fp: int,
    recall: float,
    delta_r: float,
) -> float | None:
    if fp_total <= threshold < fp_total + g_fp:
        return recall + ((threshold - fp_total + 1) / (g_fp + 1)) * delta_r
    return None


def _compute_cve(
    cve: _CveTracker,
) -> tuple[float | None, float | None, float | None]:
    """Compute macro-averaged CVE AUC over EPQ [0, 1] and recall at EPQ 0.01 / 1.0."""
    n_elig = cve.n_elig
    if n_elig == 0:
        return (None, None, None)

    cve.retained.sort(key=lambda h: (h[0], h[1]))
    k001 = math.floor(0.01 * n_elig)
    r_at_k001: float | None = None
    r_at_k1: float | None = None
    recall = 0.0
    fp_total = 0
    area = 0.0

    for delta_r, g_fp in _group_cve_deltas(cve.retained):
        if fp_total > n_elig:
            break
        if g_fp == 0:
            recall += delta_r
            continue
        if r_at_k001 is None:
            r_at_k001 = _point_at_fp(k001, fp_total, g_fp, recall, delta_r)
        if r_at_k1 is None:
            r_at_k1 = _point_at_fp(n_elig, fp_total, g_fp, recall, delta_r)
        if fp_total < n_elig:
            take = min(g_fp, n_elig - fp_total)
            j_sum = take * (take + 1) / 2.0
            area += (take * recall + (j_sum / (g_fp + 1)) * delta_r) / n_elig
        recall += delta_r
        fp_total += g_fp

    if fp_total < n_elig:
        area += recall * ((n_elig - fp_total) / n_elig)
    return (
        area,
        recall if r_at_k001 is None else r_at_k001,
        recall if r_at_k1 is None else r_at_k1,
    )


def _aggregate_metrics(
    *,
    budget: int,
    pfam: bool,
    queries: list[str],
    truth: dict[str, TruthRow],
    denominators: dict[str, tuple[int, int, int, int]],
    parsed: ParsedResult,
    wall_s: float | None,
) -> tuple[dict[str, object], dict[str, dict[str, float | None]]]:
    aucs: list[list[float]] = [[], [], [], []]
    real_queries = [q for q in queries if truth[q].kind == "real"]
    n_real = len(real_queries)
    per_query: dict[str, dict[str, float | None]] = {}

    for q in real_queries:
        denoms = denominators[q]
        tps = parsed.query_tps.get(q, (0.0, 0.0, 0.0, 0.0))
        per_query[q] = dict.fromkeys(LEVELS)
        for lvl, (tp_val, denom) in enumerate(zip(tps, denoms, strict=True)):
            if denom > 0:
                aucs[lvl].append(tp_val / denom)
                per_query[q][LEVELS[lvl]] = tp_val / denom

    def _mean(vals: list[float]) -> float | None:
        return sum(vals) / len(vals) if vals else None

    cve_auc, cve_001, cve_1 = _compute_cve(parsed.cve)
    fpepq_001 = parsed.cve.c001 / n_real if n_real else None
    fpepq_01 = parsed.cve.c01 / n_real if n_real else None
    fpepq_1 = parsed.cve.c1 / n_real if n_real else None
    has_traps = any(row.kind == "trap" for row in truth.values())
    trap_frac = (
        sum(parsed.trap_first_fp.get(q, 0.0) for q in real_queries) / n_real
        if has_traps and n_real
        else None
    )

    eligible = [q for q in real_queries if denominators[q][0]]
    decoy_free = _mean(
        [
            parsed.sensitivity_tps.get(q, (0, 0))[0] / denominators[q][0]
            for q in eligible
        ]
    )
    cross = _mean(
        [
            parsed.sensitivity_tps.get(q, (0, 0))[1] / denominators[q][0]
            for q in eligible
        ]
    )
    return {
        "failed": False,
        "reason": None,
        "auc1_homolog": _mean(aucs[3]),
        "auc1_family": _mean(aucs[0]),
        "oracle_ceiling_family": _mean(
            [min(denominators[q][0], budget) / denominators[q][0] for q in eligible]
        ),
        "auc1_decoy_free_family": None if pfam else decoy_free,
        "pfam_neutral_capped_recall": decoy_free if pfam else None,
        "pfam_neutral_order_independent": True if pfam else None,
        "auc1_cross_clan": cross if pfam else None,
        "auc1_superfamily": _mean(aucs[1]),
        "auc1_fold": _mean(aucs[2]),
        "cve_auc_epq1": cve_auc,
        "cve_epq001": cve_001,
        "cve_epq1": cve_1,
        "fpepq_e001": fpepq_001,
        "fpepq_e01": fpepq_01,
        "fpepq_e1": fpepq_1,
        "trap_first_fp_frac": trap_frac,
        "n_queries": len(queries),
        "n_eligible_homolog": len(aucs[3]),
        "n_eligible_family": len(aucs[0]),
        "n_eligible_superfamily": len(aucs[1]),
        "n_eligible_fold": len(aucs[2]),
        "file_evalue_monotone": parsed.file_evalue_monotone,
        "max_reported_evalue": parsed.max_reported_evalue,
        "queries_per_s": len(queries) / wall_s if wall_s else None,
    }, per_query
