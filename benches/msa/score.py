"""MSA scorer: qscore-style TC and SP over a collection of family items.

out_path is the DIRECTORY holding one <family>/out.afa per item (the
runner's collection contract); dataset_dir holds <family>/in.fasta and
private_dir holds <family>/ref.fasta, the BAliBASE-style reference in
uniform FASTA where UPPERCASE letters mark core columns and lowercase
letters mark unscored regions.

Semantics are a python port of the FastQ routine of qscore
(rcedgar/qscore, drive5.com/qscore/qscore_src.tar.gz, mirrored in
data/raw/downloads/) under its canonical flags -seqdiffwarn
-ignoremissingseqs -ignoretestcase -truncname: sequence names truncate at
the first whitespace or comma, the whole test alignment is uppercased,
scoring restricts to the reference's sequence subset (extra test
sequences are ignored), and gaps are the qscore set - ~ . + #.  Per
reference column, each reference residue is mapped to the test column
holding the same residue (a per-sequence scan pointer, O(cols)); only
UPPERCASE reference residues score.  SP (Q) = reference residue pairs
that share one test column / reference residue pairs in core columns; TC
= reference core columns (2 or more uppercase residues) whose residues
all share one test column / all such columns.  A family with no core
pair scores 0, as in qscore.  Dataset metrics: tc and sp are means over
families, n_families the item count, cols_ref the summed TC denominators.

Where qscore -seqdiffwarn only warns, this bench is strict: a missing
out.afa for any item, a sequence set differing from in.fasta, changed
ungapped residues (case-insensitive; tools may re-case), or an
unparsable or ragged alignment gives that family zero in the collection mean.  A broken reference or in.fasta
(missing file, ragged rows, a mixed-case core column, residues
disagreeing with in.fasta) raises: that is a harness bug, never the
tool's.
"""

from collections import Counter
from pathlib import Path

GAPS = frozenset("-~.+#")


def _read_afa(path: Path) -> list:
    """[(id, row), ...] in file order; id truncates at the first whitespace
    or comma (qscore -truncname).  Raises ValueError on no sequences, text
    before the first header, an empty id or a duplicate id."""
    order = []
    seen = set()
    parts = None
    for n, line in enumerate(path.read_text().splitlines(), start=1):
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            ident = line[1:].replace(",", " ").split()
            if not ident:
                raise ValueError(f"{path.name} line {n}: empty sequence name")
            if ident[0] in seen:
                raise ValueError(f"{path.name} line {n}: duplicate sequence "
                                 f"{ident[0]!r}")
            seen.add(ident[0])
            parts = []
            order.append((ident[0], parts))
        elif parts is None:
            raise ValueError(f"{path.name} line {n}: sequence data before "
                             "the first '>' header")
        else:
            parts.append(line)
    if not order:
        raise ValueError(f"{path.name}: no sequences")
    return [(ident, "".join(parts)) for ident, parts in order]


def _ungapped(row: str) -> str:
    return "".join(c for c in row if c not in GAPS).upper()


def _family_q_tc(test_rows: dict, ref: list, fam: str) -> tuple:
    """(correct_pairs, ref_pairs, correct_cols, ref_cols, predicted_pairs) for one family;
    test_rows maps id -> uppercased aligned row, ref is the reference in
    file order.  Raises ValueError when the reference disagrees with the
    test residues (the test already matched in.fasta, so the reference is
    to blame)."""
    rows = []
    for rid, rrow in ref:
        if rid not in test_rows:
            raise ValueError(f"{fam}: reference sequence {rid!r} absent from "
                             "in.fasta/out.afa")
        rows.append((rrow, test_rows[rid]))
    width = len(ref[0][1])
    if any(len(rrow) != width for rrow, _ in rows):
        raise ValueError(f"{fam}: ragged reference alignment")
    predicted_counts = Counter()
    ptr = [0] * len(rows)
    correct_pairs = ref_pairs = correct_cols = ref_cols = 0
    for c in range(width):
        cols = []
        has_lower = False
        for i, (rrow, trow) in enumerate(rows):
            cref = rrow[c]
            if cref in GAPS:
                continue
            p = ptr[i]
            try:
                while trow[p] in GAPS:
                    p += 1
            except IndexError:
                raise ValueError(f"{fam}: reference row {ref[i][0]!r} has "
                                 "more residues than the test row")
            if cref.upper() != trow[p]:
                raise ValueError(f"{fam}: reference residue {cref!r} of "
                                 f"{ref[i][0]!r} at column {c} disagrees "
                                 f"with the test residue {trow[p]!r}")
            ptr[i] = p + 1
            if cref.isupper():
                cols.append(p)  # test column of this core residue
            else:
                has_lower = True
        if cols and has_lower:
            raise ValueError(f"{fam}: reference column {c} mixes upper- and "
                             "lower-case letters")
        n = len(cols)
        ref_pairs += n * (n - 1) // 2
        predicted_counts.update(cols)
        counts = Counter(cols)
        correct_pairs += sum(k * (k - 1) // 2 for k in counts.values())
        if n > 1:
            ref_cols += 1
            if len(counts) == 1:
                correct_cols += 1
    pred_pairs = sum(k * (k - 1) // 2 for k in predicted_counts.values())
    return correct_pairs, ref_pairs, correct_cols, ref_cols, pred_pairs


class InvalidOutputError(ValueError):
    """A submitted family alignment violates the input sequence contract."""


def _prediction(path, inputs):
    if not path.is_file():
        raise InvalidOutputError("no out.afa written")
    try:
        rows = dict(_read_afa(path))
    except ValueError as error:
        raise InvalidOutputError(str(error)) from error
    if len({len(row) for row in rows.values()}) != 1:
        raise InvalidOutputError("out.afa rows differ in length")
    if rows.keys() != inputs.keys():
        raise InvalidOutputError("sequence set differs from in.fasta")
    for ident, row in rows.items():
        if _ungapped(row) != inputs[ident]:
            raise InvalidOutputError(
                f"ungapped residues of {ident!r} differ from in.fasta"
            )
    return {ident: row.upper() for ident, row in rows.items()}


def score_run(dataset_dir, out_path, private_dir, wall_s):
    """Average all family scores, assigning zero to each invalid alignment."""
    families = sorted(d for d in Path(dataset_dir).iterdir() if d.is_dir())
    if not families:
        raise ValueError(f"{dataset_dir}: no item subdirectories")
    per_family = {}
    for directory in families:
        fam = directory.name
        inputs = {k: _ungapped(v) for k, v in _read_afa(directory / "in.fasta")}
        ref = _read_afa(Path(private_dir) / fam / "ref.fasta")
        for name, row in ref:
            if _ungapped(row) != inputs.get(name):
                raise ValueError(f"{fam}: reference row {name} disagrees with in.fasta")
        reason = None
        try:
            rows = _prediction(Path(out_path) / fam / "out.afa", inputs)
        except InvalidOutputError as error:
            reason = f"item {fam}: {error}"
            rows = {name: row.upper() for name, row in ref}
        cp, rp, cc, rc, pp = _family_q_tc(rows, ref, fam)
        if reason:
            cp = cc = pp = 0
        per_family[fam] = {
            "tc": cc / rc if rc else 0.0,
            "sp": cp / rp if rp else 0.0,
            "reverse_sp": cp / pp if pp else 0.0,
            "cols_ref": rc,
            "ref_pairs": rp,
            "predicted_pairs": pp,
            "failed": bool(reason),
            "reason": reason,
        }
    n = len(families)
    reasons = [m["reason"] for m in per_family.values() if m["failed"]]
    return {
        "failed": len(reasons) == n,
        "reason": "; ".join(reasons) or None,
        "expected": n,
        "evaluated": n,
        "quality_fixed_denominator": 1,
        "failed_cases": len(reasons),
        "n_families": n,
        "per_family": per_family,
        "cols_ref": sum(m["cols_ref"] for m in per_family.values()),
        **{
            key: sum(m[key] for m in per_family.values()) / n
            for key in ("tc", "sp", "reverse_sp")
        },
    }
