#!/usr/bin/env bash
# pyhmmer 0.12.3 phmmer (HMMER 3.4 single-pass search through the Python bindings,
# full-sequence E-value & score, default F1/F2/F3 acceleration filters).
# Usage: run.sh <queries.faa> <db.faa> <out.tsv> <threads>
# Output: query, target, evalue, bitscore (TSV); contiguous per-query blocks,
# sorted by evalue asc then bitscore desc, one row per target, <=4000 hits/query.
set -euo pipefail
q="$1"; db="$2"; out="$3"; threads="$4"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
py_bin="$root/.pixi/envs/binning-cpu/bin/python"
if [[ ! -x "$py_bin" ]]; then
  echo "pyhmmer needs the binning-cpu environment: $py_bin is missing" >&2
  exit 1
fi
echo "pyhmmer interpreter: $py_bin" >&2
"$py_bin" -I - "$q" "$db" "$out" "$threads" <<'PY'
import sys

from pyhmmer import easel, hmmer

q_path, db_path, out_path, threads = sys.argv[1:5]
alphabet = easel.Alphabet.amino()
with easel.SequenceFile(q_path, digital=True, alphabet=alphabet) as fh:
    queries = fh.read_block()
with easel.SequenceFile(db_path, digital=True, alphabet=alphabet) as fh:
    targets = fh.read_block()


def _name(value: str | bytes) -> str:
    return value.decode() if isinstance(value, bytes) else value


with open(out_path, "w", encoding="utf-8") as out:
    for top in hmmer.phmmer(queries, targets, cpus=int(threads), E=10000.0):
        qname = _name(top.query.name)
        rows = sorted(
            ((hit.evalue, -hit.score, _name(hit.name)) for hit in top if hit.reported),
        )
        seen = set()
        for evalue, neg_score, tname in rows:
            if tname in seen:
                continue
            seen.add(tname)
            out.write(f"{qname}\t{tname}\t{evalue:.17g}\t{-neg_score:.9g}\n")
            if len(seen) == 4000:
                break
PY
