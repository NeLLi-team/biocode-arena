#!/usr/bin/env bash
# LAST 1654 sensitive protein search (-D 0.01 relaxed expectation, -m 100 seed multiplicity).
# Usage: run.sh <queries.faa> <db.faa> <out.tsv> <threads>
# Note: omits -E because LAST prioritizes -E (EG2) ahead of -D when both are set.
# Output: query, target, evalue, bitscore (TSV); contiguous per-query blocks,
# sorted by evalue asc then bitscore desc, deduplicated, <=4000 hits/query.
set -euo pipefail
q="$1"; db="$2"; out="$3"; threads="$4"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/homology/bin"
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
lastdb -p -P "$threads" db "$db"
lastal -P "$threads" -f BlastTab+ -D 0.01 -m 100 db "$q" \
  | LC_ALL=C awk '
    /^# lambda=/ {lambda=substr($2,8); k=substr($3,3); next}
    !/^#/ {
      if (NF != 15 || lambda <= 0 || k <= 0 || $15 !~ /^[0-9]+$/) exit 1
      bits=(lambda*$15-log(k))/log(2)
      printf "%s\t%s\t%s\t%.17g\n", $1, $2, $11, bits
    }' > raw.tsv
LC_ALL=C sort --parallel="$threads" -t $'\t' -s -k1,1 -k3,3g -k4,4gr raw.tsv \
  | awk -F'\t' '!seen[$1"\t"$2]++ && count[$1]++ < 4000' > "$out"
