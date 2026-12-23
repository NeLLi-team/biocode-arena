#!/usr/bin/env bash
# LAST 1654 default protein search (bioconda, pixi env homology).
# Usage: run.sh <queries.faa> <db.faa> <out.tsv> <threads>
# Runs in the caller's cwd (runner scratch); all intermediates stay there.
# Output: query_id, target_id, evalue, bitscore (TSV); per-query blocks
# contiguous, stable-sorted by ascending E-value then descending bit score; <=4000 hits/query,
# no e-value cutoff.
set -euo pipefail
q="$1"; db="$2"; out="$3"; threads="$4"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/homology/bin"
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
lastdb -p -P "$threads" lastidx "$db"
lastal -P "$threads" -f BlastTab+ lastidx "$q" \
  | LC_ALL=C awk '
    /^# lambda=/ {lambda=substr($2,8); k=substr($3,3); next}
    !/^#/ {
      if (NF != 15 || lambda <= 0 || k <= 0 || $15 !~ /^[0-9]+$/) exit 1
      bits=(lambda*$15-log(k))/log(2)
      printf "%s\t%s\t%s\t%.17g\n", $1, $2, $11, bits
    }' > raw.tsv
LC_ALL=C sort --parallel="$threads" -t $'\t' -s -k1,1 -k3,3g -k4,4gr raw.tsv \
  | awk -F'\t' '!seen[$1"\t"$2]++ && count[$1]++ < 4000' > "$out"
