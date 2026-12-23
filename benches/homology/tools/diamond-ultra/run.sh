#!/usr/bin/env bash
# DIAMOND 2.2.5 blastp, --ultra-sensitive preset (bioconda, pixi env homology).
# Usage: run.sh <queries.faa> <db.faa> <out.tsv> <threads>
# Runs in the caller's cwd (runner scratch); all intermediates stay there.
# Output: query_id, target_id, evalue, bitscore (TSV); per-query blocks
# contiguous, stable-sorted by E-value then descending bit score; <=4000 hits/query,
# no e-value cutoff.
set -euo pipefail
q="$1"; db="$2"; out="$3"; threads="$4"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/homology/bin"
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
diamond makedb --in "$db" -d db --threads "$threads"
diamond blastp --ultra-sensitive -q "$q" -d db -o raw.tsv --threads "$threads" \
  -k 4000 -e 10000 -f 6 qseqid sseqid evalue bitscore
LC_ALL=C sort --parallel="$threads" -t $'\t' -s -k1,1 -k3,3g -k4,4gr raw.tsv \
  | awk -F'\t' '!seen[$1"\t"$2]++ && count[$1]++ < 4000' > "$out"
