#!/usr/bin/env bash
# NCBI BLAST+ 2.17.0 blastp (bioconda, pixi env homology).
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
makeblastdb -in "$db" -dbtype prot -out db
blastp -query "$q" -db db -out raw.tsv \
  -outfmt "6 qseqid sseqid evalue bitscore" \
  -max_target_seqs 4000 -evalue 10000 -num_threads "$threads"
LC_ALL=C sort --parallel="$threads" -t $'\t' -s -k1,1 -k3,3g -k4,4gr raw.tsv \
  | awk -F'\t' '!seen[$1"\t"$2]++ && count[$1]++ < 4000' > "$out"
