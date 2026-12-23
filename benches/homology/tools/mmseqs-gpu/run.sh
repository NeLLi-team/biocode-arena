#!/usr/bin/env bash
# MMseqs2 18.8cc5c GPU search (bioconda, pixi env homology). Release 18
# provides makepaddedseqdb (there is no makepaddeddb subcommand), so the
# target db is padded before `search --gpu 1`; convertalis emits the
# 4 contract columns.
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
if [[ -z "${CUDA_VISIBLE_DEVICES:-}" ]]; then
  echo "error: mmseqs-gpu needs a CUDA device, but CUDA_VISIBLE_DEVICES is empty or unset. Run this wrapper on a GPU class with CUDA_VISIBLE_DEVICES set to the target device uuid or index." >&2
  exit 1
fi
mmseqs createdb "$q" queryDB
mmseqs createdb "$db" targetDB
mmseqs makepaddedseqdb targetDB targetDB_gpu
mmseqs search queryDB targetDB_gpu resultDB tmp --gpu 1 --threads "$threads" \
  --max-seqs 4000 -e 10000
mmseqs convertalis queryDB targetDB_gpu resultDB raw.tsv --threads "$threads" \
  --format-output query,target,evalue,bits
LC_ALL=C sort --parallel="$threads" -t $'\t' -s -k1,1 -k3,3g -k4,4gr raw.tsv \
  | awk -F'\t' '!seen[$1"\t"$2]++ && count[$1]++ < 4000' > "$out"
