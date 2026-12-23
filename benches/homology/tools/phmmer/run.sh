#!/usr/bin/env bash
# HMMER 3.4 phmmer (single-pass profile HMM search, full-sequence E-value & score).
# Note: uses HMMER default F1/F2/F3 acceleration filters (P <= 1e-5 Forward threshold).
# Usage: run.sh <queries.faa> <db.faa> <out.tsv> <threads>
# Output: query, target, evalue, bitscore (TSV); contiguous per-query blocks,
# sorted by evalue asc then bitscore desc, deduplicated, <=4000 hits/query.
set -euo pipefail
q="$1"; db="$2"; out="$3"; threads="$4"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
# The binning-cpu environment is the one named in the version stamp.
hmmer_bin="$root/.pixi/envs/binning-cpu/bin/phmmer"
if [[ ! -x "$hmmer_bin" ]]; then
  echo "phmmer needs the binning-cpu environment: $hmmer_bin is missing" >&2
  exit 1
fi
# HMMER uses 1 master thread + --cpu worker threads; cap workers at threads-1.
workers=$(( threads > 1 ? threads - 1 : 0 ))
"$hmmer_bin" --cpu "$workers" -E 10000 --noali --tblout raw.tbl -o /dev/null "$q" "$db"
awk '!/^#/ && NF >= 6 {print $3"\t"$1"\t"$5"\t"$6}' raw.tbl \
  | LC_ALL=C sort --parallel="$threads" -t $'\t' -s -k1,1 -k3,3g -k4,4gr \
  | awk -F'\t' '!seen[$1"\t"$2]++' \
  | awk -F'\t' 'c[$1]++ < 4000' > "$out"
