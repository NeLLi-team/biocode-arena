#!/usr/bin/env bash
# MMseqs2 18.8cc5c iterative profile search (3 iterations, -s 7.5, --e-profile 0.001).
# Note: native MMseqs2 iterative search merges results across rounds (blastpgp.sh).
# Usage: run.sh <queries.faa> <db.faa> <out.tsv> <threads>
# Output: query, target, evalue, bitscore (TSV); contiguous per-query blocks,
# sorted by evalue asc then bitscore desc, deduplicated, <=4000 hits/query.
set -euo pipefail
q="$1"; db="$2"; out="$3"; threads="$4"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/homology/bin"
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
mmseqs easy-search "$q" "$db" raw.tsv tmp \
  -s 7.5 --num-iterations 3 --e-profile 0.001 \
  --max-seqs 4000 -e 10000 --threads "$threads" \
  --format-output query,target,evalue,bits
LC_ALL=C sort --parallel="$threads" -t $'\t' -s -k1,1 -k3,3g -k4,4gr raw.tsv \
  | awk -F'\t' '!seen[$1"\t"$2]++' \
  | awk -F'\t' 'c[$1]++ < 4000' > "$out"
