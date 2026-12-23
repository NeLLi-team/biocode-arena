#!/usr/bin/env bash
# Usage: run.sh <genome.fna> <out.gff3> <threads>
# Runs in the caller's cwd (runner scratch); all intermediates stay there.
# Output: GFF3 (fgs.gff), one CDS row per gene, stop codon inside the
# coordinates.
set -euo pipefail
genome="$1"; out="$2"; threads="$3"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/genecalling/bin"
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
# The runner sets the public task. Only unlabelled inputs use FASTA geometry.
mode=${NBB_GENECALLING_MODE:-}
if [[ -z "$mode" ]]; then
  geometry=$(awk -f "$root/nbb/wrappers/fasta-geometry.awk" "$genome")
  read -r n_sequences total_bp <<< "$geometry"
  mode=meta
  (( n_sequences == 1 && total_bp >= 100000 )) && mode=single
fi
complete=0
[[ "$mode" == single ]] && complete=1
rm -f fgs.gff
"$(command -v FragGeneScan)" -s "$genome" -o fgs -w "$complete" -t complete -p "$threads"
[[ -s fgs.gff ]] && grep -qm1 '^##gff-version 3$' fgs.gff || { echo "FragGeneScan produced no GFF" >&2; exit 1; }
mv fgs.gff "$out"
