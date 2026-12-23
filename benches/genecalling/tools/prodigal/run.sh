#!/usr/bin/env bash
# Usage: run.sh <genome.fna> <out.gff3> <threads>
# Runs in the caller's cwd (runner scratch); all intermediates stay there.
# Output: GFF3, one CDS row per gene, stop codon inside the coordinates.
# Prodigal is single-threaded, so <threads> is not used.
set -euo pipefail
genome="$1"; out="$2"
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
prodigal -i "$genome" -p "$mode" -f gff -o pred.gff -q
mv pred.gff "$out"
