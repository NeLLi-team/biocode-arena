#!/usr/bin/env bash
# MUSCLE 5.3 -align, the PPP algorithm (bioconda, pixi env msa).
# Usage: run.sh <in.fasta> <out.afa> <threads>
# Runs in the caller's cwd (runner scratch); all intermediates stay there.
# Output: aligned FASTA with every input sequence and unchanged ungapped
# residues; -align is the mode the MUSCLE5 paper benchmarks at BAliBASE
# size (-super5 is for large inputs only).
set -euo pipefail
in="$1"; out="$2"; threads="$3"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/msa/bin"
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
count=$(awk '/^>/ {n++} END {print n+0}' "$in")
mode=-align
(( count > 100 )) && mode=-super5
muscle "$mode" "$in" -output aln.afa -threads "$threads"
mv aln.afa "$out"
