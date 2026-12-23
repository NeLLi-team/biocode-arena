#!/usr/bin/env bash
# Kalign 3.6.0 defaults (conda-forge kalign3, pixi env msa).
# Usage: run.sh <in.fasta> <out.afa> <threads>
# Runs in the caller's cwd (runner scratch); all intermediates stay there.
# Output: aligned FASTA with every input sequence and unchanged ungapped
# residues; default mode (single run with consistency anchors), the
# setting the Kalign 3 paper benchmarks.
set -euo pipefail
in="$1"; out="$2"; threads="$3"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/msa/bin"
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
kalign -i "$in" -o aln.afa --format fasta -n "$threads"
mv aln.afa "$out"
