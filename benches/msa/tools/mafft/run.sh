#!/usr/bin/env bash
# MAFFT 7.526 --auto --anysymbol (conda-forge, pixi env msa).
# Usage: run.sh <in.fasta> <out.afa> <threads>
# Runs in the caller's cwd (runner scratch); all intermediates stay there.
# Output: aligned FASTA with every input sequence and unchanged ungapped
# residues; --auto picks the mode the MAFFT papers benchmark at this
# family size (L-INS-i/FFT-NS-i/FFT-NS-2 by size). --anysymbol preserves
# unusual amino acids such as U; MAFFT scores them as unknown residues.
set -euo pipefail
in="$1"; out="$2"; threads="$3"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/msa/bin"
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
mafft --auto --anysymbol --thread "$threads" "$in" > aln.afa
mv aln.afa "$out"
