#!/usr/bin/env bash
# Clustal Omega 1.2.4 defaults (bioconda, pixi env msa).
# Usage: run.sh <in.fasta> <out.afa> <threads>
# Runs in the caller's cwd (runner scratch); all intermediates stay there.
# Output: aligned FASTA with every input sequence and unchanged ungapped
# residues; default mBed guide trees and HMM iteration 0, the settings
# the Clustal Omega paper benchmarks.
set -euo pipefail
in="$1"; out="$2"; threads="$3"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/msa/bin"
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
clustalo -i "$in" -o aln.afa --outfmt=fa --threads="$threads" --force
mv aln.afa "$out"
