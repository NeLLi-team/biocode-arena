#!/usr/bin/env bash
# Pyrodigal 3.7.1 (bioconda, pixi env genecalling): `pyrodigal -p meta`, the
# mode for metagenomic contigs: 50 precomputed gene models, the best one
# chosen per sequence (it also finds genetic code 4 on its own).
# Usage: run.sh <genome.fna> <out.gff3> <threads>
# Runs in the caller's cwd (runner scratch); all intermediates stay there.
# Output: GFF3, one CDS row per gene, stop codon inside the coordinates.
set -euo pipefail
genome="$1"; out="$2"; threads="$3"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/genecalling/bin"
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
pyrodigal -i "$genome" -p meta -f gff -o pred.gff -j "$threads"
mv pred.gff "$out"
