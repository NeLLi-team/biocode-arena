#!/usr/bin/env bash
# Pyrodigal-gv 0.3.2 (bioconda, pixi env genecalling): `pyrodigal-gv -p meta`,
# Pyrodigal's metagenomic mode with ten extra models for giant viruses and
# phages that use an alternative genetic code (the geNomad models).
# Usage: run.sh <genome.fna> <out.gff3> <threads>
# Runs in the caller's cwd (runner scratch); all intermediates stay there.
# Output: GFF3, one CDS row per gene, stop codon inside the coordinates.
set -euo pipefail
genome="$1"; out="$2"; threads="$3"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/genecalling/bin"
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
pyrodigal-gv -i "$genome" -p meta -f gff -o pred.gff -j "$threads"
mv pred.gff "$out"
