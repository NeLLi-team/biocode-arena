#!/usr/bin/env bash
# PHANOTATE 1.6.7 (PyPI, pixi env genecalling): `phanotate.py -f gff`, the
# phage gene caller that finds the best-scoring path of genes over all six
# frames. It is single-threaded and its run time grows faster than linearly
# with genome size.
# Usage: run.sh <genome.fna> <out.gff3> <threads>
# Runs in the caller's cwd (runner scratch); all intermediates stay there.
# Output: GFF3, one CDS row per gene, stop codon inside the coordinates.
# <threads> is not used.
set -euo pipefail
genome="$1"; out="$2"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/genecalling/bin"
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
phanotate.py -f gff -o pred.gff "$genome"
mv pred.gff "$out"
