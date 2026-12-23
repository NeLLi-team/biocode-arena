#!/usr/bin/env bash
# MetaGeneMark-2 (GitHub gatech-genemark/MetaGeneMark-2, commit pinned in
# build.sh, built into bin/metagenemark2/; licence CC BY-NC-SA 4.0):
# `run_mgm2.pl --format gff3`, which predicts with the genetic-code-11 and
# the genetic-code-4 models and keeps the better one per sequence.
# Usage: run.sh <genome.fna> <out.gff3> <threads>
# Runs in the caller's cwd (runner scratch); all intermediates stay there.
# Output: GFF3 with gene and CDS rows (the scorer reads the CDS rows), stop
# codon inside the coordinates. MetaGeneMark-2 is single-threaded, so
# <threads> is not used.
set -euo pipefail
genome="$1"; out="$2"
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../../../.." && pwd)"
envbin="$root/.pixi/envs/genecalling/bin"
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
[[ -x "$root/bin/metagenemark2/gmhmmp2" ]] || { echo "run build.sh first" >&2; exit 1; }
perl "$root/bin/metagenemark2/run_mgm2.pl" --seq "$genome" --out pred.gff --format gff3 --clean
mv pred.gff "$out"
