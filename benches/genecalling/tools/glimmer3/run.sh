#!/usr/bin/env bash
# Glimmer 3.02 (bioconda package glimmer, pixi env genecalling), the
# g3-from-scratch.csh pipeline: long-orfs finds a training set, extract and
# build-icm train the interpolated context model, glimmer3 predicts with
# -o50 -g110 -t30. All steps use -l (linear sequences), because the input may
# be contigs; genes across the origin of a circular genome are not scored.
# Usage: run.sh <genome.fna> <out.gff3> <threads>
# Runs in the caller's cwd (runner scratch); all intermediates stay there.
# Glimmer3 is single-threaded, so <threads> is not used. Its coordinates
# already include the stop codon; the awk below only converts the
# `.predict` rows (start, end, frame) to GFF3 CDS rows.
set -euo pipefail
genome="$1"; out="$2"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/genecalling/bin"
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
long-orfs -n -t 1.15 -l "$genome" g.longorfs
extract -t "$genome" g.longorfs > g.train
build-icm -r g.icm < g.train
glimmer3 -l -o50 -g110 -t30 "$genome" g.icm g
awk 'BEGIN { OFS = "\t" }
  /^>/ { seq = substr($1, 2); next }
  NF >= 5 {
    strand = ($4 ~ /^-/) ? "-" : "+"
    left = ($2 < $3) ? $2 : $3
    right = ($2 < $3) ? $3 : $2
    print seq, "Glimmer3", "CDS", left, right, $5, strand, 0, "ID=" $1
  }' g.predict > pred.gff
mv pred.gff "$out"
