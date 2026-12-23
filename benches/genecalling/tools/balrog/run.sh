#!/usr/bin/env bash
# Balrog 0.5.1 (bioconda, pixi env genecalling-balrog, which also holds
# PyTorch and MMseqs2): `balrog -i genome -o pred.gff`, a gene finder with a
# universal temporal-convolutional protein model. The default settings, table
# 11 and the MMseqs2 false-positive filter, apply.
# Usage: run.sh <genome.fna> <out.gff3> <threads>
# Runs in the caller's cwd (runner scratch); all intermediates stay there.
# Balrog loads its model through torch.hub from GitHub
# Markusjsommer/balrog_models; build.sh fetches that repository at a pinned
# commit, and this script puts the copy where torch.hub looks first (the
# cwd), but torch.hub still contacts github.com to name the default branch,
# so the run needs network access. Balrog takes its thread count from
# OMP_NUM_THREADS, which the harness sets from <threads>.
# Output: GFF3, one CDS row per gene, stop codon inside the coordinates.
set -euo pipefail
genome="$1"; out="$2"
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../../../.." && pwd)"
envbin="$root/.pixi/envs/genecalling-balrog/bin"
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
models="$root/bin/balrog/Markusjsommer_balrog_models_main"
[[ -d "$models" ]] || { echo "run build.sh first" >&2; exit 1; }
cp -r "$models" .
echo Markusjsommer_balrog_models > trusted_list
balrog -i "$genome" -o pred.gff --temp . --verbose=false
mv pred.gff "$out"
