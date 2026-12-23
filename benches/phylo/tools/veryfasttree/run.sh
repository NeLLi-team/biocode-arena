#!/usr/bin/env bash
# VeryFastTree 4.0.5, AVX2, double precision. Invocation from
# phylogeny-bench workflow/06_run_baselines.sh; model flags unchanged for
# comparability.
# Usage: run.sh <msa.fasta> <out.nwk> <threads>
set -euo pipefail
msa="$1"; out="$2"; threads="$3"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
env="$root/.pixi/envs/phylo"
type=$(awk -f "$root/nbb/wrappers/alphabet.awk" "$msa")
if [[ $type == aa ]]; then model=(-lg -gamma); else model=(-nt -gtr -gamma); fi
bin="$env/bin/VeryFastTree"; [[ -x "$bin" ]] || bin=VeryFastTree
"$bin" "${model[@]}" -threads "$threads" -ext AVX2 -double-precision "$msa" > "$out"
