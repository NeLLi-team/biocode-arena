#!/usr/bin/env bash
# RAxML-NG 2.0.2 with --fast. Invocation from phylogeny-bench
# workflow/06_run_baselines.sh; model flags unchanged for comparability.
# --force perf_threads: under taskset the threads sit on distinct physical
# cores, but RAxML-NG's oversubscription guard aborted the 10k run anyway.
# Usage: run.sh <msa.fasta> <out.nwk> <threads>
set -euo pipefail
msa="$1"; out="$2"; threads="$3"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
env="$root/.pixi/envs/phylo"
type=$(awk -f "$root/nbb/wrappers/alphabet.awk" "$msa")
model=GTR+G; [[ $type == aa ]] && model=LG+G
bin="$env/bin/raxml-ng"; [[ -x "$bin" ]] || bin=raxml-ng
"$bin" --msa "$msa" --model "$model" --threads "$threads" --fast --prefix "$out.work" --seed 1 --redo --force perf_threads
cp "$out.work.raxml.bestTree" "$out"
