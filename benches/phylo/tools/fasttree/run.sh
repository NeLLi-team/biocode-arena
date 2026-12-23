#!/usr/bin/env bash
# FastTree 2.2.0, -march=native build (bin/FastTreeMP-native, from
# workflow/00_build_tools.sh native). Invocation from phylogeny-bench
# workflow/06_run_baselines.sh; model flags unchanged for comparability.
# Usage: run.sh <msa.fasta> <out.nwk> <threads>
set -euo pipefail
msa="$1"; out="$2"; threads="$3"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
env="$root/.pixi/envs/phylo"
type=$(awk -f "$root/nbb/wrappers/alphabet.awk" "$msa")
if [[ $type == aa ]]; then model=(-lg -gamma); else model=(-nt -gtr -gamma); fi
isa=native
bin="$root/bin/FastTreeMP-native"
if [[ -n "${SLURM_JOB_ID:-}" ]]; then
  isa=portable
  bin="$root/bin/FastTreeMP-portable"
fi
if [[ ! -x "$bin" ]]; then
  bin="$env/bin/FastTreeMP"; [[ -x "$bin" ]] || bin=FastTreeMP
  isa=portable
fi
printf 'FastTree binary=%s isa=%s\n' "$(command -v "$bin")" "$isa" >&2
export OMP_NUM_THREADS="$threads"
"$bin" "${model[@]}" "$msa" > "$out"
