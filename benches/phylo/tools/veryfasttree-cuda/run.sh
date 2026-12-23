#!/usr/bin/env bash
# VeryFastTree 4.0.5, experimental CUDA backend. Invocation from
# phylogeny-bench workflow/06_run_baselines.sh; model flags unchanged for
# comparability. Wraps the source-built binary bin/VeryFastTree-cuda,
# which workflow/00_build_tools.sh <cuda_arch> builds and git does not track.
# Usage: run.sh <msa.fasta> <out.nwk> <threads>
set -euo pipefail
msa="$1"; out="$2"; threads="$3"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
bin="$root/bin/VeryFastTree-cuda"
cuda_env="$root/.pixi/envs/phylo-cuda"
export LD_LIBRARY_PATH="$cuda_env/targets/x86_64-linux/lib:$cuda_env/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
if [[ ! -x "$bin" ]]; then
  echo "error: $bin not found. Build it first: bash benches/phylo/workflow/00_build_tools.sh <cuda_arch> (for example, 120 for Blackwell sm_120; the binary is not tracked in git)." >&2
  exit 1
fi
type=$(awk -f "$root/nbb/wrappers/alphabet.awk" "$msa")
if [[ $type == aa ]]; then model=(-lg -gamma); else model=(-nt -gtr -gamma); fi
"$bin" "${model[@]}" -threads "$threads" -ext CUDA -double-precision "$msa" > "$out"
