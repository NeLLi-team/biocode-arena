#!/usr/bin/env bash
# Fixed search seed and models for the rapid score series only.
set -euo pipefail
msa="$1"; out="$2"; threads="$3"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
type=$(awk -f "$root/nbb/wrappers/alphabet.awk" "$msa")
model=GTR+G4; [[ "$type" == aa ]] && model=LG+G4
bin="$root/.pixi/envs/phylo/bin/iqtree3"; [[ -x "$bin" ]] || bin=iqtree3
"$bin" -s "$msa" -m "$model" -T "$threads" -seed 1729 --prefix "$out.work" -redo -quiet -fast
cp "$out.work.treefile" "$out"
