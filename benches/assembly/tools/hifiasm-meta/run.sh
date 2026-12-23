#!/usr/bin/env bash
# hifiasm-meta hamtv0.3.5 (bioconda, pixi env assembly). HiFi ONLY: it
# has no ONT mode, so this wrapper fails loudly on any other tech
# instead of guessing (the runner still enters it for the whole long
# track; an ont dataset then records a loud failure, by design).
# Usage: run.sh <manifest.tsv> <out.fa> <threads>
# Manifest: TSV, header sample/tech/files; files is a comma list relative
# to the manifest's directory.
# Runs in the caller's cwd (runner scratch); all intermediates stay there.
set -euo pipefail
manifest="$1"; out="$2"; threads="$3"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/assembly/bin"
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
mdir="$(cd "$(dirname "$manifest")" && pwd)"
mapfile -t rows < <(awk -F'\t' 'NR>1 && NF>=3' "$manifest")
(( ${#rows[@]} == 1 )) || { echo "hifiasm-meta wrapper: expected exactly one manifest sample row, got ${#rows[@]}" >&2; exit 1; }
IFS=$'\t' read -r sample tech files <<< "${rows[0]}"
[[ "$tech" == "hifi" ]] || { echo "hifiasm-meta wrapper: hifiasm_meta is HiFi-only, refusing tech=$tech" >&2; exit 1; }
IFS=',' read -ra fq <<< "$files"
reads=(); for f in "${fq[@]}"; do reads+=("$mdir/$f"); done
hifiasm_meta -t "$threads" -o asm "${reads[@]}"
awk '$1=="S"{print ">"$2; print $3}' asm.p_ctg.gfa > "$out"
