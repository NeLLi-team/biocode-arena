#!/usr/bin/env bash
# MEGAHIT 1.2.9 (bioconda, pixi env assembly), default preset (MEGAHIT is
# a metagenome assembler by default). Sensitivities use --presets meta-sensitive
# or --presets meta-large.
# Usage: run.sh <manifest.tsv> <out.fa> <threads>
# Manifest: TSV, header sample/tech/files; files is a comma list relative
# to the manifest's directory (illumina: R1,R2). Track short: illumina.
# Runs in the caller's cwd (runner scratch); all intermediates stay there.
set -euo pipefail
manifest="$1"; out="$2"; threads="$3"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/assembly/bin"
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
mdir="$(cd "$(dirname "$manifest")" && pwd)"
mapfile -t rows < <(awk -F'\t' 'NR>1 && NF>=3' "$manifest")
(( ${#rows[@]} == 1 )) || { echo "megahit wrapper: expected exactly one manifest sample row, got ${#rows[@]}" >&2; exit 1; }
IFS=$'\t' read -r sample tech files <<< "${rows[0]}"
[[ "$tech" == "illumina" ]] || { echo "megahit wrapper: track short (illumina), refusing tech=$tech" >&2; exit 1; }
[[ $files =~ ^[^,]+,[^,]+$ ]] || { echo "expected exactly two mate paths" >&2; exit 1; }
IFS=',' read -r r1 r2 <<< "$files"
rm -rf asm
limit=$(bash "$root/nbb/wrappers/memory-bytes.sh")
memory=()
if (( limit > 0 )); then
  budget=$((limit - limit / 10))
  (( budget > 1 )) || { echo "memory cap too small for MEGAHIT" >&2; exit 1; }
  memory=(-m "$budget")
else
  echo "no finite memory cap; using MEGAHIT default" >&2
fi
megahit "${memory[@]}" -1 "$mdir/$r1" -2 "$mdir/$r2" -t "$threads" -o asm
cp asm/final.contigs.fa "$out"
