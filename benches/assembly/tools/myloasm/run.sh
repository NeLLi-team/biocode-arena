#!/usr/bin/env bash
# myloasm 0.6.0 (bioconda, pixi env assembly), default nano-r10 mode for
# ont, --hifi for hifi.
# Usage: run.sh <manifest.tsv> <out.fa> <threads>
# Manifest: TSV, header sample/tech/files; files is a comma list relative
# to the manifest's directory. Track long: ont or hifi.
# Runs in the caller's cwd (runner scratch); all intermediates stay there.
set -euo pipefail
manifest="$1"; out="$2"; threads="$3"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/assembly/bin"
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
mdir="$(cd "$(dirname "$manifest")" && pwd)"
mapfile -t rows < <(awk -F'\t' 'NR>1 && NF>=3' "$manifest")
(( ${#rows[@]} == 1 )) || { echo "myloasm wrapper: expected exactly one manifest sample row, got ${#rows[@]}" >&2; exit 1; }
IFS=$'\t' read -r sample tech files <<< "${rows[0]}"
extra=()
case "$tech" in
  ont)  ;;
  hifi) extra=(--hifi) ;;
  *) echo "myloasm wrapper: track long (ont|hifi), refusing tech=$tech" >&2; exit 1 ;;
esac
IFS=',' read -ra fq <<< "$files"
reads=(); for f in "${fq[@]}"; do reads+=("$mdir/$f"); done
rm -rf asm
myloasm "${reads[@]}" -o asm -t "$threads" "${extra[@]}"
cp asm/assembly_primary.fa "$out"
