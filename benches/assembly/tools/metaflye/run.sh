#!/usr/bin/env bash
# metaFlye = Flye 2.9.6 --meta (bioconda, pixi env assembly), --nano-hq
# for ont R10.4+ (sup/duplex basecalls), --pacbio-hifi for hifi.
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
(( ${#rows[@]} == 1 )) || { echo "metaflye wrapper: expected exactly one manifest sample row, got ${#rows[@]}" >&2; exit 1; }
IFS=$'\t' read -r sample tech files <<< "${rows[0]}"
case "$tech" in
  ont)  mode="--nano-hq" ;;
  hifi) mode="--pacbio-hifi" ;;
  *) echo "metaflye wrapper: track long (ont|hifi), refusing tech=$tech" >&2; exit 1 ;;
esac
IFS=',' read -ra fq <<< "$files"
reads=(); for f in "${fq[@]}"; do reads+=("$mdir/$f"); done
rm -rf asm
flye --meta "$mode" "${reads[@]}" --out-dir asm --threads "$threads"
cp asm/assembly.fasta "$out"
