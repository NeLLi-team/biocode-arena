#!/usr/bin/env bash
# metaMDBG 1.4 (bioconda, pixi env assembly), --in-ont / --in-hifi by
# manifest tech.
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
(( ${#rows[@]} == 1 )) || { echo "metamdbg wrapper: expected exactly one manifest sample row, got ${#rows[@]}" >&2; exit 1; }
IFS=$'\t' read -r sample tech files <<< "${rows[0]}"
case "$tech" in
  ont)  in_flag="--in-ont" ;;
  hifi) in_flag="--in-hifi" ;;
  *) echo "metamdbg wrapper: track long (ont|hifi), refusing tech=$tech" >&2; exit 1 ;;
esac
IFS=',' read -ra fq <<< "$files"
reads=(); for f in "${fq[@]}"; do reads+=("$mdir/$f"); done
rm -rf asm
metaMDBG asm --out-dir asm "$in_flag" "${reads[@]}" --threads "$threads"
gunzip -c asm/contigs.fasta.gz > "$out"
