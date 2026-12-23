#!/usr/bin/env bash
# metaSPAdes = SPAdes 4.3.0 --meta (bioconda, pixi env assembly).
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
(( ${#rows[@]} == 1 )) || { echo "metaspades wrapper: expected exactly one manifest sample row, got ${#rows[@]}" >&2; exit 1; }
IFS=$'\t' read -r sample tech files <<< "${rows[0]}"
[[ "$tech" == "illumina" ]] || { echo "metaspades wrapper: track short (illumina), refusing tech=$tech" >&2; exit 1; }
[[ $files =~ ^[^,]+,[^,]+$ ]] || { echo "expected exactly two mate paths" >&2; exit 1; }
IFS=',' read -r r1 r2 <<< "$files"
rm -rf asm
# Pass the enforced budget to SPAdes so its own sizing matches the allocation.
memory_args=()
limit_gib=$(bash "$(dirname "$0")/memory-gib.sh")
printf 'metaSPAdes cgroup memory limit: %s GiB (0 means unavailable)\n' "$limit_gib" >&2
if (( limit_gib > 0 )); then
    memory_args=(--memory "$limit_gib")
fi
spades.py --meta "${memory_args[@]}" --phred-offset 33 -1 "$mdir/$r1" -2 "$mdir/$r2" -t "$threads" -o asm
cp asm/contigs.fasta "$out"
