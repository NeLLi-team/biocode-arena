#!/usr/bin/env bash
# strobealign 0.19.1 (bioconda, pixi env readmapping), short reads only:
# `strobealign -t <threads> ref.fa reads_1 reads_2`, default options.
# strobealign takes the read length from the reads and builds its strobemer
# index in memory on every call, so the index build is part of the timed run,
# as the contract (reference and manifest only) requires for every tool.
# Usage: run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>
# Manifest: TSV, header sample/tech/files; files is a comma list relative to
# the manifest's directory (illumina: R1,R2; ont and hifi: one file).
# Output: plain SAM, all reads, unsorted.
set -euo pipefail
ref="$1"; manifest="$2"; out="$3"; threads="$4"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
PATH="$root/.pixi/envs/readmapping/bin:$PATH"
source "$root/nbb/wrappers/mapping-time.sh"
mdir="$(cd "$(dirname "$manifest")" && pwd)"
mapfile -t rows < <(awk -F'\t' 'NR>1 && NF>=3' "$manifest")
(( ${#rows[@]} == 1 )) || { echo "strobealign wrapper: expected exactly one manifest sample row, got ${#rows[@]}" >&2; exit 1; }
IFS=$'\t' read -r sample tech files <<< "${rows[0]}"
[[ "$tech" == "illumina" ]] || { echo "strobealign wrapper: track short (illumina), refusing tech=$tech" >&2; exit 1; }
IFS=',' read -r r1 r2 <<< "$files"
reads1="$mdir/$r1"; reads2="$mdir/$r2"
{ strobealign -t "$threads" "$ref" "$reads1" "$reads2" > "$out"; } 2>&1 | observe_map_start "Processing reads using" >&2
mapping_times
