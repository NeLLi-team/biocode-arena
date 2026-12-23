#!/usr/bin/env bash
# DRAGMAP 1.3.0 (bioconda package dragmap, binary dragen-os; pixi env
# readmapping), the open-source mapper of Illumina DRAGEN, short reads only.
# Index: `dragen-os --build-hash-table true --ht-reference ref.fa
# --output-directory idx --ht-num-threads <threads>`. Mapping: `dragen-os -r idx
# -1 reads_1 -2 reads_2 --num-threads <threads>`, default options, SAM on
# stdout. The index build is part of the timed run, because the contract passes
# only the reference and the manifest. DRAGMAP keeps /1 and /2 in the read
# names; the scorer strips them.
# Usage: run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>
# Manifest: TSV, header sample/tech/files; files is a comma list relative to
# the manifest's directory (illumina: R1,R2; ont and hifi: one file).
# Runs in the caller's cwd (runner scratch); the hash table stays there.
# Output: plain SAM, all reads, unsorted.
set -euo pipefail
ref="$1"; manifest="$2"; out="$3"; threads="$4"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
PATH="$root/.pixi/envs/readmapping/bin:$PATH"
source "$root/nbb/wrappers/mapping-time.sh"
mdir="$(cd "$(dirname "$manifest")" && pwd)"
mapfile -t rows < <(awk -F'\t' 'NR>1 && NF>=3' "$manifest")
(( ${#rows[@]} == 1 )) || { echo "dragmap wrapper: expected exactly one manifest sample row, got ${#rows[@]}" >&2; exit 1; }
IFS=$'\t' read -r sample tech files <<< "${rows[0]}"
[[ "$tech" == "illumina" ]] || { echo "dragmap wrapper: track short (illumina), refusing tech=$tech" >&2; exit 1; }
IFS=',' read -r r1 r2 <<< "$files"
reads1="$mdir/$r1"; reads2="$mdir/$r2"
mkdir idx
dragen-os --build-hash-table true --ht-reference "$ref" \
  --output-directory idx --ht-num-threads "$threads" > dragen-build.log 2>&1
mapping_start
dragen-os -r idx -1 "$reads1" -2 "$reads2" --num-threads "$threads" > "$out"
mapping_times
