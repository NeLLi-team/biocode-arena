#!/usr/bin/env bash
# NextGenMap 0.5.5 (bioconda package nextgenmap, binary ngm; pixi env
# readmapping), short reads only: `ngm -r ref.fa -1 reads_1 -2 reads_2 -t
# <threads> -o out.sam --skip-save`, otherwise default options. ngm writes its
# index files next to the reference, which sits in the read-only dataset
# directory, so the wrapper links the reference into the scratch directory
# first. --skip-save keeps the index in memory: it is used once, and a 29 byte
# per base index file is only extra I/O. ngm builds the index on every call, so
# the index build is part of the timed run, as the contract (reference and
# manifest only) requires for every tool.
# Usage: run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>
# Manifest: TSV, header sample/tech/files; files is a comma list relative to
# the manifest's directory (illumina: R1,R2; ont and hifi: one file).
# Runs in the caller's cwd (runner scratch); the ref.fa link and the log stay there.
# Output: plain SAM, all reads, unsorted.
set -euo pipefail
ref="$1"; manifest="$2"; out="$3"; threads="$4"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
PATH="$root/.pixi/envs/readmapping/bin:$PATH"
source "$root/nbb/wrappers/mapping-time.sh"
mdir="$(cd "$(dirname "$manifest")" && pwd)"
mapfile -t rows < <(awk -F'\t' 'NR>1 && NF>=3' "$manifest")
(( ${#rows[@]} == 1 )) || { echo "nextgenmap wrapper: expected exactly one manifest sample row, got ${#rows[@]}" >&2; exit 1; }
IFS=$'\t' read -r sample tech files <<< "${rows[0]}"
[[ "$tech" == "illumina" ]] || { echo "nextgenmap wrapper: track short (illumina), refusing tech=$tech" >&2; exit 1; }
IFS=',' read -r r1 r2 <<< "$files"
reads1="$mdir/$r1"; reads2="$mdir/$r2"
ln -s "$ref" ref.fa
ngm -r ref.fa -1 "$reads1" -2 "$reads2" -t "$threads" -o "$out" --skip-save 2>&1 | observe_map_start "[INPUT] Input is paired end data" > ngm.log
mapping_times
