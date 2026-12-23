#!/usr/bin/env bash
# SNAP 2.0.5 (bioconda package snap-aligner, pixi env readmapping), short reads
# only. Index: `snap-aligner index ref.fa idx -t<threads>`. Mapping:
# `snap-aligner paired idx reads_1 reads_2 -o out.sam -t <threads>`, default
# options (seed size 24, unsorted SAM). `index` needs `-t8` without a space and
# `paired` needs `-t 8`; the wrong form prints the usage text and exits 0. The
# index build is part of the timed run, because the contract passes only the
# reference and the manifest.
# Usage: run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>
# Manifest: TSV, header sample/tech/files; files is a comma list relative to
# the manifest's directory (illumina: R1,R2; ont and hifi: one file).
# Runs in the caller's cwd (runner scratch); the index directory stays there.
# Output: plain SAM, all reads, unsorted.
set -euo pipefail
ref="$1"; manifest="$2"; out="$3"; threads="$4"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
PATH="$root/.pixi/envs/readmapping/bin:$PATH"
source "$root/nbb/wrappers/mapping-time.sh"
mdir="$(cd "$(dirname "$manifest")" && pwd)"
mapfile -t rows < <(awk -F'\t' 'NR>1 && NF>=3' "$manifest")
(( ${#rows[@]} == 1 )) || { echo "snap-aligner wrapper: expected exactly one manifest sample row, got ${#rows[@]}" >&2; exit 1; }
IFS=$'\t' read -r sample tech files <<< "${rows[0]}"
[[ "$tech" == "illumina" ]] || { echo "snap-aligner wrapper: track short (illumina), refusing tech=$tech" >&2; exit 1; }
IFS=',' read -r r1 r2 <<< "$files"
reads1="$mdir/$r1"; reads2="$mdir/$r2"
snap-aligner index "$ref" idx -t"$threads" > snap-index.log
mapping_start
snap-aligner paired idx "$reads1" "$reads2" -o "$out" -t "$threads" > snap-paired.log
mapping_times
