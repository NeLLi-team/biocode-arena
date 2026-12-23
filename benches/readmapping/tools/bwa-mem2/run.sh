#!/usr/bin/env bash
# BWA-MEM2 2.3 (bioconda, pixi env readmapping; the binary prints 2.2.1 in its
# version string, the package version is 2.3), short reads only. Index:
# `bwa-mem2 index -p idx`. Mapping: `bwa-mem2 mem -t <threads> idx reads_1
# reads_2`, default scoring. The index build is part of the timed run, because
# the contract passes only the reference and the manifest. BWA gives the same
# alignments and is not a separate tool.
# Usage: run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>
# Manifest: TSV, header sample/tech/files; files is a comma list relative to
# the manifest's directory (illumina: R1,R2; ont and hifi: one file).
# Runs in the caller's cwd (runner scratch); the index files stay there.
# Output: plain SAM, all reads, unsorted.
set -euo pipefail
ref="$1"; manifest="$2"; out="$3"; threads="$4"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
PATH="$root/.pixi/envs/readmapping/bin:$PATH"
source "$root/nbb/wrappers/mapping-time.sh"
mdir="$(cd "$(dirname "$manifest")" && pwd)"
mapfile -t rows < <(awk -F'\t' 'NR>1 && NF>=3' "$manifest")
(( ${#rows[@]} == 1 )) || { echo "bwa-mem2 wrapper: expected exactly one manifest sample row, got ${#rows[@]}" >&2; exit 1; }
IFS=$'\t' read -r sample tech files <<< "${rows[0]}"
[[ "$tech" == "illumina" ]] || { echo "bwa-mem2 wrapper: track short (illumina), refusing tech=$tech" >&2; exit 1; }
IFS=',' read -r r1 r2 <<< "$files"
reads1="$mdir/$r1"; reads2="$mdir/$r2"
bwa-mem2 index -p idx "$ref"
mapping_start
bwa-mem2 mem -t "$threads" idx "$reads1" "$reads2" > "$out"
mapping_times
