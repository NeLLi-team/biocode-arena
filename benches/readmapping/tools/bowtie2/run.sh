#!/usr/bin/env bash
# Bowtie 2 2.5.5 (bioconda, pixi env readmapping), short reads only. Index:
# `bowtie2-build --threads <threads> ref.fa idx`. Mapping:
# `bowtie2 -p <threads> -x idx -1 reads_1 -2 reads_2 -S out.sam`, default
# end-to-end mode. The index build is part of the timed run, because the
# contract passes only the reference and the manifest. MAPQ tops out at 42 for
# Bowtie 2.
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
(( ${#rows[@]} == 1 )) || { echo "bowtie2 wrapper: expected exactly one manifest sample row, got ${#rows[@]}" >&2; exit 1; }
IFS=$'\t' read -r sample tech files <<< "${rows[0]}"
[[ "$tech" == "illumina" ]] || { echo "bowtie2 wrapper: track short (illumina), refusing tech=$tech" >&2; exit 1; }
IFS=',' read -r r1 r2 <<< "$files"
reads1="$mdir/$r1"; reads2="$mdir/$r2"
bowtie2-build --threads "$threads" "$ref" idx > bowtie2-build.log
mapping_start
bowtie2 -p "$threads" -x idx -1 "$reads1" -2 "$reads2" -S "$out"
mapping_times
