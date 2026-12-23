#!/usr/bin/env bash
# pbmm2 26.2.99 (bioconda, pixi env readmapping), PacBio HiFi only: `pbmm2
# align --preset HIFI -j <threads> ref.fa reads aligned.bam`. pbmm2 writes BAM
# only, so `samtools view -h -@ "$((threads > 1 ? threads - 1 : 0))" aligned.bam` turns it into SAM. pbmm2 builds its
# minimizer index on every call, so the index build and the conversion are part
# of the timed run.
# Track: hifi.
# Usage: run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>
# Manifest: TSV, header sample/tech/files; files is a comma list relative to
# the manifest's directory (illumina: R1,R2; ont and hifi: one file).
# Runs in the caller's cwd (runner scratch); aligned.bam stays there.
# Output: plain SAM, mapped reads only, unsorted.
set -euo pipefail
ref="$1"; manifest="$2"; out="$3"; threads="$4"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
PATH="$root/.pixi/envs/readmapping/bin:$PATH"
source "$root/nbb/wrappers/mapping-time.sh"
mdir="$(cd "$(dirname "$manifest")" && pwd)"
mapfile -t rows < <(awk -F'\t' 'NR>1 && NF>=3' "$manifest")
(( ${#rows[@]} == 1 )) || { echo "pbmm2 wrapper: expected exactly one manifest sample row, got ${#rows[@]}" >&2; exit 1; }
IFS=$'\t' read -r sample tech files <<< "${rows[0]}"
[[ "$tech" == "hifi" ]] || { echo "pbmm2 wrapper: track hifi, refusing tech=$tech" >&2; exit 1; }
IFS=',' read -ra fq <<< "$files"
(( ${#fq[@]} == 1 )) || { echo "pbmm2 wrapper: tech=$tech needs exactly one read file, got ${#fq[@]}" >&2; exit 1; }
reads="$mdir/${fq[0]}"
{ pbmm2 align --log-level INFO --preset HIFI -j "$threads" "$ref" "$reads" aligned.bam; } 2>&1 | observe_map_start "Finished reading/building index" >&2
samtools view -h -@ "$((threads > 1 ? threads - 1 : 0))" aligned.bam > "$out"
mapping_times
