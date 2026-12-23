#!/usr/bin/env bash
# lra 1.3.7.2 (bioconda, pixi env readmapping), long reads. Index: `lra index
# -ONT|-CCS ref.fa`, which writes ref.fa.gli and ref.fa.mms next to the
# reference, so the wrapper links the reference into the scratch directory
# first. Mapping: `lra align -ONT|-CCS -t <threads> -p s ref.fa reads.fq`
# (`-p s` writes SAM). Flags by manifest tech: ont `-ONT`, hifi `-CCS`. lra
# reads plain FASTQ. The wrapper uses plain reads directly and unpacks gzip in scratch.
# Usage: run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>
# Manifest: TSV, header sample/tech/files; files is a comma list relative to
# the manifest's directory (illumina: R1,R2; ont and hifi: one file).
# Runs in the caller's cwd (runner scratch); the ref.fa link, index and reads stay there.
# Output: plain SAM, all reads, unsorted.
set -euo pipefail
ref="$1"; manifest="$2"; out="$3"; threads="$4"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
PATH="$root/.pixi/envs/readmapping/bin:$PATH"
source "$root/nbb/wrappers/mapping-time.sh"
mdir="$(cd "$(dirname "$manifest")" && pwd)"
mapfile -t rows < <(awk -F'\t' 'NR>1 && NF>=3' "$manifest")
(( ${#rows[@]} == 1 )) || { echo "lra wrapper: expected exactly one manifest sample row, got ${#rows[@]}" >&2; exit 1; }
IFS=$'\t' read -r sample tech files <<< "${rows[0]}"
case "$tech" in
  ont)  flag="-ONT" ;;
  hifi) flag="-CCS" ;;
  *) echo "lra wrapper: track long (ont|hifi), refusing tech=$tech" >&2; exit 1 ;;
esac
IFS=',' read -ra fq <<< "$files"
(( ${#fq[@]} == 1 )) || { echo "lra wrapper: tech=$tech needs exactly one read file, got ${#fq[@]}" >&2; exit 1; }
reads="$mdir/${fq[0]}"
ln -s "$ref" ref.fa
lra index "$flag" ref.fa > lra-index.log 2>&1
magic=$(od -An -N2 -tx1 -- "$reads" | tr -d '[:space:]')
if [[ $magic == 1f8b ]]; then
  unpacked=$(mktemp ./reads.XXXXXXXX.fq)
  trap 'rm -f -- "$unpacked"' EXIT
  gzip -dc -- "$reads" > "$unpacked"
  reads=$unpacked
fi
mapping_start
lra align "$flag" -t "$threads" -p s ref.fa "$reads" > "$out"
mapping_times
