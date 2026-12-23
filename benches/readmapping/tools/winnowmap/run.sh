#!/usr/bin/env bash
# Winnowmap 2.03 (bioconda, pixi env readmapping), long reads. Winnowmap
# down-weights the most frequent k-mers of the reference, which meryl finds:
# `meryl count k=15 output merylDB ref.fa`, then `meryl print threads="$threads" greater-than
# distinct=0.9998 merylDB` (the k-mers above the 99.98th percentile of distinct
# k-mers), then `winnowmap -W repetitive_k15.txt -ax <preset> -t <threads>
# ref.fa reads`. Presets by manifest tech: ont `map-ont`, hifi `map-pb` (the
# Winnowmap preset for HiFi). Counting k-mers is part of the timed run, as an
# index build is for every tool. Track: long.
# Usage: run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>
# Manifest: TSV, header sample/tech/files; files is a comma list relative to
# the manifest's directory (illumina: R1,R2; ont and hifi: one file).
# Runs in the caller's cwd (runner scratch); merylDB and the k-mer list stay there.
# Output: plain SAM, all reads, unsorted.
set -euo pipefail
ref="$1"; manifest="$2"; out="$3"; threads="$4"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
PATH="$root/.pixi/envs/readmapping/bin:$PATH"
source "$root/nbb/wrappers/mapping-time.sh"
mdir="$(cd "$(dirname "$manifest")" && pwd)"
mapfile -t rows < <(awk -F'\t' 'NR>1 && NF>=3' "$manifest")
(( ${#rows[@]} == 1 )) || { echo "winnowmap wrapper: expected exactly one manifest sample row, got ${#rows[@]}" >&2; exit 1; }
IFS=$'\t' read -r sample tech files <<< "${rows[0]}"
case "$tech" in
  ont)  preset="map-ont" ;;
  hifi) preset="map-pb" ;;
  *) echo "winnowmap wrapper: track long (ont|hifi), refusing tech=$tech" >&2; exit 1 ;;
esac
IFS=',' read -ra fq <<< "$files"
(( ${#fq[@]} == 1 )) || { echo "winnowmap wrapper: tech=$tech needs exactly one read file, got ${#fq[@]}" >&2; exit 1; }
reads="$mdir/${fq[0]}"
limit=$(bash "$root/nbb/wrappers/memory-bytes.sh")
if (( limit > 0 )); then
  # meryl accepts fractional GiB. Truncate to whole MiB within the cap.
  memory_mib=$((limit / 4 * 3 / 1048576))
  (( memory_mib > 0 )) || { echo "memory cap too small for meryl" >&2; exit 1; }
  memory_gib=$(LC_ALL=C awk -v mib="$memory_mib" 'BEGIN {printf "%.10g", mib/1024}')
else
  memory_gib=8
  echo "no finite memory cap; using meryl memory=8" >&2
fi
meryl count k=15 threads="$threads" memory="$memory_gib" output merylDB "$ref" > meryl.log 2>&1
meryl print threads="$threads" greater-than distinct=0.9998 merylDB > repetitive_k15.txt
{ winnowmap -W repetitive_k15.txt -ax "$preset" -t "$threads" "$ref" "$reads" > "$out"; } 2>&1 | observe_map_start "loaded/built the index" >&2
mapping_times
