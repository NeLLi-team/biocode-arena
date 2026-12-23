#!/usr/bin/env bash
# NGMLR 0.2.7 (bioconda, pixi env readmapping), long reads: `ngmlr -t
# <threads> -r ref.fa -q reads -x <preset> -o out.sam --skip-write`. Presets
# by manifest tech: ont `ont`, hifi `pacbio`. --skip-write keeps the reference
# index in memory: NGMLR would write it next to the reference, which sits in
# the read-only dataset directory. NGMLR builds the index on every call, so the
# index build is part of the timed run. Track: long.
# Usage: run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>
# Manifest: TSV, header sample/tech/files; files is a comma list relative to
# the manifest's directory (illumina: R1,R2; ont and hifi: one file).
# Runs in the caller's cwd (runner scratch); the log stays there.
# Output: plain SAM, all reads, unsorted.
set -euo pipefail
ref="$1"; manifest="$2"; out="$3"; threads="$4"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
PATH="$root/.pixi/envs/readmapping/bin:$PATH"
source "$root/nbb/wrappers/mapping-time.sh"
mdir="$(cd "$(dirname "$manifest")" && pwd)"
mapfile -t rows < <(awk -F'\t' 'NR>1 && NF>=3' "$manifest")
(( ${#rows[@]} == 1 )) || { echo "ngmlr wrapper: expected exactly one manifest sample row, got ${#rows[@]}" >&2; exit 1; }
IFS=$'\t' read -r sample tech files <<< "${rows[0]}"
case "$tech" in
  ont)  preset="ont" ;;
  hifi) preset="pacbio" ;;
  *) echo "ngmlr wrapper: track long (ont|hifi), refusing tech=$tech" >&2; exit 1 ;;
esac
IFS=',' read -ra fq <<< "$files"
(( ${#fq[@]} == 1 )) || { echo "ngmlr wrapper: tech=$tech needs exactly one read file, got ${#fq[@]}" >&2; exit 1; }
reads="$mdir/${fq[0]}"
ngmlr -t "$threads" -r "$ref" -q "$reads" -x "$preset" -o "$out" --skip-write 2>&1 | observe_map_start "Opening query file" > ngmlr.log
mapping_times
