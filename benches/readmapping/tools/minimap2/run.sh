#!/usr/bin/env bash
# minimap2 2.31 (bioconda, pixi env readmapping). Presets by manifest tech:
# illumina `-ax sr` (paired), ont `-ax map-ont`, hifi `-ax map-hifi`, as
# `minimap2 <preset> -t <threads> ref.fa reads...`. minimap2 builds its
# minimizer index in memory on every call, so the index build is part of the
# timed run, as the contract (reference and manifest only) requires for every
# tool. Tracks: short and long.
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
(( ${#rows[@]} == 1 )) || { echo "minimap2 wrapper: expected exactly one manifest sample row, got ${#rows[@]}" >&2; exit 1; }
IFS=$'\t' read -r sample tech files <<< "${rows[0]}"
case "$tech" in
  illumina)
    IFS=',' read -r r1 r2 <<< "$files"
    { minimap2 -ax sr -t "$threads" "$ref" "$mdir/$r1" "$mdir/$r2" > "$out"; } 2>&1 | observe_map_start "loaded/built the index" >&2
    mapping_times
    exit 0 ;;
  ont)  preset="map-ont" ;;
  hifi) preset="map-hifi" ;;
  *) echo "minimap2 wrapper: tracks short and long (illumina|ont|hifi), refusing tech=$tech" >&2; exit 1 ;;
esac
IFS=',' read -ra fq <<< "$files"
(( ${#fq[@]} == 1 )) || { echo "minimap2 wrapper: tech=$tech needs exactly one read file, got ${#fq[@]}" >&2; exit 1; }
reads="$mdir/${fq[0]}"
{ minimap2 -ax "$preset" -t "$threads" "$ref" "$reads" > "$out"; } 2>&1 | observe_map_start "loaded/built the index" >&2
mapping_times
