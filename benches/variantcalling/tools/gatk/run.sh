#!/usr/bin/env bash
# Single-sample HaplotypeCaller with preregistered Broad hard filters.
# Usage: run.sh <reads.bam> <ref.fa> <out.vcf> <threads> [--raw]
set -euo pipefail
reads="$1"; ref="$2"; out="$3"; threads="$4"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/variantcalling/bin"
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
ln -sf "$ref" ref.fa
ln -sf "$ref.fai" ref.fa.fai
samtools dict ref.fa -o ref.dict
limit=$(bash "$root/nbb/wrappers/memory-bytes.sh")
gatk_cmd=(gatk)
if (( limit > 0 )); then
  heap_mib=$((limit / 4 * 3 / 1048576))
  (( heap_mib > 0 )) || { echo "memory cap too small for GATK" >&2; exit 1; }
  gatk_cmd+=(--java-options "-Xmx${heap_mib}m")
else
  echo "no finite memory cap; using GATK launcher default heap" >&2
fi
[[ $# == 4 || ( $# == 5 && $5 == --raw ) ]] || { echo "expected optional --raw" >&2; exit 2; }
"${gatk_cmd[@]}" HaplotypeCaller \
  -R ref.fa -I "$reads" -L chr20 -O gatk.vcf \
  --native-pair-hmm-threads "$threads"
if [[ ${5:-} == --raw ]]; then
  mv gatk.vcf "$out"
  exit 0
fi
bash "$(dirname "$0")/filter.sh" gatk.vcf "$out" "${gatk_cmd[@]}"
