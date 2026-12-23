#!/usr/bin/env bash
# bcftools 1.24 mpileup | call (bioconda, pixi env variantcalling): the
# multiallelic caller, variant sites only, no QUAL filter.
# Usage: run.sh <reads.bam> <ref.fa> <out.vcf> <threads>
# Flags: mpileup -r chr20 -a AD -q 20 -Q 20 (minimum mapping and base quality 20,
# the settings of the bcftools variant-calling tutorial), --threads <threads>;
# call -m -v.
# Runs in the caller's cwd (runner scratch); all intermediates stay there.
set -euo pipefail
reads="$1"; ref="$2"; out="$3"; threads="$4"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/variantcalling/bin"
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
pileup=(-f "$ref" -r chr20 -a AD -q 20 -Q 20)
if (( threads == 1 )); then
  bcftools mpileup -Ou "${pileup[@]}" -o pileup.bcf "$reads"
  bcftools call -m -v -o bcftools.vcf pileup.bcf
else
  extra=$((threads - 2))
  bcftools mpileup -Ou "${pileup[@]}" --threads "$((extra / 2))" "$reads" \
    | bcftools call -m -v --threads "$((extra - extra / 2))" -o bcftools.vcf
fi
mv bcftools.vcf "$out"
