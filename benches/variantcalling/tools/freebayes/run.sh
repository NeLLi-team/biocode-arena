#!/usr/bin/env bash
# FreeBayes 1.3.10 (bioconda, pixi env variantcalling), default settings, no
# QUAL filter: the raw call set goes to the scorer.
# Usage: run.sh <reads.bam> <ref.fa> <out.vcf> <threads> [--serial|--parallel]
# Regions use FreeBayes zero-based, half-open coordinates.
# Runs in the caller's cwd (runner scratch); all intermediates stay there.
set -euo pipefail
reads="$1"; ref="$2"; out="$3"; threads="$4"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/variantcalling/bin"
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
[[ $threads =~ ^[1-9][0-9]*$ ]] || { echo "expected positive integer threads" >&2; exit 2; }
[[ $# == 4 || ( $# == 5 && ( $5 == --serial || $5 == --parallel ) ) ]] || {
  echo "expected optional --serial or --parallel" >&2; exit 2
}
if [[ ${5:-} == --serial ]] || [ "$threads" -eq 1 ]; then
  freebayes -f "$ref" -r chr20 "$reads" > freebayes.vcf
else
  awk -F '\t' -v t="$threads" '$1=="chr20" {
      if (++found>1 || $2 !~ /^[0-9]+$/ || $2<t) exit 1
      for (i=0; i<t; i++)
          printf "chr20:%d-%d\n", int(i*$2/t), int((i+1)*$2/t)
    } END {if (!found) exit 1}' "$ref.fai" > regions.txt || {
      echo "cannot split chr20 from the reference index into $threads regions" >&2; exit 1;
    }
  # GNU parallel in the stock driver interpolates its arguments. Use fixed
  # local names and propagate pipefail through its gather pipeline.
  ln -s "$(realpath "$ref")" scatter.fa
  ln -s "$(realpath "$ref.fai")" scatter.fa.fai
  ln -s "$(realpath "$reads")" scatter.bam
  for ext in bai csi; do
    for index in "$reads.$ext" "${reads%.bam}.$ext"; do
      if [[ -f $index ]]; then
        ln -s "$(realpath "$index")" "scatter.bam.$ext"
        break
      fi
    done
  done
  [[ -f scatter.bam.bai || -f scatter.bam.csi ]] || { echo "missing BAM index" >&2; exit 1; }
  export SHELLOPTS
  freebayes-parallel regions.txt "$threads" -f scatter.fa scatter.bam > freebayes.vcf
fi
mv freebayes.vcf "$out"
