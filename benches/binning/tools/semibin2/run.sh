#!/usr/bin/env bash
# SemiBin2 2.4.1 (bioconda, pixi env binning). Invocation from
# mag-binner-bench benchmark/run_binner.sh: single_easy_bin,
# self-supervised, fast-naive ORF finder, no compression; threads come
# from the resource class instead of the legacy hardcoded 48, and the
# engine follows the class (the legacy script hardcoded --engine gpu and
# pinned CUDA_VISIBLE_DEVICES=1 for its host): gpu when the runner set a
# CUDA device, cpu otherwise, model and flags identical either way.
# Usage: run.sh <contigs.fna> <depth.tsv> <bams> <out.tsv> <threads>
# bams is a manifest file: one BAM path per line, relative to the
# manifest's own directory ("-" or an empty file = dataset ships none).
# Runs in the caller's cwd (runner scratch); all intermediates stay there.
# Output: contig<TAB>bin, one row per binned contig.
set -euo pipefail
contigs="$1"; bams="$3"; out="$4"; threads="$5"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/binning/bin"
gpu_requested=false
[[ ${NBB_DEVICE:-} == gpu || ( -z ${NBB_DEVICE:-} && -n ${CUDA_VISIBLE_DEVICES:-} ) ]] && gpu_requested=true
if [[ $gpu_requested == false && ( -n "${SLURM_JOB_ID:-}" || -d "$root/.pixi/envs/binning-cpu" ) ]]; then
  envbin="$root/.pixi/envs/binning-cpu/bin"
fi
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
bash "$root/nbb/wrappers/stage-bams.sh" "$bams"
engine=cpu
if [[ $gpu_requested == true ]]; then
  python -c 'import torch; import sys; sys.exit(0 if torch.cuda.is_available() else "CUDA requested but unavailable")'
  engine=gpu
fi
SemiBin2 single_easy_bin -i "$contigs" -b bams/*.bam -o sb --engine "$engine" \
  --self-supervised --orf-finder fast-naive --compression none --threads "$threads" 2>&1 | tee semibin.log >&2
if [[ $engine == gpu ]] && grep -Eiq '(using|running with|fall(ing)? back to) (the )?CPU' semibin.log; then
  echo "SemiBin2 reported CPU fallback under GPU allocation" >&2
  exit 1
fi
if [[ $engine == gpu ]] && ! grep -Fq "Running with GPU" semibin.log; then
  echo "SemiBin2 did not confirm Running with GPU" >&2
  exit 1
fi
[[ -d sb/output_bins ]] || { echo "SemiBin2 did not create sb/output_bins" >&2; exit 1; }
# normalise tool output into contig<TAB>bin (same glob as the legacy harness)
for f in sb/output_bins/*.fa; do
  [[ -e "$f" ]] || continue
  b=$(basename "$f"); b="${b%.*}"
  grep '^>' "$f" | sed 's/^>//; s/[[:space:]].*//' | awk -v B="$b" '{print $1"\t"B}'
done > "$out"
