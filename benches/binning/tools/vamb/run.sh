#!/usr/bin/env bash
# VAMB 5.0.4 (bioconda, pixi env binning). No legacy invocation exists
# (mag-binner-bench listed VAMB but never ran it), so this wrapper uses
# vamb's own documented defaults: `vamb bin default` on the contigs plus
# the BAM directory, -o '' to disable binsplit (one co-assembly, not a
# per-sample concatenation, so splitting on a separator character would
# shatter bins), defaults otherwise. Threads come from the resource
# class; --cuda is added when the runner set a CUDA device.
# Abundance comes from depth.tsv, not the BAMs: vamb requires the BAM
# reference set to equal the FASTA, and the bench's contigs.fna is
# length-filtered while the BAMs keep every reference. depth.tsv is
# already filtered to the same contigs, and --abundance_tsv takes it.
# Usage: run.sh <contigs.fna> <depth.tsv> <bams> <out.tsv> <threads>
# bams is a manifest file: one BAM path per line, relative to the
# manifest's own directory ("-" or an empty file = dataset ships none).
# Arg 2 (depth.tsv) is the abundance source; the BAM manifest is unused.
# Runs in the caller's cwd (runner scratch); all intermediates stay there.
# Output: contig<TAB>bin, one row per binned contig.
set -euo pipefail
contigs="$1"; depth="$2"; out="$4"; threads="$5"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/binning/bin"
gpu_requested=false
[[ ${NBB_DEVICE:-} == gpu || ( -z ${NBB_DEVICE:-} && -n ${CUDA_VISIBLE_DEVICES:-} ) ]] && gpu_requested=true
if [[ $gpu_requested == false && ( -n "${SLURM_JOB_ID:-}" || -d "$root/.pixi/envs/binning-cpu" ) ]]; then
  envbin="$root/.pixi/envs/binning-cpu/bin"
fi
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
# vamb wants the sample columns only: drop contigLen and totalAvgDepth,
# and the per-sample variance columns metabat-style depth tables carry.
awk -F'\t' 'BEGIN{OFS="\t"}
  NR==1 {printf "contigname"; for (i=4; i<=NF; i+=2) printf "%s%s", OFS, $i; print ""; next}
  {printf "%s", $1; for (i=4; i<=NF; i+=2) printf "%s%s", OFS, $i; print ""}' \
  "$depth" > abundance.tsv
cuda=()
if [[ $gpu_requested == true ]]; then
  python -c 'import torch; import sys; sys.exit(0 if torch.cuda.is_available() else "CUDA requested but unavailable")'
  cuda=(--cuda)
fi
rm -rf vout
vamb bin default --outdir vout --fasta "$contigs" --abundance_tsv abundance.tsv -p "$threads" \
  -o '' ${cuda[@]+"${cuda[@]}"}
# normalise tool output into contig<TAB>bin: vamb writes
# vae_clusters_*.tsv with header clustername<TAB>contigname.
# Empty binsplit separator selects the unsplit VAE assignment.
[[ -d vout ]] || { echo "VAMB did not create vout/" >&2; exit 1; }
clusters=vout/vae_clusters_unsplit.tsv
[[ -s "$clusters" ]] || { echo "vamb wrote no $clusters" >&2; exit 1; }
tail -n +2 "$clusters" | awk -F'\t' '{print $2"\tvamb_"$1}' > "$out"
