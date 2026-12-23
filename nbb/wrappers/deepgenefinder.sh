#!/usr/bin/env bash
# Keep device selection explicit. The upstream CLI rejects unavailable CUDA devices.
set -euo pipefail
device=$1
genome=$2
out=$3
threads=$4
if [[ "$device" == cuda:0 ]]; then
  : "${CUDA_VISIBLE_DEVICES:?DeepGeneFinder GPU inference needs an allocated CUDA device}"
fi
bundle=${NBB_DGF_RUNTIME:?Set NBB_DGF_RUNTIME to the installed DeepGeneFinder directory}
(cd "$bundle" && sha256sum --quiet --check models.sha256)
export PYTHONPATH="$bundle/packages:$bundle/src"
export OMP_NUM_THREADS="$threads" MKL_NUM_THREADS="$threads"
export OPENBLAS_NUM_THREADS="$threads" NUMEXPR_NUM_THREADS="$threads"
options=()
if [[ ${NBB_GENECALLING_MODE:-} == meta ]]; then
  options+=(--partial-genes)
fi
python -B -P -s -m gene_finder predict "$genome" \
  --ckpt "$bundle/models/genemodel/lean_cl1_edge.pt" --device "$device" \
  --genetic-code auto --gbm-format binary --out-format gff3 --no-report \
  -o pred "${options[@]}"
mv -- pred/predictions.gff3 "$out"
