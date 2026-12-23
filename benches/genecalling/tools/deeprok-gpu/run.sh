#!/usr/bin/env bash
# run.sh <genome.fna> <out.gff3> <threads> (in runner scratch)
set -euo pipefail
genome="$1"
out="$2"
threads="$3"
if [[ -z "${CUDA_VISIBLE_DEVICES:-}" ]]; then
  echo "error: deeprok-gpu needs a CUDA device, but CUDA_VISIBLE_DEVICES is empty or unset." >&2
  exit 1
fi
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/binning/bin"
model="$root/bin/deeprok/src/deeprok/data/model.pt"
printf '%s  %s\n' 7081f5ad1b153860cea23d83966f9a8547abe1cd1d008eacecbbfdf104a940fd "$model" | sha256sum --check --status || {
  echo "DeeProk model missing or checksum mismatch; run build.sh" >&2
  exit 1
}
# The runner sets the public task. Only unlabelled inputs use FASTA geometry.
mode=${NBB_GENECALLING_MODE:-}
if [[ -z "$mode" ]]; then
  geometry=$(awk -f "$root/nbb/wrappers/fasta-geometry.awk" "$genome")
  read -r n_sequences total_bp <<< "$geometry"
  mode=meta
  (( n_sequences <= 10 && total_bp >= 100000 )) && mode=single
fi
PYTHONPATH="$root/bin/deeprok/src" "$envbin/python" -m deeprok.cli \
  -i "$genome" -o pred.gff -p "$mode" --device cuda --threads "$threads" -q
mv -- pred.gff "$out"
