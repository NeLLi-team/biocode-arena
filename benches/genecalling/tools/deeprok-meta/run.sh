#!/usr/bin/env bash
# run.sh <genome.fna> <out.gff3> <threads> (in runner scratch)
set -euo pipefail
genome="$1"
out="$2"
threads="$3"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/genecalling-balrog/bin"
model="$root/bin/deeprok/src/deeprok/data/model.pt"
printf '%s  %s\n' 7081f5ad1b153860cea23d83966f9a8547abe1cd1d008eacecbbfdf104a940fd "$model" | sha256sum --check --status || {
  echo "DeeProk model missing or checksum mismatch; run build.sh" >&2
  exit 1
}
PYTHONPATH="$root/bin/deeprok/src" "$envbin/python" -m deeprok.cli \
  -i "$genome" -o pred.gff -p meta --device cpu --threads "$threads" -q
mv -- pred.gff "$out"
