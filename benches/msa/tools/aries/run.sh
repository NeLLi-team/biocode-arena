#!/usr/bin/env bash
# Native ARIES, pinned in msa-aries. Run only on staged inputs, offline.
# Usage: run.sh <in.fasta> <out.afa> <threads>
set -euo pipefail
input="$(realpath "$1")"
output="$(realpath -m "$2")"
threads="$3"
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../../../.." && pwd)"
envbin="$root/.pixi/envs/msa-aries/bin"
export PATH="$envbin:$PATH"
model="${NBB_ARIES_MODEL:-${NBB_DATA:-$root/data}/models/aries/esm2-650M-08e4846e}"
export HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 HF_HUB_DISABLE_PROGRESS_BARS=1
export OMP_NUM_THREADS="$threads" MKL_NUM_THREADS="$threads"

# A unique directory prevents upstream reference/XML auto-discovery.
scratch="$(mktemp -d "$PWD/aries.XXXXXXXX")"
mkdir "$scratch/sequences" "$scratch/aligned"
cp "$input" "$scratch/sequences/family.fasta"
maxlen="$(awk 'BEGIN {max=1022} /^>/ {if (n > max) max=n; n=0; next} {gsub(/[[:space:]]/, ""); n+=length($0)} END {if (n > max) max=n; print max}' "$input")"
cd "$scratch"
"$envbin/python" -m run_aries \
    --input "$scratch/sequences" --output-dir "$scratch/aligned" \
    --device cuda --plm "$model" --batch 32 --seed 123 \
    --window 9 --reciprocal 400 --maxlen "$maxlen" 2>&1 | tee native.log
# Native ARIES can recover from model-placement failure by using CPU.
# Such a run does not satisfy this GPU baseline's contract.
if grep -qi 'falling back to CPU' native.log; then
    echo 'ARIES fell back to CPU; rejecting GPU baseline run' >&2
    exit 1
fi
cp "$scratch/aligned/family.fasta" "$output"
