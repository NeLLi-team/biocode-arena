#!/usr/bin/env bash
# FAMSA 2.4.1 defaults (bioconda, pixi env msa).
# Usage: run.sh <in.fasta> <out.afa> <threads>
# Runs in the caller's cwd (runner scratch); all intermediates stay there.
# Output: aligned FASTA with every input sequence and unchanged ungapped
# residues; FAMSA default settings (SL guide tree) are what the FAMSA
# papers benchmark.
# Thread pitfall, measured 2026-08-31 on nelli-gpu: famsa -t N under an
# N-core affinity mask (the harness's taskset) oversubscribes the mask
# with its coordinator thread and spin-waits: BB30003 (142 seqs) took
# 32.9 s wall / 262 s cpu at -t 8 on cores 0-7 and 0.3 s at -t 7. So the
# wrapper leaves one core of the budget to the coordinator.
set -euo pipefail
in="$1"; out="$2"; threads="$3"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/msa/bin"
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
(( threads > 1 )) && workers=$((threads - 1)) || workers=1
famsa -t "$workers" "$in" aln.afa
mv aln.afa "$out"
