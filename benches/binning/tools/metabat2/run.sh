#!/usr/bin/env bash
# MetaBAT2 2.18 (bioconda, pixi env binning). Invocation from
# mag-binner-bench benchmark/run_binner.sh: -m 1500, defaults otherwise;
# threads come from the resource class instead of the legacy hardcoded 48.
# The legacy repo's lock silently held metabat2 2.12.1 (samtools 1.24
# conflicts with metabat2 >= 2.17), so numbers can differ from the
# published metabat2 rows; the board's version column says which ran.
# Usage: run.sh <contigs.fna> <depth.tsv> <bams|-> <out.tsv> <threads>
# MetaBAT2 reads the depth table, never the BAMs, so arg 3 is ignored.
# Runs in the caller's cwd (runner scratch); all intermediates stay there.
# Output: contig<TAB>bin, one row per binned contig.
set -euo pipefail
contigs="$1"; depth="$2"; out="$4"; threads="$5"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/binning/bin"
if [[ -z "${CUDA_VISIBLE_DEVICES:-}" && ( -n "${SLURM_JOB_ID:-}" || -d "$root/.pixi/envs/binning-cpu" ) ]]; then
  envbin="$root/.pixi/envs/binning-cpu/bin"
fi
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
metabat2 -i "$contigs" -a "$depth" -o bin -m 1500 -t "$threads"
# normalise tool output into contig<TAB>bin (same globs as the legacy harness)
for f in bin*.fa bin*.fasta; do
  [[ -e "$f" ]] || continue
  b=$(basename "$f"); b="${b%.*}"
  grep '^>' "$f" | sed 's/^>//; s/[[:space:]].*//' | awk -v B="$b" '{print $1"\t"B}'
done > "$out"
