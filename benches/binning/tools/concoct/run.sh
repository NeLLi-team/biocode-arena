#!/usr/bin/env bash
# CONCOCT 1.1.0 (bioconda, pixi env binning-concoct: concoct needs
# numpy < 2 and cannot share the binning env; install with
# `pixi install -e binning-concoct`). Invocation from mag-binner-bench
# benchmark/run_binner.sh: 10 kb cut-up, default parameters; threads come
# from the resource class instead of the legacy hardcoded 48.
# Usage: run.sh <contigs.fna> <depth.tsv> <bams> <out.tsv> <threads>
# bams is a manifest file: one BAM path per line, relative to the
# manifest's own directory ("-" or an empty file = dataset ships none);
# concoct_coverage_table.py needs the .bai index beside each BAM.
# CONCOCT derives its own coverage, so arg 2 is ignored.
# Runs in the caller's cwd (runner scratch); all intermediates stay there.
# Output: contig<TAB>bin, one row per binned contig.
set -euo pipefail
contigs="$1"; bams="$3"; out="$4"; threads="$5"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/binning-concoct/bin"
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
bash "$root/nbb/wrappers/stage-bams.sh" "$bams"
cut_up_fasta.py "$contigs" -c 10000 -o 0 --merge_last -b c.bed > c10k.fa
concoct_coverage_table.py c.bed bams/*.bam > cov.tsv
concoct --composition_file c10k.fa --coverage_file cov.tsv -b . -t "$threads"
merge_cutup_clustering.py clustering_gt1000.csv > merged.csv
# normalise tool output into contig<TAB>bin (as the legacy harness did)
tail -n +2 merged.csv | awk -F, '{print $1"\tconcoct_"$2}' > "$out"
