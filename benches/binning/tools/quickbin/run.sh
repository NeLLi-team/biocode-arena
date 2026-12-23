#!/usr/bin/env bash
# QuickBin (BBTools bbmap 40.02, pixi env binning-quickbin: bbmap 40
# hard-requires samtools >= 1.24, whose htslib metabat2 2.18 rejects, so
# it cannot share the binning env; install with
# `pixi install -e binning-quickbin`). Invocation from mag-binner-bench
# benchmark/run_binner.sh: quickbin.sh in= bams out=bin_%.fa, default
# parameters; the JVM heap follows the enforced cgroup memory cap of the
# resource class when capped. BBTools chooses the heap on uncapped hosts.
# Usage: run.sh <contigs.fna> <depth.tsv> <bams> <out.tsv> <threads>
# bams is a manifest file: one BAM path per line, relative to the
# manifest's own directory ("-" or an empty file = dataset ships none).
# QuickBin reads the BAMs, never the depth table, so arg 2 is ignored.
# Runs in the caller's cwd (runner scratch); all intermediates stay there.
# Output: contig<TAB>bin, one row per binned contig.
set -euo pipefail
contigs="$1"; bams="$3"; out="$4"; threads="$5"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/binning-quickbin/bin"
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
bash "$root/nbb/wrappers/stage-bams.sh" "$bams"
limit=$(bash "$root/nbb/wrappers/memory-bytes.sh")
memory=()
if (( limit > 0 )); then
  heap_mib=$(((limit / 100 * 85 + limit % 100 * 85 / 100) / 1048576))
  (( heap_mib > 0 )) || { echo "memory cap too small for QuickBin" >&2; exit 1; }
  memory=("-Xmx${heap_mib}m")
else
  echo "no finite memory cap; using QuickBin launcher default heap" >&2
fi
# SamLoader3 sizes workers per BAM from t, even when several files are open.
# With native single-thread BGZF, each file has one reader, up to six
# stream workers and up to three coverage workers (default weights 1:4:6:3).
(( threads >= 3 )) || { echo "QuickBin BAM loading requires at least 3 threads" >&2; exit 1; }
workers=$threads
(( threads != 3 )) || workers=2
stream=$(((workers * 6 + 13) / 14))
coverage=$(((workers * 3 + 13) / 14))
(( stream <= 6 )) || stream=6
(( coverage <= 3 )) || coverage=3
files=$((threads / (1 + stream + coverage)))
(( files >= 1 )) || files=1
(( files <= 4 )) || files=4
# Each writer formats FASTA and starts a ByteStreamWriter for its bin.
writers=$((threads / 2))
(( writers <= 4 )) || writers=4
quickbin.sh in="$contigs" bams/*.bam out=bins t="$workers" readthreads="$files" \
  writethreads="$writers" nativebam=t nativebgzf=t nativebgzfmt=f loud=t "${memory[@]}" 2>&1 | tee quickbin.log >&2
# ClusterWriter reports actual files written in its final In/Out table.
expected=$(awk '$1=="Clusters" && NF==3 && $2=="0" && $3~/^[0-9]+$/ {print $3}' quickbin.log)
[[ $expected =~ ^[0-9]+$ ]] || { echo "QuickBin missing final cluster count" >&2; exit 1; }
shopt -s nullglob
bins=(bins/bin_*.fa)
(( ${#bins[@]} == expected )) || { echo "QuickBin reported $expected clusters, found ${#bins[@]} bin FASTAs" >&2; exit 1; }
table=$(mktemp ./quickbin.XXXXXXXX.tsv)
trap 'rm -f -- "$table"' EXIT
for f in "${bins[@]}"; do
  b=${f##*/}; b=${b%.fa}
  awk -v bin="$b" '/^>/ {sub(/^>/, ""); if (!$1) exit 1; print $1 "\t" bin; count++}
    END {if (!count) exit 1}' "$f"
done > "$table"
mv -- "$table" "$out"
