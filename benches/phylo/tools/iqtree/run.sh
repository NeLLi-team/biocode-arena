#!/usr/bin/env bash
# Tier 2 full-ML ceiling. Use only public locus coordinates.
set -euo pipefail
msa=$1; out=$2; threads=$3
root=$(cd "$(dirname "$0")/../../../.." && pwd)
type=$(awk -f "$root/nbb/wrappers/alphabet.awk" "$msa")
seqtype=DNA
[[ $type == aa ]] && seqtype=AA
partitions=()
loci=$(dirname "$msa")/loci.tsv
if [[ -f $loci ]]; then
    # Numbered charset identifiers allow arbitrary public locus labels.
    width=$(awk '/^>/ && ++n>1 {exit} !/^>/ {gsub(/[[:space:]]/, ""); width+=length}
                     END {print width+0}' "$msa")
    awk -v width="$width" -F '\t' '
      BEGIN { print "#nexus\nbegin sets;" }
      NR==1 { if ($0 != "locus\tstart\tend") exit 1; next }
      { if (NF!=3 || $1=="" || names[$1]++ || $2!~/^[0-9]+$/ || $3!~/^[0-9]+$/ ||
            $2+0!=stop+1 || $3+0<$2+0) exit 1
        printf "  charset locus%d = %d-%d;\n", NR-1, $2, $3; stop=$3 }
      END { if (NR<2 || stop!=width) exit 1; print "end;" }
    ' "$loci" > partitions.nex
    partitions=(-p partitions.nex)
fi
bin="$root/.pixi/envs/phylo/bin/iqtree3"; [[ -x $bin ]] || bin=iqtree3
"$bin" -s "$msa" -st "$seqtype" -m MFP -T "$threads" -seed 1729 --prefix "$out.work" -redo -quiet "${partitions[@]}"
cp "$out.work.treefile" "$out"
