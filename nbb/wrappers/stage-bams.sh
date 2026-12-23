#!/usr/bin/env bash
# Stage a fresh manifest in order, including either spelling of each index.
set -euo pipefail
manifest=$1
mkdir bams
count=0
if [[ $manifest != - ]]; then
    directory=$(cd "$(dirname "$manifest")" && pwd)
    while IFS= read -r line || [[ -n $line ]]; do
        [[ -n $line && $line != - ]] || continue
        [[ $line == *.bam ]] || { echo "expected .bam manifest entry: $line" >&2; exit 1; }
        src="$directory/$line"
        [[ -f $src ]] || { echo "missing BAM: $src" >&2; exit 1; }
        printf -v dest 'bams/%06d_%s' "$count" "${line##*/}"
        ln -s "$src" "$dest"
        for ext in bai csi; do
            for index in "$src.$ext" "${src%.bam}.$ext"; do
                if [[ -f $index ]]; then
                    ln -s "$index" "$dest.$ext"
                    break
                fi
            done
        done
        count=$((count + 1))
    done < "$manifest"
fi
(( count > 0 )) || { echo "dataset ships no BAMs" >&2; exit 1; }
