#!/usr/bin/env bash
# Build the Clair3 read realigner that the Illumina full-alignment model needs.
# The bioconda clair3 2.0.3 package ships the realigner as sources only, leaves
# out ssw_cpp.cpp and ssw_cpp.h, and the upstream v2.0.3 realigner.cpp declares
# `static void free_memory` inside extern "C", so the symbol is not exported and
# RealignReads.py dies on it. Without a realigner Clair3 stops after its
# pileup model and writes pileup calls only. This script
#   1. downloads the two missing files from the v2.0.3 tag, SHA-256 checked,
#   2. drops `static` from free_memory (the only change to upstream code),
#   3. compiles realigner and debruijn_graph with the env compilers and the
#      upstream flags (Clair3 Dockerfile) into the env's preprocess/realign.
set -euo pipefail
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envdir="$root/.pixi/envs/variantcalling-clair3"
target="$envdir/bin/preprocess/realign"
if bash "$(dirname "$0")/build.sh" 2>/dev/null; then exit 0; fi
cxx="$envdir/bin/x86_64-conda-linux-gnu-g++"
url="https://raw.githubusercontent.com/HKU-BAL/Clair3/v2.0.3/preprocess/realign"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
cd "$work"
cp "$target"/*.cpp "$target"/*.c "$target"/*.h .
curl -fsSL -O "$url/ssw_cpp.cpp" -O "$url/ssw_cpp.h"
sha256sum -c - <<'SUMS'
0c8f5bafc691c442e718ea0b0f89524111ca2c95ee8c45114046a4c441abee2b  ssw_cpp.cpp
34b1d59691ec74f2511a2d122a7ff21539478ac67ad14b2ed9a9d3860ebc7770  ssw_cpp.h
SUMS
sed -i 's/static void free_memory/void free_memory/' realigner.cpp
"$cxx" -std=c++14 -O1 -shared -fPIC -o realigner ssw_cpp.cpp ssw.c realigner.cpp
"$cxx" -std=c++11 -shared -fPIC -O3 -I"$envdir/include" -o debruijn_graph debruijn_graph.cpp
cp realigner debruijn_graph "$target/"
bash "$root/benches/variantcalling/tools/clair3/build.sh"
