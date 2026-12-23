#!/usr/bin/env bash
# Build MetaGeneMark-2 from GitHub at one pinned commit (there is no
# release and no conda package). Needs network access and the pixi env
# genecalling (g++, boost, git, perl). The result is bin/metagenemark2/
# {gmhmmp2,run_mgm2.pl,mgm2_11.mod,mgm2_4.mod}; an existing build of
# the same commit is kept. The upstream Makefile links statically against
# system boost, so the objects are compiled here against the env's boost.
# Licence of MetaGeneMark-2: CC BY-NC-SA 4.0.
set -euo pipefail
commit=4bc3434897597cfea56e7e094bbba2eb6d0001bd
repo=https://github.com/gatech-genemark/MetaGeneMark-2
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../../../.." && pwd)"
env="$root/.pixi/envs/genecalling"
PATH="$env/bin:$PATH"
build="$root/bin/metagenemark2"
if [[ -x "$build/gmhmmp2" && "$(cat "$build/COMMIT" 2>/dev/null)" == "$commit" ]]; then
  echo "metagenemark2 $commit already built"
  exit 0
fi
rm -rf "$build"
mkdir -p "$build/source"
git -C "$build/source" init -q
git -C "$build/source" fetch -q --depth 1 "$repo" "$commit"
git -C "$build/source" checkout -q FETCH_HEAD
[[ "$(git -C "$build/source" rev-parse HEAD)" == "$commit" ]]
cd "$build/source/src"
objects=()
for src in main data_2 model_2 parameter_parser_2 parameters_2 pset_2 \
    sequence_file_2 sequence_map_2 settings_2 evidence_2 site_2 output_2 \
    multi_shift_site; do
  g++ -c -O2 -I. -I"$env/include" -o "$src.o" "$src.cpp"
  objects+=("$src.o")
done
g++ -o gmhmmp2 "${objects[@]}" -L"$env/lib" -Wl,-rpath,"$env/lib" \
  -lboost_program_options -lboost_iostreams -lm
cp gmhmmp2 run_mgm2.pl mgm2_11.mod mgm2_4.mod "$build/"
echo "$commit" > "$build/COMMIT"
rm -rf "$build/source"
echo "built metagenemark2 $commit"
