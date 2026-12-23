#!/usr/bin/env bash
# Install once per site. A benchmark build only verifies the sealed runtime.
set -euo pipefail
umask 077
env_name=$1
lock=$2
root="$(cd "$(dirname "$0")/../.." && pwd)"
prefix="$root/.pixi/envs/$env_name"
parent=${NBB_DGF_RUNTIME:?Set NBB_DGF_RUNTIME to a dedicated absolute path}
[[ "$parent" = /* && "$parent" != / ]]
bundle="$parent/$env_name"
[[ ! -L "$bundle" ]]
dg=371b506106b9a0fb849e76d825250a3775036245
bio=7606c5b1337536f0d6131a0e996e2f55a68c5487

identity() {
  printf '%s\n' "$env_name" "$dg" "$bio"
  sha256sum "$0" "$lock" "$root/pixi.lock" | cut -d ' ' -f1
}
verify() {
  cmp <(identity) "$bundle/identity"
  (cd "$bundle" && sha256sum --quiet --check SHA256SUMS && sha256sum SHA256SUMS)
  echo "Verified DeepGeneFinder $dg ($env_name)"
}
if [[ -e "$bundle" ]]; then
  verify
  exit 0
fi
mkdir -p -- "$(dirname "$bundle")"
exec 9>"$bundle.lock"
flock 9
if [[ -e "$bundle" ]]; then
  verify
  exit 0
fi
stage=$(mktemp -d "$bundle.build.XXXXXXXX")
trap 'rm -rf -- "$stage"' EXIT
dst="$stage/runtime"
mkdir -p "$dst"/{src,packages,models/genemodel} "$stage"/{dg,bio}
fetch() {
  local target=$1 url=$2 sha=$3
  curl --proto '=https' --proto-redir '=https' -fsSL --retry 3 "$url" -o "$stage/$target.tar.gz"
  printf '%s  %s\n' "$sha" "$stage/$target.tar.gz" | sha256sum --check --status
  tar --no-same-owner --no-same-permissions -xzf "$stage/$target.tar.gz" \
    -C "$stage/$target" --strip-components=1
}
fetch dg "https://codeload.github.com/burstein-lab/DeepGeneFinder/tar.gz/$dg" \
  6f11e0eb3b26a0dff7e9e8cba2dd8ff26dd796ba72e1e155adbe84ba095dc0c6
fetch bio "https://codeload.github.com/nuniz/BioEnc/tar.gz/$bio" \
  3e0b4ee9854354f2d26b09e74d19f097fda4f660c5431398b553884c5931d953

# The flat binary reranker is sufficient. Never stage the pickle fallback.
cp -R "$stage/dg"/{gene_finder,pyproject.toml,LICENSE} "$dst/src/"
cp "$stage/dg/models/LICENSE.md" "$dst/models/"
cp -R "$stage/dg/models/genemodel/lean_cl1_edge."{pt,reranker.bin,thresholds.json,partial} "$dst/models/genemodel/"
sed -n -E 's@  \./genemodel/(lean_cl1_edge\.(pt|reranker\.bin|thresholds\.json|partial/.*))$@  models/genemodel/\1@p' \
  "$stage/dg/models/MANIFEST.sha256" > "$dst/models.sha256"
[[ $(wc -l < "$dst/models.sha256") == 6 ]]
(cd "$dst" && sha256sum --quiet --check models.sha256)

uv --no-config pip install --python "$prefix/bin/python" --target "$dst/packages" \
  --only-binary=:all: --no-deps --require-hashes --link-mode copy \
  --index-url https://pypi.org/simple -r "$lock"
cp -R "$stage/bio/bioenc" "$dst/packages/"
cp "$stage/bio/LICENSE" "$dst/packages/bioenc/"
# Use the site's portable instruction set across heterogeneous CPU nodes.
g++ --version > "$dst/compiler.txt"
g++ -std=c++17 -O3 -fopenmp -shared -fPIC -fvisibility=hidden \
  -Wl,-rpath,"$(realpath "$prefix/lib")" \
  -I"$prefix/include/python3.12" -I"$prefix/include" -I"$stage/bio/src" \
  "$stage/bio/src/bindings.cpp" -o "$dst/packages/bioenc/_bioenc.so"
identity > "$dst/identity"
(cd "$dst" && find src packages models identity models.sha256 compiler.txt -type f -print0 \
  | LC_ALL=C sort -z | xargs -0 sha256sum > SHA256SUMS)
mv -T -- "$dst" "$bundle"
verify
