#!/usr/bin/env bash
# Fetch the Balrog model repository at one pinned commit. Balrog (bioconda
# 0.5.1) downloads Markusjsommer/balrog_models from GitHub at run time; this
# keeps a verified copy so the weights cannot change under a pinned Balrog.
# Needs network access and the pixi env genecalling (git). The result is
# bin/balrog/Markusjsommer_balrog_models_main/, captured by run-pinned.sh.
set -euo pipefail
commit=34d46832e56ee81baec1a36b95ebe454bf874aca
repo=https://github.com/Markusjsommer/balrog_models
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../../../.." && pwd)"
PATH="$root/.pixi/envs/genecalling/bin:$PATH"
build="$root/bin/balrog"
models="$build/Markusjsommer_balrog_models_main"
if [[ -f "$models/weights/geneTCN.pt" && "$(cat "$build/COMMIT" 2>/dev/null)" == "$commit" ]]; then
  echo "balrog models $commit already fetched"
  exit 0
fi
rm -rf "$build"
mkdir -p "$models"
git -C "$models" init -q
git -C "$models" fetch -q --depth 1 "$repo" "$commit"
git -C "$models" checkout -q FETCH_HEAD
[[ "$(git -C "$models" rev-parse HEAD)" == "$commit" ]]
rm -rf "$models/.git"
echo "$commit" > "$build/COMMIT"
echo "fetched balrog models $commit"
