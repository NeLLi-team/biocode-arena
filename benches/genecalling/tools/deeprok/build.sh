#!/usr/bin/env bash
# Fetch the pinned source and verify the model before allowing inference.
set -euo pipefail
commit=c2cbb3101005eff5d32f58b5107b9a21a573c2e7
repo=https://github.com/susanxu3/deeprok
model_sha=7081f5ad1b153860cea23d83966f9a8547abe1cd1d008eacecbbfdf104a940fd
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
build="$root/bin/deeprok"
check_model() {
  (cd "$1" && printf '%s  src/deeprok/data/model.pt\n' "$model_sha" | sha256sum -c --status)
}
if [[ -f "$build/COMMIT" && "$(<"$build/COMMIT")" == "$commit" ]] && check_model "$build"; then
  echo "deeprok $commit already fetched"
  exit 0
fi
mkdir -p "$root/bin"
# Both presets install the same source tree.
exec 9>"$root/bin/.deeprok-build.lock"
flock 9
if [[ -f "$build/COMMIT" && "$(<"$build/COMMIT")" == "$commit" ]] && check_model "$build"; then
  echo "deeprok $commit already fetched"
  exit 0
fi
stage="$(mktemp -d "$root/bin/.deeprok.XXXXXXXX")"
trap 'rm -rf -- "$stage"' EXIT
git -C "$stage" init -q
git -C "$stage" fetch -q --depth 1 "$repo" "$commit"
git -C "$stage" checkout -q --detach FETCH_HEAD
[[ "$(git -C "$stage" rev-parse HEAD)" == "$commit" ]]
check_model "$stage" || { echo "deeprok model checksum mismatch" >&2; exit 1; }
rm -rf -- "$stage/.git"
printf '%s\n' "$commit" > "$stage/COMMIT"
rm -rf -- "$build"
mv -- "$stage" "$build"
echo "fetched deeprok $commit"
