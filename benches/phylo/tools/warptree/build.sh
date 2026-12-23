#!/usr/bin/env bash
# Build warptree 0.1.0 from the pinned release source snapshot.
set -euo pipefail

root="$(cd "$(dirname "$0")/../../../.." && pwd)"
work="${NBB_WORK:-$root/work}"
commit="807bd39949982e4080382b6f87ca88b09cb065a1"
archive="$root/artifacts/sources/warptree-807bd399.tar"
[[ -f "$archive" ]] || archive="$root/bin/sources/warptree-807bd399.tar"
archive_sha="df6ffe40b259468846e7a742070d1f4221b0f18c0dc1a818d78eb76c5105c27b"
source_sha="d5317e320baf67ac60e51a21399448e51b940cad63d1de6b93d4e07a6382f7a4"
build="$work/build/warptree-807bd399-df6ffe40"
binary="$build/warptree"
checksum="$build/warptree.sha256"
receipt="$build/RECEIPT.txt"
nvcc="$root/.pixi/envs/agent/bin/nvcc"
arch="-gencode arch=compute_80,code=sm_80 -gencode arch=compute_86,code=sm_86 -gencode arch=compute_120,code=sm_120 -gencode arch=compute_120,code=compute_120"

[[ -s "$archive" ]] || {
  echo "error: missing pinned source archive $archive" >&2
  echo "create it with: git -C $root/../warptree archive --format=tar --prefix=warptree-807bd399/ $commit -o $archive" >&2
  exit 1
}
[[ "$(sha256sum "$archive" | awk '{print $1}')" == "$archive_sha" ]] || {
  echo "error: source archive checksum differs for $archive" >&2
  exit 1
}
[[ -x "$nvcc" ]] || {
  echo "error: CUDA compiler missing at $nvcc; install the harness agent environment" >&2
  exit 1
}

if [[ -x "$binary" && -s "$checksum" && -s "$receipt" ]] &&
   (cd "$build" && sha256sum --check --status warptree.sha256) &&
   grep -qx "source_commit=$commit" "$receipt" &&
   grep -qx "source_archive_sha256=$archive_sha" "$receipt" &&
   grep -Fqx "cuda_arch=$arch" "$receipt" &&
   [[ "$("$binary" --version)" == "warptree 0.1.0" ]]; then
  echo "reusing $binary"
  exit 0
fi

mkdir -p "$work/build" "$build"
stage="$(mktemp -d "$work/build/.warptree-807bd399.XXXXXX")"
cleanup() { rm -rf -- "$stage"; }
trap cleanup EXIT
tar -xf "$archive" -C "$stage" --strip-components=1
actual_source_sha="$(cd "$stage" && find . -type f -print0 | LC_ALL=C sort -z | xargs -0 sha256sum | sha256sum | awk '{print $1}')"
[[ "$actual_source_sha" == "$source_sha" ]] || {
  echo "error: extracted source checksum differs for commit $commit" >&2
  exit 1
}

PATH="$root/.pixi/envs/agent/bin:$PATH" NVCC="$nvcc" WARPTREE_ARCH="$arch" \
  bash "$stage/scripts/build.sh"
install -m 755 "$stage/bin/warptree" "$binary"
(cd "$build" && sha256sum warptree > warptree.sha256)
{
  printf 'version=0.1.0\nsource_commit=%s\n' "$commit"
  printf 'source_archive_sha256=%s\nsource_tree_sha256=%s\n' "$archive_sha" "$source_sha"
  printf 'cuda_arch=%s\n' "$arch"
  printf 'binary_sha256=%s\n' "$(sha256sum "$binary" | awk '{print $1}')"
} > "$receipt"
"$binary" --version
