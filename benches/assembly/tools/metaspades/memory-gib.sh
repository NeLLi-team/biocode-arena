#!/usr/bin/env bash
set -eu
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
limit=$(bash "$root/nbb/wrappers/memory-bytes.sh" "$@")
gib=$((limit / 1073741824))
if (( limit > 0 && gib == 0 )); then
  echo "memory cap too small for metaSPAdes (< 1 GiB)" >&2
  exit 1
fi
printf '%s\n' "$gib"
