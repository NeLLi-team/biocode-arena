#!/usr/bin/env bash
# Usage: run.sh <msa.fasta> <out.nwk> <threads>
set -euo pipefail
msa="$1"; out="$2"; threads="$3"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
work="${NBB_WORK:-$root/work}"
binary="$work/build/warptree-807bd399-df6ffe40/warptree"
[[ -x "$binary" ]] || {
  echo "error: $binary is missing; run this tool's build.sh through the harness" >&2
  exit 1
}
exec "$binary" -s "$msa" -o "$out" -T "$threads"
