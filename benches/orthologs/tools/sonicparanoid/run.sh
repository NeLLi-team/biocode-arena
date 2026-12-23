#!/usr/bin/env bash
# Wrapper for sonicparanoid on the orthologs benchmark.
# Usage: run.sh <proteomes.tar> <out.tsv> <threads>
# Pinned implementation digests (change with any adapter edit so wrapper_sha256 tracks behavior):
# arena_input.py: 4c2566d45adae6897c9f6adbde825182fb2e28bb170589871b167d34282355ce
# infer.py: eff310c690a5f3e68c84d9de68ede1031f77800d9c54d4e305ab73165a4c138b
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
bench="$(cd "$here/../.." && pwd)"
root="$(cd "$bench/../.." && pwd)"
envs="${NBB_ORTHOLOGS_ENVS_ROOT:-$root/.pixi/envs}"
python="$envs/default/bin/python"
[[ -x "$python" ]] || python="$(command -v python3)"
exec "$python" "$bench/arena_input.py" run "sonicparanoid" "$1" "$2" "$3"
