#!/usr/bin/env bash
# Wrapper for deepclust-direct on the orthologs benchmark.
# Usage: run.sh <proteomes.tar> <out.tsv> <threads>
# Pinned implementation digests (change with any adapter edit so wrapper_sha256 tracks behavior):
# arena_input.py: 4c2566d45adae6897c9f6adbde825182fb2e28bb170589871b167d34282355ce
# cluster_workflow.py: e1256615a76f9ad9cddf33e32527187f29e33bfb6699a6585f42fe6778b0a75d
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
bench="$(cd "$here/../.." && pwd)"
root="$(cd "$bench/../.." && pwd)"
envs="${NBB_ORTHOLOGS_ENVS_ROOT:-$root/.pixi/envs}"
python="$envs/default/bin/python"
[[ -x "$python" ]] || python="$(command -v python3)"
exec "$python" "$bench/arena_input.py" run "deepclust-direct" "$1" "$2" "$3"
