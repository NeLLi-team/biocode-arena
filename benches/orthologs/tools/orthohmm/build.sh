#!/usr/bin/env bash
# Run on the measurement CPU before freezing the checkout for a pinned run.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../../../.." && pwd)
prefix="${NBB_ORTHOLOGS_ENVS_ROOT:-$root/.pixi/envs}/orthologs-orthohmm"
export PYTHONDONTWRITEBYTECODE=1
exec "$prefix/bin/python" "$here/extensions.py" build "$prefix"
