#!/usr/bin/env bash
# SupAlign 0.1.1 at 55ec0d74a8a88829165983f913376877bc09667e.
set -euo pipefail
adapter=$(cd "$(dirname "$0")/.." && pwd)/supalign-run.sh
test "$(sha256sum "$adapter" | cut -d' ' -f1)" = "2f2254d35e69971159538b55994ec36ce4a3046d52b57d6527eb57825ad1eec0"
exec bash "$adapter" "teacher-gpu" "$@"
