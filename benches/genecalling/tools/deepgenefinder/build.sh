#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
exec bash "$root/nbb/wrappers/deepgenefinder-build.sh" binning-cpu "$root/nbb/wrappers/deepgenefinder.lock"
