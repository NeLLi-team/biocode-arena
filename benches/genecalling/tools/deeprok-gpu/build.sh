#!/usr/bin/env bash
# Share the pinned DeeProk source and model checkpoint with the CPU launcher.
set -euo pipefail
exec "$(dirname "$0")/../deeprok/build.sh"
