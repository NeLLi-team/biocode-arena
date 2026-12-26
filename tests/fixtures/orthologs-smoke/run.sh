#!/usr/bin/env bash
# Exercise the sandbox and scorer with one singleton group per protein.
set -euo pipefail
tar -xOf "$1" | awk '/^>/ {printf "g%d\t%s\n", ++n, substr($1,2)}' > "$2"
