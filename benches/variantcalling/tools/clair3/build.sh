#!/usr/bin/env bash
# Benchmark startup only reads the installed realigners.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
prefix=$(cd "$here/../../../.." && pwd)/.pixi/envs/variantcalling-clair3
if ! "$prefix/bin/python" -IB - "$prefix/bin/preprocess/realign" <<'VERIFY'
import ctypes
import sys
from pathlib import Path

directory = Path(sys.argv[1])
realigner = ctypes.CDLL(str(directory / "realigner"))
realigner.realign_reads
realigner.free_memory
ctypes.CDLL(str(directory / "debruijn_graph")).get_consensus
VERIFY
then
  echo "Clair3 realigner verification failed. During environment setup run bash $here/setup-realigners.sh" >&2
  exit 1
fi
