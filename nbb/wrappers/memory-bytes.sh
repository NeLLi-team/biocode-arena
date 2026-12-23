#!/usr/bin/env bash
# Zero denotes no visible finite cgroup v2 limit.
set -eu
membership=${1:-/proc/self/cgroup}
mount=${2:-/sys/fs/cgroup}
relative=$(sed -n 's/^0:://p' "$membership")
minimum=${NBB_HOST_MEMORY_BYTES:-0}
[[ $minimum =~ ^(0|[1-9][0-9]*)$ ]] || { echo "invalid host memory limit" >&2; exit 1; }
while [[ $relative == /* ]]; do
    file="$mount${relative%/}/memory.max"
    if [[ -r $file ]]; then
        bytes=$(<"$file")
        if [[ $bytes =~ ^[1-9][0-9]*$ ]] && (( minimum == 0 || bytes < minimum )); then
            minimum=$bytes
        fi
    fi
    [[ $relative != / ]] || break
    relative=${relative%/*}
    relative=${relative:-/}
done
printf '%s\n' "$minimum"
