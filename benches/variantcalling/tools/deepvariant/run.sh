#!/usr/bin/env bash
# DeepVariant 1.10.0, run from the pinned image
# google/deepvariant@sha256:962e5a83b1d76aae6990625d47102785f791603f2138aa1fa9aa4fb6a2eecbe6
# (tag 1.10.0) through Docker or a local Apptainer SIF. Route: the bioconda noarch package
# deepvariant 1.10.0 does not run (it ships three wrapper scripts whose binary
# and model paths, BINARYSUB and WGSMODELSUB, are never filled in, and neither
# binaries nor models are in the package), so the image is the only working
# install. build.sh verifies the SIF or prepares the Docker image.
# Usage: run.sh <reads.bam> <ref.fa> <out.vcf> <threads>
# Flags: run_deepvariant --model_type=<model> --regions=chr20 --num_shards=<threads>.
# The model follows the PL from the @RG lines of reads.bam (read with samtools
# from the variantcalling env): PL:PACBIO gives PACBIO (HiFi), PL:ONT gives
# ONT_R104 (R10.4.1) and ILLUMINA or absent PL, gives WGS (Illumina).
# A foreground Apptainer process tree stays in the measured Slurm step.
# A Docker container sits outside the harness cgroup, so the wrapper repeats the class
# in docker flags: --cpus <threads>, --cpuset-cpus the cores of this process (the
# harness pins them with taskset), --memory and --memory-swap the memory.max of
# this process's cgroup (no swap, as in the harness). No network, and the
# container runs as the calling user. The chr20 models are not trained on chr20.
# Resource use: the harness measures only this process's cgroup, which holds the
# docker client. The wrapper therefore samples the container's own cgroup
# (memory.peak and cpu.stat) twice a second while it runs and keeps the last
# values in .nbb-container-usage.json in the working directory:
#   {"peak_rss_gb": <GiB>, "cpu_s": <CPU seconds>}
# Docker removes the container's cgroup the moment it exits, so each value is the
# last sample, at most 0.5 s before the end. The report is a requirement: when the
# container exits with 0 and no sample was read, the wrapper fails with a message
# on stderr, because the record would otherwise show only the docker client. The
# wrapper removes an old report first and keeps the container's own exit code. The
# sampler retries a container that `docker run` has not created yet for 60 s (set
# NBB_CONTAINER_START_WINDOW_S to change it) and fails with a message after that. The
# container runs without --rm and an EXIT trap removes it, also after a failure, a
# timeout or a TERM.
# Runs in the caller's cwd (runner scratch); all intermediates stay there.
set -euo pipefail

# Read all public read groups before launching a caller.
read_platform() {
  samtools view -H "$1" | awk -F '\t' '
    $1=="@RG" {
      declared=0
      for (i=2; i<=NF; ++i) if ($i ~ /^PL:/) {
        declared=1
        value=toupper(substr($i,4))
        if (value !~ /^(ILLUMINA|PACBIO|ONT)$/) {
          print "unrecognized read-group platform: " value > "/dev/stderr"; exit 1
        }
        if (pl && value != pl) {
          print "conflicting read-group platforms: " pl ", " value > "/dev/stderr"; exit 1
        }
        pl=value
      }
      if (!declared) missing=1
    }
    END {
      if (pl && missing) {print "mixed declared and missing read-group PL" > "/dev/stderr"; exit 1}
      print pl
    }'
}

# model_type <platform>: print the DeepVariant --model_type for a PL value.
model_type() {
  case "$1" in
    PACBIO) echo PACBIO ;;
    ONT) echo ONT_R104 ;;
    *) echo WGS ;;
  esac
}

# record_container_usage <container> <json>: sample the container's cgroup scope
# until it vanishes and keep the last memory.peak and cpu.stat usage_usec in <json>.
# `docker run` creates and starts the container asynchronously, so a container that
# is missing or not yet running is retried every 0.25 s for NBB_CONTAINER_START_WINDOW_S
# seconds (default 60). Only an existing container in state exited or dead counts as
# finished (no sample is possible then). A container that does not start within the
# window is an error with a message on stderr and status 1.
record_container_usage() {
  local container="$1" json="$2" window="${NBB_CONTAINER_START_WINDOW_S:-60}"
  local polls=$((window * 4)) poll inspected state pid cgroup peak usec
  for ((poll = 0; ; poll++)); do
    inspected="$(docker inspect --type container \
      -f '{{.State.Status}} {{.State.Pid}}' "$container" 2> /dev/null)" || inspected=""
    read -r state pid <<< "$inspected"
    [[ "$state" == exited || "$state" == dead ]] && return 0
    [[ "$pid" =~ ^[1-9][0-9]*$ ]] && break
    if ((poll >= polls)); then
      echo "run.sh: container $container did not start within $window s (state: ${state:-missing}), so its usage cannot be sampled" >&2
      return 1
    fi
    sleep 0.25
  done
  cgroup="/sys/fs/cgroup$(sed -n 's/^0:://p' "/proc/$pid/cgroup" 2> /dev/null || true)"
  while peak="$(cat "$cgroup/memory.peak" 2> /dev/null)" \
    && usec="$(awk '/^usage_usec/ {print $2}' "$cgroup/cpu.stat" 2> /dev/null)" \
    && [[ -n "$usec" ]]; do
    awk -v bytes="$peak" -v usec="$usec" \
      'BEGIN {printf "{\"peak_rss_gb\": %.6f, \"cpu_s\": %.3f}\n", bytes / 2^30, usec / 1e6}' \
      > "$json.tmp"
    mv "$json.tmp" "$json"
    sleep 0.5
  done
}

# require_container_usage <json>: fail unless the report holds both numbers, that
# is, unless the sampler read the container's cgroup at least once.
require_container_usage() {
  local json="$1"
  if grep -Eqs '^\{"peak_rss_gb": [0-9]+(\.[0-9]+)?, "cpu_s": [0-9]+(\.[0-9]+)?\}$' "$json"; then
    return 0
  fi
  echo "run.sh: no container usage was sampled ($json is missing or has no sample); the record would hide the container's CPU time and memory" >&2
  return 1
}

reads="$1"; ref="$2"; out="$3"; threads="$4"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envbin="$root/.pixi/envs/variantcalling/bin"
[[ -d "$envbin" ]] && PATH="$envbin:$PATH"
platform="$(read_platform "$reads")"
[[ -n "$platform" ]] || echo "no read-group PL; using Illumina (WGS)" >&2
model_type="$(model_type "$platform")"
image="google/deepvariant@sha256:962e5a83b1d76aae6990625d47102785f791603f2138aa1fa9aa4fb6a2eecbe6"
container_ref=$ref
container_reads=$reads
container_work=$PWD
if [[ -n ${NBB_DEEPVARIANT_SIF:-} ]]; then
  [[ $NBB_DEEPVARIANT_SIF == /*.sif && -f $NBB_DEEPVARIANT_SIF ]] || {
    echo "DeepVariant requires a local prepared SIF" >&2
    exit 1
  }
  container_ref=/inputs/ref.fa
  container_reads=/inputs/reads.bam
  container_work=/work
fi
caller=(
  /opt/deepvariant/bin/run_deepvariant --model_type="$model_type"
  --ref="$container_ref" --reads="$container_reads" --regions=chr20
  --output_vcf="$container_work/deepvariant.vcf.gz" --num_shards="$threads"
  --intermediate_results_dir="$container_work/deepvariant_tmp"
)
mkdir -p home
if [[ -n ${NBB_DEEPVARIANT_SIF:-} ]]; then
  # Apptainer's default site binds include shared project storage. Supply only
  # the contract files and work directory, without inherited bind overrides.
  apptainer=$(command -v apptainer)
  container_tmp=$(mktemp -d "$PWD/.deepvariant-tmp.XXXXXXXX")
  trap 'rm -rf -- "$container_tmp"' EXIT
  env -i PATH=/usr/bin:/bin HOME="$PWD/home" "$apptainer" exec \
    --containall --cleanenv --no-mount bind-paths,home,cwd,hostfs,tmp \
    --net --network none --pwd /work --env TMPDIR=/tmp,TMP=/tmp,TEMP=/tmp \
    --bind "$reads:$container_reads:ro" --bind "$reads.bai:$container_reads.bai:ro" \
    --bind "$ref:$container_ref:ro" --bind "$ref.fai:$container_ref.fai:ro" \
    --bind "$container_tmp:/tmp:rw" --bind "$PWD:/work:rw" "$NBB_DEEPVARIANT_SIF" \
    /usr/bin/env HOME=/work/home "${caller[@]}"
else
  cpuset="$(awk '/^Cpus_allowed_list:/ {print $2}' /proc/self/status)"
  cgroup="/sys/fs/cgroup$(sed -n 's/^0:://p' /proc/self/cgroup)"
  memory="$(cat "$cgroup/memory.max")"
  limits=(--cpus "$threads" --cpuset-cpus "$cpuset")
  [[ "$memory" != max ]] && limits+=(--memory "$memory" --memory-swap "$memory")
  name="nbb-deepvariant-$$"
  usage="$PWD/.nbb-container-usage.json"
  rm -f "$usage" "$usage.tmp"
  sampler=""
  cleanup() {
    local status=$?
    docker rm -f "$name" > /dev/null 2>&1 || true
    [[ -z "$sampler" ]] || wait "$sampler" 2> /dev/null || true
    exit "$status"
  }
  trap cleanup EXIT
  trap 'exit 143' TERM INT
  docker run --init --name "$name" --network none "${limits[@]}" \
    --user "$(id -u):$(id -g)" -e HOME="$PWD/home" \
    -v "$(dirname "$reads"):$(dirname "$reads"):ro" \
    -v "$(dirname "$ref"):$(dirname "$ref"):ro" \
    -v "$PWD:$PWD" -w "$PWD" "$image" \
    "${caller[@]}" &
  container_job=$!
  record_container_usage "$name" "$usage" &
  sampler=$!
  container_status=0
  wait "$container_job" || container_status=$?
  # A failed container may never have started (docker run exits 125 at once): stop the
  # sampler instead of letting it wait out its startup window.
  [[ "$container_status" -eq 0 ]] || kill "$sampler" 2> /dev/null || true
  wait "$sampler" || true
  [[ "$container_status" -eq 0 ]] || exit "$container_status"
  require_container_usage "$usage"
fi
gzip -dc deepvariant.vcf.gz > deepvariant.vcf
mv deepvariant.vcf "$out"
