#!/usr/bin/env bash
# Verify the prepared Apptainer image or prepare the pinned Docker image.
# The harness runs this before each evaluation and keeps it out of the timed run.
set -euo pipefail
image="google/deepvariant@sha256:962e5a83b1d76aae6990625d47102785f791603f2138aa1fa9aa4fb6a2eecbe6"
if [[ -n ${NBB_DEEPVARIANT_SIF:-} ]]; then
  sif=$NBB_DEEPVARIANT_SIF
  [[ $sif == /*.sif && -f $sif && -f ${sif%.sif}.oci && -f $sif.sha256 ]] || {
    echo "DeepVariant requires an absolute local SIF and its .oci and .sif.sha256 receipts" >&2
    exit 1
  }
  [[ $(<"${sif%.sif}.oci") == "docker://$image" ]] || {
    echo "DeepVariant SIF has a different OCI source" >&2
    exit 1
  }
  # Compare against the named SIF; a receipt for some other file cannot pass.
  sum=$(sha256sum -- "$sif")
  [[ $(<"$sif.sha256") == "${sum%% *}  ${sif##*/}" ]] || {
    echo "DeepVariant SIF checksum differs from its operator receipt" >&2
    exit 1
  }
  definition=$(apptainer inspect --deffile "$sif")
  if ! awk -v expected="$image" '
      tolower($1) == "bootstrap:" { bootstrap++; docker = NF == 2 && $2 == "docker" }
      tolower($1) == "from:" { from++; pinned = NF == 2 && $2 == expected }
      END { exit !(bootstrap == 1 && docker && from == 1 && pinned) }
    ' <<< "$definition"; then
    echo "DeepVariant SIF definition does not name the pinned Docker source" >&2
    exit 1
  fi
  printf 'DeepVariant OCI %s; SIF SHA-256 %s\n' "$image" "${sum%% *}"
  exit 0
fi
docker image inspect "$image" > /dev/null 2>&1 || docker pull "$image"
