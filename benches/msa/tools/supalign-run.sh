#!/usr/bin/env bash
# SupAlign 0.1.1. The Arena runner times the sandbox and both model and aligner steps.
set -euo pipefail
mode=${1:?missing SupAlign mode}
root=$(cd "$(dirname "$0")/../../.." && pwd)
python=$root/.pixi/envs/default/bin/python
bundle=$("$python" -I -B -c '
import sys
from pathlib import Path
root = Path(sys.argv[1])
sys.path.insert(0, str(root))
from nbb.paths import supalign_bundle
print(supalign_bundle(root).resolve(strict=True))
' "$root")
manifest_hash=$(sha256sum < "$bundle/SHA256SUMS" | cut -d' ' -f1)
case "$manifest_hash" in
    f63e7d39955b6538a7904e865633f65607586fc753d2bb0065ae4e4b1af876ab|e65320750e76904e8b2e6e33273413f390e714b93ab877c7737da02f3d556156) ;;
    *) echo "Unrecognized SupAlign 0.1.1 bundle manifest: $manifest_hash" >&2; exit 1 ;;
esac
binary_hash=$(sha256sum < "$bundle/bin/supalign" | cut -d' ' -f1)
test "$binary_hash" = "$(awk '$2 == "bin/supalign" {print $1}' "$bundle/SHA256SUMS")"
printf 'SupAlign bundle_sha256=%s binary_sha256=%s\n' "$manifest_hash" "$binary_hash" >&2
if [[ $mode == verify ]]; then
    cd "$bundle"
    sha256sum --strict --quiet -c SHA256SUMS
    asset_dirs=(bin ml head student student-base teacher-base)
    test -z "$(find "${asset_dirs[@]}" ! -type f ! -type d -print -quit)"
    asset_files=$(find "${asset_dirs[@]}" -type f -printf '.' | wc -c)
    listed=$(awk '$2 ~ /^(bin|ml|head|student|student-base|teacher-base)\// {n++} END{print n+0}' SHA256SUMS)
    test "$asset_files" -eq "$listed"
    cmp pixi-runtime.json env/conda-meta/pixi
    sha256sum --strict --quiet -c provenance/environment-files.sha256
    files=$(find -H env -type f -printf '.' | wc -c)
    test "$files" -eq "$(wc -l < provenance/environment-files.sha256)"
    find -H env -type l -printf '%p\t%l\n' | LC_ALL=C sort | cmp - provenance/environment-links.tsv
    exit 0
fi
input=$(realpath "$2")
output=$(realpath -m "$3")
threads=$4
scratch=$(mktemp -d "$PWD/supalign.XXXXXXXX")
trap 'rm -rf -- "$scratch"' EXIT
device=
run_sandbox() {
    "$python" -I -B -c '
import os
import sys
root, device, *args = sys.argv[1:]
sys.path.insert(0, root)
from nbb.sandbox import gpu_bwrap_args, sandbox_base
argv = [*sandbox_base(), *gpu_bwrap_args(device or None), *args]
os.execvp(argv[0], argv)
' "$root" "$device" "$@"
}
args=(--chdir /tmp --setenv HOME /tmp --setenv PATH /usr/bin:/bin
      --ro-bind "$bundle/bin/supalign" /tools/supalign
      --ro-bind "$input" /input.fa --bind "$scratch" /output)
if [[ $mode == cpu ]]; then
    run_sandbox "${args[@]}" -- /tools/supalign /input.fa /output/result.afa --threads "$threads"
else
    device=${CUDA_VISIBLE_DEVICES:?the Arena runner must select one GPU}
    prefix=$(realpath "$bundle/env")
    args+=(--ro-bind "$bundle/ml" /opt/supalign/ml --ro-bind "$prefix" /env
           --ro-bind "$prefix" "$prefix" --ro-bind-try /etc/ld.so.cache /etc/ld.so.cache
           --setenv HF_HUB_OFFLINE 1
           --setenv TRANSFORMERS_OFFLINE 1 --setenv OMP_NUM_THREADS "$threads"
           --setenv MKL_NUM_THREADS "$threads" --setenv OPENBLAS_NUM_THREADS "$threads"
           --setenv PYTHONDONTWRITEBYTECODE 1)
    if [[ $mode == teacher-gpu ]]; then
        args+=(--ro-bind "$bundle/teacher-base" /encoder --ro-bind "$bundle/head" /head
               --setenv SUPALIGN_ESM2_650M /encoder)
        run_sandbox "${args[@]}" -- /bin/bash -eu -c '
            /env/bin/python /opt/supalign/ml/embed_fasta.py /input.fa /tmp/family.semb --head /head --device cuda
            exec /tools/supalign /input.fa /output/result.afa --threads "$1" --emb /tmp/family.semb
        ' _ "$threads"
    elif [[ $mode == student-gpu ]]; then
        args+=(--ro-bind "$bundle/student" /student
               --ro-bind "$bundle/student-base" /tmp/data/train/hf/esm2_t12_35M_UR50D)
        run_sandbox "${args[@]}" -- /bin/bash -eu -c '
            mkdir -p /tmp/cohort/inputs/item/family
            ln -s /input.fa /tmp/cohort/inputs/item/family/in.fasta
            echo "{\"families\":[{\"dataset\":\"arena\",\"key\":\"item\",\"family\":\"family\"}]}" > /tmp/cohort/manifest.json
            /env/bin/python -c "import runpy, sys, torch; assert torch.cuda.is_available() and torch.cuda.device_count() == 1; print(torch.cuda.get_device_name(0), flush=True); sys.argv = sys.argv[1:]; runpy.run_path(sys.argv[0], run_name=\"__main__\")" /opt/supalign/ml/export_emb.py --student /student --cohort /tmp/cohort --datasets arena --out /tmp/emb
            exec /tools/supalign /input.fa /output/result.afa --threads "$1" --emb /tmp/emb/item.semb --params /student/student-esm35.sesp.params
        ' _ "$threads"
    else
        exit 2
    fi
fi
mv "$scratch/result.afa" "$output"
