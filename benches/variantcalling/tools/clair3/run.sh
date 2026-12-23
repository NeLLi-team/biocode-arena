#!/usr/bin/env bash
# Clair3 2.0.3 (bioconda, pixi env variantcalling-clair3: Clair3 needs python
# 3.11 and cannot share the harness python), a model bundled with the package,
# default settings.
# Usage: run.sh <reads.bam> <ref.fa> <out.vcf> <threads>
# Flags: --platform=<platform> --model_path=<env>/bin/models/<model> --ctg_name=chr20
# --threads=<threads> --sample_name=S. The merged pileup and full-alignment call
# set (merge_output.vcf.gz, PASS and LowQual records) is decompressed to the
# output. The pre-trained models hold chr20 out of training.
# Platform and model follow the PL from the @RG lines of reads.bam (read with
# samtools from the Clair3 env):
#   PL:PACBIO  hifi / hifi_sequel2. The HiFi panel uses PacBio Sequel II
#              chemistry 2.0 reads; hifi_sequel2 is the bundled Sequel II model.
#              The bundle also holds hifi_revio (Revio) and a plain hifi.
#   PL:ONT     ont / r1041_e82_400bps_sup_v500. The ONT panel uses R10.4.1
#              Kit 14 reads basecalled with Dorado v5.0.0 SUP (5 kHz).
#   ILLUMINA or absent  ilmn / ilmn (Illumina).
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

# model_setting <platform>: print "<--platform value> <model directory>" for a PL value.
model_setting() {
  case "$1" in
    PACBIO) echo "hifi hifi_sequel2" ;;
    ONT) echo "ont r1041_e82_400bps_sup_v500" ;;
    *) echo "ilmn ilmn" ;;
  esac
}

reads="$1"; ref="$2"; out="$3"; threads="$4"
root="$(cd "$(dirname "$0")/../../../.." && pwd)"
envdir="$root/.pixi/envs/variantcalling-clair3"
[[ -d "$envdir" ]] && PATH="$envdir/bin:$PATH"
read_group_platform="$(read_platform "$reads")"
[[ -n "$read_group_platform" ]] || echo "no read-group PL; using Illumina (ilmn)" >&2
read -r platform model <<< "$(model_setting "$read_group_platform")"
run_clair3.sh --bam_fn="$reads" --ref_fn="$ref" --threads="$threads" \
  --platform="$platform" --model_path="$envdir/bin/models/$model" \
  --output="$PWD/clair3" --ctg_name=chr20 --sample_name=S
gzip -dc clair3/merge_output.vcf.gz > clair3.vcf
mv clair3.vcf "$out"
