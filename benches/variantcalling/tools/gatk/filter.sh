#!/usr/bin/env bash
# Apply each class-specific hard filter in one VariantFiltration traversal.
set -euo pipefail
raw=$1; out=$2; shift 2
rules=(SNP:QD:lt:2.0 SNP:QUAL:lt:30.0 SNP:SOR:gt:3.0 SNP:FS:gt:60.0
       SNP:MQ:lt:40.0 SNP:MQRankSum:lt:-12.5 SNP:ReadPosRankSum:lt:-8.0
       INDEL:QD:lt:2.0 INDEL:QUAL:lt:30.0 INDEL:FS:gt:200.0 INDEL:ReadPosRankSum:lt:-20.0)
filters=()
for rule in "${rules[@]}"; do
  IFS=: read -r class field comparison threshold <<< "$rule"
  kind='vc.isSNP()'
  [[ $class != INDEL ]] || kind='vc.isIndel()'
  op='<'
  [[ $comparison != gt ]] || op='>'
  guard="vc.hasAttribute(\"$field\") && vc.getAttributeAsString(\"$field\", \".\") != \".\""
  [[ $field != QUAL ]] || guard='vc.hasLog10PError()'
  filters+=(--filter-name "${class}_${field}"
    --filter-expression "($kind || vc.isMixed()) && $guard && $field $op $threshold")
done
# Tag the native record class for the missing-field counts. Remove these
# internal tags before publication, keeping raw records outside all classes.
for kind in SNP Indel Mixed; do
  filters+=(--filter-name "NBB_KIND_${kind^^}" --filter-expression "vc.is${kind}()")
done
filtered=$(mktemp ./filtered.XXXXXXXX.vcf)
trap 'rm -f -- "$filtered"' EXIT
"$@" VariantFiltration -V "$raw" "${filters[@]}" --create-output-variant-index false -O "$filtered"

awk -F '\t' -v raw="$raw" -v rules="${rules[*]}" '
  BEGIN {
    OFS=FS
    n=split(rules, r, " ")
    for (i=1;i<=n;i++) {
      split(r[i], part, ":")
      fields[part[1],part[2]]=0
      fields["MIXED",part[2]]=0
    }
  }
  /^##FILTER=<ID=NBB_KIND_(SNP|INDEL|MIXED),/ {next}
  /^#/ {print; next}
  {
    do {
      if ((getline original < raw) <= 0) exit 1
      if (original ~ /^##FILTER=<ID=NBB_KIND_(SNP|INDEL|MIXED),/) {
        print "reserved NBB class tag in GATK input" > "/dev/stderr"; exit 1
      }
    } while (original ~ /^#/)
    split(original, src, FS)
    if ($1!=src[1] || $2!=src[2] || $4!=src[4] || $5!=src[5]) exit 1
    n=split($7, tags, ";"); kind=keep=""
    for (i=1;i<=n;i++) {
      if (tags[i] ~ /^NBB_KIND_(SNP|INDEL|MIXED)$/) kind=substr(tags[i],10)
      else keep=keep (keep ? ";" : "") tags[i]
    }
    if (!kind) {print original; next}
    $7=(keep ? keep : "PASS")
    print
    delete present
    n=split(src[8], info, ";")
    for (i=1;i<=n;i++) {
      split(info[i], kv, "=")
      present[kv[1]]=(kv[2]!="" && kv[2]!=".")
    }
    present["QUAL"]=(src[6]!=".")
    for (key in fields) {
      split(key, pair, SUBSEP)
      if (pair[1]==kind && !present[pair[2]]) fields[key]++
    }
  }
  END {
    for (key in fields) {
      split(key, pair, SUBSEP)
      print "GATK missing " pair[1] " " pair[2] " " fields[key] > "/dev/stderr"
    }
  }
' "$filtered" > "$out"
