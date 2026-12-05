#!/bin/bash
# Helpers sourced by the job scripts bench.py generates (one per arm and step, under <tag>/jobs/).
# Environment, set by the generated script: SAMTOOLS, BCFTOOLS, APPTAINER, TIME_BIN (GNU time, empty: none),
# TRUVARI_SIF.

# read-group sample name (SM) of a BAM/CRAM: `svengers call --sample` must match it. awk reads the whole
# header: a reader that stops at the first @RG (grep -m1) makes samtools die of SIGPIPE, exit 141 under
# the job scripts' pipefail.
rg_sample() {
  "$SAMTOOLS" view -H "$1" | awk -F'\t' '!done && /^@RG/ {
    for (i = 2; i <= NF; i++) if ($i ~ /^SM:/) { print substr($i, 4); done = 1; break } }'
}

# timed OUT.time CMD...: CMD under GNU time -v (wall, CPU, peak RSS read back by resources.py)
timed() {
  local f=$1; shift
  mkdir -p "$(dirname "$f")"
  if [ -n "${TIME_BIN:-}" ]; then "$TIME_BIN" -v -o "$f" "$@"; else "$@"; fi
}

# finish IN.vcf.gz OUT.vcf.gz REF.fai: contig lines from the reference (some callers write none), sorted + indexed,
# as the harness's run_tool.sh did for every caller
finish() {
  local tmp; tmp=$(mktemp -d "${TMPDIR:-/tmp}/svbench.XXXXXX")
  "$BCFTOOLS" reheader --fai "$3" "$1" -o "$tmp/rh.vcf.gz" 2>/dev/null || "$BCFTOOLS" view "$1" -Oz -o "$tmp/rh.vcf.gz"
  mkdir -p "$(dirname "$2")"
  "$BCFTOOLS" sort -T "$tmp" -Oz -o "$2" "$tmp/rh.vcf.gz"
  "$BCFTOOLS" index -ft "$2"
  rm -rf "$tmp"
}

# platinum_truth MERGED_TRUTH.vcf.gz HQ.bed.gz OUT_DIR HQ_SAMPLE SAMPLE...: per-sample truth sets, the merged
# CEPH-1463 truth restricted to the sample's non-reference sites (bcftools view -s S -c 1; counts identical to the
# paper's Table 2), and the HQ BED of the HQ sample, uncompressed. Kept when present.
platinum_truth() {
  local merged=$1 hq=$2 out=$3 hqs=$4; shift 4
  mkdir -p "$out"
  for s in "$@"; do
    [ -s "$out/$s.vcf.gz" ] || { "$BCFTOOLS" view -s "$s" -c 1 -Oz -o "$out/$s.vcf.gz" "$merged" && "$BCFTOOLS" index -ft "$out/$s.vcf.gz"; }
  done
  [ -s "$out/$hqs.hq.bed" ] || zcat -f "$hq" > "$out/$hqs.hq.bed"
}

# truvari_bench BASE.vcf.gz COMP.vcf.gz OUT_DIR [INCLUDE.bed]: Truvari 4.2.2 bench as in the paper (Genome Biology
# 2026, s13059-026-04219-3): --typeignore --passonly --pctseq 0, all else default (refdist 500, pctsize 0.7,
# sizemin 50, sizemax 50000). Log in OUT_DIR.log.
truvari_bench() {
  rm -rf "${3:?}"; mkdir -p "$(dirname "$3")"
  local bed=(); [ -n "${4:-}" ] && bed=(--includebed "$4")
  "$APPTAINER" exec --cleanenv --env PYTHONNOUSERSITE=1 "$TRUVARI_SIF" truvari bench -b "$1" -c "$2" -o "$3" \
    --typeignore --passonly --pctseq 0 ${bed[@]+"${bed[@]}"} > "$3.log" 2>&1
  echo "EVAL_OK $3"
}
