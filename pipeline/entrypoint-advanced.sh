#!/usr/bin/env bash
# pipeline/entrypoint-advanced.sh — render config from env, then run INFERNO with advanced steps.
# The validated core entrypoint.sh is left untouched; this is a separate CLI surface.
#
# Usage:
#   docker run --user "$(id -u):$(id -g)" -e HOME=/tmp ... \   # --user keeps /out files host-owned (no sudo to clean)
#     -e RSID_COL=18 -e POS_COL=3 -e PVAL_COL=11 -e CHR_COL=17 \
#     -e A1_COL=19 -e A2_COL=20 -e MAF_COL=21 \
#     -e CASE_PROP=0.3717534 -e SAMPLE_SIZE=34652 \
#     -e RUN_FLAGS="--run_gtex_coloc --run_lncrna_correlation" \
#     inferno-advanced:dev <summary_file> <top_snpf> <outdir> <outprefix>
#   Optional knobs (inherited by the R steps from the container env):
#     COLOC_CORES (parallel COLOC workers, default 12), KG_POP/LD_THRESH/LD_AREA.
set -euo pipefail
: "${INFERNO_DATA:=/data}"
: "${KG_POP:=EUR}"
: "${LD_THRESH:=0.7}"
: "${LD_AREA:=500000}"
: "${RUN_FLAGS:=--run_gtex_coloc --run_lncrna_correlation}"
export INFERNO_DATA KG_POP LD_THRESH LD_AREA   # RUN_FLAGS intentionally NOT exported (used only here)

SUMMARY="${1:?summary_file required}"
TOP_SNPF="${2:?top_snpf required}"
OUTDIR="${3:?outdir required}"
PREFIX="${4:?outprefix required}"

for v in RSID_COL POS_COL PVAL_COL CHR_COL A1_COL A2_COL MAF_COL CASE_PROP SAMPLE_SIZE; do
  # ${!v:-} = indirect expansion; :- suppresses set -u so we emit our own readable error
  if [ -z "${!v:-}" ]; then echo "ERROR: env var $v is required" >&2; exit 2; fi
done

mkdir -p "$OUTDIR"
CFG="$OUTDIR/${PREFIX}_config.cfg"
envsubst '${INFERNO_DATA} ${KG_POP} ${LD_THRESH} ${LD_AREA}' \
  < /opt/inferno/config.template.cfg > "$CFG"

cd /opt/inferno/code/INFERNO
# RUN_FLAGS is intentionally word-split into multiple flags; set -f disables pathname
# globbing so a stray glob char in RUN_FLAGS can't expand against the working directory.
set -f
# shellcheck disable=SC2086  # intentional word-split of RUN_FLAGS into discrete flags
exec python -u INFERNO.py \
  --rsid_column "$RSID_COL" --pos_column "$POS_COL" --pval_column "$PVAL_COL" \
  --chr_column "$CHR_COL" --allele1_column "$A1_COL" --allele2_column "$A2_COL" \
  --maf_column "$MAF_COL" --case_prop "$CASE_PROP" --sample_size "$SAMPLE_SIZE" \
  --summary_file "$SUMMARY" $RUN_FLAGS --cluster_system shell \
  "$TOP_SNPF" "$CFG" "$OUTDIR" "$PREFIX"
