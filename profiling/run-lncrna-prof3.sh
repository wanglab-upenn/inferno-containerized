#!/usr/bin/env bash
## run-lncrna-prof3.sh — FULL-SCALE op-breakdown of lncRNA §3 (the serial expression-vector /
## tissue-residual extraction pass). Runs the instrumented prof3 script
## (profiling/lncRNA_gtex_correlation.prof3.R), which times each §3 sub-op (read.table, matrix
## build, nonexpressed-gene apply, lncRNA-vector pull, per-tissue nonexpressed apply, PC read,
## per-lncRNA residual lm) and then quit()s after §3 — so this is a fast (~§3-only) run, not the
## full ~35-min script. Profiling only; analytical output goes to a throwaway out dir.
## Answers: is §3's ~400 s dominated by serial read.table (which §4 also pays, in parallel), by
## the per-(chr x tissue) nonexpressed-gene apply, or by the per-lncRNA residual lm?
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DATA_ROOT="${DATA:-/mnt/ssd1/inferno/data}"
EXPR_DIR="$DATA_ROOT/advanced/GTEx_v6p_RNAseq"
COLOC_DIR=$REPO/_analysis/example-ibd/out/gtex_gwas_colocalization_analysis/tables
PROF_SCRIPT=$REPO/profiling/lncRNA_gtex_correlation.prof3.R
IMAGE=inferno-advanced:dev

WORK=$REPO/_analysis/lncrna-prof3
OUT=$WORK/out
LOG=$WORK/run.log
sudo rm -rf "$WORK"
mkdir -p "$OUT"

## container-path args (12-arg form: separate cors + explicit num_PCs) — identical to run-lncrna-prof2.sh
OUTDIR=/out/gtex_lncRNA_correlation_analysis/
COLOC_RESULT_FILE=/coloc/IBD_60_European_GWAS_gtex_coloc_summaries.txt
GTEX_EXPR_DIR=/expr/
SAMPLE_INFO_FILE=/data/advanced/single_files/GTEx_Data_V6_Annotations_SampleAttributesDS.txt
GENCODE_LNCRNA_FILE=/data/advanced/hg19_reference/gencode.v19.long_noncoding_RNAs.gtf
F5_CLASSES=/data/FANTOM5/Enhancers/fantom5_classes.txt
GTEX_CLASSES=/data/GTEx/gtex_classes.txt
ROADMAP_CLASSES=/data/roadmap/roadmap_classes.txt

echo "[prof3] expr=$EXPR_DIR  coloc=$COLOC_DIR"
echo "[prof3] log -> $LOG"
START=$(date +%s)
set +e
docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp \
    -v "$DATA_ROOT":/data:ro \
    -v "$EXPR_DIR":/expr:ro \
    -v "$COLOC_DIR":/coloc:ro \
    -v "$OUT":/out \
    -v "$PROF_SCRIPT":/lnc.R:ro \
    --entrypoint Rscript "$IMAGE" /lnc.R \
    "$OUTDIR" "$COLOC_RESULT_FILE" "$GTEX_EXPR_DIR" "$SAMPLE_INFO_FILE" \
    "$GENCODE_LNCRNA_FILE" "$F5_CLASSES" "$GTEX_CLASSES" "$ROADMAP_CLASSES" \
    0.5 0.5 0.5 10 \
    > "$LOG" 2>&1
RC=$?
set -e
END=$(date +%s); WALL=$((END-START))

echo
echo "[prof3] container exit=$RC  total wall=${WALL}s"
if [ "$RC" -ne 0 ]; then echo "===== log tail (error) ====="; tail -40 "$LOG"; exit "$RC"; fi
echo "===== §3 op breakdown ====="
sed -n '/==== LNCRNA §3 OP BREAKDOWN/,/SUM(measured)/p' "$LOG"
