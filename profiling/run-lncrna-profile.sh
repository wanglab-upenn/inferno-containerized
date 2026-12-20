#!/usr/bin/env bash
## run-lncrna-profile.sh
## Scoped, fast profiling run of the INFERNO lncRNA correlation step.
## Runs the INSTRUMENTED lncRNA script directly (bypassing INFERNO.py) against the
## EXISTING coloc output, scoped to chr21+chr22 so it finishes in minutes instead of
## the ~6 h full run.
##
## Two-axis scoping (input-only; no code change):
##   (a) expression dir scoped to chr21+chr22 (+ all PC files) -> section 4 globs only
##       chr21/chr22 expression files.
##   (b) coloc input file scoped to lncRNA eqtl_gene_ids that live on chr21/chr22 ->
##       section 3 (which reads expression for EVERY chromosome bearing a colocalized
##       lncRNA, via the gencode merge) only reads chr21/chr22, and the set of
##       colocalized lncRNAs carried into section 4 is exactly the chr21/chr22 ones.
## Side-channel timing only (env LNCRNA_PROFILE=1); analytical output is unchanged.
set -euo pipefail

## ---- which chromosomes to scope to (space-separated; default = smallest two) ----
CHRS="${CHRS:-chr21 chr22}"

## ---- host paths ----
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DATA_ROOT="${DATA:-/mnt/ssd1/inferno/data}"
REAL_EXPR_DIR="$DATA_ROOT/advanced/GTEx_v6p_RNAseq"
COLOC_TABLES_DIR=$REPO/_analysis/example-ibd/out/gtex_gwas_colocalization_analysis/tables
COLOC_SRC=$COLOC_TABLES_DIR/IBD_60_European_GWAS_gtex_coloc_summaries.txt
GENCODE="$DATA_ROOT/advanced/hg19_reference/gencode.v19.long_noncoding_RNAs.gtf"
INSTR_SCRIPT=$REPO/profiling/lncRNA_gtex_correlation.instrumented.R

WORK=$REPO/_analysis/lncrna-profile
SCOPED_EXPR=$WORK/scoped_expr
SCOPED_COLOC=$WORK/scoped_coloc
OUT=$WORK/out
LOG=$WORK/run.log
IMAGE=inferno-advanced:dev

## ---- 1. build scoped expression dir (chr21 + chr22 only + ALL PC files) ----
echo "[1/4] Building scoped expression dir at $SCOPED_EXPR (chr21+chr22 + all *_top10_PCs.txt)"
sudo rm -rf "$SCOPED_EXPR"
mkdir -p "$SCOPED_EXPR"
for c in $CHRS; do
    cp "$REAL_EXPR_DIR/${c}_gtex_expression.txt" "$SCOPED_EXPR/"
    cp "$REAL_EXPR_DIR/${c}_genes.txt"           "$SCOPED_EXPR/"
done
cp "$REAL_EXPR_DIR/"*_top10_PCs.txt           "$SCOPED_EXPR/"
echo "      scoped expr contents:"
ls -1 "$SCOPED_EXPR" | sed 's/^/        /'

## ---- 1b. build scoped coloc file (keep only rows whose lncRNA gene_id is on chr21/chr22) ----
## Critical: the coloc summaries filename must be preserved exactly so the script's
## basename()-derived outprefix is unchanged.
echo "[1b]  Building scoped coloc file (chr21/chr22 lncRNA gene_ids only)"
sudo rm -rf "$SCOPED_COLOC"
mkdir -p "$SCOPED_COLOC"
SCOPED_COLOC_FILE=$SCOPED_COLOC/IBD_60_European_GWAS_gtex_coloc_summaries.txt
## set of lncRNA gene_ids annotated on the scoped chromosomes in gencode
CHR_RE="^($(echo $CHRS | tr ' ' '|'))$"
awk -F'\t' -v re="$CHR_RE" '$3=="gene" && $1 ~ re {
        match($9,/gene_id "[^"]+"/); print substr($9,RSTART+9,RLENGTH-10) }' "$GENCODE" \
    | sort -u > "$SCOPED_COLOC/scoped_gene_ids.txt"
## header + rows whose eqtl_gene_id (col 5) is in that set
awk -F'\t' 'NR==FNR{ids[$1]=1; next}
            FNR==1{print; next}
            ($5 in ids){print}' \
    "$SCOPED_COLOC/scoped_gene_ids.txt" "$COLOC_SRC" > "$SCOPED_COLOC_FILE"
SCOPED_ROWS=$(($(wc -l < "$SCOPED_COLOC_FILE") - 1))
SCOPED_H4=$(awk -F'\t' 'NR>1 && $11>=0.5' "$SCOPED_COLOC_FILE" | wc -l)
echo "      scoped coloc: $SCOPED_ROWS data rows ($SCOPED_H4 with PP.H4>=0.5)"

## ---- 2. fresh out dir ----
echo "[2/4] Preparing fresh out dir at $OUT"
sudo rm -rf "$OUT"
mkdir -p "$OUT/gtex_lncRNA_correlation_analysis"

## ---- 3. run the instrumented script in-image (scoped, with profiling on) ----
## resolved container-path args (12-arg form: separate cors + explicit num_PCs)
OUTDIR=/out/gtex_lncRNA_correlation_analysis/
COLOC_RESULT_FILE=/coloc/IBD_60_European_GWAS_gtex_coloc_summaries.txt
GTEX_EXPR_DIR=/scoped_expr/
SAMPLE_INFO_FILE=/data/advanced/single_files/GTEx_Data_V6_Annotations_SampleAttributesDS.txt
GENCODE_LNCRNA_FILE=/data/advanced/hg19_reference/gencode.v19.long_noncoding_RNAs.gtf
F5_CLASSES=/data/FANTOM5/Enhancers/fantom5_classes.txt
GTEX_CLASSES=/data/GTEx/gtex_classes.txt
ROADMAP_CLASSES=/data/roadmap/roadmap_classes.txt
COLOC_H4_THRESH=0.5
PEARSON_THRESH=0.5
SPEARMAN_THRESH=0.5
NUM_PCS=10

echo "[3/4] Running instrumented lncRNA script (scoped chr21+chr22, LNCRNA_PROFILE=1)"
echo "      log -> $LOG"
START=$(date +%s)
set +e
## equivalence-gate mode: run the image's own production script, not the instrumented mount
if [ -n "${LNCRNA_EQUIV:-}" ]; then
    SCRIPT_IN_IMAGE=/opt/inferno/code/INFERNO/src/lncRNA_gtex_correlation.R
    MScript=()                       # no script bind-mount
    RUN_SCRIPT="$SCRIPT_IN_IMAGE"
    PROFILE_ENV=()                   # no LNCRNA_PROFILE
else
    MScript=(-v "$INSTR_SCRIPT":/lnc.R:ro)
    RUN_SCRIPT=/lnc.R
    PROFILE_ENV=(-e LNCRNA_PROFILE=1)
fi
## forward the §3 read-mode toggle into the container when set (the gate runs both modes)
READ_ENV=()
if [ -n "${LNCRNA_READ:-}" ]; then READ_ENV=(-e LNCRNA_READ="$LNCRNA_READ"); fi
PLOTS_ENV=()
if [ -n "${INFERNO_PLOTS:-}" ]; then PLOTS_ENV=(-e INFERNO_PLOTS="$INFERNO_PLOTS"); fi
docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp \
    -v "$DATA_ROOT":/data:ro \
    -v "$SCOPED_EXPR":/scoped_expr:ro \
    -v "$SCOPED_COLOC":/coloc:ro \
    -v "$OUT":/out \
    "${MScript[@]}" \
    "${PROFILE_ENV[@]}" \
    "${READ_ENV[@]}" \
    "${PLOTS_ENV[@]}" \
    --entrypoint Rscript "$IMAGE" "$RUN_SCRIPT" \
    "$OUTDIR" "$COLOC_RESULT_FILE" "$GTEX_EXPR_DIR" "$SAMPLE_INFO_FILE" \
    "$GENCODE_LNCRNA_FILE" "$F5_CLASSES" "$GTEX_CLASSES" "$ROADMAP_CLASSES" \
    "$COLOC_H4_THRESH" "$PEARSON_THRESH" "$SPEARMAN_THRESH" "$NUM_PCS" \
    > "$LOG" 2>&1
RC=$?
set -e
END=$(date +%s)
WALL=$((END - START))

## ---- 4. report ----
echo "[4/4] Done. container exit code = $RC ; wall-clock = ${WALL}s"
echo
echo "================= §4 OP BREAKDOWN ================="
if grep -q "LNCRNA §4 OP BREAKDOWN" "$LOG"; then
    sed -n '/==== LNCRNA §4 OP BREAKDOWN/,/SUM(measured)/p' "$LOG"
else
    echo "(breakdown section not found in log -- run likely errored; see tail below)"
fi
echo
echo "================= section-4 timer ================="
grep "Computing all expression correlations took" "$LOG" || echo "(timer line not found)"
echo
echo "wall-clock (docker run): ${WALL}s"
echo
if [ "$RC" -ne 0 ]; then
    echo "================= log tail (error) ================="
    tail -40 "$LOG"
fi
exit "$RC"
