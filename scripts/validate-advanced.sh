#!/usr/bin/env bash
# scripts/validate-advanced.sh — run the canonical IBD command in inferno-advanced:dev and compare
# the COLOC and lncRNA result tables to the published oracle.
#
# Validation philosophy (mirrors Phase 1): compare the *thresholded hit sets* (which gene–tissue
# signals colocalize at H4>=0.5; which lncRNA target genes pass the correlation thresholds), which
# are robust to path/timestamp noise and to small posterior-probability float differences if the
# oracle's coloc version differs slightly from ours. COLOC is the PRIMARY gate; lncRNA is SECONDARY.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
INDIR="$ROOT/_analysis/example-ibd"
REFDIR="$ROOT/_analysis/reference/advanced"
OUT="$ROOT/_analysis/example-ibd/out"
PREFIX=IBD_60_European_GWAS
DATA="${DATA:-/mnt/ssd1/inferno/data}"
mkdir -p "$OUT"

# ---- S4 preflight: do NOT start a multi-hour run if data/oracle are not staged ----
echo ">>> preflight checks…"
shopt -s nullglob
coloc_leaves=( "$DATA"/advanced/GTEx_v6p_all_data/*/*_Analysis.v6p.all_snpgene_pairs.*.txt.gz )
expr_leaves=(  "$DATA"/advanced/GTEx_v6p_RNAseq/*_gtex_expression.txt )
shopt -u nullglob
[ "${#coloc_leaves[@]}" -gt 0 ] || { echo "FAIL: COLOC data leaves missing — run scripts/fetch-advanced-data.sh (Task 5)"; exit 2; }
[ "${#expr_leaves[@]}"  -gt 0 ] || { echo "FAIL: lncRNA expression leaves missing — run scripts/fetch-advanced-data.sh (Task 5)"; exit 2; }
ref_genes="$REFDIR/${PREFIX}_gtex_coloc_all_top_genes.0.5_thresh.txt"   # PRIMARY oracle (float-free)
[ -s "$ref_genes" ] || { echo "FAIL: primary COLOC oracle missing — run scripts/fetch-ibd-oracle.sh (Task 6)"; exit 2; }
[ -s "$INDIR/EUR.IBD.gwas_info03_filtered.1kg_annotated.assoc" ] || { echo "FAIL: IBD inputs missing — run Task 6"; exit 2; }
echo "preflight OK (${#coloc_leaves[@]} coloc leaves, ${#expr_leaves[@]} expr files, oracle present)"

echo ">>> running the advanced container on the IBD inputs (LONG — COLOC over GTEx all-associations)…"
# capture exit code separately from tee (pipefail would otherwise report tee's status last)
set +e
docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp \
  -v "$DATA":/data:ro \
  -v "$INDIR":/inputs:ro \
  -v "$OUT":/out \
  -e RSID_COL=18 -e POS_COL=3 -e PVAL_COL=11 -e CHR_COL=17 \
  -e A1_COL=19 -e A2_COL=20 -e MAF_COL=21 \
  -e COLOC_CORES="${COLOC_CORES:-12}" -e COLOC_PROFILE="${COLOC_PROFILE:-}" \
  -e COLOC_READ="${COLOC_READ:-}" -e ANNOT_READ="${ANNOT_READ:-}" -e KG_READ="${KG_READ:-}" \
  -e COLOC_FULLRESULTS="${COLOC_FULLRESULTS:-}" -e INFERNO_PLOTS="${INFERNO_PLOTS:-}" \
  -e CASE_PROP=0.3717534 -e SAMPLE_SIZE=34652 \
  -e RUN_FLAGS="--run_gtex_coloc --run_lncrna_correlation" \
  inferno-advanced:dev \
  /inputs/EUR.IBD.gwas_info03_filtered.1kg_annotated.assoc \
  /inputs/european_60_top_IBD_SNPs_by_GWAS.txt \
  /out "$PREFIX" > "$OUT/run.log" 2>&1
run_rc=$?
set -e
tail -20 "$OUT/run.log"
# S2: surface container/R failures even if a sub-step exited 0
if [ "$run_rc" -ne 0 ]; then echo "WARN: container exit code $run_rc — inspect $OUT/run.log"; fi
if grep -qiE 'Error in|cannot open|No such file|Execution halted' "$OUT/run.log"; then
  echo "WARN: R error signatures present in run.log:"; grep -niE 'Error in|cannot open|No such file|Execution halted' "$OUT/run.log" | head
fi

CO="$OUT/gtex_gwas_colocalization_analysis/tables"
LN="$OUT/gtex_lncRNA_correlation_analysis/tables"

# ---- PRIMARY: float-free set of colocalized genes at H4>=0.5 (no posterior columns) ----
mine_genes="$CO/${PREFIX}_gtex_coloc_all_top_genes.0.5_thresh.txt"
echo; echo "=== COLOC (primary: colocalized gene set, float-free) ==="
if [ -s "$mine_genes" ]; then
  if diff <(sort "$ref_genes") <(sort "$mine_genes") > "$OUT/coloc_genes.diff"; then
    echo "COLOC MATCH: $(wc -l < "$ref_genes") colocalized genes reproduced exactly."
    coloc_ok=1
  else
    echo "COLOC DIFF (see $OUT/coloc_genes.diff):"; sed -n '1,40p' "$OUT/coloc_genes.diff"
    echo "(< = only in oracle; > = only in ours. A wholesale mismatch = data-path/parameter problem;"
    echo " check run.log first. A couple of boundary genes may flip if coloc versions differ slightly.)"
    coloc_ok=0
  fi
else
  echo "COLOC FAIL: missing our gene table ($mine_genes) — check run.log"; coloc_ok=0
fi

# ---- INFORMATIONAL: full signal table (carries PP.H*.abf floats; diff is advisory only) ----
mine_sig="$CO/${PREFIX}_gtex_coloc_top_signals.0.5_thresh.txt"
ref_sig="$REFDIR/${PREFIX}_gtex_coloc_top_signals.0.5_thresh.txt"
if [ -s "$mine_sig" ] && [ -s "$ref_sig" ]; then
  echo; echo "--- COLOC signal-table check (informational; compares identity columns tag_region/tissue/gene) ---"
  # compare only the non-float identity columns to avoid spurious posterior-precision diffs
  idcols() { awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i} {print $(h["tag_region"])"\t"$(h["gtex_tissue"])"\t"$(h["eqtl_gene_name"])}' "$1" 2>/dev/null | sort; }
  if diff <(idcols "$ref_sig") <(idcols "$mine_sig") > "$OUT/coloc_signals.diff"; then
    echo "signal identities match."
  else
    echo "signal-identity diff (advisory, see $OUT/coloc_signals.diff); does not gate."
  fi
fi

# ---- SECONDARY: lncRNA target genes ----
mine_ln="$LN/all_lncRNA_genes_0.5_pearson_0.5_spearman_correlation_threshold.txt"
ref_ln="$REFDIR/all_lncRNA_genes_0.5_pearson_0.5_spearman_correlation_threshold.txt"
echo; echo "=== lncRNA (secondary) ==="
if [ -s "$mine_ln" ]; then
  echo "lncRNA produced $(wc -l < "$mine_ln") target genes."
  if [ -s "$ref_ln" ]; then
    if diff <(sort "$ref_ln") <(sort "$mine_ln") > "$OUT/lncrna.diff"; then
      echo "lncRNA MATCH: target-gene set reproduced exactly."
    else
      echo "lncRNA DIFF (see $OUT/lncrna.diff) — depends on COLOC hits; review after COLOC passes."
    fi
  else
    echo "lncRNA oracle table absent — structural pass only (table produced)."
  fi
else
  echo "lncRNA FAIL: no output table at $mine_ln (check $OUT/run.log for the wrapper arg count)"
fi

echo; echo ">>> gate on COLOC (primary)"
[ "${coloc_ok:-0}" = 1 ] || { echo "VALIDATION FAILED (COLOC)"; exit 1; }
echo "VALIDATION PASSED (COLOC primary; lncRNA secondary as reported above)."
