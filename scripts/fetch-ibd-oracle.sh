#!/usr/bin/env bash
# scripts/fetch-ibd-oracle.sh — stage the published IBD example for validation:
#   (a) the inputs (GWAS summary stats + top-SNP file + canonical command) from the 388 MB tarball
#   (b) the small COLOC/lncRNA RESULT TABLES from the 25 GB output tarball (extracted member-wise on
#       prod via ssh so we never download 25 GB; --occurrence=1 stops tar after the first match).
# Read-only on prod DATA (sudo only reads root-owned files; --occurrence avoids full streaming where
# it can). The only prod write is a self-owned scratch dir under /tmp (created, chown'd, then rm'd at
# the end) for the single-pass extraction; no INFERNO data is mutated. Artifacts land under _analysis/.
set -euo pipefail
REMOTE="${REMOTE:?set REMOTE=user@your-data-host (the box holding the IBD tarballs)}"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
INDIR="$ROOT/_analysis/example-ibd"
REFDIR="$ROOT/_analysis/reference/advanced"
mkdir -p "$INDIR" "$REFDIR"

IN_TAR=/mnt/data/INFERNO_IBD_inputs.tar.gz
OUT_TAR=/mnt/data/INFERNO_IBD_output.tar.gz
OUT_PREFIX=IBD_60_European_GWAS

echo ">>> staging IBD inputs (summary stats, top SNPs, command)…"
for m in EUR.IBD.gwas_info03_filtered.1kg_annotated.assoc \
         european_60_top_IBD_SNPs_by_GWAS.txt INFERNO_IBD_cmd.sh; do
  ssh "$REMOTE" "sudo tar --occurrence=1 -xzf $IN_TAR -O $m" > "$INDIR/$m"
  [ -s "$INDIR/$m" ] || { echo "FAIL: input member $m empty/missing" >&2; exit 2; }
  echo "OK input: $m"
done

# B2: discover the REAL top dir of the output tarball instead of guessing (fail loud if empty).
echo ">>> probing output-tarball top directory…"
OUT_TOP=$(ssh "$REMOTE" "sudo tar tzf $OUT_TAR 2>/dev/null | head -1 | cut -d/ -f1")
[ -n "$OUT_TOP" ] || { echo "FAIL: could not read output-tarball top dir from $OUT_TAR" >&2; exit 2; }
echo "output top dir = $OUT_TOP"

# S3: extract ALL needed members in ONE remote pass into a temp dir (one decompress, not five),
# then pull the small tables back.
COLOC_DIR="$OUT_TOP/gtex_gwas_colocalization_analysis/tables"
LNC_DIR="$OUT_TOP/gtex_lncRNA_correlation_analysis/tables"
MEMBERS=(
  "$COLOC_DIR/${OUT_PREFIX}_gtex_coloc_all_top_genes.0.5_thresh.txt"   # PRIMARY (float-free gene set)
  "$COLOC_DIR/${OUT_PREFIX}_gtex_coloc_top_signals.0.5_thresh.txt"     # informational
  "$COLOC_DIR/${OUT_PREFIX}_gtex_coloc_summaries.txt"                  # informational
  "$LNC_DIR/all_lncRNA_genes_0.5_pearson_0.5_spearman_correlation_threshold.txt"  # secondary
  "$LNC_DIR/lncRNA_corr_summary.txt"                                   # secondary
)
echo ">>> extracting oracle tables in one remote pass (decompresses once)…"
REMOTE_TMP="/tmp/inferno_oracle_$$"
ssh "$REMOTE" "sudo rm -rf $REMOTE_TMP && mkdir -p $REMOTE_TMP && sudo tar -C $REMOTE_TMP -xzf $OUT_TAR ${MEMBERS[*]} 2>/dev/null; sudo chown -R \$(id -u):\$(id -g) $REMOTE_TMP" || true
for m in "${MEMBERS[@]}"; do
  base=$(basename "$m")
  if scp -q "$REMOTE:$REMOTE_TMP/$m" "$REFDIR/$base" 2>/dev/null && [ -s "$REFDIR/$base" ]; then
    echo "OK oracle: $base ($(wc -l < "$REFDIR/$base") lines)"
  else
    echo "WARN: $base not present in the published output"; rm -f "$REFDIR/$base"
  fi
done
ssh "$REMOTE" "rm -rf $REMOTE_TMP" || true

# B2: the PRIMARY COLOC oracle is mandatory — without it the validation cannot gate.
PRIMARY="$REFDIR/${OUT_PREFIX}_gtex_coloc_all_top_genes.0.5_thresh.txt"
[ -s "$PRIMARY" ] || { echo "FAIL: primary COLOC oracle missing ($PRIMARY). Check OUT_TOP=$OUT_TOP and the tarball's coloc table path before running the long validation." >&2; exit 1; }
echo "DONE. Inputs in $INDIR ; oracle tables in $REFDIR"
ls -la "$REFDIR"
