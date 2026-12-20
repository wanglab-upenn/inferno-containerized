#!/usr/bin/env bash
# scripts/fetch-advanced-data.sh — extract the advanced-step subtrees (COLOC + lncRNA) from the
# already-downloaded full_INFERNO_annotations.tar.gz into the local data root, then verify.
# These land under /mnt/ssd1/inferno/data/advanced/ alongside the Phase-1 core data, so the single
# /data mount serves both. Expected footprint ~230 GB; the extract streams the 133 GB archive so it
# takes a while.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
TARBALL="${TARBALL:-$ROOT/full_INFERNO_annotations.tar.gz}"
DEST="${DEST:-${DATA:-/mnt/ssd1/inferno/data}/advanced}"
[ -f "$TARBALL" ] || { echo "FAIL: tarball not found at $TARBALL" >&2; exit 2; }
mkdir -p "$DEST"

# --strip-components=1 drops the leading full_INFERNO_annotations/ so files land as advanced/<dir>/...
echo ">>> extracting advanced subtrees (this is long)…"
tar xzf "$TARBALL" -C "$DEST" --strip-components=1 \
  full_INFERNO_annotations/GTEx_v6p_all_data \
  full_INFERNO_annotations/GTEx_v6p_RNAseq \
  full_INFERNO_annotations/single_files \
  full_INFERNO_annotations/hg19_reference

# verify every FILE the advanced config will reference exists and is non-empty
EXPECT_FILES=(
  "single_files/GTEx_sample_sizes.csv"
  "single_files/GTEx_Analysis_v6_OMNI_genot_1KG_imputed_var_chr1to22_info4_maf01_CR95_CHR_POSb37_ID_REF_ALT.txt"
  "single_files/GTEx_Data_V6_Annotations_SampleAttributesDS.txt"
  "hg19_reference/hg19_ensembl_to_name.txt"
  "hg19_reference/gencode.v19.long_noncoding_RNAs.gtf"
)
fail=0
for e in "${EXPECT_FILES[@]}"; do
  if [ -s "$DEST/$e" ]; then echo "OK file  $e"; else echo "MISSING/EMPTY file  $e"; fail=1; fi
done

# CRITICAL: the R scripts read specific LEAVES, not just the top dirs. COLOC does
#   list.files(COLOC_GTEX_DIR) -> <tiss>/<tiss>_Analysis.v6p.all_snpgene_pairs.<chr>.txt.gz
# lncRNA reads GTEX_EXPR_DIR/<chr>_gtex_expression.txt and <class>_top10_PCs.txt.
# If the tarball nests these under an extra level (e.g. a sorted/ dir), the config dirs in
# config.template.cfg must be repointed one level deeper (then rebuild the image, Task 4).
shopt -s nullglob
coloc_leaves=( "$DEST"/GTEx_v6p_all_data/*/*_Analysis.v6p.all_snpgene_pairs.*.txt.gz )
expr_leaves=(  "$DEST"/GTEx_v6p_RNAseq/*_gtex_expression.txt )
pc_leaves=(    "$DEST"/GTEx_v6p_RNAseq/*_top10_PCs.txt )
shopt -u nullglob
if [ "${#coloc_leaves[@]}" -gt 0 ]; then echo "OK leaves COLOC: ${#coloc_leaves[@]} per-tissue/per-chr eqtl files"; \
  else echo "MISSING COLOC leaves under GTEx_v6p_all_data/*/  (expected *_Analysis.v6p.all_snpgene_pairs.*.txt.gz)"; \
       echo "  -> inspect: find $DEST/GTEx_v6p_all_data -maxdepth 2 -name '*all_snpgene_pairs*' | head"; \
       echo "  -> if nested under a subdir, repoint COLOC_GTEX_DIR in config.template.cfg and rebuild"; fail=1; fi
if [ "${#expr_leaves[@]}" -gt 0 ] && [ "${#pc_leaves[@]}" -gt 0 ]; then echo "OK leaves lncRNA: ${#expr_leaves[@]} expr + ${#pc_leaves[@]} PC files"; \
  else echo "MISSING lncRNA leaves under GTEx_v6p_RNAseq/ (expected *_gtex_expression.txt + *_top10_PCs.txt)"; \
       echo "  -> inspect: find $DEST/GTEx_v6p_RNAseq -maxdepth 2 \( -name '*_gtex_expression.txt' -o -name '*_top10_PCs.txt' \) | head"; \
       echo "  -> if nested, repoint GTEX_EXPR_DIR in config.template.cfg and rebuild"; fail=1; fi

[ "$fail" = 0 ] || { echo "FAIL: expected advanced files/leaves missing — see hints above" >&2; exit 1; }
echo "DONE. Advanced data footprint:"; du -sh "$DEST"
