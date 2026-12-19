#!/usr/bin/env bash
# profiling/coloc-standalone.sh — run ONLY the COLOC script (in-image, host copy bind-mounted, no rebuild)
# against an existing pipeline output directory, then byte-compare every table with that directory's own.
#   usage: coloc-standalone.sh <reference-out-dir> <work-dir> [cores] [extra docker -e args...]
# Ten *_thresh_expanded.txt tables changed with the FANTOM5 fix in v1.1.0: when the reference directory is from
# v1.0.0 they differ as expected; point CMP at tables from a v1.1.0 run to compare those too.
# Env: CMP (other reference tables dir), NOCMP, CPUS (cpuset), CASE_PROP, TOP (SNP list path under /inputs), SCRIPT (R script to test).
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
REF="$(realpath "${1:?reference out dir}")"; WORK="${2:?work dir}"; CORES="${3:-2}"; shift $(( $# < 3 ? $# : 3 ))
DATA="${DATA:-/mnt/ssd1/inferno/data}"; IN="${IN:-$ROOT/_analysis/example-ibd}"
SCRIPT="${SCRIPT:-$ROOT/pipeline/vendor/inferno-code/src/gtex_gwas_colocalization_analysis.R}"
rm -rf "$WORK"; mkdir -p "$WORK/co"; WORK="$(realpath "$WORK")"
sed 's#^outdir\t/out$#outdir\t/ref#' "$(ls "$REF"/parameters/*parameters.txt | tail -1)" > "$WORK/param.txt"
docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp ${CPUS:+--cpuset-cpus "$CPUS"} \
  -e COLOC_CORES="$CORES" -e COLOC_READ=tabix -e COLOC_FULLRESULTS=hits -e INFERNO_PLOTS=off "$@" \
  -v "$DATA":/data:ro -v "$IN":/inputs:ro -v "$REF":/ref:ro -v "$WORK":/w -v "$SCRIPT":/s.R:ro \
  --entrypoint Rscript inferno-advanced:dev /s.R /w/co /w/param.txt 0.5 0.5 "/inputs/${TOP:-european_60_top_IBD_SNPs_by_GWAS.txt}" \
  /inputs/EUR.IBD.gwas_info03_filtered.1kg_annotated.assoc /data/advanced/GTEx_v6p_all_data/ \
  /data/advanced/single_files/GTEx_sample_sizes.csv /data/GTEx/gtex_classes.txt \
  /data/advanced/single_files/GTEx_Analysis_v6_OMNI_genot_1KG_imputed_var_chr1to22_info4_maf01_CR95_CHR_POSb37_ID_REF_ALT.txt \
  /data/advanced/hg19_reference/hg19_ensembl_to_name.txt "'Blood','Brain','Connective Tissue'" \
  18 3 11 17 19 20 21 "${CASE_PROP:-0.3717534}" 34652 2>&1 | awk '{print strftime("%H:%M:%S"), $0; fflush()}' > "$WORK/log"
grep -E "took|Error|Execution halted" "$WORK/log" || true
[ -n "${NOCMP:-}" ] && exit 0
CMP="${CMP:-$REF/gtex_gwas_colocalization_analysis/tables}"   # reference tables (point at another work dir's co/tables)
[ -n "$(find "$CMP/gtex_coloc" -name '*_full_results.txt' -print -quit)" ] || echo "NOTE: reference has no *_full_results.txt; those will be reported as DIFF"
bad=0; n=0
while IFS= read -r f; do n=$((n+1)); cmp -s "$CMP/$f" "$WORK/co/tables/$f" || { echo "DIFF: $f"; bad=$((bad+1)); }
done < <(cd "$WORK/co/tables" && find . -type f ! -name '*_rss_*' | sort)
miss=$( (cd "$CMP" && ls -p | grep -v / | sort) | comm -23 - <(cd "$WORK/co/tables" && ls -p | grep -v / | sort) | wc -l)
echo "compared $n files: $bad differ, $miss top-level tables missing"; [ "$bad" = 0 ] && [ "$miss" = 0 ] && echo "COLOC TABLES BYTE-IDENTICAL"
