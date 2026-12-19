#!/usr/bin/env bash
# profiling/lncrna-standalone.sh — run ONLY the lncRNA script (in-image, host copy bind-mounted, no rebuild)
# on an existing pipeline output directory, then byte-compare every file it writes with that directory's own.
#   usage: lncrna-standalone.sh <reference-out-dir> <work-dir> [cores] [extra docker args...]
# Env: CACHE (precomputed GTEx dir), CPUS (cpuset), SCRIPT. lncRNA_corr_summary.txt holds timings, so its
# timing lines are ignored; the .Rdata files are compared as bytes like the rest.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
REF="$(realpath "${1:?reference out dir}")"; WORK="${2:?work dir}"; CORES="${3:-2}"; shift $(( $# < 3 ? $# : 3 ))
DATA="${DATA:-/mnt/ssd1/inferno/data}"
SCRIPT="${SCRIPT:-$ROOT/pipeline/vendor/inferno-code/src/lncRNA_gtex_correlation.R}"
rm -rf "$WORK"; mkdir -p "$WORK/co"; WORK="$(realpath "$WORK")"
docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp ${CPUS:+--cpuset-cpus "$CPUS"} \
  -e LNCRNA_CORES="$CORES" -e INFERNO_PLOTS=off ${CACHE:+-v "$CACHE":/cache:ro -e LNCRNA_CACHE_DIR=/cache} "$@" \
  -v "$DATA":/data:ro -v "$REF":/ref:ro -v "$WORK":/w -v "$SCRIPT":/s.R:ro \
  --entrypoint Rscript inferno-advanced:dev /s.R /w/co/ "/ref/gtex_gwas_colocalization_analysis/tables/$(basename "$(ls "$REF"/gtex_gwas_colocalization_analysis/tables/*_gtex_coloc_summaries.txt)")" \
  /data/advanced/GTEx_v6p_RNAseq/ /data/advanced/single_files/GTEx_Data_V6_Annotations_SampleAttributesDS.txt \
  /data/advanced/hg19_reference/gencode.v19.long_noncoding_RNAs.gtf /data/FANTOM5/Enhancers/fantom5_classes.txt \
  /data/GTEx/gtex_classes.txt /data/roadmap/roadmap_classes.txt 0.5 0.5 0.5 10 2>&1 | awk '{print strftime("%H:%M:%S"), $0; fflush()}' > "$WORK/log"
grep -E "took|precomputed|Error|Execution halted" "$WORK/log" || true; sed -n '1p;$p' "$WORK/log" | cut -c1-60
[ -n "${NOCMP:-}" ] && exit 0
L="$REF/gtex_lncRNA_correlation_analysis"; bad=0; n=0
while IFS= read -r f; do
  n=$((n+1)); case "$f" in
    *lncRNA_corr_summary.txt) cmp -s <(grep -v ' took ' "$L/$f") <(grep -v ' took ' "$WORK/co/$f") ;;
    *) cmp -s "$L/$f" "$WORK/co/$f" ;; esac || { echo "DIFF: $f"; bad=$((bad+1)); }
done < <(cd "$WORK/co" && find tables full_correlation_tables -type f | sort)
miss=$(comm -23 <(cd "$L" && find tables full_correlation_tables -type f | sort) <(cd "$WORK/co" && find tables full_correlation_tables -type f | sort) | grep -vc "${ALLOW_MISSING:-^$}" || true)
echo "compared $n files: $bad differ, $miss missing"; [ "$bad" = 0 ] && [ "$miss" = 0 ] && echo "LNCRNA OUTPUT BYTE-IDENTICAL"
