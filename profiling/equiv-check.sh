#!/usr/bin/env bash
# profiling/equiv-check.sh — fast equivalence gate for the COLOC refactor.
#   Run 1 (golden): bash profiling/equiv-check.sh golden   # uses the CURRENT image -> saves reference
#   Run 2 (candidate): bash profiling/equiv-check.sh check  # uses the (rebuilt) image -> diffs vs reference
# Compares the per-gene coloc.abf summary files (the posteriors). Byte-identical = equivalent.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
INDIR="$ROOT/_analysis/example-ibd"
DATA="${DATA:-/mnt/ssd1/inferno/data}"
MODE="${1:?usage: equiv-check.sh golden|check}"
SCOPED="$INDIR/equiv_top_snps.txt"
GOLDEN="$ROOT/_analysis/reference/advanced/equiv_golden_summaries"
OUT="$ROOT/_analysis/equiv/out-$MODE"          # outside INDIR (which is mounted :ro as /inputs)

# 4 representative regions: chr1 x2 (re-read), chr6 MHC + non-MHC (flip/LD + long pole)
grep -E '	(rs3766606|rs6426833|rs17119|rs116392568)	' \
  "$INDIR/european_60_top_IBD_SNPs_by_GWAS.txt" > "$SCOPED"

[ -d "$OUT" ] && sudo rm -rf "$OUT"; mkdir -p "$OUT"
# golden must ALWAYS capture the full all-mode full_results set, even if COLOC_FULLRESULTS=hits is
# exported in this shell — else the hits strict-subset check would compare two subsets and false-pass.
FR_MODE="${COLOC_FULLRESULTS:-}"; [ "$MODE" = golden ] && FR_MODE=all
docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp -v "$DATA":/data:ro -v "$INDIR":/inputs:ro -v "$OUT":/out \
  -e COLOC_CORES="${COLOC_CORES:-4}" -e COLOC_PROFILE="${COLOC_PROFILE:-}" \
  -e COLOC_READ="${COLOC_READ:-}" -e COLOC_FULLRESULTS="$FR_MODE" -e COLOC_TRIM="${COLOC_TRIM:-}" -e INFERNO_PLOTS="${INFERNO_PLOTS:-}" \
  -e RSID_COL=18 -e POS_COL=3 -e PVAL_COL=11 -e CHR_COL=17 \
  -e A1_COL=19 -e A2_COL=20 -e MAF_COL=21 \
  -e CASE_PROP=0.3717534 -e SAMPLE_SIZE=34652 -e RUN_FLAGS="--run_gtex_coloc" \
  inferno-advanced:dev \
  /inputs/EUR.IBD.gwas_info03_filtered.1kg_annotated.assoc \
  /inputs/equiv_top_snps.txt /out EQUIV >"$OUT/run.log" 2>&1 || { echo "RUN FAILED"; tail -20 "$OUT/run.log"; exit 1; }

SUMS="$OUT/gtex_gwas_colocalization_analysis/tables/gtex_coloc"
AGG="$OUT/gtex_gwas_colocalization_analysis/tables/EQUIV_gtex_coloc_summaries.txt"   # the aggregated output (this is what the Tier-0.5 refactor produces)
if [ "$MODE" = golden ]; then
  sudo rm -rf "$GOLDEN"; mkdir -p "$GOLDEN"
  (cd "$SUMS" && find . -name '*_summary.txt' | sort | tar -cf - -T -) | tar -C "$GOLDEN" -xf -
  cp "$AGG" "$GOLDEN/_AGGREGATED_gtex_coloc_summaries.txt"
  echo "GOLDEN saved: $(find "$GOLDEN" -name '*_summary.txt' | wc -l) gene summaries"
  ## Lever 3: snapshot the per-gene full_results.txt tree (what the fwrite swap changes)
  mkdir -p "$GOLDEN/full_results"
  (cd "$SUMS" && find . -name '*_full_results.txt' | LC_ALL=C sort | tar -cf - -T -) | tar -C "$GOLDEN/full_results" -xf -
  echo "GOLDEN full_results saved: $(find "$GOLDEN/full_results" -name '*_full_results.txt' | wc -l) files"
else
  # Variant A: per-gene *_summary.txt files are no longer written (consolidated into the in-memory
  # return), so we gate solely on aggregated-output byte-identity + a row-order proof.
  diffs=0
  # NB: use the SAME pattern production enumerates with (gtex_gwas_colocalization_analysis.R:558,
  # "*.summary.txt") so we assert on exactly the production set; it excludes _AGGREGATED_…summaries.txt
  # ("summaries" != "summary") and the _full_results.txt files. Also assert the image is C/POSIX: radix
  # is locale-independent, but list.files byte-orders only under C/POSIX — a future UTF-8 base image
  # would make list.files != radix and silently break byte-identity to the golden, so fail loud here.
  docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp --entrypoint Rscript -v "$GOLDEN":/g:ro inferno-advanced:dev -e '
    loc <- Sys.getlocale("LC_COLLATE")
    if(!(loc %in% c("C","POSIX"))) { cat("LOCALE NOT C/POSIX:", loc, "-- list.files order may diverge from radix\n"); quit(save="no", status=1) }
    lf <- list.files("/g", pattern="*.summary.txt", recursive=TRUE)
    ## Variant A goldens carry NO per-gene *_summary.txt (consolidated in-memory). With no files to
    ## order, the radix==list.files check is moot AND redundant: the aggregated byte-diff below is the
    ## actual order+content gate (any ordering divergence changes the aggregated bytes). The C/POSIX
    ## locale assertion above still runs (the real future-proofing). So skip the order check, do not fail.
    if(!length(lf)) { cat("ORDER CHECK: no golden per-gene files (Variant A) -- ordering gated by the aggregated byte-diff\n"); quit(save="no", status=0) }
    if(!identical(lf, lf[order(lf, method="radix")])) { cat("ORDER MISMATCH: list.files != radix\n"); quit(save="no", status=1) }
    cat("ORDER OK: radix == list.files on", length(lf), "golden paths; LC_COLLATE =", loc, "\n")' \
    || { echo "ORDER ASSERTION FAILED"; exit 1; }
  [ -s "$AGG" ] || { echo "MISSING/EMPTY aggregated output: $AGG"; exit 1; }
  if ! diff -q "$GOLDEN/_AGGREGATED_gtex_coloc_summaries.txt" "$AGG" >/dev/null 2>&1; then
    echo "DIFF: <aggregated> _gtex_coloc_summaries.txt"; diffs=$((diffs+1))
  else
    echo "aggregated summaries: byte-identical"
  fi
  leftover=$(find "$SUMS" -name '*_summary.txt' 2>/dev/null | wc -l)
  [ "$leftover" -eq 0 ] || echo "NOTE: $leftover per-gene *_summary.txt still present (expected 0 under Variant A)"
  ## full_results byte-diff, mode-aware (COLOC_FULLRESULTS=all|hits). all: every GOLDEN file byte-identical
  ## to candidate (default unchanged). hits: every CANDIDATE file byte-identical to golden + strict subset
  ## (0 < candidate < golden); completeness — no needed file missing — is proven by the hits-mode oracle.
  if [ -d "$GOLDEN/full_results" ]; then
    gold_n=$(find "$GOLDEN/full_results" -name '*_full_results.txt' | wc -l)
    cand_n=$(find "$SUMS" -name '*_full_results.txt' | wc -l)
    fr_diffs=0
    if [ "${COLOC_FULLRESULTS:-all}" = "hits" ]; then
      while IFS= read -r rel; do
        cmp -s "$GOLDEN/full_results/$rel" "$SUMS/$rel" || { echo "FR DIFF: $rel"; fr_diffs=$((fr_diffs+1)); }
      done < <(cd "$SUMS" && find . -name '*_full_results.txt' | LC_ALL=C sort)
      if [ "$fr_diffs" -eq 0 ] && [ "$cand_n" -gt 0 ] && [ "$cand_n" -lt "$gold_n" ]; then
        echo "full_results (hits): $cand_n/$gold_n written, all byte-identical to golden (strict subset)"
      else
        echo "full_results (hits) FAIL: diffs=$fr_diffs candidate=$cand_n golden=$gold_n"; diffs=$((diffs+fr_diffs+1))
      fi
    else
      while IFS= read -r rel; do
        cmp -s "$GOLDEN/full_results/$rel" "$SUMS/$rel" || { echo "FR DIFF: $rel"; fr_diffs=$((fr_diffs+1)); }
      done < <(cd "$GOLDEN/full_results" && find . -name '*_full_results.txt' | LC_ALL=C sort)
      if [ "$fr_diffs" -eq 0 ] && [ "$gold_n" -eq "$cand_n" ] && [ "$gold_n" -gt 0 ]; then
        echo "full_results: $gold_n files byte-identical"
      else
        echo "full_results: $fr_diffs byte-diffs; golden=$gold_n candidate=$cand_n"; diffs=$((diffs+fr_diffs+1))
      fi
    fi
  else
    echo "NOTE: no golden full_results snapshot — re-run 'golden'"
  fi
  [ "$diffs" -eq 0 ] && echo "EQUIVALENCE OK" || { echo "EQUIVALENCE FAILED"; exit 1; }
fi
