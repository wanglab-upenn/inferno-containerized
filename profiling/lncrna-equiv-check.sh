#!/usr/bin/env bash
# profiling/lncrna-equiv-check.sh — fast equivalence gate for the lncRNA refactor.
#   golden: bash profiling/lncrna-equiv-check.sh golden   # CURRENT image -> save reference tables
#   check : bash profiling/lncrna-equiv-check.sh check    # rebuilt image -> byte-diff vs reference
# Scoped to chr21+chr22 (via run-lncrna-profile.sh's scoping) so it finishes in minutes.
# Compares the per-lncRNA correlation tables (incl. the p-value columns). Byte-identical = equivalent.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MODE="${1:?usage: lncrna-equiv-check.sh golden|check}"
WORK=$ROOT/_analysis/lncrna-profile
OUTTAB=$WORK/out/gtex_lncRNA_correlation_analysis            # produced by run-lncrna-profile.sh
GOLDEN=$ROOT/_analysis/reference/advanced/lncrna_golden_tables

# run the (current or rebuilt) image's lncRNA step on the scoped chr21+chr22 input.
# NOTE: run-lncrna-profile.sh bind-mounts the INSTRUMENTED copy; for the gate we want the
# PRODUCTION script as it sits in the image, so override the mounted script to the image's own.
CHRS="chr21 chr22" LNCRNA_EQUIV=1 bash "$ROOT/profiling/run-lncrna-profile.sh" >"$WORK/equiv-$MODE.log" 2>&1 \
  || { echo "RUN FAILED"; tail -25 "$WORK/equiv-$MODE.log"; exit 1; }

# the tables we gate on (relative paths under the lncRNA output dir). These are deterministic
# per-lncRNA outputs. We EXCLUDE lncRNA_corr_summary.txt -- it appends a non-deterministic
# "Computing all expression correlations took N seconds" timing line (script L363), so a raw
# byte-diff would always fail; its threshold counts are a function of the per-lncRNA tables
# (which ARE diffed) and are covered by the 4750 oracle (the final gate).
collect() { (cd "$1" && find full_correlation_tables tables -type f \( -name '*_correlations.txt' \
              -o -name '*_correlated_genes_*spearman.txt' \) | sort); }

if [ "$MODE" = golden ]; then
  sudo rm -rf "$GOLDEN"; mkdir -p "$GOLDEN"
  (cd "$OUTTAB" && collect "$OUTTAB" | tar -cf - -T -) | tar -C "$GOLDEN" -xf -
  echo "GOLDEN saved: $(find "$GOLDEN" -type f | wc -l) lncRNA tables"
else
  n=0; diffs=0
  while IFS= read -r rel; do
    n=$((n+1))
    if ! diff -q "$GOLDEN/$rel" "$OUTTAB/$rel" >/dev/null 2>&1; then echo "DIFF: $rel"; diffs=$((diffs+1)); fi
  done < <(collect "$OUTTAB")
  miss=$(comm -23 <(cd "$GOLDEN" && find . -type f | sed 's|^\./||' | sort) \
                  <(collect "$OUTTAB") | wc -l)
  echo "compared $n tables; $diffs content diffs; $miss missing vs golden"
  [ "$diffs" -eq 0 ] && [ "$miss" -eq 0 ] && echo "EQUIVALENCE OK" || { echo "EQUIVALENCE FAILED"; exit 1; }
fi
