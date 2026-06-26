#!/usr/bin/env bash
# profiling/roadmap-heatmap-cmp.sh — APPEARANCE gate for the parallelized Roadmap per-state
# heatmap loop (analyze_roadmap_chromhmm_function.R:186). These PNGs are byte-deterministic
# run-to-run and serial/parallel-invariant (cairo, no tIME chunk — verified 2026-06-17), so a
# plain `cmp` is an EXACT appearance check; no pixel-diff tooling is needed (none exists in-image).
# annot-equiv-check.sh EXCLUDES *.png, so this is the ONLY gate that protects these plots.
#   usage: roadmap-heatmap-cmp.sh <golden-roadmap-plots-dir> <candidate-roadmap-plots-dir>
set -euo pipefail
GP="${1:?usage: roadmap-heatmap-cmp.sh <golden-roadmap-plots-dir> <candidate-roadmap-plots-dir>}"
CP="${2:?usage: roadmap-heatmap-cmp.sh <golden-roadmap-plots-dir> <candidate-roadmap-plots-dir>}"
shopt -s nullglob
pat='_state_by_variant_heatmap_'   # per-state PNGs only; the combined '_tissue_...' plot is a PDF (excluded by *.png)
n=0; bad=0
for f in "$GP"/*"$pat"*.png; do
  b=$(basename "$f"); n=$((n+1))
  if ! cmp -s "$f" "$CP/$b"; then echo "DIFFER or MISSING in candidate: $b"; bad=$((bad+1)); fi
done
if [ "$n" -eq 0 ]; then echo "FAIL: no golden per-state heatmaps matched in $GP"; exit 2; fi
for f in "$CP"/*"$pat"*.png; do
  b=$(basename "$f"); [ -e "$GP/$b" ] || { echo "EXTRA in candidate (absent from golden): $b"; bad=$((bad+1)); }
done
echo "roadmap per-state heatmaps: compared $n golden file(s), $bad mismatch(es)"
if [ "$bad" -eq 0 ]; then echo "ROADMAP STATE HEATMAPS BYTE-IDENTICAL"; else echo "ROADMAP STATE HEATMAP APPEARANCE REGRESSION"; exit 1; fi
