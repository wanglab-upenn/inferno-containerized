#!/usr/bin/env bash
# scripts/validate.sh — validate the container's SCZ2 run against the reference oracle.
#
# NOTE: the oracle's *_annotation_overlap_summary.txt on disk is TRUNCATED to one line — prod
# writes it onto a goofys S3 mount with `tee -a`, and goofys does not support append
# ("Operation not supported"), so only the first metric persisted there. The COMPLETE reference
# summary survives in the oracle's full_pipeline_log. We therefore compare the canonical metric
# lines (LD-expansion SNP count + per-annotation overlap counts), which are path/run-id free, on
# BOTH sides extracted from their logs/summaries. Our container writes to ext4, so our summary
# file is complete; we still union it with our run log for robustness.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
OUT="$ROOT/_analysis/example/out"
REF_SUMMARY="$ROOT/examples/SCZ2_128_reference_metrics.txt"   # taken from the reference run's full pipeline log

metric_re='([0-9]+ unique SNPs found by LD expansion|Number of [A-Za-z0-9 -]*: [0-9]+ \(\.[0-9]+ of total\))'
extract() { { grep -ahoE "$metric_re" "$@" 2>/dev/null || true; } | sort -u; }

[ -d "$OUT" ] || { echo "FAIL: no run output in $OUT; run scripts/run-example.sh first"; exit 2; }
mine_summary=$(find "$OUT" -name '*annotation_overlap_summary*' 2>/dev/null | head -1)
echo "our summary file: ${mine_summary:-<none>}"
echo "oracle metrics:   $REF_SUMMARY"
[ -s "$REF_SUMMARY" ] || { echo "FAIL: oracle summary metrics missing"; exit 2; }

mine=$(extract "$mine_summary" "$OUT/run.log")
ref=$(cat "$REF_SUMMARY" | sort -u)

echo; echo "=== OUR METRICS ==="; echo "$mine"
echo; echo "=== ORACLE METRICS ==="; echo "$ref"
echo
if diff <(echo "$ref") <(echo "$mine") > "$OUT/summary.diff"; then
  echo "MATCH: all $(echo "$ref" | grep -c .) reference metrics reproduced exactly."
else
  echo "DIFF (see $OUT/summary.diff):"; cat "$OUT/summary.diff"
  echo
  echo "Triage: lines only in oracle (<) = we under-produced; only in ours (>) = we produced extra."
  echo "Extra metrics on our side (e.g. DASHR/TargetScan that the oracle log didn't echo) are not"
  echo "necessarily failures — confirm the 6 core counts (LD/enhancer/FactorBook/HOMER/eQTL/roadmap) match."
  exit 1
fi
