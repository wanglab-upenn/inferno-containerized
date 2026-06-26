#!/usr/bin/env bash
# profiling/fullresults-corpus-diff.sh — byte-diff every *_full_results.txt between a golden gtex_coloc
# tree (write.table) and a candidate gtex_coloc tree (fwrite). The definitive Lever-3 gate.
#   bash profiling/fullresults-corpus-diff.sh <golden_gtex_coloc_dir> <candidate_gtex_coloc_dir>
set -euo pipefail
GOLD="${1:?golden gtex_coloc dir}"; CAND="${2:?candidate gtex_coloc dir}"
diffs=0; n=0
while IFS= read -r rel; do
  n=$((n+1))
  cmp -s "$GOLD/$rel" "$CAND/$rel" || { echo "DIFF: $rel"; diffs=$((diffs+1)); }
done < <(cd "$GOLD" && find . -name '*_full_results.txt' | LC_ALL=C sort)
gc=$(find "$GOLD" -name '*_full_results.txt' | wc -l)
cc=$(find "$CAND" -name '*_full_results.txt' | wc -l)
echo "golden=$gc candidate=$cc compared=$n byte-diffs=$diffs"
if [ "$diffs" -eq 0 ] && [ "$gc" -eq "$cc" ] && [ "$n" -eq "$gc" ]; then
  echo "FULLRESULTS CORPUS BYTE-IDENTICAL"
else
  echo "FULLRESULTS CORPUS MISMATCH"; exit 1
fi
