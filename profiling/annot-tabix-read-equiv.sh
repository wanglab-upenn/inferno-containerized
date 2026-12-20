#!/usr/bin/env bash
# profiling/annot-tabix-read-equiv.sh — prove the tabix query returns the SAME candidate rows as the
# full scan, for the two corpora, before any read-swap is trusted.
#   gtex  : for the 4 scoped IBD SNP positions on chr1/chr6, tabix the Whole_Blood .snpgenes sibling and
#           assert the returned .snpgenes rows == `grep`-by-position over the original file (set+order).
#   homer : for the same positions, tabix the combined sibling and assert the bed columns of the result
#           == awk-overlap (start<=pos<=end) over the original bed (order-identical, sorted-corpus order).
# Requires the siblings to exist (Task 6 re-encodes). See the Increment 2 spec.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DATA="${DATA:-/mnt/ssd1/inferno/data}"
IMG=inferno-advanced:dev
TAGS="$ROOT/_analysis/example-ibd/equiv_top_snps.txt"   # the 4 scoped tags (written by annot-equiv-check.sh)
GTEX_SG="$DATA/GTEx/single_cell_sig_eqtls_v6/sorted/Whole_Blood_Analysis.snpgenes"
HOMER_BED="$DATA/HOMER_motifs/homer.sorted.KnownMotifs.hg19.bed"

# LD-expanded positions are not the tag positions; for a pure READ check we use the tag positions
# themselves (chr<bare>:pos) — sufficient to prove tabix==scan candidate rows. bare chr + pos from col 1/4.
mapfile -t POS < <(awk -F'\t' '{sub("chr","",$1); print $1"\t"$4}' "$TAGS" | sort -u)

echo ">>> GTEx read-equiv (exact rows at the scoped positions)"
for pp in "${POS[@]}"; do bc="${pp%%$'\t'*}"; p="${pp##*$'\t'}"
  cand=$(docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp -v "$DATA":/data:ro --entrypoint tabix "$IMG" "/data/GTEx/single_cell_sig_eqtls_v6/sorted/Whole_Blood_Analysis.snpgenes.tbx.gz" "$bc:$p-$p" | cut -f3- | md5sum | cut -d' ' -f1)
  ref=$(awk -F'\t' -v bc="$bc" -v p="$p" 'NR>1{split($1,a,"_"); if(a[1]==bc && a[2]==p) print}' "$GTEX_SG" | md5sum | cut -d' ' -f1)
  [ "$cand" = "$ref" ] || { echo "GTEX MISMATCH at $bc:$p ($cand vs $ref)"; exit 1; }
done
echo "GTEx read-equiv OK on ${#POS[@]} positions"

echo ">>> HOMER read-equiv (closed-interval overlap at the scoped positions)"
for pp in "${POS[@]}"; do bc="${pp%%$'\t'*}"; p="${pp##*$'\t'}"
  cand=$(docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp -v "$DATA":/data:ro --entrypoint tabix "$IMG" "/data/HOMER_motifs/homer.sorted.KnownMotifs.hg19.bed.tbx.gz" "chr$bc:$p-$p" | awk -F'\t' -v p="$p" '$2<=p && p<=$3' | cut -f1-6 | md5sum | cut -d' ' -f1)
  ref=$(awk -F'\t' -v c="chr$bc" -v p="$p" '$1==c && $2<=p && p<=$3' "$HOMER_BED" | md5sum | cut -d' ' -f1)
  [ "$cand" = "$ref" ] || { echo "HOMER MISMATCH at chr$bc:$p ($cand vs $ref)"; exit 1; }
done
echo "HOMER read-equiv OK on ${#POS[@]} positions"
echo "ANNOT-TABIX READ-EQUIV PASSED"
