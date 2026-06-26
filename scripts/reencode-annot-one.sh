#!/usr/bin/env bash
# scripts/reencode-annot-one.sh — per-file annotation corpus -> bgzip+tabix encoder. Runs IN-IMAGE.
#   gtex  <f.snpgenes>            : prepend bare-chr+pos parsed from the `snp` variant-id (col 1); the
#                                    header line gets literal placeholders and is skipped by tabix -S 1.
#                                    -> <f>.snpgenes.tbx.gz (+ .tbi). cmp(zcat|cut -f3-) == original.
#   homer <f.bed> <seqfile>      : paste the sorted BED with its line-paired seq file (assert equal line
#                                    counts) -> <f>.bed.tbx.gz (+ .tbi), tabix -s1 -b2 -e3 (generic,
#                                    1-based FULLY-CLOSED [b,e]) so chr:P-P reproduces the code's
#                                    motif_start<=snp_pos<=motif_end EXACTLY. NOT -p bed (0-based half-open
#                                    drops pos==start). cmp(zcat|cut -f1-6)==bed AND cmp(zcat|cut -f7-)==seq.
set -euo pipefail
KIND="${1:?usage: reencode-annot-one.sh <gtex f.snpgenes | homer f.bed seqfile>}"
case "$KIND" in
  gtex)
    src="${2:?gtex needs <f.snpgenes>}"; tbx="${src}.tbx.gz"; tmp="$tbx.tmp.$$"
    trap 'rm -f "$tmp" "$tmp.tbi"' EXIT
    awk -F'\t' 'BEGIN{OFS="\t"} NR==1{print "_chr","_pos",$0; next} {split($1,a,"_"); print a[1],a[2],$0}' "$src" | bgzip > "$tmp"
    tabix -s1 -b2 -e2 -S 1 "$tmp"
    cmp <(zcat "$tmp" | cut -f3-) "$src" || { echo "FIDELITY FAIL (gtex): $src" >&2; exit 3; }
    mv -f "$tmp" "$tbx"; mv -f "$tmp.tbi" "$tbx.tbi"; trap - EXIT; echo "OK: $tbx" ;;
  homer)
    src="${2:?homer needs <f.bed>}"; seq="${3:?homer needs <seqfile>}"; tbx="${src}.tbx.gz"; tmp="$tbx.tmp.$$"
    trap 'rm -f "$tmp" "$tmp.tbi"' EXIT
    nb=$(wc -l < "$src"); ns=$(wc -l < "$seq")
    [ "$nb" = "$ns" ] || { echo "FIDELITY FAIL (homer line counts differ: bed=$nb seq=$ns): $src" >&2; exit 3; }
    paste "$src" "$seq" | bgzip > "$tmp"
    tabix -s1 -b2 -e3 "$tmp"
    cmp <(zcat "$tmp" | cut -f1-6) "$src" || { echo "FIDELITY FAIL (homer bed cols): $src" >&2; exit 3; }
    cmp <(zcat "$tmp" | cut -f7-)  "$seq" || { echo "FIDELITY FAIL (homer seq cols): $src" >&2; exit 3; }
    mv -f "$tmp" "$tbx"; mv -f "$tmp.tbi" "$tbx.tbi"; trap - EXIT; echo "OK: $tbx" ;;
  *) echo "unknown KIND: $KIND" >&2; exit 2 ;;
esac
