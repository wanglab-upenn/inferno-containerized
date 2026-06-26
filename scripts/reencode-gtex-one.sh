#!/usr/bin/env bash
# scripts/reencode-gtex-one.sh — per-file order-preserving GTEx -> bgzip+tabix encoder.
# Runs INSIDE inferno-advanced:dev (has bgzip/tabix). Arg: the .txt.gz path (in-container).
# Prepends bare-chr+pos parsed from variant_id and bgzips WITHOUT sorting (the source is already
# position-sorted), tabix-indexes, asserts cmp(strip 2 cols)==original (proves byte order preserved),
# then atomically renames temp->final. Exits non-zero (leaving no sibling) on any failure.
set -euo pipefail
gz="${1:?usage: reencode-gtex-one.sh <file.txt.gz>}"
tbx="${gz%.txt.gz}.txt.tbx.gz"; tmp="$tbx.tmp.$$"
trap 'rm -f "$tmp" "$tmp.tbi"' EXIT
zcat "$gz" | awk -F'\t' 'BEGIN{OFS="\t"}{split($2,a,"_"); print a[1],a[2],$0}' | bgzip > "$tmp"
tabix -s1 -b2 -e2 "$tmp"
cmp <(zcat "$tmp" | cut -f3-) <(zcat "$gz") || { echo "FIDELITY FAIL (order/content differs): $gz" >&2; exit 3; }
mv -f "$tmp" "$tbx"; mv -f "$tmp.tbi" "$tbx.tbi"
trap - EXIT
echo "OK: $tbx"
