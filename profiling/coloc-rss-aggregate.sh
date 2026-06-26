#!/usr/bin/env bash
# coloc-rss-aggregate.sh DIR — summarize per-fork peak RSS (VmHWM) from a COLOC_PROFILE=1 run.
# Reads every _rss_*.tsv (rows: RSS<TAB>chr<TAB>tiss<TAB>VmHWM_kb) under DIR and prints
# min / median / max peak RSS in MB across forks. min ~= parent footprint baseline; the keep-vs-auto
# delta on any of these ~= the dropped parent objects.
set -euo pipefail
DIR="${1:?usage: coloc-rss-aggregate.sh <gtex_coloc dir with _rss_*.tsv>}"
awk -F'\t' '$1=="RSS"{v[n++]=$4/1024}
END{
  if(n==0){print "no _rss rows found"; exit 1}
  asort(v);
  printf "forks=%d  min=%.0f MB  median=%.0f MB  max=%.0f MB\n",
    n, v[1], v[int((n+1)/2)], v[n]
}' "$DIR"/_rss_*.tsv
