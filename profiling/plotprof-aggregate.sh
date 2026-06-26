#!/usr/bin/env bash
# plotprof-aggregate.sh <_plotprof.tsv> — sum plotting wall-time per script + total, from the
# PLOTPROF rows the plotprof-rprofile.R shim writes (PLOTPROF<TAB>script<TAB>pid<TAB>elapsed_sec).
set -euo pipefail
F="${1:?usage: plotprof-aggregate.sh <_plotprof.tsv>}"
awk -F'\t' '$1=="PLOTPROF"{sec[$2]+=$4; n[$2]++; tot+=$4; ntot++}
END{
  if(ntot==0){print "no PLOTPROF rows"; exit 1}
  for(s in sec) printf "%.1f\t%s\t%d figs\n", sec[s], s, n[s];
  printf "%.1f\tTOTAL\t%d figs\n", tot, ntot;
}' "$F" | sort -rn
