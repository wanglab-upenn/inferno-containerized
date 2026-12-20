#!/usr/bin/env bash
# profiling/tabix-read-equiv.sh — run the Tier-1 read-equivalence check on scoped (chr,tissue) files.
# For each (bare_chr, tissue), compute the chr's MERGED ±500kb IBD windows (mirroring production's
# merge_intervals) and assert the tabix read == the zcat whole-file subset, byte+order identical.
# Requires the .tbx siblings to exist (re-encode first). See the Tier-1 spec.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DATA="${DATA:-/mnt/ssd1/inferno/data}"
TAGS="$ROOT/_analysis/example-ibd/european_60_top_IBD_SNPs_by_GWAS.txt"
IMG=inferno-advanced:dev
GDIR=advanced/GTEx_v6p_all_data

# merged "barechr:s-e" windows for a chromosome, from the IBD tag positions (±500kb, clamp>=1)
merged_for_chr() { # $1 = bare chr (e.g. 1)
  awk -F'\t' -v c="chr$1" -v f=500000 '$1==c{s=$4-f; if(s<1)s=1; print s"\t"$4+f}' "$TAGS" \
  | sort -k1,1n \
  | awk -v c="$1" 'NR==1{ms=$1;me=$2;next} {if($1<=me){if($2>me)me=$2}else{print c":"ms"-"me;ms=$1;me=$2}} END{if(NR)print c":"ms"-"me}'
}

check_one() { # $1 = bare chr ; $2 = tissue
  local bc="$1" tiss="$2"
  local gz="/data/$GDIR/$tiss/${tiss}_Analysis.v6p.all_snpgene_pairs.chr${bc}.txt.gz"
  local tbx="/data/$GDIR/$tiss/${tiss}_Analysis.v6p.all_snpgene_pairs.chr${bc}.txt.tbx.gz"
  mapfile -t regs < <(merged_for_chr "$bc")
  [ "${#regs[@]}" -gt 0 ] || { echo "no chr$bc IBD windows — skipping $tiss"; return 0; }
  echo ">>> read-equiv chr$bc / $tiss : ${regs[*]}"
  docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp -v "$DATA":/data:ro -v "$ROOT/profiling":/prof:ro --entrypoint Rscript "$IMG" \
    /prof/tabix-read-equiv.R "$gz" "$tbx" "${regs[@]}"
}

check_one 1 Whole_Blood
check_one 6 Whole_Blood
echo "READ-EQUIV GATE PASSED"
