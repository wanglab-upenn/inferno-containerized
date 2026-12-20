#!/usr/bin/env bash
# scripts/index-1000g-tabix.sh — build tabix .tbi indexes for the 1000G phase3 VCFs.
# The VCFs are already BGZF, so this is INDEX-ONLY (no recompression, no data mutation; the .tbi
# sits beside each .vcf.gz where expand_ld_snps reads it). Idempotent + fail-loud. tabix runs inside
# inferno-advanced:dev (tabix may not be on the host), with the 1000G dir mounted read-write so the
# .tbi can be written next to the data.
#   usage: index-1000g-tabix.sh [EUR|all]   (default EUR = the oracle population)
set -euo pipefail
DATA="${DATA:-${INFERNO_DATA:-/mnt/ssd1/inferno/data}}"
KGROOT="$DATA/1000_genomes/phase3/sorted_files"
SEL="${1:-EUR}"
[ -d "$KGROOT" ] || { echo "FAIL: 1000G dir missing: $KGROOT"; exit 2; }
if [ "$SEL" = "all" ]; then POPS="AFR AMR EAS EUR SAS"; else POPS="$SEL"; fi
docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp -v "$KGROOT":/kg --entrypoint bash inferno-advanced:dev -lc '
  set -euo pipefail
  built=0; skipped=0
  for pop in '"$POPS"'; do
    shopt -s nullglob
    files=( /kg/"$pop"/*.vcf.gz )
    [ "${#files[@]}" -gt 0 ] || { echo "FAIL: no vcf.gz in /kg/$pop"; exit 2; }
    for vcf in "${files[@]}"; do
      if [ -f "$vcf.tbi" ] && [ "$vcf.tbi" -nt "$vcf" ]; then skipped=$((skipped+1)); continue; fi
      tabix -p vcf -f "$vcf"
      tabix -l "$vcf" >/dev/null
      built=$((built+1))
    done
  done
  echo "1000G tabix index: built=$built skipped=$skipped (pops: '"$POPS"')"
'
