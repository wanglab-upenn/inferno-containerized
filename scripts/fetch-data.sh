#!/usr/bin/env bash
# scripts/fetch-data.sh — pull the config-referenced annotation data from prod.
set -euo pipefail
REMOTE="${REMOTE:?set REMOTE=user@your-data-host (the box holding /mnt/data)}"
DEST="${DATA:-/mnt/ssd1/inferno/data}"
mkdir -p "$DEST"

# (src under /mnt/data on prod : dest subpath) — preserves the layout the config expects
PATHS=(
  "refgenomes/hg19"
  "FANTOM5/Enhancers"
  "GTEx/single_cell_sig_eqtls_v6"
  "GTEx/gtex_classes.txt"
  "FANTOM5/Enhancers/fantom5_classes.txt"
  "roadmap/chromHMM"
  "roadmap/roadmap_classes.txt"
  "factorbook"
  "HOMER_motifs"
  "targetscan/targetscan_7.1"
  "1000_genomes/phase3"
  "INFERNO/input/all_1kg_phase3_snps.hg19.txt.gz"   # rsID-lookup DB (website rsID submission path)
)
for p in "${PATHS[@]}"; do
  echo ">>> $p"
  mkdir -p "$DEST/$(dirname "$p")"
  # --rsync-path="sudo rsync" reads root-owned prod files as root WITHOUT mutating prod perms
  # (ubuntu has passwordless sudo). -aH preserves links/perms; --partial resumes interruptions.
  rsync -aH --info=progress2 --partial --rsync-path="sudo rsync" \
    "$REMOTE:/mnt/data/$p" "$DEST/$(dirname "$p")/"
done
echo "DONE. Footprint:"; du -sh "$DEST"
