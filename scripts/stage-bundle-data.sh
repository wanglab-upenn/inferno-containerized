#!/usr/bin/env bash
# scripts/stage-bundle-data.sh — turn the public data bundle (full_INFERNO_annotations.tar.gz) into the data
# layout this pipeline reads (config.template.cfg), then build the 1000 Genomes phase 3 files it needs.
#
# The bundle is the original INFERNO distribution: flat folders (FANTOM5_enhancers/, roadmap_chromHMM/, ...)
# and 1000 Genomes phase 1. This script extracts what the pipeline reads in ONE pass over the archive, moves
# each file to the path the config expects, and runs scripts/build-1000g-phase3.sh. Bundle folders the
# pipeline does not read (1kg_data/, 1kg_ref_summaries/: 208 GB) are skipped.
#
#   DATA=/path/to/data TARBALL=/path/to/full_INFERNO_annotations.tar.gz bash scripts/stage-bundle-data.sh
#
# Env: DATA (default /mnt/ssd1/inferno/data), TARBALL (default <repo>/full_INFERNO_annotations.tar.gz),
#      ADVANCED=0 to skip the GTEx data of the advanced steps (117 GB unpacked), KG=0 to skip the 1000 Genomes
#      build, POPS / JOBS passed on to build-1000g-phase3.sh.
# Space: about 160 GB with ADVANCED=1 (42 GB without), plus ~12 GB for 1000 Genomes and 15.5 GB of temporary
# downloads. Takes a while: the archive is read once from start to end.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DATA="${DATA:-/mnt/ssd1/inferno/data}"
TARBALL="${TARBALL:-$ROOT/full_INFERNO_annotations.tar.gz}"
ADVANCED="${ADVANCED:-1}"
mkdir -p "$DATA"; DATA="$(realpath "$DATA")"
STAGE="$DATA/.bundle-extract"

base_dirs=(FANTOM5_enhancers GTEx_v6_sig_eQTLs HOMER_motifs roadmap_chromHMM targetscan_predictions
           unstranded_partition_dir single_files hg19_reference)
adv_dirs=(GTEx_v6p_all_data GTEx_v6p_RNAseq)
want=("${base_dirs[@]}"); [ "$ADVANCED" = 1 ] && want+=("${adv_dirs[@]}")
members=(); for d in "${want[@]}"; do members+=("full_INFERNO_annotations/$d"); done

if [ -e "$DATA/.bundle-staged" ]; then
    echo ">>> bundle already staged in $DATA ($(cat "$DATA/.bundle-staged")); delete that file to stage again"
else
mkdir -p "$STAGE"
if [ ! -e "$STAGE/.extracted" ]; then
    [ -f "$TARBALL" ] || { echo "FAIL: bundle not found at $TARBALL (set TARBALL=)" >&2; exit 2; }
    echo ">>> extracting ${want[*]} from $(basename "$TARBALL") (one pass over 142 GB)"
    if command -v pigz >/dev/null; then unz=(pigz -dc); else unz=(gzip -dc); fi
    "${unz[@]}" "$TARBALL" | tar x -C "$STAGE" --strip-components=1 "${members[@]}"
    date > "$STAGE/.extracted"
fi

place() {   # place <bundle path under STAGE> <destination path under DATA>: hard link (a copy if that fails)
    local src="$STAGE/$1" dst="$DATA/$2"
    mkdir -p "$(dirname "$dst")"
    if [ -e "$dst" ] && [ ! -e "$src" ]; then return 0; fi       # placed by an earlier run
    [ -e "$src" ] || { echo "FAIL: $1 is not in the bundle" >&2; exit 1; }
    ln -f "$src" "$dst" 2>/dev/null || cp -p "$src" "$dst"
}
place_dir() {   # place_dir <bundle folder> <destination folder>: every file of a flat folder
    local f
    mkdir -p "$DATA/$2"
    for f in "$STAGE/$1"/*; do place "$1/$(basename "$f")" "$2/$(basename "$f")"; done
}

echo ">>> arranging the base annotation data"
place_dir FANTOM5_enhancers        FANTOM5/Enhancers/facet_expressed_enhancers/sorted
place_dir GTEx_v6_sig_eQTLs        GTEx/single_cell_sig_eqtls_v6/sorted
place_dir roadmap_chromHMM         roadmap/chromHMM/sorted
place_dir targetscan_predictions   targetscan/targetscan_7.1/all_predictions/sorted_bed_files
place_dir unstranded_partition_dir refgenomes/hg19/unstranded_utr_partition_final_files
for f in homer.sorted.KnownMotifs.hg19.bed homer.sorted.KnownMotifs.hg19.sequence.txt custom.motifs; do
    place "HOMER_motifs/$f" "HOMER_motifs/$f"; done
place hg19_reference/hg19_refseq_exons.sorted.bed            refgenomes/hg19/hg19_refseq_exons.sorted.bed
place hg19_reference/hg19_exons_xref.txt                     refgenomes/hg19/hg19_exons_xref.txt
place single_files/DASHR.sncRNA.hg19.sorted.bed              refgenomes/hg19/DASHR.sncRNA.hg19.sorted.bed
place single_files/enhancer_tss_associations.bed             FANTOM5/Enhancers/enhancer_tss_associations.bed
place single_files/fantom5_classes.txt                       FANTOM5/Enhancers/fantom5_classes.txt
place single_files/gtex_classes.txt                          GTEx/gtex_classes.txt
place single_files/roadmap_classes.txt                       roadmap/roadmap_classes.txt
place single_files/wgEncodeRegTfbsClusteredWithCellsV3.sorted.bed factorbook/wgEncodeRegTfbsClusteredWithCellsV3.sorted.bed

echo ">>> arranging the advanced-step data under advanced/"
place_dir single_files   advanced/single_files
place_dir hg19_reference advanced/hg19_reference
if [ "$ADVANCED" = 1 ]; then
    for d in "${adv_dirs[@]}"; do
        if [ -d "$STAGE/$d" ]; then
            [ -e "$DATA/advanced/$d" ] && { echo "FAIL: $DATA/advanced/$d already exists" >&2; exit 1; }
            mv "$STAGE/$d" "$DATA/advanced/$d"
        fi
    done
fi
rm -rf "$STAGE"   # everything left in it has a hard link or a copy in its final place
date > "$DATA/.bundle-staged"
fi

if [ "${KG:-1}" = 1 ]; then
    echo ">>> building the 1000 Genomes phase 3 files"
    DATA="$DATA" bash "$ROOT/scripts/build-1000g-phase3.sh"
fi

echo ">>> checking"
DATA="$DATA" bash "$ROOT/scripts/verify-data.sh"
echo "DONE: $DATA ($(du -sh "$DATA" | cut -f1))"
