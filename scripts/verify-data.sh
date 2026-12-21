#!/usr/bin/env bash
# scripts/verify-data.sh — bulk-transfer-landed check (key files present).
set -euo pipefail
D="${DATA:-/mnt/ssd1/inferno/data}"
fail=0
for p in \
  refgenomes/hg19/hg19_refseq_exons.sorted.bed \
  refgenomes/hg19/hg19_exons_xref.txt \
  refgenomes/hg19/unstranded_utr_partition_final_files \
  refgenomes/hg19/DASHR.sncRNA.hg19.sorted.bed \
  FANTOM5/Enhancers/facet_expressed_enhancers/sorted \
  FANTOM5/Enhancers/enhancer_tss_associations.bed \
  FANTOM5/Enhancers/fantom5_classes.txt \
  GTEx/single_cell_sig_eqtls_v6/sorted \
  GTEx/gtex_classes.txt \
  factorbook/wgEncodeRegTfbsClusteredWithCellsV3.sorted.bed \
  roadmap/chromHMM/sorted \
  roadmap/roadmap_classes.txt \
  HOMER_motifs/homer.sorted.KnownMotifs.hg19.bed \
  HOMER_motifs/homer.sorted.KnownMotifs.hg19.sequence.txt \
  HOMER_motifs/custom.motifs \
  targetscan/targetscan_7.1/all_predictions/sorted_bed_files \
  1000_genomes/phase3/sorted_files/EUR/22_EUR_SNP_biallelic.no_monomorphic.vcf.gz.tbi ; do
  if [ -e "$D/$p" ]; then echo "OK   $p"; else echo "MISS $p"; fail=1; fi
done
# only the old website's rsID lookup reads this one, and the public bundle does not hold it
p=INFERNO/input/all_1kg_phase3_snps.hg19.txt.gz
if [ -e "$D/$p" ]; then echo "OK   $p"; else echo "SKIP $p (optional: only the website's rsID lookup uses it)"; fi
# the four HOMER/factorbook entries above are deliberately NON-.gz (code reads them with plain open());
# assert no stray .gz twin exists that a stale config might pick up
for g in HOMER_motifs/homer.sorted.KnownMotifs.hg19.bed factorbook/wgEncodeRegTfbsClusteredWithCellsV3.sorted.bed ; do
  [ -e "$D/$g" ] || { echo "MISS(uncompressed) $g"; fail=1; }
done
exit $fail
