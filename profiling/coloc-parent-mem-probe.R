#!/usr/bin/env Rscript
## coloc-parent-mem-probe.R — measure the real R-resident footprint of the two COLOC parent
## objects that are COW-inherited by every mclapply fork:
##   (A) ensembl_xref  — read verbatim as in gtex_gwas_colocalization_analysis.R:220, used ONLY to
##       build gene_name_lookup (line 249), never referenced again.
##   (B) chr_ctx[[*]]$rsid_match — the per-chromosome GTEx-ID->rsID match tables, read verbatim as
##       in lines 326-329 and stored for EVERY chr in chr_ctx (line 369); read only by the
##       locuszoom branch (line 558), which is gated by exists("locuszoom") (OFF by default).
## Reports object.size for each so we can rank the levers and size the parent-footprint win.
## Side-channel measurement only; reads the same data files the production script reads.

args <- commandArgs(trailingOnly=TRUE)
hg19_ensembl_ref_file <- args[1]
gtex_rsid_match       <- args[2]
chrs                  <- strsplit(args[3], ",")[[1]]

mb <- function(x) as.numeric(object.size(x))/1024^2

cat("==== COLOC PARENT MEM PROBE ====\n")

## (A) ensembl_xref — verbatim line 220
ensembl_xref <- read.table(hg19_ensembl_ref_file, header=T, sep="\t", quote="",
                           comment.char="", as.is=T, col.names=c("tx_id","gene_id","gene_name"))
## the derived lookup that is actually used in the fork (lines 247-249)
.first_xref <- !duplicated(ensembl_xref$gene_id)
gene_name_lookup <- ensembl_xref$gene_name[.first_xref]
names(gene_name_lookup) <- ensembl_xref$gene_id[.first_xref]
cat(sprintf("ensembl_xref_MB\t%.1f\t(rows=%d)\n", mb(ensembl_xref), nrow(ensembl_xref)))
cat(sprintf("gene_name_lookup_MB\t%.1f\t(the part actually used in the fork)\n", mb(gene_name_lookup)))
cat(sprintf("ensembl_xref_DEAD_after_lookup_MB\t%.1f\n", mb(ensembl_xref)))

## (B) per-chr rsid_match — verbatim lines 326-329, summed over the chrs the parent builds
total_rsid_mb <- 0; total_rows <- 0
for(this_chr in chrs) {
    m <- read.table(pipe(paste0("awk -F$'\t' '$1==\"Chr\" || $1==",
                                gsub("chr","",this_chr), "' ", gtex_rsid_match)),
                    header=T, sep="\t", quote="", as.is=T)
    sz <- mb(m); total_rsid_mb <- total_rsid_mb + sz; total_rows <- total_rows + nrow(m)
    cat(sprintf("rsid_match\t%s\t%.1f MB\trows=%d\n", this_chr, sz, nrow(m)))
}
cat(sprintf("rsid_match_TOTAL_held_in_chr_ctx_MB\t%.1f\t(rows=%d, over %d chrs)\n",
            total_rsid_mb, total_rows, length(chrs)))

cat("\n---- SUMMARY (parent dead-weight when locuszoom OFF) ----\n")
cat(sprintf("Lever B  rsid_match tables : %.1f MB\n", total_rsid_mb))
cat(sprintf("Lever A  ensembl_xref      : %.1f MB\n", mb(ensembl_xref)))
cat(sprintf("Combined removable         : %.1f MB\n", total_rsid_mb + mb(ensembl_xref)))
cat("==== END PROBE ====\n")
