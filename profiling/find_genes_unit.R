#!/usr/bin/env Rscript
## Proves find_genes_first_run() reproduces the early-exit awk (single-id + multi-id/LD pattern)
## at a multi-allelic position, independent of the IBD region set.
library(data.table)
find_genes_first_run <- function(vid_vec, gene_vec, target_ids) {
    hit <- vid_vec %in% target_ids; first <- which(hit)[1L]
    if(is.na(first)) return(character(0))
    n <- length(hit); run_end <- first
    while(run_end < n && isTRUE(hit[run_end + 1L])) run_end <- run_end + 1L
    sort(unique(gene_vec[first:run_end]))
}
f <- "/data/advanced/GTEx_v6p_all_data/Adipose_Subcutaneous/Adipose_Subcutaneous_Analysis.v6p.all_snpgene_pairs.chr1.txt.gz"
hdr <- c("gene_id","variant_id","tss_distance","pval_nominal","slope","slope_se")
dt <- fread(cmd=paste0("zcat ", f), header=FALSE, sep="\t", col.names=hdr,
            colClasses=c("character","character","numeric","numeric","numeric","numeric"))
awk_first_run <- function(cond) system(paste0("zcat ", f,
    " | awk -F'\t' 'BEGIN{SNP_OBS=\"\"} {if(", cond, ") {SNP_OBS=\"Yes\"; print $1} else if(SNP_OBS) {exit;}}' | sort -u"),
    intern=TRUE)
ok <- TRUE
## Test 1: single id at a multi-allelic position
vid <- "1_886817_C_T_b37"
ref1  <- awk_first_run(paste0("$2==\"", vid, "\""))
mine1 <- find_genes_first_run(dt$variant_id, dt$gene_id, vid)
naive <- sort(unique(dt$gene_id[dt$variant_id==vid]))
cat("T1 single-id  awk:", length(ref1), " helper:", length(mine1), " naive(%in%):", length(naive), "\n")
if(!identical(ref1, mine1)) { cat("T1 FAILED\n"); ok <- FALSE }
if(length(naive) <= length(mine1)) cat("  (note: naive not larger here -- pick another multi-allelic vid to exercise the gap)\n")
## Test 2: multi-id (LD pattern) -- two co-located interleaved variant_ids OR'd together
vids2 <- c("1_886817_C_T_b37", "1_886817_C_CATTTT_b37")
cond2 <- paste(sprintf("$2==\"%s\"", vids2), collapse=" || ")
ref2  <- awk_first_run(cond2)
mine2 <- find_genes_first_run(dt$variant_id, dt$gene_id, vids2)
cat("T2 multi-id   awk:", length(ref2), " helper:", length(mine2), "\n")
if(!identical(ref2, mine2)) { cat("T2 FAILED\n"); ok <- FALSE }
if(ok) cat("UNIT OK: helper == awk (single + multi-id)\n") else { cat("UNIT FAILED\n"); quit(status=1) }
