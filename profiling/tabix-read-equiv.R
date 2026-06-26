#!/usr/bin/env Rscript
## profiling/tabix-read-equiv.R — prove the Tier-1 tabix read returns BYTE+ORDER-identical rows to the
## zcat whole-file read subset to the same merged windows. Catches a row-order regression the dataplane
## benchmark's row-SET correctness gate structurally could not. Run in-image. Exit 1 on any mismatch.
## Usage: Rscript tabix-read-equiv.R <gz-in-container> <tbx-in-container> <chr:start-end> [more regions...]
suppressMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if(length(args) < 3) stop("usage: <gz> <tbx> <region> [regions...]")
gz <- args[1]; tbx <- args[2]; regions <- args[-(1:2)]
hdr <- c("gene_id","variant_id","tss_distance","pval_nominal","slope","slope_se")
cc6 <- c("character","character","numeric","numeric","numeric","numeric")

## cand: tabix read of the merged regions, drop the 2 prepended cols (== production tabix branch)
cand <- fread(cmd=paste("tabix", shQuote(tbx), paste(regions, collapse=" ")), header=FALSE, sep="\t",
              colClasses=c("character","character","character","character","numeric","numeric","numeric","numeric"))
cand[, (1:2) := NULL]; setnames(cand, hdr)

## ref: zcat whole file, keep rows whose parsed pos falls in ANY region, in file order
ref <- fread(cmd=paste0("zcat ", shQuote(gz)), header=FALSE, sep="\t", col.names=hdr, colClasses=cc6)
pos <- as.numeric(tstrsplit(ref$variant_id, "_", fixed=TRUE)[[2]])
ints <- lapply(regions, function(r){ as.numeric(strsplit(sub("^[^:]*:", "", r), "-", fixed=TRUE)[[1]]) })
keep <- Reduce(`|`, lapply(ints, function(p) pos >= p[1] & pos <= p[2]))
ref <- ref[keep]

if(!identical(as.data.frame(ref), as.data.frame(cand))) {
    cat("MISMATCH: tabix read != zcat-subset (rows:", nrow(cand), "tabix vs", nrow(ref), "zcat)\n")
    quit(save="no", status=1)
}
cat(sprintf("READ-EQUIV OK: %d rows byte+order identical [%s]\n", nrow(cand), paste(regions, collapse=",")))
