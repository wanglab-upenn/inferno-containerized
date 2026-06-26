#!/usr/bin/env Rscript
## profiling/dataplane-bench-read.R — in-image reader for the COLOC data-plane benchmark.
## Reads the union of one or more genomic windows from a GTEx eQTL file via one of two strategies
## and either EMITs the rows (correctness) or reports read time + peak RSS (timing).
##
## Usage:
##   Rscript dataplane-bench-read.R <tier0|tabix> <file> <out|-> <chr:start-end> [more windows...]
##     out is a path  -> EMIT: write sorted, de-duplicated "gene_id\tvariant_id" pairs to <out>
##     out is "-"      -> TIME: print "read_s=<elapsed> rows=<n> rss_kb=<VmHWM>"
##   tier0: fread the WHOLE gz file once (production read path), subset all windows in memory.
##   tabix: one `tabix <file> <window>` range query per window (file must be the bgzip+tabix re-encode).
suppressMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if(length(args) < 4) stop("usage: <tier0|tabix> <file> <out|-> <chr:start-end> [windows...]")
strategy <- args[1]; file <- args[2]; out <- args[3]; windows <- args[-(1:3)]
hdr <- c("gene_id","variant_id","tss_distance","pval_nominal","slope","slope_se")
parse_win <- function(w){ p <- strsplit(w, "[:-]")[[1]]; list(start=as.numeric(p[2]), end=as.numeric(p[3])) }

t0 <- proc.time()
if(strategy == "tier0"){
  dt <- fread(cmd=paste("zcat", shQuote(file)), header=FALSE, col.names=hdr,
              colClasses=c("character","character","numeric","numeric","numeric","numeric"))
  dt[, pos := as.numeric(tstrsplit(variant_id, "_", fixed=TRUE)[[2]])]
  sel <- rbindlist(lapply(windows, function(w){ q <- parse_win(w); dt[pos >= q$start & pos <= q$end] }))
} else if(strategy == "tabix"){
  sel <- rbindlist(lapply(windows, function(w){
    r <- tryCatch(fread(cmd=paste("tabix", shQuote(file), shQuote(w)), header=FALSE), error=function(e) NULL)
    if(is.null(r) || nrow(r)==0) return(NULL)
    setnames(r, c("chr","pos", hdr))           # re-encode prepends chr,pos
    r[, .(gene_id, variant_id, tss_distance, pval_nominal, slope, slope_se)]
  }))
} else stop("unknown strategy: ", strategy)
elapsed <- (proc.time() - t0)[["elapsed"]]

pairs <- unique(sel[, .(gene_id, variant_id)])
if(out == "-"){
  st <- readLines(paste0("/proc/", Sys.getpid(), "/status"))
  rss <- gsub("[^0-9]", "", st[grep("^VmHWM:", st)][1])
  cat(sprintf("read_s=%.3f rows=%d rss_kb=%s\n", elapsed, nrow(pairs), rss))
} else {
  setkey(pairs, gene_id, variant_id)
  fwrite(pairs, out, sep="\t", col.names=FALSE)
  cat(sprintf("emitted %d unique (gene,variant) pairs to %s\n", nrow(pairs), out))
}
