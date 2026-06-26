#!/usr/bin/env Rscript
## profiling/coloc-write-probe-diff.R — characterize the fwrite vs write.table divergence on one file.
suppressMessages(library(data.table))
f <- "/sample.txt"
df <- read.table(f, header=TRUE, sep="\t", quote="", as.is=TRUE, comment.char="")
wt <- tempfile(); write.table(df, wt, quote=FALSE, sep="\t", col.names=TRUE, row.names=FALSE)
fw <- tempfile(); fwrite(df, fw, sep="\t", quote=FALSE)
wl <- strsplit(readChar(wt, file.info(wt)$size), "\n", fixed=TRUE)[[1]]
fl <- strsplit(readChar(fw, file.info(fw)$size), "\n", fixed=TRUE)[[1]]
d <- which(wl != fl)
cat(sprintf("%d / %d lines differ\n", length(d), length(wl)))
## tokenize the first few differing lines and show only the differing FIELDS
hdr <- strsplit(wl[1], "\t", fixed=TRUE)[[1]]
for(li in head(d, 4)) {
  wf <- strsplit(wl[li], "\t", fixed=TRUE)[[1]]
  ff <- strsplit(fl[li], "\t", fixed=TRUE)[[1]]
  dd <- which(wf != ff)
  cat(sprintf("\nline %d, differing fields:\n", li))
  for(k in dd) cat(sprintf("  col[%d]=%-16s  write.table=%-26s  fwrite=%-26s\n", k, hdr[k], wf[k], ff[k]))
}
## global pattern: across all differing fields in this file, classify
allw <- unlist(strsplit(wl[d], "\t", fixed=TRUE)); allf <- unlist(strsplit(fl[d], "\t", fixed=TRUE))
## (only valid if same field count per line, which holds since only values differ)
cat("\n")
