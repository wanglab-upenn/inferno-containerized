#!/usr/bin/env Rscript
## profiling/coloc-write-probe-broad.R — broad byte-identity check for Lever 3, CORRECTLY ISOLATED.
## Production writes the coloc.abf result df D_raw ONCE via write.table; the swap writes the SAME D via
## fwrite. So the question is write.table(D) == fwrite(D) for the same in-memory D — NOT vs the original
## file (read.table re-rounds some doubles, an irrelevant confound). For each real file: read it once to
## get a representative D, then byte-compare write.table(D) vs fwrite(D).
suppressMessages(library(data.table))
files <- readLines("/tmp/list.txt"); files <- files[nzchar(files)]
cat(sprintf("testing %d files (write.table(D) vs fwrite(D), same D)\n", length(files)))
rd <- function(p) readBin(p, "raw", file.info(p)$size)
nbad <- 0L; nval <- 0L; first_bad <- NULL
for(f in files) {
  D <- read.table(f, header=TRUE, sep="\t", quote="", as.is=TRUE, comment.char="")
  nval <- nval + nrow(D) * ncol(D)
  wt <- tempfile(); write.table(D, wt, quote=FALSE, sep="\t", col.names=TRUE, row.names=FALSE)
  fw <- tempfile(); fwrite(D, fw, sep="\t", quote=FALSE)
  if(!identical(rd(wt), rd(fw))) {
    nbad <- nbad + 1L
    if(is.null(first_bad)) {
      first_bad <- f
      wl <- strsplit(rawToChar(rd(wt)), "\n", fixed=TRUE)[[1]]
      fl <- strsplit(rawToChar(rd(fw)), "\n", fixed=TRUE)[[1]]
      hdr <- strsplit(wl[1], "\t", fixed=TRUE)[[1]]
      d <- which(wl[seq_len(min(length(wl),length(fl)))] != fl[seq_len(min(length(wl),length(fl)))])
      cat(sprintf("FIRST DIFF in %s\n", f))
      if(length(d)) {
        wf <- strsplit(wl[d[1]], "\t", fixed=TRUE)[[1]]; ff <- strsplit(fl[d[1]], "\t", fixed=TRUE)[[1]]
        for(k in which(wf != ff)) cat(sprintf("  col[%d]=%-16s write.table=%-24s fwrite=%-24s\n", k, hdr[k], wf[k], ff[k]))
      }
    }
  }
  unlink(c(wt, fw))
}
cat(sprintf("\nRESULT: %d/%d files byte-identical write.table(D)==fwrite(D); %d differ; ~%s values compared\n",
            length(files)-nbad, length(files), nbad, format(nval, big.mark=",")))
if(nbad == 0L) cat("BROAD PROBE OK\n")
