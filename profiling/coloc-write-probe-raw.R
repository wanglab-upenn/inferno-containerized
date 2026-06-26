#!/usr/bin/env Rscript
## profiling/coloc-write-probe-raw.R — find a BYTE-IDENTICAL-to-write.table fast writer on RAW doubles.
## The fwrite-default plan failed: write.table renders 15 sig figs, fwrite renders shortest-round-trip
## -> last-digit diffs. Probe on RAW (non-read.table'd) coloc-like doubles which pre-format matches
## write.table exactly, and whether pre-format+fwrite beats write.table on speed.
suppressMessages(library(data.table))
set.seed(1)
n <- 3000L
## coloc.abf $results-like columns at FULL precision (not snapped to a 15-sig grid)
D <- data.frame(
  snp   = paste0("SNP.", seq_len(n)),
  pv1   = runif(n), MAF1 = runif(n, 0, 0.5), V1 = runif(n)*1e-3, z1 = rnorm(n),
  r1    = runif(n), lABF1 = rnorm(n, 0, 2),
  pv2   = runif(n), MAF2 = runif(n, 0, 0.5), V2 = runif(n)*1e-2, z2 = rnorm(n),
  r2    = runif(n), lABF2 = rnorm(n, 0, 2),
  isum  = rnorm(n, -2, 1), pph4 = 10^runif(n, -16, -1),
  rsID  = paste0("rs", seq_len(n)), stringsAsFactors = FALSE)
rd <- function(p) readBin(p, "raw", file.info(p)$size)
N <- 8L; tt <- function(e) system.time(for(i in seq_len(N)) force(e))[["elapsed"]]/N

ref <- tempfile(); t_wt <- tt(write.table(D, ref, quote=FALSE, sep="\t", col.names=TRUE, row.names=FALSE))
refb <- rd(ref)
cat(sprintf("write.table (reference): %.4f s\n\n", t_wt))

## pre-format every numeric col to character with FUN, keep char cols, then write with WRITER.
mkchar <- function(D, FUN) { for(j in seq_along(D)) if(is.numeric(D[[j]])) D[[j]] <- FUN(D[[j]]); D }
try_fmt <- function(name, FUN) {
  cf <- tempfile()
  t <- tt({ P <- mkchar(D, FUN); fwrite(P, cf, sep="\t", quote=FALSE, na="NA") })
  ok <- identical(rd(cf), refb)
  cat(sprintf("%-28s fwrite: %.4f s  %.1fx  byte==write.table: %s\n", name, t, t_wt/t, ok))
  if(!ok) {
    rl <- strsplit(rawToChar(refb), "\n", fixed=TRUE)[[1]]; cl <- strsplit(rawToChar(rd(cf)), "\n", fixed=TRUE)[[1]]
    d <- which(rl != cl); if(length(d)) {
      wf <- strsplit(rl[d[1]], "\t")[[1]]; ff <- strsplit(cl[d[1]], "\t")[[1]]
      k <- which(wf!=ff)[1]; cat(sprintf("   e.g. write.table=%s  cand=%s\n", wf[k], ff[k]))
    }
  }
  invisible(ok)
}
## also: fwrite straight on the doubles (the rejected approach), to reconfirm the diagnosis
cf0 <- tempfile(); t0 <- tt(fwrite(D, cf0, sep="\t", quote=FALSE, na="NA"))
cat(sprintf("%-28s       : %.4f s  %.1fx  byte==write.table: %s  (rejected)\n\n",
            "fwrite(doubles) [default]", t0, t_wt/t0, identical(rd(cf0), refb)))

try_fmt("as.character",            function(x) as.character(x))
try_fmt("sprintf %.15g",           function(x) sprintf("%.15g", x))
try_fmt("formatC g digits=15",     function(x) formatC(x, digits=15, format="g"))
try_fmt("format digits=15",        function(x) format(x, digits=15, trim=TRUE, scientific=NA))
cat("\nDONE\n")
