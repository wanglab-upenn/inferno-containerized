#!/usr/bin/env Rscript
## profiling/coloc-write-probe.R — feasibility/speed probe for Lever 3 (full_results.txt write).
## Decides whether a faster writer can reproduce write.table's EXACT bytes. Read-only experiment;
## writes only to tempfiles. Run:
##   docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp -v /tmp/sample_full_results.txt:/sample.txt:ro \
##     -v "$PWD/profiling/coloc-write-probe.R":/p.R:ro --entrypoint Rscript inferno-advanced:dev /p.R
suppressMessages(library(data.table))
f <- "/sample.txt"
df <- read.table(f, header=TRUE, sep="\t", quote="", as.is=TRUE, comment.char="")
cat(sprintf("sample: %d rows x %d cols\n", nrow(df), ncol(df)))
rd <- function(p) readBin(p, "raw", file.info(p)$size)
orig <- rd(f)
N <- 8L                                   # repeat count for timing
tt <- function(expr) { t <- system.time(for(i in seq_len(N)) force(expr))[["elapsed"]]/N; t }

## --- reference: write.table EXACTLY as production does ---
ref <- tempfile()
t_wt <- tt(write.table(df, ref, quote=FALSE, sep="\t", col.names=TRUE, row.names=FALSE))
refb <- rd(ref)
cat(sprintf("write.table  : %.4f s/file   (reference)\n", t_wt))
cat(sprintf("round-trip stable? write.table(read.table(orig)) == orig : %s\n", identical(refb, orig)))

bytestat <- function(name, p, t) {
  b <- rd(p); ok <- identical(b, refb)
  cat(sprintf("%-13s: %.4f s/file   %.1fx   byte-identical-to-write.table: %s%s\n",
              name, t, t_wt/t, ok, if(ok) "" else "  <-- DIFFERS"))
  if(!ok) {
    rl <- strsplit(rawToChar(refb), "\n", fixed=TRUE)[[1]]
    cl <- strsplit(rawToChar(b),   "\n", fixed=TRUE)[[1]]
    d  <- which(rl[seq_len(min(length(rl),length(cl)))] != cl[seq_len(min(length(rl),length(cl)))])
    cat(sprintf("   nlines ref=%d cand=%d ; first diff line %s\n", length(rl), length(cl),
                if(length(d)) as.character(d[1]) else "none(length differs)"))
    if(length(d)) { cat("   ref : ", substr(rl[d[1]],1,160), "\n   cand: ", substr(cl[d[1]],1,160), "\n") }
  }
}

## --- candidate 1: fwrite default ---
c1 <- tempfile(); t1 <- tt(fwrite(df, c1, sep="\t", quote=FALSE))
bytestat("fwrite", c1, t1)

## --- candidate 2: pre-format numeric cols with format(), then fwrite the all-character frame ---
## format(x, digits=15) is the hypothesis for what write.table renders; vectorized C, fast.
fmt15 <- function(df) {
  out <- df
  for(j in seq_along(out)) if(is.numeric(out[[j]])) out[[j]] <- format(out[[j]], digits=15, trim=TRUE, scientific=NA)
  out
}
c2 <- tempfile()
t2 <- tt({ pf <- fmt15(df); fwrite(pf, c2, sep="\t", quote=FALSE) })
bytestat("fmt15+fwrite", c2, t2)

## --- candidate 3: formatC(format='g', digits=15) pre-format, then fwrite ---
fmtC15 <- function(df) {
  out <- df
  for(j in seq_along(out)) if(is.numeric(out[[j]])) out[[j]] <- formatC(out[[j]], digits=15, format="g")
  out
}
c3 <- tempfile()
t3 <- tt({ pf <- fmtC15(df); fwrite(pf, c3, sep="\t", quote=FALSE) })
bytestat("formatC+fwrite", c3, t3)

cat("\nDONE\n")
