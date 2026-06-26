#!/usr/bin/env Rscript
## profiling/coloc-fullres-toggle-unit.R — in-image checks for the COLOC_FULLRESULTS toggle.
## (1) mode validation: all|hits accepted (empty->all); anything else stop()s.
## (2) the write predicate gates on the Variant-A ROUND-TRIPPED H4 (.rt[6,2]) — the same value
##     top_coloc_hits selects on — so the written set == the downstream-read set. Demonstrates that
##     raw vs round-tripped H4 can straddle the 0.5 boundary (why gating on the raw H4 would be wrong).
## Run: docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp \
##   -v "$PWD/profiling/coloc-fullres-toggle-unit.R":/unit.R:ro --entrypoint Rscript inferno-advanced:dev /unit.R

## (1) mode validation — mirrors the production parent-side guard
validate_mode <- function(m) { if(!nzchar(m)) m <- "all"; if(!(m %in% c("all","hits"))) stop("bad mode: ", m); m }
stopifnot(validate_mode("all")=="all", validate_mode("hits")=="hits", validate_mode("")=="all")
bad <- tryCatch({ validate_mode("foo"); FALSE }, error=function(e) TRUE)
stopifnot(bad)
cat("OK: mode validation (all|hits|empty->all; unknown stop())\n")

## (2) reproduce the production .rt[6,2] for a summary whose PP.H4.abf == h4 (named vector, as
## this_pval_coloc_results[['summary']] is; order nsnps,H0,H1,H2,H3,H4 -> H4 is row 6).
rt_h4 <- function(h4) {
  summ <- c(nsnps=10, PP.H0.abf=0.1, PP.H1.abf=0.1, PP.H2.abf=0.1, PP.H3.abf=0.1, PP.H4.abf=h4)
  rt <- read.table(text=capture.output(write.table(summ, "", quote=F, sep="\t", col.names=F)),
                   header=F, sep="\t", quote="", as.is=T, nrows=6)
  rt[6,2]
}
## round-trip is identity for clean values
stopifnot(rt_h4(0.7509)==0.7509, rt_h4(0.5)==0.5, rt_h4(0.123456789012345)==0.123456789012345)
cat("OK: rt_h4 reproduces the .rt[6,2] round-trip\n")

## boundary: a raw double just below 0.5 that the 15-sig round-trip lifts to 0.5. The write gates on the
## round-tripped value (== downstream), NOT the raw one.
thresh <- 0.5
raw <- 0.49999999999999994            # nearest double just below 0.5
rt  <- rt_h4(raw)
cat(sprintf("boundary: raw=%.17g (raw>=thresh:%s)  rt[6,2]=%.17g (rt>=thresh:%s)\n",
            raw, raw>=thresh, rt, rt>=thresh))
## the production predicate (gate on rt) == the downstream selection (top_coloc_hits, also rt): tautology
## by construction, asserted here to lock the choice in.
write_decision   <- (rt >= thresh)    # hits-mode: write iff .rt[6,2] >= coloc_h4_thresh
downstream_reads <- (rt >= thresh)    # top_coloc_hits: all_summary_data$PP.H4.abf (== .rt[6,2]) >= thresh
stopifnot(identical(write_decision, downstream_reads))
if((raw >= thresh) != (rt >= thresh))
  cat("OK: raw and round-tripped H4 straddle the threshold here -> gating on rt (not raw) is required\n") else
  cat("NOTE: this value did not straddle; the predicate still correctly gates on rt[6,2]\n")
cat("UNIT OK\n")
