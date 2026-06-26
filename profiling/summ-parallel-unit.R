#!/usr/bin/env Rscript
## summ-parallel-unit.R -- fast unit test of the two invariants the COLOC Tier-0.6 summary-read
## parallelism rests on. Run inside the R 3.6.3 image so it tests the exact parallel build used in prod:
##   docker run --rm -v <repo>/profiling:/prof:ro inferno-advanced:dev Rscript /prof/summ-parallel-unit.R
##   (1) ORDER/BYTE-IDENTITY: mclapply returns results in input order, so do.call(rbind, mclapply(...))
##       is identical() to the serial do.call(rbind, lapply(...)) -- the byte-identity guarantee.
##   (2) FAIL-LOUD GUARD predicate flags NULL / try-error / non-data.frame and passes a valid row.
## Exits non-zero (status 1) on any failure, 0 if all invariants hold.
suppressMessages(library(parallel))

fail <- function(msg) { cat("FAIL:", msg, "\n"); quit(save="no", status=1) }

## ---- (1) order-preserving combine is byte-identical to serial ----
## worker mimics the production worker shape: one-row data.frame keyed by index i.
worker <- function(i) data.frame(tag_region=paste0("r", i %% 7), tissue=paste0("t", i %% 5),
                                 eqtl_gene_name=paste0("g", i), eqtl_gene_id=paste0("ENSG", i),
                                 nsnps=i, PP.H0.abf=i/10, PP.H1.abf=i/20, PP.H2.abf=i/30,
                                 PP.H3.abf=i/40, PP.H4.abf=i/50)
n <- 1000
serial   <- do.call(rbind, lapply(seq_len(n), worker))
par_res  <- do.call(rbind, mclapply(seq_len(n), worker, mc.cores=4, mc.preschedule=TRUE))
if(!identical(serial, par_res)) fail("mclapply combine is NOT identical to serial (order/byte-identity broken)")
cat("OK (1): parallel rbind byte-identical to serial over", n, "rows\n")

## ---- (2) fail-loud guard predicate ----
bad <- function(x) is.null(x) || inherits(x, "try-error") || !is.data.frame(x)
te <- try(stop("boom"), silent=TRUE)               # a try-error object
if(!bad(NULL))       fail("guard missed NULL")
if(!bad(te))         fail("guard missed try-error")
if(!bad(42L))        fail("guard missed non-data.frame")
if( bad(worker(1)))  fail("guard wrongly rejected a valid one-row data.frame")
cat("OK (2): guard flags NULL/try-error/non-data.frame, passes valid row\n")

cat("ALL UNIT INVARIANTS PASS\n")
