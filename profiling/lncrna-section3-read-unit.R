#!/usr/bin/env Rscript
## profiling/lncrna-section3-read-unit.R
## Fast in-image mechanism gate for the lncRNA §3 row-prefilter read (Lever D).
## On REAL chr21 (which has duplicate Descriptions), prove the prefiltered read path yields target
## lncRNA columns BIT-IDENTICAL to the full read.table path, through the §3 matrix-build + dedup/nz
## filter (with drop=FALSE). Covers two edge cases:
##   (a) a DUPLICATED Description name -> dedup first-occurrence must match
##   (b) a SINGLE target name         -> single-column subset must not drop to a vector (drop=FALSE)
## read_chr_expression below is VERBATIM what Task 3 puts in production. Exit non-zero on any diff.
EXPR_DIR <- Sys.getenv("EXPR_DIR", "/data/advanced/GTEx_v6p_RNAseq")
chr_file <- file.path(EXPR_DIR, "chr21_gtex_expression.txt")

## --- read helper, verbatim as it will live in production ---
read_chr_expression <- function(chr_file, keep_descs, mode) {
    if(mode == "full" || length(keep_descs) == 0) {
        return(read.table(chr_file, header=T, sep="\t", as.is=T))
    }
    nf <- tempfile("lncrna_keep_")
    writeLines(unique(keep_descs), nf)
    on.exit(unlink(nf), add=TRUE)
    cmd <- sprintf("awk -F'\\t' 'NR==FNR{S[$0]=1;next} FNR==1 || ($2 in S)' %s %s",
                   shQuote(nf), shQuote(chr_file))
    read.table(pipe(cmd), header=T, sep="\t", as.is=T)
}

## --- §3 matrix build + filter, mirroring production (incl. the drop=FALSE Task 3 adds) ---
build_mat <- function(df) {
    m <- t(data.matrix(df[, 3:ncol(df)]))
    colnames(m) <- df$Description
    nz <- apply(m, 2, function(v) all(v == 0))
    m[, !nz & !duplicated(colnames(m)), drop=FALSE]
}

full_df <- read_chr_expression(chr_file, NULL, "full")
M_full  <- build_mat(full_df)

descs <- full_df$Description
dups  <- unique(descs[duplicated(descs)])
uniq  <- setdiff(descs, dups)
## Pick targets that SURVIVE the nz/dup filter (are columns of M_full). A name absent from
## colnames(M_full) is excluded from `present` below and would test NOTHING (vacuous pass) -- so
## choosing surviving names guarantees the dedup + single-column assertions actually run.
surviving_dups <- intersect(dups, colnames(M_full))
surviving_uniq <- intersect(uniq, colnames(M_full))
if(length(surviving_dups) < 1) { cat("PRECONDITION FAIL: no surviving duplicate Description on chr21\n"); quit(status=1) }
if(length(surviving_uniq) < 1) { cat("PRECONDITION FAIL: no surviving unique Description on chr21\n"); quit(status=1) }
multi_keep  <- c(surviving_dups[1], head(surviving_uniq, 3))   # a surviving dup name + a few surviving uniques
single_keep <- surviving_uniq[1]                                # one surviving name -> single column

fail <- 0
check_keep <- function(keep, label) {
    M_pf <- build_mat(read_chr_expression(chr_file, keep, "prefilter"))
    present <- intersect(keep, colnames(M_full))   # names surviving nz/dup in the full matrix
    if(length(present) == 0) { cat("  VACUOUS:", label, "(no surviving target cols)\n"); return(FALSE) }
    ok <- TRUE
    for(nm in present) {
        a <- M_full[, colnames(M_full) == nm, drop=FALSE]
        b <- M_pf[,   colnames(M_pf)   == nm, drop=FALSE]
        if(!identical(a, b)) { cat("  MISMATCH:", label, "/", nm, "\n"); ok <- FALSE }
    }
    if(!all(present %in% colnames(M_pf))) { cat("  MISSING COLUMN:", label, "\n"); ok <- FALSE }
    if(ok) cat("  OK:", label, "(", length(present), "cols )\n")
    ok
}

cat("chr21 duplicate Descriptions:", length(dups), "\n")
if(!check_keep(multi_keep,  "multi+dup"))            fail <- fail + 1
if(!check_keep(single_keep, "single (drop=FALSE)"))  fail <- fail + 1

## tissue-residual lm INPUT identity: y = lncRNA column on a sample subset (residuals are a
## deterministic function of this y + the unchanged PCs). Single-name case -> exercises drop=FALSE.
nm  <- single_keep
sub <- head(seq_len(nrow(M_full)), 100)
yf  <- M_full[sub, colnames(M_full) == nm, drop=FALSE]
M1  <- build_mat(read_chr_expression(chr_file, nm, "prefilter"))
yp  <- M1[sub, colnames(M1) == nm, drop=FALSE]
if(!identical(yf, yp)) { cat("  MISMATCH: tissue-resid y for", nm, "\n"); fail <- fail + 1 } else cat("  OK: tissue-resid y subset\n")

if(fail != 0) { cat("\nUNIT TEST FAILED (", fail, "checks )\n"); quit(status=1) }
cat("\nUNIT TEST PASSED (all identical)\n")
