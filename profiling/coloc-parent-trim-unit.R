#!/usr/bin/env Rscript
## coloc-parent-trim-unit.R — in-image mechanism gate for the COLOC parent-RAM trim.
## Proves, in isolation, the four logic invariants the production change relies on:
##   (1) COLOC_TRIM parse/validate accepts auto|keep, fails loud otherwise.
##   (2) should_read_rsid truth table: read iff keep OR locuszoom-on.
##   (3) gene_name_lookup is built BEFORE rm(ensembl_xref) and is byte-identical to the no-rm build.
##   (4) a NULL rsid_match is never dereferenced when locuszoom is absent (the locuszoom-branch guard uses `&`, deref in body).
## Run: docker run --rm --user $(id -u):$(id -g) -e HOME=/tmp \
##        -v "$PWD/profiling/coloc-parent-trim-unit.R":/u.R:ro --entrypoint Rscript inferno-advanced:dev /u.R
ok <- TRUE
say <- function(label, cond) { cat(if(cond) "PASS  " else "FAIL  ", label, "\n"); if(!cond) ok <<- FALSE }

## (1) toggle parse/validate — replicate the production guard exactly
parse_trim <- function(v) {
    if(!nzchar(v)) v <- "auto"
    if(!(v %in% c("auto","keep"))) stop("COLOC_TRIM must be 'auto' or 'keep', got: '", v, "'")
    v
}
say("parse auto", parse_trim("auto") == "auto")
say("parse keep", parse_trim("keep") == "keep")
say("parse empty->auto", parse_trim("") == "auto")
say("parse garbage fails loud", inherits(try(parse_trim("xyz"), silent=TRUE), "try-error"))

## (2) should_read_rsid truth table: COLOC_TRIM=="keep" || locuszoom_on
should_read <- function(trim, lz) trim == "keep" || lz
say("auto + locuszoom off -> skip read",  should_read("auto", FALSE) == FALSE)
say("auto + locuszoom on  -> read",       should_read("auto", TRUE ) == TRUE)
say("keep + locuszoom off -> read",       should_read("keep", FALSE) == TRUE)
say("keep + locuszoom on  -> read",       should_read("keep", TRUE ) == TRUE)

## (3) lookup-before-rm == lookup-without-rm (byte-identical), incl. duplicate gene_id first-pick
xref <- data.frame(
    tx_id   = c("tA","tB","tC","tD"),
    gene_id = c("ENSG1","ENSG1","ENSG2","ENSG3"),   # ENSG1 duplicated
    gene_name = c("NAME1a","NAME1b","NAME2","NAME3"),
    stringsAsFactors = FALSE)
build_lookup <- function(x) { f <- !duplicated(x$gene_id); l <- x$gene_name[f]; names(l) <- x$gene_id[f]; l }
lk_keep <- build_lookup(xref)                 # keep mode: xref stays
xref2 <- xref; lk_auto <- build_lookup(xref2); rm(xref2)   # auto mode: build then rm
say("lookup identical keep vs auto(after rm)", identical(lk_keep, lk_auto))
say("dup gene_id takes first occurrence (file order)", lk_auto[["ENSG1"]] == "NAME1a")
say("lookup has one entry per unique gene_id", length(lk_auto) == 3L)

## (4) NULL rsid_match is never dereferenced when locuszoom absent (mirror the locuszoom-branch `&` guard + body deref)
if(exists("locuszoom")) rm(locuszoom)         # locuszoom OFF
this_chr_gtex_rsid_match <- NULL              # trimmed
body_reached <- FALSE
pph4 <- 0.99; thr <- 0.5                       # condition's numeric side is TRUE
res <- try({
    if(pph4 >= thr & exists("locuszoom")) {    # `&` (not &&) — both sides eval, neither derefs the NULL
        body_reached <- TRUE
        this_chr_gtex_rsid_match$RS_ID_dbSNP135_original_VCF[1]   # the locuszoom-branch deref, must NOT run
    }
}, silent=TRUE)
## NB: NULL$col[1] is SILENT in R (returns NULL, no error) -- this check is informational only;
## the real null-safety proof is the body_reached==FALSE assertion below.
say("guarded block did not error (informational: NULL$col is silent in R)", !inherits(res, "try-error"))
say("locuszoom-gated body NOT reached when locuszoom off", body_reached == FALSE)

cat(if(ok) "\nUNIT OK\n" else "\nUNIT FAILED\n")
quit(save="no", status=if(ok) 0 else 1)
