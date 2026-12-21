#!/usr/bin/env Rscript
## profiling/tabix-windows-unit.R — fast in-image invariants for the COLOC Tier-1 tabix read path.
## Mirrors the pure helpers in gtex_gwas_colocalization_analysis.R (merge_intervals, the ±500kb window
## math, tbx_path derivation, COLOC_READ mode selection incl. bin). The aggregated equiv-check,
## profiling/tabix-read-equiv.sh and profiling/coloc-bin-equiv.R are the integration proofs that production actually matches. Exit 1 on fail.
ok <- function(cond, msg){ if(!isTRUE(cond)){ cat("FAIL:", msg, "\n"); quit(save="no", status=1) }; cat("ok:", msg, "\n") }

## ---- mirror of merge_intervals ----
merge_intervals <- function(bare_chr, starts, ends) {
    if(length(starts) == 0L) return(character(0))
    o <- order(starts); starts <- starts[o]; ends <- ends[o]
    out <- character(0); ms <- starts[1L]; me <- ends[1L]
    for(i in seq_along(starts)[-1L]) {
        if(starts[i] <= me) { me <- max(me, ends[i]) }
        else { out <- c(out, paste0(bare_chr, ":", ms, "-", me)); ms <- starts[i]; me <- ends[i] }
    }
    c(out, paste0(bare_chr, ":", ms, "-", me))
}
ok(identical(merge_intervals("1", c(100, 5000), c(200, 5100)), c("1:100-200","1:5000-5100")),
   "disjoint windows kept separate & ascending")
ok(identical(merge_intervals("1", c(100, 150), c(200, 300)), "1:100-300"),
   "overlapping windows merge into one")
ok(identical(merge_intervals("6", c(5000, 100, 120), c(5100, 5050, 130)), "6:100-5100"),
   "unsorted + contained windows merge correctly")
ok(identical(merge_intervals("2", 7022197-500000, 7022197+500000), "2:6522197-7522197"),
   "single window formats as chr:start-end")
ok(identical(merge_intervals("1", numeric(0), numeric(0)), character(0)), "no windows -> character(0)")

## ---- window math: ±500kb, clamp start>=1, bare chr ----
win <- function(this_chr, tp){ bc <- gsub("chr","",this_chr); c(max(1, tp-500000), tp+500000) }
ok(identical(win("chr1", 8022197), c(7522197, 8522197)), "±500kb window around a tag")
ok(identical(win("chr1", 300000)[1], 1), "window start clamps at 1 near the chromosome start")

## ---- tbx_path derivation ----
tbx_of <- function(gz) sub("\\.txt\\.gz$", ".txt.tbx.gz", gz)
ok(tbx_of("/d/Whole_Blood/Whole_Blood_Analysis.v6p.all_snpgene_pairs.chr1.txt.gz") ==
   "/d/Whole_Blood/Whole_Blood_Analysis.v6p.all_snpgene_pairs.chr1.txt.tbx.gz", "tbx sibling path derivation")

## ---- COLOC_READ mode selection (mirror of read_eqtl_for_task's decision) ----
select <- function(mode, exists, bin=FALSE){ if(!nzchar(mode)) mode <- "auto"
    if(mode=="tabix" && !exists) return("stop")
    if(mode=="bin" && !bin) return("stop")
    if(mode=="bin" || (mode=="auto" && bin)) return("bin")
    if(mode=="tabix" || (mode=="auto" && exists)) return("tabix") else return("zcat") }
ok(select("auto", TRUE)=="tabix",  "auto + sibling present -> tabix")
ok(select("auto", FALSE)=="zcat",  "auto + sibling absent -> zcat fallback")
ok(select("",    TRUE)=="tabix",   "empty COLOC_READ treated as auto")
ok(select("zcat", TRUE)=="zcat",   "zcat forced even when sibling present")
ok(select("tabix", TRUE)=="tabix", "tabix forced when present")
ok(select("tabix", FALSE)=="stop", "tabix forced but absent -> stop (fail loud)")
ok(select("auto", TRUE, bin=TRUE)=="bin",   "auto + pre-parsed .txt.bin present -> bin")
ok(select("tabix", TRUE, bin=TRUE)=="tabix", "tabix forced even when .txt.bin present")
ok(select("bin", TRUE, bin=FALSE)=="stop",   "bin forced but absent -> stop (fail loud)")
ok(select("bin", FALSE, bin=TRUE)=="bin",    "bin needs no tabix sibling")

cat("ALL TABIX-WINDOWS UNIT INVARIANTS PASS\n")
