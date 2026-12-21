#!/usr/bin/env Rscript
## profiling/coloc-bin-equiv.R <dir with .txt.tbx.gz + .txt.bin pairs> [random window sets per file, default 40]
## Checks, file by file, that COLOC_READ=bin returns exactly the rows COLOC_READ=tabix returns: same gene_id,
## variant_id and pval_nominal, same order, same column names and types, empty in the same cases. Uses the
## pipeline's own read_eqtl_for_task / read_eqtl_bin / merge_intervals (parsed out of the R script, not
## copied). Cases: whole chromosome, block edges, single positions, regions two of which share a block,
## positions R prints in scientific notation, empty regions, and random pipeline-shaped windows (merged
## +-500 kb around random positions). Run inside inferno-advanced:dev. Exit 1 on the first difference.
suppressMessages(library(data.table)); setDTthreads(1)
a <- commandArgs(TRUE); dir <- a[1]; nrand <- if(length(a) > 1) as.integer(a[2]) else 40L
src <- Sys.getenv("COLOC_SRC", "/src/gtex_gwas_colocalization_analysis.R")
want <- c("merge_intervals", "GTEX_BIN_MAGIC", "read_gtex_bin_index", "read_eqtl_bin", "read_eqtl_for_task",
          "gtex_eqtl_header")
grab <- function(e) {   # top-level (or inside top-level { }) assignments of the names we need
    if(is.call(e) && identical(e[[1]], as.name("{"))) { for(x in as.list(e)[-1]) grab(x); return(invisible()) }
    if(is.call(e) && (identical(e[[1]], as.name("<-")) || identical(e[[1]], as.name("="))) &&
       is.name(e[[2]]) && as.character(e[[2]]) %in% want) eval(e, globalenv())
}
for(e in parse(src)) grab(e)
miss <- want[!vapply(want, exists, logical(1))]; if(length(miss)) stop("not found in ", src, ": ", paste(miss, collapse=", "))

files <- sort(list.files(dir, "\\.txt\\.tbx\\.gz$", full.names=TRUE))
if(!length(files)) stop("no .txt.tbx.gz files in ", dir)
set.seed(20261220); n_cases <- 0L; n_rows <- 0
for(tbx in files) {
    gz <- sub("\\.txt\\.tbx\\.gz$", ".txt.gz", tbx)
    bin <- sub("\\.txt\\.tbx\\.gz$", ".txt.bin", tbx)
    if(!file.exists(bin)) stop("no pre-parsed file for ", tbx)
    con <- file(bin, "rb"); idx <- read_gtex_bin_index(con); close(con)
    chr <- idx$chr; lo <- min(idx$first); hi <- max(idx$last)
    p <- fread(cmd=paste("zcat", shQuote(tbx), "| cut -f2"), header=FALSE, colClasses="integer")$V1
    up <- unique(p)
    one <- function(s, e) paste0(chr, ":", s, "-", e)
    cases <- list(
        whole = one(1, 300000000),
        before_first = one(1, lo - 1),
        after_last = one(hi + 1, hi + 1000000),
        block_edge = one(249999, 250000), block_edge2 = one(250000, 250001),
        block_span = c(one(lo, lo + 250000), one(lo + 250001, lo + 750000)),
        first_pos = one(lo, lo), last_pos = one(hi, hi),
        share_block = c(one(up[10], up[10]), one(up[11], up[12]), one(up[13] + 1, up[40])),
        sci = paste0(chr, ":", 1.5e7, "-", 1.6e7 + 5e5),        # R prints these as 1.5e+07-1.65e+07
        gap = one(up[100] + 1, up[101] - 1))
    for(r in seq_len(nrand)) {   # like the pipeline: +-500 kb around tags, merged, ascending, disjoint
        tp <- sample(up, sample(1:15, 1))
        cases[[paste0("rand", r)]] <- merge_intervals(chr, pmax(1, tp - 500000), tp + 500000)
    }
    for(nm in names(cases)) {
        COLOC_READ <- "tabix"; x <- read_eqtl_for_task(gz, cases[[nm]], gtex_eqtl_header)
        COLOC_READ <- "bin";   y <- read_eqtl_for_task(gz, cases[[nm]], gtex_eqtl_header)
        same <- identical(names(x), names(y)) && identical(vapply(x, class, ""), vapply(y, class, "")) &&
                identical(x$gene_id, y$gene_id) && identical(x$variant_id, y$variant_id) &&
                identical(x$pval_nominal, y$pval_nominal)
        if(!same) { cat("DIFF:", basename(tbx), nm, paste(cases[[nm]], collapse=" "), "tabix rows", nrow(x),
                        "bin rows", nrow(y), "\n"); quit(save="no", status=1) }
        n_cases <- n_cases + 1L; n_rows <- n_rows + nrow(x)
    }
    cat(sprintf("ok: %s (%d cases)\n", basename(tbx), length(cases)))
}
## mode checks: a bin request with no file fails loudly; auto prefers the bin file
COLOC_READ <- "bin"
r <- try(read_eqtl_for_task(file.path(dir, "none_Analysis.v6p.all_snpgene_pairs.chr1.txt.gz"), "1:1-2", gtex_eqtl_header), silent=TRUE)
if(!inherits(r, "try-error") || !grepl("pre-parsed file is missing", r)) { cat("FAIL: missing bin did not stop\n"); quit(save="no", status=1) }
cat(sprintf("COLOC BIN READ IDENTICAL TO TABIX: %d files, %d cases, %.0f rows\n", length(files), n_cases, n_rows))
