#!/usr/bin/env Rscript
## profiling/summ-consolidation-unit.R — fast in-image invariants for COLOC Consolidation (Variant A).
## Run: docker run --rm --entrypoint Rscript -v <repo>/profiling:/prof:ro inferno-advanced:dev /prof/summ-consolidation-unit.R
## Asserts the three properties Variant A's byte-identity rests on. The derivation logic here MUST mirror
## gtex_gwas_colocalization_analysis.R; the equiv-check aggregated byte-diff is the integration proof that
## production actually matches. Exits status 1 on any failure.

ok <- function(cond, msg) { if(!isTRUE(cond)) { cat("FAIL:", msg, "\n"); quit(save="no", status=1) }; cat("ok:", msg, "\n") }

## fixtures: tricky names — underscore in a gene name, ':' and '/'-ish tags, mixed case, digits
rows <- data.frame(
  tag  = c("chr1:100-200", "chr1:100-200", "chr6:30M-31M", "chr6:30M-31M", "chr10:5-6", "chr2:9-9"),
  tiss = c("Whole_Blood",  "Adipose_Subcutaneous", "Whole_Blood", "Liver", "Brain_Cortex", "Whole_Blood"),
  gene = c("HLA_DRB1",     "ABC1",                 "MICA",        "BRCA2", "TP53",         "AB"),
  id   = c("ENSG001.1",    "ENSG002.2",            "ENSG003.1",   "ENSG004.5", "ENSG005.1", "ENSG006.1"),
  stringsAsFactors=FALSE)

## ---- (1) radix sort of .sortkey reproduces list.files(recursive=TRUE) order on a realistic tree ----
root <- tempfile("summ_unit_"); dir.create(root)
for(k in seq_len(nrow(rows))) {
  d <- file.path(root, gsub("/", "_", rows$tag[k], fixed=TRUE), rows$tiss[k])
  dir.create(d, showWarnings=FALSE, recursive=TRUE)
  writeLines("x", file.path(d, paste0(rows$gene[k], "_", rows$id[k], "_summary.txt")))
}
lf <- list.files(root, pattern="_summary[.]txt$", full.names=FALSE, recursive=TRUE)  # canonical order
sortkey <- with(rows, paste0(gsub("/", "_", tag, fixed=TRUE), "/", tiss, "/", gene, "_", id, "_summary.txt"))
ok(identical(sort(lf), lf), "list.files() returns already byte-sorted order (C-locale enumerate)")
ok(identical(sortkey[order(sortkey, method="radix")], lf),
   "radix sort of .sortkey reproduces list.files(recursive=TRUE) order exactly")

## ---- (2) field-derivation reproduces the old file-path parse (incl. underscore truncation) ----
old_parse <- function(tag, tiss, gene, id) {
  relpath <- paste0(gsub("/", "_", tag, fixed=TRUE), "/", tiss, "/", gene, "_", id, "_summary.txt")
  info <- strsplit(relpath, "/")[[1]]; n <- length(info)
  ei <- strsplit(info[n], "_")[[1]]
  c(tag_region=info[n-2], tissue=info[n-1], eqtl_gene_name=ei[1], eqtl_gene_id=ei[2])
}
new_derive <- function(tag, tiss, gene, id) {
  base <- paste0(gene, "_", id, "_summary.txt"); ei <- strsplit(base, "_")[[1]]
  c(tag_region=gsub("/", "_", tag, fixed=TRUE), tissue=tiss, eqtl_gene_name=ei[1], eqtl_gene_id=ei[2])
}
for(k in seq_len(nrow(rows))) {
  o <- old_parse(rows$tag[k], rows$tiss[k], rows$gene[k], rows$id[k])
  d <- new_derive(rows$tag[k], rows$tiss[k], rows$gene[k], rows$id[k])
  ok(identical(o, d), paste("field-derivation matches old parse for", rows$gene[k], "/", rows$tag[k]))
}
u <- new_derive("chr1:1-2", "Whole_Blood", "HLA_DRB1", "ENSG9.1")
ok(u[["eqtl_gene_name"]] == "HLA" && u[["eqtl_gene_id"]] == "DRB1",
   "underscore gene name truncates identically to the on-disk round-trip")

## ---- (3) do.call(rbind, list-with-NULLs) drops NULLs, preserves rows/order/types ----
df1 <- data.frame(a=1:2, b=c("x","y"), stringsAsFactors=FALSE)
df2 <- data.frame(a=3L,  b="z",        stringsAsFactors=FALSE)
ok(identical(do.call(rbind, list(df1, NULL, df2)), rbind(df1, df2)),
   "do.call(rbind, list(df,NULL,df)) == rbind(df,df) (NULL tasks dropped)")

## ---- (4) in-memory value round-trip == on-disk file write+read round-trip ----
## The old aggregation re-read each value from a per-gene file; Variant A reproduces that
## write.table->read.table round-trip IN MEMORY via capture.output. They must yield identical doubles,
## else the final write.table emits a different trailing digit for some values -> byte diff vs the oracle.
## PP.H3 here is a value that GENUINELY re-rounds (raw double 0.91480604349635541 renders as
## 0.914806043496355 and re-parses to a different ULP) so this invariant actually exercises the
## re-rounding the fix exists for, not a no-op.
.s <- c(nsnps=10896, PP.H0.abf=5.60584751871487e-10, PP.H1.abf=0.446576270602364,
        PP.H2.abf=6.43386514594470e-10, PP.H3.abf=0.91480604349635541, PP.H4.abf=0.0409263643454373)
.tf <- tempfile(); write.table(.s, .tf, quote=F, sep="\t", col.names=F)
.file_rt <- read.table(.tf, header=F, sep="\t", quote="", as.is=T, nrows=6)
.mem_rt  <- read.table(text=capture.output(write.table(.s, "", quote=F, sep="\t", col.names=F)),
                       header=F, sep="\t", quote="", as.is=T, nrows=6)
ok(identical(.file_rt, .mem_rt),
   "in-memory write.table->read.table round-trip == on-disk file round-trip (byte-identical values)")
ok(any(as.numeric(.s) != .mem_rt[,2]),
   "fixture exercises a genuinely re-rounding value (raw double != round-tripped double)")

cat("ALL UNIT INVARIANTS PASS\n")
