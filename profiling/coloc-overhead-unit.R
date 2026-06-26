#!/usr/bin/env Rscript
## profiling/coloc-overhead-unit.R — fast in-image equivalence proof for COLOC Levers 1+2.
## L1: gene_name lookup-hoist == per-gene grep (real ensembl_xref, incl. multi-name + absent edges).
## L2: split-once + coerce-once == per-gene subset + per-gene coerce (synthetic eqtl_dt: char cols,
##     multi-gene, GTEx-shaped versioned ids; real-data L2 is covered end-to-end by equiv-check.sh).
## identical()-based; stop() (non-zero exit) on any mismatch. Run:
##   docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp -v /mnt/ssd1/inferno/data:/data:ro \
##     -v "$PWD/profiling/coloc-overhead-unit.R":/unit.R:ro --entrypoint Rscript inferno-advanced:dev /unit.R
suppressMessages(library(data.table))
DATA <- "/data"

## ---- L1: gene_name lookup hoist ----
xref_f <- file.path(DATA, "advanced/hg19_reference/hg19_ensembl_to_name.txt")
ensembl_xref <- read.table(xref_f, header=T, sep="\t", quote="", comment.char="", as.is=T,
                           col.names=c("tx_id", "gene_id", "gene_name"))

## the NEW lookup (identical to what Task 3 adds to production)
.first_xref <- !duplicated(ensembl_xref$gene_id)
gene_name_lookup <- ensembl_xref$gene_name[.first_xref]
names(gene_name_lookup) <- ensembl_xref$gene_id[.first_xref]

orig_name <- function(this_gene_id) {                 # verbatim original logic
    gene_name <- unique(ensembl_xref$gene_name[grep(strsplit(this_gene_id, ".", fixed=T)[[1]][1], ensembl_xref$gene_id)])
    if(length(gene_name) > 1) gene_name <- gene_name[1]
    gene_name
}
new_name <- function(this_gene_id) {                  # verbatim Task-3 replacement
    .stripped_id <- strsplit(this_gene_id, ".", fixed=T)[[1]][1]
    if(.stripped_id %in% names(gene_name_lookup)) gene_name_lookup[[.stripped_id]] else character(0)
}

set.seed(1)
real_ids  <- paste0(sample(ensembl_xref$gene_id, 200), ".1")    # versioned, as GTEx supplies
multi     <- names(which(tapply(ensembl_xref$gene_name, ensembl_xref$gene_id,
                                function(x) length(unique(x))) > 1))
multi_ids <- if(length(multi)) paste0(head(multi, 5), ".7") else character(0)
test_ids  <- c(real_ids, multi_ids, "ENSG00000000000.9")        # last = guaranteed-absent id
for(id in test_ids) {
    o <- orig_name(id); n <- new_name(id)
    if(!identical(o, n))
        stop(sprintf("L1 MISMATCH for %s: orig=[%s] new=[%s]",
                     id, paste(o, collapse=","), paste(n, collapse=",")))
}
cat("L1 OK:", length(test_ids), "gene_ids (incl.", length(multi_ids),
    "multi-name + 1 absent) identical\n")

## ---- L2: split-once + coerce-once == per-gene subset + per-gene coerce ----
set.seed(2)
ng <- 8L; per <- 50L
genes <- sprintf("ENSG%011d.3", seq_len(ng))
eqtl_dt <- data.table(
    gene_id      = rep(genes, each=per),
    variant_id   = sprintf("22_%d_A_G_b37", seq_len(ng*per)),
    tss_distance = as.character(sample(-100000:100000, ng*per, replace=TRUE)),
    pval_nominal = as.character(runif(ng*per)),       # character -> exercises as.numeric
    slope        = as.character(rnorm(ng*per)),
    slope_se     = as.character(abs(rnorm(ng*per))))
all_genes <- genes[c(1L,3L,5L,7L)]                    # a subset, as find_genes would return
all_eqtl_data <- as.data.frame(eqtl_dt[gene_id %in% all_genes])

## ORIGINAL: per-gene subset, then per-gene coerce
orig_list <- lapply(all_genes, function(g) {
    d <- all_eqtl_data[all_eqtl_data$gene_id==g,]
    d$pval_nominal <- as.numeric(d$pval_nominal)
    d$slope        <- as.numeric(d$slope)
    d$slope_se     <- as.numeric(d$slope_se)
    d
})
## NEW (Task-4 replacement): coerce once, split once
ae <- all_eqtl_data
ae$pval_nominal <- as.numeric(ae$pval_nominal)
ae$slope        <- as.numeric(ae$slope)
ae$slope_se     <- as.numeric(ae$slope_se)
.eqtl_by_gene <- split(ae, ae$gene_id)
new_list <- lapply(all_genes, function(g) .eqtl_by_gene[[g]])

for(i in seq_along(all_genes))
    if(!identical(orig_list[[i]], new_list[[i]]))
        stop("L2 MISMATCH for gene ", all_genes[i])
cat("L2 OK:", length(all_genes),
    "genes: split+coerce-once identical to per-gene subset+coerce\n")

cat("UNIT OK\n")
