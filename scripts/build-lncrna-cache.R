## scripts/build-lncrna-cache.R — precompute the GTEx-only half of the lncRNA correlation step.
##
## For every job, lncRNA_gtex_correlation.R used to parse 4.4 GB of expression text, regress every gene on
## tissue (and on 10 expression PCs per tissue class) and rank the results. None of that depends on the
## job. This script does it once, with the same R calls, and stores the matrices as raw column-major
## binaries that the step reads in slices. Ranks are multiples of 0.5 up to the sample count, so rank*2
## is stored as a 16-bit integer (exact).
##
##   usage (inside the inferno-advanced image):
##     Rscript build-lncrna-cache.R <gtex_expression_dir> <sample_info> <gtex_classes> <cache_dir> [cores]
##
## Layout: <cache_dir>/<chr>/{meta.rds, expr.f64, resid.f64, expr_rank.i16, resid_rank.i16,
##                            class<k>_resid.f64, class<k>_rank.i16}
## The reader (LNCRNA_CACHE in lncRNA_gtex_correlation.R) re-checks the meta data and file sizes.
library(parallel)
CACHE_VERSION <- 1L; NUM_PCS <- 10L
args <- commandArgs(trailingOnly=TRUE)
if(!(length(args) %in% 4:5)) stop("usage: build-lncrna-cache.R <gtex_expression_dir> <sample_info> <gtex_classes> <cache_dir> [cores]")
gtex_expr_dir <- args[1]; cache_dir <- args[4]; cores <- if(length(args) == 5) as.integer(args[5]) else 1L

gtex_category_df <- read.table(args[3], header=T, sep="\t", quote="", as.is=T, comment.char="")
gtex_category_df$SMTSD <- gsub("_", " ", gsub("_Analysis.snpgenes", "", gtex_category_df$GTEx.Data))
sample_info_df <- read.table(args[2], header=T, sep="\t", quote="", as.is=T)
sample_info_df$inferno_match <- gsub("- ", "", gsub("\\(|\\)", "", sample_info_df$SMTSD))
sample_info_df$inferno_class <- gtex_category_df$Class[match(sample_info_df$inferno_match, gtex_category_df$SMTSD)]

put_double <- function(m, f) { stopifnot(is.double(m)); con <- file(f, "wb"); on.exit(close(con)); writeBin(as.vector(m), con) }
put_rank <- function(m, f) {
    v <- as.vector(m) * 2; i <- as.integer(v)
    stopifnot(!anyNA(i), all(i == v), max(i) <= 32767L)
    con <- file(f, "wb"); on.exit(close(con)); writeBin(i, con, size=2L)
}

chr_files <- sort(list.files(gtex_expr_dir, 'chr.*_gtex_expression.txt', full.names=T))
res <- mclapply(chr_files, function(chr_file) {
    this_chr <- strsplit(basename(chr_file), "_")[[1]][1]
    tmp <- file.path(cache_dir, paste0(".", this_chr, ".part")); out <- file.path(cache_dir, this_chr)
    unlink(tmp, recursive=TRUE); dir.create(tmp, F, T)
    ## --- same calls as lncRNA_gtex_correlation.R section 4 ---
    this_chr_expression <- read.table(chr_file, header=T, sep="\t", as.is=T)
    gene_expression_mat <- t(data.matrix(this_chr_expression[,3:ncol(this_chr_expression)]))
    colnames(gene_expression_mat) <- this_chr_expression$Description
    nonexpressed_genes <- apply(gene_expression_mat, 2, function(x) {all(x==0)})
    gene_expression_mat <- gene_expression_mat[,!nonexpressed_genes & !duplicated(colnames(gene_expression_mat))]
    sample_tissues <- sample_info_df$SMTS[match(rownames(gene_expression_mat),
                                                gsub("-", ".", sample_info_df$SAMPID, fixed=T))]
    gene_resids <- residuals(lm(gene_expression_mat ~ sample_tissues))
    put_double(gene_expression_mat, file.path(tmp, "expr.f64"))
    put_double(gene_resids, file.path(tmp, "resid.f64"))
    put_rank(apply(gene_expression_mat, 2, rank), file.path(tmp, "expr_rank.i16"))
    put_rank(apply(gene_resids, 2, rank, na.last="keep"), file.path(tmp, "resid_rank.i16"))
    n_resid <- nrow(gene_resids); rm(gene_resids, this_chr_expression)

    classes <- list()
    for(tissue_class in sort(unique(sample_info_df$inferno_class[!is.na(sample_info_df$inferno_class)]))) {
        pc_file <- paste0(gtex_expr_dir, "/", gsub(" ", "_", tissue_class), "_top10_PCs.txt")
        class_samples <- sample_info_df$SAMPID[!is.na(sample_info_df$inferno_class) & sample_info_df$inferno_class==tissue_class]
        sample_match <- rownames(gene_expression_mat) %in% gsub("-", ".", class_samples, fixed=T)
        if(!file.exists(pc_file) || !any(sample_match)) { cat("no data for class", tissue_class, "\n"); next }
        tiss_nonexpressed_genes <- apply(gene_expression_mat[sample_match,], 2, function(x) {all(x==0)})
        this_tiss_expr_mat <- gene_expression_mat[sample_match,!tiss_nonexpressed_genes]
        this_tiss_PCs <- read.table(pc_file, header=T, sep="\t", as.is=T)
        X <- model.matrix(~ ., data=this_tiss_PCs[, paste0("PC", 1:NUM_PCS)])
        residual_expr_data <- lm.fit(X, this_tiss_expr_mat)$residuals
        k <- length(classes) + 1L
        put_double(residual_expr_data, file.path(tmp, sprintf("class%02d_resid.f64", k)))
        put_rank(apply(residual_expr_data, 2, rank), file.path(tmp, sprintf("class%02d_rank.i16", k)))
        classes[[tissue_class]] <- list(id=k, samples=which(sample_match), genes=which(!tiss_nonexpressed_genes, useNames=FALSE),
                                        pc_md5=unname(tools::md5sum(pc_file)))
    }
    saveRDS(list(version=CACHE_VERSION, num_PCs=NUM_PCS, source_size=file.size(chr_file),
                 samples=rownames(gene_expression_mat), genes=colnames(gene_expression_mat),
                 sample_tissues=sample_tissues, n_resid=n_resid, classes=classes), file.path(tmp, "meta.rds"))
    unlink(out, recursive=TRUE); stopifnot(file.rename(tmp, out))     # a chromosome appears only when complete
    cat(this_chr, "done:", ncol(gene_expression_mat), "genes x", nrow(gene_expression_mat), "samples\n")
    TRUE
}, mc.cores=cores, mc.preschedule=FALSE)
bad <- which(!vapply(res, isTRUE, logical(1)))
if(length(bad) > 0) stop("failed for: ", paste(basename(chr_files[bad]), collapse=", "), " -- ", as.character(res[[bad[1]]]))
cat("lncRNA cache complete:", length(chr_files), "chromosomes in", cache_dir, "\n")
