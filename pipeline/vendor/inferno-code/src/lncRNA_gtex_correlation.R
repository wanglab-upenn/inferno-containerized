## lncRNA_gtex_correlation.R
## alex amlie-wolf 06/16/17
## after colocalization analysis, this script takes any highly colocalized lncRNAs and finds
## their targets by using expression correlation across all genes and samples in GTEx

library(ggplot2)
library(reshape2)
library(plyr)
library(psych)
library(parallel)
## Dedicated knob, falling back to the COLOC_CORES knob, then 12. Verified env path for the real
## validation run: scripts/validate-advanced.sh (-e COLOC_CORES) -> entrypoint-advanced.sh ->
## INFERNO.py subprocess.call (inherits os.environ, no env= override) -> gtex_lncRNA_corr_bash_wrapper.sh
## -> Rscript, so COLOC_CORES reaches this script. A dedicated LNCRNA_CORES lets us tune lncRNA
## separately (its per-worker expression matrices are larger than COLOC's).
LNCRNA_CORES <- as.integer(Sys.getenv("LNCRNA_CORES", unset=Sys.getenv("COLOC_CORES", unset="12")))
if(is.na(LNCRNA_CORES) || LNCRNA_CORES < 1) LNCRNA_CORES <- 1
## §3 expression-vector read mode (parity with COLOC_READ/ANNOT_READ/KG_READ):
##   auto|prefilter -> awk row-prefilter: read only the lncRNA gene rows (header + Description in
##                     this chromosome's target set). Byte-identical, ~15x faster, no index needed.
##   full           -> legacy read.table of the whole per-chr matrix (escape hatch).
## auto == prefilter (no index to detect, unlike the tabix levers); auto is the default.
LNCRNA_READ <- Sys.getenv("LNCRNA_READ", unset="auto")
if(!LNCRNA_READ %in% c("auto","prefilter","full")) stop("LNCRNA_READ must be auto|prefilter|full")
sessionInfo()

## -----------------------------------------------------------------------------
## 0. Table of Contents
## -----------------------------------------------------------------------------

## 0. Table of Contents
## 1. Function Definitions
## 2. Read in data
## 3. Identify colocalized lncRNAs, pull out their expression vectors
## 4. Compute correlation of all lncRNAs with all GTEx genes
## 5. Analyze correlation patterns and GTEx expression of individual lncRNAs
## 6. Summarize correlation patterns across all lncRNAs and tissues
## 7. Summarize correlation patterns for class-specific correlation analysis

## -----------------------------------------------------------------------------
## 1. Function Definitions
## -----------------------------------------------------------------------------
## make_graphic <- function(filename, width_ratio=1, height_ratio=1, type='png') {
make_graphic <- function(filename, width_ratio=1, height_ratio=1, type='pdf') {
    if(type=='pdf') {
        pdf(file=paste0(filename, ".pdf"), width=10*width_ratio, height=10*height_ratio, pointsize=12, onefile=FALSE)
    } else if(type=='png') {
        ## use type='cairo' for when X11 doesn't work
        png(filename=paste0(filename, ".png"), width=10*width_ratio, height=10*height_ratio, res=300, units='in', type='cairo')
    } else {
        cat('filetype not supported\n')
    }
}

## INFERNO_PLOTS=on|off (default on). off skips all figure generation in this script (low-resource
## mode). Gating wraps every make_graphic()->dev.off() span in if(MAKE_PLOTS) {…}; result tables are
## never gated, so off changes NO table and on is byte-identical to today.
INFERNO_PLOTS <- Sys.getenv("INFERNO_PLOTS", unset="on")
if(!nzchar(INFERNO_PLOTS)) INFERNO_PLOTS <- "on"
if(!(INFERNO_PLOTS %in% c("on","off")))
    stop("INFERNO_PLOTS must be 'on' or 'off', got: '", INFERNO_PLOTS, "'")
MAKE_PLOTS <- INFERNO_PLOTS != "off"

## Read a per-chromosome GTEx expression file for §3. In prefilter/auto mode, keep only the header
## and rows whose Description (col 2) is in keep_descs -- we keep EVERY matching row (incl. a
## non-lncRNA sharing a target Description) so the downstream !duplicated(colnames) first-occurrence
## pick is reproduced exactly. Same read.table parser either way -> identical parsing of kept rows.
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

## LNCRNA_FULL_TABLES=on|off (default on). off skips full_correlation_tables/: every gene's correlation with
## every lncRNA, over 1 GB per run. All files in tables/ are written either way.
LNCRNA_FULL_TABLES <- Sys.getenv("LNCRNA_FULL_TABLES", unset="on")
if(!nzchar(LNCRNA_FULL_TABLES)) LNCRNA_FULL_TABLES <- "on"
if(!(LNCRNA_FULL_TABLES %in% c("on","off")))
    stop("LNCRNA_FULL_TABLES must be 'on' or 'off', got: '", LNCRNA_FULL_TABLES, "'")
write_full_table <- if(LNCRNA_FULL_TABLES == "on") write.table else function(...) invisible()

## ---- LNCRNA_CACHE=auto|require|off (default auto): precomputed GTEx matrices ----
## scripts/build-lncrna-cache.R runs the GTEx-only half of sections 3 and 4 once (same R calls) and stores
## the matrices. auto uses them when they are complete and match this run's inputs, otherwise the full
## computation runs; require stops instead. Directory: LNCRNA_CACHE_DIR, else <gtex_expr_dir>_cache.
LNCRNA_CACHE <- Sys.getenv("LNCRNA_CACHE", unset="auto"); if(!nzchar(LNCRNA_CACHE)) LNCRNA_CACHE <- "auto"
if(!(LNCRNA_CACHE %in% c("auto","require","off")))
    stop("LNCRNA_CACHE must be 'auto', 'require' or 'off', got: '", LNCRNA_CACHE, "'")
## cor(X, M, use="pairwise"), from the compiled bit-identical routine (pairwise_pearson.c) when the image has it
.pairwise_so <- file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])), "pairwise_pearson.so")
.have_pairwise <- file.exists(.pairwise_so) && !inherits(try(dyn.load(.pairwise_so)), "try-error")
pairwise_cor <- function(X, M) {
    r <- if(.have_pairwise) .Call("pairwise_pearson", X, M)
    if(is.null(r)) cor(X, M, use="pairwise", method="pearson") else r
}
## returns the per-chromosome meta data in processing order, or a string saying why it cannot be used.
## Only the tissue classes this run needs are checked: a trimmed data set may lack the files of the others.
open_cache <- function(dir, chr_files, sample_info_df, num_PCs, expr_dir, need_classes) {
    if(!dir.exists(dir)) return(paste("no directory", dir))
    samp <- gsub("-", ".", sample_info_df$SAMPID, fixed=T); metas <- list(); md5 <- list()
    for(chr_file in chr_files) {
        chr <- strsplit(basename(chr_file), "_")[[1]][1]; d <- file.path(dir, chr)
        m <- if(file.exists(file.path(d, "meta.rds"))) readRDS(file.path(d, "meta.rds")) else return(paste("missing", chr))
        if(!identical(m$version, 1L)) return(paste(chr, "has another format version"))
        if(m$num_PCs != num_PCs) return(paste("built for", m$num_PCs, "PCs"))
        if(m$source_size != file.size(chr_file)) return(paste(basename(chr_file), "has changed"))
        if(length(metas) && !identical(m$samples, metas[[1]]$samples)) return("sample order differs between chromosomes")
        if(!identical(m$sample_tissues, sample_info_df$SMTS[match(m$samples, samp)])) return("sample tissues have changed")
        n <- length(m$samples); g <- length(m$genes)
        want <- c(expr.f64=8*n*g, resid.f64=8*m$n_resid*g, expr_rank.i16=2*n*g, resid_rank.i16=2*m$n_resid*g)
        for(cl in need_classes) {
            k <- m$classes[[cl]]; if(is.null(k)) return(paste("no data for", cl, "on", chr))
            cells <- length(k$samples) * length(k$genes)
            want[[sprintf("class%02d_resid.f64", k$id)]] <- 8*cells; want[[sprintf("class%02d_rank.i16", k$id)]] <- 2*cells
            if(is.null(md5[[cl]])) md5[[cl]] <- unname(tools::md5sum(paste0(expr_dir, "/", gsub(" ", "_", cl), "_top10_PCs.txt")))
            if(is.na(md5[[cl]])) return(paste("no PC file for", cl))
            if(!identical(md5[[cl]], k$pc_md5)) return(paste("PCs have changed for", cl))
            if(!identical(k$samples, which(m$samples %in% samp[!is.na(sample_info_df$inferno_class) & sample_info_df$inferno_class==cl])))
                return(paste("samples have changed for", cl))
        }
        if(!identical(unname(file.size(file.path(d, names(want)))), unname(want))) return(paste(chr, "is incomplete"))
        m$dir <- d; metas[[chr]] <- m
    }
    metas
}
## columns first..(first+count-1) of a cached matrix with nr rows
cache_cols <- function(m, file, nr, first, count) {
    con <- file(file.path(m$dir, file), "rb"); on.exit(close(con)); is_rank <- grepl("i16$", file)
    seek(con, (first - 1) * nr * (if(is_rank) 2 else 8))
    v <- if(is_rank) readBin(con, "integer", nr * count, size=2L) / 2 else readBin(con, "double", nr * count)
    if(length(v) != nr * count) stop("short read from ", m$dir, "/", file)
    matrix(v, nrow=nr)
}

## -----------------------------------------------------------------------------
## 2. Read in data
## -----------------------------------------------------------------------------
args <- commandArgs(trailingOnly=TRUE)
cat(args, '\n')

## original implementation, one correlation threshold for both spearman and pearson
if(length(args)==10) {
    outdir <- args[1]
    coloc_result_file <- args[2]   
    gtex_expr_dir <- args[3] 
    sample_info_file <- args[4]
    gencode_lncrna_file <- args[5]    
    fantom5_class_file <- args[6]
    gtex_class_file <- args[7]
    roadmap_class_file <- args[8]
    coloc_h4_thresh <- as.numeric(args[9])
    SEPARATE_CORS <- FALSE
    ## just set the individual thresholds to the single value
    pearson_thresh <- as.numeric(args[10])
    spearman_thresh <- as.numeric(args[10])
    num_PCs <- 10 ## use the default value
## implementation with separate correlation thresholds
} else if(length(args)==11) {
    outdir <- args[1]
    coloc_result_file <- args[2]   
    gtex_expr_dir <- args[3] 
    sample_info_file <- args[4]
    gencode_lncrna_file <- args[5]    
    fantom5_class_file <- args[6]
    gtex_class_file <- args[7]
    roadmap_class_file <- args[8]
    coloc_h4_thresh <- as.numeric(args[9])
    pearson_thresh <- as.numeric(args[10])
    spearman_thresh <- as.numeric(args[11])
    SEPARATE_CORS <- TRUE
    num_PCs <- 10 ## use the default value
## implementation with separate correlation thresholds and explicit number of PCs to use
} else if(length(args)==12) {
    outdir <- args[1]
    coloc_result_file <- args[2]   
    gtex_expr_dir <- args[3] 
    sample_info_file <- args[4]
    gencode_lncrna_file <- args[5]    
    fantom5_class_file <- args[6]
    gtex_class_file <- args[7]
    roadmap_class_file <- args[8]
    coloc_h4_thresh <- as.numeric(args[9])
    pearson_thresh <- as.numeric(args[10])
    spearman_thresh <- as.numeric(args[11])
    SEPARATE_CORS <- TRUE
    num_PCs <- as.numeric(args[12])
} else {
    stop("Incorrect number of arguments. Should be: <outdir> <coloc_result_file> <gtex_expression_dir> <gtex_sample_info> <gencode lncRNA annotation table> <fantom5_class_file> <gtex_class_file> <roadmap_class_file> <P(H_4) threshold> <correlation value threshold>\n")
}

dir.create(paste0(outdir, "/plots/"), F, T)
dir.create(paste0(outdir, "/tables/"), F, T)
dir.create(paste0(outdir, "/full_correlation_tables/"), F, T)

summary_file <- paste0(outdir, '/tables/', 'lncRNA_corr_summary.txt')

## read in the lncRNA annotations (genes only)
gencode_lncrnas <- read.table(pipe(paste0("awk -F$'\t' '$3==\"gene\"' ", gencode_lncrna_file)), header=F, sep="\t", quote="", as.is=T)
## parse out the gene_id information in a new column
all_gencode_info <- strsplit(gsub("\"", "", gencode_lncrnas$V9), "; ")
gencode_lncrnas$gene_id <- unlist(lapply(all_gencode_info, function(x) {
    gsub("gene_id ", "", x[grep("gene_id", x)])
}))

## to get the right colors, read in all the categorizations from INFERNO
fantom5_category_df <- read.table(fantom5_class_file, header=T, sep="\t", quote="", as.is=T, comment.char="")
gtex_category_df <- read.table(gtex_class_file, header=T, sep="\t", quote="", as.is=T, comment.char="")
## tweak the GTEx categories to match up with the sample data frame
gtex_category_df$SMTSD <- gsub("_Analysis.snpgenes", "", gtex_category_df$GTEx.Data)
gtex_category_df$SMTSD <- gsub("_", " ", gtex_category_df$SMTSD)

roadmap_category_df <- read.table(roadmap_class_file, header=T, sep="\t", quote="", as.is=T, comment.char="")

## find the full list of classes
all_classes <- sort(union(fantom5_category_df$Class, union(gtex_category_df$Class, roadmap_category_df$Class)))

## now define the color palette
## generated from http://tools.medialab.sciences-po.fr/iwanthue/
## parameters: H 0-360, C 0.46 - 3, L 0.5-1.5
category_colors <- c(rgb(227,191,35, maxColorValue=255), rgb(224,98,247, maxColorValue=255), rgb(36,153,165, maxColorValue=255), rgb(232,2,58, maxColorValue=255), rgb(30,181,54, maxColorValue=255), rgb(253,164,185, maxColorValue=255), rgb(44,115,232, maxColorValue=255), rgb(83,118,43, maxColorValue=255), rgb(203,50,133, maxColorValue=255), rgb(194,196,252, maxColorValue=255), rgb(157,236,192, maxColorValue=255), rgb(141,86,174, maxColorValue=255), rgb(253,133,114, maxColorValue=255), rgb(175,242,253, maxColorValue=255), rgb(149,87,122, maxColorValue=255), rgb(131,233,24, maxColorValue=255), rgb(182,241,140, maxColorValue=255), rgb(252,50,7, maxColorValue=255), rgb(244,148,221, maxColorValue=255), rgb(40,169,123, maxColorValue=255), rgb(247,183,144, maxColorValue=255), rgb(242,184,94, maxColorValue=255), rgb(53,108,145, maxColorValue=255), rgb(198,8,78, maxColorValue=255), rgb(61,115,80, maxColorValue=255), rgb(41,232,215, maxColorValue=255), rgb(122,107,24, maxColorValue=255), rgb(79,153,241, maxColorValue=255), rgb(100,130,128, maxColorValue=255), rgb(166,169,37, maxColorValue=255), rgb(203,137,237, maxColorValue=255), rgb(178,204,231, maxColorValue=255))
names(category_colors) <- all_classes

cat_col_scale <- scale_fill_manual(name="Tissue Category", values=category_colors)

## for the tissue-specific analysis, we also want to get the sample attributes
sample_info_df <- read.table(sample_info_file, header=T, sep="\t", quote="", as.is=T)
## also add a new column to the sample info DF to match (get rid of the stupid naming in the
## GTEx data)
sample_info_df$inferno_match <- gsub("- ", "", gsub("\\(|\\)", "", sample_info_df$SMTSD))
## and a column for the actual class
sample_info_df$inferno_class <- gtex_category_df$Class[match(sample_info_df$inferno_match, gtex_category_df$SMTSD)]

## get the sample IDs of all samples that we actually have an INFERNO category for
expression_samples <- gsub("-", ".", sample_info_df$SAMPID[sample_info_df$inferno_match %in% gtex_category_df$SMTSD])

## read in the colocalization results
all_coloc_results <- read.table(coloc_result_file, header=T, sep="\t", quote="", as.is=T)
## also figure out the prefix from this
outprefix <- gsub("_gtex_coloc_summaries.txt", "", basename(coloc_result_file), fixed=T)

## -----------------------------------------------------------------------------
## 3. Identify colocalized lncRNAs, pull out their expression vectors
## -----------------------------------------------------------------------------
top_coloc_hits <- all_coloc_results[all_coloc_results$PP.H4.abf >= coloc_h4_thresh,]
rm(all_coloc_results)

## find lncRNAs
## skip the information column from GENCODE, for now
top_lncrna_hits <- merge(top_coloc_hits, gencode_lncrnas[,-9], by.x="eqtl_gene_id", by.y="gene_id")

if(nrow(top_lncrna_hits)==0) {
    cat("No strongly colocalized lncRNA signals found!\n")
    cat("No strongly colocalized lncRNA signals found!\n", file=summary_file, append=T)
} else {
    cat(length(unique(top_lncrna_hits$eqtl_gene_name)), "unique lncRNAs across",
        length(unique(top_lncrna_hits$tissue)), "unique GTEx tissues and",
        length(unique(top_lncrna_hits$gtex_tissue_class)), "tissue classes found in data\n")

cat(length(unique(top_lncrna_hits$eqtl_gene_name)), "unique lncRNAs across",
                 length(unique(top_lncrna_hits$tissue)), "unique GTEx tissues and",
                 length(unique(top_lncrna_hits$gtex_tissue_class)), "tissue classes found in data\n", file=summary_file, append=T)

## save the expression vectors as a named list
{
expr_vec_start <- proc.time()
lncrna_expression_vectors <- list()
## also save their tissue-specific residuals
lncrna_tissue_resids <- list()

.cache <- if(LNCRNA_CACHE == "off") "switched off" else {
    open_cache(Sys.getenv("LNCRNA_CACHE_DIR", unset=paste0(sub("/+$", "", gtex_expr_dir), "_cache")),
               sort(list.files(gtex_expr_dir, 'chr.*_gtex_expression.txt', full.names=T)), sample_info_df, num_PCs, gtex_expr_dir,
               unique(top_lncrna_hits$gtex_tissue_class))
}
if(is.character(.cache)) {
    if(LNCRNA_CACHE == "require") stop("LNCRNA_CACHE=require, but the precomputed GTEx data cannot be used: ", .cache)
    cat("Not using precomputed GTEx data:", .cache, "\n"); .cache <- NULL
} else cat("Using precomputed GTEx data for", length(.cache), "chromosomes\n")

for(this_chr in sort(unique(top_lncrna_hits$V1))) {
    cat("Reading in lncRNA expression levels from", this_chr, "\n")

    chr_file <- paste0(gtex_expr_dir, '/', this_chr, '_gtex_expression.txt')

    ## §3 only needs this chromosome's colocalized-lncRNA rows; prefilter the read (LNCRNA_READ).
    this_chr_keep <- unique(top_lncrna_hits$eqtl_gene_name[top_lncrna_hits$V1 == this_chr])
    if(!is.null(.cache)) {
        ## already filtered to expressed, first-occurrence genes
        .m <- .cache[[this_chr]]; .cols <- which(.m$genes %in% this_chr_keep)
        gene_expression_mat <- matrix(vapply(.cols, function(j) cache_cols(.m, "expr.f64", length(.m$samples), j, 1L)[,1],
                                             numeric(length(.m$samples))),
                                      nrow=length(.m$samples), dimnames=list(.m$samples, .m$genes[.cols]))
    } else {
    this_chr_expression <- read_chr_expression(chr_file, this_chr_keep, LNCRNA_READ)

    ## make this into a matrix of gene expression levels (genes are columns, samples are rows)
    gene_expression_mat <- t(data.matrix(this_chr_expression[,3:ncol(this_chr_expression)]))
    colnames(gene_expression_mat) <- this_chr_expression$Description

    ## filter out genes that are never expressed
    nonexpressed_genes <- apply(gene_expression_mat, 2, function(x) {all(x==0)})

    gene_expression_mat <- gene_expression_mat[,!nonexpressed_genes & !duplicated(colnames(gene_expression_mat)), drop=FALSE]
    }

    for(lncrna in sort(unique(top_lncrna_hits$eqtl_gene_name[top_lncrna_hits$V1==this_chr]))) {
        if(lncrna %in% colnames(gene_expression_mat)) {
            lncrna_expression_vectors[[lncrna]] <- as.matrix(gene_expression_mat[,which(colnames(gene_expression_mat)==lncrna)])
        } else {
            cat("lncRNA", lncrna, "was not found in GTEx expression data by name!\n")
            cat("lncRNA", lncrna, "was not found in GTEx expression data by name!\n", file=summary_file, append=T)
        }
    }

    ## now get the tissue-specific residuals
    for(tissue_class in sort(unique(top_lncrna_hits$gtex_tissue_class))) {
        ## find the matching samples
        class_samples <- sample_info_df$SAMPID[!is.na(sample_info_df$inferno_class) &
                                               sample_info_df$inferno_class==tissue_class]
        ## use a logical vector to match samples (both the lncRNA and the gene matrices). use the
        ## first lncRNA with any expression (to avoid the case of non-expressed lncRNAs)
        sample_match <- rownames(lncrna_expression_vectors[[1]]) %in% gsub("-", ".", class_samples, fixed=T)
        ## now also have to filter to get genes that are expressed in this tissue
        tiss_nonexpressed_genes <- apply(gene_expression_mat[sample_match,, drop=FALSE], 2, function(x) {all(x==0)})
        cat(sum(tiss_nonexpressed_genes), "genes are never expressed in", tissue_class, "and are filtered out.\n")
        ## cat(sum(tiss_nonexpressed_genes), "genes are never expressed in", tissue_class, "and are filtered out.\n", file=summary_file, append=T)

        this_tiss_expr_mat <- gene_expression_mat[sample_match,!tiss_nonexpressed_genes, drop=FALSE]
        
        ## now read in the top 10 PCs for this tissue
        this_tiss_PCs <- read.table(paste0(gtex_expr_dir, "/", gsub(" ", "_", tissue_class), "_top10_PCs.txt"), header=T, sep="\t", as.is=T)
        
        ## now loop through the lncRNAs that are colocalized in this tissue class and come from
        ## this chromosome and get their residuals
        for(lncrna in sort(unique(top_lncrna_hits$eqtl_gene_name[top_lncrna_hits$gtex_tissue_class==tissue_class & top_lncrna_hits$V1==this_chr]))) {
            if(lncrna %in% colnames(this_tiss_expr_mat)) {
                this_lncrna_data <- cbind(y=this_tiss_expr_mat[,which(colnames(this_tiss_expr_mat)==lncrna)], this_tiss_PCs)
                f <- paste("y ~", paste0("PC", 1:10, collapse=" + "))                
                lncrna_tissue_resids[[lncrna]][[tissue_class]] <- as.matrix(residuals(lm(f, this_lncrna_data)))
            } else {
                cat("lncRNA", lncrna, "was not found in GTEx expression data in", tissue_class, "by name!\n")
                cat("lncRNA", lncrna, "was not found in GTEx expression data in", tissue_class, "by name!\n", file=summary_file, append=T)
            }
        }
    }
    
}

reading_time <- proc.time() - expr_vec_start
cat("Reading in all lncRNA expression vectors took", (reading_time)[['elapsed']], 'seconds\n')
cat("Reading in all lncRNA expression vectors took", (reading_time)[['elapsed']], 'seconds\n', file=summary_file, append=T)
}

## -----------------------------------------------------------------------------
## 4. Compute correlation of all lncRNAs with all GTEx genes
## -----------------------------------------------------------------------------
## Reproduce psych::corr.test(adjust="none") output ($r, $p) without the per-call psych overhead:
## r via cor() (identical), p via corr.test's EXACT t-approximation (pearson exact; spearman = the
## same t-stat on the rank-correlation r). x is the lncRNA vector, M the gene-expression matrix.
## The arithmetic below mirrors corr.test's source operation-for-operation (verified in Step 1) --
## byte-identity requires matching its float-operation ORDER, not just a mathematically-equal form.
## NOTE: use="pairwise" is REQUIRED -- corr.test internally calls cor(x, y, use="pairwise", method),
## and for pearson use="everything" (cor's default) vs use="pairwise" rounds differently in the last
## bit (~1e-16, ~93/200 genes), which would diverge $r and thus $p. Matching use= pins byte-identity.
cor_with_p <- function(x, M, method) {
    r <- cor(x, M, use="pairwise", method=method)  # 1 x G matrix, colnames = colnames(M) -- identical to corr.test$r
    n <- nrow(M)                             # per-call sample count (expression data is NA-free)
    t <- (r * sqrt(n - 2)) / sqrt(1 - r^2)              # NOT r*sqrt((n-2)/(1-r^2)) -- different rounding
    p <- -2 * expm1(pt(abs(t), (n - 2), log.p=TRUE))    # corr.test's tail form, NOT 2*pt(-abs(t))
    p[p > 1] <- 1                                       # corr.test clamps; matters when r≈0 -> p slightly >1
    list(r=r, p=p)
}
## Spearman == pearson-on-ranks (R's own definition, same C_cor path). The gene-matrix ranks are
## IDENTICAL across all lncRNAs on a chromosome, so the caller precomputes rankM ONCE and passes it
## here; we rank only the (cheap, single-column) lncRNA vector. `use` mirrors the call this replaces:
##   use="all.obs"    reproduces cor(x, M, use="pairwise",   method="spearman")  [xtissue / tspec]
##   use="everything" reproduces cor(x, M, use="everything", method="spearman")  [the partial cor]
## p-values use the SAME t-approximation as cor_with_p (spearman p = that t-stat on the rank r).
cor_with_p_cached <- function(x, rankM, use="all.obs") {
    rank_x <- rank(x[, 1])
    r <- cor(rank_x, rankM, use=use, method="pearson")   # 1 x G, colnames = colnames(rankM)
    n <- nrow(rankM)
    t <- (r * sqrt(n - 2)) / sqrt(1 - r^2)
    p <- -2 * expm1(pt(abs(t), (n - 2), log.p=TRUE))
    p[p > 1] <- 1
    list(r=r, p=p)
}
## ---- section 4 from the precomputed matrices ----
## The same correlations as the per-chromosome workers below, but all lncRNAs go through one cor() call per
## slice of genes, so each matrix is read once and memory stays at a few hundred MB per worker.
correlate_from_cache <- function(metas, expr_vectors, tissue_resids, hits, cores, slice=1000L) {
    p_from_r <- function(r, n) {                     # same operations as cor_with_p
        t <- (r * sqrt(n - 2)) / sqrt(1 - r^2)
        p <- -2 * expm1(pt(abs(t), (n - 2), log.p=TRUE)); p[p > 1] <- 1; p
    }
    lncs <- names(expr_vectors)
    ts_classes <- unique(hits$gtex_tissue_class)
    ts_lncs <- lapply(setNames(ts_classes, ts_classes), function(cl)
        intersect(unique(hits$eqtl_gene_name[hits$gtex_tissue_class==cl]), lncs))
    X <- do.call(cbind, lapply(expr_vectors, function(v) v[,1])); Xrank <- apply(X, 2, rank)
    sample_tissues <- metas[[1]]$sample_tissues
    R <- do.call(cbind, lapply(expr_vectors, function(v) residuals(lm(v ~ sample_tissues))))
    Rrank <- apply(R, 2, rank, na.last="keep")

    tasks <- list()
    for(chr in names(metas)) {
        for(first in seq(1L, length(metas[[chr]]$genes), by=slice)) tasks[[length(tasks)+1L]] <- list(chr=chr, first=first)
        tasks[[length(tasks)+1L]] <- list(chr=chr, first=NA)      # the tissue-specific part
    }
    res <- mclapply(tasks, function(task) {
        m <- metas[[task$chr]]; n <- length(m$samples)
        if(!is.na(task$first)) {
            k <- min(slice, length(m$genes) - task$first + 1L)
            pr <- pairwise_cor(X, cache_cols(m, "expr.f64", n, task$first, k))
            sr <- cor(Xrank, cache_cols(m, "expr_rank.i16", n, task$first, k), use="all.obs", method="pearson")
            return(list(pr, sr, p_from_r(pr, n), p_from_r(sr, n),
                        cor(R, cache_cols(m, "resid.f64", m$n_resid, task$first, k), method="pearson"),
                        cor(Rrank, cache_cols(m, "resid_rank.i16", m$n_resid, task$first, k), use="everything", method="pearson")))
        }
        out <- list()
        for(cl in ts_classes) {
            if(!length(ts_lncs[[cl]])) next
            kl <- m$classes[[cl]]; nc <- length(kl$samples); g <- length(kl$genes)
            if(is.null(kl)) stop("no precomputed data for tissue class ", cl)
            V <- do.call(cbind, lapply(ts_lncs[[cl]], function(l) tissue_resids[[l]][[cl]][,1]))
            pr <- pairwise_cor(V, cache_cols(m, sprintf("class%02d_resid.f64", kl$id), nc, 1L, g))
            sr <- cor(apply(V, 2, rank), cache_cols(m, sprintf("class%02d_rank.i16", kl$id), nc, 1L, g), use="all.obs", method="pearson")
            out[[cl]] <- list(pr, sr, p_from_r(pr, nc), p_from_r(sr, nc))
        }
        list(ts=out)
    }, mc.cores=cores, mc.preschedule=FALSE)
    bad <- which(vapply(res, function(x) is.null(x) || inherits(x, "try-error"), logical(1)))
    if(length(bad) > 0)
        stop("lncRNA worker(s) failed/killed for: ", paste(unique(vapply(tasks[bad], `[[`, "", "chr")), collapse=", "), ". First: ",
             if(is.null(res[[bad[1]]])) "worker returned NULL (killed by signal, e.g. OOM)" else as.character(res[[bad[1]]]))
    ## Put the pieces back as the tables the rbind()s below would have made, row names included: those
    ## are gene names, made unique each time another block of genes was appended.
    append_names <- function(have, more) if(is.null(have)) more else if(anyDuplicated(all <- c(have, more))) make.unique(all, sep="") else all
    is_ts <- vapply(tasks, function(t) is.na(t$first), logical(1)); chr_of <- vapply(tasks, `[[`, "", "chr")
    genes <- unlist(lapply(metas, `[[`, "genes"), use.names=FALSE)
    chrs <- rep(names(metas), vapply(metas, function(m) length(m$genes), 1L))
    rn <- NULL; for(m in metas) rn <- append_names(rn, m$genes)
    col <- function(j, i) unlist(lapply(res[!is_ts], function(x) x[[j]][i,]), use.names=FALSE)
    xt <- lapply(setNames(seq_along(lncs), lncs), function(i)
        data.frame(chr=chrs, gene=genes, pearson_cor=col(1,i), spearman_cor=col(2,i), pearson_pval=col(3,i), spearman_pval=col(4,i),
                   pearson_partial_cor=col(5,i), spearman_partial_cor=col(6,i), row.names=rn, stringsAsFactors=F))
    ts <- list(); ts_res <- setNames(lapply(res[is_ts], `[[`, "ts"), chr_of[is_ts])
    for(lnc in unique(unlist(ts_lncs, use.names=FALSE))) {
        cls <- names(ts_lncs)[vapply(ts_lncs, function(v) lnc %in% v, logical(1))]
        blocks <- list(); rn <- NULL
        for(chr in names(metas)) {
            chr_rn <- NULL
            for(cl in cls) {
                g <- metas[[chr]]$genes[metas[[chr]]$classes[[cl]]$genes]; i <- match(lnc, ts_lncs[[cl]]); v <- ts_res[[chr]][[cl]]
                blocks[[length(blocks)+1L]] <- list(tissue_class=rep(cl, length(g)), chr=rep(chr, length(g)), gene=g, pearson_cor=v[[1]][i,],
                    spearman_cor=v[[2]][i,], pearson_pval=v[[3]][i,], spearman_pval=v[[4]][i,])
                chr_rn <- append_names(chr_rn, g)
            }
            rn <- append_names(rn, chr_rn)
        }
        cols <- lapply(setNames(nm=names(blocks[[1]])), function(nm) unlist(lapply(blocks, `[[`, nm), use.names=FALSE))
        ts[[lnc]] <- data.frame(cols, row.names=rn, stringsAsFactors=F)
    }
    list(xt=xt, ts=ts)
}
{
corr_start <- proc.time()
if(!is.null(.cache) && length(lncrna_expression_vectors) > 0) {
cat("Computing lncRNA correlations across", LNCRNA_CORES, "workers from precomputed GTEx data\n")
.cr <- correlate_from_cache(.cache, lncrna_expression_vectors, lncrna_tissue_resids, top_lncrna_hits, LNCRNA_CORES)
lncrna_correlation_dfs <- .cr$xt; tissue_spec_lncrna_correlation_dfs <- .cr$ts; rm(.cr)
} else {
## NB: the GLOBAL lncrna_correlation_dfs / tissue_spec_lncrna_correlation_dfs are built by the
## deterministic combine AFTER the parallel region; each worker accumulates into LOCAL lists.
.lncrna_chr_files <- sort(list.files(gtex_expr_dir, 'chr.*_gtex_expression.txt', full.names=T))
cat("Computing lncRNA correlations across", LNCRNA_CORES, "workers over", length(.lncrna_chr_files), "chromosomes\n")
.lncrna_chr_results <- mclapply(.lncrna_chr_files, function(chr_file) {
    ## per-chr LOCAL accumulators (replace the shared lists for this chromosome's work)
    lncrna_correlation_dfs <- list()
    tissue_spec_lncrna_correlation_dfs <- list()
    this_chr <- strsplit(basename(chr_file), "_")[[1]][1]
    cat("Reading gene expression data from", this_chr, "\n")
    this_chr_expression <- read.table(chr_file, header=T, sep="\t", as.is=T)
    
    ## make this into a matrix of gene expression levels (genes are columns, samples are rows)
    gene_expression_mat <- t(data.matrix(this_chr_expression[,3:ncol(this_chr_expression)]))
    colnames(gene_expression_mat) <- this_chr_expression$Description
    
    ## filter out genes that are never expressed
    nonexpressed_genes <- apply(gene_expression_mat, 2, function(x) {all(x==0)})
    cat(sum(nonexpressed_genes), "genes are never expressed in", this_chr, "and are filtered out.\n")
    ## cat(sum(nonexpressed_genes), "genes are never expressed in", this_chr, "and are filtered out.\n", file=summary_file, append=T)

    ## remove duplicated genes
    gene_expression_mat <- gene_expression_mat[,!nonexpressed_genes & !duplicated(colnames(gene_expression_mat))]

    ## for partial correlation analysis against the tissues of each sample and for
    ## tissue-specific correlation analysis
    sample_tissues <- sample_info_df$SMTS[match(rownames(gene_expression_mat),
                                                gsub("-", ".", sample_info_df$SAMPID, fixed=T))]
    
    ## now go through and compute the full correlation of each lncRNA with the genes on this chromosome
    cat("Analyzing cross-tissue lncRNA correlations: ")
    ## gene residuals against sample tissues do NOT depend on the lncRNA -- compute once per chr
    gene_resids <- residuals(lm(gene_expression_mat ~ sample_tissues))
    ## rank-hoist: rank each gene matrix ONCE per chr; reused across all lncRNAs (spearman==pearson-on-ranks)
    gene_rank_mat <- apply(gene_expression_mat, 2, rank)                 # for cor_with_p_cached(use="all.obs")
    gene_resids_rank <- apply(gene_resids, 2, rank, na.last="keep")      # for the partial spearman (everything)
    for(lncrna in names(lncrna_expression_vectors)) {
        cat(lncrna, " ")
        this_lncrna_pearson_cor <- cor_with_p(lncrna_expression_vectors[[lncrna]], gene_expression_mat, "pearson")
        this_lncrna_spearman_cor <- cor_with_p_cached(lncrna_expression_vectors[[lncrna]], gene_rank_mat, use="all.obs")

        ## extract the residuals of the regression of each gene's expression against these tissues
        this_lncrna_resids <- residuals(lm(lncrna_expression_vectors[[lncrna]] ~ sample_tissues))
        
        ## now do correlation with these residuals (skip the p-values for these)
        this_lncrna_pearson_partial_cor <- cor(this_lncrna_resids, gene_resids, method="pearson")
        this_lncrna_spearman_partial_cor <- cor(rank(this_lncrna_resids, na.last="keep"), gene_resids_rank, use="everything", method="pearson")

        this_lncrna_corr_df <- data.frame(chr=this_chr,
                                          gene=colnames(this_lncrna_pearson_cor$r),
                                          pearson_cor=this_lncrna_pearson_cor$r[1,],
                                          spearman_cor=this_lncrna_spearman_cor$r[1,],
                                          pearson_pval=this_lncrna_pearson_cor$p[1,],
                                          spearman_pval=this_lncrna_spearman_cor$p[1,],
                                          pearson_partial_cor=this_lncrna_pearson_partial_cor[1,],
                                          spearman_partial_cor=this_lncrna_spearman_partial_cor[1,],
                                          stringsAsFactors = F)

        ## add this to the data frame for this lncRNA
        lncrna_correlation_dfs[[lncrna]] <- rbind(lncrna_correlation_dfs[[lncrna]], this_lncrna_corr_df)
    }

    cat("\nPerforming tissue-specific correlation analysis\n")
    ## now do the tissue-specific correlation analysis (only look at tissue classes with a
    ## strong co-localized signal for each lncRNA)
    for(tissue_class in unique(top_lncrna_hits$gtex_tissue_class)) {
        ## find the matching samples
        class_samples <- sample_info_df$SAMPID[!is.na(sample_info_df$inferno_class) &
                                               sample_info_df$inferno_class==tissue_class]
        ## use a logical vector to match samples (both the lncRNA and the gene matrices). use the
        ## first lncRNA with any expression (to avoid the case of non-expressed lncRNAs)
        sample_match <- rownames(lncrna_expression_vectors[[1]]) %in% gsub("-", ".", class_samples, fixed=T)
        ## now also have to filter to get genes that are expressed in this tissue
        tiss_nonexpressed_genes <- apply(gene_expression_mat[sample_match,], 2, function(x) {all(x==0)})
        cat(sum(tiss_nonexpressed_genes), "genes are never expressed in", tissue_class, "and are filtered out.\n")
        ## don't write this to the summary because it becomes too much to look at
        
        this_tiss_expr_mat <- gene_expression_mat[sample_match,!tiss_nonexpressed_genes]
        
        ## now read in the top 10 PCs for this tissue
        this_tiss_PCs <- read.table(paste0(gtex_expr_dir, "/", gsub(" ", "_", tissue_class), "_top10_PCs.txt"), header=T, sep="\t", as.is=T)

        ## regress the gene expression data on these
        if(sum(rownames(this_tiss_expr_mat)!=this_tiss_PCs$sample) > 0) {
            cat(sum(rownames(this_tiss_expr_mat)!=this_tiss_PCs$sample), "PC and expression samples are out of order!\n")
        }
        
        ## vectorize: one lm.fit on the shared PC design replaces the per-gene formula-lm (byte-identical residuals)
        X <- model.matrix(~ ., data=this_tiss_PCs[, paste0("PC", 1:num_PCs)])
        residual_expr_data <- lm.fit(X, this_tiss_expr_mat)$residuals
        colnames(residual_expr_data) <- colnames(this_tiss_expr_mat)   # lm.fit may drop colnames; gene labels feed the output df
        ## rank-hoist the tissue residuals ONCE per class for the tissue-specific spearman
        tiss_rank_mat <- apply(residual_expr_data, 2, rank)
        
        ## now loop through the lncRNAs that are colocalized in this tissue class
        for(lncrna in unique(top_lncrna_hits$eqtl_gene_name[top_lncrna_hits$gtex_tissue_class==tissue_class])) {
            if(!lncrna %in% names(lncrna_expression_vectors)) {
                ## if this lncRNA wasn't expressed, skip it
                next
            }
            this_lncrna_tiss_pearson_cor <- cor_with_p(
                lncrna_tissue_resids[[lncrna]][[tissue_class]], residual_expr_data, "pearson")
            this_lncrna_tiss_spearman_cor <- cor_with_p_cached(
                lncrna_tissue_resids[[lncrna]][[tissue_class]], tiss_rank_mat, use="all.obs")

            this_lncrna_tiss_corr_df <- data.frame(
                tissue_class=tissue_class,
                chr=this_chr,
                gene=colnames(this_lncrna_tiss_pearson_cor$r),
                pearson_cor=this_lncrna_tiss_pearson_cor$r[1,],
                spearman_cor=this_lncrna_tiss_spearman_cor$r[1,],
                pearson_pval=this_lncrna_tiss_pearson_cor$p[1,],
                spearman_pval=this_lncrna_tiss_spearman_cor$p[1,],
                stringsAsFactors = F)

            ## add this to the data frame
            tissue_spec_lncrna_correlation_dfs[[lncrna]] <- rbind(tissue_spec_lncrna_correlation_dfs[[lncrna]], this_lncrna_tiss_corr_df)
        }
    }
        
    cat("\n")
    return(list(xt=lncrna_correlation_dfs, ts=tissue_spec_lncrna_correlation_dfs))
}, mc.cores=LNCRNA_CORES, mc.preschedule=FALSE)

## reject BOTH try-error (a caught R error) AND NULL (worker killed by signal -- OOM/SIGKILL returns
## NULL, not a try-error; without the is.null check a killed worker would slip the guard and silently
## drop that chromosome's genes, since the combine over names(NULL) contributes nothing).
.lncrna_bad <- which(vapply(.lncrna_chr_results,
    function(x) is.null(x) || inherits(x, "try-error"), logical(1)))
if(length(.lncrna_bad) > 0) {
    .bad_chrs <- basename(.lncrna_chr_files[.lncrna_bad])
    .first <- .lncrna_chr_results[[.lncrna_bad[1]]]
    .msg <- if(inherits(.first, "try-error")) conditionMessage(attr(.first, "condition")) else "worker returned NULL (killed by signal, e.g. OOM)"
    stop("lncRNA worker(s) failed/killed for chromosome file(s): ", paste(.bad_chrs, collapse=", "),
         " -- aborting to avoid silently dropping a chromosome's genes. First: ", .msg)
}
## combine per-lncRNA across chromosomes IN chromosome order. mclapply preserves input order, which is
## sort(.lncrna_chr_files) -- identical to the old serial accumulation order, so the section-5
## order(abs(mean_cor)) stable sort breaks ties identically -> byte-identical tables.
lncrna_correlation_dfs <- list()
tissue_spec_lncrna_correlation_dfs <- list()
for(.cr in .lncrna_chr_results) {
    for(.l in names(.cr$xt)) lncrna_correlation_dfs[[.l]] <- rbind(lncrna_correlation_dfs[[.l]], .cr$xt[[.l]])
    for(.l in names(.cr$ts)) tissue_spec_lncrna_correlation_dfs[[.l]] <- rbind(tissue_spec_lncrna_correlation_dfs[[.l]], .cr$ts[[.l]])
}
}

corr_time <- proc.time() - corr_start
 cat("Computing all expression correlations took", (corr_time)[['elapsed']], 'seconds\n')
 cat("Computing all expression correlations took", (corr_time)[['elapsed']], 'seconds\n', file=summary_file, append=T)
}

## -----------------------------------------------------------------------------
## 5. Analyze correlation patterns and GTEx expression of individual lncRNAs
## -----------------------------------------------------------------------------
## now loop through all the lncRNAs and do individual analysis on them
## for convenience, make a data frame storing the correlated genes and which lncRNA they came from
all_lncrna_targets <- data.frame(stringsAsFactors = FALSE)

for(lncrna in names(lncrna_correlation_dfs)) {
    cat("Analyzing", lncrna, "correlation patterns\n")    
    cat("Analyzing", lncrna, "correlation patterns\n", file=summary_file, append=T)    
    
    ## add mean correlation values
    lncrna_correlation_dfs[[lncrna]]$mean_cor <- rowMeans(lncrna_correlation_dfs[[lncrna]][,c("pearson_cor", "spearman_cor")])
    lncrna_correlation_dfs[[lncrna]]$mean_partial_cor <- rowMeans(lncrna_correlation_dfs[[lncrna]][,c("pearson_partial_cor", "spearman_partial_cor")])
    ## sort by that
    lncrna_correlation_dfs[[lncrna]] <- lncrna_correlation_dfs[[lncrna]][order(abs(lncrna_correlation_dfs[[lncrna]]$mean_cor), decreasing=T),]

    ## correct the p-values
    lncrna_correlation_dfs[[lncrna]]$pearson_padj <- p.adjust(lncrna_correlation_dfs[[lncrna]]$pearson_pval, method="bonferroni")
    lncrna_correlation_dfs[[lncrna]]$spearman_padj <- p.adjust(lncrna_correlation_dfs[[lncrna]]$spearman_pval, method="bonferroni")

    ## write out the table with full correlations, for posterity
    write_full_table(lncrna_correlation_dfs[[lncrna]], 
                paste0(outdir, '/full_correlation_tables/', lncrna, '_correlations.txt'),
                quote=F, sep="\t", row.names=F, col.names=T)

    ## now get rid of the entry for the lncRNA itself
    lncrna_correlation_dfs[[lncrna]] <- lncrna_correlation_dfs[[lncrna]][lncrna_correlation_dfs[[lncrna]]$gene!=lncrna,]   
    
    ## also write out all the genes meeting the correlation thresholds
    corr_thresh_vec <- abs(lncrna_correlation_dfs[[lncrna]]$pearson_cor) > pearson_thresh & abs(lncrna_correlation_dfs[[lncrna]]$spearman_cor) > spearman_thresh
    cat(sum(corr_thresh_vec), 'genes met a', pearson_thresh, 'Pearson and', spearman_thresh, 'Spearman correlation threshold\n')
    cat(sum(corr_thresh_vec), 'genes met a', pearson_thresh, 'Pearson and', spearman_thresh, 'Spearman correlation threshold\n', file=summary_file, append=T)
        
    if(sum(corr_thresh_vec) > 0) {
        write.table(lncrna_correlation_dfs[[lncrna]][corr_thresh_vec,],
                    paste0(outdir, '/tables/', lncrna, '_correlated_genes_over_', pearson_thresh, '_pearson_', spearman_thresh, '_spearman.txt'),
                    quote=F, sep="\t", row.names=F, col.names=T)
    
        ## save this to the master data frame with only the main correlation numbers
        ## also save the tissues
        all_lncrna_targets <- rbind(all_lncrna_targets,
                                    data.frame(
                                        lncRNA = lncrna,
                                        tissues = paste0(unique(top_lncrna_hits$tissue[top_lncrna_hits$eqtl_gene_name==lncrna]), collapse=";"),
                                        classes = paste0(unique(top_lncrna_hits$gtex_tissue_class[top_lncrna_hits$eqtl_gene_name==lncrna]), collapse=";"),
                                        target_gene = lncrna_correlation_dfs[[lncrna]]$gene[corr_thresh_vec],
                                        lncrna_correlation_dfs[[lncrna]][corr_thresh_vec, c("pearson_cor", "spearman_cor")], stringsAsFactors = F))
    }

    lncrna_out <- gsub("/", "_", lncrna, fixed=T)
    dir.create(paste0(outdir, '/plots/', lncrna_out), F, T)

    ## next, make a scatterplot to compare the two types of correlations
    heatmap_col_lims <- c("blue", "red")

if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', lncrna_out, '/', lncrna_out, '_correlation_scatterplot'))
    print(ggplot(lncrna_correlation_dfs[[lncrna]], aes(x=pearson_cor, y=spearman_cor)) +
          geom_point(aes(color=mean_cor)) + 
          scale_colour_gradient(low=heatmap_col_lims[1], high=heatmap_col_lims[2],
                                guide="colorbar", limits=range(lncrna_correlation_dfs[[lncrna]]$mean_cor)) +
          theme_bw() +
          scale_x_continuous(limits=range(lncrna_correlation_dfs[[lncrna]]$pearson_cor)*1.1, expand = c(0.05, 0),
                             breaks=seq(-1, 1, by=0.1)) +
          scale_y_continuous(limits=range(lncrna_correlation_dfs[[lncrna]]$spearman_cor)*1.1, expand = c(0.05, 0),
                             breaks=seq(-1, 1, by=0.1)) +
          geom_hline(yintercept=spearman_thresh, linetype=3) +
          geom_vline(xintercept=pearson_thresh, linetype=3) +
          geom_hline(yintercept=-spearman_thresh, linetype=3) +
          geom_vline(xintercept=-pearson_thresh, linetype=3) +
          xlab("Pearson correlation") + ylab("Spearman correlation") +
          ggtitle(paste("Correlation values of GTEx genes with", lncrna)) +
          theme(legend.position="none", axis.text.x = element_text(size=20),
                axis.text.y = element_text(size=20), title=element_text(size=20),
                plot.title = element_text(hjust = 0.5)))
    dev.off()
}

if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', lncrna_out, '/', lncrna_out, '_partial_correlation_scatterplot'))
    print(ggplot(lncrna_correlation_dfs[[lncrna]], aes(x=pearson_partial_cor, y=spearman_partial_cor)) +
          geom_point(aes(color=mean_partial_cor)) + 
          scale_colour_gradient(low=heatmap_col_lims[1], high=heatmap_col_lims[2],
                                guide="colorbar", limits=range(lncrna_correlation_dfs[[lncrna]]$mean_partial_cor)) +
          theme_bw() +
          scale_x_continuous(limits=range(lncrna_correlation_dfs[[lncrna]]$pearson_partial_cor), expand = c(0.05, 0),
                             breaks=seq(-1, 1, by=0.1)) +
          scale_y_continuous(limits=range(lncrna_correlation_dfs[[lncrna]]$spearman_partial_cor), expand = c(0.05, 0),
                             breaks=seq(-1, 1, by=0.1)) +
          geom_hline(yintercept=spearman_thresh, linetype=3) +
          geom_vline(xintercept=pearson_thresh, linetype=3) +
          geom_hline(yintercept=-spearman_thresh, linetype=3) +
          geom_vline(xintercept=-pearson_thresh, linetype=3) +          
          xlab("Pearson partial correlation") + ylab("Spearman partial correlation") +
          ggtitle(paste("Partial correlation values of all genes with", lncrna, "\nAdjusted for tissues")) +
          theme(legend.position="none", axis.text.x = element_text(size=20),
                axis.text.y = element_text(size=20), title=element_text(size=20)))
    dev.off()
}

    ## now make histograms for each type of correlation value
    hist_binwidth <- 0.01

if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', lncrna_out, '/', lncrna_out, '_pearson_cor_histogram'))
    print(ggplot(lncrna_correlation_dfs[[lncrna]], aes(x=pearson_cor, colour=pearson_cor)) +
          geom_histogram(colour="black", fill="lightblue", binwidth=hist_binwidth) +
          scale_y_continuous(trans="log1p", breaks=c(1, 10, 100, 500, 1000, 2000, 4000, 6000)) + 
          scale_x_continuous(breaks=seq(-1, 1, by=0.1)) + 
          theme_bw() +
          geom_vline(xintercept=pearson_thresh, linetype=3) +
          geom_vline(xintercept=-pearson_thresh, linetype=3) +          
          xlab("Pearson correlation") + ylab("Number of genes") + 
          ggtitle(paste("Histogram of Pearson correlation of all genes with", lncrna)) +
          theme(legend.position="none", axis.text.x = element_text(size=20),
                axis.text.y = element_text(size=20), title=element_text(size=20)))
    dev.off()
}

if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', lncrna_out, '/', lncrna_out, '_pearson_partial_cor_histogram'))
    print(ggplot(lncrna_correlation_dfs[[lncrna]], aes(x=pearson_partial_cor, colour=pearson_partial_cor)) +
          geom_histogram(colour="black", fill="lightblue", binwidth=hist_binwidth) +
          scale_y_continuous(trans="log1p", breaks=c(1, 10, 100, 500, 1000, 2000, 4000, 6000)) + 
          scale_x_continuous(breaks=seq(-1, 1, by=0.1)) + 
          theme_bw() +
          geom_vline(xintercept=pearson_thresh, linetype=3) +
          geom_vline(xintercept=-pearson_thresh, linetype=3) +                    
          xlab("Pearson partial correlation") + ylab("Number of genes") + 
          ggtitle(paste("Histogram of Pearson partial correlation of all genes with", lncrna, "\nAdjusted for tissue")) +
          theme(legend.position="none", axis.text.x = element_text(size=20),
                axis.text.y = element_text(size=20), title=element_text(size=20)))
    dev.off()
}

if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', lncrna_out, '/', lncrna_out, '_spearman_cor_histogram'))
    print(ggplot(lncrna_correlation_dfs[[lncrna]], aes(x=spearman_cor, colour=spearman_cor)) +
          geom_histogram(colour="black", fill="lightblue", binwidth=hist_binwidth) +
          scale_y_continuous(trans="log1p", breaks=c(1, 10, 100, 500, 1000, 2000, 4000, 6000)) + 
          scale_x_continuous(breaks=seq(-1, 1, by=0.1)) + 
          theme_bw() +
          geom_vline(xintercept=spearman_thresh, linetype=3) +
          geom_vline(xintercept=-spearman_thresh, linetype=3) +                    
          xlab("Spearman correlation") + ylab("Number of genes") + 
          ggtitle(paste("Histogram of Spearman correlation of all genes with", lncrna)) +
          theme(legend.position="none", axis.text.x = element_text(size=20),
                axis.text.y = element_text(size=20), title=element_text(size=19)))
    dev.off()
}

if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', lncrna_out, '/', lncrna_out, '_spearman_partial_cor_histogram'))
    print(ggplot(lncrna_correlation_dfs[[lncrna]], aes(x=spearman_partial_cor, colour=spearman_partial_cor)) +
          geom_histogram(colour="black", fill="lightblue", binwidth=hist_binwidth) +
          scale_y_continuous(trans="log1p", breaks=c(1, 10, 100, 500, 1000, 2000, 4000, 6000)) + 
          scale_x_continuous(breaks=seq(-1, 1, by=0.1)) + 
          theme_bw() +
          geom_vline(xintercept=spearman_thresh, linetype=3) +
          geom_vline(xintercept=-spearman_thresh, linetype=3) +                    
          xlab("Spearman partial correlation") + ylab("Number of genes") + 
          ggtitle(paste("Histogram of Spearman partial correlation of all genes with", lncrna, "\nAdjusted for tissue")) +
          theme(legend.position="none", axis.text.x = element_text(size=20),
                axis.text.y = element_text(size=20), title=element_text(size=19)))
    dev.off()
}

    this_expression_df <- data.frame(lncrna_expression_vectors[[lncrna]])

    ## get the subjects as their own column
    this_expression_df$subject <- rownames(this_expression_df)
    rownames(this_expression_df) <- NULL
    this_expression_df <- this_expression_df[this_expression_df$subject %in% expression_samples,]
    colnames(this_expression_df)[1] <- "lncrna_expression"
    ## now add tissue categorization to this
    this_expression_df$tissue_category <- sample_info_df$inferno_class[match(this_expression_df$subject, gsub("-", ".", sample_info_df$SAMPID))]

if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', lncrna_out, '/', lncrna_out, '_gtex_expression_plot'))
    print(ggplot(this_expression_df, aes(x=tissue_category, y=lncrna_expression, fill=tissue_category)) +
          geom_boxplot() + theme_bw() + xlab("Tissue category") + ylab(paste(lncrna, "RPKM expression")) +
          ggtitle(paste(lncrna, "expression across GTEx samples")) +
          cat_col_scale + 
          theme(legend.position="none", axis.text.x = element_text(size=25, angle=45, hjust=1),
                axis.text.y = element_text(size=25), title=element_text(size=20),
                plot.title = element_text(hjust = 0.5)))
    dev.off()
}
    
}

cat(nrow(all_lncrna_targets), "total genes met the", pearson_thresh, "Pearson and", spearman_thresh, "Spearman correlation thresholds, representing", length(unique(all_lncrna_targets$target_gene)), "unique genes and", length(unique(all_lncrna_targets$lncRNA)), "unique lncRNAs across", length(unique(unlist(strsplit(as.character(all_lncrna_targets$tissues), ";")))), "GTEx tissues and", length(unique(unlist(strsplit(as.character(all_lncrna_targets$classes), ";")))), "tissue classes\n")
cat(nrow(all_lncrna_targets), "total genes met the", pearson_thresh, "Pearson and", spearman_thresh, "Spearman correlation thresholds, representing", length(unique(all_lncrna_targets$target_gene)), "unique genes and", length(unique(all_lncrna_targets$lncRNA)), "unique lncRNAs across", length(unique(unlist(strsplit(as.character(all_lncrna_targets$tissues), ";")))), "GTEx tissues and", length(unique(unlist(strsplit(as.character(all_lncrna_targets$classes), ";")))), "tissue classes\n", file=summary_file, append=T)

## now write the full target file
write.table(all_lncrna_targets, paste0(outdir, '/tables/all_lncRNA_targets_', pearson_thresh, '_pearson_', spearman_thresh, '_spearman_correlation_threshold.txt'), quote=F, sep="\t", row.names=F, col.names=T)
## also write all the target genes together, for pathway analysis
write.table(sort(unique(all_lncrna_targets$target_gene)), paste0(outdir, '/tables/all_lncRNA_genes_', pearson_thresh, '_pearson_', spearman_thresh, '_spearman_correlation_threshold.txt'), quote=F, sep="\t", row.names=F, col.names=F)
## save an Rdata file of the list of correlation DFs
if(LNCRNA_FULL_TABLES == "on") save(lncrna_correlation_dfs, file=paste0(outdir, '/full_correlation_tables/full_lncRNA_correlation_df_list.Rdata'))

## now do the same analysis for the tissue-specific data
tissue_spec_lncrna_targets <- data.frame(stringsAsFactors = FALSE)

## note that this should be the same set of lncRNAs as the loop above, but we deal with the tissue-specific data separately
for(lncrna in names(tissue_spec_lncrna_correlation_dfs)) {
    cat("Analyzing", lncrna, "tissue class-specific correlation patterns\n")    
    cat("Analyzing", lncrna, "tissue class-specific correlation patterns\n", file=summary_file, append=T)    

    ## add mean correlation values
    tissue_spec_lncrna_correlation_dfs[[lncrna]]$mean_cor <- rowMeans(tissue_spec_lncrna_correlation_dfs[[lncrna]][,c("pearson_cor", "spearman_cor")])
    ## sort by that
    tissue_spec_lncrna_correlation_dfs[[lncrna]] <- tissue_spec_lncrna_correlation_dfs[[lncrna]][order(abs(tissue_spec_lncrna_correlation_dfs[[lncrna]]$mean_cor), decreasing=T),]

    ## correct the p-values (across all tissues!)
    tissue_spec_lncrna_correlation_dfs[[lncrna]]$pearson_padj <- p.adjust(tissue_spec_lncrna_correlation_dfs[[lncrna]]$pearson_pval, method="bonferroni")
    tissue_spec_lncrna_correlation_dfs[[lncrna]]$spearman_padj <- p.adjust(tissue_spec_lncrna_correlation_dfs[[lncrna]]$spearman_pval, method="bonferroni")

    ## write out the table with full correlations, for posterity
    write_full_table(tissue_spec_lncrna_correlation_dfs[[lncrna]], 
                paste0(outdir, '/full_correlation_tables/', lncrna, '_tissue_specific_correlations.txt'),
                quote=F, sep="\t", row.names=F, col.names=T)

    ## remove all the entries for the lncRNA itself
    tissue_spec_lncrna_correlation_dfs[[lncrna]] <- tissue_spec_lncrna_correlation_dfs[[lncrna]][tissue_spec_lncrna_correlation_dfs[[lncrna]]$gene!=lncrna,]
    
    ## also write out all the genes meeting a 0.5 correlation threshold    
    corr_thresh_vec <- abs(tissue_spec_lncrna_correlation_dfs[[lncrna]]$pearson_cor) > pearson_thresh & abs(tissue_spec_lncrna_correlation_dfs[[lncrna]]$spearman_cor) > spearman_thresh
    ## get the unique tissue categories with correlations
    correlated_tiss_cats <- unique(tissue_spec_lncrna_correlation_dfs[[lncrna]]$tissue_class[corr_thresh_vec])
    
    cat(sum(corr_thresh_vec), 'genes met a', pearson_thresh, 'Pearson and', spearman_thresh, 'Spearman tissue-specific correlation threshold using', num_PCs, 'principal components across', length(correlated_tiss_cats), 'tissue categories\n')
    cat(sum(corr_thresh_vec), 'genes met a', pearson_thresh, 'Pearson and', spearman_thresh, 'Spearman tissue-specific correlation threshold using', num_PCs, 'principal components across', length(correlated_tiss_cats), 'tissue categories\n', file=summary_file, append=T)

    lncrna_out <- gsub("/", "_", lncrna, fixed=T)
    
    if(sum(corr_thresh_vec) > 0) {
        ## write out the full list of tissue specific correlated genes
        write.table(tissue_spec_lncrna_correlation_dfs[[lncrna]][corr_thresh_vec,],
                    paste0(outdir, '/tables/', lncrna, '_tissue_specific_correlated_genes_over_', pearson_thresh, '_pearson_', spearman_thresh, '_spearman.txt'),
                    quote=F, sep="\t", row.names=F, col.names=T)

        ## save this in the tissue-specific summary DF
        ## for ease, just report the tissue classes that have correlated signals (we know that
        ## the lncRNA was colocalized in this class)
        tissue_spec_lncrna_targets <- rbind(tissue_spec_lncrna_targets,
                                          data.frame(
                                              lncRNA = lncrna,
                                              tissue_spec_lncrna_correlation_dfs[[lncrna]][corr_thresh_vec,], stringsAsFactors = F))
        
        ## also write out the tissue-specific gene lists
        dir.create(paste0(outdir, '/tables/', lncrna_out, '_tiss_specific/'), F, T)
        for(tissue in correlated_tiss_cats) {
            tiss_vec <- tissue_spec_lncrna_correlation_dfs[[lncrna]]$tissue_class==tissue
            write.table(tissue_spec_lncrna_correlation_dfs[[lncrna]][corr_thresh_vec & tiss_vec,],
                        paste0(outdir, '/tables/', lncrna_out, '_tiss_specific/', lncrna_out, '_', tissue, '_correlated_genes_over_', pearson_thresh, '_pearson_', spearman_thresh, '_spearman.txt'),
                        quote=F, sep="\t", row.names=F, col.names=T)
        }

        dir.create(paste0(outdir, '/plots/', lncrna_out), F, T)

        ## make a tissue-specific correlation scatterplot
        ## because there tend to be so many points, use facets across tissue classes        
if(MAKE_PLOTS){
        make_graphic(paste0(outdir, '/plots/', lncrna_out, '/', lncrna_out, '_tissue_specific_correlation_scatterplot'), width_ratio=2, height_ratio=2)
        print(ggplot(tissue_spec_lncrna_correlation_dfs[[lncrna]],
                     aes(x=pearson_cor, y=spearman_cor)) +
              stat_binhex(bins=50) +
              theme_bw() +
              scale_x_continuous(limits=c(-1, 1), expand = c(0.05, 0),
                                 breaks=seq(-1, 1, by=0.2)) +
              scale_y_continuous(limits=c(-1, 1), expand = c(0.05, 0),
                                 breaks=seq(-1, 1, by=0.2)) +
              facet_wrap(~ tissue_class) + 
              geom_hline(yintercept=spearman_thresh, linetype=3) +
              geom_vline(xintercept=pearson_thresh, linetype=3) +
              geom_hline(yintercept=-spearman_thresh, linetype=3) +
              geom_vline(xintercept=-pearson_thresh, linetype=3) +
              xlab("Pearson correlation") + ylab("Spearman correlation") +
              ggtitle(paste("Tissue-specific correlation values of GTEx genes with", lncrna)) +
              theme(legend.position="bottom",
                    text = element_text(size=20),
                    axis.text.x = element_text(angle=45, hjust=1),
                    legend.key.width=unit(0.10, 'npc'),
                    plot.title = element_text(hjust = 0.5)))
        dev.off()
}

        ## make density plots for the tissue-specific correlations
if(MAKE_PLOTS){
        make_graphic(paste0(outdir, '/plots/', lncrna_out, '/', lncrna_out, '_tissue_specific_pearson_density'))
        print(ggplot(tissue_spec_lncrna_correlation_dfs[[lncrna]],
                     aes(x=pearson_cor, fill=tissue_class)) +
              geom_density(alpha=0.5) + 
              theme_bw() +
              scale_x_continuous(limits=c(-1, 1), expand = c(0.05, 0),
                                 breaks=seq(-1, 1, by=0.1)) +
              cat_col_scale + 
              geom_vline(xintercept=pearson_thresh, linetype=3) +
              geom_vline(xintercept=-pearson_thresh, linetype=3) +
              xlab("Pearson correlation") + ylab("Density") +
              ggtitle(paste("Tissue-specific Pearson correlation density of GTEx genes with", lncrna)) +
              theme(legend.position="bottom",
                    axis.text.x = element_text(size=20, angle=45, hjust=1),
                    axis.text.y = element_text(size=20), title=element_text(size=20),
                    plot.title = element_text(hjust = 0.5)))
        dev.off()
}

        ## make density plots for the tissue-specific correlations
if(MAKE_PLOTS){
        make_graphic(paste0(outdir, '/plots/', lncrna_out, '/', lncrna_out, '_tissue_specific_spearman_density'))
        print(ggplot(tissue_spec_lncrna_correlation_dfs[[lncrna]],
                     aes(x=spearman_cor, fill=tissue_class)) +
              geom_density(alpha=0.5) + 
              theme_bw() +
              scale_x_continuous(limits=c(-1, 1), expand = c(0.05, 0),
                                 breaks=seq(-1, 1, by=0.1)) +
              cat_col_scale + 
              geom_vline(xintercept=spearman_thresh, linetype=3) +
              geom_vline(xintercept=-spearman_thresh, linetype=3) +
              xlab("Pearson correlation") + ylab("Density") +
              ggtitle(paste("Tissue-specific Spearman correlation density of GTEx genes with", lncrna)) +
              theme(legend.position="bottom",
                    axis.text.x = element_text(size=20, angle=45, hjust=1),
                    axis.text.y = element_text(size=20), title=element_text(size=20),
                    plot.title = element_text(hjust = 0.5)))
        dev.off()        
}
        
    }
    
}

cat(nrow(tissue_spec_lncrna_targets), "tissue-specific lncRNA correlations met the", pearson_thresh, "Pearson and", spearman_thresh, "Spearman correlation thresholds, representing", length(unique(tissue_spec_lncrna_targets$gene)), "unique target genes and", length(unique(tissue_spec_lncrna_targets$lncRNA)), "unique lncRNAs across", length(unique(tissue_spec_lncrna_targets$tissue_class)), "tissue categories\n")
cat(nrow(tissue_spec_lncrna_targets), "tissue-specific lncRNA correlations met the", pearson_thresh, "Pearson and", spearman_thresh, "Spearman correlation thresholds, representing", length(unique(tissue_spec_lncrna_targets$gene)), "unique target genes and", length(unique(tissue_spec_lncrna_targets$lncRNA)), "unique lncRNAs across", length(unique(tissue_spec_lncrna_targets$tissue_class)), "tissue categories\n", file=summary_file, append=T)

## write out the full tissue class-speciifc target file
if(nrow(tissue_spec_lncrna_targets) > 0) {
    write.table(tissue_spec_lncrna_targets, paste0(outdir, '/tables/tissue_class_specific_lncRNA_targets_', pearson_thresh, '_pearson_', spearman_thresh, '_spearman_correlation_threshold.txt'), quote=F, sep="\t", row.names=F, col.names=T)
    if(LNCRNA_FULL_TABLES == "on") save(tissue_spec_lncrna_correlation_dfs, file=paste0(outdir, '/full_correlation_tables/tissue_class_spec_lncRNA_correlation_df_list.Rdata'))

    ## also write out class-specific gene lists for ease of pathway analysis
    ## note that we know that the lncRNAs and target genes match up in terms of classes here
    dir.create(paste0(outdir, '/tables/class_specific_gene_lists/'), F, T)
    for(gtex_class in unique(tissue_spec_lncrna_targets$tissue_class)) {
        write.table(sort(unique(tissue_spec_lncrna_targets$gene[tissue_spec_lncrna_targets$tissue_class==gtex_class])), paste0(outdir, '/tables/class_specific_gene_lists/', gtex_class, '_lncRNA_genes_', pearson_thresh, '_pearson_', spearman_thresh, '_spearman__correlation_threshold.txt'), quote=F, sep="\t", row.names=F, col.names=F)
    }
}

## -----------------------------------------------------------------------------
## 6. Summarize correlation patterns across all lncRNAs and tissues
## -----------------------------------------------------------------------------
if(nrow(all_lncrna_targets) > 0) {
## make this a factor so that we have counts for all lncRNAs
all_lncrna_targets$lncRNA <- factor(all_lncrna_targets$lncRNA, levels=names(lncrna_correlation_dfs))

## count number of targets per lncRNA:
lncrna_target_counts <- ddply(all_lncrna_targets, .(lncRNA), summarize, num_targets=length(unique(target_gene)), .drop=FALSE)

## plot the histogram of number of targets per lncRNA
if(max(lncrna_target_counts$num_targets) > 100) {
    scale_amt <- 50
} else {
    scale_amt <- 10
}

max_y_count <- max(count(lncrna_target_counts$num_targets)$freq)

if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_all_lncRNA_target_num_histogram'))
print(ggplot(lncrna_target_counts, aes(x=num_targets)) + 
      geom_histogram(binwidth=1) +
      scale_x_continuous(breaks=seq(0, round_any(max(lncrna_target_counts$num_targets), accuracy=scale_amt, f=ceiling), by=scale_amt)) +
      scale_y_continuous(breaks=seq(0, max_y_count, by=1)) + 
      ggtitle("Histogram of number of gene targets per lncRNA") + 
      theme_bw() + xlab("Number of unique target gene(s) per lncRNA") +
      ylab("Number of lncRNAs") + 
      theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
            axis.text.y = element_text(size=15), 
            title=element_text(size=25),
            plot.title=element_text(hjust=0.5)))
dev.off()
}

## count number of lncRNAs per gene target (i.e. how many lncRNAs target a given gene)
target_lncrna_counts <- ddply(all_lncrna_targets, .(target_gene), summarize, num_lncrnas=length(unique(lncRNA)))

## plot the histogram of number of lncRNAs per target gene
max_y_count <- max(count(target_lncrna_counts$num_lncrnas)$freq)
if(max_y_count > 1000) {
    y_scale_amt <- 500
} else {
    y_scale_amt <- 100
}

if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_all_target_lncRNA_num_histogram'))
print(ggplot(target_lncrna_counts, aes(x=num_lncrnas)) + 
      geom_histogram(binwidth=1) + 
      scale_x_continuous(breaks=seq(0, max(target_lncrna_counts$num_lncrnas), by=1)) +
      scale_y_continuous(breaks=seq(0, max_y_count, by=y_scale_amt)) + 
      ggtitle("Histogram of number of lncRNAs per gene") + 
      theme_bw() + xlab("Number of unique lncRNAs targeting gene") +
      ylab("Number of target genes") + 
      theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
            axis.text.y = element_text(size=15), 
            title=element_text(size=25),
            plot.title=element_text(hjust=0.5)))
dev.off()
}

## make a histogram of the pearson correlation values across all targets
if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_all_target_pearson_histogram'))
print(ggplot(all_lncrna_targets, aes(x=pearson_cor)) + 
      geom_histogram(binwidth=0.01) + 
      ggtitle("Histogram of lncRNA-mRNA Pearson correlations") + 
      theme_bw() + xlab("lncRNA - mRNA expression Pearson correlation") +
      ylab("Number of lncRNA - target gene pairs") + 
      theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=20),
            axis.text.y = element_text(size=20), 
            title=element_text(size=25),
            plot.title=element_text(hjust=0.5)))
dev.off()
}

## make a histogram of the spearman correlation values across all targets
if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_all_target_spearman_histogram'))
print(ggplot(all_lncrna_targets, aes(x=spearman_cor)) + 
      geom_histogram(binwidth=0.01) + 
      ggtitle("Histogram of lncRNA-mRNA Spearman correlations") + 
      theme_bw() + xlab("lncRNA - mRNA expression Spearman correlation") +
      ylab("Number of lncRNA - target gene pairs") + 
      theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=20),
            axis.text.y = element_text(size=20), 
            title=element_text(size=25),
            plot.title=element_text(hjust=0.5)))
dev.off()
}

## make a combined density plot for this
if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_all_target_pearson_and_spearman_dist'))
print(ggplot(melt(all_lncrna_targets, id.vars=c("lncRNA", "target_gene"), measure.vars=c("pearson_cor", "spearman_cor"), variable.name="cor"),
             aes(x=value, fill=cor)) +
      geom_density(alpha=0.5) + scale_fill_hue(h=c(270, 360)) + 
      ggtitle("Spearman and Pearson correlation distributions") + 
      theme_bw() + xlab("Correlation value") +
      ylab("Density") + 
      guides(fill=guide_legend(title="Type of correlation")) + 
      theme(legend.position="bottom", axis.text.x=element_text(angle=60, hjust=1, size=15),
            axis.text.y = element_text(size=20), legend.text = element_text(size=20), 
            title=element_text(size=25),
            plot.title=element_text(hjust=0.5)))
dev.off()
}

## plot distributions of correlation values split by lncRNA
if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_all_target_pearson_dist_per_lncRNA'))
print(ggplot(all_lncrna_targets, aes(x=lncRNA, y=pearson_cor, fill=lncRNA)) +
      geom_boxplot() + scale_fill_hue(h=c(270, 360)) + 
      ggtitle("Pearson correlation distributions per lncRNA") + 
      theme_bw() + xlab("lncRNA") +
      ylab("Pearson correlations of lncRNA - target gene pairs") + 
      theme(legend.position="none", axis.text.x=element_text(angle=60, hjust=1, size=15),
            axis.text.y = element_text(size=20), 
            title=element_text(size=25),
            plot.title=element_text(hjust=0.5)))
dev.off()
}

if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_all_target_spearman_dist_per_lncRNA'))
print(ggplot(all_lncrna_targets, aes(x=lncRNA, y=spearman_cor, fill=lncRNA)) +
      geom_boxplot() + scale_fill_hue(h=c(270, 360)) + 
      ggtitle("Spearman correlation distributions per lncRNA") + 
      theme_bw() + xlab("lncRNA") +
      ylab("Spearman correlations of lncRNA - target gene pairs") + 
      theme(legend.position="none", axis.text.x=element_text(angle=60, hjust=1, size=15),
            axis.text.y = element_text(size=20), 
            title=element_text(size=25),
            plot.title=element_text(hjust=0.5)))
dev.off()
}

## make a boxplot with combined distributions
melted_lncrna_targets <- melt(all_lncrna_targets, measure.vars=c("pearson_cor", "spearman_cor"), variable="cor_type")
melted_lncrna_targets$lncRNA <- factor(melted_lncrna_targets$lncRNA, levels=sort(unique(as.character(melted_lncrna_targets$lncRNA))), ordered=T)

if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_all_target_spearman_and_pearson_dist_per_lncRNA'), width_ratio = 2.0)
print(ggplot(melted_lncrna_targets, aes(x=lncRNA, y=value, fill=cor_type)) +
      geom_boxplot() + 
      scale_fill_manual(values=c("#FF6C91", "#9F8CFF"), labels=c("Pearson", "Spearman"),
                        name="Type of correlation") + 
      ## ggtitle("Spearman and Pearson correlation distributions per lncRNA") + 
      theme_bw() + xlab("lncRNA") +
      ylab("Correlation values") + 
      theme(legend.position="bottom", axis.text.x=element_text(angle=60, hjust=1, size=18),
            axis.text.y = element_text(size=25), 
            title=element_text(size=25),
            legend.text=element_text(size=25),
            plot.title=element_text(hjust=0.5)))
dev.off()
}

## finally, make a big scatterplot of the correlations
if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_all_target_correlation_scatterplot'),
             height_ratio = 1.5)
print(ggplot(all_lncrna_targets, aes(x=pearson_cor, y=spearman_cor, fill=lncRNA)) +
      geom_point(aes(color=lncRNA), alpha=0.5, shape=5) + scale_color_hue(h=c(0, 360)) + 
      theme_bw() +
      ## geom_hline(yintercept=spearman_thresh, linetype=3) +
      ## geom_vline(xintercept=pearson_thresh, linetype=3) +
      ## geom_hline(yintercept=-spearman_thresh, linetype=3) +
      ## geom_vline(xintercept=-pearson_thresh, linetype=3) +
      xlab("Pearson correlation") + ylab("Spearman correlation") +
      ggtitle("Correlation values of top lncRNA - mRNA pairs") +
      theme(legend.position="bottom", axis.text.x = element_text(size=20),
            axis.text.y = element_text(size=20), title=element_text(size=20),
            plot.title = element_text(hjust = 0.5), legend.text = element_text(size=15)))
dev.off()
}

## make this scatterplot without splitting by lncRNA
if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_all_target_correlation_scatterplot_across_lncRNAs')## , width_ratio = 2.0, height_ratio = 2.0
             )
print(ggplot(all_lncrna_targets, aes(x=pearson_cor, y=spearman_cor)) +
      stat_binhex(bins=50) + 
#      geom_point(aes(color=lncRNA), alpha=0.5, shape=5) + scale_color_hue(h=c(0, 360)) + 
      theme_bw() +
      ## geom_hline(yintercept=spearman_thresh, linetype=3) +
      ## geom_vline(xintercept=pearson_thresh, linetype=3) +
      ## geom_hline(yintercept=-spearman_thresh, linetype=3) +
      ## geom_vline(xintercept=-pearson_thresh, linetype=3) +
      xlab("Pearson correlation") + ylab("Spearman correlation") +
      ggtitle("Correlation values of top lncRNA - mRNA pairs") +
      theme(legend.position="bottom", axis.text.x = element_text(size=20),
            legend.key.width=unit(3,"cm"),
            axis.text.y = element_text(size=20), title=element_text(size=20),
            plot.title = element_text(hjust = 0.5), legend.text = element_text(size=15)))
dev.off()
}
}

## -----------------------------------------------------------------------------
## 7. Summarize correlation patterns for class-specific correlation analysis
## -----------------------------------------------------------------------------
if(nrow(tissue_spec_lncrna_targets) > 0) {
tissue_spec_lncrna_targets$lncRNA <- factor(tissue_spec_lncrna_targets$lncRNA, levels=names(tissue_spec_lncrna_correlation_dfs))

## look at correlation patterns by lncRNA
melted_class_lncrna_targets <- melt(tissue_spec_lncrna_targets, measure.vars=c("pearson_cor", "spearman_cor"), variable="cor_type")
melted_class_lncrna_targets$lncRNA <- factor(melted_class_lncrna_targets$lncRNA, levels=sort(unique(as.character(melted_class_lncrna_targets$lncRNA))), ordered=T)

if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_class_specific_target_spearman_and_pearson_dist_per_lncRNA'), width_ratio = 2.0)
print(ggplot(melted_class_lncrna_targets, aes(x=lncRNA, y=value, fill=cor_type)) +
      geom_boxplot() + 
      scale_fill_manual(values=c("#FF6C91", "#9F8CFF"), labels=c("Pearson", "Spearman"),
                        name="Type of correlation") + 
      ## ggtitle("Spearman and Pearson correlation distributions per lncRNA") + 
      theme_bw() + xlab("lncRNA") +
      ylab("Tissue class-specific Correlation values") + 
      theme(legend.position="bottom", axis.text.x=element_text(angle=60, hjust=1, size=18),
            axis.text.y = element_text(size=25), 
            title=element_text(size=25),
            legend.text=element_text(size=25),
            plot.title=element_text(hjust=0.5)))
dev.off()
}

## look at correlation patterns by tissue
if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_class_specific_target_spearman_and_pearson_dist_per_tiss'), width_ratio = 2.0)
print(ggplot(melted_class_lncrna_targets, aes(x=tissue_class, y=value, fill=cor_type)) +
      geom_boxplot() + 
      scale_fill_manual(values=c("#FF6C91", "#9F8CFF"), labels=c("Pearson", "Spearman"),
                        name="Type of correlation") + 
      ## ggtitle("Spearman and Pearson correlation distributions per lncRNA") + 
      theme_bw() + xlab("Tissue category") +
      ylab("Tissue class-specific Correlation values") + 
      theme(legend.position="bottom", axis.text.x=element_text(angle=60, hjust=1, size=18),
            axis.text.y = element_text(size=25), 
            title=element_text(size=25),
            legend.text=element_text(size=25),
            plot.title=element_text(hjust=0.5)))
dev.off()
}

## make a summary scatterplot across tissues
## make two, one for positive and one for negative
pos_corr <- tissue_spec_lncrna_targets$pearson_cor > 0 & tissue_spec_lncrna_targets$spearman_cor > 0
if(any(pos_corr)) {
if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', outprefix, '_tissue_specific_target_positive_correlation_scatterplot'),
                 height_ratio = 1.5, width_ratio = 1.5)
    print(ggplot(tissue_spec_lncrna_targets[pos_corr,], aes(x=pearson_cor, y=spearman_cor)) +
          geom_point(aes(color=tissue_class), alpha=0.8, shape=5) +
          scale_color_manual(name="Tissue Category", values=category_colors) + 
          theme_bw() +
          geom_hline(yintercept=spearman_thresh, linetype=3) +
          geom_vline(xintercept=pearson_thresh, linetype=3) +
          xlab("Pearson correlation") + ylab("Spearman correlation") +
          ggtitle("Tissue class-specific (positive) correlation values of top lncRNA - mRNA pairs") +
          theme(legend.position="bottom", axis.text.x = element_text(size=20),
                axis.text.y = element_text(size=20), title=element_text(size=20),
                plot.title = element_text(hjust = 0.5),
                legend.text = element_text(size=20)))
    dev.off()
}
}

if(any(!pos_corr)) {
if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', outprefix, '_tissue_specific_target_negative_correlation_scatterplot'),
                 height_ratio = 1.5, width_ratio = 1.5)
    print(ggplot(tissue_spec_lncrna_targets[!pos_corr,], aes(x=pearson_cor, y=spearman_cor)) +
          geom_point(aes(color=tissue_class), alpha=0.8, shape=5) +
          scale_color_manual(name="Tissue Category", values=category_colors) +          
          theme_bw() +
          geom_hline(yintercept=-spearman_thresh, linetype=3) +
          geom_vline(xintercept=-pearson_thresh, linetype=3) +
          xlab("Pearson correlation") + ylab("Spearman correlation") +
          ggtitle("Tissue class-specific (negative) correlation values of top lncRNA - mRNA pairs") +
          theme(legend.position="bottom", axis.text.x = element_text(size=20),
                axis.text.y = element_text(size=20), title=element_text(size=20),
                plot.title = element_text(hjust = 0.5),
                legend.text = element_text(size=20)))    
    dev.off()
}
}
}

}
