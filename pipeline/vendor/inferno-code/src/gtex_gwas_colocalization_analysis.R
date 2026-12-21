## gtex_gwas_colocalization_analysis.R
## alex amlie-wolf 04/20/17
## using the coloc package to check for colocalization between any given GWAS and GTEx eQTL signals
## this script requires a lot of memory for parsing the full GTEx eQTL data in step 4 (even
## though i use system calls, it still has to read stuff into memory) step 4 takes a really
## long time to run, while steps 5 and 6 are meant to be run (separately) after that
## it also runs in around 3 days, typically..

library(coloc)
library(ggplot2)
library(reshape2)
library(plyr)
library(data.table)
sessionInfo()

## -----------------------------------------------------------------------------
## 0. Table of Contents
## -----------------------------------------------------------------------------
## 0. Table of Contents
## 1. Function Definitions
## 2. Read in data, set data directories
## 3. Run COLOC analysis across all top GWAS loci and GTEx data
## 4. High-level analysis of GTEx COLOC results with top GWAS hits
## 5. Compare GTEx COLOC hits with top GWAS enhancer overlaps and eQTL effect direction
## 6. Compare GTEx COLOC hits with motif disruptions
## 7. Compare GTEx COLOC hits with direct eQTL overlaps

## -----------------------------------------------------------------------------
## 1. Function Definitions
## -----------------------------------------------------------------------------

## a convenience function from INFERNO to check if a parameter is in the reference vector. only
## returns true if the parameter is not set to None or False (from Python), i.e. the only time
## we want a true return value is if the parameter is set for real
check_param <- function(param_vec, param) {
    ret_val <- FALSE
    if (param %in% names(param_vec)) {
        if(param_vec[[param]] != "None" & param_vec[[param]] != "False") {
            ret_val <- TRUE
        }
    }
    ret_val
}

## -----------------------------------------------------------------------------
## 2. Read in data, set data directories
## -----------------------------------------------------------------------------
## set a variable for printing messages or not
PRINT_MSGS <- FALSE

## read in parameters:
args <- commandArgs(trailingOnly=TRUE)
cat(args, '\n')   
cat(length(args), '\n')

if (length(args)==21) {
    ## the main output directory
    outdir <- args[1]
    ## set up the INFERNO directory for enhancer, motif, and direct eQTL overlaps
    inferno_param_f <- args[2]
    ## define the P(H_4) threshold for finding the strongest hits
    coloc_h4_thresh <- as.numeric(args[3])
    ## also get the probability threshold for ABF expansion
    coloc_abf_thresh <- as.numeric(args[4])
    ## get the top GWAS SNPs (this is the file after LD pruning, to make sure the number of tag
    ## regions are consistent across analysis scripts)
    top_snpf <- args[5]
    ## the file containing summary statistics
    gwas_summary_file <- args[6]
    ## the GTEx directory containing the full eQTL statistics for each tissue
    ## this MUST be sorted by position and split into individual files per chromosome
    ## (gtex_download_and_sort_full_v6p_data.sh)
    gtex_dir <- args[7]
    ## sample sizes file for GTEx (csv)
    gtex_sample_sizef <- args[8]
    ## the GTEx tissue class file for INFERNO
    gtex_class_file <- args[9]
    ## define the file that is used to match GTEx IDs with rsIDs
    gtex_rsid_match <- args[10]
    ## reference for gene names
    hg19_ensembl_ref_file <- args[11]
    ## define the relevant tissue classes. must be a list with no spaces e.g. "("Blood","Brain")"
    ## i try to make this flexible to different types of quotes
    relevant_classes <- strsplit(gsub("\'|\"", "", args[12]), ",")[[1]]
    rsid_col <- as.numeric(args[13])
    pos_col <- as.numeric(args[14])
    pval_col <- as.numeric(args[15])
    chr_col <- as.numeric(args[16])
    allele1_col <- as.numeric(args[17])
    allele2_col <- as.numeric(args[18])
    maf_col <- as.numeric(args[19])
    ## check the case proportion, and the flag for if it's a quantitative trait
    if(args[20]=="QUANT" | args[20]=="NA") {
        QUANT_GWAS <- TRUE 
    } else {
        case_prop <- as.numeric(args[20])
        QUANT_GWAS <- FALSE
    }    
    sample_size <- as.numeric(args[21])
} else if (length(args)==22) {
    ## the main output directory
    outdir <- args[1]
    ## set up the INFERNO directory for enhancer, motif, and direct eQTL overlaps
    inferno_param_f <- args[2]
    ## define the P(H_4) threshold for finding the strongest hits
    coloc_h4_thresh <- as.numeric(args[3])
    ## also get the probability threshold for ABF expansion
    coloc_abf_thresh <- as.numeric(args[4])
    ## get the top GWAS SNPs (this is the file after LD pruning, to make sure the number of tag
    ## regions are consistent across analysis scripts)
    top_snpf <- args[5]
    ## the file containing summary statistics
    gwas_summary_file <- args[6]
    ## the GTEx directory containing the full eQTL statistics for each tissue
    ## this MUST be sorted by position and split into individual files per chromosome
    ## (gtex_download_and_sort_full_v6p_data.sh)
    gtex_dir <- args[7]
    ## sample sizes file for GTEx (csv)
    gtex_sample_sizef <- args[8]
    ## the GTEx tissue class file for INFERNO
    gtex_class_file <- args[9]
    ## define the file that is used to match GTEx IDs with rsIDs
    gtex_rsid_match <- args[10]
    ## reference for gene names
    hg19_ensembl_ref_file <- args[11]
    ## define the relevant tissue classes. must be a list with no spaces e.g. "("Blood","Brain")"
    ## i try to make this flexible to different types of quotes
    relevant_classes <- strsplit(gsub("\'|\"", "", args[12]), ",")[[1]]
    rsid_col <- as.numeric(args[13])
    pos_col <- as.numeric(args[14])
    pval_col <- as.numeric(args[15])
    chr_col <- as.numeric(args[16])
    allele1_col <- as.numeric(args[17])
    allele2_col <- as.numeric(args[18])
    maf_col <- as.numeric(args[19])
    ## check the case proportion, and the flag for if it's a quantitative trait
    if(args[20]=="QUANT") {
        QUANT_GWAS <- TRUE 
    } else {
        case_prop <- as.numeric(args[20])
        QUANT_GWAS <- FALSE
    }    
    sample_size <- as.numeric(args[21])
    ## for locuszoom analysis, set the path to the binary:
    locuszoom <- args[22]
    ## check that it isn't set to "NONE"
    if(locuszoom=="NONE") {
        ## if it is, delete this variable so it doesn't try to run
        ## this is just so that i can keep a bash log with tee
        rm(locuszoom)
    }
} else {
    ## TODO: fill in and make sure to mention that GTEx files MUST be sorted
    stop("Requires 21 or 22 arguments")    
}

dir.create(paste0(outdir, "/plots/"), F, T)
dir.create(paste0(outdir, "/tables/"), F, T)

## read in the parameters and make a named vector for reference
parameter_tab <- read.table(inferno_param_f, header=F, sep="\t", quote="", as.is=T, col.names=c("param", "value"))
param_ref <- parameter_tab$value
names(param_ref) <- parameter_tab$param
if(check_param(param_ref, 'skip_ld_expansion')) {
    r2_thresh <- "1.0"
    dist_thresh <- "0"
} else {
    r2_thresh <- param_ref[['ld_threshold']]
    dist_thresh <- param_ref[['ld_check_area']]
}
## define a prefix for the output files that use the INFERNO data
outprefix <- param_ref[['outprefix']]

## set up the summary output
summary_file <- paste0(outdir, '/tables/', outprefix, '_colocalization_summary.txt')

## read in the SNPs that were analyzed by INFERNO, to cross reference
ld_stats_file <- paste0(param_ref[['outdir']], '/ld_expansion/', param_ref[['outprefix']],
                        "_", r2_thresh, "_ld_cutoff_snps_within_", dist_thresh, ".txt")
ld_stats_df <- read.table(ld_stats_file, header=T, sep="\t", quote="", as.is=T)

## read in the list of the top GWAS SNPs in INFERNO format
top_snps <- read.table(top_snpf, header=F, sep="\t", as.is=T,
                            col.names=c("chr", "rsID", "region", "pos"))

## based on the number of regions, set up the graphics function
if(length(unique(top_snps$region)) > 30) {
    default_gfx_width <- 20
    default_gfx_height <- 20
} else {
    default_gfx_width <- 10
    default_gfx_height <- 10
}
## also define a text size multiplier based on these defaults
text_mult <- default_gfx_width / 15

## make_graphic <- function(filename, width_ratio=1, height_ratio=1, type='png') {
make_graphic <- function(filename, width_ratio=1, height_ratio=1, type='pdf') {
    if(type=='pdf') {
        pdf(file=paste0(filename, ".pdf"), width=default_gfx_width*width_ratio, height=default_gfx_height*height_ratio, pointsize=12, onefile=FALSE)
    } else if(type=='png') {
        ## use type='cairo' for when X11 doesn't work
        png(filename=paste0(filename, ".png"), width=default_gfx_width*width_ratio, height=default_gfx_height*height_ratio, res=300, units='in', type='cairo')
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

## read in the sample sizes
gtex_sample_sizes <- read.csv(gtex_sample_sizef)
colnames(gtex_sample_sizes) <- c("Tissue", "eqtl_samp_num", "rnaseq_samp_num", "egene_num")
gtex_sample_sizes$tissmatch <- gsub("- ", "", gsub("\\(|\\)", "", gtex_sample_sizes$Tissue))

## also read in the GTEx tissue classes
gtex_category_df <- read.table(gtex_class_file, header=T, sep="\t", quote="", as.is=T, comment.char="")
## to match up with the GTEx samples
gtex_category_df$coloc_match <- gsub("_Analysis.snpgenes", "", gtex_category_df$GTEx.Data, fixed=T)

## finally, read in the reference to get gene names
ensembl_xref <- read.table(hg19_ensembl_ref_file, header=T, sep="\t", quote="", comment.char="", as.is=T, col.names=c("tx_id", "gene_id", "gene_name"))

## ## read in the header of the summary stats file so that i know the column names for locuszoom
## summary_f_header <- strsplit(readLines(gwas_summary_file, n=1), "\t")[[1]]
## rsid_colname <- summary_f_header[rsid_col]
## pval_colname <- summary_f_header[pval_col]

## -----------------------------------------------------------------------------
## 3. Run COLOC analysis across all top GWAS loci and GTEx data
## -----------------------------------------------------------------------------
cat("Performing colocalization analysis\n")
{
coloc_start_time <- proc.time()
## save the GTEx eQTL column names
## this is especially important since the chromosome-split files never have headers
gtex_eqtl_header <- c("gene_id", "variant_id", "tss_distance", "pval_nominal", "slope", "slope_se")

## go through all the chromosomes since we read in the GTEx data by chromosome
library(parallel)
COLOC_CORES <- as.integer(Sys.getenv("COLOC_CORES", unset="12"))
if(is.na(COLOC_CORES) || COLOC_CORES < 1) COLOC_CORES <- 1

## COLOC_TRIM=auto|keep (default auto). The mclapply parent holds ~2.43 GB of objects the canonical
## (locuszoom-off) path never reads -- the per-chr GTEx-ID->rsID match tables (chr_ctx$rsid_match, sole
## consumer is the exists("locuszoom")-gated locuszoom branch) and ensembl_xref (dead after the
## gene_name_lookup build below). Every fork COW-inherits them and R's gc copies them private. "auto"
## drops both when locuszoom is off; "keep" reads+holds them as before (old footprint) for the A/B RAM
## measurement and the equiv gate. locuszoom-on runs are unaffected (see .locuszoom_on below).
COLOC_TRIM <- Sys.getenv("COLOC_TRIM", unset="auto")
if(!nzchar(COLOC_TRIM)) COLOC_TRIM <- "auto"
if(!(COLOC_TRIM %in% c("auto","keep")))
    stop("COLOC_TRIM must be 'auto' or 'keep', got: '", COLOC_TRIM, "'")
.locuszoom_on <- exists("locuszoom")

## Lever 1: gene_id -> first gene_name (file order), built ONCE in the parent so all mclapply forks
## COW-share it. Replaces the per-(gene,tissue) grep over the 204,940-row ensembl_xref, which was
## tissue-invariant and 32% of COLOC worker CPU (profiling/coloc-overhead-findings.md). Byte-exact:
## Ensembl gene ids are fixed-width (ENSG + 11 digits) so the original grep is an exact match, and
## the first row per gene_id (!duplicated) carries the same name as unique(name[match])[1].
.first_xref <- !duplicated(ensembl_xref$gene_id)
gene_name_lookup <- ensembl_xref$gene_name[.first_xref]
names(gene_name_lookup) <- ensembl_xref$gene_id[.first_xref]
## COLOC_TRIM=auto: ensembl_xref (+ the .first_xref index) are dead after the lookup is built; drop them
## so the mclapply forks do not COW-inherit ~24 MB of dead weight. "keep" leaves them resident.
if(COLOC_TRIM == "auto") rm(ensembl_xref, .first_xref)

## COLOC_FULLRESULTS=all|hits (default all). "hits" writes the per-gene full_results.txt only for
## colocalized pairs (round-tripped PP.H4.abf >= coloc_h4_thresh) -> low-resource opt-in (~61 GB / ~5,280
## CPU-s saved); 202/4750 stay exact (the dropped files are non-colocalized, never re-read). Set in the
## parent so the mclapply forks COW-share it. Fail loud on an unknown value (typo'd mode -> abort).
.fullres_mode <- Sys.getenv("COLOC_FULLRESULTS", "all"); if(!nzchar(.fullres_mode)) .fullres_mode <- "all"
if(!(.fullres_mode %in% c("all", "hits")))
    stop("COLOC_FULLRESULTS must be 'all' or 'hits', got: '", .fullres_mode, "'")

## Faithful in-memory equivalent of the find_genes awk (BEGIN{}/early-exit on $2==id).
## Returns gene_ids from the FIRST contiguous run of rows whose variant_id is in target_ids,
## matching `... | sort -u`. (A plain `variant_id %in% target` would over-capture at
## multi-allelic positions where GTEx interleaves co-located variant_ids.)
find_genes_first_run <- function(vid_vec, gene_vec, target_ids) {
    hit <- data.table::`%chin%`(vid_vec, target_ids)   # logical, in file order
    first <- which(hit)[1L]
    if(is.na(first)) return(character(0))
    n <- length(hit); run_end <- first
    while(run_end < n && isTRUE(hit[run_end + 1L])) run_end <- run_end + 1L
    sort(unique(gene_vec[first:run_end]))        # `sort -u` parity
}

## ---- Tier-1 tabix read-path helpers ----
## merge_intervals: collapse overlapping ±window intervals into disjoint, ASCENDING "chr:start-end"
## strings, so one multi-region `tabix f r1 r2 …` emits position-ordered, duplicate-free rows == file
## order. Mirrored by profiling/tabix-windows-unit.R.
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

## COLOC_READ=bin: the pre-parsed copy of a GTEx file (scripts/build-gtex-coloc-bin.sh writes it next to the
## .txt.tbx.gz as .txt.bin). Per 250 kb block of positions: a gzip'd serialize() of list(pos, gene, variant,
## pval) in FILE ORDER (gene and variant as factors, pval the double fread parsed from the text), then a
## block index, then a 24-byte trailer (magic, index offset, index length). It keeps ONLY the three columns
## COLOC reads -- gene_id, variant_id, pval_nominal -- so tss_distance, slope and slope_se come back NA
## (nothing downstream reads them: grep before you start to). Rows equal the tabix read's: a row is kept
## when start <= pos <= end (tabix -s1 -b2 -e2 on the 1-based region), regions in the given (ascending,
## disjoint) order, rows in file order. profiling/coloc-bin-equiv.R checks that against tabix.
GTEX_BIN_MAGIC <- "GTXCBIN1"
read_gtex_bin_index <- function(con) {
    seek(con, -24, origin="end")
    if(rawToChar(readBin(con, "raw", 8L)) != GTEX_BIN_MAGIC) stop("not a pre-parsed GTEx file (bad trailer)")
    at <- readBin(con, "double", 2L, size=8L, endian="little")
    seek(con, at[1]); unserialize(memDecompress(readBin(con, "raw", at[2]), "gzip"))
}
read_eqtl_bin <- function(bin_path, regions, hdr) {
    con <- file(bin_path, "rb"); on.exit(close(con))
    idx <- read_gtex_bin_index(con)
    G <- list(); V <- list(); P <- list(); last_k <- 0L; b <- NULL
    for(rg in regions) {
        if(sub(":.*", "", rg) != idx$chr) stop("region ", rg, " is not on chromosome ", idx$chr, " of ", bin_path)
        se <- as.numeric(strsplit(sub("^[^:]*:", "", rg), "-", fixed=TRUE)[[1]])
        for(k in which(idx$last >= se[1] & idx$first <= se[2])) {
            ## regions ascend, so a block two regions share is always the one decoded last
            if(k != last_k) { seek(con, idx$off[k]); b <- unserialize(memDecompress(readBin(con, "raw", idx$len[k]), "gzip")); last_k <- k }
            keep <- b$pos >= se[1] & b$pos <= se[2]
            if(!any(keep)) next
            n <- length(G) + 1L
            G[[n]] <- as.character(b$gene[keep]); V[[n]] <- as.character(b$variant[keep]); P[[n]] <- b$pval[keep]
        }
    }
    if(length(G) == 0L) return(NULL)
    dt <- data.table(unlist(G, use.names=FALSE), unlist(V, use.names=FALSE), NA_real_,
                     unlist(P, use.names=FALSE), NA_real_, NA_real_)
    setnames(dt, hdr); dt[]
}

## read_eqtl_for_task: the ONLY read-path change. COLOC_READ=auto|bin|tabix|zcat selects the source.
## auto: the pre-parsed .txt.bin if it exists, else tabix iff the .tbx sibling exists, else the verbatim
## zcat whole-file read (deployed behavior unchanged until re-encoded). The tabix branch reads the 8-col
## re-encode (prepended bare-chr,pos) over the merged windows and drops the 2 prepended cols -> a 6-col
## eqtl_dt byte-identical (schema, values, order) to the zcat read subset to those windows. The bin branch
## returns the same rows with the three unused columns NA. Downstream is unchanged.
read_eqtl_for_task <- function(gtex_file, regions, hdr) {
    tbx_path <- sub("\\.txt\\.gz$", ".txt.tbx.gz", gtex_file)
    bin_path <- sub("\\.txt\\.gz$", ".txt.bin", gtex_file)
    mode <- COLOC_READ
    if(mode == "tabix" && !file.exists(tbx_path))
        stop("COLOC_READ=tabix but tabix sibling missing: ", tbx_path)
    if(mode == "bin" && !file.exists(bin_path))
        stop("COLOC_READ=bin but the pre-parsed file is missing: ", bin_path)
    empty_dt <- function() data.table(gene_id=character(), variant_id=character(),
        tss_distance=numeric(), pval_nominal=numeric(), slope=numeric(), slope_se=numeric())
    if(mode == "bin" || (mode == "auto" && file.exists(bin_path))) {
        if(length(regions) == 0L) return(empty_dt())
        dt <- read_eqtl_bin(bin_path, regions, hdr)
        return(if(is.null(dt)) empty_dt() else dt)
    }
    use_tabix <- mode == "tabix" || (mode == "auto" && file.exists(tbx_path))
    if(!use_tabix)
        return(fread(cmd=paste0("zcat ", gtex_file), header=FALSE, sep="\t", col.names=hdr,
                     colClasses=c("character","character","numeric","numeric","numeric","numeric")))
    if(length(regions) == 0L) return(empty_dt())
    dt <- fread(cmd=paste("tabix", shQuote(tbx_path), paste(regions, collapse=" ")),
                header=FALSE, sep="\t",
                colClasses=c("character","character","character","character","numeric","numeric","numeric","numeric"))
    if(nrow(dt) == 0L) return(empty_dt())
    dt[, (1:2) := NULL]; setnames(dt, hdr); dt[]
}

## ---- COLOC_ABF=fast|classic (default fast): the per-(gene,tissue) coloc.abf summary ----
## "classic" calls coloc.abf on per-gene data.frames. "fast" evaluates the SAME formulas (coloc 3.2.1:
## process.dataset -> approx.bf.p -> merge -> combine.abf) on plain vectors, and still hands every
## colocalized pair (and anything unusual) to the classic code, so detailed files come from coloc itself.
## Byte-exact by construction: element-wise arithmetic is written operation-for-operation, and sums run in
## the row order merge() produces (coloc names SNPs "SNP.<i>" and merge sorts those names as text).
COLOC_READ <- Sys.getenv("COLOC_READ", unset="auto"); if(!nzchar(COLOC_READ)) COLOC_READ <- "auto"
if(!(COLOC_READ %in% c("auto", "bin", "tabix", "zcat")))
    stop("COLOC_READ must be 'auto', 'bin', 'tabix' or 'zcat', got: '", COLOC_READ, "'")
COLOC_ABF <- Sys.getenv("COLOC_ABF", unset="fast"); if(!nzchar(COLOC_ABF)) COLOC_ABF <- "fast"
if(!(COLOC_ABF %in% c("fast", "classic")))
    stop("COLOC_ABF must be 'fast' or 'classic', got: '", COLOC_ABF, "'")
## Only "hits" mode can skip coloc.abf: COLOC_FULLRESULTS=all needs its per-SNP table for every pair.
.use_fast_abf <- COLOC_ABF == "fast" && .fullres_mode == "hits"
.snp_text_order <- sort.list(sprintf("SNP.%s", 1:30000))   # built pre-fork, COW-shared
.snp_order_cache <- new.env()
abf_snp_order <- function(n) {
    key <- as.character(n); o <- .snp_order_cache[[key]]
    if(is.null(o)) {
        o <- if(n <= length(.snp_text_order)) .snp_text_order[.snp_text_order <= n]
             else sort.list(sprintf("SNP.%s", 1:n))
        .snp_order_cache[[key]] <- o
    }
    o
}
abf_logsum <- function(x) { m <- max(x); m + log(sum(exp(x - m))) }
abf_logdiff <- function(x, y) { m <- max(x, y); m + log(exp(x - m) - exp(y - m)) }
## approx.bf.p: z2 = qnorm(0.5 * p, lower.tail=FALSE)^2; s = case proportion (NULL for quant)
abf_labf <- function(z2, f, N, sd_prior, s=NULL) {
    V <- if(is.null(s)) 1/(2 * N * f * (1 - f)) else 1/(2 * N * f * (1 - f) * s * (1 - s))
    r <- sd_prior^2/(sd_prior^2 + V)
    0.5 * (log(1 - r) + (r * z2))
}
## combine.abf with coloc.abf's default priors
abf_posteriors <- function(l1, l2, p1=1e-04, p2=1e-04, p12=1e-05) {
    s1 <- abf_logsum(l1); s2 <- abf_logsum(l2); s12 <- abf_logsum(l1 + l2)
    all.abf <- c(0, log(p1) + s1, log(p2) + s2,
                 log(p1) + log(p2) + abf_logdiff(s1 + s2, s12), log(p12) + s12)
    exp(all.abf - abf_logsum(all.abf))
}
## abf_region: per-(tag,tissue) setup; returns f(gene_id) -> c(nsnps, PP.H0..H4), or NULL when the gene
## needs the classic code (no overlap, unequal or unorderable SNP sets).
abf_region <- function(gwas, eqtl, gtex_n) {
    u <- unique(c(gwas$gtex_id1, gwas$gtex_id2))
    c1 <- match(gwas$gtex_id1, u); c2 <- match(gwas$gtex_id2, u); ce <- match(eqtl$variant_id, u)
    rs <- match(gwas[,rsid_col], unique(gwas[,rsid_col]))
    pos <- gwas[,pos_col]; f <- gwas[,maf_col]; p1 <- gwas[,pval_col]; p2 <- eqtl$pval_nominal
    l1 <- if(QUANT_GWAS) abf_labf(qnorm(0.5 * p1, lower.tail=FALSE)^2, f, sample_size, 0.15)
          else abf_labf(qnorm(0.5 * p1, lower.tail=FALSE)^2, f, sample_size, 0.2, case_prop)
    z2 <- qnorm(0.5 * p2, lower.tail=FALSE)^2
    genes <- unique(eqtl$gene_id)
    rows <- split(seq_len(nrow(eqtl)), factor(match(eqtl$gene_id, genes), levels=seq_along(genes)))
    names(rows) <- genes
    function(gene_id) {
        rw <- rows[[gene_id]]; e <- ce[rw]
        has <- logical(length(u)); has[e[!is.na(e)]] <- TRUE
        m1 <- has[c1]; k <- which(m1 | has[c2]); k <- k[!duplicated(rs[k])]   # first row per rsID
        g <- ifelse(m1[k], c1[k], c2[k])
        sel <- logical(length(u)); sel[g] <- TRUE
        j <- which(!is.na(e)); j <- j[sel[e[j]]]
        if(length(j) != length(k) || length(k) == 0L) return(NULL)
        if(any(e[j] != g)) {                      # same re-sort by position the classic code attempts
            q <- order(pos[k]); k <- k[q]; g <- g[q]
            if(any(e[j] != g)) return(NULL)
        }
        o <- abf_snp_order(length(k)); k <- k[o]; j <- rw[j][o]
        ok <- f[k] > 0 & p1[k] > 0 & p2[j] > 0; ok <- ok & !is.na(ok)   # coloc's own SNP filter
        if(!all(ok)) { k <- k[ok]; j <- j[ok]; if(!length(k)) return(NULL) }
        c(length(k), abf_posteriors(l1[k], abf_labf(z2[j], f[k], gtex_n, 0.15)))
    }
}

## ---- COLOC_GWAS_READ=windows|full (default windows): how the GWAS file reaches each chromosome ----
## "full" scans the whole summary file once PER chromosome and parses every row. "windows" scans it ONCE
## and keeps only what the region setup uses: rows whose rsID is a tag on that chromosome, and rows within
## 500kb of a tag. Same rows, same order, same parser. The scan has to trust the tag position in the SNP
## list, so any chromosome where that disagrees with the GWAS file's own position falls back to "full", as
## does the whole file if the combined read fails (one malformed row must not cost the other chromosomes).
## Alleles are read as text: few rows can hold only "T", which read.table would otherwise turn into TRUE.
COLOC_GWAS_READ <- Sys.getenv("COLOC_GWAS_READ", unset="windows")
if(!nzchar(COLOC_GWAS_READ)) COLOC_GWAS_READ <- "windows"
if(!(COLOC_GWAS_READ %in% c("windows", "full")))
    stop("COLOC_GWAS_READ must be 'windows' or 'full', got: '", COLOC_GWAS_READ, "'")
read_gwas_chr <- function(this_chr)
    try(read.table(pipe(paste0("awk -F$'\t' '$", chr_col, "==\"", this_chr, "\" || $", chr_col, "==\"", gsub("chr", "", this_chr), "\"' ", gwas_summary_file)), header=F, sep="\t", quote="", as.is=T), silent=TRUE)
read_gwas_windows <- function(tags) {
    tf <- tempfile("coloc_tags_"); on.exit(unlink(tf), add=TRUE)
    write.table(unique(data.frame(gsub("chr", "", tags$chr), tags$rsID, format(tags$pos, scientific=FALSE, trim=TRUE))),
                tf, quote=F, sep="\t", row.names=F, col.names=F)
    prog <- paste0("NR==FNR {n[$1]++; id[$1,$2]; p[$1,n[$1]]=$3; next} ",
                   "{c=$", chr_col, "; sub(/^chr/,\"\",c); if(!(c in n)) next; k=((c,$", rsid_col, ") in id); ",
                   "for(i=1; !k && i<=n[c]; i++) {d=$", pos_col, "-p[c,i]; if(d<=500000 && d>=-500000) k=1} if(k) print}")
    cls <- rep(NA, length(strsplit(readLines(gwas_summary_file, n=1), "\t", fixed=T)[[1]]))
    cls[c(allele1_col, allele2_col)] <- "character"
    all_rows <- try(read.table(pipe(paste("awk -F'\t'", shQuote(prog), shQuote(tf), shQuote(gwas_summary_file))),
                               header=F, sep="\t", quote="", as.is=T, colClasses=cls), silent=TRUE)
    if(inherits(all_rows, "try-error")) {
        cat("Could not read all regions at once, so reading the GWAS file once per chromosome\n")
        return(NULL)
    }
    by_chr <- split(all_rows, gsub("^chr", "", all_rows[,chr_col]))
    out <- list()
    for(this_chr in unique(tags$chr)) {
        d <- by_chr[[gsub("chr", "", this_chr)]]; if(is.null(d)) next
        tg <- tags[tags$chr == this_chr,]; m <- match(d[,rsid_col], tg$rsID)
        if(!isTRUE(all(d[!is.na(m),pos_col] == tg$pos[m[!is.na(m)]]))) {
            cat("Tag positions differ between the SNP list and the GWAS file on", this_chr, "-- reading it in full\n")
            d <- read_gwas_chr(this_chr)
        }
        out[[this_chr]] <- d
    }
    out
}

cat("Building per-chromosome context (serial; GWAS reads only, no GTEx decompression)\n")
chrs <- unique(top_snps$chr)
.gwas_by_chr <- if(COLOC_GWAS_READ == "windows") read_gwas_windows(top_snps)
tissues <- list.files(gtex_dir)
chr_ctx <- list()
for(this_chr in chrs) {
    cat("Parsing", this_chr, "\n")

    ## read in the summary data from this chromosome
    this_gwas_data <- if(is.list(.gwas_by_chr)) .gwas_by_chr[[this_chr]] else read_gwas_chr(this_chr)
    if(is.null(this_gwas_data) || inherits(this_gwas_data, "try-error")) {
        cat("No GWAS data available for", this_chr, "so skipping this\n")
        next
    }
    
    ## read in the GTEx rsID matches for this chromosome ONLY when something will read them: the sole
    ## consumer is the locuszoom branch (exists("locuszoom")-gated). COLOC_TRIM=auto + locuszoom
    ## off => skip the read entirely (this is the ~2.43 GB parent-RAM win). keep / locuszoom-on => read
    ## as before, incl. the try-error chr-skip. (The skip never fires canonically: the deployed
    ## GTEX_RSID_MATCH file is Chr-headed and has all autosomes, so the awk emits >= the header and
    ## read.table returns >=0 rows without error; the equiv/oracle gates are the real proof.)
    this_chr_gtex_rsid_match <- NULL
    if(COLOC_TRIM == "keep" || .locuszoom_on) {
        this_chr_gtex_rsid_match <- try(read.table(pipe(paste0("awk -F$'\t' '$1==\"Chr\" || $1==",
                                                               gsub("chr", "", this_chr),
                                                               "' ", gtex_rsid_match)),
                                                   header=T, sep="\t", quote="", as.is=T), silent=TRUE)
        if(inherits(this_chr_gtex_rsid_match, "try-error")) {
            cat("No GTEx ID match available for", this_chr, "so skipping this\n")
            next
        }
    }
    
    ## build the per-region context ONCE per chromosome (faithful hoist of the old per-region
    ## setup): dir.create, first-row pick for multi-variant regions, nrow!=1 -> skip flag,
    ## +/-500kb window, and the gtex_id1/gtex_id2/this_tag_gtex_id derivations.
    region_tags <- unique(top_snps$region[top_snps$chr==this_chr])
    region_ctx <- lapply(region_tags, function(this_tag) {
        dir.create(paste0(outdir, '/tables/gtex_coloc/', gsub("/", "_", this_tag, fixed=T)), F, T)
        this_tag_data <- top_snps[top_snps$region==this_tag,]
        if(nrow(this_tag_data) > 1) this_tag_data <- this_tag_data[1,]
        this_tag_gwas_data <- this_gwas_data[this_gwas_data[,rsid_col]==this_tag_data$rsID,]
        if(nrow(this_tag_gwas_data) != 1) return(list(skip=TRUE))
        this_region_gwas_snps <- this_gwas_data[abs(this_gwas_data[,pos_col] - this_tag_gwas_data[,pos_col]) <= 500000,]
        this_region_gwas_snps$gtex_id1 <- paste(gsub("chr","",this_chr), this_region_gwas_snps[,pos_col],
            toupper(this_region_gwas_snps[,allele2_col]), toupper(this_region_gwas_snps[,allele1_col]), "b37", sep="_")
        this_region_gwas_snps$gtex_id2 <- paste(gsub("chr","",this_chr), this_region_gwas_snps[,pos_col],
            toupper(this_region_gwas_snps[,allele1_col]), toupper(this_region_gwas_snps[,allele2_col]), "b37", sep="_")
        this_tag_gtex_id <- paste(gsub("chr","",this_chr), this_tag_gwas_data[,pos_col],
            toupper(this_tag_gwas_data[,allele1_col]), toupper(this_tag_gwas_data[,allele2_col]), "b37", sep="_")
        list(skip=FALSE, this_tag=this_tag, this_tag_data=this_tag_data,
             this_tag_gwas_data=this_tag_gwas_data, this_region_gwas_snps=this_region_gwas_snps,
             this_tag_gtex_id=this_tag_gtex_id)
    })
    names(region_ctx) <- region_tags
    ## Tier-1 tabix: disjoint, merged ±500kb windows around each non-skip tag on this chromosome,
    ## consumed by read_eqtl_for_task's multi-region tabix query (empty if every tag skips).
    .bare_chr <- gsub("chr", "", this_chr); .starts <- numeric(0); .ends <- numeric(0)
    for(.rt in region_tags) {
        .c <- region_ctx[[.rt]]; if(isTRUE(.c$skip)) next
        .tp <- .c$this_tag_gwas_data[, pos_col]
        .starts <- c(.starts, max(1, .tp - 500000)); .ends <- c(.ends, .tp + 500000)
    }
    task_regions <- merge_intervals(.bare_chr, .starts, .ends)
    ## pack the per-chr rsID match alongside region_ctx so each fork rebinds the CORRECT
    ## chromosome's table (it is read per-chr above). Without this the locuszoom branch would
    ## lexically capture only the LAST chromosome's match from this serial loop.
    chr_ctx[[this_chr]] <- list(region_ctx=region_ctx, rsid_match=this_chr_gtex_rsid_match, regions=task_regions)
}

## parallelize over (chr, tissue): each task reads ONE chr.tissue file once and serves all of
## that chromosome's regions from the in-memory table. This spreads chr6's 44 tissue-tasks
## across cores, dissolving the chr6/MHC serial long-pole.
tasks <- expand.grid(chr=names(chr_ctx), tiss=tissues, stringsAsFactors=FALSE)
cat("Running COLOC across", COLOC_CORES, "workers over", nrow(tasks), "(chr,tissue) tasks\n")
## COLOC_TRIM=auto: reclaim the dropped rsid_match/ensembl_xref pages to R's free list before forking,
## so workers neither COW-inherit nor gc-copy them. gc() is output-transparent. (keep: no-op skip, to
## reproduce the old pre-fork state for the A/B RAM comparison.)
if(COLOC_TRIM == "auto") { rm(.gwas_by_chr); gc() }
.coloc_results <- mclapply(seq_len(nrow(tasks)), function(i) {
    this_chr <- tasks$chr[i]; gtex_tiss <- tasks$tiss[i]
    region_ctx <- chr_ctx[[this_chr]]$region_ctx
    this_chr_gtex_rsid_match <- chr_ctx[[this_chr]]$rsid_match   # per-chr; used only by the locuszoom branch
    gtex_tiss_match <- gsub("_", " ", gtex_tiss)
    fast_vals <- list(); fast_ids <- list()   # COLOC_ABF=fast: summary values / identifying columns
    task_rows <- list()   # Variant A: accumulate this task's coloc summary rows in memory (no per-gene files)
    cat("Analyzing", this_chr, gtex_tiss_match, "\n")
    gtex_file <- paste0(gtex_dir, "/", gtex_tiss, "/", gtex_tiss,
                        "_Analysis.v6p.all_snpgene_pairs.", this_chr, ".txt.gz")
    if(!file.exists(gtex_file)) { cat("No GTEx file for", gtex_tiss, this_chr, "\n"); return(NULL) }
    ## ONE read, typed cols, FILE ORDER preserved (NO setkey/setindex -- constraint B).
    ## Tier-1: read_eqtl_for_task picks the tabix range query (merged windows) or the verbatim zcat
    ## whole-file read per COLOC_READ; both yield the same 6-col eqtl_dt for the rows coloc.abf consumes.
    eqtl_dt <- read_eqtl_for_task(gtex_file, chr_ctx[[this_chr]]$regions, gtex_eqtl_header)
    vids <- eqtl_dt$variant_id; gids <- eqtl_dt$gene_id
        for(this_tag in names(region_ctx)) {
            ctx <- region_ctx[[this_tag]]; if(isTRUE(ctx$skip)) next
            ## unpack into the names the unchanged per-gene block (below) expects
            this_tag_data         <- ctx$this_tag_data
            this_tag_gwas_data    <- ctx$this_tag_gwas_data
            this_region_gwas_snps <- ctx$this_region_gwas_snps
            ## --- find_genes (replaces the three awk scans), contiguous-run; flip reassigns a LOCAL id ---
            tag_id <- ctx$this_tag_gtex_id
            all_genes <- find_genes_first_run(vids, gids, tag_id)
            if(length(all_genes)==0) {
                tag_id <- paste(gsub("chr","",this_chr), this_tag_gwas_data[,pos_col],
                                toupper(this_tag_gwas_data[,allele2_col]),
                                toupper(this_tag_gwas_data[,allele1_col]), "b37", sep="_")
                all_genes <- find_genes_first_run(vids, gids, tag_id)
                if(length(all_genes)==0) {
                    ## LD fallback. Original ORs gtex_id1 twice (ids_1==ids_2); union is unique(ids_1).
                    ld_ids <- this_region_gwas_snps$gtex_id1[
                        this_region_gwas_snps[,rsid_col] %in% ld_stats_df$rsID[ld_stats_df$tag_name==this_tag]]
                    if(length(ld_ids) <= 1) next
                    all_genes <- find_genes_first_run(vids, gids, unique(ld_ids))
                    if(length(all_genes)==0) next
                }
            }
            ## --- read_eqtl: all rows for those genes, IN FILE ORDER (plain logical subset) ---
            ## setDF converts the fresh subset in place: identical() to as.data.frame(), without its full copy
            all_eqtl_data <- setDF(eqtl_dt[data.table::`%chin%`(gids, all_genes)])
            ## Lever 2: coerce the 3 numeric cols ONCE per tag (was per-gene; as.numeric is element-wise
            ## and idempotent) and split by gene ONCE (was a per-gene full re-scan, 21% of worker CPU).
            ## Byte-exact: same values, same rows, same order fed to coloc.abf.
            all_eqtl_data$pval_nominal <- as.numeric(all_eqtl_data$pval_nominal)
            all_eqtl_data$slope        <- as.numeric(all_eqtl_data$slope)
            all_eqtl_data$slope_se     <- as.numeric(all_eqtl_data$slope_se)
            .eqtl_by_gene <- if(!.use_fast_abf) split(all_eqtl_data, all_eqtl_data$gene_id)
            abf_fast <- if(.use_fast_abf) abf_region(this_region_gwas_snps, all_eqtl_data,
                gtex_sample_sizes$eqtl_samp_num[gtex_sample_sizes$tissmatch==gtex_tiss_match])

            cat("Found", length(unique(all_eqtl_data$gene_id)), "genes tested in tissue",
                gtex_tiss_match, "taking up",
                format(object.size(all_eqtl_data), units="auto"), "with", nrow(all_eqtl_data),
                "total eQTL pairs tested\n")

            ## only make the directory if we found any genes to test
            this_tiss_outdir <- paste0(outdir, '/tables/gtex_coloc/', gsub("/", "_", this_tag, fixed=T), "/", gtex_tiss, "/")
            dir.create(this_tiss_outdir, F, T)

            ## finally, loop through all these genes and perform colocalization analysis on each
            for(this_gene_id in all_genes) {
                ## Lever 1: O(1) hoisted lookup replaces the per-gene grep (see gene_name_lookup build).
                ## character(0) on an absent id reproduces the original grep->integer(0)->character(0).
                .stripped_id <- strsplit(this_gene_id, ".", fixed=T)[[1]][1]
                gene_name <- if(.stripped_id %in% names(gene_name_lookup)) gene_name_lookup[[.stripped_id]] else character(0)

                ## COLOC_ABF=fast: done here unless the pair colocalizes (within rounding) or is unusual
                if(!is.null(abf_fast) && length(gene_name) == 1L) {
                    .v <- abf_fast(this_gene_id)
                    if(!is.null(.v) && is.finite(.v[6]) && .v[6] < coloc_h4_thresh - 1e-6) {
                        .basename <- paste0(gene_name, "_", this_gene_id, "_summary.txt")
                        .eqtl_info <- strsplit(.basename, "_")[[1]]
                        .tag_dir <- gsub("/", "_", this_tag, fixed=T)
                        fast_vals[[length(fast_vals) + 1L]] <- .v
                        fast_ids[[length(fast_ids) + 1L]] <- c(.tag_dir, gtex_tiss, .eqtl_info[1], .eqtl_info[2],
                                                              paste0(.tag_dir, "/", gtex_tiss, "/", .basename))
                        next
                    }
                }

                this_eqtl_data <- if(!.use_fast_abf) .eqtl_by_gene[[this_gene_id]]   # Lever 2: O(1), was a full re-scan
                                  else all_eqtl_data[all_eqtl_data$gene_id == this_gene_id,]

                cat("Found", nrow(this_eqtl_data), "SNPs tested for eQTL with", gene_name, this_gene_id, "\n")

                ## (numeric coercion hoisted to all_eqtl_data above — Lever 2)
                
                ## parse these datasets to only include overlapping SNPs
                gtex_id1_match <- this_region_gwas_snps$gtex_id1 %in% this_eqtl_data$variant_id
                gtex_id2_match <- this_region_gwas_snps$gtex_id2 %in% this_eqtl_data$variant_id
                this_region_gwas_snps.parsed <- this_region_gwas_snps[gtex_id1_match | gtex_id2_match,]
                
                ## set a new column for the actual matching
                ## we use this matching a lot so save it 
                gtex_id1_parsed_match <- this_region_gwas_snps.parsed$gtex_id1 %in% this_eqtl_data$variant_id
                this_region_gwas_snps.parsed$gtex_id <- ifelse(gtex_id1_parsed_match, this_region_gwas_snps.parsed$gtex_id1, this_region_gwas_snps.parsed$gtex_id2)
                ## get only unique SNPs by rsID
                this_region_gwas_snps.parsed <- this_region_gwas_snps.parsed[!duplicated(this_region_gwas_snps.parsed[,rsid_col]),]
                
                ## TODO: if we're using odds ratios, flip the effect directions if necessary
                
                ## also parse the eQTL data
                this_eqtl_data.parsed <- this_eqtl_data[this_eqtl_data$variant_id %in% this_region_gwas_snps.parsed$gtex_id,]
                
                ## check that the number of SNPs are equal
                cat("Analyzing", nrow(this_region_gwas_snps.parsed), "SNPs from GWAS and", nrow(this_eqtl_data.parsed), "matching SNPs tested for eQTL\n")
                if(nrow(this_region_gwas_snps.parsed)!=nrow(this_eqtl_data.parsed)) {
                    cat("Unequal number of SNPs in region", this_tag, "and gene", gene_name, this_gene_id, "\n")
                    next
                }
                
                ## check that everything is in the same order
                if(sum(this_eqtl_data.parsed$variant_id != this_region_gwas_snps.parsed$gtex_id) != 0) {
                    cat("Wrong order in region", this_tag, "and gene", gene_name, this_gene_id, ", attempting to resort\n")
                    this_region_gwas_snps.parsed <- this_region_gwas_snps.parsed[order(this_region_gwas_snps.parsed[,pos_col]),]

                    if(sum(this_eqtl_data.parsed$variant_id != this_region_gwas_snps.parsed$gtex_id) != 0) {
                        cat("Still has out of order variants. Skipping\n")
                        next
                    } else {
                        cat("Successfully resorted variants!\n")
                    }
                }

                this_gtex_samp_size <- gtex_sample_sizes$eqtl_samp_num[gtex_sample_sizes$tissmatch==gtex_tiss_match]

                if(QUANT_GWAS) {
                    this_pval_coloc_results <- coloc.abf(
                        dataset1=list(pvalues=this_region_gwas_snps.parsed[,pval_col],
                            type="quant", N=sample_size),
                        dataset2=list(pvalues=this_eqtl_data.parsed$pval_nominal,
                            type="quant", N=this_gtex_samp_size),
                        MAF=this_region_gwas_snps.parsed[,maf_col])
                } else {
                    this_pval_coloc_results <- coloc.abf(
                        dataset1=list(pvalues=this_region_gwas_snps.parsed[,pval_col],
                            type="cc", s=case_prop, N=sample_size),
                        dataset2=list(pvalues=this_eqtl_data.parsed$pval_nominal,
                            type="quant", N=this_gtex_samp_size),
                        MAF=this_region_gwas_snps.parsed[,maf_col])
                }
                
                ## Variant A: instead of writing a per-gene *_summary.txt to disk (re-read later), accumulate
                ## the row in memory, reproducing EXACTLY what the old aggregation parsed from the file path +
                ## body so the aggregated output stays byte-identical:
                ##  - tag_region: the dir-name form (gsub "/"->"_"), as built for this_tiss_outdir at ~L358
                ##  - eqtl_gene_name/id: the SAME strsplit("_") parse the aggregation used (truncation included)
                ##  - the six values: NOT the raw in-memory doubles. The old path WROTE the summary to a
                ##    per-gene file and RE-READ it; that write.table->read.table round-trip re-rounds the
                ##    double (write.table here renders ~15 sig figs; read.table parses it back to a possibly
                ##    different ULP), and the final write.table then renders that re-read value. Using the raw
                ##    double would emit an extra trailing digit for a handful of values -> byte diff vs the
                ##    oracle. We reproduce the round-trip IN MEMORY: capture.output(write.table(.)) runs in
                ##    THIS worker with the SAME session options as the old per-gene write, so the strings are
                ##    byte-identical to that file; the identical read.table(as.is=T) yields the exact doubles
                ##    the old aggregation fed to the final write.table. (No disk: the 85,609-file I/O is still
                ##    eliminated -- this is pure in-memory format/parse, ~free vs the old metadata-bound read.)
                ##  - .sortkey: the would-be on-disk relative path, radix-sorted later to recover list.files order
                .summ <- this_pval_coloc_results[['summary']]
                .basename <- paste0(gene_name, "_", this_gene_id, "_summary.txt")
                .eqtl_info <- strsplit(.basename, "_")[[1]]
                .tag_dir <- gsub("/", "_", this_tag, fixed=T)
                .rt <- read.table(text=capture.output(
                           write.table(.summ, "", quote=F, sep="\t", col.names=F)),
                         header=F, sep="\t", quote="", as.is=T, nrows=6)
                task_rows[[length(task_rows) + 1L]] <- data.frame(
                    tag_region     = .tag_dir,
                    tissue         = gtex_tiss,
                    eqtl_gene_name = .eqtl_info[1],
                    eqtl_gene_id   = .eqtl_info[2],
                    nsnps          = .rt[1,2],
                    PP.H0.abf      = .rt[2,2],
                    PP.H1.abf      = .rt[3,2],
                    PP.H2.abf      = .rt[4,2],
                    PP.H3.abf      = .rt[5,2],
                    PP.H4.abf      = .rt[6,2],
                    .sortkey       = paste0(.tag_dir, "/", gtex_tiss, "/", .basename),
                    stringsAsFactors = FALSE)
                                
                ## before writing out the full results, need to add a column so that we can
                ## actually match up the SNPs
                ## define the indexing vector
                coloc_snp_idx <- as.numeric(unlist(lapply(strsplit(as.character(this_pval_coloc_results[['results']]$snp), ".", fixed=T), "[[", 2)))
                
                this_pval_coloc_results[['results']]$rsID <- as.character(this_region_gwas_snps.parsed[coloc_snp_idx, rsid_col])
                
                ## COLOC_FULLRESULTS: in "hits" mode write only colocalized pairs. Gate on .rt[6,2] (the
                ## ROUND-TRIPPED H4 that top_coloc_hits selects on, computed above) so the written set ==
                ## the downstream-read set -> no missing-file read. "all" short-circuits to always-write.
                if(.fullres_mode == "all" || .rt[6,2] >= coloc_h4_thresh)
                    write.table(this_pval_coloc_results[['results']],
                                file=paste0(this_tiss_outdir, gene_name, "_", this_gene_id, "_full_results.txt"),
                                quote=F, sep="\t", col.names=T, row.names=F)

                ## if this comparison meets the threshold and we have a path to locuszoom, make
                ## locuszoom plots:
                if (this_pval_coloc_results[['summary']]['PP.H4.abf'] >= coloc_h4_thresh & exists("locuszoom")) {
                    ## annotate the GTEx data with the matching rsIDs
                    this_eqtl_data.parsed$dbsnp135_rsid <- this_chr_gtex_rsid_match$RS_ID_dbSNP135_original_VCF[match(this_eqtl_data.parsed$variant_id, this_chr_gtex_rsid_match$VariantID)]
                    ## now write out that info
                    write.table(this_eqtl_data.parsed[,c("dbsnp135_rsid", "pval_nominal")],
                                paste0(this_tiss_outdir, gene_name, "_", this_gene_id, "_gtex_pvals.txt"),
                                quote=F, sep="\t", col.names=T, row.names=F)

                    ## now make a folder within the plots for this tag region
                    this_tag_lz_out <- paste0(outdir, '/plots/locuszoom_plots/', gsub("/", "_", this_tag, fixed=T), "_region/")
                    dir.create(this_tag_lz_out, F, T)

                    ## do the GWAS analysis, only if we didn't already (this only needs to be run once, even with different GTEx genes and tissues)
                    ## KNOWN LIMITATION (filed in code review): under (chr,tissue) parallelism, concurrent
                    ## tissue-tasks for the same chromosome share this per-tag GWAS plot, so this file.exists
                    ## guard can race (two forks both see "absent" and both write the same prefix). Dormant in
                    ## canonical/validation runs (locuszoom="NONE" -> this whole branch is skipped). If locuszoom
                    ## is ever enabled, generate the per-tag GWAS plot in a SERIAL pass (it depends only on
                    ## per-tag GWAS data), not inside the parallel tasks. The per-(gene,tissue) eQTL plot below
                    ## is keyed by gtex_tiss and stays disjoint.
                    if(!file.exists(paste0(this_tag_lz_out, gsub("/", "_", this_tag, fixed=T), "_region_gwas_locuszoom_", this_tag_data$rsID, ".pdf"))) {
                        colnames(this_region_gwas_snps.parsed)[rsid_col] <- "MarkerName"
                        colnames(this_region_gwas_snps.parsed)[pval_col] <- "P-value"
                        write.table(this_region_gwas_snps.parsed[,c(rsid_col, pval_col)],
                                    paste0(this_tiss_outdir, gene_name, "_", this_gene_id, "_gwas_pvals.txt"),
                                    quote=F, sep="\t", col.names=T, row.names=F)
                        
                        ## make an GWAS locuszoom plot around the tag SNP
                        system2(locuszoom, paste("--metal",
                                                 paste0(this_tiss_outdir, gene_name, "_", this_gene_id, "_gwas_pvals.txt"),
                                                 ## "--markercol", rsid_col, "--pvalcol",
                                                 ## pval_col, 
                                                 "--refsnp",
                                                 this_tag_data$rsID, "--flank 500kb --pop EUR --build hg19 --source 1000G_Nov2010 --plotonly --prefix",
                                                 paste0(this_tag_lz_out, gsub("/", "_", this_tag, fixed=T), "_region_gwas_locuszoom"),
                                                 "--no-date legend='right'"))
                    }
                    
                    ## same thing for the eQTL data
                    ## first find the top ABF SNP so that we can label that
                    top_abf_snp <- this_pval_coloc_results[['results']]$rsID[which.max(this_pval_coloc_results[['results']]$SNP.PP.H4)]
                    max_abf <- max(this_pval_coloc_results[['results']]$SNP.PP.H4)

                    ## if it's the same, just label the ABF of the tag variant
                    if(top_abf_snp == this_tag_data$rsID) {
                        write.table(data.frame(snp=this_tag_data$rsID, string=paste0("GWAS tag (", round(max_abf, digits=2), ")"), color="purple"),
                                    file=paste0(this_tiss_outdir, gene_name, "_", this_gene_id, "_lz_labels.txt"),
                                    quote=F, sep="\t", row.names=F)
                        
                    } else {
                        ## find the tag variant ABF
                        tag_abf <- this_pval_coloc_results[['results']]$SNP.PP.H4[this_pval_coloc_results[['results']]$rsID==this_tag_data$rsID]
                        
                        ## make the label file
                        write.table(data.frame(snp=c(this_tag_data$rsID, top_abf_snp),
                                               string=c(paste0("GWAS tag (", round(tag_abf, digits=2), ")"), paste0("Top ABF (", round(max_abf, digits=2), ")")), color=c("purple", "blue")),
                                    file=paste0(this_tiss_outdir, gene_name, "_", this_gene_id, "_lz_labels.txt"),
                                    quote=F, sep="\t", row.names=F)                        
                    }

                    ## now run the command
                    system2(locuszoom, paste("--metal",
                                             paste0(this_tiss_outdir, gene_name, "_", this_gene_id, "_gtex_pvals.txt"),
                                             "--markercol dbsnp135_rsid --pvalcol pval_nominal --refsnp",
                                             this_tag_data$rsID, "--flank 500kb --pop EUR --build hg19 --source 1000G_Nov2010 --plotonly --prefix",
                                             paste0(this_tag_lz_out, gsub(" ", "_", gtex_tiss_match), "_", gene_name, "_gtex_locuszoom"),
                                             paste0("title='", gene_name, " eQTL in ", gtex_tiss_match,"'"),
                                             "--denote-markers-file",
                                             paste0(this_tiss_outdir, gene_name, "_", this_gene_id, "_lz_labels.txt"),                                                 
                                             "--no-date legend='right'"))
                    
                }

                rm(this_eqtl_data)
            }
        }
        ## optional peak-RSS instrumentation (side-channel; off unless COLOC_PROFILE is set).
        ## VmHWM = peak resident set size for this fork -> one row per (chr,tissue) task.
        if(nzchar(Sys.getenv("COLOC_PROFILE"))) {
            st <- readLines(paste0("/proc/", Sys.getpid(), "/status"))
            vmhwm <- st[grep("^VmHWM:", st)][1]
            rss_kb <- suppressWarnings(as.numeric(gsub("[^0-9]", "", vmhwm)))
            cat(sprintf("RSS\t%s\t%s\t%.0f\n", this_chr, gtex_tiss, rss_kb),
                file=paste0(outdir, "/tables/gtex_coloc/_rss_", Sys.getpid(), ".tsv"), append=TRUE)
        }
    ## Variant A: return this task's accumulated summary rows (was: return(NULL)). A task that found no
    ## genes (or hit the "no GTEx file" early-return above) yields NULL, dropped by the rbind below; a
    ## failed fork still returns a try-error, so the guard just below is unchanged and still correct.
    if(length(fast_vals) > 0L) {
        ## same write.table->read.table round trip as the classic rows (see Variant A), once per task
        .num <- read.table(text=capture.output(
                    write.table(unlist(fast_vals), "", quote=F, sep="\t", row.names=F, col.names=F)),
                  header=F, sep="\t", quote="", as.is=T)[[1]]
        .num <- matrix(as.numeric(.num), ncol=6, byrow=TRUE); .ids <- do.call(rbind, fast_ids)
        task_rows[[length(task_rows) + 1L]] <- data.frame(
            tag_region=.ids[,1], tissue=.ids[,2], eqtl_gene_name=.ids[,3], eqtl_gene_id=.ids[,4],
            nsnps=.num[,1], PP.H0.abf=.num[,2], PP.H1.abf=.num[,3], PP.H2.abf=.num[,4],
            PP.H3.abf=.num[,5], PP.H4.abf=.num[,6], .sortkey=.ids[,5], stringsAsFactors=FALSE)
    }
    if(length(task_rows) == 0L) return(NULL)
    return(do.call(rbind, task_rows))
}, mc.cores=COLOC_CORES, mc.preschedule=FALSE)
## fail loud if any parallel worker errored, instead of silently aggregating partial output.
## (the original serial for-loop would have aborted; mclapply returns a try-error per failed chr.)
.coloc_failed <- which(vapply(.coloc_results, function(x) inherits(x, "try-error"), logical(1)))
if(length(.coloc_failed) > 0) {
    .failed_tasks <- sprintf("%s/%s", tasks$chr[.coloc_failed], tasks$tiss[.coloc_failed])
    stop("COLOC parallel worker(s) failed for task(s): ", paste(.failed_tasks, collapse=", "),
         " -- aborting to avoid partial output. First worker error: ",
         conditionMessage(attr(.coloc_results[[.coloc_failed[1]]], "condition")))
}
cat("Colocalization analysis took", (proc.time() - coloc_start_time)[["elapsed"]],
    "seconds\n")
}

## -----------------------------------------------------------------------------
## 4. High-level analysis of GTEx COLOC results with top GWAS hits
## -----------------------------------------------------------------------------
cat("Analyzing high-level colocalization patterns\n")
{
summ_start <- proc.time()

## Variant A: the per-(chr,tissue) compute workers already returned their coloc summary rows in memory
## (.coloc_results), so there is NO disk round-trip here -- just rbind + sort. The former list.files() +
## read.table mclapply over 85,609 tiny *_summary.txt files (the metadata/IOPS-bound long pole; see the
## Tier-0.6 README note) is gone, and those files are no longer written. .coloc_results elements are
## NULL (task found no genes / no GTEx file -- dropped by rbind) or a per-task data.frame; any worker
## that errored already aborted via the try-error guard at the end of the compute step, so no failed or
## partial rows reach here.
all_summary_data <- do.call(rbind, .coloc_results)

## Sort by the would-be on-disk relative path to reproduce list.files(recursive=TRUE) order EXACTLY, so
## _gtex_coloc_summaries.txt is byte-identical to the pre-Variant-A output. order(method="radix") is byte
## (C) order and is locale-INDEPENDENT, so this new output is always byte-ordered. Byte-identity to the
## golden holds because that golden was enumerated by list.files inside THIS image, which installs no
## locale package (ubuntu:18.04 base) -> C/POSIX default -> list.files also byte-orders (== radix). This
## is guarded, not assumed: the equiv-check asserts list.files==radix on the golden tree AND that the
## image is C/POSIX, and the aggregated byte-diff is the end-to-end proof -- a future base-image change
## that introduced a UTF-8 locale would trip those guards before the multi-hour oracle.
all_summary_data <- all_summary_data[order(all_summary_data[[".sortkey"]], method="radix"), ]
all_summary_data[[".sortkey"]] <- NULL
rownames(all_summary_data) <- NULL

cat("Aggregating", nrow(all_summary_data), "in-memory summaries took",
    (proc.time() - summ_start)[["elapsed"]], "seconds\n")
}

## add a tissue class category
all_summary_data$gtex_tissue_class <- gtex_category_df$Class[match(all_summary_data$tissue, gtex_category_df$coloc_match)]
## and reorder
all_summary_data <- all_summary_data[,c(1,2,11,3:10)]

## write this out in summarized form
write.table(all_summary_data, paste0(outdir, '/tables/', outprefix, '_gtex_coloc_summaries.txt'), quote=F, sep="\t", row.names=F)

## ## to read this in directly:
## all_summary_data <- read.table(paste0(outdir, '/tables/', outprefix, '_gtex_coloc_summaries.txt'), header=T, sep="\t", quote="")

## make histograms for each of the different hypotheses by tag region
if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_H0_prob_hist_by_tag_region'), height_ratio=1.5, width_ratio = 1.5)
print(ggplot(all_summary_data, aes(x=PP.H0.abf, fill=tag_region)) +
    geom_histogram(binwidth=0.01) + scale_x_continuous(limits=c(-0.02, 1.02), breaks=seq(0, 1, by=0.05)) +
    facet_wrap(~ tag_region, scales="free_y", ncol=3, drop=FALSE) +
    ggtitle("Histograms of H0 (no causal variant) probability across tag regions, GTEx") + 
    theme_bw() + xlab("Probability of H0 (no causal variant)") + ylab("Count") +
    theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_text(size=25),
          title=element_text(size=25),
          plot.title=element_text(hjust=0.5)))
dev.off()
}

if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_H1_prob_hist_by_tag_region'), height_ratio=1.5, width_ratio = 1.5)
print(ggplot(all_summary_data, aes(x=PP.H1.abf, fill=tag_region)) +
    geom_histogram(binwidth=0.01) + scale_x_continuous(limits=c(-0.02, 1.02), breaks=seq(0, 1, by=0.05)) +
    facet_wrap(~ tag_region, scales="free_y", ncol=3, drop=FALSE) +
    ggtitle("Histograms of H1 (GWAS causal variant) probability across tag regions, GTEx") + 
    theme_bw() + xlab("Probability of H1 (GWAS causal variant)") + ylab("Count") +
    theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_text(size=25),
          title=element_text(size=25),
          plot.title=element_text(hjust=0.5)))
dev.off()
}

if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_H2_prob_hist_by_tag_region'), height_ratio=1.5, width_ratio = 1.5)
print(ggplot(all_summary_data, aes(x=PP.H2.abf, fill=tag_region)) +
    geom_histogram(binwidth=0.01) + scale_x_continuous(limits=c(-0.02, 1.02), breaks=seq(0, 1, by=0.05)) +
    facet_wrap(~ tag_region, scales="free_y", ncol=3, drop=FALSE) +
    ggtitle("Histograms of H2 (eQTL causal variant) probability across tag regions, GTEx") + 
    theme_bw() + xlab("Probability of H2 (eQTL causal variant)") + ylab("Count") +
    theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_text(size=25),
          title=element_text(size=25),
          plot.title=element_text(hjust=0.5)))
dev.off()
}

if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_H3_prob_hist_by_tag_region'), height_ratio=1.5, width_ratio = 1.5)
print(ggplot(all_summary_data, aes(x=PP.H3.abf, fill=tag_region)) +
    geom_histogram(binwidth=0.01) + scale_x_continuous(limits=c(-0.02, 1.02), breaks=seq(0, 1, by=0.05)) +
    facet_wrap(~ tag_region, scales="free_y", ncol=3, drop=FALSE) +
    ggtitle("Histograms of H3 (unshared causal variant) probability across tag regions, GTEx") + 
    theme_bw() + xlab("Probability of H3 (unshared causal variant)") + ylab("Count") +
    theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_text(size=25),
          title=element_text(size=25),
          plot.title=element_text(hjust=0.5)))
dev.off()
}

if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_H4_prob_hist_by_tag_region'), height_ratio=1.5, width_ratio = 1.5)
print(ggplot(all_summary_data, aes(x=PP.H4.abf, fill=tag_region)) +
    geom_histogram(binwidth=0.01) + scale_x_continuous(limits=c(-0.02, 1.02), breaks=seq(0, 1, by=0.05)) +
    facet_wrap(~ tag_region, scales="free_y", ncol=3, drop=FALSE) +
    ggtitle("Histograms of H4 (shared causal variant) probability across tag regions, GTEx") + 
    theme_bw() + xlab("Probability of H4 (shared causal variant)") + ylab("Count") +
    theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_text(size=25),
          title=element_text(size=25),
          plot.title=element_text(hjust=0.5)))
dev.off()
}

if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_H4_highest_prob_hist_by_tag_region'), height_ratio=1.5, width_ratio = 1.5)
print(ggplot(all_summary_data, aes(x=PP.H4.abf, fill=tag_region)) +
    geom_histogram(binwidth=0.01) + scale_x_continuous(limits=c(0.5, 1), breaks=seq(0.5, 1, by=0.05)) +
    facet_wrap(~ tag_region, scales="free_y", ncol=3, drop=FALSE) +
    ggtitle("Histograms of H4 (shared causal variant) probability across tag regions, GTEx") + 
    theme_bw() + xlab("Probability of H4 (shared causal variant)") + ylab("Count") +
    theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_text(size=25),
          title=element_text(size=25),
          plot.title=element_text(hjust=0.5)))
dev.off()
}

## also do this split by tissue
if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_H0_prob_hist_by_tissue'), height_ratio=1.5, width_ratio = 2.5)
print(ggplot(all_summary_data, aes(x=PP.H0.abf, fill=tissue)) +
    geom_histogram(binwidth=0.01) + scale_x_continuous(limits=c(-0.02, 1.02), breaks=seq(0, 1, by=0.05)) +
    facet_wrap(~ tissue, scales="free_y", ncol=5, drop=FALSE) +
    ggtitle("Histograms of H0 (no causal variant) probability across tissues") + 
    theme_bw() + xlab("Probability of H0 (no causal variant)") + ylab("Count") +
    theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_text(size=20),
          title=element_text(size=25),
          plot.title=element_text(hjust=0.5)))
dev.off()
}

if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_H1_prob_hist_by_tissue'), height_ratio=1.5, width_ratio = 2.5)
print(ggplot(all_summary_data, aes(x=PP.H1.abf, fill=tissue)) +
    geom_histogram(binwidth=0.01) + scale_x_continuous(limits=c(-0.02, 1.02), breaks=seq(0, 1, by=0.05)) +
    facet_wrap(~ tissue, scales="free_y", ncol=5, drop=FALSE) +
    ggtitle("Histograms of H1 (GWAS causal variant) probability across tissues") + 
    theme_bw() + xlab("Probability of H1 (GWAS causal variant)") + ylab("Count") +
    theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_text(size=20),
          title=element_text(size=25),
          plot.title=element_text(hjust=0.5)))
dev.off()
}

if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_H2_prob_hist_by_tissue'), height_ratio=1.5, width_ratio = 2.5)
print(ggplot(all_summary_data, aes(x=PP.H2.abf, fill=tissue)) +
    geom_histogram(binwidth=0.01) + scale_x_continuous(limits=c(-0.02, 1.02), breaks=seq(0, 1, by=0.05)) +
    facet_wrap(~ tissue, scales="free_y", ncol=5, drop=FALSE) +
    ggtitle("Histograms of H2 (eQTL causal variant) probability across tissues") + 
    theme_bw() + xlab("Probability of H2 (eQTL causal variant)") + ylab("Count") +
    theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_text(size=20),
          title=element_text(size=25),
          plot.title=element_text(hjust=0.5)))
dev.off()
}

if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_H3_prob_hist_by_tissue'), height_ratio=1.5, width_ratio = 2.5)
print(ggplot(all_summary_data, aes(x=PP.H3.abf, fill=tissue)) +
    geom_histogram(binwidth=0.01) + scale_x_continuous(limits=c(-0.02, 1.02), breaks=seq(0, 1, by=0.05)) +
    facet_wrap(~ tissue, scales="free_y", ncol=5, drop=FALSE) +
    ggtitle("Histograms of H3 (unshared causal variant) probability across tissues") + 
    theme_bw() + xlab("Probability of H3 (unshared causal variant)") + ylab("Count") +
    theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_text(size=20),
          title=element_text(size=25),
          plot.title=element_text(hjust=0.5)))
dev.off()
}

if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_H4_prob_hist_by_tissue'), height_ratio=1.5, width_ratio = 2.5)
print(ggplot(all_summary_data, aes(x=PP.H4.abf, fill=tissue)) +
    geom_histogram(binwidth=0.01) + scale_x_continuous(limits=c(-0.02, 1.02), breaks=seq(0, 1, by=0.05)) +
    facet_wrap(~ tissue, scales="free_y", ncol=5, drop=FALSE) +
    ggtitle("Histograms of H4 (shared causal variant) probability across tissues") + 
    theme_bw() + xlab("Probability of H4 (shared causal variant)") + ylab("Count") +
    theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_text(size=20),
          title=element_text(size=25),
          plot.title=element_text(hjust=0.5)))
dev.off()
}

if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_H4_highest_prob_hist_by_tissue'), height_ratio=1.5, width_ratio = 2.5)
print(ggplot(all_summary_data, aes(x=PP.H4.abf, fill=tissue)) +
    geom_histogram(binwidth=0.01) +
    scale_x_continuous(limits=c(0.5, 1), breaks=seq(0.5, 1, by=0.05)) +
    facet_wrap(~ tissue, scales="free_y", ncol=5, drop=FALSE) +
    ggtitle("Histograms of H4 (shared causal variant) probability across tissues") + 
    theme_bw() + xlab("Probability of H4 (shared causal variant)") + ylab("Count") +
    theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_text(size=20),
          title=element_text(size=25),
          plot.title=element_text(hjust=0.5)))
dev.off()
}

## now make a single histogram looking at the distributions of all hypotheses together
## need to melt the data to do this
melted_summary_data <- melt(all_summary_data, id.vars=1:6, variable.name="hypothesis", value.name="probability")

if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_all_hypotheses_prob_density'))
print(ggplot(melted_summary_data, aes(x=probability, fill=hypothesis, color=hypothesis)) +
    geom_density(alpha=0.5) + scale_x_continuous(limits=c(-0.02, 1.02), breaks=seq(0, 1, by=0.05)) +
    scale_fill_brewer(palette="Set1") +
    scale_colour_brewer(palette="Set1") + 
    ggtitle("Combined density plot of all hypotheses, GTEx") + 
    theme_bw() + xlab("Probability of hypothesis") + ylab("Density") +
    theme(legend.position="bottom", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15),
          title=element_text(size=25), legend.text=element_text(size=20), 
          plot.title=element_text(hjust=0.5)))
dev.off()
}

## -----------------------------------------------------------------------------
## 5. Compare GTEx COLOC hits with top GWAS enhancer overlaps and eQTL effect direction
## -----------------------------------------------------------------------------
## use the colocalization threshold parameter
top_coloc_hits <- all_summary_data[all_summary_data$PP.H4.abf >= coloc_h4_thresh,]
nrow(top_coloc_hits)

## write out the unique genes for pathway analysis
write.table(sort(unique(top_coloc_hits$eqtl_gene_name)), paste0(outdir, '/tables/', outprefix, '_gtex_coloc_all_top_genes.', coloc_h4_thresh, '_thresh.txt'), quote=F, sep="\t", row.names=F, col.names=F)
## also write out the full file
write.table(top_coloc_hits, paste0(outdir, '/tables/', outprefix, '_gtex_coloc_top_signals.', coloc_h4_thresh, '_thresh.txt'), quote=F, sep="\t", row.names=F, col.names=T)

cat(nrow(unique(top_coloc_hits[,c("tissue", "gtex_tissue_class", "eqtl_gene_name", "eqtl_gene_id")])), "unique tissue-target gene comparisons with P(H_4) >=", coloc_h4_thresh, "\n")

cat(nrow(unique(top_coloc_hits[,c("tissue", "gtex_tissue_class", "eqtl_gene_name", "eqtl_gene_id")])), "unique tissue-target gene comparisons with P(H_4) >=", coloc_h4_thresh, "\n", file=summary_file, append=T)

## if there are no signals, just exit here
if(nrow(top_coloc_hits) == 0) {
    cat("No colocalized signals found, exiting!\n")
    cat("No colocalized signals found, exiting!\n", file=summary_file, append=T)    
} else {

## ---- table building without row-by-row rbind() ----
## The loops below used to grow each table with X <- rbind(X, one_row), which copies the whole table (and
## re-merges every factor's levels) on every row: minutes on thousands of rows, and quadratic in the number
## of colocalized SNPs. They now collect rows in a list, or look all rows up at once. Column types matter:
## under R 3.6 cbind() turned text into factors whose levels run in order of first appearance, and later
## summaries sort by those levels, so as_level_factor() keeps exactly that.
bind_rows <- function(rows) {
    if(length(rows) == 0L) return(data.frame(stringsAsFactors = F))
    as.data.frame(data.table::rbindlist(rows))
}
as_level_factor <- function(x) factor(x, levels=unique(x))
## motif_tables: for each row of `hits`, the HOMER motifs overlapping SNP snps[i]. Returns the summary
## (one row per hit, motif fields joined by ";") and the long form (one row per hit x motif).
motif_tables <- function(hits, snps, motifs, long_cols) {
    snps <- as.character(snps); idx <- split(seq_len(nrow(motifs)), motifs$rsID)[snps]
    n <- lengths(idx); uniq <- unique(snps[n > 0]); ui <- idx[match(uniq, snps)]
    txt <- function(col, f=identity) {
        v <- vapply(ui, function(k) paste(f(motifs[[col]][k]), collapse=";"), "")
        as_level_factor(ifelse(n > 0, v[match(snps, uniq)], "NA"))
    }
    chr <- vapply(ui, function(k) paste(unique(motifs$chr[k]), collapse=";"), "")
    summary <- cbind(hits, num_motif_hits=as.numeric(n),
        motif_chr=as_level_factor(ifelse(n > 0, chr[match(snps, uniq)], "NA")),
        motif_starts=txt("motif_start"), motif_ends=txt("motif_end"), tfs=txt("tf_name"),
        log_odds_scores=txt("log_odds_score"), strands=txt("strand"), relative_snp_pos=txt("relative_snp_pos"),
        ref_pwms=txt("ref_pwm"), alt_pwms=txt("alt_pwm"), delta_pwms=txt("delta_pwm"),
        rounded_delta_pwms=txt("delta_pwm", function(x) round(x, digits=2)),
        ref_probs=txt("ref_prob"), alt_probs=txt("alt_prob"), motif_seqs=txt("motif_seq"))
    long <- if(any(n > 0)) cbind(hits[rep(seq_along(n), n), long_cols], motifs[unlist(idx, use.names=FALSE),])
            else data.frame(stringsAsFactors = F)
    list(summary=summary, long=long)
}
## eqtl_effects: adds the directly-overlapping eQTL's effect to each hit (SNP + tissue + gene). A hit with
## several matches is reported and left out, as before.
eqtl_effects <- function(hits, snps, eqtls) {
    key <- function(snp, tissue, gene) paste(snp, tissue, gene, sep="\r")
    want <- key(snps, hits$tissue, hits$eqtl_gene_name); have <- key(eqtls$rsID, eqtls$tissue, eqtls$gene_name)
    count <- tabulate(match(have, unique(want)), length(unique(want)))[match(want, unique(want))]
    for(i in which(count > 1))
        cat("There were multiple hits for SNP", as.character(snps[i]), "tissue", as.character(hits$tissue[i]), "and gene", as.character(hits$eqtl_gene_name[i]), "\n")
    cbind(hits, eqtls[match(want, have), c("beta", "t_stat", "se", "p_value")])[count <= 1,]
}

{
enh_start_time <- proc.time()

## read in the FANTOM5 and roadmap enhancer hits
fantom5_overlap_f <- paste0(param_ref[['outdir']], '/analysis_results/fantom5_overlap/tables/', param_ref[['outprefix']], "_", r2_thresh, "_ld_cutoff_snps_within_", dist_thresh, "_locus_", param_ref[['enhancer_locus_window']], "bp_window_uniq_fantom5_overlap_snps.txt")
fantom5_enh_overlaps <- read.table(fantom5_overlap_f, header=T, sep="\t", quote="", as.is=T)

roadmap_overlap_f <- paste0(param_ref[['outdir']], '/analysis_results/roadmap_chromHMM/tables/', param_ref[['outprefix']], "_", r2_thresh, "_ld_cutoff_snps_within_", dist_thresh, "_uniq_chromHMM_enh_snps.txt")
roadmap_enh_overlaps <- read.table(roadmap_overlap_f, header=T, sep="\t", quote="", as.is=T)

## now for each of the most colocalized hits, figure out if the top SNP is in one of these
## datasets.  we want to store all this information: which SNP, which tag region, which eQTL
## dataset and target gene, etc
top_rows <- list()
## also make one to store more variants, accounting for some amount (coloc_abf_thresh) of the
## individual SNP probability
expanded_rows <- list()

## the per-SNP tables of the colocalized pairs: parse only the 4 columns used here, in parallel
coloc_hit_files <- paste0(outdir, '/tables/gtex_coloc/', top_coloc_hits$tag_region, '/', top_coloc_hits$tissue,
                          '/', top_coloc_hits$eqtl_gene_name, '_', top_coloc_hits$eqtl_gene_id, '_full_results.txt')
coloc_hit_data <- mclapply(coloc_hit_files, function(f) {
    hdr <- strsplit(readLines(f, n=1), "\t", fixed=T)[[1]]
    cls <- rep("NULL", length(hdr)); cls[hdr %in% c("V.df2", "z.df2", "SNP.PP.H4")] <- "numeric"; cls[hdr == "rsID"] <- NA
    read.table(f, header=T, sep="\t", quote="", as.is=T, colClasses=cls)
}, mc.cores=COLOC_CORES)
if(any(vapply(coloc_hit_data, function(x) is.null(x) || inherits(x, "try-error"), logical(1))))
    stop("could not read the detailed results of a colocalized pair")

## enhancer annotation of one SNP, worked out once per SNP (the same SNPs recur across genes and tissues).
## Up to 2026-12-19 the FANTOM5 columns here were filled from the Roadmap hits (a copy-paste slip in the
## original script), so tables of the expanded SNP set made before then always say 0 FANTOM5 tissues.
snp_enh_cache <- new.env()
snp_enhancers <- function(this_rsid) {
    if(!is.null(hit <- snp_enh_cache[[this_rsid]])) return(hit)
    f5_hits <- fantom5_enh_overlaps[fantom5_enh_overlaps$rsID==this_rsid,]
    hmm_hits <- roadmap_enh_overlaps[roadmap_enh_overlaps$rsID==this_rsid,]
    f5_tag_name_cols <- which(colnames(f5_hits) %in% c("tag_name", "tag_no_rsid"))
    f5_hits <- unique(f5_hits[,-f5_tag_name_cols])
    hmm_tag_name_cols <- which(colnames(hmm_hits) %in% c("tag_name", "tag_no_rsid"))
    hmm_hits <- unique(hmm_hits[,-hmm_tag_name_cols])
    if(nrow(hmm_hits) > 1) stop("Too many Roadmap entries for SNP ", this_rsid)
    f5_tissues <- unique(f5_hits$enh_source); f5_classes <- unique(f5_hits$enh_class)
    has_f5 <- nrow(f5_hits) > 0; has_hmm <- nrow(hmm_hits) == 1
    pick <- function(have, value, none) if(have) value else none
    hit <- data.frame(
        num_f5_tissues=pick(has_f5, length(f5_tissues), 0), f5_tissues=pick(has_f5, paste(f5_tissues, collapse=","), "None"),
        num_f5_tissue_classes=pick(has_f5, length(f5_classes), 0), f5_tissue_classes=pick(has_f5, paste(f5_classes, collapse=","), "None"),
        num_hmm_tissues=pick(has_hmm, hmm_hits$num_hmm_tissues, 0), hmm_tissues=pick(has_hmm, hmm_hits$hmm_tissues, "None"),
        num_hmm_enh_states=pick(has_hmm, hmm_hits$num_hmm_enh_states, 0), hmm_enh_states=pick(has_hmm, hmm_hits$hmm_enh_states, "None"),
        num_hmm_classes=pick(has_hmm, hmm_hits$num_hmm_classes, 0), hmm_classes=pick(has_hmm, hmm_hits$hmm_classes, "None"),
        stringsAsFactors=T)
    snp_enh_cache[[this_rsid]] <- hit
    hit
}

for(i in seq(nrow(top_coloc_hits))) {
    ## this starts out as just a row of the coloc data but is supplemented
    this_comparison <- top_coloc_hits[i,]
    ## save the original row, for the expanded SNP set analysis
    this_orig_comparison <- this_comparison

    this_coloc_data <- coloc_hit_data[[i]]
    
    ## get the best SNP for the summary data frame. start by ordering all the probabilities
    indiv_snp_prob_order <- order(this_coloc_data$SNP.PP.H4, decreasing=T)

    top_causal_snp_data <- this_coloc_data[indiv_snp_prob_order[1],]
    top_causal_snp_rsid <- top_causal_snp_data$rsID
    eqtl_z_score <- top_causal_snp_data$z.df2
    eqtl_variance <- top_causal_snp_data$V.df2
    
    ## store this SNP, its ABF, and eQTL statistics including Z score, variance, and beta
    this_comparison <- cbind(this_comparison, top_coloc_snp=top_causal_snp_rsid,
                             max_coloc_prob=max(this_coloc_data$SNP.PP.H4),
                             eqtl_z_score=eqtl_z_score,
                             eqtl_variance=eqtl_variance,
                             eqtl_beta=eqtl_z_score * sqrt(eqtl_variance))

    ## also get the set of SNPs responsible for at least 50% of the probability
    ## to do this, calculate the cumulative sum of the ordered probabilities
    snp_cumsum_values <- cumsum(this_coloc_data$SNP.PP.H4[indiv_snp_prob_order])
    ## get the SNP set, enough to get 0.5 probability
    snp_set_idx <- indiv_snp_prob_order[1:(sum(snp_cumsum_values <= coloc_abf_thresh)+1)]
    
    top_causal_snp_set <- this_coloc_data$rsID[snp_set_idx]
    expanded_snp_data <- this_coloc_data[snp_set_idx,] 
    
    ## -----------------------------
    ## first do the analysis against the single top SNP
    top_causal_f5_hits <- fantom5_enh_overlaps[fantom5_enh_overlaps$rsID==top_causal_snp_rsid,]
    top_causal_hmm_hits <- roadmap_enh_overlaps[roadmap_enh_overlaps$rsID==top_causal_snp_rsid,]

    ## because we may have one variant in several tag regions, only look at the unique variants
    f5_tag_name_cols <- which(colnames(top_causal_f5_hits) %in% c("tag_name", "tag_no_rsid"))
    top_causal_f5_hits <- unique(top_causal_f5_hits[,-f5_tag_name_cols])
    
    hmm_tag_name_cols <- which(colnames(top_causal_hmm_hits) %in% c("tag_name", "tag_no_rsid"))
    top_causal_hmm_hits <- unique(top_causal_hmm_hits[,-hmm_tag_name_cols])
    
    if(nrow(top_causal_f5_hits) > 0) {
        if(PRINT_MSGS) {
            cat("Shared causal SNP", top_causal_snp_rsid, "for", as.character(this_comparison$eqtl_gene_name), "eQTL in GTEx",
                as.character(this_comparison$tissue), "in", as.character(this_comparison$tag_region),
                "region found to overlap FANTOM5 enhancer\n")
        }
        ## store information about the fantom5 overlaps
        all_f5_tissues <- unique(top_causal_f5_hits$enh_source)
        all_f5_classes <- unique(top_causal_f5_hits$enh_class)

        ## look for class overlap
        f5_consistent_classes <- "None"
        if(any(all_f5_classes==this_comparison$gtex_tissue_class)) {
            if(PRINT_MSGS) {            
                cat("GTEx tissue category", this_comparison$gtex_tissue_class, "is consistent with FANTOM5 overlap\n")
            }
        }
        
        this_comparison <- cbind(this_comparison, num_f5_tissues=length(all_f5_tissues), f5_tissues=paste(all_f5_tissues, collapse=","), num_f5_tissue_classes=length(all_f5_classes), f5_tissue_classes=paste(all_f5_classes, collapse=","))
    } else {
        ## fill in with negative data
        this_comparison <- cbind(this_comparison, num_f5_tissues=0, f5_tissues="None", num_f5_tissue_classes=0, f5_tissue_classes="None")        
    }
        
    if(nrow(top_causal_hmm_hits)==1) {
        if(PRINT_MSGS) {
            cat("Shared causal SNP", top_causal_snp_rsid, "for", as.character(this_comparison$eqtl_gene_name), "eQTL in",
                as.character(this_comparison$tissue), "in", as.character(this_comparison$tag_region),
                "region found to overlap Roadmap enhancer\n")
        }

        ## look for class overlap
        all_hmm_classes <- strsplit(top_causal_hmm_hits$hmm_classes, ",")[[1]]
        if(any(all_hmm_classes==this_comparison$gtex_tissue_class)) {
            if(PRINT_MSGS) {
                cat("GTEx tissue category", this_comparison$gtex_tissue_class, "is consistent with Roadmap overlap\n")
            }
        }

        ## store information about the roadmap overlaps (this one is easier because it's
        ## already computed)        
        this_comparison <- cbind(this_comparison, num_hmm_tissues=top_causal_hmm_hits$num_hmm_tissues, hmm_tissues=top_causal_hmm_hits$hmm_tissues, num_hmm_enh_states=top_causal_hmm_hits$num_hmm_enh_states, hmm_enh_states=top_causal_hmm_hits$hmm_enh_states, num_hmm_classes=top_causal_hmm_hits$num_hmm_classes, hmm_classes=top_causal_hmm_hits$hmm_classes)
    } else if(nrow(top_causal_hmm_hits) > 1) {
        ## check this just for debugging
        cat("Too many Roadmap entries for SNP", top_causal_snp_rsid, "\n")
    } else {
        this_comparison <- cbind(this_comparison, num_hmm_tissues=0, hmm_tissues="None", num_hmm_enh_states=0, hmm_enh_states="None", num_hmm_classes=0, hmm_classes="None")        
    }

    top_rows[[i]] <- this_comparison

    ## -----------------------------    
    ## now go through the full set of overlapping SNPs and check for enhancer hits    
    ## store all of these SNPs with their ABFs in a new data structure (which gets modified
    ## later and then incorporated row by row into top_coloc_enh_overlaps.expanded)
    this_expanded_comparison <- cbind(this_orig_comparison[rep(1, length(top_causal_snp_set)),],
                                      num_prob_expanded_snps=length(top_causal_snp_set),
                                      high_coloc_snp=top_causal_snp_set,
                                      coloc_snp_prob=this_coloc_data$SNP.PP.H4[snp_set_idx],
                                      eqtl_z_score=expanded_snp_data$z.df2,
                                      eqtl_variance=expanded_snp_data$V.df2,
                                      eqtl_beta=expanded_snp_data$z.df2*sqrt(expanded_snp_data$V.df2))

    expanded_rows[[i]] <- cbind(this_expanded_comparison, bind_rows(lapply(top_causal_snp_set, snp_enhancers)))
}
top_coloc_enh_overlaps <- bind_rows(top_rows)
top_coloc_enh_overlaps.expanded <- bind_rows(expanded_rows)

## add a column for whether there is enhancer overlap or not
top_coloc_enh_overlaps$any_enh_overlap <- ifelse(top_coloc_enh_overlaps$num_f5_tissues > 0 | top_coloc_enh_overlaps$num_hmm_tissues > 0, "yes", "no")
## also add a column for whether the GTEx tissue category is found in roadmap or fantom5
top_coloc_enh_overlaps$f5_category_match <- ifelse(mapply(grepl, pattern=top_coloc_enh_overlaps$gtex_tissue_class, x=top_coloc_enh_overlaps$f5_tissue_classes), "yes", "no")
top_coloc_enh_overlaps$hmm_category_match <- ifelse(mapply(grepl, pattern=top_coloc_enh_overlaps$gtex_tissue_class, x=top_coloc_enh_overlaps$hmm_classes), "yes", "no")
## finally, add a column to describe the three levels: enhancer overlap without tissue match, with tissue match, and no enhancer overlap
top_coloc_enh_overlaps$enh_levels <- with(top_coloc_enh_overlaps, ifelse(any_enh_overlap=="no", "no_overlap", ifelse(f5_category_match=="yes" | hmm_category_match=="yes", "tiss_match", "tiss_non_match")))

write.table(top_coloc_enh_overlaps, paste0(outdir, '/tables/', outprefix, '_gtex_coloc_enh_overlaps.txt'), quote=F, sep="\t", row.names=F)

## do the same thing for the expanded data
## add a column for whether there is enhancer overlap or not
top_coloc_enh_overlaps.expanded$any_enh_overlap <- ifelse(top_coloc_enh_overlaps.expanded$num_f5_tissues > 0 | top_coloc_enh_overlaps.expanded$num_hmm_tissues > 0, "yes", "no")
## also add a column for whether the GTEx tissue category is found in roadmap or fantom5
top_coloc_enh_overlaps.expanded$f5_category_match <- ifelse(mapply(grepl, pattern=top_coloc_enh_overlaps.expanded$gtex_tissue_class, x=top_coloc_enh_overlaps.expanded$f5_tissue_classes), "yes", "no")
top_coloc_enh_overlaps.expanded$hmm_category_match <- ifelse(mapply(grepl, pattern=top_coloc_enh_overlaps.expanded$gtex_tissue_class, x=top_coloc_enh_overlaps.expanded$hmm_classes), "yes", "no")
## use these new columns to describe another convenient column for summarizing the tissue matches
top_coloc_enh_overlaps.expanded$enh_levels <- with(top_coloc_enh_overlaps.expanded, ifelse(any_enh_overlap=="no", "no_overlap", ifelse(f5_category_match=="yes" | hmm_category_match=="yes", "tiss_match", "tiss_non_match")))

write.table(top_coloc_enh_overlaps.expanded, paste0(outdir, '/tables/', outprefix, '_gtex_coloc_enh_overlaps.', coloc_abf_thresh, '_thresh_expanded.txt'), quote=F, sep="\t", row.names=F)

cat("Enhancer overlap analysis took", (proc.time() - enh_start_time)[["elapsed"]], "seconds\n")
}

## check how many match up
cat(sum(unique(top_coloc_enh_overlaps$top_coloc_snp) %in% ld_stats_df$rsID), "out of",
    length(unique(top_coloc_enh_overlaps$top_coloc_snp)),
    "unique max colocalized SNPs match up with INFERNO SNPs\n")
cat(sum(unique(top_coloc_enh_overlaps$top_coloc_snp) %in% ld_stats_df$rsID), "out of",
    length(unique(top_coloc_enh_overlaps$top_coloc_snp)),
    "unique max colocalized SNPs match up with INFERNO SNPs\n", file=summary_file, append=T)

cat(sum(unique(top_coloc_enh_overlaps.expanded$high_coloc_snp) %in% ld_stats_df$rsID), "out of",
    length(unique(top_coloc_enh_overlaps.expanded$high_coloc_snp)),
    "unique high colocalized SNPs in", coloc_abf_thresh, "expanded set match up with INFERNO SNPs\n")
cat(sum(unique(top_coloc_enh_overlaps.expanded$high_coloc_snp) %in% ld_stats_df$rsID), "out of",
    length(unique(top_coloc_enh_overlaps.expanded$high_coloc_snp)),
    "unique high colocalized SNPs in", coloc_abf_thresh, "expanded set match up with INFERNO SNPs\n", file=summary_file, append=T)

## -----------------------------
## do some visualizations of the single max coloc SNP overlaps
## start with histograms of the maximum colocalization probabilities
if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_max_coloc_snp_prob_hist_by_tag_region'), height_ratio=1.5, width_ratio = 1.5)
print(ggplot(top_coloc_enh_overlaps, aes(x=max_coloc_prob, fill=tag_region)) +
    geom_histogram(binwidth=0.01) +
    scale_x_continuous(limits=c(-0.02, 1.02), breaks=seq(0, 1, by=0.05)) +
    facet_wrap(~ tag_region, scales="free_y", ncol=3, drop=FALSE) +
    ggtitle("Histograms of maximum SNP causal probability across tag regions, GTEx") + 
    theme_bw() + xlab("Highest probability of SNP being causal") + ylab("Count") +
    theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_text(size=25),
          title=element_text(size=25),
          plot.title=element_text(hjust=0.5)))
dev.off()
}

## now look at the distributions split by annotation overlap
## set the factor levels to get the plots in the right order
top_coloc_enh_overlaps$enh_levels <- factor(top_coloc_enh_overlaps$enh_levels, levels=c("no_overlap", "tiss_non_match", "tiss_match"), ordered=T)

## look at the individual SNP probability distributions by enhancer overlap and tag region
if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_max_coloc_snp_prob_distributions_by_enh_overlap_and_tag_region'), height_ratio=1.5, width_ratio=1.5)
print(ggplot(top_coloc_enh_overlaps, aes(x=enh_levels, y=max_coloc_prob, color=enh_levels)) +
    geom_boxplot() +
    facet_wrap(~ tag_region, ncol=3, drop=FALSE) + 
    ggtitle("Distributions of maximum SNP causal probability, GTEx") + 
    theme_bw() + xlab("Type of enhancer overlap") + ylab("Individual SNP ABFs") +
    theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_text(size=25),
          legend.text = element_text(size=15), legend.title=element_text(size=25),
          axis.title=element_text(size=25),
          plot.title=element_text(hjust=0.5, size=20)))
dev.off()
}

## same thing, but collapsed across tag regions
if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_max_coloc_snp_prob_distributions_by_enh_overlap'))
print(ggplot(top_coloc_enh_overlaps, aes(x=enh_levels, y=max_coloc_prob, color=enh_levels)) +
    geom_boxplot() + geom_jitter(height=0, shape=23, alpha=0.6) +
    ggtitle("Distributions of maximum SNP causal probability across tag regions, GTEx") + 
    theme_bw() + xlab("Type of enhancer overlaps") + ylab("Individual SNP ABFs") +
    theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_text(size=25),
          legend.text = element_text(size=15), legend.title=element_text(size=25),
          axis.title=element_text(size=25),
          plot.title=element_text(hjust=0.5, size=20)))
dev.off()
}

## next, summarize the counts of highly colocalized SNPs in each region, whether they overlap an enhancer, and whether the category matches or not
tag_region_enh_count_summary <- ddply(top_coloc_enh_overlaps, .(tag_region), summarize,
                                      num_coloc_hits = length(tag_region),
                                      enh_overlap_hits = sum(any_enh_overlap=="yes"),
                                      enh_non_overlap_hits = sum(any_enh_overlap=="no"),
                                      enh_tiss_match = sum(f5_category_match=="yes" | hmm_category_match=="yes"),
                                      enh_tiss_non_match = sum(any_enh_overlap=="yes" & f5_category_match=="no" & hmm_category_match=="no"))

## add in 0 counts for the regions we did not observe (if any)
all_regions <- unique(all_summary_data$tag_region)
if(sum(!(all_regions %in% tag_region_enh_count_summary$tag_region)) > 0) {
    tag_region_enh_count_summary <- rbind(tag_region_enh_count_summary,
                                          data.frame(tag_region=all_regions[!(all_regions %in% tag_region_enh_count_summary$tag_region)], num_coloc_hits=0, enh_overlap_hits=0, enh_non_overlap_hits=0, enh_tiss_match=0, enh_tiss_non_match=0))
}
    
## now melt this down into the three categories we care about
melted_enh_count_summ <- melt(tag_region_enh_count_summary, id.vars="tag_region", measure.vars=c("enh_tiss_non_match", "enh_tiss_match", "enh_non_overlap_hits"), value.name="count")

melted_enh_count_summ$variable <- factor(melted_enh_count_summ$variable, levels=c("enh_non_overlap_hits", "enh_tiss_non_match", "enh_tiss_match"), ordered=T)

if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_coloc_enh_overlaps_barplot'))
print(ggplot(melted_enh_count_summ, aes(x=tag_region, y=count, fill=variable)) +
    scale_fill_manual(
        labels=c("enh_tiss_match"="Enhancer overlaps with consistent tissue class", "enh_tiss_non_match"="Enhancer overlaps without consistent tissue class", "enh_non_overlap_hits"="Colocalization hits without enhancer overlap"),
        values=c("enh_tiss_match"="#B3112E", "enh_tiss_non_match"="darkred", "enh_non_overlap_hits"="gray20")) + 
    xlab("Tag region") + ylab("Number of SNP - eQTL comparisons") + theme_bw() +
    ggtitle("Enhancer analysis of colocalized SNPs") + 
    geom_bar(stat="identity", position="stack") +
    guides(fill=guide_legend(nrow=3, title="")) + 
    theme(legend.position="bottom", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_text(size=25),
          title=element_text(size=25), legend.text=element_text(size=20), 
          plot.title=element_text(hjust=0.5)))
dev.off()
}

## eQTL effect direction analysis for the unexpanded set
## number of positive and negative hits
table(ifelse(top_coloc_enh_overlaps$eqtl_beta > 0, "positive", "negative"))

## now plot beta distributions across tag regions
if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_coloc_eqtl_beta_dists_across_tag_regions'))
print(ggplot(top_coloc_enh_overlaps, aes(x=tag_region, y=eqtl_beta, color=eqtl_beta, fill=tag_region)) + 
xlab("Tag region") + ylab("eQTL beta value") + theme_bw() +
ggtitle("COLOC eQTL beta distributions across tag regions for top ABF SNPs") + 
geom_point() + geom_violin(alpha=0.5) + geom_hline(color="red", yintercept=0, linetype=3) + 
theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
      axis.text.y = element_text(size=15), strip.text=element_blank(),
      title=element_text(size=15), 
      plot.title=element_text(size=20, hjust=0.5)))
dev.off()
}

## now plot Z-score distributions across tag regions
if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_coloc_eqtl_zscore_dists_across_tag_regions'))
print(ggplot(top_coloc_enh_overlaps, aes(x=tag_region, y=eqtl_z_score, color=eqtl_z_score, fill=tag_region)) + 
xlab("Tag region") + ylab("eQTL Z score") + theme_bw() +
ggtitle("COLOC eQTL Z score distributions across tag regions for top ABF SNPs") + 
geom_point() + geom_violin(alpha=0.5) + geom_hline(color="red", yintercept=0, linetype=3) + 
theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
      axis.text.y = element_text(size=15), strip.text=element_blank(),
      title=element_text(size=15), 
      plot.title=element_text(size=20, hjust=0.5)))
dev.off()
}

## variance distributions across tag regions
if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_coloc_eqtl_variance_dists_across_tag_regions'))
print(ggplot(top_coloc_enh_overlaps, aes(x=tag_region, y=eqtl_variance, color=eqtl_variance, fill=tag_region)) + 
xlab("Tag region") + ylab("eQTL variance") + theme_bw() +
ggtitle("COLOC eQTL variance distributions across tag regions for top ABF SNPs") + 
geom_point() + geom_violin(alpha=0.5) + 
theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
      axis.text.y = element_text(size=15), strip.text=element_blank(),
      title=element_text(size=15), 
      plot.title=element_text(size=20, hjust=0.5)))
dev.off()
}

## -----------------------------
## next look at the expanded dataset
## first we want histograms of the number of SNPs for comparison by tag region
max_snp_set_size <- max(top_coloc_enh_overlaps.expanded$num_prob_expanded_snps)

if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_num_snps_to_', coloc_abf_thresh, '_thresh_by_tag_region'), height_ratio=1.5, width_ratio = 1.5)
print(ggplot(unique(top_coloc_enh_overlaps.expanded[,c("tag_region", "tissue", "eqtl_gene_name", "num_prob_expanded_snps")]), aes(x=num_prob_expanded_snps, fill=tag_region)) +
    geom_histogram(binwidth=1) +
    scale_x_continuous(breaks=seq(0, max_snp_set_size, by=ifelse(max_snp_set_size > 50, 10, 2))) +
    facet_wrap(~ tag_region, scales="free_y", ncol=3, drop=FALSE) +
    ggtitle(paste("Histograms of numbers of SNPs to reach", coloc_abf_thresh, "probability")) + 
    theme_bw() + xlab("Number of SNPs to reach probability threshold") + ylab("Number of GTEx - GWAS comparisons") +
    theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_text(size=25),
          title=element_text(size=25),
          plot.title=element_text(hjust=0.5)))
dev.off()
}

## set the factor levels to get the plots in the right order
top_coloc_enh_overlaps.expanded$enh_levels <- factor(top_coloc_enh_overlaps.expanded$enh_levels, levels=c("no_overlap", "tiss_non_match", "tiss_match"), ordered=T)

## look at the individual SNP probability distributions by enhancer overlap and tag region
if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_snp_abf_distributions_by_enh_overlap_and_tag_region_', coloc_abf_thresh, '_prob_thresh'), height_ratio=1.5, width_ratio=1.5)
print(ggplot(top_coloc_enh_overlaps.expanded, aes(x=enh_levels, y=coloc_snp_prob, color=enh_levels)) +
    geom_boxplot() +
    facet_wrap(~ tag_region, ncol=3, drop=FALSE) + 
    ggtitle(paste("Distributions of SNP ABFs, expanded to", coloc_abf_thresh, "probability, GTEx")) + 
    theme_bw() + xlab("Type of enhancer overlap") + ylab("Individual SNP ABFs") +
    theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_text(size=25),
          legend.text = element_text(size=15), legend.title=element_text(size=25),
          axis.title=element_text(size=25),
          plot.title=element_text(hjust=0.5, size=20)))
dev.off()
}

## same thing, but collapsed across tag regions
if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_snp_abf_distributions_by_enh_overlap_', coloc_abf_thresh, '_prob_thresh'))
print(ggplot(top_coloc_enh_overlaps.expanded, aes(x=enh_levels, y=coloc_snp_prob, color=enh_levels)) +
    geom_boxplot() + geom_jitter(height=0, shape=23, alpha=0.6) +
    ggtitle(paste("Distributions of SNP ABFs across tag regions\nexpanded to", coloc_abf_thresh, "probability, GTEx")) + 
    theme_bw() + xlab("Type of enhancer overlaps") + ylab("Individual SNP ABFs") +
    theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_text(size=25),
          legend.text = element_text(size=15), legend.title=element_text(size=25),
          axis.title=element_text(size=25),
          plot.title=element_text(hjust=0.5, size=20)))
dev.off()
}

## next, summarize the counts of highly colocalized SNPs in each region, whether they overlap an enhancer, and whether the category matches or not
expanded_tag_region_enh_count_summary <- ddply(top_coloc_enh_overlaps.expanded, .(tag_region), summarize,
                                               num_uniq_snp_comparisons = length(tag_region),
                                               enh_overlap_hits = sum(any_enh_overlap=="yes"),
                                               enh_non_overlap_hits = sum(any_enh_overlap=="no"),
                                               enh_tiss_match = sum(f5_category_match=="yes" | hmm_category_match=="yes"),
                                               enh_tiss_non_match = sum(any_enh_overlap=="yes" & f5_category_match=="no" & hmm_category_match=="no"))

## add in 0 counts for the regions we did not observe
if(sum(!(all_regions %in% expanded_tag_region_enh_count_summary$tag_region)) > 0) {
    expanded_tag_region_enh_count_summary <- rbind(expanded_tag_region_enh_count_summary,
                                                   data.frame(tag_region=all_regions[!(all_regions %in% expanded_tag_region_enh_count_summary$tag_region)], num_uniq_snp_comparisons=0, enh_overlap_hits=0, enh_non_overlap_hits=0, enh_tiss_match=0, enh_tiss_non_match=0))
}
    
## now melt this down into the three categories we care about
melted_expanded_enh_count_summ <- melt(expanded_tag_region_enh_count_summary, id.vars="tag_region", measure.vars=c("enh_tiss_non_match", "enh_tiss_match", "enh_non_overlap_hits"), value.name="count")

melted_expanded_enh_count_summ$variable <- factor(melted_expanded_enh_count_summ$variable, levels=c("enh_non_overlap_hits", "enh_tiss_non_match", "enh_tiss_match"), ordered=T)

if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_coloc_enh_overlaps_barplot_', coloc_abf_thresh, '_prob_thresh'))
print(ggplot(melted_expanded_enh_count_summ, aes(x=tag_region, y=count, fill=variable)) +
    scale_fill_manual(
        labels=c("enh_tiss_match"="Enhancer overlaps with consistent tissue class", "enh_tiss_non_match"="Enhancer overlaps without consistent tissue class", "enh_non_overlap_hits"="Colocalization hits without enhancer overlap"),
        values=c("enh_tiss_match"="#B3112E", "enh_tiss_non_match"="darkred", "enh_non_overlap_hits"="gray20")) + 
    xlab("Tag region") + ylab("Number of SNP - eQTL comparisons") + theme_bw() +
    ggtitle(paste("Enhancer overlaps of colocalized SNPs expanded to", coloc_abf_thresh, "probability, GTEx")) + 
    geom_bar(stat="identity", position="stack") +
    guides(fill=guide_legend(nrow=3, title="")) + 
    theme(legend.position="bottom", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_text(size=25),
          title=element_text(size=15), legend.text=element_text(size=20), 
          plot.title=element_text(hjust=0.5)))
dev.off()
}

## eQTL effect direction analysis for the expanded set
## check whether the eQTLs in each comparison line up or not:
expanded_eqtl_info <- ddply(top_coloc_enh_overlaps.expanded, .(tag_region, tissue, gtex_tissue_class, eqtl_gene_name), summarize, positive_betas = sum(eqtl_beta > 0, na.rm=T), negative_betas = sum(eqtl_beta < 0, na.rm=T))

cat(sum(with(expanded_eqtl_info, positive_betas > 0 & negative_betas > 0)),
    "of", nrow(expanded_eqtl_info), "ABF-expanded sets have variants with different beta directions\n")
cat("Of the rest,", sum(with(expanded_eqtl_info, positive_betas > 0 & negative_betas==0)), "are all positive and",
    sum(with(expanded_eqtl_info, positive_betas==0 & negative_betas > 0)), "are all negative\n")

## now plot beta distributions across comparisons, for the full set of comparisons
if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_coloc_eqtl_beta_dists_', coloc_abf_thresh, '_prob_thresh'), height_ratio=3.0, width_ratio=1.5)
print(ggplot(top_coloc_enh_overlaps.expanded,
             aes(x=paste(tissue, eqtl_gene_name, tag_region, sep=";"),
                 y=eqtl_beta, color=eqtl_beta)) +
xlab("Tissue; target gene; tag region") + ylab("eQTL beta values") + theme_bw() +
ggtitle(paste("COLOC eQTL beta distributions, expanded to", coloc_abf_thresh, "probability")) + 
geom_point() + geom_hline(color="red", yintercept=0, linetype=3) + coord_flip() + 
facet_grid(tag_region ~ ., scales="free", space="free") +
theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
      axis.text.y = element_text(size=15), strip.text=element_blank(),
      title=element_text(size=15), 
      plot.title=element_text(size=20, hjust=0.5)))
dev.off()
}

## now plot z-score distributions across comparisons, for the full set of comparisons
if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_coloc_eqtl_zscore_dists_', coloc_abf_thresh, '_prob_thresh'), height_ratio=3.0, width_ratio=1.5)
print(ggplot(top_coloc_enh_overlaps.expanded,
             aes(x=paste(tissue, eqtl_gene_name, tag_region, sep=";"),
                 y=eqtl_z_score, color=eqtl_z_score)) +
xlab("Tissue; target gene; tag region") + ylab("eQTL Z scores") + theme_bw() +
ggtitle(paste("COLOC eQTL Z score distributions, expanded to", coloc_abf_thresh, "probability")) + 
geom_point() + geom_hline(color="red", yintercept=0, linetype=3) + coord_flip() + 
facet_grid(tag_region ~ ., scales="free", space="free") +
theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
      axis.text.y = element_text(size=15), strip.text=element_blank(),
      title=element_text(size=15), 
      plot.title=element_text(size=20, hjust=0.5)))
dev.off()
}

## now plot variance distributions across comparisons, for the full set of comparisons
if(MAKE_PLOTS){
make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_coloc_eqtl_variance_dists_', coloc_abf_thresh, '_prob_thresh'), height_ratio=3.0, width_ratio=1.5)
print(ggplot(top_coloc_enh_overlaps.expanded,
             aes(x=paste(tissue, eqtl_gene_name, tag_region, sep=";"),
                 y=eqtl_variance, color=eqtl_variance)) +
xlab("Tissue; target gene; tag region") + ylab("eQTL variance") + theme_bw() +
ggtitle(paste("COLOC eQTL variance distributions, expanded to", coloc_abf_thresh, "probability")) + 
geom_point() + coord_flip() + 
facet_grid(tag_region ~ ., scales="free", space="free") +
theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
      axis.text.y = element_text(size=15), strip.text=element_blank(),
      title=element_text(size=15), 
      plot.title=element_text(size=20, hjust=0.5)))
dev.off()
}

## make the same plots for just the relevant tissue categories
if(sum(top_coloc_enh_overlaps.expanded$gtex_tissue_class %in% relevant_classes) > 0) {
    ## plot beta distributions across comparisons
if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_coloc_relevant_class_eqtl_beta_dists_', coloc_abf_thresh, '_prob_thresh'), height_ratio=1.5, width_ratio=1.5)
    print(ggplot(top_coloc_enh_overlaps.expanded[top_coloc_enh_overlaps.expanded$gtex_tissue_class %in% relevant_classes,],
                 aes(x=paste(tissue, eqtl_gene_name, tag_region, sep=";"),
                     y=eqtl_beta, color=eqtl_beta)) +
    xlab("Tissue; target gene; tag region") + ylab("eQTL beta values") + theme_bw() +
    ggtitle(paste("COLOC eQTL beta distributions, expanded to", coloc_abf_thresh, "probability\n",
                  "Only comparisons in", paste(relevant_classes, collapse=", "))) + 
    geom_point() + geom_hline(color="red", yintercept=0, linetype=3) + coord_flip() + 
    facet_grid(tag_region ~ ., scales="free", space="free") +
    theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_blank(),
          title=element_text(size=15), 
          plot.title=element_text(size=20, hjust=0.5)))
    dev.off()
}

    ## now plot z-score distributions across comparisons, for the full set of comparisons
if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_coloc_relevant_class_eqtl_zscore_dists_', coloc_abf_thresh, '_prob_thresh'), height_ratio=1.5, width_ratio=1.5)
    print(ggplot(top_coloc_enh_overlaps.expanded[top_coloc_enh_overlaps.expanded$gtex_tissue_class %in% relevant_classes,],
                 aes(x=paste(tissue, eqtl_gene_name, tag_region, sep=";"),
                     y=eqtl_z_score, color=eqtl_z_score)) +
    xlab("Tissue; target gene; tag region") + ylab("eQTL Z scores") + theme_bw() +
    ggtitle(paste("COLOC eQTL Z score distributions, expanded to", coloc_abf_thresh, "probability\n",
                  "Only comparisons in", paste(relevant_classes, collapse=", "))) +
    geom_point() + geom_hline(color="red", yintercept=0, linetype=3) + coord_flip() + 
    facet_grid(tag_region ~ ., scales="free", space="free") +
    theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_blank(),
          title=element_text(size=15), 
          plot.title=element_text(size=20, hjust=0.5)))
    dev.off()
}

    ## now plot variance distributions across comparisons
if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_coloc_relevant_class_eqtl_variance_dists_', coloc_abf_thresh, '_prob_thresh'), height_ratio=1.5, width_ratio=1.5)
    print(ggplot(top_coloc_enh_overlaps.expanded[top_coloc_enh_overlaps.expanded$gtex_tissue_class %in% relevant_classes,],
                 aes(x=paste(tissue, eqtl_gene_name, tag_region, sep=";"),
                     y=eqtl_variance, color=eqtl_variance)) +
    xlab("Tissue; target gene; tag region") + ylab("eQTL variance") + theme_bw() +
    ggtitle(paste("COLOC eQTL variance distributions, expanded to", coloc_abf_thresh, "probability\n",
                  "Only comparisons in", paste(relevant_classes, collapse=", "))) +
    geom_point() + coord_flip() + 
    facet_grid(tag_region ~ ., scales="free", space="free") +
    theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_blank(),
          title=element_text(size=15), 
          plot.title=element_text(size=20, hjust=0.5)))
    dev.off()
}
}

## -----------------------------------------------------------------------------
## 6. Compare GTEx COLOC hits with motif disruptions
## -----------------------------------------------------------------------------
## require PWM disruption calculations
if(check_param(param_ref, "homer_motif_pwm_file") & check_param(param_ref, "homer_motif_seq_file")) {
    cat("Comparing GTEx COLOC hits with HOMER motif disruptions\n")
    ## read in the overlap data
    homer_pwm_f <- paste0(param_ref[['outdir']], '/analysis_results/homer_motif_overlap/tables/', param_ref[['outprefix']], "_", r2_thresh, "_ld_cutoff_snps_within_", dist_thresh, "_homer_motif_overlaps.txt")

    homer_pwm_overlaps <- read.table(homer_pwm_f, header=T, sep="\t", quote="", as.is=T)

    ## -----------------------------------    
    ## start with the single top colocalized SNP data
    ## -----------------------------------
    ## we want to add this information in summarized form to the enhancer overlap table but
    ## also have a file with all the unique motif overlaps in separate rows, so make two data
    ## frames
    ## create an indexing vector for the non-enhancer columns of the DF
    non_enh_cols <- colnames(top_coloc_enh_overlaps) %in% colnames(top_coloc_hits) |
        colnames(top_coloc_enh_overlaps) %in% c("top_coloc_snp", "max_coloc_prob")
    ## TODO: only use unique SNPs across tag regions here..
    this_motifs <- motif_tables(top_coloc_enh_overlaps, top_coloc_enh_overlaps$top_coloc_snp, homer_pwm_overlaps, non_enh_cols)
    top_coloc_enh_motif_overlaps <- this_motifs$summary
    top_coloc_motif_overlaps <- this_motifs$long

    ## add a column to easily describe the now 6 different levels: the 3 enhancer levels X
    ## having any motif hits or not
    top_coloc_enh_motif_overlaps$motif_levels <- with(top_coloc_enh_motif_overlaps,
        ## if we have a motif hit, deal with that
        ifelse(num_motif_hits > 0, ifelse(enh_levels=="no_overlap", "motif_no_enh",
                                   ifelse(enh_levels=="tiss_non_match", "motif_non_tiss_match", "motif_tiss_match")),
        ## otherwise, no motif hit
        ifelse(enh_levels=="no_overlap", "no_motif_no_enh",
               ifelse(enh_levels=="tiss_non_match", "no_motif_non_tiss_match", "no_motif_tiss_match"))))
    
    ## write these out
    write.table(top_coloc_enh_motif_overlaps, paste0(outdir, '/tables/', outprefix, '_gtex_coloc_enh_motif_overlap_summary.txt'), quote=F, sep="\t", row.names=F)

    write.table(top_coloc_motif_overlaps, paste0(outdir, '/tables/', outprefix, '_gtex_coloc_motif_overlaps.txt'), quote=F, sep="\t", row.names=F)
    
    ## now look at the individual SNP probability distributions
    ## set the factor levels to get the plots in the right order
    top_coloc_enh_motif_overlaps$motif_levels <- factor(top_coloc_enh_motif_overlaps$motif_levels, levels=c("no_motif_no_enh", "no_motif_non_tiss_match", "no_motif_tiss_match", "motif_no_enh", "motif_non_tiss_match", "motif_tiss_match"), ordered=T)
    ## make another factor so that i can facet on motif ovelrap
    top_coloc_enh_motif_overlaps$motif_overlap <- factor(ifelse(top_coloc_enh_motif_overlaps$num_motif_hits > 0, "TFBS", "no TFBS"))
    
    ## look at the individual SNP probability distributions by enhancer overlap and tag region
if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_max_coloc_snp_prob_distributions_by_enh_motif_overlap_and_tag_region'), height_ratio=1.5, width_ratio=1.5)
    print(ggplot(top_coloc_enh_motif_overlaps, aes(x=motif_levels, y=max_coloc_prob, color=motif_levels)) +
        geom_boxplot() +
        facet_wrap(~ tag_region, ncol=3, drop=FALSE) + 
        ggtitle("Distributions of maximum SNP causal probability, GTEx") + 
        theme_bw() + xlab("Type of motif and enhancer overlap") + ylab("Individual SNP ABFs") +
        theme(legend.position="none", axis.text.x=element_text(angle=90, hjust=1, size=15),
              axis.text.y = element_text(size=15), strip.text=element_text(size=25),
              legend.text = element_text(size=15), legend.title=element_text(size=25),
              axis.title=element_text(size=25),
              plot.title=element_text(hjust=0.5, size=20)))
    dev.off()
}

    ## same thing, but collapsed across tag regions
    ## make two plots for this: one with motif facets, and one straight one
    ## this one is not faceted
if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_max_coloc_snp_prob_distributions_by_enh_motif_overlap'))
    print(ggplot(top_coloc_enh_motif_overlaps, aes(x=motif_levels, y=max_coloc_prob, color=motif_levels)) +
        geom_boxplot() + geom_jitter(height=0, shape=23, alpha=0.6) +
        ggtitle("Distributions of maximum SNP causal probability across tag regions, GTEx") + 
        theme_bw() + xlab("Type of motif and enhancer overlaps") + ylab("Individual SNP ABFs") +
        theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
              axis.text.y = element_text(size=15), strip.text=element_text(size=25),
              legend.text = element_text(size=15), legend.title=element_text(size=25),
              axis.title=element_text(size=25),
              plot.title=element_text(hjust=0.5, size=20)))
    dev.off()    
}
    
    ## this one has facets
if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_max_coloc_snp_prob_distributions_by_enh_motif_overlap_motif_facet'))
    print(ggplot(top_coloc_enh_motif_overlaps, aes(x=enh_levels, y=max_coloc_prob, color=enh_levels)) +
        geom_boxplot() + geom_jitter(height=0, shape=23, alpha=0.6) +
        ggtitle("Distributions of maximum SNP causal probability across tag regions, GTEx") +
        scale_color_manual(values=c("tiss_match"="#B3112E", "tiss_non_match"="darkred", "no_overlap"="gray20")) +
        scale_x_discrete(breaks=c("no_overlap", "tiss_non_match", "tiss_match"), labels=c("No enhancer overlap", "Inconsistent tissue class", "Consistent tissue class")) +
        facet_grid(motif_overlap ~ ., scales="free") +           
        theme_bw() + xlab("Type of enhancer overlaps") + ylab("Individual SNP ABFs") +
        theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
              axis.text.y = element_text(size=15), strip.text=element_text(size=25),
              legend.text = element_text(size=15), legend.title=element_text(size=25),
              axis.title=element_text(size=25),
              plot.title=element_text(hjust=0.5, size=20)))
    dev.off()    
}
    
    ## now make a summary barplot split by tag region and whether there is a motif hit or not
    tag_region_motif_enh_summary <- ddply(top_coloc_enh_motif_overlaps, .(tag_region), function(x) {
        motif_hits <- x[x$num_motif_hits > 0,]
        non_motif_hits <- x[x$num_motif_hits==0,]

        ## summarize the characteristics of the motif hits
        motif_hit_summary <- data.frame(
            num_coloc_hits = nrow(motif_hits),
            enh_overlap_hits = sum(motif_hits$any_enh_overlap=="yes"),
            enh_non_overlap_hits = sum(motif_hits$any_enh_overlap=="no"),
            enh_tiss_match = sum(motif_hits$f5_category_match=="yes" |
                motif_hits$hmm_category_match=="yes"),
            enh_tiss_non_match = sum(motif_hits$any_enh_overlap=="yes" &
                motif_hits$f5_category_match=="no" & motif_hits$hmm_category_match=="no"))
        
        ## summarize the characteristics of the non-motif hits
        non_motif_hit_summary <- data.frame(
            num_coloc_hits = nrow(non_motif_hits),
            enh_overlap_hits = sum(non_motif_hits$any_enh_overlap=="yes"),
            enh_non_overlap_hits = sum(non_motif_hits$any_enh_overlap=="no"),
            enh_tiss_match = sum(non_motif_hits$f5_category_match=="yes" |
                non_motif_hits$hmm_category_match=="yes"),
            enh_tiss_non_match = sum(non_motif_hits$any_enh_overlap=="yes" &
                non_motif_hits$f5_category_match=="no" & non_motif_hits$hmm_category_match=="no"))

        return(rbind(cbind(hit_motif="motif_overlap", motif_hit_summary),
                     cbind(hit_motif="no_motif_overlap", non_motif_hit_summary)))
    })

    ## add in 0 counts for the regions we did not observe
    if(sum(!(all_regions %in% tag_region_motif_enh_summary$tag_region)) > 0) {
        tag_region_motif_enh_summary <- rbind(tag_region_motif_enh_summary,
                                              data.frame(tag_region=all_regions[!(all_regions %in% tag_region_motif_enh_summary$tag_region)], hit_motif="motif_overlap", num_coloc_hits=0, enh_overlap_hits=0, enh_non_overlap_hits=0, enh_tiss_match=0, enh_tiss_non_match=0),
                                              data.frame(tag_region=all_regions[!(all_regions %in% tag_region_motif_enh_summary$tag_region)], hit_motif="no_motif_overlap", num_coloc_hits=0, enh_overlap_hits=0, enh_non_overlap_hits=0, enh_tiss_match=0, enh_tiss_non_match=0))
    }
    
    ## write this summary table out
    write.table(tag_region_motif_enh_summary, paste0(outdir, '/tables/', outprefix, '_gtex_coloc_motif_enh_tag_region_summary.txt'), quote=F, sep="\t", row.names=F)
    
    ## melt this down
    melted_enh_motif_summ <- melt(tag_region_motif_enh_summary, id.vars=c("tag_region", "hit_motif"), measure.vars=c("enh_tiss_non_match", "enh_tiss_match", "enh_non_overlap_hits"), value.name="count")

    melted_enh_motif_summ$variable <- factor(melted_enh_motif_summ$variable, levels=c("enh_non_overlap_hits", "enh_tiss_non_match", "enh_tiss_match"), ordered=T)

if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_coloc_enh_and_motif_overlaps_barplot'), height_ratio=1.5)
    print(ggplot(melted_enh_motif_summ, aes(x=tag_region, y=count, fill=variable)) +
        scale_fill_manual(
            labels=c("enh_tiss_match"="Enhancer overlaps with consistent tissue class", "enh_tiss_non_match"="Enhancer overlaps without consistent tissue class", "enh_non_overlap_hits"="Colocalization hits without enhancer overlap"),
            values=c("enh_tiss_match"="#B3112E", "enh_tiss_non_match"="darkred", "enh_non_overlap_hits"="gray20")) + 
    xlab("Tag region") + ylab("Number of SNP - eQTL comparisons") + theme_bw() +
    ggtitle("Enhancer and motif analysis of GTEx-colocalized SNPs") + 
    geom_bar(stat="identity", position="stack") +
    guides(fill=guide_legend(nrow=3, title="")) +
    facet_wrap(~hit_motif, nrow=2, scales="free") +     
    theme(legend.position="bottom", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_text(size=25),
          title=element_text(size=15), legend.text=element_text(size=20), 
          plot.title=element_text(hjust=0.5)))
    dev.off()
}
    
    ## -----------------------------------    
    ## next do the expanded SNP set
    ## -----------------------------------
    ## the same two tables for the expanded set
    non_enh_cols.expanded <- colnames(top_coloc_enh_overlaps.expanded) %in% colnames(top_coloc_hits) |
        colnames(top_coloc_enh_overlaps.expanded) %in% c("num_prob_expanded_snps", "high_coloc_snp", "coloc_snp_prob")
    this_motifs <- motif_tables(top_coloc_enh_overlaps.expanded, top_coloc_enh_overlaps.expanded$high_coloc_snp, homer_pwm_overlaps, non_enh_cols.expanded)
    top_coloc_enh_motif_overlaps.expanded <- this_motifs$summary
    top_coloc_motif_overlaps.expanded <- this_motifs$long

    ## add a column to easily describe the now 6 different levels: the 3 enhancer levels X
    ## having any motif hits or not
    top_coloc_enh_motif_overlaps.expanded$motif_levels <- with(top_coloc_enh_motif_overlaps.expanded,
        ## if we have a motif hit, deal with that
        ifelse(num_motif_hits > 0, ifelse(enh_levels=="no_overlap", "motif_no_enh",
                                   ifelse(enh_levels=="tiss_non_match", "motif_non_tiss_match", "motif_tiss_match")),
        ## otherwise, no motif hit
        ifelse(enh_levels=="no_overlap", "no_motif_no_enh",
               ifelse(enh_levels=="tiss_non_match", "no_motif_non_tiss_match", "no_motif_tiss_match"))))

    ## also add a column for the 'relevant class' enhancer overlaps
    top_coloc_enh_motif_overlaps.expanded$relevant_class_enh_levels <- with(top_coloc_enh_motif_overlaps.expanded,
        ## check for a concordant hit in a relevant class, otherwise just use the existing enh_levels
        ifelse(enh_levels=="tiss_match", ifelse(gtex_tissue_class %in% relevant_classes, "relevant_tiss_match", "irrelevant_tiss_match"), as.character(enh_levels)))
    
    top_coloc_enh_motif_overlaps.expanded$relevant_class_enh_levels <- factor(top_coloc_enh_motif_overlaps.expanded$relevant_class_enh_levels, levels=c("no_overlap", "tiss_non_match", "irrelevant_tiss_match", "relevant_tiss_match"), ordered=T)

    ## finally add a column for the 'relevant class' enhancer and motif overlaps
    top_coloc_enh_motif_overlaps.expanded$relevant_class_enh_motif_levels <- with(top_coloc_enh_motif_overlaps.expanded,
        ## check for a concordant hit in a relevant class, otherwise just use the existing motif levels
        ## need to do this for both motif and non-motif hits
        ifelse(motif_levels=="motif_tiss_match", ifelse(gtex_tissue_class %in% relevant_classes, "motif_relevant_tiss_match", "motif_irrelevant_tiss_match"), ifelse(motif_levels=="no_motif_tiss_match", ifelse(gtex_tissue_class %in% relevant_classes, "no_motif_relevant_tiss_match", "no_motif_irrelevant_tiss_match"), as.character(motif_levels))))   

    top_coloc_enh_motif_overlaps.expanded$relevant_class_enh_motif_levels <- factor(top_coloc_enh_motif_overlaps.expanded$relevant_class_enh_motif_levels, levels=c("no_motif_no_enh", "no_motif_non_tiss_match", "no_motif_irrelevant_tiss_match", "no_motif_relevant_tiss_match", "motif_no_enh", "motif_non_tiss_match", "motif_irrelevant_tiss_match", "motif_relevant_tiss_match"), ordered=T)
    
    ## write these out
    write.table(top_coloc_enh_motif_overlaps.expanded, paste0(outdir, '/tables/', outprefix, '_gtex_coloc_enh_motif_overlap_summary.', coloc_abf_thresh, '_thresh_expanded.txt'), quote=F, sep="\t", row.names=F)

    write.table(top_coloc_motif_overlaps.expanded, paste0(outdir, '/tables/', outprefix, '_gtex_coloc_motif_overlaps.', coloc_abf_thresh, '_thresh_expanded.txt'), quote=F, sep="\t", row.names=F)

    ## now look at the individual SNP probability distributions
    ## set the factor levels to get the plots in the right order
    top_coloc_enh_motif_overlaps.expanded$motif_levels <- factor(top_coloc_enh_motif_overlaps.expanded$motif_levels, levels=c("no_motif_no_enh", "no_motif_non_tiss_match", "no_motif_tiss_match", "motif_no_enh", "motif_non_tiss_match", "motif_tiss_match"), ordered=T)
    ## make another factor so that i can facet on motif ovelrap
    top_coloc_enh_motif_overlaps.expanded$motif_overlap <- factor(ifelse(top_coloc_enh_motif_overlaps.expanded$num_motif_hits > 0, "TFBS", "no TFBS"))

    ## do statistical comparisons of the ABF distributions by enhancer overlap
    ## this is just looking at the enhancer level, without motifs
    enh_levels_with_data <- levels(top_coloc_enh_motif_overlaps.expanded$relevant_class_enh_levels)[table(top_coloc_enh_motif_overlaps.expanded$relevant_class_enh_levels) > 0]

    if(length(enh_levels_with_data) > 1) {
        relevant_class_abf_tests <- do.call(rbind, apply(combn(enh_levels_with_data, m=2),
                                  2, function(x) {
                                      wilcox_res <- with(top_coloc_enh_motif_overlaps.expanded, wilcox.test(coloc_snp_prob[relevant_class_enh_levels==x[1]], coloc_snp_prob[relevant_class_enh_levels==x[2]], alternative="two.sided"))
                                      cond1_size <- sum(top_coloc_enh_motif_overlaps.expanded$relevant_class_enh_levels==x[1])
                                      cond2_size <- sum(top_coloc_enh_motif_overlaps.expanded$relevant_class_enh_levels==x[2])

                                      return(data.frame(lev1=x[1], lev2=x[2],
                                                        cond1_size=cond1_size, cond2_size=cond2_size,
                                                        test_stat=wilcox_res[['statistic']],
                                                        p.value=wilcox_res[['p.value']],
                                                        null.value=wilcox_res[['null.value']],
                                                        alternative=wilcox_res[['alternative']],
                                                        method=wilcox_res[['method']]))
                                  }))
        ## write out these statistics
        write.table(relevant_class_abf_tests, paste0(outdir, '/tables/', outprefix, '_gtex_coloc_relevant_class_enh_abf_statistics.', coloc_abf_thresh, '_thresh_expanded.txt'), quote=F, sep="\t", row.names=F)

    ## also write them out as matrices
    write.table(acast(relevant_class_abf_tests, lev1 ~ lev2, value.var="p.value"),
                paste0(outdir, '/tables/', outprefix, '_gtex_coloc_relevant_class_enh_abf_statistics_matrix.', coloc_abf_thresh, '_thresh_expanded.txt'), quote=F, sep="\t", row.names=T, col.names=T)      
    }
    
    ## next do the comparison also considering motif levels
    enh_motif_levels_with_data <- levels(top_coloc_enh_motif_overlaps.expanded$relevant_class_enh_motif_levels)[table(top_coloc_enh_motif_overlaps.expanded$relevant_class_enh_motif_levels) > 0]

    if(length(enh_motif_levels_with_data) > 1) {
        motif_relevant_class_abf_tests <- do.call(rbind,
            apply(combn(enh_motif_levels_with_data, m=2),
                                  2, function(x) {
                                      wilcox_res <- with(top_coloc_enh_motif_overlaps.expanded, wilcox.test(coloc_snp_prob[relevant_class_enh_motif_levels==x[1]], coloc_snp_prob[relevant_class_enh_motif_levels==x[2]], alternative="two.sided"))

                                      cond1_size <- sum(top_coloc_enh_motif_overlaps.expanded$relevant_class_enh_motif_levels==x[1])
                                      cond2_size <- sum(top_coloc_enh_motif_overlaps.expanded$relevant_class_enh_motif_levels==x[2])

                                      return(data.frame(lev1=x[1], lev2=x[2],
                                                        cond1_size=cond1_size, cond2_size=cond2_size,
                                                        test_stat=wilcox_res[['statistic']],
                                                        p.value=wilcox_res[['p.value']],
                                                        null.value=wilcox_res[['null.value']],
                                                        alternative=wilcox_res[['alternative']],
                                                        method=wilcox_res[['method']]))
                                  }))
        
        write.table(motif_relevant_class_abf_tests, paste0(outdir, '/tables/', outprefix, '_gtex_coloc_motif_relevant_class_enh_abf_statistics.', coloc_abf_thresh, '_thresh_expanded.txt'), quote=F, sep="\t", row.names=F)

        write.table(acast(motif_relevant_class_abf_tests, lev1 ~ lev2, value.var="p.value"),
                    paste0(outdir, '/tables/', outprefix, '_gtex_coloc_motif_relevant_class_enh_abf_statistics_matrix.', coloc_abf_thresh, '_thresh_expanded.txt'), quote=F, sep="\t", row.names=T, col.names=T)

    }
        
    ## just compare having a motif hit or not:
    if(sum(top_coloc_enh_motif_overlaps.expanded$num_motif_hits > 0) > 0 & sum(top_coloc_enh_motif_overlaps.expanded$num_motif_hits==0) > 0) {
        motif_abf_test_result <- with(top_coloc_enh_motif_overlaps.expanded, wilcox.test(coloc_snp_prob[num_motif_hits > 0], coloc_snp_prob[num_motif_hits==0], alternative="two.sided"))
        num_motif_hits <- sum(top_coloc_enh_motif_overlaps.expanded$num_motif_hits > 0)
        num_non_motif_hits <- sum(top_coloc_enh_motif_overlaps.expanded$num_motif_hits==0)
        
        write.table(data.frame(num_motif_hits=num_motif_hits,
                               num_non_motif_hits=num_non_motif_hits,
                               test_stat=motif_abf_test_result[['statistic']],
                               p.value=motif_abf_test_result[['p.value']],
                               null.value=motif_abf_test_result[['null.value']],
                               alternative=motif_abf_test_result[['alternative']],
                               method=motif_abf_test_result[['method']]),
                    paste0(outdir, '/tables/', outprefix, '_gtex_coloc_motif_relevant_class_motif_vs_no_motif_abf_statistics.', coloc_abf_thresh, '_thresh_expanded.txt'), quote=F, sep="\t", row.names=F)
    }
        
    ## look at the individual SNP probability distributions by enhancer overlap and tag region
if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_snp_abf_distributions_by_enh_motif_overlap_and_tag_region_', coloc_abf_thresh, '_prob_thresh'), height_ratio=1.5, width_ratio=1.5)
    print(ggplot(top_coloc_enh_motif_overlaps.expanded, aes(x=motif_levels, y=coloc_snp_prob, color=motif_levels)) +
        geom_boxplot() +
        facet_wrap(~ tag_region, ncol=3, drop=FALSE) + 
        ggtitle(paste("Distributions of SNP ABFs, expanded to", coloc_abf_thresh, "probability, GTEx")) + 
        theme_bw() + xlab("Type of motif and enhancer overlap") + ylab("Individual SNP ABFs") +
        theme(legend.position="none", axis.text.x=element_text(angle=90, hjust=1, size=15),
              axis.text.y = element_text(size=15), strip.text=element_text(size=25),
              legend.text = element_text(size=15), legend.title=element_text(size=25),
              axis.title=element_text(size=25),
              plot.title=element_text(hjust=0.5, size=20)))
    dev.off()
}

    ## same thing, but collapsed across tag regions
if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_snp_abf_distributions_by_enh_motif_overlap_', coloc_abf_thresh, '_prob_thresh'))
    print(ggplot(top_coloc_enh_motif_overlaps.expanded, aes(x=enh_levels, y=coloc_snp_prob, color=enh_levels)) +
        geom_boxplot() + geom_jitter(height=0, shape=23, alpha=0.6) +
        ggtitle(paste("Distributions of SNP ABFs across tag regions\nexpanded to", coloc_abf_thresh, "probability, GTEx")) +
        scale_color_manual(values=c("tiss_match"="#B3112E", "tiss_non_match"="darkred", "no_overlap"="gray20")) +
        scale_x_discrete(breaks=c("no_overlap", "tiss_non_match", "tiss_match"), labels=c("No enhancer overlap", "Inconsistent tissue class", "Consistent tissue class")) + 
        facet_grid(motif_overlap ~ ., scales="free") + 
        theme_bw() + xlab("Type of enhancer overlaps") + ylab("Individual SNP ABFs") +
        scale_y_log10(breaks=c(0, 0.1, 0.25, 0.5, 0.75, 1.0)) + 
        theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=25),
              axis.text.y = element_text(size=20), strip.text=element_text(size=35),
              legend.text = element_text(size=25), legend.title=element_text(size=35),
              axis.title=element_text(size=35),
              plot.title=element_text(hjust=0.5, size=30)))
    dev.off()    
}

    ## also make this plot for relevant class overlaps
if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_snp_abf_distributions_by_relevant_class_enh_motif_overlap_', coloc_abf_thresh, '_prob_thresh'), height_ratio=1.5)
    print(ggplot(top_coloc_enh_motif_overlaps.expanded, aes(x=relevant_class_enh_levels, y=coloc_snp_prob, color=relevant_class_enh_levels)) +
        geom_boxplot() + geom_jitter(height=0, shape=23, alpha=0.6) +
        ggtitle(paste("Distributions of SNP ABFs across tag regions\nexpanded to", coloc_abf_thresh, "probability, GTEx")) +
          scale_color_manual(values=c("relevant_tiss_match"="red", "irrelevant_tiss_match"="firebrick3", "tiss_non_match"="darkred", "no_overlap"="gray20")) + 
        scale_x_discrete(breaks=c("no_overlap", "tiss_non_match", "irrelevant_tiss_match", "relevant_tiss_match"), labels=c("No enhancer overlap", "Enhancer in inconsistent tissue class", "Enhancer in irrelevant tissue class", paste("Enhancer in", paste0(relevant_classes, collapse=", ")))) + 
        facet_grid(motif_overlap ~ ., scales="free") + 
        theme_bw() + xlab("Type of enhancer overlaps") + ylab("Individual SNP ABFs") +
        scale_y_log10(breaks=c(0, 0.1, 0.25, 0.5, 0.75, 1.0)) + 
        theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=20),
              axis.text.y = element_text(size=20), strip.text=element_text(size=25),
              legend.text = element_text(size=25), legend.title=element_text(size=35),
              axis.title=element_text(size=35),
              plot.title=element_text(hjust=0.5, size=35)))
    dev.off()    
}
    
    ## now make a summary split by tag region and whether there is a motif hit or not
    expanded_tag_region_motif_enh_summary <- ddply(top_coloc_enh_motif_overlaps.expanded, .(tag_region), function(x) {
        motif_hits <- x[x$num_motif_hits > 0,]
        non_motif_hits <- x[x$num_motif_hits==0,]

        ## summarize the characteristics of the motif hits
        motif_hit_summary <- data.frame(
            num_coloc_hits = nrow(motif_hits),
            enh_overlap_hits = sum(motif_hits$any_enh_overlap=="yes"),
            enh_non_overlap_hits = sum(motif_hits$any_enh_overlap=="no"),
            enh_tiss_match = sum(motif_hits$f5_category_match=="yes" |
                motif_hits$hmm_category_match=="yes"),
            enh_tiss_non_match = sum(motif_hits$any_enh_overlap=="yes" &
                motif_hits$f5_category_match=="no" & motif_hits$hmm_category_match=="no"),
            ## also get high-ABF variants
            high_abf_variants = sum(motif_hits$coloc_snp_prob >= coloc_abf_thresh),
            high_abf_enh_hit = sum(motif_hits$coloc_snp_prob >= coloc_abf_thresh & motif_hits$any_enh_overlap=="yes"),
            high_abf_non_enh_hit = sum(motif_hits$coloc_snp_prob >= coloc_abf_thresh & motif_hits$any_enh_overlap=="no"),
            high_abf_tiss_match = sum(motif_hits$coloc_snp_prob >= coloc_abf_thresh & (motif_hits$f5_category_match=="yes" | motif_hits$hmm_category_match=="yes")),
            high_abf_tiss_non_match = sum(motif_hits$coloc_snp_prob >= coloc_abf_thresh & motif_hits$any_enh_overlap=="yes" & motif_hits$f5_category_match=="no" & motif_hits$hmm_category_match=="no"))
        
        ## summarize the characteristics of the non-motif hits
        non_motif_hit_summary <- data.frame(
            num_coloc_hits = nrow(non_motif_hits),
            enh_overlap_hits = sum(non_motif_hits$any_enh_overlap=="yes"),
            enh_non_overlap_hits = sum(non_motif_hits$any_enh_overlap=="no"),
            enh_tiss_match = sum(non_motif_hits$f5_category_match=="yes" |
                non_motif_hits$hmm_category_match=="yes"),
            enh_tiss_non_match = sum(non_motif_hits$any_enh_overlap=="yes" &
                non_motif_hits$f5_category_match=="no" & non_motif_hits$hmm_category_match=="no"),
            ## also get high-ABF variants
            high_abf_variants = sum(non_motif_hits$coloc_snp_prob >= coloc_abf_thresh),
            high_abf_enh_hit = sum(non_motif_hits$coloc_snp_prob >= coloc_abf_thresh & non_motif_hits$any_enh_overlap=="yes"),
            high_abf_non_enh_hit = sum(non_motif_hits$coloc_snp_prob >= coloc_abf_thresh & non_motif_hits$any_enh_overlap=="no"),
            high_abf_tiss_match = sum(non_motif_hits$coloc_snp_prob >= coloc_abf_thresh & (non_motif_hits$f5_category_match=="yes" | non_motif_hits$hmm_category_match=="yes")),
            high_abf_tiss_non_match = sum(non_motif_hits$coloc_snp_prob >= coloc_abf_thresh & non_motif_hits$any_enh_overlap=="yes" & non_motif_hits$f5_category_match=="no" & non_motif_hits$hmm_category_match=="no"))

        return(rbind(cbind(hit_motif="motif_overlap", motif_hit_summary),
                     cbind(hit_motif="no_motif_overlap", non_motif_hit_summary)))
    })

    ## add in 0 counts for the regions we did not observe
    if(sum(!(all_regions %in% expanded_tag_region_motif_enh_summary$tag_region)) > 0) {
        expanded_tag_region_motif_enh_summary <- rbind(expanded_tag_region_motif_enh_summary,
                                                       data.frame(tag_region=all_regions[!(all_regions %in% expanded_tag_region_motif_enh_summary$tag_region)], hit_motif="motif_overlap", num_coloc_hits=0, enh_overlap_hits=0, enh_non_overlap_hits=0, enh_tiss_match=0, enh_tiss_non_match=0, high_abf_variants=0, high_abf_enh_hit=0, high_abf_non_enh_hit=0, high_abf_tiss_match=0, high_abf_tiss_non_match=0),
                                                       data.frame(tag_region=all_regions[!(all_regions %in% expanded_tag_region_motif_enh_summary$tag_region)], hit_motif="no_motif_overlap", num_coloc_hits=0, enh_overlap_hits=0, enh_non_overlap_hits=0, enh_tiss_match=0, enh_tiss_non_match=0, high_abf_variants=0, high_abf_enh_hit=0, high_abf_non_enh_hit=0, high_abf_tiss_match=0, high_abf_tiss_non_match=0))
    }
        
    ## write this summary table out
    write.table(expanded_tag_region_motif_enh_summary, paste0(outdir, '/tables/', outprefix, '_gtex_coloc_motif_enh_tag_region_summary.', coloc_abf_thresh, '_thresh_expanded.txt'), quote=F, sep="\t", row.names=F)
    
    ## melt this down
    melted_expanded_enh_motif_summ <- melt(expanded_tag_region_motif_enh_summary, id.vars=c("tag_region", "hit_motif"), measure.vars=c("enh_tiss_non_match", "enh_tiss_match", "enh_non_overlap_hits"), value.name="count")

    melted_expanded_enh_motif_summ$variable <- factor(melted_expanded_enh_motif_summ$variable, levels=c("enh_non_overlap_hits", "enh_tiss_non_match", "enh_tiss_match"), ordered=T)

if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_coloc_enh_and_motif_overlaps_barplot_', coloc_abf_thresh, '_prob_thresh'), width_ratio=2.0)
    print(ggplot(melted_expanded_enh_motif_summ, aes(x=tag_region, y=count, fill=variable)) +
        scale_fill_manual(
            labels=c("enh_tiss_match"="Enhancer overlaps with consistent tissue class", "enh_tiss_non_match"="Enhancer overlaps without consistent tissue class", "enh_non_overlap_hits"="Colocalization hits without enhancer overlap"),
            values=c("enh_tiss_match"="#B3112E", "enh_tiss_non_match"="darkred", "enh_non_overlap_hits"="gray20")) + 
    xlab("Tag region") + ylab("Number of SNP - eQTL comparisons") + theme_bw() +
    ggtitle(paste("Enhancer and motif analysis of GTEx-colocalized SNPs expanded to", coloc_abf_thresh, "probability")) + 
    geom_bar(stat="identity", position="stack") +
    guides(fill=guide_legend(nrow=3, title="")) +
    facet_wrap(~hit_motif, nrow=1, scales="free") + 
    theme(legend.position="bottom", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_text(size=25),
          title=element_text(size=15), legend.text=element_text(size=20), 
          plot.title=element_text(hjust=0.5)))
    dev.off()
}

    ## make a more specific summary that checks whether the consistent tissue category is one of the ones we care about    
    expanded_relevant_class_tag_region_motif_enh_summary <- ddply(top_coloc_enh_motif_overlaps.expanded, .(tag_region), function(x) {
        motif_hits <- x[x$num_motif_hits > 0,]
        non_motif_hits <- x[x$num_motif_hits==0,]

        ## summarize the characteristics of the motif hits
        motif_hit_summary <- data.frame(
            num_coloc_hits = nrow(motif_hits),
            enh_overlap_hits = sum(motif_hits$any_enh_overlap=="yes"),
            enh_non_overlap_hits = sum(motif_hits$any_enh_overlap=="no"),
            enh_relevant_tiss_match = sum((motif_hits$f5_category_match=="yes" |
                motif_hits$hmm_category_match=="yes") &
                motif_hits$gtex_tissue_class %in% relevant_classes),
            enh_irrelevant_tiss_match = sum((motif_hits$f5_category_match=="yes" |
                motif_hits$hmm_category_match=="yes") &
                !(motif_hits$gtex_tissue_class %in% relevant_classes)),
            enh_tiss_non_match = sum(motif_hits$any_enh_overlap=="yes" &
                motif_hits$f5_category_match=="no" & motif_hits$hmm_category_match=="no"))
        
        ## summarize the characteristics of the non-motif hits
        non_motif_hit_summary <- data.frame(
            num_coloc_hits = nrow(non_motif_hits),
            enh_overlap_hits = sum(non_motif_hits$any_enh_overlap=="yes"),
            enh_non_overlap_hits = sum(non_motif_hits$any_enh_overlap=="no"),
            enh_relevant_tiss_match = sum((non_motif_hits$f5_category_match=="yes" |
                non_motif_hits$hmm_category_match=="yes") &
                non_motif_hits$gtex_tissue_class %in% relevant_classes),
            enh_irrelevant_tiss_match = sum((non_motif_hits$f5_category_match=="yes" |
                non_motif_hits$hmm_category_match=="yes") &
                !(non_motif_hits$gtex_tissue_class %in% relevant_classes)),
            enh_tiss_non_match = sum(non_motif_hits$any_enh_overlap=="yes" &
                non_motif_hits$f5_category_match=="no" & non_motif_hits$hmm_category_match=="no"))
        return(rbind(cbind(hit_motif="motif_overlap", motif_hit_summary),
                     cbind(hit_motif="no_motif_overlap", non_motif_hit_summary)))
    })

    ## add in 0 counts for the regions we did not observe
    if(sum(!(all_regions %in% expanded_relevant_class_tag_region_motif_enh_summary$tag_region)) > 0) {
        expanded_relevant_class_tag_region_motif_enh_summary <- rbind(expanded_relevant_class_tag_region_motif_enh_summary,
                                                                      data.frame(tag_region=all_regions[!(all_regions %in% expanded_relevant_class_tag_region_motif_enh_summary$tag_region)], hit_motif="motif_overlap", num_coloc_hits=0, enh_overlap_hits=0, enh_non_overlap_hits=0, enh_relevant_tiss_match=0, enh_irrelevant_tiss_match=0, enh_tiss_non_match=0),
                                                                      data.frame(tag_region=all_regions[!(all_regions %in% expanded_relevant_class_tag_region_motif_enh_summary$tag_region)], hit_motif="no_motif_overlap", num_coloc_hits=0, enh_overlap_hits=0, enh_non_overlap_hits=0, enh_relevant_tiss_match=0, enh_irrelevant_tiss_match=0, enh_tiss_non_match=0))
    }
    
    ## write this summary table out
    write.table(expanded_relevant_class_tag_region_motif_enh_summary, paste0(outdir, '/tables/', outprefix, '_gtex_coloc_motif_enh_tag_region_relevant_class_summary.', coloc_abf_thresh, '_thresh_expanded.txt'), quote=F, sep="\t", row.names=F)

    ## melt this down for motif analysis
    melted_relevant_class_expanded_enh_motif_summ <- melt(expanded_relevant_class_tag_region_motif_enh_summary, id.vars=c("tag_region", "hit_motif"), measure.vars=c("enh_tiss_non_match", "enh_relevant_tiss_match", "enh_irrelevant_tiss_match", "enh_non_overlap_hits"), value.name="count")

    melted_relevant_class_expanded_enh_motif_summ$variable <- factor(melted_relevant_class_expanded_enh_motif_summ$variable, levels=c("enh_non_overlap_hits", "enh_tiss_non_match", "enh_irrelevant_tiss_match", "enh_relevant_tiss_match"), ordered=T)

    ## make two barplots: one vertical (for paper) and one horizontal (for talks)
if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_coloc_relevant_class_enh_and_motif_overlaps_barplot_', coloc_abf_thresh, '_prob_thresh'), height_ratio=1.5)
    print(ggplot(melted_relevant_class_expanded_enh_motif_summ, aes(x=tag_region, y=count, fill=variable)) +
        scale_fill_manual(
            labels=c("enh_relevant_tiss_match"=paste("Enhancer overlaps in", paste0(relevant_classes, collapse=", ")), "enh_irrelevant_tiss_match"="Enhancer overlaps in irrelevant tissue classes", "enh_tiss_non_match"="Enhancer overlaps without consistent tissue class", "enh_non_overlap_hits"="Colocalization hits without enhancer overlap"),
            values=c("enh_relevant_tiss_match"="red", "enh_irrelevant_tiss_match"="firebrick3", "enh_tiss_non_match"="darkred", "enh_non_overlap_hits"="gray20")) + 
    xlab("Tag region") + ylab("Number of SNP - eQTL comparisons") + theme_bw() +
    ggtitle(paste("Enhancer and motif analysis of GTEx-colocalized SNPs expanded to", coloc_abf_thresh, "probability")) + 
    geom_bar(stat="identity", position="stack") +
    guides(fill=guide_legend(nrow=4, title="")) +
    facet_wrap(~factor(hit_motif, levels=c("motif_overlap", "no_motif_overlap"),
                       labels=c("Motif Overlap", "No Motif Overlap")),
                       nrow=2, scales="free") + 
    theme(legend.position="bottom", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_text(size=25),
          title=element_text(size=15), legend.text=element_text(size=20), 
          plot.title=element_text(hjust=0.5)))
    dev.off()
}

if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_coloc_relevant_class_enh_and_motif_overlaps_horizontal_barplot_', coloc_abf_thresh, '_prob_thresh'), width_ratio=1.5)
    print(ggplot(melted_relevant_class_expanded_enh_motif_summ, aes(x=tag_region, y=count, fill=variable)) +
        scale_fill_manual(
            labels=c("enh_relevant_tiss_match"=paste("Enhancer overlaps in", paste0(relevant_classes, collapse=", ")), "enh_irrelevant_tiss_match"="Enhancer overlaps in irrelevant tissue classes", "enh_tiss_non_match"="Enhancer overlaps without consistent tissue class", "enh_non_overlap_hits"="Colocalization hits without enhancer overlap"),
            values=c("enh_relevant_tiss_match"="red", "enh_irrelevant_tiss_match"="firebrick3", "enh_tiss_non_match"="darkred", "enh_non_overlap_hits"="gray20")) + 
    xlab("Tag region") + ylab("Number of SNP - eQTL comparisons") + theme_bw() +
    ggtitle(paste("Enhancer and motif analysis of GTEx-colocalized SNPs expanded to", coloc_abf_thresh, "probability")) + 
    geom_bar(stat="identity", position="stack") +
    guides(fill=guide_legend(nrow=2, title="")) +
    facet_wrap(~factor(hit_motif, levels=c("motif_overlap", "no_motif_overlap"),
                       labels=c("Motif Overlap", "No Motif Overlap")),
                       ncol=2, scales="free") + 
    theme(legend.position="bottom", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_text(size=25),
          title=element_text(size=15), legend.text=element_text(size=20), 
          plot.title=element_text(hjust=0.5)))
    dev.off()
}

    ## now make a master unified plot that stratifies by both motif overlap and ABF level
    ## to do this, make a new summary data frame split by motif and ABF overlaps
    motif_and_abf_summary_df <- ddply(top_coloc_enh_motif_overlaps.expanded, .(tag_region), function(x) {
        ## define a bunch of logical vectors that we use to count various types of variants
        motif_hits <- x$num_motif_hits > 0
        non_motif_hits <- x$num_motif_hits==0
        high_abf <- x$coloc_snp_prob >= coloc_abf_thresh
        low_abf <- x$coloc_snp_prob < coloc_abf_thresh        
        enh_overlap <- x$any_enh_overlap=="yes"
        enh_non_overlap <- x$any_enh_overlap=="no"
        relevant_tiss_match <- (x$f5_category_match=="yes" | x$hmm_category_match=="yes") & x$gtex_tissue_class %in% relevant_classes
        irrelevant_tiss_match <- (x$f5_category_match=="yes" | x$hmm_category_match=="yes") & !(x$gtex_tissue_class %in% relevant_classes)
        tiss_non_match <- x$any_enh_overlap=="yes" & x$f5_category_match=="no" & x$hmm_category_match=="no"
        
        ## summarize the characteristics of the four combinations
        motif_hit_high_abf <- data.frame(
            motif="TFBS overlap", ABF="High ABF",
            num_coloc_hits = sum(motif_hits & high_abf),
            enh_overlap_hits = sum(motif_hits & high_abf & enh_overlap),
            enh_non_overlap_hits = sum(motif_hits & high_abf & enh_non_overlap),
            enh_relevant_tiss_match = sum(motif_hits & high_abf & relevant_tiss_match),
            enh_irrelevant_tiss_match = sum(motif_hits & high_abf & irrelevant_tiss_match),
            enh_tiss_non_match = sum(motif_hits & high_abf & tiss_non_match))

        motif_hit_low_abf <- data.frame(
            motif="TFBS overlap", ABF="Low ABF",
            num_coloc_hits = sum(motif_hits & low_abf),
            enh_overlap_hits = sum(motif_hits & low_abf & enh_overlap),
            enh_non_overlap_hits = sum(motif_hits & low_abf & enh_non_overlap),
            enh_relevant_tiss_match = sum(motif_hits & low_abf & relevant_tiss_match),
            enh_irrelevant_tiss_match = sum(motif_hits & low_abf & irrelevant_tiss_match),
            enh_tiss_non_match = sum(motif_hits & low_abf & tiss_non_match))

        non_motif_hit_high_abf <- data.frame(
            motif="No TFBS overlap", ABF="High ABF",
            num_coloc_hits = sum(non_motif_hits & high_abf),
            enh_overlap_hits = sum(non_motif_hits & high_abf & enh_overlap),
            enh_non_overlap_hits = sum(non_motif_hits & high_abf & enh_non_overlap),
            enh_relevant_tiss_match = sum(non_motif_hits & high_abf & relevant_tiss_match),
            enh_irrelevant_tiss_match = sum(non_motif_hits & high_abf & irrelevant_tiss_match),
            enh_tiss_non_match = sum(non_motif_hits & high_abf & tiss_non_match))

        non_motif_hit_low_abf <- data.frame(
            motif="No TFBS overlap", ABF="Low ABF",
            num_coloc_hits = sum(non_motif_hits & low_abf),
            enh_overlap_hits = sum(non_motif_hits & low_abf & enh_overlap),
            enh_non_overlap_hits = sum(non_motif_hits & low_abf & enh_non_overlap),
            enh_relevant_tiss_match = sum(non_motif_hits & low_abf & relevant_tiss_match),
            enh_irrelevant_tiss_match = sum(non_motif_hits & low_abf & irrelevant_tiss_match),
            enh_tiss_non_match = sum(non_motif_hits & low_abf & tiss_non_match))        
        
        return(rbind(motif_hit_high_abf, motif_hit_low_abf, non_motif_hit_high_abf, non_motif_hit_low_abf))
    })

    ## add in 0 counts for the regions we did not observe
    if(sum(!(all_regions %in% motif_and_abf_summary_df$tag_region)) > 0) {
        motif_and_abf_summary_df <- rbind(motif_and_abf_summary_df,
                                          data.frame(tag_region=rep(all_regions[!(all_regions %in% motif_and_abf_summary_df$tag_region)], each=4), motif=c("TFBS overlap", "TFBS overlap", "No TFBS overlap", "No TFBS overlap"), ABF=c("High ABF", "Low ABF", "High ABF", "Low ABF"), num_coloc_hits=0, enh_overlap_hits=0, enh_non_overlap_hits=0, enh_relevant_tiss_match=0, enh_irrelevant_tiss_match=0, enh_tiss_non_match=0))
    }

    ## write this summary table out
    write.table(motif_and_abf_summary_df, paste0(outdir, '/tables/', outprefix, '_gtex_coloc_ABF_and_motif_summary.', coloc_abf_thresh, '_thresh_expanded.txt'), quote=F, sep="\t", row.names=F)

    ## now analyze the enrichment patterns
    melted_motif_and_abf_summary <- melt(motif_and_abf_summary_df, id.vars=c("tag_region", "motif", "ABF"), measure.vars=c("enh_non_overlap_hits", "enh_tiss_non_match", "enh_irrelevant_tiss_match", "enh_relevant_tiss_match"), value.name="count")

    melted_motif_and_abf_summary$motif <- factor(melted_motif_and_abf_summary$motif, levels=c("TFBS overlap", "No TFBS overlap"), ordered=T)
    
    ## make the master barplot
if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_coloc_ABF_and_motif_summary_barplot_', coloc_abf_thresh, '_prob_thresh'), width_ratio=1.75, height_ratio=1.5)
    print(ggplot(melted_motif_and_abf_summary, aes(x=tag_region, y=count, fill=variable)) +
          scale_fill_manual(
              labels=c("enh_relevant_tiss_match"=paste("Enhancer overlaps in", paste0(relevant_classes, collapse=", ")), "enh_irrelevant_tiss_match"="Enhancer overlaps in irrelevant tissue classes", "enh_tiss_non_match"="Enhancer overlaps without consistent tissue class", "enh_non_overlap_hits"="Colocalization hits without enhancer overlap"),
              values=c("enh_relevant_tiss_match"="cyan3", "enh_irrelevant_tiss_match"="darkblue", "enh_tiss_non_match"="darkred", "enh_non_overlap_hits"="gray20")) + 
    xlab("Tag region") + ylab("Number of variants") + theme_bw() +
    ggtitle(paste("Enhancer overlap analysis of GTEx-colocalized SNPs\n expanded to", coloc_abf_thresh, "probability")) + 
    geom_bar(stat="identity", position="stack") +
    guides(fill=guide_legend(ncol=2, title="")) +
    facet_wrap(~ motif + ABF, scales="free", nrow=2, ncol=2) + 
    theme(legend.position="bottom",
          axis.text.x=element_text(angle=60, hjust=1, size=20*text_mult),
          axis.text.y = element_text(size=20*text_mult),
          strip.text=element_text(size=25*text_mult),
          title=element_text(size=35*text_mult),
          legend.text=element_text(size=25*text_mult),
          plot.title=element_text(hjust=0.5)))          
    dev.off()        
}

    ## no title
if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_coloc_ABF_and_motif_summary_barplot_', coloc_abf_thresh, '_prob_thresh_no_title'), width_ratio=1.75, height_ratio=1.5)
    print(ggplot(melted_motif_and_abf_summary, aes(x=tag_region, y=count, fill=variable)) +
          scale_fill_manual(
              labels=c("enh_relevant_tiss_match"=paste("Enhancer overlaps in", paste0(relevant_classes, collapse=", ")), "enh_irrelevant_tiss_match"="Enhancer overlaps in irrelevant tissue classes", "enh_tiss_non_match"="Enhancer overlaps without consistent tissue class", "enh_non_overlap_hits"="Colocalization hits without enhancer overlap"),
              values=c("enh_relevant_tiss_match"="cyan3", "enh_irrelevant_tiss_match"="darkblue", "enh_tiss_non_match"="darkred", "enh_non_overlap_hits"="gray20")) + 
    xlab("Tag region") + ylab("Number of variants") + theme_bw() +
    geom_bar(stat="identity", position="stack") +
    guides(fill=guide_legend(ncol=2, title="")) +
    facet_wrap(~ motif + ABF, scales="free", nrow=2, ncol=2) + 
    theme(legend.position="bottom",
          axis.text.x=element_text(angle=60, hjust=1, size=20*text_mult),
          axis.text.y = element_text(size=20*text_mult),
          strip.text=element_text(size=25*text_mult),
          title=element_text(size=35*text_mult),
          legend.text=element_text(size=25*text_mult)))
    dev.off()        
}

    ## now make barplots that only include the tag regions with hits
    nonzero_motif_and_abf_summary <- melted_motif_and_abf_summary[melted_motif_and_abf_summary$count > 0,]
    ## only make it if we have any hits
    if(nrow(nonzero_motif_and_abf_summary) > 0) {
if(MAKE_PLOTS){
        make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_coloc_ABF_and_motif_nonzero_summary_barplot_', coloc_abf_thresh, '_prob_thresh_no_title'), width_ratio=1.75, height_ratio=1.5)
        print(ggplot(nonzero_motif_and_abf_summary, aes(x=tag_region, y=count, fill=variable)) +
              scale_fill_manual(
                  labels=c("enh_relevant_tiss_match"=paste("Enhancer overlaps in", paste0(relevant_classes, collapse=", ")), "enh_irrelevant_tiss_match"="Enhancer overlaps in irrelevant tissue classes", "enh_tiss_non_match"="Enhancer overlaps without consistent tissue class", "enh_non_overlap_hits"="Colocalization hits without enhancer overlap"),
                  values=c("enh_relevant_tiss_match"="cyan3", "enh_irrelevant_tiss_match"="darkblue", "enh_tiss_non_match"="darkred", "enh_non_overlap_hits"="gray20")) + 
              xlab("Tag region") + ylab("Number of variants") + theme_bw() +
              geom_bar(stat="identity", position="stack") +
              guides(fill=guide_legend(ncol=2, title="")) +
              facet_wrap(~ motif + ABF, scales="free", nrow=2, ncol=2) + 
              theme(legend.position="bottom",
                    axis.text.x=element_text(angle=60, hjust=1, size=20*text_mult),
                    axis.text.y = element_text(size=20*text_mult),
                    strip.text=element_text(size=25*text_mult),
                    title=element_text(size=35*text_mult),
                    legend.text=element_text(size=25*text_mult)))
        dev.off()                
}
    }    
} else {
    cat("This analysis requires HOMER PWM disruption calculations\n")
}

## -----------------------------------------------------------------------------
## 7. Compare GTEx COLOC hits with direct eQTL overlaps
## -----------------------------------------------------------------------------
## note: i wrote this section before realizing that I could directly pull out the beta directions
## from the COLOC _full_results.txt files, so this section has fewer variants than the eQTL
## plots in section 6, but has p-value information
if(check_param(param_ref, 'gtex_dir')) {
    cat("Comparing GTEx direct eQTL overlaps with HOMER motif disruptions\n")
    eqtl_overlap_file <- paste0(param_ref[['outdir']], '/analysis_results/gtex_eqtl_overlap/tables/',
                                param_ref[['outprefix']], "_", r2_thresh,
                                "_ld_cutoff_snps_within_", dist_thresh,
                                "_uniq_snp_eqtl_overlaps_no_tagsnp_info.txt")
    
    uniq_snp_eqtl_overlaps <- read.table(eqtl_overlap_file, header=T, sep="\t", quote="", as.is=T)

    if(nrow(uniq_snp_eqtl_overlaps)==0) {
        cat("No direct eQTL overlaps found!\n")
    } else {
    
    ## -----------------------------------    
    ## start with the single top colocalized SNP data
    ## -----------------------------------
    ## we want to add information about the eQTL effect direction to the data frame
    ## (only the eQTL we found to be colocalized, not all the eQTLs that this SNP has)
    top_coloc_enh_motif_eqtl_overlaps <- eqtl_effects(top_coloc_enh_motif_overlaps, top_coloc_enh_motif_overlaps$top_coloc_snp, uniq_snp_eqtl_overlaps)

    cat(sum(!is.na(top_coloc_enh_motif_eqtl_overlaps$beta)), "out of", nrow(top_coloc_enh_motif_eqtl_overlaps), "colocalization signals were found in direct eQTL overlap dataset\n")
    
    ## write this out
    write.table(top_coloc_enh_motif_eqtl_overlaps, paste0(outdir, '/tables/', outprefix, '_gtex_coloc_enh_motif_eqtl_info.txt'), quote=F, sep="\t", row.names=F)
    
    ## -----------------------------------    
    ## next do the expanded SNP set
    ## -----------------------------------
    ## we want to add information about the eQTL effect direction to the data frame
    top_coloc_enh_motif_eqtl_overlaps.expanded <- eqtl_effects(top_coloc_enh_motif_overlaps.expanded, top_coloc_enh_motif_overlaps.expanded$high_coloc_snp, uniq_snp_eqtl_overlaps)

    cat(sum(!is.na(top_coloc_enh_motif_eqtl_overlaps.expanded$beta)), "out of", nrow(top_coloc_enh_motif_eqtl_overlaps.expanded), "ABF-expanded colocalization signals were found in direct eQTL overlap dataset\n")
    ## also ask how many unique variants this was
    cat(length(unique(top_coloc_enh_motif_eqtl_overlaps.expanded$high_coloc_snp[!is.na(top_coloc_enh_motif_eqtl_overlaps.expanded$beta)])), "out of",
        length(unique(top_coloc_enh_motif_eqtl_overlaps.expanded$high_coloc_snp)), "unique ABF-expanded SNPs had at least one significant direct eQTL overlap\n")
    
    ## i also want to know how many of the unique colocalization signals had any overlap
    expanded_coloc_eqtl_overlap_count <- ddply(top_coloc_enh_motif_eqtl_overlaps.expanded, .(tag_region, tissue, eqtl_gene_name), summarize, eqtl_overlap = any(!is.na(beta)))
    table(expanded_coloc_eqtl_overlap_count$eqtl_overlap)
    
    cat(sum(expanded_coloc_eqtl_overlap_count$eqtl_overlap), "out of", nrow(expanded_coloc_eqtl_overlap_count), "colocalization signals were found in direct eQTL overlap dataset after ABF expansion\n")    
    
    ## write this out
    write.table(top_coloc_enh_motif_eqtl_overlaps.expanded, paste0(outdir, '/tables/', outprefix, '_gtex_coloc_enh_motif_eqtl_info.', coloc_abf_thresh, '_thresh_expanded.txt'), quote=F, sep="\t", row.names=F)

    ## check whether the eQTLs in each comparison line up or not:
    expanded_direct_eqtl_info <- ddply(top_coloc_enh_motif_eqtl_overlaps.expanded, .(tag_region, tissue, gtex_tissue_class, eqtl_gene_name), summarize, eqtl_overlaps = sum(!is.na(beta)), eqtl_overlap_prop = sum(!is.na(beta)) / length(beta), positive_betas = sum(beta > 0, na.rm=T), negative_betas = sum(beta < 0, na.rm=T))

    cat(sum(expanded_direct_eqtl_info$eqtl_overlaps!=0), "comparisons have eQTL overlap and", sum(with(expanded_direct_eqtl_info[expanded_direct_eqtl_info$eqtl_overlaps!=0,], positive_betas > 0 & negative_betas > 0)),
        "of these have variants with different beta directions\n")
    cat("Of the rest,", sum(with(expanded_direct_eqtl_info[expanded_direct_eqtl_info$eqtl_overlaps!=0,], positive_betas > 0 & negative_betas==0)), "are all positive and",
        sum(with(expanded_direct_eqtl_info[expanded_direct_eqtl_info$eqtl_overlaps!=0,], positive_betas==0 & negative_betas > 0)), "are all negative\n")

    ## make a plot of the beta distributions across comparisons
if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_coloc_direct_eqtl_beta_dists_', coloc_abf_thresh, '_prob_thresh'), height_ratio=1.5, width_ratio=1.5)
    print(ggplot(top_coloc_enh_motif_eqtl_overlaps.expanded[!is.na(top_coloc_enh_motif_eqtl_overlaps.expanded$beta),],
                 aes(x=paste(tissue, eqtl_gene_name, tag_region, sep=";"),
                     y=beta, color=beta)) +
    xlab("Tissue; target gene; tag region") + ylab("Beta value from direct eQTL overlap") + theme_bw() +
    ggtitle(paste("Direct eQTL overlap beta distributions, expanded to", coloc_abf_thresh, "probability")) + 
    geom_point() + geom_hline(color="red", yintercept=0, linetype=3) + coord_flip() + 
    facet_grid(tag_region ~ ., scales="free", space="free") +
    theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_blank(),
          title=element_text(size=15), 
          plot.title=element_text(size=20, hjust=0.5)))
    dev.off()
}

    ## make a plot of the t_stat distributions across comparisons
    ## set the limits first
    tstat_min <- round_any(min(top_coloc_enh_motif_eqtl_overlaps.expanded$t_stat, na.rm=T), accuracy=1, f=floor)
    tstat_max <- round_any(max(top_coloc_enh_motif_eqtl_overlaps.expanded$t_stat, na.rm=T), accuracy=1, f=ceiling)
    
if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_coloc_direct_eqtl_t_stat_dists_', coloc_abf_thresh, '_prob_thresh'), height_ratio=1.5, width_ratio=1.5)
    print(ggplot(top_coloc_enh_motif_eqtl_overlaps.expanded[!is.na(top_coloc_enh_motif_eqtl_overlaps.expanded$t_stat),],
                 aes(x=paste(tissue, eqtl_gene_name, tag_region, sep=";"),
                     y=t_stat, color=t_stat)) +
    xlab("Tissue; target gene; tag region") + ylab("T statistics value from direct eQTL overlap") + theme_bw() +
    ggtitle(paste("Direct eQTL overlap T-statistic distributions, expanded to", coloc_abf_thresh, "probability")) +
    scale_y_continuous(breaks=seq(tstat_min, tstat_max, by=1)) + 
    geom_point() + geom_hline(color="red", yintercept=0, linetype=3) + coord_flip() + 
    facet_grid(tag_region ~ ., scales="free", space="free") +
    theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_blank(),
          title=element_text(size=15), 
          plot.title=element_text(size=20, hjust=0.5)))
    dev.off()
}

    ## make a plot of the se distributions across comparisons
if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_coloc_direct_eqtl_se_dists_', coloc_abf_thresh, '_prob_thresh'), height_ratio=1.5, width_ratio=1.5)
    print(ggplot(top_coloc_enh_motif_eqtl_overlaps.expanded[!is.na(top_coloc_enh_motif_eqtl_overlaps.expanded$se),],
                 aes(x=paste(tissue, eqtl_gene_name, tag_region, sep=";"),
                     y=se, color=se)) +
    xlab("Tissue; target gene; tag region") + ylab("Standard error value from direct eQTL overlap") + theme_bw() +
    ggtitle(paste("Direct eQTL overlap SE distributions, expanded to", coloc_abf_thresh, "probability")) + 
    geom_point() + coord_flip() + 
    facet_grid(tag_region ~ ., scales="free", space="free") +
    theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_blank(),
          title=element_text(size=15), 
          plot.title=element_text(size=20, hjust=0.5)))
    dev.off()
}

    ## make a plot of the p value distributions across comparisons
if(MAKE_PLOTS){
    make_graphic(paste0(outdir, '/plots/', outprefix, '_gtex_coloc_direct_eqtl_p_value_dists_', coloc_abf_thresh, '_prob_thresh'), height_ratio=1.5, width_ratio=1.5)
    print(ggplot(top_coloc_enh_motif_eqtl_overlaps.expanded[!is.na(top_coloc_enh_motif_eqtl_overlaps.expanded$p_value),],
                 aes(x=paste(tissue, eqtl_gene_name, tag_region, sep=";"),
                     y=p_value, color=p_value)) +
    xlab("Tissue; target gene; tag region") + ylab("P-value from direct eQTL overlap") + theme_bw() +
    ggtitle(paste("Direct eQTL overlap P value distributions, expanded to", coloc_abf_thresh, "probability")) + 
    geom_point() + coord_flip() + 
    facet_grid(tag_region ~ ., scales="free", space="free") +
    theme(legend.position="none", axis.text.x=element_text(angle=45, hjust=1, size=15),
          axis.text.y = element_text(size=15), strip.text=element_blank(),
          title=element_text(size=15), 
          plot.title=element_text(size=20, hjust=0.5)))
    dev.off()    
}

    }
}

}
