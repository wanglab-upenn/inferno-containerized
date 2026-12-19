## Rscript_run_full_analysis.R
## alex amlie-wolf 04/19/2016
## runs all the pipeline analysis scripts, from the command line
## requires R >= 3.2.0

library(ggplot2)
library(plyr)
library(scales)
library(reshape2)
library(gplots)
library(RColorBrewer)
# library(cowplot)
library(gtools)
library(data.table)
library(parallel)
sessionInfo()

## -----------------------------------------------------------------------------
## 0. Table of Contents
## -----------------------------------------------------------------------------

## 0. Table of Contents
## 1. Function Definitions / 'global' variables
## 2. Read in parameter file
## 3. Source and run functions

## -----------------------------------------------------------------------------
## 1. Function Definitions / 'global' variables
## -----------------------------------------------------------------------------
## these functions are inherited by all the analysis scripts
## ---------------------------------------------------
## "GLOBAL" VARIABLES
## columns to ignore for unique SNP analysis (many analysis functions use this)
tagsnp_cols <- c("tag_rsID", "tag_pos", "tag_MAF", "R2", "Dprime")
## decide whether to include parameters and subttitle in plot title or not
SKIP_SUBTITLES <- TRUE
## also define some default text sizes for the axes, to make it easier to change. these don't
## get used in every single function but it makes it a bit easier to have a consistent scheme
AXIS_TEXT_X_SIZE <- 25
AXIS_TEXT_Y_SIZE <- 25
## this affects all titles (plot, axes, legends), unless they are specifically overridden
TITLE_SIZE <- 30
LEGEND_TEXT_SIZE <- 20
## decide whether you want to use tag rsID, region name, or both
tag_naming <- "name"
if(tag_naming=="name") {
    TAG_VAR <- "tag_no_rsid"
    TAG_LAB <- "Tag region"
} else if(tag_naming=="rsID") {
    ## for now, skip this..
} else if(tag_naming=="both") {
    TAG_VAR <- "tag_name"
    TAG_LAB <- "Tag SNP rsID and region"        
} else {
    cat("Tag name value not recognized; using rsID and name\n")
    TAG_VAR <- "tag_name"
    TAG_LAB <- "Tag SNP rsID and region"            
}

## some color definitions for integrative functions
## FANTOM5 enhancers are red
erna_color <- c("FANTOM5 Enh"="#B3112E")
## Roadmap enhancers are blue (there are three types, so I use 3 similar light blues)
hmm_colors <- c("Roadmap Enh"="#6393F3", "Roadmap Genic Enh"="#2D70F3", "Roadmap Biv Enh"="#0353F1")
merge_hmm_color <- c("Roadmap Enh"="#6393F3")
## eQTLs are yellow
eqtl_color <- c("eQTL"="#BACC1C")

## also do combinations with merged enhancer states
## eQTL + FANTOM5 enhancer is orange
eqtl_erna_color <- c("eQTL+FANTOM5 Enh"="#D06900")
erna_merged_hmm_color <- c("FANTOM5 Enh+Roadmap Enh"="#660BAB")
eqtl_merged_hmm_color <- c("eQTL+Roadmap Enh"="#88BDAD")
eqtl_erna_merged_hmm_color <- c("eQTL+FANTOM5 Enh+Roadmap Enh"="#12C702")

## ---------------------------------------------------
## FUNCTIONS
## this is used for combining aes and aes_string calls
## https://stackoverflow.com/questions/28777626/how-do-i-combine-aes-and-aes-string-options
`+.uneval` <- function(a,b) {
        `class<-`(modifyList(a,b), "uneval")
    }

## labelling function for facets
## (probably don't even need this here)
dist_r2_labeller <- function(variable, value) {
    if (variable=="dist_thresh") {
        return(paste(value, "bp"))
    } else if(variable=="r2_thresh") {
        return(paste("R^2 >=", value))
    }
}

## a convenience function to check if a parameter is in the reference vector. only returns true
## if the parameter is not set to None or False (from Python), i.e. the only time we want a
## true return value is if the parameter is set for real
check_param <- function(param_vec, param) {
    ret_val <- FALSE
    if (param %in% names(param_vec)) {
        if(param_vec[[param]] != "None" & param_vec[[param]] != "False") {
            ret_val <- TRUE
        }
    }
    ret_val
}

## a function for getting good axis breaks
distance_breaks <- function(limit_vec) {
    minval <- limit_vec[1]
    maxval <- limit_vec[2]
    return(seq(floor(minval/10000)*10000, ceiling(maxval/10000)*10000, by=10000))
}

## -----------------------------------------------------------------------------
## 2. Read in parameter file
## -----------------------------------------------------------------------------
args <- commandArgs(trailingOnly=TRUE)
if (length(args)==6) {
    script_dir <- args[1]
    parameter_file <- args[2]
    out_subtitle <- args[3]
    SKIP_SUBTITLES <- FALSE
    fantom5_class_file <- args[4]
    gtex_class_file <- args[5]
    roadmap_class_file <- args[6]
} else if (length(args)==7) {
    script_dir <- args[1]
    parameter_file <- args[2]
    out_subtitle <- args[3]
    SKIP_SUBTITLES <- as.logical(args[4])
    if(is.na(SKIP_SUBTITLES)) {
        stop("Error: SKIP_SUBTITLES must be a logical argument!")
    }
    fantom5_class_file <- args[5]
    gtex_class_file <- args[6]
    roadmap_class_file <- args[7]
} else {
    cat("Usage: Rscript Rscript_run_full_analysis.R script_directory parameter_file out_subtitle <SKIP_SUBTITLES> fantom5_class_file gtex_class_file roadmap_class_file\n")
    cat("Example command: Rscript Rscript_run_full_analysis.R ./ ~/INFERNO_output/parameters/08_26_2016_16:39:10_parameters.txt \"My experiment\" TRUE\n")
    stop("Cannot parse command line arguments")
}

## we have to define this function after SKIP_SUBTITLES is defined
## a function to plot the title of a plot, containing a switch for including the parameters or not
plot_title <- function(title_string, r2_thresh, dist_thresh, out_subtitle, skip_subtitles=SKIP_SUBTITLES, strwrap_width=35) {
    if(skip_subtitles) {
        ## wrap the string!
        ggtitle(paste(strwrap(title_string, width=strwrap_width), collapse="\n"))
    } else {
        ggtitle(paste0(paste(strwrap(title_string, width=strwrap_width), collapse="\n"), "\nR2 >= ", r2_thresh, ", Distance <= ", dist_thresh, " bp\n", out_subtitle))
    }
}

## set the working directory to wherever the analysis scripts are so we can source them
setwd(script_dir)

## read in the parameters and make a named vector for reference
parameter_tab <- read.table(parameter_file, header=F, sep="\t", quote="", as.is=T, col.names=c("param", "value"))
param_ref <- parameter_tab$value
names(param_ref) <- parameter_tab$param

result_outdir <- paste0(param_ref[['outdir']], "/analysis_results/")
dir.create(result_outdir, F, T)
if(check_param(param_ref, "skip_ld_expansion")) {
    r2_thresh <- "1.0"
    dist_thresh <- "0"
} else {
    r2_thresh <- param_ref[['ld_threshold']]
    dist_thresh <- param_ref[['ld_check_area']]
}

fantom5_category_df <- read.table(fantom5_class_file, header=T, sep="\t", quote="", as.is=T, comment.char="")
gtex_category_df <- read.table(gtex_class_file, header=T, sep="\t", quote="", as.is=T, comment.char="")
roadmap_category_df <- read.table(roadmap_class_file, header=T, sep="\t", quote="", as.is=T, comment.char="")

## find the full list of classes
all_classes <- sort(union(fantom5_category_df$Class, union(gtex_category_df$Class, roadmap_category_df$Class)))

## now define the color palette
## generated from http://tools.medialab.sciences-po.fr/iwanthue/
## parameters: H 0-360, C 0.46 - 3, L 0.5-1.5
category_colors <- c(rgb(227,191,35, maxColorValue=255), rgb(224,98,247, maxColorValue=255), rgb(36,153,165, maxColorValue=255), rgb(232,2,58, maxColorValue=255), rgb(30,181,54, maxColorValue=255), rgb(253,164,185, maxColorValue=255), rgb(44,115,232, maxColorValue=255), rgb(83,118,43, maxColorValue=255), rgb(203,50,133, maxColorValue=255), rgb(194,196,252, maxColorValue=255), rgb(157,236,192, maxColorValue=255), rgb(141,86,174, maxColorValue=255), rgb(253,133,114, maxColorValue=255), rgb(175,242,253, maxColorValue=255), rgb(149,87,122, maxColorValue=255), rgb(131,233,24, maxColorValue=255), rgb(182,241,140, maxColorValue=255), rgb(252,50,7, maxColorValue=255), rgb(244,148,221, maxColorValue=255), rgb(40,169,123, maxColorValue=255), rgb(247,183,144, maxColorValue=255), rgb(242,184,94, maxColorValue=255), rgb(53,108,145, maxColorValue=255), rgb(198,8,78, maxColorValue=255), rgb(61,115,80, maxColorValue=255), rgb(41,232,215, maxColorValue=255), rgb(122,107,24, maxColorValue=255), rgb(79,153,241, maxColorValue=255), rgb(100,130,128, maxColorValue=255), rgb(166,169,37, maxColorValue=255), rgb(203,137,237, maxColorValue=255), rgb(178,204,231, maxColorValue=255))
names(category_colors) <- all_classes

cat_col_scale <- scale_fill_manual(name="Tissue Category", values=category_colors)

## read in the LD stats dataframe and check the number of tag regions, updating make_graphic if
## necessary to be wide enough to show all the tag regions..
ld_stats_file <- paste0(param_ref[['outdir']], '/ld_expansion/', param_ref[['outprefix']],
                        "_", r2_thresh, "_ld_cutoff_snps_within_", dist_thresh, ".txt")
ld_stats_df <- read.table(ld_stats_file, header=T, sep="\t", quote="", as.is=T)

num_tags <- length(unique(ld_stats_df$tag_name))

## based on the number of regions, set up the graphics function
if(num_tags > 30) {
    default_gfx_width <- 20
    default_gfx_height <- 20
} else {
    default_gfx_width <- 10
    default_gfx_height <- 10
}
    
## ---- INFERNO_PLOTS=on|off (default on) ---- same switch as the COLOC and lncRNA scripts.
## off: draw no figures. Every figure here is a ggplot printed between make_graphic() and dev.off(), so
## printing becomes a no-op and the device writes no file; the result tables are computed as usual.
INFERNO_PLOTS <- tolower(Sys.getenv("INFERNO_PLOTS", unset="on")); if(!nzchar(INFERNO_PLOTS)) INFERNO_PLOTS <- "on"
if(!(INFERNO_PLOTS %in% c("on","off")))
    stop("INFERNO_PLOTS must be 'on' or 'off', got: '", INFERNO_PLOTS, "'")
if(INFERNO_PLOTS == "off") print.ggplot <- plot.ggplot <- function(x, ...) invisible(x)

make_graphic <- function(filename, width_ratio=1, height_ratio=1, type='png') {
## make_graphic <- function(filename, width_ratio=1, height_ratio=1, type='pdf') {
    if(INFERNO_PLOTS == "off") { pdf(NULL); return(invisible()) }
    if(type=='pdf') {
        pdf(file=paste0(filename, ".pdf"), width=default_gfx_width*width_ratio, height=default_gfx_height*height_ratio, pointsize=12, onefile=FALSE)
    } else if(type=='png') {
        ## use type='cairo' for when X11 doesn't work
        png(filename=paste0(filename, ".png"), width=default_gfx_width*width_ratio, height=default_gfx_height*height_ratio, res=300, units='in', type='cairo')
    } else {
        cat('filetype not supported\n')
    }
}

## -----------------------------------------------------------------------------
## 3. Source and run functions (Increment 1: parallel wave over independent blocks)
## -----------------------------------------------------------------------------
## All analyze_* helpers are sourced up front (defines them in this env; fork-inherited by mclapply
## workers). Blocks 1-11 are mutually independent (each reads pipeline outputs + read-only globals and
## writes its own dir) -> run concurrently. Block 12 consumes blocks 4/5/7's on-disk outputs -> serial
## Wave 2. Concurrency = COLOC_CORES (default 1 = serial = byte-identical to the old loop).
.annot_cores <- suppressWarnings(as.integer(Sys.getenv("COLOC_CORES", "1")))
if(is.na(.annot_cores) || .annot_cores < 1L) .annot_cores <- 1L

source("analyze_ld_stats_function.R")
source("analyze_unstranded_genomic_partition_function.R")
source("analyze_closest_genes_function.R")
source("analyze_fantom5_overlap_function.R")
source("analyze_closest_fantom5_enhs_function.R")
source("analyze_eqtl_overlap_function.R")
source("analyze_factorbook_overlap_function.R")
source("analyze_roadmap_chromhmm_function.R")
source("analyze_homer_motif_overlaps_function.R")
source("analyze_dashr_overlap_function.R")
source("analyze_targetscan_miRNA_seed_overlap_function.R")
source("analyze_fantom5_roadmap_enh_overlap_function.R")
source("analyze_fantom5_eqtl_chromHMM_overlap_function.R")

.wave1 <- list(
  ld_stats = function() {
    cat("Analyzing LD statistics\n")
    analyze_ld_stats(param_ref[['outprefix']], paste0(param_ref[['outdir']], "/ld_expansion/"),
                     paste0(result_outdir, "/ld_stats/"), out_subtitle, r2_thresh, dist_thresh)
  },
  unstranded_partition = function() {
    if (check_param(param_ref, "unstranded_partition_dir")) {
      cat("Analyzing genomic partition\n")
      analyze_unstranded_genomic_partition(param_ref[['outprefix']],
                                           paste0(param_ref[['outdir']], "/unstranded_genomic_partition/"),
                                           paste0(result_outdir, "/unstranded_genomic_partition/"),
                                           out_subtitle, r2_thresh, dist_thresh)
    }
  },
  closest_genes = function() {
    if (check_param(param_ref, 'gene_bed_file')) {
      cat("Analyzing closest genes\n")
      analyze_closest_genes(param_ref[['outprefix']], param_ref[['outdir']],
                            paste0(result_outdir, "/closest_gene/"), out_subtitle, r2_thresh, dist_thresh)
    }
  },
  fantom5 = function() {
    if (check_param(param_ref, 'fantom5_dir')) {
      cat("Analyzing FANTOM5 enhancers\n")
      if (check_param(param_ref, 'enhancer_midpoint_window')) {
        analyze_fantom5_overlap(param_ref[['outprefix']], param_ref[['outdir']],
                                paste0(result_outdir, "/fantom5_overlap/"),
                                out_subtitle, r2_thresh, dist_thresh, "midpoint",
                                param_ref[['enhancer_midpoint_window']],
                                fantom5_class_file, !check_param(param_ref, "skip_enh_summary"))
      }
      if (check_param(param_ref, 'enhancer_locus_window')) {
        analyze_fantom5_overlap(param_ref[['outprefix']], param_ref[['outdir']],
                                paste0(result_outdir, "/fantom5_overlap/"),
                                out_subtitle, r2_thresh, dist_thresh, "locus",
                                param_ref[['enhancer_locus_window']],
                                fantom5_class_file, !check_param(param_ref, "skip_enh_summary"))
      }
      if (!(check_param(param_ref, "skip_closest_enh"))) {
        analyze_closest_fantom5_enhs(param_ref[['outprefix']], param_ref[['outdir']],
                                     paste0(result_outdir, "/closest_fantom5_enhs/"),
                                     out_subtitle, r2_thresh, dist_thresh)
      }
    }
  },
  eqtl = function() {
    if (check_param(param_ref, "gtex_dir")) {
      cat("Analyzing GTEx eQTLs\n")
      analyze_eqtl_overlap(param_ref[['outprefix']], param_ref[['outdir']],
                           paste0(result_outdir, "/gtex_eqtl_overlap/"),
                           out_subtitle, r2_thresh, dist_thresh, gtex_class_file)
    }
  },
  factorbook = function() {
    if (check_param(param_ref, "factorbook_file")) {
      cat("Analyzing FactorBook TFBSs\n")
      analyze_factorbook_overlap(param_ref[['outprefix']], param_ref[['outdir']],
                                 paste0(result_outdir, "/factorbook_overlap/"),
                                 out_subtitle, r2_thresh, dist_thresh)
    }
  },
  roadmap = function() {
    if (check_param(param_ref, "roadmap_chromhmm_dir")) {
      cat("Analyzing Roadmap ChromHMM\n")
      analyze_roadmap_chromHMM(param_ref[['outprefix']], param_ref[['outdir']],
                               paste0(result_outdir, "/roadmap_chromHMM/"),
                               out_subtitle, r2_thresh, dist_thresh, roadmap_class_file)
    }
  },
  homer = function() {
    if (check_param(param_ref, "homer_motif_bed_file")) {
      cat("Analyzing HOMER motif overlaps\n")
      pwm_calc <- check_param(param_ref, "homer_motif_pwm_file") & check_param(param_ref, "homer_motif_seq_file")
      analyze_homer_motif_overlaps(param_ref[['outprefix']], param_ref[['outdir']],
                                   paste0(result_outdir, "/homer_motif_overlap/"),
                                   out_subtitle, r2_thresh, dist_thresh, pwm_calc)
    }
  },
  dashr = function() {
    if (check_param(param_ref, "dashr_locus_file")) {
      cat("Analyzing DASHR ncRNA loci overlaps\n")
      analyze_dashr_overlaps(param_ref[['outprefix']], param_ref[['outdir']],
                             paste0(result_outdir, "/dashr_ncrna_loci_overlap/"),
                             out_subtitle, r2_thresh, dist_thresh)
    }
  },
  targetscan = function() {
    if (check_param(param_ref, "targetscan_dir")) {
      cat("Analyzing TargetScan miRNA seed site overlaps\n")
      analyze_targetscan_seed_overlaps(param_ref[['outprefix']], param_ref[['outdir']],
                                       paste0(result_outdir, "/targetscan_miRNA_overlap/"),
                                       out_subtitle, r2_thresh, dist_thresh)
    }
  },
  fantom5_roadmap = function() {
    if (check_param(param_ref, 'fantom5_dir') & check_param(param_ref, "roadmap_chromhmm_dir")) {
      cat("Checking FANTOM5 / Roadmap overlap\n")
      if (check_param(param_ref, 'enhancer_midpoint_window')) {
        analyze_fantom5_roadmap_enh_overlap(param_ref[['outprefix']], param_ref[['outdir']],
                                            paste0(result_outdir, "/fantom5_roadmap_overlap/"),
                                            out_subtitle, r2_thresh, dist_thresh, "midpoint",
                                            param_ref[['enhancer_midpoint_window']],
                                            fantom5_class_file, roadmap_class_file)
      }
      if (check_param(param_ref, 'enhancer_locus_window')) {
        analyze_fantom5_roadmap_enh_overlap(param_ref[['outprefix']], param_ref[['outdir']],
                                            paste0(result_outdir, "/fantom5_roadmap_overlap/"),
                                            out_subtitle, r2_thresh, dist_thresh, "locus",
                                            param_ref[['enhancer_locus_window']],
                                            fantom5_class_file, roadmap_class_file)
      }
    }
  }
)

.res <- mclapply(names(.wave1), function(.nm) {
  tryCatch({ .wave1[[.nm]](); NULL },
           error = function(e) paste0(.nm, ": ", conditionMessage(e)))
}, mc.cores = .annot_cores, mc.preschedule = FALSE)

## fail loud: a tryCatch'd error returns a character message; a crashed fork returns a try-error;
## both are non-NULL, so any non-NULL element aborts the run.
.errs <- Filter(function(x) !is.null(x), .res)
if (length(.errs) > 0) stop("annotation Wave-1 block(s) failed: ", paste(unlist(lapply(.errs, as.character)), collapse="; "))

## Wave 2: block 12 reads the Python-annotator outputs (present before R) and, only when homer PWM+seq
## files are set, block 8's homer R-output -> kept serial after Wave 1 as a config-independent safeguard.
if (check_param(param_ref, "fantom5_dir") & check_param(param_ref, "gtex_dir") & check_param(param_ref, "roadmap_chromhmm_dir")) {
    cat("Analyzing FANTOM5, eQTL, ChromHMM overlap\n")
    if (check_param(param_ref, 'enhancer_midpoint_window')) {
        analyze_fantom5_eqtl_chromHMM_overlap(param_ref[['outprefix']], param_ref[['outdir']],
                                              paste0(result_outdir, "/fantom5_eqtl_chromHMM_overlap/"),
                                              out_subtitle, r2_thresh, dist_thresh, "midpoint",
                                              param_ref[['enhancer_midpoint_window']],
                                              fantom5_class_file, gtex_class_file, roadmap_class_file)
    }
    if (check_param(param_ref, 'enhancer_locus_window')) {
        analyze_fantom5_eqtl_chromHMM_overlap(param_ref[['outprefix']], param_ref[['outdir']],
                                              paste0(result_outdir, "/fantom5_eqtl_chromHMM_overlap/"),
                                              out_subtitle, r2_thresh, dist_thresh, "locus",
                                              param_ref[['enhancer_locus_window']],
                                              fantom5_class_file, gtex_class_file, roadmap_class_file)
    }
}
