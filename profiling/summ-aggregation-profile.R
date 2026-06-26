#!/usr/bin/env Rscript
## summ-aggregation-profile.R -- profile the COLOC "Reading in all summaries" bottleneck on the
## EXISTING output files (no pipeline re-run). Answers three design questions for the Tier-0.5 fix:
##   (1) read/parse cost  vs  combine cost (is the O(n^2) rbind really the pole?)
##   (2) does parallel read+parse HELP (warm cache, CPU-bound)?
##   (3) does parallel read CONTEND (cold cache, many readers on SSD)?
## Mount the gtex_coloc dir at /coloc_summ. Env: PROF_CORES (curve, default "1 4 8 16 24"),
## PROF_SAMPLE (files for the scaling curve, default 20000), PROF_COLD=1 to also run a cold pass
## (the wrapper must drop caches before invoking with PROF_COLD).
suppressMessages({library(parallel); library(data.table)})
D <- Sys.getenv("PROF_DIR", "/coloc_summ")
cores <- as.integer(strsplit(Sys.getenv("PROF_CORES","1 4 8 16 24"), " ")[[1]])
sample_n <- as.integer(Sys.getenv("PROF_SAMPLE","20000"))
el <- function(t0) (proc.time()-t0)[["elapsed"]]

cat("=== (0) enumerate files ===\n")
t<-proc.time(); files <- list.files(D, pattern=".summary.txt", full.names=T, recursive=T)
cat(sprintf("  list.files: %.1f s ; %d summary files\n", el(t), length(files)))

## parse one file exactly like the production loop (read.table nrows=6 + path-derived fields)
parse_one <- function(f) {
    ti <- strsplit(sub("//","/", f), "/")[[1]]; pl <- length(ti)
    ei <- strsplit(ti[pl], "_")[[1]]
    d <- read.table(f, header=F, sep="\t", quote="", as.is=T, nrows=6)
    data.frame(tag_region=ti[pl-2], tissue=ti[pl-1], eqtl_gene_name=ei[1], eqtl_gene_id=ei[2],
               nsnps=d[1,2], PP.H0.abf=d[2,2], PP.H1.abf=d[3,2], PP.H2.abf=d[4,2],
               PP.H3.abf=d[5,2], PP.H4.abf=d[6,2], stringsAsFactors=F)
}

if (nzchar(Sys.getenv("PROF_COLD"))) {
    ## cold-cache contention probe: serial vs max-parallel read+parse on a sample, caches just dropped
    s <- files[seq_len(min(sample_n, length(files)))]
    cat(sprintf("\n=== (COLD) read+parse %d files, caches dropped ===\n", length(s)))
    t<-proc.time(); invisible(lapply(s, parse_one)); cat(sprintf("  COLD serial(1):   %.1f s\n", el(t)))
    ## NB: after the serial pass the sample is now warm; the wrapper drops caches again before the parallel cold run
    quit(save="no")
}
if (nzchar(Sys.getenv("PROF_COLD_PAR"))) {
    s <- files[seq_len(min(sample_n, length(files)))]
    nc <- max(cores)
    t<-proc.time(); invisible(mclapply(s, parse_one, mc.cores=nc, mc.preschedule=TRUE))
    cat(sprintf("  COLD parallel(%d): %.1f s\n", nc, el(t)))
    quit(save="no")
}

## ---- WARM-cache profile (realistic: the COLOC step just wrote these files) ----
## one full parallel parse warms the cache AND gives the Approach-B read cost
nc_full <- max(cores)
cat(sprintf("\n=== (1) full read+parse of all %d files, parallel cores=%d (also warms cache) ===\n", length(files), nc_full))
t<-proc.time(); rows <- mclapply(files, parse_one, mc.cores=nc_full, mc.preschedule=TRUE)
cat(sprintf("  full parallel read+parse: %.1f s\n", el(t)))
bad <- which(vapply(rows, function(x) is.null(x)||inherits(x,"try-error")||!is.data.frame(x), logical(1)))
cat(sprintf("  parse failures: %d\n", length(bad)))
rows <- rows[setdiff(seq_along(rows), bad)]

cat("\n=== (2) COMBINE cost on the parsed rows (the O(n^2) question) ===\n")
t<-proc.time(); b1 <- do.call(rbind, rows);            cat(sprintf("  do.call(rbind, list):  %.1f s  (%d rows)\n", el(t), nrow(b1)))
t<-proc.time(); b2 <- as.data.frame(rbindlist(rows));  cat(sprintf("  data.table::rbindlist: %.1f s  (%d rows)\n", el(t), nrow(b2)))
for (N in c(5000, 10000, 20000)) {
    if (length(rows) < N) next
    t<-proc.time(); acc<-data.frame(); for(r in rows[seq_len(N)]) acc<-rbind(acc,r); g<-el(t)
    cat(sprintf("  grow-by-rbind first %5d: %.1f s  -> O(n^2) extrapolated to %d ~ %.0f s\n",
                N, g, length(rows), g*(length(rows)/N)^2))
}

cat("\n=== (3) parallel read+parse SCALING (warm cache, sample) ===\n")
s <- files[seq_len(min(sample_n, length(files)))]
base <- NA
for (nc in cores) {
    t<-proc.time(); invisible(mclapply(s, parse_one, mc.cores=nc, mc.preschedule=TRUE)); e<-el(t)
    if (is.na(base)) base <- e
    cat(sprintf("  cores=%2d: %.1f s  (%.2fx vs serial)  [sample=%d -> full ~ %.0f s]\n",
                nc, e, base/e, length(s), e*(length(files)/length(s))))
}
cat("\n=== done ===\n")
