#!/usr/bin/env Rscript
## profiling/analyze-profile.R — summarize the COLOC compute-loop attribution emitted by the
## instrumented script (profiling/gtex_gwas_colocalization_analysis.instrumented.R, COLOC_PROFILE=1).
## One row per (chr,tissue) worker task, with step-attributed elapsed (_e) and CPU (_c) seconds.
## CPU columns (user+sys per fork) are immune to parallel descheduling -> the right basis for
## proportions. Usage: Rscript analyze-profile.R <dir-containing-_prof3_*.tsv>
args <- commandArgs(trailingOnly=TRUE)
dir <- if(length(args) >= 1) args[1] else "."
files <- list.files(dir, pattern="^_prof3_.*\\.tsv$", full.names=TRUE)
if(length(files) == 0) { cat("No _prof3_*.tsv files found in", dir, "\n"); quit(status=1) }

df <- do.call(rbind, lapply(files, function(f)
  read.table(f, header=TRUE, sep="\t", quote="", stringsAsFactors=FALSE)))

steps <- c("read","findgenes","genename","match","coloc","roundtrip","fullwrite")
labels <- c(read="eqtl read (tabix/zcat)", findgenes="find_genes + gene-set subset",
            genename="gene_name grep (L412)", match="SNP match/parse prep",
            coloc="coloc.abf  (CRAN dep, irreducible)", roundtrip="summary round-trip (Variant A)",
            fullwrite="full_results.txt write")

cpu <- sapply(steps, function(s) sum(df[[paste0(s,"_c")]], na.rm=TRUE))
ela <- sapply(steps, function(s) sum(df[[paste0(s,"_e")]], na.rm=TRUE))
task_cpu <- sum(df$task_cpu, na.rm=TRUE); task_ela <- sum(df$task_elapsed, na.rm=TRUE)
other_cpu <- max(0, task_cpu - sum(cpu))            # fork setup, dir.create, cats, emit
n_coloc <- sum(df$n_coloc, na.rm=TRUE); n_genes <- sum(df$n_genes, na.rm=TRUE)
ncores <- suppressWarnings(as.integer(Sys.getenv("COLOC_CORES", "")))

cat(sprintf("\n==== COLOC COMPUTE-LOOP ATTRIBUTION (%d task rows, %d files) ====\n", nrow(df), length(files)))
cat(sprintf("coloc.abf calls: %d   genes processed: %d\n", n_coloc, n_genes))
cat(sprintf("summed task CPU: %.1f s   summed task wall: %.1f s   (across all workers)\n", task_cpu, task_ela))
if(!is.na(ncores) && ncores > 0)
  cat(sprintf("=> CPU-bound steps project to ~%.0f s wall at %d cores (perfect scaling upper bound)\n",
              task_cpu/ncores, ncores))

cat("\n-- share of total worker CPU (contention-robust) --\n")
ord <- order(-cpu)
for(i in ord) cat(sprintf("  %-34s %9.1f s  (%5.1f%%)   wall %9.1f s\n",
                          labels[steps[i]], cpu[i], 100*cpu[i]/task_cpu, ela[steps[i]]))
cat(sprintf("  %-34s %9.1f s  (%5.1f%%)\n", "other (fork/dir.create/cats/emit)", other_cpu, 100*other_cpu/task_cpu))

cat("\n-- per-call / per-gene unit costs (CPU) --\n")
cat(sprintf("  coloc.abf      : %.2f ms/call   (the irreducible floor)\n", 1000*cpu["coloc"]/max(n_coloc,1)))
cat(sprintf("  gene_name grep : %.2f ms/gene   total %.1f s over %d gene-iterations\n",
            1000*cpu["genename"]/max(n_genes,1), cpu["genename"], n_genes))
cat(sprintf("  full_results wr: %.2f ms/call   total %.1f s (load-bearing output)\n",
            1000*cpu["fullwrite"]/max(n_coloc,1), cpu["fullwrite"]))

cat("\n-- top 10 tasks by CPU --\n")
o <- order(-df$task_cpu)[1:min(10, nrow(df))]
for(i in o) cat(sprintf("  %6.1f s cpu  %-6s %-26s genes=%d coloc=%d\n",
                        df$task_cpu[i], df$chr[i], substr(df$tissue[i],1,26), df$n_genes[i], df$n_coloc[i]))
cat("\n")
