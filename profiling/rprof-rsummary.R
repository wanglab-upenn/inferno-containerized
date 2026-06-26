## profiling/rprof-rsummary.R — Rprof wrapper for the R summary step.
## commandArgs(trailingOnly=TRUE) are passed straight through to the sourced orchestrator,
## which reads them via its own commandArgs() call. Run serially (COLOC_CORES=1) so Rprof
## sees all work in one process (mclapply forks would hide child time from the parent profile).
## keep.source MUST be TRUE when the orchestrator source()s the analyze_*.R helpers, otherwise
## line.profiling records no srcrefs and summaryRprof(lines="show") collapses to "<no location>".
options(keep.source=TRUE)
prof_out <- Sys.getenv("RPROF_OUT", "/out/rsummary.prof")
Rprof(prof_out, line.profiling=TRUE, interval=0.02)
source("/opt/inferno/code/INFERNO/analysis_scripts/Rscript_run_full_analysis.R", keep.source=TRUE)
Rprof(NULL)
cat("\n===== by FUNCTION self time (top 30) — works regardless of srcrefs =====\n")
print(head(summaryRprof(prof_out)$by.self, 30))
cat("\n===== by LINE self time (top 40) — needs keep.source =====\n")
print(head(summaryRprof(prof_out, lines="show")$by.line, 40))
cat("\n===== total sampled time (s) =====\n")
print(summaryRprof(prof_out)$sampling.time)
