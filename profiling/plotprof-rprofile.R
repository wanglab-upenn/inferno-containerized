# profiling/plotprof-rprofile.R — plotting-attribution shim, injected via R_PROFILE_USER so EVERY
# Rscript the pipeline spawns (COLOC, lncRNA, the annotation Rscript_run_full_analysis.R, enhancer,
# webgestalt) picks it up with no script edits / no image rebuild. It wraps the graphics-device
# lifecycle: pdf()/png() record a start time, dev.off() logs the elapsed open->close window (= the
# figure's build+render+write time) as one row per figure. Side-channel only — changes NO output.
#
# Usage: docker run ... -e R_PROFILE_USER=/prof/plotprof-rprofile.R -e PLOTPROF_FILE=/out/_plotprof.tsv
# Row format: PLOTPROF<TAB><script-basename><TAB><pid><TAB><elapsed_sec>
# Aggregate per script with profiling/plotprof-aggregate.sh.
local({
  args <- commandArgs(FALSE)
  fa <- grep("^--file=", args, value = TRUE)
  script <- if (length(fa)) basename(sub("^--file=", "", fa[1])) else "interactive"
  out <- Sys.getenv("PLOTPROF_FILE", unset = "/out/_plotprof.tsv")
  ge <- globalenv()
  wrap_open <- function(orig) function(...) {
    assign(".PLOTPROF_T0", proc.time()[["elapsed"]], envir = ge)
    orig(...)
  }
  assign("pdf", wrap_open(grDevices::pdf), envir = ge)
  assign("png", wrap_open(grDevices::png), envir = ge)
  .orig_devoff <- grDevices::dev.off
  assign("dev.off", function(...) {
    r <- .orig_devoff(...)
    t0 <- mget(".PLOTPROF_T0", envir = ge, ifnotfound = list(NULL))[[1]]
    if (!is.null(t0)) {
      cat(sprintf("PLOTPROF\t%s\t%d\t%.3f\n", script, Sys.getpid(),
                  proc.time()[["elapsed"]] - t0),
          file = out, append = TRUE)
      assign(".PLOTPROF_T0", NULL, envir = ge)
    }
    r
  }, envir = ge)
})
