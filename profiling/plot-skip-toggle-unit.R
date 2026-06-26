#!/usr/bin/env Rscript
## plot-skip-toggle-unit.R — in-image mechanism gate for INFERNO_PLOTS.
## Proves the toggle parse/validate contract + the MAKE_PLOTS predicate the production change uses.
## Run: docker run --rm --user $(id -u):$(id -g) -e HOME=/tmp \
##        -v "$PWD/profiling/plot-skip-toggle-unit.R":/u.R:ro --entrypoint Rscript inferno-advanced:dev /u.R
ok <- TRUE
say <- function(label, cond){ cat(if(cond)"PASS  " else "FAIL  ", label, "\n"); if(!cond) ok <<- FALSE }

## the exact production logic (mirrors what Task 3 prepends to each script)
parse_plots <- function(v){
    if(!nzchar(v)) v <- "on"
    if(!(v %in% c("on","off"))) stop("INFERNO_PLOTS must be 'on' or 'off', got: '", v, "'")
    v
}
make_plots <- function(v) parse_plots(v) != "off"

say("parse on",            parse_plots("on")  == "on")
say("parse off",           parse_plots("off") == "off")
say("parse empty -> on",   parse_plots("")    == "on")
say("garbage fails loud",  inherits(try(parse_plots("yes"), silent=TRUE), "try-error"))
say("MAKE_PLOTS on  => TRUE",  make_plots("on")  == TRUE)
say("MAKE_PLOTS off => FALSE", make_plots("off") == FALSE)
say("MAKE_PLOTS ''  => TRUE",  make_plots("")    == TRUE)

cat(if(ok) "\nUNIT OK\n" else "\nUNIT FAILED\n")
quit(save="no", status=if(ok) 0 else 1)
