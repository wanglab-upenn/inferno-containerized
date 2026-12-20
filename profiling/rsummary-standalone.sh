#!/usr/bin/env bash
# profiling/rsummary-standalone.sh — run ONLY the R summary step, in-image, against a staged
# annotation output dir, with the host analysis_scripts bind-mounted (so edits apply WITHOUT a
# rebuild). Times the run. Optionally profiles with Rprof. Operates on a scratch COPY so the
# pristine stage stays clean; byte-diffs analysis_results vs the golden when one is given.
#   usage: rsummary-standalone.sh <staged-input-dir> <golden-dir|-> [cores] [rprof]
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DATA="${DATA:-/mnt/ssd1/inferno/data}"
STAGE="${1:?usage: rsummary-standalone.sh <staged-input-dir> <golden-dir|-> [cores] [rprof]}"
GOLDEN="${2:-}"
CORES="${3:-1}"
RPROF="${4:-}"   # pass "rprof" to profile
SCRIPTS="$ROOT/pipeline/vendor/inferno-code/analysis_scripts"
SCRATCH="$ROOT/_analysis/rsummary-scratch"
[ -d "$SCRATCH" ] && sudo rm -rf "$SCRATCH"; cp -a "$STAGE" "$SCRATCH"
docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp \
  -v "$DATA":/data:ro \
  -v "$SCRATCH":/out \
  -v "$SCRIPTS":/opt/inferno/code/INFERNO/analysis_scripts:ro \
  -v "$ROOT/profiling":/prof:ro \
  -e COLOC_CORES="$CORES" -e RPROF_OUT=/out/rsummary.prof \
  --entrypoint bash inferno-advanced:dev -lc '
    set -e
    cd /opt/inferno/code/INFERNO
    ## regenerate analysis_results fresh so stale files from the staged copy cannot pollute the byte-diff
    rm -rf /out/analysis_results
    PARAMF=$(ls /out/parameters/*_parameters.txt | head -1)
    PREFIX=$(awk -F"\t" "\$1==\"outprefix\"{print \$2}" "$PARAMF")
    F5=/data/FANTOM5/Enhancers/fantom5_classes.txt
    GTEX=/data/GTEx/gtex_classes.txt
    ROADMAP=/data/roadmap/roadmap_classes.txt
    if [ "'"$RPROF"'" = "rprof" ]; then
      Rscript /prof/rprof-rsummary.R ./analysis_scripts "$PARAMF" "$PREFIX" TRUE "$F5" "$GTEX" "$ROADMAP"
    else
      ## portable wall-clock (GNU /usr/bin/time is not present in the image); print one parseable line
      _t0=$(date +%s)
      Rscript ./analysis_scripts/Rscript_run_full_analysis.R ./analysis_scripts "$PARAMF" "$PREFIX" TRUE "$F5" "$GTEX" "$ROADMAP"
      echo "RSUMMARY_ELAPSED_SEC=$(( $(date +%s) - _t0 ))"
    fi
  '
if [ -n "${GOLDEN}" ] && [ "${GOLDEN}" != "-" ]; then
  ## byte-diff the TEXT outputs only. Plots (*.png/*.pdf) are NOT byte-reproducible (cairo embeds
  ## timestamps; they differ run-to-run even on identical code) — annot-equiv-check.sh excludes them
  ## for the same reason, and they are transitively protected (identical data frames -> same plot).
  echo ">>> byte-diff analysis_results TEXT outputs vs golden (plots excluded, as in annot-equiv-check)"
  diff -rq --exclude='*.png' --exclude='*.pdf' --exclude='*command_run_date*' --exclude='*.log' \
    "$GOLDEN" "$SCRATCH/analysis_results" && echo "RSUMMARY BYTE-IDENTICAL" \
    || { echo "RSUMMARY DIFFERS — see above"; exit 1; }
fi
