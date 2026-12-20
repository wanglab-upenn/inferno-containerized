#!/usr/bin/env bash
# profiling/annot-equiv-check.sh — equivalence gate for the annotation-pipeline parallelization.
#   repro : bash profiling/annot-equiv-check.sh repro   # run the scoped pipeline TWICE on the CURRENT
#           image, byte-diff the two runs (reproducibility), then save run-1's text outputs as golden.
#   check : bash profiling/annot-equiv-check.sh check    # run once on the (rebuilt) image -> diff text
#           outputs vs golden (byte, or canonical for flagged files); plots best-effort (set + nonzero).
# Gates ANNOTATION text outputs; excludes parameters/, logs/, run.log (timestamped) and plots (*.png/*.pdf).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
INDIR="$ROOT/_analysis/example-ibd"
DATA="${DATA:-/mnt/ssd1/inferno/data}"
MODE="${1:?usage: annot-equiv-check.sh repro|check}"
SCOPED="$INDIR/equiv_top_snps.txt"
GOLDEN="$ROOT/_analysis/reference/advanced/annot_golden"
CANON="$ROOT/profiling/annot-canon-files.txt"   # relative paths needing canonical (sorted) compare; may be absent/empty

# same 4 representative regions as equiv-check.sh (chr1 x2, chr6 MHC + non-MHC)
grep -E '	(rs3766606|rs6426833|rs17119|rs116392568)	' \
  "$INDIR/european_60_top_IBD_SNPs_by_GWAS.txt" > "$SCOPED"

run_pipeline() { # $1 = host outdir ; RUN_FLAGS=" " (single space) is non-null so the entrypoint default
  # ${RUN_FLAGS:=--run_gtex_coloc --run_lncrna_correlation} does NOT apply, and it word-splits to ZERO
  # flags -> annotation-only (no COLOC/lncRNA). Exercises Components B (Python) + C (R) only.
  local out="$1"
  [ -d "$out" ] && sudo rm -rf "$out"; mkdir -p "$out"
  docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp -v "$DATA":/data:ro -v "$INDIR":/inputs:ro -v "$out":/out \
    -e COLOC_CORES="${COLOC_CORES:-4}" \
    -e ANNOT_READ="${ANNOT_READ:-}" \
    -e KG_READ="${KG_READ:-}" \
    -e RSID_COL=18 -e POS_COL=3 -e PVAL_COL=11 -e CHR_COL=17 \
    -e A1_COL=19 -e A2_COL=20 -e MAF_COL=21 \
    -e CASE_PROP=0.3717534 -e SAMPLE_SIZE=34652 -e RUN_FLAGS=" " \
    inferno-advanced:dev \
    /inputs/EUR.IBD.gwas_info03_filtered.1kg_annotated.assoc \
    /inputs/equiv_top_snps.txt /out EQUIV >"$out/run.log" 2>&1 \
    || { echo "RUN FAILED ($out)"; tail -30 "$out/run.log"; exit 1; }
}

gated_files() { # $1 = root dir -> relative text-file paths, sorted
  # excludes: parameters/ + logs/ (timestamped), PLINK *.log (Start time/Hostname), *command_run_date*
  # (timestamp), and plots (*.png/*.pdf). What remains is the reproducible annotation text surface.
  (cd "$1" && find . -type f \
     ! -path './parameters/*' ! -path './logs/*' ! -name 'run.log' \
     ! -name '*.log' ! -name '*command_run_date*' \
     ! -name '*.png' ! -name '*.pdf' | LC_ALL=C sort)
}
plot_files() { (cd "$1" && find . -type f \( -name '*.png' -o -name '*.pdf' \) | LC_ALL=C sort); }

# compare two output trees A (reference) vs B; honors $CANON for canonical (sorted) compare. echoes diffs count.
compare_trees() { # $1 = ref dir ; $2 = cand dir ; returns nonzero on any diff
  local ref="$1" cand="$2" diffs=0
  if ! diff <(gated_files "$ref") <(gated_files "$cand") >/tmp/annot_setdiff.txt; then
    echo "FILE-SET MISMATCH:"; cat /tmp/annot_setdiff.txt; diffs=$((diffs+1))
  fi
  local f
  while IFS= read -r f; do
    [ -f "$cand/$f" ] || continue   # set mismatch already counted
    if [ -f "$CANON" ] && grep -qxF "$f" "$CANON"; then
      diff <(LC_ALL=C sort "$ref/$f") <(LC_ALL=C sort "$cand/$f") >/dev/null \
        || { echo "CANON DIFF: $f"; diffs=$((diffs+1)); }
    else
      cmp -s "$ref/$f" "$cand/$f" || { echo "BYTE DIFF: $f"; diffs=$((diffs+1)); }
    fi
  done < <(gated_files "$ref")
  # plots best-effort: same set + nonzero (NOTE only, never fails the gate)
  diff <(plot_files "$ref") <(plot_files "$cand") >/dev/null || echo "NOTE: plot set differs (best-effort, not gated)"
  local p
  while IFS= read -r p; do [ -s "$cand/$p" ] || echo "NOTE: empty/zero plot: $p"; done < <(plot_files "$cand")
  [ "$diffs" -eq 0 ]
}

if [ "$MODE" = repro ]; then
  A="$ROOT/_analysis/annot-equiv/run-a"; B="$ROOT/_analysis/annot-equiv/run-b"
  echo ">>> reproducibility: running scoped annotation pipeline TWICE on the current image…"
  run_pipeline "$A"; run_pipeline "$B"
  if compare_trees "$A" "$B"; then
    echo "REPRODUCIBLE: the two unmodified runs are byte-identical on all gated text outputs."
  else
    echo "NOT BYTE-REPRODUCIBLE — add the listed BYTE-DIFF paths to $CANON (canonical compare) and re-run repro;"
    echo "if a file is non-deterministic even after sorting, investigate before trusting the gate."
    exit 1
  fi
  echo ">>> saving golden from run-a…"
  sudo rm -rf "$GOLDEN"; mkdir -p "$GOLDEN"
  (cd "$A" && gated_files "$A" | tar -cf - -T -) | tar -C "$GOLDEN" -xf -
  plot_files "$A" > "$GOLDEN/PLOTS.manifest"
  echo "GOLDEN saved: $(gated_files "$GOLDEN" | grep -v '^./PLOTS.manifest$' | wc -l) text files; $(wc -l < "$GOLDEN/PLOTS.manifest") plots manifested."
else
  C="$ROOT/_analysis/annot-equiv/run-check"
  [ -d "$GOLDEN" ] || { echo "NO GOLDEN at $GOLDEN — run 'repro' on the unmodified image first"; exit 1; }
  echo ">>> check: running scoped annotation pipeline on the rebuilt image…"
  run_pipeline "$C"
  # rebuild a golden tree view that excludes the PLOTS.manifest sidecar for set-compare
  GREF="$ROOT/_analysis/annot-equiv/golden-view"; rm -rf "$GREF"; mkdir -p "$GREF"
  (cd "$GOLDEN" && find . -type f ! -name 'PLOTS.manifest' | tar -cf - -T -) | tar -C "$GREF" -xf -
  if compare_trees "$GREF" "$C"; then echo "ANNOT-EQUIV OK"; else echo "ANNOT-EQUIV FAILED"; exit 1; fi
fi
