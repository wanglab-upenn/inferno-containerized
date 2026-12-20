#!/usr/bin/env bash
# profiling/run-coloc-profile.sh — one-off profiling pass for the GTEx COLOC step.
#
# Runs the canonical IBD command in inferno-advanced:dev, but bind-mounts the INSTRUMENTED COLOC
# script (profiling/gtex_gwas_colocalization_analysis.instrumented.R) over the in-image copy and
# sets COLOC_PROFILE=1. The instrumentation is pure side-channel: it emits per-(chr,region,tissue)
# timing rows and changes NO analytical output (verified: whitespace-insensitive diff vs the
# production script is purely additive). No image rebuild required.
#
# Output: a separate dir (out-profile/) so this never clobbers the validation run or the oracle
# comparison. Timing rows land in:
#   out-profile/gtex_gwas_colocalization_analysis/tables/gtex_coloc/_profile_<pid>.tsv  (one per worker)
#
# Cores: defaults to COLOC_CORES=1 for CLEAN per-decompression timing (no inter-worker disk
# contention skewing the numbers). Override with `COLOC_CORES=8 ...` to profile the realistic
# parallel run instead (faster wall-clock, decompress_sec inflated by contention — the
# decompress-vs-coloc ratio still holds, only more so).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
INDIR="$ROOT/_analysis/example-ibd"
OUT="$ROOT/_analysis/example-ibd/out-profile"
INST="$ROOT/profiling/gtex_gwas_colocalization_analysis.instrumented.R"
IMG_SCRIPT=/opt/inferno/code/INFERNO/src/gtex_gwas_colocalization_analysis.R
PREFIX=IBD_60_European_GWAS
DATA="${DATA:-/mnt/ssd1/inferno/data}"
CORES="${COLOC_CORES:-1}"

[ -f "$INST" ] || { echo "FAIL: instrumented script not found at $INST"; exit 2; }
# refuse to collide with a running advanced container (e.g. an in-flight validation)
if docker ps --filter ancestor=inferno-advanced:dev --format '{{.Names}}' | grep -q .; then
  echo "FAIL: an inferno-advanced:dev container is already running. Wait for it to finish"
  echo "      (this profiling pass is I/O-heavy and would contend on the same SSD)."
  docker ps --filter ancestor=inferno-advanced:dev --format '  {{.Names}}\t{{.Status}}'
  exit 3
fi

# fresh output dir (container writes as root; clear with sudo)
if [ -d "$OUT" ]; then sudo rm -rf "$OUT"; fi
mkdir -p "$OUT"

echo ">>> COLOC profiling run (COLOC_CORES=$CORES, COLOC_PROFILE=1) — instrumented, side-channel only"
set +e
docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp \
  -v "$DATA":/data:ro \
  -v "$INDIR":/inputs:ro \
  -v "$OUT":/out \
  -v "$INST":"$IMG_SCRIPT":ro \
  -e COLOC_PROFILE=1 \
  -e COLOC_CORES="$CORES" \
  -e RSID_COL=18 -e POS_COL=3 -e PVAL_COL=11 -e CHR_COL=17 \
  -e A1_COL=19 -e A2_COL=20 -e MAF_COL=21 \
  -e CASE_PROP=0.3717534 -e SAMPLE_SIZE=34652 \
  -e RUN_FLAGS="--run_gtex_coloc" \
  inferno-advanced:dev \
  /inputs/EUR.IBD.gwas_info03_filtered.1kg_annotated.assoc \
  /inputs/european_60_top_IBD_SNPs_by_GWAS.txt \
  /out "$PREFIX" > "$OUT/profile-run.log" 2>&1
rc=$?
set -e
tail -15 "$OUT/profile-run.log"
[ "$rc" -eq 0 ] || echo "WARN: container exit $rc — inspect $OUT/profile-run.log"

PROF_DIR="$OUT/gtex_gwas_colocalization_analysis/tables/gtex_coloc"
echo; echo ">>> profile rows written:"
ls -l "$PROF_DIR"/_prof3_*.tsv 2>/dev/null || { echo "NONE — COLOC may not have reached the tissue loop; check the log."; exit 1; }
echo; echo ">>> aggregating…"
docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp \
  -v "$PROF_DIR":/prof:ro \
  -v "$ROOT/profiling/analyze-profile.R":/analyze.R:ro \
  -e COLOC_CORES="$CORES" \
  --entrypoint Rscript inferno-advanced:dev /analyze.R /prof
