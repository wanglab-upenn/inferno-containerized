#!/usr/bin/env bash
# scripts/run-example.sh — run the SCZ2 example through inferno-pipeline.
set -euo pipefail
DATA="${DATA:-/mnt/ssd1/inferno/data}"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
IN="$ROOT/examples/SCZ2_128_top_variants_INFERNO_input.no_chrX.txt"
OUT="$ROOT/_analysis/example/out"
rm -rf "$OUT"; mkdir -p "$OUT"
# --user keeps output files host-owned (otto); HOME=/tmp keeps R/tools happy as a non-root uid.
docker run --rm \
  --user "$(id -u):$(id -g)" -e HOME=/tmp \
  -v "$DATA":/data:ro \
  -v "$IN":/work/input.txt:ro \
  -v "$OUT":/work/out \
  -e KG_POP=EUR -e LD_THRESH=0.7 -e LD_AREA=500000 \
  inferno-pipeline:dev /work/input.txt /work/out SCZ2_128 2>&1 | tee "$OUT/run.log"
