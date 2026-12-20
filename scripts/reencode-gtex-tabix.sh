#!/usr/bin/env bash
# scripts/reencode-gtex-tabix.sh — orchestrate the order-preserving GTEx -> bgzip+tabix re-encode.
# Discovers .txt.gz files (a single file, a tissue dir, or the corpus root), runs the per-file encoder
# (scripts/reencode-gtex-one.sh) INSIDE inferno-advanced:dev (data dir mounted rw for this one-time prep),
# in parallel, idempotently. See docs/superpowers/specs/2026-06-14-coloc-tier1-tabix-design.md
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
IMG=inferno-advanced:dev
ONE="$ROOT/scripts/reencode-gtex-one.sh"
PARALLEL="${PARALLEL:-8}"
FORCE="${FORCE:-0}"
TARGET="${1:?usage: reencode-gtex-tabix.sh <file|dir>  (a .txt.gz, a tissue dir, or the GTEx_v6p_all_data root)}"
[ -x "$ONE" ] || { echo "FATAL: missing/x $ONE"; exit 1; }

if [ -f "$TARGET" ]; then FILES=("$TARGET")
else mapfile -t FILES < <(find "$TARGET" -type f -name '*_Analysis.v6p.all_snpgene_pairs.*.txt.gz' | sort); fi
[ "${#FILES[@]}" -gt 0 ] || { echo "FATAL: no GTEx .txt.gz under $TARGET"; exit 1; }
echo "re-encoding ${#FILES[@]} file(s); PARALLEL=$PARALLEL FORCE=$FORCE"

encode_one() {
  local gz="$1"; local tbx="${gz%.txt.gz}.txt.tbx.gz"
  if [ "${FORCE:-0}" != 1 ] && [ -s "$tbx" ] && [ -s "$tbx.tbi" ] && [ "$tbx" -nt "$gz" ] && [ "$tbx.tbi" -nt "$gz" ]; then
    echo "SKIP up-to-date: $tbx"; return 0; fi
  local dir base; dir="$(dirname "$gz")"; base="$(basename "$gz")"
  docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp --entrypoint bash -v "$ONE":/enc.sh:ro -v "$dir":/w "$IMG" /enc.sh "/w/$base"
}
export -f encode_one; export IMG ONE FORCE
printf '%s\n' "${FILES[@]}" | xargs -P "$PARALLEL" -I{} bash -c 'encode_one "$@"' _ {}
echo "re-encode complete."
