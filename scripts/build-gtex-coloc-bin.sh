#!/usr/bin/env bash
# scripts/build-gtex-coloc-bin.sh — build the pre-parsed GTEx files colocalization reads with COLOC_READ=bin.
# For each <tissue>_Analysis.v6p.all_snpgene_pairs.<chr>.txt.tbx.gz (made by scripts/reencode-gtex-tabix.sh)
# writes a .txt.bin next to it: the gene, variant and p-value columns, already parsed, in 250 kb blocks.
# About 30% of the tabix file's size; colocalization reads it 5-6 times faster. Skips files already built
# (a .txt.bin newer than its .txt.tbx.gz) unless FORCE=1. Each file is read back and checked before use.
#
#   PARALLEL=4 bash scripts/build-gtex-coloc-bin.sh <file|tissue dir|GTEx_v6p_all_data root>
#
# Env: PARALLEL (default 4; each build holds up to ~2 GB of memory), FORCE, NICE=1 to build at low CPU and
# disk priority (for a server that keeps serving while it builds), IMG (default inferno-advanced:dev).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
IMG="${IMG:-inferno-advanced:dev}"
ONE="$ROOT/scripts/build-gtex-coloc-bin.R"
PARALLEL="${PARALLEL:-4}"; FORCE="${FORCE:-0}"; NICE="${NICE:-0}"
TARGET="${1:?usage: build-gtex-coloc-bin.sh <file|dir>  (a .txt.tbx.gz, a tissue dir, or the GTEx_v6p_all_data root)}"
[ -f "$ONE" ] || { echo "FAIL: missing $ONE" >&2; exit 1; }

if [ -f "$TARGET" ]; then FILES=("$(realpath "$TARGET")")
else mapfile -t FILES < <(find "$(realpath "$TARGET")" -type f -name '*_Analysis.v6p.all_snpgene_pairs.*.txt.tbx.gz' | sort); fi
[ "${#FILES[@]}" -gt 0 ] || { echo "FAIL: no GTEx .txt.tbx.gz under $TARGET (run scripts/reencode-gtex-tabix.sh first)" >&2; exit 1; }
echo "building ${#FILES[@]} pre-parsed file(s); PARALLEL=$PARALLEL FORCE=$FORCE NICE=$NICE"

build_one() {
  local tbx="$1" bin="${1%.txt.tbx.gz}.txt.bin" dir base pre=()
  if [ "$FORCE" != 1 ] && [ -s "$bin" ] && [ "$bin" -nt "$tbx" ]; then echo "SKIP up to date: $(basename "$bin")"; return 0; fi
  dir="$(dirname "$tbx")"; base="$(basename "$tbx")"
  [ "$NICE" = 1 ] && pre=(nice -n 19 ionice -c3)
  "${pre[@]}" docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp ${NICE_DOCKER:+--cpu-shares 128} \
    -v "$ONE":/build.R:ro -v "$dir":/w --entrypoint Rscript "$IMG" /build.R "/w/$base" "/w/${base%.txt.tbx.gz}.txt.bin"
}
export -f build_one; export IMG ONE FORCE NICE
[ "$NICE" = 1 ] && export NICE_DOCKER=1
printf '%s\n' "${FILES[@]}" | xargs -P "$PARALLEL" -I{} bash -c 'build_one "$@"' _ {}

missing=0
for f in "${FILES[@]}"; do [ -s "${f%.txt.tbx.gz}.txt.bin" ] || { echo "MISSING ${f%.txt.tbx.gz}.txt.bin" >&2; missing=$((missing+1)); }; done
[ "$missing" = 0 ] || { echo "FAIL: $missing file(s) not built" >&2; exit 1; }
echo "done: ${#FILES[@]} pre-parsed file(s) in place."
