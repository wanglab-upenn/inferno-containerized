#!/usr/bin/env bash
# scripts/reencode-annot-tabix.sh — orchestrate the annotation-corpus bgzip+tabix re-encode IN-IMAGE.
#   gtex  <snpgenes-dir-or-file>     : re-encode each *.snpgenes (idempotent, parallel)
#   homer <bedfile> <seqfile>        : re-encode the single combined HOMER bed+seq
# Mirrors scripts/reencode-gtex-tabix.sh (in-image bgzip/tabix, idempotent, atomic).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
IMG=inferno-advanced:dev
ONE="$ROOT/scripts/reencode-annot-one.sh"
PARALLEL="${PARALLEL:-8}"; FORCE="${FORCE:-0}"
KIND="${1:?usage: reencode-annot-tabix.sh <gtex <dir|file> | homer <bed> <seq>>}"
[ -x "$ONE" ] || { echo "FATAL: missing/x $ONE"; exit 1; }

enc() { # $1 = host data dir to mount ; rest = in-container args to reencode-annot-one.sh
  local dir="$1"; shift
  docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp --entrypoint bash -v "$ONE":/enc.sh:ro -v "$dir":/w "$IMG" /enc.sh "$@"
}

if [ "$KIND" = gtex ]; then
  TARGET="${2:?gtex needs <dir|file>}"
  if [ -f "$TARGET" ]; then FILES=("$TARGET"); else mapfile -t FILES < <(find "$TARGET" -type f -name '*.snpgenes' | sort); fi
  [ "${#FILES[@]}" -gt 0 ] || { echo "FATAL: no .snpgenes under $TARGET"; exit 1; }
  echo "re-encoding ${#FILES[@]} .snpgenes; PARALLEL=$PARALLEL FORCE=$FORCE"
  enc_gtex() { local f="$1"; local tbx="${f}.tbx.gz"
    if [ "${FORCE:-0}" != 1 ] && [ -s "$tbx" ] && [ -s "$tbx.tbi" ] && [ "$tbx" -nt "$f" ]; then echo "SKIP up-to-date: $tbx"; return 0; fi
    local d b; d="$(dirname "$f")"; b="$(basename "$f")"; enc "$d" gtex "/w/$b"; }
  export -f enc_gtex enc; export IMG ONE FORCE
  printf '%s\n' "${FILES[@]}" | xargs -P "$PARALLEL" -I{} bash -c 'enc_gtex "$@"' _ {}
elif [ "$KIND" = homer ]; then
  BED="${2:?homer needs <bed>}"; SEQ="${3:?homer needs <seq>}"; tbx="${BED}.tbx.gz"
  if [ "${FORCE:-0}" != 1 ] && [ -s "$tbx" ] && [ -s "$tbx.tbi" ] && [ "$tbx" -nt "$BED" ]; then echo "SKIP up-to-date: $tbx"; exit 0; fi
  d="$(dirname "$BED")"; [ "$(dirname "$SEQ")" = "$d" ] || { echo "FATAL: bed and seq must share a dir (single mount)"; exit 1; }
  enc "$d" homer "/w/$(basename "$BED")" "/w/$(basename "$SEQ")"
else echo "unknown KIND: $KIND"; exit 2; fi
echo "re-encode complete."
