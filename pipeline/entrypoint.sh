#!/usr/bin/env bash
# pipeline/entrypoint.sh — render config from env, then run INFERNO core pipeline.
set -euo pipefail
: "${INFERNO_DATA:=/data}"
: "${KG_POP:=EUR}"
: "${LD_THRESH:=0.7}"
: "${LD_AREA:=500000}"
export INFERNO_DATA KG_POP LD_THRESH LD_AREA

# usage: entrypoint.sh <input_file> <outdir> <outprefix>
# (3-arg form: the .cfg is rendered here from env, so it is NOT a positional arg — this
#  intentionally differs from the spec's prose `INFERNO.py <input> <cfg> <outdir> <prefix>`.
#  INFERNO.py's real positional order is: top_snpf cfg_file outdir outprefix.)
INPUT="${1:?input file required}"
OUTDIR="${2:?outdir required}"
PREFIX="${3:?outprefix required}"
mkdir -p "$OUTDIR"
CFG="$OUTDIR/${PREFIX}_config.cfg"
# render only the four known vars (defensive: leaves any other $… untouched)
envsubst '${INFERNO_DATA} ${KG_POP} ${LD_THRESH} ${LD_AREA}' \
  < /opt/inferno/config.template.cfg > "$CFG"

cd /opt/inferno/code/INFERNO
exec python -u INFERNO.py "$INPUT" "$CFG" "$OUTDIR" "$PREFIX" --cluster_system shell
