#!/usr/bin/env bash
# scripts/verify-config-paths.sh — authoritative check: every file/dir path in the rendered
# config resolves on the host data root (the dir that mounts to /data in the container).
set -euo pipefail
D="${DATA:-/mnt/ssd1/inferno/data}"
HERE="$(cd "$(dirname "$0")/.." && pwd)"
rendered=$(INFERNO_DATA="$D" KG_POP=EUR LD_THRESH=0.7 LD_AREA=500000 \
           envsubst '${INFERNO_DATA} ${KG_POP} ${LD_THRESH} ${LD_AREA}' \
           < "$HERE/pipeline/config.template.cfg")
miss=0
# pull every quoted value that points under the data root, strip quotes + trailing slash, stat it
while read -r path; do
  [ -z "$path" ] && continue
  if [ -e "$path" ]; then echo "OK   $path"; else echo "MISS $path"; miss=1; fi
done < <(echo "$rendered" | grep -oE '"'"$D"'[^"]*"' | tr -d '"' | sed 's:/*$::' | sort -u)
# the code also needs KG_DIR/sorted_files/<POP>/ at runtime (line 188 of INFERNO.py)
if [ -d "$D/1000_genomes/phase3/sorted_files/EUR" ]; then
  echo "OK   1000_genomes/phase3/sorted_files/EUR (LD-expansion panel)"
else
  echo "MISS 1000_genomes/phase3/sorted_files/EUR (LD-expansion panel)"; miss=1
fi
[ "$miss" -eq 0 ] && echo "ALL CONFIG PATHS RESOLVE" || { echo "FAILED: some config paths missing"; exit 1; }
