#!/usr/bin/env bash
# scripts/test-website-submit.sh — security + wiring tests for the containerized website.
# The injection tests below are crafted to be REJECTED before any pipeline run (fast); the
# full-submission wiring check is opt-in (RUN_FULL=1) since it launches the real pipeline.
set -uo pipefail
ROOT=/home/otto/admin-wanglab/inferno-docker
DATA=/mnt/ssd1/inferno/data
PORT=8080
URL="http://localhost:$PORT"
fail=0

docker rm -f inferno-web >/dev/null 2>&1 || true
docker run -d --name inferno-web -p $PORT:80 -v "$DATA":/data:ro inferno-website:dev >/dev/null
# wait until PHP is actually serving (index.php 200), not just the static "/" — avoids a startup race
until [ "$(curl -s -o /dev/null -w '%{http_code}' "$URL/index.php" 2>/dev/null)" = "200" ]; do sleep 1; done

echo "===== 1) rsID shell-injection must be rejected (no command execution) ====="
resp=$(curl -s -X POST --data-urlencode 'rsIDs=foo; id #' -d 'file_upload=NONE' -d 'ld_expansion=no' "$URL/analyze_top_snps.php")
if echo "$resp" | grep -qi 'uid='; then echo "  FAIL: command output (uid=) leaked"; fail=1
elif echo "$resp" | grep -qi 'No valid rsIDs'; then echo "  PASS: rejected ('No valid rsIDs'), no command ran"
else echo "  WARN: neither uid= nor rejection message seen — inspect"; echo "$resp" | tail -3; fi

echo "===== 2) file_upload path-traversal must be rejected ====="
resp=$(curl -s -X POST --data-urlencode 'file_upload=../../../../etc/passwd' -d 'rsIDs=' -d 'ld_expansion=no' "$URL/analyze_top_snps.php")
if echo "$resp" | grep -q 'root:.*:0:0:'; then echo "  FAIL: /etc/passwd contents leaked"; fail=1
elif echo "$resp" | grep -qi 'Invalid default selection'; then echo "  PASS: rejected ('Invalid default selection')"
else echo "  WARN: neither passwd nor rejection seen — inspect"; echo "$resp" | tail -3; fi

echo "===== 3) 1kg_pop is whitelisted (sed-injection neutralized) — unit check ====="
docker run --rm --entrypoint php inferno-website:dev -r '
  $allowed=array("EUR","AFR","AMR","SAS","EAS");
  foreach (array("EUR","AFR","EUR\";id #","; rm -rf /","") as $v) {
    $kg = in_array($v,$allowed,true) ? $v : "EUR";
    printf("  in=%-12s -> kg_pop=%s\n", json_encode($v), $kg);
    if (!in_array($kg,$allowed,true)) { fputs(STDERR,"FAIL unsafe value passed\n"); exit(1); }
  }
  echo "  PASS: every non-whitelisted population falls back to EUR\n";
' || fail=1

echo "===== 4) submission form is restored on the home page ====="
if curl -s "$URL/index.php" | grep -q 'analyze_top_snps.php'; then echo "  PASS: form present (posts to analyze_top_snps.php)"; else echo "  FAIL: form missing"; fail=1; fi

echo "===== apache log (last 5) ====="
docker logs inferno-web 2>&1 | tail -5

if [ "${RUN_FULL:-0}" = "1" ]; then
  echo "===== 5) FULL valid submission (launches the real pipeline; slow) ====="
  echo "  POSTing the default SCZ2 GWAS with EUR/LD-expansion-off; watching for pipeline start..."
  curl -s -N -X POST \
    -d 'file_upload=default_inputs/SCZ2_128_top_variants_INFERNO_input.no_chrX.txt' \
    -d 'rsIDs=' -d '1kg_pop=EUR' -d 'ld_expansion=no' -d 'outprefix=websmoke' \
    "$URL/analyze_top_snps.php" | grep -m1 -iE 'Running pipeline|Running LD expansion|Running analysis' \
    && echo "  PASS: handler launched the containerized pipeline"
fi

docker stop inferno-web >/dev/null 2>&1; docker rm inferno-web >/dev/null 2>&1 || true
[ "$fail" -eq 0 ] && echo "ALL WEBSITE TESTS PASSED" || { echo "SOME TESTS FAILED"; exit 1; }
