#!/usr/bin/env bash
# profiling/dataplane-bench.sh — COLOC data-plane read benchmark (tabix vs Parquet vs Tier-0).
# Standalone spike: no production code, no coloc.abf, no oracle. See
# docs/superpowers/specs/2026-06-14-coloc-dataplane-benchmark-design.md
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DATA="${DATA:-/mnt/ssd1/inferno/data}"
GZ="$DATA/advanced/GTEx_v6p_all_data/Whole_Blood/Whole_Blood_Analysis.v6p.all_snpgene_pairs.chr1.txt.gz"
TAGS="$ROOT/_analysis/example-ibd/european_60_top_IBD_SNPs_by_GWAS.txt"
SCRATCH="$ROOT/_analysis/dataplane-bench"
TBX="$SCRATCH/wb_chr1.tbx.gz"
PARQUET="$SCRATCH/wb_chr1.parquet"
RESULTS="$ROOT/profiling/dataplane-bench-results.txt"
DUCKDB=/snap/bin/duckdb
IMG=inferno-advanced:dev
FLANK=1000000

mkdir -p "$SCRATCH"
[ -s "$GZ" ]  || { echo "FATAL: GTEx file missing: $GZ"; exit 1; }
[ -s "$TAGS" ] || { echo "FATAL: IBD tag file missing: $TAGS"; exit 1; }

# chr1 IBD windows as bare-chr "1:start-end" (±FLANK around each chr1 tag position, clamped at 0)
mapfile -t WINDOWS < <(awk -F'\t' -v f="$FLANK" '$1=="chr1"{s=$4-f; if(s<0)s=0; print "1:"s"-"$4+f}' "$TAGS")
[ "${#WINDOWS[@]}" -gt 0 ] || { echo "FATAL: no chr1 tag windows extracted from $TAGS"; exit 1; }
SPARSE="${WINDOWS[0]}"   # one locus for the sparse workload + correctness
echo "chr1 IBD windows (${#WINDOWS[@]}): ${WINDOWS[*]}"
echo "sparse window: $SPARSE"

# helper: drop the host page cache so the next read is COLD (Tier-0.6 proved this phase is cold-bound)
drop_caches(){ sudo sh -c 'sync; echo 3 > /proc/sys/vm/drop_caches' 2>/dev/null || { echo "WARN: cannot drop caches (need sudo); cold numbers will equal warm"; return 1; }; }

# in-image R reader (Tier-0 / tabix). args: strategy out-or-dash window...
rread(){ docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp -v "$DATA":/data:ro -v "$SCRATCH":/scratch -v "$ROOT/profiling":/prof:ro \
           --entrypoint Rscript "$IMG" /prof/dataplane-bench-read.R "$@"; }

# container-side paths for the in-image reader (input file arg): gz via /data, tabix re-encode via /scratch
GZ_CTR="/data/advanced/GTEx_v6p_all_data/Whole_Blood/Whole_Blood_Analysis.v6p.all_snpgene_pairs.chr1.txt.gz"
TBX_CTR="/scratch/wb_chr1.tbx.gz"

# ---- one-time re-encode: bgzip+tabix and Parquet (measured once) ----
encode_tabix(){
  # prepend bare-chr + pos columns parsed from variant_id, bgzip, index by (col1=seq, col2=pos).
  # the source is position-sorted, but sort defensively so tabix never rejects the index.
  local t0=$SECONDS
  zcat "$GZ" | awk -F'\t' 'BEGIN{OFS="\t"} {n=split($2,a,"_"); print a[1], a[2], $0}' \
    | sort -t$'\t' -k1,1 -k2,2n | bgzip > "$TBX"
  tabix -s1 -b2 -e2 "$TBX"
  echo "TABIX_ENCODE_S=$((SECONDS-t0)) TABIX_SIZE=$(du -b "$TBX" "$TBX.tbi" | awk '{s+=$1}END{print s}')"
}
encode_parquet(){
  local t0=$SECONDS
  "$DUCKDB" -c "COPY (
      SELECT column0 AS gene_id, column1 AS variant_id,
             CAST(split_part(column1,'_',2) AS BIGINT) AS pos, column3 AS pval_nominal
      FROM read_csv('$GZ', delim='\t', header=false,
           columns={'column0':'VARCHAR','column1':'VARCHAR','column2':'BIGINT',
                    'column3':'DOUBLE','column4':'DOUBLE','column5':'DOUBLE'})
    ) TO '$PARQUET' (FORMAT PARQUET, COMPRESSION ZSTD);"
  echo "PARQUET_ENCODE_S=$((SECONDS-t0)) PARQUET_SIZE=$(du -b "$PARQUET" | cut -f1)"
}
GZ_SIZE=$(du -b "$GZ" | cut -f1)

# parquet read via host duckdb. args: out-or-dash window...  (windows are "1:start-end")
predicate(){ local p=""; for w in "$@"; do local s=${w#*:}; local a=${s%-*}; local b=${s#*-}
               p+="${p:+ OR }(pos BETWEEN $a AND $b)"; done; echo "$p"; }
pq_emit(){ local out=$1; shift
  "$DUCKDB" -noheader -csv -c "COPY (SELECT DISTINCT gene_id, variant_id FROM '$PARQUET'
      WHERE $(predicate "$@") ORDER BY gene_id, variant_id)
      TO '$out' (HEADER false, DELIMITER E'\t');"; }

correctness_gate(){
  echo ">>> correctness gate on sparse window $SPARSE (all strategies must return identical (gene,variant) pairs)"
  local GZ_CTR="/data/advanced/GTEx_v6p_all_data/Whole_Blood/Whole_Blood_Analysis.v6p.all_snpgene_pairs.chr1.txt.gz"
  local TBX_CTR="/scratch/wb_chr1.tbx.gz"
  rread tier0 "$GZ_CTR"  /scratch/cmp_tier0.txt "$SPARSE" >/dev/null
  rread tabix "$TBX_CTR" /scratch/cmp_tabix.txt "$SPARSE" >/dev/null
  pq_emit "$SCRATCH/cmp_parquet.txt" "$SPARSE"
  # tier0/tabix wrote under /scratch (container) == $SCRATCH (host)
  local ok=1
  diff -q "$SCRATCH/cmp_tier0.txt" "$SCRATCH/cmp_tabix.txt"   >/dev/null || { echo "MISMATCH: tabix != tier0";   ok=0; }
  diff -q "$SCRATCH/cmp_tier0.txt" "$SCRATCH/cmp_parquet.txt" >/dev/null || { echo "MISMATCH: parquet != tier0"; ok=0; }
  local n=$(wc -l < "$SCRATCH/cmp_tier0.txt")
  [ "$ok" = 1 ] && echo "CORRECTNESS OK: 3 strategies identical on $n (gene,variant) pairs" \
                || { echo "CORRECTNESS FAILED"; exit 1; }
}

# ---- timing: cold + warm wall-clock + peak RSS for each (strategy x workload) ----
# in-image strategies report read_s/rss_kb themselves; we drop caches before the COLD call.
time_rread(){ local strat=$1 cold=$2; shift 2
  [ "$cold" = cold ] && drop_caches || true
  local infile; [ "$strat" = tier0 ] && infile="$GZ_CTR" || infile="$TBX_CTR"
  rread "$strat" "$infile" - "$@"; }     # prints: read_s=.. rows=.. rss_kb=..
# parquet: host duckdb under /usr/bin/time -v; COUNT(*) over the window predicate.
time_parquet(){ local cold=$1; shift
  [ "$cold" = cold ] && drop_caches || true
  /usr/bin/time -v "$DUCKDB" -c "SELECT count(*) FROM (SELECT DISTINCT gene_id,variant_id FROM '$PARQUET' WHERE $(predicate "$@"));" 2> "$SCRATCH/pq_time.txt" >/dev/null
  local s=$(awk -F'[ :]+' '/Elapsed \(wall/{print $(NF-1)*60+$NF}' "$SCRATCH/pq_time.txt")
  local rss=$(awk '/Maximum resident/{print $NF}' "$SCRATCH/pq_time.txt")
  echo "read_s=$s rows=NA rss_kb=$rss"; }

run_cell(){ # strategy workload -> "cold_s warm_s rss_mb rows"
  local strat=$1 work=$2; local wins=("$SPARSE"); [ "$work" = dense ] && wins=("${WINDOWS[@]}")
  local cold warm
  if [ "$strat" = parquet ]; then cold=$(time_parquet cold "${wins[@]}"); warm=$(time_parquet warm "${wins[@]}")
  else                            cold=$(time_rread "$strat" cold "${wins[@]}"); warm=$(time_rread "$strat" warm "${wins[@]}"); fi
  local cs=$(sed -n 's/.*read_s=\([0-9.]*\).*/\1/p' <<<"$cold")
  local ws=$(sed -n 's/.*read_s=\([0-9.]*\).*/\1/p' <<<"$warm")
  local rk=$(sed -n 's/.*rss_kb=\([0-9NA]*\).*/\1/p' <<<"$cold")
  local rows=$(sed -n 's/.*rows=\([0-9NA]*\).*/\1/p' <<<"$cold")
  local rm=$([ "$rk" = NA ] && echo NA || awk -v k="$rk" 'BEGIN{printf "%.0f", k/1024}')
  printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$strat" "$work" "${cs:-NA}" "${ws:-NA}" "$rm" "${rows:-NA}"
}

main(){
  echo "=== COLOC data-plane read benchmark — $(date -u +%FT%TZ) ==="           >  "$RESULTS"
  echo "file: $GZ  ($(numfmt --to=iec $GZ_SIZE 2>/dev/null || echo $GZ_SIZE))"   >> "$RESULTS"
  echo "chr1 IBD windows: ${#WINDOWS[@]} (±${FLANK}); sparse=$SPARSE"            >> "$RESULTS"
  echo                                                                          >> "$RESULTS"
  echo "-- one-time re-encode --"                                               >> "$RESULTS"
  encode_tabix   | tee -a "$RESULTS"
  encode_parquet | tee -a "$RESULTS"
  echo "ORIGINAL_GZ_SIZE=$GZ_SIZE"                                              >> "$RESULTS"
  echo                                                                          >> "$RESULTS"
  correctness_gate | tee -a "$RESULTS"
  echo                                                                          >> "$RESULTS"
  printf "strategy\tworkload\tcold_s\twarm_s\trss_mb\trows\n"                    >> "$RESULTS"
  for w in sparse dense; do for s in tier0 tabix parquet; do run_cell "$s" "$w" >> "$RESULTS"; done; done
  echo; echo "=== results ==="; cat "$RESULTS"
}
main "$@"
