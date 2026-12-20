#!/usr/bin/env bash
## run-lncrna-prof2.sh — FULL-SCALE per-chromosome op-timing profile of lncRNA §4.
## Runs the instrumented prof2 script (profiling/lncRNA_gtex_correlation.prof2.R) at PRODUCTION
## parallelism (COLOC_CORES, default 12) against the FULL expression corpus + the REAL coloc
## output from the last e2e run. Each §4 worker writes a per-chr op-timing TSV to /out/prof2.
## Profiling only — no production code touched, analytical output is unchanged (written to a
## throwaway out dir). Answers: (a) how the §4 wall splits across read/pearson/spearman/partial/
## tissue-apply, (b) whether chr1 is the makespan tail.
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DATA_ROOT="${DATA:-/mnt/ssd1/inferno/data}"
EXPR_DIR="$DATA_ROOT/advanced/GTEx_v6p_RNAseq"
COLOC_DIR=$REPO/_analysis/example-ibd/out/gtex_gwas_colocalization_analysis/tables
PROF_SCRIPT=$REPO/profiling/lncRNA_gtex_correlation.prof2.R
IMAGE=inferno-advanced:dev
CORES="${COLOC_CORES:-12}"

WORK=$REPO/_analysis/lncrna-prof2
OUT=$WORK/out
LOG=$WORK/run.log
sudo rm -rf "$WORK"
mkdir -p "$OUT"

## container-path args (12-arg form: separate cors + explicit num_PCs)
OUTDIR=/out/gtex_lncRNA_correlation_analysis/
COLOC_RESULT_FILE=/coloc/IBD_60_European_GWAS_gtex_coloc_summaries.txt
GTEX_EXPR_DIR=/expr/
SAMPLE_INFO_FILE=/data/advanced/single_files/GTEx_Data_V6_Annotations_SampleAttributesDS.txt
GENCODE_LNCRNA_FILE=/data/advanced/hg19_reference/gencode.v19.long_noncoding_RNAs.gtf
F5_CLASSES=/data/FANTOM5/Enhancers/fantom5_classes.txt
GTEX_CLASSES=/data/GTEx/gtex_classes.txt
ROADMAP_CLASSES=/data/roadmap/roadmap_classes.txt

echo "[prof2] cores=$CORES  expr=$EXPR_DIR  coloc=$COLOC_DIR"
echo "[prof2] log -> $LOG ; side dir -> $OUT/prof2"
START=$(date +%s)
set +e
docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp \
    -v "$DATA_ROOT":/data:ro \
    -v "$EXPR_DIR":/expr:ro \
    -v "$COLOC_DIR":/coloc:ro \
    -v "$OUT":/out \
    -v "$PROF_SCRIPT":/lnc.R:ro \
    -e COLOC_CORES="$CORES" -e LNCRNA_PROF2=1 -e LNCRNA_PROF2_DIR=/out/prof2 \
    --entrypoint Rscript "$IMAGE" /lnc.R \
    "$OUTDIR" "$COLOC_RESULT_FILE" "$GTEX_EXPR_DIR" "$SAMPLE_INFO_FILE" \
    "$GENCODE_LNCRNA_FILE" "$F5_CLASSES" "$GTEX_CLASSES" "$ROADMAP_CLASSES" \
    0.5 0.5 0.5 10 \
    > "$LOG" 2>&1
RC=$?
set -e
END=$(date +%s); WALL=$((END-START))

echo
echo "[prof2] container exit=$RC  total wall=${WALL}s"
echo "===== §3 read / §4 corr timers (from log) ====="
grep -E "Reading in all lncRNA expression vectors took|Computing all expression correlations took|workers over" "$LOG" || true
echo
if [ "$RC" -ne 0 ]; then echo "===== log tail (error) ====="; tail -40 "$LOG"; exit "$RC"; fi

PROF=$OUT/prof2
echo "===== per-chr §4 wall (sorted desc) — confirms the makespan tail ====="
{ printf 'chr\tn_genes\twall\tread\tgresid\txt_pear\txt_spear\txt_partlm\txt_partcor\tts_pclm\tts_pear\tts_spear\n'
  for f in "$PROF"/*.tsv; do awk -F'\t' 'NR==2{print $1"\t"$3"\t"$6"\t"$7"\t"$8"\t"$9"\t"$10"\t"$11"\t"$12"\t"$13"\t"$14"\t"$15}' "$f"; done | sort -t$'\t' -k3 -nr
} | column -t -s$'\t'
echo
echo "===== §4 op-mix (sum across all chrs, seconds + % of summed-op-time) ====="
awk -F'\t' 'FNR==2{read+=$7;gres+=$8;xtp+=$9;xts+=$10;xtpl+=$11;xtpc+=$12;tspl+=$13;tsp+=$14;tss+=$15}
END{
  tot=read+gres+xtp+xts+xtpl+xtpc+tspl+tsp+tss;
  printf "  %-26s %10.1f  %5.1f%%\n","read.table",read,100*read/tot;
  printf "  %-26s %10.1f  %5.1f%%\n","gene_resids lm",gres,100*gres/tot;
  printf "  %-26s %10.1f  %5.1f%%\n","xtissue pearson cor_with_p",xtp,100*xtp/tot;
  printf "  %-26s %10.1f  %5.1f%%\n","xtissue spearman cor_with_p",xts,100*xts/tot;
  printf "  %-26s %10.1f  %5.1f%%\n","xtissue partial-resid lm",xtpl,100*xtpl/tot;
  printf "  %-26s %10.1f  %5.1f%%\n","xtissue partial cor",xtpc,100*xtpc/tot;
  printf "  %-26s %10.1f  %5.1f%%\n","tspec apply-lm (per gene)",tspl,100*tspl/tot;
  printf "  %-26s %10.1f  %5.1f%%\n","tspec pearson cor_with_p",tsp,100*tsp/tot;
  printf "  %-26s %10.1f  %5.1f%%\n","tspec spearman cor_with_p",tss,100*tss/tot;
  printf "  %-26s %10.1f  %5.1f%%\n","SUM(measured ops)",tot,100;
}' "$PROF"/*.tsv
echo
echo "===== §4 makespan vs summed-op-CPU (parallel efficiency) ====="
awk -F'\t' 'FNR==2{if(mn==""||$4<mn)mn=$4; if($5>mx)mx=$5;
  cpu+=$7+$8+$9+$10+$11+$12+$13+$14+$15}
END{printf "  makespan (max end - min start) = %.1fs\n  summed op-CPU across chrs    = %.1fs\n  implied parallel speedup     = %.2fx (vs serial op-CPU)\n", mx-mn, cpu, cpu/(mx-mn)}' "$PROF"/*.tsv
echo
echo "[prof2] wall=${WALL}s ; post-§4 (setup + §5-§7 plotting) ~= wall - §3read - §4makespan (see above)"
