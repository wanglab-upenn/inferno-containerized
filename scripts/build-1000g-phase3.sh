#!/usr/bin/env bash
# scripts/build-1000g-phase3.sh — build the 1000 Genomes phase 3 files the pipeline's LD expansion reads,
# from the public 1000 Genomes release, for each super-population:
#   $DATA/1000_genomes/phase3/sorted_files/<POP>/<chr>_<POP>_SNP_biallelic.no_monomorphic.vcf.gz (+ .tbi)
#
# Same steps as the Wang lab's own copy (2019): keep the population's samples (AC/AN recomputed), keep
# biallelic SNPs, recompute AF, drop sites where the population carries no ALT allele (sites where every
# sample is ALT stay). Source: the 20130502 release, autosomes v5a, chrX v1b, chrY v1b, from the AWS Open
# Data mirror (the EBI FTP now holds only v5b of the autosomes, and is slow). Checked on 2026-12-20 against
# the lab's files for all five populations, chr1-22 and X (115 files): same samples, sites, genotypes and INFO
# values; only the order of the INFO keys differs. The SCZ2 example on data staged this way reproduces all six
# reference metrics.
# chrY is left out by default: the lab built it from release v2a, which is no longer published (CHRS="... Y"
# builds it from v1b, which has 63 fewer EUR sites). The GTEx data has no chrY either.
#
# Needs curl and Docker (bcftools runs from a pinned image), or bcftools >= 1.9 with tabix on PATH (USE_HOST=1).
# Downloads ~15.5 GB into $DL; the output is ~12 GB for all five populations.
#
# Env: DATA (default /mnt/ssd1/inferno/data), POPS (default "AFR AMR EAS EUR SAS"), CHRS (default 1..22 X),
#      JOBS (parallel builds, default 4), DL (download folder, default $DATA/1000_genomes/phase3/raw_hg19),
#      KEEP_DOWNLOADS=1 to keep the source VCFs.
set -euo pipefail
DATA="${DATA:-/mnt/ssd1/inferno/data}"
POPS="${POPS:-AFR AMR EAS EUR SAS}"
CHRS="${CHRS:-$(echo {1..22} X)}"
JOBS="${JOBS:-4}"
OUT="$DATA/1000_genomes/phase3/sorted_files"
DL="${DL:-$DATA/1000_genomes/phase3/raw_hg19}"
BASE="https://1000genomes.s3.amazonaws.com/release/20130502"
PANEL=integrated_call_samples_v3.20130502.ALL.panel
IMAGE="quay.io/biocontainers/bcftools:1.21--h3a4d415_1@sha256:e32f39e2c692c4a6ec8ba4a48b1f9b5b6c01616aba46affdaca0b943014e794e"

src_name() {
    case "$1" in
        X) echo "ALL.chrX.phase3_shapeit2_mvncall_integrated_v1b.20130502.genotypes.vcf.gz" ;;
        Y) echo "ALL.chrY.phase3_integrated_v1b.20130502.genotypes.vcf.gz" ;;
        *) echo "ALL.chr$1.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz" ;;
    esac
}

mkdir -p "$OUT" "$DL"
DATA="$(realpath "$DATA")"; OUT="$(realpath "$OUT")"; DL="$(realpath "$DL")"

if [ "${USE_HOST:-0}" = 1 ]; then
    run() { "$@"; }
else
    # one long-lived container instead of one per command; it sees the data and download folders at the same paths
    docker pull -q "$IMAGE" >/dev/null
    CNAME="kg-build-$$"
    docker run -d --rm --name "$CNAME" --user "$(id -u):$(id -g)" -e HOME=/tmp \
        -v "$DATA":"$DATA" -v "$DL":"$DL" --entrypoint sleep "$IMAGE" infinity >/dev/null
    trap 'docker rm -f "$CNAME" >/dev/null 2>&1 || true' EXIT
    run() { docker exec "$CNAME" "$@"; }
fi

fetch() {   # fetch <file>: download once, resume if cut off, check the gzip stream
    local f="$1"
    [ -s "$DL/$f.ok" ] && return 0
    echo "downloading $f"
    curl -fsS -C - --retry 5 -o "$DL/$f" "$BASE/$f"
    case "$f" in *.gz) gzip -t "$DL/$f" ;; esac
    date > "$DL/$f.ok"
}

fetch "$PANEL"
for pop in $POPS; do
    awk -v p="$pop" 'NR>1 && $3==p {print $1}' "$DL/$PANEL" > "$DL/$pop.samples"
    [ -s "$DL/$pop.samples" ] || { echo "no samples for population $pop in $PANEL" >&2; exit 1; }
    mkdir -p "$OUT/$pop"
done

build_one() {   # build_one <chr> <pop>
    local c="$1" pop="$2" src out
    src="$DL/$(src_name "$c")"; out="$OUT/$pop/${c}_${pop}_SNP_biallelic.no_monomorphic.vcf.gz"
    [ -s "$out.tbi" ] && { echo "have $(basename "$out")"; return 0; }
    # --force-samples: chrY holds only the male samples. strlen(REF)==1: current bcftools also counts records
    # like AG>TG (one base differs) as SNPs; the lab's 2019 files leave them out.
    run sh -c "bcftools view --force-samples -S '$DL/$pop.samples' -v snps -m2 -M2 -i 'strlen(REF)==1' -Ou '$src' \
        | bcftools +fill-tags -Ou -- -t AF \
        | bcftools view -i 'INFO/AC>0' -Oz -o '$out.part' && mv '$out.part' '$out' && tabix -f -p vcf '$out'"
    echo "built $(basename "$out")"
}
for c in $CHRS; do
    need=0; for pop in $POPS; do [ -s "$OUT/$pop/${c}_${pop}_SNP_biallelic.no_monomorphic.vcf.gz.tbi" ] || need=1; done
    [ "$need" = 1 ] || { echo "have chr$c for $POPS"; continue; }
    fetch "$(src_name "$c")"
    for pop in $POPS; do   # the populations of one chromosome, JOBS at a time
        while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do wait -n || true; done
        build_one "$c" "$pop" &
    done
    wait
    [ "${KEEP_DOWNLOADS:-0}" = 1 ] || rm -f "$DL/$(src_name "$c")" "$DL/$(src_name "$c").ok"
done
missing=0
for c in $CHRS; do for pop in $POPS; do
    f="$OUT/$pop/${c}_${pop}_SNP_biallelic.no_monomorphic.vcf.gz"
    [ -s "$f.tbi" ] || { echo "MISSING $f" >&2; missing=1; }
done; done
[ "$missing" = 0 ] || { echo "some files failed to build; run the script again to retry them" >&2; exit 1; }
echo "done: $OUT"
for pop in $POPS; do echo "$pop $(ls "$OUT/$pop"/*.vcf.gz | wc -l) files"; done
