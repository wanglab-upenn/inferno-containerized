# pipeline/Dockerfile — inferno-pipeline base image
FROM ubuntu:18.04@sha256:152dc042452c496007f07ca9127571cb9c29697f42acbfad72324b2bb2e43c98

# CRAN_REPO is a DATE-PINNED Posit Public Package Manager snapshot for bionic — reproducible
# package *versions* (MRAN is retired) and prebuilt binaries for R 3.6 on bionic.
ENV DEBIAN_FRONTEND=noninteractive TZ=America/New_York \
    CRAN_REPO=https://packagemanager.posit.co/cran/__linux__/bionic/2020-04-23

# --- system deps + R 3.6 from CRAN bionic-cran35 ---
# build-dep libs (fontconfig/cairo/png/jpeg/tiff) are front-loaded so any source fallback for
# ggplot2/cowplot/gplots/caTools builds without a rebuild loop. `patch` applies the prod tweak.
RUN apt-get update && apt-get install -y --no-install-recommends \
        ca-certificates gnupg dirmngr software-properties-common wget unzip bc patch \
        gcc g++ gfortran make zlib1g-dev libblas-dev libopenblas-dev \
        libcurl4-openssl-dev libxml2-dev libssl-dev \
        libfontconfig1-dev libcairo2-dev libpng-dev libjpeg-dev libtiff5-dev \
        python python2.7 \
        tabix gettext-base && \
    apt-key adv --keyserver keyserver.ubuntu.com --recv-keys E298A3A825C0D65DFD57CBB651716619E084DAB9 && \
    add-apt-repository 'deb https://cloud.r-project.org/bin/linux/ubuntu bionic-cran35/' && \
    apt-get update && apt-get install -y --no-install-recommends r-base r-base-dev && \
    rm -rf /var/lib/apt/lists/*

# --- pinned bedtools 2.25.0 — the EXACT production binary (vendored from the production host;
#     bionic apt would give 2.26.0, and v2.25.0 has no upstream static-binary release asset) ---
COPY vendor/bedtools /usr/local/bin/bedtools
RUN chmod +x /usr/local/bin/bedtools && bedtools --version

# --- pinned plink ---
COPY vendor/plink /usr/local/bin/plink
RUN chmod +x /usr/local/bin/plink && plink --version

# --- R packages ---
COPY install-r-packages.R /tmp/
RUN Rscript /tmp/install-r-packages.R

# --- INFERNO code (vendored at pinned commit 2e61f29) + prod patch ---
# Built from a vendored git-archive (the bitbucket repo is private — no clone here).
RUN mkdir -p /opt/inferno/code/INFERNO
COPY vendor/inferno-code/ /opt/inferno/code/INFERNO/
COPY patches/count_annotation_overlaps.patch /tmp/
RUN cd /opt/inferno/code/INFERNO && \
    patch -p1 < /tmp/count_annotation_overlaps.patch && \
    grep -q '^#set -x' analysis_scripts/count_annotation_overlaps.sh && \
    cat .SOURCE_COMMIT

# --- runtime glue ---
COPY config.template.cfg /opt/inferno/config.template.cfg
COPY entrypoint.sh /opt/inferno/entrypoint.sh
RUN chmod +x /opt/inferno/entrypoint.sh

ENV INFERNO_DATA=/data
ENTRYPOINT ["/opt/inferno/entrypoint.sh"]
