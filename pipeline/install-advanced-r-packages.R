# pipeline/install-advanced-r-packages.R — advanced-steps R deps from the SAME date-pinned Posit PPM
# snapshot used by the base image (CRAN_REPO=...bionic/2020-04-23). The date pin yields coloc 3.x
# (the coloc.abf-era API the vendored 2018 script calls), NOT the breaking coloc 5.x rewrite.
# WebGestaltR pulls igraph (needs libglpk-dev, installed in the Dockerfile) and needs outbound
# internet only at RUN time, not install time.
# snpStats is a Bioconductor package (required by coloc); install it via BiocManager before coloc.
options(HTTPUserAgent = sprintf(
  "R/%s R (%s)", getRversion(),
  paste(getRversion(), R.version$platform, R.version$arch, R.version$os)))

# Install BiocManager from CRAN (needed to pull snpStats from Bioconductor 3.10 / R 3.6.3).
if (!requireNamespace("BiocManager", quietly=TRUE)) {
  install.packages("BiocManager", repos=Sys.getenv("CRAN_REPO"))
}
# snpStats is a hard dependency of coloc; must land before CRAN coloc install attempt.
BiocManager::install("snpStats", ask=FALSE, update=FALSE)
if (!"snpStats" %in% rownames(installed.packages())) {
  stop("snpStats (Bioconductor dep of coloc) failed to install")
}

pkgs <- c("coloc", "WebGestaltR")
install.packages(pkgs, repos=Sys.getenv("CRAN_REPO"), Ncpus=8)
missing <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(missing)) { stop(paste("Advanced R packages failed:", paste(missing, collapse=", "))) }
# fail loudly if coloc lacks the classic coloc.abf entry point the vendored script uses
if (!exists("coloc.abf", where = asNamespace("coloc"))) {
  stop("coloc installed but coloc.abf() is absent — wrong coloc major version")
}
cat("ADVANCED R PACKAGES INSTALLED:", paste(pkgs, collapse=", "),
    "| coloc", as.character(packageVersion("coloc")),
    "| WebGestaltR", as.character(packageVersion("WebGestaltR")), "\n")
