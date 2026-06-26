# pipeline/install-r-packages.R — core R deps from the date-pinned Posit PPM snapshot (CRAN_REPO).
# The HTTPUserAgent line makes PPM serve prebuilt *binary* packages for this R/distro, so most
# installs skip compilation (faster, and avoids most -dev-lib build failures); PPM falls back to
# source automatically when a binary is unavailable (hence the build-dep libs in the Dockerfile).
options(HTTPUserAgent = sprintf(
  "R/%s R (%s)", getRversion(),
  paste(getRversion(), R.version$platform, R.version$arch, R.version$os)))
pkgs <- c("data.table","ggplot2","cowplot","gplots","gtools","plyr",
          "psych","RColorBrewer","reshape","reshape2","scales","bitops","caTools")
install.packages(pkgs, repos=Sys.getenv("CRAN_REPO"), Ncpus=8)
# fail loudly if any package did not install
missing <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(missing)) { stop(paste("R packages failed:", paste(missing, collapse=", "))) }
cat("ALL R PACKAGES INSTALLED:", paste(pkgs, collapse=", "), "\n")
