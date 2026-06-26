#!/usr/bin/env Rscript
## profiling/lncrna-rank-hoist-unit.R
## Fast in-image mechanism gate for the lncRNA §4 rank-hoist + lm vectorization.
## On a REAL chromosome's expression matrix (real ties/zeros) + a REAL PC design, prove:
##   (1) cor_with_p_cached(x, rank(M), "all.obs")  == cor_with_p(x, M, "spearman")  [r AND p]
##   (2) everything-form rank-cor                  == cor(x, M, "spearman")         [partial path]
##   (3) lm.fit(model.matrix(~ PCs), Y)$residuals  == per-gene apply-lm residuals
## Exit non-zero on ANY non-identical. The helper defs below are VERBATIM what Task 3 puts in
## lncRNA_gtex_correlation.R; the 3 swapped expressions are exactly what Task 3 substitutes.
EXPR_DIR <- Sys.getenv("EXPR_DIR", "/data/advanced/GTEx_v6p_RNAseq")

## --- helpers, verbatim as they will live in the production script ---
cor_with_p <- function(x, M, method) {
    r <- cor(x, M, use="pairwise", method=method)
    n <- nrow(M)
    t <- (r * sqrt(n - 2)) / sqrt(1 - r^2)
    p <- -2 * expm1(pt(abs(t), (n - 2), log.p=TRUE))
    p[p > 1] <- 1
    list(r=r, p=p)
}
cor_with_p_cached <- function(x, rankM, use="all.obs") {
    rank_x <- rank(x[, 1])
    r <- cor(rank_x, rankM, use=use, method="pearson")
    n <- nrow(rankM)
    t <- (r * sqrt(n - 2)) / sqrt(1 - r^2)
    p <- -2 * expm1(pt(abs(t), (n - 2), log.p=TRUE))
    p[p > 1] <- 1
    list(r=r, p=p)
}

## --- build a real gene matrix exactly like §4 (chr21) ---
expr <- read.table(file.path(EXPR_DIR, "chr21_gtex_expression.txt"), header=TRUE, sep="\t", as.is=TRUE)
M_full <- t(data.matrix(expr[, 3:ncol(expr)]))
colnames(M_full) <- expr$Description
nz <- apply(M_full, 2, function(v) all(v == 0))
M_full <- M_full[, !nz & !duplicated(colnames(M_full))]
M <- M_full[, 1:min(300, ncol(M_full))]      # subset of REAL genes (real ties/zeros)
x <- as.matrix(M_full[, 1])                  # pseudo-lncRNA: a real expression vector (n x 1)

fail <- 0
check <- function(label, ok) { cat(sprintf("%-52s %s\n", label, if (ok) "OK" else "FAIL")); if (!ok) fail <<- 1 }

## (1) xtissue + tspec spearman: cor_with_p uses use="pairwise"
ref1 <- cor_with_p(x, M, "spearman")
got1 <- cor_with_p_cached(x, apply(M, 2, rank), use="all.obs")
check("(1) cached all.obs $r == pairwise-spearman $r", identical(ref1$r, got1$r))
check("(1) cached all.obs $p == pairwise-spearman $p", identical(ref1$p, got1$p))

## (2) partial spearman path, FAITHFUL to production: this_lncrna_resids is a VECTOR
##     (residuals(lm(n x 1 matrix ~ tissues)) drops to a plain numeric vector in R), gene_resids is
##     a MATRIX. The swap ranks the vector with rank(...,"keep") (NOT apply) and reuses
##     apply(gene_resids, 2, rank, "keep"). cor's default use="everything".
tissues <- factor(rep(letters[1:4], length.out=nrow(M)))
this_lncrna_resids <- residuals(lm(x ~ tissues))        # VECTOR, exactly as in production
gene_resids <- residuals(lm(M ~ tissues))               # MATRIX
stopifnot(!is.matrix(this_lncrna_resids), is.matrix(gene_resids))
gene_resids_rank <- apply(gene_resids, 2, rank, na.last="keep")
ref2 <- cor(this_lncrna_resids, gene_resids, method="spearman")
got2 <- cor(rank(this_lncrna_resids, na.last="keep"), gene_resids_rank, use="everything", method="pearson")
check("(2) partial-spearman (vector x) rank-cor == spearman", identical(as.vector(ref2), as.vector(got2)))

## (3) lm.fit on shared design == per-gene apply-lm residuals (real PC design X)
pcf <- sort(list.files(EXPR_DIR, "_top10_PCs.txt$", full.names=TRUE))[1]
PCs <- read.table(pcf, header=TRUE, sep="\t", as.is=TRUE)
num_PCs <- 10
n <- nrow(PCs)
set.seed(1); Y <- matrix(rnorm(n * 50), n, 50); colnames(Y) <- paste0("g", 1:50)
ref3 <- apply(Y, 2, function(gene_vec) {
    f <- paste("y ~", paste0("PC", 1:num_PCs, collapse=" + "))
    residuals(lm(f, data=cbind(y=gene_vec, PCs))) })
X <- model.matrix(~ ., data=PCs[, paste0("PC", 1:num_PCs)])
got3 <- lm.fit(X, Y)$residuals
check("(3) lm.fit residuals == per-gene apply-lm", identical(unname(ref3), unname(got3)))

if (fail != 0) { cat("\nUNIT TEST FAILED\n"); quit(status=1) }
cat("\nUNIT TEST PASSED (all identical)\n")
