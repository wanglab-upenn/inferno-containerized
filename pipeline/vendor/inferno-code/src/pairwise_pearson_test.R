## Build-time check: the compiled routine must equal R's own cor(use="pairwise") bit for bit.
dyn.load("pairwise_pearson.so"); set.seed(42)
fast <- function(x, y) .Call("pairwise_pearson", x, y)
for(n in c(2L, 3L, 70L, 1259L, 8555L)) {
    y <- cbind(matrix(rnorm(n * 60), n), matrix(round(rexp(n * 60, 3), 4), n), matrix(rlnorm(n * 60, 0, 4), n))
    x <- cbind(y[, c(1, 61, 121)], -y[, 2], matrix(rlnorm(n * 20, 0, 3), n))     # includes r = 1 and r = -1
    stopifnot(identical(fast(x, y), cor(x, y, use="pairwise")))
}
y[5, 7] <- NA; stopifnot(is.null(fast(x, y)))
cat("PAIRWISE PEARSON BIT-IDENTICAL\n")
