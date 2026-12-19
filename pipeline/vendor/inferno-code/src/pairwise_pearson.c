/* pairwise_pearson.c -- cor(x, y, use="pairwise", method="pearson") for matrices without missing values.
 *
 * R's routine recomputes both means and both variances for every (column of x, column of y) pair. Here they
 * are computed once per column; every remaining operation, its order and its precision (long double) are
 * the ones in R's src/library/stats/src/cov.c, so results are bit-identical (checked when the image is
 * built, see pairwise_pearson_test.R). Returns NULL if anything is missing: the caller then uses cor().
 * Built with R CMD SHLIB; lncRNA_gtex_correlation.R falls back to cor() when the library is absent. */
#include <R.h>
#include <Rinternals.h>
#include <math.h>

static int centre(const double *v, int n, long double *dev, long double *var)
{
    long double mean = 0., ss = 0.;
    for (int k = 0; k < n; k++) { if (ISNAN(v[k])) return 0; mean += v[k]; }
    mean /= n;
    for (int k = 0; k < n; k++) { dev[k] = v[k] - mean; ss += dev[k] * dev[k]; }
    *var = ss / (n - 1);
    return 1;
}

SEXP pairwise_pearson(SEXP x, SEXP y)
{
    int n = nrows(x), p = ncols(x), q = ncols(y);
    if (!isReal(x) || !isReal(y) || nrows(y) != n || n < 2) error("need two double matrices with equal rows");
    long double *dx = (long double *) R_alloc((size_t) n * p, sizeof(long double));
    long double *dy = (long double *) R_alloc(n, sizeof(long double));
    long double *vx = (long double *) R_alloc(p, sizeof(long double)), vy;
    const double *px = REAL(x), *py = REAL(y);
    for (int i = 0; i < p; i++) if (!centre(px + (size_t) i * n, n, dx + (size_t) i * n, vx + i)) return R_NilValue;
    SEXP ans = PROTECT(allocMatrix(REALSXP, p, q));
    double *r = REAL(ans);
    for (int j = 0; j < q; j++) {
        if (!centre(py + (size_t) j * n, n, dy, &vy)) { UNPROTECT(1); return R_NilValue; }
        for (int i = 0; i < p; i++) {
            const long double *a = dx + (size_t) i * n;
            long double sum = 0.;
            for (int k = 0; k < n; k++) sum += a[k] * dy[k];
            if (vx[i] == 0. || vy == 0.) { r[i + (size_t) j * p] = NA_REAL; continue; }
            sum /= n - 1;
            sum /= sqrtl(vx[i]) * sqrtl(vy);
            if (sum > 1.) sum = 1.; else if (sum < -1.) sum = -1.;
            r[i + (size_t) j * p] = (double) sum;
        }
        if (j % 64 == 0) R_CheckUserInterrupt();
    }
    UNPROTECT(1);
    return ans;
}
