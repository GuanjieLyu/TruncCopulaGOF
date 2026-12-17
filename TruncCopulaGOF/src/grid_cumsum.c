#include <R.h>
#include <Rinternals.h>

/* Prefix or suffix sums over a finite internal probability/count grid.
   Use extended precision, as in R's cumulative sum for double vectors. */
SEXP grid_cumsum(SEXP matrix, SEXP by_row, SEXP reverse)
{
    if (!isMatrix(matrix) || !(isReal(matrix) || isInteger(matrix)))
        error("Expected a numeric matrix for grid cumulative sums.");
    const int nr = nrows(matrix), nc = ncols(matrix);
    const int rows = asLogical(by_row), backward = asLogical(reverse);
    const int lines = rows ? nr : nc;
    const int length = rows ? nc : nr;
    const R_xlen_t stride = rows ? nr : 1;
    SEXP input = PROTECT(coerceVector(matrix, REALSXP));
    SEXP result = PROTECT(allocMatrix(REALSXP, nr, nc));
    const double *src = REAL(input);
    double *dst = REAL(result);
    for (int i = 0; i < lines; ++i) {
        const R_xlen_t start = rows ? i : (R_xlen_t)i * nr;
        long double total = 0.0;
        for (int j = 0; j < length; ++j) {
            const int k = backward ? length - 1 - j : j;
            const R_xlen_t index = start + k * stride;
            total += src[index];
            dst[index] = (double)total;
        }
    }
    UNPROTECT(2);
    return result;
}
