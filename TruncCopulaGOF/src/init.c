#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>
#include "tail_scores.h"

extern SEXP fg_eval(SEXP parameters, SEXP counts, SEXP allowed, SEXP family);
extern SEXP family_scores(SEXP u, SEXP v, SEXP theta, SEXP family);
extern SEXP grid_cumsum(SEXP matrix, SEXP by_row, SEXP reverse);

static const R_CallMethodDef methods[] = {
    {"fg_eval", (DL_FUNC) &fg_eval, 4},
    {"family_scores", (DL_FUNC) &family_scores, 4},
    {"tail_grid", (DL_FUNC) &tail_grid, 5},
    {"grid_cumsum", (DL_FUNC) &grid_cumsum, 3},
    {NULL, NULL, 0}
};

void attribute_visible R_init_TruncCopulaGOF(DllInfo *dll)
{
    R_registerRoutines(dll, NULL, methods, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
