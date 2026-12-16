#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

extern SEXP C_gp_fit(SEXP X_s, SEXP y_s, SEXP pop_size_s, SEXP n_gen_s,
                     SEXP n_genes_s, SEXP max_depth_s, SEXP parsimony_s,
                     SEXP lambda_s, SEXP n_threads_s, SEXP seed_s,
                     SEXP fitness_type_s, SEXP groups_s);

static const R_CallMethodDef CallEntries[] = {
    {"C_gp_fit", (DL_FUNC) &C_gp_fit, 12},
    {NULL, NULL, 0}
};

void R_init_gpDMI(DllInfo *dll) {
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
