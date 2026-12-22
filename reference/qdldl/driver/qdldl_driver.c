// SPDX-License-Identifier: Apache-2.0
#include "qdldl.h"
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(sizeof(QDLDL_int) == 8, "Reference indices must be 64 bit");
_Static_assert(sizeof(QDLDL_float) == 8, "Reference values must be doubles");
_Static_assert(sizeof(QDLDL_bool) == 1, "Reference flags must be bytes");

static void *allocate(size_t n, size_t size) {
    void *p = calloc(n ? n : 1, size);
    if (!p) exit(2);
    return p;
}
static void integers(FILE *out, const QDLDL_int *a, QDLDL_int n) {
    fputc('[', out);
    for (QDLDL_int i = 0; i < n; ++i) fprintf(out, "%s%lld", i ? "," : "", a[i]);
    fputc(']', out);
}
static void floats(FILE *out, const QDLDL_float *a, QDLDL_int n) {
    fputc('[', out);
    for (QDLDL_int i = 0; i < n; ++i) {
        uint64_t bits;
        memcpy(&bits, &a[i], sizeof bits);
        fprintf(out, "%s\"%016" PRIx64 "\"", i ? "," : "", bits);
    }
    fputc(']', out);
}
int main(int argc, char **argv) {
    if (argc != 3) return 2;
    FILE *in = fopen(argv[1], "r");
    if (!in) return 2;
    QDLDL_int n, nz, nrhs;
    if (fscanf(in, "%lld%lld%lld", &n, &nz, &nrhs) != 3 || n < 0 || n > 200 || nz < 0 || nz > 40000 || nrhs != 3) return 2;
    QDLDL_int *ap = allocate((size_t)n + 1, sizeof *ap);
    QDLDL_int *ai = allocate((size_t)nz, sizeof *ai);
    QDLDL_float *ax = allocate((size_t)nz, sizeof *ax);
    QDLDL_float *rhs = allocate((size_t)(n * nrhs), sizeof *rhs);
    for (QDLDL_int i = 0; i <= n; ++i) if (fscanf(in, "%lld", &ap[i]) != 1) return 2;
    if (ap[0] != 0 || ap[n] != nz) return 2;
    for (QDLDL_int i = 0; i < n; ++i) if (ap[i] < 0 || ap[i] > ap[i+1]) return 2;
    for (QDLDL_int i = 0; i < nz; ++i) if (fscanf(in, "%lld", &ai[i]) != 1 || ai[i] < 0 || ai[i] >= n) return 2;
    for (QDLDL_int i = 0; i < nz; ++i) if (fscanf(in, "%la", &ax[i]) != 1) return 2;
    for (QDLDL_int i = 0; i < n * nrhs; ++i) if (fscanf(in, "%la", &rhs[i]) != 1) return 2;
    fclose(in);
    QDLDL_int *work = allocate((size_t)(3 * n), sizeof *work);
    QDLDL_int *lnz = allocate((size_t)n, sizeof *lnz);
    QDLDL_int *tree = allocate((size_t)n, sizeof *tree);
    QDLDL_int sum = QDLDL_etree(n, ap, ai, work, lnz, tree);
    QDLDL_int size = sum < 0 ? 0 : sum;
    QDLDL_int *lp = allocate((size_t)n + 1, sizeof *lp);
    QDLDL_int *li = allocate((size_t)size, sizeof *li);
    QDLDL_float *lx = allocate((size_t)size, sizeof *lx);
    QDLDL_float *d = allocate((size_t)n, sizeof *d);
    QDLDL_float *dinv = allocate((size_t)n, sizeof *dinv);
    QDLDL_bool *bwork = allocate((size_t)n, sizeof *bwork);
    QDLDL_float *fwork = allocate((size_t)n, sizeof *fwork);
    QDLDL_int code = 0;
    /* C factor has no empty-input contract: it reads Ax[0] and D[0]. */
    int factored = sum >= 0 && n > 0;
    if (factored) code = QDLDL_factor(n, ap, ai, ax, lp, li, lx, d, dinv, lnz, tree, bwork, work, fwork);
    FILE *out = fopen(argv[2], "w");
    if (!out) return 2;
    fprintf(out, "{\"sum_lnz\":%lld,\"lnz\":", sum); integers(out, lnz, n);
    fputs(",\"etree\":", out); integers(out, tree, n);
    fputs(",\"factor_code\":", out);
    if (factored) fprintf(out, "%lld", code); else fputs("null", out);
    fputs(",\"lp\":", out); integers(out, lp, n+1);
    fputs(",\"li\":", out); integers(out, li, size);
    fputs(",\"lx\":", out); floats(out, lx, size);
    fputs(",\"d\":", out); floats(out, d, n);
    fputs(",\"dinv\":", out); floats(out, dinv, n);
    const char *names[] = {"lsolve", "ltsolve", "solve"};
    QDLDL_float *x = allocate((size_t)n, sizeof *x);
    for (int routine = 0; routine < 3; ++routine) {
        fprintf(out, ",\"%s\":[", names[routine]);
        if (sum >= 0 && (n == 0 || code >= 0)) {
            for (QDLDL_int r = 0; r < nrhs; ++r) {
                memcpy(x, rhs + r*n, (size_t)n * sizeof *x);
                if (routine == 0) QDLDL_Lsolve(n, lp, li, lx, x);
                if (routine == 1) QDLDL_Ltsolve(n, lp, li, lx, x);
                if (routine == 2) QDLDL_solve(n, lp, li, lx, dinv, x);
                if (r) fputc(',', out);
                floats(out, x, n);
            }
        }
        fputc(']', out);
    }
    fputs("}\n", out);
    int failed = fclose(out) != 0;
    free(ap); free(ai); free(ax); free(rhs); free(work); free(lnz); free(tree);
    free(lp); free(li); free(lx); free(d); free(dinv); free(bwork); free(fwork); free(x);
    return failed;
}
