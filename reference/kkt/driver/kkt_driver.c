// SPDX-License-Identifier: Apache-2.0
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "csc_utils.h"
#include "kkt.h"

// The source exports this function, but its private header omits it.
OSQPInt csc_cumsum(OSQPInt *p, OSQPInt *c, OSQPInt n);

_Static_assert(sizeof(OSQPFloat) == 8, "Use double precision");
_Static_assert(sizeof(OSQPInt) == 8, "Use 64-bit indices");
static FILE *input, *output;
static void *alloc(size_t n, size_t size) {
    void *p = calloc(n ? n : 1, size);
    if (!p) exit(2);
    return p;
}
static OSQPInt integer(void) {
    long long x;
    if (fscanf(input, "%lld", &x) != 1) exit(3);
    return (OSQPInt)x;
}
static double number(void) {
    double x;
    if (fscanf(input, "%la", &x) != 1) exit(3);
    return x;
}
static OSQPInt *integers(OSQPInt n) {
    OSQPInt *v = alloc((size_t)n, sizeof(*v));
    for (OSQPInt j = 0; j < n; j++) v[j] = integer();
    return v;
}
static double *numbers(OSQPInt n) {
    double *v = alloc((size_t)n, sizeof(*v));
    for (OSQPInt j = 0; j < n; j++) v[j] = number();
    return v;
}
static void putints(const char *name, const OSQPInt *v, OSQPInt n) {
    fprintf(output, "\"%s\":[", name);
    for (OSQPInt j = 0; j < n; j++) fprintf(output, "%s%lld", j ? "," : "", (long long)v[j]);
    fputs("]", output);
}
static void putfloats(const char *name, const double *v, OSQPInt n) {
    fprintf(output, "\"%s\":[", name);
    for (OSQPInt j = 0; j < n; j++) {
        uint64_t bits;
        memcpy(&bits, &v[j], sizeof(bits));
        fprintf(output, "%s\"%016" PRIx64 "\"", j ? "," : "", bits);
    }
    fputs("]", output);
}
static void matrix(const OSQPCscMatrix *a) {
    fprintf(output, "{\"rows\":%lld,\"cols\":%lld,", (long long)a->m, (long long)a->n);
    putints("p", a->p, a->n + 1); fputs(",", output);
    putints("i", a->i, a->p[a->n]); fputs(",", output);
    putfloats("x", a->x, a->p[a->n]); fputs("}", output);
}
static OSQPCscMatrix *read_matrix(OSQPInt m, OSQPInt n, OSQPInt nz) {
    OSQPCscMatrix *a = csc_spalloc(m, n, nz, 1, 0);
    if (!a) exit(2);
    for (OSQPInt j = 0; j <= n; j++) a->p[j] = integer();
    for (OSQPInt j = 0; j < nz; j++) a->i[j] = integer();
    for (OSQPInt j = 0; j < nz; j++) a->x[j] = number();
    return a;
}
int main(int argc, char **argv) {
    if (argc != 3) return 1;
    input = fopen(argv[1], "r"); output = fopen(argv[2], "w");
    if (!input || !output) return 2;
    OSQPInt n = integer(), m = integer(), pn = integer(), an = integer();
    OSQPInt vector = integer(), eqmode = integer(), nullperm = integer(), done = integer();
    OSQPInt pmode = integer(), amode = integer();
    double sigma = number(), scalar = number(), newscalar = number(), tol = number();
    OSQPCscMatrix *p = read_matrix(n, n, pn);
    double *newp = numbers(pn);
    OSQPCscMatrix *a = read_matrix(m, n, an);
    double *newa = numbers(an), *rho = numbers(m), *newrho = numbers(m);
    OSQPInt *perm = integers(n), *mask = integers(m);
    OSQPInt *pidx = integers(pmode < 0 ? 0 : pmode), *aidx = integers(amode < 0 ? 0 : amode);
    OSQPInt *counts = integers(n), *ptr = alloc((size_t)n + 1, sizeof(*ptr));
    OSQPInt *pinv = csc_pinv(nullperm ? NULL : perm, n);
    OSQPCscMatrix *sym_source = eqmode == 6 ? a : p;
    OSQPInt sym_nz = sym_source->p[n];
    OSQPInt *map = alloc((size_t)sym_nz, sizeof(*map));
    for (OSQPInt j = 0; j < sym_nz; j++) map[j] = -1;
    OSQPCscMatrix *b = csc_copy(p);
    if (eqmode == 1 && pn) b->x[0] += 1.0;
    if (eqmode == 2) b->m++;
    if (eqmode == 3) b->n--;
    if (eqmode == 4) b->i[1] = 0;
    if (eqmode == 5) b->p[1] = 0;
    fprintf(output, "{\"csc_is_eq\":%lld,", (long long)csc_is_eq(p, b, tol));
    if (eqmode == 2) b->m--;
    if (eqmode == 3) b->n++;
    OSQPInt total = csc_cumsum(ptr, counts, n);
    fprintf(output, "\"csc_cumsum\":{\"total\":%lld,", (long long)total);
    putints("p", ptr, n + 1); fputs(",", output); putints("c", counts, n); fputs("},", output);
    OSQPCscMatrix *sub = csc_submatrix_byrows(a, mask);
    fputs("\"csc_submatrix_byrows\":", output); matrix(sub); fputs(",", output);
    double *diag = alloc((size_t)n, sizeof(*diag));
    csc_extract_diag(p, diag); putfloats("csc_extract_diag", diag, n); fputs(",", output);
    if (pinv) putints("csc_pinv", pinv, n); else fputs("\"csc_pinv\":null", output);
    OSQPCscMatrix *sym = csc_symperm(sym_source, pinv, map, 1);
    fputs(",\"csc_symperm\":{\"matrix\":", output); matrix(sym); fputs(",", output);
    putints("map", map, sym_nz); fputs("},\"csc_copy\":", output); matrix(b); fputs(",", output);
    double *dense = csc_to_dns(a); putfloats("csc_to_dns", dense, m * n);
    OSQPCscMatrix *finished = csc_done(csc_copy(p), alloc(1, 1), alloc(1, 1), done != 0);
    fputs(",\"csc_done\":", output); if (finished) matrix(finished); else fputs("null", output);
    for (OSQPInt j = 0; j < m; j++) { rho[j] = 1.0 / rho[j]; newrho[j] = 1.0 / newrho[j]; }
    OSQPInt *pmap = alloc((size_t)pn, sizeof(*pmap)), *amap = alloc((size_t)an, sizeof(*amap)), *rmap = alloc((size_t)m, sizeof(*rmap));
    OSQPCscMatrix *k = form_KKT(p, a, 0, sigma, vector ? rho : NULL, scalar, pmap, amap, rmap);
    fputs(",\"form_KKT\":{\"matrix\":", output); matrix(k); fputs(",", output);
    putints("PtoKKT", pmap, pn); fputs(",", output); putints("AtoKKT", amap, an); fputs(",", output); putints("rho_diag", rmap, m); fputs("}", output);
    memcpy(p->x, newp, (size_t)pn * sizeof(*newp));
    memcpy(a->x, newa, (size_t)an * sizeof(*newa));
    update_KKT_P(k, p, pmode < 0 ? NULL : pidx, pmode < 0 ? pn : pmode, pmap, sigma, 0);
    fputs(",\"update_KKT_P\":", output); matrix(k);
    update_KKT_A(k, a, amode < 0 ? NULL : aidx, amode < 0 ? an : amode, amap);
    fputs(",\"update_KKT_A\":", output); matrix(k);
    update_KKT_param2(k, vector ? newrho : NULL, newscalar, rmap, m);
    fputs(",\"update_KKT_param2\":", output); matrix(k); fputs("}\n", output);
    csc_spfree(p); csc_spfree(a); csc_spfree(b); csc_spfree(sub); csc_spfree(sym); csc_spfree(finished); csc_spfree(k);
    free(newp); free(newa); free(rho); free(newrho); free(perm); free(mask); free(pidx); free(aidx); free(counts); free(ptr); free(pinv); free(map); free(diag); free(dense); free(pmap); free(amap); free(rmap);
    fclose(input); return fclose(output) != 0;
}
