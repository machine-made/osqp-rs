// SPDX-License-Identifier: Apache-2.0
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "osqp.h"
#include "algebra_vector.h"
#include "algebra_matrix.h"
#include "algebra_impl.h"
#include "csc_math.h"

/* The source exports this helper without a header declaration. */
void vec_set_scalar(OSQPFloat *v, OSQPFloat val, OSQPInt n);

static void fail(void) {
    fputs("Invalid kernel case or output; check the reference format.\n", stderr);
    exit(1);
}

static OSQPInt integer(FILE *f) {
    int64_t value;
    if (fscanf(f, "%" SCNd64, &value) != 1) fail();
    return value;
}

static OSQPFloat *floats(FILE *f, OSQPInt *n) {
    *n = integer(f);
    if (*n < 0 || *n > 1000000) fail();
    OSQPFloat *v = calloc((size_t)*n + 1, sizeof(*v));
    if (!v) fail();
    for (OSQPInt i = 0; i < *n; ++i) {
        uint64_t bits;
        if (fscanf(f, "%" SCNx64, &bits) != 1) fail();
        memcpy(&v[i], &bits, sizeof(bits));
    }
    return v;
}

static OSQPInt *integers(FILE *f, OSQPInt *n) {
    *n = integer(f);
    if (*n < 0 || *n > 1000000) fail();
    OSQPInt *v = calloc((size_t)*n + 1, sizeof(*v));
    if (!v) fail();
    for (OSQPInt i = 0; i < *n; ++i) v[i] = integer(f);
    return v;
}

static void write_f(FILE *f, const OSQPFloat *v, OSQPInt n) {
    fprintf(f, "f %" PRId64, (int64_t)n);
    for (OSQPInt i = 0; i < n; ++i) {
        uint64_t bits;
        memcpy(&bits, &v[i], sizeof(bits));
        fprintf(f, " %016" PRIx64, bits);
    }
    fputc('\n', f);
}

static void write_i(FILE *f, const OSQPInt *v, OSQPInt n) {
    fprintf(f, "i %" PRId64, (int64_t)n);
    for (OSQPInt i = 0; i < n; ++i) fprintf(f, " %" PRId64, (int64_t)v[i]);
    fputc('\n', f);
}

int main(int argc, char **argv) {
    if (argc != 3) fail();
    FILE *input = fopen(argv[1], "r");
    if (!input) fail();
    char kernel[128];
    if (fscanf(input, "%127s", kernel) != 1) fail();
    OSQPInt n = integer(input), rows = integer(input), cols = integer(input);
    OSQPInt triu = integer(input), nnz = integer(input), alias = integer(input), sign = integer(input);
    OSQPInt na, nb, nc, ni, ns, np, nr, nv, nx, ny, nu;
    OSQPFloat *a = floats(input, &na), *b = floats(input, &nb), *c = floats(input, &nc);
    OSQPInt *iv = integers(input, &ni);
    OSQPFloat *s = floats(input, &ns);
    OSQPInt *p = integers(input, &np), *ri = integers(input, &nr);
    OSQPFloat *values = floats(input, &nv), *x = floats(input, &nx), *y = floats(input, &ny);
    OSQPInt *updates = integers(input, &nu);
    if (n < 0 || rows < 0 || cols < 0 || na != n || nb != n || nc != n || ni != n || ns != 8 || np != cols + 1 || nr != nnz || nv != nnz || nx < rows || nx < cols || ny != nx) fail();
    if (fclose(input)) fail();
    FILE *output = fopen(argv[2], "w");
    if (!output) fail();
    OSQPVectorf av = {a, n}, bv = {b, n}, cv = {c, n};
    OSQPVectorf out = {alias ? a : c, n};
    /* Values may alias without the vector objects being the same. */
    OSQPVectorf *target = alias == 2 ? &av : &out;
    OSQPVectori it = {iv, n};
    OSQPFloat scalar = 0;
    OSQPInt flag = 0;
    OSQPCscMatrix matrix = {0};
    matrix.m = rows; matrix.n = cols; matrix.p = p; matrix.i = ri; matrix.x = values;
    matrix.nzmax = nnz; matrix.nz = -1;
    OSQPMatrix mat = {&matrix, triu ? TRIU : NONE};
    OSQPVectorf xv = {x, cols}, yv = {y, rows}, dv = {x, rows};
    OSQPFloat *fv = out.values;
    OSQPInt nf = n, *result_i = NULL, nresult_i = 0;
    OSQPMatrix *selected = NULL;
#define IS(name) (strcmp(kernel, #name) == 0)
    if (IS(OSQPVectorf_copy)) OSQPVectorf_copy(&out, &bv);
    else if (IS(OSQPVectorf_from_raw)) OSQPVectorf_from_raw(&out, b);
    else if (IS(OSQPVectorf_to_raw)) OSQPVectorf_to_raw(out.values, &bv);
    else if (IS(OSQPVectori_from_raw)) { OSQPVectori_from_raw(&it, iv); nf = 0; result_i = iv; nresult_i = n; }
    else if (IS(OSQPVectori_to_raw)) { OSQPVectori_to_raw(iv, &it); nf = 0; result_i = iv; nresult_i = n; }
    else if (IS(OSQPVectorf_set_scalar)) OSQPVectorf_set_scalar(&out, s[0]);
    else if (IS(OSQPVectorf_set_scalar_conditional)) OSQPVectorf_set_scalar_conditional(&out, &it, s[5], s[6], s[7]);
    else if (IS(OSQPVectorf_round_to_zero)) OSQPVectorf_round_to_zero(&out, s[3]);
    else if (IS(OSQPVectorf_mult_scalar)) OSQPVectorf_mult_scalar(&out, s[0]);
    else if (IS(OSQPVectorf_plus)) OSQPVectorf_plus(target, &av, &bv);
    else if (IS(OSQPVectorf_minus)) OSQPVectorf_minus(target, &av, &bv);
    else if (IS(OSQPVectorf_add_scaled)) OSQPVectorf_add_scaled(target, s[0], &av, s[1], &bv);
    else if (IS(OSQPVectorf_add_scaled3)) OSQPVectorf_add_scaled3(target, s[0], &av, s[1], &bv, s[2], &cv);
    else if (IS(OSQPVectorf_norm_inf)) { scalar = OSQPVectorf_norm_inf(&av); fv = &scalar; nf = 1; }
    else if (IS(OSQPVectorf_scaled_norm_inf)) { scalar = OSQPVectorf_scaled_norm_inf(&av, &bv); fv = &scalar; nf = 1; }
    else if (IS(OSQPVectorf_norm_1)) { scalar = OSQPVectorf_norm_1(&av); fv = &scalar; nf = 1; }
    else if (IS(OSQPVectorf_dot_prod)) { scalar = OSQPVectorf_dot_prod(&av, &bv); fv = &scalar; nf = 1; }
    else if (IS(OSQPVectorf_dot_prod_signed)) { scalar = OSQPVectorf_dot_prod_signed(&av, &bv, sign); fv = &scalar; nf = 1; }
    else if (IS(OSQPVectorf_ew_prod)) OSQPVectorf_ew_prod(target, &av, &bv);
    else if (IS(OSQPVectorf_all_leq)) { flag = OSQPVectorf_all_leq(&av, &bv); nf = 0; result_i = &flag; nresult_i = 1; }
    else if (IS(OSQPVectorf_ew_bound_vec)) OSQPVectorf_ew_bound_vec(&out, &av, &bv, &cv);
    else if (IS(OSQPVectorf_project_polar_reccone)) OSQPVectorf_project_polar_reccone(&out, &bv, &cv, s[4]);
    else if (IS(OSQPVectorf_in_reccone)) { flag = OSQPVectorf_in_reccone(&av, &bv, &cv, s[4], s[3]); nf = 0; result_i = &flag; nresult_i = 1; }
    else if (IS(OSQPVectorf_ew_reciprocal)) OSQPVectorf_ew_reciprocal(&out, &av);
    else if (IS(OSQPVectorf_ew_sqrt)) OSQPVectorf_ew_sqrt(&out);
    else if (IS(OSQPVectorf_ew_max_vec)) OSQPVectorf_ew_max_vec(&out, &av, &bv);
    else if (IS(OSQPVectorf_ew_bounds_type)) { flag = OSQPVectorf_ew_bounds_type(&it, &av, &bv, s[3], s[4]); nf = 0; result_i = iv; nresult_i = n; }
    else if (IS(OSQPVectorf_set_scalar_if_lt)) OSQPVectorf_set_scalar_if_lt(&out, &av, s[3], s[0]);
    else if (IS(OSQPVectorf_set_scalar_if_gt)) OSQPVectorf_set_scalar_if_gt(&out, &av, s[3], s[0]);
    else if (IS(vec_set_scalar)) vec_set_scalar(out.values, s[0], n);
    else if (IS(csc_update_values) || IS(OSQPMatrix_update_values)) {
        OSQPInt count = nu ? nu : nnz;
        if (count > nx) { free(x); x = calloc((size_t)count + 1, sizeof(*x)); if (!x) fail(); for (OSQPInt k = 0; k < count; ++k) x[k] = s[0]; }
        if (IS(csc_update_values)) csc_update_values(&matrix, x, nu ? updates : NULL, count);
        else OSQPMatrix_update_values(&mat, x, nu ? updates : NULL, count);
        fv = values; nf = nnz;
    }
    else if (IS(csc_scale) || IS(OSQPMatrix_mult_scalar)) {
        if (IS(csc_scale)) csc_scale(&matrix, s[0]); else OSQPMatrix_mult_scalar(&mat, s[0]);
        fv = values; nf = nnz;
    }
    else if (IS(csc_lmult_diag) || IS(OSQPMatrix_lmult_diag)) {
        if (IS(csc_lmult_diag)) csc_lmult_diag(&matrix, x); else OSQPMatrix_lmult_diag(&mat, &dv);
        fv = values; nf = nnz;
    }
    else if (IS(csc_rmult_diag) || IS(OSQPMatrix_rmult_diag)) {
        if (IS(csc_rmult_diag)) csc_rmult_diag(&matrix, x); else OSQPMatrix_rmult_diag(&mat, &dv);
        fv = values; nf = nnz;
    }
    else if (IS(csc_Axpy) || IS(csc_Axpy_sym_triu) || IS(OSQPMatrix_Axpy)) {
        if (IS(csc_Axpy)) csc_Axpy(&matrix, x, y, s[0], s[1]);
        else if (IS(csc_Axpy_sym_triu)) csc_Axpy_sym_triu(&matrix, x, y, s[0], s[1]);
        else OSQPMatrix_Axpy(&mat, &xv, &yv, s[0], s[1]);
        fv = y; nf = rows;
    }
    else if (IS(csc_Atxpy) || IS(OSQPMatrix_Atxpy)) {
        xv.length = rows; yv.length = cols;
        if (IS(csc_Atxpy)) csc_Atxpy(&matrix, x, y, s[0], s[1]);
        else OSQPMatrix_Atxpy(&mat, &xv, &yv, s[0], s[1]);
        fv = y; nf = cols;
    }
    else if (IS(csc_col_norm_inf) || IS(OSQPMatrix_col_norm_inf)) {
        if (IS(csc_col_norm_inf)) csc_col_norm_inf(&matrix, y); else OSQPMatrix_col_norm_inf(&mat, &yv);
        fv = y; nf = cols;
    }
    else if (IS(csc_row_norm_inf) || IS(OSQPMatrix_row_norm_inf)) {
        if (IS(csc_row_norm_inf)) csc_row_norm_inf(&matrix, y); else OSQPMatrix_row_norm_inf(&mat, &yv);
        fv = y; nf = rows;
    }
    else if (IS(OSQPMatrix_submatrix_byrows)) {
        free(iv); iv = calloc((size_t)rows + 1, sizeof(*iv)); if (!iv) fail();
        for (OSQPInt k = 0; k < rows; ++k) iv[k] = (k + alias) % 2;
        it.values = iv; it.length = rows;
        selected = OSQPMatrix_submatrix_byrows(&mat, &it);
        if (!selected) fail();
        fv = selected->csc->x; nf = selected->csc->p[cols];
    }
    else fail();
    write_f(output, fv, nf);
    write_i(output, result_i, nresult_i);
    if (IS(OSQPVectorf_ew_bounds_type)) write_i(output, &flag, 1);
    if (selected) {
        OSQPInt shape[2] = {selected->csc->m, selected->csc->n};
        write_i(output, shape, 2);
        write_i(output, selected->csc->p, cols + 1);
        write_i(output, selected->csc->i, nf);
        OSQPMatrix_free(selected);
    }
    if (fclose(output)) fail();
    free(a); free(b); free(c); free(iv); free(s); free(p); free(ri); free(values); free(x); free(y); free(updates);
    return 0;
}
