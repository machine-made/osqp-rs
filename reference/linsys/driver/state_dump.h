/* SPDX-License-Identifier: Apache-2.0 */
#ifndef LINSYS_STATE_DUMP_H
#define LINSYS_STATE_DUMP_H

#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "qdldl_interface.h"

/* One JSON object. The golden step and the trace hash use these bytes. */

static void linsys_comma(FILE *out, int *first) {
    if (*first) {
        *first = 0;
    } else {
        fputc(',', out);
    }
}

static void linsys_ints(FILE *out, const char *name, const OSQPInt *values,
                        OSQPInt count, int *first) {
    OSQPInt index;

    linsys_comma(out, first);
    fprintf(out, "\"%s\":", name);
    if (!values) {
        fputs("null", out);
        return;
    }
    fputc('[', out);
    for (index = 0; index < count; ++index) {
        fprintf(out, "%s%lld", index ? "," : "", (long long)values[index]);
    }
    fputc(']', out);
}

static void linsys_bytes(FILE *out, const char *name, const unsigned char *values,
                         OSQPInt count, int *first) {
    OSQPInt index;

    linsys_comma(out, first);
    fprintf(out, "\"%s\":", name);
    if (!values) {
        fputs("null", out);
        return;
    }
    fputc('[', out);
    for (index = 0; index < count; ++index) {
        fprintf(out, "%s%u", index ? "," : "", (unsigned)values[index]);
    }
    fputc(']', out);
}

static void linsys_floats(FILE *out, const char *name, const OSQPFloat *values,
                          OSQPInt count, int *first) {
    OSQPInt index;

    linsys_comma(out, first);
    fprintf(out, "\"%s\":", name);
    if (!values) {
        fputs("null", out);
        return;
    }
    fputc('[', out);
    for (index = 0; index < count; ++index) {
        uint64_t bits;

        memcpy(&bits, &values[index], sizeof bits);
        fprintf(out, "%s\"%016" PRIx64 "\"", index ? "," : "", bits);
    }
    fputc(']', out);
}

static void linsys_hex(FILE *out, const char *name, OSQPFloat value, int *first) {
    uint64_t bits;

    linsys_comma(out, first);
    memcpy(&bits, &value, sizeof bits);
    fprintf(out, "\"%s\":\"%016" PRIx64 "\"", name, bits);
}

static void linsys_csc(FILE *out, const char *name, const OSQPCscMatrix *matrix,
                       int *first) {
    int inner = 0;
    OSQPInt stored;

    linsys_comma(out, first);
    fprintf(out, "\"%s\":", name);
    if (!matrix) {
        fputs("null", out);
        return;
    }
    stored = matrix->p[matrix->n];
    fprintf(out, "{\"m\":%lld,\"n\":%lld", (long long)matrix->m, (long long)matrix->n);
    linsys_ints(out, "p", matrix->p, matrix->n + 1, &inner);
    linsys_ints(out, "i", matrix->i, stored, &inner);
    linsys_floats(out, "x", matrix->x, stored, &inner);
    fputc('}', out);
}

/* Map lengths come from the caller. The solver does not store nnz(P). */
static void linsys_dump(FILE *out, const char *call, long long code,
                        const qdldl_solver *solver, int with_scratch,
                        const OSQPFloat *solution, OSQPInt solution_count,
                        OSQPInt nnz_p, OSQPInt nnz_a) {
    int first = 0;
    OSQPInt wide;

    fprintf(out, "{\"call\":\"%s\",\"return_code\":%lld", call, code);
    if (!solver) {
        fputs(",\"solver\":null}", out);
        return;
    }
    wide = solver->n + solver->m;
    fprintf(out, ",\"n\":%lld,\"m\":%lld", (long long)solver->n, (long long)solver->m);
    linsys_hex(out, "sigma", solver->sigma, &first);
    linsys_hex(out, "rho_inv", solver->rho_inv, &first);
    linsys_csc(out, "KKT", solver->KKT, &first);
    linsys_ints(out, "PtoKKT", solver->PtoKKT, nnz_p, &first);
    linsys_ints(out, "AtoKKT", solver->AtoKKT, nnz_a, &first);
    linsys_ints(out, "rhotoKKT", solver->rhotoKKT, solver->m, &first);
    linsys_csc(out, "L", solver->L, &first);
    linsys_floats(out, "D", solver->D, wide, &first);
    linsys_floats(out, "Dinv", solver->Dinv, wide, &first);
    linsys_ints(out, "P", solver->P, wide, &first);
    linsys_ints(out, "etree", solver->etree, wide, &first);
    linsys_ints(out, "Lnz", solver->Lnz, wide, &first);
    linsys_floats(out, "rho_inv_vec", solver->rho_inv_vec, solver->m, &first);
    if (solution) {
        linsys_floats(out, "solution", solution, solution_count, &first);
    }
    if (with_scratch) {
        int inner = 1;

        linsys_comma(out, &first);
        fputs("\"scratch\":{", out);
        linsys_floats(out, "bp", solver->bp, wide, &inner);
        linsys_floats(out, "sol", solver->sol, wide, &inner);
        linsys_ints(out, "iwork", solver->iwork, 3 * wide, &inner);
        linsys_bytes(out, "bwork", solver->bwork, wide, &inner);
        linsys_floats(out, "fwork", solver->fwork, wide, &inner);
        fputc('}', out);
    }
    fputc('}', out);
}

#endif
