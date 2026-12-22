/* SPDX-License-Identifier: Apache-2.0 */
/* Read one case, run the QDLDL wrapper, and write the solver state. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "algebra_impl.h"
#include "algebra_matrix.h"
#include "algebra_vector.h"
#include "csc_utils.h"
#include "osqp.h"
#include "qdldl_interface.h"
#include "state_dump.h"

_Static_assert(sizeof(OSQPFloat) == 8, "Use double precision");
_Static_assert(sizeof(OSQPInt) == 8, "Use 64-bit indices");
_Static_assert(sizeof(QDLDL_int) == sizeof(OSQPInt), "Use 64-bit factor indices");
_Static_assert(sizeof(QDLDL_float) == sizeof(OSQPFloat), "Use double factor values");
_Static_assert(sizeof(QDLDL_bool) == 1, "Use a one-byte factor flag");

static FILE *input;

static void die(const char *message) {
    fprintf(stderr, "%s\n", message);
    exit(1);
}

static void *alloc(size_t count, size_t size) {
    void *pointer = calloc(count ? count : 1, size);

    if (!pointer) {
        die("Cannot allocate memory.");
    }
    return pointer;
}

static OSQPInt integer(void) {
    long long value;

    if (fscanf(input, "%lld", &value) != 1) {
        die("Invalid case token.");
    }
    return (OSQPInt)value;
}

static OSQPFloat number(void) {
    OSQPFloat value;

    if (fscanf(input, "%la", &value) != 1) {
        die("Invalid case token.");
    }
    return value;
}

static void word(char *text, size_t length) {
    if (fscanf(input, "%79s", text) != 1 || strlen(text) >= length) {
        die("Invalid case token.");
    }
}

static OSQPCscMatrix *read_matrix(OSQPInt rows, OSQPInt cols, OSQPInt nnz) {
    OSQPCscMatrix *matrix;
    OSQPInt column;
    OSQPInt stored;

    matrix = csc_spalloc(rows, cols, nnz > 0 ? nnz : 1, 1, 0);
    if (!matrix) {
        die("Cannot allocate memory.");
    }
    for (column = 0; column <= cols; ++column) {
        matrix->p[column] = integer();
    }
    stored = matrix->p[cols];
    if (stored != nnz || matrix->p[0] != 0) {
        die("Invalid matrix counts.");
    }
    for (column = 0; column < nnz; ++column) {
        matrix->i[column] = integer();
    }
    for (column = 0; column < nnz; ++column) {
        matrix->x[column] = number();
    }
    return matrix;
}

static int mode(OSQPInt *count, OSQPInt **indices, OSQPInt nnz) {
    char text[80];
    OSQPInt index;

    word(text, sizeof text);
    if (!strcmp(text, "none")) {
        *count = 0;
        *indices = NULL;
        return 1;
    }
    if (!strcmp(text, "all")) {
        *count = nnz;
        *indices = NULL;
        return 0;
    }
    if (strcmp(text, "subset")) {
        die("Invalid matrix update.");
    }
    *count = integer();
    if (*count <= 0 || *count > nnz) {
        die("Invalid matrix update.");
    }
    *indices = alloc((size_t)*count, sizeof(OSQPInt));
    for (index = 0; index < *count; ++index) {
        (*indices)[index] = integer();
        if ((*indices)[index] < 0 || (*indices)[index] >= nnz) {
            die("Invalid matrix update.");
        }
    }
    return 2;
}

static void replace(OSQPFloat *destination, OSQPInt count) {
    OSQPInt index;

    for (index = 0; index < count; ++index) {
        destination[index] = number();
    }
}

static void emit(FILE *output, int *first, const char *call, long long code,
                 const qdldl_solver *solver, int with_scratch,
                 const OSQPFloat *solution, OSQPInt solution_count,
                 OSQPInt nnz_p, OSQPInt nnz_a) {
    if (*first) {
        *first = 0;
    } else {
        fputc(',', output);
    }
    linsys_dump(output, call, code, solver, with_scratch, solution, solution_count,
                nnz_p, nnz_a);
}

int main(int argc, char **argv) {
    OSQPSettings settings;
    OSQPCscMatrix *raw_p;
    OSQPCscMatrix *raw_a;
    OSQPMatrix *objective;
    OSQPMatrix *constraint;
    OSQPVectorf *rho = NULL;
    qdldl_solver *solver = NULL;
    OSQPFloat *rho_values = NULL;
    OSQPInt n;
    OSQPInt m;
    OSQPInt nnz_p;
    OSQPInt nnz_a;
    OSQPInt polishing;
    OSQPInt rho_flag;
    OSQPInt nsteps;
    OSQPInt step;
    OSQPInt code;
    OSQPInt wide;
    int first = 1;
    FILE *output;

    if (argc != 3) {
        die("Use: linsys_driver CASE OUTPUT.");
    }
    input = fopen(argv[1], "r");
    output = fopen(argv[2], "w");
    if (!input || !output) {
        die("Cannot open the case.");
    }
    n = integer();
    m = integer();
    if (n < 1 || n > 10000 || m < 0 || m > 10000) {
        die("Invalid case size.");
    }
    osqp_set_default_settings(&settings);
    settings.sigma = number();
    settings.rho = number();
    settings.verbose = 0;
    polishing = integer();
    rho_flag = integer();
    if ((polishing != 0 && polishing != 1) || (rho_flag != 0 && rho_flag != 1) ||
        (polishing && rho_flag) || (rho_flag && !m) || settings.rho == 0.0) {
        die("Invalid case header.");
    }
    nnz_p = integer();
    nnz_a = integer();
    if (nnz_p < 0 || nnz_a < 0 || nnz_p > n * n || nnz_a > m * n) {
        die("Invalid matrix counts.");
    }
    raw_p = read_matrix(n, n, nnz_p);
    raw_a = read_matrix(m, n, nnz_a);
    if (rho_flag) {
        OSQPInt row;

        rho_values = alloc((size_t)m, sizeof(OSQPFloat));
        for (row = 0; row < m; ++row) {
            rho_values[row] = number();
            if (rho_values[row] == 0.0) {
                die("Invalid rho value.");
            }
        }
        rho = OSQPVectorf_new(rho_values, m);
        if (!rho) {
            die("Cannot allocate memory.");
        }
    }
    objective = OSQPMatrix_new_from_csc(raw_p, 1);
    constraint = OSQPMatrix_new_from_csc(raw_a, 0);
    csc_spfree(raw_p);
    csc_spfree(raw_a);
    if (!objective || !constraint) {
        die("Cannot copy the matrix.");
    }
    nsteps = integer();
    if (nsteps < 0 || nsteps > 6) {
        die("Invalid step count.");
    }
    wide = n + m;
    code = init_linsys_solver_qdldl(&solver, objective, constraint, rho, &settings,
                                    polishing);
    /* A null KKT returns code 3 before the factor. Code 4 means the factor ran. */
    fputs("{\"steps\":[", output);
    emit(output, &first, "init_linsys_solver_qdldl", code, solver, code == 0, NULL, 0,
         nnz_p, nnz_a);
    for (step = 0; step < nsteps; ++step) {
        char verb[80];
        OSQPFloat *values;
        OSQPVectorf *vector;

        word(verb, sizeof verb);
        if (code != 0) {
            die("A failed init has no later step.");
        }
        if (!strcmp(verb, "solve")) {
            OSQPInt admm = integer();

            values = alloc((size_t)wide, sizeof(OSQPFloat));
            replace(values, wide);
            OSQPInt result;

            vector = OSQPVectorf_new(values, wide);
            if (!vector) {
                die("Cannot allocate memory.");
            }
            result = solver->solve(solver, vector, admm);
            emit(output, &first, "solve_linsys_qdldl", result, solver, 0, vector->values,
                 wide, nnz_p, nnz_a);
            OSQPVectorf_free(vector);
            free(values);
        } else if (!strcmp(verb, "update_rho")) {
            OSQPFloat scalar;
            OSQPInt result;

            values = NULL;
            vector = NULL;
            if (rho_flag) {
                values = alloc((size_t)m, sizeof(OSQPFloat));
                replace(values, m);
                vector = OSQPVectorf_new(values, m);
                if (!vector) {
                    die("Cannot allocate memory.");
                }
            }
            scalar = number();
            result = solver->update_rho_vec(solver, vector, scalar);
            emit(output, &first, "update_linsys_solver_rho_vec_qdldl", result, solver, 0,
                 NULL, 0, nnz_p, nnz_a);
            OSQPVectorf_free(vector);
            free(values);
        } else if (!strcmp(verb, "update_matrices")) {
            OSQPInt p_count;
            OSQPInt a_count;
            OSQPInt *p_index = NULL;
            OSQPInt *a_index = NULL;
            OSQPInt result;

            mode(&p_count, &p_index, nnz_p);
            mode(&a_count, &a_index, nnz_a);
            if (p_count > 0) {
                replace(objective->csc->x, nnz_p);
            }
            if (a_count > 0) {
                replace(constraint->csc->x, nnz_a);
            }
            result = solver->update_matrices(solver, objective, p_index, p_count,
                                             constraint, a_index, a_count);
            emit(output, &first, "update_linsys_solver_matrices_qdldl", result, solver, 0,
                 NULL, 0, nnz_p, nnz_a);
            free(p_index);
            free(a_index);
        } else if (!strcmp(verb, "warm_start")) {
            values = alloc((size_t)n, sizeof(OSQPFloat));
            replace(values, n);
            vector = OSQPVectorf_new(values, n);
            if (!vector) {
                die("Cannot allocate memory.");
            }
            solver->warm_start(solver, vector);
            emit(output, &first, "warm_start_linsys_solver_qdldl", 0, solver, 0, NULL, 0,
                 nnz_p, nnz_a);
            OSQPVectorf_free(vector);
            free(values);
        } else if (!strcmp(verb, "update_settings")) {
            settings.sigma = number();
            settings.rho = number();
            solver->update_settings(solver, &settings);
            emit(output, &first, "update_settings_linsys_solver_qdldl", 0, solver, 0, NULL,
                 0, nnz_p, nnz_a);
        } else {
            die("Invalid step name.");
        }
    }
    fputs("]}\n", output);
    if (solver) {
        solver->free(solver);
    }
    OSQPMatrix_free(objective);
    OSQPMatrix_free(constraint);
    OSQPVectorf_free(rho);
    free(rho_values);
    fclose(input);
    if (fclose(output)) {
        die("Cannot write the output.");
    }
    return 0;
}
