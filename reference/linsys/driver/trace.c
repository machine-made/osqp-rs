/* SPDX-License-Identifier: Apache-2.0 */
/* open_memstream needs this feature test. Keep it out of the compiler command. */
#define _POSIX_C_SOURCE 200809L

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#include "algebra_impl.h"
#include "algebra_matrix.h"
#include "algebra_vector.h"
#include "state_dump.h"

/* The solver stores the function address in the same file, so the linker wrap does not see that call. */

typedef OSQPInt (*solve_fn)(qdldl_solver *self, OSQPVectorf *b, OSQPInt admm_iter);
typedef void (*settings_fn)(qdldl_solver *self, const OSQPSettings *settings);
typedef void (*warm_fn)(qdldl_solver *self, const OSQPVectorf *x);
typedef void (*free_fn)(qdldl_solver *self);
typedef OSQPInt (*matrices_fn)(qdldl_solver *self, const OSQPMatrix *P,
                               const OSQPInt *Px_new_idx, OSQPInt P_new_n,
                               const OSQPMatrix *A, const OSQPInt *Ax_new_idx,
                               OSQPInt A_new_n);
typedef OSQPInt (*rho_fn)(qdldl_solver *self, const OSQPVectorf *rho_vec,
                          OSQPFloat rho_sc);

extern OSQPInt __real_init_linsys_solver_qdldl(qdldl_solver **sp, const OSQPMatrix *P,
                                               const OSQPMatrix *A,
                                               const OSQPVectorf *rho_vec,
                                               const OSQPSettings *settings,
                                               OSQPInt polishing);

static solve_fn real_solve;
static settings_fn real_settings;
static warm_fn real_warm;
static free_fn real_free;
static matrices_fn real_matrices;
static rho_fn real_rho;
static int saved_targets;
static int call_index;

typedef struct {
    qdldl_solver *solver;
    OSQPInt nnz_p;
    OSQPInt nnz_a;
    int used;
} Slot;

/* The main solver and the polish solver are live together. */
static Slot slots[8];

static void fail(const char *message) {
    fprintf(stderr, "%s\n", message);
    abort();
}

static uint32_t rot(uint32_t value, uint32_t bits) {
    return (value >> bits) | (value << (32u - bits));
}

static void sha256(const void *data, size_t length, unsigned char out[32]) {
    static const uint32_t k[64] = {
        0x428a2f98u, 0x71374491u, 0xb5c0fbcfu, 0xe9b5dba5u, 0x3956c25bu, 0x59f111f1u,
        0x923f82a4u, 0xab1c5ed5u, 0xd807aa98u, 0x12835b01u, 0x243185beu, 0x550c7dc3u,
        0x72be5d74u, 0x80deb1feu, 0x9bdc06a7u, 0xc19bf174u, 0xe49b69c1u, 0xefbe4786u,
        0x0fc19dc6u, 0x240ca1ccu, 0x2de92c6fu, 0x4a7484aau, 0x5cb0a9dcu, 0x76f988dau,
        0x983e5152u, 0xa831c66du, 0xb00327c8u, 0xbf597fc7u, 0xc6e00bf3u, 0xd5a79147u,
        0x06ca6351u, 0x14292967u, 0x27b70a85u, 0x2e1b2138u, 0x4d2c6dfcu, 0x53380d13u,
        0x650a7354u, 0x766a0abbu, 0x81c2c92eu, 0x92722c85u, 0xa2bfe8a1u, 0xa81a664bu,
        0xc24b8b70u, 0xc76c51a3u, 0xd192e819u, 0xd6990624u, 0xf40e3585u, 0x106aa070u,
        0x19a4c116u, 0x1e376c08u, 0x2748774cu, 0x34b0bcb5u, 0x391c0cb3u, 0x4ed8aa4au,
        0x5b9cca4fu, 0x682e6ff3u, 0x748f82eeu, 0x78a5636fu, 0x84c87814u, 0x8cc70208u,
        0x90befffau, 0xa4506cebu, 0xbef9a3f7u, 0xc67178f2u};
    uint32_t h0 = 0x6a09e667u;
    uint32_t h1 = 0xbb67ae85u;
    uint32_t h2 = 0x3c6ef372u;
    uint32_t h3 = 0xa54ff53au;
    uint32_t h4 = 0x510e527fu;
    uint32_t h5 = 0x9b05688cu;
    uint32_t h6 = 0x1f83d9abu;
    uint32_t h7 = 0x5be0cd19u;
    size_t blocks = (length + 9u + 63u) / 64u;
    size_t block;
    unsigned char *buffer = calloc(blocks, 64u);
    unsigned long long bits;
    int byte;

    if (!buffer) {
        fail("Cannot allocate memory.");
    }
    memcpy(buffer, data, length);
    buffer[length] = 0x80u;
    bits = (unsigned long long)length * 8ull;
    for (byte = 0; byte < 8; ++byte) {
        buffer[blocks * 64u - 1u - (size_t)byte] = (unsigned char)(bits >> (8 * byte));
    }
    for (block = 0; block < blocks; ++block) {
        uint32_t word[64];
        uint32_t a = h0;
        uint32_t b = h1;
        uint32_t c = h2;
        uint32_t d = h3;
        uint32_t e = h4;
        uint32_t f = h5;
        uint32_t g = h6;
        uint32_t h = h7;
        int i;

        for (i = 0; i < 16; ++i) {
            size_t offset = block * 64u + (size_t)i * 4u;

            word[i] = ((uint32_t)buffer[offset] << 24) | ((uint32_t)buffer[offset + 1] << 16) |
                      ((uint32_t)buffer[offset + 2] << 8) | (uint32_t)buffer[offset + 3];
        }
        for (i = 16; i < 64; ++i) {
            uint32_t s0 = rot(word[i - 15], 7) ^ rot(word[i - 15], 18) ^ (word[i - 15] >> 3);
            uint32_t s1 = rot(word[i - 2], 17) ^ rot(word[i - 2], 19) ^ (word[i - 2] >> 10);

            word[i] = word[i - 16] + s0 + word[i - 7] + s1;
        }
        for (i = 0; i < 64; ++i) {
            uint32_t s1 = rot(e, 6) ^ rot(e, 11) ^ rot(e, 25);
            uint32_t choose = (e & f) ^ ((~e) & g);
            uint32_t t1 = h + s1 + choose + k[i] + word[i];
            uint32_t s0 = rot(a, 2) ^ rot(a, 13) ^ rot(a, 22);
            uint32_t majority = (a & b) ^ (a & c) ^ (b & c);
            uint32_t t2 = s0 + majority;

            h = g;
            g = f;
            f = e;
            e = d + t1;
            d = c;
            c = b;
            b = a;
            a = t1 + t2;
        }
        h0 += a;
        h1 += b;
        h2 += c;
        h3 += d;
        h4 += e;
        h5 += f;
        h6 += g;
        h7 += h;
    }
    free(buffer);
    {
        uint32_t hash[8] = {h0, h1, h2, h3, h4, h5, h6, h7};
        int i;

        for (i = 0; i < 8; ++i) {
            out[4 * i] = (unsigned char)(hash[i] >> 24);
            out[4 * i + 1] = (unsigned char)(hash[i] >> 16);
            out[4 * i + 2] = (unsigned char)(hash[i] >> 8);
            out[4 * i + 3] = (unsigned char)hash[i];
        }
    }
}

static void sha256_hex(const void *data, size_t length, char out[65]) {
    unsigned char raw[32];
    int i;

    sha256(data, length, raw);
    for (i = 0; i < 32; ++i) {
        sprintf(out + 2 * i, "%02x", raw[i]);
    }
}

static void sha_ready(void) {
    static int ready;
    static const unsigned char expect[32] = {
        0xba, 0x78, 0x16, 0xbf, 0x8f, 0x01, 0xcf, 0xea, 0x41, 0x41, 0x40,
        0xde, 0x5d, 0xae, 0x22, 0x23, 0xb0, 0x03, 0x61, 0xa3, 0x96, 0x17,
        0x7a, 0x9c, 0xb4, 0x10, 0xff, 0x61, 0xf2, 0x00, 0x15, 0xad};
    unsigned char out[32];

    if (ready) {
        return;
    }
    sha256("abc", 3, out);
    if (memcmp(out, expect, 32) != 0) {
        fail("The SHA-256 self-check failed.");
    }
    ready = 1;
}

static const char *env_text(const char *name) {
    const char *value = getenv(name);

    if (!value || !value[0]) {
        fail("A trace variable is unset.");
    }
    return value;
}

static FILE *memory(char **text, size_t *length) {
    FILE *out = open_memstream(text, length);

    if (!out) {
        fail("Cannot allocate memory.");
    }
    return out;
}

static char *store_side(const char *bytes, size_t length) {
    char *hash = malloc(65);
    char path[4096];
    const char *dir = env_text("OSQP_LINSYS_SIDES");
    int wrote;
    FILE *existing;

    if (!hash) {
        fail("Cannot allocate memory.");
    }
    sha256_hex(bytes, length, hash);
    wrote = snprintf(path, sizeof path, "%s/%s", dir, hash);
    if (wrote < 0 || wrote >= (int)sizeof path) {
        fail("The side path is too long.");
    }
    existing = fopen(path, "rb");
    if (existing) {
        char *old = malloc(length + 1);
        size_t got;

        if (!old) {
            fail("Cannot allocate memory.");
        }
        got = fread(old, 1, length + 1, existing);
        fclose(existing);
        if (got != length || memcmp(old, bytes, length) != 0) {
            fail("A side file already has different bytes.");
        }
        free(old);
    } else {
        FILE *out = fopen(path, "wb");

        if (!out || fwrite(bytes, 1, length, out) != length || fclose(out)) {
            fail("Cannot write the side file.");
        }
    }
    return hash;
}

static Slot *find_slot(const qdldl_solver *solver) {
    int i;

    for (i = 0; i < 8; ++i) {
        if (slots[i].used && slots[i].solver == solver) {
            return &slots[i];
        }
    }
    fail("The solver is not in the table.");
    return NULL;
}

static void add_slot(qdldl_solver *solver, OSQPInt nnz_p, OSQPInt nnz_a) {
    int i;

    for (i = 0; i < 8; ++i) {
        if (!slots[i].used) {
            slots[i].used = 1;
            slots[i].solver = solver;
            slots[i].nnz_p = nnz_p;
            slots[i].nnz_a = nnz_a;
            return;
        }
    }
    fail("The solver table is full.");
}

static void drop_slot(const qdldl_solver *solver) {
    int i;

    for (i = 0; i < 8; ++i) {
        if (slots[i].used && slots[i].solver == solver) {
            slots[i].used = 0;
            return;
        }
    }
    fail("The solver is not in the table.");
}

static void log_call(const char *call, long long code, qdldl_solver *solver, int scratch,
                     const OSQPFloat *solution, OSQPInt solution_count, const char *input_hash,
                     const OSQPInt *admm) {
    const char *path = env_text("OSQP_LINSYS_TRACE");
    const char *name = env_text("OSQP_LINSYS_CASE");
    const char *cursor;
    OSQPInt nnz_p = 0;
    OSQPInt nnz_a = 0;
    char *text = NULL;
    size_t length = 0;
    char hash[65];
    FILE *mem;
    FILE *out;

    for (cursor = name; *cursor; ++cursor) {
        if (*cursor == '"' || *cursor == '\\') {
            fail("The case name has a quote.");
        }
    }
    if (solver) {
        Slot *slot = find_slot(solver);

        nnz_p = slot->nnz_p;
        nnz_a = slot->nnz_a;
    }
    mem = memory(&text, &length);
    linsys_dump(mem, call, code, solver, scratch, solution, solution_count, nnz_p, nnz_a);
    if (fclose(mem)) {
        fail("Cannot write the state.");
    }
    sha256_hex(text, length, hash);
    free(text);
    out = fopen(path, "a");
    if (!out) {
        fail("Cannot open the trace.");
    }
    fprintf(out,
            "{\"case\":\"%s\",\"call_index\":%d,\"call\":\"%s\",\"return_code\":%lld,"
            "\"sha256\":\"%s\",\"input\":\"%s\",\"admm_iter\":",
            name, call_index, call, code, hash, input_hash);
    if (admm) {
        fprintf(out, "%lld", (long long)*admm);
    } else {
        fputs("null", out);
    }
    fputs("}\n", out);
    if (fclose(out)) {
        fail("Cannot write the trace.");
    }
    ++call_index;
}

static char *capture_init(const OSQPMatrix *P, const OSQPMatrix *A, const OSQPVectorf *rho_vec,
                          const OSQPSettings *settings, OSQPInt polishing) {
    char *text = NULL;
    size_t length = 0;
    int first = 0;
    FILE *mem = memory(&text, &length);

    fprintf(mem, "{\"n\":%lld,\"m\":%lld,\"polishing\":%lld", (long long)P->csc->n,
            (long long)A->csc->m, (long long)polishing);
    linsys_hex(mem, "sigma", settings->sigma, &first);
    linsys_hex(mem, "rho", settings->rho, &first);
    linsys_csc(mem, "P", P->csc, &first);
    linsys_csc(mem, "A", A->csc, &first);
    linsys_floats(mem, "rho_vec", rho_vec ? rho_vec->values : NULL,
                  rho_vec ? rho_vec->length : 0, &first);
    fputc('}', mem);
    if (fclose(mem)) {
        fail("Cannot write the input.");
    }
    return text;
}

static OSQPInt wrap_solve(qdldl_solver *self, OSQPVectorf *b, OSQPInt admm_iter);
static void wrap_settings(qdldl_solver *self, const OSQPSettings *settings);
static void wrap_warm(qdldl_solver *self, const OSQPVectorf *x);
static OSQPInt wrap_matrices(qdldl_solver *self, const OSQPMatrix *P, const OSQPInt *Px_new_idx,
                             OSQPInt P_new_n, const OSQPMatrix *A, const OSQPInt *Ax_new_idx,
                             OSQPInt A_new_n);
static OSQPInt wrap_rho(qdldl_solver *self, const OSQPVectorf *rho_vec, OSQPFloat rho_sc);
static void wrap_free(qdldl_solver *self);

/* Do not read the pointers from a solver that is already wrapped. */
static void hook(qdldl_solver *solver) {
    if (!saved_targets) {
        real_solve = solver->solve;
        real_settings = solver->update_settings;
        real_warm = solver->warm_start;
        real_free = solver->free;
        real_matrices = solver->update_matrices;
        real_rho = solver->update_rho_vec;
        saved_targets = 1;
    }
    solver->solve = wrap_solve;
    solver->update_settings = wrap_settings;
    solver->warm_start = wrap_warm;
    solver->free = wrap_free;
    solver->update_matrices = wrap_matrices;
    solver->update_rho_vec = wrap_rho;
}

static OSQPInt wrap_solve(qdldl_solver *self, OSQPVectorf *b, OSQPInt admm_iter) {
    char *text = NULL;
    size_t length = 0;
    int first = 1;
    FILE *mem = memory(&text, &length);
    char *hash;
    OSQPInt code;

    fputc('{', mem);
    linsys_floats(mem, "rhs", b->values, b->length, &first);
    fprintf(mem, ",\"admm_iter\":%lld}", (long long)admm_iter);
    if (fclose(mem)) {
        fail("Cannot write the input.");
    }
    hash = store_side(text, length);
    free(text);
    code = real_solve(self, b, admm_iter);
    log_call("solve_linsys_qdldl", code, self, 0, b->values, b->length, hash, &admm_iter);
    free(hash);
    return code;
}

static void wrap_settings(qdldl_solver *self, const OSQPSettings *settings) {
    char *text = NULL;
    size_t length = 0;
    int first = 1;
    FILE *mem = memory(&text, &length);
    char *hash;

    fputc('{', mem);
    linsys_hex(mem, "sigma", settings->sigma, &first);
    linsys_hex(mem, "rho", settings->rho, &first);
    fputc('}', mem);
    if (fclose(mem)) {
        fail("Cannot write the input.");
    }
    hash = store_side(text, length);
    free(text);
    real_settings(self, settings);
    log_call("update_settings_linsys_solver_qdldl", 0, self, 0, NULL, 0, hash, NULL);
    free(hash);
}

static void wrap_warm(qdldl_solver *self, const OSQPVectorf *x) {
    char *text = NULL;
    size_t length = 0;
    int first = 1;
    FILE *mem = memory(&text, &length);
    char *hash;

    fputc('{', mem);
    linsys_floats(mem, "x", x->values, x->length, &first);
    fputc('}', mem);
    if (fclose(mem)) {
        fail("Cannot write the input.");
    }
    hash = store_side(text, length);
    free(text);
    real_warm(self, x);
    log_call("warm_start_linsys_solver_qdldl", 0, self, 0, NULL, 0, hash, NULL);
    free(hash);
}

static OSQPInt wrap_matrices(qdldl_solver *self, const OSQPMatrix *P, const OSQPInt *Px_new_idx,
                             OSQPInt P_new_n, const OSQPMatrix *A, const OSQPInt *Ax_new_idx,
                             OSQPInt A_new_n) {
    char *text = NULL;
    size_t length = 0;
    int first = 0;
    FILE *mem = memory(&text, &length);
    char *hash;
    OSQPInt code;

    fprintf(mem, "{\"P_n\":%lld,\"A_n\":%lld", (long long)P_new_n, (long long)A_new_n);
    linsys_ints(mem, "P_idx", Px_new_idx, P_new_n, &first);
    linsys_ints(mem, "A_idx", Ax_new_idx, A_new_n, &first);
    linsys_floats(mem, "P_x", P_new_n > 0 ? P->csc->x : NULL, P->csc->p[P->csc->n], &first);
    linsys_floats(mem, "A_x", A_new_n > 0 ? A->csc->x : NULL, A->csc->p[A->csc->n], &first);
    fputc('}', mem);
    if (fclose(mem)) {
        fail("Cannot write the input.");
    }
    hash = store_side(text, length);
    free(text);
    code = real_matrices(self, P, Px_new_idx, P_new_n, A, Ax_new_idx, A_new_n);
    log_call("update_linsys_solver_matrices_qdldl", code, self, 0, NULL, 0, hash, NULL);
    free(hash);
    return code;
}

static OSQPInt wrap_rho(qdldl_solver *self, const OSQPVectorf *rho_vec, OSQPFloat rho_sc) {
    char *text = NULL;
    size_t length = 0;
    int first = 1;
    FILE *mem = memory(&text, &length);
    char *hash;
    OSQPInt code;

    fputc('{', mem);
    linsys_hex(mem, "rho_sc", rho_sc, &first);
    linsys_floats(mem, "rho_vec", rho_vec ? rho_vec->values : NULL, rho_vec ? rho_vec->length : 0,
                  &first);
    fputc('}', mem);
    if (fclose(mem)) {
        fail("Cannot write the input.");
    }
    hash = store_side(text, length);
    free(text);
    code = real_rho(self, rho_vec, rho_sc);
    log_call("update_linsys_solver_rho_vec_qdldl", code, self, 0, NULL, 0, hash, NULL);
    free(hash);
    return code;
}

static void wrap_free(qdldl_solver *self) {
    drop_slot(self);
    real_free(self);
}

OSQPInt __wrap_init_linsys_solver_qdldl(qdldl_solver **sp, const OSQPMatrix *P,
                                        const OSQPMatrix *A, const OSQPVectorf *rho_vec,
                                        const OSQPSettings *settings, OSQPInt polishing) {
    char *text;
    char *hash;
    OSQPInt code;

    sha_ready();
    text = capture_init(P, A, rho_vec, settings, polishing);
    hash = store_side(text, strlen(text));
    free(text);
    code = __real_init_linsys_solver_qdldl(sp, P, A, rho_vec, settings, polishing);
    if (code == 0 && sp && *sp) {
        hook(*sp);
        add_slot(*sp, P->csc->p[P->csc->n], A->csc->p[A->csc->n]);
        log_call("init_linsys_solver_qdldl", code, *sp, 1, NULL, 0, hash, NULL);
    } else {
        log_call("init_linsys_solver_qdldl", code, NULL, 0, NULL, 0, hash, NULL);
    }
    free(hash);
    return code;
}
