/* SPDX-License-Identifier: Apache-2.0 */
#define _POSIX_C_SOURCE 200809L

#include "osqp.h"

#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static void fail(const char *message) {
  fprintf(stderr, "%s\n", message);
  exit(1);
}

static void *allocate(size_t count, size_t size) {
  void *result = calloc(count ? count : 1, size);
  if (!result) fail("Cannot allocate memory.");
  return result;
}

static void label(FILE *input, const char *expected) {
  char word[80];
  if (fscanf(input, "%79s", word) != 1 || strcmp(word, expected))
    fail("Invalid case label.");
}

static OSQPInt integer(FILE *input) {
  long long result;
  if (fscanf(input, "%lld", &result) != 1 || result < 0 || result > 1000000)
    fail("Invalid case count.");
  return (OSQPInt)result;
}

static OSQPFloat number(FILE *input) {
  double result;
  if (fscanf(input, "%lf", &result) != 1 || !isfinite(result))
    fail("Invalid case number.");
  return result;
}

static OSQPFloat *vector(FILE *input, const char *name, OSQPInt count) {
  OSQPFloat *values = allocate((size_t)count, sizeof(*values));
  OSQPInt i;
  label(input, name);
  for (i = 0; i < count; ++i) values[i] = number(input);
  return values;
}

static OSQPCscMatrix *matrix(FILE *input, const char *name, OSQPInt rows,
                             OSQPInt cols, int upper) {
  OSQPInt count, k, col, row, last_col = -1, last_row = -1;
  OSQPInt *p, *indices;
  OSQPFloat *values;
  OSQPCscMatrix *result;
  label(input, name);
  count = integer(input);
  p = allocate((size_t)cols + 1, sizeof(*p));
  indices = allocate((size_t)count, sizeof(*indices));
  values = allocate((size_t)count, sizeof(*values));
  for (k = 0; k < count; ++k) {
    row = integer(input);
    col = integer(input);
    if (row >= rows || col >= cols || (upper && row > col) ||
        col < last_col || (col == last_col && row <= last_row))
      fail("Invalid matrix entry order or index.");
    indices[k] = row;
    values[k] = number(input);
    ++p[col + 1];
    last_col = col;
    last_row = row;
  }
  for (col = 0; col < cols; ++col) p[col + 1] += p[col];
  result = OSQPCscMatrix_new(rows, cols, count, values, indices, p);
  if (!result) fail("Cannot create matrix.");
  return result;
}

static void free_matrix(OSQPCscMatrix *matrix_value) {
  free(matrix_value->p);
  free(matrix_value->i);
  free(matrix_value->x);
  OSQPCscMatrix_free(matrix_value);
}

static void set_setting(OSQPSettings *settings, const char *name, double value) {
#define FLOAT_SETTING(field) if (!strcmp(name, #field)) { settings->field = value; return; }
#define INT_SETTING(field) if (!strcmp(name, #field)) { \
    if (value < -1000000 || value > 1000000 || floor(value) != value) \
      fail("Invalid integer setting."); \
    settings->field = (OSQPInt)value; return; }
  FLOAT_SETTING(rho)
  FLOAT_SETTING(sigma)
  FLOAT_SETTING(alpha)
  FLOAT_SETTING(eps_abs)
  FLOAT_SETTING(eps_rel)
  FLOAT_SETTING(eps_prim_inf)
  FLOAT_SETTING(eps_dual_inf)
  FLOAT_SETTING(delta)
  FLOAT_SETTING(adaptive_rho_tolerance)
  FLOAT_SETTING(adaptive_rho_fraction)
  FLOAT_SETTING(cg_tol_fraction)
  FLOAT_SETTING(time_limit)
  INT_SETTING(adaptive_rho)
  INT_SETTING(adaptive_rho_interval)
  INT_SETTING(scaling)
  INT_SETTING(polishing)
  INT_SETTING(polish_refine_iter)
  INT_SETTING(max_iter)
  INT_SETTING(check_termination)
  INT_SETTING(warm_starting)
  INT_SETTING(scaled_termination)
  INT_SETTING(check_dualgap)
  INT_SETTING(rho_is_vec)
  INT_SETTING(allocate_solution)
  INT_SETTING(verbose)
  INT_SETTING(profiler_level)
  INT_SETTING(device)
  INT_SETTING(cg_max_iter)
  INT_SETTING(cg_tol_reduction)
  INT_SETTING(cg_precond)
  INT_SETTING(linsys_solver)
#undef FLOAT_SETTING
#undef INT_SETTING
  fail("Unknown setting name.");
}

/* Little-endian IEEE-754 bytes, the same order as Rust to_le_bytes. */
static uint64_t fnv1a64(const OSQPFloat *values, OSQPInt count) {
  uint64_t hash = UINT64_C(14695981039346656037);
  OSQPInt i;
  int byte;
  if (!values) return hash;
  for (i = 0; i < count; ++i) {
    const unsigned char *bytes = (const unsigned char *)&values[i];
    for (byte = 0; byte < 8; ++byte) {
      hash ^= bytes[byte];
      hash *= UINT64_C(1099511628211);
    }
  }
  return hash;
}

static double elapsed(const struct timespec *start, const struct timespec *stop) {
  return (double)(stop->tv_sec - start->tv_sec) +
         (double)(stop->tv_nsec - start->tv_nsec) / 1e9;
}

static int has_solution(OSQPInt status) {
  return status != OSQP_PRIMAL_INFEASIBLE &&
         status != OSQP_PRIMAL_INFEASIBLE_INACCURATE &&
         status != OSQP_DUAL_INFEASIBLE &&
         status != OSQP_DUAL_INFEASIBLE_INACCURATE && status != OSQP_NON_CVX;
}

int main(int argc, char **argv) {
  FILE *input;
  OSQPInt n, m, count, i, warm_previous = 0, code;
  OSQPSettings settings;
  OSQPSolver *solver = NULL;
  OSQPCscMatrix *P, *A;
  OSQPFloat *q, *l, *u, *x;
  OSQPInfo *info;
  struct timespec start, stop;
  double setup_s, solve_s;
  char name[80];
  uint64_t hash;
  if (argc != 2) fail("Use: speed_driver CASE.");
  input = fopen(argv[1], "r");
  if (!input) fail("Cannot open case.");
  label(input, "OSQP_REFERENCE_V1");
  n = integer(input);
  m = integer(input);
  if (!n || n > 10000 || m > 10000) fail("Invalid case size.");
  P = matrix(input, "P", n, n, 1);
  q = vector(input, "q", n);
  A = matrix(input, "A", m, n, 0);
  l = vector(input, "l", m);
  u = vector(input, "u", m);
  osqp_set_default_settings(&settings);
  settings.verbose = 0;
  label(input, "settings");
  count = integer(input);
  for (i = 0; i < count; ++i) {
    double value;
    if (fscanf(input, "%79s", name) != 1) fail("Missing setting name.");
    value = number(input);
    if (!strcmp(name, "warm_start_previous")) {
      if (value != 0 && value != 1) fail("Invalid warm start setting.");
      warm_previous = (OSQPInt)value;
    } else set_setting(&settings, name, value);
  }
  if (fscanf(input, "%79s", name) != EOF) {
    if (!strcmp(name, "calls")) fail("The speed driver does not run calls.");
    fail("Extra case data.");
  }
  if (warm_previous) fail("The speed driver does not time a warm start.");
  if (fclose(input)) fail("Cannot close case.");
  clock_gettime(CLOCK_MONOTONIC, &start);
  code = osqp_setup(&solver, P, q, A, l, u, m, n, &settings);
  clock_gettime(CLOCK_MONOTONIC, &stop);
  setup_s = elapsed(&start, &stop);
  if (code) fail(osqp_error_message(code));
  clock_gettime(CLOCK_MONOTONIC, &start);
  code = osqp_solve(solver);
  clock_gettime(CLOCK_MONOTONIC, &stop);
  solve_s = elapsed(&start, &stop);
  if (code) fail("Solver run failed.");
  info = solver->info;
  x = NULL;
  if (has_solution(info->status_val)) {
    if (solver->solution && solver->solution->x) x = solver->solution->x;
    else {
      OSQPSolution local;
      memset(&local, 0, sizeof local);
      local.x = allocate((size_t)n, sizeof(OSQPFloat));
      local.y = allocate((size_t)m, sizeof(OSQPFloat));
      local.prim_inf_cert = allocate((size_t)m, sizeof(OSQPFloat));
      local.dual_inf_cert = allocate((size_t)n, sizeof(OSQPFloat));
      if (osqp_get_solution(solver, &local)) fail("Cannot get solution.");
      hash = fnv1a64(local.x, n);
      free(local.x);
      free(local.y);
      free(local.prim_inf_cert);
      free(local.dual_inf_cert);
      printf("setup_s %.9f\nsolve_s %.9f\niter %lld\nstatus %s\nx_fnv %016" PRIx64 "\n",
             setup_s, solve_s, (long long)info->iter, info->status, hash);
      osqp_cleanup(solver);
      free_matrix(P);
      free_matrix(A);
      free(q);
      free(l);
      free(u);
      return 0;
    }
  }
  hash = fnv1a64(x, n);
  printf("setup_s %.9f\nsolve_s %.9f\niter %lld\nstatus %s\nx_fnv %016" PRIx64 "\n",
         setup_s, solve_s, (long long)info->iter, info->status, hash);
  osqp_cleanup(solver);
  free_matrix(P);
  free_matrix(A);
  free(q);
  free(l);
  free(u);
  return 0;
}
