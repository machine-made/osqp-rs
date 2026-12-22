/* SPDX-License-Identifier: Apache-2.0 */
#include "osqp.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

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

static void print_number(FILE *output, OSQPFloat value) {
  if (isnan(value)) fputs("\"NaN\"", output);
  else if (isinf(value)) fputs(value > 0 ? "\"Infinity\"" : "\"-Infinity\"", output);
  else fprintf(output, "%.17g", value);
}

static void print_vector(FILE *output, const OSQPFloat *values, OSQPInt count) {
  OSQPInt i;
  if (!values) { fputs("null", output); return; }
  fputc('[', output);
  for (i = 0; i < count; ++i) {
    if (i) fputs(", ", output);
    print_number(output, values[i]);
  }
  fputc(']', output);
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

static void print_solve(FILE *output, OSQPSolver *solver, OSQPInt n, OSQPInt m,
                        OSQPInt warm_previous, OSQPInt warm_status) {
  OSQPInfo *info = solver->info;
  OSQPSolution local, *solution = solver->solution;
  int primal_cert, dual_cert, has_solution;
  if (!solution) {
    local.x = allocate((size_t)n, sizeof(OSQPFloat));
    local.y = allocate((size_t)m, sizeof(OSQPFloat));
    local.prim_inf_cert = allocate((size_t)m, sizeof(OSQPFloat));
    local.dual_inf_cert = allocate((size_t)n, sizeof(OSQPFloat));
    if (osqp_get_solution(solver, &local)) fail("Cannot get solution.");
    solution = &local;
  }
  primal_cert = info->status_val == OSQP_PRIMAL_INFEASIBLE ||
                info->status_val == OSQP_PRIMAL_INFEASIBLE_INACCURATE;
  dual_cert = info->status_val == OSQP_DUAL_INFEASIBLE ||
              info->status_val == OSQP_DUAL_INFEASIBLE_INACCURATE;
  has_solution = !primal_cert && !dual_cert && info->status_val != OSQP_NON_CVX;
  fprintf(output, "{\n  \"status_val\": %lld,\n  \"status\": \"%s\",\n  \"iter\": %lld,\n",
          (long long)info->status_val, info->status, (long long)info->iter);
  fputs("  \"x\": ", output);
  print_vector(output, has_solution ? solution->x : NULL, n);
  fputs(",\n  \"y\": ", output);
  print_vector(output, has_solution ? solution->y : NULL, m);
#define OUTPUT_FLOAT(field) fputs(",\n  \"" #field "\": ", output); print_number(output, info->field)
  OUTPUT_FLOAT(obj_val);
  OUTPUT_FLOAT(prim_res);
  OUTPUT_FLOAT(dual_res);
  OUTPUT_FLOAT(rho_estimate);
#undef OUTPUT_FLOAT
  fputs(",\n  \"prim_inf_cert\": ", output);
  print_vector(output, primal_cert ? solution->prim_inf_cert : NULL, m);
  fputs(",\n  \"dual_inf_cert\": ", output);
  print_vector(output, dual_cert ? solution->dual_inf_cert : NULL, n);
  fprintf(output, ",\n  \"status_polish\": %lld,\n  \"rho_updates\": %lld,\n"
                  "  \"warm_start_previous\": %lld,\n  \"warm_start_status\": %lld\n}\n",
          (long long)info->status_polish, (long long)info->rho_updates,
          (long long)warm_previous, (long long)warm_status);
  if (solution == &local) {
    free(local.x);
    free(local.y);
    free(local.prim_inf_cert);
    free(local.dual_inf_cert);
  }
}

static void print_string(FILE *output, const char *text) {
  const unsigned char *p = (const unsigned char *)text;
  fputc('"', output);
  for (; *p; ++p) {
    if (*p == '"' || *p == '\\') fputc('\\', output);
    if (*p < 32) fprintf(output, "\\u%04x", *p);
    else fputc(*p, output);
  }
  fputc('"', output);
}

static OSQPInt call(FILE *input, OSQPSolver *solver, OSQPCscMatrix *P,
                    OSQPCscMatrix *A, OSQPInt n, OSQPInt m, const char **error) {
  char verb[80], target[80], name[80];
  OSQPFloat *x = NULL, *y = NULL, *values;
  OSQPInt count, i, result;
  OSQPSettings settings;
  if (fscanf(input, "%79s", verb) != 1) fail("Missing call.");
  if (!strcmp(verb, "cold_start")) {
    osqp_cold_start(solver);
    return 0;
  }
  if (!strcmp(verb, "update_rho")) {
    OSQPFloat rho = number(input);
    result = osqp_update_rho(solver, rho);
    /* This API uses a local code for a rejected rho value. */
    if (result == 1 && rho <= 0) *error = "rho must be positive";
    return result;
  }
  if (!strcmp(verb, "update_settings")) {
    settings = *solver->settings;
    count = integer(input);
    for (i = 0; i < count; ++i) {
      if (fscanf(input, "%79s", name) != 1) fail("Missing setting name.");
      set_setting(&settings, name, number(input));
    }
    return osqp_update_settings(solver, &settings);
  }
  if (fscanf(input, "%79s", target) != 1) fail("Missing call target.");
  if (!strcmp(verb, "warm_start")) {
    if (!strcmp(target, "x") || !strcmp(target, "xy")) {
      x = allocate((size_t)n, sizeof(*x));
      for (i = 0; i < n; ++i) x[i] = number(input);
    }
    if (!strcmp(target, "y") || !strcmp(target, "xy")) {
      y = allocate((size_t)m, sizeof(*y));
      for (i = 0; i < m; ++i) y[i] = number(input);
    }
    if (!x && !y) fail("Invalid warm start target.");
    result = osqp_warm_start(solver, x, y);
    free(x);
    free(y);
    return result;
  }
  if (!strcmp(verb, "update_data_vec")) {
    if (strcmp(target, "q") && strcmp(target, "l") && strcmp(target, "u"))
      fail("Invalid vector target.");
    count = !strcmp(target, "q") ? n : m;
    values = allocate((size_t)count, sizeof(*values));
    for (i = 0; i < count; ++i) values[i] = number(input);
    result = osqp_update_data_vec(solver,
        !strcmp(target, "q") ? values : NULL,
        !strcmp(target, "l") ? values : NULL,
        !strcmp(target, "u") ? values : NULL);
    free(values);
    return result;
  }
  if (!strcmp(verb, "update_data_mat")) {
    OSQPCscMatrix *matrix_value;
    OSQPInt row, col, k;
    if (strcmp(target, "P") && strcmp(target, "A")) fail("Invalid matrix target.");
    matrix_value = !strcmp(target, "P") ? P : A;
    count = integer(input);
    if (count != matrix_value->p[n]) fail("Matrix update must keep the pattern.");
    values = allocate((size_t)count, sizeof(*values));
    for (col = 0; col < n; ++col) {
      for (k = matrix_value->p[col]; k < matrix_value->p[col + 1]; ++k) {
        row = integer(input);
        i = integer(input);
        if (row != matrix_value->i[k] || i != col)
          fail("Matrix update must keep the pattern.");
        values[k] = number(input);
      }
    }
    result = osqp_update_data_mat(solver,
        !strcmp(target, "P") ? values : NULL, NULL,
        !strcmp(target, "P") ? count : 0,
        !strcmp(target, "A") ? values : NULL, NULL,
        !strcmp(target, "A") ? count : 0);
    /* The driver checks the pattern before the API can reject its counts. */
    if (result == 1) *error = "new KKT matrix is not quasidefinite";
    free(values);
    return result;
  }
  fail("Unknown call.");
  return 0;
}

int main(int argc, char **argv) {
  FILE *input, *output;
  OSQPInt n, m, count, i, warm_previous = 0, warm_status = 0, calls = -1, code;
  OSQPSettings settings;
  OSQPSolver *solver = NULL;
  OSQPCscMatrix *P, *A;
  OSQPFloat *q, *l, *u;
  char name[80];
  if (argc != 3) fail("Use: ref_driver CASE OUTPUT.");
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
    if (strcmp(name, "calls")) fail("Extra case data.");
    calls = integer(input);
  }
  output = fopen(argv[2], "w");
  if (!output) fail("Cannot open output.");
  code = osqp_setup(&solver, P, q, A, l, u, m, n, &settings);
  if (code) {
    fprintf(output, "{\n  \"setup_error\": %lld,\n  \"error\": ", (long long)code);
    print_string(output, osqp_error_message(code));
    fputs("\n}\n", output);
  } else {
    if (warm_previous) {
      OSQPFloat *x, *y;
      if (!solver->solution) fail("Warm start needs an allocated solution.");
      if (osqp_solve(solver)) fail("First solve failed.");
      warm_status = solver->info->status_val;
      if (warm_status != OSQP_SOLVED && warm_status != OSQP_SOLVED_INACCURATE)
        fail("Warm start needs a previous solution.");
      x = allocate((size_t)n, sizeof(*x));
      y = allocate((size_t)m, sizeof(*y));
      memcpy(x, solver->solution->x, (size_t)n * sizeof(*x));
      if (m) memcpy(y, solver->solution->y, (size_t)m * sizeof(*y));
      /* A new workspace uses only the previous primal and dual values. */
      osqp_cleanup(solver);
      solver = NULL;
      if (osqp_setup(&solver, P, q, A, l, u, m, n, &settings)) fail("Warm setup failed.");
      if (osqp_warm_start(solver, x, y)) fail("Warm start failed.");
      free(x);
      free(y);
    }
    if (osqp_solve(solver)) fail("Solver run failed.");
    if (calls >= 0) fputs("{\n  \"first\": ", output);
    print_solve(output, solver, n, m, warm_previous, warm_status);
    if (calls >= 0) {
      fputs(",  \"calls\": [", output);
      for (i = 0; i < calls; ++i) {
        /* A line limits each call, so extra values cannot become another call. */
        char *line = allocate(1048576, 1);
        FILE *call_input = tmpfile();
        size_t length;
        int c;
        const char *error = NULL;
        do { c = fgetc(input); } while (c == '\n' || c == '\r');
        if (c == EOF || ungetc(c, input) == EOF || !fgets(line, 1048576, input))
          fail("Missing call line.");
        length = strcspn(line, "\r\n");
        if (length == 1048575) fail("Call line is too long.");
        line[length] = 0;
        if (!call_input || fputs(line, call_input) == EOF || fseek(call_input, 0, SEEK_SET))
          fail("Cannot read call line.");
        code = call(call_input, solver, P, A, n, m, &error);
        if (fscanf(call_input, "%79s", name) != EOF) fail("Extra call data.");
        if (fclose(call_input)) fail("Cannot close call line.");
        if (i) fputs(", ", output);
        fputs("{\"call\": ", output);
        print_string(output, line);
        fprintf(output, ", \"return_code\": %lld, \"error\": ", (long long)code);
        if (code) print_string(output, error ? error : osqp_error_message(code));
        else fputs("null", output);
        fputc('}', output);
        free(line);
      }
      if (osqp_solve(solver)) fail("Second solve failed.");
      fputs("],\n  \"second\": ", output);
      print_solve(output, solver, n, m, 0, 0);
      fputs("}\n", output);
    }
  }
  if (fscanf(input, "%79s", name) != EOF) fail("Extra case data.");
  if (fclose(input)) fail("Cannot close case.");
  if (fclose(output)) fail("Cannot close output.");
  osqp_cleanup(solver);
  free_matrix(P);
  free_matrix(A);
  free(q);
  free(l);
  free(u);
  return 0;
}
