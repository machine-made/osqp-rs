/* SPDX-License-Identifier: Apache-2.0 */
/* Linker tracing leaves the original solver and AMD sources unchanged. */
#include "amd.h"
#include <stdio.h>
#include <stdlib.h>

_Static_assert(sizeof(SuiteSparse_long) == 8, "Use 64-bit AMD indices");

SuiteSparse_long __real_amd_l_order(SuiteSparse_long n,
    const SuiteSparse_long *ap, const SuiteSparse_long *ai,
    SuiteSparse_long *p, OSQPFloat *control, OSQPFloat *info);

static void array(FILE *out, const char *key, const SuiteSparse_long *v,
                  SuiteSparse_long n) {
    fprintf(out, "\"%s\":[", key);
    for (SuiteSparse_long i = 0; i < n; i++)
        fprintf(out, "%s%lld", i ? "," : "", (long long)v[i]);
    fprintf(out, "]");
}

SuiteSparse_long __wrap_amd_l_order(SuiteSparse_long n,
    const SuiteSparse_long *ap, const SuiteSparse_long *ai,
    SuiteSparse_long *p, OSQPFloat *control, OSQPFloat *info) {
    const char *path = getenv("OSQP_AMD_TRACE");
    if (!path || control) abort();
    SuiteSparse_long status = __real_amd_l_order(n, ap, ai, p, control, info);
    FILE *out = fopen(path, "a");
    if (!out) abort();
    fprintf(out, "{\"n\":%lld,\"status\":%lld,", (long long)n, (long long)status);
    array(out, "ap", ap, n+1); fprintf(out, ",");
    array(out, "ai", ai, ap[n]); fprintf(out, ",");
    array(out, "p", p, n); fprintf(out, "}\n");
    if (fclose(out)) abort();
    return status;
}
