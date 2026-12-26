/* Direct C FFI parity & oracle test harness for SCS(accum_by_atrans).
 *
 * Compiles directly against upstream `linsys/scs_matrix.c` and links
 * `libscs_rattle.so` (`scs_rattle_accum_by_atrans_{base,opt}`).
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "scs_matrix.h"
#include "scs_rattle.h"

static uint64_t splitmix64(uint64_t *state) {
  uint64_t z = (*state += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

static double next_f64(uint64_t *state, double lo, double hi) {
  uint64_t r = splitmix64(state);
  double u = (double)(r >> 11) * (1.0 / 9007199254740992.0);
  return u * (hi - lo) + lo;
}

static uint64_t f64_bits(double v) {
  uint64_t b = 0;
  memcpy(&b, &v, sizeof(b));
  return b;
}

static uint64_t ulp_dist(double a, double b) {
  if (a == b) return 0;
  int64_t ia = (int64_t)f64_bits(a);
  int64_t ib = (int64_t)f64_bits(b);
  if (ia < 0) ia = (int64_t)(0x8000000000000000ULL - (uint64_t)ia);
  if (ib < 0) ib = (int64_t)(0x8000000000000000ULL - (uint64_t)ib);
  return (uint64_t)(ia > ib ? ia - ib : ib - ia);
}

static int run_fixture_file(const char *fixture_path, const char *dump_c,
                            const char *dump_rbase, const char *dump_ropt) {
  FILE *f = fopen(fixture_path, "rb");
  if (!f) {
    fprintf(stderr, "Failed to open fixture %s\n", fixture_path);
    return 1;
  }
  uint32_t hdr[3];
  if (fread(hdr, sizeof(uint32_t), 3, f) != 3) {
    fclose(f);
    return 1;
  }
  size_t n = hdr[0], m = hdr[1], nnz = hdr[2];
  uint32_t *ap_u32 = (uint32_t *)malloc((n + 1) * sizeof(uint32_t));
  uint32_t *ai_u32 = (uint32_t *)malloc((nnz > 0 ? nnz : 1) * sizeof(uint32_t));
  scs_int *ap = (scs_int *)malloc((n + 1) * sizeof(scs_int));
  scs_int *ai = (scs_int *)malloc((nnz > 0 ? nnz : 1) * sizeof(scs_int));
  double *ax = (double *)malloc((nnz > 0 ? nnz : 1) * sizeof(double));
  double *x = (double *)malloc(m * sizeof(double));
  double *y0 = (double *)malloc(n * sizeof(double));
  double *y_exact = (double *)malloc(n * sizeof(double));
  double *y_c = (double *)malloc(n * sizeof(double));
  double *y_rb = (double *)malloc(n * sizeof(double));
  double *y_ro = (double *)malloc(n * sizeof(double));

  if (fread(ap_u32, sizeof(uint32_t), n + 1, f) != n + 1 ||
      fread(ai_u32, sizeof(uint32_t), nnz, f) != nnz ||
      fread(ax, sizeof(double), nnz, f) != nnz ||
      fread(x, sizeof(double), m, f) != m ||
      fread(y0, sizeof(double), n, f) != n ||
      fread(y_exact, sizeof(double), n, f) != n) {
    fprintf(stderr, "Short read on fixture %s\n", fixture_path);
    fclose(f);
    return 1;
  }
  fclose(f);

  for (size_t i = 0; i <= n; ++i) ap[i] = (scs_int)ap_u32[i];
  for (size_t i = 0; i < nnz; ++i) ai[i] = (scs_int)ai_u32[i];

  ScsMatrix A;
  A.m = (scs_int)m;
  A.n = (scs_int)n;
  A.p = ap;
  A.i = ai;
  A.x = ax;

  memcpy(y_c, y0, n * sizeof(double));
  memcpy(y_rb, y0, n * sizeof(double));
  memcpy(y_ro, y0, n * sizeof(double));

  SCS(accum_by_atrans)(&A, x, y_c);
  scs_rattle_accum_by_atrans_base(n, m, nnz, ap_u32, n + 1, ai_u32, nnz, ax,
                                  nnz, x, m, y_rb, n);
  scs_rattle_accum_by_atrans_opt(n, m, nnz, ap_u32, n + 1, ai_u32, nnz, ax,
                                 nnz, x, m, y_ro, n);

  if (dump_c) {
    FILE *out = fopen(dump_c, "wb");
    fwrite(y_c, sizeof(double), n, out);
    fclose(out);
  }
  if (dump_rbase) {
    FILE *out = fopen(dump_rbase, "wb");
    fwrite(y_rb, sizeof(double), n, out);
    fclose(out);
  }
  if (dump_ropt) {
    FILE *out = fopen(dump_ropt, "wb");
    fwrite(y_ro, sizeof(double), n, out);
    fclose(out);
  }

  uint64_t max_ulp_c_rb = 0;
  double max_abs_ro_exact = 0.0, max_abs_c_exact = 0.0, max_abs_ro_c = 0.0;
  for (size_t j = 0; j < n; ++j) {
    uint64_t u = ulp_dist(y_c[j], y_rb[j]);
    if (u > max_ulp_c_rb) max_ulp_c_rb = u;
    double ec = fabs(y_c[j] - y_exact[j]);
    double ero = fabs(y_ro[j] - y_exact[j]);
    double erc = fabs(y_ro[j] - y_c[j]);
    if (ec > max_abs_c_exact) max_abs_c_exact = ec;
    if (ero > max_abs_ro_exact) max_abs_ro_exact = ero;
    if (erc > max_abs_ro_c) max_abs_ro_c = erc;
  }

  printf("[fixture n=%zu m=%zu nnz=%zu] C vs rattle-base max_ulp=%llu | "
         "C vs exact=%.3e | rattle-opt vs exact=%.3e | rattle-opt vs C=%.3e\n",
         n, m, nnz, (unsigned long long)max_ulp_c_rb, max_abs_c_exact,
         max_abs_ro_exact, max_abs_ro_c);

  int fail = 0;
  if (max_abs_ro_exact > 1e-11 || max_abs_c_exact > 1e-11) {
    fprintf(stderr, "ERROR: excessive error vs exact reference\n");
    fail = 1;
  }
  free(ap_u32);
  free(ai_u32);
  free(ap);
  free(ai);
  free(ax);
  free(x);
  free(y0);
  free(y_exact);
  free(y_c);
  free(y_rb);
  free(y_ro);
  return fail;
}

static int run_random_suite(int require_exact_c_vs_rbase) {
  const size_t shapes[][3] = {
      {1, 1, 0},
      {16, 16, 0},
      {256, 512, 16},
      {1000, 2000, 32},
      {500, 2000, 64},
  };
  uint64_t st = 0x123456789ABCDEF0ULL;
  for (size_t s = 0; s < sizeof(shapes) / sizeof(shapes[0]); ++s) {
    size_t n = shapes[s][0], m = shapes[s][1], avg = shapes[s][2];
    uint32_t *ap_u32 = (uint32_t *)malloc((n + 1) * sizeof(uint32_t));
    scs_int *ap = (scs_int *)malloc((n + 1) * sizeof(scs_int));
    ap_u32[0] = 0;
    for (size_t j = 0; j < n; ++j) {
      size_t cl = (avg == 0) ? 0 : (size_t)(splitmix64(&st) % (2 * avg + 1));
      if (cl > m) cl = m;
      ap_u32[j + 1] = ap_u32[j] + (uint32_t)cl;
    }
    size_t nnz = ap_u32[n];
    for (size_t j = 0; j <= n; ++j) ap[j] = (scs_int)ap_u32[j];
    uint32_t *ai_u32 = (uint32_t *)malloc((nnz > 0 ? nnz : 1) * sizeof(uint32_t));
    scs_int *ai = (scs_int *)malloc((nnz > 0 ? nnz : 1) * sizeof(scs_int));
    double *ax = (double *)malloc((nnz > 0 ? nnz : 1) * sizeof(double));
    double *x = (double *)malloc(m * sizeof(double));
    double *y0 = (double *)malloc(n * sizeof(double));
    double *y_c = (double *)malloc(n * sizeof(double));
    double *y_rb = (double *)malloc(n * sizeof(double));
    double *y_ro = (double *)malloc(n * sizeof(double));

    for (size_t p = 0; p < nnz; ++p) {
      ai_u32[p] = (uint32_t)(splitmix64(&st) % m);
      ai[p] = (scs_int)ai_u32[p];
      ax[p] = next_f64(&st, -5.0, 5.0);
    }
    for (size_t i = 0; i < m; ++i) x[i] = next_f64(&st, -5.0, 5.0);
    for (size_t j = 0; j < n; ++j) y0[j] = next_f64(&st, -5.0, 5.0);

    ScsMatrix A = {ax, ai, ap, (scs_int)m, (scs_int)n};
    memcpy(y_c, y0, n * sizeof(double));
    memcpy(y_rb, y0, n * sizeof(double));
    memcpy(y_ro, y0, n * sizeof(double));

    SCS(accum_by_atrans)(&A, x, y_c);
    scs_rattle_accum_by_atrans_base(n, m, nnz, ap_u32, n + 1, ai_u32, nnz, ax,
                                    nnz, x, m, y_rb, n);
    scs_rattle_accum_by_atrans_opt(n, m, nnz, ap_u32, n + 1, ai_u32, nnz, ax,
                                   nnz, x, m, y_ro, n);

    uint64_t max_ulp_rb = 0;
    double max_rel_ro = 0.0;
    for (size_t j = 0; j < n; ++j) {
      uint64_t u = ulp_dist(y_c[j], y_rb[j]);
      if (u > max_ulp_rb) max_ulp_rb = u;
      double scale = fabs(y_rb[j]) + 1.0;
      double rel = fabs(y_ro[j] - y_rb[j]) / scale;
      if (rel > max_rel_ro) max_rel_ro = rel;
      if (!isfinite(y_c[j]) || !isfinite(y_rb[j]) || !isfinite(y_ro[j])) {
        fprintf(stderr, "Non-finite output at shape %zu col %zu\n", s, j);
        return 1;
      }
    }
    printf("[random n=%zu m=%zu nnz=%zu] C vs rattle-base max_ulp=%llu | "
           "rattle-opt vs rattle-base max_rel=%.3e\n",
           n, m, nnz, (unsigned long long)max_ulp_rb, max_rel_ro);
    if (require_exact_c_vs_rbase && max_ulp_rb != 0) {
      fprintf(stderr, "ERROR: expected 0 ULP between C and rattle-base\n");
      return 1;
    }
    if (max_rel_ro > 1e-12) {
      fprintf(stderr, "ERROR: rattle-opt exceeded Regime C tolerance\n");
      return 1;
    }
    free(ap_u32);
    free(ap);
    free(ai_u32);
    free(ai);
    free(ax);
    free(x);
    free(y0);
    free(y_c);
    free(y_rb);
    free(y_ro);
  }
  return 0;
}

int main(int argc, char **argv) {
  const char *fixture = NULL;
  const char *dump_c = NULL;
  const char *dump_rb = NULL;
  const char *dump_ro = NULL;
  int exact_c_vs_rb = 0;
  for (int i = 1; i < argc; ++i) {
    if (strcmp(argv[i], "--fixture") == 0 && i + 1 < argc) {
      fixture = argv[++i];
    } else if (strcmp(argv[i], "--dump-c") == 0 && i + 1 < argc) {
      dump_c = argv[++i];
    } else if (strcmp(argv[i], "--dump-rbase") == 0 && i + 1 < argc) {
      dump_rb = argv[++i];
    } else if (strcmp(argv[i], "--dump-ropt") == 0 && i + 1 < argc) {
      dump_ro = argv[++i];
    } else if (strcmp(argv[i], "--exact-c-vs-rbase") == 0) {
      exact_c_vs_rb = 1;
    }
  }
  if (fixture && run_fixture_file(fixture, dump_c, dump_rb, dump_ro) != 0) {
    return 1;
  }
  if (run_random_suite(exact_c_vs_rb) != 0) {
    return 1;
  }
  printf("ALL FFI PARITY CHECKS PASSED\n");
  return 0;
}
