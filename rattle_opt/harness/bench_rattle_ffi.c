/* Pinned CPU-0 multi-arm benchmark for SCS(accum_by_atrans).
 *
 * Benchmarks C (`SCS(accum_by_atrans)`), `rattle-base`, and `rattle-opt`
 * on deterministic sparse CSC workloads representative of SCS indirect PCG
 * and direct KKT residual refinement.
 */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "scs_matrix.h"
#ifdef WITH_RATTLE
#include "scs_rattle.h"
#endif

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

static double now_ns(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (double)ts.tv_sec * 1e9 + (double)ts.tv_nsec;
}

static int cmp_double(const void *a, const void *b) {
  double da = *(const double *)a, db = *(const double *)b;
  return (da > db) - (da < db);
}

typedef struct {
  const char *name;
  size_t m;
  size_t n;
  size_t nnz_per_col;
  int inner_reps;
} Workload;

static const Workload WORKLOADS[] = {
    {"sparse_col4_n4000",   8000, 4000,   4, 80},
    {"sparse_col8_n4000",   8000, 4000,   8, 40},
    {"sparse_col16_n4000",  8000, 4000,  16, 20},
    {"sparse_col32_n4000",  8000, 4000,  32, 10},
    {"sparse_col64_n2000",  4000, 2000,  64, 10},
    {"sparse_col128_n1000", 2000, 1000, 128, 10},
};

static double bench_arm(int arm, const ScsMatrix *A, const uint32_t *ap_u32,
                        const uint32_t *ai_u32, const double *ax,
                        const double *x, double *y, int rounds, int inner_reps,
                        double *checksum_out) {
  double *samples = (double *)malloc((size_t)rounds * sizeof(double));
  size_t n = (size_t)A->n, m = (size_t)A->m, nnz = (size_t)A->p[A->n];
  /* Warmup */
  for (int w = 0; w < 3; ++w) {
    memset(y, 0, n * sizeof(double));
    for (int r = 0; r < inner_reps; ++r) {
      if (arm == 0) {
        SCS(accum_by_atrans)(A, x, y);
#ifdef WITH_RATTLE
      } else if (arm == 1) {
        scs_rattle_accum_by_atrans_base(n, m, nnz, ap_u32, n + 1, ai_u32, nnz,
                                        ax, nnz, x, m, y, n);
      } else if (arm == 2) {
        scs_rattle_accum_by_atrans_opt(n, m, nnz, ap_u32, n + 1, ai_u32, nnz,
                                       ax, nnz, x, m, y, n);
#endif
      }
    }
  }
  double chk = 0.0;
  for (int rd = 0; rd < rounds; ++rd) {
    memset(y, 0, n * sizeof(double));
    double t0 = now_ns();
    for (int r = 0; r < inner_reps; ++r) {
      if (arm == 0) {
        SCS(accum_by_atrans)(A, x, y);
#ifdef WITH_RATTLE
      } else if (arm == 1) {
        scs_rattle_accum_by_atrans_base(n, m, nnz, ap_u32, n + 1, ai_u32, nnz,
                                        ax, nnz, x, m, y, n);
      } else if (arm == 2) {
        scs_rattle_accum_by_atrans_opt(n, m, nnz, ap_u32, n + 1, ai_u32, nnz,
                                       ax, nnz, x, m, y, n);
#endif
      }
    }
    double t1 = now_ns();
    samples[rd] = (t1 - t0) / (double)inner_reps / 1000.0; /* us per call */
    chk += y[rd % n];
  }
  qsort(samples, (size_t)rounds, sizeof(double), cmp_double);
  double median_us = samples[rounds / 2];
  *checksum_out = chk;
  free(samples);
  return median_us;
}

int main(int argc, char **argv) {
  const char *label = "c";
  int rounds = 25;
  int run_rattle = 0;
  for (int i = 1; i < argc; ++i) {
    if (strcmp(argv[i], "--label") == 0 && i + 1 < argc) {
      label = argv[++i];
    } else if (strcmp(argv[i], "--rounds") == 0 && i + 1 < argc) {
      rounds = atoi(argv[++i]);
    } else if (strcmp(argv[i], "--with-rattle") == 0) {
      run_rattle = 1;
    }
  }

  for (size_t w = 0; w < sizeof(WORKLOADS) / sizeof(WORKLOADS[0]); ++w) {
    const Workload *wl = &WORKLOADS[w];
    size_t n = wl->n, m = wl->m, nnz = n * wl->nnz_per_col;
    uint64_t st = 0x5C5B34C400000000ULL + (uint64_t)w * 0x10001ULL;
    uint32_t *ap_u32 = (uint32_t *)malloc((n + 1) * sizeof(uint32_t));
    uint32_t *ai_u32 = (uint32_t *)malloc(nnz * sizeof(uint32_t));
    scs_int *ap = (scs_int *)malloc((n + 1) * sizeof(scs_int));
    scs_int *ai = (scs_int *)malloc(nnz * sizeof(scs_int));
    double *ax = (double *)malloc(nnz * sizeof(double));
    double *x = (double *)malloc(m * sizeof(double));
    double *y = (double *)malloc(n * sizeof(double));

    for (size_t j = 0; j <= n; ++j) {
      ap_u32[j] = (uint32_t)(j * wl->nnz_per_col);
      ap[j] = (scs_int)ap_u32[j];
    }
    for (size_t j = 0; j < n; ++j) {
      /* Sorted-ish locality-realistic row indices spanning m */
      size_t stride = m / wl->nnz_per_col;
      if (stride == 0) stride = 1;
      for (size_t k = 0; k < wl->nnz_per_col; ++k) {
        size_t p = j * wl->nnz_per_col + k;
        size_t row = (k * stride + (size_t)(splitmix64(&st) % stride)) % m;
        ai_u32[p] = (uint32_t)row;
        ai[p] = (scs_int)row;
        ax[p] = next_f64(&st, -2.0, 2.0);
      }
    }
    for (size_t i = 0; i < m; ++i) x[i] = next_f64(&st, -2.0, 2.0);

    ScsMatrix A = {ax, ai, ap, (scs_int)m, (scs_int)n};
    double chk = 0.0;
    double us_c = bench_arm(0, &A, ap_u32, ai_u32, ax, x, y, rounds,
                            wl->inner_reps, &chk);
    printf("%s,%s,%zu,%zu,%zu,%.3f,%.6e\n", label, wl->name, m, n, nnz, us_c,
           chk);
#ifdef WITH_RATTLE
    if (run_rattle) {
      double us_rb = bench_arm(1, &A, ap_u32, ai_u32, ax, x, y, rounds,
                               wl->inner_reps, &chk);
      printf("rattle-base,%s,%zu,%zu,%zu,%.3f,%.6e\n", wl->name, m, n, nnz,
             us_rb, chk);
      double us_ro = bench_arm(2, &A, ap_u32, ai_u32, ax, x, y, rounds,
                               wl->inner_reps, &chk);
      printf("rattle-opt,%s,%zu,%zu,%zu,%.3f,%.6e\n", wl->name, m, n, nnz,
             us_ro, chk);
    }
#endif
    free(ap_u32);
    free(ai_u32);
    free(ap);
    free(ai);
    free(ax);
    free(x);
    free(y);
  }
  return 0;
}
