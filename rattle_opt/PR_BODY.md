> **AI disclosure:** AI agents wrote this patch, its tests and this description, working under my direction.

Users of the CPU indirect solver (`libscsindir`) and KKT residual refinement (`libscsdir`, `libscsdense`) get faster transpose SpMV (`SCS(accum_by_atrans)`) on columns with at least 8 nonzeros. In the default CMake Release build (GCC 16.2.1 `-O3 -std=c99 -DNDEBUG`, AMD Ryzen 9 7900X3D), `SCS(accum_by_atrans)` runs 1.14x to 1.76x faster across 8 to 128 nonzeros per column. In the Makefile default `-O3 -march=native` build, it runs 1.49x to 2.06x faster.

## What users get

Under strict C99 (`-std=c99`), the compiler cannot reassociate `yj += Ax[p] * x[Ai[p]]`. GCC and Clang therefore emit a serial floating-point dependency chain even with `-funroll-loops` or `-march=native`. Splitting the accumulation into 4 independent accumulators hides multiply-add latency on columns with at least 8 nonzeros. Builds with `__AVX2__ && __FMA__` use two 4-wide AVX2 FMA accumulators instead.

Pinned CPU-0 medians (`taskset -c 0`, 25 rounds after warm-up, AMD Ryzen 9 7900X3D, Linux x86-64) against unmodified `master`:

**Default CMake Release (`gcc 16.2.1 -O3 -std=c99 -DNDEBUG -fno-fast-math`, `USE_LAPACK=ON`, `SFLOAT=OFF`, `DLONG=OFF`):**

| Sparse CSC workload (`m x n`, `nnz/col`) | `nnz` | Before | After | Speedup |
|---|---:|---:|---:|---:|
| `8000 x 4000`, 4 nnz/col | 16,000 | 7.07 us | 8.35 us | 0.85x |
| `8000 x 4000`, 8 nnz/col | 32,000 | 19.92 us | 14.57 us | 1.37x |
| `8000 x 4000`, 16 nnz/col | 64,000 | 26.52 us | 23.33 us | 1.14x |
| `8000 x 4000`, 32 nnz/col | 128,000 | 53.27 us | 46.10 us | 1.16x |
| `4000 x 2000`, 64 nnz/col | 128,000 | 53.66 us | 37.03 us | 1.45x |
| `2000 x 1000`, 128 nnz/col | 128,000 | 56.55 us | 32.22 us | 1.76x |

**Makefile default (`gcc 16.2.1 -O3 -march=native -fno-math-errno -std=c99`, guarded AVX2+FMA path):**
- 4 nnz/col: 8.51 us -> 8.09 us (1.05x)
- 8 nnz/col: 20.16 us -> 13.08 us (1.54x)
- 16 nnz/col: 41.02 us -> 22.68 us (1.81x)
- 32 nnz/col: 67.64 us -> 45.52 us (1.49x)
- 64 nnz/col: 53.44 us -> 32.31 us (1.65x)
- 128 nnz/col: 56.38 us -> 27.41 us (2.06x)

**Clang 23.1.5 (`clang -O3 -std=c99 -DNDEBUG -fno-fast-math`):**
- Default `-O3`: 1.40x to 1.79x faster on 8 to 128 nnz/col, and 0.79x on 4 nnz/col (6.76 us -> 8.51 us).
- With `-march=native`: 1.02x to 1.48x faster on 8 to 128 nnz/col, and 0.85x on 4 nnz/col (8.84 us -> 10.42 us).

**Who sees a regression or no change:**
- Matrices where almost every column has fewer than 8 nonzeros can slow down by 15% to 21% in portable `-O3` builds. That cost is about 0.3 ns per column from the `c2 - p >= 8` branch. GCC `-march=native` is 1.05x on 4 nnz/col.
- GPU indirect SpMV (`libscsgpuindir`) runs cuSPARSE on the device and calls `SCS(accum_by_atrans)` only for host residuals.
- MKL Pardiso and cuDSS solves using their own matrix products skip `SCS(accum_by_atrans)` during refinement.

**Cost (`gcc 16.2.1 -O3 -std=c99`):**
- Minimal linked `.text` size: 60,572 B -> 60,684 B (+112 B). `.data` and `.bss` do not change.
- Runtime helpers (`nm -u` diff): 0 new symbols.
- Stack frame (`-fstack-usage`): `_scs_accum_by_atrans` grows from 16 B to 56 B static (+40 B, or 64 B under `-march=native`).
- Maintenance: +41 net lines in `linsys/scs_matrix.c`, one `#if !defined(SFLOAT) && defined(__AVX2__) && defined(__FMA__)` guard, and no new build flags.

## What changed

- `linsys/scs_matrix.c`:
  - Include `<immintrin.h>` only under `!defined(SFLOAT) && defined(__AVX2__) && defined(__FMA__)`.
  - In `SCS(accum_by_atrans)`, use `const` local CSC pointers and block-local loop variables. This keeps `#pragma omp parallel for` private without an explicit list and stays valid under C++ builds (`CC=g++`) with no bare `restrict`.
  - When `c2 - p >= 8`, run a 4-way unrolled scalar loop, or a 2x4 `__m256d` FMA loop under AVX2+FMA. Columns shorter than 8 nonzeros and loop remainders run the existing scalar loop.
  - Callers: `linsys/cpu/indirect/private.c` (`accum_by_a` via `p->At`, `mat_vec`, `plain_solve`), `linsys/scs_matrix.c` (`kkt_residual`), and `src/scs.c` (dual residual).
- `test/problems/test_accum_by_atrans.h` and `test/run_tests.c`:
  - Add `test_accum_by_atrans` and bump `MU_TOTAL_TESTS` from 152 to 153. It checks `n == 0`, empty columns with non-zero initial `y`, exact integer values across lengths 0..17, 33, and 64, a 257x131 sparse accuracy matrix, and a 16-nnz/col sparse QP solve.

## Testing

All suites ran on Linux x86-64 (AMD Ryzen 9 7900X3D) unless noted:
- **GCC 16.2.1 CMake Release default** (`USE_LAPACK=ON`, `-Wall -Wwrite-strings -pedantic -Werror=incompatible-pointer-types`): **run**, 3/3 CTest suites passed (153 tests, 0 warnings).
- **Clang 23.1.5 CMake Release default** (`USE_LAPACK=ON`, same warning flags): **run**, 3/3 CTest suites passed (0 warnings).
- **GCC 16.2.1 `SFLOAT=ON`**: **run**, 3/3 CTest suites passed.
- **GCC 16.2.1 `DLONG=ON USE_LAPACK=OFF USE_OPENMP=ON`** (`OMP_NUM_THREADS=4`): **run**, 2/2 CTest suites passed (`direct`, `indirect`).
- **GCC 16.2.1 `-O3 -march=native -fno-math-errno`** (AVX2+FMA path): **run**, 3/3 CTest suites passed.
- **GCC 16.2.1 ASan + UBSan** (`-fsanitize=address,undefined -fno-omit-frame-pointer`): **run**, 3/3 CTest suites passed.
- **`g++` 16.2.1 `-O3 -march=native -Wall -Wwrite-strings -pedantic`**: **compiled only**, 0 errors and 0 warnings.
- **ARM64 (`zig cc -target aarch64-linux-musl -O3`, default FP contraction and `-ffp-contract=off`)**: **run (emulated via `qemu-aarch64-static`)**, correctness and contraction parity only.
- **Real ARM64 / Apple Silicon / Windows MSVC**: **not tested**.

Commands to rerun default tests:
```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build build -j
ctest --test-dir build --output-on-failure
```

**Numerical differences vs unmodified `master` and exact rational reference:**
Columns with `len >= 8` reassociate additions across 4 accumulators (and use FMA under AVX2+FMA), so last-bit outputs change there. Short columns (`len < 8`) do not change. On a 25-column fixture covering lengths 0..17, 33, and 64 compared against exact rational arithmetic (`fractions.Fraction`):
- Unmodified `master` (`GCC -O3`): max error `4.142e-14` (47 ULP).
- This patch (`GCC -O3`): max error `3.343e-14` (24 ULP). Nine of 25 columns differed from `master` (4 closer to exact, 5 farther, 0 diffs on `len < 8`). Largest diff: `6.306e-14` on the 64-entry column (`exact = 5.5094236051656269`, `master = 5.5094236051656686`, `patch = 5.5094236051656056`).
- This patch (`GCC -O3 -march=native` AVX2+FMA): max error `1.693e-14` (8 ULP). Seven of 25 columns differed from `master` (4 closer, 3 farther). Largest diff: `3.464e-14` (`patch = 5.509423605165634`).

## Proof

> **Proof scope:** the proofs cover our separate Rattle kernels, not this patch.

We proved separate scalar (`scs_accum_by_atrans_base`) and 4-way AVX2/FMA (`scs_accum_by_atrans_opt`) Rattle kernels in `rattle_opt/` on our local `rattle-opt` branch. That branch is not yet pushed to a public fork. Axiom count is 0 across `dsp_core`, `scs_base`, and `scs_opt`.
- `col_accum_opt_eq_base_q` proves over exact rationals (`Q`) that 4-way striped accumulation with pairwise reduction and tail equals the sequential column dot product for every length.
- `dot4_fma64_near` proves a binary64 forward-error bound (`10 * ulp * s * t`) for 4-term fused dot chunks using `dsp_core`'s `Near`/`Estimate` framework.
- Checked locally with `bazel test @rattle_dsp_proofs//dsp_core:dsp_core_test //base/... //opt/...`.
