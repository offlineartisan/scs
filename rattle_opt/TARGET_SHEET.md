# Target Sheet — `cvxgrp/scs` (`SCS(accum_by_atrans)`)

## 1. Repository & Upstream Policy

- **Upstream URL:** `https://github.com/cvxgrp/scs`
- **Fork URL:** `https://github.com/offlineartisan/scs`
- **Base / integration branch:** `master` (`upstream/master` pinned at `ac5bf679ccb81535441a56891cf2829945862007`, 2026-12-24)
- **Root license:** MIT (`LICENSE.txt`, Copyright (c) 2012 Brendan O'Donoghue)
- **Touched target file license:** `linsys/scs_matrix.c` and `linsys/scs_matrix.h` (MIT, repo root license; no separate copyleft headers; no optional GPL/LGPL build flags). `rattle-opt` has no copyleft restriction.
- **AI policy:** None stated in `README.md`, `CONTRIBUTING.md`, or `.github/`. Standard rattlecage AI disclosure applies to any PR draft.
- **Issue-first rule:** None (`CONTRIBUTING.md` describes standard fork -> feature branch from `master` -> test -> PR against `master`).
- **Language standard & warning gates:**
  - `CMakeLists.txt`: strict C99 (`CMAKE_C_STANDARD 99`, `CMAKE_C_STANDARD_REQUIRED ON`, `CMAKE_C_EXTENSIONS OFF`, `_POSIX_C_SOURCE=200809L` on Linux/SunOS).
  - `scs.mk` / `CONTRIBUTING.md`: `-Wall -Wwrite-strings -pedantic -funroll-loops -Wstrict-prototypes -Werror=incompatible-pointer-types` (`OPT ?= -O3 -march=native -fno-math-errno`).
  - `.github/workflows/buildpp.yml`: CI also compiles the entire C codebase using `CC=g++` and `CC=clang++` — therefore **bare C99 `restrict` MUST NOT be used** unguarded, and all C++ compatibility rules must hold.
- **Coding conventions (from `linsys/scs_matrix.c` & `CONTRIBUTING.md`):**
  - Internal symbols use `SCS(name)` (`_scs_name`); public API uses `scs_` prefix.
  - Types: `scs_float` (`double` default, `float` when `SFLOAT`), `scs_int` (`int` default, `long long` when `DLONG`).
  - 2-space indentation, K&R braces, C99 block-local declarations (`scs_int`, `scs_float`).
  - Unit tests live in `test/problems/*.h`, wired into `test/run_tests.c` with `MU_TOTAL_TESTS` incremented to match `mu_run_test(...)` count.
- **Work in flight (`gh pr list --repo cvxgrp/scs --state open`):**
  - **0 open PRs** as of 2026-12-25.
  - Recent merged PRs touching `linsys/scs_matrix.c`: `#573` (`0e41302`, CSC validation/canonicalization & indirect CG hardening), `#569` (`9d93464`, zero-nnz read & CMake fixes), `#544` (`4e8169a`, shared linear-solve refinement calling `SCS(accum_by_atrans)` in `kkt_residual`). None conflict with optimizing `SCS(accum_by_atrans)`.

## 2. Intended Execution Environments & Build Matrix

| Target / Preset | Hot-Path Backend | Compiler / Arch | Default FP Contraction | Stack Constraints | Verification Method |
|---|---|---|---|---|---|
| CMake Release default (`USE_LAPACK=ON`, `SFLOAT=OFF`, `DLONG=OFF`) | `linsys/scs_matrix.c` (`SCS(accum_by_atrans)`) | GCC 16.2.1 / Clang 23.1.5 x86-64 (`-O3 -std=c99`) | OFF (`-std=c99` disables FP contraction in GCC/Clang) | Standard OS stack (8 MB); target frame <= 64 B | **run** (native x86-64 Linux) |
| Makefile default (`OPT="-O3 -march=native -fno-math-errno"`) | `linsys/scs_matrix.c` (`__AVX2__ && __FMA__` path on AVX2 CPUs) | GCC 16.2.1 / Clang 23.1.5 x86-64 | Explicit `_mm256_fmadd_pd` in AVX2+FMA path; OFF in scalar tail | Standard OS stack | **run** (native x86-64 Linux) |
| C++ build (`CC=g++`, `buildpp.yml`) | `linsys/scs_matrix.c` | `g++` 16.2.1 x86-64 | Same as C | Standard OS stack | **run** (native x86-64 Linux) |
| `USE_LAPACK=OFF` / `SFLOAT=ON` / `DLONG=ON` / `USE_OPENMP=ON` | `linsys/scs_matrix.c` (portable 4-way scalar path for `SFLOAT` or non-AVX2; OpenMP parallel outer loop) | GCC 16.2.1 / Clang 23.1.5 x86-64 | OFF (`-std=c99`) | OpenMP worker stacks (keep frame tiny) | **run** (native x86-64 Linux) |
| ARM64 Linux / macOS (`aarch64`) | `linsys/scs_matrix.c` (portable 4-way scalar path) | `zig cc -target aarch64-linux-musl -O3` | ON by default on Clang arm64; also checked with `-ffp-contract=off` | Standard OS stack | **run (emulated)** via `qemu-aarch64-static` (correctness & FP-contraction only; no ARM speed claims; real ARM hardware **not tested**) |
| Windows MSVC / MinGW | `linsys/scs_matrix.c` | MSVC / MinGW x86-64 | Platform default | Standard OS stack | **not tested** (guarded standard C99 + `<immintrin.h>`) |

## 3. Configuration Options

| Option | Default | Effect on Output | Effect on Speed / Memory | Upstream Tests That Build It |
|---|---|---|---|---|
| `USE_LAPACK` | `ON` (CMake & `scs.mk`) | Enables SDP / dense solver (`scsdense`) & BLAS for `src/linalg.c`; does **not** bypass `SCS(accum_by_atrans)` | Uses BLAS/LAPACK for dense ops | `build.yml` (`0` and `1`), `cmake.yml` (`ON`) |
| `SFLOAT` | `OFF` (`double`) | Switches `scs_float` to IEEE-754 `float` (32-bit); bypasses double-only AVX2 path, uses portable 4-way unroll | Halves memory footprint | `build.yml` (`SFLOAT=1 USE_LAPACK=0/1`) |
| `DLONG` | `OFF` (`int`) | Switches `scs_int` to 64-bit `long long` | Doubles index memory | `build.yml` (`DLONG=0/1`) |
| `USE_OPENMP` | `OFF` | Parallelizes outer `for (j = 0; j < n; j++)` loop in `SCS(accum_by_atrans)` | Multi-threaded SpMV | `build_openmp.yml`, `cmake_openmp.yml` |
| `USE_SPECTRAL_CONES` | `OFF` | Enables spectral cone tests (requires `USE_LAPACK=ON`) | Additional cone code | `build_spectral.yml` |
| `NO_PRINTING` / `NO_READ_WRITE` | `OFF` | Disables printing / file I/O | Smaller binary | `build.yml` |

**Default configuration (headline benchmark & first test target):** CMake Release (`CMAKE_BUILD_TYPE=Release`, `USE_LAPACK=ON`, `SFLOAT=OFF`, `DLONG=OFF`, `USE_OPENMP=OFF`), GCC 16.2.1 `-O3 -std=c99 -DNDEBUG`. Also benchmarked under Makefile default (`-O3 -march=native -fno-math-errno`) and Clang 23.1.5.

## 4. Shipped-Build Impact Truth Table

| Target / Solver Library | Executes `SCS(accum_by_atrans)`? | Call Sites |
|---|---|---|
| `libscsindir` (CPU sparse indirect PCG) | **YES — hot inner loop (2x per PCG iteration)** | `linsys/cpu/indirect/private.c:90` (`accum_by_a` calls `accum_by_atrans(p->At, ...)`), `:120` (`mat_vec`), `:490` (`plain_solve`), `linsys/scs_matrix.c:349` (`kkt_residual`), `src/scs.c:650` |
| `libscsdir` (CPU sparse direct QDLDL) | **YES — every residual & iterative refinement step** | `linsys/scs_matrix.c:349` (`kkt_residual` during warm-start / refinement), `src/scs.c:650` (dual residual) |
| `libscsdense` (CPU dense direct) | **YES — residual checks** | `linsys/scs_matrix.c:349`, `src/scs.c:650` |
| `libscsmkl` / `libscscudss` / `libscsaccel` | **YES — residual checks** (unless MKL/cuDSS own-products override refinement) | `src/scs.c:650`, `linsys/scs_matrix.c:349` |
| `libscsgpuindir` (CUDA GPU indirect) | **Partial** (GPU SpMV uses cuSPARSE `accum_by_atrans_gpu`; host residual calls `SCS(accum_by_atrans)`) | `src/scs.c:650` |

Note: `src/linalg.c` is bypassed when `USE_LAPACK=ON` (the default), so we intentionally do **not** target `src/linalg.c`. `SCS(accum_by_atrans)` is always executed regardless of `USE_LAPACK`.

## 5. Numerical & Cross-Backend API Contract

- **Regime C (Non-exact FP reassociation & FMA fusion):**
  - Computing `y[j] += sum_{p=c1}^{c2-1} Ax[p] * x[Ai[p]]` with 4 independent accumulators (or 2x4 AVX2 FMA lanes) followed by pairwise reduction `(s0 + s1) + (s2 + s3)` reassociates floating-point additions for columns with `len >= 8` (and uses single-rounding FMA when compiled with `__AVX2__ && __FMA__`).
  - For columns with `len < 8`, the native C backport executes the exact unmodified scalar loop (`0 ULP` identical to upstream).
  - **Proved algebraic equivalence (`rattle_opt/opt/`):** `col_accum_opt_eq_base_q` proves over exact rationals (`ℚ`), using `@rattle_dsp_proofs//dsp_core`'s `dot_4way_eq_seq_q`, that 4-way striped accumulation + pairwise reduction + tail equals the sequential dot product `dot_seq_q` for every column length `len : ℕ`.
  - **Proved finite forward-error bound (`rattle_opt/opt/`):** `dot4_fma64_near` (via `dsp_core::Lemmas.{Near,Estimate}`) proves `Near (4*s*t) (10 * ulp binary64 * s * t)` for fused 4-term binary64 dot chunks, and `dsp_core::fir_mac_fma64_near` bounds each FMA step.
- **Two References:**
  1. **Previous implementation (compatibility):** Unmodified upstream `SCS(accum_by_atrans)` at `ac5bf679ccb81535441a56891cf2829945862007`.
  2. **Independent reference (accuracy):** Exact rational arithmetic via Python `fractions.Fraction` (`rattle_opt/harness/oracle_ref.py`), completely independent of SCS and Rattle.
- **API contract:** `void SCS(accum_by_atrans)(const ScsMatrix *A, const scs_float *x, scs_float *y)`. Must support `n == 0`, empty columns (`Ap[j] == Ap[j+1]`), non-zero initial `y[j]`, arbitrary `scs_int` (`int`/`long long`) and `scs_float` (`double`/`float`).

## 6. Stack Frame Budget

- Baseline `gcc -O3 -std=c99 -fstack-usage` on `linsys/scs_matrix.c`:
  - `_scs_accum_by_atrans`: **16 bytes static**
  - Largest frame in `linsys/scs_matrix.c`: `_scs_normalize_a_p` (160 bytes dynamic, bounded)
- **Thresholds:** Warn if delta `> 8 KB`, hard fail if delta `> 32 KB`. Target for `_scs_accum_by_atrans`: `<= 128 bytes static` (zero stack buffers).

## 7. Role of Rattle on Each Target

- **x86-64 Linux (`rattle_opt/` on branch `rattle-opt`):** Proved `#![total]`, `proved = True`, 0-axiom Rattle crates (`scs_base`, `scs_opt`, `scs_bridge`) + `libscs_rattle.so` direct C FFI oracle and reference ceiling.
- **Native upstream PR (`perf/accum-by-atrans-unroll`):** Clean, zero-Rattle C99 implementation in `linsys/scs_matrix.c` + regression tests in `test/`. Rattle proofs cover only the Rattle kernels in `rattle_opt/`, never the C patch.
