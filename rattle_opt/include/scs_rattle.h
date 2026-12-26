/*------------------------------------------------------------------------------
 * scs_rattle.h : C ABI header for proved Rattle SCS CSC transpose-SpMV kernels
 *
 * Links against `libscs_rattle.so` built from `rattle_opt/` on x86-64 Linux.
 * Every slice parameter in Rattle (`&[u32]`, `&[f64]`, `&mut [f64]`) crosses
 * the C ABI as an explicit `(pointer, element_count)` pair.
 *
 * Preconditions (enforced by Rattle's `requires` contracts on callers):
 *   - All pointers are non-NULL and valid for at least `*_len` elements.
 *   - `y_ptr` does not alias `ax_ptr` or `x_ptr`.
 *   - `ap_len == n + 1`, `ai_len == nnz`, `ax_len == nnz`, `x_len == m`, `y_len == n`.
 *   - `ap[0..n]` is non-decreasing with `ap[n] <= nnz`, and every `ai[p] < m`.
 *----------------------------------------------------------------------------*/
#ifndef SCS_RATTLE_H
#define SCS_RATTLE_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * Verified scalar CSC transpose-SpMV: `y += A^T * x` (exact IEEE-754 order of
 * unmodified upstream `SCS(accum_by_atrans)`).
 */
void scs_rattle_accum_by_atrans_base(
    size_t n,
    size_t m,
    size_t nnz,
    const uint32_t *ap_ptr,
    size_t ap_len,
    const uint32_t *ai_ptr,
    size_t ai_len,
    const double *ax_ptr,
    size_t ax_len,
    const double *x_ptr,
    size_t x_len,
    double *y_ptr,
    size_t y_len);

/**
 * Verified 4-way AVX2/FMA CSC transpose-SpMV: `y += A^T * x` (Regime C:
 * proved rational equivalence to scalar baseline via `dot_4way_eq_seq_q`
 * plus `Near`/`Estimate` binary64 forward-error bounds).
 */
void scs_rattle_accum_by_atrans_opt(
    size_t n,
    size_t m,
    size_t nnz,
    const uint32_t *ap_ptr,
    size_t ap_len,
    const uint32_t *ai_ptr,
    size_t ai_len,
    const double *ax_ptr,
    size_t ax_len,
    const double *x_ptr,
    size_t x_len,
    double *y_ptr,
    size_t y_len);

#ifdef __cplusplus
}
#endif

#endif /* SCS_RATTLE_H */
