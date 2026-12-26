#!/usr/bin/env bash
# End-to-end verification gate for cvxgrp/scs rattle-opt & perf/accum-by-atrans-unroll.
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
RATTLE_OPT="$REPO_ROOT/rattle_opt"
DISK_CACHE="${RATTLE_BAZEL_DISK_CACHE:-$HOME/.cache/rattle-bazel-disk-cache}"
WORK="$HOME/scratch/scs-check-run"
mkdir -p "$WORK"
cleanup() {
  rm -rf "$WORK"
  (cd "$RATTLE_OPT" && bazel shutdown >/dev/null 2>&1 || true)
}
trap cleanup EXIT

echo "=== [1/6] Bazel Rattle proofs & libscs_rattle.so ==="
(
  cd "$RATTLE_OPT"
  bazel test --override_module=rattle="${RATTLE_DSP:-$HOME/rattle}/rattle" --override_module=rattle_dsp_proofs="${RATTLE_DSP:-$HOME/rattle}/proofs" --disk_cache="$DISK_CACHE" \
    @rattle_dsp_proofs//dsp_core:dsp_core_test //base/... //opt/...
  bazel build --override_module=rattle="${RATTLE_DSP:-$HOME/rattle}/rattle" --override_module=rattle_dsp_proofs="${RATTLE_DSP:-$HOME/rattle}/proofs" --disk_cache="$DISK_CACHE" //:scs_bridge //:libscs_rattle.so
  mkdir -p build
  cp -f bazel-bin/libscs_rattle.so build/libscs_rattle.so
)

echo "=== [2/6] Zero-axiom & zero-duplicate audit ==="
if grep -rnE '^\s*axiom\b|\bunproved\b|proved\s*=\s*False' \
  "$RATTLE_OPT" ${RATTLE_DSP:-$HOME/rattle}/proofs/dsp_core \
  --include='*.antt' --include='*.rt' --include='BUILD.bazel'; then
  echo "ERROR: axiom or proved=False found!"
  exit 1
fi
echo "0 axioms confirmed."

DUP_OUT=$(python3 ${RATTLE_DSP:-$HOME/rattle}/docs/dsp/tools/dup_scan.py --min 2 --extra "$RATTLE_OPT")
echo "$DUP_OUT"
if echo "$DUP_OUT" | grep -qE '^[[:space:]]*[2-9][[:space:]]'; then
  echo "ERROR: duplicate definitions found!"
  exit 1
fi
echo "0 duplicates confirmed."

echo "=== [3/6] Direct C FFI parity & exact-rational accuracy check ==="
cd "$REPO_ROOT"
git show upstream/master:linsys/scs_matrix.c > "$WORK/scs_matrix_upstream.c"
git show perf/accum-by-atrans-unroll:linsys/scs_matrix.c > "$WORK/scs_matrix_backport.c"
COMMON_SRCS="$REPO_ROOT/src/linalg.c $REPO_ROOT/src/cones.c $REPO_ROOT/src/exp_cone.c $REPO_ROOT/src/util.c"
INC_FLAGS="-I$REPO_ROOT/include -I$REPO_ROOT/linsys -I$RATTLE_OPT/include"
DEFS="-D_POSIX_C_SOURCE=200809L -DCTRLC"

python3 "$RATTLE_OPT/harness/oracle_ref.py" --dump-fixture "$WORK/fixture.bin"
gcc -O3 -std=c99 -fno-fast-math -ffp-contract=off $DEFS $INC_FLAGS \
  "$RATTLE_OPT/harness/test_rattle_ffi.c" "$WORK/scs_matrix_upstream.c" $COMMON_SRCS \
  -L"$RATTLE_OPT/build" -Wl,-rpath,"$RATTLE_OPT/build" -lscs_rattle -lm -o "$WORK/ffi_up"
gcc -O3 -std=c99 -fno-fast-math -ffp-contract=off $DEFS $INC_FLAGS \
  "$RATTLE_OPT/harness/test_rattle_ffi.c" "$WORK/scs_matrix_backport.c" $COMMON_SRCS \
  -L"$RATTLE_OPT/build" -Wl,-rpath,"$RATTLE_OPT/build" -lscs_rattle -lm -o "$WORK/ffi_bp"

"$WORK/ffi_up" --fixture "$WORK/fixture.bin" \
  --dump-c "$WORK/y_up.bin" --dump-rbase "$WORK/y_rb.bin" --dump-ropt "$WORK/y_ro.bin" --exact-c-vs-rbase
"$WORK/ffi_bp" --fixture "$WORK/fixture.bin" --dump-c "$WORK/y_bp.bin"
python3 "$RATTLE_OPT/harness/oracle_ref.py" \
  --baseline "$WORK/y_up.bin" \
  --check rattle-base:"$WORK/y_rb.bin" \
  --check rattle-opt:"$WORK/y_ro.bin" \
  --check native-backport:"$WORK/y_bp.bin"

echo "=== [4/6] Stack frame audit (gcc -O3 -fstack-usage) ==="
gcc -O3 -std=c99 $DEFS -I"$REPO_ROOT/include" -I"$REPO_ROOT/linsys" \
  -fstack-usage -c "$WORK/scs_matrix_upstream.c" -o "$WORK/up.o"
gcc -O3 -std=c99 $DEFS -I"$REPO_ROOT/include" -I"$REPO_ROOT/linsys" \
  -fstack-usage -c "$WORK/scs_matrix_backport.c" -o "$WORK/bp.o"
PRE_STACK=$(awk '/_scs_accum_by_atrans/{print $2}' "$WORK/up.su")
CAND_STACK=$(awk '/_scs_accum_by_atrans/{print $2}' "$WORK/bp.su")
echo "_scs_accum_by_atrans stack: pre=${PRE_STACK}B -> cand=${CAND_STACK}B"
if [ "$((CAND_STACK - PRE_STACK))" -gt 8192 ]; then
  echo "ERROR: stack frame growth exceeded 8 KB budget"
  exit 1
fi

echo "=== [5/6] Cross-arch ARM64 parity (zig cc + qemu-aarch64-static) ==="
cat <<'EOF' > "$WORK/qemu_check.c"
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "scs_matrix.h"
int main(int argc, char **argv) {
  FILE *f = fopen(argv[1], "rb");
  uint32_t hdr[3];
  if (fread(hdr, 4, 3, f) != 3) return 1;
  size_t n = hdr[0], m = hdr[1], nnz = hdr[2];
  uint32_t *ap_u = malloc((n + 1) * 4), *ai_u = malloc((nnz ? nnz : 1) * 4);
  scs_int *ap = malloc((n + 1) * sizeof(scs_int)), *ai = malloc((nnz ? nnz : 1) * sizeof(scs_int));
  double *ax = malloc((nnz ? nnz : 1) * 8), *x = malloc(m * 8), *y = malloc(n * 8), *ye = malloc(n * 8);
  if (fread(ap_u, 4, n + 1, f) != n + 1 || fread(ai_u, 4, nnz, f) != nnz ||
      fread(ax, 8, nnz, f) != nnz || fread(x, 8, m, f) != m ||
      fread(y, 8, n, f) != n || fread(ye, 8, n, f) != n) return 1;
  fclose(f);
  for (size_t i = 0; i <= n; i++) ap[i] = (scs_int)ap_u[i];
  for (size_t i = 0; i < nnz; i++) ai[i] = (scs_int)ai_u[i];
  ScsMatrix A = {ax, ai, ap, (scs_int)m, (scs_int)n};
  SCS(accum_by_atrans)(&A, x, y);
  double max_err = 0.0;
  for (size_t j = 0; j < n; j++) {
    double e = fabs(y[j] - ye[j]);
    if (e > max_err) max_err = e;
  }
  printf("qemu-aarch64 %s max_err_vs_exact=%.3e\n", argv[2], max_err);
  return max_err > 1e-11 ? 1 : 0;
}
EOF
for EXTRA in "" "-ffp-contract=off"; do
  TAG="${EXTRA:-default}"
  zig cc -target aarch64-linux-musl -O3 -std=c99 -fno-fast-math $EXTRA \
    $DEFS -I"$REPO_ROOT/include" -I"$REPO_ROOT/linsys" \
    "$WORK/qemu_check.c" "$WORK/scs_matrix_backport.c" $COMMON_SRCS -lm -o "$WORK/q_arm64"
  qemu-aarch64-static "$WORK/q_arm64" "$WORK/fixture.bin" "$TAG"
done

echo "=== [6/6] Topic branch leakage & C++ compile check ==="
if git ls-tree -r --name-only perf/accum-by-atrans-unroll | grep -E "rattle_opt|\.rt$|\.antt$|BUILD\.bazel|MODULE\.bazel"; then
  echo "ERROR: Rattle leakage found on perf/accum-by-atrans-unroll!"
  exit 1
fi
g++ -O3 -march=native -Wall -Wwrite-strings -pedantic $DEFS \
  -I"$REPO_ROOT/include" -I"$REPO_ROOT/linsys" -c "$WORK/scs_matrix_backport.c" -o "$WORK/bp_gpp.o"
echo "ALL CHECKS PASSED (exit 0)"
