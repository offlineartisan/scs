#!/usr/bin/env bash
# Pinned CPU-0 multi-arm benchmark for SCS(accum_by_atrans).
# Compares: upstream-shipped vs native-backport vs rattle-base vs rattle-opt
# across GCC default (-O3, CMake Release), GCC -O3 -march=native (Makefile default),
# and Clang default (-O3).
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
RATTLE_OPT="$REPO_ROOT/rattle_opt"
DISK_CACHE="${RATTLE_BAZEL_DISK_CACHE:-$HOME/.cache/rattle-bazel-disk-cache}"
ROUNDS="${ROUNDS:-25}"
WORK="${SCS_BENCH_WORK:-$HOME/scratch/scs-bench-run}"
mkdir -p "$WORK"
cleanup() { rm -rf "$WORK"; }
trap cleanup EXIT

cd "$REPO_ROOT"

# Ensure libscs_rattle.so is available
RATTLE_SO="$RATTLE_OPT/build/libscs_rattle.so"
if [ ! -f "$RATTLE_SO" ]; then
  if [ -f "$HOME/scratch/scs-rattlecage/rattle-lib/libscs_rattle.so" ]; then
    mkdir -p "$RATTLE_OPT/build"
    cp -f "$HOME/scratch/scs-rattlecage/rattle-lib/libscs_rattle.so" "$RATTLE_SO"
  else
    (cd "$RATTLE_OPT" && bazel build --disk_cache="$DISK_CACHE" //:scs_bridge //:libscs_rattle.so)
    mkdir -p "$RATTLE_OPT/build"
    cp -f "$RATTLE_OPT/bazel-bin/libscs_rattle.so" "$RATTLE_SO"
  fi
fi

# Extract unmodified upstream and native-backport scs_matrix.c
git show upstream/master:linsys/scs_matrix.c > "$WORK/scs_matrix_upstream.c"
git show perf/accum-by-atrans-unroll:linsys/scs_matrix.c > "$WORK/scs_matrix_backport.c"

# Minimal SCS sources needed to link scs_matrix.c standalone (no BLAS needed for accum_by_atrans)
COMMON_SRCS="$REPO_ROOT/src/linalg.c $REPO_ROOT/src/cones.c $REPO_ROOT/src/exp_cone.c $REPO_ROOT/src/util.c"
INC_FLAGS="-I$REPO_ROOT/include -I$REPO_ROOT/linsys -I$RATTLE_OPT/include"
DEFS="-D_POSIX_C_SOURCE=200809L -DCTRLC"

echo "=== Host & Toolchain ==="
lscpu | grep -E "Model name:" | head -n 1 || true
gcc --version | head -n 1
clang --version | head -n 1
echo "Rounds: $ROUNDS (pinned CPU-0 via taskset -c 0)"
echo ""

run_config() {
  local cfg_name="$1"
  local cc="$2"
  local cflags="$3"
  local with_rattle="$4"

  echo "========================================================================"
  echo "Config: $cfg_name  ($cc $cflags)"
  echo "========================================================================"

  local rflags=""
  local rarg=""
  if [ "$with_rattle" = "1" ]; then
    rflags="-DWITH_RATTLE -L$RATTLE_OPT/build -Wl,-rpath,$RATTLE_OPT/build -lscs_rattle"
    rarg="--with-rattle"
  fi

  $cc $cflags $DEFS $INC_FLAGS \
    "$RATTLE_OPT/harness/bench_rattle_ffi.c" "$WORK/scs_matrix_upstream.c" $COMMON_SRCS \
    $rflags -lm -o "$WORK/bench_up"
  $cc $cflags $DEFS $INC_FLAGS \
    "$RATTLE_OPT/harness/bench_rattle_ffi.c" "$WORK/scs_matrix_backport.c" $COMMON_SRCS \
    -lm -o "$WORK/bench_bp"

  taskset -c 0 "$WORK/bench_up" --label upstream-shipped --rounds "$ROUNDS" $rarg > "$WORK/res.csv"
  taskset -c 0 "$WORK/bench_bp" --label native-backport --rounds "$ROUNDS" >> "$WORK/res.csv"

  python3 - "$WORK/res.csv" <<'PY'
import csv, sys
rows = {}
order = []
for arm, wl, m, n, nnz, us, chk in csv.reader(open(sys.argv[1])):
    if wl not in rows:
        rows[wl] = {}
        order.append((wl, int(m), int(n), int(nnz)))
    rows[wl][arm] = float(us)
has_rattle = any("rattle-opt" in rows[wl] for wl, *_ in order)
if has_rattle:
    print(f"{'Workload':<22} {'nnz':>7} {'upstream':>9} {'backport':>9} {'speedup':>8} {'r-base':>9} {'r-opt':>9} {'r-opt/up':>8}")
    print("-" * 88)
else:
    print(f"{'Workload':<22} {'nnz':>7} {'upstream':>9} {'backport':>9} {'speedup':>8}")
    print("-" * 60)
for wl, m, n, nnz in order:
    r = rows[wl]
    up = r["upstream-shipped"]
    bp = r["native-backport"]
    sp = up / bp
    if has_rattle:
        rb = r["rattle-base"]
        ro = r["rattle-opt"]
        print(f"{wl:<22} {nnz:>7} {up:>7.2f}us {bp:>7.2f}us {sp:>7.2f}x {rb:>7.2f}us {ro:>7.2f}us {up/ro:>7.2f}x")
    else:
        print(f"{wl:<22} {nnz:>7} {up:>7.2f}us {bp:>7.2f}us {sp:>7.2f}x")
PY
  echo ""
}

run_config "GCC 16.2.1 default (CMake Release)" "gcc" "-O3 -std=c99 -DNDEBUG -fno-fast-math" "1"
run_config "GCC 16.2.1 -march=native (Makefile default, AVX2+FMA)" "gcc" "-O3 -march=native -fno-math-errno -std=c99 -DNDEBUG -fno-fast-math" "0"
run_config "Clang 23.1.5 default (CMake Release)" "clang" "-O3 -std=c99 -DNDEBUG -fno-fast-math" "0"
run_config "Clang 23.1.5 -march=native (AVX2+FMA)" "clang" "-O3 -march=native -fno-math-errno -std=c99 -DNDEBUG -fno-fast-math" "0"

echo "=== Two-Reference Accuracy & Compatibility Check (oracle_ref.py) ==="
python3 "$RATTLE_OPT/harness/oracle_ref.py" --dump-fixture "$WORK/fixture.bin"
gcc -O3 -std=c99 -fno-fast-math -ffp-contract=off $DEFS $INC_FLAGS \
  "$RATTLE_OPT/harness/test_rattle_ffi.c" "$WORK/scs_matrix_upstream.c" $COMMON_SRCS \
  -L"$RATTLE_OPT/build" -Wl,-rpath,"$RATTLE_OPT/build" -lscs_rattle -lm -o "$WORK/ffi_up"
gcc -O3 -std=c99 -fno-fast-math -ffp-contract=off $DEFS $INC_FLAGS \
  "$RATTLE_OPT/harness/test_rattle_ffi.c" "$WORK/scs_matrix_backport.c" $COMMON_SRCS \
  -L"$RATTLE_OPT/build" -Wl,-rpath,"$RATTLE_OPT/build" -lscs_rattle -lm -o "$WORK/ffi_bp_o3"
gcc -O3 -march=native -std=c99 -fno-fast-math $DEFS $INC_FLAGS \
  "$RATTLE_OPT/harness/test_rattle_ffi.c" "$WORK/scs_matrix_backport.c" $COMMON_SRCS \
  -L"$RATTLE_OPT/build" -Wl,-rpath,"$RATTLE_OPT/build" -lscs_rattle -lm -o "$WORK/ffi_bp_avx2"

"$WORK/ffi_up" --fixture "$WORK/fixture.bin" \
  --dump-c "$WORK/y_up.bin" --dump-rbase "$WORK/y_rb.bin" --dump-ropt "$WORK/y_ro.bin" --exact-c-vs-rbase
"$WORK/ffi_bp_o3" --fixture "$WORK/fixture.bin" --dump-c "$WORK/y_bp_o3.bin"
"$WORK/ffi_bp_avx2" --fixture "$WORK/fixture.bin" --dump-c "$WORK/y_bp_avx2.bin"

python3 "$RATTLE_OPT/harness/oracle_ref.py" \
  --baseline "$WORK/y_up.bin" \
  --check rattle-base:"$WORK/y_rb.bin" \
  --check rattle-opt:"$WORK/y_ro.bin" \
  --check native-backport-O3:"$WORK/y_bp_o3.bin" \
  --check native-backport-AVX2:"$WORK/y_bp_avx2.bin"
