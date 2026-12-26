#!/usr/bin/env python3
"""Independent exact-rational (fractions.Fraction) oracle & accuracy checker for SCS(accum_by_atrans).

Computes y_ref[j] = Fraction(y0[j]) + sum_{p=ap[j]}^{ap[j+1]-1} Fraction(ax[p]) * Fraction(x[ai[p]])
with zero rounding error, completely independent of SCS's C code and Rattle's code.
"""
import argparse
import hashlib
import math
import struct
import sys
from fractions import Fraction


def splitmix64(state: int) -> tuple[int, int]:
    state = (state + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
    z = state
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
    return state, (z ^ (z >> 31)) & 0xFFFFFFFFFFFFFFFF


def next_f64(state: int, lo: float = -1.5, hi: float = 1.5) -> tuple[int, float]:
    state, r = splitmix64(state)
    # Match C harness: ((double)(r >> 11) * 0x1.0p-53) * (hi - lo) + lo
    u = float(r >> 11) * (2.0 ** -53)
    return state, u * (hi - lo) + lo


def build_edge_case():
    """Lengths 0..17 (18 cols) + mixed empty/cancellation/large cols, m=64."""
    m = 64
    col_lens = list(range(0, 18)) + [0, 1, 4, 8, 16, 33, 64]
    n = len(col_lens)
    ap = [0]
    for cl in col_lens:
        ap.append(ap[-1] + cl)
    nnz = ap[-1]
    state = 0x5C5A72A051234567
    ai = []
    ax = []
    for j, cl in enumerate(col_lens):
        rows = sorted(set(((j * 7 + k * 13 + 3) % m) for k in range(cl)))
        # ensure exact length cl (fill missing rows deterministically)
        r = 0
        while len(rows) < cl:
            if r not in rows:
                rows.append(r)
            r += 1
        rows.sort()
        for row in rows[:cl]:
            ai.append(row)
            state, v = next_f64(state, -10.0, 10.0)
            ax.append(v)
    x = []
    for _ in range(m):
        state, v = next_f64(state, -10.0, 10.0)
        x.append(v)
    y0 = []
    for _ in range(n):
        state, v = next_f64(state, -5.0, 5.0)
        y0.append(v)
    return n, m, nnz, ap, ai, ax, x, y0


def exact_atrans(n, ap, ai, ax, x, y0):
    exact = []
    rounded_f64 = []
    for j in range(n):
        acc = Fraction(y0[j])
        for p in range(ap[j], ap[j + 1]):
            acc += Fraction(ax[p]) * Fraction(x[ai[p]])
        exact.append(acc)
        rounded_f64.append(float(acc))
    return exact, rounded_f64


def read_f64_bin(path: str) -> list[float]:
    data = open(path, "rb").read()
    assert len(data) % 8 == 0
    return list(struct.unpack(f"<{len(data) // 8}d", data))


def ulp_diff(a: float, b: float) -> int:
    if a == b:
        return 0
    ia = struct.unpack("<q", struct.pack("<d", a))[0]
    ib = struct.unpack("<q", struct.pack("<d", b))[0]
    if ia < 0:
        ia = -0x8000000000000000 - ia
    if ib < 0:
        ib = -0x8000000000000000 - ib
    return abs(ia - ib)


def compare_against_exact(name: str, ys: list[float], exact: list[Fraction], baseline: list[float] | None):
    max_abs = 0.0
    worst_idx = -1
    max_ulp_vs_exact = 0
    diffs_vs_base = 0
    closer = 0
    farther = 0
    tied = 0
    max_base_diff = 0.0
    worst_base_idx = -1
    for j, (y, ex) in enumerate(zip(ys, exact)):
        err = abs(float(Fraction(y) - ex))
        if err > max_abs:
            max_abs = err
            worst_idx = j
        u = ulp_diff(y, float(ex))
        if u > max_ulp_vs_exact:
            max_ulp_vs_exact = u
        if baseline is not None:
            b = baseline[j]
            if struct.pack("<d", y) != struct.pack("<d", b):
                diffs_vs_base += 1
                db = abs(y - b)
                if db > max_base_diff:
                    max_base_diff = db
                    worst_base_idx = j
                e_cand = abs(Fraction(y) - ex)
                e_base = abs(Fraction(b) - ex)
                if e_cand < e_base:
                    closer += 1
                elif e_cand > e_base:
                    farther += 1
                else:
                    tied += 1
    digest = hashlib.sha256(struct.pack(f"<{len(ys)}d", *ys)).hexdigest()
    print(f"[{name}] n={len(ys)} sha256={digest[:16]}... max_abs_vs_exact={max_abs:.3e} (idx={worst_idx}) max_ulp_vs_exact={max_ulp_vs_exact}")
    if baseline is not None:
        print(f"  vs baseline: differing={diffs_vs_base}/{len(ys)} closer={closer} farther={farther} tied={tied} max_diff={max_base_diff:.3e} (idx={worst_base_idx})")
        if worst_base_idx >= 0:
            j = worst_base_idx
            print(f"  worst idx={j}: exact={float(exact[j]):.17g} base={baseline[j]:.17g} cand={ys[j]:.17g}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dump-fixture", help="Write binary fixture for C harness")
    ap.add_argument("--baseline", help="Binary f64 output from unmodified upstream")
    ap.add_argument("--check", action="append", default=[], help="name:path.bin to compare")
    args = ap.parse_args()

    n, m, nnz, col_p, row_i, val_x, x, y0 = build_edge_case()
    exact, exact_f64 = exact_atrans(n, col_p, row_i, val_x, x, y0)

    if args.dump_fixture:
        with open(args.dump_fixture, "wb") as f:
            f.write(struct.pack("<III", n, m, nnz))
            f.write(struct.pack(f"<{n + 1}I", *col_p))
            f.write(struct.pack(f"<{nnz}I", *row_i))
            f.write(struct.pack(f"<{nnz}d", *val_x))
            f.write(struct.pack(f"<{m}d", *x))
            f.write(struct.pack(f"<{n}d", *y0))
            f.write(struct.pack(f"<{n}d", *exact_f64))
        print(f"Wrote fixture {args.dump_fixture}: n={n} m={m} nnz={nnz}")
        print("exact_f64 sha256:", hashlib.sha256(struct.pack(f"<{n}d", *exact_f64)).hexdigest())

    base = read_f64_bin(args.baseline) if args.baseline else None
    if base is not None:
        compare_against_exact("upstream-shipped", base, exact, None)
    for item in args.check:
        name, path = item.split(":", 1)
        ys = read_f64_bin(path)
        compare_against_exact(name, ys, exact, base)


if __name__ == "__main__":
    main()
