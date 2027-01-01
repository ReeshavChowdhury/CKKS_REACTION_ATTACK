#!/usr/bin/env python3
"""
Upgraded multi-limb CRT LWE solver for both:
  - Sparse Sign-LWE (mode=sign, s_U in {-1, +1}^k)
  - Hybrid Dense Ternary LWE (mode=ternary, s_U in {-1, 0, +1}^k)

Improvements over grouptest/solve_lwe.py:
  1. Uses the 50-bit limb q1 (or multi-limb CRT product Q = prod q_l) instead of 35-bit q0,
     dramatically shrinking required sample count m << k and lattice dimension m + k + 1.
  2. Proper Kannan balancing (ws = 3 for sign-LWE, ws = 4 for ternary-LWE) to equalize
     ||e|| ~ sigma*sqrt(m) and ||ws*s||.
  3. Fast LLL (delta=0.95) with automatic fallback to delta=0.99 / BKZ-20 if needed.
"""
import argparse
import math
import sys
import time
from fpylll import IntegerMatrix, LLL, BKZ


def read_export(path):
    d = {}
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            p = line.split()
            if not p:
                continue
            key = p[0]
            if key == "mode":
                d[key] = p[1]
            elif key in ("n", "k", "limbs"):
                d[key] = int(p[1])
            else:
                d[key] = [int(x) for x in p[1:]]
    return d


def crt_combine(residues_list, moduli):
    """Combine lists of residues modulo pairwise-coprime moduli via CRT."""
    if len(moduli) == 1:
        return residues_list[0], moduli[0]
    Q = 1
    for q in moduli:
        Q *= q
    coeffs = []
    for q in moduli:
        M = Q // q
        inv = pow(M, -1, q)
        coeffs.append(M * inv)
    n = len(residues_list[0])
    out = [0] * n
    for i in range(n):
        acc = 0
        for r_vec, c in zip(residues_list, coeffs):
            acc += r_vec[i] * c
        out[i] = acc % Q
    return out, Q


def center(x, q):
    x %= q
    return x - q if x > q // 2 else x


def rot(a, n, Q, row, col):
    if col <= row:
        return a[row - col] % Q
    return (Q - a[n + row - col]) % Q


def choose_limbs_and_m(moduli, k, mode, max_limbs=None, m_override=None):
    """
    Pick the fastest subset of RNS limbs and optimal sample count m:
      - Prefer single 50-bit limb q1 (native 64-bit arithmetic in fpylll!) when k <= 192.
      - Use 2+ limbs via CRT when k > 192 (keeps m tiny so dimension m+k+1 stays small).
    """
    # Sort limb indices by bit-length descending (skip 35-bit q0 when 50-bit limbs exist).
    order = sorted(range(len(moduli)), key=lambda i: moduli[i], reverse=True)
    if max_limbs is not None:
        chosen = order[:max_limbs]
    elif k <= 128 and moduli[order[0]].bit_length() >= 48:
        chosen = order[:1]
    elif k <= 256:
        chosen = order[:2]
    else:
        chosen = order[:3]

    logQ = sum(math.log2(moduli[i]) for i in chosen)
    if m_override is not None:
        m = m_override
    else:
        # Target LLL margin: (m/(m+k))*logQ - (m+k)*0.0312 >= 7.0
        # Solve approximately with a clean safety margin.
        best_m = max(8, int(math.ceil(k * 0.25)))
        for m_try in range(max(6, int(k * 0.08)), k + 1):
            d = m_try + k
            margin = (m_try / d) * logQ - d * 0.032
            if margin >= 6.5:
                best_m = m_try
                break
        m = min(k, best_m)
    return chosen, m


def solve_instance(d, max_limbs=None, m_override=None, ws=None, delta=0.95, allow_bkz=True, use_shift=True):
    mode = d["mode"]
    n, k = d["n"], d["k"]
    moduli = d["moduli"]
    unknown = d["unknown"]
    s_true = d["s_true"]
    assert len(unknown) == k

    # Binary-shifted {0, 1} Sign-LWE: s_j = 2*u_j - 1 => 2*A*u + (b - A*1) = e (mod Q).
    # Halves ||u||^2 compared to ||s||^2 for the exact same lattice determinant.
    shift_active = (mode == "sign" and use_shift)
    allowed = (0, 1) if shift_active else ((-1, 1) if mode == "sign" else (-1, 0, 1))
    if ws is None:
        ws = 4 if shift_active else (3 if mode == "sign" else 4)

    limb_idx, m = choose_limbs_and_m(moduli, k, mode, max_limbs=max_limbs, m_override=m_override)
    used_moduli = [moduli[i] for i in limb_idx]
    a_used, Q_use = crt_combine([d[f"a_{i}"] for i in limb_idx], used_moduli)
    b_used, _ = crt_combine([d[f"b_{i}"] for i in limb_idx], used_moduli)

    dim = m + k + 1
    B = IntegerMatrix(dim, dim)
    for i in range(m):
        B[i, i] = Q_use
    if shift_active:
        for jj, col in enumerate(unknown):
            for r in range(m):
                B[m + jj, r] = (2 * rot(a_used, n, Q_use, r, col)) % Q_use
            B[m + jj, m + jj] = ws
        for r in range(m):
            sum_a = sum(rot(a_used, n, Q_use, r, col) for col in unknown)
            B[m + k, r] = (b_used[r] - sum_a) % Q_use
        B[m + k, m + k] = ws
    else:
        for jj, col in enumerate(unknown):
            for r in range(m):
                B[m + jj, r] = rot(a_used, n, Q_use, r, col)
            B[m + jj, m + jj] = ws
        for r in range(m):
            B[m + k, r] = b_used[r]
        B[m + k, m + k] = ws

    def check_basis():
        for r in range(dim):
            hgt = B[r, m + k]
            if abs(hgt) != ws:
                continue
            sgn = 1 if hgt > 0 else -1
            if any(B[r, m + jj] % ws != 0 for jj in range(k)):
                continue
            raw_cand = [(B[r, m + jj] // ws) * sgn for jj in range(k)]
            if not all(v in allowed for v in raw_cand):
                continue
            cand = [2 * v - 1 for v in raw_cand] if shift_active else raw_cand
            # Verify RLWE residual on first min(n, max(m+16, 32)) equations using limb 0 (fast!).
            q0 = moduli[0]
            a0, b0 = d["a_0"], d["b_0"]
            ok = True
            maxe = 0
            for row in range(min(n, max(m + 16, 32))):
                acc = b0[row]
                for jj, col in enumerate(unknown):
                    acc += rot(a0, n, q0, row, col) * cand[jj]
                e = abs(center(acc, q0))
                if e > maxe:
                    maxe = e
                if e > 1 << 16:
                    ok = False
                    break
            if ok:
                return cand, maxe
        return None

    t0 = time.time()
    LLL.reduction(B, delta=delta)
    res = check_basis()
    stage = f"LLL({delta})"
    if res is None and delta < 0.99:
        LLL.reduction(B, delta=0.99)
        res = check_basis()
        stage = "LLL(0.99)"
    if res is None and allow_bkz:
        BKZ.reduction(B, BKZ.Param(block_size=20))
        res = check_basis()
        stage = "BKZ(20)"
    dt = time.time() - t0

    if res is None:
        print(f"LWE_SOLVE FAIL mode={mode} n={n} k={k} m={m} dim={dim} logQ={Q_use.bit_length()} time={dt:.2f}s")
        return False

    cand, maxe = res
    correct = sum(1 for jj in range(k) if cand[jj] == s_true[jj])
    print(
        f"LWE_SOLVE mode={mode} n={n} k={k} m={m} dim={dim} limbs={len(used_moduli)} "
        f"logQ={Q_use.bit_length()} stage={stage} correct={correct}/{k} "
        f"max_residual={maxe} time={dt:.2f}s success={correct == k}"
    )
    return correct == k


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("path")
    ap.add_argument("--limbs", type=int, default=None)
    ap.add_argument("--m", type=int, default=None)
    ap.add_argument("--ws", type=int, default=None)
    ap.add_argument("--delta", type=float, default=0.95)
    ap.add_argument("--no-bkz", action="store_true")
    ap.add_argument("--no-shift", action="store_true")
    args = ap.parse_args()

    d = read_export(args.path)
    ok = solve_instance(d, max_limbs=args.limbs, m_override=args.m, ws=args.ws, delta=args.delta, allow_bkz=not args.no_bkz, use_shift=not args.no_shift)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
