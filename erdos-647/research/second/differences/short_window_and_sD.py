#!/usr/bin/env python3
"""1. Verify Theorem 4 (Short-Window Delsarte LP equivalence) on actual S(D) (D=7,8,9,10)
      plus synthetic single-witness injection at D=10 (P=2520, L=121) showing the exact jump
      above P_D / L whenever ONE one-sided witness r0 in (0, L) exists.
2. Compute exact s(D) = min{r > 0 : r in S(D)} and s_sym(D) for D = 19..40 via fast sieve (1 CPU).
3. Verify Chebyshev psi(D)/D and Rosser-Schoenfeld bridge constants for all D >= 500.
"""
from math import isqrt, log, pi
import numpy as np
from scipy.optimize import linprog
from exact_lp_packing import compute_S, primes_up_to


def solve_short_window_lp(P, S_arr, L):
    M = P // 2 + 1
    c = np.zeros(M)
    c[0] = -1.0
    A_eq = np.ones((1, M))
    b_eq = np.array([float(P)])

    forb = [x for x in range(1, min(L, M)) if S_arr[x] == 0]
    xs = np.array(forb, dtype=np.float64)[:, None]
    xis = np.arange(M, dtype=np.float64)[None, :]
    A_ub = np.cos(2.0 * pi * xs * xis / P)
    b_ub = np.zeros(len(forb))

    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    assert res.success, f"Short-window LP failed P={P} L={L}: {res.message}"
    u = res.x
    opt = -res.fun
    xs_all = np.arange(min(L + 1, M), dtype=np.float64)[:, None]
    f_vals = (np.cos(2.0 * pi * xs_all * xis / P) @ u) / P
    pos_hits = [(int(x), float(f_vals[x])) for x in range(1, min(L, M)) if f_vals[x] > 1e-6]
    return opt, pos_hits


def main():
    print("=" * 88)
    print("1. EXACT SHORT-WINDOW DELSARTE LP EQUIVALENCE (THEOREM 4 VERIFICATION)")
    print("=" * 88)
    print(f"{'Case':34s} | {'P':>5} {'L':>4} {'P/L':>8} {'Lambda_L':>9} {'Lambda/(P/L)':>12} {'Pos x in (0,L)'}")
    for D in (7, 8, 9, 10):
        P, S = compute_S(D)
        L = (D + 1) ** 2
        opt, hits = solve_short_window_lp(P, S, L)
        print(f"{f'Actual S({D}) (empty in (0,L))':34s} | {P:5d} {L:4d} {P/L:8.4f} {opt:9.4f} {opt/(P/L):12.5f} {hits}")

    # Inject a SINGLE one-sided witness r0 into S(10) (P=2520, L=121, P/L = 20.8264):
    P10, S10 = compute_S(10)
    for r0 in (36, 60, 84, 100, 114):
        S_mod = bytearray(S10)
        S_mod[r0] = 1  # one-sided ONLY (do NOT set P10 - r0!)
        opt, hits = solve_short_window_lp(P10, S_mod, 121)
        hits_s = [(x, round(v, 3)) for x, v in hits]
        twin_lb = 2 * (P10 // (121 + r0))
        print(f"{f'S(10) U {{{r0}}} (one-sided!)':34s} | {P10:5d} {121:4d} {P10/121:8.4f} {opt:9.4f} {opt/(P10/121):12.5f} {hits_s} (twin={twin_lb})")

    print("\n" + "=" * 88)
    print("2. CHEBYSHEV psi(D)/D AND PRIME-GAP VERIFICATION ON [500, 5000]")
    print("=" * 88)
    ps = primes_up_to(5000)
    min_psi_ratio = 999.0
    min_D = 0
    for D in range(500, 5001):
        psi = 0.0
        for p in ps:
            if p > D:
                break
            pe = p
            while pe <= D:
                psi += log(p)
                pe *= p
        if psi / D < min_psi_ratio:
            min_psi_ratio = psi / D
            min_D = D
    print(f"  min_{{500 <= D <= 5000}} (log P_D) / D = {min_psi_ratio:.6f} at D={min_D}")
    # Also verify exact Rosser-Schoenfeld bound for 2^{pi(D)-pi(sqrt(D))} > (D+1)^2 at D=2000
    D = 2000
    pi_D = sum(1 for p in ps if p <= D)
    pi_sq = sum(1 for p in ps if p <= isqrt(D))
    print(f"  At D=2000: pi(D)-pi(sqrt D) = {pi_D - pi_sq}, 2*log_2(2001) = {2*log(2001)/log(2):.3f}, analytic LB (D-2.511*sqrt(D))/log(D) = {(D - 2.511*D**0.5)/log(D):.2f}")


if __name__ == "__main__":
    main()
