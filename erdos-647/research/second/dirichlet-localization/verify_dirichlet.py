#!/usr/bin/env python3
"""Exact numerical checks for Dirichlet weight n^{-s}, Hurwitz zeta residue laws,
failure of prime independence at n-k, total-variation collapse above the height,
and random products n = M*a*b vs linear/primorial sampling.

Strictly single-threaded (1 CPU core).
"""
from array import array
from math import gcd, isqrt, lcm, log, prod
import random
import numpy as np
from scipy.special import zeta as hurwitz_zeta


def primes_up_to(n):
    s = bytearray([1]) * (n + 1)
    s[0] = s[1] = 0
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i : n + 1 : i] = bytearray(len(range(i * i, n + 1, i)))
    return [i for i, v in enumerate(s) if v]


def compute_S(D):
    P = lcm(*range(1, D + 1))
    B = bytearray(P)
    for d in range(1, D + 1):
        for r in range(0, P, d):
            B[r] += 1
    sq = (D * D) % P
    diff = array("i", [0]) * (P + 1)
    for m, cnt in enumerate(B):
        length = 2 * cnt - (m == sq) - 3
        if length <= 0:
            continue
        left = m + 1
        right = left + length
        diff[left] += 1
        diff[min(right, P)] -= 1
        if right > P:
            diff[0] += 1
            diff[right - P] -= 1
    S = bytearray(P)
    cur = 0
    for i in range(P):
        cur += diff[i]
        S[i] = 1 if cur == 0 else 0
    return P, S


def mu_s_class(s, r, q):
    """Exact Dirichlet probability mu_s(n === r mod q) for 1 <= r <= q, s > 1."""
    return float((q ** (-s)) * hurwitz_zeta(s, r / q) / hurwitz_zeta(s, 1.0))


def main():
    print("=" * 90)
    print("1. EXACT PRIME INDEPENDENCE AT k=0 vs COLLAPSE AT k=1 UNDER DIRICHLET MEASURE mu_s")
    print("=" * 90)
    # Test M=1 (conditioned on m >= 2 so m-1 >= 1, Wait: for m >= 3 so m-1 >= 2 is nontrivial!)
    # and M=360 (on all m >= 1; note 360*1 - 1 = 359 is prime, so also show M=210 where 209 = 11*19 is composite!).
    ps_all = primes_up_to(5000)

    for M, m_min, label in [
        (1, 3, "M=1, m>=3 (n-1 >= 2)"),
        (210, 1, "M=210, m>=1 (210-1=11*19 comp)"),
        (360, 1, "M=360, m>=1 (360-1=359 prime)"),
    ]:
        print(f"\n--- {label} ---")
        for s in (1.5, 2.0):
            z_s = float(hurwitz_zeta(s, 1.0))
            Z_norm = z_s - sum(m ** (-s) for m in range(1, m_min))
            print(f"  s={s:.1f} (sigma={s-1:.1f}):")
            print(f"    {'D':>5} | {'k=0 true':>10} {'k=0 prod':>10} | {'k=1 true':>12} {'k=1 ind_prod':>12} {'ratio true/ind':>14}")
            for D in (20, 50, 100, 300, 1000):
                ps_D = [p for p in ps_all if p <= D]
                # Exact k=0 product: prod_{p<=D} (1 - p^{-s}) on all m>=1 (just check on m>=1)
                k0_prod = prod(1.0 - p ** (-s) for p in ps_D)
                # Direct sum of m^{-s}/zeta(s) for P^-(m) > D up to N_cut=200000 + integral tail
                # Actually for k=0, exact is prod(1 - p^{-s}) identically! Verify via direct sum for D=20:
                # For k=1: P^-(M*m - 1) > D for m >= m_min
                # Compute true mu_s(P^-(M*m - 1) > D | m >= m_min) by exact sieve up to N_lim + tail bound
                N_lim = 200000
                # Sieve m in [m_min, N_lim] for p | (M*m - 1), p <= D
                alive = bytearray([1]) * (N_lim + 1)
                for m in range(m_min):
                    alive[m] = 0
                for p in ps_D:
                    if M % p == 0:
                        continue
                    a_p = pow(M, -1, p)  # M * a_p === 1 mod p, 1 <= a_p < p
                    start = a_p
                    while start < m_min:
                        start += p
                    alive[start : N_lim + 1 : p] = bytearray(len(range(start, N_lim + 1, p)))
                m_idx = np.nonzero(alive)[0]
                true_sum = float(np.sum(m_idx.astype(np.float64) ** (-s))) if len(m_idx) else 0.0
                # Estimate tail m > N_lim: density of D-rough is prod_{p<=D, p nmid M} (1 - 1/p)
                dens_D = prod(1.0 - 1.0 / p for p in ps_D if M % p != 0)
                tail_est = dens_D * (N_lim ** (1.0 - s)) / (s - 1.0)
                k1_true = (true_sum + tail_est) / Z_norm

                # Independent Hurwitz product over p <= D, p nmid M:
                ind_prod = 1.0
                for p in ps_D:
                    if M % p == 0:
                        continue
                    a_p = pow(M, -1, p)
                    # First m >= m_min with m === a_p mod p:
                    m0 = a_p + ((m_min - a_p + p - 1) // p) * p if a_p < m_min else a_p
                    hit_p = float((p ** (-s)) * hurwitz_zeta(s, m0 / p)) / Z_norm
                    ind_prod *= (1.0 - hit_p)
                print(f"    {D:5d} | {k0_prod:10.6f} {k0_prod:10.6f} | {k1_true:12.6e} {ind_prod:12.6e} {k1_true/ind_prod:14.6e}")

    print("\n" + "=" * 90)
    print("2. EXACT 2-PRIME CORRELATION RATIO AT k=1 UNDER mu_s (M=360, s=1.5 and s=2.0)")
    print("=" * 90)
    M = 360
    pairs = [(7, 11), (7, 13), (11, 13), (13, 29), (19, 37), (17, 23), (59, 61)]
    print(f"  {'(p1,p2)':>10} {'a1':>4} {'a2':>4} {'a12':>6} | {'s=1.5 ratio':>12} {'s=2.0 ratio':>12} | {'note'}")
    for p1, p2 in pairs:
        a1 = pow(M, -1, p1)
        a2 = pow(M, -1, p2)
        a12 = pow(M, -1, p1 * p2)
        rats = []
        for s in (1.5, 2.0):
            p_1 = mu_s_class(s, a1, p1)
            p_2 = mu_s_class(s, a2, p2)
            p_12 = mu_s_class(s, a12, p1 * p2)
            rats.append(p_12 / (p_1 * p_2))
        note = "SPIKE (small a12)" if rats[1] > 2.0 else ("SUPPRESSED (large a12)" if rats[1] < 0.5 else "near 1")
        print(f"  ({p1:2d},{p2:2d})   {a1:4d} {a2:4d} {a12:6d} | {rats[0]:12.4f} {rats[1]:12.4f} | {note}")
    # Also find an explicit pair where M*m0 - 1 is divisible by p1*p2 for m0=2 (360*2 - 1 = 719 prime; m0=3: 1079 = 13*83!)
    for m0 in (3, 4, 5):
        val = M * m0 - 1
        # factor val
        facs = []
        x = val
        for p in ps_all:
            if p * p > x:
                break
            if x % p == 0:
                facs.append(p)
                while x % p == 0:
                    x //= p
        if x > 1:
            facs.append(x)
        if len(facs) >= 2:
            p1, p2 = facs[0], facs[1]
            a1 = pow(M, -1, p1)
            a2 = pow(M, -1, p2)
            a12 = pow(M, -1, p1 * p2)
            rats = [mu_s_class(s, a12, p1 * p2) / (mu_s_class(s, a1, p1) * mu_s_class(s, a2, p2)) for s in (1.5, 2.0)]
            print(f"  ({p1:2d},{p2:2d})   {a1:4d} {a2:4d} {a12:6d} | {rats[0]:12.4f} {rats[1]:12.4f} | EXACT m0={m0} ({val}={p1}*{p2}..)")

    print("\n" + "=" * 90)
    print("3. EXACT TOTAL-VARIATION COLLAPSE d_TV(mu_s mod q, U_q) & ACTUAL S(D) CANCELLATION")
    print("=" * 90)
    print("  3a. Total variation distance d_TV(mu_s mod q, U_q) vs Theorem A lower bound:")
    print(f"  {'q':>6} {'sigma':>6} | {'exact d_TV':>10} {'ThmA LB':>10} {'max |q*p_r - 1|':>16}")
    for q in (60, 420, 2520, 27720):
        rs = np.arange(1, q + 1, dtype=np.float64)
        for sig in (0.05, 0.25, 0.50, 1.00):
            s = 1.0 + sig
            p_r = (q ** (-s)) * hurwitz_zeta(s, rs / q) / hurwitz_zeta(s, 1.0)
            dtv = 0.5 * float(np.sum(np.abs(p_r - 1.0 / q)))
            max_rel = float(np.max(np.abs(q * p_r - 1.0)))
            lb = max(0.0, 1.0 - (1.0 + 1.0 / sig) * ((sig * q) ** (-sig / (1.0 + sig))))
            print(f"  {q:6d} {sig:6.2f} | {dtv:10.6f} {lb:10.6f} {max_rel:16.2f}")

    print("\n  3b. Exact mu_s(S(D)) vs principal mode delta(S(D)) vs tail mu_s([(D+1)^2, inf)):")
    print(f"  {'D':>2} {'P_D':>8} {'s':>4} | {'delta(S)':>11} {'mu_s(S)':>11} {'tail>=L':>11} {'cancel%':>9}")
    for D in (8, 10, 12, 14, 16):
        P, S = compute_S(D)
        L = (D + 1) ** 2
        S_pos = [r for r in range(1, P) if S[r]] + [P]  # note 0 mod P corresponds to r = P in {1..P}
        delta = len(S_pos) / P
        for s in (1.20, 1.50, 1.80, 2.00):
            z_s = float(hurwitz_zeta(s, 1.0))
            mu_S = sum(mu_s_class(s, r, P) for r in S_pos)
            tail_L = float(hurwitz_zeta(s, float(L)) / z_s)
            cancel = 100.0 * (delta - mu_S) / delta
            print(f"  {D:2d} {P:8d} {s:4.2f} | {delta:11.4e} {mu_S:11.4e} {tail_L:11.4e} {cancel:8.3f}%")

    print("\n" + "=" * 90)
    print("4. RANDOM PRODUCT n = M*a*b vs LINEAR n = M*m vs DETERMINISTIC PRIMORIAL AT FIXED HEIGHT")
    print("=" * 90)
    # Fixed height X = 2e12 (fast exact small-divisor / actual tau violations on 400 samples each!)
    # Compare at EXACT same scale n in [1e12, 2e12]:
    #   (1) M13 * m (M13 = lcm(1..13) = 360360)
    #   (2) M13 * a * b (a, b uniform near sqrt(X/M13) ~ 2000)
    #   (3) M13 * a * b (Dirichlet-weighted a,b ~ a^{-1.2})
    #   (4) M23 * m (M23 = 2^4*3^2*5*7*11*13*17*19*23 = 223092870 * 24? Use lcm(1..23) = 5354228880)
    M13 = lcm(*range(1, 14))  # 360360
    M19 = lcm(*range(1, 20))  # 232792560
    M23 = lcm(*range(1, 24))  # 5354228880
    X_lo = 1_000_000_000_000
    X_hi = 2_000_000_000_000

    # Exact violation count N(n) up to K = 500 (on [1e12, 2e12], almost all violations are k <= 500; use fast trial div up to 1e6 + MR/pollard? Even simpler: check S(D) at D=400 exactly!)
    D_test = 400
    def count_SD_fails(n, D=D_test):
        # Count k in [1, 2D-3] where 2*B_D(n-k) > k+2 (exact S(D) failure count!)
        K = 2 * D - 2
        B = [0] * K
        for d in range(1, D + 1):
            r = n % d
            k0 = d if r == 0 else r
            for k in range(k0, K, d):
                B[k] += 1
        fails = 0
        k1_pass = (B[1] == 1)
        k12_pass = (B[1] == 1 and B[2] == 2)
        for k in range(1, K):
            if 2 * B[k] > k + 2:
                fails += 1
        return fails, k1_pass, k12_pass

    rng = random.Random(2026)
    N_samp = 400
    # (1) M13 * m
    s_lin13 = [count_SD_fails(M13 * rng.randint(X_lo // M13, X_hi // M13)) for _ in range(N_samp)]
    # (2) M13 * a * b (uniform a in [1400, 2800], b in [X_lo/(M13*a), X_hi/(M13*a)])
    s_prod13 = []
    for _ in range(N_samp):
        a = rng.randint(1400, 2800)
        b = rng.randint(X_lo // (M13 * a), X_hi // (M13 * a))
        s_prod13.append(count_SD_fails(M13 * a * b))
    # (3) M13 * a * b * c (3 factors near (X/M13)^(1/3) ~ 150)
    s_prod3 = []
    for _ in range(N_samp):
        a = rng.randint(110, 220)
        b = rng.randint(110, 220)
        c = rng.randint(max(1, X_lo // (M13 * a * b)), max(2, X_hi // (M13 * a * b)))
        s_prod3.append(count_SD_fails(M13 * a * b * c))
    # (4) M19 * m
    s_lin19 = [count_SD_fails(M19 * rng.randint(X_lo // M19, X_hi // M19)) for _ in range(N_samp)]
    # (5) M23 * m
    s_lin23 = [count_SD_fails(M23 * rng.randint(X_lo // M23, X_hi // M23)) for _ in range(N_samp)]

    print(f"  S(D={D_test}) exact failure count at FIXED height [1e12, 2e12] ({N_samp} samples each):")
    for lbl, arr in [
        ("Linear    M13 * m       (y=13)", s_lin13),
        ("Product   M13 * a * b   (2 factors)", s_prod13),
        ("Product   M13 * a*b*c   (3 factors)", s_prod3),
        ("Primorial M19 * m       (y=19)", s_lin19),
        ("Primorial M23 * m       (y=23)", s_lin23),
    ]:
        mf = sum(x[0] for x in arr) / len(arr)
        p1 = 100.0 * sum(x[1] for x in arr) / len(arr)
        p12 = 100.0 * sum(x[2] for x in arr) / len(arr)
        mn = min(x[0] for x in arr)
        print(f"  {lbl:36s} | mean_fails={mf:6.2f} min={mn:2d} | k=1 pass={p1:5.1f}% | k=1,2 pass={p12:4.1f}%")

    # 4b. Single-class equidistribution test: M*a*b === R (mod q) vs M*m === R (mod q) at X = 40000 (A=B=200)
    print("\n  4b. Bilinear product a*b vs linear m equidistribution mod q at X = A*B = 40000 (A=B=200):")
    print(f"  {'q':>6} {'q/X':>6} | {'lin max_rel_err':>16} {'a*b max_rel_err':>16} {'a*b L2_rel_err':>15}")
    A, B = 200, 200
    X_ab = A * B
    a_arr = np.arange(A + 1, 2 * A + 1, dtype=np.int64)
    b_arr = np.arange(B + 1, 2 * B + 1, dtype=np.int64)
    prods = (a_arr[:, None] * b_arr[None, :]).ravel()
    lin_n = np.arange(X_ab + 1, 2 * X_ab + 1, dtype=np.int64)
    for q in (101, 503, 2003, 10007, 30011, 60013):
        # Count coprime residues R in 1..q-1
        c_lin = np.bincount(lin_n % q, minlength=q)[1:]
        c_ab = np.bincount(prods % q, minlength=q)[1:]
        exp_lin = X_ab / q
        exp_ab = (A * B * ((q - 1) / q) ** 2) / (q - 1)  # exact expected count per nonzero class for a*b
        lin_max = float(np.max(np.abs(c_lin - exp_lin)) / exp_lin)
        ab_max = float(np.max(np.abs(c_ab - exp_ab)) / exp_ab)
        ab_l2 = float(np.sqrt(np.mean(((c_ab - exp_ab) / exp_ab) ** 2)))
        print(f"  {q:6d} {q/X_ab:6.2f} | {lin_max:16.4f} {ab_max:16.4f} {ab_l2:15.4f}")


if __name__ == "__main__":
    main()
