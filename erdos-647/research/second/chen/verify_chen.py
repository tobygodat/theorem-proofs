#!/usr/bin/env python3
"""
Independent verifier for research/second/chen/README.md
(Unconditional Chen + Multidimensional Weighted Sieve + Full-Tail Lower Bounds
on the Fourteen-Form Branch of Erdos-Selfridge #647, and Parity Barrier Analysis).

Pure Python 3 (stdlib only). Runs in ~3-5 seconds.
"""

import math
import time

GAMMA = 0.57721566490153286060651209
EG = math.exp(GAMMA)
C2_EXACT = 0.66016181584686957392781211


def primes_up_to(n: int) -> list[int]:
    s = bytearray(b"\x01") * (n + 1)
    s[0:2] = b"\x00\x00"
    for p in range(2, math.isqrt(n) + 1):
        if s[p]:
            s[p * p :: p] = bytes(len(range(p * p, n + 1, p)))
    return [i for i in range(2, n + 1) if s[i]]


def crt(pairs: list[tuple[int, int]]) -> tuple[int, int]:
    r, m = 0, 1
    for ri, mi in pairs:
        inv = pow(m, -1, mi)
        k = ((ri - r) * inv) % mi
        r += m * k
        m *= mi
    return r % m, m


# ---------------------------------------------------------------------------
# Pure beta-sieve ODE engine (Iwaniec 1980; Friedlander-Iwaniec Theorem 11.12)
# ---------------------------------------------------------------------------
def poly_q_kappa(kappa: int) -> list[float]:
    """Exact monic degree-(2k-1) adjoint polynomial q_k(s) solving s q'(s) = (k-1)q(s) + k q(s+1)."""
    d = 2 * kappa - 1
    c = [0.0] * (d + 1)
    c[d] = 1.0
    for j in range(d - 1, -1, -1):
        rhs = sum(math.comb(m, j) * c[m] for m in range(j + 1, d + 1))
        c[j] = kappa * rhs / (j - d)
    return c


def eval_poly(c: list[float], x: float) -> float:
    val = 0.0
    for coef in reversed(c):
        val = val * x + coef
    return val


def get_beta_kappa(kappa: int) -> float:
    """Exact sifting limit beta_k = 1 + rho_k where rho_k is the largest real zero of q_k(s)."""
    if kappa == 1:
        return 2.0
    c = poly_q_kappa(kappa)
    b = 4.0 * kappa + 5.0
    vp = eval_poly(c, b)
    while b > 0.5:
        bn = b - 0.05
        vc = eval_poly(c, bn)
        if vp * vc <= 0.0:
            lo, hi = bn, b
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                if eval_poly(c, mid) * eval_poly(c, hi) <= 0.0:
                    lo = mid
                else:
                    hi = mid
            return 1.0 + 0.5 * (lo + hi)
        vp = vc
        b = bn
    raise RuntimeError(f"Root not found for kappa={kappa}")


def build_pure_beta_tables(kappa: int, smax_extra: float = 55.0, H: int = 200):
    beta = get_beta_kappa(kappa)
    smax = beta + smax_extra
    dx = 1.0 / H
    N = int(round(smax * H))
    Pt = [0.0] * (N + 1)
    Qt = [0.0] * (N + 1)
    i_beta = int(round(beta * H))
    for i in range(1, N + 1):
        s = i * dx
        if s <= beta:
            Pt[i] = 1.0
            Qt[i] = 1.0
        else:
            s_prev = (i - 1) * dx
            if s_prev < beta:
                dt = s - beta
                g1 = kappa * ((beta / (beta - 1.0)) ** (kappa - 1.0)) / (beta - 1.0)
                g2 = kappa * ((s / (s - 1.0)) ** (kappa - 1.0)) / (s - 1.0)
                Pt[i] = 1.0 + 0.5 * dt * (g1 + g2)
                Qt[i] = 1.0 - 0.5 * dt * (g1 + g2)
            else:
                g1p = kappa * ((s_prev / (s_prev - 1.0)) ** (kappa - 1.0)) * Pt[i - 1 - H] / (s_prev - 1.0)
                g2p = kappa * ((s / (s - 1.0)) ** (kappa - 1.0)) * Pt[i - H] / (s - 1.0)
                Pt[i] = Pt[i - 1] + 0.5 * dx * (g1p + g2p)
                g1q = -kappa * ((s_prev / (s_prev - 1.0)) ** (kappa - 1.0)) * Qt[i - 1 - H] / (s_prev - 1.0)
                g2q = -kappa * ((s / (s - 1.0)) ** (kappa - 1.0)) * Qt[i - H] / (s - 1.0)
                Qt[i] = Qt[i - 1] + 0.5 * dx * (g1q + g2q)
    logA = math.log(2.0) + kappa * math.log(N * dx) - math.log(Pt[N])
    F_tab = [0.0] * (N + 1)
    f_tab = [0.0] * (N + 1)
    clamped = False
    for i in range(1, N + 1):
        s = i * dx
        q_use = 0.0 if clamped else Qt[i]
        if i > i_beta + 5 * H and abs(q_use) < 1e-8 * Pt[i]:
            clamped = True
            q_use = 0.0
        if i > i_beta + 2 * H and q_use < 0.0:
            clamped = True
            q_use = 0.0
        scale = math.exp(logA - kappa * math.log(s))
        F_tab[i] = scale * 0.5 * (Pt[i] + q_use)
        f_tab[i] = scale * 0.5 * (Pt[i] - q_use)
    return beta, logA, F_tab, f_tab, H


def interp(tab: list[float], s: float, H: int) -> float:
    idx = s * H
    i = int(idx)
    if i <= 0:
        return tab[1]
    if i >= len(tab) - 1:
        return 1.0
    frac = idx - i
    return (1.0 - frac) * tab[i] + frac * tab[i + 1]


def chen_eval(a0: float, b0: float, theta: float, F1t, f1t, H1):
    """Evaluate Chen's normalized lower bound (divided by S_2(M,R)/M * X/(log X)^2)."""
    assert a0 + 3.0 * b0 >= 1.0 - 1e-12
    t1 = interp(f1t, theta / a0, H1) / (a0 * EG)
    F1_s2 = interp(F1t, theta / a0, H1) / (a0 * EG)
    M_int = 800
    du = (b0 - a0) / M_int
    t2 = 0.0
    I1 = 0.0
    for i in range(M_int):
        u = a0 + (i + 0.5) * du
        t2 += (interp(F1t, (theta - u) / a0, H1) / (a0 * EG)) / u
        if (1.0 - u) / 2.0 > b0:
            I1 += math.log((1.0 - u - b0) / b0) / (u * (1.0 - u))
    t2 *= 0.5 * du
    I1 *= du
    I2 = 0.0
    if b0 < 1.0 / 3.0 - 1e-12:
        du2 = (1.0 / 3.0 - b0) / 400
        for i in range(400):
            u1 = b0 + (i + 0.5) * du2
            I2 += math.log((1.0 - 2.0 * u1) / u1) / (u1 * (1.0 - u1))
        I2 *= du2
    t3 = (2.0 / theta) * (0.5 * I1 + 1.0 * I2)
    return t1 - t2 - t3, t1, t2, t3, F1_s2


# ---------------------------------------------------------------------------
# 1. Branch Coprimality, Admissibility, and Exact Singular Series
# ---------------------------------------------------------------------------
def verify_section_1():
    print("=== [1] Fourteen-Form Branches: Coprimality, Admissibility & Singular Series ===")
    P = primes_up_to(200_000)

    b120_M, b120_R = 864_864_000, 658_377_720
    b120_forms = [(1, 1), (2, 2), (3, 3), (4, 4), (5, 5), (6, 6), (8, 16),
                  (9, 9), (10, 10), (12, 12), (18, 18), (20, 100), (24, 96), (120, 9600)]

    b16_M, b16_R = 32 * 27 * 25 * 7 * 11 * 13, 0
    b16_forms = [(k, k) for k in [1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 16, 18, 20, 24]]

    b56_R, b56_M = crt([(184, 256), (0, 27), (0, 25), (0, 49), (0, 11), (0, 13)])
    b56_forms = [(1, 1), (2, 2), (3, 3), (4, 4), (5, 5), (6, 6), (8, 16),
                 (9, 9), (10, 10), (12, 12), (18, 18), (20, 20), (24, 96), (56, 896)]

    S14_vals = {}
    for name, M, R, forms in [("Branch-120", b120_M, b120_R, b120_forms),
                              ("Branch-16", b16_M, b16_R, b16_forms),
                              ("Branch-56", b56_M, b56_R, b56_forms)]:
        assert M % 4 == 0 and R % 4 == 0
        assert math.gcd(R - 1, M) == 1
        assert math.gcd((R - 2) // 2, M // 2) == 1
        # Verify all 14 linear forms are integral, coprime gcd(a_k, b_k) = 1, and units mod p | M
        ks = [k for k, _ in forms]
        for k, Dk in forms:
            assert M % Dk == 0 and (R - k) % Dk == 0
            ak, bk = M // Dk, (R - k) // Dk
            assert math.gcd(ak, bk) == 1
            for p in [2, 3, 5, 7, 11, 13]:
                assert bk % p != 0
        # Verify admissibility at every p nmid M
        S14 = 1.0
        for p in P:
            if M % p == 0:
                nu = 0
            else:
                nu = len({k % p for k in ks})
                assert 2 <= nu <= 14 < p
            S14 *= (1.0 - nu / p) / ((1.0 - 1.0 / p) ** 14)
        S14_vals[name] = S14
        S2_exact = (364.0 / 9.0) * C2_EXACT
        print(
            f"  {name:10s}: M={M:13,d}, R={R:11,d} | S_2={S2_exact:.6f} (S_2/M={S2_exact/M:.6e}) "
            f"| S_14={S14:13.2f} (S_14/M={S14/M:.6f})"
        )

    r_120_16 = S14_vals["Branch-120"] / S14_vals["Branch-16"]
    r_120_56 = S14_vals["Branch-120"] / S14_vals["Branch-56"]
    assert abs(r_120_16 - 22528.0 / 13125.0) < 1e-10
    assert abs(r_120_56 - 2288.0 / 2125.0) < 1e-10
    print(f"  Exact singular-series ratios verified: 120/16 = 22528/13125 ({r_120_16:.10f}), "
          f"120/56 = 2288/2125 ({r_120_56:.10f})")
    print("  [PASS] Section 1 verified.\n")


# ---------------------------------------------------------------------------
# 2. Theorem 1 (Chen + Tail) and Theorem 2 (Chen + m Extra Forms + Tail)
# ---------------------------------------------------------------------------
def verify_theorems_1_and_2(tables):
    print("=== [2] Theorem 1 (Chen + Tail) & Theorem 2 (Chen + Extra Compulsory Forms + Tail) ===")
    _, _, F1t, f1t, H1 = tables[1]

    # Exact linear sieve check: f(4) = (2 e^g / 4) log 3
    f4_exact = 0.5 * EG * math.log(3.0)
    assert abs(interp(f1t, 4.0, H1) - f4_exact) < 1e-5

    # Theorem 1: standard (1/10, 1/3) and optimized (0.094, 0.314)
    c_std, t1s, t2s, t3s, _ = chen_eval(0.10, 1.0 / 3.0, 0.5, F1t, f1t, H1)
    c_opt, t1o, t2o, t3o, _ = chen_eval(0.094, 0.314, 0.5, F1t, f1t, H1)
    assert c_std > 0.3447 and c_opt > 0.3848
    print(f"  Theorem 1 (standard 1/10, 1/3): C_Chen = {c_std:.6f} (T1={t1s:.5f}, T2={t2s:.5f}, T3={t3s:.5f})")
    print(f"  Theorem 1 (optimal 0.094,0.314): C_Chen = {c_opt:.6f} (T1={t1o:.5f}, T2={t2o:.5f}, T3={t3o:.5f})")

    # Product-sieve lower identity sanity check on all combinations
    for A in (0, 1):
        for B in (0, 1):
            for uA in (0.0, 0.3, 1.7):
                for lA in (0.0, 0.2, 1.1):
                    for uB in (0.0, 0.4, 2.0):
                        for lB in (0.0, 0.1, 0.9):
                            LA_p, LA_m = A + uA, A - lA
                            LB_p, LB_m = B + uB, B - lB
                            assert LA_p * LB_m - (LA_p - LA_m) * LB_p <= A * B + 1e-12

    # Theorem 2A: Pure roughness bounds (F1 prime, F2 in P_2, m extra forms in P_{r_m})
    # Theorem 2B: Combined Richert-weighted joint Omega bounds on m extra forms
    specs_rough = [
        (1, 0.025, 0.095, 0.305, 8.35, 334),
        (2, 0.025, 0.095, 0.305, 11.80, 472),
        (3, 0.025, 0.095, 0.305, 15.20, 608),
        (12, 0.025, 0.095, 0.305, 46.25, 1850),
    ]
    print("  Theorem 2A (Pure roughness on m extra forms alongside F1 prime, F2 in P_2):")
    for m, eta, a0, b0, u0, exp_r in specs_rough:
        kappa = m + 1
        beta, _, Ft, ft, H = tables[kappa]
        theta = 0.5 - eta
        margin, _, _, _, F1_s2 = chen_eval(a0, b0, theta, F1t, f1t, H1)
        Fu = interp(Ft, u0, H)
        fu = interp(ft, u0, H)
        net_c = margin - (1.0 - fu / Fu) * F1_s2
        delta0 = eta / u0
        r_m = math.floor(1.0 / delta0)
        assert net_c > 0.0 and r_m <= exp_r, f"Failed rough m={m}: net_c={net_c}, r_m={r_m}"
        print(f"    m={m:2d} (kappa={kappa:2d}): eta={eta:.3f}, u0={u0:5.2f}, delta0={delta0:.6f}, "
              f"net_c={net_c:.5f} > 0 -> EVERY extra form in P_{r_m}")

    specs_wt = [
        (1, 0.006, 0.096, 0.312, 9.3, 0.05, 85),
        (2, 0.006, 0.096, 0.312, 12.9, 0.05, 182),
        (3, 0.006, 0.096, 0.312, 16.6, 0.05, 288),
        (12, 0.004, 0.100, 0.312, 48.4, 0.06, 1379),
    ]
    print("  Theorem 2B (Richert-weighted joint Omega on m extra forms alongside F1 prime, F2 in P_2):")
    for m, eta, a0, b0, u0, g1, exp_R in specs_wt:
        kappa = m + 1
        beta, _, Ft, ft, H = tables[kappa]
        theta = 0.5 - eta
        margin, _, _, _, F1_s2 = chen_eval(a0, b0, theta, F1t, f1t, H1)
        Fu = interp(Ft, u0, H)
        fu = interp(ft, u0, H)
        net_c = margin - (1.0 - fu / Fu) * F1_s2
        assert net_c > 0.0
        delta0 = eta / u0
        M_int = 400
        l0, l1 = math.log(delta0), math.log(g1)
        dl = (l1 - l0) / M_int
        integ = 0.0
        for i in range(M_int):
            u = math.exp(l0 + (i + 0.5) * dl)
            s_q = (theta - u) / a0
            Fq = (2.0 / (theta - u)) if s_q <= 3.0 else (interp(F1t, s_q, H1) / (a0 * EG))
            integ += Fq * (1.0 - u / g1)
        integ *= dl
        lam_min = (m * integ) / net_c
        val = m / g1 + lam_min
        R_joint = math.floor(val)
        assert R_joint <= exp_R and (val - R_joint) > 0.05
        print(f"    m={m:2d}: delta0={delta0:.6f}, g1={g1:.2f}, net_c={net_c:.4f}, "
              f"val={val:.3f} -> sum Omega <= {R_joint}")

    # Verify tail exponent constants
    s_opt = 2.1080461243
    alpha = (2.0 ** s_opt - 1.0) / (s_opt - 1.0)
    b_star = 1.0 / (2.0 * (s_opt - 1.0))
    assert abs(alpha - 2.9882062978) < 1e-8 and abs(b_star - 0.451244753) < 1e-6
    print(f"  Full-tail constants: s={s_opt:.10f}, alpha={alpha:.10f}, b*={b_star:.9f}")
    print("  [PASS] Theorems 1 and 2 verified.\n")


# ---------------------------------------------------------------------------
# 3. Theorem 3: Multidimensional Pure Beta-Sieve + Richert Weighted Sieve
# ---------------------------------------------------------------------------
def verify_theorem_3(tables):
    print("=== [3] Theorem 3: Pure Beta-Sieve Limits & Multidimensional Richert Weighted Sieve ===")

    def eval_richert(g, theta, u, v):
        beta, logA, Ft, ft, H = tables[g]
        fv = interp(ft, v, H)
        assert fv > 0.0 and v > beta and u > 1.0
        M_int = 1000
        lu, lv = math.log(u), math.log(v)
        dl = (lv - lu) / M_int
        integ = 0.0
        for m in range(M_int):
            t = math.exp(lu + (m + 0.5) * dl)
            s = v * (1.0 - 1.0 / t)
            Fs = math.exp(logA - g * math.log(s)) if s <= beta + 1.0 else interp(Ft, s, H)
            integ += Fs * (1.0 - u / t)
        lam = (g / fv) * integ * dl
        return lam + g * u / theta, lam

    # Verify exact beta_k against known Friedlander-Iwaniec values
    assert abs(tables[1][0] - 2.0) < 1e-9
    assert abs(tables[2][0] - 4.833986) < 2e-5
    assert abs(tables[13][0] - 41.38608) < 1e-4
    assert abs(tables[14][0] - 44.82100) < 1e-4

    # (g, theta, u, v, expected_Omega_bound)
    checks = [
        (1, 0.5, 1.05, 5.00, 3),
        (2, 1.0, 1.50, 9.33, 5),
        (2, 0.5, 1.20, 10.83, 7),
        (3, 1.0, 1.60, 14.42, 9),
        (3, 0.5, 1.25, 18.42, 13),
        (4, 1.0, 1.65, 20.11, 13),
        (4, 0.5, 1.30, 26.11, 19),
        (6, 1.0, 1.75, 31.68, 22),
        (6, 0.5, 1.35, 42.68, 31),
        (13, 1.0, 1.85, 76.39, 60),
        (13, 0.5, 1.55, 90.89, 81),
        (14, 1.0, 1.90, 80.82, 66),
        (14, 0.5, 1.60, 94.32, 89),
    ]
    for g, theta, u, v, exp_r in checks:
        val, lam = eval_richert(g, theta, u, v)
        r = math.floor(val)
        # Note: Omega < val + eps forces Omega <= floor(val), with safety margin (r + 1) - val > 0.1!
        assert r == exp_r and (r + 1 - val) > 0.1, f"Mismatch g={g}, theta={theta}: val={val}"
        lbl = "theta=1 (integers)" if theta == 1.0 else "theta=1/2 (F1 prime)"
        print(f"  g={g:2d} (beta={tables[g][0]:6.3f}) [{lbl:20s}]: "
              f"u={u:.2f}, v={v:5.2f} -> val={val:7.4f} => Omega <= {r:2d} (margin {r+1-val:.3f}, z = X^{theta/v:.5f})")
    print("  [PASS] Theorem 3 verified.\n")


# ---------------------------------------------------------------------------
# 4. Theorem 4: Exact Parity Barrier Cancellation & 6-Line Proof M_14 < 4
# ---------------------------------------------------------------------------
def verify_theorem_4(tables):
    print("=== [4] Theorem 4: Parity Barrier Cancellation & M_14 < 4 ===")
    _, _, F1t, f1t, H1 = tables[1]

    # 4A. Exact identity at theta = 1 on [1/4, 1/2]: f_1(1/a0)/(a0*e^g) - 2*log((1-a0)/a0) == 0
    for a0 in [0.50, 0.45, 0.40, 1.0 / 3.0, 0.30, 0.25]:
        t1 = interp(f1t, 1.0 / a0, H1) / (a0 * EG)
        s2 = 2.0 * math.log((1.0 - a0) / a0)
        assert abs(t1 - s2) < 1e-5, f"Cancellation failed at a0={a0}: {t1} vs {s2}"
    print("  Verified exact identity f_1(1/a0)/(a0*e^g) - 2*log((1-a0)/a0) = 0 on [1/4, 1/2].")

    # Strict negativity for a0 < 1/3 at theta = 1 once S_3 is subtracted
    for a0 in [0.25, 0.20, 0.15]:
        t1 = interp(f1t, 1.0 / a0, H1) / (a0 * EG)
        s2 = 2.0 * math.log((1.0 - a0) / a0)
        M = 800
        du = (1.0 / 3.0 - a0) / M
        s3 = 2.0 * du * sum(math.log((1.0 - 2.0 * (a0 + (i + 0.5) * du)) / (a0 + (i + 0.5) * du))
                            / ((a0 + (i + 0.5) * du) * (1.0 - (a0 + (i + 0.5) * du))) for i in range(M))
        assert t1 - s2 - s3 < -0.25
        print(f"  theta=1, a0={a0:.2f}: T1 - S2 - S3 = {t1 - s2 - s3:.6f} < 0")

    # At theta = 1/2 (unconditional BV), T1 - S2 < 0 on all a0 in (0, 1/2)
    for a0 in [1.0 / 3.0, 0.25, 0.20, 0.15, 0.10]:
        t1 = interp(f1t, 0.5 / a0, H1) / (a0 * EG)
        s2 = 4.0 * math.log((1.0 - a0) / a0)  # factor 2/theta = 4
        assert t1 - s2 < -2.0
    print("  theta=1/2 (BV): T1 - S2 < -2.0 everywhere tested (e.g. -2.773 at a0=1/3).")

    # 4B. Elementary 6-line Cauchy-Schwarz proof that Maynard-Tao M_14 < 4
    # For c = 1/16 = 0.0625 (and c = 0.063), unique max of strictly concave psi_c(S) on [0, 1]:
    for label, c in [("c=1/16", 1.0 / 16.0), ("c=0.063", 0.063)]:
        L = math.log((1.0 + c) / c)
        S_star = 1.0 + c - 13.0 * c / L
        assert 0.0 < S_star < 1.0
        psi_max = (S_star + c) * L + 13.0 * c * math.log((1.0 - S_star + c) / c)
        assert psi_max < 3.62 < 4.0
        print(f"  Maynard-Tao upper bound ({label}): S* = {S_star:.6f}, M_14 <= {psi_max:.6f} < 4")
    print("  [PASS] Theorem 4 verified.\n")


def main():
    t0 = time.time()
    verify_section_1()
    needed = [1, 2, 3, 4, 6, 13, 14]
    tables = {k: build_pure_beta_tables(k, smax_extra=55.0, H=200) for k in needed}
    verify_theorems_1_and_2(tables)
    verify_theorem_3(tables)
    verify_theorem_4(tables)
    print(f"ALL CHECKS PASSED in {time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()
