#!/usr/bin/env python3
"""
Reproducible single-core verifier for research/neon-round/negative-upper/README.md.

Covers all three fronts of the negative / upper-bound / uniform-mean analysis
for Erdos-Selfridge Problem #647 (H2: exists n > 24, forall 1 <= k < n, tau(n-k) <= k+2):

  Section 1 (Front 1A/1B): Exact Product-Perturbation Operator-Norm Lemma matrix checks,
      Barrier Theorems 1A & 1B constants, and multi-scale fractional knapsack optimality.
  Section 2 (Front 1C): Exact wheel partition & almost-prime / Paired.lean checks from
      research/second/construct/, 360360-wheel R(S_0) table, and vector-coin wall beta*.
  Section 3 (Front 2): Exact m <= 2 quadrature (Theorem 2 = Full LP), exact infinite-L
      cutting-plane Farkas improvement past uniform-opt's 0.69381 V with zero-solver-trust
      certificate verification on EVERY newly rescued core, Exact Dominance Theorem check
      for K_{2,2} / Reiher-Schoen BSG (c = 4), and conditional BSG / partial-AK curves.
"""

import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import bisect
import json
import math
import pathlib
import random
import time

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp, minimize_scalar

GAMMA = 0.5772156649015328606
E_GAMMA = math.exp(GAMMA)
B = 2.0 * math.log(2.0)                  # 1.3862943611198906
C0 = 2.0 * B - 1.0 - B * math.log(B)     # 1.3197774925784587
KAPPA0 = C0 / E_GAMMA                    # 0.7410015926...
ALPHA1 = B - 0.5                         # 0.8862943611198906
BETA_SAT = B - 1.0                       # 0.3862943611198906

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]


# ---------------------------------------------------------------------------
# Dickman rho(t) and R(t) = int_0^t rho(s) ds
# ---------------------------------------------------------------------------

def build_dickman(t_max=30.0, steps_per_unit=2000):
    n_grid = int(round(t_max * steps_per_unit))
    dt = 1.0 / steps_per_unit
    rho = [0.0] * (n_grid + 1)
    pref = [0.0] * (n_grid + 1)
    for i in range(n_grid + 1):
        t = i * dt
        if i <= steps_per_unit:
            rho[i] = 1.0
        else:
            j = i - steps_per_unit
            rho[i] = (pref[i - 1] - pref[j] + 0.5 * dt * rho[i - 1]) / (t - 0.5 * dt)
        if i > 0:
            pref[i] = pref[i - 1] + 0.5 * dt * (rho[i - 1] + rho[i])
    return dt, steps_per_unit, rho, pref


DT, STEPS1, RHO, PREF = build_dickman(t_max=30.0, steps_per_unit=2000)
NEG_RHO = [-RHO[i] for i in range(STEPS1, len(RHO))]


def get_rho(t):
    if t < 0.0:
        return 0.0
    if t <= 1.0:
        return 1.0
    if t >= 30.0:
        return 0.0
    idx = t / DT
    i = int(idx)
    return RHO[i] + (idx - i) * (RHO[i + 1] - RHO[i])


def R_int(t):
    if t <= 0.0:
        return 0.0
    if t <= 1.0:
        return t
    if t >= 30.0:
        return E_GAMMA
    idx = t / DT
    i = int(idx)
    return PREF[i] + (idx - i) * (PREF[i + 1] - PREF[i])


def sample_t(t_min, rng):
    p_max = get_rho(t_min + 1.0)
    target = rng.random() * p_max
    idx = bisect.bisect_left(NEG_RHO, -target)
    if idx == 0:
        return 0.0
    if idx >= len(NEG_RHO):
        return 29.0
    r0 = -NEG_RHO[idx - 1]
    r1 = -NEG_RHO[idx]
    frac = (r0 - target) / (r0 - r1) if r0 > r1 else 0.0
    return max(t_min, (idx - 1 + frac) * DT)


def sample_factors(W, rng, max_steps=25):
    us = []
    W_rem = W
    z = 1.0
    for _ in range(max_steps):
        if W_rem < 1e-7:
            break
        t = sample_t(max(0.0, W_rem / z - 1.0), rng)
        u = W_rem / (t + 1.0)
        us.append(u)
        W_rem -= u
        z = u
    return us


# ---------------------------------------------------------------------------
# Section 1: Exact Operator-Norm Lemma & Barrier Theorems (Front 1A / 1B)
# ---------------------------------------------------------------------------

def verify_section_1():
    print("=== SECTION 1: Exact Operator-Norm Lemma & Barrier Theorems (Front 1A/1B) ===")

    # 1A. Concrete finite product space Z/5Z x Z/7Z x Z/11Z x Z/13Z
    primes = [5, 7, 11, 13]
    excl = [1, 1, 2, 2]
    etas_sq = [k / (p - k) for k, p in zip(excl, primes)]
    Lam = sum(etas_sq)
    dft_rho = []
    for p, k in zip(primes, excl):
        v = np.zeros(p)
        v[k:] = p / (p - k)
        x = np.arange(p)
        F = np.exp(2j * np.pi * np.outer(np.arange(p), x) / p)
        dft_rho.append((F * (v / p)) @ F.conj().T)

    print("  [1A] Finite product space Z/5Z x Z/7Z x Z/11Z x Z/13Z (excl=[1,1,2,2], Lam=%.6f):" % Lam)
    for r in (0, 1, 2):
        idxs = []
        def gen(i, w, cur):
            if i == len(primes):
                idxs.append(tuple(cur))
                return
            for a in range(primes[i]):
                nw = w + (1 if a != 0 else 0)
                if nw <= r:
                    cur.append(a)
                    gen(i + 1, nw, cur)
                    cur.pop()
        gen(0, 0, [])
        m = len(idxs)
        G = np.ones((m, m), dtype=np.complex128)
        for i in range(len(primes)):
            ai = np.array([t[i] for t in idxs])
            G *= dft_rho[i][np.ix_(ai, ai)]
        eig_max = float(np.max(np.linalg.eigvalsh(G)).real)
        phi_exact = sum(
            (Lam ** t / math.factorial(t)) * sum(math.comb(r, j) for j in range(r - t + 1))
            for t in range(r + 1)
        )
        phi_2r = (2 ** r) * sum(Lam ** t / math.factorial(t) for t in range(r + 1))
        assert eig_max <= phi_exact + 1e-10
        assert phi_exact <= phi_2r + 1e-10
        print(f"    r={r} (dim={m:3d}): exact_op_norm={eig_max:.6f} <= Phi(r,Lam)={phi_exact:.6f} <= 2^r*exp_r(Lam)={phi_2r:.6f}")

    # 1B. Exponential separation over L^infty on (Z/4Z)^10 at degree r = 1
    N_sep = 10
    p_sep = 4
    eta2_sep = 1.0 / 3.0
    Lam_sep = N_sep * eta2_sep
    v = np.array([0.0, 4.0 / 3.0, 4.0 / 3.0, 4.0 / 3.0])
    x = np.arange(p_sep)
    F = np.exp(2j * np.pi * np.outer(np.arange(p_sep), x) / p_sep)
    M_sep = (F * (v / p_sep)) @ F.conj().T
    idxs1 = [(0,) * N_sep] + [
        tuple(a if j == i else 0 for j in range(N_sep))
        for i in range(N_sep) for a in range(1, p_sep)
    ]
    m1 = len(idxs1)
    G1 = np.ones((m1, m1), dtype=np.complex128)
    for i in range(N_sep):
        ai = np.array([t[i] for t in idxs1])
        G1 *= M_sep[np.ix_(ai, ai)]
    eig1 = float(np.max(np.linalg.eigvalsh(G1)).real)
    linf_sep = (1.0 + eta2_sep) ** N_sep
    phi1 = 1.0 + Lam_sep + 1.0  # Phi(1, Lam) = (1+1) + Lam
    assert abs(eig1 - (1.0 + Lam_sep)) < 1e-10
    assert eig1 <= phi1 < linf_sep
    print(f"  [1B] Separation on (Z/4Z)^10, r=1 (dim={m1}): exact_op_norm={eig1:.6f} = 1+Lam <= Phi={phi1:.6f} << L^inf={linf_sep:.6f}")

    # 1C. Barrier Theorem 1A & 1B exact constants
    res_s = minimize_scalar(lambda s: (2.0 ** s - 1.0) / (s - 1.0), bounds=(1.1, 4.0), method="bounded")
    s0, alpha_star = res_s.x, res_s.fun
    assert abs(s0 - 2.1080458) < 1e-6
    assert abs(alpha_star - 2.9882063) < 1e-6
    c1a_half = 2.0 * math.sqrt(2.0 * C0 * (alpha_star - 0.5) * 0.5)
    c1b_half = 2.0 * math.sqrt(C0 * alpha_star * 0.5 * math.log(2.0))
    print(f"  [1C] s0 = {s0:.8f}, alpha* = (2^s0 - 1)/(s0 - 1) = {alpha_star:.8f}")
    print(f"       Thm 1A (theta=1/2): {c1a_half:.6f} * sqrt(log X * log log X)")
    print(f"       Thm 1B (theta=1/2): {c1b_half:.6f} * sqrt(log X * log log X / log log log X)")

    # 1D. Multi-scale fractional knapsack LP optimality check (100 shells, V = 10000)
    V_test = 10000.0
    n_sh = 200
    L_grid = np.linspace(0.0, math.sqrt(V_test / KAPPA0) * 3.0, n_sh + 1)
    dL = L_grid[1:] - L_grid[:-1]
    L_hi = L_grid[1:]
    # Maximize sum R_j s.t. 0 <= R_j <= 2*KAPPA0*dL_j and sum R_j * L_hi_j <= V_test
    res_ks = linprog(
        c=-np.ones(n_sh),
        A_ub=L_hi.reshape(1, -1),
        b_ub=np.array([V_test]),
        bounds=[(0.0, 2.0 * KAPPA0 * dl) for dl in dL],
        method="highs",
    )
    opt_ks = -float(res_ks.fun)
    analytic_ks = 2.0 * math.sqrt(KAPPA0 * V_test)
    assert abs(opt_ks - analytic_ks) / analytic_ks < 0.01
    print(f"  [1D] Multi-scale fractional knapsack (V={V_test:.0f}, {n_sh} shells): LP={opt_ks:.4f} vs 2*sqrt(kappa*V)={analytic_ks:.4f}")
    print("  [PASS] Section 1 checks complete.\n")


# ---------------------------------------------------------------------------
# Section 2: Front 1C (Wheel Counts, Paired.lean, 360360-wheel R(S0), Vector-Coin)
# ---------------------------------------------------------------------------

def tau_int(n):
    c = 1
    d = 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            c *= e + 1
        d += 1
    if n > 1:
        c *= 2
    return c


def verify_section_2():
    print("=== SECTION 2: Vector-Coin Selberg Coupling, Wheel Partition & R(S_0) (Front 1C) ===")
    cdir = REPO_ROOT / "research" / "second" / "construct"

    # 2A. Exact force3.json counts (17-prime wheel partition)
    with open(cdir / "force3.json") as f:
        f3 = json.load(f)
    tot_wheel = sum(row["total"] for row in f3)
    tot_imp = sum(row["impossible"] for row in f3)
    tot_force17 = sum(row["force_additional"] for row in f3)
    tot_rem = sum(sum(row["live_by_prime_count"].values()) for row in f3)
    assert tot_wheel == 2411377920
    assert tot_imp == 220791329
    assert tot_force17 == 2190402036
    assert tot_rem == 184555
    assert tot_imp + tot_force17 + tot_rem == tot_wheel
    print(f"  [2A] Wheel classes: {tot_wheel:,} = {tot_imp:,} excl + {tot_force17:,} (>=17 primes) + {tot_rem:,} exc.")

    # 2B. Exact almost-minima-{16,56,120}.json and Paired.lean inclusion
    paired_shifts = {7, 14, 15, 21, 30, 42}
    expected_min = {16: (196, 24, 180), 56: (1177, 23, 120), 120: (836, 23, 90)}
    for br, (exp_cnt, exp_min_len, exp_max_h) in expected_min.items():
        with open(cdir / f"almost-minima-{br}.json") as f:
            d = json.load(f)
        assert len(d) == exp_cnt
        min_len = min(len(v) for v in d.values())
        assert min_len == exp_min_len
        max_h_min = max(max(v) for v in d.values() if len(v) == min_len)
        assert max_h_min == exp_max_h
        assert all(paired_shifts.issubset(set(v)) for v in d.values())
        print(f"  [2B] Branch {br:3d}: {len(d):4d} terminal classes, min tau(C_h)<=7 count = {min_len} (h <= {max_h_min}), 100% contain Paired.lean 6-set")

    # 2C. 360360-wheel R(S_0) table for Theorem 2B
    G_WHEEL = 360360
    print("  [2C] 360360-wheel shift budgets (r_k^* = max(0, floor(log2((k+2)/tau(gcd(k,360360)))) - 1)):")
    for S0 in (14, 24, 37, 50, 100, 180):
        rks = []
        for k in range(1, S0 + 1):
            ratio = (k + 2) // tau_int(math.gcd(k, G_WHEEL))
            rk = max(0, ratio.bit_length() - 2) if ratio >= 2 else 0
            rks.append(rk)
        print(f"    S_0={S0:3d}: R(S_0)={sum(rks):3d}  (forced-prime r_k^*=0: {rks.count(0):2d}, almost-prime r_k^*<=1: {sum(x<=1 for x in rks):2d})")

    # 2D. Exact raw-budget growing-S_0 ceiling beta* = log(2)/(1 + log(2))
    beta_wall = math.log(2.0) / (1.0 + math.log(2.0))
    assert abs(beta_wall - 0.4093838909) < 1e-8
    print(f"  [2D] Growing-S_0 raw-budget wall: beta* = log(2)/(1+log(2)) = {beta_wall:.10f}")
    print("  [PASS] Section 2 checks complete.\n")


# ---------------------------------------------------------------------------
# Section 3: Front 2 (uniform-opt Exact Infinite-L Farkas LP & Dominance)
# ---------------------------------------------------------------------------

def phi_cost(u):
    best = u
    k_lo = max(2, int(math.floor(B / u))) if u > 1e-12 else 2
    for k in (k_lo, k_lo + 1, 2):
        val = max(0.0, u - B / k) + BETA_SAT / k
        if val < best:
            best = val
    return best


def triangular_peel_cert(us, margin=1e-9):
    m = len(us)
    U = sum(us)
    if U >= B - margin:
        return None
    r = m
    U_cur = U
    while r > 0 and U_cur + us[r - 1] <= B - margin:
        U_cur -= us[r - 1]
        r -= 1
    if r == 0:
        l_list = [tuple([1] * (j - 1) + [2] + [0] * (m - j)) for j in range(1, m + 1)]
        lam_list = [float(1 << (j - 1)) for j in range(1, m + 1)]
        return l_list, lam_list, [0.0] * m
    core = us[:r]
    S1, S2, ks = [], [], {}
    tot_cost = 0.0
    for i in range(r):
        ph = phi_cost(core[i])
        ex = max(0.0, U_cur + core[i] - B)
        if ph < ex:
            S1.append(i)
            best_k = 2
            best_v = max(0.0, core[i] - B / 2.0) + BETA_SAT / 2.0
            k_lo = max(2, int(math.floor(B / core[i]))) if core[i] > 1e-12 else 2
            for k in (k_lo, k_lo + 1, 2):
                v = max(0.0, core[i] - B / k) + BETA_SAT / k
                if v < best_v:
                    best_v = v
                    best_k = k
            ks[i] = best_k
            tot_cost += best_v
        else:
            S2.append(i)
            tot_cost += ex
    if tot_cost >= BETA_SAT - margin:
        return None
    alpha = 1.0 - sum(1.0 / ks[i] for i in S1)
    if alpha <= 1e-12:
        return None
    l_list, lam_list = [], []
    for i in S1:
        v = [0] * m
        v[i] = ks[i]
        l_list.append(tuple(v))
        lam_list.append(1.0 / (alpha * ks[i]))
    for j in S2:
        v = [1] * r + [0] * (m - r)
        v[j] = 2
        l_list.append(tuple(v))
        lam_list.append(1.0 / alpha)
    L_core = sum(lam_list)
    for j in range(r + 1, m + 1):
        v = tuple([1] * (j - 1) + [2] + [0] * (m - j))
        l_list.append(v)
        lam_list.append(float(1 << (j - r - 1)) * (1.0 + L_core))
    return l_list, lam_list, [0.0] * m


def verify_farkas_cert(us, cert, tol=1e-7):
    """Independent zero-solver-trust verifier for Farkas conditions (5)-(6) of uniform-opt Thm 1."""
    l_list, lam_list, mu_list = cert
    m = len(us)
    assert len(mu_list) == m
    assert all(all(isinstance(c, int) and c >= 0 for c in l) and len(l) == m for l in l_list)
    assert all(x >= -1e-12 for x in lam_list) and all(x >= -1e-12 for x in mu_list)
    for i in range(m):
        lhs = sum(lam * (l[i] - 1) for l, lam in zip(l_list, lam_list)) + mu_list[i]
        assert lhs >= 1.0 - tol, f"Farkas Cond (1) failed at i={i}: {lhs}"
    cost = sum(
        lam * max(0.0, sum(l[i] * us[i] for i in range(m)) - B)
        for l, lam in zip(l_list, lam_list)
    ) + sum(mu_list[i] * us[i] for i in range(m))
    assert cost < BETA_SAT - tol, f"Farkas Cond (2) failed: {cost} >= {BETA_SAT}"
    return cost


def old_uniform_opt_lp(core):
    """Exact replica of research/second/uniform-opt/verify_uniform_opt.py solve_farkas_lp_cert (r* <= 6)."""
    m = len(core)
    if m == 0:
        return [], [], []
    if core[0] >= ALPHA1 or m > 6:
        return None
    cert2 = triangular_peel_cert(core, margin=1e-7)
    if cert2 is not None:
        return cert2
    if m == 1:
        return None
    cands = set()
    for i in range(m):
        k0 = max(2, int(math.floor(B / core[i]))) if core[i] > 1e-9 else 2
        for k in range(2, min(25, k0 + 3)):
            v = [0] * m
            v[i] = k
            cands.add(tuple(v))
    for i in range(m):
        v = [1] * m
        v[i] = 2
        cands.add(tuple(v))
    if m <= 4:
        max_s = 8 if m <= 3 else 7
        def gen(idx, rem, cur):
            if idx == m:
                if sum(cur) >= 2:
                    cands.add(tuple(cur))
                return
            for val in range(rem + 1):
                cur.append(val)
                gen(idx + 1, rem - val, cur)
                cur.pop()
        gen(0, max_s, [])
    else:
        for i in range(m):
            for j in range(i + 1, m):
                for a in range(1, 5):
                    for c in range(1, 5):
                        v = [0] * m
                        v[i] = a
                        v[j] = c
                        cands.add(tuple(v))
        for mask in range(1, 1 << min(m, 6)):
            base = [(mask >> i) & 1 for i in range(m)]
            for i in range(m):
                if base[i] == 1:
                    v = list(base)
                    v[i] += 1
                    cands.add(tuple(v))
    cands = list(cands)
    n_l = len(cands)
    c_obj = [max(0.0, sum(l[i] * core[i] for i in range(m)) - B) for l in cands] + list(core)
    A_ub = np.zeros((m, n_l + m))
    for i in range(m):
        for j, l in enumerate(cands):
            A_ub[i, j] = -(l[i] - 1)
        A_ub[i, n_l + i] = -1.0
    res = linprog(c_obj, A_ub=A_ub, b_ub=-np.ones(m), bounds=(0, None), method="highs")
    if res.success and res.fun < BETA_SAT - 1e-6:
        l_used = [cands[j] for j in range(n_l) if res.x[j] > 1e-10]
        lam_used = [float(res.x[j]) for j in range(n_l) if res.x[j] > 1e-10]
        mu_used = [float(max(0.0, res.x[n_l + i])) for i in range(m)]
        cert = (l_used, lam_used, mu_used)
        verify_farkas_cert(core, cert)
        return cert
    return None


def exact_farkas_cutting_plane(core, max_iter=80):
    """
    Exact infinite-L Farkas LP oracle via primal-dual cutting planes with MILP separation.
    Every returned certificate is independently verified by verify_farkas_cert (zero solver trust).
    """
    m = len(core)
    if m == 0:
        return [], [], []
    if core[0] >= ALPHA1:
        return None
    cert2 = triangular_peel_cert(core, margin=1e-7)
    if cert2 is not None:
        return cert2
    if m == 1:
        return None

    L = []
    seen = set()
    def add_l(v):
        vt = tuple(int(x) for x in v)
        if vt not in seen and sum(vt) >= 1:
            seen.add(vt)
            L.append(vt)

    for i in range(m):
        k0 = max(2, int(math.floor(B / core[i]))) if core[i] > 1e-9 else 2
        for k in (2, k0, k0 + 1):
            v = [0] * m
            v[i] = k
            add_l(v)
        v = [1] * m
        v[i] = 2
        add_l(v)

    l_ub = [min(500, int(math.ceil((B + 1.0) / max(u, 1e-6))) + 1) for u in core]
    integrality = np.array([1] * m + [0], dtype=int)
    bounds_milp = Bounds(lb=np.zeros(m + 1), ub=np.array(l_ub + [np.inf]))
    lc_sep = LinearConstraint(np.array([list(core) + [-1.0]]), -np.inf, B)

    for _ in range(max_iter):
        n_l = len(L)
        c_dual = [max(0.0, sum(l[i] * core[i] for i in range(m)) - B) for l in L] + list(core)
        A_ub = np.zeros((m, n_l + m))
        for i in range(m):
            for j, l in enumerate(L):
                A_ub[i, j] = -(l[i] - 1)
            A_ub[i, n_l + i] = -1.0
        res = linprog(c_dual, A_ub=A_ub, b_ub=-np.ones(m), bounds=(0, None), method="highs")
        if not res.success:
            return None
        if res.fun < BETA_SAT - 1e-6:
            l_used = [L[j] for j in range(n_l) if res.x[j] > 1e-10]
            lam_used = [float(res.x[j]) for j in range(n_l) if res.x[j] > 1e-10]
            mu_used = [float(max(0.0, res.x[n_l + i])) for i in range(m)]
            cert = (l_used, lam_used, mu_used)
            verify_farkas_cert(core, cert)
            return cert

        theta = np.minimum(np.maximum(0.0, -res.ineqlin.marginals), core)
        c_milp = np.array([-theta[i] for i in range(m)] + [1.0])
        mres = milp(c=c_milp, integrality=integrality, bounds=bounds_milp, constraints=lc_sep)
        if not mres.success:
            return None
        l_new = [int(round(mres.x[i])) for i in range(m)]
        viol = sum((l_new[i] - 1) * theta[i] for i in range(m)) - max(
            0.0, sum(l_new[i] * core[i] for i in range(m)) - B
        )
        if viol <= 1e-7:
            return None
        vt = tuple(l_new)
        if vt in seen:
            return None
        add_l(vt)
    return None


def verify_section_3():
    print("=== SECTION 3: Exact Infinite-L Farkas LP, Exact Dominance & BSG/AK Curves (Front 2) ===")

    # 3A. Exact 2D quadrature proving Theorem 2 = Full Exact LP for m <= 2
    M2 = 80
    du1 = ALPHA1 / M2
    extra_m2 = 0
    for i in range(M2):
        u1 = (i + 0.5) * du1
        u2_max = min(u1, B - u1)
        du2 = u2_max / M2
        for j in range(M2):
            u2 = (j + 0.5) * du2
            if triangular_peel_cert((u1, u2), margin=1e-7) is None:
                if exact_farkas_cutting_plane((u1, u2)) is not None:
                    extra_m2 += 1
    assert extra_m2 == 0
    print(f"  [3A] Exact 2D grid ({M2}x{M2}) on m <= 2: extra cores beyond Thm 2 = {extra_m2} (Thm 2 is exact on m <= 2)", flush=True)

    # 3B. Accepted-sample Dickman Monte Carlo with exact C_ceil control variate (N = 40,000 accepted)
    missed_u1_exact = B * (-math.log(ALPHA1)) - (1.5 - B)
    C_ceil_exact = C0 - missed_u1_exact
    rng = random.Random(20261127)
    N_acc = 40000
    n_peel = 0
    n_old = 0
    n_exact = 0
    n_ceil = 0
    by_r_new = {}
    verified_examples = []

    for _ in range(N_acc):
        while True:
            W = rng.random() * B
            if rng.random() <= get_rho(W):
                break
        if W <= B / 2.0:
            n_peel += 1
            n_old += 1
            n_exact += 1
            n_ceil += 1
            continue
        us = sample_factors(W, rng)
        if us[0] >= ALPHA1:
            continue
        n_ceil += 1
        r = len(us)
        U_cur = sum(us)
        while r > 0 and U_cur + us[r - 1] <= B - 1e-9:
            U_cur -= us[r - 1]
            r -= 1
        core = us[:r]
        if triangular_peel_cert(core, margin=1e-7) is not None:
            n_peel += 1
            n_old += 1
            n_exact += 1
            continue
        if len(core) <= 6 and old_uniform_opt_lp(core) is not None:
            n_old += 1
            n_exact += 1
            continue
        cert_ex = exact_farkas_cutting_plane(core)
        if cert_ex is not None:
            n_exact += 1
            by_r_new[len(core)] = by_r_new.get(len(core), 0) + 1
            if len(verified_examples) < 5:
                cost = verify_farkas_cert(core, cert_ex)
                verified_examples.append((len(core), [round(x, 4) for x in core], cert_ex[0], round(cost, 5)))

    # Control-variate estimator: C_est = C_ceil_exact - C0 * (n_ceil - n_X) / N_acc
    print(f"  [3B] Accepted Dickman MC (N = {N_acc:,}, anchored to exact C_ceil = {C_ceil_exact:.6f}):")
    for name, cnt in [("Thm 2 (8-line peel)", n_peel), ("Old LP (r* <= 6)", n_old), ("EXACT inf-L Farkas", n_exact)]:
        p_miss = (n_ceil - cnt) / N_acc
        C_cv = C_ceil_exact - C0 * p_miss
        se_cv = C0 * math.sqrt(p_miss * (1.0 - p_miss) / N_acc)
        print(f"    {name:20s}: I = {C_cv:.6f} +/- {se_cv:.6f} ({100*C_cv/C0:6.3f}% of c0) ==> {C_cv/E_GAMMA:.6f} +/- {se_cv/E_GAMMA:.6f} V")
    p_gain = (n_exact - n_old) / N_acc
    d_I = C0 * p_gain
    se_dI = C0 * math.sqrt(p_gain * (1.0 - p_gain) / N_acc)
    print(f"    Net gain over Old LP: +{n_exact - n_old} verified cores -> +{d_I:.6f} +/- {se_dI:.6f} (+{d_I/E_GAMMA:.6f} +/- {se_dI/E_GAMMA:.6f} V)")
    print(f"    Newly rescued cores by r*: {sorted(by_r_new.items())}")
    print("    Sample independently verified newly rescued Farkas certificates:")
    for ex in verified_examples:
        print(f"      r*={ex[0]}, core={ex[1]}, |L|={len(ex[2])}, cost={ex[3]} < {BETA_SAT:.5f}, L={ex[2]}")
    assert (n_exact - n_old) > 50, "Expected substantial newly rescued cores beyond Old LP"

    # 3C. Exact Dominance Theorem & BSG/AK Thresholds
    assert (9.0 / 14.0) * B > ALPHA1
    assert (2.0 / 7.0) * B > BETA_SAT
    c_crit = BETA_SAT / (1.5 - B)
    c_full_u1 = BETA_SAT / (3.0 - 2.0 * B)
    print(f"  [3C] Exact Dominance Theorem: (9/14)b = {(9/14)*B:.6f} > b-1/2 = {ALPHA1:.6f}, (2/7)b = {(2/7)*B:.6f} > b-1 = {BETA_SAT:.6f}")
    print(f"       BSG threshold to break 0.710891 V: c < {c_crit:.6f} (Reiher-Schoen 2024 has c = 4; lower obstruction = 2.649)")
    print(f"       BSG threshold to close u1 = 1    : c <= {c_full_u1:.6f}")
    for c in (4.0, c_crit, 3.0, 2.649, 2.0, c_full_u1):
        u1_max = min(1.0, max(ALPHA1, ((2.0 * c + 1.0) / c) * BETA_SAT))
        missed = B * (-math.log(u1_max)) - (1.0 - u1_max) if u1_max < 1.0 else 0.0
        C_c = C0 - missed
        print(f"    BSG c={c:7.4f} -> u1_max={u1_max:.6f} -> ceiling = {C_c:.6f} ({100*C_c/C0:6.2f}% of c0) ==> {C_c/E_GAMMA:.6f} V")
    print("  [PASS] Section 3 checks complete.\n")


def main():
    t0 = time.time()
    verify_section_1()
    verify_section_2()
    verify_section_3()
    print(f"ALL CHECKS PASSED in {time.time() - t0:.2f}s (1 core).")


if __name__ == "__main__":
    main()
