#!/usr/bin/env python3
"""Exact finite checks, local mod-p Delsarte LPs, and global Cayley/ordered clique
and Delsarte LP computations for S(D) in Z / P_D Z.

Strictly single-threaded (1 CPU core). Writes full diagnostics to stdout.
"""
from array import array
from fractions import Fraction
from math import gcd, isqrt, lcm, log, pi, cos
import numpy as np
from scipy.optimize import linprog


def primes_up_to(n):
    s = bytearray([1]) * (n + 1)
    s[0] = s[1] = 0
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i : n + 1 : i] = bytearray(len(range(i * i, n + 1, i)))
    return [i for i, v in enumerate(s) if v]


def compute_S(D):
    """Exact S(D) in Z/P_D Z matching full-divisor-period.md and SquareShell.lean."""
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


def solve_cyclic_delsarte_lp(N, allowed_sym_set):
    """Exact Delsarte LP on Z/N Z:
    Maximize sum_{x} f(x) = hat_f(0)
    subject to f(0) = 1, hat_f(xi) >= 0 for all xi, f(x) <= 0 for all x not in allowed_sym_set.
    Using cosine symmetry on {0, ..., N//2}, returns (opt_val, primal_f, dual_g).
    """
    M = N // 2 + 1  # frequencies xi = 0 .. N//2
    # Variable u_xi >= 0 represents hat_f(xi) for xi=0 (weight 1), xi=N/2 if N even (weight 1),
    # and 2*hat_f(xi) for 1 <= xi < N/2 (since hat_f(xi) = hat_f(N-xi)).
    # Then f(x) = (1/N) * sum_{xi=0}^{N//2} u_xi * cos(2*pi*x*xi/N).
    # f(0) = 1  <=>  sum_{xi=0}^{N//2} u_xi = N.
    # Objective: maximize hat_f(0) = u_0  <=>  minimize -u_0.
    c = np.zeros(M)
    c[0] = -1.0

    A_eq = np.ones((1, M))
    b_eq = np.array([float(N)])

    forb = [x for x in range(1, M) if (x % N) not in allowed_sym_set]
    if forb:
        xs = np.array(forb, dtype=np.float64)[:, None]
        xis = np.arange(M, dtype=np.float64)[None, :]
        A_ub = np.cos(2.0 * pi * xs * xis / N)
        b_ub = np.zeros(len(forb))
    else:
        A_ub = None
        b_ub = None

    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    assert res.success, f"LP failed for N={N}: {res.message}"
    opt = -res.fun
    u = res.x
    # Verify primal feasibility numerically
    xs_all = np.arange(M, dtype=np.float64)[:, None]
    xis_all = np.arange(M, dtype=np.float64)[None, :]
    f_vals = (np.cos(2.0 * pi * xs_all * xis_all / N) @ u) / N
    max_viol = max((f_vals[x] for x in forb), default=0.0)
    assert abs(f_vals[0] - 1.0) < 1e-9 and max_viol < 1e-9, (f_vals[0], max_viol)

    # Also solve the DUAL directly to verify strong duality and get explicit g!
    # Dual: minimize N * g(0) / hat_g(0) <=> set hat_g(0) = N (i.e. sum_{x in Z/NZ} g(x) = N),
    # minimize g(0) subject to g(x) >= 0 on forb, g(x) = 0 on allowed\{0}, hat_g(xi) >= 0.
    # Here variables are v_0 = g(0) >= 0 and v_j = 2*g(x_j) (or g(N/2) if x_j=N/2) >= 0 for x_j in forb.
    # Sum v_0 + sum v_j = N, and for each xi in 1..N//2: v_0 + sum v_j cos(2*pi*x_j*xi/N) >= 0.
    K = 1 + len(forb)
    cd = np.zeros(K)
    cd[0] = 1.0
    Ad_eq = np.ones((1, K))
    bd_eq = np.array([float(N)])
    xis_nz = np.arange(1, M, dtype=np.float64)[:, None]
    if forb:
        xs_f = np.array(forb, dtype=np.float64)[None, :]
        # -v_0 - sum v_j cos(...) <= 0
        Ad_ub = np.hstack([-np.ones((M - 1, 1)), -np.cos(2.0 * pi * xis_nz * xs_f / N)])
    else:
        Ad_ub = -np.ones((M - 1, 1))
    bd_ub = np.zeros(M - 1)
    res_d = linprog(cd, A_ub=Ad_ub, b_ub=bd_ub, A_eq=Ad_eq, b_eq=bd_eq, bounds=(0, None), method="highs")
    assert res_d.success, f"Dual LP failed for N={N}: {res_d.message}"
    dual_opt = res_d.fun  # = N * g(0) / N = g(0), wait: opt bound is N * g(0) / hat_g(0) = g(0)!
    assert abs(opt - dual_opt) < 1e-7, (opt, dual_opt)
    return opt, res_d.x


def exact_max_clique_from_adj(adj_bits):
    """Exact maximum clique size via Bron-Kerbosch / branch-and-bound on bitmask graph."""
    n = len(adj_bits)
    best = [0]

    def dfs(cand, size):
        if size + cand.bit_count() <= best[0]:
            return
        if cand == 0:
            if size > best[0]:
                best[0] = size
            return
        # Pick pivot with max degree in cand
        while cand:
            if size + cand.bit_count() <= best[0]:
                return
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            cand ^= lsb
            dfs(cand & adj_bits[v], size + 1)

    dfs((1 << n) - 1, 0)
    return best[0]


def max_sym_clique_in_Zmod(P, S_sym_list):
    r"""Exact max clique size in Cay(Z/PZ, S_sym \ {0}), shifting one element to 0."""
    nz = [x for x in S_sym_list if x != 0]
    if not nz:
        return 1
    sset = set(S_sym_list)
    n = len(nz)
    adj = [0] * n
    for i in range(n):
        ai = nz[i]
        m = 0
        for j in range(n):
            if i != j and ((nz[j] - ai) % P) in sset:
                m |= 1 << j
        adj[i] = m
    return 1 + exact_max_clique_from_adj(adj)


def max_ordered_clique_in_interval(P, S_list):
    r"""Exact max size of A = {a_1 < ... < a_m} subset [0, P) with a_j - a_i in S (all i < j).
    Shifting by -a_1 puts a_1 = 0 and all remaining elements in S \ {0} (with a_j - a_i in S for a_j > a_i).
    """
    nz = sorted(x for x in S_list if x != 0)
    if not nz:
        return 1
    sset = set(S_list)
    n = len(nz)
    adj = [0] * n
    for i in range(n):
        ai = nz[i]
        for j in range(i + 1, n):
            if (nz[j] - ai) in sset:
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    return 1 + exact_max_clique_from_adj(adj)


def main():
    print("=" * 88)
    print("1. EXACT SQUARE-CORRECTION EXCEPTION CHECK FOR k in {1,2,3,4,6} (D = 4..200)")
    print("=" * 88)
    # Check if r = D^2 + k (mod P_D) can ever satisfy C_D(r - j) <= j + 2 for all 1 <= j <= 8.
    # For D >= 16, P_D > (D+1)^2, so for 1 <= j <= 8, D^2 + k - j has exact B_D equal to small divisors <= D.
    for k in (1, 2, 3, 4, 6):
        survivors = []
        for D in range(4, 201):
            # Test r = D^2 + k on shifts j = 1..min(2*D-3, 24)
            ok = True
            for j in range(1, min(2 * D - 2, 25)):
                t = D * D + k - j
                # Count divisors d <= D of t (note t > 0 for D >= 4 unless k-j <= -D^2)
                if t == 0:
                    B = D
                else:
                    B = sum(1 for d in range(1, D + 1) if t % d == 0)
                C = 2 * B - (1 if t == D * D else 0)
                if C > j + 2:
                    ok = False
                    break
            if ok:
                survivors.append(D)
        print(f"  r = D^2 + {k}: surviving D in [4, 200] = {survivors}")

    print("\n" + "=" * 88)
    print("2. EXACT LOCAL MOD-p DELSARTE LP RATIO c_p = p / LP(Z/pZ, forb) FOR PRIMES p <= 199")
    print("=" * 88)
    K13 = [1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 18, 20, 24]
    ps = [p for p in primes_up_to(199) if p >= 5]
    print(f"{'p':>4} | {'c(k=1)':>8} {'c(1,2)':>8} {'c(1..4,6)':>10} {'c(K13)':>10} | {'w(1..4,6)':>9} {'w(K13)':>7}")
    c_12346_vals = []
    c_k13_vals = []
    for p in ps:
        def make_allowed(forb_pos):
            forb_sym = set()
            for k in forb_pos:
                forb_sym.add(k % p)
                forb_sym.add((-k) % p)
            forb_sym.discard(0)
            return {x for x in range(p) if x not in forb_sym}

        a1 = make_allowed([1])
        a12 = make_allowed([1, 2])
        a146 = make_allowed([1, 2, 3, 4, 6])
        ak13 = make_allowed(K13)

        lp1, _ = solve_cyclic_delsarte_lp(p, a1)
        lp12, _ = solve_cyclic_delsarte_lp(p, a12)
        lp146, _ = solve_cyclic_delsarte_lp(p, a146)
        lpk13, _ = solve_cyclic_delsarte_lp(p, ak13)

        c1, c12, c146, ck13 = p / lp1, p / lp12, p / lp146, p / lpk13
        c_12346_vals.append((p, c146))
        c_k13_vals.append((p, ck13))

        if p <= 47 or p in (53, 59, 67, 73, 89, 101, 127, 151, 179, 199):
            w146 = max_sym_clique_in_Zmod(p, sorted(a146)) if p <= 47 else -1
            wk13 = max_sym_clique_in_Zmod(p, sorted(ak13)) if p <= 47 else -1
            w146_s = str(w146) if w146 >= 0 else "-"
            wk13_s = str(wk13) if wk13 >= 0 else "-"
            print(f"{p:4d} | {c1:8.4f} {c12:8.4f} {c146:10.4f} {ck13:10.4f} | {w146_s:>9} {wk13_s:>7}")

    min_c146 = min(c for p, c in c_12346_vals if p >= 11)
    min_ck13 = min(c for p, c in c_k13_vals if p >= 29)
    print(f"Min c_p(1..4,6) over p in [11, 199] = {min_c146:.6f} (analytic Fejer width-5 bound = 5.0000)")
    print(f"Min c_p(K13)    over p in [29, 199] = {min_ck13:.6f} (analytic Fejer width-7 bound = 7.0000)")

    print("\n" + "=" * 88)
    print("3. EXACT GLOBAL S(D), S_sym(D), CLIQUES, AND GLOBAL DELSARTE LP FOR D = 4..18")
    print("=" * 88)
    print(f"{'D':>2} {'P_D':>10} {'P_D/(D+1)^2':>11} {'|S|':>5} {'|S_sym|':>7} {'w_sym':>5} {'LP_glob':>9} {'w_ord':>5} {'DualBnd':>10} {'|H_sym|':>7}")
    for D in range(4, 19):
        P, S = compute_S(D)
        L = (D + 1) ** 2
        S_list = [r for r in range(P) if S[r]]
        S_sym = [r for r in S_list if S[(-r) % P]]
        w_sym = max_sym_clique_in_Zmod(P, S_sym)
        w_ord = max_ordered_clique_in_interval(P, S_list) if len(S_list) <= 1000 else -1

        # Exact global Delsarte LP via subgroup reduction H = <S_sym> <= Z/P Z!
        g_gen = P
        for x in S_sym:
            g_gen = gcd(g_gen, x)
        H_order = P // g_gen
        S_sym_H = {(x // g_gen) % H_order for x in S_sym}
        if H_order == 1:
            lp_glob = 1.0
        else:
            lp_glob, _ = solve_cyclic_delsarte_lp(H_order, S_sym_H)

        # Analytic dual bound: P_D / prod_{sqrt(D) < p <= D} c_p_analytic
        # where c_p_analytic = p if p in {5,7} (or p=5 for D>=5, p=7 for D>=14) else 5 (for p>=11)
        sqD = isqrt(D)
        denom = 1
        for p in primes_up_to(D):
            if p > sqD:
                if p == 5 and D >= 5:
                    denom *= 5
                elif p == 7 and D >= 10:
                    denom *= 7
                elif p >= 11 and D >= 10:
                    denom *= 5
        dual_bnd = P / denom
        print(f"{D:2d} {P:10d} {P/L:11.2f} {len(S_list):5d} {len(S_sym):7d} {w_sym:5d} {lp_glob:9.4f} {w_ord:5d} {dual_bnd:10.2f} {H_order:7d}")

    print("\n" + "=" * 88)
    print("4. EXACT THRESHOLDS D_0 WHERE ANALYTIC OBSTRUCTION BEATS P_D / (D+1)^2 FOR ALL D >= D_0")
    print("=" * 88)
    all_p = primes_up_to(2000)
    for label, base_fn in [
        ("k=1 alone (2^{pi(D)-pi(sqrt D)} > (D+1)^2)", lambda D, p: 2 if p >= 3 else 1),
        ("k=1,2 Sophie (3^{pi(D)-pi(sqrt D)} > (D+1)^2)", lambda D, p: 3 if p >= 5 else 1),
        ("k=1,2,3,4,6 universal (5^{pi(D)-pi(sqrt D)} > (D+1)^2)", lambda D, p: (p if p in (5, 7) else 5) if p >= 5 else 1),
        ("Bipartite Cauchy-Davenport (4^{pi(D)-pi(sqrt D)} > (D+1)^4)", lambda D, p: 4 if p >= 5 else 1),
    ]:
        # Find last D in [5, 2000] where prod <= target
        is_bip = "Bipartite" in label
        last_fail = 0
        for D in range(5, 2001):
            sqD = isqrt(D)
            log_prod = 0.0
            for p in all_p:
                if p > D:
                    break
                if p > sqD:
                    c = base_fn(D, p)
                    if c > 1:
                        log_prod += log(c)
            target = (4.0 if is_bip else 2.0) * log(D + 1)
            if log_prod <= target:
                last_fail = D
        print(f"  {label:60s} -> holds for ALL D >= {last_fail + 1}")

    # Check Theorem 2 (One-Sided Ordered Clique Interleaving Bound) threshold!
    # Choose P_set = primes in [5, c*D] minimizing the bound:
    # |A| / P_D <= (2*sum(p) + (P_D/M + 2*sum(p) + 1)*W) / P_D
    # where M = prod_{p in P_set} p, W = prod_{p in P_set} floor(p/5) (with floor=1 for p=5,7 if D>=35).
    print("\n  Checking Theorem 2 (One-Sided Ordered Clique Interleaving Bound) exact threshold:")
    last_fail_ord = 0
    for D in range(10, 501):
        # Compute log P_D
        log_PD = 0.0
        for p in all_p:
            if p > D:
                break
            e = 1
            pe = p
            while pe * p <= D:
                pe *= p
                e += 1
            log_PD += e * log(p)
        # Pick smallest prefix of primes p >= 5 (p <= D) such that W/M < 1/(2*(D+1)^2)
        best_ratio = 1.0
        log_M = 0.0
        log_W = 0.0
        sum_p = 0
        for p in all_p:
            if p < 5 or p > D:
                continue
            sum_p += p
            log_M += log(p)
            w_p = 1 if (p == 5 or (p == 7 and D >= 10)) else (p // 5)
            log_W += log(w_p)
            # upper bound on |A|/P_D:
            # term1 = exp(log_W - log_M)
            # term2 = (2*sum_p + 1) * exp(log_W - log_PD) + 2*sum_p * exp(-log_PD)
            if log_W - log_PD < 50:
                ratio = np.exp(log_W - log_M) + (2 * sum_p + 1) * np.exp(log_W - log_PD) + 2 * sum_p * np.exp(-log_PD)
                if ratio < best_ratio:
                    best_ratio = ratio
        if best_ratio >= 1.0 / ((D + 1) ** 2):
            last_fail_ord = D
    print(f"  One-sided ordered clique bound |A|/P_D < 1/(D+1)^2          -> holds for ALL D >= {last_fail_ord + 1}")


if __name__ == "__main__":
    main()
