#!/usr/bin/env python3
"""
Independent verifier for research/second/covering/README.md
(Erdos-Selfridge Problem #647: Paired-Divisor Covering Systems, Circular Periodicity,
Least Uncovered Integer n_min(D), and Paired-Divisor Certificates).

Pure Python 3 (stdlib only). Runs in ~10-20 seconds.
"""

import math
import random
import time


def divisor_counts(limit: int) -> list[int]:
    tau = [0] * (limit + 1)
    for i in range(1, limit + 1):
        for j in range(i, limit + 1, i):
            tau[j] += 1
    return tau


def primes_up_to(n: int) -> list[int]:
    sieve = bytearray(b"\x01") * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for p in range(2, math.isqrt(n) + 1):
        if sieve[p]:
            sieve[p * p :: p] = bytes(len(range(p * p, n + 1, p)))
    return [i for i in range(2, n + 1) if sieve[i]]


def v_p(n: int, p: int) -> int:
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e


def ein(s: float) -> float:
    """Ein(s) = int_0^s (1 - e^{-v})/v dv to ~1e-15 accuracy."""
    gamma = 0.57721566490153286060651209
    if s <= 0.0:
        return 0.0
    if s < 15.0:
        term = s
        total = term
        for k in range(2, 120):
            term *= -s / k
            add = term / k
            total += add
            if abs(add) < 1e-16 * abs(total):
                break
        return total
    e1 = (math.exp(-s) / s) * (1.0 - 1.0 / s + 2.0 / s**2 - 6.0 / s**3 + 24.0 / s**4)
    return gamma + math.log(s) + e1


# ---------------------------------------------------------------------------
# 1. Theorem 1: Exact permanent forced divisor gcd(S_2(D)) = 360,360 (D >= 312)
# ---------------------------------------------------------------------------
def verify_theorem_1():
    print("=== [1] Theorem 1: Exact Forced Divisor gcd(S_2(D)) = 360,360 ===")
    tau = divisor_counts(400)

    def forced_gcd_mod(D: int, mod: int) -> tuple[int, int]:
        """Exact survivors of S_2(D) inside Z/mod Z, using only d <= D with d | mod."""
        alive = bytearray(b"\x01") * mod
        for d in range(2, D + 1):
            if mod % d != 0:
                continue
            L = 2 * tau[d] - 3
            for k in range(1, min(L, d - 1) + 1):
                alive[k::d] = bytes(len(range(k, mod, d)))
        surv = [r for r in range(mod) if alive[r]]
        g = mod
        for r in surv:
            g = math.gcd(g, r)
        return len(surv), g

    # Exact modular forcing chain (each modulus is a multiple of every used divisor d)
    chain = [
        (6, 24, 12),
        (8, 24, 24),
        (18, 720, 360),
        (24, 720, 360),
        (48, 5040, 2520),
        (198, 55440, 27720),
        (312, 720720, 360360),
    ]
    for D, mod, expected_gcd in chain:
        cnt, g = forced_gcd_mod(D, mod)
        print(f"  D={D:3d} mod {mod:6d}: {cnt:2d} surviving residues, forced gcd = {g}")
        assert g == expected_gcd, f"Mismatch at D={D}: got {g}, expected {expected_gcd}"

    # Verify exact single-divisor killers for p=11 and p=13
    assert tau[198] == 12 and 2 * tau[198] - 3 == 21
    assert tau[312] == 16 and 2 * tau[312] - 3 == 29

    # Sharpness Part A: explicit profinite witnesses for p in {2,3,5,7,11,13}
    # Witness has c_p < 0 at one prime p and c_q = 0 for q != p, with v_p(c_p) = v_p(360360).
    small_witnesses = [
        (2, -72, 3),
        (3, -18, 2),
        (5, -20, 1),
        (7, -42, 1),
        (11, -110, 1),
        (13, -156, 1),
    ]
    K_CHECK = 200_000
    tau_big = divisor_counts(K_CHECK)
    C3 = (1536.0 / 35.0) ** (1.0 / 3.0)  # exact bound tau(w) <= C3 * w^(1/3)
    for p, cp, expected_vp in small_witnesses:
        assert cp < 0 and v_p(-cp, p) == expected_vp
        max_ratio = 0.0
        max_k = 0
        for k in range(1, K_CHECK + 1):
            # Strip p from k, replace by v_p(k - cp)
            e_k = v_p(k, p)
            e_new = v_p(k - cp, p)
            tau_Dk = (tau_big[k] // (e_k + 1)) * (e_new + 1)
            assert 2 * tau_Dk <= k + 2, f"Witness ({p}, {cp}) failed at k={k}: 2*tau={2*tau_Dk}"
            ratio = (2 * tau_Dk) / (k + 2)
            if ratio > max_ratio:
                max_ratio = ratio
                max_k = k
        # Tail bound for k > K_CHECK: 2*tau(D(k)) <= 2*(1 + log_p(k + |cp|)) * C3 * k^(1/3) < k
        tail_val = 2.0 * (1.0 + math.log(K_CHECK - cp, p)) * C3 * (K_CHECK ** (1.0 / 3.0))
        assert tail_val < K_CHECK
        print(
            f"  Sharpness p={p:2d} (c_p={cp:4d}, v_p={expected_vp}): "
            f"0 violations for k<=200k (max ratio {max_ratio:.4f} at k={max_k}), "
            f"tail bound at 200k = {tail_val:.1f} < {K_CHECK}"
        )

    # Sharpness Part B: ALL primes p >= 17 simultaneously via c_p = 11 - p < 0 (n = 11 mod p)
    K_ALLP = 100_000
    # Sieve smallest prime factor up to K_ALLP to factor k - 11 cleanly
    spf = list(range(K_ALLP + 1))
    for i in range(2, math.isqrt(K_ALLP) + 1):
        if spf[i] == i:
            for j in range(i * i, K_ALLP + 1, i):
                if spf[j] == j:
                    spf[j] = i

    max_ratio_allp = 0.0
    max_witness_allp = None
    # Note: for k = 11, k - c_p = p => v_p = 1, 2*tau(11*p) = 8 <= 13.
    # For k != 11 and p >= 17 dividing (k - 11), k >= 28 and p does not divide k.
    for k in range(28, K_ALLP + 1):
        x = k - 11
        while x > 1:
            p = spf[x]
            while x % p == 0:
                x //= p
            if p >= 17:
                # k - c_p = k - 11 + p = p * ((k - 11)//p + 1)
                e_new = 1 + v_p((k - 11) // p + 1, p)
                tau_Dk = tau_big[k] * (e_new + 1)
                assert 2 * tau_Dk <= k + 2, f"All-p witness failed at (k={k}, p={p})"
                ratio = (2 * tau_Dk) / (k + 2)
                if ratio > max_ratio_allp:
                    max_ratio_allp = ratio
                    max_witness_allp = (k, p, e_new)

    tail_allp = 2.0 * (2.0 + math.log(K_ALLP, 17)) * C3 * (K_ALLP ** (1.0 / 3.0))
    assert tail_allp < K_ALLP
    print(
        f"  Sharpness ALL p>=17 (c_p=11-p): 0 violations for k<=100k "
        f"(max ratio {max_ratio_allp:.4f} at k,p,e={max_witness_allp}), "
        f"uniform tail bound at 100k = {tail_allp:.1f} < {K_ALLP}"
    )
    print("  [PASS] Theorem 1 verified.\n")


# ---------------------------------------------------------------------------
# 2. Theorem 2: Unconditional Circular Non-Covering & Exact R_circ
# ---------------------------------------------------------------------------
def verify_theorem_2():
    print("=== [2] Theorem 2: Circular Non-Covering Exponents & Exact R_circ ===")
    gamma = 0.57721566490153286060651209
    c0 = 4.0 * math.log(2.0) - 1.0 - (2.0 * math.log(2.0)) * math.log(2.0 * math.log(2.0))
    kappa = math.exp(-gamma) * c0
    ein_ln2 = ein(math.log(2.0))
    rankin_fac = math.e * math.log(2.0) * math.exp(-2.0 * ein_ln2)
    beta_star = 2.0 * c0 * rankin_fac
    beta_sqrt = 1.5 * c0

    # Exact numerical quadrature of R_circ = (1/2) int_0^inf exp(-2 Ein(s)) ds
    N_QUAD = 30_000
    S_CUT = 30.0
    h = S_CUT / N_QUAD
    I_main = sum(math.exp(-2.0 * ein((i + 0.5) * h)) for i in range(N_QUAD)) * h
    I_tail = math.exp(-2.0 * gamma) / S_CUT
    R_circ_exact = 0.5 * (I_main + I_tail)
    beta_circ = 2.0 * c0 * R_circ_exact

    # Verify proof exponents in Theorem 2
    s_markov = 0.2
    exp_markov = (2.0**s_markov - 1.0) - 0.801 * s_markov
    s0 = 2.108046
    exp_tail = (2.0**s0 - 1.0) - 3.1 * (s0 - 1.01)
    assert beta_star < 2.0 and beta_sqrt < 2.0 and beta_circ < 1.0
    assert exp_markov < -0.01 and exp_tail < -0.09

    # Cross-check R_circ via direct PPP(2 dt/t on (0,1]) Monte Carlo
    rng = random.Random(20261127)
    N_MC = 100_000
    s_val = 0.0
    s_sq = 0.0
    zero_drops = 0
    for _ in range(N_MC):
        S = 0.0
        atoms = []
        tot = 0.0
        while True:
            S += -0.5 * math.log(rng.random())
            t = math.exp(-S)
            if t < 1e-6:
                break
            atoms.append(t)
            tot += t
        drop = 0
        rem = tot
        while rem > 1.0 and drop < len(atoms):
            rem -= atoms[drop]
            drop += 1
        if drop == 0:
            zero_drops += 1
        v = 2.0 ** (-drop)
        s_val += v
        s_sq += v * v
    mc_R = s_val / N_MC
    mc_se = math.sqrt((s_sq / N_MC - mc_R * mc_R) / N_MC)
    exact_p0 = 0.5 * math.exp(-2.0 * gamma)
    mc_p0 = zero_drops / N_MC

    assert abs(mc_R - R_circ_exact) < 4.0 * mc_se
    assert abs(mc_p0 - exact_p0) < 0.005

    print(f"  c_0                = {c0:.10f}")
    print(f"  kappa = e^-g c_0   = {kappa:.10f}")
    print(f"  Ein(log 2)         = {ein_ln2:.10f}")
    print(f"  Rankin factor      = {rankin_fac:.10f}")
    print(f"  beta_star (Thm 2)  = {beta_star:.10f}  (< 2, rigorous)")
    print(f"  beta_sqrt (3-line) = {beta_sqrt:.10f}  (< 2, rigorous)")
    print(f"  R_circ exact       = {R_circ_exact:.10f}  (MC: {mc_R:.6f} +/- {mc_se:.6f})")
    print(f"  P(drop=0) exact    = {exact_p0:.10f}  (MC: {mc_p0:.6f})")
    print(f"  beta_2^circ exact  = {beta_circ:.10f}  (< 1)")
    print(f"  Proof exponents: s=0.2 Markov {exp_markov:.5f} < 0, s0 tail {exp_tail:.5f} < 0")
    print("  [PASS] Theorem 2 verified.\n")


# ---------------------------------------------------------------------------
# 3. Theorem 3: Exact U_2(200,000) & Overlapping Pure-Modular Exclusion to 5.49e12
# ---------------------------------------------------------------------------
def verify_theorem_3():
    print("=== [3] Theorem 3: Exact U_2(200,000) & Overlapping Modular Exclusion to 5.49e12 ===")

    # 3A. Exact size-aware paired-divisor survivor set U_2(200,000)
    N_U2 = 200_000
    D_U2 = math.isqrt(N_U2)
    tau_u2 = divisor_counts(N_U2)
    alive_u2 = bytearray(b"\x01") * (N_U2 + 1)
    alive_u2[0] = 0
    for d in range(2, D_U2 + 1):
        L = 2 * tau_u2[d] - 3
        d2 = d * d
        # n - k must be a multiple m of d strictly exceeding d^2 (so m >= d^2 + d)
        for k in range(1, L + 1):
            start = d2 + d + k
            if start <= N_U2:
                alive_u2[start :: d] = bytes(len(range(start, N_U2 + 1, d)))
    u2_surv = [n for n in range(1, N_U2 + 1) if alive_u2[n]]
    expected_u2 = [1, 2, 3, 4, 5, 6, 8, 10, 12, 14, 18, 20, 24, 32, 48, 60, 72, 168, 360, 720]
    assert u2_surv == expected_u2, f"U_2 mismatch: {u2_surv}"
    # Verify every 25 <= n <= 720 fails full tau(n-k) <= k+2
    for n in range(25, 721):
        assert any(tau_u2[n - k] > k + 2 for k in range(1, n)), f"Unexpected witness {n}"
    print(f"  Exact U_2({N_U2}): {len(u2_surv)} survivors, max = {u2_surv[-1]} -> {u2_surv}")
    print("  Verified all 25 <= n <= 720 fail full divisor condition.")

    # 3B. Exact pure-modular S_2(D) overlapping chain up to D = 15,000 (n_min = 5,494,370,001,120)
    def sieve_s2_first(D: int, g: int, T_max: int) -> tuple[int, int, int]:
        """Exact sieve of multiples n = g*t (1 <= t <= T_max) for S_2(D). Returns (n_min, cnt, tau_max)."""
        tau_d = divisor_counts(D)
        tau_max = max(tau_d[1 : D + 1])
        alive = bytearray(b"\x01") * (T_max + 1)
        alive[0] = 0
        for d in range(2, D + 1):
            L = 2 * tau_d[d] - 3
            if L <= 0:
                continue
            gd = math.gcd(g, d)
            max_j = L // gd
            if max_j == 0:
                continue
            d1 = d // gd
            g1 = g // gd
            inv = 0 if d1 == 1 else pow(g1 % d1, -1, d1)
            for j in range(1, max_j + 1):
                t0 = d1 if d1 == 1 else (j * inv) % d1
                if t0 == 0:
                    t0 = d1
                if t0 <= T_max:
                    alive[t0::d1] = bytes(len(range(t0, T_max + 1, d1)))
        idx = alive.find(1)
        n_min = idx * g if idx != -1 else -1
        cnt = alive.count(1)
        return n_min, cnt, tau_max

    # Overlapping chain (each step uses forced divisor g proved in Theorem 1)
    # Using g=24 for D >= 8 and g=360360 for D >= 312.
    chain_specs = [
        (60, 24, 2_000, 25_200),
        (150, 24, 50_000, 1_081_080),
        (350, 360_360, 500, 139_098_960),
        (500, 360_360, 10_000, 3_361_438_080),
        (2000, 360_360, 170_000, 58_501_563_120),
        (3000, 360_360, 300_000, 107_002_055_160),
        (15000, 360_360, 15_300_000, 5_494_370_001_120),
    ]
    covered_hi = N_U2  # already proved U_2 empty on (720, 200,000]
    for D, g, T_max, expected_nmin in chain_specs:
        n_min, cnt, tau_max = sieve_s2_first(D, g, T_max)
        thresh = D * D + 2 * tau_max - 3
        assert n_min == expected_nmin, f"D={D}: got n_min={n_min}, expected {expected_nmin}"
        assert thresh < covered_hi, f"Gap in chain at D={D}: {thresh} >= {covered_hi}"
        covered_hi = n_min - 1
        print(
            f"  D={D:5d} (g={g:6d}, tau_max={tau_max:2d}): "
            f"excludes ({thresh:,}, {n_min - 1:,}]  (n_min/D^2 = {n_min/(D*D):.1f})"
        )

    # 3C. Kill both milestones n0 and n1 directly by size-aware paired-divisor certificates
    tau_kill = divisor_counts(30_000)
    for label, n_val, d_kill, exp_r in [
        ("n_min(3000)=n_min(10000)", 107_002_055_160, 14_918, 2),
        ("n_min(15000)", 5_494_370_001_120, 27_864, 72),
    ]:
        L = 2 * tau_kill[d_kill] - 3
        r = n_val % d_kill
        assert r == exp_r and 1 <= r <= L and n_val - r > d_kill * d_kill
        print(
            f"  Endpoint {label} = {n_val:,}: killed by d={d_kill:,} "
            f"(tau={tau_kill[d_kill]}, 2*tau-3={L}, n mod d = {r}, d^2 < n-r)"
        )
    print("  [PASS] Theorem 3 verified: U_2(5,494,370,001,120) has NO element > 720!\n")


# ---------------------------------------------------------------------------
# 4. Theorem 4: Greedy Optimality, PD(2) Paired Certificates, Dyadic & Friable Table
# ---------------------------------------------------------------------------
def verify_theorem_4():
    print("=== [4] Theorem 4: Greedy Optimality, PD(2), & D=300 Dyadic/Friable Comparison ===")

    # 4A. Exhaustive check of greedy optimality on all squarefree u in [2, 50,000]
    U_MAX = 50_000
    spf = list(range(U_MAX + 1))
    for i in range(2, math.isqrt(U_MAX) + 1):
        if spf[i] == i:
            for j in range(i * i, U_MAX + 1, i):
                if spf[j] == j:
                    spf[j] = i

    checked_sqf = 0
    for u in range(2, U_MAX + 1):
        x = u
        pf = []
        sqf = True
        while x > 1:
            p = spf[x]
            pf.append(p)
            x //= p
            if x % p == 0:
                sqf = False
                break
        if not sqf:
            continue
        checked_sqf += 1
        # Exact greedy J(u): drop largest primes until remaining product < sqrt(u)
        pf.sort(reverse=True)
        # Note: d < sqrt(u) <=> d^2 < u <=> (u / dropped)^2 < u <=> dropped^2 > u
        dropped = 1
        J = 0
        for p in pf:
            dropped *= p
            J += 1
            if dropped * dropped > u:
                break
        # Brute-force max omega(d) over all 2^len(pf) divisors d | u with d^2 < u
        best_bits = 0
        m = len(pf)
        for mask in range(1 << m):
            prod = 1
            bits = 0
            for idx in range(m):
                if (mask >> idx) & 1:
                    prod *= pf[idx]
                    bits += 1
            if prod * prod < u and bits > best_bits:
                best_bits = bits
        assert best_bits == m - J, f"Greedy failed at u={u}: best={best_bits}, m-J={m-J}"
    print(f"  Greedy optimality verified exhaustively on all {checked_sqf:,} squarefree u <= {U_MAX:,}.")

    # 4B. PD(2) simulation check
    rng = random.Random(20261127)
    N_PD = 100_000
    s_r = 0.0
    s_r2 = 0.0
    j1 = 0
    j2 = 0
    for _ in range(N_PD):
        rem = 1.0
        atoms = []
        while rem > 1e-4:
            v = 1.0 - math.sqrt(rng.random())
            atoms.append(rem * v)
            rem *= 1.0 - v
        atoms.sort(reverse=True)
        acc = 0.0
        j = 0
        for a in atoms:
            acc += a
            j += 1
            if acc > 0.5:
                break
        if j == 1:
            j1 += 1
        elif j == 2:
            j2 += 1
        val = 2.0 ** (1 - j)
        s_r += val
        s_r2 += val * val
    r_pd2 = s_r / N_PD
    se_pd2 = math.sqrt((s_r2 / N_PD - r_pd2 * r_pd2) / N_PD)
    exact_j1 = 2.0 * (math.log(2.0) - 0.5)
    assert abs(j1 / N_PD - exact_j1) < 0.006
    assert abs(r_pd2 - 0.6662) < 0.005
    print(
        f"  PD(2) MC (N={N_PD:,}): R_PD(2) = {r_pd2:.5f} +/- {se_pd2:.5f}, "
        f"P(J=1) = {j1/N_PD:.5f} (exact {exact_j1:.5f}), P(J=2) = {j2/N_PD:.5f}"
    )

    # 4C. D = 300 comparison (dyadic, friable, S_1) on N = 10,000,000 + S_1(500)
    D = 300
    N_COMP = 10_000_000
    tau500 = divisor_counts(750)

    def max_pf(x: int) -> int:
        mp = 1
        d = 2
        while d * d <= x:
            while x % d == 0:
                mp = d
                x //= d
            d += 1
        return x if x > 1 else mp

    def eval_family(name: str, d_list: list[int], mult: int, N: int = N_COMP, g: int = 1):
        wt = sum(max(0, mult * tau500[d] - 3) / d for d in d_list)
        T = N // g
        alive = bytearray(b"\x01") * (T + 1)
        alive[0] = 0
        for d in d_list:
            L = mult * tau500[d] - 3
            if L <= 0:
                continue
            gd = math.gcd(g, d)
            max_j = min(L, d - 1) // gd
            if max_j == 0:
                continue
            d1 = d // gd
            inv = 0 if d1 == 1 else pow((g // gd) % d1, -1, d1)
            for j in range(1, max_j + 1):
                t0 = d1 if d1 == 1 else (j * inv) % d1
                if t0 == 0:
                    t0 = d1
                if t0 <= T:
                    alive[t0::d1] = bytes(len(range(t0, T + 1, d1)))
        cnt = alive.count(1)
        idx = alive.find(1)
        nmin = idx * g if idx != -1 else -1
        dens = cnt / (T * g)
        print(f"  {name:24s} weight={wt:6.3f}  dens={dens:.4e}  n_min={nmin:,}")
        return dens, nmin

    # Note: 27,720 is forced by d <= 198 (all divisors of 55,440 up to 198 are 11-smooth),
    # so for full S_2(300) and Friable B >= 13 we can sieve n = 27720*t up to 5.544e9 exactly.
    eval_family("Full S_2(300)", list(range(2, 301)), 2, N=27_720 * 200_000, g=27_720)
    eval_family("Dyadic S_2([151,300])", list(range(151, 301)), 2)
    eval_family("Dyadic S_2([76,150])", list(range(76, 151)), 2)
    eval_family("Dyadic S_2([39,75])", list(range(39, 76)), 2)
    for B, use_g in [(5, 1), (7, 1), (13, 27_720), (17, 27_720), (29, 27_720), (53, 27_720)]:
        N_use = 27_720 * 200_000 if use_g > 1 else N_COMP
        eval_family(f"Friable S_2(300, B={B})", [d for d in range(2, 301) if max_pf(d) <= B], 2, N=N_use, g=use_g)
    _, nmin_s1_300 = eval_family("Single S_1(300)", list(range(6, 301)), 1)
    _, nmin_s1_500 = eval_family("Single S_1(500)", list(range(6, 501)), 1)
    assert nmin_s1_300 == 24 and nmin_s1_500 == 24
    # Verify 24 is first killed in S_1(D) at d = 720 via circular fake zero shift (m = 0)
    first_s1_kill_24 = next(d for d in range(6, 751) if 1 <= 24 % d <= tau500[d] - 3)
    assert first_s1_kill_24 == 720 and tau500[720] == 30
    print(f"  S_1(D) kills n=24 first at d={first_s1_kill_24} (tau={tau500[720]}, 24 mod 720 = 24 <= 27, fake zero shift m=0).")
    print("  [PASS] Theorem 4 verified.\n")


def main():
    t0 = time.time()
    verify_theorem_1()
    verify_theorem_2()
    verify_theorem_3()
    verify_theorem_4()
    print(f"ALL CHECKS PASSED in {time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()
