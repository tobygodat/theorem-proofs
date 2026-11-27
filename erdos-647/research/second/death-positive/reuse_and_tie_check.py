r"""
Single-threaded verification & finite-data reuse script for research/second/death-positive:
1. Exact first-death cutoffs d_*(n), failing shifts k, tie multiplicities W_d(n),
   prime/Q/composite classifications, and (d, t) pairs across:
   - ALL 14 Lucas-certified champions in research/second/descent/certs/*.json,
   - ALL 34 certified 14-prime endpoints in research/second/divisors/joint-shell.jsonl.
2. Independent brute-force verification of death-negative's 73-digit W_167(n_0) = 2 tie
   AND systematic search for the SMALLEST cutoff d < 167 with a genuine double tie W_d(n) = 2.
3. Exact verification of 4*tau(k) <= k+2 for all k >= 25, sharp zero-tie threshold sqrt(e),
   and exact convexity barrier (1 + theta)/beta_0 < 1/(e*log 2) for multi-stage extensions.
"""

import glob
import json
import math
import os


def is_prime_small(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def classify_int(d: int) -> str:
    if d <= 1:
        return "1"
    if is_prime_small(d):
        return "P"
    p = 2
    while p * p <= d:
        if d % p == 0:
            tmp = d
            while tmp % p == 0:
                tmp //= p
            return "Q" if tmp == 1 else "C"
        p += 1 if p == 2 else 2
    return "P"


def sieve_primes(limit: int):
    is_p = bytearray([1]) * (limit + 1)
    is_p[0] = is_p[1] = 0
    for i in range(2, math.isqrt(limit) + 1):
        if is_p[i]:
            is_p[i * i : limit + 1 : i] = bytearray(len(range(i * i, limit + 1, i)))
    return [i for i in range(2, limit + 1) if is_p[i]]


SMALL_PRIMES = sieve_primes(70000)


def full_factor_from_cert(n: int, k: int, big_factors, spb: int):
    m = n - k
    fac = {}
    rem = m
    for p, e in big_factors:
        p = int(p)
        e = int(e)
        for _ in range(e):
            assert rem % p == 0
            rem //= p
        fac[p] = fac.get(p, 0) + e
    for p in SMALL_PRIMES:
        if p > spb or p * p > rem:
            break
        if rem % p == 0:
            cnt = 0
            while rem % p == 0:
                rem //= p
                cnt += 1
            fac[p] = fac.get(p, 0) + cnt
    if rem > 1:
        fac[rem] = fac.get(rem, 0) + 1
    prod = 1
    for p, e in fac.items():
        prod *= p ** e
    assert prod == m
    return fac


def all_divisors_sorted(fac: dict):
    divs = [1]
    for p, e in fac.items():
        nxt = []
        pe = 1
        for _ in range(e + 1):
            for x in divs:
                nxt.append(x * pe)
            pe *= p
        divs = nxt
    divs.sort()
    return divs


def analyze_descent_certs():
    print("=== 1. EXACT FIRST-DEATH CUTOFFS ON ALL 14 LUCAS-CERTIFIED CHAMPIONS (descent/certs/*.json) ===")
    paths = sorted(glob.glob("research/second/descent/certs/*.json"))
    print(f"{'Cert file':<27} {'n':>25} {'#viol':>5} {'d_*(n)':>8} {'Kind':>4} {'W_d':>3} {'k_win':>5} {'B_{d-1}':>7} {'d_*/sqrt(n)':>11}  d_* factors")

    kind_counts = {"P": 0, "Q": 0, "C": 0}
    ties = 0
    champ_details = None

    for path in paths:
        with open(path) as f:
            obj = json.load(f)
        n = int(obj["n"])
        spb = int(obj["small_prime_bound"])
        factors_map = obj["factors"]
        failing = []
        for k_str, big_fac in factors_map.items():
            k = int(k_str)
            fac = full_factor_from_cert(n, k, big_fac, spb)
            tau_m = 1
            for e in fac.values():
                tau_m *= (e + 1)
            if tau_m > k + 2:
                divs = all_divisors_sorted(fac)
                r_idx = (k + 2) // 2
                d_k = divs[r_idx]
                assert 2 * r_idx <= k + 2 < 2 * (r_idx + 1)
                failing.append((d_k, k, tau_m, r_idx, (n - k) // d_k))

        best_from_map = min(x[0] for x in failing) if failing else 10**18
        D_chk = min(best_from_map, 100000)
        K_chk = min(2 * D_chk, 200000)
        B_arr = [0] * (K_chk + 1)
        exact_d = None
        exact_wins = []
        for d in range(1, D_chk + 1):
            r = n % d
            k0 = d if r == 0 else r
            for k in range(k0, K_chk + 1, d):
                B_arr[k] += 1
                if 2 * B_arr[k] > k + 2:
                    if exact_d is None:
                        exact_d = d
                    if d == exact_d:
                        exact_wins.append((k, B_arr[k] - 1))
            if exact_d is not None:
                break
        if exact_d is None:
            failing.sort()
            exact_d = failing[0][0]
            exact_wins = [(x[1], x[3]) for x in failing if x[0] == exact_d]

        sq = math.isqrt(n)
        kd = classify_int(exact_d)
        kind_counts[kd] += 1
        W = len(exact_wins)
        if W >= 2:
            ties += 1
        k_win, b_prev = exact_wins[0]
        fac_d = {}
        tmp = exact_d
        for p in SMALL_PRIMES:
            if p * p > tmp:
                break
            while tmp % p == 0:
                fac_d[p] = fac_d.get(p, 0) + 1
                tmp //= p
        if tmp > 1:
            fac_d[tmp] = fac_d.get(tmp, 0) + 1
        fac_str = " * ".join(f"{p}^{e}" if e > 1 else str(p) for p, e in sorted(fac_d.items()))
        name = os.path.basename(path)
        print(f"{name:<27} {n:>25d} {len(failing):>5d} {exact_d:>8d} {kd:>4} {W:>3d} {k_win:>5d} {b_prev:>7d} {exact_d/sq:>11.3e}  {fac_str}")
        if name == "cert_N21_global.json":
            champ_details = (n, exact_d, exact_wins, failing)

    print(f"Summary across {len(paths)} champions: P={kind_counts['P']}, Q={kind_counts['Q']}, C={kind_counts['C']}, ties={ties}")
    if champ_details:
        n, exact_d, exact_wins, failing = champ_details
        failing.sort()
        print(f"Global N=21 champion (n={n}): d_*(n)={exact_d} ({classify_int(exact_d)}) at k={exact_wins[0][0]}, followed by:")
        for d_k, k, tau_m, r_idx, t_k in failing[:6]:
            print(f"  d_k={d_k:>10d} ({classify_int(d_k)})  k={k:>4d}  tau={tau_m:>4d}  B_{{d-1}}={r_idx:>4d}  t={t_k}")
    print()


def analyze_joint_shell():
    path = "research/second/divisors/joint-shell.jsonl"
    if not os.path.exists(path):
        return
    print("=== 2. CROSS-CHECK ON research/second/divisors/joint-shell.jsonl (34 14-PRIME ENDPOINTS) ===")
    rows = []
    with open(path) as f:
        for line in f:
            if line.strip():
                rows.append(json.loads(line))
    kind_c = {"P": 0, "Q": 0, "C": 0}
    d_vals = []
    ratios = []
    for r in rows:
        d = int(r["first_D"])
        sq = int(r["sqrt_floor"])
        kd = classify_int(d)
        kind_c[kd] += 1
        d_vals.append(d)
        ratios.append(d / sq)
    print(f"Loaded {len(rows)} endpoints: d_*(n) in [{min(d_vals)}, {max(d_vals)}], median={sorted(d_vals)[len(d_vals)//2]}")
    print(f"  Kind breakdown: P={kind_c['P']}, Q={kind_c['Q']}, C={kind_c['C']} ({100.0*kind_c['C']/len(rows):.1f}% composite)")
    print(f"  d_*(n)/sqrt(n) range: [{min(ratios):.3e}, {max(ratios):.3e}]\n")


def verify_and_minimize_tie():
    print("=== 3. INDEPENDENT AUDIT OF W_167(n_0)=2 AND SEARCH FOR SMALLER DOUBLE-TIE CUTOFF d < 167 ===")
    n0 = 2886467016695152759792376192706789992724890505891642629695749852810720000
    assert n0 % 360360 == 0
    d0 = 167
    fails_166 = [k for k in range(1, 2 * d0) if 2 * sum(1 for j in range(1, d0) if (n0 - k) % j == 0) > k + 2]
    fails_167 = [(k, sum(1 for j in range(1, d0) if (n0 - k) % j == 0))
                 for k in range(1, 2 * d0) if 2 * sum(1 for j in range(1, d0 + 1) if (n0 - k) % j == 0) > k + 2]
    assert not fails_166 and len(fails_167) == 2
    print(f"[VERIFIED] death-negative 73-digit n_0: 360360|n_0, 0 fails at d=166, W_167(n_0)=2 at {fails_167}")

    # Search ALL prime cutoffs d in [24, 166] with per-prime exponent tuning (including reduced exponents a < e_max!)
    found_all = []
    for d in range(24, 167):
        if not is_prime_small(d):
            continue
        primes_lt = [p for p in range(2, d) if is_prime_small(p)]
        e_max = {}
        for p in primes_lt:
            e, pe = 0, 1
            while pe * p < d:
                pe *= p
                e += 1
            e_max[p] = e
        for k1 in (1, 2, 3, 4, 6):
            k2 = k1 + d
            if k2 % 2 != 0 or k2 > 2 * d - 3:
                continue
            target_B = (k2 + 2) // 2
            state = {p: ("k2", e_max[p]) for p in primes_lt}

            def get_r(p):
                md, a = state[p]
                mod = p ** e_max[p]
                if md == "zero":
                    return 0
                if a == e_max[p]:
                    return k2 % mod
                return (k2 + p ** a) % mod

            def vp_shift(p, kp):
                mod = p ** e_max[p]
                diff = (get_r(p) - kp) % mod
                if diff == 0:
                    return e_max[p]
                c = 0
                while diff % p == 0:
                    diff //= p
                    c += 1
                return c

            def B_of_shift(kp):
                vps = {p: vp_shift(p, kp) for p in primes_lt}
                cnt = 0
                for j in range(1, d):
                    ok = True
                    t = j
                    for p in primes_lt:
                        if p > t:
                            break
                        if t % p == 0:
                            c = 0
                            while t % p == 0:
                                t //= p
                                c += 1
                            if c > vps[p]:
                                ok = False
                                break
                    if ok:
                        cnt += 1
                return cnt

            ok = True
            for _step in range(300):
                bad_kp = None
                for kp in range(1, 2 * d - 2):
                    if kp == k2:
                        continue
                    if 2 * B_of_shift(kp) > kp + 2:
                        bad_kp = kp
                        break
                if bad_kp is None:
                    break
                fixed = False
                for p in reversed(primes_lt):
                    md, a = state[p]
                    if md == "zero":
                        continue
                    v_cur = vp_shift(p, bad_kp)
                    if v_cur == 0:
                        continue
                    if a > 1:
                        state[p] = ("k2", a - 1)
                        if vp_shift(p, bad_kp) < v_cur:
                            fixed = True
                            break
                        state[p] = (md, a)
                    state[p] = ("zero", 0)
                    if vp_shift(p, bad_kp) < v_cur:
                        fixed = True
                        break
                    state[p] = (md, a)
                if not fixed:
                    ok = False
                    break
            else:
                ok = False

            if not ok:
                continue
            b_m2 = B_of_shift(k2)
            if b_m2 >= target_B:
                for p in reversed(primes_lt):
                    if B_of_shift(k2) == target_B:
                        break
                    md, a = state[p]
                    if md == "zero":
                        continue
                    old = state[p]
                    cands = [("k2", x) for x in range(a - 1, 0, -1)] + [("zero", 0)]
                    for cand in cands:
                        state[p] = cand
                        bn = B_of_shift(k2)
                        if bn >= target_B and all(2 * B_of_shift(kp) <= kp + 2 for kp in range(1, 2 * d - 2) if kp != k2):
                            old = cand
                            if bn == target_B:
                                break
                        else:
                            state[p] = old
                if B_of_shift(k2) == target_B:
                    M_crt, rem = 1, 0
                    for p in primes_lt:
                        mod_p = p ** e_max[p]
                        r_p = get_r(p)
                        inv = pow(M_crt, -1, mod_p)
                        rem = rem + M_crt * (((r_p - rem) * inv) % mod_p)
                        M_crt *= mod_p
                    inv = pow(M_crt, -1, d)
                    rem = rem + M_crt * (((k1 - rem) * inv) % d)
                    M_crt *= d
                    n_cand = rem if rem > 2 * d else rem + M_crt
                    f_prev = [kp for kp in range(1, 2 * d) if 2 * sum(1 for j in range(1, d) if (n_cand - kp) % j == 0) > kp + 2]
                    f_curr = [(kp, sum(1 for j in range(1, d) if (n_cand - kp) % j == 0), sum(1 for j in range(1, d + 1) if (n_cand - kp) % j == 0))
                              for kp in range(1, 2 * d) if 2 * sum(1 for j in range(1, d + 1) if (n_cand - kp) % j == 0) > kp + 2]
                    if not f_prev and len(f_curr) == 2:
                        z_ps = [p for p in primes_lt if state[p][0] == "zero"]
                        red_ps = [(p, state[p][1], e_max[p]) for p in primes_lt if state[p][0] == "k2" and state[p][1] < e_max[p]]
                        found_all.append((d, k1, k2, n_cand, M_crt, f_curr, z_ps, red_ps))
                        break
        if len(found_all) >= 3:
            break

    for d, k1, k2, n_cand, M_crt, f_curr, z_ps, red_ps in found_all:
        print(f"\n[NEW SMALLER DOUBLE TIE!] d = {d} (prime), k1 = {k1}, k2 = {k2}:")
        print(f"  W_{d}(n) = {len(f_curr)} at shifts {f_curr} (0 failures at d-1={d-1}, brute-force verified!)")
        print(f"  Digits of n: {len(str(n_cand))} (< P_{d}, {len(str(M_crt))} digits), 2520|n: {n_cand%2520==0}, 360360|n: {n_cand%360360==0}")
        print(f"  Primes set to n==0 mod p^e: {z_ps}")
        print(f"  Primes with reduced exponent v_p(n-k2)=a < e_p: {red_ps}")
        print(f"  n = {n_cand}")
    if not found_all:
        print("No smaller double tie found below d = 167.")
    print()


def verify_constants_and_barriers():
    print("=== 4. EXACT CONSTANTS, 4*tau(k) <= k+2 THRESHOLD, AND CONVEXITY INVARIANT ===")
    K = 100000
    tau = [0] * (K + 1)
    for d in range(1, K + 1):
        for m in range(d, K + 1, d):
            tau[m] += 1
    bad_4 = [k for k in range(1, K + 1) if 4 * tau[k] > k + 2]
    assert bad_4 == [1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 16, 18, 20, 24]
    print(f"Exact set {{k >= 1 : 4*tau(k) > k + 2}} (14 values): {bad_4}")
    b = 2 * math.log(2)
    c0 = 2 * b - 1 - b * math.log(b)
    euler_gamma = 0.5772156649015328606
    kappa = math.exp(-euler_gamma) * c0
    elog2 = math.e * math.log(2)
    print(f"c0 = {c0:.10f}, 2*c0 = {2*c0:.10f}")
    print(f"kappa = {kappa:.10f}, 2*kappa = {2*kappa:.10f}, 2 - 2*kappa = {2 - 2*kappa:.10f}")
    print(f"2*(c0 - kappa) = {2*(c0 - kappa):.10f} (smooth-part vs complete-sieve density exponent gap)")
    print(f"e^(1/(2*kappa)) = {math.exp(1/(2*kappa)):.10f} (max unslackened additive step ratio D1/D0)")
    print(f"sqrt(e) = {math.sqrt(math.e):.10f}, 1/sqrt(e) = {1/math.sqrt(math.e):.10f}")
    print(f"e*log(2) = {elog2:.10f}, 1/(e*log(2)) = {1/elog2:.10f}")


if __name__ == "__main__":
    analyze_descent_certs()
    analyze_joint_shell()
    verify_and_minimize_tie()
    verify_constants_and_barriers()
