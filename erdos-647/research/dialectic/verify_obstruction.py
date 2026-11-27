#!/usr/bin/env python3
"""Independent verification script for research/dialectic/obstruction.md."""

import json
import math
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def check_lemma1_and_thm2_sanity() -> None:
    # 1. Lemma 1 finite all-residue sanity check (z1=7, M1=210, Y=50, H=2000)
    M1 = 210
    primes = [2, 3, 5, 7]
    Y, H = 50, 2000
    min_N = min(
        sum(
            1
            for k in range(1, H + 1)
            if (1 << sum(1 for p in primes if (a - k) % p == 0)) * Y > k + 2
        )
        for a in range(M1)
    )
    assert min_N == 130
    print(f"[PASS] Lemma 1 finite check (z1=7, M1=210, Y=50, H=2000): min_a N_a(Y)={min_N}, ratio min_N/(Y log z1)={min_N/(Y*math.log(7)):.4f}.")

    # 2. Theorem 2(2): global x0=1 fails at V=8 (gap (1,36) length 35), while [d*^2, 50000] satisfies G_max <= d*
    N = 50000
    tau = [0] * (N + 1)
    for i in range(1, N + 1):
        for j in range(i, N + 1, i):
            tau[j] += 1
    first_gt8 = next(m for m in range(1, N + 1) if tau[m] > 8)
    assert first_gt8 == 36  # confirms global gap (1,36) has length 35 > d*(8)=12
    for V, dstar in [(4, 4), (6, 6), (8, 12), (10, 12), (12, 24)]:
        assert min(d for d in range(1, 200) if 2 * tau[d] > V) == dstar
        last = dstar * dstar
        max_gap = 0
        for m in range(dstar * dstar + 1, N + 1):
            if tau[m] > V:
                max_gap = max(max_gap, m - last)
                last = m
        assert max_gap <= dstar, f"Gap {max_gap} > {dstar} for V={V}"
    print("[PASS] Theorem 2(2): global x0=1 gap at V=8 is (1,36) len 35; restricted [d*^2, 50000] satisfies G_max <= d* for V in {4,6,8,10,12}.")

    # 3. Theorem 2(3): Q_y = lcm(1..y) fails y-roughness at k=p in (y/2, y], whereas Qtilde_y = lcm(1..y)*prod_{p<=y} p enforces it identically
    y = 20
    Qy = 1
    for k in range(1, y + 1):
        Qy = math.lcm(Qy, k)
    P_y = math.prod([2, 3, 5, 7, 11, 13, 17, 19])
    Qtilde = Qy * P_y
    assert math.gcd(Qy // 19, 19) == 1  # saturated prime p=19 missing from Q_y/19
    for k in range(1, y + 1):
        assert (Qtilde // k) % P_y == 0
        for t in range(1, 100):
            u = (Qtilde // k) * t - 1
            assert math.gcd(u, P_y) == 1
    print("[PASS] Theorem 2(3): verified Qtilde_y = lcm(1..y)*prod_{p<=y} p enforces gcd(u_k(t), P(y))=1 identically for all 1<=k<=y.")


def check_14prime_counterexample() -> None:
    path = ROOT / "research/construction/results/prime_tuple_1.json"
    data = json.loads(path.read_text())
    n = data["n"]
    assert n == 77733076741658784646200
    B = data["small_prime_bound"]
    failures = []
    for k_str, big in data["factors"].items():
        k = int(k_str)
        m = n - k
        t_le41 = 1
        t_mid = 1
        d = 2
        while d * d <= m and d <= B:
            if m % d == 0:
                e = 0
                while m % d == 0:
                    m //= d
                    e += 1
                if d <= 41:
                    t_le41 *= e + 1
                else:
                    t_mid *= e + 1
            d += 1 if d == 2 else 2
        prod_big = 1
        t_big = 1
        for p, e in big:
            prod_big *= p**e
            t_big *= e + 1
        assert prod_big == m, f"Factorization mismatch at k={k}"
        t_tot = t_le41 * t_mid * t_big
        if k == 56:
            assert t_tot == 44 and t_big == 2 and big == [[10844458250789450983, 1]]
        if t_tot > k + 2:
            failures.append((k, t_tot, t_tot - k, t_le41, t_mid, t_big))
    assert len(failures) == 35
    max_ex = max(failures, key=lambda x: x[2])
    assert max_ex[:3] == (120, 448, 328)
    assert max(x[0] for x in failures) == 660
    print("[PASS] 14-prime counterexample n1: 14th prime at k=56 (tau=44<=58), 35 failures, max excess 328 at k=120, final k=660 (tau=768).")


def check_profinite_branches() -> None:
    K = [1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 18, 20, 24]
    N = 200000
    spf = list(range(N + 1))
    for i in range(2, int(N**0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, N + 1, i):
                if spf[j] == j:
                    spf[j] = i
    tau_odd = [1] * (N + 1)
    for k in range(1, N + 1):
        m = k >> ((k & -k).bit_length() - 1)
        t = 1
        while m > 1:
            p = spf[m]
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            t *= e + 1
        tau_odd[k] = t

    for k14, c2 in [(16, 0), (56, -72), (120, -8)]:
        forced = []
        for k in range(1, N + 1):
            e2 = ((k - c2) & -(k - c2)).bit_length() - 1
            tD = (e2 + 1) * tau_odd[k]
            assert 2 * tD <= k + 2, f"2*tau(D(k)) > k+2 at k={k}, c2={c2}"
            if 4 * tD > k + 2:
                forced.append(k)
        assert forced == sorted(K + [k14]), f"Unexpected forced set for c2={c2}: {forced}"
    assert 8 * (16 + 3) < 2 ** (32 / 3)
    print("[PASS] All three profinite 14-prime branches (c2=0,-72,-8): 0 violations of 2*tau(D(k))<=k+2 and exact 14-element forced-prime sets through k=200000 + tail bound.")


def check_revised_section4_and_cert31622() -> None:
    # Step 4 constant check: sum_{j>=0} (j+1)^3 * 2^{-(j+1)} = 26 (not 13), while s0-moment is 6.9166
    s3 = sum((j + 1) ** 3 * 2.0 ** (-j - 1) for j in range(200))
    s_s0 = sum((j + 1) ** 2.108046 * 2.0 ** (-j - 1) for j in range(200))
    assert abs(s3 - 26.0) < 1e-12
    assert abs(s_s0 - 6.91656) < 1e-4

    # Revised Section 4.2 moduli at 10^23
    L23 = math.log(1e23)
    expected = [
        (31, 72201776446800, 1385007473, 46.62),
        (43, 9419588158802421600, 10616, 42.36),
        (49, 3099044504245996706400, 32, 43.02),
    ]
    for y, M_exp, pts_exp, mean_N in expected:
        M = 1
        for k in range(1, y + 1):
            M = math.lcm(M, k)
        assert M == M_exp
        assert int(1e23 // M) == pts_exp
        logM = math.log(M)
        assert (51.44 - mean_N) - logM < -27.0
    sp37 = 2**5 * 3**3 * 5**2 * 7**2 * 11 * 13 * 17 * 19 * 23 * 29 * 31 * 37
    assert sp37 == 37400520199442400

    # Independent verification of cert_31622.json
    cert_path = ROOT / "research/dialectic/cert_31622.json"
    data = json.loads(cert_path.read_text())
    n = data["n"]
    B = data["small_prime_bound"]
    assert n == 31622476433310344181600
    assert n == 845509 * sp37
    K14 = [1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 16, 18, 20, 24]
    fails = []
    tau_map = {}
    for k_str, big in data["factors"].items():
        k = int(k_str)
        m = n - k
        tau = 1
        d = 2
        while d * d <= m and d <= B:
            if m % d == 0:
                e = 0
                while m % d == 0:
                    m //= d
                    e += 1
                tau *= e + 1
            d += 1 if d == 2 else 2
        prod_big = 1
        for p, e in big:
            prod_big *= p**e
            tau *= e + 1
        assert prod_big == m, f"cert_31622 mismatch at k={k}"
        tau_map[k] = tau
        if tau > k + 2:
            fails.append((k, tau, tau - k))
    assert len(fails) == 22
    assert max(fails, key=lambda x: x[2]) == (160, 224, 64)
    assert tau_map[2] == 16 and (n - 2) == 2 * 109 * 2361379 * 61429034198009
    assert tau_map[21] == 16 and tau_map[120] == 64
    k14_pass = [k for k in K14 if tau_map.get(k, 0) <= k + 2]
    assert k14_pass == [1, 6, 18, 24]
    print(f"[PASS] Revised Sec 4.2 moduli & cert_31622: Step4 sum(j+1)^3/2^(j+1)={s3:.0f}, E[(G2+1)^s0]={s_s0:.4f}; n=31622476433310344181600 has N=22, E=64(k=160), k=2 tau=16(F), k=21 tau=16(P), k=120 tau=64(P), K14 pass=4/14.")


def check_fy_and_rigorous_partial_sums() -> None:
    gamma_E = 0.5772156649015328606
    e_neg_g = math.exp(-gamma_E)
    beta0 = 2 * math.log(2)
    c0 = 4 * math.log(2) - 1 - beta0 * math.log(beta0)
    assert abs(c0 - 1.31977749) < 1e-6
    assert abs(e_neg_g * c0 - 0.74100159) < 1e-6

    # Exact f_y(T)/(T log y) at y=500, T=round(500^(2 log 2))=5515
    y = 500
    T = int(round(y**beta0))
    K = 1_500_000
    is_p = [True] * (y + 1)
    is_p[0] = is_p[1] = False
    for i in range(2, int(y**0.5) + 1):
        if is_p[i]:
            for j in range(i * i, y + 1, i):
                is_p[j] = False
    primes = [p for p in range(2, y + 1) if is_p[p]]
    tau_y = [1] * (K + 1)
    for p in primes:
        for k in range(p, K + 1, p):
            m = k // p
            e = 1
            while m % p == 0:
                m //= p
                e += 1
            tau_y[k] *= e + 1
    cnt = sum(1 for k in range(1, K + 1) if tau_y[k] * T > k + 2)
    ratio = cnt / (T * math.log(y))
    assert abs(ratio - 1.73020) < 1e-4
    print(f"[PASS] At y=500, T={T}: exact f_y(T)/(T log y)={ratio:.5f} (e^-gamma * ratio = {e_neg_g*ratio:.5f} vs asymp {e_neg_g*c0:.5f}).")

    # Rigorous exact partial-sum lower bounds (zero tail grid, zero bins, zero valuation cap, zero Poisson approximation)
    cpp_src = r"""
#include <iostream>
#include <vector>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <algorithm>
using namespace std;

int main() {
    const double gamma_E = 0.5772156649015328606;
    const double M_meissel = 0.2614972128476427837554;
    const double alpha = exp(-gamma_E);

    const int PMAX = 20000;
    vector<bool> is_p(PMAX + 1, true);
    is_p[0] = is_p[1] = false;
    for (int i = 2; i * i <= PMAX; ++i)
        if (is_p[i]) for (int j = i * i; j <= PMAX; j += i) is_p[j] = false;

    const long long SEG = 1 << 18;
    vector<uint32_t> tau(SEG);

    vector<pair<int, long long>> cases = {
        {1000, 30000000LL},
        {5000, 30000000LL},
        {15000, 100000000LL},
        {30000, 400000000LL},
    };

    for (auto [l10, K_eval] : cases) {
        double L = l10 * log(10.0);
        int y = max(3, (int)floor(L / (log(L) * log(L))));
        vector<int> primes;
        double sum_1p_y = 0.0, log_M_prim = 0.0, log_M_lcm = 0.0;
        double logK = 3.1 * log(L);
        for (int p = 2; p <= y; ++p) if (is_p[p]) {
            primes.push_back(p);
            sum_1p_y += 1.0 / p;
            log_M_prim += log((double)p);
            log_M_lcm += ((int)floor(logK / log((double)p)) + 1) * log((double)p);
        }
        // Rosser-Schoenfeld (1962) Thm 5 eq (3.20), valid for all x > 1 (conservative +/- 1/(log x)^2)
        double log_x = alpha * L;
        double rs_err = 1.0 / (log_x * log_x);
        double mu_lo = (log(log_x) + M_meissel - rs_err) - sum_1p_y;
        double mu_hi = (log(log_x) + M_meissel + rs_err) - sum_1p_y;

        double S2_hi = 1.0 / 19999.0;
        double diff_p_hi = 1.0 / 20000.0;
        for (int p = y + 1; p <= PMAX; ++p) if (is_p[p]) {
            S2_hi += 1.0 / ((double)(p - 1) * (p - 1));
            diff_p_hi += 1.0 / ((double)p * (p - 1));
        }
        double prod_1mp_lo = exp(-mu_hi - 0.5 * diff_p_hi);

        const int WMAX = 100;
        vector<double> tail_bern_lo(WMAX + 1, 0.0), nl_bern_lo(WMAX + 1, 0.0);
        vector<double> tail_pois_lo(WMAX + 1, 0.0), nl_pois_lo(WMAX + 1, 0.0);
        vector<double> pb(WMAX, 0.0), pp(WMAX, 0.0);
        double fact = 1.0, pmf_p = exp(-mu_lo);
        for (int w = 0; w < WMAX; ++w) {
            if (w > 0) fact *= w;
            double corr = max(0.0, 1.0 - (w * (w - 1) * S2_hi) / (2.0 * mu_lo * mu_lo));
            pb[w] = prod_1mp_lo * (pow(mu_lo, w) / fact) * corr;
            pp[w] = pmf_p;
            pmf_p *= mu_lo / (w + 1);
        }
        double sb = 0.0, sp = 0.0;
        for (int w = WMAX - 1; w >= 0; --w) {
            sb += pb[w];
            tail_bern_lo[w] = min(1.0, sb);
            nl_bern_lo[w] = -log(1.0 - tail_bern_lo[w]);
            sp += pp[w];
            tail_pois_lo[w] = min(1.0, sp);
            nl_pois_lo[w] = -log(1.0 - tail_pois_lo[w]);
        }

        double q_bern = 0.0, nl_bern = 0.0, nl_pois = 0.0;
        for (long long lo = 1; lo <= K_eval; lo += SEG) {
            long long hi = min(K_eval, lo + SEG - 1);
            long long len = hi - lo + 1;
            fill(tau.begin(), tau.begin() + len, 1u);
            for (int p : primes) {
                long long start = ((lo + p - 1) / p) * p;
                long long p2 = (long long)p * p;
                for (long long k = start; k <= hi; k += p) {
                    uint32_t e = 2;
                    if (k % p2 == 0) {
                        long long m = k / p2;
                        e = 3;
                        while (m % p == 0) { m /= p; ++e; }
                    }
                    tau[k - lo] *= e;
                }
            }
            for (long long i = 0; i < len; ++i) {
                long long k = lo + i;
                unsigned long long ratio = (unsigned long long)(k + 2) / tau[i];
                int ell = (ratio == 0) ? 0 : (64 - __builtin_clzll(ratio));
                if (ell < WMAX) {
                    q_bern += tail_bern_lo[ell];
                    nl_bern += nl_bern_lo[ell];
                    nl_pois += nl_pois_lo[ell];
                }
            }
        }
        double net_lcm_b = 1.0 - log_M_lcm / L - nl_bern / L;
        double net_prim_b = 1.0 - log_M_prim / L - nl_bern / L;
        double net_lcm_p = 1.0 - log_M_lcm / L - nl_pois / L;
        double net_prim_p = 1.0 - log_M_prim / L - nl_pois / L;
        printf("[PASS] Exact partial sum 10^%d (y=%d, K_eval=%lld): E[N]/L>=%.4f, nl_bern/L>=%.4f, logM_lcm/L=%.4f, NET_lcm<=%+.4f (Pois<=%+.4f), NET_prim<=%+.4f (Pois<=%+.4f)\n",
               l10, y, K_eval, q_bern/L, nl_bern/L, log_M_lcm/L, net_lcm_b, net_lcm_p, net_prim_b, net_prim_p);
        if (net_lcm_b >= 0.0) return 1;
    }
    return 0;
}
"""
    with tempfile.TemporaryDirectory() as td:
        src = Path(td) / "check.cpp"
        exe = Path(td) / "check"
        src.write_text(cpp_src)
        subprocess.run(["clang++", "-O3", "-std=c++17", str(src), "-o", str(exe)], check=True)
        res = subprocess.run([str(exe)], check=True, text=True, capture_output=True)
        print(res.stdout.strip())


if __name__ == "__main__":
    check_lemma1_and_thm2_sanity()
    check_14prime_counterexample()
    check_profinite_branches()
    check_revised_section4_and_cert31622()
    check_fy_and_rigorous_partial_sums()
    print("ALL CHECKS PASSED.")
