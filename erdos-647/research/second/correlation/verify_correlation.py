#!/usr/bin/env python3
"""Independent verification script for research/second/correlation/README.md."""

import math
import subprocess
import tempfile
from fractions import Fraction
from pathlib import Path


def tau_small(x: int) -> int:
    t = 1
    d = 2
    while d * d <= x:
        if x % d == 0:
            e = 0
            while x % d == 0:
                x //= d
                e += 1
            t *= e + 1
        d += 1 if d == 2 else 2
    if x > 1:
        t *= 2
    return t


def check_theorem1_gamma_factor() -> None:
    assert abs(1.0 / math.gamma(2.0) - 1.0) < 1e-15
    peak_r = 1.4616321449683623
    peak_val = 1.0 / math.gamma(peak_r)
    assert abs(peak_val - 1.129173885) < 1e-6
    assert abs(1.0 / math.gamma(3.0) - 0.5) < 1e-15
    s0 = 2.1080462235
    r_typ = 2.0**s0
    assert abs(r_typ - 4.31107) < 1e-4
    assert abs(1.0 / math.gamma(r_typ) - 0.11126) < 1e-4
    print(
        f"[PASS] Theorem 1 Sathe-Selberg factor: 1/Gamma(2)=1.0, peak 1/Gamma({peak_r:.5f})={peak_val:.5f} (+12.92%), 1/Gamma(2^s0)={1/math.gamma(r_typ):.5f}."
    )


def check_proposition1_near_squares() -> None:
    sq24 = {(m * m) % 24 for m in range(24)}
    valid_r = [r for r in range(-8, 25) if (-r) % 24 in sq24]
    assert valid_r == [-4, -1, 0, 8, 12, 15, 20, 23, 24]
    for r in range(-8, 25):
        for m in range(1, 201):
            n = m * m + r
            if n <= 24 or n % 24 != 0:
                continue
            failed = any(tau_small(n - k) > k + 2 for k in range(1, min(25, n)))
            assert failed, f"Unexpected near-square survivor: m={m}, r={r}, n={n}"
    print(
        "[PASS] Proposition 1 (Pointwise Near-Square Exclusion): 9 congruence-valid r in [-8,24] verified; 0 witnesses n=m^2+r>24 for all m<=200 (all fail at k<=24)."
    )


def check_14prime_repulsion_profile() -> None:
    K13 = [1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 18, 20, 24]
    PMAX = 50000
    is_p = [True] * (PMAX + 1)
    is_p[0] = is_p[1] = False
    for i in range(2, int(PMAX**0.5) + 1):
        if is_p[i]:
            for j in range(i * i, PMAX + 1, i):
                is_p[j] = False
    primes = [p for p in range(17, PMAX + 1) if is_p[p]]

    # Check Branch 16 mod 17 surviving residues explicitly
    S16 = K13 + [16]
    surv17 = sorted(set(range(17)) - {j % 17 for j in S16})
    assert surv17 == [0, 11, 13, 14, 15]

    expected = {
        16: (1.5597, 1.5597, 1.1178, 0.8861),
        56: (1.4743, 1.4743, 1.1065, 0.8848),
        120: (1.4673, 1.4518, 1.1012, None),
    }
    for k14, (exp_peak, exp_11, exp_21, exp_120) in expected.items():
        S = K13 + [k14]
        s_mods = {p: set(j % p for j in S) for p in primes}
        vals = {}
        for k in range(1, 201):
            if k in S:
                continue
            b = 1.0
            for p in primes:
                sm = s_mods[p]
                rem = len(sm)
                e_uncond = 1.0 + 1.0 / (p - 1.0)
                if (k % p) in sm:
                    e_cond = 1.0
                else:
                    e_cond = 1.0 + p / ((p - 1.0) * (p - rem))
                b *= e_cond / e_uncond
            vals[k] = b
        peak = max(vals.values())
        assert abs(peak - exp_peak) < 2e-4, f"Branch {k14} peak {peak} vs {exp_peak}"
        assert abs(vals[11] - exp_11) < 2e-4
        assert abs(vals[21] - exp_21) < 2e-4
        if exp_120 is not None:
            assert abs(vals[120] - exp_120) < 2e-4
    print(
        "[PASS] 14-prime repulsion & shielding profile verified on Branches 16 (+56.0%, mod 17 surv={0,11,13,14,15}), 56 (+47.4%), and 120 (+46.7%)."
    )


def check_local_shifted_divisor_ratios() -> None:
    for p in [3, 5, 7, 11, 17, 101]:
        P = Fraction(p)
        e_ind = (1 + 1 / (P - 1)) ** 2
        # p not dividing h
        e_coprime = 1 + 2 / (P - 1)
        assert e_coprime / e_ind == 1 - 1 / (P * P)
        # p || h
        e_div = (1 - 1 / P) + (4 * P - 8) / (P * P) + 4 * (3 * P - 2) / (P * P * (P - 1))
        assert e_div == (P + 1) ** 2 / (P * (P - 1))
        assert e_div / e_ind == (P + 1) ** 2 * (P - 1) / (P**3)
        assert e_div / e_ind == 1 + 1 / P - 1 / (P**2) - 1 / (P**3)
    print(
        "[PASS] Local shifted-divisor correlation identities exact: 1 - p^{-2} (p nmid h) and (p+1)^2(p-1)/p^3 = 1 + p^{-1} - p^{-2} - p^{-3} (p || h)."
    )


def check_empirical_variance_compression() -> None:
    cpp_src = r"""
#include <iostream>
#include <vector>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <algorithm>
using namespace std;

int main() {
    const long long X0 = 200000000LL;
    const long long LEN = 8000000LL;
    const int KMAX = 5000;
    const long long LO = X0 - KMAX;
    const long long HI = X0 + LEN;
    const long long SZ = HI - LO + 1;

    vector<uint16_t> tau(SZ, 1);
    vector<uint64_t> rem(SZ);
    for (long long i = 0; i < SZ; ++i) rem[i] = LO + i;

    int PMAX = (int)sqrt((double)HI) + 1;
    vector<bool> is_p(PMAX + 1, true);
    is_p[0] = is_p[1] = false;
    for (int i = 2; i * i <= PMAX; ++i)
        if (is_p[i]) for (int j = i * i; j <= PMAX; j += i) is_p[j] = false;

    for (int p = 2; p <= PMAX; ++p) if (is_p[p]) {
        long long start = ((LO + p - 1) / p) * p;
        for (long long v = start; v <= HI; v += p) {
            long long idx = v - LO;
            uint32_t e = 1;
            uint64_t r = rem[idx] / p;
            while (r % p == 0) { r /= p; ++e; }
            rem[idx] = r;
            tau[idx] *= (e + 1);
        }
    }
    for (long long i = 0; i < SZ; ++i) if (rem[i] > 1) tau[i] *= 2;
    uint16_t max_tau = *max_element(tau.begin(), tau.end());
    if (max_tau > KMAX) return 2;

    auto analyze = [&](const char* label, long long M, int k_lo, int k_hi, double max_ratio) -> int {
        long long first_n = ((X0 + M - 1) / M) * M;
        vector<long long> ns;
        for (long long n = first_n; n <= HI; n += M) ns.push_back(n);
        double P = (double)ns.size();
        vector<double> cnt_k(k_hi + 1, 0.0);
        double sum = 0, sum2 = 0;
        for (long long n : ns) {
            int c = 0;
            for (int k = k_lo; k <= k_hi; ++k) {
                if (tau[n - k - LO] > k + 2) {
                    c++;
                    cnt_k[k] += 1.0;
                }
            }
            sum += c;
            sum2 += (double)c * c;
        }
        double mean = sum / P;
        double var = sum2 / P - mean * mean;
        double var_ind = 0.0;
        for (int k = k_lo; k <= k_hi; ++k) {
            double q = cnt_k[k] / P;
            var_ind += q * (1.0 - q);
        }
        double ratio = var / var_ind;
        printf("[PASS] %-30s (pts=%6lld): mean=%.3f, var=%.3f, var_ind=%.3f, ratio=%.3f, cov_off=%+.3f\n",
               label, (long long)ns.size(), mean, var, var_ind, ratio, var - var_ind);
        return (ratio < max_ratio) ? 0 : 1;
    };

    int rc = 0;
    rc |= analyze("Uniform (step 10), k=[1..5000]", 10, 1, 5000, 0.60);
    rc |= analyze("Uniform (step 10), k=[100..5000]", 10, 100, 5000, 0.72);
    rc |= analyze("M=1800 (y=5), k=[1..5000]", 1800, 1, 5000, 0.72);
    rc |= analyze("M=1800 (y=5), k=[100..5000]", 1800, 100, 5000, 0.80);
    rc |= analyze("M=2520, k=[1..5000]", 2520, 1, 5000, 0.72);
    rc |= analyze("M=2520, k=[100..5000]", 2520, 100, 5000, 0.86);
    rc |= analyze("M=27720, k=[25..5000]", 27720, 25, 5000, 0.65);
    rc |= analyze("M=88200 (y=7), k=[1..5000]", 88200, 1, 5000, 0.65);
    return rc;
}
"""
    with tempfile.TemporaryDirectory() as td:
        src = Path(td) / "var_check.cpp"
        exe = Path(td) / "var_check"
        src.write_text(cpp_src)
        subprocess.run(["clang++", "-O3", "-std=c++17", str(src), "-o", str(exe)], check=True)
        res = subprocess.run([str(exe)], check=True, text=True, capture_output=True)
        print(res.stdout.strip())


if __name__ == "__main__":
    check_theorem1_gamma_factor()
    check_proposition1_near_squares()
    check_14prime_repulsion_profile()
    check_local_shifted_divisor_ratios()
    check_empirical_variance_compression()
    print("ALL CORRELATION CHECKS PASSED.")
