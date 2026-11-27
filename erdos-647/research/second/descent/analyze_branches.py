#!/usr/bin/env python3
"""Compare valid local branches and analyze n* = 31622476433310344181600 + prime-scaling transforms."""
import json
import math
from math import gcd

def v_p(n, p):
    if n == 0:
        return 999
    c = 0
    while n % p == 0:
        n //= p
        c += 1
    return c

# 1. Inspect n* = 31622476433310344181600
n_star = 31622476433310344181600
with open("research/dialectic/cert_31622.json") as f:
    cert = json.load(f)

print(f"n* = {n_star} (log10 = {math.log10(n_star):.3f}, ln = {math.log(n_star):.3f})")
print(f"n* mod 256 = {n_star % 256}, mod 27 = {n_star % 27}, mod 125 = {n_star % 125}, mod 49 = {n_star % 49}")
K13 = [1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 18, 20, 24]
K14_16 = K13 + [16]
K14_56 = K13 + [56]
K14_120 = K13 + [120]

def factor_small(x, limit=65521):
    facs = {}
    d = 2
    while d * d <= x and d <= limit:
        if x % d == 0:
            e = 0
            while x % d == 0:
                x //= d
                e += 1
            facs[d] = e
        d += 1 if d == 2 else 2
    return facs, x

# Check exact tau for all 22 failures of n*
fails_star = [2,3,4,5,8,9,10,12,16,20,26,30,38,42,45,48,56,88,90,95,160,252]
print("\nExact breakdown of n*'s 22 failures:")
max_ratio = 0.0
for k in fails_star:
    m = n_star - k
    sf, rem = factor_small(m, 65521)
    big = cert["factors"].get(str(k), [])
    tau_val = 1
    for e in sf.values():
        tau_val *= (e + 1)
    for _, e in big:
        tau_val *= (e + 1)
    ratio = (tau_val - 1) / k
    max_ratio = max(max_ratio, ratio)
    med = {p: e for p, e in sf.items() if p > 37}
    sm = {p: e for p, e in sf.items() if p <= 37}
    in_k14 = "K14" if k in K14_16 else "BULK"
    print(f"  k={k:3d} ({in_k14:4s}): tau={tau_val:3d} > {k+2:3d} | sm={sm} | med(>37)={med} | #big(>65521)={len(big)}")
print(f"max (tau(n*-k)-1)/k = {max_ratio:.4f} -> Transform A guarantees ALL p|k pass for prime p >= {int(2*max_ratio)+1}")

# 2. Compare bulk risk across major valid branches!
# Branch templates mod M_small = 2^8 * 3^5 * 5^3 * 7^2 * 11^2 * 13^2 ...
# Actually evaluate exact D(k) = prod_{p<=y} p^{v_p(R - k)} for y=37 (or y=43)
primes_y = [2,3,5,7,11,13,17,19,23,29,31,37]

def crt(pairs):
    # pairs of (rem, mod)
    r, m = 0, 1
    for r2, m2 in pairs:
        g = gcd(m, m2)
        assert (r2 - r) % g == 0
        # solve r + m*t = r2 mod m2
        m_g = m // g
        m2_g = m2 // g
        inv = pow(m_g, -1, m2_g)
        t = ((r2 - r) // g * inv) % m2_g
        r = r + m * t
        m = m * m2_g
    return r % m, m

branches = [
    ("0-all (safe_prim37, 16-br)", [(0, 32), (0, 27), (0, 25), (0, 49)], K14_16),
    ("0-high2 (2^8, 3^5, 5^3, 7^2, 16-br)", [(0, 256), (0, 243), (0, 125), (0, 49)], K14_16),
    ("16-br (n=16 mod 32, 0 mod 27,25,49)", [(16, 32), (0, 27), (0, 25), (0, 49)], K14_16),
    ("16-br (n=16 mod 64, 0 mod 27,25,49)", [(16, 64), (0, 27), (0, 25), (0, 49)], K14_16),
    ("16-br (n=48 mod 64, 0 mod 27,25,49)", [(48, 64), (0, 27), (0, 25), (0, 49)], K14_16),
    ("120-br (-8 mod 256, 0 mod 27, -30 mod 125, 0 mod 49)", [(-8, 256), (0, 27), (-30, 125), (0, 49)], K14_120),
    ("120-br (-8 mod 256, 0 mod 27, -55 mod 125, 0 mod 49)", [(-8, 256), (0, 27), (-55, 125), (0, 49)], K14_120),
    ("120-br (-8 mod 256, 0 mod 81, -30 mod 125, 0 mod 49)", [(-8, 256), (0, 81), (-30, 125), (0, 49)], K14_120),
    ("120-br (-8 mod 256, -27 mod 81, -30 mod 125, 0 mod 49)", [(-8, 256), (-27, 81), (-30, 125), (0, 49)], K14_120),
    ("120-br (120 mod 256, 0 mod 27, -30 mod 125, 0 mod 49)", [(120, 256), (0, 27), (-30, 125), (0, 49)], K14_120),
    ("56-br (56 mod 128, 0 mod 27, 0 mod 25, 0 mod 49)", [(56, 128), (0, 27), (0, 25), (0, 49)], K14_56),
    ("56-br (56 mod 256, 0 mod 27, -30 mod 125, 0 mod 49)", [(56, 256), (0, 27), (-30, 125), (0, 49)], K14_56),
    ("56-br (184 mod 256, 0 mod 27, 0 mod 125, 0 mod 49)", [(184, 256), (0, 27), (0, 125), (0, 49)], K14_56),
]

print("\n=== BULK RISK COMPARISON ACROSS VALID CRT BRANCHES (primes 11..37 fixed 0 mod p^e, K=1000) ===")
for name, base_congs, k14 in branches:
    # For p in {2,3,5,7} use base_congs; for p in {11..37} assume 0 mod p^3 (saturated)
    # Wait: if v_p(R - k) reaches cap mod p^e, add +1 average extra exponent for the cap!
    k14_set = set(k14)
    risk_sum = 0.0
    d4_bulk = 0 # 4*tau_P > k+2 outside K14 (forced extra prime!)
    d8_bulk = 0 # 8*tau_P > k+2 outside K14 (fails with 2 rough primes)
    d16_bulk = 0
    bad_d4 = []
    # Also compute exact bulk risk sum = sum_{k not in K14, k<=1000} (tau_P / (k+2))
    # and Poisson model expected bulk failures at mu = 2.0 (X ~ 10^23, y=37 -> L/log y ~ 53/3.61 ~ 14.7, mu ~ log(14.7*e^-g) ~ 2.1)
    mu = 2.10
    exp_bulk_fail = 0.0
    for k in range(1, 1001):
        tauP = 1
        for (r, m), p in zip(base_congs, [2, 3, 5, 7]):
            diff = (r - k) % m
            if diff == 0:
                # cap hit: v_p >= v_p(m); average v_p is v_p(m) + 1/(p-1), minimum is v_p(m)
                e = v_p(m, p)
                # for exact lower bound on tauP use e+1 (min), for expected use e+1 + 1/(p-1)
                tauP *= (e + 1)
            else:
                tauP *= (v_p(diff, p) + 1)
        for p in [11, 13, 17, 19, 23, 29, 31, 37]:
            tauP *= (v_p(k, p) + 1)
        if k in k14_set:
            continue
        if 4 * tauP > k + 2:
            d4_bulk += 1
            bad_d4.append((k, tauP))
        if 8 * tauP > k + 2:
            d8_bulk += 1
        if 16 * tauP > k + 2:
            d16_bulk += 1
        risk_sum += tauP / (k + 2)
        # Poisson(mu) survival for 2^W * tauP > k+2 (where W = omega of rough cofactor >= 1; actually tau(u) >= 2)
        # Require tau(u) > (k+2)/tauP => 2^{omega} > (k+2)/tauP => omega >= floor(log2((k+2)/tauP)) + 1
        thresh = (k + 2) / tauP
        w_need = int(math.floor(math.log2(thresh))) + 1
        # P(1 + Pois(mu_eff) >= w_need) where mu_eff = mu - 0.577? Simple Pois(mu) tail:
        p_fail = 0.0
        term = math.exp(-mu)
        for w in range(0, 25):
            if w >= w_need:
                p_fail += term
            term *= mu / (w + 1)
        exp_bulk_fail += p_fail
    print(f"  {name:55s} | d4={d4_bulk:2d} d8={d8_bulk:2d} d16={d16_bulk:3d} | risk={risk_sum:6.3f} | E_bulk~{exp_bulk_fail:5.2f} | bad_d4={bad_d4[:6]}")
