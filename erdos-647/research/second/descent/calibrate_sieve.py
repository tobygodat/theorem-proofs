#!/usr/bin/env python3
"""Diagnose why v2 missed n*, rank non-zero CRT residues mod 29, 31, 37, and check optimal bulk weights."""
import math
from math import gcd

def sieve_primes(n):
    c = bytearray(n + 1)
    ps = []
    for i in range(2, n + 1):
        if not c[i]:
            ps.append(i)
            for j in range(i * i, n + 1, i):
                c[j] = 1
    return ps

primes = sieve_primes(10000)
K14 = {1,2,3,4,5,6,8,9,10,12,16,18,20,24}

def tau_M(k, M_facs):
    t = 1
    for p, e_cap in M_facs:
        e = 0
        x = k
        while x % p == 0 and e < e_cap:
            x //= p
            e += 1
        t *= (e + 1)
    return t

M37_facs = [(2,5),(3,3),(5,2),(7,2),(11,1),(13,1),(17,1),(19,1),(23,1),(29,1),(31,1),(37,1)]
n_star = 31622476433310344181600

# 1. Exact v2 score of n*
bulk_shifts = []
for k in range(1, 601):
    if k in K14: continue
    tM = tau_M(k, M37_facs)
    h = math.log2((k + 2) / tM)
    bulk_shifts.append((h, k, tM))
bulk_shifts.sort()
t2 = [x[1] for x in bulk_shifts[:32]]
t3 = [x[1] for x in bulk_shifts[32:64]]
g3 = [x[1] for x in bulk_shifts[64:128]]

d14 = 0
for k in K14:
    for p in primes:
        if p <= 37 or p > 8192: continue
        if (n_star - k) % p == 0:
            d14 += 1; break

t2_2 = t2_1 = 0
for k in t2:
    hits = sum(1 for p in primes if 37 < p <= 4096 and (n_star - k) % p == 0)
    if hits >= 2: t2_2 += 1
    elif hits == 1: t2_1 += 1

t3_3 = t3_2 = t3_1 = 0
for k in t3:
    hits = sum(1 for p in primes if 37 < p <= 2048 and (n_star - k) % p == 0)
    if hits >= 3: t3_3 += 1
    elif hits == 2: t3_2 += 1
    elif hits == 1: t3_1 += 1

sb_est = 92 * t2_2 + 38 * t2_1 + 90 * t3_3 + 45 * t3_2 + 14 * t3_1
print(f"n* v2 stats: d14={d14}, t2=(2+:{t2_2}, 1:{t2_1}), t3=(3+:{t3_3}, 2:{t3_2}, 1:{t3_1}), sb(no g3)={sb_est}, st(no g3)={34*d14 + sb_est}")
print(f"Compare with v2 M37_32 threshold: thr_tot=1719, thr_bulk=1418!")

# Check WHICH primes hit n* in (37, 200]!
print("\nn* hits in (37, 200] across k in [1, 300]:")
small_hits = 0
for p in primes:
    if p <= 37 or p > 200: continue
    r = n_star % p
    bad = [k for k in range(1, 301) if k % p == r and (k in K14 or k in t2[:25])]
    if bad:
        small_hits += len(bad)
print(f"Total hits by p in (37, 200] on K14 + top25 bulk for n*: {small_hits}")

# 2. Rank ALL safe residues r mod p (avoiding K14) for p in [23, 29, 31, 37, 41, 43]
# Base modulus M23 = 2^5*3^3*5^2*7^2*11*13*17*19*23
M23_facs = [(2,5),(3,3),(5,2),(7,2),(11,1),(13,1),(17,1),(19,1),(23,1)]
# Bulk risk weight of shift k on M23: w_k = tau_M23(k) / (k + 2) (or Poisson delta)
mu = math.log((51.5 / math.log(37)) * 0.56146)
w_bulk = {}
for k in range(1, 601):
    if k in K14: continue
    tM = tau_M(k, M23_facs)
    h = math.log2((k + 2) / tM)
    wn = int(math.floor(h)) + 1
    w_bulk[k] = math.exp(-mu) * (mu ** max(0, wn - 2)) / math.gamma(max(1, wn - 1))

print("\n=== TOP 8 LOWEST-BULK-RISK RESIDUES r mod p (AVOIDING K14) FOR p in {29, 31, 37, 41, 43} ===")
for p in [29, 31, 37, 41, 43]:
    k14_mod = {k % p for k in K14}
    scores = []
    for r in range(p):
        if r in k14_mod: continue
        # risk added by p dividing all k === r (mod p)
        s = sum(w_bulk[k] for k in range(1, 601) if k not in K14 and k % p == r)
        # count tier-2 hits
        t2h = [k for k in t2[:25] if k % p == r]
        scores.append((s, len(t2h), r, t2h[:4]))
    scores.sort()
    print(f"p={p:2d} (safe residues={len(scores)}): " +
          ", ".join(f"r={r:2d}(risk={s:.3f},t2={nt})" for s, nt, r, _ in scores[:8]))
