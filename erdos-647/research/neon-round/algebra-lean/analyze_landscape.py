"""Comprehensive algebraic & Diophantine landscape analysis for Erdős #647."""
import ast
import json
import math
import struct
from collections import Counter
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[3]
CONSTRUCT = ROOT / "research/second/construct"
VARIANTS = CONSTRUCT / "variants"

M0 = 360360
M0_PF = [(2, 3), (3, 2), (5, 1), (7, 1), (11, 1), (13, 1)]
POWERS = (128, 27, 25, 49, 11, 13, 17, 19, 23, 29, 31, 37)
M_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
M_FULL = math.prod(POWERS)

def tau(n):
    c = 1
    d = 2
    x = n
    while d * d <= x:
        if x % d == 0:
            e = 0
            while x % d == 0:
                x //= d
                e += 1
            c *= (e + 1)
        d += 1 if d == 2 else 2
    if x > 1:
        c *= 2
    return c

def squarefree_part(n):
    res = 1
    d = 2
    x = n
    while d * d <= x:
        e = 0
        while x % d == 0:
            x //= d
            e += 1
        if e % 2 == 1:
            res *= d
        d += 1 if d == 2 else 2
    if x > 1:
        res *= x
    return res

def vp(n, p):
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e

def is_sq_mod_pe(val, p, e):
    pe = p ** e
    v = val % pe
    if v == 0:
        return True
    if p == 2:
        if e == 1:
            return True
        if e == 2:
            return v % 4 == 1
        return v % 8 == 1
    return pow(v, (p - 1) // 2, p) == 1

def check_square_escape(r, h, prime_powers):
    """Return list of upgrade parity subsets (as bitmasks over free primes) where C_h can be a square
    modulo prod(prime_powers), ALSO enforcing divisor budget tau(D_h) <= h + 2 (Wait: 1*tau(D_h) <= h+2 for unit,
    3*tau(D_h) <= h+2 for prime square). Here we check pure quadratic residue first, and budget-filtered."""
    mod_all = math.prod(pe for _, pe in prime_powers)
    d = math.gcd(abs(r - h), mod_all)
    free_idx = []
    fixed_tau = 1
    for i, (p, pe) in enumerate(prime_powers):
        g = math.gcd(abs(r - h), pe)
        if g == pe:
            free_idx.append((i, p, vp(pe, p)))
        else:
            fixed_tau *= (vp(g, p) + 1)
    # rhs = (r - h)/d mod (mod_all/d)
    # Wait: if r - h == 0, then all primes are free, and C_h can be anything mod 1.
    # For each free prime p with exponent e_p in M, actual exponent in n-h is e_p + j_p, j_p >= 0.
    # For budget: fixed_tau * prod (e_p + j_p + 1) <= h + 2 (unit) or *3 <= h + 2 (p^2).
    # First check pure parity masks:
    rem_pp = []
    for p, pe in prime_powers:
        g = math.gcd(abs(r - h), pe)
        if g < pe:
            rem_pp.append((p, pe // g, vp(pe // g, p)))
    valid_masks_any = []
    for mask in range(1 << len(free_idx)):
        ok = True
        for p, q_pe, q_e in rem_pp:
            # ((r-h)/d) * prod_{bit} p_i^{-1} mod q_pe
            val = ((r - h) // d) % q_pe
            for b, (_, fp, _) in enumerate(free_idx):
                if (mask >> b) & 1:
                    val = (val * pow(fp, -1, q_pe)) % q_pe
            if not is_sq_mod_pe(val, p, q_e):
                ok = False
                break
        if ok:
            valid_masks_any.append(mask)
    return free_idx, valid_masks_any

print("=== 1. EXACT ANALYSIS OF ALL B6 (11) AND B8 (12) SHIFTS FROM 360360 | n ===")
B4 = [h for h in range(1, 500) if 4 * tau(math.gcd(h, M0)) > h + 2]
B6 = [h for h in range(1, 500) if 4 * tau(math.gcd(h, M0)) <= h + 2 < 6 * tau(math.gcd(h, M0))]
B8 = [h for h in range(1, 500) if 6 * tau(math.gcd(h, M0)) <= h + 2 < 8 * tau(math.gcd(h, M0))]
B10 = [h for h in range(1, 500) if 8 * tau(math.gcd(h, M0)) <= h + 2 < 10 * tau(math.gcd(h, M0))]
print("B4 (<=3):", B4)
print("B6 (<=5):", B6)
print("B8 (<=7):", B8)
print("B10 (<=9):", B10)

pp0 = [(p, p**e) for p, e in M0_PF]
print("\nSquare escape check on B10 (tau(C) <= 9) from 360360 | n:")
for h in B10:
    free_idx, masks = check_square_escape(0, h, pp0)
    d = math.gcd(h, M0)
    print(f"  h={h:3d}, d={d:3d}, tau(d)={tau(d):2d}, maxC={(h+2)//tau(d)}, free={[p for _,p,_ in free_idx]}, sq_masks={len(masks)}")

print("\n=== 2. CHECK ALL 11 B6 SHIFTS: CAN ANY UPGRADE HAVE C_h COMPOSITE? ===")
for h in B6:
    d = math.gcd(h, M0)
    td = tau(d)
    free_p = [(p, e) for p, e in M0_PF if h % (p**e) == 0]
    # If any free prime upgrades by j >= 1, tau(D_h) >= td * (e+2)/(e+1)
    upgrades = []
    for p, e in free_p:
        new_td = td * (e + 2) // (e + 1)
        upgrades.append((p, new_td, (h + 2) // new_td))
    print(f"  h={h:3d}, d={d:3d}, tau(d)={td:2d}, budget={h+2:2d}, max_tau(C)={(h+2)//td}, min_upgrade_max_tau={upgrades}")

print("\n=== 3. CUBIC EQUATIONS h(p^3+1) = h'(q^3+1) MODULAR OBSTRUCTION CHECK ===")
# Check ALL pairs from B6 \ {16} (and even including 16? Note at h=16, d=8, if 16 nmid n then n-16=8*(2m-1) so n=16+8*C, not 16*(p^3+1)!)
# Wait: for h in {7,14,15,21,28,30,36,40,42,60}, d = h | 360360, so CubeAt n h is literally n = h*(p^3+1)!
# Wait: for h=40, if j_2 = 1 (so 16 | n-40, i.e., n = 8 mod 16), then tau(16*5)=10, 10*4=40 <= 42!
# WHOA! Good catch! Check h=40 carefully: 40 = 8*5, tau(40) = 8, if j_2 = 1 (v_2(n-40)=4), tau(80)=10, 10*4 = 40 <= 42!
# So at h=40, C_h = p^3 can occur with D_h = 40 OR D_h = 80 (i.e. n = 40 + 80*p^3 = 40*(2*p^3 + 1))!
# Let's check ALL h in B6 for whether j >= 1 allows tau(C) >= 4!
print("\nDetailed check of D_h allowing tau(C) >= 4 in B6:")
for h in B6:
    d = math.gcd(h, M0)
    free_p = [(p, e) for p, e in M0_PF if h % (p**e) == 0]
    # enumerate all upgrade tuples (j_p) with 4 * tau(d * prod p^j) <= h + 2
    valid = []
    def dfs(idx, cur_d, cur_td):
        if idx == len(free_p):
            if 4 * cur_td <= h + 2:
                valid.append((cur_d, cur_td, (h+2)//cur_td))
            return
        p, e = free_p[idx]
        j = 0
        while True:
            ntd = cur_td * (e + 1 + j) // (e + 1)
            if 4 * ntd > h + 2:
                break
            dfs(idx + 1, cur_d * (p ** j), ntd)
            j += 1
    dfs(0, d, tau(d))
    print(f"  h={h:3d}: D_h allowing composite C_h: {valid}")

print("\n=== 4. MODULAR OBSTRUCTION CHECK FOR ALL 45 PAIRS IN {7,14,15,21,28,30,36,40,42,60} ===")
# Suppose n = h*(p^3+1) = h'*(q^3+1), with 360360 | n, and p, q primes > 1000.
# Check moduli m (prime powers up to 500) for solvability of:
#   h*(p^3+1) == h'*(q^3+1) (mod m)
#   360360 | h*(p^3+1)  =>  for each pe | 360360, pe | h*(p^3+1) and pe | h'*(q^3+1)
#   and gcd(p, m) = gcd(q, m) = 1.
# Also remember: for h in {7,14,15,21,28,30,36,42,60}, (p-1)/2 and p^2+p+1 are BOTH PRIME!
# So for any prime ell | m, if ell > 3, p != 1 (mod ell) and p^2+p+1 != 0 (mod ell)!
B6_exact = [7, 14, 15, 21, 28, 30, 36, 42, 60]
prime_powers_test = [8, 16, 9, 27, 5, 25, 7, 49, 11, 13, 17, 19, 23, 29, 31, 37, 43, 61, 67, 73, 79, 97, 103, 109, 127]

def cube_pair_mod_check(h1, h2, use_cube_primes=True):
    # Check each modulus m
    g = math.gcd(h1, h2)
    a, b = h1 // g, h2 // g
    # Algebraic check: if a == 1 and b == 2 (or b == 1 and a == 2)
    if (a, b) == (1, 2) or (a, b) == (2, 1):
        return "FACTORIZATION (doubling pair)"
    obs = []
    for m in prime_powers_test:
        # find p0 | m
        p0 = next(x for x in range(2, m+1) if m % x == 0)
        # constraints on p mod m:
        # 1) gcd(p, p0) == 1
        # 2) gcd(m, 360360) | h1*(p^3+1)
        # 3) if use_cube_primes and p0 > 3: p % p0 != 1 and (p^2+p+1) % p0 != 0
        m_req = math.gcd(m, M0)
        ps = []
        for p in range(m):
            if math.gcd(p, p0) != 1: continue
            if (h1 * (p**3 + 1)) % m_req != 0: continue
            if use_cube_primes and p0 > 2:
                if (p - 1) % p0 == 0: continue
                if (p*p + p + 1) % p0 == 0: continue
            ps.append(p)
        qs = []
        for q in range(m):
            if math.gcd(q, p0) != 1: continue
            if (h2 * (q**3 + 1)) % m_req != 0: continue
            if use_cube_primes and p0 > 2:
                if (q - 1) % p0 == 0: continue
                if (q*q + q + 1) % p0 == 0: continue
            qs.append(q)
        # Check if any (p, q) satisfies h1*(p^3+1) == h2*(q^3+1) mod (m * g)? Wait: mod m!
        # Even stronger: a*(p^3+1) == b*(q^3+1) mod m!
        # Wait: if p0 | g, then h1*(p^3+1) = h2*(q^3+1) divides by g gives a*(p^3+1) == b*(q^3+1) mod m!
        # Let's check a*(p^3+1) == b*(q^3+1) mod m AND (m_req | h1*(p^3+1))!
        # Wait: if p0 | g, say g = 3 and m = 9, then h1*(p^3+1) = h2*(q^3+1) gives a*(p^3+1) = b*(q^3+1) mod m
        # AND 9 | g*a*(p^3+1) => 3 | a*(p^3+1)!
        # Let's just work mod (m * p0^vp(g, p0))? Simpler: work with p, q mod m, checking a*(p^3+1) == b*(q^3+1) mod m!
        found = False
        for p in ps:
            lhs = (a * (p**3 + 1)) % m
            for q in qs:
                if (b * (q**3 + 1)) % m == lhs:
                    found = True
                    break
            if found: break
        if not found:
            obs.append(m)
    return obs

print("\nPairs in the original 6 = {7,14,15,21,30,42}:")
six = [7, 14, 15, 21, 30, 42]
for i in range(len(six)):
    for j in range(i+1, len(six)):
        h1, h2 = six[i], six[j]
        o_plain = cube_pair_mod_check(h1, h2, use_cube_primes=False)
        o_cp = cube_pair_mod_check(h1, h2, use_cube_primes=True)
        g = math.gcd(h1, h2)
        print(f"  ({h1:2d}, {h2:2d}) -> ({h1//g:2d}, {h2//g:2d}): plain={o_plain}, with_cube_primes={o_cp}")

print("\nAdditional pairs involving {28, 36, 60} with B6_exact:")
for i in range(len(B6_exact)):
    for j in range(i+1, len(B6_exact)):
        h1, h2 = B6_exact[i], B6_exact[j]
        if h1 in six and h2 in six: continue
        o_plain = cube_pair_mod_check(h1, h2, use_cube_primes=False)
        o_cp = cube_pair_mod_check(h1, h2, use_cube_primes=True)
        g = math.gcd(h1, h2)
        print(f"  ({h1:2d}, {h2:2d}) -> ({h1//g:2d}, {h2//g:2d}): plain={o_plain}, with_cube_primes={o_cp}")
