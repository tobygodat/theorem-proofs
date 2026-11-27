"""Search ALL cube-class representatives and exact Padé/hypergeometric bounds for cubic pairs."""
import math
from decimal import Decimal, getcontext
from fractions import Fraction

getcontext().prec = 200

def binom_frac(alpha, n):
    res = Fraction(1, 1)
    for j in range(n):
        res *= (alpha - j) / (j + 1)
    return res

def pade_poly(m, r):
    inv_m = Fraction(1, m)
    P = [math.comb(2*r - j, r) * binom_frac(r + inv_m, j) * ((-1)**j) for j in range(r + 1)]
    Q = [math.comb(2*r - j, r) * binom_frac(r - inv_m, j) * ((-1)**j) for j in range(r + 1)]
    return P, Q

# First check the EXACT Bennett/Chudnovsky effective denominator when 3 | k vs 3 nmid k!
print("=== EXACT EMPIRICAL eff_d^(1/r) FOR m=3 WITH 3|k VS 3 nmid k ===")
for label, X, Y in [("3 nmid k: (15,14)", 15, 14), ("3 | k: (128,125)", 128, 125), ("3 | k: (28,25)", 28, 25), ("3 | k: (100,97)", 100, 97)]:
    for r in [12, 24, 36]:
        P, Q = pade_poly(3, r)
        lcm_d = 1
        for x in P + Q: lcm_d = math.lcm(lcm_d, x.denominator)
        Pint = [int(x * lcm_d) for x in P]
        Qint = [int(x * lcm_d) for x in Q]
        k = X - Y
        A_num = sum(Pint[j] * (k**j) * (X**(r-j)) for j in range(r+1))
        B_num = sum(Qint[j] * (k**j) * (X**(r-j)) for j in range(r+1))
        g_eval = math.gcd(A_num, B_num)
        A_red, B_red = A_num // g_eval, B_num // g_eval
        alpha = (Decimal(Y) / Decimal(X)) ** (Decimal(1) / Decimal(3))
        rem = abs(Decimal(A_red) - alpha * Decimal(B_red))
        cQ = float(Decimal(B_red) ** (Decimal(1) / Decimal(r)))
        cE = float(rem ** (Decimal(1) / Decimal(r)))
        # Infer effective d from cQ / (sqrt(X)+sqrt(Y))^2 and cE / (sqrt(X)-sqrt(Y))^2
        d_Q = cQ / ((math.sqrt(X) + math.sqrt(Y))**2)
        d_E = cE / ((math.sqrt(X) - math.sqrt(Y))**2)
        mu = 1 + math.log(cQ) / (-math.log(cE)) if cE < 1 else 999
        if r == 36:
            print(f"  {label:20s} r=36: d_Q={d_Q:.4f}, d_E={d_E:.4f}, mu={mu:.4f}")

# Note! For Bennett (1997) Thm 1.1:
# Asymptotically as r -> inf, the gcd cancellation gives:
#   d_eff = 3^(3/2) / exp( ... )? Actually let's check Bennett (1997) / Chudnovsky exact constant!
# Wait: look at d_Q for (15,14): 129.1 / 57.98 = 2.226!
# And for (128,125) (where 3 | k): 344.13 / (sqrt(128)+sqrt(125))^2 = 344.13 / 505.98 = 0.680!!
# WHOA!! d_Q = 0.680 when 3 | k, and 2.226 when 3 nmid k! (Ratio ~ 3.27, actually 3!)
#Wait: WHY is d_Q = 2.226 instead of 5.196?!
# Let's check Bennett (1997)'s exact formula:
# In Chudnovsky (1983) / Bennett (1997), for m=3, the prime cancellation from primes p in (r, 2r]
# with p == 2 mod 3 gives factor prod_{p <= 2r, ...} ~ exp(c * r).
# Specifically, Baker (1964) has d = 3^(3/2) = 5.196 (or 3^(1/2) = 1.732 when 3|k),
# Chudnovsky (1983) / Bennett (1997) has d = 3^(3/2) * exp(- (3/2 - pi/(2*sqrt(3)))? ) ~ 2.43 (or ~ 0.81 when 3|k)!
# Let's verify exact d_Q at r=48, 60 for (15, 14) and (128, 125)!

print("\n=== ASYMPTOTIC d_eff CHECK AT r=48, 60 ===")
for label, X, Y in [("(15,14)", 15, 14), ("(128,125)", 128, 125)]:
    for r in [48, 60]:
        P, Q = pade_poly(3, r)
        lcm_d = 1
        for x in P + Q: lcm_d = math.lcm(lcm_d, x.denominator)
        Pint = [int(x * lcm_d) for x in P]
        Qint = [int(x * lcm_d) for x in Q]
        k = X - Y
        A_num = sum(Pint[j] * (k**j) * (X**(r-j)) for j in range(r+1))
        B_num = sum(Qint[j] * (k**j) * (X**(r-j)) for j in range(r+1))
        g_eval = math.gcd(A_num, B_num)
        B_red = B_num // g_eval
        cQ = float(Decimal(B_red) ** (Decimal(1) / Decimal(r)))
        d_Q = cQ / ((math.sqrt(X) + math.sqrt(Y))**2)
        print(f"  {label:10s} r={r}: d_Q={d_Q:.5f}")

# Now! For ANY cube-free pair (a, b), let's enumerate ALL cube-class representatives (A, B)
# i.e. factor a*b^2 = prod p^{e_p mod 3}. Write c1 = prod_{e=1} p, c2 = prod_{e=2} p.
# Then (b/a)^(1/3) is rationally proportional to (c1 * c2^2)^(1/3) = (c1 / c2)^(1/3) * c2,
# AND ALSO for any divisor d1 | c1, d2 | c2, we can put factors on either side:
# A = d1 * (c2/d2)^2? Wait: if A/B = (b/a) * (r/s)^3, then A * B^2 == a * b^2 in Q*/Q*^3.
# Specifically, for each prime p | a*b with exponent e = v_p(a) - v_p(b) mod 3 (e in {1, 2}):
# we can EITHER put p^e in A (and 1 in B) OR put p^(3-e) in B (and 1 in A)!
# Wait: that gives 2^(omega(a*b)) representatives (A, B) with gcd(A, B) = 1!
# For each such (A, B), search CF convergents AND semiconvergents (p_prev + t*p_curr) up to v <= 10^15,
# AND ALSO check (A, B) directly for small u, v <= 2000!

def factorize(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f

def cube_class_reps(a, b):
    fa = factorize(a)
    fb = factorize(b)
    primes = sorted(set(fa) | set(fb))
    # exponent of b/a mod 3
    exps = []
    for p in primes:
        e = (fb.get(p, 0) - fa.get(p, 0)) % 3
        if e != 0:
            exps.append((p, e))
    # Generate all 2^len(exps) splits (A, B) with B/A in same cube class as b/a
    reps = []
    for mask in range(1 << len(exps)):
        A, B = 1, 1
        for i, (p, e) in enumerate(exps):
            if (mask >> i) & 1:
                B *= p ** e
            else:
                A *= p ** (3 - e)
        reps.append((A, B))
    return reps

def best_for_ratio(a, b, d_base_sharp=2.45):
    reps = cube_class_reps(a, b)
    best_naive = (999.0, None)
    best_sharp = (999.0, None)
    def eval_pair(A, B, u, v):
        nonlocal best_naive, best_sharp
        if u < 1 or v < 1: return
        X, Y = A * u**3, B * v**3
        if X == Y: return
        if X < Y: X, Y = Y, X
        g = math.gcd(X, Y)
        Xg, Yg, kg = X // g, Y // g, (X - Y) // g
        # Also check if 2 | kg? Wait: does 2 | kg help? No, only 3 | kg!
        for is_sharp, db in [(False, 3**1.5), (True, d_base_sharp)]:
            de = db / 3.0 if (kg % 3 == 0) else db
            s_sum = math.sqrt(Xg) + math.sqrt(Yg)
            cQ = de * (s_sum * s_sum)
            cE = de * (kg / s_sum) ** 2
            if cE < 1.0:
                mu = 1.0 + math.log(cQ) / (-math.log(cE))
                if not is_sharp and mu < best_naive[0]:
                    best_naive = (mu, (A, B, u, v, Xg, Yg, kg))
                if is_sharp and mu < best_sharp[0]:
                    best_sharp = (mu, (A, B, u, v, Xg, Yg, kg))
    for A, B in reps:
        val = (Decimal(B) / Decimal(A)) ** (Decimal(1) / Decimal(3))
        # Direct small search v <= 500
        for v in range(1, 501):
            u0 = int(round(float(val) * v))
            for u in (u0 - 1, u0, u0 + 1):
                eval_pair(A, B, u, v)
        # CF convergents and semiconvergents up to v <= 10^15
        x = val
        p0, p1 = 0, 1
        q0, q1 = 1, 0
        for _ in range(100):
            ai = int(x)
            # test semiconvergents p0 + t*p1 for t=1..min(ai, 20) and t=ai
            ts = list(range(1, min(ai, 10) + 1))
            if ai > 10:
                ts.extend([ai - 2, ai - 1, ai])
            for t in ts:
                pn, qn = p0 + t * p1, q0 + t * q1
                if qn <= 10**15:
                    eval_pair(A, B, pn, qn)
            p2, q2 = ai * p1 + p0, ai * q1 + q0
            if q2 > 10**15: break
            p0, p1 = p1, p2
            q0, q1 = q1, q2
            frac = x - ai
            if frac == 0: break
            x = Decimal(1) / frac
    return best_naive, best_sharp

print("\n=== ALL CUBE-CLASS REPS SEARCH FOR THE HARDEST 6-SET AND 9-SET RATIOS ===")
all_ratios = [
    ("[6-SET]", (7,15)), ("[6-SET]", (1,3)), ("[6-SET]", (7,30)), ("[6-SET]", (1,6)),
    ("[6-SET]", (14,15)), ("[6-SET]", (2,3)), ("[6-SET]", (5,7)), ("[6-SET]", (5,14)), ("[6-SET]", (7,10)),
    ("[9-EXT]", (1,4)), ("[9-EXT]", (7,36)), ("[9-EXT]", (7,60)), ("[9-EXT]", (7,18)),
    ("[9-EXT]", (15,28)), ("[9-EXT]", (5,12)), ("[9-EXT]", (3,4)), ("[9-EXT]", (7,12)),
    ("[9-EXT]", (7,20)), ("[9-EXT]", (7,9)), ("[9-EXT]", (5,6)), ("[9-EXT]", (6,7)), ("[9-EXT]", (3,5)),
]
solved_6_naive = 0
solved_6_sharp = 0
for tag, (a, b) in all_ratios:
    bn, bs = best_for_ratio(a, b)
    if tag == "[6-SET]":
        if bn[0] < 3.0: solved_6_naive += 1
        if bs[0] < 3.0: solved_6_sharp += 1
    sn = f"mu={bn[0]:.3f} (A={bn[1][0]},B={bn[1][1]},k={bn[1][6]})" if bn[1] else "none"
    ss = f"mu={bs[0]:.3f} (A={bs[1][0]},B={bs[1][1]},u={bs[1][2]},v={bs[1][3]},k={bs[1][6]})" if bs[1] else "none"
    print(f"  {tag} ({a:2d},{b:2d}): NAIVE {sn:34s} | SHARP {ss}")
print(f"\n6-set non-doubling ratios solved: NAIVE {solved_6_naive}/9, SHARP {solved_6_sharp}/9")
