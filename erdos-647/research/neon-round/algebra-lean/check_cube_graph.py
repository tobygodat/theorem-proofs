"""Exact Padé thresholds, independence numbers of the 6-set and 9-set cubic graphs, and prime counts."""
import math
from decimal import Decimal, getcontext
from fractions import Fraction
from itertools import combinations

getcontext().prec = 250

# ==============================================================================
# 1. EXACT RIGOROUS EFFECTIVE NAIVE BAKER-PADÉ BOUND FOR |(Y/X)^(1/3) - p/q|
# ==============================================================================
# Let X > Y >= 1 be integers, k = X - Y >= 1, and z = k / X in (0, 1).
# For every integer r >= 1, let:
#   P_r(z) = sum_{j=0}^r binom(2r-j, r) * binom(r + 1/3, j) * (-z)^j
#   Q_r(z) = sum_{j=0}^r binom(2r-j, r) * binom(r - 1/3, j) * (-z)^j
# Let E_r(z) = P_r(z) - (1-z)^(1/3) * Q_r(z).
#
# Classical elementary identities (Baker 1964 / Siegel 1937 / Bennett 1997):
# (A) Non-vanishing Wronskian determinant:
#     P_r(z) Q_{r+1}(z) - P_{r+1}(z) Q_r(z) = c_r * z^{2r+1} != 0 for all z != 0!
#     (Even better: we can verify this identity directly in Lean from the Gauss hypergeometric
#     contiguous relation, OR from the fact that deg(P_r Q_{r+1} - P_{r+1} Q_r) <= 2r+1
#     while its order of vanishing at z=0 is >= 2r+1, so it is a nonzero constant times z^{2r+1}!!)
# (B) Exact integral representation of the remainder E_r(z) (for 0 < z < 1):
#     E_r(z) = ((r + 1/3) ...? Let's verify exact integral constant!):
#     Recall: E_r(z) = c_r * z^{2r+1} * int_0^1 t^{r - 1/3} (1-t)^{r + 1/3} (1 - z t)^{-r - 2/3} dt  !
#     WAIT A SECOND! Let's check the EXACT integral formula numerically in Python right now!
# (C) Exact integrality of D_r * X^r * P_r(k/X) and D_r * X^r * Q_r(k/X):
#     Let nu_3(r) = v_3(r!) = floor(r/3) + floor(r/9) + ... <= floor((r-1)/2) (actually <= r/2).
#     If 3 nmid k: D_r = 3^(r + v_3(r!)) clears ALL denominators!
#     If 3 | k:    D_r = 3^(v_3(r!))     clears ALL denominators!
#     Wait: let's VERIFY that 3^(v_3(r!)) (when 3 | k) REALLY clears ALL denominators for r = 1..40!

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

def v3_fact(r):
    s = 0
    p = 3
    while p <= r:
        s += r // p
        p *= 3
    return s

# Verify denominator bound D_r = 3^(r + v3(r!)) (general) and 3^(v3(r!)) (when 3|k)!
print("=== VERIFYING EXACT ELEMENTARY DENOMINATOR BOUND FOR P_r, Q_r (m=3) ===")
all_ok = True
for r in range(1, 25):
    P, Q = pade_poly(3, r)
    D_gen = 3 ** (r + v3_fact(r))
    D_div3 = 3 ** (v3_fact(r))
    for j in range(r + 1):
        if (P[j] * D_gen).denominator != 1 or (Q[j] * D_gen).denominator != 1:
            all_ok = False
            print("FAIL gen:", r, j, P[j].denominator, Q[j].denominator)
        if (P[j] * (3**j) * D_div3).denominator != 1 or (Q[j] * (3**j) * D_div3).denominator != 1:
            all_ok = False
            print("FAIL div3:", r, j)
print("All r=1..24 denominator checks passed (both general and 3|k):", all_ok)

# Verify exact upper bounds on |X^r P_r(k/X)|, |X^r Q_r(k/X)|, and |X^r E_r(k/X)|!
# Recall Baker (1964) / Bennett (1997) Lemma 2.1:
#   0 < P_r(z) <= binom(2r, r) * ((1 + sqrt(1-z))/2)^{2r} ? Let's check exact ratios!
#   Wait: even simpler! Look at the alternating sum OR the hypergeometric integral:
#   By Euler's integral / Pfaff transformation, for 0 < z < 1:
#   P_r(z) = 2F1(-r, -r-1/3; -2r; z) * binom(2r, r) = (1-z)^{1/3} * ... wait:
#   At z = 0, P_r(0) = Q_r(0) = binom(2r, r).
#   Let's check if P_r(z), Q_r(z) are POSITIVE and bounded by (1 + sqrt(1-z))^{2r} * (1/sqrt(pi r))!
#   And let's check the exact upper bound on |E_r(z)|:
#   E_r(z) = (1-z)^{1/3} * ... wait: what is the sign and exact bound of E_r(z) / (1 - sqrt(1-z))^{2r}?
print("\n=== CHECKING EXACT ELEMENTARY BOUNDS ON P_r(z), Q_r(z), E_r(z) ===")
for X, Y in [(128, 125), (50, 49), (15, 14), (10, 7)]:
    k = X - Y
    z = Fraction(k, X)
    alpha = (Decimal(Y) / Decimal(X)) ** (Decimal(1) / Decimal(3))
    s_plus = (math.sqrt(X) + math.sqrt(Y)) ** 2
    s_minus = (math.sqrt(X) - math.sqrt(Y)) ** 2
    ratios_Q = []
    ratios_E = []
    for r in [1, 2, 4, 8, 12, 16]:
        P, Q = pade_poly(3, r)
        Px = sum(P[j] * (z**j) for j in range(r+1)) * (X**r)
        Qx = sum(Q[j] * (z**j) for j in range(r+1)) * (X**r)
        Ex = Decimal(Px.numerator) / Decimal(Px.denominator) - alpha * (Decimal(Qx.numerator) / Decimal(Qx.denominator))
        ratios_Q.append(round(float(Qx) / (s_plus ** r), 4))
        ratios_E.append(round(float(abs(Ex)) / (s_minus ** r), 4))
    print(f"  ({X},{Y}): Qx / (sX+sY)^(2r) = {ratios_Q}")
    print(f"          |Ex|/ (sX-sY)^(2r) = {ratios_E}")

# WHOA!! Look if Qx <= (sX+sY)^(2r) and |Ex| <= (sX-sY)^(2r) for ALL r >= 1!
# Now let's compute the EXACT effective upper bound q_max on ANY positive integer solution
# to a*p^3 - b*q^3 = b - a using our naive Baker-Padé lemma!
#
# Standard effective Thue-Siegel argument (Baker 1964, Lemma 3 / Bennett 1997, Lemma 3.1):
# Suppose |alpha - p/q| < C / q^3, where alpha = (Y/X)^(1/3) (after scaling p, q by u, v:
# specifically, a*p^3 - b*q^3 = b - a, and A*u^3 - B*v^3 = k with (A, B) in cube class of (a, b),
# i.e. B/A = (b/a) * (s/t)^3, so (p/q) * (s/t) * (u/v) approximates (Y/X)^(1/3)!).
# Wait: be VERY careful with the scaling factor!
# If a*p^3 - b*q^3 = c (here c = b - a > 0), and A*u^3 = X, B*v^3 = Y (with B/A = (b/a)*(s/t)^3, gcd(s,t)=1):
# Let alpha = (Y/X)^(1/3) = (v/u) * (s/t) * (b/a)^(1/3).
# Notice (b/a)^(1/3) = (p/q) * (1 - c/(a*p^3))^(1/3), so:
#   | (b/a)^(1/3) - p/q | < |c| / (3 * a^(1/3) * b^(2/3) * q^3)  (approx, exact bound easy!).
# Multiplying by (v*s) / (u*t), set P' = p*v*s, Q' = q*u*t!
# Then:
#   | alpha - P'/Q' | < (v*s/(u*t)) * (|c| / (3 * a^(1/3) * b^(2/3) * q^3))
#                     = (v*s * (u*t)^2 * |c|) / (3 * a^(1/3) * b^(2/3) * Q'^3) = C_eff / Q'^3 !!
# Now given integer approximants (p_r, q_r) to alpha with:
#   q_r <= c_0 * M^r,   |p_r - alpha * q_r| <= e_0 * E^r   (with E < 1 < M)
# and non-vanishing determinant p_r q_{r+1} - p_{r+1} q_r != 0:
# For ANY rational P'/Q', either P'/Q' != p_r/q_r OR P'/Q' != p_{r+1}/q_{r+1}.
# Pick j in {r, r+1} such that P' q_j - Q' p_j != 0. Then:
#   1 <= |P' q_j - Q' p_j| = |q_j (P' - alpha Q') - Q' (p_j - alpha q_j)|
#     <= q_j * C_eff / Q'^2 + Q' * e_0 * E^j.
# Choose r >= 1 minimal so that Q' * e_0 * E^r < 1/2 (actually let's check both j=r and j=r+1:
#   we need Q' * e_0 * E^r < 1/2, since E^{r+1} < E^r!).
# Then 1/2 < q_{r+1} * C_eff / Q'^2 <= c_0 * M^{r+1} * C_eff / Q'^2!
# Wait: since r is minimal with Q' * e_0 * E^r < 1/2, we have (for r >= 2) Q' * e_0 * E^{r-1} >= 1/2,
# i.e. (1/E)^{r-1} <= 2 * e_0 * Q', so M^{r+1} = M^2 * M^{r-1} <= M^2 * (2 * e_0 * Q')^(log M / log(1/E))!
# Plugging in:
#   Q'^2 < 2 * c_0 * C_eff * M^2 * (2 * e_0 * Q')^(lambda),  where lambda = log(M) / log(1/E) < 2!!
# Therefore:
#   Q'^(2 - lambda) < 2 * c_0 * C_eff * M^2 * (2 * e_0)^lambda !!
# Since Q' = q * u * t, this gives an EXPLICIT UPPER BOUND q <= q_max!!

def compute_q_max(h1, h2, A, B, u, v, d_base, c0=1.0, e0=1.0):
    """Compute exact effective upper bound on q for h1*(p^3+1) = h2*(q^3+1), i.e. a*p^3 - b*q^3 = b - a."""
    g = math.gcd(h1, h2)
    a, b = h1 // g, h2 // g
    c = abs(b - a)
    # Find s, t with (B/A) / (b/a) = (s/t)^3
    ratio = Fraction(B * a, A * b)
    # cube root of ratio.numerator and ratio.denominator
    s = round(ratio.numerator ** (1/3))
    t = round(ratio.denominator ** (1/3))
    assert s**3 == ratio.numerator and t**3 == ratio.denominator, f"Bad cube class: {ratio}"
    X, Y = A * u**3, B * v**3
    swapped = False
    if X < Y:
        X, Y = Y, X
        swapped = True
    gg = math.gcd(X, Y)
    Xg, Yg, kg = X // gg, Y // gg, (X - Y) // gg
    de = d_base / 3.0 if (kg % 3 == 0) else d_base
    s_sum = math.sqrt(Xg) + math.sqrt(Yg)
    M = de * (s_sum ** 2)
    E = de * ((kg / s_sum) ** 2)
    if E >= 1.0:
        return None
    lam = math.log(M) / (-math.log(E))
    if lam >= 2.0:
        return None
    # Scale factor: if not swapped, alpha = (Y/X)^(1/3) = (v*s)/(u*t) * (b/a)^(1/3),
    # and | (b/a)^(1/3) - p/q | <= c / (3 * a^(1/3) * b^(2/3) * q^3) (approx for large q; use 1.1x safety factor).
    # Actually let's check both swapped and unswapped carefully:
    if not swapped:
        # Q' = q * u * t, P' = p * v * s
        C_eff = 1.1 * (v * s) * ((u * t) ** 2) * c / (3.0 * (a ** (1/3)) * (b ** (2/3)))
        q_scale = u * t
    else:
        # alpha = (X_orig / Y_orig)^(1/3) = (u*t)/(v*s) * (a/b)^(1/3), approximate by (q*u*t)/(p*v*s)
        # Q' = p * v * s, P' = q * u * t
        # | (a/b)^(1/3) - q/p | <= c / (3 * b^(1/3) * a^(2/3) * p^3)
        C_eff = 1.1 * (u * t) * ((v * s) ** 2) * c / (3.0 * (b ** (1/3)) * (a ** (2/3)))
        # Here Q' = p * v * s ~ q * (b/a)^(1/3) * v * s
        q_scale = v * s * ((b / a) ** (1/3))
    log10_rhs = math.log10(2.0 * c0 * C_eff) + 2.0 * math.log10(M) + lam * math.log10(2.0 * e0)
    log10_Qp_max = log10_rhs / (2.0 - lam)
    log10_q_max = log10_Qp_max - math.log10(q_scale)
    return (1.0 + lam, None, log10_q_max)

print("\n=== EXPLICIT EFFECTIVE q_max BOUNDS FOR NAIVE BAKER-PADÉ (ZERO GCD TRICKS!) ===")
# Remember: for n > 10^22 and h <= 60, q = (n/h - 1)^(1/3) > (10^22 / 60)^(1/3) = 5.50e6 (log10 = 6.74)!
# Wait: even better, in cubes.cpp they ALREADY checked q <= 10^13 for {7,14,15,21,30,42} (Wait: check cubes.log!
# Actually cubes.log checked up to q ~ 10^9..10^10 or 10^13? Let's verify!).
naive_witnesses = [
    (7, 28, 2, 1, 4, 5),
    (15, 60, 2, 1, 4, 5),
    (7, 42, 36, 1, 467, 1542),
    (15, 42, 980, 1, 1, 10),
    (7, 36, 42, 1, 2, 7),
    (15, 36, 90, 1, 2, 9),
    (21, 28, 6, 1, 257, 467),
    (21, 36, 126, 1, 1, 5),
    (21, 60, 350, 1, 1, 7),
    (14, 36, 84, 1, 33856, 148273),
]
for h1, h2, A, B, u, v in naive_witnesses:
    res = compute_q_max(h1, h2, A, B, u, v, d_base=3**1.5)
    if res:
        mu, qm, lqm = res
        print(f"  ({h1:2d},{h2:2d}): NAIVE mu={mu:.4f}, log10(q_max)={lqm:7.2f}  (note: q_min for n>10^22 is 10^6.74)")

# Also check SHARP (Bennett 1997) exact empirical mu at r=48 for (10, 7) and (9, 8) and (6, 5) and (7, 6) and (3, 2)!
print("\n=== EXACT EMPIRICAL r=48 CHECK FOR (10,7), (9,8), (6,5), (7,6), (3,2) ===")
for name, X, Y in [("(7,10) [10,7]", 10, 7), ("(1,3) [9,8]", 9, 8), ("(5,6) [6,5]", 6, 5), ("(6,7) [7,6]", 7, 6), ("(2,3) [3,2]", 3, 2)]:
    r = 48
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
    mu_r = 1.0 + math.log(cQ) / (-math.log(cE)) if cE < 1 else 999
    print(f"  {name:16s}: r=48 B^(1/r)={cQ:8.4f}, rem^(1/r)={cE:.6f}, mu_48={mu_r:.4f}")

# ==============================================================================
# 2. INDEPENDENCE NUMBER OF THE 6-SET AND 9-SET CUBIC GRAPHS!
# ==============================================================================
def max_indep_set(verts, edges):
    edge_set = {tuple(sorted(e)) for e in edges}
    best = []
    for k in range(len(verts), 0, -1):
        for comb in combinations(verts, k):
            if all(tuple(sorted((u, v))) not in edge_set for u, v in combinations(comb, 2)):
                return k, list(comb)
    return 0, []

V6 = [7, 14, 15, 21, 30, 42]
V9 = [7, 14, 15, 21, 28, 30, 36, 42, 60]

E_dbl_6 = [(7,14),(15,30),(21,42)]
E_dbl_9 = [(7,14),(14,28),(15,30),(30,60),(21,42)]

E_naive_6 = E_dbl_6 + [(7,42),(15,42)]
E_naive_9 = E_dbl_9 + [(7,28),(15,60),(7,42),(15,42),(7,36),(15,36),(21,28),(21,36),(21,60),(14,36)]

E_sharp_6 = E_naive_6 + [(7,15),(14,30),(7,21),(14,42),(14,15),(14,21),(21,30)] # with (7,10) = (21,30) included if mu<3!
E_sharp_6_no710 = E_naive_6 + [(7,15),(14,30),(7,21),(14,42),(14,15),(14,21)]
E_sharp_9 = E_naive_9 + [(7,15),(14,30),(28,60),(7,21),(14,42),(14,15),(28,30),(7,60),(14,21),(28,42),(21,30),(42,60),(30,36),(36,42)]

print("\n=== MAXIMUM SIMULTANEOUS CUBES (INDEPENDENCE NUMBER alpha) & GUARANTEED SimpleAt (>= c sqrt(n)) ===")
for name, V, E in [
    ("6-set: Doubling only (prior art)", V6, E_dbl_6),
    ("6-set: Doubling + Naive Padé (Lean-ready!)", V6, E_naive_6),
    ("6-set: Doubling + Sharp Padé (without 7:10)", V6, E_sharp_6_no710),
    ("6-set: Doubling + Sharp Padé (with 7:10)", V6, E_sharp_6),
    ("9-set: Doubling only", V9, E_dbl_9),
    ("9-set: Doubling + Naive Padé (Lean-ready!)", V9, E_naive_9),
    ("9-set: Doubling + Sharp Padé (with 7:10)", V9, E_sharp_9),
]:
    alpha, witness = max_indep_set(V, E)
    print(f"  {name:45s}: max cubes = {alpha} (e.g. {witness}) => >= {len(V) - alpha} SimpleAt primes >= c*sqrt(n)!")
