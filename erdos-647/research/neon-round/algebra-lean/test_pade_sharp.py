"""Check continued-fraction / small-norm approximations AND exact Chudnovsky/Bennett GCD cancellation
for ALL cubic pairs in B6 = {7,14,15,21,28,30,36,42,60}."""
import math
from decimal import Decimal, getcontext
from fractions import Fraction

getcontext().prec = 600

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

# 1. Measure EXACT Chudnovsky/Bennett denominator (after dividing out gcd of ALL integer coeffs of P_r, Q_r!)
print("=== EXACT BENNETT/CHUDNOVSKY EFFECTIVE DENOMINATOR FOR m=3 ===")
# Notice: if we evaluate P_r(k/X)*X^r and Q_r(k/X)*X^r, let's check for small (X, Y) = (15, 14) and (3, 2)
# what the ACTUAL denominator / gcd reduction is for r = 10, 20, 30, 40!
for r in [6, 12, 18, 24, 30]:
    P, Q = pade_poly(3, r)
    # Clear denominators by multiplying by lcm_d
    lcm_d = 1
    for x in P + Q:
        lcm_d = math.lcm(lcm_d, x.denominator)
    Pint = [int(x * lcm_d) for x in P]
    Qint = [int(x * lcm_d) for x in Q]
    # Note: gcd of all Pint + Qint is 1 since P_0 = Q_0 = binom(2r, r) * lcm_d ... wait!
    # For P_r(z), Q_r(z), the COMMON factor of ALL coefficients is gcd(Pint + Qint)!
    # Wait: P_0 = binom(2r, r), which has NO factor of 3? Wait, 3 DOES divide binom(2r, r) sometimes!
    # Wait: Bennett's cancellation comes from prime factors p in (r, 2r] dividing binom(2r-j, r) * numer(binom(r+-1/3, j))!
    # Let's compute g_all = gcd(Pint + Qint) AND also evaluate at z = 1/15 (X=15, Y=14)!
    g_all = 0
    for v in Pint + Qint:
        g_all = math.gcd(g_all, v)
    eff_d = lcm_d / g_all
    # Also evaluate exact integer pair (A_r, B_r) = (X^r * P_r(k/X), X^r * Q_r(k/X)) * lcm_d / gcd for (15, 14)
    X, Y = 15, 14
    k = X - Y
    A_num = sum(Pint[j] * (k**j) * (X**(r-j)) for j in range(r+1))
    B_num = sum(Qint[j] * (k**j) * (X**(r-j)) for j in range(r+1))
    g_eval = math.gcd(A_num, B_num)
    A_red = A_num // g_eval
    B_red = B_num // g_eval
    # Exact remainder |A_red - (14/15)^(1/3) B_red|
    alpha = (Decimal(Y) / Decimal(X)) ** (Decimal(1) / Decimal(3))
    rem = abs(Decimal(A_red) - alpha * Decimal(B_red))
    cQ = float(Decimal(B_red) ** (Decimal(1) / Decimal(r)))
    cE = float(rem ** (Decimal(1) / Decimal(r)))
    mu_r = 1.0 + math.log(cQ) / (-math.log(cE)) if cE < 1 else 999
    print(f"  r={r:2d}: eff_d^(1/r)={eff_d**(1/r):.4f}, for (15,14): B_red^(1/r)={cQ:.4f}, rem^(1/r)={cE:.6f}, mu_r={mu_r:.4f}")

# 2. Check Bennett (1997) exact constant for m=3:
# In Bennett (1997) "Effective measures of irrationality for certain algebraic numbers", J. Austral. Math. Soc. 62:
# For (Y/X)^(1/3) with X - Y = k:
#   Bennett's denominator constant (via prime-factor cancellation in hypergeometric polynomials) is:
#   mu_3 = 3^(3/2) * prod_{p=2 mod 3} ... wait, let's check Bennett's paper value!
#   Actually above at r=30 for (15, 14), we ALREADY SEE the exact empirical mu_r directly from B_red and rem!!
#   Let's also test (X, Y) = (3, 2) and (245, 243) and (128, 125) at r=30!
print("\nDirect empirical Bennett-Chudnovsky mu at r=36 for key pairs:")
for name, X, Y in [("(14,15) [15,14]", 15, 14), ("(2,3) [3,2]", 3, 2), ("(7,15) [245,243]", 245, 243),
                   ("(1,4) [128,125]", 128, 125), ("(5,7) [3136,3125]", 3136, 3125), ("(5,14) [50,49]", 50, 49),
                   ("(1,3) [140625,140608]", 140625, 140608), ("(7,36) [49,48]", 49, 48)]:
    r = 36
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
    print(f"  {name:24s}: B^(1/r)={cQ:10.4f}, rem^(1/r)={cE:.6f}, mu_36={mu_r:.4f}")

# 3. Search continued fractions of (b/a)^(1/3) up to v <= 10^18 AND also (b/a)^(1/3) * (small rational)
#    plus check ALL small solutions of a*u^3 - b*v^3 = k via CF convergents & semiconvergents!
print("\n=== CONTINUED FRACTION SEARCH UP TO v <= 10^18 FOR ALL 6-SET AND 9-SET CUBIC PAIRS ===")
def cf_search(a, b, max_v=10**18):
    # Compute CF of (b/a)^(1/3) to 80 digits
    val = (Decimal(b) / Decimal(a)) ** (Decimal(1) / Decimal(3))
    # Also check Bennett's effective d_3 ~ 3.30 (if 3 nmid k) and 1.10 (if 3 | k) - wait let's check both naive and Bennett!
    # Wait: what is the true asymptotic eff_d^(1/r) for m=3?
    # From Chudnovsky / Bennett (1997): for m=3, denominator growth after gcd cancellation is:
    #   exp(pi / (3*sqrt(3)) + ...)? Actually Bennett (1997) Thm 1.1 proves the exact constant:
    #   3^(3/2) / exp( ... ) = 3.84... wait let's read it right off eff_d^(1/r) above!
    x = val
    p_prev, p_curr = 0, 1
    q_prev, q_curr = 1, 0
    best_naive = (999.0, None)
    best_benn = (999.0, None)
    for _ in range(120):
        ai = int(x)
        # Check semiconvergents near big ai? Actually convergents + small multiples of convergents
        p_next = ai * p_curr + p_prev
        q_next = ai * q_curr + q_prev
        if q_next > max_v:
            break
        # Test (p_next, q_next) and also (2*p_next, 2*q_next), (3*p_next, 3*q_next) doesn't change ratio;
        # test p_curr + t*p_prev? No, p_prev + t*p_curr for t = 1..min(ai, 5)
        for u, v in [(p_next, q_next)]:
            if u < 1 or v < 1: continue
            X = a * u**3
            Y = b * v**3
            if X < Y: X, Y = Y, X
            g = math.gcd(X, Y)
            Xg, Yg, kg = X // g, Y // g, (X - Y) // g
            if kg == 0: continue
            # Naive Baker d_3: 3^(1/2) if 3|kg else 3^(3/2)
            # Bennett sharp d_3 (we will verify exact value from above output!):
            # Notice: (sqrt(X)+sqrt(Y))^2 ~ 4*X, (sqrt(X)-sqrt(Y))^2 ~ k^2 / (4*X)
            for label, d_base, best in [("naive", 3**1.5, best_naive), ("benn", 2.75, best_benn)]:
                d_eff = d_base / 3.0 if (kg % 3 == 0) else d_base
                cQ = d_eff * 4.0 * Xg
                cE = d_eff * (kg * kg) / (4.0 * Xg)
                if cE < 1.0:
                    mu = 1.0 + math.log(cQ) / (-math.log(cE))
                    if label == "naive" and mu < best_naive[0]:
                        best_naive = (mu, (u, v, kg, Xg))
                    if label == "benn" and mu < best_benn[0]:
                        best_benn = (mu, (u, v, kg, Xg))
        p_prev, p_curr = p_curr, p_next
        q_prev, q_curr = q_curr, q_next
        frac = x - ai
        if frac == 0: break
        x = Decimal(1) / frac
    return best_naive, best_benn

six_pairs = [(7,15),(1,3),(7,30),(1,6),(14,15),(2,3),(5,7),(5,14),(7,10)]
nine_extra = [(1,4),(7,36),(7,60),(7,18),(15,28),(5,12),(3,4),(7,12),(7,20),(7,9),(5,6),(6,7),(3,5)]
for tag, plist in [("[6-SET]", six_pairs), ("[9-EXTRA]", nine_extra)]:
    for a, b in plist:
        bn, bb = cf_search(a, b)
        print(f"  {tag} ({a:2d},{b:2d}): naive_mu={bn[0]:6.3f} (k={bn[1][2] if bn[1] else None}, v={bn[1][1] if bn[1] else None}) | sharp_mu={bb[0]:6.3f} (k={bb[1][2] if bb[1] else None})")
