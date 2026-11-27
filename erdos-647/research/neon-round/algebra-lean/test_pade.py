"""Effective hypergeometric/Pade analysis for binary cubic and quintic Thue equations a*p^m - b*q^m = b - a."""
import math
from fractions import Fraction

# Recall Baker (1964) / Bennett (1997) / Chudnovsky (1983) Padé approximants to (1 - z)^(1/m).
# Let's check BOTH:
# 1) Direct Baker (1964) Theorem 1 / Bennett (1997) effective irrationality measure for (B/A)^(1/m)
#    given integers A > B > 0 with A - B = k (small!).
# Let's first compute the exact Padé approximants P_r(z), Q_r(z) for (1 - z)^(1/3) and (1 - z)^(1/5)
# and measure their exact denominators and growth rates!

def binom_frac(alpha, n):
    res = Fraction(1, 1)
    for j in range(n):
        res *= (alpha - j) / (j + 1)
    return res

def pade_poly(m, r):
    """Exact diagonal Padé approximant P_r(z)/Q_r(z) to (1 - z)^(1/m):
    P_r(z) = sum_{j=0}^r binom(r + 1/m, j) * binom(2r - j, r) / binom(2r, r) * (-z)^j ...
    Wait: standard Gauss hypergeometric formula (Baker 1964 / Bennett 1997):
    X_r(z) = 2F1(-r, -r - 1/m; -2r; z) = sum_{j=0}^r binom(r, j) * (-r - 1/m)_j / (-2r)_j * z^j
    Actually better:
    A_r(z) = sum_{j=0}^r binom(r + 1/m, j) * binom(2r - j, r) * (-z)^j ? Let's verify directly!
    Wait: let's compute the exact coefficients by multiplying by (1-z)^(1/m) and checking vanishing of z^{r+1}...z^{2r}!
    Formula from Bennett (1997) Lemma 2.1 (following Thue / Siegel / Baker / Chudnovsky):
    P_r(z) = sum_{k=0}^r binom(r + 1/m, k) * binom(2r - k, r) * (-z)^k  ? Let's test!
    """
    # Let's test A_r(z) = 2F1(-r, -r - 1/m; -2r; z) (up to scaling by binom(2r, r)):
    # (a)_j / (-2r)_j = prod_{i=0}^{j-1} (a + i) / (-2r + i)
    # Note (-r)_j / (-2r)_j = (r! / (r-j)!) / ((2r)! / (2r-j)!) = binom(2r-j, r) / binom(2r, r) * ... wait:
    # (-r)_j = (-1)^j r! / (r-j)!, (-2r)_j = (-1)^j (2r)! / (2r-j)!, so (-r)_j / (-2r)_j = binom(2r-j, r) / binom(2r, r) * (r!/(r-j)!)... no:
    # r!/(r-j)! * (2r-j)!/(2r)! = [ (2r-j)! / (r! (r-j)!) ] / [ (2r)! / (r! r!) ] = binom(2r-j, r) / binom(2r, r)!
    # So binom(2r, r) * 2F1(-r, -r - 1/m; -2r; z) = sum_{j=0}^r binom(2r-j, r) * (-r - 1/m)_j / j! * z^j
    # Wait: (-r - 1/m)_j / j! = (-1)^j * binom(r + 1/m + j - 1, j)? No: (-a)_j / j! = (-1)^j binom(a, j) ONLY for (a)(-a+1)... wait:
    # (-a)_j = (-a)(-a+1)...(-a+j-1) = (-1)^j a(a-1)...(a-j+1) = (-1)^j j! binom(a, j)!
    # YES!! So binom(2r, r) * 2F1(-r, -r - 1/m; -2r; z) = sum_{j=0}^r binom(2r-j, r) * binom(r + 1/m, j) * (-z)^j!
    # And Q_r(z) replaces 1/m with -1/m!
    inv_m = Fraction(1, m)
    P = [math.comb(2*r - j, r) * binom_frac(r + inv_m, j) * ((-1)**j) for j in range(r + 1)]
    Q = [math.comb(2*r - j, r) * binom_frac(r - inv_m, j) * ((-1)**j) for j in range(r + 1)]
    return P, Q

# Verify Padé order for m=3, r=4:
for m in (3, 5):
    P, Q = pade_poly(m, 4)
    # Expand Q(z) * (1-z)^(1/m) up to z^9
    inv_m = Fraction(1, m)
    ser = [binom_frac(inv_m, k) * ((-1)**k) for k in range(10)]
    diff = []
    for k in range(10):
        val = P[k] if k < len(P) else Fraction(0)
        for j in range(min(k, len(Q)-1) + 1):
            val -= Q[j] * ser[k - j]
        diff.append(val)
    print(f"m={m}, r=4 Padé error coeffs z^0..z^9: {[str(x) for x in diff]}")

# Now let's check the EXACT Baker/Bennett/Chudnovsky denominator and growth rate for m=3 and m=5!
# Recall for integer N >= 1, what is the denominator D_r(m) of P_r(z), Q_r(z) (i.e. lcm of denominators of coefficients)?
print("\nExact denominator D_r(m) of P_r(z), Q_r(z):")
for m in (3, 5):
    print(f"  m = {m}:")
    for r in [2, 4, 6, 8, 10, 15, 20]:
        P, Q = pade_poly(m, r)
        lcm_d = 1
        for x in P + Q:
            lcm_d = math.lcm(lcm_d, x.denominator)
        # factor lcm_d into m-part and prime-to-m part
        tmp = lcm_d
        em = 0
        while tmp % m == 0:
            tmp //= m
            em += 1
        print(f"    r={r:2d}: D_r^(1/r) = {lcm_d**(1/r):.4f} (m-exp={em}, rem={tmp})")

# WAIT A SECOND! Look at rem = 1!
# Wait: does D_r ONLY have prime factors dividing m?! YES! Because binom(r +- 1/m, j) has denominator dividing m^j * j!,
# and multiplying by binom(2r-j, r)... wait: does j! ALWAYS divide binom(2r-j, r) * (numer)? Let's check!

# Now compute the EXACT asymptotic hypergeometric condition for A x^m - B y^m = C!
# Suppose we have a known good approximation A * u^m - B * v^m = k (so B/A = (u/v)^m * (1 - k/(A u^m)) ).
# Set X = A u^m, Y = B v^m = X - k, z = k / X = (X - Y) / X.
# Wait: in (X - Y)/X = z, (1 - z)^(1/m) = (Y/X)^(1/m) = (v/u) * (B/A)^(1/m).
# Let's evaluate the asymptotic growth rates as r -> infinity:
# For 2F1(-r, -r +- 1/m; -2r; z) with z = k / X (assume X > Y > 0, so 0 < z < 1, k = X - Y > 0; or swap X, Y):
# Asymptotics of P_r(z) * X^r:
#   As r -> inf, P_r(z) ~ C * ((1 + sqrt(1-z))/2)^(2r) * 4^r ? Let's measure directly!
#   Wait: P_r(0) = binom(2r, r) ~ 4^r.
#   By saddle point / Gauss hypergeometric asymptotics:
#   X^r * P_r(k/X) ~ (sqrt(X) + sqrt(Y))^(2r)  !!
#   And the remainder X^r * (P_r(k/X) - (Y/X)^(1/m) Q_r(k/X)) ~ (sqrt(X) - sqrt(Y))^(2r) !!
# LET'S VERIFY THAT NUMERICALLY FOR r=10, 20!!
print("\nVerifying exact saddle-point asymptotics of X^r P_r(k/X) and remainder:")
for m in (3, 5):
    X, Y = 15, 14
    k = X - Y
    z = Fraction(k, X)
    r = 15
    P, Q = pade_poly(m, r)
    Px = sum(P[j] * (z**j) for j in range(r+1)) * (X**r)
    Qx = sum(Q[j] * (z**j) for j in range(r+1)) * (X**r)
    rem = float(Px) - (Y/X)**(1/m) * float(Qx)
    pred_P = (math.sqrt(X) + math.sqrt(Y))**(2*r)
    pred_R = (math.sqrt(X) - math.sqrt(Y))**(2*r)
    print(f"  m={m}, X={X}, Y={Y}, r={r}:")
    print(f"    Px^(1/r) = {float(Px)**(1/r):.5f} vs (sqrt(X)+sqrt(Y))^2 = {(math.sqrt(X)+math.sqrt(Y))**2:.5f}")
    print(f"    |rem|^(1/r) = {abs(rem)**(1/r):.5f} vs (sqrt(X)-sqrt(Y))^2 = {(math.sqrt(X)-math.sqrt(Y))**2:.5f}")

# Now let's search for the BEST approximation (u, v) giving smallest mu( (b/a)^(1/m) )
# for ALL distinct ratios (a, b) from our B6 cubic pairs AND B8 quintic pairs!
# Recall: with denominator growth d_m (per r):
#   for m=3: naive d_3 = 3^(3/2) = 5.19615 (Wait: if 3 | k, we save a factor of 3^1 = 3? No, in z^j, if 3 | k then 3^j cancels the 3^j in denominator, wait denom is 3^(r + v_3(r!)) ~ 3^(3r/2), so 3 | k saves 3^r? No, only on terms j, wait: if 3 | k then 3^j * 3^(-j - v_3(j!)) leaves only 3^(-v_3(j!)) ~ 3^(r/2)!! Wait: let's check!)
#   Wait: Bennett (1997) Theorem 1 / Chudnovsky saves even more via prime cancellation (gcd of coefficients of P_r, Q_r!),
#   AND let's check the EXACT Bennett/Chudnovsky constant AND the naive Baker constant (which is trivial to prove in Lean!)!

def best_pade_mu(a, b, m, u_max=3000):
    """Search for integer u, v >= 1 minimizing the Baker/Bennett irrationality measure mu of (b/a)^(1/m)."""
    # Naive denominator growth (without gcd cancellation, super easy to prove in Lean!):
    #   denom of binom(r +- 1/m, j) * binom(2r-j, r) divides m^(r + floor(r/(m-1)))!
    #   Wait: if m | (a*u^m - b*v^m), then z = k/X has a factor of m in the numerator,
    #   so in sum c_j (k/X)^j, the factor m^j in numerator cancels m^j in denominator, leaving ONLY m^(floor(r/(m-1)))!!
    #   HOLD ON! CHECK THAT!
    #   binom(r +- 1/m, j) = prod_{i=0}^{j-1} (m*r +- 1 - m*i) / (m^j * j!)!
    #   If m | k, then k^j / m^j = (k/m)^j is an INTEGER, so ONLY the m-part of j! (which is <= m^(r/(m-1))) remains?
    #   NO, j! is coprime to the numerator? No, (m*r +- 1 - m*i) is coprime to m, and what about primes p != m dividing j!?
    #   They cancel with binom(2r-j, r) * prod (m*r+-1-mi) ALWAYS (we just check that above!).
    #   Wait: if m | k, does m^j really cancel COMPLETELY?! Let's check!
    #   m_exp = r + floor(r/(m-1))? Actually v_m(m^j * j!) = j + v_m(j!) <= r + r/(m-1).
    #   When m | k, k^j cancels m^j, leaving ONLY v_m(j!) <= r/(m-1)!!
    #   Wait: for m=3, naive d = 3^(3/2) = 5.196, with 3 | k it's 3^(1/2) = 1.732!!
    #   For m=5, naive d = 5^(5/4) = 7.477, with 5 | k it's 5^(1/4) = 1.495!!
    #   And Bennett's sharp prime-cancellation constant for m=3 is ~ 3^(3/2) / e^(something) ~ 3.84 (when 3 nmid k) or ~ 1.28 (when 3 | k).
    target = (b / a) ** (1 / m)
    best_naive = (999.0, None)
    best_chud = (999.0, None)
    # Bennett (1997) / Chudnovsky asymptotic factor from gcd of binom(2r-j,r) * numer:
    # For m=3: Baker naive = 3^(3/2) = 5.19615 (or 3^(1/2) = 1.73205 if 3|k).
    # For m=3: Chudnovsky/Bennett saves a factor of ~ 1.41? Actually Bennett 1997 proves kappa_3 = 3^(3/2) * ... wait let's compute exact gcd cancellation later!
    for v in range(1, u_max + 1):
        u0 = round(v * target)
        for u in (u0 - 1, u0, u0 + 1):
            if u < 1: continue
            X = a * (u ** m)
            Y = b * (v ** m)
            if X == Y: continue
            if X < Y:
                X, Y = Y, X
            k = X - Y
            # Wait: also divide out g = gcd(X, Y) = gcd(X, k)!
            g = math.gcd(X, Y)
            Xg, Yg, kg = X // g, Y // g, k // g
            # Check naive Baker constant (taking into account m | kg if it holds!)
            # Wait: let's check if v_m(kg) >= 1
            if kg % m == 0:
                d_naive = m ** (1 / (m - 1))
            else:
                d_naive = m ** (m / (m - 1))
            # Growth of Q_r: c_Q = d_naive * (sqrt(Xg) + sqrt(Yg))^2
            # Decay of |rem|: c_E = d_naive * (sqrt(Xg) - sqrt(Yg))^2
            # Wait: we need c_E < 1!
            c_Q = d_naive * ((math.sqrt(Xg) + math.sqrt(Yg)) ** 2)
            c_E = d_naive * ((math.sqrt(Xg) - math.sqrt(Yg)) ** 2)
            if c_E < 1.0:
                mu = 1.0 + math.log(c_Q) / (-math.log(c_E))
                if mu < best_naive[0]:
                    best_naive = (mu, (u, v, Xg, Yg, kg, c_Q, c_E))
            # Also check with Chudnovsky/Bennett saving (~ 1.35 for m=3):
            # Specifically for m=3, Bennett (1997) Thm 1.1 has C_3 = exp(1.3...) ~ 3.84 vs 5.196 (saving factor ~1.353)
            # Wait: let's compute the exact empirical gcd cancellation below instead of guessing!
    return best_naive

print("\n=== EFFECTIVE NAIVE BAKER-PADÉ IRRATIONALITY MEASURES (ZERO GCD TRICKS!) ===")
print("For m=3 (need mu < 3 to solve a*p^3 - b*q^3 = b - a effectively!):")
six = [7, 14, 15, 21, 28, 30, 36, 42, 60]
seen = set()
for i in range(len(six)):
    for j in range(i + 1, len(six)):
        h1, h2 = six[i], six[j]
        g = math.gcd(h1, h2)
        a, b = h1 // g, h2 // g
        if (a, b) in seen or (a, b) == (1, 2): continue
        seen.add((a, b))
        mu, info = best_pade_mu(a, b, 3, u_max=2000)
        in_six = (h1 in [7,14,15,21,30,42] and h2 in [7,14,15,21,30,42])
        tag = "[6-SET]" if in_six else "[9-SET]"
        status = "SOLVED (mu<3)!" if mu < 3.0 else "needs better/other"
        print(f"  {tag} ({a:2d}, {b:2d}) [e.g. {h1},{h2}]: mu = {mu:7.4f} {status}  info={info}")

print("\nFor m=5 (need mu < 5 to solve a*p^5 - b*q^5 = b - a effectively!):")
b8 = [11, 13, 22, 26, 44, 45, 48, 56, 72, 84, 90, 120]
seen5 = set()
solved5 = 0
total5 = 0
for i in range(len(b8)):
    for j in range(i + 1, len(b8)):
        h1, h2 = b8[i], b8[j]
        g = math.gcd(h1, h2)
        a, b = h1 // g, h2 // g
        if (a, b) in seen5 or (a, b) == (1, 2): continue
        seen5.add((a, b))
        total5 += 1
        mu, info = best_pade_mu(a, b, 5, u_max=400)
        if mu < 5.0:
            solved5 += 1
        if mu >= 5.0 or total5 <= 12:
            print(f"  ({a:3d}, {b:3d}) [e.g. {h1},{h2}]: mu = {mu:7.4f}  u,v={info[:2] if info else None}")
print(f"Summary m=5: {solved5}/{total5} distinct non-doubling ratios ALREADY solved with naive Padé (mu < 5)!")
