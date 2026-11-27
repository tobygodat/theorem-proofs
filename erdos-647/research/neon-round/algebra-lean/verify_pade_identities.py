"""Verify exact algebraic 3-term recurrence, Wronskian, integral bounds, and CF elimination for Baker-Padé."""
import math
from decimal import Decimal, getcontext
from fractions import Fraction

getcontext().prec = 260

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

def eval_poly(coeffs, z):
    s = Fraction(0)
    zp = Fraction(1)
    for c in coeffs:
        s += c * zp
        zp *= z
    return s

# 1. Verify exact 3-term recurrence for P_r(z) and Q_r(z) (m = 3)!
# Standard Gauss contiguous relation for X_r(z) = binom(2r, r) * 2F1(-r, -r +- 1/3; -2r; z):
# Actually, let's solve for rational functions A_r(z), B_r(z), C_r(z) such that:
#   X_{r+1}(z) = (b0 + b1*z) * X_r(z) + c2 * z^2 * X_{r-1}(z) !
# Wait: since P_r(0) = binom(2r, r), b0 must be binom(2r+2, r+1)/binom(2r, r) = 2*(2r+1)/(r+1)!
# Let's determine b0, b1, c2 from P_r and check they work IDENTICALLY for Q_r!
print("=== VERIFYING EXACT 3-TERM RECURRENCE FOR P_r(z) AND Q_r(z) (m=3) ===")
for r in range(1, 10):
    Pm, Qm = pade_poly(3, r - 1)
    P0, Q0 = pade_poly(3, r)
    P1, Q1 = pade_poly(3, r + 1)
    # Solve (b0 + b1*z)*P0 + c2*z^2*Pm = P1 at z = 0, 1, 2
    b0 = P1[0] / P0[0]
    # Coeff of z^1: b0*P0[1] + b1*P0[0] = P1[1]
    b1 = (P1[1] - b0 * P0[1]) / P0[0]
    # Coeff of z^2: b0*P0[2] + b1*P0[1] + c2*Pm[0] = P1[2]
    c2 = (P1[2] - b0 * (P0[2] if 2 <= r else 0) - b1 * P0[1]) / Pm[0]
    # Check ALL z coefficients for BOTH P and Q!
    okP = True
    okQ = True
    for k in range(r + 2):
        lhsP = (b0 * (P0[k] if k <= r else 0)
                + b1 * (P0[k-1] if 1 <= k <= r+1 else 0)
                + c2 * (Pm[k-2] if 2 <= k <= r+1 else 0))
        if lhsP != P1[k]: okP = False
        lhsQ = (b0 * (Q0[k] if k <= r else 0)
                + b1 * (Q0[k-1] if 1 <= k <= r+1 else 0)
                + c2 * (Qm[k-2] if 2 <= k <= r+1 else 0))
        if lhsQ != Q1[k]: okQ = False
    # Check closed forms!
    # Wait: guess b0 = 2*(2r+1)/(r+1), b1 = -(2r+1)/(r+1), c2 = - (3r-1)(3r+1) / (9 r (r+1)) * ... let's print!
    print(f"  r={r}: okP={okP}, okQ={okQ} | b0={b0}, b1={b1}, c2={c2}")

# Let's check closed form for b0, b1, c2!
# Look at the printed values to confirm exact formula!

# 2. Check exact Wronskian W_r(z) = P_r(z)*Q_{r+1}(z) - P_{r+1}(z)*Q_r(z)
print("\n=== VERIFYING WRONSKIAN P_r Q_{r+1} - P_{r+1} Q_r = w_r * z^{2r+1} ===")
for r in range(0, 6):
    P0, Q0 = pade_poly(3, r)
    P1, Q1 = pade_poly(3, r + 1)
    # compute polynomial P0*Q1 - P1*Q0
    W = [Fraction(0)] * (2 * r + 2)
    for i in range(r + 1):
        for j in range(r + 2):
            W[i + j] += P0[i] * Q1[j] - Q0[i] * P1[j]
    assert all(W[k] == 0 for k in range(2 * r + 1))
    print(f"  r={r}: W_r(z) = {W[2*r+1]} * z^{2*r+1}")

# 3. Check exact Euler integral / closed-form positivity for Q_r(z) and E_r(z) = P_r(z) - (1-z)^(1/3) Q_r(z)!
# Recall by the exact Gauss contiguous identity, Q_r(z) = binom(2r, r) * 2F1(-r, -r-1/3; -2r; z) (wait: -1/3 for Q!)
# What about the integral representation of E_r(z)?
# Let's check exact coefficient of z^{2r+1} in E_r(z) = P_r(z) - (1-z)^(1/3) Q_r(z):
print("\n=== EXACT LEADING COEFFICIENT AND INTEGRAL REPRESENTATION OF E_r(z) ===")
for r in range(0, 6):
    P, Q = pade_poly(3, r)
    # Coeff of z^{2r+1} in - (1-z)^(1/3) Q_r(z)
    c_lead = -sum(Q[j] * binom_frac(Fraction(1, 3), 2*r + 1 - j) * ((-1)**(2*r + 1 - j)) for j in range(r + 1))
    # Compare with: (-1) * binom(r + 1/3, r + 1) * ... wait:
    # Beta(r + 2/3, r + 4/3) = Gamma(r+2/3)Gamma(r+4/3) / Gamma(2r+2)
    # Notice: P_r(z) - (1-z)^(1/3) Q_r(z) = ((sin(pi/3)/pi) * ... )? No, rational coeff times int_0^1 t^{r-1/3}(1-t)^{r+1/3}(1-zt)^{-r-2/3} dt!
    # Wait: int_0^1 t^{r+2/3 - 1} (1-t)^{r+4/3 - 1} (1-zt)^{-(r+2/3)} dt?
    # Let's check the ratio c_{2r+1+k} / c_{2r+1} for k = 1, 2, 3!
    cs = []
    for k in range(4):
        n = 2 * r + 1 + k
        cn = -sum(Q[j] * binom_frac(Fraction(1, 3), n - j) * ((-1)**(n - j)) for j in range(r + 1))
        cs.append(cn)
    ratios = [cs[k+1] / cs[k] for k in range(3)]
    # Compare with 2F1(r + 2/3, r + 1; 2r + 2; z) or 2F1(r + 1/3, r + 1; 2r + 2; z)?
    # For 2F1(a, b; c; z), ratio of k+1 to k is (a+k)(b+k)/((c+k)(k+1))
    pred = [Fraction(r + Fraction(2,3) + k) * (r + 1 + k) / ((2*r + 2 + k) * (k + 1)) for k in range(3)]
    print(f"  r={r}: c_lead={c_lead}, ratios match 2F1(r+2/3, r+1; 2r+2; z)? {ratios == pred}")
    if ratios != pred:
        # Try 2F1(r + 1/3, r + 2/3; 2r + 2; z) or 2F1(r + 4/3, r + 2/3; 2r + 2; z)!
        for a, b in [(r+Fraction(1,3), r+1), (r+Fraction(2,3), r+Fraction(4,3)), (r+Fraction(4,3), r+1), (r+Fraction(1,3), r+Fraction(2,3))]:
            pr = [(a + k) * (b + k) / ((2*r + 2 + k) * (k + 1)) for k in range(3)]
            if ratios == pr:
                print(f"       EXACT MATCH: 2F1({a}, {b}; {2*r+2}; z)!")

# 4. CHECK ALL CONVERGENTS OF (b/a)^(1/3) UP TO q_max FOR ALL NAIVE-PADÉ PAIRS!
print("\n=== CONTINUED FRACTION ELIMINATION CHECK FOR NAIVE-PADÉ PAIRS ===")
def check_cf_solutions(h1, h2, log10_qmax):
    g = math.gcd(h1, h2)
    a, b = h1 // g, h2 // g
    c = b - a
    # Solve a*p^3 - b*q^3 = c for q >= 2 up to 10^(log10_qmax + 1)
    # Note: p/q ~ (b/a)^(1/3)
    target = (Decimal(b) / Decimal(a)) ** (Decimal(1) / Decimal(3))
    x = target
    p0, p1 = 0, 1
    q0, q1 = 1, 0
    q_lim = 10 ** (int(log10_qmax) + 2)
    sols = []
    n_conv = 0
    while q1 <= q_lim:
        ai = int(x)
        p2 = ai * p1 + p0
        q2 = ai * q1 + q0
        n_conv += 1
        val = a * (p2 ** 3) - b * (q2 ** 3)
        if val == c:
            sols.append((p2, q2))
        p0, p1 = p1, p2
        q0, q1 = q1, q2
        frac = x - ai
        if frac == 0: break
        x = Decimal(1) / frac
    # Also brute-force check small q <= 2*c + 5 directly (where Legendre 1/(2q^2) might not yet hold!)
    small_sols = []
    for q in range(1, max(2 * c + 10, 50)):
        rhs = b * q**3 + c
        if rhs % a == 0:
            p3 = rhs // a
            p = round(p3 ** (1/3))
            if p**3 == p3:
                small_sols.append((p, q))
    return n_conv, sols, small_sols

for h1, h2, lq in [(7, 28, 168), (15, 60, 168), (7, 42, 49), (15, 42, 102), (7, 36, 107), (15, 36, 48), (21, 28, 45), (21, 36, 33), (21, 60, 98)]:
    n_conv, sols, small_sols = check_cf_solutions(h1, h2, lq)
    print(f"  ({h1:2d},{h2:2d}) up to 10^{lq+2}: {n_conv:3d} convergents checked, CF_sols={sols}, small_sols={small_sols}")
