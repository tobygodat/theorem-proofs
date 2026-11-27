#!/usr/bin/env python3
"""
Compute exact effective Baker-Pade upper bounds q_max (for our 100%-elementary Cauchy-MVT proof)
and generate the continued-fraction convergent tables for CubicThue.lean.

Our Cauchy-MVT Baker-Pade theorem for theta = (Y/X)^(1/3) = (1 - k/X)^(1/3) (0 < k < X/2):
  A_r, B_r in Z, A_r * B_{r+1} - A_{r+1} * B_r != 0,
  0 < A_r <= B_r <= M^r,   0 < A_r - B_r * theta <= e0 * E^r
where:
  C3 = sqrt(3) if 3 | k else 3*sqrt(3)
  M  = 4 * C3 * X
  E  = C3 * k^2 / (4 * Y)
  e0 = k / (3 * Y)

Note: Using c_r = 3^(floor(r/2)) (if 3|k) or 3^(r + floor(r/2)) (if 3∤k):
  Since r/2 - 1/2 <= floor(r/2) <= r/2, we have c_r <= C3^r ALWAYS (no extra constant factor!).
  And for A_r <= B_r <= c_r * X^r * 4^r <= M^r, and |A_r - B_r * theta| <= e0 * E^r!

Effective irrationality lower bound on |q * theta - p| for integers p, q >= 1:
  Given p, q >= 1, pick r >= 0 minimal such that 2 * e0 * q * E^r < 1 (or r = 0 if 2*e0*q < 1).
  Specifically, for q >= 1, if 2 * e0 * q >= 1, let r >= 1 be such that
    E^r < 1 / (2 * e0 * q) <= E^(r-1)
  (equivalently (1/E)^(r-1) <= 2 * e0 * q < (1/E)^r).
  Then for BOTH s = r and s = r + 1:
    q * |A_s - B_s * theta| <= q * e0 * E^r < 1/2.
  Since A_r * B_{r+1} - A_{r+1} * B_r != 0, at least one s in {r, r+1} satisfies A_s * q - B_s * p != 0!
  Then:
    1 <= |A_s * q - B_s * p| = |B_s * (q * theta - p) + q * (A_s - B_s * theta)|
      < B_s * |q * theta - p| + 1/2
  Hence:
    |q * theta - p| > 1 / (2 * B_s) >= 1 / (2 * M^(r+1)) = 1 / (2 * M^2 * M^(r-1)).
  Since (1/E)^(r-1) <= 2 * e0 * q, write lam = log(M) / log(1/E) (so M = (1/E)^lam):
    M^(r-1) = ((1/E)^(r-1))^lam <= (2 * e0 * q)^lam.
  Therefore for ALL p, q >= 1 (also trivially for 2*e0*q < 1 with r=0, s in {0,1}, B_s <= M):
    |q * theta - p| > 1 / (2 * M^2 * (2 * e0 * q)^lam)   whenever 2*e0*q >= 1!

Now apply to A*p^3 - B*q^3 = C with (B/A)^(1/3) = (u/v) * theta (mode Y/X) or (u/v) / theta (mode X/Y):
- Mode Y/X: (B/A)^(1/3) = (u/v) * theta.
  Let P = v*p, Q = u*q. Note B/A = u^3*Y / (v^3*X), so
    A*p^3 - B*q^3 = C  ==>  |p - q * (u/v)*theta| = C / (A * (p^2 + p*q*alpha + q^2*alpha^2))
    ==> |Q * theta - P| = v * |q * (u/v)*theta - p| <= (v * C) / (3 * A * alpha^2 * q^2)  (for p >= q*alpha, which holds when C > 0!)
    Wait: since A*p^3 = B*q^3 + C > B*q^3, we have p > alpha * q, so
      p^2 + p*(alpha*q) + (alpha*q)^2 > 3 * alpha^2 * q^2  EXACTLY!
    Hence |Q * theta - P| < (v * C) / (3 * A * alpha^2 * q^2) = (v * C * u^2) / (3 * A * alpha^2 * Q^2)!
  Compare with |Q * theta - P| > 1 / (2 * M^2 * (2 * e0 * Q)^lam):
    Q^(2 - lam) < 2 * M^2 * (2 * e0)^lam * (v * C * u^2) / (3 * A * alpha^2)
  Even simpler in Lean (avoiding real exponents!):
    Choose an integer approximation lam_num / lam_den >= lam with lam_num / lam_den < 2 (Wait: we want
    rational exponent m / d with lam <= m / d < 2, i.e., M^d <= (1/E)^m!!).
    CHECK THAT!!
    In Lean we NEVER need `Real.rpow` or `Real.log` AT ALL!!
    Just pick TWO SMALL NATURAL NUMBERS (m, d) with m < 2*d such that:
      M^d <= (1/E)^m   (i.e. M^d * E^m <= 1, checked by `norm_num`!!)
    Wait: since M = 4*C3*X and E = C3*k^2/(4*Y), M^2 and E^2 are RATIONALS!!
    So M^(2*d) * E^(2*m) <= 1 is a PURE RATIONAL INEQUALITY!
    Then (M^(r-1))^d = (M^d)^(r-1) <= ((1/E)^m)^(r-1) = ((1/E)^(r-1))^m <= (2 * e0 * Q)^m!!
    So:
      (2 * M^2)^d * (2 * e0 * Q)^m * |Q * theta - P|^d > 1!!
    Plug in |Q * theta - P| < K / Q^2:
      Q^(2*d - m) < (2 * M^2 * K)^d * (2 * e0)^m!!
    ZERO LOGARITHMS! ZERO `Real.rpow`! PURE NATURAL-NUMBER POWERS!!
"""
import math
from decimal import Decimal, getcontext
from fractions import Fraction

getcontext().prec = 250

eqs = [
    # (name, A, B, C, X, Y, k, u, v, mode)
    # mode 'Y/X': B/A = (u/v)^3 * (Y/X)   => P = v*p, Q = u*q, |Q*theta - P|
    # mode 'X/Y': B/A = (u/v)^3 * (X/Y)   => A/B = (v/u)^3 * (Y/X) => P = u*q, Q = v*p, |Q*theta - P|
    ("p^3 - 4*q^3 = 3",    1,  4, 3,   128,       125,       3,   8,   5, "Y/X"),
    ("p^3 - 6*q^3 = 5",    1,  6, 5,   101847563, 101847558, 5, 467, 257, "Y/X"),
    ("3*p^3 - 4*q^3 = 1",  3,  4, 1,   101847563, 101847558, 5, 514, 467, "X/Y"),
    ("7*p^3 - 12*q^3 = 5", 7, 12, 5,   126,       125,       1,   6,   5, "Y/X"),
    ("5*p^3 - 12*q^3 = 7", 5, 12, 7,   81,        80,        1,   4,   3, "X/Y"),
    ("5*p^3 - 14*q^3 = 9", 5, 14, 9,   50,        49,        1,   7,   5, "X/Y"),
]

def cf_convergents(alpha_dec, q_limit):
    convs = []
    p_prev, p_curr = 0, 1
    q_prev, q_curr = 1, 0
    x = alpha_dec
    while True:
        a_i = int(x)
        p_next = a_i * p_curr + p_prev
        q_next = a_i * q_curr + q_prev
        convs.append((p_next, q_next))
        if q_next > q_limit:
            break
        frac = x - Decimal(a_i)
        if frac == 0:
            break
        x = Decimal(1) / frac
        p_prev, p_curr = p_curr, p_next
        q_prev, q_curr = q_curr, q_next
    return convs

for name, A, B, C, X, Y, k, u, v, mode in eqs:
    if mode == "Y/X":
        assert Fraction(u**3 * Y, v**3 * X) == Fraction(B, A)
    else:
        assert Fraction(u**3 * X, v**3 * Y) == Fraction(B, A)
    c3_sq = 3 if k % 3 == 0 else 27
    M_sq = Fraction(16 * c3_sq * X * X, 1)
    E_sq = Fraction(c3_sq * k**4, 16 * Y * Y)
    e0 = Fraction(k, 3 * Y)
    lam = math.log(float(M_sq)) / (-math.log(float(E_sq)))
    # Find small (m, d) with lam < m/d < 2 and small (2d - m) giving a nice q_max!
    best = None
    for d in range(1, 35):
        m = int(math.floor(lam * d)) + 1
        if m < 2 * d:
            # Verify exact rational M_sq^d * E_sq^m <= 1
            if (M_sq ** d) * (E_sq ** m) <= 1:
                # Compute Q_max and q_max!
                alpha = (B / A) ** (1.0 / 3.0)
                if mode == "Y/X":
                    # P = v*p, Q = u*q, |Q*theta - P| <= (v*C*u^2) / (3*A*alpha^2 * Q^2)
                    K = (v * C * u * u) / (3.0 * A * alpha * alpha)
                    # Q^(2d - m) < (2*M^2*K)^d * (2*e0)^m
                    log10_Q = (d * math.log10(2.0 * float(M_sq) * K) + m * math.log10(2.0 * float(e0))) / (2*d - m)
                    log10_q = log10_Q - math.log10(u)
                else:
                    # A*p^3 - B*q^3 = C => B*q^3 = A*p^3 - C, theta = (Y/X)^(1/3) = (u/v) * (A/B)^(1/3)
                    # P = u*q, Q = v*p, Q*theta - P = u*(p*(A/B)^(1/3) - q)
                    # p*(A/B)^(1/3) - q = C / (B * (p^2*(A/B)^(2/3) + p*q*(A/B)^(1/3) + q^2))
                    # Note p > q*(B/A)^(1/3), so p*(A/B)^(1/3) > q, denom > 3*q^2, wait in terms of p:
                    # for q >= 1, B*q^3 = A*p^3 - C => for large p, q ~ p*(A/B)^(1/3), denom ~ 3*(A/B)^(2/3)*p^2.
                    # Rigorous for all p, q >= 1: (A/B)^(2/3)*p^2 > 0, so denom > (A/B)^(2/3)*p^2 = (A/B)^(2/3) * Q^2 / v^2!
                    # (Even better: for p >= 2, q >= (1/2)*(A/B)^(1/3)*p, so denom >= (7/4)*(A/B)^(2/3)*p^2!)
                    # Let's use the exact 1-line lower bound denom > (A/B)^(2/3)*p^2 (works for ALL p, q >= 1!):
                    K = (u * C * v * v) / (B * (A / B)**(2.0/3.0))
                    log10_Q = (d * math.log10(2.0 * float(M_sq) * K) + m * math.log10(2.0 * float(e0))) / (2*d - m)
                    log10_q = log10_Q - math.log10(v) - math.log10(alpha)
                if best is None or log10_q < best[0]:
                    best = (log10_q, m, d, lam)
    log10_q, m, d, lam = best
    alpha_dec = (Decimal(B) / Decimal(A)) ** (Decimal(1) / Decimal(3))
    q_lim = 10 ** (int(math.ceil(log10_q)) + 1)
    convs = cf_convergents(alpha_dec, q_lim)
    sols = [(p, q) for (p, q) in convs if A * p**3 - B * q**3 == C]
    print(f"{name:20s}: lam={lam:.5f}, best m/d={m}/{d}={m/d:.5f}, log10(q_max)={log10_q:.2f}, #convs={len(convs)}, sols={sols}")
