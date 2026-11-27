#!/usr/bin/env python3
"""
Verify ALL algebraic identities we will formalize in CubicThue.lean AND emit exact Lean data
(m, d, q_max, convergent lists) for all 6 naive-Pade cubic Thue equations.
"""
import math
from decimal import Decimal, getcontext
from fractions import Fraction

getcontext().prec = 300

# 1. Verify exact ODE & Abel identity & Chu-Vandermonde for P_r, Q_r
def binom_q(x: Fraction, j: int) -> Fraction:
    res = Fraction(1)
    for i in range(j):
        res *= (x - i)
    return res / math.factorial(j)

def P_coeffs(r: int):
    # coeff of z^j in P_r(z)
    return [Fraction(math.comb(2*r - j, r)) * binom_q(Fraction(r) + Fraction(1, 3), j) * ((-1)**j) for j in range(r + 1)]

def Q_coeffs(r: int):
    return [Fraction(math.comb(2*r - j, r)) * binom_q(Fraction(r) - Fraction(1, 3), j) * ((-1)**j) for j in range(r + 1)]

def eval_poly(cs, z: Fraction) -> Fraction:
    return sum(c * (z**j) for j, c in enumerate(cs))

def deriv_poly(cs):
    return [c * j for j, c in enumerate(cs)][1:]

def mul_poly(a, b):
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            res[i + j] += x * y
    return res

def add_poly(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else Fraction(0)) + (b[i] if i < len(b) else Fraction(0)) for i in range(n)]

def scale_poly(s, a):
    return [s * x for x in a]

for r in range(1, 7):
    P = P_coeffs(r)
    Q = Q_coeffs(r)
    # Check t-form at t = 3/7 (z = 4/7)
    t = Fraction(3, 7)
    z = 1 - t
    Pt = sum(binom_q(Fraction(r) + Fraction(1, 3), j) * binom_q(Fraction(r) - Fraction(1, 3), r - j) * (t**j) for j in range(r + 1))
    Qt = sum(binom_q(Fraction(r) - Fraction(1, 3), j) * binom_q(Fraction(r) + Fraction(1, 3), r - j) * (t**j) for j in range(r + 1))
    assert eval_poly(P, z) == Pt, f"P t-form fail r={r}"
    assert eval_poly(Q, z) == Qt, f"Q t-form fail r={r}"
    # Check exact ODE:
    # z(1-z) Y'' + (-2r + (2r - 1 + s) z) Y' - r*(r + s) Y = 0
    # WAIT: CHECK s = -1/3 for P_r and s = +1/3 for Q_r!
    for name, Y, s in [("P", P, Fraction(1, 3)), ("Q", Q, Fraction(-1, 3))]:
        Y1 = deriv_poly(Y)
        Y2 = deriv_poly(Y1)
        # z*(1-z)*Y'' = [0, 1, -1] * Y2
        term1 = mul_poly([Fraction(0), Fraction(1), Fraction(-1)], Y2) if Y2 else [Fraction(0)]
        term2 = mul_poly([Fraction(-2*r), Fraction(2*r - 1) + s], Y1) if Y1 else [Fraction(0)]
        term3 = scale_poly(-Fraction(r) * (Fraction(r) + s), Y)
        ode = add_poly(add_poly(term1, term2), term3)
        assert all(c == 0 for c in ode), f"ODE fail {name} r={r}: {ode}"
    # Check Abel identity: D_r = (1-z)*(P'*Q - P*Q') + (1/3)*P*Q = d_r * z^(2r)
    P1 = deriv_poly(P)
    Q1 = deriv_poly(Q)
    wr = add_poly(mul_poly(P1, Q), scale_poly(Fraction(-1), mul_poly(P, Q1)))
    D = add_poly(mul_poly([Fraction(1), Fraction(-1)], wr), scale_poly(Fraction(1, 3), mul_poly(P, Q)))
    d_r = Fraction(1, 3) * binom_q(Fraction(r) + Fraction(1, 3), r) * binom_q(Fraction(r) - Fraction(1, 3), r)
    for j in range(len(D)):
        expected = d_r if j == 2*r else Fraction(0)
        assert D[j] == expected, f"Abel fail r={r}, j={j}: got {D[j]}, exp {expected}"
    # Check Wronskian W_r = P_r * Q_{r+1} - P_{r+1} * Q_r = w_r * z^(2r+1)
    P_next = P_coeffs(r + 1)
    Q_next = Q_coeffs(r + 1)
    W = add_poly(mul_poly(P, Q_next), scale_poly(Fraction(-1), mul_poly(P_next, Q)))
    w_r = Fraction(2, 3 * (r + 1)) * binom_q(Fraction(r) + Fraction(1, 3), r) * binom_q(Fraction(r) - Fraction(1, 3), r)
    for j in range(len(W)):
        expected = w_r if j == 2*r + 1 else Fraction(0)
        assert W[j] == expected, f"Wronskian fail r={r}, j={j}: got {W[j]}, exp {expected}"
    # Check h'(u) sign: h(u) = P_r(u) / ((1-u)^(1/3) * Q_r(u))
    # h'(u) = [ P'*(1-u)^(1/3)*Q - P*( -(1/3)(1-u)^(-2/3)*Q + (1-u)^(1/3)*Q' ) ] / ((1-u)^(2/3)*Q^2)
    #       = [ (1-u)*(P'*Q - P*Q') + (1/3)*P*Q ] / ((1-u)^(4/3)*Q^2) = D_r(u) / ((1-u)^(4/3)*Q^2) > 0!
print("ALL algebraic identities (t-form, ODE, Abel D_r = d_r z^{2r}, Wronskian W_r = w_r z^{2r+1}) VERIFIED for r=1..6!")

# 2. Emit exact convergent lists and check Farey chain conditions for all 6 equations!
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

eqs = [
    ("eq_1_4_3",   1,  4, 3,   128,       125,       3,   8,   5, "Y/X", 47, 24, 10**114, 0),
    ("eq_1_6_5",   1,  6, 5,   101847563, 101847558, 5, 467, 257, "Y/X", 23, 16, 10**26,  257),
    ("eq_3_4_1",   3,  4, 1,   101847563, 101847558, 5, 514, 467, "X/Y", 23, 16, 10**26,  0),
    ("eq_7_12_5",  7, 12, 5,   126,       125,       1,   6,   5, "Y/X", 50, 29, 10**17,  0),
    ("eq_5_12_7",  5, 12, 7,   81,        80,        1,   4,   3, "X/Y", 56, 31, 10**24,  0),
    ("eq_5_14_9",  5, 14, 9,   50,        49,        1,   7,   5, "X/Y", 23, 12, 10**61,  0),
]

out_lines = []
for tag, A, B, C, X, Y, k, u, v, mode, m, d, q_max, skip_q in eqs:
    # Verify exact integer bound: Q^(2d - m) < (2 * M_sq * K)^d * (2 * e0)^m
    # Using rational lower bound on alpha^2:
    #   For Y/X: alpha^2 > r_lo => K = v*C*u^2 / (3*A*r_lo)
    #   For X/Y: (A/B)^(2/3) > r_lo => K = u*C*v^2 / (B*r_lo)
    c3_sq = 3 if k % 3 == 0 else 27
    M_sq = Fraction(16 * c3_sq * X * X, 1)
    E_sq = Fraction(c3_sq * k**4, 16 * Y * Y)
    e0 = Fraction(k, 3 * Y)
    assert (M_sq ** d) * (E_sq ** m) <= 1, f"M^d E^m fail {tag}"
    if mode == "Y/X":
        # alpha = (B/A)^(1/3). Pick simple rational r_lo < alpha^2 (i.e. r_lo^3 < (B/A)^2)
        # Note (B/A) > 1 in all our cases, so alpha > 1, alpha^2 > 1! Wait check tighter rational r_lo:
        r_lo = Fraction(int(math.floor(((B/A)**(2/3)) * 100)), 100)
        assert r_lo**3 < Fraction(B*B, A*A)
        K = Fraction(v * C * u * u, 3 * A) / r_lo
        rhs = (2 * M_sq * K)**d * (2 * e0)**m
        lhs_at_qmax = Fraction(u * q_max) ** (2 * d - m)
        assert rhs < lhs_at_qmax, f"q_max too small {tag}: rhs={float(rhs):.3e} >= {float(lhs_at_qmax):.3e}"
    else:
        r_lo = Fraction(int(math.floor(((A/B)**(2/3)) * 100)), 100)
        assert r_lo**3 < Fraction(A*A, B*B)
        K = Fraction(u * C * v * v, B) / r_lo
        rhs = (2 * M_sq * K)**d * (2 * e0)**m
        # Q = v * p > v * q (since B > A and C > 0 => p > q!)
        assert B > A
        lhs_at_qmax = Fraction(v * q_max) ** (2 * d - m)
        assert rhs < lhs_at_qmax, f"q_max too small {tag}: rhs={float(rhs):.3e} >= {float(lhs_at_qmax):.3e}"
    alpha_dec = (Decimal(B) / Decimal(A)) ** (Decimal(1) / Decimal(3))
    convs = cf_convergents(alpha_dec, q_max)
    # Check our Farey chain invariants!
    assert convs[0][1] == 1
    assert convs[-1][1] > q_max
    for i in range(len(convs)):
        p, q = convs[i]
        # Even i: p/q < alpha => A*p^3 < B*q^3; Odd i: A*p^3 > B*q^3
        if i % 2 == 0:
            assert A * p**3 < B * q**3
        else:
            assert A * p**3 > B * q**3
        if q != skip_q:
            assert A * p**3 != B * q**3 + C
        if i + 1 < len(convs):
            p2, q2 = convs[i + 1]
            assert q <= q2
            if i % 2 == 0:
                assert p2 * q - p * q2 == 1
            else:
                assert p * q2 - p2 * q == 1
    print(f"{tag:10s}: VERIFIED! r_lo={r_lo}, q_max=10^{int(round(math.log10(q_max)))}, #convs={len(convs)}, q_last > q_max OK")
    # Also format as Lean list
    pairs_str = ", ".join(f"({p}, {q})" for p, q in convs)
    out_lines.append(f"private def chain_{tag} : List (ℕ × ℕ) := [{pairs_str}]")

with open("research/neon-round/algebra-lean/cubic_chains.txt", "w") as f:
    f.write("\n\n".join(out_lines) + "\n")
print("Wrote convergent chains to research/neon-round/algebra-lean/cubic_chains.txt")
