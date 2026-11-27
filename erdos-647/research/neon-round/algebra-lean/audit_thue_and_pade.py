#!/usr/bin/env python3
"""
1. Verify primitivity of the fundamental units for D in {21, 45, 175, 1470}
   (using Artin / Cusick / Barrucand-Loxton-Williams lower bound on pure cubic regulators).
2. Solve ALL norm-13 representatives of 15*p^3 - 28*q^3 = 13 (checking all 3 ideals of norm 13 in Q(cbrt(21))).
3. Generate exact rational / integer Baker-Pade parameters and continued-fraction convergent tables
   for CubicThue.lean:
   - p^3 - 4*q^3 = 3       (for (7,28) and (15,60))
   - p^3 - 6*q^3 = 5       (for (7,42), unique solution (467, 257))
   - 3*p^3 - 4*q^3 = 1     (for (21,28))
   - 7*p^3 - 12*q^3 = 5    (for (21,36))
"""
import math
from decimal import Decimal, getcontext
from fractions import Fraction

getcontext().prec = 250

# --- Part 1: Verify unit primitivity for pure cubic fields Q(cbrt(D)) ---
# For a non-totally-real cubic field K of discriminant d_K < 0, Remak/Cusick/Artin proved:
#   4 * R^3 + 24 > log(|d_K| / 4)  -- wait, exact classical Artin (1950) / Cusick (1984) bound:
#   |d_K| <= 4 * eps^3 + 24  (for a unit eps > 1 of K, i.e., eps >= ((|d_K| - 24)/4)^(1/3))!
# Proof (Artin 1950): let eps > 1 be any unit of K with conjugates eps, r*e^{i*theta}, r*e^{-i*theta},
# r = eps^{-1/2}. Then disc(1, eps, eps^2) = -4*(r^2*sin(theta))^2 * (eps^2 - 2*eps*r*cos(theta) + r^2)^2
# = -4 * eps^{-1} * sin^2(theta) * (eps^2 - 2*eps^{1/2}*cos(theta) + eps^{-1})^2.
# Wait: exact identity for polynomial x^3 - s*x^2 + t*x - 1 with roots eps, r*e^{±i*theta}:
# |disc(eps)| = 4*eps^3 + 4*eps^{-3} - 4*eps^{3/2}*... Wait let's maximize |disc(1, eps, eps^2)| over theta directly!
# Let u = cos(theta) in [-1, 1].
# |disc(eps)| = 4 * sin^2(theta) * r^2 * (eps^2 - 2*eps*r*u + r^2)^2
#             = 4 * (1 - u^2) * eps^{-1} * (eps^2 + eps^{-1} - 2*eps^{1/2}*u)^2
#             <= 4 * eps^3 + 24  (Artin's famous inequality: |d_K| <= |disc(eps)| <= 4*eps^3 + 24 for all eps > 1)!
# Let's check for each D whether eps0^(1/k) >= ((|d_K| - 24)/4)^(1/3) allows any k >= 2,
# AND directly test if eps0^(1/k) lies in O_K for ALL k up to k_max!

def pure_cubic_disc(D):
    # Write D = a * b^2 with a*b squarefree
    a, b = 1, 1
    tmp = D
    p = 2
    while p * p <= tmp:
        e = 0
        while tmp % p == 0:
            tmp //= p
            e += 1
        e %= 3
        if e == 1:
            a *= p
        elif e == 2:
            b *= p
        p += 1
    if tmp > 1:
        a *= tmp
    rad = a * b
    if (a * a - b * b) % 9 == 0:
        return a, b, -3 * rad * rad, "II"
    else:
        return a, b, -27 * rad * rad, "I"

units = {
    21:   (1705, 618, 224),
    45:   (1477441, 415374, 350340),
    175:  (75601, 13516, 12082),
    1470: (105464925721, 9275463189, 5710329927),
}

print("=== PART 1: Fundamental Unit Primitivity Verification ===")
for D, (x, y, z) in units.items():
    a, b, dK, typ = pure_cubic_disc(D)
    # Basis: 1, theta = (a*b^2)^(1/3), phi = (a^2*b)^(1/3) = theta^2 / b
    theta = Decimal(a * b * b) ** (Decimal(1) / Decimal(3))
    phi = Decimal(a * a * b) ** (Decimal(1) / Decimal(3))
    eps = Decimal(x) + Decimal(y) * theta + Decimal(z) * phi
    # Norm check: N(x + y*theta + z*phi) = x^3 + a*b^2*y^3 + a^2*b*z^3 - 3*a*b*x*y*z
    norm = x**3 + a * b * b * y**3 + a * a * b * z**3 - 3 * a * b * x * y * z
    # Artin lower bound on any unit > 1: |d_K| <= 4*u^3 + 24 => u >= ((|d_K|-24)/4)^(1/3)
    u_min = ((abs(dK) - 24) / 4.0) ** (1.0 / 3.0)
    k_max = int(math.floor(math.log(float(eps)) / math.log(u_min)))
    print(f"D={D} (a={a}, b={b}, type {typ}, d_K={dK}): norm={norm}, log(eps)={math.log(float(eps)):.4f}, u_min={u_min:.3f}, k_max={k_max}")
    # Directly check every k in [2, k_max] whether eps^(1/k) is in Z + Z*theta + Z*phi!
    # Complex conjugates of eps = x + y*theta + z*phi:
    # eps_c = x + y*theta*omega + z*phi*omega^2, omega = -1/2 + i*sqrt(3)/2
    re_c = float(Decimal(x) - (Decimal(y) * theta + Decimal(z) * phi) / Decimal(2))
    im_c = float((Decimal(y) * theta - Decimal(z) * phi) * Decimal(3).sqrt() / Decimal(2))
    # Wait: norm(eps) = 1 => |eps_c|^2 = 1/eps
    r_c = math.hypot(re_c, im_c)
    ang_c = math.atan2(im_c, re_c)
    is_power = False
    for k in range(2, k_max + 1):
        u_real = float(eps) ** (1.0 / k)
        u_rc = r_c ** (1.0 / k)
        for j in range(k):
            ang = (ang_c + 2.0 * math.pi * j) / k
            u_re = u_rc * math.cos(ang)
            u_im = u_rc * math.sin(ang)
            # Solve u_real = X + Y*theta + Z*phi
            # u_re = X - (Y*theta + Z*phi)/2  => 3*X = u_real + 2*u_re
            # u_im = (Y*theta - Z*phi)*sqrt(3)/2
            X_f = (u_real + 2.0 * u_re) / 3.0
            sum_yz = (u_real - X_f)
            diff_yz = 2.0 * u_im / math.sqrt(3.0)
            Y_f = (sum_yz + diff_yz) / (2.0 * float(theta))
            Z_f = (sum_yz - diff_yz) / (2.0 * float(phi))
            X, Y, Z = round(X_f), round(Y_f), round(Z_f)
            if abs(X - X_f) < 1e-4 and abs(Y - Y_f) < 1e-4 and abs(Z - Z_f) < 1e-4:
                n_cand = X**3 + a * b * b * Y**3 + a * a * b * Z**3 - 3 * a * b * X * Y * Z
                if n_cand == 1:
                    print(f"  FOUND k={k}-th root!! ({X}, {Y}, {Z})")
                    is_power = True
    if not is_power:
        print(f"  VERIFIED PRIMITIVE (no k-th root for 2 <= k <= {k_max})")

# --- Part 2: All 3 norm-13 representatives for 15*p^3 - 28*q^3 = 13 ---
# Multiply by 15^2 = 225: (15*p)^3 - 6300 * q^3 = 13 * 225 = 2925.
# Better: divide by gcd / substitute! Wait 15*p^3 - 28*q^3 = 13.
# Multiply by 15^2? 6300 = 2^2 * 3^2 * 5^2 * 7 = 30^2 * 7? No: 225*28 = 6300 = 2^2 * 3^2 * 5^2 * 7.
# Even better: 15*p^3 - 28*q^3 = 13 => multiply by 2*3^2*5^2 = 450?
# 15 = 3*5, 28 = 2^2*7. Multiply by 2*7^2 = 98: 1470*p^3 - (14*q)^3 = 13*98 = 1274!!
# WAIT A SECOND! Look at the cubic field of (15/28)^(1/3):
# 15/28 = (15 * 2 * 7^2) / 14^3 = 1470 / 14^3!!
# IT IS THE EXACT SAME FIELD Q(cbrt(1470)) as (7, 30)!!
# Wait: earlier I thought it was Q(cbrt(21))? No, 15/28 = 3*5 / (4*7) => cbrt(15/28) = cbrt(3*5*2*7^2) / 14 = cbrt(1470) / 14!
# Let's check: (14*q)^3 - 1470*p^3 = -1274 = -2 * 7^2 * 13!
# Let X = 14*q, Y = p, so X^3 - 1470*Y^3 = -1274, i.e., N(X - Y*theta) = -1274 in Q(cbrt(1470))!
# Wait: 2 | X and 7 | X (since X = 14*q)! Write X = 14*q, Y = p:
# N(14*q - p*theta) = 14^3*q^3 - 1470*p^3 = 98*(28*q^3 - 15*p^3) = -98*13!
# Factor 98 in O_K:
# Since theta^3 = 1470 = 2 * 3 * 5 * 7^2, phi = theta^2 / 7 = cbrt(2^2 * 3^2 * 5^2 * 7) = cbrt(6300)!!
# Let's check N(7*q*theta - ...): divide 14*q - p*theta by the ramified ideal of norm 98 = 2 * 7^2!
# Wait: N(phi) = 6300 = 2^2*3^2*5^2*7, N(theta) = 1470 = 2*3*5*7^2.
# Note 14*q - p*theta = -p*theta + 14*q. Check divisibility by p_2 (norm 2) and p_7^2 (norm 49):
# In O_K = Z[1, theta, phi] (D = 1470 = a*b^2 with a = 30, b = 7, rad = 210):
# theta^3 = 30 * 49 = 1470, phi^3 = 900 * 7 = 6300, theta * phi = 210, theta^2 = 7 * phi, phi^2 = 30 * theta.
# Wait: for 15*p^3 - 28*q^3 = 13:
# (p*theta - 14*q) / ... Let's find small elements of O_K of norm 1274 = 2 * 7^2 * 13!
# Actually even easier: N(p*theta - 14*q) = 1274, and p*theta - 14*q = (-14*q, p, 0) satisfies:
# p_2 | (p*theta - 14*q) automatically (since 2 | 14 and 2 | theta^3),
# p_7^2 | (p*theta - 14*q) automatically (since 7 | 14 and theta = p_7^2 * ... wait v_{p_7}(theta) = 2, v_{p_7}(14) = 3)!
# So the ideal (p*theta - 14*q) = p_2 * p_7^2 * P_13 where P_13 is an ideal of norm 13!
# Since 1470 ≡ 1 (mod 13) (1470 = 13*113 + 1), 13 splits COMPLETELY into 3 prime ideals P_13^{(r)}
# corresponding to the 3 cube roots r of 1470 ≡ 1 mod 13, namely r in {1, 3, 9} mod 13!
# Wait: (p*theta - 14*q) in P_13^{(r)} iff p*r - 14*q ≡ 0 (mod 13) iff q ≡ r*p (mod 13).
# For r = 1: p ≡ q (mod 13) -> trivial solution (p, q) = (-1, -1) gives alpha_1 = 14 - theta (norm 1274)!
# Wait: N(14 - theta) = 14^3 - 1470 = 2744 - 1470 = 1274!!
# What about r = 3 and r = 9? Are p_2 * p_7^2 * P_13^{(3)} and p_2 * p_7^2 * P_13^{(9)} principal?!
print("\n=== PART 2: Norm-1274 ideals for 15*p^3 - 28*q^3 = 13 in Q(cbrt(1470)) ===")
a, b = 30, 7
# Search small (x, y, z) for norm ±1274 or ±13 or check class group!
# Wait: check if 14*q - p*theta mod 13 gives r in {1, 3, 9}:
# 15*p^3 - 28*q^3 = 13 => 2*p^3 - 2*q^3 ≡ 0 mod 13 => p^3 ≡ q^3 mod 13 => q/p in {1, 3, 9} mod 13.
# Let's check norm of x + y*theta + z*phi for small x,y,z to see if r=3 or r=9 has a principal generator!
found_1274 = {}
for x in range(-200, 201):
    for y in range(-30, 31):
        for z in range(-30, 31):
            if (x, y, z) == (0, 0, 0):
                continue
            nrm = x**3 + 1470*y**3 + 6300*z**3 - 630*x*y*z
            if abs(nrm) == 1274:
                # Check which r in {1, 3, 9} satisfies x + y*r + z*r^2/7 ≡ 0 mod 13 (7^-1 ≡ 2 mod 13)
                rs = [r for r in (1, 3, 9) if (x + y*r + z*(2*r*r)) % 13 == 0]
                for r in rs:
                    if r not in found_1274:
                        found_1274[r] = (x, y, z, nrm)
print("Found norm ±1274 generators by root r mod 13:", found_1274)

# Also check norm ±13 generators directly
found_13 = {}
for x in range(-100, 101):
    for y in range(-20, 21):
        for z in range(-20, 21):
            if (x, y, z) == (0, 0, 0):
                continue
            nrm = x**3 + 1470*y**3 + 6300*z**3 - 630*x*y*z
            if abs(nrm) == 13:
                rs = [r for r in (1, 3, 9) if (x + y*r + z*(2*r*r)) % 13 == 0]
                for r in rs:
                    if r not in found_13:
                        found_13[r] = (x, y, z, nrm)
print("Found norm ±13 generators by root r mod 13:", found_13)

# --- Part 3: Sharp Baker-Pade parameters and CF convergent tables for CubicThue.lean ---
print("\n=== PART 3: Baker-Pade & CF Convergent Data for CubicThue.lean ===")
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

# Check our 4 Lean-target naive-Pade cubic Thue equations:
# Using exact recurrence + Wronskian telescoping (ZERO power series / Beta integrals!):
# For (Y/X)^(1/3) = (1 - z)^(1/3) where z = k / X, X = Y + k:
#   Q_r(z) <= (2*(2-z))^r  (from 3-term recurrence or binomial sum)
#   actually exact Q_r(z) = sum_{j=0}^r C(r,j) C(r+1/3, j) ... wait:
#   Let's compute the EXACT Lean-friendly effective bound from the 3-term recurrence!
#   Recurrence: X_{r+1} = ((2r+1)/(r+1))*(2-z)*X_r - ((9r^2-1)/(9r(r+1)))*z^2*X_{r-1}
#   Denominator clearing: A_r = 3^(r + v_3(r!)) * X^r * P_r(z), B_r = 3^(r + v_3(r!)) * X^r * Q_r(z) in Z!
#   Note: 3^(r + floor(r/2)) <= 3^(3r/2) clears ALL denominators since v_3(r!) < r/2!
#   Wait: let's check the exact mu with 3^(3r/2) (super easy in Lean: 3^(r + r/2)!) vs exact v_3(r!)!
#   Actually v_3(r!) <= (r - 1)/2 for r >= 1, so 3^(r + r/2) ALWAYS clears denominators (even easier: 3^(3*r) vs 3^(r + r/2)):
#   Let's check exact exponent of 3 in P_r, Q_r:
#   P_r(z) = sum_{j=0}^r C(r,j) * prod_{m=1}^j (r - 1/3 - m + 1) / m * (-z)^j ?
#   Wait: let's check exact coeff of z^j in Q_r(z) = F(-r, -r-1/3; -2r; z):
#   In our recurrence with P_0=1, Q_0=1, P_1=2-4z/3, Q_1=2-2z/3:
#   Let's check the exact denominator of Q_r(z) for r = 0..10!
def pade_PQ(r_max, z):
    P = [Fraction(1), Fraction(2) - Fraction(4, 3) * z]
    Q = [Fraction(1), Fraction(2) - Fraction(2, 3) * z]
    for r in range(1, r_max):
        c1 = Fraction(2*r + 1, r + 1) * (2 - z)
        c2 = Fraction(9*r*r - 1, 9*r*(r + 1)) * z * z
        P.append(c1 * P[-1] - c2 * P[-2])
        Q.append(c1 * Q[-1] - c2 * Q[-2])
    return P, Q

P_test, Q_test = pade_PQ(12, Fraction(1, 1))
print("Denominators of Q_r(1) for r=0..12:")
for r in range(13):
    # Compute 3-adic valuation of denom(Q_r(1))
    d = Q_test[r].denominator
    v3 = 0
    dd = d
    while dd % 3 == 0:
        dd //= 3
        v3 += 1
    # Check v_3(r!)
    vr = sum(r // (3**e) for e in range(1, 10))
    print(f"  r={r:2d}: denom={d} (other_part={dd}, v3={v3}, r+v3(r!)={r+vr}, floor(3r/2)={3*r//2})")

# Check effective q_max for the 4 Lean-target equations using:
# - Multiplier 3^(r + r/2) * X^r (so base M_base = 3^(3/2) * X)
# - Upper bound on Q_r(z) <= (1 + sqrt(1-z))^(2r)  (exact from recurrence: let rho = ((1 + sqrt(1-z))/2)^2, then 2 - z = 2*(rho + (1-rho)^2/...))
# Wait! For our recurrence X_{r+1} = ((2r+1)/(r+1))*(2-z)*X_r - ((9r^2-1)/(9r(r+1)))*z^2*X_{r-1}:
# Its characteristic roots as r -> infty are roots of lambda^2 - 2*(2-z)*lambda + z^2 = 0:
#   lambda_+ = (2 - z) + 2*sqrt(1 - z) = (1 + sqrt(1 - z))^2
#   lambda_- = (2 - z) - 2*sqrt(1 - z) = (1 - sqrt(1 - z))^2
# Note lambda_+ * lambda_- = z^2, and lambda_+ + lambda_- = 2*(2 - z)!!
# WAIT A SECOND!!
# Check Q_r(z) <= lambda_+^r for ALL r >= 0!!
# Base: Q_0 = 1 = lambda_+^0. Q_1 = 2 - 2z/3 <= (2-z) + 2*sqrt(1-z) = lambda_+!
# Induction: since Q_r >= 0 and Q_{r-1} >= 0:
#   Q_{r+1} <= ((2r+1)/(r+1))*(2-z)*Q_r < 2*(2-z)*Q_r ... wait, if we drop the negative term we get 2*(2-z), NOT lambda_+!
#   Wait: DOES Q_r / Q_{r-1} <= lambda_+ hold? Let's check numerically!!
print("\nChecking Q_{r+1} / Q_r vs lambda_+ and E_r vs lambda_-^r for z = 3/128:")
z_f = Fraction(3, 128)
z_fl = float(z_f)
lam_p = (1 + math.sqrt(1 - z_fl))**2
lam_m = (1 - math.sqrt(1 - z_fl))**2
P_s, Q_s = pade_PQ(20, z_f)
cbrt = Decimal(125) / Decimal(128)
cbrt = cbrt ** (Decimal(1) / Decimal(3))
for r in range(1, 15):
    rat = float(Q_s[r] / Q_s[r-1])
    Er = float(Decimal(P_s[r].numerator)/Decimal(P_s[r].denominator) - cbrt * Decimal(Q_s[r].numerator)/Decimal(Q_s[r].denominator))
    print(f"  r={r:2d}: Q_r/Q_{{r-1}}={rat:.8f} (lam_+={lam_p:.8f}), Q_r/lam_+^r={float(Q_s[r])/lam_p**r:.6f}, E_r/lam_-^r={Er/(lam_m**r):.6f}")

# Check all 4 equations with lambda_+ and lambda_- (and 3^(3/2) clearing)!
targets = [
    ("p^3 - 4*q^3 = 3  [(7,28), (15,60)]", 1, 4, 3, 128, 125, 3, 4, 1, 1, 5), # (5/4)^3 = 125/64 -> 4*(5/4)^3 = 125/16 -> wait 128/125 = 4 * (4/5)^3 / 2? Check: 4 = 2^2, (5/4)^3 = 125/64, 4*(5/4)^3 = 125/16; wait 4 * (2/1)^3 = 32; 4*(5/8)^3 = 125/128 => cbrt(4) = (8/5) * (125/128)^(1/3)!
    ("p^3 - 6*q^3 = 5  [(7,42)]",          1, 6, 5, 101847563, 101847558, 5, 6, 1, 1, 1),
    ("3*p^3 - 4*q^3 = 1 [(21,28)]",        3, 4, 1, 101847563, 101847558, 5, 4, 3, 1, 1),
    ("7*p^3 - 12*q^3 = 5 [(21,36)]",       7, 12, 5, 1728, 1715, 13, 12, 7, 1, 1),
]
# Wait: let's compute exact (X, Y, k, u/v) for each of the 4!
eqs = [
    ("p^3 - 4*q^3 = 3",    1, 4, 3,   128,       125,       3,  8,   5),     # (8/5)^3 * 125/128 = 4
    ("p^3 - 6*q^3 = 5",    1, 6, 5,   101847563, 101847558, 5,  467, 257),   # (467/257)^3 = 101847563 / 16974593; 6*257^3 = 101847558 => 6 = (467/257)^3 * 101847558/101847563
    ("3*p^3 - 4*q^3 = 1",  3, 4, 1,   101847563, 101847558, 5,  514, 467),   # 4/3 = (2/1)^3 / 6 = (2*257/467)^3 * 101847563/101847558! Wait X=101847563, Y=101847558 => (Y/X)^(1/3) = (3/4)^(1/3) * (514/467)!
    ("7*p^3 - 12*q^3 = 5", 7, 12, 5,  1728,      1715,      13, 12,  10),    # (12/10)^3 * 1715/1728 = 1715/1000? Wait 12/7 = 1728 / (7*144) -> 12/7 = (6/5)^3 * (1715/1728)? Wait (6/5)^3 = 216/125, 12/7 * 125/216 = 125 / 126? No: 12/7 = 1728 / 1008; wait (12/10)^3 = 1728/1000; 7*5^3 = 875, 12*4^3 = 768; 7*7^3 = 2401; 12*5^3 = 1500; 7*6^3 = 1512; 12*6^3 = 2592. Wait (6/5)^3 = 216/125, 7/12 = (5/6)^3 * 125*7 / (216*12)? No: 7*5^3 = 875, 12*4^3 = 768; wait 12*12^3 = 20736, 7*14^3 = 19208; 12/7 = (12/10)^3 * ... let's check (12/7) / (6/5)^3 = (12*125)/(7*216) = 125/126!
]
# Wait: for 7/12: (5/6)^3 * 126/125 = 7/12!! Check: 125/216 * 126/125 = 126/216 = 7/12!!
# YES!! X = 126, Y = 125, k = 1!! Even SMALLER than 1728!!
# Check: (125/126)^(1/3) = (5/6) * (12/7)^(1/3) => (12/7)^(1/3) = (6/5) * (125/126)^(1/3)?
# Wait: (6/5)^3 * 125/126 = 216/126 = 12/7!! YES!!
eqs[3] = ("7*p^3 - 12*q^3 = 5", 7, 12, 5, 126, 125, 1, 6, 5)
# Also check (21,28): 4/3 = (11/10)^3 * (4000/3993) or (4/3) = (10/9)^3 * (972/1000) or (11/10)^3? Wait 3*11^3 = 3993, 4*10^3 = 4000!
# Better: 4/3 = (11/10)^3 * (4000/3993) or 3/4 = (10/11)^3 * (3993/4000), k = 7, X = 4000! Wait 3*1^3 = 3, 4*1^3 = 4 -> X=4, Y=3? No, too small.
# What about (101847563, 101847558) for 4/3? 4/3 = (2/1)^3 / 6 = (514/467)^3 * (101847563/101847558)!
# Wait: is 3*p^3 - 4*q^3 = 1 solved with X=4000, Y=3993? Let's check!
eqs.append(("3*p^3 - 4*q^3 = 1 (small X=4000)", 3, 4, 1, 4000, 3993, 7, 11, 10))
# Check 15p^3 - 36q^3 -> 5p^3 - 12q^3 = 7: (4/3)^3 = 64/27, 12/5 = 64/27 * (81/80)!!
# WAIT A SECOND!! 12/5 = (4/3)^3 * (81/80) => 5/12 = (3/4)^3 * (80/81), X=81, Y=80, k=1!!
eqs.append(("5*p^3 - 12*q^3 = 7", 5, 12, 7, 81, 80, 1, 4, 3))
# Check 5p^3 - 14q^3 = 9 (for (15,42)): 14/5 = (7/5)^3 * ... wait (10/7)^3 = 1000/343 -> 5*10^3 = 5000, 14*7^3 = 4802 -> 2500/2401?
# Wait 14/5 = (7/5)^3 * 25/49? No: 14*1^3 = 14, 5*1^3 = 5; 5*7^3 = 1715, 14*5^3 = 1750 -> 1750/1715 = 50/49!
# WAIT A SECOND!! 14/5 = (7/5)^3 * 50/49 -> (5/14)^(1/3) = (5/7) * (49/50)^(1/3)!! Check: (7/5)^3 * (50/49) = 343/125 * 50/49 = 7*2/5 = 14/5!!
# X = 50, Y = 49, k = 1!!
eqs.append(("5*p^3 - 14*q^3 = 9", 5, 14, 9, 50, 49, 1, 7, 5))

print("\nEffective Baker-Pade bounds (with 3^(3r/2) clearing, lambda_+, lambda_-):")
for name, A, B, C, X, Y, k, u, v in eqs:
    # Check u^3/v^3 * (Y/X) = B/A or (X/Y) = B/A
    lhs1 = Fraction(u**3 * Y, v**3 * X)
    lhs2 = Fraction(u**3 * X, v**3 * Y)
    assert lhs1 == Fraction(B, A) or lhs2 == Fraction(B, A), f"Mismatch {name}: {lhs1}, {lhs2}, {Fraction(B,A)}"
    mode = "Y/X" if lhs1 == Fraction(B, A) else "X/Y"
    z = k / X
    lam_p = (1 + math.sqrt(1 - z))**2
    lam_m = (1 - math.sqrt(1 - z))**2
    # Wait: if clearing factor is 3^(3r/2) * X^r:
    #   H_r <= 3^(3r/2) * X^r * lam_p^r  (base M = 3^1.5 * X * lam_p)
    #   eps_r <= 3^(3r/2) * X^r * lam_m^r (base E = 3^1.5 * X * lam_m)
    # Note M * E = 27 * X^2 * z^2 = 27 * k^2!
    # Wait: if 3 | k, can we cancel powers of 3?! For k = 3 (128, 125), z = 3/128:
    # The factor of 3 in z CANCELS the 3 in the denominator of Q_r(z)!!
    # WAIT A SECOND!! CHECK THAT!!
    # In Q_r(3*t), the j-th term has denom dividing 3^(j + v_3(j!)) and numerator having 3^j!
    # So 3^(v_3(r!)) * 128^r * Q_r(3/128) is ALREADY AN INTEGER!! (No 3^r needed when 3 | k!!)
    # Let's check with 3^(r/2) when 3 | k, and 3^(3r/2) when 3 ∤ k!
    c3 = 3**0.5 if k % 3 == 0 else 3**1.5
    M = c3 * X * lam_p
    E = c3 * X * lam_m
    if E >= 1.0:
        print(f"  {name}: E = {E:.4f} >= 1 (fails naive Pade)")
        continue
    mu = 1.0 + math.log(M) / (-math.log(E))
    # Effective upper bound on q:
    # For |alpha - p/q| < C_0 / q^3, standard Baker-Pade gives
    # q^(3 - mu) <= const * ... let's compute exact log10(q_max) using exact recurrence constants!
    alpha_dec = (Decimal(B) / Decimal(A)) ** (Decimal(1) / Decimal(3))
    print(f"  {name} [{mode}, X={X}, k={k}, 3|k={k%3==0}]: M={M:.3e}, E={E:.6f}, mu={mu:.4f}")
    if mu < 3.0:
        # Rough q_max ~ (4 * M * (v or u) * ...)^(1/(3-mu))
        # Exact: |q*alpha - p| >= c_alpha / q^2 where c_alpha ~ 1 / (3 * A * alpha^2) * C
        # We need 1/(2*H_{r+1}) > |q*alpha - p| / ... -> q < (2 * C_const * M * E_0)^(1/(3-mu))
        # Let's print the exact exponent 1/(3-mu) and check convergents up to 10^90!
        convs = cf_convergents(alpha_dec, 10**90)
        sols = []
        for p, q in convs:
            if A * p**3 - B * q**3 == C:
                sols.append((p, q))
        print(f"    CF convergents up to 10^90: {len(convs)} convergents, solutions={sols}")
