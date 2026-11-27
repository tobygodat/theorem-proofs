"""Complete effective solution of the remaining pure cubic Thue equations a*p^3 - b*q^3 = c
via fundamental units in pure cubic fields, Matveev (2000) linear forms in 3 logs, and Baker-Davenport reduction.
Also verify the exact hypergeometric constants for ALL 36 pairs of the 9-set {7,14,15,21,28,30,36,42,60}."""
import cmath
import math
from decimal import Decimal, getcontext
from fractions import Fraction

getcontext().prec = 150

# ==============================================================================
# PART 1: Find fundamental units of pure cubic fields Q(cbrt(D)) via Voronoi / LLL!
# ==============================================================================
# For the 5 remaining equations (not yet solved by Bennett/Baker Padé):
#   (1) 5*p^3 - 7*q^3 = 2   ->  X^3 - 175*Y^3 = 50    (D = 175 = 5^2 * 7)
#   (2) 7*p^3 - 30*q^3 = 23 ->  X^3 - 1470*Y^3 = 1127 (D = 1470 = 2*3*5*7^2)
#       Wait: 7*p^3 - 30*q^3 = 23 => (7p)^3 - (49*30) q^3 = 49*23 = 1127, D = 1470!
#   (3) 15*p^3 - 28*q^3 = 13 -> (15p)^3 - (225*28) q^3 = 225*13, and 225*28 = 6300 = 2^2*3^2*5^2*7.
#       Better: divide by 2^3? No, multiply by 2: 30*p^3 - 56*q^3 = 26 -> wait:
#       28 = 4*7, 15 = 3*5. Set P = 15p, Q = 2q: (15p)^3 - (15^2*7/2?) no:
#       Multiply 15*p^3 - 28*q^3 = 13 by 7^2*2 = 98: (7p)^3*... Wait: 28 = 2^2*7, so (28q)^3 - 28^2*15*p^3 = -28^2*13
#       28^2*15 = 11760 = 2^3 * 1470!! So (14 q)^3 - 1470 * p^3 = -196 * 13 / 2?
#       Wait: 28*q^3 - 15*p^3 = -13 -> multiply by 7^2*2 = 98:
#       98*28*q^3 = 2744*q^3 = (14*q)^3! And 98*15 = 1470! And 98*(-13) = -1274!
#       EXACT SAME FIELD D = 1470: (14*q)^3 - 1470*p^3 = -1274!!
#   (4) 7*p^3 - 9*q^3 = 2   ->  multiply by 3: 21*p^3 - (3q)^3 = 6 -> (3q)^3 - 21*p^3 = -6 (D = 21!!)
#   (5) 3*p^3 - 5*q^3 = 2   ->  multiply by 9: (3p)^3 - 45*q^3 = 18  (D = 45 = 3^2 * 5 -> or 75 = 3*5^2!)
#
# WHOA!! Look how TINY those D values are:
#   D = 21   (for 7p^3 - 9q^3 = 2)
#   D = 45   (for 3p^3 - 5q^3 = 2)
#   D = 175  (for 5p^3 - 7q^3 = 2)
#   D = 1470 (for BOTH 7p^3 - 30q^3 = 23 AND 15p^3 - 28q^3 = 13!)
#
# Wait: recall the integral basis of K = Q(cbrt(D)) for cubefree D = a * b^2 (a, b squarefree, gcd(a,b)=1):
#   Let theta = cbrt(a * b^2), phi = cbrt(a^2 * b) = theta^2 / b.
#   Dedekind's theorem for pure cubic fields:
#   - Type I  (D != +-1 mod 9): O_K = Z + Z*theta + Z*phi  (disc = -27 a^2 b^2)
#   - Type II (D == +-1 mod 9): O_K = Z + Z*theta + Z*(1 + a*theta + b*phi)/3  (Wait: (b + a*b*theta + ...)/3, check!)
# Let's check D mod 9 for our 4 fields:
#   D = 21   (a=21, b=1):  21 == 3 mod 9 -> Type I! O_K = Z[theta]
#   D = 45   (a=5,  b=3):  a*b^2 = 45, 5^2 - 3^2 = 16 != 0 mod 9 -> Type I! O_K = Z + Z*cbrt(45) + Z*cbrt(75)
#   D = 175  (a=7,  b=5):  a^2 - b^2 = 49 - 25 = 24 != 0 mod 9 -> Type I! O_K = Z + Z*cbrt(175) + Z*cbrt(245)
#   D = 1470 (a=30, b=7):  a^2 - b^2 = 900 - 49 = 851 == 5 mod 9 -> Type I! O_K = Z + Z*cbrt(1470) + Z*cbrt(6300)
# ALL FOUR ARE TYPE I!! So O_K = Z + Z*theta + Z*phi where theta = cbrt(a*b^2), phi = cbrt(a^2*b)!!

def norm_type1(x, y, z, a, b):
    """Exact norm of x + y*theta + z*phi where theta^3 = a*b^2, phi^3 = a^2*b, theta*phi = a*b."""
    return x**3 + a * b * b * (y**3) + a * a * b * (z**3) - 3 * a * b * x * y * z

def mul_type1(u, v, a, b):
    x1, y1, z1 = u
    x2, y2, z2 = v
    # theta^2 = b*phi, phi^2 = a*theta, theta*phi = a*b
    x = x1*x2 + a*b*(y1*z2 + z1*y2)
    y = x1*y2 + y1*x2 + a*z1*z2
    z = x1*z2 + z1*x2 + b*y1*y2
    return (x, y, z)

def find_unit_lll(a, b):
    """Find the fundamental unit eps > 1 of O_K = Z + Z*theta + Z*phi using LLL in Minkowski space."""
    import numpy as np
    th = (a * b * b) ** (1/3)
    ph = (a * a * b) ** (1/3)
    # Search for units by LLL-reducing the weighted lattice:
    # For scale S, map (x, y, z) -> (S * (x + y*th + z*ph), Re(conj), Im(conj))
    # Since |alpha| * |conj|^2 = 1 for a unit, sweeping log S finds ALL minimal elements (Voronoi chain)!
    def lll_3d(B):
        B = B.astype(float).copy()
        U = [[1,0,0],[0,1,0],[0,0,1]]
        def gs(M):
            Q = np.zeros_like(M)
            mu = np.eye(3)
            for i in range(3):
                v = M[i].copy()
                for j in range(i):
                    mu[i,j] = np.dot(M[i], Q[j]) / np.dot(Q[j], Q[j])
                    v -= mu[i,j] * Q[j]
                Q[i] = v
            return Q, mu
        k = 1
        while k < 3:
            Q, mu = gs(B)
            for j in range(k - 1, -1, -1):
                if abs(mu[k,j]) > 0.5:
                    q = int(round(mu[k,j]))
                    B[k] -= q * B[j]
                    U[k] = [U[k][t] - q * U[j][t] for t in range(3)]
                    Q, mu = gs(B)
            if np.dot(Q[k], Q[k]) >= (0.75 - mu[k, k-1]**2) * np.dot(Q[k-1], Q[k-1]):
                k += 1
            else:
                B[[k, k-1]] = B[[k-1, k]]
                U[k], U[k-1] = U[k-1], U[k]
                k = max(k - 1, 1)
        return U

    # Use high-precision Decimal for evaluating the unit size once candidate found!
    th_d = (Decimal(a * b * b)) ** (Decimal(1) / Decimal(3))
    ph_d = (Decimal(a * a * b)) ** (Decimal(1) / Decimal(3))
    units = {}
    # Sweep S = 10^t for t from 0 to 120 (to find units up to 10^120!)
    # Wait: for large t, float64 overflows; instead, iterate Voronoi-style or multiply by best small-norm elements!
    # Let's first sweep t in [0.5, 14] in float64 with 0.25 steps, and also collect small-norm elements!
    w_re = -0.5
    w_im = math.sqrt(3) / 2
    small_norms = {}
    for step in range(1, 120):
        S = 10.0 ** (step * 0.12)
        M = np.array([
            [S * 1.0, 1.0, 0.0],
            [S * th,  w_re * th,  w_im * th],
            [S * ph,  w_re * ph, -w_im * ph],
        ])
        U = lll_3d(M)
        for vec in U:
            # also check small linear combos of U
            x, y, z = vec
            if (x, y, z) == (0, 0, 0): continue
            nm = norm_type1(x, y, z, a, b)
            if abs(nm) == 1:
                if nm == -1: x, y, z = -x, -y, -z
                val = x + y * th_d + z * ph_d
                if val < 0: x, y, z, val = -x, -y, -z, -val
                if val > Decimal('1.0001'):
                    # inverse is < 1, val > 1
                    units[(x, y, z)] = val
                elif val < Decimal('0.9999'):
                    # invert!
                    # inv of (x, y, z) of norm 1 is (x^2 - a*b*y*z, a*z^2 - x*y, b*y^2 - x*z)
                    ix = x*x - a*b*y*z
                    iy = a*z*z - x*y
                    iz = b*y*y - x*z
                    ival = ix + iy * th_d + iz * ph_d
                    if ival > Decimal('1.0001'):
                        units[(ix, iy, iz)] = ival
            elif abs(nm) <= 50:
                if nm not in small_norms:
                    small_norms[nm] = (x, y, z)
    if units:
        best = min(units.items(), key=lambda kv: kv[1])
        return best[0], best[1], small_norms
    return None, None, small_norms

print("=== FUNDAMENTAL UNITS OF PURE CUBIC FIELDS FOR REMAINING EQUATIONS ===")
for name, a, b in [
    ("D=21   (7:9)", 21, 1),
    ("D=45   (3:5)", 5, 3),
    ("D=175  (5:7)", 7, 5),
    ("D=1470 (7:30, 15:28)", 30, 7),
]:
    u, val, sn = find_unit_lll(a, b)
    if u:
        print(f"  {name:22s}: unit={u}, log(eps)={float(val.ln()):.6f}, eps~{float(val):.4e}")
    else:
        print(f"  {name:22s}: unit NOT found up to 10^14; small norms found: {list(sn.keys())[:10]}")
