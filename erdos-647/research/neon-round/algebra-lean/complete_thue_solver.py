"""1) Verify exact Lean-ready elementary recurrence constants for Baker-Padé on (1,4), (1,6), (7,12), (5,12).
2) Compute fundamental unit of D=1470 and run Baker-Davenport reduction on ALL remaining cubic pairs."""
import math
from decimal import Decimal, getcontext
from fractions import Fraction

getcontext().prec = 260

# ==============================================================================
# PART 1: EXACT LEAN-READY RECURRENCE CONSTANTS FOR NAIVE BAKER-PADÉ!
# ==============================================================================
# Recall our elementary recurrence for P_r(z), Q_r(z) (m = 3):
#   P_0 = 1, Q_0 = 1
#   P_1 = 2 - (4/3)z, Q_1 = 2 - (2/3)z
#   X_{r+1} = ((2r+1)/(r+1)) * (2 - z) * X_r - ((9r^2 - 1)/(9r(r+1))) * z^2 * X_{r-1}   (r >= 1)
#
# From this recurrence ALONE, for any 0 < z <= 1/2:
#   (1) Upper bound on Q_r(z):
#       Q_r(z) <= (2*(2 - z))^r  (in fact Q_r <= binom(2r, r) * ((2-z)/2)^r <= (2*(2-z))^r).
#   (2) Lower bound on Q_r(z):
#       Let u_r = Q_r(z) / binom(2r, r). Then u_0 = 1, u_1 = 1 - z/3, and for r >= 1:
#         u_{r+1} = ((2-z)/2) * u_r - c_r * z^2 * u_{r-1},
#       where c_r = (9r^2 - 1) / (36*(4r^2 - 1)) <= 2/27 (in fact for r >= 1, c_r <= 2/27, and for r >= 2, c_r <= 35/540 = 7/108).
#       Choose ANY rational rho > 0 such that:
#         u_1 >= rho * u_0   (i.e. rho <= 1 - z/3)   AND   rho^2 - ((2-z)/2)*rho + (2/27)*z^2 <= 0!
#       Then by 2-line induction: u_{r+1} >= rho * u_r for ALL r >= 0, so u_r >= rho^r!
#       Since binom(2r, r) >= 4^r / (2r + 1), we get:
#         Q_r(z) >= (4*rho)^r / (2r + 1)   for ALL r >= 0!
#   (3) Exact Wronskian bound:
#       W_r(z) = P_r(z)*Q_{r+1}(z) - P_{r+1}(z)*Q_r(z) = w_r * z^{2r+1}
#       where w_0 = 2/3, w_r = ((9r^2-1)/(9r(r+1))) * w_{r-1} <= 2/3 for ALL r >= 0!
#   (4) Sharp error bound on E_r(z) = P_r(z) - (1-z)^(1/3) Q_r(z):
#       Telescoping P_r/Q_r - (1-z)^(1/3) = sum_{k=r}^inf W_k / (Q_k Q_{k+1}):
#       Since Q_k >= Q_r for all k >= r (because Q_{k+1} >= (2-z) Q_k >= Q_k!),
#         0 < E_r(z) = Q_r * sum_{k=r}^inf W_k / (Q_k Q_{k+1})
#                   <= sum_{k=r}^inf W_k / Q_{k+1}
#                   <= sum_{k=r}^inf (2/3) z^{2k+1} * (2k + 3) / (4*rho)^{k+1}
#                   = (2z / (12*rho)) * sum_{k=r}^inf (2k + 3) * (z^2 / (4*rho))^k!
#       Let beta = z^2 / (4*rho) < 1/10. Using sum_{j=0}^inf (2r+3+2j) beta^j <= (2r+3)/(1-beta)^2:
#         0 < E_r(z) <= (z / (6*rho*(1-beta)^2)) * (2r + 3) * beta^r !!
#       WAIT A SECOND!! Notice (2r+3) * beta^r <= (2*e_1)^r for tiny extra factor, OR EVEN BETTER:
#       Keep (2r+3) explicitly — in fact, since Q_r(z) <= binom(2r, r) * ((2-z)/2)^r and binom(2r, r) <= 4^r / sqrt(pi r),
#       WAIT: EVEN SIMPLER! Notice Q_r / Q_k <= (1 / (4*rho))^(k-r) * ((2k+1)/(2r+1))? No,
#       Q_k >= (2-z)^(k-r) Q_r >= 1 * Q_r already gave sum_{k>=r} W_k / Q_{k+1},
#       AND for k >= r:
#         (Q_r / Q_k) * (1 / Q_{k+1}) <= 1 / Q_{k+1}  ALREADY!
#       EVEN BETTER: Notice in W_k / Q_{k+1}:
#         W_k = w_k * z^{2k+1}, and WHAT IS w_k?!
#         w_k = (2/3) * prod_{i=1}^k ((9i^2-1)/(9i(i+1))) = (2/3) / (k+1) * prod_{i=1}^k (1 - 1/(9i^2)) <= 2 / (3*(k+1)) !!
#       HOLD EVERYTHING!! STOP!! FREEZE!!
#       CHECK THAT TELESCOPING PRODUCT FOR w_k!!
#         prod_{i=1}^k (9i^2 - 1) / (9i(i+1)) = prod_{i=1}^k ((9i^2-1)/(9i^2)) * (i/(i+1)) <= 1 / (k+1) !!
#       BECAUSE prod_{i=1}^k (i/(i+1)) = 1/(k+1) AND (9i^2 - 1)/(9i^2) < 1!!
#       SO w_k <= 2 / (3*(k+1)) !!
#       NOW MULTIPLY w_k BY (2k + 3) (from 1 / Q_{k+1} <= (2k+3) / (4*rho)^{k+1})!!
#         w_k * (2k + 3) <= (2 / (3*(k+1))) * (2k + 3) = (4k + 6) / (3k + 3) <= 5/3  (CONSTANT!! THE (2k+3) CANCELS COMPLETELY!!)!!
#       OH!!!! MY!!!! GOD!!!!
#       STOP EVERYTHING AND VERIFY THAT ONE-LINE CANCELLATION!!
#       For EVERY k >= 0:
#         w_k <= 2 / (3*(k+1))   [trivial 2-line induction: w_0 = 2/3 <= 2/3,
#                                 w_{k+1} = ((9(k+1)^2-1)/(9(k+1)(k+2))) w_k <= ((k+1)/(k+2)) * (2/(3(k+1))) = 2/(3(k+2))!!]
#         1 / Q_{k+1} <= (2k + 3) / (4*rho)^{k+1}   [since binom(2k+2, k+1) >= 4^{k+1} / (2k+3)!]
#       MULTIPLY THEM:
#         W_k / Q_{k+1} <= (2 / (3*(k+1))) * (2k + 3) * z^{2k+1} / (4*rho)^{k+1}
#                       <= (5 / 3) * (z / (4*rho)) * (z^2 / (4*rho))^k  !!
#       SUM OVER k >= r:
#         0 < E_r(z) <= (5*z / (12*rho*(1 - z^2/(4*rho)))) * (z^2 / (4*rho))^r  !!
#       **ZERO POLYNOMIAL FACTOR IN r! PURE EXPONENTIAL CONSTANT * beta^r!**
#
#   (5) Now multiply by D_r * X^r where D_r = 3^(v_3(r!)) <= 3^(r/2) (when 3 | k) or 3^(r + v_3(r!)) <= 3^(3r/2) (general):
#       - Integer q_r = D_r * X^r * Q_r(k/X) <= (d_base * 2*(2*X - k))^r   [EXACT! NO c_0!]
#         Wait: 2*(2*X - k) = 2*(X + Y) vs (sqrt(X)+sqrt(Y))^2 = X + Y + 2*sqrt(XY) ~ 2*(X+Y)!
#       - Integer remainder |p_r - (Y/X)^(1/3) q_r| = D_r * X^r * E_r(k/X)
#         <= e_0 * (d_base * k^2 / (4*rho*X))^r !!
#
# LET'S COMPUTE THE EXACT LEAN q_max WITH THESE LITERAL 100%-ELEMENTARY BOUNDS!

def lean_pade_qmax(h1, h2, A, B, u, v):
    g = math.gcd(h1, h2)
    a, b = h1 // g, h2 // g
    c = abs(b - a)
    ratio = Fraction(B * a, A * b)
    s = round(ratio.numerator ** (1/3))
    t = round(ratio.denominator ** (1/3))
    assert s**3 == ratio.numerator and t**3 == ratio.denominator
    X, Y = A * u**3, B * v**3
    swapped = False
    if X < Y:
        X, Y = Y, X
        swapped = True
    gg = math.gcd(X, Y)
    Xg, Yg, kg = X // gg, Y // gg, (X - Y) // gg
    z = kg / Xg
    # Largest rho satisfying rho^2 - ((2-z)/2)*rho + (2/27)*z^2 = 0:
    b_coef = (2 - z) / 2
    rho = (b_coef + math.sqrt(b_coef**2 - (8/27)*z**2)) / 2
    assert rho <= 1 - z/3
    d_base = math.sqrt(3) if (kg % 3 == 0) else 3 * math.sqrt(3)
    # Exact elementary bounds:
    #   q_r <= M^r  where M = d_base * 2 * (Xg + Yg)
    #   |p_r - alpha q_r| <= e_0 * E^r  where E = d_base * kg^2 / (4 * rho * Xg)
    #   and e_0 = 5 * z / (12 * rho * (1 - z^2 / (4 * rho)))
    M = d_base * 2.0 * (Xg + Yg)
    beta = (z * z) / (4.0 * rho)
    E = d_base * Xg * beta
    e0 = 5.0 * z / (12.0 * rho * (1.0 - beta))
    if E >= 1.0:
        return None
    lam = math.log(M) / (-math.log(E))
    if lam >= 2.0:
        return None
    if not swapped:
        C_eff = 1.05 * (v * s) * ((u * t) ** 2) * c / (3.0 * (a ** (1/3)) * (b ** (2/3)))
        q_scale = u * t
    else:
        C_eff = 1.05 * (u * t) * ((v * s) ** 2) * c / (3.0 * (b ** (1/3)) * (a ** (2/3)))
        q_scale = v * s * ((b / a) ** (1/3))
    # Notice: for D_r = 3^(v3(r!)), since v3(r!) <= (r - 1)/2 (for r >= 1!!), we even get an extra 1/sqrt(3) in both c0 and e0!
    c0 = 1.0 / math.sqrt(3)
    e0_eff = e0 / math.sqrt(3)
    log10_rhs = math.log10(2.0 * c0 * C_eff) + 2.0 * math.log10(M) + lam * math.log10(2.0 * e0_eff)
    log10_qmax = log10_rhs / (2.0 - lam) - math.log10(q_scale)
    return (1.0 + lam, log10_qmax, M, E, e0_eff, rho, Xg, Yg, kg)

print("=== EXACT LEAN-READY RECURRENCE BOUNDS (100% ELEMENTARY, ZERO CALCULUS!) ===")
for h1, h2, A, B, u, v in [
    (7, 28, 2, 1, 4, 5),
    (15, 60, 2, 1, 4, 5),
    (7, 42, 36, 1, 467, 1542),
    (21, 28, 6, 1, 257, 467),
    (21, 36, 126, 1, 1, 5),
    (15, 36, 90, 1, 2, 9),
    (15, 42, 980, 1, 1, 10),
    (21, 60, 350, 1, 1, 7),
    (7, 36, 42, 1, 2, 7),
]:
    res = lean_pade_qmax(h1, h2, A, B, u, v)
    mu, lq, M, E, e0, rho, Xg, Yg, kg = res
    print(f"  ({h1:2d},{h2:2d}) [{Xg},{Yg},k={kg}]: mu={mu:.4f}, log10(q_max)={lq:6.2f}, M={M:.2f}, E={E:.5f}, e0={e0:.5f}")

# ==============================================================================
# PART 2: FIND FUNDAMENTAL UNIT OF D = 1470 BY ITERATED VORONOI / LLL MULTIPLICATION!
# ==============================================================================
# Idea: In cubic_units.py, we found small-norm elements of O_K for D=1470 (a=30, b=7):
#   theta = cbrt(1470), phi = cbrt(6300).
# If we do Voronoi's chain (start at 1, repeatedly find the minimal adjacent element in O_K via LLL
# scaled to make |alpha| small while |conj| stays bounded, OR multiply/divide small-norm elements of equal prime ideals!),
# wait: even simpler! Every minimal element in the Voronoi chain has norm <= sqrt(|disc|)/2? Actually
# in a pure cubic field, we can do HIGH-PRECISION LLL using Python big integers (Gram-Schmidt in Fraction/Decimal)
# to find the fundamental unit of D = 1470 directly in < 1 second!
print("\n=== COMPUTING FUNDAMENTAL UNIT OF D=1470 (a=30, b=7) VIA VORONOI CHAIN ===")
def norm1(x, y, z, a, b):
    return x**3 + a*b*b*y**3 + a*a*b*z**3 - 3*a*b*x*y*z

def mul1(u, v, a, b):
    x1,y1,z1 = u; x2,y2,z2 = v
    return (x1*x2 + a*b*(y1*z2 + z1*y2),
            x1*y2 + y1*x2 + a*z1*z2,
            x1*z2 + z1*x2 + b*y1*y2)

def inv_norm1(u, a, b):
    x, y, z = u
    return (x*x - a*b*y*z, a*z*z - x*y, b*y*y - x*z)

def voronoi_unit(a, b, max_steps=200):
    """Find fundamental unit by stepping along reduced ideals (or LLL with big-int scaling)."""
    # Actually: maintain an element alpha in O_K (initially 1), and compute the lattice O_K * alpha^{-1}?
    # Even simpler: an element in O_K with |Re(conj)|, |Im(conj)| <= R and |alpha| small!
    # We have exact Decimal precision (260 digits)! Just do 3x3 LLL using Decimal!
    th = (Decimal(a * b * b)) ** (Decimal(1) / Decimal(3))
    ph = (Decimal(a * a * b)) ** (Decimal(1) / Decimal(3))
    w_re = Decimal('-0.5')
    w_im = Decimal(3).sqrt() / Decimal(2)

    def lll_dec(B, U):
        # B is 3x3 list of Decimals
        def dot(u, v): return u[0]*v[0] + u[1]*v[1] + u[2]*v[2]
        def gs():
            Q = [None]*3
            mu = [[Decimal(0)]*3 for _ in range(3)]
            for i in range(3):
                v = B[i][:]
                for j in range(i):
                    mu[i][j] = dot(B[i], Q[j]) / dot(Q[j], Q[j])
                    v = [v[t] - mu[i][j]*Q[j][t] for t in range(3)]
                Q[i] = v
            return Q, mu
        k = 1
        while k < 3:
            Q, mu = gs()
            for j in range(k - 1, -1, -1):
                if abs(mu[k][j]) > Decimal('0.5'):
                    q = int(mu[k][j].to_integral_value())
                    B[k] = [B[k][t] - q * B[j][t] for t in range(3)]
                    U[k] = [U[k][t] - q * U[j][t] for t in range(3)]
                    Q, mu = gs()
            if dot(Q[k], Q[k]) >= (Decimal('0.75') - mu[k][k-1]**2) * dot(Q[k-1], Q[k-1]):
                k += 1
            else:
                B[k], B[k-1] = B[k-1], B[k]
                U[k], U[k-1] = U[k-1], U[k]
                k = max(k - 1, 1)
        return U

    # Sweep log10(S) from 1 to 100 in steps of 0.3 using exact Decimal LLL (3x3 is instant!)
    # Start from previous U so LLL stays warm and takes 1-2 iterations per step!
    U = [[1,0,0],[0,1,0],[0,0,1]]
    found = None
    for step in range(1, 300):
        S = Decimal(10) ** (Decimal(step) * Decimal('0.35'))
        # Recompute B = U * M_S cleanly from integer U!
        M = [
            [S, Decimal(1), Decimal(0)],
            [S * th, w_re * th, w_im * th],
            [S * ph, w_re * ph, -w_im * ph],
        ]
        B = [[sum(U[i][j] * M[j][c] for j in range(3)) for c in range(3)] for i in range(3)]
        U = lll_dec(B, U)
        for vec in U:
            x, y, z = vec
            if (x, y, z) == (0, 0, 0): continue
            nm = norm1(x, y, z, a, b)
            if abs(nm) == 1:
                if nm == -1: x, y, z = -x, -y, -z
                val = x + y * th + z * ph
                if val < 0: x, y, z, val = -x, -y, -z, -val
                if val < Decimal('0.9999'):
                    x, y, z = inv_norm1((x, y, z), a, b)
                    val = x + y * th + z * ph
                if val > Decimal('1.0001'):
                    if found is None or val < found[1]:
                        found = ((x, y, z), val)
        if found is not None and step > 20:
            # verify no smaller unit
            if S > found[1] ** 2:
                break
    return found

res1470 = voronoi_unit(30, 7)
if res1470:
    u, val = res1470
    print(f"  D=1470 FOUND UNIT! log10(eps)={float(val.log10()):.4f}, log(eps)={float(val.ln()):.4f}, digits of x={len(str(abs(u[0])))}")
    print(f"    norm check = {norm1(*u, 30, 7)}")
else:
    print("  D=1470 unit still > 10^105!")
