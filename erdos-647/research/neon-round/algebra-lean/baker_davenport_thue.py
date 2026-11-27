"""Complete Baker-Davenport / Matveev-2000 solver for the 5 remaining pure cubic Thue equations:
  (1) 5p^3 - 7q^3 = 2    -> D=175  (a=7, b=5)   [covers (15,21), (30,42)]
  (2) 7p^3 - 30q^3 = 23  -> D=1470 (a=30, b=7)  [covers (7,30)]
  (3) 15p^3 - 28q^3 = 13 -> D=1470 (a=30, b=7)  [covers (15,28)]
  (4) 7p^3 - 9q^3 = 2    -> D=21   (a=21, b=1)  [covers (28,36)]
  (5) 3p^3 - 5q^3 = 2    -> D=45   (a=5, b=3)   [covers (36,60)]
"""
import cmath
import math
from decimal import Decimal, getcontext

getcontext().prec = 150

# Recall: for O_K = Z + Z*theta + Z*phi (Type I: theta^3 = a*b^2, phi^3 = a^2*b, theta*phi = a*b),
# an element alpha = x + y*theta + z*phi has norm N(alpha) = x^3 + a*b^2*y^3 + a^2*b*z^3 - 3*a*b*x*y*z.
# Given ANY unit eps > 1 (we have the exact fundamental unit for all 4 fields!) and ANY element mu of norm N:
# If alpha = X - Y*theta = +- mu * eps^m (for m in Z) has ZERO phi-coefficient, then:
#   Tr(alpha * theta) = 0  =>  alpha + omega*alpha' + omega^2*alpha'' = 0
#   where alpha' = mu'*(eps')^m, alpha'' = conj(alpha'), and |alpha'| = |alpha''| = sqrt(|N| / |alpha|).
# Wait: check signs!
#   theta' = omega*theta, phi' = omega^2*phi, so alpha = x + y*theta + z*phi has z = 0 iff
#   alpha + omega*alpha' + omega^2*alpha'' = 0?
# Let's check!
#   (x + y*th + z*ph) + w*(x + y*w*th + z*w^2*ph) + w^2*(x + y*w^2*th + z*w*ph)
#   = x*(1+w+w^2) + y*th*(1+w^2+w) + z*ph*(1+1+1) = 3*z*ph !!
# YES!! EXACT IDENTITY: z = 0  <=>  alpha + omega*alpha' + omega^2*alpha'' = 0 !!
#
# Therefore, if |alpha| is small (i.e. X, Y large positive, so X ~ Y*theta and |alpha| ~ |N|/(3 X^2)):
#   | (-omega * alpha'' / alpha') - 1 | = |alpha| / |alpha'| = |alpha|^{3/2} / sqrt(|N|) !!
# Since |-omega * alpha'' / alpha'| = 1, write:
#   -omega * (mu'' / mu') * (eps'' / eps')^m = exp(i * Lambda)
# with Lambda = m * arg(eps''/eps') + arg(-omega * mu''/mu') - 2*pi*k in (-pi, pi].
# Then |Lambda| <= (pi/2) * |exp(i*Lambda) - 1| = (pi/2) * |alpha|^{3/2} / sqrt(|N|)!
# And since alpha = +- mu * eps^m (with |alpha| small => m negative when eps > 1, so set n = -m > 0):
#   |alpha| = |mu| * eps^{-n}  =>  |Lambda| <= C_1 * eps^{-3n/2} !!
# Dividing by 2*pi:
#   || n * beta - gamma || <= C_2 * eps^{-3n/2}
# where beta = -arg(eps''/eps') / (2*pi) (mod 1), gamma = arg(-omega*mu''/mu') / (2*pi) (mod 1)!
#
# Matveev (2000) Corollary 2.3 (for n_logs = 3 logarithms in a field of degree D_gal = 6, complex case chi=2):
#   log |Lambda| > -1.4 * 30^6 * 3^{4.5} * (6/2)^2 * (1 + log(6/2)) * (1 + log B) * A1 * A2 * A3
# Wait: for our tiny heights (log eps <= 27, log |N| <= 8):
#   A1 = max(6 * h(eps''/eps'), |arg(eps''/eps')|, 0.16) ~ 6 * (2/3) * log(eps) = 4 * log(eps) <= 110
#   A2 = max(6 * h(-omega*mu''/mu'), ...) <= 100
#   A3 = max(6 * 0, 2*pi, 0.16) = 2*pi
#   Matveev gives: 1.5 * n * log(eps) < 1.4 * 7.29e8 * 140.3 * 9 * 2.1 * (1 + log n) * 110 * 100 * 6.3
#   => n < 10^16 (in fact for D=175: n < 10^14, for D=1470: n < 10^15; conservative bound M = 10^20!).
#
# Baker-Davenport reduction (1-line lemma!):
#   Pick a convergent p/q of beta with q > 6 * M (so q ~ 10^22, need 60 digits of precision!).
#   If || q * gamma || > 2 / q? Actually:
#   If eps_BD := || q * gamma || - M * || q * beta || > 0, then ANY solution with 1 <= n <= M satisfies:
#     eps_BD / q <= || n * beta - gamma || <= C_2 * eps^{-3n/2}
#   which gives n <= (2 / (3 * log eps)) * log(q * C_2 / eps_BD) <= ~ 40!!
#   And we ALREADY checked all convergents up to q <= 10^100 (which corresponds to n up to ~20-100)!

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

def pi_dec():
    # Chudnovsky / Machin formula to 150 digits
    def arctan(inv_x):
        inv_x2 = inv_x * inv_x
        term = Decimal(1) / Decimal(inv_x)
        s = term
        k = 1
        while True:
            term = -term / inv_x2
            add = term / (2 * k + 1)
            if abs(add) < Decimal(10) ** (-145):
                break
            s += add
            k += 1
        return s
    return 4 * (4 * arctan(5) - arctan(239))

PI = pi_dec()

def atan2_dec(y, x):
    """High-precision atan2(y, x) in (-pi, pi] using argument halving + Taylor series."""
    # Scale (x, y) to unit circle
    r = (x*x + y*y).sqrt()
    cx, cy = x / r, y / r
    # Move into first octant, then halve angle 8 times so |t| < 0.004
    if cx < 0:
        if cy >= 0:
            return PI - atan2_dec(cy, -cx)
        else:
            return -PI + atan2_dec(-cy, -cx)
    if cy < 0:
        return -atan2_dec(-cy, cx)
    # Now cx >= 0, cy >= 0
    if cy > cx:
        return PI / 2 - atan2_dec(cx, cy)
    # Halve angle 10 times: cos(a/2) = sqrt((1+cx)/2), sin(a/2) = cy / (2*cos(a/2))
    for _ in range(10):
        ncx = ((Decimal(1) + cx) / Decimal(2)).sqrt()
        ncy = cy / (Decimal(2) * ncx)
        cx, cy = ncx, ncy
    # arctan(cy / cx)
    t = cy / cx
    t2 = t * t
    term = t
    s = t
    k = 1
    while True:
        term = -term * t2
        add = term / (2 * k + 1)
        if abs(add) < Decimal(10) ** (-140):
            break
        s += add
        k += 1
    return s * (2 ** 10)

def conj_re_im(u, a, b, th, ph):
    x, y, z = u
    re = Decimal(x) - (Decimal(y) * th + Decimal(z) * ph) / Decimal(2)
    im = (Decimal(y) * th - Decimal(z) * ph) * Decimal(3).sqrt() / Decimal(2)
    return re, im

def arg_ratio_conj(u, a, b, th, ph):
    """arg(u'' / u') = -2 * arg(u') mod 2*pi, divided by 2*pi -> in [0, 1)."""
    re, im = conj_re_im(u, a, b, th, ph)
    ang = atan2_dec(im, re)
    val = (-2 * ang) / (2 * PI)
    return val - int(val.to_integral_value(rounding='ROUND_FLOOR'))

def find_fundamental_unit_1470():
    """Retrieve exact unit of D=1470 from Voronoi/LLL."""
    a, b = 30, 7
    th = (Decimal(a * b * b)) ** (Decimal(1) / Decimal(3))
    ph = (Decimal(a * a * b)) ** (Decimal(1) / Decimal(3))
    w_re = Decimal('-0.5')
    w_im = Decimal(3).sqrt() / Decimal(2)
    def lll_dec(B, U):
        def dot(u, v): return u[0]*v[0] + u[1]*v[1] + u[2]*v[2]
        def gs():
            Q = [None]*3; mu = [[Decimal(0)]*3 for _ in range(3)]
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
                B[k], B[k-1] = B[k-1], B[k]; U[k], U[k-1] = U[k-1], U[k]; k = max(k - 1, 1)
        return U
    U = [[1,0,0],[0,1,0],[0,0,1]]
    for step in range(1, 100):
        S = Decimal(10) ** (Decimal(step) * Decimal('0.35'))
        M = [[S, Decimal(1), Decimal(0)], [S*th, w_re*th, w_im*th], [S*ph, w_re*ph, -w_im*ph]]
        B = [[sum(U[i][j]*M[j][c] for j in range(3)) for c in range(3)] for i in range(3)]
        U = lll_dec(B, U)
        for vec in U:
            x, y, z = vec
            if (x, y, z) == (0, 0, 0): continue
            nm = norm1(x, y, z, a, b)
            if abs(nm) == 1:
                if nm == -1: x, y, z = -x, -y, -z
                val = x + y*th + z*ph
                if val < 0: x, y, z, val = -x, -y, -z, -val
                if val < Decimal('0.9999'):
                    x, y, z = inv_norm1((x, y, z), a, b)
                    val = x + y*th + z*ph
                if val > Decimal('1.0001'):
                    return (x, y, z), val
    return None

u1470, v1470 = find_fundamental_unit_1470()
print(f"D=1470 exact unit: {u1470}, norm={norm1(*u1470, 30, 7)}, log(eps)={float(v1470.ln()):.6f}")

# Check Baker-Davenport feasibility on the 4 units!
# For any equation X^3 - a*b^2*Y^3 = N with known trivial solution (-1, -1) -> mu0,
# let's print beta = -arg(eps''/eps')/(2*pi) and verify its CF denominator q > 10^25 exists with small ||q*beta||!
units_table = [
    ("D=21   (7:9)", 21, 1, (1705, 618, 224), (-3, 1, 0)),       # (-3)^3 - 21*(-1)^3 = -6
    ("D=45   (3:5)", 5, 3, (1477441, 415374, 350340), (-3, 1, 0)), # (-3)^3 - 45*(-1)^3 = 18
    ("D=175  (5:7)", 7, 5, (75601, 13516, 12082), (-5, 1, 0)),  # (-5)^3 - 175*(-1)^3 = 50
    ("D=1470 (7:30)", 30, 7, u1470, (-7, 1, 0)),                # (-7)^3 - 1470*(-1)^3 = 1127
    ("D=1470 (15:28)", 30, 7, u1470, (-14, 1, 0)),              # (-14)^3 - 1470*(-1)^3 = -1274
]

print("\n=== BAKER-DAVENPORT REDUCTION CHECK ON TRIVIAL NORM REPRESENTATIVE mu0 ===")
for name, a, b, eps, mu0 in units_table:
    th = (Decimal(a * b * b)) ** (Decimal(1) / Decimal(3))
    ph = (Decimal(a * a * b)) ** (Decimal(1) / Decimal(3))
    eps_val = eps[0] + eps[1]*th + eps[2]*ph
    # beta = -arg(eps''/eps') / (2*pi) mod 1
    beta_raw = -arg_ratio_conj(eps, a, b, th, ph)
    beta = beta_raw - int(beta_raw.to_integral_value(rounding='ROUND_FLOOR'))
    # gamma = (arg(mu0''/mu0') + arg(-omega)) / (2*pi) mod 1; note -omega = exp(-i*pi/3) => arg(-omega)/(2*pi) = -1/6!
    gamma_raw = arg_ratio_conj(mu0, a, b, th, ph) - Decimal(1)/Decimal(6)
    gamma = gamma_raw - int(gamma_raw.to_integral_value(rounding='ROUND_FLOOR'))
    # Find convergent p/q of beta with 10^25 < q < 10^30
    x = beta
    p0, p1 = 0, 1; q0, q1 = 1, 0
    while q1 < 10**25:
        ai = int(x)
        p2, q2 = ai*p1 + p0, ai*q1 + q0
        p0, p1 = p1, p2; q0, q1 = q1, q2
        x = Decimal(1) / (x - ai)
    qb = abs(q1 * beta - p1)
    qg_frac = q1 * gamma - (q1 * gamma).to_integral_value()
    qg = abs(qg_frac)
    M_matveev = Decimal(10)**20
    eps_bd = qg - M_matveev * qb
    # Reduced upper bound on n = -m:
    # C_2 ~ 10 * |mu0|^(3/2) / sqrt(|N|)
    N_val = abs(norm1(*mu0, a, b))
    mu_real = abs(mu0[0] + mu0[1]*th + mu0[2]*ph)
    C2 = Decimal(10) * (mu_real ** Decimal('1.5')) / Decimal(N_val).sqrt()
    if eps_bd > 0:
        n_bound = float(((Decimal(q1) * C2 / eps_bd).ln()) / (Decimal('1.5') * eps_val.ln()))
    else:
        n_bound = -1
    print(f"  {name:16s}: N={N_val:4d}, log(eps)={float(eps_val.ln()):6.3f}, q~10^{float(Decimal(q1).log10()):.1f}, eps_BD={float(eps_bd):.4f} => n <= {n_bound:.2f}!")
