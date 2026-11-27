"""Exact checks for the tensor example, the charging lemma and its exponents."""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb

M = 64
D = M - 1
L = M - 2
P = F(1, D)
S = P + F(1, 10**7)
S_PLUS = P + F(2, 10**7)


def log_bounds(x):
    """Natural log interval via the atanh series; all inputs here are near 1."""
    y = (x - 1) / (x + 1)
    terms = 9
    total = 2 * sum(y ** (2*i + 1) / (2*i + 1) for i in range(terms))
    err = 2 * abs(y) ** (2*terms + 1) / ((2*terms + 1) * (1 - y*y))
    return total - err, total + err


def cycle_polynomial(m):
    d = m - 1
    a = F(m*d, d**4)
    b = a*(d-1)
    z_total = 1 + F(1, d**3)
    return a, b, z_total - a - 2*b


def tensor_checks():
    for m in range(3, 10):
        counts = [0, 0, 0]
        for x, v, y, w in product(range(m), repeat=4):
            if x != y and x != w and v != y and v != w:
                counts[int(x == v) + int(y == w)] += 1
        a, b, c = cycle_polynomial(m)
        assert counts == [c*(m-1)**4, 2*b*(m-1)**4, a*(m-1)**4]
    assert D**5 > 4**5 * M**3  # 1/d < (1/4) m^(-3/5)
    a, b, c = cycle_polynomial(M)
    z = F(L, D)
    lower_log_ratio, upper_log_ratio = log_bounds(1/z)
    lower_const, upper_const = log_bounds(F(M*L, D**2))
    # Bounds on ln(2), hence ln(64) = 6 ln(2).
    lower_lnm, upper_lnm = [6*v for v in log_bounds(F(2))]
    eps_lo = (lower_const + S*lower_log_ratio)/upper_lnm
    eps_hi = (upper_const + S*upper_log_ratio)/lower_lnm
    assert F(47, 10**8) < eps_lo <= eps_hi < F(49, 10**8)
    h = a*z*z + 2*b*z + c
    gap_hi = (log_bounds(h)[1] + 2*S_PLUS*upper_log_ratio)/upper_lnm
    assert gap_hi < -F(35, 10**10)
    excess = log_bounds(a+2*b+c)[1]/lower_lnm
    assert 0 < excess < F(1, 10**6)
    base_degree_lo = 1 + log_bounds(F(D,M))[0]/lower_lnm
    assert base_degree_lo > F(99,100)
    assert F(3,5)+eps_hi-base_degree_lo < -F(38,100)
    assert 3*(F(3,5)+eps_hi)-2*base_degree_lo < -F(17,100)
    min_codeg = F(1,5) + lower_const/lower_lnm
    assert min_codeg > F(19,100)
    print(f"epsilon in [{float(eps_lo):.12g}, {float(eps_hi):.12g}]")
    print(f"low-low exponent gain at most {float(gap_hi):.12g} relative to 12/5+4 eps")


def finite_checks():
    """Every 3 by 4 host, every integer pair scale, both orientations."""
    graphs = 0
    for mask in range(1 << 12):
        left = [{j for j in range(4) if mask & (1 << (4*i+j))} for i in range(3)]
        right = [{i for i in range(3) if j in left[i]} for j in range(4)]
        for a, b in [(left,right), (right,left)]:
            for scale in range(1, 5):
                bucket = [{v for v in range(len(b)) if v != w
                           and scale <= len(b[w] & b[v]) < 2*scale} for w in range(len(b))]
                total = sum(comb(len(b[w] & b[v] & b[h]), 2)
                            for w in range(len(b)) for v,h in combinations(bucket[w],2))
                recharged = sum(comb(len(bucket[w] & a[i] & a[j]),2)
                                for i,j in combinations(range(len(a)),2) for w in a[i] & a[j])
                assert total == recharged
            for i,j in combinations(range(len(a)),2):
                common = a[i] & a[j]
                lhs = sum(len(b[v] & b[h]) for v,h in combinations(common,2))
                rhs = sum(comb(len(common & a[u]),2) for u in range(len(a)) if u not in (i,j))
                assert lhs == rhs + 2*comb(len(common),2)
        graphs += 1
    print(f"{graphs} finite hosts checked in both orientations")


def exponents():
    # Exponent is intercept + slope*epsilon. Solve each competitor as an
    # affine threshold on q by evaluating the symbolic linear functions.
    def competitors(q,e):
        a = F(3,10) + F(3,2)*e
        l = (F(17,5) + 9*e - q)/3
        tail = 1 + 2*e + 2*(F(3,5)+e) + q - (F(8,5)+e)
        return [q+3*a, q+3*l, tail+a, tail+l]

    thresholds = []
    for index in range(4):
        def difference(q,e):
            return 4*q - 4*(F(8,5)+e) - e/2 - competitors(q,e)[index]
        slope_q = difference(F(1),F(0)) - difference(F(0),F(0))
        assert slope_q > 0
        intercept = -difference(F(0),F(0))/slope_q
        slope = -(difference(F(0),F(1))-difference(F(0),F(0)))/slope_q
        thresholds.append((intercept, slope))
    assert thresholds == [(F(73,30),F(3)),(F(49,20),F(27,8)),
                          (F(73,30),F(3)),(F(61,25),F(63,20))]
    # Bottom endpoint with distinct low and high diagonal scales.
    q, h, dw = F(12,5), F(12,5), F(3,10)
    need = 4*h-4*F(8,5)-2*dw
    balanced_regime = F(2,3)*q + F(17,15)
    assert need == F(13,5) < balanced_regime == F(41,15)
    assert dw < (F(17,5)-h)/3
    assert F(86,35)-F(49,20) == F(1,140)
    print("four threshold lines:", thresholds)


if __name__ == "__main__":
    tensor_checks()
    finite_checks()
    exponents()
