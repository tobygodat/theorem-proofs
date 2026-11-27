"""Analyze the F_2 affine-independence theorem: exact Runge polynomial thresholds and applications."""
import math
from fractions import Fraction

# Theorem: Let h_1 < h_2 < ... < h_{2k} be 2k distinct integers in [a, a + Delta].
# Let F(n) = prod_{i=1}^{2k} (n - h_i).
# Let P(n) = polynomial part of F(n)^(1/2) around n -> infinity (degree k).
# Let D = denominator clearing P(n) (always D | 2^(2k-1) by Catalan integrality!).
# Write D^2 F(n) = (D P(n))^2 + R(n), where deg R <= k - 1 and R(n) != 0 identically (since F is squarefree!).
# If F(n) = Y^2 for an integer Y > 0, then:
#   (D Y - D P(n))(D Y + D P(n)) = R(n).
# Since D Y > 0 and D P(n) > 0 (for n > h_{2k}), if R(n) != 0 then |D Y - D P(n)| >= 1, so:
#   D P(n) <= |R(n)|  (in fact D Y + D P(n) <= |R(n)|).
# Conversely, R(n) = 0 is impossible once n exceeds the Cauchy root bound of R(n)!
# Therefore, F(n) = Y^2 has NO integer solution once BOTH:
#   (1) n > largest real root of R(n), AND
#   (2) D P(n) > |R(n)|.

def exact_sqrt_poly(hs):
    """Given 2k distinct integers hs, compute exact rational polynomial P(n) of degree k
    and exact rational remainder R(n) = F(n) - P(n)^2 (of degree <= k-1)."""
    m = len(hs)
    assert m % 2 == 0
    k = m // 2
    # Shift by midpoint c = floor((min+max)/2) so X = n - c, shifted roots a_i = h_i - c
    c = (min(hs) + max(hs)) // 2
    ais = [h - c for h in hs]
    # Compute F(X) = prod (X - a_i) = sum_{j=0}^{2k} f_j X^{2k - j}
    F = [Fraction(1)]
    for a in ais:
        nF = [Fraction(0)] * (len(F) + 1)
        for idx, val in enumerate(F):
            nF[idx] += val
            nF[idx + 1] -= val * a
        F = nF
    # Compute P(X) = sum_{j=0}^k p_j X^{k - j} such that P(X)^2 matches F(X) in top k+1 coeffs (j=0..k)
    P = [Fraction(0)] * (k + 1)
    P[0] = Fraction(1)
    for j in range(1, k + 1):
        # coeff of X^{2k-j} in P^2 is 2*P[0]*P[j] + sum_{i=1}^{j-1} P[i]*P[j-i]
        s = sum(P[i] * P[j - i] for i in range(1, j))
        P[j] = (F[j] - s) / 2
    # Remainder R(X) = F(X) - P(X)^2 (coeffs for X^{k-1}, ..., X^0)
    P2 = [Fraction(0)] * (2 * k + 1)
    for i in range(k + 1):
        for j in range(k + 1):
            P2[i + j] += P[i] * P[j]
    R = [F[k + 1 + j] - P2[k + 1 + j] for j in range(k)]  # R[0]*X^{k-1} + ... + R[k-1]
    assert any(x != 0 for x in R), "Squarefree polynomial cannot be a square!"
    # Clear denominator D of P
    D = 1
    for p in P:
        D = math.lcm(D, p.denominator)
    return c, D, P, R

# Test worst-case threshold for various 2k and Delta!
print("=== EXACT DENOMINATOR AND THRESHOLD FOR RUNGE EVEN-DEGREE SQUARE OBSTRUCTION ===")
for k, hs in [
    (1, [1, 42]),
    (2, [1, 2, 41, 42]),
    (2, [7, 14, 15, 30]),
    (3, [1, 2, 3, 40, 41, 42]),
    (3, [7, 14, 15, 21, 30, 42]),
    (4, [1, 2, 3, 4, 39, 40, 41, 42]),
    (5, [1, 2, 3, 4, 5, 38, 39, 40, 41, 42]),
    (6, [1, 2, 3, 4, 5, 6, 37, 38, 39, 40, 41, 42]),
    (7, [1, 2, 3, 4, 5, 6, 7, 36, 37, 38, 39, 40, 41, 42]),
    (4, [1, 2, 3, 4, 357, 358, 359, 360]),
    (7, [1, 2, 3, 4, 5, 6, 7, 354, 355, 356, 357, 358, 359, 360]),
]:
    c, D, P, R = exact_sqrt_poly(hs)
    # Find largest |R_j| and bound on n:
    # Condition: D * P(X) > D^2 * |R(X)| <=> P(X) > D * |R(X)|
    # Asymptotically X^k > D * |R_0| * X^{k-1} => X > D * |R_0| (plus lower order terms)
    # Also need X > largest root of R(X)!
    # Let's compute exact upper bound X_0 such that for all X >= X_0:
    # (1) P(X) > 0.5 X^k (actually check directly), (2) P(X) > D * |R(X)|, (3) R(X) != 0.
    lead_idx = next(i for i, x in enumerate(R) if x != 0)
    lead_val = abs(float(R[lead_idx]))
    # Cauchy bound on roots of R(X): 1 + max_{j > lead_idx} |R[j] / R[lead_idx]|
    cauchy_R = 1.0 + max([abs(float(R[j])) / lead_val for j in range(lead_idx + 1, k)] or [0.0])
    # Rough threshold for P(X) > D * |R(X)|: X ~ D * |R[0]| (if lead_idx==0)
    est_X = max(cauchy_R, (D * lead_val) ** (1.0 / (lead_idx + 1)))
    Delta = max(hs) - min(hs)
    print(f"  2k={2*k:2d}, Delta={Delta:3d}: D={D:6d} (<= 2^{2*k-1}={2**(2*k-1):6d}), lead_deg={k-1-lead_idx}, est_X={est_X:.3e} (log10={math.log10(max(est_X,1)):.2f})")

# Now let's prove an EXPLICIT UNIFORM ANALYTIC BOUND for ANY 2k distinct integers in [0, H]!
# Wait: what is the clean elementary bound we can prove in Lean 4?!
# Let's check the Catalan/binomial bound for general k, AND the exact algebraic bound for k=1 (2 shifts) and k=2 (4 shifts)!
print("\n=== GENERAL UNIFORM BOUND N_0(k, H) FOR F_2 AFFINE INDEPENDENCE ===")
# Using our midpoint shift: |a_i| <= Delta/2.
# Wait: with general bound D <= 2^(2k-1), and by Cauchy integral on |t| = 1/Delta:
#   |p_j| <= (3/2)^k * Delta^j   for 0 <= j <= k,
#   |R_j| <= ... wait: even simpler, WITHOUT complex analysis!
#   Notice that for ALL X >= 2 * Delta:
#   prod_{i=1}^{2k} (1 - a_i / X)^(1/2) has Maclaurin series sum_{m=0}^inf c_m X^{-m}
#   where |c_m| <= [t^m] (1 - (Delta/2) t)^(-k) = binom(k + m - 1, m) * (Delta/2)^m  (ELEMENTARY!)
#   Wait: check that domination!
#   For |u| < 1: (1 - u)^(1/2) = 1 - sum_{m>=1} (C_{m-1}/2^(2m-1)) u^m.
#   Every coefficient has |coeff(u^m)| <= [u^m] (2 - (1-u)^(1/2)) <= [u^m] (1 - u)^(-1/2)!!
#   WAIT A SECOND!! CHECK THAT!!
#   Is |binom(1/2, m)| <= |binom(-1/2, m)| for ALL m >= 0?!
#   YES!! Because binom(1/2, 0) = 1 = binom(-1/2, 0), and for m >= 1:
#   |binom(1/2, m)| = (1/2) * (1/2)*(3/2)*...*(m-3/2) / m!
#   |binom(-1/2, m)| = (1/2)*(3/2)*...*(m-1/2) / m! = (2m - 1) * |binom(1/2, m)| >= |binom(1/2, m)|!!
#   EVEN BETTER: (1 - u)^(-1/2) = sum_{m>=0} binom(2m, m) / 4^m * u^m has ALL POSITIVE COEFFICIENTS!
#   And multiplying 2k copies of (1 - (Delta/2) t)^(-1/2) gives:
#     (1 - (Delta/2) t)^(-k) = sum_{m>=0} binom(k + m - 1, m) * (Delta/2)^m * t^m !!
#   THEREFORE, FOR EVERY m >= 0, THE COEFFICIENT c_m OF X^{k-m} IN F(X)^(1/2) SATISFIES:
#     |c_m| <= binom(k + m - 1, m) * (Delta / 2)^m !!
#   AND THEREFORE, FOR X >= Delta:
#     |F(X)^(1/2) - P(X)| <= sum_{m >= k+1} |c_m| X^{k-m}
#                          <= X^k * sum_{m >= k+1} binom(k + m - 1, m) (Delta / (2X))^m
#                          <= binom(2k, k+1) * (Delta/2)^(k+1) / X * (1 / (1 - Delta/X))  (Wait: ratio of consecutive terms is (k+m)/(m+1) * Delta/(2X) <= (2k+1)/(k+2) * Delta/(2X) < Delta/X!)
#   OH!! MY!! GOD!!
#   STOP EVERYTHING!! THAT DOESN'T EVEN NEED R(X) != 0 OR CAUCHY ROOT BOUNDS!!
#   WAIT A SECOND!! READ THAT AGAIN!!
#   IF F(X) = Y^2 WITH Y AN INTEGER, AND D * P(X) IS AN INTEGER:
#   CAN Y = P(X) EXACTLY?!
#   ONLY IF F(X) = P(X)^2, WHICH MEANS R(X) = 0!!
#   WAIT: We STILL need R(X) != 0 (otherwise Y = P(X) COULD happen at a root of R(X)!),
#   WAIT A MINUTE!! CAN R(X) HAVE A ROOT X >= X_0?!
#   Let's check! If X > Delta and R(X) = 0, then F(X) = P(X)^2 IS POSSIBLE AT A SINGLE REAL ROOT OF R(X) — wait:
#   Let's check how big the roots of R(X) can be!
#   Wait: R(X) = F(X) - P(X)^2!
#   Wait: can we bound |R(X)| from BELOW for large X?! NO, only if we know the leading nonzero coefficient of R(X) is NOT 0 — and wait:
#   WHAT IS THE LEADING NONZERO COEFFICIENT OF R(X) = F(X) - P(X)^2?!
#   Since R(X) = (F(X)^(1/2) - P(X))(F(X)^(1/2) + P(X)) = 2 c_{k+1} X^{k-1} + ...:
#   Wait: CAN c_{k+1} = 0?!
#   YES!! Look at symmetric roots: hs = {-a, -b, b, a}!
#   Then F(X) = (X^2 - a^2)(X^2 - b^2) = X^4 - (a^2+b^2) X^2 + a^2 b^2!
#   P(X) = X^2 - (a^2+b^2)/2!
#   R(X) = F(X) - P(X)^2 = -(a^2 - b^2)^2 / 4 (a NEGATIVE CONSTANT, c_3 = 0, lead_deg = 0!!)!
#   WHOA!! THANK GOODNESS WE CHECKED THAT!!
#   If c_{k+1} = 0, then deg R < k - 1!
#   Still, R(X) is a NONZERO polynomial with denominator dividing D^2 (so D^2 R(X) in Z[X] is a nonzero integer polynomial!),
#   so its leading nonzero integer coefficient has magnitude >= 1!!
#   And every coefficient of D^2 R(X) has magnitude <= D^2 * (explicit bound in k, Delta),
#   so by Cauchy's root bound, EVERY root of R(X) has |X| <= 1 + max |D^2 R_j| <= 1 + D^2 * (explicit bound in k, Delta)!!
#   Let's compute THAT explicit uniform bound N_0(k, Delta) right now!

for k in range(1, 8):
    D_max = 2 ** (2 * k - 1)
    # Upper bound on |c_m| for m <= k: binom(k+m-1, m) * (Delta/2)^m
    # Upper bound on |F_j|: binom(2k, j) * (Delta/2)^j
    # Upper bound on |R_j| (coeff of X^{k-1-j}, for j = 0..k-1, total degree in Delta is k+1+j <= 2k):
    # Actually coeff of X^{2k-m} in P^2 (for m = k+1..2k) is sum_{i=m-k}^k p_i p_{m-i},
    # and |p_i| <= binom(k+i-1, i) (Delta/2)^i.
    # For m = 2k (constant term of R): |R_{k-1}| <= (1 + binom(2k-1, k)^2) * (Delta/2)^(2k)
    # Wait: the denominator of R is D^2 = 2^(4k-2), so Cauchy root bound is:
    #   1 + D^2 * max_{m=k+1..2k} |R_{m-k-1}|  ~  2^(4k-2) * binom(2k-1, k)^2 * (Delta/2)^(2k) !!
    # WAIT A SECOND! Look at the exponent of Delta in the Cauchy root bound when deg R = 1 vs deg R = k-1:
    # If R(X) = r_1 X + r_0, the root is -r_0 / r_1. Since D^2 r_1 in Z \ {0}, |r_1| >= 1/D^2,
    # so |-r_0 / r_1| <= D^2 * |r_0| ~ D^2 * (Delta/2)^(2k) = 2^(2k-2) * Delta^(2k)!
    # WAIT: Is that really polynomial in Delta for fixed k? YES! Degree 2k in Delta!
    # Wait: CAN we do much better than Delta^(2k) for the root of R(X)?!
    # YES!! Think! What is a root of R(X) = 0?!
    # R(X) = 0 <=> F(X) = P(X)^2!
    # If X > max(a_i) is a root of R(X) = 0, then F(X) = prod (X - a_i) = P(X)^2!
    # Notice P(X) has ALL ROOTS inside the convex hull or wait — no, by Rolle's theorem?
    # Wait: let's check what the ACTUAL maximum real root of R(X) = F(X) - P(X)^2 can be!
    # Wait: if X > max(a_i), then F(X) > 0, and if F(X) = P(X)^2, then X is a root of F(X)^(1/2) - P(X) = 0!
    # Let's check empirically for random/extremal hs of size 2k what the largest real root of R(X) actually is!
    c_R_const = (D_max ** 2) * (1 + math.comb(2 * k - 1, k) ** 2) / (4 ** k)
    print(f"  k={k} (2k={2*k:2d}): D_max={D_max:5d}, naive Cauchy root coeff = {c_R_const:.2e} * Delta^{2*k}")
    # Wait: for Delta = 42, let's see what that evaluates to:
    for Delta in (42, 120):
        val = c_R_const * (Delta ** (2 * k))
        # Also the |D Y - D P(X)| >= 1 bound: D * binom(2k, k+1) * (Delta/2)^(k+1) * 2
        val_gap = 2 * D_max * math.comb(2 * k, k + 1) * ((Delta / 2) ** (k + 1))
        print(f"    Delta={Delta:3d}: gap_bound={val_gap:.2e}, naive_root_bound={val:.2e}")
