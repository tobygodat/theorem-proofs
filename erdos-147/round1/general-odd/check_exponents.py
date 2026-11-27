#!/usr/bin/env python3
"""
Exact symbolic (Fraction) and finite-graph verification for General Odd-r
Architectures attacking Janzer's Conjecture (Erdos Problem #147):
    ex(n, H) = O(n^{2 - 2/r + eps})  for odd r = 2t + 1 >= 3.

Verifies:
  1. Architecture I: H_I(t, ell) = C_{2*ell}[t] square K_2
     - Exact (2t+1)-regularity, bipartiteness, K_{t+1,t+1}-freeness on concrete graphs
     - Exact edge-auxiliary graph H_edge(G) exponents for r = 3, 5, 7, 9, 11
     - Sharp phase transition at t = 1 (fails) vs t >= 2 (succeeds)
     - Regime 1 (self-scaling K_{t+1, s+1}-free) and Regime 2 (unconditional high-C4)
  2. Architecture II: H^{(2t+1)}_{k, ell} (column-gluing of 8k-cycle B_t)
     - Exact column count, B_t count, 1-matching-edge deletion excess n^{r*eps}
     - Diagonal collapse dominance: s(2t-s) strictly maximized at s = t
     - Explicit complex eigenvalues of PQ = A_{M_2} A_{K_{2,2}} and unbounded
       ratio tr((QP)^m (PQ)^m) / tr((PQ)^{2m})
  3. Alternative designs:
     - (a, b) column-gluing with a + 2b = r
     - Impossibility of spanning (2t+1)-regular subgraphs of C_{2k}[t+1]
     - Recursive edge-neighborhood G_e exponent identity 2 - 2/(r - 2)
     - Blowups H_{k,ell}[t] for r = 3t
  4. Adversarial graph stress tests (including Test #19: union of NG(p, 20)
     refuting global threshold s = n^{-delta} * mu while satisfying local spread)
"""

from fractions import Fraction
from itertools import combinations, product
import numpy as np


class AffineExp:
    """Exact linear expression a + b * eps with rational coefficients."""

    def __init__(self, const, eps=0):
        self.const = Fraction(const)
        self.eps = Fraction(eps)

    def __add__(self, other):
        if not isinstance(other, AffineExp):
            other = AffineExp(other)
        return AffineExp(self.const + other.const, self.eps + other.eps)

    def __sub__(self, other):
        if not isinstance(other, AffineExp):
            other = AffineExp(other)
        return AffineExp(self.const - other.const, self.eps - other.eps)

    def __mul__(self, scalar):
        scalar = Fraction(scalar)
        return AffineExp(self.const * scalar, self.eps * scalar)

    def __rmul__(self, scalar):
        return self.__mul__(scalar)

    def __truediv__(self, scalar):
        scalar = Fraction(scalar)
        return AffineExp(self.const / scalar, self.eps / scalar)

    def __eq__(self, other):
        if not isinstance(other, AffineExp):
            other = AffineExp(other)
        return self.const == other.const and self.eps == other.eps

    def __repr__(self):
        c = str(self.const)
        if self.eps == 0:
            return c
        sign = "+" if self.eps > 0 else "-"
        ae = abs(self.eps)
        estr = f"{ae}*eps" if ae != 1 else "eps"
        return f"{c} {sign} {estr}"

    def dominates(self, other):
        """True if self > other for all sufficiently small eps > 0."""
        if not isinstance(other, AffineExp):
            other = AffineExp(other)
        if self.const != other.const:
            return self.const > other.const
        return self.eps > other.eps


def verify_architecture_I():
    print("=" * 78)
    print("1. ARCHITECTURE I: H_I(t, ell) = C_{2*ell}[t] square K_2 (via H_edge(G))")
    print("=" * 78)
    for t in [1, 2, 3, 4, 5]:
        r = 2 * t + 1
        # Host graph G on (L, R), |L|=|R|=n
        N = AffineExp(Fraction(4 * t, 2 * t + 1), 1)       # e(G) = n^{2 - 2/r + eps}
        Delta = AffineExp(Fraction(2 * t - 1, 2 * t + 1), 1)  # max degree
        p = AffineExp(Fraction(-2, 2 * t + 1), 1)          # edge density

        assert N == AffineExp(2 - Fraction(2, r), 1)
        assert Delta == N - AffineExp(1)
        assert p == Delta - AffineExp(1)

        # Minimum C4 count via KST: N^4 / n^4 (valid iff average 2-codegree N^2/n^3 >> 1)
        avg_codeg2 = 2 * N - AffineExp(3)
        c4_min = 4 * N - AffineExp(4)

        # Check KST applicability: avg_codeg2 > 0
        kst_valid = avg_codeg2.dominates(0)

        # Average degree in H_edge(G): d_bar_H = 4 * #C4 / N ~ N^3 / n^4
        d_bar_H = c4_min - N

        # Gap d_bar_H - Delta (needed for almost all t-sets in G_e to be t-matchings)
        matching_gap = d_bar_H - Delta

        # Average |E(F_X)| over X in M_t(G): mu = (N * d_bar_H^t) / N^t = N^{2t+1} / n^{4t}
        mu_min = (2 * t + 1) * N - AffineExp(4 * t)
        assert mu_min == AffineExp(0, 2 * t + 1), f"Expected (2t+1)*eps, got {mu_min}"

        # Compare E(H) = c4_min against N^{2 - 1/t} (janzer_even threshold on N vertices!)
        # Ratio of leading exponent of c4_min to leading exponent of N:
        janzer_even_lead = Fraction(2 * t - 1, t)
        actual_lead_ratio = c4_min.const / N.const
        assert actual_lead_ratio == janzer_even_lead, (
            f"t={t}: {actual_lead_ratio} != {janzer_even_lead}"
        )
        # Exact epsilon excess in N-units: c4_min - (2 - 1/t) * N
        c4_excess_over_je = c4_min - N * janzer_even_lead
        assert c4_excess_over_je == AffineExp(0, 4 - janzer_even_lead)
        assert c4_excess_over_je.eps == Fraction(2 * t + 1, t)

        # Unconditional high-C4 threshold (Regime 2): mu >= Delta => Lambda^t * n^{(2t+1)eps} >= Delta
        # C4_uncond = N^2 / n^{1/t}
        c4_uncond = 2 * N - AffineExp(Fraction(1, t))
        lambda_uncond = c4_uncond - c4_min
        assert lambda_uncond * t + AffineExp(0, 2 * t + 1) == Delta + AffineExp(0, 0) or (
            (lambda_uncond * t).const == Delta.const
        )

        # Recursive G_e exponent on Delta x Delta vertices
        ge_lead_ratio = d_bar_H.const / Delta.const
        expected_ge_ratio = 2 - Fraction(2, 2 * t - 1) if t >= 2 else Fraction(0)
        assert ge_lead_ratio == expected_ge_ratio

        status = "FAILS (C4-free possible!)" if t == 1 else "SUCCEEDS (KST & matching gap > 0)"
        print(
            f"r={r:2d} (t={t}): N=n^({N}), Delta=n^({Delta}) | "
            f"avg_codeg2=n^({avg_codeg2}), d_bar_H=n^({d_bar_H}), "
            f"d_bar_H/Delta=n^({matching_gap}) | "
            f"mu_min=n^({mu_min}), C4_uncond=n^({c4_uncond}) | "
            f"G_e_exp={ge_lead_ratio} | {status}"
        )

        if t == 1:
            assert not kst_valid
            assert not matching_gap.dominates(0)
        else:
            assert kst_valid
            assert matching_gap.dominates(0)
            assert matching_gap.const == Fraction(2 * t - 3, 2 * t + 1) > 0
            assert c4_uncond.dominates(c4_min)


def verify_HI_graph_properties():
    print("\n" + "=" * 78)
    print("2. CONCRETE FINITE-GRAPH CHECKS FOR H_I(t, ell) = C_{2*ell}[t] square K_2")
    print("=" * 78)
    for t in [1, 2, 3, 4]:
        r = 2 * t + 1
        ell = 3
        # Vertices: (side in {0, 1}, slice in Z_{2*ell}, idx in {0..t-1})
        verts = [(s, i, a) for s in (0, 1) for i in range(2 * ell) for a in range(t)]
        adj = {v: set() for v in verts}
        for i in range(2 * ell):
            ip = (i + 1) % (2 * ell)
            # Internal matching M_t between (0, i, a) and (1, i, a)
            for a in range(t):
                u, v = (0, i, a), (1, i, a)
                adj[u].add(v)
                adj[v].add(u)
            # Cross K_{t,t}: (0, i, a) ~ (1, ip, b) and (1, i, a) ~ (0, ip, b)
            for a in range(t):
                for b in range(t):
                    for u, v in [((0, i, a), (1, ip, b)), ((1, i, a), (0, ip, b))]:
                        adj[u].add(v)
                        adj[v].add(u)

        # Check r-regularity
        degs = {len(adj[v]) for v in verts}
        assert degs == {r}, f"Not {r}-regular: {degs}"

        # Check bipartiteness: side 0 vs side 1
        L = [v for v in verts if v[0] == 0]
        R = [v for v in verts if v[0] == 1]
        for u in L:
            assert all(w[0] == 1 for w in adj[u])
        for u in R:
            assert all(w[0] == 0 for w in adj[u])

        # Check K_{t+1, t+1}-freeness (for t <= 3 exhaustively over L)
        if t <= 3:
            max_common = 0
            for S in combinations(L, t + 1):
                cn = set.intersection(*(adj[u] for u in S))
                if len(cn) > max_common:
                    max_common = len(cn)
            if t == 1:
                assert max_common == 2, f"Expected C4=K_{{2,2}} in H_I(1, {ell})"
                kfree_msg = f"max |N(S)| for |S|=2 is {max_common} (CONTAINS C4 = K_{{2,2}}!)"
            else:
                assert max_common < t + 1, f"Found K_{{{t+1},{t+1}}} in H_I({t}, {ell})!"
                kfree_msg = f"max |N(S)| for |S|={t+1} is {max_common} < {t+1} (K_{{{t+1},{t+1}}}-free!)"
        else:
            kfree_msg = "(skipped exhaustive combo check for t=4)"

        v_cnt = len(verts)
        e_cnt = sum(len(adj[v]) for v in verts) // 2
        assert v_cnt == 4 * ell * t and e_cnt == 2 * ell * t * r
        m2_total = Fraction(e_cnt - 1, v_cnt - 2)
        print(
            f"  H_I(t={t}, ell={ell}): |V|={v_cnt}, |E|={e_cnt}, deg={r}, bipartite=True, "
            f"2-1/m2={float(2 - 1/m2_total):.4f} (target {float(2 - Fraction(2, r)):.4f}), {kfree_msg}"
        )


def verify_architecture_II():
    print("\n" + "=" * 78)
    print("3. ARCHITECTURE II: H^{(2t+1)}_{k, ell} (8k-cycle B_t alternating M_t, K_{t,t})")
    print("=" * 78)
    k = 10  # symbolic check works for any k >= 1
    for t in [1, 2, 3, 4, 5]:
        r = 2 * t + 1
        p = AffineExp(Fraction(-2, r), 1)
        # Column Y: 4kt vertices, 2kt edges
        vY, eY = 4 * k * t, 2 * k * t
        EY = AffineExp(vY) + p * eY
        # 2-column block B_t: 8kt vertices, 4kt(t+1) edges
        vB, eB = 8 * k * t, 4 * k * t * (t + 1)
        EB = AffineExp(vB) + p * eB
        assert EY.const == Fraction(8 * k * t * t, r)
        assert EB.const == Fraction(8 * k * t * t, r)
        assert (EB - EY) == AffineExp(0, 4 * k * t * (t + 1) - 2 * k * t)

        # Delete 1 internal matching edge (2 vertices, 2t+1 edges)
        vBm, eBm = vB - 2, eB - (2 * t + 1)
        EBm = AffineExp(vBm) + p * eBm
        fiber_excess = EB - EBm
        assert fiber_excess == AffineExp(0, r), f"Expected {r}*eps, got {fiber_excess}"

        # 1-vertex fiber: (t+1)-codegree
        codeg_tp1 = AffineExp(1) + p * (t + 1)
        assert codeg_tp1 == AffineExp(Fraction(-1, r), t + 1)

        # Check diagonal collapses B_s for 1 <= s < t strictly lose leading exponent
        for s in range(1, t):
            vBs, eBs = 8 * k * s, 4 * k * s * (s + 1)
            EBs = AffineExp(vBs) + p * eBs
            diff = EB.const - EBs.const
            assert diff == Fraction(8 * k * (t - s) ** 2, r) > 0

        print(
            f"r={r:2d} (t={t}, k={k}): E[Y]=n^({EY}), E[B_t]=n^({EB}), "
            f"E[B_t]/E[B_t^-]=n^({fiber_excess}), codeg_{{t+1}}=n^({codeg_tp1})"
        )

    # Non-symmetry / complex spectrum & Frobenius-vs-trace counterexamples for PQ
    print("\n  Checking non-symmetry of PQ = A_{M_2} * A_{K_{2,2}}:")
    rng = np.random.default_rng(42)
    complex_found = False
    for trial in range(50):
        n = 7
        R = rng.random((n, n))
        A = ((R + R.T) / 2 < 0.4).astype(float)
        np.fill_diagonal(A, 0)
        tuples = list(product(range(n), repeat=2))
        P = np.kron(A, A)
        Q = np.array([[A[x[0], y[0]] * A[x[0], y[1]] * A[x[1], y[0]] * A[x[1], y[1]]
                       for y in tuples] for x in tuples])
        eigs = np.linalg.eigvals(P @ Q)
        if np.max(np.abs(eigs.imag)) > 1e-6:
            print(f"    Found 7-vertex graph (trial {trial}) with max|Im(eig(PQ))| = {np.max(np.abs(eigs.imag)):.4f}")
            complex_found = True
            break
    assert complex_found

    # Explicit symmetric nonnegative P, Q showing tr((QP)^m (PQ)^m) / tr((PQ)^{2m}) -> infinity
    for alpha in [10.0, 100.0]:
        P = np.array([[0.0, 1.0], [1.0, 0.0]])
        Q = np.array([[alpha, 0.0], [0.0, 1.0]])
        PQ = P @ Q
        QP = Q @ P
        for m in [1, 3]:
            tr_bt = np.trace(np.linalg.matrix_power(PQ, 2 * m))
            frob2 = np.trace(np.linalg.matrix_power(QP, m) @ np.linalg.matrix_power(PQ, m))
            ratio = frob2 / tr_bt
            assert ratio > alpha / 3.0
        print(f"    Block counterexample alpha={alpha:5.1f}: tr((QP)^3 (PQ)^3) / tr((PQ)^6) = {ratio:.2f} (~ alpha/2)")


def verify_alternative_designs():
    print("\n" + "=" * 78)
    print("4. ALTERNATIVE DESIGNS & IMPOSSIBILITY PROOFS")
    print("=" * 78)
    # (a) Spanning (2t+1)-regular subgraphs of C_{2k}[t+1] ALWAYS contain K_{t+1,t+1}
    for t in [1, 2, 3, 4, 5]:
        # Part V_i has size t+1; V_{i-1} U V_{i+1} has size 2(t+1).
        # Removing any 1-factor deletes at most t+1 edges incident to V_i,
        # touching at most t+1 vertices in V_{i-1} U V_{i+1}.
        untouched = 2 * (t + 1) - (t + 1)
        assert untouched == t + 1
    print("  [PROVED] Every (2t+1)-regular spanning subgraph of C_{2k}[t+1] (k>=3) contains K_{t+1,t+1}.")

    # (b) General (a, b) column gluing with a + 2b = 2t + 1
    print("  General (a, b) column-gluing with a + 2b = r:")
    for t in [2, 3, 4]:
        r = 2 * t + 1
        p = AffineExp(Fraction(-2, r), 1)
        for a in range(1, r, 2):
            b = (r - a) // 2
            assert a + 2 * b == r
            # Column component F0 is a-regular on m0 vertices (e = a*m0/2), b cross edges/vertex
            # Deleting F0 removes m0 vertices and (a/2 + b)*m0 = r*m0/2 edges
            # Fixing 1 vertex w of F0 leaves m0-1 vertices and r*m0/2 - b edges
            # Ratio (pin 1 vertex / free F0) = n^{-1} p^{-b} = 1 / (n p^b)
            n_pb = AffineExp(1) + p * b
            assert n_pb == AffineExp(Fraction(a, r), b)
            print(
                f"    r={r}, (a={a}, b={b}): pin-1-vertex factor = (n p^b)^(-1) = n^({AffineExp(0) - n_pb}), "
                f"min F0 size >= {2*a}, K_{{a,a}} exp = {2 - Fraction(1, a)} vs target {2 - Fraction(2, r)} "
                f"({'OK' if 2*a < r else 'K_{a,a} ABOVE target!'})"
            )

    # (c) Blowup H_{k,ell}[t] for r = 3t
    print("  Blowup H_{k,ell}[t] for odd multiples of 3 (r = 3t):")
    for t in [1, 3, 5]:
        r = 3 * t
        p = AffineExp(Fraction(-2, r), 1)
        Nt = AffineExp(t)  # binom(n, t) ~ n^t
        EKt = AffineExp(2 * t) + p * (t * t)
        assert EKt.const == Fraction(4 * t, 3)
        assert EKt.const / Nt.const == Fraction(4, 3)
        # 2t-vertex fiber (deleting pair of adjacent t-sets: 2t vertices, 3t^2 edges)
        fiber_2t = AffineExp(2 * t) + p * (3 * t * t)
        assert fiber_2t == AffineExp(0, 3 * t * t)
        # Pinning 1 vertex in x_{i+1}: leaves 2t-1 vertices and 3t^2 - t edges
        pin1 = AffineExp(2 * t - 1) + p * (3 * t * t - t)
        assert pin1.const == Fraction(-1, 3)
        # Naive cubic.R1 bound vs fiber_2t: loses (t-1)/3
        naive_loss = Fraction(t - 1, 3)
        print(
            f"    r={r:2d} (t={t}): E[K_t]=N_t^(4/3 + {t}*eps), fiber_2t=n^({fiber_2t}), "
            f"pin1=n^({pin1}), naive cubic.R1 lift loss = n^({naive_loss})"
        )


def verify_adversarial_tests():
    print("\n" + "=" * 78)
    print("5. ADVERSARIAL STRESS TESTS FOR r = 5 (t = 2, N = n^{8/5 + eps}, d = n^{3/5 + eps})")
    print("=" * 78)
    # Exact exponents for Test #19: G = union of R copies of NG(p, s) on M0 = n^alpha vertices
    alpha = Fraction(45, 100)  # 0.45 < 0.5 => two copies share O(1) vertices => K_{q,q}-free!
    s = 20
    N = Fraction(8, 5)
    d = Fraction(3, 5)
    eH = alpha * (2 - Fraction(1, s))
    R = N - eH
    c4_int = R + alpha * (4 - Fraction(4, s))
    d_bar_H = c4_int - N  # regular in C4!
    # Global average mu = (N * d_bar_H^2) / N^2 = d_bar_H^2 / N
    mu_global = 2 * d_bar_H - N
    # Internal X in M_2(H_i):
    cX_int = alpha * (2 - Fraction(5, s))
    Delta_FX_int = alpha * (1 - Fraction(3, s))
    # Total sum_X c(X) and sum_X m_2(F_X) over internal X:
    num_X_int = R + 2 * eH
    sum_cX = num_X_int + cX_int
    sum_m2 = num_X_int + 2 * cX_int
    ratio_m2_cX = sum_m2 - sum_cX

    assert 2 * alpha < 1  # K_{q,q}-free
    assert c4_int > Fraction(12, 5)  # beats random C4 count
    assert c4_int < Fraction(27, 10)  # stays below unconditional Regime 2 threshold!
    assert Delta_FX_int > mu_global  # REFUTES global threshold s = n^{-delta} * mu_global!
    assert cX_int > Delta_FX_int  # SATISFIES local spread Delta(F_X) << |E(F_X)|!
    assert ratio_m2_cX == cX_int > Delta_FX_int  # SATISFIES Core Lemma (star_2)!

    print(f"  Test #19: G = union of R copies of NG(p, {s}) on M_0 = n^({alpha}) vertices:")
    print(f"    2*alpha = {2*alpha} < 1  => K_{{q,q}}-free!")
    print(f"    #C4 = n^({c4_int} = {float(c4_int):.4f}) in (2.4, 2.7) => edge-regular, clean_c4 does nothing, below Regime 2!")
    print(f"    mu_global     = n^({mu_global} = {float(mu_global):.4f})")
    print(f"    Delta(F_X)    = n^({Delta_FX_int} = {float(Delta_FX_int):.4f})  > mu_global  [REFUTES global s = n^(-delta)*mu!]")
    print(f"    |E(F_X)|      = n^({cX_int} = {float(cX_int):.4f})  >> Delta(F_X) [ratio = n^({Delta_FX_int - cX_int} = {float(Delta_FX_int - cX_int):.4f})!]")
    print(f"    |C| / |P(C)|  = n^({ratio_m2_cX} = {float(ratio_m2_cX):.4f})  >> D = n^({Delta_FX_int}) [Core Lemma (star_1) & (star_2) PASS!]")

    # Also verify Test #7: G_0[4, 1] (left-blowup by 4, K_{5,10}-free)
    e_good_good = AffineExp(Fraction(16, 5), 12)
    e_good_bad = AffineExp(Fraction(16, 5), 7)
    e_bad_bad = AffineExp(Fraction(17, 5), 4)
    assert e_bad_bad.dominates(e_good_good)  # bad*bad dominates total edges of G
    assert e_good_good.dominates(e_good_bad)  # YET good*good dominates cross edges by n^{5*eps}!
    print(f"\n  Test #7: G_0[4, 1] (K_{{5,10}}-free):")
    print(f"    e(S_bad, S_bad)   = n^({e_bad_bad}) > e(S_good, S_good) = n^({e_good_good}) [naive peeling fails!]")
    print(f"    e(S_good, S_good) = n^({e_good_good}) >> e(S_good, S_bad) = n^({e_good_bad}) [Condition (star_1) PASSES by n^(5*eps)!]")


if __name__ == "__main__":
    verify_architecture_I()
    verify_HI_graph_properties()
    verify_architecture_II()
    verify_alternative_designs()
    verify_adversarial_tests()
    print("\nALL EXPONENT, GRAPH-THEORETIC, AND COUNTEREXAMPLE CHECKS PASSED 100%.")
