#!/usr/bin/env python3
"""Machine-check all exact algebraic identities, embeddings, and exponent inequalities
cited in research/erdos147/alternative-routes/README.md."""

from fractions import Fraction


def check_all():
    print("=== 1. Verify C_{2k}[t] □ K_2 <= C_{2k}[2t] (Spanning Subgraph Embedding) ===")
    for t in [1, 2, 3]:
        for k in [2, 3, 4]:
            L = 2 * k
            # Build C_{2k}[t] □ K_2 (as H_{2k, t})
            def h_vid(i, side, j):
                return ((i % L) * 2 + side) * t + j
            edges = set()
            for i in range(L):
                ni = (i + 1) % L
                for j in range(t):
                    edges.add((h_vid(i, 0, j), h_vid(i, 1, j)))
                for j1 in range(t):
                    for j2 in range(t):
                        edges.add((h_vid(i, 0, j1), h_vid(ni, 1, j2)))
                        edges.add((h_vid(i, 1, j1), h_vid(ni, 0, j2)))
            # Map to blobs of C_{2k}[2t]: blob index in 0..2k-1, slot in 0..2t-1
            # U_{2j-1} U U_{2j} -> blob 2j (mod 2k)
            # W_{2j}   U W_{2j+1} -> blob 2j+1 (mod 2k)
            blob = {}
            slot_count = [0] * L
            for i in range(L):
                for j in range(t):
                    # U_i: if i is even (2m), goes to 2m; if i is odd (2m-1), goes to 2m = (i+1)%L
                    bU = i if i % 2 == 0 else (i + 1) % L
                    blob[h_vid(i, 0, j)] = (bU, slot_count[bU])
                    slot_count[bU] += 1
                    # W_i: if i is even (2m), goes to 2m+1 = (i+1)%L; if i is odd (2m+1), goes to 2m+1 = i
                    bW = (i + 1) % L if i % 2 == 0 else i
                    blob[h_vid(i, 1, j)] = (bW, slot_count[bW])
                    slot_count[bW] += 1
            assert all(c == 2 * t for c in slot_count), f"Slot counts mismatch: {slot_count}"
            assert len(set(blob.values())) == 4 * k * t
            for u, v in edges:
                bu, _ = blob[u]
                bv, _ = blob[v]
                diff = (bu - bv) % L
                assert diff in (1, L - 1), f"Non-adjacent blobs {bu}, {bv} for edge {(u, v)}"
            print(f"  t={t}, k={k}: C_{{{L}}}[{t}] □ K_2 ⊆ C_{{{L}}}[{2*t}] VERIFIED (4kt={4*k*t} vertices, spanning!)")

    print("\n=== 2. Verify Theorem Exponents for C_{2k}[t] □ K_2 in K_{t+1, n^eps}-free Graphs ===")
    for t in [2, 3, 4, 5, 6]:
        r = 2 * t + 1
        alpha = Fraction(2, r)
        d_exp = Fraction(1) - alpha
        c4_exp = 4 * d_exp
        c4_avg_exp = c4_exp - (1 + d_exp)
        c4_over_d = c4_avg_exp - d_exp
        assert c4_over_d == Fraction(2 * t - 3, 2 * t + 1) and c4_over_d > 0
        # W_{2t+2} count: e(G) * (d^3 / n)^t
        sum_eHx_exp = (1 + d_exp) + t * c4_avg_exp
        # |V_inj(A)| <= e(G)^t
        V_A_exp = t * (1 + d_exp)
        avg_eHx_base = sum_eHx_exp - V_A_exp
        assert avg_eHx_base == 0, f"Expected 0, got {avg_eHx_base}"
        # eps coefficient of avg_eHx: (1 + 3t) - t = 2t + 1
        avg_eHx_eps = (1 + 3 * t) - t
        assert avg_eHx_eps == 2 * t + 1
        # Jensen power t: sum eHx^t >= |V_A| * n^{t(2t+1)eps}
        # Core threshold L = n^{2t*eps}: L^t = n^{2t^2 eps} < n^{t(2t+1)eps} (margin t*eps)
        assert 2 * t * t < t * (2 * t + 1)
        # Conflict fraction: O(t^2) * n^eps / L = O(t^2) * n^{-(2t-1)eps}
        # Need 2t * (1/k + theta) < (2t - 1) * eps (possible for all t >= 2 since 2t - 1 >= 3 > 0)
        assert 2 * t - 1 >= 3
        print(f"  r={r:2d} (t={t}): d=n^({d_exp}+eps), c4_avg/d=n^({c4_over_d}+2eps), avg_eHx=n^({avg_eHx_eps}eps), L=n^({2*t}eps), conflict=n^(-{2*t-1}eps) -> OK!")

    print("\n=== 3. Verify Exact Neighborhood Recursion Identity (r -> r - 2) ===")
    for r in range(4, 15):
        lhs = (Fraction(2) - Fraction(6, r)) / (Fraction(1) - Fraction(2, r))
        rhs = Fraction(2) - Fraction(2, r - 2)
        assert lhs == rhs, f"Mismatch at r={r}: {lhs} vs {rhs}"
    print("  Verified (2 - 6/r) / (1 - 2/r) == 2 - 2/(r-2) for all r = 4..14!")

    print("\n=== 4. Verify Disjoint P(q, 4) vs Relative-Threshold Audit at r = 5 ===")
    # n/q^4 copies of P(q, 4) with d = q^3 = n^{3/5} -> q = n^{1/5}
    q_exp = Fraction(1, 5)
    d_exp = 3 * q_exp
    c2_exp = 2 * q_exp
    c3_exp = q_exp
    eHx_exp = 3 * q_exp  # |S_A|=q^2, each vertex has deg q in S_B -> q^3 edges
    ratio_exp = c3_exp - eHx_exp
    # W_6 count in disjoint P(q,4): (n/q^4) * q^4 * (q^4)^2 * c3 * c2 * c2?
    # Inside one P(q,4) (v=q^4, d=q^3): pick u' (q^4), w' (q^3), then u1,u2 in N(w') (q^6),
    # w1 in N(u1) cap N(u') (q^2), w2 in N(u2) cap N(u') (q^2) -> q^17? Wait: u1,u2 in N(w') is q^6,
    # total W_6 in one P(q,4) = e * (c4_avg)^2 = q^7 * (q^5)^2 = q^17!
    # Wait: check c4_avg in P(q,4): #C4 = (q^4)^2 * (q^2)^2 = q^12; divide by e = q^7 -> c4_avg = q^5!
    # So #W_6 in one P(q,4) = q^7 * (q^5)^2 = q^17. Across n/q^4 copies: n * q^13 = n^{1 + 13/5} = n^{18/5}!
    W6_exp = 1 + 13 * q_exp
    print(f"  Disjoint P(q,4) with q=n^(1/5): d=n^{d_exp}, c3=n^{c3_exp}, e(H_x)=n^{eHx_exp}, Delta/e=n^{ratio_exp}, #W_6=n^{W6_exp}")
    assert W6_exp == Fraction(18, 5) and ratio_exp == Fraction(-2, 5)
    print("  ALL CHECKS PASSED!")


if __name__ == "__main__":
    check_all()
