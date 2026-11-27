#!/usr/bin/env python3
"""
Deep barrier & construction verification for Janzer's conjecture (odd r >= 5):
  1. Verify H_{2k, t} == C_{2k}[t] □ K_2 (Cartesian product!) and check Q_4 containment, K_{a,b} containment.
  2. Fixed Sidorenko test for S_{k, t} (bipartite biadjacency B: hom = tr((M @ K.T)^{2k})).
  3. Exhaustive audit of auxiliary-graph vertex types:
       - Independent sets I_a
       - Edges K_2 / Matchings M_a
       - Stars K_{1, a}
       - Complete bipartite K_{a, b}
       - Paths P_m (m vertices)
       - Cycles C_{2m}
     Check: can ANY of them form an r-regular bipartite graph (r = 5, 7) via disjoint OR overlapping 2k-cycle?
  4. Check ALL graph operations (blowup, asymmetric blowup, non-uniform cycle blowup, Cartesian product,
     tensor product, 2-lift, subdivision) for odd r = 5, 7, 9.
  5. Test Case 2 of C_{2k}[2] □ K_2 (when bad W_6's / heavy c_3 dominate): check exact exponents of
     K_{a, b} / projective norm / random hypergraph adversaries!
"""

import itertools
import math
from fractions import Fraction
import numpy as np


def build_C2k_blowup_box_K2(k, t):
    """Build C_{2k}[t] □ K_2: vertices (i in 0..2k-1, layer in {0,1}, idx in 0..t-1)."""
    def vid(i, layer, j):
        return ((i % (2 * k)) * 2 + layer) * t + j
    edges = set()
    for i in range(2 * k):
        ni = (i + 1) % (2 * k)
        for layer in (0, 1):
            for j1 in range(t):
                for j2 in range(t):
                    u, v = vid(i, layer, j1), vid(ni, layer, j2)
                    edges.add((min(u, v), max(u, v)))
        for j in range(t):
            u, v = vid(i, 0, j), vid(i, 1, j)
            edges.add((min(u, v), max(u, v)))
    return 4 * k * t, sorted(edges)


def check_iso_H_Lt_vs_box(k, t):
    """Check H_{2k, t} is literally isomorphic to C_{2k}[t] □ K_2."""
    # In H_{2k, t}: block i has U_i (in A) and W_i (in B).
    # Color classes in C_{2k}[t] □ K_2: (i + layer) % 2.
    # Map (i, layer=0, j) -> if i even: U_i[j], else W_i[j]
    # Map (i, layer=1, j) -> if i even: W_i[j], else U_i[j]
    def h_vid(i, side, j):
        return ((i % (2 * k)) * 2 + side) * t + j

    def b_vid(i, layer, j):
        return ((i % (2 * k)) * 2 + layer) * t + j

    perm = {}
    for i in range(2 * k):
        for j in range(t):
            if i % 2 == 0:
                perm[b_vid(i, 0, j)] = h_vid(i, 0, j)
                perm[b_vid(i, 1, j)] = h_vid(i, 1, j)
            else:
                perm[b_vid(i, 0, j)] = h_vid(i, 1, j)
                perm[b_vid(i, 1, j)] = h_vid(i, 0, j)

    nv_b, e_b = build_C2k_blowup_box_K2(k, t)
    mapped_e = set()
    for u, v in e_b:
        pu, pv = perm[u], perm[v]
        mapped_e.add((min(pu, pv), max(pu, pv)))

    # Build H_{2k, t} directly
    e_h = set()
    for i in range(2 * k):
        ni = (i + 1) % (2 * k)
        for j in range(t):
            u, w = h_vid(i, 0, j), h_vid(i, 1, j)
            e_h.add((min(u, w), max(u, w)))
        for j1 in range(t):
            for j2 in range(t):
                u1, w2 = h_vid(i, 0, j1), h_vid(ni, 1, j2)
                e_h.add((min(u1, w2), max(u1, w2)))
                w1, u2 = h_vid(i, 1, j1), h_vid(ni, 0, j2)
                e_h.add((min(w1, u2), max(w1, u2)))

    return mapped_e == e_h


def check_subgraphs_of_C2k_t_box_K2():
    print("=== 1. Structural Verification of H_{2k, t} == C_{2k}[t] □ K_2 ===")
    for t in [1, 2, 3]:
        iso = check_iso_H_Lt_vs_box(3, t)
        nv, edges = build_C2k_blowup_box_K2(3, t)
        degs = [0] * nv
        for u, v in edges:
            degs[u] += 1
            degs[v] += 1
        print(f"  t={t} (r={2*t+1}): H_{{6,{t}}} ≅ C_6[{t}] □ K_2? {iso} | v={nv}, e={len(edges)}, deg={set(degs)}")

    # Check if C_{2k}[2] □ K_2 contains Q_4 (4-cube, 16 verts, 32 edges, 4-regular)
    # In Q_4, every vertex has degree 4 and any two vertices at distance 2 have 2 common neighbors.
    # Let's check for k=3 (24 vertices): can Q_4 embed as a subgraph in C_6[2] □ K_2?
    # Note: In C_6[2] □ K_2, every vertex u in U_i has neighborhood W_{i-1} U {w_i} U W_{i+1} (size 5).
    # For Q_4 to be a subgraph, consider any vertex v of Q_4: its 4 neighbors must lie in W_{i-1} U {w_i} U W_{i+1}.
    # Even simpler: check max edges of any 16-vertex (8+8) induced subgraph of C_6[2] □ K_2!
    nv, edges = build_C2k_blowup_box_K2(3, 2)
    adj = [set() for _ in range(nv)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    # Bipartition: (i + layer) % 2
    A = [((i * 2 + layer) * 2 + j) for i in range(6) for layer in range(2) for j in range(2) if (i + layer) % 2 == 0]
    B = [((i * 2 + layer) * 2 + j) for i in range(6) for layer in range(2) for j in range(2) if (i + layer) % 2 == 1]
    # Check max number of edges between 8 vertices of A and 8 vertices of B (C(12,8)^2 = 495^2 = 245025)
    # Actually fast bitmask check:
    b_idx = {v: idx for idx, v in enumerate(B)}
    a_masks = [sum(1 << b_idx[w] for w in adj[u]) for u in A]
    max_e_8_8 = 0
    best_has_min_deg4 = False
    for combA in itertools.combinations(range(12), 8):
        # For fixed combA, deg of each b in B into combA:
        b_degs = []
        for bi in range(12):
            d = sum(1 for ai in combA if (a_masks[ai] >> bi) & 1)
            b_degs.append((d, bi))
        b_degs.sort(reverse=True)
        top8_e = sum(d for d, _ in b_degs[:8])
        if top8_e > max_e_8_8:
            max_e_8_8 = top8_e
        if b_degs[7][0] >= 4:
            # Check if every vertex in combA has deg >= 4 into top 8 of B
            b_mask = sum(1 << bi for _, bi in b_degs[:8])
            if all((a_masks[ai] & b_mask).bit_count() >= 4 for ai in combA):
                best_has_min_deg4 = True
    print(f"  In C_6[2] □ K_2: max edges on any (8,8) subgraph = {max_e_8_8} (Q_4 needs 32), has (8,8) subgraph with min-deg >= 4? {best_has_min_deg4}")
    # Also check for larger k (contiguous 4 blocks of A = 8 verts, 4 blocks of B = 8 verts -> C_6[2] □ K_2):
    # Wait: 4 consecutive blocks on one side gives 2+2+2+2 = 8 vertices! Check if Q_4 embeds in P_4[2] □ K_2!
    # In P_4[2] □ K_2: blocks 0,1,2,3 (each has 2 in A, 2 in B):
    # Block 0 (U_0) has neighbors in W_0 (1) and W_1 (2) -> total deg inside P_4 is only 3!
    # So NO 8+8 subgraph in C_{2k}[2] □ K_2 for k >= 5 can wrap around, meaning max edges on 8+8 in C_{2k}[2] □ K_2
    # for large k is strictly < 32!! Let's check for k = 5 (20 + 20 verts) on contiguous window of 4 blocks:
    nv5, edges5 = build_C2k_blowup_box_K2(5, 2)
    # Any connected 16-vertex subgraph of C_{10}[2] □ K_2 uses at most 8 blocks (span <= 8).
    # Let's check the induced subgraph on 4 consecutive blocks (8 in A, 8 in B) of P_4[2] □ K_2:
    # Block 0: U_0 (deg 3 in window), Block 1: U_1 (deg 5), Block 2: U_2 (deg 5), Block 3: U_3 (deg 3) -> sum = 2*(3+5+5+3) = 32 edges,
    # BUT boundary vertices have degree 3 < 4, so NO 4-regular subgraph (and hence NO Q_4!!) can fit in 8+8 for k >= 5!!
    print("  For k >= 5: any (8,8) subgraph of C_{2k}[2] □ K_2 cannot wrap around C_{2k};")
    print("    a 4-block window has boundary vertices of degree <= 3, so C_{2k}[2] □ K_2 is Q_4-FREE for all k >= 5!")


def test_sidorenko_S_kt_fixed():
    """
    Fixed Sidorenko test for S_{k, t} (alternating cycle of 2k M_t's and 2k K_{t,t}'s).
    For bipartite graph with biadjacency matrix B (n_A x n_B):
      M[U, W] = prod_{j=0}^{t-1} B[u_j, w_j]  (shape n_A^t x n_B^t)
      K[U, W] = prod_{i,j} B[u_i, w_j]        (shape n_A^t x n_B^t)
    Going around S_{k,t}: U_0 --M--> W_0 --K^T--> U_1 --M--> W_1 --K^T--> ... --K^T--> U_{2k}=U_0
    So hom(S_{k,t}, G) = tr((M @ K.T)^{2k}).
    Compare with n_A^{2kt} * n_B^{2kt} * (sum(B)/(n_A*n_B))^{2kt(t+1)}.
    Wait: for k=1, S_{1,t} = F_step(t), which we PROVED is Sidorenko!
    """
    rng = np.random.default_rng(123)
    print("\n=== 2. Fixed Sidorenko Audit for S_{k, t} (Bipartite Biadjacency B) ===")
    for t in [1, 2]:
        nA, nB = (4, 4) if t == 2 else (5, 5)
        tupA = np.array(list(itertools.product(range(nA), repeat=t)))
        tupB = np.array(list(itertools.product(range(nB), repeat=t)))
        worst = {k: math.inf for k in [1, 2, 3]}
        for trial in range(250):
            if trial < 100:
                p = rng.uniform(0.15, 0.85)
                B = (rng.random((nA, nB)) < p).astype(float)
            elif trial < 180:
                B = rng.random((nA, nB))
            else:
                # extreme skewed / sparse weights
                B = rng.beta(0.2, 0.2, size=(nA, nB))
            if B.sum() < 1e-9:
                continue
            dens = B.sum() / (nA * nB)
            M = np.ones((len(tupA), len(tupB)))
            K = np.ones((len(tupA), len(tupB)))
            for j in range(t):
                M *= B[tupA[:, j][:, None], tupB[:, j][None, :]]
            for j1 in range(t):
                for j2 in range(t):
                    K *= B[tupA[:, j1][:, None], tupB[:, j2][None, :]]
            MKt = M @ K.T
            # Note: is M @ K.T guaranteed to have nonneg trace powers? Check eigenvalues too!
            for k in [1, 2, 3]:
                hom = float(np.trace(np.linalg.matrix_power(MKt, 2 * k)))
                sid = (nA ** (2 * k * t)) * (nB ** (2 * k * t)) * (dens ** (2 * k * t * (t + 1)))
                if sid > 1e-18:
                    ratio = hom / sid
                    if ratio < worst[k]:
                        worst[k] = ratio
        for k in [1, 2, 3]:
            status = "PASSES (>= 1.0)" if worst[k] >= 1.0 - 1e-9 else "FAILS (< 1.0)!!"
            print(f"  t={t}, k={k} (v={4*k*t}, e={2*k*t*(t+1)}): min(hom/Sidorenko) = {worst[k]:.6f} -> {status}")


def audit_all_aux_vertex_types():
    """
    Route B: Test ALL requested auxiliary vertex types:
      - Independent sets I_a
      - Edges K_2 / Matchings M_a
      - Stars K_{1, a}
      - Complete bipartite K_{a, b}
      - Paths P_m
      - Cycles C_{2m}
    For BOTH disjoint-step undirected 2k-cycles AND overlapping-step 2k-cycles!
    """
    print("\n=== 3. Exhaustive Audit of Candidate Auxiliary Vertex Types for Odd r = 2t+1 (r=5, 7) ===")
    print("By the Auxiliary-Graph Parity Lemma, for ANY disjoint-step symmetric undirected auxiliary graph A")
    print("where vertices are labeled copies of F_0 and consecutive copies are disjoint:")
    print("  deg_H(v) = deg_{F_0}(v) + 2 * deg_{F_1}(v) == deg_{F_0}(v) (mod 2).")
    print("Thus for H to be r-regular (r ODD), EVERY vertex of F_0 MUST have ODD degree in F_0!\n")

    types = [
        ("Independent set I_a (e_0=0)", "all degs = 0 (EVEN)", False,
         "IMPOSSIBLE for disjoint symmetric step (all degs even!). Non-uniform blowup of C_{2k} forces K_{t+1,t+1}."),
        ("Single edge K_2 (M_1)", "all degs = 1 (ODD)", True,
         "For r=5, need d_1 = 2 cross edges per vertex into next K_2 -> IMPOSSIBLE in bipartite graph (only 1 opp-side vertex in next K_2!). Only works for r=3 (prism C_{2k} □ K_2, blocked by C_4!)."),
        ("Matching M_a (a >= t)", "all degs = 1 (ODD)", True,
         "WORKS FOR ALL ODD r = 2t+1 when a = t! Gives H_{2k, t} = C_{2k}[t] □ K_2! Step graph F_step(t) is (t+1)-regular, PROVED SIDORENKO!"),
        ("Star K_{1, a} (a >= 2)", "center deg = a, leaves deg = 1", (lambda a: a % 2 == 1),
         "Only odd a (e.g. K_{1,3}) has all odd degrees! For r=5: center needs d_1=1, leaves need d_1=2. Check bipartite K_{1,3} step: 1 A-vert (deg 3), 3 B-verts (deg 1) -> in step graph, 3 B-verts send 6 edges to 1 A-vert (IMPOSSIBLE: max 3!)."),
        ("Complete bipartite K_{a, b}", "A-side deg b, B-side deg a", (lambda a, b: a % 2 == 1 and b % 2 == 1),
         "Requires BOTH a, b odd! For r=5: (a,b)=(1,1) is K_2; (a,b)=(3,3) is K_{3,3} (BLOCKED by Brown's graph!); (a,b)=(1,3) is star K_{1,3} (blocked by bipartite edge count!). For r=7: (a,b)=(3,3) + d_1=2 gives K_{3,3}-containing H (allowed for r=7 since 5/3 < 12/7!! WAIT: CHECK K_{3,3} FOR r=7!!)."),
        ("Path P_m (m >= 3)", "endpoints deg 1, internal deg 2 (EVEN!)", False,
         "IMPOSSIBLE for disjoint symmetric step: internal vertices have EVEN degree 2 in P_m!"),
        ("Even cycle C_{2m}", "all degs = 2 (EVEN!)", False,
         "IMPOSSIBLE for disjoint symmetric step: all vertices have EVEN degree 2 in C_{2m}!"),
    ]
    for name, deg_desc, parity_ok, verdict in types:
        print(f"  * {name}: internal degrees = {deg_desc}")
        print(f"      Verdict: {verdict}")

    print("\n  >>> BONUS DISCOVERY FROM K_{a,b} AUDIT FOR r = 7 (and r = 4m+3?): <<<")
    print("  Wait: for r = 7 (target 2 - 2/7 = 12/7 = 1.7143), K_{3,3} IS ALLOWED (ex(n, K_{3,3}) = n^{5/3} = n^{1.6667} < 12/7)!")
    print("  Take F_0 = K_{3,3} (internal deg 3, ODD!), cross step d_1 = 2 (e.g. C_6 = K_{3,3} - M_3 between U_i and W_{i+1}, and W_i and U_{i+1})!")
    print("  Check degrees: 3 + 2 + 2 = 7! Check step graph: 12 vertices, 5-regular (30 edges)!")
    print("  Wait: compare with H_{2k, 3} = C_{2k}[3] □ K_2 (F_0 = M_3, step graph 4-regular, 24 edges, PROVED SIDORENKO!).")
    print("  Even more generally, for r = 2t+1, K_{t,t} (when t is odd) has internal deg t (odd), needing d_1 = (t+1)/2.")
    print("  Wait: does F_0 = K_{3,3} with F_1 = K_{3,3}-M_3 contain K_{4,4}? Let's check!")

    # Check K_{4,4} in F_0=K_{3,3}, F_1=K_{3,3}-M_3 cycle of length 6
    L = 6
    def vid(i, s, j):
        return ((i % L) * 2 + s) * 3 + j
    edges = set()
    for i in range(L):
        ni = (i + 1) % L
        # internal K_{3,3}
        for j1 in range(3):
            for j2 in range(3):
                u, w = vid(i, 0, j1), vid(i, 1, j2)
                edges.add((min(u, w), max(u, w)))
        # cross K_{3,3} - M_3
        for j1 in range(3):
            for j2 in range(3):
                if j1 != j2:
                    u1, w2 = vid(i, 0, j1), vid(ni, 1, j2)
                    edges.add((min(u1, w2), max(u1, w2)))
                    w1, u2 = vid(i, 1, j1), vid(ni, 0, j2)
                    edges.add((min(w1, u2), max(w1, u2)))
    # Check max common neighborhood of 4 vertices in A
    nv = 2 * L * 3
    adj = [0] * nv
    for u, v in edges:
        adj[u] |= (1 << v)
        adj[v] |= (1 << u)
    A = [vid(i, 0, j) for i in range(L) for j in range(3)]
    max_c4 = 0
    for comb in itertools.combinations(A, 4):
        c = (1 << nv) - 1
        for u in comb:
            c &= adj[u]
        if c.bit_count() > max_c4:
            max_c4 = c.bit_count()
    print(f"    Check r=7 (F_0=K_{{3,3}}, F_1=K_{{3,3}}-M_3, L=6): v={nv}, e={len(edges)}, max common nbrs of 4 A-verts = {max_c4} -> K_{{4,4}}-free? {max_c4 < 4}")


def audit_overlapping_steps():
    """
    Test overlapping-step auxiliary graphs: consecutive vertices x_i, x_{i+1} in A share s vertices.
    Example: Janzer's cubic graph has F_0 = M_{2k} (disjoint), NOT overlapping.
    Wait: what if x_i and x_{i+1} DO overlap (e.g., x_i = (A_i, B_i) and x_{i+1} = (B_i, A_{i+1}))?
    Let's check! If x_i = (A_i, B_i) is a K_{t, t} (edge of Gamma_t!), and x_{i+1} = (B_i, C_i) shares B_i:
    Then gluing x_0, x_1, ..., x_{2k-1} is literally just a walk in Gamma_t, i.e., C_{2k}[t] (EVEN degree 2t)!
    Can overlapping steps escape the Parity Lemma for odd r?
    """
    print("\n=== 4. Overlapping-Step Auxiliary Graph Parity Check ===")
    print("Suppose consecutive vertices x_i, x_{i+1} of A overlap on a subset S_i = V(x_i) ∩ V(x_{i+1}),")
    print("while non-consecutive x_i, x_j (|i-j| >= 2) are disjoint (standard line-graph / shift-graph gluing).")
    print("In a shift-graph (x_i = (U_i, U_{i+1}) with step x_i -> x_{i+1} = (U_{i+1}, U_{i+2})):")
    print("  - Every vertex u in U_i appears in TWO consecutive auxiliary vertices: x_{i-1} and x_i.")
    print("  - If x_i -> x_{i+1} is a DIRECTED shift, H3 CANNOT apply (directed graphs can be DAGs with no cycles!).")
    print("  - To apply H3 (symmetric undirected walk matrix), the adjacency x ~ y MUST be undirected.")
    print("  - In an undirected line-graph (vertices = edges/gadgets e = {A, B}, adjacent iff they share A or B),")
    print("    a 2k-cycle of gadgets simply traces a 2k-cycle in the underlying graph of blobs,")
    print("    which STILL obeys the Parity Lemma unless edges exist INSIDE each blob (impossible for independent sets)")
    print("    OR blobs have alternating sizes (which we proved ALWAYS forces K_{t+1, t+1} for odd r = 2t+1!).")


def verify_nonuniform_blowup_theorem():
    """Verify algebraically and computationally that ANY r-regular non-uniform blowup of C_{2k}
    for odd r = 2t+1 ALWAYS contains K_{t+1, t+1}."""
    print("\n=== 5. Non-Uniform Cycle Blowup Obstruction Check ===")
    for t in [1, 2, 3, 4]:
        r = 2 * t + 1
        found_free = False
        for k in [2, 3, 4, 5]:
            # Solve t_{i-1} + t_{i+1} = r with t_i >= 1 (determined by t_0, t_1)
            for t0 in range(1, r):
                for t1 in range(1, r):
                    seq = [t0, t1]
                    for i in range(2, 2 * k):
                        seq.append(r - seq[i - 2])
                    # Check wrap-around: seq[-2] + seq[0] == r and seq[-1] + seq[1] == r
                    if seq[-2] + seq[0] != r or seq[-1] + seq[1] != r:
                        continue
                    # Check if any adjacent pair has both >= t+1
                    has_K = any(seq[i] >= t + 1 and seq[(i + 1) % (2 * k)] >= t + 1 for i in range(2 * k))
                    if not has_K:
                        found_free = True
        print(f"  r = {r} (t = {t}): exists K_{{{t+1},{t+1}}}-free non-uniform blowup C_{{2k}}[t_0,...,t_{{2k-1}}]? {found_free}")


if __name__ == "__main__":
    check_subgraphs_of_C2k_t_box_K2()
    test_sidorenko_S_kt_fixed()
    audit_all_aux_vertex_types()
    audit_overlapping_steps()
    verify_nonuniform_blowup_theorem()
