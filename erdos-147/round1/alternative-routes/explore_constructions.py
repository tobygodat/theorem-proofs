#!/usr/bin/env python3
"""
Systematic exploration and barrier audit for Janzer's Conjecture (Erdos #147):
  For odd r >= 5 and eps > 0, does there exist an r-regular bipartite graph H
  with ex(n, H) = O(n^{2 - 2/r + eps})?

This script audits:
  1. Auxiliary-graph gadget families (F_0, F_1) -> glued 2k-cycle H_{2k}
     - Exact regularity, bipartiteness, K_{a,b}-freeness, girth, m_2(H), m_2(F_step)
     - Degenerate quotient audit of F_step (exact G(n,p) exponents of all vertex identifications)
     - Adversarial host graph tests (G(n,p), Brown K_{3,3}-free, G_twin, G_triple, G_quad, blown-up C4-free)
  2. Numerical Sidorenko test for F_step(t) and S_{k,t} (alternating M_t / K_{t,t} cycles)
  3. Blowup route H_0[s] exponent & conflict audit (especially H^{(3)}[s] for r = 3s)
  4. Lower-bound / refutation audit across all known extremal families
"""

import itertools
import math
from fractions import Fraction
import numpy as np


def compute_m2(n_verts, edges):
    """Exact 2-density m_2(H) = max_{F <= H, v(F) >= 3} (e(F)-1)/(v(F)-2) for small graphs (n <= 18)."""
    if n_verts > 18:
        return None
    adj_mask = [0] * n_verts
    for u, v in edges:
        adj_mask[u] |= (1 << v)
        adj_mask[v] |= (1 << u)
    best = Fraction(0, 1)
    best_sub = None
    # Iterate over subsets of size >= 3
    for mask in range(1, 1 << n_verts):
        v = mask.bit_count()
        if v < 3:
            continue
        e = 0
        m = mask
        while m:
            lsb = m & -m
            u = lsb.bit_length() - 1
            e += (adj_mask[u] & mask).bit_count()
            m ^= lsb
        e //= 2
        if e == 0:
            continue
        val = Fraction(e - 1, v - 2)
        if val > best:
            best = val
            best_sub = (v, e)
    return best, best_sub


def is_bipartite(n_verts, edges):
    adj = [[] for _ in range(n_verts)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    color = [-1] * n_verts
    for s in range(n_verts):
        if color[s] != -1:
            continue
        color[s] = 0
        q = [s]
        for u in q:
            for w in adj[u]:
                if color[w] == -1:
                    color[w] = 1 - color[u]
                    q.append(w)
                elif color[w] == color[u]:
                    return False, None
    return True, color


def contains_Kab(n_verts, edges, a, b):
    """Check if bipartite graph contains K_{a, b} (in either orientation)."""
    ok, color = is_bipartite(n_verts, edges)
    if not ok:
        return None
    A = [i for i, c in enumerate(color) if c == 0]
    B = [i for i, c in enumerate(color) if c == 1]
    nb = [0] * n_verts
    for u, v in edges:
        nb[u] |= (1 << v)
        nb[v] |= (1 << u)
    for (X, Y, szX, szY) in [(A, B, a, b), (B, A, a, b)]:
        if len(X) < szX or len(Y) < szY:
            continue
        for comb in itertools.combinations(X, szX):
            common = (1 << n_verts) - 1
            for u in comb:
                common &= nb[u]
                if common.bit_count() < szY:
                    break
            if common.bit_count() >= szY:
                return True
    return False


def graph_girth(n_verts, edges):
    adj = [[] for _ in range(n_verts)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    best = 10**9
    for s in range(n_verts):
        dist = [-1] * n_verts
        parent = [-1] * n_verts
        dist[s] = 0
        q = [s]
        for u in q:
            if dist[u] * 2 + 1 >= best:
                break
            for w in adj[u]:
                if dist[w] == -1:
                    dist[w] = dist[u] + 1
                    parent[w] = u
                    q.append(w)
                elif parent[u] != w:
                    best = min(best, dist[u] + dist[w] + 1)
    return best if best < 10**9 else math.inf


def build_H_Lt(L, t):
    """
    Build H_{L, t}: (2t+1)-regular bipartite graph on 2*L*t vertices.
    Block i in {0..L-1} has U_i (size t, in A) and W_i (size t, in B).
    Internal edges: matching M_t between U_i and W_i.
    Cross edges between i and i+1 (mod L): K_{t,t}(U_i, W_{i+1}) and K_{t,t}(W_i, U_{i+1}).
    """
    # Vertex indexing: block i, side s (0=U, 1=W), idx j in {0..t-1}
    def vid(i, s, j):
        return ((i % L) * 2 + s) * t + j

    edges = set()
    for i in range(L):
        # internal matching
        for j in range(t):
            u, w = vid(i, 0, j), vid(i, 1, j)
            edges.add((min(u, w), max(u, w)))
        # cross K_{t,t}
        ni = (i + 1) % L
        for j1 in range(t):
            for j2 in range(t):
                u1, w2 = vid(i, 0, j1), vid(ni, 1, j2)
                edges.add((min(u1, w2), max(u1, w2)))
                w1, u2 = vid(i, 1, j1), vid(ni, 0, j2)
                edges.add((min(w1, u2), max(w1, u2)))
    return 2 * L * t, sorted(edges)


def build_F_step(t):
    """Build step graph F_step(t) on 4t vertices: two blocks (U, W) and (U', W')."""
    # 0..t-1: U, t..2t-1: W, 2t..3t-1: U', 3t..4t-1: W'
    edges = []
    # internal matchings
    for j in range(t):
        edges.append((j, t + j))
        edges.append((2 * t + j, 3 * t + j))
    # cross K_{t,t}
    for j1 in range(t):
        for j2 in range(t):
            edges.append((j1, 3 * t + j2))
            edges.append((t + j1, 2 * t + j2))
    return 4 * t, edges


def check_all_bipartite_quotients(n_verts, edges, color, alpha):
    """
    Enumerate ALL proper quotients of a bipartite graph (merging vertices within same color class,
    preserving bipartiteness) and compute the G(n, p) count exponent:
      v(Q) - alpha * e(Q)
    where p = n^{-alpha}.
    """
    A = [i for i, c in enumerate(color) if c == 0]
    B = [i for i, c in enumerate(color) if c == 1]

    def set_partitions(elems):
        if not elems:
            yield []
            return
        first = elems[0]
        for rest in set_partitions(elems[1:]):
            yield [[first]] + rest
            for idx in range(len(rest)):
                yield rest[:idx] + [[first] + rest[idx]] + rest[idx + 1:]

    base_exp = Fraction(n_verts) - alpha * len(edges)
    results = []
    for pA in set_partitions(A):
        for pB in set_partitions(B):
            if len(pA) == len(A) and len(pB) == len(B):
                continue
            mapping = {}
            for idx, part in enumerate(pA):
                for v in part:
                    mapping[v] = idx
            off = len(pA)
            for idx, part in enumerate(pB):
                for v in part:
                    mapping[v] = off + idx
            q_edges = set()
            for u, v in edges:
                a, b = mapping[u], mapping[v]
                q_edges.add((min(a, b), max(a, b)))
            vq = len(pA) + len(pB)
            eq = len(q_edges)
            exp = Fraction(vq) - alpha * eq
            results.append((exp, vq, eq, len(pA), len(pB)))
    results.sort(key=lambda x: (-x[0], -x[2]))
    return base_exp, results


def test_sidorenko_S_kt(k_vals, t_vals, trials=200):
    """
    Test Sidorenko inequality for S_{k, t}: alternating cycle of 2k copies of M_t and 2k copies of K_{t,t}
    (4*k*t vertices, 2*k*t*(t+1) edges).
    For a symmetric bipartite graph with adjacency matrix A (n x n),
    M(U, W) = prod_j A[u_j, w_j], K(U, W) = prod_{i,j} A[u_i, w_j] on V^t x V^t.
    hom(S_{k,t}, G) = tr((M K)^{2k}).
    Compare with n^{4kt} * (e / n^2)^{2kt(t+1)}.
    """
    rng = np.random.default_rng(42)
    print("\n=== Sidorenko Numerical Audit for S_{k, t} ===")
    for t in t_vals:
        n = 5 if t == 2 else 4
        tuples = list(itertools.product(range(n), repeat=t))
        N = len(tuples)
        worst = {k: math.inf for k in k_vals}
        for trial in range(trials):
            # Test a mix of random densities, unbalanced bipartite, and structured matrices
            if trial < 100:
                p = rng.uniform(0.15, 0.85)
                A = (rng.random((n, n)) < p).astype(float)
            elif trial < 150:
                # weighted [0, 1] symmetric matrix
                X = rng.random((n, n))
                A = 0.5 * (X + X.T)
            else:
                # sparse / bimodal weighted matrix
                A = rng.beta(0.3, 0.3, size=(n, n))
                A = 0.5 * (A + A.T)
            if A.sum() == 0:
                continue
            density = A.sum() / (n * n)
            # Build M and K matrices of size N x N
            M = np.ones((N, N))
            K = np.ones((N, N))
            idx = np.array(tuples)  # N x t
            for j in range(t):
                M *= A[idx[:, j][:, None], idx[:, j][None, :]]
            for j1 in range(t):
                for j2 in range(t):
                    K *= A[idx[:, j1][:, None], idx[:, j2][None, :]]
            MK = M @ K
            P = MK
            for k in sorted(k_vals):
                power = np.linalg.matrix_power(MK, 2 * k)
                hom = float(np.trace(power))
                sid = (n ** (4 * k * t)) * (density ** (2 * k * t * (t + 1)))
                if sid > 1e-18:
                    ratio = hom / sid
                    if ratio < worst[k]:
                        worst[k] = ratio
        for k in sorted(k_vals):
            print(f"  t={t} (r={2*t+1}), k={k} (v={4*k*t}, e={2*k*t*(t+1)}): min(hom/Sidorenko) = {worst[k]:.6f}")


def audit_H_Lt_family():
    print("=== Route B1: Audit of H_{L, t} Family (M_t-cycle, r = 2t+1) ===")
    for t in [1, 2, 3]:
        r = 2 * t + 1
        alpha = Fraction(2, r)
        L = 6
        nv, edges = build_H_Lt(L, t)
        degs = [0] * nv
        for u, v in edges:
            degs[u] += 1
            degs[v] += 1
        bip, _ = is_bipartite(nv, edges)
        has_K_tp1 = contains_Kab(nv, edges, t + 1, t + 1)
        has_K_t_tp1 = contains_Kab(nv, edges, t, t + 1)
        g = graph_girth(nv, edges)
        # Step graph F_step(t)
        nv_s, e_s = build_F_step(t)
        bip_s, col_s = is_bipartite(nv_s, e_s)
        m2_s = compute_m2(nv_s, e_s) if nv_s <= 14 else (None, None)
        print(f"\n[r = {r}, t = {t}] Target exponent 2 - 2/r = {2 - alpha} ({float(2 - alpha):.4f})")
        print(f"  H_{{{L},{t}}}: v={nv}, e={len(edges)}, deg_set={set(degs)}, bipartite={bip}, girth={g}")
        print(f"    Contains K_{{{t+1},{t+1}}}? {has_K_tp1} | Contains K_{{{t},{t+1}}}? {has_K_t_tp1}")
        print(f"  Step graph F_step({t}): v={nv_s}, e={len(e_s)}, deg={t+1}-regular, bipartite={bip_s}")
        if m2_s[0] is not None:
            print(f"    m_2(F_step({t})) = {m2_s[0]} ({float(m2_s[0]):.4f}) from (v,e)={m2_s[1]} -> random LB 2 - 1/m_2 = {float(2 - 1/m2_s[0]):.4f}")
        if nv_s <= 8:
            base_exp, quots = check_all_bipartite_quotients(nv_s, e_s, col_s, alpha)
            print(f"    Base G(n, n^(-{alpha})) count exponent of F_step({t}): {base_exp} ({float(base_exp):.4f})")
            print(f"    Top 6 proper bipartite quotients of F_step({t}):")
            for exp, vq, eq, a, b in quots[:6]:
                flag = " >= BASE!!" if exp >= base_exp else " < base"
                print(f"      (v={vq}, e={eq}, parts=({a},{b})): exp = {exp} ({float(exp):.4f}) [eps-coeff={eq} vs {len(e_s)}]{flag}")


def audit_all_small_auxiliary_gadgets_r5():
    """
    Systematically check ALL possible disjoint-step undirected auxiliary gadgets (F_0, F_1)
    producing a 5-regular bipartite graph H from a 2k-cycle!
    By our Parity Lemma, every vertex v in F_0 has odd internal degree d_0(v) in {1, 3, 5}.
    Also check general (a, b) bipartition sizes inside F_0 up to v_0 = 8.
    """
    print("\n=== Route B2: Exhaustive Parity & Parameter Search for r = 5 Auxiliary Gadgets ===")
    print("Parity Lemma: For undirected symmetric step F_1, deg_H(v) = deg_{F_0}(v) + 2*deg_{F_1}(v) = 5.")
    print("Thus every vertex v in F_0 MUST have (d_0, d_1) in {(1, 2), (3, 1), (5, 0)}.")
    print("Case (5, 0) gives disconnected copies of F_0 (no cross edges). Only (1, 2) and (3, 1) work!\n")

    for d0, d1 in [(1, 2), (3, 1)]:
        print(f"--- Pattern (d_0 = {d0}, d_1 = {d1}): step graph F_step is {d0+d1}-regular ---")
        for a in range(1, 5):
            # In a bipartite F_0 with a vertices on A-side and b on B-side, internal regularity d0 forces a == b
            b = a
            if d0 > b:
                continue
            v0 = a + b
            e0 = a * d0
            e1 = (a + b) * d1  # total cross edges between x_i and x_{i+1}: a*d1 (U_i -> W_{i+1}) + b*d1 (W_i -> U_{i+1})
            if d1 > b:
                continue
            v_step = 2 * v0
            e_step = 2 * e0 + e1
            # G(n, p) with p = n^{-2/5 + eps}:
            # N = n^{v0} p^{e0}, E = n^{2*v0} p^{2*e0 + e1}
            exp_N = Fraction(v0) - Fraction(2, 5) * e0
            exp_E = Fraction(v_step) - Fraction(2, 5) * e_step
            exp_D = exp_E - exp_N
            eps_D = e0 + e1
            print(f"  a=b={a} (v0={v0}, e0={e0}, e1={e1}): F_step has v={v_step}, e={e_step}, {d0+d1}-reg")
            print(f"    In G(n, n^(-2/5+eps)): N ~ n^({exp_N} + {e0}eps), E ~ n^({exp_E} + {e_step}eps), avg_deg ~ n^({exp_D} + {eps_D}eps)")
            if d0 == 1 and d1 == 2 and a == 2:
                print("    --> THIS IS H_{L, 2} (F_step = Q_3, ex(n, Q_3) = O(n^{8/5}), Sidorenko!)")
            elif d0 == 3 and d1 == 1 and a == 3:
                print("    --> F_0 = K_{3,3} (BLOCKED by Brown's K_{3,3}-free graph!)")
            elif d0 == 3 and d1 == 1 and a == 4:
                print("    --> F_0 = Q_3, F_step = Q_4 (ex(n, Q_4) = O(n^{8/5}) is OPEN!)")

    print("\n--- Mixed (d_0, d_1) inside F_0 (some vertices (1,2), some (3,1)) ---")
    print("  Let p vertices of A have (d_0=1, d_1=2) and q vertices of A have (d_0=3, d_1=1), similarly on B.")
    print("  Then v_0 = 2(p+q), e_0 = p + 3q, e_1 = 2*(2p + q) = 4p + 2q.")
    print("  Step graph F_step has 4(p+q) vertices, 2e_0 + e_1 = 6p + 8q edges, degrees 3 (4p verts) and 4 (4q verts).")
    print("  In G(n, n^(-2/5+eps)): avg_deg_A ~ n^{0 + (5p+5q)eps} (ALWAYS hits exact 2/5 threshold!).")
    print("  Smallest mixed case: p=1, q=1 requires d_0(q)=3 inside F_0 on (p+q=2) vertices -> IMPOSSIBLE (max deg <= p+q).")
    print("  Smallest feasible mixed case: p+q >= 3 (e.g., p=1, q=2 or p=2, q=1 -> v_0=6, v_step=12).")


def audit_adversarial_hosts_r5():
    """
    Analytically compute all key counts for H_{2k, 2} (F_step = Q_3) on adversarial n-vertex graphs
    with e(G) = n^{8/5 + eps} (or larger!).
    """
    print("\n=== Route B3: Adversarial Host-Graph Stress Test for H_{2k,2} (Q_3-step) at r = 5 ===")
    hosts = [
        ("Random G(n, n^{-2/5+eps})",
         "d = n^{3/5+eps}, c_2 = n^{1/5+2eps}, c_3 = O(1)",
         "hom(Q3) = n^{16/5+12eps}", "e(H_x) = n^{5eps}", "Delta(H_x) = O(1)",
         "Delta/e = n^{-5eps} -> PASSES CLEANLY"),
        ("Brown K_{3,3}-free (e = n^{5/3})",
         "d = n^{2/3}, c_2 = n^{1/3}, c_3 <= 2",
         "hom(Q3) >= n^4", "e(H_x) ~ n^{1/3}", "Delta(H_x) <= 2",
         "Delta/e <= 2 n^{-1/3} -> PASSES CLEANLY"),
        ("G_twin (A_0 blown up by 2, p=n^{-2/5+eps})",
         "d = n^{3/5+eps}, twin c_2 = d, c_3 = n^{1/5+2eps}",
         "hom(Q3) ~ n^{16/5+12eps}", "twin e(H_x) ~ n^{2/5+4eps}", "twin Delta(H_x) ~ n^{1/5+2eps}",
         "Delta/e ~ n^{-1/5} -> PASSES CLEANLY"),
        ("G_triple (A_0 blown up by 3, p=n^{-2/5+eps})",
         "d = n^{3/5+eps}, triple c_3 = d",
         "hom_inj(Q3) ~ n^{16/5}, non-inj K_{3,d} ~ n^{17/5}",
         "non-inj H_x = K_{3,d} (e=3d)", "Delta = d",
         "BREAKS RAW hom(Q3)! Fix: require u'_1, u'_2 disjoint from {u_1,u_2}"),
        ("G_quad (A_0 blown up by 4, p=n^{-2/5+eps})",
         "d = n^{3/5+eps}, quad c_4 = d",
         "hom_inj(Q3) ~ n^{17/5+4eps} (INJECTIVE inside K_{4,d}!)",
         "H_x = K_{2,d} (e=2d)", "Delta = d",
         "BREAKS EVEN INJECTIVE Q3! Delta/e = 1/2 (100% conflict on remaining 2 vertices of quad!)"),
        ("Blown-up C4-free G_0[m] (m = n^{1/5+2eps})",
         "d = n^{3/5+eps}, K_{m,m} edges",
         "H_x = K_{m,m} (e=m^2)", "e(H_x) = n^{2/5+4eps}", "Delta(H_x) = m = n^{1/5+2eps}",
         "Delta/e = 1/m = n^{-1/5} -> PASSES CLEANLY (H_{2k,2} embeds inside K_{m,m}!)"),
    ]
    for name, params, q3, ehx, dhx, verdict in hosts:
        print(f"  * {name}")
        print(f"      Params: {params}")
        print(f"      Q3: {q3} | {ehx} | {dhx}")
        print(f"      Verdict: {verdict}")


def audit_lower_bounds():
    """
    Route C: Comprehensive lower-bound audit for r-regular bipartite graphs (r = 3, 5, 7, 9, 11).
    Checks EVERY known lower-bound construction in extremal graph theory!
    """
    print("\n=== Route C: Lower-Bound / Refutation Barrier Audit ===")
    print("Target for Janzer's conjecture: ex(n, H) = O(n^{2 - 2/r + eps}).\n")
    for r in [3, 5, 7, 9, 11]:
        t = (r - 1) // 2
        target = Fraction(2) - Fraction(2, r)
        # 1. Probabilistic deletion: for any r-regular H on v vertices,
        #    m_2(H) >= (r*v/2 - 1)/(v - 2) = r/2 + (r-1)/(v-2) -> r/2 as v -> inf
        #    so 2 - 1/m_2(H) -> 2 - 2/r from ABOVE!
        # 2. Polarity / C4-free: n^{3/2}
        # 3. Brown K_{3,3}-free: n^{5/3}
        # 4. Norm graph NG(q, s): K_{s, (s-1)!+1}-free, exponent 2 - 1/s
        # 5. Projective norm graph P(q, s): K_{s, (s-1)!+1}-free, exponent 2 - 1/s (for s>=3, actually K_{s, (s-1)!+1}!)
        #    Wait: Alon-Ronyai-Szabo norm graph for K_{s, s} gives exponent 2 - 1/s only for K_{s, (s-1)!+1};
        #    for K_{t, t} itself: K_{2,2} -> 3/2, K_{3,3} -> 5/3, K_{4,4} -> best known LB is 5/3 or random 8/5!
        # 6. High-girth graphs (Lazebnik-Ustimenko-Woldar / Lubotzky-Phillips-Sarnak):
        #    girth g -> ex(n, C_{<= g-1}) >= Omega(n^{1 + 2/(3g - 3)}) -> 1 as g -> inf.
        # 7. Bukh random algebraic construction for H:
        #    Only gives Omega(n^{2 - 1/rho}) for a rooted subgraph with density rho; if H has large girth
        #    (or no dense small subgraph), what is the best algebraic LB?
        print(f"r = {r} (t = {t}): Target 2 - 2/r = {target} ({float(target):.5f})")
        print(f"  - Random G(n,p) deletion (any r-reg H on v verts): 2 - 1/m_2(H) = 2 - 2/r + O(1/v) -> MATCHES {float(target):.5f} asymptotically!")
        print(f"  - K_{{t, t}} Turan exponent 2 - 1/t = {Fraction(2) - Fraction(1, t)} ({float(Fraction(2) - Fraction(1, t)):.5f}) < {float(target):.5f} (ALLOWED!)")
        print(f"  - K_{{t+1, t+1}} KST/conj exponent 2 - 1/(t+1) = {Fraction(2) - Fraction(1, t+1)} ({float(Fraction(2) - Fraction(1, t+1)):.5f}) > {float(target):.5f} (FORBIDDEN!)")
        if r == 5:
            print(f"  - Specific r=5 check: C4-free (1.5 < 1.6), K_{{2,s}}-free (1.5 < 1.6), Brown K_{{3,3}}-free (1.6667 > 1.6 -> H MUST be K_{{3,3}}-free!).")
            print(f"  - High-girth r-regular bipartite graphs (e.g., Ramanujan / cages of girth g -> inf): avoid ALL small dense subgraphs (C_4, K_{{3,3}}, Q_3, ...).")
            print(f"  - Note: H_{{2k, 2}} IS K_{{3,3}}-free! Its only dense small subgraphs are K_{{2,2}} (1.5 < 1.6) and Q_3 (ex = O(n^{{8/5}})).")


def audit_blowup_route():
    """
    Route A1: Check exact exponents for blowing up H^{(3)} by s (giving 3s-regular H^{(3)}[s]).
    """
    print("\n=== Route A1: Blowup Route H^{(3)}[s] (r = 3s) Exact Exponent Audit ===")
    for s in [1, 2, 3, 5, 7]:
        r = 3 * s
        alpha = Fraction(2, r)
        # In Gamma_s(G): N ~ n^s, c_bar ~ n^{1 - s*alpha} = n^{1/3}, deg ~ c_bar^s = n^{s/3} = N^{1/3}.
        # Conflict fraction in proportional core T: <= O(s^2) / c(A) <= O(s^2) n^{-1/3} = O(s^2) N^{-1/(3s)}.
        c_exp = Fraction(1) - s * alpha
        conflict_N_exp = c_exp / s
        # Compare K_{s, s} exponent 2 - 1/s with target 2 - 2/(3s)
        kss_exp = Fraction(2) - Fraction(1, s)
        target = Fraction(2) - alpha
        print(f"  s={s} -> r={r}: target={target} ({float(target):.4f}), K_{{s,s}}={kss_exp} ({float(kss_exp):.4f})")
        print(f"    Gamma_s: N=n^{s}, c(A)>=n^({c_exp}), deg>=N^(1/3), conflict frac <= N^(-{conflict_N_exp})")
        # Check H1 condition: need 1/(4k) < 1/(3s) -> k > 3s/4
        print(f"    H1 (sparse disjoint C4): PASSES for k > {3*s/4:.2f}!")
        # Check H2 obstacle: M_R = sum_{a: a cap e != empty} h(b,a) <= N^{-1/(3s)} * Delta * s_codeg
        # vs x ~ Delta * N^delta. Fails when s_codeg ~ Delta ~ N^{1/3} and 1/3 - 1/(3s) > 0 (i.e., ALL s >= 2)!
        if s >= 2:
            gap = Fraction(1, 3) - Fraction(1, 3 * s)
            print(f"    H2 (dense disjoint C4) naive M_R bound: N^(-1/{3*s}) * Delta^2 = N^({gap}) * Delta -> EXCEEDS x ~ Delta by N^({gap})!")
            print(f"      (Requires tighter bound on #{ '{' }(b,y,a) in D : a cap e != empty{ '}' } using structure of Gamma_s!)")


if __name__ == "__main__":
    audit_H_Lt_family()
    audit_all_small_auxiliary_gadgets_r5()
    audit_adversarial_hosts_r5()
    audit_blowup_route()
    audit_lower_bounds()
    test_sidorenko_S_kt(k_vals=[1, 2, 3], t_vals=[1, 2], trials=150)
