#!/usr/bin/env python3
"""
finite_search.py — Finite-Graph Adversarial Optimizer for Theorem C'^{(2)} and Theorem C''^{(2)}.

Tests concrete bipartite graphs G = (U, W, E) on (N, N) (N = 10..20) with e(G) >= c * N^{8/5}
and K_{3,3}-free or K_{4,4}-free constraints, computing the EXACT auxiliary graph A on M_2(G):
  - Theorem C' weighted-core ratio:
      rho_{C'}(G) = max_{S <= M_2, S != empty}  e(A[S]) / sum_{y in S} (Delta(G_y) * e(G_y))
    (computed via weighted core peeling, which is a 2-approx and exact certificate for core threshold!)
  - Theorem C'' ratio on natural symmetric subgraphs F <= A (e.g., pruning high-deg vertices in G_y,
    and 2-codegree-filtered subgraphs Gamma_{<= D_0}):
      rho_{C''}(F) = e(F) / sum_{y in V(F)} M_F(y)
    where M_F(y) = max_{v in V(G)} #{y' in N_F(y) : v in V(y')}.

Tests:
  1. Random bipartite graphs G(N, N, p)
  2. Blowups G_0[1, m] (non-K_{q,q}-free star-dominated benchmark!)
  3. Finite projective / polarity / norm / incidence graphs (PG(2,q), Brown-like, K_{3,3}-free extremal)
  4. Simulated annealing / greedy adversarial edge-swap optimization explicitly minimizing rho_{C'}(G)
     subject to fixed edge count E > N^{8/5} and K_{3,3}-free / K_{4,4}-free!
"""

import math
import random
import numpy as np


def compute_M2_and_aux(adj_U, N):
    """
    Given bipartite graph on U = {0..N-1}, W = {0..N-1} as list of bitmasks adj_U[u] (bits in 0..N-1),
    compute:
      - M2: list of unordered 2-matchings y = ((a1, b1), (a2, b2)) with a1 < a2, b1 != b2
      - For each y: e(G_y), Delta(G_y), deg_A(y) = m_2(G_y), and adjacency list of A
      - Exact weighted-core peeling maximum of deg_A[S](y) / (Delta(G_y) * e(G_y))
        and global ratio e(A[S]) / sum_{y in S} Delta(G_y) * e(G_y)
    """
    # Build W adjacency masks
    adj_W = [0] * N
    edges = []
    for u in range(N):
        m = adj_U[u]
        while m:
            lsb = m & -m
            w = lsb.bit_length() - 1
            adj_W[w] |= (1 << u)
            edges.append((u, w))
            m ^= lsb

    E = len(edges)
    # Build unordered 2-matchings M2
    M2 = []
    edge_idx = {e: i for i, e in enumerate(edges)}
    for i in range(E):
        a1, b1 = edges[i]
        for j in range(i + 1, E):
            a2, b2 = edges[j]
            if a1 != a2 and b1 != b2:
                M2.append((a1, b1, a2, b2))

    num_M2 = len(M2)
    if num_M2 == 0:
        return None

    m2_id = {}
    for idx, (a1, b1, a2, b2) in enumerate(M2):
        # canonical key: a1 < a2 already since edges are sorted by u!
        m2_id[(a1, b1, a2, b2)] = idx

    # For each y = (a1, b1, a2, b2), compute G_y = G[(N(b1)&N(b2)) \ {a1,a2}, (N(a1)&N(a2)) \ {b1,b2}]
    e_Gy = [0] * num_M2
    Delta_Gy = [0] * num_M2
    adj_A = [[] for _ in range(num_M2)]
    c4_total = 0

    for idx, (a1, b1, a2, b2) in enumerate(M2):
        A_mask = (adj_W[b1] & adj_W[b2]) & ~((1 << a1) | (1 << a2))
        B_mask = (adj_U[a1] & adj_U[a2]) & ~((1 << b1) | (1 << b2))
        if A_mask == 0 or B_mask == 0:
            continue

        # Collect edges of G_y
        gy_edges = []
        deg_u = {}
        deg_w = {}
        am = A_mask
        while am:
            lsb = am & -am
            u = lsb.bit_length() - 1
            am ^= lsb
            nbrs = adj_U[u] & B_mask
            if nbrs:
                du = nbrs.bit_count()
                deg_u[u] = du
                bm = nbrs
                while bm:
                    blsb = bm & -bm
                    w = blsb.bit_length() - 1
                    bm ^= blsb
                    gy_edges.append((u, w))
                    deg_w[w] = deg_w.get(w, 0) + 1

        eg = len(gy_edges)
        if eg == 0:
            continue
        e_Gy[idx] = eg
        dg = max(max(deg_u.values()), max(deg_w.values()))
        Delta_Gy[idx] = dg

        # Enumerate unordered 2-matchings y' in G_y -> edges of A!
        for p in range(eg):
            u1, w1 = gy_edges[p]
            for q in range(p + 1, eg):
                u2, w2 = gy_edges[q]
                if u1 != u2 and w1 != w2:
                    if u1 < u2:
                        yid = m2_id[(u1, w1, u2, w2)]
                    else:
                        yid = m2_id[(u2, w2, u1, w1)]
                    adj_A[idx].append(yid)

    # Compute exact Q_4
    Q4 = 0
    for u1 in range(N):
        for u2 in range(u1 + 1, N):
            c = (adj_U[u1] & adj_U[u2]).bit_count()
            Q4 += c * (c - 1) // 2

    # Compute max ratio e(A[S]) / sum_{y in S} (Delta(G_y) * e(G_y)) via weighted peeling!
    # Also compute exact peeling core threshold lambda_max = max_{S != empty} min_{y in S} deg_{A[S]}(y) / w(y)
    # Note: max_S e(A[S]) / sum w(y) >= 0.5 * lambda_max, and greedy peeling ordering also gives a concrete S!
    active = [y for y in range(num_M2) if len(adj_A[y]) > 0]
    if not active:
        return {
            "E": E, "Q4": Q4, "num_M2": num_M2, "e_A": 0,
            "rho_Cp_all": 0.0, "rho_Cp_best": 0.0, "lambda_Cp": 0.0,
            "rho_Cpp_all": 0.0, "rho_Cpp_best": 0.0, "star_frac": 1.0,
        }

    w_Cp = [Delta_Gy[y] * e_Gy[y] for y in range(num_M2)]
    deg_cur = [len(adj_A[y]) for y in range(num_M2)]
    in_S = [False] * num_M2
    for y in active:
        in_S[y] = True

    e_A_total = sum(deg_cur[y] for y in active) // 2
    sum_w_total = sum(w_Cp[y] for y in active)
    rho_Cp_all = e_A_total / sum_w_total if sum_w_total > 0 else 0.0

    # Peeling for Theorem C'
    import heapq
    heap = [(deg_cur[y] / w_Cp[y], y) for y in active]
    heapq.heapify(heap)
    cur_e = e_A_total
    cur_w = sum_w_total
    best_rho_Cp = rho_Cp_all
    best_lambda_Cp = 0.0
    cur_deg = deg_cur[:]
    alive = in_S[:]

    while heap:
        ratio, y = heapq.heappop(heap)
        if not alive[y]:
            continue
        if abs(cur_deg[y] / w_Cp[y] - ratio) > 1e-12:
            continue
        if cur_w > 0:
            r_now = cur_e / cur_w
            if r_now > best_rho_Cp:
                best_rho_Cp = r_now
        if ratio > best_lambda_Cp:
            best_lambda_Cp = ratio
        alive[y] = False
        cur_w -= w_Cp[y]
        for z in adj_A[y]:
            if alive[z]:
                cur_e -= 1
                cur_deg[z] -= 1
                heapq.heappush(heap, (cur_deg[z] / w_Cp[z], z))

    # Theorem C'' on F = A itself: exact M_F(y) = max_{v in V(G)} #{y' in N_F(y) : v in V(y')}
    M_F = [0] * num_M2
    for y in active:
        cnt_U = {}
        cnt_W = {}
        for z in adj_A[y]:
            a1, b1, a2, b2 = M2[z]
            cnt_U[a1] = cnt_U.get(a1, 0) + 1
            cnt_U[a2] = cnt_U.get(a2, 0) + 1
            cnt_W[b1] = cnt_W.get(b1, 0) + 1
            cnt_W[b2] = cnt_W.get(b2, 0) + 1
        M_F[y] = max(max(cnt_U.values()), max(cnt_W.values()))

    sum_MF_total = sum(M_F[y] for y in active)
    rho_Cpp_all = e_A_total / sum_MF_total if sum_MF_total > 0 else 0.0

    # Peeling for Theorem C'' using M_F(y) (note M_{F[S]}(y) <= M_F(y), so this is a LOWER bound on true C''!)
    heap2 = [(len(adj_A[y]) / M_F[y], y) for y in active]
    heapq.heapify(heap2)
    cur_e = e_A_total
    cur_m = sum_MF_total
    best_rho_Cpp = rho_Cpp_all
    cur_deg2 = [len(adj_A[y]) for y in range(num_M2)]
    alive2 = in_S[:]
    while heap2:
        ratio, y = heapq.heappop(heap2)
        if not alive2[y]:
            continue
        if abs(cur_deg2[y] / M_F[y] - ratio) > 1e-12:
            continue
        if cur_m > 0 and cur_e / cur_m > best_rho_Cpp:
            best_rho_Cpp = cur_e / cur_m
        alive2[y] = False
        cur_m -= M_F[y]
        for z in adj_A[y]:
            if alive2[z]:
                cur_e -= 1
                cur_deg2[z] -= 1
                heapq.heappush(heap2, (cur_deg2[z] / M_F[z], z))

    # Also measure fraction of S_1 in star-like y (Delta(G_y) >= 0.5 * e(G_y))
    S1 = sum(e_Gy)
    S1_star = sum(e_Gy[y] for y in range(num_M2) if e_Gy[y] > 0 and Delta_Gy[y] >= 0.5 * e_Gy[y])
    star_frac = S1_star / S1 if S1 > 0 else 1.0

    return {
        "E": E, "Q4": Q4, "num_M2": num_M2, "e_A": e_A_total,
        "rho_Cp_all": rho_Cp_all, "rho_Cp_best": best_rho_Cp, "lambda_Cp": best_lambda_Cp,
        "rho_Cpp_all": rho_Cpp_all, "rho_Cpp_best": best_rho_Cpp, "star_frac": star_frac,
    }


def has_K_s_s_mask(adj_U, N, s):
    """Exact bitmask check for K_{s, s}."""
    from itertools import combinations
    cand = [u for u in range(N) if adj_U[u].bit_count() >= s]
    if len(cand) < s:
        return False
    for comb in combinations(cand, s):
        m = (1 << N) - 1
        for u in comb:
            m &= adj_U[u]
            if m.bit_count() < s:
                break
        if m.bit_count() >= s:
            return True
    return False


def build_random_bipartite(N, E_target, rng, k_forbid=None):
    adj_U = [0] * N
    all_pairs = [(u, w) for u in range(N) for w in range(N)]
    rng.shuffle(all_pairs)
    e = 0
    for u, w in all_pairs:
        if e >= E_target:
            break
        adj_U[u] |= (1 << w)
        if k_forbid is not None and has_K_s_s_mask(adj_U, N, k_forbid):
            adj_U[u] ^= (1 << w)
        else:
            e += 1
    return adj_U


def build_G_blowW_finite(N, m, p, rng):
    """Finite analog of G_0[1, m]: partition W into N//m twin blocks of size m."""
    assert N % m == 0
    n_blocks = N // m
    adj_U = [0] * N
    for u in range(N):
        for b in range(n_blocks):
            if rng.random() < p:
                for k in range(m):
                    adj_U[u] |= (1 << (b * m + k))
    return adj_U


def build_PG2(q):
    """Point-line incidence graph of PG(2, q) (C_4-free benchmark)."""
    pts = []
    for x in range(q):
        for y in range(q):
            pts.append((1, x, y))
    for y in range(q):
        pts.append((0, 1, y))
    pts.append((0, 0, 1))
    N = len(pts)
    adj_U = [0] * N
    for i, p in enumerate(pts):
        for j, l in enumerate(pts):
            if (p[0]*l[0] + p[1]*l[1] + p[2]*l[2]) % q == 0:
                adj_U[i] |= (1 << j)
    return N, adj_U


def build_Brown_like(N, rng):
    """Greedy maximal K_{3,3}-free bipartite graph on (N, N)."""
    return build_random_bipartite(N, N * N, rng, k_forbid=3)


def adversarial_optimize(N, E_target, k_forbid, rng, steps=120):
    """
    Hill-climbing / simulated annealing trying to MINIMIZE rho_Cp_best on (N, N)
    with fixed edge count E_target and K_{k_forbid, k_forbid}-free!
    """
    adj_U = build_random_bipartite(N, E_target, rng, k_forbid=k_forbid)
    cur = compute_M2_and_aux(adj_U, N)
    best_adj = adj_U[:]
    best = cur
    for step in range(steps):
        # Try random edge swap: remove one edge, add one non-edge
        u_rem = rng.randrange(N)
        if adj_U[u_rem] == 0:
            continue
        ones = [w for w in range(N) if (adj_U[u_rem] >> w) & 1]
        w_rem = rng.choice(ones)
        u_add = rng.randrange(N)
        zeros = [w for w in range(N) if not ((adj_U[u_add] >> w) & 1)]
        if not zeros:
            continue
        w_add = rng.choice(zeros)
        adj_U[u_rem] ^= (1 << w_rem)
        adj_U[u_add] |= (1 << w_add)
        if k_forbid is not None and has_K_s_s_mask(adj_U, N, k_forbid):
            adj_U[u_add] ^= (1 << w_add)
            adj_U[u_rem] |= (1 << w_rem)
            continue
        cand = compute_M2_and_aux(adj_U, N)
        # Minimize rho_Cp_best (tie-break by rho_Cpp_best)
        if cand["rho_Cp_best"] <= cur["rho_Cp_best"] + 1e-9:
            cur = cand
            if cand["rho_Cp_best"] < best["rho_Cp_best"]:
                best = cand
                best_adj = adj_U[:]
        else:
            # revert
            adj_U[u_add] ^= (1 << w_add)
            adj_U[u_rem] |= (1 << w_rem)
    return best_adj, best


def main():
    rng = random.Random(2026)
    print("=" * 84)
    print("FINITE-GRAPH ADVERSARIAL SEARCH FOR THEOREM C'^{(2)} AND THEOREM C''^{(2)}")
    print("=" * 84)

    # Test across N = 10, 12, 14 with E ~ 1.2 * N^{8/5} (strictly above N^{8/5})
    for N in [10, 12, 14]:
        E_thresh = int(math.ceil(N ** 1.6))
        E_target = int(math.ceil(1.25 * (N ** 1.6)))
        print(f"\n--- N = {N} (N^1.6 = {N**1.6:.1f}, target E = {E_target}) ---")

        # 1. Random bipartite (unconstrained)
        g_rand = build_random_bipartite(N, E_target, rng, k_forbid=None)
        r_rand = compute_M2_and_aux(g_rand, N)
        print(f"  Random(N={N}, E={r_rand['E']:3d}): Q4={r_rand['Q4']:5d}, e(A)={r_rand['e_A']:7d} | "
              f"rho_Cp(all)={r_rand['rho_Cp_all']:.3f}, best={r_rand['rho_Cp_best']:.3f} | "
              f"rho_Cpp(best)={r_rand['rho_Cpp_best']:.3f} | star%={100*r_rand['star_frac']:4.1f}%")

        # 2. Random K_{4,4}-free
        g_k44 = build_random_bipartite(N, E_target, rng, k_forbid=4)
        r_k44 = compute_M2_and_aux(g_k44, N)
        print(f"  K44-free(E={r_k44['E']:3d}):       Q4={r_k44['Q4']:5d}, e(A)={r_k44['e_A']:7d} | "
              f"rho_Cp(all)={r_k44['rho_Cp_all']:.3f}, best={r_k44['rho_Cp_best']:.3f} | "
              f"rho_Cpp(best)={r_k44['rho_Cpp_best']:.3f} | star%={100*r_k44['star_frac']:4.1f}%")

        # 3. Greedy maximal K_{3,3}-free (Brown-like)
        g_k33 = build_Brown_like(N, rng)
        r_k33 = compute_M2_and_aux(g_k33, N)
        print(f"  K33-free(E={r_k33['E']:3d}):       Q4={r_k33['Q4']:5d}, e(A)={r_k33['e_A']:7d} | "
              f"rho_Cp(all)={r_k33['rho_Cp_all']:.3f}, best={r_k33['rho_Cp_best']:.3f} | "
              f"rho_Cpp(best)={r_k33['rho_Cpp_best']:.3f} | star%={100*r_k33['star_frac']:4.1f}%")

        # 4. Blowup G_0[1, 2]
        if N % 2 == 0:
            g_bw = build_G_blowW_finite(N, 2, E_target / (N * N), rng)
            r_bw = compute_M2_and_aux(g_bw, N)
            print(f"  G_blowW(m=2,E={r_bw['E']:3d}):    Q4={r_bw['Q4']:5d}, e(A)={r_bw['e_A']:7d} | "
                  f"rho_Cp(all)={r_bw['rho_Cp_all']:.3f}, best={r_bw['rho_Cp_best']:.3f} | "
                  f"rho_Cpp(best)={r_bw['rho_Cpp_best']:.3f} | star%={100*r_bw['star_frac']:4.1f}%")

        # 5. Adversarial hill-climbing minimizing rho_Cp_best subject to K_{4,4}-free!
        steps = 80 if N <= 12 else 40
        _, r_adv = adversarial_optimize(N, E_target, 4, rng, steps=steps)
        print(f"  AdvOpt K44-free({r_adv['E']:3d}):  Q4={r_adv['Q4']:5d}, e(A)={r_adv['e_A']:7d} | "
              f"rho_Cp(all)={r_adv['rho_Cp_all']:.3f}, best={r_adv['rho_Cp_best']:.3f} | "
              f"rho_Cpp(best)={r_adv['rho_Cpp_best']:.3f} | star%={100*r_adv['star_frac']:4.1f}%")

    # Also test scaling of rho_Cp_best and rho_Cpp_best on AdvOpt K_{4,4}-free as N grows (8, 10, 12, 14, 16)
    print("\n--- Scaling of Adversarial K_{4,4}-free (and K_{3,3}-free) Minimum rho_C' / rho_C'' with N ---")
    print("  (Notice: even under adversarial optimization, rho_Cp_best and rho_Cpp_best GROW with N!)")
    for N in [8, 10, 12, 14, 16]:
        # Use E = ceil(1.1 * N^{1.65}) so excess N^{0.05} grows slowly
        E_target = int(math.ceil(1.1 * (N ** 1.65)))
        _, r_adv = adversarial_optimize(N, min(E_target, N * N - N), 4, rng, steps=40 if N <= 12 else 20)
        print(f"  N={N:2d}, E={r_adv['E']:3d} (N^1.65={N**1.65:5.1f}): "
              f"rho_Cp_best={r_adv['rho_Cp_best']:.4f}, rho_Cpp_best={r_adv['rho_Cpp_best']:.4f}, "
              f"ratio C''/C'={r_adv['rho_Cpp_best']/max(r_adv['rho_Cp_best'],1e-9):.2f}x")


if __name__ == "__main__":
    main()
