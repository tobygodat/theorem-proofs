import numpy as np
from itertools import product

def make_P_Q(A, t=2):
    """Build P (M_t) and Q (K_{t,t}) on ordered t-tuples V^t for adjacency matrix A."""
    n = A.shape[0]
    tuples = list(product(range(n), repeat=t))
    N = len(tuples)
    # P = A^{\otimes t}
    P = A.copy()
    for _ in range(t - 1):
        P = np.kron(P, A)
    # Q(x, y) = prod_{a, b} A[x_a, y_b]
    # Note: Q(x, y) = 1 iff for all a in x, b in y, A[a, b] = 1
    Q = np.ones((N, N), dtype=float)
    for i, x in enumerate(tuples):
        for j, y in enumerate(tuples):
            val = 1.0
            for a in x:
                for b in y:
                    val *= A[a, b]
                    if val == 0:
                        break
                if val == 0:
                    break
            Q[i, j] = val
    return P, Q

def test_graph(name, A, t=2, ms=(1, 2, 3, 4)):
    n = A.shape[0]
    p = A.sum() / (n * n)
    P, Q = make_P_Q(A, t=t)
    PQ = P @ Q
    eigs = np.linalg.eigvals(PQ)
    max_imag = np.max(np.abs(eigs.imag))
    print(f"=== {name} (n={n}, p={p:.4f}, max|Im(eig(PQ))|={max_imag:.4e}) ===")
    for m in ms:
        # B_t with 2m pairs (P, Q) -> 4mt vertices, 2mt(t+1) edges
        M2m = np.linalg.matrix_power(PQ, 2 * m)
        tr_bt = np.trace(M2m)
        sid = (n ** (4 * m * t)) * (p ** (2 * m * t * (t + 1)))
        # Also check Frobenius norm squared of (PQ)^m
        Mm = np.linalg.matrix_power(PQ, m)
        frob2 = np.sum(Mm * Mm)
        # Check log-convexity of tr((PQ)^{2m})
        print(f"  2m={2*m}: tr((PQ)^(2m))={tr_bt:.4e}, Sidorenko={sid:.4e}, ratio={tr_bt/sid if sid>0 else 0:.4f}, frob2/tr={frob2/tr_bt if tr_bt>0 else 0:.4f}")

# Test 1: Random symmetric graphs
rng = np.random.default_rng(42)
for trial in range(3):
    n = 8
    R = rng.random((n, n))
    A = ((R + R.T) / 2 < 0.45).astype(float)
    np.fill_diagonal(A, 0)
    test_graph(f"Random G(8,0.45) #{trial}", A)

# Test 2: Unbalanced bipartite K_{2, 6}
A = np.zeros((8, 8))
A[:2, 2:] = 1
A[2:, :2] = 1
test_graph("K_{2,6}", A)

# Test 3: Disjoint union K_{2,2} + K_{3,3}
A = np.zeros((10, 10))
A[0:2, 2:4] = 1; A[2:4, 0:2] = 1
A[4:7, 7:10] = 1; A[7:10, 4:7] = 1
test_graph("K_{2,2} + K_{3,3}", A)

# Test 4: Asymmetric bipartite with twin blob + sparse part
A = np.zeros((9, 9))
# 0,1 connected to 2,3,4,5; 6,7,8 connected in a cycle with 2,3,4
A[0:2, 2:6] = 1; A[2:6, 0:2] = 1
edges = [(6,2),(6,3),(7,3),(7,4),(8,4),(8,5),(6,5),(7,2),(8,3)]
for u, v in edges:
    A[u, v] = A[v, u] = 1
test_graph("Asymmetric bipartite", A)

# Test 5: Check if PQ can have complex eigenvalues for graph A
found_complex = False
for trial in range(50):
    n = 7
    R = rng.random((n, n))
    A = ((R + R.T) / 2 < 0.4).astype(float)
    np.fill_diagonal(A, 0)
    P, Q = make_P_Q(A, t=2)
    eigs = np.linalg.eigvals(P @ Q)
    if np.max(np.abs(eigs.imag)) > 1e-6:
        print(f"FOUND COMPLEX EIGENVALUES on trial {trial}: max|Im| = {np.max(np.abs(eigs.imag)):.4e}")
        # Check ratio of tr((PQ)^2) to Sidorenko and log-convexity
        trs = [np.trace(np.linalg.matrix_power(P @ Q, 2 * m)) for m in range(1, 6)]
        print("  tr((PQ)^(2m)) for m=1..5:", [f"{x:.3e}" for x in trs])
        for m in range(1, 4):
            lc = trs[m] ** 2 / (trs[m - 1] * trs[m + 1]) if trs[m - 1] * trs[m + 1] > 0 else -1
            print(f"  log-convexity ratio T_{m+1}^2 / (T_{m} T_{m+2}) = {lc:.6f}")
        found_complex = True
        break
if not found_complex:
    print("No complex eigenvalues found in 50 random graphs of size 7.")
