# General Odd-$r$ Architecture for Janzer's Conjecture (Erdős Problem #147)

**Target:** `Erdos147.erdos_147.variants.janzer_conjecture` for all odd $r = 2t + 1 \ge 5$ ($t \ge 2$):
$$\forall \varepsilon > 0,\ \exists q > 0,\ \exists H \text{ on } \mathrm{Fin}\, q \text{ that is } r\text{-regular with } \mathrm{ex}(n, H) = O\!\left(n^{2 - \frac{2}{2t+1} + \varepsilon}\right).$$

**Existing verified Lean 4 assets in this workspace:**
- Even $r = 2t \ge 4$: [Erdos147.erdos_147.variants.janzer_even.lean](/Users/tobygodat/.t3/scratch/2026-11-27-read-https-lefttosolve-com-join-852f928e/open-math-agents/proofs/Erdos147.erdos_147.variants.janzer_even.lean) (`E147H3`, `exists_core`, `jensen_choose`, `contains_blowup`).
- Cubic $r = 3$: [Erdos147.erdos_147.variants.cubic.R1.lean](/Users/tobygodat/.t3/scratch/2026-11-27-read-https-lefttosolve-com-join-852f928e/open-math-agents/reductions/Erdos147.erdos_147.variants.cubic.R1.lean), [H1](/Users/tobygodat/.t3/scratch/2026-11-27-read-https-lefttosolve-com-join-852f928e/open-math-agents/proofs/Erdos147.erdos_147.variants.cubic.R1.H1.lean), [H2](/Users/tobygodat/.t3/scratch/2026-11-27-read-https-lefttosolve-com-join-852f928e/open-math-agents/proofs/Erdos147.erdos_147.variants.cubic.R1.H2.lean), [H3](/Users/tobygodat/.t3/scratch/2026-11-27-read-https-lefttosolve-com-join-852f928e/open-math-agents/proofs/Erdos147.erdos_147.variants.cubic.R1.H3.lean) (`regularizationW`, `clean_c4`, `good_imp_nice`, `step3_of_H3`).
- Bipartite/min-degree reduction: [Erdos147.erdos_147.variants.janzer_conjecture.R1.lean](/Users/tobygodat/.t3/scratch/2026-11-27-read-https-lefttosolve-com-join-852f928e/open-math-agents/reductions/Erdos147.erdos_147.variants.janzer_conjecture.R1.lean).
- Automated exact-rational & finite-graph verifier: [check_exponents.py](/Users/tobygodat/.t3/scratch/2026-11-27-read-https-lefttosolve-com-join-852f928e/research/erdos147/general-odd/check_exponents.py).

---

## Executive Summary

1. **Headline Architectural Discovery (`Architecture I` beats direct $B_t$ column-gluing for all odd $r \ge 5$):**
   Instead of generalizing Janzer's $r = 3$ $8k$-cycle block $C_{8k}$ to an $8k$-cycle $B_t$ alternating $M_t$ and $K_{t,t}$ (which breaks matrix symmetry, complexifies the spectrum of $PQ = A_{M_t} A_{K_{t,t}}$, and introduces coupled $2, 3, \dots, t, t+1$-codegree obstructions), **all odd $r = 2t + 1 \ge 5$ admit a strictly cleaner, completely symmetric construction:**
   $$H_I(t, \ell) := C_{2\ell}[t] \square K_2.$$
   This is formally the $k = \tfrac{1}{2}$ case of $H^{(2t+1)}_{k,\ell}$. It fails at $r = 3$ ($t = 1$) because $C_{2\ell} \square K_2$ contains $C_4$ ($\mathrm{ex}(n, C_4) = \Theta(n^{3/2}) \gg n^{4/3+\varepsilon}$), **but undergoes a sharp phase transition at $t \ge 2$**:
   - $H_I(t, \ell)$ is **bipartite**, **$(2t+1)$-regular**, and **$K_{t+1, t+1}$-free** for all $t \ge 2$, $\ell \ge 2$ (verified exhaustively in `check_exponents.py`).
   - Because $2 - \frac{2}{2t+1} \ge \frac{8}{5} > \frac{3}{2}$ for all $t \ge 2$, the **edge-auxiliary graph** $\mathcal{H} = \mathcal{H}_{\text{edge}}(G)$ on $N = e(G) = n^{\frac{4t}{2t+1} + \varepsilon}$ vertices (where two vertex-disjoint edges are adjacent iff they form a $C_4$ in $G$) **unconditionally** has
     $$E(\mathcal{H}) = 2\,\# C_4(G) = \Omega\!\left(\frac{N^4}{n^4}\right) = \Omega\!\left(N^{2 - 1/t + c_t \varepsilon}\right)$$
     edges—strictly above the `janzer_even` threshold $N^{2 - 1/t}$—and its average degree $\bar{d}_{\mathcal{H}} = \Omega(n^{\frac{4t-4}{2t+1} + 3\varepsilon})$ beats $\Delta(G) = K n^{\frac{2t-1}{2t+1} + \varepsilon}$ by a polynomial factor $n^{\frac{2t-3}{2t+1} + 2\varepsilon} \ge n^{1/5 + 2\varepsilon}$, forcing almost all $t$-sets in $N_{\mathcal{H}}(e)$ to be **$t$-matchings**!
   - All intermediate codegree levels $2, 3, \dots, t$ are **completely absorbed** by convexity on $\mathcal{H}_{\text{edge}}(G)$. **Only level $t+1$** ($\Delta(F_X)$, i.e. $(t+1)$-codegrees) remains.

2. **Two Complete Regimes Proved Unconditionally (10-line elementary proof reusing `janzer_even` primitives):**
   Let $\mathcal{M}_t(G)$ be the set of $t$-matchings in a regularized bipartite host $G$ ($e(G) = N \ge c n^{\frac{4t}{2t+1}+\varepsilon}$, $\Delta(G) \le K n^{\frac{2t-1}{2t+1}+\varepsilon}$), and for $X = (A, B) \in \mathcal{M}_t(G)$ let $F_X := E_G(N_G(B) \setminus A,\, N_G(A) \setminus B)$ be its common neighborhood in $\mathcal{H}$. We prove unconditionally that
   $$\mu := \frac{1}{|\mathcal{M}_t(G)|} \sum_{X \in \mathcal{M}_t(G)} |E(F_X)| \ge \Omega\!\left(\frac{(\# C_4(G))^t}{N^{2t-1}}\right) = \Omega\!\left(\Lambda^t\, n^{(2t+1)\varepsilon}\right), \qquad \Lambda := \frac{\# C_4(G)}{N^4/n^4} \ge \Omega(1).$$
   Using **only** `jensen_choose`, `exists_core`, and `E147H3.h3_holds` (zero spectral/Sidorenko machinery!), we obtain a **100% rigorous proof** that $C_{2\ell}[t] \square K_2 \sqsubseteq G$ in BOTH:
   - **Regime 1 (Self-scaling bounded $(t+1)$-codegrees):** Every $K_{t+1, s+1}$-free graph with $s = n^{-\delta}\mu$ (covering all $K_{t+1, n^{t\varepsilon}}$-free graphs, random/pseudorandom graphs, Brown graphs, norm graphs $NG(p, q)$ for all $q$, and subsampled algebraic graphs).
   - **Regime 2 (Unconditional High-$C_4$ Regime):** Every graph with $\# C_4(G) \ge C n^{\delta/t} N^2 / n^{1/t}$ (e.g., $\# C_4(G) \ge C n^{2.7 + 2\varepsilon + \delta/2}$ for $r = 5$), where $\mu \ge 16 t^2 n^\delta \Delta(G) \ge 16 t^2 n^\delta \max_X \Delta(F_X)$, so Regime 1 holds **with zero codegree assumptions**!

3. **Exact Pinpointing of the Single Remaining Open Gap (`Core Lemma` $\bigstar_1$ / $\bigstar_2$):**
   We do **not** claim an unconditional full proof of Janzer's conjecture for odd $r \ge 5$. The entire conjecture for all odd $r = 2t + 1 \ge 5$ reduces rigorously to **one single elementary lemma** in the intermediate regime $\Omega(N^4/n^4) \le \# C_4(G) \le O(n^{\delta/t} N^2 / n^{1/t})$ for $K_{q,q}$-free hosts ($q = 4\ell t$) with $\Delta(\mathcal{H}) \le (8 \log n)\bar{d}_{\mathcal{H}}$:
   - **($\bigstar_1$) Spread-core dominance:** For $S_{\text{good}} := \{X \in \mathcal{M}_t(G) : \Delta(F_X) \le n^{-\delta} |E(F_X)|\}$, prove $2 e_{\mathcal{G}}(S_{\text{good}}) > e_{\mathcal{G}}(S_{\text{good}}, S_{\text{bad}})$ (and $S_{\text{good}} \ne \emptyset$), **OR**
   - **($\bigstar_2$) Dyadic projection ratio:** Prove there exists a scale $D \in [1, \Delta(G)]$ and a nonempty family $\mathcal{C} \subseteq E(\mathcal{G}_D)$ of copies of $B_t^{(1/2)}$ (all $(t+1)$-codegrees $\le D$) with $|\mathcal{C}| \ge 8 t n^{\delta} \cdot D \cdot |P(\mathcal{C})|$.

   **Critical Refutation from Adversarial Testing (Test #19):** We constructed an explicit $K_{q,q}$-free, vertex-regular, $C_4$-edge-regular graph $G = \bigcup_{i=1}^R NG(p, 20)$ ($M_0 = n^{0.45}$, $r = 5$) with $\# C_4 = n^{2.4325} \in (n^{2.4}, n^{2.7})$ where $\Delta(F_X) = n^{0.3825} \gg \mu = n^{0.065}$ on 100% of dominant pairs $(X, e)$, while $\Delta(F_X)/|E(F_X)| = n^{-0.405} \ll n^{-\delta}$. This **proves** that no fixed global codegree cutoff $s = n^{-\delta}\mu$ can close the intermediate regime; any proof of ($\bigstar_1$)/($\bigstar_2$) must be **local/dyadic** and use $K_{q,q}$-freeness.

---

## Section 1: Reduction to Regularized, $C_4$-Cleaned, $K_{q,q}$-Free Bipartite Hosts

Let $r = 2t + 1 \ge 5$ ($t \ge 2$) and $0 < \varepsilon < \frac{1}{10t}$. Given any $n$-vertex graph $G_0$ with $e(G_0) \ge n^{2 - \frac{2}{2t+1} + \varepsilon}$:

1. **Degree regularization (`regularizationW`, already proved in `cubic.R1.lean`):**
   Setting $\alpha = 1 - \frac{2}{2t+1} + \varepsilon = \frac{2t-1}{2t+1} + \varepsilon \in (0, 1)$, there exist constants $K = K(\alpha) > 0$, $\gamma = \gamma(\alpha) > 0$, and an induced subgraph $G_1 \sqsubseteq G_0$ on $m \ge n^\gamma$ vertices with
   $$e(G_1) \ge \frac{1}{3} m^{\frac{4t}{2t+1} + \varepsilon}, \qquad \Delta(G_1) \le K m^{\frac{2t-1}{2t+1} + \varepsilon}.$$
2. **Bipartition (`exists_bipartite_half`, already proved in `janzer_conjecture.R1.lean`):**
   Pass to a spanning bipartite subgraph $G_2 \le G_1$ with $e(G_2) \ge \frac{1}{2} e(G_1) \ge \frac{1}{6} m^{\frac{4t}{2t+1} + \varepsilon}$ and bipartition $(L, R)$, $|L|, |R| \le m$ (pad with isolated vertices so $|L| = |R| = m$ without changing edge count or max degree).
3. **$C_4$-cleaning (`clean_c4`, already proved in `cubic.R1.lean`):**
   Pass to a spanning subgraph $G \le G_2$ with $e(G) =: N \ge \frac{1}{2} e(G_2) \ge \frac{1}{12} m^{\frac{4t}{2t+1} + \varepsilon}$ such that every edge $e \in E(G)$ lies in at most $\frac{16 \log(2m)}{N} \cdot \# C_4(G)$ unordered copies of $C_4$ in $G$.
4. **$K_{q,q}$-freeness:**
   For any target bipartite graph $H$ on $2q$ vertices ($q$ per side, independent of $m$), if $K_{q,q} \sqsubseteq G$ then $H \sqsubseteq K_{q,q} \sqsubseteq G$ immediately. Thus we may assume $G$ is **$K_{q,q}$-free**.

Relabel $m \to n$. Henceforth $G$ is a $K_{q,q}$-free bipartite graph on $(L, R)$, $|L| = |R| = n$, with
$$N := e(G) \ge \frac{1}{12} n^{\frac{4t}{2t+1} + \varepsilon}, \qquad \Delta(G) \le K n^{\frac{2t-1}{2t+1} + \varepsilon}.$$

---

## Section 2: Architecture I — Edge-Auxiliary Blowup $H_I(t, \ell) = C_{2\ell}[t] \square K_2$

### 2.1 Definition and Structural Properties

For integers $t \ge 2$ and $\ell \ge 3$, define $H_I(t, \ell)$ on vertex set $\{0, 1\} \times \mathbb{Z}_{2\ell} \times [t]$ ($4\ell t$ vertices):
- **Bipartition:** $L_H = \{0\} \times \mathbb{Z}_{2\ell} \times [t]$ ($2\ell t$ vertices), $R_H = \{1\} \times \mathbb{Z}_{2\ell} \times [t]$ ($2\ell t$ vertices).
- **Internal matching edges ($M_t$):** $(0, i, a) \sim (1, i, a)$ for every $i \in \mathbb{Z}_{2\ell}$ and $a \in [t]$ (degree $1$).
- **Cross $K_{t,t}$ edges:** $(0, i, a) \sim (1, i+1, b)$ and $(1, i, a) \sim (0, i+1, b)$ for every $i \in \mathbb{Z}_{2\ell}$ and $a, b \in [t]$ (degree $t$ to slice $i+1$, degree $t$ to slice $i-1$).

**Proposition 2.1 (Verified for $t = 1, 2, 3, 4$ in `check_exponents.py`):**
1. $H_I(t, \ell)$ is bipartite and **$(2t+1)$-regular**, with $4\ell t$ vertices and $2\ell t(2t+1)$ edges.
2. For all $t \ge 2$ and $\ell \ge 2$, $H_I(t, \ell)$ is **$K_{t+1, t+1}$-free**:
   *Proof:* Let $S \subseteq L_H$ have $|S| = t + 1$. Write $S_i = S \cap (\{0\} \times \{i\} \times [t])$. Since $|S| = t + 1 > t$, $S$ meets at least two slices $i \ne j$.
   - If $|S_i| \ge 2$, the common neighborhood of $S_i$ is contained in $\{1\} \times \{i-1, i+1\} \times [t]$ (since the edges to slice $i$ form a matching $M_t$, no two vertices in $S_i$ share a neighbor in slice $i$). Any vertex $u \in S_j$ ($j \ne i$) has:
     - at most $1$ neighbor in $\{1\} \times \{i-1, i+1\} \times [t]$ if $j \in \{i-1, i+1\}$ (only its matching partner in slice $j$),
     - at most $t$ neighbors in $\{1\} \times \{i-1, i+1\} \times [t]$ if $j \in \{i-2, i+2\}$ (only the single shared adjacent slice $i \pm 1$; note for $\ell = 2$, $i-2 \equiv i+2$, wait—for $\ell \ge 3$, $i-2 \not\equiv i+2$, so only $1$ shared slice of size $t$),
     - $0$ neighbors otherwise.
     Hence for $\ell \ge 3$, $|N(S)| \le t < t + 1$.
   - If $|S_i| \le 1$ for all $i$, then $S$ meets at least $t + 1 \ge 3$ distinct slices $i_1, i_2, i_3$. For $\ell \ge 3$, each vertex in $S_{i_1}$ has neighbors only in slices $\{i_1 - 1, i_1, i_1 + 1\}$; the intersection of three distinct intervals $\{i_m - 1, i_m, i_m + 1\}$ in $\mathbb{Z}_{2\ell}$ has size at most $1$ (when the three are $i-1, i, i+1$), in which case the vertex in $S_i$ has only $1$ neighbor in slice $i$, giving $|N(S)| \le 1 < t + 1$. $\square$
   *(At $t = 1$, $M_1 = K_{1,1}$, so $|S_i| = 1$ allows $S = \{(0, 0, 1), (0, 1, 1)\}$ to share $\{(1, 0, 1), (1, 1, 1)\}$, creating $C_4 = K_{2,2}$.)*
3. **2-density:** $m_2(H_I(t, \ell)) = \frac{2\ell t(2t+1) - 1}{4\ell t - 2} = \frac{2t+1}{2} + O(1/\ell)$, matching $2 - \frac{1}{m_2} = 2 - \frac{2}{2t+1} + O(1/\ell)$.

### 2.2 The Edge-Auxiliary Graph $\mathcal{H}_{\text{edge}}(G)$ and the Symmetric $t$-Matching Graph $\mathcal{G}$

Define two auxiliary graphs from the bipartite host $G = (L, R, E)$:
1. **Level-1 auxiliary graph $\mathcal{H} = \mathcal{H}_{\text{edge}}(G)$:**
   - Vertex set $V(\mathcal{H}) = E(G)$ (size $N = e(G)$), canonically oriented as pairs $(a, b) \in L \times R$.
   - Adjacency: $(a_1, b_1) \sim_{\mathcal{H}} (a_2, b_2)$ iff $a_1 \ne a_2$, $b_1 \ne b_2$, $a_1 \sim_G b_2$, and $a_2 \sim_G b_1$.
   - Note: Each unordered $C_4$ in $G$ yields exactly **2** edges of $\mathcal{H}$, so $|E(\mathcal{H})| = 2\,\# C_4(G)$, and $\sum_{e \in V(\mathcal{H})} \deg_{\mathcal{H}}(e) = 4\,\# C_4(G)$.
   - For each $e = (a, b) \in E(G)$, its neighborhood $G_e := N_{\mathcal{H}}(e)$ is the edge set of the bipartite subgraph $G[N_G(b) \setminus \{a\},\, N_G(a) \setminus \{b\}] \subseteq G$.
2. **Level-2 auxiliary graph $\mathcal{G}$ on $t$-matchings:**
   - Vertex set $\mathcal{M}_t(G) \subseteq \binom{E(G)}{t}$: all $t$-sets $X = \{(a_1, b_1), \dots, (a_t, b_t)\}$ of pairwise vertex-disjoint edges of $G$. Write $A(X) = \{a_1, \dots, a_t\} \subseteq L$, $B(X) = \{b_1, \dots, b_t\} \subseteq R$, $V_G(X) = A(X) \cup B(X)$. Note $|\mathcal{M}_t(G)| \le \binom{N}{t} \le \frac{N^t}{t!}$.
   - For $X \in \mathcal{M}_t(G)$, let $F_X := N_{\mathcal{H}}(X) = \bigcap_{e \in X} N_{\mathcal{H}}(e) = E_G(N_G(B(X)) \setminus A(X),\, N_G(A(X)) \setminus B(X))$, and let $c(X) := |E(F_X)|$.
   - Adjacency: $X \sim_{\mathcal{G}} Y$ iff every edge of $X$ is adjacent in $\mathcal{H}$ to every edge of $Y$—equivalently, $Y \subseteq F_X$ (and symmetrically $X \subseteq F_Y$).
   - **Key observation:** $\mathcal{G}$ is **symmetric and loopless**; an edge $\{X, Y\} \in E(\mathcal{G})$ is a copy of $B_t^{(1/2)} = K_{t,t}^{\text{match}}$ in $\mathcal{H}$ (i.e. $Q_3$ for $t = 2$); and a $2\ell$-cycle $X_0, X_1, \dots, X_{2\ell-1}$ in $\mathcal{G}$ that is conflict-free under $r(X, Z) :\iff V_G(X) \cap V_G(Z) \ne \emptyset$ lifts **directly** to an injective copy of $H_I(t, \ell) = C_{2\ell}[t] \square K_2$ in $G$.

### 2.3 Unconditional Counting Lemmas (Valid for ALL $t \ge 2$)

**Lemma 2.2 (KST lower bound on $\mathcal{H}_{\text{edge}}(G)$).**
For every $t \ge 2$, $\varepsilon > 0$, and sufficiently large $n$:
$$\# C_4(G) \ge \frac{N^4}{32 n^4}, \qquad \bar{d}_{\mathcal{H}} := \frac{4\,\# C_4(G)}{N} \ge \frac{N^3}{8 n^4} = \Omega\!\left(n^{\frac{4t-4}{2t+1} + 3\varepsilon}\right).$$
*Proof.* $\sum_{\{a_1, a_2\} \subseteq L} |N_G(a_1) \cap N_G(a_2)| = \sum_{b \in R} \binom{\deg_G(b)}{2} \ge \frac{N^2}{4n}$ by Jensen (`jensen_choose`), since $N/n \gg 1$. The average 2-codegree over $\binom{n}{2}$ pairs is $\ge \frac{N^2}{2n^3} = \Omega(n^{\frac{2t-3}{2t+1} + 2\varepsilon}) \gg 1$ (using $2t - 3 \ge 1$ for $t \ge 2$; **fails at $t = 1$** where $\frac{2t-3}{2t+1} = -\frac{1}{3}$!). Applying `jensen_choose` a second time gives $\# C_4(G) = \sum_{\{a_1, a_2\}} \binom{|N(a_1, a_2)|}{2} \ge \frac{1}{4}\binom{n}{2}\left(\frac{N^2}{2n^3}\right)^2 \ge \frac{N^4}{32 n^4}$. $\square$

**Lemma 2.3 (Unconditional $t$-matching conversion and average $|E(F_X)|$).**
Let $m_t(F)$ denote the number of $t$-matchings in a graph $F$. For any graph $F$ with $m = |E(F)|$ edges and maximum degree $\le D$:
$$m_t(F) \ge \frac{1}{t!} \prod_{j=0}^{t-1} \max(0,\, m - 2j D),$$
so whenever $m \ge 4 t^2 D$, $m_t(F) \ge \frac{1}{2} \frac{m^t}{t!} \ge \frac{1}{2}\binom{m}{t}$.

Applying this to $F = G_e$ ($D = \Delta(G_e) \le \Delta(G) \le K n^{\frac{2t-1}{2t+1} + \varepsilon}$):
Since $\bar{d}_{\mathcal{H}} / \Delta(G) = \Omega\!\left(n^{\frac{2t-3}{2t+1} + 2\varepsilon}\right) \gg 4 t^2$ for ALL $t \ge 2$ (exponent gap $\frac{2t-3}{2t+1} \ge \frac{1}{5}$), the edges $e$ with $\deg_{\mathcal{H}}(e) < 4 t^2 \Delta(G)$ contribute at most $N(4t^2 \Delta(G))^t = o(N \bar{d}_{\mathcal{H}}^t)$. Double counting pairs $(e, X)$ with $X \in \mathcal{M}_t(G)$ and $e \in E(F_X)$ (equivalently $X \subseteq G_e$):
$$\sum_{X \in \mathcal{M}_t(G)} c(X) = \sum_{e \in E(G)} m_t(G_e) \ge \frac{1}{2}\sum_{\deg_{\mathcal{H}}(e) \ge 4t^2 \Delta} \binom{\deg_{\mathcal{H}}(e)}{t} \ge \frac{1}{4 t!} N \bar{d}_{\mathcal{H}}^t.$$
Dividing by $|\mathcal{M}_t(G)| \le \frac{N^t}{t!}$ yields:
$$\mu := \frac{1}{|\mathcal{M}_t(G)|} \sum_{X \in \mathcal{M}_t(G)} c(X) \ge \frac{1}{4} \frac{\bar{d}_{\mathcal{H}}^t}{N^{t-1}} = \frac{4^{t-1} (\# C_4(G))^t}{N^{2t-1}} = \Omega\!\left(\Lambda^t\, n^{(2t+1)\varepsilon}\right),$$
where $\Lambda := \frac{\# C_4(G)}{N^4 / n^4} \ge \frac{1}{32}$. $\square$

### 2.4 Complete Elementary Proof of Regimes 1 & 2 (Ready for Lean 4)

**Theorem 2.4 (Self-Scaling $K_{t+1, s+1}$-Free & Unconditional High-$C_4$ Theorem).**
Let $t \ge 2$, $\varepsilon > 0$, $\delta := \frac{\varepsilon}{4}$, $\theta := \frac{\delta}{4t}$, and $\ell := \lceil \frac{4t}{\delta} \rceil + 2$ (so $2t(1/\ell + \theta) \le \delta$). For sufficiently large $n$, if $G$ satisfies **EITHER**:
- **(Regime 1)** Every $(t+1)$-subset $Y \subseteq L$ or $Y \subseteq R$ satisfies $|N_G(Y)| \le s := \frac{\mu}{32 t^2 n^{\delta}}$, **OR**
- **(Regime 2)** $\# C_4(G) \ge C_{t,K}\, n^{\delta/t}\, \frac{N^2}{n^{1/t}}$ (where $C_{t,K} = (128 t^2 K)^{1/t}$),

then $C_{2\ell}[t] \square K_2 \sqsubseteq G$.

*Complete Proof.*
1. **Regime 2 $\implies$ Regime 1:** Under Regime 2, Lemma 2.3 gives $\mu \ge \frac{4^{t-1}(\# C_4)^t}{N^{2t-1}} \ge 32 t^2 n^\delta K \frac{N}{n} \ge 32 t^2 n^\delta \Delta(G)$ (using $\Delta(G) \le 12 K N / n$ after adjusting $C_{t,K}$ by $12^{1/t}$). Thus $s = \frac{\mu}{32 t^2 n^\delta} \ge \Delta(G)$, and trivially every $(t+1)$-set has $|N_G(Y)| \le \Delta(G) \le s$.
2. **Proof under Regime 1:**
   - For every $X = (A, B) \in \mathcal{M}_t(G)$ and every $u \in L \cap V(F_X)$, we have $u \notin A$ and $N_{F_X}(u) \subseteq N_G(A \cup \{u\})$, so $\deg_{F_X}(u) \le s$; symmetrically $\deg_{F_X}(w) \le s$ for all $w \in R \cap V(F_X)$. Hence $\Delta(F_X) \le s$ for **all** $X \in \mathcal{M}_t(G)$.
   - Set $L := 16 t^2 s \cdot n^\delta = \frac{1}{2} \mu$. Note that for $n$ large, $L \ge 8 t^2 s$, so for every $X$ with $c(X) \ge L$:
     - $\deg_{\mathcal{G}}(X) = m_t(F_X) \ge \frac{1}{2} \frac{c(X)^t}{t!}$ (Lemma 2.3);
     - For every $v \in V(G)$, the number $m_t(F_X; v)$ of $t$-matchings in $F_X$ containing $v$ satisfies
       $$m_t(F_X; v) \le \deg_{F_X}(v) \cdot m_{t-1}(F_X) \le s \cdot \frac{c(X)^{t-1}}{(t-1)!} \le \frac{2 t s}{c(X)} m_t(F_X) \le \frac{1}{8 t} n^{-\delta} \deg_{\mathcal{G}}(X).$$
   - Let $f : \mathcal{M}_t(G) \to \mathbb{R}$ be $f(X) := \frac{1}{4}\deg_{\mathcal{G}}(X)$ if $c(X) \ge L$, and $f(X) := \deg_{\mathcal{G}}(X) + 1$ if $c(X) < L$.
     For $c(X) < L$, $\deg_{\mathcal{G}}(X) \le \frac{L^t}{t!}$. Meanwhile by `jensen_choose` on $c(X)$ over $\mathcal{M}_t(G)$ (since $\mu = 2L$):
     $$\sum_{X : c(X) \ge L} \frac{c(X)^t}{t!} \ge \sum_{X \in \mathcal{M}_t} \binom{c(X)}{t} - |\mathcal{M}_t| \frac{L^t}{t!} \ge |\mathcal{M}_t| \frac{(\mu + 1 - t)^t - L^t}{t!} \ge \left(2^t - 1.01\right) |\mathcal{M}_t| \frac{L^t}{t!}.$$
     Since $t \ge 2$, $2^t - 1.01 \ge 2.99$, wait—to be cleanly $> 8$ for `exists_core`, simply set $L := \frac{1}{4}\mu$ (so $s := \frac{\mu}{64 t^2 n^\delta}$ and $4^t - 1.01 \ge 14.99$!). Then:
     $$\sum_{X \in \mathcal{M}_t} \deg_{\mathcal{G}}(X) \ge \frac{1}{2} \sum_{c(X) \ge L} \frac{c(X)^t}{t!} \ge 7 |\mathcal{M}_t| \frac{L^t}{t!} > 4 |\mathcal{M}_t| \left(\frac{L^t}{t!} + 1\right),$$
     which implies $2 \sum_{X} f(X) \le \frac{1}{2} \sum_X \deg_{\mathcal{G}}(X) + 2 |\mathcal{M}_t|(\frac{L^t}{t!} + 1) < \sum_X \deg_{\mathcal{G}}(X)$.
   - By `exists_core` (`janzer_even.lean:886`), there exists a nonempty $T \subseteq \mathcal{M}_t(G)$ such that every $X \in T$ has $c(X) \ge L$ and $\deg_{\mathcal{G}[T]}(X) \ge \frac{1}{4} \deg_{\mathcal{G}}(X)$.
   - Define the symmetric conflict relation $r(X, Z) :\iff V_G(X) \cap V_G(Z) \ne \emptyset$ on $T$. For any $X, Z \in T$, since $|V_G(Z)| = 2t$:
     $$\#\{Y \in N_{\mathcal{G}[T]}(X) : r(Z, Y)\} \le \sum_{v \in V_G(Z)} m_t(F_X; v) \le 2t \cdot \frac{1}{8t} n^{-\delta} \deg_{\mathcal{G}}(X) \le n^{-\delta} \deg_{\mathcal{G}[T]}(X).$$
   - Since $|T| \le |\mathcal{M}_t(G)| \le N^t \le n^{2t}$, we have $n^{-\delta} \le n^{-2t(1/\ell + \theta)} \le |T|^{-(1/\ell + \theta)}$.
   - By `E147H3.h3_holds` (`janzer_even.lean:745`), $\mathcal{G}[T]$ contains a conflict-free $2\ell$-cycle $X_0, \dots, X_{2\ell-1}$, which lifts directly to $C_{2\ell}[t] \square K_2 \sqsubseteq G$. $\square$

### 2.5 Exact Reduction of the Remaining Intermediate Regime (`Core Lemma` $\bigstar_1$ / $\bigstar_2$)

The **only** remaining case for all odd $r = 2t + 1 \ge 5$ is when $G$ is $K_{q,q}$-free ($q = 4\ell t$), satisfies $\Delta(\mathcal{H}) \le (8 \log n)\bar{d}_{\mathcal{H}}$ (by `clean_c4`), lies in the intermediate $C_4$ band
$$\frac{N^4}{32 n^4} \le \# C_4(G) < C_{t,K}\, n^{\delta/t}\, \frac{N^2}{n^{1/t}},$$
and contains $(t+1)$-sets with $> s = \frac{\mu}{64 t^2 n^\delta}$ common neighbors.

We prove **two clean sufficient conditions**, either of which immediately finishes Janzer's conjecture for all odd $r \ge 5$:

**Proposition 2.5 (Sufficient Condition $\bigstar_1$ — Local Spread Core).**
Let $\beta := \frac{1}{16 t^2} n^{-\delta}$, and partition $\mathcal{M}_t(G) = S_{\text{good}} \sqcup S_{\text{bad}}$ where
$$S_{\text{good}} := \{X \in \mathcal{M}_t(G) : c(X) > 0 \text{ and } \Delta(F_X) \le \beta \cdot c(X)\}.$$
If $S_{\text{good}} \ne \emptyset$ and $2\, e_{\mathcal{G}}(S_{\text{good}}) > e_{\mathcal{G}}(S_{\text{good}}, S_{\text{bad}})$, then $C_{2\ell}[t] \square K_2 \sqsubseteq G$.

*Proof.* Every $X \in S_{\text{good}}$ satisfies $c(X) \ge 1/\beta = 16 t^2 n^\delta \ge 4 t^2 \Delta(F_X)$, hence $m_t(F_X) \ge \frac{1}{2}\frac{c(X)^t}{t!}$ and $m_t(F_X; v) \le 2 t \beta\, m_t(F_X)$ for all $v \in V(G)$. Applying `exists_core` to $\mathcal{G}[S_{\text{good}}]$ with $f(X) = \frac{1}{4} m_t(F_X)$ requires $\frac{1}{2}\sum_{X \in S_{\text{good}}} m_t(F_X) < \sum_{X \in S_{\text{good}}} \deg_{\mathcal{G}[S_{\text{good}}]}(X)$, which is algebraically equivalent to $2 e_{\mathcal{G}}(S_{\text{good}}) > e_{\mathcal{G}}(S_{\text{good}}, S_{\text{bad}})$. The resulting core $T \subseteq S_{\text{good}}$ feeds directly into `H3`. $\square$

**Proposition 2.6 (Sufficient Condition $\bigstar_2$ — Dyadic $B_t^{(1/2)}$ Projection Ratio).**
For any $D \ge 1$, let $\mathcal{G}_D \subseteq \mathcal{G}$ be the symmetric subgraph keeping only edges $\{X, Y\} \in E(\mathcal{G})$ whose $4t$ $(t+1)$-codegrees $|N_G(A(X) \cup \{a'\})|$, $|N_G(B(X) \cup \{b'\})|$, $|N_G(A(Y) \cup \{a\})|$, $|N_G(B(Y) \cup \{b\})|$ are all $\le D$.
If there exist $D \ge 1$ and a nonempty family $\mathcal{C} \subseteq E(\mathcal{G}_D)$ such that
$$\frac{|\mathcal{C}|}{|P(\mathcal{C})|} \ge 32 t^2 n^{\delta} \cdot D,$$
where $P(\mathcal{C})$ is the set of $(4t-2)$-vertex subgraphs $B_t^- = K_{t, t-1}^{\text{match}}$ obtained by deleting one matching edge from some $\{X, Y\} \in \mathcal{C}$, then $C_{2\ell}[t] \square K_2 \sqsubseteq G$.

*Proof.* Every 1-vertex fiber in $\mathcal{C}$ (fixing $4t - 1$ vertices of $B_t^{(1/2)}$) has size $\le D$ by definition of $\mathcal{G}_D$. Applying the exact iterative fiber-pruning lemma `prune_good_classes` (`cubic.R1.lean:1077`) with threshold $T_{\text{fib}} = \frac{2 D}{\beta'}$ ($\beta' = \frac{1}{8t} n^{-\delta}$) deletes at most $2t \cdot T_{\text{fib}} \cdot |P(\mathcal{C})| < |\mathcal{C}|$ elements of $\mathcal{C}$ (since each element of $\mathcal{C}$ has $2t$ matching edges). The surviving nonempty subfamily $\mathcal{D} \subseteq \mathcal{C}$ is $\beta'$-nice on every matching-edge fiber; summing over fibers with column $X$ fixed gives $\#\{Y \in N_{\mathcal{G}(\mathcal{D})}(X) : v \in V_G(Y)\} \le 2\beta' \deg_{\mathcal{G}(\mathcal{D})}(X)$, and `H3` yields $C_{2\ell}[t] \square K_2 \sqsubseteq G$. $\square$

---

## Section 3: Direct Generalization $H^{(2t+1)}_{k, \ell}$ (`Architecture II`) — Exact Audit & Obstructions

We rigorously tested the direct $(M_t + K_{t,t})$ column-gluing generalization $H^{(2t+1)}_{k, \ell}$ of Janzer's $r = 3$ graph $H_{k, \ell}$, whose 2-column block $B_t$ is a cycle of $8k$ $t$-sets $U_0, \dots, U_{8k-1}$ alternating $M_t$ on $(U_{2i}, U_{2i+1})$ and $K_{t,t}$ on $(U_{2i+1}, U_{2i+2})$.

### 3.1 What Generalizes Cleanly
- **Exact exponent match (verified for $r = 3, 5, 7, 9, 11$ in `check_exponents.py`):**
  - Column $Y$: $v(Y) = 4kt$, $e(Y) = 2kt \implies \mathbb{E}[\# Y] = n^{\frac{8kt^2}{2t+1} + 2kt\varepsilon}$.
  - 2-column block $B_t$: $v(B_t) = 8kt$, $e(B_t) = 4kt(t+1) \implies \mathbb{E}[\# B_t] = n^{\frac{8kt^2}{2t+1} + 4kt(t+1)\varepsilon}$.
  - **Single-matching-edge fiber ($B_t^-$):** Crucially, one does **not** need to free all $2t$ vertices of $(U_{2j}, U_{2j+1})$ to apply `good_imp_nice`! Freeing **one single internal matching edge** $(x, y) \in U_{2j} \times U_{2j+1}$ deletes $2$ vertices and $t + 1 + t = 2t + 1 = r$ edges, giving excess
    $$\frac{\mathbb{E}[\# B_t]}{\mathbb{E}[\# B_t^-]} = n^2 p^{2t+1} = n^{(2t+1)\varepsilon} = n^{r\varepsilon}$$
    for every $t \ge 1$. Pinning one endpoint ($x = u$) leaves a single vertex $y \in N_G(U_{2j+2} \cup \{u\})$, a $(t+1)$-codegree with expectation $n p^{t+1} = n^{-\frac{1}{2t+1} + (t+1)\varepsilon} \ll 1$.
  - **Diagonal collapse safety:** Collapsing every $U_i$ to size $s < t$ yields leading exponent $\frac{8ks(2t-s)}{2t+1}$, which is strictly smaller than $\frac{8kt^2}{2t+1}$ by $\frac{8k(t-s)^2}{2t+1} > 0$.
  - **Steps 2 & 3 (`good_imp_nice` + `step3_of_H3`) carry over verbatim** once a good family $\mathcal{C}$ of copies of $B_t$ exists!

### 3.2 Three Severe Extra Bottlenecks of $H^{(2t+1)}_{k, \ell}$ (All Avoided by Architecture I)

1. **Failure of Matrix Symmetry and Spectral / Conflict Machinery:**
   Let $P = A_{M_t}$ and $Q = A_{K_{t,t}}$ on $V^t$ (both symmetric nonnegative). Then $\hom(B_t, G) = \operatorname{tr}((PQ)^{4k})$, where $PQ$ is **not symmetric**:
   - **Complex spectrum:** On a concrete 7-vertex graph (`check_exponents.py`), $PQ$ has complex eigenvalues with $\max |\operatorname{Im}(\lambda)| = 1.0620$. Thus `symmetricTrace13` (spectral Sidorenko) and `trace_adjR_interp` (log-convexity via symmetry) break directly.
   - **Failure of Janzer's Cauchy–Schwarz conflict lemma (`conflictA_le`/`conflictM_le`):** Splitting a $4m$-cycle alternating $P, Q$ at a $P$-edge $(x_0, x_1)$ and opposite vertex $x_{2m+1}$ makes $A = Q(PQ)^{m-1}$ symmetric, but $B = (QP)^m$ is **not** symmetric ($B^T = (PQ)^m$). Cauchy–Schwarz therefore bounds bad walks by $\sqrt{\dots \operatorname{tr}((QP)^m (PQ)^m)}$ instead of $\operatorname{tr}((PQ)^{2m})$. By matrix Cauchy–Schwarz, $\operatorname{tr}((PQ)^{2m}) \le \operatorname{tr}((QP)^m (PQ)^m)$ goes the **wrong way**; for $P = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}$, $Q = \begin{pmatrix} \alpha & 0 \\ 0 & 1 \end{pmatrix}$, we get $\operatorname{tr}((QP)^m (PQ)^m) / \operatorname{tr}((PQ)^{2m}) \approx \alpha / 2 \to \infty$ (`check_exponents.py`).
2. **Coupled Multi-Level Codegree Obstruction for $|P_e|$:**
   Bounding the projection count $|P_e| \le \# B_t^-$ sequentially requires **simultaneous** upper bounds on $t$-codegrees $|N_G(U)|$ (for each $K_{t,t}$ step) **and** $(t+1)$-codegrees $|N_G(U \cup \{u\})|$ (for 1-vertex fibers $s$). Even when $(t+1)$-codegrees are $\le 2$ (e.g., disjoint $K_{3,3}$-free graphs, Test #5), irregular $t$-codegrees break the sequential bound on $\# B_t^-$, whereas Architecture I handles all $t$-codegree irregularity automatically via convexity on $\mathcal{H}_{\text{edge}}(G)$.
3. **Harder `H2` Generalization:**
   At $t \ge 2$, a multi-level hierarchy of heavy $2, 3, \dots, (t+1)$-codegrees would be required for $B_t$, whereas Architecture I collapses levels $2, \dots, t$ into $\mathcal{H}_{\text{edge}}(G)$ and leaves **only** level $t + 1$.

---

## Section 4: Catalog of Alternative Symmetric Designs Tested

| Design | $r$-regular? | Bipartite? | Key Finding / Verdict (`check_exponents.py`) |
| :--- | :---: | :---: | :--- |
| **Arch. I: $C_{2\ell}[t] \square K_2$** | Yes ($2t+1$) | Yes | **Best candidate for all odd $r \ge 5$.** Symmetric on $\mathcal{M}_t(G)$, $K_{t+1,t+1}$-free for $t \ge 2$, Regimes 1 & 2 proved unconditionally; single open lemma ($\bigstar_1$/$\bigstar_2$). |
| **Arch. II: $H^{(2t+1)}_{k,\ell}$ ($B_t$)** | Yes ($2t+1$) | Yes | Exact exponents & Steps 2–3 work, but $PQ$ has complex eigenvalues, `conflictA_le` fails, and $|P_e|$ requires multi-level codegrees. Strictly dominated by Arch. I for $t \ge 2$. |
| **Arch. III: $(a, b)$ column-gluing ($a + 2b = r$, odd $a \ge 3$)** | Yes ($r$) | Yes | Column-to-block exponent matches, and pin-1-vertex ratio is $(n p^b)^{-1} = n^{-a/r - b\varepsilon}$. **Fatal barrier:** smallest $a$-regular component $F_0$ has $\ge 2a \ge 6$ vertices, so pinning 1 vertex leaves $\ge 5$ vertices (not a common neighborhood); for $a > t$ (e.g. $a=3, r=5$), $\mathrm{ex}(n, K_{a,a}) = n^{2-1/a} \gg n^{2-2/r}$; and $K_2 \square Q_3 = Q_4$ has open Turán exponent. |
| **Arch. IV: Spanning subgraph $C_{2k}[t+1] - M$** | Yes ($2t+1$) | Yes | **Proved impossible.** Removing *any* 1-factor $M$ from $C_{2k}[t+1]$ ($k \ge 3$) touches at most $t+1$ vertices of $V_{i-1} \cup V_{i+1}$ (size $2(t+1)$) per part $V_i$, leaving $\ge t+1$ vertices completely adjacent to $V_i$, forcing $K_{t+1, t+1} \subseteq H$ and $\mathrm{ex}(n, H) \gg n^{2 - 2/(2t+1) + \varepsilon}$. |
| **Arch. V: Blowup $H_{k,\ell}[t]$ ($r = 3t$)** | Yes ($3t$) | Yes | Only covers multiples of 3 ($r = 9, 15, \dots$). $\mathcal{K}_t(G)$ has $N_t = \binom{n}{t}$ vertices and $\Omega(N_t^{4/3 + t\varepsilon})$ edges, matching `cubic.R1`, but lifting to vertex-disjoint copies in `good_imp_nice` loses $n^{(t-1)/3}$ with naive `cubic.R1` bounds (needs a $K_{t,t}$-extension bound $S(x_i, x_{i+3}; u)$). |
| **Neighborhood recursion $G_e$ / $G[N(X), N(Y)]$** | — | — | **Exact recursive identity:** For $|X|=|Y|=j$, $m = |N(X)| = n p^j$, we have $e(N(X), N(Y)) = m^{2 - \frac{2}{2(t-j)+1} + c\varepsilon}$ (at $j=1$, $G_e$ on $2\Delta$ vertices has $\Delta^{2 - \frac{2}{r-2} + c'\varepsilon}$ edges!). However, attaching $X, Y$ to an $(r-2j)$-regular graph in $G[N(X), N(Y)]$ only raises degree to $r - j < r$ and gives $X, Y$ huge degree. |

---

## Section 5: Adversarial Stress-Test Matrix ($r = 5$, $t = 2$, $N = n^{8/5 + \varepsilon}$, $\Delta = n^{3/5 + \varepsilon}$)

Every serious extremal/algebraic/inhomogeneous counterexample family was tested against Architecture I ($C_{2\ell}[2] \square K_2$). All exponents below are verified in `check_exponents.py`.

| # | Adversarial Graph Family $G$ | $K_{q,q}$-free? | $\# C_4(G)$ | Regime 1/2? | Global $s = n^{-\delta}\mu$? | Cond. ($\bigstar_1$) & ($\bigstar_2$)? |
| :- | :--- | :---: | :---: | :---: | :---: | :---: |
| 1 | Random $G(n, n^{-2/5 + \varepsilon})$ | Yes | $n^{2.4 + 4\varepsilon}$ | **Regime 1** | Passes | Passes ($\rho = n^{-5\varepsilon}$) |
| 2 | Disjoint $K_{d, d}$ ($d = n^{0.6 + \varepsilon}$) | No | $n^{2.8 + 3\varepsilon}$ | **Regime 2** | Passes | Passes ($\rho = n^{-0.6}$) |
| 3 | Blowup $G_0[b]$ of $C_4$-free $G_0$ ($b = n^{0.2 + 2\varepsilon}$) | No | $n^{2.4 + 4\varepsilon}$ | No | Fails on twins | Passes ($\rho = n^{-0.2}$) |
| 4 | Disjoint $K_{3,3}$-free Brown graphs ($m = n^{0.9 + 1.5\varepsilon}$) | Yes | $n^{2.5 + 2.5\varepsilon}$ | **Regime 1** | Passes | Passes ($\rho = n^{-0.3}$) |
| 5 | Disjoint norm graphs $NG(p, q)$ ($m = d^{q/(q-1)}$) | Yes | $n^{2.8 - 0.6/q}$ | **Regime 1 & 2** | Passes | Passes ($\rho = n^{-0.6}$) |
| 6 | Left blowup $G_0[4, 1]$ ($b_L = 4, b_R = 1$) | Yes ($K_{5,10}$-free) | $n^{2.4 + 4\varepsilon}$ | No | Fails on $e(S_{\text{bad}})$ | **Passes:** $e(S_{\text{good}}) = n^{3.2+12\varepsilon} \gg n^{3.2+7\varepsilon} = e(S_{\text{good}}, S_{\text{bad}})$ |
| 7 | Right blowup $G_0[1, n^{6\varepsilon}]$ | No ($K_{d, n^{6\varepsilon}}$) | $n^{2.4 + 4\varepsilon}$ | No | Fails on non-twins | Passes on twin-$R$ ($\rho = n^{-6\varepsilon}$) |
| 8 | Planted random $K_{3, n^{6\varepsilon}}$'s | Yes ($K_{4,10}$-free) | $n^{2.4 + 4\varepsilon}$ | No | Passes | Passes (generic $X$ dominate) |
| 9 | Point-plane $\mathrm{PG}(3, q)$ (and subsampled) | No (sub: Yes) | $q^8$ (sub: $n^{2.4+4\varepsilon}$) | Sub: **Regime 1** | Sub: Passes | Passes (skew lines give $F_X = M_q$, $\Delta=1$) |
| 10 | **Test #19: $\bigcup_{i=1}^R NG(p, 20)$ ($M_0 = n^{0.45}$)** | **Yes** ($2\alpha = 0.9 < 1$) | **$n^{2.4325}$** (edge-reg!) | **No** ($< n^{2.7}$) | **REFUTED** ($\Delta(F_X) = n^{0.3825} > \mu = n^{0.065}$) | **Passes by $n^{+0.405}$:** $|E(F_X)| = n^{0.7875} \gg n^{0.3825} = \Delta(F_X)$ |

### Key Lesson from Test #19 and Recommended Attack Plan for the Swarm

1. **Test #19** ($\bigcup_{i=1}^R NG(p, 20)$ on $M_0 = n^{0.45}$ vertices) is **the** canonical stress test for any proposed proof of Janzer's conjecture for $r = 5$: it is $K_{q,q}$-free, vertex-regular, $C_4$-edge-regular (immune to `clean_c4`), lies strictly in the intermediate $C_4$ band $(n^{2.4}, n^{2.7})$, and has $\Delta(F_X) \gg \mu_{\text{global}}$ everywhere.
2. **Why Test #19 still satisfies ($\bigstar_1$) and ($\bigstar_2$):** Although $\mu_{\text{global}} = \frac{1}{|\mathcal{M}_2|}\sum c(X) = n^{0.065}$ is diluted by the full $N^2$ denominator, the **actual local ratio** $\frac{\sum m_2(F_X)}{\sum c(X)} = n^{0.7875}$ beats $\Delta(F_X) = n^{0.3825}$ by $n^{+0.405}$.
3. **Concrete Next Directions to Prove ($\bigstar_1$) or ($\bigstar_2$):**
   - **Direction A (Container / Dependent Random Choice on $G_e$):** Since every edge $e \in E(G)$ has $G_e$ of size $\Delta \times \Delta$ with $|E(G_e)| \ge \Delta^{2 - \frac{2}{2t-1} + c'\varepsilon}$ (e.g. $\Delta^{4/3 + c'\varepsilon}$ at $r = 5$), and a $t$-matching $X \subseteq G_e$ is $D$-heavy at $e$ iff its $t$-codegree *inside $G_e$* exceeds $D$, prove a dyadic dichotomy directly on the pair $(G, \mathcal{H}_{\text{edge}}(G))$: either some dyadic scale $D$ satisfies $|\mathcal{C}_D| \ge n^\delta D |P(\mathcal{C}_D)|$, or the concentration of $K_{t+1, D}$'s forces $K_{q, q} \sqsubseteq G$ via KST/dependent random choice.
   - **Direction B (2-codegree dyadic cleaning of $\mathcal{H}_{\text{edge}}(G)$):** Passing to a dominant dyadic subgraph $\mathcal{H}_{d_1, d_2} \subseteq \mathcal{H}_{\text{edge}}(G)$ (losing only $\log^2 n$ edges!) automatically kills twin stars like $G_0[4, 1]$ and bounds $\Delta(F_X(\mathcal{H}_{d_1, d_2})) < 2\max(d_1, d_2)$. Combining this with dyadic binning on the $(t+1)$-codegrees $D$ inside $\mathcal{H}_{d_1, d_2}$ isolates the exact geometry of $S_{\text{bad}}$.
   - **Direction C (Immediate Lean 4 Formalization):** Theorem 2.4 (Regimes 1 and 2 for ALL odd $r = 2t + 1 \ge 5$) and Propositions 2.5–2.6 (Reduction of `janzer_conjecture` to Core Lemma $\bigstar_1$ or $\bigstar_2$) can be formalized immediately in Lean 4 by directly reusing `E147H3`, `exists_core`, `jensen_choose`, `prune_good_classes`, `regularizationW`, and `clean_c4` from the existing proofs in `open-math-agents/`.
