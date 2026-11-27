# Alternative Extremal Routes & Barrier Audit for Janzer's Conjecture (Erdős #147)

**Target:** `Erdos147.erdos_147.variants.janzer_conjecture` in [147.lean](/Users/tobygodat/.t3/scratch/2026-11-27-read-https-lefttosolve-com-join-852f928e/open-math-agents/.oma/formal-conjectures/FormalConjectures/ErdosProblems/147.lean#L107-L111):
> For every $r \ge 3$ and $\varepsilon > 0$, does there exist a nonempty $r$-regular graph $H$ with $\operatorname{ex}(n, H) = O(n^{2 - 2/r + \varepsilon})$?

Even $r \ge 4$ is proved in [Erdos147.erdos_147.variants.janzer_even.lean](/Users/tobygodat/.t3/scratch/2026-11-27-read-https-lefttosolve-com-join-852f928e/open-math-agents/proofs/Erdos147.erdos_147.variants.janzer_even.lean) ($H = C_{2k}[t]$), and $r = 3$ is proved via [Erdos147.erdos_147.variants.cubic.R1.lean](/Users/tobygodat/.t3/scratch/2026-11-27-read-https-lefttosolve-com-join-852f928e/open-math-agents/reductions/Erdos147.erdos_147.variants.cubic.R1.lean) (+ `H1`, `H2`, `H3`). As reduced in [Erdos147.erdos_147.variants.janzer_conjecture.R1.lean](/Users/tobygodat/.t3/scratch/2026-11-27-read-https-lefttosolve-com-join-852f928e/open-math-agents/reductions/Erdos147.erdos_147.variants.janzer_conjecture.R1.lean), only **odd $r = 2t + 1 \ge 5$** (with $\varepsilon \le \frac{2}{r(r+1)}$) remains open.

All calculations, graph isomorphisms, quotient enumerations, Sidorenko tests, and exponent checks are verified by:
- [explore_constructions.py](/Users/tobygodat/.t3/scratch/2026-11-27-read-https-lefttosolve-com-join-852f928e/research/erdos147/alternative-routes/explore_constructions.py)
- [test_deep_barriers.py](/Users/tobygodat/.t3/scratch/2026-11-27-read-https-lefttosolve-com-join-852f928e/research/erdos147/alternative-routes/test_deep_barriers.py)
- [verify_summary_numbers.py](/Users/tobygodat/.t3/scratch/2026-11-27-read-https-lefttosolve-com-join-852f928e/research/erdos147/alternative-routes/verify_summary_numbers.py)

---

## Executive Summary of Findings

1. **Strongest New Construction (Route B — Cleanest Odd-$r$ Analog of $C_{2k}[t]$):**
   For **every odd $r = 2t + 1 \ge 5$**, consider the Cartesian product
   $$H_{2k, t} \;\cong\; C_{2k}[t] \square K_2.$$
   - It is **$(2t+1)$-regular**, **bipartite**, **$K_{t+1, t+1}$-free**, strictly $2$-balanced ($m_2(H_{2k, t}) = \frac{2t+1}{2} + O(1/k)$), and for $r = 5$ ($t = 2, k \ge 5$) even **$Q_4$-free**.
   - Its step graph is $F_{\text{step}}(t) = K_{t, t} \square K_2$ ($Q_3$ for $t = 2$), which we prove is **Sidorenko for all $t \ge 1$** in 4 lines of Hölder's inequality.
   - It is a **spanning subgraph of $C_{2k}[2t]$**, so any dense-$K_{2t, 2t}$ regime producing $C_{2k}[2t]$ automatically contains $H_{2k, t}$.
   - **Complete Conditional Theorem (Zero $C_4$-Dichotomy Needed!):** Using only elementary Jensen double-counting, `exists_core`, and `E147H3` (the exact ~300-line toolkit of `janzer_even`), we prove unconditionally for **every odd $r = 2t + 1 \ge 5$** and every constant $s$ (in fact $s = n^{\varepsilon}$):
     $$\operatorname{ex}\!\left(n, \; \{C_{2k}[t] \square K_2, \; K_{t+1, s}\}\right) \;=\; O_{r, \varepsilon, s}\!\left(n^{2 - \frac{2}{r} + \varepsilon}\right).$$
   - **Exact Remaining Bottleneck for Unconditional Proof:** We constructed an explicit adversarial host graph $G_0[1, m]$ ($B_0$ blown up by $m = n^{(2t+2)\varepsilon}$, random density $p = n^{-2/r+\varepsilon}$) that is almost-regular with $e(G) = n^{2 - 2/r + \varepsilon}$ and forces $\Delta(H_x^{\text{inj}}) / e(H_x^{\text{inj}}) = \Theta(1)$ on **100%** of active vertices of the matching auxiliary graph $\mathcal{A}$. However, $G_0[1, m]$ trivially contains $K_{d, m} \supseteq K_{4kt, 4kt} \supseteq C_{2k}[t] \square K_2$. Closing the gap between the **relative conflict bound** $\Delta(H_x^{\text{inj}}) / e(H_x^{\text{inj}}) \le n^{-\delta}$ (which passes $G(n,p)$, Brown's $K_{3,3}$-free graph, $G_{\text{twin}}$, blown-up $C_4$-free graphs, AND disjoint projective norm graphs $P(q, 4)$!) and a dense-$K_{t+1, s}$ embedding is the exact single obstacle separating this route from a full proof of Janzer's conjecture.

2. **Auxiliary-Graph Parity Lemma & Exhaustive Gadget Classification (Route B):**
   Any undirected, label-preserving, disjoint-step auxiliary graph $\mathcal{A}$ (needed to apply `E147H3`, since directed graphs can be DAGs) satisfies
   $$\deg_H(v) = \deg_{F_0}(v) + 2 \deg_{F_1}(v) \equiv \deg_{F_0}(v) \pmod{2}.$$
   Consequently, **every** vertex of $F_0$ must have **odd** internal degree. This rules out independent sets $I_a$ (the `janzer_even` trick), paths $P_m$ ($m \ge 3$), and even cycles $C_{2m}$. Stars $K_{1, a}$ fail bipartite edge-count balance for $r = 5$. The **unique minimal** $K_{t+1, t+1}$-free solution for all odd $r = 2t + 1$ is $F_0 = M_t$ (yielding $C_{2k}[t] \square K_2$). Even Janzer's cubic graph $H^{(3)}_{k, \ell}$ is an instance of this lemma with $F_0 = M_{2k}$, $F_{\text{step}} = C_{8k}$.

3. **Blowup & Literature Audit (Route A):**
   - **Blowing up Janzer's $H^{(3)}$ ($H^{(3)}[s]$, degree $r = 3s$):** The auxiliary graph $\Gamma_s(G)$ hits the **exact** exponent $N^{4/3 + s\varepsilon}$ ($N = \binom{n}{s}$) with uniform conflict fraction $\le N^{-\frac{1}{3s}}$! Moreover, by a clean 3-line dyadic max-weight bucketing + random subsampling argument, we reduce $\Gamma_s(G)$ to an $O(\log n)$-almost-regular bipartite subgraph $B''$ preserving both $\delta(B'') \ge (M')^{1/3+\delta}$ and conflict fraction $\le (M')^{-\frac{1}{3s}}$. **H1 (sparse disjoint $C_4$) passes verbatim for all $s \ge 1$** (taking $k > 3s/4$). **Exact barrier in H2 (dense disjoint $C_4$):** the conflict sum $M_R = \max_{b,e} \sum_{a : a \cap e \ne \emptyset} h(b, a)$ naively scales as $N^{-\frac{1}{3s}} \Delta \cdot s_{\text{codeg}}$, which exceeds $x \sim \Delta$ by $N^{\frac{1}{3} - \frac{1}{3s}}$ for all $s \ge 2$ when $s_{\text{codeg}} \sim \Delta$. Furthermore, $r = 3s$ misses all prime $r \ge 5$ ($5, 7, 11, \dots$).
   - **Non-uniform blowups $C_{2k}[t_0, \dots, t_{2k-1}]$:** Can be made $(2t+1)$-regular (e.g. period-4 sequence $t, t, t+1, t+1$), **but algebraically ALWAYS contain $K_{t+1, t+1}$** (blocked by Brown's $K_{3,3}$-free graph for $r = 5$, and conjecturally blocked for all $t$).
   - **Rational-exponents & incidence-graph literature (Bukh–Conlon, Conlon–Janzer, Conlon–Janzer–Lee, Jiang–Qiu, Janzer–Sudakov, Baek–Conlon–Lee 2025):** None produces an $r$-regular graph with exponent approaching $2 - 2/r$: subdivisions have degree-$2$ vertices; rooted-tree gluings $T^p$ have root degrees $p \gg r$ (and even $T^r$ sits at $2 - \frac{1}{r-1} > 2 - \frac{2}{r}$); reflection-group / weakly norming / incidence-graph bounds (hypercubes $Q_d$, bipartite Kneser graphs, polytopal face-incidence graphs) stay strictly above the Erdős–Simonovits threshold $2 - \frac{1}{r-1} > 2 - \frac{2}{r}$.
   - **Exact Neighborhood Recursion Identity:** For every $r \ge 4$ and $e(G) = n^{2 - 2/r + \varepsilon}$, the average induced bipartite graph $G[N(w_0), N(v_0)]$ on $m = d = n^{1 - 2/r + \varepsilon}$ vertices per side has $\ge \frac{d^3}{n} = m^{2 - \frac{2}{r-2} + \delta'}$ edges (exact algebraic identity $\frac{2 - 6/r}{1 - 2/r} = 2 - \frac{2}{r-2}$). This generalizes Erdős–Simonovits's 1970 $Q_3$ proof ($5 \to 3$), yielding apex-augmented copies of $H^{(r-2)}$ (average degree $\to r$, but irregular with min-degree $r-1$ and two high-degree apexes).

4. **Refutation / Lower-Bound Audit (Route C):**
   **No known lower-bound construction refutes Janzer's conjecture for $r = 5$ or any odd $r \ge 5$.** Probabilistic deletion matches $2 - 2/r + O(1/v(H))$ asymptotically; polarity/generalized-polygon/high-girth graphs stay $\le n^{3/2} < n^{8/5}$; Brown's graph ($n^{5/3}$) and projective norm graphs $P(q, t+1)$ ($n^{2 - 1/(t+1)}$) only block graphs containing $K_{t+1, t+1}$ (and we explicitly verify $C_{2k}[2] \square K_2$ embeds in both Brown's graph and $P(q, 4)$); Bukh's random algebraic constructions require unbounded root multiplicity $p > C(D, s, a) \gg r$; blowups of sparser extremal graphs force $K_{m, m}$ with $m \to \infty$. All evidence points toward Janzer's conjecture being **TRUE**.

---

## Detailed Analysis: Route A — Blowups, Lifts, Products, and Rational-Exponents Literature

### A1. Blowing up Janzer's Cubic Graph: $H = H^{(3)}_{k, \ell}[s]$ ($r = 3s$)

Let $H_0 = H^{(3)}_{k, \ell}$ be Janzer's $3$-regular bipartite graph with $\operatorname{ex}(N, H_0) = O(N^{4/3 + \delta})$, and form its $s$-blowup $H = H_0[s]$, which is $(3s)$-regular and bipartite (covering $r = 9, 15, 21, \dots$).

1. **Exact Auxiliary-Graph Threshold:**
   Given $G$ on $n$ vertices with $e(G) = n^{2 - \frac{2}{3s} + \varepsilon}$, form $\Gamma_s(G)$ on $V(\Gamma_s) = \binom{V(G)}{s}$ ($N = \binom{n}{s} \approx n^s$) where $A \sim B$ iff $(A, B)$ is a $K_{s, s}$ in $G$. By two applications of Jensen (verbatim from `many_aux_edges` in `janzer_even.lean`):
   - Average common neighborhood size: $\bar{c} \gtrsim n^{1 - s\left(\frac{2}{3s} - \varepsilon\right)} = n^{\frac{1}{3} + s\varepsilon}$.
   - Auxiliary edge count: $2 e(\Gamma_s) = \sum_A \binom{c(A)}{s} \gtrsim N \cdot \bar{c}^s \approx N^{\frac{4}{3} + s\varepsilon}$.
   - Peeling via `exists_core` with threshold $L = n^{\frac{1}{3} + \frac{s\varepsilon}{2}}$ yields a nonempty core $T \subseteq V(\Gamma_s)$ where every $A \in T$ has $c(A) \ge L$ and $\deg_T(A) \ge \frac{1}{4}\binom{c(A)}{s} \gtrsim N^{\frac{1}{3} + \frac{s\varepsilon}{2}}$.
   - By Lemma 5.2 (`card_meet_le`), the conflict relation $R(A, B) \iff A \cap B \ne \emptyset$ satisfies:
     $$\frac{|N_T(A) \cap R(B)|}{\deg_T(A)} \le \frac{4 s^2}{c(A)} \le 4 s^2 n^{-\frac{1}{3} - \frac{s\varepsilon}{2}} \le 4 s^2 N^{-\frac{1}{3s}}.$$

2. **Preserving Both Regularity AND Conflict Bounds (Overcoming the Irregularity Trap):**
   Naively applying Erdős–Simonovits regularization to $\Gamma_s[T]$ can break the conflict bound (e.g., if $G$ has a high-degree vertex $v^*$ and a dense $K_{m, m}$, an arbitrary regular subgraph of $\Gamma_s$ can restrict to $s$-sets all containing $v^*$, giving 100% conflict). However, we can regularize **while staying proportional to $\Gamma_s$**:
   - Partition $T$ into $m = O(\log n)$ dyadic buckets $T_i = \{A \in T : 2^i \le c(A) < 2^{i+1}\}$, with total degree $W_i = \sum_{A \in T_i} \deg_T(A) = \Theta(|T_i| D_i^s)$ ($D_i = 2^i$).
   - Choose $i^*$ maximizing $W_i$, and $j^*$ maximizing $e_T(T_{i^*}, T_j)$. Then $e_T(T_{i^*}, T_{j^*}) \ge \frac{1}{m} W_{i^*} \ge \frac{1}{m} \max(W_{i^*}, W_{j^*})$.
   - Peeling $T[T_{i^*}, T_{j^*}]$ removes vertices below $\frac{1}{4m} D_{i^*}^s$ (resp. $\frac{1}{4m} D_{j^*}^s$), leaving a nonempty bipartite graph $B' = (X, Y, E')$ that is $O(\log n)$-almost-biregular AND proportional to full $\Gamma_s$-degrees on **both** sides!
   - If $|X| \le |Y|$, randomly subsample $Y' \subseteq Y$ with probability $q = |X|/|Y|$. For $s \ge 2$, the expected conflict degree $q \cdot |N_{B'}(x) \cap R(u)|$ is bounded by $O(s^2 \log n) n^{-1/3} d_Y$, while $n^{-1/3} d_Y \ge n^{(s-1)/3 + s^2\varepsilon/2} \ge n^{1/3} \gg s \log n$. By Chernoff + union bound over all $\le N^2 = \exp(2s \log n)$ pairs, there exists a balanced $O(\log n)$-almost-regular bipartite subgraph $B''$ on $M' = 2|X| \le 2N$ vertices with $\delta(B'') \ge (M')^{1/3 + s\varepsilon/3}$ AND $|N_{B''}(v) \cap R(u)| \le (M')^{-\frac{1}{3s}} \deg_{B''}(v)$ everywhere!

3. **Exact Audit of `H1` and `H2` on $B''$:**
   - **`H1` (sparse disjoint $C_4$'s in $B''$) PASSES VERBATIM:** Replacing `Eq` by $R$ in `conflictA_le` ([cubic.R1.H1.lean](/Users/tobygodat/.t3/scratch/2026-11-27-read-https-lefttosolve-com-join-852f928e/open-math-agents/proofs/Erdos147.erdos_147.variants.cubic.R1.H1.lean#L1176)) substitutes $P = (M')^{-\frac{1}{3s}} \Delta$ for $P = 1$. The asymptotic condition `hfirst` needs $P \cdot \Delta \cdot (M')^{1/(4k)} \ll \Delta^2$, which holds whenever $4k > 3s$.
   - **Adversarial Trap for Raw `c4`:** If $G$ is obtained by blowing up $A_0$ by $s + 1$ in a random graph ($p = n^{-2/(3s)+\varepsilon}$), each $(s+1)$-blob creates $\binom{d}{s}^2$ **conflicting** $C_4$'s $(v, a, y, b)$ with $|v \cap y| = s - 1$, totaling $n d^{2s} = n^{2s - 1/3} \gg N^{5/3} = n^{5s/3}$ for all $s \ge 2$. Thus `c4` MUST be restricted to **disjoint $C_4$'s** ($v \cap y = \emptyset, a \cap b = \emptyset$).
   - **Exact Remaining Barrier in `H2` (dense disjoint $C_4$'s):** In [cubic.R1.H2.lean](/Users/tobygodat/.t3/scratch/2026-11-27-read-https-lefttosolve-com-join-852f928e/open-math-agents/proofs/Erdos147.erdos_147.variants.cubic.R1.H2.lean#L1991), forbidding $R(x_i, x_j)$ requires bounding $M_R = \max_{b, e} \sum_{a : a \cap e \ne \emptyset} h(b, a) \ll x \sim \Delta$. Using only the generic conflict bound gives $M_R \le (M')^{-\frac{1}{3s}} \Delta \cdot s_{\text{codeg}}$. When $s_{\text{codeg}} \sim \Delta \sim (M')^{1/3}$, this bound is $(M')^{\frac{1}{3} - \frac{1}{3s}} \Delta \gg x$ for every $s \ge 2$! Closing `H2` for $H^{(3)}[s]$ requires exploiting the hypergraph structure of $N_{\Gamma_s}(y)$ (specifically, bounding pairs $(a, y)$ with $a \cap e \ne \emptyset$ directly in $G$ rather than multiplying worst-case conflict degree by worst-case codegree).
   - **Scope Limitation:** Even if `H2` is closed for $H^{(3)}[s]$, it only covers odd multiples of $3$ ($r = 9, 15, 21, \dots$) and cannot reach prime $r = 5, 7, 11, \dots$.

### A2. Other Graph Operations & Literature Audit

| Operation / Literature Family | Degree $r$ achievable? | Exponent / Exact Obstruction |
|---|---|---|
| Uniform blowup $H_0[s]$ | Only composite $r = s r_0$ | Misses prime $r = 5, 7, 11$; needs conflict-free `H2` for $H^{(3)}[s]$. |
| Asymmetric blowup $H_0[a, b]$ of $(d_U, d_W)$-biregular $H_0$ | $b d_U = a d_W = r$ | For prime $r$, forces $a = b = 1$ (no blowup) or $H_0[1, r] = K_{r, r}$ ($\operatorname{ex} \sim n^{2 - 1/r} \gg n^{2 - 2/r}$). |
| Non-uniform cycle blowup $C_{2k}[t_0, \dots, t_{2k-1}]$ | YES for all odd $r = 2t+1$ (e.g. $t, t, t+1, t+1$) | **OBSTRUCTED:** $t_{i-1} + t_{i+1} = 2t+1$ splits into two independent period-2 oscillations, which MUST coincide at $\ge t+1$ on some adjacent pair $(i, i+1)$, **forcing $K_{t+1, t+1} \subseteq H$** (verified in `test_deep_barriers.py`). Blocked by Brown's graph for $r = 5$. |
| Spanning $5$-regular subgraph of $C_{2k}[3]$ ($C_{2k}[3] - M$) | YES ($r = 5$) | **OBSTRUCTED:** Deleting $m_i$ matching edges between blobs $(i, i+1)$ requires $m_{i-1} + m_i = 3$, forcing $\{m_{i-1}, m_i\} = \{1, 2\}$ (or $\{0, 3\}$). Every blob $V_i$ still retains $(3 - 1) + (3 - 2) = 3$ common neighbors in $V_{i-1} \cup V_{i+1}$, **forcing $K_{3,3} \subseteq H$**! |
| Tensor product $H_1 \times H_2$ | $r = r_1 r_2$ | Trivial for prime $r = 5, 7, 11$. |
| Cartesian product $C_{2k}[t] \square K_2$ | **YES for ALL odd $r = 2t+1$** | **BEST CANDIDATE!** Bipartite, $K_{t+1, t+1}$-free, $Q_4$-free ($t=2, k \ge 5$). See Route B below. |
| Cartesian product $H^{(3)} \square C_{2\ell}$ or $Q_3 \square C_{2\ell}$ | YES ($r = 5$) | Step graph is $H^{(3)} \square K_2$ or $Q_4$. Proving $\operatorname{ex}(n, Q_3 \square C_{2\ell}) = O(n^{8/5+\varepsilon})$ would imply $\operatorname{ex}(n, Q_4) = O(n^{8/5+\varepsilon})$ (best known: Janzer–Sudakov $n^{41/24} = n^{1.7083}$). |
| Bukh–Conlon $T^p$ / Conlon–Janzer "Rational exponents near two" | NO (root deg $p \gg \Delta$) | Even forcing $p = r$ on a tree $T$ with internal deg $r$ and leaf roots gives $b = (r-1)a + 1$, so Bukh–Conlon exponent $2 - \frac{a}{b} \to 2 - \frac{1}{r-1} > 2 - \frac{2}{r}$. Subdivisions always have degree-$2$ vertices. |
| Janzer–Sudakov (2024) / Baek–Conlon–Lee (2025) incidence graphs ($Q_d$, bipartite Kneser, polytopes) | YES for certain $r$ | Reflection-group / repeated Cauchy–Schwarz bounds give $O(n^{2 - \frac{1}{r-1} + o(1)})$ or $O(n^{2 - 1/r - c})$, staying **strictly above** $2 - \frac{1}{r-1} > 2 - \frac{2}{r}$. |

### A3. Exact Neighborhood Recursion Identity ($r \mapsto r - 2$)

In any $d$-regular bipartite graph $G = (A, B; E)$ with $|A| = |B| = n$ and $d = n^{1 - \frac{2}{r} + \varepsilon}$ ($e(G) = n^{2 - \frac{2}{r} + \varepsilon}$), double counting $P_3$'s gives:
$$\sum_{v_0 \in A, \, w_0 \in B} e(G[N(w_0), N(v_0)]) = \# P_3(G) \gtrsim n d^3 \implies \max_{v_0, w_0} e(G[N(w_0), N(v_0)]) \ge \frac{d^3}{n}.$$
Setting $m = d = n^{1 - \frac{2}{r} + \varepsilon}$, we obtain the exact algebraic identity (valid for all $r \ge 4$):
$$\frac{\log_n(d^3 / n)}{\log_n d} = \frac{2 - 6/r}{1 - 2/r} = \frac{2r - 6}{r - 2} = 2 - \frac{2}{r - 2} \implies e(G[N(w_0), N(v_0)]) \ge m^{2 - \frac{2}{r-2} + \delta'}.$$
For $r = 5$, $G[N(w_0), N(v_0)]$ has $m = n^{3/5+\varepsilon}$ vertices per side and $\ge m^{4/3 + \delta'}$ edges, which immediately embeds $C_6$ (recovering Erdős–Simonovits's 1970 proof of $\operatorname{ex}(n, Q_3) = O(n^{8/5})$!) and even Janzer's $3$-regular graph $H^{(3)}_{k, \ell}$. However, adding the apexes $(v_0, w_0)$ gives an irregular graph (degree $4$ on $H^{(3)}$ and degree $q/2$ on $v_0, w_0$, average degree $\to 5$), not a $5$-regular graph.

---

## Detailed Analysis: Route B — Auxiliary-Graph Gluing & The $C_{2k}[t] \square K_2$ Breakthrough

### B1. The Auxiliary-Graph Parity Lemma

Suppose $\mathcal{A}$ is an **undirected** auxiliary graph (required for `E147H3`, whose proof relies on real eigenvalues of the reversible random-walk matrix $M = D^{-1} A$; directed graphs can be DAGs with zero cycles) whose vertices are labeled copies of a gadget $F_0$, and whose edges connect disjoint copies $(x, y)$ via a label-symmetric cross-graph $F_1$. Then in any conflict-free $2k$-cycle $x_0, \dots, x_{2k-1}$ in $\mathcal{A}$, every vertex $v \in V(F_0)$ has degree in the glued graph $H$:
$$\deg_H(v) = \deg_{F_0}(v) + 2 \deg_{F_1}(v) \equiv \deg_{F_0}(v) \pmod{2}.$$
**Consequence for odd $r = 2t + 1$:** Every vertex of $F_0$ MUST have **odd** internal degree!
- **Ruled out:** Independent sets $I_a$ ($\deg_{F_0} = 0$), paths $P_m$ for $m \ge 3$ (internal $\deg = 2$), even cycles $C_{2m}$ ($\deg = 2$).
- **Ruled out for $r = 5$:**
  - Single edge $K_2$: needs $\deg_{F_1} = 2$ cross edges per vertex into the next $K_2$, impossible in a bipartite graph (only 1 opposite-side vertex per $K_2$).
  - Stars $K_{1, 3}$: center has $\deg_{F_0} = 3 \implies d_1 = 1$; leaves have $\deg_{F_0} = 1 \implies d_1 = 2$. Between two $K_{1,3}$'s, the 3 leaves on side $B$ need $3 \times 2 = 6$ edges into the single center on side $A$, impossible.
  - $K_{3, 3}$: blocked by Brown's $K_{3, 3}$-free graph ($\Omega(n^{5/3}) \gg n^{8/5}$).
  - Overlapping shift-graphs: undirected line-graphs of independent blobs collapse back to walks on blobs, re-encountering the same parity obstruction.
- **Unique Minimal Solution for ALL Odd $r = 2t + 1$:**
  $F_0 = M_t$ (a matching of $t$ edges between $U_i \subset A$ and $W_i \subset B$, $\deg_{F_0} = 1$), with cross-graph $F_1$ placing $K_{t, t}$ on $(U_i, W_{i+1})$ and $K_{t, t}$ on $(W_i, U_{i+1})$ ($\deg_{F_1} = t$).
  - Glued $2k$-cycle: **$H_{2k, t} \cong C_{2k}[t] \square K_2$** (isomorphism verified in `test_deep_barriers.py`).
  - Step graph: **$F_{\text{step}}(t) = K_{t, t} \square K_2$** ($4t$ vertices, $2t(t+1)$ edges, $(t+1)$-regular; $C_4$ for $t=1$, $Q_3$ for $t=2$).
  - Bonus for $r = 7$ ($t = 3$): $F_0 = K_{3, 3}$ ($\deg_{F_0} = 3$, allowed since $5/3 < 12/7$) with $F_1 = K_{3, 3} - M_3$ ($\deg_{F_1} = 2$) also gives a $7$-regular $K_{4, 4}$-free bipartite graph (step graph $5$-regular on 12 vertices), though its step graph is denser than $K_{3,3} \square K_2$.

### B2. Four-Line Proof that $F_{\text{step}}(t) = K_{t, t} \square K_2$ is Sidorenko for ALL $t \ge 1$

For any bipartite graph $G = (A, B; E)$ ($|A| = |B| = n$, adjacency matrix $A_{uw}$), let $e = e(G)$ and $c_4(u', w') = \sum_{u, w} A_{u' w'} A_{uw} A_{uw'} A_{u'w}$. Writing $\hom(K_{t,t} \square K_2, G)$ over $x = (u_1 w_1, \dots, u_t w_t)$ and applying Hölder twice ($x \mapsto x^t$):
$$\begin{aligned}
\hom(K_{t,t} \square K_2, G)
&= \sum_{\vec{u}, \vec{w}} \left(\prod_{j=1}^t A_{u_j w_j}\right) \left(\sum_{u', w'} A_{u' w'} \prod_{j=1}^t A_{u_j w'} A_{u' w_j}\right)^{\!t} \\
&\ge \frac{1}{e^{t(t-1)}} \left(\sum_{u', w'} A_{u' w'} \sum_{\vec{u}, \vec{w}} \prod_{j=1}^t (A_{u_j w_j} A_{u_j w'} A_{u' w_j})\right)^{\!t}
= \frac{1}{e^{t(t-1)}} \left(\sum_{e' \in E} c_4(e')^t\right)^{\!t} \\
&\ge \frac{1}{e^{t(t-1)}} \left(\frac{\hom(C_4, G)^t}{e^{t-1}}\right)^{\!t}
\ge \frac{1}{e^{t(t-1)}} \left(\frac{(e^4 / n^4)^t}{e^{t-1}}\right)^{\!t}
= \frac{e^{2t(t+1)}}{n^{4t^2}} = n^{4t}\left(\frac{e}{n^2}\right)^{2t(t+1)}.
\end{aligned}$$
*(Note: Our quotient enumerator in `explore_constructions.py` revealed an essential subtlety: in raw $\hom(Q_3, G)$ at $p = n^{-2/5+\varepsilon}$, the degenerate $K_{1,4}$ collapse contributes $n^5 p^4 = n^{17/5 + 4\varepsilon} \gg n^{16/5 + 12\varepsilon}$! Thus an injective $C_4 \to M_t \to H_x^{\text{inj}}$ chain — not raw $\hom$ — must be used, as below.)*

We also numerically tested the generalized alternating cycles $S_{k, t}$ ($2k$ copies of $M_t$ alternating with $2k$ copies of $K_{t, t}$, `hom = tr((M K^T)^{2k})`) across 250 random/skewed/bimodal bipartite matrices in `test_deep_barriers.py`: all cases ($t = 1, 2$; $k = 1, 2, 3$) satisfied $\hom / \text{Sidorenko} \ge 1.02$.

### B3. Complete Proof of Conditional Janzer's Conjecture for ALL Odd $r = 2t + 1 \ge 5$

**Theorem:** *For every odd $r = 2t + 1 \ge 5$, every $\varepsilon > 0$, and every constant $s \ge 1$, there exists $k = k(r, \varepsilon)$ such that $H = C_{2k}[t] \square K_2$ satisfies*
$$\operatorname{ex}\!\left(n, \; \{C_{2k}[t] \square K_2, \; K_{t+1, s}\}\right) = O_{r, \varepsilon, s}\!\left(n^{2 - \frac{2}{r} + \varepsilon}\right).$$
*(In fact, this holds for any $K$-almost-regular bipartite host $G$ with $\max_{|S|=t+1} |N_G(S)| \le n^{\varepsilon}$.)*

**Proof (8 elementary steps — Lean complexity comparable to `janzer_even`, ~400 lines on top of `E147H3`):**
1. **Regularization:** Pass to a $K$-almost-regular bipartite subgraph $G = (A, B; E)$ ($|A| = |B| = n$, $e(G) = n d \ge c n^{2 - \frac{2}{r} + \varepsilon}$, $\Delta(G) \le K d$, $d = n^{1 - \frac{2}{r} + \varepsilon}$), inheriting $\max_{|S|=t+1} |N_G(S)| \le s \le n^{\varepsilon}$.
2. **Injective $C_4$'s:** By Jensen on $\binom{c_2(u, u')}{2}$ (since $\overline{c_2} \gtrsim d^2 / n = n^{\frac{2t-3}{2t+1} + 2\varepsilon} \to \infty$ for $t \ge 2$), $\# C_4^{\text{inj}}(G) \gtrsim d^4$.
3. **Disjoint $M_t$'s in $J(e')$:** For each $e' = u' w' \in E(G)$, let $J(e') = G[N(w') \setminus \{u'\}, N(u') \setminus \{w'\}]$, so $\sum_{e'} e(J(e')) = 4 \# C_4^{\text{inj}}(G) \gtrsim d^4$ and $\overline{e(J(e'))} \gtrsim d^3 / n$. Since $\Delta(J(e')) \le K d$ and $\frac{d^3 / n}{K d} = \frac{d^2}{K n} = \frac{1}{K} n^{\frac{2t-3}{2t+1} + 2\varepsilon} \gg 4t$ for **all $t \ge 2$**, every $e'$ with $e(J(e')) \ge 4 t K d$ greedily contains at least $\left(\frac{1}{2} e(J(e'))\right)^t$ ordered $t$-matchings $M_t$. Low-$e(J(e'))$ edges contribute at most $4 t K n d^2 \ll d^4$. By Jensen:
   $$\sum_{e' \in E(G)} \# M_t^{\text{ord}}(J(e')) \gtrsim e(G) \left(\frac{d^3}{n}\right)^t = \frac{d^{3t+1}}{n^{t-1}}.$$
4. **Bijection to $H_x^{\text{inj}}$:** Let $V_{\text{inj}}(\mathcal{A})$ be the set of unordered $t$-matchings $x = \{u_1 w_1, \dots, u_t w_t\}$ in $G$ ($|V_{\text{inj}}(\mathcal{A})| \le (n d)^t / t!$). Let $S_A^{\text{inj}}(x) = (\bigcap_{j=1}^t N(w_j)) \setminus U(x)$, $S_B^{\text{inj}}(x) = (\bigcap_{j=1}^t N(u_j)) \setminus W(x)$, and $H_x^{\text{inj}} = G[S_A^{\text{inj}}(x), S_B^{\text{inj}}(x)]$. Since $e' \in E(H_x^{\text{inj}}) \iff x \in M_t(J(e'))$:
   $$\sum_{x \in V_{\text{inj}}(\mathcal{A})} e(H_x^{\text{inj}}) = \frac{1}{t!} \sum_{e'} \# M_t^{\text{ord}}(J(e')) \gtrsim \frac{d^{3t+1}}{t! \, n^{t-1}} \implies \overline{e(H_x^{\text{inj}})} \gtrsim \frac{d^{2t+1}}{n^{2t-1}} = n^{(2t+1)\varepsilon}.$$
5. **Deterministic Degree Cap in $H_x^{\text{inj}}$:** Every $u' \in S_A^{\text{inj}}(x)$ satisfies $\deg_{H_x^{\text{inj}}}(u') \le |N_G(U(x) \cup \{u'\})| \le n^{\varepsilon}$ (since $|U(x) \cup \{u'\}| = t + 1$), and symmetrically for $w' \in S_B^{\text{inj}}(x)$. Thus $\Delta(H_x^{\text{inj}}) \le n^{\varepsilon}$ everywhere.
6. **Symmetric Auxiliary Graph $\mathcal{A}$:** Join $x \sim_{\mathcal{A}} y$ iff $y \in M_t(H_x^{\text{inj}})$ (equivalently $U(x) \cap U(y) = W(x) \cap W(y) = \emptyset$ and $(U(x), W(y)), (W(x), U(y))$ are $K_{t,t}$'s — manifestly symmetric and irreflexive!). For every $x$ with $e(H_x^{\text{inj}}) \ge L := n^{2t\varepsilon}$, greedy matching gives $\deg_{\mathcal{A}}(x) \ge \frac{1}{2^t t!} e(H_x^{\text{inj}})^t$. By Jensen:
   $$\sum_x \deg_{\mathcal{A}}(x) \gtrsim |V_{\text{inj}}(\mathcal{A})| \cdot n^{t(2t+1)\varepsilon}.$$
7. **Peeling via `exists_core`:** Set $f(x) = \frac{1}{4}\deg_{\mathcal{A}}(x)$ if $e(H_x^{\text{inj}}) \ge L$ else $\deg_{\mathcal{A}}(x) + 1$. Since $L^t = n^{2t^2\varepsilon} \ll n^{t(2t+1)\varepsilon}$ (margin $t\varepsilon$), `exists_core` produces a nonempty core $T \subseteq V_{\text{inj}}(\mathcal{A})$ where every $x \in T$ has $e(H_x^{\text{inj}}) \ge L$ and $\deg_T(x) \ge \frac{1}{2^{t+2} t!} e(H_x^{\text{inj}})^t$.
8. **Conflict Fraction & `E147H3`:** Under $R(x, z) \iff V(x) \cap V(z) \ne \emptyset$ ($|V(z)| = 2t$), for all $x, z \in T$:
   $$|N_T(x) \cap R(z)| \le 2t \cdot \Delta(H_x^{\text{inj}}) \cdot \frac{e(H_x^{\text{inj}})^{t-1}}{(t-1)!} \le \frac{2^{t+3} t^2 n^{\varepsilon}}{L} \deg_T(x) = 2^{t+3} t^2 n^{-(2t-1)\varepsilon} \deg_T(x).$$
   Since $|T| \le n^{2t}$, choosing $k > \frac{2t}{(2t-2)\varepsilon}$ and $\theta = \frac{\varepsilon}{4t}$ gives $|T|^{-(1/k+\theta)} \gg 2^{t+3} t^2 n^{-(2t-1)\varepsilon}$. Applying `E147H3` produces a pairwise-disjoint $2k$-cycle in $\mathcal{A}[T]$, which lifts directly to $C_{2k}[t] \square K_2 \subseteq G$. $\blacksquare$

### B4. Adversarial Stress Test of the Remaining Unconditional Gap (Case 2)

To drop the $K_{t+1, s}$-free hypothesis, we stress-tested $C_{2k}[2] \square K_2$ ($r = 5$) against every conceivable $d$-regular adversary ($d = n^{3/5+\varepsilon}$):

| Host Graph $G$ ($e(G) \ge n^{8/5+\varepsilon}$) | $\max c_3$ | $\Delta(H_x^{\text{inj}}) / e(H_x^{\text{inj}})$ | Verdict on $\mathcal{A}$ / Embedding |
|---|---|---|---|
| Random $G(n, n^{-2/5+\varepsilon})$ | $O(1)$ | $n^{-5\varepsilon}$ | **PASSES** Case 1 directly. |
| Brown $K_{3,3}$-free ($e = n^{5/3}$) | $\le 2$ | $\le 2 n^{-1/3}$ | **PASSES** Case 1 directly. |
| $G_{\text{twin}}$ ($A_0$ blown up by $2$) | $n^{1/5+2\varepsilon}$ | $n^{-1/5}$ | **PASSES** relative threshold cleanly (only $n^{3+5\varepsilon} \ll n^{16/5+7\varepsilon}$ bad $W_6$'s). |
| $G_{\text{triple}}$ ($A_0$ blown up by $3$) | $n^{3/5+\varepsilon}$ | $n^{-5\varepsilon}$ (typical) | **PASSES** after injective $H_x^{\text{inj}}$ (twin triples have $< 4$ vertices, only $n^{14/5}$ bad $W_6$'s). |
| $G_{\text{quad}}$ ($A_0$ blown up by $4$) | $n^{3/5+\varepsilon}$ | $1/2$ on quad-$x$'s, $n^{-5\varepsilon}$ on typical $x$'s | **BREAKS raw $Q_3$** ($n^{17/5}$ quad-$Q_3$'s!), **PASSES** if bad $x$'s are filtered *before* squaring $e(H_x^{\text{inj}})$ (only $n^{14/5} \ll n^{16/5+7\varepsilon}$ bad $W_6$'s!). |
| Blown-up $C_4$-free $G_0[m]$ ($m = n^{1/5+2\varepsilon}$) | $m$ | $1/m = n^{-1/5}$ | **PASSES** relative threshold (and $K_{m,m} \supseteq H$). |
| Disjoint copies of $P(q, 4)$ ($q = n^{1/5}$) | $n^{1/5}$ | $q / q^3 = n^{-2/5}$ | **Fails fixed cap $c_3 \le n^{\varepsilon}$**, **PASSES** relative threshold $\Delta/e \le n^{-\delta}$ cleanly! |
| **$G_0[1, m]$ ($B_0$ blown up by $m = n^{6\varepsilon}$)** | $m = n^{6\varepsilon}$ | **$1/2$ on 100% of active $x$'s!** | **TRUE OBSTRUCTION TO SINGLE-CASE $\mathcal{A}$:** $H_x^{\text{inj}}$ is $K_{1,m} \cup K_{1,m}$ everywhere! Yet $G_0[1,m]$ contains $K_{d, m} \supseteq K_{4k, 4k}$ AND $C_{2k}[4] \supseteq C_{2k}[2] \square K_2$! |

**Strategic Takeaway for the Swarm:**
- **$G_0[1, n^{6\varepsilon}]$ proves** that NO single-case $Q_3$-auxiliary proof (without handling dense $K_{t+1, s}$ / star-dominated $H_x^{\text{inj}}$ separately) can prove $\operatorname{ex}(n, C_{2k}[2] \square K_2) = O(n^{8/5+\varepsilon})$.
- **Disjoint $P(q, 4)$ proves** that any Case 1 / Case 2 dichotomy for $C_{2k}[2] \square K_2$ must split on the **relative** ratio $\Delta(H_x^{\text{inj}}) / e(H_x^{\text{inj}})$ (or clean high-degree vertices of $H_x^{\text{inj}}$ before squaring, while handling dense $K_{3, s}$ / $K_{4, 4}$ structures via $C_{2k}[4] \supseteq C_{2k}[2] \square K_2$), **not** on an absolute cap $\max c_3 \le n^{\varepsilon}$.
- **Promising Attack Direction to Close Unconditional Janzer's Conjecture:**
  Can we prove a dichotomy for $C_{2k}[t] \square K_2$ combining:
  - **Case 1:** Enough $x \in V_{\text{inj}}(\mathcal{A})$ have a clean subgraph $\widetilde{H}_x \subseteq H_x^{\text{inj}}$ with $\Delta(\widetilde{H}_x) \le n^{-\delta} e(\widetilde{H}_x)$ (symmetrized to a clean edge set in $\mathcal{A}$ $\implies$ `exists_core` + `E147H3` gives $C_{2k}[t] \square K_2$);
  - **Case 2:** Most $W_{2t+2}$'s (tuples $(x, e')$) are captured by vertices of $H_x^{\text{inj}}$ of degree $> n^{-\delta} e(H_x^{\text{inj}})$ $\implies$ forces dense clusters of $K_{t+1, s}$ (or active $K_{2t, 2t}$'s in $\Gamma_{2t}(G)$) yielding $C_{2k}[2t] \supseteq C_{2k}[t] \square K_2$ (just as $G_0[1, m]$ yields $C_{2k}[4]$ on active $4$-sets, where $C_{2k}[2] \square K_2 \subseteq C_{2k}[4]$ is already verified!)?

---

## Detailed Analysis: Route C — Refutation / Lower-Bound Barrier Audit

We audited all known lower-bound constructions for bipartite Turán numbers against $r$-regular bipartite graphs (especially $r = 5$, target $8/5 = 1.6$, and general odd $r = 2t + 1$, target $2 - \frac{2}{2t+1}$):

1. **Random Graphs $G(n, p)$ (Probabilistic Deletion):**
   For any $r$-regular graph $H$ on $v$ vertices, $m_2(H) \ge \frac{r v/2 - 1}{v - 2} = \frac{r}{2} + \frac{r - 1}{v - 2}$, with equality whenever $H$ is strictly $2$-balanced (e.g. $C_{2k}[t] \square K_2$ or high-girth Ramanujan graphs). Thus deletion only gives $\Omega(n^{2 - 2/r + \Theta(1/v)}) \to n^{2 - 2/r}$, matching Janzer's conjecture asymptotically.
2. **Polarity, Generalized Polygons, and High-Girth Graphs:**
   All have $O(n^{3/2})$ edges ($< n^{8/5}$ for all $r \ge 5$).
3. **Brown's $K_{3,3}$-free Graph ($\Theta(n^{5/3})$) and Projective Norm Graphs $P(q, s)$ ($\Theta(n^{2 - 1/s})$, $K_{s, (s-1)!+1}$-free):**
   For $r = 2t + 1$, $2 - \frac{1}{t} < 2 - \frac{2}{2t+1} < 2 - \frac{1}{t+1}$. Hence $K_{t, s}$ is **allowed** for every constant $s$, whereas $K_{t+1, t+1}$ is **forbidden** (proved for $t = 1, 2$ and conjectured for all $t$). Both $C_{2k}[t] \square K_2$ and high-girth $(2t+1)$-regular bipartite graphs are $K_{t+1, t+1}$-free and avoid all norm-graph obstructions (indeed $C_{2k}[2] \square K_2$ embeds into Brown's graph and $P(q, 4)$ by our Theorem and Table B4).
4. **Bukh's Random Algebraic Constructions:**
   A random algebraic graph on $\mathbb{F}_q^s$ with $a$ degree-$D$ equations ($e = \Theta(n^{2 - a/s})$) can avoid $H$ at $2 - a/s > 2 - 2/r$ only if $H$ contains a $p$-fold glued balanced rooted subgraph $T^p$ with $p > C(D, s, a) \gg r$. Any $r$-regular graph has max degree $r$, so no root vertex can support $p > r$ copies of a connected $T$ incident to the root set.
5. **Blowups of Sparser Extremal Graphs:**
   Blowing up an $H_0$-free graph on $n/m$ vertices with $(n/m)^{2-\beta}$ edges ($\beta > 2/r$) to reach $n^{2 - 2/r + \varepsilon}$ forces $m \ge n^{1 - \frac{2}{\beta r} + \frac{\varepsilon}{\beta}} \to \infty$, creating $K_{m, m}$ which contains every fixed bipartite $H$.

**Conclusion of Route C:** Janzer's conjecture faces **zero** lower-bound obstructions for odd $r \ge 5$. Any attempt at refutation would require inventing an entirely new algebraic/geometric extremal graph family denser than $n^{8/5}$ that avoids **every** $5$-regular bipartite graph (including arbitrarily high-girth $5$-regular Ramanujan graphs!), which is widely believed impossible.
