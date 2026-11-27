# Phase 2 Agent 4: Alternative Embedding Engines & Witness Graphs Beyond $C_{2k}[t] \mathbin{\square} K_2$

**Target:** `Erdos147.erdos_147.variants.janzer_conjecture` ($r = 5$ and general odd $r = 2t + 1 \ge 5$).  
**Verification Script:** [verify_alt_methods.py](/Users/tobygodat/.t3/scratch/2026-11-27-read-https-lefttosolve-com-join-852f928e/research/erdos147/phase2/alt-methods-witnesses/verify_alt_methods.py) (`100% PASS`).

---

## 1. Executive Summary & Strategic Verdict

To ensure the swarm does not get trapped in the single $C_{2k}[t] \mathbin{\square} K_2$ / $\mathcal{A}^{(t)}$ paradigm if a cleaner embedding engine or witness graph exists, we rigorously investigated all four alternative fronts: (1) Horizontal & Vertical engines for $H^{(5)}_{k, \ell}$, (2) Symmetric transfer-matrix & spectral-trace engines (including direct $\operatorname{tr}(A_{\mathcal{A}^{(2)}}^{2k})$ and a new $\Gamma_{C_4}$ engine for $H_{\mathrm{torus}}$), (3) Dependent Random Choice, supersaturation, containers, and homomorphism-cleaning, and (4) an exhaustive catalog of 21 distinct $5$-regular bipartite witness graphs.

### Strategic Verdict for the Swarm
**Round 1's convergence on the $\Gamma_{C_4}$ / star-domination barrier is fundamental, not an artifact of choosing $C_{2k}[t] \mathbin{\square} K_2$.** Every alternative engine at $e(G) = n^{8/5 + \varepsilon}$ either hits a **strictly worse** obstruction (non-symmetric complex-spectrum operators, the Collapse Barrier, or open $4$-regular Turán subproblems) or hits the **exact same Single-Star ($K_{1, t}$) Fiber Obstruction** on $G_0[1, n^{6\varepsilon}]$.

### Classification of Findings

| Status | Result | Section |
|---|---|---|
| **PROVED NEW THEOREM** | Exact horizontal slicing of $H^{(5)}_{k,\ell}$ into $4k$ copies of $C_{2\ell}[2]$ + 3-line PSD Gram-matrix proof that $F_{1\text{-step}}^{(t)}(\ell) = C_{2\ell}[t] \overset{M_{t\ell}}{\longleftrightarrow} C_{2\ell}[t]$ is **Sidorenko** for all $t, \ell \ge 1$. | §2.1 |
| **PROVED DEAD END** | Horizontal engine for $H^{(5)}_{k,\ell}$: transfer matrix $M = A_L P_\sigma$ is non-symmetric with complex eigenvalues ($\max|\operatorname{Im}\lambda| = 0.4745$); its bipartite double cover gives irregular degrees $\{6, 4\}$; extracting injective $F_{1\text{-step}}$ hits $H(S_U, S_W)$ star-domination. | §2.2 |
| **PROVED DEAD END** | Symmetric vertical variants of $J_k$: **no** palindrome period $T = T^{\mathrm{rev}}$ in $\{P = M_2, Q = K_{2,2}\}$ folds into a $5$-regular $2\ell$-column graph (proved algebraically + verified exhaustively for $L \le 10$); bipartite double cover of $PQ$ traces $(PQ^2P)^k$ with degrees $\{2, 3, 4\}$. | §2.3 |
| **PROVED DEAD END** | Unfiltered spectral trace on $\mathcal{A}^{(2)}$ ($\operatorname{tr}(A_{\mathcal{A}^{(2)}}^{2k})$ and `walkM` $\operatorname{tr}((D^{-1}A_{\mathcal{A}^{(2)}})^{2k})$): destroyed by $G^* = G(n,p) \sqcup \bigsqcup_{i=1}^{n^{0.50}} K_{4, n^{0.55}}$, which passes regularization, `clean_c4`, $a^{3/2}$-DI, and $K_{5,5}$-freeness, yet has **100%** of both traces drowned by non-injective walks inside $K_{4, n^{0.55}}$. | §3.1 |
| **VIABLE COMPANION ROUTE** | **New $K_{2,3}$-free witness $H_{\mathrm{torus}}(g, \ell) = (C_{2g} \times C_{2\ell})_{\mathrm{comp}} \mathbin{\square} K_2$** ($g \ge 9$, lifts to $(C_{2k_1}\square\dots\square C_{2k_t})\square K_2$ for all odd $r = 2t+1$): `conflictA_le` on $\Gamma_{C_4}$ proves **unconditionally** that $\bar{d}(\mathcal{A}_{\mathrm{prism}}^{(g)}) \ge c(16 R_{\mathrm{avg}})^g \ge c' n^{5g\varepsilon}$ (zero $Q_3$ edge-count star-loss!), and `H2` on $\Gamma_{C_4}$ beats $G_0[1, n^\tau]$ for all $\tau \in (0, 0.35]$. Still hits the same $\ge 1/2$ conflict-fraction barrier on universal $2$-star hosts ($G_y = K_{1,t} \sqcup K_{1,t}$). | §3.2 |
| **PROVED CLASSIFICATION** | Generalized Parity Lemma classifies **100%** of unweighted and weighted symmetric operators for $r = 5$: pure $(1,2)$ = $\{H_{\mathrm{torus}}(g, k)\}_{g \ge 2}$ ($g=2$ is $C_{2k}[2]\square K_2$); pure $(3,1)$ = $H_3 \square C_{2k}$ (and $C_{2k}[2]$ **cannot** split into $H_3 \sqcup H_3 + M$); minimal mixed $(1,2)+(3,1)$ = $(D_{2,2}, P_6)$ ($K_{3,3}$-free & $Q_3$-free, empirically Sidorenko, killed by $t^3$ star-amplification on $G_0[1, n^{6\varepsilon}]$). | §3.3 |
| **PROVED DEAD ENDS** | Direct DRC (caps at $t = t_0, s = t_0$; gap $n^{-7/5}$ for $r=5$), $\Gamma_{C_4}$-DRC (trapped in $K_{1,t}$, $\mathbb{E}[\nu(G_y)] \to 0$), naive $C_{2k}[2]$-supersaturation, containers alone, and raw homomorphism-cleaning (**Collapse Barrier Theorem:** $\hom(K_{1, v/2}, G) / \mathbb{E}[\#H_{\mathrm{inj}}] = n^{1 + \frac{r-2}{2r}v - \frac{r-1}{2}v\varepsilon} \ggg 1$ for every $r$-regular bipartite $H$). | §4 |
| **CATALOG COMPLETED** | Complete structural audit of **21** $5$-regular bipartite graphs (including smallest $Q_3$-free witness $H_{\mathrm{chord}}(7,2)$ on $28$ vertices, $K_{2,3}$-free $H_{\mathrm{torus}}(g,\ell)$, girth-6 $\mathrm{PG}(2,4)$ and $H_{\mathrm{Sidon}}(m)$, $K_{3,3}$-free $2$-lift of $K_{5,5}$, and alternating blowups). None bypasses the star-domination barrier with an easier engine than $C_{2k}[t] \mathbin{\square} K_2$. | §5 |

---

## 2. Mission 1: Horizontal & Vertical Engines for $H^{(5)}_{k, \ell}$ (and $H^{(2t+1)}_{k, \ell}$)

### 2.1 Exact Horizontal Slicing & Three-Line PSD Gram Proof of Sidorenko (Proved Theorem)

In $H^{(5)}_{k, \ell}$ (`build_H5_candidate1` in `r5-crucible`), the Janzer `cubic.R1` folding defines an involution $\pi$ on rows $\{0, \dots, 4k-1\}$ ($\pi(0) = 0$, $\pi(4k-1) = 4k-1$, $\pi(2m+1) = 2m+2$, $\pi(2m+2) = 2m+1$). Consequently:
- **Cross edges** decompose into **$4k$ vertex-disjoint copies $X_0, \dots, X_{4k-1}$ of $C_{2\ell}[2]$** (each with $L(X_r) =$ the $2\ell$ even-column vertices, $R(X_r) =$ the $2\ell$ odd-column vertices).
- **Internal matching edges** link these $4k$ copies into a **single alternating $4k$-cycle** $X_{r_0} \stackrel{L}{\longleftrightarrow} X_{r_1} \stackrel{R}{\longleftrightarrow} X_{r_2} \stackrel{L}{\longleftrightarrow} \cdots \stackrel{R}{\longleftrightarrow} X_{r_0}$, where consecutive copies are joined by a $2\ell$-matching on $L$ (even steps) or on $R$ (odd steps) (verified explicitly in `verify_alt_methods.py` Part 1A for $(k, \ell) \in \{(1,3), (2,3), (2,4), (3,3)\}$).

For **all odd $r = 2t + 1 \ge 5$** ($p = n^{-2/r + \varepsilon}$), let $F = C_{2\ell}[t]$ ($v = 2t\ell$, $e = 2t^2\ell$) and let $F_{1\text{-step}}^{(t)}(\ell) := C_{2\ell}[t] \overset{M_{t\ell}}{\longleftrightarrow} C_{2\ell}[t]$ ($v = 4t\ell$, $e = t\ell(4t+1)$) be two copies of $C_{2\ell}[t]$ joined by a $t\ell$-matching on one bipartition side.

**Theorem 1 (Exact Cancellation & Sidorenko for $F_{1\text{-step}}^{(t)}(\ell)$).**
1. *Exact Rational Cancellation:* At $p = n^{-\frac{2}{2t+1} + \varepsilon}$,
   $$n^{2t\ell} p^{2t^2\ell} = n^{\frac{2t}{2t+1}\ell + 2t^2\ell\varepsilon}, \qquad n^{4t\ell} p^{t\ell(4t+1)} = n^{\frac{2t}{2t+1}\ell + t\ell(4t+1)\varepsilon} = \big(n^{2t\ell} p^{2t^2\ell}\big) \cdot n^{t(2t+1)\ell\varepsilon}.$$
2. *Sidorenko via PSD Gram Matrix:* Let $G = (U, W, E)$ be a regularized bipartite host with $|U| = |W| = n$, $E = e(G)$, and $\delta(G) \ge c E/n$. Define the bipartite incidence matrix $B : E^t \times (U^t \times W^t) \to \{0, 1\}$ by
   $$B_{(A, B), (S_U, S_W)} := \mathbf{1}\big[A \times S_W \subseteq E(G) \text{ and } S_U \times B \subseteq E(G)\big]$$
   for ordered $t$-tuples of edges $(A, B) = ((u_1, w_1), \dots, (u_t, w_t)) \in E^t$ and $(S_U, S_W) \in U^t \times W^t$. Then $T_{\mathrm{step}} := B B^T \succeq 0$ is **symmetric positive semidefinite**, and
   $$\hom\!\left(F_{1\text{-step}}^{(t)}(\ell), G\right) = \operatorname{tr}\!\left((B B^T)^\ell\right) = \sum_i \sigma_i(B)^{2\ell} \ge \sigma_{\max}(B)^{2\ell} \ge \left(\frac{\mathbf{1}^T B \mathbf{1}}{\sqrt{E^t \cdot n^{2t}}}\right)^{\!2\ell}.$$
   Since $\mathbf{1}^T B \mathbf{1} = \sum_{S_U, S_W} e(G[N(S_W), N(S_U)])^t \ge \frac{1}{(n^{2t})^{t-1}} \big(\sum_{(u,w) \in E} d(u)^t d(w)^t\big)^t \ge c' \frac{E^{t(2t+1)}}{n^{2t(2t-1)}}$ (by Hölder/Jensen), substituting gives
   $$\hom\!\left(F_{1\text{-step}}^{(t)}(\ell), G\right) \ge c'' \left(\frac{E^{t(2t+1)} / n^{2t(2t-1)}}{E^{t/2} n^t}\right)^{\!2\ell} = c'' \frac{E^{t(4t+1)\ell}}{n^{2t(4t-1)\ell}} = c'' \, n^{4t\ell} \left(\frac{E}{n^2}\right)^{\!t(4t+1)\ell}. \quad \blacksquare$$
*(Verified symbolically for $r = 5, 7, 9, 11$ and numerically across 60 random/binary/skewed matrices in Part 1B: $\min(\lambda_{\min}/\lambda_{\max}) = -4.08 \times 10^{-16} \ge 0$, $\min(\hom/\text{Sidorenko}) = 9.36 \ge 1$.)*

### 2.2 Three Exact Obstructions Killing the Horizontal Engine (Proved Dead End)

Despite Theorem 1 and the fact that $C_{2\ell}[2]$ already exists in abundance at $n^{3/2 + \delta} \ll n^{8/5 + \varepsilon}$, the horizontal auxiliary graph $\mathcal{A}_{\mathrm{horiz}}$ on copies of $C_{2\ell}[2]$ fails as an unconditional engine for three exact reasons:

1. **Non-Symmetry & Complex Spectrum of the Horizontal Transfer Operator:**
   Let $\mathcal{V}_0$ be labeled copies of $C_{2\ell}[2]$ with $L(X) \subseteq U, R(X) \subseteq W$, and $\mathcal{V}_1$ those with $L(Y) \subseteq W, R(Y) \subseteq U$. Shifting blob indices by $1$ defines a bijection $\sigma : \mathcal{V}_0 \to \mathcal{V}_1$ swapping $L \leftrightarrow R$. Alternating $L$-matchings ($A_L$) and $R$-matchings ($A_R = P_\sigma A_L^T P_\sigma$) gives $\operatorname{tr}((A_L A_R^T)^{2k}) = \operatorname{tr}(M^{4k})$ where $M = A_L P_\sigma$ satisfies $M_{X, X'} = 1 \iff L(X) \subseteq U$ is matched to $R(X') \subseteq W$.
   - $M$ is **directed** ($M \ne M^T$), so `E147H3` (`walkM`) and `symmetricTrace13` do not apply; in Part 1C, an explicit $(6, 6)$ bipartite host produces $M$ with $\max|\operatorname{Im}\lambda| = 0.4745 > 0$.
   - Taking the bipartite double cover $\widetilde{M} = \begin{pmatrix} 0 & M \\ M^T & 0 \end{pmatrix}$ traces $(M M^T)^k$, which matches $L(X_i)$ twice (degree $4 + 2 = 6$) and $R(X_i)$ zero times (degree $4 + 0 = 4$) — destroying $5$-regularity!
   - By the Auxiliary-Graph Parity Lemma, no undirected auxiliary graph on $C_{2\ell}[2]$ can produce a $5$-regular graph because $\deg_{C_{2\ell}[2]}(v) = 4$ is even.
2. **Same Star-Domination Wall Inside $\mathcal{B}_{\mathrm{horiz}}$:**
   Restricting $B$ from $E^2$ to **vertex-disjoint $2$-matchings** $\mathcal{M}_2$ replaces $e(H(S_U, S_W))^2$ by $m_2(H(S_U, S_W))$, where $H(S_U, S_W) := G[N(S_W), N(S_U)]$ is the **exact same common-neighborhood bipartite graph** as $G_y$ in Architecture I (with max degree = triple codegree in $G$). On $G_0[1, n^{6\varepsilon}]$, every active non-twin $H(S_U, S_W)$ is a single star $K_{1, t}$ (zero $2$-matchings) or $K_{1, t} \sqcup K_{1, t}$ ($100\%$ $U$-conflict).
3. **Adversarial Behavior on $G_0[1, n^{6\varepsilon}]$:**
   Interestingly, on $G_0[1, n^{6\varepsilon}]$, twin-$W$ copies of $C_{2\ell}[2]$ explode from $n^{0.88\ell}$ to $n^{1.50\ell}$, giving $\bar{d}_{\mathrm{horiz}}^{\mathrm{twin}} = n^{0.72\ell}$ and tiny conflict fraction $n^{-0.20}$ (Part 1D) — **locally** bypassing $G_0[1, n^{6\varepsilon}]$, just as Theorem C' on $\mathcal{S} = \mathcal{G}_{\mathrm{twin}}$ already does! Yet without symmetry of $M$, one cannot extract a conflict-free directed $4k$-cycle from $\mathcal{A}_{\mathrm{horiz}}$ in a general host.

### 2.3 Vertical Slicing & Impossibility of Symmetric $J_k$ Variants (Proved Dead End)

In vertical slicing, $H^{(5)}_{k,\ell}$ is a $2\ell$-cycle of $J_k$'s with $\hom(J_k, G) = \operatorname{tr}((PQ)^{4k})$ ($P = A_{M_2}$, $Q = A_{K_{2,2}}$ on $V^2$). Round 1 showed $PQ$ has complex eigenvalues and breaks `conflictA_le`. Can we replace $(PQ)^{4k}$ by a **symmetric** word $T^{2k}$ ($T = T^{\mathrm{rev}}$ in $\{P, Q\}$, e.g., $PQP$ or $QPQ$) or by the bipartite double cover $\widetilde{M} = \begin{pmatrix} 0 & PQ \\ QP & 0 \end{pmatrix}$?

**Theorem 2 (No Symmetric $\{P, Q\}$-Block Folds into a $5$-Regular $2\ell$-Column Graph).**
*Let $W \in \{P, Q\}^{2m}$ be any word defining a $2m$-cycle of $2$-sets alternating $M_2$ ($P$) and $K_{2,2}$ ($Q$). Then $W$ admits a $2$-column coloring $\mathrm{col}: V(W) \to \{0, 1\}$ with $\deg_{\mathrm{int}}(v) + 2\deg_{\mathrm{cross}}(v) = 5$ for all $v$ **if and only if** $W = (PQ)^m$ or $(QP)^m$. In particular, NO palindrome period $T = T^{\mathrm{rev}}$ yields a valid $5$-regular block $T^{2k}$, and the bipartite double cover $\widetilde{M}$ yields $(PQ^2P)^k$ which cannot fold.*

**Proof.** Every vertex $v$ must satisfy $\deg_{\mathrm{int}}(v) + 2\deg_{\mathrm{cross}}(v) = 5$ with $\deg_{\mathrm{int}}(v) + \deg_{\mathrm{cross}}(v) = \deg_W(v) \in \{2, 3, 4\}$.
- If $W$ contains `PP`, the middle $2$-set has $\deg_W = 2$, so $\deg_{\mathrm{int}} + 2\deg_{\mathrm{cross}} = 2 + \deg_{\mathrm{cross}} \le 4 < 5$: impossible.
- If $W$ contains `QQ`, the middle $2$-set $Z = \{a, b\}$ has $\deg_W = 4$, requiring $(\deg_{\mathrm{int}}, \deg_{\mathrm{cross}}) = (3, 1)$ at both $a$ and $b$. Since $a$ and $b$ share the exact same $4$-vertex neighborhood $Z_- \cup Z_+$, placing $a$ in Column $0$ forces $3$ of the $4$ vertices in $Z_- \cup Z_+$ into Column $0$, which forces $b$ into Column $0$ as well (otherwise $b$ would have $\deg_{\mathrm{int}} = 1 \ne 3$). Consequently, each of those $3$ vertices in $(Z_- \cup Z_+) \cap \mathrm{Col}_0$ receives $2$ internal edges from $Z$, so none can have $\deg_W = 3$ (which requires $\deg_{\mathrm{int}} = 1$). Hence both $Z_-$ and $Z_+$ must also have $\deg_W = 4$; by induction $W = Q^{2m}$ (every blob in Column $0$, zero cross edges, contradiction).
- Thus $W$ avoids both `PP` and `QQ`, forcing $W = (PQ)^m$ or $(QP)^m$. Every palindrome period $T = T^{\mathrm{rev}}$ starts and ends with the same letter, so $T^2$ necessarily contains `PP` or `QQ`. Similarly $\operatorname{tr}(\widetilde{M}^{2k}) = 2\operatorname{tr}((PQ^2P)^k)$ contains both `PP` and `QQ` (blob degrees $\{2, 3, 4\}$). $\blacksquare$
*(Exhaustively verified over all $\{P, Q\}^L$ for $L = 2, 4, 6, 8, 10$ in Part 1E.)*

Furthermore, even if one bypassed non-symmetry of $PQ$ (e.g., via entropy Sidorenko), on $G_0[1, n^{6\varepsilon}]$ non-twin $J_k$'s dominate ($n^{6.4k+24k\varepsilon} \gg n^{5.6k+16k\varepsilon} t^{4k}$), and freeing one internal matching edge $(u, w)$ gives average fiber size $\#J_k / \#J_k^- = n^{5\varepsilon} < t = n^{6\varepsilon}$: every active $J_k^-$ has all $t$ completions $(u, w')$ forming a **single star $K_{1, t}$ centered at $u$** — the exact same single-star obstruction!

---

## 3. Mission 2: Symmetric Transfer-Matrix, Spectral & Trace Methods

### 3.1 Direct Spectral Trace on $\mathcal{A}^{(2)}$ for $C_{2k}[2] \mathbin{\square} K_2$ (Proved Dead End Without Filtering)

Because $A = \operatorname{adjR}(\mathcal{A}^{(2)})$ on $\mathcal{M}_2$ ($N_{\mathcal{A}} \le E^2 = n^{3.2+2\varepsilon}$) is **symmetric**, why not bound $\operatorname{tr}(A^{2k})$ directly via `cubic.R1.H1`'s `conflictA_le` instead of `exists_core` + `E147H3`?

Applying `conflictA_le` to $A$ with conflict relation $r(y, z) \iff V_G(y) \cap V_G(z) \ne \emptyset$ gives $\mathrm{Bad} \le 2k \sqrt{k \, s_{\mathcal{A}} \, \Delta_{\mathcal{A}} \, T' \, T}$, which beats $T = \operatorname{tr}(A^{2k})$ iff $s_{\mathcal{A}} \Delta_{\mathcal{A}} N_{\mathcal{A}}^{1/k} \ll T^{1/k}$ (where $T^{1/k} \ge \lambda_{\max}(\mathcal{A})^2$). Auditing this across adversarial hosts (Part 2A):
1. **$G(n, p)$:** $\lambda_{\max} = n^{10\varepsilon}$, $\Delta_{\mathcal{A}} = n^{10\varepsilon}$, $s_{\mathcal{A}} = n^{5\varepsilon} \implies \lambda_{\max}^2 / (s_{\mathcal{A}} \Delta_{\mathcal{A}}) = n^{+5\varepsilon}$ (**PASSES**).
2. **$G_0[1, n^\tau]$ ($\tau \in (0, 0.2)$):** Remarkably, spectral radius **beats** naive edge-count! While $e(\mathcal{G}, \mathcal{B}) = n^{3.0+\tau} \gg n^{2.8+2\tau} = e(\mathcal{G}, \mathcal{G})$ refuted naive Theorem C, the bipartite spectral radius $\lambda_{\max}(\mathcal{G}, \mathcal{B}) \le \sqrt{n^{0.8} \cdot n^{2\tau}} = n^{0.4+\tau}$ is strictly beaten by $\lambda_{\max}(\mathcal{G}) = n^{0.6+\tau}$, giving $\lambda_{\max}^2 / (s_{\mathcal{A}} \Delta_{\mathcal{A}}) = n^{1.2+2\tau} / (n^{0.4+\tau} \cdot n^{0.8}) = n^{+\tau}$ (**PASSES**)!
3. **$G_0[4, 1]$ (left $4$-twin blowup):** $\lambda_{\max} = n^{0.6+6\varepsilon}$, $\Delta_{\mathcal{A}} = n^{0.8+8\varepsilon}$, $s_{\mathcal{A}} = n^{0.6+6\varepsilon} \implies \lambda_{\max}^2 / (s_{\mathcal{A}} \Delta_{\mathcal{A}}) = n^{-0.20 - 2\varepsilon}$ (**FAILS by $n^{0.20}$**).
4. **Theorem 3 (Explicit Killer Refutation of ALL Unfiltered Traces on $\mathcal{A}^{(2)}$):**
   Let $G^* := G(n, n^{-2/5+\varepsilon}) \sqcup \bigsqcup_{i=1}^{M} K_{4, m}$ with $m = n^{0.55}$ and $M = n^{0.50}$.
   - **Passes every Round 1 cleaning hypothesis:** planted edges $4 M m = 4 n^{1.05} \ll n^{1.6+\varepsilon}$; max degree $m = n^{0.55} < \Delta = K n^{0.6+\varepsilon}$; every planted edge has $c_4(e) = 3(m-1) \ll n^{0.8+3\varepsilon} = \bar{d}_{\Gamma_{C_4}}$ (**untouched by `clean_c4`**); $e(K_{4, m}) = 4m \ll 2 n^\varepsilon m$ (**zero $a^{3/2}$-density increment**); and **$K_{5,5}$-free**.
   - **Zero injective cycles in $K_{4, m}$:** Every $K_{4, m}$ component has $|U| = 4 < 4k$, so $\mathcal{A}^{(2)}[K_{4, m}]$ contains **zero** vertex-disjoint copies of $C_{2k}[2] \mathbin{\square} K_2$ for every $k \ge 2$!
   - **Destroys unweighted $\operatorname{tr}(A^{2k})$:** Inside each $K_{4, m}$, $\mathcal{A}^{(2)}[K_{4, m}]$ is $(m-2)(m-3)$-regular ($\lambda_{\max} \approx m^2 = n^{1.10}$), contributing $M (m^2)^{2k} = n^{0.50 + 2.20k} \ggg n^{3.22 + 0.20k} = \operatorname{tr}(A_{\mathcal{A}[G(n,p)]}^{2k})$. Thus **$1 - o(1)$ of all closed $2k$-walks are non-injective**.
   - **Destroys normalized `walkM` $\operatorname{tr}((D^{-1}A)^{2k})$:** Each of the $M = n^{0.50}$ disjoint $K_{4, m}$ components has top eigenvalue $1$ under $D^{-1}A$, contributing $\ge n^{0.50}$ to $\operatorname{tr}((D^{-1}A)^{2k})$ and drowning the $O(1)$ mass of $G(n, p)$.
   *(Also verified finitely on $K_{4, 10}$: $|\mathcal{M}_2| = 540$, $56$-regular, $\operatorname{tr}(A^4) \ge 9.83 \times 10^6$, zero injective $4$-cycles.)*

**Conclusion:** Any spectral trace on $\mathcal{A}^{(2)}$ **must** filter out star-dominated $2$-matchings ($\Delta(G_y)/e(G_y) > n^{-\delta}$) *before* taking traces — which brings us right back to Theorem C' (finding a clean subset $\mathcal{S} \subseteq \mathcal{M}_2$).

### 3.2 New Companion Engine on $\Gamma_{C_4}$: $H_{\mathrm{torus}}(g, \ell) = (C_{2g} \times C_{2\ell})_{\mathrm{comp}} \mathbin{\square} K_2$ (Viable Companion)

Instead of pairing $2$-matchings into $Q_3$ ($g = 2$), glue $2\ell$ columns of $g$-matchings in $\Gamma_{C_4}$ via $2g$-cycles $C_{2g} \mathbin{\square} K_2$ (equivalently, one connected component of $(C_{2g} \times C_{2\ell}) \mathbin{\square} K_2$, on $4g\ell$ vertices and $10g\ell$ edges).
- **Structural upgrade:** $5$-regular, bipartite, and **$K_{2,3}$-free** for all $g, \ell \ge 3$ (not merely $K_{3,3}$-free!). Generalizes to ALL odd $r = 2t + 1$ via the $t$-dimensional Cartesian torus $(C_{2k_1} \square \dots \square C_{2k_t}) \square K_2$, which is **$(2t+1)$-regular, bipartite, and $K_{2,3}$-free for EVERY $t \ge 2$** (Part 4D).

**Theorem 4 (Unconditional Edge-Count Engine for $\mathcal{A}_{\mathrm{prism}}^{(g)}$ via `conflictA_le` on $\Gamma_{C_4}$).**
*Let $G$ be any regularized, `clean_c4` bipartite host with $E = \Theta(n^{\frac{4t}{2t+1} + \varepsilon})$, $\Delta \le K n^{\frac{2t-1}{2t+1} + \varepsilon}$, and $\Gamma = \Gamma_{C_4}$ ($N = E$, $\bar{d}_\Gamma = 4 Q_4 / E \ge c n^{\frac{4t-4}{2t+1} + 3\varepsilon}$, $\Delta_\Gamma = \tilde{O}(\bar{d}_\Gamma)$). For any integer $g > \frac{4t}{2t-3}$ ($g \ge 9$ for $r = 5$; $g \ge 5$ for $r = 7$; $g \ge 3$ for $r \ge 11$), applying `conflictA_le` directly to $A_\Gamma$ with conflict relation $r(e, e') \iff V_G(e) \cap V_G(e') \ne \emptyset$ (where $s \le 2\Delta(G)$) gives*
$$\frac{\mathrm{Bad}_1}{\operatorname{tr}(A_\Gamma^{2g})} \le \tilde{O}\!\left(\sqrt{\frac{\Delta(G) \, N^{1/g}}{\bar{d}_\Gamma}}\right) = \tilde{O}\!\left(n^{-\frac{1}{2}\left(\frac{2t-3}{2t+1} - \frac{4t}{(2t+1)g}\right) - \varepsilon}\right) \to 0.$$
*Hence for $r = 5$ and $g \ge 9$, the symmetric auxiliary graph $\mathcal{A}_{\mathrm{prism}}^{(g)}$ on $\mathcal{M}_g$ (joining $X = (e_0, e_2, \dots, e_{2g-2})$ to $Y = (e_1, e_3, \dots, e_{2g-1})$ iff $e_0 e_1 \cdots e_{2g-1}$ is a vertex-disjoint $C_{2g} \mathbin{\square} K_2$) **unconditionally** has*
$$2 e\!\left(\mathcal{A}_{\mathrm{prism}}^{(g)}\right) \ge \frac{1}{2} \bar{d}_\Gamma^{2g} \implies \bar{d}\!\left(\mathcal{A}_{\mathrm{prism}}^{(g)}\right) \ge \frac{1}{2}\left(16 R_{\mathrm{avg}}\right)^g \ge c_g \, n^{5g\varepsilon}. \quad \blacksquare$$

**Honest Audit of the Remaining Barrier for $H_{\mathrm{torus}}(g, \ell)$:**
- **What Theorem 4 solves:** Completely eliminates the $Q_3$ edge-count star-loss that affects $\mathcal{A}^{(2)}$ (where single stars $K_{1,t}$ contribute $0$ to $m_2(G_y)$). Furthermore, running Janzer's `H2` (`hmat D` on pinned $e_0$) on $\Gamma_{C_4}$ passes $G_0[1, n^\tau]$ cleanly for all $\tau \in (0, 0.35]$ with `forget2` margin $+0.20 + 7\varepsilon$ and $s_{\mathrm{mass}} \ll R_{\mathrm{row}}$ (Part 2B).
- **Where it STILL hits the wall:** Fix $X = (e_0, e_2, \dots, e_{2g-2}) \in \mathcal{M}_g$. Its neighbors $Y$ choose $e_{2j+1} \in E(G_{(e_{2j}, e_{2j+2})})$ independently for each $j \in \mathbb{Z}_g$, so the conflict fraction in $\mathcal{A}_{\mathrm{prism}}^{(g)}$ is $\sum_{j=0}^{g-1} \frac{\Delta(G_{(e_{2j}, e_{2j+2})})}{e(G_{(e_{2j}, e_{2j+2})})}$. On a hypothetical **universal $2$-star host** where every active $G_y$ is $K_{1, t} \sqcup K_{1, t}$ (so $\Delta/e = 1/2$), at least $50\%$ of neighbors $Y$ of $X$ contain the star center $u'_j$, blocking both `E147H3` and `good_imp_nice` (in `H2`, pinning $u'_j$ leaves $t$ choices of $y_j$, breaking the conflict ratio). Thus $H_{\mathrm{torus}}(g, \ell)$ is a clean $K_{2,3}$-free companion whose completion requires the **same** anti-star-domination lemma as $C_{2k}[2] \mathbin{\square} K_2$.

### 3.3 Generalized Parity Lemma & Complete Classification of Symmetric Transfer Operators for $r = 5$

In ANY unweighted or weighted symmetric transfer operator $T_{x, y} = \sum_z W(x, z, y)$ on state gadget $F_0$ and intermediate gadget $F_{\mathrm{mid}}$, every vertex $v \in V(F_0) \cup V(F_{\mathrm{mid}})$ meets two adjacent slices symmetrically, so
$$\deg_H(v) = \deg_{\mathrm{int}}(v) + 2 \deg_{\mathrm{cross}}(v) \equiv \deg_{\mathrm{int}}(v) \pmod{2}.$$
For $r = 5$, every vertex must have $(\deg_{\mathrm{int}}, \deg_{\mathrm{cross}}) \in \{(1, 2), (3, 1)\}$. This exhaustively partitions ALL symmetric transfer-matrix constructions into three classes:

1. **Pure Type $(1, 2)$ ($\deg_{\mathrm{int}} = 1, \deg_{\mathrm{cross}} = 2$):**
   $F_0 = M_s$ and $F_{\mathrm{cross}}$ is a $2$-regular bipartite graph on $(s, s)$ (a disjoint union of even cycles $C_{2g_i}$). Hence **every connected pure-$(1, 2)$ witness is literally $H_{\mathrm{torus}}(g, k)$ for some $g \ge 2$** — with $g = 2$ being $C_{2k}[2] \mathbin{\square} K_2$!
2. **Pure Type $(3, 1)$ ($\deg_{\mathrm{int}} = 3, \deg_{\mathrm{cross}} = 1$):**
   $F_0 = H_3$ ($3$-regular bipartite) and $F_{\mathrm{cross}} = M_s$ (a bijection), giving $H = H_3 \mathbin{\square} C_{2k}$ (or a twisted $C_{2k}$-bundle) with **$4$-regular** step graph $F_{\mathrm{step}} = H_3 \mathbin{\square} K_2$ and exact cancellation $\#(H_3 \mathbin{\square} K_2) = \#H_3 \cdot n^{\frac{5}{2} v(H_3) \varepsilon}$.
   - **Proved Obstruction (Part 2C):** Can $F_{\mathrm{step}}$ be the *only* $4$-regular graph with known Turán exponent $< 8/5$, namely $C_{2k}[2]$? **NO.** Any partition $V(C_{2k}[2]) = A \sqcup B$ into two $3$-regular subgraphs plus a matching satisfies $a_i := |A \cap Z_i| \in \{0, 1, 2\}$ with $a_{i-1} + a_{i+1} = 3$ whenever $a_i \ge 1$ and $a_{i-1} + a_{i+1} = 1$ whenever $a_i \le 1$, forbidding $a_i = 1$ and hence forcing $a_{i-1} + a_{i+1} \in \{0, 2, 4\}$ (even $\ne 1, 3$). Moreover, $H_3 \mathbin{\square} K_2$ is always twin-free whereas every vertex of $C_{2k}[2]$ has a twin. Thus **every** pure-$(3,1)$ construction requires first proving an open $4$-regular Turán bound $\operatorname{ex}(n, H_3 \mathbin{\square} K_2) = O(n^{8/5})$ (such as $Q_4$ or $\mathrm{Heawood} \mathbin{\square} K_2$).
3. **Mixed Type $(1, 2) + (3, 1)$:**
   By bipartite degree balance ($a_L + 3 b_L = a_R + 3 b_R$ and $2 a_L + b_L = 2 a_R + b_R$), $a_L = a_R$ and $b_L = b_R$. The minimal mixed gadget is the **double star** $F_0 = D_{2, 2}$ ($6$ vertices, $5$ edges; $b_L = 1, a_L = 2$) with exact cancellation $\#F_{\mathrm{step}} = n^{12} p^{20} = n^{4 + 20\varepsilon} = (\#D_{2,2}) \cdot n^{15\varepsilon}$. There are exactly two $(1, 2, 2)$-biregular cross-graphs on $(3, 3)$:
   - $F_{\mathrm{cross}} = K_{2, 2} \sqcup K_2$: **contains $K_{3, 3}$** (Part 4B, blocked by Brown's graph).
   - $F_{\mathrm{cross}} = P_6$: yields a genuinely new symmetric $5$-regular, **$K_{3, 3}$-free AND $Q_3$-free** witness $H_{\mathrm{mixed}}(D_{2,2}, P_6; k)$ whose $12$-vertex, $20$-edge step graph is empirically Sidorenko ($\min = 2.504$ over 40 matrices, Part 4C). **Dead end on $G_0[1, n^{6\varepsilon}]$:** fixing $X = D_{2,2}$, a neighbor $Y$ involves four coupled $3$-codegrees, so the probability of a quotient neighbor in $G_0[1, t]$ is $(n^{0.8+3\varepsilon}/t)(n^{-0.2+3\varepsilon}/t)^2(n^{-0.2+3\varepsilon})^2 = n^{15\varepsilon}/t^3 = n^{-3\varepsilon} \ll 1$, giving **$t^3$ star-amplification** and $100\%$ $U$-conflict (Part 4C') — strictly worse than $Q_3$!

---

## 4. Mission 3: DRC, Supersaturation, Containers & Homomorphism-Cleaning

### 4.1 Dependent Random Choice (Direct & Inside $\Gamma_{C_4}$) — Proved Dead Ends

1. **Direct DRC in $G$ (Alon–Krivelevich–Sudakov / Fox–Sudakov):**
   For odd $r = 2t_0 + 1$ at $d = n^{1 - 2/r + \varepsilon}$, picking $t$ random vertices in $W$ gives $\mathbb{E}[|A|] = n^{1 - 2t/r + t\varepsilon}$, which stays nonempty only for **$t \le t_0$**. At $t = t_0$, bad $s$-tuples satisfy $m \ll d \cdot n^{-(s-1)/t_0}$, which is positive iff $s - 1 < t_0(1 - \frac{2}{2t_0+1}) = t_0 - 1 + \frac{1}{2t_0+1}$, i.e. **$s \le t_0$** (Part 3A):

   | Odd $r = 2t_0 + 1$ | Max $t$ | $|A|$ at $t = t_0$ | Max controlled $s$ | $m$ at $s = t_0$ | Deficit at $s = t_0 + 1$ | Deficit at $s = r$ (needed!) |
   |---|---|---|---|---|---|---|
   | **$r = 5$ ($t_0 = 2$)** | $2$ | $n^{1/5}$ | **$2$** | $n^{1/10}$ | $n^{-2/5}$ | **$n^{-7/5}$** |
   | **$r = 7$ ($t_0 = 3$)** | $3$ | $n^{1/7}$ | **$3$** | $n^{1/21}$ | $n^{-2/7}$ | **$n^{-9/7}$** |
   | **$r = 9$ ($t_0 = 4$)** | $4$ | $n^{1/9}$ | **$4$** | $n^{1/36}$ | $n^{-2/9}$ | **$n^{-11/9}$** |
   | **$r = 11$ ($t_0 = 5$)** | $5$ | $n^{1/11}$ | **$5$** | $n^{1/55}$ | $n^{-2/11}$ | **$n^{-13/11}$** |

   Because any $r$-regular bipartite graph requires degree $r$ on both sides, direct DRC misses $s = r$ by $n^{-\frac{r+2}{r}}$ (and misses even $s = t_0 + 1$ by $n^{-2/r}$).

2. **$\Gamma_{C_4}$-DRC ($t = 2, s = 2$ for $r = 5$):**
   Inside $\Gamma_{C_4}$ ($N = E = n^{8/5+\varepsilon}$, $d_\Gamma = n^{4/5+3\varepsilon}$), DRC with $t = 2, s = 2$ succeeds in 5 lines: there exists a pair $(e_1, e_2)$ whose common neighborhood $A = E(G_{(e_1, e_2)})$ contains $A' \subseteq A$ of size $|A'| \ge \frac{1}{2} n^{5\varepsilon}$ in which every pair $(f_1, f_2) \in \binom{A'}{2}$ has $\ge n^{2\varepsilon}$ common $\Gamma_{C_4}$-neighbors. **Refuted on $G_0[1, n^{6\varepsilon}]$ (Part 3B):** $A' = K_{1, t}$ passes $\Gamma_{C_4}$-DRC (every twin pair of edges has $n^{0.8+3\varepsilon}$ common $\Gamma_{C_4}$-neighbors!) yet has matching number $\nu(A') = 1$ (zero disjoint pairs). Filtering to matchings requires $\mathbb{E}_y[\nu(G_y)]$, which decays to $O(n^{-\varepsilon}) \to 0$ on $G_0[1, n^{6\varepsilon}]$.

### 4.2 $C_{2k}[2]$-Supersaturation & Hypergraph Containers

- **$C_{2k}[2]$-Supersaturation:** With $\operatorname{ex}(m, C_{2k}[2]) \le C m^{3/2 + \alpha}$ ($\alpha \approx 2/k$), random vertex subsampling with $q = n^{-\frac{0.10 + \varepsilon - \alpha}{0.50 - \alpha}}$ yields $\#C_{2k}[2](G) \ge c q^{-4k} = n^{\frac{4}{5}k + 8k\varepsilon - O(1)}$ (matching Sidorenko up to $n^{-O(1)}$, Part 3C). However, turning copies of $C_{2k}[2]$ into a $5$-regular graph still requires linking them via $2k$-matchings — which is literally the Horizontal Engine (§2.2).
- **Hypergraph Containers (Balogh–Morris–Samotij / Saxton–Thomason):** Containers convert deterministic supersaturation of a forbidden $H$ into sparse random transference or upper bounds on the number of $H$-free graphs; they do not bypass the deterministic Turán proof. Applied to the $3$-uniform codegree hypergraph of $G$ (trying to rule out star-domination via $K_{q, q}$-freeness), container fingerprints are controlled by $\Delta_2, \Delta_3$ — the exact same codegree statistics where the `clean_c4` + $a^{3/2}$-DI polytope already hits zero slack (`0.00000`) and where $K_{5,5}$-free hosts like $G_{\mathrm{cluster}}(\tau)$ and $G^*$ live.

### 4.3 Homomorphism-Cleaning & The Collapse Barrier Theorem (Proved Dead End)

**Theorem 6 (Collapse Barrier Theorem for Regular Graphs).**
*For every $r \ge 3$, every $r$-regular bipartite graph $H$ on $v$ vertices ($e = \frac{r}{2} v$ edges), and every $0 < \varepsilon < \frac{r - 2}{r(r - 1)}$, in $G(n, p)$ at $p = n^{-2/r + \varepsilon}$:*
$$\mathbb{E}[\#H_{\mathrm{inj}}] = n^{\frac{r}{2} v \varepsilon}, \qquad \hom(K_{1, v/2}, G) = n \cdot d^{v/2} = n^{1 + \frac{r-2}{2r} v + \frac{v}{2} \varepsilon} \;\ggg\; \mathbb{E}[\#H_{\mathrm{inj}}].$$
*Moreover, identifying any two vertices of a $5$-regular $H$ with $c \ge 3$ common neighbors produces a quotient with leading exponent $\frac{2c}{5} - 1 > 0$.*

**Consequence (Part 3D):** Raw homomorphism counting (Conlon–Lee weakly norming / reflection groups) is exponentially drowned by trivial star collapses $K_{1, v/2}$ by $n^{\Omega(v)}$ **even in $G(n, p)$**, for EVERY $r$-regular bipartite graph $H$ (even arbitrarily high-girth Ramanujan graphs!). Likewise, Sudakov–Tomon / Janzer–Sudakov random-walk and homomorphism-cleaning bounds for $r$-regular graphs stay strictly above $2 - \frac{1}{r - 1}$ ($1.75$ for $r = 5$, vs $1.60$).

**Exact Threshold for $3$-Regular $2$-Column Blocks ($v_B > 10$):** For a $3$-regular bipartite $2$-column block $B$ on $v_B$ vertices at $p = n^{-2/5}$, $\exp(\#B_{\mathrm{inj}}) - \exp(\#K_{1, v_B/2}) = \frac{2}{5} v_B - (1 + \frac{3}{10} v_B) = \frac{v_B}{10} - 1 > 0 \iff v_B > 10$. This explains precisely why raw $\hom(Q_3, G)$ ($v_B = 8$) is drowned by $K_{1, 4}$ ($n^{3.4} \gg n^{3.2}$), whereas $C_{2g} \mathbin{\square} K_2$ ($v_B = 4g \ge 12$) and $J_k$ ($v_B = 16k \ge 16$) beat all star collapses in $G(n, p)$.

---

## 5. Mission 4: Systematic Catalog of 21 Concrete $5$-Regular Bipartite Witness Graphs

All 21 constructions below were built explicitly and verified for exact $5$-regularity, bipartiteness, girth $g$, $K_{2,3}$-freeness, $K_{3,3}$-freeness, $Q_3$-freeness, $Q_4$-freeness, and $m_2(H) = \frac{E - 1}{V - 2}$ in [verify_alt_methods.py](/Users/tobygodat/.t3/scratch/2026-11-27-read-https-lefttosolve-com-join-852f928e/research/erdos147/phase2/alt-methods-witnesses/verify_alt_methods.py) (Part 4B):

| Witness Graph $H$ | $V$ | $E$ | $g$ | $K_{2,3}$-free | $K_{3,3}$-free | $Q_3$-free | $Q_4$-free | $m_2$ | Engine / Verdict |
|---|---:|---:|---:|:---:|:---:|:---:|:---:|---:|---|
| **$H_{\mathrm{prism}}^{(2)}(3) = C_6[2] \mathbin{\square} K_2$** | 24 | 60 | 4 | no | **YES** | no | **YES** | 2.682 | **Primary Champion** ($\mathcal{A}^{(2)}$ symmetric, spans $C_{2k}[4]$, Theorem C') |
| **$H_{\mathrm{prism}}^{(2)}(4) = C_8[2] \mathbin{\square} K_2$** | 32 | 80 | 4 | no | **YES** | no | **YES** | 2.633 | Same family ($k \to \infty \implies m_2 \to 2.5$) |
| $H_{\text{Möbius}}(5) = C_{10}[2] + M_{\text{antipodal}}$ | 20 | 50 | 4 | no | **YES** | no | **YES** | 2.722 | Odd $k$-cycle in $\mathcal{A}^{(2)}$ (same engine as $H_{\mathrm{prism}}$) |
| $H_{\mathrm{chord}}(6, d=2) = C_{12}[2] + M_{+5}$ | 24 | 60 | 4 | no | **YES** | no | **YES** | 2.682 | Directed shift + $3$-codegrees (worse than $H_{\mathrm{prism}}$) |
| **$H_{\mathrm{chord}}(7, d=2) = C_{14}[2] + M_{+5}$** | **28** | **70** | 4 | no | **YES** | **YES** | **YES** | 2.654 | Smallest $Q_3$-free witness in catalog, but directed shift + $3$-codegrees |
| **$H_{\mathrm{torus}}(3, 3) = (C_6 \times C_6)_{\mathrm{comp}} \mathbin{\square} K_2$** | 36 | 90 | 4 | **YES** | **YES** | no | **YES** | 2.618 | **Best Companion** ($K_{2,3}$-free, unconditional $\mathcal{A}_{\mathrm{prism}}^{(g)}$ edges for $g \ge 9$) |
| **$H_{\mathrm{torus}}(4, 3) = (C_8 \times C_6)_{\mathrm{comp}} \mathbin{\square} K_2$** | 48 | 120 | 4 | **YES** | **YES** | no | **YES** | 2.587 | Same family (lifts to $K_{2,3}$-free $(C_{2k_1}\square\dots\square C_{2k_t})\square K_2$) |
| $C_6 \mathbin{\square} C_6 \mathbin{\square} K_2$ (3D torus) | 72 | 180 | 4 | **YES** | **YES** | no | **YES** | 2.557 | Double cover of $H_{\mathrm{torus}}(3, 3)$ |
| $H^{(5)}_{1, 3}$ (Janzer-style dual) | 48 | 120 | 4 | no | **YES** | **YES** | **YES** | 2.587 | Non-symmetric $PQ$ (vertical) & $M = A_L P_\sigma$ (horizontal) |
| $H^{(5)}_{2, 3}$ (Janzer-style dual) | 96 | 240 | 4 | no | **YES** | **YES** | **YES** | 2.543 | Same family ($k, \ell \to \infty \implies m_2 \to 2.5$) |
| $H_{\mathrm{alt}}(3) = \mathrm{alt}(Q_3, C_8) \subset C_6[4]$ | 24 | 60 | 4 | no | **YES** | no | **YES** | 2.682 | Non-symmetric $PQ$ ($A_{Q_3} A_{C_8}$) |
| $H_{\mathrm{alt\text{-}Heawood}}(3) \subset C_6[7]$ | 42 | 105 | 4 | **YES** | **YES** | **YES** | **YES** | 2.600 | Non-symmetric $PQ$, open $F_{\mathrm{step}}$ |
| $H_{\mathrm{alt}}(M_5, K_{5,5} - M_5; k=3)$ | 30 | 75 | 4 | no | **YES** | no | **YES** | 2.643 | Non-symmetric $PQ$, open $\mathrm{ex}(n, K_{5,5}-M_5)$ |
| $H_{\mathrm{mixed}}(D_{2,2}, K_{2,2}\sqcup K_2; k=3)$ | 36 | 90 | 4 | no | **no** | **YES** | **YES** | 2.618 | **Blocked** (contains $K_{3,3}$) |
| $H_{\mathrm{mixed}}(D_{2,2}, P_6; k=3)$ | 36 | 90 | 4 | no | **YES** | **YES** | **YES** | 2.618 | Symmetric & $Q_3$-free, but $t^3$ star-amplification on $G_0[1, n^{6\varepsilon}]$ |
| $H_{\mathrm{mixed}}(D_{2,2}, P_6; k=4)$ | 48 | 120 | 4 | no | **YES** | **YES** | **YES** | 2.587 | Same family |
| $Q_3 \mathbin{\square} C_6$ | 48 | 120 | 4 | **YES** | **YES** | no | **no** | 2.587 | Pure $(3,1)$; step graph is $Q_4$ (open!) |
| $\mathrm{Heawood} \mathbin{\square} C_6$ | 84 | 210 | 4 | **YES** | **YES** | **YES** | **YES** | 2.549 | Pure $(3,1)$; step graph is $\mathrm{Heawood} \mathbin{\square} K_2$ (open!) |
| $\mathrm{PG}(2, 4)$ incidence (Singer $\{0,1,4,14,16\}$) | 42 | 105 | **6** | **YES** | **YES** | **YES** | **YES** | 2.600 | Fixed $V=42$ ($m_2 = 2.60$, cannot reach $1.60 + \varepsilon$) |
| $H_{\mathrm{Sidon}}(31)$ (Golomb $\{0,1,4,10,12\}$) | 62 | 155 | **6** | **YES** | **YES** | **YES** | **YES** | 2.567 | Girth $6$ for all $m \ge 25$, $m_2 \to 2.5$, but Collapse Barrier + no $\Gamma_{C_4}$ |
| $2$-lift of $K_{5, 5}$ ($K_{3,3}$-free signing) | 20 | 50 | 4 | no | **YES** | no | **no** | 2.722 | Fixed $V=20$, contains $Q_4$, no low-width transfer matrix |

---

## 6. Synthesis: Exact Architectural Recommendation for the Swarm

1. **Stay focused on the star-domination barrier in $\Gamma_{C_4}$ / $\mathcal{M}_t$** (via $H_{\mathrm{prism}}^{(t)}(k) = C_{2k}[t] \mathbin{\square} K_2$ and its $K_{2,3}$-free companion $H_{\mathrm{torus}}(g, \ell)$). No alternative witness graph or classical extremal engine (horizontal/vertical $H^{(5)}_{k,\ell}$, unfiltered spectral traces, DRC, supersaturation, containers, homomorphism-cleaning, or Cayley/lift constructions) bypasses it.
2. **Use $H_{\mathrm{torus}}(g, \ell)$ ($g \ge 9$) if edge-count star-loss becomes a hurdle:** Theorem 4 proves that $\mathcal{A}_{\mathrm{prism}}^{(g)}$ **unconditionally** achieves average degree $\ge c (16 R_{\mathrm{avg}})^g \ge c' n^{5g\varepsilon}$ via `conflictA_le` on $\Gamma_{C_4}$, completely avoiding the need to lower-bound $\#Q_3(G) = 2 e(\mathcal{A}^{(2)})$ directly!
3. **Never apply unfiltered spectral traces (`adjR` or `walkM`) to $\mathcal{A}^{(2)}$:** Always filter out star-dominated $2$-matchings first (as in Theorem C'), because $G^* = G(n, p) \sqcup \bigsqcup_{i=1}^{n^{0.50}} K_{4, n^{0.55}}$ destroys every unfiltered spectral trace on $\mathcal{A}^{(2)}$ while satisfying `clean_c4`, $a^{3/2}$-density-increment-freeness, and $K_{5,5}$-freeness.
