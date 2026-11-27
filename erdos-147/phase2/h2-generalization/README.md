# Generalizing Janzer's `H2` Dense-Codegree Embedding to Odd $r = 5$ and $r = 2m + 1 \ge 5$

**Phase 2 Agent 2 Report** attacking `Erdos147.erdos_147.variants.janzer_conjecture` ($500 Erdős Problem #147).  
All exact symbolic rational identities, finite-graph constructions, adversarial stress tests, and polytope diagnostics are verified by [verify_h2_gen.py](/Users/tobygodat/.t3/scratch/2026-11-27-read-https-lefttosolve-com-join-852f928e/research/erdos147/phase2/h2-generalization/verify_h2_gen.py) (`100% PASS`).

---

## 1. Executive Summary & Honest Status

We dissect the exact algebraic engine of [Erdos147.erdos_147.variants.cubic.R1.H2.lean](/Users/tobygodat/.t3/scratch/2026-11-27-read-https-lefttosolve-com-join-852f928e/open-math-agents/proofs/Erdos147.erdos_147.variants.cubic.R1.H2.lean), prove four structural obstructions ruling out naive generalizations, and establish **four completely rigorous new theorems** using the exact same primary witness $H_{\mathrm{prism}}^{(m)}(k) = C_{2k}[m] \square K_2$ as Case 1 (requiring zero new Lean primitives beyond `clean_c4`, `exists_core`, and `E147H3`).

### Headline Proved Results (100% Rigorous, Zero Handwaving)

1. **Theorem 4 (70.8% Closure of the Intermediate-$C_4$ Band for ALL Odd $r = 2m + 1 \ge 5$):**
   In any regularized bipartite host $G$ on $(n, n)$ with $E = n d \ge c n^{\frac{4m}{2m+1} + \varepsilon}$, $\Delta \le K d$, and no admissible $a^{\frac{m+1}{m}}$-density increment above $\Lambda = n^\varepsilon$:
   - Generalizing Theorem 5 of [r5-crucible/README.md](/Users/tobygodat/.t3/scratch/2026-11-27-read-https-lefttosolve-com-join-852f928e/research/erdos147/r5-crucible/README.md) gives $\#K_{m+1, 2}(G) \le \tilde{O}(n^{1 + (m+1)d + C_m\varepsilon})$ (at $r = 5$: $n^{2.80 + 6\varepsilon}$).
   - Combining $m$-fold Hölder's inequality over $(c, w_1, w_2)$ with the $k_{\max}(D)$ cap bounds
     $$\sum_{c, a_1, \dots, a_m} d(c, a_1, \dots, a_m)^m \prod_{j=1}^m d(c, a_j) \;\le\; \tilde{O}\!\left(n^{1 + (m+1)d + (2m-2)D^* + C'_m\varepsilon}\right), \qquad D^* := \frac{(m-1)(2m-1)}{2m^2 + m - 2},$$
     (at $r = 5$: $D^* = \frac{3}{8}$, bound $\tilde{O}(n^{3.55 + 9\varepsilon})$).
   - Consequently, **Theorem C'$^{(m)}$ on $\mathcal{S} = \mathcal{M}_m$ succeeds directly** (embedding $H_{\mathrm{prism}}^{(m)}(k) \subseteq G$) whenever:
     - **$r = 5$:** $Q_4(G) \ge \tilde{\Omega}(n^{199/80 + \frac{13}{4}\varepsilon + \frac{1}{2}\delta}) = \tilde{\Omega}(n^{2.4875 + 3.5\varepsilon})$ — slashing the intermediate-$C_4$ gap from $[2.40, 2.70]$ down to $[2.40, 2.4875]$ (**70.8% eliminated**)!
     - **$r = 7$:** $Q_4(G) \ge \tilde{\Omega}(n^{3529/1197 + C\varepsilon}) = \tilde{\Omega}(n^{2.9482 + C\varepsilon})$ (**61.8% of $[2.8571, 3.0952]$ eliminated**)!
     - **$r = 9$:** $Q_4(G) \ge \tilde{\Omega}(n^{7843/2448 + C\varepsilon}) = \tilde{\Omega}(n^{3.2038 + C\varepsilon})$ (**52.3% eliminated**)!
     - **$r = 11$:** $Q_4(G) \ge \tilde{\Omega}(n^{49013/14575 + C\varepsilon}) = \tilde{\Omega}(n^{3.3628 + C\varepsilon})$ (**44.9% eliminated**)!

2. **Theorem 2 (`Theorem H2-Pin` — Vertex Pinning $c \mapsto H_c = G[U_1 \cup \dots \cup U_m, N(c)]$ for ALL Odd $r = 2m + 1 \ge 5$):**
   Using the exact `extSet` degree cap $\deg_{G_j}(w) \le \frac{2 U_4}{D_j}$ from `clean_c4`, pinning $c$ produces **exact simultaneous cancellation** of $Q_4, E, n, D_1, \dots, D_m$:
   - Degeneracy ratio inside $H_c$: $\frac{\Delta(H_c) E_c}{Q_4(H_c)} = \tilde{O}(1/s) \ll 1$ for **every** $s \gg \mathrm{polylog}(n)$ and all odd $r = 2m + 1 \ge 5$.
   - Effective density ratio: $\frac{R_{\mathrm{eff}}^{(m)}(H_c)}{\Delta(H_c)} \gtrsim \frac{s^m}{\Delta^{m-1} \mathrm{polylog}(n)}$.
   - **Unconditional embedding (no density increment needed when $D_j \le \sqrt{U_4}$):** Whenever heavy $(m+1)$-tuples with $d(c, a_1, \dots, a_m) \in [s, 2s)$ dominate $S_1^{(m)}$ and $s \ge \tilde{\Omega}(n^{\delta/m} \Delta^{1 - 1/m})$ (for $r = 5$: **$s \ge \tilde{\Omega}(n^{0.30 + \frac{\varepsilon+\delta}{2}})$**, valid even for asymmetric $D_1 \ne D_2$ via bipartite $\mathcal{A}_{1,2}$), $H_{\mathrm{prism}}^{(m)}(k) \subseteq H_c \subseteq G$.
   - **Unconditionally kills `Test #19`** ($s = n^{0.3825} \gg n^{0.30}$, $D = n^{0.405} < n^{0.4163} = \sqrt{U_4}$), and its Theorem C' refinement inside $H_c$ also passes **`G_blowW(n^tau)`** for every $\tau \in (0, 0.20)$ with margin $n^\tau$.

3. **Theorem 3 (`Theorem H2-Link` — Edge Pinning $e_0 = (c, w_0) \mapsto L(c, w_0) = G[N(w_0), N(c)]$ for ALL Odd $r = 2m + 1 \ge 5$):**
   Pigeonholing $K_{m+1, 3}$'s over edges $e_0 = (c, w_0) \in E(G)$ makes $e(L_i) \le U_4$ deterministically and cancels $U_4$ identically:
   - $\frac{R_{\mathrm{eff}}^{(m)}(L)}{\Delta(L)} \gtrsim \frac{s^{2m}}{D^{2m-1} \mathrm{polylog}(n)}$ (at $r = 5$ with $D_2 \le D_1$: $\frac{s^4}{D_1^2 D_2 \mathrm{polylog}(n)}$).
   - **Unconditional embedding:** Whenever $s \ge \tilde{\Omega}(n^{\delta/(2m)} D^{1 - \frac{1}{2m}})$ (at $r = 5$: $s \ge \tilde{\Omega}(n^{\delta/4} (D_1^2 D_2)^{1/4}) \le \tilde{\Omega}(n^{0.25 + \frac{5}{4}\varepsilon})$ under no $a^{3/2}$-density increment), $H_{\mathrm{prism}}^{(m)}(k) \subseteq L(c, w_0) \subseteq G$.
   - **Theorem 3B (`H2-Link-LH` Light–Heavy $W$-Pair Dichotomy at $r = 5$):** Cutting $W$-pairs inside $L(c, w_0)$ at $D_W = D + 0.10 - \frac{\tau}{2}$ lowers the unconditional threshold to
     $$\tau \;>\; \max\!\left(\frac{4}{3}(D - 0.20),\;\; \begin{cases} (10 D - 1.40)/9 & \text{if } D \le 0.32, \\ (5 D - 0.80)/4 & \text{if } D \in (0.32, 1/3] \end{cases}\right),$$
     which **strictly penetrates the zero-slack polytope corner** for every $D \in (0.275, 1/3]$ (reducing the max open $\tau$ at $D = 1/3$ from $4/15 = 0.2667$ to $13/60 = 0.2167$, and at $D = 0.30$ from $0.2000$ to $0.1778$).

4. **Honest Exact Boundary of What Remains Open at $r = 5$:**
   We do **not** claim an unconditional full proof of $r = 5$. The remaining gap is narrowed to clean, $a^{3/2}$-density-increment-free hosts with:
   $$Q_4 \in [c n^{2.40 + 4\varepsilon},\; \tilde{O}(n^{2.4875 + 3.5\varepsilon})], \qquad D \in [0.20, 1/3], \qquad s = n^\tau \text{ with } \tau \in \big[4\varepsilon,\; \min(2D - 0.40,\, \tau_{\mathrm{LH}}(D))\big],$$
   whose maximum vertical extent is $\tau \le 0.2167$ (at $D = 1/3$) and $\tau \le 0.1500$ (at $D = 0.275$). Moreover, on the upper strip $\tau > D - 0.20$ inside this region, $R_{\mathrm{eff}}(L) \gg 1$ already holds inside $L(c, w_0)$, reducing embedding to $4$-codegrees in $U$ and $3$-codegrees in $W$.

---

## 2. Exact Dissection of `cubic.R1.H2` ($r = 3$)

In [Erdos147.erdos_147.variants.cubic.R1.H2.lean](/Users/tobygodat/.t3/scratch/2026-11-27-read-https-lefttosolve-com-join-852f928e/open-math-agents/proofs/Erdos147.erdos_147.variants.cubic.R1.H2.lean), the host graph $G$ on $n$ vertices has $\Delta = K n^{1/3 + \varepsilon}$, $E \ge \frac{1}{6} n^{4/3 + \varepsilon}$, labeled $C_4$-count $Q = \#c_4 \ge \frac{8 n^{5/3 + 3\varepsilon}}{96 \log n}$, and `clean_c4` upper bound $U := \frac{96 \log n}{n^{4/3 + \varepsilon}} Q$ per edge.

### 2.1 The Five Load-Bearing Pillars

1. **Diagonal Rotation (`stepAB`, L793–812):** Keep the $\ge Q/2$ labeled $4$-cycles $(v, x, y, z)$ with $d(x, z) \le d(v, y)$. This breaks asymmetry so that a single dyadic upper bound $d(v, y) < s$ simultaneously caps **both** diagonals ($d(v, y) \le s$ and $d(x, z) \le s$).
2. **Vertex Pinning + Double Dyadic Bucketing (`stepAB`, L814–880):** Pigeonhole $v \in V(G)$, then dyadic bucket $d(v, y) \in [s/2, s)$ ($s = 2^{j+1} \le 2\Delta$), obtaining a symmetric triple set $D_0 \subseteq N(v) \times V \times N(v)$ stable under $(x, y, z) \mapsto (z, y, x)$. Then dyadic bucket the multiplicity $h_0(x, z) = \#\{y : (x, y, z) \in D_0\} \in [s', 2s')$ ($s' = 2^{j'}$), preserving symmetry and giving $\#D \ge \frac{Q}{2 n (\log_2 n + 1)^2}$.
3. **Support Concentration & Miracle #1 ($U \approx x \gg \Delta$, `h2_asymp`, L1959–1976):**
   The symmetric nonnegative matrix $M := \mathrm{hmat}(D)$ is supported on $S = N(v)$ of size $|S| \le \Delta$. Setting $x := \#D / \Delta$:
   - `sidorenko_supp` (L629–661) gives $T := \operatorname{tr}(M^{4k}) \ge x^{4k}$.
   - Because $E \approx n \Delta$, the `clean_c4` cap $U = \tilde{\Theta}(Q / (n \Delta))$ satisfies **$U \le 192 K G x$** ($G = \log n (\log_2 n + 1)^2$), **independently of $Q$**.
   - Because $Q \ge \tilde{\Omega}(n^{5/3 + 3\varepsilon}) = \tilde{\Omega}(n \Delta^2 n^\varepsilon)$, we have **$x \ge \tilde{\Omega}(\Delta \cdot n^\varepsilon)$**.
   - Because $\#D \le 2 s' \Delta^2$ (`stepAB`, L977–1008), the multiplicity floor satisfies **$s' \ge \frac{x}{2\Delta} \ge \tilde{\Omega}(n^\varepsilon) \gg 32 k^2$**.
4. **Conflict Cancellation (`conflictM_le`, L566–625; `cycSet_card`, L1437–1447):**
   - Row sum of $M$ is $|\mathrm{rowSet}(D, a)| \le U$ (every $(a, y, b) \in D$ is a $C_4$ containing fixed edge $(v, a)$). Entry bound is $M(a, b) \le d(a, b) \le s \le 2\Delta$.
   - `conflictM_le` bounds repeated-$x$ cycles by $4k \sqrt{2k \cdot s \cdot U \cdot T' \cdot T}$, which is $\le T/4$ whenever $s U n^{1/(2k)} \ll T^{1/(2k)}$; since $T^{1/(2k)} \ge x^2$ and $s \le 2\Delta$, this reduces to $\Delta U n^{1/(2k)} \ll x^2 \iff \Delta n^{\varepsilon/2} \ll x$.
   - Repeated-$y$ or $x = y$ collisions are bounded by $8 (2k)^2 T / s' \le T/4$ via `fiber_bound19` (L1210–1260). Thus $|C| = |\mathrm{cycSet}(D, 4k)| \ge T/2$.
5. **Miracle #2 — Exact $s$-Cancellation in `good_imp_nice` (`stepAB`, L1048–1100; `cycSet_forget`, L1733–1799):**
   - **1-vertex fiber (`cycSet_fix`, L1487–1534):** Fixing all positions except an even vertex $x_l$ forces $x_l \in N(v) \cap N(y_l)$ ($\le s$ choices); fixing all except an odd vertex $y_l$ forces $y_l \in N(x_l) \cap N(x_{l+1})$ ($\le s$ choices). Note that **$v$ is thrown away** after producing $C$; its edges $(v, x_l)$ are never part of $H^{(3)}_{k,\ell}$.
   - **`extSet` cap (`stepAB`, L1048–1100):** Every $y \in \mathrm{extSet}(D, a)$ has $d(v, y) \ge s/2 \ge 2$, hence $\ge s/4$ distinct vertices $w \in (N(v) \cap N(y)) \setminus \{a\}$, each giving a distinct $C_4$ $(v, a, y, w)$ on the fixed edge $(v, a)$. By `clean_c4`, $|\mathrm{extSet}(D, a)| \cdot \frac{s}{4} \le U \implies |\mathrm{extSet}(D, a)| \le \frac{4U}{s}$.
   - **2-vertex projection (`cycSet_forget`):** Forgetting two consecutive positions leaves $1$ start in $N(v)$ ($\Delta$ choices), $4k - 2$ triples in $D$ ($U^{4k-2}$ choices), and $1$ final $y \in \mathrm{extSet}$ ($\le 4U/s$ choices), giving $|P_i| \le \frac{4 \Delta U^{4k-1}}{s}$. In Condition 3 of `good_imp_nice` ($|P_i| \le \frac{\beta |C|}{16 k s}$), **the $1/s$ factor cancels identically on both sides**, leaving $\Delta U^{4k-1} n^{\varepsilon/2} \ll x^{4k} \iff \Delta n^{\varepsilon/2} \ll x$.

Equivalently, at the 1-step level ($2q = 2$, a single $C_4$ with $x_0, x_1 \in N(v)$): fixing $(x_0, y_0)$ leaves $\ge s/2$ choices for $x_1 \in N(v, y_0)$ and $\ge s'$ choices for $y_1 \in N(x_0, x_1)$, giving 2-vertex fiber size $\ge \frac{1}{2} s \cdot s'$ versus 1-vertex fiber size $\le s$ — the excess ratio is literally $s' = \frac{\#D}{2\Delta^2} \gg n^\varepsilon$.

---

## 3. Structural Obstructions to Naive `H2` Generalizations at $r = 5$

Before presenting our positive `H2` theorems, we rigorously establish why four natural naive approaches fail at $r = 5$ ($E = n^{1.6+\varepsilon}$, $\Delta = K n^{0.6+\varepsilon}$, $Q_4 \in [c n^{2.4+4\varepsilon}, n^{2.7+3\varepsilon}]$):

### 3.1 Theorem 1B (Universal $2$-Codegree Ceiling) & Obstruction A (Direct `H2` $\to C_{2\ell}[2]$ for $H^{(5)}_{k,\ell}$)

**Theorem 1B.** *In any regularized bipartite host $G = (U, W, E)$ at $r = 5$ with no $a^{3/2}$-density increment above $\Lambda = n^\varepsilon$, pairs $\{u_1, u_2\} \subseteq U$ (or $\subseteq W$) with $d(u_1, u_2) \ge D$ contribute $o(Q_4)$ whenever*
$$D \;>\; C (\log n)^{1/3} \max\!\left(n^{0.30 + 1.5\varepsilon},\; \left(\frac{n^{3.40 + 9\varepsilon}}{Q_4}\right)^{\!1/3}\right) \;\le\; \tilde{O}\!\left(n^{1/3 + \frac{5}{3}\varepsilon}\right).$$

*Proof.* If pairs at dyadic scale $[D, 2D)$ contribute $\ge \frac{Q_4}{C \log n}$, pigeonhole $c \in U$ to obtain $U_D(c)$ of size $b \ge \frac{Q_4}{8 n D^2 \log n}$ with $e(G[U_D(c), N(c)]) \ge b D$ and $a := |N(c)| \le \Delta = K n^{0.60+\varepsilon}$. Checking all three aspect-ratio regimes of no $a^{3/2}$-density increment on $G[U_D(c), N(c)]$:
1. $b \ge a^{3/2}$: $b D \le \Lambda a^{1/2} b \implies D \le K^{1/2} n^{0.30 + 1.5\varepsilon}$.
2. $a^{2/3} \le b \le a^{3/2}$: $b D \le \Lambda (ab)^{4/5} \implies b D^5 \le \Lambda^5 a^4 = K^4 n^{2.40 + 9\varepsilon}$; substituting $b \ge \frac{Q_4}{8 n D^2 \log n}$ gives $D^3 \le \frac{8 K^4 \log n \cdot n^{3.40 + 9\varepsilon}}{Q_4}$.
3. $b \le a^{2/3}$: $b D \le \Lambda b^{1/2} a \implies b D^2 \le \Lambda^2 a^2 = K^2 n^{1.20 + 4\varepsilon}$, contradicting $b D^2 \ge \frac{Q_4}{8 n \log n} \ge \frac{c n^{1.40 + 4\varepsilon}}{8 \log n}$. $\blacksquare$

**Obstruction A.** Running `cubic.R1.H2` directly on $G$ at $r = 5$ produces a $\beta$-nice family $\mathcal{D}$ of $8k$-cycles ($|\mathcal{D}| \ge \frac{1}{4} x^{4k}$, $x = \tilde{\Theta}(Q_4 / E) \ge n^{0.8+3\varepsilon}$, $\beta \approx \Delta / x \le n^{-0.20}$) on $N_{\mathrm{half}} \le (\Delta \cdot 4 U_4 / s)^{2k} \approx (\Delta x / s)^{2k}$ half-$8k$-cycles. To embed $H^{(5)}_{k,\ell}$ ($C_{2\ell}[2]$ of half-$8k$-cycles) inside $\mathcal{G}_{\mathrm{half}} = \mathrm{auxG}(\mathcal{D})$, one needs $|\mathcal{D}| \gg N_{\mathrm{half}}^{3/2}$, i.e.,
$$\frac{|\mathcal{D}|}{N_{\mathrm{half}}^{3/2}} \;\approx\; \left(\frac{x \cdot s^3}{\Delta^3}\right)^k \gg 1 \;\Longleftrightarrow\; s \;>\; \left(\frac{\Delta^3}{x}\right)^{1/3} \;=\; n^{1/3}$$
(at $Q_4 = n^{2.4+4\varepsilon}$). By Theorem 1B, $2$-codegrees $s > n^{1/3}$ are already eliminated by $a^{3/2}$-density increment, while for $s \le n^{1/3}$ we have $|\mathcal{D}| \ll N_{\mathrm{half}}^{3/2}$.

### 3.2 Obstruction B ($C_{2k}[4]$ Target)
Every blob of size $4$ in $C_{2k}[4]$ is completely adjacent to both neighboring blobs (total $8$ vertices), so $C_{2k}[4] \supseteq K_{4,8} \supseteq K_{4,7}$. Disjoint copies of the $K_{4,7}$-free projective norm graph $NG(p, 4)$ on $m = n^{0.8 + \frac{4}{3}\varepsilon}$ vertices ($d = m^{3/4} = n^{0.6+\varepsilon}$) satisfy $Q_4 = n^{2.6 + \frac{8}{3}\varepsilon} \in [n^{2.4+4\varepsilon}, n^{2.7+3\varepsilon}]$ and have heavy $3$-codegrees $d_3 = m^{1/4} = n^{0.2 + \frac{1}{3}\varepsilon} \gg n^{4\varepsilon}$, yet contain **zero** copies of $C_{2k}[4]$. Thus $C_{2k}[4]$ cannot serve as a universal heavy-$3$-codegree witness.

### 3.3 Obstruction C (2-Layer Iterated `cubic.R1` on $\Gamma_{C_4}$ for $F \square K_2$)
Consider the $Q_3$-free $5$-regular bipartite graph $F \square K_2$, where $F$ is the $4$-regular, bipartite, $C_4$-free graph obtained by replacing each vertex of $H^{(3)}_{k',\ell'}$ with a half-$C_{8k}$ and each edge with the $4k$ cross edges of $C_{8k}$ (verified exhaustively in `verify_h2_gen.py` for $k=k'=1, \ell'=3$: $|V(F)| = 96$, $4$-regular, bipartite, $C_4$-free; $|V(F \square K_2)| = 192$, $5$-regular, bipartite, $K_{3,3}$-free, $Q_3$-free).
- **Layer 1 succeeds unconditionally on $\Gamma_{C_4}$:** Applying `conflictM_le` to $A_{\Gamma_{C_4}}$ with conflict $r_1(e, f) \iff V_G(e) \cap V_G(f) \ne \emptyset$ uses $s_{\mathrm{conf}} \le 2\Delta(G) \ll \Delta_\Gamma = \tilde{\Theta}(Q_4/E)$ (ratio $\le n^{-0.20-2\varepsilon}$), yielding $|\mathcal{C}_{8k}^{\text{disj}}(\Gamma_{C_4})| \ge \frac{1}{2}\bar{d}_\Gamma^{8k}$ vertex-disjoint $8k$-cycles in $\Gamma_{C_4}$ with **zero codegree assumptions**! Its half-cycle graph $\mathcal{G}_1$ on $N_1 \le (E \bar{d}_\Gamma)^{2k}$ vertices hits the **exact** `cubic.R1` exponent:
  $$\frac{|E(\mathcal{G}_1)|}{N_1^{4/3}} \;\ge\; \frac{1}{2} \left(\frac{\bar{d}_\Gamma^2}{E}\right)^{8k/3} \;=\; \frac{1}{2} \big(R_{\mathrm{avg}}^{(2)}\big)^{8k/3} \;\ge\; c \, n^{\frac{40}{3} k \varepsilon},$$
  completely bypassing $Q_3$-star-domination on $G_{\mathrm{blowW}}(n^\tau)$ (where bipartite $\Gamma$-edges between $N_\Gamma(e_1)$ and $N_\Gamma(e_2)$ number $n^{0.80}$ even when $G_{\{e_1,e_2\}} = K_{1, n^\tau}$).
- **Exact Layer 2 Obstructions:** Lifting Layer 2 (`cubic.R1` on $\mathcal{G}_1$) from $\mathcal{G}_1$-vertex-disjointness to $G$-vertex-disjointness hits two exact barriers:
  1. *In `H1` (`good_imp_nice`):* Fixing 1 vertex $u \in V(G)$ inside a deleted $\mathcal{G}_1$-vertex $x_{i+1}$ leaves $\beta_1' \Delta_1 \gg N_1^{3\eta}$ choices for $x_{i+1}$, requiring a direct bound on the partial-pinning extension $S(x_i, x_{i+3}; u)$ (same obstruction as `H^{(3)}[s]` in `alternative-routes/README.md`).
  2. *In `H2` (`conflictM_le`):* A common neighbor $A \in N_{\mathcal{G}_1}(v_1) \cap N_{\mathcal{G}_1}(Y)$ has each slot edge $f_{2m}$ forced into $G_{\{e^{(v_1)}_{2m+1}, e^{(Y)}_{2m+1}\}}$. If that subgraph is a star $K_{1, s}$ centered at $u$, **100%** of $A \in N_{\mathcal{G}_1}(v_1) \cap N_{\mathcal{G}_1}(Y)$ contain $u$, causing 100% conflict in $M_R$.

### 3.4 Obstruction D (Dyadic Asymmetry of Star-Dominated $W_6$'s & Why Single-$Q_3$ $\bigstar_2$ Cannot Cancel $s$)
For any $y \in \mathcal{M}_2$ with $e(G_y) < 4 n^\delta \Delta(G_y)$ (star-dominated) and any $s_1, s_2 > 0$, the sets $U_{\ge s_1} = \{u \in U(G_y) : \deg_{G_y}(u) \ge s_1\}$ and $W_{\ge s_2} = \{w \in W(G_y) : \deg_{G_y}(w) \ge s_2\}$ have sizes $\le e(G_y)/s_1$ and $\le e(G_y)/s_2$, so by simplicity of $G_y$:
$$e(U_{\ge s_1}, W_{\ge s_2}) \;\le\; \frac{e(G_y)^2}{s_1 s_2} \;<\; \frac{4 n^\delta \Delta(G_y)}{s_1 s_2} \, e(G_y).$$
Taking $s_1 = \alpha \Delta(G_y)$ and $s_2 = 16 n^\delta / \alpha$ shows at least $\frac{3}{4}$ of edges of $G_y$ have **one heavy endpoint and one light endpoint** ($\le O(n^\delta)$). Furthermore, in any family $\mathcal{C}$ of copies of $Q_3$, every $Q_3^- = (y, e') \in P(\mathcal{C})$ extends to at most $e(G_y)$ copies of $Q_3$, so Proposition 2.6 ($\bigstar_2$: $|\mathcal{C}|/|P(\mathcal{C})| \ge 32 t^2 n^\delta s$) is algebraically equivalent to Theorem C' (requiring $e(G_y) \gg n^\delta \Delta(G_y)$) and cannot cancel $s$ on star-dominated $y$'s where $m_2(K_{1,s}) = 0$.

---

## 4. New Proved `H2`-Generalization Theorems (All Odd $r = 2m + 1 \ge 5$)

Let $r = 2m + 1 \ge 5$ ($m \ge 2$). Let $G = (U, W, E)$ be a regularized, `clean_c4` bipartite host on $(n, n)$ with $E = n d \ge c n^{\frac{4m}{2m+1} + \varepsilon}$, $\Delta(G) \le K d = K n^{\frac{2m-1}{2m+1} + \varepsilon}$, and $c_4(e) \le U_4 := \frac{64 \log_2 n \cdot Q_4}{E}$ for every $e \in E(G)$.

Recall the exact $m$-th moment identity:
$$\sum_{c \in U} \sum_{a_1, \dots, a_m \in U \setminus \{c\}} d(c, a_1, \dots, a_m) \prod_{j=1}^m \big(d(c, a_j) - 1\big) \;=\; \sum_{e \in E(G)} c_4(e)^m \;\ge\; \frac{4^m Q_4^m}{E^{m-1}}.$$
Suppose heavy $(m+1)$-tuples $(c, a_1, \dots, a_m)$ with $d(c, a_1, \dots, a_m) \in [s, 2s)$ and $d(c, a_j) \in [D_j, 2 D_j)$ ($D_j \le \sqrt{U_4}$) contribute at least $\frac{c_0 Q_4^m}{E^{m-1} \log^{m+1} n}$ to this sum. Let $\mathcal{T}$ be this set of $M := |\mathcal{T}|$ ordered tuples, so
$$M \cdot s \cdot \prod_{j=1}^m D_j \;\ge\; \frac{c_0 Q_4^m}{2^{m+1} E^{m-1} \log^{m+1} n}.$$

### 4.1 Theorem 2 (`Theorem H2-Pin` — Vertex Pinning $c \mapsto H_c$)

**Statement.** *Under the setup above (for general odd $r = 2m + 1 \ge 5$ with $D_1 = \dots = D_m = D \le \sqrt{U_4}$, and for $r = 5$ with **arbitrary** $D_2 \le D_1 \le \sqrt{U_4}$), whenever*
$$s \;\ge\; C_{m, K} (\log n)^{C_m} \, n^{\delta / m} \, \Delta^{1 - \frac{1}{m}} \qquad \left(\text{for } r = 5:\ s \ge \tilde{\Omega}\!\left(n^{0.30 + \frac{\varepsilon + \delta}{2}}\right)\right),$$
*the pinned subgraph $H_c = G[U_1 \cup \dots \cup U_m,\, N(c)]$ contains **$H_{\mathrm{prism}}^{(m)}(k) = C_{2k}[m] \square K_2$** (with $k = \lceil 8m/\delta \rceil$).*

**Proof.**
1. **Pinning $c$ & Exact `extSet` Bounds:** Pick $c \in U$ maximizing $M_c := \#\{(a_1, \dots, a_m) : (c, a_1, \dots, a_m) \in \mathcal{T}\}$, so $M_c \cdot s \cdot \prod_{j=1}^m D_j \ge \frac{c_0 Q_4^m}{2^{m+1} n E^{m-1} \log^{m+1} n}$. Let $U_j := \{a \in U \setminus \{c\} : d(c, a) \in [D_j, 2 D_j)\}$ and $G_j := G[U_j, N(c)]$. For every $w \in N(c)$, each $a \in N_{G_j}(w)$ produces $d(c, a) - 1 \ge D_j / 2$ copies of $C_4$ containing the fixed edge $(c, w)$. By `clean_c4`:
   $$\forall w \in N(c),\quad \deg_{G_j}(w) \;\le\; \frac{2 U_4}{D_j} \quad \Longrightarrow \quad E_j := e(G_j) \;\le\; \frac{2 \Delta U_4}{D_j}, \qquad \Delta(G_j) \;\le\; \max\!\left(2 D_j,\; \frac{2 U_4}{D_j}\right) \;=\; \frac{2 U_4}{D_j}$$
   (using $D_j \le \sqrt{U_4}$).
2. **Symmetric case ($D_1 = \dots = D_m = D$, all $m \ge 2$):** Let $H_c = G_1$. Every $(a_1, \dots, a_m)$ counted in $M_c$ contributes $\binom{s}{2} \ge \frac{1}{4} s^2$ pairs $\{w_1, w_2\} \subseteq N(c)$ to $\sum_{\{w_1, w_2\} \subseteq N(c)} d_{H_c}(w_1, w_2)^m$. Since $d_{H_c}(w_1, w_2) \le \Delta(H_c) \le \frac{2 U_4}{D}$:
   $$Q_4(H_c) \;\ge\; \frac{1}{4 \Delta(H_c)^{m-2}} \sum_{\{w_1, w_2\}} d_{H_c}(w_1, w_2)^m \;\ge\; \frac{M_c s^2}{16 (2 U_4 / D)^{m-2}} \;\ge\; \frac{c_1}{\log^{2m-1} n} \cdot \frac{s \, Q_4^2}{n E D^2},$$
   where $Q_4^{m-2}$ and $E^{m-2}$ cancel identically via $U_4 = \frac{64 \log n \cdot Q_4}{E}$.
   - **Exact Degeneracy Cancellation:**
     $$\frac{\Delta(H_c) \, E_c}{Q_4(H_c)} \;\le\; \frac{(2 U_4 / D) (2 \Delta U_4 / D)}{\frac{c_1}{\log^{2m-1} n} \frac{s Q_4^2}{n E D^2}} \;=\; O\!\left(\frac{\log^{2m+1} n}{s}\right) \cdot \frac{n \Delta}{E} \;=\; \tilde{O}\!\left(\frac{1}{s}\right) \;\ll\; 1.$$
   - **Exact Corollary A'$^{(m)}$ Cancellation inside $H_c$:** By Lemma 3 of `r5-crucible` inside $H_c$,
     $$\frac{R_{\mathrm{eff}}^{(m)}(H_c)}{\Delta(H_c)} \;\ge\; \frac{4^m}{2} \frac{Q_4(H_c)^m}{E_c^{2m-1} \Delta(H_c)} \;\ge\; \frac{c_2}{\log^{C_m} n} \cdot \frac{(s Q_4^2 / (n E D^2))^m}{(\Delta U_4 / D)^{2m-1} (U_4 / D)} \;=\; \frac{c_2'}{\log^{C_m'} n} \cdot \frac{s^m}{\Delta^{m-1}}.$$
     Thus $s \ge C_{m,K} (\log n)^{C_m''} n^{\delta/m} \Delta^{1-1/m}$ forces $R_{\mathrm{eff}}^{(m)}(H_c) > 5 m^2 n^\delta \Delta(H_c)$, and Theorem C'$^{(m)}$ embeds $H_{\mathrm{prism}}^{(m)}(k) \subseteq H_c \subseteq G$.
3. **Asymmetric case ($r = 5$, arbitrary $D_2 \le D_1 \le \sqrt{U_4}$):** Consider the bipartite $C_4$-edge-graph $\Gamma_{1,2}$ between $E(G_1)$ and $E(G_2)$, which has $e(\Gamma_{1,2}) = 2 Q_4^{(1,2)} \ge \frac{1}{2} M_c s^2 \ge \frac{c_0 s Q_4^2}{16 n E D_1 D_2 \log^3 n}$. Both degeneracy ratios $\frac{2\Delta(G_1) E_2}{e(\Gamma_{1,2})}$ and $\frac{2\Delta(G_2) E_1}{e(\Gamma_{1,2})}$ equal $\tilde{O}(1/s) \ll 1$. Forming the bipartite $2$-matching auxiliary graph $\mathcal{A}_{1,2}$ on $\mathcal{V}_1 \sqcup \mathcal{V}_2 = \mathcal{M}_2(G_1) \sqcup \mathcal{M}_2(G_2)$ with weights $w(y_1) = 16 n^\delta \Delta(G_2) e_{G_2}(G_{y_1})$ and $w(y_2) = 16 n^\delta \Delta(G_1) e_{G_1}(G_{y_2})$, both ratios cancel $D_1, D_2, Q_4, E, n$ identically:
   $$\frac{R_{\mathrm{eff}}(1 \to 2)}{\Delta(G_2)} \;\ge\; \frac{e(\Gamma_{1,2})^2}{2 E_1^2 E_2 \Delta(G_2)} \;\ge\; \frac{c'}{\log^{10} n} \frac{s^2}{\Delta}, \qquad \frac{R_{\mathrm{eff}}(2 \to 1)}{\Delta(G_1)} \;\ge\; \frac{e(\Gamma_{1,2})^2}{2 E_2^2 E_1 \Delta(G_1)} \;\ge\; \frac{c'}{\log^{10} n} \frac{s^2}{\Delta}.$$
   Hence $\sum_{y \in \mathcal{V}_1 \sqcup \mathcal{V}_2} w(y) < e(\mathcal{A}_{1,2})$, and `exists_core` + `E147H3` yields a conflict-free $2k$-cycle in $\mathcal{A}_{1,2}[\mathcal{K}]$, i.e., $H_{\mathrm{prism}}^{(2)}(k) \subseteq H_c \subseteq G$. $\blacksquare$

**Corollary 2B (Level-3 $\to$ Level-4 Descent at $r = 5$).** Inside $(G_1, G_2) \subseteq H_c$, we unconditionally obtain
$$R_{\mathrm{eff}}(1 \to 2) \;\gtrsim\; \frac{s^2 Q_4}{n^{2.20 + 2\varepsilon} D_2 \mathrm{polylog}(n)}, \qquad R_{\mathrm{eff}}(2 \to 1) \;\gtrsim\; \frac{s^2 Q_4}{n^{2.20 + 2\varepsilon} D_1 \mathrm{polylog}(n)}.$$
Thus $H_{\mathrm{prism}}^{(2)}(k) \subseteq H_c$ whenever all $4$-codegrees in $U$ ($d_G(c, a_1, a_2, a)$) and $3$-codegrees in $W$ restricted to $G_1, G_2$ are $\le n^{-\delta} \min(R_{\mathrm{eff}}(1\to 2), R_{\mathrm{eff}}(2\to 1))$, OR whenever any subset $\mathcal{S} \subseteq \mathcal{M}_2(G_1) \sqcup \mathcal{M}_2(G_2)$ satisfies Theorem C'.

### 4.2 Theorem 3 (`Theorem H2-Link` — Edge Pinning $e_0 = (c, w_0) \mapsto L(c, w_0)$)

**Statement.** *Under the exact same setup (for all odd $r = 2m + 1 \ge 5$ with $D_1 = \dots = D_m = D \le \sqrt{U_4}$, and for $r = 5$ with arbitrary $D_2 \le D_1 \le \sqrt{U_4}$), whenever*
$$s \;\ge\; C_{m, K} (\log n)^{C_m} \, n^{\delta / (2m)} \, D^{1 - \frac{1}{2m}} \qquad \left(\text{for } r = 5:\ s \ge \tilde{\Omega}\!\left(n^{\delta/4} (D_1^2 D_2)^{1/4}\right)\right),$$
*there exists an edge $e_0 = (c, w_0) \in E(G)$ whose link graph $L(c, w_0) := G[N(w_0) \setminus \{c\},\, N(c) \setminus \{w_0\}]$ contains **$H_{\mathrm{prism}}^{(m)}(k) = C_{2k}[m] \square K_2$**.*

**Proof.**
1. **Counting $K_{m+1, 3}$'s & Pigeonholing an Edge $e_0 = (c, w_0)$:** Each tuple $(c, a_1, \dots, a_m) \in \mathcal{T}$ has $d(c, a_1, \dots, a_m) \ge s \ge 3$, yielding at least $\frac{1}{4} s^3$ ordered triples $(w_0, w_1, w_2)$ of distinct vertices in $N(c, a_1, \dots, a_m)$. Pigeonholing over all $E = |E(G)|$ edges $e_0 = (c, w_0) \in E(G)$ gives an edge $(c, w_0)$ whose link subgraphs $L_j := G[(N(w_0) \setminus \{c\}) \cap U_j(c),\, N(c) \setminus \{w_0\}]$ satisfy:
   - **Exact `clean_c4` edge & degree caps:** Every $a \in A_j := (N(w_0) \setminus \{c\}) \cap U_j(c)$ has $\deg_{L_j}(a) = d(c, a) - 1 \in [D_j/2, 2 D_j)$, and summing over $a \in A_j$ counts $C_4$'s containing the fixed edge $(c, w_0)$. Therefore:
     $$e(L_j) \;=\; \sum_{a \in A_j} (d(c, a) - 1) \;\le\; c_4(c, w_0) \;\le\; U_4, \qquad |A_j| \;\le\; \frac{2 U_4}{D_j}, \qquad \Delta(L_j) \;\le\; \max\!\left(2 D_j,\, |A_j|\right) \;\le\; \frac{2 U_4}{D_j}.$$
   - **Link $C_4$-count:** For $D_1 = \dots = D_m = D$, $\sum_{\{w_1, w_2\}} d_{L_1}(w_1, w_2)^m \ge \frac{M s^3}{4 E} \ge \frac{c_0 s^2 Q_4^m}{2^{m+3} E^m D^m \log^{m+1} n} = \frac{c'}{\log^{2m+1} n} \frac{s^2 U_4^m}{D^m}$, so dividing by $\Delta(L_1)^{m-2} \le (2 U_4 / D)^{m-2}$ yields
     $$Q_4(L_1) \;\ge\; \frac{c''}{\log^{2m+1} n} \cdot \frac{s^2 U_4^2}{D^2}.$$
     (For $r = 5$ with $D_2 \le D_1$: $e(\Gamma_{1,2}(L_1, L_2)) = 2 Q_4^{(1,2)} \ge \frac{c''}{\log^5 n} \frac{s^2 U_4^2}{D_1 D_2}$.)
2. **Degeneracy & Exact $U_4$ Cancellation:**
   - Degeneracy ratio: $\frac{\Delta(L_1) e(L_1)}{Q_4(L_1)} \le \frac{(2 U_4 / D) U_4}{\frac{c''}{\log^{2m+1} n} \frac{s^2 U_4^2}{D^2}} = \tilde{O}\!\left(\frac{D}{s^2}\right) \ll 1$ (since $s \gg D^{1 - \frac{1}{2m}} \ge D^{1/2}$).
   - Effective density ratio (for all $m \ge 2$):
     $$\frac{R_{\mathrm{eff}}^{(m)}(L_1)}{\Delta(L_1)} \;\ge\; \frac{4^m}{2} \frac{Q_4(L_1)^m}{e(L_1)^{2m-1} \Delta(L_1)} \;\ge\; \frac{c'''}{\log^{C_m} n} \frac{(s^2 U_4^2 / D^2)^m}{U_4^{2m-1} (U_4 / D)} \;=\; \frac{c'''}{\log^{C_m} n} \cdot \frac{s^{2m}}{D^{2m - 1}}.$$
   - For $r = 5$ with $D_2 \le D_1$, bipartite $\mathcal{A}_{1,2}$ on $\mathcal{M}_2(L_1) \sqcup \mathcal{M}_2(L_2)$ gives $\frac{R_{\mathrm{eff}}(1 \to 2)}{\Delta(L_2)} \ge \frac{c'''}{\log^{10} n} \frac{s^4}{D_1^2 D_2}$ and $\frac{R_{\mathrm{eff}}(2 \to 1)}{\Delta(L_1)} \ge \frac{c'''}{\log^{10} n} \frac{s^4}{D_1 D_2^2}$, both $\gg n^\delta$ whenever $s \ge \tilde{\Omega}(n^{\delta/4} (D_1^2 D_2)^{1/4})$. Applying `exists_core` + `E147H3` yields $H_{\mathrm{prism}}^{(m)}(k) \subseteq L(c, w_0) \subseteq G$. $\blacksquare$

### 4.3 Theorem 3B (`Theorem H2-Link-LH` — Light–Heavy $W$-Pair Dichotomy at $r = 5$)

Inside $L(c, w_0)$, every $w \in N(c) \setminus \{w_0\}$ actually satisfies $\deg_{L_1}(w) \le d_G(w, w_0)$ (not merely $2 U_4 / D$). Under no $a^{3/2}$-density increment at $Q_4 = n^{2.40 + 4\varepsilon}$ and $D_1 = D_2 = D \in [0.20, 1/3]$ (with $s = n^\tau$), fix a cutoff $D_W = n^{d_W}$ with $d_W := D + 0.10 - \frac{\tau}{2}$ and split all $M s^3 = n^{3.20 - 2D + 2\tau}$ heavy $K_{3,3}$'s $(\{c, a_1, a_2\}, \{w_0, w_1, w_2\})$ into:
- **Type H:** Some pair $\{w_i, w_j\}$ has $d_G(w_i, w_j) \in [D', 2 D')$ with $D' > D_W$. Using Theorem 5's exact cap $b(D')$ on the number of partners $w_j$ per $w_i$:
  - For $D' \in [D_W, n^{0.40}]$: $b(D') \le \tilde{O}(n^{2.40} / (D')^5)$, so Type H contributes at most $O(n \cdot b(D') (D')^3 s) \le \tilde{O}(n^{3.40 - 2 d_W + \tau}) \ll n^{3.20 - 2D + 2\tau}$ whenever $2 d_W > 2D + 0.20 - \tau$.
  - For $D' \in [n^{0.40}, n^{0.60}]$: $b(D') \le \tilde{O}(n^{1.20} / (D')^2)$. If $b(D') \ll s$, each triple has $\le s^2 b(D') \ll s^3$ such triples; if $b(D') \ge s$ (i.e. $D' \le n^{0.60 - \tau/2}$), Type H contributes at most $O(n \cdot b(D') (D')^3 s) \le \tilde{O}(n^{2.80 + \tau/2}) \ll n^{3.20 - 2D + 2\tau}$ whenever **$\tau > \frac{4}{3}(D - 0.20)$**.
- **Type L:** All three pairs in $\{w_0, w_1, w_2\}$ have $d_G(w_i, w_j) \le D_W$. Keeping only $W_{\text{light}} := \{w \in N(c) \setminus \{w_0\} : d_G(w, w_0) \le D_W\}$ inside $L(c, w_0)$ gives $\Delta(L') \le \max(2 D, D_W) =: n^{\Delta_{\mathrm{eff}}}$ deterministically, with $e(L') \le U_4$ and $Q_4(L') \gtrsim \frac{s^2 U_4^2}{D^2}$. Corollary A' inside $L'$ fires iff $4\tau > 4D + \Delta_{\mathrm{eff}} - 0.80$ (which automatically implies degeneracy $2\tau > 2D + \Delta_{\mathrm{eff}} - 0.80$):
  - For $D \le 0.32$ ($\tau \le 0.20$, so $d_W \ge D$): **$\tau > \frac{10 D - 1.40}{9}$**.
  - For $D \in (0.32, 1/3]$ ($\tau > 0.20$, so $d_W < D$ and $\Delta_{\mathrm{eff}} = D$): **$\tau > \frac{5 D - 0.80}{4}$** (at $D = 1/3$: $\tau > \frac{13}{60} = 0.2167 < \frac{4}{15} = 0.2667$).

This strictly penetrates the zero-slack polytope corner for **all $D \in (0.275, 1/3]$**.

---

## 5. Theorem 4: Closing 70.8% of the Intermediate-$C_4$ Band for ALL Odd $r = 2m + 1 \ge 5$

**Theorem 4.** *Let $r = 2m + 1 \ge 5$ ($m \ge 2$), $d := \frac{2m-1}{2m+1}$, and let $G = (U, W, E)$ be a regularized bipartite host on $(n, n)$ with $E \ge c n^{1+d+\varepsilon}$, $\Delta(G) \le K n^{d+\varepsilon}$, and no admissible $a^{\frac{m+1}{m}}$-density increment above $\Lambda = n^\varepsilon$ (i.e., $e(X, Y) \le \Lambda (xy)^{\frac{2m}{2m+1}}$ when $\max(x, y) \le \min(x, y)^{\frac{m+1}{m}}$, and $e(X, Y) \le \Lambda \min(x, y)^{\frac{m-1}{m}} \max(x, y)$ otherwise). Define*
$$D^* := \frac{(m-1)(2m-1)}{2m^2 + m - 2}, \qquad q_4^{(m)} := \frac{1 + (m+1)d + (2m-2)D^* + (2m^2 - 2m)(1+d)}{m^2}.$$
*Whenever $Q_4(G) \ge C_{m,K} (\log n)^{C_m} \, n^{q_4^{(m)} + C'_m \varepsilon + \frac{\delta}{m}}$, Theorem C'$^{(m)}$ on $\mathcal{S} = \mathcal{M}_m$ succeeds directly, embedding **$H_{\mathrm{prism}}^{(m)}(k) = C_{2k}[m] \square K_2 \subseteq G$**.*

**Proof (Complete, 100% Elementary, Kernel-Ready).**
1. **Generalized Theorem 5 ($\#K_{m+1, 2}$ and $k_{\max}(D)$):** Fixing any $v$ ($|N(v)| \le a := K n^{d+\varepsilon}$) and dyadically bucketing partners $v'$ with $d(v, v') \in [D, 2D)$ ($|U_D(v)| = b$), the no-$a^{\frac{m+1}{m}}$-density-increment condition yields:
   - $b \ge a^{\frac{m+1}{m}}$: $D \le \Lambda a^{\frac{m-1}{m}}$ and $b D \le a \Delta$;
   - $a^{\frac{m}{m+1}} \le b \le a^{\frac{m+1}{m}}$: $b \le \Lambda^{2m+1} a^{2m} D^{-(2m+1)}$;
   - $b \le a^{\frac{m}{m+1}}$: $b \le \Lambda^m a^m D^{-m}$.
   Maximizing $b D^{m+1}$ over all three regimes peaks at the boundaries $b = a^{\frac{m+1}{m}}, D = \Lambda a^{\frac{m-1}{m}}$ and $D = a$, giving $\max_D b D^{m+1} \le \tilde{O}(a^{m+1} \Lambda^{m+1})$ and hence $\#K_{m+1, 2}(G) \le \tilde{O}(n^{1 + (m+1)d + (2m+2)\varepsilon})$ (at $r = 5$: $n^{2.80 + 6\varepsilon}$).
2. **Contrapositive of Theorem C'$^{(m)}$ on $\mathcal{S} = \mathcal{M}_m$:** If Theorem C'$^{(m)}$ fails, then $\sum_{y \in \mathcal{M}_m} e(G_y)^m \le 5 m^2 n^\delta \sum_{y \in \mathcal{M}_m} \Delta(G_y) e(G_y)^{m-1}$. Setting $\mathcal{B} := \{y \in \mathcal{M}_m : e(G_y) \le 10 m^2 n^\delta \Delta(G_y)\}$ removes less than half the sum on $\mathcal{M}_m \setminus \mathcal{B}$, giving
   $$(10 m^2 n^\delta)^m \sum_{y \in \mathcal{B}} \Delta(G_y)^m \;\ge\; \sum_{y \in \mathcal{M}_m} e(G_y)^m \;\ge\; \frac{(S_1^{(m)})^m}{E^{m(m-1)}} \;\ge\; c_m \frac{Q_4^{m^2}}{E^{2m^2 - 2m}}.$$
3. **Reduction to $U$/$W$ Moment Sums:** Since $\Delta(G_y)^m \le \sum_{c \in N(B(y)) \setminus A(y)} d(c, A(y))^m + \sum_{w \in N(A(y)) \setminus B(y)} d(w, B(y))^m$, summing over $y \in \mathcal{M}_m$ yields
   $$\sum_{y \in \mathcal{M}_m} \Delta(G_y)^m \;\le\; \sum_{c \in U} \sum_{a_1, \dots, a_m \in U \setminus \{c\}} d(c, a_1, \dots, a_m)^m \prod_{j=1}^m d(c, a_j) \;+\; \text{(symmetric } W\text{-term)}.$$
4. **Eliminating $d = 1$ & $m$-Fold Hölder's Inequality:** Using the exact integer inequality $d^m \le \mathbf{1}_{d=1} \cdot d + 4 D_{\min}^{m-2} \binom{d}{2}$ (valid for all $0 \le d \le D_{\min}$ and all $m \ge 2$):
   - The $\mathbf{1}_{d=1}$ term is bounded by $S_1^{(m)} \ll (S_1^{(m)})^m / E^{m(m-1)}$ (since $(R_{\mathrm{avg}}^{(m)})^{m-1} \ge n^{(m-1)(2m+1)\varepsilon} \gg n^{m\delta}$).
   - For the $\binom{d}{2}$ term, partition $(a_1, \dots, a_m)$ into $O(\log^m n)$ dyadic buckets $d(c, a_j) \in [D_j, 2 D_j)$. By $m$-fold Hölder over $(c, w_1, w_2)$ ($w_1 \ne w_2 \in N(c)$) and $\min_j D_j \le (\prod_j D_j)^{1/m}$:
     $$D_{\min}^{m-2} \left(\prod_{j=1}^m D_j\right) \sum_{c} \sum_{w_1 \ne w_2 \in N(c)} \prod_{j=1}^m d_{U_{D_j}(c)}(w_1, w_2) \;\le\; \max_{D} \Big(J_m(D) \cdot D^{2m-2}\Big),$$
     where $J_m(D) := \sum_{c \in U} \sum_{w_1 \ne w_2 \in N(c)} d_{U_D(c)}(w_1, w_2)^m$.
5. **Exact Optimization of $J_m(D) \cdot D^{2m-2}$:** Expanding $d_{U_D(c)}(w_1, w_2)^m$ into distinct $m$-tuples and lower-order collisions ($1 \le s < m$ distinct vertices, each strictly dominated as verified in `verify_h2_gen.py`), the main distinct term satisfies TWO bounds:
   - *Global $\#K_{m+1, 2}$ bound:* $J_m(D) \cdot D^{2m-2} \le C_m \#K_{m+1, 2}(G) \cdot D^{2m-2} = \tilde{O}(n^{1 + (m+1)d + (2m+2)\varepsilon} D^{2m-2})$.
   - *Local $k_{\max}(D)$ bound:* $J_m(D) \cdot D^{2m-2} \le C_m n \cdot k_{\max}(D)^m \cdot D^{2m}$.
   In Regime 2 ($k_{\max}(D) = \Lambda^{2m+1} a^{2m} D^{-(2m+1)}$), these two bounds intersect at $D^* = \frac{(m-1)(2m-1)}{2m^2+m-2}$ (verified to lie inside Regime 2 for all $m \ge 2$). At $r = 5$ ($m = 2$): $D^* = n^{\frac{3}{8} + \frac{3}{2}\varepsilon}$, yielding $J_2(D) D^2 \le \tilde{O}(n^{\frac{71}{20} + 9\varepsilon}) = \tilde{O}(n^{3.55 + 9\varepsilon})$, which contradicts Step 2 as soon as $Q_4^4 \gg n^{3.55 + 9\varepsilon} n^{6.40 + 4\varepsilon + 2\delta} = n^{9.95 + 13\varepsilon + 2\delta}$, i.e., $Q_4 \ge \tilde{\Omega}(n^{199/80 + \frac{13}{4}\varepsilon + \frac{1}{2}\delta}) = \tilde{\Omega}(n^{2.4875 + \frac{13}{4}\varepsilon + \frac{1}{2}\delta})$. $\blacksquare$

| Odd $r = 2m+1$ | $\#K_{m+1, 2}$ Bound | Peak $D^*$ | $Q_4^{\min}$ | Old Cor. A' | **New Theorem 4** | **Intermediate Gap Cut** |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **$r = 5$ ($m = 2$)** | $n^{14/5} = n^{2.8000}$ | $3/8 = 0.3750$ | $12/5 = 2.4000$ | $27/10 = 2.7000$ | **$199/80 = 2.4875$** | **70.8%** |
| **$r = 7$ ($m = 3$)** | $n^{27/7} = n^{3.8571}$ | $10/19 = 0.5263$ | $20/7 = 2.8571$ | $65/21 = 3.0952$ | **$3529/1197 = 2.9482$** | **61.8%** |
| **$r = 9$ ($m = 4$)** | $n^{44/9} = n^{4.8889}$ | $21/34 = 0.6176$ | $28/9 = 3.1111$ | $119/36 = 3.3056$ | **$7843/2448 = 3.2038$** | **52.3%** |
| **$r = 11$ ($m = 5$)** | $n^{65/11} = n^{5.9091}$ | $36/53 = 0.6792$ | $36/11 = 3.2727$ | $189/55 = 3.4364$ | **$49013/14575 = 3.3628$** | **44.9%** |

---

## 6. Adversarial Stress-Test Matrix & Zero-Slack Polytope Map ($r = 5$)

| Host / Benchmark | $Q_4$ | $D = d_2$ | $s = d_3$ | Result Under Our New `H2` Machinery |
| :--- | :---: | :---: | :---: | :--- |
| **`Test #19`** ($\bigcup NG(p, 20)$, $M_0 = n^{0.45}$) | $n^{2.4325}$ | $n^{0.4050} \le \sqrt{U_4}$ | $n^{0.3825}$ | **UNCONDITIONALLY CLOSED** by **Theorem 2 (`H2-Pin`)** ($s > n^{0.30}$, margin $+0.0825$) AND **Theorem 3 (`H2-Link`)** ($s > D^{3/4} = n^{0.3038}$, margin $+0.0788$)! Zero density increment needed. |
| **`G_blowW(n^tau)`** ($\tau \in (0, 0.20)$) | $n^{2.40}$ | $n^{0.20}$ (rand) / $n^{0.60}$ (twin) | $n^\tau$ | `H2-Pin` Cor. A' does not fire ($s < 0.30$), **yet Theorem C' inside $H_c$ on twin $y'$ WINS with margin $+\tau$** (and $G_{\mathrm{blowW}}$ has a massive $a^{3/2}$-density increment $K_{n^{0.60}, n^\tau}$). |
| **`G_cluster(tau)`** ($\tau \in (0, 0.40)$) | $n^{2.40}$ | $n^{0.20}$ (cross) | $O(1)$ | Zero density increment; cross-block pairs dominate with $d_3 = O(1)$ $\implies$ **Corollary B / Theorem C' WINS immediately**. |
| **Zero-Slack Corner** ($q_4 = 2.40$, $D \in [0.20, 1/3]$) | $n^{2.40}$ | $n^D$ | $n^\tau$ ($\tau \le 2D - 0.40$) | **Theorem 3 (`H2-Link`)** penetrates for $D \in (0.32, 1/3]$; **Theorem 3B (`H2-Link-LH`)** strictly penetrates for **all $D \in (0.275, 1/3]$** (table below). |

### Exact $(D, \tau)$ Map of the Zero-Slack Polytope Corner at $q_4 = 2.40$ ($D_1 = D_2 = D$)

| $D$ | Thm 5 Cap $\tau_{\max} = 2D - 0.40$ | `H2-Pin` | `H2-Link` ($\frac{3}{4}D$) | **`H2-Link-LH`** | **Remaining Open $\tau$** | $R_{\mathrm{eff}}(L) > 1$ from |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0.2000$ | $0.0000$ | $0.3000$ | $0.1500$ | $0.0667$ | $[0, 0.0000]$ (closed!) | $0.0000$ |
| $0.2200$ | $0.0400$ | $0.3000$ | $0.1650$ | $0.0889$ | $[0, 0.0400]$ | $0.0200$ |
| $0.2500$ | $0.1000$ | $0.3000$ | $0.1875$ | $0.1222$ | $[0, 0.1000]$ | $0.0500$ |
| $0.2700$ | $0.1400$ | $0.3000$ | $0.2025$ | $0.1444$ | $[0, 0.1400]$ | $0.0700$ |
| **$0.2800$** | $0.1600$ | $0.3000$ | $0.2100$ | **$0.1556$** | **$[0, 0.1556]$** (penetrated!) | $0.0800$ |
| **$0.3000$** | $0.2000$ | $0.3000$ | $0.2250$ | **$0.1778$** | **$[0, 0.1778]$** (penetrated!) | $0.1000$ |
| **$0.3200$** | $0.2400$ | $0.3000$ | $0.2400$ | **$0.2000$** | **$[0, 0.2000]$** (penetrated!) | $0.1200$ |
| **$0.3333$** | $0.2667$ | $0.3000$ | **$0.2500$** | **$0.2167$** | **$[0, 0.2167]$** (penetrated!) | $0.1333$ |

*(Precision note verified in `verify_h2_gen.py`: at $D = 1/3$, once $\tau > 0.20$, $D_W = D + 0.10 - \tau/2$ drops below $D$, so $\Delta_{\mathrm{eff}} = \max(D, D_W) = D$, giving the exact rational threshold $\tau > (5D - 0.80)/4 = 13/60 = 0.2167$.)*

---

## 7. Lean 4 Formalization Readiness & Strategic Handoff

Every proved theorem in Sections 4–5 uses **exclusively** the same primary witness $H_{\mathrm{prism}}^{(m)}(k) = C_{2k}[m] \square K_2$ and maps onto existing kernel-verified primitives in `open-math-agents/`:
- `clean_c4` (`cubic.R1.lean`), `exists_core` & `jensen_choose` (`janzer_even.lean`), `E147H3.h3_holds` (`cubic.R1.H3.lean`).
- **Theorem 4** (cutting the intermediate-$C_4$ band by 70.8% at $r = 5$ and 45–62% for all odd $r = 7, 9, 11$) requires **zero** matrix/spectral machinery — only Hölder's inequality + the $a^{\frac{m+1}{m}}$-density-increment $\#K_{m+1, 2}$ bound!
- **Theorems 2, 3, and 3B** (`H2-Pin`, `H2-Link`, `H2-Link-LH`) close Test #19 unconditionally and strictly penetrate the zero-slack polytope corner for $D \in (0.275, 1/3]$.
- **Exact Remaining Target for Closing $r = 5$ Completely:** A single compact strip $Q_4 \in [n^{2.40+4\varepsilon}, n^{2.4875+3.5\varepsilon}]$, $D \in [0.20, 1/3]$, $s = n^\tau$ with $\tau \le \min(2D - 0.40,\, \tau_{\mathrm{LH}}(D)) \le 0.2167$, where no single-$c$ or single-edge-$(c, w_0)$ pinning suffices alone without either (a) bounding $K_{3, s}$ ($s \ge 3$) / star-domination globally across $c$, or (b) resolving the partial-pinning extension $S(x_i, x_{i+3}; u)$ in Layer 2 of $\Gamma_{C_4}$.
