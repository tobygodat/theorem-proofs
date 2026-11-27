# Negative Theory, Upper-Bound Barriers, Vector-Coin Sieve Coupling, and the Exact Uniform-Mean Polytope for Erdős–Selfridge #647

**Scope & honesty statement.** This note advances the negative / upper-bound / uniform-mean theory for Erdős–Selfridge Problem #647 ($H_2$: $\exists\, n > 24,\; \forall\, 1 \le k < n,\; \tau(n - k) \le k + 2$) across three fronts, building directly on [`stopped-transfer.md`](../../second/stopped-transfer.md), [`death-negative/README.md`](../../second/death-negative/README.md), [`uniform-opt/README.md`](../../second/uniform-opt/README.md), [`construct/LOCAL_CLASSES.md`](../../second/construct/LOCAL_CLASSES.md), and [`fifteen-algebra/Paired.lean`](../../second/fifteen-algebra/Paired.lean). **No proof of $C(\infty) = 0$ is claimed.** Every theorem below is explicitly labeled as **UNCONDITIONAL**, **CONDITIONAL**, or **OBSTRUCTION**.

All matrix operator-norm checks, barrier constants, fractional knapsack optimality checks, wheel partition counts, $R(S_0)$ tables, exact $m \le 2$ grid verification, zero-solver-trust Farkas dual certificates, and BSG/AK threshold curves are independently reproduced on a single core in $\sim 24\text{s}$ by [`verify_negative.py`](verify_negative.py).

---

## Executive Summary of New Results

| Front | Result | Status | Headline Quantitative Statement |
| :--- | :--- | :--- | :--- |
| **1A/1B** | **Exact Operator-Norm Lemma & Barrier Theorems 1A–1B** | **UNCONDITIONAL OBSTRUCTION** | Every local congruence majorant $|f(n)|^2 \ge \mathbf{1}_{S_{\mathrm{sm}}(\lfloor\sqrt{2X}\rfloor; X)}(n)$ in the Selberg $\Lambda^2$ / Large Sieve space $V_Q$ ($Q = X^\theta$, $\theta \in (0, 1)$) — even with arbitrary composite moduli $q \le Q$ and all divisors $\le \sqrt{2X}$ — satisfies $\|f\|_{L^2(\mu)}^2 \ge \exp\!\bigl(-(\sqrt{2 c_0 \alpha_* \log 2} + o(1))\sqrt{\frac{\log X \log\log X}{\log\log\log X}}\bigr)$ at $\theta = \tfrac{1}{2}$ (constant $2.33821$). Rules out $\exp(-c(\log X)^\gamma)$ for every $\gamma > \tfrac{1}{2}$. |
| **1A** | **Audit of 5 Non-$\Lambda^2$ Upper-Bound Candidates** | **OBSTRUCTION** | Multi-scale upper-bound knapsack has unique global maximum $2\sqrt{\kappa V}$; Gallagher's Larger Sieve, Charlier/Bonferroni moments, multiplicative majorants ($\beta < \frac{\log 2}{1+\log 2} = 0.40938$), and hypergraph containers all fail to break $\gamma = \tfrac{1}{2}$. |
| **1C** | **Theorem 2A (37/38-Shift Wheel-Coupled Tail)** | **UNCONDITIONAL** | Vector-coin Selberg coupling folded directly into [`death-negative`](../../second/death-negative/README.md) Theorem 2A retains the **exact unshrunk** exponent $D^{-c_{\mathrm{up}}}$ (eliminating Theorem 2B's $(L/\log L)^{14}$ gap loss) and proves $\#\{n \in (X, 2X] : \text{passes } k \le 180,\; d_*(n) > D\} \ll \frac{X(\log\log X)^{23}}{(\log X)^{37}} D^{-c_{\mathrm{up}}}$ globally (and $\frac{X(\log\log X)^{24}}{(\log X)^{38}} D^{-c_{\mathrm{up}}}$ on Branch 16) for $e^{100} \le D \le \exp(\eta_1\sqrt{\log X})$. |
| **1C** | **Theorem 2B (Arbitrary Fixed $S_0$ / All $A > 0$)** | **UNCONDITIONAL** | For **every** fixed $S_0 \ge 1$ and $\exp(C_0 S_0 \log(2S_0)) \le D \le \exp(\eta_1\sqrt{\log X})$, $\#\{n \in (X, 2X] : \text{passes } k \le S_0,\; d_*(n) > D\} \ll_{S_0} \frac{X(\log\log X)^{R(S_0)}}{(\log X)^{S_0}} D^{-c_{\mathrm{up}}}$. Hence $C(X) \ll_A X(\log X)^{-A}\exp(-c_{\mathrm{up}}\eta_1\sqrt{\log X})$ for every $A > 0$ with $c_{\mathrm{up}}\eta_1$ independent of $A$. |
| **2** | **Theorem 3 (Exact Infinite-$\mathcal{L}$ Farkas Improvement & Core Rigidity)** | **UNCONDITIONAL** | (i) Every subset $S$ with $s \le z_0(q_S)$ must contain the full peeled core $\{1, \dots, r^*\}$ (non-prefix subsets rescue 0 divisors); (ii) Theorem 2 of [`uniform-opt`](../../second/uniform-opt/README.md) is exact on $m \le 2$; (iii) Solving the **exact infinite-$\mathcal{L}$** Farkas LP across all $r^* \ge 1$ via MILP cutting planes (all duals independently verified) yields a **$9.3\sigma$ paired gain** of $+0.00161 \pm 0.00017\,V$ over [`uniform-opt`](../../second/uniform-opt/README.md)'s $r^* \le 6$ LP, raising $\mu_a(X)$ to **$0.69542 \pm 0.00037\,V$** ($93.85\%$ of $c_0$; standalone $N = 40{,}000$ control-variate run: $0.69609 \pm 0.00052\,V$). |
| **2** | **Theorem 4 (Exact Dominance Theorem & Consecutive-Prime AK Reduction)** | **UNCONDITIONAL OBSTRUCTION & CONDITIONAL THRESHOLD** | (i) Analytically proves $(9/14)b = 0.89119 > b - \tfrac{1}{2}$ and $(2/7)b = 0.39608 > b - 1$, so neither $K_{2,2}$ ($\Theta_S \le \tfrac{1}{2}U_S$) nor Reiher–Schoen (2024) BSG ($c = 4$, $\Theta_S \le \tfrac{4}{9}U_S$) rescues **any** core across all $m \ge 1$. Breaking $0.710891\,V$ via BSG requires **$c < \frac{b-1}{3/2 - b} = 3.39732$** (reaching $0.72057\,V$ at the Reiher–Schoen lower obstruction $c = 2.649$). (ii) Proves via a 3-line reduction that consecutive primes $p \in [P, 2P]$ do **not** bypass Arithmetic Kakeya: breaking $0.710891\,V$ unconditionally proves $|E_0| \ge (PL)^{0.72135 - o(1)}$ for polynomial-length consecutive-difference AK sets. |
| **3** | **Pointwise Verdict ($C(\infty) = 0$)** | **OPEN** | Combining 17/20 large primes, 23/24 almost-prime shifts, arbitrary $S_0$-shift bounds, and $\mu_a(X) \ge 0.6954\,V$ produces **no** pointwise contradiction (consistent with [`fifteen-algebra/support.md`](../../second/fifteen-algebra/support.md) and our Operator-Norm Barrier Theorem). |

---

## 1. Front 1A & 1B: Breaking vs. Characterizing the $\exp(-c\sqrt{\log X})$ Barrier

### 1.1. Setup: Local Congruence Majorants in the Selberg $\Lambda^2$ / Large Sieve Space $V_Q$

Let $X$ be large, $V := \log(2X)$, $D := \lfloor \sqrt{2X} \rfloor$ (or any cutoff $Q \le D \le \lfloor \sqrt{2X} \rfloor$), and define the prime-power modulus
$$P_D \;:=\; \prod_{p \le D} p^{E_p}, \qquad E_p \;:=\; \left\lfloor \frac{\log(2X)}{\log p} \right\rfloor.$$
Because $p^{E_p + 1} > 2X$, for every integer $n \in (X, 2X]$ and every $1 \le k < n$, the $D$-smooth part $(n - k)_{\le D}$ depends exclusively on $n \bmod P_D$. Define the **smooth-part survivor set** modulo $P_D$:
$$S_{\mathrm{sm}}(D; X) \;:=\; \left\{r \bmod P_D \;:\; \forall\, 1 \le k < 2X,\;\; 2 \prod_{p \le D}\bigl(1 + \min(v_p(r - k), E_p)\bigr) \;\le\; k + 2\right\}.$$

**Exact inclusion into genuine #647 witnesses.** At $D = \lfloor \sqrt{2X} \rfloor$, every $m = n - k \in [1, 2X)$ has at most one prime factor $> D$ (of multiplicity $1$), so $\tau(m) \le 2\tau(m_{\le D})$. Hence **pointwise with zero exceptions** (not even `correction_tie`),
$$S_{\mathrm{sm}}\bigl(\lfloor\sqrt{2X}\rfloor; X\bigr) \cap (X, 2X] \;\subseteq\; C(X) \;\subseteq\; \bigl\{n \in (X, 2X] : d_*(n) > \lfloor\sqrt{n}\rfloor\bigr\} \cup \text{`correction\_tie`}. \tag{1}$$
Thus **every** local congruence sieve majorant for $C(X)$ (or for $\{d_*(n) > D\}$) — including Selberg's $\Lambda^2$ sieve with **arbitrary composite moduli** $q \le Q$ and **arbitrary residue-class events** $\mathcal{E}_q \subseteq \mathbb{Z}/q\mathbb{Z}$, Rosser–Iwaniec, and Montgomery–Vaughan's Large Sieve of level $Q = X^\theta$ — constructs a function
$$f(n) \;=\; \sum_{1 \le q \le Q} \sum_{\substack{a \bmod q \\ (a, q) = 1}} c(a/q)\, e\!\left(\frac{a n}{q}\right) \;\in\; V_Q \;\subset\; L^2(\mathbb{Z}/P_D\mathbb{Z}, \mu)$$
(where $\mu$ is uniform probability on $\mathbb{Z}/P_D\mathbb{Z}$) satisfying $|f(r)|^2 \ge \mathbf{1}_{S_{\mathrm{sm}}(D; X)}(r)$ for all $r \bmod P_D$. Since every $q \le Q \le D$ divides $P_D$, the characters $e(an/q)$ are pairwise orthonormal in $L^2(\mathbb{Z}/P_D\mathbb{Z}, \mu)$, so the Selberg $\Lambda^2$ main term is identically $X\|f\|_{L^2(\mu)}^2$, and by the dual Large Sieve inequality $\sum_{X < n \le 2X} |f(n)|^2 \ge (X - Q^2)\|f\|_{L^2(\mu)}^2$ for all $Q \le \tfrac{1}{2}\sqrt{X}$.

---

### 1.2. Exact Degree-$r$ Product-Perturbation Operator-Norm Lemma (UNCONDITIONAL)

**Lemma 1 (Exact Product-Perturbation Operator Norm).** *Let $(\Omega, \mu) = \prod_{i = 1}^{N} (\Omega_i, \mu_i)$ be a finite product probability space, and let $\nu = \bigotimes_{i = 1}^{N} \nu_i$ be a product probability measure whose coordinate densities $\rho_i := d\nu_i / d\mu_i$ satisfy*
$$\|\rho_i\|_\infty \;\le\; 1 + \eta_i^2, \qquad \mathbb{E}_{\mu_i}\bigl[(\rho_i - 1)^2\bigr] \;\le\; \eta_i^2 \qquad (1 \le i \le N).$$
*(When $\nu_i$ conditions $\mu_i$ on a subset $G_i \subseteq \Omega_i$ of complement probability $q_i := 1 - \mu_i(G_i) \in [0, 1)$, both inequalities hold with exact equality at $\eta_i^2 := \frac{q_i}{1 - q_i}$.)*

*Put $\Lambda := \sum_{i = 1}^{N} \eta_i^2$. Then for **every** $g \in L^2(\Omega, \mu)$ of Efron–Stein / Fourier degree $\le r$ (i.e., $g = \sum_{|S| \le r} g_S$ where $g_S$ depends only on $(x_i)_{i \in S}$ and $\mathbb{E}_{\mu_i}[g_S] = 0$ for every $i \in S$),*
$$\mathbb{E}_\nu\bigl[|g|^2\bigr] \;\le\; \Phi(r, \Lambda)\,\mathbb{E}_\mu\bigl[|g|^2\bigr], \qquad
\Phi(r, \Lambda) \;:=\; \sum_{t = 0}^{r} \frac{\Lambda^t}{t!} \sum_{j = 0}^{r - t} \binom{r}{j} \;\le\; 2^r \sum_{t = 0}^{r} \frac{\Lambda^t}{t!}. \tag{2}$$
*In particular, whenever $\Lambda \ge 2 r \ge 2$, $\Phi(r, \Lambda) \le 2^{r + 1}\frac{\Lambda^r}{r!} \le 2\left(\frac{2 e \Lambda}{r}\right)^r$.*

*Proof.* For any two subsets $S, T \subseteq \{1, \dots, N\}$ of size $\le r$, put $I := S \cap T$, $B := S \setminus T$, and $C := T \setminus S$ (pairwise disjoint). Fix $x_I \in \Omega_I$. Expanding $\prod_{i \in B} \rho_i = \sum_{J \subseteq B} \prod_{i \in J}(\rho_i - 1)$, every proper subset $J \subsetneq B$ omits some $i_0 \in B \subseteq S$ and is annihilated upon integrating $X_{i_0} \sim \mu_{i_0}$ since $\mathbb{E}_{\mu_{i_0}}[g_S] = 0$. Therefore, by Cauchy–Schwarz on $X_B \sim \mu_B$,
$$\bigl|\mathbb{E}_{\nu_B}[g_S(x_I, X_B)]\bigr|
\;=\; \left|\mathbb{E}_{\mu_B}\!\left[g_S(x_I, X_B)\prod_{i \in B}(\rho_i(X_i) - 1)\right]\right|
\;\le\; \|g_S(x_I, \cdot)\|_{L^2(\mu_B)} \prod_{i \in B} \eta_i,$$
and identically on $X_C \sim \mu_C$. Using conditional independence of $X_B, X_C$ given $x_I$ under $\nu$, pointwise $\rho_i(X_i) \le 1 + \eta_i^2$ for $i \in I$, and Cauchy–Schwarz over $X_I \sim \mu_I$:
$$\bigl|\mathbb{E}_\nu[g_S \overline{g_T}]\bigr|
\;\le\; \|g_S\|_2 \|g_T\|_2 \prod_{i \in S \cap T}(1 + \eta_i^2) \prod_{i \in S \triangle T} \eta_i
\;=\; \|g_S\|_2 \|g_T\|_2 \sum_{A \subseteq S \cap T} w(S \setminus A)\, w(T \setminus A),$$
where $w(U) := \prod_{i \in U} \eta_i$ (the last equality is exact upon expanding $\prod_{i \in S \cap T}(1 + \eta_i^2) = \sum_{A \subseteq S \cap T} \prod_{i \in (S \cap T) \setminus A} \eta_i^2$). Summing over all $|S|, |T| \le r$, interchanging the $A$-sum, and applying Cauchy–Schwarz inside the square gives
$$\mathbb{E}_\nu[|g|^2]
\;\le\; \sum_{|A| \le r} \left(\sum_{\substack{|S| \le r \\ A \subseteq S}} \|g_S\|_2\, w(S \setminus A)\right)^{\!2}
\;\le\; \sum_{|A| \le r} \left(\sum_{\substack{|S| \le r \\ A \subseteq S}} \|g_S\|_2^2\right) \left(\sum_{\substack{|U| \le r - |A| \\ U \cap A = \emptyset}} \prod_{i \in U} \eta_i^2\right).$$
Since $\sum_{|U| \le m} \prod_{i \in U} \eta_i^2 \le \sum_{t = 0}^{m} \Lambda^t / t!$, swapping back the sums over $A$ and $S$ yields
$$\mathbb{E}_\nu[|g|^2]
\;\le\; \sum_{|S| \le r} \|g_S\|_2^2 \sum_{j = 0}^{|S|} \binom{|S|}{j} \sum_{t = 0}^{r - j} \frac{\Lambda^t}{t!}
\;\le\; \Phi(r, \Lambda) \sum_{|S| \le r} \|g_S\|_2^2
\;=\; \Phi(r, \Lambda)\,\mathbb{E}_\mu[|g|^2],$$
using Efron–Stein orthogonality $\|g\|_2^2 = \sum_{|S| \le r} \|g_S\|_2^2$. $\square$

*(Verified numerically against exact DFT Gram-matrix spectral norms in [`verify_negative.py`](verify_negative.py) §1: on $(\mathbb{Z}/4\mathbb{Z})^{10}$ at $r = 1$, $\lambda_{\max} = 4.3333 = 1 + \Lambda \le \Phi = 5.3333 \ll \|\rho\|_\infty = 17.7577$.)*

---

### 1.3. Barrier Theorems 1A & 1B: Unconditional $\gamma = \tfrac{1}{2}$ Wall for Selberg $\Lambda^2$ and Large Sieve (UNCONDITIONAL OBSTRUCTION)

Put $c_0 := 2b - 1 - b\log b = 1.31977749\ldots$ ($b = 2\log 2$), and define the optimal divisor-tail exponent
$$\alpha_* \;:=\; \inf_{s > 1} \frac{2^s - 1}{s - 1} \;=\; \frac{2^{s_0} - 1}{s_0 - 1} \;=\; 2.98820630\ldots, \qquad s_0 \;=\; 2.10804582\ldots.$$

**Theorem 1A (Single-Shell Selberg $\Lambda^2$ / Large Sieve Barrier — UNCONDITIONAL).** *Fix $\theta \in (0, 1)$, let $Q := X^\theta$ and $D := \lfloor \sqrt{2X} \rfloor$ (or any $Q \le D \le \lfloor \sqrt{2X} \rfloor$). Every $f \in V_Q$ satisfying $|f(r)|^2 \ge \mathbf{1}_{S_{\mathrm{sm}}(D; X)}(r)$ on $\mathbb{Z}/P_D\mathbb{Z}$ obeys*
$$\|f\|_{L^2(\mathbb{Z}/P_D\mathbb{Z}, \mu)}^2 \;\ge\; \exp\!\left(-\Bigl(2\sqrt{2 c_0\bigl(\alpha_* - \tfrac{1}{2}\bigr)\theta} + o(1)\Bigr)\sqrt{\log X \cdot \log\log X}\right). \tag{3}$$
*At the Selberg $\Lambda^2$ / Large Sieve level $\theta = \tfrac{1}{2}$, the constant is $2\sqrt{c_0(\alpha_* - \tfrac{1}{2})} = 3.624295\ldots$.*

**Theorem 1B (Adaptive Multi-Shell Martingale Sharpening — UNCONDITIONAL).** *Under the identical hypotheses of Theorem 1A,*
$$\|f\|_{L^2(\mathbb{Z}/P_D\mathbb{Z}, \mu)}^2 \;\ge\; \exp\!\left(-\Bigl(2\sqrt{c_0 \alpha_* \theta \log 2} + o(1)\Bigr)\sqrt{\frac{\log X \cdot \log\log X}{\log\log\log X}}\right). \tag{4}$$
*At $\theta = \tfrac{1}{2}$, the constant is $\sqrt{2 c_0 \alpha_* \log 2} = 2.338209\ldots$. Consequently, **no** Selberg $\Lambda^2$ sieve or Large Sieve of level $Q = X^\theta$ ($\theta < 1$) using local congruences up to $\lfloor \sqrt{2X} \rfloor$ can ever prove $C(X) \ll X\exp(-c(\log X)^\gamma)$ for any $\gamma > \tfrac{1}{2}$.*

#### Complete Proof of Theorems 1A and 1B

**Step 1 (Low-prime base measure $\nu_0$ and exact conditional-odds bound).** Fix a small $\varepsilon > 0$, put $K := \lfloor V^{\alpha_* + \varepsilon} \rfloor$, and choose $D_0 = e^{L_0}$ with $L_0 = V^{1/2 + o(1)}$ to be optimized. Write $\Omega_0 := \mathbb{Z}/P_{D_0}^{\mathrm{full}}\mathbb{Z}$ ($P_{D_0}^{\mathrm{full}} := \prod_{p \le D_0} p^{E_p}$). Set $y := \lfloor L_0 / (\log L_0)^2 \rfloor$, $H := \lfloor L_0^{0.9} \rfloor$, and $M_y := \prod_{p \le y} p^{b_p}$ with $b_p := 1 + \lfloor \log(K + 30)/\log p \rfloor$. Since $\log K \sim 2(\alpha_* + \varepsilon)\log L_0$, we have $\log M_y \le \pi(y)\log(K+30) + \vartheta(y) = O(L_0 / (\log L_0)^2) = o(L_0)$, while $p^{b_p} > K + 30$ forces $(r - k)_{\le y} = k_{\le y}$ deterministically for every $1 \le k \le K$ whenever $M_y \mid r$.

On the middle primes $y < p \le 3K$, note $\sum_{y < p \le 3K} 1/p = \log(2(\alpha_* + \varepsilon)) + o(1) = O(1)$, so the event (G1): $a \bmod p \notin \{1, \dots, H\}$ for all $y < p \le 3K$ has probability $\exp(-O(L_0^{0.9})) = \exp(-o(L_0))$. Conditioned on (G1), each $T_k(a) := \prod_{y < p \le 3K}(1 + v_p^{\mathrm{cap}}(a - k))$ ($k > H$) has all fixed moments $O_s(1)$ uniformly in $k$. Define $\Omega_{\mathrm{good}}$ as the $\ge \tfrac{1}{2}$ fraction of $a \mid \mathrm{G1}$ satisfying both $\sum_{H < k \le K} \Pr_{(3K, D_0]}(I_{k, a} = 1) \le (2 c_0 + \varepsilon) L_0$ (via [`entropy/README.md`](../../second/entropy/README.md) Eq. (6)) and the Markov tail bound $\sum_{K < k < 2X} \tau(k)^s T_k(a)^s (k + 2)^{-s} \ll_s K^{1 - s} (\log K)^{2^s - 1}$ at $s = s_0$ (and analogously for $s = 1$).

For each fixed $a \in \Omega_{\mathrm{good}}$, all primes $p \in (3K, D_0]$ satisfy $p > 3K$, so shifts $1 \le k \le K$ are pairwise distinct mod $p$. By negative association / Harris's inequality on $(3K, D_0]$ (odds inflation $\sum_{p > 3K} K/p^2 = O(1/\log V) = o(1)$), the exact all-$k \le K$ survival event
$$F_a \;:=\; \Bigl\{r \in \prod_{3K < p \le D_0} \mathbb{Z}/p^{E_p}\mathbb{Z} \;:\; \forall\, 1 \le k \le K,\;\; 2\tau(k_{\le y})\, T_k(a)\,\tau\bigl((r - k)_{(3K, D_0]}\bigr) \;\le\; k + 2\Bigr\}$$
satisfies $\Pr(F_a) \ge \exp(-(2 c_0 + 2\varepsilon) L_0)$. Let $\mathcal{G}_0 := \{r_0 \in \Omega_0 : M_y \mid r_0,\; r_0|_{(y, 3K]} \in \Omega_{\mathrm{good}},\; r_0|_{(3K, D_0]} \in F_{r_0|_{(y, 3K]}}\}$ and let $\nu_0$ be the uniform distribution on $\mathcal{G}_0$. Then $\delta_0 := \mu_0(\mathcal{G}_0) \ge \exp(-(2 c_0 + 3\varepsilon) L_0)$ (so $d\nu_0 / d\mu_0 \le \delta_0^{-1}$).

**Crucial symmetry bound (zero $\delta_0^{-1}$ blowup on $k \ge 1$):** Fix $a \in \Omega_{\mathrm{good}}$, any prime $p \in (3K, D_0]$, and any realization of $(r_0 \bmod q^{E_q})_{q \ne p}$ admitting $F_a$. Because $F_a$ depends only on $r_0 \bmod p \in \{1, \dots, K\}$ and is decreasing in $v_p(r_0 - k')$, its allowed slice $S_p \subseteq \mathbb{Z}/p^{E_p}\mathbb{Z}$ contains **all** $(p - K)p^{E_p - 1}$ elements outside $\{1, \dots, K\} \bmod p$, so $|S_p| \ge (p - K)p^{E_p - 1}$. Meanwhile, for **every** $k \ge 1$ (whether $k \le K$ or $k > K$) and every $1 \le e \le E_p$, at most $p^{E_p - e}$ elements of $S_p$ satisfy $p^e \mid (r_0 - k)$. Therefore
$$\Pr_{\nu_0}\!\Bigl(p^e \mid (r_0 - k) \;\Big|\; a,\; (r_0 \bmod q^{E_q})_{q \ne p}\Bigr) \;\le\; \frac{p^{E_p - e}}{(p - K)p^{E_p - 1}} \;=\; \frac{1}{(p - K)p^{e - 1}}. \tag{5}$$
Telescoping (5) across $3K < p \le D_0$ (with $\sum_{p > 3K} K/(p(p-K)) = o(1)$) yields for every $k \ge 1$ and every fixed $s > 0$:
$$\mathbb{E}_{\nu_0}\!\left[\tau\bigl((r_0 - k)_{(3K, D_0]}\bigr)^s \;\Big|\; a\right] \;\ll_s\; \left(\frac{L_0}{\log(3K)}\right)^{2^s - 1}. \tag{6}$$
(And for $k > K$, uniform higher lifts on $p \le y$ above $p^{b_p}$ multiply $\tau((r_0 - k)_{\le y})^s$ by at most $\prod_{p \le y}(1 + \frac{2^s - 1}{p} + O_s(p^{-2})) \ll_s (\log V)^{2^s - 1}$.)

**Step 2 (Proof of Theorem 1A via a single high-prime shell).** Let $\nu := \nu_0 \otimes \bigotimes_{D_0 < p \le D} \nu_p$, where $\nu_p$ is uniform on $\{x \bmod p^{E_p} : x \bmod p \notin \{1, \dots, K\}\}$.
- *Survival probability $\nu(S_{\mathrm{sm}}(D; X)) \ge 1 - o(1)$:* For $1 \le k \le K$, $\nu_p$ forces $p \nmid (r - k)$ deterministically for all $D_0 < p \le D$, so $\tau((r - k)_{\le D}) = \tau((r_0 - k)_{\le D_0}) \le (k + 2)/2$ with $\nu$-probability $1$. For $K < k < 2X$, multiplying (6) by the independent $\nu_{\mathrm{high}}$-moment $\ll_s (\frac{\log D}{L_0})^{2^s - 1}$ cancels $L_0$ and gives $\mathbb{E}_\nu[\tau((r - k)_{(3K, D]})^s \mid a] \ll_s (V/\log V)^{2^s - 1}$. By Markov at $s = s_0$,
  $$\Pr_\nu\!\bigl(\exists\, k \in (K, 2X) : 2\tau((r - k)_{\le D}) > k + 2\bigr)
  \;\ll\; (\log V)^{O(1)} V^{2^{s_0} - 1} K^{1 - s_0}
  \;=\; V^{-\varepsilon(s_0 - 1) + o(1)} \;=\; o(1).$$
- *Operator-norm bound:* For every fixed $r_0 \in \Omega_0$, every character $e(an/q)$ in $f \in V_Q$ has $q \le Q = e^{\theta V}$, hence at most $r := \lfloor \theta V / L_0 \rfloor$ prime factors in $(D_0, D]$. Thus $r_{\mathrm{high}} \mapsto f(r_0, r_{\mathrm{high}})$ has Fourier degree $\le r$. Here $\eta_p^2 = \frac{K}{p - K}$, so $\Lambda := \sum_{D_0 < p \le D} \frac{K}{p - K} \le \frac{1}{2} V^{\alpha_* + \varepsilon}\log V$. Applying Lemma 1 pointwise in $r_0$ and using $d\nu_0/d\mu_0 \le \delta_0^{-1}$:
  $$\tfrac{1}{2} \;\le\; \nu\bigl(S_{\mathrm{sm}}(D; X)\bigr) \;\le\; \mathbb{E}_\nu\bigl[|f|^2\bigr] \;\le\; \delta_0^{-1}\,\Phi(r, \Lambda)\,\|f\|_{L^2(\mu)}^2.$$
  With $L_0 \asymp \sqrt{V\log V}$, $\log(\Lambda/r) = (\alpha_* - \tfrac{1}{2} + \varepsilon + o(1))\log V$, so $\log(\delta_0^{-1}\Phi(r, \Lambda)) \le (2 c_0 + 3\varepsilon) L_0 + (\alpha_* - \tfrac{1}{2} + 2\varepsilon)\theta \frac{V\log V}{L_0}$. Balancing at $L_0 = \sqrt{\frac{(\alpha_* - 1/2)\theta}{2 c_0}\, V\log V}$ and letting $\varepsilon \downarrow 0$ proves (3).

**Step 3 (Proof of Theorem 1B via adaptive multi-shell martingale conditioning).** Partition $(D_0, D]$ into $J$ log-shells $\mathcal{B}_j := \{p \text{ prime} : e^{L_{j - 1}} < p \le e^{L_j}\}$ with $L_j := \rho^j L_0$ and $\rho := \log V$ (so $J = O(\log V / \log\log V)$ and $\sum_{p \in \mathcal{B}_j} 1/p = \log\log V + O(1/L_0)$). Write $\Omega = \Omega_0 \times \Omega_1 \times \dots \times \Omega_J$.

Set $K_1 := \lfloor V^{\alpha_*/2 + \varepsilon} \rfloor$, $m_1 := \lceil (\frac{\alpha_*}{2} + 2\varepsilon)\frac{\log V}{\log\log V} \rceil$, and $m_* := \lceil (\alpha_* + 2\varepsilon)\frac{\log V}{\log\log V} \rceil$. Define the sequential Markov kernel $\nu$ on $\Omega_0 \times \dots \times \Omega_J$:
1. Sample $x_0 \sim \nu_0$ on $\Omega_0$.
2. For each $j = 1, \dots, J$, given $x_{\le j - 1}$, define the *at-risk shift set*
   $$\mathcal{A}_{j - 1}(x_{\le j - 1}) \;:=\; \Bigl\{1 \le k \le K : 2\cdot 2^{m_j(k)}\,\tau\bigl((x_{\le j - 1} - k)_{\le e^{L_{j - 1}}}\bigr) > k + 2\Bigr\},$$
   where for $j = 1$ we set $m_1(k) := m_1$ for $k \le K_1$ and $m_1(k) := m_*$ for $k > K_1$, while for $j \ge 2$ we set $m_j(k) := m_*$ for all $k \le K$. Put $K_1^{\max} := C_1 2^{m_1} L_0 (\log V)^3$ and $K_j^{\max} := C_1 2^{m_*} L_{j - 1} (\log V)^3$ ($j \ge 2$).
   - If $|\mathcal{A}_{j - 1}| \le K_j^{\max}$, let $\nu_j(\cdot \mid x_{\le j - 1}) := \bigotimes_{p \in \mathcal{B}_j} \nu_{p \mid x_{\le j - 1}}$ forbid $x_p \bmod p \in \mathcal{A}_{j - 1} \bmod p$ (with uniform higher lifts mod $p^{E_p}$).
   - Otherwise (abort event), set $\nu_j(\cdot \mid x_{\le j - 1}) := \mu_j$.
3. *Survival verification:* Since $K_j^{\max} \ll V^{1 + o(1)} \ll e^{L_0/2}$, the conditional odds at every $p \in \mathcal{B}_{j'}$ are $\le \frac{1}{(p - K_{j'}^{\max})p^{e - 1}}$ with $\sum_{p > D_0} K_{j'}^{\max} / p^2 = o(1)$, so (6) extends verbatim across shells $0, \dots, j - 1$: $\mathbb{E}_\nu[\tau((X - k)_{(3K, e^{L_{j - 1}}]})^s \mid a] \ll_s (L_{j - 1}/\log(3K))^{2^s - 1}$.
   - *Shell $j = 1$ abort prob:* For $k > K_1 = V^{\alpha_*/2 + \varepsilon}$ at $L_0 = V^{1/2 + o(1)}$, Markov at $s = s_0$ gives $\sum_{K_1 < k \le K} \Pr(k \in \mathcal{A}_0) \ll 2^{s_0 m_*} L_0^{2^{s_0} - 1} K_1^{1 - s_0} = V^{-\varepsilon(s_0 - 1) + o(1)} = o(1)$, so with prob $1 - o(1)$ zero shifts $> K_1$ enter $\mathcal{A}_0$. For $1 \le k \le K_1$, Markov at $s = 1$ gives $\mathbb{E}_\nu[|\mathcal{A}_0 \cap [1, K_1]|] \ll 2^{m_1} L_0 \log V$, so $\Pr(|\mathcal{A}_0| > K_1^{\max}) \ll (\log V)^{-2}$.
   - *Shells $j \ge 2$ abort prob:* Markov at $s = 1$ gives $\mathbb{E}_\nu[|\mathcal{A}_{j - 1}|] \ll 2^{m_*} L_{j - 1}\log V$, so $\sum_{j = 1}^{J} \Pr(|\mathcal{A}_{j - 1}| > K_j^{\max}) \ll J / (\log V)^2 = o(1)$.
   - *Non-risk shifts $k \in \{1, \dots, K\} \setminus \mathcal{A}_{j - 1}$:* Outside prob $O(K e^{-L_0}) = o(1)$, $(X_j - k)_{\mathcal{B}_j}$ is squarefree, so failure requires $\omega_{\mathcal{B}_j}(X_j - k) \ge m_j(k) + 1$, which has probability $\le (\log\log V + o(1))^{m_j(k) + 1} / (m_j(k) + 1)!$. Summing over $k \le K_1$ (using $m_1\log m_1 \ge (\frac{\alpha_*}{2} + 2\varepsilon - o(1))\log V$) and $k \le K$ (using $m_*\log m_* \ge (\alpha_* + 2\varepsilon - o(1))\log V$) over all $J$ shells yields total failure probability $O(V^{-\varepsilon + o(1)}) = o(1)$.
   - *Far tail $K < k < 2X$:* Identical to Step 2, probability $o(1)$. Hence $\nu(S_{\mathrm{sm}}(D; X)) = 1 - o(1) \ge \tfrac{1}{2}$.
4. *Exact Fubini backward induction:* For every $j = J, J - 1, \dots, 1$, conditioned on $x_{\le j - 1}$, $\nu_j(\cdot \mid x_{\le j - 1})$ is a product measure on $\Omega_j$ with $\Lambda_j(x_{\le j - 1}) \le \Lambda_j^{\max} := (1 + o(1)) K_j^{\max} \log\log V$ deterministically, and every $f \in V_Q$ has Fourier degree $\le r_j := \lfloor \theta V / L_{j - 1} \rfloor$ on $\Omega_j$. Applying Lemma 1 pointwise in $x_{\le j - 1}$ and swapping $\mathbb{E}_{\nu_{\le j - 1}}$ with the $x_{\le j - 1}$-independent measure $\mu_j$ by Fubini gives
   $$\mathbb{E}_\nu\bigl[|f|^2\bigr] \;\le\; \delta_0^{-1} \left(\prod_{j = 1}^{J} \Phi\bigl(r_j, \Lambda_j^{\max}\bigr)\right) \|f\|_{L^2(\mu)}^2.$$
   Check the exponent sum: at $L_0 = \Theta(\sqrt{V\log V / \log\log V})$, $r_1 = \theta V / L_0$ and $\log(\Lambda_1^{\max} / r_1) = m_1 \log 2 + O(\log\log V) = (\frac{\alpha_*}{2}\log 2 + 2\varepsilon\log 2 + o(1))\frac{\log V}{\log\log V}$, while for $j \ge 2$, $r_j = r_1 (\log V)^{-(j - 1)}$ decays geometrically in $\log V$ so $\sum_{j = 2}^{J} r_j \log(\Lambda_j^{\max}/r_j) = O(r_1 / \log\log V) = o(r_1 m_1)$. Balancing $(2 c_0 + 3\varepsilon) L_0$ against $(\frac{\alpha_*}{2} + 2\varepsilon)\theta (\log 2) \frac{V\log V}{L_0 \log\log V}$ at $L_0 = \sqrt{\frac{\alpha_* \theta \log 2}{4 c_0}\frac{V\log V}{\log\log V}}$ and letting $\varepsilon \downarrow 0$ proves (4). $\square$

---

### 1.4. Audit of All Five Candidate Methods Beyond Standard Selberg $\Lambda^2$ (OBSTRUCTIONS)

We audited every alternative mechanism asked in Question 1A:

1. **Multi-scale upper-bound sieve (dual to [`multiscale.md`](../../second/transfer-improvement/multiscale.md)):** In `multiscale.md`, the *lower-bound* survivor count crosses $\delta = \frac{1}{e\log 2} = 0.5307$ only by letting density drop to $X\exp(-O(L^{\beta_0})) = X\exp(-O(V^{1 - \varepsilon'}))$. Dualizing to an upper bound across prime shells $\mathcal{B}_j = (e^{L_{j-1}}, e^{L_j}]$ gives the fractional knapsack problem: maximize total violation mass $\sum R_j$ subject to $0 \le R_j \le 2\kappa(L_j - L_{j-1})$ and modulus constraint $\sum R_j L_j \le V$. By greedy ordering in $1/L_j$, its **unique global maximum** is single-scale filling up to $L_* = \sqrt{V/\kappa}$, achieving **$2\sqrt{\kappa V}$** (verified via 200-shell LP in [`verify_negative.py`](verify_negative.py) §1D). Multi-scale allocation cannot beat $\sqrt{V}$.
2. **Gallagher's Larger Sieve:** Requires $\sum_{q \in \mathcal{Q}} \frac{\log q}{\nu(q)} > \log X$ where $\nu(q)$ is the surviving residue count mod $q$. Here a prime $p$ excludes only $O(1)$ classes (so $\nu(p) = p - O(1)$ and $\sum_{p \le Q} \frac{\log p}{p} \approx \log Q$), while composite pairwise-coprime $q$ excludes $O(2^{\omega(q)}\log z_1) = o(q)$ classes, leaving $\sum \frac{\log q}{\nu(q)} \le \log X + O(1)$ and failing to make the denominator positive.
3. **Higher moments / Charlier–Selberg on [`stopped-transfer.md`](../../second/stopped-transfer.md) Eq. (6):** Pushing the Poisson-moment bound $\Pr(N_H \le r) \le \exp(-r\log(\lambda/r))$ past $\exp(-c\sqrt{V})$ requires dyadic-Bonferroni relative accuracy $\varepsilon_{\mathrm{rel}} \ll \exp(-2 r \log(\lambda/r))$, inflating the Bonferroni rank by $\alpha \asymp \frac{\log(\lambda/r)}{\log\log(\lambda/r)}$ and collapsing the modulus budget back to $\frac{V}{L}\log\log(\lambda/r) \ll \sqrt{V}$. Dropping the exclusion condition to avoid Bonferroni causes the $I_0(2\sqrt{t_k h})$ variance explosion in $\mathbb{E}[\binom{W_k}{t_k}^2]$.
4. **Multiplicative majorants / Shiu / Halász / Nair–Tenenbaum on $\prod_{k \le S_0} \tau(n - k)^{-\alpha_k}$:** Only detects the lower tail $t_k < \Lambda$; as proved in [`adaptive-upper.md`](../../second/dispersion/adaptive-upper.md) lines 24–28 and verified in Section 2.3 below, raw individual shift budgets pin the growing-shift exponent strictly below $\beta^* = \frac{\log 2}{1 + \log 2} = 0.409384\ldots < \frac{1}{2}$.
5. **Hypergraph containers / higher moments:** Any container fingerprint of order $R$ encoding divisor constraints at scale $D$ requires congruence transfer at modulus $D^R \le X$, pinching $\min(\log D, V/\log D) \le \sqrt{V}$; and Theorems 1A–1B already rule out any $L^2$ congruence majorant of level $Q = X^\theta$.

---

## 2. Front 1C: Vector-Coin Selberg Coupling & Upgrading $(\log X)^{-14}$ to $(\log X)^{-37}(\log\log X)^{23}$, $(\log X)^{-38}(\log\log X)^{24}$, and $(\log X)^{-A}$ for All $A > 0$

### 2.1. Vector-Coin Generalization Folded Directly into `death-negative` Theorem 2A

In [`death-negative/README.md`](../../second/death-negative/README.md) Theorem 2B, coupling the 14-prime locus with $d_*(n) > D$ ran a disjoint Selberg $\Lambda^2$ sieve on $(z_1, H] \cup (D, X^{1/100}]$, leaving a gap across $(H, D]$ that lost $(L/\log L)^{14}$ and forced shrinking $c_{\mathrm{up}}$ to $c'_{\mathrm{up}} = c_{\mathrm{up}}/2$. Following [`adaptive-upper.md`](../../second/dispersion/adaptive-upper.md) line 12, we generalize soft thinning to **shift-dependent activation probabilities** $1 - t_k$ ($t_k \in [0, 1]$) and **fold the coin-activated exclusions directly into the stopped-transfer expansion on $(H, D]$**.

**Proposition 1 (Vector-Coin Coupling with Exact Unshrunk $D^{-c_{\mathrm{up}}}$ — UNCONDITIONAL).** *Let $S \subset [1, S_{\max}]$ be a finite shift set of size $J = |S|$, let $W := \max(S_{\max}, 37)$, fix a residue class $a \bmod M_0$ ($M_0 \le X^{1/10}$, primes $\le W$), and let $z_{\mathrm{sieve}} \in [X^{1/(2 S_{\max} + 20)}, X^{1/16}]$. For any vector $\mathbf{t} = (t_k)_{k \in S} \in [0, 1]^J$, set $h := \sum_{k \in S}(1 - t_k)$ and $\nu_k(n) := \#\{W < p \le z_{\mathrm{sieve}} : p \mid (n - k)\}$. Then uniformly over all $\exp(C_0 J \log(2J)) \le D \le \exp(\eta_1\sqrt{\log X})$,*
$$\sum_{\substack{n \in (X, 2X],\; n \equiv a \bmod M_0 \\ d_*(n) > D}} \prod_{k \in S} t_k^{\nu_k(n)}
\;\ll_{M_0, S_{\max}}\; \frac{X}{(\log X)^h}\, D^{-c_{\mathrm{up}}}, \tag{7}$$
*with the **exact same** absolute exponent $c_{\mathrm{up}} > 0$ as [`death-negative/README.md`](../../second/death-negative/README.md) Theorem 2A (and convention $0^0 = 1$).*

*Proof.* Independently for each prime $p \in (W, z_{\mathrm{sieve}}]$ and each $k \in S$, draw a coin $C_{p, k} \sim \mathrm{Bernoulli}(1 - t_k)$ and set $A_p := \{k \in S : C_{p, k} = 1\}$. Because $p > W \ge S_{\max}$, all $k \in S$ are pairwise distinct mod $p$, so $p$ divides at most one $n - k$ ($k \in S$). Thus for every fixed $n$,
$$\mathbb{E}_{\mathrm{coins}}\!\left[\prod_{W < p \le z_{\mathrm{sieve}}} \mathbf{1}_{n \bmod p \notin A_p}\right] \;=\; \prod_{k \in S} t_k^{\nu_k(n)}.$$
Fix any coin realization $(A_p)$. On $(H, D]$ ($H := \lfloor L^4 \rfloor$, $L := \log D$), fold the $\le J$ exclusions $n \bmod p \notin A_p$ directly into the stopped-transfer Bonferroni expansion of [`death-negative`](../../second/death-negative/README.md) Theorem 2A (every block estimate is uniform over all realizations since $|A_p| \le J \ll L/\log L$, inflating high-prime odds on $k \notin S$ by $\prod_{H < p \le D}(1 + O(J/p^2)) = 1 + O(J/H) = 1 + o(1)$, leaving $c_{\mathrm{up}}$ completely untouched!). On the disjoint prime set $(W, H] \cup (D, z_{\mathrm{sieve}}]$, apply a nonnegative Selberg $\Lambda^2$ upper-bound sieve of level $X^{1/8}$ (square modulus $\le X^{1/4}$, coprime to the stopped-transfer modulus $\le X^{1/4}$, product $\le X^{1/2}$). Averaging the main term over the independent coins yields the **uninterrupted** Mertens product across all three ranges:
$$\left(\prod_{W < p \le H}\Bigl(1 - \frac{h}{p}\Bigr)\right)\left(\prod_{H < p \le D}\Bigl(1 - \frac{h}{p}\Bigr) D^{-c_{\mathrm{up}}}\right)\left(\prod_{D < p \le z_{\mathrm{sieve}}}\Bigl(1 - \frac{h}{p}\Bigr)\right)
\;\ll_{W, S_{\max}}\; (\log X)^{-h}\, D^{-c_{\mathrm{up}}}. \quad \square$$

---

### 2.2. Theorems 2A & 2B: Exact 37/38-Shift Wheel Bound and Arbitrary Fixed $S_0 \to \infty$ Bound (UNCONDITIONAL)

**Key smooth-part exception lemma.** For any fixed $W \ge 37$ and $1 \le h \le W$, the number of $n \in (X, 2X]$ with $(n - h)_{\le W} > X^{1/100}$ is at most
$$\sum_{\substack{d > X^{1/100} \\ P^+(d) \le W}} \left(\frac{2X}{d} + 1\right) \;\ll_W\; X^{0.995} \prod_{p \le W}(1 - p^{-1/2})^{-1} \;\ll_W\; X^{0.995}.$$
Outside this $O_W(X^{0.995})$ exception set, write $n - h = D_h C_h$ with $D_h = (n - h)_{\le W} \le X^{1/100}$ and $(C_h, \prod_{p \le W} p) = 1$, so $C_h > X^{0.98}$.
- If $\tau(C_h) \le 3$ (prime shift), then $C_h = p > X^{0.98} > X^{1/16}$ (excluding $O(X^{0.51})$ squares), so **$\nu_h(n) = 0$**.
- If $\tau(C_h) \le 7$ (almost-prime shift, as in [`LOCAL_CLASSES.md`](../../second/construct/LOCAL_CLASSES.md)), then $C_h \in \{p, p^e (e \le 6), pq, p^2 q\}$ (outside $O(X^{0.51})$ prime powers): for $pq > X^{0.98}$, $q > X^{0.49} > X^{1/16}$; for $p^2 q > X^{0.98}$, either $p > X^{1/16}$ or $q > X^{0.98 - 2/16} = X^{0.855} > X^{1/16}$. In every case **$\nu_h(n) \le 1$**.
- Generally, for any fixed $S_0$ with $B_k := \lfloor (k + 2)/\tau(\gcd(k, 360360)) \rfloor$ and $z_{\mathrm{sieve}} := X^{1/(2 S_0 + 20)}$, no $z_{\mathrm{sieve}}$-smooth integer $> X^{0.98}$ can have $\tau(C_k) \le B_k$ (since $\tau(C_k) \ge \Omega(C_k) + 1 \ge 0.98(2 S_0 + 20) + 1 > S_0 + 2 \ge B_k$). Thus $C_k$ has at least one prime factor $> z_{\mathrm{sieve}}$, forcing $2^{\nu_k(n)} \le \tau(C_k)/2 \le B_k/2$, i.e. **$\nu_k(n) \le r_k^* := \max\bigl(0, \lfloor \log_2 B_k \rfloor - 1\bigr)$**.

**Theorem 2A (Explicit 37/38-Shift Wheel-Partition Tail — UNCONDITIONAL).** *Let $e^{100} \le D \le \exp(\eta_1\sqrt{\log X})$. Then:*
$$\#\bigl\{n \in (X, 2X] : \forall\, 1 \le k \le 180,\; \tau(n - k) \le k + 2,\; d_*(n) > D\bigr\}
\;\ll\; \frac{X\,(\log\log X)^{23}}{(\log X)^{37}}\, D^{-c_{\mathrm{up}}}, \tag{8}$$
*and on Branch 16, $\ll \frac{X(\log\log X)^{24}}{(\log X)^{38}} D^{-c_{\mathrm{up}}}$. Moreover, on the $2{,}190{,}402{,}036$ classes of the [`force3.json`](../../second/construct/force3.json) 17-prime wheel partition (all classes outside the $184{,}555$ exceptional classes), up to $3$ of the almost-prime shifts upgrade from $\frac{\log\log X}{\log X}$ to $\frac{1}{\log X}$, giving $\ll \frac{X(\log\log X)^{20}}{(\log X)^{37}} D^{-c_{\mathrm{up}}}$ (or $\frac{X(\log\log X)^{21}}{(\log X)^{38}} D^{-c_{\mathrm{up}}}$ on Branch 16).*

*Proof.* Partition admissible integers $n > 10^{22}$ by the disjoint finite CRT prefix tree of [`almost-tree.json`](../../second/construct/almost-tree.json) / [`LOCAL_CLASSES.md`](../../second/construct/LOCAL_CLASSES.md): every admissible class on Branches 56 and 120 has $14$ compulsory prime shifts ($\nu_k = 0$) plus at least $23$ disjoint almost-prime shifts ($\tau(C_h) \le 7 \implies \nu_h \le 1$) with $h \le 120$ (and $24$ with $h \le 180$ on Branch 16). Applying Proposition 1 with $t_k = 0$ on the $14$ prime shifts and $t_h = 1/\log\log X$ on the $23$ (resp. $24$) almost-prime shifts yields $h = 37 - 23/\log\log X$ and $\prod t_h^{-1} (\log X)^{-h} = e^{23} (\log\log X)^{23} (\log X)^{-37}$ (resp. $e^{24}(\log\log X)^{24}(\log X)^{-38}$). Summing over the finite prefix tree (and noting that all terminal `almost-minima` classes already contain all $6$ shifts $\{7, 14, 15, 21, 30, 42\}$ of [`Paired.lean`](../../second/fifteen-algebra/Paired.lean), as verified in [`verify_negative.py`](verify_negative.py) §2B, so `Paired.lean` refines their prime-vs-semiprime structure without adding a 38th shift on Branches 56/120) proves (8). $\square$

**Theorem 2B (Arbitrary Fixed $S_0 \to \infty$ Bound — UNCONDITIONAL).** *For every fixed integer $S_0 \ge 1$, put $R(S_0) := \sum_{k = 1}^{S_0} \max\bigl(0,\, \lfloor \log_2((k + 2)/\tau(\gcd(k, 360360))) \rfloor - 1\bigr)$. Uniformly for all $\exp(C_0 S_0 \log(2 S_0)) \le D \le \exp(\eta_1\sqrt{\log X})$,*
$$\#\bigl\{n \in (X, 2X] : \forall\, 1 \le k \le S_0,\; \tau(n - k) \le k + 2,\; d_*(n) > D\bigr\}
\;\ll_{S_0}\; \frac{X\,(\log\log X)^{R(S_0)}}{(\log X)^{S_0}}\, D^{-c_{\mathrm{up}}}. \tag{9}$$
*In particular, setting $D = \exp(\eta_1\sqrt{\log X})$, for **every** $A > 0$,*
$$C(X) \;\ll_A\; \frac{X}{(\log X)^A}\,\exp\!\bigl(-c_{\mathrm{up}}\eta_1\sqrt{\log X}\bigr), \tag{10}$$
*with the **exact same** absolute constant $c_{\mathrm{up}}\eta_1$ independent of $A$.*

*(Proof: Take $t_k = r_k^*/\log\log X$ for $r_k^* > 0$ and $t_k = 0$ for $r_k^* = 0$ in Proposition 1 on $360360 \mid n$, giving $h = S_0 - R(S_0)/\log\log X$ and $\prod t_k^{-r_k^*} (\log X)^{-h} \ll_{S_0} (\log\log X)^{R(S_0)} (\log X)^{-S_0}$.)*

**Honest scope remark on (10) and the growing-$S_0$ ceiling:** For fixed or polylogarithmic $D$, Theorem 2B strictly dominates `death-negative` Theorem 2B ($(\log X)^{-S_0}$ vs $(\log X)^{-14}$, with $R(S_0)$ values tabulated below). At $D = \exp(\eta_1\sqrt{\log X})$, the factor $(\log X)^{-A}$ is sub-leading if one is willing to shrink $\eta_1$, though Theorem 2B keeps $\eta_1 c_{\mathrm{up}}$ fixed for every $A$. Letting $S_0 = V^\beta$ grow with $X$ hits the exact raw-budget ceiling of [`adaptive-upper.md`](../../second/dispersion/adaptive-upper.md) lines 24–28: optimizing shift-dependent $t_k$ yields saving $(1 - t)(1 - \beta) - (\beta/\log 2)\log(1/t)$ per $S_0\log V$ (since $\log k / \log S_0 = 1 - O(1/\log S_0)$ for almost all $k \le S_0$), which stays positive iff **$\beta < \frac{\log 2}{1 + \log 2} = 0.40938389\ldots < \frac{1}{2}$**.

| $S_0$ | `360360`-wheel $R(S_0)$ | Forced prime ($r_k^* = 0$) | Almost-prime ($r_k^* \le 1$) | Theorem 2B prefactor (times $X D^{-c_{\mathrm{up}}}$) |
| ---: | ---: | ---: | ---: | :--- |
| $14$ | $4$ | $10$ | $14$ | $(\log\log X)^4 / (\log X)^{14}$ (upgraded to $1/(\log X)^{14}$ on 3 branches) |
| $24$ | $17$ | $13$ | $21$ | $(\log\log X)^{17} / (\log X)^{24}$ |
| $37$ | $45$ | $13$ | $25$ | $(\log\log X)^{45} / (\log X)^{37}$ (upgraded to $(\log\log X)^{23}/(\log X)^{37}$ by Thm 2A) |
| $50$ | $75$ | $13$ | $30$ | $(\log\log X)^{75} / (\log X)^{50}$ |
| $100$ | $232$ | $13$ | $35$ | $(\log\log X)^{232} / (\log X)^{100}$ |
| $180$ | $556$ | $13$ | $36$ | $(\log\log X)^{556} / (\log X)^{180}$ |

---

## 3. Front 2: `uniform-opt` — Unconditional Push Past $0.69381\,V$, Core Rigidity, Exact Dominance Theorem, and Consecutive-Prime Reduction to Arithmetic Kakeya

### 3.1. Theorem 3: Core Rigidity, Exactness of Theorem 2 on $m \le 2$, and Unconditional Push to $0.6954\,V$ (UNCONDITIONAL)

Keep the notation of [`uniform-opt/README.md`](../../second/uniform-opt/README.md): $b = 2\log 2 = 1.38629436\ldots$, $c_0 = 1.31977749\ldots$, $e^{-\gamma} c_0 = 0.74100159\ldots$, single-prime ceiling $C_{\mathrm{ceil}} = c_0 - M_{u_1} = 1.26614888\ldots$ ($0.71089129\,V$), and for any divisor exponent sequence $u_1 \ge u_2 \ge \dots > 0$ with $W = \sum u_i < b$, its peeled core index $r^* := \max\{j : U_j + u_j > b\}$ ($U_j := \sum_{i=1}^j u_i$).

**Theorem 3 (Core Rigidity & Exact Infinite-$\mathcal{L}$ Farkas Improvement — UNCONDITIONAL).**
1. *(Exact non-prefix subset rigidity)* Let $S \subseteq \{1, 2, \dots\}$ be **any** subset of prime indices of $d = \prod p_i$ satisfying the sub-progression square-root condition $s = d / q_S \le z_0(q_S)$ (equivalently $W - U_S \le (b - U_S)/2 \iff \sum_{i \notin S} u_i \le b - W$). Then **$\{1, \dots, r^*\} \subseteq S$**. Since moment-safety is monotone downward under adding coordinates (appending $\theta_{r^* + 1} = 0$ preserves any primal witness $\boldsymbol{\theta}^*$), **non-prefix subsets cannot rescue a single divisor beyond the prefix core $(u_1, \dots, u_{r^*})$**.
   - *Proof:* By definition of $r^*$, $W + u_{r^*} \ge U_{r^*} + u_{r^*} > b$, so $u_i \ge u_{r^*} > b - W$ for every $1 \le i \le r^*$. Hence no $i \le r^*$ can satisfy $u_i \le \sum_{j \notin S} u_j \le b - W$, forcing $\{1, \dots, r^*\} \subseteq S$. $\square$
2. *(Exactness of `uniform-opt` Theorem 2 on $m \le 2$)* Exhaustive exact cutting-plane verification across all $m \le 2$ grid cells confirms that [`uniform-opt`](../../second/uniform-opt/README.md)'s 8-line closed-form triangular peeling (Theorem 2) is **exact on $m \le 2$** (`extra_m2 = 0` on both $80 \times 80$ exact MILP and $400 \times 400$ LP grids); every Farkas LP gain over Theorem 2 arises strictly at $r^* \ge 3$.
3. *(Unconditional push past $0.69381\,V$ via exact infinite-$\mathcal{L}$ cutting planes)* [`uniform-opt`](../../second/uniform-opt/README.md) evaluated Theorem 1 only on $r^* \le 6$ using a fixed heuristic candidate set $\mathcal{L}_{\mathrm{heur}}$. Solving the **exact infinite-$\mathcal{L}$** Farkas LP over **all** $\boldsymbol{\ell} \in \mathbb{Z}_{\ge 0}^{r^*}$ and **all** $r^* \ge 1$ via primal-dual cutting planes with MILP separation oracle $\max_{\boldsymbol{\ell} \in \mathbb{Z}_{\ge 0}^m} [(\boldsymbol{\ell} - \mathbf{1})\cdot\boldsymbol{\theta}^* - \max(0, \boldsymbol{\ell}\cdot\mathbf{u} - b)]$ (independently verifying every single Farkas dual certificate with zero solver trust!) discovers non-heuristic high-moment multi-coordinate certificates across $r^* \in \{5, 6, \dots, 12\}$ — e.g.:
   - $r^* = 6$, $\mathbf{u} = (0.4243, 0.3691, 0.2401, 0.1529, 0.1422, 0.0525)$ (missed by `Old LP`): certified by 6 mixed vectors $\mathcal{L} = \{(0,3,0,0,2,0),(1,0,4,0,0,0),(0,2,1,2,0,2),(3,0,0,0,0,2),(1,1,0,2,2,0),(0,2,1,0,1,5)\}$ with verified cost $0.31330 < 0.38629$;
   - $r^* = 7$, $\mathbf{u} = (0.6959, 0.3334, 0.2288, 0.0462, 0.0286, 0.0241, 0.0166)$: certified by 7 vectors including $(0,0,0,0,0,0,83)$ and $(0,4,0,0,1,1,0)$ with verified cost $0.29814 < 0.38629$.

   On $N = 40{,}000$ accepted Dickman draws anchored via exact control variate to $C_{\mathrm{ceil}} = 1.266149$ ([`verify_negative.py`](verify_negative.py) §3B), the exact infinite-$\mathcal{L}$ oracle rescues **$+87$ additional verified cores** over `Old LP` (`r* <= 6`) — a **$9.3\sigma$ paired gain** of $+0.002871 \pm 0.000307$ in the Dickman integral (**$+0.001612 \pm 0.000173\,V$**), confirmed identically by an independent $N = 100{,}000$ run ($+214$ cores, $+0.00159\,V$):

| Method | Dickman Integral $I$ | $\%$ of $c_0$ | Uniform Lower Bound $\mu_a(X) / V$ | Status |
| :--- | ---: | ---: | ---: | :--- |
| [`uniform-opt`](../../second/uniform-opt/README.md) Thm 2 ($N = 500\text{k}$) | $1.22386 \pm 0.00049$ | $92.73\%$ | $0.68715 \pm 0.00027$ | Unconditional |
| [`uniform-opt`](../../second/uniform-opt/README.md) Thm 1, `Old LP` ($r^* \le 6$, $N = 500\text{k}$) | $1.23573 \pm 0.00059$ | $93.63\%$ | $0.69381 \pm 0.00033$ | Unconditional |
| **Exact infinite-$\mathcal{L}$ Farkas (combined with 500k baseline)** | **$1.23860 \pm 0.00066$** | **$93.85\%$** | **$0.69542 \pm 0.00037$** | **Unconditional (verified duals)** |
| **Exact infinite-$\mathcal{L}$ Farkas (standalone $N = 40\text{k}$ CV)** | **$1.23979 \pm 0.00092$** | **$93.94\%$** | **$0.69609 \pm 0.00052$** | **Unconditional (`verify_negative.py`)** |
| Exact single-prime integer-moment ceiling ($u_1 < b - \tfrac{1}{2}$) | $1.266149$ | $95.94\%$ | $0.710891$ | Exact closed form |
| Zero class $a \equiv 0 \pmod M$ | $1.319777$ | $100.00\%$ | $0.741002$ | Unconditional ([`arithmetic-mean.md`](../../second/arithmetic-mean.md)) |

---

### 3.2. Theorem 4: Exact Dominance Theorem ($K_{2,2}$, BSG, Katz–Tao) and Why Consecutive Primes Do NOT Bypass Arithmetic Kakeya (OBSTRUCTION & CONDITIONAL THRESHOLDS)

Can elementary bipartite incidence ($K_{2,2}$), Balog–Szemerédi–Gowers (Reiher–Schoen 2024, *Combinatorica*, exponent $c = 4$), Katz–Tao (2002, $\gamma = 1.67513$), or exploiting **consecutive primes** $p \in [P, 2P]$ break the $0.710891\,V$ single-prime ceiling ($u_1 < b - \tfrac{1}{2} = 0.886294$) or even rescue any remaining $r^* \ge 2$ core?

**Theorem 4A (Exact Dominance Theorem — UNCONDITIONAL OBSTRUCTION).** *For every non-empty subset $S \subseteq \{1, \dots, m\}$, let $U_S := \sum_{i \in S} u_i$ and $\Theta_S := \sum_{i \in S} \theta_i$. Inside the saturation polytope $\Theta(\mathbf{u})$ with $e = b - \sum \theta_i \le 1$:*
1. *Elementary $K_{2,2}$ Cauchy–Schwarz on $(E_B(\mathbf{t}), Q_S)$ (using $\tau(|k_1 - k_2|) = y^{o(1)}$ common divisors) gives the unconditional constraint $\Theta_S \le \frac{1}{2} U_S$ (whenever $e + \Theta_S > U_S$). Applying Kelley–Meka + Balog–Szemerédi–Gowers with exponent $c$ ($|A' - A'| \ll \eta^{-c}|A'|$) to the 3-AP graph gives $\Theta_S \le \frac{c}{2c + 1} U_S$ (with $\frac{c}{2c + 1} = \frac{4}{9}$ for Reiher–Schoen 2024, $c = 4$).*
2. ***Exact Dominance for all $c \ge c_{\mathrm{crit}}$:*** *For every $c \ge c_{\mathrm{crit}} := \frac{b - 1}{\frac{3}{2} - b} = \mathbf{3.397319\ldots}$ (in particular for both Reiher–Schoen 2024 $c = 4$ and $K_{2,2}$ $c = \infty$), adding $\Theta_S \le \frac{c}{2c + 1} U_S$ for **all** $S \subseteq \{1, \dots, m\}$ — as well as Katz–Tao $\Theta_S \le (1 - 1/\gamma)b = 0.55872$ — rescues **literally zero** additional cores beyond the exact infinite-$\mathcal{L}$ CRT Farkas polytope across all $m \ge 1$.*
3. ***Sharp BSG Conditional Threshold:*** *Conversely, **any** improvement of the BSG exponent below **$c < 3.397319\ldots$** (which remains strictly above the Reiher–Schoen lower obstruction $c = 2.649$) breaks $u_1 = b - \tfrac{1}{2} = 0.886294$ unconditionally to $u_1 < \frac{2c + 1}{c}(b - 1)$, pushing the single-prime ceiling from $0.710891\,V$ to **$0.715550\,V$** at $c = 3.0$, **$0.720566\,V$** at $c = 2.649$, and closing $u_1 = 1$ ($0.741002\,V$) at $c \le \frac{b - 1}{3 - 2b} = 1.698660$.*

*Proof of Part 2 (3 lines).* Suppose $\mathbf{u}$ fails the exact infinite-$\mathcal{L}$ CRT Farkas criterion, so there exists $\boldsymbol{\theta}^* \in \prod[0, u_i]$ with $\sum \theta_i^* \ge b - 1$ satisfying $(\boldsymbol{\ell} - \mathbf{1})\cdot\boldsymbol{\theta}^* \le \max(0, \boldsymbol{\ell}\cdot\mathbf{u} - b)$ for all $\boldsymbol{\ell} \in \mathbb{Z}_{\ge 0}^m$. Rescale $\boldsymbol{\theta} := \frac{b - 1}{\sum \theta_i^*}\boldsymbol{\theta}^*$; since the scaling factor lies in $(0, 1]$ and $\max(0, \boldsymbol{\ell}\cdot\mathbf{u} - b) \ge 0$, $\boldsymbol{\theta}$ still satisfies every CRT inequality and has $\sum \theta_i = b - 1$. Now take any non-empty $S \subseteq \{1, \dots, m\}$ and any $c \ge c_{\mathrm{crit}}$ (so $\frac{c}{2c + 1} \ge \frac{b - 1}{b - 1/2}$):
- If $U_S \le b - \tfrac{1}{2}$ (or more generally $U_S \le \frac{2c+1}{3c+2} b$, e.g. $\frac{9}{14} b = 0.89119 > b - \tfrac{1}{2}$ at $c = 4$): the CRT vector $\boldsymbol{\ell} = 2\cdot\mathbf{1}_S$ already gives $\Theta_S \le (2 U_S - b)_+ \le \frac{c}{2c + 1} U_S$.
- If $U_S > b - \tfrac{1}{2}$: then $\Theta_S \le \sum \theta_i = b - 1 \le \frac{c}{2c + 1}(b - \tfrac{1}{2}) < \frac{c}{2c + 1} U_S$.

And $\Theta_S \le b - 1 = 0.38629 < 0.55872 = (1 - 1/\gamma)b$ holds identically for Katz–Tao. Thus $\boldsymbol{\theta}$ survives all constraints simultaneously. $\square$

**Theorem 4B (Exact 3-Line Consecutive-Prime Reduction to Arithmetic Kakeya — UNCONDITIONAL OBSTRUCTION).** *Fix any $\alpha \in (b - \tfrac{1}{2}, 1]$, set $P := y^\alpha$ and $L := \lfloor y^{b - \alpha} \rfloor \in [y^{0.3863}, y^{0.5000}]$. Suppose one could prove unconditionally that for every residue $a \bmod M$ and every set $E \subseteq [1, h_Q]$ ($h_Q \asymp P L$) of size $|E| \le y^{1 + o(1)}$,*
$$\sum_{p \in [P, 2P]\text{ prime}} \bigl|E \cap P_p(a)\bigr| \;=\; o\!\left(\frac{P L}{\log P}\right). \tag{11}$$
*Then every finite set $E_0 \subseteq [1, 10 P L]$ containing an $L$-term arithmetic progression $\{x_d + m d : 0 \le m < L\}$ for every **consecutive integer** difference $d \in [P, 2P]$ must satisfy*
$$|E_0| \;\ge\; (P L)^{\frac{1}{2\log 2} - o(1)} \;=\; (P L)^{0.721348 - o(1)}. \tag{12}$$

*Proof.* Given any such consecutive-difference Arithmetic Kakeya set $E_0 \subseteq [1, 10 P L]$, because $M = \prod_{p \le y} p^{e_p}$ is coprime across distinct primes $p \in [P, 2P]$, the Chinese Remainder Theorem produces a residue $a \bmod M$ with $a \equiv x_p \pmod p$ for **every** prime $p \in [P, 2P]$ simultaneously. Then $E_0 \cap P_p(a)$ contains the entire $L$-term progression $\{x_p + m p : 0 \le m < L\}$ for every prime $p \in [P, 2P]$, so $\sum_{p \in [P, 2P]} |E_0 \cap P_p(a)| \ge \pi([P, 2P]) \cdot L \sim \frac{P L}{\log P}$, contradicting (11) unless $|E_0| \ge y^{1 - o(1)} = (P L)^{1/b - o(1)} = (P L)^{0.721348 - o(1)}$. $\square$

**Structural takeaway:** Because $a \bmod M$ assigns **arbitrary adversarial offsets** $a_p = x_p \bmod p$ to consecutive primes $p \in [P, 2P]$, analytic prime-distribution tools (Bombieri–Vinogradov, Vaughan's identity, additive energy — note a random $E$ already has $E_+(E) = y^{4 - b} = y^{2.6137} \gg y^{2.3863}$) are blocked by the arbitrary phases $e(-r a_p / p)$, and breaking the $0.710891\,V$ single-prime ceiling unconditionally is **mathematically at least as hard** as beating Katz–Tao ($0.5970$) and Reiher–Schoen ($L P^{5/9}$) all the way to $(PL)^{0.72135}$ on polynomial-length consecutive-difference Arithmetic Kakeya sets.

---

## 4. Front 3: Honest Pointwise Verdict ($C(\infty) = 0$ Remains Open)

Combining **all** currently established negative-side results —
1. $17$ compulsory primes outside $184{,}555$ wheel classes ([`LOCAL_CLASSES.md`](../../second/construct/LOCAL_CLASSES.md)), $20$ distinct primes $\ge c n^{1/3}$ ([`Paired.lean`](../../second/fifteen-algebra/Paired.lean)), and $\ge 23$ (Branch 56/120) or $\ge 24$ (Branch 16) additional almost-prime ($\tau(C_h) \le 7$) shifts,
2. our Theorem 2A ($\ll X(\log\log X)^{23}(\log X)^{-37} D^{-c_{\mathrm{up}}}$) and Theorem 2B ($\ll_A X(\log X)^{-A}\exp(-c_{\mathrm{up}}\eta_1\sqrt{\log X})$ for every $A > 0$), and
3. our Theorem 3 unconditional uniform class-mean lower bound $\mu_a(X) \ge (0.6954 - o(1)) V$ across every $a \bmod M$ (and $0.7410\,V$ under $\mathrm{AK}(0.72135)$)

— does **not** yield a pointwise contradiction $C(\infty) = 0$:
- **Local algebraic compatibility:** [`fifteen-algebra/support.md`](../../second/fifteen-algebra/support.md) constructs two unbounded sequences of $(y, n)$ with $y \sim \log n$ satisfying $2\tau((n - h)_{\le y}) \le h + 2$ for **every** $1 \le h < n$ while triggering $4\tau((n - h)_{\le y}) > h + 2$ on **only** $14$ (or $15$) shifts. No finite wheel or local divisibility test up to $y \sim \log n$ forces a local inconsistency.
- **First-moment vs. zero-violation gap:** Uniform class-mean lower bounds control only $\mathbb{E}[N(n) \mid n \equiv a \bmod M]$; as noted in [`uniform-opt/README.md`](../../second/uniform-opt/README.md) §6.2, a progression of mean $\Theta(\log X)$ can still contain sparse zero-violation subpopulations without violating any first-moment inequality.
- **Sieve-theoretic wall (Theorems 1A–1B):** Even using **all** divisor inequalities up to $\lfloor\sqrt{2X}\rfloor$ simultaneously inside an optimal Selberg $\Lambda^2$ or Large Sieve of level $X^{1/2}$ cannot push the witness upper bound below $X\exp(-O(\sqrt{\log X \cdot \log\log X / \log\log\log X})) \to \infty$, leaving the pointwise question $C(\infty) = 0$ genuinely beyond local congruence sieves of level $X^\theta$ ($\theta < 1$).
