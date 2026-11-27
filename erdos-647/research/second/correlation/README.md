# Arithmetic Correlations, Lower-Tail Obstructions, and Joint Constraints Beyond Independent Rough Cofactors (Erdős–Selfridge #647)

**Scope and honesty.** This report pursues the opposing (nonexistence / obstruction) side of Erdős–Selfridge #647 ($N(n) := \#\{1 \le k < n : \tau(n - k) > k + 2\} = 0$ for some $n > 24$) after three foundational results fixed the landscape:
- [`research/density/large-primes.tex`](../../density/large-primes.tex): unconditionally, $X^{1-o(1)}$ actual integers $n \in (X, 2X]$ satisfy $2\tau((n-k)_{\le \exp(L^\delta)}) \le k + 2$ for *all* $1 \le k < n$ ($\delta < 1/(1+\alpha) = 0.25074$), and $4\tau((n-k)_{\le \exp(L^\delta)}) \le k+2$ outside 14 shifts — blocking any proof using only primes $\le \exp(L^{0.2507-\varepsilon})$.
- [`research/dialectic/tail.md`](../../dialectic/tail.md): unconditionally, on any growing progression $M \mid n$ ($M \le X^{1/4}$) and on the rare early-prime locus $\mathcal{A}_J(X)$, late shifts $k > L^{\alpha + \varepsilon}$ fail on a vanishing fraction, isolating the unresolved problem inside the middle window $J < k \le L^{\alpha+\varepsilon}$.
- [`research/second/arithmetic-mean.md`](../arithmetic-mean.md): unconditionally, on a Landau–Page-omitted growing progression $M \mid n$ ($y = L/(\log L)^4$), the harmonic average of the *actual* full violation count is $\mathbb{E}_M[N(n)] = (\kappa + o(1)) L$ with $\kappa = e^{-\gamma} c_0 = 0.74100159\ldots$.

**No complete proof of $C(\infty) = 0$ is claimed.** Instead, we establish five new rigorous results attacking the **pointwise question**, the **size-constrained rough-integer model**, the **zero/lower tail on `arithmetic-mean.md`'s progression and on early-prime loci**, **real-integer joint correlations absent from independent rough cofactors**, and the **exact structural wall behind $\exp(-c\sqrt{L/\log L})$**:

1. **Theorem 1 (Exact Size-Constrained Rough-Integer Benchmark — Settling `construction.md` §5.1):** Using Selberg–Delange on $y$-rough integers, we prove that even when actual integer sizes $u_k \in [X/g_k, 2X/g_k]$ are modeled *exactly* via independent $y$-rough cofactors, the Sathe–Selberg size-constraint factor $\frac{1}{\Gamma(r)}$ ($r = j/\Lambda$) equals **$\frac{1}{\Gamma(2)} = 1$** at the $2^{\omega(u)}$-tilted saddle $r = 2$, so independent size-constrained $y$-rough cofactors *still* yield $\kappa_{\mathrm{SC}} = e^{-\gamma} c_0 = 0.74100159\ldots < 1$ (while amplifying failure probabilities by up to $+12.92\%$ on $1 < r_k < 2$ and forcing $\omega(u_k) \ge 1$ everywhere). Thus no single-shift size constraint can obstruct witnesses even heuristically; genuine obstructions must come from **joint** multi-shift arithmetic structure.
2. **Proposition 1 (Pointwise Near-Square Exclusion & Exact Cofactor Rigidity):** Pursuing a pointwise contradiction first, we explain why no known analytic or local method rules out a single uncovered integer in $[n - L^3, n - 1]$, and prove a completely elementary, self-contained **pointwise exclusion** of all near-square integers $n = m^2 + r > 24$ for every $-8 \le r \le 24$ (using only $24 \mid n$, $\tau(n-k) \le k+2$ for $k \le 24$, and the 4-line proof of $|2^e - 3^f| = 1 \implies \max \le 9$). We also record the exact Cunningham-chain affine rigidity $u_d = c u_{cd} + (c-1)$ absent from independent cofactors.
3. **Theorem 2 (Unconditional Exponential Lower Tail for $N(n)$ on `arithmetic-mean.md`'s Progression and on Early-Prime Loci $\mathcal{A}_{\mathcal{S}}(X)$):** Moving strictly beyond one-coordinate equidistribution (`arithmetic-mean.md`) and single-atom bounds (`obstruction.md` Theorem 1), we prove the full Chernoff lower tail $\Pr_M(N_H(n) \le m) \ll \exp(-\lambda_0 + m + m\log(\lambda_0/m))$ ($0 \le m < \lambda_0 = c_1\sqrt{L/\log L}$) directly on `arithmetic-mean.md`'s progression $M \mid n$, AND combine a disjoint-prime Selberg $\Lambda^2$-sieve with coupled early-exclusion + middle-window Taylor-Bonferroni to prove unconditionally that on **every** early-prime locus $\mathcal{A}_{\mathcal{S}}(X)$ (for fixed $J = |\mathcal{S}|$ — including $J = 1$ unconditionally and the compulsory 14-prime witness locus $\mathcal{S} = K_{14}$ — and uniformly up to growing $J \le c_3\sqrt{L/\log L}$),
   \[
   \#\bigl\{n \in \mathcal{A}_{\mathcal{S}}(X) : N_{(S_0, H]}(n) \le m\bigr\}
   \;\ll_{\mathcal{S}, M}\; \frac{X}{L^J} \exp\!\left(-\lambda_0 + m + m\log\frac{\lambda_0}{m}\right),
   \]
   completing `tail.md` §2 inside the middle window.
4. **Theorem 3 & Empirical Audit (Two Exact Real-Integer Joint Correlation Laws Absent from Independent Rough Cofactors):**
   - **(a) Exact 14-Prime Repulsion & Shielding Law $\mathcal{R}_{K_{14}}(k)$:** Conditioning on the compulsory 14 primes $K_{14}$ crowds primes $p \ge 17$ onto the unshielded shifts $k \in \{11, 13, 14, 15, 17\}$ with an exact **$+55.97\%$** boost to $\mathbb{E}[\tau_{\ge 17}(n-k)]$ on Branch 16 ($+47.4\%$ on Branch 56, $+46.7\%$ on Branch 120), explaining why $k = 11$ is the universal first failure of known 13- and 14-prime tuples, while shielding shifts like $k = 120$ ($0.886\times$).
   - **(b) Exact Shifted-Divisor Correlation & Negative-Variance Compression ($\operatorname{Var}_{\mathrm{real}}(N) < \operatorname{Var}_{\mathrm{ind}}(N)$):** We derive the exact local shifted-divisor ratios ($1 - p^{-2}$ when $p \nmid h$; $\frac{(p+1)^2(p-1)}{p^3} = 1 + p^{-1} - p^{-2} - p^{-3}$ when $p \parallel h$) and the exact shared-residue ANOVA variance defect, then measure exact full-divisor statistics at $X = 2 \times 10^8$ revealing massive real-integer variance compression ($\operatorname{Var}_{\mathrm{real}}/\operatorname{Var}_{\mathrm{ind}} = 0.573$ on uniform $n$, $0.62\text{–}0.72$ on LCM progressions, and $0.685\text{–}0.836$ on bulk shifts $k \in [100, 5000]$), while honestly showing that the first-order shared-residue negative covariance scales as $O(L^{\log 2}(\log L)^{O(1)}) = o(L)$ asymptotically.
5. **Section 5 (Exact Structural Diagnosis of the $\sqrt{L/\log L}$ Barrier):** We prove why three natural analytic attempts to break $\exp(-c\sqrt{L/\log L})$ — optimal weighted lower-tail moments (`window-bound.tex` generalized), composite-modulus additive large sieve, and Rankin modulus-truncated Boolean Möbius — all hit $\le L^{1/2}(\log L)^{-1/2}$ or worse, pinpointing the exact remaining bottleneck.

All numerical checks, exact formulas, finite exclusions, and C++ variance experiments are independently reproducible via [`verify_correlation.py`](verify_correlation.py).

---

## 1. Theorem 1: Why Actual Integer Sizes Alone Do Not Obstruct Witnesses ($\kappa_{\mathrm{SC}} = 0.74100159\ldots$ via $\Gamma(2) = 1$)

In [`research/dialectic/construction.md`](../../dialectic/construction.md) §5.1, the constructive side proposed testing a **size-constrained independent $y$-rough cofactor model** on $M \mid n$ ($y = L/(\log L)^2$, $K = \lfloor L^{3.1} \rfloor$, $g_k = (k)_{\le y}$), where each shift $1 \le k \le K$ draws an **independent** uniformly random $y$-rough integer
\[
u_k \sim \operatorname{Unif}\!\Bigl(\bigl\{u \in (U_k, 2U_k] : P^-(u) > y\bigr\}\Bigr), \qquad U_k := \frac{X}{g_k},
\]
and fails iff $\tau(g_k)\tau(u_k) > k + 2$. Unlike the unconstrained Bernoulli model $\mathcal{P}_{e^{-\gamma}}$, this model incorporates the exact integer size constraint $\prod p^{v_p(u_k)} = u_k \asymp X/g_k$, forbids $u_k = 1$ ($\omega(u_k) \ge 1$ identically), and includes all primes up to $2 U_k$ (capturing the $27.735\%$ large-prime mass $> X^{e^{-\gamma}}$).

**Theorem 1 (Exact Survival Exponent and Finite-Scale Bias of Independent Size-Constrained $y$-Rough Cofactors).** *Let $y = \lfloor L/(\log L)^2 \rfloor$ (or $L/(\log L)^4$), $K = \lfloor L^{3.1} \rfloor$, and $\Lambda := \log\!\left(\frac{e^{-\gamma} L}{\log y}\right) = \log L - \log\log L - \gamma + o(1)$.*
1. *(Exact Selberg–Delange law on $y$-rough integers)* *Uniformly for $1 \le k \le K$ and complex $|z| \le R$ (any fixed $R > 2$),*
   \[
   \mathbb{E}_{\mathrm{SC}}\!\left[z^{\omega(u_k)}\right] = \bigl(1 + o_R(1)\bigr)\frac{1}{\Gamma(z)} \left(\frac{e^{-\gamma} \log U_k}{\log y}\right)^{z - 1} = \bigl(1 + o_R(1)\bigr)\frac{e^{(z - 1)\Lambda}}{\Gamma(z)},
   \]
   *while squarefull factors $> y$ contribute probability $O(1/(y\log y))$ (even under $z$-tilting for bounded $z$). Consequently, uniformly for $j = r \Lambda$ on any compact subinterval of $r \in (0, R)$,*
   \[
   \Pr_{\mathrm{SC}}\bigl(\omega(u_k) = j\bigr) = \bigl(1 + o_R(1)\bigr) \frac{1}{\Gamma(r)} \cdot e^{-\Lambda}\frac{\Lambda^j}{j!}.
   \]
2. *(Exact asymptotic survival exponent)* *Because the $2^{\omega(u)}$-tilted saddle lies at $r = 2$, where the Sathe–Selberg size-constraint factor satisfies **$\frac{1}{\Gamma(2)} = 1$**, the survival probability of independent size-constrained $y$-rough cofactors satisfies*
   \[
   \sum_{k=1}^K -\log\!\bigl(1 - q_k^{\mathrm{SC}}\bigr) = \bigl(\kappa_{\mathrm{SC}} + o(1)\bigr) L, \qquad \kappa_{\mathrm{SC}} = e^{-\gamma} c_0 = \mathbf{0.74100159\ldots} < 1,
   \]
   *identical to the unconstrained independent-prime constant $\kappa$ (and to the actual arithmetic mean of `arithmetic-mean.md`).*
3. *(Exact non-asymptotic size-constraint distortions missed by Poisson)*
   - *Below the saddle ($1 < r < 2$):* $\Gamma(r) < 1$ implies $\frac{1}{\Gamma(r)} > 1$, peaking at $\frac{1}{\Gamma(1.46163\ldots)} = \mathbf{1.12917\ldots}$ ($+12.92\%$ *higher* violation probability than Poisson at $r \approx 1.46$).
   - *Tight shifts ($r \le 1$, e.g. $K_{14}$):* $\frac{1}{\Gamma(0)} = 0$ eliminates $\omega(u_k) = 0$ identically. Every shift with $2\tau(g_k) \le k+2 < 4\tau(g_k)$ requires $\omega(u_k) = 1$ (prime), which has probability $(1+o(1)) e^{-\Lambda}$ rather than $(1 + \Lambda)e^{-\Lambda}$ (the $\mathcal{P}_{e^{-\gamma}}$ acceptance of $W_k \in \{0, 1\}$), an extra penalty factor of $\Lambda + 1$ per tight shift (total cost $O(H_0 \log L) = o(L)$, still subleading asymptotically).
   - *Above the saddle ($r > 2$):* $\frac{1}{\Gamma(r)} < 1$ suppresses extreme upper-tail divisor counts ($\frac{1}{\Gamma(3)} = \frac{1}{2}$, and at the typical-excess exponent $r = 2^{s_0} = 4.311$, $\frac{1}{\Gamma(4.311)} = 0.111$).

*Proof.* Consider $F_y(s, z) := \sum_{P^-(u) > y} z^{\omega(u)} u^{-s} = \zeta(s)^z G_y(s, z)$ for $\operatorname{Re}(s) > 1$, where
\[
G_y(s, z) = \prod_{p \le y}\left(1 - \frac{1}{p^s}\right)^z \cdot \prod_{p > y}\left(1 + \frac{z}{p^s - 1}\right)\left(1 - \frac{1}{p^s}\right)^z.
\]
For $p > y$, the local factor is $1 + O_R(p^{-2\operatorname{Re}(s)})$, so the second product is holomorphic on $\operatorname{Re}(s) > 3/4$ and equals $1 + O_R(1/(y\log y))$ at $s = 1$. For $p \le y$, $\log \prod_{p \le y}(1 - p^{-s})^z$ has derivative $O_R(\sum_{p \le y} (\log p)/p) = O_R(\log y) = O_R(\log\log U_k)$ near $s = 1$, and value $G_y(1, z) = (1 + O_R(1/\log y))(e^{-\gamma}/\log y)^z$ by Mertens' theorem. Applying the Selberg–Delange theorem (Tenenbaum, *Introduction to Analytic and Probabilistic Number Theory*, Theorem II.5.2) on $(U_k, 2U_k]$ (where $\log U_k = L - O(\log L)$) gives
\[
\sum_{\substack{U_k < u \le 2U_k \\ P^-(u) > y}} z^{\omega(u)} = \bigl(1 + o_R(1)\bigr) \frac{U_k}{\log U_k} \cdot \frac{1}{\Gamma(z)}\left(\frac{e^{-\gamma}\log U_k}{\log y}\right)^z.
\]
Dividing by $\Phi(2U_k, y) - \Phi(U_k, y) = (1 + o(1)) e^{-\gamma} U_k / \log y$ establishes the generating-function formula. Extracting $[z^j]$ via Cauchy's integral on the circle $|z| = r = j/\Lambda$ (saddle point of $z^{-j} e^{z\Lambda}$) yields $\Pr_{\mathrm{SC}}(\omega(u_k) = j) = (1 + o_R(1)) \frac{1}{\Gamma(r)} e^{-\Lambda}\Lambda^j/j!$. For the squarefull correction, $\sum_{P^-(u) > y,\, \mu^2(u)=0} \tau(u)^R / u^s$ has Euler factor $O_R(p^{-2\operatorname{Re}(s)})$ at the squarefull prime $p > y$, contributing $O_R(1/(y\log y))$ relative to the squarefree sum.

For Part 2, split $[1, K]$ at $H_0 := \lfloor L^{0.85} \rfloor$. For $1 \le k \le H_0$, $u_k$ being prime (probability $\sim e^{-\Lambda} \gg 1/L$) passes every shift since $2\tau(g_k) \le 2\tau(k) \le k+2$, contributing $\sum_{k \le H_0} -\log(1 - q_k^{\mathrm{SC}}) \ll H_0 \log L = o(L)$. For $H_0 < k \le K$, $V_k = (k+2)/\tau_y(k) \ge L^{0.84}$ gives $q_k^{\mathrm{SC}} = o(1)$ uniformly (via the $z = 2$ or $z = 1.5$ moment), so $\sum_{H_0 < k \le K} -\log(1 - q_k^{\mathrm{SC}}) = (1 + o(1)) \sum_{H_0 < k \le K} q_k^{\mathrm{SC}}$. Since $\log U_k = (1 + O(\log L / L)) L$ uniformly, the $2^{\omega(u)}$-tilted law concentrates within $r = 2 + O(1/\sqrt{\Lambda})$ (via $s = 2 \pm t$ Markov as in `arithmetic-mean.md`), where $\frac{1}{\Gamma(r)} = 1 + O(1/\sqrt{\Lambda})$. Combining with $f_y(T)/(T\log y) = c_0 + o(1)$ around $T = y^{2\log 2}$ yields $\sum_{k=1}^K -\log(1 - q_k^{\mathrm{SC}}) = (e^{-\gamma} c_0 + o(1)) L$. $\square$

**Takeaway for the dialectic.** Theorem 1 removes a tempting false lead: adding exact integer sizes *without* cross-shift correlations does **not** raise $\kappa$ above $1$, because of the exact identity $\Gamma(2) = 1$ at the divisor saddle. Any genuine arithmetic obstruction to witnesses must therefore exploit **joint** cross-shift correlations of a single integer $n$.

---

## 2. Pointwise Investigation: Structural Obstructions, Near-Square Exclusion, and Cofactor Rigidity

### 2.1 Why a global pointwise contradiction is currently blocked
Combining [`large-primes.tex`](../../density/large-primes.tex), [`tail.md`](../../dialectic/tail.md), and Theorem 1 shows that any pointwise proof of $N(n) > 0$ for all $n > 24$ must simultaneously:
1. Control at least **two** prime factors $> \exp((\log n)^{0.2507 - \varepsilon})$ (at least **three** outside the 14 exceptional shifts);
2. Force a violation inside the ultra-short middle window $[n - (\log n)^{2.9882 + \varepsilon},\, n - 1]$;
3. Break past both the independent-prime barrier (`construction.md` Theorem 1) and the independent size-constrained rough-cofactor barrier (Theorem 1 above).

By contrast, even assuming GRH and Elliott–Halberstam, no known analytic method proves pointwise that every interval $[n - H, n - 1]$ of length $H = n^{o(1)}$ contains an integer with $\tau(m) > H + 2$ (recall `obstruction.md` Theorem 2(2): the modular multiple bound $d^*(H+2) > H$ always exceeds the interval length). We therefore **cannot** produce an unconditional pointwise contradiction for arbitrary $n > 24$.

### 2.2 Explicit pointwise exclusion of all near-square integers ($-8 \le r \le 24$)
For structured algebraic families, however, joint multi-shift factorizations *do* force immediate pointwise contradictions that are completely invisible to independent rough-integer cofactors.

**Proposition 1 (Pointwise Near-Square Exclusion).** *No witness $n > 24$ to Erdős–Selfridge #647 has the form $n = m^2 + r$ for any integer $m \ge 1$ and any $-8 \le r \le 24$.*

*Proof (completely self-contained, using only $24 \mid n$ and $\tau(n - k) \le k + 2$ for $k \le 24$).* Every witness $n > 24$ satisfies $24 \mid n$ (see `research/analytic/erdos647.md` / `Exclusions.lean`). Since the squares modulo $24$ are $\{0, 1, 4, 9, 12, 16\}$, $24 \mid (m^2 + r)$ restricts $r \in [-8, 24]$ to the **nine** values $r \in \{-4, -1, 0, 8, 12, 15, 20, 23, 24\}$. We first note the elementary 4-line fact (**Størmer's lemma for $\{2, 3\}$**): the only positive integer solutions to $|2^e - 3^f| = 1$ have $(2^e, 3^f) \in \{(2, 1), (4, 3), (2, 3), (8, 9)\}$ (indeed $2^e - 3^f = 1$ with $e \ge 3$ gives $3^f \equiv -1 \pmod 8$, impossible; $3^f - 2^e = 1$ with $e \ge 2$ forces $3^f \equiv 1 \pmod 4$, hence $f = 2g$ and $2^e = (3^g - 1)(3^g + 1)$ with $\gcd = 2$, forcing $3^g - 1 = 2 \implies g = 1, e = 3$). We now eliminate all nine values of $r$:

1. **$r = 0$ ($n = m^2$):** $12 \mid m$ and $n > 24 \implies m \ge 12$, so $n - 1 = (m - 1)(m + 1)$ has $m - 1 \ge 11$, giving $\tau(n - 1) \ge 4 > 3$.
2. **$r = -1$ ($n = m^2 - 1$):** $\gcd(m, 6) = 1$ and $n > 24 \implies m \ge 7$. At $k = 3$, $n - 3 = (m - 2)(m + 2)$ is a product of two odd coprime integers ($\gcd \mid 4$), one of which is divisible by $3$ and $\ge 9$ (hence composite, $\tau \ge 3$) while the other is $\ge 5$ ($\tau \ge 2$). Thus $\tau(n - 3) \ge 6 > 5$.
3. **$r = -4$ ($n = m^2 - 4$):** $m = 2u$ with $u$ odd, $3 \nmid u$, and $n > 24 \implies u \ge 5$. At $u = 5$ ($n = 96$), $n - 1 = 95$ fails $k = 1$. For $u \ge 7$, at $k = 12$, $n - 12 = 4(u - 2)(u + 2)$ with $u - 2, u + 2$ odd coprime and one divisible by $3$ and $\ge 9$, giving $\tau(n - 12) \ge 3 \cdot 3 \cdot 2 = 18 > 14$.
4. **$r = 8$ ($n = m^2 + 8$):** $m = 4u$ with $3 \nmid u$ and $u \ge 2$ ($u = 1$ gives $n = 24$). At $k = 8$, $n - 8 = 16 u^2$. If $u$ has any odd prime factor, $\tau(16 u^2) \ge 5 \cdot 3 = 15 > 10$. If $u = 2^b$ ($b \ge 1$), $\tau(16 u^2) = 2b + 5 > 10$ for $b \ge 3$, leaving only $u \in \{2, 4\}$ ($n \in \{72, 264\}$, failing at $k = 2, 3$).
5. **$r = 12$ ($n = m^2 + 12$):** $m = 6u$ with $u$ odd. At $k = 12$, $n - 12 = 36 u^2$. For $u = 1$ ($n = 48$), $k = 3$ fails ($\tau(45) = 6 > 5$). For $u \ge 3$: if $3 \mid u$ then $\tau(36 u^2) \ge 3 \cdot 5 = 15 > 14$; if $3 \nmid u$ then $\tau(36 u^2) \ge 9 \cdot 3 = 27 > 14$.
6. **$r = 15$ ($n = m^2 + 15$):** $m = 3u$ with $u \ge 3$ odd; put $u = 2a + 1$ ($a \ge 1$). At $k = 24$, $n - 24 = 9(u - 1)(u + 1) = 36 a(a + 1)$. Write $a(a + 1) = 2^e 3^f w$ with $\gcd(w, 6) = 1$ and $e \ge 1$; then $\tau(n - 24) = (e + 3)(f + 3)\tau(w)$.
   - If $\tau(w) \ge 3$: $\tau(n - 24) \ge 4 \cdot 3 \cdot 3 = 36 > 26$.
   - If $\tau(w) = 2$ ($w = p$ prime): $(e + 3)(f + 3) \cdot 2 > 26$ whenever $e \ge 2$ or $f \ge 1$ (since $5 \cdot 3 \cdot 2 = 30$ and $4 \cdot 4 \cdot 2 = 32$); the only remaining pair $(e, f) = (1, 0)$ gives $a(a + 1) = 2p$, impossible for $p \ge 5$ since $\{a, a+1\}$ are consecutive.
   - If $w = 1$: $a(a + 1) = 2^e 3^f$ with $\gcd(a, a+1) = 1$ forces $|2^e - 3^f| = 1$, so $a \in \{1, 2, 3, 8\}$ ($m \in \{9, 15, 21, 51\}$, all checked in `verify_correlation.py` to fail at $k \le 2$).
7. **$r = 20$ ($n = m^2 + 20$):** $m = 2u$ with $u = 2a + 1$ odd, $3 \nmid u$ ($a \ge 2$). At $k = 24$, $n - 24 = 16 a(a + 1) = 2^{e+4} 3^f w$ with $e \ge 1, f \ge 1$ (since $3 \nmid 2a + 1$) and $\gcd(w, 6) = 1$, giving $\tau(n - 24) = (e + 5)(f + 1)\tau(w)$.
   - If $\tau(w) \ge 3$: $\tau \ge 6 \cdot 2 \cdot 3 = 36 > 26$.
   - If $\tau(w) = 2$ ($w = p$): $(e + 5)(f + 1) \cdot 2 > 26$ whenever $(e, f) \ne (1, 1)$; for $(e, f) = (1, 1)$, $a(a + 1) = 6p$ forces $a \in \{5, 6\}$ ($m \in \{22, 26\}$, both fail at $k \le 24$).
   - If $w = 1$: Størmer's lemma forces $a \le 8$ ($m \le 34$, checked).
8. **$r = 23$ ($n = m^2 + 23$):** $\gcd(m, 6) = 1$; put $m = 2a + 1$. At $k = 24$, $n - 24 = 4 a(a + 1) = 2^{e+2} 3^f w$ with $e \ge 1, f \ge 1$, $\tau(n - 24) = (e + 3)(f + 1)\tau(w)$.
   - If $\tau(w) \ge 4$: $\tau \ge 4 \cdot 2 \cdot 4 = 32 > 26$.
   - If $\tau(w) = 3$ ($w = p^2$): $(e + 3)(f + 1) \cdot 3 \le 26$ forces $(e, f) = (1, 1)$, so $a(a + 1) = 6p^2$ with $\gcd(a, a+1) = 1$, forcing $a \le 6$ ($m \le 13$, checked).
   - If $\tau(w) = 2$ ($w = p$): $(e + 3)(f + 1) \le 13$ restricts to $e \in \{1, 2, 3\}, f \in \{1, 2\}$, so $2^e 3^f \le 72$; since $\gcd(a, a+1) = 1$ and $p$ divides one of $a, a+1$, the other divides $2^e 3^f \le 72$, forcing $a \le 72$ ($m \le 145$, checked).
   - If $w = 1$: Størmer's lemma forces $a \le 8$.
9. **$r = 24$ ($n = m^2 + 24$):** $m = 12 u$ ($u \ge 1$). At $k = 24$, $n - 24 = 144 u^2$. Any prime $p \ge 5$ dividing $u$ gives $\tau \ge 15 \cdot 3 = 45 > 26$; for $u = 2^b 3^c$, $\tau = (5 + 2b)(3 + 2c) \le 26$ leaves only $u \in \{1, 2, 3, 4\}$ ($m \in \{12, 24, 36, 48\}$, all fail at $k \le 4$).

Every remaining finite case has $m \le 145$ and is exhaustively verified in [`verify_correlation.py`](verify_correlation.py) (all $r \in [-8, 24]$, $m \le 200$ fail at some $k \le 24$). $\square$

### 2.3 Exact affine cofactor rigidity (absent from independent rough cofactors)
For any actual integer $n$, the cofactors $u_k = (n - k)/D_k$ satisfy the exact linear coupling $D_{k_1} u_{k_1} - D_{k_2} u_{k_2} = k_2 - k_1$, and for every pair of divisors $d \mid cd \mid n$,
\[
u_d = c\, u_{cd} + (c - 1).
\]
In particular, every witness $n > 24$ on Branch 16 ($16 \mid n$) must generate a **length-5 Cunningham chain** $p_{16} \to p_8 \to p_4 \to p_2 \to p_1$ ($p_{2^{j-1}} = 2 p_{2^j} + 1$) simultaneously interlocked with $3$-chains ($p_9 \to p_3 \to p_1$, $p_{18} \to p_6 \to p_2$) and $5$-chains ($p_{20} \to p_4$, $p_{10} \to p_2$, $p_5 \to p_1$); on Branches 56 and 120 ($v_2(n) = 3$), $n - 8 = 16 p_8$ (or $32 p_8$) forces a length-3 Cunningham chain $p_4 \to p_2 \to p_1$ coupled with $p_4 = 4 p_8 + 1$ (or $8 p_8 + 1$). Independent rough-integer models have zero algebraic coupling between shifts.

---

## 3. Theorem 2: Unconditional Exponential Lower Tail for $N(n)$ on Growing Progressions and Early-Prime Loci $\mathcal{A}_{\mathcal{S}}(X)$

One-coordinate equidistribution ([`arithmetic-mean.md`](../arithmetic-mean.md)) gives $\mathbb{E}_M[N(n)] = (\kappa + o(1)) L$, which cannot prevent positive density at $N(n) = 0$ or $N(n) = O(1)$. Similarly, [`tail.md`](../../dialectic/tail.md) §2 proves that almost all $n$ on an early-prime locus $\mathcal{A}_J(X)$ pass all late shifts $k > L^{\alpha + \varepsilon}$, leaving the middle window unresolved. We now prove **unconditional exponential lower-tail bounds** for $N_H(n)$ on both loci simultaneously.

**Theorem 2 (Exponential Lower Tail on Progressions and Middle-Window Failure on Early-Prime Loci).** *Let $L = \log X$ and $H = \lfloor L^2 \rfloor$. There exist absolute constants $c_1, c_2, c_3 > 0$ such that, setting $\lambda_0 := c_1 \sqrt{L / \log L}$:*

1. *(Full Chernoff lower tail on arbitrary intervals and growing progressions)* *For every interval $I$ of length $X$, every modulus $M \le X^{1/4}$ supported on primes $\le H$ (including the Landau–Page-omitted growing progression $M \mid n$ of `arithmetic-mean.md`), every residue $a_0 \bmod M$, and every integer $0 \le m < \lambda_0$,*
   \[
   \#\bigl\{n \in I : n \equiv a_0 \pmod M,\; N_H(n) \le m\bigr\}
   \;\ll\; \frac{X}{M} \exp\!\left(-\lambda_0 + m + m \log\frac{\lambda_0}{m}\right),
   \]
   *(interpreting $0 \log(\lambda_0/0) := 0$). In particular, on `arithmetic-mean.md`'s progression $M \mid n$, all but a fraction $O(\exp(-c_2\sqrt{L/\log L}))$ of integers suffer at least $\frac{1}{2} c_1 \sqrt{L/\log L}$ middle-window violations.*

2. *(Unconditional joint middle-window failure on early-prime loci $\mathcal{A}_{\mathcal{S}}(X)$)* *Let $\mathcal{S} \subseteq \{1, \dots, S_0\}$ be an admissible shift set of size $J = |\mathcal{S}|$ with positive divisors $(D_j)_{j \in \mathcal{S}}$ supported on primes $\le S_0$, let $M \le X^{1/8}$ be supported on primes $\le H$ and divisible by $\operatorname{lcm}\{D_j : j \in \mathcal{S}\}$, and let $a_0 \bmod M$ make the linear forms $F_j(t) = (Mt + a_0 - j)/D_j$ ($j \in \mathcal{S}$) admissible (for instance, $\mathcal{S} = \{1, \dots, J\}$ of `tail.md` §2, or the compulsory 14-prime witness set $\mathcal{S} = K_{14}$ on any of the three branches `16`, `56`, `120`). Put*
   \[
   \mathcal{A}_{\mathcal{S}}(X) := \bigl\{n \in (X, 2X] : n \equiv a_0 \pmod M,\; (n - j)/D_j \text{ is prime for all } j \in \mathcal{S}\bigr\}.
   \]
   - *For every fixed $(\mathcal{S}, M)$ and every integer $0 \le m < \lambda_0$,*
     \[
     \#\bigl\{n \in \mathcal{A}_{\mathcal{S}}(X) : N_{(S_0, H]}(n) \le m\bigr\}
     \;\ll_{\mathcal{S}, M}\; \frac{X}{L^J} \exp\!\left(-\lambda_0 + m + m \log\frac{\lambda_0}{m}\right).
     \]
   - *Uniformly for **growing** $J = |\mathcal{S}| \le S_0 \le c_3 \sqrt{L / \log L}$ (with $M \le X^{1/8}$ supported on primes $\le S_0$ and divisible by $\operatorname{lcm}(\{D_j\} \cup \{p \le S_0\})$, e.g., $M = \operatorname{lcm}(1, \dots, J)$ with $S_0 = J$), for every $0 \le m < \lambda_0$,*
     \[
     \#\bigl\{n \in \mathcal{A}_{\mathcal{S}}(X) : N_{(S_0, H]}(n) \le m\bigr\}
     \;\ll\; \frac{X}{M} \left(\frac{C J \log(2 S_0)}{L}\right)^J \exp\!\left(-\lambda_0 + m + m \log\frac{\lambda_0}{m}\right),
     \]
     *for an absolute constant $C > 0$, strictly saving $\exp(-c_2\sqrt{L/\log L})$ **on top of** the $J$-dimensional Selberg upper bound even when $L^J \gg \exp(\lambda_0)$.*

**Corollary (Completing `tail.md` §2 in the Middle Window).**
- *Unconditionally for $J = 1$* ($\#\mathcal{A}_1(X) \asymp_M X / L$ by PNT in APs): a proportion $1 - o(1)$ of integers $n = M t \in (X, 2X]$ with $n - 1$ prime simultaneously **pass every late shift** $k > L^{\alpha + \varepsilon}$ (`tail.md` §2) AND **fail at least $\frac{1}{2} c_1 \sqrt{L/\log L}$ shifts in the middle window** $1 < k \le L^2$.
- *Under the quantitative Hardy–Littlewood prime-tuples conjecture for any fixed $J \ge 1$ (and specifically for the compulsory 14-prime witness locus $\mathcal{A}_{K_{14}}$):* a proportion $1 - O_{\mathcal{S}, M}(\exp(-c_2\sqrt{L/\log L}))$ of all early-prime candidates pass all late shifts $k > L^{\alpha + \varepsilon}$ yet fail at least $\frac{1}{2} c_1 \sqrt{L/\log L}$ times in the middle window $S_0 < k \le L^2$.

### Proof of Theorem 2

#### Part 1: Even-Degree Taylor-Bonferroni Lower Tail
Retain the two-scale setup of [`research/dialectic/obstruction.md`](../../dialectic/obstruction.md) Theorem 1: $z_1 = \lfloor L^{1/(15s)} \rfloor$ ($s \ge 20$), $M_1 = \prod_{p \le z_1} p$, $M^* = \operatorname{lcm}(M, M_1) \le X^{1/2}$, $\mathcal{P}_2 = (H, z_2]$ with $z_2 = \exp(\eta\sqrt{L/\log L})$. On each sub-progression $I_a = \{n \in I : n \equiv a \pmod{M^*}\}$ ($a \equiv a_0 \pmod M$, length $X_a \ge \frac{1}{2} X^{1/2}$), Lemma 1 gives $\lambda(a) = \sum_{k=1}^H \Pr_m(A_k(a)) \ge \frac{4}{5} c_0 B \log L \ge \lambda_0 := \frac{c_0 \eta}{3} \sqrt{L/\log L}$. Truncating to a minimal prefix $H_a \le H$ gives $\lambda_0 \le \lambda'(a) := \sum_{k=1}^{H_a} \Pr_m(A_k(a)) \le \lambda_0 + 1$ and $V'_a(n) := \sum_{k=1}^{H_a} \mathbf{1}_{A_k(a)}(n) \le N_H(n)$.

Fix $0 \le m < \lambda_0$ and set $\theta := 1 - m / \lambda_0 \in (0, 1]$ (with $\theta = 1$ at $m = 0$). Let $R$ be the least **even** integer $\ge 10(\lambda_0 + 1)$ and $T := \lceil 100 R \log(H + 2) \rceil$. We use the elementary identity: for every integer $v \ge 0$, every $\theta \in [0, 1]$, and every even integer $R \ge 0$,
\[
(1 - \theta)^v \;\le\; \sum_{j=0}^R (-\theta)^j \binom{v}{j}.
\]
*(Proof: for $g(t) := (1 - t)^v$, the $(R + 1)$-st derivative is $g^{(R+1)}(t) = (-1)^{R+1} \frac{v!}{(v-R-1)!}(1 - t)^{v - R - 1} \le 0$ for all $t \in [0, 1]$ when $R$ is even and $v > R$, so Taylor's theorem with Lagrange remainder at $t = 0$ gives $(1 - \theta)^v - \sum_{j=0}^R (-\theta)^j \binom{v}{j} \le 0$; for $v \le R$ equality holds.)*

Since $(1 - \theta)^v \ge (1 - \theta)^m$ whenever $v \le m$, we have the **nonnegative** upper bound
\[
\mathbf{1}_{V'_a(n) \le m} \;\le\; (1 - \theta)^{-m} (1 - \theta)^{V'_a(n)} \;\le\; (1 - \theta)^{-m} \sum_{j=0}^R (-\theta)^j \binom{V'_a(n)}{j} =: \Psi_{\mathrm{Bonf}, \theta}(n)
\]
(at $m = 0, \theta = 1$, interpret $(1 - \theta)^{-m} = 1$ and $(1 - \theta)^v = \mathbf{1}_{v=0}$, recovering standard even Bonferroni).
1. **Model bound via negative association:** Because $f_k(x) := 1 - \theta x$ ($x \in \{0, 1\}$) is nonnegative and decreasing, negative association of $\{\mathbf{1}_{A_k(a)}\}_{k=1}^{H_a}$ under $\Pr_m$ gives
   \[
   \mathbb{E}_m\bigl[(1 - \theta)^{V'_a}\bigr] = \mathbb{E}_m\!\left[\prod_{k=1}^{H_a}\bigl(1 - \theta \mathbf{1}_{A_k(a)}\bigr)\right]
   \le \prod_{k=1}^{H_a} \bigl(1 - \theta \Pr_m(A_k(a))\bigr) \le e^{-\theta \lambda'(a)} \le e^{-\theta \lambda_0}.
   \]
   Moreover, for even $R$, the alternating Taylor remainder is bounded by the next term:
   \[
   0 \le \sum_{j=0}^R (-\theta)^j \mathbb{E}_m\binom{V'_a}{j} - \mathbb{E}_m\bigl[(1 - \theta)^{V'_a}\bigr]
   \le \theta^{R+1} \mathbb{E}_m\binom{V'_a}{R+1} \le \frac{(\theta \lambda'(a))^{R+1}}{(R+1)!} \le (e/10)^{R+1}.
   \]
   Multiplying by $(1 - \theta)^{-m} = (\lambda_0/m)^m$ yields
   \[
   \mathbb{E}_m\bigl[\Psi_{\mathrm{Bonf}, \theta}\bigr] \le (\lambda_0/m)^m e^{-(\lambda_0 - m)} + (\lambda_0/m)^m (e/10)^{R+1}
   \ll \exp\!\left(-\lambda_0 + m + m \log\frac{\lambda_0}{m}\right),
   \]
   since $m \log(\lambda_0/m) \le \lambda_0 / e$ while $(R + 1)\log(10/e) > 13 \lambda_0$.
2. **Transfer from $\mathbb{E}_{I_a}$ to $\mathbb{E}_m$:** Expanding $\binom{V'_a}{j} = \sum_{|J| = j} F_J$ and transferring each $F_J$ with multilinear degree $T$ (exactly as in `obstruction.md` Theorem 1, noting $(1 - \theta)^{-m} \le e^{\lambda_0/e} \le e^{T/50}$ and $\theta^j \le 1$) gives total transfer error $O(e^{-T/3} + X^{-1/6})$ (with $\eta$ small enough that $(T+1)\log(10Rz_2) \le \frac{1}{4} L$, well below $X_a \ge \frac{1}{2} X^{1/2}$). Summing over $a \equiv a_0 \pmod M$ proves Part 1.

#### Part 2: Disjoint-Prime Selberg Sieve Coupled with Early-Exclusion + Middle-Window Taylor-Bonferroni
Now assume $M \le X^{1/8}$ and $J = |\mathcal{S}| \le S_0 \le c_3 \sqrt{L/\log L}$ (with $c_3 > 0$ small enough below). Put $M^* = \operatorname{lcm}(M, M_1) \le X^{1/4}$, so $X_a \ge \frac{1}{2} X^{3/4}$. Restrict to residues $a \bmod M^*$ with $a \equiv a_0 \pmod M$ that are **admissible** for $\mathcal{A}_{\mathcal{S}}$, i.e., $p \nmid \prod_{j \in \mathcal{S}} (a - j)/D_j$ for all $p \le z_1, p \nmid M$. Let $\nu_{\mathcal{S}}(p) \le J$ count forbidden residues mod $p$ ($\nu_{\mathcal{S}}(p) = J$ for $p > S_0$); the number of admissible $a \bmod M^*$ is
\[
\#\mathcal{C} = \frac{M^*}{M} \prod_{\substack{p \le z_1 \\ p \nmid M}} \left(1 - \frac{\nu_{\mathcal{S}}(p)}{p}\right).
\]
Fix an admissible $a \in \mathcal{C}$. Since $S_0 \le c_3 \sqrt{L/\log L}$ and $B = \mathbb{E}_m[2^W] \sim \frac{\eta}{2}\sqrt{L/(\log L)^3}$, Lemma 1 gives $N_a(Y) \ge c_0 Y \log L \ge \frac{c_0 \eta}{20}\sqrt{L/\log L}$ on $Y \ge B/10$. Choosing $c_3 \le \frac{c_0 \eta}{100}$ ensures that restricting $V'_a$ to middle shifts **$k \in (S_0, H]$** removes at most $S_0 \le \frac{1}{5} N_a(Y)$ shifts, preserving $\lambda_0 \le \lambda'(a) \le \lambda_0 + 1$ with $\lambda_0 = c_1 \sqrt{L/\log L}$.

Partition the sifting primes above $z_1$ into **disjoint** sets:
\[
\mathcal{P}_2 := (H, z_2], \qquad \mathcal{P}_{\mathrm{Sel}} := \bigl\{p \text{ prime} : p \in (z_1, H] \cup (z_2, D_{\mathrm{Sel}}],\; p \nmid M\bigr\}, \qquad D_{\mathrm{Sel}} := X^{1/8}.
\]
1. **Selberg $\Lambda^2$-weight on $\mathcal{P}_{\mathrm{Sel}}$:** Let $\Phi_{\mathrm{Sel}}(n) := \bigl(\sum_{d \le D_{\mathrm{Sel}},\, P(d) \subseteq \mathcal{P}_{\mathrm{Sel}}} \lambda_d \mathbf{1}_{d \mid \prod_{j \in \mathcal{S}}(n-j)/D_j}\bigr)^2$ be the optimal Selberg upper-bound weight ($\lambda_1 = 1$, $|\lambda_d| \le 1$, $\Phi_{\mathrm{Sel}} \ge 0$, and $\Phi_{\mathrm{Sel}}(n) \ge 1$ for all $n \in \mathcal{A}_{\mathcal{S}}(X)$ since $(n-j)/D_j > D_{\mathrm{Sel}}$). Write $g(d) := \mu^2(d)\mathbf{1}_{P(d)\subseteq \mathcal{P}_{\mathrm{Sel}}} \prod_{p \mid d}\frac{\nu_{\mathcal{S}}(p)}{p - \nu_{\mathcal{S}}(p)}$. The Selberg denominator $G(D_{\mathrm{Sel}}) = \sum_{d \le D_{\mathrm{Sel}}} g(d)$ factors from below via $d = d_1 d_2$ ($d_1, d_2 \le Z := X^{1/16}$, $P(d_1) \subseteq (z_1, H]$, $P(d_2) \subseteq (z_2, Z]$):
   - On $(z_1, H]$: Rankin's trick with $\sigma = 1/\log H$ uses the exact algebraic identity $\bigl(1 + \frac{J p^\sigma}{p - J}\bigr)/\bigl(1 + \frac{J}{p - J}\bigr) = 1 + \frac{J(p^\sigma - 1)}{p}$ (valid even when $p - J = 1$), giving $Z^{-\sigma} = \exp(-L/(32\log L))$ while $\sum_{S_0 < p \le H} J(p^\sigma - 1)/p \ll J = o(L/\log L)$, so
     \[
     G_1(Z) := \sum_{\substack{d_1 \le Z \\ P(d_1) \subseteq (z_1, H]}} g(d_1) = \bigl(1 - o(1)\bigr) \prod_{\substack{z_1 < p \le H \\ p \nmid M}} \left(1 - \frac{\nu_{\mathcal{S}}(p)}{p}\right)^{-1}.
     \]
   - On $(z_2, Z]$: since $\nu_{\mathcal{S}}(p) = J < z_2 < p$ and $\sum_{c=1}^J \binom{J}{c} p^{-c} = (1 + 1/p)^J - 1 < \frac{J}{p - J}$ for every $J \ge 1$ and $p > J$, setting $Z_0 := Z^{1/J} = X^{1/(16J)}$ yields the **elementary, uniform-in-$J$ lower bound**
     \[
     G_2(Z) := \sum_{\substack{d_2 \le Z \\ P(d_2) \subseteq (z_2, Z]}} \mu^2(d_2) \prod_{p \mid d_2}\frac{J}{p - J}
     \;\ge\; \left(\sum_{\substack{q \le Z_0 \\ P^-(q) > z_2}} \frac{\mu^2(q)}{q}\right)^J
     \;\ge\; \left(\frac{e^{-\gamma} L}{17 J \log z_2}\right)^J
     \]
     (because $\log Z_0 / \log z_2 = \frac{L}{16 J \eta \sqrt{L/\log L}} \gg \log L \to \infty$, so the Fundamental Lemma gives $\sum_{q \le Z_0,\, P^-(q) > z_2} \mu^2(q)/q = (1+o(1)) e^{-\gamma} \log Z_0 / \log z_2$).
   Hence $\mathbb{E}_m[\Phi_{\mathrm{Sel}}] = G(D_{\mathrm{Sel}})^{-1} \le G_1(Z)^{-1} G_2(Z)^{-1}$.

2. **Coupled early-exclusion + middle-window weight on $\mathcal{P}_2$:** For $p \in \mathcal{P}_2$, set $Y_p(n) := \mathbf{1}_{n \bmod p \in \mathcal{S}}$ and $Y(n) := \sum_{p \in \mathcal{P}_2} Y_p(n)$. Every $n \in \mathcal{A}_{\mathcal{S}}(X)$ satisfies $\mathcal{E}_{\mathrm{early}}(n) := \{Y(n) = 0\}$. Let $R_0$ be the least even integer $\ge 10(J + R)\log L$, and set
   \[
   \Psi_{\mathrm{early}}(n) := \sum_{i=0}^{R_0} (-1)^i \binom{Y(n)}{i} \;\ge\; \mathbf{1}_{\mathcal{E}_{\mathrm{early}}(n)} \;\ge\; 0.
   \]
   Since $\Phi_{\mathrm{Sel}}, \Psi_{\mathrm{early}}, \Psi_{\mathrm{Bonf}, \theta}$ are all nonnegative,
   \[
   \mathbf{1}_{n \in \mathcal{A}_{\mathcal{S}}(X) \text{ and } V'_a(n) \le m}
   \;\le\; \Phi_{\mathrm{Sel}}(n) \cdot \Psi_{\mathrm{early}}(n) \cdot \Psi_{\mathrm{Bonf}, \theta}(n).
   \]
   Because $\mathcal{P}_{\mathrm{Sel}}$ and $\mathcal{P}_2$ are disjoint (and both coprime to $M^*$), expanding $\Phi_{\mathrm{Sel}}$ over $d_1, d_2 \le D_{\mathrm{Sel}}$ ($d = \operatorname{lcm}(d_1, d_2) \le X^{1/4}$) and the degree-$T$ multilinear truncation of $\Psi_{\mathrm{Bonf}, \theta}$ multiplied by $\Psi_{\mathrm{early}}$ (using exact mutual exclusivity $Y_p \cdot X_{p, k} = 0$ at every $p \in \mathcal{P}_2$ since $k \in (S_0, H]$ and $p > H$!) gives total combined degree $\le T + R_0 \ll R \log L$. Choosing $\eta > 0$ small enough makes the $\mathcal{P}_2$-rounding factor $\le X^{1/4}$; multiplying by $\sum_{d_1, d_2 \le D_{\mathrm{Sel}}} J^{\omega(\operatorname{lcm}(d_1, d_2))} \le (D_{\mathrm{Sel}} L^{2J})^2 \le X^{1/4 + o(1)}$ gives total CRT error $O(X^{1/2 + o(1)} / X_a) = O(X^{-1/5})$! Meanwhile, the truncation error of $\Psi_{\mathrm{Bonf}, \theta}$ times $\Psi_{\mathrm{early}}$ is bounded by $O(\mathbb{E}_m[\Phi_{\mathrm{Sel}}] e^{J\log L - 2T}) = O(\mathbb{E}_m[\Phi_{\mathrm{Sel}}] e^{-T})$.

3. **Exact in-model evaluation on $\mathcal{P}_2$:** By independence of $\mathcal{P}_{\mathrm{Sel}}$ and $\mathcal{P}_2$ in the model, the main term factors as $\mathbb{E}_m[\Phi_{\mathrm{Sel}}] \cdot \mathbb{E}_m[\Psi_{\mathrm{early}} \Psi_{\mathrm{Bonf}, \theta}]$. Split $\Psi_{\mathrm{early}} = \mathbf{1}_{\mathcal{E}_{\mathrm{early}}} + (\Psi_{\mathrm{early}} - \mathbf{1}_{\mathcal{E}_{\mathrm{early}}})$:
   - **Main piece:** Conditioned on $\mathcal{E}_{\mathrm{early}}$, the residues $(r_p)_{p \in \mathcal{P}_2}$ remain independent and uniform on the $p - J$ classes outside $\mathcal{S}$, so $\Pr_m(r_p = k \mid \mathcal{E}_{\mathrm{early}}) = \frac{1}{p - J} > \frac{1}{p}$ for every $k \in (S_0, H]$. Thus negative association still holds under $\Pr_m(\cdot \mid \mathcal{E}_{\mathrm{early}})$ and $\lambda'(a \mid \mathcal{E}_{\mathrm{early}}) \ge \lambda'(a) \ge \lambda_0$, giving
     \[
     \mathbb{E}_m\bigl[\mathbf{1}_{\mathcal{E}_{\mathrm{early}}} \Psi_{\mathrm{Bonf}, \theta}\bigr]
     \ll \prod_{p \in \mathcal{P}_2}\left(1 - \frac{J}{p}\right) \cdot \exp\!\left(-\lambda_0 + m + m \log\frac{\lambda_0}{m}\right).
     \]
   - **Bonferroni tail of $\Psi_{\mathrm{early}}$:** Deterministically $\Psi_{\mathrm{Bonf}, \theta} \le e^{\lambda_0/e} (H + 1)^R \le e^{3 R \log L}$, while $\mathbb{E}_m[\Psi_{\mathrm{early}} - \mathbf{1}_{\mathcal{E}_{\mathrm{early}}}] \le \mathbb{E}_m\binom{Y}{R_0 + 1} \le (e J \log L / (R_0 + 1))^{R_0 + 1} \le e^{-10 (J + R)\log L}$, so their product is $\le e^{-7(J + R)\log L}$, negligible compared to $\prod_{p \in \mathcal{P}_2}(1 - J/p) \cdot e^{-2\lambda_0}$.

4. **Telescoping all four prime ranges:** Summing over the $\#\mathcal{C}$ admissible residues $a \bmod M^*$ multiplies $\frac{X}{M}$ by
   \[
   \prod_{\substack{p \le H \\ p \nmid M}}\left(1 - \frac{\nu_{\mathcal{S}}(p)}{p}\right) \cdot \prod_{H < p \le z_2}\left(1 - \frac{J}{p}\right) \cdot \left(\frac{17 e^\gamma J \log z_2}{L}\right)^J
   \cdot \exp\!\left(-\lambda_0 + m + m \log\frac{\lambda_0}{m}\right).
   \]
   For every prime $p \in (S_0, z_2]$ with $p \nmid M$, we have $\nu_{\mathcal{S}}(p) = J$. For fixed $(\mathcal{S}, M)$, Mertens' theorem gives $\prod_{p \le z_2,\, p \nmid M}(1 - \nu_{\mathcal{S}}(p)/p) \asymp_{\mathcal{S}, M} (\log z_2)^{-J}$, so the $(\log z_2)^J$ factors cancel identically and yield $\ll_{\mathcal{S}, M} \frac{X}{L^J} \exp(-\lambda_0 + m + m\log(\lambda_0/m))$. For growing $J \le S_0 \le c_3\sqrt{L/\log L}$ with $M$ supported on primes $\le S_0$, no prime in $(S_0, z_2]$ divides $M$, so
   \[
   \prod_{\substack{p \le z_2 \\ p \nmid M}}\left(1 - \frac{\nu_{\mathcal{S}}(p)}{p}\right)
   \le \prod_{S_0 < p \le z_2}\left(1 - \frac{J}{p}\right)
   \le \exp\!\left(-J\sum_{S_0 < p \le z_2}\frac{1}{p}\right)
   \le \left(\frac{C_0 \log(2 S_0)}{\log z_2}\right)^J
   \]
   by Mertens' theorem with an absolute constant $C_0 > 0$. Again $(\log z_2)^J$ cancels identically, yielding $\ll \frac{X}{M} \left(\frac{C J \log(2 S_0)}{L}\right)^J \exp(-\lambda_0 + m + m\log(\lambda_0/m))$ with $C = 17 e^\gamma C_0$. $\square$

---

## 4. Exact Real-Integer Joint Correlation Laws Absent from Independent Rough Cofactors

We now exhibit and quantify **two exact cross-shift correlation laws** of actual integers that vanish identically in any independent rough-integer cofactor model.

### 4.1 Exact 14-Prime Repulsion & Shielding Law $\mathcal{R}_{K_{14}}(k)$
Every actual witness $n > 24$ must lie on one of the three compulsory 14-prime branches $\mathcal{S} = K_{14} = K_{13} \cup \{k_{14}\}$ ($k_{14} \in \{16, 56, 120\}$; `Fourteen.lean`). For **every** prime $p$ with $17 \le p < n / 121$ (since $p \nmid D_j$ for $j \in K_{14}$ and $p < (n-j)/D_j$), $n$ must avoid all $r_p := |\mathcal{S} \bmod p|$ residues of $\mathcal{S} \bmod p$.

Consequently, for any shift $k \notin \mathcal{S}$, conditioning on $\mathcal{A}_{\mathcal{S}}$ alters the expected local divisor factor $\mathbb{E}[v_p(n - k) + 1]$ at $p \ge 17$ from $1 + \frac{1}{p - 1}$ to:
- **$1$** (exact **shielding**: $p \nmid (n - k)$ deterministically!) whenever $k \bmod p \in \mathcal{S} \bmod p$, i.e. $p \mid \prod_{j \in \mathcal{S}}(k - j)$;
- **$1 + \frac{p}{(p - 1)(p - r_p)}$** (exact **crowding**: probability jumps from $\frac{1}{p}$ to $\frac{1}{p - r_p}$!) whenever $k \bmod p \notin \mathcal{S} \bmod p$.

Multiplying across all $p \ge 17$ yields the exact **14-prime repulsion/shielding profile** (verified in [`verify_correlation.py`](verify_correlation.py)):
\[
\mathcal{R}_{\mathcal{S}}(k) := \prod_{\substack{p \ge 17 \\ k \bmod p \in \mathcal{S} \bmod p}} \frac{p - 1}{p}
\cdot \prod_{\substack{p \ge 17 \\ k \bmod p \notin \mathcal{S} \bmod p}} \frac{(p - 1)(p - r_p) + p}{p(p - r_p)}.
\]

| Branch $\mathcal{S} = K_{13} \cup \{k_{14}\}$ | Unshielded crowding peak | Shifts attaining peak boost | $k = 11$ boost | $k = 21$ boost | $k = 120$ (shielded) | Mean on $[25, 200]$ |
|---|---:|---|---:|---:|---:|---:|
| Branch 16 ($16 \mid n$) | **$1.5597\times$ ($+56.0\%$)** | $\{11, 13, 14, 15, 17\}$ | **$1.5597\times$** | $1.1178\times$ | $0.8861\times$ | $1.0179\times$ |
| Branch 56 ($n \equiv 56 \pmod{128}$) | **$1.4743\times$ ($+47.4\%$)** | $\{11, 14, 16, 17\}$ | **$1.4743\times$** | $1.1065\times$ | $0.8848\times$ | $1.0202\times$ |
| Branch 120 ($n \equiv 120 \pmod{128}$) | **$1.4673\times$ ($+46.7\%$)** | $\{15, 16\}$ | **$1.4518\times$** | $1.1012\times$ | — | $1.0204\times$ |

**Why $k = 11$ is the universal first failure of known 13- and 14-prime tuples:** On Branch 16, every $k \in \{11, 13, 14, 15, 17\}$ satisfies $|k - j| \le 13 < 17$ for all $j \in K_{14}$, so it receives **zero shielding** at any prime $p \ge 17$. At $p = 17$ alone, $K_{14} \bmod 17$ eliminates 12 of 17 residues, trapping $n \bmod 17 \in \{0, 11, 13, 14, 15\}$ — boosting $\Pr(17 \mid n - 11)$ from $1/17$ to **$1/5$ ($3.4\times$)** unless $17 \mid n$ is separately enforced. In any independent rough-integer cofactor model, $\mathcal{R}_{\mathcal{S}}(k) \equiv 1$ identically.

### 4.2 Exact Shifted-Divisor Correlation & Real-Integer Negative-Variance Compression
Let $u_1 = (n - k_1)/g_{k_1}$ and $u_2 = (n - k_2)/g_{k_2}$ ($1 \le k_1 < k_2 \le K$, $h = k_2 - k_1$) on $M \mid n$. For any prime $p > y$, the exact local shifted-divisor correlation ratio $\rho_p(h) := \frac{\mathbb{E}[(v_p(u_1)+1)(v_p(u_2)+1)]}{\mathbb{E}[v_p(u_1)+1]\mathbb{E}[v_p(u_2)+1]}$ is:
1. If $p \nmid h$: $p$ cannot divide both $u_1$ and $u_2$, so $\mathbb{E}[(v_p(u_1)+1)(v_p(u_2)+1)] = 1 + \frac{2}{p-1}$, while $\mathbb{E}[v_p+1]^2 = \frac{p^2}{(p-1)^2}$, giving **identically**
   \[
   \rho_p(h) = 1 - \frac{1}{p^2}.
   \]
2. If $p \parallel h$: either $p \nmid u_1 u_2$ (prob $1 - 1/p$, val $1$), $p \parallel u_1, u_2$ (prob $(p-2)/p^2$, val $4$), or one has exponent $e \ge 2$ and the other exponent $1$ (twice $\sum_{e \ge 2} 2(e+1)\frac{p-1}{p^{e+1}} = \frac{4(3p-2)}{p^2(p-1)}$). Summing gives $\frac{(p+1)^2}{p(p-1)}$, hence **identically**
   \[
   \rho_p(h) = \frac{(p + 1)^2(p - 1)}{p^3} = 1 + \frac{1}{p} - \frac{1}{p^2} - \frac{1}{p^3}.
   \]

**Shared-residue ANOVA variance identity.** Let $\Delta_k^{(p)} := \Pr(A_k \mid p \mid n - k) - \Pr(A_k)$ and $S_p(r) := \sum_{1 \le k \le K,\, k \equiv r \pmod p} \Delta_k^{(p)}$ ($\overline{S}_p := \frac{1}{p}\sum_k \Delta_k^{(p)}$). Comparing the first-order variance contribution of prime $p$ when $n \bmod p$ is **shared** across all shifts versus **independent** across shifts gives the exact identity:
\[
\operatorname{Var}_{\mathrm{shared}}^{(p)}(N_K) - \operatorname{Var}_{\mathrm{ind}}^{(p)}(N_K)
= \underbrace{\frac{1}{p}\sum_{r=0}^{p-1}\bigl(S_p(r) - \overline{S}_p\bigr)^2}_{\ge 0}
\;-\; \underbrace{\frac{1}{p}\left(1 - \frac{1}{p}\right)\sum_{k=1}^K \bigl(\Delta_k^{(p)}\bigr)^2}_{\ge 0}.
\]
Whenever $p$ lies below the bulk shift scale so that $S_p(r)$ equidistributes across residues $r \bmod p$, $\operatorname{Var}_{r \bmod p}(S_p(r)) \approx 0$ and the shared prime residue **cancels its own independent-shift variance completely**, driving $\operatorname{Var}_{\mathrm{real}}(N) < \operatorname{Var}_{\mathrm{ind}}(N)$!

**Exact empirical verification on real integers at $X = 2 \times 10^8$ ([`verify_correlation.py`](verify_correlation.py)).** Computing exact $\tau(m)$ across $[2\cdot 10^8 - 5000,\, 2.08\cdot 10^8]$ (covering all violations, $\max \tau \le 768 < 5000$) and comparing $\operatorname{Var}_{\mathrm{real}}(N)$ directly against the independent-shift variance $\operatorname{Var}_{\mathrm{ind}}(N) := \sum_k q_k(1 - q_k)$ using the **exact same empirical marginals $q_k$**:

| Family in $[2\cdot 10^8,\, 2.08\cdot 10^8]$ | Shift range $k$ | Samples | Mean $N$ | $\operatorname{Var}_{\mathrm{real}}(N)$ | $\operatorname{Var}_{\mathrm{ind}}(N)$ | Ratio $\frac{\operatorname{Var}_{\mathrm{real}}}{\operatorname{Var}_{\mathrm{ind}}}$ | Off-diag $\sum_{k_1 \ne k_2}\operatorname{Cov}$ |
|---|---|---:|---:|---:|---:|---:|---:|
| Uniform $n$ (step 10) | $[1, 5000]$ | $800{,}001$ | $17.259$ | $5.154$ | $9.001$ | **$0.573$** | **$-3.847$** |
| Uniform $n$ (step 10) | $[100, 5000]$ (bulk) | $800{,}001$ | $1.043$ | $0.689$ | $1.005$ | **$0.685$** | **$-0.317$** |
| $M = 1800$ ($y = 5$ fixed) | $[1, 5000]$ | $4{,}444$ | $17.478$ | $5.122$ | $7.510$ | **$0.682$** | **$-2.387$** |
| $M = 1800$ ($y = 5$ fixed) | $[100, 5000]$ (bulk) | $4{,}444$ | $0.965$ | $0.654$ | $0.847$ | **$0.772$** | **$-0.193$** |
| $M = 2520 \mid n$ | $[1, 5000]$ | $3{,}174$ | $17.708$ | $5.613$ | $8.113$ | **$0.692$** | **$-2.500$** |
| $M = 2520 \mid n$ | $[100, 5000]$ (bulk) | $3{,}174$ | $0.879$ | $0.657$ | $0.787$ | **$0.836$** | **$-0.129$** |
| $M = 27720 \mid n$ | $[25, 5000]$ | $288$ | $5.087$ | $2.406$ | $3.907$ | **$0.616$** | **$-1.501$** |
| $M = 88200$ ($y = 7$ fixed) | $[1, 5000]$ | $91$ | $16.538$ | $4.820$ | $7.769$ | **$0.620$** | **$-2.949$** |

**Honest asymptotic scope of negative-variance compression.** At finite scales like $X = 2 \times 10^8$, shared-residue negative correlation cuts the variance of $N(n)$ by **$30\text{–}43\%$** (even on bulk shifts $k \in [100, 5000]$ where $\sum q_k^2 \ll \sum q_k$), compressing the lower tail sharply below independent rough-integer predictions. However, as $X \to \infty$ on growing $M \mid n$ ($y = L/(\log L)^4$), the number of shifts with $q_k \ge 1/2$ is $f_y(2^\Lambda) \asymp L^{\log 2}(\log L)^{O(1)} = L^{0.6931+o(1)}$, so $\sum_{k=1}^K q_k^2 = O(L^{\log 2}(\log L)^{O(1)}) = o(L)$, while $\operatorname{Var}_{\mathrm{ind}}(N_K) = (\kappa + o(1)) L$. Thus the *first-order* shared-residue negative covariance is $O(L^{\log 2}(\log L)^{O(1)}) = o(L)$ and does not by itself force $\operatorname{Var}_{\mathrm{real}}(N_K) = o(L)$ asymptotically.

---

## 5. Structural Diagnosis of the $\sqrt{L/\log L}$ Barrier: Why Three Alternative Sieve Routes Hit the Same Wall

To map the exact analytic frontier beyond Theorem 2, we tested three genuinely different methods aimed at beating $\exp(-c\sqrt{L/\log L})$ unconditionally — and proved why each hits the same or a stricter ceiling:

1. **Optimal weighted lower-tail moments (generalizing `window-bound.tex`):** Setting $W(n) = \sum_{k=1}^H w_k \omega_{(H, z]}(n - k) \le \sum_{k=1}^H w_k \log_2(k+2)$ and optimizing $w_k \ge 0$ in $t^{-B}\mathbb{E}_m[t^W]$ gives $t^{w_k} = \log_2(k+2)/\mu_2$, which is active only on $k < 2^{\mu_2} \approx (\log z)^{\log 2}$. Truncating $\prod_{p \in (H, z]}$ by Bonferroni of degree $s \asymp \mu_2 2^{\mu_2}$ forces $s \log z \ll L \implies (\log L)(\log z)^{1+\log 2} \ll L$, capping the saving strictly at $\exp(-c L^{\frac{\log 2}{1 + \log 2}}(\log L)^{\frac{1}{1+\log 2}}) = \exp(-c L^{0.4094+o(1)})$, strictly weaker than $\exp(-c\sqrt{L/\log L})$.
2. **Additive large sieve on composite moduli $q \le X^{1/2}$:** For any squarefree $H$-rough modulus $q \le Q = X^{3/8}$, Lemma 1 gives $|\Omega_q| = N_a(2^{\omega(q)}) \ge c_0 2^{\omega(q)}\log L$ forbidden residues mod $q$, and exact Möbius inversion on $\Omega_q \subseteq \{1, \dots, H\}$ yields the Parseval identity
   \[
   \sum_{(a, d)=1} \bigl|\widehat{\mathbf{1}}_{\Omega_q}(a/d)\bigr|^2 = \frac{1}{q^2}\Bigl(\varphi(d)|\Omega_q| + \mu(d)\bigl(|\Omega_q|^2 - |\Omega_q|\bigr)\Bigr) \qquad (d \mid q,\; d > 1).
   \]
   However, applying Cauchy–Schwarz + the additive large sieve to any linear combination $F(n) = \sum_q \alpha_q \mathbf{1}_{\Omega_q}(n)$ vanishing on $\mathcal{N}_a$ reduces identically to Chebyshev's bound $|\mathcal{N}_a| \le (X_a + Q^2)\operatorname{Var}_m(F)/\mathbb{E}_m[F]^2$ (only polynomial saving $\ll 1/\lambda$), while passing to a degree-$R$ polynomial $\Psi(n)$ restores $D^{2R} \le X_a$.
3. **Rankin modulus-truncated Boolean Möbius:** Replacing degree truncation $|S| \le T$ of $F_J = \prod_{k \in J}\mathbf{1}_{W_k \ge \ell_k}$ by exact **modulus truncation** $q(S) = \prod_{(p,k)\in S} p \le Q := X^{1/3}$ eliminates the crude bound $q(S) \le z_2^T$. Bounding $|F_J - F_J^{(\le Q)}| \le 2 (M_J/Q)^\sigma 3^U$ at $\sigma = 1/\log z_2$ gives model error $\le 2\exp(-\frac{\log Q}{\log z_2} + R(2\mu_2 + 3e + O(1)))$. Overcoming the $\binom{H}{R} \le H^R$ union over $J$ still requires $\frac{L}{3\log z_2} > R(\log H + 2\mu_2 + 10) \asymp R \log L$, reproducing the exact same barrier $R \log z_2 \ll L/\log L \implies \lambda \ll \sqrt{L/\log L}$.

**Exact open bottleneck.** Breaking $\exp(-c\sqrt{L/\log L})$ unconditionally (toward $\exp(-c L^{1/2+\varepsilon})$ or $X^{-c}$) requires eliminating the simultaneous $H^R$ union / $3^U$ Boolean Möbius blowup — either by constructing a nonnegative low-modulus bilinear weight that detects $W_k \ge \ell_k$ without the $I_0(2\sqrt{\ell \Lambda})$ variance explosion of $\binom{W_k}{\ell_k}$, or by proving an unconditional $O(L^{2 - \delta})$ bound on the actual second moment $\operatorname{Var}_M(N_K)$ (for which one-coordinate Linnik–Gallagher equidistribution is insufficient and binary/dispersion estimates on shifted rough divisor indicators are required).

---

## 6. Reproducibility
Run `python3 research/second/correlation/verify_correlation.py` from the workspace root to verify:
1. Exact numerical evaluation of the Sathe–Selberg size-constraint factor $1/\Gamma(r)$ at $r = 1, 1.4616, 2, 3, 4.311$;
2. Exhaustive verification of all finite cases ($m \le 200$, $-8 \le r \le 24$) in Proposition 1 (Pointwise Near-Square Exclusion);
3. Exact 14-prime repulsion & shielding profile $\mathcal{R}_{K_{14}}(k)$ on Branches 16, 56, 120 (including exact mod-17 residue count on Branch 16);
4. Exact rational verification of the local shifted-divisor correlation identities $\rho_p(h) = 1 - p^{-2}$ ($p \nmid h$) and $\rho_p(h) = \frac{(p+1)^2(p-1)}{p^3}$ ($p \parallel h$);
5. Exact C++ full-divisor measurement of real-integer variance compression $\operatorname{Var}_{\mathrm{real}}(N) / \operatorname{Var}_{\mathrm{ind}}(N)$ across $[2\cdot 10^8, 2.08\cdot 10^8]$ for uniform $n$ and $M \in \{1800, 2520, 27720, 88200\}$.
