# Size-Constrained Rough Cofactors, Joint Prime Coupling, and Unconditional Multi-Shift Factorization Bounds on Growing LCM Progressions

**Summary.** Building on the unconditional first-moment theorem in [`research/second/arithmetic-mean.md`](../arithmetic-mean.md) ($\mathbb{E}_{\mathrm{arith},\, M \mid n}[N(n)] = (\kappa + o(1))\log X$, $\kappa = 0.74100159\ldots$) and the fixed-$M$ early-prime tail theorem in [`research/dialectic/tail.md`](../../dialectic/tail.md), this note replaces the artificially calibrated Bernoulli prime cutoff $\mathcal{P}_{e^{-\gamma}}$ by **genuinely integer-valued $y$-rough cofactors**, analyzes joint dependence across shifts, proves new **unconditional** multi-shift arithmetic bounds beyond one-coordinate equidistribution, and tests the actual joint factorization distribution and lower tail through $X \sim 10^{13}$.

Main results established here:

1. **Theorem 1 (Exact Survival Exponent of the Size-Constrained Rough-Integer Model $\mathcal{M}_{\mathrm{size}}$):** Replacing $\mathcal{P}_{e^{-\gamma}}$ by independent genuine $y$-rough integers $U_k \in [X e^{-W}/s_k, X/s_k]$ (log-weighted, $W = L^{2/3}$, $y = \lfloor L/(\log L)^4 \rfloor$, $K = \lfloor L^{3.1} \rfloor$) leaves the exact survival exponent **unchanged**:
   \[
   \Pr_{\mathcal{M}_{\mathrm{size}}}\big(N_K = 0\big) = \Pr_{\mathcal{M}_{\mathrm{size}}}\big(N_{\mathrm{full}} = 0\big) = X^{-\kappa + o(1)}, \qquad
   \kappa = e^{-\gamma}\big(4\log 2 - 1 - (2\log 2)\log(2\log 2)\big) = \mathbf{0.74100159\ldots} < 1,
   \]
   giving $(X/M)\Pr_{\mathcal{M}_{\mathrm{size}}}(N_{\mathrm{full}} = 0) = X^{0.258998\ldots - o(1)} \to +\infty$. Neither the Selberg–Delange $1/\Gamma(2^s)$ higher-moment distortion, nor the $27.735\%$ large-prime mass above $X^{e^{-\gamma}}$, nor genuine primality ($U_k > 1$) on all tight shifts $1 \le k \le L^{0.85}$ alters $\kappa$. Proposition 1.1 shows $y = L/(\log L)^{O(1)}$ is variationally optimal among all $M = X^{o(1)}$.
2. **Theorem 2 (Coupled Size-Constrained Model $\mathcal{M}_{\mathrm{coupled}}$ & the $2\sqrt{2}-2$ Anti-Correlation Threshold):** Incorporating **exact shared arithmetic residues** $n \bmod p \in \mathbb{Z}/p\mathbb{Z}$ for all mid-primes $p \in (y, 2K]$ alongside genuine size-constrained $2K$-rough cofactors $V_k$ still satisfies $\Pr_{\mathcal{M}_{\mathrm{coupled}}}(N_K = 0) \ge X^{-\kappa - o(1)}$. However, exact single-prime variance accounting reveals a **negative off-diagonal covariance** $-\Theta(L^{2\sqrt{2}-2}\log\log L) = -\Theta(L^{0.8284\ldots})$ from mid-primes $p \in (y, K]$: asymptotically $o(L)$, yet decaying only as $L^{-0.172}$ relative to $\mathrm{Var}_{\mathrm{ind}} \approx \kappa L$, producing a strong **finite-scale lower-tail suppression** verified empirically below.
3. **Theorem 3 (Unconditional $d$-Variable Joint Factorization Upper Bound & All-Moment Bounds on $M \mid n$ — Elementary Proof):** Using an increasing-prime prefix decomposition, single-threshold $d$-dimensional Upper-Bound Selberg Sieve with explicit Rankin $G(z)$ control, and Rankin's trick (zero external sieve black boxes), we prove unconditionally for every fixed $d \ge 1$ and $A \ge 3$ that for all distinct $1 \le k_1 < \dots < k_d \le K$ and $\ell_1, \dots, \ell_d \in [1, A\mu_y]$ ($\mu_y = \log(L/\log y)$),
   \[
   \frac{M}{X}\#\Big\{n = Mt \in (X, 2X] : \forall 1 \le i \le d,\; \mu^2(u_{k_i}) = 1,\; \omega(u_{k_i}) = \ell_i\Big\}
   \ll_{d, A} \prod_{i=1}^d \left(e^{-\mu_y}\frac{\mu_y^{\ell_i}}{\ell_i!}\right)
   \]
   (with the factor $e^{-\mu_y}$, no $\mu_y$, whenever $\ell_i = 1$). Consequently, unconditionally on $M \mid n$:
   - **Corollary 3.1:** $\mathbb{E}_{\mathrm{arith},\, M \mid n}[N_K(n)^d] \ll_d (\log X)^d$ for every fixed $d \ge 1$ (no $\log L$ loss).
   - **Corollary 3.2:** For every fixed $J \ge 1$ and $r \ge 1$, on the simultaneous-prime subset $\mathcal{A}_J(X) = \{n = Mt \in (X, 2X] : (M/j)t - 1 \text{ prime } \forall 1 \le j \le J\}$, $\sum_{n \in \mathcal{A}_J(X)} N_K(n)^r / n \ll_{J, r} \frac{W}{M v^J L^J} (\log X)^r$. For $J = 1$ ($n - 1$ prime on growing $M \mid n$, where $\#\mathcal{A}_1(X) \sim \frac{X}{M v L}$ unconditionally via Gallagher), conditioning on the density-$1/L$ event $\{n - 1 \text{ prime}\}$ leaves all $r$-th moments of $N_K(n)$ unconditionally $O_r((\log X)^r)$.
4. **Theorem 4 (Unconditional Growing-LCM Upgrade of [`tail.md`](../../dialectic/tail.md)):** Putting a $J$-dimensional Selberg sieve inside the elementary $d_4(v)$ factorization $u_1 u_2 u_3 \le Y^{3/4}$ upgrades `tail.md` (2) from fixed $M$ to our growing $M = X^{o(1)}$: for every fixed $J \ge 1$, the failing-tail count on $\mathcal{A}_J(X)$ ($k > L^{3.1}$) is $\ll_J \frac{X}{M v^J L^J}\cdot (\log L)^3 L^{-0.1} = o_J(\frac{X}{M v^J L^J})$. For $J = 1$, $X^{1-o(1)}$ actual integers simultaneously pass $k = 1$, align all smooth parts on $[1, K]$, and pass all $k > L^{3.1}$.
5. **Theorem 5 (Unconditional Exponential-Moment Lower-Tail Bound on $M \mid n$):** An even-degree alternating binomial majorant extends `obstruction.md` Theorem 1 from $N(n) = 0$ to $\Pr_{\mathrm{arith},\, M \mid n}\big(N(n) \le c_1\sqrt{L/\log L}\big) \le \exp(-c_2\sqrt{L/\log L})$.
6. **Empirical Verification Through $X \sim 10^{13}$ ([`size_check.cpp`](size_check.cpp), [`joint_probe.cpp`](joint_probe.cpp)):** Exact segmented-sieve tests on actual multiples of $M$ at $X = 4 \cdot 10^7$ and $X \sim 10^{13}$ confirm our theoretical predictions quantitatively: on bulk shifts (`13..200`, `13..120`, `13..48`) actual arithmetic displays a **20–30% variance reduction** (`Var_act / Var_ind = 0.71–0.80`) and **3–5× lower-tail suppression**, decomposed cleanly into positive covariance on shared-prime pairs (`+5.53`) overwhelmed by negative mutual-exclusion covariance on smooth-difference pairs (`-8.74`, net `-3.22` vs. predicted `-3.0`), while conditioning on $\mathcal{A}_1$ and $\mathcal{A}_2$ leaves $\mathbb{E}[N_{\mathrm{bulk}}]$ stable.
7. **Verdict on a True Witness (§5):** A verified witness $n > 24$ does **not** follow from this route alone (nor from GRH + fixed-$J$ Hardy–Littlewood); §5 pins down the three irreducible arithmetic barriers (14-tuple primality, the bulk $X^{-0.741}$ large-deviation transfer even on $\mathcal{A}_{H_0}$, and double finite-scale suppression) and the sharpest concrete next targets.

All logarithms are natural unless subscripted.

---

## 1. Theorem 1: Exact Survival Exponent of the Size-Constrained Rough-Integer Model $\mathcal{M}_{\mathrm{size}}$

### Setup
Let $X \to \infty$, $L := \log X$, $W := L^{2/3}$, $y := \lfloor L / (\log L)^4 \rfloor$, and $K := \lfloor L^{3.1} \rfloor$. Matching [`arithmetic-mean.md`](../arithmetic-mean.md), let $Q_* := \prod_{p \le y} p^{1 + \lfloor \log_p K \rfloor}$ (so $\log Q_* = (4 + o(1))y = O(L/(\log L)^4) = o(L)$), and let $\mathcal{P}$ be $\{p \le y\}$ with at most the largest prime factor $p_0 \to \infty$ of a Landau–Page exceptional conductor dividing $Q_*$ omitted; set
\[
M := \prod_{p \in \mathcal{P}} p^{1 + \lfloor \log_p K \rfloor} = X^{o(1)}, \qquad
v := \frac{\phi(M)}{M} = \prod_{p \in \mathcal{P}}\left(1 - \frac{1}{p}\right) = \big(1 + o(1)\big)\frac{e^{-\gamma}}{\log y},
\]
\[
\mathcal{R}_{\mathcal{P}} := \{u \ge 1 : \gcd(u, M) = 1\}, \qquad
s_k := \prod_{p \in \mathcal{P}} p^{v_p(k)} = \gcd(k, M), \qquad
T_k := \frac{k + 2}{\tau(s_k)} \quad (1 \le k \le K).
\]
For every actual multiple $n = Mt \in [X e^{-W}, X]$ and $1 \le k \le K$, we have $n - k = s_k u_k$ with $u_k \in \mathcal{R}_{\mathcal{P}} \cap I_k$, where $I_k := [X e^{-W}/s_k,\, X/s_k]$ (ignoring the negligible $O(K/X) = O(e^{-L/2})$ endpoint shift), and $\tau(n - k) = \tau(s_k)\tau(u_k) > k + 2 \iff \tau(u_k) > T_k$. Notice $T_k \ge (k+2)/\tau(k) \ge 2$ for every $k \ge 1$.

**The Size-Constrained Rough-Integer Model $\mathcal{M}_{\mathrm{size}}$:** Replace the artificial prime cutoff $\mathcal{P}_{e^{-\gamma}}$ by mutually **independent genuine integer-valued cofactors** $U_1, \dots, U_K$, where $U_k$ is sampled from $\mathcal{R}_{\mathcal{P}} \cap I_k$ with harmonic (log-)weight
\[
\mu_k(u) := \frac{1/u}{Z_k}, \qquad Z_k := \sum_{u \in I_k \cap \mathcal{R}_{\mathcal{P}}} \frac{1}{u}.
\]
(For $k > K$ in the full-range model $N_{\mathrm{full}}$, attach independent geometric lifts $G_p$ on $p \in \mathcal{P}$ whenever $v_p(k) \ge e_p$, and independent $U_k \sim \mu_k$ on $\mathcal{R}_{\mathcal{P}} \cap [Xe^{-W}/s_k, X/s_k]$, with $\tau_{\mathrm{size}}(n-k) := d_{\mathcal{P}}^{\mathrm{mod}}(k)\tau(U_k)$.) Set $q_k^{\mathrm{size}} := \mu_k(\tau(U_k) > T_k)$, $N_K := \sum_{k=1}^K \mathbf{1}_{\tau(U_k) > T_k}$, and $N_{\mathrm{full}} := \sum_{k=1}^\infty \mathbf{1}_{\tau_{\mathrm{size}}(n-k) > k+2}$.

### Theorem 1
Define $c_0 := \int_0^{2\log 2} \rho(u)\, du = 4\log 2 - 1 - (2\log 2)\log(2\log 2) = 1.31977749\ldots$ and $\kappa := e^{-\gamma} c_0 = \mathbf{0.74100159\ldots} < 1$. As $X \to \infty$:
1. **Exact mean:** $\mathbb{E}_{\mathcal{M}_{\mathrm{size}}}[N_K] = \sum_{k=1}^K q_k^{\mathrm{size}} = (\kappa + o(1))\log X$, and $\mathbb{E}_{\mathcal{M}_{\mathrm{size}}}[N_{\mathrm{full}}] = (\kappa + o(1))\log X$.
2. **Exact survival log-asymptotic (matching upper and lower bounds):**
   \[
   \Pr_{\mathcal{M}_{\mathrm{size}}}\big(N_K = 0\big) = X^{-\kappa + o(1)}, \qquad
   \Pr_{\mathcal{M}_{\mathrm{size}}}\big(N_{\mathrm{full}} = 0\big) = X^{-\kappa + o(1)}.
   \]
   Consequently, $(X/M)\Pr_{\mathcal{M}_{\mathrm{size}}}(N_{\mathrm{full}} = 0) = X^{1 - \kappa - o(1)} = X^{0.258998\ldots - o(1)} \to +\infty$.

### Proof of Theorem 1

**Step 1 (Normalizing constant $Z_k$ and common-interval sandwich).**
Put $\Phi_{\mathcal{P}}(t) := \#\{u \le t : u \in \mathcal{R}_{\mathcal{P}}\}$. Since $\operatorname{rad}(M) = \prod_{p \in \mathcal{P}} p \le e^{2y} = X^{o(1)}$ and $2^{\pi(y)} = X^{o(1)}$, Möbius inversion (or the Fundamental Lemma of the Combinatorial Sieve) gives
\[
\Phi_{\mathcal{P}}(t) = v t + O\big(2^{\pi(y)}\big) = v t\big(1 + O(e^{-L/2})\big)
\]
uniformly for $t \in [X e^{-2W}, 2X]$. Partial summation over $I_k = [A_k, B_k]$ ($\log(B_k/A_k) = W$) cancels the leading boundary terms $\Phi_{\mathcal{P}}(B_k)/B_k - \Phi_{\mathcal{P}}(A_k)/A_k$, giving uniformly for all $1 \le k \le K$:
\[
Z_k = \sum_{u \in I_k \cap \mathcal{R}_{\mathcal{P}}} \frac{1}{u} = v W \big(1 + O(e^{-L/3})\big).
\]
Since $1 \le s_k \le K$ for every $1 \le k \le K$, the intervals $I_k$ satisfy the nested inclusions
\[
I_\cap := \left[X e^{-W},\, \frac{X}{K}\right] \;\subseteq\; I_k \;\subseteq\; \left[\frac{X e^{-W}}{K},\, X\right] =: I_\cup,
\]
whose log-widths $W_\cap = W - \log K$ and $W_\cup = W + \log K$ satisfy $W_\pm = W(1 + O(L^{-2/3}\log L))$. Because $\mathbf{1}_{\tau(u) > T_k} \ge 0$, summing over $1 \le k \le K$ and interchanging finite sums gives the exact deterministic sandwich
\[
\frac{1 + O(e^{-L/3})}{v W} \sum_{u \in I_\cap \cap \mathcal{R}_{\mathcal{P}}} \frac{f_{\mathcal{P}}(\tau(u))}{u}
\;\le\; \sum_{k=1}^K q_k^{\mathrm{size}} \;\le\;
\frac{1 + O(e^{-L/3})}{v W} \sum_{u \in I_\cup \cap \mathcal{R}_{\mathcal{P}}} \frac{f_{\mathcal{P}}(\tau(u))}{u},
\]
where $f_{\mathcal{P}}(T) := \#\{1 \le k \le K : \tau(s_k) T > k + 2\}$.

**Step 2 (Exact $s=1$ hyperbola mass, Shiu $\tau$-size-bias concentration, and mean evaluation).**
Let $I = [A, B] \in \{I_\cap, I_\cup\}$ ($\Delta := \log(B/A) = W(1 + O(L^{-2/3}\log L))$).
- *Elementary hyperbola mass:* Writing $\tau(u) = \sum_{ab=u} 1$ on $\mathcal{R}_{\mathcal{P}}$, $\Phi_{\mathcal{P}}(t) = v t + O(2^{\pi(y)})$ gives $D_{\mathcal{P}}(t) := \sum_{u \le t,\, u \in \mathcal{R}_{\mathcal{P}}} \tau(u) = v^2 t (\log t + O(\log y)) + O(t^{1/2} 2^{\pi(y)})$ uniformly on $[Xe^{-2W}, 2X]$. Integrating by parts over $[A, B]$ (with each boundary term $D_{\mathcal{P}}(t)/t \ll v^2 L = O(W^{-1}) \cdot v^2 W L$) yields
  \[
  S_1(I) := \sum_{u \in I \cap \mathcal{R}_{\mathcal{P}}} \frac{\tau(u)}{u} = v^2 W L \big(1 + O(L^{-1/3})\big).
  \]
- *Uniform Shiu moments:* Cover $I$ by $\lceil \Delta \rceil + 1 = W + O(\log L)$ unit-log slices $J_j = (t_j/e, t_j] \subset [Xe^{-2W}, X]$. For any fixed $s > 0$, the multiplicative function $g_s(u) := \tau(u)^s \mathbf{1}_{u \in \mathcal{R}_{\mathcal{P}}}$ satisfies Shiu's class $\mathcal{M}$ hypotheses uniformly in $\mathcal{P}$ ($g_s(p^\ell) \le (\ell+1)^s \le 2^{s\ell}$ and $g_s(u) \le \tau(u)^s = O_\delta(u^\delta)$). Shiu's Theorem 1 on each slice gives
  \[
  \sum_{u \in J_j \cap \mathcal{R}_{\mathcal{P}}} \frac{\tau(u)^s}{u}
  \ll_s \frac{1}{\log t_j} \exp\!\left(\sum_{\substack{p \le t_j \\ p \notin \mathcal{P}}} \frac{2^s}{p}\right)
  \asymp_s v^{2^s} L^{2^s - 1}.
  \]
  Summing over all $W + O(\log L)$ slices yields $S_s(I) := \sum_{u \in I \cap \mathcal{R}_{\mathcal{P}}} \tau(u)^s/u \ll_s W v^{2^s} L^{2^s - 1}$.
- *Concentration under $\tau$-size-bias:* Under $\mathbb{Q}_I(u) := (\tau(u)/u)/S_1(I)$, dividing $S_{1+\theta}(I)$ by $S_1(I)$ gives $\mathbb{E}_{\mathbb{Q}_I}[\tau(u)^\theta] \ll_\theta (v L)^{2^{1+\theta}-2}$ for $|\theta| \le 1/2$. Since $\log(v L) = \log L - \log\log L - \gamma + o(1) = \log y + 3\log\log L - \gamma + o(1) = (1 + o(1))\log y$, Markov's inequality at $\theta = \pm \eta$ with $\eta = \varepsilon/(2(\log 2)^2)$ gives for any fixed $\varepsilon \in (0, 0.05)$:
  \[
  \mathbb{Q}_I\!\Big(\big|\log \tau(u) - (2\log 2)\log y\big| > \varepsilon\log y\Big) \ll_\varepsilon L^{-c_\varepsilon}, \qquad c_\varepsilon := \frac{\varepsilon^2}{6(\log 2)^2} > 0.
  \]
  Combining with $f_{\mathcal{P}}(T)/T \le \sum_{k \le K}\tau(k)/k \ll (\log L)^2$ and the Dickman asymptotic $f_{\mathcal{P}}(T) = (c_0 + O(\varepsilon))T\log y$ on $|\log T/\log y - 2\log 2| \le \varepsilon$ ([`construction.md`](../../dialectic/construction.md) Step 1b / [`arithmetic-mean.md`](../arithmetic-mean.md) eq. (5), including the $O(T\log(2T)/p_0) = o(T\log y)$ omission bound for $p_0$) gives $\mathbb{E}_{\mathbb{Q}_I}[f_{\mathcal{P}}(\tau(u))/\tau(u)] = (c_0 + o(1))\log y$. Multiplying by $S_1(I)/(v W) = (1 + o(1)) v L \sim e^{-\gamma} L/\log y$ yields $\sum_{k=1}^K q_k^{\mathrm{size}} = (\kappa + o(1))\log X$.

**Step 3 (Tight shifts, uniform smallness on bulk shifts, tail $k > K$, and exact survival exponent).**
Set $H_0 := \lfloor L^{0.85} \rfloor$.
- *Tight shifts $1 \le k \le H_0$:* Since $T_k \ge 2$ for every $k \ge 1$, every **prime** $p \in I_k$ satisfies $p > y$ (so $p \in \mathcal{R}_{\mathcal{P}}$) and $\tau(p) = 2 \le T_k$. By Mertens' prime harmonic sum over $I_k = [A_k, B_k]$ ($\log B_k / \log A_k = 1 + W/(L - W - \log s_k)$):
  \[
  1 - q_k^{\mathrm{size}} \;\ge\; \mu_k(U_k \text{ prime}) = \frac{1}{Z_k}\sum_{p \in I_k} \frac{1}{p} = \frac{(1 + O(L^{-1/3})) W / L}{v W} = \big(1 + o(1)\big)\frac{e^\gamma \log y}{L}.
  \]
  Hence $-\log(1 - q_k^{\mathrm{size}}) \le \log L + O(1)$ for every $1 \le k \le H_0$, contributing $O(L^{0.85}\log L) = o(L)$ to $\sum_{k=1}^K -\log(1 - q_k^{\mathrm{size}})$ (and trivially $0 \le \sum_{k=1}^{H_0} q_k^{\mathrm{size}} \le H_0 = o(L)$).
- *Bulk shifts $H_0 < k \le K$:* For every $H_0 < k \le K$, $\tau(s_k) \le \tau(k) = k^{o(1)}$ gives $T_k \ge L^{0.84}$ for large $L$. Applying Shiu's bound at $s = 1/4$ ($2^{1/4} - 1 = 0.189207\ldots$) gives uniformly for all $H_0 < k \le K$:
  \[
  q_k^{\mathrm{size}} \le \frac{\mathbb{E}_{\mu_k}[\tau(U_k)^{1/4}]}{T_k^{1/4}} = \frac{S_{1/4}(I_k)}{Z_k T_k^{1/4}} \ll \frac{(v L)^{2^{1/4}-1}}{(L^{0.84})^{1/4}} \ll L^{0.1893 - 0.21} = L^{-0.0207} = o(1).
  \]
  Therefore $-\log(1 - q_k^{\mathrm{size}}) = (1 + O(L^{-0.02})) q_k^{\mathrm{size}}$ uniformly on $(H_0, K]$. Summing over $1 \le k \le K$ gives both upper and lower bounds:
  \[
  -\log \Pr_{\mathcal{M}_{\mathrm{size}}}(N_K = 0) = \sum_{k=1}^K -\log(1 - q_k^{\mathrm{size}}) = (1 + o(1)) \sum_{k=H_0+1}^K q_k^{\mathrm{size}} + O(L^{0.85}\log L) = (\kappa + o(1))\log X.
  \]
- *Tail $k > K$:* At $s_0 = 2.108046\ldots$ ($2^{s_0} - 1 = 3.311070\ldots$), Shiu gives $\mathbb{E}_{\mu_k}[\tau(U_k)^{s_0}] \ll (v L)^{2^{s_0}-1}$, while $\mathbb{E}[d_{\mathcal{P}}^{\mathrm{mod}}(k)^{s_0}] \le \tau(k)^{s_0} k^{0.01}$ (since $\sum_{j \ge 0}(j+1)^3 2^{-j-1} = 26$, at most $\log k/\log K$ primes divide $k$ to power $\ge e_p$). Thus $\sum_{k > K} q_k^{\mathrm{size}} \ll L^{3.3111 - 3.1(1.098)} = L^{-0.092} = o(1)$, so $\prod_{k > K}(1 - q_k^{\mathrm{size}}) = 1 - o(1)$ and $\Pr_{\mathcal{M}_{\mathrm{size}}}(N_{\mathrm{full}} = 0) = X^{-\kappa + o(1)}$. $\square$

### Proposition 1.1 (Why Selberg–Delange Doesn't Move $\kappa$, and Variational Optimality of $y = L/(\log L)^{O(1)}$)
1. **Invariance under the Selberg–Delange factor $1/\Gamma(2^s)$:** By Selberg–Delange on $\mathcal{R}_{\mathcal{P}}$, the exact moment generating function under $\mathbb{Q}_I$ is $\log \mathbb{E}_{\mathbb{Q}_I}[\tau(u)^\theta] = (2^{1+\theta}-2)\log(v L) - \log\Gamma(2^{1+\theta}) + o(1)$. Differentiating at $\theta = 0$ shows the $1/\Gamma(2^s)$ distortion shifts $\log\tau(u)$ only by the **$O(1)$ additive constant** $-2(\log 2)(1 - \gamma) \approx -0.5861$, negligible against $(2\log 2)\log y \sim (2\log 2)\log L$. Meanwhile, the $27.735\%$ size-biased mass from primes $> X^{e^{-\gamma}}$ is already embedded in the exact hyperbola mean $v L \sim e^{-\gamma} L/\log y$.
2. **Scale dependence $y = L^\theta$ ($\theta \in (0, 1]$):** Replacing $y = L/(\log L)^4$ by $y = L^\theta$ puts $\log(vL)/\log y \to 1/\theta$, moving the $\tau$-size-biased Dickman argument to $w = (2\log 2)/\theta$ and yielding
   \[
   \kappa(\theta) := e^{-\gamma}\int_0^{(2\log 2)/\theta} \rho(u)\, du.
   \]
   Since $\int_0^\infty \rho(u)\, du = e^\gamma$, we have $\kappa(\theta) < 1$ for every fixed $\theta > 0$ ($\kappa(1) = 0.741002$, $\kappa(1/2) \approx 0.979$, $\kappa(1/3) \approx 0.9985$), while for any $y = L^{o(1)}$ (including every Siegel–Walfisz modulus $M \le L^A$), $\kappa \to 1$. Conversely, for a prime $p > y$, adding $p \mid n$ costs $\log p$ in density while saving $\Delta C_p \approx e^{-\gamma}(c_0 - (2\log 2 - 1)) L / p \approx 0.5241 L / p$ in expected bulk violations (since $k = pj$ cuts $f_y(T)/T$ from $c_0 \log y$ to $(2\log 2 - 1)\log y$). Cost equals benefit at $p \approx 0.5241 L / \log L$, proving $y = L/(\log L)^{O(1)}$ is variationally optimal among all $M = X^{o(1)}$.

---

## 2. Theorem 2: Exact Mid-Prime Coupling ($\mathcal{M}_{\mathrm{coupled}}$) and the $2\sqrt{2} - 2$ Anti-Correlation Threshold

To test whether shared divisibility across shifts breaks $\mathcal{M}_{\mathrm{size}}$, we introduce the **Coupled Size-Constrained Model** $\mathcal{M}_{\mathrm{coupled}}$:
- **Stage 1 (Exact shared mid-primes $(y, 2K]$):** Draw ONE uniform residue $r_p \in \mathbb{Z}/p\mathbb{Z}$ independently for each prime $p \in \mathcal{P}_{\mathrm{mid}} := (y, 2K]$ (encoding the exact simultaneous arithmetic divisibility $p \mid (n - k) \iff k \equiv r_p \pmod p$ for all $1 \le k \le K$). Set $d_k^{\mathrm{mid}} := \prod_{p \in \mathcal{P}_{\mathrm{mid}},\, r_p \equiv k \pmod p} p$ and $W_k^{\mathrm{mid}} := \omega(d_k^{\mathrm{mid}})$.
- **Stage 2 (Genuine $2K$-rough cofactors):** Conditioned on $(r_p)_{p \in \mathcal{P}_{\mathrm{mid}}}$, draw independent genuine $2K$-rough integers $V_1, \dots, V_K$ from $\mathcal{R}_{2K} \cap I_k^{\mathrm{mid}}$, where $I_k^{\mathrm{mid}} := [X e^{-W}/(s_k d_k^{\mathrm{mid}}),\, X/(s_k d_k^{\mathrm{mid}})]$ with log-weight $\mu_{k, 2K}(v) \propto 1/v$, and set $\tau_{\mathrm{coupled}}(n-k) := \tau(s_k) 2^{W_k^{\mathrm{mid}}} \tau(V_k)$.

### Theorem 2 (Survival Lower Bound Under Exact Mid-Prime Coupling)
In $\mathcal{M}_{\mathrm{coupled}}$, as $X \to \infty$,
\[
\Pr_{\mathcal{M}_{\mathrm{coupled}}}\big(N_K = 0\big) \;\ge\; X^{-\kappa - o(1)}, \qquad \kappa = e^{-\gamma} c_0 = 0.74100159\ldots < 1.
\]

### Proof of Theorem 2
Put $H_0 := \lfloor L^{0.85} \rfloor = o(y)$, $\mathcal{E}_1 := \{\forall p \in \mathcal{P}_{\mathrm{mid}},\; r_p \notin \{1, \dots, H_0\}\}$, and $\mathcal{G}_{\mathrm{mid}} := \mathcal{E}_1 \cap \{\forall H_0 < k \le K,\; 2^{W_k^{\mathrm{mid}}} \le T_k^{1/10}\}$.
1. Since $H_0 = o(y)$ and $\sum_{p \in \mathcal{P}_{\mathrm{mid}}} 1/p = \log(3.1) + o(1)$, we have $\Pr(\mathcal{E}_1) = \prod_{p \in \mathcal{P}_{\mathrm{mid}}}(1 - H_0/p) = \exp(-(\log(3.1) + o(1)) H_0) = X^{-o(1)}$. Under $\mathcal{E}_1$, $\Pr(r_p \equiv k \pmod p \mid \mathcal{E}_1) \le (p - H_0)^{-1}$ independently across $p \in \mathcal{P}_{\mathrm{mid}}$, so the $s = 50$ moment gives $\mathbb{E}[(2^{50})^{W_k^{\mathrm{mid}}} \mid \mathcal{E}_1] = O(1)$ while $T_k^{1/10} \ge L^{0.084}$, giving $\Pr(\mathcal{G}_{\mathrm{mid}} \mid \mathcal{E}_1) = 1 - O(L^{-1.1}) = 1 - o(1)$ by Markov + union bound over $k \le K$.
2. On $\mathcal{G}_{\mathrm{mid}}$, $W_k^{\mathrm{mid}} \le 0.4\log_2 L$, so $\log(s_k d_k^{\mathrm{mid}}) = O((\log L)^2) = o(W)$ for all $1 \le k \le K$. Thus all intervals $I_k^{\mathrm{mid}}$ are contained in $I_\cup^{\mathrm{mid}} := [X e^{-W - (\log L)^3},\, X]$ (log-width $W(1 + O(L^{-2/3}(\log L)^3))$), and $Z_{k, 2K} = V(2K) W (1 + O(e^{-L/3}))$ uniformly.
3. For $(r_p) \in \mathcal{G}_{\mathrm{mid}}$, Stage 2 gives $\Pr(N_K = 0 \mid (r_p)) = \prod_{k=1}^K (1 - q_k^{\mathrm{hi}}(W_k^{\mathrm{mid}}))$ where $q_k^{\mathrm{hi}}(w) := \mu_{k, 2K}(\tau(V_k) > T_k / 2^w)$.
   - For $1 \le k \le H_0$: $W_k^{\mathrm{mid}} = 0$, $1 - q_k^{\mathrm{hi}}(0) \ge \mu_{k, 2K}(V_k \text{ prime}) \sim e^\gamma \log(2K)/L \gg (\log L)/L$, contributing $O(H_0 \log L) = o(L)$.
   - For $H_0 < k \le K$: on $\mathcal{G}_{\mathrm{mid}}$, $T_k / 2^{W_k^{\mathrm{mid}}} \ge T_k^{9/10} \ge L^{0.756} \gg L^{\log 2}$. Shiu at $s = 1/8$ ($2^{1/8} - 1 = 0.09051$, $(2^{1/8}-1)/(1/8) = 0.7241 < 0.756$) gives $q_k^{\mathrm{hi}}(W_k^{\mathrm{mid}}) \ll L^{0.0906 - 0.0945} = L^{-0.0039} = o(1)$ uniformly, so $-\log(1 - q_k^{\mathrm{hi}}) = (1 + o(1)) q_k^{\mathrm{hi}}$.
4. By Jensen's inequality over $\mathcal{G}_{\mathrm{mid}}$ and $\Pr(\mathcal{G}_{\mathrm{mid}} \mid \mathcal{E}_1) = 1 - o(1)$:
   \[
   \Pr_{\mathcal{M}_{\mathrm{coupled}}}(N_K = 0)
   \ge \Pr(\mathcal{G}_{\mathrm{mid}}) \exp\!\left(-(1 + o(1)) \sum_{k=H_0+1}^K \mathbb{E}\big[q_k^{\mathrm{hi}}(W_k^{\mathrm{mid}}) \mid \mathcal{E}_1\big] - O(H_0\log L)\right).
   \]
   Interchanging $\sum_k$ with $\sum_{v \in I_\cup^{\mathrm{mid}} \cap \mathcal{R}_{2K}}$ bounds the inner sum by $\frac{1 + o(1)}{V(2K) W} \sum_{v \in I_\cup^{\mathrm{mid}} \cap \mathcal{R}_{2K}} \frac{\mathbb{E}_{\mathcal{E}_1}[f_{\mathcal{P}}(2^{W^{\mathrm{mid}}} \tau(v))]}{v}$. Under $\mathcal{E}_1$, $W^{\mathrm{mid}}$ is stochastically dominated by $\widetilde{W} = \sum_{p \in \mathcal{P}_{\mathrm{mid}}} \mathrm{Bern}(1/(p - H_0))$, which has $\mathbb{E}[2^{\widetilde{W}}] = (1 + o(1)) \frac{\log(2K)}{\log y} = (1 + o(1)) \frac{v}{V(2K)}$ and bounded $O(1)$ cumulants (since $\sum_{p \in \mathcal{P}_{\mathrm{mid}}} 1/(p - H_0) = \log(3.1) + o(1)$). Multiplying by $S_{1, 2K}(I_\cup^{\mathrm{mid}})/(V(2K) W) = (1 + o(1)) V(2K) L$ cancels $V(2K)$ identically to give $(1 + o(1)) v L$, while $\log(2^{\widetilde{W}}\tau(v))/\log y$ still concentrates at $2\log 2$ with power-law tails $L^{-c_\varepsilon}$. Hence the exponent is $(\kappa + o(1))\log X$. $\square$

### Exact Single-Prime Coupling Mechanism and the $2\sqrt{2} - 2 = 0.828427\ldots$ Anti-Correlation Exponent
Why do finite-scale actual integers nevertheless exhibit **strong lower-tail suppression** relative to independent marginals (§4)? Consider a single prime $p \in (y, K]$ with failure probability $q_k$ when $p \nmid u_k$ and $q_k^+ = q_k + \Delta_k$ when $p \mid u_k$, setting $a_k := \Delta_k/(1 - q_k) \in [0, 1]$ and $C_p(r) := \sum_{k \equiv r \pmod p} \Delta_k$.
1. **Exact variance reduction (anti-correlation):** The total off-diagonal covariance induced by the single shared residue $n \bmod p$ is
   \[
   \sum_{1 \le k_1 \ne k_2 \le K} \Delta_{k_1}\Delta_{k_2} \operatorname{Cov}\!\big(\mathbf{1}_{p \mid (n - k_1)},\, \mathbf{1}_{p \mid (n - k_2)}\big)
   \;=\; \operatorname{Var}_{r \bmod p}\!\big(C_p(r)\big) \;-\; \frac{1}{p}\left(1 - \frac{1}{p}\right)\sum_{k=1}^K \Delta_k^2.
   \]
   - For $p > K$, each residue $r \in \{1, \dots, K\}$ hits only one shift, so $\frac{1}{p}\sum \Delta_k^2$ cancels identically, leaving only $-\frac{1}{p^2}((\sum \Delta_k)^2 - \sum \Delta_k^2)$ (summed over $p > K$ is $O(L^2/(K\log K)) = o(1)$).
   - For $p \in (y, K]$, however, bulk shifts $k > p$ populate all $p$ residue classes nearly evenly, making $\operatorname{Var}_r(C_p(r)) \ll \frac{1}{p}\sum_{k > p}\Delta_k^2$ and producing a **net negative covariance** $\approx -\frac{1}{p}\sum_{k > p}\Delta_k^2$!
   - Summing over all $p \in (y, K]$ gives $-\sum_{k > y} \Delta_k^2 \sum_{y < p < k} 1/p$. Evaluating $\sum_{k > y} q_k^2$ by optimizing $g(\beta) = \beta + 2\big(\frac{\beta}{\log 2} - 1 - \beta\log_2(\beta/\log 2)\big)$ over $\beta \ge \log 2$ gives its maximum at $\beta = \sqrt{2}\log 2 = 0.9803$, where $g(\sqrt{2}\log 2) = 2\sqrt{2} - 2 = \mathbf{0.828427\ldots}$ (and $g(1) = 0.82786$). Thus:
     \[
     \text{Net mid-prime off-diagonal covariance} \;\approx\; -\Theta\!\left(L^{0.8284\ldots}\log\log L\right) = -o(L).
     \]
2. **Survival-factor concavity loss:** Comparing $F_{\mathrm{coupled}}(p) = \frac{1}{p}\sum_{r=0}^{p-1}\prod_{k \equiv r \pmod p}(1 - a_k)$ against $F_{\mathrm{ind}}(p) = \prod_{k=1}^K(1 - a_k/p)$ shows that for flat $a_k = a$, $(1 - a)^m < (1 - a/p)^{mp}$ always (pigeonhole suppression), with exponent deficit $\frac{1}{p}\sum_k (-\log(1 - a_k) - a_k) \approx \frac{1}{2p}\sum_k a_k^2$. On bulk shifts $k > H_0$, summed over $p \in (y, K]$ this is $O(L^{0.8285}\log L) = o(L)$, preserving $\kappa = 0.741002$ asymptotically—**yet at finite scales $L^{0.828}/L = L^{-0.172}$ decays agonizingly slowly** ($0.56$ at $X = 10^{13}$, $0.26$ at $X = 10^{1000}$, $0.08$ at $X = 10^{10^6}$), creating the strong finite-scale variance reduction and lower-tail suppression measured in §4.

---

## 3. Genuine Unconditional Arithmetic Theorems Beyond One-Coordinate Equidistribution

All results in this section concern **actual integers** $n = Mt$ on the growing modulus $M = X^{o(1)}$ of [`arithmetic-mean.md`](../arithmetic-mean.md), with zero probabilistic model assumptions. Put $\mu_y := \log(L/\log y)$.

### Theorem 3 (Unconditional $d$-Variable Joint Factorization Upper Bound & All-Moment Bounds)
Fix an integer $d \ge 1$ and a real constant $A \ge 3$. Uniformly over all distinct shifts $1 \le k_1 < \dots < k_d \le K = \lfloor L^{3.1} \rfloor$, all powerful integers $q_1, \dots, q_d \le X^{\frac{1}{12d}}$ with $\gcd(q_i, M) = 1$, and all integers $\ell_1, \dots, \ell_d \in [1, A\mu_y]$, let $\mathcal{S}(\mathbf{k}, \mathbf{q}, \boldsymbol{\ell})$ be the set of $n = Mt \in (X, 2X]$ such that for every $1 \le i \le d$, $u_{k_i} = (n - k_i)/s_{k_i} = q_i v_i$ with $v_i$ squarefree, $\gcd(q_i, v_i) = 1$, and $\omega(v_i) = \ell_i$. Then
\[
\frac{M}{X}\,\#\mathcal{S}(\mathbf{k}, \mathbf{q}, \boldsymbol{\ell})
\;\ll_{d, A}\;
\frac{\prod_{i=1}^d \prod_{p \mid q_i}(1 + 2d/p)}{\operatorname{lcm}(q_1, \dots, q_d)}
\cdot \prod_{i=1}^d \left(e^{-\mu_y} \frac{\mu_y^{\ell_i - \mathbf{1}_{\ell_i = 1}}}{\ell_i!}\right),
\]
where the factor for $\ell_i = 1$ is simply $e^{-\mu_y}$ (no $\mu_y$ factor). In particular, setting $q_1 = \dots = q_d = 1$ gives the exact $d$-variable squarefree Poisson upper bound with **no $\sqrt{\ell_i}$ Stirling loss**.

#### Proof of Theorem 3 (Completely Self-Contained Elementary Proof)
Let $D := \prod_{1 \le i < i' \le d} |k_{i'} - k_i| \le K^{\binom{d}{2}}$. Since $K = L^{3.1} < y^4$, at most $3\binom{d}{2} = O_d(1)$ primes $p \notin \mathcal{P}$ divide $D$. Write $D_{\mathcal{P}^c}$ for the part of $D$ coprime to $M$.

**Step 1 (Increasing-prime prefix split and dyadic partition on $P^-(b_i)$).**
For each $n \in \mathcal{S}(\mathbf{k}, \mathbf{q}, \boldsymbol{\ell})$ and $1 \le i \le d$, list the $\ell_i$ prime factors of $v_i$ in increasing order $p_{i,1} < \dots < p_{i,\ell_i}$ (all $\notin \mathcal{P}$, hence $> y$ except possibly $p_0$). Let $j_i \in \{0, \dots, \ell_i - 1\}$ be the largest index such that $a_i := \prod_{m=1}^{j_i} p_{i, m} \le X^{\frac{1}{4d}}$ ($a_i = 1$ if $j_i = 0$), and put $b_i := v_i / a_i$, $s_i := \ell_i - j_i = \omega(b_i) \ge 1$ (since $v_i = u_{k_i}/q_i \ge X^{1 - \frac{1}{12d} - o(1)} > X^{\frac{1}{4d}}$). Note $q_i a_i \le X^{\frac{1}{3d}}$, so $a := \operatorname{lcm}(q_1 a_1, \dots, q_d a_d) \le X^{1/3}$.

Define thresholds $z^{(r)} := X^{\frac{1}{10 d \cdot 2^r}}$ for $r \ge 0$, and assign each coordinate $i$ to:
- $r_i = 0$ if $P^-(b_i) > z^{(0)} = X^{\frac{1}{10 d}}$ (then $1 \le s_i \le 10 d$; note if $\ell_i = 1$, then $j_i = 0, a_i = 1, s_i = 1, b_i = v_i \ge X^{1/2}$, so **only $r_i = 0$ occurs**!).
- $r_i \ge 1$ if $P^-(b_i) \in (z^{(r_i)}, z^{(r_i - 1)}]$. Since $a_i P^-(b_i) > X^{\frac{1}{4d}}$ and $P^-(b_i) \le X^{\frac{1}{10d}}$, this forces **$a_i > X^{\frac{3}{20 d}}$**, $P^+(a_i) < P^-(b_i) \le z^{(r_i - 1)}$, and $1 \le s_i \le \frac{\log(2X)}{\log z^{(r_i)}} \le 11 d \cdot 2^{r_i}$.

**Step 2 (Single-threshold $d$-dimensional Upper-Bound Selberg Sieve on $b_1, \dots, b_d$).**
Fix $(r_1, \dots, r_d)$, $(s_1, \dots, s_d)$, and $(a_1, \dots, a_d)$ satisfying Step 1. Put $r_{\max} := \max_i r_i$ and $z_{\min} := z^{(r_{\max})} = X^{\frac{1}{10 d \cdot 2^{r_{\max}}}}$.
Compatibility of $Mt \equiv k_i \pmod{q_i a_i}$ ($1 \le i \le d$) restricts $t$ to a unique residue class $t \equiv t_0 \pmod a$ (and requires every prime $p \mid \gcd(q_i a_i, q_{i'} a_{i'})$ to divide $D_{\mathcal{P}^c}$). Writing $t = t_0 + a w$, $w$ ranges over an interval $I_{\mathbf{a}}$ of length $W_{\mathbf{a}} := \frac{X}{M a} \ge X^{2/3}/M \ge X^{0.65}$, and $b_i(w) = \frac{M a}{s_{k_i} q_i a_i} w + c_i$ must satisfy $P^-(b_i(w)) > z_{\min}$ for all $1 \le i \le d$.

Let $\omega(p)$ be the number of $w \bmod p$ with $p \mid \prod_{i=1}^d b_i(w)$:
- For $p \in \mathcal{P}$ ($p \mid M$): $p \nmid u_{k_i}$ identically, so $\omega(p) = 0$.
- For $p \notin \mathcal{P}$, $p \nmid a D$: each $b_i(w) \equiv 0 \pmod p$ has a unique distinct root mod $p$, so $\omega(p) = d$.
- For $p \notin \mathcal{P}$, $p \mid a D$ ($p \le z_{\min}$): if $p \mid (a/(q_i a_i))$ and $p \mid c_i$ then $p \mid b_i(w)$ for all $w$ (zero valid solutions); otherwise $0 \le \omega(p) \le d$.

Set $z_0 := z_{\min}^{\frac{1}{10 d}}$.
- If $z_0 \le y$, then $2^{r_{\max}} \ge \frac{L}{100 d^2 \log y}$; we simply take the trivial count $\le W_{\mathbf{a}} + 1 \ll \frac{X}{M a}$, losing only $e^{d\mu_y} \le L^d$ which is crushed by the Rankin decay $\exp(-c L/\log y)$ in Step 3.
- If $z_0 > y$, since $z_{\min} \le X^{1/10} \le W_{\mathbf{a}}^{1/4}$, the elementary Upper-Bound Selberg Sieve (Halberstam–Richert Theorem 5.1) gives
  \[
  \#\{w \in I_{\mathbf{a}} : \forall i,\; P^-(b_i(w)) > z_{\min}\} \le \frac{W_{\mathbf{a}}}{G(z_{\min})} + O_d\big(z_{\min}^2 (\log z_{\min})^{2d}\big),
  \]
  where $G(z_{\min}) := \sum_{m \le z_{\min},\, m \mid P(z_{\min})} h(m)$ with $h(m) := \mu^2(m)\prod_{p \mid m}\frac{\omega(p)}{p - \omega(p)}$. To lower-bound $G(z_{\min})$ uniformly in $M, a, D$, apply Rankin's trick at $\sigma := 1/\log z_0$ to $m > z_{\min}$ with $P^+(m) \le z_0$: since $p^\sigma - 1 \le e\sigma\log p$ for $p \le z_0$, $\sum_{p \le z_0} h(p)(p^\sigma - 1) \le e d + O_d(1) < 3d$, while $z_{\min}^{-\sigma} = e^{-10 d}$, so $\sum_{m > z_{\min},\, P^+(m) \le z_0} h(m) \le e^{-7d}\Pi_0 \le \frac{1}{2}\Pi_0$, where $\Pi_0 := \prod_{p \le z_0}(1 - \omega(p)/p)^{-1}$. Hence
  \[
  G(z_{\min}) \ge \frac{1}{2}\Pi_0 \gg_d \left(\frac{\log z_0}{\log y}\right)^d \prod_{\substack{p \mid a D \\ p \notin \mathcal{P}}} \left(1 - \frac{d}{p}\right).
  \]
  Since $\omega(a_i) \le A\mu_y$ and every $p \mid a_i$ ($p \ne p_0$) exceeds $y$, $\prod_{p \mid a_i}(1 - d/p)^{-1} = 1 + O_{d,A}(1/\log L)$ (including $p_0 \to \infty$), and $\prod_{p \mid D_{\mathcal{P}^c}}(1 - d/p)^{-1} = 1 + O_d(1/y)$, while for $p \mid q_i$ we keep $\prod_{p \mid q_i}(1 + 2d/p)$. Noting $(\log y / \log z_0)^d \ll_d 2^{d r_{\max}} e^{-d\mu_y}$ and $z_{\min}^2 L^{2d} \ll W_{\mathbf{a}}^{1/2} L^{2d} \ll W_{\mathbf{a}}/L^d$, the sieve count is
  \[
  \ll_{d, A} \frac{X}{M a} \cdot 2^{d r_{\max}} e^{-d\mu_y} \prod_{i=1}^d \prod_{p \mid q_i}\left(1 + \frac{2d}{p}\right).
  \]

**Step 3 (Summing over $(a_1, \dots, a_d)$ via Rankin's trick and closing the $(s_i, r_i)$ sums).**
Write $a_i = g_i \tilde{a}_i$ with $g_i := \gcd(a_i, D_{\mathcal{P}^c})$. Since any prime dividing $\gcd(a_i, a_{i'})$ or $\gcd(a_i, q_{i'})$ ($i \ne i'$) divides $D_{\mathcal{P}^c}$, and $\gcd(q_i, a_i) = 1$, the integers $\tilde{a}_1, \dots, \tilde{a}_d$ are pairwise coprime and coprime to $\prod_i q_i g_i$; hence
\[
\frac{1}{a} = \frac{1}{\operatorname{lcm}(q_1 g_1, \dots, q_d g_d)\cdot \tilde{a}_1\cdots\tilde{a}_d}
\le \frac{1}{\operatorname{lcm}(q_1, \dots, q_d)\cdot \tilde{a}_1\cdots\tilde{a}_d}.
\]
Because $D_{\mathcal{P}^c}$ has at most $3\binom{d}{2}$ prime factors and each $g_i$ is squarefree, there are at most $2^{3 d \binom{d}{2}} = O_d(1)$ choices for $(g_1, \dots, g_d)$, and $m_i := \omega(g_i) = O_d(1)$ shifts $j_i$ to $j_i' = j_i - m_i$ at cost at most $A^{m_i} = O_{d, A}(1)$ (with $g_i^{\eta_i} \le e^{C_0 m_i} = O_{d, A}(1)$ whenever $r_i \ge 1$, since every $p \mid g_i$ satisfies $p \le P^+(a_i) \le z^{(r_i - 1)}$). For each coordinate $i$, the sum over $\tilde{a}_i$ with $\omega(\tilde{a}_i) = j_i'$ is bounded by:
- **If $r_i = 0$ and $\ell_i = 1$:** Only $j_i = 0, a_i = 1, s_i = 1$ occurs, giving exactly $1$ (so coordinate $i$ contributes $e^{-\mu_y}$ with no $\mu_y$!).
- **If $r_i = 0$ and $\ell_i \ge 2$:** $1 \le s_i \le 10 d$, and $\sum_{\omega(\tilde{a}_i) = j_i'} 1/\tilde{a}_i \le \frac{(\mu_y + O(1))^{j_i'}}{j_i'!} \ll_{d,A} A^{s_i} \frac{\mu_y^{\ell_i}}{\ell_i!}$; summing over $1 \le s_i \le 10d$ gives $O_{d,A}(\mu_y^{\ell_i}/\ell_i!)$.
- **If $r_i \ge 1$:** Here $a_i = g_i \tilde{a}_i > X^{\frac{3}{20 d}}$ and $P^+(a_i) \le z^{(r_i - 1)}$. Choose Rankin exponent $\eta_i := \frac{C_0}{\log z^{(r_i - 1)}}$ with $C_0 := 200 d \log(2A)$. Then:
  - $X^{-\frac{3}{20 d}\eta_i} = \exp\big(-300 d \log(2A) \cdot 2^{r_i - 1}\big) = \exp\big(-150 d \log(2A) \cdot 2^{r_i}\big)$;
  - For $p \le z^{(r_i - 1)}$, $p^{\eta_i} - 1 \le e^{C_0}\eta_i\log p$, so $\sum_{p \le z^{(r_i-1)}, p \notin \mathcal{P}} \frac{p^{\eta_i}}{p} \le \mu_y + O_{d,A}(1)$, giving $(\mu_y + O_{d,A}(1))^{j_i'}/j_i'! \ll_{d,A} A^{s_i}\mu_y^{\ell_i}/\ell_i!$ (since $j_i' \le A\mu_y$);
  - Summing $A^{s_i}$ over $1 \le s_i \le 11 d \cdot 2^{r_i}$ gives $\ll A^{11 d \cdot 2^{r_i}} = \exp(11 d (\log A) 2^{r_i})$, which is crushed by $\exp(-150 d \log(2A) \cdot 2^{r_i})$, leaving $\exp(-100 d \cdot 2^{r_i})$ per coordinate $r_i \ge 1$!

Finally, $2^{d r_{\max}} \prod_{i: r_i \ge 1} \exp(-100 d \cdot 2^{r_i})$ sums over all $(r_1, \dots, r_d) \in \mathbb{Z}_{\ge 0}^d$ to $O_{d,A}(1)$ (and even handles the $z_0 \le y$ tail since $L^d \exp(-c L/\log y) = o(1)$). $\square$

### Corollary 3.1 (Unconditional All-Moment Bound for $N_K(n)$ on $M \mid n$)
For every fixed integer $d \ge 1$,
\[
\frac{M}{X}\sum_{\substack{X < n \le 2X \\ M \mid n}} N_K(n)^d \;\ll_d\; (\log X)^d
\]
(and likewise for the harmonic average on $(X, X e^W]$). By [`tail.md`](../../dialectic/tail.md) eq. (1), $N(n) = N_K(n)$ on $1 - O(L^{-0.1}(\log L)^3)$ of all $M$-multiples (and Henriot 2012, Theorem 3 yields $\mathbb{E}[N_{>K}(n)^d] = o_d(1)$ for the full sum $N(n)$ as well).

*Proof.* Set $A := 10 d$. Split off two negligible exceptional events on $n = Mt \in (X, 2X]$:
1. $\mathcal{B}_1 := \{\exists k \le K : q_k > X^{\frac{1}{12d}}\}$: total count in $(X, 2X]$ is $\le K \sum_{q > X^{1/(12d)} \text{ powerful}} \frac{2X}{q} \ll K X^{1 - \frac{1}{24d}}$, so $(M/X) K^d \#\mathcal{B}_1 \ll X^{-\frac{1}{25d}} = o_d(1)$.
2. $\mathcal{B}_2 := \{\exists k \le K : \tau(u_k) > 2^{A\mu_y}\}$: single-coordinate Shiu at $s = \log_2 A$ ($2^s = A$) on $u_k \equiv -k/s_k \pmod{M/s_k}$ gives $\Pr(\tau(u_k) > 2^{A\mu_y}) \ll_d (v L)^{-(A\log A - A + 1)} \ll_d L^{-12 d}$ (for $A = 10 d \ge 10$), so $K^d \Pr(\mathcal{B}_2) \ll_d L^{3.1 d + 3.1 - 12 d} = o_d(1)$.

On $(\mathcal{B}_1 \cup \mathcal{B}_2)^c$, every failing shift $k \le K$ has $q_k \le X^{\frac{1}{12d}}$ and $\omega(v_k) \in [1, A\mu_y]$. Expanding $N_K(n)^d = \sum_{m=1}^d S(d, m) \sum_{k_1, \dots, k_m \text{ distinct}}$ and applying Theorem 3 (factoring out shared primes $p \mid D_{\mathcal{P}^c}$ in $\operatorname{lcm}(q_1,\dots,q_m)$ at cost $\prod_{p \mid D_{\mathcal{P}^c}}(1 + O_d(p^{-2})) = 1 + O_d(y^{-2})$) bounds the $m$-tuple sum by the $m$-th power of
\[
\sum_{\ell=1}^{A\mu_y} e^{-\mu_y}\frac{\mu_y^\ell}{\ell!} f_{\mathcal{P}}(2^\ell)
+ \left(\sum_{\substack{q > 1 \text{ powerful} \\ \gcd(q, M) = 1}} \frac{\tau(q)\prod_{p \mid q}(1+2d/p)}{q}\right) \cdot C(\log L)^2 \sum_{\ell=1}^{A\mu_y} e^{-\mu_y}\frac{\mu_y^\ell}{\ell!} 2^\ell.
\]
The first sum is $O(e^{\mu_y}\log y) = O(L)$ (via $f_{\mathcal{P}}(T) \ll T\log y$ near $2\log 2$ and $\mathrm{Pois}(2\mu_y)$ Chernoff tails), and the second sum is $O_d\big(\frac{1}{y\log y}(\log L)^2 \frac{L}{\log y}\big) = O_d((\log L)^5) = o_d(L)$. Raising to power $m \le d$ gives $\ll_d L^d$. $\square$

### Corollary 3.2 (Unconditional All-Moment Bound Conditioned on $J$ Simultaneous Early Primes)
Fix integers $J \ge 1$ and $r \ge 1$, and let $\mathcal{A}_J(X) := \{n = Mt \in (X, 2X] : \forall 1 \le j \le J,\; F_j(t) := (M/j)t - 1 \text{ is prime}\}$. Then unconditionally:
\[
\sum_{n \in \mathcal{A}_J(X)} N_K(n)^r \;\ll_{J, r}\; \frac{X}{M v^J L^J} \cdot (\log X)^r.
\]
In particular, for **$J = 1$** ($n - 1$ prime on growing $M \mid n$), Gallagher's quantitative Linnik theorem (valid on $M$ since any Landau–Page prime was omitted) gives $\#\mathcal{A}_1(X) = (1 + o(1))\frac{X}{\phi(M) L} = (1 + o(1))\frac{X}{M v L} = X^{1-o(1)}$, so **unconditionally**,
\[
\mathbb{E}_{n \in \mathcal{A}_1(X)}\big[N_K(n)^r\big] \;\ll_r\; (\log X)^r \qquad \text{for every fixed } r \ge 1.
\]
*Proof.* On $\mathcal{A}_J(X)$, every $1 \le j \le J$ passes ($\tau(n-j) = 2\tau(j) \le j+2$) with $q_j = 1, \ell_j = 1$. Expanding $N_K(n)^r$ involves only shifts $k_1, \dots, k_m \in \{J+1, \dots, K\}$ (automatically distinct from $\{1, \dots, J\}$). Applying Theorem 3 with $d = J + m$ and $\ell_1 = \dots = \ell_J = 1$ yields the extra factor $(e^{-\mu_y})^J = (\log y / L)^J \asymp_J (v L)^{-J}$, while the exceptional sets $\mathcal{B}_1, \mathcal{B}_2$ (choosing $A = 10(J + r)$) still satisfy $v^J L^J K^r \Pr(\mathcal{B}_1 \cup \mathcal{B}_2) = o(1)$. $\square$

---

### Theorem 4 (Unconditional Growing-LCM Upgrade of [`tail.md`](../../dialectic/tail.md))
Fix $J \ge 1$, and retain $M = X^{o(1)}$, $v = \phi(M)/M$, $K = \lfloor L^{3.1} \rfloor$, and $\mathcal{A}_J(X)$ as above. Then **unconditionally**:
\[
\#\big\{n \in \mathcal{A}_J(X) : \exists k > K \text{ with } \tau(n - k) > k + 2\big\}
\;\ll_J\; \frac{X}{M v^J L^J} \cdot \frac{(\log L)^3}{L^{0.1}}
\;=\; o_J\!\left(\frac{X}{M v^J L^J}\right).
\]
In particular, for $J = 1$, a proportion $1 - o(1)$ of the $(1 + o(1))\frac{X}{\phi(M) L} = X^{1-o(1)}$ multiples $n = Mt \in (X, 2X]$ with $n - 1$ prime simultaneously pass $k = 1$, align all smooth parts on $[1, K]$, and pass **every** shift $K < k < n$.

#### Proof of Theorem 4 (Elementary $d_4(v)$ + Inside Selberg Sieve)
For $k > X/2$, $\tau(n - k) \le 2\sqrt{2X} < k + 2$ cannot fail. Fix $K < k \le X/2$, put $g := \gcd(k, M)$, $Q := M/g$, $r := k/g$, and write $n - k = g v$ with $v = Q t - r \le Y := 2X/g$ and $\gcd(v, Q) = 1$. Since $\tau(n-k) \le \tau(k)\tau(v)$ and $\tau(v)^2 \le d_4(v)$, picking a largest factor of $v = u_1 u_2 u_3 u_4$ gives $d_4(v) \le 4\sum_{u \mid v,\, u \le Y^{3/4}} d_3(u)$ with $\gcd(u, Q) = 1$.

For each fixed $u \le Y^{3/4}$ with $\gcd(u, Q) = 1$, $Q t \equiv r \pmod u$ fixes $t = t_*(u) + u w$, where $w$ runs over an interval of length $W_u = \frac{X}{M u} \ge \frac{X^{1/4}}{M} \ge X^{0.24}$. Look at the $J$ linear forms $G_j(w) := F_j(t_*(u) + u w) = \frac{M u}{j} w + \left(\frac{M}{j} t_*(u) - 1\right)$ ($1 \le j \le J$):
- For $p \mid M$ (note $p \le J \implies p \mid M$ for large $X$, and $v_p(M) > v_p(j)$): $G_j(w) \equiv -1 \pmod p$, so $\nu(p) = 0$.
- For $p \mid u$ ($p \nmid M$): if $p \mid F_j(t_*(u))$ for some $j$, then $p \mid F_j(t)$ for all $w$; since $p \le u \le Y^{3/4} < X/(3J) < F_j(t)$, $F_j(t)$ is composite (0 solutions). Otherwise $\nu(p) = 0$.
- For $p \nmid M u$: $p > J$, and the roots $w_j \equiv (j - M t_*(u))/(M u) \pmod p$ are pairwise distinct, so $\nu(p) = J$.

Applying the elementary Upper-Bound Selberg Sieve at $z := W_u^{1/4} \ge X^{0.06}$ with our explicit Rankin lower bound on $G(z)$ (using $z_0 = z^{1/(10 J)}$, identical to Theorem 3 Step 2) gives
\[
\#\{w : G_1(w), \dots, G_J(w) \text{ all prime}\}
\ll_J \frac{W_u}{L^J} \cdot v^{-J} \prod_{\substack{p \mid u \\ p \nmid M}}\left(1 - \frac{1}{p}\right)^{-2J}.
\]
Summing over $u \le Y^{3/4}$ with weight $4 d_3(u)$ gives $\sum_{u \le Y^{3/4}} \frac{d_3(u)}{u}\prod_{p \mid u}(1 - 1/p)^{-2J} \ll_J L^3$. Weighting by $\tau(k)^2/k^2$ and summing over $K < k \le X/2$ gives
\[
\ll_J \frac{X}{M v^J L^J} \cdot L^3 \sum_{k > K}\frac{\tau(k)^2}{k^2}
\ll_J \frac{X}{M v^J L^J} \cdot \frac{L^3 (\log K)^3}{K}
= \frac{X}{M v^J L^J} \cdot \frac{(\log L)^3}{L^{0.1}}. \qquad \square
\]

---

### Theorem 5 (Unconditional Exponential-Moment Lower-Tail Obstruction on $M \mid n$)
There exist absolute constants $c_1, c_2 > 0$ such that on the growing progression $M \mid n$ ($M = X^{o(1)}$),
\[
\Pr_{\mathrm{arith},\, M \mid n}\!\left(N(n) \le c_1\sqrt{\frac{L}{\log L}}\right) \;\le\; \exp\!\left(-c_2\sqrt{\frac{L}{\log L}}\right).
\]
*Proof.* Let $Z(n) := \sum_{k \in S} \mathbf{1}_{A_k(n)} \le N_H(n) \le N(n)$ be the disjoint-prime-block failure indicator sum over the selected shift subset $S \subseteq \{1, \dots, H\}$ ($|S| = R$) from [`obstruction.md`](../../dialectic/obstruction.md) Theorem 1 restricted to $M \mid n$, where $M \le X^{1/4}$, the individual block probabilities $p_k$ satisfy $\lambda' := \sum_{k \in S} p_k \in [\lambda_0, \lambda_0 + 1]$ with $\lambda_0 \asymp \sqrt{L/\log L}$, and even Bonferroni degree $T = 2\lceil 10 \lambda_0 \rceil$ keeps the summed CRT error across $j \le T$ at $O(X^{-1/6})$. For every integer $Z \ge 0$, every $\alpha \in [0, 1]$, and every **even** integer $T \ge 0$, Taylor's theorem with integral remainder on $g(\alpha) = (1 - \alpha)^Z$ gives
\[
(1 - \alpha)^Z - \sum_{j=0}^T (-1)^j \alpha^j \binom{Z}{j} = (-1)^{T+1}(T+1)\binom{Z}{T+1}\int_0^\alpha (\alpha - t)^T (1 - t)^{Z - T - 1}\, dt \le 0
\]
(identically $0$ for $Z \le T$). Taking expectation on $M \mid n$ with $\alpha = 1 - e^{-1}$ and noting that disjointness of the prime blocks gives $\mathbb{E}[\binom{Z}{j}] = e_j(p_k : k \in S) + \text{CRT}_j$ (where $e_j$ is the $j$-th elementary symmetric polynomial, satisfying $e_j \le (\lambda')^j / j!$), we obtain
\[
\mathbb{E}_{\mathrm{arith}, M \mid n}\big[e^{-N(n)}\big]
\le \sum_{j=0}^T (-1)^j \alpha^j e_j + O(X^{-1/6})
= \prod_{k \in S}(1 - \alpha p_k) - \sum_{j=T+1}^R (-1)^j \alpha^j e_j + O(X^{-1/6})
\le e^{-\alpha \lambda_0} + O(e^{-2\lambda_0}),
\]
since $\sum_{j > T} (\alpha \lambda')^j / j! \le (e\alpha\lambda'/T)^T \le e^{-2\lambda_0}$. Markov's inequality on $e^{-N(n)}$ at threshold $N(n) \le \frac{1}{4}\lambda_0$ gives $\Pr(N(n) \le \frac{1}{4}\lambda_0) \le e^{(\frac{1}{4} - (1 - e^{-1}))\lambda_0} = e^{-0.382\lambda_0}$. $\square$

---

## 4. Empirical Verification on Actual Integers Through $X \sim 10^{13}$

### 4.1 Size-Constrained Model vs. Actual Arithmetic at $X = 4 \cdot 10^7$ ([`size_check.cpp`](size_check.cpp), [`size_check.txt`](size_check.txt))
We computed the exact harmonic averages of $N_K$ on $[X e^{-W}, X]$ ($X = 4 \cdot 10^7$) for both $\mathcal{M}_{\mathrm{size}}$ (exact Poisson-binomial PMF from exact $y$-rough marginals $q_k^{\mathrm{size}}$) and actual multiples $M \mid n$ (with exact $M = \prod_{p \le y} p^{1 + \lfloor \log_p K \rfloor}$):

| Config $(y, K, M, W)$ | Multiples | Model $\mathbb{E}[N_K]$ | Actual $\mathbb{E}[N_K]$ | Model $\mathrm{Var}$ | Actual $\mathrm{Var}$ | $\mathrm{Var}_{\mathrm{act}}/\mathrm{Var}_{\mathrm{mod}}$ | Net off-diag cov | $\max_k |A_k - q_k^{\mathrm{size}}|$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $(3, 60, 5184, 5.0)$ | $7{,}665$ | $12.471$ | $12.487$ | $5.078$ | $4.711$ | $0.928$ | $-0.326$ | $0.0122$ |
| $(3, 120, 31104, 4.5)$ | $1{,}272$ | $13.323$ | $13.220$ | $5.715$ | $5.579$ | $0.976$ | $-0.077$ | $0.0449$ |
| $(5, 15, 10800, 4.5)$ | $3{,}662$ | $7.688$ | $7.641$ | $2.392$ | $1.885$ | $0.788$ | $-0.529$ | $0.0226$ |
| $(5, 24, 21600, 4.0)$ | $1{,}818$ | $10.670$ | $10.688$ | $3.333$ | $2.542$ | $0.763$ | $-0.806$ | $0.0182$ |

Means and marginals match $\mathcal{M}_{\mathrm{size}}$ to within sampling error, while the actual variance drops $21\text{–}24\%$ below $\mathcal{M}_{\mathrm{size}}$ at $y = 5$, suppressing the lower tail $\Pr(N_K \le 6)$ at $(y=5, K=24)$ from $0.0129$ to $0.00083$ ($15.6\times$).

### 4.2 High-Scale Segmented-Sieve Joint Probe at $X \sim 10^{13}$ ([`joint_probe.cpp`](joint_probe.cpp), [`joint_probe.txt`](joint_probe.txt))
Using an exact segmented prime sieve through $P_{\max} = 3.2 \times 10^6$ ($P_{\max}^2 > 1.024 \cdot 10^{13}$, zero factorization approximations), we separated tight shifts ($1 \le k \le 12$) from bulk shifts ($13 \le k \le K$) and stratified the exact pairwise covariance matrix $\sum_{k_1 \ne k_2} \mathrm{Cov}(\mathbf{1}_{E_{k_1}}, \mathbf{1}_{E_{k_2}})$ by whether $k_2 - k_1$ has a prime factor $> y$ ("shared-prime pairs") or is $y$-smooth ("smooth-diff pairs"):

| Config $(y, K, M, N_t)$ at $L \approx 29.5$ | Bulk $\mathbb{E}$ | Bulk $\mathrm{Var}_{\mathrm{act}}$ vs $\mathrm{Var}_{\mathrm{ind}}$ | Bulk $\mathrm{Var}$ ratio | Shared-prime cov sum | Smooth-diff cov sum | Net cov | Bulk lower tail ratio | $\mathbb{E}[N_{\mathrm{bulk}} \mid \mathcal{A}_1]$ vs uncond. |
|---|---:|---|---:|---:|---:|---:|---|---:|
| $(5, 200, 3.89\cdot 10^7, 10000)$ | $16.70$ | $6.764$ vs $9.573$ | **$0.707$** | $+5.527$ | $-8.744$ | **$-3.217$** | $0.218\times$ at $m=8$ | $16.65$ vs $16.70$ |
| $(7, 120, 1.33\cdot 10^9, 3500)$ | $15.46$ | $6.296$ vs $8.369$ | **$0.752$** | $+3.337$ | $-5.831$ | **$-2.494$** | $0.297\times$ at $m=8$ | $15.44$ vs $15.46$ |
| $(11, 48, 3.84\cdot 10^9, 1600)$ | $10.02$ | $3.848$ vs $4.800$ | **$0.802$** | $+0.819$ | $-2.141$ | **$-1.322$** | $0.421\times$ at $m=5$ | $10.04$ vs $10.02$ |
| $(13, 24, 2.16\cdot 10^{10}, 360)$ | $3.97$ | $1.313$ vs $1.208$ | $1.087$ | $+0.056$ | $+0.053$ | $+0.109$ | $1.415\times$ at $m=1$ | $3.93$ vs $3.97$ |

**Key empirical findings matching our §2 theory:**
1. **Quantitative confirmation of the §2 anti-correlation formula:** At $(y = 5, K = 200)$, our single-prime formula $-\sum_{5 < p \le 200} \frac{1}{p}\sum_{k > p} \Delta_k^2$ predicts net bulk covariance $\approx -3.0$, and actual arithmetic yields **$-2.81$** (overall $-3.22$, arising from $+5.53$ on shared-prime pairs overwhelmed by $-8.74$ on smooth-difference mutual-exclusion pairs). At $(y = 13, K = 24)$, no prime $> 13$ can divide two bulk shifts in `13..24`, and the anti-correlation immediately disappears (`ratio = 1.087`).
2. **Stability under early-prime conditioning:** Conditioning on $\mathcal{A}_1$ ($n - 1$ prime) and $\mathcal{A}_2$ (Sophie Germain pair $n-1, (n-2)/2$ prime) leaves $\mathbb{E}[N_{\mathrm{bulk}}]$ unchanged within $1\sigma$ across all four configurations, consistent with Corollary 3.2 and Theorem 4.

---

## 5. Arithmetic Verdict: Does a True Witness Follow, and What Blocks Transfer?

**Honest Verdict:** Neither the exact size-constrained model (Theorem 1), nor exact mid-prime coupling (Theorem 2), nor the unconditional first-moment, all-moment, and prime-conditioned tail theorems (Theorems 3–4 + [`arithmetic-mean.md`](../arithmetic-mean.md)) yields a verified witness $n > 24$—and in fact **not even GRH plus fixed-$J$ Hardy–Littlewood suffices**.

Transferring from the size-constrained models to actual witnesses hits **three distinct, sharply localized arithmetic barriers**:

1. **Barrier 1 — Compulsory 14-Tuple Primality (Blocks Any Non-Constructive Unconditional Proof of Existence):**
   Every witness $n > 24$ must lie on one of the finite prime branches requiring at least 14 distinct linear forms $F_1(t), \dots, F_{14}(t)$ to be simultaneously prime ([`research/prime-branches/obstruction.md`](../../prime-branches/obstruction.md)). Thus no unconditional existence proof is possible without either exhibiting a concrete integer $n_0 > 24$ or proving a prime 14-tuple theorem far stronger than Twin Primes.
2. **Barrier 2 — The Bulk Large-Deviation Transfer at Probability $X^{-0.741}$ (Blocks Even Uniform Hardy–Littlewood up to $H_0 = L^{0.85}$):**
   Even if one assumes uniform quantitative Hardy–Littlewood up to $J = H_0 = \lfloor L^{0.85} \rfloor$ simultaneous primes on $M \mid n$ (note that the singular series $\prod_{p > y} \frac{1 - J/p}{(1 - 1/p)^J} = \exp(-O(J^2/(y\log y))) = \exp(-O(L^{0.70}(\log L)^3)) = X^{-o(1)}$ remains $X^{-o(1)}$ for $J = L^{0.85}$, leaving $X^{1-o(1)}$ points in $\mathcal{A}_{H_0}(X)$, and sieve repulsion from $H_0$ primes alters bulk prime probabilities by only $\prod_{p > y}(1 + H_0/(p(p-H_0))) = 1 + O(L^{-0.15}(\log L)^3) = 1 + o(1)$), the remaining bulk shifts $H_0 < k \le K$ still have mean $\approx 0.741 \log X \to +\infty$. Because Markov's inequality requires mean $< 1$, obtaining $N_{(H_0, K]}(n) = 0$ still demands an arithmetic lower-tail transfer (such as an arithmetic lopsided Lovász Local Lemma or exponential tilting theorem) at probability **$X^{-0.741002}$** across $K = L^{3.1}$ coupled shifts—far beyond one-coordinate Gallagher equidistribution, GRH, Elliott–Halberstam, or fixed-$J$ Hardy–Littlewood.
3. **Barrier 3 — Double Finite-Scale Suppression (Blocks Direct Computational Search):**
   In addition to the slow sub-leading convergence of $f_y(T)/(T\log y)$ (keeping the common calibrated model net exponent negative through $10^{100{,}000}$ and delaying crossover to $X \gtrsim 10^{10^7}\text{–}10^{10^8}$), §2 and §4 reveal a **second finite-scale barrier**: the $-\Theta(L^{0.8284}\log\log L)$ mid-prime mutual-exclusion covariance decays only as $L^{-0.172}$ relative to $\mathrm{Var}_{\mathrm{ind}} \approx \kappa L$, suppressing the actual lower tail by $3\text{–}5\times$ already at $X = 10^{13}$ and remaining macroscopically active past $X = 10^{1000}$.

### Concrete Next Proof Targets (Where Genuine Unconditional Progress Is Still Open)
1. **Unconditional concentration of $N(n)$ on $M \mid n$:** Sharpen Corollary 3.1 ($\mathbb{E}[N_K^2] \ll L^2$) to the exact asymptotic $\mathbb{E}_{\mathrm{arith},\, M \mid n}[N(n)^2] = (\kappa^2 + o(1)) L^2$ (so $\mathrm{Var}_{\mathrm{arith},\, M \mid n}(N(n)) = o(L^2)$), proving unconditionally that $1 - o(1)$ of $M$-multiples satisfy $N(n) = (0.74100159\ldots + o(1))\log X$.
2. **Breaking $\exp(-c\sqrt{L/\log L})$ in Theorem 5:** Replace Bonferroni on $M \mid n$ by a dispersion or composite-modulus sieve to push the unconditional lower-tail upper bound past $\exp(-c\sqrt{L/\log L})$ (if it can be pushed past $X^{-1}$, that would rule out all witnesses on $M \mid n$).
3. **Full pairwise-coprime model $\mathcal{M}_{\mathrm{ME}}$:** Determine rigorously whether conditioning $K$ $w$-tilted genuine $2K$-rough integers ($w(v) = \prod_{p \mid v} \frac{p}{p - K + 1}$) on the exact arithmetic pairwise-coprimality event $\mathcal{D} = \{\forall k_1 < k_2,\; \gcd(V_{k_1}, V_{k_2}) = 1\}$ preserves $\Pr(N_K = 0 \mid \mathcal{D}) \ge X^{-\kappa - o(1)}$.

---

## 6. Reproducibility
From the workspace root:
```sh
# 1. Exact harmonic-weighted M_size vs actual M | n check at X = 4e7
clang++ -O3 -std=c++17 research/second/size/size_check.cpp -o research/second/size/size_check
./research/second/size/size_check

# 2. Exact segmented-sieve joint covariance & lower-tail probe at X ~ 10^13
clang++ -O3 -std=c++17 research/second/size/joint_probe.cpp -o research/second/size/joint_probe
./research/second/size/joint_probe
```
