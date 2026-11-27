# Constructive Thesis for Erdős–Selfridge #647: Growing-LCM Alignment, Full-Window Prime-Model Phase Transition, Multi-Shift Optimization, and Reconciliation with `obstruction.md`

**Status.** Final constructive dialectic report. No witness $n > 24$ has been found. This document establishes:

1. **Theorem 1 (Growing-LCM Full-Window Survival Lower Bound in the Independent-Prime Model):** On $M \mid n$ with $y = \lfloor L/(\log L)^2 \rfloor$, $K = \lfloor L^{3.1} \rfloor$, and $M = \prod_{p \le y} p^{\lfloor \log_p K \rfloor + 1} = X^{o(1)}$, the independent-prime comparison model on $\mathcal{P}_\alpha = (y, X^\alpha]$ satisfies $\mathbb{E}_{\mathrm{mod}}[N_{\mathrm{full}}] = (\alpha c_0 + o(1))\log X$ ($c_0 = \int_0^{2\log 2}\rho(v)\,dv = 1.31977749\ldots$) and the **all-shift** survival lower bound $\Pr_{\mathrm{mod}}(N_{\mathrm{full}} = 0) \ge X^{-\alpha c_0 - o(1)}$ (including a rigorous conditional tail correlation proof for $k > K$ given $N_K = 0$). At the arithmetic-mean-calibrated cutoff $\alpha = e^{-\gamma}$, $\kappa = e^{-\gamma} c_0 = 0.74100159\ldots < 1$, giving $(X/M)\Pr_{\mathrm{mod}}(N_{\mathrm{full}} = 0) \ge X^{0.258998\ldots - o(1)} \to \infty$.
2. **Direct Audit & Reconciliation with [`research/dialectic/obstruction.md`](obstruction.md) §§1 and 4 and [`research/density/large-primes.tex`](../density/large-primes.tex):** Verification of `obstruction.md` Theorem 1 (two-scale $\exp(-c\sqrt{L/\log L})$ uniform and progression bound), verification of the three-scale subexponential bridge ($y = \exp(L^\delta)$, $\delta < 1/(1+\alpha) = 0.25074$), **explicit retraction** of two earlier unsupported finite-scale interpretations (the $10^{15{,}000}\text{–}10^{30{,}000}$ crossover estimate and interpreting $10^{23}$ LCM drops as the $M = X^{o(1)}$ regime), and exact reconciliation of the model vs. arithmetic tail-violation boundary.
3. **Checkable Computational Results & Lucas-Certified Record Above $10^{22}$:** Exact $E(n)$ recurrence-minima survey through $5 \times 10^7$ (`e_minima.txt`), 300-sample benchmark at $10^{23}$ with explicit modulus-cost accounting (`lcm_search_all.txt`), and a multi-shift LCM-aligned optimization search yielding the Lucas-certified record
   \[
   n^* = 31{,}622{,}476{,}433{,}310{,}344{,}181{,}600
   \]
   verified by `research/construction/whole.py --check research/dialectic/cert_31622.json`: **$N(n^*) = 22$** total violations (only **12** outside $K_{14}$), **$E(n^*) = 64$** (at $k = 160$), passing $k = 1, 6, 7, 11, 13, 14, 15, 17, 18, 19, 21, 22, 23, 24, 120$, with **zero violations for $k \ge 253$** — improving the prior $10^{12}$-point search records ($N = 32$, $E = 258$) by $31\%$ in violation count and $4\times$ in maximum excess.
4. **Decisive Direction for the Next Proof Attempt and Explicit Falsification Criteria (§5).**

All logarithms are natural unless subscripted.

---

## 1. Theorem 1: Growing-LCM Alignment and Full-Window Survival Lower Bound in the Calibrated Prime Model

Write $N(n) := \#\{1 \le k < n : \tau(n - k) > k + 2\}$ for the number of divisor shadows $I(m) = [m+1,\, m+\tau(m)-3]$ covering $n$, and $E(n) := \max_{1 \le k < n}(\tau(n-k) - k)$ (satisfying $E(n+1) = \max(E(n)-1, \tau(n)-1)$), so that $n$ is a witness iff $N(n) = 0$ iff $E(n) \le 2$.

### Setup
Let $X \to \infty$, $L = \log X$, and set
\[
y := \left\lfloor \frac{L}{(\log L)^2} \right\rfloor, \qquad K := \lfloor L^{3.1} \rfloor, \qquad M := \prod_{p \le y} p^{e_p}, \qquad e_p := \lfloor \log_p K \rfloor + 1.
\]
1. **Density of $M \mid n$:** For $p \in (K^{1/4}, y]$ (note $K^{1/4} = L^{0.775} = o(y)$), we have $e_p \le 4$. Hence $\log M = \sum_{p \le y} e_p \log p = (4 + o(1))y = O(L/(\log L)^2) = o(L)$, so $M = X^{o(1)}$ and $\#\{1 \le n \le X : M \mid n\} = \lfloor X / M \rfloor = X^{1 - o(1)}$.
2. **Exact smooth-part alignment on $[1, K]$:** For every $n = tM$ ($t \ge 1$) and every $1 \le k \le K$, $v_p(k) \le \lfloor \log_p K \rfloor < e_p \le v_p(n)$ for all $p \le y$, so $v_p(n - k) = v_p(k)$ identically. Thus $(n - k)_{\le y} = (k)_{\le y}$ for all $1 \le k \le K$ (exceeding the typical-excess scale $L^{\alpha_{\mathrm{typ}}} = L^{2.9882\ldots}$), and $2\tau((n-k)_{\le y}) \le 2\tau(k) \le k + 2$ holds deterministically on $[1, K]$.
3. **Full comparison model on $M \mid n$:** Fix $\alpha \in (0, 1]$ and set $\mathcal{P}_\alpha := \{p \text{ prime} : y < p \le X^\alpha\}$.
   - For $p \le y$: if $v_p(k) < e_p$ (always true for $1 \le k \le K$), set $v_p^{\mathrm{mod}}(n-k) := v_p(k)$; if $v_p(k) \ge e_p$ (only possible for $k > K$), set $v_p^{\mathrm{mod}}(n-k) := e_p + G_p$, where $(G_p)_{p \le y}$ are independent geometric variables with $\Pr(G_p \ge j) = p^{-j}$ (matching the comparison model of `research/obstruction/dynamic.md`). Put $d_y^{\mathrm{mod}}(k) := \prod_{p \le y} (v_p^{\mathrm{mod}}(n-k) + 1)$, so $d_y^{\mathrm{mod}}(k) = \tau_y(k) := \tau((k)_{\le y})$ for $1 \le k \le K$.
   - Independently of $(G_p)_{p \le y}$, choose independent uniform residues $r_p \in \mathbb{Z}/p\mathbb{Z}$ for $p \in \mathcal{P}_\alpha$, set $W_k := \#\{p \in \mathcal{P}_\alpha : r_p \equiv k \pmod p\}$, and define
     \[
     \tau_{\mathrm{mod}}(n - k) := d_y^{\mathrm{mod}}(k) \cdot 2^{W_k} \qquad (k \ge 1),
     \]
     \[
     N_K := \sum_{k=1}^K \mathbf{1}_{\tau_{\mathrm{mod}}(n-k) > k + 2}, \qquad
     N_{\mathrm{full}} := \sum_{k=1}^\infty \mathbf{1}_{\tau_{\mathrm{mod}}(n-k) > k + 2}.
     \]
4. **First-moment arithmetic calibration:** For $y$-rough integers $u \le X$ (and unconditionally on arithmetic progressions $u \equiv -r \pmod Q$ with $Q = X^{o(1)}$, $\operatorname{rad}(Q) = P(y)$, $\gcd(r, Q) = 1$, by Dirichlet's hyperbola method), $\mathbb{E}_{\mathrm{arith}}[\tau(u)] = (1 + o(1)) e^{-\gamma} L / \log y$. In the model, Mertens' theorem gives $\mathbb{E}_{\mathrm{mod}}[2^{W_k}] = \prod_{y < p \le X^\alpha}(1 + 1/p) = (1 + o(1))\alpha L / \log y$. Matching first moments selects $\alpha = e^{-\gamma} = 0.56145948\ldots$ (for higher-moment and size-constraint differences between $\mathcal{P}_{e^{-\gamma}}$ and actual integers, see §3.4 below).

### Theorem 1 (Exact Model Mean and Full-Window Survival Lower Bound on $M \mid n$)
Define the Dickman constant
\[
c_0 := \int_0^{2\log 2} \rho(v)\, dv = 4\log 2 - 1 - (2\log 2)\log(2\log 2) = 1.31977749\ldots,
\]
where $\rho$ is Dickman's function ($\rho(v) = 1$ on $[0, 1]$, $\rho(v) = 1 - \log v$ on $[1, 2]$). For every fixed $\alpha \in (0, 1]$, as $X \to \infty$:
1. **Exact mean shadow coverage:**
   \[
   \mathbb{E}_{\mathrm{mod}}[N_K] = \mathbb{E}_{\mathrm{mod}}[N_{\mathrm{full}}] + O(L^{-0.09}) = \big(\alpha c_0 + o(1)\big)\log X.
   \]
   At $\alpha = e^{-\gamma}$, this equals $\big(\kappa + o(1)\big)\log X$, where $\kappa := e^{-\gamma} c_0 = \mathbf{0.74100159\ldots} < 1$.
2. **Full-window survival lower bound (all $k \ge 1$ simultaneously):**
   \[
   \Pr_{\mathrm{mod}}\big(N_{\mathrm{full}} = 0\big) \ge X^{-\alpha c_0 - o(1)}.
   \]
   In particular, for every prime cutoff $\alpha < \alpha_* := 1/c_0 = \mathbf{0.75770348\ldots}$ (including both $\alpha = e^{-\gamma} \approx 0.5615$ and $\alpha = 1/2$),
   \[
   \frac{X}{M} \cdot \Pr_{\mathrm{mod}}\big(N_{\mathrm{full}} = 0\big) \ge X^{1 - \alpha c_0 - o(1)} \longrightarrow +\infty
   \qquad \big(\text{at }\alpha = e^{-\gamma}:\; X^{0.258998\ldots - o(1)}\big).
   \]

*(Elementary shortcut without Dickman subtraction: Since $f_y(T) \le \Sigma_0(T) = (1+o(1))T\log T$, replacing Step 1b by this bound immediately gives $\Pr_{\mathrm{mod}}(N_{\mathrm{full}} = 0) \ge X^{-2\alpha\log 2 - o(1)}$, which at $\alpha = e^{-\gamma}$ already yields $2 e^{-\gamma} \log 2 = 0.778348\ldots < 1$. Subtracting $\Sigma_1$ yields the exact model constant $\kappa = 0.74100159\ldots$.)*

---

## 2. Complete Proof of Theorem 1

### Step 1a: Exact asymptotic of $\Sigma_0(T) := \#\{k \ge 1 : k + 2 < T\tau(k)\}$ via Wiener–Ikehara
We prove $\Sigma_0(T) = (1 + o(1)) T\log T$ as $T \to \infty$ directly from the Dirichlet series of $k/\tau(k)$.
- **Threshold sandwich:** Put $A(x) := \#\{n \ge 1 : n/\tau(n) \le x\}$. For fixed $\varepsilon \in (0, 1/2)$ and $k \ge 2/\varepsilon$, $k < k + 2 \le (1 + \varepsilon)k$, so $A(T/(1+\varepsilon)) - O_\varepsilon(1) \le \Sigma_0(T) \le A(T)$. Thus $A(x) = (1+o(1))x\log x$ implies $\Sigma_0(T) = (1+o(1))T\log T$.
- **Discretization:** Since $\tau(n) \le n$ for all $n \ge 1$, the integer $a_n := \lfloor n/\tau(n) \rfloor$ satisfies $a_n \ge 1$ and $a_n \ge \frac{1}{2}(n/\tau(n))$. Put $c_m := \#\{n \ge 1 : a_n = m\} \ge 0$, $D(s) := \sum_{m=1}^\infty c_m m^{-s} = \sum_{n=1}^\infty a_n^{-s}$, and $F(s) := \sum_{n=1}^\infty (\tau(n)/n)^s$. For $\operatorname{Re}(s) = \sigma > 0$,
  \[
  \left|a_n^{-s} - \left(\frac{n}{\tau(n)}\right)^{-s}\right| = \left|s \int_{a_n}^{n/\tau(n)} u^{-s-1}\, du\right| \le |s|\, a_n^{-\sigma - 1} \ll |s| \left(\frac{\tau(n)}{n}\right)^{\sigma + 1}.
  \]
  Since $\tau(n) \ll_\delta n^\delta$, $\sum_{n \ge 1} (\tau(n)/n)^{\sigma + 1}$ converges for all $\sigma > 0$; thus $D(s) - F(s)$ is holomorphic on $\operatorname{Re}(s) > 0$.
- **Euler product and boundary behavior:** For $\operatorname{Re}(s) > 1$,
  \[
  F(s) = \prod_p \left(1 + \sum_{a=1}^\infty \frac{(a+1)^s}{p^{as}}\right) = \zeta(s)^{2^s} G(s), \qquad
  G(s) := \prod_p \left(1 + \frac{2^s}{p^s} + \sum_{a=2}^\infty \frac{(a+1)^s}{p^{as}}\right)\left(1 - \frac{1}{p^s}\right)^{2^s}.
  \]
  In the $p$-th factor of $G(s)$, the $p^{-s}$ terms cancel identically and the remainder is $O_R(p^{-2\operatorname{Re}(s)})$ on compact $|s| \le R$ inside $\operatorname{Re}(s) > 3/4$ (where $\sum_{a \ge 2}(a+1)^R 2^{-3a/4} < \infty$). Thus $G(s)$ is holomorphic on $\operatorname{Re}(s) > 3/4$ and
  \[
  G(1) = \prod_p \left(1 + \sum_{a=1}^\infty \frac{a+1}{p^a}\right)\left(1 - \frac{1}{p}\right)^2 = \prod_p \left(1 - \frac{1}{p}\right)^{-2}\left(1 - \frac{1}{p}\right)^2 = 1.
  \]
  Because $\zeta(s)$ is holomorphic and nonvanishing on $\operatorname{Re}(s) \ge 1 \setminus \{1\}$ with $\zeta(1+w) = w^{-1}(1 + O(|w|))$, $D(s)$ is holomorphic at every $1 + it$ ($t \ne 0$), and near $s = 1$ ($w = s - 1$),
  \[
  D(1 + w) = w^{-2}\exp\big(-(2\log 2) w\log w + O(|w|)\big) + O(1) = \frac{1}{(s - 1)^2} + O\!\left(\frac{1 + |\log|s - 1||}{|s - 1|}\right).
  \]
- **Integration and local-$L^1$ Wiener–Ikehara:** For $\operatorname{Re}(s) > 1$, set $H(s) := \sum_{m=2}^\infty \frac{c_m}{\log m} m^{-s} = \int_s^\infty (D(z) - c_1)\, dz$. Subtracting $\frac{1}{s-1} = 1 + \int_s^2 (z-1)^{-2}\, dz$, the difference $H(1 + \sigma + it) - \frac{1}{\sigma + it}$ is analytic at every $t \ne 0$ and near $t = 0$ is dominated by
  \[
  \int_0^1 \frac{1 + |\log\sqrt{(\sigma + u)^2 + t^2}|}{\sqrt{(\sigma + u)^2 + t^2}}\, du + O(1) \ll 1 + (\log|t|)^2 \in L^1_{\mathrm{loc}}(\mathbb{R}),
  \]
  converging in $L^1_{\mathrm{loc}}(\mathbb{R})$ as $\sigma \downarrow 0$. By the local-$L^1$ Wiener–Ikehara theorem (Korevaar, *Tauberian Theory*, Theorem III.4.1), $S(x) := \sum_{2 \le m \le x} c_m / \log m = (1 + o(1)) x$. Partial summation yields $\sum_{2 \le m \le x} c_m = S(x)\log x - \int_2^x S(t)t^{-1}\, dt = (1+o(1))x\log x$. Sandwiched by $\sum_{m=1}^{\lfloor x \rfloor - 1} c_m \le A(x) \le \sum_{m=1}^{\lfloor x \rfloor} c_m$, this gives $A(x) = (1+o(1))x\log x$ and $\Sigma_0(T) = (1+o(1))T\log T$.

### Step 1b: Exact asymptotic of $f_y(T) := \#\{1 \le k \le K : \tau_y(k) T > k + 2\}$
Fix $\varepsilon \in (0, 0.05)$ and suppose $T = y^{\beta'}$ with $|\beta' - 2\log 2| \le 3\varepsilon$ (so $\beta' \in (1.2, 1.6)$). Put $A_{\max} := \lfloor T(\log y)^{10} \rfloor < y^2$.
- **Tail $k > A_{\max}$:** By $s = 2$ Markov and $\sum_{k \le N} \tau(k)^2 \ll N(\log N)^3$, $\#\{k > A_{\max} : \tau(k)T > k+2\} \le T^2 \sum_{k > A_{\max}} \tau(k)^2/k^2 \ll T/(\log y)^7 = o(T\log y)$.
- **Exact $p > y$ subtraction on $[1, A_{\max}]$:** Since $A_{\max} < y^2$, every $k \in [1, A_{\max}]$ has at most one prime factor $p > y$: either $k$ is $y$-smooth ($\tau_y(k) = \tau(k)$), or $k = ps$ with $p > y$ prime and $s < A_{\max}/y < y$ (automatically $y$-smooth, $\tau_y(k) = \tau(s) = \frac{1}{2}\tau(k)$). Hence
  \[
  f_y(T) = \Sigma_0(T) - \Sigma_1(T) + o(T\log y), \qquad
  \Sigma_1(T) := \#\{ps \le A_{\max} : p > y \text{ prime},\; \tau(s)T \le ps + 2 < 2\tau(s)T\}.
  \]
  Split $s \ge 1$ into three ranges:
  1. $s \le S_1 := \lfloor T/(y(\log y)^2) \rfloor$: Removing the $O(T/(\log y)^7)$ integers $k \le A_{\max}$ with $\tau(k) > \frac{1}{2}(\log y)^{10}$, every remaining $s \le S_1$ has $y < \frac{\tau(s)T - 2}{s} < \frac{2\tau(s)T - 2}{s} \le A_{\max}/s$ and $\log(\tau(s)T/s) = (1+o(1))\log(T/s)$. By PNT and partial summation from $\sum_{s \le t}\tau(s) = t\log t + O(t)$ ($s = y^w$), this range contributes $(1+o(1)) T\log y \int_0^{\beta'-1} \frac{w}{\beta'-w}\, dw = (1+o(1))(\beta'\log\beta' - (\beta'-1))T\log y$.
  2. $S_1 < s \le S_2 := \lfloor T(\log y)^{10}/y \rfloor$: Each $s$ contributes at most $\pi(2\tau(s)T/s) \ll \frac{\tau(s)T}{s\log y}$ primes. Since $\sum_{S_1 < s \le S_2} \tau(s)/s = \frac{1}{2}((\log S_2)^2 - (\log S_1)^2) + O(\log S_2) \ll (\log\log y)\log y$, this layer contributes $O(T\log\log y) = o(T\log y)$.
  3. $s > S_2$: Any hit requires $2\tau(s)T > y s$, so $s = 2$ Markov bounds this by $\frac{2T^2}{y\log y}\sum_{s > S_2} \tau(s)^2/s^2 \ll T/(\log y)^8 = o(T\log y)$.

  Subtracting from Step 1a ($\Sigma_0(T) = (1+o(1))\beta' T\log y$) yields $f_y(T) = (1+o(1))(2\beta' - 1 - \beta'\log\beta')T\log y = (c_0 + O(\varepsilon))T\log y$.

### Step 2: Evaluation of $\mathbb{E}_{\mathrm{mod}}[N_K]$ via One-Line Domination + Chernoff
Since $W_k \stackrel{d}{=} W$ for all $1 \le k \le K$, $\mathbb{E}_{\mathrm{mod}}[N_K] = \mathbb{E}[2^W]\cdot\mathbb{E}_{\mathbb{Q}}[f_y(2^W)/2^W]$, where $d\mathbb{Q} = (2^W/\mathbb{E}[2^W])\, d\mathbb{P}$. Under $\mathbb{Q}$, $W = \sum_{p \in \mathcal{P}_\alpha} B_p$ with independent $B_p \sim \mathrm{Bern}(2/(p+1))$, so $\mu_{\mathbb{Q}} = 2\log L - 2\log\log L + O(1)$.
- **One-line domination:** For all $T \ge 1$, $f_y(T)/T \le \sum_{k=1}^K \tau(k)/k \ll (\log K)^2 \ll (\log L)^2$.
- **Chernoff tail:** For fixed $\varepsilon \in (0, 0.05)$ and $\theta = \pm\varepsilon/4$, $\log \mathbb{E}_{\mathbb{Q}}[e^{\theta W}] = (e^\theta - 1)\mu_{\mathbb{Q}} + O(1/y)$, giving $\mathbb{Q}(|W - \mu_{\mathbb{Q}}| > \varepsilon\mu_{\mathbb{Q}}) \le L^{-c_\varepsilon}$ ($c_\varepsilon = \varepsilon^2/16 > 0$). Thus the tail outside $|W - \mu_{\mathbb{Q}}| \le \varepsilon\mu_{\mathbb{Q}}$ contributes $O((\log L)^2 L^{-c_\varepsilon}) = o(\log y)$, while inside the band Step 1b yields $(c_0 + O(\varepsilon))\log y$. Letting $\varepsilon \downarrow 0$ and multiplying by $\mathbb{E}[2^W] = (1+o(1))\alpha L/\log y$ proves $\mathbb{E}_{\mathrm{mod}}[N_K] = (\alpha c_0 + o(1))\log X$.

### Step 3: Exact Harris-Inequality Lower Bound on $\Pr_{\mathrm{mod}}(N_K = 0)$ (Split at $2K$)
Split $\mathcal{P}_\alpha = \mathcal{P}_{\mathrm{mid}} \cup \mathcal{P}_{\mathrm{hi}}$ at **$2K$**: $\mathcal{P}_{\mathrm{mid}} := (y, 2K]$ and $\mathcal{P}_{\mathrm{hi}} := (2K, X^\alpha]$, writing $W_k = W_k^{\mathrm{mid}} + W_k^{\mathrm{hi}}$. Note $\sum_{p \in \mathcal{P}_{\mathrm{mid}}} 1/p = \log(3.1) + o(1) = O(1)$.

1. **Exact Harris coupling on $\mathcal{P}_{\mathrm{hi}}$ ($p > 2K$):** For fixed $\ell_1, \dots, \ell_K \ge 0$, let $E := \bigcap_{k=1}^K \{W_k^{\mathrm{hi}} \le \ell_k\}$. Define mutually independent Bernoulli variables $(\widetilde{Y}_{p,k})_{p \in \mathcal{P}_{\mathrm{hi}},\, 1 \le k \le K}$ with parameters $\tilde{q}_p := 1/(p - K + 1) \in (0, 1/2)$, set $\widetilde{W}_k^{\mathrm{hi}} := \sum_{p \in \mathcal{P}_{\mathrm{hi}}} \widetilde{Y}_{p,k}$, and put $\mathcal{G} := \bigcap_{p \in \mathcal{P}_{\mathrm{hi}}} \{\sum_{k=1}^K \widetilde{Y}_{p,k} \le 1\}$. Because $\tilde{q}_p/(1 - \tilde{q}_p) = 1/(p - K) = (1/p)/(1 - K/p)$, conditioning $(\widetilde{Y}_{p,k})$ on $\mathcal{G}$ yields the exact law $(\mathbf{1}_{r_p = k})$. Both $\widetilde{E} := \bigcap_{k=1}^K \{\widetilde{W}_k^{\mathrm{hi}} \le \ell_k\}$ and $\mathcal{G}$ are decreasing events on the product Bernoulli space, so Harris's inequality gives
   \[
   \Pr_{\mathcal{P}_{\mathrm{hi}}}(E) = \Pr(\widetilde{E} \mid \mathcal{G}) \ge \Pr(\widetilde{E}) = \prod_{k=1}^K \Pr(\widetilde{W}_k^{\mathrm{hi}} \le \ell_k).
   \]
   Since $p > 2K \implies p - K + 1 > p/2$, we have $\sum_{p > 2K} (\tilde{q}_p - 1/p) = \sum_{p > 2K} \frac{K - 1}{p(p - K + 1)} \le 2K \sum_{p > 2K} p^{-2} \ll 1/\log K = o(1)$.
2. **Conditioning on $\mathcal{P}_{\mathrm{mid}}$ ($y < p \le 2K$):** Put $H_0 := \lfloor L^{0.85} \rfloor = o(y)$, $\mathcal{E}_1 := \{\forall p \in \mathcal{P}_{\mathrm{mid}},\; r_p \notin \{1, \dots, H_0\}\}$, and $\mathcal{G}_{\mathrm{mid}} := \mathcal{E}_1 \cap \{\forall H_0 < k \le K,\; 2^{W_k^{\mathrm{mid}}} \le ((k+2)/\tau_y(k))^{1/10}\}$. Then $\Pr(\mathcal{E}_1) = \prod_{p \in \mathcal{P}_{\mathrm{mid}}}(1 - H_0/p) = \exp(-(\log(3.1) + o(1)) H_0) = \exp(-o(L))$. Under $\mathcal{E}_1$, $\Pr(r_p \equiv k \pmod p \mid \mathcal{E}_1) \le (p - H_0)^{-1}$ independently across $p \in \mathcal{P}_{\mathrm{mid}}$; the $s = 50$ moment gives $\mathbb{E}[(2^{50})^{W_k^{\mathrm{mid}}} \mid \mathcal{E}_1] = O(1)$ while $((k+2)/\tau_y(k))^{1/10} \ge L^{0.084}$, so Markov + union bound over $k \le K = L^{3.1}$ gives $\Pr(\mathcal{G}_{\mathrm{mid}} \mid \mathcal{E}_1) = 1 - O(L^{-1.1}) = 1 - o(1)$.

### Step 4: Conditional Tail Correlation Control for ALL $k > K$ Given $N_K = 0$
Let $E_{\le K} := \{N_K = 0\}$ and $N_{> K} := \sum_{k > K} \mathbf{1}_{\tau_{\mathrm{mod}}(n-k) > k + 2}$.

1. **Pointwise conditional domination for every $p \in \mathcal{P}_{\mathrm{hi}}$:** Fix $(r_q)_{q \in \mathcal{P}_{\mathrm{mid}}}$, any $p \in \mathcal{P}_{\mathrm{hi}}$ ($p > 2K$), and all other residues $(r_q)_{q \ne p}$. Write $A(r) := \mathbf{1}_{E_{\le K}(r_p = r,\, (r_q)_{q \ne p})} \in \{0, 1\}$. For all $p - K$ residues $r \notin \{1, \dots, K\}$, $A(r) = A(0)$; for $r \in \{1, \dots, K\}$, monotonicity gives $A(r) \le A(0)$. On $E_{\le K}$ we must have $A(0) = 1$, hence $\sum_{s=0}^{p-1} A(s) \ge p - K$, so for **every** $r \in \{0, \dots, p-1\}$,
   \[
   \Pr\big(r_p = r \;\big|\; E_{\le K},\; (r_q)_{q \ne p}\big) = \frac{A(r)}{\sum_{s=0}^{p-1} A(s)} \le \frac{1}{p - K}.
   \]
   Enumerating $\mathcal{P}_{\mathrm{hi}} = \{p_1 < \dots < p_m\}$ and setting $Z_i := \mathbf{1}_{r_{p_i} \equiv k \pmod{p_i}}$ for a fixed $k > K$, the tower property on $\mathcal{H}_{i-1} := \sigma((r_q)_{q \in \mathcal{P}_{\mathrm{mid}}}, Z_1, \dots, Z_{i-1}) \subseteq \sigma((r_q)_{q \ne p_i})$ gives $\Pr(Z_i = 1 \mid E_{\le K}, \mathcal{H}_{i-1}) \le (p_i - K)^{-1}$ a.s. on $E_{\le K}$. Induction on $i$ yields, at the optimal moment exponent $s_0 = 2.108046\ldots$ ($2^{s_0} - 1 = 3.311070\ldots$),
   \[
   \mathbb{E}_{\mathcal{P}_{\mathrm{hi}}}\Big[(2^{s_0})^{W_k^{\mathrm{hi}}} \;\Big|\; E_{\le K},\; (r_q)_{q \in \mathcal{P}_{\mathrm{mid}}}\Big]
   \le \prod_{2K < p \le X^\alpha}\!\left(1 + \frac{2^{s_0} - 1}{p - K}\right)
   \ll \left(\frac{L}{\log L}\right)^{2^{s_0} - 1}.
   \]
2. **Smooth free lifts $(G_p)_{p \le y}$:** Since $E_{\le K}$ does not depend on $(G_p)_{p \le y}$, $(G_p)$ remains independent of $E_{\le K}$ and $\mathcal{P}_\alpha$. For every $k > K$, $e_p + G_p + 1 \le (v_p(k) + 1)(G_p + 1)$ whenever $p^{e_p} \mid k$, $\mathbb{E}[(G_p + 1)^{s_0}] \le \sum_{j \ge 0} (j+1)^3 2^{-j-1} = 26$ for all $p \ge 2$, and at most $\log k / \log K$ primes satisfy $p^{e_p} \mid k$, giving $\mathbb{E}_G[d_y^{\mathrm{mod}}(k)^{s_0}] \le \tau_y(k)^{s_0} 26^{\log k / \log K} \le \tau_y(k)^{s_0} k^{0.01}$ eventually.
3. **Conditional Markov bound on $N_{> K}$:** Combining (1) and (2) gives, pointwise for every $(r_q)_{q \in \mathcal{P}_{\mathrm{mid}}}$,
   \[
   \mathbb{E}_{\mathcal{P}_{\mathrm{hi}}, G}\big[N_{> K} \;\big|\; E_{\le K},\; (r_q)_{q \in \mathcal{P}_{\mathrm{mid}}}\big]
   \le C \left(\frac{L}{\log L}\right)^{2^{s_0} - 1} \sum_{k > K} \frac{\tau_y(k)^{s_0} (2^{s_0})^{W_k^{\mathrm{mid}}}}{k^{s_0 - 0.01}} =: R\big((r_q)_{q \in \mathcal{P}_{\mathrm{mid}}}\big).
   \]
   Under $\mathcal{E}_1$, $\mathbb{E}[(2^{s_0})^{W_k^{\mathrm{mid}}} \mid \mathcal{E}_1] = O(1)$ uniformly and $\sum_{k > K} \tau_y(k)^{s_0} k^{-(s_0 - 0.01)} \ll K^{1 - s_0 + 0.01}(\log y)^{2^{s_0} - 1}$, so $\mathbb{E}[R \mid \mathcal{E}_1] \ll L^{2^{s_0} - 1 - 3.1(s_0 - 1.01)} = L^{-0.0928} = o(1)$. Putting $\mathcal{G}_{\mathrm{tail}} := \{R \le 1/2\}$ gives $\Pr(\mathcal{G}_{\mathrm{tail}}^c \mid \mathcal{E}_1) = O(L^{-0.0928}) = o(1)$, so $\mathcal{G}^* := \mathcal{G}_{\mathrm{mid}} \cap \mathcal{G}_{\mathrm{tail}}$ has $\Pr(\mathcal{G}^* \mid \mathcal{E}_1) = 1 - o(1)$ and $\Pr(\mathcal{G}^*) = \exp(-o(L))$.
4. **Conclusion via Jensen's inequality:** On every realization in $\mathcal{G}^*$, $\Pr_{\mathcal{P}_{\mathrm{hi}}, G}(N_{> K} = 0 \mid E_{\le K}, (r_q)_{q \in \mathcal{P}_{\mathrm{mid}}}) \ge 1 - R \ge 1/2$. Applying Step 3's Harris lower bound to $\Pr_{\mathcal{P}_{\mathrm{hi}}}(E_{\le K} \mid (r_q)_{q \in \mathcal{P}_{\mathrm{mid}}})$ and Jensen's inequality over $\mathcal{G}^*$:
   \[
   \Pr_{\mathrm{mod}}(N_{\mathrm{full}} = 0)
   \ge \frac{1}{2}\Pr(\mathcal{G}^*) \cdot \exp\!\left(-\sum_{k=1}^K \mathbb{E}\Big[-\log\big(1 - \tilde{q}_k(d_k^*)\big) \;\Big|\; \mathcal{G}^*\Big]\right),
   \]
   where $d_k^* := \tau_y(k) 2^{W_k^{\mathrm{mid}}}$ and $\tilde{q}_k(d_k^*) := \Pr(\widetilde{W}_k^{\mathrm{hi}} > \lfloor \log_2((k+2)/d_k^*) \rfloor)$.
   - For $1 \le k \le H_0$: $W_k^{\mathrm{mid}} = 0$, $d_k^* = \tau_y(k) \le (k+2)/2$, so $1 - \tilde{q}_k(d_k^*) \ge \Pr(\widetilde{W}_k^{\mathrm{hi}} = 0) \gg 1/L$, contributing $O(H_0 \log L) = o(L)$.
   - For $H_0 < k \le K$: on $\mathcal{G}^* \subseteq \mathcal{G}_{\mathrm{mid}}$, $(k+2)/d_k^* \ge ((k+2)/\tau_y(k))^{9/10} \ge L^{0.756} \gg L^{\log 2}$, so $\tilde{q}_k(d_k^*) = o(1)$ uniformly and $-\log(1 - \tilde{q}_k(d_k^*)) = (1+o(1))\tilde{q}_k(d_k^*)$. Since $\Pr(\mathcal{G}^* \mid \mathcal{E}_1) = 1 - o(1)$,
     \[
     \sum_{k=H_0+1}^K \mathbb{E}\big[\tilde{q}_k(d_k^*) \mid \mathcal{G}^*\big]
     \le \frac{1}{1 - o(1)} \sum_{k=H_0+1}^K \mathbb{E}\big[\tilde{q}_k(d_k^*) \mid \mathcal{E}_1\big]
     \le (\alpha c_0 + o(1))\log X,
     \]
     since under $\mathcal{E}_1$, $W_k^{\mathrm{mid}} + \widetilde{W}_k^{\mathrm{hi}}$ is stochastically dominated by independent Bernoullis with parameters $(p - H_0)^{-1}$ on $(y, 2K]$ and $(p - K + 1)^{-1}$ on $(2K, X^\alpha]$, matching Step 2 up to $1 + o(1)$.
   Combining both ranges gives $\Pr_{\mathrm{mod}}(N_{\mathrm{full}} = 0) \ge X^{-\alpha c_0 - o(1)}$. $\square$

---

## 3. Direct Audit and Reconciliation with `research/dialectic/obstruction.md` (§§1 & 4) and `large-primes.tex`

### 3.1 Audit of `obstruction.md` §1 (Theorem 1 — Unconditional Two-Scale Counting Bound)
We independently checked every step of `obstruction.md` §1:
- **Lemma 1 (Deterministic all-residue small-prime boost, lines 46–91):** **Valid.** Partitioning into $M_1 = \prod_{p \le z_1} p \le X^{1/4}$ ($z_1 = \lfloor L^{1/(15s)} \rfloor$), every $a \bmod M_1$ and $Y \in [L^{1/3}, H/(10(\log L)^2)]$ satisfy $N_a(Y) \ge c_0 Y \log L$. The potential edge case $a - k = 0$ inside $E_{r, d}$ is automatically excluded because $r \le r_{\max} \ll \pi(z_1) \implies M_1 / d > 1 \implies \gcd(0, M_1 / d) \ne 1$. The Fundamental Lemma of the Combinatorial Sieve (Iwaniec–Kowalski Lemma 6.8) with $D_0 = z_1^s \le Y^{1/5}$, Rankin's trick at $\sigma = 1/\log z_1$ (giving $Y^{-\sigma/4} \le e^{-25}$ vs. $e^{6} < e^{10}$), and Chebyshev on $\mathbb{P}^*$ ($r_{\max} \approx 2.885\log\log L > 2\log\log L$) are all exact.
- **Main theorem & conditional progressions (lines 93–130):** **Valid.** Mixing $\mathcal{P}_1 = [2, z_1]$ with $\mathcal{P}_2 = (H, z_2]$ ($H = \lfloor L^2 \rfloor$, $z_2 = \exp(\eta\sqrt{L/\log L})$) gives $\lambda(a) \ge \frac{2 c_0 \eta}{5}\sqrt{L/\log L}$ uniformly in $a$, and truncating to $\lambda'(a) \in [\lambda_0, \lambda_0 + 1]$ balances $T \log z_2 \sim \frac{2000 c_0}{3}\eta^2 L \le \frac{1}{4} L$, yielding $C_H(I) \ll X \exp(-c\sqrt{L/\log L})$. For a progression $n \equiv a_0 \pmod M$ with $M \le X^{1/4}$ supported on primes $\le H$ (including our $M \mid n$), replacing $M_1$ by $\operatorname{lcm}(M, M_1) \le X^{1/2}$ keeps $Z_k(a)$ fixed, keeps $\mathcal{P}_2$ coprime to $\operatorname{lcm}(M, M_1)$, and keeps $X_a \ge \frac{1}{2} X^{1/2} \gg X^{1/3}$ (CRT error $O(X^{-1/6}) = o(e^{-\lambda_0})$).
- **Harmony with our Theorem 1 and [`research/density/large-primes.tex`](../density/large-primes.tex):** There is zero contradiction. On $M \mid n$, `obstruction.md` Theorem 1 gives an unconditional upper bound $(X/M)\exp(-c\sqrt{L/\log L}) = X^{1 - o(1)}$, while our Theorem 1 gives a model lower bound $X^{0.259 - o(1)} \ll X^{1 - o(1)}$. Meanwhile, `large-primes.tex` (which we audited independently and confirm valid, including the guaranteed shift $k = 1$ violation and the 14-shift $B = 4$ branch) proves unconditionally that $X^{1-o(1)}$ actual integers in $(X, 2X]$ satisfy $2\tau((n-k)_{\le y}) \le k+2$ for **all** $1 \le k < n$ up to $y = \exp(L^\delta)$ for every $\delta < 1/(1 + \alpha) = 0.25074$, sandwiching smooth-part survivors between $X\exp(-O(L^{a\delta}\log L))$ and $X\exp(-c L^\delta)$.

### 3.2 Reconciliation with `obstruction.md` §4 and Explicit Retractions

We independently ran `python3 research/dialectic/verify_obstruction.py` (all checks passed) and reconcile each of the five counterarguments in `obstruction.md` §4.2:

1. **Finite crossover prediction withdrawn.** The initial estimate of $10^{15{,}000}$ to $10^{30{,}000}$ used $y=0.05L$, a simplified modulus cost, and an asymptotic estimate for the shifted divisor counts. At $y=500$ and $T=5515$, the directly counted shifts through $1{,}500{,}000$ give a partial ratio of approximately $1.7302$, a lower bound for the full ratio before rounding. The asymptotic constant is approximately $1.3198$. On the specified choice $y=\lfloor L/(\log L)^2\rfloor$, the opposing thread's segmented computation gives a negative normalized log-count for the independent-shift approximation at both proposed endpoints. Joint survival in the correlated prime-residue model and the location of any arithmetic witness remain undetermined. [Definition, bounds and approximation assumptions](obstruction.md)

2. **Counterargument 2 — Explicit Retraction of the $10^{23}$ $M = X^{o(1)}$ Interpretation:**
   **We explicitly retract any claim that the $10^{23}$ LCM table demonstrates the $M = X^{o(1)}$ Dickman regime.** As verified by `verify_obstruction.py`, at $X = 10^{23}$ ($L = 52.96$), $\operatorname{lcm}(1..47) = 4.427 \times 10^{20}$ has $\log M = 47.54 = 0.898 L$ (225 multiples in $[10^{23}, 2\cdot 10^{23}]$), $\operatorname{lcm}(1..43) = 9.420 \times 10^{18}$ has $\log M = 43.69 = 0.825 L$, and `safe_primorial(37)` $= 3.740 \times 10^{16}$ has $\log M = 38.16 = 0.720 L$. In unconditional search-space density, spending $38\text{–}48$ nats of $\log M$ to save $9\text{–}10$ nats of violations is a net density loss of $-28$ to $-38$ nats. What these $10^{22}\text{–}10^{23}$ computations *do* validly show is purely **fixed-budget search optimization**: for a search testing $10^6$–$10^{12}$ multipliers, imposing $M \mid n$ costs zero runtime per tested $t$ and dramatically lowers $N(n)$ and $E(n)$ (producing our certified $N = 22$, $E = 64$ record in §4.3).

3. **Counterargument 3 — Reconciling the Tail $k > K$ (Model Proof vs. Arithmetic Obstruction):**
   - **Inside the independent-prime model $\mathcal{P}_\alpha$:** Our revised **Step 4** above resolves the parent's and `obstruction.md`'s objection to an unconditional tail average, proving rigorously that even conditioned on the $X^{-\alpha c_0}$-rare event $E_{\le K} = \{N_K = 0\}$, the model tail $N_{> K} = 0$ still holds with conditional probability $\ge 1/2$ on $\mathcal{G}^*$, giving $\Pr_{\mathrm{mod}}(N_{\mathrm{full}} = 0) \ge X^{-\alpha c_0 - o(1)}$ for **all** $k \ge 1$.
   - **In actual arithmetic:** `obstruction.md` §4.2 Counterargument 3's Proposition is **100% valid and decisive**. Letting $d_y^*(K)$ be the product of the first $\lceil \log_2(K+3) \rceil$ primes $> y$, we have $\log d_y^*(K) = O((\log L)^2) = o(L)$, so actual integers $n \in [X/2, X]$ with $M \mid n$ and $n \equiv K + 1 \pmod{d_y^*(K)}$ form a tail-violating set of size $\frac{X}{2 M d_y^*(K)} = X^{1 - o(1)}$, vastly exceeding the model-predicted $X^{0.259}$ good prefixes. Thus our Step 4 cannot be transferred to actual integers without an unproven arithmetic prefix–tail independence theorem at probability $X^{-0.741}$.

4. **Counterargument 4 — Model-to-Arithmetic Barrier and $2^{W_k}$ vs. Actual $\tau(u_k)$:**
   We fully agree that transferring $\mathcal{P}_\alpha$ at probability $X^{-0.741}$ to actual integers is far beyond unconditional sieve methods (already requiring Sophie Germain primes at $k = 1, 2$ and prime 14-tuples at $K_{14}$), and that actual $y$-rough integers differ from $2^W$ in two real ways: (a) higher moments differ by $C_s / \Gamma(2^s)$ (e.g. $1/\pi^2$ at $s = 2$), and (b) $2(\gamma - 1 + e^{-\gamma}) = 27.735\%$ of the size-biased mass of $\mathbb{E}_{\mathrm{arith}}[\tau(u)]$ comes from integers with a prime factor $> X^{e^{-\gamma}}$.
   - *One constructive refinement on tight shifts:* `obstruction.md` line 258 notes that for actual integers $u_k$ is never $1$, so at tight shifts $k = 2, 4, 6$ (where $(k+2)/\tau_y(k) = 2$) one actually requires $W_k = 0$ ($u_k$ a single prime $> X^{e^{-\gamma}}$, giving $\tau(u_k) = 2$) rather than $W_k \le 1$. Note that Step 4 above **already** lower-bounds every shift $1 \le k \le H_0 = \lfloor L^{0.85} \rfloor$ by $\Pr(\widetilde{W}_k^{\mathrm{hi}} = 0) \gg 1/L$ (costing only $O(H_0 \log L) = o(L)$ total!), so enforcing $W_k = 0$ on **all** tight shifts $k \le L^{0.85}$ leaves $\kappa = 0.741002$ unchanged. The true model-vs-arithmetic gap therefore resides in the bulk shifts $k \approx L^{1.386}$, where the global size constraint $\prod p^{v_p} = u_k \approx X/(k)_{\le y}$ couples the prime indicators and alters higher moments.

5. **Counterargument 5 & Local Status of Shifts 21 and 120:**
   Both documents agree that `obstruction.md` Theorem 1 applies directly to $M \mid n$, and both documents (alongside `research/frontier/README.md`) establish that shifts 21 and 120 carry no local obstruction on any of the three 14-prime branches (`16`, `56`, `120`).

---

## 4. Checkable Computational Results and Lucas-Certified Record Above $10^{22}$

*(All finite-scale empirical results below are search diagnostics and explicit certified examples, not asymptotic density proofs.)*

### 4.1 Exact $E(n)$ Recurrence Minima on $[25, 5 \times 10^7]$ ([`e_minima.cpp`](e_minima.cpp), [`e_minima.txt`](e_minima.txt))
Computing the exact recurrence $E(n+1) = \max(E(n) - 1, \tau(n) - 1)$ and exact shadow count $N(n)$ over **all** integers $n \le 5 \times 10^7$ (zero modulus pre-filtering) shows that unconstrained global valleys of $E(n)$ spontaneously concentrate on LCM multiples:
- Across all $2.5 \times 10^7$ integers in $[2.5 \times 10^7,\, 5 \times 10^7]$ ($\text{mean } E = 120.04$, $\text{mean } N = 15.63$), the 98 global valleys with $E(n) \le 18$ exhibit divisibility enrichment: $24 \mid n$ (**5.88×**), $60 \mid n$ (**13.47×**), $120 \mid n$ (**24.49×**), $360 \mid n$ (**36.73×**), and $2520 \mid n$ (**205.71×**, $8/98$ vs. $0.039$ expected).
- By contrast, unconstrained minima of $N(n)$ often cheat via shifted LCM multiples such as $n = 360360 + 5 = 360365$ ($N = 3$, $E = 187$) and $n = 18918900 + 5$ ($N = 5$, $E = 427$), dumping one large spike at $k = 5$ to clear adjacent shifts — impossible for any genuine witness ($360360 \mid n$).

### 4.2 300-Sample Benchmark at $10^{23}$ with Explicit Modulus Costs ([`lcm_search_all.txt`](lcm_search_all.txt))
Exact evaluation ($B = 65521$ sieve + Pollard-rho factorization through $k \le 650{,}000$) on 300 independent samples per family in $[10^{23}, 2 \cdot 10^{23}]$ (consecutive multiples for $\operatorname{lcm}(1..49)$):

| Family (300 samples each) | $\log M$ | $\log M / \log(10^{23})$ | Mean $N(n) \pm \text{SE}$ | $[\min N, \max N]$ | Mean $E(n) \pm \text{SE}$ | $\min E$ |
|---|---:|---:|---:|---|---:|---:|
| Uniform $n \in [10^{23}, 2\cdot 10^{23}]$ | $0.00$ | $0.000$ | $51.44 \pm 0.25$ | $[39, 62]$ | $2374.3 \pm 172.9$ | $281$ |
| Fixed $360360 \mid n$ | $12.79$ | $0.242$ | $52.16 \pm 0.26$ | $[41, 66]$ | $1705.2 \pm 79.1$ | $324$ |
| $\operatorname{lcm}(1..31) \mid n$ | $29.61$ | $0.559$ | $46.62 \pm 0.27$ | $[35, 60]$ | $822.3 \pm 41.0$ | $171$ |
| $\operatorname{lcm}(1..43) \mid n$ | $43.69$ | $0.825$ | $42.36 \pm 0.25$ | $[30, 54]$ | $627.9 \pm 27.8$ | $108$ |
| $\operatorname{lcm}(1..49) \mid n$ ($\ge 1.02\cdot 10^{23}$) | $49.49$ | $0.934$ | $43.02 \pm 0.28$ | $[30, 61]$ | $642.9 \pm 37.1$ | $178$ |

As reconciled in §3.2, $\log M$ dominates the violation reduction at $10^{23}$; however, as a fixed-budget search heuristic, $\operatorname{lcm}(1..43) \mid n$ drops mean $N$ by $-9.80 \pm 0.36$ ($>27\sigma$) and cuts mean $E$ by $3.78\times$.

### 4.3 Multi-Shift Optimization and Lucas-Certified Record Above $10^{22}$ ([`run_experiments.cpp`](run_experiments.cpp), [`cert_31622.json`](cert_31622.json))
Using a 16-core multi-shift penalty sieve on `safe_primorial(37)` $= 2^5 \cdot 3^3 \cdot 5^2 \cdot 7^2 \cdot \prod_{11 \le p \le 37} p = 37{,}400{,}520{,}199{,}442{,}400$ ($\log M = 38.16$), scanning $2 \times 10^6$ multipliers $t \in [267{,}376,\, 2{,}267{,}376)$ ($n \in [1.00 \cdot 10^{22},\, 8.48 \cdot 10^{22}]$) across the 96 tightest shifts $k \in [1, 500]$ for primes $37 < p \le 1200$ and evaluating the top 1,500 candidates, we obtained:
\[
n^* = 845{,}509 \cdot 37{,}400{,}520{,}199{,}442{,}400 = \mathbf{31{,}622{,}476{,}433{,}310{,}344{,}181{,}600}.
\]
Independent replay via `python3 research/construction/whole.py --check research/dialectic/cert_31622.json` certifies every shift $1 \le k < n^*$ rigorously (using global divisor ceiling $\max_{m \le n^*} \tau(m) = 688{,}128$, $B = 65{,}521$, and 114 complete Lucas-certified rough factorizations):

- **Exact violation count:** $N(n^*) = \mathbf{22}$ (compared to minimum $N = 32$ across the 94 candidates from $10^{12}$ structured tests in `research/construction/README.md`, and $N = 35$ on the 14-prime candidate `77733076741658784646200`).
- **Exact maximum excess:** $E(n^*) = \mathbf{64}$ at $k = 160$ ($\tau(n^* - 160) = 224$) — a **$4.03\times$ improvement** over the prior minimum $E = 258$.
- **All 22 violating $(k, \tau(n^* - k))$ pairs:**
  `(2,16), (3,8), (4,12), (5,16), (8,16), (9,12), (10,16), (12,24), (16,20), (20,48), (26,64), (30,64), (38,64), (42,64), (45,48), (48,80), (56,64), (88,96), (90,96), (95,128), (160,224), (252,288)`.
- **Structural breakdown:** Only **12** violations lie outside the 14 compulsory shifts $K_{14}$; **$k = 1, 6, 7, 11, 13, 14, 15, 17, 18, 19, 21, 22, 23, 24, 120$ all pass** ($\tau(n^* - 21) = 16 \le 23$, $\tau(n^* - 120) = 64 \le 122$); and **every shift $253 \le k < n^*$ passes**!
- *(Additional run diagnostics: `safe_primorial(41)` produced $n = 826{,}279{,}482{,}424{,}266{,}495{,}424{,}800$ with $N = 25$ and $n = 486{,}772{,}333{,}259{,}207{,}167{,}972{,}800$ with $N = 31, E = 108$; a hybrid $K_{14} + K_{\mathrm{extra}}$ bitmask sieve over $6 \times 10^8$ multipliers of `safe_primorial(37)` in [`hybrid_opt.cpp`](hybrid_opt.cpp) found $n = 1{,}572{,}824{,}047{,}824{,}937{,}749{,}441{,}600$ passing 9 of 14 compulsory primes, all shifts $1 \le k \le 7$, and $k = 21$ with $N = 35, E = 383$. Note also that a CRT 14-prime hunt over $1.46 \times 10^9$ points at $n \le 1.58 \times 10^{17}$ yielded zero 14-prime hits, consistent with Hardy–Littlewood predicting $< 1$ total 14-prime tuple in $[1, 10^{19}]$.)*

---

## 5. Decisive Direction for the Next Proof Attempt and Falsification Criteria

The dialectic has now mapped the exact mathematical frontier on **both** sides:
- **Blocked nonexistence routes:** Fixed-prime sieves (`obstruction.md`), linear-cutoff sieves (`dynamic.md`), subexponential smooth sieves up to $\exp((\log X)^{0.2507 - \varepsilon})$ (`large-primes.tex`), fixed-shift local congruences including 21 and 120 (`frontier/README.md` + `obstruction.md` §3.2), AND the calibrated independent-prime model up to $X^{0.7577}$ on $M \mid n$ (Theorem 1 above, all shifts $k \ge 1$).
- **Open arithmetic step.** The independent-prime model supplies a survival bound. Applying it to integers would require information on simultaneous primality at the small shifts and on the remaining shifts conditional on that rare event. The progression in §4 of the opposing report contains $X^{1-o(1)}$ integers with a tail violation.

### Two Decisive Next Research Directions (with Explicit Disproof Criteria)

1. **Test the Size-Constrained ("Dickman-Hyperbola") Model on $M \mid n$ (Deciding the True Heuristic Sign of #647):**
   - **Goal:** Replace the unconstrained Bernoulli product $\mathcal{P}_{e^{-\gamma}}$ on bulk shifts $k \approx L^{1.386}$ with an exact **size-constrained random-factorization model** (e.g., independent Poisson–Dirichlet / Billingsley–Buchstab factorizations of $u_k \approx X/(k)_{\le y}$ conditioned on $P^-(u_k) > y$, which simultaneously reproduces the exact Selberg–Delange moments $C_s / \Gamma(2^s)$, the $27.735\%$ large-prime mass $> X^{e^{-\gamma}}$, and $u_k > 1$ everywhere), and compute its exact survival exponent $\kappa_{\mathrm{SC}}$ on $M \mid n$ ($M = X^{o(1)}$).
   - **What would disprove the constructive thesis at the heuristic level:** Proving that the size-constrained survival cost satisfies $\kappa_{\mathrm{SC}} > 1$ (so even on $M \mid n$, the expected witness count under the true size-constrained model is $o(1)$!). Conversely, proving $\kappa_{\mathrm{SC}} < 1$ would confirm that the Dickman phase transition survives the Selberg–Delange size constraint and makes $C(\infty) = \infty$ the correct heuristic prediction.

2. **Unconditional Analytic Frontier (Breaking the $\exp(-c\sqrt{L/\log L})$ Barrier or Lowering $\liminf E(n)$):**
   - **For nonexistence:** Any unconditional proof must go strictly past $\exp(L^{0.2507})$ (`large-primes.tex`) AND strictly past the independent-prime model up to $X^{0.7577}$ (Theorem 1). The concrete next milestone is to break `obstruction.md` Theorem 1's $\exp(-c\sqrt{L/\log L})$ uniform counting bound by replacing Bonferroni/CRT with a **large-sieve or dispersion method** (aiming for $\exp(-c L^{1/2 + \varepsilon})$ or $X^{-c}$), or to prove a conditional-on-good-prefix upper bound showing that the $X^{1-o(1)}$ tail-failure set $n \equiv K + 1 \pmod{d_y^*(K)}$ (and its analogues) actually absorbs all good prefixes.
   - **For existence / small excess:** Prove unconditionally that $\liminf_{n \to \infty} \frac{\log E(n)}{\log\log n} < \alpha_{\mathrm{typ}} = 2.988206\ldots$ (improving on the density-one typical excess via a constructive progression or sieve), or establish a conditional construction under Hardy–Littlewood / Elliott–Halberstam achieving a growing passing window $K(X) \gg \exp(c\sqrt{\log X})$.
   - **What would disprove either direction:** Finding a witness $n > 24$ (verified by `whole.py`) disproves nonexistence immediately; proving $\liminf_{n \to \infty} E(n) > 2$ (or proving $E(n) \to \infty$ unconditionally) disproves the constructive thesis.

---

## 6. Reproducibility
From the workspace root:
```sh
# 1. Replay the Lucas-certified record witness n* = 31622476433310344181600 (N=22, E=64)
python3 research/construction/whole.py --check research/dialectic/cert_31622.json

# 2. Replay the exact E(n) recurrence-minima survey through 5e7
clang++ -O3 -std=c++17 research/dialectic/e_minima.cpp -o research/dialectic/e_minima
./research/dialectic/e_minima

# 3. Replay the 300-sample benchmark at 1e23 and multi-shift optimizer above 1e22
clang++ -O3 -std=c++17 -pthread -I/opt/homebrew/opt/gmp/include research/dialectic/run_experiments.cpp \
  -L/opt/homebrew/opt/gmp/lib -lgmp -o research/dialectic/run_experiments
./research/dialectic/run_experiments

# 4. Replay the opposing Neon's independent verification suite
python3 research/dialectic/verify_obstruction.py
```
