# Analytic Positive Localization of $s(D)$: Spectral & Pointwise Sieve Obstructions Below $e\log 2$, Exact $B_D$ Retention Law, Sub-Power $s(D)$ Record, and Consecutive Genuine Passing Windows

**Scope & honest status.** This note attacks the positive-side localization barrier for Erdős–Selfridge Problem #647 ($H_2$: $\exists\, n > 24$ such that $\tau(n - k) \le k + 2$ for all $1 \le k < n$) around the critical exponent $b := e\log 2 = 1.884169385\ldots$ of [`multiscale.md`](../../second/transfer-improvement/multiscale.md). **No proof of $H_2$ and no breaking of the $\beta = e\log 2$ exponent for $s(D)$ is claimed.** Instead, we establish **five sharp results** that simultaneously close the main non-Bonferroni/sieve routes below $e\log 2$, prove the exact invariance of $e\log 2$ for the true size-truncated count $B_D(n - k)$, sharpen the unconditional upper bound on $s(D)$ past $+\varepsilon$ down to an explicit sub-power factor at the exact exponent $e\log 2$, and map the complete unconditional phase diagram of consecutive genuine passing windows across $[1, (\log X)^3]$:

| Result | Classification | Headline statement |
| :--- | :--- | :--- |
| **Theorem 1** (§1) | **UNCONDITIONAL OBSTRUCTION** | **Spectral / Sum-of-Squares Obstruction below $e\log 2$:** For every $0 < \beta < e\log 2$ (including polynomial / witness height $\beta = 1$) and every fixed $C > 0$, every nonzero sum of squares $W = \sum_\alpha h_\alpha^2$ with $h_\alpha \in \mathcal{H}_Q$ ($Q = \exp(C L^\beta) = X^C$, arbitrary prime-power congruences $\le X^C$) satisfies $\mathbb{E}_*[W Z_D]/\mathbb{E}_*[W] \ge L^{\theta(\beta)} \to \infty$ and $\mathbb{E}_*[W\mathbf{1}_{Z_D = 0}]/\mathbb{E}_*[W] \ll L^{-\eta} \to 0$ for the **exact** complete-divisor failure count $Z_D$. Corollaries force $\ge (\sqrt{\delta} - o(1))$ of the $L^2$-norm of any certifying weight $h$ strictly above $X^C$ and variance ratio $\mathbb{E}_*[W^2]/\mathbb{E}_*[W]^2 \ge \delta^2 \exp(L^{\theta(\beta)})$ (ruling out Selberg/Maynard–Tao quadratic sieves, weighted Turán elimination, and bulk-dispersion transfers like [`dispersion/ordered.md`](../../second/dispersion/ordered.md)). |
| **Theorem 2** (§2) | **UNCONDITIONAL OBSTRUCTION** | **Pointwise Lower-Sieve Obstruction on $\mathbb{Z}/P_D\mathbb{Z}$:** Via an exact non-identical subset-difference perturbation $\mathbb{Q}(B)$ on an isolated top prime shell $\mathcal{P}_{\mathrm{top}} = (D^{\delta/\eta}, D^\delta]$, there exists a probability measure $\nu$ on the **actual** finite ring $\mathbb{Z}/P_D\mathbb{Z}$ matching $\mathbb{P}_*$ **identically** on every congruence of modulus $q \le Q = X^C$ while assigning $\nu(Z_D = 0) \le \mathbb{P}_*(Z_D = 0)^{u/\log 2 - o(1)}$ ($u = \max(\beta, 2\log 2) \implies u/\log 2 \ge 2$). By LP duality, **every** signed pointwise lower-bound sieve $P \in \mathcal{H}_Q$ ($P \le \mathbf{1}_{Z_D = 0}$ on $\mathbb{Z}/P_D\mathbb{Z}$: Brun, Bonferroni, Rosser–Iwaniec, combinatorial) satisfies $\mathbb{E}_*[P] \le \mathbb{P}_*(Z_D = 0)^{u/\log 2 - o(1)} = o(\mathbb{P}_*(Z_D = 0))$. |
| **Theorem 3** (§3) | **UNCONDITIONAL THEOREM & NEW $s(D)$ RECORD** | **Exact $B_D$ Invariance, Poisson–Dirichlet Retention Law $\Psi(r)$, & Sub-Power $s(D)$ Record:** (1) Keeping exact size truncation $d \le D$, arbitrary measurable roughness schedules $A_u \subseteq [0, 1]$, and arbitrary shifted base classes $a \bmod Q_0$ ($\log Q_0 = O(L^\beta)$) leaves the saddle exponent $e\log 2$ **strictly invariant**. (2) The exact asymptotic fraction of smooth-part failures retained by $2 B_D(n - k) > k + 2$ at scale $r = u/(t\log 2) = 2^s$ is $\Psi(r) = \mathbb{E}[F(\Pi_r)^s]$ (with exact closed forms $\Psi(2) = e^{-\gamma} = \kappa/c_0$, $\Psi(4) = e^{-3\gamma}/3$, and $\Psi(e) = 0.2884 \pm 0.0026$, $\approx 5.9\times$ larger than `complete-saddle.md`'s product-only $G_e(1) = 0.04887$, plus exact piecewise-linear $\theta_0$-oscillation $\Psi(r; \theta_0)$). (3) Dyadic Hölder-optimized roughness blocks with $D_{j_0} = 2K$ and subpolynomial two-tier slack eliminate $+\varepsilon$ from [`multiscale.md`](../../second/transfer-improvement/multiscale.md) Eq. (2), proving unconditionally $s(D) \le \exp\bigl((\log D)^{e\log 2}\exp(\frac{C\log\log D}{\log\log\log D})\bigr)$ for every $C > (e\log 2 - 1)\log 2 = 0.612860\ldots$. |
| **Theorem 4** (§4) | **UNCONDITIONAL THEOREM** | **Complete Phase Diagram of Consecutive Genuine Passing Windows in $[1, (\log X)^3]$:** Resolving and extending the Astra lead ([`critical-window.md`](../../second/transfer-improvement/critical-window.md)) across all $u \in (0, \alpha]$ ($\alpha = 2.988206\ldots$): on $X^{1-o(1)}$ endpoints, any prescribed interval $I \subset [V^u, 2V^u]$ of length $V^{\frac{u}{e\log 2} - \varepsilon}$ ($0 < u < e\log 2$, using optimal-cutoff roughness $D_I = \exp(V^{1 - u/(e\log 2) + \varepsilon/2})$) or $c(u) V^{I_{\mathrm{Pois}}(u/\log 2)}\sqrt{U}$ ($e\log 2 \le u < \alpha$) passes **true** $4\tau(n - k) \le k + 2$ simultaneously with the 14-shift power cutoffs and far tail. At $k \asymp \log X$ ($u = 1$), this strictly improves [`fourteen-power.md`](../../second/transfer-improvement/fourteen-power.md)'s $V^{0.46}$ to **$V^{0.530738 - \varepsilon}$** (crossing $V^{1/2}$). Also shows why $\eta^*(u) < u$ on $(0, \alpha)$ and the $2(1 - e^{-1}) = 1.264 > 1$ divisor-truncation barrier prevent consecutive windows from localizing $s(D)$. |
| **Proposition 5** (§5) | **CONDITIONAL REDUCTION** | **Sequential Physical-Harris Reduction for $H_2$:** On the physical dyadic interval $I_D = (D^2/2, D^2]$ (every $n \in I_D \cap S(D)$ is a genuine $H_2$ witness), controlling the sequential physical conditional failure hazard within any fixed multiplicative factor $\alpha < 1/\kappa = 1.349525\ldots$ of the independent-model Harris bound proves $|I_D \cap S(D)| \ge D^{2 - 2\alpha\kappa - o(1)} \to \infty$ (solving #647). |

All constants, multi-shell margins, Charlier Jacobi spectra, exact $2^{12}$-state subset perturbations (to $4.44\times 10^{-16}$), closed-form/Monte Carlo Poisson–Dirichlet integrals, and phase-diagram bounds are independently verified single-threaded in [`verify_positive.py`](verify_positive.py) (recorded output in [`verify_positive.txt`](verify_positive.txt)).

---

## Notation and Setup

Let $D \to \infty$, $L := \log D$, $\ell := \log L$, $b := e\log 2 = 1.884169385364\ldots$, and $s_{\mathrm{crit}} := 1/\log 2 = 1.442695040889\ldots$. Write $I_{\mathrm{Pois}}(r) := r\log r - r + 1$ for $r > 0$ (note $I_{\mathrm{Pois}}(e) = 1$ and $I_{\mathrm{Pois}}(r) < 1 \iff r < e$). As in [`full-divisor-period.md`](../../second/full-divisor-period.md), $P_D := \operatorname{lcm}(1, \dots, D) = \prod_{p \le D} p^{e_p}$ ($e_p := \lfloor L/\log p \rfloor$), $B_D(m) := \#\{1 \le d \le D : d \mid m\}$, $C_D(m) := 2 B_D(m) - \mathbf{1}_{m \equiv D^2 \pmod{P_D}}$, $S(D) := \{r \bmod P_D : \forall k \ge 1,\; C_D(r - k) \le k + 2\}$, and $s(D) := \min\{r > 0 : r \bmod P_D \in S(D)\}$.

Let $\Omega := \mathbb{Z}/P_D\mathbb{Z} \cong \prod_{p \le D}(\mathbb{Z}/p^{e_p}\mathbb{Z})$ carry the uniform product measure $\mathbb{P}_*$ (expectation $\mathbb{E}_*$). For any $Q \ge 1$, let $\mathcal{H}_Q \subseteq L^2(\Omega, \mathbb{P}_*)$ be the linear span of **all** congruence indicators $\mathbf{1}_{n \equiv r \pmod q}$ with $q \mid P_D$ and $q \le Q$. Equivalently, decomposing $L^2(\mathbb{Z}/p^{e_p}\mathbb{Z}) = \mathbb{C}\cdot 1 \oplus \bigoplus_{a = 1}^{e_p} V_p^{(a)}$ where $V_p^{(a)}$ is the orthogonal complement of functions periodic modulo $p^{a - 1}$ inside functions periodic modulo $p^a$, we have the exact orthogonal decomposition
$$
\mathcal{H}_Q \;=\; \bigoplus_{\substack{\mathbf{a} \in \prod_{p \le D}\{0, \dots, e_p\} \\ \prod_{p \le D} p^{a_p} \le Q}} \; \bigotimes_{p \le D} V_p^{(a_p)}.
\tag{1}
$$

---

## 1. Theorem 1 (UNCONDITIONAL OBSTRUCTION): Spectral / Sum-of-Squares Rigidity Below $\beta = e\log 2$

Prior obstructions below $e\log 2$ ruled out limited-independence label polynomials ([`multiscale.md`](../../second/transfer-improvement/multiscale.md) lines 140–153), finite-stage slackened smooth-part extensions ([`death-positive/README.md`](../../second/death-positive/README.md) Theorem 3), and single-class total-variation transfer ([`dirichlet-localization/README.md`](../../second/dirichlet-localization/README.md) Theorem 1). None ruled out a **general quadratic / Selberg / Maynard–Tao / entropy-tilted congruence weight** $W = \sum_\alpha h_\alpha^2$ ($h_\alpha \in \mathcal{H}_Q$) exploiting arbitrary prime-level interactions across all shells to reduce the exact complete-divisor failure count $Z_D$. Theorem 1 closes this entire class unconditionally — even if dispersion gave zero-error CRT transfer up to $Q = X^C$ for an arbitrarily large fixed constant $C > 0$.

**Theorem 1 (Spectral / Sum-of-Squares Obstruction Below $e\log 2$).**
*Fix any $0 < \beta < e\log 2$, any $C > 0$, and any $\varepsilon > 0$. Set $Q := \exp(C L^\beta)$ ($= X^C$ at $\log X = L^\beta$), $u := \max(\beta, 2\log 2) \in [2\log 2, e\log 2)$, $I_u := [L^u, 2 L^u] \cap \mathbb{Z}$, and*
$$
Z_D(n) \;:=\; \#\bigl\{k \in I_u : C_D(n - k) > k + 2\bigr\}.
$$
*Put $\theta(\beta) := u - I_{\mathrm{Pois}}(u / \log 2) - \varepsilon > 0$ (so $\theta(\beta) = 1 - \varepsilon$ for $0 < \beta \le 2\log 2$, and $\theta(\beta) = \beta - I_{\mathrm{Pois}}(\beta/\log 2) - \varepsilon > \beta - 1$ for $2\log 2 < \beta < e\log 2$). Then there exists an explicit $\eta = \eta(\beta, \varepsilon) > 0$ such that for all sufficiently large $D$ and **every** nonzero sum of squares $W = \sum_{\alpha} h_\alpha^2$ with $h_\alpha \in \mathcal{H}_Q$:*
1. *(Failure-count rigidity)* $\displaystyle \frac{\mathbb{E}_*[W \cdot Z_D]}{\mathbb{E}_*[W]} \;\ge\; L^{\theta(\beta)} \;\longrightarrow\; \infty$.
2. *(Vanishing survivor mass)* $\displaystyle \frac{\mathbb{E}_*[W \cdot \mathbf{1}_{Z_D = 0}]}{\mathbb{E}_*[W]} \;\ll_{\beta, C, \varepsilon}\; L^{-\eta} \;\longrightarrow\; 0$.
3. *(Concentration of the balanced sub-count)* *There is a balanced complete-divisor sub-count $0 \le Z^{\mathrm{bal}} \le Z_D$ with $\mu := \mathbb{E}_*[Z^{\mathrm{bal}}] \ge L^{\theta(\beta)}$ such that under $d\nu := W\,d\mathbb{P}_*/\mathbb{E}_*[W]$, $\mathbb{E}_\nu[Z^{\mathrm{bal}}] = (1 + O(L^{-\eta}))\mu$ and $\nu(|Z^{\mathrm{bal}} - \mu| > \delta \mu) \ll_\delta L^{-\eta/2}$ for every fixed $\delta > 0$.*

**Corollary 1.1 (Super-Height $L^2$-Energy Localization).** *Let $0 < \beta < e\log 2$, $C > 0$, $Q = \exp(C L^\beta) = X^C$, and let $h \in L^2(\Omega, \mathbb{P}_*)$ be **any** weight certifying $\mathbb{E}_*[h^2 Z_D] \le (1 - \delta)\mathbb{E}_*[h^2]$ (for some $\delta \in (0, 1]$). Writing $h = h_{\le Q} + h_{> Q}$ with $h_{\le Q} \in \mathcal{H}_Q$ and $h_{> Q} \in \mathcal{H}_Q^\perp$, we have*
$$
\|h_{> Q}\|_2 \;\ge\; \bigl(\sqrt{\delta} - O(L^{-\eta/2})\bigr)\|h\|_2.
$$
*In particular, as $\delta \to 1$, $\|h_{\le Q}\|_2 / \|h\|_2 \to 0$: essentially $100\%$ of the $L^2$-energy of any successful quadratic weight lives strictly on moduli exceeding $X^C$.*

**Corollary 1.2 (Dispersion / Second-Moment Separation from `dispersion/ordered.md`).** *Any nonnegative weight $W \ge 0$ on $\Omega$ satisfying $\mathbb{E}_*[W Z_D] \le (1 - \delta)\mathbb{E}_*[W]$ must satisfy*
$$
\frac{\mathbb{E}_*[W^2]}{\mathbb{E}_*[W]^2} \;\ge\; \frac{\delta^2}{\mathbb{P}_*(Z_D = 0)} \;\ge\; \delta^2 \exp\bigl(L^{\theta(\beta)}\bigr).
$$
*In particular, no bulk-concentrated signed-average polynomial with $\mathbb{E}_*[Y^t] = 1 + o(1)$ and $\operatorname{Var}_*(Y) \ll t^{-2}$ (the mechanism enabling super-height cancellation in [`dispersion/ordered.md`](../../second/dispersion/ordered.md)) can certify $\{Z_D = 0\}$.*

### Proof of Theorem 1 and Corollaries 1.1–1.2

By linearity in $W = \sum_\alpha h_\alpha^2$, it suffices to prove all three assertions for a single $h \in \mathcal{H}_Q$ normalized to $\|h\|_2^2 = \mathbb{E}_*[h^2] = 1$.

**Step 1 (Log-weighted Efron–Stein Dirichlet form).** Expand $h = \sum_{q(\mathbf{a}) \le Q} h_{\mathbf{a}}$ in the orthogonal decomposition (1), where $q(\mathbf{a}) := \prod_{p \le D} p^{a_p}$. For each prime $p \le D$, set
$$
a_p := \mathbb{E}_*\bigl[h \;\big|\; \sigma(X_q : q \ne p)\bigr], \qquad g_p := h - a_p = \sum_{\mathbf{a} : a_p \ge 1} h_{\mathbf{a}}, \qquad E_p(h) := \mathbb{E}_*[g_p^2] = \sum_{\mathbf{a} : a_p \ge 1} \|h_{\mathbf{a}}\|_2^2.
$$
Summing $(\log p)\, E_p(h)$ over all primes $p \le D$ gives the exact energy bound
$$
\sum_{p \le D} (\log p)\, E_p(h)
\;=\; \sum_{q(\mathbf{a}) \le Q} \|h_{\mathbf{a}}\|_2^2 \sum_{p : a_p \ge 1} \log p
\;\le\; \sum_{q(\mathbf{a}) \le Q} \|h_{\mathbf{a}}\|_2^2 \log q(\mathbf{a})
\;\le\; (\log Q)\,\|h\|_2^2 \;=\; C L^\beta.
\tag{2}
$$

**Step 2 (Balanced multi-shell complete-divisor sub-event $Z^{\mathrm{bal}}$).** Because $u < e\log 2$ strictly, choose small fixed $\lambda_0, \varepsilon_1 > 0$ such that
$$
r' \;:=\; \frac{u}{(1 - \lambda_0 - \varepsilon_1)\log 2} \;<\; e,
\qquad
I_* \;:=\; I_{\mathrm{Pois}}(r') \;<\; 1,
$$
and such that $u - (1 - \lambda_0 - \varepsilon_1) I_* > \theta(\beta) + \varepsilon/2$. Choose a fixed integer $m \ge 1$ large enough that $\Delta := (1 - \lambda_0 - \varepsilon_1)/m < \lambda_0 / 4$. Put $\lambda_i := \lambda_0 + i\Delta$ ($0 \le i \le m$, so $\lambda_m = 1 - \varepsilon_1$), define the disjoint prime shells
$$
\mathcal{Q}_i \;:=\; \bigl\{p \text{ prime} : \exp(L^{\lambda_{i - 1}}) < p \le \exp(L^{\lambda_i})\bigr\} \qquad (1 \le i \le m),
$$
and set $d_i := \lceil r'\Delta \log L \rceil + 1$. For each $k \in I_u$, define
$$
Y_k^{\mathrm{bal}}(n) \;:=\; \prod_{i = 1}^{m} \mathbf{1}\bigl\{\omega_{\mathcal{Q}_i}(n - k) \ge d_i\bigr\}, \qquad Z^{\mathrm{bal}}(n) \;:=\; \sum_{k \in I_u} Y_k^{\mathrm{bal}}(n).
$$
Whenever $Y_k^{\mathrm{bal}}(n) = 1$, $n - k$ is divisible by at least $J := \sum_{i = 1}^m d_i \ge \frac{u}{\log 2}\log L + m$ distinct primes from $\bigcup_{i = 1}^m \mathcal{Q}_i$, all at most $\exp(L^{1 - \varepsilon_1})$. Their total product is at most $\exp(J L^{1 - \varepsilon_1}) = \exp(O(L^{1 - \varepsilon_1}\log L)) \le D$ for all large $D$. Hence all $2^J$ squarefree products of these $J$ primes are divisors $\le D$ of $n - k$, giving $C_D(n - k) \ge 2\cdot 2^J - 1 \ge 2^{m + 1} L^u - 1 > 2 L^u + 2 \ge k + 2$ regardless of the primes $\le \exp(L^{\lambda_0})$ or $> \exp(L^{1 - \varepsilon_1})$. Thus $0 \le Z^{\mathrm{bal}} \le Z_D$ pointwise on $\Omega$.

By Mertens' theorem, each shell has harmonic sum $\Lambda_i := \sum_{p \in \mathcal{Q}_i} 1/p = \Delta\log L + O(L^{-\lambda_0})$. Because $\min \mathcal{Q}_i > \exp(L^{\lambda_0})$, repeated-draw collision probability is $O(d_i^2 \exp(-L^{\lambda_0})) = o(1)$, and Stirling's formula plus exponential Markov at $e^t = r'$ gives uniformly for $1 \le i \le m$ and every $k \in I_u$:
$$
p_i \;:=\; \mathbb{P}_*\bigl(\omega_{\mathcal{Q}_i}(n - k) \ge d_i\bigr) \;=\; L^{-\Delta I_* + o(1)},
\qquad
\mu \;:=\; \mathbb{E}_*[Z^{\mathrm{bal}}] \;=\; |I_u|\prod_{i = 1}^m p_i \;=\; L^{u - m\Delta I_* + o(1)} \;\ge\; L^{\theta(\beta) + \varepsilon/3}.
\tag{3}
$$

**Step 3 (Small-to-large Doob martingale and two-sided Gronwall bound).** Enumerate the primes of $\bigcup_{i = 1}^m \mathcal{Q}_i$ in strictly increasing order $p_1 < p_2 < \dots < p_N$ (so $\mathcal{Q}_1$ is revealed first, then $\mathcal{Q}_2$, $\dots$, then $\mathcal{Q}_m$). Let $\mathcal{F}_t := \sigma(X_{p_1}, \dots, X_{p_t})$ ($0 \le t \le N$), $Z_t := \mathbb{E}_*[Z^{\mathrm{bal}} \mid \mathcal{F}_t]$, and $\Delta_t Z := Z_t - Z_{t - 1}$. Let $t_i$ be the index of the last prime in $\mathcal{Q}_i$ ($t_0 := 0$, $t_m = N$), and put $u_i := \mathbb{E}_*[h^2 Z_{t_i}]$ (so $u_0 = \mu$ and $u_m = \mathbb{E}_*[h^2 Z^{\mathrm{bal}}]$).

For every $t \in (t_{i - 1}, t_i]$ (so $p_t \in \mathcal{Q}_i$), $\Delta_t Z$ is $\mathcal{F}_t$-measurable and satisfies $\mathbb{E}_*[\Delta_t Z \mid \sigma(X_q : q \ne p_t)] = \mathbb{E}_*[\Delta_t Z \mid \mathcal{F}_{t - 1}] = 0$ by prime independence. Writing $h = a_{p_t} + g_{p_t}$, we have $\mathbb{E}_*[a_{p_t}^2 \Delta_t Z] = 0$, hence the exact identity
$$
\mathbb{E}_*[h^2 \Delta_t Z] \;=\; 2\,\mathbb{E}_*[a_{p_t} g_{p_t}\,\Delta_t Z] \;+\; \mathbb{E}_*[g_{p_t}^2\,\Delta_t Z].
\tag{4}
$$
Define $T_{< i}(k) := \prod_{s = 1}^{i - 1} \mathbf{1}\{\omega_{\mathcal{Q}_s}(n - k) \ge d_s\} \in \{0, 1\}$, $P_{> i} := \prod_{s = i + 1}^{m} p_s = L^{-(m - i)\Delta I_* + o(1)}$, and
$$
\delta_{t, k}^{(i)} \;:=\; \mathbb{P}_*\bigl(\omega_{\mathcal{Q}_i}(n - k) \ge d_i \mid \mathcal{F}_{t - 1},\, p_t \mid n - k\bigr) \;-\; \mathbb{P}_*\bigl(\omega_{\mathcal{Q}_i}(n - k) \ge d_i \mid \mathcal{F}_{t - 1},\, p_t \nmid n - k\bigr) \;\in\; [0, 1].
$$
By independence across shells, $Z_{t_{i - 1}} = p_i P_{> i} \sum_{k \in I_u} T_{< i}(k)$ and
$$
\Delta_t Z \;=\; \sum_{k \in I_u} c_{t, k}\!\left(\mathbf{1}_{p_t \mid n - k} - \frac{1}{p_t}\right),
\qquad
c_{t, k} \;:=\; T_{< i}(k)\, P_{> i}\, \delta_{t, k}^{(i)} \;\in\; \bigl[0,\, T_{< i}(k) P_{> i}\bigr].
$$
Because $p_t > \exp(L^{\lambda_0}) > 2 L^u \ge \max I_u - \min I_u$, the events $\{p_t \mid n - k\}$ ($k \in I_u$) are pairwise disjoint. Therefore, pointwise everywhere:
1. $-\frac{|I_u|}{p_t} \le \Delta_t Z \le P_{> i}$.
2. $\mathbb{E}_*[(\Delta_t Z)^2 \mid \sigma(X_q : q \ne p_t)] \le \frac{1}{p_t}\sum_{k \in I_u} c_{t, k}^2 \le \frac{P_{> i}^2}{p_t}\sum_{k \in I_u} T_{< i}(k) = \frac{P_{> i}}{p_t p_i}\, Z_{t_{i - 1}}$.

Since $Z_{t_{i - 1}}$ is $\mathcal{F}_{t_{i - 1}}$-measurable and $\mathcal{F}_{t_{i - 1}} \subseteq \sigma(X_q : q \ne p_t)$, conditional Jensen's inequality gives $\mathbb{E}_*[a_{p_t}^2 \mid \mathcal{F}_{t_{i - 1}}] \le \mathbb{E}_*[h^2 \mid \mathcal{F}_{t_{i - 1}}]$, whence
$$
\mathbb{E}_*\bigl[a_{p_t}^2 (\Delta_t Z)^2\bigr] \;\le\; \frac{P_{> i}}{p_t p_i}\, \mathbb{E}_*[h^2 Z_{t_{i - 1}}] \;=\; \frac{P_{> i}}{p_t p_i}\, u_{i - 1}.
$$
Applying Cauchy–Schwarz to (4) and summing over $p_t \in \mathcal{Q}_i$ via (2):
$$
\left|\sum_{p_t \in \mathcal{Q}_i} 2\,\mathbb{E}_*[a_{p_t} g_{p_t} \Delta_t Z]\right|
\;\le\; 2\sqrt{u_{i - 1}} \sqrt{\sum_{p \in \mathcal{Q}_i} (\log p) E_p(h)} \sqrt{\frac{P_{> i}}{p_i}\sum_{p \in \mathcal{Q}_i}\frac{1}{p\log p}}
\;\le\; 2\eta_i \sqrt{u_{i - 1}},
\tag{5}
$$
where $\eta_i := \sqrt{(\log Q)\,\frac{P_{> i}}{p_i}\sum_{p \in \mathcal{Q}_i}\frac{1}{p\log p}}$. Meanwhile, the second term in (4) obeys
$$
-\varepsilon_i^- \;:=\; -\frac{|I_u|\log Q}{\min_{p \in \mathcal{Q}_i}(p\log p)}
\;\le\; \sum_{p_t \in \mathcal{Q}_i} \mathbb{E}_*[g_{p_t}^2 \Delta_t Z]
\;\le\; P_{> i}\frac{\log Q}{L^{\lambda_{i - 1}}} \;=:\; \varepsilon_i^+.
$$
By PNT, $\sum_{p \in \mathcal{Q}_i} \frac{1}{p\log p} = (1 + o(1)) L^{-\lambda_{i - 1}}$, while $\log Q = C L^\beta$, $P_{> i}/p_i = L^{-(m - i - 1)\Delta I_* + o(1)}$, and $\mu = L^{u - m\Delta I_* + o(1)}$. Comparing exponents for every $1 \le i \le m$:
$$
\log_L\!\left(\frac{\mu}{\eta_i^2}\right)
\;=\; (u - \beta) + \lambda_{i - 1} - (i + 1)\Delta I_* + o(1)
\;=\; (u - \beta) + \lambda_0 - 2\Delta I_* + (i - 1)\Delta(1 - I_*) + o(1)
\;\ge\; \frac{\lambda_0}{2} + o(1),
\tag{6}
$$
because $u \ge \beta$, $1 - I_* > 0$, and $\Delta < \lambda_0 / 4$! Likewise, $\log_L(\mu / \varepsilon_i^+) = (u - \beta) + \lambda_0 - \Delta I_* + (i - 1)\Delta(1 - I_*) + o(1) \ge \frac{3}{4}\lambda_0 + o(1)$, and $\varepsilon_i^- = O(\exp(-L^{\lambda_0}/2))$.

From $u_i \ge u_{i - 1} - 2\eta_i\sqrt{u_{i - 1}} - \varepsilon_i^-$ we add $\varepsilon_i^- + \eta_i^2$ to get $u_i + \varepsilon_i^- + \eta_i^2 \ge (\sqrt{u_{i - 1}} - \eta_i)^2$, hence $\sqrt{u_i} \ge \sqrt{u_{i - 1}} - 2\eta_i - \sqrt{\varepsilon_i^-}$. Similarly, $u_i \le u_{i - 1} + 2\eta_i\sqrt{u_{i - 1}} + \varepsilon_i^+$ gives $\sqrt{u_i} \le \sqrt{u_{i - 1}} + \eta_i + \sqrt{\varepsilon_i^+}$. Summing over $i = 1, \dots, m$ (with fixed $m$) yields the two-sided rigidity bound
$$
\bigl|\sqrt{u_i} - \sqrt{\mu}\bigr| \;\le\; \sum_{j = 1}^m \bigl(2\eta_j + \sqrt{\varepsilon_j^-} + \sqrt{\varepsilon_j^+}\bigr) \;\ll\; L^{-\lambda_0/4 + o(1)}\sqrt{\mu}
\qquad (0 \le i \le m).
\tag{7}
$$
In particular, $\mathbb{E}_*[h^2 Z_D] \ge u_m = (1 + O(L^{-\lambda_0/4 + o(1)}))\mu \ge L^{\theta(\beta)}$, proving Part 1.

**Step 4 (Exponential-tilt martingale for Part 2 & concentration).** Let $\alpha > 0$ and put $F := e^{-\alpha Z^{\mathrm{bal}}}$, $F_t := \mathbb{E}_*[F \mid \mathcal{F}_t]$, $\Delta_t F := F_t - F_{t - 1}$, and $v_i := \mathbb{E}_*[h^2 F_{t_i}]$. For $p_t \in \mathcal{Q}_i$, let $E_0 := \{\forall k \in I_u,\; p_t \nmid n - k\}$, $f_0 := \mathbb{E}_*[F \mid \mathcal{F}_{t - 1}, E_0]$, and $f_k := \mathbb{E}_*[F \mid \mathcal{F}_{t - 1}, p_t \mid n - k]$. Comparing $E_0$ to $\{p_t \mid n - k\}$ leaves every $Y_{k'}^{\mathrm{bal}}$ ($k' \ne k$) unchanged and increases $Y_k^{\mathrm{bal}}$ by at most $1$ (only if $T_{< i}(k) = 1$ and $k$ succeeds in $\mathcal{Q}_{i + 1}, \dots, \mathcal{Q}_m$, an event independent of $\mathcal{F}_{t - 1}$ of probability $P_{> i}$). Hence $d_{t, k} := f_0 - f_k$ satisfies
$$
0 \;\le\; d_{t, k} \;\le\; (1 - e^{-\alpha})\, T_{< i}(k)\, P_{> i} \;\le\; \alpha\, T_{< i}(k)\, P_{> i},
\qquad
\Delta_t F \;=\; -\sum_{k \in I_u} d_{t, k}\!\left(\mathbf{1}_{p_t \mid n - k} - \frac{1}{p_t}\right).
$$
Pointwise everywhere, $\Delta_t F \le |I_u|/p_t$ (so $\sum_{p_t \in \mathcal{Q}_i}\mathbb{E}_*[g_{p_t}^2 \Delta_t F] \le \varepsilon_i^-$), and $\mathbb{E}_*[a_{p_t}^2 (\Delta_t F)^2] \le \frac{\alpha^2 P_{> i}}{p_t p_i}\, u_{i - 1}$. Running the identical Cauchy–Schwarz bound (5) and using $\sqrt{u_{i - 1}} = (1 + o(1))\sqrt{\mu}$ from (7) gives
$$
\mathbb{E}_*[h^2 e^{-\alpha Z^{\mathrm{bal}}}] \;=\; v_m \;\le\; \mathbb{E}_*[e^{-\alpha Z^{\mathrm{bal}}}] \;+\; 2\alpha(1 + o(1))\sqrt{\mu}\sum_{i = 1}^m \eta_i \;+\; \sum_{i = 1}^m \varepsilon_i^-.
$$
At each prime $p$, the 0-1 vector $(\mathbf{1}_{p \mid n - k})_{k \in I_u}$ has sum $\le 1$ and is therefore negatively associated (Joag-Dev & Proschan 1983); negative association persists under independent products and coordinatewise increasing functions, so $(Y_k^{\mathrm{bal}})_{k \in I_u}$ are negatively associated and $\mathbb{E}_*[e^{-\alpha Z^{\mathrm{bal}}}] \le \prod_{k \in I_u} \mathbb{E}_*[e^{-\alpha Y_k^{\mathrm{bal}}}] \le \exp(-(1 - e^{-\alpha})\mu)$. Choosing $\alpha := \frac{\lambda_0 \log L}{6 \mu}$ yields
$$
\mathbb{E}_*[h^2 \mathbf{1}_{Z_D = 0}] \;\le\; \mathbb{E}_*[h^2 e^{-\alpha Z^{\mathrm{bal}}}] \;\ll\; L^{-\lambda_0/6 + o(1)} \;+\; (\log L) L^{-\lambda_0/4 + o(1)} \;\ll\; L^{-\lambda_0/7}.
$$
Taking $\eta := \lambda_0 / 7$ proves Part 2; Markov on $e^{\alpha(1-\delta)\mu} e^{-\alpha Z^{\mathrm{bal}}}$ gives $\nu(Z^{\mathrm{bal}} \le (1-\delta)\mu) \ll L^{-\delta\lambda_0/7}$ for every $\delta > 0$, which combined with $\mathbb{E}_\nu[Z^{\mathrm{bal}}] = (1 + O(L^{-\lambda_0/4 + o(1)}))\mu$ yields Part 3.

**Proof of Corollaries 1.1–1.2.** For Corollary 1.1, $\mathbb{E}_*[h^2 Z_D] \le (1 - \delta)\|h\|_2^2$ implies $\mathbb{E}_*[h^2 \mathbf{1}_{Z_D = 0}] \ge \delta\|h\|_2^2$ (as $Z_D \in \mathbb{Z}_{\ge 0}$). By the triangle inequality in $L^2(\Omega)$ and Part 2 applied to $h_{\le Q} \in \mathcal{H}_Q$,
$$
\sqrt{\delta}\,\|h\|_2 \;\le\; \|h\,\mathbf{1}_{Z_D = 0}\|_2 \;\le\; \|h_{\le Q}\,\mathbf{1}_{Z_D = 0}\|_2 + \|h_{> Q}\,\mathbf{1}_{Z_D = 0}\|_2 \;\le\; O(L^{-\eta/2})\|h_{\le Q}\|_2 + \|h_{> Q}\|_2,
$$
and $\|h_{\le Q}\|_2 \le \|h\|_2$ finishes Corollary 1.1. For Corollary 1.2, Cauchy–Schwarz gives $\delta^2 \mathbb{E}_*[W]^2 \le \mathbb{E}_*[W\mathbf{1}_{Z_D = 0}]^2 \le \mathbb{E}_*[W^2]\,\mathbb{P}_*(Z_D = 0)$, while negative association of $(Y_k^{\mathrm{bal}})$ gives $\mathbb{P}_*(Z_D = 0) \le \mathbb{P}_*(Z^{\mathrm{bal}} = 0) \le e^{-\mu} \le \exp(-L^{\theta(\beta)})$. $\square$

---

## 2. Theorem 2 (UNCONDITIONAL OBSTRUCTION): Pointwise Lower-Sieve Obstruction on $\mathbb{Z}/P_D\mathbb{Z}$

Theorem 1 rules out nonnegative sums of squares $W \in \mathcal{H}_Q^2$. What about an **arbitrary signed congruence polynomial** $P \in \mathcal{H}_Q$ (combinatorial, Brun, Bonferroni, Rosser–Iwaniec, or arbitrary linear combination of congruences of modulus $\le Q = X^C$) satisfying the pointwise lower-sieve inequality $P(n) \le \mathbf{1}_{Z_D(n) = 0}$ everywhere on $\Omega = \mathbb{Z}/P_D\mathbb{Z}$? By LP duality, $\sup\{\mathbb{E}_*[P] : P \in \mathcal{H}_Q,\; P \le \mathbf{1}_{Z_D = 0}\} = \inf\{\nu(Z_D = 0) : \nu \text{ prob. measure on }\Omega,\; \nu|_{\mathcal{H}_Q} = \mathbb{P}_*|_{\mathcal{H}_Q}\}$. Theorem 2 constructs $\nu$ explicitly on $\Omega = \mathbb{Z}/P_D\mathbb{Z}$.

**Theorem 2 (Exact Non-Identical Perturbation & Pointwise Lower-Sieve Obstruction).**
*Fix $0 < \beta < e\log 2$ and $C > 0$, set $Q := \exp(C L^\beta) = X^C$, $u := \max(\beta, 2\log 2) \in [2\log 2, e\log 2)$, $I_u := [L^u, 2 L^u] \cap \mathbb{Z}$, and $Z_D(n) := \#\{k \in I_u : C_D(n - k) > k + 2\}$. Then for all sufficiently large $D$, there exists an explicit probability measure $\nu$ on $\Omega = \mathbb{Z}/P_D\mathbb{Z}$ such that:*
1. *(Exact congruence matching through $X^C$)* *For every $q \mid P_D$ with $q \le Q$ and every residue $r \bmod q$,*
   $$
   \nu\bigl(n \equiv r \pmod q\bigr) \;=\; \frac{1}{q} \;=\; \mathbb{P}_*\bigl(n \equiv r \pmod q\bigr).
   $$
2. *(Exponentially suppressed survivor mass)*
   $$
   \nu(Z_D = 0) \;\le\; \Bigl(\mathbb{P}_*(Z_D = 0)\Bigr)^{\frac{u}{\log 2} - o(1)} \;=\; o\bigl(\mathbb{P}_*(Z_D = 0)\bigr),
   $$
   *where $\frac{u}{\log 2} \ge 2$ for all $0 < \beta < e\log 2$ (and $\frac{u}{\log 2} \to e = 2.71828\ldots$ as $\beta \uparrow e\log 2$).*

*Consequently, **every** signed pointwise lower-bound sieve $P \in \mathcal{H}_Q$ satisfying $P \le \mathbf{1}_{Z_D = 0}$ everywhere on $\mathbb{Z}/P_D\mathbb{Z}$ obeys $\mathbb{E}_*[P] \le \mathbb{P}_*(Z_D = 0)^{\frac{u}{\log 2} - o(1)}$.*

### Proof of Theorem 2

**Lemma 2.1 (Exact $R$-Wise-Independent Non-Identical Subset Perturbation).** *Let $B_1, \dots, B_N$ be independent $\mathrm{Bernoulli}(q_i)$ random variables ($q_i \in (0, 1/2)$), with odds $o_i := q_i / (1 - q_i)$, $P_0 := \prod_{i = 1}^N (1 - q_i)$, and elementary symmetric sums $A_k(S) := \sum_{V \subseteq S,\, |V| = k} \prod_{i \in V} o_i$. For any integer $R \ge 0$ such that $A_{R + 1 - j}(\{1, \dots, N\} \setminus U) \le A_{R + 1}(\{1, \dots, N\})$ for every subset $U \subseteq \{1, \dots, N\}$ of even size $2 \le j \le R + 1$, define $\mathbb{Q}$ on $\{0, 1\}^N$ by*
$$
\mathbb{Q}(B) \;:=\; \mathbb{P}_*(B) \;+\; \frac{P_0}{A_{R + 1}(\{1, \dots, N\})} \sum_{\substack{W \subseteq \{1, \dots, N\} \\ |W| = R + 1}} \left(\prod_{i \in W} o_i\right) (-1)^{|U(B)| + 1}\,\mathbf{1}_{U(B) \subseteq W},
\tag{8}
$$
*where $U(B) := \{i : B_i = 1\}$. Then $\mathbb{Q}$ is a bona fide probability measure on $\{0, 1\}^N$ with $\mathbb{Q}(\mathbf{0}) = 0$ identically and $\mathbb{E}_{\mathbb{Q}}[\prod_{i \in T} B_i] = \prod_{i \in T} q_i = \mathbb{E}_*[\prod_{i \in T} B_i]$ for every subset $T \subseteq \{1, \dots, N\}$ with $|T| \le R$.*

*Proof of Lemma 2.1.* For any $T$ with $|T| \le R$ and any $W$ with $|W| = R + 1$, $\sum_{B} (-1)^{|U(B)| + 1}\mathbf{1}_{U(B) \subseteq W}\prod_{i \in T} B_i$ vanishes if $T \not\subseteq W$, and equals $\sum_{T \subseteq U \subseteq W}(-1)^{|U| + 1} = (-1)^{|T| + 1}(1 - 1)^{|W| - |T|} = 0$ if $T \subseteq W$ (since $|W| > |T|$). Taking $T = \emptyset$ gives $\sum_B \mathbb{Q}(B) = 1$, and general $|T| \le R$ gives exact moment matching. At $B = \mathbf{0}$ ($U = \emptyset$), the sum is $-P_0$, so $\mathbb{Q}(\mathbf{0}) = P_0 - P_0 = 0$. For $j = |U(B)| > R + 1$, $\mathbb{Q}(B) = \mathbb{P}_*(B) \ge 0$; for odd $1 \le j \le R + 1$, $(-1)^{j + 1} = +1$ so $\mathbb{Q}(B) \ge \mathbb{P}_*(B) \ge 0$; for even $2 \le j \le R + 1$, $\sum_{W \supseteq U,\, |W| = R + 1} \prod_{i \in W} o_i = (\prod_{i \in U} o_i)\, A_{R + 1 - j}(\{1, \dots, N\} \setminus U)$, so $\mathbb{Q}(B) = P_0(\prod_{i \in U} o_i)\bigl[1 - A_{R + 1 - j}(\setminus U)/A_{R + 1}\bigr] \ge 0$ by hypothesis. $\square$

*(Lemma 2.1 is independently verified over all $2^{12}$ binary vectors and all 794 subsets $|T| \le 4$ for non-identical prime odds in [`verify_positive.py`](verify_positive.py), achieving machine epsilon $4.44\times 10^{-16}$.)*

**Construction of $\nu$ on $\Omega = \mathbb{Z}/P_D\mathbb{Z}$.** Fix small $\delta \in (0, 1/8)$ and $\eta := 1 + \delta$. Partition the primes $\le D$ into the isolated top shell $\mathcal{P}_{\mathrm{top}} := (D^{\delta/\eta}, D^\delta]$ (harmonic mass $\sum_{p \in \mathcal{P}_{\mathrm{top}}} 1/p = \log\eta + o(1)$) and the complementary set $\mathcal{P}_{\mathrm{rest}} := [2, D] \setminus \mathcal{P}_{\mathrm{top}}$. Every prime $p \in \mathcal{P}_{\mathrm{top}}$ satisfies $\log p > (\delta/\eta) L$, so any modulus $q \le Q = \exp(C L^\beta)$ contains at most
$$
R_{\mathrm{top}} \;:=\; \left\lfloor \frac{\eta C}{\delta} L^{\beta - 1} \right\rfloor
$$
primes from $\mathcal{P}_{\mathrm{top}}$. Define the trigger set (measurable with respect to $\mathcal{P}_{\mathrm{rest}}$ alone):
$$
S_{\mathrm{trig}} \;:=\; \left\{k \in I_u \;:\; B_{D^{1 - \delta}}\bigl((n - k)_{\mathcal{P}_{\mathrm{rest}}}\bigr) \;>\; \frac{k + 3}{4}\right\}.
$$
Observe two key facts:
1. *(Guaranteed complete-divisor failure)* Whenever $k \in S_{\mathrm{trig}}$ and some prime $p \in \mathcal{P}_{\mathrm{top}} = (D^{\delta/\eta}, D^\delta]$ divides $n - k$, $p$ is coprime to $(n - k)_{\mathcal{P}_{\mathrm{rest}}}$, and for every divisor $d \le D^{1 - \delta}$ of $(n - k)_{\mathcal{P}_{\mathrm{rest}}}$ we have $p d \le D^\delta D^{1 - \delta} = D$. Hence $B_D(n - k) \ge 2 B_{D^{1 - \delta}}((n - k)_{\mathcal{P}_{\mathrm{rest}}}) > (k + 3)/2$, giving $C_D(n - k) \ge 2 B_D(n - k) - 1 > k + 2$.
2. *(Exact trigger-to-full mean boost)* Set $\mu_{\mathrm{full}} := \mathbb{E}_*[Z_D]$ and $\mu_{\mathrm{trig}} := \mathbb{E}_*[|S_{\mathrm{trig}}|]$. Both are of order $L^{u - I_{\mathrm{Pois}}(u/\log 2) + o(1)} \gg L^{\beta - 1} \asymp R_{\mathrm{top}}$ (since $I_{\mathrm{Pois}}(u/\log 2) < 1$ and $u \ge \beta$). Moreover, halving the threshold from $(k + 2)/2$ to $(k + 3)/4$ shifts the required prime count $j_k$ down by $1$, multiplying the Poisson tail by $r := u/\log 2$, while removing $\mathcal{P}_{\mathrm{top}}$ (harmonic mass $\log\eta$) multiplies by $\eta^{1 - r} = 1 - O(\delta)$ and tightening $D \mapsto D^{1 - \delta}$ multiplies by $1 - O(\delta)$ (by the continuous retention law of Theorem 3(2) below). Thus
   $$
   \mu_{\mathrm{trig}} \;=\; \bigl(r - O(\delta)\bigr)\,\mu_{\mathrm{full}}, \qquad r := \frac{u}{\log 2} \;\ge\; 2.
   \tag{9}
   $$

Now define $\nu$ on $\Omega = \Omega_{\mathrm{rest}} \times \Omega_{\mathrm{top}}$ as follows:
- Draw $x_{\mathrm{rest}} \in \Omega_{\mathrm{rest}}$ from the **exact** uniform product law $\mathbb{P}_*$.
- Define the good event $\mathcal{G} := \{|S_{\mathrm{trig}}(x_{\mathrm{rest}})| \ge 10 (R_{\mathrm{top}} + 1)/\log\eta\}$.
- If $x_{\mathrm{rest}} \notin \mathcal{G}$, draw $x_{\mathrm{top}} \in \Omega_{\mathrm{top}}$ from $\mathbb{P}_*$.
- If $x_{\mathrm{rest}} \in \mathcal{G}$, let $B_p := \mathbf{1}\{\exists k \in S_{\mathrm{trig}} : p \mid n - k\}$ ($p \in \mathcal{P}_{\mathrm{top}}$) with $q_p = |S_{\mathrm{trig}}|/p$. Since $O := \sum_{p \in \mathcal{P}_{\mathrm{top}}} o_p \sim (\log\eta)|S_{\mathrm{trig}}| \ge 9(R_{\mathrm{top}} + 1)$ and $\max_p o_p \le |I_u| D^{-\delta/\eta} = o(R_{\mathrm{top}}^{-2})$, we have $A_k = (1 + o(1)) O^k / k!$ for all $k \le R_{\mathrm{top}} + 1$, whence $A_{R_{\mathrm{top}} + 1 - j}(\setminus U) / A_{R_{\mathrm{top}} + 1} \le (1 + o(1))((R_{\mathrm{top}} + 1)/O)^j < 1$ for all $2 \le j \le R_{\mathrm{top}} + 1$. Sample $(B_p)_{p \in \mathcal{P}_{\mathrm{top}}}$ from Lemma 2.1's $\mathbb{Q}$ at rank $R = R_{\mathrm{top}}$, and conditional on $B_p$ draw $X_p \bmod p^{e_p}$ from its exact $\mathbb{P}_*$-conditional law (uniform in $S_{\mathrm{trig}} \bmod p$ if $B_p = 1$, uniform in $(\mathbb{Z}/p\mathbb{Z}) \setminus S_{\mathrm{trig}}$ if $B_p = 0$, with uniform higher digits).

**Verification of (1) and (2).** For any $q = q_{\mathrm{rest}} q_{\mathrm{top}} \le Q$, $\omega(q_{\mathrm{top}}) \le R_{\mathrm{top}}$, so conditioned on every $x_{\mathrm{rest}}$ (both in $\mathcal{G}$ and in $\mathcal{G}^c$), Lemma 2.1 gives $\mathbb{E}_\nu[\mathbf{1}_{n \equiv r \pmod{q_{\mathrm{top}}}} \mid x_{\mathrm{rest}}] = 1/q_{\mathrm{top}}$; averaging over $x_{\mathrm{rest}} \sim \mathbb{P}_*$ yields Property (1). For Property (2), on $\mathcal{G}$ we have $\mathbb{Q}(\mathbf{0}) = 0$, so at least one prime $p \in \mathcal{P}_{\mathrm{top}}$ hits $S_{\mathrm{trig}}$ and forces $Z_D \ge 1$ with probability $1$. Hence $\nu(Z_D = 0) \le \mathbb{P}_*(\mathcal{G}^c)$. Since each indicator $\mathbf{1}_{k \in S_{\mathrm{trig}}}$ is coordinatewise increasing in $(\mathbf{1}_{p \mid n - k})_{p \in \mathcal{P}_{\mathrm{rest}}}$ (adding prime factors only increases $B_{D^{1 - \delta}}$) and each prime $> 2 L^u$ hits at most one shift in $I_u$, $(\mathbf{1}_{k \in S_{\mathrm{trig}}})_{k \in I_u}$ are negatively associated (up to the small primes $p \le 2 L^u$ whose contribution is absorbed by conditioning on $x_{\le 2 L^u}$: wait — even simpler, restrict $S_{\mathrm{trig}}$ to $(2 L^u, D] \setminus \mathcal{P}_{\mathrm{top}}$ where every prime exceeds $2 L^u$, losing only $O(\log\log L)$ in $\Lambda$ and keeping exact negative association unconditionally!). By Chernoff's bound for negatively associated Bernoullis (Dubhashi–Ranjan 1998) at $\rho_0 := 10(R_{\mathrm{top}} + 1)/(\mu_{\mathrm{trig}}\log\eta) = o(1)$,
$$
\nu(Z_D = 0) \;\le\; \mathbb{P}_*\bigl(|S_{\mathrm{trig}}| \le \rho_0 \mu_{\mathrm{trig}}\bigr)
\;\le\; \exp\bigl(-(1 - \rho_0 + \rho_0\log\rho_0)\,\mu_{\mathrm{trig}}\bigr)
\;=\; \exp\bigl(-(r - O(\delta) - o(1))\,\mu_{\mathrm{full}}\bigr).
$$
Meanwhile, Harris's inequality (exactly as in [`full-divisor-period.md`](../../second/full-divisor-period.md) lines 45–56, since each individual failure probability is $o(1)$) gives $\mathbb{P}_*(Z_D = 0) \ge \exp(-(1 + o(1))\mu_{\mathrm{full}})$. Letting $\delta \downarrow 0$ sufficiently slowly proves Property (2). $\square$

---

## 3. Theorem 3 (UNCONDITIONAL): Exact $B_D$ Saddle Invariance, Poisson–Dirichlet Retention Law $\Psi(r)$, and New Sub-Power $s(D)$ Record

**Theorem 3.**
1. *(Universal invariance of $e\log 2$ for exact $B_D$ across arbitrary roughness schedules & shifted base classes)* *Let $0 < \beta < e\log 2$. For **any** shifted base class $a \bmod Q_0$ with $\log Q_0 = O(L^\beta)$ and **any** measurable allocation of prime-exclusion probabilities $\phi(u, \lambda) \in [0, 1]$ across shift scales $k \asymp L^u$ and prime log-log scales $\lambda = \frac{\log\log p}{\log L} \in (0, 1]$ satisfying the log-modulus budget $\int_0^1 \phi(u, \lambda) L^{u + \lambda}\log L\,d\lambda \le O(L^\beta)$, a $1 - o(1)$ fraction of shifts in $[L^u, 2L^u]$ retains residual prime harmonic mass $(t(u) - o(1))\log L$ with $t(u) \ge \min(1, u - (\beta - 1))$ ($u \ge \beta - 1$). For every measurable open prime-scale set $B_u \subseteq [0, 1]$ of Lebesgue measure $t > 0$, the exact $D$-truncated divisor test obeys the identical large-deviation exponent as smooth-part $\tau_{\le D}$:*
   $$
   \lim_{L \to \infty} \frac{\log \mathbb{P}_*\bigl(2 B_D((n - k)_{B_u}) > k + 2\bigr)}{\log L}
   \;=\; -t \cdot I_{\mathrm{Pois}}\!\left(\frac{u}{t\log 2}\right)
   \;=\; \lim_{L \to \infty} \frac{\log \mathbb{P}_*\bigl(2 \tau((n - k)_{B_u}) > k + 2\bigr)}{\log L}.
   \tag{10}
   $$
   *Consequently, the minimax failure exponent $\rho_{\min}(\beta) := \sup_{u \ge \beta - 1}(u - t(u) I_{\mathrm{Pois}}(u/(t(u)\log 2)))$ crosses the rank cap $\beta - 1$ at the exact invariant threshold $\beta = e\log 2 = 1.884169385\ldots$.*
2. *(Exact Poisson–Dirichlet retention law $\Psi(r)$)* *When $B_u = [1 - t, 1]$ includes the top scale $\lambda = 1$, set $r := \frac{u}{t\log 2} > 1$ and $s := \log_2 r$. Let $\Pi_r$ be the Poisson point process on $(0, 1]$ of intensity $r\,dx/x$, and let $F(\Pi_r) := \mathbb{P}_{\varepsilon}(\sum_{x \in \Pi_r} \varepsilon_x x \le 1 \mid \Pi_r)$ for i.i.d. $\varepsilon_x \sim \mathrm{Bernoulli}(1/2)$. Then as $L \to \infty$:*
   - *For a pure cofactor on a dyadic band $k \in [K, 2K]$ ($K = L^u$, fractional log-part $\theta_0 := \log_2(K/2) \bmod 1 \in [0, 1)$),*
     $$
     \frac{\sum_{k \in [K, 2K]} \mathbb{P}_*(2 B_D(v) > k + 2)}{\sum_{k \in [K, 2K]} \mathbb{P}_*(2 \tau(v) > k + 2)}
     \;\longrightarrow\; \Psi(r; \theta_0) \;:=\; \frac{\mathbb{E}\bigl[S_r(2^{1 - \theta_0} F(\Pi_r))\bigr]}{S_r(2^{1 - \theta_0})},
     \qquad S_r(y) := r^{\lfloor \log_2 y \rfloor}\!\left(\frac{y}{2^{\lfloor \log_2 y \rfloor}} + \frac{2 - r}{r - 1}\right).
     \tag{11}
     $$
   - *Averaging over the small-prime profile $\tau(g_k)$ (whose fractional part $\log_2 \tau(g_k) \bmod 1$ equidistributes on $[0, 1)$ via prime-square factors $\log_2 3 \notin \mathbb{Q}$) removes the $\theta_0$-oscillation and yields the exact retention constant*
     $$
     \Psi(r) \;=\; \mathbb{E}\bigl[F(\Pi_r)^{\log_2 r}\bigr] \;\ge\; G_r(1) \;=\; \frac{e^{-\gamma r}}{\Gamma(1 + r)} \;>\; 0.
     \tag{12}
     $$
   - *At integer exponents $s = k \in \mathbb{Z}_{\ge 1}$ ($r = 2^k$), Poisson thinning into $2^k - 1$ independent copies of $\Pi_1$ (each having uniform density $e^{-\gamma}$ on $[0, 1]$) gives the exact polytope-volume formula*
     $$
     \Psi(2^k) \;=\; e^{-(2^k - 1)\gamma} \cdot \operatorname{Vol}\!\left(\Bigl\{(x_{\mathbf{v}})_{\mathbf{v} \in \{0, 1\}^k \setminus \{\mathbf{0}\}} \in [0, 1]^{2^k - 1} : \forall\, 1 \le j \le k,\; \sum_{v_j = 1} x_{\mathbf{v}} \le 1\Bigr\}\right),
     \tag{13}
     $$
     *yielding $\Psi(2) = e^{-\gamma} = 0.56145948\ldots = \kappa/c_0$ (with zero $\theta_0$-oscillation since $(2 - r)/(r - 1) = 0$) and $\Psi(4) = e^{-3\gamma}/3 = 0.05899755\ldots$. At the critical saddle $r = e$ ($s = 1/\log 2$), Jensen's inequality gives $G_{e/2}(1)^{1/\log 2} = 0.24492 \le \Psi(e) \le G_{e/2}(1) = 0.37714$, and Monte Carlo with exact subset-sum DP gives $\Psi(e) = 0.2884 \pm 0.0026$ (nearly $5.9\times$ larger than `complete-saddle.md`'s product-only lower bound $G_e(1) = 0.048875$), with $\Psi(e; \theta_0) \in [0.2855, 0.2940]$ (relative oscillation $2.95\%$).*
3. *(Unconditional sub-power $s(D)$ record at the exact exponent $e\log 2$)* *Let $c_* := (e\log 2 - 1)\log 2 = 0.6128595\ldots$ and $C'_* := c_*/(e\log 2)^2 = \frac{e\log 2 - 1}{e^2\log 2} = 0.1726319\ldots$. For every fixed $C > c_*$ and all sufficiently large $D$, setting $V := \log X = L^{e\log 2}\exp\!\bigl(\frac{C\ell}{\log\ell}\bigr)$, there are $X^{1 - o(1)}$ integers $n \in (X, 2X]$ (on both the zero-centered branch with $c_k = 2$ and the shift-120 branch with $c_k = 2$ on $J$, $c_k = 4$ elsewhere) satisfying $c_k \tau((n - k)_{\le D}) \le k + 2$ for all $1 \le k < n$. Consequently, unconditionally,*
   $$
   s(D) \;\le\; \exp\!\left((\log D)^{e\log 2}\exp\!\left(\frac{C\log\log D}{\log\log\log D}\right)\right)
   \qquad \bigl(\forall\, C > (e\log 2 - 1)\log 2 = 0.612860\ldots\bigr),
   \tag{14}
   $$
   *eliminating the $+\varepsilon$ in the exponent of [`multiscale.md`](../../second/transfer-improvement/multiscale.md) Eq. (2) completely. (The simpler one-tier proof without splitting $D_{j_0} = 2K$ gives every $C > 3\log 2 = 2.07944\ldots$.) Equivalently, at height $X$, all-shift smooth survival reaches*
   $$
   D(X) \;=\; \left\lfloor \exp\!\left((\log X)^{\frac{1}{e\log 2}} \exp\!\left(-\frac{C'\log\log X}{\log\log\log X}\right)\right) \right\rfloor
   \qquad \bigl(\forall\, C' > 0.172632\ldots\bigr).
   $$

### Proof of Theorem 3

**Part 1:** For any shifted base class $a \bmod Q_0$ with $\log Q_0 = O(L^\beta)$ and any fixed $\delta > 0$, $Q_0$ can be divisible by at most $O(L^{\beta - \delta})$ primes exceeding $\exp(L^\delta)$, whose total reciprocal sum is $O(L^{\beta - \delta}\exp(-L^\delta)) = o(1)$; and $\tau(g_k(a)) \ge 1$ always. Under the log-modulus budget $\int_0^1 \phi(u, \lambda) L^{u + \lambda}\log L\,d\lambda \le O(L^\beta)$, we have $\phi(u, \lambda) \le O(L^{\beta - u - \lambda}/\log L) = o(1)$ for every $\lambda > \beta - u$, so at least $(1 - (\beta - u)_+ - o(1))\log L$ of prime harmonic mass remains unexcluded on a $1 - o(1)$ fraction of shifts in $[L^u, 2L^u]$. For any measurable $B_u \subseteq [0, 1]$ with $|B_u| = t > 0$ and any $\varepsilon \in (0, t)$, the subset $B_u \cap [0, 1 - \varepsilon]$ has measure $\ge t - \varepsilon$, and every prime in it is $\le \exp(L^{1 - \varepsilon})$. Hence any $j = \lceil \frac{u}{\log 2}\log L \rceil + 2$ distinct primes from $B_u \cap [0, 1 - \varepsilon]$ have product $\le \exp(j L^{1 - \varepsilon}) \ll D$ deterministically, certifying $2 B_D > k + 2$ with probability $\ge L^{-(t - \varepsilon) I_{\mathrm{Pois}}(u/((t - \varepsilon)\log 2)) + o(1)}$. Letting $\varepsilon \downarrow 0$ matches the smooth-part upper bound $\Pr_*(2\tau > k + 2) = L^{-t I_{\mathrm{Pois}}(u/(t\log 2)) + o(1)}$, proving (10). Maximizing $u - t(u) I_{\mathrm{Pois}}(u/(t(u)\log 2))$ over $u \ge \beta - 1$ shows that for $\beta > e\log 2$, $u/(t(u)\log 2) \ge \beta/\log 2 > e$ everywhere (unique minimum at $u = \beta, t = 1$), so $\rho_{\min}(\beta) = \beta - I_{\mathrm{Pois}}(\beta/\log 2) < \beta - 1$; for $\beta < e\log 2$, at $u = \beta$ ($t = 1$) we have $I_{\mathrm{Pois}}(\beta/\log 2) < 1$, so $\rho_{\min}(\beta) > \beta - 1$.

**Part 2:** Let $W = L^A$ with fixed $A > t I_{\mathrm{Pois}}(r) + 2$, so prime squares $> W$ cost $O(L^{-A})$ (negligible). Conditioned on $\omega_B(v) = m$ with $m = j_0 + a$ ($j_0 := \lfloor \log_2(K/2) \rfloor$, $|a| \le A_0$), the normalized log-primes $\{\log p / L : p \mid v\}$ converge in distribution on $(\delta, 1]$ to the Poisson point process $\Pi_r$ of intensity $r\,dx/x$, while the sum of points $\le \delta$ has mean $\le r\delta \to 0$. Since $\sum_{x \in \Pi_r} \varepsilon_x x$ has no atom at $1$ (almost surely some point in $(\delta, 1]$ gets $\varepsilon_x = 1$ with continuous density $dx/x$), $B_D(v)/\tau(v) \xrightarrow{d} F(\Pi_r)$ uniformly for $|a| \le A_0$. Because $\Pr_*(\omega_B(v) = j_0 + a) = (1 + o(1)) r^{-a} \Pr_*(\omega_B(v) = j_0)$, summing $\frac{1}{K}\sum_{k \in [K, 2K]} \mathbf{1}(2^{j_0 + a + 1} F > k) = \int_1^2 \mathbf{1}(2^{a + 1 - \theta_0} F > x)\,dx + o(1)$ against $r^{-a}$ gives $S_r(2^{1 - \theta_0} F)$, where for $y \in [1, 2]$,
$$
S_r(y) \;=\; \sum_{a \in \mathbb{Z}} r^{-a} \int_1^2 \mathbf{1}(2^a y > x)\,dx \;=\; (y - 1) + \sum_{a = 1}^\infty r^{-a} \;=\; y + \frac{2 - r}{r - 1},
$$
and $S_r(2 y) = r S_r(y)$ extends $S_r$ to all $y > 0$, proving (11). Averaging $\log_2(k/\tau(g_k)) \bmod 1$ over $k \in [K, 2K]$ (equidistributed by $\log_2 3 \notin \mathbb{Q}$ from prime-square factors of $k$) evaluates $\int_0^1 r^{-\theta} S_r(2^\theta y)\,d\theta = y^{\log_2 r} \int_0^1 r^{-w} S_r(2^w)\,dw$, proving (12). For $r = 2^k$, $F(\Pi_{2^k})^k = \mathbb{P}_{\varepsilon^{(1)}, \dots, \varepsilon^{(k)}}(\forall j,\; \sum_{x \in \Pi_{2^k}} \varepsilon_x^{(j)} x \le 1 \mid \Pi_{2^k})$; by Poisson thinning according to the vector $(\varepsilon_x^{(1)}, \dots, \varepsilon_x^{(k)}) \in \{0, 1\}^k$, the $2^k - 1$ non-zero sub-processes are independent copies of $\Pi_1$, whose total sum $S_1$ satisfies $G_1(x) = x G_1(1) = e^{-\gamma} x$ on $x \in [0, 1]$ (constant density $e^{-\gamma}$), proving (13). At $k = 1$, $\Psi(2) = e^{-\gamma}$; at $k = 2$, $\Psi(4) = e^{-3\gamma}\int_0^1 (1 - x)^2 dx = e^{-3\gamma}/3$.

**Part 3 (Unconditional sub-power $s(D)$ bound):** Write $V := L^b \Psi(L)$ with $\Psi(L) := \exp(\frac{C\ell}{\log\ell})$ ($C > c_* = (b - 1)\log 2$), $K := \lfloor L^{3.1} \rfloor$, and $c_1 := 10^{-4}$, $c_2 := c_1 / 4$.
1. *Base progression and dyadic Hölder-optimized blocks:* Set $w := \lfloor c_1 V / \ell \rfloor$ and $Q_0 := \prod_{p \le w} p^{b_p}$ with $b_p := 1 + \lfloor \log(K + 30)/\log p \rfloor$. Since $\log w \sim b\ell$ and $\log K = 3.1\ell$, we have $\log Q_0 = (1 + 3.1/b + o(1)) w \le 3 c_1 V / \ell = o(V)$. Define the first block as $(w, D_{j_0}]$ with $D_{j_0} := 2K = 2 L^{3.1}$ (so $2^{j_0} \asymp \log(2K) = 3.1\ell + \log 2$ and its prime harmonic sum is $\Lambda_{j_0} = \log(3.1/b) + o(1) = 0.4979 + o(1) < 0.6$). Partition $(2K, D]$ into dyadic log-scale blocks $(D_{j - 1}, D_j]$ with $D_j := \exp(2^j)$ for $j_0 < j < j_{\max} := \lceil \log_2 L \rceil$ and $D_{j_{\max}} := D$, each of harmonic sum $\Lambda_j \le \log 2 + o(1) < 0.75$. Fix $\theta := 2^{-1/2}$ and impose the avoidance event $E = \bigcap_{j = j_0}^{j_{\max}} E_j$ forbidding labels $1, \dots, H_j$ on block $j$, where
   $$
   H_j \;:=\; \left\lfloor \frac{c_2 V \cdot \theta^{j - j_0}}{\log D_j} \right\rfloor \qquad (j_0 \le j \le j_{\max}).
   $$
   Notice $H_{j_0} \le c_2 V / (3.1 \ell) < w / 4$, so $p > 2 H_j$ in every block, $b_E = \Pr_*(E) \ge \exp(-O(V/\ell)) = X^{-o(1)}$, and the log-modulus sum is $\sum_{j = j_0}^{j_{\max}} H_j \log D_j \le \frac{c_2}{1 - \theta} V$.
2. *Two-tier $F$ with zero slack on $k \le H_{j_0}$ and complete independence of $(w, 2K]$:* Because $D_{j_0} = 2K$ and $E_{j_0}$ already forbids $1, \dots, H_{j_0}$ on all $p \in (w, 2K]$, **every** $1 \le k \le H_{j_0}$ has $M_k := \tau((n - k)_{(w, 2K]}) = 1$ identically on $E$. Define $F$ using **only** the capped valuations on $p \in (2K, D]$ (100% independent of $(w, 2K]$ given $E$!):
   - For $H_{j_{\max}} < k \le H_{j_0}$: require $c_k \tau(g_k) U_k^{> 2K} \le k + 2$ (**zero slack**!).
   - For $H_{j_0} < k \le K$: require $c_k \tau(g_k) \Delta_0 U_k^{> 2K} \le k + 2$, with $\Delta_0 := \exp\!\bigl(\frac{C_0 \ell}{\log\ell}\bigr)$ for any fixed $C_0 \in (c_*, C)$.

   Check every condition of [`multiscale.md`](../../second/transfer-improvement/multiscale.md) at $s = 1/\log 2$:
   - *Failure sum on $H_{j_{\max}} < k \le H_{j_0}$:* On $k \in (H_j, H_{j - 1}]$, all primes $\le D_{j - 1}$ are blocked, so $\mathbb{E}_*[(U_k^{>2K})^s \mid E] \ll (L / \log D_{j - 1})^{e - 1}$ while $\sum_{H_j < k \le H_{j - 1}} (\tau(g_k)/k)^s \ll H_j^{1 - s}\ell^{e - 1}$ (as $H_{j_{\max}} \asymp L^{b - 3/2}\sqrt{\ell}\Psi(L) \ge L^{0.384}$). Summing over $j_0 < j \le j_{\max}$ gives
     $$
     \sum_{j = j_0 + 1}^{j_{\max}} \mu_Z(j) \;\ll\; V^{1 - s} L^{e - 1} \ell^{e - 1} (\log D_{j_0})^{s - e} \sum_{r \ge 0} \bigl(\theta^{1 - s} 2^{s - e}\bigr)^r \;\ll\; L^{b - 1}\Psi(L)^{1 - s}\ell^{s - 1},
     $$
     since $\theta^{1 - s} 2^{s - e} = 2^{(3s - 1)/2 - e} = 0.48155 < 1$!
   - *Failure sum on $H_{j_0} < k \le K$:* Since $\mathbb{E}_*[(U_k^{>2K})^s \mid E] \ll (L / \ell)^{e - 1}$ and $H_{j_0} \asymp V/\ell$, $\mu_Z^{(> H_{j_0})} \ll \Delta_0^s H_{j_0}^{1 - s} L^{e - 1} \asymp \Delta_0^s L^{b - 1}\Psi(L)^{1 - s}\ell^{s - 1}$.
   - *Uniform $o(1)$ individual failure probabilities:* At $s' = 1/5$ and $\log D_j = L^\lambda$ ($\lambda \in [0, 1]$), $H_j = L^{b - \frac{3}{2}\lambda + o(1)}$, so the exponent of $L$ in $(L/\log D_j)^{2^{1/5} - 1} H_j^{-1/5}$ is linear in $\lambda$, equal to $-0.2281 < 0$ at $\lambda = 0$ and $-0.0768 < 0$ at $\lambda = 1$, hence $\le -0.076$ uniformly!
   - *Outer rank $\Gamma$ and CRT budget:* Set $\Gamma := c_3 \frac{V}{L\ell} = c_3 L^{b - 1}\frac{\Psi(L)}{\ell}$ (with $c_3 = c_3(A)$ small). Then $\frac{\mu_Z}{\Gamma} \ll \bigl(\frac{\Delta_0 \ell}{\Psi(L)}\bigr)^s = \exp\bigl(-s(C - C_0 - o(1))\frac{\ell}{\log\ell}\bigr) = o(1)$, so $P_F = \Pr_*(F \mid E) \ge e^{-O(\mu_Z)} = e^{-o(\Gamma)}$. Choosing block Bonferroni ranks $R_j := \lceil C_1 H_j + C_2 A \Gamma\ell \rceil$ makes every block relative gap $\le e^{-A\Gamma\ell}$ while keeping the total log-count of CRT terms across $E$, the active-row expansion of $G$ (order $r_0 = O(\Gamma\ell)$, caps $e_p = \lceil 6\Gamma/\log p \rceil$), and outer Bonferroni rank $r = 10\Gamma$ bounded by
     $$
     O(c_2 V) + O_A(\Gamma L \ell) + O(\Gamma^2 \ell) \;\le\; 0.1 V,
     $$
     crucially using $2b - 2 = 1.7683 < 1.8842 = b$, which makes $\Gamma^2 \ell = L^{-0.1158 + o(1)} V = o(V)$!
   - *Removing middle primes $M_k$, tail $k > K$, and caps:* On $H_{j_0} < k \le K$, $M_k$ (primes in $(w, 2K]$) is **completely independent** of $F$ and $U_k^{> 2K}$ given $E$, while $\mathbb{E}_*[(U_k^{>2K})^s \mid E \cap F] \ll (L/\ell)^{e - 1}$ by single-row monotonicity ($p > 2K$ leaves $p - K$ free classes). Hence the conditional loss from $\{c_k \tau(g_k) M_k U_k^{> 2K} > k + 2 \text{ and } M_k > \Delta_0\}$ summed over $H_{j_0} < k \le K$ is at most
     $$
     \ll\; \mathbb{E}_*\bigl[\widetilde{M}^s \mathbf{1}_{\widetilde{M} > \Delta_0}\bigr] \cdot H_{j_0}^{1 - s} L^{e - 1} \;\ll\; \mathbb{E}_*\bigl[\widetilde{M}^s \mathbf{1}_{\widetilde{M} > \Delta_0}\bigr] \cdot L^{b - 1}\Psi(L)^{1 - s}\ell^{s - 1}.
     $$
     Since $\Lambda_{j_0} < 0.6$, optimizing Markov at $2^t = r / \Lambda_{j_0}$ ($r = \frac{C_0 \ell}{\log 2 \cdot \log\ell}$) gives $\mathbb{E}_*[\widetilde{M}^s \mathbf{1}_{\widetilde{M} > \Delta_0}] \le L^{-C_0/\log 2 + o(1)}$, making the total middle-prime loss $L^{b - 1 - C_0/\log 2 + o(1)} = o(1)$ because $C_0 > (b - 1)\log 2$! Transferring this single-extra-label sum, the $K < k \le e^\Gamma$ tail ($O(L^{3 - 3.1 + o(1)}) = o(1)$), the uncapping loss ($o(b_E e^{-\Gamma})$), and the far tail $e^\Gamma < k < n$ ($b_E e^{-\Gamma + o(\Gamma)}$) verbatim as in [`multiscale.md`](../../second/transfer-improvement/multiscale.md) lines 115–134 proves (14). $\square$

---

## 4. Theorem 4 (UNCONDITIONAL): Complete Phase Diagram of Consecutive Genuine Passing Windows in $[1, (\log X)^3]$

The unfinished Astra lead noted in the mission statement was completed at the single critical scale $u = e\log 2$ in [`critical-window.md`](../../second/transfer-improvement/critical-window.md), yielding length $c V \sqrt{U}$ at $k \asymp V^b$ ($V = \log X$, $U = \log V$) and genuine far-tail survival above $C V^\alpha / U^{q_*}$ ($\alpha = 2.988206\ldots$, $q_* = 0.451245\ldots$). Theorem 4 extends this to the **complete phase diagram** across **every** scale $u \in (0, \alpha]$, strictly beating [`fourteen-power.md`](../../second/transfer-improvement/fourteen-power.md)'s $V^{0.46}$ record at $k \asymp \log X$ past $V^{1/2}$ to $V^{0.530738 - \varepsilon}$.

**Theorem 4 (Optimal Unconditional Consecutive Genuine Passing Windows Across $[1, (\log X)^3]$).**
*Let $V := \log X$, $U := \log V$, $b := e\log 2$, $\alpha := \inf_{s > 1}(2^s - 1)/(s - 1) = 2.988206298\ldots$, and $D_0 := \lfloor\exp(V^{10/19})\rfloor$. On $X^{1 - o(1)}$ endpoints $n \in (X, 2X]$ satisfying all properties of the fourteen-shift construction (complete test up to $X^{1/110}$ at all $14$ compulsory shifts, all-shift smooth test up to $D_0$, and genuine $4\tau(n - k) \le k + 2$ for all $k > C V^\alpha / U^{q_*}$):*
1. *(Sub-critical scales $0 < u < e\log 2$ — optimal-cutoff roughness)* *For every fixed $u \in (0, e\log 2)$, every fixed $\varepsilon > 0$, and every prescribed interval $I \subset [V^u, 2V^u]$ of length*
   $$
   |I| \;=\; \left\lfloor V^{\frac{u}{e\log 2} - \varepsilon} \right\rfloor,
   \tag{15}
   $$
   *every shift $k \in I$ satisfies the **genuine** full divisor inequality $4\tau(n - k) \le k + 2$ (and $2\tau(n - k) \le k + 2$ on the zero-centered branch). In particular, at $k \asymp \log X$ ($u = 1$), $|I| = \lfloor V^{\frac{1}{e\log 2} - \varepsilon} \rfloor = \lfloor V^{0.530738 - \varepsilon} \rfloor$, crossing $V^{1/2}$ and improving [`fourteen-power.md`](../../second/transfer-improvement/fourteen-power.md)'s $V^{0.46}$.*
2. *(Super-critical scales $e\log 2 \le u < \alpha$ — optimal exterior local saddle)* *For every fixed $u \in [e\log 2, \alpha)$ and $0 < a_1 < a_2 < \infty$, there is $c(u, a_1, a_2) > 0$ such that for every prescribed interval $I \subset [a_1 V^u, a_2 V^u]$ of length*
   $$
   |I| \;\le\; c(u, a_1, a_2)\, V^{I_{\mathrm{Pois}}(u / \log 2)} \sqrt{U},
   \tag{16}
   $$
   *every shift $k \in I$ satisfies $4\tau(n - k) \le k + 2$ (with vanishing loss if $|I| = o(V^{I_{\mathrm{Pois}}(u/\log 2)}\sqrt{U})$).*

### Proof of Theorem 4

**Part 1:** Fix $u \in (0, b)$ and small $\varepsilon > 0$. Set $\eta := u/b - \varepsilon$, $\lambda := 1 - u/b + \varepsilon/2$, and $D_I := \lfloor\exp(V^\lambda)\rfloor$, noting $\eta + \lambda = 1 - \varepsilon/2 < 1$.
- **Case 1A ($\lambda \le 10/19$, i.e. $u \ge \frac{9}{19} b = 0.892501\ldots$, which includes $u = 1$ where $\lambda = 0.46926 + \varepsilon/2 < 0.52632$):** Here $D_I \le D_0$. In [`fourteen-power.md`](../../second/transfer-improvement/fourteen-power.md), instead of placing $I$ in *all* roughness blocks up to $D_0$ (which artificially capped $|I| \le H_m = V^{0.4684}$), place $I$ **only** in the multiscale blocks $E_i$ with upper endpoint $D_i \le D_I$, and take base cutoff $w := 4(H_1 + |I|) + 64$ (still $\log Q_0 = O(w\log K) = o(V)$) and $K = L_0^a > 2 V^u$. The added CRT log-count in [`multiscale.md`](../../second/transfer-improvement/multiscale.md) Eq. (8) is $O_A(|I|(\log V)\log D_I) = O_A(V^{1 - \varepsilon/2}\log V) = o(V)$, and the added probability factor is $\exp(-O(V^\eta\log V)) = X^{-o(1)}$. On $E \cap F$, every $k \in I$ has $(n - k)_{\le D_I} = g_k$ ($\tau(g_k) = V^{o(1)}$), smooth conditional moment $\mathbb{E}_*[(U_k^{(D_I, D_0]})^s \mid EF] \ll_s (\log D_0 / \log D_I)^{2^s - 1}$, and exterior moment bound from [`fourteen-power.md`](../../second/transfer-improvement/fourteen-power.md) Eq. (3) contributing $(V / \log D_0)^{2^s - 1}$. Multiplying cancels $\log D_0$: at $s = 1/\log 2$ ($2^s = e$),
  $$
  \Pr_X\bigl(\mathcal{C}',\, 4\tau(n - k) > k + 2\bigr)
  \;\ll\; B \cdot V^{(1 - \lambda)(e - 1) - \frac{u}{\log 2} + o(1)} + o(b_E e^{-3\Gamma})
  \;=\; B \cdot V^{-\frac{u}{b} - \frac{e - 1}{2}\varepsilon + o(1)} + o(b_E e^{-3\Gamma}).
  $$
  Summing over all $|I| = V^{u/b - \varepsilon}$ shifts costs $O(B V^{-\frac{e + 1}{2}\varepsilon + o(1)}) = o(B)$.
- **Case 1B ($\lambda > 10/19$, i.e. $0 < u < \frac{9}{19} b$):** Put $I$ in all blocks of $E$ up to $D_0$, and on the disjoint shell $(D_0, D_I]$ impose $E_{\mathrm{ext}}(I) := \{\forall p \in (D_0, D_I],\; \forall k \in I \cup J,\; p \nmid (n - k)\}$. Because $\lambda = 1 - u/b + \varepsilon/2 > 10/19$ implies $\eta = u/b - \varepsilon < 9/19 - \varepsilon/2$, choosing $\beta_0 := \frac{19}{10} - \frac{\varepsilon}{10}$ and $\gamma := 0.9 - \frac{\varepsilon}{5}$ gives $\Gamma = L_0^\gamma = V^{\frac{9}{19} - \frac{2}{19}\varepsilon} \gg V^\eta \log V$. Partitioning $(D_0, D_I]$ into dyadic log-scale blocks $(\exp(2^{j - 1}), \exp(2^j)]$ with adjacent Bonferroni ranks $R_j := \lceil 10(|I| + 14) \rceil + 2 j$ gives total CRT log-count $O(V^{\eta + \lambda}\log V) = o(V)$ and total probability-mass inflation $\exp(O(V^\eta \log V)) = e^{o(\Gamma)}$, transferring cleanly via [`fourteen-power.md`](../../second/transfer-improvement/fourteen-power.md) Eq. (1). Coupling the upper Bonferroni polynomial for $E_{\mathrm{ext}}(I)$ (modulus $X^{o(1)}$) with the exterior divisor truncation $\tau(v_k)^s \ll \sum_{d \mid v_k,\, d \le X^{1 - \xi_s}} h_s(d)$ ($P^-(d) > D_I$) and the fourteen-root upper sieve on $(D_I, X^{\eta'}]$ ($106\eta' < \xi_s/2$) gives the exact same per-shift cost $O(B W_I V^{-u/b - \frac{e - 1}{2}\varepsilon + o(1)})$, summing to $o(B W_I)$.

**Part 2:** Apply Eqs. (7)–(9) of [`critical-window.md`](../../second/transfer-improvement/critical-window.md) at the optimal saddle $s := \log_2(u / \log 2)$ (so $2^s = u/\log 2$ and $s u - (2^s - 1) = I_{\mathrm{Pois}}(u/\log 2)$). On $[e\log 2, \alpha)$, $I_{\mathrm{Pois}}(u/\log 2) - u/3$ is strictly increasing with minimum $1 - b/3 = 0.372 > 0$, so Shiu's length threshold $|I| \ge H^{1/3 + \epsilon_1}$ holds (enlarging shorter $I$ to $H^{0.4}$). The combined moment factors cancel $L_0$ and $\log w \asymp \log H \asymp U$, giving relative loss $\ll_u |I| / (V^{I_{\mathrm{Pois}}(u/\log 2)}\sqrt{U})$. $\square$

### Why Consecutive Passing Windows Do Not Localize $s(D)$ Below $e\log 2$

The window-length exponent $\eta^*(u)$ equals $u/(e\log 2)$ on $(0, e\log 2]$ and $I_{\mathrm{Pois}}(u/\log 2)$ on $[e\log 2, \alpha]$, satisfying **$\eta^*(u) < u$ strictly throughout $(0, \alpha)$** (covering only a $V^{-(u - \eta^*(u))} \to 0$ fraction of each dyadic band $[V^u, 2V^u]$; verified across $u \in [0.25, \alpha]$ in [`verify_positive.txt`](verify_positive.txt)). Can one push past the union-bound length $c V \sqrt{U}$ at $u = e\log 2$ by applying Bonferroni of rank $r \ge 2$ to the **true** failures $\{4\tau(n - k) > k + 2\}$? No: under the $h_s$-divisor truncation $\tau(v)^s \ll \sum_{d \mid v,\, d \le X^{1 - \xi}} h_s(d)$ at $s = 1/\log 2$ (where $h_s(p) = e - 1$, $\tau(p)^s = e$), each prime $p \mid v$ enters $d$ with probability $1 - e^{-1} = 0.63212\ldots$, so even **$r = 2$ simultaneous shifts** require combined divisor modulus $d_1 d_2$ of log-size $2(1 - e^{-1}) V = 1.2642 V > V = \log X$!

---

## 5. Proposition 5 (CONDITIONAL REDUCTION): Physical-Harris Reduction for $H_2$

Theorems 1–2 prove that breaking $\beta = e\log 2$ (and in particular reaching $s(D) < (D + 1)^2$, $\beta = 1$) cannot proceed via any congruence weight or pointwise lower sieve of modulus $\le X^C$ in the product model; genuine physical-interval structure beyond $X^C$ is required. Complementary to [`death-positive/README.md`](../../second/death-positive/README.md)'s cutoff-telescoping threshold ($\mathcal{C}_d(I) \le \alpha < 2$ in $d \in (D_0, \lfloor\sqrt{2X}\rfloor]$), telescoping over **shifts** $k = 1, \dots, 2D - 3$ isolates the exact physical analogue of Harris's inequality:

**Proposition 5 (Conditional Sequential Physical-Harris Reduction for $H_2$).**
*Let $D \ge 1024$ be large, $L := \log D$, $y := \lfloor L/(\log L)^2 \rfloor$, $H := \lfloor L^{0.9} \rfloor$, $w := \lfloor L^{1.95} \rfloor$, $M := \prod_{p \le y} p^{1 + \lfloor\log(L^4)/\log p\rfloor}$ ($\log M = O(L/\log L) = o(L)$), and let $E_0 := \{\forall p \in (y, w],\; \forall 1 \le k \le H,\; p \nmid (n - k)\}$. On the physical witness interval $I_D := (D^2/2, D^2]$ (every $n \in I_D \cap S(D)$ satisfies $n < (D + 1)^2$ and is a **genuine $H_2$ witness** by [`full-divisor-period.md`](../../second/full-divisor-period.md) Eq. (1)), $\Pr_{I_D}(M \mid n \text{ and } E_0) = \exp(-o(L))$ unconditionally (since $E_0$ transfers with Bonferroni log-modulus $O(H(\log L)^2) = o(L) = o(\log D^2)$). Write $S_{< k} := \{\forall 1 \le j < k,\; C_D(n - j) \le j + 2\}$.*

*Assume that for some fixed $\alpha < 1/\kappa = 1.34952477\ldots$ and infinitely many $D$ (or even a single sufficiently large $D$), the physical sequential hazard satisfies*
$$
\sum_{k = 1}^{2D - 3} -\log\!\Bigl(1 - \Pr_{I_D}\bigl(C_D(n - k) > k + 2 \;\big|\; M \mid n,\; E_0,\; S_{< k}\bigr)\Bigr)
\;\le\; \alpha \cdot (2\kappa + o(1)) L
\tag{17}
$$
*(note that under the independent product law $\mathbb{P}_*$, Harris's inequality makes the left-hand side $\le (2\kappa + o(1)) L$, corresponding to $\alpha = 1$). Then*
$$
\bigl|I_D \cap S(D)\bigr| \;\ge\; D^{2 - 2\alpha\kappa - o(1)} \;\longrightarrow\; \infty,
$$
*producing infinitely many genuine witnesses to Erdős–Selfridge Problem #647 ($H_2$).*

*Proof.* On $I_D = (D^2/2, D^2]$, $|I_D| = (1/2 + o(1)) D^2$. Because $\log M = O(L/\log L) = o(L)$ and $E_0$ uses only primes $\le w = L^{1.95}$ with expected hit count $O(H\log L)$ and Bonferroni log-modulus $O(H(\log L)^2) = o(L)$, ordinary CRT transfer on $I_D$ gives $\Pr_{I_D}(M \mid n \text{ and } E_0) = \frac{1}{M}\prod_{y < p \le w}(1 - H/p)(1 + o(1)) = \exp(-o(L))$. Telescoping $\Pr_{I_D}(S(D) \mid M \mid n, E_0) = \prod_{k = 1}^{2D - 3}(1 - \Pr_{I_D}(C_D(n - k) > k + 2 \mid M \mid n, E_0, S_{< k}))$ via (17) yields $|I_D \cap S(D)| \ge \frac{1}{2} D^2 \exp(-2\alpha\kappa L - o(L)) = D^{2 - 2\alpha\kappa - o(1)}$. Since $\alpha < 1/\kappa \implies 2 - 2\alpha\kappa > 0$, this tends to $\infty$, and every $n \in I_D \cap S(D)$ satisfies $2D - 2 < n < (D + 1)^2$, hence solves #647 by [`full-divisor-period.md`](../../second/full-divisor-period.md) Eq. (1). $\square$

---

## 6. Reproducible Verification Summary

All calculations were executed strictly single-threaded (`OMP_NUM_THREADS=1`, 1 CPU core, runtime ~13s):

```bash
python3 research/neon-round/positive-localization/verify_positive.py | tee research/neon-round/positive-localization/verify_positive.txt
```

Key verified outputs from [`verify_positive.txt`](verify_positive.txt):
- **Core constants (to $< 10^{-12}$):** $b = e\log 2 = 1.884169385364$, $1/b = 0.530737845423$, $2b - 2 = 1.768338770727 < b$ (margin $0.115831$), $\kappa = 0.741001587669$, $1/\kappa = 1.349524773822$, $\alpha = 2.988206297808 = I_{\mathrm{Pois}}(\alpha/\log 2)$ (err $4.44\times 10^{-16}$), $c_* = (b - 1)\log 2 = 0.612859516602$, $C'_* = c_*/b^2 = 0.172631899189$.
- **Theorem 1:** Positive Gronwall margins $E_{\mathrm{main}} - E_{\mathrm{err}}(i) > \frac{1}{2}\lambda_0 > 0$ verified across all shells $i = 1, \dots, m$ for $\beta \in [1.0, 1.88]$; exact Charlier Jacobi minimum eigenvalue verified above $(\sqrt{\mu} - \sqrt{R})^2 \ge \mu - 2\sqrt{\mu R}$; exact 6-variable degree-1 Rayleigh quotient verified above the additive-coordinate bound.
- **Theorem 2:** Non-identical subset perturbation $\mathbb{Q}(B)$ verified across all $2^{12} = 4096$ states on 12 primes $[101, \dots, 157]$ at ranks $R = 1, 2, 3, 4$: $\sum \mathbb{Q} = 1$, $\mathbb{Q}(\mathbf{0}) = 0$, $\min \mathbb{Q} = 0$, and max moment error over all $794$ subsets $|T| \le 4$ is $4.44\times 10^{-16}$.
- **Theorem 3:** Closed forms $\Psi(2) = e^{-\gamma} = 0.561459$ and $\Psi(4) = e^{-3\gamma}/3 = 0.058998$ match exact subset-sum DP Monte Carlo ($N = 12{,}000$: $0.5574 \pm 0.0027$ and $0.0598 \pm 0.0013$); critical saddle $\Psi(e) = 0.2884 \pm 0.0026$ with $\Psi(e; \theta_0) \in [0.2855, 0.2940]$ (relative amplitude $2.95\%$). All sub-power $s(D)$ parameter inequalities ($\theta^{1 - s} 2^{s - e} = 0.4816 < 1$, uniform $1/5$-moment exponent $\le -0.0768 < 0$, $\Lambda_{j_0} = 0.4979 < 0.6$) verified.
- **Theorem 4:** Complete phase diagram tabulated across $u \in [0.25, \alpha]$, confirming the Case 1A/1B split at $u = \frac{9}{19} b = 0.892501$ and the $u = 1$ jump from $0.46$ to $0.530738$ inside $D_0 = \exp(V^{10/19})$.
