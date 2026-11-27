# Positive-Side Analysis of the First-Death Cutoff $d_*(n)$: Exact Physical-Interval Accounting, Divisor Switching in $(d, t)$, Slackened Extension, and Quantitative Barriers

**Scope & dialogue.** This note investigates the positive side of Erdős–Selfridge #647 ($H_2$) via the **first cutoff $d$** at which an integer $n$ is lost from the uncorrected strong complete divisor sieve $2 B_d(n - k) \le k + 2$, in direct dialogue with the opposing negative-side analysis in [`research/second/death-negative/README.md`](../death-negative/README.md), the multiscale localization theorem of [`research/second/transfer-improvement/multiscale.md`](../transfer-improvement/multiscale.md), and the localized sharp-rate bounds of [`research/second/entropy/README.md`](../entropy/README.md) and [`research/second/stopped-transfer.md`](../stopped-transfer.md). **No solution to Erdős–Selfridge #647 (no genuine witness $n > 24$ with $d_*(n) > \lfloor\sqrt{n}\rfloor$) and no exponent improvement past $\delta = 1/(e\log 2) = 0.5307378\ldots$ is claimed.** Instead, we establish exact physical-interval incoming/outgoing and correlation laws, dissect $(d, t)$ divisor switching and its prime/composite asymmetry, prove a slackened single-step extension together with the exact convexity invariant blocking $\delta > 1/(e\log 2)$, substantiate four quantitative barriers blocking H2 via first-death telescoping, and reuse existing finite datasets to compute exact first-death cutoffs across all 14 Lucas-certified champions above $10^{22}$ and all 34 14-prime shell records.

---

## Executive Summary of Results

1. **Theorem 1 (Exact Physical-Interval First-Death Telescoping, Parity Collapse, Strict Monotonicity, and Localized Correlation Law):** On any dyadic physical interval $I = (X, 2X]$ ($X \ge 8$) and cutoffs $1 \le D_0 < D \le \lfloor\sqrt{2X}\rfloor$:
   - *(Parity collapse & exact multiplicity weighting)* For every $d \ge 3$, $n \in S^{\mathrm{str}}(d - 1) \subseteq 2\mathbb{Z}$ collapses the two forced endpoints $d t + 2 B_{d - 1}(d t) - 2 + \epsilon$ ($\epsilon \in \{0, 1\}$) to the **unique** candidate $n(d, t) := d t + k(d, t)$ with $k(d, t) := 2 B_{d - 1}(d t) - 2 + \mathbf{1}_{2 \nmid d t}$, giving
     \[
     \bigl|I \cap S^{\mathrm{str}}(D)\bigr|
     \;=\; \bigl|I \cap S^{\mathrm{str}}(D_0)\bigr|
     \;-\; \sum_{d = D_0 + 1}^{D} \sum_{\substack{t \ge 1 \\ n(d, t) \in I}} \frac{\mathbf{1}\bigl\{\, n(d, t) \in S^{\mathrm{str}}(d - 1) \,\bigr\}}{W_d\bigl(n(d, t)\bigr)},
     \tag{1}
     \]
     where $W_d(n) \in \{1, 2\}$ (matching [`death-negative/README.md`](../death-negative/README.md) Theorem 1(1)).
   - *(Sharp zero-tie & order-preservation threshold)* For every $\varepsilon > 0$ and all sufficiently large $X$, every cutoff $d \ge (\log X)^{\sqrt{e} + \varepsilon}$ ($\sqrt{e} = 1.64872127\ldots$, refining the threshold $C_0(\log X)^{\sqrt{e}}$ of [`death-negative/README.md`](../death-negative/README.md) Theorem 1(2)) satisfies $2 B_{d - 1}(m) < d - 1$ uniformly for all $m \le 2X$. Hence **$W_d(n) \equiv 1$ identically**, **$t \mapsto n(d, t)$ is strictly increasing** on $1 \le t \le 2X/d$, and the candidate count $T_d(I) := \#\{t \ge 1 : n(d, t) \in I\}$ obeys $|T_d(I) - X/d| \le 2$. Conversely, at $d = \lfloor(\log X)^{\sqrt{e} - \varepsilon}\rfloor$, smooth LCMs $m \le 2X$ attain $B_{d - 1}(m) > (d + 2)/2$, and we independently verified `death-negative`'s explicit 73-digit double tie $W_{167}(n_0) = 2$ at $k \in \{1, 168\}$.
   - *(Exact multiplicative correlation law & unconditional two-sided localized bounds)* Defining the arithmetic first-death correlation ratio $\mathcal{C}_d(I) := \frac{|I \cap \mathcal{D}_d| / T_d(I)}{|I \cap S^{\mathrm{str}}(d - 1)| / X}$ (and $\mathcal{C}_d^{\mathrm{even}}(I) := \frac{1}{2}\mathcal{C}_d(I)$ on even integers), we have the exact identity
     \[
     \bigl|I \cap S^{\mathrm{str}}(D)\bigr|
     \;=\; \bigl|I \cap S^{\mathrm{str}}(D_0)\bigr|
     \cdot \prod_{d = D_0 + 1}^{D}\!\left(1 - \frac{T_d(I)}{X}\,\mathcal{C}_d(I)\right)
     \qquad\bigl(C_0(\log X)^{\sqrt{e}} < D_0 < D \le \lfloor\sqrt{2X}\rfloor\bigr).
     \tag{2}
     \]
     Combining [`entropy/README.md`](../entropy/README.md) Theorem 1(2) with [`death-negative/README.md`](../death-negative/README.md) Theorem 2A yields unconditionally for every fixed $\varepsilon \in (0, 1/4)$, $D_0 = \lfloor(\log X)^2\rfloor$, and $e^{100} \le D \le \exp(c(\varepsilon)\sqrt{\log X})$ ($\log D \gg \log D_0$):
     \[
     c_{\mathrm{up}} - o(1)
     \;\le\; \frac{1}{\log(D/D_0)}\sum_{d = D_0 + 1}^{D}\bigl(-\log(1 - \lambda_d(I))\bigr)
     \;\le\; 2\kappa + \varepsilon
     \;=\; 1.48200317\ldots + \varepsilon,
     \tag{3}
     \]
     showing **sub-unit harmonic average correlation on even integers** ($\mathcal{C}_d^{\mathrm{even}}(I) \le \kappa + \varepsilon/2 = 0.74100\ldots + \varepsilon/2 < 1$). Extending the upper bound in (3) to $D = \lfloor\sqrt{2X}\rfloor$ with **any $\alpha < 2$** (margin $2 - 2\kappa = 0.5179968\ldots$) yields $\ge X^{1 - \alpha/2 - o(1)}$ genuine H2 witnesses in $(X, 2X]$; extending it with **any finite $\alpha$** to $D = X^{1/(2\alpha)}$ yields polynomial $s(D) \le D^{2\alpha}$.

2. **Theorem 2 (Structural Anatomy of $(d, t)$ Divisor Switching — Prime Linearity vs. Composite Non-Separability):**
   - *($m$-rank switch)* Writing $m = d t$ with $d = \delta_{r + 1}(m)$ ($r = B_{d - 1}(m)$) turns the forced endpoints into an arithmetic progression of step $2$ in divisor rank $r$ ($n_r(m) = m + 2r - 2 + \mathbf{1}_{2 \nmid m}$), independent of $d$. Any even forced modulus $Q_0 \mid n$ selects a single residue class $2r \equiv 2 - \mathbf{1}_{2 \nmid m} - m \pmod{Q_0}$ of density $2/Q_0$, directly explaining the parity factor $2$ in $\mathcal{C}_d(I) = 2\mathcal{C}_d^{\mathrm{even}}(I)$.
   - *(Fixed-$t$ switch & composite coupling)* For prime cutoffs $d = p$, $B_{p - 1}(p t) = B_{p - 1}(t)$ is piecewise constant between consecutive divisors of $t$, making $n(p, t) = t p + k_r$ linear in $p$ (and bijecting $k = 1$ prime deaths to $D_0$-rough integers via $P^-(t) \ge p$). Yet prime cutoffs carry only $o(\log D)$ of the death hazard (empirically confirmed in [`high_d_probe.txt`](high_d_probe.txt) and proved unconditionally on $M \mid n$ in [`death-negative/README.md`](../death-negative/README.md) Theorem 3), while **composite cutoffs $d = a b$** carry $100\%$ of the $(2\kappa + o(1))\log D$ hazard and couple $(d, t)$ non-separably through the truncated divisor lattice $B_{d - 1}(d t)$ (e.g., $B_{d - 1}(d t) = \sum_{a \mid d,\, a < d} B_{\lfloor(d - 1)/a\rfloor}(t)$ for $(d, t) = 1$).
   - *(Smooth-part ticking time bombs)* Because $|I \cap S^{\mathrm{str}}(D_0)| / |I \cap \mathcal{S}^{\mathrm{sm}}(D_0)| = D_0^{2(c_0 - \kappa) + o(1)} = D_0^{1.15755\ldots + o(1)}$, almost every element of $S^{\mathrm{str}}(D_0)$ already fails $2\tau((n - k)_{\le D_0}) \le k + 2$ and dies past $D_0$ purely from composite products of primes $\le D_0$. On $\mathcal{S}^{\mathrm{sm}}(D_0)$, no shift without a prime factor in $(D_0, d]$ can ever die at $d > D_0$.

3. **Theorem 3 (Slackened First-Death Extension Beyond the Unslackened Additive Barrier, and the Exact $e\log 2$ Convexity Invariant):**
   - While unslackened additive telescoping on $S^{\mathrm{str}}(D_0)$ stalls at $D_1 < e^{1/(2\kappa)} D_0 = 1.963566\ldots D_0$, on [`multiscale.md`](../transfer-improvement/multiscale.md)'s slackened smooth-part set $\mathcal{M}(D_0)$ ($D_0 = \exp(L_0)$, $L_0 = (\log X)^{\delta_0}$, $\beta_0 = 1/\delta_0 > e\log 2$, multiplicative slack $L_0^{\epsilon_0}$ on $H_m < k \le K$), single-step extension conditioned on a fixed-prefix avoidance event $E_{\mathrm{new}}$ reaches **$D_1 = D_0^A$** for any fixed $A > 1$ (and up to $A = L_0^{\theta}$ for small $\theta(\epsilon_0) > 0$, multiplying $D_0$ by $D_0^{L_0^\theta - 1} \to \infty$!).
   - **Exact Convexity Barrier:** Nonetheless, **no** two-stage (or finite-stage) slackened extension of `multiscale.md` can cross $\delta = 1/(e\log 2)$: opening slack $L_0^{\epsilon_0}$ costs $\beta_0 > e\log 2 + \epsilon_0$, while absorbing $L_1 = L_0^{1 + \theta}$ into $L_0^{\epsilon_0}$ requires $\epsilon_0 > \theta\min_{s > 0}(2^s / s) = \theta\, e\log 2$; adding gives $\beta_0 > (1 + \theta) e\log 2$, forcing $\delta_1 = (1 + \theta)/\beta_0 < 1/(e\log 2)$ strictly.

4. **Theorem 4 (Four Substantiated Quantitative Barriers to H2 via First-Death Telescoping):**
   - *Single-cutoff density inversion* ($2\kappa = 1.48200\ldots > 1 \implies T_d(I) / |I \cap S^{\mathrm{str}}(d - 1)| \asymp d^{2\kappa - 1} \to \infty$, persisting on every progression $M \mid n$ with $M \le X^{1/2}$).
   - *Frozen-relaxation additive collapse & $X^{-\kappa}$ accuracy demand* (fixed outer relaxations $E_d = S^{\mathrm{str}}(D_*)$ telescope back to $D_m \le O(D_*)$; single-step additive subtraction from $D_0$ to $\lfloor\sqrt{2X}\rfloor$ needs relative accuracy $< (D_0 / \sqrt{2X})^{2\kappa} = X^{-0.74100\ldots + o(1)}$).
   - *Adaptive survival-conditioning / shell-modulus conservation barrier* (retaining $n(d, t) \in S^{\mathrm{str}}(d - 1)$ inside $(d, t)$ above $\exp(c\sqrt{\log X})$ requires congruence log-modulus $\Omega((\log d)^2) \gg \log X$ by [`entropy/README.md`](../entropy/README.md) §3 and hits the CRT dispersion obstructions of [`dispersion/README.md`](../dispersion/README.md), while forgetting congruence structure fails by [`death-negative/README.md`](../death-negative/README.md) Theorem 2A).
   - *Composite non-separability & square-root diagonal obstructions* (connecting directly to [`death-negative/README.md`](../death-negative/README.md) §4).

5. **Finite-Interval Scans & Existing-Data Reuse:** Exact incremental $(d, t)$ sweeps on $(10^6, 2\cdot 10^6]$, $(10^7, 2\cdot 10^7]$, $(5\cdot 10^7, 10^8]$ ([`first_death_scan.txt`](first_death_scan.txt)), exact full-period sweeps through $P_{17} = 12{,}252{,}240$ and progression sweeps to $d = 2048$ ([`high_d_probe.txt`](high_d_probe.txt)), plus exact first-death cutoffs $d_*(n)$ computed across all **14 Lucas-certified champions** in [`research/second/descent/certs/`](../descent/certs/) (including the global $N = 21$ record $n = 298029777781172668751520$, which dies at prime $d_*(n) = 43$ at $k = 4$, followed by seven consecutive composite cutoffs $500, 566, 591, 873, 16208, 27262, 93759$) and cross-checked on all **34 14-prime endpoints** in [`research/second/divisors/joint-shell.jsonl`](../divisors/joint-shell.jsonl) ([`reuse_and_tie_check.txt`](reuse_and_tie_check.txt)).

---

## 1. Theorem 1: Exact Physical-Interval First-Death Accounting & Correlation Law

For $m \ge 1$ and $d \ge 0$, write $B_d(m) := \sum_{1 \le j \le d}\mathbf{1}_{j \mid m}$ (with $B_0(m) = 0$) and define the nested uncorrected strong complete sieve sets
\[
S^{\mathrm{str}}(d) \;:=\; \Bigl\{n \in \mathbb{Z}_{>0} : \forall\, 1 \le k < n,\;\; 2 B_d(n - k) \le k + 2\Bigr\},
\qquad
\mathcal{D}_d \;:=\; S^{\mathrm{str}}(d - 1) \setminus S^{\mathrm{str}}(d) \quad (d \ge 2).
\]
For any integer $n > 2$, its **first-death cutoff** is $d_*(n) := \min\{d \ge 2 : n \notin S^{\mathrm{str}}(d)\} = \min_{1 \le k < n} \delta_{\lfloor k/2 \rfloor + 2}(n - k)$, where $\delta_r(m)$ denotes the $r$-th smallest positive divisor of $m$ ($\delta_r(m) = +\infty$ if $r > \tau(m)$). Because $2 B_d(m) \le 2d \le k + 2$ whenever $k \ge 2d - 2$, on any physical dyadic interval $I = (X, 2X]$ with $2D - 2 \le X$ (in particular for all $D \le \lfloor\sqrt{2X}\rfloor$ once $X \ge 8$), membership in $S^{\mathrm{str}}(D)$ tests only positive arguments $n - k \in (X - 2D + 3, 2X - 1]$ and coincides identically with the periodic test $2 B_D(n - k) \le k + 2$ for all $k \ge 1$. Moreover, by divisor pairing ($\tau(m) \le 2 B_D(m)$ for $0 < m < (D + 1)^2$), **every** $n \in (X, 2X] \cap S^{\mathrm{str}}(\lfloor\sqrt{2X}\rfloor)$ satisfies $\tau(n - k) \le k + 2$ for all $1 \le k < n$ and is a genuine H2 witness above $24$ for $X \ge 24$.

**Theorem 1.** *Let $I = (X, 2X]$ with $X \ge 8$, and let $1 \le D_0 < D \le \lfloor\sqrt{2X}\rfloor$.*
1. *(Exact parity-collapsed identity)* *For every $d \ge 3$, every $n \in \mathcal{D}_d$ is even, and any failing shift $k$ of $n$ at cutoff $d$ with $m := n - k = d t$ ($t \ge 1$) uniquely forces*
   \[
   k \;=\; k(d, t) \;:=\; 2 B_{d - 1}(d t) - 2 + \mathbf{1}_{2 \nmid d t},
   \qquad
   n \;=\; n(d, t) \;:=\; d t + k(d, t).
   \]
   *With tie multiplicity $W_d(n) := \#\{t \ge 1 : n(d, t) = n\} \in \{1, 2\}$, equation (1) holds identically.*
2. *(Sharp zero-tie & strict-monotonicity threshold)* *For every fixed $\varepsilon > 0$ and all sufficiently large $X$, every cutoff $d \ge (\log X)^{\sqrt{e} + \varepsilon}$ ($\sqrt{e} = 1.64872127\ldots$) satisfies $2 B_{d - 1}(m) < d - 1$ uniformly for all $1 \le m \le 2X$. Consequently, for all such $d$:*
   - *$W_d(n) \equiv 1$ identically on $I \cap \mathcal{D}_d$;*
   - *the map $t \mapsto n(d, t)$ is strictly increasing on $1 \le t \le 2X/d$;*
   - *the candidate count $T_d(I) := \#\{t \ge 1 : n(d, t) \in I\}$ satisfies $|T_d(I) - X/d| \le 2$.*

   *The exponent $\sqrt{e}$ is sharp on $1 \le m \le 2X$: at $d = \lfloor(\log X)^{\sqrt{e} - \varepsilon}\rfloor$, smooth LCMs $m \le 2X$ attain $B_{d - 1}(m) > (d + 2)/2$.*
3. *(Exact correlation product & unconditional two-sided localized bounds)* *For $C_0(\log X)^{\sqrt{e}} < D_0 < D \le \lfloor\sqrt{2X}\rfloor$, letting $\lambda_d(I) := |I \cap \mathcal{D}_d| / |I \cap S^{\mathrm{str}}(d - 1)|$ and $\mathcal{C}_d(I) := \frac{|I \cap \mathcal{D}_d|/T_d(I)}{|I \cap S^{\mathrm{str}}(d - 1)|/X} = 2\mathcal{C}_d^{\mathrm{even}}(I)$, we have $\lambda_d(I) = \frac{T_d(I)}{X}\mathcal{C}_d(I) = \frac{\mathcal{C}_d(I)}{d}(1 + O(d/X))$ and the exact product (2). For every fixed $\varepsilon \in (0, 1/4)$, there exists $c(\varepsilon) > 0$ such that at $D_0 = \lfloor(\log X)^2\rfloor$ and every $D \in [e^{100}, \exp(c(\varepsilon)\sqrt{\log X})]$ with $\log D \gg \log D_0$, the two-sided harmonic correlation bound (3) holds unconditionally on $I = (X, 2X]$.*

### Proof of Theorem 1

**Part 1:** At $d = 2$, $B_1(2t) = 1$ forces $k = 1$ and removes all odd integers $\ge 3$, so $S^{\mathrm{str}}(d - 1) \subseteq S^{\mathrm{str}}(2) = 2\mathbb{Z}_{>0}$ for all $d \ge 3$. Passing at $d - 1$ and failing at $d$ via $m = n - k = d t$ requires $2 B_{d - 1}(d t) \le k + 2 < 2 B_d(d t) = 2 B_{d - 1}(d t) + 2$, forcing $k \in \{2 B_{d - 1}(d t) - 2, 2 B_{d - 1}(d t) - 1\}$. Since $2 B_{d - 1}(d t) - 2$ is even and $n = d t + k$ must be even, the parity of $k$ must match $d t \bmod 2$, uniquely selecting $k(d, t)$ and $n(d, t)$. If $W_d(n) \ge 3$ with $1 \le k_1 < k_2 < k_3$ all congruent to $n \pmod d$, then $k_3 \ge k_1 + 2d \ge 2d + 1 > 2d - 2$, contradicting $2 B_d(n - k_3) \le 2d \le k_3 + 2$. Weighting each $(d, t)$ pair with $n(d, t) \in I \cap S^{\mathrm{str}}(d - 1)$ by $1/W_d(n(d, t))$ counts each $n \in I \cap \mathcal{D}_d$ exactly once, proving (1).

**Part 2:** Set $y := \log(2X)\log\log(2X)$. For any $1 \le m \le 2X$, every divisor $j \le d - 1$ of $m$ is either $y$-smooth or divisible by some prime $p > y$ dividing $m$. Because $\prod_{p \mid m,\, p > y} p \le 2X$, there are at most $\frac{\log(2X)}{\log y}$ primes $p > y$ dividing $m$, each dividing at most $(d - 1)/p < d/y$ integers in $[1, d - 1]$. Hence
\[
B_{d - 1}(m) \;\le\; \Psi(d - 1, y) \;+\; \frac{d\,\log(2X)}{y\log y} \;=\; \Psi(d - 1, y) + o(d).
\]
For $d \ge (\log X)^{\sqrt{e} + \varepsilon}$, $u := \frac{\log(d - 1)}{\log y} \ge \sqrt{e} + \varepsilon - o(1) > \sqrt{e}$. By the Dickman asymptotic $\Psi(d - 1, y) \sim d\,\rho(u)$ (using $\rho(u) = 1 - \log u$ on $[1, 2]$, where $\rho(\sqrt{e}) = 1/2$, and monotonicity of $\rho$), we obtain $B_{d - 1}(m) \le (1/2 - c_\varepsilon) d < (d - 1)/2$ for all large $X$. (See also the complementary four-line Mertens proof in [`death-negative/README.md`](../death-negative/README.md) lines 92–103 giving the sharper non-$\varepsilon$ form $d > C_0(\log X)^{\sqrt{e}}$.)

From $2 B_{d - 1}(m) < d - 1$ we deduce all three consequences at once:
- For any $1 \le t_1 < t_2 \le 2X/d$, $k(d, t_1) \le 2 B_{d - 1}(d t_1) - 1 < d - 2$, so
  \[
  n(d, t_2) - n(d, t_1) \;=\; d(t_2 - t_1) + k(d, t_2) - k(d, t_1) \;\ge\; d + 1 - (d - 2) \;=\; 3 \;>\; 0.
  \]
  Thus $t \mapsto n(d, t)$ is strictly increasing, hence injective ($W_d(n) \equiv 1$ on $I \cap \mathcal{D}_d$).
- Because $1 \le k(d, t) \le d - 2$ throughout $d t \le 2X$, every multiple $d t \in (X, 2X - d + 2]$ gives $n(d, t) \in (X, 2X]$, while $n(d, t) \in (X, 2X]$ forces $d t \in (X - d + 2, 2X - 1]$. Comparing the counts of multiples of $d$ in those two intervals yields $\lfloor X/d \rfloor - 1 \le T_d(I) \le \lceil X/d \rceil + 1$, i.e. $|T_d(I) - X/d| \le 2$.

For sharpness on $m \le 2X$, take $d = \lfloor(\log X)^{\sqrt{e} - \varepsilon}\rfloor$ and $y_0 = \frac{1}{2}\log X$. The smooth LCM $m_0 := \prod_{p \le y_0} p^{\lfloor\log(d - 1)/\log p\rfloor}$ has $\log m_0 = \vartheta(y_0) + O(\sqrt{d}\log d) = (\frac{1}{2} + o(1))\log X < \log(2X)$ (since $\sqrt{d} \ll (\log X)^{0.825} = o(\log X)$), while every $y_0$-smooth integer $\le d - 1$ divides $m_0$, giving $B_{d - 1}(m_0) = \Psi(d - 1, y_0) = (\rho(\sqrt{e} - \varepsilon) + o(1)) d > (d + 2)/2$.

**Part 3:** For $d > C_0(\log X)^{\sqrt{e}}$, $W_d(n) \equiv 1$ gives $|I \cap S^{\mathrm{str}}(d)| = |I \cap S^{\mathrm{str}}(d - 1)|(1 - \lambda_d(I))$ with $\lambda_d(I) = \frac{T_d(I)}{X}\mathcal{C}_d(I)$, proving (2) by telescoping. Now take $D_0 = \lfloor(\log X)^2\rfloor$ and $D \in [e^{100}, \exp(c(\varepsilon)\sqrt{\log X})]$ with $\log D \gg \log D_0$. Note first that in [`entropy/README.md`](../entropy/README.md) Theorem 1(2) (line 211), the proved lower bound $|I \cap S(D)| \ge X D^{-2\kappa - \varepsilon/2}$ actually certifies the **uncorrected** inequality $2 B_D(n - k) \le k + 2$ for all $k \ge 1$, hence gives $|I \cap S^{\mathrm{str}}(D)| \ge X D^{-2\kappa - \varepsilon/2}$ directly! Meanwhile, [`death-negative/README.md`](../death-negative/README.md) Theorem 2A gives $|I \cap S^{\mathrm{str}}(D)| = \#\{n \in I : d_*(n) > D\} \ll X D^{-c_{\mathrm{up}}}$ (and trivially $|I \cap S^{\mathrm{str}}(D_0)| \le X$, while $|I \cap S^{\mathrm{str}}(D_0)| \ge X D_0^{-2\kappa - \varepsilon/2}$). Taking $-\log(|I \cap S^{\mathrm{str}}(D)| / |I \cap S^{\mathrm{str}}(D_0)|)$ in (2) gives
\[
c_{\mathrm{up}}\log D - (2\kappa + \varepsilon/2)\log D_0 - O(1)
\;\le\; \sum_{d = D_0 + 1}^{D}\bigl(-\log(1 - \lambda_d(I))\bigr)
\;\le\; (2\kappa + \varepsilon/2)\log D.
\]
Dividing by $\log(D/D_0) = (1 - o(1))\log D$ proves (3). Since $-\log(1 - \lambda_d) \ge \lambda_d = \frac{2\mathcal{C}_d^{\mathrm{even}}(I)}{d}(1 + O(d/X))$, the harmonic average of $\mathcal{C}_d^{\mathrm{even}}(I)$ over $(D_0, D]$ is at most $\kappa + \varepsilon/2 = 0.74100\ldots + \varepsilon/2 < 1$. $\square$

**Consequence (Exact H2 & polynomial-$s(D)$ correlation thresholds).** Because $|I \cap S^{\mathrm{str}}(D_0)| \ge X D_0^{-2\kappa - \varepsilon}$ at $D_0 = \exp(c\sqrt{\log X})$, any unconditional extension of $\frac{1}{\log(D/D_0)}\sum_{d = D_0 + 1}^{D}(-\log(1 - \lambda_d(I))) \le \alpha$ to $D = \lfloor\sqrt{2X}\rfloor$ with **any $\alpha < 2$** yields $|I \cap S^{\mathrm{str}}(\lfloor\sqrt{2X}\rfloor)| \ge X^{1 - \alpha/2 - o(1)} \to \infty$ genuine H2 witnesses (a margin of $2 - 2\kappa = 0.5179968\ldots$ above the localized upper bound in (3)). Extending the bound with any constant $\alpha < \infty$ to $D = \lfloor X^{1/(2\alpha)} \rfloor$ yields $|I \cap S^{\mathrm{str}}(D)| \ge X^{1/2 - o(1)} > 0$, hence polynomial $s(D) \le D^{2\alpha}$.

---

## 2. Theorem 2: Divisor Switching in $(d, t)$ — Structural Anatomy & Composite Coupling

For $D_0 > C_0(\log X)^{\sqrt{e}}$ (where $W_d \equiv 1$), let $\mathcal{L}(D_0, D; I) := \sum_{d = D_0 + 1}^{D} |I \cap \mathcal{D}_d|$ be the exact outgoing count in (1). Switching variables in $m = d t$ yields three complementary structural representations that expose exactly what divisor switching unlocks and where it fails.

**Theorem 2 (Three Switches of $\mathcal{L}(D_0, D; I)$).** *Let $C_0(\log X)^{\sqrt{e}} < D_0 < D \le \lfloor\sqrt{2X}\rfloor$.*
1. *(Switch 1: $m$-ordinal representation & exact parity boost)* *Re-indexing $(d, t) \mapsto (m, d)$ with $m = d t$ and $d = \delta_{r + 1}(m)$ ($r = B_{d - 1}(m)$) gives*
   \[
   \mathcal{L}(D_0, D; I)
   \;=\; \sum_{m \in (X - D,\, 2X]} \; \sum_{\substack{d = \delta_{r + 1}(m) \mid m \\ D_0 < d \le D}}
         \mathbf{1}\Bigl\{\, m + 2r - 2 + \mathbf{1}_{2 \nmid m} \in I \cap S^{\mathrm{str}}(d - 1) \,\Bigr\}.
   \tag{4}
   \]
   *For fixed $m$, the candidate endpoints $n_r(m) := m + 2r - 2 + \mathbf{1}_{2 \nmid m}$ form an arithmetic progression of step $2$ in the divisor rank $r$ alone. For any even forced divisibility modulus $Q_0 \mid n$ (e.g., $Q_0 = 2520$ for $d \ge 15$, $Q_0 = 360360$ for $d \ge 260$), the congruence $Q_0 \mid n_r(m)$ selects the unique residue class $2r \equiv 2 - \mathbf{1}_{2 \nmid m} - m \pmod{Q_0}$ of density $2/Q_0$ (rather than $1/Q_0$), producing the exact parity boost $\mathcal{C}_d(I) = 2\mathcal{C}_d^{\mathrm{even}}(I)$.*
2. *(Switch 2: Fixed-$t$ switching — prime linearity vs. composite non-separability)* *Reversing the summation order to $\sum_t \sum_d$ gives*
   \[
   \mathcal{L}(D_0, D; I)
   \;=\; \sum_{t \in [X/D - 1,\, 2X/D_0]} \; \sum_{\substack{d \in (D_0, D] \\ n(d, t) \in I}}
         \mathbf{1}\Bigl\{\, n(d, t) \in S^{\mathrm{str}}(d - 1) \,\Bigr\}.
   \tag{5}
   \]
   - *On prime cutoffs $d = p$:* $B_{p - 1}(p t) = B_{p - 1}(t)$ identically (as no integer $1 \le j < p$ is divisible by $p$). Thus for each fixed $t$, partitioning $(D_0, D] \cap (X/t, 2X/t]$ at the at most $\tau(t)$ divisors $\delta_r(t)$ of $t$ makes $n(p, t) = t\, p + (2r - 2 + \mathbf{1}_{2 \nmid t})$ **strictly linear in $p$** on each subinterval $(\delta_r(t), \delta_{r + 1}(t)]$. At $r = 1$ ($k = 1$), $B_{p - 1}(t) = 1$ and $2 \nmid t$ hold iff $P^-(t) \ge p$, bijecting all $k = 1$ prime-cutoff candidates to $D_0$-rough integers $m = p t \in I$ with $P^-(m) \in (D_0, D]$ (count $\sim e^{-\gamma} X(\frac{1}{\log D_0} - \frac{1}{\log D})$).
   - *On composite cutoffs $d$:* Whenever $\gcd(d, t) = 1$, every divisor $j < d$ of $d t$ factors uniquely as $j = a b$ with $a \mid d$, $a < d$, and $b \mid t$, $b \le \lfloor(d - 1)/a\rfloor$, giving the coupled bilinear lattice sum
     \[
     B_{d - 1}(d t) \;=\; \sum_{\substack{a \mid d \\ a < d}} B_{\lfloor(d - 1)/a\rfloor}(t)
     \qquad\bigl(\gcd(d, t) = 1\bigr).
     \tag{6}
     \]
     Unlike prime $p$, $n(d, t)$ at composite $d$ is **not** piecewise linear in $d$ (or in $t$) because shifting $d$ alters both the divisor list $\{a \mid d\}$ and the truncation thresholds $\lfloor(d - 1)/a\rfloor$ simultaneously. Yet by [`high_d_probe.txt`](high_d_probe.txt) (composite hazard reaching $90\%$ at $d \in [1024, 2047]$) and [`death-negative/README.md`](../death-negative/README.md) Theorem 3 ($\mathbb{E}_{\mu_M}[N_{\mathrm{prime}}] \ll (\log X)^{2/3}(\log\log X)^3 = o(\log X)$), composite cutoffs account for **$100\%$ of the asymptotic violation mass**.
3. *(Switch 3: Smooth-part ticking time bombs & zero smooth-only deaths on $\mathcal{S}^{\mathrm{sm}}(D_0)$)* *Define the strong $D_0$-smooth-part survivor set $\mathcal{S}^{\mathrm{sm}}(D_0) := \{n > 0 : \forall\, 1 \le k < n,\; 2\tau((n - k)_{\le D_0}) \le k + 2\} \subseteq S^{\mathrm{str}}(D_0)$.*
   - *Every $n \in \mathcal{S}^{\mathrm{sm}}(D_0)$ that dies at any cutoff $d > D_0$ via shift $k$ must have at least one prime factor $p \in (D_0, d]$ dividing $m = n - k$: if $m$ has no prime factor in $(D_0, d]$, then $2 B_d(m) \le 2\tau(m_{\le D_0}) \le k + 2$.*
   - *By contrast, at $D_0 = \exp(c\sqrt{\log X})$, [`entropy/README.md`](../entropy/README.md) Theorem 1 proves $|I \cap S^{\mathrm{str}}(D_0)| \ge X D_0^{-2\kappa - \varepsilon}$ whereas in the model $|S^{\mathrm{str}}(D_0)| / |\mathcal{S}^{\mathrm{sm}}(D_0)| = D_0^{2(c_0 - \kappa) + o(1)} = D_0^{1.15755\ldots + o(1)}$: the overwhelming majority of $S^{\mathrm{str}}(D_0)$ already carries smooth-part violations whose composite divisors $> D_0$ detonate past $D_0$ without any new prime $> D_0$.*

*Proof.* Identities (4)–(6) follow directly from Theorem 1(1)–(2) and unique factorization of divisors of $d t$ when $(d, t) = 1$; for (4), since $n_r(m)$ is always even, $Q_0 \mid n_r(m) \iff (Q_0 / 2) \mid (r - 1 + \frac{m + \mathbf{1}_{2 \nmid m}}{2})$, which specifies a single residue class modulo $Q_0 / 2$, of density $2/Q_0$. Part 3 is immediate from $B_d(m) \le \tau(m_{\le d}) = \tau(m_{\le D_0})$ whenever $m$ has no prime factor in $(D_0, d]$. $\square$

---

## 3. Theorem 3: Slackened First-Death Extension vs. the Exact $e\log 2$ Convexity Invariant

Theorem 2(3) exposes a sharp dichotomy between **unslackened** $S^{\mathrm{str}}(D_0)$ and **slackened smooth-part** survivors such as the [`multiscale.md`](../transfer-improvement/multiscale.md) set $\mathcal{M}(D_0)$:

- On unslackened $S^{\mathrm{str}}(D_0)$, even retaining exact $D_0$-survival inside $\mathcal{D}_d$, the hazard rate $\approx 2\kappa / d$ causes the additive sum $\int_{D_0}^{D_1} \frac{2\kappa}{d}\,dd = 2\kappa\log(D_1/D_0)$ to cross $1$ at $D_1 = e^{1/(2\kappa)} D_0 = 1.963566\ldots D_0$.
- On [`multiscale.md`](../transfer-improvement/multiscale.md)'s zero-centered survivor set $\mathcal{M}(D_0) \subseteq (X, 2X]$ at $D_0 = \lfloor\exp(L_0)\rfloor$ ($L_0 = (\log X)^{\delta_0}$, $\beta_0 \in (e\log 2, 1/\delta_0)$, $H_m = \lfloor L_0^{\beta_0 - 1} \rfloor$, $K = \lfloor L_0^a \rfloor$ with $a > 5$), **every** $n \in \mathcal{M}(D_0)$ satisfies:
  1. $(n - k)_{\le D_0} = g_k = k_{\le w}$ for all $1 \le k \le H_m$, and
  2. $2\tau(g_k)\, L_0^{\epsilon_0}\, U_k^{\le D_0} \le k + 2$ for all $H_m < k \le K$ (built-in multiplicative slack $L_0^{\epsilon_0}$ with any fixed $0 < \epsilon_0 < \beta_0 - e\log 2$).

Can this slack be converted via a single-step first-death extension over the disjoint prime shell $(D_0, D_1]$ to beat `multiscale.md`'s exponent $e\log 2$? **Part 1 proves it achieves an exponentially large jump $D_1 / D_0 = D_0^{L_0^\theta - 1} \to \infty$ (shattering the $1.964 D_0$ unslackened barrier); Part 2 proves a three-line convexity invariant that strictly prevents any such extension from crossing $\delta = 1/(e\log 2)$.**

**Theorem 3 (Slackened Extension & Exact $e\log 2$ Convexity Invariant).**
1. *(Exponential single-step jump on $\mathcal{M}(D_0)$)* *Fix $\beta_0 > e\log 2$, $0 < \epsilon_0 < \beta_0 - e\log 2$, $a > 5$, and $X = \exp(L_0^{\beta_0})$ with $D_0 = \lfloor\exp(L_0)\rfloor$. Put $s_0 := \lceil 2a / \epsilon_0 \rceil$ and $\theta_0 := \min\bigl(\frac{a}{2\cdot 2^{s_0}},\, \frac{\beta_0 - 1}{10}\bigr) > 0$. Then for every $A \in [1, L_0^{\theta_0}]$ and $D_1 := \lfloor D_0^A \rfloor = \lfloor\exp(A L_0)\rfloor$, imposing on the disjoint shell $(D_0, D_1]$ the single avoidance event*
   \[
   E_{\mathrm{new}} \;:=\; \Bigl\{\forall\, p \in (D_0, D_1],\; \forall\, 1 \le k \le k_0(A),\;\; p \nmid (n - k)\Bigr\}
   \qquad \bigl(k_0(A) := \lceil C A^4 \rceil\bigr)
   \]
   *transfers to $\mathcal{M}(D_0) \subseteq (X, 2X]$ with Bonferroni log-modulus $O(A^5 (\log(2A)) L_0) = o(L_0^{\beta_0})$ and yields unconditionally*
   \[
   \#\Bigl\{n \in \mathcal{M}(D_0) : 2\tau\bigl((n - k)_{\le D_1}\bigr) \le k + 2 \;\;\forall\, 1 \le k < n\Bigr\}
   \;\ge\; \frac{1}{2}\, |\mathcal{M}(D_0)|\, A^{-k_0(A) - o(1)} \;=\; X^{1 - o(1)}.
   \tag{7}
   \]
   *(In particular, for every fixed $A > 1$, a positive constant fraction $\gg_A 1$ of $\mathcal{M}(D_0)$ survives all the way to $D_1 = D_0^A$, and $k_0 = 24$ already suffices once $A - 1$ is small, since $\max\{k \ge 1 : 4\tau(k) > k + 2\} = 24$.)*
2. *(Exact convexity invariant blocking $\delta > 1/(e\log 2)$)* *In any two-stage (or finite-stage) slackened extension where Stage 1 opens multiplicative slack $L_0^{\epsilon_0}$ at $D_0 = \exp(L_0)$ within log-modulus budget $L_0^{\beta_0}$ (requiring $\beta_0 > e\log 2 + \epsilon_0$) and Stage 2 absorbs $L_1 = L_0^{1 + \theta}$ into $L_0^{\epsilon_0}$ on $k \in (H_m, K]$ via any moment $s > 0$ (requiring $u - s\epsilon_0 + \theta(2^s - 1) + 1 + \theta \le \beta_0$ at $u = \beta_0$, or $a - s\epsilon_0 + \theta(2^s - 1) < 0$ for $a > 1$), the parameters necessarily satisfy*
   \[
   \beta_0 \;>\; e\log 2 + \epsilon_0 \;>\; e\log 2 + \theta\,\frac{2^s}{s} \;\ge\; (1 + \theta)\,e\log 2,
   \qquad\text{whence}\qquad
   \delta_1 \;:=\; \frac{1 + \theta}{\beta_0} \;<\; \frac{1}{e\log 2} \;=\; 0.5307378\ldots
   \tag{8}
   \]
   *strictly, for every choice of $(\beta_0, \epsilon_0, \theta, s)$.*

### Proof of Theorem 3

**Part 1:** Note first that the exact set $\{k \ge 1 : 4\tau(k) > k + 2\}$ has 14 elements with maximum $24$ (verified exhaustively through $10^5$ in [`reuse_and_tie_check.py`](reuse_and_tie_check.py), and for $k > 10^5$ by $\tau(k) < 4 k^{1/3} \implies 4\tau(k) < 16 k^{1/3} < k + 2$). Let $A \in [1, L_0^{\theta_0}]$ and $D_1 = \lfloor D_0^A \rfloor$, so $\sum_{D_0 < p \le D_1} 1/p = \log A + O(1/L_0)$. Since $(D_0, D_1]$ is disjoint from $[2, D_0]$, the event $E_{\mathrm{new}}$ has model probability $\prod_{D_0 < p \le D_1}(1 - k_0/p) = (1 + o(1)) A^{-k_0}$ and transfers on top of [`multiscale.md`](../transfer-improvement/multiscale.md) via adjacent even/odd Bonferroni polynomials of rank $R_{\mathrm{new}} \asymp k_0 \log(2A) \asymp A^4 \log(2A)$: the resulting CRT terms add log-modulus at most $R_{\mathrm{new}} \log D_1 \ll A^5 (\log(2A)) L_0 \le L_0^{1 + 5\theta_0}\log L_0 = o(L_0^{\beta_0})$ (since $\theta_0 \le (\beta_0 - 1)/10$), well inside the $X^{o(1)}$ budget of [`multiscale.md`](../transfer-improvement/multiscale.md) Eq. (8).

Conditioned on $\mathcal{M}(D_0) \cap E_{\mathrm{new}}$, write $U_k^{\mathrm{new}} := \tau((n - k)_{(D_0, D_1]})$, which has moments $\mathbb{E}[(U_k^{\mathrm{new}})^s \mid E_{\mathrm{new}}] \ll_s A^{2^s - 1}$ (as $D_0 \gg k_0$):
- *$1 \le k \le k_0(A)$:* $E_{\mathrm{new}}$ makes $U_k^{\mathrm{new}} = 1$, so $2\tau((n - k)_{\le D_1}) = 2\tau(g_k) \le k + 2$ deterministically.
- *$k_0(A) < k \le H_m$:* Since $(n - k)_{\le D_0} = g_k$, Markov at $s = 2$ bounds the conditional failure sum by $\sum_{k > k_0(A)} (\frac{2\tau(k)}{k + 2})^2 \mathbb{E}[(U_k^{\mathrm{new}})^2 \mid E_{\mathrm{new}}] \ll A^3 \frac{(\log k_0)^3}{k_0} < \frac{1}{4}$ for $C$ large enough.
- *$H_m < k \le K$:* Since $2\tau((n - k)_{\le D_0}) \le (k + 2)/L_0^{\epsilon_0}$, failing at $D_1$ requires $U_k^{\mathrm{new}} > L_0^{\epsilon_0}$. Markov at $s = s_0 = \lceil 2a/\epsilon_0 \rceil$ bounds the conditional failure sum by $K\, L_0^{-\epsilon_0 s_0} A^{2^{s_0} - 1} \ll L_0^{a - 2a + \theta_0 (2^{s_0} - 1)} \le L_0^{-a/2} = o(1)$.
- *$K < k < n$:* The far-tail $d_4$ bound at $D_1$ gains at most $A^3 \le L_0^{3\theta_0}$ against $K = L_0^a$ ($a > 5$, $3 + 3\theta_0 < a$), remaining $o(1)$.

Transferring the one-shift Markov upper bounds on $(D_0, D_1]$ (each requiring only $O(1)$ primes $\le D_1$, hence modulus $D_1^{O(1)} = X^{o(1)}$) leaves at least $\frac{1}{2}|\mathcal{M}(D_0) \cap E_{\mathrm{new}}| \ge \frac{1}{2}|\mathcal{M}(D_0)| A^{-k_0(A) - o(1)}$ survivors, proving (7).

**Part 2:** Both Stage-2 formulations ($1 + \theta\cdot 2^s \le s\epsilon_0$ at the corner $u = \beta_0$, or $a + \theta(2^s - 1) < s\epsilon_0$ with $a > 1$) give $s\epsilon_0 > \theta\cdot 2^s$ (since $a > 1 > \theta$ or $1 > 0$). Dividing by $s > 0$ yields $\epsilon_0 > \theta (2^s / s) \ge \theta\min_{s' > 0}(2^{s'}/s') = \theta\, e\log 2$. Adding Stage 1's requirement $\beta_0 > e\log 2 + \epsilon_0$ gives $\beta_0 > (1 + \theta)\,e\log 2$, proving (8). $\square$

---

## 4. Theorem 4: Four Substantiated Quantitative Barriers to First-Death Telescoping

Combining Theorems 1–3 with [`entropy/README.md`](../entropy/README.md), [`dispersion/README.md`](../dispersion/README.md), and [`death-negative/README.md`](../death-negative/README.md) isolates the four concrete barriers preventing first-death telescoping from certifying a genuine witness $n < (D + 1)^2$ or breaking $\delta = 1/(e\log 2)$:

1. **Barrier 1 (Single-Cutoff Density Inversion: $2\kappa = 1.482003\ldots > 1$).**
   At every large cutoff $d$, the raw candidate count in $I = (X, 2X]$ is $T_d(I) = X/d + O(1)$, whereas the incoming survivor set has size $|I \cap S^{\mathrm{str}}(d - 1)| \approx X\, d^{-2\kappa}$ (and is unconditionally $\ll X d^{-c_{\mathrm{up}}}$ up to $\exp(\eta\sqrt{\log X})$). Because **$2\kappa > 1$**, even a **single** cutoff $d$ produces $d^{2\kappa - 1} = d^{0.48200\ldots}$ times more candidate endpoints $n(d, t)$ than the entire surviving population! Restricting to any progression $M \mid n$ with $M = \prod_{p \le y} p^{b_p} \le X^{1/2}$ ($y \ll \log X / \log\log X$) does **not** remove this inversion: for every $d \ge \exp((\log X)^\varepsilon)$ ($\log d \gg \log y$), the conditional survival density on $M \mid n$ remains $d^{-2\kappa + o(1)}$ ([`arithmetic-mean.md`](../arithmetic-mean.md), where $1/\log y$ cancels $\log y$), while the single-cutoff candidate count on $M \mid n$ is still $\ge \frac{X}{M d}$, preserving the exact $d^{2\kappa - 1} \to \infty$ inversion. Thus **no** unconditioned $(d, t)$ bound can step even from $D_0$ to $D_0 + 1$.

2. **Barrier 2 (Frozen-Relaxation Additive Collapse & Exponential Accuracy Demand).**
   Suppose in (1) we replace the shrinking survival test $n(d, t) \in S^{\mathrm{str}}(d - 1)$ by any fixed outer relaxation $E_d = S^{\mathrm{str}}(D_*)$ ($D_* \le D_0$) of density $\delta(D_*) \approx D_*^{-2\kappa}$. Summing over any partition $D_* = D_0 < D_1 < \dots < D_m$ yields
   \[
   \sum_{j = 1}^{m} \sum_{d = D_{j - 1} + 1}^{D_j} \sum_{\substack{t \\ n(d, t) \in I}} \mathbf{1}_{n(d, t) \in S^{\mathrm{str}}(D_*)}
   \;\asymp\; X\, D_*^{-2\kappa} \sum_{j = 1}^{m} \log\frac{D_j}{D_{j - 1}}
   \;=\; X\, D_*^{-2\kappa}\,\log\frac{D_m}{D_*},
   \]
   which telescopes back to the single-step bound and exceeds $|I \cap S^{\mathrm{str}}(D_*)|$ as soon as $D_m / D_* > e^{1/C} = O(1)$ (specifically $e^{1/(2\kappa)} = 1.963566\ldots$ at the exact unslackened rate). Conversely, if one retains $n(d, t) \in S^{\mathrm{str}}(d - 1)$ inside a one-shot additive bound from $D_0$ to $D_1$, the true sum $\sum_{d = D_0 + 1}^{D_1} |I \cap \mathcal{D}_d|$ equals $\bigl(1 - (D_0/D_1)^{2\kappa}\bigr)|I \cap S^{\mathrm{str}}(D_0)|$, so any additive upper bound on $\mathcal{L}(D_0, D_1; I)$ becomes trivial unless its relative error is strictly smaller than $(D_0/D_1)^{2\kappa}$ — i.e., **$o(X^{-0.74100\ldots})$** at $D_0 = \exp(c\sqrt{\log X}),\, D_1 = \lfloor\sqrt{2X}\rfloor$.

3. **Barrier 3 (Adaptive Survival-Conditioning & Shell-Modulus Conservation).**
   Multiplicative telescoping via (2) eliminates the $X^{-0.741}$ accuracy demand: proving $\mathcal{C}_d(I) \le \alpha < 2$ on average suffices for H2. However, to prove $\mathcal{C}_d(I) = O(1)$ at cutoffs $d \gg \exp(\sqrt{\log X})$, the bounding method must **preserve the adaptive survival condition $n(d, t) \in S^{\mathrm{str}}(d - 1)$** inside the $(d, t)$ sum.
   - *Congruence / Bonferroni representation:* By [`entropy/README.md`](../entropy/README.md) §3 (lines 317–322), encoding survival across fine shells up to $d$ accumulates congruence log-modulus $\log q \ge \Omega((\log d)^2) \gg \log X$ once $\log d \gg \sqrt{\log X}$, while [`dispersion/README.md`](../dispersion/README.md) proves one-shift and two-shift CRT dispersion failures throughout $\exp(L^{2 - \delta})$ (individual moduli with expected count $X/q \ll 1$ cannot be bounded term-by-term).
   - *Cardinality / congruence-forgetting escape:* Dropping congruence structure at any intermediate stage $D_0 = \exp(c\sqrt{\log X})$ fails because [`entropy/README.md`](../entropy/README.md) Corollary 1.1 and [`death-negative/README.md`](../death-negative/README.md) Theorem 2A prove unconditionally that a $1 - \exp(-\Omega(\sqrt{\log X}))$ fraction of all $D_0$-survivors die before $\exp(\eta\sqrt{\log X})$.

4. **Barrier 4 (Composite Non-Separability & Square-Root Diagonal Obstructions).**
   By Theorem 2(2) and [`death-negative/README.md`](../death-negative/README.md) Theorem 3, composite cutoffs carry $100\%$ of the asymptotic death budget, where $B_{d - 1}(d t)$ couples $(d, t)$ non-separably across all divisors of $d$ via (6). Near the square-root diagonal $d \approx \sqrt{n}$, [`death-negative/README.md`](../death-negative/README.md) §4 compiles the signposted counterexamples ([`last-divisor.md`](../divisors/last-divisor.md), [`near-square.md`](../divisors/near-square.md)) showing that exact square-root deaths and $n^{1/4}$-shell deaths cannot be excluded by local diagonal switching alone.

---

## 5. Finite-Interval Measurements, Existing-Data Reuse, and Audit of `death-negative`

All finite calculations below were run single-threaded (1 CPU core) and are independently reproducible via [`first_death_scan.cpp`](first_death_scan.cpp), [`high_d_probe.cpp`](high_d_probe.cpp), and [`reuse_and_tie_check.py`](reuse_and_tie_check.py).

### 5.1 Exact Physical Dyadic Intervals & Full Periods

1. **Brute-force verification of (1):** [`first_death_scan.cpp`](first_death_scan.cpp) checked the incremental $(d, t)$ forced-endpoint sweep against direct evaluation of $2 B_d(n - k) \le k + 2$ for every $n \in (2000, 4000]$ through $D = 100$ (exact match on both $d_*(n)$ and $W_d(n)$).
2. **Unrestricted dyadic intervals ([`first_death_scan.txt`](first_death_scan.txt)):**
   - $(10^6, 2\cdot 10^6]$ ($D = 1414$): $0$ survivors at $D$, $0$ ties ($W_d \ge 2$), $\max d_*(n) = 58$ at $n = 1{,}081{,}080$ ($d_*/\sqrt{n} = 0.0558$).
   - $(10^7, 2\cdot 10^7]$ ($D = 4472$): $0$ survivors at $D$, $0$ ties, $\max d_*(n) = 85$ at $n = 12{,}972{,}960$ ($d_*/\sqrt{n} = 0.0236$).
   - $(5\cdot 10^7, 10^8]$ ($D = 10000$): $0$ survivors at $D$, $0$ ties, $\max d_*(n) = 95$ at $n = 77{,}772{,}240$ ($d_*/\sqrt{n} = 0.0108$). Across $16 \le d \le 10000$, composite cutoffs already supply $54.8\%$ of total hazard (rising monotonically by dyadic bucket: $0\%$ on $[4, 7]$, $15.3\%$ on $[8, 15]$, $17.2\%$ on $[16, 31]$, $56.4\%$ on $[32, 63]$, $76.9\%$ on $[64, 127]$).
3. **Exact full periods through $P_{17} = 12{,}252{,}240$ & high-$d$ progressions ([`high_d_probe.txt`](high_d_probe.txt)):**
   - On $P_{17}$, every prime cutoff satisfies $p\,\lambda_p = \mathbb{E}_{S^{\mathrm{str}}(p - 1)}[|\mathcal{T}_{p - 1}|]$ to machine precision ($4.0000, 5.0000, 5.5000, 6.1818, 6.0625$ at $p = 5, 7, 11, 13, 17$) with $0$ ties throughout $d \le 17$.
   - On $n = 5{,}354{,}228{,}880\, q$ ($q \in [10^6 + 1, 1.2\cdot 10^6]$, $n \approx 5.4\times 10^{15}$, $D_{\max} = 2048$): $\max d_*(n) = 1662$ at $n = 5{,}773{,}015{,}246{,}078{,}080$, $0$ ties, $\mathbb{E}[|\mathcal{T}_d|]$ stabilizes slowly from $5.00$ ($d = 16$) to $7.67$ ($d = 1024$, of which only $1.00$ comes from $k > 12$), while the composite share of dyadic hazard climbs to $73.2\%$ on $[512, 1023]$ and $89.8\%$ on $[1024, 2047]$.

### 5.2 Reused Finite Data: All 14 Lucas-Certified Champions & 34 14-Prime Shell Records

Using the exact stored factorizations in [`research/second/descent/certs/*.json`](../descent/certs/) and direct small-$d$ verification ([`reuse_and_tie_check.txt`](reuse_and_tie_check.txt)):

| Dataset | Count | $d_*(n)$ range | Prime ($P$) | Prime power ($Q$) | Composite ($C$) | Ties ($W_d \ge 2$) | $d_*(n)/\sqrt{n}$ range |
| --- | ---: | --- | ---: | ---: | ---: | ---: | --- |
| [`descent/certs/*.json`](../descent/certs/) ($10^{22}$–$10^{23}$, bulk-first) | 14 | $[41, 895]$ | 8 | 0 | 6 | 0 | $[7.10\times 10^{-11},\, 4.52\times 10^{-9}]$ |
| [`divisors/joint-shell.jsonl`](../divisors/joint-shell.jsonl) ($10^{22}$, all 14 primes) | 34 | $[133, 1585]$ | 4 | 1 | 29 | 0 | $[3.86\times 10^{-12},\, 6.45\times 10^{-9}]$ |

- **Global $N = 21$ champion** ([`cert_N21_global.json`](../descent/certs/cert_N21_global.json), $n = 298029777781172668751520$, $\lfloor\sqrt{n}\rfloor = 545921036214$): dies at prime $d_*(n) = 43$ ($k = 4$, $B_{42}(n - 4) = 3$, $d_*/\sqrt{n} = 7.88\times 10^{-11}$), and its next **seven** earliest shift cutoffs are **all composite**: $500$ ($k = 20$), $566$ ($k = 8$), $591$ ($k = 30$), $873$ ($k = 18$), $16208$ ($k = 16$), $27262$ ($k = 90$), and $93759$ ($k = 9$).
- **Why the prime/composite split differs between datasets:** `descent/certs/` was bulk-first and allowed early compulsory shifts $k \in \{1, 4, 6\}$ to fail at primes $41\text{--}67$; the champions passing $8\text{--}11$ of $K_{14}$ (`cert_N25_K14_8_E200`, `cert_N27_K14_10`, `cert_N34_K14_11`) all die at composite cutoffs ($895 = 5\cdot 179$, $477 = 3^2\cdot 53$, $452 = 2^2\cdot 113$), matching the $30/34$ non-prime ($29$ composite + $1$ prime power, $4$ prime) split on `joint-shell.jsonl`.

### 5.3 Independent Audit & Coordination with `research/second/death-negative/`

We independently audited [`research/second/death-negative/README.md`](../death-negative/README.md) (Theorems 1–3 and §4):
- **Theorem 1 ($W_d \le 2$, sharp $\sqrt{e}$ threshold, and 73-digit $W_{167}(n_0) = 2$ tie):** Independently verified in full. Direct brute-force replay in [`reuse_and_tie_check.py`](reuse_and_tie_check.py) confirms that their 73-digit $n_0$ is divisible by $360360$, has $0$ failures at $d = 166$, and fails at $d = 167$ at exactly the two shifts $k \in \{1, 168\}$ ($B_{166} = 1, 85$). An independent exponent-tuned CRT search across all prime cutoffs $24 \le d \le 166$ found no smaller double-tie cutoff in this family below $d = 167$.
- **Theorem 2 (Power-law tail $D^{-c_{\mathrm{up}}}$ on $I$ and $\mathcal{A}_{K_{14}}^{(b)}(X)$):** The 1D monotone likelihood-ratio coupling ($\nu'(p)/\nu(p) = \frac{h}{h'}p^{1/L}$ increasing while $V^{\le D_{\mathrm{eff}}}$ is coordinatewise decreasing in prime sizes) and the disjoint-prime Selberg $\Lambda^2$ coupling on $\mathcal{P}_{\mathrm{sel}} = (z_1, H] \cup (D, X^{1/100}]$ both check out rigorously; combined with [`entropy/README.md`](../entropy/README.md) Theorem 1(2), Theorem 2A supplies the lower side of our localized correlation law (3).
- **Theorem 3 (Composite-cutoff dominance $\mathbb{E}_{\mu_M}[N_{\mathrm{prime}}] \ll (\log X_0)^{2/3}(\log\log X_0)^3$):** Agrees with our empirical scans and closes the positive-side hope of exploiting prime-cutoff linearity (Switch 2) to control the main death term. (Minor bookkeeping note: on `joint-shell.jsonl`, the $30/34$ non-prime first deaths consist of $29$ non-prime-power composites plus $1$ prime power, with $4$ primes.)

---

## Reproduction

From the workspace root (strictly single-threaded, 1 CPU core):

```sh
c++ -std=c++17 -O3 -Wall -Wextra research/second/death-positive/first_death_scan.cpp -o research/second/death-positive/first_death_scan
./research/second/death-positive/first_death_scan | tee research/second/death-positive/first_death_scan.txt

c++ -std=c++17 -O3 -Wall -Wextra research/second/death-positive/high_d_probe.cpp -o research/second/death-positive/high_d_probe
./research/second/death-positive/high_d_probe | tee research/second/death-positive/high_d_probe.txt

python3 research/second/death-positive/reuse_and_tie_check.py | tee research/second/death-positive/reuse_and_tie_check.txt
```
