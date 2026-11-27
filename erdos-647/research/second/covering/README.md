# Paired-Divisor Covering Systems, Circular Periodicity, and Least Uncovered Integers (Erdős–Selfridge #647)

**Scope and verdict.** This note investigates the complement of Erdős–Selfridge #647 ($N(n) := \#\{1 \le k < n : \tau(n - k) > k + 2\} = 0$ for some $n > 24$) as a **covering system of short residue intervals**, combining single-divisor exclusions $n \bmod d \in [1, \tau(d) - 3]$ with **paired-divisor certificates** $n \bmod d \in [1, 2\tau(d) - 3]$ valid whenever $d < \sqrt{n - k}$, and connecting directly to Equation (6) of [`research/second/arithmetic-mean.md`](../arithmetic-mean.md) and classical covering-system methods (FFKPY 2007, Hough 2015, BBMST 2022).

**We neither prove a global pointwise covering nor produce a witness $n > 24$.** Instead, we establish four theorems that sharpen the covering formulation and expose a fundamental **asymptotic phase inversion** that breaks circular-periodicity approaches:

1. **Theorem 1 (Exact Permanent Forced Divisor):** For every $D \ge 312$, the circular paired-divisor survivor set $\mathcal{S}_2(D)$ has exact greatest common divisor
   \[
   \gcd\!\bigl(\mathcal{S}_2(D)\bigr) = \mathbf{360{,}360} = 2^3 \cdot 3^2 \cdot 5 \cdot 7 \cdot 11 \cdot 13,
   \]
   and **no** larger divisor is forced for any $D$ (proved by explicit all-$k$ profinite witnesses $c \in \widehat{\mathbb{Z}}$ for $p \in \{2, 3, 5, 7, 11, 13\}$ and uniformly for all $p \ge 17$).
2. **Theorem 2 (Unconditional Circular-Periodic Non-Covering & Phase Inversion):** Inside the exact periodic probability space $\mathbb{Z}/L_D\mathbb{Z}$ ($L_D := \operatorname{lcm}(1, \dots, D)$, where prime-power residues are literally independent with zero model-to-arithmetic transfer gap), the paired-divisor survivor density satisfies unconditionally
   \[
   \delta_2(D) \;\ge\; D^{-\beta^* - o(1)}, \qquad \beta^* := 2 c_0 e (\log 2) e^{-2\operatorname{Ein}(\log 2)} = \mathbf{1.5301256\ldots} \;<\; 2,
   \]
   (with an even shorter three-line proof giving $\frac{3}{2} c_0 = 1.979666\ldots < 2$, and the exact tilted Poisson point process $\mathrm{PPP}(2\,dt/t)$ limit giving the closed-form integral $\beta_2^{\mathrm{circ}} = c_0 \int_0^\infty e^{-2\operatorname{Ein}(s)}\,ds = \mathbf{0.9866628\ldots} < 1 < 2$). By contrast, at finite scales $D \le 10^4$, $-\log \delta_2(D)/\log D$ peaks at **$3.283$** ($D = 500\text{–}800$) before turning downward ($3.204$ at $D = 10{,}000$). **Challenging circular periodicity:** even though empirical finite-$D$ densities look like $D^{-3.25} \ll D^{-2}$ and push $n_{\min}(D) \gg D^2$, asymptotically $\delta_2(D) \gg D^{-1.531} \gg D^{-2}$, so circular density alone can **never** force $n_{\min}(D) > D^2$ or cover $[1, D^2]$.
3. **Theorem 3 (Two-Sided Bounds on $n_{\min}(D)$ & Overlapping Pure-Modular Exclusion to $5.49 \times 10^{12}$):** The least uncovered positive integer $n_{\min}(D) := \min(\mathcal{S}_2(D) \cap \mathbb{Z}_{>0})$ satisfies unconditionally
   \[
   \exp\!\left((\log 2 + o(1))\frac{\log D}{\log\log D}\right) \;\le\; n_{\min}(D) \;\le\; \exp\!\Bigl((\log D)^{1 + \alpha + \varepsilon}\Bigr) = \exp\!\Bigl((\log D)^{3.988206\ldots + \varepsilon}\Bigr),
   \]
   with the upper bound extracted from [`research/density/large-primes.tex`](../../density/large-primes.tex) (beating the circular period $L_D = e^{(1+o(1))D}$ down to quasipolynomial in $D$). At finite scales, chaining overlapping pure-modular $\mathcal{S}_2(D)$ intervals with exact $\mathcal{U}_2(200{,}000)$ proves that **no integer in $(720,\; 5{,}494{,}370{,}001{,}120]$ (over $5.49 \times 10^{12}$) even survives size-aware paired-divisor certificates $\mathcal{U}_2$**, excluding all #647 witnesses in $(24,\; 5.494 \times 10^{12}]$ purely by modular congruences up to $D = 27{,}864$ without factoring a single integer.
4. **Theorem 4 (Exact Extension of `arithmetic-mean.md` Eq. (6), Hough/FFKPY/BBMST, Friable Divisors, & Dyadic Truncation):** For squarefree $u$, greedy prime dropping is deterministically exact ($\max_{d \mid u,\, d < \sqrt{u}} \frac{2\tau(d)}{\tau(u)} = 2^{1 - J(u)}$), extending Eq. (6)'s large-prime slice ($19.315\%$ of violations at $\theta \downarrow 1/2$) to a full $\mathrm{PD}(2)$ decomposition on `arithmetic-mean.md`'s progression $M \mid n$: **$33.3\%$** single-divisor $d < \sqrt{m}$, **$33.3\%$** strictly gained by pairing ($19.3\%$ from $J = 1$ via Eq. (6) + $14.0\%$ from $J \ge 2$), and **$33.4\%$** invisible to all paired divisors $d < \sqrt{m}$ ($R_{\mathrm{PD}(2)} = \mathbb{E}_{\mathrm{PD}(2)}[2^{1-J}] = 0.6662 \pm 0.0002$). We also show why BBMST-style small-prime distortion explains $\mathcal{S}_2(D)$'s non-covering despite diverging weight $\sim (\log D)^2$, and quantify the rapid breakdown of dyadic truncation $\mathcal{S}_2([D/2, D])$, friable divisors $\mathcal{S}_2(D, B)$, and single-divisor $\mathcal{S}_1(D)$.

All numerical claims, profinite witnesses, exact constants, and the overlapping exclusion through $5.49 \times 10^{12}$ are verified in $\sim 2.5$ seconds by [`verify_covering.py`](verify_covering.py) (pure Python 3 stdlib).

---

## 1. Definitions and the Circular-Periodicity Distinction

For an integer cutoff $D \ge 2$ with modulus $L_D := \operatorname{lcm}(1, \dots, D) = e^{(1+o(1))D}$, define:
- **Single-divisor modular survivor set:**
  \[
  \mathcal{S}_1(D) := \bigl\{n \in \mathbb{Z} : \forall\, 6 \le d \le D,\;\; n \bmod d \notin [1, \tau(d) - 3]\bigr\}.
  \]
- **Paired-divisor modular survivor set:**
  \[
  \mathcal{S}_2(D) := \bigl\{n \in \mathbb{Z} : \forall\, 2 \le d \le D,\;\; n \bmod d \notin [1, 2\tau(d) - 3]\bigr\},
  \]
  with exact periodic density $\delta_2(D) := |\mathcal{S}_2(D) \bmod L_D| / L_D$ and least uncovered positive integer
  \[
  n_{\min}(D) := \min\bigl(\mathcal{S}_2(D) \cap \mathbb{Z}_{>0}\bigr).
  \]
- **Actual size-aware paired-divisor survivor set:**
  \[
  \mathcal{U}_2(X) := \bigl\{n \in [1, X] : \forall\, 2 \le d < \sqrt{n},\;\; \forall\, 1 \le k \le 2\tau(d) - 3,\;\; (d \mid n - k \implies n - k \le d^2)\bigr\}.
  \]

**Bridge Lemma (Circular vs. Actual Pairing).** *Write $\tau_{\max}(D) := \max_{1 \le d \le D} \tau(d)$. Every actual witness $n$ to Erdős–Selfridge #647 belongs to $\mathcal{U}_2(n)$. Moreover, if $n \in \mathcal{U}_2(n)$ and $n > D^2 + 2\tau_{\max}(D) - 3$, then $n \in \mathcal{S}_2(D)$.*

*Proof.* If $n \notin \mathcal{S}_2(D)$, pick $2 \le d \le D$ and $1 \le k \le 2\tau(d) - 3$ with $d \mid (n - k)$. Then $n - k \ge n - (2\tau_{\max}(D) - 3) > D^2 \ge d^2$, so $d < \sqrt{n - k}$. For each divisor $a \mid d$, its paired divisor $(n - k)/a$ satisfies $(n - k)/a > \sqrt{n - k} > d \ge a$, giving at least $2\tau(d)$ distinct divisors of $n - k$ and hence $\tau(n - k) \ge 2\tau(d) > k + 2$, contradicting $n \in \mathcal{U}_2(n)$. $\square$

**The fake zero-shift artifact of circular periodicity.** In the circular set $\mathcal{S}_2(D)$ (and $\mathcal{S}_1(D)$), every small positive integer $n \in [1, 2\tau_{\max}(D) - 3]$ is automatically killed by choosing $d \le D$ with $2\tau(d) - 3 \ge n$ and $d > n$: then $n \bmod d = n \in [1, 2\tau(d) - 3]$, corresponding to the **degenerate zero shift** $m = n - k = 0$ (which is excluded from #647 since $k < n$, and fails $d < \sqrt{m}$). For example, in $\mathcal{S}_1(D)$, the real witness $n = 24$ survives every $d < 720$ and is first eliminated at $d = 720$ ($\tau(720) = 30$, $24 \bmod 720 = 24 \le 27$) solely via $m = 24 - 24 = 0$. Consequently, the circular lower bound $n_{\min}(D) \ge 2\tau_{\max}(D) - 2$ is purely a fake-zero artifact, whereas any genuine exclusion of witnesses requires $n_{\min}(D) > D^2 + 2\tau_{\max}(D) - 3$.

---

## 2. Theorem 1: Exact Permanent Forced Divisor of $\mathcal{S}_2(D)$

**Theorem 1.** *For every $D \ge 312$, every integer $n \in \mathcal{S}_2(D)$ is divisible by*
\[
G_* := 360{,}360 = 2^3 \cdot 3^2 \cdot 5 \cdot 7 \cdot 11 \cdot 13,
\]
*and conversely $\gcd(\mathcal{S}_2(D)) \mid G_*$ for every $D \ge 1$. Thus $\gcd(\mathcal{S}_2(D)) = 360{,}360$ permanently for all $D \ge 312$.*

### Proof

**Part 1 (Divisibility $360{,}360 \mid \gcd(\mathcal{S}_2(D))$ for $D \ge 312$).**
Let $Q$ be a modulus and consider only divisors $d \le D$ with $d \mid Q$; the set of surviving residues in $\mathbb{Z}/Q\mathbb{Z}$ contains $\mathcal{S}_2(D) \bmod Q$, so its gcd divides $\gcd(\mathcal{S}_2(D))$. Exact finite enumeration (reproduced in [`verify_covering.py`](verify_covering.py) §1) establishes the exact forcing chain:

| Cutoff $D$ | Exact modulus $Q$ | Surviving classes $\bmod Q$ | Forced $\gcd$ | Key killer modulus $d$ |
|---:|---:|---:|---:|---|
| $6$ | $24$ | $2$ | $12$ | $d = 4, 6$ |
| $8$ | $24$ | $1$ | $24$ | $d = 8$ ($\tau = 4, L = 5$) |
| $18$ | $720$ | $2$ | $360$ | $d = 12, 18$ |
| $24$ | $720$ | $2$ | $360$ | ($n \equiv 360 \bmod 720$ survives $d \le 24$; note $720$ is *not* forced) |
| $48$ | $5{,}040$ | $2$ | $2{,}520$ | $d = 42, 48$ |
| $198$ | $55{,}440$ | $2$ | $27{,}720$ | $d = 198 = 11 \cdot 18$ ($\tau = 12, L = 21$ kills $7 \bmod 11$) |
| $312$ | $720{,}720$ | $2$ | **$360{,}360$** | $d = 312 = 13 \cdot 24$ ($\tau = 16, L = 29$ kills $11 \bmod 13$) |

Thus $360{,}360 \mid n$ for every $n \in \mathcal{S}_2(D)$ whenever $D \ge 312$. (Note that $n \in \mathcal{U}_2(n)$ with $n > 312^2 + 37 = 97{,}381$ also obeys $360{,}360 \mid n$ by the Bridge Lemma.)

**Part 2 (Sharpness: $\gcd(\mathcal{S}_2(D)) \mid 360{,}360$ for ALL $D \ge 1$).**
Fix any prime $p$ and any negative integer $c_p < 0$, and consider the profinite integer $\mathbf{c} \in \widehat{\mathbb{Z}}$ whose $p$-adic coordinate is $c_p$ and whose $q$-adic coordinate is $0$ for all primes $q \ne p$. For every $k \ge 1$, the exact divisibility of $\mathbf{c} - k$ by all primes is captured by
\[
D_p(k) := p^{v_p(k - c_p)} \cdot \frac{k}{p^{v_p(k)}},
\]
which is finite since $k - c_p > 0$. If $2\tau(D_p(k)) \le k + 2$ holds for **every** $k \ge 1$, then for every $D \ge 1$ the projection $n_D := \mathbf{c} \bmod L_D$ lies in $\mathcal{S}_2(D)$ (since every $d \mid (n_D - k)$ with $d \le D$ divides $D_p(k)$, hence $2\tau(d) \le 2\tau(D_p(k)) \le k + 2$) and has $v_p(n_D) = v_p(c_p)$ (for $D \ge p^{v_p(c_p) + 1}$). Therefore $v_p(\gcd(\mathcal{S}_2(D))) \le v_p(c_p)$ for all $D$.

Recall the elementary divisor bound $\tau(w) \le C_3 w^{1/3}$ with $C_3 := \bigl(\prod_q \max_{e \ge 0} (e+1)^3/q^e\bigr)^{1/3} = \bigl(8 \cdot 3 \cdot \frac{8}{5} \cdot \frac{8}{7}\bigr)^{1/3} = (1536/35)^{1/3} < 3.52731$ (maximum attained at $e = 3, 2, 1, 1$ for $q = 2, 3, 5, 7$ and $e = 0$ for $q \ge 11$).

- **Primes $p \in \{2, 3, 5, 7, 11, 13\}$:** Take the six negative centers
  \[
  (p, c_p) \in \bigl\{(2, -72),\; (3, -18),\; (5, -20),\; (7, -42),\; (11, -110),\; (13, -156)\bigr\},
  \]
  having exact valuations $v_p(c_p) = (3, 2, 1, 1, 1, 1) = v_p(360{,}360)$.
  - For $1 \le k \le 200{,}000$, direct verification ([`verify_covering.py`](verify_covering.py) §1) confirms $2\tau(D_p(k)) \le k + 2$ with zero violations (maximum ratio $1.0000$ at $k = 2$).
  - For $k > 200{,}000$, $v_p(k - c_p) \le \log_p(k - c_p)$, so $2\tau(D_p(k)) \le 2(1 + \log_p(k - c_p)) C_3 k^{1/3}$. At $k = 200{,}000$ this is at most $7{,}678 < 200{,}000$ (even for $p = 2$), and since $(1 + \log_p(k - c_p)) k^{-2/3}$ is strictly decreasing on $k \ge 200{,}000$, $2\tau(D_p(k)) < k < k + 2$ for all $k > 200{,}000$.
- **All primes $p \ge 17$ simultaneously:** Set $c_p := 11 - p < 0$ (so $p \nmid c_p$, i.e., $v_p(c_p) = 0$, and $n_D \equiv 11 \pmod p$). For any $k \ge 1$:
  - If $p \nmid (k - 11)$, then $p \nmid (k - c_p)$, so $D_p(k) \mid k$ and $2\tau(D_p(k)) \le 2\tau(k) \le k + 2$ unconditionally.
  - If $k = 11$, then $k - c_p = p$, so $D_p(11) = 11p$ and $2\tau(D_p(11)) = 8 \le 13$.
  - If $k > 11$ and $p \mid (k - 11)$, then $k \ge 11 + p \ge 28$, $p \nmid k$, and writing $k - 11 = m p$ ($m \ge 1$) gives $k - c_p = (m + 1)p$ with $m + 1 = (k - 11 + p)/p < 2k/17 < k$, hence $v_p(k - c_p) = 1 + v_p(m + 1) \le 1 + \log_{17}(k)$.
    - For all $28 \le k \le 100{,}000$ and **all** prime divisors $p \ge 17$ of $k - 11$, [`verify_covering.py`](verify_covering.py) §1 confirms $2\tau(D_p(k)) \le k + 2$ with zero violations (maximum ratio $1.0000$ at $(k, p, e) = (30, 19, 1)$).
    - For all $k > 100{,}000$ and all $p \ge 17$, uniformly $2\tau(D_p(k)) \le 2(2 + \log_{17}(k)) C_3 k^{1/3} < k$ (at $k = 100{,}000$: $1{,}985.5 < 100{,}000$, and strictly decreasing in $k$).

Thus $v_p(\gcd(\mathcal{S}_2(D))) \le v_p(360{,}360)$ for every prime $p$ and every $D \ge 1$. $\square$

---

## 3. Theorem 2: Unconditional Circular Non-Covering & Challenging Circular Periodicity

A natural question is whether $\mathcal{S}_2(D)$ can be proved to have density $\delta_2(D) \ll D^{-2 - \varepsilon}$ — which, if the uncovered set were well-distributed inside $[1, L_D]$, would heuristically predict $n_{\min}(D) \gg D^{2 + \varepsilon}$ and suggest a circular-periodicity route to covering $[1, D^2]$. Theorem 2 **refutes** this unconditionally inside $\mathbb{Z}/L_D\mathbb{Z}$.

Write $c_0 := 4\log 2 - 1 - (2\log 2)\log(2\log 2) = 1.3197774895\ldots$ and $\operatorname{Ein}(x) := \int_0^x \frac{1 - e^{-v}}{v}\, dv$ ($\operatorname{Ein}(\log 2) = 0.5893737874\ldots$).

**Theorem 2 (Unconditional Circular-Periodic Density Lower Bound).** *As $D \to \infty$, the exact periodic density $\delta_2(D) := |\mathcal{S}_2(D) \bmod L_D| / L_D$ satisfies unconditionally:*
\[
\delta_2(D) \;\ge\; D^{-\beta^* - o(1)}, \qquad
\beta^* := 2 c_0 \cdot e (\log 2) e^{-2\operatorname{Ein}(\log 2)} = \mathbf{1.5301256237\ldots} \;<\; 2.
\]
*(A simpler one-step truncation at $D^{1/2}$ already gives $\delta_2(D) \ge D^{-\frac{3}{2} c_0 - o(1)}$ with $\frac{3}{2} c_0 = 1.9796662342\ldots < 2$.)*

### Complete Proof (Zero Conjectures, Exact inside $\mathbb{Z}/L_D\mathbb{Z}$)

Draw $n \sim \operatorname{Unif}(\mathbb{Z}/L_D\mathbb{Z})$, where $L_D = \prod_{p \le D} p^{e_p}$ with $e_p = \lfloor \log D / \log p \rfloor$. By the Chinese Remainder Theorem, the prime-power coordinates $r_p := n \bmod p^{e_p} \in \mathbb{Z}/p^{e_p}\mathbb{Z}$ are **unconditionally mutually independent** across all primes $p \le D$.

Set $y := \lfloor \log D / (\log\log D)^2 \rfloor$, $H_0 := \lfloor (\log D)^{0.9} \rfloor = o(y)$, $K := \lfloor (\log D)^{3.1} \rfloor$, and partition the primes $\le D$ into
\[
\mathcal{P}_{\mathrm{sm}} := \{p \le y\}, \qquad
\mathcal{P}_{\mathrm{mid}} := \{y < p \le 2K\}, \qquad
\mathcal{P}_{\mathrm{hi}} := \{2K < p \le D\}.
\]
For $D$ sufficiently large, $a_p := 1 + \lfloor \log K / \log p \rfloor$ satisfies $p^{a_p} \le y K < D$, so $a_p \le e_p$ and $M_y := \prod_{p \le y} p^{a_p} \mid L_D$, with $\log M_y = O(y + \pi(y)\log K) = o(\log D)$.

**Step 1 (Three independent conditioning events of total cost $D^{-o(1)}$).**
Define on disjoint prime sets:
1. $\mathcal{M}_y := \{M_y \mid n\}$ on $\mathcal{P}_{\mathrm{sm}}$, with $\Pr(\mathcal{M}_y) = M_y^{-1} = D^{-o(1)}$. Given $\mathcal{M}_y$:
   - For every $1 \le k \le K$ and $p \in \mathcal{P}_{\mathrm{sm}}$, $v_p(k) < a_p \le v_p(n)$ fixes $v_p(n - k) = v_p(k)$ **deterministically** (independent of the free higher lifts $G_p := \lfloor r_p / p^{a_p} \rfloor \in \mathbb{Z}/p^{e_p - a_p}\mathbb{Z}$), so every divisor $d \mid (n - k)$ satisfies $\tau(d_{\mathrm{sm}}) \le \tau_y(k) := \tau((k)_{\le y})$.
   - For every $k > K$, $T_k^{\mathrm{sm}} := \prod_{p \le y}(1 + \min(v_p(n-k), e_p))$ depends on $G_p$ only at the $\le \log k / \log K$ primes with $p^{a_p} \mid k$, where $a_p + \widetilde{G}_{p,k} + 1 \le (v_p(k) + 1)(\widetilde{G}_{p,k} + 1)$ and $\widetilde{G}_{p,k} := \min(v_p(G_p - k/p^{a_p}), e_p - a_p)$ is dominated by $\mathrm{Geom}_0(1 - 1/p)$. At $s_0 = 2.108046\ldots$, $\mathbb{E}[(\widetilde{G}_{p,k} + 1)^{s_0}] \le \sum_{j \ge 0}(j+1)^3 2^{-j-1} = 26$, giving $\mathbb{E}_G[(T_k^{\mathrm{sm}})^{s_0}] \le \tau_y(k)^{s_0} 26^{\log k / \log K} \le \tau_y(k)^{s_0} k^{0.01}$ for large $D$, independently of $(r_p)_{p > y}$.
2. $\mathcal{E}_1 := \{\forall\, p \in \mathcal{P}_{\mathrm{mid}},\; r_p \bmod p \notin \{1, \dots, H_0\}\}$ on $\mathcal{P}_{\mathrm{mid}}$, with $\Pr(\mathcal{E}_1) = \prod_{y < p \le 2K}(1 - H_0/p) = \exp(-(\log 3.1 + o(1)) H_0) = D^{-o(1)}$. Write $T_k^{\mathrm{mid}} := \prod_{p \in \mathcal{P}_{\mathrm{mid}}} (1 + \min(v_p(n - k), e_p))$. Under $\mathcal{E}_1$:
   - $T_k^{\mathrm{mid}} = 1$ deterministically for all $1 \le k \le H_0$.
   - For all $k > H_0$, $T_k^{\mathrm{mid}}$ is stochastically dominated by the $k$-independent product $\widehat{T}^{\mathrm{mid}} := \prod_{p \in \mathcal{P}_{\mathrm{mid}}}(1 + \widehat{V}_p)$, where $\widehat{V}_p$ are independent with $\Pr(\widehat{V}_p \ge j) = \frac{1}{(p - H_0)p^{j-1}}$ ($j \ge 1$). Since $\sum_{y < p \le 2K} 1/p = \log(3.1) + o(1)$ and $\sum_{y < p \le 2K} H_0/p^2 \ll H_0/(y\log y) = o(1)$, we have $\mathbb{E}[(\widehat{T}^{\mathrm{mid}})^s] = O_s(1)$ for every fixed $s > 0$, and at $s = 1$:
     \[
     \mathbb{E}[\widehat{T}^{\mathrm{mid}}] = \prod_{y < p \le 2K}\!\left(1 + \frac{1}{p} + O\!\left(\frac{H_0}{p^2}\right)\right) = \bigl(1 + o(1)\bigr)\frac{\log(2K)}{\log y}.
     \]
   - Setting $\mathcal{G}_{\mathrm{mid}} := \mathcal{E}_1 \cap \bigl\{\forall\, H_0 < k \le K,\; T_k^{\mathrm{mid}} \le ((k + 2)/\tau_y(k))^{1/10}\bigr\}$, Markov at $s = 60$ gives $\Pr(\mathcal{G}_{\mathrm{mid}}^c \mid \mathcal{E}_1) \ll K \cdot (\log D)^{-0.89 \cdot 6} = (\log D)^{-2.24} = o(1)$.
3. $\mathcal{G}_{\mathrm{sqf}} := \{\forall\, p \in (2K, D^{1/2}],\; r_p \bmod p^2 \notin \{1, \dots, K\}\}$ on $\mathcal{P}_{\mathrm{hi}}$, with $\Pr(\mathcal{G}_{\mathrm{sqf}}) = \prod_{2K < p \le D^{1/2}}(1 - K/p^2) = 1 - O(1/\log K) = 1 - o(1)$.
   - Conditioned on $\mathcal{G}_{\mathrm{sqf}}$, coordinates $r_p$ remain mutually independent across $p \in \mathcal{P}_{\mathrm{hi}}$.
   - Because $p > 2K > K$, the $K$ forbidden classes $\{1, \dots, K\} \bmod p^2$ project to $K$ distinct classes $\bmod p$. Thus for every $p \in \mathcal{P}_{\mathrm{hi}}$ and $1 \le k \le K$, $v_p(n - k) \in \{0, 1\}$ **deterministically**, the indicators $I_{p, k} := \mathbf{1}_{p \mid (n - k)}$ are mutually exclusive across $1 \le k \le K$, and their exact marginal probability is
     \[
     q_p := \Pr(I_{p, k} = 1 \mid \mathcal{G}_{\mathrm{sqf}}) = \begin{cases}
     \dfrac{p - 1}{p^2 - K} & \text{if } 2K < p \le D^{1/2}, \\[6pt]
     \dfrac{1}{p} & \text{if } D^{1/2} < p \le D,
     \end{cases}
     \]
     satisfying $q_p \le \frac{1}{p}$ strictly (since $p > 2K > K \implies p^2 - p < p^2 - K$) and $q_p = \frac{1}{p}(1 - O(1/p))$.

**Step 2 (Optimal Rankin upper bound & exact Harris coupling on $\mathcal{P}_{\mathrm{hi}}$).**
On $\mathcal{M}_y \cap \mathcal{G}_{\mathrm{sqf}}$, take $\sigma := 1/\log D$ and $z_* := D^{\log 2}$ (the unique global minimum of $e^\lambda/\lambda$ over $\sigma = \lambda/\log D$, since $2 p^{-\sigma} \ge 1 \iff p \le z_*$). For any shift $1 \le k \le K$ and any divisor $d \mid (n - k)$ with $d \le D$, factor $d = d_{\mathrm{sm}} d_{\mathrm{mid}} d_{\mathrm{hi}}$. Since $d_{\mathrm{hi}} \le D$ is squarefree:
\[
\tau(d_{\mathrm{hi}}) = 2^{\omega(d_{\mathrm{hi}})} \;\le\; 2^{\omega(d_{\mathrm{hi}})}\left(\frac{D}{d_{\mathrm{hi}}}\right)^\sigma
= e \prod_{p \mid d_{\mathrm{hi}}} (2 p^{-\sigma})
\;\le\; e \prod_{p \in (2K, z_*]} (2 p^{-\sigma})^{I_{p, k}} \;=:\; Z_k^{\mathrm{hi}}.
\]
Define the sufficient prefix-survival event $F_{\le K}$ on $\mathcal{P}_{\mathrm{hi}}$ (for fixed $(r_q)_{q \in \mathcal{P}_{\mathrm{mid}}} \in \mathcal{E}_1$):
- For $1 \le k \le H_0$: require $I_{p, k} = 0$ for **all** $p \in (2K, D]$ (then $d_{\mathrm{mid}} = d_{\mathrm{hi}} = 1$, so $2\tau(d) \le 2\tau_y(k) \le 2\tau(k) \le k + 2$ for every $k \ge 1$).
- For $H_0 < k \le K$: require $2\tau_y(k) T_k^{\mathrm{mid}} Z_k^{\mathrm{hi}} \le k + 2$.

Clearly $F_{\le K}$ is a **decreasing** event in the array $(I_{p, k})_{p \in \mathcal{P}_{\mathrm{hi}},\, 1 \le k \le K}$ (since $2 p^{-\sigma} \ge 1$ on $(2K, z_*]$) and implies every $d \le D$ passes at every shift $1 \le k \le K$.

For each $p \in \mathcal{P}_{\mathrm{hi}}$, introduce mutually independent Bernoulli variables $(\widetilde{Y}_{p, k})_{1 \le k \le K}$ with parameter $\tilde{q}_p := \frac{q_p}{1 - (K - 1)q_p} \in (0, 1/2)$ and set $\mathcal{H} := \bigcap_{p \in \mathcal{P}_{\mathrm{hi}}} \{\sum_{k=1}^K \widetilde{Y}_{p, k} \le 1\}$. Because $\frac{\tilde{q}_p}{1 - \tilde{q}_p} = \frac{q_p}{1 - K q_p}$, conditioning $(\widetilde{Y}_{p, k})$ on $\mathcal{H}$ reproduces the **exact** law of $(I_{p, k})$ under $\mathcal{G}_{\mathrm{sqf}}$. Since both $\widetilde{F}_{\le K}$ and $\mathcal{H}$ are decreasing events on the product Bernoulli space, Harris's inequality yields
\[
\Pr_{\mathcal{P}_{\mathrm{hi}}}\!\bigl(F_{\le K} \mid \mathcal{G}_{\mathrm{sqf}}, (r_q)_{q \in \mathcal{P}_{\mathrm{mid}}}\bigr)
= \Pr(\widetilde{F}_{\le K} \mid \mathcal{H}) \;\ge\; \Pr(\widetilde{F}_{\le K})
= \left(\prod_{k=1}^{H_0} \prod_{p \in \mathcal{P}_{\mathrm{hi}}} (1 - \tilde{q}_p)\right)
  \prod_{k = H_0 + 1}^K \bigl(1 - \tilde{p}_k(T_k^{\mathrm{mid}})\bigr),
\]
where $\tilde{p}_k(T) := \Pr\bigl(2\tau_y(k) T \widetilde{Z}_k^{\mathrm{hi}} > k + 2\bigr)$ and $\widetilde{Z}_k^{\mathrm{hi}} := e \prod_{2K < p \le z_*} (2 p^{-\sigma})^{\widetilde{Y}_{p, k}}$.
- For $1 \le k \le H_0$: $\prod_{2K < p \le D}(1 - \tilde{q}_p) \gg 1/\log D$, so the first product is $\ge \exp(-O(H_0 \log\log D)) = D^{-o(1)}$.
- For $H_0 < k \le K$ on $\mathcal{G}_{\mathrm{mid}}$: $B_k := \frac{k + 2}{2\tau_y(k) T_k^{\mathrm{mid}}} \ge \frac{1}{2}(\log D)^{0.801}$. Applying Markov at $s = 0.2$ gives $\mathbb{E}[(\widetilde{Z}_k^{\mathrm{hi}})^{0.2}] \ll (\log D)^{2^{0.2} - 1}$ and hence $\tilde{p}_k(T_k^{\mathrm{mid}}) \ll (\log D)^{2^{0.2} - 1 - 0.801(0.2)} = (\log D)^{-0.0115} = o(1)$ uniformly in $k$.

**Step 3 (Exact tail control for all $k > K$ conditioned on $F_{\le K} \cap \mathcal{G}_{\mathrm{sqf}}$).**
Let $N_{> K} := \#\{k > K : 2 T_k^{\mathrm{sm}} T_k^{\mathrm{mid}} T_k^{\mathrm{hi}} > k + 2\}$, where $T_k^{\mathrm{hi}} := \prod_{p \in \mathcal{P}_{\mathrm{hi}}}(1 + \min(v_p(n - k), e_p))$. Fix $(r_q)_{q \in \mathcal{P}_{\mathrm{mid}}}$, any $p \in \mathcal{P}_{\mathrm{hi}}$, and all other $(r_q)_{q \in \mathcal{P}_{\mathrm{hi}} \setminus \{p\}}$. Let $\Omega_p \subseteq \mathbb{Z}/p^{e_p}\mathbb{Z}$ be the $\mathcal{G}_{\mathrm{sqf}}$-allowed residues, and set $A(r) := \mathbf{1}_{F_{\le K}(r_p = r, (r_q)_{q \ne p})}$. Because $F_{\le K}$ is decreasing in $(I_{p, k})$ and depends on $r_p$ only through $r_p \bmod p \in \{1, \dots, K\}$, all $(p - K) p^{e_p - 1}$ residues $r \in \Omega_p$ with $r \bmod p \notin \{1, \dots, K\}$ satisfy $A(r) = A(0) = 1$ on $F_{\le K}$, so $\sum_{s \in \Omega_p} A(s) \ge (p - K) p^{e_p - 1}$. For any $k > K$ and any $1 \le j \le e_p$, at most $p^{e_p - j}$ residues $r \in \Omega_p$ satisfy $r \equiv k \pmod{p^j}$, yielding
\[
\Pr\bigl(v_p(n - k) \ge j \;\big|\; F_{\le K} \cap \mathcal{G}_{\mathrm{sqf}}, (r_q)_{q \ne p}\bigr) \;\le\; \frac{p^{e_p - j}}{(p - K) p^{e_p - 1}} = \frac{1}{(p - K) p^{j - 1}}.
\]
Iterating over $\mathcal{P}_{\mathrm{hi}}$ via the tower property at $s_0 = 2.108046\ldots$ ($2^{s_0} - 1 = 3.311070\ldots$) gives
\[
\mathbb{E}_{\mathcal{P}_{\mathrm{hi}}}\!\bigl[(T_k^{\mathrm{hi}})^{s_0} \mid F_{\le K} \cap \mathcal{G}_{\mathrm{sqf}}, (r_q)_{q \in \mathcal{P}_{\mathrm{mid}}}\bigr]
\;\le\; \prod_{2K < p \le D}\!\left(1 + \frac{2^{s_0} - 1}{p - K} + O(p^{-2})\right)
\;\ll\; \left(\frac{\log D}{\log\log D}\right)^{2^{s_0} - 1}.
\]
Combining with $\mathbb{E}_G[(T_k^{\mathrm{sm}})^{s_0}] \le \tau_y(k)^{s_0} k^{0.01}$ (independent of $F_{\le K}$) gives $\mathbb{E}[N_{> K} \mid F_{\le K} \cap \mathcal{G}_{\mathrm{sqf}}, (r_q)_{q \in \mathcal{P}_{\mathrm{mid}}}] \le R((r_q)_{q \in \mathcal{P}_{\mathrm{mid}}})$, where
\[
R := C \left(\frac{\log D}{\log\log D}\right)^{2^{s_0} - 1} \sum_{k > K} \frac{\tau_y(k)^{s_0} (T_k^{\mathrm{mid}})^{s_0}}{k^{s_0 - 0.01}}.
\]
Taking expectation over $\mathcal{E}_1$ (where $\mathbb{E}[(T_k^{\mathrm{mid}})^{s_0} \mid \mathcal{E}_1] = O(1)$ and $\sum_{k > K} \tau(k)^{s_0}/k^{s_0 - 0.01} \ll K^{1 - s_0 + 0.01}(\log K)^{2^{s_0} - 1}$) gives $\mathbb{E}[R \mid \mathcal{E}_1] \ll (\log D)^{2^{s_0} - 1 - 3.1(s_0 - 1.01)} = (\log D)^{-0.09287} = o(1)$. Hence $\mathcal{G}^* := \mathcal{G}_{\mathrm{mid}} \cap \{R \le 1/2\}$ satisfies $\Pr(\mathcal{G}^* \mid \mathcal{E}_1) = 1 - o(1)$, $\Pr(\mathcal{G}^*) = D^{-o(1)}$, and $\Pr(N_{> K} = 0 \mid F_{\le K} \cap \mathcal{G}_{\mathrm{sqf}}, (r_q)_{q \in \mathcal{P}_{\mathrm{mid}}}) \ge 1/2$ pointwise on $\mathcal{G}^*$.

**Step 4 (Jensen's inequality & exact evaluation of $\beta^*$).**
Averaging over $\mathcal{G}^*$ via Jensen's inequality (using $-\log(1 - \tilde{p}_k) = (1 + o(1))\tilde{p}_k$ uniformly on $\mathcal{G}^*$, $\Pr(\mathcal{G}^* \mid \mathcal{E}_1) = 1 - o(1)$, and stochastic domination $T_k^{\mathrm{mid}} \preceq \widehat{T}^{\mathrm{mid}}$) yields
\[
\delta_2(D) \;\ge\; D^{-o(1)} \exp\!\left(-(1 + o(1)) \sum_{k = H_0 + 1}^K \Pr\bigl(\tau_y(k) \widehat{X} > k + 2\bigr)\right),
\qquad \widehat{X} := 2 \widehat{T}^{\mathrm{mid}} \widetilde{Z}^{\mathrm{hi}}.
\]
Since $\sum_{2K < p \le z_*} |\tilde{q}_p - 1/p| \ll 1/\log K = o(1)$, Mertens' theorem and partial summation against $\sum_{p \le t} (\log p)/p = \log t + O(1)$ ($v = \sigma \log t \in [\sigma\log(2K), \log 2]$) evaluate
\[
\mathbb{E}[\widetilde{Z}^{\mathrm{hi}}] = (1 + o(1))\, e \exp\!\left(\sum_{2K < p \le z_*} \frac{1}{p} - 2 \sum_{2K < p \le z_*} \frac{1 - p^{-\sigma}}{p}\right)
= (1 + o(1))\, e (\log 2) e^{-2\operatorname{Ein}(\log 2)} \frac{\log D}{\log(2K)}.
\]
Multiplying by $2\,\mathbb{E}[\widehat{T}^{\mathrm{mid}}] = (2 + o(1))\frac{\log(2K)}{\log y}$ cancels $\log(2K)$ identically:
\[
\mathbb{E}[\widehat{X}] = \bigl(1 + o(1)\bigr) \cdot 2 e (\log 2) e^{-2\operatorname{Ein}(\log 2)} \frac{\log D}{\log y}.
\]
Under the tilted law $d\mathbb{Q} = (\widehat{X}/\mathbb{E}[\widehat{X}])\, d\mathbb{P}$, $\log \widehat{X}$ has mean
\[
\mathbb{E}_{\mathbb{Q}}[\log \widehat{X}] = \sum_{2K < p \le z_*} \frac{2 p^{-\sigma}(\log 2 - \sigma\log p)}{p} + O(1) = (2\log 2)\log y + O(\log\log y),
\]
and MGF $\log \mathbb{E}_{\mathbb{Q}}[e^{\theta(\log \widehat{X} - \mathbb{E}_{\mathbb{Q}}[\log \widehat{X}])}] = O(\theta^2 \log y) + O(1)$ for $|\theta| < 1/4$, giving $\mathbb{Q}(|\log \widehat{X} - (2\log 2)\log y| > \varepsilon\log y) \le (\log D)^{-c_\varepsilon}$. Combined with the shift-count asymptotic $f_y(T)/(T\log y) = (c_0 + O(\varepsilon))$ on $T = y^{2\log 2 \pm \varepsilon}$ and uniform bound $f_y(T)/T \ll (\log K)^2$ (`arithmetic-mean.md` Eq. (5), `construction.md` Step 1b), letting $\varepsilon \downarrow 0$ gives
\[
\sum_{k = H_0 + 1}^K \Pr\bigl(\tau_y(k) \widehat{X} > k + 2\bigr)
\;\le\; \mathbb{E}[\widehat{X}] \cdot \mathbb{E}_{\mathbb{Q}}\!\left[\frac{f_y(\widehat{X})}{\widehat{X}}\right]
= \bigl(\beta^* + o(1)\bigr) \log D. \qquad \square
\]

*(Three-line $\frac{3}{2} c_0$ variant: replacing $Z_k^{\mathrm{hi}}$ by $2^{J_k} \prod_{2K < p \le D^{1/2}} 2^{I_{p, k}}$ where $J_k := \mathbf{1}\{\exists\, p \in (D^{1/2}, D] : I_{p, k} = 1\}$ uses only that no $d \le D$ has two primes $> D^{1/2}$; then $\mathbb{E}[2^{J_k}] = \frac{3}{2} + o(1)$ and $2 \cdot \frac{3}{2} \cdot \frac{1}{2} = \frac{3}{2}$ immediately gives $\beta_{\mathrm{sqrt}} = \frac{3}{2} c_0 = 1.979666\ldots < 2$.)*

### Exact Circular $\mathrm{PPP}(2)$ Limit and Finite-Scale Phase Inversion

In the exact circular problem (replacing the Rankin upper bound $Z_k^{\mathrm{hi}}$ by the exact constrained maximum $\max_{d \mid u,\, d \le D} 2^{\omega(d)}$), normalized prime log-sizes $t_p := \log p / \log D \in (0, 1]$ under the $2^{\omega}$-tilted law converge to a Poisson point process $\Pi = \{t_1 > t_2 > \dots\} \sim \mathrm{PPP}(2\,dt/t \text{ on } (0, 1])$ with total sum $S := \sum_{i \ge 1} t_i \sim \mathrm{GD}(2)$ (generalized Dickman, $\mathbb{E}[e^{-s S}] = e^{-2\operatorname{Ein}(s)}$). By exact greedy optimality (dropping the largest primes $t_1, \dots, t_{\mathrm{drop}}$ until $W_{\mathrm{drop}} := \sum_{i > \mathrm{drop}} t_i \le 1$), the exact capture ratio $R_{\mathrm{circ}} := \mathbb{E}[2^{-\mathrm{drop}}]$ evaluates in closed form:

- Telescoping gives $2^{-\mathrm{drop}} = \frac{1}{2}\mathbf{1}_{S \le 1} + \frac{1}{2}\sum_{k=1}^\infty 2^{-k}\mathbf{1}_{W_k \le 1}$.
- Conditioned on $t_k = u$ (density $2 u (2\log(1/u))^{k-1}/(k-1)!$), $W_k \stackrel{d}{=} u S$; the inner sum over $k \ge 1$ collapses identically to $\sum_{k=1}^\infty 2^{-k} \cdot 2u (2\log(1/u))^{k-1}/(k-1)! = u \cdot e^{\log(1/u)} = 1$.
- Writing $F(x) := \Pr(S \le x)$ ($f(x) = e^{-2\gamma} x$ on $[0, 1]$, so $F(1) = \frac{1}{2} e^{-2\gamma} = \frac{1}{2}\int_0^1 \frac{f(x)}{x}\, dx$):
  \[
  R_{\mathrm{circ}} = \frac{1}{2} F(1) + \frac{1}{2}\int_0^1 F(1/u)\, du
  = F(1) + \frac{1}{2}\int_1^\infty \frac{f(x)}{x}\, dx
  = \frac{1}{2}\mathbb{E}\!\left[\frac{1}{S}\right]
  = \mathbf{\frac{1}{2}\int_0^\infty e^{-2\operatorname{Ein}(s)}\, ds}
  = \mathbf{0.3737989367\ldots},
  \]
  yielding the exact circular asymptotic exponent
  \[
  \beta_2^{\mathrm{circ}} = 2 c_0 R_{\mathrm{circ}} = c_0 \int_0^\infty e^{-2\operatorname{Ein}(s)}\, ds = \mathbf{0.98666284\ldots} \;<\; 1 \;<\; 2.
  \]

**The circular-periodicity trap (finite-scale peak vs. asymptotic descent).** Exact C++ bitset sieves over $n \le 2.4 \times 10^8$ ($D \le 350$, $g = 24$) and $n \le 1.441 \times 10^{14}$ ($500 \le D \le 15{,}000$, $g = 360{,}360$) reveal a dramatic finite-scale inversion:

| $D$ | $\tau_{\max}(D)$ | Empirical $\delta_2(D)$ | $-\log \delta_2(D) / \log D$ | Exact $n_{\min}(D)$ | $n_{\min}(D) / D^2$ |
|---:|---:|---:|---:|---:|---:|
| $12$ | $6$ | $8.658 \times 10^{-3}$ | $1.9112$ | $168$ | $1.17$ |
| $24$ | $8$ | $6.816 \times 10^{-4}$ | $2.2942$ | $720$ | $1.25$ |
| $60$ | $12$ | $3.316 \times 10^{-5}$ | $2.5191$ | $25{,}200$ | $7.00$ |
| $150$ | $16$ | $7.000 \times 10^{-7}$ | $2.8284$ | $1{,}081{,}080$ | $48.05$ |
| $312$ | $20$ | $8.107 \times 10^{-9}$ | $3.2441$ | $1{,}081{,}080$ | $11.11$ |
| $500$ | $24$ | $1.381 \times 10^{-9}$ | **$3.2827$** | $3{,}361{,}438{,}080$ | $13{,}445.8$ |
| $800$ | $30$ | $2.966 \times 10^{-10}$ | **$3.2820$** | $4{,}890{,}805{,}920$ | $7{,}641.9$ |
| $1{,}000$ | $32$ | $1.464 \times 10^{-10}$ | $3.2781$ | $13{,}336{,}923{,}600$ | $13{,}336.9$ |
| $1{,}500$ | $36$ | $4.308 \times 10^{-11}$ | $3.2637$ | $15{,}110{,}255{,}160$ | $6{,}715.7$ |
| $2{,}000$ | $40$ | $1.943 \times 10^{-11}$ | $3.2449$ | $58{,}501{,}563{,}120$ | $14{,}625.4$ |
| $3{,}000$ | $48$ | $6.008 \times 10^{-12}$ | $3.2272$ | $107{,}002{,}055{,}160$ | $11{,}889.1$ |
| $5{,}000$ | $48$ | $1.186 \times 10^{-12}$ | $3.2241$ | $107{,}002{,}055{,}160$ | $4{,}280.1$ |
| $10{,}000$ | $64$ | $1.526 \times 10^{-13}$ *(22 hits)* | **$3.2041$** | $107{,}002{,}055{,}160$ | $1{,}070.0$ |
| $15{,}000$ | $72$ | $2.08 \times 10^{-14}$ *(3 hits)* | *(small-sample)* | **$5{,}494{,}370{,}001{,}120$** | $24{,}419.4$ |

Notice the peak at $D = 500\text{–}800$ ($3.283$) followed by a steady downward turn to $3.204$ at $D = 10{,}000$, just beginning its slow logarithmic descent (driven by $M_y$ becoming $D^{o(1)}$ only at astronomically large $D$) toward $\beta_2^{\mathrm{circ}} = 0.9867 < 1 < 2$. Because $[1, D^2]$ is an exponentially tiny prefix of $[1, L_D]$ and $\delta_2(D) \ge D^{-1.531} \gg D^{-2}$, **no circular-density argument can ever establish $n_{\min}(D) > D^2$ asymptotically.**

---

## 4. Theorem 3: Size Bounds on $n_{\min}(D)$ and Overlapping Pure-Modular Exclusion to $5.49 \times 10^{12}$

**Theorem 3.**
1. *(Unconditional two-sided bounds on $n_{\min}(D)$)* *Let $\alpha := \min_{s > 1}(2^s - 1)/(s - 1) = 2.9882062978\ldots$. For every fixed $\varepsilon > 0$ and all sufficiently large $D$,*
   \[
   \exp\!\left((\log 2 + o(1))\frac{\log D}{\log\log D}\right)
   \;\le\; n_{\min}(D)
   \;\le\; \exp\!\Bigl((\log D)^{1 + \alpha + \varepsilon}\Bigr)
   \;=\; \exp\!\Bigl((\log D)^{3.988206\ldots + \varepsilon}\Bigr).
   \]
2. *(Pure-modular exclusion through $5.49 \times 10^{12}$)* *The exact size-aware paired-divisor survivor set $\mathcal{U}_2(5{,}494{,}370{,}001{,}120)$ consists exclusively of the **20** integers*
   \[
   \{1, 2, 3, 4, 5, 6, 8, 10, 12, 14, 18, 20, 24, 32, 48, 60, 72, 168, 360, 720\}.
   \]
   *In particular, **every** integer $n \in (24,\; 5{,}494{,}370{,}001{,}120]$ is excluded from Erdős–Selfridge #647 purely by paired-divisor congruences up to $D = 27{,}864$ (plus direct verification on $[25, 720]$), without factoring a single integer above $720$.*

### Proof

**Part 1.**
- *Lower bound:* Every positive integer $n \le 2\tau_{\max}(D) - 3$ is eliminated by any $d \le D$ achieving $\tau(d) = \tau_{\max}(D)$ (since $d \ge \tau_{\max}(D)$, and if $d \le n$ then replacing $d$ by a larger multiple or simply observing $\tau_{\max}(D) = \exp((\log 2 + o(1))\frac{\log D}{\log\log D}) = o(D)$ gives $d > n$ for the maximal-$\tau$ integer in $(D/2, D]$ — indeed if $d_0 \le D/2$ achieves $\tau_{\max}(D/2)$, then $2 d_0 \le D$ has $\tau(2 d_0) > \tau(d_0)$, so every maximizer $d^*$ of $\tau$ on $[1, D]$ satisfies $d^* > D/2 > 2\tau_{\max}(D) - 3 \ge n$, forcing $n \bmod d^* = n \in [1, 2\tau(d^*) - 3]$). Thus $n_{\min}(D) \ge 2\tau_{\max}(D) - 2 = \exp((\log 2 + o(1))\frac{\log D}{\log\log D})$.
- *Upper bound:* Fix $0 < \delta < 1/(1 + \alpha)$ and apply the main theorem of [`research/density/large-primes.tex`](../../density/large-primes.tex) with $y = D$, i.e., $X := \exp((\log D)^{1/\delta})$. For all sufficiently large $D$, there exist $X^{1 - o(1)} > 0$ actual integers $n \in (X, 2X]$ satisfying
  \[
  2\tau\bigl((n - k)_{\le D}\bigr) \;\le\; k + 2 \qquad \text{for ALL } 1 \le k < n.
  \]
  Take any such $n \in (X, 2X]$. Could $n \notin \mathcal{S}_2(D)$? Suppose $d \mid (n - k)$ with $2 \le d \le D$ and $1 \le k \le 2\tau(d) - 3$. Since $k \le 2\tau_{\max}(D) - 3 < X < n$, we have $1 \le k < n$; and since $d \le D$, every prime factor of $d$ is at most $D$, so $d \mid (n - k)_{\le D}$. Thus $2\tau((n - k)_{\le D}) \ge 2\tau(d) > k + 2$, a contradiction! Hence $n \in \mathcal{S}_2(D)$ and $n_{\min}(D) \le 2X = 2\exp((\log D)^{1/\delta})$. Choosing $1/\delta = 1 + \alpha + \varepsilon$ yields the claimed quasipolynomial upper bound (massively improving on the trivial period bound $n_{\min}(D) \le L_D = e^{(1+o(1))D}$, though still superpolynomial in $D$ and thus above the $D^2$ threshold needed for an actual witness). $\square$

**Part 2 (Overlapping modular chain, verified in [`verify_covering.py`](verify_covering.py) §3).**
1. Direct sieve of $\mathcal{U}_2(200{,}000)$ returns exactly the 20 integers $\le 720$ listed above, and all $n \in [25, 720]$ fail full $\tau(n - k) \le k + 2$. Thus $\mathcal{U}_2$ is empty on $(720,\; 200{,}000]$.
2. By Theorem 1 ($24 \mid n$ for $D \ge 8$; $360{,}360 \mid n$ for $D \ge 312$) and the Bridge Lemma, each row below unconditionally excludes $(D^2 + 2\tau_{\max}(D) - 3,\; n_{\min}(D) - 1]$ from $\mathcal{U}_2$, and each lower endpoint lies strictly inside the preceding excluded interval:

| $D$ | Forced $g$ | $\tau_{\max}(D)$ | Threshold $D^2 + 2\tau_{\max} - 3$ | Exact $n_{\min}(D)$ | Excluded interval in $\mathcal{U}_2$ |
|---:|---:|---:|---:|---:|---|
| $60$ | $24$ | $12$ | $3{,}621$ | $25{,}200$ | $(3{,}621,\; 25{,}199]$ |
| $150$ | $24$ | $16$ | $22{,}529$ | $1{,}081{,}080$ | $(22{,}529,\; 1{,}081{,}079]$ |
| $350$ | $360{,}360$ | $20$ | $122{,}537$ | $139{,}098{,}960$ | $(122{,}537,\; 139{,}098{,}959]$ |
| $500$ | $360{,}360$ | $24$ | $250{,}045$ | $3{,}361{,}438{,}080$ | $(250{,}045,\; 3{,}361{,}438{,}079]$ |
| $2{,}000$ | $360{,}360$ | $40$ | $4{,}000{,}077$ | $58{,}501{,}563{,}120$ | $(4{,}000{,}077,\; 58{,}501{,}563{,}119]$ |
| $3{,}000$ | $360{,}360$ | $48$ | $9{,}000{,}093$ | $107{,}002{,}055{,}160$ | $(9{,}000{,}093,\; 107{,}002{,}055{,}159]$ |
| $15{,}000$ | $360{,}360$ | $72$ | $225{,}000{,}141$ | **$5{,}494{,}370{,}001{,}120$** | $(225{,}000{,}141,\; 5{,}494{,}370{,}001{,}119]$ |

3. Both milestone endpoints also fail $\mathcal{U}_2$ directly:
   - $n_0 := 107{,}002{,}055{,}160 = 2^3 \cdot 3^3 \cdot 5 \cdot 7 \cdot 11 \cdot 13 \cdot 29 \cdot 3413$ ($= n_{\min}(3000) = n_{\min}(10000)$) is first killed at $d = 14{,}918 < \sqrt{n_0} = 327{,}111.7$ ($\tau(14{,}918) = 4$, $2\tau - 3 = 5$, $n_0 \bmod 14{,}918 = 2$).
   - $n_1 := 5{,}494{,}370{,}001{,}120 = 2^5 \cdot 3^2 \cdot 5 \cdot 7 \cdot 11 \cdot 13 \cdot 17 \cdot 19 \cdot 11801$ ($= n_{\min}(15000) = n_{\min}(20000)$) is first killed at $d = 27{,}864 < \sqrt{n_1} = 2{,}344{,}007.2$ ($\tau(27{,}864) = 40$, $2\tau - 3 = 77$, $n_1 \bmod 27{,}864 = 72$).
   (Furthermore, our C++ scan up to $1.44 \times 10^{14}$ found the second-smallest survivor of $\mathcal{S}_2(15{,}000)$ at $n_2 = 105{,}924{,}243{,}625{,}200$, implying that adding one step $D = 28{,}000$ pushes the pure-modular exclusion past $10^{14}$.) $\square$

---

## 5. Theorem 4: Connection to `arithmetic-mean.md` Eq. (6), Covering Methods, Friable Divisors, & Dyadic Truncation

### 5.1 Exact Paired-Divisor Decomposition on `arithmetic-mean.md`'s Progression $M \mid n$

In [`research/second/arithmetic-mean.md`](../arithmetic-mean.md), the harmonic average on the Landau–Page-omitted progression $M \mid n$ ($y = L/(\log L)^4$, $K = \lfloor L^{3.1} \rfloor$) gives total mean violations $(\kappa + o(1)) L$ with $\kappa = e^{-\gamma} c_0 = 0.74100159\ldots$, while Equations (6)–(7) isolate shifts $m = n - k$ having a single large prime $p > n^\theta$ ($\theta > 1/2$) with $\tau(m/p) \le k + 2 < \tau(m)$, obtaining mean $(\kappa[-\log\theta - (1 - \theta)] + o(1)) L$ ($\to 0.14312237\ldots L$ as $\theta \downarrow 1/2$, i.e. $19.315\%$ of all violations).

How much of *all* $\kappa L$ violations is captured by **all** paired-divisor certificates $d < \sqrt{n - k}$ ($2\tau(d) > k + 2$)?

**Proposition (Exact Greedy Optimality for Paired Divisors).** *Let $u > 1$ be any squarefree integer with prime factors $p_1 > p_2 > \dots > p_\omega$ and normalized log-sizes $t_i := \log p_i / \log u$ ($\sum t_i = 1$). Define*
\[
J(u) := \min\bigl\{j \ge 1 : t_1 + \dots + t_j > 1/2\bigr\}.
\]
*Then deterministically,*
\[
\max_{\substack{d \mid u \\ d < \sqrt{u}}} \frac{2\tau(d)}{\tau(u)} \;=\; 2^{1 - J(u)}.
\]

*Proof.* Any divisor $d \mid u$ dropping $j$ prime factors has $\log d / \log u \ge \sum_{i = j + 1}^\omega t_i = 1 - (t_1 + \dots + t_j)$, with equality when dropping the $j$ largest primes $p_1, \dots, p_j$. Thus there exists $d \mid u$ of size $\omega(d) = \omega - j$ with $d < \sqrt{u}$ if and only if $t_1 + \dots + t_j > 1/2$, i.e., $j \ge J(u)$. Hence $\max_{d < \sqrt{u}} \omega(d) = \omega - J(u)$ and $\max_{d < \sqrt{u}} 2\tau(d)/\tau(u) = 2 \cdot 2^{\omega - J(u)} / 2^\omega = 2^{1 - J(u)}$. $\square$

On `arithmetic-mean.md`'s progression $M \mid n$, each shift $k \le K$ writes $n - k = g_k u$ with $g_k = (k)_{\le y} \le K = n^{o(1)}$ and $u$ $y$-rough (squarefree outside relative mass $O(1/(y\log y))$). Since $d = g_k d_u < \sqrt{g_k u} \iff d_u < u^{1/2 - o(1)}$, paired-divisor certification at $k \le K$ is equivalent (up to $o(1)$ tolerance around $1/2$) to $\tau(g_k) \cdot 2^{1 - J(u)} \tau(u) > k + 2$. Because $f_{\mathcal{P}}(T) = (c_0 + o(1)) T \log y$ is **linear in $T$** around the tilted saddle $T = y^{2\log 2}$ (`arithmetic-mean.md` Eq. (5)) and $2^{1 - J(u)}$ shifts $\log T / \log y$ by $o(1)$, under the $\tau(u)/u$-tilted law — whose ordered prime log-sizes converge to the Poisson–Dirichlet law $\mathrm{PD}(2)$ — the paired-certified mean is governed by $R_{\mathrm{PD}(2)} := \mathbb{E}_{\mathrm{PD}(2)}[2^{1 - J}]$:

- **$J = 1$ ($P^+(u) > \sqrt{u}$, rigorously proved by `arithmetic-mean.md` Eqs. (6)–(7)):** $\Pr_{\mathrm{PD}(2)}(J = 1) = 2(\log 2 - \frac{1}{2}) = 0.386294\ldots$. Here $2^{1 - J} = 1$, so **100%** of violations with $P^+(u) > \sqrt{u}$ are paired-certified ($38.63\%$ of $\kappa L$), splitting cleanly in half into $19.315\%$ already single-divisor certified ($\tau(u/p_1) > (k+2)/\tau(g_k)$) and **$19.315\%$ ($0.14312237\ldots L$)** strictly gained by pairing (`arithmetic-mean.md` Eq. (6) as $\theta \downarrow 1/2$).
- **All $J \ge 1$ under $\mathrm{PD}(2)$** (Monte Carlo $N = 1.5 \times 10^6$: $\Pr(J = 2) \approx 0.508$, $\Pr(J = 3) \approx 0.098$, $\Pr(J = 4) \approx 0.006$, giving **$R_{\mathrm{PD}(2)} = 0.6662 \pm 0.0002$**):
  - **Single-divisor $d < \sqrt{m}$ ($\mathcal{S}_1$-type):** $\frac{1}{2} R_{\mathrm{PD}(2)} \approx \mathbf{33.3\%}$ ($\approx 0.2468\, L$).
  - **Strictly gained by pairing ($d < \sqrt{m}$, $\mathcal{S}_2 \setminus \mathcal{S}_1$):** $\frac{1}{2} R_{\mathrm{PD}(2)} \approx \mathbf{33.3\%}$ ($\approx 0.2468\, L$), consisting of $19.3\%$ from Eq. (6) ($J = 1$) plus $\approx 14.0\%$ from $J \ge 2$.
  - **Total paired-divisor certificates ($N_{\mathrm{pair}}$):** $R_{\mathrm{PD}(2)} \approx \mathbf{66.6\%}$ ($\approx 0.4937\, L$).
  - **Invisible to ALL paired divisors $d < \sqrt{m}$:** $1 - R_{\mathrm{PD}(2)} \approx \mathbf{33.4\%}$ ($\approx 0.2473\, L$), requiring $J(u) \ge 2$ (two or more large primes whose product exceeds $\sqrt{u}$).

Thus divisor pairing exactly **doubles** the violation mean visible below $\sqrt{m}$ (from $33.3\%$ to $66.6\%$), while leaving one-third of all violations intrinsically beyond any single-modulus certificate $d < \sqrt{m}$.

### 5.2 Hough (2015) / FFKPY (2007) / BBMST (2022) Distortion vs. $\mathcal{S}_2(D)$

Classical covering-system obstructions (Filaseta–Ford–Konyagin–Pomerance–Yu 2007; Hough 2015; Balister–Bollobás–Morris–Sahasrabudhe–Tiba 2022) rule out distinct-modulus covers (one residue per modulus $d \in [d_{\min}, D]$) by introducing a **distorted probability measure** on $\mathbb{Z}/L_D\mathbb{Z}$ that steers away from small-prime congruence classes, then showing the distorted measure's second moment / Lovász local lemma leaves an uncovered class because the total unweighted sum $\sum 1/d$ cannot overwhelm distortion once $d_{\min}$ is large.

The #647 covering system $\mathcal{S}_2(D)$ differs sharply in **weight**, yet exhibits the **exact same BBMST distortion mechanism**:
- **Diverging total weight:** Because each modulus $d$ deletes $2\tau(d) - 3$ residues rather than $1$, the raw covering weight diverges quadratically in $\log D$:
  \[
  W_2(D) := \sum_{2 \le d \le D} \frac{2\tau(d) - 3}{d} \;\sim\; (\log D)^2 \;\longrightarrow\; \infty
  \]
  (unlike distinct-modulus covers with bounded prime-power weights). A naive random-cover heuristic would predict $\delta_2(D) \approx e^{-(\log D)^2} = D^{-\log D}$, easily forcing $n_{\min}(D) \gg D^2$.
- **Why distortion collapses $(\log D)^2$ to $0.987 \log D$:** The proof of Theorem 2 **is** a BBMST-style distortion measure: conditioning on $M_y \mid n$ ($p \le y$ fixed to $0 \bmod p^{a_p}$) aligns all small-prime divisors of $n - k$ with the deterministic divisor count $\tau_y(k)$, collapsing the active covering weight from $(\log D)^2$ down to $\beta_2^{\mathrm{circ}} \log D \approx 0.9867 \log D$ (and unconditionally $\le 1.5301 \log D$ via Theorem 2)! Thus, in covering-system terms, $M_y \mid n$ is the exact distortion measure that prevents $\mathcal{S}_2(D)$ from covering $\mathbb{Z} \setminus \{0\}$ — and even keeps its circular density above $D^{-2}$.

### 5.3 Breakdown of Dyadic Modular Truncation, Friable Divisors, and $\mathcal{S}_1(D)$

Direct exact evaluation at $D = 300$ (with $g = 27{,}720$ forced for full $\mathcal{S}_2(300)$ and all $B$-friable subsets $B \ge 13$ over $n \le 5.544 \times 10^9$, and $N = 10^7$ elsewhere; verified in [`verify_covering.py`](verify_covering.py) §4) confirms that neither dyadic truncation nor friable restriction preserves the covering power of $\mathcal{S}_2(D)$:

| Covering family ($D = 300$) | Raw weight $\sum L(d)/d$ | Empirical density | Least positive $n_{\min}$ |
|---|---:|---:|---:|
| **Full paired $\mathcal{S}_2(300)$** | $28.874$ | **$2.056 \times 10^{-8}$** | **$1{,}081{,}080$** |
| Friable $\mathcal{S}_2(300, B = 53)$ | $27.635$ | $5.159 \times 10^{-8}$ | $1{,}081{,}080$ |
| Friable $\mathcal{S}_2(300, B = 29)$ | $25.930$ | $1.975 \times 10^{-7}$ | $1{,}081{,}080$ |
| Friable $\mathcal{S}_2(300, B = 17 \approx \sqrt{D})$ | $23.599$ | $1.123 \times 10^{-6}$ | $887{,}040$ |
| Friable $\mathcal{S}_2(300, B = 13)$ | $22.373$ | $3.073 \times 10^{-6}$ | $166{,}320$ |
| Friable $\mathcal{S}_2(300, B = 7)$ | $18.222$ | $2.197 \times 10^{-4}$ | $5{,}040$ |
| Friable $\mathcal{S}_2(300, B = 5)$ | $14.149$ | $1.538 \times 10^{-3}$ | $720$ |
| Dyadic $\mathcal{S}_2([151, 300])$ | $6.948$ | $1.884 \times 10^{-3}$ | $38$ |
| Dyadic $\mathcal{S}_2([76, 150])$ | $6.000$ | $2.692 \times 10^{-3}$ | $30$ |
| Dyadic $\mathcal{S}_2([39, 75])$ | $4.933$ | $5.422 \times 10^{-3}$ | $22$ |
| Single-divisor $\mathcal{S}_1(300)$ | $8.526$ | $1.580 \times 10^{-2}$ | $24$ |
| Single-divisor $\mathcal{S}_1(500)$ | $10.693$ | $8.419 \times 10^{-3}$ | $24$ *(killed at $d = 720$, $m = 0$)* |

- **Why dyadic truncation fails:** A single dyadic block $[D/2, D]$ discards the small-modulus forcing chain (Theorem 1) and retains only weight $O(\log D)$ with almost no shared-prime structure, letting small integers like $n = 38$ slip through (consistent with `obstruction.md` Theorem 2(1)'s necessity of multi-scale primes).
- **Why friable divisors fail:** Even $D^{1/2}$-friable divisors ($B = 17$ at $D = 300$) degrade survivor density by $55\times$, and asymptotically [`large-primes.tex`](../../density/large-primes.tex) proves unconditionally that no $B$-friable paired-divisor cover with $B \le \exp((\log X)^{0.2507 - \varepsilon})$ can cover $(X, 2X]$ (leaving $X^{1 - o(1)}$ survivors).
- **Why placing an uncovered integer below $D^2$ remains open:** Theorem 2 shows that $\mathcal{S}_2(D)$ has abundant density $\ge D^{-1.531} \gg D^{-2}$ inside $\mathbb{Z}/L_D\mathbb{Z}$, and `large-primes.tex` already places an actual uncovered integer at $\exp((\log D)^{3.9882 + \varepsilon}) \ll L_D$. Closing the remaining gap from $\exp((\log D)^{3.9882})$ down to $(D + 2)^2$ is precisely the threshold between finite-horizon modular exclusion and the global Erdős–Selfridge #647 problem: for any $n > 200{,}000$, setting $D := \lfloor \sqrt{n} \rfloor - 1$ satisfies $D^2 + 2\tau_{\max}(D) - 3 < n < (D + 2)^2$, so if $n_{\min}(D) \ge (D + 2)^2$ held for all $D \ge 446$ (or even $D \ge 2.34 \times 10^6$, given Theorem 3), then **no** integer $> 720$ would survive $\mathcal{U}_2$ (solving #647 completely); conversely, any witness $n > 24$ forces $n_{\min}(\lfloor \sqrt{n} \rfloor - 1) \le n < (\lfloor\sqrt{n}\rfloor + 1)^2$, breaking the finite-scale $n_{\min}(D) \gg D^2$ regime observed through $D = 15{,}000$.

---

## 6. Reproducibility

Run the standalone pure-Python verifier:
```bash
python3 research/second/covering/verify_covering.py
```
It independently verifies Theorem 1 (forcing chain up to $Q = 720{,}720$, all six small-prime profinite witnesses through $k = 200{,}000$, and the uniform all-$p \ge 17$ witness through $k = 100{,}000$), Theorem 2 (exact $\operatorname{Ein}(\log 2)$, $\beta^*$, $\beta_{\mathrm{sqrt}}$, exact quadrature + Monte Carlo for $R_{\mathrm{circ}}$ and $\beta_2^{\mathrm{circ}}$, and all proof exponents), Theorem 3 (exact $\mathcal{U}_2(200{,}000)$, the complete overlapping $\mathcal{S}_2(D)$ exclusion chain through $D = 15{,}000$ / $5{,}494{,}370{,}001{,}120$, and direct endpoint killers at $d = 14{,}918$ and $d = 27{,}864$), and Theorem 4 (exhaustive greedy optimality on all $30{,}400$ squarefree $u \le 50{,}000$, $\mathrm{PD}(2)$ verification, and the $D = 300$ dyadic/friable/$\mathcal{S}_1$ comparison table).
