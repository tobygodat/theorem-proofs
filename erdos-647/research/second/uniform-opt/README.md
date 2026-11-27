# Sharp Uniform Lower Bounds and Extremal Residue Optimization modulo $M$

Use the notation of [uniform-mean.md](../uniform-mean.md) and [arithmetic-mean.md](../arithmetic-mean.md): $V = \log X$, $W = \sqrt{V}$, $y = V/(\log V)^4$, $K = \lfloor V^{3.1} \rfloor$, $T_0 = \lfloor V^{1.45} \rfloor$, $M = \prod_{p \in \mathcal{P}} p^{1 + \lfloor \log K / \log p \rfloor}$ (omitting at most the Landau–Page prime $p_0 \to \infty$), $v = \varphi(M)/M \sim e^{-\gamma}/\log y$, and $g_k = (a - k, M)$. Set
$$b := 2\log 2 = 1.38629436\ldots, \qquad c_0 := \int_0^b \rho(u)\,du = 2b - 1 - b\log b = 1.31977749\ldots,$$
where $\rho$ is Dickman's function and $R(t) := \int_0^t \rho(u)\,du$.

The parent note [uniform-mean.md](../uniform-mean.md) proves that uniformly over every residue $a \bmod M$,
$$\mu_a(X) \;:=\; \frac{1}{W} \sum_{\substack{X < n \le X e^W \\ n \equiv a \pmod M}} \frac{M}{n} \#\bigl\{1 \le k \le V^{1.45} : \tau(n - k) > k + 2\bigr\}
\;\ge\; \bigl(e^{-\gamma}\log 2 - o(1)\bigr) V \;=\; \bigl(0.38917406\ldots - o(1)\bigr) V,$$
whereas the zero class $a \equiv 0 \pmod M$ satisfies the exact all-shift asymptotic $(e^{-\gamma} c_0 + o(1)) V = (0.74100159\ldots + o(1)) V$ ([arithmetic-mean.md](../arithmetic-mean.md)) and a random residue class averages $(1 + o(1)) V$.

We resolve the structure of this gap from both sides:

1. **Unconditional Multi-Scale Prefix-Tail Improvement (Theorems 1–2).** The square-root cutoff $z_0 = \sqrt{h}/(\log V)^2$ in [uniform-mean.md](../uniform-mean.md) uses a polynomial cap $2^{m_0} \approx (\log V)^4$ and bounds $\tau(g_k)$ linearly by a single truncated divisor count $B_k$. Exploiting the **exponential separation** between $\tau(g_k) \ge 2^{\omega_{>P}(a - k)}$ and the polynomial count of fixed-length prime prefixes $q = p_1 \cdots p_m$ unlocks the **true saturation threshold** of the Poisson tail $w_j(2^r) := \Pr(Z \ge j - r)/\Pr(Z \ge j)$, namely $R_3 = y^{b - 1 + o(1)} = y^{0.386294\ldots + o(1)}$. Combining a disjoint multi-scale prefix-tail decomposition $d = q \cdot s$ with an exact Farkas dual characterization of CRT integer-moment bounds raises the unconditional uniform lower bound across **every** residue class $a \bmod M$ from $0.389174\,V$ ($52.52\%$ of $c_0$) to:
   - **$0.543830\,V$** ($73.39\%$ of $c_0$, exact 1D quadrature) from just **one** peeled prime ($p_1 < y^{b - 1/2} = y^{0.886294\ldots}$);
   - **$0.619196\,V$** ($83.56\%$ of $c_0$, exact 2D quadrature) at $m \le 2$;
   - **$0.655457\,V$** ($88.46\%$ of $c_0$, exact 3D quadrature) at $m \le 3$;
   - **$0.68715 \pm 0.00027\,V$** ($92.73\%$ of $c_0$, closing $84.7\%$ of the gap) from a completely self-contained **8-line closed-form triangular zero-cost peeling theorem** (Theorem 2);
   - **$0.69381 \pm 0.00033\,V$** ($93.63\%$ of $c_0$, closing $86.6\%$ of the gap) from the **full exact Farkas integer-moment polytope** (Theorem 1), out of the exact single-prime moment ceiling $0.710891\,V$ ($95.94\%$ of $c_0$, leaving only the $4.06\%$ of smooth divisors with largest prime factor $p_1 \in [y^{b - 1/2},\, y]$).
2. **Green–Ruzsa Applicability Audit & Sharp Conditional Closure to $0.74100159\ldots V$ (Theorem 3).** Direct invocation of Green–Ruzsa (2019, Prop. 4.1) fails on three counts (consecutive primes vs adversarial thin primes, polynomially growing AP lengths $h/p \ge y^{b - 1}$ vs fixed $k$, and union size vs capped divisor sum). Moreover, current unconditional arithmetic Kakeya bounds ($F'_r(M) \gg M^{1/1.67513}$ of Katz–Tao, and Schoen's BSG exponent $\eta^{-4}$) fall strictly short of our elementary second-moment cutoff $u_1 < b - 1/2 = 0.8863$. However, because our exponential prefix-tail separation shrinks the **only** surviving exceptional set to the saturation locus $|E_B| \le 4 V = y^{1 + o(1)}$ while preserving **constant density** $\delta = \Omega(1)$ along popular divisor progressions $P_d(a)$, Varnavides–Szemerédi plus the elementary divisor bound produces $M_{\mathrm{diff}} = y^{b - o(1)}$ distinct common differences. Consequently, **any** partial Arithmetic Kakeya exponent $F'_r(M) \gg_r M^\theta$ with $\theta > \frac{1}{2\log 2} = 0.72134752\ldots$ (strictly weaker than the full conjecture $\theta = 1 - o(1)$) closes **100%** of the remaining gap to $(e^{-\gamma} c_0 - o(1)) V = (0.74100159\ldots - o(1)) V$, proving that $a \equiv 0 \pmod M$ is asymptotically optimal over all $a \bmod M$.
3. **Explicit Residue Templates, Convexity Barrier, and Transfer to $H_2$.** Below saturation, colliding medium primes onto a smaller union **increases** $\min(2^{\omega}, M)$ by convexity of $2^x$ (confirmed numerically across $y \le 397$); the apparent finite-$y$ dip at positive shifts $a = +R$ is an $O(\log\log y / \log y)$ transient whose asymptotic value returns to $c_0$. Finally, we state the general deterministic $(b, \beta)$ capped-divisor inequality on arbitrary translated short intervals and delineate exactly what uniform class-mean lower bounds do and do not imply for Erdős–Selfridge #647 ($H_2$).

| Uniform lower bound / benchmark | Dickman integral $C$ | Fraction of $c_0$ | Mean coeff. $e^{-\gamma} C$ | Status / Proof |
| :--- | ---: | ---: | ---: | :--- |
| [uniform-mean.md](../uniform-mean.md) ($m = 0$) | $0.693147$ | $52.52\%$ | $0.389174$ | Unconditional (exact: $\log 2$) |
| Theorem 2, $m \le 1$ (1 peeled prime) | $0.968600$ | $73.39\%$ | $0.543830$ | Unconditional (exact 1D quad) |
| Theorem 2, $m \le 2$ | $1.102834$ | $83.56\%$ | $0.619196$ | Unconditional (exact 2D quad) |
| Theorem 2, $m \le 3$ | $1.167416$ | $88.46\%$ | $0.655457$ | Unconditional (exact 3D quad) |
| Theorem 2, $m \le 6$ | $1.21835 \pm 0.00050$ | $92.32\%$ | $0.68406 \pm 0.00028$ | Unconditional (8-line closed form) |
| **Theorem 2, $m \to \infty$ (8-line peeling)** | **$1.22386 \pm 0.00049$** | **$92.73\%$** | **$0.68715 \pm 0.00027$** | **Unconditional (8-line closed form)** |
| **Theorem 1 (Full Farkas LP polytope)** | **$1.23573 \pm 0.00059$** | **$93.63\%$** | **$0.69381 \pm 0.00033$** | **Unconditional (verified Farkas duals)** |
| Single-prime integer-moment ceiling ($u_1 < b - \tfrac{1}{2}$) | $1.266149$ | $95.94\%$ | $0.710891$ | Exact: $c_0 - M_{u_1}$ |
| **Theorem 3 (Partial AK, $\theta > \frac{1}{2\log 2}$)** | **$1.319777$** | **$100.00\%$** | **$0.741002$** | **Conditional on $F'_r(M) \gg M^{0.72135}$** |
| Zero class $a \equiv 0 \pmod M$ (upper & lower) | $1.319777$ | $100.00\%$ | $0.741002$ | Unconditional ([arithmetic-mean.md](../arithmetic-mean.md)) |
| Random residue class $a \bmod M$ | $e^\gamma = 1.781072$ | $134.95\%$ | $1.000000$ | Unconditional |

All numerical constants, Dickman identities, exact quadratures, Farkas dual certificates, and finite-$y$ experiments are verified independently by [verify_uniform_opt.py](verify_uniform_opt.py) (zero solver trust; runs in $\sim 7\text{s}$).

---

## 1. Unlocking the True Saturation Cap via Exponential Separation

Keep the setup of [uniform-mean.md](../uniform-mean.md): after discarding $o(V)$ labels $k \le T_0 = \lfloor V^{1.45} \rfloor$ (the $\le \pi(y)$ full-prime-power hits and the $O(V^{0.95}(\log V)^3)$ labels with $\log g_k > W/(\log V)^2$), every remaining label uses the same rough-cofactor variable $Z = \omega(u)$ on $U = (X, X e^{W - B}/2]$ with $\lambda = \log(v V) \sim \log V$, satisfying Eq. (2) of [uniform-mean.md](../uniform-mean.md) uniformly on $|r - 2\lambda| \le 2\lambda^{2/3}$ and generating function $\mathbb{E}[z^Z] = e^{(z - 1)\lambda} A_M(z)/\Gamma(z) + o(e^{(\Re z - 1)\lambda})$ uniformly on $|z| \le 3$.

Fix $P \ge 2$, $E \ge 1$, put $Q = \prod_{p \le P} p^E$, and fix a residue class $k_0 \bmod Q$ with $c = \tau((a - k_0, Q))$. Restrict central indices $j$ to the narrower tilted-typical band
$$\mathcal{J} \;:=\; \bigl\{j \in \mathbb{Z} : |j - 2\lambda| \le \lambda^{1/2}\log\lambda\bigr\}.$$
Under the $2^Z$-tilted law, $Z$ has mean $2\lambda + O(1)$ and variance $2\lambda + O(1)$, so by the same generating-function Markov estimate at $z = 2 e^{\pm c \lambda^{-1/2}\log\lambda}$ as in Eq. (4) of [uniform-mean.md](../uniform-mean.md),
$$\sum_{j \in \mathcal{J}} 2^{j - 1} \Pr(Z \ge j) \;=\; (1 + o(1)) v V. \tag{1}$$
For each $j \in \mathcal{J}$, the block
$$I_j \;:=\; \bigl\{k \in \mathbb{Z}_{\ge 1} : c 2^{j - 1} \le k + 2 < c 2^j,\; k \equiv k_0 \pmod Q\bigr\}$$
lies inside $[1, T_0]$ (since $2^{2\lambda + \lambda^{1/2}\log\lambda} = V^{2\log 2 + o(1)} \ll V^{1.45}$) and has length
$$h_Q \;:=\; |I_j| \;=\; (1 + o(1)) \frac{c 2^{j - 1}}{Q} \;=\; y^{b + o(1)}.$$
For each $k \in I_j$, write $\omega_{>P}(k) := \#\{p \in \mathcal{P} : p > P,\; p \mid (a - k)\}$. Then $\tau(g_k) \ge c \cdot 2^{\omega_{>P}(k)}$, and since $\log_2(2^{\omega_{>P}(k)}) = \omega_{>P}(k)$ is an exact integer (avoiding any floor loss), the condition $\tau(g_k) 2^Z > k + 2$ holds whenever $Z \ge j - \omega_{>P}(k)$. Define the exact probability gain
$$w_j(r) \;:=\; \frac{\Pr(Z \ge j - r)}{\Pr(Z \ge j)} \qquad (r \in \mathbb{Z}_{\ge 0}).$$

**Lemma 1 (Three-regime gain lower bound).** *Uniformly over $j \in \mathcal{J}$ as $X \to \infty$:*
1. *(Linear regime)* *For every integer $0 \le r \le m_1 := \lfloor \lambda^{1/3} \rfloor$,*
   $$w_j(r) \;\ge\; (1 - o(1))\, 2^r.$$
2. *(Superpolynomial bridge)* *For every integer $m_1 < r \le \lambda + \lambda^{2/3}$,*
   $$w_j(r) \;\ge\; (1 - o(1))\, 2^{m_1} \;=\; \exp\bigl((\log 2 - o(1))(\log V)^{1/3}\bigr).$$
3. *(Saturation plateau)* *For every integer $r > \lambda + \lambda^{2/3}$,*
   $$w_j(r) \;\ge\; \frac{1 - o(1)}{\Pr(Z \ge j)} \;\gg_{Q, c}\; \frac{h_Q \sqrt{\lambda}}{v V} \;=\; y^{b - 1 + o(1)}.$$

*Proof.*
For (1), take $0 \le i \le \lceil (\log\lambda)^2 \rceil$ and $0 \le r \le m_1$. Both $j + i$ and $j + i - r$ lie in $[2\lambda - 2\lambda^{2/3},\, 2\lambda + 2\lambda^{2/3}]$, so Eq. (2) of [uniform-mean.md](../uniform-mean.md) gives
$$\frac{\Pr(Z = j + i - r)}{\Pr(Z = j + i)}
\;=\; (1 + o(1))\,\frac{(j + i)\cdots(j + i - r + 1)}{\lambda^r}
\;=\; (1 + o(1))\, 2^r \prod_{t = 0}^{r - 1}\!\left(1 + O\!\left(\frac{\lambda^{1/2}\log\lambda + \lambda^{1/3}}{\lambda}\right)\right)
\;=\; (1 + o(1))\, 2^r.$$
The upper tail $i > (\log\lambda)^2$ is $o(\Pr(Z = j))$ by Markov's inequality at radius $r = j/\lambda$, yielding (1). Part (2) follows immediately from monotonicity of $w_j(r)$ in $r$.

For (3), $j - r < \lambda - \tfrac{1}{2}\lambda^{2/3}$ for $j \in \mathcal{J}$ and $r > \lambda + \lambda^{2/3}$. Evaluating the generating function at $z = e^{-t}$ with $t = \frac{1}{4}\lambda^{-1/3}$ gives
$$\Pr\bigl(Z \le \lambda - \tfrac{1}{2}\lambda^{2/3}\bigr)
\;\le\; e^{t(\lambda - \frac{1}{2}\lambda^{2/3})}\,\mathbb{E}[e^{-t Z}]
\;\ll\; \exp\!\left(-\tfrac{1}{2} t \lambda^{2/3} + (e^{-t} - 1 + t)\lambda\right)
\;=\; \exp\!\left(-\tfrac{1}{8}\lambda^{1/3} + \tfrac{1}{32}\lambda^{1/3} + O(1)\right)
\;=\; o(1).$$
Hence $\Pr(Z \ge j - r) = 1 - o(1)$. On the other hand, by Eq. (2) of [uniform-mean.md](../uniform-mean.md) and Stirling's formula,
$$2^j \Pr(Z \ge j) \;=\; (2 + o(1))\, e^\lambda \cdot e^{-2\lambda}\frac{(2\lambda)^j}{j!}
\;\ll\; \frac{e^\lambda}{\sqrt{\lambda}} \;=\; \frac{v V}{\sqrt{\lambda}},$$
so $\Pr(Z \ge j)^{-1} \gg 2^j \sqrt{\lambda}/(v V) \gg_{Q, c} h_Q \sqrt{\lambda}/(v V) = y^{b - 1 + o(1)}$ since $y = V/(\log V)^4$ and $h_Q = y^{b + o(1)}$. $\square$

---

## 2. Multi-Scale Prefix-Tail Decomposition and Exact Farkas Characterization

### 2.1. Disjoint Prefix-Tail Counting

Fix an integer $m_{\max} \ge 1$ and a finite strictly increasing partition $0 < e_0 < e_1 < \dots < e_G \le 1$. Each grid interval is $J_\nu := (y^{e_\nu},\, y^{e_{\nu + 1}}] \cap \mathcal{P}$ ($0 \le \nu < G$). A *strictly ordered box* of length $m \in \{1, \dots, m_{\max}\}$ is a product
$$B \;=\; \prod_{i = 1}^{m} J_{\nu_i} \qquad (G > \nu_1 > \nu_2 > \dots > \nu_m \ge 0)$$
whose upper-corner exponent vector $\mathbf{u}^+(B) := (e_{\nu_1 + 1},\, \dots,\, e_{\nu_m + 1})$ satisfies $U^+(B) := \sum_{i = 1}^m e_{\nu_i + 1} < b$. Let $\mathcal{B}$ be any finite collection of such boxes ($|\mathcal{B}| = J$), and denote by $B|_{r'} := \prod_{i = 1}^{r'} J_{\nu_i}$ the length-$r'$ prefix of $B$ ($0 \le r' < m$, with $B|_0 := \{1\}$ always included in the baseline).

For every prefix $q = p_1 \cdots p_m \in B$ (and for $q = 1$), define the sub-progression square-root cutoff
$$z_0(q) \;:=\; \left\lfloor \frac{\sqrt{h_Q / q}}{(\log V)^2} \right\rfloor.$$
For each $B \in \mathcal{B}$, each $q = p_1 \cdots p_m \in B$, and each $k \in I_j$, define the annulus divisor count
$$B_{k, B, q} \;:=\; \#\left\{s \mid (a - k) \;:\; \mu^2(s) = 1,\;\; p \mid s \Rightarrow p \in \mathcal{P} \cap (P,\, p_m),\;\; s_{\min}(B, q) < s \le z_0(q)\right\},$$
where
$$s_{\min}(B, q) \;:=\; \max_{\substack{0 \le r' < m \\ B|_{r'} \in \mathcal{B}}} \frac{z_0(p_1 \cdots p_{r'})}{p_{r' + 1} \cdots p_m},$$
and let $B_{k, 0} := \#\{s \mid (a - k) : \mu^2(s) = 1,\; p \mid s \Rightarrow p \in \mathcal{P} \cap (P, y],\; s \le z_0(1)\}$ be the baseline ($m = 0$) count.

**Lemma 2 (Exact pointwise disjointness).** *For every $k \in I_j$,*
$$B_{k, 0} \;+\; \sum_{B \in \mathcal{B}} \sum_{\substack{q \in B \\ q \mid (a - k)}} B_{k, B, q} \;\le\; 2^{\omega_{>P}(k)}.$$

*Proof.* Each counted term corresponds to a squarefree divisor $d = q \cdot s \mid (a - k)$ with all prime factors in $\mathcal{P} \cap (P, y]$. Suppose $d$ is counted by two pairs $(B_1, q_1, s_1)$ and $(B_2, q_2, s_2)$ of lengths $r_1 \le r_2$. Because $P^+(s_i) < P^-(q_i)$ and $q_i = p_1 \cdots p_{r_i}$ with $p_1 > \dots > p_{r_i}$, $q_i$ is uniquely the product of the $r_i$ largest prime factors of $d$. If $r_1 = r_2$, then $q_1 = q_2$, $s_1 = s_2$, and $B_1 = B_2$ since distinct boxes on the grid are disjoint. If $r_1 < r_2$, then $q_1$ is the length-$r_1$ prefix of $q_2$, so $B_1 = B_2|_{r_1} \in \mathcal{B}$. Counting $d$ in $(B_1, q_1)$ forces $d = q_1 s_1 \le q_1 z_0(q_1)$, whereas counting $d$ in $(B_2, q_2)$ forces $s_2 > z_0(q_1)/(q_2/q_1)$, i.e. $d = q_2 s_2 > q_1 z_0(q_1)$, contradiction. Thus every squarefree divisor of $(a - k)$ supported on $\mathcal{P} \cap (P, y]$ is counted at most once. $\square$

### 2.2. Sub-Progression Capped Second Moment and Reduction to the Saturation Locus

Set $M_1 := \lceil (\log V)^4 \rceil$. For each $B \in \mathcal{B}$ and $q \in B$, write $I_{j, q} := \{k \in I_j : q \mid (a - k)\}$. Because $q$ is coprime to $Q$ and $q \le y^{U^+(B)} \le y^{b - \delta}$, $I_{j, q}$ is an arithmetic progression of length $h_{j, q} = h_Q / q + O(1) = (1 + o(1)) h_Q / q$. Every $s$ counted in $B_{k, B, q}$ satisfies $s \le z_0(q) \le \sqrt{h_Q / q}/(\log V)^2$ and $(s, Q q) = 1$. Therefore the exact second-moment computation of [uniform-mean.md](../uniform-mean.md) (lines 60–69) applies on $I_{j, q}$ verbatim:
$$\frac{1}{h_{j, q}} \sum_{k \in I_{j, q}} B_{k, B, q}^2 \;\ll_Q\; (\log V)^3 + \frac{z_0(q)^2}{h_{j, q}} \;\ll_Q\; (\log V)^3,$$
and hence
$$\frac{1}{h_{j, q}} \sum_{k \in I_{j, q}} \min\bigl(B_{k, B, q},\, M_1\bigr)
\;\ge\; \frac{1}{h_{j, q}} \sum_{k \in I_{j, q}} B_{k, B, q} - O_Q\!\left(\frac{1}{\log V}\right)
\;=\; \sum_{\substack{s_{\min}(B, q) < s \le z_0(q) \\ \mu^2(s) = 1,\; p \mid s \Rightarrow p \in \mathcal{P} \cap (P, p_m)}} \frac{1}{s} - O_Q\!\left(\frac{1}{\log V}\right). \tag{2}$$

Now compare the total capped count
$$S_k \;:=\; \min\bigl(B_{k, 0},\, M_1\bigr) \;+\; \sum_{B \in \mathcal{B}} \sum_{\substack{q \in B \\ q \mid (a - k)}} \min\bigl(B_{k, B, q},\, M_1\bigr)$$
against $w_j(\omega_{>P}(k))$ at every $k \in I_j$. Write $N_B(k) := \#\{q \in B : q \mid (a - k)\}$ and define the **saturation threshold**
$$R_3 \;:=\; \frac{1}{2(J + 1) M_1 \Pr(Z \ge j)} \;=\; y^{b - 1 + o(1)}.$$
Check all three regimes of Lemma 1 for an arbitrary $k \in I_j$:
- **Regime 1 ($\omega_{>P}(k) \le m_1 = \lfloor \lambda^{1/3} \rfloor$):** By Lemma 2 and Lemma 1(1), $S_k \le 2^{\omega_{>P}(k)} \le (1 + o(1)) w_j(\omega_{>P}(k))$.
- **Regime 2 ($m_1 < \omega_{>P}(k) \le \lambda + \lambda^{2/3}$):** Putting $r = \omega_{>P}(k) \le 2\lambda$, we have $\sum_{B \in \mathcal{B}} N_B(k) \le \sum_{m = 1}^{m_{\max}} \binom{r}{m} \ll_{m_{\max}} (\log V)^{m_{\max}}$, so $S_k \ll_{m_{\max}} M_1 (\log V)^{m_{\max}} = o(2^{m_1}) \le w_j(\omega_{>P}(k))$ by Lemma 1(2).
- **Regime 3 ($\omega_{>P}(k) > \lambda + \lambda^{2/3}$):** By Lemma 1(3), $w_j(\omega_{>P}(k)) \ge (1 - o(1))/\Pr(Z \ge j) = 2(1 - o(1))(J + 1) M_1 R_3$. Therefore $S_k \le (1 + o(1)) w_j(\omega_{>P}(k))$ holds automatically unless $k$ lies in the **exceptional set**
  $$E_B \;:=\; \bigl\{k \in I_j : N_B(k) > R_3\bigr\}$$
  for at least one box $B \in \mathcal{B}$.

Consequently, for **every** residue $a \bmod M$,
$$(1 + o(1)) \sum_{k \in I_j} w_j\bigl(\omega_{>P}(k)\bigr)
\;\ge\; \sum_{k \in I_j} S_k \;-\; \sum_{B \in \mathcal{B}} \sum_{k \in E_B} \sum_{\substack{q \in B \\ q \mid (a - k)}} \min\bigl(B_{k, B, q},\, M_1\bigr). \tag{3}$$

### 2.3. Exact Farkas Characterization of CRT Integer-Moment Safety

For a fixed box $B = \prod_{i = 1}^m J_{\nu_i}$ with upper-corner vector $\mathbf{u} = \mathbf{u}^+(B) = (u_1, \dots, u_m)$, write $N_i(k) := \#\{p \in J_{\nu_i} : p \mid (a - k)\}$, so $N_B(k) = \prod_{i = 1}^m N_i(k)$.

**Theorem 1 (Exact Farkas Criterion for CRT Moment Safety).** *Let $\mathbf{u} = (u_1, \dots, u_m) \in (0, 1]^m$ satisfy $U = \sum_{i = 1}^m u_i < b$. The following are equivalent:*
1. *(Primal covering)* *For every $\boldsymbol{\theta} \in \Theta(\mathbf{u}) := \{\boldsymbol{\theta} \in \prod_{i = 1}^m [0, u_i] : \sum_{i = 1}^m \theta_i \ge b - 1\}$, there exists an integer vector $\boldsymbol{\ell} \in \mathbb{Z}_{\ge 0}^m$ such that*
   $$(\boldsymbol{\ell} - \mathbf{1}) \cdot \boldsymbol{\theta} \;>\; \max\bigl(0,\, \boldsymbol{\ell} \cdot \mathbf{u} - b\bigr). \tag{4}$$
2. *(Dual Farkas certificate)* *There exist a finite set $\mathcal{L} \subset \mathbb{Z}_{\ge 0}^m$ and weights $\lambda_{\boldsymbol{\ell}} \ge 0$ ($\boldsymbol{\ell} \in \mathcal{L}$), $\mu_i \ge 0$ ($1 \le i \le m$) such that*
   $$\sum_{\boldsymbol{\ell} \in \mathcal{L}} \lambda_{\boldsymbol{\ell}}(\ell_i - 1) + \mu_i \;\ge\; 1 \qquad (1 \le i \le m) \tag{5}$$
   *and*
   $$\sum_{\boldsymbol{\ell} \in \mathcal{L}} \lambda_{\boldsymbol{\ell}} \max\bigl(0,\, \boldsymbol{\ell} \cdot \mathbf{u} - b\bigr) + \sum_{i = 1}^{m} \mu_i u_i \;<\; b - 1. \tag{6}$$

*Whenever $\mathbf{u} = \mathbf{u}^+(B)$ satisfies (5)–(6), the exceptional loss of box $B$ in (3) satisfies*
$$\frac{M_1}{h_Q} \sum_{k \in E_B} N_B(k) \;\ll_B\; y^{-\delta(B)} \;=\; o(1)$$
*for an explicit power saving $\delta(B) > 0$, uniformly over all $a \bmod M$ and $j \in \mathcal{J}$.*

*Proof.*
*Equivalence of (1) and (2):* For any finite $\mathcal{L} \subset \mathbb{Z}_{\ge 0}^m$, the set of $\boldsymbol{\theta} \in \Theta(\mathbf{u})$ violating (4) for all $\boldsymbol{\ell} \in \mathcal{L}$ is the compact convex polytope
$$P(\mathbf{u}; \mathcal{L}) \;=\; \Bigl\{\boldsymbol{\theta} \in \mathbb{R}_{\ge 0}^m : \theta_i \le u_i,\;\; \sum_{i = 1}^m \theta_i \ge b - 1,\;\; (\boldsymbol{\ell} - \mathbf{1})\cdot\boldsymbol{\theta} \le \max(0, \boldsymbol{\ell}\cdot\mathbf{u} - b)\;\; \forall\,\boldsymbol{\ell} \in \mathcal{L}\Bigr\}.$$
By compactness of $\Theta(\mathbf{u})$, (1) holds if and only if $P(\mathbf{u}; \mathcal{L}) = \emptyset$ for some finite $\mathcal{L}$. By Farkas's lemma, $P(\mathbf{u}; \mathcal{L}) = \emptyset$ if and only if (5)–(6) hold. Directly, assuming (5)–(6), for every $\boldsymbol{\theta} \in \Theta(\mathbf{u})$:
$$\sum_{\boldsymbol{\ell} \in \mathcal{L}} \lambda_{\boldsymbol{\ell}} (\boldsymbol{\ell} - \mathbf{1}) \cdot \boldsymbol{\theta}
\;\ge\; \sum_{i = 1}^m \theta_i (1 - \mu_i)
\;\ge\; (b - 1) - \sum_{i = 1}^m \mu_i u_i
\;>\; \sum_{\boldsymbol{\ell} \in \mathcal{L}} \lambda_{\boldsymbol{\ell}} \max\bigl(0,\, \boldsymbol{\ell} \cdot \mathbf{u} - b\bigr),$$
so at least one $\boldsymbol{\ell} \in \mathcal{L}$ with $\lambda_{\boldsymbol{\ell}} > 0$ satisfies $(\boldsymbol{\ell} - \mathbf{1}) \cdot \boldsymbol{\theta} > \max(0, \boldsymbol{\ell}\cdot\mathbf{u} - b) + \delta_0$, where $\delta_0 > 0$ depends only on $(\mathbf{u}, \mathcal{L}, \boldsymbol{\lambda}, \boldsymbol{\mu})$.

*CRT moment bound on $E_B$:* Partition $E_B$ into $O((\log y)^m)$ dyadic cells $E_B(\mathbf{t}) := \{k \in E_B : 2^{t_i} \le N_i(k) < 2^{t_i + 1}\;\forall i\}$ and set $\theta_i := \frac{\log(2^{t_i})}{\log y}$. Since $1 \le N_i(k) \le |J_{\nu_i}| \le y^{u_i}$ and $\prod N_i(k) > R_3 = y^{b - 1 + o(1)}$, we have $\theta_i \in [0, u_i]$ and $\sum_{i = 1}^m \theta_i \ge b - 1 - o(1)$. Choose $\boldsymbol{\ell} \in \mathcal{L}$ achieving margin $\delta_0$ at $\boldsymbol{\theta}$ (or at its closest point in $\Theta(\mathbf{u})$, incurring at most $o(1)$ shift).

Write $N_i(k)^{\ell_i} = \sum_{r = 0}^{\ell_i} S(\ell_i, r)\, r!\, \binom{N_i(k)}{r}$ via Stirling numbers of the second kind. Because the prime intervals $J_{\nu_1}, \dots, J_{\nu_m}$ are pairwise disjoint and lie above $P$, every tuple of primes $p_{i, 1} < \dots < p_{i, r_i}$ in $J_{\nu_i}$ ($1 \le i \le m$) consists of pairwise distinct primes coprime to $Q$. By CRT on the progression $I_j$ of length $h_Q$,
$$\sum_{k \in I_j} \prod_{i = 1}^m \binom{N_i(k)}{r_i}
\;\le\; \sum_{p_{i, a} \in J_{\nu_i}} \left(\frac{h_Q}{\prod_{i, a} p_{i, a}} + 1\right)
\;\ll_{\mathcal{L}}\; h_Q + \prod_{i = 1}^m |J_{\nu_i}|^{r_i}
\;\ll_{\mathcal{L}}\; y^{b + o(1)} + y^{\boldsymbol{\ell} \cdot \mathbf{u}}.$$
Therefore $|E_B(\mathbf{t})| \cdot y^{\boldsymbol{\ell}\cdot\boldsymbol{\theta}} \ll_{\mathcal{L}} y^{b + o(1)} + y^{\boldsymbol{\ell}\cdot\mathbf{u}}$, and multiplying by $M_1 \prod 2^{t_i + 1} / h_Q = y^{\mathbf{1}\cdot\boldsymbol{\theta} - b + o(1)}$ gives
$$\frac{M_1}{h_Q} \sum_{k \in E_B(\mathbf{t})} N_B(k)
\;\ll_{\mathcal{L}}\; y^{-(\boldsymbol{\ell} - \mathbf{1})\cdot\boldsymbol{\theta} + o(1)} + y^{\boldsymbol{\ell}\cdot\mathbf{u} - b - (\boldsymbol{\ell} - \mathbf{1})\cdot\boldsymbol{\theta} + o(1)}
\;\ll_{\mathcal{L}}\; y^{-\delta_0 + o(1)}.$$
Summing over all $O((\log y)^m)$ dyadic cells proves the claim. $\square$

### 2.4. Assembly into the Uniform Mean Lower Bound

Call $\mathbf{u} \in (0, 1]^m$ *moment-safe* if it satisfies Theorem 1(2) (an open condition in $\mathbf{u}$). Given any finite collection $\mathcal{B}$ of strictly ordered boxes whose upper corners $\mathbf{u}^+(B)$ are moment-safe, combining (2), (3), and Theorem 1 gives
$$\frac{1}{h_Q} \sum_{k \in I_j} w_j\bigl(\omega_{>P}(k)\bigr)
\;\ge\; (1 - o(1)) \left[\sum_{\substack{s \le z_0(1) \\ \mu^2(s) = 1,\; p \mid s \Rightarrow p \in \mathcal{P} \cap (P, y]}} \frac{1}{s}
\;+\; \sum_{B \in \mathcal{B}} \sum_{q \in B} \frac{1}{q} \sum_{\substack{s_{\min}(B, q) < s \le z_0(q) \\ \mu^2(s) = 1,\; p \mid s \Rightarrow p \in \mathcal{P} \cap (P, p_m)}} \frac{1}{s}\right] - o(1).$$
By Möbius inversion on squarefree smooth integers with primes $\le P$ and at most one Landau–Page prime $p_0 \to \infty$ omitted (convolving with $F_P(u) = \prod_{p \le P}(1 - p^{-u})\prod_{p > P}(1 - p^{-2u})(1 - p_0^{-u})^{\mathbf{1}_{p_0 \le z}}$, where $\sum_d |f_P(d)| d^{-3/4} < \infty$ and $F_P(1) = C_P + o(1)$), each inner harmonic sum equals $(C_P + o(1)) (\log p_m) [R(\frac{\log z_0(q)}{\log p_m}) - R(\frac{\log s_{\min}(B, q)}{\log p_m})]$. Summing over $q \in B$ via Mertens' theorem and summing over $j \in \mathcal{J}$ via (1), then over residues modulo $Q$ and letting $X \to \infty$, mesh $\to 0$, $m_{\max} \to \infty$, $E \to \infty$, and $P \to \infty$ (exactly as in [uniform-mean.md](../uniform-mean.md), lines 71–75), yields:

**Corollary 1.** *Let $\Omega_{\mathrm{LP}}$ be the open set of smooth-divisor prime-exponent sequences $(u_1 > u_2 > \dots > 0)$ with total sum $W = \sum u_i < b$ such that either $W \le b/2$, or there exists $m \ge 1$ for which $(u_1, \dots, u_m)$ is moment-safe and $W \le (b + \sum_{i = 1}^m u_i)/2$. Then uniformly over every residue class $a \bmod M$,*
$$\mu_a(X) \;\ge\; \bigl(e^{-\gamma} C_{\mathrm{LP}} - o(1)\bigr) V, \qquad C_{\mathrm{LP}} := \int_{\Omega_{\mathrm{LP}}} d\mu_{\mathrm{Dickman}},$$
*where $\mu_{\mathrm{Dickman}}$ is the harmonic Dickman measure on $[0, b]$ of total mass $\int_0^b \rho(w)\,dw = c_0$.*

---

## 3. The 8-Line Closed-Form Triangular-Peeling Theorem

Remarkably, an explicit 8-line closed-form solution to the Farkas system (5)–(6) already captures **$92.73\%$ of $c_0$** ($0.68715\,V$) with zero LP solving or computer search.

Define the single-coordinate piecewise-linear cost
$$\phi(u) \;:=\; \min_{k \in \mathbb{Z}_{\ge 2}} \left[\left(u - \frac{b}{k}\right)_{\!+} + \frac{b - 1}{k}\right] \qquad (u > 0).$$
(The minimum is always attained at $k \in \{2,\, \lfloor b/u \rfloor,\, \lceil b/u \rceil\} \cap \mathbb{Z}_{\ge 2}$.)

**Theorem 2 (8-Line Triangular Zero-Cost Peeling).** *Let $\mathbf{u} = (u_1 \ge u_2 \ge \dots \ge u_m > 0)$ satisfy $U_m = \sum_{i = 1}^m u_i < b$. Write $U_j := \sum_{i = 1}^j u_i$, and let $r \in \{0, 1, \dots, m\}$ be the largest index such that $U_r + u_r > b$ (so $U_j + u_j \le b$ for all $j = r + 1, \dots, m$). If either $r = 0$ or*
$$\sum_{i = 1}^{r} \min\!\Bigl(\phi(u_i),\;\; \bigl(U_r + u_i - b\bigr)_+\Bigr) \;<\; b - 1, \tag{7}$$
*then $\mathbf{u}$ is moment-safe.*

*Proof.*
If $r = 0$, take $\boldsymbol{\ell}^{(j)} := (\underbrace{1, \dots, 1}_{j - 1}, 2, 0, \dots, 0)$ with $\lambda_{\boldsymbol{\ell}^{(j)}} := 2^{j - 1}$ for $j = 1, \dots, m$, and $\mu_i := 0$. Every $\boldsymbol{\ell}^{(j)} \cdot \mathbf{u} = U_j + u_j \le b$ has zero cost in (6), while coordinate $t$ in (5) equals $-\sum_{j = 1}^{t - 1} 2^{j - 1} + 2^{t - 1} = 1$.

If $r \ge 1$, partition $\{1, \dots, r\}$ into $S_1 := \{i : \phi(u_i) < (U_r + u_i - b)_+\}$ and $S_2 := \{1, \dots, r\} \setminus S_1$. For each $i \in S_1$, pick $k_i \in \mathbb{Z}_{\ge 2}$ attaining $\phi(u_i)$. Since $(u_i - b/k_i)_+ \ge 0$, (7) implies
$$(b - 1) \sum_{i \in S_1} \frac{1}{k_i} \;\le\; \sum_{i = 1}^{r} \min\!\bigl(\phi(u_i),\, (U_r + u_i - b)_+\bigr) \;<\; b - 1, \qquad\text{so }\; \alpha := 1 - \sum_{i \in S_1} \frac{1}{k_i} > 0.$$
Assign Farkas weights $\mu_i := 0$ and:
- $\lambda_{k_i \mathbf{e}_i} := \frac{1}{\alpha k_i}$ for $i \in S_1$ (sum $\Lambda_1 = \frac{1 - \alpha}{\alpha}$);
- $\lambda_{\mathbf{1}_r + \mathbf{e}_j} := \frac{1}{\alpha}$ for $j \in S_2$, where $\mathbf{1}_r = (\underbrace{1, \dots, 1}_r, 0, \dots, 0)$;
- letting $L_{\mathrm{core}} := \Lambda_1 + |S_2|/\alpha$, assign $\lambda_{\boldsymbol{\ell}^{(j)}} := 2^{j - r - 1}(1 + L_{\mathrm{core}})$ to $\boldsymbol{\ell}^{(j)} = (\underbrace{1, \dots, 1}_{j - 1}, 2, 0, \dots, 0)$ for $j = r + 1, \dots, m$.

Verify (5) coordinate by coordinate:
- For $t \in S_1$: $\lambda_{k_t \mathbf{e}_t}(k_t - 1) - \sum_{i \in S_1 \setminus \{t\}} \lambda_{k_i \mathbf{e}_i} + 0 = k_t \lambda_{k_t \mathbf{e}_t} - \Lambda_1 = \frac{1}{\alpha} - \frac{1 - \alpha}{\alpha} = 1$ (since $\mathbf{1}_r + \mathbf{e}_j$ and $\boldsymbol{\ell}^{(j)}$ put $0$ in coordinate $t$ of $\boldsymbol{\ell} - \mathbf{1}$).
- For $t \in S_2$: $-\Lambda_1 + \lambda_{\mathbf{1}_r + \mathbf{e}_t} = -\frac{1 - \alpha}{\alpha} + \frac{1}{\alpha} = 1$.
- For $t > r$: the core vectors put $-L_{\mathrm{core}}$, earlier peeled vectors $j \in [r + 1, t - 1]$ put $-\sum_{j = r + 1}^{t - 1} 2^{j - r - 1}(1 + L_{\mathrm{core}}) = -(2^{t - r - 1} - 1)(1 + L_{\mathrm{core}})$, and $j = t$ puts $+2^{t - r - 1}(1 + L_{\mathrm{core}})$, totaling $+1$.

Verify (6): every peeled vector $j > r$ has $\boldsymbol{\ell}^{(j)} \cdot \mathbf{u} = U_j + u_j \le b$ and contributes $0$. Thus the LHS of (6) equals
$$\frac{1}{\alpha}\left[\sum_{i \in S_1} \left(u_i - \frac{b}{k_i}\right)_{\!+} + \sum_{j \in S_2} (U_r + u_j - b)_+\right]
\;=\; \frac{1}{\alpha}\left[\sum_{i = 1}^{r} \min\!\bigl(\phi(u_i),\, (U_r + u_i - b)_+\bigr) - (b - 1)(1 - \alpha)\right] \;<\; b - 1. \quad \square$$

### 3.1. Exact Single-Prime Threshold and Exact Ceiling of Integer Moments

For $m = 1$, $U_1 = u_1$ and $\phi(u_1) < b - 1$ reduces at $k_1 = 2$ to
$$u_1 - \frac{b}{2} + \frac{b - 1}{2} \;<\; b - 1 \iff u_1 \;<\; b - \frac{1}{2} \;=\; 2\log 2 - \frac{1}{2} \;=\; 0.88629436\ldots.$$
This single-prime cutoff is **sharp** for *all* $m \ge 1$ under Theorem 1: if $u_1 \ge b - \frac{1}{2}$, then the corner $\boldsymbol{\theta} = (b - 1, 0, \dots, 0) \in \Theta(\mathbf{u})$ satisfies $(\boldsymbol{\ell} - \mathbf{1}) \cdot \boldsymbol{\theta} = (\ell_1 - 1)(b - 1) > 0 \iff \ell_1 \ge 2$, which forces $\boldsymbol{\ell} \cdot \mathbf{u} - b \ge 2 u_1 - b \ge 2(b - \frac{1}{2}) - b = b - 1$, defeating (4) for every $\boldsymbol{\ell} \in \mathbb{Z}_{\ge 0}^m$ (since $\ell_1 u_1 - (\ell_1 - 1)(b - 1) - b = \ell_1(u_1 - (b - 1)) - 1 \ge 2 \cdot \frac{1}{2} - 1 = 0$).

Consequently, the exact Dickman mass excluded by $u_1 \ge b - \frac{1}{2}$ is completely elementary (since $(b - u)/u \le \frac{1}{2}/(b - \frac{1}{2}) < 1$ on $[b - \frac{1}{2}, 1]$, where $R(t) = t$):
$$M_{u_1} \;=\; \int_{b - 1/2}^{1} R\!\left(\frac{b - u}{u}\right) du \;=\; \int_{b - 1/2}^{1} \frac{b - u}{u}\,du \;=\; b\log\!\left(\frac{1}{b - 1/2}\right) - \left(\frac{3}{2} - b\right) \;=\; 0.05362861\ldots \quad (4.0635\% \text{ of } c_0).$$
Thus the exact ceiling of all integer-moment certificates is $C_{\mathrm{ceil}} = c_0 - M_{u_1} = 1.26614888\ldots$ ($95.9365\%$ of $c_0$, giving $e^{-\gamma} C_{\mathrm{ceil}} = 0.71089129\ldots$).

### 3.2. Exact Quadratures and Converged Integrals

For $m \le 1$, Theorem 2 covers $W \le b/2$ together with $u_1 \in (0, b - \frac{1}{2})$ and $W \in (\max(u_1, b/2),\, (b + u_1)/2]$, giving the closed-form 1D integral
$$I_1 \;=\; \frac{b}{2} \;+\; \int_0^{b - 1/2} \left[R\!\left(\frac{b - u}{2 u}\right) - R\!\left(\max\!\left(0,\, \frac{b/2 - u}{u}\right)\right)\right] du \;=\; 0.96860012\ldots \;\implies\; e^{-\gamma} I_1 \;=\; 0.54382972\ldots$$
Exact 2D and 3D quadratures in [verify_uniform_opt.py](verify_uniform_opt.py) yield $I_2 = 1.102834$ ($0.619196\,V$, $83.56\%$ of $c_0$) and $I_3 = 1.167416$ ($0.655457\,V$, $88.46\%$ of $c_0$). Notice that for any divisor $d$ with $W < b$, once we peel primes down to $u_m \le b - W$, every subsequent index satisfies $U_j + u_j \le W + u_j \le b$ and peels at zero cost; thus as $m \to \infty$, Theorem 2 certifies $d$ whenever its finite *core* $(u_1, \dots, u_{r^*})$ ($r^* = \max\{j : U_j + u_j > b\}$) satisfies (7). High-precision Dickman Monte Carlo ($N = 500{,}000$, matching exact $I_0, I_1, I_2, I_3, C_{\mathrm{ceil}}$ to $\le 0.001$) gives:
- **Theorem 2 ($m \to \infty$):** $I_{\mathrm{peel}} = 1.22386 \pm 0.00049$ ($92.73\%$ of $c_0$) $\implies$ **$0.68715 \pm 0.00027\,V$**.
- **Theorem 1 (Full Farkas LP on the peeled core, all dual certificates independently verified):** rescues $29.40\%$ of the remaining $r^* \le 6$ missed cores below $u_1 < b - \frac{1}{2}$ (e.g., $(0.581, 0.457, 0.260)$ via $\mathcal{L} = \{(2,0,1),(0,3,0),(1,0,3)\}$ with cost $0.2142 < 0.3863$, and $(0.514, 0.389, 0.301, 0.052)$ with zero cost), raising the unconditional bound to $I_{\mathrm{LP}} = 1.23573 \pm 0.00059$ ($93.63\%$ of $c_0$) $\implies$ **$0.69381 \pm 0.00033\,V$**.

---

## 4. Applicability of Green–Ruzsa (Prop. 4.1) and Sharp Conditional Closure

### 4.1. Applicability Audit of Green–Ruzsa (2019), Prop. 4.1

In Ben Green and Imre Z. Ruzsa, *"On the arithmetic Kakeya conjecture of Katz and Tao"* (*Period. Math. Hungar.* 78 (2019), 135–151; arXiv:1712.02108), Section 4 studies
$$G_k(N) \;:=\; \min_{p_1 < \dots < p_N,\, |I| = k p_N} \left| I \cap \bigcup_{i = 1}^{N} p_i \mathbb{Z} \right|$$
and proves in **Proposition 4.1** that $F'_k(N) \le G_k(N) \le k F'_k(N)$, where $F'_k(N)$ is the minimum cardinality of a set $E \subset \mathbb{Z}$ containing a $k$-term arithmetic progression for each of $N$ arbitrary distinct common differences. Conjecture 5 (equivalent to the Arithmetic Kakeya Conjecture, Conjecture $1'$) asserts $G_k(N) \gg_k N^{1 - \gamma_k}$ with $\gamma_k \to 0$ as $k \to \infty$ (while Theorem 1.2 shows $\gamma_k \gg 1/\log\log k$).

Directly invoking Proposition 4.1 on medium primes $p \in (y^{b - 1/2}, y]$ inside $I_j$ of length $h_Q = y^{b + o(1)}$ fails for **three** structural reasons:

1. **Wrong progression-length and prime-set regime.** Proposition 4.1 takes *fixed* $k$ as $N \to \infty$ over an *adversarially chosen* thin set of $N$ primes (where $p_N$ may be arbitrarily large relative to $N$). In our setting the primes are *all* consecutive primes in $[P, 2P]$ ($N = |\mathcal{Q}| \asymp y^\alpha / \log y$ with $\alpha \in [b - \frac{1}{2}, 1]$) and the progression lengths $L_p = \lfloor h_Q / p \rfloor \asymp y^{b - \alpha} \in [y^{0.3863},\, y^{0.5000}]$ grow polynomially in $N$.
2. **Insufficient lower bound without multiplicative difference inflation.** Even if $F'_k(N) \ge N^{1 - o(1)}$ applied directly to $N = y^\alpha$ primes, that would only give $|E| \ge y^{\alpha - o(1)} \le y$, which does **not** beat the saturation ceiling $|E| \le 4 V = y^{1 + o(1)}$! To beat $y^1$, one must exploit the long progression length $L_p = y^{b - \alpha}$ to generate $M_{\mathrm{diff}} \asymp L_p \cdot N = y^{b - o(1)} = y^{1.3863 - o(1)}$ distinct differences $d \cdot p$.
3. **Unconditional Katz–Tao and Schoen BSG fall short of $u_1 = b - \frac{1}{2}$.** Applying the best known unconditional Arithmetic Kakeya exponent $F'_r(M) \gg M^{1/\gamma}$ with $\gamma = 1.6751308\ldots$ (largest root of $x^3 - 4x + 2 = 0$, Katz–Tao 2002; $1/\gamma = 0.596968\ldots$) to $M_{\mathrm{diff}} = y^{b - o(1)}$ yields $|E| \gg y^{b/\gamma - o(1)} = y^{0.8276 - o(1)} \ll y^1$. Likewise, applying Schoen's sharpest Balog–Szemerédi–Gowers bound ($|A' - A'| \ll \eta^{-4} E$) to the 3-AP graph $G \subset E \times E$ ($|G| = N L^2$, $|A +_G B| \le E$, $|A -_G B| = N L$) gives $E \gg L N^{5/9} = y^{b - \frac{4}{9}\alpha}$, beating $y^1$ only for $\alpha < \frac{9}{4}(b - 1) = 0.8692 < b - \frac{1}{2} = 0.8863$.

### 4.2. Sharp Conditional Closure to $0.74100159\ldots V$

Despite the non-applicability of Proposition 4.1 verbatim, combining our exponential prefix-tail separation (Section 1–2) with the **constant-density** upper bound on $E_B$ bridges directly to $F'_r(M)$ at a threshold strictly below the full Arithmetic Kakeya Conjecture.

**Hypothesis $\mathrm{AK}(\theta)$:** *There exists a fixed integer $r \ge 3$ such that every finite set $E \subset \mathbb{Z}$ containing an $r$-term arithmetic progression for each of $M$ distinct positive common differences satisfies $|E| \gg_{r, \varepsilon} M^{\theta - \varepsilon}$ for every $\varepsilon > 0$.*

**Theorem 3 (Sharp Conditional Closure).** *Assume $\mathrm{AK}(\theta)$ for some fixed $\theta > \frac{1}{2\log 2} = 0.72134752\ldots$ (in particular, assume Green–Ruzsa Conjecture $1'$ / Conjecture 5). Then uniformly over every residue class $a \bmod M$,*
$$\mu_a(X) \;\ge\; \bigl(e^{-\gamma} c_0 - o(1)\bigr) V \;=\; \bigl(0.74100159\ldots - o(1)\bigr) V.$$
*Combined with [arithmetic-mean.md](../arithmetic-mean.md), the zero class $a \equiv 0 \pmod M$ asymptotically attains the minimum all-shift harmonic mean over all $a \bmod M$.*

*Proof.*
Fix any small $\varepsilon > 0$. Choose $\eta_0 = \eta_0(\varepsilon) > 0$, $m_{\max} = \lfloor b / \eta_0 \rfloor$, and a finite grid of strictly ordered boxes $\mathcal{B}$ with $U^+(B) \le b - \varepsilon$ and $m \le m_{\max}$ whose covered Dickman region $\Omega(\mathcal{B})$ has measure $\ge c_0 - \varepsilon$. (Any divisor with $W \le b - \varepsilon$ and at most $m_{\max}$ prime factors $> y^{\eta_0}$ has $U_m \le b - \varepsilon$ and $y^{\eta_0}$-smooth tail $s \le y^{(b - U_m)/2}$ outside an $O(\rho(\varepsilon/(2\eta_0))) \to 0$ fraction.)

Suppose for contradiction that $\mu_a(X) \le 2 V$ (otherwise $\mu_a(X) > e^{-\gamma} c_0 V$ holds trivially), and consider any central $j \in \mathcal{J}$ and box $B \in \mathcal{B}$ of length $m \le m_{\max}$.
1. **Saturation bound on $|E_B|$.** Every $k \in E_B = \{k \in I_j : N_B(k) > R_3\}$ has $\omega_{>P}(k) \ge N_B(k)^{1/m} > R_3^{1/m} = y^{(b - 1)/m + o(1)} \gg \lambda + \lambda^{2/3}$, so by Lemma 1(3), $\Pr(Z \ge j - \omega_{>P}(k)) \ge 1/2$. Since $\mu_a(X) \le 2 V$ and $I_j \subset [1, T_0]$ loses at most $o(V)$ discarded labels, $\frac{1}{2}|E_B| \le (2 + o(1)) V$, forcing
   $$|E_B| \;\le\; 5 V \;=\; y^{1 + o(1)}.$$
2. **Constant-density reduction (avoiding any $M_1$ loss).** On $k \notin E_B$, we retain $\min(B_{k, B, q}, M_1) \le M_1$, so (3) holds verbatim. On $k \in E_B$, instead of bounding $\min(B_{k, B, q}, M_1)$ by $M_1$, bound it above by $B_{k, B, q}$:
   $$\sum_{k \in E_B} \sum_{\substack{q \in B \\ q \mid (a - k)}} \min\bigl(B_{k, B, q},\, M_1\bigr)
   \;\le\; \sum_{k \in E_B} \sum_{\substack{q \in B \\ q \mid (a - k)}} B_{k, B, q}
   \;=\; \sum_{d \in \mathcal{D}_B} \bigl|E_B \cap P_d(a)\bigr|,$$
   where $\mathcal{D}_B$ is the disjoint set of divisors $d = q \cdot s$ ($q \in B$, $s_{\min}(B, q) < s \le z_0(q)$) and $P_d(a) := \{k \in I_j : d \mid (a - k)\}$ is an arithmetic progression of length $L_d = |P_d(a)| = (1 + o(1)) h_Q / d$. Notice that every $d = q s \in \mathcal{D}_B$ satisfies $d \le q z_0(q) \le \sqrt{h_Q q} \le y^{b - \varepsilon/2 + o(1)}$, so $L_d \ge y^{\varepsilon/2 - o(1)} \to \infty$ uniformly.
3. **Popular divisors and Varnavides–Szemerédi.** Suppose box $B$ loses at least $\varepsilon_1 > 0$ fraction of its main term: $\sum_{d \in \mathcal{D}_B} |E_B \cap P_d(a)| \ge \varepsilon_1 \sum_{d \in \mathcal{D}_B} L_d$. Call $d \in \mathcal{D}_B$ *popular* if $|E_B \cap P_d(a)| \ge \frac{\varepsilon_1}{2} L_d$. Then $\sum_{d \in \mathcal{D}_B \text{ pop}} L_d \ge \frac{\varepsilon_1}{2} \sum_{d \in \mathcal{D}_B} L_d$, so $\sum_{d \in \mathcal{D}_B \text{ pop}} \frac{1}{d} \gg \varepsilon_1 \log y$ (for any box of positive Dickman volume). By pigeonholing over the $O(\log y)$ dyadic scales $D = 2^\nu \le y^{b - \varepsilon/2 + o(1)}$, there exists a dyadic scale $D$ containing $\gg \varepsilon_1 D$ popular divisors $d \in (D, 2D] \cap \mathcal{D}_B$.

   For each popular $d \in (D, 2D]$, the set $E_B \cap P_d(a)$ has **constant density** $\ge \frac{\varepsilon_1}{2}$ inside the progression $P_d(a)$ of length $L_d \asymp h_Q / D \ge y^{\varepsilon/2 - o(1)}$. By Szemerédi's theorem and Varnavides's averaging trick for the fixed integer $r \ge 3$ from $\mathrm{AK}(\theta)$, $E_B \cap P_d(a)$ contains $\ge c(\varepsilon_1, r) L_d^2$ nontrivial $r$-term arithmetic progressions, hence at least $c(\varepsilon_1, r) L_d$ distinct steps $t \cdot d \in [1, h_Q]$ ($1 \le t \le L_d$).
4. **Difference counting and contradiction.** Each integer $n = t \cdot d \in [1, h_Q]$ arises from at most $\tau(n) \le \max_{m \le h_Q} \tau(m) = y^{o(1)}$ pairs $(t, d)$. Therefore $E_B$ contains an $r$-term arithmetic progression for at least
   $$M_{\mathrm{diff}} \;\ge\; \frac{(\gg \varepsilon_1 D) \cdot c(\varepsilon_1, r) (h_Q / D)}{y^{o(1)}} \;=\; y^{b - o(1)}$$
   distinct common differences. Applying $\mathrm{AK}(\theta)$ gives $|E_B| \gg_{r, \eta} y^{b\theta - \eta} \gg y^{1 + c'}$ (picking $\eta < (b\theta - 1)/2 > 0$), contradicting $|E_B| \le 5 V = y^{1 + o(1)}$.

Hence every box $B \in \mathcal{B}$ loses at most $\varepsilon_1$ fraction of its main term. Letting $\varepsilon_1 \downarrow 0$ and $\varepsilon \downarrow 0$ finishes the proof. $\square$

*Remark (Why neither ingredient works alone).* Plain linear truncation $B_k(D)$ without exponential prefix-tail separation only bounds the capped set $\{B_k(D) > M_0\}$ by $h_Q / M_0 = y^{b - o(1)}$, which already matches the full Arithmetic Kakeya lower bound $y^{b - o(1)}$ and produces no contradiction. Conversely, using $M_1$ instead of $B_{k, B, q}$ on $E_B$ would drop the progression density to $\delta \asymp (\log V)^{-4}$, outside current quantitative Szemerédi bounds for $r \ge 5$. Combining exponential prefix-tail separation on $I_j \setminus E_B$ with the uncapped divisor incidence bound on $E_B$ simultaneously achieves $|E_B| \le y^{1 + o(1)}$ and $\delta = \Omega(1)$.

---

## 5. Explicit Residue Templates $a \bmod M$, Convexity Barrier, and Finite-$y$ Transients

Can an explicit residue template $a \bmod M$ beat the zero class $0.74100159\ldots V$? Theorem 1 rules out dropping below $0.6938\,V$ unconditionally, and Theorem 3 rules out *any* asymptotic improvement below $0.74100159\ldots V$ under $\mathrm{AK}(\theta)$ ($\theta > 0.72135$). Direct analysis of natural adversarial templates explains why attempts to concentrate divisors fail:

1. **Medium-prime union minimization fails by convexity of $2^x$.** For medium primes $p \in (\sqrt{h}, y]$, greedy alignment shrinks the union density $|U|/h$ on $[1, h]$ sharply (at $y = 397, h = 4005$, from $0.3368$ at $a = 0$ down to $0.2397$), yet **increases** the capped divisor average $\frac{1}{h} \sum_{k = 1}^h \min(2^{\omega_{\mathrm{med}}(a - k)}, 16)$ from $1.3368$ up to $1.4924$ ([verify_uniform_opt.py](verify_uniform_opt.py), Section 5). Below the saturation cap, colliding two primes onto one shift replaces $2 + 2 = 4$ by $1 + 4 = 5$, strictly hurting the adversary; $a \equiv 0 \pmod M$ actually *minimizes* $2^{\omega_{(\sqrt{h}, y]}}$ pointwise because $p_1 p_2 > h$ enforces zero collisions on $[1, h]$. To benefit from collisions, an adversary must push $\omega(a - k)$ past $\lambda \approx \log V$ on a single shift—which requires concentrating $\ge y^{b - 1}$ incidences per point onto $\le y$ points, hitting the Arithmetic Kakeya barrier.
2. **Positive integer shifts $a = +R$ are finite-$y$ transients converging back to $c_0$.** For fixed $T = y^b$ and $a = +R$ ($1 \le R \ll K$), splitting $1 \le k \le K$ at $k = R$ gives
   $$f_y(+R;\, T) \;=\; \#\{1 \le j < R : T\tau(j_{\le y}) > R - j + 2\} \;+\; 1 \;+\; \#\{1 \le m \le K - R : T\tau(m_{\le y}) > R + m + 2\}.$$
   At small $y$ (e.g., $y = 199, T = 1537, R = 50 T$), $f_y(+50T; T)/(T\log y) = 1.621$ dips $8.5\%$ below $f_y(0; T)/(T\log y) = 1.773$ because $50 \approx y^{0.74}$ shifts the scale of small $m$ substantially below $R + m$. Asymptotically, however, the $\tau$-tilted distribution of $\tau(j_{\le y})$ concentrates at $u \approx (\log y)^{2\log 2} = y^{o(1)}$; at $R = \alpha T (\log y)^{2\log 2}$, both $j \in [1, R]$ and the contributing $m \asymp R$ satisfy $\log j, \log m = (b + o(1))\log y$, so the two sums converge to $T \mathbb{E}[\min(Z_0, R/T)] + T \mathbb{E}[(Z_0 - R/T)_+] = T \mathbb{E}[Z_0] = (c_0 + o(1)) T \log y$ by the exact identity $\min(Z, u) + (Z - u)_+ = Z$. Negative shifts $a = -R$ with $R = y^w$ ($w > b$) only enlarge $|a - k| \approx y^w$, pushing the constant upward to $\int_0^w \rho(u)\,du > c_0$.
3. **Single-block numerical convergence.** On $I = [1, \lfloor y^b \rfloor]$ across $y \in \{199, 401, 797, 1597\}$, the saturation-capped average ($M_{\mathrm{sat}} = \lfloor y^{b - 1} \rfloor$) climbs steadily toward $c_0 = 1.3198$ for $a = 0$ ($0.9076 \to 1.1029$), $a = \lfloor h/2 \rfloor$ ($0.9146 \to 1.0893$, converging to $a = 0$ as the single-spike $O(1/\log y)$ edge saving vanishes), and random $a \bmod M$ ($0.8550 \to 1.0414$, lagging at finite $y$ only because $y^{b - 1}$ is still smaller than $(\log y)^4$ at $y \le 1597$, while the $(\log y)^4$-capped random average is already at $1.8077 \approx e^\gamma$).

---

## 6. General Deterministic Short-Interval Inequality and Transfer to $H_2$

### 6.1. Deterministic $(b, \beta)$ Capped-Divisor Theorem on Arbitrary Intervals

Stripping away $M$ and $Z$, our multi-scale Farkas method proves a standalone deterministic inequality on *every* translated interval of length $h = y^b$ ($b > 1$) under an arbitrary power cap $M_{\mathrm{cap}} = y^\beta$ ($\beta \in (0, b)$): replacing $b - 1$ by $\beta$ in Theorem 2 defines $\phi_\beta(u) := \min_{k \ge 2}[(u - b/k)_+ + \beta/k]$, with single-prime cutoff $u_1 < \frac{b + \beta}{2}$ (interpolating smoothly between $\frac{b}{2}$ at $\beta = 0$ and full $b$ at $\beta = b$) and uniform lower bound
$$\inf_{a \in \mathbb{Z}} \frac{1}{h \log y} \sum_{k = 1}^{h} \min\bigl(\tau_{\le y}(a - k),\, y^\beta\bigr) \;\ge\; C(b, \beta) - o(1).$$

### 6.2. Scope and Limitations for Erdős–Selfridge #647 ($H_2$)

- **What this establishes for $H_2$:** No small-prime residue template modulo the growing Landau–Page-omitted modulus $M$ ($y = V/(\log V)^4$) can depress the harmonic-mean violation count $\mu_a(X)$ below $(0.6938 - o(1)) V$ unconditionally (nor below $(0.741002 - o(1)) V$ under $\mathrm{AK}(\theta)$ for $\theta > 0.72135$). In particular, the first-moment advantage of $a \equiv 0 \pmod M$ over a generic class ($0.741\,V$ vs $1.000\,V$) is already within $6.4\%$ of the unconditional lower bound across *every* residue class $a \bmod M$, ruling out "shifted-sieve" or "divisor-hiding" first-moment templates that try to drive the class mean toward $0$ on $k \le V^{1.45}$.
- **What this does *not* establish for $H_2$:** A uniform lower bound $\mu_a(X) \ge (0.6938 - o(1)) V$ controls only the **first moment** of $N(n)$ on the progression $n \equiv a \pmod M$. It does **not** solve Erdős–Selfridge #647: as highlighted in [arithmetic-mean.md](../arithmetic-mean.md), [uniform-mean.md](../uniform-mean.md), and [dispersion/prime-poor.md](../dispersion/prime-poor.md), a progression with mean $\asymp V$ can still harbor a sparse subpopulation (even of cardinality $X^{1 - o(1)}$) of endpoints with far fewer violations, or potentially $N(n) = 0$. Converting uniform mean lower bounds into a contradiction for $N(n) = 0$ still requires controlling the **lower tail / joint correlation** across shifts $k$ (or bounding the conditional mean restricted to a zero-violation event, where one-variable equidistribution modulo $M/g_k$ is broken by conditioning on the other shifts).
