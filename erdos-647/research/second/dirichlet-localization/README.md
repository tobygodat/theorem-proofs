# Dirichlet Weight $n^{-s}$, Hurwitz Residue Laws, and Multiplicative Products $n = M \cdot a \cdot b$ for Localizing $S(D)$

This note analyzes size-sensitive multiplicative sampling for Erdős–Selfridge #647 via:
1. the **Dirichlet probability measure** $\mu_s(\{n\}) = n^{-s} / \zeta(s)$ ($s = 1 + \sigma > 1$) and its exact Hurwitz zeta residue probabilities $\mu_s(n \equiv r \pmod q) = q^{-s} \zeta(s, r/q) / \zeta(s)$ (both untruncated and truncated/smoothed, and conditioned on multiples $n = M m$), and
2. **random multiplicative products** $n = M \cdot a \cdot b$ (both uniform $(a, b) \in (A, 2A] \times (B, 2B]$ and Dirichlet-sampled $(a, b) \sim \mu_s \times \mu_s$, whose product distribution is $\mu_s^{*2}(m) = \tau(m) m^{-s} / \zeta(s)^2$),

comparing both routes directly against the unconditional multiscale bound
$$
\log s(D) \;\le\; (\log D)^{e \log 2 + \epsilon} \qquad (e \log 2 = 1.884169\ldots)
$$
in [`research/second/transfer-improvement/multiscale.md`](../transfer-improvement/multiscale.md) and against the H2 threshold $s(D) < (D+1)^2$.

## Summary Verdict

The single-class estimates developed here do not give a representative below $(D+1)^2$ or an improvement on the multiscale exponent. The total-variation estimates concern uniform approximation over all subsets of residues. An estimate for a particular sum of short-shift classes can be better. The calculations and finite examples are in [`verify_dirichlet.py`](verify_dirichlet.py) / [`verify_dirichlet.txt`](verify_dirichlet.txt):

1. **Universal Total-Variation Collapse Above the Height (Theorem 1):** Even though $\mu_s(n \equiv r \pmod q) = q^{-s}\zeta(s, r/q)/\zeta(s)$ is exact for $q$ exceeding the height, *every* probability measure $w$ on $\mathbb{Z}_{\ge 1}$ with height tail $w((X, \infty)) \le \varepsilon_X$ satisfies $d_{\mathrm{TV}}(w \bmod q, U_q) \ge 1 - X/q - \varepsilon_X$ for all $q > X$. For $\mu_{1+\sigma}$, $d_{\mathrm{TV}}(\mu_{1+\sigma} \bmod q, U_q) \ge 1 - (1 + \sigma^{-1})(\sigma q)^{-\sigma/(1+\sigma)} \to 1$ as $\sigma q \to \infty$: the exact Hurwitz law concentrates $1 - o(1)$ of its mass on $r = O(e^{1/\sigma}) \ll q$ and prevents uniformly accurate transfer for all residue events far above the height in `multiscale.md` (which already requires $\log q \asymp (\log D)^{e \log 2 + \epsilon}$).
2. **Hurwitz Distortion on Small Moduli & Failure of Alternating Sieve Transfer (Theorem 2):** Below the height ($q \ll e^{1/\sigma}$), untruncated $\mu_{1+\sigma}$ is strictly *worse* than uniform $\Pr_X$ on $(X, 2X]$: its relative discrepancy from $1/q$ is $\Theta(\sigma \log q) = \Theta(\log q / \log X)$ on generic residues and spikes to $\Theta(\sigma q) = \Theta(q / \log X)$ at $r = 1$ (already exceeding $100\%$ for $q > \log X$, vs. uniform $\Pr_X$'s $O(q/X)$). In `multiscale.md`'s alternating Bonferroni sum of $\ell_1$-mass $e^{2\mu}$, this turns $\log X \asymp L^{e \log 2}$ into doubly exponential $\log X \gg e^{2\mu}$. Smoothly truncating $m^{-s}$ to $(X, 2X]$ eliminates the head spike but merely recovers smooth dyadic weighting on $(X, 2X]$, hitting the exact same $q \le X$ wall and exponent $e \log 2$.
3. **Catastrophic Breakdown of Prime Independence at $n - k$ Under $\mu_s$ (Theorem 3):** While primes dividing $n$ ($k = 0$) are *exactly* independent under $\mu_s$ ($\mu_s(P^-(n) > D) = \prod_{p \le D}(1 - p^{-s})$), primes dividing $M m - 1$ ($k = 1$) are neither independent nor positively/negatively associated (Harris/FKG fails):
   - The naive independent Hurwitz product $\Pi_s^{\mathrm{ind}}(D; M) = \prod_{p \le D,\, p \nmid M}(1 - \mu_s(p \mid (M m - 1)))$ stays bounded **strictly away from $0$** as $D \to \infty$ for every fixed $s > 1$, whereas the true $\mu_s(P^-(M m - 1) > D)$ decays as $O((D/M)^{-\sigma}/\log D) \to 0$ (exact ratio $1.58 \times 10^{-3}$ at $D = 1000, s = 2, M = 1$).
   - Concrete prime pairs exhibit simultaneously huge positive correlation spikes ($153.1\times$ at $(59, 61)$ for $M = 360, s = 2$) and deep negative suppression ($0.077\times$ at $(7, 13)$).
4. **Hurwitz Averaging Over $S(D)$ & Sophie Germain Tail-Subtraction Barrier (Theorem 4):** Averaging $\mu_s(n \equiv r \pmod{P_D})$ over $r \in S(D)$ splits into a tail $n > P_D$ (bounded by $\delta(S(D)) P_D^{-\sigma}$) and the head $\zeta(s)^{-1} \sum_{r \in S(D)} r^{-s}$, whose principal ($a = 0$) additive harmonic is $\delta(S(D)) \ge D^{-2\kappa - o(1)}$. Although $\delta(S(D))$ exceeds $\mu_s([(D+1)^2, \infty)) \approx D^{-2\sigma}$ for $\sigma > \kappa$, the non-principal polylogarithm sum cancels $99.96\%$–$99.995\%$ of $\delta(S(D))$ on actual $S(14), S(16)$ (since $\mathrm{Li}_s(e(a/P_D))/\zeta(s) \to 1$ across the entire frequency band $1 \le |a| \ll P_D / e^{1/\sigma}$). Moreover, by Selberg's 2D upper sieve + Abel summation on $k = 1, 2$ alone, $\mu_s(m \ge 2,\; M m \in S(D) \cap [1, (D+1)^2)) \ll \sigma (\log\log(3M))^2$ uniformly in $D, M, \sigma > 0$, forcing any direct tail subtraction $\mu_s(S(D)) > \mu_s([(D+1)^2, \infty))$ into the singular regime $\sigma \gg \log\log Y / \log Y$ ($Y = (D+1)^2 / M$).
5. **Bilinear / Random-Product Sampling $n = M \cdot a \cdot b$ (Theorem 5):** Replacing $n = M m$ by a random product $n = M a b$ ($a \sim A, b \sim B, M A B = X$) or $t$-fold Dirichlet convolution $\mu_s^{*t}$ loses on **both** equidistribution and prime clearing:
   - Single-class equidistribution $M a b \equiv R \pmod q$ has Weil/Kloosterman error $O(\sqrt{q}\tau(q)\log^2 q)$, giving a useful single-class guarantee up to $q \ll \max(A, B, (X/M)^{2/3}) \le X/M$ (strictly worse than linear $M m$'s $q \ll X/M$; verified $45\times$ worse max relative error already at $q / X = 0.0125$). Theorem 1 bounds the total-variation error for $q>4X$. The single-class estimates given here leave the multiscale rank obstruction in place.
   - On marginal shift survival, $n = M a b$ only trims $\Pr(p \mid (Mab - k))$ from $1/p$ to $\frac{1}{p}(1 - 1/p)$ ($O(1/w)$ total harmonic change, leaving the survival exponent $\kappa = 0.7410\ldots$ unchanged). At fixed height $X$, a deterministic primorial $M_y = \operatorname{lcm}(1, \dots, y)$ maximizes prime clearing per bit of $\log n$ and strictly beats random products $M a b$ and $M a b c$ (verified at $[10^{12}, 2 \cdot 10^{12}]$ for $S(400)$: `M13*m` mean $7.00$, `M13*a*b` $6.53$, `M13*a*b*c` $6.32$, vs. `M19*m` $5.65$ and `M23*m` $4.86$).

---

## 1. Theorem 1: Universal Total-Variation Collapse Above the Height

### Theorem 1
Let $w$ be any probability measure on $\mathbb{Z}_{\ge 1}$, and for $X \ge 1$ let $\varepsilon_X := w((X, \infty))$. For every integer modulus $q > X$, let $p_q(r) := w(\{n \ge 1 : n \equiv r \pmod q\})$ ($1 \le r \le q$) and let $U_q$ be the uniform law on $\mathbb{Z}/q\mathbb{Z}$. Then
$$
d_{\mathrm{TV}}(p_q, U_q) \;:=\; \frac{1}{2} \sum_{r=1}^q \left|p_q(r) - \frac{1}{q}\right| \;\ge\; 1 - \frac{X}{q} - \varepsilon_X.
$$
In particular, for the Dirichlet measure $\mu_s$ ($s = 1 + \sigma > 1$) and every $q \ge 1/\sigma$,
$$
d_{\mathrm{TV}}(\mu_s \bmod q,\, U_q) \;\ge\; 1 - (1 + \sigma^{-1})(\sigma q)^{-\sigma/(1+\sigma)}.
$$

*Proof.*
Every positive integer $n \equiv r \pmod q$ with $X < r \le q$ satisfies $n \ge r > X$. Therefore
$$
\sum_{r = \lfloor X \rfloor + 1}^{q} p_q(r) \;\le\; w\bigl((X, \infty)\bigr) \;=\; \varepsilon_X.
$$
Since $d_{\mathrm{TV}}(p_q, U_q) = \max_{E \subseteq \{1,\dots,q\}} (U_q(E) - p_q(E))$, choosing $E = \{\lfloor X \rfloor + 1, \dots, q\}$ gives
$$
d_{\mathrm{TV}}(p_q, U_q) \;\ge\; \frac{q - \lfloor X \rfloor}{q} - \varepsilon_X \;\ge\; 1 - \frac{X}{q} - \varepsilon_X.
$$
For $w = \mu_{1+\sigma}$, integral comparison gives $\varepsilon_X = \zeta(1+\sigma)^{-1} \sum_{n > X} n^{-1-\sigma} \le \frac{X^{-\sigma}}{\sigma \zeta(1+\sigma)} \le X^{-\sigma}$ (since $\sigma \zeta(1+\sigma) = 1 + \gamma \sigma + \dots > 1$ for all $\sigma > 0$). Optimizing $X = (\sigma q)^{1/(1+\sigma)} \in [1, q]$ yields $X/q + X^{-\sigma} = (1 + \sigma^{-1})(\sigma q)^{-\sigma/(1+\sigma)}$. $\square$

**Consequence for `multiscale.md`:** In `multiscale.md` (Section "What information is missing at smaller heights"), pushing $\log s(D)$ below $(\log D)^{e \log 2}$ requires transferring joint events of rank $R \ge L^{e \log 2 - 1}$ with CRT moduli $q = \prod_{j=1}^R p_j \approx D^R = \exp(L^{e \log 2})$, which exceed the height $X = \exp(L^\beta)$ whenever $\beta < e \log 2$. Theorem 1 shows that **no** size-sensitive weight $w$ concentrated below $X$ — neither $\mu_s$, nor $\mu_s^{*t}$, nor a random product $n = M a b \in [1, 4X]$ — can approximate the product law modulo $q > X$; the exact Hurwitz closed form $q^{-s}\zeta(s, r/q)/\zeta(s)$ merely makes the singularity explicit ($1 - o(1)$ of the mass piles onto $r \le O(e^{1/\sigma})$).

---

## 2. Theorem 2: Hurwitz Bias Below the Height ($q \ll e^{1/\sigma}$)

For $1 \le r \le q$ and $s = 1 + \sigma > 1$, split off the $j = 0$ term:
$$
\mu_s(n \equiv r \pmod q) \;=\; \frac{q^{-s} \zeta(s, r/q)}{\zeta(s)} \;=\; \frac{r^{-s}}{\zeta(s)} + \frac{q^{-s} \zeta(s, 1 + r/q)}{\zeta(s)}.
$$
As $\sigma \to 0^+$ with $\sigma \log q = o(1)$, using $\zeta(1+\sigma, 1+x) = \sigma^{-1} - \psi(1+x) + O(\sigma)$ and $\zeta(1+\sigma) = \sigma^{-1} + \gamma + O(\sigma)$:
$$
q \cdot \mu_s(n \equiv r \pmod q) - 1 \;=\; \frac{q \, r^{-1-\sigma}}{\zeta(1+\sigma)} - \sigma\bigl(\log q + \gamma + \psi(1 + r/q)\bigr) + O\!\left((\sigma \log q)^2\right).
$$
- **At $r = 1$:** $q \cdot \mu_s(n \equiv 1 \pmod q) - 1 = \sigma q (1 + O(\sigma))$ — a **$>100\%$ relative error** already at $q > 1/\sigma = \log X$ (verified in `verify_dirichlet.txt`: at $q = 27\,720$, $\sigma = 0.05$, where $e^{1/\sigma} = 4.85 \times 10^8 = 17\,500 q$, we already have $d_{\mathrm{TV}} = 0.3067$ and $\max_r |q p_r - 1| = 1\,346.5$!).
- **On generic $r \asymp q$:** the systematic relative bias is $-\sigma \log q = -\frac{\log q}{\log X}$ (only polynomially small in $\log X$, vs. uniform $\Pr_X$'s exponentially small $O(q/X)$). In any alternating Bonferroni expansion of $\ell_1$-probability mass $e^{2\mu}$ (as in `multiscale.md` eq. (10)), keeping $(\log q / \log X) e^{2\mu} = o(b_E P_F)$ forces $\log X \gg e^{2\mu}$ (doubly exponential in $L^{\beta_0}$).
- **Smooth truncation:** Multiplying $n^{-s}$ by a smooth bump $\phi(n/X)$ supported on $[X, 2X]$ removes the $r = 1$ spike and makes the per-class error $O_A((q/X)^A)$ for $q \le X^{1-\epsilon}$, but reduces the measure to an ordinary smooth dyadic weight on $[X, 2X]$, recovering the exact same `multiscale.md` exponent $e \log 2$ without crossing it.

---

## 3. Theorem 3: Exact Independence at $n$ ($k = 0$) vs. Collapse at $n - k$ ($k \ge 1$)

### Theorem 3 (Anti-Independence & Breakdown of Harris/FKG at $k = 1$)
Let $s = 1 + \sigma > 1$ and $M \ge 1$. Under $\mu_s$ on $m \ge m_0$ ($m_0 = 3$ if $M = 1$, $m_0 = 1$ if $M \ge 2$ with $M - 1$ composite, or any $M \ge 2$ once $D \ge M$):
1. **(Exact independence at $k = 0$):** On $m \ge 1$, the events $\{p \nmid m\}$ are mutually independent across all primes $p$, with $\mu_s(P^-(m) > D) = \prod_{p \le D} (1 - p^{-s}) \to \zeta(s)^{-1} > 0$ as $D \to \infty$.
2. **(Collapse of the naive Hurwitz product at $k = 1$):** For every prime $p \nmid M$, the smallest positive solution $a_p \in \{1, \dots, p-1\}$ to $M a_p \equiv 1 \pmod p$ satisfies $M a_p \ge 1 + p$, hence $a_p > p / M$. Therefore
   $$
   \mu_s\bigl(p \mid (M m - 1)\bigr) \;=\; \frac{a_p^{-s}}{\zeta(s)} + \frac{p^{-s}\zeta(s, 1 + a_p/p)}{\zeta(s)} \;\le\; \left(\frac{M^s}{\zeta(s)} + 1\right) p^{-1-\sigma},
   $$
   which is **summable** over all primes $p$. Hence the independent-prime Hurwitz product satisfies
   $$
   \liminf_{D \to \infty} \prod_{\substack{p \le D \\ p \nmid M}} \bigl(1 - \mu_s(p \mid (M m - 1))\bigr) \;=\; c(s, M) \;>\; 0,
   $$
   whereas every $m \in [m_0, D/M]$ has $2 \le M m - 1 < D$ and is deterministically divisible by some prime $p \le D$, forcing
   $$
   \mu_s\bigl(P^-(M m - 1) > D \mid m \ge m_0\bigr) \;\le\; \mu_s\bigl(m > D/M \mid m \ge m_0\bigr) \;\ll_{s, M}\; \left(\frac{D}{M}\right)^{-\sigma} \;\longrightarrow\; 0.
   $$
3. **(Non-monotonic pairwise correlations):** For distinct primes $p_1, p_2 \nmid M$ with $M a_i \equiv 1 \pmod{p_i}$ and $M a_{12} \equiv 1 \pmod{p_1 p_2}$ ($1 \le a_{12} < p_1 p_2$), the correlation ratio $\frac{\mu_s(p_1 p_2 \mid (Mm-1))}{\mu_s(p_1 \mid (Mm-1))\mu_s(p_2 \mid (Mm-1))}$ can be arbitrarily large ($\sim \zeta(s) m_0^s$ whenever $p_1 p_2 \mid (M m_0 - 1)$ with small $m_0$) or arbitrarily small ($O((a_1 a_2)^s / (p_1 p_2)^{1+\sigma})$ whenever $a_1, a_2$ are small and $a_{12} \asymp p_1 p_2$).

Thus neither independent-prime lower bounds nor Harris/FKG correlation inequalities carry over from $n$ to $n - k$ under $\mu_s$.

---

## 4. Theorem 4: Hurwitz Averaging Over $S(D)$ & the Sophie Germain Tail Barrier

### 4.1 Exact Polylogarithm Cancellation on $S(D)$
For any periodic set $S \subseteq \{1, \dots, q\}$ of density $\delta(S) = |S|/q$, expanding $\mathbf{1}_S(r) = \frac{1}{q} \sum_{a=0}^{q-1} \widehat{\mathbf{1}_S}(a) e(ar/q)$ gives
$$
\mu_s(S) \;=\; \frac{q^{-s}}{\zeta(s)} \sum_{r \in S} \zeta(s, r/q) \;=\; \delta(S) \;+\; \frac{1}{q \zeta(s)} \sum_{a = 1}^{q - 1} \widehat{\mathbf{1}_S}(a)\, \operatorname{Li}_s(e(a/q)),
$$
where $\operatorname{Li}_s(e^{2\pi i \theta}) / \zeta(s) = 1 - (2\pi |\theta|)^\sigma e^{\mp i\pi\sigma/2} + O(\sigma)$ as $|\theta| \to 0$. Consequently, across the entire low-frequency band $1 \le |a| \ll q / e^{1/\sigma}$, the polylogarithm multiplier stays $\approx 1$ (no decay!). On actual $S(D)$ (`verify_dirichlet.txt`, Section 3b), even when the principal mode $\delta(S(D))$ is comparable to or exceeds the tail, the non-principal harmonics cancel $86\%$–$99.995\%$ of $\delta(S(D))$ (e.g. at $D = 16, s = 2$: $\delta(S(16)) = 1.11 \times 10^{-4}$, tail $\mu_2([289, \infty)) = 2.11 \times 10^{-3}$, true $\mu_2(S(16)) = 5.63 \times 10^{-9}$, $99.995\%$ cancellation).

### 4.2 Exact Abel-Summation Upper Bound Below $(D+1)^2$
For any $D \ge 16$ and any base modulus $M \le (D+1)^2 / 2$, put $Y = (D+1)^2 / M$. Every $n = M m \in S(D) \cap [2M, (D+1)^2)$ satisfies $B_D(n - 1) = 1$ and $B_D(n - 2) = 2$, which below $(D+1)^2$ forces both $M m - 1$ and $(M m - 2)/2$ to be prime (Sophie Germain pair; $m = 1$, i.e. $n = M$, is a single explicit integer). By Selberg's two-dimensional upper-bound sieve, $\#\{2 \le m \le t : M m \in S^{(1,2)}(D)\} \ll (\log\log(3M))^2 t / (\log t)^2$ uniformly for $2 \le t \le Y$. Abel summation yields, uniformly for all $s = 1 + \sigma > 1$,
$$
\mu_s\bigl(m \ge 2,\; M m \in S(D) \cap [1, (D+1)^2)\bigr)
\;\ll\; \frac{(\log\log(3M))^2}{\zeta(1+\sigma)} \int_2^Y \frac{dt}{t^{1+\sigma}(\log t)^2}
\;\ll\; \sigma \, (\log\log(3M))^2,
$$
since $\int_2^\infty \frac{dt}{t(\log t)^2} = \frac{1}{\log 2} < \infty$. Therefore, proving $S(D) \cap [2M, (D+1)^2) \ne \emptyset$ via direct tail subtraction $\mu_s(S(D)) > \mu_s(m \ge Y) \asymp Y^{-\sigma}$ requires $Y^{-\sigma} \ll \sigma (\log\log(3M))^2$, i.e. $\sigma \gg \frac{\log\log Y}{\log Y}$ (and heuristically $\sigma > \kappa \approx 0.741$ once full $S(D)$ density $D^{-2\kappa}$ is accounted for) — pushing $\mu_s$ directly into the singular total-variation regime of Theorem 1.

---

## 5. Theorem 5: Random Multiplicative Products $n = M \cdot a \cdot b$

Consider sampling $n = M \cdot a \cdot b$ with $a \in (A, 2A]$, $b \in (B, 2B]$ independent ($M A B = X$), or the $t$-fold Dirichlet product $m = a_1 \cdots a_t$ ($a_i \sim \mu_s$, giving $\mu_s^{*t}(m) = \tau_t(m) m^{-s} / \zeta(s)^t$).

1. **Equidistribution is strictly worse than linear $n = M m$:**
   - For any modulus $q > 4X$, Theorem 1 applies unchanged: $d_{\mathrm{TV}}(M a b \bmod q, U_q) \ge 1 - 4X/q$. This obstructs uniform transfer of arbitrary residue events when $q$ is much larger than $X$. Cancellation for the particular CRT classes would require a separate estimate.
   - For $q < X$ and $\gcd(M R, q) = 1$, counting $M a b \equiv R \pmod q$ in $(A, 2A] \times (B, 2B]$ has error $\min(O(A), O(B), O(\sqrt{q}\tau(q)\log^2 q))$ (trivial fiber count vs. Weil/Kloosterman). The displayed estimate gives a useful single-class guarantee up to $q \ll \max(A, B, (X/M)^{2/3}) \le X/M$, strictly worse than linear $M m$'s $q \ll X/M$ whenever $A, B \ge 2$ (and $q \ll (X/M)^{2/3}$ at balanced $A = B = \sqrt{X/M}$).
2. **Marginal prime-clearing gain is negligible vs. deterministic primorials:**
   - At any prime $p \nmid M$ ($p \ll A, B$), $\Pr(p \mid M a b) = 2/p - 1/p^2$, so for $p \nmid k$ the shift hit probability drops only from $1/p$ to $\frac{p-1}{p^2} = \frac{1}{p}(1 - 1/p)$. Summing over $p > w$ changes the prime harmonic mass $\sum_{w < p \le D} \Pr(p \mid (n - k))$ by only $-O(1/w)$, leaving the survival exponent $\kappa = 0.7410\ldots$ unchanged.
   - More generally, any integer $n < (D+1)^2$ can be divisible by at most $\pi((2+o(1))\log D)$ primes (since $\prod_{p \le y} p = e^{(1+o(1))y}$). Deterministically placing $M_y = \operatorname{lcm}(1, \dots, y)$ into $n$ clears $100\%$ of the smallest, highest-mass primes per bit of $\log n$, strictly dominating random factorizations $M a b$ or $\tau_t$-tilted measures at the same height.

---

## 6. Numerical Verification Summary (`verify_dirichlet.py` $\to$ `verify_dirichlet.txt`, 1 CPU)

### 6.1 Prime Independence at $k = 0$ vs. Breakdown at $k = 1$ ($s = 2.0$)

| Family | $D$ | $k = 0$ true $=$ prod | $k = 1$ true $\mu_2$ | $k = 1$ ind. Hurwitz prod | Ratio true / ind. |
|---|---:|---:|---:|---:|---:|
| $M = 1, m \ge 3$ | 20 | 0.614234 | $2.504 \times 10^{-2}$ | $2.119 \times 10^{-1}$ | 0.1182 |
| $M = 1, m \ge 3$ | 100 | 0.609034 | $4.558 \times 10^{-3}$ | $2.048 \times 10^{-1}$ | 0.0223 |
| $M = 1, m \ge 3$ | 1000 | 0.608004 | $3.213 \times 10^{-4}$ | $2.033 \times 10^{-1}$ | **0.00158** |
| $M = 360, m \ge 1$ | 300 | 0.608226 | $8.296 \times 10^{-1}$ | $7.179 \times 10^{-1}$ | **1.1556** ($359 > 300$) |
| $M = 360, m \ge 1$ | 1000 | 0.608004 | $6.962 \times 10^{-2}$ | $2.351 \times 10^{-1}$ | **0.2962** ($359 \le 1000$) |

Selected exact 2-prime correlation ratios at $k = 1, M = 360$:
- $(7, 13)$ ($a_1 = 5, a_2 = 3, a_{12} = 68$): `0.2232` ($s = 1.5$), **`0.0766`** ($s = 2.0$, $13\times$ suppression).
- $(59, 61)$ ($a_1 = a_2 = a_{12} = 10$, since $360 \cdot 10 - 1 = 3599 = 59 \cdot 61$): `61.59` ($s = 1.5$), **`153.07`** ($s = 2.0$, $153\times$ spike).
- $(7, 257)$ ($a_{12} = 5$, since $360 \cdot 5 - 1 = 1799 = 7 \cdot 257$): `13.98` ($s = 1.5$), **`29.35`** ($s = 2.0$).

### 6.2 Total-Variation Collapse & Non-Principal Cancellation on Actual $S(D)$

- At $q = 27\,720$: $\sigma = 0.05$ gives $d_{\mathrm{TV}} = 0.3067$ ($\max |q p_r - 1| = 1\,346.5$); $\sigma = 0.50$ gives $d_{\mathrm{TV}} = 0.9479$ (Theorem 1 LB $0.8751$); $\sigma = 1.00$ gives $d_{\mathrm{TV}} = 0.9907$ (Theorem 1 LB $0.9880$).
- On actual $S(16)$ ($P_{16} = 720\,720$, $\delta(S(16)) = 1.110 \times 10^{-4}$, $L = 289$):
  - $s = 1.20$: $\mu_s(S(16)) = 1.536 \times 10^{-5}$ ($86.17\%$ cancelled), tail $\mu_s([289, \infty)) = 2.880 \times 10^{-1}$;
  - $s = 1.80$: $\mu_s(S(16)) = 4.062 \times 10^{-8}$ ($99.963\%$ cancelled), tail $7.147 \times 10^{-3}$;
  - $s = 2.00$: $\mu_s(S(16)) = 5.632 \times 10^{-9}$ (**$99.995\%$ cancelled**), tail $2.107 \times 10^{-3}$.

### 6.3 Random Product $n = M \cdot a \cdot b$ vs. Linear $M \cdot m$ vs. Primorial at Fixed Height $[10^{12}, 2 \cdot 10^{12}]$

Exact $S(400)$ failure counts across 400 samples per family, strictly inside $[10^{12}, 2 \cdot 10^{12}]$:

| Sampling family (same height $[10^{12}, 2 \cdot 10^{12}]$) | Mean $S(400)$ fails | Min fails | $k = 1$ pass | $k = 1, 2$ pass |
|---|---:|---:|---:|---:|
| Linear $M_{13} \cdot m$ ($y = 13$) | 7.00 | 2 | 49.5% | 25.5% |
| Random product $M_{13} \cdot a \cdot b$ (2 factors) | 6.53 | 1 | 50.5% | 22.8% |
| Random product $M_{13} \cdot a \cdot b \cdot c$ (3 factors) | 6.32 | 1 | 53.5% | 23.2% |
| Deterministic primorial $M_{19} \cdot m$ ($y = 19$) | 5.65 | 1 | 56.8% | 27.8% |
| Deterministic primorial $M_{23} \cdot m$ ($y = 23$) | **4.86** | 1 | 55.5% | **37.5%** |

Single-class equidistribution mod $q$ at $X = A B = 40\,000$ ($A = B = 200$):

| $q$ | $q / X$ | Linear max rel. err. | Product $a \cdot b$ max rel. err. | Product $a \cdot b$ $L^2$ rel. err. |
|---:|---:|---:|---:|---:|
| 101 | 0.0025 | 0.0024 | 0.0048 | 0.0006 |
| 503 | 0.0126 | 0.0066 | **0.2944** | 0.0861 |
| 2003 | 0.0501 | 0.0486 | **0.9038** | 0.2626 |
| 10007 | 0.2502 | 0.2495 | **3.5036** | 0.6691 |
| 30011 | 0.7503 | 0.5006 | **11.0048** | 1.2528 |
| 60013 | 1.5003 | 1.0000 | **23.0056** | 1.8515 |

---

## 7. Reproducibility

```bash
python3 research/second/dirichlet-localization/verify_dirichlet.py > research/second/dirichlet-localization/verify_dirichlet.txt
```
