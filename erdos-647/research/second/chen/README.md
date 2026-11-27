# Unconditional Chen, Multidimensional Weighted Sieve, and Full-Tail Lower Bounds on the Fourteen-Form Branch (Erdős–Selfridge #647)

**Scope and verdict.** Every solution $n > 3 \times 10^7$ to Erdős–Selfridge #647 ($\tau(n - k) \le k + 2$ for all $1 \le k < n$; official problem statement $H_2$) must lie on one of three 2-adic fourteen-form branches ($16 \mid n$, $n \equiv 56 \pmod{128}$, or $n \equiv 120 \pmod{128}$) where fourteen specific linear cofactors $F_k(t) = (R + M t - k)/D_k$ are simultaneously prime ([`research/prime-branches/obstruction.md`](../../prime-branches/obstruction.md)). Below we work on three concrete **protected subclasses** (fixed arithmetic progressions $n = R + M t$ inside the three 2-adic branches, not an exhaustive classification of all admissible residues) and prove **unconditional arithmetic lower bounds** combining **Chen's theorem in two linear forms**, a **product-sieve coupling with the multidimensional $\beta$-sieve**, **Richert's multidimensional weighted sieve**, and the **full far-shift tail estimate** for **the same integers $n$** — and we expose **precisely where Selberg's parity barrier (and the Maynard–Tao $M_{14} < 4$ obstruction) blocks an unconditional asymptotic lower bound or infinitude proof for the two-shift prefix** (simultaneously passing shifts $k = 1$ and $k = 2$). Note that multiple certified all-fourteen-prime integers (and Sophie Germain pairs) already exist computationally; the parity obstruction is to proving infinitude or an asymptotic lower bound, not to finding isolated examples.

**No conditional implication is labeled a solution, and no witness $n > 24$ is claimed.** Everything below is unconditional. Write $L := \log X$, $U := \log L$, $s_* = 2.1080461243\ldots$ for the minimizer of $(2^s - 1)/(s - 1)$, $\alpha := 2.9882062978\ldots$, $b_* := \frac{1}{2(s_* - 1)} = 0.451244753\ldots$, and $H_b := L^\alpha / U^b$.

### Summary of Unconditional Theorems (on protected subclasses $(M, R)$ of the three fourteen-form branches)

1. **Theorem 1 (Chen in Two Linear Forms + Full Far-Shift Tail, Explicit Constants):** For every fixed $b < b_*$ and all sufficiently large $X$, there are at least
   \[
   \bigl(C_{\mathrm{Chen}} - o(1)\bigr) \frac{\mathfrak{S}_2(M, R)}{M} \frac{X}{(\log X)^2}
   \qquad \Bigl(\mathfrak{S}_2(M, R) = \frac{364}{9} C_2 = 26.699878\ldots,\;\; C_{\mathrm{Chen}} = \mathbf{0.38484}\Bigr)
   \]
   integers $n = R + M t \in (X, 2X]$ such that **$n - 1$ is prime** (shift $1$ passes), **$(n - 2)/2 \in P_2(X^{0.094})$** (at most two prime factors, both $\ge X^{0.094}$, so $\tau(n - 2) \in \{4, 8\}$ — one prime factor away from the two-shift prefix), **and every shift $H_b < k < n$ passes**. *(At standard Halberstam–Richert parameters $(\frac{1}{10}, \frac{1}{3})$, $C_{\mathrm{Chen}} = 0.34476$.)*
2. **Theorem 2 (Simultaneous Chen $F_1 \in P_1, F_2 \in P_2$ + ALL 12 Remaining Compulsory Cofactors Bounded Almost-Prime + Full Far-Shift Tail on the Same $n$):** Using an exact product-sieve lower identity $AB \ge \Lambda_A^+ \Lambda_B^- - (\Lambda_A^+ - \Lambda_A^-)\Lambda_B^+$ coupling the $(m+1)$-dimensional pure $\beta$-sieve on $p \le X^{\delta_0}$ with Chen's linear sieve and ternary switching on $p > X^{\delta_0}$ (plus direct Richert logarithmic weighting on the $m$ extra forms), for every $m \in \{1, \dots, 12\}$ and any $m$-subset $\mathcal{E} \subseteq K_{14} \setminus \{1, 2\}$, there are $\gg_{M, m} \frac{\mathfrak{S}_{m+2}(M, R)}{M} \frac{X}{(\log X)^{m+2}}$ integers $n = R + M t \in (X, 2X]$ simultaneously satisfying:
   - $F_1(t) = n - 1$ **prime**, $F_2(t) = (n - 2)/2 \in \mathbf{P_2}$,
   - **all $m$ extra compulsory cofactors** bounded almost-prime — specifically, for $m = 1$ (e.g. $F_3 = (n - 3)/3$): **$\Omega(F_3) \le 85$** (or pure roughness $P^-(F_3) > X^{0.002994} \Rightarrow P_{334}$); for $m = 2$: **$\Omega(F_3 F_4) \le 182$**; and for **$m = 12$ (all fourteen compulsory cofactors simultaneously!)**: **$\sum_{k \in K_{14} \setminus \{1, 2\}} \Omega(F_k) \le \mathbf{1379}$** (or pure roughness $P^-(F_k) > X^{0.000541} \Rightarrow$ every single $F_k \in P_{1850}$),
   - **and every far shift $H_b < k < n$ passes for these same $n$** (using Fan–Pollack matching the exact $(\log X)^{-(m+2)}$ scale).
3. **Theorem 3 (Multidimensional Pure $\beta$-Sieve + Richert Weights + Full Far-Shift Tail — Tight Joint Almost-Prime Bounds):** Dropping the $P_2$ requirement on $F_2$ to optimize joint $\Omega$ across all compulsory cofactors gives $\gg \frac{\mathfrak{S}_{14}(M, R)}{M} \frac{X}{(\log X)^{14}}$ integers $n = R + M t \in (X, 2X]$ on each protected fourteen-form subclass passing **every far shift $H_b < k < n$** and simultaneously satisfying:
   - With **$n - 1$ prime** ($\theta = 1/2 - \varepsilon$): **$\Omega(F_2 F_3) \le 7$** ($g = 2$ extra forms, $\gg X/(\log X)^3$), **$\Omega(F_2 F_3 F_4) \le 13$** ($g = 3$), and across **all 13 remaining compulsory cofactors**: **$\Omega(F_2 \cdots F_{14}) \le \mathbf{81}$** (mean $6.23$ prime factors per cofactor, every prime factor $> X^{1/181.8}$).
   - Over integers $n = R + M t$ ($\theta = 1 - \varepsilon$): **$\Omega(F_1 F_2) \le 5$** ($g = 2$), **$\Omega(F_1 F_2 F_3) \le 9$** ($g = 3$), and across **all 14 compulsory cofactors**: **$\Omega(F_1 \cdots F_{14}) \le \mathbf{66}$** (mean $4.71$ prime factors per cofactor, every prime factor $> X^{1/80.9}$).
4. **Theorem 4 (Exact Exposure of the Parity Barrier Blocking an Asymptotic Lower Bound for the Two-Shift Prefix, and $M_{14} < 4$):**
   - Passing the **two-shift prefix** (shifts $1$ and $2$ simultaneously) on any progression with $4 \mid n$ is equivalent to Sophie Germain primes in AP ($p = n - 1$ prime, $q = (n - 2)/2$ prime); the parity barrier blocks proving an asymptotic lower bound or infinitude (not finding any single pair).
   - Attempting to prove a positive asymptotic lower bound for $F_2 \in P_1$ via Chen switching $S(\mathcal{A}, X^{\alpha_0}) - S_2$ produces the **exact identity** $\frac{f_1(1/\alpha_0)}{\alpha_0 e^\gamma} - 2\log\frac{1-\alpha_0}{\alpha_0} \equiv \mathbf{0}$ for all $\alpha_0 \in [\frac{1}{4}, \frac{1}{2}]$ even assuming **full Elliott–Halberstam ($\theta = 1$)** (and strictly negative once $S_3$ is included for $\alpha_0 < \frac{1}{3}$; at unconditional $\theta = \frac{1}{2}$, strictly negative everywhere), reflecting Selberg's parity weight $\nu_{\mathrm{even}}(a) = 1 + \lambda(a)$.
   - A self-contained 6-line Cauchy–Schwarz proof shows Maynard–Tao's variational constant satisfies **$M_{14} \le 3.612704 < 4$**, proving that even the multidimensional Selberg sieve under Bombieri–Vinogradov ($\theta = \frac{1}{2}$, requiring $M_k > 4$) cannot establish infinitude or an asymptotic lower bound for **two** of the fourteen compulsory cofactors being simultaneously prime (even though multiple individual fourteen-prime integers are certified).

All constants, branch coprimalities, singular series, $\beta$-sieve adjoint polynomials $q_\kappa$, ODE tables, weighted integrals, and parity/Maynard bounds are independently verified in [`verify_chen.py`](verify_chen.py) (pure Python 3 stdlib, ~2s).

---

## 1. Protected Branch Subclasses, Co-Primality in Fixed AP, and Exact Singular Series

By [`research/prime-branches/obstruction.md`](../../prime-branches/obstruction.md), every #647 solution $n > 3 \times 10^7$ satisfies $360{,}360 \mid n$ and forces prime cofactors $F_k(t) = (n - k)/D_k$ on $K_{13} := \{1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 18, 20, 24\}$ plus $k_{14} \in \{16, 56, 120\}$. Each of the three 2-adic branches admits a concrete **protected subclass** (a fixed arithmetic progression $n = R + M t$ — not an exhaustive classification of all admissible residues modulo $M$ — on which $M$ is supported precisely on $\{2, 3, 5, 7, 11, 13\}$ and $D_k = (R + M t - k)_{\le 13}$ is constant in $t$):

| Branch | Modulus $M$ | Residue $R$ | Shift set $K_{14}$ and denominators $D_k$ |
|---|---:|---:|---|
| **Branch-120** | $864{,}864{,}000 = 2^8 3^3 5^3 \cdot 1001$ | $658{,}377{,}720$ | $K_{13} \cup \{120\}$; $D_k = k$ except $D_8 = 16, D_{20} = 100, D_{24} = 96, D_{120} = 9600$ |
| **Branch-16** | $21{,}621{,}600 = 2^5 3^3 5^2 \cdot 1001$ | $0$ | $K_{13} \cup \{16\}$; $D_k = k$ for all $k \in K_{14}$ |
| **Branch-56** | $1{,}210{,}809{,}600 = 2^8 3^3 5^2 7^2 \cdot 143$ | $113{,}513{,}400$ | $K_{13} \cup \{56\}$; $D_k = k$ except $D_8 = 16, D_{24} = 96, D_{56} = 896$ |

*(Branch-120 is $n \equiv -8 \pmod{256}, 0 \pmod{27}, -30 \pmod{125}, 0 \pmod{1001}$; Branch-56 is $n \equiv 184 \pmod{256}, 0 \pmod{27 \cdot 25 \cdot 49 \cdot 143}$.)*

**Lemma 1 (Co-Primality, Admissibility, and Exact Singular Series).** *On each of the three branches $(M, R)$ above, write $F_k(t) := (R + M t - k)/D_k = a_k t + b_k$ with $a_k = M/D_k$ and $b_k = (R - k)/D_k$. Then:*
1. *(Integrality & AP co-primality)* *For every $k \in K_{14}$, $D_k \mid M$, $D_k \mid (R - k)$, $p \nmid b_k$ for all $p \mid M$, and **$\gcd(a_k, b_k) = 1$**. In particular, for Chen's pair $F_1(t) = M t + (R - 1) = n - 1$ and $F_2(t) = \frac{M}{2} t + \frac{R - 2}{2} = \frac{n - 2}{2}$:*
   \[
   4 \mid M,\qquad 4 \mid R,\qquad \gcd(R - 1, M) = 1,\qquad \gcd\!\left(\frac{R - 2}{2},\, \frac{M}{2}\right) = 1,\qquad \varphi(M/2) = \frac{1}{2}\varphi(M).
   \]
2. *(Pairwise co-primality & admissibility)* *For every $p \mid M$, $p \nmid F_k(t)$ identically ($\nu(p) = 0$). For every $p \nmid M$ ($p \ge 17$), $M$ and $D_k$ are invertible modulo $p$, so $F_k(t) \equiv 0 \pmod p \iff n \equiv k \pmod p$; hence $\nu_{14}(p) := \#(K_{14} \bmod p) \le 14 < 17 \le p$, and any common prime divisor of $F_i(t), F_j(t)$ ($i \ne j$) divides $|i - j| \le 119$.*
3. *(Exact singular series)* *For any $d$-subset $\mathcal{H} \subseteq K_{14}$, define $\mathfrak{S}_{\mathcal{H}}(M, R) := \prod_{p \mid M}(1 - 1/p)^{-d} \prod_{p \nmid M} (1 - \nu_{\mathcal{H}}(p)/p)(1 - 1/p)^{-d} > 0$. For Chen's pair $\mathcal{H} = \{1, 2\}$, writing $C_2 := \prod_{p > 2}\frac{p(p - 2)}{(p - 1)^2} = 0.6601618158\ldots$,*
   \[
   \mathfrak{S}_2(M, R) = 4 C_2 \prod_{\substack{p \mid M \\ p > 2}} \frac{p}{p - 2} = 4 C_2 \cdot \frac{3}{1}\cdot \frac{5}{3}\cdot \frac{7}{5}\cdot \frac{11}{9}\cdot \frac{13}{11} = \frac{364}{9}\, C_2 = \mathbf{26.69987789\ldots}
   \]
   *identically on all three branches, while for all 14 forms:*
   - *Branch-120:* $\mathfrak{S}_{14} = 3.06550 \times 10^9$, $\mathfrak{S}_{14}/M = 3.54448$;
   - *Branch-16:* $\mathfrak{S}_{14} = 1.78598 \times 10^9$, $\mathfrak{S}_{14}/M = 82.60181$ ($\mathfrak{S}_{14}^{(120)}/\mathfrak{S}_{14}^{(16)} = 22528/13125$);
   - *Branch-56:* $\mathfrak{S}_{14} = 2.84711 \times 10^9$, $\mathfrak{S}_{14}/M = 2.35141$ ($\mathfrak{S}_{14}^{(120)}/\mathfrak{S}_{14}^{(56)} = 2288/2125$).

*Proof.* Every divisibility, $\gcd(a_k, b_k) = 1$, and unit check modulo $p \in \{2, 3, 5, 7, 11, 13\}$ is verified directly in [`verify_chen.py`](verify_chen.py) §1. Since $4 \mid M$, $\varphi(M/2) = \frac{1}{2}\varphi(M)$ identically. For $\mathfrak{S}_2(M, R)$, at $p = 2$ we have $\nu_2(2) = 0$ giving $(1 - 1/2)^{-2} = 4$, while for $p > 2$ we have $\nu_2(p) = 2$ for $p \nmid M$ and $0$ for $p \mid M$, multiplying $4 C_2$ by $\prod_{p \mid M,\, p > 2}(1 - 2/p)^{-1} = \frac{91}{9}$. The exact finite ratios for $\mathfrak{S}_{14}$ match [`research/prime-branches/obstruction.md`](../../prime-branches/obstruction.md) since $\nu_{14}(p) = 14$ for all $p > 120$. $\square$

*(Remark on factor of $2$ in Sophie Germain vs. twin primes: For $M = 4, R = 0$, $\mathfrak{S}_2(4, 0)/4 = C_2$ (not $2 C_2$), matching the exact Hardy–Littlewood density of safe primes $p = 2q + 1 \le X$ since $q \le X/2$ gives $2 C_2 (X/2)/(\log X)^2 = C_2 X/(\log X)^2$.)*

---

## 2. Theorem 1: Chen's Theorem in Two Linear Forms + Full Far-Shift Tail on the Fourteen-Form Branch

Let $F_1(s), f_1(s)$ denote the classical linear-sieve functions (Jurkat–Richert 1965; Halberstam–Richert *Sieve Methods*, Ch. 8; Friedlander–Iwaniec *Opera de Cribro*, Theorem 11.12):
\[
s F_1(s) = 2 e^\gamma \;\; (0 < s \le 3), \qquad s f_1(s) = 0 \;\; (0 < s \le 2), \qquad
(s F_1(s))' = f_1(s - 1), \qquad (s f_1(s))' = F_1(s - 1).
\]

**Theorem 1 (Unconditional Chen + Full Far-Shift Tail).** *Fix any of the three fourteen-form branches $(M, R)$ of Lemma 1 and any fixed $b < b_* = \frac{1}{2(s_* - 1)} = 0.45124475\ldots$. For all sufficiently large $X$, let $\mathcal{C}_2^{\mathrm{tail}}(X)$ be the set of integers $n = R + M t \in (X, 2X]$ satisfying:*
1. *$F_1(t) = n - 1$ is **prime** (so shift $k = 1$ passes: $\tau(n - 1) = 2 \le 3$);*
2. *$F_2(t) = (n - 2)/2 \in P_2(X^{\alpha_0})$ (squarefree with at most two prime factors, each $\ge X^{\alpha_0}$, so $\tau(n - 2) \in \{4, 8\}$);*
3. *$\tau(n - k) \le k + 2$ for **every** far shift $H_b < k < n$ (where $H_b = L^\alpha / U^b$).*

*Then for any $0 < \alpha_0 < \beta_0 \le \frac{1}{3}$ with $\alpha_0 + 3\beta_0 \ge 1$,*
\[
\bigl|\mathcal{C}_2^{\mathrm{tail}}(X)\bigr| \;\ge\; \bigl(C_{\mathrm{Chen}}(\alpha_0, \beta_0; \tfrac{1}{2}) - o(1)\bigr)\frac{\mathfrak{S}_2(M, R)}{M}\frac{X}{(\log X)^2},
\]
*where, setting $\theta = \frac{1}{2}$,*
\[
C_{\mathrm{Chen}}(\alpha_0, \beta_0; \theta)
:= \frac{f_1(\theta/\alpha_0)}{\alpha_0 e^\gamma}
 - \frac{1}{2}\int_{\alpha_0}^{\beta_0} \frac{F_1((\theta - u)/\alpha_0)}{\alpha_0 e^\gamma}\frac{du}{u}
 - \frac{1}{\theta}\int_{\alpha_0}^{\beta_0} \frac{\log\!\bigl((1 - u - \beta_0)/\beta_0\bigr)}{u(1 - u)}\, du
 - \frac{2}{\theta}\int_{\beta_0}^{1/3} \frac{\log\!\bigl((1 - 2u)/u\bigr)}{u(1 - u)}\, du.
\]
*In particular, at standard Halberstam–Richert parameters $(\alpha_0, \beta_0) = (\frac{1}{10}, \frac{1}{3})$, $C_{\mathrm{Chen}} = \mathbf{0.34476} > 0$ (matching $2 \times 0.34476 = 0.6895 > 0.67$ in Halberstam–Richert Theorem 11.1); at $(\alpha_0, \beta_0) = (0.094, 0.314)$, **$C_{\mathrm{Chen}} = 0.38484 > 0$**.*

### Proof

Set $z_2 := X^{\alpha_0}$, $y_2 := X^{\beta_0}$, $P(z) := \prod_{p < z,\, p \nmid M} p$, and
\[
\mathcal{A} := \bigl\{F_2(t) = (p - 1)/2 : n = R + M t \in (X, 2X],\; p = F_1(t) \text{ prime}\bigr\}.
\]
The number of elements $a \in \mathcal{A}$ divisible by $p^2$ for some $p \ge z_2$ is $O(X/z_2) = O(X^{1 - \alpha_0}) = o(X/L^2)$. For every squarefree $a \in \mathcal{A}$ with $(a, P(z_2)) = 1$ (note $a < X$):
- Since $\alpha_0 + 3\beta_0 \ge 1$, no $a < X$ with $\Omega(a) \ge 4$ can have fewer than two prime factors in $[z_2, y_2)$ (otherwise $a \ge z_2 y_2^3 \ge X$, impossible).
- For $\Omega(a) = 3$, write $a = q_1 q_2 q_3$ ($z_2 \le q_1 < q_2 < q_3$). Either $q_2 < y_2$ (at least two prime factors in $[z_2, y_2)$), or $q_1 < y_2 \le q_2 < q_3$ (counted in $S_3$), or $y_2 \le q_1 < q_2 < q_3$ (counted in $S_3'$, empty if $\beta_0 = 1/3$).

Consequently, Chen's combinatorial inequality (Halberstam–Richert Lemma 11.1; Friedlander–Iwaniec §25.1; Montgomery–Vaughan Vol. 2 §21.4) gives
\[
\#\bigl\{a \in \mathcal{A} : a \in P_2(z_2)\bigr\}
\;\ge\; S(\mathcal{A}, z_2) - \frac{1}{2}\sum_{z_2 \le q < y_2} S(\mathcal{A}_q, z_2) - \frac{1}{2} S_3 - S_3' - O(X^{1 - \alpha_0}).
\tag{1}
\]

**Terms 1 and 2 (Linear sieve + Bombieri–Vinogradov).**
By Lemma 1(1), $p = F_1(t) \equiv R - 1 \pmod M$ runs over a single reduced class modulo $M$, so $|\mathcal{A}| = P_X + O_A(X/L^A)$ with $P_X := (\operatorname{Li}(2X) - \operatorname{Li}(X))/\varphi(M) \sim X/(\varphi(M) L)$. For any squarefree $d$ coprime to $M$, $d \mid F_2(t) \iff p \equiv 1 \pmod d$, which by CRT specifies a single reduced residue class modulo $M d$, with local density $g(d) = 1/\varphi(d)$ (satisfying the linear-sieve dimension bound $\Omega_2(1, L)$ by Mertens' theorem) and remainder bounded by $E_\pi(X; M d) := \max_{(a, Md)=1} |\pi(2X; Md, a) - \pi(X; Md, a) - P_X/\varphi(d)|$. The sifting product is
\[
V(z_2) := \prod_{\substack{p < z_2 \\ p \nmid M}}\!\left(1 - \frac{1}{p - 1}\right)
= (1 + o(1))\,\varphi(M)\,\frac{\mathfrak{S}_2(M, R)}{M}\,\frac{e^{-\gamma}}{\alpha_0 \log X},
\]
so $P_X V(z_2) = (1 + o(1)) \frac{1}{\alpha_0 e^\gamma} \cdot \frac{\mathfrak{S}_2(M, R)}{M}\frac{X}{L^2}$. Taking level $D_2 := X^{1/2}/L^B$ ($B = B(A)$ sufficiently large) in the Bombieri–Vinogradov theorem (Iwaniec–Kowalski Theorem 17.1; Koukoulopoulos Theorem 18.9) makes the summed linear-sieve remainder $O_A(X/L^A) = o(X/L^2)$.
- The linear sieve lower bound (Friedlander–Iwaniec Theorem 11.12; Halberstam–Richert Theorem 8.3) with $s_2 = \frac{1/2}{\alpha_0} - o(1)$ gives
  \[
  S(\mathcal{A}, z_2) \;\ge\; \bigl(1 - o(1)\bigr)\frac{f_1(\frac{1}{2\alpha_0})}{\alpha_0 e^\gamma}\,\frac{\mathfrak{S}_2(M, R)}{M}\frac{X}{L^2}.
  \]
- For each prime $q \in [z_2, y_2)$ ($q = X^u$), $\mathcal{A}_q$ imposes $p \equiv 1 \pmod q$ with remaining level $D_2/q = X^{1/2 - u}/L^B$. Since $q \ge z_2$ is coprime to $d \mid P(z_2)$, the product $q d \le D_2$ is injective (at most one prime factor $\ge z_2$), so Bombieri–Vinogradov directly bounds the summed remainder over all $q \in [z_2, y_2)$ and $d \mid P(z_2)$, $d \le D_2/q$. Summing $\frac{1}{q - 1} F_1((\frac{1}{2} - u)/\alpha_0)$ by PNT and partial summation yields the second term in $C_{\mathrm{Chen}}$.

**Term 3 (Chen switching + ternary Bombieri–Vinogradov in fixed AP).**
Consider the ternary set $\mathcal{M}$ of products $m = q_1 q_2 q_3 \in (\frac{X}{2} - 1, X - 1]$ with $z_2 \le q_1 < y_2 \le q_2 \le (X/(2 q_1))^{1/2} < q_3$ and $m \equiv \frac{R - 2}{2} \pmod{M/2}$ (and analogously $\mathcal{M}'$ with $y_2 \le q_1 < q_2 < q_3$). By Lemma 1(1), $\gcd((R - 2)/2, M/2) = 1$, and every $q_1, q_2 \ge z_2 > M$ is coprime to $M/2$, so $q_3$ runs over a single reduced class modulo $M/2$ in $(\frac{X}{2 q_1 q_2}, \frac{X}{q_1 q_2}]$. By PNT in fixed AP and Lemma 1(1)'s identity $\varphi(M/2) = \frac{1}{2}\varphi(M)$, the factor $\frac{1}{2}$ in the interval length $X/2$ cancels $\frac{1}{2}$ in $\varphi(M/2)$ identically:
\[
|\mathcal{M}| = (1 + o(1))\frac{X/2}{\varphi(M/2) L} \mathcal{I}_1
= (1 + o(1))\frac{X}{\varphi(M) L} \mathcal{I}_1,
\qquad
\mathcal{I}_1 := \int_{\alpha_0}^{\beta_0} \frac{\log((1 - u - \beta_0)/\beta_0)}{u(1 - u)}\, du,
\]
and similarly $|\mathcal{M}'| = (1 + o(1))\frac{X}{\varphi(M) L}\mathcal{I}_2$ with $\mathcal{I}_2 := \int_{\beta_0}^{1/3}\frac{\log((1 - 2u)/u)}{u(1 - u)}\, du$.
Now upper-sift $F_1(t) = 2m + 1$ ($m \in \mathcal{M}$) by primes $p \le z_1 := D_1^{1/2}$ ($p \nmid M$), where $D_1 := X^{1/2}/L^B$. Every $m \in \mathcal{M}$ is coprime to $d \mid P(z_1)$, and $d \mid (2m + 1) \iff m \equiv -2^{-1} \pmod d$ (a single reduced class modulo $d$). Writing $m = k \cdot q_3$ with $k = q_1 q_2 \in [X^{\alpha_0 + \beta_0}, X^{(1 + \beta_0)/2}]$ ($q_3 \ge X^{(1 - \beta_0)/2} \ge X^{1/3}$), the Bombieri–Vinogradov theorem for bilinear/prime-times-arbitrary sequences in fixed AP (Halberstam–Richert Theorem 3.12 & Lemma 11.4; Friedlander–Iwaniec Theorem 25.2; Montgomery–Vaughan Vol. 2 Theorem 21.14) controls the summed remainder over $d \le D_1$ to $O_A(X/L^A)$. The 1-dimensional upper sieve at $s = 2$ ($F_1(2) = e^\gamma$, $\log z_1 = \frac{1}{4}\log X - O(\log L)$) gives
\[
S_3 \;\le\; \bigl(e^\gamma + o(1)\bigr) |\mathcal{M}| \cdot \varphi(M)\frac{\mathfrak{S}_2(M, R)}{M}\frac{e^{-\gamma}}{\frac{1}{4}\log X}
= \bigl(4\mathcal{I}_1 + o(1)\bigr)\frac{\mathfrak{S}_2(M, R)}{M}\frac{X}{L^2},
\]
and likewise $S_3' \le (4\mathcal{I}_2 + o(1))\frac{\mathfrak{S}_2(M, R)}{M}\frac{X}{L^2}$. Substituting into (1) proves the lower bound on $\mathcal{C}_2(X) := \{n \in (X, 2X] : F_1 \text{ prime}, F_2 \in P_2(z_2)\}$.

**Simultaneous full far-shift tail $H_b < k < n$.**
Every $n \in \mathcal{C}_2(X)$ satisfies $n \not\equiv 1, 2 \pmod p$ for all primes $p < z_2 = X^{\alpha_0}$ with $p \nmid M$. Fix any $H_b < k \le X/2$ (for $k > X/2$, $\tau(n - k) \le 2\sqrt{2X} < k + 2$ automatically for large $X$). Put $m := n - k$; dropping $n \equiv R \pmod M$, $m$ avoids the two shifted residues $1 - k, 2 - k \bmod p$ for every $p < z_2, p \nmid M$. Let $P_0$ be the product of those primes $p < z_2, p \nmid M$ dividing $(k - 1)(k - 2)$ (for which one shifted root is $0 \bmod p$, so $p \nmid m$); write $D_0 := \sum_{p \mid P_0} 1/p = O(\log U)$ and $A := \sum_{p < z_2,\, p \nmid M} 2/p = 2\log L + O_{M, \alpha_0}(1)$. Applying the exact Pollack–Fan multiplicative-function sieve of [`research/second/middle/middle.md`](../middle/middle.md) Eq. (1) (Fan, Theorem 1.1, [arXiv:2508.06005](https://arxiv.org/pdf/2508.06005#page=3); Pollack, Theorem 1.1) to $f(m) = \rho^{\omega(m)} (\tau(m)/2^{\omega(m)})^v \mathbf{1}_{(m, P_0) = 1}$ ($\rho = 2^{s_*}$, fixed $v > s_*$) yields
\[
\#\bigl\{n \in \mathcal{C}_2(X) : \tau(n - k) > k + 2\bigr\}
\;\ll_{M, \alpha_0, s_*, v}\; \frac{X}{L} e^{-A} \frac{L^{\rho - 1} k^{-s_*}}{\sqrt{U}}
\;\asymp\; \frac{X}{L^2} \cdot \frac{L^{\rho - 1} k^{-s_*}}{\sqrt{U}}.
\]
Summing over $H_b < k \le X/2$ (using $\rho - 1 = \alpha(s_* - 1)$) gives total tail-failure count $\ll \frac{X}{L^2} U^{b(s_* - 1) - 1/2} = o(X/L^2) = o(|\mathcal{C}_2(X)|)$ for every $b < b_* = \frac{1}{2(s_* - 1)}$. *(Using Pollack Theorem 1.1 alone as in [`research/dialectic/tail.md`](../../dialectic/tail.md) §2 yields the same $o(X/L^2)$ saving for $k > L^{\alpha + \varepsilon}$.)* $\square$

---

## 3. Theorem 2: Simultaneous Chen ($F_1 \in P_1, F_2 \in P_2$) + All 12 Remaining Compulsory Cofactors Bounded Almost-Prime + Full Far-Shift Tail

We now show that **all** remaining compulsory cofactors $F_3, \dots, F_{14}$ on the fourteen-form branch can be forced **simultaneously** to be bounded almost-primes alongside $F_1$ prime, $F_2 \in P_2$, and all far shifts $k > H_b$ passing — with the exact singular-series order of magnitude $X/(\log X)^{14}$.

### 3.1 Exact Product-Sieve Lower Identity and Pure $\beta$-Sieve Limits

**Lemma 2 (Product-Sieve Lower Identity).** *Let $A, B \in \{0, 1\}$, and let $\Lambda_A^\pm, \Lambda_B^\pm \in \mathbb{R}$ satisfy $\Lambda_A^- \le A \le \Lambda_A^+$ and $\Lambda_B^- \le B \le \Lambda_B^+$. Then*
\[
A B \;\ge\; \Lambda_A^+ \Lambda_B^- \;-\; \bigl(\Lambda_A^+ - \Lambda_A^-\bigr)\Lambda_B^+.
\tag{2}
\]

*Proof.* Set $u_A := \Lambda_A^+ - A \ge 0$, $l_A := A - \Lambda_A^- \ge 0$, $u_B := \Lambda_B^+ - B \ge 0$, $l_B := B - \Lambda_B^- \ge 0$. Direct expansion gives
\[
\Lambda_A^+ \Lambda_B^- - (\Lambda_A^+ - \Lambda_A^-)\Lambda_B^+
= A B - (A + u_A) l_B - l_A B - (u_A + l_A) u_B \;\le\; A B. \qquad \square
\]

For dimension $\kappa \ge 1$, recall the **pure $\beta$-sieve** (Iwaniec 1980, *Acta Arith.* 36; Friedlander–Iwaniec *Opera de Cribro*, Theorem 11.12 & §11.4), whose functions $F_\kappa(s), f_\kappa(s)$ satisfy $s^\kappa F_\kappa(s) = A_\kappa$ on $(0, \beta_\kappa + 1]$, $s^\kappa f_\kappa(s) = 0$ on $(0, \beta_\kappa]$, $(s^\kappa F_\kappa)' = \kappa s^{\kappa - 1} f_\kappa(s - 1)$ for $s > \beta_\kappa + 1$, $(s^\kappa f_\kappa)' = \kappa s^{\kappa - 1} F_\kappa(s - 1)$ for $s > \beta_\kappa$, and $F_\kappa(s), f_\kappa(s) \to 1$ as $s \to \infty$. Differentiating the adjoint invariant $I(s) := s Q(s) q_\kappa(s) - \kappa \int_{s - 1}^s Q(t) q_\kappa(t + 1)\, dt$ ($Q = F_\kappa - f_\kappa$) yields the exact degree-$(2\kappa - 1)$ monic adjoint polynomial $q_\kappa(s)$ solving $s q_\kappa'(s) = (\kappa - 1) q_\kappa(s) + \kappa q_\kappa(s + 1)$, and $I(\beta_\kappa) = A_\kappa (\beta_\kappa - 1)^{1 - \kappa} q_\kappa(\beta_\kappa - 1) = 0$ gives **$\beta_\kappa = 1 + \rho_\kappa$**, where $\rho_\kappa$ is the largest real zero of $q_\kappa(s)$ ($\beta_1 = 2$, $\beta_2 = 4.83399$, $\beta_3 = 7.91908$, $\beta_4 = 11.11368$, $\beta_{13} = 41.38608$, $\beta_{14} = 44.82100$; verified in [`verify_chen.py`](verify_chen.py)).

### 3.2 Combined Theorem and Proof

**Theorem 2 (Simultaneous Chen + $m$ Extra Compulsory Forms + Full Far-Shift Tail).** *Fix any fourteen-form branch $(M, R)$, any $m \in \{1, \dots, 12\}$, any $m$-subset $\mathcal{E} = \{k_1, \dots, k_m\} \subseteq K_{14} \setminus \{1, 2\}$, and any fixed $b < b_*$. Write $\mathcal{H} := \{1, 2\} \cup \mathcal{E}$. Then for all sufficiently large $X$, there are $\gg_{M, m} \frac{\mathfrak{S}_{\mathcal{H}}(M, R)}{M} \frac{X}{(\log X)^{m + 2}}$ distinct integers $n = R + M t \in (X, 2X]$ simultaneously satisfying:*
1. *$F_1(t) = n - 1$ is **prime** (shift $1$ passes);*
2. *$F_2(t) = (n - 2)/2 \in P_2(X^{\alpha_0})$ ($\tau(n - 2) \in \{4, 8\}$);*
3. *Every shift $H_b < k < n$ passes;*
4. *For the $m$ extra compulsory cofactors $F_{k_1}(t), \dots, F_{k_m}(t)$:*
   - *(Part A — Pure roughness)* *Every prime factor of every $F_{k_j}(t)$ exceeds $X^{\delta_0}$, hence $F_{k_j}(t) \in P_{r_m}$ individually for all $1 \le j \le m$;*
   - *(Part B — Richert-weighted joint bound)* *All $F_{k_j}(t)$ are squarefree, $X^{\delta_0'}$-rough, and satisfy the much tighter joint bound $\sum_{j=1}^m \Omega(F_{k_j}(t)) \le R_m$:*

| Extra forms $m$ | Dim. $\kappa = m + 1$ | Part A: $P^-(F_{k_j}) > X^{\delta_0}$ ($\Rightarrow$ each $F_{k_j} \in P_{r_m}$) | Part B: Joint $\sum_{j=1}^m \Omega(F_{k_j}) \le R_m$ | Parameters $(\eta, \alpha_0, \beta_0, u_0, \gamma_1)$ for Part B |
|---:|---:|---|---|---|
| $1$ (e.g. $F_3$) | $2$ | $\delta_0 = 0.002994 \Rightarrow F_3 \in \mathbf{P_{334}}$ | $\Omega(F_3) \le \mathbf{85}$ | $(0.006, 0.096, 0.312, 9.3, 0.05)$ |
| $2$ (e.g. $F_3, F_4$) | $3$ | $\delta_0 = 0.002119 \Rightarrow$ each $\in \mathbf{P_{472}}$ | $\Omega(F_3 F_4) \le \mathbf{182}$ | $(0.006, 0.096, 0.312, 12.9, 0.05)$ |
| $3$ (e.g. $F_3, F_4, F_5$) | $4$ | $\delta_0 = 0.001645 \Rightarrow$ each $\in \mathbf{P_{608}}$ | $\Omega(F_3 F_4 F_5) \le \mathbf{288}$ | $(0.006, 0.096, 0.312, 16.6, 0.05)$ |
| **$12$ (ALL 14 forms!)** | **$13$** | $\delta_0 = 0.000541 \Rightarrow$ **every $F_k \in \mathbf{P_{1850}}$** | **$\sum_{k \in K_{14}\setminus\{1,2\}} \Omega(F_k) \le \mathbf{1379}$** | $(0.004, 0.100, 0.312, 48.4, 0.06)$ |

### Proof

Choose $\eta \in (0, 0.026)$, $\theta := \frac{1}{2} - \eta$, $u_0 > \beta_\kappa$ ($\kappa := m + 1$), $\delta_0 := \eta/u_0$, $D_0 := X^\eta$, $z_0 := X^{\delta_0}$, $D_2 = D_1 := X^{\theta}/L^B$, $z_2 := X^{\alpha_0}$, $y_2 := X^{\beta_0}$, $P_0 := \prod_{p \le z_0,\, p \nmid M} p$, and $P(z_0, z_2) := \prod_{z_0 < p < z_2} p$.

**Step 1 (Product-sieve Chen lower bound for Part A).**
Let $\mathcal{A}^* := \{F_2(t) : n = R + M t \in (X, 2X],\; F_1(t) \text{ prime},\; (\prod_{j=1}^m F_{k_j}(t), P_0) = 1\}$. Apply Chen's inequality (1) to $\mathcal{A}^*$:
- **Term 1:** On primes $p = F_1(t) \equiv R - 1 \pmod M$, the condition $n \in \mathcal{A}^*$ and $(F_2(t), P(z_2)) = 1$ equals $A \cdot B$, where $A := \mathbf{1}_{(F_2 \prod_{j=1}^m F_{k_j},\, P_0) = 1}$ and $B := \mathbf{1}_{(F_2,\, P(z_0, z_2)) = 1}$. Let $\Lambda_A^\pm = \sum_{d_0 \mid P_0,\, d_0 \le D_0} \lambda_{d_0}^\pm \mathbf{1}_{d_0 \mid F_2 \prod F_{k_j}}$ be the $\kappa$-dimensional pure $\beta$-sieve weights of level $D_0 = X^\eta$ (satisfying the one-sided dimension bound $\Omega_2(\kappa, L)$ since $\nu_{\mathcal{H}}(p) - 1 \le \kappa$ for $p \nmid M$), and let $\Lambda_B^\pm = \sum_{d_2 \mid P(z_0, z_2),\, d_2 \le D_2} \mu_{d_2}^\pm \mathbf{1}_{d_2 \mid F_2}$ be the 1-dimensional linear-sieve weights on $P(z_0, z_2)$ of level $D_2 = X^\theta/L^B$ (setting $g_1(p) = 0$ on $p \le z_0$ only strengthens $\Omega_2(1, L)$!). Since $\gcd(d_0, d_2) = 1$ always, $d_0 d_2 \le D_0 D_2 = X^{1/2}/L^B$. Each $d_0$ specifies $\rho(d_0) := \prod_{p \mid d_0}(\nu_{\mathcal{H}}(p) - 1) \le \kappa^{\omega(d_0)}$ reduced classes modulo $d_0$ for $F_1(t)$, while $d_2$ specifies one reduced class $F_1(t) \equiv 1 \pmod{d_2}$. By Cauchy–Schwarz and Bombieri–Vinogradov (using $E_\pi(X; M d) \ll X/\varphi(d)$ and $\sum_{d \le X^{1/2}} \kappa^{2\omega(d)}/\varphi(d) \ll (\log X)^{\kappa^2}$), the summed remainder is $O_{A, M}(X/L^{(A - \kappa^2)/2}) = o(X/L^{m+2})$ for $A = \kappa^2 + 3m + 10$. Applying Lemma 2, writing $V_0 := \prod_{p \le z_0,\, p \nmid M}(1 - \frac{\nu_{\mathcal{H}}(p)-1}{p - 1})$ and $V_2 := \prod_{z_0 < p < z_2}(1 - \frac{1}{p - 1}) = (1 + o(1))\frac{\log z_0}{\log z_2}$, and setting $\mathcal{S}_{m+2} := \frac{\mathfrak{S}_{\mathcal{H}}(M, R)}{M} \frac{e^{-m\gamma} X}{L^2 (\log z_0)^m}$, the main term of Term 1 is at least
  \[
  \left[F_\kappa(u_0)\frac{f_1(\theta/\alpha_0)}{\alpha_0 e^\gamma} - \bigl(F_\kappa(u_0) - f_\kappa(u_0)\bigr)\frac{F_1(\theta/\alpha_0)}{\alpha_0 e^\gamma} - o(1)\right] \mathcal{S}_{m+2}.
  \]
- **Term 2:** For each $q \in [z_2, y_2)$, apply the upper bound $A B \le \Lambda_A^+ \Lambda_B^+$ with level $D_2/q = X^{\theta - u}/L^B$ on $P(z_0, z_2)$. Since $d_0 \mid P_0$, $d_2 \mid P(z_0, z_2)$, and $q \ge z_2$ are pairwise coprime, $d = d_0 d_2 q \le X^{1/2}/L^B$ is **100% injective**; Bombieri–Vinogradov + Cauchy–Schwarz again yields $o(X/L^{m+2})$, and the main term multiplies $F_\kappa(u_0)\,\mathcal{S}_{m+2}$ by $\frac{1}{2}\int_{\alpha_0}^{\beta_0} \frac{F_1((\theta - u)/\alpha_0)}{\alpha_0 e^\gamma}\frac{du}{u}$.
- **Term 3 (Switched ternary terms $S_3^*, S_3'^*$):** On $m = F_2(t) = q_1 q_2 q_3 \in \mathcal{M}$, every prime $p \le z_0 < z_2$ is coprime to $m$, so $m \bmod p$ runs over $p - 1$ reduced classes, and $F_1 \prod_{j=1}^m F_{k_j} \equiv 0 \pmod p$ forbids **exact same count** $\nu_{\mathcal{H}}(p) - 1$ of reduced classes! Thus $V_0' = V_0$ **identically**. Applying $A' B' \le \Lambda_{A'}^+ \Lambda_{B'}^+$ (where $\Lambda_{A'}^+$ is the $\kappa$-dimensional upper $\beta$-sieve on $P_0$ of level $D_0 = X^\eta$ and $\Lambda_{B'}^+$ is the 1-dimensional upper linear sieve on $F_1 = 2m + 1$ over $(z_0, D_1^{1/2}]$ of level $D_1 = X^\theta/L^B$), we have $d_0 d_1 \le X^{1/2}/L^B$, and ternary Bombieri–Vinogradov + Cauchy–Schwarz bounds the remainder to $o(X/L^{m+2})$. Because $F_1(2) \prod_{z_0 < p \le D_1^{1/2}}(1 - \frac{1}{p - 1}) = (1 + o(1)) e^\gamma \frac{\log z_0}{(\theta/2) L} = (1 + o(1))\frac{2 e^\gamma}{\theta}\frac{\log z_0}{L}$, the product $V_0' \cdot (\text{upper factor}) \cdot |\mathcal{M}|$ yields **exact factor** $F_\kappa(u_0) \cdot \frac{2}{\theta}\mathcal{I}_1 \cdot \mathcal{S}_{m+2}$!

Combining Terms 1–3 and factoring out $F_\kappa(u_0) > 0$, we obtain
\[
\#\bigl\{n \in \mathcal{C}_{m+2}^*(X)\bigr\}
\;\ge\; F_\kappa(u_0)\Bigl(c_{\mathrm{net}} - o(1)\Bigr)\mathcal{S}_{m+2},
\qquad c_{\mathrm{net}} := C_{\mathrm{Chen}}(\alpha_0, \beta_0; \theta) - \left(1 - \frac{f_\kappa(u_0)}{F_\kappa(u_0)}\right)\frac{F_1(\theta/\alpha_0)}{\alpha_0 e^\gamma}.
\tag{3}
\]
Whenever $c_{\mathrm{net}} > 0$ (verified in [`verify_chen.py`](verify_chen.py) §2 for all rows of Part A), $\mathcal{C}_{m+2}^*(X)$ has size $\gg \frac{\mathfrak{S}_{\mathcal{H}}(M, R)}{M} \frac{X}{L^{m+2}}$, and every $F_{k_j}(t) \le 2X$ has all prime factors $> X^{\delta_0}$, forcing $\Omega(F_{k_j}(t)) \le \lfloor 1/\delta_0 \rfloor = r_m$.

**Step 2 (Direct Richert-weighted subtraction for Part B).**
Restrict $\mathcal{C}_{m+2}^*(X)$ to squarefree $\prod_{j=1}^m F_{k_j}(t)$ (losing $O(m X^{1 - \delta_0}) = o(\mathcal{S}_{m+2})$) and assign the Richert weight ($0 < \gamma_1 < \theta - 0.03$)
\[
W(n) := 1 - \frac{1}{\lambda} \sum_{j=1}^m \sum_{\substack{z_0 \le q < X^{\gamma_1} \\ q \mid F_{k_j}(t)}} \left(1 - \frac{\log q}{\gamma_1 L}\right) \;\le\; 1.
\]
Any $n \in \mathcal{C}_{m+2}^*(X)$ with $W(n) > 0$ satisfies $\sum_{j=1}^m \Omega(F_{k_j}(t)) < \frac{m}{\gamma_1} + \lambda + o(1)$. To upper-bound $\#\{n \in \mathcal{C}_{m+2}^*(X) : q \mid F_{k_j}(t)\}$ for a fixed $j$ and prime $q = X^u \in [z_0, X^{\gamma_1})$: drop $F_2 \in P_2$, retain $F_1$ prime, $(F_2 \prod F_{k_r}, P_0) = 1$, $(F_2, P(z_0, z_2)/q) = 1$ (valid since $q > 120 \implies q \nmid \gcd(F_{k_j}, F_2)$, changing $V_2$ by $1 + O(X^{-\delta_0})$), and apply $\Lambda_A^+ \cdot \Lambda_B^+$ with level $D_2/q = X^{\theta - u}/L^B$ on $P(z_0, z_2)/q$. Now $d_0, d_2, q$ are pairwise coprime with $d_0 d_2 q \le X^{1/2}/L^B$, and every prime factor of $q d_2$ exceeds $z_0 = X^{\delta_0}$, so each modulus $d = d_0 q d_2$ has bounded multiplicity $\le \lfloor 1/(2\delta_0) \rfloor = O_{\delta_0}(1)$ in Bombieri–Vinogradov + Cauchy–Schwarz! Summing over $q \in [z_0, X^{\gamma_1})$ gives
\[
\sum_{n \in \mathcal{C}_{m+2}^*(X)} W(n)
\;\ge\; F_\kappa(u_0)\left(c_{\mathrm{net}} - \frac{m}{\lambda}\int_{\delta_0}^{\gamma_1} \frac{F_1((\theta - u)/\alpha_0)}{\alpha_0 e^\gamma}\left(1 - \frac{u}{\gamma_1}\right)\frac{du}{u} - o(1)\right)\mathcal{S}_{m+2}.
\]
Choosing $\lambda$ just above $\lambda_{\min} := \frac{m}{c_{\mathrm{net}}}\int_{\delta_0}^{\gamma_1}\cdots$ yields $\gg \mathcal{S}_{m+2} \asymp \frac{\mathfrak{S}_{\mathcal{H}}(M, R)}{M} \frac{X}{L^{m+2}}$ surviving endpoints with $\sum_{j=1}^m \Omega(F_{k_j}) \le \lfloor m/\gamma_1 + \lambda_{\min} \rfloor$ (verified with safety margin $> 0.5$ in [`verify_chen.py`](verify_chen.py) §2).

**Step 3 (Simultaneous full far-shift tail $H_b < k < n$).**
Every surviving $n$ avoids all $\nu_{\mathcal{H}}(p)$ residues $\mathcal{H} \bmod p$ for $p \le z_0 = X^{\delta_0}$ ($p \nmid M$). Here $A := \sum_{p \le z_0,\, p \nmid M} \nu_{\mathcal{H}}(p)/p = (m + 2)\log L + O_{M, m, \delta_0}(1)$, so $e^{-A} \asymp L^{-(m+2)}$ matches $|\mathcal{C}_{m+2}^*(X)| \asymp X/L^{m+2}$. Applying the Pollack–Fan sieve exactly as in Theorem 1 bounds the number of surviving $n$ failing any $k > H_b$ by $O(X L^{-(m+2)} U^{b(s_* - 1) - 1/2}) = o(X/L^{m+2})$. $\square$

---

## 4. Theorem 3: Multidimensional Weighted Sieve on the Fourteen-Form Branch + Full Far-Shift Tail

If we drop the Chen $P_2$ constraint on $F_2$ and apply Richert's logarithmic weights directly to the $g$-dimensional pure $\beta$-sieve (Iwaniec 1980; Halberstam–Richert Ch. 9–10; Friedlander–Iwaniec Theorem 11.12; Diamond–Halberstam 2008 Ch. 11), the joint almost-prime bound across all fourteen compulsory cofactors tightens dramatically — while **still** passing every far shift $k > H_b$ for the same $n$.

**Theorem 3 (Multidimensional Weighted Sieve + Full Far-Shift Tail).** *Fix any fourteen-form branch $(M, R)$, any $b < b_*$, and any $g$-subset $\mathcal{G}$ of compulsory forms (with $1 \notin \mathcal{G}$ in Part (a) where $F_1$ is prime, or any $\mathcal{G} \subseteq K_{14}$ in Part (b)). Let $\Pi(t) := \prod_{k \in \mathcal{G}} F_k(t)$ and $d := g + 1$ in (a), $d := g$ in (b). For any $1 < u < v$ with $v > \beta_g$ and $\theta \in \{\frac{1}{2}, 1\}$, put*
\[
R(g, \theta; u, v) := \frac{g u}{\theta} + \frac{g}{f_g(v)}\int_u^v F_g\!\left(v - \frac{v}{t}\right)\left(1 - \frac{u}{t}\right)\frac{dt}{t}.
\]
*Then for all sufficiently large $X$, there are $\gg_{M, g} \frac{\mathfrak{S}(M, R)}{M} \frac{X}{(\log X)^d}$ integers $n = R + M t \in (X, 2X]$ such that (in Part (a)) $F_1(t) = n - 1$ is prime, **every** prime factor of $\Pi(t)$ exceeds $X^{\theta/v}$, **every far shift $H_b < k < n$ passes**, and $\Omega(\Pi(t)) \le \lfloor R(g, \theta; u, v) \rfloor$ (provided $R \notin \mathbb{Z}$):*

| Forms $g$ | $\beta_g$ (pure $\beta$-sieve) | Part (a): $F_1$ prime ($\theta = \frac{1}{2}$), $\Omega(\Pi) \le$ | Part (b): integers ($\theta = 1$), $\Omega(\Pi) \le$ | Scale of lower bound |
|---:|---:|---|---|---|
| $1$ | $2.000$ | **$\Omega(F_2) \le 3$** ($u = 1.05, v = 5.00$; Richert $P_3$) | $\Omega(F_1) \le 2$ | $X/L^2$ / $X/L$ |
| $2$ | $4.834$ | **$\Omega(F_2 F_3) \le 7$** ($u = 1.20, v = 10.83$, $z = X^{0.0462}$) | **$\Omega(F_1 F_2) \le 5$** ($u = 1.50, v = 9.33$) | $X/L^3$ / $X/L^2$ |
| $3$ | $7.919$ | **$\Omega(F_2 F_3 F_4) \le 13$** ($u = 1.25, v = 18.42$) | **$\Omega(F_1 F_2 F_3) \le 9$** ($u = 1.60, v = 14.42$) | $X/L^4$ / $X/L^3$ |
| $4$ | $11.114$ | **$\Omega(F_2 \cdots F_5) \le 19$** ($u = 1.30, v = 26.11$) | **$\Omega(F_1 \cdots F_4) \le 13$** ($u = 1.65, v = 20.11$) | $X/L^5$ / $X/L^4$ |
| $6$ | $17.675$ | **$\Omega \le 31$** ($u = 1.35, v = 42.68$) | **$\Omega \le 22$** ($u = 1.75, v = 31.68$) | $X/L^7$ / $X/L^6$ |
| **$13$** | **$41.386$** | **$\Omega(F_2 \cdots F_{14}) \le \mathbf{81}$** *(avg $6.23$/form; $z = X^{0.00550}$)* | $\Omega \le 60$ ($u = 1.85, v = 76.39$) | **$X/L^{14}$** / $X/L^{13}$ |
| **$14$** | **$44.821$** | — | **$\Omega(F_1 \cdots F_{14}) \le \mathbf{66}$** *(avg $4.71$/form; $z = X^{0.01237}$)* | **$X/L^{14}$** |

*Proof.* Set $D := X^\theta/L^B$ ($\theta = \frac{1}{2}$ in Part (a) via Bombieri–Vinogradov + Cauchy–Schwarz with $\sum_{d \le D} g^{2\omega(d)}/\varphi(d) \ll L^{g^2}$; $\theta = 1$ in Part (b) via direct CRT remainder $\sum_{d \le D} g^{\omega(d)} \ll D L^{g-1} = o(X/L^g)$ for $B = 2g$), $z := D^{1/v}$, and $y := D^{1/u}$. Assign the Richert weight $w(t) := 1 - \frac{1}{\lambda}\sum_{z \le p < y,\, p \mid \Pi(t)}(1 - \frac{\log p}{\log y})$ to every $t$ with $(\Pi(t), P(z)) = 1$ and $\Pi(t)$ squarefree (non-squarefree loses $O(g X/z) = o(X/L^d)$). Since $\Pi(t) \le (2X)^g$, any $t$ with $w(t) > 0$ obeys $\Omega(\Pi(t)) < \lambda + \frac{g u}{\theta} + o(1)$. Lower-bounding $S(\mathcal{A}, z)$ by $f_g(v) V(z) \cdot \text{main}$ and upper-bounding each $S(\mathcal{A}_p, z)$ ($p = D^{1/t}$, remaining level $D/p = D^{1 - 1/t}$, sifting parameter $v(1 - 1/t)$) by $F_g(v - v/t)\frac{g}{p} V(z)\cdot \text{main}$ (summed over $p \in [z, y)$ by PNT and partial summation, where $|d\log\log p| = dt/t$) yields $\sum w(t) \gg (f_g(v) - \frac{g}{\lambda}\int_u^v F_g(v - v/t)(1 - u/t)\frac{dt}{t})\frac{\mathfrak{S}(M, R)}{M}\frac{X}{L^d} \gg \frac{\mathfrak{S}(M, R)}{M}\frac{X}{L^d}$ for any $\lambda > \frac{g}{f_g(v)}\int_u^v\cdots$. Finally, every surviving $n$ avoids all $\nu_d(p)$ shifted roots modulo $p$ for $p < z = X^{\theta/v - o(1)}$, so the Pollack–Fan tail bound of Theorem 1 removes only $O(X L^{-d} U^{b(s_* - 1) - 1/2}) = o(X/L^d)$ endpoints failing any shift $k > H_b$. *(Using Diamond–Halberstam–Richert's Selberg-seeded $\beta$-sieve $\beta_g^{\mathrm{DHR}} < \beta_g$, e.g. $\beta_2^{\mathrm{DHR}} = 4.2664$ vs. $4.8340$, tightens the explicit integers slightly further, while the pure $\beta$-sieve makes every bound self-contained via $q_g$.)* $\square$

---

## 5. Theorem 4: Exposing Exactly Where the Parity Barrier Blocks an Asymptotic Lower Bound for the Two-Shift Prefix (and Why Maynard–Tao Fails at $k = 14$)

**Theorem 4 (Exact Parity-Barrier & $M_{14} < 4$ Obstructions).**
1. *(Equivalence of the two-shift prefix to Sophie Germain primes in AP)* *On any progression with $4 \mid n$ (including all three fourteen-form branches), an integer $n > 24$ passes the **two-shift prefix** $k \in \{1, 2\}$ simultaneously ($\tau(n - 1) \le 3$ and $\tau(n - 2) \le 4$) **if and only if** $p := n - 1$ and $q := (n - 2)/2$ are both prime ($p = 2q + 1$, $p \equiv R - 1 \pmod M$). Individual Sophie Germain pairs — and multiple certified all-fourteen-prime integers — exist; the obstruction below is to proving an unconditional **asymptotic lower bound or infinitude**.*
2. *(Exact cancellation of Chen switching for $P_1$, even under Elliott–Halberstam $\theta = 1$)* *Attempting to prove a positive asymptotic lower bound for $F_2 \in P_1$ (prime) via $S(\mathcal{A}, X^{\alpha_0}) - S_2$ (switching semiprimes $F_2 = q_1 q_2$ onto $F_1 = 2 q_1 q_2 + 1$ with 1-dimensional upper sieve at level $\theta$) yields the normalized lower bound*
   \[
   \Delta_{\mathrm{SG}}(\alpha_0; \theta) := \frac{f_1(\theta/\alpha_0)}{\alpha_0 e^\gamma} - \frac{2}{\theta}\log\!\left(\frac{1 - \alpha_0}{\alpha_0}\right).
   \]
   - *Under unconditional Bombieri–Vinogradov ($\theta = \frac{1}{2}$): $\Delta_{\mathrm{SG}}(\alpha_0; \frac{1}{2}) < -2$ everywhere on $(0, \frac{1}{2})$ (e.g. $-2.7726$ at $\alpha_0 = \frac{1}{3}$).*
   - *Even assuming full Elliott–Halberstam ($\theta = 1$): on $[\frac{1}{4}, \frac{1}{2}]$, since $f_1(s) = \frac{2 e^\gamma \log(s - 1)}{s}$ for $2 \le s \le 4$,*
     \[
     \Delta_{\mathrm{SG}}(\alpha_0; 1) = 2\log\!\left(\frac{1}{\alpha_0} - 1\right) - 2\log\!\left(\frac{1 - \alpha_0}{\alpha_0}\right) \;\equiv\; \mathbf{0} \qquad \forall\, \alpha_0 \in \bigl[\tfrac{1}{4},\, \tfrac{1}{2}\bigr],
     \]
     *and for $\alpha_0 < \frac{1}{3}$, subtracting the necessary ternary term $S_3$ makes $T_1 - S_2 - S_3 < 0$ strictly (e.g. $-0.2944$ at $\alpha_0 = 0.25$, $-0.7824$ at $\alpha_0 = 0.20$, $-1.4600$ at $\alpha_0 = 0.15$).*
3. *(Selberg parity mechanism)* *On $a = F_2(t)$, the nonnegative parity-distorted weight $\nu_{\mathrm{even}}(a) := 1 + \lambda(a)$ ($\lambda(a) = (-1)^{\Omega(a)}$) satisfies the same level-of-distribution congruence axiom as $1$ up to every level $\theta < 1$ (Selberg 1949; Bombieri 1977; Friedlander–Iwaniec §16.2) while assigning **zero** mass to $\Omega(a) = 1$ (primes, two-shift prefix) and **double** mass to $\Omega(a) = 2$ (semiprimes). Chen's switching succeeds for $P_2$ precisely because $P_2 = \{\Omega \in \{1, 2\}\}$ mixes both parities and lets $S_3$ enter with weight $\frac{1}{2}$; isolating $P_1$ forbids $\Omega = 2$, forces $S_2$ to enter with weight $1$, and the upper-sieve factor $F_1(2) = e^\gamma$ on the switched form $F_1 = 2 q_1 q_2 + 1$ loses an exact factor of $2$ (the parity barrier re-entering on $F_1$), producing the exact $\equiv 0$ cancellation above even at $\theta = 1$.*
4. *(6-line proof that Maynard–Tao cannot prove infinitude for two simultaneous compulsory primes at $k = 14$)* *For the fourteen compulsory linear forms under Bombieri–Vinogradov ($\theta = \frac{1}{2}$), Maynard–Tao's multidimensional Selberg sieve (Maynard 2015, Annals of Math. 181; Polymath8b 2014, Res. Math. Sci. 1:12) proves infinitude of $\ge 2$ simultaneous primes iff $M_{14} > 2/\theta = 4$. In fact,*
   \[
   M_{14} \;\le\; \mathbf{3.612704} \;<\; 4.
   \]

*Proof of Part 4 (completely self-contained).* Recall $M_k := \sup_{F \in L^2(\Delta_k)} \frac{\sum_{i=1}^k \int_{\Delta_{k-1}} (\int_0^{1 - S_i} F\, dt_i)^2 dt_{-i}}{\int_{\Delta_k} F^2\, dt}$, where $\Delta_k := \{t \in \mathbb{R}_{\ge 0}^k : S := \sum_{i=1}^k t_i \le 1\}$ and $S_i := S - t_i$. Fix $c > 0$. By Cauchy–Schwarz with weight $w(u) = u + c$ on each inner integral:
\[
\left(\int_0^{1 - S_i} F(t)\, dt_i\right)^2
\;\le\; \left(\int_0^{1 - S_i} \frac{du}{u + c}\right) \int_0^{1 - S_i} (t_i + c) F(t)^2\, dt_i
\;=\; \log\!\left(\frac{1 - S + t_i + c}{c}\right) \int_0^{1 - S_i} (t_i + c) F(t)^2\, dt_i.
\]
Integrating over $t_{-i}$ and summing over $i = 1, \dots, k$ gives $M_k \le \sup_{t \in \Delta_k} \Phi_c(t)$, where $\Phi_c(t) := \sum_{i=1}^k (t_i + c)\log\!\bigl(\frac{1 - S + t_i + c}{c}\bigr)$. For fixed $S \in [0, 1]$ and $A := 1 - S + c \ge c > 0$, the function $x \mapsto (x + c)\log((A + x)/c)$ has second derivative $\frac{2A + x - c}{(A + x)^2} > 0$, hence is strictly convex on $[0, S]$; thus $\Phi_c(t)$ is maximized over $\{t_i \ge 0, \sum t_i = S\}$ at $(S, 0, \dots, 0)$, giving
\[
\Phi_c(t) \;\le\; \psi_c(S) := (S + c)\log\!\left(\frac{1 + c}{c}\right) + (k - 1) c \log\!\left(\frac{1 - S + c}{c}\right).
\]
Since $\psi_c''(S) = -\frac{(k - 1)c}{(1 - S + c)^2} < 0$, $\psi_c$ is strictly concave on $[0, 1]$ with unique global maximum at $S_* = 1 + c - \frac{(k - 1)c}{\log((1 + c)/c)}$. Setting $k = 14$ and $c = 0.063$ (or rational $c = \frac{1}{16}$) gives $S_* = 0.773162$ and $M_{14} \le \psi_{0.063}(S_*) = \mathbf{3.612704} < 4$ (at $c = \frac{1}{16}$: $S_* = 0.775723$, $3.612740 < 4$). $\square$

*(Thus proving infinitude or an asymptotic lower bound for the two-shift prefix — or even for two arbitrary compulsory cofactors among $K_{14}$ being simultaneously prime — lies strictly beyond both linear/Chen sieve theory and unconditional Maynard–Tao on the protected fourteen-form subclasses, even though multiple individual fourteen-prime integers have been certified.)*

---

## 6. References and Reproducibility

- **Linear & Chen sieves:** H. Halberstam and H.-E. Richert, *Sieve Methods* (Academic Press, 1974), Theorems 3.12, 8.3, 10.4, 11.1, Lemmas 11.1 & 11.4; J. Friedlander and H. Iwaniec, *Opera de Cribro* (AMS, 2010), Theorems 11.12, 25.1, 25.2 & §§11.4, 16.2; H. L. Montgomery and R. C. Vaughan, *Multiplicative Number Theory II* (draft), Theorems 21.14 & 21.15.
- **Higher-dimensional $\beta$-sieve & weighted sieves:** H. Iwaniec, *Rosser's sieve*, Acta Arith. 36 (1980), 171–202; H. G. Diamond and H. Halberstam, *A Higher-Dimensional Sieve Method* (Cambridge, 2008), Chs. 6 & 11; J. Maynard, *Small gaps between primes*, Ann. of Math. 181 (2015), 383–413; D. H. J. Polymath, *Variants of the Selberg sieve, and bounded intervals containing many primes*, Res. Math. Sci. 1:12 (2014).
- **Full far-shift tail sieve:** Z. Fan, *Multiplicative functions in sifted sets* ([arXiv:2508.06005](https://arxiv.org/pdf/2508.06005#page=3)), Theorem 1.1; P. Pollack, *A Titchmarsh divisor problem for $k$-free numbers / Brun-type bounds for multiplicative functions* ([Theorem 1.1](https://www.pollack-math.net/brunmultiplicative4.pdf#page=2)); and internal repo proofs [`research/second/middle/middle.md`](../middle/middle.md) and [`research/dialectic/tail.md`](../../dialectic/tail.md).

Run the standalone pure-Python verifier:
```bash
python3 research/second/chen/verify_chen.py
```
