# Localizing the Complete Divisor-Count Periodic System $S(D)$: Two-Scale Mark Transfer, Named-Hypothesis Audit, Unconditional Fixed-$D$ $C_D$-Marginals, and Conditional Localization into $[1, (D+1)^2)$

**Setup and problem.** Recall the complete periodic divisor-count system of [`research/second/full-divisor-period.md`](../full-divisor-period.md): for $D \ge 2$ and $P_D := \operatorname{lcm}(1, \dots, D) = \prod_{p \le D} p^{e_p}$ ($e_p := \lfloor \log D / \log p \rfloor$),
\[
B_D(t) := \sum_{d \le D} \mathbf{1}_{d \mid t}, \qquad
C_D(t) := 2 B_D(t) - \mathbf{1}_{t \equiv D^2 \pmod{P_D}},
\]
\[
S(D) := \bigl\{r \bmod P_D : \forall\, k \ge 1,\;\; C_D(r - k) \le k + 2\bigr\}, \qquad
s(D) := \min\bigl\{r > 0 : r \bmod P_D \in S(D)\bigr\}.
\]
By [`full-divisor-period.md`](../full-divisor-period.md) Eqs. (1)–(2):
- **Exact arithmetic criterion:** For $D \ge 1024$ and $D^2 \le n < (D + 1)^2$, $n \in S(D)$ if and only if $\tau(n - k) \le k + 2$ for all $1 \le k < n$. Moreover, **every** positive $n \in S(D)$ below $(D + 1)^2$ is a genuine witness to Erdős–Selfridge #647 ($n > 24$ and $\tau(n - k) \le k + 2$ for all $1 \le k < n$). *(Note the direction strictly below $D^2$: for $0 < m < D^2$, $C_D(m) = \tau(m) + \Delta_D(m)$ can strictly exceed $\tau(m)$ via central divisors $d \in [m/D, D]$, so a genuine #647 witness $n < D^2$ always satisfies $n \in S(\lfloor \sqrt{n} \rfloor)$ at the variable scale $\lfloor \sqrt{n} \rfloor$, but need not lie in $S(D)$ at the fixed scale $D$.)*
- **Proved full-period lower bound:** $|S(D)|/P_D \ge D^{-2\kappa - o(1)} = D^{-1.48200317\ldots - o(1)} \gg D^{-2}$, where $\kappa := e^{-\gamma} c_0 = 0.74100159\ldots$ ($b = 2\log 2$, $c_0 = 2b - 1 - b\log b$).
- **Prior unconditional upper bound on $s(D)$:** [`research/second/transfer.md`](../transfer.md) Eq. (5) proves $s(D) \le \exp(C (\log D)^2 \log\log D)$ for all sufficiently large $D$ (and $X^{1 - o(1)}$ endpoints in $(X, 2X]$ satisfying $2\tau((n - k)_{\le D}) \le k + 2$ for all $1 \le k < n$ at $\log X \ge C(\log D)^2 \log\log D$, with an unbounded-good-scales prime-$n-1$ variant at $\log X \asymp (\log D)^3 (\log\log D)^2$).

**Summary of results (all conditional statements are explicitly labeled conditional; no solution to #647 is claimed).**

1. **Theorem 1 & Corollaries 1.1–1.2 (Unconditional Two-Scale Type I / Type II Mark Transfer — Shaving $\log\log\log D$ off `transfer.md` Eq. (5)):** Separating simple hits ($v_p = 1$) at primes $p \le D_1 := \exp(L/\log L)$ from higher prime powers ($v_p \ge 2$) and top-scale primes $p \in (D_1, D]$ in the subset-mark expansion sharpens [`transfer.md`](../transfer.md) Eq. (5) unconditionally by a factor $\log\log\log D$ in the exponent:
   - **Ordinary integers & $s(D)$:** There is an absolute $C > 0$ such that for all sufficiently large $D$ and $\log X \ge C\,\frac{(\log D)^2 \log\log D}{\log\log\log D}$, at least $X^{1 - o(1)}$ integers $n \in (X, 2X]$ satisfy $2\tau((n - k)_{\le D}) \le k + 2$ for all $1 \le k < n$ and $n \bmod P_D \in S(D)$; in particular,
     \[
     s(D) \;\le\; \exp\!\left(C\,\frac{(\log D)^2 \log\log D}{\log\log\log D}\right).
     \]
   - **Prime-$n-1$ variant (Corollary 1.1):** At arbitrarily large good Landau–Page scales $D$ and $\log X = C'\,\frac{(\log D)^3 (\log\log D)^2}{\log\log\log D}$, at least $X^{1 - o(1)}$ integers $n \in (X, 2X]$ have $n - 1$ genuinely prime alongside $2\tau((n - k)_{\le D}) \le k + 2$ ($1 \le k < n$) and $n \in S(D)$.
   - **Change of scale inside $[1, (D + 1)^2)$ (Corollary 1.2):** Setting $X = D^2/2$ yields unconditionally $D^{2 - o(1)}$ actual integers $n \in (D^2/2, D^2] \subset [1, (D + 1)^2)$ belonging to $S(D')$ up to $D' = \exp\bigl(c_1 \sqrt{(\log D)(\log\log\log D)/\log\log D}\bigr)$ (and with $n - 1$ genuinely prime at arbitrarily large $D$ up to $D' = \exp\bigl(c_2 (\log D)^{1/3} (\log\log\log D)^{1/3} / (\log\log D)^{2/3}\bigr)$).
   - **Exactness of the barrier (Proposition 1.3):** Even restricting to the single top dyadic scale $(D^{1/2}, D]$, any term-by-term Bonferroni + subset-mark transfer beating the $\binom{K}{r} = \exp(\Theta(L\log L))$ Bonferroni sum forces moduli $\exp\bigl(\Omega(L^2 \log L / \log\log L)\bigr)$. An unconditional polynomial-height bound $s(D) \le D^C$ remains open.
2. **Propositions 2.1 & 2.2 (Why Fixed-$r$ Prime/Semiprime Hypotheses & Standard Named Conjectures Do Not Suffice):**
   - **No fixed-$r$ prime/semiprime tuple localization:** Even an exact uniform Hardy–Littlewood asymptotic for simultaneous $P_r$-tuples ($r$ fixed) drops below density $D^{-2}$ at window length $k_1 \approx 2(\log D)/\log\log D \ll (\log D)^{2\log 2}$.
   - **Audit of established named hypotheses:** Neither **GRH**, **Elliott–Halberstam (EH) / Generalized Elliott–Halberstam (GEH)**, **fixed-$k$ Dickson / Schinzel H / Chowla**, nor **square-root Fourier cancellation in $\mathbb{Z}/P_D\mathbb{Z}$** localizes $S(D)$ into $[1, (D + 1)^2)$. *(Positively, **EH/GEH** breaks our $M_{14} < 4$ wall from [`README.md`](README.md) Theorem 4 because $M_{14} > M_5 > 2$, proving infinitude of $\ge 2$ simultaneous compulsory primes on the protected 14-form subclasses alongside all far shifts $k > H_b$ passing — yet still cannot force $3$ compulsory primes via Maynard–Tao nor break parity for the two-shift prefix $\{1, 2\}$.)*
3. **Section 3 (Unconditional Fixed-$D$ Arithmetic Marginals for $C_D$ and Conditional Localization into $[1, (D + 1)^2)$):**
   Working on the exact [`arithmetic-mean.md`](../arithmetic-mean.md) interval $(X_0, D^2] \subset [1, (D + 1)^2)$ ($X_0 = D^2 e^{-W}$, $W = \frac{\sqrt{8L + 1} - 1}{2} = \sqrt{\log X_0}$) and its Landau–Page-omitted progression $M \mid n$:
   - **Theorem 3A (Variable-$d$ localization via $\tau$):** Under a weak Arithmetic Harris / FKG lower bound and conditional tail stability `(A-FKG)` for $\tau$ (permitting up to $D^{-\delta_{\mathrm{corr}}}$ correlation loss for any $\delta_{\mathrm{corr}} < 2 - 2\kappa = \mathbf{0.5179968\ldots}$), we obtain $\ge D^{2 - 2\kappa - \delta_{\mathrm{corr}} - o(1)}$ genuine #647 witnesses $n \in (X_0, D^2]$, each lying in $S(\lfloor \sqrt{n} \rfloor)$ at the variable scale $d = \lfloor \sqrt{n} \rfloor \in [D e^{-W/2} - 1, D]$.
   - **Lemma 3.2 & Proposition 3.3 (Unconditional Fixed-$D$ Arithmetic Marginals for $C_D$ with Quantified Power-Saving Error):** Using an elementary triangle-area first-moment bound $\mathbb{E}_{\mu_M}[\Delta_D(n - k)] \le (\frac{1}{2} + O(D^{-1/2}))\tau(g_k) v W$ (Lemma 3.2) and a relative-threshold split $\Delta_D \le \eta\tau$ vs $\Delta_D > \eta\tau$ paired with Shiu's short-interval theorem on $\tau(k)^2$ (Proposition 3.3), we prove **unconditionally**
     \[
     0 \;\le\; \sum_{k = 1}^K \Bigl[\mu_M\bigl(C_D(n - k) > k + 2\bigr) - \mu_M\bigl(\tau(n - k) > k + 2\bigr)\Bigr] \;\ll\; L^{3/4}\,(\log L)^2,
     \]
     and deduce **unconditionally** the fixed-$D$ marginal survival product
     \[
     \prod_{k = 1}^K \mu_M\bigl(C_D(n - k) \le k + 2\bigr) \;=\; D^{-2\kappa - o(1)} \;=\; D^{-1.48200317\ldots - o(1)} \;\gg\; D^{-2}.
     \]
   - **Theorem 3B (Recovered Fixed-$D$ Conditional Localization of $S(D)$):** Formulating the corresponding fixed-$D$ correlation and prefix–tail hypothesis `(A-FKG-$D$)` directly for $C_D$ recovers $\ge D^{2 - 2\kappa - \delta_{\mathrm{corr}} - o(1)} \to \infty$ elements of **$S(D) \cap (X_0, D^2]$ at fixed $D$**, giving $s(D) \le D^2 < (D + 1)^2$ for every sufficiently large fixed $D$ (every such element is a genuine #647 witness).
4. **Section 4 (Concrete First Unresolved Estimates):** Isolates the exact first unresolved analytic estimate separating Theorem 1 from any polynomial height $s(D) \le D^C$ (where no parity barrier enters) and the first finite-order unresolved estimate at the witness scale $X = (D + 1)^2$ (a Sophie Germain prime in $(X_0, D^2]$ on $p \equiv -1 \pmod M$).

---

## 1. Theorem 1: Unconditional Two-Scale Type I / Type II Mark Transfer

**Theorem 1 (Sharpening [`transfer.md`](../transfer.md) Eq. (5) by $\log\log\log D$).** *There exists an absolute constant $C > 0$ such that for all sufficiently large $D$ and every $X$ with*
\[
\log X \;\ge\; C\,\frac{(\log D)^2 \log\log D}{\log\log\log D},
\tag{1}
\]
*at least $X^{1 - o(1)}$ integers $n \in (X, 2X]$ satisfy $2\tau((n - k)_{\le D}) \le k + 2$ for all $1 \le k < n$ (optionally with $n - 1$ divisible by two prescribed distinct primes $p_1, p_2 \in (D, 4D]$), and in particular $n \bmod P_D \in S(D)$. Consequently, unconditionally for all sufficiently large $D$,*
\[
s(D) \;\le\; \exp\!\left(C\,\frac{(\log D)^2 \log\log D}{\log\log\log D}\right).
\tag{2}
\]

**Why this beats [`transfer.md`](../transfer.md) Eq. (5).** In [`transfer.md`](../transfer.md) lines 80–86 and 133, every active prime $p \in (w, D]$ is marked by its full residue modulo $p^{e_p} \approx e^{6\Gamma} = D^{6 C_3}$, and the subset-mark expansion is truncated by a single cardinality cap $b = O(L \log L)$, forcing moduli up to $(e^{6\Gamma})^b = \exp(O(L^2 \log L))$. Yet almost all of the $\mu = O(L \log L)$ active primes are *small* primes $p \le D_1 := \exp(L/\log L)$ hitting a label to exact exponent $v_p = 1$, where the exact-valuation indicator requires modulus only $p^2 \le D_1^2$ (giving total log-modulus $O(b_1 \log D_1) = O(L^2)$). Meanwhile, higher powers $v_p \ge 2$ on $(w, D_1]$ and all hits on $(D_1, D]$ have combined mean only $\mu_2 = O(L \log\log L)$, so they need truncation rank only $b_2 = O(L \log L / \log\log L)$ to beat the $\exp(O(L \log L))$ Bonferroni sum, reducing their maximum log-modulus from $L^2 \log L$ to $L^2 \log L / \log\log L$.

### Proof of Theorem 1

Adopt the local product-measure setup of [`transfer.md`](../transfer.md) lines 120–133: write $L := \log D$ (large enough that $\log\log L > 10$) and put
\[
K := \lfloor L^4 \rfloor, \qquad H := \lfloor L^{0.9} \rfloor, \qquad w := \lfloor L^2 \rfloor, \qquad
b_p := 1 + \lfloor \log(K + 30) / \log p \rfloor \;\; (p \le w), \qquad Q_0 := \prod_{p \le w} p^{b_p}.
\]
Then $\log Q_0 = \vartheta(w) + O(\pi(w)\log K) = O(L^2)$. For fixed distinct primes $D < p_1, p_2 \le 4D$ (optional), let $Q := Q_0$ (or $Q := Q_0 p_1 p_2$ with $n \equiv 0 \pmod{Q_0}$, $n \equiv 1 \pmod{p_1 p_2}$), so $\log Q = O(L^2)$. In the finite product measure $\mathbb{P}_*$ on $r_p \bmod p^{e_p}$ ($p \le D$) with $Q_0 \mid r$ (and, in the prime variant of Corollary 1.1 below, forbidding $r_p \equiv 1 \pmod p$ for all $p > w$), define the designated prefix event $F$ of [`transfer.md`](../transfer.md) lines 120–131:
- each prime $p > w$ designates only labels $k \le K$ with $2k < p$ (excluding $k = 1$ in the prime variant);
- $U_k$ is the capped divisor count of $r - k$ over primes $p > \max(w, 2k)$ (for $k > H$);
- $F$ requires no designated hit for $k \le H$, $2\tau(k) U_k \le k + 2$ for $H < k \le w/2$, and $2\tau(k) L^{1/20} U_k \le k + 2$ for $w/2 < k \le K$, with failure indicators $I_k$ and $Z := \sum_{k \le K} I_k$.

By [`transfer.md`](../transfer.md) lines 122–131, there are absolute constants $C_1, C_2 > 0$ such that (in both the ordinary and prime-variant models):
1. $\mathbb{P}_*(F) \ge e^{-C_1 L}$ and $\mathbb{E}_*\binom{Z}{m} \le (C_2 L)^m / m!$ for every $m \ge 1$;
2. setting $\Gamma := C_3 L$ ($C_3 := C_1 + 10$), $T := \lceil e^\Gamma \rceil$, and caps $e_p := \lfloor 6\Gamma/\log p \rfloor$ ($p^{e_p} \le e^{6\Gamma}$), the omitted-middle and tail exception sums satisfy
   \[
   \sum_{w/2 < k \le K} \mathbb{P}_*\bigl(F \cap \{V_k^{\mathrm{omit}} > L^{1/20}\}\bigr) = o\bigl(\mathbb{P}_*(F)\bigr), \qquad
   \sum_{K < k \le T} \mathbb{P}_*\bigl(F \cap B_k\bigr) = o\bigl(\mathbb{P}_*(F)\bigr),
   \tag{3}
   \]
   where $V_k^{\mathrm{omit}} := \prod_{w < p \le 2k}(1 + \min(v_p(r_p - k), e_p))$ and $B_k := \{2\prod_{p \le D}(1 + \min(v_p(r_p - k), e_p)) > k + 2\}$.

Choose even Bonferroni order $r := 2\lceil C_4 L \rceil$ with $C_4 := \max(10 e C_2,\, 10 C_3)$. Then $\mathbb{E}_*\binom{Z}{r + 1} \le (e C_2 L / (r + 1))^{r + 1} \le 10^{-r - 1} = o(e^{-5\Gamma})$, and the total number of subsets $S \subseteq \{1, \dots, K\}$ of size $|S| \le r + 1$ in the adjacent Bonferroni sums $\Lambda_F^\pm$ is at most $(2K)^{r + 2} \le \exp(C_{\mathrm{bon}} L \log L)$ where $C_{\mathrm{bon}} := 10 C_4$.

**Lemma 1.1 (Two-Scale Type I / Type II Mark-Expansion Transfer).** *Fix $A := C_{\mathrm{bon}} + 10 C_3 + 10$. Let $S \subseteq \{1, \dots, K\}$ with $|S| \le r + 1$ (excluding $1$ in the prime variant), and optionally one extra shift $k_* \in (w/2, T]$. Let $G$ be any $[0, 1]$-valued function of the capped valuations $v_p^{\mathrm{cap}}(r - k)$ on $p \le D$ restricted, at each $p > w$, to the active-label set*
\[
\mathcal{L}_p := \bigl\{k \in S : 2k < p\bigr\} \cup \bigl(\{k_*\} \text{ if } k_* \text{ is present}\bigr)
\]
*(omitting $k_*$ from $\mathcal{L}_p$ whenever $k_* \equiv 1 \pmod p$ in the prime variant). Then there exist absolute constants $C_7, C_{\mathrm{ord}}, C_{\mathrm{pr}} > 0$ such that:*
1. *(Ordinary integers on $(X, 2X] \cap \{n \equiv n_0 \bmod Q\}$)* *Whenever $\log X \ge C_{\mathrm{ord}}\,\frac{L^2 \log L}{\log\log L}$,*
   \[
   \bigl|\mathbb{E}_X G - \mathbb{E}_* G\bigr| \;\le\; 2\exp(-A L \log L) + O\bigl(X^{-1/2}\bigr).
   \tag{4a}
   \]
2. *(Prime $n - 1$ on $(X, 2X] \cap \{n \equiv 0 \bmod Q_0\}$ at a good Landau–Page scale $V$)* *If no real primitive character of conductor $\le V$ has a real zero $\beta > 1 - c/(4\log V)$, where $\log V := 2 C_7\,\frac{L^2 \log L}{\log\log L}$, and $\log X \ge C_{\mathrm{pr}}\,\frac{L^3 (\log L)^2}{\log\log L}$, then*
   \[
   \bigl|\mathbb{E}_{X, \mathrm{prime}} G - \mathbb{E}_* G\bigr| \;\le\; 3\exp(-A L \log L).
   \tag{4b}
   \]

*Proof of Lemma 1.1.* Notice first that $|\mathcal{L}_p| \le j := r + 2 \le 3 C_4 L$ for all $p > w$. Because every $k \in S$ with $2k < p$ lies in $[1, p/2)$, all elements of $\{k \in S : 2k < p\}$ are pairwise distinct modulo $p$; hence every residue class $c \in \{k \bmod p : k \in \mathcal{L}_p\}$ contains **at most two** elements of $\mathcal{L}_p$ (at most one designated prefix label plus $k_*$).

**Free low-prime lifts.** If $k_* > K$, expose the exact classes $r \bmod p^{e_p}$ at all primes $p \le w$ with $p^{b_p} \mid k_*$ (when $k_* \le K$, $p^{b_p} > K + 30 > k_*$, so no such primes exist). Since $p^{b_p} > L^4$, there are at most $m_{\mathrm{low}} \le (\log T)/\log K = (C_3 L + O(1))/(4\log L)$ such primes, each with $p^{e_p} \le e^{6\Gamma} = e^{6 C_3 L}$. Their combined lift factor $Q_{\mathrm{low}} := \prod_{p \le w,\, p^{b_p} \mid k_*} p^{e_p - b_p}$ satisfies $\log Q_{\mathrm{low}} \le \frac{3 C_3^2}{2}\frac{L^2}{\log L} = O(L^2/\log L)$, and the lifted base modulus $Q_{\mathrm{base}} := Q \cdot Q_{\mathrm{low}}$ still has $\log Q_{\mathrm{base}} = O(L^2)$. Condition on one fixed lift (all $Q_{\mathrm{low}}$ lifts are contained in $Q_0 \mid r$, hence remain reduced for $r - 1$ at every $p \le w$, and sum to total $\mathbb{P}_*$-probability $1$).

**Two-scale mark alphabet.** Set $D_1 := \exp(L / \log L)$ (so $w < D_1 < D$ for large $D$). At each prime $p \in (w, D]$, define the mark $\omega_p(r)$ as follows:
- **Inactive ($\omega_p = 0$):** $p \nmid (r - k)$ for all $k \in \mathcal{L}_p$.
- **Type I ($p \in (w, D_1]$ only):** $r \equiv c \pmod p$ for some $c \in \{k \bmod p : k \in \mathcal{L}_p\}$, and $p^2 \nmid (r - k)$ for every $k \in \mathcal{L}_p$ with $k \equiv c \pmod p$; set $\omega_p := (\mathrm{I}, c)$. This determines $v_p^{\mathrm{cap}}(r - k) = \mathbf{1}_{k \equiv c \bmod p}$ for every $k \in \mathcal{L}_p$, has at most $j$ possible marks per prime, and expands into at most **$3$ single congruence classes** of modulus $\le p^2 \le D_1^2$:
  \[
  \mathbf{1}_{\omega_p = (\mathrm{I}, c)} \;=\; \mathbf{1}_{r \equiv c \bmod p} \;-\; \sum_{d \in \{k \bmod p^2 : k \in \mathcal{L}_p,\, k \equiv c \bmod p\}} \mathbf{1}_{r \equiv d \bmod p^2}.
  \]
  In the prime variant, $c \not\equiv 1 \pmod p$ by construction of $\mathcal{L}_p$, so every class in this expansion is reduced for $r - 1$.
- **Type II:** For $p \in (w, D_1]$, $p^2 \mid (r - k)$ for some $k \in \mathcal{L}_p$; for $p \in (D_1, D]$, $p \mid (r - k)$ for some $k \in \mathcal{L}_p$. Mark $\omega_p := (\mathrm{II},\, r \bmod p^{e_p})$ — a single congruence class modulo $p^{e_p} \le e^{6\Gamma}$ (automatically reduced for $r - 1$ in the prime variant, since $r \not\equiv 1 \pmod p$ has probability $0$ on both measures).

Let $Y_1 := \#\{p \in (w, D_1] : \omega_p \text{ is Type I}\}$ and $Y_2 := \#\{p \in (w, D] : \omega_p \text{ is Type II}\}$. Their upper-bound means in $\mathbb{P}_*$ (using $1/(p - 1)$ to cover both ordinary and prime-variant measures) satisfy
\[
\widetilde{\mu}_1 := \sum_{w < p \le D_1} \frac{j}{p - 1} \;\le\; 3 C_4\, L \log L,
\qquad
\widetilde{\mu}_2 := \sum_{w < p \le D_1} \frac{j}{p(p - 1)} + \sum_{D_1 < p \le D} \frac{j}{p - 1} \;\le\; 4 C_4\, L \log\log L
\]
for large $D$, since $\sum_{w < p \le D_1} 1/(p(p - 1)) \le 2/w = O(L^{-2})$ and $\sum_{D_1 < p \le D} 1/(p - 1) = \log\frac{L}{L/\log L} + O(1) = \log\log L + O(1)$.

**Bivariate subset-mark truncation.** Since $G$ is determined by $\omega = (\omega_p)_{w < p \le D}$, exact Möbius inversion on $\mathrm{supp}(\omega)$ gives $G(\omega) = \sum_{U \subseteq \mathrm{supp}(\omega)} c_U(\omega|_U)$ with $c_U(\omega|_U) := \sum_{V \subseteq U} (-1)^{|U| - |V|} G(\omega|_V, 0_{V^c})$ and $|c_U| \le 2^{|U|}$. Put
\[
b_1 := \bigl\lceil C_5\, L \log L \bigr\rceil \quad \bigl(C_5 := \max(32 e C_4,\, 2 A + 10)\bigr), \qquad
b_2 := \left\lceil C_6\,\frac{L \log L}{\log\log L} \right\rceil \quad \bigl(C_6 := A + 16 C_4 + 10\bigr),
\]
and define the truncated polynomial $P_{b_1, b_2}(\omega) := \sum_{\substack{U = U_1 \sqcup U_2 \subseteq \mathrm{supp}(\omega) \\ |U_1| \le b_1,\; |U_2| \le b_2}} c_U(\omega|_U)$, where $U_1, U_2$ are the Type I and Type II primes in $U$.

If $Y_1 \le b_1$ and $Y_2 \le b_2$, then $P_{b_1, b_2}(\omega) = G(\omega)$ identically. If $Y_1 > b_1$, then using $\binom{Y_1}{i_1} \le \binom{Y_1}{b_1 + 1}\binom{b_1 + 1}{i_1}$ for $i_1 \le b_1$ gives
\[
\bigl|G(\omega) - P_{b_1, b_2}(\omega)\bigr|
\;\le\; 1 + \left(\sum_{i_1 = 0}^{b_1} 2^{i_1}\binom{Y_1}{i_1}\right)\left(\sum_{i_2 = 0}^{\min(Y_2, b_2)} 2^{i_2}\binom{Y_2}{i_2}\right)
\;\le\; 4^{b_1 + 1}\binom{Y_1}{b_1 + 1}\sum_{i_2 = 0}^{b_2} 2^{i_2}\binom{Y_2}{i_2}.
\]
Symmetrically, if $Y_2 > b_2$, the error is bounded by $4^{b_2 + 1}\binom{Y_2}{b_2 + 1}\sum_{i_1 = 0}^{b_1} 2^{i_1}\binom{Y_1}{i_1}$. Moreover, because Type I and Type II are mutually exclusive at every prime, we have the pointwise positive-coefficient congruence majorant
\[
\binom{Y_1}{a}\binom{Y_2}{c}
\;\le\; \widetilde{M}_{a, c}(r)
:= \sum_{\substack{S_1 \subset (w, D_1],\, |S_1| = a \\ S_2 \subset (w, D],\, |S_2| = c \\ S_1 \cap S_2 = \emptyset}}
\prod_{p \in S_1}\!\left(\sum_{k \in \mathcal{L}_p} \mathbf{1}_{p \mid (r - k)}\right)
\prod_{\substack{q \in S_2 \\ q \le D_1}}\!\left(\sum_{k \in \mathcal{L}_q} \mathbf{1}_{q^2 \mid (r - k)}\right)
\prod_{\substack{q \in S_2 \\ q > D_1}}\!\left(\sum_{k \in \mathcal{L}_q} \mathbf{1}_{q \mid (r - k)}\right).
\]
Setting $\widetilde{R}_{b_1, b_2} := 4^{b_1 + 1}\sum_{i_2 \le b_2} 2^{i_2}\widetilde{M}_{b_1 + 1, i_2} + 4^{b_2 + 1}\sum_{i_1 \le b_1} 2^{i_1}\widetilde{M}_{i_1, b_2 + 1}$, we have $|G - P_{b_1, b_2}| \le \widetilde{R}_{b_1, b_2}$ **pointwise**, and by independence of distinct primes in $\mathbb{P}_*$, $\mathbb{E}_*[\widetilde{M}_{a, c}] \le \frac{\widetilde{\mu}_1^a}{a!}\frac{\widetilde{\mu}_2^c}{c!}$. Hence
\[
\mathbb{E}_*\bigl[\widetilde{R}_{b_1, b_2}\bigr]
\;\le\; 4^{b_1 + 1}\frac{\widetilde{\mu}_1^{b_1 + 1}}{(b_1 + 1)!}\,e^{2\widetilde{\mu}_2}
\;+\; 4^{b_2 + 1}\frac{\widetilde{\mu}_2^{b_2 + 1}}{(b_2 + 1)!}\,e^{2\widetilde{\mu}_1}.
\]
In the first term, $4 e \widetilde{\mu}_1 / (b_1 + 1) \le 12 e C_4 / C_5 \le \frac{3}{8} < e^{-0.98}$ while $2\widetilde{\mu}_2 = O(L \log\log L) = o(L \log L)$, so the first term is $\le \frac{1}{2}\exp(-A L \log L)$. In the second term, $\log\frac{b_2 + 1}{4 e \widetilde{\mu}_2} \ge \log\log L - 2\log\log\log L - O(1) = (1 - o(1))\log\log L$, so
\[
4^{b_2 + 1}\frac{\widetilde{\mu}_2^{b_2 + 1}}{(b_2 + 1)!}\,e^{2\widetilde{\mu}_1}
\;\le\; \exp\Bigl(-(1 - o(1)) C_6 L \log L + 6 C_4 L \log L\Bigr)
\;\le\; \frac{1}{2}\exp(-A L \log L)
\]
for all sufficiently large $D$ (as $C_6 > A + 6 C_4 + 5$). Thus $\mathbb{E}_*[\widetilde{R}_{b_1, b_2}] \le \exp(-A L \log L)$.

**Modulus bound and comparison.** Every single Chinese-remainder congruence class appearing in the expansions of $P_{b_1, b_2}$ and $\widetilde{R}_{b_1, b_2}$ has modulus
\[
q \;\le\; Q_{\mathrm{base}} \cdot D_1^{2(b_1 + 1)} \cdot \bigl(e^{6\Gamma}\bigr)^{b_2 + 1}
\;=\; \exp\!\left(O(L^2) + 2 C_5 L^2 + 6 C_3 C_6\,\frac{L^2 \log L}{\log\log L}\right)
\;\le\; \exp\!\left(C_7\,\frac{L^2 \log L}{\log\log L}\right)
\]
for an absolute $C_7 > 0$.
- *Ordinary integers (4a):* Summing $|\text{coeff}|$ over all expanded congruence classes across all $Q_{\mathrm{low}}$ low-prime lifts gives at most
  \[
  Q_{\mathrm{low}}\Biggl[\sum_{i_1 \le b_1} \binom{\pi(D_1)}{i_1}(6 j)^{i_1} \sum_{i_2 \le b_2} \binom{\pi(D)}{i_2}(2 e^{6\Gamma})^{i_2}
  + 4^{b_1 + 1}(j D_1)^{b_1 + 1}(2 j D)^{b_2} + 4^{b_2 + 1}(j D)^{b_2 + 1}(2 j D_1)^{b_1}\Biggr]
  = \exp\!\left(O\!\left(\frac{L^2 \log L}{\log\log L}\right)\right),
  \]
  since $b_1 \log(6 j D_1) = C_5 L^2 + O(L(\log L)^2)$ and $b_2(\log D + 6\Gamma) = O(L^2 \log L / \log\log L)$. Multiplying by the per-class rounding error $O(Q/X)$ gives total rounding error $O(X^{-1/2})$ whenever $\log X \ge C_{\mathrm{ord}}\,\frac{L^2 \log L}{\log\log L}$ with $C_{\mathrm{ord}}$ sufficiently large, proving (4a).
- *Prime $n - 1$ variant (4b):* Set $\log V := 2 C_7\,\frac{L^2 \log L}{\log\log L}$. Every congruence class in $P_{b_1, b_2}$ and $\widetilde{R}_{b_1, b_2}$ has modulus $q \le V$ and is reduced for $n - 1$. By Gallagher's quantitative Linnik theorem without an exceptional zero up to $V$ (exact invocation as in [`transfer.md`](../transfer.md) lines 102–108), each congruence class has prime density relative to $Q_0 \mid n$ equal to its $\mathbb{P}_*$-probability times $1 + O\bigl(\exp(-c'\log X / \log V) + \exp(-c'\log V)\bigr)$. In $P_{b_1, b_2}$, each expanded Type I mark has total probability mass $\le \frac{1}{p - 1}(1 + \frac{2}{p}) \le \frac{2}{p - 1}$, so summing $|\text{coeff}| \cdot \Pr_*(\text{class})$ across $P_{b_1, b_2}$ (and all $Q_{\mathrm{low}}$ lifts, which have total mass $1$) yields at most $e^{4\widetilde{\mu}_1 + 2\widetilde{\mu}_2} \le \exp((12 C_4 + o(1)) L \log L)$, while $\widetilde{R}_{b_1, b_2}$ has only positive coefficients and total mass $\mathbb{E}_*[\widetilde{R}_{b_1, b_2}] \le 1$. Taking $\log X \ge C_{\mathrm{pr}}\,\frac{L^3 (\log L)^2}{\log\log L}$ with $C_{\mathrm{pr}} := 2 C_7 (A + 12 C_4 + 10)/c'$ makes the total prime-counting error $\le \exp(-A L \log L)$, proving (4b). $\square$

**Completion of Theorem 1.** Apply adjacent Bonferroni bounds $\Lambda_F^\pm$ of orders $r, r + 1$ to $F$, multiplied in turn by $1$, by $\mathbf{1}_{V_k^{\mathrm{omit}} > L^{1/20}}$ ($w/2 < k \le K$), and by $\mathbf{1}_{B_k}$ ($K < k \le T$). Each term has the form in Lemma 1.1. Summing (4a) over at most $\exp(C_{\mathrm{bon}} L \log L)$ Bonferroni terms produces total comparison error $o(e^{-5\Gamma}) = o(T^{-1}\mathbb{P}_*(F))$. Subtracting (3) yields arithmetic survival probability $\ge \frac{1}{2}\mathbb{P}_*(F) \ge \frac{1}{2} e^{-C_1 L}$. Uncapping ($p^{e_p + 1} \mid n - k$ for $k \le T, p \le D$, cost $o(e^{-3\Gamma})$) and discarding far-tail failures $k > T$ ($4\tau(n - k) > k + 2$, cost $O((\log X)^3 T^{-1} (\log T)^7) = o(e^{-C_1 L})$ by [`transfer.md`](../transfer.md) lines 90–94) leave $\gg \frac{X}{Q} e^{-C_1 L} = X \exp(-O(L^2)) = X^{1 - o(1)}$ integers $n \in (X, 2X]$ passing $2\tau((n - k)_{\le D}) \le k + 2$ for all $1 \le k < n$. For every such $n$, $B_D(n - k) \le \tau((n - k)_{\le D})$ for $1 \le k < n$ and $C_D(n - k) \le 2D < k + 2$ for $k \ge n > 2D$, hence $n \bmod P_D \in S(D)$. $\square$

**Corollary 1.1 (Sharpened Prime-$n-1$ Variant).** *There exists an absolute constant $C' > 0$ and arbitrarily large $D$ such that for $\log X = C'\,\frac{(\log D)^3 (\log\log D)^2}{\log\log\log D}$, at least $X^{1 - o(1)}$ integers $n \in (X, 2X]$ have **$n - 1$ genuinely prime**, satisfy $2\tau((n - k)_{\le D}) \le k + 2$ for all $1 \le k < n$, and satisfy $n \bmod P_D \in S(D)$.*

*Proof.* By the Landau–Page scale-enlargement argument of [`transfer.md`](../transfer.md) line 100, there exist arbitrarily large good scales $V$ with no real primitive character of conductor $\le V$ having a real zero $\beta > 1 - c/(4\log V)$. Choose $D$ so that $\log V = 2 C_7\,\frac{(\log D)^2 \log\log D}{\log\log\log D}$, set $\log X := C_{\mathrm{pr}}\,\frac{(\log D)^3 (\log\log D)^2}{\log\log\log D}$, and run the proof of Theorem 1 using (4b) in place of (4a). In the uncapping and far-tail steps, dropping primality loses $O(\log X) = O(L^3 (\log L)^2)$, which remains $o(e^{-C_1 L})$. The final count of surviving primes $n - 1 \in (X, 2X]$ is $\gg \frac{X}{\varphi(Q_0) (\log X) e^{C_1 L}} = X \exp(-O(L^2)) = X^{1 - o(1)}$. $\square$

**Corollary 1.2 (Unconditional Change of Scale Inside $[1, (D + 1)^2)$).** *There exist absolute constants $c_1, c_2 > 0$ such that:*
1. *For all sufficiently large $D$, at least $D^{2 - o(1)}$ integers $n \in (D^2/2, D^2] \subset [1, (D + 1)^2)$ belong to $S(D')$ and satisfy $2\tau((n - k)_{\le D'}) \le k + 2$ for all $1 \le k < n$ up to the subexponential divisor cutoff*
   \[
   D' \;:=\; \left\lfloor \exp\!\left(c_1 \sqrt{\frac{(\log D)\,\log\log\log D}{\log\log D}}\right)\right\rfloor.
   \]
2. *For arbitrarily large $D$, at least $D^{2 - o(1)}$ integers $n \in (D^2/3, D^2] \subset [1, (D + 1)^2)$ have **$n - 1$ genuinely prime**, belong to $S(D')$, and satisfy $2\tau((n - k)_{\le D'}) \le k + 2$ for all $1 \le k < n$ up to*
   \[
   D' \;:=\; \left\lfloor \exp\!\left(c_2\,\frac{(\log D)^{1/3} (\log\log\log D)^{1/3}}{(\log\log D)^{2/3}}\right)\right\rfloor.
   \]

*Proof.* For (1), set $X := D^2/2$ ($\log X = (2 - o(1)) L$) and $L' := c_1 \sqrt{\frac{L \log\log L}{\log L}}$ with $c_1 := \sqrt{3 / C}$. Then $\log L' = (\frac{1}{2} + o(1))\log L$ and $\log\log L' = (1 + o(1))\log\log L$, so $C\,\frac{L'^2 \log L'}{\log\log L'} = (\frac{3}{2} + o(1)) L < \log X$, and Theorem 1 applies directly. For (2), start from arbitrarily large good scales $D'$ in Corollary 1.1 with $\log X = C'\,\frac{L'^3 (\log L')^2}{\log\log L'}$, and set $D := \lceil \sqrt{2X} \rceil$; then $(X, 2X] \subset (D^2/3, D^2]$, $\log D = (\frac{1}{2} + o(1))\log X$, and inverting gives $L' = (c_2 + o(1))\,\frac{L^{1/3}(\log\log L)^{1/3}}{(\log L)^{2/3}}$. $\square$

**Proposition 1.3 (Exactness of the $\frac{L^2 \log L}{\log\log L}$ Barrier for Term-by-Term Bonferroni + Mark Expansion).** *In any transfer of $S(D)$ that expands an order-$r$ Bonferroni sieve ($r \asymp L$, dictated by the prefix violation mean $\mathbb{E}_*[Z] = \Theta(L)$ requiring $r > e\,\mathbb{E}_*[Z]$ to beat $\mathbb{P}_*(S(D)) \ge D^{-2\kappa - o(1)}$) term-by-term over $\binom{K}{r} = \exp(\Theta(L \log L))$ shift subsets and controls the active primes of each subset by subset-mark truncation, the maximum modulus must satisfy $\log q_{\max} = \Omega\bigl(\frac{L^2 \log L}{\log\log L}\bigr)$ even when restricted to the single top dyadic prime interval $(D^{1/2}, D]$.*

*Proof.* On $(D^{1/2}, D]$, $\sum_{D^{1/2} < p \le D} 1/p = \log 2 + o(1)$, so $r \asymp L$ shifts generate $Y_{\mathrm{top}}$ active primes in $(D^{1/2}, D]$ with Poisson-like mean $\mu_{\mathrm{top}} = (\log 2 + o(1)) r \asymp L$. To drive the upper tail $\mathbb{P}_*(Y_{\mathrm{top}} > b_{\mathrm{top}}) \approx (\frac{e\mu_{\mathrm{top}}}{b_{\mathrm{top}}})^{b_{\mathrm{top}}}$ below $\exp(-A L \log L)$ (as required to beat the $\exp(\Theta(L \log L))$ Bonferroni sum), one needs $b_{\mathrm{top}} \log(b_{\mathrm{top}} / (e\mu_{\mathrm{top}})) \ge A L \log L$, forcing $b_{\mathrm{top}} \ge (A - o(1))\frac{L \log L}{\log\log L}$. Every subset of $b_{\mathrm{top}}$ primes in $(D^{1/2}, D]$ has product $\ge D^{b_{\mathrm{top}}/2} = \exp\bigl(\Omega(\frac{L^2 \log L}{\log\log L})\bigr)$. $\square$

---

## 2. Why Fixed-$r$ Prime/Semiprime Hypotheses and Standard Named Conjectures Fail to Localize $S(D)$ into $[1, (D+1)^2)$

Before stating what *does* localize $S(D)$ into $[1, (D + 1)^2)$, we rule out tempting but insufficient distributional hypotheses.

**Proposition 2.1 (No Fixed-$r$ Prime/Semiprime Tuple Localization).** *Fix any integer $r \ge 1$ (in particular $r = 1$ primes or $r = 2$ semiprimes). Consider any construction attempting to localize $S(D)$ into $[1, (D + 1)^2)$ by prescribing $M \mid n$ ($\log M = o(\log D)$) and forcing the $y$-rough cofactors $u_k = (n - k)/g_k$ to satisfy $\Omega(u_k) \le r$ across an initial block $1 \le k \le k_1$. Even assuming exact asymptotic independence of the $k_1$ events $\Omega(u_k) \le r$, the expected count in $[1, (D + 1)^2)$ drops below $1$ as soon as*
\[
k_1 \;>\; \frac{2\log D}{\log\log D}\Bigl(1 + O_r\!\left(\frac{\log\log\log D}{\log\log D}\right)\Bigr).
\]
*Consequently, no fixed-$r$ prime/semiprime tuple hypothesis can cover the bulk violation window $k \asymp (\log D)^{2\log 2} = (\log D)^{1.3863\ldots}$ (nor the tail threshold $(\log D)^{\alpha} = (\log D)^{2.9882\ldots}$).*

*Proof.* By Sathe–Selberg on $y$-rough integers ($\Lambda = \log\log(D^2) - \log\log y - \gamma = \log L - O(\log\log L)$; see [`research/second/correlation/README.md`](../correlation/README.md) Theorem 1), for any fixed $r \ge 1$,
\[
\Pr_{\mathrm{SC}}\bigl(\Omega(u_k) \le r \;\big|\; P^-(u_k) > y\bigr)
= \sum_{j = 1}^r \bigl(1 + o(1)\bigr)\frac{e^{-\Lambda}\Lambda^j}{j!\,\Gamma(j/\Lambda)}
\;\ll_r\; \frac{(\log L)^r}{L}.
\]
Multiplying across $k_1$ shifts gives total survival probability $\le \exp\bigl(-k_1(\log L - r\log\log L - O_r(1))\bigr)$, which is $o(D^{-2})$ whenever $k_1 \ge \frac{(2 + \delta) L}{\log L}$. Meanwhile, the unconditioned mean number of violating shifts $k > \frac{3 L}{\log L}$ on $M \mid n$ remains $(2\kappa + o(1)) L \to \infty$ (concentrated at $k \asymp L^{2\log 2} \gg L/\log L$). $\square$

**Proposition 2.2 (Exact Audit of Established Named Hypotheses).**
1. **Generalized Riemann Hypothesis (GRH):** Yields primes in AP up to $q \le X^{1/2 - \varepsilon}$ (matching Bombieri–Vinogradov on average), does not overcome Selberg's parity barrier for the two-shift prefix, and does not localize $S(D)$ into $[1, (D + 1)^2)$.
2. **Elliott–Halberstam (EH, $\theta = 1 - \varepsilon$) and Generalized Elliott–Halberstam (GEH):**
   - *Positive reach on the protected 14-form subclasses:* By Polymath8b (2014, *Res. Math. Sci.* 1:12), Maynard–Tao's variational constant satisfies $M_{14} > M_5 > 2$. Hence **assuming EH ($\theta = 1 - \varepsilon$)**, Maynard–Tao proves unconditionally on each protected 14-form progression $n = R + M t$ of [`README.md`](README.md) that **at least two of the fourteen compulsory cofactors are simultaneously prime infinitely often** (and combining with Fan–Pollack gives $\gg_M X/(\log X)^{14}$ endpoints with $\ge 2$ compulsory primes, all remaining compulsory cofactors $X^{\delta}$-rough, and every far shift $k > H_b$ passing).
   - *Sharp limits:* By [`README.md`](README.md) Theorem 4, $M_{14} \le 3.612704 < 4$ prevents EH from forcing **three** compulsory primes via Maynard–Tao (needing $M_{14} > 4/\theta = 4$); Chen switching for the two-shift prefix $\{1, 2\}$ still cancels identically ($\Delta_{\mathrm{SG}}(\alpha_0; 1) \equiv 0$ on $[\frac{1}{4}, \frac{1}{2}]$); and EH gives no control over $K = L^3$ bulk shifts in $[1, (D + 1)^2)$.
3. **Fixed-$k$ Dickson's Conjecture / Schinzel's Hypothesis H / Chowla's Conjecture:** Control any fixed finite tuple of shifts, but cannot localize into $[1, (D + 1)^2)$ because the bulk violation window $k \le L^\alpha$ grows with $D$.
4. **Global Fourier / square-root cancellation in $\mathbb{Z}/P_D\mathbb{Z}$:** Writing $\mathbf{1}_{S(D) \cap [1, N]}$ ($N = (D + 1)^2$) via finite Fourier analysis modulo $P_D = e^{(1+o(1))D}$ gives main term $\delta_D N$ ($\delta_D := |S(D)|/P_D$) and error $\frac{1}{P_D}\sum_{1 \le |h| < P_D} \widehat{\mathbf{1}_{S(D)}}(h)\widehat{\mathbf{1}_{[1, N]}}(-h)$. Even assuming **square-root cancellation** $|\widehat{\mathbf{1}_{S(D)}}(h)| \le \sqrt{|S(D)|}$, the error bound is $\sqrt{\delta_D P_D} \log P_D \approx e^{D/2} \gg D^2 \ge \delta_D N$. Thus no global Fourier bound in $\mathbb{Z}/P_D\mathbb{Z}$ can localize $S(D)$ into $[1, (D + 1)^2)$.

---

## 3. Unconditional Fixed-$D$ Arithmetic Marginals for $C_D$ and Conditional Localization into $[1, (D + 1)^2)$

To localize into $[1, (D + 1)^2)$ under a **non-tautological** distributional hypothesis — and to separate genuine #647 witnesses (variable scale $d = \lfloor \sqrt{n} \rfloor$) from the **fixed-$D$** periodic set $S(D)$ — we anchor the entire analysis on [`research/second/arithmetic-mean.md`](../arithmetic-mean.md).

For large $D \ge 1024$, write $L := \log D$ and choose $W$ to satisfy $W^2 + W = 2L$ exactly:
\[
W \;:=\; \frac{\sqrt{8L + 1} - 1}{2} \;=\; \sqrt{2L} - \frac{1}{2} + O(L^{-1/2}), \qquad
X_0 \;:=\; D^2 e^{-W}, \qquad
L_0 \;:=\; \log X_0 \;=\; 2L - W \;=\; W^2.
\]
Then $(X_0, X_0 e^W] = (X_0, D^2] \subset [1, (D + 1)^2)$ **and** $W = \sqrt{\log X_0}$ matches [`arithmetic-mean.md`](../arithmetic-mean.md) line 3 identically. Let $\mathcal{P}$, $M = \prod_{p \in \mathcal{P}} p^{b_p}$, $y := \lfloor L_0 / (\log L_0)^4 \rfloor$, $K := \lfloor L_0^{3.1} \rfloor$, and $v := \varphi(M)/M \sim e^{-\gamma}/\log y$ be the Landau–Page-omitted modulus and parameters of [`arithmetic-mean.md`](../arithmetic-mean.md) at scale $X = X_0$ ($\log M = (4 + o(1))y = o(L)$), and let $\mu_M$ be the normalized harmonic probability measure on $\{n \in (X_0, D^2] : M \mid n\}$:
\[
\mu_M(E) := \frac{1}{W_M}\sum_{\substack{X_0 < n \le D^2 \\ M \mid n}} \frac{M}{n}\,\mathbf{1}_E(n), \qquad
W_M := \sum_{\substack{X_0 < n \le D^2 \\ M \mid n}} \frac{M}{n} = \bigl(1 + O(M/X_0)\bigr) W.
\]
For $1 \le k \le K$, write $g_k := \prod_{p \in \mathcal{P}} p^{v_p(k)}$, $q_k := M / g_k$, and $u := (n - k)/g_k$ (so $(u, M) = 1$, $u \equiv -k/g_k \pmod{q_k}$, and $\tau(n - k) = \tau(g_k)\tau(u)$).

### 3.1 Variable-$d$ Conditional Localization via $\tau$ (Theorem 3A)

For each $k \ge 1$, let $E_k := \{n \in (X_0, D^2] : \tau(n - k) \le k + 2\}$.

**Lemma 3.1 (Unconditional Product of Actual $\tau$-Marginals inside $[1, (D + 1)^2)$).** *Unconditionally, as $D \to \infty$,*
\[
\prod_{k = 1}^K \mu_M(E_k) \;=\; D^{-2\kappa - o(1)} \;=\; D^{-1.48200317\ldots - o(1)} \;\gg\; D^{-2}.
\tag{5}
\]

*Proof.* Set $H_0 := \lfloor L_0^{0.85} \rfloor$.
- For $1 \le k \le H_0$: whenever $u = (n - k)/g_k$ is prime, $u > (X_0 - H_0)/H_0 > y$ is coprime to any omitted Landau–Page prime $p_0 \le y$, so $\tau(n - k) = 2\tau(g_k) \le 2\tau(k) \le k + 2$ and $n \in E_k$. Applying [`arithmetic-mean.md`](../arithmetic-mean.md) Eq. (2) with $F(t) = \mathbf{1}_{t = 2}$ on dyadic intervals gives $\mu_M(E_k) \ge \mu_M(u \text{ prime}) = (1 + o(1))/(v L_0) \gg (\log y)/L_0$, so $\sum_{k=1}^{H_0} -\log \mu_M(E_k) = O(H_0 \log L_0) = o(L)$.
- For $H_0 < k \le K$: apply [`arithmetic-mean.md`](../arithmetic-mean.md) Eq. (2) first to the $[0, 1]$-valued indicator $\mathbf{1}_{\tau(g_k)\tau(u) > k + 2}$, and then Markov at $s = 1/5$ together with Shiu's bound $\frac{1}{v W}\sum_{u \in U_+,\,(u, M) = 1} \frac{\tau(u)^s}{u} \ll_s (L_0/\log y)^{2^s - 1}$ ([`arithmetic-mean.md`](../arithmetic-mean.md) line 66, where $U_+ := (X_0/(2K), D^2]$). This gives
  \[
  \mu_M(E_k^c) \;\ll\; \left(\frac{\tau(g_k)}{k + 2}\right)^{1/5}\left(\frac{L_0}{\log y}\right)^{2^{1/5} - 1} + O(L_0^{-10})
  \;\ll\; L_0^{-0.85/5 + o(1)} \cdot L_0^{0.1487} \;=\; O\!\bigl(L_0^{-0.02}\bigr) \;=\; o(1)
  \]
  uniformly in $k \in (H_0, K]$. Hence $-\log \mu_M(E_k) = (1 + o(1))\mu_M(E_k^c)$ uniformly, and summing via [`arithmetic-mean.md`](../arithmetic-mean.md) Eq. (1) ($\sum_{k=1}^K \mu_M(E_k^c) = (\kappa + o(1)) L_0$, with $\sum_{k=1}^{H_0} \mu_M(E_k^c) \le H_0 = o(L_0)$) yields $\sum_{k=1}^K -\log \mu_M(E_k) = (\kappa + o(1)) L_0 = (2\kappa + o(1)) L$. $\square$

> **Hypothesis (A-FKG) — Arithmetic Harris Lower-Tail Correlation & Conditional Tail Stability for $\tau$.**
> On $(X_0, D^2] \cap \{M \mid n\}$, there exist a fixed constant $\delta_{\mathrm{corr}} < 2 - 2\kappa = \mathbf{0.5179968\ldots}$ and some $s > 1$ such that for all sufficiently large $D$:
> 1. $\displaystyle \mu_M\!\left(\bigcap_{k = 1}^K E_k\right) \;\ge\; D^{-\delta_{\mathrm{corr}} - o(1)} \prod_{k = 1}^K \mu_M(E_k)$.
> 2. $\displaystyle \mathbb{E}_{\mu_M}\!\left[\sum_{K < k < n} \frac{\tau(n - k)^s}{(k + 2)^s} \;\Bigg|\; \bigcap_{j = 1}^K E_j\right] \;\le\; \frac{1}{2}$.

*(Note: A **Uniform Hardy–Littlewood–Sathe–Selberg Conjecture for $y$-Rough $P_{r_k}$-Tuples** asserting $\mu_M(\bigcap_{k=1}^K \{\Omega(u_k) \le r_k\}) \ge D^{-\delta_{\mathrm{corr}}} \prod_{k=1}^K \mu_M(\Omega(u_k) \le r_k)$ with $r_k := \lfloor \log_2((k + 2)/\tau(g_k)) \rfloor$ together with (2) implies Hypothesis (A-FKG), since $\Omega(u_k) \le r_k \implies \tau(n - k) \le k + 2$ and $\prod_{k=1}^K \Pr_{\mathrm{SC}}(\Omega(u_k) \le r_k) = D^{-2\kappa - o(1)}$ by [`correlation/README.md`](../correlation/README.md) Theorem 1.)*

**Theorem 3A (Conditional Variable-$d$ Localization via $\tau$).** *Assume Hypothesis (A-FKG). Then for every sufficiently large $D$, the interval $(X_0, D^2] = (D^2 e^{-W}, D^2]$ contains at least*
\[
D^{\,2 - 2\kappa - \delta_{\mathrm{corr}} - o(1)} \;\longrightarrow\; +\infty
\]
*genuine witnesses $n$ to Erdős–Selfridge #647. Each such witness satisfies $n \in S(d)$ at the **variable** scale $d := \lfloor \sqrt{n} \rfloor \in [D e^{-W/2} - 1,\, D]$ (so $s(d) < (d + 1)^2$ for infinitely many unbounded $d$).*

*Proof.* Set $E_{\mathrm{pre}} := \bigcap_{k = 1}^K E_k$ and $E_{\mathrm{all}} := E_{\mathrm{pre}} \cap \bigcap_{K < k < n} E_k$. By Markov's inequality on (A-FKG)(2), $\mu_M(E_{\mathrm{all}}^c \mid E_{\mathrm{pre}}) \le \frac{1}{2}$, so $\mu_M(E_{\mathrm{all}}) \ge \frac{1}{2}\mu_M(E_{\mathrm{pre}}) \ge D^{-2\kappa - \delta_{\mathrm{corr}} - o(1)}$ by (A-FKG)(1) and Lemma 3.1. Since $M/n \le M/X_0$ on $(X_0, D^2]$,
\[
|E_{\mathrm{all}}| \;\ge\; \frac{W_M X_0}{M}\,\mu_M(E_{\mathrm{all}})
= \frac{(1 + o(1)) W D^2 e^{-W}}{M}\, D^{-2\kappa - \delta_{\mathrm{corr}} - o(1)}
= D^{\,2 - 2\kappa - \delta_{\mathrm{corr}} - o(1)}.
\]
Every $n \in E_{\mathrm{all}}$ satisfies $n > X_0 > 24$ and $\tau(n - k) \le k + 2$ for all $1 \le k < n$, so $n$ is a genuine #647 witness. Putting $d := \lfloor \sqrt{n} \rfloor \ge 1024$ gives $d^2 \le n < (d + 1)^2$, whence $n \in S(d)$ by [`full-divisor-period.md`](../full-divisor-period.md) Eq. (1). *(Conditional theorem only.)* $\square$

**Why Theorem 3A does not automatically give $n \in S(D)$ at fixed $D$.** When $n \in (X_0, D^2)$ lies strictly below $D^2$, every shift $m = n - k$ satisfies the **exact central-divisor identity**
\[
C_D(m) \;=\; \tau(m) + \Delta_D(m), \qquad \Delta_D(m) \;:=\; \#\left\{d \mid m : \frac{m}{D} \le d \le D\right\} \;\in\; \bigl[0,\, \tau(m)\bigr]
\tag{6}
\]
(since $m < D^2$ makes $\mathbf{1}_{m \equiv D^2 \bmod P_D} = 0$, every divisor pair $\{d, m/d\}$ with $d < m/D$ contributes $2$ to both $2 B_D(m)$ and $\tau(m)$, while every divisor $d \in [m/D, D]$ has both $d \le D$ and $m/d \le D$ and therefore contributes an extra $+1$ to $2 B_D(m) - \tau(m)$). Consequently $\tau(n - k) \le k + 2$ does **not** imply $C_D(n - k) \le k + 2$ whenever $\Delta_D(n - k) > 0$. To recover $n \in S(D) \cap (X_0, D^2]$ at **fixed** $D$, we next prove the arithmetic marginals directly for $C_D$ itself.

---

### 3.2 Unconditional Fixed-$D$ Arithmetic Marginals for $C_D$ (Lemma 3.2 & Proposition 3.3)

**Lemma 3.2 (Unconditional Elementary First Moment of the Central-Divisor Excess $\Delta_D$).** *Uniformly for all $1 \le k \le K$,*
\[
\mathbb{E}_{\mu_M}\bigl[\Delta_D(n - k)\bigr] \;\le\; \left(\frac{1}{2} + O\bigl(D^{-1/2}\bigr)\right) \tau(g_k)\, v\, W.
\tag{7}
\]
*(Compare with $\mathbb{E}_{\mu_M}[\tau(n - k)] \sim 2\tau(g_k) v L$: the central-divisor excess has relative mean $W/(4L) = O(L^{-1/2}) = o(1)$, because the central condition $m/D \le d \le D$ collapses the hyperbola strip of area $2 L W$ to a triangle of area $\frac{1}{2} W^2$.)*

*Proof.* Write $n - k = g_k u$ with $(u, M) = 1$, $u \equiv -k/g_k \pmod{q_k}$, and $M/n = (q_k/u)(1 + O(K/X_0))$. Every divisor $d \mid g_k u$ factors uniquely as $d = a b$ with $a \mid g_k$ and $b \mid u$; put $c := u / b$, so $(b, M) = (c, M) = 1$. The central-divisor inequalities $g_k b c / D \le a b \le D$ are equivalent to
\[
b \;\le\; \frac{D}{a} \qquad \text{and} \qquad c \;\le\; \frac{a D}{g_k}.
\]
Combined with $(X_0 - k)/g_k < b c \le (D^2 - k)/g_k$, any contributing pair $(b, c)$ must satisfy
\[
B_1(a) \;:=\; \frac{X_0 - k}{a D} \;<\; b \;\le\; \frac{D}{a} \;=:\; B_2(a), \qquad
C_1(b) \;:=\; \frac{X_0 - k}{g_k b} \;<\; c \;\le\; \min\!\left(\frac{D^2 - k}{g_k b},\; \frac{a D}{g_k}\right) \;=:\; C_2(b),
\]
and $c \equiv -b^{-1}(k/g_k) \pmod{q_k}$ (automatically coprime to $M$ since $(b, M) = 1$ and $\operatorname{rad}(q_k) = \operatorname{rad}(M)$). Notice that $C_1(b) \ge \frac{a(X_0 - k)}{g_k D} \ge \frac{D e^{-W}}{2 K} = D^{1 - o(1)} \gg q_k^{100}$ and $\log\frac{C_2(b)}{C_1(b)} \le \log\frac{a b}{D e^{-W} - k/D} = \log\frac{b}{B_1(a)}$. By Euler–Maclaurin on the single progression $c \equiv r \pmod{q_k}$,
\[
\sum_{\substack{C_1(b) < c \le C_2(b) \\ c \equiv r \bmod q_k}} \frac{q_k}{c}
\;=\; \log\frac{C_2(b)}{C_1(b)} + O\!\left(\frac{q_k}{C_1(b)}\right)
\;\le\; \log\frac{b}{B_1(a)} + O\!\left(\frac{M K}{D e^{-W}}\right).
\]
Next sum $\frac{1}{b}\log\frac{b}{B_1(a)}$ over $b \in (B_1(a), B_2(a)]$ with $(b, M) = 1$. By Möbius inversion, $S_M(t) := \#\{1 \le b \le t : (b, M) = 1\} = v t + E(t)$ with $|E(t)| \le 2^{\pi(y)} = D^{o(1)}$. Put $\phi(t) := \frac{1}{t}\log\frac{t}{B_1(a)}$ on $[B_1(a), B_2(a)]$; note $\log\frac{B_2(a)}{B_1(a)} = W + O(K/X_0)$, $B_1(a) \ge \frac{D e^{-W}}{2 K} = D^{1 - o(1)}$, and $|\phi'(t)| \le (W + 1)/t^2$. Integration by parts gives
\[
\sum_{\substack{B_1(a) < b \le B_2(a) \\ (b, M) = 1}} \frac{1}{b}\log\frac{b}{B_1(a)}
= v \int_{B_1(a)}^{B_2(a)} \frac{\log(t/B_1(a))}{t}\,dt + \Bigl[\phi(t) E(t)\Bigr]_{B_1(a)}^{B_2(a)} - \int_{B_1(a)}^{B_2(a)} E(t)\phi'(t)\,dt
= \frac{1}{2} v W^2 + O\bigl(D^{-1 + o(1)}\bigr).
\]
The $O(M K / (D e^{-W}))$ error summed against $1/b$ adds $O(W M K / (D e^{-W})) = O(D^{-1 + o(1)})$. Summing over all $\tau(g_k)$ divisors $a \mid g_k$ and dividing by $W_M = (1 + O(M/X_0)) W$ yields (7). $\square$

**Proposition 3.3 (Unconditional Fixed-$D$ Arithmetic Marginals for $C_D$ with Quantified Power-Saving Error).** *Let $E_k^{(D)} := \{n \in (X_0, D^2] : C_D(n - k) \le k + 2\}$. Then unconditionally, as $D \to \infty$,*
\[
0 \;\le\; \sum_{k = 1}^K \Bigl[\mu_M\bigl((E_k^{(D)})^c\bigr) - \mu_M\bigl(E_k^c\bigr)\Bigr]
\;\ll\; L^{3/4}\,(\log L)^2,
\tag{8}
\]
*and consequently*
\[
\prod_{k = 1}^K \mu_M\bigl(E_k^{(D)}\bigr) \;=\; D^{-2\kappa - o(1)} \;=\; D^{-1.48200317\ldots - o(1)} \;\gg\; D^{-2}.
\tag{9}
\]

*Proof.* By (6), $E_k^{(D)} \subseteq E_k$, so the left-hand side of (8) is nonnegative and equals $\sum_{k=1}^K \mu_M(O_k)$, where $O_k := \{\tau(n - k) \le k + 2 < \tau(n - k) + \Delta_D(n - k)\}$. Fix
\[
\eta \;:=\; \frac{\sqrt{W}}{\sqrt{L}\,\log L} \;\sim\; \frac{2^{1/4}}{L^{1/4}\,\log L}.
\]
Split $O_k \subseteq O_k^{(1)} \cup O_k^{(2)}$ according to whether $\Delta_D(n - k) \le \eta\tau(n - k)$ or $\Delta_D(n - k) > \eta\tau(n - k)$:
- $O_k^{(1)} := \bigl\{\tau(n - k) \le k + 2 < (1 + \eta)\tau(n - k)\bigr\}$;
- $O_k^{(2)} := \bigl\{\Delta_D(n - k) > \frac{\eta}{2}(k + 2)\bigr\}$ (valid because $\Delta_D \le \tau$ on $O_k$ implies $k + 2 < 2\tau$, so $\Delta_D > \eta\tau > \frac{\eta}{2}(k + 2)$).

**Bound on Case 2 ($\sum_{k=1}^K \mu_M(O_k^{(2)})$).** By Markov's inequality and Lemma 3.2,
\[
\sum_{k = 1}^K \mu_M\bigl(O_k^{(2)}\bigr)
\;\le\; \sum_{k = 1}^K \frac{2}{\eta(k + 2)}\,\mathbb{E}_{\mu_M}\bigl[\Delta_D(n - k)\bigr]
\;\ll\; \frac{v W}{\eta} \sum_{k = 1}^K \frac{\tau(g_k)}{k + 2}
\;\ll\; \frac{W \log L}{\eta}
\;=\; \sqrt{L W}\,(\log L)^2
\;\ll\; L^{3/4}\,(\log L)^2,
\]
using $v \asymp (\log L)^{-1}$ and $\sum_{k \le K} \tau(g_k)/k \le \sum_{k \le K} \tau(k)/k \ll (\log L)^2$.

**Bound on Case 1 ($\sum_{k=1}^K \mu_M(O_k^{(1)})$).** Since $O_k^{(1)}$ depends only on $\tau(u)$ through the $[0, 1]$-valued indicator $\mathbf{1}_{\tau(g_k)\tau(u) \le k + 2 < (1 + \eta)\tau(g_k)\tau(u)}$, applying [`arithmetic-mean.md`](../arithmetic-mean.md) Eqs. (2)–(3) with $A = 10$ gives
\[
\sum_{k = 1}^K \mu_M\bigl(O_k^{(1)}\bigr)
\;\le\; \frac{1 + o(1)}{v W} \sum_{\substack{u \in U_+ \\ (u, M) = 1}} \frac{\delta_{\mathcal{P},\,\eta}(\tau(u))}{u} + O(L^{-5}),
\]
where $U_+ = (X_0/(2K), D^2]$ and $\delta_{\mathcal{P},\,\eta}(T) := f_{\mathcal{P}}((1 + \eta)T) - f_{\mathcal{P}}(T) = \#\{1 \le k \le K : \tau(g_k) T \le k + 2 < (1 + \eta)\tau(g_k) T\}$.

1. *Outside the tilted band $T = \tau(u) \in [y^{0.6},\, y^{2.3}]$:* We have $\delta_{\mathcal{P},\,\eta}(T) \le f_{\mathcal{P}}(2T) \ll T (\log L)^2$ ([`arithmetic-mean.md`](../arithmetic-mean.md) line 83). By Shiu's theorem on dyadic intervals of $U_+$ ([`arithmetic-mean.md`](../arithmetic-mean.md) line 66), $\frac{1}{v W}\sum_{u \in U_+,\,(u, M) = 1} \frac{\tau(u)^s}{u} \ll_s (L_0/\log y)^{2^s - 1}$ for every fixed $s > 0$. By Markov:
   - for $T > y^{2.3}$ at $s = 1 + t_u$ with $t_u = 3/4$: contribution is $\ll (\log L)^2 y^{-2.3(3/4)} L^{2^{7/4} - 1} = L^{2^{7/4} - 1 - 1.725 + o(1)} = L^{0.6386 + o(1)} \ll L^{0.65}$;
   - for $T < y^{0.6}$ at $s = 1 - t_l$ with $t_l = 0.9$: contribution is $\ll (\log L)^2 y^{0.6(0.9)} L^{2^{0.1} - 1} = L^{2^{0.1} - 1 + 0.54 + o(1)} = L^{0.6118 + o(1)} \ll L^{0.62}$.
2. *Inside the tilted band $T \in [y^{0.6},\, y^{2.3}]$:* Set $M_1 := \lfloor L^{0.15} \rfloor$ and decompose by $t := \tau(g_k)$:
   \[
   \delta_{\mathcal{P},\,\eta}(T)
   \;\le\; \sum_{t = 1}^{M_1} \#\bigl\{k \in [t T - 2,\, (1 + \eta) t T - 2) : \tau(g_k) = t\bigr\}
   \;+\; \#\bigl\{k \ge 1 : \tau(k) > M_1,\;\; k < 2 T \tau(k)\bigr\}.
   \]
   - For the large-$t$ tail ($\tau(k) > M_1$, $k < 2 T \tau(k)$), split at $k = 4 T L^2$: terms with $k > 4 T L^2$ contribute at most $\sum_{k > 4 T L^2} 4 T^2 \tau(k)^2 / k^2 \ll T (\log L)^3 / L^2$, while terms with $1 \le k \le 4 T L^2$ satisfy $1 < \frac{2 T \tau(k)}{k}(\frac{\tau(k)}{M_1})^3$, contributing at most $\frac{2 T}{M_1^3}\sum_{k \le 4 T L^2} \frac{\tau(k)^4}{k} \ll T M_1^{-3}(\log L)^{16} \ll T L^{-0.4}$.
   - For each $1 \le t \le M_1$, put $x := (1 + \eta) t T - 2$ and $Y := \eta t T$. Since $T \ge y^{0.6} = L^{0.6 - o(1)}$ and $\eta \ge L^{-0.26}$ for large $D$, we have $Y / x \ge \frac{1}{2}\eta \ge L^{-0.26} \ge x^{-0.45}$, so $Y \ge x^{0.55} > x^{1/3}$ uniformly across $T \in [y^{0.6}, y^{2.3}]$ and $1 \le t \le M_1$. Applying Shiu's Theorem 1 (modulus $1$, $\beta = 1/3$) to $\tau(k)^2$ gives
     \[
     \#\bigl\{k \in [t T - 2,\, (1 + \eta) t T - 2) : \tau(g_k) = t\bigr\}
     \;\le\; \frac{1}{t^2}\sum_{x - Y < k \le x} \tau(k)^2
     \;\ll\; \frac{1}{t^2}\cdot \eta t T (\log x)^3
     \;\ll\; \frac{\eta T (\log L)^3}{t}.
     \]
     Summing over $1 \le t \le M_1$ gives $\ll \eta T (\log L)^4$.

   Averaging $\bigl(\eta(\log L)^4 + L^{-0.4}\bigr) \tau(u)$ against $\frac{1}{v W}\sum_{u \in U_+,\,(u, M) = 1} \frac{\tau(u)}{u} = (1 + o(1)) v L \asymp L / \log L$ ([`arithmetic-mean.md`](../arithmetic-mean.md) Eq. (4)) bounds the band contribution by
   \[
   O\bigl(\eta L (\log L)^3 + L^{0.6}\bigr) \;=\; O\bigl(\sqrt{L W}\,(\log L)^2 + L^{0.6}\bigr) \;=\; O\bigl(L^{3/4}\,(\log L)^2\bigr).
   \]

Combining Case 1 and Case 2 proves (8).

**Proof of (9).** Again set $H_0 := \lfloor L_0^{0.85} \rfloor$.
- For $1 \le k \le H_0$: whenever $u = (n - k)/g_k$ is prime, every divisor $d \mid g_k u$ is either $d = a \mid g_k \le H_0 < (X_0 - H_0)/D \le (n - k)/D$, or $d = a u \ge u \ge (X_0 - H_0)/H_0 > D$. Thus **$\Delta_D(n - k) = 0$ identically** whenever $u$ is prime, giving $C_D(n - k) = \tau(n - k) = 2\tau(g_k) \le k + 2$ and $\mu_M(E_k^{(D)}) \ge \mu_M(u \text{ prime}) \gg (\log y)/L_0$. Hence $\sum_{k = 1}^{H_0} -\log \mu_M(E_k^{(D)}) = O(H_0 \log L_0) = o(L)$.
- For $H_0 < k \le K$: since $C_D(n - k) \le 2\tau(n - k) = 2\tau(g_k)\tau(u)$, transferring $\mathbf{1}_{2\tau(g_k)\tau(u) > k + 2}$ via [`arithmetic-mean.md`](../arithmetic-mean.md) Eq. (2) and applying Markov at $s = 1/5$ with Shiu gives $\mu_M((E_k^{(D)})^c) \ll L_0^{-0.02} = o(1)$ uniformly in $k$. Therefore $-\log \mu_M(E_k^{(D)}) = (1 + o(1))\mu_M((E_k^{(D)})^c)$ uniformly on $(H_0, K]$. Summing and applying (8) together with [`arithmetic-mean.md`](../arithmetic-mean.md) Eq. (1) yields
  \[
  \sum_{k = 1}^K -\log \mu_M\bigl(E_k^{(D)}\bigr)
  = O(H_0 \log L_0) + \bigl(1 + o(1)\bigr)\left[\sum_{k = H_0 + 1}^K \mu_M(E_k^c) + O\bigl(L^{3/4}(\log L)^2\bigr)\right]
  = \bigl(2\kappa + o(1)\bigr) L,
  \]
  which is (9). $\square$

---

### 3.3 Recovered Fixed-$D$ Conditional Localization of $S(D)$ (Theorem 3B)

Because Proposition 3.3 establishes the exact unconditional marginal product directly for $C_D$, we can formulate the arithmetic correlation hypothesis directly on the fixed-$D$ events $E_k^{(D)} = \{C_D(n - k) \le k + 2\}$:

> **Hypothesis (A-FKG-$D$) — Fixed-$D$ Arithmetic Harris Lower-Tail Correlation & Prefix–Tail Stability for $C_D$.**
> On $(X_0, D^2] \cap \{M \mid n\}$, there exist a fixed constant $\delta_{\mathrm{corr}} < 2 - 2\kappa = \mathbf{0.5179968\ldots}$ and some $s > 1$ such that for all sufficiently large $D$:
> 1. *(Weak fixed-$D$ arithmetic Harris / FKG lower bound)* $\displaystyle \mu_M\!\left(\bigcap_{k = 1}^K E_k^{(D)}\right) \;\ge\; D^{-\delta_{\mathrm{corr}} - o(1)} \prod_{k = 1}^K \mu_M\bigl(E_k^{(D)}\bigr)$.
> 2. *(Conditional tail-moment stability up to $2D - 3$)* $\displaystyle \mathbb{E}_{\mu_M}\!\left[\sum_{k = K + 1}^{2D - 3} \frac{\bigl(2\tau(n - k)\bigr)^s}{(k + 2)^s} \;\Bigg|\; \bigcap_{j = 1}^K E_j^{(D)}\right] \;\le\; \frac{1}{2}$.

*(Note that (2) uses the fixed upper cutoff $2D - 3$ rather than $n$, and permits the conditional tail $s$-th moment to inflate by a factor up to $\approx L^{0.12}$ above its unconditional bound $O(L^{2^s - 1} K^{1 - s + o(1)}) = o(1)$ from [`tail.md`](../../dialectic/tail.md) Eq. (1).)*

**Theorem 3B (Recovered Fixed-$D$ Conditional Localization of $S(D)$ into $[1, (D + 1)^2)$).** *Assume Hypothesis (A-FKG-$D$). Then for **every** sufficiently large fixed $D$, the fixed-$D$ set $S(D) \cap (X_0, D^2] \subset [1, (D + 1)^2)$ contains at least*
\[
D^{\,2 - 2\kappa - \delta_{\mathrm{corr}} - o(1)} \;\longrightarrow\; +\infty
\]
*integers, every one of which is a genuine witness to Erdős–Selfridge #647. In particular, $s(D) \le D^2 < (D + 1)^2$ for every sufficiently large fixed $D$.*

*Proof.* Put $E_{\mathrm{pre}}^{(D)} := \bigcap_{k = 1}^K E_k^{(D)}$ and $E_{\mathrm{all}}^{(D)} := \bigcap_{k = 1}^{2D - 3} E_k^{(D)}$. For every $n \in (X_0, D^2]$ and every $k \in (K, 2D - 3]$, we have $0 < n - k < D^2$ (since $X_0 = D^2 e^{-W} \gg 2D$), so (6) gives $C_D(n - k) = \tau(n - k) + \Delta_D(n - k) \le 2\tau(n - k)$. By Markov's inequality on (A-FKG-$D$)(2),
\[
\mu_M\!\left((E_{\mathrm{all}}^{(D)})^c \;\Big|\; E_{\mathrm{pre}}^{(D)}\right)
\;\le\; \mathbb{E}_{\mu_M}\!\left[\sum_{k = K + 1}^{2D - 3} \mathbf{1}_{C_D(n - k) > k + 2} \;\Bigg|\; E_{\mathrm{pre}}^{(D)}\right]
\;\le\; \mathbb{E}_{\mu_M}\!\left[\sum_{k = K + 1}^{2D - 3} \frac{\bigl(2\tau(n - k)\bigr)^s}{(k + 2)^s} \;\Bigg|\; E_{\mathrm{pre}}^{(D)}\right]
\;\le\; \frac{1}{2}.
\]
Thus $\mu_M(E_{\mathrm{all}}^{(D)}) \ge \frac{1}{2}\mu_M(E_{\mathrm{pre}}^{(D)}) \ge D^{-2\kappa - \delta_{\mathrm{corr}} - o(1)}$ by (A-FKG-$D$)(1) and Proposition 3.3 Eq. (9). Converting harmonic measure to cardinality via $M/n \le M/X_0$ yields
\[
\bigl|E_{\mathrm{all}}^{(D)}\bigr| \;\ge\; \frac{W_M X_0}{M}\,\mu_M\bigl(E_{\mathrm{all}}^{(D)}\bigr) \;=\; D^{\,2 - 2\kappa - \delta_{\mathrm{corr}} - o(1)}.
\]
For every $n \in E_{\mathrm{all}}^{(D)}$ and every integer $k \ge 2D - 2$ (including $k \ge n$), we have $C_D(n - k) \le 2 B_D(n - k) \le 2 D \le k + 2$ identically. Hence $E_{\mathrm{all}}^{(D)} \subseteq S(D) \cap (X_0, D^2] \subset S(D) \cap [1, (D + 1)^2)$, and every element of $S(D) \cap [1, (D + 1)^2)$ is a genuine #647 witness by [`full-divisor-period.md`](../full-divisor-period.md) Eq. (1). *(Conditional theorem only; Hypothesis (A-FKG-$D$) is far beyond current unconditional methods.)* $\square$

---

## 4. Concrete First Unresolved Estimates

Theorem 1 ($s(D) \le \exp(C \frac{L^2 \log L}{\log\log L})$), Proposition 1.3, and Theorems 3A–3B ($s(D) \le D^2 < (D + 1)^2$ conditionally) isolate **two distinct unresolved analytic walls**:

### 4.1 First Unresolved Estimate for Unconditional Polynomial Height $s(D) \le D^C$ (No Parity Barrier!)

At polynomial height $X = D^C$ for any fixed $C > 2$, **$n \in S(D)$ does not require primality at any shift** ($B_D(n - 1) = 1$ only requires $n - 1 \in P_{\lfloor C \rfloor}(X^{1/C})$, and all 14 compulsory rough cofactors can already be forced unconditionally at $C > \beta_{14} = 44.821$ via [`README.md`](README.md) Theorem 3). Thus **Selberg's parity barrier does not enter polynomial-height localization of $S(D)$**.

By Proposition 1.3, the exact barrier stopping Theorem 1 at $X = \exp\bigl(C \frac{L^2 \log L}{\log\log L}\bigr)$ is the **Bonferroni–CRT modulus wall**: given the proved full-period lower bound $\mathbb{P}_*(S(D)) \ge D^{-2\kappa - o(1)}$ ([`full-divisor-period.md`](../full-divisor-period.md) Eq. (2)), any Bonferroni truncation $r$ with remainder $o(D^{-2\kappa})$ requires $r \asymp L = \log D$, and expanding $r$ simultaneous shift-violation events $I_{k_1}(n) \cdots I_{k_r}(n)$ term-by-term forces moduli $\exp\bigl(\Omega(L^2 \log L / \log\log L)\bigr) \gg X$.

Therefore, the **concrete first unresolved estimate** — already needed even to break the exponent-$2$ wall to $X = \exp(L^{2 - \delta})$, and necessary for any polynomial-height bound $X = D^C$ — is non-trivial **cancellation across moduli $q > X$ in the order-$r$ shifted $D$-divisor factorial moment** at $r = \lfloor c \log D \rfloor$:
\[
\sum_{1 \le k_1 < \dots < k_r \le K} \left(\frac{M}{X}\sum_{\substack{X < n \le 2X \\ M \mid n}} \prod_{j = 1}^r I_{k_j}(n) \;-\; \mathbb{P}_*\!\left(\bigcap_{j = 1}^r \{I_{k_j} = 1\}\right)\right) \;=\; o\!\left(D^{-2\kappa}\right)
\tag{UE-1}
\]
for $I_k(n) := \mathbf{1}\{2 B_D(n - k) > k + 2\}$, $K = \lfloor L^4 \rfloor$, $r = \lfloor c \log D \rfloor$ ($c > 2 e \cdot 2\kappa \approx 8.06$), and $X = D^C$ (or even $X = \exp(L^{2 - \delta})$). Equivalently, avoiding Bonferroni altogether, one needs a **non-trivial exponential lower-tail transfer** on $Z_D(n) := \sum_{k = 1}^K I_k(n)$ at polynomial height $X = D^C$ ($C > 2$, $\beta < C$):
\[
\mathbb{P}_{X, M}\bigl(Z_D(n) = 0\bigr) \;\ge\; D^{-\beta - o(1)},
\]
for which even the **unconditional** upper bound from `obstruction.md` Theorem 1 / `correlation/README.md` Theorem 2 only reaches $\exp(-c\sqrt{L/\log L})$ (still far from the $D^{-\beta}$ scale).

### 4.2 First Unresolved Estimate at the Witness Scale $X = (D + 1)^2$ ($C = 2$)

At $C = 2$ ($X_0 = D^2 e^{-W}$), **both** the parity barrier and high-order correlation enter simultaneously:
1. **First finite-order unresolved estimate ($r = 2$, two-shift prefix on a growing progression):** Proving even for shifts $k \in \{1, 2\}$ alone that
   \[
   \#\Bigl\{n \in \bigl(D^2 e^{-W},\, D^2\bigr] : M \mid n,\;\; B_D(n - 1) = 1,\;\; B_D(n - 2) = 2\Bigr\} \;>\; 0
   \tag{UE-2}
   \]
   for arbitrarily large $D$ (equivalently, locating a Sophie Germain prime $p = n - 1 \in (D^2 e^{-W}, D^2]$ in $p \equiv -1 \pmod M$ with $M = D^{o(1)}$). By [`README.md`](README.md) Theorem 4, Chen switching stops at $(n - 2)/2 \in P_2$, leaving (UE-2) blocked by Selberg's parity barrier even under full Elliott–Halberstam.
2. **Bulk correlation estimate ($K = L_0^{3.1}$):** Even after passing (UE-2), proving Hypothesis (A-FKG)(1) for $\tau$ (Theorem 3A) or Hypothesis (A-FKG-$D$)(1) for $C_D$ (Theorem 3B) — that the $K$ decreasing arithmetic events lose strictly less than $D^{-0.517996}$ relative to their unconditional marginal product $D^{-1.482003 - o(1)}$ — together with conditional prefix–tail moment stability.
