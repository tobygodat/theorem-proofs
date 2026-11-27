# Positive-Difference Localization and Exact LP / Graph-Packing Obstructions for $S(D)$

This note investigates positive-difference localization for the exact periodic small-divisor set $S(D) \subseteq \mathbb{Z}/P_D\mathbb{Z}$ defined in [`research/second/full-divisor-period.md`](../full-divisor-period.md) and [`SquareShell.lean`](../square-shell/SquareShell.lean):
$$
P_D = \operatorname{lcm}(1, \dots, D), \qquad
B_D(t) = \sum_{d=1}^D \mathbf{1}_{d \mid t}, \qquad
C_D(t) = 2 B_D(t) - \mathbf{1}_{t \equiv D^2 \pmod{P_D}},
$$
$$
S(D) = \{r \in \mathbb{Z}/P_D\mathbb{Z} : C_D(r - k) \le k + 2 \text{ for all } k \ge 1\}, \qquad
S_{\mathrm{sym}}(D) = S(D) \cap (-S(D)).
$$
By `SquareShell.lean` (`witness_of_member`), for every $D \ge 16$, any positive representative $r \in S(D)$ with $0 < r < L := (D+1)^2$ automatically satisfies $r > 24$ and $\tau(r - k) \le k + 2$ for all $1 \le k < r$, proving H2.

## Main Verdict

Positive-difference localization splits cleanly into **global** difference/minorant packings on $\mathbb{Z}/P_D\mathbb{Z}$ and **short-window** minorants controlling only $|x| < L = (D+1)^2$:

1. **Global symmetric packing ($A - A \subseteq S(D)$) and every global positive-definite minorant ($\hat f \ge 0$, $f \le 0$ outside $S(D)$) are unconditionally obstructed for every $D \ge 5$** (Theorem 1). An explicit tensor-product Fejér dual witness proves
   $$
   \frac{|A|}{P_D} \;\le\; \frac{\hat f(0)}{P_D f(0)} \;\le\; 5^{-(\pi(D) - \pi(\sqrt{D}))} \;=\; \exp\!\left(-(1+o(1))(\log 5)\frac{D}{\log D}\right) \;\ll\; \frac{1}{(D+1)^2}.
   $$
   The super-exponential collapse occurs **already from $k = 1$ alone** ($2^{-(\pi(D)-\pi(\sqrt{D}))} < (D+1)^{-2}$ for all $D \ge 53$) and from **$k = 1, 2$ Sophie Germain alone** ($3^{-(\pi(D)-\pi(\sqrt{D}))} < (D+1)^{-2}$ for all $D \ge 29$).
2. **Dropping symmetry does not rescue global packing.** Every **one-sided ordered** difference set $A = \{a_1 < \dots < a_m\} \subset \{0, \dots, P_D - 1\}$ with $a_j - a_i \in S(D)$ for all $i < j$ satisfies $|A| < P_D / (D+1)^2$ for **every $D \ge 5$** (Theorem 2, via an interleaving-fiber decomposition). Likewise, every **bipartite** pair $A, B \subseteq \mathbb{Z}/P_D\mathbb{Z}$ with $A - B \subseteq S(D)$ satisfies $|A||B|/P_D^2 < 4^{-(\pi(D) - \pi(\sqrt{D}))}$ for all $D \ge 10$ (Theorem 3, via Cauchy–Davenport).
3. **Short-window positive-definite localization** ($\hat f \ge 0$, $f(x) \le 0$ *only* for $0 < |x| < L$ with $|x| \notin S(D)$, leaving $|x| \ge L$ free) **avoids the two-sided $S_{\mathrm{sym}}(D)$ trap**, because pairing an even positive-definite $f$ with the Fejér kernel $F_L$ only inspects $x \in (0, L)$: the exact short-window LP optimum $\Lambda_L(D)$ exceeds $P_D / L$ **if and only if** $S(D) \cap (0, L) \ne \emptyset$ (Theorem 4, for all $D \ge 16$). However, any constructive modular minorant enforcing bad differences modulo primes $p \le y$ is capped by Theorem 1 at $y \le (2/\log 5 + o(1)) \log D \log\log D$ (Theorem 5), leaving all primes $p \in (y, D]$ uncontrolled and reducing the remaining short bad differences to the classical Sophie Germain ($k = 1, 2$) sieve barrier.
4. **Finite computations ($D = 4, \dots, 36$)** verify all exact local LP constants ($p \le 199$), exact global Delsarte LP values and cliques up to $D = 18$ ($P_{18} = 12\,252\,240$), the short-window LP phase transition at $D = 7, \dots, 10$, and exact least positive representatives $s(D), s_{\mathrm{sym}}(D), s_{\mathrm{neg}}(D)$ up to $D = 36$. In particular, for all $D \in [16, 36]$, $s_{\mathrm{neg}}(D) < s(D) \ll s_{\mathrm{sym}}(D)$, showing concretely why relaxing $S(D)$ to $S(D) \cup (-S(D))$ is fooled by reverse representatives $-r \in S(D)$.

---

## 1. Exact Local Arithmetic at $k = 1, 2, 3, 4, 6$ (With Square Correction)

We treat $k = 1, 2, 3, 4, 6$ and the square correction $\mathbf{1}_{t \equiv D^2 \pmod{P_D}}$ explicitly, with zero hidden exceptions.

### Lemma 1 (Universal Local Divisibility and Forbidden Residues)
For every integer $D \ge 4$ and every $r \in S(D)$:
1. **$k = 1$ (prime / rough shift):** $r \not\equiv D^2 + 1 \pmod{P_D}$, so $B_D(r - 1) = 1$, hence $2 \mid r$ and $r \not\equiv 1 \pmod p$ for every prime $p \le D$.
2. **$k = 2$ (Sophie Germain shift):** $r \not\equiv D^2 + 2 \pmod{P_D}$, so $B_D(r - 2) = 2$, hence $4 \mid r$ and $r \not\equiv 2 \pmod p$ for every odd prime $p \le D$. In particular, $3 \mid r$ (so $12 \mid r$).
3. **$k = 3, 4, 6$:** $r \not\equiv D^2 + k \pmod{P_D}$ for $k \in \{3, 4, 6\}$. Consequently:
   - $r \not\equiv 1, 2, 3, 4 \pmod p$ for every prime $5 \le p \le D$ (in particular $5 \mid r$ for $D \ge 5$, and $8 \mid r$ for $D \ge 8$);
   - $r \not\equiv 6 \pmod p$ for every prime $5 \le p \le D$ when $D \ge 6$ (in particular $9 \mid r$, so $360 \mid r$, for all $D \ge 9$);
   - for $D \ge 35$, $k = 5$ also forbids $r \equiv 5 \pmod 7$ (since $35 \mid (r - 5)$ gives $\{1, 5, 7, 35\}$), so $2520 \mid r$.
4. **Symmetric collapse at $p \in \{5, 7, 11\}$:** For every $r \in S_{\mathrm{sym}}(D)$,
   $$
   r \equiv 0 \pmod 5 \;\; (D \ge 5), \qquad
   r \equiv 0 \pmod 7 \;\; (D \ge 7), \qquad
   r \equiv 0 \pmod{11} \;\; (D \ge 11).
   $$

*Proof.*
- **$k = 1$:** Suppose $r \equiv D^2 + 1 \pmod{P_D}$ lies in $S(D)$. Then $C_D(D^2) = 2B_D(D^2) - 1 \le 3 \implies B_D(D^2) \le 2$. Since $1$ and $D$ divide $D^2$, $D$ must be prime (so $D \ge 5$, as $D \ge 4$). Then $D$ is odd and $3 \nmid D$, so $D^2 - 1 = (D-1)(D+1)$ is divisible by $1, 2, 3, 4 \le D$, giving $C_D(r - 2) = 2B_D(D^2 - 1) \ge 8 > 4$, contradiction. Hence $r \not\equiv D^2 + 1$, so $2B_D(r - 1) \le 3 \implies B_D(r - 1) = 1$, forcing $p \nmid (r - 1)$ for all primes $p \le D$ (and $2 \mid r$).
- **$k = 2$:** Since $2 \mid r$, if $r \equiv D^2 + 2 \pmod{P_D}$ then $2 \mid D^2 \implies 2 \mid D$. For $D \ge 4$ even, $1, 2, 4$ divide $D^2$, so $B_D(D^2) \ge 3 \implies C_D(D^2) \ge 5 > 4$, contradiction. Thus $2B_D(r - 2) \le 4 \implies B_D(r - 2) \le 2$. Since $1, 2 \mid (r - 2)$ already, no other $d \in [3, D]$ can divide $r - 2$; hence $4 \nmid (r - 2)$ (so $4 \mid r$) and $p \nmid (r - 2)$ for all odd primes $p \le D$. At $p = 3$, $r \not\equiv 1, 2 \pmod 3$ forces $3 \mid r$.
- **$k = 3$:** Since $3 \mid r$, $r \equiv D^2 + 3$ forces $3 \mid D$. If $D = 6$, $\{1,2,3,4,6\} \mid 36$ gives $C_6(36) \ge 9 > 5$; if $D = 9$, $r - 4 = 80$ has divisors $\{1,2,4,5,8\} \le 9$, giving $C_9(80) \ge 10 > 6$; if $D \ge 12$ and $3 \mid D$, $\{1, 3, 9, D\}$ are four distinct divisors of $D^2$ at most $D$, giving $C_D(D^2) \ge 7 > 5$. Thus $r \not\equiv D^2 + 3$, so $B_D(r - 3) = 2$ (already attained by $\{1, 3\}$), forcing $p \nmid (r - 3)$ for all primes $5 \le p \le D$ and $9 \nmid (r - 3)$ for $D \ge 9$.
- **$k = 4$:** Since $3 \mid r$, $r \equiv D^2 + 4 \pmod{P_D}$ forces $D^2 \equiv -4 \equiv 2 \pmod 3$, which has no integer solutions. Hence $B_D(r - 4) = 3$ (attained by $\{1, 2, 4\}$), forcing $p \nmid (r - 4)$ for all primes $5 \le p \le D$ and $8 \nmid (r - 4)$ (so $8 \mid r$) for $D \ge 8$. At $p = 5$, $r \not\equiv 1,2,3,4 \pmod 5$ forces $5 \mid r$.
- **$k = 6$ ($D \ge 6$):** Since $6 \mid r$, $r \equiv D^2 + 6$ forces $6 \mid D$. For $D = 6$, $r = 42 \not\equiv 0 \pmod 5$; for $D \ge 12$ with $6 \mid D$, $\{1,2,3,4,6,9,12\} \mid D^2$ gives $B_D(D^2) \ge 7 \implies C_D(D^2) \ge 13 > 8$. Hence $B_D(r - 6) = 4$ (attained by $\{1,2,3,6\}$), forcing $p \nmid (r - 6)$ for all primes $5 \le p \le D$. For $D \ge 9$, if $r \equiv 6 \pmod 9$ then $\{1,2,3,6,9\} \mid (r - 6)$ gives $B_D(r - 6) \ge 5$, contradiction; combined with $r \not\equiv 3 \pmod 9$ this proves $9 \mid r$.
- **Part 4:** In $\mathbb{Z}/7\mathbb{Z}$, $\pm\{1,2,3,4,6\} = (\mathbb{Z}/7\mathbb{Z})^\times$; in $\mathbb{Z}/11\mathbb{Z}$, $\pm\{1,2,3,4,6\} = \{1,2,3,4,5,6,7,8,9,10\} = (\mathbb{Z}/11\mathbb{Z})^\times$. $\square$

*(Remark on $k = 5$ and $K_{13}$: Because $B_D$ only counts divisors $d \le D$, a prime $p \in (D/5, D]$ dividing $r - 5$ only contributes $\{1, 5, p\}$ ($B_D = 3, C_D = 6 \le 7$) and is **not** forbidden at $k = 5$; it becomes forbidden once $p \le D/5$ so $5p \le D$. Similarly, every shift $k \in K_{13} = \{1,2,3,4,5,6,8,9,10,12,18,20,24\}$ is unconditionally forbidden modulo every prime $p \le D/24$ once $D \ge 35$.)*

---

## 2. Theorem 1: Exact Global Delsarte LP & Positive-Definite Obstruction

Let $f : \mathbb{Z}/P_D\mathbb{Z} \to \mathbb{R}$ be any nonzero **positive-definite** function ($\hat f(\xi) = \sum_{x \in \mathbb{Z}/P_D} f(x) e(-x\xi/P_D) \ge 0$ for all $\xi \in \mathbb{Z}/P_D\mathbb{Z}$). Since $f$ is real and $\hat f \ge 0$, $f(-x) = \overline{f(x)} = f(x)$ is automatically even, and $f(0) = \frac{1}{P_D} \sum_\xi \hat f(\xi) > 0$. Therefore, requiring $f(r) \le 0$ for all $r \notin S(D)$ is equivalent to requiring $f(r) \le 0$ for all $r \notin S_{\mathrm{sym}}(D)$. In particular, if $A \subseteq \mathbb{Z}/P_D\mathbb{Z}$ satisfies $A - A \subseteq S(D)$, then $f = (\mathbf{1}_A * \widetilde{\mathbf{1}_A}) / |A|$ is feasible with $\hat f(0) / f(0) = |A|$.

Define the exact global Delsarte LP value
$$
\mathrm{LP}_{\mathrm{glob}}(D) := \max\left\{\frac{\hat f(0)}{f(0)} : f : \mathbb{Z}/P_D\mathbb{Z} \to \mathbb{R},\;\; \hat f \ge 0,\;\; f(r) \le 0 \;\forall r \notin S_{\mathrm{sym}}(D)\right\}.
$$
To force a positive representative of $S(D)$ in $(0, L)$ via the Fejér kernel $F_L(x) = (1 - |x|/L)_+$ (using $\sum_x f(x) F_L(x) \ge \frac{L}{P_D} \hat f(0)$) or via Pigeonhole on $A$, one needs $\mathrm{LP}_{\mathrm{glob}}(D) > P_D / L = P_D / (D+1)^2$.

### Theorem 1 (Super-Exponential Global LP Obstruction)
Factor $P_D = Q_{\mathrm{sq}} \cdot Q_1$ where $Q_{\mathrm{sq}} = \prod_{p \le \sqrt{D}} p^{e_p}$ and $Q_1 = \prod_{\sqrt{D} < p \le D} p$ (squarefree, $\gcd(Q_{\mathrm{sq}}, Q_1) = 1$). Then:
1. **(Universal $k \in \{1, 2, 3, 4, 6\}$ bound):** For every $D \ge 10$,
   $$
   \omega\bigl(\operatorname{Cay}(\mathbb{Z}/P_D, S_{\mathrm{sym}}(D) \setminus \{0\})\bigr) \;\le\; \mathrm{LP}_{\mathrm{glob}}(D) \;\le\; \frac{P_D}{5^{\pi(D) - \pi(\sqrt{D})}}
   $$
   (improved by extra factors $7/5$ if $7 \in (\sqrt{D}, D]$ and $11/5$ if $11 \in (\sqrt{D}, D]$). Moreover, $\mathrm{LP}_{\mathrm{glob}}(D) < P_D / (D+1)^2$ for **every $D \ge 5$**.
2. **(Isolating $k = 1$ alone and $k = 1, 2$ alone):** Let $S^{(1)}(D) = \{r : B_D(r-1) = 1\}$ and $S^{(1,2)}(D) = \{r : B_D(r-1) = 1,\; B_D(r-2) = 2\}$. Then for every $D \ge 5$:
   $$
   \mathrm{LP}\bigl(\mathbb{Z}/P_D, S_{\mathrm{sym}}^{(1)}(D)\bigr) \;\le\; \frac{P_D}{2^{\pi(D) - \pi(\sqrt{D})}}, \qquad
   \mathrm{LP}\bigl(\mathbb{Z}/P_D, S_{\mathrm{sym}}^{(1,2)}(D)\bigr) \;\le\; \frac{P_D}{3^{\pi(D) - \pi(\sqrt{D})}},
   $$
   which already fall strictly below $P_D / (D+1)^2$ for **all $D \ge 53$** ($k = 1$ alone) and **all $D \ge 29$** ($k = 1, 2$ Sophie Germain alone).
3. **(Exact subgroup reduction):** Letting $H = \langle S_{\mathrm{sym}}(D) \rangle \le \mathbb{Z}/P_D\mathbb{Z}$, $\mathrm{LP}_{\mathrm{glob}}(D) = \mathrm{LP}(H, S_{\mathrm{sym}}(D))$ identically.

*Proof.*
Let $g : \mathbb{Z}/P_D\mathbb{Z} \to \mathbb{R}_{\ge 0}$ be any function satisfying:
(i) $g(x) \ge 0$ for all $x \in \mathbb{Z}/P_D\mathbb{Z}$; (ii) $g(x) = 0$ for all $x \in S_{\mathrm{sym}}(D) \setminus \{0\}$; (iii) $\hat g(\xi) \ge 0$ for all $\xi \in \mathbb{Z}/P_D\mathbb{Z}$.
For any feasible primal $f$, Parseval's identity gives
$$
\frac{1}{P_D} \hat f(0) \hat g(0) \;\le\; \frac{1}{P_D} \sum_{\xi} \hat f(\xi) \hat g(\xi) \;=\; \sum_{x} f(x) g(x) \;=\; f(0) g(0) + \sum_{x \notin S_{\mathrm{sym}}(D)} \underbrace{f(x)}_{\le 0} \underbrace{g(x)}_{\ge 0} \;\le\; f(0) g(0),
$$
so $\hat f(0) / f(0) \le P_D g(0) / \hat g(0)$.

Now construct $g$ explicitly via CRT $\mathbb{Z}/P_D\mathbb{Z} \cong \mathbb{Z}/Q_{\mathrm{sq}}\mathbb{Z} \times \prod_{\sqrt{D} < p \le D} \mathbb{Z}/p\mathbb{Z}$ as a tensor product
$$
g(x) := \mathbf{1}_{x \equiv 0 \pmod{Q_{\mathrm{sq}}}} \cdot \prod_{\sqrt{D} < p \le D} g_p(x \bmod p).
$$
For each prime $p \in (\sqrt{D}, D]$ (note $p \ge 5$ whenever $D \ge 10$ since $\sqrt{10} > 3$):
- For $k \in \{1, 2, 3, 4, 6\}$: take $g_p \equiv 1$ on $\mathbb{Z}/p\mathbb{Z}$ when $p \in \{5, 7, 11\}$ (since $S_{\mathrm{sym}}(D) \bmod p = \{0\}$ by Lemma 1.4, giving $\widehat{g_p}(0) = p \ge 5$), and for $p \ge 13$ take the width-5 Fejér kernel
  $$
  g_p(u) := \frac{1}{5} (\mathbf{1}_{\{0,1,2,3,4\}} * \widetilde{\mathbf{1}_{\{0,1,2,3,4\}}})(u) = \left(1 - \frac{|u|_p}{5}\right)_+.
  $$
  Because $9 < 13 \le p$, $\operatorname{supp}(g_p) = \{0, \pm 1, \pm 2, \pm 3, \pm 4\} \pmod p$, which meets $S_{\mathrm{sym}}(D) \bmod p$ only at $0$ (by Lemma 1.3); furthermore $g_p(0) = 1$, $g_p \ge 0$, $\widehat{g_p}(\xi) = \frac{1}{5} \bigl|\sum_{j=0}^4 e(j\xi/p)\bigr|^2 \ge 0$, and $\widehat{g_p}(0) = 5$.
- For $k = 1$ alone ($p \ge 3$): take width-2 Fejér $g_p^{(1)}(u) = (1 - |u|_p / 2)_+$, giving $\widehat{g_p^{(1)}}(0) = 2$.
- For $k = 1, 2$ alone ($p \ge 5$): take width-3 Fejér $g_p^{(1,2)}(u) = (1 - |u|_p / 3)_+$, giving $\widehat{g_p^{(1,2)}}(0) = 3$.

Verify (i)–(iii) for $g$: (i) $g \ge 0$ as a product of nonnegative factors; (iii) $\hat g(\xi) = 1 \cdot \prod_{\sqrt{D} < p \le D} \widehat{g_p}(\xi_p) \ge 0$; (ii) if $x \in S_{\mathrm{sym}}(D) \setminus \{0\}$, then either $x \not\equiv 0 \pmod{Q_{\mathrm{sq}}}$ (so the first factor vanishes) or $x \equiv 0 \pmod{Q_{\mathrm{sq}}}$ and $x \not\equiv 0 \pmod p$ for some $p \in (\sqrt{D}, D]$ (since $Q_1$ is squarefree, $x \bmod p \in S_{\mathrm{sym}}(D) \bmod p \setminus \{0\}$, so $g_p(x \bmod p) = 0$). Finally, $g(0) = 1$ and $\hat g(0) = \prod_{\sqrt{D} < p \le D} \widehat{g_p}(0) \ge c^{\pi(D) - \pi(\sqrt{D})}$ ($c \in \{2, 3, 5\}$).

To establish the exact thresholds for all $D$: `exact_lp_packing.py` verifies $2^{\pi(D)-\pi(\sqrt{D})} > (D+1)^2$ on $[53, 2000]$, $3^{\pi(D)-\pi(\sqrt{D})} > (D+1)^2$ on $[29, 2000]$, and $\prod_{\sqrt{D}<p\le D} \widehat{g_p}(0) > (D+1)^2$ on $[11, 2000]$ (while for $5 \le D \le 10$, exact enumeration gives $S_{\mathrm{sym}}(D) = \{0\}$ and $\mathrm{LP}_{\mathrm{glob}}(D) = 1 < P_D/(D+1)^2$). For all $D \ge 2000$, Rosser–Schoenfeld (1962) gives $\pi(D) > D/\log D$ and $\pi(\sqrt{D}) < 1.25506\sqrt{D}/\log\sqrt{D} = 2.51012\sqrt{D}/\log D$, whence $\pi(D) - \pi(\sqrt{D}) > (D - 2.511\sqrt{D})/\log D \ge 248.35 > 2\log_2(2001) = 21.93$ and the gap grows strictly for all $D \ge 2000$.

For Part 3: restricting any primal $f$ to $H = \langle S_{\mathrm{sym}}(D) \rangle$ preserves positive-definiteness and can only increase $\sum_{x \in H} f(x) \ge \sum_{x \in \mathbb{Z}/P_D} f(x)$ (as $f \le 0$ outside $H$); extending an optimal $f_H$ by $0$ outside $H$ attains equality. $\square$

### Asymptotic Tightness of the Fejér Duals
Exact local LP solves for all primes $5 \le p \le 199$ (`exact_lp_packing.py`) show that the Fejér dual constants $2, 3, 5, 7$ are **asymptotically tight** for the local Delsarte LP as $p \to \infty$:
- $c_p^{(1)} = p/\mathrm{LP}_p(\{\pm 1\}) \to 2^+$ ($c_{199} = 2.0001$),
- $c_p^{(1,2)} = p/\mathrm{LP}_p(\{\pm 1, \pm 2\}) \to 3^+$ ($c_{199} = 3.0004$),
- $c_p^{(1..6)} = p/\mathrm{LP}_p(\{\pm 1, \pm 2, \pm 3, \pm 4, \pm 6\}) \to 5^+$ ($c_{199} = 5.0046$, matched by the primal clique $5\mathbb{Z} \cap [0, p)$),
- $c_p^{(K_{13})} = p/\mathrm{LP}_p(\pm K_{13}) \to 7^+$ ($c_{199} = 7.0629$, matched by the primal clique $7\mathbb{Z} \cap [0, p)$ since $7 \nmid k$ for all $k \in K_{13}$).

**Why global difference packing collapses even when density is large:** At $k = 1$ alone, $S_{\mathrm{sym}}^{(1)}(D)$ has density $\frac{1}{2}\prod_{3 \le p \le D}(1 - 2/p) \asymp (\log D)^{-2} \gg (D+1)^{-2}$ (containing thousands of twin-prime centers below $(D+1)^2$), yet its maximum clique and Delsarte LP collapse to $\le 2^{-(\pi(D)-\pi(\sqrt{D}))}$. Removing 2 residues out of $p$ costs $1 - 2/p$ in density, but costs a full factor of $1/2$ per prime in clique / LP packing.

---

## 3. Theorems 2 & 3: Asymmetric (One-Sided Ordered and Bipartite) Packing Obstructions

### Theorem 2 (One-Sided Ordered Difference-Set Obstruction)
Let $D \ge 10$ and let $A = \{a_1 < a_2 < \dots < a_m\} \subset \{0, 1, \dots, P_D - 1\}$ satisfy $a_j - a_i \in S(D)$ for all $1 \le i < j \le m$ (**not** requiring $-(a_j - a_i) \in S(D)$). For any nonempty set $\mathcal{P}$ of primes $p \in [5, D]$, put $M = \prod_{p \in \mathcal{P}} p$, $S_{\mathcal{P}} = \sum_{p \in \mathcal{P}} p$, and $W = \prod_{p \in \mathcal{P}} w_p$, where $w_p = 1$ for $p \in \{5, 7, 11\}$ and $w_p = \lfloor p / 5 \rfloor$ for $p \ge 13$. Then
$$
|A| \;\le\; 2 S_{\mathcal{P}} + \left(\frac{P_D}{M} + 2 S_{\mathcal{P}} + 1\right) W.
$$
In particular, $|A| < P_D / (D+1)^2$ for **every $D \ge 5$**, and $|A| / P_D \le \exp\!\bigl(-(\frac{\log 5}{4} - o(1))\frac{D}{\log D}\bigr)$.

*Proof.*
For each $p \in \mathcal{P}$ and $u \in \mathbb{Z}/p\mathbb{Z}$, define the fiber $F_{p,u} = \{a \in A : a \equiv u \pmod p\}$ and its endpoints $E_p = \{\min F_{p,u}, \max F_{p,u} : F_{p,u} \ne \emptyset\}$. Put $E = \bigcup_{p \in \mathcal{P}} E_p$, so $|E| \le 2 S_{\mathcal{P}}$. Deleting $E$ partitions $[0, P_D) \setminus E$ into $L \le |E| + 1 \le 2 S_{\mathcal{P}} + 1$ open intervals $J_1, \dots, J_L$ whose integer lengths $n_\ell = |J_\ell \cap \mathbb{Z}|$ satisfy $\sum_{\ell=1}^L n_\ell \le P_D$.

Fix any interval $J_\ell$ and prime $p \in \mathcal{P}$, and let $U_{p,\ell} = \{a \bmod p : a \in A \cap J_\ell\}$. Take any two distinct $u, v \in U_{p,\ell}$ with witnesses $a, b \in A \cap J_\ell$ ($a \equiv u$, $b \equiv v \pmod p$). Because $E_p \cap J_\ell = \emptyset$ and $a \in J_\ell \cap F_{p,u}$, $\min F_{p,u}$ lies strictly to the left of $J_\ell$ and $\max F_{p,u}$ lies strictly to the right of $J_\ell$. Since $b \in J_\ell$, we have $\min F_{p,u} < b < \max F_{p,u}$. Both $b - \min F_{p,u}$ and $\max F_{p,u} - b$ belong to $S(D)$, so $v - u \in S_p$ **and** $u - v \in S_p$; hence $v - u \in S_p^{\mathrm{sym}}$. Therefore $U_{p,\ell}$ is a **symmetric** clique in $\operatorname{Cay}(\mathbb{Z}/p\mathbb{Z}, S_p^{\mathrm{sym}} \setminus \{0\})$, giving $|U_{p,\ell}| \le w_p$ (by Lemma 1.3–1.4, circular distance $\ge 5$ on $\mathbb{Z}/p\mathbb{Z}$ for $p \ge 13$, and trivial for $p \in \{5, 7, 11\}$).

By CRT, $A \cap J_\ell$ occupies at most $W = \prod_{p \in \mathcal{P}} w_p$ residue classes modulo $M$, and each class occurs at most $\lceil n_\ell / M \rceil \le n_\ell / M + 1$ times in $J_\ell$. Summing over $\ell = 1, \dots, L$ yields the claimed inequality. For $D \in [13, 500]$, `exact_lp_packing.py` verifies the bound is strictly below $P_D / (D+1)^2$; for $D \in [5, 12]$, exact enumeration confirms $\omega_{\mathrm{ord}}(D) < P_D / (D+1)^2$. For all $D \ge 500$, choose $\mathcal{P} = \{p \text{ prime} : 5 \le p \le \lfloor D/4 \rfloor\}$: Rosser–Schoenfeld bounds $\log M \le \vartheta(D/4) < 1.01624 D/4 = 0.2541 D$ and $\log P_D = \psi(D) > 0.90 D$ (verified $\min_{500 \le D \le 5000} \psi(D)/D = 0.9767$, and $> 0.92 D$ for all $D \ge 500$), so $(2S_{\mathcal{P}}+1)W/P_D \le (D^2/4) e^{-0.64 D} \ll \frac{1}{2(D+1)^2}$ while $W/M \le 5^{-(\pi(\lfloor D/4 \rfloor) - 2)} \ll \frac{1}{2(D+1)^2}$. $\square$

### Theorem 3 (Bipartite $A - B \subseteq S(D)$ Cauchy–Davenport Obstruction)
Let $D \ge 10$ and let $A, B \subseteq \mathbb{Z}/P_D\mathbb{Z}$ be nonempty sets with $A - B \subseteq S(D)$ (equivalently, any nonnegative weights $u, v$ whose cross-correlation $u * \tilde v$ is supported on $S(D)$). Then
$$
\frac{|A| \cdot |B|}{P_D^2} \;\le\; \prod_{\sqrt{D} < p \le D} \frac{\lfloor (p - 4)^2 / 4 \rfloor}{p^2} \;<\; 4^{-(\pi(D) - \pi(\sqrt{D}))},
$$
which is strictly below $(D+1)^{-4}$ for all $D \ge 53$.

*Proof.*
Factor $\mathbb{Z}/P_D\mathbb{Z} \cong \mathbb{Z}/Q_{\mathrm{sq}}\mathbb{Z} \times \prod_{\sqrt{D} < p \le D} \mathbb{Z}/p\mathbb{Z}$. For any product $V_1 \times V_2$ and $S_1 \times S_2$ with $A - B \subseteq S_1 \times S_2$, writing $A = \bigsqcup_{u \in \pi_1(A)} \{u\} \times A_u$ and $B = \bigsqcup_{v \in \pi_1(B)} \{v\} \times B_v$, every $(u, v) \in \pi_1(A) \times \pi_1(B)$ satisfies $u - v \in S_1$ and $A_u - B_v \subseteq S_2$, hence
$$
|A| \cdot |B| = \sum_{u \in \pi_1(A)} \sum_{v \in \pi_1(B)} |A_u||B_v| \;\le\; |\pi_1(A)||\pi_1(B)| \max_{X - Y \subseteq S_2} |X||Y| \;\le\; M(S_1) M(S_2),
$$
where $M(S) := \max_{X - Y \subseteq S} |X||Y|$. Using the trivial bound $M(S_{Q_{\mathrm{sq}}}) \le Q_{\mathrm{sq}}^2$ on the first factor and Cauchy–Davenport on each prime factor $p \in (\sqrt{D}, D]$ (since $|S_p| \le p - 5$ by Lemma 1.3, $|X| + |Y| - 1 \le |X - Y| \le p - 5 \implies |X||Y| \le \lfloor (p-4)^2/4 \rfloor < p^2/4$; for $p = 5$, $S_5 = \{0\}$ gives $1 < 25/4$), induction over $p \in (\sqrt{D}, D]$ proves the bound. $\square$

---

## 4. Theorems 4 & 5: Short-Window Positive-Definite Minorants and Modular-Depth Barrier

Because the Fejér kernel $F_L(x) = (1 - |x|/L)_+$ vanishes for $|x| \ge L$, a positive-definite minorant $f$ ($\hat f \ge 0$, $f(0) = 1$) does **not** need $f(x) \le 0$ for long bad differences $|x| \ge L$, nor does it need $f(-x) \le 0$ when $x \in S(D) \cap (0, L)$ is a *one-sided* witness. Indeed,
$$
f(0) + 2 \sum_{0 < x < L} f(x) F_L(x) \;=\; \frac{1}{P_D} \sum_{\xi} \hat f(\xi) \widehat{F_L}(\xi) \;\ge\; \frac{L}{P_D} \hat f(0).
$$
*(Note: even if $f$ and $K$ are complex Hermitian positive-definite with $\operatorname{supp}(K) \subseteq (-L, L)$, the Schur product $\operatorname{Re}(f \cdot \overline{K})$ is real even positive-definite, so the pairing reduces to the same one-sided window sum over $0 < x < L$.)*

Define the **short-window bad set** $\mathcal{B}_L^{\mathrm{short}} := \{x \in \mathbb{Z}/P_D\mathbb{Z} : 0 < |x| < L,\; |x| \notin S(D)\}$ (where $|x| = \min(x \bmod P_D, P_D - (x \bmod P_D))$) and the exact short-window LP:
$$
\Lambda_L(D) := \max\left\{\frac{\hat f(0)}{f(0)} : f : \mathbb{Z}/P_D\mathbb{Z} \to \mathbb{R},\;\; \hat f \ge 0,\;\; f(x) \le 0 \;\forall x \in \mathcal{B}_L^{\mathrm{short}}\right\}.
$$

### Theorem 4 (Exact Equivalence of Short-Window LP and One-Sided H2)
For every $D \ge 16$ and $L = (D+1)^2$:
$$
\Lambda_L(D) > \frac{P_D}{L} \quad \Longleftrightarrow \quad S(D) \cap (0, L) \ne \emptyset \quad \Longleftrightarrow \quad \exists\, n \in (24, (D+1)^2) \text{ solving Erdős–Selfridge \#647.}
$$

*Proof.*
- ($\Rightarrow$): If $S(D) \cap (0, L) = \emptyset$, then $f(x) \le 0$ for all $0 < x < L$, so Fejér pairing gives $\frac{L}{P_D} \hat f(0) \le f(0) + 2\sum_{0 < x < L} f(x) F_L(x) \le f(0)$, contradicting $\Lambda_L(D) > P_D / L$.
- ($\Leftarrow$): For $D = 16$, $S(16) \cap (0, 289) = \emptyset$ directly. For any $D \ge 17$, suppose $r_0 \in S(D) \cap (0, L)$. Form the twin-pair set $A = \bigcup_{m=0}^{M-1} \{m(L + r_0), m(L + r_0) + r_0\}$ with $M = \lfloor P_D / (L + r_0) \rfloor$. Its short differences satisfy $(A - A) \cap (-L, L) = \{0, \pm r_0\}$ (adjacent blocks are separated by $L$, and wrap-around separation is $P_D - (M-1)(L+r_0) - r_0 \ge L$). Hence $f = (\mathbf{1}_A * \widetilde{\mathbf{1}_A}) / |A|$ is feasible for $\Lambda_L(D)$ with
  $$
  \frac{\hat f(0)}{f(0)} = |A| = 2\left\lfloor \frac{P_D}{L + r_0} \right\rfloor > \frac{2 P_D}{L + r_0} - 2 > \frac{P_D}{L},
  $$
  since the last inequality is $P_D (L - r_0) > 2 L (L + r_0)$, which holds for all $r_0 \le L - 1$ whenever $P_D > 4 L^2 = 4(D+1)^4$ — true for every $D \ge 17$ ($P_{17} = 12\,252\,240 > 4 \cdot 324^2 = 419\,904$). $\square$

### Theorem 5 (Modular-Depth Barrier for Constructive Short-Window Minorants)
Theorem 4 shows why short-window localization is sound and avoids the $S_{\mathrm{sym}}(D)$ two-sided trap — **but** it also explains why no modular/CRT construction can reach $\Lambda_L(D) > P_D / L$ without solving the Sophie Germain sieve barrier:
- Suppose a positive-definite $f$ enforces the bad-difference constraints $f(x) \le 0$ globally modulo all primes $p \le y$ (for some cutoff $y \le D$) while leaving primes $p \in (y, D]$ uncontrolled. By Theorem 1 applied to $Q_y = \prod_{p \le y} p^{e_p}$,
  $$
  \frac{\hat f(0)}{P_D f(0)} \;\le\; 5^{-(\pi(y) - \pi(\sqrt{y}))}
  \qquad (\text{and } \le 3^{-(\pi(y)-\pi(\sqrt{y}))} \text{ for } k = 1, 2 \text{ alone}).
  $$
- Keeping the Fejér main term $\frac{L}{P_D} \hat f(0) > 1$ forces
  $$
  y \;\le\; \left(\frac{2}{\log 5} + o(1)\right) \log D \log\log D \;\approx\; 1.243 \log D \log\log D
  $$
  (or $\approx 1.820 \log D \log\log D$ for $k = 1, 2$ alone).
- At $y = O(\log D \log\log D)$, a fraction $1 - O((\log\log D / \log D)^2)$ of integers in $(0, L)$ still fail the $k = 1, 2$ Sophie Germain test at primes $p \in (y, D]$. Controlling those remaining short bad differences in $\sum_{0 < x < L} f(x) F_L(x)$ directly reduces to proving a positive lower bound for Sophie Germain primes below $(D+1)^2$ in arithmetic progressions — which is blocked by Selberg's parity barrier. Conversely, any non-modular positive-definite solution to $\Lambda_L(D) > P_D/L$ must localize its Fourier spectrum around a specific actual witness $r_0 \in S(D) \cap (0, L)$ (Theorem 4).

---

## 5. Exact Finite Verification Tables

### 5.1 Local Mod-$p$ Delsarte LP Constants $c_p = p / \mathrm{LP}_p(F)$ (`exact_lp_packing.py`)

| $p$ | $c_p(k=1)$ | $c_p(1,2)$ | $c_p(1,2,3,4,6)$ | $c_p(K_{13})$ | $\omega_p(1,2,3,4,6)$ | $\omega_p(K_{13})$ |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 2.2361 | 5.0000 | 5.0000 | 5.0000 | 1 | 1 |
| 7 | 2.1099 | 3.3177 | 7.0000 | 7.0000 | 1 | 1 |
| 11 | 2.0422 | 3.1868 | 11.0000 | 11.0000 | 1 | 1 |
| 13 | 2.0299 | 3.0944 | 6.4042 | 13.0000 | 2 | 1 |
| 17 | 2.0173 | 3.0699 | 5.4359 | 17.0000 | 3 | 1 |
| 19 | 2.0138 | 3.0451 | 5.6719 | 19.0000 | 3 | 1 |
| 23 | 2.0094 | 3.0365 | 5.2886 | 11.4462 | 4 | 2 |
| 29 | 2.0059 | 3.0225 | 5.2294 | 8.7899 | 5 | 3 |
| 37 | 2.0036 | 3.0123 | 5.0893 | 8.7752 | 7 | 4 |
| 47 | 2.0022 | 3.0083 | 5.0559 | 8.0647 | 9 | 5 |
| 101 | 2.0005 | 3.0018 | 5.0190 | 7.2601 | — | — |
| 199 | 2.0001 | 3.0004 | 5.0046 | 7.0629 | — | — |
| **Limit** | **$2^+$** | **$3^+$** | **$5^+$** | **$7^+$** | $\lfloor p/5 \rfloor$ | $\lfloor p/7 \rfloor$ |

### 5.2 Exact Global Invariants, Cliques, and Global Delsarte LP ($D = 4, \dots, 18$)

| $D$ | $P_D$ | Target $P_D/(D+1)^2$ | $|S(D)|$ | $|S_{\mathrm{sym}}(D)|$ | $\omega_{\mathrm{sym}}$ | $\mathrm{LP}_{\mathrm{glob}}(D)$ | $\omega_{\mathrm{ord}}$ | Thm. 1 Dual Bnd | $|H_{\mathrm{sym}}|$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 60 | 1.67 | 1 | 1 | 1 | 1.0000 | 1 | 12.00 | 1 |
| 8 | 840 | 10.37 | 2 | 1 | 1 | 1.0000 | 2 | 168.00 | 1 |
| 10 | 2\,520 | 20.83 | 2 | 1 | 1 | 1.0000 | 2 | 72.00 | 1 |
| 11 | 27\,720 | 192.50 | 11 | 1 | 1 | 1.0000 | 3 | 158.40 | 1 |
| 13 | 360\,360 | 1\,838.57 | 75 | 3 | 2 | 2.0299 | 6 | 411.84 | 13 |
| 16 | 720\,720 | 2\,493.84 | 80 | 4 | 2 | 2.0299 | 8 | 823.68 | 26 |
| 17 | 12\,252\,240 | 37\,815.56 | 875 | 22 | 6 | 6.1397 | 15 | 2\,800.51 | 442 |
| 18 | 12\,252\,240 | 33\,939.72 | 875 | 22 | 6 | 6.1397 | 15 | 2\,800.51 | 442 |

*(Using $g_{11} \equiv 1$ from Lemma 1.4 tightens the analytic Dual Bound further by $5/11$: at $D = 16$ it is $374.40$, and at $D = 17, 18$ it is $1\,272.96$, compared to target $33\,939.72$.)*

### 5.3 Short-Window LP Phase Transition Verification (`short_window_and_sD.py`)

At $D = 10$ ($P_{10} = 2\,520$, $L = 121$, threshold $P_{10}/L = 20.8264$):
- **Actual $S(10)$** (empty in $(0, 121)$): $\Lambda_{121}(10) = 20.7982 < 20.8264$ (ratio $0.99865$).
- **Injecting a single one-sided witness $r_0 \in (0, 121)$** (leaving $-r_0 \notin S$!):
  - $r_0 = 36$: $\Lambda_{121} = 32.7881$ ($1.574\times P/L$),
  - $r_0 = 60$: $\Lambda_{121} = 34.1014$ ($1.637\times P/L$),
  - $r_0 = 84$: $\Lambda_{121} = 30.0000$ ($1.440\times P/L$),
  - $r_0 = 100$: $\Lambda_{121} = 25.1696$ ($1.209\times P/L$),
  - $r_0 = 114$: $\Lambda_{121} = 22.0874$ ($1.061\times P/L$).

### 5.4 Exact Least Positive Representatives $s(D)$, $s_{\mathrm{sym}}(D)$, and $s_{\mathrm{neg}}(D)$ for $D = 16, \dots, 36$ (`find_sD.cpp`)

| $D$ | $(D+1)^2$ | $s(D)$ | $s(D)/(D+1)^2$ | $s_{\mathrm{sym}}(D)$ | $s_{\mathrm{neg}}(D)$ |
|---:|---:|---:|---:|---:|---:|
| 16 | 289 | 17\,640 | 61.04 | 55\,440 | 10\,080 |
| 17–18 | 324–361 | 17\,640 | 54.44–48.86 | 720\,720 | 15\,120 |
| 19–21 | 400–484 | 52\,920 | 132.30–109.34 | 720\,720 | 32\,760 |
| 22–25 | 529–676 | 83\,160 | 157.20–123.02 | 720\,720 | 32\,760 |
| 26–28 | 729–841 | 100\,800 | 138.27–119.86 | 720\,720 | 32\,760 |
| 29–30 | 900–961 | 100\,800 | 112.00–104.89 | 1\,441\,440 | 32\,760 |
| 31 | 1\,024 | 100\,800 | 98.44 | 19\,819\,800 | 32\,760 |
| 32–36 | 1\,089–1\,369 | 100\,800 | 92.56–73.63 | 96\,576\,480 | 65\,520 |

Notice that for every $D \in [16, 36]$, $s_{\mathrm{neg}}(D) < s(D) \ll s_{\mathrm{sym}}(D)$ ($s_{\mathrm{sym}}(36)$ is $958\times$ larger than $s(36)$ and $70\,545\times$ larger than $(36+1)^2$).

---

## 6. Reproducibility (Strictly 1 CPU Core)

```bash
python3 research/second/differences/exact_lp_packing.py > research/second/differences/exact_lp_packing.txt
python3 research/second/differences/short_window_and_sD.py > research/second/differences/short_window_and_sD.txt
clang++ -O3 -std=c++17 research/second/differences/find_sD.cpp -o research/second/differences/find_sD
./research/second/differences/find_sD > research/second/differences/find_sD.txt
```
