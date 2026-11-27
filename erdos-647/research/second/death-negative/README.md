# Negative-Side Analysis of the First-Death Cutoff $d_*(n)$: Exact Tie Dichotomy, Localized Power-Law Tails on $\mathcal{A}_{K_{14}}(X)$, Composite-Cutoff Dominance, and Pointwise Obstructions

**Dialogue & scope.** This note attacks the negative side of Erdős–Selfridge #647 ($H_2$) through the **first-death cutoff** $d_*(n)$ where an integer $n > 24$ first fails the complete uncorrected divisor test $2 B_d(n - k) \le k + 2$, in direct dialogue with the constructive scans in [`research/second/death-positive/`](../death-positive/first_death_scan.txt) (`first_death_scan.txt`, `high_d_probe.txt`) and the square-shell / last-divisor analyses in [`square-shell/README.md`](../square-shell/README.md), [`last-divisor.md`](../divisors/last-divisor.md), and [`near-square.md`](../divisors/near-square.md). **No solution to the full pointwise problem $C(\infty) = 0$ is claimed.** Instead, we establish three new unconditional theorems, refute a concrete candidate invariant with an explicit verified arithmetic counterexample, and signpost the exact counterexamples blocking square-root-diagonal switching, overlap control, and gap arguments from settling the pointwise question.

**Summary of results.**
1. **Theorem 1 (Complete First-Death Tie Dichotomy & Explicit 73-Digit Counterexample to "$W_d(n) \le 1$ Globally"):** Writing $W_d(n)$ for the number of distinct shifts $1 \le k < n$ simultaneously failing $2 B_d$ on an integer $n$ that passed $2 B_{d - 1}$:
   - *(Universal ceiling)* **$0 \le W_d(n) \le 2$ for every $n > 0$ and every $d \ge 2$** (a triple tie requires $k_3 \ge k_1 + 2d \ge 2d + 1 > 2d - 2$, impossible).
   - *(Sharp elementary smooth-number ceiling)* Every double tie $W_d(n) = 2$ forces $\log n \ge c_0\, d^{\,1/\sqrt{e}}$ ($1/\sqrt{e} = 0.60653066\ldots$), proved in four elementary lines from Mertens' formula using $1/\sqrt{e} > 1/2$. Consequently **$W_d(n) \le 1$ strictly** across the entire bulk and square-root regime $d > C_0 (\log n)^{\sqrt{e}} = C_0 (\log n)^{1.64872\ldots}$, and exhaustively modulo $P_d$ for all $d \le 23$ — explaining why [`first_death_scan.txt`](../death-positive/first_death_scan.txt) and [`high_d_probe.txt`](../death-positive/high_d_probe.txt) observed `ties = 0` everywhere.
   - *(Exact arithmetic refutation of "$W_d(n) \le 1$ everywhere")* Double ties **do** exist: we construct and brute-force verify an explicit **73-digit integer $n$** (divisible by $360360$ and passing $2 B_{166}(n - k) \le k + 2$ for all $k \ge 1$) with **$W_{167}(n) = 2$** at shifts $k \in \{1, 168\}$.
2. **Theorem 2 (Unconditional Localized Power-Law Tail of $d_*(n)$ on Intervals, Progressions, and the 14-Prime Residual Locus $\mathcal{A}_{K_{14}}(X)$):** Replacing $2^{W_k}$ in [`stopped-transfer.md`](../stopped-transfer.md) Eq. (5) by the $D$-bounded squarefree divisor count $V^{\le D_{\mathrm{eff}}}$ and bounding the tilted overflow via **1D monotone likelihood-ratio coupling** ($u'_p / u_p = p^{1/L}$ increases in $p$ while $V^{\le D_{\mathrm{eff}}}$ decreases in prime sizes!) yields **unconditionally**:
   - *(Intervals & progressions, Theorem 2A)* For every interval $I$ of $X$ consecutive integers (gaining $1/M_0$ on any fixed residue mod $M_0 \le X^{1/4}$ supported on primes $\le (\log D)^4$) and **every** cutoff $e^{100} \le D \le \exp(\eta\sqrt{\log X})$,
     \[
     \#\bigl\{n \in I : d_*(n) > D\bigr\} \;\ll\; X \cdot D^{-c_{\mathrm{up}}},
     \]
     matching the `entropy/README.md` Theorem 1(2) lower bound $X \cdot D^{-2\kappa - \varepsilon}$ up to the constant in the exponent.
   - *(14-prime residual locus, Theorem 2B)* Coupling Theorem 2A on $(H, D]$ with a disjoint-prime Selberg $\Lambda^2$ upper-bound sieve on $(z_1, H] \cup (D, X^{1/100}]$ gives unconditionally for every branch $b \in \{16, 56, 120\}$ and $e^{100} \le D \le \exp(\eta_1\sqrt{\log X})$,
     \[
     \#\bigl\{n \in \mathcal{A}_{K_{14}}^{(b)}(X) : d_*(n) > D\bigr\} \;\ll\; \frac{X}{(\log X)^{14}}\, D^{-c_{\mathrm{up}}'},
     \]
     upgrading [`correlation/README.md`](../correlation/README.md) Theorem 2 on $\mathcal{A}_{K_{14}}(X)$ from $\exp(-c\sqrt{L/\log L})$ to $\exp(-c''\sqrt{L})$ and matching the observed concentration of all 34 certified 14-prime endpoints in [`joint-shell.jsonl`](../divisors/joint-shell.jsonl) at tiny cutoffs $d_*(n) \in [133, 1585]$.
3. **Theorem 3 (Unconditional Power-Saving Composite-Cutoff Dominance on `arithmetic-mean.md`'s Progression):**
   - For every prime $p$, the exact periodic death hazard satisfies $\lambda_p = \frac{1}{p}\bigl(\mathbb{E}_{S_u(p-1)}[|T_{p-1}|] - \mathbb{E}_{S_u(p-1)}[W_p^{\mathrm{tie}}]\bigr)$ (matching [`high_d_probe.txt`](../death-positive/high_d_probe.txt) to 6 decimal places), while unrestricted residues satisfy $\mathbb{E}_{r \bmod P_{d-1}}[|T_{d-1}(r)|] = 2 - \varphi(P_{d-1})/P_{d-1} < 2$ identically and $\sum_{p \le \sqrt{2X}} |\mathcal{R}_p \cap (X, 2X]| \le (2 + o(1)) X \log\log X$.
   - On [`arithmetic-mean.md`](../arithmetic-mean.md)'s progression $(X_0, X_0 e^W] \cap \{M \mid n\}$ (where $\mathbb{E}_{\mu_M}[N(n)] = (\kappa + o(1))\log X_0$), we prove **unconditionally** via Gallagher's quantitative Linnik theorem on $u = b q$ and a short-interval Shiu sandwich that the expected number of genuine violations whose threshold cutoff $d_{\lfloor k/2 \rfloor + 2}(n - k)$ is **prime** satisfies
     \[
     \mathbb{E}_{\mu_M}\bigl[N_{\mathrm{prime}}(n)\bigr] \;\ll\; (\log X_0)^{2/3}\,(\log\log X_0)^3 \;=\; o\bigl(\log X_0\bigr).
     \]
     Thus $100\%$ of the asymptotic violation mass comes from **composite** cutoffs $d$, explaining both [`high_d_probe.txt`](../death-positive/high_d_probe.txt)'s composite hazard takeover and the 30/34 composite first deaths among certified 14-prime integers.
4. **Section 4 (Pointwise Verdict & Signposted Counterexamples):** Explains the exact equivalence between $d_*(n) \le \lfloor \sqrt{n} \rfloor$ and #647 (modulo `correction_tie`), and signposts concrete counterexamples showing why square-root-diagonal switching, overlap control, and exact gap bounds cannot settle the pointwise question.

All computations, exhaustive checks through $d \le 23$, the 73-digit $W_{167}(n) = 2$ tie verification, and exponent checks are independently reproducible via [`verify_death_negative.py`](verify_death_negative.py).

---

## 1. Exact First-Death Algebra and Theorem 1 (The Complete Tie Dichotomy)

For $m \ge 1$ and $d \ge 1$, let $B_d(m) := \sum_{1 \le a \le d} \mathbf{1}_{a \mid m}$, and let $d_j(m)$ denote the $j$-th smallest positive divisor of $m$ ($d_1(m) = 1$, with $d_j(m) := +\infty$ if $j > \tau(m)$). Define the **uncorrected first-death cutoff** of any integer $n > 2$:
\[
d_*(n) \;:=\; \min\Bigl\{d \ge 2 : \exists\, 1 \le k < n \text{ with } 2 B_d(n - k) > k + 2\Bigr\}.
\]
Since $2 B_d(m) > k + 2 \iff B_d(m) \ge \lfloor k/2 \rfloor + 2 \iff d \ge d_{\lfloor k/2 \rfloor + 2}(m)$, we have the exact closed form
\[
d_*(n) \;=\; \min_{1 \le k < n}\; d_{\,\lfloor k/2 \rfloor + 2}(n - k),
\tag{1}
\]
and the exact raw death locus at cutoff $d$:
\[
\mathcal{R}_d \;:=\; \Bigl\{n = d t + k : t \ge 1,\;\; k \in \bigl\{2 B_{d - 1}(d t) - 2,\; 2 B_{d - 1}(d t) - 1\bigr\} \cap \mathbb{Z}_{\ge 1}\Bigr\}.
\]
Every $n \in \mathcal{R}_d$ satisfies $1 \le k < d t + k = n$ and $2 B_d(n - k) = 2 B_{d - 1}(d t) + 2 \ge k + 3 > k + 2$. Conversely, passing $2 B_{d - 1}$ and failing $2 B_d$ at shift $k$ forces $d \mid (n - k)$ ($n - k = d t$) and $2 B_{d - 1}(d t) \le k + 2 < 2 B_{d - 1}(d t) + 2$, i.e. $k \in \{2 B_{d - 1}(d t) - 2, 2 B_{d - 1}(d t) - 1\}$. Hence we have the **exact set identity** (for all $n \ge 2$ and $D \ge 2$) and **exact multiplicity bijection**:
\[
\bigl\{n \ge 2 : d_*(n) \le D\bigr\} \;=\; \bigcup_{d = 2}^{D} \mathcal{R}_d, \qquad
N_{\mathrm{uncorr}}(n) \;:=\; \#\bigl\{1 \le k < n : 2 B_{\lfloor \sqrt{n} \rfloor}(n - k) > k + 2\bigr\}
\;=\; \sum_{d = 2}^{\lfloor \sqrt{n} \rfloor} \operatorname{mult}_{\mathcal{R}_d}(n).
\tag{2}
\]
- **Parity collapse for $d \ge 3$:** At $d = 2$, $B_1(2t) = 1$ forces $k = 1$, so $\mathcal{R}_2 = \{2t + 1 : t \ge 1\}$ kills every odd integer $\ge 3$. Consequently every survivor of $d = 2$ is **even**, collapsing the two-point set for all $d \ge 3$ to the **unique single point** $k = 2 B_{d - 1}(d t) - 2 + (d t \bmod 2)$ (matching [`first_death_scan.cpp`](../death-positive/first_death_scan.cpp) line 171).
- **Square correction at $t = d$:** At $m = d^2$ ($t = d$), $C_d(d^2) = 2 B_d(d^2) - 1 = 2 B_{d - 1}(d^2) + 1 = \tau(d^2)$, so failing $C_d(d^2) > k + 2$ while passing $2 B_{d - 1}$ collapses the two-point set to the single point $k = \tau(d^2) - 3$, while the remaining point $k = \tau(d^2) - 2$ is precisely the `correction_tie` locus $n = d^2 + \tau(d^2) - 2$ of [`square-shell/README.md`](../square-shell/README.md) (already excluded for all $1024 \le d \le 10^{40}$ and all prime powers $d = q^e$ with $e \le 9.33\times 10^{20}$). Outside `correction_tie`, `criterion44` of [`square-shell/README.md`](../square-shell/README.md) gives for all $n \ge 44^2 = 1936$:
  \[
  d_*(n) \;>\; \lfloor \sqrt{n} \rfloor \quad\Longleftrightarrow\quad n \text{ is a genuine witness to Erdős–Selfridge \#647}.
  \tag{3}
  \]

For any $n > 0$ with $d_*(n) = d$, let $W_d(n) := \#\{1 \le k < n : 2 B_d(n - k) > k + 2\}$ be its **first-death tie multiplicity** (the number of shifts simultaneously crossing their budget at cutoff $d$).

**Theorem 1 (Exact First-Death Tie Dichotomy).**
1. *(Universal upper bound)* For **every** integer $n > 0$ and **every** cutoff $d \ge 2$,
   \[
   W_d(n) \;\le\; 2.
   \tag{4}
   \]
2. *(Sharp elementary smooth-number ceiling on double ties)* There exist absolute constants $c_0, C_0 > 0$ such that every positive integer $n$ attaining $W_d(n) = 2$ at cutoff $d \ge 2$ satisfies
   \[
   \log n \;\ge\; c_0\, d^{\,1/\sqrt{e}} \;=\; c_0\, d^{\,0.60653066\ldots}, \qquad\text{equivalently}\qquad
   d \;\le\; C_0\, (\log n)^{\sqrt{e}} \;=\; C_0\, (\log n)^{1.64872127\ldots}.
   \tag{5}
   \]
   In particular, **no integer $n$ can ever exhibit a first-death tie in the bulk or square-root regime** $d > C_0(\log n)^{\sqrt{e}}$. Moreover, exhaustive enumeration of $S_u(d) := \{r \bmod P_d : \forall\, k \ge 1,\, 2 B_d(r - k) \le k + 2\}$ verifies **$W_d(n) \le 1$ identically for all $2 \le d \le 23$** (covering all $P_{23} = 5{,}354{,}228{,}880$ residue classes).
3. *(Explicit arithmetic refutation of "$W_d(n) \le 1$ globally")* Double first-death ties **do exist**: at cutoff **$d = 167$**, the explicit 73-digit positive integer
   \[
   n_0 \;=\; 2886467016695152759792376192706789992724890505891642629695749852810720000 \;<\; P_{167},
   \]
   defined modulo $P_{167}$ by
   - $n_0 \equiv 0 \pmod{p^{e_p}}$ ($e_p = \lfloor \log 166 / \log p \rfloor$) for $p \in \{2, 3, 5, 11, 13, 41, 83, 163\}$,
   - $n_0 \equiv 168 \pmod{p^{e_p}}$ for all remaining 30 primes $p \le 166$, and
   - $n_0 \equiv 1 \pmod{167}$

   satisfies $360360 \mid n_0$, passes $2 B_{166}(n_0 - k) \le k + 2$ for **every** $k \ge 1$ ($n_0 \in S_u(166)$), and fails $2 B_{167}(n_0 - k) > k + 2$ at **exactly two shifts** $k \in \{1, 168\}$ ($B_{167}(n_0 - 1) = 2 \implies 2 B_{167} = 4 > 3$, and $B_{167}(n_0 - 168) = 86 \implies 2 B_{167} = 172 > 170$), giving **$W_{167}(n_0) = 2$** (and $W_{167}(n_0 + t P_{167}) = 2$ for every $t \ge 0$).

*Proof of Theorem 1.*
**Part 1:** Suppose $W_d(n) \ge 3$ with failing shifts $1 \le k_1 < k_2 < k_3$. Since $d \mid (n - k_i)$ for $i = 1, 2, 3$, we have $d \mid (k_2 - k_1)$ and $d \mid (k_3 - k_2)$, forcing $k_3 \ge k_1 + 2d \ge 2d + 1$. Yet for every $m$ and every $k \ge 2d - 2$, $2 B_d(m) \le 2d \le k + 2$, so no shift $k \ge 2d - 2$ can fail $2 B_d$. Contradiction.

**Part 2:** Suppose $W_d(n) = 2$ with failing shifts $1 \le k_1 < k_2$. Then $d \mid (k_2 - k_1)$ gives $k_2 \ge k_1 + d \ge d + 1$, and passing $2 B_{d - 1}$ while failing $2 B_d$ at $k_2$ forces $m := n - k_2 > 0$ to satisfy $2 B_{d - 1}(m) \ge k_2 + 1 \ge d + 2$, i.e. $B_{d - 1}(m) \ge \frac{d + 2}{2}$. For sufficiently large $d$, set $y := e^{-C_1} d^{\,1/\sqrt{e}}$ with a fixed large constant $C_1 > 0$. Because $1/\sqrt{e} = 0.6065\ldots > 1/2$, we have $y > \sqrt{d - 1}$, so no integer in $\{1, \dots, d - 1\}$ can be divisible by two distinct primes $> y$. Hence the multiples in $\{1, \dots, d - 1\}$ of primes $p \in (y, d - 1]$ with $p \nmid m$ are pairwise disjoint and none of them divide $m$:
\[
\frac{d + 2}{2} \;\le\; B_{d - 1}(m) \;\le\; (d - 1) - \sum_{\substack{y < p \le d - 1 \\ p \nmid m}} \left\lfloor \frac{d - 1}{p} \right\rfloor
\;=\; (d - 1) - \sum_{y < p \le d - 1} \left\lfloor \frac{d - 1}{p} \right\rfloor + \sum_{\substack{y < p \le d - 1 \\ p \mid m}} \left\lfloor \frac{d - 1}{p} \right\rfloor.
\]
By Mertens' theorem, $\sum_{y < p \le d - 1} 1/p = \log\frac{\log(d - 1)}{\log y} + O(\frac{1}{\log d}) = \frac{1}{2} + \frac{C_1\sqrt{e}}{\log d} + O(\frac{1}{\log d})$, while $\pi(d - 1) = O(d/\log d)$. Fixing $C_1$ sufficiently large makes $(d - 1) - \sum_{y < p \le d - 1} \lfloor (d - 1)/p \rfloor \le (\frac{1}{2} - \frac{1}{\log d}) d$, whence
\[
\frac{d}{\log d} \;\le\; \sum_{\substack{y < p \le d - 1 \\ p \mid m}} \frac{d}{p}
\;\le\; \frac{d}{y \log y} \sum_{\substack{y < p \le d - 1 \\ p \mid m}} \log p
\;\le\; \frac{d\,\log m}{y \log y}.
\]
Canceling $d$ and using $\log y \sim \frac{1}{\sqrt{e}}\log d$ gives $\log n > \log m \ge \frac{y \log y}{\log d} \ge c_0\, d^{1/\sqrt{e}}$ with $c_0 = \frac{1}{2} e^{-C_1 - 1/2} > 0$, proving (5). (Small $d$ are absorbed into $c_0, C_0$ since $W_d(n) \le 1$ for $d \le 23$.)

**Part 3:** Direct brute-force divisibility verification on the constructed 73-digit integer $n_0$ across all $1 \le k \le 338$ is carried out in [`verify_death_negative.py`](verify_death_negative.py) (for $k \ge 334 = 2\cdot 167$, $2 B_{167}(n_0 - k) \le 334 \le k + 2$ automatically; and $v_2(n_0) \ge 7, v_3(n_0) \ge 4, v_5(n_0) \ge 3, v_7(n_0) = v_7(168) = 1, v_{11}(n_0) \ge 2, v_{13}(n_0) \ge 2$ gives $360360 \mid n_0$). $\square$

---

## 2. Theorem 2: Unconditional Power-Law Tail of $d_*(n)$ on Intervals, Progressions, and the 14-Prime Residual Locus $\mathcal{A}_{K_{14}}(X)$

Note a subtle distinction between [`stopped-transfer.md`](../stopped-transfer.md) Eq. (5) and the first-death tail $\{d_*(n) > D\}$: in [`stopped-transfer.md`](../stopped-transfer.md) Eq. (5), the violation event $Z_k(a) 2^{W_k} > k + 2$ counts all squarefree products of primes in $(H, z]$, whose size can exceed $z$ when $W_k \ge 2$. Thus Eq. (5) alone bounds actual witnesses ($\tau(n - k) \le k + 2$), but does **not** directly bound $\{d_*(n) > D\}$ at $z = D$ without losing a factor $\log\log D$ in the exponent. Replacing $2^{W_k}$ by the **$D$-bounded** squarefree divisor count $V^{\le D_{\mathrm{eff}}}$ and bounding the exponential tilt via **1D monotone likelihood-ratio coupling** recovers the **exact power-law tail $D^{-c_{\mathrm{up}}}$** for $d_*(n)$ directly — both globally and on the 14-prime residual locus $\mathcal{A}_{K_{14}}(X)$.

**Theorem 2 (Unconditional Localized Power-Law Tail of $d_*(n)$).** *There exist absolute constants $\eta, \eta_1, c_{\mathrm{up}}, c_{\mathrm{up}}' > 0$ such that:*
1. *(Intervals & growing progressions, Theorem 2A)* *For every interval $I$ of $X$ consecutive integers (and gaining a factor $1/M_0$ on any fixed residue modulo $M_0 \le X^{1/4}$ supported on primes $\le (\log D)^4$) and every cutoff $D$ in $e^{100} \le D \le \exp(\eta\sqrt{\log X})$,*
   \[
   \#\bigl\{n \in I : d_*(n) > D\bigr\} \;\ll\; X \cdot D^{-c_{\mathrm{up}}} \;=\; X \exp\!\bigl(-c_{\mathrm{up}}\log D\bigr).
   \tag{6}
   \]
   *(In fact, at most $O(X D^{-c_{\mathrm{up}}})$ integers in $I$ have $\le c_1 \log D$ shifts in $1 \le k \le (\log D)^4$ dying at cutoff $\le D$.)*
2. *(14-prime residual locus, Theorem 2B)* *For each of the three mandatory 14-prime witness branches $b \in \{16, 56, 120\}$ (defining $\mathcal{A}_{K_{14}}^{(b)}(X)$ as the set of $n \in (X, 2X]$ on branch $b$ whose 14 compulsory cofactors $(n - k)/D_k$ are all genuinely prime) and every $e^{100} \le D \le \exp(\eta_1\sqrt{\log X})$,*
   \[
   \#\Bigl\{n \in \mathcal{A}_{K_{14}}^{(b)}(X) : d_*(n) > D\Bigr\}
   \;\ll\; \frac{X}{(\log X)^{14}}\, D^{-c_{\mathrm{up}}'}
   \;=\; \frac{X}{(\log X)^{14}}\,\exp\!\bigl(-c_{\mathrm{up}}'\log D\bigr).
   \tag{7}
   \]

### Proof of Theorem 2

**Part 1 (Monotone tilt-coupling for $V^{\le D_{\mathrm{eff}}}$).**
Put $L := \log D \le \eta\sqrt{\log X}$, $H := \lfloor L^4 \rfloor$, and apply Lemma 1 of [`research/dialectic/obstruction.md`](../../dialectic/obstruction.md) with scale parameter $\sqrt{H} = L^2$, $\theta = 1/3$, and $z_1 = \lfloor L^{1/(15s)} \rfloor$ ($s \ge 20$ fixed). Set $M_1 := \prod_{p \le z_1} p = \exp(O(z_1)) = D^{o(1)}$, and put $D_{\mathrm{eff}} := \lfloor D / M_1 \rfloor = D^{1 - o(1)}$ (so $\log D_{\mathrm{eff}} = (1 - o(1)) L$). Partition $I$ by residues $a \bmod M_1$ (merging with $a_0 \bmod M_0$ if present). On a fixed class $n \equiv a \pmod{M_1}$, define $Z_k(a) := 2^{\#\{p \le z_1 : p \mid (a - k)\}}$ and the **$D$-bounded** squarefree divisor count on $(H, D]$:
\[
V_k^{\le D_{\mathrm{eff}}}(n) \;:=\; \sum_{\substack{t \le D_{\mathrm{eff}},\; \mu^2(t) = 1 \\ P^-(t) > H}} \mathbf{1}_{t \mid (n - k)}, \qquad
I_k^{\le D}(n) \;:=\; \mathbf{1}\bigl\{Z_k(a)\, V_k^{\le D_{\mathrm{eff}}}(n) > k + 2\bigr\}.
\]
Every divisor of $\operatorname{rad}((n - k)_{\le z_1})$ is $\le M_1$ and coprime to every $t$ in $V_k^{\le D_{\mathrm{eff}}}$, so their products are distinct divisors of $n - k$ of size $\le M_1 D_{\mathrm{eff}} \le D$. Hence **$B_D(n - k) \ge Z_k(a)\, V_k^{\le D_{\mathrm{eff}}}(n)$ pointwise**; whenever $I_k^{\le D}(n) = 1$, we have $2 B_D(n - k) > 2(k + 2) > k + 2$, certifying $d_*(n) \le D$!

In the independent prime-residue model on $(H, D]$ (cap $1$), each $V_k^{\le D_{\mathrm{eff}}}$ has common marginal $V$ satisfying:
- $\mathbb{E}[V] = \sum_{t \le D_{\mathrm{eff}},\, \mu^2(t)=1,\, P^-(t) > H} \frac{1}{t} = (e^{-\gamma} + o(1)) \frac{\log D_{\mathrm{eff}}}{\log H} \asymp \frac{L}{\log H} =: B_0$ (by [`full-divisor-period.md`](../full-divisor-period.md) Eq. (3));
- $\mathbb{E}[V^2] \le \mathbb{E}[4^{W_k}] \ll B_0^3$.

Exactly as in [`stopped-transfer.md`](../stopped-transfer.md) line 91, the band $V \in [B_0/10,\, H/(10(\log H)^2)]$ carries $\ge \frac{1}{2} B_0$ of $\mathbb{E}[V]$, and Lemma 1 of [`obstruction.md`](../../dialectic/obstruction.md) gives $\ge c_5 V \log H$ violating shifts $k \le H$ for each $V$ in this band; averaging yields $\sum_{k \le H} \mathbb{E}[I_k^{\le D}] \ge c_6 L$ uniformly in $a$. Select a minimal initial segment $1 \le k \le H'$ whose mean $\lambda := \sum_{k = 1}^{H'} \mathbb{E}[I_k^{\le D}]$ lies in $[c_6 L / 2,\, c_6 L / 2 + 1]$.

To run the stopped inclusion–exclusion expansion of [`stopped-transfer.md`](../stopped-transfer.md) lines 93–95 on $I_k^{\le D}/2$, the **only** new estimate needed is the tilted marginal sum $\sum_{k = 1}^{H'} \mathbb{E}_{\mathrm{tilt}}[I_k^{\le D} e^{S_k / L}] = O(L)$ (with $S_k := \sum_{H < p \le D,\, p \mid (n - k)} \log p$, under at most one fixed external tilt $e^{S_j / L}$ for an unfinished label $j$). At each prime $p \in (H, D]$, for $k \ne j$ the three outcomes $\{p \mid n - j\}$, $\{p \mid n - k\}$, and neither have weights $\frac{p^{1/L}}{p}, \frac{p^{1/L}}{p}, \frac{p - 2}{p}$, so the exact tilted odds of $p \mid (n - k)$ are
\[
u_p^{\mathrm{exact}} \;=\; \frac{p^{1/L}}{p - 2 + p^{1/L}} \;\le\; \frac{p^{1/L}}{p - 1} \;=\; p^{1/L}\, u_p \;=:\; u'_p, \qquad u_p := \frac{1}{p - 1}
\]
(and for $k = j$, the exact tilted odds equal $u'_p$). Because $I_k^{\le D}$ is **increasing** in the prime indicators $\{\mathbf{1}_{p \mid (n - k)}\}_{H < p \le D}$, replacing $u_p^{\mathrm{exact}}$ by $u'_p$ only increases $\mathbb{E}_{\mathrm{tilt}}[I_k^{\le D}]$ (while the tilt normalizations are $O(1)$). Write $h := \sum_{H < p \le D} u_p \sim \log L$ and $h' := \sum_{H < p \le D} u'_p = h + O(1)$ (since $\sum_{p \le D} (p^{1/L} - 1)/(p - 1) = O(1)$), and define probability measures $\nu(p) := u_p / h$ and $\nu'(p) := u'_p / h'$ on primes $p \in (H, D]$.

**Key monotone-coupling step:** The likelihood ratio $\frac{\nu'(p)}{\nu(p)} = \frac{h}{h'}\, p^{1/L}$ is **strictly increasing** in $p \in (H, D]$. Hence $\nu'$ stochastically dominates $\nu$ on $\mathbb{R}$, so for every $t \ge 1$ there exists a monotone coupling of i.i.d. draws $(P_1, \dots, P_t) \sim \nu^{\otimes t}$ and $(P'_1, \dots, P'_t) \sim \nu'^{\otimes t}$ with $P'_i \ge P_i$ almost surely for all $1 \le i \le t$. Now define, for any tuple $(p_1, \dots, p_t) \in (H, D]^t$,
\[
F_k(p_1, \dots, p_t) \;:=\; \mathbf{1}\!\left\{\#\Bigl\{S \subseteq \{1, \dots, t\} : \prod_{i \in S} p_i \le D_{\mathrm{eff}}\Bigr\} > \frac{k + 2}{Z_k(a)}\right\}.
\]
Clearly $F_k$ is **coordinatewise decreasing** in $(p_1, \dots, p_t)$ (increasing any $p_i$ strictly enlarges every subset product containing $p_i$), and agrees with $I_k^{\le D}$ whenever $p_1, \dots, p_t$ are pairwise distinct! Hence for every $t \ge 0$,
\[
\mathbb{E}_{\nu'^{\otimes t}}\bigl[F_k(P'_1, \dots, P'_t)\,\mathbf{1}_{\text{distinct}}\bigr]
\;\le\; \mathbb{E}_{\nu'^{\otimes t}}\bigl[F_k(P'_1, \dots, P'_t)\bigr]
\;\le\; \mathbb{E}_{\nu^{\otimes t}}\bigl[F_k(P_1, \dots, P_t)\bigr]
\;\le\; \mathbb{E}_{\nu^{\otimes t}}\bigl[F_k\,\mathbf{1}_{\text{distinct}}\bigr] + \binom{t}{2}\sum_{H < p \le D} \frac{u_p^2}{h^2}.
\]
Take $C_7 := 20$: since $h' = \log L + O(1)$, the tail $t > C_7 \log L$ has Poisson mass $\sum_{t > C_7 \log L} e^{-h'}(h')^t/t! \le L^{-20}$, while on $0 \le t \le C_7 \log L$ we have $(h'/h)^t \le C_8$ uniformly and $\prod_{H < p \le D}(1 - x'_p) \asymp e^{-h'} \asymp e^{-h}$. Summing over $t \ge 0$ gives, uniformly for every $1 \le k \le H'$,
\[
\mathbb{E}_{\mathrm{tilt}}\bigl[I_k^{\le D} e^{S_k / L}\bigr]
\;\ll\; \mathbb{E}\bigl[I_k^{\le D}\bigr] \;+\; \sum_{t = 2}^{\infty} \frac{e^{-h} h^t}{t!}\binom{t}{2}\sum_{H < p \le D}\frac{u_p^2}{h^2} \;+\; L^{-20}
\;\ll\; \mathbb{E}\bigl[I_k^{\le D}\bigr] \;+\; \frac{1}{H \log H}.
\]
Summing over all $1 \le k \le H' \le H = L^4$ yields $\sum_{k = 1}^{H'} \mathbb{E}_{\mathrm{tilt}}[I_k^{\le D} e^{S_k / L}] \ll \lambda + \frac{1}{\log H} = O(L)$! Negative association of the increasing events $I_k^{\le D}$ and the stopped expansion of [`stopped-transfer.md`](../stopped-transfer.md) lines 93–95 then apply **verbatim** (the normalized rounding error is $X^{-3/4 + o(1)} e^{C_8 L^2} = o(e^{-A L})$ for small $\eta > 0$), proving (6).

**Part 2 (Disjoint-prime Selberg $\Lambda^2$ coupling on $\mathcal{A}_{K_{14}}^{(b)}(X)$).**
Fix branch $b \in \{16, 56, 120\}$ ($n \equiv R_b \pmod{M_b}$, $M_b \in \{48, 4800, 1200\}$) and $e^{100} \le D \le \exp(\eta_1\sqrt{\log X})$ ($\eta_1 > 0$ small). Put $z_{\mathrm{sel}} := X^{1/100}$ and partition primes into three **pairwise disjoint** sets:
1. $p \le z_1$: fixed by $a \bmod \operatorname{lcm}(M_b, M_1)$. Restricting to residue classes $a$ for which none of the 14 compulsory cofactors $u_k(n) = (n - k)/D_k$ ($k \in K_{14}$) vanishes mod $p$ ($p \le z_1$) retains density $\prod_{p \le z_1}(1 - \nu_b(p)/p) \asymp (\log z_1)^{-14}$.
2. $p \in (H, D]$: handled on each admissible class $a$ by Part 1's pointwise stopped-expansion upper bound $B_a^+(n) \ge \prod_{k = 1}^{H'}(1 - I_k^{\le D}(n)/2) \ge \mathbf{1}_{d_*(n) > D}$, with model expectation $\mathbb{E}_*[B_a^+] \ll e^{-\lambda/2} \ll D^{-c_{\mathrm{up}}}$ and at most $\exp(C_8 L^2) \le X^{1/10}$ congruence monomials (taking $C_8 \eta_1^2 < 1/10$).
3. $\mathcal{P}_{\mathrm{sel}} := (z_1, H] \cup (D, z_{\mathrm{sel}}]$ (**100% disjoint** from $[2, z_1]$ and $(H, D]$!): every $n \in \mathcal{A}_{K_{14}}^{(b)}(X)$ has all 14 compulsory cofactors prime $> z_{\mathrm{sel}}$, hence coprime to $\prod_{p \in \mathcal{P}_{\mathrm{sel}}} p$. Apply Selberg's $\Lambda^2$ upper-bound sieve of level $D_{\mathrm{sel}} := X^{1/10}$ to the 14-form product $\prod_{k \in K_{14}} u_k(n)$ over $\mathcal{P}_{\mathrm{sel}}$, obtaining a pointwise nonnegative weight $W_{\mathrm{Sel}}(n) \ge \mathbf{1}_{\gcd(\prod u_k,\, \prod_{\mathcal{P}_{\mathrm{sel}}} p) = 1}$ with $\le D_{\mathrm{sel}} (\log X)^{O(1)} \le X^{1/9}$ congruence terms (all on $\mathcal{P}_{\mathrm{sel}}$) and model expectation
   \[
   \mathbb{E}_*[W_{\mathrm{Sel}}] \;\ll\; \prod_{p \in \mathcal{P}_{\mathrm{sel}}}\left(1 - \frac{14}{p}\right)
   \;\asymp\; \left(\frac{\log z_1}{\log H}\right)^{14}\left(\frac{\log D}{\log X}\right)^{14}.
   \]
Because both $W_{\mathrm{Sel}}(n) \ge 0$ and $B_a^+(n) \ge 0$ are pointwise nonnegative on disjoint prime sets, multiplying them gives a pointwise upper bound on $\mathbf{1}_{n \in \mathcal{A}_{K_{14}}^{(b)}(X),\, d_*(n) > D}$ whose CRT rounding error summed over $M_1 \le X^{o(1)}$, $X^{1/9}$ Selberg terms, and $X^{1/10}$ stopped-expansion monomials is $O(X^{1/3}) = o(\frac{X}{(\log X)^{14}} D^{-c_{\mathrm{up}}})$. The main term across all admissible classes $a$ is
\[
\ll\; X \cdot \frac{1}{(\log z_1)^{14}} \cdot \left(\frac{\log z_1}{\log H}\right)^{14}\left(\frac{\log D}{\log X}\right)^{14} \cdot D^{-c_{\mathrm{up}}}
\;=\; \frac{X}{(\log X)^{14}} \left(\frac{L}{4\log L}\right)^{14} e^{-c_{\mathrm{up}} L}
\;\ll\; \frac{X}{(\log X)^{14}}\, D^{-c_{\mathrm{up}}'}
\]
for $c_{\mathrm{up}}' := c_{\mathrm{up}} / 2 > 0$, proving (7). $\square$

---

## 3. Theorem 3: Exact Prime-Step Hazard and Unconditional Composite-Cutoff Dominance

In [`research/second/death-positive/high_d_probe.txt`](../death-positive/high_d_probe.txt), composite cutoffs (`haz_C`) account for $60\text{--}90\%$ of the death hazard at $d \in [128, 2047]$, and among the 34 certified 14-prime endpoints in [`joint-shell.jsonl`](../divisors/joint-shell.jsonl), **30/34 (88.2%)** die at a composite cutoff $d_*(n) = g \cdot p$ ($g \mid k$, e.g. $133 = 7\cdot 19$ at $k = 14$, $155 = 5\cdot 31$ at $k = 15$, $301 = 7\cdot 43$ at $k = 7$). We now prove unconditionally that this composite dominance is asymptotic **$100\%$**.

**Proposition 3.1 (Exact Prime-Step Periodic Hazard & Elementary Prime-Cutoff Deficit).**
1. *(Exact periodic prime hazard)* For every prime $p \ge 2$ and $r \in S_u(p - 1)$, let $T_{p - 1}(r) := \{1 \le k \le 2p - 3 : 2 B_{p - 1}(r - k) \in \{k + 1, k + 2\}\}$ be its set of tight shifts. Because $\gcd(p, P_{p - 1}) = 1$, lifting from $S_u(p - 1)$ to $S_u(p)$ yields the exact identity
   \[
   \lambda_p \;:=\; 1 - \frac{|S_u(p)|}{p\,|S_u(p - 1)|}
   \;=\; \frac{1}{p}\Bigl(\mathbb{E}_{r \in S_u(p - 1)}\bigl[|T_{p - 1}(r)|\bigr] \;-\; \mathbb{E}_{r \in S_u(p - 1)}\bigl[\mathbf{1}_{W_p = 2}\bigr]\Bigr)
   \tag{8}
   \]
   (where the second term vanishes identically for $p \le 23$, matching [`high_d_probe.txt`](../death-positive/high_d_probe.txt) lines 7–19 to six decimal places: $p\,\lambda_p = \mathbb{E}[|T_{p - 1}|] = 4, 5, 5.5, 6.1818, 6.0625$ at $p = 5, 7, 11, 13, 17$).
2. *(Exact unrestricted tight-shift mean & global prime-cutoff count)* Averaged over **all** $r \bmod P_{d - 1}$ ($d \ge 2$), $\mathbb{E}_{r \bmod P_{d - 1}}[|T_{d - 1}(r)|] = 2 - \frac{\varphi(P_{d - 1})}{P_{d - 1}} < 2$ identically (each residue $m \bmod P_{d - 1}$ has a unique value $b = B_{d - 1}(m) \ge 1$, contributing to $k \in \{2b - 2, 2b - 1\} \cap \mathbb{Z}_{\ge 1}$). Similarly, each integer $m \ge 1$ has at most $\omega(m)$ prime divisors, each sitting at a unique rank $j = B_p(m)$ and therefore generating at most $2$ prime-cutoff violations; summing over $(X, 2X]$ gives
   \[
   \sum_{p \le \sqrt{2X}} \bigl|\mathcal{R}_p \cap (X, 2X]\bigr| \;\le\; \bigl(2 + o(1)\bigr) X \log\log X
   \qquad\text{vs.}\qquad
   \sum_{d = 2}^{\lfloor \sqrt{2X} \rfloor} \bigl|\mathcal{R}_d \cap (X, 2X]\bigr| \;=\; \bigl(1 + o(1)\bigr) X \log X.
   \tag{9}
   \]

On a progression $M \mid n$, small prime factors boost $|T_{d - 1}|$ above $2$ (reaching $7.67$ at $d = 1024$ in [`high_d_probe.txt`](../death-positive/high_d_probe.txt)). Nevertheless, on the exact progression $(X_0, X_0 e^W] \cap \{M \mid n\}$ of [`research/second/arithmetic-mean.md`](../arithmetic-mean.md) ($L := \log X_0$, $W := \sqrt{L}$, $y := \lfloor L/(\log L)^4 \rfloor$, $K := \lfloor L^{3.1} \rfloor$, harmonic probability measure $\mu_M$, where $\mathbb{E}_{\mu_M}[N(n)] = (\kappa + o(1)) L$), we prove an unconditional power saving for prime-cutoff violations:

**Theorem 3 (Unconditional Power-Saving Composite-Cutoff Dominance on $M \mid n$).** *Let $N_{\mathrm{prime}}(n) := \#\bigl\{1 \le k < n : \tau(n - k) > k + 2 \text{ and } d_{\lfloor k/2 \rfloor + 2}(n - k) \text{ is prime}\bigr\}$. Then unconditionally on $(X_0, X_0 e^W] \cap \{M \mid n\}$,*
\[
\mathbb{E}_{\mu_M}\bigl[N_{\mathrm{prime}}(n)\bigr] \;\ll\; L^{2/3}\,(\log L)^3 \;=\; o(L).
\tag{10}
\]
*Hence $1 - O(L^{-1/3}(\log L)^3) \to 100\%$ of all actual violations on $M \mid n$ have a **composite** threshold cutoff $d_{\lfloor k/2 \rfloor + 2}(n - k)$.*

### Proof of Theorem 3

By [`arithmetic-mean.md`](../arithmetic-mean.md) line 89, shifts $k > K$ contribute $o(1)$ to $\mathbb{E}_{\mu_M}[N(n)]$. Fix $1 \le k \le K$ and write $n - k = g_k u$ ($g_k = \prod_{p \in \mathcal{P}} p^{v_p(k)}$, $q_k = M/g_k$, $u \equiv -k/g_k \pmod{q_k}$, $(u, M) = 1$). Notice that no prime $p \le y$ can be $d_{\lfloor k/2 \rfloor + 2}(n - k)$: if $p \le y$ divides $n - k$, then $B_p(n - k) = B_p(g_k) \le \tau(k) \le \frac{k + 2}{2}$. Thus any prime threshold divisor $p \le \sqrt{n - k}$ must satisfy $p > y$ and $p \mid u$.

**Step 1 (Transfer to unrestricted $(u, M) = 1$ via Gallagher on the largest prime factor).**
Take $Z_0 := \exp(L / (C \log L))$ as in [`arithmetic-mean.md`](../arithmetic-mean.md) lines 30–37; $Z_0$-smooth $u$ and $u$ divisible by $p^2$ ($p > Z_0$) contribute $O(K L^{-10}) = o(1)$. Every remaining $u$ factors uniquely as $u = b q$ with $q = P^+(u) > Z_0$ prime and $q > P^+(b)$. The indicator $F_k^{\mathrm{pr}}(u) := \mathbf{1}\{\exists\, p \mid u,\, y < p \le \sqrt{g_k u} : 2 B_{p - 1}(g_k u) \in \{k + 1, k + 2\}\}$ satisfies $F_k^{\mathrm{pr}}(b q) \le F_k^{\mathrm{pr}, <}(b) + F_k^{\mathrm{pr}, =}(b, q)$, where:
- $F_k^{\mathrm{pr}, <}(b) := \mathbf{1}\{\exists\, p \mid b,\, p > y : 2 B_{p - 1}(g_k b) \in \{k + 1, k + 2\}\}$ is **independent of $q$** (since $q > P^+(b) \ge p$ cannot divide any divisor $< p$ of $g_k b q$);
- $F_k^{\mathrm{pr}, =}(b, q) := \mathbf{1}\{q \le g_k b \text{ and } 2 B_{q - 1}(g_k b) \in \{k + 1, k + 2\}\}$ restricts $q$ (for each fixed $b$) to a **single contiguous interval** $(I_1(b, k), I_2(b, k)]$ because $q \mapsto B_{q - 1}(g_k b)$ is monotone increasing!

Hence Gallagher's quantitative Linnik theorem ([`arithmetic-mean.md`](../arithmetic-mean.md) line 37, applied to at most two interval endpoints per $b$) transfers both terms uniformly in $k \le K$ with total error $o(1)$:
\[
\mathbb{E}_{\mu_M}\bigl[N_{\mathrm{prime}}(n)\bigr]
\;\le\; \frac{1 + o(1)}{v W} \sum_{y < p \le P_{\max}} \frac{1}{p} \sum_{\substack{w \in U_+ / p \\ (w, M) = 1}} \frac{1}{w} \sum_{k = 1}^K \mathbf{1}_{2 B_{p - 1}(g_k w) \in \{k + 1, k + 2\}} + o(1),
\]
where $U_+ = (X_0/(2K), X_0 e^W]$, $P_{\max} := \sqrt{2 K X_0 e^W}$, and we substituted $u = p w$ using the exact identity $B_{p - 1}(g_k p w) = B_{p - 1}(g_k w)$ (valid for every prime $p$ and every $w \ge 1$, even if $p \mid w$, since every $a < p$ is coprime to $p$).

**Step 2 (Splitting the prime sum at $K^2$ and $p_2 := \exp(L^{2/3})$).**
1. *$y < p \le K^2 = L^{6.2}$:* Since $B_{p - 1}(g_k w) \le \tau(g_k)\tau(w_{(y, K^2]})$, the inner $k$-sum is $\le f_{\mathcal{P}}(2\tau(w_{(y, K^2]})) \ll \tau(w_{(y, K^2]})(\log L)^2$. By Shiu's theorem on $\tau(w_{(y, K^2]})\mathbf{1}_{(w, M) = 1}$, $\frac{1}{v W}\sum_{w \in U_+/p,\, (w, M) = 1} \frac{\tau(w_{(y, K^2]})}{w} = O(1)$ uniformly; summing $\frac{1}{p}$ over $y < p \le K^2$ ($\log 6.2 + o(1)$) contributes $O((\log L)^2)$.
2. *$K^2 < p \le p_2 := \exp(L^{2/3})$:* Bound the $k$-sum trivially by $f_{\mathcal{P}}(2 B_{p - 1}(w)) \ll B_{p - 1}(w)(\log L)^2$. Expanding $B_{p - 1}(w) = \sum_{b < p,\, (b, M) = 1} \mathbf{1}_{b \mid w}$ with $w = b r$ (here $p b < \exp(2 L^{2/3}) = X_0^{o(1)}$, so Möbius inversion gives $\frac{1}{v W}\sum_{r \in U_+/(p b),\, (r, M) = 1} \frac{1}{r} = 1 + o(1)$) yields $\frac{1}{v W}\sum_w \frac{B_{p - 1}(w)}{w} \ll v \log p \ll (\log p)/\log L$. Summing $\frac{(\log p)(\log L)}{p}$ over $p \le \exp(L^{2/3})$ gives **$O(L^{2/3}\log L)$**.
3. *$p_2 < p \le P_{\max}$:* For every $1 \le k \le K$, since every divisor of $g_k$ is $\le K$, we have the **exact shell sandwich**
   \[
   2\tau(g_k)\, B_{p/K}(w) \;\le\; 2 B_{p - 1}(g_k w) \;\le\; 2\tau(g_k)\, B_{p - 1}(w).
   \]
   Set $\Delta_p(w) := B_{p - 1}(w) - B_{p/K}(w) = \#\{b \mid w : p/K < b < p\}$ and $\eta_p := (\log p)^{-1/3}$.
   - *Tiny top edge $p \in (P_3, P_{\max}]$ where $P_3 := X_0^{1/2}/(M \sqrt{K})$:* Here $\sum_{P_3 < p \le P_{\max}} 1/p \ll (\log M + W)/L \ll L^{-1/2}$. Using $B_{p - 1}(w) \le \tau(w)$ and $\frac{1}{v W}\sum_{w \in U_+/p,\, (w, M) = 1} \frac{\tau(w)}{w} \ll v L$ ([`arithmetic-mean.md`](../arithmetic-mean.md) Eq. (4) on $U_+/p$, which begins above $X_0^{1/2 - o(1)} \gg M^2$) together with $f_{\mathcal{P}}(2\tau(w)) \ll \tau(w)(\log L)^2$ bounds the entire edge $p \in (P_3, P_{\max}]$ by $\sum_{P_3 < p \le P_{\max}} \frac{1}{p} \cdot v L (\log L)^2 \ll L^{-1/2} \cdot L \log L = O(L^{1/2}\log L)$.
   - *Main range $p_2 < p \le P_3$:* Every $b < p$ satisfies $X_0/(2 K p b) \ge M^2$, so Möbius inversion gives $\frac{1}{v W}\sum_{w \in U_+/p,\, (w, M) = 1} \frac{\Delta_p(w)}{w} = (1 + o(1))\sum_{p/K < b < p,\, (b, M) = 1} \frac{1}{b} \ll v \log K = O(1)$, and similarly $\frac{1}{v W}\sum_w \frac{B_{p - 1}(w)}{w} \ll (\log p)/\log L$. Split the $k$-sum at $\Delta_p(w) \le \eta_p B_{p - 1}(w)$ vs. $\Delta_p(w) > \eta_p B_{p - 1}(w)$:
     - *Case 2 ($\Delta_p > \eta_p B_{p - 1}$):* Markov yields $\le \frac{2}{\eta_p}\bigl(\sum_{k \le K} \frac{\tau(g_k)}{k + 1}\bigr) \cdot O(1) \ll (\log p)^{1/3}(\log L)^2$.
     - *Case 1 ($\Delta_p \le \eta_p B_{p - 1}$):* Put $T := 2(1 - \eta_p) B_{p - 1}(w)$. For $T < 2/\eta_p$, the contribution is $\le f_{\mathcal{P}}(2/\eta_p + 2) \ll (\log p)^{1/3}(\log L)^2$. For $T \ge 2/\eta_p$, the $k$-sum is at most $\delta_{\mathcal{P},\, 2\eta_p}(T) = f_{\mathcal{P}}((1 + 2\eta_p)T) - f_{\mathcal{P}}(T)$. Put $u_p := \frac{\log p}{\log y} \ge L^{2/3}/(2\log L)$. Outside the tilted band $T \in [u_p^{0.6},\, u_p^{2.3}]$, Shiu's theorem on $\tau(w_{< p})^s \mathbf{1}_{(w, M) = 1}$ ($\frac{1}{v W}\sum_w \frac{\tau(w_{< p})^s}{w} \ll_s u_p^{2^s - 1}$) at $s = 1 + 3/4$ and $s = 1 - 0.9$ bounds the tails by $\ll (\log L)^2 u_p^{0.64}$ (since $2^{7/4} - 1 - 2.3(3/4) = 0.6386 < 2/3$ and $2^{0.1} - 1 + 0.6(0.9) = 0.6118 < 2/3$). Inside $[u_p^{0.6},\, u_p^{2.3}]$, we have $\eta_p = (\log p)^{-1/3} > T^{-1/(1.8) + o(1)} > T^{-0.56}$, so for $1 \le t \le M_1 := \lfloor (\log p)^{0.15} \rfloor$ the interval $[t T - 2, (1 + 2\eta_p) t T - 2)$ has length $Y > x^{0.44} > x^{1/3}$; Shiu's Theorem 1 ($\beta = 1/3$) on $\tau(k)^2$ (exact proof of [`localize.md`](../chen/localize.md) Proposition 3.3) bounds $\delta_{\mathcal{P},\, 2\eta_p}(T)$ by $O((\eta_p(\log L)^4 + (\log p)^{-0.4}) T)$, averaging to $O(\eta_p (\log p)(\log L)^3 + (\log p)^{0.6}) = O((\log p)^{2/3}(\log L)^3)$.

   Summing $\frac{(\log p)^{2/3}(\log L)^3}{p}$ over $p \in (p_2, P_3]$ yields $\ll (\log L)^3 \int_{L^{2/3}}^{L/2} u^{-1/3}\,du \ll L^{2/3}(\log L)^3$. Combining all ranges proves (10). $\square$

---

## 4. Verdict on the Pointwise Question and Signposted Counterexamples

By (3), proving that every actual $n > 24$ satisfies $d_*(n) \le \lfloor \sqrt{n} \rfloor$ (outside `correction_tie`) is **equivalent to proving Erdős–Selfridge #647 ($C(\infty) = 0$)**; this pointwise question remains **open** in full generality (verified up to $n = 10^8$ in [`first_death_scan.txt`](../death-positive/first_death_scan.txt) with $\max d_*(n) = 95$, and settled for near-squares $-8 \le r \le 24$ in [`correlation/README.md`](../correlation/README.md) Proposition 1 and prime-power square ties in [`square-shell/README.md`](../square-shell/README.md)). We signpost the exact counterexamples ruling out each of the three candidate local mechanisms:

1. **Square-root-diagonal switching ($d \leftrightarrow t = m / d$ near $d = \lfloor \sqrt{n} \rfloor$):**
   - While diagonal parabolas $k = R - s t_0 + u(u + t_0)$ prove that interior endpoints ($R/s \to \eta \in (0, 1) \cup (1, 2)$) cannot have their first death inside the $n^{1/4}$-shell $(s - (c_\eta - \varepsilon)\sqrt{s},\, s]$ ([`near-square.md`](../divisors/near-square.md) Eq. (2)), **signposted counterexamples rule out forcing $d_*(n) \le \lfloor \sqrt{n} \rfloor$ by diagonal switching**:
     - *Exact square-root first deaths:* Under Schinzel H, [`last-divisor.md`](../divisors/last-divisor.md) constructs arbitrarily large $n = Y^2 + k_0$ passing all $1 \le h \le K$ ($h \ne k_0$) including all 14 mandatory primes, whose first death occurs at the **exact square root** $d_*(n) = Y = \lfloor \sqrt{n} \rfloor$; unconditionally, every strong residue class modulo $P_D$ ($D \ge 260$) contains infinitely many $n$ with a strict violation first detected at $\lfloor \sqrt{n} \rfloor$.
     - *Prime-square all-window survivors:* [`last-divisor.md`](../divisors/last-divisor.md) line 92 constructs unconditionally, for every fixed $D$, arbitrarily large prime squares $n = P^2 + b$ with $d_*(n) > D$ (and passing every fixed window $1 \le h \le K$ under Schinzel H).
     - *Sharpness at the $n^{1/4}$ shell:* Under Schinzel H, [`near-square.md`](../divisors/near-square.md) line 70 attains first death at $d_*(n) = s - (c_\eta + o(1))\sqrt{s}$ at every rational interior position $\eta$.
     - *Unconditional subexponential first-death lower bound:* [`entropy/README.md`](../entropy/README.md) Theorems 1–2 produce unconditionally $\ge X D^{-2\kappa - \varepsilon}$ actual integers in $(X, 2X]$ — and $\ge \frac{X}{\sqrt{\log X}} D^{-2\kappa - \varepsilon}$ with $n - 1 \in P_2$ ($P^-(n - 1) > X^{0.494}$) — satisfying **$d_*(n) > \exp(c\sqrt{\log X})$**.
2. **Overlap control (within one cutoff and across cutoffs):**
   - *Within one cutoff $d$:* Theorem 1 settles overlap completely — $W_d(n) \le 2$ universally, $W_d(n) \le 1$ strictly above $C_0(\log n)^{\sqrt{e}}$, yet $W_{167}(n_0) = 2$ refutes global uniqueness.
   - *Across distinct cutoffs $d_1 < d_2 \le \lfloor \sqrt{n} \rfloor$:* By (2), $\sum_{d = 2}^{\lfloor \sqrt{n} \rfloor} \operatorname{mult}_{\mathcal{R}_d}(n) = N_{\mathrm{uncorr}}(n)$ has average only $(\kappa + o(1))\log X$ on $M \mid n$ ($\kappa = 0.74100159\ldots < 1$). Even exact independence across cutoffs leaves $\approx X^{1 - \kappa} = X^{0.258998\ldots} \to \infty$ integers uncovered in $(X, 2X]$, and up to $D = \exp(c\sqrt{\log X})$ the actual uncovered density in $(X, 2X]$ is proved unconditionally to be $\ge D^{-2\kappa - \varepsilon}$ ([`entropy/README.md`](../entropy/README.md) Theorem 1(2)). Thus no low-order overlap bound on $\{\mathcal{R}_d\}_{d \le \sqrt{X}}$ can cover $(X, 2X]$.
3. **Exact gaps in $\bigcup_{d \le D} \mathcal{R}_d$ and in $S_u(D)$:**
   - Surviving $d = 2$ forces $2 \mid n$ (no two consecutive integers survive); surviving $d = 5$ forces $60 \mid n$; surviving $d = 260$ forces $360360 \mid n$ (minimum gap $\ge 360360$ between distinct survivors of $d = 260$).
   - Conversely, on any interval $I$ of length $X \ge \exp(C(\log D)^2)$, Theorem 2A and [`entropy/README.md`](../entropy/README.md) Theorem 1(2) pinch the average gap $\bar{g}_I(D)$ between consecutive elements of $S_u(D)$ unconditionally inside **$D^{c_{\mathrm{up}}} \ll \bar{g}_I(D) \le D^{2\kappa + \varepsilon}$**. Meanwhile, because $D^{2\kappa} \ll (D + 1)^2$ ($2\kappa = 1.482003\ldots < 2$), the average gap is *smaller* than the witness window $[1, (D + 1)^2)$, so no average-gap or single-scale gap bound (cf. [`obstruction.md`](../../dialectic/obstruction.md) Theorem 2(2)) can exclude a survivor from $[1, (D + 1)^2)$.
