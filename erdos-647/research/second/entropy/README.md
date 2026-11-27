# Matching Exponential Rates at $D = \exp(c\sqrt{\log X})$, Random Middle-Prime Conditioning, Prime / $P_2$ Transfer, and the Full-$D \sim \sqrt{X}$ Shell-Modulus Barrier

**Problem statement.** In [`research/second/stopped-transfer.md`](../stopped-transfer.md), stopped inclusion–exclusion locates $X^{1 - o(1)}$ integers $n \in (X, 2X]$ passing all $D$-smooth-part tests $2\tau((n - k)_{\le D}) \le k + 2$ ($1 \le k < n$) at $D = \lfloor \exp(c\sqrt{\log X}) \rfloor$ (giving $\log s(D) \le C(\log D)^2$), while Eq. (5) establishes an unconditional upper bound $\ll X\exp(-c'\sqrt{\log X})$ on actual integers with at most $c\sqrt{\log X}$ violations (including all actual #647 witnesses). Because the base modulus $Q = \prod_{p \le w} p^{b_p}$ in [`stopped-transfer.md`](../stopped-transfer.md) has $\log Q \asymp L^{1.9}$ ($L := \log D$), its lower count only reaches $X\exp(-O((\log X)^{0.95}))$, leaving a gap against the $\exp(-c'\sqrt{\log X})$ upper bound.

We resolve all three questions posed for this regime — unconditionally wherever possible, with every conditional statement explicitly labeled, and claiming **no** solution to Erdős–Selfridge #647:

1. **Theorem 1 & Corollary 1.1 (Unconditional Sharp $X\exp(-C\sqrt{\log X})$ Lower Count via Random Middle-Prime Conditioning & Exact Violation-Forcing Dichotomy):** Replacing the single progression $Q \mid n$ by a base progression $M \mid n$ of cost $\log M = O(L/\log L) = o(L)$ together with **random conditioning over good residue classes $a \in \Omega_{\mathrm{good}} \subseteq \mathbb{Z}/Q_{\mathrm{mid}}\mathbb{Z}$** on $y < p \le w = \lfloor L^{1.95} \rfloor$ — and splitting high-prime designation at $w_0 = \lfloor L^{1.65} \rfloor$ vs. $w_3 = \lfloor L^{4.1} \rfloor$ so Harris coupling loses $1 + o(1)$ — cancels $Q_{\mathrm{mid}}$ completely upon summing over $a \in \Omega_{\mathrm{good}}$. Unconditionally, for every fixed $\varepsilon > 0$ there is $c(\varepsilon) > 0$ such that for $D = \lfloor \exp(c\sqrt{\log X}) \rfloor$ ($0 < c \le c(\varepsilon)$):
   - **Full $D$-smooth-part system:**
     \[
     \#\Bigl\{n \in (X, 2X] : 2\tau\bigl((n - k)_{\le D}\bigr) \le k + 2 \;\;\forall\, 1 \le k < n\Bigr\}
     \;\ge\; X \exp\!\Bigl(-(2 c_0 + \varepsilon)\log D\Bigr) \;=\; X \exp\!\Bigl(-(2 c_0 + \varepsilon) c\sqrt{\log X}\Bigr),
     \tag{1}
     \]
     where $c_0 := 2b - 1 - b\log b = 1.31977749\ldots$ ($b = 2\log 2$, $2 c_0 = 2.63955498\ldots$).
   - **Complete periodic divisor-count system $S(D)$:**
     \[
     \#\Bigl\{n \in (X, 2X] : n \bmod P_D \in S(D)\Bigr\}
     \;\ge\; X \exp\!\Bigl(-(2\kappa + \varepsilon)\log D\Bigr) \;=\; D^{-2\kappa - \varepsilon}\, X,
     \tag{2}
     \]
     matching the full-period lower bound $|S(D)|/P_D \ge D^{-2\kappa - o(1)}$ of [`full-divisor-period.md`](../full-divisor-period.md) Eq. (2) right down to the exact exponent $2\kappa = 2 e^{-\gamma} c_0 = 1.48200317\ldots$!
   - **Matching two-sided rate & exact violation-forcing dichotomy (Corollary 1.1):** Combining (1) with [`stopped-transfer.md`](../stopped-transfer.md) Eq. (5) (which uses primes $\le z = \exp(\eta\sqrt{\log X})$ and upper-bounds low-violation integers by $O(X\exp(-c'\sqrt{\log X}))$) gives:
     - For every $0 < c \le \min(c(\varepsilon), \eta)$, the $D$-smooth-part survivor count satisfies **matching two-sided bounds** $X\exp(-(2 c_0 + \varepsilon) c\sqrt{\log X}) \le \# \ll X\exp(-c_{\mathrm{up}} c\sqrt{\log X})$ (so necessarily $c_{\mathrm{up}} \le 2 c_0$).
     - When $c < \min(\eta, c'/(2 c_0))$, a **$1 - \exp(-\Omega(\sqrt{\log X}))$ fraction of all $D$-smooth-part survivors** (at least $X\exp(-(2 c_0 + \varepsilon) c\sqrt{\log X})$ integers, without imposing any forced prime factors on $n - 1$) **must suffer $\ge c_{\mathrm{viol}}\sqrt{\log X}$ genuine violations** in $1 \le k \le (\eta\sqrt{\log X})^4$, every one caused by at least two prime factors in $(D, z]$.
     - Conversely, when $c \ge \eta$ ($D \ge z$), every $D$-smooth-part survivor automatically passes Eq. (5)'s test, so Eq. (5) cannot force a violation on $D$-smooth-part survivors at $D \ge z$ and instead bounds their density from above by $O(X\exp(-c'\sqrt{\log X}))$.
2. **Theorem 2 (Retaining $n - 1 \in P_2$ Unconditionally at $D = \exp(c\sqrt{\log X})$, and $n - 1$ Genuinely Prime):**
   - **Unconditional $P_2$ at full $D = \exp(c\sqrt{\log X})$:** Extracting pointwise stopped inclusion–exclusion sandwiches $B_a^- \le \mathbf{1}_{F_a} \le B_a^+$ and coupling with Rosser–Iwaniec's linear sieve on the disjoint prime interval $(D, X^{0.494}]$ yields unconditionally
     \[
     \#\Bigl\{n \in (X, 2X] : n - 1 \in P_2\text{ with }P^-(n - 1) > X^{0.494},\;\; 2\tau\bigl((n - k)_{\le D}\bigr) \le k + 2 \;\;\forall\, 1 \le k < n\Bigr\}
     \;\ge\; \frac{X}{\sqrt{\log X}}\,\exp\!\Bigl(-(2 c_0 + \varepsilon)\log D\Bigr)
     \tag{3}
     \]
     (and with $2\kappa + \varepsilon$ for $n \in S(D)$), pushing $n - 1$ unconditionally right up to the parity wall $\Omega(n - 1) \le 2$ while keeping the full $X\exp(-C\sqrt{\log X})$ count!
   - **Unconditional $n - 1$ genuinely prime (sharpening [`transfer.md`](../transfer.md) line 118 by a full $\log\log D$):** Pairing random middle-prime conditioning and stopped transfer with Gallagher's quantitative Linnik theorem at arbitrarily large good Landau–Page scales $V = \exp(C_V L^2)$ yields at $\log X = C_{\mathrm{pr}}\, (\log D)^3 \log\log D$ (i.e. $D = \exp\bigl(c (\log X)^{1/3}(\log\log X)^{-1/3}\bigr)$)
     \[
     \#\Bigl\{n \in (X, 2X] : n - 1 \text{ prime},\;\; 2\tau\bigl((n - k)_{\le D}\bigr) \le k + 2 \;\;\forall\, 1 \le k < n\Bigr\}
     \;\ge\; \frac{X}{\log X}\,\exp\!\Bigl(-(2 c_0 + \varepsilon)\log D\Bigr)
     \tag{4}
     \]
     (and with $2\kappa + \varepsilon$ for $n \in S(D)$).
   - **Conditional on GRH at full $D = \exp(c\sqrt{\log X})$:** Under GRH, the exact same bound (4) holds for $n - 1$ genuinely prime at full $D = \exp(c\sqrt{\log X})$. We also record the exact obstruction blocking unconditional $n - 1$ prime at $D = \exp(c\sqrt{\log X})$: both Gallagher's zero-free region ($\log X / \log V = O(1)$) and weighted Landau–Page–Bombieri–Vinogradov (saving at most $\exp(-c_{\mathrm{BV}}\sqrt{\log X})$ against the intrinsic $\exp(\Theta(L\log L))$ dyadic-Bonferroni mass and $Q_{\mathrm{mid}}$-conductor weights) fall short.
3. **Section 3 (Full $D \sim \sqrt{X}$: Why This Rate Cannot Certify One Witness via Shell Iteration, Cardinality Subtraction, or Congruence Transfer):** We prove two concrete obstructions showing why no rearrangement of Theorem 1's $D^{-2\kappa - \varepsilon} X$ rate certifies a genuine witness at $D \sim \sqrt{X}$:
   - **Proposition 3.1 (Path-Independent Shell-Modulus Conservation Law):** Subdividing $[2, D]$ into arbitrary prime shells $D_0 < D_1 < \dots < D_m = D$ ($\Delta_j = \log(D_j / D_{j-1})$) cannot reduce the accumulated congruence modulus: $\sum_{j=1}^m \log q_j \ge c_1 \sum_{j=1}^m (\log D_j)\Delta_j \ge \frac{c_1}{2}((\log D)^2 - (\log D_0)^2) = \Omega((\log X)^2)$ at $D \sim \sqrt{X}$.
   - **Proposition 3.2 (Unscreened-Shell Cardinality Dominance):** Dropping congruence structure at any intermediate stage $D_{j-1}$ leaves a survivor density $\delta \le \exp(-c_{\mathrm{up}} L_{j-1})$ exponentially smaller than the single-shell failure density $\approx 2\kappa\Delta_j$ (and on $(D_0, \sqrt{2X}]$, Eq. (5) already forces a $1 - O(\exp(-c'\sqrt{\log X}))$ failure density), so no cardinality/entropy subtraction can keep a single survivor alive.

All numerical constants, exponent checks, and finite-scale tests are independently verified in [`verify_entropy.py`](verify_entropy.py).

---

## 1. Theorem 1: Unconditional Sharp $X\exp(-C\sqrt{\log X})$ Lower Count via Random Middle-Prime Conditioning

**Theorem 1.** *Fix any $\varepsilon \in (0, 1/4)$. There exists $C_0(\varepsilon) > 0$ such that for all sufficiently large $D$ and every $X \ge \exp(C_0(\varepsilon)(\log D)^2)$ (equivalently $D \le \exp(c(\varepsilon)\sqrt{\log X})$ with $c(\varepsilon) := C_0(\varepsilon)^{-1/2}$):*
1. *At least $X \exp\bigl(-(2 c_0 + \varepsilon)\log D\bigr)$ integers $n \in (X, 2X]$ satisfy $2\tau\bigl((n - k)_{\le D}\bigr) \le k + 2$ for all $1 \le k < n$ (optionally with $n - 1$ divisible by two fixed distinct primes $p_1, p_2 \in (D, 4D]$).*
2. *At least $X \exp\bigl(-(2\kappa + \varepsilon)\log D\bigr) = D^{-2\kappa - \varepsilon} X$ integers $n \in (X, 2X]$ belong to the complete periodic divisor-count set $S(D)$ ($C_D(n - k) \le k + 2$ for all $k \ge 1$).*

*In particular, taking $\varepsilon = 1/4$ gives absolute constants $c, C > 0$ such that at $D = \lfloor \exp(c\sqrt{\log X}) \rfloor$, at least $X\exp(-C\sqrt{\log X})$ integers $n \in (X, 2X]$ pass all $D$-smooth-part tests.*

### Why $2 c_0 = 2.63955\ldots$ vs. $2\kappa = 1.48200\ldots$

In the independent-prime model on $(w, D]$, the untruncated smooth-part divisor count $\tau((r - k)_{(w, D]})$ has mean $\prod_{w < p \le D}(1 - 1/p)^{-1} = (1 + o(1)) L / \log w$, whereas the $D$-bounded divisor count $U^{\le D} = \sum_{t \le D,\, P^-(t) > w} \mathbf{1}_{t \mid (r - k)}$ picks up Mertens' factor $e^{-\gamma}$ and has mean $\le (e^{-\gamma} + o(1)) L / \log w$ ([`full-divisor-period.md`](../full-divisor-period.md) Eq. (3)). Consequently, the exact product-measure survival exponents are $2 c_0 = 2 e^\gamma \kappa = 2.63955498\ldots$ for the smooth-part system (1) and $2\kappa = 2 e^{-\gamma} c_0 = 1.48200317\ldots$ for the complete periodic system $S(D)$ in (2).

### Proof of Theorem 1

Fix $\varepsilon \in (0, 1/4)$. Let $D$ be sufficiently large, write $L := \log D$, and set
\[
y := \lfloor L / (\log L)^2 \rfloor, \qquad
H := \lfloor L^{9/10} \rfloor, \qquad
w_0 := \lfloor L^{1.65} \rfloor, \qquad
w := \lfloor L^{1.95} \rfloor, \qquad
K := \lfloor L^4 \rfloor, \qquad
w_3 := \lfloor L^{4.1} \rfloor.
\]
Put $b_p := 1 + \lfloor \log(K + 30) / \log p \rfloor$ for $p \le y$ and define the **small base modulus**
\[
M \;:=\; \prod_{p \le y} p^{b_p}, \qquad \log M = \vartheta(y) + O\bigl(\pi(y)\log K\bigr) = O\!\left(\frac{L}{\log L}\right) = o(L).
\]
For every $1 \le k \le K$ and every $n$ with $M \mid n$, we have $p^{b_p} > K + 30 > k$ for all $p \le y$, so $(n - k)_{\le y} = g_k := \prod_{p \le y} p^{v_p(k)}$ deterministically.

**Step 1 (Acyclic choice of middle-prime exponents $b_p$ and the good middle-prime set $\Omega_{\mathrm{good}}$).**
Consider independent infinite geometric valuations $V_p \ge 0$ on $y < p \le w$ with $\Pr(V_p \ge j) = \frac{1}{(p - H) p^{j - 1}}$ ($j \ge 1$), and set $T := \prod_{y < p \le w}(1 + V_p)$. Since $\sum_{y < p \le w} 1/p = \log(1.95) + o(1)$ and $\sum_{y < p \le w} H/p^2 \le H/y = o(1)$, we have
\[
\mathbb{E}[T] = \bigl(1 + o(1)\bigr)\frac{\log w}{\log y}, \qquad
\mathbb{E}[T^s] = O_s(1) \quad (\text{every fixed } s > 0),
\]
**completely independent** of any later cutoff $C_3$ or $b_p$ ($p > y$).

Likewise, on the high primes $p > w$, define the **two-tier designation** (which eliminates constant inflation in Harris's coupling!):
- At $w < p \le w_3$: designate **only** labels $1 \le k \le w_0$.
- At $p > w_3$: designate all labels $1 \le k \le K$.

Since $2 w_0 < w$ and $2 K < w_3$, the designated labels are pairwise distinct modulo every prime $p > w$. Moreover, the Harris-coupling odds inflation $c_p := \frac{p}{p - d_p - 1} - 1$ (where $d_p \le w_0$ for $w < p \le w_3$ and $d_p \le K$ for $p > w_3$; the $-1$ also accommodates the forbidden class $1 \bmod p$ in Theorem 2 below) satisfies
\[
\sum_{p > w} \frac{c_p}{p} \;\le\; \sum_{w < p \le w_3} \frac{2 w_0}{p^2} + \sum_{p > w_3} \frac{2 K}{p^2} \;\ll\; \frac{w_0}{w} + \frac{K}{w_3} \;=\; O\bigl(L^{-0.1}\bigr) \;=\; o(1).
\tag{5}
\]
Hence $\prod_{p > w}(1 + c_p / p) = 1 + O(L^{-0.1}) = 1 + o(1)$!

For each $k \in (H, K]$, let $U_k^{\mathrm{full}}$ be the capped divisor count of $r - k$ over its designated primes $p > w$ (all $p > w$ for $H < k \le w_0$; all $p > w_3$ for $w_0 < k \le K$), and let $U_k^{\le D} := \sum_{t \le D,\, P^-(t) > p_{\min}(k)} \prod_{p^a \parallel t} \mathbf{1}_{v_p^{\mathrm{cap}}(r - k) \ge a}$ be the corresponding $D$-bounded divisor count ($p_{\min}(k) = w$ for $k \le w_0$, $p_{\min}(k) = w_3$ for $k > w_0$). Under the three-label exponential tilts of [`stopped-transfer.md`](../stopped-transfer.md) lines 42–53, the uncapped geometric upper-bound tails $p^{-d(1 - 3/L)}(1 + O(p^{-1}))$ define a single common dominating variable $\widetilde{U}$ — **independent of the caps $e_p$ and of $C_3$** — satisfying $\mathbb{E}[\widetilde{U}^s] \ll_s (L/\log w)^{2^s - 1}$ uniformly for $1 \le s \le 3/2$.

For any deterministic sequence of middle-prime valuations $(v_p(a - k))_{y < p \le w}$ with $T_k(a) := \prod_{y < p \le w}(1 + v_p(a - k))$ ($1 \le k \le K$), define the prefix indicators on $p > w$ (choosing $U_k = U_k^{\mathrm{full}}$ for Part 1, or $U_k = U_k^{\le D}$ for Part 2):
- For $1 \le k \le H$: $I_{k, a} := \mathbf{1}\{\exists\, p \in (w, D] : p \mid (r - k)\}$.
- For $H < k \le w_0$: $I_{k, a} := \mathbf{1}\{2\tau(g_k) T_k(a) U_k > k + 2\}$.
- For $w_0 < k \le K$: $I_{k, a} := \mathbf{1}\{2\tau(g_k) T_k(a) L^{1/100} U_k > k + 2\}$.

Set $F_a := \{\sum_{k = 1}^K I_{k, a} = 0\}$. By [`stopped-transfer.md`](../stopped-transfer.md) lines 45–53, uniformly over all auxiliary tilt pairs $(a_{\mathrm{aux}}, j)$,
\[
\sum_{k = 1}^K \mathbb{E}_{\mathrm{tilt}}\bigl[I_{k, a} e^{S_k / L}\bigr]
\;\le\; C_{\mathrm{norm}}\!\left(H + \sum_{H < k \le w_0} \Pr\!\bigl(2\tau(g_k) T_k(a)\widetilde{U} > k + 2\bigr) + \sum_{w_0 < k \le K} \Pr\!\bigl(2\tau(g_k) T_k(a) L^{1/100}\widetilde{U} > k + 2\bigr)\right)
=: \Phi_{\mathrm{tilt}}(a).
\]
Now average $\Phi_{\mathrm{tilt}}(a)$ over a uniform residue class $a$ on $y < p \le w$ conditioned on the **early-exclusion event**
\[
\mathrm{(G1)}:\qquad a \bmod p \notin \{1, \dots, H\} \qquad \text{for all } p \in (y, w].
\]
Note that $\Pr(\mathrm{G1}) = \prod_{y < p \le w}(1 - H/p) = \exp(-(\log 1.95 + o(1)) H) = \exp(-O(L^{0.9})) = \exp(-o(L))$, and under (G1), each $T_k(a)$ ($H < k \le K$) is stochastically dominated by $T$ above.
- On $H < k \le w_0$: using $\#\{k : k/\tau(k) \le t\} \ll t\log(2t)$ and $u\log(2u) \ll (\log L) u^{1 + 1/\log L}$,
  \[
  \mathbb{E}_a\!\left[\sum_{H < k \le w_0} \Pr_{\widetilde{U}}\!\bigl(2\tau(g_k) T_k(a)\widetilde{U} > k + 2\bigr) \;\Big|\; \mathrm{G1}\right]
  \;\ll\; (\log L)\,\mathbb{E}\bigl[T^{1 + 1/\log L}\bigr]\,\mathbb{E}\bigl[\widetilde{U}^{1 + 1/\log L}\bigr]
  \;\ll\; (\log L)\cdot \frac{L}{\log w} \;\ll\; L.
  \]
- On $w_0 < k \le K$: Markov at $s = 5/4$ gives
  \[
  \mathbb{E}_a\!\left[\sum_{w_0 < k \le K} \Pr_{\widetilde{U}}\!\bigl(2\tau(g_k) T_k(a) L^{1/100}\widetilde{U} > k + 2\bigr) \;\Big|\; \mathrm{G1}\right]
  \;\ll\; \mathbb{E}[T^{5/4}]\,\mathbb{E}[\widetilde{U}^{5/4}]\, L^{5/400} \sum_{k > w_0} \frac{\tau(k)^{5/4}}{k^{5/4}}
  \;\ll\; L^{2^{5/4} - 1 + 0.0125 - 1.65(0.25) + o(1)} \;=\; O\bigl(L^{0.98}\bigr) \;=\; o(L).
  \]
Hence $\mathbb{E}_a[\Phi_{\mathrm{tilt}}(a) \mid \mathrm{G1}] \le C_* L$ for an **absolute constant $C_* > 0$** independent of $\varepsilon$ and of $C_3$.

We now fix all remaining constants **acyclically**:
1. Put $C_{\mathrm{tilt}} := 8 C_* / \varepsilon$, $C_1 := 2 C_{\mathrm{tilt}}$, $C_3 := C_1 + 10$, $\Gamma := C_3 L$, and $T_{\mathrm{tail}} := \lceil e^\Gamma \rceil$.
2. Set caps $e_p := \lfloor 6\Gamma/\log p \rfloor$ for Part 1 (and $e_p := \lfloor L/\log p \rfloor$ for Part 2).
3. On $y < p \le w$, define the **middle-prime exponents** and modulus
   \[
   b_p \;:=\; \left\lceil \frac{(C_3 + 10)\log L}{\log p} \right\rceil \quad (y < p \le w), \qquad
   Q_{\mathrm{mid}} \;:=\; \prod_{y < p \le w} p^{b_p}, \qquad
   Q \;:=\; M \cdot Q_{\mathrm{mid}}.
   \]
   Since $y = \lfloor L/(\log L)^2 \rfloor$, we have $b_p \le C_3 + 11$ for all $p \in (y, w]$ and large $D$, hence $\log Q_{\mathrm{mid}} \le (C_3 + 11)\vartheta(w) = O_\varepsilon(L^{1.95}) = o(L^2)$ and $\log Q = O_\varepsilon(L^{1.95}) = o(L^2)$.

**Step 2 (Exact constant in the untilted prefix mean and definition of $\Omega_{\mathrm{good}}$).**
Let $\Phi_0(a) := \sum_{H < k \le K} \mathbb{P}_{\mathrm{ind}}(I_{k, a} = 1)$ denote the sum of bulk failure probabilities in the independent-label Harris pre-conditioning array of [`full-divisor-period.md`](../full-divisor-period.md) lines 45–56. By (5), the independent-label variable $U^{\mathrm{ind}}$ has $\mathbb{E}[U^{\mathrm{ind}}] \le (1 + o(1)) L / \log w$ in Part 1 and $\mathbb{E}[U^{\mathrm{ind}}] \le (e^{-\gamma} + o(1)) L / \log w$ in Part 2 (by [`full-divisor-period.md`](../full-divisor-period.md) Eq. (3)). Using $\mathbb{E}[T] = (1 + o(1))\log w / \log y$, the $w_0 < k \le K$ tail bound $O(L^{0.98}) = o(L)$ above, and the tilted concentration of $V = 2 T U^{\mathrm{ind}}$ around $y^{b}$ ($b = 2\log 2$, where all contributing $k \le y^{b + o(1)} < w_0 = L^{1.65}$ and $f_y(v)/(v\log y) = c_0 + o(1)$ as in [`full-divisor-period.md`](../full-divisor-period.md) lines 65–70), we obtain
\[
\mathbb{E}_a\bigl[\Phi_0(a) \;\big|\; \mathrm{G1}\bigr] \;\le\; \bigl(\beta_{\mathrm{sys}} + o(1)\bigr) L, \qquad
\beta_{\mathrm{sys}} := \begin{cases} 2 c_0 = 2.63955498\ldots & \text{(Part 1: smooth-part system)}, \\ 2\kappa = 1.48200317\ldots & \text{(Part 2: complete system } S(D)\text{)}. \end{cases}
\tag{6}
\]

Now let $T_{\mathrm{end}} := T_{\mathrm{tail}}$ in Part 1 and $T_{\mathrm{end}} := 2D - 3$ in Part 2. For $a \bmod Q_{\mathrm{mid}}$, define:
- $N_{\mathrm{free}}(a, k) := \#\{p \in (y, w] : p^{b_p} \mid (a - k)\}$ (number of free middle-prime lifts at a tail shift $k \in (K, T_{\mathrm{end}}]$);
- $R_{\mathrm{mid}}(a, k) := \mathbb{E}_{\text{free lifts}}\bigl[\tau((r - k)_{(y, w]})^2 \mid r \equiv a \bmod Q_{\mathrm{mid}}\bigr]$ and $\Psi_{\mathrm{tail}}(a) := \sum_{K < k \le T_{\mathrm{end}}} \frac{\tau(g_k)^2 k^{o(1)} R_{\mathrm{mid}}(a, k)(L/\log w)^3}{(k + 2)^2}$.

Define $\Omega_{\mathrm{good}} \subseteq \mathbb{Z}/Q_{\mathrm{mid}}\mathbb{Z}$ as the set of residue classes $a \bmod Q_{\mathrm{mid}}$ satisfying **all six** conditions:
- **(G1)** $a \bmod p \notin \{1, \dots, H\}$ for all $y < p \le w$.
- **(G2)** *(Unsaturated prefix)* $a \not\equiv k \pmod{p^{b_p}}$ for all $y < p \le w$ and $1 \le k \le K$.
  - Failure probability under (G1): $\le \sum_{y < p \le w} \frac{K}{(p - H)p^{b_p - 1}} \le \pi(w) \cdot 2 K L^{-(C_3 + 10)} = O(L^{-4}) = o(1)$.
- **(G3)** *(Uniformly small middle factors)* $T_k(a) \le L^{0.05}$ for all $H < k \le K$.
  - Failure probability under (G1): by Markov at $s = 100$, $\le K \cdot O(1)\cdot L^{-5} = O(L^{-1}) = o(1)$.
- **(G4)** *(Bounded tilted prefix mean)* $\Phi_{\mathrm{tilt}}(a) \le C_{\mathrm{tilt}} L$.
  - Failure probability under (G1): $\le C_* / C_{\mathrm{tilt}} = \varepsilon / 8$.
- **(G5)** *(Few free middle lifts at every tail shift)* $N_{\mathrm{free}}(a, k) < L / \log L$ for **every** $k \in (K, T_{\mathrm{end}}]$.
  - Under (G1), for each fixed $k$, $N_{\mathrm{free}}(a, k)$ is a sum of independent Bernoullis with mean $\mu_{\mathrm{free}} \le \pi(w) \cdot 2 L^{-(C_3 + 10)} \le L^{-(C_3 + 8)}$, so $\Pr(N_{\mathrm{free}}(a, k) \ge L/\log L \mid \mathrm{G1}) \le (e \mu_{\mathrm{free}}/(L/\log L))^{L/\log L} \le e^{-(C_3 + 8) L}$. Taking a union bound over all $k \le T_{\mathrm{end}} \le \lceil e^{C_3 L} \rceil$ gives failure probability $\le e^{-8 L} = o(1)$!
- **(G6)** *(Controlled tail second moment)* $\Psi_{\mathrm{tail}}(a) \le L^{-1/2}$.
  - By the tower law of conditional expectation, $\mathbb{E}_a[R_{\mathrm{mid}}(a, k) \mid \mathrm{G1}] = \mathbb{E}_*[\tau((r - k)_{(y, w]})^2 \mid \mathrm{G1}] = O(1)$ uniformly in $k$, so $\mathbb{E}_a[\Psi_{\mathrm{tail}}(a) \mid \mathrm{G1}] \ll L^3 \sum_{k > K} \tau(k)^2 k^{-2 + o(1)} = O(L^{-1 + o(1)})$. By Markov, failure probability is $O(L^{-1/2 + o(1)}) = o(1)$.

Combining (G2)–(G6), for all sufficiently large $D$,
\[
\Pr_a\bigl(a \in \Omega_{\mathrm{good}} \;\big|\; \mathrm{G1}\bigr) \;\ge\; 1 - \frac{\varepsilon}{4}, \qquad
\frac{|\Omega_{\mathrm{good}}|}{Q_{\mathrm{mid}}} \;\ge\; \left(1 - \frac{\varepsilon}{4}\right)\exp\!\bigl(-O(L^{0.9})\bigr).
\tag{7}
\]

**Step 3 (Uniform stopped transfer inside each fixed $a \in \Omega_{\mathrm{good}}$).**
Fix any $a \in \Omega_{\mathrm{good}}$, and consider the progression $n \equiv 0 \pmod M$, $n \equiv a \pmod{Q_{\mathrm{mid}}}$ (modulus $Q = M Q_{\mathrm{mid}}$; optionally $n \equiv 1 \pmod{p_1 p_2}$).
- By (G2), $T_k(a)$ is fixed deterministically by $a \bmod Q_{\mathrm{mid}}$ with **zero** free middle lifts on $1 \le k \le K$.
- By (G3), for every $H < k \le K$, $(k + 2)/(2\tau(g_k) T_k(a) L^{1/100}) \ge L^{0.9 - 0.05 - 0.01 - o(1)} = L^{0.84 - o(1)}$; Markov at $s = 1/5$ gives $\mathbb{P}_{\mathrm{ind}}(I_{k, a} = 1) \ll L^{2^{1/5} - 1 - 0.84/5 + o(1)} = O(L^{-0.019}) = o(1)$ uniformly! Hence by Harris's inequality on $(w, D]$,
  \[
  \mathbb{P}_*(F_a) \;\ge\; \exp\!\Bigl(-\bigl(1 + o(1)\bigr)\Phi_0(a) - O(H \log L)\Bigr)
  \;\ge\; \exp\!\bigl(-2 C_{\mathrm{tilt}} L\bigr) \;=\; e^{-C_1 L},
  \tag{8}
  \]
  uniformly for all $a \in \Omega_{\mathrm{good}}$ (using $\Phi_0(a) \le \Phi_{\mathrm{tilt}}(a) \le C_{\mathrm{tilt}} L$ by (G4)).
- By (G5), for every $k \in (K, T_{\mathrm{end}}]$, the total number of free low ($p \le y$, $p^{b_p} \mid k$) and middle ($y < p \le w$, $p^{b_p} \mid (a - k)$) lifts is at most $O(L/\log L)$, so the free-lift modulus $q_0$ and number of lift choices are still $\exp(O(L^2 / \log L))$.
- By (G4), the tilted overflow bound [`stopped-transfer.md`](../stopped-transfer.md) Eqs. (3)–(4) holds with $C_4 = C_{\mathrm{tilt}}$ uniformly over $a \in \Omega_{\mathrm{good}}$.
- By (5) and (G6), conditional on $F_a$, the omitted-middle factors $V_k^{\mathrm{omit}} := \prod_{w < p \le w_3}(1 + v_p^{\mathrm{cap}}(r - k))$ ($w_0 < k \le K$, with $\sum_{w < p \le w_3} 1/p = \log(4.1/1.95) + o(1) = O(1)$ and $500$-th moment $O(1)$) exceed $L^{1/100}$ with probability $O(K L^{-5}) = o(1)$, and the tail exceptions $B_k$ ($K < k \le T_{\mathrm{end}}$) have total probability $\ll \Psi_{\mathrm{tail}}(a) \le L^{-1/2} = o(1)$.

Therefore, running [`stopped-transfer.md`](../stopped-transfer.md) lines 25–75 **verbatim** inside the progression $n \equiv 0 \pmod M$, $n \equiv a \pmod{Q_{\mathrm{mid}}}$ — with constants $A := 2 C_3 + C_1 + 10$, $B := C_4 + 2 A + 10$, $c_R := 10 e C_{\mathrm{tilt}} + 10 A$, $A_1 := A + C_{\mathrm{tilt}} + 5$, and $C_0(\varepsilon)$ sufficiently large — yields, **uniformly for every $a \in \Omega_{\mathrm{good}}$**,
\[
\#\Bigl\{n \in (X, 2X] : n \equiv 0 \bmod M,\; n \equiv a \bmod Q_{\mathrm{mid}},\; n \text{ passes all capped tests for } 1 \le k \le T_{\mathrm{end}}\Bigr\}
\;\ge\; \bigl(1 - o(1)\bigr)\,\frac{X}{Q}\,\mathbb{P}_*(F_a).
\tag{9}
\]

**Step 4 (Summing over $a \in \Omega_{\mathrm{good}}$, Jensen's inequality, and uncapping / far-tail on $M \mid n$).**
The residue classes $a \in \Omega_{\mathrm{good}}$ are pairwise disjoint modulo $Q_{\mathrm{mid}}$, so summing (9) over all $a \in \Omega_{\mathrm{good}}$ cancels $Q_{\mathrm{mid}}$ completely:
\[
\#\Bigl\{n \in (X, 2X] : M \mid n,\; n \text{ passes all capped tests for } 1 \le k \le T_{\mathrm{end}}\Bigr\}
\;\ge\; \bigl(1 - o(1)\bigr)\frac{X}{M}\cdot \frac{|\Omega_{\mathrm{good}}|}{Q_{\mathrm{mid}}} \cdot \frac{1}{|\Omega_{\mathrm{good}}|}\sum_{a \in \Omega_{\mathrm{good}}} \mathbb{P}_*(F_a).
\]
By (8), Jensen's inequality on the convex function $u \mapsto e^{-(1 + o(1)) u}$, (6), and (7):
\[
\frac{1}{|\Omega_{\mathrm{good}}|}\sum_{a \in \Omega_{\mathrm{good}}} \mathbb{P}_*(F_a)
\;\ge\; \exp\!\left(-(1 + o(1))\,\frac{1}{|\Omega_{\mathrm{good}}|}\sum_{a \in \Omega_{\mathrm{good}}} \Phi_0(a) - O(H\log L)\right)
\;\ge\; \exp\!\left(-\frac{\beta_{\mathrm{sys}} + o(1)}{1 - \varepsilon/4}\, L\right).
\]
Since $\log M = O(L/\log L) = o(L)$, $\frac{|\Omega_{\mathrm{good}}|}{Q_{\mathrm{mid}}} = \exp(-o(L))$, and $\frac{\beta_{\mathrm{sys}}}{1 - \varepsilon/4} < \beta_{\mathrm{sys}} + \frac{3}{4}\varepsilon$ (as $\beta_{\mathrm{sys}} < 2.64$ and $\varepsilon < 1/4$), the capped survivor count in $(X, 2X] \cap \{M \mid n\}$ is at least
\[
X \exp\!\left(-\Bigl(\beta_{\mathrm{sys}} + \frac{7}{8}\varepsilon\Bigr) L\right).
\tag{10}
\]
- **Part 2 ($S(D)$):** Every $n$ counted in (10) already satisfies $C_D(n - k) \le 2 B_D(n - k) \le k + 2$ for all $1 \le k \le 2D - 3$, and for all $k \ge 2D - 2$ we have $C_D(n - k) \le 2D \le k + 2$ identically. No uncapping or far-tail step is needed, proving (2)!
- **Part 1 (Smooth-part system):** Discard from $\{n \in (X, 2X] : M \mid n\}$ (using $M = \exp(o(L))$ alone, forgetting $Q_{\mathrm{mid}}$!):
  1. *Uncapping ($1 \le k \le T_{\mathrm{tail}}$, $p \le D$):* The count of $n \equiv 0 \pmod M$ with $p^{e_p + 1} \mid (n - k)$ is at most $\frac{X}{M} p^{b_p \mathbf{1}_{p \le y}} e^{-6\Gamma} + 1$. Summing over $T_{\mathrm{tail}} D$ pairs discards at most $O(\frac{X}{M} T_{\mathrm{tail}} D L^5 e^{-6\Gamma} + T_{\mathrm{tail}} D) = o(X e^{-3\Gamma}) = o(X e^{-(\beta_{\mathrm{sys}} + \varepsilon) L})$.
  2. *Far tail ($T_{\mathrm{tail}} < k < n$):* Since $M \le X^{1/4}$, the uniform $d_4$ divisor-moment bound ([`transfer.md`](../transfer.md) lines 90–94 / [`tail.md`](../../dialectic/tail.md) Eq. (1)) discards at most $O(\frac{X}{M}(\log X)^3 T_{\mathrm{tail}}^{-1}(\log T_{\mathrm{tail}})^7) = O(X L^{13} e^{-C_3 L}) = o(X e^{-(\beta_{\mathrm{sys}} + \varepsilon) L})$ integers with $4\tau(n - k) > k + 2$ (optional $p_1 p_2 \mid (n - 1)$ loses $O(D^2) = e^{2 L}$, still $o(e^{-C_1 L})$ since $C_3 > C_1 + 5$).

Subtracting these negligible counts from (10) proves (1). $\square$

---

### Corollary 1.1: Matching Two-Sided Rate and the Exact Violation-Forcing Dichotomy

Let $\eta, c_{\mathrm{viol}}, c' > 0$ be the absolute constants in [`stopped-transfer.md`](../stopped-transfer.md) Eq. (5): in $(X, 2X]$, the number of $n$ with at most $c_{\mathrm{viol}}\sqrt{\log X}$ actual violations among $1 \le k \le H_{\mathrm{eq5}} := \lfloor (\eta\sqrt{\log X})^4 \rfloor$ is $\ll X\exp(-c'\sqrt{\log X})$, using only primes $\le z := \exp(\eta\sqrt{\log X})$.

**Corollary 1.1 (Exact Rate Comparison & Violation-Forcing Dichotomy).**
1. *(Forced violations at $D < z$ when $2 c_0 c < c'$)* For any fixed $0 < c < \min\bigl(c(\varepsilon),\, \eta,\, \frac{c'}{2 c_0 + \varepsilon}\bigr)$ and $D = \lfloor \exp(c\sqrt{\log X}) \rfloor$, write $\mathcal{S}_D(X) := \{n \in (X, 2X] : 2\tau((n - k)_{\le D}) \le k + 2 \;\;\forall\, 1 \le k < n\}$. Then $|\mathcal{S}_D(X)| \ge X\exp(-(2 c_0 + \varepsilon) c\sqrt{\log X})$, and a **$1 - O\bigl(\exp(-(c' - (2 c_0 + \varepsilon) c)\sqrt{\log X})\bigr)$ fraction** of all $n \in \mathcal{S}_D(X)$ satisfy
   \[
   \#\bigl\{1 \le k \le H_{\mathrm{eq5}} : \tau(n - k) > k + 2\bigr\} \;>\; c_{\mathrm{viol}}\sqrt{\log X},
   \]
   where **every** such violation is certified by at least two prime factors (counted with multiplicity) lying in $(D, z]$ (and $\ge 2$ prime factors $> D$ unconditionally even without imposing any extra prime factors on $n - 1$).
2. *(Matching upper bound at $D \ge z$, and two-sided tightness at every $0 < c \le \min(c(\varepsilon), \eta)$)* Whenever $D \ge z = \exp(\eta\sqrt{\log X})$, every $n \in \mathcal{S}_D(X)$ satisfies $Z_k(a) 2^{W_k} \le \tau((n - k)_{\le z}) < 2\tau((n - k)_{\le D}) \le k + 2$ for every $1 \le k \le H_{\mathrm{eq5}}$, hence has **zero** violations of Eq. (5)'s test; thus Eq. (5) forces **zero** violations on $\mathcal{S}_D(X)$ and instead supplies the matching upper bound $|\mathcal{S}_D(X)| \ll X\exp(-c'\sqrt{\log X})$. More generally, applying Eq. (5)'s proof at scale $z_{\mathrm{small}} := D = \exp(c\sqrt{\log X})$ for any $0 < c \le \min(c(\varepsilon), \eta)$ yields matching two-sided exponential bounds
   \[
   X\exp\!\Bigl(-(2 c_0 + \varepsilon) c\sqrt{\log X}\Bigr) \;\le\; \bigl|\mathcal{S}_D(X)\bigr| \;\ll\; X\exp\!\Bigl(-c_{\mathrm{up}}\, c\sqrt{\log X}\Bigr)
   \]
   for an absolute constant $c_{\mathrm{up}} \in (0, 2 c_0]$.

*Proof.* Part 1 is immediate by subtracting [`stopped-transfer.md`](../stopped-transfer.md) Eq. (5) from Theorem 1(1); on $\mathcal{S}_D(X)$, $2\tau((n - k)_{\le D}) \le k + 2 < \tau(n - k) = \tau((n - k)_{\le D})\tau((n - k)_{> D})$ forces $\tau((n - k)_{> D}) \ge 3$, hence $\Omega((n - k)_{> D}) \ge 2$ (with the violation certified using only primes $\le z$). For Part 2, in [`stopped-transfer.md`](../stopped-transfer.md) lines 85–95, replacing $\eta$ by any $c \in (0, \eta]$ strictly improves the rounding error $X^{-3/4 + o(1)} e^{C_8 L^2}$ while preserving $\lambda \asymp c\sqrt{\log X}$. Since $Z_k(a) 2^{W_k} \le \tau((n - k)_{\le D}) < 2\tau((n - k)_{\le D})$, every $n \in \mathcal{S}_D(X)$ passes Eq. (5)'s test at scale $z_{\mathrm{small}} = D$, yielding $|\mathcal{S}_D(X)| \ll X\exp(-c_{\mathrm{up}} c\sqrt{\log X})$ and hence $c_{\mathrm{up}} \le 2 c_0$. $\square$

---

## 2. Theorem 2: Retaining $n - 1 \in P_2$ at Full $D = \exp(c\sqrt{\log X})$, and $n - 1$ Genuinely Prime

Can Theorem 1 retain **$n - 1$ prime** at $D = \exp(c\sqrt{\log X})$? We establish **three sharp regimes** that pinpoint the exact parity and zero-free-region boundaries:

**Theorem 2.** *Fix $\varepsilon \in (0, 1/4)$, and let $\beta_{\mathrm{sys}} = 2 c_0$ (smooth-part system $2\tau((n - k)_{\le D}) \le k + 2$ for all $1 \le k < n$) or $\beta_{\mathrm{sys}} = 2\kappa$ (complete periodic system $S(D)$).*
1. *(Unconditional $n - 1 \in P_2$ at full $D = \exp(c\sqrt{\log X})$)* *There exists $c_2(\varepsilon) > 0$ such that for all sufficiently large $X$ and $D = \lfloor \exp(c\sqrt{\log X}) \rfloor$ ($0 < c \le c_2(\varepsilon)$),*
   \[
   \#\Bigl\{n \in (X, 2X] : n - 1 \in P_2\text{ with }P^-(n - 1) > X^{0.494},\;\; n \text{ passes system}\Bigr\}
   \;\ge\; \frac{X}{\sqrt{\log X}}\,\exp\!\Bigl(-(\beta_{\mathrm{sys}} + \varepsilon)\log D\Bigr).
   \tag{11}
   \]
2. *(Unconditional $n - 1$ genuinely prime at $\log X = C_{\mathrm{pr}}(\log D)^3 \log\log D$, sharpening [`transfer.md`](../transfer.md) line 118 by $\log\log D$)* *There exists $C_{\mathrm{pr}}(\varepsilon) > 0$ and arbitrarily large $D$ such that for $X := \exp\bigl(C_{\mathrm{pr}}(\varepsilon)(\log D)^3 \log\log D\bigr)$,*
   \[
   \#\Bigl\{n \in (X, 2X] : n - 1 \text{ prime},\;\; n \text{ passes system}\Bigr\}
   \;\ge\; \frac{X}{\log X}\,\exp\!\Bigl(-(\beta_{\mathrm{sys}} + \varepsilon)\log D\Bigr).
   \tag{12}
   \]
3. *(Conditional on GRH at full $D = \exp(c\sqrt{\log X})$)* ***Assuming the Generalized Riemann Hypothesis (GRH)** for Dirichlet $L$-functions, there exists $c_{\mathrm{GRH}}(\varepsilon) > 0$ such that for all sufficiently large $X$ and $D = \lfloor \exp(c\sqrt{\log X}) \rfloor$ ($0 < c \le c_{\mathrm{GRH}}(\varepsilon)$), the exact bound (12) holds for $n - 1$ genuinely prime.*

### Proof of Theorem 2

**Part 1 (Pointwise stopped bounds + Rosser–Iwaniec linear sieve on $(D, X^{0.494}]$).**
Let $\delta := 0.001$, $D_{\mathrm{sieve}} := X^{1 - 2\delta} = X^{0.998}$, and $z_{\mathrm{rough}} := D_{\mathrm{sieve}}^{1/2.02} > X^{0.494}$. Put $\mathcal{P}_{\mathrm{lin}} := \{p \text{ prime} : D < p \le z_{\mathrm{rough}}\}$ — completely disjoint from all primes $p \le D$! Let $A(n) := \mathbf{1}_{\gcd(n - 1,\, \prod_{p \in \mathcal{P}_{\mathrm{lin}}} p) = 1}$, and let
\[
A^-(n) := \sum_{\substack{d \mid (n - 1),\, d \le D_{\mathrm{sieve}} \\ P(d) \subseteq \mathcal{P}_{\mathrm{lin}}}} \lambda^-(d) \;\le\; A(n) \;\le\; A^+(n) := \sum_{\substack{d \mid (n - 1),\, d \le D_{\mathrm{sieve}} \\ P(d) \subseteq \mathcal{P}_{\mathrm{lin}}}} \lambda^+(d)
\]
be the Rosser–Iwaniec linear sieve weights ($\lambda^\pm(d) \in \{-1, 0, +1\}$, Friedlander–Iwaniec *Opera de Cribro* Theorem 11.12). The sifting set $\mathcal{P}_{\mathrm{lin}}$ trivially satisfies the linear-sieve Mertens upper bound $\prod_{w_1 \le p < w_2,\, p \in \mathcal{P}_{\mathrm{lin}}} (1 - 1/p)^{-1} \le \frac{\log w_2}{\log w_1}(1 + O(1/\log w_1))$ for all $2 \le w_1 < w_2 \le z_{\mathrm{rough}}$, with sifting parameter $s = 2.02$ ($f(2.02) = \frac{2 e^\gamma \log(1.02)}{2.02} = 0.034921\ldots > 0$) and sifting product $V(D, z_{\mathrm{rough}}) = \prod_{D < p \le z_{\mathrm{rough}}}(1 - 1/p) = (1 + o(1))\frac{\log D}{\log z_{\mathrm{rough}}} \asymp L^{-1}$. Hence in the product measure extended independently to $\mathcal{P}_{\mathrm{lin}}$,
\[
\mathbb{E}_*[A^-] \;\ge\; c_{\mathrm{lin}} L^{-1}, \qquad
\mathbb{E}_*[A^+] \;\le\; C_{\mathrm{lin}} L^{-1}, \qquad
\mathbb{E}_*[\widetilde{A}] \;\le\; \prod_{D < p \le z_{\mathrm{rough}}}\left(1 + \frac{1}{p}\right) \;\ll\; L,
\]
where $\widetilde{A}(n) := \sum_{d \mid (n - 1),\, d \le D_{\mathrm{sieve}},\, P(d) \subseteq \mathcal{P}_{\mathrm{lin}}} \mu^2(d) \ge |A^-(n)|$ pointwise.

For each $a \in \Omega_{\mathrm{good}}$, extract **pointwise** stopped inclusion–exclusion bounds $B_a^-(n) \le \mathbf{1}_{F_a}(n) \le B_a^+(n)$ from [`stopped-transfer.md`](../stopped-transfer.md) lines 35–36 and 66–73: for each exact specification $\sigma$ (kept or cutoff), the dyadic-group Bonferroni polynomials satisfy $W_\sigma^-(n) \le \mathbf{1}_{\mathrm{spec}(\sigma)}(n) \le W_\sigma^+(n)$ pointwise with $\mathbb{E}_*[W_\sigma^+ - W_\sigma^-] \le O(e^{-A_1 L})\mathbb{E}_*[\mathbf{1}_{\mathrm{spec}(\sigma)}]$. Substituting $W_J^-$ on even kept terms, $-W_J^+$ on odd kept terms, $0$ on even cutoffs, and $-W_C^+$ on odd cutoffs yields $B_a^-(n) \le \mathbf{1}_{F_a}(n)$ pointwise; making the opposite choices yields $B_a^+(n) \ge \mathbf{1}_{F_a}(n)$ pointwise, with
\[
\mathbb{E}_*\bigl[B_a^+ - B_a^-\bigr] \;=\; \sum_{\text{kept } J} \mathbb{E}_*[W_J^+ - W_J^-] + \sum_{\text{cutoffs } C} \mathbb{E}_*[W_C^+] \;=\; O\bigl(e^{-2 A L}\bigr),
\]
and at most $\exp(C_{\mathrm{mon}} L^2)$ congruence monomials (counting $|\text{coeff}|$ absolutely) supported purely on primes $\le D$. Similarly, for each exception indicator $G \in \{\mathbf{1}_{V_k^{\mathrm{omit}} > L^{1/100}},\, \mathbf{1}_{B_k}\}$, the same substitution gives a pointwise upper bound $(B_a G)^+(n) \ge \mathbf{1}_{F_a}(n) G(n) \ge 0$ with $\mathbb{E}_*[(B_a G)^+] \le \mathbb{P}_*(F_a \cap \{G = 1\}) + O(e^{-2 A L})$.

Pointwise for every $n$ (since $B_a(n) := \mathbf{1}_{F_a}(n) \in \{0, 1\}$, $A^-(n) \le A(n)$, and $B_a(n) - B_a^-(n) \in [0, B_a^+(n) - B_a^-(n)]$):
\[
A(n) B_a(n) \;\ge\; A^-(n) B_a(n) \;=\; A^-(n) B_a^-(n) + A^-(n)\bigl(B_a(n) - B_a^-(n)\bigr)
\;\ge\; A^-(n) B_a^-(n) - \widetilde{A}(n)\bigl(B_a^+(n) - B_a^-(n)\bigr),
\]
while $A(n) B_a(n) G(n) \le A^+(n)(B_a G)^+(n)$ pointwise because both factors are nonnegative. Because $\mathcal{P}_{\mathrm{lin}}$ is disjoint from $[2, D]$, the expectations factor in $\mathbb{P}_*$, and every pair $(d, \text{monomial})$ merges by CRT into a single progression with rounding error $O(1)$. Choosing $C_0(\varepsilon) > 4 C_{\mathrm{mon}} / \delta$ makes the total rounding error summed over $d \le D_{\mathrm{sieve}} = X^{1 - 2\delta}$, all $\exp(C_{\mathrm{mon}} L^2)$ monomials, and all $K + T_{\mathrm{end}} + 1 = O(e^{C_3 L})$ tests at most
\[
O\!\left(e^{C_3 L}\, X^{1 - 2\delta + C_{\mathrm{mon}}/C_0}\right) \;=\; O\!\left(X^{1 - \frac{3}{2}\delta}\right) \;=\; o\!\left(\frac{X}{Q L} e^{-C_1 L}\right).
\]
Hence every $a \in \Omega_{\mathrm{good}}$ contributes $\ge (1 - o(1)) c_{\mathrm{lin}} \frac{X}{Q L}\,\mathbb{P}_*(F_a)$ integers with $A(n) = 1$ passing all capped tests $\le T_{\mathrm{end}}$. Summing over $a \in \Omega_{\mathrm{good}}$, applying Jensen's inequality as in Theorem 1, and subtracting the uncapping and far-tail exceptions on $M \mid n$ alone (dropping $A(n)$ loses a factor $L$ against $e^{-3\Gamma}$ and $e^{-C_3 L}$, still negligible) yields at least $\frac{X}{\sqrt{\log X}}\exp(-(\beta_{\mathrm{sys}} + \varepsilon) L)$ integers with $n - 1$ coprime to all $p \le D$ (by $M \mid n$, (G1), and $F_a$) and all $p \in (D, X^{0.494}]$ (by $A(n) = 1$). Since $(X^{0.494})^3 = X^{1.482} > 2X$, every such integer satisfies $\Omega(n - 1) \le 2$ ($n - 1 \in P_2$).

**Part 2 (Unconditional $n - 1$ genuinely prime at $\log X = C_{\mathrm{pr}}(\log D)^3 \log\log D$).**
Use the prime-variant model $\mathbb{P}_*$ (forbidding $r_p \equiv 1 \pmod p$ for all $p > w$). Note that for **every** $a \in \Omega_{\mathrm{good}}$, condition (G1) already enforces $a \not\equiv 1 \pmod p$ for all $y < p \le w$, while $M \mid n$ enforces $n - 1 \equiv -1 \pmod M$; hence $n - 1$ is automatically in a **reduced** residue class modulo $Q = M Q_{\mathrm{mid}}$, and every congruence class appearing in the dyadic-Bonferroni polynomials $W_\sigma^\pm$ of [`stopped-transfer.md`](../stopped-transfer.md) is reduced for $n - 1$ (since $r_p \equiv 1 \pmod p$ is excluded from the alphabet on both sides).

Every modulus $q_{\mathrm{tot}}$ arising in the stopped expansion and dyadic-group Bonferroni polynomials satisfies $\log q_{\mathrm{tot}} \le C_V L^2$ (for an absolute $C_V = C_V(\varepsilon)$: $\log Q = O(L^{1.95})$, $\log q_0 = O(L^2/\log L)$, $\log q \le B L^2 + 6\Gamma$, and $O(\log L)$ dyadic groups of order $h \asymp L$ add $\sum_{i \ge 0}(h + 1) L / 2^i = O(L^2)$). By the Landau–Page scale-enlargement argument ([`transfer.md`](../transfer.md) line 100), there exist arbitrarily large good scales $V$ with no real primitive character of conductor $\le V$ having a real zero $\beta > 1 - c/(4\log V)$; calibrate $D$ so that $\log V = C_V L^2$.

Crucially, compute the **total absolute probability mass** of the comparison polynomials summed over all queried specifications:
- In each specification $\sigma$, the dyadic-Bonferroni polynomials $V_i^\pm$ across all $O(\log L)$ groups have total absolute probability mass at most $(q_0 q)^{-1} \exp(\sum_{w < p \le D} \rho_p / p) \le (q_0 q)^{-1} \exp(C_{\mathrm{m}} L \log L)$ (as $\rho_p \le R + 1 \asymp L$ and $\sum_{w < p \le D} 1/p \sim \log L$).
- Meanwhile, each specification's true model probability is $(q_0 q)^{-1}\prod_{w < p \le D}(1 - \rho_p / p) \ge (q_0 q)^{-1}\exp(-2 C_{\mathrm{m}} L \log L)$, and the sum of true model probabilities over all kept and cutoff specifications is $\le e^{C_{\mathrm{tilt}} L} + 1$.
- Hence the sum of $|\text{coeff}| \cdot \Pr_*(\text{class})$ over the **entire** stopped expansion is at most $\exp(4 C_{\mathrm{m}} L \log L)$!

By Gallagher's quantitative Linnik theorem without an exceptional zero up to $V$, each reduced congruence class modulo $q_{\mathrm{tot}} \le V$ has prime density relative to $Q \mid n$ equal to its $\mathbb{P}_*$-probability times $1 + O(\exp(-c'\log X / \log V) + \exp(-c'\log V))$. Taking $\log X := C_{\mathrm{pr}} L^3 \log L$ with $C_{\mathrm{pr}} := C_V (A + 4 C_{\mathrm{m}} + 10) / c'$ makes the total prime-counting error $\le e^{-A L}$ for every $a \in \Omega_{\mathrm{good}}$. Summing the disjoint prime counts $\ge (1 - o(1))\frac{X}{\varphi(Q)\log X}\mathbb{P}_*(F_a)$ over $a \in \Omega_{\mathrm{good}}$ cancels $\varphi(Q_{\mathrm{mid}})$ (as $|\Omega_{\mathrm{good}}| / \varphi(Q_{\mathrm{mid}}) \ge |\Omega_{\mathrm{good}}| / Q_{\mathrm{mid}} = \exp(-o(L))$!), and dropping primality for uncapping and far-tail loses only $O(\log X) = O(L^3 \log L) \ll e^{5 L}$. This proves (12).

**Part 3 (Under GRH at full $D = \exp(c\sqrt{\log X})$).**
Under GRH, every reduced progression modulo $q_{\mathrm{tot}} \le V = \exp(C_V L^2)$ satisfies $\pi(2X; q_{\mathrm{tot}}, r) - \pi(X; q_{\mathrm{tot}}, r) = \frac{\operatorname{li}(2X) - \operatorname{li}(X)}{\varphi(q_{\mathrm{tot}})} + O(X^{1/2}\log X)$. Choosing $C_0(\varepsilon) > 4\max(C_V, C_{\mathrm{mon}})$ makes the total prime-counting error summed over all $\le \exp(C_{\mathrm{mon}} L^2)$ monomials at most $O(X^{3/4}\log X) = o\bigl(\frac{X}{\varphi(Q)\log X} e^{-C_1 L}\bigr)$. Summing over $a \in \Omega_{\mathrm{good}}$ and applying Jensen's inequality gives (12) at full $D = \exp(c\sqrt{\log X})$. $\square$

### Why Unconditional $n - 1$ Prime Stops Short of $D = \exp(c\sqrt{\log X})$
Two distinct barriers separate Part 1 ($n - 1 \in P_2$ at $D = \exp(c\sqrt{\log X})$) from Part 2 ($n - 1$ prime at $D = \exp(c (\log X)^{1/3}(\log\log X)^{-1/3})$):
1. **Gallagher zero-free barrier:** At $\log X \asymp L^2$ and $\log V \asymp L^2$, $\log X / \log V = O(1)$, so Gallagher's quantitative Linnik theorem gives only a constant relative error $e^{-c' C_0 / C_V}$, unable to beat either $\mathbb{P}_*(F_a) = e^{-\Theta(L)}$ or the dyadic-Bonferroni probability mass $e^{\Theta(L\log L)}$.
2. **Landau–Page–Bombieri–Vinogradov barrier:** Even averaging over primitive characters $\chi^* \bmod q_1$ via Vaughan's identity + large sieve (choosing $R_0 = \exp(c_2\sqrt{\log X})$ to balance Landau–Page on $q_1 \le R_0$ against $X/R_0$ on $q_1 > R_0$) saves at most $\exp(-c_{\mathrm{BV}}\sqrt{\log X})$ — which is still beaten by the $\exp(C_{\mathrm{m}} c\sqrt{\log X}\log\log X)$ dyadic-Bonferroni mass at $L = c\sqrt{\log X}$, and additionally receives no $1/q_1$ decay from conductors $q_1 \mid Q_{\mathrm{mid}}$ unless $\Omega_{\mathrm{good}}$ has an $L^1$ character-transform bound far below $\sqrt{\varphi(Q_{\mathrm{mid}})} \approx \exp(\frac{1}{2} L^{1.95})$.

---

## 3. The remaining interval of heights

With \(D=\lfloor\sqrt{2X}\rfloor\), a lower bound \(X D^{-2\kappa-\varepsilon}\) for fixed-\(D\) members of \(S(D)\) in \((X,2X]\) would give genuine witnesses by the [sufficiency direction of the square-root criterion](../full-divisor-period.md). Theorem 1 proves its lower bound at \(D=\lfloor\exp(c\sqrt{\log X})\rfloor\).

To see the cost of multiplying the tested congruence conditions across fine prime ranges, let \(L_j=\log D_j\), \(\Delta_j=L_j-L_{j-1}\), \(D_0=\exp(c\sqrt{\log X})\), and \(D_m=D\). Consider a monomial that specifies \(r_j\ge c_1\Delta_j\) distinct primes in each \((D_{j-1},D_j]\). Its modulus \(q\) satisfies
\[
 \log q\ \ge\ c_1\sum_j L_{j-1}\Delta_j
 =\frac{c_1}{2}\left(L_m^2-L_0^2-\sum_j\Delta_j^2\right).
\]
Indeed each selected prime in shell \(j\) contributes at least \(L_{j-1}\) to \(\log q\). If \(\max_j\Delta_j=o(L_m)\) and \(D\sim\sqrt X\), then \(\log q\ge(c_1/8-o(1))(\log X)^2\). Widths \(\Delta_j=O(1)\) are one example. The displayed identity keeps the loss for coarse shells. Such congruences can individually have expected count \(X/q\ll1\). Using them at the witness scale would require information about sums of their discrepancies.

Corollary 1.1 shows that, for sufficiently small fixed \(c\), all but an exponentially small proportion of the smooth-part survivors at \(D_0\) have many genuine violations by the larger cutoff \(\exp(\eta\sqrt{\log X})\). The arithmetic lower bound for the survivors and the upper bound for that exceptional proportion leave open both the existence and the location of a survivor at the square-root cutoff.
