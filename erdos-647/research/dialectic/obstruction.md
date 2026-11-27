# Dialectic Antithesis for Erdős–Selfridge #647: Two-Scale Obstructions, Uniform Gap Limits, and Cross-Examination of Constructive Models

**Status.** Antithesis report for Erdős–Selfridge #647 ($E(n) := \max_{1 \le k < n}(\tau(n - k) - k) \le 2$ for $n > 24$). No proof of $C(\infty) = 0$ is claimed. Instead, we establish:

1. **Theorem 1 (Unconditional Two-Scale Uniform Counting Bound):** An unconditional improvement over every prior counting bound in this repository, raising the saving from $\exp(-c\sqrt{\log X}/\log\log X)$ to $\exp\!\left(-c\sqrt{\log X / \log\log X}\right)$ uniformly over all intervals of length $X$ and directly on growing-LCM progressions $M \mid n$ ($M = X^{o(1)}$), using genuinely two-scale prime mixing.
2. **Theorem 2 (Uniform Single-Scale Ceiling, Multi-Scale Covering Necessity, and Uniform vs. Almost-All Gaps):** Exact obstructions ruling out naive single-scale covering routes, characterizing maximal gaps above $d^*(V)^2$ (with both endpoints explicitly controlled), and refuting uniform short-interval Dirichlet divisor asymptotics at $H \le \frac{1}{5}\log X$.
3. **Direct Test on the 14-Prime Counterexample and Shifts 21 & 120:** Explicit all-$k$ profinite counterexamples on all three 14-prime branches (`16`, `56`, `120`) showing no local congruence forces failure at 21 or 120, alongside a 15th-prime local sub-branch (`56 mod 128`, `20 mod 25`) and two-scale failure decomposition of `77733076741658784646200`.
4. **Reconciled Cross-Examination of Revised [`research/dialectic/construction.md`](construction.md):** Rigorous confirmation of what holds strictly inside the revised independent-prime + free-lift model $\mathcal{P}_\alpha \times (G_p)$ (including Wiener–Ikehara Step 1a, the $2K$ split in Step 3, and the conditional full-window tail domination in Step 4), paired with five concrete counterarguments: exact partial-sum lower bounds (zero tail grid, zero bin rounding, zero Poisson approximation) refuting §3.2's claimed $10^{15{,}000}\text{–}10^{30{,}000}$ surrogate crossover while distinguishing the independent-shift surrogate from the correlated prime-residue model; exact modulus-cost audit of the revised 300-sample $10^{23}$ table and candidate `31622476433310344181600`; modeled-vs-arithmetic reconciliation of Step 4 against our unconditional $X^{1-o(1)}$ arithmetic tail-failure lower bound; model-to-arithmetic transfer barriers; and direct application of Theorem 1 to $M \mid n$.
5. **Audit of the Unconditional Subexponential Mid-Prime Bridge ($y = \exp(L^\delta)$, $\delta < 1/(1+\alpha) = 0.25074$):** Step-by-step verification confirming validity (with two minor formal clarifications) and synthesizing the resulting exact unconditional sandwich using the $\theta = \delta/2$ parameterization of Lemma 1.

All finite computations and model audits are independently reproducible via [`verify_obstruction.py`](verify_obstruction.py). All logarithms are natural unless subscripted.

---

## 1. Theorem 1: Unconditional Two-Scale Uniform Counting Bound

Let $C_H(I) := \#\{n \in I : n > H \text{ and } \tau(n - k) \le k + 2 \text{ for all } 1 \le k \le H\}$.

**Theorem 1 (Two-Scale Prime Mixing).** *There exists an absolute constant $c > 0$ such that for all sufficiently large integers $X$ and every interval $I$ of $X$ consecutive integers (uniformly in the location of $I$), setting $H = \lfloor (\log X)^2 \rfloor$,*
\[
C_H(I) \ll X \exp\!\left(-c \sqrt{\frac{\log X}{\log \log X}}\right).
\]
*Consequently, the count of full witnesses satisfies $C(X) \ll X \exp\!\left(-c\sqrt{\log X / \log\log X}\right)$. Moreover, for any modulus $M \le X^{1/4}$ supported on primes $\le H$ and any residue $a_0 \bmod M$ (in particular, the growing-LCM progression $M \mid n$ of `construction.md`),*
\[
\#\{n \in I : n \equiv a_0 \pmod M,\; n > H,\; \forall 1 \le k \le H,\; \tau(n-k) \le k+2\}
\ll \frac{X}{M} \exp\!\left(-c \sqrt{\frac{\log X}{\log \log X}}\right).
\]

**Exact reach.** This improves `research/obstruction/obstruction.md` and `research/density/candidate-count.tex` ($\exp(-c\sqrt{\log X}/\log\log X)$) by a full factor of $\sqrt{\log\log X}$ in the exponent. The bound remains $X^{1-o(1)}$ and does not rule out isolated witnesses.

**Why prior single-scale proofs lost $\sqrt{\log\log X}$.** In `research/obstruction/obstruction.md`, using only large primes $\mathcal{P}_2 = (H, z_2]$ yields $\lambda \sim B := \prod_{H < p \le z_2}(1 + 1/p) \sim \log z_2 / \log H$, while multilinear transfer requires degree $T \asymp R \log H \asymp \log z_2$, so $T \log z_2 \le L$ caps $\log z_2 \ll \sqrt{L}$ and $\lambda \ll \sqrt{L} / \log L$. By mixing a **small-prime scale** $\mathcal{P}_1 = \{p \le z_1\}$ with $\mathcal{P}_2 = (H, z_2]$, we prove a deterministic all-residue lower bound showing that small primes multiply $\lambda$ by $\Omega(\log z_1) = \Omega(\log L)$ on **every** residue class $a \bmod \prod_{p \le z_1} p$, cancelling the $\log H$ denominator in $\lambda$: we get $\lambda \asymp \log z_2$, hence $T \log z_2 \asymp (\log z_2)^2 \log L \le L \implies \lambda \asymp \sqrt{L / \log L}$.

### Proof of Theorem 1

Put $L = \log X$ and $H = \lfloor L^2 \rfloor$. Fix a sufficiently large absolute integer $s \ge 20$ for the Fundamental Lemma of the Combinatorial Sieve (below), and set
\[
z_1 := \lfloor L^{1/(15s)} \rfloor, \qquad M_1 := \prod_{p \le z_1} p, \qquad z_2 := \exp\!\left(\eta \sqrt{\frac{L}{\log L}}\right),
\]
where $\eta > 0$ is a small absolute constant chosen below. By Chebyshev's bound, $\log M_1 \le 2 z_1 = o(L)$, so $M_1 \le X^{1/4}$ for large $X$. Partition $I$ into $M_1$ arithmetic progressions $I_a := \{n \in I : n \equiv a \pmod{M_1}\}$, each of length $X_a \in \{\lfloor X/M_1 \rfloor, \lceil X/M_1 \rceil\}$ satisfying $X_a \ge \frac{1}{2} X^{3/4}$ and $\sum_{a=0}^{M_1 - 1} X_a = X$.

For each fixed $a \bmod M_1$ and $1 \le k \le H$, write $Z_k(a) := 2^{\omega_{\le z_1}(a - k)}$. Since $p \mid (n - k) \iff p \mid (a - k)$ for all $p \le z_1$ and $n \in I_a$, $Z_k(a)$ is constant on $I_a$. For any $Y > 0$, put
\[
N_a(Y) := \#\bigl\{1 \le k \le H : Z_k(a) \cdot Y > k + 2\bigr\}.
\]

#### Lemma 1 (Deterministic All-Residue Small-Prime Boost, Parameterized)
*Fix any $\theta \in (0, 1/3]$ and let $s \ge 20$ be the fixed Fundamental Lemma parameter above. For any integer $z_1$ satisfying $L^{\theta/(10s)} \le z_1 \le L^{\theta/(5s)}$, write $M_1 := \prod_{p \le z_1} p$, $Z_k(a) := 2^{\omega_{\le z_1}(a-k)}$, and $N_a(Y) := \#\{1 \le k \le H : Z_k(a) \cdot Y > k + 2\}$. There exists a constant $c_0(\theta) > 0$ (depending only on $\theta$ and $s$) such that for all sufficiently large $L \ge L_0(\theta, s)$, every $a \in \mathbb{Z}$, and every $Y \in [L^\theta,\, H_0]$ where $H_0 := H / (10 (\log L)^2)$,*
\[
N_a(Y) \ge c_0(\theta)\, Y \log L.
\]
*(Theorem 1 uses $\theta = 1/3$ and $z_1 = \lfloor L^{1/(15s)} \rfloor$, giving an absolute constant $c_0 = c_0(1/3) > 0$; Section 5 uses $\theta = \delta/2$ and $z_1 = \lfloor L^{\delta/(20s)} \rfloor$.)*

*Proof of Lemma 1.* Put $r_{\max} := \lfloor 2 \log_2 \log L \rfloor$ so that $2^{r_{\max}} \le (\log L)^2$. For $1 \le r \le r_{\max}$, define the pairwise disjoint integer intervals
\[
J_r := \bigl(\lfloor Y 2^{r-1} \rfloor - 3,\; \lfloor Y 2^r \rfloor - 3\bigr] \cap \mathbb{Z}.
\]
For large $L$, $Y \ge L^\theta > 10$ gives $J_r \subseteq \{1, \dots, H\}$ (since $Y 2^{r_{\max}} \le H_0 (\log L)^2 = H/10$), $|J_r| \ge \frac{1}{2} Y 2^{r-1}$, and every $k \in J_r$ satisfies $k + 2 < Y 2^r$. Set
\[
\mathcal{D}_r := \bigl\{d \le Y^{1/4} : \mu^2(d) = 1,\; P^+(d) \le z_1,\; \omega(d) = r\bigr\},
\]
and for each $d \in \mathcal{D}_r$, define
\[
E_{r, d} := \bigl\{k \in J_r : d \mid (a - k) \text{ and } \gcd\bigl((a - k)/d,\; M_1 / d\bigr) = 1\bigr\}.
\]
For every $k \in E_{r, d}$, a prime $p \le z_1$ divides $a - k$ if and only if $p \mid d$ (since $M_1 = \prod_{p \le z_1} p$ is squarefree, $p \mid d$ forces $p \mid (a-k)$ while $p \nmid d$ forces $p \mid (M_1 / d)$ and hence $p \nmid (a-k)/d$, so $p \nmid (a-k)$). Thus $\operatorname{rad}((a - k)_{\le z_1}) = d$ uniquely, making the sets $E_{r, d}$ ($d \in \mathcal{D}_r$) pairwise disjoint, and giving $Z_k(a) Y = 2^r Y > k + 2$ on $E_{r, d}$. Consequently,
\[
N_a(Y) \ge \sum_{r=1}^{r_{\max}} \sum_{d \in \mathcal{D}_r} |E_{r, d}|.
\]

For fixed $r$ and $d \in \mathcal{D}_r$, as $k$ runs through $J_r$ with $d \mid (a - k)$, the quotient $u = (a - k)/d$ runs over a contiguous interval $\mathcal{U}$ of length $|\mathcal{U}| \ge |J_r|/d - 1$. We sift $\mathcal{U}$ by the prime set $\mathcal{Q}_d := \{p \le z_1 : p \nmid d\}$. Every squarefree $e$ supported on $\mathcal{Q}_d$ divides $|\mathcal{U}|/e + r_e$ elements of $\mathcal{U}$ with $|r_e| \le 1$. Since $\prod_{w \le p < z,\, p \in \mathcal{Q}_d}(1 - 1/p)^{-1} \le \prod_{w \le p < z}(1 - 1/p)^{-1} \le \frac{\log z}{\log w}(1 + K_0/\log w)$ uniformly in $d$, the Fundamental Lemma of the Combinatorial Sieve (Iwaniec–Kowalski, *Analytic Number Theory*, Lemma 6.8) with dimension $\kappa = 1$ and sifting level $D_0 := z_1^s \le L^{\theta/5} \le Y^{1/5}$ yields, for $s \ge 20$ fixed sufficiently large that the main-term factor is $\ge 1/2$,
\[
|E_{r, d}| \ge \frac{1}{2} |\mathcal{U}| \prod_{p \in \mathcal{Q}_d}\!\left(1 - \frac{1}{p}\right) - D_0
\ge \frac{1}{4} \frac{Y 2^{r-1}}{d} \prod_{p \le z_1}\!\left(1 - \frac{1}{p}\right) - 2 Y^{1/5}.
\]
Because $r = \omega(d)$ is uniquely determined by $d$, there are at most $Y^{1/4}$ pairs $(r, d)$ in total, so the accumulated remainder is at most $2 Y^{9/20} = o(Y)$. Hence
\[
N_a(Y) \ge \frac{1}{8} Y \prod_{p \le z_1}\!\left(1 - \frac{1}{p}\right) \sum_{\substack{d \le Y^{1/4},\; \mu^2(d)=1 \\ P^+(d) \le z_1,\; 1 \le \omega(d) \le r_{\max}}} \frac{2^{\omega(d)}}{d} - 2 Y^{9/20}.
\]
Compare the restricted sum with the full Euler product $\Pi := \prod_{p \le z_1}(1 + 2/p)$:
1. $d = 1$ contributes $1 = o(\Pi)$.
2. For $d > Y^{1/4}$, apply Rankin's trick with $\sigma := 1/\log z_1$. Since $z_1 \le L^{\theta/(5s)} \le Y^{1/(5s)} \le Y^{1/100}$, we have $Y^{-\sigma/4} \le e^{-25}$, while
   \[
   \prod_{p \le z_1} \frac{1 + 2p^\sigma/p}{1 + 2/p} \le \exp\!\left(\sum_{p \le z_1} \frac{2(p^\sigma - 1)}{p}\right) \le \exp\!\left(\frac{2e}{\log z_1}\sum_{p \le z_1}\frac{\log p}{p}\right) \le e^{10}
   \]
   for large $z_1$. Thus the $d > Y^{1/4}$ tail contributes at most $e^{-15} \Pi$.
3. Under the tilted probability law $\mathbb{P}^*(d) := \Pi^{-1} \mu^2(d) 2^{\omega(d)} / d$, the prime indicators $\mathbf{1}_{p \mid d}$ are independent Bernoullis with parameters $2/(p+2)$, so $\mathbb{E}^*[\omega(d)] = 2\log\log z_1 + O(1) = 2\log\log L + O_\theta(1)$ (using $z_1 \ge L^{\theta/(10s)}$) and $\operatorname{Var}^*(\omega(d)) = O(\log\log L)$. Since $r_{\max} = \lfloor (2/\log 2)\log\log L \rfloor \ge 2.88\log\log L$, Chebyshev's inequality gives $\mathbb{P}^*(\omega(d) > r_{\max}) = O_\theta(1/\log\log L) = o_\theta(1)$.

Therefore, for $L \ge L_0(\theta, s)$, the restricted sum is at least $\frac{1}{2}\Pi$, giving
\[
N_a(Y) \ge \frac{1}{16} Y \prod_{p \le z_1}\!\left(1 - \frac{1}{p}\right)\!\left(1 + \frac{2}{p}\right) - 2 Y^{9/20}.
\]
Since $(1 - 1/2)(1 + 2/2) = 1$ and $(1 - 1/p)(1 + 2/p) = 1 + 1/p - 2/p^2 > 1$ for $p \ge 3$, Mertens' theorem and $\log z_1 \ge \frac{\theta}{10s}\log L$ give $\prod_{p \le z_1}(1 - 1/p)(1 + 2/p) \ge \frac{c_1 \theta}{11 s}\log L$ with an absolute constant $c_1 > 0$. This proves Lemma 1 with $c_0(\theta) = \frac{c_1 \theta}{200 s} > 0$. *(Remark: Replacing the Fundamental Lemma by completely elementary odd-order Bonferroni on $p \le z_1$ with $z_1 = \exp(\log L / (2000\log\log L))$ gives a 100% self-contained proof of $N_a(Y) \gg Y \log L / \log\log L$ and $C_H(I) \ll X \exp(-c\sqrt{L / (\log L \log\log L)})$.)* $\square$

#### Completing the Proof of Theorem 1
Let $\mathcal{P}_2 := \{p \text{ prime} : H < p \le z_2\}$. Every $p \in \mathcal{P}_2$ is coprime to $M_1$ and exceeds $H$, so it divides at most one shift $n - k$ ($1 \le k \le H$). On $I_a$, let $W_k(n) := \#\{p \in \mathcal{P}_2 : p \mid n - k\}$ and define the event $A_k(a) := \{Z_k(a) \cdot 2^{W_k} > k + 2\}$. Every counted $n \in I_a$ ($n > H$) satisfies $\tau(n - k) \ge Z_k(a) 2^{W_k(n)}$, hence avoids $\bigcup_{k=1}^H A_k(a)$.

Compare the uniform distribution on $I_a$ with the independent-prime model on $\mathcal{P}_2$ (expectations $\mathbb{E}_{I_a}, \mathbb{E}_m$). In the model each $W_k$ has common law $W$ with
\[
B := \mathbb{E}_m[2^W] = \prod_{H < p \le z_2}\!\left(1 + \frac{1}{p}\right) \sim \frac{\log z_2}{\log H} \sim \frac{\eta}{2}\sqrt{\frac{L}{(\log L)^3}}, \qquad \mathbb{E}_m[4^W] \le B^3.
\]
Eventually $B / 10 \ge L^{1/3}$, while Markov's inequality gives
\[
\mathbb{E}_m\bigl[2^W \mathbf{1}_{2^W > H_0}\bigr] \le \frac{B^3}{H_0} = \frac{10 B^3 (\log L)^2}{H} \ll L^{-1/2} (\log L)^{-5/2} = o(B).
\]
Since $\mathbb{E}_m[2^W \mathbf{1}_{2^W < B/10}] \le \frac{1}{10} B$, we have $\mathbb{E}_m[2^W \mathbf{1}_{B/10 \le 2^W \le H_0}] \ge \frac{4}{5} B$ for large $L$. Applying Lemma 1 pointwise on $2^W \in [B/10, H_0]$ gives, uniformly in $a \bmod M_1$,
\[
\lambda(a) := \sum_{k=1}^H \Pr_m(A_k(a)) = \mathbb{E}_m\bigl[N_a(2^W)\bigr] \ge \frac{4}{5} c_0 B \log L \sim \frac{2 c_0 \eta}{5} \sqrt{\frac{L}{\log L}}.
\]
Set $\lambda_0 := \frac{c_0 \eta}{3}\sqrt{L / \log L}$. Because each term $\Pr_m(A_k(a)) \in [0, 1]$ and $\lambda(a) \ge \lambda_0$, there is a minimal prefix $H_a \le H$ such that
\[
\lambda_0 \le \lambda'(a) := \sum_{k=1}^{H_a} \Pr_m(A_k(a)) \le \lambda_0 + 1.
\]
Put $V'_a := \sum_{k=1}^{H_a} \mathbf{1}_{A_k(a)}$. Every counted $n \in I_a$ has $V'_a(n) = 0$.

Now apply the exact negative-association and multilinear-polynomial transfer of `research/obstruction/obstruction.md` to $V'_a$ on $I_a$:
- For fixed $a$, each $A_k(a) = \{W_k > \log_2((k+2)/Z_k(a))\}$ is an increasing event in the $k$-th column $\{X_{p, k} : p \in \mathcal{P}_2\}$. Hence $\{\mathbf{1}_{A_k(a)}\}_{k=1}^{H_a}$ is negatively associated in the model, giving $\Pr_m(V'_a = 0) \le e^{-\lambda'(a)}$ and $\mathbb{E}_m\binom{V'_a}{j} \le \lambda'(a)^j / j!$.
- Let $R$ be the least even integer $\ge 10(\lambda_0 + 1)$ and $T := \lceil 100 R \log(H + 2) \rceil$. For every $J \subseteq \{1, \dots, H_a\}$ of size $1 \le r \le R$, every compatible squarefree monomial $d = \prod_{(p,k)\in S} p$ is coprime to $M_1$, hence selects a single residue class of $t$ modulo $d$ inside $I_a = \{a + M_1 t\}$ (length $X_a$), incurring rounding error at most $1 / X_a$.
- With $\mu_2 := \sum_{H < p \le z_2} 1/p \le \log L \le \log(H + 2)$, the comparison error per $J$ is at most
  \[
  |\mathbb{E}_{I_a} F_J - \mathbb{E}_m F_J| \le 2(1 + 3^T)\frac{(r\mu_2)^T}{T!} + \frac{(10 r z_2)^{T + 1}}{X_a} \le 4 e^{-2T} + \frac{(10 R z_2)^{T + 1}}{X_a}.
  \]
- The number of sets $J$ of size $\le R$ is at most $(H + 1)^{R + 1} \le e^{T / 50}$. Meanwhile,
  \[
  (T + 1)\log(10 R z_2) = (1 + o(1)) T \log z_2 = \left(\frac{2000 c_0}{3} \eta^2 + o(1)\right) L.
  \]
  Fixing $\eta > 0$ small enough that $\frac{2000 c_0}{3} \eta^2 \le \frac{1}{4}$ gives $(10 R z_2)^{T+1} \le X^{1/3}$ eventually; since $X_a \ge \frac{1}{2} X^{3/4}$ and $e^{T/50} = X^{o(1)}$, the total comparison error summed over all $J$ is $O(e^{-T/2} + X^{-1/3})$.
- Even-order Bonferroni of order $R$ therefore yields, uniformly in $a \bmod M_1$ and in the location of $I$,
  \[
  \Pr_{I_a}(V'_a = 0) \le e^{-\lambda'(a)} + \left(\frac{e \lambda'(a)}{R + 1}\right)^{R + 1} + O(e^{-T/2} + X^{-1/3}) \ll e^{-\lambda_0}.
  \]
Multiplying by $X_a$ and summing over $a \in \{0, \dots, M_1 - 1\}$ completes the proof. For a given progression $n \equiv a_0 \pmod M$ with $M \le X^{1/4}$ supported on primes $\le H$, replace $M_1$ by $\operatorname{lcm}(M, M_1) \le X^{1/2}$ (so $X_a \ge \frac{1}{2} X^{1/2}$, still exceeding $X^{1/3}$ with room to spare) and sum only over $a \equiv a_0 \pmod M$. $\square$

---

## 2. Theorem 2: Uniform Single-Scale Ceiling, Multi-Scale Necessity, and Uniform vs. Almost-All Gaps

This section supplies sharp obstructions to the most attractive global routes for proving Erdős–Selfridge #647 via uniform short-interval divisor bounds.

**Theorem 2 (Single-Scale & Uniform Gap Obstructions).**
1. *(Uniform Single-Scale Covering Ceiling)* Write $\delta(x, H) := x^{-1} \#\{1 \le m \le x : \tau(m) > H + 2\}$. While total covering multiplicity across all scales satisfies
   \[
   \sum_{H=1}^{\infty} \delta(x, H) = \frac{1}{x} \sum_{m=1}^{x} (\tau(m) - 3)_+ = \log x + (2\gamma - 4) + \frac{1}{\log x} + O\!\left(\frac{1}{(\log x)^2}\right),
   \]
   there exists an absolute constant $C > 0$ such that uniformly for **every** $x \ge 3$ and **every** real $H \ge 1$,
   \[
   H \cdot \delta(x, H) \le C \frac{\log x}{\sqrt{\log \log x}}.
   \]
   Consequently, any collection of $K$ dyadic scales $[U_j, 2U_j)$ contributes at most $O(K \log x / \sqrt{\log\log x})$ to the total covering multiplicity $\log x$; capturing a positive fraction of covering multiplicity requires mixing across $\Omega(\sqrt{\log\log x})$ dyadic scales around $H \asymp (\log x)^{2\log 2}$.
2. *(Uniform vs. Almost-All Gaps Between Large Divisor Values)* For $x_0 \ge 1$, let $G_{\max}(x_0, x, V) := \max\{b - a : x_0 \le a < b \le x,\; \forall m \in (a, b),\; \tau(m) \le V\}$, and let $d^*(V) := \min\{d \ge 1 : 2\tau(d) > V\}$.
   - **Unconditional uniform upper bound above $d^*(V)^2$:** For every $V \ge 2$ and every $x > d^*(V)^2$, restricting **both** endpoints to $[d^*(V)^2, x]$,
     \[
     G_{\max}\bigl(d^*(V)^2, x, V\bigr) \le d^*(V) = \exp\!\left((1 + o(1))\log_2 V \cdot \log\log V\right).
     \]
     *(Restriction to $x_0 \ge d^*(V)^2$ is essential: for $x_0 = 1$ and $V = 8$, $d^*(8) = 12$ while the first $m$ with $\tau(m) > 8$ is $36$, giving a gap $(1, 36)$ of length $35 > 12$ for every $x > 144$.)*
   - **Universal failure of single-scale modular covering (with endpoint-controlled Dickson sharpness):** Because $2\tau(d) \le d + 2$ for every positive integer $d$, we have **$d^*(H + 2) \ge H + 1 > H$ for every $H \ge 1$** (and superpolynomially larger as $H \to \infty$). Under Dickson's conjecture, for every fixed $V \ge 2$ and all sufficiently large $x$, exact equality $G_{\max}(d^*(V)^2, x, V) = d^*(V)$ holds — and is attained by a genuine consecutive-element gap $(a, b) \subseteq [d^*(V)^2, x]$ with $\tau(a) > V$ and $\tau(b) > V$ — using $Q' := \operatorname{lcm}(1, \dots, d^*(V))$ with $b = Q' t$ and $a = Q' t - d^*(V)$. Thus no single-scale uniform gap theorem can solve #647 at any fixed $H$.
   - **Unconditional failure above $\alpha_{\mathrm{typ}} = 2.9882\dots$:** For any $H(x) \ge (\log x)^{\alpha_{\mathrm{typ}} + \varepsilon}$, $\delta(x, H(x)) = o(1/H(x))$ by the upper-tail moment bound in `research/density/typical-excess.tex`, so almost every interval of length $H(x)$ contains no $m$ with $\tau(m) > H(x) + 2$.
3. *(Unconditional Maier-Type Refutation of Uniform Short-Interval Dirichlet Asymptotics)* Take $y := \lfloor \frac{1}{5} \log X \rfloor$ and
   \[
   \widetilde{Q}_y := \operatorname{lcm}(1, \dots, y) \cdot \prod_{p \le y} p = \prod_{p \le y} p^{\lfloor \log_p y \rfloor + 1} = X^{2/5 + o(1)}.
   \]
   Along the progression $n = \widetilde{Q}_y t \in [X, 2X]$ ($T = X/\widetilde{Q}_y + O(1)$ terms), for $H = y = \lfloor \frac{1}{5}\log X \rfloor$,
   \[
   \frac{1}{T} \sum_{t} \left(\frac{1}{H} \sum_{k=1}^H \tau(\widetilde{Q}_y t - k)\right) = \big(e^{-\gamma} + o(1)\big)\log X \approx 0.5615 \log X,
   \]
   and for $H = \lfloor (\log X)^\delta \rfloor$ (any fixed $0 < \delta < 1$), the same average equals $(\delta e^{-\gamma} + o(1))\log X$. Thus uniform short-interval Dirichlet divisor asymptotics $\frac{1}{H}\sum_{k=1}^H \tau(n-k) \sim \log n$ fail unconditionally for every $H \le \frac{1}{5} \log n$, blocking any direct proof of #647 from short-interval first-moment asymptotics. *(Note: using the bare modulus $Q_y = \operatorname{lcm}(1, \dots, y)$ fails to force $p \mid (Q_y/k)$ at saturated prime powers such as $k = p \in (y/2, y]$, so $u_k(t) = (Q_y/k)t - 1$ is not automatically $y$-rough; multiplying by $\prod_{p \le y} p$ eliminates saturated powers identically while keeping $\widetilde{Q}_y \le X^{0.41} \ll X^{1/2}$ so hyperbola rounding survives cleanly.)*

*Proof of Theorem 2.*
- **Part 1:** The identity $(\tau(m) - 3)_+ = \tau(m) - 3 + 2\cdot\mathbf{1}_{m=1} + \mathbf{1}_{m\text{ prime}}$ combined with Dirichlet's hyperbola method and PNT gives the exact multiplicity expansion. For the uniform ceiling, factor each $m \le x$ uniquely as $m = m_1 m_2$ with $m_1$ squarefree, $m_2$ squarefull, $\gcd(m_1, m_2) = 1$, so $\tau(m) = 2^{\omega(m_1)}\tau(m_2)$. For fixed $m_2 \le x$, let $k_0 := \max(1, \lfloor \log_2((H+2)/\tau(m_2)) \rfloor + 1)$, so $2^{k_0} > (H+2)/\tau(m_2)$ (and $k_0 = 1$ gives $2^{k_0} = 2$). Using the uniform Hardy–Ramanujan upper bound $\#\{m_1 \le x/m_2 : \omega(m_1) = j\} \le A \frac{x/m_2}{\log(x/m_2)} \frac{\lambda^{j-1}}{(j-1)!}$ (where $\lambda = \log\log x + B$, valid uniformly for $m_2 \le x^{1/2}$; the tail $m_2 > x^{1/2}$ contributes $\ll x^{3/4} = o(x)$ since there are $O(\sqrt{x})$ squarefull numbers $\le x$, and $H \le D(x) = x^{o(1)}$ allows $H \cdot x^{-1/4} = o(1)$):
  \[
  H \cdot \#\{m_1 \le x/m_2 : \tau(m_1 m_2) > H+2\}
  \le \frac{2 A x \tau(m_2)}{m_2 \log(x/m_2)} \sum_{j \ge k_0} 2^{k_0 - j} \frac{(2\lambda)^{j-1}}{(j-1)!}.
  \]
  By Stirling's formula, $\max_{j \ge 1} \frac{(2\lambda)^{j-1}}{(j-1)!} \ll \frac{e^{2\lambda}}{\sqrt{\lambda}} \ll \frac{(\log x)^2}{\sqrt{\log\log x}}$. Since $\sum_{j \ge k_0} 2^{k_0 - j} = 2$, $\log(x/m_2) \ge \frac{1}{2}\log x$ for $m_2 \le x^{1/2}$, and $\sum_{m_2\text{ squarefull}} \tau(m_2)/m_2 = \prod_p(1 + \sum_{e\ge 2}(e+1)p^{-e}) < \infty$, summing over $m_2$ gives $H \cdot \delta(x, H) \ll \log x / \sqrt{\log\log x}$ uniformly in $H \ge 1$.
- **Part 2:** Suppose $d^*(V)^2 \le a < b \le x$ and $b - a \ge d^*(V) + 1$. Then $(a, b) \cap \mathbb{Z} = \{a+1, \dots, b-1\}$ contains $b - a - 1 \ge d^*(V)$ consecutive integers, all strictly exceeding $a \ge d^*(V)^2$. Hence $(a, b)$ contains a multiple $m = q d^*(V)$ with $q > d^*(V)$. Pairing the $\tau(d^*(V))$ divisors $\{d : d \mid d^*(V)\}$ (all $\le d^*(V)$) with the disjoint $\tau(d^*(V))$ divisors $\{m/d : d \mid d^*(V)\}$ (all $\ge q > d^*(V)$) gives $\tau(m) \ge 2\tau(d^*(V)) > V$, proving $G_{\max}(d^*(V)^2, x, V) \le d^*(V)$. The asymptotic $d^*(V) = \exp((1+o(1))\log_2 V \cdot \log\log V)$ follows from the primorial upper bound ($r = \lfloor \log_2(V/2) \rfloor + 1$) and Wigert's theorem $\log \tau(d) \le (\log 2 + o(1))\log d / \log\log d$ for the lower bound. Conversely, $2\tau(k) \le k+2$ for all $k \ge 1$ forces $d^*(H+2) > H$. For conditional equality under Dickson's conjecture, put $Q' := \operatorname{lcm}(1, \dots, d^*(V))$ and consider $a = Q' t - d^*(V)$, $b = Q' t$ for large $t$ (so $a > d^*(V)^2$). Because $d^*(V) \mid Q'$, **both** endpoints $a$ and $b$ are multiples of $d^*(V)$ exceeding $d^*(V)^2$, so $\tau(a) > V$ and $\tau(b) > V$ hold automatically. For each interior integer $m = b - k \in (a, b)$ ($1 \le k \le d^*(V) - 1$), $m = k \cdot L_k(t)$ with $L_k(t) := (Q'/k)t - 1$. At $t = 0$, $\prod_{k=1}^{d^*(V)-1} L_k(0) = (-1)^{d^*(V)-1} = \pm 1$ is coprime to every prime $p$, so the $d^*(V) - 1$ distinct linear forms $\{L_k(t)\}$ are admissible. By Dickson's conjecture, infinitely many $t$ make every $L_k(t)$ a prime $> d^*(V)$, yielding $\tau(b - k) = 2\tau(k) \le V$ for all $1 \le k \le d^*(V) - 1$ by minimality of $d^*(V)$, and hence a genuine consecutive-element gap $(a, b) \subseteq [d^*(V)^2, x]$ of length $d^*(V)$ for all sufficiently large $x$.
- **Part 3:** By PNT, $\log \widetilde{Q}_y = \psi(y) + \theta(y) = (2 + o(1)) y = (\frac{2}{5} + o(1)) L$, so $\widetilde{Q}_y \le X^{0.41}$ and $T = X/\widetilde{Q}_y + O(1) \ge \frac{1}{2} X^{0.59}$ for large $X$. For every $1 \le k \le H \le y$ and every prime $p \le y$, $v_p(k) \le \lfloor \log_p y \rfloor < \lfloor \log_p y \rfloor + 1 = v_p(\widetilde{Q}_y)$, so $p \mid (\widetilde{Q}_y / k)$ identically. Writing $\widetilde{Q}_y t - k = k u_k(t)$ with $u_k(t) = (\widetilde{Q}_y/k) t - 1$, we therefore have $u_k(t) \equiv -1 \pmod{P(y)}$ (hence $\gcd(u_k(t), P(y)) = 1$ and $\tau(\widetilde{Q}_y t - k) = \tau(k)\tau(u_k(t))$) **identically** for all $t$ and all $1 \le k \le y$. Put $U_1 := (X - k)/k$, $U_2 := (2X - k)/k$; every $u_k(t)$ lies in $[U_1, U_2]$, so by the Dirichlet hyperbola identity,
  \[
  2 \sum_{\substack{d \le \sqrt{U_1} \\ (d, P(y))=1}} \mathbf{1}_{d \mid u_k(t)} - \mathbf{1}_{u_k(t)=\square}
  \;\le\; \tau\bigl(u_k(t)\bigr) \;\le\;
  2 \sum_{\substack{d \le \sqrt{U_2} \\ (d, P(y))=1}} \mathbf{1}_{d \mid u_k(t)}.
  \]
  Since $\operatorname{rad}(\widetilde{Q}_y/k) = P(y)$, every $d$ with $\gcd(d, P(y)) = 1$ selects a unique residue class $t \equiv (\widetilde{Q}_y/k)^{-1} \pmod d$, contributing $T/d + O(1)$ terms in $[T_1, T_2]$. Summing over $t \in [T_1, T_2]$ and dividing by $T$, the total rounding and square-subtraction error is at most $O(\sqrt{U_2} / T) = O(\widetilde{Q}_y / \sqrt{kX}) = O(X^{-0.09}) = o(1)$ uniformly in $1 \le k \le y$. To evaluate $2 \sum_{d \le \sqrt{U_i},\, (d, P(y))=1} 1/d$ ($i \in \{1, 2\}$), split at $w_0 := y^{\log L}$ ($\log w_0 \asymp (\log L)^2$):
  1. The range $1 \le d \le w_0$ contributes at most $2 \prod_{y < p \le w_0}(1 - 1/p)^{-1} \ll \log w_0 / \log y = \log L = o(L/\log y)$.
  2. For $w \in [w_0, \sqrt{U_2}]$, the Fundamental Lemma (Iwaniec–Kowalski Lemma 6.8, $\kappa = 1$, $D_0 = w^{1/2}$, $s = \frac{\log w}{2\log y} \ge \frac{1}{2}\log L$) gives $\Phi(w, y) = (1 + O(L^{-1/2})) w \prod_{p \le y}(1 - 1/p)$ uniformly. Partial summation over $(w_0, \sqrt{U_i}]$ yields
     \[
     2 \sum_{\substack{w_0 < d \le \sqrt{U_i} \\ (d, P(y))=1}} \frac{1}{d}
     = 2 \bigl(1 + O(L^{-1/2})\bigr) \prod_{p \le y}\!\left(1 - \frac{1}{p}\right) \log\!\left(\frac{\sqrt{U_i}}{w_0}\right) + O(1)
     = \bigl(1 + o(1)\bigr) \frac{e^{-\gamma} L}{\log y}
     \]
     uniformly in $1 \le k \le y$ (since $\log\sqrt{U_i} = \frac{1}{2} L + O(\log L)$ and $\prod_{p \le y}(1 - 1/p) = (1 + O(1/\log y)) e^{-\gamma}/\log y$).
  Hence $\frac{1}{T}\sum_t \tau(u_k(t)) = (1+o(1)) e^{-\gamma} L / \log y$ uniformly in $1 \le k \le y$. Averaging $\tau(k)$ over $1 \le k \le H$ multiplies by $\frac{1}{H}\sum_{k=1}^H \tau(k) = \log H + O(1)$, giving $(e^{-\gamma}\frac{\log H}{\log y} + o(1))\log X$ (i.e., $(e^{-\gamma}+o(1))\log X$ at $H = y = \lfloor \frac{1}{5}\log X \rfloor$, and $(\delta e^{-\gamma}+o(1))\log X$ at $H = \lfloor (\log X)^\delta \rfloor$). $\square$

---

## 3. Direct Test on the 14-Prime Counterexample and Shifts 21 & 120

### 3.1 Exact two-scale failure decomposition of `n = 77733076741658784646200`
Using [`research/construction/results/prime_tuple_1.json`](../construction/results/prime_tuple_1.json), we independently verified:
- $n_1 = 77{,}733{,}076{,}741{,}658{,}784{,}646{,}200$ ($\log n_1 = 52.7076$, $(\log n_1)^{2\log 2} = 243.79$) passes all 13 compulsory prime forms $K = \{1,2,3,4,5,6,8,9,10,12,18,20,24\}$ **and** the correctly selected 14th prime at $k = 56$: $n_1 - 56 = 2^{10} \cdot 7 \cdot 10844458250789450983$, giving $\tau(n_1 - 56) = 11 \cdot 2 \cdot 2 = 44 \le 58$.
- Exactly **35 shifts** violate $\tau(n_1 - k) \le k + 2$, starting at $k = 11$ ($\tau = 16$) and ending at $k = 660$ ($\tau = 768$), with maximum excess $E(n_1) = 328$ attained at $k = 120$ ($\tau = 448$).
- **Empirical signature of Theorem 1's two-scale mixing:** Decomposing $\tau(n_1 - k) = \tau_{\le 41} \cdot \tau_{(41, 65521]} \cdot \tau_{> 65521}$ on the largest violations shows that **no single prime scale alone breaks the budget**; violations occur precisely via multiplicative mixing across scales:
  - $k = 120$ (budget 122): $28 \times 2 \times 8 = 448$ (excess 328);
  - $k = 252$ (budget 254): $72 \times 2 \times 4 = 576$ (excess 324);
  - $k = 105$ (budget 107): $8 \times 16 \times 2 = 256$ (excess 151);
  - $k = 58$ (budget 60): $4 \times 24 \times 2 = 192$ (excess 134);
  - $k = 145$ (budget 147): $4 \times 32 \times 2 = 256$ (excess 111);
  - $k = 660$ (budget 662): $24 \times 16 \times 2 = 768$ (excess 108).

### 3.2 Exact answer on shifts 21 and 120 for 14-prime candidates: profinite counterexamples on all three branches
**Claim (No local obstruction forces failure at 21 or 120 on any 14-prime branch).** For each of the three 14-prime branches ($k_{14} \in \{16, 56, 120\}$), define a profinite element $c = (c_p)_p \in \widehat{\mathbb{Z}}$ by taking $c_p = 0$ for all $p \ge 3$ and:
- **Branch 16 ($16 \mid n$):** $c_2 = 0$;
- **Branch 56 ($n \equiv 56 \pmod{128}$):** $c_2 = -72$ (note $-72 \equiv 56 \pmod{128}$, $-72 \equiv 184 \pmod{256}$);
- **Branch 120 ($n \equiv 120 \pmod{128}$):** $c_2 = -8$ (note $-8 \equiv 120 \pmod{128}$, $-8 \equiv 248 \pmod{256}$).

For every $k \ge 1$, put $D(k) := \prod_p p^{v_p(k - c_p)} = 2^{v_2(k - c_2)} (k / 2^{v_2(k)})$. Then on **all three** profinite points:
1. $2\tau(D(k)) \le k + 2$ holds for **every** integer $k \ge 1$.
2. The exact set of shifts satisfying $4\tau(D(k)) > k + 2$ is **precisely** the 14-element set $K \cup \{k_{14}\}$.
3. Modulo $M_0 = 2^8 \cdot 3^3 \cdot 5^2 \cdot 7^2 \cdot 11 \cdot 13 = 1{,}210{,}809{,}600$, the corresponding residue classes ($n \equiv 0$, $113{,}513{,}400$, and $416{,}215{,}800 \pmod{M_0}$) make the normalized linear forms $\{(n - k)/D(k) : k \in K \cup \{k_{14}, 21, 120\}\}$ **admissible** (protected units at $p \le 13$, at most 15 distinct residues at $p \ge 17$), and under Dickson's conjecture / Schinzel H infinitely many actual integers on each branch pass every shift $1 \le k \le K_0$ for any fixed $K_0$, including 21 and 120.

*Proof.* For $c_2 = 0$, $D(k) = k$ and $2\tau(k) \le k+2$ is immediate, while $4\tau(k) > k+2 \iff k \in K \cup \{16\}$. For $c_2 \in \{-8, -72\}$ and $k \ge 2^{16}$, write $k = 2^a m$ ($m$ odd) and $2^j \le k < 2^{j+1}$ ($j \ge 16$). Because $\max_{e \ge 0} (e+1)^3/p^e$ equals $3, 8/5, 8/7$ at $p = 3, 5, 7$ (product $192/35 < 8$) and $1$ for $p \ge 11$, every odd $m \ge 1$ satisfies $\tau(m) \le 2 m^{1/3} \le 2 k^{1/3}$. Since $k - c_2 \le k + 72 < 2k$, $v_2(k - c_2) \le j + 2$, giving $4\tau(D(k)) \le 8(j + 3) k^{1/3} \le k$ for all $j \ge 16$ (at $j = 16$, $8 \cdot 19 = 152 < 2^{32/3} \approx 1625.5$, and $(j+4)/(j+3) < 2^{2/3}$). The finite range $1 \le k \le 200{,}000$ is checked exhaustively in [`verify_obstruction.py`](verify_obstruction.py), confirming zero violations of $2\tau(D(k)) \le k + 2$ and exact equality $\{k : 4\tau(D(k)) > k+2\} = K \cup \{k_{14}\}$ on all three branches. *(This also aligns completely with the Schinzel H rebuttal for the cubic family $n = 21(q^3 + 1)$ in `research/frontier/README.md`.)* $\square$

### 3.3 Why all five known 13-prime tuples failed at 21 and 120, plus a 15th-prime sub-branch on Branch 56
Although no local obstruction kills shifts 21 and 120 globally on Branch 56 ($n \equiv 56 \pmod{128}$), shift 120 is unexpectedly tight there:
- Since $56 - 120 = -64 \equiv 64 \pmod{128}$ and $9 \mid n$, we have $2^6 \parallel (n - 120)$ and $3 \parallel (n - 120)$ **automatically** on Branch 56.
- **Sub-branch $n \equiv 56 \pmod{128}$ and $n \equiv 20 \pmod{25}$ forces a 15th prime cofactor at $k = 120$:** Here $5^f \parallel (n - 120)$ with $f \ge 2$, so $D_{120} = 2^6 \cdot 3 \cdot 5^f$ has $\tau(D_{120}) = 14(f + 1) \ge 42$. Since $3\tau(D_{120}) \ge 126 > 122$, $u_{120} = (n - 120)/D_{120}$ must satisfy $\tau(u_{120}) \le 2$ (a **15th prime** for $n > 200{,}000$, and $f \ge 4$ is excluded unconditionally because $2 \cdot 70 = 140 > 122$).
- **Sub-branch $25 \mid n$ (where `77733076741658784646200` lies):** Here $D_{120} = 64 \cdot 3 \cdot 5 = 960$ has $\tau(D_{120}) = 28$, forcing $\tau(u_{120}) \le \lfloor 122/28 \rfloor = 4$. Moreover, $8 u_{120} = n/120 - 1 \equiv -1 \pmod 7$ (since $7 \mid n/120$), so $u_{120} \equiv -1 \pmod 7$ is a quadratic nonresidue — ruling out $1$ and all squares! Thus $u_{120}$ must be a prime, semiprime $pq$, or prime cube $p^3$, just like $R$ at $k = 21$. Uncontrolled 23-digit integers fail two independent $\Omega \le 2$ tests with overwhelming probability, explaining the empirical coincidence on the five known tuples without any modular impossibility.

---

## 4. Reconciled Cross-Examination of Revised Constructive Neon (`research/dialectic/construction.md`)

### 4.1 What We Confirm Rigorously (Strictly Inside the Revised Independent-Prime + Free-Lift Model $\mathcal{P}_\alpha \times (G_p)$)
We audited every line of the revised 266-line [`research/dialectic/construction.md`](construction.md) (including its new Wiener–Ikehara Step 1a, the $2K$ split in Step 3, and the conditional full-window tail calculation in Step 4). As a theorem strictly about the abstract product space $\mathcal{P}_\alpha \times (G_p)$ on $M \mid n$, **the full-window lower bound $\Pr_{\mathrm{mod}}(N_{\mathrm{full}} = 0) \ge X^{-\alpha c_0 - o(1)}$ is mathematically valid**:
1. **Step 1a (Wiener–Ikehara proof of $\Sigma_0(T) \sim T\log T$) & Step 1b ($O(T\log\log y)$ boundary layer):** Valid. The discretization $D(s) - F(s)$ is holomorphic on $\operatorname{Re}(s) > 0$; $F(s) = \zeta(s)^{2^s} G(s)$ with $G$ holomorphic on $\operatorname{Re}(s) > 3/4$ and $G(1) = 1$; $D(1+w) = w^{-2} + O((1+|\log|w||)/|w|)$ integrates cleanly to a local-$L^1$ boundary difference for $H(s) - (s-1)^{-1}$; and Step 1b's revised $O(T\log\log y)$ boundary-layer bound fixes the earlier $O(T)$ slip.
2. **Step 3 (Harris coupling with split moved to $2K$) & $\mathcal{P}_{\mathrm{mid}}$ conditioning:** Valid. Moving the split from $K$ to $2K$ makes $p - K + 1 > p/2$ for all $p \in \mathcal{P}_{\mathrm{hi}}$, fixing the error sum $\sum_{p > 2K}(\tilde{q}_p - 1/p) \le 2K\sum_{p > 2K} p^{-2} = O(1/\log K) = o(1)$. Conditioning on $\mathcal{G}_{\mathrm{mid}}$ via $\mathcal{E}_1$ and $s = 50$ Markov works cleanly.
3. **Step 4 (Conditional full-window tail domination strictly inside $\mathcal{P}_\alpha \times (G_p)$):** Valid **inside the product model**. For $p > 2K$, monotonicity of $E_{\le K}$ in $\mathbf{1}_{r_p = r}$ and exact independence across primes yield $\Pr(r_p = r \mid E_{\le K}, (r_q)_{q \ne p}) \le 1/(p-K)$ pointwise; the tower property + induction on $p_1 < \dots < p_m$ dominate $\mathbb{E}[(2^{s_0})^{W_k^{\mathrm{hi}}} \mid E_{\le K}, (r_q)_{q \in \mathcal{P}_{\mathrm{mid}}}]$; and because $(G_p)_{p \le y}$ is independent of $E_{\le K}$ by definition of the model, $\mathbb{E}[R \mid \mathcal{E}_1] \ll L^{-0.0928} = o(1)$ yields $\Pr(\mathcal{G}^* \mid \mathcal{E}_1) = 1 - o(1)$ and closes the *in-model* prefix–tail gap. *(One harmless arithmetic slip on line 179: $\sum_{j \ge 0} (j+1)^3 2^{-j-1} = 26$, not $13$; the actual $s_0$-moment at $p = 2$ is $\sum_{j \ge 0}(j+1)^{2.108046} 2^{-j-1} = 6.9166 < 13$, so the bound $\mathbb{E}[(G_p+1)^{s_0}] \le 13$ remains true and $26^{\log k / \log K} = k^{o(1)}$ is unaffected.)*
4. **Asymptotic leading constants:** Correct as $X \to \infty$: $c_0 = \int_0^{2\log 2} \rho(v)\,dv = 1.31977749\ldots$, $\alpha = e^{-\gamma} = 0.56145948\ldots$, and $\kappa = e^{-\gamma} c_0 = 0.74100159\ldots$. Moreover, the actual arithmetic mean $\mathbb{E}_{\mathrm{arith}}[N_K \mid M \mid n]$ genuinely approaches $(\kappa + o(1))\log X$ as $X \to \infty$.

### 4.2 Five Concrete Counterarguments Against Extrapolating Theorem 1 to Actual Witnesses

#### Counterargument 1 (Rigorous Partial-Sum Refutation of §3.2's Claimed $10^{15{,}000}\text{–}10^{30{,}000}$ Surrogate Crossover — and Exact Scope Label)
`construction.md` §3.2 (line 222) claims that in the calibrated heuristic model, the independent-shift surrogate $\log(X/M) - \sum_{k=1}^K -\log(1 - q_k^{(y)})$ crosses zero around $X \approx 10^{15{,}000}\text{–}10^{30{,}000}$.

To avoid any numerical approximation (no Poisson surrogate, no rounded $\log_2$ bins, no valuation caps, no midpoint tail grid), we prove a **100% rigorous lower bound on the exact partial sum** over $1 \le k \le K_{\mathrm{eval}} < K$ for the exact Bernoulli-sum marginal $W_k = \sum_{p \in \mathcal{P}_\alpha} \mathrm{Bern}(1/p)$ (and verify exact Poisson($\mu_{\mathrm{lo}}$) marginals side-by-side):
1. By Rosser–Schoenfeld (1962, Theorem 5, eq. (3.20), valid for all $x > 1$), $\mu := \sum_{y < p \le X^\alpha} 1/p$ satisfies $\mu_{\mathrm{lo}} < \mu < \mu_{\mathrm{hi}}$ with $\mu_{\mathrm{lo/hi}} = \log\log(X^\alpha) + M_{\mathrm{MM}} \mp (\alpha L)^{-2} - \sum_{p \le y} 1/p$ (exact finite sum over $p \le y$, $M_{\mathrm{MM}} = 0.2614972128\dots$).
2. Writing $a_p = (p-1)^{-1}$, $S_1 = \sum_{p \in \mathcal{P}_\alpha} a_p \ge \mu_{\mathrm{lo}}$, $S_2 = \sum_{p \in \mathcal{P}_\alpha} a_p^2 \le S_{2,\mathrm{hi}} := \sum_{y < p \le 20000}(p-1)^{-2} + \frac{1}{19999}$, and $D_{\mathrm{hi}} := \sum_{y < p \le 20000} \frac{1}{p(p-1)} + \frac{1}{20000}$, the elementary-symmetric repeat bound gives, for every integer $w \ge 0$,
   \[
   \Pr(W_k = w) \ge \exp\!\left(-\mu_{\mathrm{hi}} - \tfrac{1}{2} D_{\mathrm{hi}}\right) \frac{\mu_{\mathrm{lo}}^w}{w!}\left(1 - \frac{w(w-1) S_{2,\mathrm{hi}}}{2 \mu_{\mathrm{lo}}^2}\right)_+ =: p_w^{\mathrm{LB}}
   \]
   (monotone in $S_1 \ge \mu_{\mathrm{lo}}$ whenever the bracket is nonnegative). Summing $p_w^{\mathrm{LB}}$ over $\ell_k \le w < 100$ (with $\ell_k = \lfloor \log_2((k+2)/\tau_y(k)) \rfloor + 1$) gives a rigorous lower bound $q_k^{\mathrm{LB}} \le q_k^{\mathrm{exact}} := \Pr(2^{W_k} \tau_y(k) > k + 2)$.
3. Computing **exact** $\tau_y(k)$ for every $1 \le k \le K_{\mathrm{eval}}$ by segmented sieve and dropping all positive terms $k > K_{\mathrm{eval}}$ yields completely rigorous inequalities (`verify_obstruction.py`):

| $X$ | $L = \log X$ | $y$ | $K_{\mathrm{eval}}$ (exact sieve) | $\mathbb{E}_{\mathrm{mod}}[N_K]/L \ge$ | $\sum_{k \le K_{\mathrm{eval}}} -\log(1 - q_k^{\mathrm{LB}})/L$ | $\log M_{\mathrm{lcm}}/L$ | $\mathrm{NET}_{\mathrm{lcm}} \le$ | $\mathrm{NET}_{\mathrm{prim}} \le$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^{1{,}000}$ | $2{,}302.6$ | 38 | $3 \times 10^7$ | $0.9755$ | $1.1192$ | $0.1317$ | **$-0.2509$** | **$-0.1321$** |
| $10^{5{,}000}$ | $11{,}512.9$ | 131 | $3 \times 10^7$ | $0.9455$ | $1.0436$ | $0.0860$ | **$-0.1296$** | **$-0.0538$** |
| $10^{15{,}000}$ | $34{,}538.8$ | 316 | $1 \times 10^8$ | **$0.9242$** | **$0.9985$** | $0.0646$ | **$-0.0631$** | **$-0.0071$** |
| $10^{30{,}000}$ | $69{,}077.6$ | 556 | $4 \times 10^8$ | **$0.9300$** | **$0.9924$** | $0.0540$ | **$-0.0465$** | $+0.0001$ |

*(Exact Poisson($\mu_{\mathrm{lo}}$) marginals give slightly tighter upper bounds: e.g., at $10^{15{,}000}$, $\mathrm{NET}_{\mathrm{lcm}} \le -0.0645$; at $10^{30{,}000}$, $\mathrm{NET}_{\mathrm{lcm}} \le -0.0473$ and $\mathrm{NET}_{\mathrm{prim}} \le -0.0006 < 0$.)*

**Exact scope of this result:**
1. **Rigorously proved for the exact correlated prime-residue model:** By linearity of expectation alone (independent of correlations), $\mathbb{E}_{\mathrm{mod}}[N_K] / L \ge 0.9242$ at $10^{15{,}000}$ and $\ge 0.9300$ at $10^{30{,}000}$ — still $> 25\%$ above the asymptotic limit $\kappa = 0.7410$ from the partial sum alone.
2. **Rigorously proved for §3.2's independent-shift surrogate:** For the exact formula $\log(X/M) - \sum_{k=1}^K -\log(1 - q_k^{(y)})$ cited in `construction.md` §3.2, the growing-LCM net log-count is rigorously $\le -0.0631 L$ at $10^{15{,}000}$ ($< 10^{-946}$ expected surrogate survivors) and $\le -0.0465 L$ at $10^{30{,}000}$ ($< 10^{-1395}$ expected surrogate survivors), refuting the claimed $10^{15{,}000}\text{–}10^{30{,}000}$ crossover of that surrogate without any tail approximation.
3. **Explicit distinction from the correlated prime-residue probability $\Pr_{\mathrm{mod}}(N_{\mathrm{full}} = 0)$:** Because primes in $\mathcal{P}_{\mathrm{mid}} = (y, 2K]$ induce positive correlations between shifts, $\sum_{k=1}^K -\log(1 - q_k)$ is **not** a rigorous lower bound on $-\log \Pr_{\mathrm{mod}}(N_{\mathrm{full}} = 0)$ in the correlated prime-residue model. We therefore make **no definite finite-$X$ crossover claim** for the correlated model itself. Analytically (as a heuristic scale diagnostic only), two positive $O(\log\log L / \log L)$ sub-leading terms explain why $\mathbb{E}_{\mathrm{mod}}[N_K]/L$ stays near $0.93\text{–}0.99$ at $10^{30{,}000}$: $y = L/(\log L)^2$ shifts $\beta_{\mathrm{eff}} = \log(2^W)/\log y$ upward by $+(2\log 2)\frac{\log\log L}{\log L}$, and inside $f_y(T)$ typical hits occur near $k \approx T(\log T)^{2\log 2}$, adding $\approx +0.851\frac{\log\log y}{\log y}$ to $f_y(T)/(T\log y)$ (verified directly: at $y = 500, T = 5515$, exact $f_y(T)/(T\log y) = 1.7302$ vs. $c_0 = 1.3198$, so $e^{-\gamma} \cdot 1.7302 = 0.9714$). Typical hits $k \approx y^{1.3863}(\log L)^{2.7726}$ do not drop below $y^2$ until $X \sim 10^{10^8}$.

#### Counterargument 2 (Modulus-Cost Audit of Revised §4.2 at $10^{23}$ and Candidate `31622476433310344181600`)
Revised `construction.md` §4.2 replaces the earlier 15-sample benchmark with a 300-sample benchmark in $[10^{23}, 2\cdot 10^{23}]$ (baseline uniform mean $N = 51.44$), and highlights the checked candidate `n = 31622476433310344181600` (`cert_31622.json`, $N = 22, E = 64$). Exact arithmetic shows that the modulus density cost still overwhelms the violation reduction by $27\text{–}41$ nats across every family tested:

| Family in revised §4.2 / optimizer | Modulus $M$ | $\log M$ | $\log M / \log(10^{23})$ | Multiples in $[10^{23}, 2\cdot 10^{23}]$ | Mean $N$ saved vs. $51.44$ | Net $(\Delta N - \log M)$ |
|---|---:|---:|---:|---:|---:|---:|
| $\operatorname{lcm}(1..31) \mid n$ | $7.220 \times 10^{13}$ | $31.91$ | **$0.6025$** | $1{,}385{,}007{,}473$ | $4.82$ | **$-27.09$ nats** |
| $\operatorname{lcm}(1..43) \mid n$ | $9.420 \times 10^{18}$ | $43.69$ | **$0.8250$** | $10{,}616$ | $9.08$ | **$-34.61$ nats** |
| $\operatorname{lcm}(1..49) \mid n$ | $3.099 \times 10^{21}$ | $49.49$ | **$0.9344$** | $32$ | $8.42$ | **$-41.07$ nats** |
| `safe_primorial(37)` (`cert_31622`) | $3.740 \times 10^{16}$ | $38.16$ | **$0.7206$** | $2{,}673{,}759$ | — | — |

Independently verifying [`cert_31622.json`](cert_31622.json) (`n = 31622476433310344181600 = 845509 \cdot \text{safe\_primorial}(37)`) confirms:
- It achieves $N(n) = 22$ and $E(n) = 64$ (at $k = 160$) and passes both shift $21$ ($\tau = 16 \le 23$) and shift $120$ ($\tau = 64 \le 122$).
- However, it **fails shift $k = 2$** outright: $n - 2 = 2 \cdot 109 \cdot 2361379 \cdot 61429034198009$ has $\tau(n - 2) = 16 > 4$ (and fails $k = 3, 4, 5, 8, 9, 10, 12, 16, 20$ as well, passing only **4 of 14** compulsory prime forms $K_{14} = \{1,2,3,4,5,6,8,9,10,12,16,18,20,24\}$).
- Conversely, the constructive side's own direct hunts enforcing $K_{14}$ alongside $\{21, 120\}$ (`run_experiments.txt` Part 1 and `lcm_search_v2.txt` scanning $4 \times 10^9$ candidates) returned **`hits13 = 0`, `hits14 = 0`** (and `hybrid_opt.txt` over $6 \times 10^8$ candidates reached at most `k14 = 9`, with $N = 35, E = 383$ and failing shift $120$). At $10^{23}$, LCM progressions sit in the $M \approx X^{0.60\text{–}0.93}$ regime (far from $M = X^{o(1)}$), and optimizing global $N, E$ trades off directly against passing the 14 compulsory small-shift primes.

#### Counterargument 3 (Modeled vs. Arithmetic Meaning of Step 4, and Unconditional $X^{1 - o(1)}$ Arithmetic Tail-Failure Dominance)
Revised `construction.md` Step 4 genuinely closes the prefix–tail gap **strictly inside the abstract product model $\mathcal{P}_\alpha \times (G_p)$**, where exact residue independence for $p > 2K$ yields $\Pr(r_p = r \mid E_{\le K}, (r_q)_{q \ne p}) \le 1/(p-K)$ and the smooth lifts $(G_p)_{p \le y}$ are independent of $E_{\le K}$ by construction.

**This does not carry over to actual arithmetic.** On actual integers $n \in [X/2, X]$ satisfying $M \mid n$, we prove an **unconditional lower bound** showing that actual tail violations at the single shift $k = K + 1$ vastly outnumber the model's predicted good-prefix count $X^{0.259}$:

**Proposition (Arithmetic Tail-Failure Dominance on $M \mid n$).** *Let $y = \lfloor L / (\log L)^2 \rfloor$, $K = \lfloor L^{3.1} \rfloor$, and $M = \prod_{p \le y} p^{\lfloor \log_p K \rfloor + 1}$. Let $d_y^*(K)$ be the product of the first $r := \lceil \log_2(K + 3) \rceil$ primes strictly exceeding $y$. Then:*
1. $\gcd(d_y^*(K), M) = 1$, $\tau(d_y^*(K)) = 2^r \ge K + 3$, and $\log d_y^*(K) = (3.1 \log_2 e + o(1))(\log L)^2 = o(\log X)$.
2. *Every integer $n \in [X/2, X]$ with $M \mid n$ and $n \equiv K + 1 \pmod{d_y^*(K)}$ satisfies $\tau(n - (K + 1)) \ge 2 \cdot 2^r > (K + 1) + 2$ for large $X$. The number of such tail-violating $n$ in $\{n \le X : M \mid n\}$ is*
   \[
   \frac{X}{2 M \cdot d_y^*(K)} + O(1) = X \exp\!\Bigl(-O\bigl(L / (\log L)^2\bigr)\Bigr) = X^{1 - o(1)},
   \]
   *which exceeds the entire predicted good-prefix count $X^{0.259}$ by a factor of $X^{0.741 - o(1)}$.*

More generally, the same construction works for any $K$ with $\log K = o(L / \log L)$, while pushing $K$ to $\exp(c L / \log L)$ forces $\log M \gg y L / (\log L)^2 \gg L$ and destroys $M \ll X$. Reproducing Step 4 in actual arithmetic would require proving a conditional residue equidistribution bound $\Pr_{\mathrm{arith}}(p \mid n - k \mid E_{\le K}, (n \bmod q)_{q \ne p}) \le (1+o(1))/(p - K)$ across all primes $2K < p \le X^{0.5615}$ on an arithmetic set of density $X^{-0.741}$ — completely inaccessible to current analytic number theory. Thus Step 4 sharpens the **independent-prime model barrier** (ruling out naive independent-prime proofs of nonexistence), without establishing any arithmetic tail control on actual integers.

#### Counterargument 4 (Complete Model-to-Arithmetic Transfer Barrier & $2^\omega$ vs. Actual $\tau$ / Large Cofactors)
1. **Impossibility of transfer at probability $X^{-0.741}$:** The prime product of $\mathcal{P}_\alpha = (y, X^{e^{-\gamma}}]$ is $\exp(X^{0.5615 + o(1)})$, doubly exponential in $\log X$. Unconditional CRT/Bonferroni transfer (even after our two-scale Theorem 1) breaks down at probability $\exp(-c\sqrt{L / \log L}) = X^{-o(1)}$. Even restricting $N_K = 0$ to just the 14 fixed shifts $K_0 \cup \{16\}$ on $M \mid n$ already requires proving the Hardy–Littlewood prime 14-tuple conjecture (and Sophie Germain primes at $k = 1, 2$ alone). Furthermore, as Maier's phenomenon demonstrates for primes in intervals of length $(\log X)^\lambda$, independent-prime models are not reliable at the $X^{-\theta}$ tail level across $K = L^{3.1}$ simultaneous shifts.
2. **Distinction between $2^{W_k}$ on $(y, X^{e^{-\gamma}}]$ and actual $\tau(u_k)$:**
   - For actual $n \in [X/2, X]$ and $k \le K$, the $y$-rough cofactor $u_k = (n - k)/(k)_{\le y} \ge X^{1 - o(1)}$ is never $1$. Whenever $W_k = 0$ (no prime in $(y, X^{e^{-\gamma}}]$ divides $u_k$), $u_k$ is a large prime $> X^{e^{-\gamma}}$ with $\tau(u_k) = 2$, NOT $1$. At tight shifts ($k = 2, 4, 6$, where $(k+2)/\tau_y(k) = 2$), Neon's model accepts $W_k = 1$ ($\tau_{\mathrm{mod}} = 2\tau_y(k) = k+2$), whereas actual integers with $W_k = 1$ have an additional large prime cofactor giving $\tau \ge 4\tau_y(k) > k+2$ (unless $p^2 \mid u_k$ or $u_k = p$).
   - By exact integration over $p \in (X^{e^{-\gamma}}, X]$ in the hyperbola sum, $2(\gamma - 1 + e^{-\gamma}) = \mathbf{27.735\%}$ of the arithmetic size-biased mass of $\mathbb{E}_{\mathrm{arith}}[\tau(u) \mid P^-(u) > y]$ comes from integers with a prime factor $> X^{e^{-\gamma}}$ doubling $\tau(u_{\le X^\alpha})$.
   - Higher moments of actual $y$-rough integers satisfy $\mathbb{E}_{\mathrm{arith}}[\tau(u)^s \mid P^-(u) > y] \sim \frac{C_s}{\Gamma(2^s)} (e^{-\gamma}\log X / \log y)^{2^s - 1}$, differing from $\mathbb{E}_{\mathrm{mod}}[2^{sW}]$ by $C_s / \Gamma(2^s)$ (e.g., $1/\pi^2$ at $s = 2$). The exact arithmetic size constraint $\prod_{p \mid u_k} p^{v_p(u_k)} = u_k \approx X / (k)_{\le y}$ introduces non-trivial arithmetic correlations absent from the unconstrained product space $\{0, 1\}^{\mathcal{P}_\alpha}$.

#### Counterargument 5 (Theorem 1 Applies Directly to Neon's Progression)
By the second assertion of Theorem 1, on Neon's own progression $\{n \le X : M \mid n\}$ (since $M = X^{o(1)} \le X^{1/4}$ is supported on primes $\le y < H = L^2$), the actual number of survivors through $H = \lfloor L^2 \rfloor$ is unconditionally at most $(X/M) \exp\!\left(-c\sqrt{L / \log L}\right)$.

---

## 5. Audit of the Coordinating Parent's Unconditional Subexponential Mid-Prime Bridge

We audited every step of the coordinating parent's unconditional construction proving that for $L = \log X$, $y = \exp(L^\delta)$, $h = \lfloor (\log y)^a \rfloor$ with $a > \alpha = \min_{s>1}(2^s - 1)/(s - 1) = 2.988206\ldots$ and $\delta < 1/(a + 1)$ (any $\delta < 1/(1 + \alpha) = 0.250739\ldots$, in particular $\delta = 1/5$), there exist many actual integers $n \in [X, 2X]$ satisfying
\[
2\tau\bigl((n - k)_{\le y}\bigr) \le k + 2 \qquad \text{simultaneously for ALL } 1 \le k < n.
\]

**Verdict: VALID (100% rigorous up to two trivial formal clarifications).**

### Step-by-step audit
1. **Parameter hierarchy:** Since $(a+1)\delta < 1$, we have $h \log y = L^{(a+1)\delta} = o(L)$, hence $M = \prod_{p \le 2h} p^{\lfloor \log_p h \rfloor + 1} = \exp((3+o(1))h) = X^{o(1)}$, $K = \exp(12 h \log\log y) = X^{o(1)}$, $D = y^{80 h \log\log y} = \exp(80 L^{(a+1)\delta}\log L) = X^{o(1)}$, and $(2hy)^{R+1} = \exp((160+o(1)) L^{(a+1)\delta}\log L) = X^{o(1)}$. Every modulus and CRT rounding error is $X^{o(1)}$.
2. **Prefix $1 \le k \le h$ and density $V / M$:** On $n \equiv 0 \pmod M$ with $n \bmod p \notin \{1, \dots, h\}$ for $2h < p \le y$, we have $(n-k)_{\le y} = k$, so $2\tau((n-k)_{\le y}) = 2\tau(k) \le k+2$ deterministically. Since $\lambda_0 = \sum_{2h < p \le y} h/p \le h \log\log y$ eventually and $h/p < 1/2$, $V = \prod_{2h < p \le y}(1 - h/p) \ge \exp(-2 h \log\log y)$, so $V / M \ge \exp(-4 h \log\log y)$. Taking **odd** $R = 2\lfloor 80 h \log\log y \rfloor + 1$ gives Bonferroni error $\lambda_0^{R+1}/(R+1)! \le (e/160)^{160 h \log\log y} \le \exp(-650 h \log\log y) = o(V)$ and CRT error $(2hy)^{R+1} = X^{o(1)} = o(XV/M)$. *(Clarification 1: explicitly use odd $R$ for the lower bound on $|\mathcal{S}|$ and even $R$ for the upper bound on each $d$-class in Step 4.)*
3. **Discarding $\Omega((n-k)_{\le y}) > 80 h \log\log y$ ($k \le K$):** Setting $f(m) = (3/2)^{\Omega(m_{\le y})} = (1 * g)(m)$, we have $g(p^e) = \frac{1}{2}(3/2)^{e-1} > 0$ for $p \le y$ and $0$ otherwise. At $p = 2$, $1 + \sum_{e \ge 1} g(2^e)/2^e = 2 < \infty$ (since $3/2 < 2$), so $\sum_{m \le 2X} (3/2)^{\Omega(m_{\le y})} \le 2X \prod_{p \le y}(1 + \frac{1}{2(p-3/2)}) \ll X(\log y)^{1/2}$ holds directly **without needing any truncation**. *(Clarification 2: the "truncated moment" phrasing can be simplified to the full $(3/2)^{\Omega(m_{\le y})}$ moment.)* Markov's inequality gives at most $K (3/2)^{-80 h \log\log y} O(X(\log y)^{1/2}) \ll X \exp((12 - 80\log(3/2)) h \log\log y) (\log y)^{1/2} = X \exp(-20.43 h \log\log y) = o(X V / M)$.
4. **Intermediate shifts $h < k \le K$ via $g_s = \tau^s * \mu$:** On remaining $n$, $(n-k)_{\le y} \le y^{80 h \log\log y} = D$, so $\tau((n-k)_{\le y})^s = \sum_{d \le D,\, P^+(d) \le y} g_s(d) \mathbf{1}_{d \mid n-k}$ is exact with $g_s(d) \ge 0$. Factor $d = d_1 d_2$ ($d_1 = d_{\le 2h}$, $d_2 = d_{(2h, y]}$):
   - Compatibility requires $\gcd(M, d_1) \mid k$ and $k \bmod p \notin \{1, \dots, h\}$ for $p \mid d_2$.
   - For $p \le 2h$: if $v_p(k) < e_p$, compatible $j \le v_p(k)$ sum to $(v_p(k)+1)^s$; if $v_p(k) \ge e_p$, $j \le e_p$ sum to $(e_p+1)^s$ and $j = e_p + r > e_p$ contribute $\sum_{r \ge 1} g_s(p^{e_p+r}) p^{-r} \le (e_p+1)^s \sum_{r \ge 1} s(r+1)^{s-1} p^{-r} \le (v_p(k)+1)^s (C_s/p)$ (convergent even at $p = 2$). Multiplying over $p \le 2h$ yields $\ll_s \tau(k)^s (\log h)^{C_s}$.
   - For $p \in (2h, y]$: removing $p \mid d_2$ from the Bonferroni sieve multiplies $V$ by $\frac{p}{p-h}$, giving weight $p^{1-j}/(p-h)$ at $p^j \parallel d_2$. Since $\sum_{p > 2h} h/(p(p-h)) = O(1/\log h)$, the Euler product over $(2h, y]$ is $\ll_s (\log y / \log h)^{2^s - 1} \le (\log y)^{2^s - 1}$.
   - Uniformity of even-Bonferroni counts: for every compatible $d \le D$, $V_d \ge V$, $\lambda_d \le \lambda_0$, so Bonferroni truncation error is $o(V_d)$ uniformly, and the total CRT error summed over all $d \le D$ and $k \le K$ is at most $K (2hy)^{R+1} \sum_{d \le D} g_s(d) \le K (2hy)^{R+1} D^{1+o(1)} = X^{o(1)} = o(X V / M)$.
   - Weighted union bound: $\sum_{h < k \le K} \tau(k)^s / k^s \ll_s (\log h)^{2^s - 1} / h^{s-1}$. Choosing the minimizing $s = s_0 \approx 2.108046$ gives $O((\log y)^{(2^{s_0}-1) - a(s_0 - 1)} (\log\log y)^{O(1)}) = o(1)$ because $a > \alpha$.
5. **Tail $k > K$:** Each $m \le 2X$ violates at most $(2\tau(m) - K)_+ \le \tau(m)^2 / K$ shifts $k > K$, giving $\ll X L^3 / K = X L^3 \exp(-12 h \log\log y) = o(X V / M)$.

### Synthesis with Theorem 1: The Exact Subexponential Smooth-Part Sandwich
To obtain the matching upper bound at $z_2 = y = \exp(L^\delta)$ for any fixed $\delta \in (0, 1/2)$ (in particular $\delta < 1/(1 + \alpha) = 0.25074$), note that with $H = \lfloor L^2 \rfloor$ we have $B := \prod_{H < p \le z_2}(1 + 1/p) \sim \frac{L^\delta}{2\log L}$, which falls below Theorem 1's $\theta = 1/3$ lower threshold $L^{1/3}$ whenever $\delta \le 1/3$. Instead, we invoke the parameterized **Lemma 1** with $\theta := \delta / 2$ and $z_1 := \lfloor L^{\delta/(20s)} \rfloor$ (satisfying $L^{\theta/(10s)} \le z_1 \le L^{\theta/(5s)}$):
- For large $L$, $B / 10 \sim \frac{L^\delta}{20 \log L} \ge L^{\delta/2} = L^\theta$, while $\mathbb{E}_m[2^W \mathbf{1}_{2^W > H_0}] \le \frac{10 B^3 (\log L)^2}{H} \ll L^{3\delta - 2} = o(B)$ (since $\delta < 1/2$).
- Lemma 1 gives $\lambda(a) = \mathbb{E}_m[N_a(2^W)] \ge \frac{4}{5} c_0(\delta/2) B \log L \sim \frac{2 c_0(\delta/2)}{5} L^\delta$ uniformly in $a \bmod M_1$, with $c_0(\delta/2) > 0$ depending on $\delta$.
- Setting $\lambda_0 := \frac{c_0(\delta/2)}{3} L^\delta$, we have $R \asymp_\delta L^\delta$, $T \asymp_\delta L^\delta \log L$, and $(T + 1)\log(10 R z_2) = O_\delta(L^{2\delta} \log L) = o(L)$ (since $2\delta < 1$), so $(10 R z_2)^{T+1} = X^{o(1)} \ll X^{1/3}$. Because $A_k(a)$ involves only primes $\le z_2 = \exp(L^\delta)$, every integer satisfying $2\tau((n-k)_{\le \exp(L^\delta)}) \le k + 2$ for all $1 \le k \le H$ also avoids $\bigcup_{k=1}^H A_k(a)$.

Combining the parent's bridge with this $\theta = \delta/2$ corollary of Theorem 1 establishes an unconditional sandwich for smooth-part survivors: for every fixed $\delta < 1/(1 + \alpha) = 0.25074$ and $a > 2.9882$ with $(a+1)\delta < 1$, there exists $c(\delta) > 0$ (depending on $\delta$) such that
\[
X \exp\!\Bigl(-O\bigl(L^{a\delta} \log L\bigr)\Bigr)
\;\le\;
\#\bigl\{n \in [X, 2X] : \forall 1 \le k < n,\; 2\tau\bigl((n-k)_{\le \exp(L^\delta)}\bigr) \le k+2\bigr\}
\;\le\;
X \exp\!\bigl(-c(\delta) L^\delta\bigr).
\]
The lower bound proves that **no proof of Erdős–Selfridge #647 can succeed using only primes $\le \exp((\log n)^{0.2507 - \varepsilon})$**; any complete proof must control at least two prime factors (with multiplicity) above $\exp((\log n)^{0.2507 - \varepsilon})$ on a violating shift.

---

## 6. Reproducibility
Run `python3 research/dialectic/verify_obstruction.py` from the workspace root to verify:
1. Finite sanity checks for Lemma 1 (all-residue lower bound), Theorem 2(2) (maximal gaps on $[d^*(V)^2, 50{,}000]$ vs. $x_0 = 1$), and Theorem 2(3) (saturated prime powers in $\operatorname{lcm}(1..y)$ vs. identical $y$-roughness in $\widetilde{Q}_y = \operatorname{lcm}(1..y)\prod_{p \le y} p$);
2. All 35 failures, two-scale breakdowns, and the 14th prime at $k = 56$ of `77733076741658784646200`;
3. Exhaustive verification of the three all-$k$ profinite counterexamples ($c_2 \in \{0, -72, -8\}$) for $1 \le k \le 200{,}000$;
4. Exact modulus costs of revised §4.2's $\operatorname{lcm}(1..31)$, $\operatorname{lcm}(1..43)$, $\operatorname{lcm}(1..49)$, `safe_primorial(37)`, independent verification of `cert_31622.json` (`31622476433310344181600`: $N=22, E=64$, shift 2 failure $\tau=16$, passes 21 & 120, `k14=4/14`), and the Step 4 $\sum_{j \ge 0}(j+1)^3 2^{-j-1} = 26$ constant check;
5. Exact finite-$y$ value of $f_y(T)/(T\log y)$ vs. $c_0 = 1.31978$, and **rigorous exact partial-sum lower bounds** (segmented exact $\tau_y(k)$, Rosser–Schoenfeld bounds, exact Bernoulli-sum & Poisson($\mu_{\mathrm{lo}}$) marginals, zero tail approximation) refuting §3.2's independent-shift surrogate crossover at $10^{15{,}000}$ and $10^{30{,}000}$.
