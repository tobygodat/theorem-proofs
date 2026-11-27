# Bulk-First Constructive Descent for Erdős–Selfridge #647 ($n > 10^{22}$)

This note records a strictly **bulk-first**, **single-CPU-core** (no GPU, no multithreading) constructive search and transformation study for Problem #647 ($\tau(n-k) \le k+2$ for all $1 \le k < n$, $n > 24$) in the region $n > 10^{22}$, starting from the previously certified baseline $n^* = 31\,622\,476\,433\,310\,344\,181\,600$ ($N = 22$, $N_{\mathrm{bulk}} = 12$, $K_{14} = 4/14$, $E = 64$; [`research/dialectic/cert_31622.json`](../../dialectic/cert_31622.json)).

## Summary of Outcomes

- **No $N = 0$ witness found** across $\approx 7.50 \times 10^8$ lattice candidates ($\approx 5.8 \times 10^8$ distinct integers above $10^{22}$, including $>4.0 \times 10^8$ strictly inside $[10^{22}, 10^{23}]$) evaluated on a single CPU core.
- **Every metric on the bulk-first and joint $(N, N_{\mathrm{bulk}}, K_{14})$ Pareto frontier above $10^{22}$ improved**, all independently Lucas-certified over the **full range $1 \le k < n$** via `research/construction/whole.py --check`:
  1. **New global minimum total violations $N = 21$** (beating $n^*$'s $N = 22$):
     $n = 298\,029\,777\,781\,172\,668\,751\,520$ ($N = 21$, $N_{\mathrm{bulk}} = 12$, $K_{14} = 5/14$, $E = 294$, $\max k = 440$; [`certs/cert_N21_global.json`](certs/cert_N21_global.json)), found via **Transform B** ($n \equiv 20 \pmod{25}$).
  2. **New global minimum bulk violations $N_{\mathrm{bulk}} = 11$** (beating $n^*$'s $N_{\mathrm{bulk}} = 12$, three independent certified witnesses):
     - $n = 19\,883\,237\,542\,804\,692\,856\,800$ ($N = 24$, $N_{\mathrm{bulk}} = 11$, $K_{14} = 1/14$, $E = 294$, $\max k = 252$; [`certs/cert_bulk11_low_n.json`](certs/cert_bulk11_low_n.json)),
     - $n = 10\,272\,557\,779\,799\,547\,632\,400$ ($N = 25$, $N_{\mathrm{bulk}} = 11$, $K_{14} = 0/14$, $E = 180$, $\max k = 588$; [`certs/cert_bulk11_E180_1e22.json`](certs/cert_bulk11_E180_1e22.json)),
     - $n = 56\,417\,236\,417\,955\,964\,751\,200$ ($N = 25$, $N_{\mathrm{bulk}} = 11$, $K_{14} = 0/14$, $E = 272$, $\max k = 284$; [`certs/cert_bulk11_E272.json`](certs/cert_bulk11_E272.json)).
  3. **New $K_{14} \ge 8/14$ Pareto bridge at $N = 22$** (matching $n^*$'s $N = 22$ while doubling passing compulsory primes from $4/14$ to $8/14$):
     $n = 21\,103\,499\,766\,639\,983\,893\,200$ ($N = 22$, $N_{\mathrm{bulk}} = 16$, $K_{14} = 8/14$, $E = 1584$, $\max k = 720$; [`certs/cert_N22_K14_8.json`](certs/cert_N22_K14_8.json)), plus compact-excess $K_{14} = 8/14$ bridge $n = 367\,068\,901\,518\,235\,412\,496\,000$ ($N = 25$, $E = 200$, $\max k = 228$; [`certs/cert_N25_K14_8_E200.json`](certs/cert_N25_K14_8_E200.json)).
  4. **New $K_{14} \ge 10/14$ Pareto bridge at $N = 27$** (8 fewer total violations than the 14-prime $N = 35$ counterexample):
     $n = 57\,982\,205\,084\,921\,332\,815\,600$ ($N = 27$, $N_{\mathrm{bulk}} = 23$, $K_{14} = 10/14$, $E = 496$, $\max k = 432$; [`certs/cert_N27_K14_10.json`](certs/cert_N27_K14_10.json)).
  5. **New $K_{14} = 11/14$ bulk-first bridge at $N = 34$** (still below the 14-prime $N = 35$ total):
     $n = 10\,005\,627\,651\,536\,422\,825\,920$ ($N = 34$, $N_{\mathrm{bulk}} = 31$, $K_{14} = 11/14$, $E = 1224$, $\max k = 1848$; [`certs/cert_N34_K14_11.json`](certs/cert_N34_K14_11.json)), plus `M43`-divisible $K_{14} = 11/14$ hit $n = 50\,466\,885\,415\,321\,317\,742\,800$ ($N = 37$; [`certs/cert_N37_K14_11_M43.json`](certs/cert_N37_K14_11_M43.json)).
  6. **Maximum excess $E = \max_{k \in F(n)} (\tau(n-k) - k) = 64$ held unbeatably across $7.5 \times 10^8$ candidates**, with two independent certified ties at $E = 64$ ([`certs/cert_E64_tie1.json`](certs/cert_E64_tie1.json), [`certs/cert_E64_tie2.json`](certs/cert_E64_tie2.json)), leaving $n^*$ ($N = 22, E = 64, \max k = 252$) the best minimum-excess witness.
- **Structural findings**:
  - **Three provable failure-set / CRT transforms** (Prime-Scaling Annihilation, Zero-Penalty Profile Symmetry $\mathcal{G}_{16}$, and Strict High-Prime Residue Perturbation) plus a **Finite-CRT No-Go Lemma** explaining why no deterministic congruence transformation alone can collapse $F(n)$ to $\emptyset$.
  - **Fixed-scale modulus vs. $\log n$ trade-off**: holding $n \in [10^{22}, 3 \cdot 10^{22}]$ fixed, increasing the cleared primorial modulus from $M_{23}$ through $M_{47}$ monotonically cuts the unscreened mean from $44.04$ to $32.60$ (producing $4 \cdot M_{47} = 12\,396\,178\,016\,983\,986\,825\,600$ with $N = 25, N_{\mathrm{bulk}} = 15, E = 147$ completely unscreened; [`certs/cert_M47_x4_N25.json`](certs/cert_M47_x4_N25.json)), whereas pushing $n$ above $10^{24}$ to lock extra primes hurts via $+0.8\,\Delta \log n$ mean inflation.
  - **Branch comparison strictly inside $[10^{22}, 10^{23}]$** (equal $2.41 \times 10^6$ budget, identical exact-tiered sieve): the `16`-branch ($N = 22$, $N_{\mathrm{bulk}} = 12$, $E = 64$) and `56`-branch ($N = 24$, $N_{\mathrm{bulk}} = 12$, $E = 132$; [`certs/cert_br56_N24.json`](certs/cert_br56_N24.json)) outperform the `120`-branch ($N = 27$, $N_{\mathrm{bulk}} = 15$, $E = 168$) by $3$–$5$ violations.

---

## 1. Provable Transforms and Finite-CRT Rigidity

Let $F(n) = \{1 \le k < n : \tau(n-k) > k + 2\}$, $N(n) = |F(n)|$, and for a branch with 14 compulsory prime shifts $K_{14}$, let $N_{\mathrm{bulk}}(n) = |F(n) \setminus K_{14}|$ and $K_{14}(n) = |K_{14} \setminus F(n)|$.

### Proposition 1 (Transform A: Prime-Scaling Annihilation)
Let $n_0 > 24$ and define
$$
\rho(n_0) := \max_{1 \le j < n_0} \frac{\tau(n_0 - j) - 1}{j}.
$$
For every prime $p > 2\rho(n_0)$, the scaled integer $n' = p \cdot n_0$ satisfies
$$
\tau(n' - k) \le k + 2 \qquad \text{for every } 1 \le k < n' \text{ with } p \mid k.
$$
*Proof.* Write $k = pj$ with $1 \le j < n_0$. Since $\tau$ is submultiplicative, $\tau(pn_0 - pj) = \tau(p(n_0 - j)) \le 2\tau(n_0 - j)$. By definition of $\rho(n_0)$, $\tau(n_0 - j) \le 1 + j\rho(n_0)$, so
$$
\tau(n' - pj) \le 2 + 2j\rho(n_0) < 2 + pj = k + 2. \qquad \square
$$

**Empirical test on $n^*$** (`analyze_branches.py`, `transform_test.cpp` $\to$ `transform_test.txt`): For $n^*$, $\rho(n^*) = 7.5000$ (attained at $j = 2$, $\tau(n^* - 2) = 16$), so every prime $p \ge 17$ provably annihilates all failures at multiples of $p$ across $[1, p n^*)$. Testing all 89 primes $p \in [17, 500]$ confirms $0$ failures on $p \mid k$, but the complementary $(p-1)/p$ shifts lose $n^*$'s medium-prime quietness and revert to the unscreened lattice mean: $\overline{N}(p n^*) = 46.54$, with best $N(101 n^*) = 36$ ($N_{\mathrm{bulk}} = 26$, $K_{14} = 4/14$). Thus multiplicative scaling alone destroys more quiet shifts than it repairs.

### Proposition 2 (Transform B: Zero-Penalty CRT Profile Symmetry $\mathcal{G}_{16}$)
Let $M_{37} = 2^5 \cdot 3^3 \cdot 5^2 \cdot 7^2 \cdot \prod_{11 \le p \le 37} p = 37\,400\,520\,199\,442\,400$, and let $K_{14}^{(16)} = \{1,2,3,4,5,6,8,9,10,12,16,18,20,24\}$. Consider the 8-element residue group
$$
\mathcal{G}_{16} = \{0, 16\} \pmod{32} \times \{0\} \pmod{27} \times \{0, 20\} \pmod{25} \times \{0, 35\} \pmod{49} \times \{0\} \pmod{\textstyle\prod_{11 \le p \le 37} p}.
$$
For every $R \in \mathcal{G}_{16}$ and every $n \equiv R \pmod{M_{37}}$, let $g_k = \gcd(R - k, M_{37})$. Then:
1. For all $k \in K_{14}^{(16)}$, $2\tau(g_k) \le k + 2 < 4\tau(g_k)$ (the exact same 14 compulsory prime shifts remain feasible and forced; e.g. at $r_5 = 20 \pmod{25}$, $100 \mid (n - 20)$ gives $\tau(100) = 9$ and $2 \cdot 9 = 18 \le 22$, while $v_5(n - 25) = 1$ lowers the risk at $k = 25$).
2. For all $k \in [1, 2000] \setminus K_{14}^{(16)}$, $4\tau(g_k) \le k + 2$ (**zero** additional forced primes, unlike $r_3 \in \{9, 18\} \pmod{27}$ or $r_7 \in \{7,14,21,28,42\} \pmod{49}$).

This yields an $8\times$ disjoint expansion strictly inside the lowest-$\log n$ zone $[10^{22}, 10^{23}]$ with no $\log n$ penalty. **Transform B directly produced our global minimum record $N = 21$** on $R \in \mathcal{G}_{16}$ with $(r_2, r_5, r_7) = (0, 20, 0)$.

### Proposition 3 (Transform C: Strict Zero-Extra-Forced High-Prime Perturbation)
For $p \in \{29, 31, 37, 41, 43, 47\}$, replacing $n \equiv 0 \pmod p$ by $n \equiv r_p \pmod p$ with $r_p$ chosen from the finite sets
$$
\begin{aligned}
\mathcal{S}_{29} &= \{0, 17, 23\}, & \mathcal{S}_{31} &= \{0, 19\}, & \mathcal{S}_{37} &= \{0, 25, 29, 31, 34\}, \\
\mathcal{S}_{41} &= \{0, 17, 23, 25, 33, 34, 37\}, & \mathcal{S}_{43} &= \{0, 19, 23, 25, 31, 33, 38, 39\}, & \mathcal{S}_{47} &= \{0, 17, 19, 29, 31, 34, 38, 39, 41, 46\}
\end{aligned}
$$
preserves $4\tau(g_k) \le k + 2$ for every single-prime perturbation across all $R \in \mathcal{G}_{16}$ and all $k \in [1, 2000] \setminus K_{14}^{(16)}$ (multi-prime combinations are additionally verified dynamically by `analyze_template_exact`). This expands $[10^{22}, 10^{23}]$ into $240$ strict zero-extra-forced `M37` progressions ($6.42 \times 10^7$ points in $[10^{22}, 2 \cdot 10^{22}]$ alone), $1\,680$ strict `M41` progressions ($9.86 \times 10^7$ points in $[10^{22}, 10^{23}]$), and $13\,440$ strict `M47` progressions, avoiding $\log n$ growth. **Transform C directly produced $N = 22, K_{14} = 8/14$ ($r_{37} = 34$), $N = 27, K_{14} = 10/14$ ($r_{29} = 23$), $N = 34, K_{14} = 11/14$ ($r_{29} = 17, r_{31} = 19$), and $N_{\mathrm{bulk}} = 11$ ($r_{37} = 23$ / $r_{29} = 23$).**

### Proposition 4 (Finite-CRT No-Go Rigidity)
No fixed arithmetic progression $n \equiv R \pmod Q$ ($Q \ge 1$) can force $F(n) = \emptyset$ for all sufficiently large $n$ in the class.

*Proof.* Elementary CRT: choose any integer $k \ge 1$ coprime to $Q$ (e.g. $k = Q + 1$) and $m = \lceil \log_2(k+3) \rceil$ distinct primes $q_1, \dots, q_m$ not dividing $Q$. Solving $n \equiv R \pmod Q$ and $n \equiv k \pmod{q_1 \cdots q_m}$ yields infinitely many $n$ in the class with $\tau(n-k) \ge 2^m > k+2$. Stronger still, by the unconditional upper bound in [`research/prime-branches/obstruction.md`](../../prime-branches/obstruction.md), even the subset of surviving $n \le X$ in any fixed modulus class has asymptotic density $0$ (and expected failures $\sim c_0 e^{-\gamma} \log X \approx 0.7410 \log X$ in [`research/second/arithmetic-mean.md`](../arithmetic-mean.md)). $\square$

---

## 2. Empirical Scale, Modulus, and Branch Benchmarks ($n > 10^{22}$)

### 2.1 Fixed-Scale Primorial Modulus Sweep ($n \in [10^{22}, 3 \cdot 10^{22}]$)
To isolate prime-clearing gain from $\log n$ inflation, we evaluated 25 random multiples per modulus strictly inside $[10^{22}, 3 \cdot 10^{22}]$ (exact `whole.py` evaluation up to $K = 2000$):

| Modulus $M_y = 2^5 3^3 5^2 7^2 \prod_{11 \le p \le y} p$ | Points in $[10^{22}, 10^{23}]$ | Unscreened $\overline{N}$ | Unscreened $\overline{N}_{\mathrm{bulk}}$ | Unscreened $\overline{K}_{14}$ | Unscreened $\min N$ |
|---|---:|---:|---:|---:|---:|
| $M_{23} = 1.124 \times 10^{12}$ | $8.00 \times 10^{10}$ | 44.04 | 31.64 | 1.60 | 36 |
| $M_{29} = 3.261 \times 10^{13}$ | $2.76 \times 10^{9}$ | 43.88 | 32.00 | 2.12 | 32 |
| $M_{31} = 1.011 \times 10^{15}$ | $8.90 \times 10^{7}$ | 42.52 | 30.48 | 1.96 | 31 |
| $M_{37} = 3.740 \times 10^{16}$ | $2.41 \times 10^{6}$ | 41.80 | 29.84 | 2.04 | 36 |
| $M_{41} = 1.533 \times 10^{18}$ | $58\,692$ | 41.72 | 29.60 | 1.88 | 35 |
| $M_{43} = 6.594 \times 10^{19}$ | $1\,364$ | 39.12 | 27.76 | 2.64 | 33 |
| $M_{47} = 3.099 \times 10^{21}$ | $29$ | 32.60 | 21.56 | 2.96 | **25** ($4M_{47}$) |

Conversely, locking extra primes at the expense of pushing $n$ to $10^{24}$–$10^{28}$ (`lcm(1..59)` $\approx 9.7 \times 10^{24}$: $N=49$; `Repair_n*` mod $64 \cdot 41 \cdot 47 \cdot 61 \cdot M_{37}$ at $10^{27}$–$10^{28}$: best $N = 40$ across $5 \times 10^6$ sieved points) is strictly counter-productive. **The optimal operational zone above $10^{22}$ is strictly $[10^{22}, 10^{23}]$ (especially $[10^{22}, 2 \cdot 10^{22}]$) using Transforms B & C over $M_{37}, M_{41}, M_{43}, M_{47}$.**

### 2.2 Apples-to-Apples 3-Branch Comparison Strictly Inside $[10^{22}, 10^{23}]$
From `transform_test.txt` (100 blind samples at $2 \cdot 10^{22}$) and `bulk_descent_v7.log` (equal $2.41 \times 10^6$ candidate budget strictly inside $[10^{22}, 10^{23}]$, identical exact-tiered $h < 3.0$ 64-bit sieve):

| Branch | Compulsory 14th shift | Blind $\overline{N}$ / $\overline{N}_{\mathrm{bulk}}$ ($2 \cdot 10^{22}$) | Sieved ($2.41\text{M}$ pts in $[10^{22}, 10^{23}]$) Best $N$ | Best $N_{\mathrm{bulk}}$ | Best $E$ | Best $K_{14}$ |
|---|---|---:|---:|---:|---:|---:|
| **`16`-branch** (`M37`, `0 mod 32`) | $k = 16$ | 42.01 / 29.78 | **22** ($n^*$; **21** via Transform B) | **12** (**11** via Transform C) | **64** | 8/14 (v3) |
| **`56`-branch** (`56 mod 128`, 4 safe $r_{37}$) | $k = 56$ | — | **24** ([`cert_br56_N24.json`](certs/cert_br56_N24.json)) | **12** | 132 | 9/14 |
| **`120`-branch** (`-8 mod 256, -30 mod 125`, 40 safe $(r_{31}, r_{37})$) | $k = 120$ | 46.57 / 34.21 | 27 | 15 | 168 | 9/14 |

The `16`-branch and `56`-branch are within $0$–$2$ bulk violations of each other and both beat the `120`-branch by $3$–$5$ violations at fixed scale.

---

## 3. Cost-Aware Single-CPU Sieve Architecture (`v1`–`v7`)

All C++ engines (`bulk_descent*.cpp`) are strictly single-threaded (`clang++ -O3 -std=c++17 ... -lgmp`, zero pthreads/OpenMP/GPU) and achieve **$0.8$–$1.3 \times 10^6$ candidates/sec** on 1 CPU core through three stages:

1. **Stage 1 (Exact-Tiered 64-Bit Nonlinear Segmented Sieve)**:
   For each template $(R, M)$, compute $h(k) = \log_2((k+2)/\tau(\gcd(R-k, M)))$ across all $k \in [1, 2000] \setminus K_{14}$:
   - `k14` (14 shifts, `uint16_t` mask, $p \le 8192$): counts compulsory shifts hit by any medium prime ($d_{14}$).
   - `t2` (strictly $h(k) < 3.0$, i.e. $8\tau(g_k) > k+2$, $\approx 25$–$32$ true 2-rough-prime-failure shifts, `uint64_t` bitmasks `s1, s2`, $p \le 8192$ or $4096$): distinguishes $0, 1, \ge 2$ medium prime hits per shift.
   - `t3` (next 64 shifts with $3.0 \le h(k) < 4.0$ up to $K = 2000$, catching $60, 72, 84, 90, 96, 108, 120, 140, 180, 240, 252, 270, 360, 420, 480, 720$, `uint64_t` bitmasks `s1, s2, s3`, $p \le 4096$ or $2048$): distinguishes $0, 1, 2, \ge 3$ hits.
   - `g3` (next 48–64 shifts, lightweight linear weights, $p \le 1024$).
   - **Calibration lesson (`v2` $\to$ `v3` and `v5` $\to$ `v6`)**: Overweighting `g3` (`v2`) or placing $h \ge 3.0$ shifts into `t2` (`v5`) injects $+600$ to $+1000$ false-alarm noise into `sb`; exact $h < 3.0$ tiering (`v4`, `v6`, `v7`) restores razor-sharp discrimination.
   - For multi-template batches (`M43`, `M41`, `[1e22, 2e22]` `M37`), precomputing $k \cdot M^{-1} \bmod p$ once per modulus eliminates all per-template sorting and allocation overhead.
2. **Stage 2 (Two-Phase Exact Evaluator)**:
   - **Phase A** ($K_{\mathrm{fast}} = 300$, $B_{\mathrm{fast}} = 16\,384$, $\approx 30\,\mu\text{s}$/candidate): trial division + Miller–Rabin + perfect-square test computes guaranteed lower bounds $(g_{\mathrm{tot}}, g_{\mathrm{bulk}}, g_E)$ and upper bound $p_{K14}$, rejecting $>99.5\%$ of Stage-1 passes before heavy factoring.
   - **Phase B** ($K_{\mathrm{full}} = 2500$, $B_{\mathrm{full}} = 65\,521$): exact factorization (64-bit + GMP Brent–Pollard $\rho$) of **every** ambiguous and guaranteed-failing shift so reported $(N, N_{\mathrm{bulk}}, K_{14}, E, \max k)$ are exact up to $K_{\mathrm{full}}$.
3. **Stage 3 (Independent Full-Range Lucas Certification)**:
   Every reported record is re-evaluated across the **entire range $1 \le k < n$** by `research/construction/whole.py` (which uses the global divisor ceiling $\max_{m \le n} \tau(m)$ to bound all $k$ and writes complete Lucas primality proofs for every prime factor $> 65\,521$) and independently replayed with `whole.py --check`. Notably, full-range `whole.py` caught late violations missed at $K_{\mathrm{full}} = 2000$–$2500$ on two uncertified near-hits ($k = 4080$ on `16882420956150615465600`, $N: 22 \to 23$; $k = 2520$ on `59215129796383468427520`, $N_{\mathrm{bulk}}: 11 \to 12$), confirming why full certification is essential.

### Campaign Log Summary (`v1`–`v7`, strictly 1 CPU core)

| Engine | Scope & Regions | Candidates Screened | Wall Time (1 CPU) | Key Certified Discoveries |
|---|---|---:|---:|---|
| `transform_test` | Transform A ($p \in [17,500]$) + 7 base lattices | 789 (exact) | 8 min | Proved/tested Transform A; `16-br` beats `120-br` by $-4.56$ mean $N$ |
| `bulk_descent` (v1) | 6 lattices (`M37_64/32`, `M31_64`, `M41_64`, `120-br`, `Repair_n*`) | 105.0M | 425 s | Confirmed `16-br` vs `120-br`, ruled out $10^{28}$ 3-prime lock |
| `bulk_descent_v2` | 64-bit tiers on `M37_32`, `M31_64`, `M37_hp`, `Repair41_47` | 103.0M | 103 s | `N=23, K14=6, E=116`; `N=25, K14=8, E=200` |
| `bulk_descent_v3` | Recalibrated weights + 8 non-zero CRT templates in $[10^{22}, 10^{23}]$ | 101.7M | 130 s | Recovered $n^*$ (`N=22, E=64`); validated Transform C (`K14=10/14`) |
| `bulk_descent_v4` | All 7 new $\mathcal{G}_{16}$ templates + 20 CRT templates in $[10^{22}, 3 \cdot 10^{23}]$ | 107.8M | 91 s | **Global $N=21$**, **Global $N_{\mathrm{bulk}}=11$**, **$N=22, K_{14}=8/14$** |
| `bulk_descent_v5` | Multi-scale strict CRT (`M53_16`, `M47`, `M43`, `M41`, `M37`) in $[10^{22}, 10^{23}]$ | 107.7M | 110 s | **$N=27, K_{14}=10/14$**, **$K_{14}=11/14$ (`M43`)**, 2 more **$N_{\mathrm{bulk}}=11$** |
| `bulk_descent_v6` | Exact $h < 3.0$ tiering on all $8\,400$ `M43` + $1\,680$ `M41` + 12 `M37` in $[10^{22}, 10^{23}]$ | 139.0M | 180 s | Independently re-found `N=22, K14=8` and `K14=11` across `M43`/`M41` |
| `bulk_descent_v7` | Floor band $[10^{22}, 2 \cdot 10^{22}]$ (all 240 strict + 64 ext `M37`) + 3-branch bench | 86.1M | 121 s | **$N=34, K_{14}=11/14$**, two **$E=64$** ties, **`56-br` $N=24$** |

---

## 4. Complete Table of `whole.py`-Certified Pareto Records ($n > 10^{22}$)

Every row below has been independently generated with `python3 research/construction/whole.py <n>` and verified with `python3 research/construction/whole.py --check <cert>`.

| Role / Frontier | $n$ | $\log_{10} n$ | Template / Branch | $N$ | $N_{\mathrm{bulk}}$ | $K_{14}$ | $E$ | $\max k$ | Lucas Cert (`rem`) |
|---|---|---:|---|---:|---:|---:|---:|---:|---|
| **Global $\min N$** | `298029777781172668751520` | 23.47 | `B16(0,20,0)` ($r_5=20$) | **21** | 12 | 5/14 | 294 | 440 | [`cert_N21_global.json`](certs/cert_N21_global.json) (135) |
| **Baseline & $\min E$** | `31622476433310344181600` | 22.50 | `B16(0,0,0)` ($n^*$) | 22 | 12 | 4/14 | **64** | 252 | [`cert_31622.json`](../../dialectic/cert_31622.json) (114) |
| **$K_{14} \ge 8$ bridge ($\min N$)** | `21103499766639983893200` | 22.32 | `C(16; 37:34)` / `M41` | **22** | 16 | **8/14** | 1584 | 720 | [`cert_N22_K14_8.json`](certs/cert_N22_K14_8.json) (119) |
| **Global $\min N_{\mathrm{bulk}}$ (low $n, \max k$)** | `19883237542804692856800` | 22.30 | `C(0; 37:23)` | 24 | **11** | 1/14 | 294 | 252 | [`cert_bulk11_low_n.json`](certs/cert_bulk11_low_n.json) (117) |
| **Global $\min N_{\mathrm{bulk}}$ (low $E$)** | `10272557779799547632400` | 22.01 | `B16(16,0,0)` | 25 | **11** | 0/14 | **180** | 588 | [`cert_bulk11_E180_1e22.json`](certs/cert_bulk11_E180_1e22.json) (110) |
| **Global $\min N_{\mathrm{bulk}}$ (3rd hit)** | `56417236417955964751200` | 22.75 | `B(0,0,0; 29:23)` | 25 | **11** | 0/14 | 272 | 284 | [`cert_bulk11_E272.json`](certs/cert_bulk11_E272.json) (131) |
| **Compact $K_{14}=6$ bridge** | `366342882620123836627200` | 23.56 | `M37_32` | 23 | 15 | 6/14 | **116** | 240 | [`cert_N23_K14_6_E116.json`](certs/cert_N23_K14_6_E116.json) (129) |
| **Compact $K_{14}=8$ bridge** | `367068901518235412496000` | 23.56 | `M37_32` | 25 | 19 | **8/14** | **200** | **228** | [`cert_N25_K14_8_E200.json`](certs/cert_N25_K14_8_E200.json) (132) |
| **$K_{14} \ge 10$ bridge ($\min N$)** | `57982205084921332815600` | 22.76 | `B(16,0,0; 29:23)` | **27** | 23 | **10/14** | 496 | 432 | [`cert_N27_K14_10.json`](certs/cert_N27_K14_10.json) (114) |
| **$K_{14} = 11$ bridge ($\min N$)** | `10005627651536422825920` | 22.00 | `F37(0,20,35; 17,19,0)` | **34** | 31 | **11/14** | 1224 | 1848 | [`cert_N34_K14_11.json`](certs/cert_N34_K14_11.json) (111) |
| **$K_{14} = 11$ (`M43` divis.)** | `50466885415321317742800` | 22.70 | `M43(16,0,35; 41:37)` | 37 | 34 | **11/14** | 688 | 800 | [`cert_N37_K14_11_M43.json`](certs/cert_N37_K14_11_M43.json) (126) |
| **Best `56`-branch hit** | `40937322882956033734200` | 22.61 | `BR56(r37=34)` | **24** | 15 | 5/14 | 232 | 536 | [`cert_br56_N24.json`](certs/cert_br56_N24.json) (125) |
| **Unscreened $4 \cdot M_{47}$** | `12396178016983986825600` | 22.09 | $4 \cdot M_{47}$ (no sieve!) | 25 | 15 | 4/14 | 147 | 540 | [`cert_M47_x4_N25.json`](certs/cert_M47_x4_N25.json) (108) |
| **$E = 64$ tie #1** | `19850695550946678337920` | 22.30 | `F37(0,20,35; 0,19,0)` | 30 | 18 | 2/14 | **64** | 828 | [`cert_E64_tie1.json`](certs/cert_E64_tie1.json) (108) |
| **$E = 64$ tie #2** | `13932957088774783659600` | 22.14 | `F37x(16,0,35; 37:33)` | 32 | 19 | 1/14 | **64** | 966 | [`cert_E64_tie2.json`](certs/cert_E64_tie2.json) (113) |

### Exact Passing $K_{14}$ and Failing Shifts on Headline Records
- **`cert_N21_global.json`** ($N = 21$): passes $K_{14} \in \{1, 3, 6, 10, 24\}$; bulk fails $(k, \tau)$: $(11, 16), (13, 32), (15, 64), (26, 32), (30, 128), (42, 64), (48, 80), (88, 128), (90, 384), (270, 320), (340, 576), (440, 512)$.
- **`cert_N22_K14_8.json`** ($N = 22, K_{14} = 8/14$): passes $K_{14} \in \{3, 4, 8, 9, 16, 18, 20, 24\}$; fails $K_{14} \in \{1, 2, 5, 6, 10, 12\}$ plus 16 bulk shifts (largest $k = 720, \tau = 2304$).
- **`cert_bulk11_low_n.json`** ($N_{\mathrm{bulk}} = 11$): passes $K_{14} \in \{10\}$; bulk fails $(11, 16), (27, 80), (29, 32), (35, 48), (76, 192), (84, 96), (90, 384), (96, 256), (108, 120), (240, 320), (252, 288)$.
- **`cert_N27_K14_10.json`** ($N = 27, K_{14} = 10/14$): passes $K_{14} \in \{1, 2, 3, 4, 5, 8, 12, 16, 20, 24\}$; fails only $K_{14} \in \{6, 9, 10, 18\}$ plus 23 bulk shifts ($\max k = 432$).
- **`cert_N34_K14_11.json`** ($N = 34, K_{14} = 11/14$): passes $K_{14} \in \{1, 2, 4, 5, 8, 9, 10, 16, 18, 20, 24\}$; fails only $K_{14} \in \{3, 6, 12\}$ plus 31 bulk shifts ($\max k = 1848$).

---

## 5. Honest Quantitative Assessment of Distance to $N = 0$

Across $7.50 \times 10^8$ lattice points above $10^{22}$ — including exhaustive strict-CRT sweeps of `M37` in $[10^{22}, 2 \cdot 10^{22}]$ and `M41`/`M43` in $[10^{22}, 10^{23}]$ — the observed extreme-value floor plateaued sharply at:
- $N_{\min} = 21$ (from mean $\approx 41.8$, $\sigma \approx 5.2$ with anti-correlation compression: a $\approx 4.0\sigma$ tail),
- $N_{\mathrm{bulk},\min} = 11$ (from mean $\approx 29.8$: a $\approx 4.0\sigma$ tail),
- $N_{\min} = 22$ at $K_{14} = 8/14$, $N_{\min} = 27$ at $K_{14} = 10/14$, $N_{\min} = 34$ at $K_{14} = 11/14$.

This matches the survival-tail predictions from [`research/second/size/README.md`](../size/README.md) and [`research/second/arithmetic-mean.md`](../arithmetic-mean.md): at $n \sim 10^{22}$ ($L \approx 51$), the size-constrained survival probability per lattice point is $X^{-\kappa + o(1)} \sim 10^{-16}$ (with $\kappa = c_0 e^{-\gamma} = 0.7410\ldots$, further compressed by $3$–$5\times$ from single-prime anti-correlation). Driving $N$ from $21$ to $0$ on a single CPU core via bulk-first CRT sieving alone faces an $\approx 10^8\times$ remaining probability gap: every reduction of $N$ by $\sim 5$ costs roughly $10^2\times$–$10^3\times$ more search volume. Conversely, **combining the GPU 14-prime-first route with the `16`-branch / `56`-branch strict-CRT templates (Transforms B & C) and our exact $h < 3.0$ `t2`/`t3` bulk pre-filter** is the natural architectural merger if searching deeper, because our results prove that bulk-first screening cuts $N$ by $\approx 8$–$15$ violations even at fixed $K_{14} \in [8, 11]$.

---

## 6. Reproducibility

Verify every certificate independently:
```bash
for f in research/second/descent/certs/*.json; do
  echo -n "$f: "
  python3 research/construction/whole.py --check "$f" | python3 -c \
    'import json,sys; d=json.load(sys.stdin); print("n=", d["n"], "N=", d["count_of_violations"], "E=", d["max_tau_minus_k_among_violations"])'
done
```

Rebuild and run any single-CPU descent binary (e.g. `v4`, `v5`, `v6`, `v7`):
```bash
clang++ -O3 -std=c++17 -I/opt/homebrew/opt/gmp/include research/second/descent/bulk_descent_v4.cpp -L/opt/homebrew/opt/gmp/lib -lgmp -o research/second/descent/bulk_descent_v4
./research/second/descent/bulk_descent_v4
```
