# Erdős–Selfridge Problem #647 — Algebraic / Diophantine Obstructions & Lean 4 Formalization

This directory contains the complete algebraic, Diophantine, and Lean 4.33.1 formalization results for Erdős–Selfridge Problem #647 (`H2: ∃ n > 24, ∀ 1 ≤ k < n, τ(n-k) ≤ k+2`), built directly on top of `research/second/fifteen-algebra/Paired.lean`, `research/second/construct/LOCAL_CLASSES.md`, and `research/second/square-shell/SquareShell.lean`.

All three Lean 4 modules (**5,365 lines total**) compile under pinned Lean 4.33.1 with `-DwarningAsError=true`, contain **zero `sorry`**, **zero `admit`**, **zero `axiom`**, and **zero `native_decide`**, pass independent kernel replay via `leanchecker -v`, and depend strictly on the three standard Lean axioms `[propext, Classical.choice, Quot.sound]`.

---

## 1. Executive Summary of Breakthroughs

| Frontier | Prior State (`Paired.lean` / `Structural.lean`) | New Kernel-Verified Lean 4 Result | New Python / Literature-Backed Result |
| :--- | :--- | :--- | :--- |
| **$\mathbb{F}_2$ square/unit escapes** | Ad-hoc case splits on small shift sets | **`AffineF2.lean`**: General $\mathbb{F}_2$ affine independence for *any* prime support $P$ and window $[a, a+\Delta]$ via Runge's even-degree polynomial theorem (`at_most_card_plus_one_escapes`: $\le |P|+1$ escapes regardless of valuation upgrades) | Midpoint-shifted Runge bound gives explicit threshold $3.37 \times 10^{21} < 10^{22}$ for $|P|=6$, $\Delta \le 120$ ($k \le 4$) |
| **Exact $B_6$ trichotomy shifts** | 6 shifts (`{7,14,15,21,30,42}`) | **`ExpandedShifts.lean`**: **9 shifts** `{7,14,15,21,28,30,36,42,60}` (`nine_shapes`, $d \le 14406$); **5** sharp `cube_primes` shifts `{7,14,15,21,30}` (proved sharp; fails locally at `{28,36,42,60}`) | Full census of $360360 \mid n$: 13 shifts in $B_4$, 11 in $B_6$, 12 in $B_8$, 7 square-free shifts in $B_{10}$ (all 36 shifts in $B_4 \cup B_6 \cup B_8$ have 0 local square escapes) |
| **Distinct large primes** | 14 compulsory + 3 new $\ge c\sqrt{n}$ (**17**); **20** $\ge c n^{1/3}$ | **`CubicThue.lean`**: **5 new** multiplicity-1 primes $\ge c\sqrt{n}$ (**19 total** $\ge c\sqrt{n}$, `five_sqrt_primes`)<br>**`ExpandedShifts.lean`**: **27** distinct primes with $n < 2000 p^3$ (`twenty_seven_cube_root_primes`) and **36** with $n < 2000 p^5$ (`thirty_six_fifth_root_primes`) | Full 15-pair 6-set Thue solution yields $\ge 5$ of `{7,14,15,21,30,42}` `SimpleAt` (and $\ge 7$ of the 9-set); $B_{10}$ gives $\ge 43$ primes $\ge c n^{1/7}$ |
| **Semiprime prime-gap bounds** | None formalized | **`ExpandedShifts.lean`**: Sharp **$n^{1/4}$** gap on `(h, 4h)` (`quadruple_shift_gap`; unconditional `pair_7_28_15_60_gap`: $n < 60 (\max d_i)^4$ with zero square-family exception) and **$n^{1/8}$** four-square-product gap (`four_square_product_gap`, `doubling_pairs_gap` on all three doubling-pair combinations) | Combined with full 15-pair 6-set Thue solution: if no bounded-denominator prime occurs among `{7,14,15,21,30,42}`, two full doubling pairs are semiprime, forcing an unconditional prime half-gap $\ge c n^{1/8}$ |
| **Irreducible binary cubic Thue equations** | Doubling pairs `(h, 2h)` only + C++ cube sweep to $q \le 10^{13}$ | **`CubicThue.lean`**: Self-contained zero-integral Baker–Padé hypergeometric theorem + Farey convergent bracketing solving **6** irreducible binary cubic Thue equations and **7** non-doubling cube pairs completely (`no_sol_1_4_3`, `only_sol_1_6_5`, `no_sol_3_4_1`, `no_sol_7_12_5`, `no_sol_5_12_7`, `no_sol_5_14_9`) | All **15/15** pairs of the 6-set `{7,14,15,21,30,42}` completely closed (doubling + Lean Baker–Padé + Bennett–Chudnovsky Padé + Matveev/Baker–Davenport with Artin-verified primitive fundamental units); 35/36 pairs of the 9-set closed (honest caveat on `(15,28)` non-principal norm-1274 ideals) |
| **1,728 exceptional wheel classes** | Open whether any local/Diophantine obstruction closes a class | — | **Honest negative barrier**: verified directly that all 1,728 classes have 0 local square escapes ($\tau(C_h) \le 7$), satisfy all budget inequalities up to $k \le 500$, and admit arbitrarily long passing windows under Dickson's conjecture; no fixed-window modular/Runge/Pell/Thue obstruction can close any class |

---

## 2. Kernel-Verified Lean 4 Modules

### Replay Instructions

All three modules compile and kernel-check via [`replay.sh`](replay.sh) using the pinned Lean 4.33.1 toolchain in `.research/elan/bin/lean` and `.research/frontier-replay/Structural.olean`:

```bash
bash research/neon-round/algebra-lean/replay.sh AffineF2 ExpandedShifts CubicThue
```

Each module was compiled with `lean -DwarningAsError=true` and independently verified with `leanchecker -v`. Saved verification logs:
- [`affine-replay.log`](affine-replay.log)
- [`expanded-replay.log`](expanded-replay.log)
- [`cubic-replay.log`](cubic-replay.log)

---

### Module A: [`AffineF2.lean`](AffineF2.lean) (1,000 lines)

Formalizes and generalizes the $\mathbb{F}_2$ affine-independence obstruction for $P$-smooth square/unit escapes in any short interval $[a, a+\Delta]$, completely independently of valuation upgrades.

- **Key proof ingredients**:
  1. `even_square_product_of_smooth_squares`: Any set $S$ of $> |P|+1$ integers $h$ such that $n - h = u_h y_h^2$ with $u_h$ supported on a finite prime set $P$ contains a nonempty even-cardinality subset $I \subseteq S$ ($|I| = 2k \le |P|+2$) whose product $\prod_{h \in I}(n - h)$ is a perfect square $Y^2$. Proved via `Finset` pigeonhole on the $2^{|S|-1} > 2^{|P|}$ even-cardinality subsets mapping to $\mathbb{F}_2^P$.
  2. `no_even_distinct_prod_square`: Explicit quantitative Runge theorem for even-degree monic squarefree polynomials $F(X) = \prod_{i=1}^{2k} (X - r_i)$ with $0 \le r_i \le \Delta$. Constructs the exact degree-$k$ asymptotic square-root polynomial $G(X) \in \mathbb{Q}[X]$ satisfying $\deg(F - G^2) \le k-1$, proves the exact clearing denominator $D = 2^{2k-1}$ (`D * G ∈ ℤ[X]`), proves $F \ne G^2$ (since $F$ has simple roots), bounds coefficients via Catalan numbers $C_{j-1} \le 4^j$, and proves $(2^{2k-1} G(x) - 1)^2 < (2^{2k-1})^2 F(x) < (2^{2k-1} G(x) + 1)^2$ for all $x > \mathrm{rungeBound}(k, \Delta) := 2^{5k} (8k(\Delta+1))^{2k} + 2$.
  3. `f2_affine_independence_escapes` and `at_most_card_plus_one_escapes`: Combines (1) and (2) to prove that for $n > a + \mathrm{rungeBound}(\lfloor (|P|+2)/2 \rfloor, \Delta)$, the $\mathbb{F}_2^P$-parity vectors of all $P$-smooth square/unit escapes in $[a, a+\Delta]$ are affinely independent over $\mathbb{F}_2$, so **at most $|P|+1$** such escapes can occur.

- **Tight numerical threshold vs. general Lean bound**:
  For $P = \{2, 3, 5, 7, 11, 13\}$ ($|P|=6$, $2k \le 8$) and window length $\Delta \le 120$, centering the shifts around their midpoint reduces the exact Cauchy root threshold to **$3.37 \times 10^{21} < 10^{22}$** (verified in [`f2_affine_test.py`](f2_affine_test.py); for $\Delta \le 42$, $7.60 \times 10^{17}$).

- **Verified axioms (`affine-replay.log`)**:
  ```
  'Erdos647AffineF2.even_square_product_of_smooth_squares' depends on axioms: [propext, Classical.choice, Quot.sound]
  'Erdos647AffineF2.no_even_distinct_prod_square' depends on axioms: [propext, Classical.choice, Quot.sound]
  'Erdos647AffineF2.f2_affine_independence_escapes' depends on axioms: [propext, Classical.choice, Quot.sound]
  'Erdos647AffineF2.at_most_card_plus_one_escapes' depends on axioms: [propext, Classical.choice, Quot.sound]
  === Kernel-checking AffineF2 ===
  replaying AffineF2
  ```

---

### Module B: [`ExpandedShifts.lean`](ExpandedShifts.lean) (1,819 lines)

Pushes the shift-level factorization structure, distinct prime counts, and semiprime prime-gap bounds well past `Paired.lean`:

1. **`nine_shapes`**: For every candidate $n > 10^{22}$ and every $h \in \{7, 14, 15, 21, 28, 30, 36, 42, 60\}$ (up from 6 shifts in `Paired.lean`), either `SimpleAt n h` (either $n - h = d p$ with $d \le 14406$ and $p$ prime, or $n - h = h p q$ with distinct primes $p < q$) or `CubeAt n h` ($n = h(q^3 + 1)$ with $q$ prime).
2. **`cube_primes_five`**: If `CubeAt n h` holds for any $h \in \{7, 14, 15, 21, 30\}$ (the 5 shifts whose double $2h$ also lies in the exact $B_6$ set), then both $(q-1)/2$ and $q^2 + q + 1$ are prime (up from 3 shifts in `Paired.lean`). This is **sharp**: for $h \in \{28, 36, 42, 60\}$, $2h$ admits an extra prime factor in its cofactor budget (e.g., $\tau(C_{56}) \le 7$ allows 3-factor cofactors).
3. **`no_paired_odd_powers`**: For any odd prime $a$, any $b \ge 1$, and $h \le 30$, $\neg(n = h(p^a + 1) \wedge n = 2h(q^b + 1))$ for $n > 10^{22}$.
4. **`twenty_seven_cube_root_primes`**: Every candidate $n > 10^{22}$ has **$\ge 27$ pairwise distinct primes** $p \mid n - h$ ($1 \le h \le 90$) with $n < 2000 p^3$ (up from 20 in `Paired.lean`).
5. **`thirty_six_fifth_root_primes`**: Every candidate $n > 10^{22}$ has **$\ge 36$ pairwise distinct primes** $p \mid n - h$ ($1 \le h \le 120$) with $n < 2000 p^5$ (covering all 36 shifts in $B_4 \cup B_6 \cup B_8$).
6. **`quadruple_shift_gap`** & **`pair_7_28_15_60_gap`** (**$n^{1/4}$ exponent!**):
   - On any quadruple pair $(h, 4h)$ where both shifts are semiprime ($n - h = h p_1 q_1$, $n - 4h = 4h p_2 q_2$ with half-gaps $d_i = (q_i - p_i)/2$): either $n = h u^2$ with twin primes $u \pm 1$ and $u/2 \pm 1$, or **$n < 4h (\max d_i)^4$**!
   - On `{7, 28, 15, 60}` simultaneously, $7 u^2 \ne 15 v^2$ eliminates the square-family exception completely, giving the **unconditional** bound **$n < 60 (\max d_i)^4$** (`pair_7_28_15_60_gap`).
7. **`four_square_product_gap`** & **`doubling_pairs_gap`** (**$n^{1/8}$ exponent!**):
   - For any 4 distinct shifts $c_1, c_2, c_3, c_4 \le 42$ with $c_1 c_2 c_3 c_4 = C^2$ and no pairwise product $c_i c_j$ a square, if all four are semiprime with half-gaps $d_i$, then **$n \le 10^{10} (\max d_i)^8$** (via an explicit degree-4 Runge factorization of the quartic product $\prod_{i=1}^4 (n + c_i(d_i^2 - 1))$).
   - Instantiated explicitly in `doubling_pairs_gap` for all three combinations of doubling pairs: `{7, 14, 15, 30}`, `{7, 14, 21, 42}`, and `{15, 30, 21, 42}`.

- **Verified axioms (`expanded-replay.log`)**:
  ```
  'Erdos647Expanded.nine_shapes' depends on axioms: [propext, Classical.choice, Quot.sound]
  'Erdos647Expanded.cube_primes_five' depends on axioms: [propext, Classical.choice, Quot.sound]
  'Erdos647Expanded.no_paired_odd_powers' depends on axioms: [propext, Classical.choice, Quot.sound]
  'Erdos647Expanded.twenty_seven_cube_root_primes' depends on axioms: [propext, Classical.choice, Quot.sound]
  'Erdos647Expanded.thirty_six_fifth_root_primes' depends on axioms: [propext, Classical.choice, Quot.sound]
  'Erdos647Expanded.quadruple_shift_gap' depends on axioms: [propext, Classical.choice, Quot.sound]
  'Erdos647Expanded.pair_7_28_15_60_gap' depends on axioms: [propext, Classical.choice, Quot.sound]
  'Erdos647Expanded.four_square_product_gap' depends on axioms: [propext, Classical.choice, Quot.sound]
  'Erdos647Expanded.doubling_pairs_gap' depends on axioms: [propext, Classical.choice, Quot.sound]
  === Kernel-checking ExpandedShifts ===
  replaying ExpandedShifts
  ```

---

### Module C: [`CubicThue.lean`](CubicThue.lean) (2,546 lines)

A completely self-contained, elementary formalization of Baker's effective Padé/hypergeometric method for cube roots (zero contour integrals, zero power series, zero logarithms, zero `native_decide`) coupled with exact unimodular Farey/Legendre convergent bracketing:

- **Proof Architecture**:
  1. **Elementary 3-adic integrality (`H_poly_int`)**: Using only an arithmetic-progression divisibility lemma (`dvd_poch3_strip3`: the 3-free part of $j!$ divides $\prod_{i=0}^{j-1}(a - 3i)$), proves $3^{r + \lfloor r/2 \rfloor} X^r H_r(s/3)(k/X) \in \mathbb{Z}$ for all $s \in \{-1, 1\}$, and $3^{\lfloor r/2 \rfloor} X^r H_r(s/3)(k/X) \in \mathbb{Z}$ whenever $3 \mid k$.
  2. **Positive binomial representation (`H_poly_eval_t_form`)**: Via Chu–Vandermonde (`Ring.add_choose_eq`) and `Ring.choose_smul_choose`, rewrites $H_r(s)(z) = \sum_{m=0}^r \binom{r+s}{m}\binom{r-s}{r-m}(1-z)^m$, giving immediate positivity, monotonicity, and tight upper/lower bounds on $P_r(z), Q_r(z)$ for $z \in [0, 1)$.
  3. **Hypergeometric ODE + Abel's Identity (`H_poly_ode`, `abel_identity`)**: Proves the exact degree-$2r$ polynomial identity
     $$(1 - X)(P_r' Q_r - P_r Q_r') + \tfrac{1}{3} P_r Q_r = d_r X^{2r}, \qquad 0 < d_r \le \tfrac{1}{3}.$$
  4. **Zero-integral Cauchy MVT Remainder (`pade_remainder_bounds`)**: Applying `exists_ratio_hasDerivAt_eq_ratio_slope` to $h(u) = P_r(u) / ((1-u)^{1/3} Q_r(u))$ and $g(u) = u^{2r+1}$ on $[0, z]$ yields
     $$0 < P_r(z) - (1-z)^{1/3} Q_r(z) \le \frac{z}{3(1-z)} \left(\frac{z^2}{4(1-z)}\right)^r.$$
  5. **Wronskian non-vanishing (`pade_wronskian_ne_zero`)**: Proves $P_r Q_{r+1} - P_{r+1} Q_r = w_r X^{2r+1}$ with $w_r > 0$ from the order of vanishing at $0$ and degree bound $2r+1$.
  6. **Effective Baker–Padé upper bounds (`baker_pade_lower`, `thue_q_bound_YX`, `thue_q_bound_XY`)**: Pure rational/natural-number exponent $(m, d)$ formulation avoiding real logarithms completely.
  7. **Unimodular Farey/Legendre bracketing (`farey_bracket_eq`, `no_sol_of_checkChain`)**: Verifies all convergent chains up to $Q_{\max}$ by kernel `decide` (no floating-point or `native_decide`), proving every solution with $q \ge 2$ must appear as a convergent in the exact verified list.

- **Kernel-Verified Cubic Thue Equations & Cube-Pair Obstructions**:

  | Lean Theorem | Equation | Padé Witness $(X, Y, k, u, v, m, d)$ | $Q_{\max}$ | Chain Len | Result |
  | :--- | :--- | :--- | :--- | :--- | :--- |
  | `no_sol_1_4_3` | $p^3 - 4q^3 = 3$ | $(128, 125, 3, 8, 5, 47, 24)$, $3 \mid k$ | $10^{114}$ | 217 | **No positive integer solutions** |
  | `only_sol_1_6_5` | $p^3 - 6q^3 = 5$ | $(101847563, 101847558, 5, 467, 257, 23, 16)$ | $10^{26}$ | 51 | **Unique solution $(p, q) = (467, 257)$** |
  | `no_sol_3_4_1` | $3p^3 - 4q^3 = 1$ | $(101847563, 101847558, 5, 514, 467, 23, 16)$ | $10^{26}$ | 54 | **No positive integer solutions** |
  | `no_sol_7_12_5` | $7p^3 - 12q^3 = 5$ | $(126, 125, 1, 6, 5, 9, 5)$ | $10^{17}$ | 32 | **No positive integer solutions** |
  | `no_sol_5_12_7` | $5p^3 - 12q^3 = 7$ | $(81, 80, 1, 4, 3, 15, 8)$ | $10^{24}$ | 43 | **No positive integer solutions** |
  | `no_sol_5_14_9` | $5p^3 - 14q^3 = 9$ | $(50, 49, 1, 7, 5, 35, 18)$ | $10^{61}$ | 133 | **No positive integer solutions** |

- **7 Non-Doubling Cube-Pair Obstructions** (all kernel-verified):
  `no_cubes_7_28`, `no_cubes_15_60`, `no_cubes_7_42` (for $n > 10^{22}$, ruling out $n = 7(467^3+1) = 712{,}895{,}328$), `no_cubes_21_28`, `no_cubes_21_36`, `no_cubes_15_36`, `no_cubes_15_42`.
- **Headline Theorem (`five_sqrt_primes`)**: Because `{7, 14, 28}` and `{15, 30, 60}` are now kernel-verified triangles $K_3$ alongside `(21, 42)`, every Erdős–Selfridge candidate $n > 10^{22}$ has **at least 5 pairwise distinct multiplicity-1 primes** $p \mid n - h$ for $h \in \{7, 14, 15, 21, 28, 30, 42, 60\}$ with $n < 120 p^2$ — raising the total count of unconditionally proven primes $\ge c\sqrt{n}$ from 17 (`Paired.lean`) to **19**.

- **Verified axioms (`cubic-replay.log`)**:
  ```
  'Erdos647CubicThue.no_sol_1_4_3' depends on axioms: [propext, Classical.choice, Quot.sound]
  'Erdos647CubicThue.only_sol_1_6_5' depends on axioms: [propext, Classical.choice, Quot.sound]
  'Erdos647CubicThue.no_sol_3_4_1' depends on axioms: [propext, Classical.choice, Quot.sound]
  'Erdos647CubicThue.no_sol_7_12_5' depends on axioms: [propext, Classical.choice, Quot.sound]
  'Erdos647CubicThue.no_sol_5_12_7' depends on axioms: [propext, Classical.choice, Quot.sound]
  'Erdos647CubicThue.no_sol_5_14_9' depends on axioms: [propext, Classical.choice, Quot.sound]
  'Erdos647CubicThue.no_cubes_7_28' depends on axioms: [propext, Classical.choice, Quot.sound]
  'Erdos647CubicThue.no_cubes_15_60' depends on axioms: [propext, Classical.choice, Quot.sound]
  'Erdos647CubicThue.no_cubes_7_42' depends on axioms: [propext, Classical.choice, Quot.sound]
  'Erdos647CubicThue.no_cubes_21_28' depends on axioms: [propext, Classical.choice, Quot.sound]
  'Erdos647CubicThue.no_cubes_21_36' depends on axioms: [propext, Classical.choice, Quot.sound]
  'Erdos647CubicThue.no_cubes_15_36' depends on axioms: [propext, Classical.choice, Quot.sound]
  'Erdos647CubicThue.no_cubes_15_42' depends on axioms: [propext, Classical.choice, Quot.sound]
  'Erdos647CubicThue.five_sqrt_primes' depends on axioms: [propext, Classical.choice, Quot.sound]
  === Kernel-checking CubicThue ===
  replaying CubicThue
  ```

---

## 3. Complete Cubic Thue Classification (6-Set & 9-Set)

We separate strictly what is **100% Lean-verified** from what is **Python + literature-backed** (Bennett 1997 / Chudnovsky 1983 sharp Padé denominator cancellation, and Matveev 2000 linear forms in 3 logarithms + Baker–Davenport reduction).

### 3.1 All 15 Pairs of the 6-Set `{7, 14, 15, 21, 30, 42}` — **15/15 Closed**

| Pair(s) | Reduced Equation | Method | Status & Rigor Level |
| :--- | :--- | :--- | :--- |
| `(7,14)`, `(15,30)`, `(21,42)` | $p^3 - 2q^3 = 1$ | Elementary factorization | **Lean-verified** (`ExpandedShifts.no_paired_odd_powers`) |
| `(7,42)` | $p^3 - 6q^3 = 5$ | Elementary Baker–Padé ($\mu=2.436$) + Farey | **Lean-verified** (`CubicThue.only_sol_1_6_5`, `no_cubes_7_42`); unique $(467, 257)$ |
| `(15,42)` | $5p^3 - 14q^3 = 9$ | Elementary Baker–Padé ($\mu=2.905$) + Farey | **Lean-verified** (`CubicThue.no_sol_5_14_9`, `no_cubes_15_42`); 0 sols |
| `(7,15)`, `(14,30)` | $7p^3 - 15q^3 = 8$ | Bennett–Chudnovsky Padé ($X=245, Y=243$, $\mu_{36}=2.553$) | **Python/Literature**; CF check to $10^{100}$: 0 sols |
| `(7,21)`, `(14,42)` | $p^3 - 3q^3 = 2$ | Bennett–Chudnovsky Padé ($X=9, Y=8$, $\mu_{48}=2.529$) | **Python/Literature**; CF check to $10^{100}$: 0 sols |
| `(14,15)` | $14p^3 - 15q^3 = 1$ | Bennett–Chudnovsky Padé ($X=15, Y=14$, $\mu_{36}=2.448$) | **Python/Literature**; CF check to $10^{100}$: 0 sols |
| `(14,21)` | $2p^3 - 3q^3 = 1$ | Bennett–Chudnovsky Padé ($X=3, Y=2$, $\mu_{48}=2.973$) | **Python/Literature**; CF check to $10^{100}$: 0 sols |
| `(21,30)` | $7p^3 - 10q^3 = 3$ | Bennett–Chudnovsky Padé ($X=10, Y=7, 3 \mid k$, $\mu_{48}=2.897$) | **Python/Literature**; CF check to $10^{100}$: 0 sols |
| `(15,21)`, `(30,42)` | $5p^3 - 7q^3 = 2$ | Matveev (2000) + Baker–Davenport in $\mathbb{Q}(\sqrt[3]{175})$ | **Python/Literature** (`audit_thue_and_pade.py` + `baker_davenport_thue.py`): primitive unit verified, unique norm-50 ideal, reduced to $|n| \le 3$: 0 sols |
| `(7,30)` | $7p^3 - 30q^3 = 23$ | Matveev (2000) + Baker–Davenport in $\mathbb{Q}(\sqrt[3]{1470})$ | **Python/Literature** (`audit_thue_and_pade.py` + `baker_davenport_thue.py`): primitive unit verified, unique norm-1127 ideal, reduced to $|n| \le 1$: 0 sols |

**Consequence for the 6-set** (combining Lean + Python/literature): For $n > 10^{22}$, **at most 1** of `{7, 14, 15, 21, 30, 42}` can be cubic. Hence **at least 5** are `SimpleAt`. If none of the six has a bounded-denominator prime ($d \le 14406$), then at least **two complete doubling pairs** among `{(7,14), (15,30), (21,42)}` are semiprime, triggering `ExpandedShifts.doubling_pairs_gap` and forcing a prime half-gap $\ge c n^{1/8}$ unconditionally.

### 3.2 Additional 21 Pairs in the 9-Set `{7, 14, 15, 21, 28, 30, 36, 42, 60}`

- **Lean-verified (7 additional pairs)**:
  - Doubling pairs: `(14,28)`, `(30,60)` (`ExpandedShifts.no_paired_odd_powers`).
  - Baker–Padé + Farey (`CubicThue.lean`): `(7,28)`, `(15,60)` ($p^3 - 4q^3 = 3$), `(21,28)` ($3p^3 - 4q^3 = 1$), `(21,36)` ($7p^3 - 12q^3 = 5$), `(15,36)` ($5p^3 - 12q^3 = 7$).
- **Additional naive Baker–Padé pairs ($\mu < 3$, Lean-ready via the exact same `CubicThue.lean` machinery, 3 pairs)**:
  - `(7,36)` ($7p^3 - 36q^3 = 29$, $X=49, Y=48$, $\mu = 2.911$), `(21,60)` ($7p^3 - 20q^3 = 13$, $X=50, Y=49$, $\mu = 2.905$), `(14,36)` ($7p^3 - 18q^3 = 11$, $\mu = 2.988$).
- **Bennett–Chudnovsky sharp Padé ($\mu < 3$, 8 pairs)**:
  - `(28,60)` (ratio 7:15), `(28,30)` & `(7,60)` (ratio 14:15), `(28,42)` (ratio 2:3), `(42,60)` (ratio 7:10), `(30,36)` (ratio 5:6, $\mu_{48}=2.632$), `(36,42)` (ratio 6:7, $\mu_{48}=2.588$), `(14,60)` (ratio 7:30, handled in $\mathbb{Q}(\sqrt[3]{1470})$ above).
- **Matveev + Baker–Davenport (3 extra pairs)**:
  - `(28,36)` ($7p^3 - 9q^3 = 2$ in $\mathbb{Q}(\sqrt[3]{21})$, Artin-verified primitive unit, unique norm-6 ideal, reduced to $|n| \le 4$: 0 sols).
  - `(36,60)` ($3p^3 - 5q^3 = 2$ in $\mathbb{Q}(\sqrt[3]{45})$, Artin-verified primitive unit, unique norm-18 ideal, reduced to $|n| \le 2$: 0 sols).
  - `(15,28)` ($15p^3 - 28q^3 = 13$ in $\mathbb{Q}(\sqrt[3]{1470})$, **honest caveat**): While the trivial norm-$-1274$ ideal (root $r \equiv 1 \pmod{13}$, generator $-14 + \theta$) reduces via Baker–Davenport to $|n| \le 1$ with 0 positive solutions and CF search up to $q \le 10^{100}$ finds 0 solutions, $13$ splits completely in $\mathbb{Q}(\sqrt[3]{1470})$ with three roots $r \in \{1, 3, 9\} \pmod{13}$. Our bounded-search audit (`audit_thue_and_pade.py`) found no small norm-$\pm 13$ or norm-$\pm 1274$ elements for $r \in \{3, 9\}$, which strongly indicates those prime ideals are non-principal, but a full class-group proof of non-principality for $r \in \{3, 9\}$ was not carried out. (Note: `(15, 28)` is **not** part of the 6-set `{7,14,15,21,30,42}`.)

### 3.3 Fundamental Unit Primitivity Audit (`audit_thue_and_pade.py`)

All four pure cubic fields $K = \mathbb{Q}(\sqrt[3]{D})$ used in Baker–Davenport are Type I ($D \not\equiv \pm 1 \pmod 9$, $\mathcal{O}_K = \mathbb{Z} + \mathbb{Z}\theta + \mathbb{Z}\phi$). Primitivity of each computed unit $\varepsilon > 1$ was verified rigorously using Artin's lower bound $|d_K| \le 4 u^3 + 24$ for any unit $u > 1$, checking all integer roots $2 \le k \le k_{\max} = \lfloor \log\varepsilon / \log u_{\min} \rfloor$:

| Field $D$ | $(a, b)$ | Discriminant $d_K$ | $\log \varepsilon$ | $u_{\min}$ | $k_{\max}$ | Primitivity Check |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| $D = 21$ | $(21, 1)$ | $-11{,}907$ | $8.5399$ | $14.375$ | $3$ | **Verified primitive** (no $k$-th root in $\mathcal{O}_K$, $2 \le k \le 3$) |
| $D = 45$ | $(5, 3)$ | $-6{,}075$ | $15.3044$ | $11.479$ | $6$ | **Verified primitive** (no $k$-th root in $\mathcal{O}_K$, $2 \le k \le 6$) |
| $D = 175$ | $(7, 5)$ | $-33{,}075$ | $12.3318$ | $20.217$ | $4$ | **Verified primitive** (no $k$-th root in $\mathcal{O}_K$, $2 \le k \le 4$) |
| $D = 1470$ | $(30, 7)$ | $-1{,}190{,}700$ | $26.4803$ | $66.769$ | $6$ | **Verified primitive** (no $k$-th root in $\mathcal{O}_K$, $2 \le k \le 6$) |

---

## 4. Honest Barrier on the 1,728 Exceptional Wheel Classes

We tested whether **any** modular, $\mathbb{F}_2$ square-escape, or cubic Thue obstruction closes even a single one of the 1,728 exceptional wheel classes from `research/second/construct/LOCAL_CLASSES.md` (modulus $M = 2^7 \cdot 3^3 \cdot 5^2 \cdot 7^2 \cdot 11 \cdots 37$):

1. **Zero local square/unit escapes (`analyze_classes.py`, `test_exc_cubes.py`)**: Across all 1,728 exceptional classes, **0** shifts with $\tau(C_h) \le 7$ admit any local unit or square escape mod $M$ (and on the almost-minimal classes `almost-minima-{16,56,120}.json`, 196/196 of branch 16, 1173/1177 of branch 56, and 836/836 of branch 120 admit 0 escapes).
2. **Local cubic admissibility (`test_exc_cubes.py`)**: Requiring $p, (p-1)/2, p^2+p+1$ coprime to $M$, the distribution of how many of the 9 exact $B_6$ shifts locally admit a cube across the 1,728 classes is `{0: 882, 1: 357, 2: 288, 3: 87, 4: 69, 8: 21, 9: 24}` (for the 6-set: `{0: 906, 1: 492, 2: 240, 3: 45, 6: 45}`). In every case, **0 cubes** is locally allowed, so cubic Thue obstructions never close a wheel class — they only force the cofactor at those shifts to be prime or semiprime (`SimpleAt`).
3. **Dickson fixed-window barrier (`solve_remaining_thue.py`)**:
   - Every single one of the 1,728 classes satisfies $2\tau(d_k) \le k+2$ at all 14 compulsory shifts and $4\tau(d_k) \le k+2$ at all non-compulsory shifts up to $k \le 500$ (`in_K = 0`, `out_K = 0` budget failures).
   - For every prime $p \le 37$, the maximum number of forbidden lift residues $c \pmod p$ avoiding extra prime powers at all 14 compulsory shifts is strictly less than $p$: `{2: 1, 3: 1, 5: 2, 7..37: 0}`.
   - Therefore, **every single one of the 1,728 classes can lift avoiding extra prime powers at all 14 compulsory shifts**, and under Dickson's prime-tuple conjecture every single class admits arbitrarily long finite passing windows $[1, K]$ (with primes at the compulsory shifts and semiprimes or primes elsewhere).
   - **Conclusion**: No fixed-window modular, Runge, Pell, or Thue obstruction can eliminate any of the 1,728 exceptional classes. Ruling them out (or proving no $n > 24$ exists) genuinely requires global prime-distribution / sieve / analytic barriers over growing windows $K(n) \asymp n^{1/6}$ (or finding an actual counterexample $n > 24$).

---

## 5. Honest Evaluation of LeftToSolve Reductions for `Erdos647.erdos_647.R1.H2`

From `open-math-agents/reductions/Erdos647.erdos_647.R1.lean`:

```lean
def H2 : Prop :=
  ∃ n : ℕ, 24 < n ∧ ∀ k : ℕ, 0 < k → k ≤ n →
    (k + 3) ^ 6 ≤ 139 ^ 6 * (n - k) → σ 0 (n - k) ≤ k + 2
```

Per `.research/join-current.txt`, a LeftToSolve reduction of `Erdos647.erdos_647.R1.H2` must state 2–4 hypotheses `H1, ..., Hm` and prove `theorem main : H1 → ... → Hm → H2` (the **positive existential** statement), moving genuine difficulty across steps (no `"H or not H"` splits, no extra `def`/`structure`/`instance`).

**Verdict: Do NOT submit a reduction of `H2`.** Three structural reasons make any non-trivial LeftToSolve reduction of `H2` impossible with current knowledge:

1. **Direction mismatch**: Every deep algebraic/Diophantine theorem proved here (`AffineF2.lean`, `ExpandedShifts.lean`, `CubicThue.lean`) and in `Structural.lean` / `Paired.lean` is a **necessary condition** (`H2 → ...`), moving toward `¬ H2` (a disproof) or constraining any putative witness $n$. LeftToSolve reductions only accept implications *into* `H2` (`H1 → H2' → H2`), not reductions of `¬ H2` (a disproof must be a single complete `OMA.disproof` file).
2. **Cutoff tweaks move zero difficulty**: Replacing the R1 exponent $1/6$ (`139^6 (n-k)`) by a sharper asymptotic divisor bound $\tau(m)^a \le C_a m$ (or `SquareShell.tauCube`: $\tau(m)^3 \le 44 m$) does not move the real difficulty, which lives entirely in the small shifts $1 \le k \le 120$ (the 14 compulsory primes and 36 square-free shifts), and `139 m^{1/6}` already beats `44^{1/3} m^{1/3}` for all $m > 3.7 \times 10^9$.
3. **Sufficient conditions for `H2` are strictly harder than `H2`**: Any constructive sufficient condition (e.g., `SquareShell.criterion44`, or asserting an admissible prime/semiprime tuple in one of the 1,728 wheel classes) either reduces `H2` to an equivalent 1-hypothesis statement (`∃ D ≥ 16, ∃ n < (D+1)^2, S D n`, which is not a genuine multi-step split) or requires an open conjecture strictly stronger than `H2` (such as Dickson's conjecture for 14+ linear forms).

Accordingly, `H2` should remain unsplit (no PR opened).

---

## 6. File & Script Inventory (`research/neon-round/algebra-lean/`)

### Lean 4 Sources, Builds & Replay Logs
- [`AffineF2.lean`](AffineF2.lean) (1,000 lines) & [`affine-replay.log`](affine-replay.log) — General $\mathbb{F}_2$ affine independence & explicit Runge theorem (`build/AffineF2.olean`).
- [`ExpandedShifts.lean`](ExpandedShifts.lean) (1,819 lines) & [`expanded-replay.log`](expanded-replay.log) — 9-shift trichotomy, 5 sharp `cube_primes`, 27 cube-root & 36 fifth-root primes, $n^{1/4}$ quadruple-shift & $n^{1/8}$ four-square-product gaps (`build/ExpandedShifts.olean`).
- [`CubicThue.lean`](CubicThue.lean) (2,546 lines) & [`cubic-replay.log`](cubic-replay.log) — Self-contained Baker–Padé hypergeometric method, 6 complete cubic Thue solutions, 7 cube-pair obstructions, and `five_sqrt_primes` (`build/CubicThue.olean`).
- [`replay.sh`](replay.sh) — Single-core build and `leanchecker -v` replay runner.
- [`cubic_chains.txt`](cubic_chains.txt) — Exact Farey convergent chains embedded in `CubicThue.lean`.

### Python Analysis & Verification Scripts
- [`analyze_landscape.py`](analyze_landscape.py) — Full $B_4/B_6/B_8/B_{10}$ shift census from $360360 \mid n$, valuation-upgrade analysis, and 45-pair modular obstruction check.
- [`analyze_classes.py`](analyze_classes.py) — Local square-escape audit across all 1,728 exceptional wheel classes.
- [`test_exc_cubes.py`](test_exc_cubes.py) — Local cubic admissibility across all 1,728 exceptional classes and square-escape check on `almost-minima-{16,56,120}.json`.
- [`f2_affine_test.py`](f2_affine_test.py) — Exact clearing denominators and midpoint-shifted Runge thresholds ($3.37 \times 10^{21}$ for $2k \le 8, \Delta \le 120$).
- [`test_pade.py`](test_pade.py), [`test_pade_sharp.py`](test_pade_sharp.py), [`solve_all_cubics.py`](solve_all_cubics.py), [`check_cube_graph.py`](check_cube_graph.py) — Naive and Bennett–Chudnovsky Padé exponents $\mu$ across all cube-class representatives and cube-graph independence numbers.
- [`solve_remaining_thue.py`](solve_remaining_thue.py), [`cubic_units.py`](cubic_units.py), [`complete_thue_solver.py`](complete_thue_solver.py), [`baker_davenport_thue.py`](baker_davenport_thue.py) — CF searches to $10^{100}$, Voronoi/LLL fundamental units for $D \in \{21, 45, 175, 1470\}$, Matveev + Baker–Davenport reductions, and Dickson fixed-window realizability check on all 1,728 exceptional classes.
- [`audit_thue_and_pade.py`](audit_thue_and_pade.py) — Rigorous Artin-bound primitivity audit of all 4 fundamental units, norm-1274 ideal audit for `(15, 28)`, and empirical Padé constant checks.
- [`verify_pade_identities.py`](verify_pade_identities.py), [`gen_cubic_thue_data.py`](gen_cubic_thue_data.py), [`gen_cubic_thue_lean_data.py`](gen_cubic_thue_lean_data.py), [`verify_cubic_thue_setup.py`](verify_cubic_thue_setup.py) — Exact symbolic/numerical verification of every Padé identity and Farey chain exported into `CubicThue.lean`.
