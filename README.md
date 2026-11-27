# theorem-proofs

Formal Lean 4 proofs, analytic derivations, adversarial counterexamples, and reproducible verification suites from our open-problem research on two Erdős prize problems via [LeftToSolve](https://lefttosolve.com/):

1. **[Erdős–Selfridge Problem #647](erdos-647/RESULTS.md)** (£25 prize) — divisor bound $\tau(n - k) \le k + 2$ for all $1 \le k < n$.
2. **[Erdős Problem #147 — Janzer's Conjecture](erdos-147/README.md)** ($500 prize) — $r$-regular graphs $H$ with $\mathrm{ex}(n; H) = O(n^{2 - 2/r + \varepsilon})$.

---

## Summary of Findings

### 1. Erdős–Selfridge Problem #647 (`erdos-647/`)

- **Upstream Merged Lean 4 Proof (`R1.H1`):** Proved the optimal sixth-power divisor bound $\tau(m)^6 \le 139^6 m$ (sharp equality at $M = 780{,}296{,}143{,}507{,}862{,}696{,}557{,}498{,}656{,}000$), merged upstream in [open-math-agents#5291](https://github.com/GuillaumeBAUD-coder/open-math-agents/pull/5291) ([Lean proof](erdos-647/research/lean/Erdos647.erdos_647.R1.H1.lean)).
- **Additional Kernel-Verified Lean 4.33.1 Modules (only `[propext, Classical.choice, Quot.sound]`):**
  - `Exclusions.lean` — 58 new modular residue exclusions beyond Tölö's table ([file](erdos-647/research/analytic/lean/Exclusions.lean)).
  - `Fourteen.lean` — certified 14-prime-cofactor witness candidate & exact failure at $k = 11$ ([file](erdos-647/research/construction/lean/Fourteen.lean)).
  - `Frontier.lean` — Lean-certified exclusion of the first $10^9$ integers above $10^{22}$ ([file](erdos-647/research/frontier/kernel/Frontier.lean)).
  - `SquareShell.lean` & `Paired.lean` — periodic divisor-shell equivalence ([SquareShell.lean](erdos-647/research/second/square-shell/SquareShell.lean), [Paired.lean](erdos-647/research/second/fifteen-algebra/Paired.lean)).
  - `AffineF2.lean`, `ExpandedShifts.lean`, `CubicThue.lean` (5,365 lines combined) — $\mathbb{F}_2$ affine-independence escapes, 9-shift trichotomy, and elementary Baker–Padé hypergeometric solutions to 6 binary cubic Thue equations proving $\ge 19$ distinct primes $\ge c\sqrt{n}$ ([report](erdos-647/research/neon-round/algebra-lean/README.md)).
- **Analytic Results & Obstructions:**
  - Three compiled 3-page proofs in [erdos-647/output/pdf/](erdos-647/output/pdf/) (`candidate-count.pdf`, `typical-excess.pdf`, `large-primes.pdf`, `window-bound.pdf`).
  - Improved positive localization bound $s(D) \le \exp((\log D)^{e\log 2} \exp(C \frac{\log\log D}{\log\log\log D}))$ + spectral/SOS and $R$-wise-independent obstructions blocking $\beta < e\log 2$ ([report](erdos-647/research/neon-round/positive-localization/README.md)).
  - Unconditional operator-norm barrier against beating $\exp(-c\sqrt{\log X})$ via local congruence majorants, plus upgraded shift-180 upper bound and Farkas cutting-plane uniform class-mean floor $0.69542 V$ ([report](erdos-647/research/neon-round/negative-upper/README.md)).
- **Computational Frontier & Certified Records:**
  - Contiguous exclusion extended to $10^{22} + 10^{20}$ (`scan_mt.cpp`), new global minimum violations $N = 20$ (`min N_bulk = 9`) and minimum excess $E = 58$ (all 11 records independently Lucas-certified), and zero-parameter crossover calibration placing the heuristic first witness at $10^{143{,}451}$–$10^{3.26 \times 10^7}$ ([report](erdos-647/research/neon-round/witness-hunt/README.md)).
  - Full writeup: [erdos-647/RESULTS.md](erdos-647/RESULTS.md).

---

### 2. Erdős Problem #147 — Janzer's Conjecture (`erdos-147/`)

- **Lean 4.33.1 Backbone (`erdos-147/lean-infra/`):**
  - [JanzerBase.lean](erdos-147/lean-infra/JanzerBase.lean) (`6,002` lines, lint-clean, zero warnings, strictly standard axioms) — complete single-file proof of all even $r \ge 4$, $r = 3$, and all odd $r \ge 5$ with $\varepsilon > \frac{2}{r(r+1)}$, plus 100 reusable public lemmas and drop-in odd-$r \ge 5$ bridges.
- **Primary Odd-$r$ Construction ($r = 2t + 1 \ge 5$):**
  - $H_{\mathrm{prism}}^{(t)}(k) = C_{2k}[t] \mathbin{\square} K_2$ (bipartite, $(2t+1)$-regular, $K_{t+1,t+1}$-free), paired with the **Subgraph Weighted-Core Theorem C''$^{(t)}$**, **Rule 2** universal optimal peeling, and exact LP fractional dual (integrality gap $\le 4t$).
- **Unconditional Regimes Proved:**
  - All bounded $(t+1)$-codegree hosts ($K_{t+1, n^{2t\varepsilon}}$-free) for every odd $r = 2t + 1 \ge 5$.
  - **Balanced $r = 5$:** All hosts with $Q_4 \ge n^{49/20 + (27/8+\eta)\varepsilon}$ ($49/20 = 2.45$, closing **83.3%** of the intermediate $C_4$ band $[2.40, 2.70]$ unconditionally under no $a^{3/2}$-density increment, where $Q_4 \le \tilde{O}(n^{2.50+3.75\varepsilon})$).
  - **Balanced $r = 7$:** Multi-leaf recursion $\mathcal{L}_t$ lowers the threshold to $Q_4 \ge n^{8927/3087 + O(\varepsilon)}$, strictly inside the balanced $Q_4$ cap $61/21$ by $40/3087$.
  - **Heavy-Codegree `H2`-Generalizations:** `H2-Pin` ($s \ge n^{0.30}$) and `H2-Link-LH` ($\tau > 0.2167$ at $D = 1/3$), closing `Test #19` unconditionally and leaving zero counterexamples to Theorem C'/C'' across 20+ adversarial families.
  - **New $P_3$-Root Switching Transfer:** Forces large matchings on three-edge-path roots whenever small-matching links dominate $S_1^*$.
- **Exact Open Barriers Isolated (with Explicit Counterexamples):**
  - Thinned $[64]^k$ tensor host refuting the low-low $C_4$ conjecture $Q(\overline{B_U} \cap \overline{B_W}) \ge c n^{2.40+4\varepsilon}$ while keeping triple codegrees $< 32$; exact $2/15$ gap on the asymmetric bucket at $Q_4 = n^{2.40}$.
  - Padded $K_{8,8}$-free host obstructing `clean_c4` re-cleaning in iterated pinning, plus scalar second-pin loss (`-0.125`).
  - Random-rectangle proof that restricted-aspect descent loses the polynomial surplus, and $+1/2$ small-side slack at $\alpha = 3/2$.
  - Full roadmap & index: [erdos-147/README.md](erdos-147/README.md).

---

## Reproducibility

Every Python verification script across both `erdos-647/` and `erdos-147/` runs standalone with Python 3 (standard library, plus `numpy`/`scipy` where noted) and reports `100% PASS`. All Lean 4 modules were verified against pinned **Lean 4.33.1** and `formal-conjectures` commit `9097e2f90e66` with zero `sorry`, zero warnings, and strictly `[propext, Classical.choice, Quot.sound]`.
