# Erdős Problem #147 — Janzer's Conjecture (Odd $r = 2t + 1 \ge 5$)

**Target Statement (`Erdos147.erdos_147.variants.janzer_conjecture`, $500 prize):**
For every integer $r \ge 3$ and $\varepsilon > 0$, there exists a nonempty $r$-regular graph $H$ such that $\mathrm{ex}(n; H) = O(n^{2 - 2/r + \varepsilon})$.

All even $r \ge 4$, $r = 3$, and all odd $r \ge 5$ with $\varepsilon > \frac{2}{r(r+1)}$ are completely proved and kernel-verified in Lean 4.33.1 inside [lean-infra/JanzerBase.lean](lean-infra/JanzerBase.lean). The open frontier is odd $r = 2t + 1 \ge 5$ with $\varepsilon \le \frac{2}{r(r+1)}$ (step `R1.H3`).

---

## Directory Map

### Lean 4 Infrastructure (`lean-infra/`)
- [lean-infra/JanzerBase.lean](lean-infra/JanzerBase.lean) — 6,002-line standalone Lean 4.33.1 backbone (`58%` of LeftToSolve's 512 KiB limit, zero warnings, strictly `[propext, Classical.choice, Quot.sound]`), proving `case_even`, `case_three`, `odd_degree_of_even_degree`, 100 public API lemmas, and four drop-in odd-$r \ge 5$ bridges.
- [lean-infra/README.md](lean-infra/README.md), [lean-infra/check_local.sh](lean-infra/check_local.sh), [lean-infra/build_olean.sh](lean-infra/build_olean.sh), [lean-infra/lean_fast.sh](lean-infra/lean_fast.sh), [lean-infra/assemble_submission.py](lean-infra/assemble_submission.py).

### Round 1 — Architecture Discovery & Crucible (`round1/`)
- **[round1/general-odd/](round1/general-odd/README.md)** ([check_exponents.py](round1/general-odd/check_exponents.py)) — Discovers the symmetric prism witness $H_{\mathrm{prism}}^{(t)}(\ell) = C_{2\ell}[t] \mathbin{\square} K_2$ for all odd $r = 2t + 1 \ge 5$, proves Regimes 1 (bounded $(t+1)$-codegrees) & 2 (high $Q_4$), and constructs adversarial `Test #19` ($\bigcup NG(p, 20)$).
- **[round1/r5-crucible/](round1/r5-crucible/README.md)** ([verify_r5.py](round1/r5-crucible/verify_r5.py)) — Proves No-$C_{2m}[3]$ Obstruction, Weighted-Core Theorem C'$^{(t)}$, $a^{3/2}$-density-increment descent & `#K_{3,2}` bound, link-graph identity, dual $Q_3$-free witness $H^{(5)}_{k,\ell}$, 12-family adversarial stress test, and exact `0.00000` linear polytope wall.
- **[round1/alternative-routes/](round1/alternative-routes/README.md)** ([explore_constructions.py](round1/alternative-routes/explore_constructions.py), [test_deep_barriers.py](round1/alternative-routes/test_deep_barriers.py), [verify_summary_numbers.py](round1/alternative-routes/verify_summary_numbers.py)) — Proves the Auxiliary-Graph Parity Lemma, 4-line Sidorenko proof for $K_{t,t} \mathbin{\square} K_2$, unconditional $\mathrm{ex}(n, \{C_{2k}[t] \mathbin{\square} K_2, K_{t+1,s}\}) = O(n^{2-2/r+\varepsilon})$, and full blowup/literature/lower-bound audit.

### Phase 2 — Breaking the `0.00000` Wall & `H2`-Generalizations (`phase2/`)
- **[phase2/subgraph-core/](phase2/subgraph-core/README.md)** ([verify_subgraph_core.py](phase2/subgraph-core/verify_subgraph_core.py)) — Subgraph Weighted-Core Theorem C''$^{(t)}$, Kőnig obstruction, **Rule 2** universal optimal peeling, $(\mathcal{S}, \mathcal{L})$ Cliff Embedding ($Q_4 \ge n^{161/65 + 3\varepsilon}$), and 3-step cascade breaking Round 1's `0.00000` wall.
- **[phase2/h2-generalization/](phase2/h2-generalization/README.md)** ([verify_h2_gen.py](phase2/h2-generalization/verify_h2_gen.py)) — Dissects `cubic.R1.H2`, proves general-odd Theorem 4 (70.8% / 61.8% / 52.3% / 44.9% gap cuts for $r = 5, 7, 9, 11$), plus `H2-Pin` ($s \ge n^{0.30}$, closing `Test #19`) and `H2-Link-LH` ($\tau > 0.2167$ at $D = 1/3$).
- **[phase2/adversarial-extremizer/](phase2/adversarial-extremizer/README.md)** ([audit_constructions.py](phase2/adversarial-extremizer/audit_constructions.py), [polytope_audit.py](phase2/adversarial-extremizer/polytope_audit.py), [finite_search.py](phase2/adversarial-extremizer/finite_search.py)) — Zero counterexamples to Theorem C'/C'' across 20+ families and finite hill-climbing, $Q_4 \le \tilde{O}(n^{2.50+3.75\varepsilon})$, Unified Quadratic-Triple Obstruction, and Separation Theorem.
- **[phase2/alt-methods-witnesses/](phase2/alt-methods-witnesses/README.md)** ([verify_alt_methods.py](phase2/alt-methods-witnesses/verify_alt_methods.py)) — Audits 21 five-regular witnesses, horizontal/vertical $H^{(5)}_{k,\ell}$, unfiltered spectral traces (refuted via $G^*$), DRC, Collapse Barrier, and $K_{2,3}$-free companion $H_{\mathrm{torus}}(g, \ell)$.

### Phase 3 (GPT 6.2 Astra `xhigh`) — Sharp Thresholds & Exact Open Obstructions (`phase3-astra/`)
- **[phase3-astra/balanced-closure/](phase3-astra/balanced-closure/README.md)** ([verify.py](phase3-astra/balanced-closure/verify.py)) — Improves unconditional balanced $r = 5$ threshold to **$Q_4 \ge n^{49/20 + (27/8+\eta)\varepsilon}$** (**83.3%** of $[2.40, 2.70]$ closed); disproves the low-low four-cycle conjecture via a thinned $[64]^k$ tensor host; isolates the exact $2/15$ gap at $Q_4 = n^{2.40}$.
- **[phase3-astra/iterated-pinning/](phase3-astra/iterated-pinning/README.md)** ([verify.py](phase3-astra/iterated-pinning/verify.py)) — Sharpens active-matching $R_{\mathrm{eff}}(H_c)$ across $1/5 \le D_0 \le 4/15$; constructs a $K_{8,8}$-free `clean_c4` re-cleaning obstruction and demonstrates scalar second-pin loss.
- **[phase3-astra/unbalanced-and-general-odd/](phase3-astra/unbalanced-and-general-odd/README.md)** ([verify.py](phase3-astra/unbalanced-and-general-odd/verify.py)) — Derives the general-$t$ unbalanced $Q_4$ cap and multi-leaf recursion $\mathcal{L}_t$ (dropping balanced $r = 7$ to **$8927/3087 < 61/21$**); excludes large-side $r = 5$ for all $\alpha \in [1, 3/2]$; proves restricted-aspect descent loses the polynomial surplus.
- **[phase3-astra/dual-certificate/](phase3-astra/dual-certificate/README.md)** ([verify.py](phase3-astra/dual-certificate/verify.py)) — Proves exact LP fractional duality for the cover budget (integrality gap $\le 4t$) and a $P_3$-root **switching transfer** ($L_P^0 = \Omega(S^2 / (k D E^2))$); constructs $K_{48,48}$, sparse asymmetric budget-1, and random $W$-blowup obstructions showing the matching-number split alone cannot close the strip.

---

## Summary Table ($r = 5$ Progress Across Rounds)

| Milestone | Balanced $Q_4$ Unconditional Threshold | Open $Q_4$ Width (vs $[2.40, 2.70]$) | Status of `janzer_conjecture` |
|---|---:|---:|---|
| Round 1 (`r5-crucible`) | $2.7000$ | $0.3000$ (0% cut) | Bounded $d_3$ & high $Q_4$ proved |
| Phase 2 Agent 2 (Thm 4) | $199/80 = 2.4875$ | $0.0875$ (70.8% cut) | General odd $r = 5, 7, 9, 11$ |
| Phase 2 Agent 1 (Thm 3) | $161/65 \approx 2.4769$ | $0.0769$ (74.4% cut) | Covers unbalanced $\alpha \in [1, 1.5]$ |
| Phase 2 Agent 3 (Thm 2 + $D_{\mathrm{cap}}$) | $86/35 \approx 2.4571$ | $0.0571$ (81.0% cut) | Unifies both failure modes |
| **Phase 3 Astra 1 (Localized $K_{3,2}$)** | **$49/20 = 2.4500$** | **$0.0500$ (83.3% cut)** | Open below $49/20$ (exact $2/15$ gap at $2.40$) |
