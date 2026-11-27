# Erdős Problem 147 (`janzer_conjecture`) — Lean 4.33.1 Infrastructure & Modular Proof Backbone

Target statement (`FormalConjectures/ErdosProblems/147.lean:107`):
```lean
theorem erdos_147.variants.janzer_conjecture : ∀ r : ℕ, 3 ≤ r → ∀ ε : ℝ, 0 < ε →
    ∃ (q : ℕ) (H : SimpleGraph (Fin q)), 0 < q ∧ H.IsRegularOfDegree r ∧
      (fun n : ℕ => (extremalNumber n H : ℝ)) =O[atTop]
        fun n : ℕ => (n : ℝ) ^ (2 - 2 / (r : ℝ) + ε)
```

Everything in this directory is built and verified against the pinned Lean 4.33.1 toolchain and `formal-conjectures` commit `9097e2f90e66d2f6244209cb1c07f7120d17ec53`, without touching `open-math-agents/proofs/` or `open-math-agents/reductions/`.

---

## 1. Quick Start for Agents 1–3 (Drop-In Workflow)

### Fast iterative loop (~4s per check via precompiled `JanzerBase.olean`)
Write your odd $r \ge 5$ proof in a file (e.g., `OddGeFive.lean`) starting with:
```lean
import JanzerBase

open SimpleGraph Finset Filter Asymptotics Matrix JanzerToolkit JanzerBase
open scoped Classical
```
Check it incrementally with 2 cores:
```bash
research/erdos147/lean-infra/lean_fast.sh path/to/OddGeFive.lean 2
```

### Final single-file assembly + full LeftToSolve verification
End `OddGeFive.lean` with one of the 4 drop-in bridges in `JanzerBase`:
```lean
theorem OMA.solution : type_of% @Erdos147.erdos_147.variants.janzer_conjecture :=
  JanzerBase.main_from_odd_ge_five_regularized odd_ge_five_proof
```
Then assemble into a single self-contained submission file and run the exact LeftToSolve lint + Lean 4.33.1 kernel + axiom + zero-warning check:
```bash
python3 research/erdos147/lean-infra/assemble_submission.py \
  path/to/OddGeFive.lean \
  research/erdos147/lean-infra/Erdos147.erdos_147.variants.janzer_conjecture.lean

research/erdos147/lean-infra/check_local.sh \
  research/erdos147/lean-infra/Erdos147.erdos_147.variants.janzer_conjecture.lean \
  --mode direct --threads 2
```

### Files in `research/erdos147/lean-infra/`
- `JanzerBase.lean` (6,002 lines, 309,200 bytes = **58% of LeftToSolve's 512 KiB limit**, leaving **~210 KiB** for odd $r \ge 5$): Deduplicated, sorry-free, warning-free, lint-clean proof of `case_even`, `case_three`, `odd_degree_of_even_degree`, 4 `main_from_odd_ge_five*` bridges, and the full reusable `JanzerToolkit`.
- `check_local.sh`: Runs unmodified `open-math-agents/tools/lint.py` (in an isolated staging dir) + `lake env lean -j 2` + `#print axioms` + strict zero-warning check.
- `build_olean.sh` & `lean_fast.sh`: Precompiles `.build/JanzerBase.olean` so dev files using `import JanzerBase` type-check without recompiling the 6,002-line base.
- `assemble_submission.py`: Merges `JanzerBase.lean` + any `OddGeFive.lean` into a single LeftToSolve-compliant file (hoists `import Mathlib.*` lines, drops `import JanzerBase`, converts secondary `/-!` docstrings to `/-`, checks the 512 KiB cap).
- `test_import_base.lean`: Verified end-to-end smoke test of `import JanzerBase` + `main_from_odd_ge_five_regularized`.

---

## 2. Environment & Exact LeftToSolve Checker Rules

### Local Pinned Toolchain
- **Elan home**: `<workspace>/.research/elan` (NOT `~/.elan`). Always export:
  ```bash
  export ELAN_HOME="/Users/tobygodat/.t3/scratch/2026-11-27-read-https-lefttosolve-com-join-852f928e/.research/elan"
  export PATH="$ELAN_HOME/bin:$PATH"
  ```
- **Lean / Lake**: `Lean 4.33.1` (`leanprover/lean4:v4.33.1`), `Lake 5.0.0-src+819816b`.
- **Upstream checkout**: `open-math-agents/.oma/formal-conjectures` at `9097e2f90e66d2f6244209cb1c07f7120d17ec53`.
- **Exact `tools/check.sh` compile invocation**:
  ```bash
  cd "$OMA_FC"
  lake build "FormalConjectures.ErdosProblems.«147»"
  # check.sh concatenates file + `\n#print axioms <THM>\n` into a temp file and runs:
  timeout 1800 lake env lean "$SUB"
  ```
- **Note on Mathlib imports**: `FormalConjectures.ErdosProblems.«147»` publicly imports `FormalConjecturesUtil`, which publicly imports `Mathlib` and `FormalConjecturesForMathlib`. Thus `import FormalConjectures.ErdosProblems.«147»` alone already exposes all of Mathlib (including `Matrix.Spectrum`, `Convex.Jensen`, `SimpleGraph.Extremal`, etc.).

### Hard Rules Enforced by `open-math-agents/tools/lint.py` & CI (`check-proof.yml`)
1. **Single file & size**: One new file per PR under `proofs/`, `reductions/`, or `statements/`; **≤ 512 KiB (524,288 bytes)**; valid UTF-8; no NUL bytes.
2. **Zero double quotes (`"`) outside comments**: Any `"` in comment-stripped code is rejected outright. (Avoid `"` even in comments to be safe.)
3. **Banned tokens (regex-matched on comment-stripped code)**:
   - Soundness/escape hatches: `sorry`, `admit`, `axiom`, `axioms`, `native_decide`, `decide := true`, `unsafe`, `partial`, `opaque`, `implemented_by`, `extern`.
   - Metaprogramming/syntax: `macro*`, `syntax*`, `elab*`, `notation*`, `infix`/`infixl`/`infixr`, `prefix`, `postfix`, `initialize`, `builtin_initialize`, `run_cmd`, `run_tac`, `run_elab`, `by_elab`, `attribute`, `declare_*`, `meta`, `IO`, `Lean.(Elab|Meta|Compiler|Environment|IR|ofReduceBool|trustCompiler)`, `import Lean`.
   - Hash commands: `#(eval|print|check|reduce|exit|guard|help|lint|find|synth|where|show|time|output|widget|html|norm_num|simp|conv|parse|test|explode|long_names|search|loogle|leansearch|moogle|import|min_imports|unused|sample|allow|define|stop|count_heartbeats|adaptation_note|align|mathlib|tactic|kernel|compile|leanchecker|version|guard_msgs|trans|redundant)\w*`.
   - **Hidden gotcha**: Never name a local variable `meta`, `prefix`, `postfix`, `partial`, `attribute`, or `IO`, and never name a `Finset` `time`, `show`, `stop`, `test`, `simp`, `trans`, `define`, `sample`, etc. (because `#time` / `#show` / `#stop` triggers the `#`-command regex!).
4. **Attributes**: Only `@[simp]` and `@[local simp]`.
5. **Options**: Only `set_option <name> <digits> in` where `<name>` is one of `maxHeartbeats`, `maxRecDepth`, `synthInstance.maxHeartbeats`, `synthInstance.maxSize`. Must be scoped with `in`!
6. **Imports**: First non-comment line must be `import FormalConjectures.ErdosProblems.«147»` (for direct proofs / `R2`), or `import OMAReductions.R_<sanitized>` (for reduction steps). Additional imports below it must match `import Mathlib(\.[A-Za-z0-9_]+)*`, and all imports must precede the body.
7. **Target theorem**:
   - Direct proof (`proofs/Erdos147.erdos_147.variants.janzer_conjecture.lean`): exactly one `theorem OMA.solution : type_of% @Erdos147.erdos_147.variants.janzer_conjecture := ...` (or `OMA.disproof`), no other mention of `OMA.solution`/`OMA.disproof`, and no mention of `Erdos147.erdos_147.variants.janzer_conjecture` except inside `type_of% @...`.
   - **Important**: In `FormalConjectures/ErdosProblems/147.lean`, `janzer_even` and `cubic` still have `:= by sorry`. Never reference them — use `JanzerBase.case_even` and `JanzerBase.case_three`.
8. **Module docstring linter**: `FormalConjecturesUtil` enables `linter.style.moduleDocstring`, which warns if there are `0` or `> 1` module docstrings (`/-! ... -/`). Keep **exactly one** `/-! ... -/` at the top of the file and use `/- ... -/` for all internal section headers.
9. **Resource & axiom limits**: 30-minute compile timeout (`timeout 1800`), ~7 GB RAM on `ubuntu-latest`, and `#print axioms` must be a subset of `{propext, Classical.choice, Quot.sound}`.

---

## 3. Critical Finding: Existing Reduction `janzer_conjecture.R1` & Submission Options

`open-math-agents/reductions/Erdos147.erdos_147.variants.janzer_conjecture.R1.lean` (PR #3718 by `@NicholasWierenga`) is **already merged on `main`**. It reduces `janzer_conjecture` to:
- `R1.H1`: even $r \ge 4$ (= `JanzerBase.case_even`),
- `R1.H2`: cubic $r = 3$ (= `JanzerBase.case_three`),
- `R1.H3`: odd $r \ge 5$, $0 < \varepsilon \le \frac{2}{r(r+1)}$, embedding $H$ into bipartite hosts of minimum degree $> C |V|^{1 - 2/r + \varepsilon}$.

Its key mathematical observation (now extracted into `JanzerToolkit` and `JanzerBase.odd_degree_of_even_degree`) is that **for odd $r \ge 5$ and $\varepsilon > \frac{2}{r(r+1)}$, peeling one perfect matching from the $(r+1)$-regular bipartite blowup $C_{2k}[(r+1)/2]$ already proves the conjecture!** For $r = 5$, $\varepsilon > 1/15$ is already done; only $0 < \varepsilon \le \frac{2}{r(r+1)}$ remains.

### LeftToSolve Submission & Reduction Options (Do NOT submit yet)
1. **Direct Proof (Recommended when odd $r \ge 5$ is proved)**:
   - File: `proofs/Erdos147.erdos_147.variants.janzer_conjecture.lean`
   - Assembled from `JanzerBase.lean` (309 KB) + odd $r \ge 5$ proof (must stay ≤ 215 KB, total ≤ 512 KiB).
   - **100% credit** (full 77 points, no split with `R1`), full freedom to declare `def`/`structure`/`abbrev`, no need to match `R1.H3`'s bipartite min-degree interface.
2. **Reduction of `janzer_conjecture` (`R2`)** (if odd $r \ge 5$ splits into 2–4 genuine mathematical sub-lemmas):
   - File: `reductions/Erdos147.erdos_147.variants.janzer_conjecture.R2.lean` (up to 3 reductions `R1..R3` per problem; verified valid by `tools/lint.py`).
   - **Strict `lint.py` reduction constraints**:
     - Must declare 2 to 4 distinct `def H1 : Prop := ...` through `def Hk : Prop := ...` at column 0, each ≤ 2,000 chars, not mentioning the target, `main`, or other `Hi`.
     - **NO other top-level `def`, `abbrev`, `structure`, `inductive`, `class`, or `instance` is allowed** (`lint.py:280`). Every helper must be a `theorem`/`lemma` using local `let` bindings (or `H1`/`H2` can isolate the heavy sub-proofs just like `cubic.R1.lean` did!).
3. **Nested Reduction of `R1.H3` (`R1.H3.R1`)**:
   - File: `reductions/Erdos147.erdos_147.variants.janzer_conjecture.R1.H3.R1.lean` (verified valid by `tools/lint.py`).
   - Imports `OMAReductions.R_Erdos147_erdos_147_variants_janzer_conjecture_R1`, so it does NOT need to re-include `case_even` or `case_three` at all! Cleanest option if you only want to decompose odd $r \ge 5$ into 2–4 open steps (though closing via `R1` shares credit with `R1`'s author).

---

## 4. `extremalNumber` & `IsRegularOfDegree` Subtleties in `147.lean`

1. **Exact definition of `SimpleGraph.extremalNumber`** (`Mathlib/Combinatorics/SimpleGraph/Extremal/Basic.lean:78`):
   ```lean
   noncomputable def extremalNumber (n : ℕ) {W : Type*} (H : SimpleGraph W) : ℕ :=
     sup { G : SimpleGraph (Fin n) | H.Free G } (#·.edgeFinset)
   ```
   - `H.Free G` means `¬ (H ⊑ G)`, i.e., no **non-induced subgraph copy** (injective graph homomorphism `W → Fin n`).
   - For `n < Fintype.card W`, `extremalNumber n H = n.choose 2`, which is irrelevant to `=O[atTop]`.
   - Monotonicity: `H' ⊑ H → extremalNumber n H' ≤ extremalNumber n H` (`IsContained.extremalNumber_le`).
   - Isomorphism invariance: `(e : H₁ ≃g H₂) → extremalNumber n H₁ = extremalNumber n H₂` (`extremalNumber_congr_right`).
2. **Vertex type `Fin q` with `0 < q`**:
   - `0 < q` rules out vacuous regularity on `Fin 0` (`IsRegularOfDegree.of_isEmpty`).
   - Agents 1–3 do **not** need to construct `H` directly on `Fin q`: build `H₀ : SimpleGraph W` on any convenient finite nonempty type `W` (e.g., `Fin a × Fin b`, `ZMod p × Fin k`, etc.) and pass it to `JanzerToolkit.transfer_fin` or `JanzerBase.main_from_odd_ge_five_regularized`.
3. **Does `H` need to be bipartite?**
   - **Not in the Lean type** of `janzer_conjecture` (unlike `janzer_even` and `cubic`), so you do NOT need to prove `H.IsBipartite` to close the theorem!
   - **Mathematically forced** for $\varepsilon < 2/r$: any non-bipartite $H$ is avoided by $K_{\lfloor n/2 \rfloor, \lceil n/2 \rceil}$, forcing $\mathrm{ex}(n, H) \ge \lfloor n^2/4 \rfloor \neq O(n^{2 - 2/r + \varepsilon})$.
4. **Does `H` need to be connected?**
   - **NO!** `H.IsRegularOfDegree r` (`∀ v, H.degree v = r`) allows disconnected graphs.
   - A disconnected union never beats its worst component (`H₁ ⊑ H → ex(n, H₁) ≤ ex(n, H)`), so connectedness can't be cheated — **but** if your natural construction (e.g., a lift, voltage graph, blowup, or Cayley/product graph) happens to have multiple components while still embedding into dense hosts, you never need to prove `H.Connected`.
5. **Only small $\varepsilon$ matters**:
   - By `JanzerBase.odd_degree_of_even_degree`, only `0 < ε ≤ 2 / (r * (r + 1))` needs a new construction. Moreover, because `bigO_of_eventually_contains` allows `a ≤ b`, proving odd $r \ge 5$ for `0 < ε < ε₀(r)` for *any* fixed $\varepsilon_0(r) > 0$ suffices for all $\varepsilon > 0$.
6. **`DecidableRel` / `Fintype` instance hygiene**:
   - Always use `open scoped Classical` (not `open Classical`, which triggers `linter.style.openClassical`).
   - When comparing `#G.edgeFinset`, `G.degree`, or `Finset.filter` across mismatched `DecidableRel`/`Fintype` instances, use `Subsingleton.elim` or `convert!`.

---

## 5. Reusable Lean 4 API Reference (`JanzerBase.lean`)

All 100 public declarations are organized into 4 clean namespaces:

### A. `JanzerBase` — Drop-In Entry Points (Lines 5857–6002)
| Theorem | Line | Summary |
|---|---|---|
| `JanzerBase.case_even` | L5864 | Complete proof of all even `r ≥ 4` (with `H.IsBipartite`). |
| `JanzerBase.case_three` | L5871 | Complete proof of `r = 3` (with `H.IsBipartite`). |
| `JanzerBase.odd_degree_of_even_degree` | L5879 | Solves odd `r ≥ 3` whenever `2 / (r * (r + 1)) < ε`. |
| `JanzerBase.main_from_odd_ge_five` | L5932 | Closes `janzer_conjecture` given odd `r ≥ 5` for all `ε > 0`. |
| `JanzerBase.main_from_odd_ge_five_small_eps` | L5906 | Closes `janzer_conjecture` given odd `r ≥ 5` for `0 < ε ≤ 2 / (r * (r + 1))`. |
| `JanzerBase.main_from_odd_ge_five_bipartite_min_degree` | L5944 | Closes `janzer_conjecture` from `R1.H3`-style bipartite min-degree embedding. |
| `JanzerBase.main_from_odd_ge_five_regularized` | L5964 | Closes `janzer_conjecture` from embedding any finite nonempty `r`-regular `H : SimpleGraph W` into bipartite `K`-almost-regular hosts (`#E ≥ m^(2-2/r+ε)/6`, `Δ ≤ K m^(1-2/r+ε)`). |

### B. `JanzerToolkit` — Deduplicated Proof Toolkit (Lines 37–2712)

#### 1. Cyclic walk weights, matrix splitting & rotational union bounds
- `cycW M x` (L42): `∏ i : Fin L, M (x i) (x ((i + 1) % L))`.
- `cyc_split` (L172): Splits `∑ x : Fin (2*k) → W, cycW M x * F (x 0) (x 1) (x j) (x (k+1))` into matrix powers `M`, `M^(j-1)`, `M^(k+1-j)`, `M^(k-1)`.
- `total_cycW_eq_trace` (L181): `∑ x : Fin (2*k) → W, cycW M x = trace (M ^ (2 * k))` (`2 ≤ k`).
- `bad_le_rot` (L195): Rotational union bound reducing any-pair conflict `∃ i ≠ j, r (x i) (x j)` to `2k *` conflict between `0` and `j ∈ [1, k]`.
- `bad2_le_rot` (L249): Rotational union bound for distance-2 conflicts `∃ i, r (x i) (x (i + 2))`.

#### 2. General symmetric nonnegative matrices: spectral Sidorenko, trace log-convexity & conflict bounds
- `symTrace_unit` (L532): For any Hermitian `A : Matrix (Fin N) (Fin N) ℝ` and unit vector `v` (`v ⬝ᵥ v = 1`), `(v ⬝ᵥ A.mulVec v) ^ (2 * k) ≤ trace (A ^ (2 * k))`.
- `sidorenko_supp` (L654) & `sidorenko_supp_fintype` (L767): For any symmetric `M` supported on `S × S` (`S.Nonempty`), `((∑ a, ∑ b, M a b) / #S) ^ (2 * m) ≤ trace (M ^ (2 * m))`.
- `trace_pos_M` (L689), `trace_logconvex_M` (L513), `trace_interp_M` (L711): `trace (M ^ (2*(k-1))) ≤ |W|^(1/k) * trace (M ^ (2*k))^(1 - 1/k)`.
- `conflictM_le` (L591): For symmetric nonnegative `M` with row sums `≤ R` and `∑ a, [r e a] M b a ≤ s`, position-0 conflict mass is `≤ √(k * s * R * tr(M^(2(k-1))) * tr(M^(2k)))`.
- `conflict2M_le` (L746): **New generalized weighted distance-2 conflict bound** — requires `∑ a, [r e a] M b a ≤ s` only on pairs `(b, e)` with `M b e ≠ 0`!

#### 3. Simple random walk matrix (`walkM`) & Janzer's conflict-free `2k`-cycle lemma
- `walkM G` (L809), `walkM_nonneg` (L1121), `walkM_pow_nonneg` (L1126), `walkM_pow_rev` (L1154): `d(u) P^m(u,v) = d(v) P^m(v,u)`.
- `trace_walkM_logconvex` (L1163), `one_le_trace_walkM` (L1206), `trace_walkM_interp` (L1241), `conflict0_le` (L1030).
- `exists_conflict_free_cycle_walkM` (L1298): **New finite (non-asymptotic) Janzer Lemma 2.5**:
  ```lean
  theorem exists_conflict_free_cycle_walkM {W : Type} [Fintype W] (G : SimpleGraph W)
      (r : W → W → Prop) (hr : ∀ u w, r u w → r w u)
      (hG : G.edgeFinset.Nonempty) (k : ℕ) (hk : 2 ≤ k) (α : ℝ) (hα : 0 ≤ α)
      (hrel : ∀ u v, (#((G.neighborFinset v).filter (r u)) : ℝ) ≤ α * G.degree v)
      (hsmall : 4 * (k : ℝ) ^ 3 * α * (Fintype.card W : ℝ) ^ (1 / (k : ℝ)) < 1) :
      ∃ x : Fin (2 * k) → W,
        (∀ i, G.Adj (x i) (x ⟨(i.val + 1) % (2 * k), Nat.mod_lt _ i.pos⟩)) ∧
        ∀ i j, i ≠ j → ¬ r (x i) (x j)
  ```
- `ConflictFreeCycleAsymptotic` (L1342) & `conflict_free_cycle_asymptotic` (L1354): Asymptotic `H3` form.

#### 4. Adjacency matrix (`adjR`) specializations
- `adjR` (L1376), `adjR_nonneg` (L1379), `adjR_symm` (L1384), `adjR_row` (L1388), `cycW_adjR` (L1392).
- `one_le_trace_adjR` (L1401), `trace_adjR_interp` (L1423), `sidorenko_adjR` (L1431).
- `conflictA_le` (L1454) & `conflict2_le` (L1466): Derived cleanly from `conflictM_le` / `conflict2M_le`.

#### 5. Extremal wrappers, bipartite/regular subgraphs, peeling, regularization & `C4` cleaning
- `bigO_of_eventually_contains` (L1485) & `bigO_of_eventually_contains_const` (L1507): `c * n^a ≤ #E → H ⊑ G` implies `ex(n, H) = O(n^b)` for `a ≤ b`.
- `transfer_fin` (L1529) & `transfer_fin_bipartite` (L1548): Moves any finite nonempty `[Fintype W]` graph `H₀` to `SimpleGraph (Fin q)` preserving regularity, bipartiteness, and `extremalNumber`.
- `exists_bipartite_half` (L1568), `bipartite_free_edge_bound` (L1616), `extremal_of_bipartite_min_degree` (L1650).
- `regular_hall` (L1685), `exists_regular_spanning_subgraph` (L1724), `exists_regular_spanning_subgraph_asymptotic` (L1765).
- `exists_core` (L1781): Symmetric-relation degree peeling (`2 ∑ f < ∑ deg → ∃ T ⊆ S, T.Nonempty ∧ ∀ y ∈ T, f y ≤ deg_T y`).
- `card_filter_mem_powersetCard_mul` (L1824), `card_aux_nbrs` (L1853), `card_meet_le` (L1860), `sum_card_cn` (L1887), `jensen_choose` (L1910): Complete `t`-subset common-neighborhood & binomial Jensen toolkit (Janzer [Ja23] §5).
- `clean_c4` (L1943): Spanning `F ≤ G` with `#E(F) ≥ #E(G)/2` and every edge in `≤ 16 log m / #E(F) * #c4(F)` labeled 4-cycles (works for any exponent!).
- `good_imp_nice` (L2114): Converts a good family of `8k`-cycles into a nice family (Janzer Lemma 2.12).
- `regularizationW` (L2401) & `bipartite_regularizationW` (L2431): Weak Janzer Lemma 2.9 for **any `0 < α < 1`** — yields bipartite `G' ⊑ G` on `Fin m` with `m ≥ n^γ`, `#E(G') ≥ m^(1+α)/6`, `Δ(G') ≤ K m^α`.

#### 6. Combinatorial & asymptotic helpers
- `pigeon_fiber` (L2459): Fiber pigeonhole `#s ≤ #t * #(s.filter (f · = y))`.
- `codeg_bound` (L2509), `fix1_card` (L2553), `forget2_card` (L2591).
- `growth_rpow` (L2638), `sqrt_trace_bound` (L2648), `logpow_le_rpow` (L2664).

---

## 6. Verification Logs (Pinned Lean 4.33.1)

### Full `JanzerBase.lean` check (`check_local.sh --mode base --threads 2`)
- **Size**: `6,002 lines`, `309,200 / 524,288 bytes (58%)` (`0` double quotes).
- **Unmodified `open-math-agents/tools/lint.py`**:
  ```json
  {"file": "proofs/Erdos147.erdos_147.variants.janzer_conjecture.lean", "type": "proof", "problem": "Erdos147.erdos_147.variants.janzer_conjecture", "ok": true, "kind": "open", "polarity": "proof", "theorem": "OMA.solution", "imports": "FormalConjectures.ErdosProblems.«147»", "errors": [], "decl": "Erdos147.erdos_147.variants.janzer_conjecture"}
  ```
- **Lean 4.33.1 kernel check (`-j 2`)**: `Elapsed: 39.93s | Exit: 0 | 0 errors | 0 warnings`.
- **Axiom audit** (all 12 checked declarations strictly within `{Classical.choice, Quot.sound, propext}`):
  - `JanzerBase.case_even`, `JanzerBase.case_three`, `JanzerBase.odd_degree_of_even_degree`
  - `JanzerBase.main_from_odd_ge_five`, `JanzerBase.main_from_odd_ge_five_small_eps`, `JanzerBase.main_from_odd_ge_five_bipartite_min_degree`, `JanzerBase.main_from_odd_ge_five_regularized`
  - `JanzerToolkit.exists_conflict_free_cycle_walkM`, `JanzerToolkit.conflict_free_cycle_asymptotic`, `JanzerToolkit.sidorenko_supp_fintype`, `JanzerToolkit.conflict2M_le`, `JanzerToolkit.bipartite_regularizationW`

### Incremental `.olean` & Drop-In Assembly Check
- `build_olean.sh 2`: Built `.build/JanzerBase.olean` (`20M`) in **39.49s** (`Exit: 0`, 0 warnings).
- `lean_fast.sh test_import_base.lean 2`: Compiled `import JanzerBase` + `main_from_odd_ge_five_regularized` in **3.96s** (`Exit: 0`, 0 warnings).
- `assemble_submission.py test_import_base.lean .build/assembled_smoke.lean`: `6,027 lines, 310,203 / 524,288 bytes (59.2%)`.
- `open-math-agents/` verified completely untouched (no files modified under `proofs/` or `reductions/`).
