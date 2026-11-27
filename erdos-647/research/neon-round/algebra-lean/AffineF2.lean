import Mathlib

/-!
# General 𝔽₂ Affine Independence of Square/Unit Escapes

Proves the completely general structural theorem for any finite set of primes `P` and any window
of width `Δ`:

1. **`even_square_product_of_smooth_squares`**: If `S` is a finite set of shifts with
   `|S| > |P| + 1` such that for every `h ∈ S`, `n - h = s_h * u_h^2` with `s_h` supported on `P`,
   then there exists a nonempty subset `I ⊆ S` of **even** cardinality `2k ≤ |P| + 2` such that
   `∏ h ∈ I, (n - h)` is a perfect square.
2. **`no_even_distinct_prod_square`**: For any `k ≥ 1` and any `2k` distinct integers
   `h_1, ..., h_{2k}` in `[a, a + Δ]`, there is an explicit polynomial threshold `rungeBound k Δ`
   (of degree `2k` in `Δ`) such that `∏ h ∈ I, (n - h)` is NEVER a perfect square for
   `n > a + rungeBound k Δ`.
3. **`f2_affine_independence_escapes` & `at_most_card_plus_one_escapes`**: Combining (1) and (2),
   for every finite prime set `P`, every window `[a, a + Δ]`, and every
   `n > a + rungeBound ((P.card + 2) / 2) Δ`, the `𝔽₂^P`-parity vectors of all square/unit escapes
   in `[a, a + Δ]` are **affinely independent over `𝔽₂`**, so **at most `|P| + 1`** square/unit
   escapes can occur in the entire window, regardless of all valuation upgrades.
-/

open Finset Polynomial

namespace Erdos647AffineF2

/-! ## Part 1: 𝔽₂ pigeonhole produces a nonempty even subset with square product -/

def paritySupport (P : Finset ℕ) (m : ℕ) : Finset ℕ :=
  P.filter (fun p => Odd (m.factorization p))

private lemma odd_sum_iff_mem_fold_symmDiff {α : Type*} [DecidableEq α]
    (I : Finset α) (f : α → ℕ) (p : ℕ) (P : Finset ℕ) (hp : p ∈ P) :
    Odd (∑ i ∈ I, (f i).factorization p) ↔
      p ∈ I.fold symmDiff ∅ (fun i => paritySupport P (f i)) := by
  induction I using Finset.induction_on with
  | empty => simp
  | insert a s ha ih =>
    rw [Finset.sum_insert ha, Finset.fold_insert ha, Finset.mem_symmDiff, ← ih, Nat.odd_add]
    simp only [paritySupport, mem_filter, hp, true_and, ← Nat.not_odd_iff_even]
    tauto

private lemma isSquare_of_forall_even_fac {m : ℕ} (hm : m ≠ 0)
    (heven : ∀ p, Even (m.factorization p)) : IsSquare m := by
  let r := ∏ p ∈ m.primeFactors, p ^ (m.factorization p / 2)
  refine ⟨r, ?_⟩
  have h1 := Nat.prod_primeFactors_pow_factorization hm
  rw [← pow_two]
  conv_lhs => rw [h1]
  dsimp only [r]
  rw [← Finset.prod_pow]
  apply Finset.prod_congr rfl
  intro p _
  rw [← pow_mul]
  congr 1
  obtain ⟨c, hc⟩ := heven p
  omega

private lemma even_fac_outside {P : Finset ℕ} {m s u : ℕ} (hm : m ≠ 0)
    (heq : m = s * u ^ 2) (hs : ∀ p ∈ s.primeFactors, p ∈ P) {p : ℕ} (hp : p ∉ P) :
    Even (m.factorization p) := by
  have hs0 : s ≠ 0 := by intro h; simp [h] at heq; exact hm heq
  have hu0 : u ≠ 0 := by intro h; simp [h] at heq; exact hm heq
  rw [heq, Nat.factorization_mul hs0 (pow_ne_zero 2 hu0), Finsupp.add_apply,
    Nat.factorization_pow, Finsupp.smul_apply, smul_eq_mul]
  have hsp : s.factorization p = 0 := by
    by_contra hne
    exact hp (hs p (Finsupp.mem_support_iff.mpr hne))
  rw [hsp, zero_add]
  exact ⟨u.factorization p, by ring⟩

private lemma exists_even_collision {α β : Type*} [DecidableEq α] [DecidableEq β]
    {T : Finset α} {U : Finset β} (hcard : U.card < 2 ^ (T.card - 1)) (hT : 2 ≤ T.card)
    (f : Finset α → β) (hf : ∀ A ⊆ T, Even A.card → f A ∈ U) :
    ∃ A B : Finset α, A ⊆ T ∧ B ⊆ T ∧ Even A.card ∧ Even B.card ∧ A ≠ B ∧ f A = f B := by
  obtain ⟨x0, hx0⟩ := Finset.card_pos.mp (by omega : 0 < T.card)
  let T' := T.erase x0
  have hT' : T'.card = T.card - 1 := Finset.card_erase_of_mem hx0
  let mkEven : Finset α → Finset α := fun s => if Even s.card then s else insert x0 s
  have hmk_sub : ∀ s ∈ T'.powerset, mkEven s ⊆ T := by
    intro s hs
    have hs' : s ⊆ T' := Finset.mem_powerset.mp hs
    dsimp [mkEven]
    split_ifs
    · exact hs'.trans (Finset.erase_subset x0 T)
    · exact Finset.insert_subset hx0 (hs'.trans (Finset.erase_subset x0 T))
  have hmk_even : ∀ s ∈ T'.powerset, Even (mkEven s).card := by
    intro s hs
    have hnx0 : x0 ∉ s := fun h => (Finset.notMem_erase x0 T) (Finset.mem_powerset.mp hs h)
    dsimp [mkEven]
    split_ifs with he
    · exact he
    · rw [Finset.card_insert_of_notMem hnx0]
      exact (Nat.not_even_iff_odd.mp he).add_one
  have hmk_inj : ∀ s₁ ∈ T'.powerset, ∀ s₂ ∈ T'.powerset, mkEven s₁ = mkEven s₂ → s₁ = s₂ := by
    intro s₁ hs₁ s₂ hs₂ heq
    have hx1 : x0 ∉ s₁ := fun h => (Finset.notMem_erase x0 T) (Finset.mem_powerset.mp hs₁ h)
    have hx2 : x0 ∉ s₂ := fun h => (Finset.notMem_erase x0 T) (Finset.mem_powerset.mp hs₂ h)
    have h1 : (mkEven s₁).erase x0 = s₁ := by
      dsimp [mkEven]; split_ifs
      · exact Finset.erase_eq_of_notMem hx1
      · exact Finset.erase_insert hx1
    have h2 : (mkEven s₂).erase x0 = s₂ := by
      dsimp [mkEven]; split_ifs
      · exact Finset.erase_eq_of_notMem hx2
      · exact Finset.erase_insert hx2
    rw [← h1, ← h2, heq]
  have hlt : U.card < T'.powerset.card := by
    rw [Finset.card_powerset, hT']
    exact hcard
  obtain ⟨s₁, hs₁, s₂, hs₂, hne, hfeq⟩ :=
    Finset.exists_ne_map_eq_of_card_lt_of_maps_to hlt
      (fun s hs => hf (mkEven s) (hmk_sub s hs) (hmk_even s hs))
  refine ⟨mkEven s₁, mkEven s₂, hmk_sub s₁ hs₁, hmk_sub s₂ hs₂,
    hmk_even s₁ hs₁, hmk_even s₂ hs₂, fun heq => hne (hmk_inj s₁ hs₁ s₂ hs₂ heq), hfeq⟩

theorem even_square_product_of_smooth_squares {P S : Finset ℕ} {n : ℕ}
    (hbig : P.card + 1 < S.card)
    (hlt : ∀ h ∈ S, h < n)
    (hsmooth : ∀ h ∈ S, ∃ s u : ℕ, n - h = s * u ^ 2 ∧ ∀ p ∈ s.primeFactors, p ∈ P) :
    ∃ I : Finset ℕ, I ⊆ S ∧ I.Nonempty ∧ Even I.card ∧ I.card ≤ P.card + 2 ∧
      IsSquare (∏ h ∈ I, (n - h)) := by
  obtain ⟨T, hTS, hTcard⟩ := Finset.exists_subset_card_eq (show P.card + 2 ≤ S.card by omega)
  let g : Finset ℕ → Finset ℕ := fun A => A.fold symmDiff ∅ (fun h => paritySupport P (n - h))
  have hg_mem_all : ∀ A : Finset ℕ, g A ∈ P.powerset := by
    intro A
    rw [Finset.mem_powerset]
    dsimp [g]
    induction A using Finset.induction_on with
    | empty => simp
    | insert a s ha ih =>
      rw [Finset.fold_insert ha]
      intro x hx
      rw [Finset.mem_symmDiff] at hx
      rcases hx with ⟨h1, _⟩ | ⟨h2, _⟩
      · exact (Finset.mem_filter.mp h1).1
      · exact ih h2
  have hg_mem : ∀ A ⊆ T, Even A.card → g A ∈ P.powerset := fun A _ _ => hg_mem_all A
  have hlt_card : P.powerset.card < 2 ^ (T.card - 1) := by
    rw [Finset.card_powerset, hTcard, show P.card + 2 - 1 = P.card + 1 by omega]
    exact Nat.pow_lt_pow_right (by decide : 1 < 2) (by omega)
  obtain ⟨A, B, hAT, hBT, hAe, hBe, hne, hgeq⟩ :=
    exists_even_collision hlt_card (by omega) g hg_mem
  let I := symmDiff A B
  have hIT : I ⊆ T := fun x hx => by
    rcases Finset.mem_symmDiff.mp hx with ⟨h, _⟩ | ⟨h, _⟩
    · exact hAT h
    · exact hBT h
  have hIS : I ⊆ S := hIT.trans hTS
  have hIne : I.Nonempty := by
    by_contra hemp
    rw [Finset.not_nonempty_iff_eq_empty] at hemp
    exact hne (symmDiff_eq_bot.mp hemp)
  have hIeven : Even I.card := by
    have h1 : A.card + B.card = I.card + 2 * (A ∩ B).card := by
      have hsd : I.card = (A \ B).card + (B \ A).card := by
        dsimp [I]; rw [Finset.symmDiff_def, Finset.card_union_of_disjoint disjoint_sdiff_sdiff]
      have ha' := Finset.card_sdiff_add_card_inter A B
      have hb' := Finset.card_sdiff_add_card_inter B A
      rw [Finset.inter_comm] at hb'
      omega
    obtain ⟨ka, hka⟩ := hAe
    obtain ⟨kb, hkb⟩ := hBe
    exact ⟨ka + kb - (A ∩ B).card, by omega⟩
  have hIcard : I.card ≤ P.card + 2 := (Finset.card_le_card hIT).trans_eq hTcard
  have hprod_ne : (∏ h ∈ I, (n - h)) ≠ 0 := by
    apply Finset.prod_ne_zero_iff.mpr
    intro h hI
    have := hlt h (hIS hI)
    omega
  refine ⟨I, hIS, hIne, hIeven, hIcard, isSquare_of_forall_even_fac hprod_ne ?_⟩
  intro p
  rw [Nat.factorization_prod (fun h hI => by have := hlt h (hIS hI); omega), Finsupp.finsetSum_apply]
  by_cases hp : p ∈ P
  · rw [← Nat.not_odd_iff_even, odd_sum_iff_mem_fold_symmDiff I (fun h => n - h) p P hp]
    have hfold_sd : g I = symmDiff (g A) (g B) := by
      dsimp [g, I]
      have hfold_union : ∀ X Y : Finset ℕ, Disjoint X Y →
          (X ∪ Y).fold symmDiff ∅ (fun h => paritySupport P (n - h)) =
          symmDiff (X.fold symmDiff ∅ (fun h => paritySupport P (n - h)))
            (Y.fold symmDiff ∅ (fun h => paritySupport P (n - h))) := by
        intro X Y hXY
        induction X using Finset.induction_on with
        | empty =>
          ext x
          simp [Finset.mem_symmDiff]
        | insert a s ha ih =>
          have hdisj := Finset.disjoint_insert_left.mp hXY
          rw [Finset.insert_union, Finset.fold_insert (by simp [ha, hdisj.1]),
            Finset.fold_insert ha, ih hdisj.2, symmDiff_assoc]
      have hA : A = (A \ B) ∪ (A ∩ B) := (Finset.sdiff_union_inter A B).symm
      have hB : B = (B \ A) ∪ (A ∩ B) := by
        rw [Finset.inter_comm]; exact (Finset.sdiff_union_inter B A).symm
      have hAB : symmDiff A B = (A \ B) ∪ (B \ A) := Finset.symmDiff_def A B
      have hA' := hfold_union (A \ B) (A ∩ B) (Finset.disjoint_sdiff_inter A B)
      rw [← hA] at hA'
      have hB' := hfold_union (B \ A) (A ∩ B) (by rw [Finset.inter_comm]; exact Finset.disjoint_sdiff_inter B A)
      rw [← hB] at hB'
      rw [hAB, hfold_union _ _ disjoint_sdiff_sdiff, hA', hB']
      ext x
      simp only [Finset.mem_symmDiff]
      tauto
    change p ∉ g I
    rw [hfold_sd, hgeq, symmDiff_self]
    simp
  · have hsub_even : ∀ K : Finset ℕ, K ⊆ S → Even (∑ h ∈ K, (n - h).factorization p) := by
      intro K
      induction K using Finset.induction_on with
      | empty => intro _; simp
      | insert a s ha ih =>
        intro hKS
        rw [Finset.sum_insert ha]
        obtain ⟨s0, u0, heq, hs0⟩ := hsmooth a (hKS (Finset.mem_insert_self a s))
        exact (even_fac_outside (by have := hlt a (hKS (Finset.mem_insert_self a s)); omega) heq hs0 hp).add
          (ih (fun x hx => hKS (Finset.mem_insert_of_mem hx)))
    exact hsub_even I hIS

/-! ## Part 2: Elementary Runge Squarefree Even-Degree Polynomial Obstruction -/

/-- Rational coefficients `p_0, ..., p_k` of the monic degree-`k` square-root polynomial of a monic
degree-`2k` polynomial `F(X) = ∑_{j=0}^{2k} f_j X^{2k-j}`. -/
def sqrtCoeff (f : ℕ → ℤ) : ℕ → ℚ
  | 0 => 1
  | j + 1 =>
    ((f (j + 1) : ℚ) - ∑ i : Fin j, sqrtCoeff f (i.1 + 1) * sqrtCoeff f (j - i.1)) / 2
termination_by j => j
decreasing_by
  all_goals omega

private lemma sqrtCoeff_zero (f : ℕ → ℤ) : sqrtCoeff f 0 = 1 := by
  unfold sqrtCoeff; rfl

private lemma sqrtCoeff_succ (f : ℕ → ℤ) (j : ℕ) :
    sqrtCoeff f (j + 1) =
      ((f (j + 1) : ℚ) - ∑ i : Fin j, sqrtCoeff f (i.1 + 1) * sqrtCoeff f (j - i.1)) / 2 := by
  rw [sqrtCoeff]

/-- Exact clearing denominator: `2^(2j - 1) * sqrtCoeff f j ∈ ℤ` for all `j` (with `2^0 = 1` at `j = 0`). -/
private lemma sqrtCoeff_int (f : ℕ → ℤ) :
    ∀ j : ℕ, ∃ z : ℤ, (2 : ℚ) ^ (2 * j - 1) * sqrtCoeff f j = (z : ℚ) := by
  intro j
  induction j using Nat.strong_induction_on with
  | h n ih =>
    cases n with
    | zero => exact ⟨1, by simp [sqrtCoeff_zero]⟩
    | succ m =>
      have hsum : ∃ S : ℤ,
          (2 : ℚ) ^ (2 * m) * (∑ i : Fin m, sqrtCoeff f (i.1 + 1) * sqrtCoeff f (m - i.1)) =
            (S : ℚ) := by
        rw [Finset.mul_sum]
        have hterm : ∀ i : Fin m,
            ∃ z : ℤ, (2 : ℚ) ^ (2 * m) * (sqrtCoeff f (i.1 + 1) * sqrtCoeff f (m - i.1)) = (z : ℚ) := by
          intro i
          obtain ⟨z1, hz1⟩ := ih (i.1 + 1) (by omega)
          obtain ⟨z2, hz2⟩ := ih (m - i.1) (by omega)
          refine ⟨z1 * z2, ?_⟩
          have hexp : 2 * m = (2 * (i.1 + 1) - 1) + (2 * (m - i.1) - 1) := by omega
          rw [hexp, pow_add, show (2 : ℚ) ^ (2 * (i.1 + 1) - 1) * (2 : ℚ) ^ (2 * (m - i.1) - 1) *
            (sqrtCoeff f (i.1 + 1) * sqrtCoeff f (m - i.1)) =
            ((2 : ℚ) ^ (2 * (i.1 + 1) - 1) * sqrtCoeff f (i.1 + 1)) *
            ((2 : ℚ) ^ (2 * (m - i.1) - 1) * sqrtCoeff f (m - i.1)) by ring,
            hz1, hz2, Int.cast_mul]
        choose zf hzf using hterm
        refine ⟨∑ i : Fin m, zf i, ?_⟩
        rw [Int.cast_sum]
        exact Finset.sum_congr rfl (fun i _ => hzf i)
      obtain ⟨S, hS⟩ := hsum
      refine ⟨2 ^ (2 * m) * f (m + 1) - S, ?_⟩
      have hexp : 2 * (m + 1) - 1 = 2 * m + 1 := by omega
      rw [hexp, sqrtCoeff_succ, pow_succ]
      push_cast
      linarith [hS]

/-- Scaling up to `2^(2k - 1)`: integer coefficients `sqrtInt f k j = 2^(2k - 1) * sqrtCoeff f j`. -/
private lemma sqrtCoeff_int_fixed (f : ℕ → ℤ) {k j : ℕ} (hjk : j ≤ k) :
    ∃ z : ℤ, (2 : ℚ) ^ (2 * k - 1) * sqrtCoeff f j = (z : ℚ) := by
  obtain ⟨z0, hz0⟩ := sqrtCoeff_int f j
  have hle : 2 * j - 1 ≤ 2 * k - 1 := by omega
  refine ⟨2 ^ ((2 * k - 1) - (2 * j - 1)) * z0, ?_⟩
  have hexp : 2 * k - 1 = ((2 * k - 1) - (2 * j - 1)) + (2 * j - 1) := by omega
  conv_lhs => rw [hexp]
  rw [pow_add, mul_assoc, hz0]
  push_cast
  ring

private lemma catalan_le_four_pow (n : ℕ) : catalan n ≤ 4 ^ n := by
  rw [catalan_eq_centralBinom_div]
  exact (Nat.div_le_self _ _).trans (Nat.centralBinom_le_four_pow n)

private lemma catalan_pos' (n : ℕ) : 0 < catalan n := by
  induction n using Nat.strong_induction_on with
  | h m ih =>
    cases m with
    | zero => simp
    | succ r =>
      rw [catalan_succ]
      refine Finset.sum_pos (fun i _ => Nat.mul_pos (ih i.val (by omega)) (ih (r - i.val) (by omega)))
        Finset.univ_nonempty

/-- Catalan size bound on `sqrtCoeff`: if `|f j| ≤ B^j` for all `j ≤ k`, then
`|sqrtCoeff f j| ≤ C_{j-1} * B^j ≤ (4 * B)^j` for all `1 ≤ j ≤ k` (and `1 = (4 * B)^0` at `j = 0`). -/
private lemma sqrtCoeff_abs_le (f : ℕ → ℤ) {k : ℕ} {B : ℚ} (hB : 0 ≤ B)
    (hf : ∀ j ≤ k, |(f j : ℚ)| ≤ B ^ j) :
    ∀ j ≤ k, |sqrtCoeff f j| ≤ (if j = 0 then 1 else (catalan (j - 1) : ℚ)) * B ^ j := by
  intro j
  induction j using Nat.strong_induction_on with
  | h n ih =>
    intro hnk
    cases n with
    | zero => simp [sqrtCoeff_zero]
    | succ m =>
      simp only [Nat.succ_ne_zero, ↓reduceIte]
      rw [show m + 1 - 1 = m by omega]
      rw [sqrtCoeff_succ, abs_div, show |(2 : ℚ)| = 2 by norm_num]
      have htri : |(f (m + 1) : ℚ) - ∑ i : Fin m, sqrtCoeff f (i.1 + 1) * sqrtCoeff f (m - i.1)| ≤
          |(f (m + 1) : ℚ)| + ∑ i : Fin m, |sqrtCoeff f (i.1 + 1)| * |sqrtCoeff f (m - i.1)| := by
        have h1 := abs_sub (f (m + 1) : ℚ) (∑ i : Fin m, sqrtCoeff f (i.1 + 1) * sqrtCoeff f (m - i.1))
        have h2 : |∑ i : Fin m, sqrtCoeff f (i.1 + 1) * sqrtCoeff f (m - i.1)| ≤
            ∑ i : Fin m, |sqrtCoeff f (i.1 + 1) * sqrtCoeff f (m - i.1)| :=
          Finset.abs_sum_le_sum_abs (fun i : Fin m => sqrtCoeff f (i.1 + 1) * sqrtCoeff f (m - i.1)) Finset.univ
        simp only [abs_mul] at h2
        linarith
      have hsum_le : ∑ i : Fin m, |sqrtCoeff f (i.1 + 1)| * |sqrtCoeff f (m - i.1)| ≤
          (catalan m : ℚ) * B ^ (m + 1) := by
        cases m with
        | zero =>
          simp only [Finset.univ_eq_empty, Finset.sum_empty, catalan_zero, Nat.cast_one, one_mul]
          exact pow_nonneg hB 1
        | succ r =>
          calc ∑ i : Fin (r + 1), |sqrtCoeff f (i.1 + 1)| * |sqrtCoeff f (r + 1 - i.1)|
              ≤ ∑ i : Fin (r + 1),
                  ((catalan i.1 : ℚ) * B ^ (i.1 + 1)) *
                  ((catalan (r - i.1) : ℚ) * B ^ (r + 1 - i.1)) := by
                apply Finset.sum_le_sum
                intro i _
                have h1 := ih (i.1 + 1) (by omega) (by omega)
                have h2 := ih (r + 1 - i.1) (by omega) (by omega)
                simp only [Nat.succ_ne_zero, show r + 1 - i.1 ≠ 0 by omega, ↓reduceIte] at h1 h2
                rw [show i.1 + 1 - 1 = i.1 by omega] at h1
                rw [show r + 1 - i.1 - 1 = r - i.1 by omega] at h2
                exact mul_le_mul h1 h2 (abs_nonneg _) (mul_nonneg (Nat.cast_nonneg _) (pow_nonneg hB _))
            _ = (∑ i : Fin (r + 1), ((catalan i.1 * catalan (r - i.1) : ℕ) : ℚ)) *
                  B ^ (r + 2) := by
                rw [Finset.sum_mul]
                apply Finset.sum_congr rfl
                intro i _
                have heq2 : (i.1 + 1) + (r + 1 - i.1) = r + 2 := by omega
                rw [Nat.cast_mul]
                calc (catalan i.1 : ℚ) * B ^ (i.1 + 1) * ((catalan (r - i.1) : ℚ) * B ^ (r + 1 - i.1))
                    = (catalan i.1 : ℚ) * (catalan (r - i.1) : ℚ) * (B ^ (i.1 + 1) * B ^ (r + 1 - i.1)) := by ring
                  _ = _ := by rw [← pow_add, heq2]
            _ = (catalan (r + 1) : ℚ) * B ^ (r + 2) := by
                rw [← Nat.cast_sum, ← catalan_succ]
      have hcat1 : (1 : ℚ) ≤ (catalan m : ℚ) := by
        exact_mod_cast catalan_pos' m
      have hf1 := hf (m + 1) hnk
      have hpow0 : 0 ≤ B ^ (m + 1) := pow_nonneg hB _
      have hnum : |(f (m + 1) : ℚ) - ∑ i : Fin m, sqrtCoeff f (i.1 + 1) * sqrtCoeff f (m - i.1)| ≤
          2 * ((catalan m : ℚ) * B ^ (m + 1)) := by
        nlinarith [mul_le_mul_of_nonneg_right hcat1 hpow0]
      linarith

/-- Coefficient bound for `∏ h ∈ I, (X - C h)` where `|h| ≤ Δ`:
the coefficient of `X^(m - j)` has absolute value `≤ (m * Δ)^j`. -/
private lemma prod_linear_coeff_le {I : Finset ℤ} {Δ : ℕ} (hΔ : ∀ h ∈ I, |h| ≤ (Δ : ℤ)) :
    ∀ j ≤ I.card, |((∏ h ∈ I, (X - C h)).coeff (I.card - j))| ≤ ((I.card * Δ : ℕ) : ℤ) ^ j := by
  suffices hchoose : ∀ (T : Finset ℤ), (∀ h ∈ T, |h| ≤ (Δ : ℤ)) →
      ∀ j ≤ T.card, |((∏ h ∈ T, (X - C h)).coeff (T.card - j))| ≤
        (Nat.choose T.card j : ℤ) * (Δ : ℤ) ^ j by
    intro j hj
    calc |((∏ h ∈ I, (X - C h)).coeff (I.card - j))|
        ≤ (Nat.choose I.card j : ℤ) * (Δ : ℤ) ^ j := hchoose I hΔ j hj
      _ ≤ (I.card : ℤ) ^ j * (Δ : ℤ) ^ j := by
          apply mul_le_mul_of_nonneg_right _ (pow_nonneg (Nat.cast_nonneg _) _)
          exact_mod_cast Nat.choose_le_pow I.card j
      _ = ((I.card * Δ : ℕ) : ℤ) ^ j := by push_cast; rw [mul_pow]
  intro T
  induction T using Finset.induction_on with
  | empty =>
    intro _ j hj
    have hj0 : j = 0 := by simpa using hj
    subst hj0
    simp
  | insert a s ha ih =>
    intro hT j hj
    rw [Finset.card_insert_of_notMem ha] at hj ⊢
    rw [Finset.prod_insert ha]
    have hs : ∀ h ∈ s, |h| ≤ (Δ : ℤ) := fun h hh => hT h (Finset.mem_insert_of_mem hh)
    have haΔ : |a| ≤ (Δ : ℤ) := hT a (Finset.mem_insert_self a s)
    let G := ∏ h ∈ s, (X - C h)
    have hdegG : G.natDegree ≤ s.card := by
      dsimp [G]
      calc (∏ h ∈ s, (X - C h)).natDegree
          ≤ ∑ h ∈ s, (X - C h).natDegree := Polynomial.natDegree_prod_le _ _
        _ = ∑ _h ∈ s, 1 := Finset.sum_congr rfl (fun _ _ => Polynomial.natDegree_X_sub_C _)
        _ = s.card := by simp
    have hcoeff : ((X - C a) * G).coeff (s.card + 1 - j) =
        (if s.card + 1 - j = 0 then 0 else G.coeff (s.card + 1 - j - 1)) -
          a * G.coeff (s.card + 1 - j) := by
      rw [sub_mul, Polynomial.coeff_sub, Polynomial.coeff_C_mul]
      congr 1
      cases hidx : s.card + 1 - j with
      | zero => simp
      | succ t => simp [Polynomial.coeff_X_mul]
    rw [hcoeff]
    cases j with
    | zero =>
      simp only [Nat.sub_zero, Nat.add_eq_zero_iff, one_ne_zero, and_false, ↓reduceIte,
        Nat.add_sub_cancel, Nat.choose_zero_right, Nat.cast_one, pow_zero, mul_one]
      have hgt : G.coeff (s.card + 1) = 0 := Polynomial.coeff_eq_zero_of_natDegree_lt (by omega)
      rw [hgt, mul_zero, sub_zero]
      have h0 := ih hs 0 (Nat.zero_le _)
      simpa [G] using h0
    | succ j' =>
      by_cases htop : j' = s.card
      · subst htop
        simp only [Nat.sub_self, ↓reduceIte, zero_sub, abs_neg, abs_mul, Nat.choose_self,
          Nat.cast_one, one_mul]
        have h1 := ih hs s.card (le_refl _)
        simp only [Nat.sub_self, Nat.choose_self, Nat.cast_one, one_mul] at h1
        calc |a| * |G.coeff 0| ≤ (Δ : ℤ) * (Δ : ℤ) ^ s.card :=
              mul_le_mul haΔ h1 (abs_nonneg _) (Nat.cast_nonneg _)
          _ = (Δ : ℤ) ^ (s.card + 1) := by rw [pow_succ']
      · have hj'lt : j' < s.card := by omega
        have hnz : s.card + 1 - (j' + 1) ≠ 0 := by omega
        simp only [hnz, ↓reduceIte]
        have hidx1 : s.card + 1 - (j' + 1) - 1 = s.card - (j' + 1) := by omega
        have hidx2 : s.card + 1 - (j' + 1) = s.card - j' := by omega
        rw [hidx1, hidx2]
        have h1 := ih hs (j' + 1) (by omega)
        have h2 := ih hs j' (by omega)
        calc |G.coeff (s.card - (j' + 1)) - a * G.coeff (s.card - j')|
            ≤ |G.coeff (s.card - (j' + 1))| + |a * G.coeff (s.card - j')| := abs_sub _ _
          _ = |G.coeff (s.card - (j' + 1))| + |a| * |G.coeff (s.card - j')| := by rw [abs_mul]
          _ ≤ (Nat.choose s.card (j' + 1) : ℤ) * (Δ : ℤ) ^ (j' + 1) +
              (Δ : ℤ) * ((Nat.choose s.card j' : ℤ) * (Δ : ℤ) ^ j') :=
              add_le_add h1 (mul_le_mul haΔ h2 (abs_nonneg _) (Nat.cast_nonneg _))
          _ = (Nat.choose (s.card + 1) (j' + 1) : ℤ) * (Δ : ℤ) ^ (j' + 1) := by
              rw [Nat.choose_succ_succ, Nat.cast_add, pow_succ']; ring

/-- A product `∏ h ∈ I, (X - C h)` over a `Finset ℤ` cannot equal `Q^2` for any polynomial `Q`
when `I` is nonempty (because `∏ (X - C h)` has only simple roots). -/
private lemma prod_linear_ne_sq {I : Finset ℤ} (hI : I.Nonempty) (D : ℤ) (hD : D ≠ 0)
    (Q : ℤ[X]) : C (D ^ 2) * (∏ h ∈ I, (X - C h)) ≠ Q ^ 2 := by
  intro heq
  obtain ⟨a, ha⟩ := hI
  have hqa : Q.eval a = 0 := by
    have hev := congrArg (Polynomial.eval a) heq
    rw [Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_pow, Polynomial.eval_prod,
      Finset.prod_eq_zero ha (by simp), mul_zero] at hev
    exact eq_zero_of_pow_eq_zero hev.symm
  have hdvd : (X - C a) ∣ Q := Polynomial.dvd_iff_isRoot.mpr hqa
  obtain ⟨R, hR⟩ := hdvd
  rw [hR, mul_pow, pow_two (X - C a)] at heq
  have hprod : ∏ h ∈ I, (X - C h) = (X - C a) * ∏ h ∈ I.erase a, (X - C h) :=
    (Finset.mul_prod_erase I (fun h => X - C h) ha).symm
  rw [hprod] at heq
  have hcancel : C (D ^ 2) * ∏ h ∈ I.erase a, (X - C h) = (X - C a) * R ^ 2 := by
    apply mul_left_cancel₀ (Polynomial.X_sub_C_ne_zero a)
    linear_combination heq
  have hev2 := congrArg (Polynomial.eval a) hcancel
  simp only [Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_sub, Polynomial.eval_X,
    sub_self, zero_mul, Polynomial.eval_prod] at hev2
  have hD2 : D ^ 2 ≠ 0 := pow_ne_zero 2 hD
  have hprod0 : ∏ h ∈ I.erase a, (a - h) = 0 := (mul_eq_zero.mp hev2).resolve_left hD2
  obtain ⟨b, hb, hab⟩ := Finset.prod_eq_zero_iff.mp hprod0
  exact (Finset.ne_of_mem_erase hb).symm (sub_eq_zero.mp hab)

/-- Elementary Cauchy root bound + value bound for an integer polynomial `S` with `S ≠ 0`,
`S.natDegree < k`, and every coefficient `|S.coeff i| ≤ M`. -/
private lemma eval_nonzero_of_gt {S : ℤ[X]} {M : ℤ} (hS : S ≠ 0) (hM : 0 ≤ M)
    (hcoeff : ∀ i, |S.coeff i| ≤ M) {x : ℤ} (hx : M + 2 ≤ x) :
    S.eval x ≠ 0 := by
  let d := S.natDegree
  have hlead : 1 ≤ |S.coeff d| := Int.one_le_abs (Polynomial.leadingCoeff_ne_zero.mpr hS)
  have hx1 : 2 ≤ x := by linarith
  have hx0 : 0 ≤ x := by linarith
  have htail : (x - 1) * |∑ i ∈ Finset.range d, S.coeff i * x ^ i| ≤ M * (x ^ d - 1) := by
    have hsum_le : |∑ i ∈ Finset.range d, S.coeff i * x ^ i| ≤ M * ∑ i ∈ Finset.range d, x ^ i := by
      calc |∑ i ∈ Finset.range d, S.coeff i * x ^ i|
          ≤ ∑ i ∈ Finset.range d, |S.coeff i * x ^ i| := Finset.abs_sum_le_sum_abs _ _
        _ = ∑ i ∈ Finset.range d, |S.coeff i| * x ^ i := by
            apply Finset.sum_congr rfl; intro i _
            rw [abs_mul, abs_of_nonneg (pow_nonneg hx0 _)]
        _ ≤ ∑ i ∈ Finset.range d, M * x ^ i := by
            apply Finset.sum_le_sum; intro i _
            exact mul_le_mul_of_nonneg_right (hcoeff i) (pow_nonneg hx0 _)
        _ = M * ∑ i ∈ Finset.range d, x ^ i := (Finset.mul_sum _ _ _).symm
    have hgeom : (x - 1) * ∑ i ∈ Finset.range d, x ^ i = x ^ d - 1 := by
      rw [mul_comm]; exact geom_sum_mul x d
    calc (x - 1) * |∑ i ∈ Finset.range d, S.coeff i * x ^ i|
        ≤ (x - 1) * (M * ∑ i ∈ Finset.range d, x ^ i) :=
          mul_le_mul_of_nonneg_left hsum_le (by linarith)
      _ = M * ((x - 1) * ∑ i ∈ Finset.range d, x ^ i) := by ring
      _ = M * (x ^ d - 1) := by rw [hgeom]
  have heval : S.eval x = S.coeff d * x ^ d + ∑ i ∈ Finset.range d, S.coeff i * x ^ i := by
    rw [Polynomial.eval_eq_sum_range, Finset.sum_range_succ, add_comm]
  intro hz
  rw [heval] at hz
  have heq : |S.coeff d * x ^ d| = |∑ i ∈ Finset.range d, S.coeff i * x ^ i| := by
    rw [show S.coeff d * x ^ d = -(∑ i ∈ Finset.range d, S.coeff i * x ^ i) by linarith, abs_neg]
  rw [abs_mul, abs_of_nonneg (pow_nonneg hx0 _)] at heq
  have h1 : (x - 1) * x ^ d ≤ (x - 1) * (|S.coeff d| * x ^ d) :=
    mul_le_mul_of_nonneg_left (le_mul_of_one_le_left (pow_nonneg hx0 d) hlead) (by linarith)
  rw [heq] at h1
  have h2 : M * (x ^ d - 1) < (x - 1) * x ^ d := by
    have hxd : 1 ≤ x ^ d := one_le_pow₀ (by linarith)
    nlinarith only [hx, hM, hxd]
  linarith

/-- Explicit polynomial Runge threshold `rungeBound k Δ` (polynomial of degree `2k` in `Δ` for fixed `k`). -/
def rungeBound (k Δ : ℕ) : ℕ :=
  2 ^ (5 * k) * (8 * k * (Δ + 1)) ^ (2 * k) + 2

/-- **Part 2 (Runge's Even-Degree Squarefree Polynomial Theorem)**:
For any `k ≥ 1` and any `2k` distinct integers `I ⊆ [a, a + Δ]`, once `n > a + rungeBound k Δ`,
the product `∏ h ∈ I, (n - h)` is NEVER a perfect square. -/
theorem no_even_distinct_prod_square {k Δ a n : ℕ} {I : Finset ℕ}
    (hk : 1 ≤ k) (hcard : I.card = 2 * k)
    (hwin : ∀ h ∈ I, a ≤ h ∧ h ≤ a + Δ)
    (hn : a + rungeBound k Δ < n) :
    ¬IsSquare (∏ h ∈ I, (n - h)) := by
  rintro ⟨Y, hY⟩
  let J : Finset ℤ := I.image (fun (h : ℕ) => (h : ℤ) - (a : ℤ))
  have hJcard : J.card = 2 * k := by
    rw [Finset.card_image_of_injective _ (fun (x y : ℕ) hxy => by omega), hcard]
  have hJwin : ∀ t ∈ J, |t| ≤ (Δ : ℤ) := by
    intro t ht
    obtain ⟨h, hh, rfl⟩ := Finset.mem_image.mp ht
    obtain ⟨h1, h2⟩ := hwin h hh
    rw [abs_of_nonneg (by omega)]; omega
  let x0 : ℤ := (n : ℤ) - (a : ℤ)
  have hX : (rungeBound k Δ : ℤ) < x0 := by dsimp [x0]; omega
  let F : ℤ[X] := ∏ t ∈ J, (Polynomial.X - C t)
  have hFeval : F.eval x0 = (Y : ℤ) ^ 2 := by
    dsimp [F, J]
    rw [Polynomial.eval_prod, Finset.prod_image (fun (x : ℕ) _ (y : ℕ) _ hxy => by omega)]
    have hprod_eq : ∏ h ∈ I, (Polynomial.X - C ((h : ℤ) - (a : ℤ))).eval x0 = ((∏ h ∈ I, (n - h) : ℕ) : ℤ) := by
      rw [Nat.cast_prod]
      apply Finset.prod_congr rfl
      intro h hh
      have hhn : h ≤ n := by
        obtain ⟨_, h2⟩ := hwin h hh
        have hΔle : Δ ≤ rungeBound k Δ := by
          dsimp [rungeBound]
          have h1 : 1 ≤ 2 ^ (5 * k) := Nat.one_le_pow _ _ (by decide)
          have h2' : Δ + 1 ≤ 8 * k * (Δ + 1) := Nat.le_mul_of_pos_left _ (by omega)
          have h3 : 8 * k * (Δ + 1) ≤ (8 * k * (Δ + 1)) ^ (2 * k) :=
            Nat.le_self_pow (by omega) _
          have h4 := Nat.mul_le_mul h1 h3
          omega
        omega
      simp only [Polynomial.eval_sub, Polynomial.eval_X, Polynomial.eval_C, x0]
      omega
    rw [hprod_eq, hY, Nat.cast_mul, pow_two]
  let B : ℕ := 2 * k * (Δ + 1)
  have hB1 : 1 ≤ B := by dsimp [B]; nlinarith
  let f : ℕ → ℤ := fun j => F.coeff (2 * k - j)
  have hf_bound : ∀ j ≤ 2 * k, |(f j : ℚ)| ≤ (B : ℚ) ^ j := by
    intro j hj
    dsimp [f, B]
    have h1 := prod_linear_coeff_le hJwin j (by omega)
    rw [hJcard] at h1
    have hq : |(F.coeff (2 * k - j) : ℚ)| ≤ ((2 * k * Δ : ℕ) : ℚ) ^ j := by exact_mod_cast h1
    refine hq.trans (pow_le_pow_left₀ (Nat.cast_nonneg _) ?_ j)
    exact_mod_cast Nat.mul_le_mul_left (2 * k) (Nat.le_succ Δ)
  have hp_bound : ∀ j ≤ k, |sqrtCoeff f j| ≤ ((4 * B : ℕ) : ℚ) ^ j := by
    intro j hj
    have h1 := sqrtCoeff_abs_le f (B := (B : ℚ)) (Nat.cast_nonneg B) (fun i hi => hf_bound i (by omega)) j hj
    cases j with
    | zero => simpa using h1
    | succ m =>
      simp only [Nat.succ_ne_zero, ↓reduceIte] at h1
      rw [show m + 1 - 1 = m by omega] at h1
      have hcat : (catalan m : ℚ) ≤ (4 : ℚ) ^ (m + 1) := by
        have hle : catalan m ≤ 4 ^ (m + 1) :=
          (catalan_le_four_pow m).trans (Nat.pow_le_pow_right (by decide) (Nat.le_succ m))
        exact_mod_cast hle
      calc |sqrtCoeff f (m + 1)|
          ≤ (catalan m : ℚ) * (B : ℚ) ^ (m + 1) := h1
        _ ≤ (4 : ℚ) ^ (m + 1) * (B : ℚ) ^ (m + 1) :=
            mul_le_mul_of_nonneg_right hcat (pow_nonneg (Nat.cast_nonneg B) _)
        _ = ((4 * B : ℕ) : ℚ) ^ (m + 1) := by push_cast; rw [mul_pow]
  let D : ℤ := 2 ^ (2 * k - 1)
  have hDpos : 0 < D := pow_pos (by decide) _
  have hq_exists : ∀ j ≤ k, ∃ z : ℤ, (D : ℚ) * sqrtCoeff f j = (z : ℚ) := fun j hj => by
    dsimp [D]; push_cast; exact sqrtCoeff_int_fixed f hj
  let qz : ℕ → ℤ := fun j => if hj : j ≤ k then Classical.choose (hq_exists j hj) else 0
  have hqz_spec : ∀ j ≤ k, (qz j : ℚ) = (D : ℚ) * sqrtCoeff f j := by
    intro j hj
    dsimp [qz]; rw [dif_pos hj]; exact (Classical.choose_spec (hq_exists j hj)).symm
  have hqz0 : qz 0 = D := by
    apply Int.cast_injective (α := ℚ)
    rw [hqz_spec 0 (Nat.zero_le k), sqrtCoeff_zero, mul_one]
  have hqz_abs : ∀ j ≤ k, |qz j| ≤ D * ((4 * B : ℕ) : ℤ) ^ j := by
    intro j hj
    have hq : |(qz j : ℚ)| ≤ (D : ℚ) * ((4 * B : ℕ) : ℚ) ^ j := by
      rw [hqz_spec j hj, abs_mul, abs_of_pos (by exact_mod_cast hDpos : (0 : ℚ) < D)]
      exact mul_le_mul_of_nonneg_left (hp_bound j hj) (by exact_mod_cast hDpos.le)
    exact_mod_cast hq
  let Q : ℤ[X] := ∑ j ∈ Finset.range (k + 1), C (qz j) * Polynomial.X ^ (k - j)
  have hQ_coeff : ∀ m, Q.coeff m = if m ≤ k then qz (k - m) else 0 := by
    intro m
    dsimp [Q]
    rw [Polynomial.finsetSum_coeff]
    simp only [Polynomial.coeff_C_mul, Polynomial.coeff_X_pow, mul_ite, mul_one, mul_zero]
    by_cases hm : m ≤ k
    · rw [if_pos hm, Finset.sum_eq_single (k - m)]
      · simp [show k - (k - m) = m by omega]
      · intro j hj hne
        rw [Finset.mem_range] at hj
        rw [if_neg (by omega)]
      · intro hnm; exact absurd (Finset.mem_range.mpr (by omega)) hnm
    · rw [if_neg hm, Finset.sum_eq_zero]
      intro j hj
      rw [Finset.mem_range] at hj
      rw [if_neg (by omega)]
  let S : ℤ[X] := C (D ^ 2) * F - Q ^ 2
  have hF_deg : F.natDegree ≤ 2 * k := by
    dsimp [F]
    calc (∏ t ∈ J, (Polynomial.X - C t)).natDegree
        ≤ ∑ t ∈ J, (Polynomial.X - C t).natDegree := Polynomial.natDegree_prod_le _ _
      _ = ∑ _t ∈ J, 1 := Finset.sum_congr rfl (fun _ _ => Polynomial.natDegree_X_sub_C _)
      _ = J.card := by simp
      _ = 2 * k := hJcard
  have hF_monic : F.coeff (2 * k) = 1 := by
    have hmon : F.Monic := Polynomial.monic_prod_of_monic _ _ (fun _ _ => Polynomial.monic_X_sub_C _)
    have hdeg_eq : F.natDegree = 2 * k := by
      dsimp [F]
      rw [Polynomial.natDegree_prod_of_monic _ _ (fun _ _ => Polynomial.monic_X_sub_C _),
        Finset.sum_congr rfl (fun _ _ => Polynomial.natDegree_X_sub_C _)]
      simpa using hJcard
    rw [← hdeg_eq]
    exact hmon.leadingCoeff
  -- Exact cancellation of degrees `k .. 2*k` in `S = D^2 * F - Q^2`
  have hS_high : ∀ m, k ≤ m → S.coeff m = 0 := by
    intro m hm
    dsimp [S]
    rw [Polynomial.coeff_sub, Polynomial.coeff_C_mul, pow_two Q, Polynomial.coeff_mul,
      Finset.Nat.sum_antidiagonal_eq_sum_range_succ (fun a b => Q.coeff a * Q.coeff b) m]
    by_cases hgt : 2 * k < m
    · have hF0 : F.coeff m = 0 := Polynomial.coeff_eq_zero_of_natDegree_lt (by omega)
      have hQ0 : ∑ x ∈ Finset.range (m + 1), Q.coeff x * Q.coeff (m - x) = 0 := by
        apply Finset.sum_eq_zero
        intro x hx
        rw [Finset.mem_range] at hx
        by_cases h1 : x ≤ k
        · rw [hQ_coeff (m - x), if_neg (by omega), mul_zero]
        · rw [hQ_coeff x, if_neg h1, zero_mul]
      rw [hF0, mul_zero, hQ0, sub_zero]
    · let r := 2 * k - m
      have hrk : r ≤ k := by dsimp [r]; omega
      have hmr : m = 2 * k - r := by dsimp [r]; omega
      suffices hq : ((D ^ 2 * F.coeff m : ℤ) : ℚ) =
          ((∑ x ∈ Finset.range (m + 1), Q.coeff x * Q.coeff (m - x) : ℤ) : ℚ) by
        exact sub_eq_zero.mpr (Int.cast_injective (α := ℚ) hq)
      have hfilt : ∑ x ∈ Finset.range (m + 1), Q.coeff x * Q.coeff (m - x) =
          ∑ x ∈ (Finset.range (m + 1)).filter (fun x => x ≤ k ∧ m - x ≤ k),
            Q.coeff x * Q.coeff (m - x) := by
        symm
        apply Finset.sum_subset (Finset.filter_subset _ _)
        intro x _ hnf
        rw [Finset.mem_filter, not_and] at hnf
        have hnot : ¬(x ≤ k ∧ m - x ≤ k) := fun h => hnf (by assumption) h
        by_cases h1 : x ≤ k
        · rw [hQ_coeff (m - x), if_neg (fun h2 => hnot ⟨h1, h2⟩), mul_zero]
        · rw [hQ_coeff x, if_neg h1, zero_mul]
      have hsum_eq : ∑ x ∈ (Finset.range (m + 1)).filter (fun x => x ≤ k ∧ m - x ≤ k),
            Q.coeff x * Q.coeff (m - x) =
          ∑ i ∈ Finset.range (r + 1), qz i * qz (r - i) := by
        symm
        refine Finset.sum_bij (fun i _ => k - i)
          (fun i hi => by
            rw [Finset.mem_range] at hi
            rw [Finset.mem_filter, Finset.mem_range]
            exact ⟨by omega, by omega, by omega⟩)
          (fun i₁ hi₁ i₂ hi₂ heq => by
            rw [Finset.mem_range] at hi₁ hi₂
            omega)
          (fun x hx => by
            rw [Finset.mem_filter, Finset.mem_range] at hx
            exact ⟨k - x, Finset.mem_range.mpr (by omega), by omega⟩)
          (fun i hi => by
            rw [Finset.mem_range] at hi
            rw [hQ_coeff (k - i), hQ_coeff (m - (k - i)), if_pos (by omega), if_pos (by omega)]
            congr 1 <;> congr 1 <;> omega)
      rw [hfilt, hsum_eq, Int.cast_sum, Int.cast_mul, Int.cast_pow]
      have hterm : ∑ i ∈ Finset.range (r + 1), ((qz i * qz (r - i) : ℤ) : ℚ) =
          (D : ℚ) ^ 2 * ∑ i ∈ Finset.range (r + 1), sqrtCoeff f i * sqrtCoeff f (r - i) := by
        rw [Finset.mul_sum]
        apply Finset.sum_congr rfl
        intro i hi
        rw [Finset.mem_range] at hi
        rw [Int.cast_mul, hqz_spec i (by omega), hqz_spec (r - i) (by omega)]
        ring
      rw [hterm]
      congr 1
      cases hr_eq : r with
      | zero =>
        have hm2k : m = 2 * k := by omega
        rw [hm2k, hF_monic]
        simp [sqrtCoeff_zero]
      | succ j =>
        have hf_eq : F.coeff m = f (j + 1) := by dsimp [f]; rw [hmr, hr_eq]
        rw [hf_eq]
        -- Split `range (j + 2)` into `0`, `Fin j`, and `j + 1`!
        rw [Finset.sum_range_succ, Finset.sum_range_succ']
        simp only [Nat.sub_self, Nat.sub_zero, sqrtCoeff_zero, mul_one, one_mul]
        have hmid : ∑ x ∈ Finset.range j, sqrtCoeff f (x + 1) * sqrtCoeff f (j + 1 - (x + 1)) =
            ∑ i : Fin j, sqrtCoeff f (i.1 + 1) * sqrtCoeff f (j - i.1) := by
          simp only [Nat.succ_sub_succ_eq_sub]
          exact (Fin.sum_univ_eq_sum_range (fun x => sqrtCoeff f (x + 1) * sqrtCoeff f (j - x)) j).symm
        rw [hmid, sqrtCoeff_succ]
        ring
  -- `S ≠ 0` by distinct roots of `F`
  have hS_ne : S ≠ 0 := by
    dsimp [S]
    exact sub_ne_zero.mpr (prod_linear_ne_sq (Finset.card_pos.mp (by omega)) D hDpos.ne' Q)
  -- `S.natDegree < k`
  have hS_deg : S.natDegree < k := by
    by_contra! hge
    exact Polynomial.leadingCoeff_ne_zero.mpr hS_ne (hS_high S.natDegree hge)
  -- Uniform coefficient bound on `S`: `|S.coeff m| ≤ M_S`
  let M_S : ℤ := D ^ 2 * ((k + 1 : ℕ) : ℤ) * ((4 * B : ℕ) : ℤ) ^ (2 * k)
  have hMS_nn : 0 ≤ M_S := by positivity
  have hS_coeff_le : ∀ m, |S.coeff m| ≤ M_S := by
    intro m
    by_cases hm : k ≤ m
    · rw [hS_high m hm, abs_zero]; exact hMS_nn
    · let r := 2 * k - m
      have hr2k : r ≤ 2 * k := by dsimp [r]; omega
      have hmr : m = 2 * k - r := by dsimp [r]; omega
      dsimp [S]
      rw [Polynomial.coeff_sub, Polynomial.coeff_C_mul, pow_two Q, Polynomial.coeff_mul,
        Finset.Nat.sum_antidiagonal_eq_sum_range_succ (fun a b => Q.coeff a * Q.coeff b) m]
      have hF_le : |D ^ 2 * F.coeff m| ≤ D ^ 2 * ((4 * B : ℕ) : ℤ) ^ (2 * k) := by
        rw [abs_mul, abs_of_pos (pow_pos hDpos 2)]
        apply mul_le_mul_of_nonneg_left _ (pow_nonneg hDpos.le 2)
        have h1 : |(F.coeff (2 * k - r) : ℚ)| ≤ (B : ℚ) ^ r := hf_bound r hr2k
        rw [← hmr] at h1
        have h2 : (B : ℚ) ^ r ≤ ((4 * B : ℕ) : ℚ) ^ (2 * k) := by
          calc (B : ℚ) ^ r ≤ ((4 * B : ℕ) : ℚ) ^ r :=
                pow_le_pow_left₀ (Nat.cast_nonneg B) (by push_cast; linarith) r
            _ ≤ ((4 * B : ℕ) : ℚ) ^ (2 * k) :=
                pow_le_pow_right₀ (by exact_mod_cast (by omega : 1 ≤ 4 * B)) hr2k
        exact_mod_cast h1.trans h2
      have hQ2_le : |∑ x ∈ Finset.range (m + 1), Q.coeff x * Q.coeff (m - x)| ≤
          D ^ 2 * (k : ℤ) * ((4 * B : ℕ) : ℤ) ^ (2 * k) := by
        calc |∑ x ∈ Finset.range (m + 1), Q.coeff x * Q.coeff (m - x)|
            ≤ ∑ x ∈ Finset.range (m + 1), |Q.coeff x * Q.coeff (m - x)| :=
              Finset.abs_sum_le_sum_abs _ _
          _ ≤ ∑ _x ∈ Finset.range (m + 1), (D ^ 2 * ((4 * B : ℕ) : ℤ) ^ (2 * k)) := by
              apply Finset.sum_le_sum
              intro x hx
              rw [Finset.mem_range] at hx
              rw [abs_mul, hQ_coeff x, hQ_coeff (m - x), if_pos (by omega), if_pos (by omega)]
              have h1 := hqz_abs (k - x) (by omega)
              have h2 := hqz_abs (k - (m - x)) (by omega)
              have h3 := mul_le_mul h1 h2 (abs_nonneg _) (mul_nonneg hDpos.le (pow_nonneg (Nat.cast_nonneg _) _))
              have h4 : D * ((4 * B : ℕ) : ℤ) ^ (k - x) * (D * ((4 * B : ℕ) : ℤ) ^ (k - (m - x))) =
                  D ^ 2 * ((4 * B : ℕ) : ℤ) ^ ((k - x) + (k - (m - x))) := by rw [pow_add]; ring
              rw [h4] at h3
              refine h3.trans (mul_le_mul_of_nonneg_left ?_ (pow_nonneg hDpos.le 2))
              exact pow_le_pow_right₀ (by exact_mod_cast (by omega : 1 ≤ 4 * B)) (by omega)
          _ = ((m + 1 : ℕ) : ℤ) * (D ^ 2 * ((4 * B : ℕ) : ℤ) ^ (2 * k)) := by simp
          _ ≤ (k : ℤ) * (D ^ 2 * ((4 * B : ℕ) : ℤ) ^ (2 * k)) :=
              mul_le_mul_of_nonneg_right (by exact_mod_cast (show m + 1 ≤ k by omega)) (by positivity)
          _ = D ^ 2 * (k : ℤ) * ((4 * B : ℕ) : ℤ) ^ (2 * k) := by ring
      calc |D ^ 2 * F.coeff m - ∑ x ∈ Finset.range (m + 1), Q.coeff x * Q.coeff (m - x)|
          ≤ |D ^ 2 * F.coeff m| + |∑ x ∈ Finset.range (m + 1), Q.coeff x * Q.coeff (m - x)| :=
            abs_sub _ _
        _ ≤ D ^ 2 * ((4 * B : ℕ) : ℤ) ^ (2 * k) + D ^ 2 * (k : ℤ) * ((4 * B : ℕ) : ℤ) ^ (2 * k) :=
            add_le_add hF_le hQ2_le
        _ = M_S := by dsimp [M_S]; ring
  -- Compare `M_S` and `2 * k * M_S / D` against `rungeBound k Δ`:
  have hk_pow : k + 1 ≤ 2 ^ k := by
    have hall : ∀ m : ℕ, m + 1 ≤ 2 ^ m := by
      intro m
      induction m with
      | zero => decide
      | succ t ih => rw [pow_succ]; omega
    exact hall k
  have h4B : 4 * B = 8 * k * (Δ + 1) := by dsimp [B]; ring
  have h4BZ : (4 * (B : ℤ)) = 8 * (k : ℤ) * ((Δ : ℤ) + 1) := by dsimp [B]; ring
  have hMS_le_runge : M_S + 2 ≤ (rungeBound k Δ : ℤ) := by
    dsimp [M_S, D, rungeBound]
    rw [h4BZ]
    have h2 : (2 : ℤ) ^ (4 * k - 2) * ((k : ℤ) + 1) ≤ 2 ^ (5 * k) := by
      calc (2 : ℤ) ^ (4 * k - 2) * ((k : ℤ) + 1)
          ≤ 2 ^ (4 * k - 2) * 2 ^ k :=
            mul_le_mul_of_nonneg_left (by exact_mod_cast hk_pow) (by positivity)
        _ = 2 ^ ((4 * k - 2) + k) := (pow_add 2 _ _).symm
        _ ≤ 2 ^ (5 * k) := pow_le_pow_right₀ (by decide) (by omega)
    have h3 : (2 ^ (2 * k - 1) : ℤ) ^ 2 * ((k : ℤ) + 1) ≤ 2 ^ (5 * k) := by
      rwa [← pow_mul, show (2 * k - 1) * 2 = 4 * k - 2 by omega]
    have h4 := mul_le_mul_of_nonneg_right h3 (pow_nonneg (by positivity : (0 : ℤ) ≤ 8 * (k : ℤ) * ((Δ : ℤ) + 1)) (2 * k))
    linarith
  -- Step A: `S.eval x0 ≠ 0`
  have hSeval_ne : S.eval x0 ≠ 0 := eval_nonzero_of_gt hS_ne hMS_nn hS_coeff_le (by omega)
  -- Step B: `Q.eval x0 > |S.eval x0|` and `0 < Q.eval x0`
  have hX_pos : 0 < x0 := by
    have : (0 : ℤ) ≤ (rungeBound k Δ : ℤ) := Nat.cast_nonneg _
    omega
  have hX_big_Q : 2 * (k : ℤ) * ((4 * B : ℕ) : ℤ) ^ k ≤ x0 := by
    have h1 : (2 : ℕ) * k ≤ 2 ^ (5 * k) := by
      have : 2 * k ≤ 2 * 2 ^ k := Nat.mul_le_mul_left 2 (by omega : k ≤ 2 ^ k)
      calc 2 * k ≤ 2 ^ (k + 1) := by rw [pow_succ']; exact this
        _ ≤ 2 ^ (5 * k) := Nat.pow_le_pow_right (by decide) (by omega)
    have h2 : (4 * B) ^ k ≤ (8 * k * (Δ + 1)) ^ (2 * k) := by
      rw [h4B]; exact Nat.pow_le_pow_right (by omega) (by omega)
    have h3 : 2 * k * (4 * B) ^ k ≤ rungeBound k Δ := by
      dsimp [rungeBound]; exact (Nat.mul_le_mul h1 h2).trans (Nat.le_add_right _ 2)
    have h4 : (2 * (k : ℤ) * ((4 * B : ℕ) : ℤ) ^ k) ≤ (rungeBound k Δ : ℤ) := by exact_mod_cast h3
    omega
  have hQ_lower : D * x0 ^ k ≤ 2 * Q.eval x0 := by
    have hQeval : Q.eval x0 = D * x0 ^ k + ∑ m ∈ Finset.range k, Q.coeff m * x0 ^ m := by
      have hdegQ : Q.natDegree ≤ k := by
        dsimp [Q]
        refine (Polynomial.natDegree_sum_le _ _).trans ?_
        rw [Finset.fold_max_le]
        refine ⟨Nat.zero_le k, fun j hj => ?_⟩
        exact (Polynomial.natDegree_C_mul_X_pow_le _ _).trans (by omega)
      rw [Polynomial.eval_eq_sum_range' (show Q.natDegree < k + 1 by omega),
        Finset.sum_range_succ, add_comm, hQ_coeff k, if_pos (le_refl k), Nat.sub_self, hqz0]
    have htail : |∑ m ∈ Finset.range k, Q.coeff m * x0 ^ m| ≤
        (k : ℤ) * D * ((4 * B : ℕ) : ℤ) ^ k * x0 ^ (k - 1) := by
      calc |∑ m ∈ Finset.range k, Q.coeff m * x0 ^ m|
          ≤ ∑ m ∈ Finset.range k, |Q.coeff m * x0 ^ m| := Finset.abs_sum_le_sum_abs _ _
        _ ≤ ∑ _m ∈ Finset.range k, (D * ((4 * B : ℕ) : ℤ) ^ k * x0 ^ (k - 1)) := by
            apply Finset.sum_le_sum
            intro m hm
            rw [Finset.mem_range] at hm
            rw [abs_mul, abs_of_pos (pow_pos hX_pos m), hQ_coeff m, if_pos (by omega)]
            have h1 := hqz_abs (k - m) (by omega)
            have h2 : ((4 * B : ℕ) : ℤ) ^ (k - m) ≤ ((4 * B : ℕ) : ℤ) ^ k :=
              pow_le_pow_right₀ (by exact_mod_cast (by omega : 1 ≤ 4 * B)) (by omega)
            have h3 : x0 ^ m ≤ x0 ^ (k - 1) := pow_le_pow_right₀ (by omega) (by omega)
            exact mul_le_mul (h1.trans (mul_le_mul_of_nonneg_left h2 hDpos.le)) h3
              (pow_nonneg hX_pos.le m) (mul_nonneg hDpos.le (pow_nonneg (Nat.cast_nonneg _) _))
        _ = (k : ℤ) * D * ((4 * B : ℕ) : ℤ) ^ k * x0 ^ (k - 1) := by simp; ring
    have hhalf : 2 * ((k : ℤ) * D * ((4 * B : ℕ) : ℤ) ^ k * x0 ^ (k - 1)) ≤ D * x0 ^ k := by
      have hpow : x0 ^ k = x0 * x0 ^ (k - 1) := by
        conv_lhs => rw [show k = (k - 1) + 1 by omega, pow_succ, mul_comm]
      rw [hpow]
      have := mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hX_big_Q hDpos.le)
        (pow_nonneg hX_pos.le (k - 1))
      linarith
    have hlow := (abs_le.mp htail).1
    linarith
  have hS_upper : |S.eval x0| ≤ (k : ℤ) * M_S * x0 ^ (k - 1) := by
    rw [Polynomial.eval_eq_sum_range' hS_deg]
    calc |∑ m ∈ Finset.range k, S.coeff m * x0 ^ m|
        ≤ ∑ m ∈ Finset.range k, |S.coeff m * x0 ^ m| := Finset.abs_sum_le_sum_abs _ _
      _ ≤ ∑ _m ∈ Finset.range k, (M_S * x0 ^ (k - 1)) := by
          apply Finset.sum_le_sum
          intro m hm
          rw [Finset.mem_range] at hm
          rw [abs_mul, abs_of_pos (pow_pos hX_pos m)]
          exact mul_le_mul (hS_coeff_le m) (pow_le_pow_right₀ (by omega) (by omega))
            (pow_nonneg hX_pos.le m) hMS_nn
      _ = (k : ℤ) * M_S * x0 ^ (k - 1) := by simp; ring
  have hdom : 2 * ((k : ℤ) * M_S * x0 ^ (k - 1)) < D * x0 ^ k := by
    have hpow : x0 ^ k = x0 * x0 ^ (k - 1) := by
      conv_lhs => rw [show k = (k - 1) + 1 by omega, pow_succ, mul_comm]
    rw [hpow]
    have hcoef : 2 * (k : ℤ) * M_S ≤ D * (rungeBound k Δ : ℤ) := by
      dsimp [M_S, D, rungeBound]
      rw [h4BZ]
      have h1 : 2 * k * (k + 1) ≤ 2 ^ (3 * k + 1) := by
        have hk2 : k ≤ 2 ^ k := Nat.le_of_lt (Nat.lt_two_pow_self)
        calc 2 * k * (k + 1) ≤ 2 * 2 ^ k * 2 ^ k := by
              nlinarith only [hk_pow, hk2]
          _ = 2 ^ (2 * k + 1) := by rw [mul_assoc, ← pow_add, ← two_mul, ← pow_succ']
          _ ≤ 2 ^ (3 * k + 1) := Nat.pow_le_pow_right (by decide) (by omega)
      have h2 : (2 : ℤ) * (k : ℤ) * ((2 : ℤ) ^ (2 * k - 1)) ^ 2 * ((k : ℤ) + 1) ≤
          (2 : ℤ) ^ (2 * k - 1) * (2 : ℤ) ^ (5 * k) := by
        have hstep : (2 : ℤ) * (k : ℤ) * ((k : ℤ) + 1) * (2 : ℤ) ^ (2 * k - 1) ≤
            (2 : ℤ) ^ (5 * k) := by
          calc (2 : ℤ) * (k : ℤ) * ((k : ℤ) + 1) * (2 : ℤ) ^ (2 * k - 1)
              ≤ (2 : ℤ) ^ (3 * k + 1) * (2 : ℤ) ^ (2 * k - 1) :=
                mul_le_mul_of_nonneg_right (by exact_mod_cast h1) (by positivity)
            _ = (2 : ℤ) ^ ((3 * k + 1) + (2 * k - 1)) := (pow_add 2 _ _).symm
            _ = (2 : ℤ) ^ (5 * k) := by congr 1; omega
        have := mul_le_mul_of_nonneg_left hstep (by positivity : (0 : ℤ) ≤ 2 ^ (2 * k - 1))
        linarith only [this]
      have h3 := mul_le_mul_of_nonneg_right h2 (pow_nonneg (by positivity : (0 : ℤ) ≤ 8 * (k : ℤ) * ((Δ : ℤ) + 1)) (2 * k))
      have hD0' : (0 : ℤ) ≤ 2 * (2 : ℤ) ^ (2 * k - 1) := by positivity
      linarith only [h3, hD0']
    have hlt : 2 * (k : ℤ) * M_S < D * x0 := lt_of_le_of_lt hcoef (mul_lt_mul_of_pos_left hX hDpos)
    have := mul_lt_mul_of_pos_right hlt (pow_pos hX_pos (k - 1))
    linarith
  have hQ_pos : 0 < Q.eval x0 := by
    have : 0 < D * x0 ^ k := mul_pos hDpos (pow_pos hX_pos k)
    linarith
  have hS_lt_Q : |S.eval x0| < Q.eval x0 := by linarith
  have hfact : (D * (Y : ℤ) - Q.eval x0) * (D * (Y : ℤ) + Q.eval x0) = S.eval x0 := by
    have hev : S.eval x0 = D ^ 2 * F.eval x0 - (Q.eval x0) ^ 2 := by
      dsimp [S]; simp
    rw [hev, hFeval]; ring
  have hdiff_ne : D * (Y : ℤ) - Q.eval x0 ≠ 0 := by
    intro h0; rw [h0, zero_mul] at hfact; exact hSeval_ne hfact.symm
  have h1 : 1 ≤ |D * (Y : ℤ) - Q.eval x0| := Int.one_le_abs hdiff_ne
  have h2 : Q.eval x0 ≤ D * (Y : ℤ) + Q.eval x0 := by
    have : 0 ≤ D * (Y : ℤ) := mul_nonneg hDpos.le (Nat.cast_nonneg Y)
    linarith
  have h3 : Q.eval x0 ≤ |D * (Y : ℤ) - Q.eval x0| * |D * (Y : ℤ) + Q.eval x0| := by
    rw [abs_of_pos (by linarith : 0 < D * (Y : ℤ) + Q.eval x0)]
    nlinarith
  rw [← abs_mul, hfact] at h3
  linarith

/-! ## Part 3: Main 𝔽₂ Affine-Independence Theorem for Square/Unit Escapes -/

theorem f2_affine_independence_escapes {P I : Finset ℕ} {k Δ a n : ℕ}
    (hk : 1 ≤ k) (hcard : I.card = 2 * k)
    (hwin : ∀ h ∈ I, a ≤ h ∧ h ≤ a + Δ)
    (hn : a + rungeBound k Δ < n)
    (hsmooth : ∀ h ∈ I, ∃ s u : ℕ, n - h = s * u ^ 2 ∧ ∀ p ∈ s.primeFactors, p ∈ P) :
    I.fold symmDiff ∅ (fun h => paritySupport P (n - h)) ≠ ∅ := by
  intro hemp
  have hlt : ∀ h ∈ I, h < n := by
    intro h hh
    obtain ⟨_, h2⟩ := hwin h hh
    have hΔle : Δ ≤ rungeBound k Δ := by
      dsimp [rungeBound]
      have h1 : 1 ≤ 2 ^ (5 * k) := Nat.one_le_pow _ _ (by decide)
      have h2' : Δ + 1 ≤ 8 * k * (Δ + 1) := Nat.le_mul_of_pos_left _ (by omega)
      have h3 : 8 * k * (Δ + 1) ≤ (8 * k * (Δ + 1)) ^ (2 * k) := Nat.le_self_pow (by omega) _
      have := Nat.mul_le_mul h1 h3
      omega
    omega
  have hprod_ne : (∏ h ∈ I, (n - h)) ≠ 0 :=
    Finset.prod_ne_zero_iff.mpr (fun h hh => by have := hlt h hh; omega)
  have hsq : IsSquare (∏ h ∈ I, (n - h)) := by
    apply isSquare_of_forall_even_fac hprod_ne
    intro p
    rw [Nat.factorization_prod (fun h hh => by have := hlt h hh; omega), Finsupp.finsetSum_apply]
    by_cases hp : p ∈ P
    · rw [← Nat.not_odd_iff_even, odd_sum_iff_mem_fold_symmDiff I (fun h => n - h) p P hp, hemp]
      simp
    · have hsub_even : ∀ K : Finset ℕ, K ⊆ I → Even (∑ h ∈ K, (n - h).factorization p) := by
        intro K
        induction K using Finset.induction_on with
        | empty => intro _; simp
        | insert x s hx ih =>
          intro hKI
          rw [Finset.sum_insert hx]
          obtain ⟨s0, u0, heq, hs0⟩ := hsmooth x (hKI (Finset.mem_insert_self x s))
          exact (even_fac_outside (by have := hlt x (hKI (Finset.mem_insert_self x s)); omega) heq hs0 hp).add
            (ih (fun y hy => hKI (Finset.mem_insert_of_mem hy)))
      exact hsub_even I (Finset.Subset.refl I)
  exact no_even_distinct_prod_square hk hcard hwin hn hsq

/-- **Corollary (At Most `|P| + 1` Square/Unit Escapes in Any Window)**:
For ANY finite set of primes `P`, ANY window `[a, a + Δ]`, and ANY
`n > a + rungeBound ((P.card + 2) / 2) Δ`, at most `|P| + 1` shifts in `[a, a + Δ]` can have a
square or unit prime-to-`P` cofactor, regardless of all valuation upgrades on `P`. -/
theorem at_most_card_plus_one_escapes {P S : Finset ℕ} {Δ a n : ℕ}
    (hwin : ∀ h ∈ S, a ≤ h ∧ h ≤ a + Δ)
    (hn : a + rungeBound ((P.card + 2) / 2) Δ < n)
    (hsmooth : ∀ h ∈ S, ∃ s u : ℕ, n - h = s * u ^ 2 ∧ ∀ p ∈ s.primeFactors, p ∈ P) :
    S.card ≤ P.card + 1 := by
  by_contra! hbig
  have hK : 1 ≤ (P.card + 2) / 2 := by omega
  have hlt : ∀ h ∈ S, h < n := by
    intro h hh
    obtain ⟨_, h2⟩ := hwin h hh
    have hΔle : Δ ≤ rungeBound ((P.card + 2) / 2) Δ := by
      dsimp [rungeBound]
      have h1 : 1 ≤ 2 ^ (5 * ((P.card + 2) / 2)) := Nat.one_le_pow _ _ (by decide)
      have h2' : Δ + 1 ≤ 8 * ((P.card + 2) / 2) * (Δ + 1) := Nat.le_mul_of_pos_left _ (by omega)
      have h3 : 8 * ((P.card + 2) / 2) * (Δ + 1) ≤
          (8 * ((P.card + 2) / 2) * (Δ + 1)) ^ (2 * ((P.card + 2) / 2)) :=
        Nat.le_self_pow (by omega) _
      have := Nat.mul_le_mul h1 h3
      omega
    omega
  obtain ⟨I, hIS, hIne, ⟨k, hk_eq⟩, hIcard, hsq⟩ :=
    even_square_product_of_smooth_squares hbig hlt hsmooth
  have hk1 : 1 ≤ k := by have := Finset.card_pos.mpr hIne; omega
  have hkle : k ≤ (P.card + 2) / 2 := by omega
  have hmono : rungeBound k Δ ≤ rungeBound ((P.card + 2) / 2) Δ := by
    dsimp [rungeBound]
    have h1 : 2 ^ (5 * k) ≤ 2 ^ (5 * ((P.card + 2) / 2)) :=
      Nat.pow_le_pow_right (by decide) (by omega)
    have h2 : (8 * k * (Δ + 1)) ^ (2 * k) ≤
        (8 * ((P.card + 2) / 2) * (Δ + 1)) ^ (2 * ((P.card + 2) / 2)) :=
      (Nat.pow_le_pow_left (by nlinarith) _).trans
        (Nat.pow_le_pow_right (by nlinarith) (by omega))
    exact Nat.add_le_add_right (Nat.mul_le_mul h1 h2) 2
  exact no_even_distinct_prod_square hk1 (by omega : I.card = 2 * k)
    (fun h hh => hwin h (hIS hh)) (by omega) hsq

end Erdos647AffineF2

#print axioms Erdos647AffineF2.even_square_product_of_smooth_squares
#print axioms Erdos647AffineF2.no_even_distinct_prod_square
#print axioms Erdos647AffineF2.f2_affine_independence_escapes
#print axioms Erdos647AffineF2.at_most_card_plus_one_escapes
