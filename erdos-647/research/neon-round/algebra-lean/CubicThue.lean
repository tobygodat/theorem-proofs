import Mathlib
import ExpandedShifts

/-!
# Effective Baker–Padé Cubic Thue Equations and Five New `√n`-Primes for Erdős–Selfridge #647

Proves, completely from first principles (zero power series, zero Beta integrals, zero complex
analysis, zero logarithms, zero `native_decide`, zero `sorry`), the effective Baker–Padé
irrationality measure theorem for `(Y / X)^(1/3)` via:
1. Closed-form Padé polynomials `P_r, Q_r ∈ ℚ[X]` (in both `z`-form and positive binomial `t = 1-z` form),
2. An 8-line arithmetic-progression integrality proof (`3^(r + ⌊r/2⌋) * X^r * P_r(k/X) ∈ ℤ`,
   sharpened to `3^⌊r/2⌋ * X^r` when `3 ∣ k`),
3. The 1-line term-by-term hypergeometric polynomial ODE and Abel identity `D_r(z) = d_r z^(2r)`,
4. Cauchy's Mean Value Theorem (`exists_ratio_hasDerivAt_eq_ratio_slope`), giving the sharp
   explicit remainder bound `0 < P_r(z) - (1-z)^(1/3) Q_r(z) ≤ (z / (3*(1-z))) * (z^2 / (4*(1-z)))^r`,
5. Non-vanishing Wronskian `P_r(z) Q_{r+1}(z) - P_{r+1}(z) Q_r(z) = w_r z^(2r+1) > 0`,
6. Pure natural-number-exponent effective Baker–Padé upper bound `q ≤ Q_max`,
7. A 6-line unimodular Farey/convergent bracketing elimination eliminating all `1 ≤ q ≤ Q_max`.

Instantiating this single generic theorem on 6 irreducible binary cubic Thue equations gives:
- `no_sol_1_4_3`   : `∀ p q ≥ 1, p^3 ≠ 4*q^3 + 3`   (rules out `(7,28)` and `(15,60)` simultaneous cubes!)
- `only_sol_1_6_5` : `∀ p q ≥ 1, p^3 = 6*q^3 + 5 → p = 467 ∧ q = 257` (rules out `(7,42)` for `n > 10^22`!)
- `no_sol_3_4_1`   : `∀ p q ≥ 1, 3*p^3 ≠ 4*q^3 + 1`  (rules out `(21,28)`!)
- `no_sol_7_12_5`  : `∀ p q ≥ 1, 7*p^3 ≠ 12*q^3 + 5` (rules out `(21,36)`!)
- `no_sol_5_12_7`  : `∀ p q ≥ 1, 5*p^3 ≠ 12*q^3 + 7` (rules out `(15,36)`!)
- `no_sol_5_14_9`  : `∀ p q ≥ 1, 5*p^3 ≠ 14*q^3 + 9` (rules out `(15,42)`!)

**Headline Erdős–Selfridge Consequence (`five_sqrt_primes`)**:
For every candidate `n > 10^22`, `{7,14,28}` and `{15,30,60}` are complete conflict triangles (`K₃`)
alongside `(21,42)`, forcing **at least 5 distinct multiplicity-1 primes `p ≥ c √n`** among
`{7,14,15,21,28,30,42,60}` (improving `Paired.lean`'s 3 new primes to **5**, total **19** primes `≥ c √n`).
-/

open Finset Polynomial Set

namespace Erdos647CubicThue

/-! ## Section 1: Elementary 3-adic valuation & arithmetic-progression integrality -/

def exp3 (n : ℕ) : ℕ :=
  if h : n ≠ 0 ∧ 3 ∣ n then exp3 (n / 3) + 1 else 0
termination_by n
decreasing_by
  have h1 : 0 < n := Nat.pos_of_ne_zero h.1
  omega

def strip3 (n : ℕ) : ℕ := n / 3 ^ exp3 n

private lemma exp3_zero : exp3 0 = 0 := by unfold exp3; simp

private lemma exp3_of_not_dvd {n : ℕ} (h : ¬3 ∣ n) : exp3 n = 0 := by
  unfold exp3; simp [h]

private lemma exp3_mul_three {n : ℕ} (hn : n ≠ 0) : exp3 (3 * n) = exp3 n + 1 := by
  conv_lhs => unfold exp3
  have h1 : 3 * n ≠ 0 ∧ 3 ∣ 3 * n := ⟨by omega, dvd_mul_right 3 n⟩
  rw [dif_pos h1, Nat.mul_div_cancel_left n (by decide)]

private lemma pow_exp3_dvd (n : ℕ) : 3 ^ exp3 n ∣ n := by
  induction n using Nat.strong_induction_on with
  | h m ih =>
    by_cases h : m ≠ 0 ∧ 3 ∣ m
    · conv_lhs => unfold exp3
      rw [dif_pos h, pow_succ]
      obtain ⟨k, rfl⟩ := h.2
      rw [Nat.mul_div_cancel_left k (by decide), mul_comm _ 3]
      exact Nat.mul_dvd_mul_left 3 (ih k (by omega))
    · unfold exp3; rw [dif_neg h, pow_zero]; exact one_dvd m

private lemma exp3_mul_strip3 (n : ℕ) : 3 ^ exp3 n * strip3 n = n :=
  Nat.mul_div_cancel' (pow_exp3_dvd n)

private lemma not_three_dvd_strip3 {n : ℕ} (hn : n ≠ 0) : ¬3 ∣ strip3 n := by
  induction n using Nat.strong_induction_on with
  | h m ih =>
    by_cases h3 : 3 ∣ m
    · obtain ⟨k, rfl⟩ := h3
      have hk : k ≠ 0 := by omega
      have heq : strip3 (3 * k) = strip3 k := by
        dsimp [strip3]
        rw [exp3_mul_three hk, pow_succ', Nat.mul_div_mul_left _ _ (by decide)]
      rw [heq]
      exact ih k (by omega) hk
    · dsimp [strip3]
      rw [exp3_of_not_dvd h3, pow_zero, Nat.div_one]
      exact h3

private lemma coprime_three_strip3 {n : ℕ} (hn : n ≠ 0) : Nat.Coprime 3 (strip3 n) :=
  (by decide : Nat.Prime 3).coprime_iff_not_dvd.mpr (not_three_dvd_strip3 hn)

private lemma exp3_mul_of_not_dvd {a b : ℕ} (ha : a ≠ 0) (hb : b ≠ 0) (h3 : ¬3 ∣ a) :
    exp3 (a * b) = exp3 b := by
  induction b using Nat.strong_induction_on with
  | h l ihl =>
    by_cases h3l : 3 ∣ l
    · obtain ⟨k, rfl⟩ := h3l
      have hk : k ≠ 0 := by omega
      rw [mul_left_comm, exp3_mul_three (Nat.mul_ne_zero ha hk), exp3_mul_three hk,
        ihl k (by omega) hk]
    · have hnd : ¬3 ∣ a * l := fun hd =>
        ((by decide : Nat.Prime 3).dvd_mul.mp hd).elim h3 h3l
      rw [exp3_of_not_dvd hnd, exp3_of_not_dvd h3l]

private lemma exp3_mul {a b : ℕ} (ha : a ≠ 0) (hb : b ≠ 0) :
    exp3 (a * b) = exp3 a + exp3 b := by
  induction a using Nat.strong_induction_on with
  | h m ih =>
    by_cases h3 : 3 ∣ m
    · obtain ⟨k, rfl⟩ := h3
      have hk : k ≠ 0 := by omega
      rw [mul_assoc, exp3_mul_three (Nat.mul_ne_zero hk hb), exp3_mul_three hk, ih k (by omega) hk]
      omega
    · rw [exp3_of_not_dvd h3, zero_add, exp3_mul_of_not_dvd ha hb h3]

private lemma exp3_one : exp3 1 = 0 := exp3_of_not_dvd (by decide)

private lemma exp3_factorial_rec (j : ℕ) : exp3 j.factorial = j / 3 + exp3 (j / 3).factorial := by
  induction j with
  | zero => simp [exp3_one]
  | succ m ih =>
    rw [Nat.factorial_succ, exp3_mul (Nat.succ_ne_zero m) (Nat.factorial_ne_zero m), ih,
      Nat.succ_eq_add_one]
    by_cases h3 : 3 ∣ m + 1
    · obtain ⟨q, hq⟩ := h3
      have hqpos : 0 < q := by omega
      have hm1 : (m + 1) / 3 = q := by rw [hq, Nat.mul_div_cancel_left q (by decide)]
      have hm0 : m / 3 = q - 1 := by omega
      have hfac : q.factorial = q * (q - 1).factorial := by
        cases q with
        | zero => omega
        | succ t => simp [Nat.factorial_succ]
      rw [hm1, hm0, hq, exp3_mul_three hqpos.ne', hfac,
        exp3_mul hqpos.ne' (Nat.factorial_ne_zero _)]
      omega
    · have hdiv : (m + 1) / 3 = m / 3 := by omega
      rw [exp3_of_not_dvd h3, hdiv, zero_add]

private lemma exp3_factorial_le (j : ℕ) : 2 * exp3 j.factorial ≤ j := by
  induction j using Nat.strong_induction_on with
  | h n ih =>
    rw [exp3_factorial_rec]
    cases n with
    | zero => simp [exp3_one]
    | succ m =>
      have hlt : (m + 1) / 3 < m + 1 := by omega
      have hrec := ih ((m + 1) / 3) hlt
      omega

/-- **8-Line Arithmetic-Progression Divisibility**:
For EVERY `a : ℤ` and `j : ℕ`, the prime-to-3 part `strip3 (j!)` divides `∏_{i=0}^{j-1} (a - 3i)`. -/
private lemma dvd_poch3_strip3 (a : ℤ) (j : ℕ) :
    (strip3 j.factorial : ℤ) ∣ ∏ i ∈ Finset.range j, (a - 3 * (i : ℤ)) := by
  let d : ℕ := strip3 j.factorial
  have hd_pos : 0 < d := by
    have hfac := exp3_mul_strip3 j.factorial
    have hpos : 0 < j.factorial := Nat.factorial_pos j
    by_contra! hz
    have h0 : strip3 j.factorial = 0 := by dsimp [d] at hz; omega
    rw [h0, mul_zero] at hfac; omega
  have hcop : Nat.Coprime 3 d := coprime_three_strip3 (Nat.factorial_ne_zero j)
  have hbez := Nat.gcd_eq_gcd_ab 3 d
  rw [hcop.gcd_eq_one] at hbez
  let u : ℤ := Nat.gcdA 3 d
  let v : ℤ := Nat.gcdB 3 d
  have h3u : (3 : ℤ) * u ≡ 1 [ZMOD (d : ℤ)] := by
    rw [Int.modEq_iff_dvd]
    push_cast at hbez
    exact ⟨v, by dsimp [u, v]; linarith only [hbez]⟩
  have hdz : (0 : ℤ) < (d : ℤ) := by exact_mod_cast hd_pos
  let rem : ℤ := (u * a) % (d : ℤ)
  have hrem_nn : 0 ≤ rem := Int.emod_nonneg (u * a) hdz.ne'
  let m : ℕ := rem.toNat + d * j
  have hm_ge : j ≤ m := by dsimp [m]; nlinarith [hd_pos]
  have hm_mod : (m : ℤ) ≡ u * a [ZMOD (d : ℤ)] := by
    have h1 : (m : ℤ) = rem + (d : ℤ) * (j : ℤ) := by
      dsimp [m]; rw [Int.toNat_of_nonneg hrem_nn]
    rw [h1]
    have h2 : rem ≡ u * a [ZMOD (d : ℤ)] := Int.mod_modEq (u * a) (d : ℤ)
    have h3 : (d : ℤ) * (j : ℤ) ≡ 0 [ZMOD (d : ℤ)] := Int.modEq_zero_iff_dvd.mpr (dvd_mul_right _ _)
    simpa using h2.add h3
  have hterm : ∀ i ∈ Finset.range j,
      a - 3 * (i : ℤ) ≡ 3 * ((m - i : ℕ) : ℤ) [ZMOD (d : ℤ)] := by
    intro i hi
    rw [Finset.mem_range] at hi
    have hsub : ((m - i : ℕ) : ℤ) = (m : ℤ) - (i : ℤ) := Int.ofNat_sub (by omega)
    rw [hsub]
    have h1 : (3 : ℤ) * ((m : ℤ) - (i : ℤ)) ≡ (3 : ℤ) * (u * a - (i : ℤ)) [ZMOD (d : ℤ)] :=
      (hm_mod.sub_right (i : ℤ)).mul_left 3
    have h2 : (3 : ℤ) * (u * a - (i : ℤ)) = ((3 : ℤ) * u) * a - 3 * (i : ℤ) := by ring
    have h3 : ((3 : ℤ) * u) * a - 3 * (i : ℤ) ≡ 1 * a - 3 * (i : ℤ) [ZMOD (d : ℤ)] :=
      (h3u.mul_right a).sub_right (3 * (i : ℤ))
    rw [one_mul] at h3
    exact (h1.trans (h2 ▸ h3)).symm
  have hprod : ∏ i ∈ Finset.range j, (a - 3 * (i : ℤ)) ≡
      ∏ i ∈ Finset.range j, ((3 : ℤ) * ((m - i : ℕ) : ℤ)) [ZMOD (d : ℤ)] := by
    have hgen : ∀ k ≤ j, ∏ i ∈ Finset.range k, (a - 3 * (i : ℤ)) ≡
        ∏ i ∈ Finset.range k, ((3 : ℤ) * ((m - i : ℕ) : ℤ)) [ZMOD (d : ℤ)] := by
      intro k
      induction k with
      | zero => intro _; simp [Int.ModEq.refl]
      | succ t iht =>
        intro htj
        rw [Finset.prod_range_succ, Finset.prod_range_succ]
        exact (iht (by omega)).mul (hterm t (Finset.mem_range.mpr (by omega)))
    exact hgen j (le_refl j)
  have hprod_eq : ∏ i ∈ Finset.range j, ((3 : ℤ) * ((m - i : ℕ) : ℤ)) =
      (3 : ℤ) ^ j * ((m.descFactorial j : ℕ) : ℤ) := by
    rw [Finset.prod_mul_distrib, Finset.prod_const, Finset.card_range, ← Nat.cast_prod,
      Nat.descFactorial_eq_prod_range]
  have hdvd_rhs : (d : ℤ) ∣ ∏ i ∈ Finset.range j, ((3 : ℤ) * ((m - i : ℕ) : ℤ)) := by
    rw [hprod_eq, Nat.descFactorial_eq_factorial_mul_choose, Nat.cast_mul]
    have hd_fac : d ∣ j.factorial := ⟨3 ^ exp3 j.factorial, by rw [mul_comm, exp3_mul_strip3]⟩
    exact dvd_mul_of_dvd_right (dvd_mul_of_dvd_left (Int.ofNat_dvd.mpr hd_fac) _) _
  exact Int.modEq_zero_iff_dvd.mp (hprod.trans (Int.modEq_zero_iff_dvd.mpr hdvd_rhs))

/-! ## Section 2: Padé Polynomials `P_r, Q_r`, Positive `t`-Form, ODE, Abel, Cauchy MVT, Wronskian -/

private lemma ring_choose_eq_prod (a : ℚ) (j : ℕ) :
    Ring.choose a j = (∏ i ∈ Finset.range j, (a - (i : ℚ))) / (j.factorial : ℚ) := by
  have hdesc : (descPochhammer ℤ j).smeval a = ∏ i ∈ Finset.range j, (a - (i : ℚ)) := by
    induction j with
    | zero => simp
    | succ m ih =>
      rw [descPochhammer_succ_right, Polynomial.smeval_mul, ih, Finset.prod_range_succ]
      simp [Polynomial.smeval_sub, Polynomial.smeval_X, Polynomial.smeval_natCast]
  have h := Ring.descPochhammer_eq_factorial_smul_choose a j
  rw [nsmul_eq_mul, hdesc] at h
  have hfj : (j.factorial : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.factorial_ne_zero j)
  field_simp [hfj]
  linarith only [h]

private lemma ring_choose_succ_mul (a : ℚ) (j : ℕ) :
    ((j + 1 : ℕ) : ℚ) * Ring.choose a (j + 1) = (a - (j : ℚ)) * Ring.choose a j := by
  rw [ring_choose_eq_prod, ring_choose_eq_prod, Finset.prod_range_succ, Nat.factorial_succ]
  have hfj : (j.factorial : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.factorial_ne_zero j)
  have hj1 : ((j + 1 : ℕ) : ℚ) ≠ 0 := by positivity
  push_cast
  field_simp [hfj, hj1]

/-- General Padé polynomial family `H_poly r s = ∑_{j=0}^r C(2r-j, r) * choose(r+s, j) * (-X)^j`. -/
noncomputable def H_poly (r : ℕ) (s : ℚ) : ℚ[X] :=
  ∑ j ∈ Finset.range (r + 1),
    C ((Nat.choose (2 * r - j) r : ℚ) * Ring.choose ((r : ℚ) + s) j * (-1) ^ j) * X ^ j

noncomputable def P_poly (r : ℕ) : ℚ[X] := H_poly r (1 / 3)
noncomputable def Q_poly (r : ℕ) : ℚ[X] := H_poly r (-1 / 3)

private lemma H_poly_coeff (r : ℕ) (s : ℚ) (j : ℕ) :
    (H_poly r s).coeff j =
      if j ≤ r then (Nat.choose (2 * r - j) r : ℚ) * Ring.choose ((r : ℚ) + s) j * (-1) ^ j
      else 0 := by
  dsimp [H_poly]
  rw [Polynomial.finsetSum_coeff]
  simp only [Polynomial.coeff_C_mul, Polynomial.coeff_X_pow, mul_ite, mul_one, mul_zero]
  by_cases hj : j ≤ r
  · rw [if_pos hj, Finset.sum_eq_single j]
    · simp
    · intro i _ hne; rw [if_neg hne.symm]
    · intro hnm; exact absurd (Finset.mem_range.mpr (by omega)) hnm
  · rw [if_neg hj, Finset.sum_eq_zero]
    intro i hi; rw [Finset.mem_range] at hi; rw [if_neg (by omega)]

private lemma H_poly_natDegree_le (r : ℕ) (s : ℚ) : (H_poly r s).natDegree ≤ r :=
  Polynomial.natDegree_le_iff_coeff_eq_zero.mpr fun j hj => by rw [H_poly_coeff, if_neg (by omega)]

/-- **Exact Integrality**:
- Always: `3^(r + r/2) * X^r * H_poly r (s/3) (k/X) ∈ ℤ` for `s ∈ {-1, 1}`,
- When `3 ∣ k`: `3^(r/2) * X^r * H_poly r (s/3) (k/X) ∈ ℤ`! -/
private lemma H_poly_int (r : ℕ) (s : ℤ) (X k : ℕ) (hX : 0 < X) :
    (∃ z : ℤ, (3 : ℚ) ^ (r + r / 2) * (X : ℚ) ^ r *
      (H_poly r ((s : ℚ) / 3)).eval ((k : ℚ) / (X : ℚ)) = (z : ℚ)) ∧
    (3 ∣ k → ∃ z : ℤ, (3 : ℚ) ^ (r / 2) * (X : ℚ) ^ r *
      (H_poly r ((s : ℚ) / 3)).eval ((k : ℚ) / (X : ℚ)) = (z : ℚ)) := by
  have hX0 : (X : ℚ) ≠ 0 := by positivity
  have hterm : ∀ j ≤ r, ∃ z : ℤ,
      (3 : ℚ) ^ (j + r / 2) * Ring.choose ((r : ℚ) + (s : ℚ) / 3) j = (z : ℚ) := by
    intro j hj
    rw [ring_choose_eq_prod]
    have hprod_eq : ∏ i ∈ Finset.range j, ((r : ℚ) + (s : ℚ) / 3 - (i : ℚ)) =
        ((∏ i ∈ Finset.range j, ((3 * (r : ℤ) + s) - 3 * (i : ℤ)) : ℤ) : ℚ) / (3 : ℚ) ^ j := by
      have h3j : (3 : ℚ) ^ j ≠ 0 := by positivity
      have h3pow : (3 : ℚ) ^ j = ∏ _i ∈ Finset.range j, (3 : ℚ) := by simp
      rw [eq_div_iff h3j, h3pow, ← Finset.prod_mul_distrib, Int.cast_prod]
      apply Finset.prod_congr rfl; intro i _; push_cast; ring
    rw [hprod_eq]
    obtain ⟨q, hq⟩ := dvd_poch3_strip3 (3 * (r : ℤ) + s) j
    have hfac : j.factorial = 3 ^ exp3 j.factorial * strip3 j.factorial :=
      (exp3_mul_strip3 j.factorial).symm
    have hexp_le : exp3 j.factorial ≤ r / 2 := by
      have := exp3_factorial_le j; omega
    refine ⟨3 ^ (r / 2 - exp3 j.factorial) * q, ?_⟩
    have hst0 : (strip3 j.factorial : ℚ) ≠ 0 := by
      have : j.factorial ≠ 0 := Nat.factorial_ne_zero j
      intro h; rw [Nat.cast_eq_zero.mp h, mul_zero] at hfac; exact this hfac
    have hfacQ : (j.factorial : ℚ) = (3 : ℚ) ^ exp3 j.factorial * (strip3 j.factorial : ℚ) := by
      exact_mod_cast hfac
    have h3split : (3 : ℚ) ^ (j + r / 2) =
        (3 : ℚ) ^ j * ((3 : ℚ) ^ (r / 2 - exp3 j.factorial) * (3 : ℚ) ^ exp3 j.factorial) := by
      rw [← pow_add, ← pow_add]; congr 1; omega
    have h3j : (3 : ℚ) ^ j ≠ 0 := by positivity
    have h3e : (3 : ℚ) ^ exp3 j.factorial ≠ 0 := by positivity
    rw [hq, Int.cast_mul, hfacQ, h3split]
    push_cast
    field_simp [h3j, h3e, hst0]
  have heval : (H_poly r ((s : ℚ) / 3)).eval ((k : ℚ) / (X : ℚ)) =
      ∑ j ∈ Finset.range (r + 1),
        (Nat.choose (2 * r - j) r : ℚ) * Ring.choose ((r : ℚ) + (s : ℚ) / 3) j *
          (-1) ^ j * ((k : ℚ) / (X : ℚ)) ^ j := by
    dsimp [H_poly]
    rw [Polynomial.eval_finsetSum]
    apply Finset.sum_congr rfl; intro j _
    simp [Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_pow, Polynomial.eval_X]
  constructor
  · rw [heval, Finset.mul_sum]
    have hall : ∀ j ∈ Finset.range (r + 1), ∃ z : ℤ,
        (3 : ℚ) ^ (r + r / 2) * (X : ℚ) ^ r *
          ((Nat.choose (2 * r - j) r : ℚ) * Ring.choose ((r : ℚ) + (s : ℚ) / 3) j *
            (-1) ^ j * ((k : ℚ) / (X : ℚ)) ^ j) = (z : ℚ) := by
      intro j hj
      rw [Finset.mem_range] at hj
      obtain ⟨z0, hz0⟩ := hterm j (by omega)
      refine ⟨(Nat.choose (2 * r - j) r : ℤ) * z0 * (-1) ^ j * (3 : ℤ) ^ (r - j) *
        (X : ℤ) ^ (r - j) * (k : ℤ) ^ j, ?_⟩
      have h3r : (3 : ℚ) ^ (r + r / 2) = (3 : ℚ) ^ (r - j) * (3 : ℚ) ^ (j + r / 2) := by
        rw [← pow_add]; congr 1; omega
      have hXr : (X : ℚ) ^ r = (X : ℚ) ^ (r - j) * (X : ℚ) ^ j := by
        rw [← pow_add]; congr 1; omega
      rw [div_pow, h3r, hXr]
      have hXj : (X : ℚ) ^ j ≠ 0 := pow_ne_zero j hX0
      have hsimp : (3 : ℚ) ^ (r - j) * (3 : ℚ) ^ (j + r / 2) * ((X : ℚ) ^ (r - j) * (X : ℚ) ^ j) *
          ((Nat.choose (2 * r - j) r : ℚ) * Ring.choose ((r : ℚ) + (s : ℚ) / 3) j * (-1) ^ j *
            ((k : ℚ) ^ j / (X : ℚ) ^ j)) =
          (Nat.choose (2 * r - j) r : ℚ) *
            ((3 : ℚ) ^ (j + r / 2) * Ring.choose ((r : ℚ) + (s : ℚ) / 3) j) *
            (-1) ^ j * (3 : ℚ) ^ (r - j) * (X : ℚ) ^ (r - j) * (k : ℚ) ^ j := by
        field_simp [hXj]
      rw [hsimp, hz0]; push_cast; ring
    choose zf hzf using hall
    refine ⟨∑ j ∈ (Finset.range (r + 1)).attach, zf j.1 j.2, ?_⟩
    rw [Int.cast_sum, ← Finset.sum_attach (Finset.range (r + 1))]
    exact Finset.sum_congr rfl (fun j _ => hzf j.1 j.2)
  · rintro ⟨k', rfl⟩
    rw [heval, Finset.mul_sum]
    have hall : ∀ j ∈ Finset.range (r + 1), ∃ z : ℤ,
        (3 : ℚ) ^ (r / 2) * (X : ℚ) ^ r *
          ((Nat.choose (2 * r - j) r : ℚ) * Ring.choose ((r : ℚ) + (s : ℚ) / 3) j *
            (-1) ^ j * (((3 * k' : ℕ) : ℚ) / (X : ℚ)) ^ j) = (z : ℚ) := by
      intro j hj
      rw [Finset.mem_range] at hj
      obtain ⟨z0, hz0⟩ := hterm j (by omega)
      refine ⟨(Nat.choose (2 * r - j) r : ℤ) * z0 * (-1) ^ j * (X : ℤ) ^ (r - j) * (k' : ℤ) ^ j, ?_⟩
      have hXr : (X : ℚ) ^ r = (X : ℚ) ^ (r - j) * (X : ℚ) ^ j := by
        rw [← pow_add]; congr 1; omega
      rw [Nat.cast_mul, Nat.cast_ofNat, div_pow, mul_pow, hXr]
      have hXj : (X : ℚ) ^ j ≠ 0 := pow_ne_zero j hX0
      have hsimp : (3 : ℚ) ^ (r / 2) * ((X : ℚ) ^ (r - j) * (X : ℚ) ^ j) *
          ((Nat.choose (2 * r - j) r : ℚ) * Ring.choose ((r : ℚ) + (s : ℚ) / 3) j * (-1) ^ j *
            ((3 : ℚ) ^ j * (k' : ℚ) ^ j / (X : ℚ) ^ j)) =
          (Nat.choose (2 * r - j) r : ℚ) *
            ((3 : ℚ) ^ (j + r / 2) * Ring.choose ((r : ℚ) + (s : ℚ) / 3) j) *
            (-1) ^ j * (X : ℚ) ^ (r - j) * (k' : ℚ) ^ j := by
        rw [pow_add (3 : ℚ) j (r / 2)]
        field_simp [hXj]
      rw [hsimp, hz0]; push_cast; ring
    choose zf hzf using hall
    refine ⟨∑ j ∈ (Finset.range (r + 1)).attach, zf j.1 j.2, ?_⟩
    rw [Int.cast_sum, ← Finset.sum_attach (Finset.range (r + 1))]
    exact Finset.sum_congr rfl (fun j _ => hzf j.1 j.2)

/-- **Positive Binomial `t = 1 - z` Representation**:
For any `r : ℕ`, `s : ℚ`, `z : ℚ`,
`H_poly r s (z) = ∑_{m=0}^r choose(r+s, m) * choose(r-s, r-m) * (1 - z)^m`! -/
private lemma H_poly_eval_t_form (r : ℕ) (s z : ℚ) :
    (H_poly r s).eval z =
      ∑ m ∈ Finset.range (r + 1),
        Ring.choose ((r : ℚ) + s) m * Ring.choose ((r : ℚ) - s) (r - m) * (1 - z) ^ m := by
  -- Expand `(1 - z)^m = ∑_{j=0}^m C(m,j) * (-z)^j`, swap sums, apply `choose_smul_choose` + `add_choose_eq`!
  have h1 : ∑ m ∈ Finset.range (r + 1),
        Ring.choose ((r : ℚ) + s) m * Ring.choose ((r : ℚ) - s) (r - m) * (1 - z) ^ m =
      ∑ m ∈ Finset.range (r + 1), ∑ j ∈ Finset.range (r + 1),
        if j ≤ m then
          (m.choose j : ℚ) * Ring.choose ((r : ℚ) + s) m * Ring.choose ((r : ℚ) - s) (r - m) * (-z) ^ j
        else 0 := by
    apply Finset.sum_congr rfl
    intro m hm
    rw [Finset.mem_range] at hm
    have hpow : (1 - z) ^ m = ∑ j ∈ Finset.range (m + 1), (m.choose j : ℚ) * (-z) ^ j := by
      rw [sub_eq_add_neg, add_comm, add_pow]
      apply Finset.sum_congr rfl; intro j _; simp [mul_comm]
    rw [hpow, Finset.mul_sum]
    have hsub : Finset.range (m + 1) ⊆ Finset.range (r + 1) := Finset.range_mono (by omega)
    rw [← Finset.sum_subset hsub]
    · apply Finset.sum_congr rfl
      intro j hj; rw [Finset.mem_range] at hj
      rw [if_pos (by omega)]; ring
    · intro j _ hnm
      rw [Finset.mem_range] at hnm
      rw [if_neg (by omega)]
  rw [h1, Finset.sum_comm]
  dsimp [H_poly]
  rw [Polynomial.eval_finsetSum]
  apply Finset.sum_congr rfl
  intro j hj
  rw [Finset.mem_range] at hj
  simp only [Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_pow, Polynomial.eval_X]
  rw [mul_assoc _ ((-1 : ℚ) ^ j), show (-1 : ℚ) ^ j * z ^ j = (-z) ^ j by rw [← mul_pow]; ring_nf]
  -- Simplify the inner sum over `m ∈ range (r + 1)` with `j ≤ m` via `k = m - j`!
  have hinner : ∑ m ∈ Finset.range (r + 1),
        (if j ≤ m then
          (m.choose j : ℚ) * Ring.choose ((r : ℚ) + s) m * Ring.choose ((r : ℚ) - s) (r - m) * (-z) ^ j
        else 0) =
      (∑ k ∈ Finset.range (r - j + 1),
        Ring.choose ((r : ℚ) + s - (j : ℚ)) k * Ring.choose ((r : ℚ) - s) (r - j - k)) *
        Ring.choose ((r : ℚ) + s) j * (-z) ^ j := by
    rw [← Finset.sum_filter, Finset.sum_mul, Finset.sum_mul]
    refine Finset.sum_bij (fun m _ => m - j)
      (fun m hm => by
        rw [Finset.mem_filter, Finset.mem_range] at hm
        exact Finset.mem_range.mpr (by omega))
      (fun m₁ hm₁ m₂ hm₂ heq => by
        rw [Finset.mem_filter, Finset.mem_range] at hm₁ hm₂; omega)
      (fun k hk => by
        rw [Finset.mem_range] at hk
        exact ⟨k + j, Finset.mem_filter.mpr ⟨Finset.mem_range.mpr (by omega), by omega⟩, by omega⟩)
      (fun m hm => by
        rw [Finset.mem_filter, Finset.mem_range] at hm
        have hsm := Ring.choose_smul_choose ((r : ℚ) + s) hm.2
        rw [nsmul_eq_mul] at hsm
        rw [show r - j - (m - j) = r - m by omega]
        linear_combination (Ring.choose ((r : ℚ) - s) (r - m) * (-z) ^ j) * hsm)
  rw [hinner]
  -- Chu–Vandermonde `Ring.add_choose_eq`!
  have hcv := Ring.add_choose_eq (r := (r : ℚ) + s - (j : ℚ)) (s := (r : ℚ) - s) (r - j) (Commute.all _ _)
  rw [Finset.Nat.sum_antidiagonal_eq_sum_range_succ
    (fun a b => Ring.choose ((r : ℚ) + s - (j : ℚ)) a * Ring.choose ((r : ℚ) - s) b) (r - j)] at hcv
  rw [← hcv]
  have harg : (r : ℚ) + s - (j : ℚ) + ((r : ℚ) - s) = ((2 * r - j : ℕ) : ℚ) := by
    rw [Nat.cast_sub (by omega), Nat.cast_mul, Nat.cast_ofNat]; ring
  have hch_symm : (2 * r - j).choose r = (2 * r - j).choose (r - j) := by
    rw [← Nat.choose_symm (by omega : r ≤ 2 * r - j)]
    congr 1; omega
  rw [harg, Ring.choose_natCast, hch_symm]

private lemma choose_pos_of_gt {a : ℚ} {j : ℕ} (ha : ∀ i < j, (i : ℚ) < a) :
    0 < Ring.choose a j := by
  rw [ring_choose_eq_prod]
  apply div_pos
  · apply Finset.prod_pos
    intro i hi; rw [Finset.mem_range] at hi; linarith [ha i hi]
  · exact_mod_cast Nat.factorial_pos j

private lemma binom_coeff_pos (r j : ℕ) (hj : j ≤ r) :
    0 < Ring.choose ((r : ℚ) + 1 / 3) j ∧ 0 < Ring.choose ((r : ℚ) - 1 / 3) j := by
  constructor
  · apply choose_pos_of_gt; intro i hi
    have : (i : ℚ) ≤ (r : ℚ) := by exact_mod_cast (show i ≤ r by omega)
    linarith
  · apply choose_pos_of_gt; intro i hi
    have : (i : ℚ) + 1 ≤ (r : ℚ) := by exact_mod_cast (show i + 1 ≤ r by omega)
    linarith

private lemma H_poly_eval_zero (r : ℕ) (s : ℚ) :
    (H_poly r s).eval 0 = (Nat.choose (2 * r) r : ℚ) := by
  rw [H_poly_eval_t_form]
  simp only [sub_zero, one_pow, mul_one]
  have hcv := Ring.add_choose_eq (r := (r : ℚ) + s) (s := (r : ℚ) - s) r (Commute.all _ _)
  rw [Finset.Nat.sum_antidiagonal_eq_sum_range_succ
    (fun a b => Ring.choose ((r : ℚ) + s) a * Ring.choose ((r : ℚ) - s) b) r] at hcv
  rw [← hcv, show (r : ℚ) + s + ((r : ℚ) - s) = ((2 * r : ℕ) : ℚ) by push_cast; ring,
    Ring.choose_natCast]

private lemma Q_poly_pos_and_bounds (r : ℕ) {z : ℝ} (hz0 : 0 ≤ z) (hz1 : z < 1) :
    0 < (Q_poly r).eval₂ (algebraMap ℚ ℝ) z ∧
    (Q_poly r).eval₂ (algebraMap ℚ ℝ) z ≤ (4 : ℝ) ^ r ∧
    ((4 * (1 - z)) ^ r) / (2 * (r : ℝ) + 1) ≤ (Q_poly r).eval₂ (algebraMap ℚ ℝ) z := by
  have heval_eq : ∀ u : ℝ, (Q_poly r).eval₂ (algebraMap ℚ ℝ) u =
      ∑ m ∈ Finset.range (r + 1),
        ((Ring.choose ((r : ℚ) - 1 / 3) m * Ring.choose ((r : ℚ) + 1 / 3) (r - m) : ℚ) : ℝ) *
          (1 - u) ^ m := by
    -- Lift the polynomial identity `Q_poly r = ∑_m C(c_m) * (1 - X)^m` from `ℚ` to `ℝ`!
    have hpoly : Q_poly r = ∑ m ∈ Finset.range (r + 1),
        C (Ring.choose ((r : ℚ) - 1 / 3) m * Ring.choose ((r : ℚ) + 1 / 3) (r - m)) * (1 - X) ^ m := by
      apply Polynomial.funext
      intro q
      rw [Polynomial.eval_finsetSum]
      simp only [Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_pow, Polynomial.eval_sub,
        Polynomial.eval_one, Polynomial.eval_X]
      have hqt := H_poly_eval_t_form r (-1 / 3) q
      have h1' : (r : ℚ) + (-1 / 3 : ℚ) = (r : ℚ) - 1 / 3 := by ring
      have h2' : (r : ℚ) - (-1 / 3 : ℚ) = (r : ℚ) + 1 / 3 := by ring
      rwa [h1', h2'] at hqt
    intro u
    rw [hpoly, Polynomial.eval₂_finsetSum]
    apply Finset.sum_congr rfl; intro m _
    simp [Polynomial.eval₂_mul, Polynomial.eval₂_C, Polynomial.eval₂_pow, Polynomial.eval₂_sub,
      Polynomial.eval₂_one, Polynomial.eval₂_X]
  have hsum_one : ∑ m ∈ Finset.range (r + 1),
        ((Ring.choose ((r : ℚ) - 1 / 3) m * Ring.choose ((r : ℚ) + 1 / 3) (r - m) : ℚ) : ℝ) =
      (Nat.choose (2 * r) r : ℝ) := by
    have hq := H_poly_eval_zero r (-1 / 3)
    rw [H_poly_eval_t_form] at hq
    have h1' : (r : ℚ) + (-1 / 3 : ℚ) = (r : ℚ) - 1 / 3 := by ring
    have h2' : (r : ℚ) - (-1 / 3 : ℚ) = (r : ℚ) + 1 / 3 := by ring
    simp only [sub_zero, one_pow, mul_one, h1', h2'] at hq
    exact_mod_cast hq
  have hc_pos : ∀ m ∈ Finset.range (r + 1),
      0 < ((Ring.choose ((r : ℚ) - 1 / 3) m * Ring.choose ((r : ℚ) + 1 / 3) (r - m) : ℚ) : ℝ) := by
    intro m hm; rw [Finset.mem_range] at hm
    have h1 := (binom_coeff_pos r m (by omega)).2
    have h2 := (binom_coeff_pos r (r - m) (by omega)).1
    exact_mod_cast mul_pos h1 h2
  have h1z_pos : 0 < 1 - z := by linarith
  have h1z_le1 : 1 - z ≤ 1 := by linarith
  rw [heval_eq z]
  refine ⟨?_, ?_, ?_⟩
  · exact Finset.sum_pos (fun m hm => mul_pos (hc_pos m hm) (pow_pos h1z_pos m))
      ⟨0, Finset.mem_range.mpr (Nat.succ_pos r)⟩
  · calc ∑ m ∈ Finset.range (r + 1),
            ((Ring.choose ((r : ℚ) - 1 / 3) m * Ring.choose ((r : ℚ) + 1 / 3) (r - m) : ℚ) : ℝ) *
              (1 - z) ^ m
        ≤ ∑ m ∈ Finset.range (r + 1),
            ((Ring.choose ((r : ℚ) - 1 / 3) m * Ring.choose ((r : ℚ) + 1 / 3) (r - m) : ℚ) : ℝ) * 1 := by
          apply Finset.sum_le_sum; intro m hm
          exact mul_le_mul_of_nonneg_left (pow_le_one₀ h1z_pos.le h1z_le1) (hc_pos m hm).le
      _ = (Nat.choose (2 * r) r : ℝ) := by simp only [mul_one]; exact hsum_one
      _ ≤ (4 : ℝ) ^ r := by exact_mod_cast Nat.centralBinom_le_four_pow r
  · have hcb : (4 : ℝ) ^ r ≤ (2 * (r : ℝ) + 1) * (Nat.choose (2 * r) r : ℝ) := by
      have hnat : 4 ^ r ≤ (2 * r + 1) * Nat.choose (2 * r) r := by
        have hsum : ∑ i ∈ Finset.range (2 * r + 1), (2 * r).choose i = 2 ^ (2 * r) :=
          Nat.sum_range_choose (2 * r)
        have hpow : 2 ^ (2 * r) = 4 ^ r := by rw [pow_mul]; norm_num
        rw [← hpow, ← hsum]
        calc ∑ i ∈ Finset.range (2 * r + 1), (2 * r).choose i
            ≤ ∑ _i ∈ Finset.range (2 * r + 1), (2 * r).choose r := by
              apply Finset.sum_le_sum; intro i _
              simpa [Nat.mul_div_cancel_left r (by decide : 0 < 2)] using Nat.choose_le_middle i (2 * r)
          _ = (2 * r + 1) * (2 * r).choose r := by simp
      exact_mod_cast hnat
    have hlow : (Nat.choose (2 * r) r : ℝ) * (1 - z) ^ r ≤
        ∑ m ∈ Finset.range (r + 1),
          ((Ring.choose ((r : ℚ) - 1 / 3) m * Ring.choose ((r : ℚ) + 1 / 3) (r - m) : ℚ) : ℝ) *
            (1 - z) ^ m := by
      rw [← hsum_one, Finset.sum_mul]
      apply Finset.sum_le_sum; intro m hm
      have hm' := Finset.mem_range.mp hm
      exact mul_le_mul_of_nonneg_left (pow_le_pow_of_le_one h1z_pos.le h1z_le1 (by omega)) (hc_pos m hm).le
    rw [div_le_iff₀ (by positivity : (0 : ℝ) < 2 * (r : ℝ) + 1), mul_pow]
    nlinarith [pow_pos h1z_pos r]

private lemma Q_poly_antitone (r : ℕ) {u z : ℝ} (hu : u ≤ z) (hz : z < 1) :
    (Q_poly r).eval₂ (algebraMap ℚ ℝ) z ≤ (Q_poly r).eval₂ (algebraMap ℚ ℝ) u := by
  have hpoly : Q_poly r = ∑ m ∈ Finset.range (r + 1),
      C (Ring.choose ((r : ℚ) - 1 / 3) m * Ring.choose ((r : ℚ) + 1 / 3) (r - m)) * (1 - X) ^ m := by
    apply Polynomial.funext; intro q
    rw [Polynomial.eval_finsetSum]
    simp only [Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_pow, Polynomial.eval_sub,
      Polynomial.eval_one, Polynomial.eval_X]
    have hqt := H_poly_eval_t_form r (-1 / 3) q
    have h1' : (r : ℚ) + (-1 / 3 : ℚ) = (r : ℚ) - 1 / 3 := by ring
    have h2' : (r : ℚ) - (-1 / 3 : ℚ) = (r : ℚ) + 1 / 3 := by ring
    rwa [h1', h2'] at hqt
  rw [hpoly, Polynomial.eval₂_finsetSum, Polynomial.eval₂_finsetSum]
  apply Finset.sum_le_sum; intro m hm
  rw [Finset.mem_range] at hm
  simp only [Polynomial.eval₂_mul, Polynomial.eval₂_C, Polynomial.eval₂_pow, Polynomial.eval₂_sub,
    Polynomial.eval₂_one, Polynomial.eval₂_X]
  have hc : 0 ≤ ((Ring.choose ((r : ℚ) - 1 / 3) m * Ring.choose ((r : ℚ) + 1 / 3) (r - m) : ℚ) : ℝ) := by
    have h1 := (binom_coeff_pos r m (by omega)).2
    have h2 := (binom_coeff_pos r (r - m) (by omega)).1
    exact_mod_cast (mul_pos h1 h2).le
  exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by linarith) (by linarith) m) hc

private lemma P_poly_pos_le_Q (r : ℕ) {z : ℝ} (hz0 : 0 ≤ z) (hz1 : z < 1) :
    0 < (P_poly r).eval₂ (algebraMap ℚ ℝ) z ∧
    (P_poly r).eval₂ (algebraMap ℚ ℝ) z ≤ (4 : ℝ) ^ r := by
  have hpoly : P_poly r = ∑ m ∈ Finset.range (r + 1),
      C (Ring.choose ((r : ℚ) + 1 / 3) m * Ring.choose ((r : ℚ) - 1 / 3) (r - m)) * (1 - X) ^ m := by
    apply Polynomial.funext; intro q
    rw [Polynomial.eval_finsetSum]
    simp only [Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_pow, Polynomial.eval_sub,
      Polynomial.eval_one, Polynomial.eval_X]
    exact H_poly_eval_t_form r (1 / 3) q
  have hsum_one : ∑ m ∈ Finset.range (r + 1),
        ((Ring.choose ((r : ℚ) + 1 / 3) m * Ring.choose ((r : ℚ) - 1 / 3) (r - m) : ℚ) : ℝ) =
      (Nat.choose (2 * r) r : ℝ) := by
    have hq := H_poly_eval_zero r (1 / 3)
    rw [H_poly_eval_t_form] at hq
    simp only [sub_zero, one_pow, mul_one] at hq
    exact_mod_cast hq
  have hc_pos : ∀ m ∈ Finset.range (r + 1),
      0 < ((Ring.choose ((r : ℚ) + 1 / 3) m * Ring.choose ((r : ℚ) - 1 / 3) (r - m) : ℚ) : ℝ) := by
    intro m hm; rw [Finset.mem_range] at hm
    exact_mod_cast mul_pos (binom_coeff_pos r m (by omega)).1 (binom_coeff_pos r (r - m) (by omega)).2
  rw [hpoly, Polynomial.eval₂_finsetSum]
  simp only [Polynomial.eval₂_mul, Polynomial.eval₂_C, Polynomial.eval₂_pow, Polynomial.eval₂_sub,
    Polynomial.eval₂_one, Polynomial.eval₂_X]
  constructor
  · exact Finset.sum_pos (fun m hm => mul_pos (hc_pos m hm) (pow_pos (by linarith) m))
      ⟨0, Finset.mem_range.mpr (Nat.succ_pos r)⟩
  · calc ∑ m ∈ Finset.range (r + 1),
            ((Ring.choose ((r : ℚ) + 1 / 3) m * Ring.choose ((r : ℚ) - 1 / 3) (r - m) : ℚ) : ℝ) *
              (1 - z) ^ m
        ≤ ∑ m ∈ Finset.range (r + 1),
            ((Ring.choose ((r : ℚ) + 1 / 3) m * Ring.choose ((r : ℚ) - 1 / 3) (r - m) : ℚ) : ℝ) * 1 := by
          apply Finset.sum_le_sum; intro m hm
          exact mul_le_mul_of_nonneg_left (pow_le_one₀ (by linarith) (by linarith)) (hc_pos m hm).le
      _ = (Nat.choose (2 * r) r : ℝ) := by simp only [mul_one]; exact hsum_one
      _ ≤ (4 : ℝ) ^ r := by exact_mod_cast Nat.centralBinom_le_four_pow r

/-- **Exact Hypergeometric Polynomial ODE** (term-by-term identity):
`X * (1 - X) * H'' + (-C(2r) + C(2r - 1 + s) * X) * H' - C(r * (r + s)) * H = 0`. -/
private lemma H_poly_ode (r : ℕ) (s : ℚ) :
    X * (1 - X) * derivative (derivative (H_poly r s)) +
      (C (-2 * (r : ℚ)) + C (2 * (r : ℚ) - 1 + s) * X) * derivative (H_poly r s) -
      C ((r : ℚ) * ((r : ℚ) + s)) * H_poly r s = 0 := by
  ext j
  set H := H_poly r s
  have h1 : (X * (1 - X) * derivative (derivative H)).coeff j =
      (j : ℚ) * ((j + 1 : ℕ) : ℚ) * H.coeff (j + 1) -
        ((j : ℚ) * ((j : ℚ) - 1)) * H.coeff j := by
    have hsplit : X * (1 - X) * derivative (derivative H) =
        X * derivative (derivative H) - X * (X * derivative (derivative H)) := by ring
    rw [hsplit, Polynomial.coeff_sub]
    cases j with
    | zero => simp
    | succ k =>
      rw [Polynomial.coeff_X_mul, Polynomial.coeff_X_mul]
      cases k with
      | zero =>
        simp [Polynomial.coeff_derivative]; ring
      | succ l =>
        rw [Polynomial.coeff_X_mul, Polynomial.coeff_derivative, Polynomial.coeff_derivative,
          Polynomial.coeff_derivative, Polynomial.coeff_derivative]
        push_cast; ring
  have h2 : ((C (-2 * (r : ℚ)) + C (2 * (r : ℚ) - 1 + s) * X) * derivative H).coeff j =
      (-2 * (r : ℚ)) * ((j + 1 : ℕ) : ℚ) * H.coeff (j + 1) +
        (2 * (r : ℚ) - 1 + s) * (j : ℚ) * H.coeff j := by
    rw [add_mul, Polynomial.coeff_add, Polynomial.coeff_C_mul, mul_assoc (C _), Polynomial.coeff_C_mul]
    rw [Polynomial.coeff_derivative]
    cases j with
    | zero => simp
    | succ k =>
      rw [Polynomial.coeff_X_mul, Polynomial.coeff_derivative]
      push_cast; ring
  rw [Polynomial.coeff_sub, Polynomial.coeff_add, h1, h2, Polynomial.coeff_C_mul, Polynomial.coeff_zero]
  have hrel : ((j + 1 : ℕ) : ℚ) * (2 * (r : ℚ) - (j : ℚ)) * H.coeff (j + 1) +
      ((r : ℚ) - (j : ℚ)) * ((r : ℚ) + s - (j : ℚ)) * H.coeff j = 0 := by
    dsimp [H]
    by_cases hlt : j < r
    · rw [H_poly_coeff, if_pos (by omega), H_poly_coeff, if_pos (by omega)]
      have hch_nat : (2 * r - (j + 1)).choose r * (2 * r - j) = (2 * r - j).choose r * (r - j) := by
        have hm1 : r ≤ 2 * r - (j + 1) := by omega
        have hm2 : r ≤ 2 * r - j := by omega
        have hf1 := Nat.choose_mul_factorial_mul_factorial hm1
        have hf2 := Nat.choose_mul_factorial_mul_factorial hm2
        have hstep1 : (2 * r - j).factorial = (2 * r - j) * (2 * r - (j + 1)).factorial := by
          rw [show 2 * r - j = (2 * r - (j + 1)) + 1 by omega, Nat.factorial_succ]
        have hstep2 : (2 * r - j - r).factorial = (r - j) * (2 * r - (j + 1) - r).factorial := by
          rw [show 2 * r - j - r = (2 * r - (j + 1) - r) + 1 by omega, Nat.factorial_succ]
          congr 1; omega
        have hpos_f : 0 < r.factorial * (2 * r - (j + 1) - r).factorial :=
          Nat.mul_pos (Nat.factorial_pos r) (Nat.factorial_pos _)
        apply Nat.eq_of_mul_eq_mul_right hpos_f
        calc (2 * r - (j + 1)).choose r * (2 * r - j) * (r.factorial * (2 * r - (j + 1) - r).factorial)
            = (2 * r - j) * ((2 * r - (j + 1)).choose r * r.factorial * (2 * r - (j + 1) - r).factorial) := by ring
          _ = (2 * r - j) * (2 * r - (j + 1)).factorial := by rw [hf1]
          _ = (2 * r - j).factorial := hstep1.symm
          _ = (2 * r - j).choose r * r.factorial * (2 * r - j - r).factorial := hf2.symm
          _ = (2 * r - j).choose r * r.factorial * ((r - j) * (2 * r - (j + 1) - r).factorial) := by rw [hstep2]
          _ = (2 * r - j).choose r * (r - j) * (r.factorial * (2 * r - (j + 1) - r).factorial) := by ring
      have hch_q : ((2 * r - (j + 1)).choose r : ℚ) * (2 * (r : ℚ) - (j : ℚ)) =
          ((2 * r - j).choose r : ℚ) * ((r : ℚ) - (j : ℚ)) := by
        have hq : (((2 * r - (j + 1)).choose r * (2 * r - j) : ℕ) : ℚ) =
            (((2 * r - j).choose r * (r - j) : ℕ) : ℚ) := by exact_mod_cast hch_nat
        rw [Nat.cast_mul, Nat.cast_mul, Nat.cast_sub (by omega), Nat.cast_sub (by omega),
          Nat.cast_mul, Nat.cast_ofNat] at hq
        exact hq
      have hrc := ring_choose_succ_mul ((r : ℚ) + s) j
      rw [pow_succ (-1 : ℚ) j]
      linear_combination (((j + 1 : ℕ) : ℚ) * Ring.choose ((r : ℚ) + s) (j + 1) * (-1) ^ j * (-1)) * hch_q +
        (((2 * r - j).choose r : ℚ) * ((r : ℚ) - (j : ℚ)) * (-1) ^ j * (-1)) * hrc
    · by_cases heq : j = r
      · subst heq
        rw [H_poly_coeff, if_neg (by omega)]; ring
      · rw [H_poly_coeff, if_neg (by omega), H_poly_coeff, if_neg (by omega)]; ring
  linear_combination -hrel

private lemma abel_alg {R : Type*} [CommRing R]
    (x p p1 p2 q q1 q2 c2r c13 c23 c43 cp cq : R)
    (hP : x * (1 - x) * p2 + (-c2r + (c2r - c23) * x) * p1 - cp * p = 0)
    (hQ : x * (1 - x) * q2 + (-c2r + (c2r - c43) * x) * q1 - cq * q = 0)
    (hCr : cp - cq = c2r * c13) :
    x * ((1 - x) * (p2 * q - p * q2) - c23 * p1 * q + c43 * p * q1) =
      c2r * ((1 - x) * (p1 * q - p * q1) + c13 * p * q) := by
  linear_combination q * hP - p * hQ + p * q * hCr

private lemma abel_ode (r : ℕ) (P Q : ℚ[X])
    (hP : X * (1 - X) * derivative (derivative P) +
      (C (-2 * (r : ℚ)) + C (2 * (r : ℚ) - 1 + 1 / 3) * X) * derivative P -
      C ((r : ℚ) * ((r : ℚ) + 1 / 3)) * P = 0)
    (hQ : X * (1 - X) * derivative (derivative Q) +
      (C (-2 * (r : ℚ)) + C (2 * (r : ℚ) - 1 + (-1 / 3)) * X) * derivative Q -
      C ((r : ℚ) * ((r : ℚ) + (-1 / 3))) * Q = 0) :
    X * derivative ((1 - X) * (derivative P * Q - P * derivative Q) + C (1 / 3 : ℚ) * P * Q) =
      C (2 * (r : ℚ)) * ((1 - X) * (derivative P * Q - P * derivative Q) + C (1 / 3 : ℚ) * P * Q) := by
  have hC1 : C (1 / 3 : ℚ) + C (2 / 3 : ℚ) = 1 := by rw [← map_add]; norm_num
  have hC2 : C (4 / 3 : ℚ) - C (1 / 3 : ℚ) = 1 := by rw [← map_sub]; norm_num
  have hder : derivative ((1 - X) * (derivative P * Q - P * derivative Q) + C (1 / 3 : ℚ) * P * Q) =
      (1 - X) * (derivative (derivative P) * Q - P * derivative (derivative Q)) -
        C (2 / 3 : ℚ) * derivative P * Q + C (4 / 3 : ℚ) * P * derivative Q := by
    simp only [derivative_add, derivative_mul, derivative_sub, derivative_one, derivative_X,
      derivative_C, zero_mul, zero_sub]
    linear_combination (derivative P * Q) * hC1 - (P * derivative Q) * hC2
  rw [hder]
  have hCp : C (2 * (r : ℚ) - 1 + (1 / 3 : ℚ)) = C (2 * (r : ℚ)) - C (2 / 3 : ℚ) := by
    rw [← map_sub]; congr 1; ring
  have hCm : C (2 * (r : ℚ) - 1 + (-1 / 3 : ℚ)) = C (2 * (r : ℚ)) - C (4 / 3 : ℚ) := by
    rw [← map_sub]; congr 1; ring
  have hCr : C ((r : ℚ) * ((r : ℚ) + 1 / 3)) - C ((r : ℚ) * ((r : ℚ) - 1 / 3)) =
      C (2 * (r : ℚ)) * C (1 / 3 : ℚ) := by
    rw [← map_sub, ← map_mul]; congr 1; ring
  have hCneg : C (-2 * (r : ℚ)) = -C (2 * (r : ℚ)) := by rw [← map_neg]; congr 1; ring
  rw [hCneg, hCp] at hP
  rw [hCneg, hCm, show (r : ℚ) + (-1 / 3 : ℚ) = (r : ℚ) - 1 / 3 by ring] at hQ
  exact abel_alg X P (derivative P) (derivative (derivative P)) Q (derivative Q)
    (derivative (derivative Q)) (C (2 * (r : ℚ))) (C (1 / 3 : ℚ)) (C (2 / 3 : ℚ))
    (C (4 / 3 : ℚ)) (C ((r : ℚ) * ((r : ℚ) + 1 / 3))) (C ((r : ℚ) * ((r : ℚ) - 1 / 3)))
    hP hQ hCr

/-- **Abel's Identity**: `D_r := (1 - X)*(P_r'*Q_r - P_r*Q_r') + (1/3)*P_r*Q_r = C d_r * X^(2r)`
with `0 < d_r ≤ 1/3`! -/
private lemma abel_identity (r : ℕ) :
    (1 - X) * (derivative (P_poly r) * Q_poly r - P_poly r * derivative (Q_poly r)) +
      C (1 / 3 : ℚ) * P_poly r * Q_poly r =
    C ((1 / 3 : ℚ) * Ring.choose ((r : ℚ) + 1 / 3) r * Ring.choose ((r : ℚ) - 1 / 3) r) *
      X ^ (2 * r) := by
  set P := P_poly r
  set Q := Q_poly r
  set D : ℚ[X] := (1 - X) * (derivative P * Q - P * derivative Q) + C (1 / 3 : ℚ) * P * Q
  have hODE_D : X * derivative D = C (2 * (r : ℚ)) * D :=
    abel_ode r P Q (H_poly_ode r (1 / 3)) (H_poly_ode r (-1 / 3))
  -- Every coefficient `m ≠ 2 * r` of `D` is `0`!
  have hzero : ∀ m, m ≠ 2 * r → D.coeff m = 0 := by
    intro m hm
    have hc := congrArg (fun p => p.coeff m) hODE_D
    rw [Polynomial.coeff_C_mul] at hc
    cases m with
    | zero =>
      simp only [Polynomial.mul_coeff_zero, Polynomial.coeff_X_zero, zero_mul] at hc
      have hr0 : (2 * (r : ℚ)) ≠ 0 := by
        have : r ≠ 0 := by omega
        positivity
      exact (mul_eq_zero.mp hc.symm).resolve_left hr0
    | succ k =>
      rw [Polynomial.coeff_X_mul, Polynomial.coeff_derivative] at hc
      have hne : ((k + 1 : ℕ) : ℚ) - 2 * (r : ℚ) ≠ 0 := by
        intro heq
        have : (k + 1 : ℕ) = 2 * r := by exact_mod_cast sub_eq_zero.mp heq
        exact hm this
      have hmul : (((k + 1 : ℕ) : ℚ) - 2 * (r : ℚ)) * D.coeff (k + 1) = 0 := by
        rw [Nat.cast_add, Nat.cast_one]; linarith only [hc]
      exact (mul_eq_zero.mp hmul).resolve_left hne
  -- Compute `D.coeff (2 * r)` directly from leading coefficients of `P` and `Q`!
  have hlead : D.coeff (2 * r) =
      (1 / 3 : ℚ) * Ring.choose ((r : ℚ) + 1 / 3) r * Ring.choose ((r : ℚ) - 1 / 3) r := by
    cases r with
    | zero =>
      have hH0 : ∀ s : ℚ, H_poly 0 s = 1 := fun s => by
        ext j; rw [H_poly_coeff]
        cases j with
        | zero => simp
        | succ n => simp [Polynomial.coeff_one]
      have hP0 : P = 1 := hH0 (1 / 3)
      have hQ0 : Q = 1 := hH0 (-1 / 3)
      dsimp [D]; simp [hP0, hQ0]
    | succ r' =>
      have hdegP : P.natDegree ≤ r' + 1 := H_poly_natDegree_le (r' + 1) (1 / 3)
      have hdegQ : Q.natDegree ≤ r' + 1 := H_poly_natDegree_le (r' + 1) (-1 / 3)
      have hP_top : P.coeff (r' + 1) = Ring.choose (((r' + 1 : ℕ) : ℚ) + 1 / 3) (r' + 1) * (-1) ^ (r' + 1) := by
        dsimp [P, P_poly]; rw [H_poly_coeff, if_pos (le_refl _), show 2 * (r' + 1) - (r' + 1) = r' + 1 by omega,
          Nat.choose_self, Nat.cast_one, one_mul]
      have hQ_top : Q.coeff (r' + 1) = Ring.choose (((r' + 1 : ℕ) : ℚ) - 1 / 3) (r' + 1) * (-1) ^ (r' + 1) := by
        dsimp [Q, Q_poly]; rw [H_poly_coeff, if_pos (le_refl _), show 2 * (r' + 1) - (r' + 1) = r' + 1 by omega,
          Nat.choose_self, Nat.cast_one, one_mul, show ((r' + 1 : ℕ) : ℚ) + (-1 / 3 : ℚ) = ((r' + 1 : ℕ) : ℚ) - 1 / 3 by ring]
      have hwr_top : (derivative P * Q - P * derivative Q).coeff (2 * (r' + 1) - 1) = 0 := by
        rw [Polynomial.coeff_sub, Polynomial.coeff_mul, Polynomial.coeff_mul,
          Finset.Nat.sum_antidiagonal_eq_sum_range_succ (fun i j => (derivative P).coeff i * Q.coeff j) (2 * (r' + 1) - 1),
          Finset.Nat.sum_antidiagonal_eq_sum_range_succ (fun i j => P.coeff i * (derivative Q).coeff j) (2 * (r' + 1) - 1)]
        have hsum1 : ∑ i ∈ Finset.range (2 * (r' + 1) - 1 + 1),
              (derivative P).coeff i * Q.coeff (2 * (r' + 1) - 1 - i) =
            (derivative P).coeff r' * Q.coeff (r' + 1) := by
          rw [Finset.sum_eq_single r']
          · congr 2; omega
          · intro i hi hne
            rw [Finset.mem_range] at hi
            by_cases hgt : r' < i
            · rw [Polynomial.coeff_derivative,
                Polynomial.coeff_eq_zero_of_natDegree_lt (by omega : P.natDegree < i + 1), zero_mul, zero_mul]
            · rw [Polynomial.coeff_eq_zero_of_natDegree_lt (by omega : Q.natDegree < 2 * (r' + 1) - 1 - i),
                mul_zero]
          · intro hnm; exact absurd (Finset.mem_range.mpr (by omega)) hnm
        have hsum2 : ∑ i ∈ Finset.range (2 * (r' + 1) - 1 + 1),
              P.coeff i * (derivative Q).coeff (2 * (r' + 1) - 1 - i) =
            P.coeff (r' + 1) * (derivative Q).coeff r' := by
          rw [Finset.sum_eq_single (r' + 1)]
          · congr 2; omega
          · intro i hi hne
            rw [Finset.mem_range] at hi
            by_cases hgt : r' + 1 < i
            · rw [Polynomial.coeff_eq_zero_of_natDegree_lt (by omega : P.natDegree < i), zero_mul]
            · rw [Polynomial.coeff_derivative,
                Polynomial.coeff_eq_zero_of_natDegree_lt (by omega : Q.natDegree < 2 * (r' + 1) - 1 - i + 1),
                zero_mul, mul_zero]
          · intro hnm; exact absurd (Finset.mem_range.mpr (by omega)) hnm
        rw [hsum1, hsum2, Polynomial.coeff_derivative, Polynomial.coeff_derivative]
        ring
      have hwr_above : (derivative P * Q - P * derivative Q).coeff (2 * (r' + 1)) = 0 := by
        apply Polynomial.coeff_eq_zero_of_natDegree_lt
        have hdp_le : (derivative P).natDegree ≤ r' :=
          Polynomial.natDegree_le_iff_coeff_eq_zero.mpr fun j hj => by
            rw [Polynomial.coeff_derivative,
              Polynomial.coeff_eq_zero_of_natDegree_lt (by omega : P.natDegree < j + 1), zero_mul]
        have hdq_le : (derivative Q).natDegree ≤ r' :=
          Polynomial.natDegree_le_iff_coeff_eq_zero.mpr fun j hj => by
            rw [Polynomial.coeff_derivative,
              Polynomial.coeff_eq_zero_of_natDegree_lt (by omega : Q.natDegree < j + 1), zero_mul]
        have h1 : (derivative P * Q).natDegree < 2 * (r' + 1) :=
          (Polynomial.natDegree_mul_le).trans_lt (by omega)
        have h2 : (P * derivative Q).natDegree < 2 * (r' + 1) :=
          (Polynomial.natDegree_mul_le).trans_lt (by omega)
        exact (Polynomial.natDegree_sub_le _ _).trans_lt (max_lt h1 h2)
      have hPQ_top : (P * Q).coeff (2 * (r' + 1)) = P.coeff (r' + 1) * Q.coeff (r' + 1) := by
        rw [Polynomial.coeff_mul,
          Finset.Nat.sum_antidiagonal_eq_sum_range_succ (fun i j => P.coeff i * Q.coeff j) (2 * (r' + 1)),
          Finset.sum_eq_single (r' + 1)]
        · congr 2; omega
        · intro i hi hne; rw [Finset.mem_range] at hi
          by_cases hgt : r' + 1 < i
          · rw [Polynomial.coeff_eq_zero_of_natDegree_lt (by omega : P.natDegree < i), zero_mul]
          · rw [Polynomial.coeff_eq_zero_of_natDegree_lt (by omega : Q.natDegree < 2 * (r' + 1) - i), mul_zero]
        · intro hnm; exact absurd (Finset.mem_range.mpr (by omega)) hnm
      dsimp [D]
      rw [Polynomial.coeff_add, sub_mul, one_mul, Polynomial.coeff_sub,
        show 2 * (r' + 1) = (2 * (r' + 1) - 1) + 1 by omega, Polynomial.coeff_X_mul,
        show 2 * (r' + 1) - 1 + 1 = 2 * (r' + 1) by omega,
        hwr_above, hwr_top, sub_self, zero_add, mul_assoc, Polynomial.coeff_C_mul, hPQ_top,
        hP_top, hQ_top]
      have hsign : ((-1 : ℚ) ^ (r' + 1)) * ((-1 : ℚ) ^ (r' + 1)) = 1 := by
        rw [← pow_add, ← two_mul, pow_mul]; norm_num
      linear_combination ((1 / 3 : ℚ) * Ring.choose (((r' + 1 : ℕ) : ℚ) + 1 / 3) (r' + 1) *
        Ring.choose (((r' + 1 : ℕ) : ℚ) - 1 / 3) (r' + 1)) * hsign
  ext m
  rw [Polynomial.coeff_C_mul, Polynomial.coeff_X_pow]
  by_cases hm : m = 2 * r
  · subst hm; rw [if_pos rfl, mul_one, hlead]
  · rw [if_neg hm, mul_zero, hzero m hm]

private lemma abel_const_bounds (r : ℕ) :
    0 < (1 / 3 : ℚ) * Ring.choose ((r : ℚ) + 1 / 3) r * Ring.choose ((r : ℚ) - 1 / 3) r ∧
    (1 / 3 : ℚ) * Ring.choose ((r : ℚ) + 1 / 3) r * Ring.choose ((r : ℚ) - 1 / 3) r ≤ 1 / 3 := by
  obtain ⟨hpos1, hpos2⟩ := binom_coeff_pos r r (le_refl r)
  refine ⟨by positivity, ?_⟩
  suffices hprod : Ring.choose ((r : ℚ) + 1 / 3) r * Ring.choose ((r : ℚ) - 1 / 3) r ≤ 1 by linarith
  rw [ring_choose_eq_prod, ring_choose_eq_prod]
  have hnum : (∏ i ∈ Finset.range r, ((r : ℚ) + 1 / 3 - (i : ℚ))) *
      (∏ i ∈ Finset.range r, ((r : ℚ) - 1 / 3 - (i : ℚ))) ≤
      ((r.factorial : ℚ) * (r.factorial : ℚ)) := by
    rw [← Finset.prod_mul_distrib]
    have hfac_prod : (r.factorial : ℚ) = ∏ i ∈ Finset.range r, ((r - i : ℕ) : ℚ) := by
      rw [← Nat.cast_prod]
      congr 1
      have := Nat.descFactorial_eq_prod_range r r
      rw [Nat.descFactorial_self] at this
      exact this
    rw [hfac_prod, ← Finset.prod_mul_distrib]
    apply Finset.prod_le_prod
    · intro i hi; rw [Finset.mem_range] at hi
      have h1 : (i : ℚ) + 1 ≤ (r : ℚ) := by exact_mod_cast (show i + 1 ≤ r by omega)
      nlinarith
    · intro i hi; rw [Finset.mem_range] at hi
      rw [Nat.cast_sub (by omega)]
      nlinarith
  have hfp : (0 : ℚ) < (r.factorial : ℚ) * (r.factorial : ℚ) := by positivity
  rw [div_mul_div_comm, div_le_one hfp]
  exact hnum

/-- **Cauchy-MVT Remainder Theorem (Zero Integrals, Zero Power Series!)**:
For all `r : ℕ` and `0 < z < 1`,
`0 < P_r(z) - (1 - z)^(1/3) * Q_r(z) ≤ (z / (3 * (1 - z))) * (z^2 / (4 * (1 - z)))^r`! -/
private lemma pade_remainder_bounds (r : ℕ) {z : ℝ} (hz0 : 0 < z) (hz1 : z < 1) :
    0 < (P_poly r).eval₂ (algebraMap ℚ ℝ) z -
        (1 - z) ^ (1 / 3 : ℝ) * (Q_poly r).eval₂ (algebraMap ℚ ℝ) z ∧
    (P_poly r).eval₂ (algebraMap ℚ ℝ) z -
        (1 - z) ^ (1 / 3 : ℝ) * (Q_poly r).eval₂ (algebraMap ℚ ℝ) z ≤
      (z / (3 * (1 - z))) * (z ^ 2 / (4 * (1 - z))) ^ r := by
  let PR : ℝ[X] := (P_poly r).map (algebraMap ℚ ℝ)
  let QR : ℝ[X] := (Q_poly r).map (algebraMap ℚ ℝ)
  have hPeq : ∀ u : ℝ, (P_poly r).eval₂ (algebraMap ℚ ℝ) u = PR.eval u := fun u =>
    (Polynomial.eval_map (algebraMap ℚ ℝ) u).symm
  have hQeq : ∀ u : ℝ, (Q_poly r).eval₂ (algebraMap ℚ ℝ) u = QR.eval u := fun u =>
    (Polynomial.eval_map (algebraMap ℚ ℝ) u).symm
  let d_r : ℝ := ((1 / 3 : ℚ) * Ring.choose ((r : ℚ) + 1 / 3) r * Ring.choose ((r : ℚ) - 1 / 3) r : ℚ)
  have hdr_pos : 0 < d_r := by dsimp [d_r]; exact_mod_cast (abel_const_bounds r).1
  have hdr_le : d_r ≤ 1 / 3 := by
    have := (Rat.cast_le (K := ℝ)).mpr (abel_const_bounds r).2
    simpa [d_r] using this
  have hD_eval : ∀ u : ℝ,
      (1 - u) * ((derivative PR).eval u * QR.eval u - PR.eval u * (derivative QR).eval u) +
        (1 / 3 : ℝ) * PR.eval u * QR.eval u = d_r * u ^ (2 * r) := by
    intro u
    have hmap := congrArg (Polynomial.map (algebraMap ℚ ℝ)) (abel_identity r)
    have hev := congrArg (Polynomial.eval u) hmap
    simp only [Polynomial.map_add, Polynomial.map_sub, Polynomial.map_mul, Polynomial.map_one,
      Polynomial.map_X, Polynomial.map_C, Polynomial.map_pow,
      Polynomial.eval_add, Polynomial.eval_sub, Polynomial.eval_mul, Polynomial.eval_one,
      Polynomial.eval_X, Polynomial.eval_C, Polynomial.eval_pow] at hev
    simpa [PR, QR, d_r, Polynomial.derivative_map] using hev
  let h : ℝ → ℝ := fun u => PR.eval u / ((1 - u) ^ (1 / 3 : ℝ) * QR.eval u)
  let g : ℝ → ℝ := fun u => u ^ (2 * r + 1)
  let h' : ℝ → ℝ := fun u => d_r * u ^ (2 * r) / ((1 - u) ^ (4 / 3 : ℝ) * (QR.eval u) ^ 2)
  let g' : ℝ → ℝ := fun u => ((2 * r + 1 : ℕ) : ℝ) * u ^ (2 * r)
  have hQ_pos_on : ∀ u ∈ Icc (0 : ℝ) z, 0 < QR.eval u := fun u hu => by
    rw [← hQeq u]; exact (Q_poly_pos_and_bounds r hu.1 (lt_of_le_of_lt hu.2 hz1)).1
  have hh_cont : ContinuousOn h (Icc 0 z) := by
    apply ContinuousOn.div PR.continuous.continuousOn
    · apply ContinuousOn.mul
      · exact ((continuousOn_const.sub continuousOn_id).rpow_const
          (fun u hu => Or.inl (by dsimp; linarith [hu.2])))
      · exact QR.continuous.continuousOn
    · intro u hu
      exact (mul_pos (Real.rpow_pos_of_pos (by linarith [hu.2]) _) (hQ_pos_on u hu)).ne'
  have hg_cont : ContinuousOn g (Icc 0 z) := (continuous_pow (2 * r + 1)).continuousOn
  have hh_deriv : ∀ u ∈ Ioo (0 : ℝ) z, HasDerivAt h (h' u) u := by
    intro u hu
    have h1u : 0 < 1 - u := by linarith [hu.2]
    have hQu : 0 < QR.eval u := hQ_pos_on u ⟨hu.1.le, hu.2.le⟩
    have hden_ne : (1 - u) ^ (1 / 3 : ℝ) * QR.eval u ≠ 0 :=
      (mul_pos (Real.rpow_pos_of_pos h1u _) hQu).ne'
    have hlin : HasDerivAt (fun x : ℝ => 1 - x) (-1) u := by
      have h1 : HasDerivAt (fun x : ℝ => 1 - x) (0 - 1) u :=
        (hasDerivAt_const u (1 : ℝ)).sub (hasDerivAt_id' u)
      exact h1.congr_deriv (by norm_num)
    have hd_rpow : HasDerivAt (fun x : ℝ => (1 - x) ^ (1 / 3 : ℝ))
        ((-1 : ℝ) * (1 / 3 : ℝ) * (1 - u) ^ ((1 / 3 : ℝ) - 1)) u := by
      have := hlin.rpow_const (p := (1 / 3 : ℝ)) (Or.inl h1u.ne')
      exact this.congr_deriv (by ring)
    have hd_den : HasDerivAt (fun x : ℝ => (1 - x) ^ (1 / 3 : ℝ) * QR.eval x)
        ((-1 : ℝ) * (1 / 3 : ℝ) * (1 - u) ^ ((1 / 3 : ℝ) - 1) * QR.eval u +
          (1 - u) ^ (1 / 3 : ℝ) * (derivative QR).eval u) u :=
      hd_rpow.mul (QR.hasDerivAt u)
    have hd_quot : HasDerivAt h
        (((derivative PR).eval u * ((1 - u) ^ (1 / 3 : ℝ) * QR.eval u) -
          PR.eval u * ((-1 : ℝ) * (1 / 3 : ℝ) * (1 - u) ^ ((1 / 3 : ℝ) - 1) * QR.eval u +
            (1 - u) ^ (1 / 3 : ℝ) * (derivative QR).eval u)) /
         ((1 - u) ^ (1 / 3 : ℝ) * QR.eval u) ^ 2) u :=
      (PR.hasDerivAt u).div hd_den hden_ne
    refine hd_quot.congr_deriv ?_
    symm
    dsimp [h']
    have hr1 : (1 - u) ^ (1 / 3 : ℝ) * (1 - u) ^ (1 / 3 : ℝ) = (1 - u) ^ (2 / 3 : ℝ) := by
      rw [← Real.rpow_add h1u]; norm_num
    have hr2 : (1 - u) ^ (1 / 3 : ℝ) * (1 - u) ^ (2 / 3 : ℝ) = 1 - u := by
      rw [← Real.rpow_add h1u]; norm_num
    have hr3 : (1 - u) ^ ((1 / 3 : ℝ) - 1) * (1 - u) ^ (2 / 3 : ℝ) = 1 := by
      rw [← Real.rpow_add h1u]; norm_num
    have hr4 : (1 - u) ^ (2 / 3 : ℝ) * (1 - u) ^ (2 / 3 : ℝ) = (1 - u) ^ (4 / 3 : ℝ) := by
      rw [← Real.rpow_add h1u]; norm_num
    have h23_pos : 0 < (1 - u) ^ (2 / 3 : ℝ) := Real.rpow_pos_of_pos h1u _
    have h43_pos : 0 < (1 - u) ^ (4 / 3 : ℝ) := Real.rpow_pos_of_pos h1u _
    rw [← hD_eval u]
    have hden_sq : ((1 - u) ^ (1 / 3 : ℝ) * QR.eval u) ^ 2 = (1 - u) ^ (2 / 3 : ℝ) * (QR.eval u) ^ 2 := by
      rw [mul_pow, pow_two ((1 - u) ^ (1 / 3 : ℝ)), hr1]
    rw [hden_sq]
    rw [div_eq_div_iff (mul_pos h43_pos (sq_pos_of_pos hQu)).ne' (mul_pos h23_pos (sq_pos_of_pos hQu)).ne']
    have hlhs : ((1 - u) * ((derivative PR).eval u * QR.eval u - PR.eval u * (derivative QR).eval u) +
        (1 / 3 : ℝ) * PR.eval u * QR.eval u) * ((1 - u) ^ (2 / 3 : ℝ) * (QR.eval u) ^ 2) =
        (((derivative PR).eval u * ((1 - u) ^ (1 / 3 : ℝ) * QR.eval u) -
          PR.eval u * ((-1 : ℝ) * (1 / 3 : ℝ) * (1 - u) ^ ((1 / 3 : ℝ) - 1) * QR.eval u +
            (1 - u) ^ (1 / 3 : ℝ) * (derivative QR).eval u)) * (1 - u) ^ (2 / 3 : ℝ)) *
          ((1 - u) ^ (2 / 3 : ℝ) * (QR.eval u) ^ 2) := by
      congr 1
      linear_combination
        ((derivative PR).eval u * QR.eval u - PR.eval u * (derivative QR).eval u) * hr2.symm +
        ((1 / 3 : ℝ) * PR.eval u * QR.eval u) * hr3.symm
    rw [hlhs]
    linear_combination
      ((derivative PR).eval u * ((1 - u) ^ (1 / 3 : ℝ) * QR.eval u) -
        PR.eval u * ((-1 : ℝ) * (1 / 3 : ℝ) * (1 - u) ^ ((1 / 3 : ℝ) - 1) * QR.eval u +
          (1 - u) ^ (1 / 3 : ℝ) * (derivative QR).eval u)) * (QR.eval u) ^ 2 * hr4
  have hg_deriv : ∀ u ∈ Ioo (0 : ℝ) z, HasDerivAt g (g' u) u := fun u _ => by
    simpa [g, g'] using hasDerivAt_pow (2 * r + 1) u
  obtain ⟨ξ, hξ, hmvt⟩ := exists_ratio_hasDerivAt_eq_ratio_slope h h' hz0 hh_cont hh_deriv
    g g' hg_cont hg_deriv
  have hg0 : g 0 = 0 := zero_pow (Nat.succ_ne_zero _)
  have hh0 : h 0 = 1 := by
    dsimp [h]
    have hP0 : PR.eval 0 = (Nat.choose (2 * r) r : ℝ) := by
      have h1 : (P_poly r).eval 0 = (Nat.choose (2 * r) r : ℚ) := H_poly_eval_zero r (1 / 3)
      rw [← hPeq 0, Polynomial.eval₂_at_zero, Polynomial.coeff_zero_eq_eval_zero, h1]
      simp
    have hQ0 : QR.eval 0 = (Nat.choose (2 * r) r : ℝ) := by
      have h1 : (Q_poly r).eval 0 = (Nat.choose (2 * r) r : ℚ) := H_poly_eval_zero r (-1 / 3)
      rw [← hQeq 0, Polynomial.eval₂_at_zero, Polynomial.coeff_zero_eq_eval_zero, h1]
      simp
    have hcb_pos : (0 : ℝ) < (Nat.choose (2 * r) r : ℝ) := by
      exact_mod_cast Nat.choose_pos (by omega : r ≤ 2 * r)
    rw [hP0, hQ0]; simp [hcb_pos.ne']
  rw [hg0, sub_zero, hh0] at hmvt
  have hξ_pow : 0 < ξ ^ (2 * r) := pow_pos hξ.1 (2 * r)
  have h1ξ : 0 < 1 - ξ := by linarith [hξ.2]
  have h1z : 0 < 1 - z := by linarith
  have hQξ : 0 < QR.eval ξ := hQ_pos_on ξ ⟨hξ.1.le, hξ.2.le⟩
  have hQz : 0 < QR.eval z := hQ_pos_on z ⟨hz0.le, le_refl z⟩
  have hratio : h z - 1 = d_r * z ^ (2 * r + 1) /
      (((2 * r + 1 : ℕ) : ℝ) * (1 - ξ) ^ (4 / 3 : ℝ) * (QR.eval ξ) ^ 2) := by
    dsimp [g, h', g'] at hmvt
    have h2r1 : (0 : ℝ) < ((2 * r + 1 : ℕ) : ℝ) := by positivity
    have hden_pos : 0 < (1 - ξ) ^ (4 / 3 : ℝ) * (QR.eval ξ) ^ 2 := by positivity
    rw [eq_div_iff (by positivity)]
    field_simp [hden_pos.ne', hξ_pow.ne'] at hmvt
    linear_combination -hmvt
  have hrem_eq : PR.eval z - (1 - z) ^ (1 / 3 : ℝ) * QR.eval z =
      (1 - z) ^ (1 / 3 : ℝ) * QR.eval z * (h z - 1) := by
    dsimp [h]
    have hden : (1 - z) ^ (1 / 3 : ℝ) * QR.eval z ≠ 0 :=
      (mul_pos (Real.rpow_pos_of_pos h1z _) hQz).ne'
    field_simp [hden]
  rw [hPeq z, hQeq z, hrem_eq, hratio]
  constructor
  · positivity
  · have hpow43 : (1 - z) ^ (4 / 3 : ℝ) ≤ (1 - ξ) ^ (4 / 3 : ℝ) :=
      Real.rpow_le_rpow h1z.le (by linarith [hξ.2]) (by norm_num)
    have hQle : QR.eval z ≤ QR.eval ξ := by
      rw [← hQeq z, ← hQeq ξ]; exact Q_poly_antitone r hξ.2.le hz1
    have hQsq : (QR.eval z) ^ 2 ≤ (QR.eval ξ) ^ 2 := by nlinarith
    have hQlow : (4 * (1 - z)) ^ r / (2 * (r : ℝ) + 1) ≤ QR.eval z := by
      rw [← hQeq z]; exact (Q_poly_pos_and_bounds r hz0.le hz1).2.2
    have h2r1_eq : ((2 * r + 1 : ℕ) : ℝ) = 2 * (r : ℝ) + 1 := by push_cast; ring
    have hstep1 : (1 - z) ^ (1 / 3 : ℝ) * QR.eval z *
        (d_r * z ^ (2 * r + 1) / (((2 * r + 1 : ℕ) : ℝ) * (1 - ξ) ^ (4 / 3 : ℝ) * (QR.eval ξ) ^ 2)) ≤
        (1 - z) ^ (1 / 3 : ℝ) * QR.eval z *
        ((1 / 3 : ℝ) * z ^ (2 * r + 1) / (((2 * r + 1 : ℕ) : ℝ) * (1 - z) ^ (4 / 3 : ℝ) * (QR.eval z) ^ 2)) := by
      apply mul_le_mul_of_nonneg_left _ (by positivity)
      apply div_le_div₀ (by positivity)
      · exact mul_le_mul_of_nonneg_right hdr_le (by positivity)
      · positivity
      · exact mul_le_mul (mul_le_mul_of_nonneg_left hpow43 (by positivity)) hQsq (by positivity) (by positivity)
    have h13_43 : (1 - z) ^ (1 / 3 : ℝ) * (1 - z) = (1 - z) ^ (4 / 3 : ℝ) := by
      conv_lhs => arg 2; rw [← Real.rpow_one (1 - z)]
      rw [← Real.rpow_add h1z]; norm_num
    have hstep2 : (1 - z) ^ (1 / 3 : ℝ) * QR.eval z *
        ((1 / 3 : ℝ) * z ^ (2 * r + 1) / (((2 * r + 1 : ℕ) : ℝ) * (1 - z) ^ (4 / 3 : ℝ) * (QR.eval z) ^ 2)) =
        z ^ (2 * r + 1) / (3 * (1 - z) * (((2 * r + 1 : ℕ) : ℝ) * QR.eval z)) := by
      rw [← h13_43]
      have h13ne : (1 - z) ^ (1 / 3 : ℝ) ≠ 0 := (Real.rpow_pos_of_pos h1z _).ne'
      have h2r1ne : ((2 * r + 1 : ℕ) : ℝ) ≠ 0 := by positivity
      field_simp [h13ne, h1z.ne', hQz.ne', h2r1ne]
    have hprod_low : (4 * (1 - z)) ^ r ≤ ((2 * r + 1 : ℕ) : ℝ) * QR.eval z := by
      rw [h2r1_eq]
      exact (div_le_iff₀ (by positivity : (0 : ℝ) < 2 * (r : ℝ) + 1)).mp hQlow |> fun h => by linarith only [h]
    have hstep3 : z ^ (2 * r + 1) / (3 * (1 - z) * (((2 * r + 1 : ℕ) : ℝ) * QR.eval z)) ≤
        (z / (3 * (1 - z))) * (z ^ 2 / (4 * (1 - z))) ^ r := by
      rw [div_pow, ← pow_mul, ← mul_div_mul_comm, ← pow_succ']
      apply div_le_div_of_nonneg_left (by positivity) (by positivity)
      exact mul_le_mul_of_nonneg_left hprod_low (by positivity)
    exact (hstep1.trans_eq hstep2).trans hstep3

/-- Helper: if `W : ℝ[X]` satisfies `|W(z)| ≤ C * z^N` on `(0, 1/2)`, then `W.coeff m = 0` for all `m < N`. -/
private lemma poly_coeff_zero_of_bound {W : ℝ[X]} {N : ℕ} {C : ℝ} (hC : 0 ≤ C)
    (hbnd : ∀ z ∈ Ioo (0 : ℝ) (1 / 2), |W.eval z| ≤ C * z ^ N) :
    ∀ m < N, W.coeff m = 0 := by
  intro m
  induction m using Nat.strong_induction_on with
  | h k ih =>
    intro hkN
    by_contra hne
    let d := W.natDegree
    let M : ℝ := ∑ i ∈ Finset.range (d + 1), |W.coeff i|
    have hM_nn : 0 ≤ M := Finset.sum_nonneg (fun _ _ => abs_nonneg _)
    have hcoeff_pos : 0 < |W.coeff k| := abs_pos.mpr hne
    let z : ℝ := min (1 / 4) (|W.coeff k| / (2 * (M + C + 1)))
    have hz_pos : 0 < z := lt_min (by norm_num) (div_pos hcoeff_pos (by linarith))
    have hz_lt : z < 1 / 2 := lt_of_le_of_lt (min_le_left _ _) (by norm_num)
    have hz_le1 : z ≤ 1 := by linarith
    have hz_le_rat : z ≤ |W.coeff k| / (2 * (M + C + 1)) := min_le_right _ _
    have hMC_pos : 0 < M + C + 1 := by linarith
    have htail_le : |W.eval z - W.coeff k * z ^ k| ≤ M * z ^ (k + 1) := by
      rw [Polynomial.eval_eq_sum_range]
      have hkd : k ≤ d := Polynomial.le_natDegree_of_ne_zero hne
      have hsplit : (∑ i ∈ Finset.range (d + 1), W.coeff i * z ^ i) - W.coeff k * z ^ k =
          ∑ i ∈ (Finset.range (d + 1)).erase k, W.coeff i * z ^ i := by
        rw [← Finset.add_sum_erase (Finset.range (d + 1)) (fun i => W.coeff i * z ^ i) (a := k)
          (Finset.mem_range.mpr (by omega))]; ring
      rw [hsplit]
      calc |∑ i ∈ (Finset.range (d + 1)).erase k, W.coeff i * z ^ i|
          ≤ ∑ i ∈ (Finset.range (d + 1)).erase k, |W.coeff i * z ^ i| := Finset.abs_sum_le_sum_abs _ _
        _ ≤ ∑ i ∈ (Finset.range (d + 1)).erase k, |W.coeff i| * z ^ (k + 1) := by
            apply Finset.sum_le_sum; intro i hi
            rw [Finset.mem_erase] at hi
            by_cases hlt : i < k
            · rw [ih i hlt (by omega), zero_mul, abs_zero]; positivity
            · rw [abs_mul, abs_of_pos (pow_pos hz_pos i)]
              exact mul_le_mul_of_nonneg_left (pow_le_pow_of_le_one hz_pos.le hz_le1 (by omega)) (abs_nonneg _)
        _ = (∑ i ∈ (Finset.range (d + 1)).erase k, |W.coeff i|) * z ^ (k + 1) := (Finset.sum_mul _ _ _).symm
        _ ≤ M * z ^ (k + 1) := by
            apply mul_le_mul_of_nonneg_right _ (pow_nonneg hz_pos.le _)
            exact Finset.sum_le_sum_of_subset_of_nonneg (Finset.erase_subset k _) (fun _ _ _ => abs_nonneg _)
    have hlow : |W.coeff k| * z ^ k - M * z ^ (k + 1) ≤ |W.eval z| := by
      have h1 : |W.coeff k * z ^ k| - |W.eval z - W.coeff k * z ^ k| ≤ |W.eval z| := by
        have := abs_sub_abs_le_abs_sub (W.coeff k * z ^ k) (W.eval z)
        rw [abs_sub_comm] at this; linarith
      rw [abs_mul, abs_of_pos (pow_pos hz_pos k)] at h1
      linarith
    have hup : |W.eval z| ≤ C * z ^ (k + 1) :=
      (hbnd z ⟨hz_pos, hz_lt⟩).trans (mul_le_mul_of_nonneg_left (pow_le_pow_of_le_one hz_pos.le hz_le1 (by omega)) hC)
    have hcontra : |W.coeff k| * z ^ k ≤ (M + C) * z ^ (k + 1) := by linarith
    rw [pow_succ, ← mul_assoc] at hcontra
    have hdiv : |W.coeff k| ≤ (M + C) * z := by
      have hzk : 0 < z ^ k := pow_pos hz_pos k
      nlinarith
    have hmul := (le_div_iff₀ (by linarith : (0 : ℝ) < 2 * (M + C + 1))).mp hz_le_rat
    nlinarith

/-- **Non-Vanishing Wronskian**: `P_r(z) * Q_{r+1}(z) - P_{r+1}(z) * Q_r(z) ≠ 0` for all `z > 0`! -/
private lemma pade_wronskian_ne_zero (r : ℕ) {z : ℝ} (hz : 0 < z) :
    (P_poly r).eval₂ (algebraMap ℚ ℝ) z * (Q_poly (r + 1)).eval₂ (algebraMap ℚ ℝ) z -
      (P_poly (r + 1)).eval₂ (algebraMap ℚ ℝ) z * (Q_poly r).eval₂ (algebraMap ℚ ℝ) z ≠ 0 := by
  let W : ℚ[X] := P_poly r * Q_poly (r + 1) - P_poly (r + 1) * Q_poly r
  let WR : ℝ[X] := W.map (algebraMap ℚ ℝ)
  have hdegW : W.natDegree ≤ 2 * r + 1 := by
    refine (Polynomial.natDegree_sub_le _ _).trans (max_le ?_ ?_)
    · exact Polynomial.natDegree_mul_le.trans (by
        have h1 : (P_poly r).natDegree ≤ r := H_poly_natDegree_le r (1 / 3)
        have h2 : (Q_poly (r + 1)).natDegree ≤ r + 1 := H_poly_natDegree_le (r + 1) (-1 / 3)
        omega)
    · exact Polynomial.natDegree_mul_le.trans (by
        have h1 : (P_poly (r + 1)).natDegree ≤ r + 1 := H_poly_natDegree_le (r + 1) (1 / 3)
        have h2 : (Q_poly r).natDegree ≤ r := H_poly_natDegree_le r (-1 / 3)
        omega)
  have hbound_WR : ∀ u ∈ Ioo (0 : ℝ) (1 / 2),
      |WR.eval u| ≤ (4 ^ (r + 1) * 2) * u ^ (2 * r + 1) := by
    intro u hu
    have h1u : (1 / 2 : ℝ) < 1 - u := by linarith [hu.2]
    have hWr_eq : WR.eval u =
        (Q_poly (r + 1)).eval₂ (algebraMap ℚ ℝ) u *
          ((P_poly r).eval₂ (algebraMap ℚ ℝ) u - (1 - u) ^ (1 / 3 : ℝ) * (Q_poly r).eval₂ (algebraMap ℚ ℝ) u) -
        (Q_poly r).eval₂ (algebraMap ℚ ℝ) u *
          ((P_poly (r + 1)).eval₂ (algebraMap ℚ ℝ) u - (1 - u) ^ (1 / 3 : ℝ) * (Q_poly (r + 1)).eval₂ (algebraMap ℚ ℝ) u) := by
      dsimp [WR, W]
      simp only [Polynomial.map_sub, Polynomial.map_mul, Polynomial.eval_sub, Polynomial.eval_mul,
        Polynomial.eval_map]
      ring
    rw [hWr_eq]
    have hQ1 := Q_poly_pos_and_bounds (r + 1) hu.1.le (by linarith [hu.2])
    have hQ0 := Q_poly_pos_and_bounds r hu.1.le (by linarith [hu.2])
    have hE0 := pade_remainder_bounds r hu.1 (by linarith [hu.2])
    have hE1 := pade_remainder_bounds (r + 1) hu.1 (by linarith [hu.2])
    have hE0_le : (P_poly r).eval₂ (algebraMap ℚ ℝ) u - (1 - u) ^ (1 / 3 : ℝ) * (Q_poly r).eval₂ (algebraMap ℚ ℝ) u ≤
        u ^ (2 * r + 1) := by
      refine hE0.2.trans ?_
      have h1 : u / (3 * (1 - u)) ≤ u := by
        rw [div_le_iff₀ (by linarith)]; nlinarith [hu.1, h1u]
      have h2 : u ^ 2 / (4 * (1 - u)) ≤ u ^ 2 := by
        rw [div_le_iff₀ (by linarith)]; nlinarith [sq_nonneg u, h1u]
      calc (u / (3 * (1 - u))) * (u ^ 2 / (4 * (1 - u))) ^ r
          ≤ u * (u ^ 2) ^ r := mul_le_mul h1 (pow_le_pow_left₀ (by positivity) h2 r) (by positivity) hu.1.le
        _ = u ^ (2 * r + 1) := by rw [← pow_mul, mul_comm 2 r, ← pow_succ']
    have hE1_le : (P_poly (r + 1)).eval₂ (algebraMap ℚ ℝ) u - (1 - u) ^ (1 / 3 : ℝ) * (Q_poly (r + 1)).eval₂ (algebraMap ℚ ℝ) u ≤
        u ^ (2 * r + 1) := by
      refine hE1.2.trans ?_
      have h1 : u / (3 * (1 - u)) ≤ u := by
        rw [div_le_iff₀ (by linarith)]; nlinarith [hu.1, h1u]
      have h2 : u ^ 2 / (4 * (1 - u)) ≤ u ^ 2 := by
        rw [div_le_iff₀ (by linarith)]; nlinarith [sq_nonneg u, h1u]
      calc (u / (3 * (1 - u))) * (u ^ 2 / (4 * (1 - u))) ^ (r + 1)
          ≤ u * (u ^ 2) ^ (r + 1) := mul_le_mul h1 (pow_le_pow_left₀ (by positivity) h2 (r + 1)) (by positivity) hu.1.le
        _ = u ^ (2 * r + 3) := by rw [← pow_mul, mul_comm 2 (r + 1), ← pow_succ']; congr 1; omega
        _ ≤ u ^ (2 * r + 1) := pow_le_pow_of_le_one hu.1.le (by linarith [hu.2]) (by omega)
    calc |(Q_poly (r + 1)).eval₂ (algebraMap ℚ ℝ) u *
            ((P_poly r).eval₂ (algebraMap ℚ ℝ) u - (1 - u) ^ (1 / 3 : ℝ) * (Q_poly r).eval₂ (algebraMap ℚ ℝ) u) -
          (Q_poly r).eval₂ (algebraMap ℚ ℝ) u *
            ((P_poly (r + 1)).eval₂ (algebraMap ℚ ℝ) u - (1 - u) ^ (1 / 3 : ℝ) * (Q_poly (r + 1)).eval₂ (algebraMap ℚ ℝ) u)|
        ≤ |(Q_poly (r + 1)).eval₂ (algebraMap ℚ ℝ) u *
            ((P_poly r).eval₂ (algebraMap ℚ ℝ) u - (1 - u) ^ (1 / 3 : ℝ) * (Q_poly r).eval₂ (algebraMap ℚ ℝ) u)| +
          |(Q_poly r).eval₂ (algebraMap ℚ ℝ) u *
            ((P_poly (r + 1)).eval₂ (algebraMap ℚ ℝ) u - (1 - u) ^ (1 / 3 : ℝ) * (Q_poly (r + 1)).eval₂ (algebraMap ℚ ℝ) u)| :=
          abs_sub _ _
      _ ≤ (4 : ℝ) ^ (r + 1) * u ^ (2 * r + 1) + (4 : ℝ) ^ r * u ^ (2 * r + 1) := by
          rw [abs_of_pos (mul_pos hQ1.1 hE0.1), abs_of_pos (mul_pos hQ0.1 hE1.1)]
          exact add_le_add (mul_le_mul hQ1.2.1 hE0_le hE0.1.le (by positivity))
            (mul_le_mul hQ0.2.1 hE1_le hE1.1.le (by positivity))
      _ ≤ (4 ^ (r + 1) * 2) * u ^ (2 * r + 1) := by
          have : (4 : ℝ) ^ r ≤ (4 : ℝ) ^ (r + 1) := pow_le_pow_right₀ (by norm_num) (Nat.le_succ r)
          nlinarith [pow_pos hu.1 (2 * r + 1)]
  have hlow_zero : ∀ m < 2 * r + 1, WR.coeff m = 0 :=
    poly_coeff_zero_of_bound (by positivity) hbound_WR
  have hWR_monomial : WR = C (WR.coeff (2 * r + 1)) * X ^ (2 * r + 1) := by
    ext m
    rw [Polynomial.coeff_C_mul, Polynomial.coeff_X_pow]
    by_cases hm : m = 2 * r + 1
    · subst hm; simp
    · rw [if_neg hm, mul_zero]
      rcases lt_or_gt_of_ne hm with hlt | hgt
      · exact hlow_zero m hlt
      · apply Polynomial.coeff_eq_zero_of_natDegree_lt
        exact (Polynomial.natDegree_map_le (f := algebraMap ℚ ℝ) (p := W)).trans_lt (by omega)
  -- Leading coefficient `W.coeff (2*r + 1)` is strictly positive!
  have hW_lead_pos : 0 < W.coeff (2 * r + 1) := by
    have hPr_deg : (P_poly r).natDegree ≤ r := H_poly_natDegree_le r (1 / 3)
    have hQr_deg : (Q_poly r).natDegree ≤ r := H_poly_natDegree_le r (-1 / 3)
    have hPr1_deg : (P_poly (r + 1)).natDegree ≤ r + 1 := H_poly_natDegree_le (r + 1) (1 / 3)
    have hQr1_deg : (Q_poly (r + 1)).natDegree ≤ r + 1 := H_poly_natDegree_le (r + 1) (-1 / 3)
    have hmul_top : ∀ (A B : ℚ[X]) (da db : ℕ), A.natDegree ≤ da → B.natDegree ≤ db →
        (A * B).coeff (da + db) = A.coeff da * B.coeff db := by
      intro A B da db hA hB
      rw [Polynomial.coeff_mul,
        Finset.Nat.sum_antidiagonal_eq_sum_range_succ (fun i j => A.coeff i * B.coeff j) (da + db),
        Finset.sum_eq_single da]
      · simp
      · intro i hi hne; rw [Finset.mem_range] at hi
        by_cases hgt : da < i
        · rw [Polynomial.coeff_eq_zero_of_natDegree_lt (by omega : A.natDegree < i), zero_mul]
        · rw [Polynomial.coeff_eq_zero_of_natDegree_lt (by omega : B.natDegree < da + db - i), mul_zero]
      · intro hnm; exact absurd (Finset.mem_range.mpr (by omega)) hnm
    dsimp [W]
    rw [Polynomial.coeff_sub, show 2 * r + 1 = r + (r + 1) by omega,
      hmul_top (P_poly r) (Q_poly (r + 1)) r (r + 1) hPr_deg hQr1_deg,
      show r + (r + 1) = (r + 1) + r by omega,
      hmul_top (P_poly (r + 1)) (Q_poly r) (r + 1) r hPr1_deg hQr_deg]
    have hcoef_top : ∀ (k : ℕ) (s : ℚ), (H_poly k s).coeff k = Ring.choose ((k : ℚ) + s) k * (-1) ^ k := by
      intro k s; rw [H_poly_coeff, if_pos (le_refl k), show 2 * k - k = k by omega,
        Nat.choose_self, Nat.cast_one, one_mul]
    dsimp [P_poly, Q_poly]
    rw [hcoef_top r (1 / 3), hcoef_top (r + 1) (-1 / 3), hcoef_top (r + 1) (1 / 3), hcoef_top r (-1 / 3)]
    have hsign : (-1 : ℚ) ^ r * (-1 : ℚ) ^ (r + 1) = -1 := by
      rw [← pow_add, show r + (r + 1) = 2 * r + 1 by omega, pow_succ, pow_mul]; norm_num
    have hsign2 : (-1 : ℚ) ^ (r + 1) * (-1 : ℚ) ^ r = -1 := by rw [mul_comm, hsign]
    have hq1 : Ring.choose (((r + 1 : ℕ) : ℚ) - 1 / 3) (r + 1) =
        ((r : ℚ) + 2 / 3) / ((r + 1 : ℕ) : ℚ) * Ring.choose ((r : ℚ) - 1 / 3) r := by
      rw [ring_choose_eq_prod, ring_choose_eq_prod, Nat.factorial_succ, Finset.prod_range_succ']
      have hprod : ∏ i ∈ Finset.range r, (((r + 1 : ℕ) : ℚ) - 1 / 3 - ((i + 1 : ℕ) : ℚ)) =
          ∏ i ∈ Finset.range r, ((r : ℚ) - 1 / 3 - (i : ℚ)) := by
        apply Finset.prod_congr rfl; intro i _; push_cast; ring
      rw [hprod]
      have hrf : (r.factorial : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.factorial_ne_zero r)
      have hr1 : ((r + 1 : ℕ) : ℚ) ≠ 0 := by positivity
      push_cast; field_simp [hrf, hr1]; ring
    have hp1 : Ring.choose (((r + 1 : ℕ) : ℚ) + 1 / 3) (r + 1) =
        ((r : ℚ) + 4 / 3) / ((r + 1 : ℕ) : ℚ) * Ring.choose ((r : ℚ) + 1 / 3) r := by
      rw [ring_choose_eq_prod, ring_choose_eq_prod, Nat.factorial_succ, Finset.prod_range_succ']
      have hprod : ∏ i ∈ Finset.range r, (((r + 1 : ℕ) : ℚ) + 1 / 3 - ((i + 1 : ℕ) : ℚ)) =
          ∏ i ∈ Finset.range r, ((r : ℚ) + 1 / 3 - (i : ℚ)) := by
        apply Finset.prod_congr rfl; intro i _; push_cast; ring
      rw [hprod]
      have hrf : (r.factorial : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.factorial_ne_zero r)
      have hr1 : ((r + 1 : ℕ) : ℚ) ≠ 0 := by positivity
      push_cast; field_simp [hrf, hr1]; ring
    have hrewrite : ∀ x : ℚ, x + (-1 / 3 : ℚ) = x - 1 / 3 := fun _ => by ring
    rw [hrewrite, hrewrite, hq1, hp1]
    have hval : Ring.choose ((r : ℚ) + 1 / 3) r * (-1) ^ r *
          (((r : ℚ) + 2 / 3) / ((r + 1 : ℕ) : ℚ) * Ring.choose ((r : ℚ) - 1 / 3) r * (-1) ^ (r + 1)) -
        (((r : ℚ) + 4 / 3) / ((r + 1 : ℕ) : ℚ) * Ring.choose ((r : ℚ) + 1 / 3) r * (-1) ^ (r + 1)) *
          (Ring.choose ((r : ℚ) - 1 / 3) r * (-1) ^ r) =
        (2 / 3 : ℚ) / ((r + 1 : ℕ) : ℚ) *
          Ring.choose ((r : ℚ) + 1 / 3) r * Ring.choose ((r : ℚ) - 1 / 3) r := by
      linear_combination
        (Ring.choose ((r : ℚ) + 1 / 3) r * Ring.choose ((r : ℚ) - 1 / 3) r *
          (((r : ℚ) + 2 / 3) / ((r + 1 : ℕ) : ℚ))) * hsign -
        (Ring.choose ((r : ℚ) + 1 / 3) r * Ring.choose ((r : ℚ) - 1 / 3) r *
          (((r : ℚ) + 4 / 3) / ((r + 1 : ℕ) : ℚ))) * hsign2
    rw [hval]
    have hp := (binom_coeff_pos r r (le_refl r)).1
    have hq := (binom_coeff_pos r r (le_refl r)).2
    positivity
  have hWR_eval : WR.eval z = ((W.coeff (2 * r + 1) : ℚ) : ℝ) * z ^ (2 * r + 1) := by
    conv_lhs => rw [hWR_monomial]
    simp [WR, Polynomial.coeff_map]
  have hWR_eq : WR.eval z =
      (P_poly r).eval₂ (algebraMap ℚ ℝ) z * (Q_poly (r + 1)).eval₂ (algebraMap ℚ ℝ) z -
        (P_poly (r + 1)).eval₂ (algebraMap ℚ ℝ) z * (Q_poly r).eval₂ (algebraMap ℚ ℝ) z := by
    dsimp [WR, W]
    simp [Polynomial.eval_map]
  rw [← hWR_eq, hWR_eval]
  exact (mul_pos (by exact_mod_cast hW_lead_pos) (pow_pos hz (2 * r + 1))).ne'

/-! ## Section 3: Generic Rational-Exponent Baker–Padé Irrationality Theorem (ZERO `Real.log`!) -/

/-- **Generic Baker–Padé Effective Irrationality Bound**:
For `X > Y > 0`, `k = X - Y`, `θ = (Y/X)^(1/3)`, `c3_sq = 3` (if `3 ∣ k`) or `27`,
`M_sq = 16 * c3_sq * X^2`, `E_sq = c3_sq * k^4 / (16 * Y^2)`, `e0 = k / (3 * Y)`:
for any `m, d ≥ 1` with `M_sq^d * E_sq^m ≤ 1` and any integers `P, Q` with `Q ≥ 1` and `2*e0*Q ≥ 1`,
`1 < (2 * M_sq)^d * (2 * e0 * Q)^m * |Q * θ - P|^d`! -/
private theorem baker_pade_lower {X Y k c3_sq m d : ℕ}
    (hY : 0 < Y) (hk : 0 < k) (hX : X = Y + k)
    (hc3 : (3 ∣ k ∧ c3_sq = 3) ∨ c3_sq = 27)
    (hd : 1 ≤ d)
    (hE_lt1 : ((c3_sq : ℝ) * (k : ℝ) ^ 4) < 16 * (Y : ℝ) ^ 2)
    (hME : ((16 * c3_sq * X ^ 2 : ℚ) ^ d) * (((c3_sq * k ^ 4 : ℚ) / (16 * Y ^ 2 : ℚ)) ^ m) ≤ 1)
    {P Q : ℕ} (hQ : 1 ≤ Q)
    (hQbig : (1 : ℝ) ≤ 2 * ((k : ℝ) / (3 * (Y : ℝ))) * (Q : ℝ)) :
    (1 : ℝ) < (2 * (16 * (c3_sq : ℝ) * (X : ℝ) ^ 2)) ^ d *
        (2 * ((k : ℝ) / (3 * (Y : ℝ))) * (Q : ℝ)) ^ m *
        |(Q : ℝ) * ((Y : ℝ) / (X : ℝ)) ^ (1 / 3 : ℝ) - (P : ℝ)| ^ d := by
  have hXpos : (0 : ℝ) < (X : ℝ) := by exact_mod_cast (show 0 < X by omega)
  have hYpos : (0 : ℝ) < (Y : ℝ) := by exact_mod_cast hY
  have hkpos : (0 : ℝ) < (k : ℝ) := by exact_mod_cast hk
  have hc3pos : (0 : ℝ) < (c3_sq : ℝ) := by
    rcases hc3 with ⟨_, rfl⟩ | rfl <;> norm_num
  let z : ℝ := (k : ℝ) / (X : ℝ)
  have hz0 : 0 < z := div_pos hkpos hXpos
  have hz1 : z < 1 := by
    dsimp [z]; rw [div_lt_one hXpos]; exact_mod_cast (show k < X by omega)
  have h1z : 1 - z = (Y : ℝ) / (X : ℝ) := by
    dsimp [z]; rw [hX]; push_cast; field_simp [hXpos.ne']; ring
  let M : ℝ := 4 * Real.sqrt (c3_sq : ℝ) * (X : ℝ)
  let E : ℝ := Real.sqrt (c3_sq : ℝ) * (k : ℝ) ^ 2 / (4 * (Y : ℝ))
  let e0 : ℝ := (k : ℝ) / (3 * (Y : ℝ))
  have hM_sq : M ^ 2 = 16 * (c3_sq : ℝ) * (X : ℝ) ^ 2 := by
    dsimp [M]; rw [mul_pow, mul_pow, Real.sq_sqrt hc3pos.le]; ring
  have hE_sq : E ^ 2 = (c3_sq : ℝ) * (k : ℝ) ^ 4 / (16 * (Y : ℝ) ^ 2) := by
    dsimp [E]; rw [div_pow, mul_pow, Real.sq_sqrt hc3pos.le]; ring
  have hM_pos : 0 < M := by dsimp [M]; positivity
  have hE_pos : 0 < E := by dsimp [E]; positivity
  have hE_lt : E < 1 := by
    have hE2_lt : E ^ 2 < 1 := by rw [hE_sq, div_lt_one (by positivity)]; exact hE_lt1
    nlinarith [sq_nonneg (E - 1)]
  have hME_real : M ^ d * E ^ m ≤ 1 := by
    have hsq : (M ^ d * E ^ m) ^ 2 ≤ 1 := by
      rw [mul_pow, ← pow_mul, ← pow_mul, mul_comm d 2, mul_comm m 2, pow_mul, pow_mul, hM_sq, hE_sq]
      have := (Rat.cast_le (K := ℝ)).mpr hME
      simpa using this
    have hnn : 0 ≤ M ^ d * E ^ m := by positivity
    nlinarith
  -- Construct integer Padé approximants `A_r, B_r` for every `r : ℕ`
  let scale : ℕ → ℚ := fun r =>
    (if 3 ∣ k ∧ c3_sq = 3 then (3 : ℚ) ^ (r / 2) else (3 : ℚ) ^ (r + r / 2)) * (X : ℚ) ^ r
  have hscale_pos : ∀ r, (0 : ℝ) < (scale r : ℝ) := fun r => by
    dsimp [scale]; push_cast; split_ifs <;> positivity
  have hscale_le : ∀ r, (scale r : ℝ) ≤ (Real.sqrt (c3_sq : ℝ) * (X : ℝ)) ^ r := by
    intro r
    dsimp [scale]
    rw [mul_pow]
    push_cast
    apply mul_le_mul_of_nonneg_right _ (by positivity)
    split_ifs with hif
    · rw [hif.2]; push_cast
      have hsq : ((3 : ℝ) ^ (r / 2)) ^ 2 ≤ (Real.sqrt 3 ^ r) ^ 2 := by
        rw [← pow_mul, ← pow_mul, mul_comm r 2, pow_mul (Real.sqrt 3) 2 r, Real.sq_sqrt (by norm_num)]
        exact pow_le_pow_right₀ (by norm_num) (by omega)
      nlinarith [pow_nonneg (Real.sqrt_nonneg 3) r]
    · have h27 : c3_sq = 27 := hc3.resolve_left hif
      rw [h27]; push_cast
      have hsq : ((3 : ℝ) ^ (r + r / 2)) ^ 2 ≤ (Real.sqrt 27 ^ r) ^ 2 := by
        rw [← pow_mul, ← pow_mul, mul_comm r 2, pow_mul (Real.sqrt 27) 2 r, Real.sq_sqrt (by norm_num)]
        have h27eq : (27 : ℝ) = 3 ^ 3 := by norm_num
        rw [h27eq, ← pow_mul]
        exact pow_le_pow_right₀ (by norm_num) (by omega)
      nlinarith [pow_nonneg (Real.sqrt_nonneg 27) r]
  have hAB_int : ∀ r, ∃ A B : ℤ,
      (A : ℝ) = (scale r : ℝ) * (P_poly r).eval₂ (algebraMap ℚ ℝ) z ∧
      (B : ℝ) = (scale r : ℝ) * (Q_poly r).eval₂ (algebraMap ℚ ℝ) z := by
    intro r
    have hP := H_poly_int r 1 X k (by omega)
    have hQ' := H_poly_int r (-1) X k (by omega)
    have hP_eval : (P_poly r).eval ((k : ℚ) / (X : ℚ)) =
        (H_poly r ((1 : ℤ) / 3 : ℚ)).eval ((k : ℚ) / (X : ℚ)) := by
      simp [P_poly]
    have hQ_eval : (Q_poly r).eval ((k : ℚ) / (X : ℚ)) =
        (H_poly r ((-1 : ℤ) / 3 : ℚ)).eval ((k : ℚ) / (X : ℚ)) := by
      simp [Q_poly]
    have hlift : ∀ (p : ℚ[X]), ((p.eval ((k : ℚ) / (X : ℚ)) : ℚ) : ℝ) =
        p.eval₂ (algebraMap ℚ ℝ) z := fun p => by
      have := Polynomial.hom_eval₂ p (RingHom.id ℚ) (algebraMap ℚ ℝ) ((k : ℚ) / (X : ℚ))
      simpa [z, Polynomial.eval₂_id] using this
    by_cases hif : 3 ∣ k ∧ c3_sq = 3
    · obtain ⟨A, hA⟩ := hP.2 hif.1
      obtain ⟨B, hB⟩ := hQ'.2 hif.1
      refine ⟨A, B, ?_, ?_⟩
      · have hA' : (scale r) * (P_poly r).eval ((k : ℚ) / (X : ℚ)) = (A : ℚ) := by
          dsimp [scale]; rw [if_pos hif, hP_eval]; exact hA
        have := congrArg (algebraMap ℚ ℝ) hA'
        simpa [hlift] using this.symm
      · have hB' : (scale r) * (Q_poly r).eval ((k : ℚ) / (X : ℚ)) = (B : ℚ) := by
          dsimp [scale]; rw [if_pos hif, hQ_eval]; exact hB
        have := congrArg (algebraMap ℚ ℝ) hB'
        simpa [hlift] using this.symm
    · obtain ⟨A, hA⟩ := hP.1
      obtain ⟨B, hB⟩ := hQ'.1
      refine ⟨A, B, ?_, ?_⟩
      · have hA' : (scale r) * (P_poly r).eval ((k : ℚ) / (X : ℚ)) = (A : ℚ) := by
          dsimp [scale]; rw [if_neg hif, hP_eval]; exact hA
        have := congrArg (algebraMap ℚ ℝ) hA'
        simpa [hlift] using this.symm
      · have hB' : (scale r) * (Q_poly r).eval ((k : ℚ) / (X : ℚ)) = (B : ℚ) := by
          dsimp [scale]; rw [if_neg hif, hQ_eval]; exact hB
        have := congrArg (algebraMap ℚ ℝ) hB'
        simpa [hlift] using this.symm
  -- Find minimal `r ≥ 1` with `2 * e0 * Q * E^r < 1` (since `E < 1`, `E^r → 0`!)
  have hex_r : ∃ r : ℕ, 2 * e0 * (Q : ℝ) * E ^ r < 1 := by
    have htend : Filter.Tendsto (fun n : ℕ => 2 * e0 * (Q : ℝ) * E ^ n) Filter.atTop (nhds 0) := by
      simpa using (tendsto_pow_atTop_nhds_zero_of_lt_one hE_pos.le hE_lt).const_mul (2 * e0 * (Q : ℝ))
    obtain ⟨N, hN⟩ := Filter.eventually_atTop.mp ((tendsto_order.mp htend).2 1 (by norm_num))
    exact ⟨N, hN N (le_refl N)⟩
  classical
  let r := Nat.find hex_r
  have hr_lt : 2 * e0 * (Q : ℝ) * E ^ r < 1 := Nat.find_spec hex_r
  have hr_pos : 1 ≤ r := by
    by_contra! h0
    have : r = 0 := by omega
    rw [this, pow_zero, mul_one] at hr_lt
    linarith only [hr_lt, hQbig]
  have hr_prev : (1 : ℝ) ≤ 2 * e0 * (Q : ℝ) * E ^ (r - 1) := by
    have hnot := Nat.find_min hex_r (show r - 1 < r by omega)
    linarith only [hnot]
  obtain ⟨Ar, Br, hAr, hBr⟩ := hAB_int r
  obtain ⟨Ar1, Br1, hAr1, hBr1⟩ := hAB_int (r + 1)
  have hdet_ne : Ar * Br1 - Ar1 * Br ≠ 0 := by
    intro h0
    have hR : (Ar : ℝ) * (Br1 : ℝ) - (Ar1 : ℝ) * (Br : ℝ) = 0 := by exact_mod_cast h0
    rw [hAr, hBr, hAr1, hBr1] at hR
    have hfac : (scale r : ℝ) * (scale (r + 1) : ℝ) *
        ((P_poly r).eval₂ (algebraMap ℚ ℝ) z * (Q_poly (r + 1)).eval₂ (algebraMap ℚ ℝ) z -
          (P_poly (r + 1)).eval₂ (algebraMap ℚ ℝ) z * (Q_poly r).eval₂ (algebraMap ℚ ℝ) z) = 0 := by
      linarith only [hR]
    exact pade_wronskian_ne_zero r hz0
      ((mul_eq_zero.mp hfac).resolve_left (mul_pos (hscale_pos r) (hscale_pos (r + 1))).ne')
  -- At least one `s ∈ {r, r + 1}` has `A_s * Q - B_s * P ≠ 0`!
  have hstep_from : ∀ s : ℕ, s ≤ r + 1 → r ≤ s → ∀ As Bs : ℤ,
      (As : ℝ) = (scale s : ℝ) * (P_poly s).eval₂ (algebraMap ℚ ℝ) z →
      (Bs : ℝ) = (scale s : ℝ) * (Q_poly s).eval₂ (algebraMap ℚ ℝ) z →
      As * (Q : ℤ) - Bs * (P : ℤ) ≠ 0 →
      (1 : ℝ) < (2 * (16 * (c3_sq : ℝ) * (X : ℝ) ^ 2)) ^ d *
        (2 * e0 * (Q : ℝ)) ^ m *
        |(Q : ℝ) * ((Y : ℝ) / (X : ℝ)) ^ (1 / 3 : ℝ) - (P : ℝ)| ^ d := by
    intro s hs_le hs_ge As Bs hAs hBs hne
    have h1_le : (1 : ℝ) ≤ |(As : ℝ) * (Q : ℝ) - (Bs : ℝ) * (P : ℝ)| := by
      have : (1 : ℤ) ≤ |As * (Q : ℤ) - Bs * (P : ℤ)| := Int.one_le_abs hne
      exact_mod_cast this
    have hBs_pos : 0 < (Bs : ℝ) := by
      rw [hBs]; exact mul_pos (hscale_pos s) (Q_poly_pos_and_bounds s hz0.le hz1).1
    have hBs_le : (Bs : ℝ) ≤ M ^ (r + 1) := by
      have h1 : (Bs : ℝ) ≤ M ^ s := by
        rw [hBs]
        calc (scale s : ℝ) * (Q_poly s).eval₂ (algebraMap ℚ ℝ) z
            ≤ (Real.sqrt (c3_sq : ℝ) * (X : ℝ)) ^ s * (4 : ℝ) ^ s :=
              mul_le_mul (hscale_le s) (Q_poly_pos_and_bounds s hz0.le hz1).2.1
                (Q_poly_pos_and_bounds s hz0.le hz1).1.le (by positivity)
          _ = M ^ s := by dsimp [M]; rw [← mul_pow]; congr 1; ring
      have hM1 : 1 ≤ M := by
        dsimp [M]
        have h1' : 1 ≤ Real.sqrt (c3_sq : ℝ) := by
          rw [Real.le_sqrt (by norm_num) hc3pos.le]; norm_num; exact_mod_cast (show 1 ≤ c3_sq by rcases hc3 with ⟨_, rfl⟩ | rfl <;> decide)
        have h2' : 1 ≤ (X : ℝ) := by exact_mod_cast (show 1 ≤ X by omega)
        nlinarith
      exact h1.trans (pow_le_pow_right₀ hM1 hs_le)
    have herr_lt : (Q : ℝ) * |(As : ℝ) - (Bs : ℝ) * ((Y : ℝ) / (X : ℝ)) ^ (1 / 3 : ℝ)| < 1 / 2 := by
      rw [hAs, hBs, ← h1z,
        show (scale s : ℝ) * (P_poly s).eval₂ (algebraMap ℚ ℝ) z -
            (scale s : ℝ) * (Q_poly s).eval₂ (algebraMap ℚ ℝ) z * (1 - z) ^ (1 / 3 : ℝ) =
            (scale s : ℝ) * ((P_poly s).eval₂ (algebraMap ℚ ℝ) z -
              (1 - z) ^ (1 / 3 : ℝ) * (Q_poly s).eval₂ (algebraMap ℚ ℝ) z) by ring]
      have hrem := pade_remainder_bounds s hz0 hz1
      rw [abs_of_pos (mul_pos (hscale_pos s) hrem.1)]
      have hrate : (scale s : ℝ) * ((z / (3 * (1 - z))) * (z ^ 2 / (4 * (1 - z))) ^ s) ≤ e0 * E ^ s := by
        have hz_eq : z / (3 * (1 - z)) = e0 := by
          dsimp [z, e0]; rw [h1z]; field_simp [hXpos.ne', hYpos.ne']
        have hrat_eq : z ^ 2 / (4 * (1 - z)) = (k : ℝ) ^ 2 / (4 * (X : ℝ) * (Y : ℝ)) := by
          dsimp [z]; rw [h1z]; field_simp [hXpos.ne', hYpos.ne']
        rw [hz_eq, hrat_eq, ← mul_assoc, mul_comm (scale s : ℝ) e0, mul_assoc]
        apply mul_le_mul_of_nonneg_left _ (by dsimp [e0]; positivity)
        calc (scale s : ℝ) * ((k : ℝ) ^ 2 / (4 * (X : ℝ) * (Y : ℝ))) ^ s
            ≤ (Real.sqrt (c3_sq : ℝ) * (X : ℝ)) ^ s * ((k : ℝ) ^ 2 / (4 * (X : ℝ) * (Y : ℝ))) ^ s :=
              mul_le_mul_of_nonneg_right (hscale_le s) (by positivity)
          _ = E ^ s := by
              rw [← mul_pow]; congr 1; dsimp [E]; field_simp [hXpos.ne', hYpos.ne']
      have hEs : E ^ s ≤ E ^ r := pow_le_pow_of_le_one hE_pos.le hE_lt.le hs_ge
      have hstep : (Q : ℝ) * ((scale s : ℝ) * ((P_poly s).eval₂ (algebraMap ℚ ℝ) z -
          (1 - z) ^ (1 / 3 : ℝ) * (Q_poly s).eval₂ (algebraMap ℚ ℝ) z)) ≤
          (Q : ℝ) * (e0 * E ^ r) := by
        apply mul_le_mul_of_nonneg_left _ (by positivity)
        exact (mul_le_mul_of_nonneg_left hrem.2 (hscale_pos s).le).trans
          (hrate.trans (mul_le_mul_of_nonneg_left hEs (by dsimp [e0]; positivity)))
      linarith only [hstep, hr_lt]
    have htri : |(As : ℝ) * (Q : ℝ) - (Bs : ℝ) * (P : ℝ)| ≤
        (Bs : ℝ) * |(Q : ℝ) * ((Y : ℝ) / (X : ℝ)) ^ (1 / 3 : ℝ) - (P : ℝ)| +
        (Q : ℝ) * |(As : ℝ) - (Bs : ℝ) * ((Y : ℝ) / (X : ℝ)) ^ (1 / 3 : ℝ)| := by
      have hid : (As : ℝ) * (Q : ℝ) - (Bs : ℝ) * (P : ℝ) =
          (Bs : ℝ) * ((Q : ℝ) * ((Y : ℝ) / (X : ℝ)) ^ (1 / 3 : ℝ) - (P : ℝ)) +
          (Q : ℝ) * ((As : ℝ) - (Bs : ℝ) * ((Y : ℝ) / (X : ℝ)) ^ (1 / 3 : ℝ)) := by ring
      rw [hid]
      calc _ ≤ |(Bs : ℝ) * ((Q : ℝ) * ((Y : ℝ) / (X : ℝ)) ^ (1 / 3 : ℝ) - (P : ℝ))| +
               |(Q : ℝ) * ((As : ℝ) - (Bs : ℝ) * ((Y : ℝ) / (X : ℝ)) ^ (1 / 3 : ℝ))| := abs_add_le _ _
        _ = _ := by rw [abs_mul, abs_mul, abs_of_pos hBs_pos, abs_of_pos (by exact_mod_cast hQ : (0 : ℝ) < Q)]
    have hgap : (1 : ℝ) < 2 * M ^ (r + 1) * |(Q : ℝ) * ((Y : ℝ) / (X : ℝ)) ^ (1 / 3 : ℝ) - (P : ℝ)| := by
      have h1 : 1 / 2 < (Bs : ℝ) * |(Q : ℝ) * ((Y : ℝ) / (X : ℝ)) ^ (1 / 3 : ℝ) - (P : ℝ)| := by linarith
      have h2 : (Bs : ℝ) * |(Q : ℝ) * ((Y : ℝ) / (X : ℝ)) ^ (1 / 3 : ℝ) - (P : ℝ)| ≤
          M ^ (r + 1) * |(Q : ℝ) * ((Y : ℝ) / (X : ℝ)) ^ (1 / 3 : ℝ) - (P : ℝ)| :=
        mul_le_mul_of_nonneg_right hBs_le (abs_nonneg _)
      linarith
    -- Raise `1 < 2 * M^2 * M^(r-1) * |Q*θ - P|` to the `d`-th power and eliminate `M^((r-1)*d)` via `M^d * E^m ≤ 1`!
    have hpow_d : (1 : ℝ) < (2 * M ^ 2) ^ d * (M ^ d) ^ (r - 1) *
        |(Q : ℝ) * ((Y : ℝ) / (X : ℝ)) ^ (1 / 3 : ℝ) - (P : ℝ)| ^ d := by
      have h1 : (1 : ℝ) < (2 * M ^ (r + 1) * |(Q : ℝ) * ((Y : ℝ) / (X : ℝ)) ^ (1 / 3 : ℝ) - (P : ℝ)|) ^ d :=
        one_lt_pow₀ hgap (by omega)
      have heq_p : (2 * M ^ (r + 1) * |(Q : ℝ) * ((Y : ℝ) / (X : ℝ)) ^ (1 / 3 : ℝ) - (P : ℝ)|) ^ d =
          (2 * M ^ 2) ^ d * (M ^ d) ^ (r - 1) *
            |(Q : ℝ) * ((Y : ℝ) / (X : ℝ)) ^ (1 / 3 : ℝ) - (P : ℝ)| ^ d := by
        rw [show r + 1 = 2 + (r - 1) by omega, pow_add M 2 (r - 1), ← mul_assoc, mul_pow, mul_pow,
          ← pow_mul, mul_comm (r - 1) d, pow_mul]
      rwa [heq_p] at h1
    have hMd_le : (M ^ d) ^ (r - 1) ≤ (2 * e0 * (Q : ℝ)) ^ m := by
      have h1 : (M ^ d * E ^ m) ^ (r - 1) ≤ 1 := pow_le_one₀ (by positivity) hME_real
      rw [mul_pow] at h1
      have h2 : (1 : ℝ) ≤ (2 * e0 * (Q : ℝ)) ^ m * (E ^ (r - 1)) ^ m := by
        rw [← mul_pow]; exact one_le_pow₀ hr_prev
      rw [← pow_mul, mul_comm (r - 1) m, pow_mul] at h2
      have hEm_pos : 0 < (E ^ m) ^ (r - 1) := by positivity
      have h3 : (M ^ d) ^ (r - 1) * (E ^ m) ^ (r - 1) ≤ (2 * e0 * (Q : ℝ)) ^ m * (E ^ m) ^ (r - 1) :=
        h1.trans h2
      exact le_of_mul_le_mul_right h3 hEm_pos
    rw [hM_sq] at hpow_d
    refine lt_of_lt_of_le hpow_d ?_
    have hnn : 0 ≤ (2 * (16 * (c3_sq : ℝ) * (X : ℝ) ^ 2)) ^ d *
        |(Q : ℝ) * ((Y : ℝ) / (X : ℝ)) ^ (1 / 3 : ℝ) - (P : ℝ)| ^ d := by positivity
    have hmul := mul_le_mul_of_nonneg_right hMd_le hnn
    linarith only [hmul]
  by_cases h1 : Ar * (Q : ℤ) - Br * (P : ℤ) ≠ 0
  · exact hstep_from r (Nat.le_succ r) (le_refl r) Ar Br hAr hBr h1
  · push Not at h1
    have h2 : Ar1 * (Q : ℤ) - Br1 * (P : ℤ) ≠ 0 := by
      intro h2'
      have hQ0 : (Q : ℤ) ≠ 0 := by omega
      have hcomb : (Ar * Br1 - Ar1 * Br) * (Q : ℤ) =
          Br1 * (Ar * (Q : ℤ) - Br * (P : ℤ)) - Br * (Ar1 * (Q : ℤ) - Br1 * (P : ℤ)) := by ring
      rw [h1, h2', mul_zero, mul_zero, sub_self] at hcomb
      exact hdet_ne ((mul_eq_zero.mp hcomb).resolve_right hQ0)
    exact hstep_from (r + 1) (le_refl _) (Nat.le_succ r) Ar1 Br1 hAr1 hBr1 h2

/-! ## Section 4: Generic Thue Upper-Bound Corollaries (Modes `Y/X` and `X/Y`) -/

/-- Mode `Y/X`: `A * p^3 - B * q^3 = C` where `B / A = (u/v)^3 * (Y/X)` and `r_lo^3 < (B/A)^2`. -/
private theorem thue_q_bound_YX {A B C X Y k c3_sq u v m d Qmax : ℕ} {r_lo : ℚ}
    (hA : 0 < A) (hB : 0 < B) (hC : 0 < C) (hY : 0 < Y) (hk : 0 < k) (hX : X = Y + k)
    (hu : 0 < u) (hv : 0 < v) (hd : 1 ≤ d) (hmd : m < 2 * d)
    (hQmax : 1 ≤ Qmax)
    (hratio : (B : ℚ) / (A : ℚ) = ((u : ℚ) / (v : ℚ)) ^ 3 * ((Y : ℚ) / (X : ℚ)))
    (hc3 : (3 ∣ k ∧ c3_sq = 3) ∨ c3_sq = 27)
    (hE_lt1 : ((c3_sq : ℚ) * (k : ℚ) ^ 4) < 16 * (Y : ℚ) ^ 2)
    (hME : ((16 * c3_sq * X ^ 2 : ℚ) ^ d) * (((c3_sq * k ^ 4 : ℚ) / (16 * Y ^ 2 : ℚ)) ^ m) ≤ 1)
    (hr_pos : 0 < r_lo) (hr_lo : r_lo ^ 3 < ((B : ℚ) / (A : ℚ)) ^ 2)
    (hQmin : (1 : ℚ) ≤ 2 * ((k : ℚ) / (3 * (Y : ℚ))) * ((u * Qmax : ℕ) : ℚ))
    (hq_big : (2 * (16 * (c3_sq : ℚ) * (X : ℚ) ^ 2) *
        (((v * C * u ^ 2 : ℕ) : ℚ) / (3 * (A : ℚ) * r_lo))) ^ d *
        (2 * ((k : ℚ) / (3 * (Y : ℚ)))) ^ m ≤ ((u * Qmax : ℕ) : ℚ) ^ (2 * d - m))
    {p q : ℕ} (hq : 1 ≤ q) (heq : A * p ^ 3 = B * q ^ 3 + C) :
    q ≤ Qmax := by
  by_contra! hgt
  have hQ_ge : u * Qmax < u * q := Nat.mul_lt_mul_of_pos_left hgt hu
  let Q : ℕ := u * q
  let P : ℕ := v * p
  have hQ1 : 1 ≤ Q := Nat.mul_pos hu hq
  have hApos : (0 : ℝ) < (A : ℝ) := by exact_mod_cast hA
  have hBpos : (0 : ℝ) < (B : ℝ) := by exact_mod_cast hB
  have hCpos : (0 : ℝ) < (C : ℝ) := by exact_mod_cast hC
  have hXpos : (0 : ℝ) < (X : ℝ) := by exact_mod_cast (show 0 < X by omega)
  have hYpos : (0 : ℝ) < (Y : ℝ) := by exact_mod_cast hY
  have hupos : (0 : ℝ) < (u : ℝ) := by exact_mod_cast hu
  have hvpos : (0 : ℝ) < (v : ℝ) := by exact_mod_cast hv
  let θ : ℝ := ((Y : ℝ) / (X : ℝ)) ^ (1 / 3 : ℝ)
  let α : ℝ := ((B : ℝ) / (A : ℝ)) ^ (1 / 3 : ℝ)
  have hα_pos : 0 < α := Real.rpow_pos_of_pos (div_pos hBpos hApos) _
  have hα_eq : α = ((u : ℝ) / (v : ℝ)) * θ := by
    have hrR : (B : ℝ) / (A : ℝ) = ((u : ℝ) / (v : ℝ)) ^ 3 * ((Y : ℝ) / (X : ℝ)) := by
      have := congrArg (algebraMap ℚ ℝ) hratio; simpa using this
    dsimp [α, θ]
    rw [hrR, Real.mul_rpow (by positivity) (by positivity), ← Real.rpow_natCast ((u : ℝ) / (v : ℝ)) 3,
      ← Real.rpow_mul (by positivity)]
    norm_num
  have hα3 : α ^ 3 = (B : ℝ) / (A : ℝ) := by
    dsimp [α]; rw [← Real.rpow_natCast, ← Real.rpow_mul (by positivity)]; norm_num
  have hα2_gt : (r_lo : ℝ) < α ^ 2 := by
    have h1 : (r_lo : ℝ) ^ 3 < (α ^ 2) ^ 3 := by
      rw [← pow_mul, mul_comm 2 3, pow_mul, hα3]
      have := (Rat.cast_lt (K := ℝ)).mpr hr_lo; simpa using this
    by_contra! hle
    have := pow_le_pow_left₀ (by positivity) hle 3
    linarith
  have hp_gt : α * (q : ℝ) < (p : ℝ) := by
    have h3 : (α * (q : ℝ)) ^ 3 < (p : ℝ) ^ 3 := by
      rw [mul_pow, hα3]
      have heqR : (A : ℝ) * (p : ℝ) ^ 3 = (B : ℝ) * (q : ℝ) ^ 3 + (C : ℝ) := by exact_mod_cast heq
      rw [div_mul_eq_mul_div, div_lt_iff₀ hApos]
      linarith
    by_contra! hle
    have := pow_le_pow_left₀ (by positivity) hle 3
    linarith
  have hgap_upper : |(Q : ℝ) * θ - (P : ℝ)| <
      (((v * C * u ^ 2 : ℕ) : ℝ) / (3 * (A : ℝ) * (r_lo : ℝ))) / (Q : ℝ) ^ 2 := by
    have hdiff : (p : ℝ) - α * (q : ℝ) =
        (C : ℝ) / ((A : ℝ) * ((p : ℝ) ^ 2 + (p : ℝ) * (α * (q : ℝ)) + (α * (q : ℝ)) ^ 2)) := by
      have heqR : (A : ℝ) * (p : ℝ) ^ 3 = (B : ℝ) * (q : ℝ) ^ 3 + (C : ℝ) := by exact_mod_cast heq
      have hcube : (p : ℝ) ^ 3 - (α * (q : ℝ)) ^ 3 = (C : ℝ) / (A : ℝ) := by
        rw [mul_pow, hα3]; field_simp [hApos.ne']; linarith
      have hden_pos : 0 < (p : ℝ) ^ 2 + (p : ℝ) * (α * (q : ℝ)) + (α * (q : ℝ)) ^ 2 := by positivity
      rw [eq_div_iff (mul_pos hApos hden_pos).ne']
      have hfac : ((p : ℝ) - α * (q : ℝ)) * ((p : ℝ) ^ 2 + (p : ℝ) * (α * (q : ℝ)) + (α * (q : ℝ)) ^ 2) =
          (p : ℝ) ^ 3 - (α * (q : ℝ)) ^ 3 := by ring
      have : (A : ℝ) * ((p : ℝ) ^ 3 - (α * (q : ℝ)) ^ 3) = (C : ℝ) := by
        rw [hcube]; field_simp [hApos.ne']
      linarith only [hfac, this]
    have hQp_eq : (P : ℝ) - (Q : ℝ) * θ = (v : ℝ) * ((p : ℝ) - α * (q : ℝ)) := by
      dsimp [P, Q]; rw [hα_eq]; push_cast; field_simp [hvpos.ne']
    rw [abs_sub_comm, abs_of_pos (by rw [hQp_eq]; exact mul_pos hvpos (by linarith)), hQp_eq, hdiff]
    have hq_pos : (0 : ℝ) < (q : ℝ) := by exact_mod_cast hq
    have hαq_pos : 0 < α * (q : ℝ) := mul_pos hα_pos hq_pos
    have hden_gt : 3 * (r_lo : ℝ) * (q : ℝ) ^ 2 <
        (p : ℝ) ^ 2 + (p : ℝ) * (α * (q : ℝ)) + (α * (q : ℝ)) ^ 2 := by
      have h1 : (α * (q : ℝ)) ^ 2 < (p : ℝ) ^ 2 := by nlinarith only [hp_gt, hαq_pos]
      have h2 : (α * (q : ℝ)) ^ 2 < (p : ℝ) * (α * (q : ℝ)) := by nlinarith only [hp_gt, hαq_pos]
      have h3 : (r_lo : ℝ) * (q : ℝ) ^ 2 < (α * (q : ℝ)) ^ 2 := by
        rw [mul_pow]; exact mul_lt_mul_of_pos_right hα2_gt (by positivity)
      linarith
    have h1 : (v : ℝ) * ((C : ℝ) / ((A : ℝ) * ((p : ℝ) ^ 2 + (p : ℝ) * (α * (q : ℝ)) + (α * (q : ℝ)) ^ 2))) <
        (v : ℝ) * ((C : ℝ) / ((A : ℝ) * (3 * (r_lo : ℝ) * (q : ℝ) ^ 2))) := by
      apply mul_lt_mul_of_pos_left _ hvpos
      apply div_lt_div_of_pos_left hCpos (by positivity)
      exact mul_lt_mul_of_pos_left hden_gt hApos
    refine h1.trans_eq ?_
    dsimp [Q]; push_cast
    have hr0 : (r_lo : ℝ) ≠ 0 := by exact_mod_cast hr_pos.ne'
    field_simp [hApos.ne', hupos.ne', hq_pos.ne', hr0]
  have hQbig : (1 : ℝ) ≤ 2 * ((k : ℝ) / (3 * (Y : ℝ))) * (Q : ℝ) := by
    have hminR : (1 : ℝ) ≤ 2 * ((k : ℝ) / (3 * (Y : ℝ))) * ((u * Qmax : ℕ) : ℝ) := by
      have := (Rat.cast_le (K := ℝ)).mpr hQmin; simpa using this
    have hle : ((u * Qmax : ℕ) : ℝ) ≤ (Q : ℝ) := by exact_mod_cast hQ_ge.le
    exact hminR.trans (mul_le_mul_of_nonneg_left hle (by positivity))
  have hE_lt1_R : (c3_sq : ℝ) * (k : ℝ) ^ 4 < 16 * (Y : ℝ) ^ 2 := by
    have := (Rat.cast_lt (K := ℝ)).mpr hE_lt1; simpa using this
  have hlow := baker_pade_lower (P := P) hY hk hX hc3 hd hE_lt1_R hME hQ1 hQbig
  have hup_d : |(Q : ℝ) * θ - (P : ℝ)| ^ d <
      ((((v * C * u ^ 2 : ℕ) : ℝ) / (3 * (A : ℝ) * (r_lo : ℝ))) / (Q : ℝ) ^ 2) ^ d :=
    pow_lt_pow_left₀ hgap_upper (abs_nonneg _) (by omega)
  have hcomb : (1 : ℝ) < (2 * (16 * (c3_sq : ℝ) * (X : ℝ) ^ 2) *
        (((v * C * u ^ 2 : ℕ) : ℝ) / (3 * (A : ℝ) * (r_lo : ℝ)))) ^ d *
        (2 * ((k : ℝ) / (3 * (Y : ℝ)))) ^ m * (Q : ℝ) ^ m / (Q : ℝ) ^ (2 * d) := by
    have hc3pos : (0 : ℝ) < (c3_sq : ℝ) := by rcases hc3 with ⟨_, rfl⟩ | rfl <;> norm_num
    have h1 := lt_trans hlow (mul_lt_mul_of_pos_left hup_d (by positivity))
    rw [div_pow, ← pow_mul] at h1
    refine h1.trans_eq ?_
    rw [mul_pow (2 * ((k : ℝ) / (3 * (Y : ℝ)))), mul_pow (2 * (16 * (c3_sq : ℝ) * (X : ℝ) ^ 2))]
    ring
  have hQpos : (0 : ℝ) < (Q : ℝ) := by exact_mod_cast hQ1
  rw [lt_div_iff₀ (pow_pos hQpos (2 * d)), one_mul] at hcomb
  have hpow_split : (Q : ℝ) ^ (2 * d) = (Q : ℝ) ^ (2 * d - m) * (Q : ℝ) ^ m := by
    rw [← pow_add, Nat.sub_add_cancel (by omega)]
  rw [hpow_split] at hcomb
  have hQ_lt : (Q : ℝ) ^ (2 * d - m) <
      (2 * (16 * (c3_sq : ℝ) * (X : ℝ) ^ 2) *
        (((v * C * u ^ 2 : ℕ) : ℝ) / (3 * (A : ℝ) * (r_lo : ℝ)))) ^ d *
        (2 * ((k : ℝ) / (3 * (Y : ℝ)))) ^ m :=
    lt_of_mul_lt_mul_right hcomb (pow_nonneg hQpos.le m)
  have hQ_gt_max : ((u * Qmax : ℕ) : ℝ) ^ (2 * d - m) < (Q : ℝ) ^ (2 * d - m) :=
    pow_lt_pow_left₀ (by exact_mod_cast hQ_ge) (by positivity) (by omega)
  have hq_big_R : (2 * (16 * (c3_sq : ℝ) * (X : ℝ) ^ 2) *
        (((v * C * u ^ 2 : ℕ) : ℝ) / (3 * (A : ℝ) * (r_lo : ℝ)))) ^ d *
        (2 * ((k : ℝ) / (3 * (Y : ℝ)))) ^ m ≤ ((u * Qmax : ℕ) : ℝ) ^ (2 * d - m) := by
    have := (Rat.cast_le (K := ℝ)).mpr hq_big; simpa using this
  linarith

/-- Mode `X/Y`: `A * p^3 - B * q^3 = C` where `A < B`, `B / A = (u/v)^3 * (X/Y)` and `r_lo^3 < (A/B)^2`. -/
private theorem thue_q_bound_XY {A B C X Y k c3_sq u v m d Qmax : ℕ} {r_lo : ℚ}
    (hA : 0 < A) (hAB : A < B) (hC : 0 < C) (hY : 0 < Y) (hk : 0 < k) (hX : X = Y + k)
    (hu : 0 < u) (hv : 0 < v) (hd : 1 ≤ d) (hmd : m < 2 * d)
    (_hQmax : 1 ≤ Qmax)
    (hratio : (B : ℚ) / (A : ℚ) = ((u : ℚ) / (v : ℚ)) ^ 3 * ((X : ℚ) / (Y : ℚ)))
    (hc3 : (3 ∣ k ∧ c3_sq = 3) ∨ c3_sq = 27)
    (hE_lt1 : ((c3_sq : ℚ) * (k : ℚ) ^ 4) < 16 * (Y : ℚ) ^ 2)
    (hME : ((16 * c3_sq * X ^ 2 : ℚ) ^ d) * (((c3_sq * k ^ 4 : ℚ) / (16 * Y ^ 2 : ℚ)) ^ m) ≤ 1)
    (hr_pos : 0 < r_lo) (hr_lo : r_lo ^ 3 < ((A : ℚ) / (B : ℚ)) ^ 2)
    (hQmin : (1 : ℚ) ≤ 2 * ((k : ℚ) / (3 * (Y : ℚ))) * ((v * Qmax : ℕ) : ℚ))
    (hq_big : (2 * (16 * (c3_sq : ℚ) * (X : ℚ) ^ 2) *
        (((u * C * v ^ 2 : ℕ) : ℚ) / ((B : ℚ) * r_lo))) ^ d *
        (2 * ((k : ℚ) / (3 * (Y : ℚ)))) ^ m ≤ ((v * Qmax : ℕ) : ℚ) ^ (2 * d - m))
    {p q : ℕ} (hq : 1 ≤ q) (heq : A * p ^ 3 = B * q ^ 3 + C) :
    q ≤ Qmax := by
  by_contra! hgt
  have hp_gt_q : q < p := by
    by_contra! hle
    have h1 : A * p ^ 3 ≤ A * q ^ 3 := Nat.mul_le_mul_left A (Nat.pow_le_pow_left hle 3)
    have h2 : A * q ^ 3 < B * q ^ 3 := Nat.mul_lt_mul_of_pos_right hAB (pow_pos (by omega) 3)
    omega
  have hQ_ge : v * Qmax < v * p := Nat.mul_lt_mul_of_pos_left (lt_trans hgt hp_gt_q) hv
  let Q : ℕ := v * p
  let P : ℕ := u * q
  have hQ1 : 1 ≤ Q := Nat.mul_pos hv (by omega)
  have hApos : (0 : ℝ) < (A : ℝ) := by exact_mod_cast hA
  have hBpos : (0 : ℝ) < (B : ℝ) := by exact_mod_cast (show 0 < B by omega)
  have hCpos : (0 : ℝ) < (C : ℝ) := by exact_mod_cast hC
  have hXpos : (0 : ℝ) < (X : ℝ) := by exact_mod_cast (show 0 < X by omega)
  have hYpos : (0 : ℝ) < (Y : ℝ) := by exact_mod_cast hY
  have hupos : (0 : ℝ) < (u : ℝ) := by exact_mod_cast hu
  have hvpos : (0 : ℝ) < (v : ℝ) := by exact_mod_cast hv
  let θ : ℝ := ((Y : ℝ) / (X : ℝ)) ^ (1 / 3 : ℝ)
  let β : ℝ := ((A : ℝ) / (B : ℝ)) ^ (1 / 3 : ℝ)
  have hβ_pos : 0 < β := Real.rpow_pos_of_pos (div_pos hApos hBpos) _
  have hβ_eq : β = ((v : ℝ) / (u : ℝ)) * θ := by
    have hrR : (A : ℝ) / (B : ℝ) = ((v : ℝ) / (u : ℝ)) ^ 3 * ((Y : ℝ) / (X : ℝ)) := by
      have h1 : (B : ℝ) / (A : ℝ) = ((u : ℝ) / (v : ℝ)) ^ 3 * ((X : ℝ) / (Y : ℝ)) := by
        have := congrArg (algebraMap ℚ ℝ) hratio; simpa using this
      field_simp [hApos.ne', hBpos.ne', hupos.ne', hvpos.ne', hXpos.ne', hYpos.ne'] at h1 ⊢
      linarith only [h1]
    dsimp [β, θ]
    rw [hrR, Real.mul_rpow (by positivity) (by positivity), ← Real.rpow_natCast ((v : ℝ) / (u : ℝ)) 3,
      ← Real.rpow_mul (by positivity)]
    norm_num
  have hβ3 : β ^ 3 = (A : ℝ) / (B : ℝ) := by
    dsimp [β]; rw [← Real.rpow_natCast, ← Real.rpow_mul (by positivity)]; norm_num
  have hβ2_gt : (r_lo : ℝ) < β ^ 2 := by
    have h1 : (r_lo : ℝ) ^ 3 < (β ^ 2) ^ 3 := by
      rw [← pow_mul, mul_comm 2 3, pow_mul, hβ3]
      have := (Rat.cast_lt (K := ℝ)).mpr hr_lo; simpa using this
    by_contra! hle
    have := pow_le_pow_left₀ (by positivity) hle 3
    linarith
  have hβp_gt : (q : ℝ) < β * (p : ℝ) := by
    have h3 : (q : ℝ) ^ 3 < (β * (p : ℝ)) ^ 3 := by
      rw [mul_pow, hβ3]
      have heqR : (A : ℝ) * (p : ℝ) ^ 3 = (B : ℝ) * (q : ℝ) ^ 3 + (C : ℝ) := by exact_mod_cast heq
      rw [div_mul_eq_mul_div, lt_div_iff₀ hBpos]; linarith
    by_contra! hle
    have := pow_le_pow_left₀ (by positivity) hle 3
    linarith
  have hgap_upper : |(Q : ℝ) * θ - (P : ℝ)| <
      (((u * C * v ^ 2 : ℕ) : ℝ) / ((B : ℝ) * (r_lo : ℝ))) / (Q : ℝ) ^ 2 := by
    have hdiff : β * (p : ℝ) - (q : ℝ) =
        (C : ℝ) / ((B : ℝ) * ((β * (p : ℝ)) ^ 2 + (β * (p : ℝ)) * (q : ℝ) + (q : ℝ) ^ 2)) := by
      have heqR : (A : ℝ) * (p : ℝ) ^ 3 = (B : ℝ) * (q : ℝ) ^ 3 + (C : ℝ) := by exact_mod_cast heq
      have hcube : (β * (p : ℝ)) ^ 3 - (q : ℝ) ^ 3 = (C : ℝ) / (B : ℝ) := by
        rw [mul_pow, hβ3]; field_simp [hBpos.ne']; linarith
      have hden_pos : 0 < (β * (p : ℝ)) ^ 2 + (β * (p : ℝ)) * (q : ℝ) + (q : ℝ) ^ 2 := by positivity
      rw [eq_div_iff (mul_pos hBpos hden_pos).ne']
      have hfac : (β * (p : ℝ) - (q : ℝ)) * ((β * (p : ℝ)) ^ 2 + (β * (p : ℝ)) * (q : ℝ) + (q : ℝ) ^ 2) =
          (β * (p : ℝ)) ^ 3 - (q : ℝ) ^ 3 := by ring
      have : (B : ℝ) * ((β * (p : ℝ)) ^ 3 - (q : ℝ) ^ 3) = (C : ℝ) := by
        rw [hcube]; field_simp [hBpos.ne']
      linarith only [hfac, this]
    have hQp_eq : (Q : ℝ) * θ - (P : ℝ) = (u : ℝ) * (β * (p : ℝ) - (q : ℝ)) := by
      dsimp [P, Q]; rw [hβ_eq]; push_cast; field_simp [hupos.ne']
    rw [abs_of_pos (by rw [hQp_eq]; exact mul_pos hupos (by linarith)), hQp_eq, hdiff]
    have hp_pos : (0 : ℝ) < (p : ℝ) := by exact_mod_cast (show 0 < p by omega)
    have hden_gt : (r_lo : ℝ) * (p : ℝ) ^ 2 <
        (β * (p : ℝ)) ^ 2 + (β * (p : ℝ)) * (q : ℝ) + (q : ℝ) ^ 2 := by
      have h1 : (r_lo : ℝ) * (p : ℝ) ^ 2 < (β * (p : ℝ)) ^ 2 := by
        rw [mul_pow]; exact mul_lt_mul_of_pos_right hβ2_gt (by positivity)
      have h2 : 0 ≤ (β * (p : ℝ)) * (q : ℝ) + (q : ℝ) ^ 2 := by positivity
      linarith
    have h1 : (u : ℝ) * ((C : ℝ) / ((B : ℝ) * ((β * (p : ℝ)) ^ 2 + (β * (p : ℝ)) * (q : ℝ) + (q : ℝ) ^ 2))) <
        (u : ℝ) * ((C : ℝ) / ((B : ℝ) * ((r_lo : ℝ) * (p : ℝ) ^ 2))) := by
      apply mul_lt_mul_of_pos_left _ hupos
      apply div_lt_div_of_pos_left hCpos (by positivity)
      exact mul_lt_mul_of_pos_left hden_gt hBpos
    refine h1.trans_eq ?_
    dsimp [Q]; push_cast
    have hr0 : (r_lo : ℝ) ≠ 0 := by exact_mod_cast hr_pos.ne'
    field_simp [hBpos.ne', hvpos.ne', hp_pos.ne', hr0]
  have hQbig : (1 : ℝ) ≤ 2 * ((k : ℝ) / (3 * (Y : ℝ))) * (Q : ℝ) := by
    have hminR : (1 : ℝ) ≤ 2 * ((k : ℝ) / (3 * (Y : ℝ))) * ((v * Qmax : ℕ) : ℝ) := by
      have := (Rat.cast_le (K := ℝ)).mpr hQmin; simpa using this
    have hle : ((v * Qmax : ℕ) : ℝ) ≤ (Q : ℝ) := by exact_mod_cast hQ_ge.le
    exact hminR.trans (mul_le_mul_of_nonneg_left hle (by positivity))
  have hE_lt1_R : (c3_sq : ℝ) * (k : ℝ) ^ 4 < 16 * (Y : ℝ) ^ 2 := by
    have := (Rat.cast_lt (K := ℝ)).mpr hE_lt1; simpa using this
  have hlow := baker_pade_lower (P := P) hY hk hX hc3 hd hE_lt1_R hME hQ1 hQbig
  have hup_d : |(Q : ℝ) * θ - (P : ℝ)| ^ d <
      ((((u * C * v ^ 2 : ℕ) : ℝ) / ((B : ℝ) * (r_lo : ℝ))) / (Q : ℝ) ^ 2) ^ d :=
    pow_lt_pow_left₀ hgap_upper (abs_nonneg _) (by omega)
  have hcomb : (1 : ℝ) < (2 * (16 * (c3_sq : ℝ) * (X : ℝ) ^ 2) *
        (((u * C * v ^ 2 : ℕ) : ℝ) / ((B : ℝ) * (r_lo : ℝ)))) ^ d *
        (2 * ((k : ℝ) / (3 * (Y : ℝ)))) ^ m * (Q : ℝ) ^ m / (Q : ℝ) ^ (2 * d) := by
    have hc3pos : (0 : ℝ) < (c3_sq : ℝ) := by rcases hc3 with ⟨_, rfl⟩ | rfl <;> norm_num
    have h1 := lt_trans hlow (mul_lt_mul_of_pos_left hup_d (by positivity))
    rw [div_pow, ← pow_mul] at h1
    refine h1.trans_eq ?_
    rw [mul_pow (2 * ((k : ℝ) / (3 * (Y : ℝ)))), mul_pow (2 * (16 * (c3_sq : ℝ) * (X : ℝ) ^ 2))]
    ring
  have hQpos : (0 : ℝ) < (Q : ℝ) := by exact_mod_cast hQ1
  rw [lt_div_iff₀ (pow_pos hQpos (2 * d)), one_mul] at hcomb
  have hpow_split : (Q : ℝ) ^ (2 * d) = (Q : ℝ) ^ (2 * d - m) * (Q : ℝ) ^ m := by
    rw [← pow_add, Nat.sub_add_cancel (by omega)]
  rw [hpow_split] at hcomb
  have hQ_lt : (Q : ℝ) ^ (2 * d - m) <
      (2 * (16 * (c3_sq : ℝ) * (X : ℝ) ^ 2) *
        (((u * C * v ^ 2 : ℕ) : ℝ) / ((B : ℝ) * (r_lo : ℝ)))) ^ d *
        (2 * ((k : ℝ) / (3 * (Y : ℝ)))) ^ m :=
    lt_of_mul_lt_mul_right hcomb (pow_nonneg hQpos.le m)
  have hQ_gt_max : ((v * Qmax : ℕ) : ℝ) ^ (2 * d - m) < (Q : ℝ) ^ (2 * d - m) :=
    pow_lt_pow_left₀ (by exact_mod_cast hQ_ge) (by positivity) (by omega)
  have hq_big_R : (2 * (16 * (c3_sq : ℝ) * (X : ℝ) ^ 2) *
        (((u * C * v ^ 2 : ℕ) : ℝ) / ((B : ℝ) * (r_lo : ℝ)))) ^ d *
        (2 * ((k : ℝ) / (3 * (Y : ℝ)))) ^ m ≤ ((v * Qmax : ℕ) : ℝ) ^ (2 * d - m) := by
    have := (Rat.cast_le (K := ℝ)).mpr hq_big; simpa using this
  linarith

/-! ## Section 5: 6-Line Unimodular Farey / Convergent Elimination -/

/-- Pure computable check on a convergent chain `[(p_0, q_0), ..., (p_N, q_N)]` for `A*p^3 - B*q^3 = C`:
- `q_0 = 1`, last `q_N > Qmax`,
- alternating strict signs around `(B/A)^(1/3)`: even index `A*p^3 < B*q^3`, odd index `A*p^3 > B*q^3`,
- unimodular Farey adjacency: `p_{i+1}*q_i - p_i*q_{i+1} = 1` (even `i`) or `p_i*q_{i+1} - p_{i+1}*q_i = 1` (odd `i`),
- nondecreasing denominators `q_i ≤ q_{i+1}`,
- no convergent `(p_i, q_i)` with `q_i ≠ skipQ` satisfies `A*p_i^3 = B*q_i^3 + C`. -/
def checkStep (A B C skipQ : ℕ) : Bool → List (ℕ × ℕ) → ℕ → Bool
  | _, [], _ => false
  | isEven, [(p, q)], qMax =>
    (q > qMax) &&
    (if isEven then A * p ^ 3 < B * q ^ 3 else B * q ^ 3 < A * p ^ 3) &&
    (q == skipQ || A * p ^ 3 != B * q ^ 3 + C)
  | isEven, (p1, q1) :: (p2, q2) :: rest, qMax =>
    (1 ≤ q1) && (q1 ≤ q2) &&
    (if isEven then A * p1 ^ 3 < B * q1 ^ 3 else B * q1 ^ 3 < A * p1 ^ 3) &&
    (if isEven then p2 * q1 == p1 * q2 + 1 else p1 * q2 == p2 * q1 + 1) &&
    (q1 == skipQ || A * p1 ^ 3 != B * q1 ^ 3 + C) &&
    checkStep A B C skipQ (!isEven) ((p2, q2) :: rest) qMax

def checkChain (A B C skipQ : ℕ) (chain : List (ℕ × ℕ)) (qMax : ℕ) : Bool :=
  match chain with
  | [] => false
  | (_, q0) :: _ => (q0 == 1) && checkStep A B C skipQ true chain qMax

/-- **Core 6-Line Farey/Legendre Bracketing Lemma**:
If `(p_lo, q_lo)` and `(p_hi, q_hi)` bracket `α` on opposite sides with `p_hi * q_lo - p_lo * q_hi = 1`,
`min q_lo q_hi ≤ q < max q_lo q_hi`, and `|p/q - α| < 1 / (2 * q^2)`,
then `p * q_lo = p_lo * q` or `p * q_hi = p_hi * q`! -/
private lemma farey_bracket_eq {p q plo qlo phi qhi : ℕ} {α : ℝ}
    (hq : 1 ≤ q) (hqlo : 1 ≤ qlo) (hqhi : 1 ≤ qhi)
    (hlo : (plo : ℝ) / (qlo : ℝ) < α) (hhi : α < (phi : ℝ) / (qhi : ℝ))
    (huni : phi * qlo = plo * qhi + 1)
    (hmin : min qlo qhi ≤ q) (hmax : q < max qlo qhi)
    (happrox : |(p : ℝ) / (q : ℝ) - α| < 1 / (2 * (q : ℝ) ^ 2)) :
    p * qlo = plo * q ∨ p * qhi = phi * q := by
  by_contra! hne
  obtain ⟨hne_lo, hne_hi⟩ := hne
  have hqR : (0 : ℝ) < (q : ℝ) := by exact_mod_cast hq
  have hqloR : (0 : ℝ) < (qlo : ℝ) := by exact_mod_cast hqlo
  have hqhiR : (0 : ℝ) < (qhi : ℝ) := by exact_mod_cast hqhi
  -- Impossible for `p/q` to lie strictly between `plo/qlo` and `phi/qhi`!
  have hnot_between : ¬(plo * q < p * qlo ∧ p * qhi < phi * q) := by
    rintro ⟨h1, h2⟩
    have ha : 1 ≤ p * qlo - plo * q := by omega
    have hb : 1 ≤ phi * q - p * qhi := by omega
    have hid : qlo * (phi * q - p * qhi) + qhi * (p * qlo - plo * q) = q * (phi * qlo - plo * qhi) := by
      zify [h1.le, h2.le, show plo * qhi ≤ phi * qlo by omega]; ring
    rw [show phi * qlo - plo * qhi = 1 by omega, mul_one] at hid
    have hge1 : qlo ≤ qlo * (phi * q - p * qhi) := Nat.le_mul_of_pos_right qlo (by omega)
    have hge2 : qhi ≤ qhi * (p * qlo - plo * q) := Nat.le_mul_of_pos_right qhi (by omega)
    have : qlo + qhi ≤ q := by omega
    have : max qlo qhi < qlo + qhi := by
      rcases le_total qlo qhi with h | h
      · rw [max_eq_right h]; omega
      · rw [max_eq_left h]; omega
    omega
  -- Helper for `|p/q - a/b| ≥ 1/(q*b)` when `p*b ≠ a*q`
  have hsep : ∀ {a b : ℕ}, 1 ≤ b → p * b ≠ a * q →
      1 / ((q : ℝ) * (b : ℝ)) ≤ |(p : ℝ) / (q : ℝ) - (a : ℝ) / (b : ℝ)| := by
    intro a b hb hne'
    have hbR : (0 : ℝ) < (b : ℝ) := by exact_mod_cast hb
    have hdiff : |(p : ℝ) / (q : ℝ) - (a : ℝ) / (b : ℝ)| =
        |(p : ℤ) * (b : ℤ) - (a : ℤ) * (q : ℤ)| / ((q : ℝ) * (b : ℝ)) := by
      rw [div_sub_div _ _ hqR.ne' hbR.ne', abs_div, abs_of_pos (mul_pos hqR hbR)]
      push_cast; rw [mul_comm (q : ℝ) (a : ℝ)]
    rw [hdiff]
    apply div_le_div_of_nonneg_right _ (mul_pos hqR hbR).le
    have : (1 : ℤ) ≤ |(p : ℤ) * (b : ℤ) - (a : ℤ) * (q : ℤ)| :=
      Int.one_le_abs (by intro h0; apply hne'; exact_mod_cast sub_eq_zero.mp h0)
    exact_mod_cast this
  have huni_real : (phi : ℝ) / (qhi : ℝ) - (plo : ℝ) / (qlo : ℝ) = 1 / ((qlo : ℝ) * (qhi : ℝ)) := by
    rw [div_sub_div _ _ hqhiR.ne' hqloR.ne']
    have h1 : (phi : ℝ) * (qlo : ℝ) - (plo : ℝ) * (qhi : ℝ) = 1 := by
      have : (phi : ℝ) * (qlo : ℝ) = (plo : ℝ) * (qhi : ℝ) + 1 := by exact_mod_cast huni
      linarith
    rw [mul_comm (qhi : ℝ) (qlo : ℝ)]
    congr 1; linarith
  -- Split into `p/q < plo/qlo` vs `phi/qhi < p/q`!
  rcases lt_or_gt_of_ne hne_lo with hlt_lo | hgt_lo
  · -- `p/q < plo/qlo < α`
    have hpq_lt : (p : ℝ) / (q : ℝ) < (plo : ℝ) / (qlo : ℝ) := by
      rw [div_lt_div_iff₀ hqR hqloR]; exact_mod_cast hlt_lo
    have hd_lo : 1 / ((q : ℝ) * (qlo : ℝ)) < |(p : ℝ) / (q : ℝ) - α| := by
      have h1 := hsep hqlo hne_lo
      rw [abs_of_neg (by linarith)] at h1
      rw [abs_of_neg (by linarith)]
      linarith
    by_cases hqlo_le : qlo ≤ 2 * q
    · have : 1 / (2 * (q : ℝ) ^ 2) ≤ 1 / ((q : ℝ) * (qlo : ℝ)) := by
        apply div_le_div_of_nonneg_left (by norm_num) (mul_pos hqR hqloR)
        have : (qlo : ℝ) ≤ 2 * (q : ℝ) := by exact_mod_cast hqlo_le
        nlinarith
      linarith
    · -- `qlo > 2 * q`, so `qhi ≤ q` (since `min qlo qhi ≤ q`)!
      have hqhi_le : qhi ≤ q := by
        rcases le_total qlo qhi with h | h
        · rw [min_eq_left h] at hmin; omega
        · rw [min_eq_right h] at hmin; exact hmin
      have hd_hi : 1 / ((q : ℝ) * (qhi : ℝ)) ≤ (phi : ℝ) / (qhi : ℝ) - (p : ℝ) / (q : ℝ) := by
        have h1 := hsep hqhi hne_hi
        rw [abs_of_neg (by linarith)] at h1; linarith
      have h1 : 1 / ((q : ℝ) * (qhi : ℝ)) < 1 / (2 * (q : ℝ) ^ 2) + 1 / ((qlo : ℝ) * (qhi : ℝ)) := by
        rw [abs_of_neg (by linarith)] at happrox
        linarith only [hd_hi, happrox, huni_real, hlo]
      have h2 : 1 / ((qlo : ℝ) * (qhi : ℝ)) < 1 / (2 * (q : ℝ) * (qhi : ℝ)) := by
        apply div_lt_div_of_pos_left (by norm_num) (by positivity)
        have : 2 * (q : ℝ) < (qlo : ℝ) := by exact_mod_cast (show 2 * q < qlo by omega)
        nlinarith
      have h3 : 1 / ((q : ℝ) * (qhi : ℝ)) - 1 / (2 * (q : ℝ) * (qhi : ℝ)) = 1 / (2 * (q : ℝ) * (qhi : ℝ)) := by
        field_simp [hqR.ne', hqhiR.ne']; ring
      have h4 : 1 / (2 * (q : ℝ) ^ 2) ≤ 1 / (2 * (q : ℝ) * (qhi : ℝ)) := by
        apply div_le_div_of_nonneg_left (by norm_num) (by positivity)
        have : (qhi : ℝ) ≤ (q : ℝ) := by exact_mod_cast hqhi_le
        nlinarith
      linarith
  · -- `plo/qlo < p/q`, so by `hnot_between`, `phi/qhi < p/q`!
    have hgt_hi : phi * q < p * qhi := by
      rcases lt_or_gt_of_ne hne_hi with hlt | hgt
      · exact (hnot_between ⟨hgt_lo, hlt⟩).elim
      · exact hgt
    have hpq_gt : (phi : ℝ) / (qhi : ℝ) < (p : ℝ) / (q : ℝ) := by
      rw [div_lt_div_iff₀ hqhiR hqR]; exact_mod_cast hgt_hi
    have hd_hi : 1 / ((q : ℝ) * (qhi : ℝ)) < |(p : ℝ) / (q : ℝ) - α| := by
      have h1 := hsep hqhi hne_hi
      rw [abs_of_pos (by linarith)] at h1
      rw [abs_of_pos (by linarith)]
      linarith
    by_cases hqhi_le : qhi ≤ 2 * q
    · have : 1 / (2 * (q : ℝ) ^ 2) ≤ 1 / ((q : ℝ) * (qhi : ℝ)) := by
        apply div_le_div_of_nonneg_left (by norm_num) (mul_pos hqR hqhiR)
        have : (qhi : ℝ) ≤ 2 * (q : ℝ) := by exact_mod_cast hqhi_le
        nlinarith
      linarith
    · have hqlo_le : qlo ≤ q := by
        rcases le_total qlo qhi with h | h
        · rw [min_eq_left h] at hmin; exact hmin
        · rw [min_eq_right h] at hmin; omega
      have hd_lo : 1 / ((q : ℝ) * (qlo : ℝ)) ≤ (p : ℝ) / (q : ℝ) - (plo : ℝ) / (qlo : ℝ) := by
        have h1 := hsep hqlo hne_lo
        rw [abs_of_pos (by linarith)] at h1; linarith
      have h1 : 1 / ((q : ℝ) * (qlo : ℝ)) < 1 / (2 * (q : ℝ) ^ 2) + 1 / ((qlo : ℝ) * (qhi : ℝ)) := by
        rw [abs_of_pos (by linarith)] at happrox
        linarith only [hd_lo, happrox, huni_real, hhi]
      have h2 : 1 / ((qlo : ℝ) * (qhi : ℝ)) < 1 / (2 * (q : ℝ) * (qlo : ℝ)) := by
        apply div_lt_div_of_pos_left (by norm_num) (by positivity)
        have : 2 * (q : ℝ) < (qhi : ℝ) := by exact_mod_cast (show 2 * q < qhi by omega)
        nlinarith
      have h3 : 1 / ((q : ℝ) * (qlo : ℝ)) - 1 / (2 * (q : ℝ) * (qlo : ℝ)) = 1 / (2 * (q : ℝ) * (qlo : ℝ)) := by
        field_simp [hqR.ne', hqloR.ne']; ring
      have h4 : 1 / (2 * (q : ℝ) ^ 2) ≤ 1 / (2 * (q : ℝ) * (qlo : ℝ)) := by
        apply div_le_div_of_nonneg_left (by norm_num) (by positivity)
        have : (qlo : ℝ) ≤ (q : ℝ) := by exact_mod_cast hqlo_le
        nlinarith
      linarith

/-- Soundness of `checkStep`: if `checkStep A B C skipQ isEven chain qMax = true`, and
`q_head ≤ q ≤ qMax` with `|p/q - (B/A)^(1/3)| < 1 / (2 * q^2)` and `A * p^3 = B * q^3 + C`
(with `gcd(p, q)` dividing nothing weird — in fact if `C` is cubefree, `p/q = p_i/q_i` forces `q = q_i`!),
then `q = skipQ`! -/
private lemma no_sol_of_checkStep {A B C skipQ qMax : ℕ} (hA : 0 < A) (hB : 0 < B)
    (hcf : ∀ d : ℕ, d ^ 3 ∣ C → d = 1)
    {p q : ℕ} (hq : 1 ≤ q) (hqMax : q ≤ qMax)
    (heq : A * p ^ 3 = B * q ^ 3 + C)
    (happrox : |(p : ℝ) / (q : ℝ) - ((B : ℝ) / (A : ℝ)) ^ (1 / 3 : ℝ)| < 1 / (2 * (q : ℝ) ^ 2)) :
    ∀ (isEven : Bool) (chain : List (ℕ × ℕ)),
      checkStep A B C skipQ isEven chain qMax = true →
      (match chain with | [] => False | (_, q0) :: _ => q0 ≤ q) →
      q = skipQ := by
  intro isEven chain
  induction chain generalizing isEven with
  | nil => intro h; simp [checkStep] at h
  | cons hd tl ih =>
    rcases hd with ⟨p1, q1⟩
    cases tl with
    | nil =>
      intro hchk hle
      simp only [checkStep, Bool.and_eq_true, decide_eq_true_eq] at hchk
      omega
    | cons hd2 tl2 =>
      rcases hd2 with ⟨p2, q2⟩
      intro hchk hle
      simp only [checkStep, Bool.and_eq_true, Bool.or_eq_true, decide_eq_true_eq,
        beq_iff_eq, bne_iff_ne] at hchk
      obtain ⟨⟨⟨⟨⟨hq1_pos, hq1_le⟩, hsign1⟩, huni⟩, hno1⟩, hrest⟩ := hchk
      by_cases hlt2 : q < q2
      · -- `q1 ≤ q < q2`! Extract `hsign2` and `hno2` from `hrest`!
        have hinfo2 : (if (!isEven) = true then A * p2 ^ 3 < B * q2 ^ 3 else B * q2 ^ 3 < A * p2 ^ 3) ∧
            (q2 = skipQ ∨ A * p2 ^ 3 ≠ B * q2 ^ 3 + C) := by
          cases tl2 with
          | nil =>
            simp only [checkStep, Bool.and_eq_true, Bool.or_eq_true, apply_ite (· = true),
              decide_eq_true_eq, beq_iff_eq, bne_iff_ne] at hrest
            exact ⟨hrest.1.2, hrest.2⟩
          | cons hd3 tl3 =>
            rcases hd3 with ⟨p3, q3⟩
            simp only [checkStep, Bool.and_eq_true, Bool.or_eq_true, apply_ite (· = true),
              decide_eq_true_eq, beq_iff_eq, bne_iff_ne] at hrest
            exact ⟨hrest.1.1.1.2, hrest.1.2⟩
        have hq2_pos : 1 ≤ q2 := by omega
        -- Helper: if `p * qb = pb * q` with `gcd(pb, qb) = 1` and `A*p^3 = B*q^3 + C` (with cubefree `C`),
        -- then `p = pb` and `q = qb`!
        have heq_of_ratio : ∀ {pb qb : ℕ}, 1 ≤ qb → Nat.Coprime pb qb → p * qb = pb * q →
            p = pb ∧ q = qb := by
          intro pb qb hqb hcop hrat
          have hdvd_q : qb ∣ q := hcop.symm.dvd_of_dvd_mul_left ⟨p, by linarith only [hrat]⟩
          obtain ⟨d, hd_eq⟩ := hdvd_q
          have hp_eq : p = pb * d := by
            have : p * qb = (pb * d) * qb := by rw [hrat, hd_eq]; ring
            exact Nat.eq_of_mul_eq_mul_right (by omega) this
          have hd3_dvd : d ^ 3 ∣ C := by
            refine ⟨A * pb ^ 3 - B * qb ^ 3, ?_⟩
            have h1 : A * (pb * d) ^ 3 = B * (qb * d) ^ 3 + C := by rwa [← hp_eq, ← hd_eq]
            have hge : B * qb ^ 3 ≤ A * pb ^ 3 := by
              by_contra! hlt
              have hdpos : 0 < d ^ 3 := by
                have : 0 < d := by by_contra! hz; rw [show d = 0 by omega, mul_zero] at hd_eq; omega
                positivity
              have := Nat.mul_lt_mul_of_pos_right hlt hdpos
              have hA1 : A * (pb * d) ^ 3 = (A * pb ^ 3) * d ^ 3 := by ring
              have hB1 : B * (qb * d) ^ 3 = (B * qb ^ 3) * d ^ 3 := by ring
              omega
            zify [hge] at h1 ⊢; linarith
          have hd1 : d = 1 := hcf d hd3_dvd
          rw [hd1, mul_one] at hp_eq hd_eq
          exact ⟨hp_eq, hd_eq⟩
        have hcop_uni : ∀ {a b c d : ℕ}, a * d = b * c + 1 → Nat.Coprime a c ∧ Nat.Coprime b d := by
          intro a b c d hu
          constructor
          · apply Nat.coprime_of_dvd; intro r hr hra hrc
            obtain ⟨x, rfl⟩ := hra; obtain ⟨y, rfl⟩ := hrc
            have h1 : r ∣ r * x * d := dvd_mul_of_dvd_left (dvd_mul_right r x) d
            have h2 : r ∣ b * (r * y) := dvd_mul_of_dvd_right (dvd_mul_right r y) b
            rw [hu] at h1
            exact hr.not_dvd_one ((Nat.dvd_add_right h2).mp h1)
          · apply Nat.coprime_of_dvd; intro r hr hrb hrd
            obtain ⟨x, rfl⟩ := hrb; obtain ⟨y, rfl⟩ := hrd
            have h1 : r ∣ a * (r * y) := dvd_mul_of_dvd_right (dvd_mul_right r y) a
            have h2 : r ∣ r * x * c := dvd_mul_of_dvd_left (dvd_mul_right r x) c
            rw [hu] at h1
            exact hr.not_dvd_one ((Nat.dvd_add_right h2).mp h1)
        let α : ℝ := ((B : ℝ) / (A : ℝ)) ^ (1 / 3 : ℝ)
        have hα3 : α ^ 3 = (B : ℝ) / (A : ℝ) := by
          dsimp [α]; rw [← Real.rpow_natCast, ← Real.rpow_mul (by positivity)]; norm_num
        have hlt_of_cube : ∀ {a b : ℕ}, 1 ≤ b → A * a ^ 3 < B * b ^ 3 → (a : ℝ) / (b : ℝ) < α := by
          intro a b hb hlt
          by_contra! hge
          have h3 := pow_le_pow_left₀ (by dsimp [α]; positivity) hge 3
          rw [hα3, div_pow, div_le_div_iff₀ (by exact_mod_cast hA) (by positivity)] at h3
          have : (A : ℝ) * (a : ℝ) ^ 3 < (B : ℝ) * (b : ℝ) ^ 3 := by exact_mod_cast hlt
          linarith
        have hgt_of_cube : ∀ {a b : ℕ}, 1 ≤ b → B * b ^ 3 < A * a ^ 3 → α < (a : ℝ) / (b : ℝ) := by
          intro a b hb hgt
          by_contra! hle
          have h3 := pow_le_pow_left₀ (by positivity) hle 3
          rw [hα3, div_pow, div_le_div_iff₀ (by positivity) (by exact_mod_cast hA)] at h3
          have : (B : ℝ) * (b : ℝ) ^ 3 < (A : ℝ) * (a : ℝ) ^ 3 := by exact_mod_cast hgt
          linarith
        cases isEven with
        | true =>
          simp only [↓reduceIte, Bool.not_true, Bool.false_eq_true, decide_eq_true_eq,
            beq_iff_eq] at hsign1 huni hinfo2
          have hcop := hcop_uni huni
          have hres := farey_bracket_eq hq hq1_pos hq2_pos
            (hlt_of_cube hq1_pos hsign1) (hgt_of_cube hq2_pos hinfo2.1) huni
            (by rw [min_eq_left hq1_le]; exact hle) (by rw [max_eq_right hq1_le]; exact hlt2) happrox
          rcases hres with hr1 | hr2
          · obtain ⟨rfl, rfl⟩ := heq_of_ratio hq1_pos hcop.2 hr1
            exact hno1.resolve_right (fun h => h heq)
          · obtain ⟨rfl, rfl⟩ := heq_of_ratio hq2_pos hcop.1 hr2
            exact hinfo2.2.resolve_right (fun h => h heq)
        | false =>
          simp only [Bool.false_eq_true, ↓reduceIte, Bool.not_false, decide_eq_true_eq,
            beq_iff_eq] at hsign1 huni hinfo2
          have hcop := hcop_uni huni
          have hres := farey_bracket_eq hq hq2_pos hq1_pos
            (hlt_of_cube hq2_pos hinfo2.1) (hgt_of_cube hq1_pos hsign1) huni
            (by rw [min_eq_right hq1_le]; exact hle) (by rw [max_eq_left hq1_le]; exact hlt2) happrox
          rcases hres with hr2 | hr1
          · obtain ⟨rfl, rfl⟩ := heq_of_ratio hq2_pos hcop.2 hr2
            exact hinfo2.2.resolve_right (fun h => h heq)
          · obtain ⟨rfl, rfl⟩ := heq_of_ratio hq1_pos hcop.1 hr1
            exact hno1.resolve_right (fun h => h heq)
      · exact ih (!isEven) hrest (by omega)

/-- Complete finite-range elimination via `checkChain`:
If `checkChain A B C skipQ chain qMax = true`, `C` is cubefree, and `2 * C < 3 * A * r_lo * 4`
(wait: for `q ≥ 2`, `|p/q - α| < C / (3*A*r_lo*q^3) ≤ C / (6*A*r_lo*q^2) < 1/(2*q^2)` as soon as `C < 3*A*r_lo`!),
then ANY `(p, q)` with `2 ≤ q ≤ qMax` and `A*p^3 = B*q^3 + C` must have `q = skipQ`! -/
private lemma no_sol_of_checkChain {A B C skipQ qMax : ℕ} {r_lo : ℚ}
    (hA : 0 < A) (hB : 0 < B) (hC : 0 < C)
    (hcf : ∀ d : ℕ, d ^ 3 ∣ C → d = 1)
    (hr_pos : 0 < r_lo) (hr_lo : r_lo ^ 3 < ((B : ℚ) / (A : ℚ)) ^ 2)
    (hC_small : (C : ℚ) < 3 * (A : ℚ) * r_lo)
    {chain : List (ℕ × ℕ)} (hchk : checkChain A B C skipQ chain qMax = true)
    {p q : ℕ} (hq2 : 2 ≤ q) (hqMax : q ≤ qMax) (heq : A * p ^ 3 = B * q ^ 3 + C) :
    q = skipQ := by
  have hApos : (0 : ℝ) < (A : ℝ) := by exact_mod_cast hA
  have hBpos : (0 : ℝ) < (B : ℝ) := by exact_mod_cast hB
  have hCpos : (0 : ℝ) < (C : ℝ) := by exact_mod_cast hC
  let α : ℝ := ((B : ℝ) / (A : ℝ)) ^ (1 / 3 : ℝ)
  have hα_pos : 0 < α := Real.rpow_pos_of_pos (div_pos hBpos hApos) _
  have hα3 : α ^ 3 = (B : ℝ) / (A : ℝ) := by
    dsimp [α]; rw [← Real.rpow_natCast, ← Real.rpow_mul (by positivity)]; norm_num
  have hα2_gt : (r_lo : ℝ) < α ^ 2 := by
    have h1 : (r_lo : ℝ) ^ 3 < (α ^ 2) ^ 3 := by
      rw [← pow_mul, mul_comm 2 3, pow_mul, hα3]
      have := (Rat.cast_lt (K := ℝ)).mpr hr_lo; simpa using this
    by_contra! hle
    have := pow_le_pow_left₀ (by positivity) hle 3
    linarith
  have hp_gt : α * (q : ℝ) < (p : ℝ) := by
    have h3 : (α * (q : ℝ)) ^ 3 < (p : ℝ) ^ 3 := by
      rw [mul_pow, hα3]
      have heqR : (A : ℝ) * (p : ℝ) ^ 3 = (B : ℝ) * (q : ℝ) ^ 3 + (C : ℝ) := by exact_mod_cast heq
      rw [div_mul_eq_mul_div, div_lt_iff₀ hApos]; linarith
    by_contra! hle
    have := pow_le_pow_left₀ (by positivity) hle 3
    linarith
  have happrox : |(p : ℝ) / (q : ℝ) - α| < 1 / (2 * (q : ℝ) ^ 2) := by
    have hqR : (0 : ℝ) < (q : ℝ) := by exact_mod_cast (show 0 < q by omega)
    have hpq_gt : α < (p : ℝ) / (q : ℝ) := (lt_div_iff₀ hqR).mpr hp_gt
    rw [abs_of_pos (by linarith)]
    have hdiff : (p : ℝ) / (q : ℝ) - α =
        (C : ℝ) / ((A : ℝ) * (q : ℝ) * ((p : ℝ) ^ 2 + (p : ℝ) * (α * (q : ℝ)) + (α * (q : ℝ)) ^ 2)) := by
      have heqR : (A : ℝ) * (p : ℝ) ^ 3 = (B : ℝ) * (q : ℝ) ^ 3 + (C : ℝ) := by exact_mod_cast heq
      have hden : 0 < (p : ℝ) ^ 2 + (p : ℝ) * (α * (q : ℝ)) + (α * (q : ℝ)) ^ 2 := by positivity
      rw [eq_div_iff (mul_pos (mul_pos hApos hqR) hden).ne']
      have h1 : ((p : ℝ) / (q : ℝ) - α) * (q : ℝ) = (p : ℝ) - α * (q : ℝ) := by field_simp [hqR.ne']
      have h2 : ((p : ℝ) - α * (q : ℝ)) * ((p : ℝ) ^ 2 + (p : ℝ) * (α * (q : ℝ)) + (α * (q : ℝ)) ^ 2) =
          (p : ℝ) ^ 3 - α ^ 3 * (q : ℝ) ^ 3 := by ring
      have h3 : (A : ℝ) * ((p : ℝ) ^ 3 - α ^ 3 * (q : ℝ) ^ 3) = (C : ℝ) := by
        rw [hα3]; field_simp [hApos.ne']; linarith
      calc ((p : ℝ) / (q : ℝ) - α) * ((A : ℝ) * (q : ℝ) *
            ((p : ℝ) ^ 2 + (p : ℝ) * (α * (q : ℝ)) + (α * (q : ℝ)) ^ 2))
          = (A : ℝ) * (((p : ℝ) / (q : ℝ) - α) * (q : ℝ) *
              ((p : ℝ) ^ 2 + (p : ℝ) * (α * (q : ℝ)) + (α * (q : ℝ)) ^ 2)) := by ring
        _ = (C : ℝ) := by rw [h1, h2, h3]
    rw [hdiff, div_lt_div_iff₀ (by positivity) (by positivity), one_mul]
    have hden_gt : 3 * (r_lo : ℝ) * (q : ℝ) ^ 2 <
        (p : ℝ) ^ 2 + (p : ℝ) * (α * (q : ℝ)) + (α * (q : ℝ)) ^ 2 := by
      have hαq_pos : 0 < α * (q : ℝ) := mul_pos hα_pos hqR
      have h1 : (α * (q : ℝ)) ^ 2 < (p : ℝ) ^ 2 := pow_lt_pow_left₀ hp_gt hαq_pos.le (by decide)
      have h2 : (α * (q : ℝ)) ^ 2 < (p : ℝ) * (α * (q : ℝ)) := by
        rw [pow_two]; exact mul_lt_mul_of_pos_right hp_gt hαq_pos
      have h3 : (r_lo : ℝ) * (q : ℝ) ^ 2 < (α * (q : ℝ)) ^ 2 := by
        rw [mul_pow]; exact mul_lt_mul_of_pos_right hα2_gt (by positivity)
      linarith
    have hC_lt : (C : ℝ) < 3 * (A : ℝ) * (r_lo : ℝ) := by exact_mod_cast hC_small
    have hq2R : (2 : ℝ) ≤ (q : ℝ) := by exact_mod_cast hq2
    have h1 : (C : ℝ) * (2 * (q : ℝ) ^ 2) < (3 * (A : ℝ) * (r_lo : ℝ)) * ((q : ℝ) * (q : ℝ) ^ 2) := by
      have : (C : ℝ) * (2 * (q : ℝ) ^ 2) < (3 * (A : ℝ) * (r_lo : ℝ)) * (2 * (q : ℝ) ^ 2) :=
        mul_lt_mul_of_pos_right hC_lt (by positivity)
      have : (3 * (A : ℝ) * (r_lo : ℝ)) * (2 * (q : ℝ) ^ 2) ≤
          (3 * (A : ℝ) * (r_lo : ℝ)) * ((q : ℝ) * (q : ℝ) ^ 2) :=
        mul_le_mul_of_nonneg_left (by nlinarith) (by positivity)
      linarith
    have h2 : (3 * (A : ℝ) * (r_lo : ℝ)) * ((q : ℝ) * (q : ℝ) ^ 2) <
        (A : ℝ) * (q : ℝ) * ((p : ℝ) ^ 2 + (p : ℝ) * (α * (q : ℝ)) + (α * (q : ℝ)) ^ 2) := by
      have := mul_lt_mul_of_pos_left hden_gt (mul_pos hApos hqR)
      linarith
    linarith
  cases chain with
  | nil => simp [checkChain] at hchk
  | cons hd tl =>
    rcases hd with ⟨p0, q0⟩
    simp only [checkChain, Bool.and_eq_true, beq_iff_eq] at hchk
    exact no_sol_of_checkStep hA hB hcf (by omega) hqMax heq happrox true ((p0, q0) :: tl) hchk.2
      (by omega)

/-! ## Section 6: Exact Convergent Chains and the 6 Kernel-Verified Cubic Thue Theorems -/

private def chain_eq_1_4_3 : List (ℕ × ℕ) := [(1, 1), (2, 1), (3, 2), (8, 5), (19, 12), (27, 17), (100, 63), (227, 143), (781, 492), (1008, 635), (3805, 2397), (4813, 3032), (148195, 93357), (153008, 96389), (760227, 478913), (913235, 575302), (2586697, 1629517), (24193508, 15240955), (147747745, 93075247), (615184488, 387541943), (762932233, 480617190), (1378116721, 868159133), (3519165675, 2216935456), (26012276446, 16386707325), (55543718567, 34990350106), (192643432147, 121357757643), (440830582861, 277705865392), (633474015008, 399063623035), (4241674672909, 2672087603602), (4875148687917, 3071151226637), (9116823360826, 5743238830239), (13991972048743, 8814390056876), (358916124579401, 226102990252139), (372908096628144, 234917380309015), (2969272800976409, 1870524652415244), (21157817703463007, 13328589947215723), (24127090504439416, 15199114599630967), (45284908207902423, 28527704546846690), (69411998712341839, 43726819146477657), (114696906920244262, 72254523693324347), (30578789239497315531, 19263430121570753959), (30693486146417559793, 19335684645264078306), (122659247678749994910, 77270484057362988877), (276011981503917549613, 173876652759990056060), (398671229182667544523, 251147136817353044937), (1472025669051920183182, 927318063212049190871), (88720211372297878535443, 55890230929540304497197), (90192237041349798718625, 56817548992752353688068), (539681396579046872128568, 339977975893302072937537), (629873633620396670847193, 396795524886054426625605), (5578670465542220238906112, 3514342174981737485942377), (28523225961331497865377753, 17968506399794741856337490), (176718026233531207431172630, 111325380573750188623967317), (205241252194862705296550383, 129293886973544930480304807), (997683035012982028617374162, 628500928467929910545186545), (20158901952454503277644033623, 12699312456332143141384035707), (21156584987467485306261407785, 13327813384800073051929222252), (104785241902324444502689664763, 66010565995532435349100924715), (125941826889791929808951072548, 79338379380332508401030146967), (230727068792116374311640737311, 145348945375864943750131071682), (3356120789979421170171921394902, 2114223614642441720902865150515), (3586847858771537544483562132213, 2259572560018306664652996222197), (17703512225065571348106169923754, 11152513854715668379514850039303), (74400896759033822936908241827229, 46869627978880980182712396379409), (92104408984099394285014411750983, 58022141833596648562227246418712), (166505305743133217221922653578212, 104891769812477628744939642798121), (258609714727232611506937065329195, 162913911646074277307166889216833), (425115020470365828728859718907407, 267805681458551906052106532014954), (3234414858019793412608955097681044, 2037553681855937619671912613321511), (10128359594529746066555725011950539, 6380466727026364765067844371979487), (13362774452549539479164680109631583, 8418020408882302384739756985300998), (23491134047079285545720405121582122, 14798487135908667149807601357280485), (60345042546708110570605490352795827, 38014994680699636684354959699861968), (83836176593787396116325895474377949, 52813481816608303834162561057142453), (311853572328070298919583176775929674, 196455440130524548186842642871289327), (395689748921857695035909072250307623, 249268921947132852021005203928431780), (1894612568015501079063219465777160166, 1193531127919055956270863458585016447), (7974140020983862011288786935358948287, 5023393433623356677104459038268497568), (9868752588999363090352006401136108453, 6216924561542412633375322496853514015), (17842892609983225101640793336495056740, 11240317995165769310479781535122011583), (27711645198982588191992799737631165193, 17457242556708181943855104031975525598), (100977828206930989677619192549388552319, 63612045665290315142045093631048588377), (128689473405913577869611992287019717512, 81069288221998497085900197663024113975), (4476419924007992637244426930308058947727, 2819967845213239216062651814173868463527), (35940048865469854675825027434751491299328, 22640812049927912225587114711053971822191), (76356517654947701988894481799811041546383, 48101591945069063667236881236281812107909), (799505225414946874564769845432861906763158, 503656731500618548897955927073872092901281), (4873387870144628949377513554396982482125331, 3070041980948780357054972443679514369515595), (15419668835848833722697310508623809353139151, 9713782674346959620062873258112415201448066), (20293056705993462672074824063020791835264482, 12783824655295739977117845701791929570963661), (56005782247835759066846958634665393023668115, 35281431984938439574298564661696274343375388), (1756472306388901993744330541737647975568976047, 1106508216188387366780373350214376434215600689), (1812478088636737752811177500372313368592644162, 1141789648173325806354671914876072708558976077), (3568950395025639746555508042109961344161620209, 2248297864361713173135045265090449142774576766), (5381428483662377499366685542482274712754264371, 3390087512535038979489717179966521851333552843), (25094664329675149744022250212039060195178677693, 15808647914501869091093913984956536548108788138), (80665421472687826731433436178599455298290297450, 50816031256040646252771459134836131495659917257), (3574373209127939525927093442070415093319951765493, 2251714023180290304213038115917746322357145147446), (3655038630600627352658526878249014548618242062943, 2302530054436330950465809575052582453852805064703), (168051111586156170395560802963276069781140844597928, 105865566472815183075174468993283956745733373059081), (15632408416143124474139813202462923504194716789670247, 9847800212026248356941691425950460559807056499559236), (187756952105303649860073319232518358120117742320640892, 118279468110787795466375471580398810674430411367769913), (203389360521446774334213132434981281624312459110311139, 128127268322814043823317163006349271234237467867329149), (1611482475755431070199565246277387329490304956092818865, 1015170346370486102229595612624843709314092686439073956), (1814871836276877844533778378712368611114617415203130004, 1143297614693300146052912775631192980548330154306403105), (3426354312032308914733343624989755940604922371295948869, 2158467961063786248282508388256036689862422840745477061), (18946643396438422418200496503661148314139229271682874349, 11935637420012231387465454716911376429860444358033788410), (230786075069293377933139301668923535710275673631490441057, 145386117001210562897867964991192553848187755137150937981), (249732718465731800351339798172584684024414902903173315406, 157321754421222794285333419708103930278048199495184726391), (480518793535025178284479099841508219734690576534663756463, 302707871422433357183201384699296484126235954632335664372), (1210770305535782156920297997855601123493796055972500828332, 762737497266089508651736189106696898530520108759856055135), (5323600015678153805965671091263912713709874800424667069791, 3353657860486791391790146141126084078248316389671759884912), (102359170603420704470268048731869942683981417264041175154361, 64482236846515125952664512870502294385248531512523293868463), (107682770619098858276233719823133855397691292064465842224152, 67835894707001917344454659011628378463496847902195053753375), (1394552418032607003785072686609476207456276922037631281844185, 878512973330538134086120421010042835947210706338863938908963), (1502235188651705862061306406432610062853968214102097124068337, 946348868037540051430575080021671214410707554241058992662338), (25430315436459900796765975189531237213119768347671185266937577, 16020094861931178956975321701356782266518531574195807821506371), (26932550625111606658827281595963847275973736561773282391005914, 16966443729968719008405896781378453480929239128436866814168709), (240890720437352754067384227957242015420909660841857444394984889, 151751644701680931024222495952384410113952444601690742334856043), (267823271062464360726211509553205862696883397403630726785990803, 168718088431649650032628392733762863594881683730127609149024752), (508713991499817114793595737510447878117793058245488171180975692, 320469733133330581056850888686147273708834128331818351483880795), (1285251254062098590313402984574101618932469513894607069147942187, 809657554698310812146330170106057411012549940393764312116786342), (1793965245561915705106998722084549497050262572140095240328917879, 1130127287831641393203181058792204684721384068725582663600667137), (1337789359197689298895027450937563476921378085758265561114191762042, 842754486989271148748516218970298547528443681140952848694613803407), (1339583324443251214600134449659648026418428348330405656354520679921, 843884614277102790141719400029090752213165065209678431358214470544), (2677372683640940513495161900597211503339806434088671217468712441963, 1686639101266373938890235618999389299741608746350631280052828273951), (4016956008084191728095296350256859529758234782419076873823233121884, 2530523715543476729031955019028480051954773811560309711411042744495), (26779108732146090882066940002138368681889215128603132460408111173267, 16869781394527234313081965733170269611470251615712489548519084740921), (84354282204522464374296116356671965575425880168228474255047566641685, 53139867899125179668277852218539288886365528658697778356968296967258), (111133390936668555256363056358810334257315095296831606715455677814952, 70009649293652413981359817951709558497835780274410267905487381708179), (751154627824533795912474454509533971119316451949218114547781633531397, 473197763661039663556436759928796639873380210305159385789892587216332), (862288018761202351168837510868344305376631547246049721263237311346349, 543207412954692077537796577880506198371215990579569653695379968924511), (2475730665346938498250149476246222581872579546441317557074256256224095, 1559612589570423818632029915689809036615812191464298693180652525065354), (5813749349455079347669136463360789469121790640128684835411749823794539, 3662432592095539714801856409260124271602840373508167040056685019055219), (14103229364257097193588422402967801520116160826698687227897755903813173, 8884477773761503248235742734210057579821492938480632773294022563175792), (48123437442226370928434403672264194029470273120224746519105017535234058, 30315865913380049459509084611890297011067319188950065359938752708582595), (110350104248709839050457229747496189579056707067148180266107790974281289, 69516209600521602167253911957990651601956131316380763493171527980340982), (710224062934485405231177782157241331503810515523113828115751763380921792, 447413123516509662463032556359834206622804107087234646318967920590628487), (820574167183195244281635011904737521082867222590262008381859554355203081, 516929333117031264630286468317824858224760238403615409812139448570969469), (4813094898850461626639352841680928936918146628474423870025049535156937197, 3032059789101665985614464897948958497746605299105311695379665163445475832), (97082472144192427777068691845523316259445799792078739408882850257493947021, 61158125115150350976919584427296994813156866220509849317405442717480486109), (101895567043042889403708044687204245196363946420553163278907899792650884218, 64190184904252016962534049325245953310903471519615161012785107880925961941), (300873606230278206584484781219931806652173692633185065966698649842795715457, 189538494923654384901987683077788901434963809259740171342975658479332409991), (402769173273321095988192825907136051848537639053738229245606549635446599675, 253728679827906401864521732403034854745867280779355332355760766360258371932), (31716869121549323693663525201976543850838109538824766947124009521407630490107, 19980375521500353730334682810514507571612611710049456095092315434579485420687), (63836507416371968483315243229860223753524756716703272123493625592450707579889, 40214479722828613862533887353432049997971090700878267522540391635519229213306), (95553376537921292176978768431836767604362866255528039070617635113858338069996, 60194855244328967592868570163946557569583702410927723617632707070098714633993), (1210477025871427474607060464411901435005879151783039740970905246958750764419841, 762552742654776224976956729320790740832975519632010950934132876476703804821222), (2516507428280776241391099697255639637616121169821607521012428129031359866909678, 1585300340553881417546782028805528039235534741674949625485898460023506324276437), (6243491882432979957389259858923180710238121491426254782995761505021470498239197, 3933153423762539060070520786931846819304045002981910201905929796523716453374096), (27490474958012696070948139132948362478568607135526626652995474149117241859866466, 17317914035604037657828865176532915316451714753602590433109617646118372137772821), (611033940958712293518248320783787155238747478473012041148896192785600791415301449, 384927262207051367532305554670655983781241769582238899730317518011127903484376158), (1249558356875437283107444780700522672956063564081550708950787859720318824690469364, 787172438449706772722439974517844882878935253918080389893744653668374179106525137), (14356175866588522407700140908489536557755446683370069839607562649709107863010464453, 9043824085153825867479145274366949695449529562681123188561508708363243873656152665), (58674261823229526913908008414658668903977850297561830067381038458556750276732327176, 36962468779065010242639021071985643664677053504642573144139779487121349673731135797), (366401746805965683891148191396441549981622548468741050243893793401049609523404427509, 230818636759543887323313271706280811683511850590536562053400185631091341916042967447), (8485914438360440256410316410532814318481296465078605985676938286682697769315034159883, 5345791114248574418678844270316444312385449617086983500372344049002222213742719387078), (840471931144489551068512472834145059079629972591250733632260784174988128771711786255926, 529464138947368411336528896033034267737843023942201903098915461036851090502445262288169), (848957845582849991324922789244677873398111269056329339617937722461670826541026820415809, 534809930061616985755207740303350712050228473559288886599287805085853312716187981675247), (11027966078138689446967585943770279539856965201267202809047513453715038047264033631245634, 6947183299686772240399021779673242812340584706653668542290369122067090843096701042391133), (44960822158137607779195266564325796032825972074125140575807991537321823015597161345398345, 28323543128808705947351294858996321961412567300173963055760764293354216685102992151239779), (190871254710689120563748652201073463671160853497767765112279479603002330109652679012839014, 120241355814921596029804201215658530657990853907349520765333426295483957583508669647350249), (235832076868826728342943918765399259703986825571892905688087471140324153125249840358237359, 148564898943730301977155496074654852619403421207523483821094190588838174268611661798590028), (426703331579515848906692570966472723375147679069660670800366950743326483234902519371076373, 268806254758651898006959697290313383277394275114873004586427616884322131852120331445940277), (1089238740027858426156329060698344706454282183711214247288821372626977119595054879100390105, 686177408461034097991074890655281619174191971437269492993949424357482437972852324690470582), (8051374511774524832000995995854885668555122965048160401822116559132166320400286673073807108, 5072048113985890583944483931877284717496738075175759455544073587386699197662086604279234351), (17191987763576908090158321052408116043564528113807535050933054490891309760395628225248004321, 10830273636432815265880042754409851054167668121788788404082096599130880833297025533248939284), (25243362275351432922159317048263001712119651078855695452755171050023476080795914898321811429, 15902321750418705849824526686287135771664406196964547859626170186517580030959112137528173635), (118165436864982639778795589245460122892043132429230316861953738690985214083579287818535250037, 74439560638107638665178149499558394140825292909646979842586777345201200957133474083361633824), (143408799140334072700954906293723124604162783508086012314708909741008690164375202716857061466, 90341882388526344515002676185845529912489699106611527702212947531718780988092586220889807459), (261574236005316712479750495539183247496205915937316329176662648431993904247954490535392311503, 164781443026633983180180825685403924053314992016258507544799724876919981945226060304251441283), (666557271150967497660455897372089619596574615382718670668034206604996498660284183787641684472, 419904768441794310875364327556653378019119683139128542791812397285558744878544706829392690025), (928131507156284210140206392911272867092780531320034999844696855036990402908238674323033995975, 584686211468428294055545153242057302072434675155387050336612122162478726823770767133644131308), (2522820285463535917940868683194635353782135678022788670357427916678977304476761532433709676422, 1589277191378650898986454634040767982163989033449902643465036641610516198526086241096680952641), (3450951792619820128081075076105908220874916209342823670202124771715967707385000206756743672397, 2173963402847079193041999787282825284236423708605289693801648763772994925349857008230325083949), (33581386419041917070670544368147809341656381562108201702176550862122686670941763393244402727995, 21154947817002363636364452719586195540291802410897509887679875515567470526674799315169606708182), (238520656725913239622774885653140573612469587144100235585437980806574774403977343959467562768362, 150258598121863624647593168824386194066279040584887858907560777372745288612073452214417572041223), (272102043144955156693445430021288382954125968706208437287614531668697461074919107352711965496357, 171413545938865988283957621543972389606570842995785368795240652888312759138748251529587178749405), (782724743015823553009665745695717339520721524556517110160667044143969696553815558664891493761076, 493085689999595601215508411912330973279420726576458596498042083149370806889569955273591929540033), (3403001015208249368732108412804157741037012066932276877930282708244576247290181342012277940540661, 2143756305937248393145991269193296282724253749301619754787408985485795986697028072623954896909537), (4185725758224072921741774158499875080557733591488793988090949752388545943843996900677169434301737, 2636841995936843994361499681105627256003674475878078351285451068635166793586598027897546826449570), (7588726773432322290473882571304032821594745658421070866021232460633122191134178242689447374842398, 4780598301874092387507490950298923538727928225179698106072860054120962780283626100521501723359107), (11774452531656395212215656729803907902152479249909864854112182213021668134978175143366616809144135, 7417440297810936381868990631404550794731602701057776457358311122756129573870224128419048549808677), (19363179305088717502689539301107940723747224908330935720133414673654790326112353386056064183986533, 12198038599685028769376481581703474333459530926237474563431171176877092354153850228940550273167784), (205406245582543570239111049740883315139624728333219222055446328949569571396101709003927258649009465, 129397826294661224075633806448439294129326911963432522091670022891527053115408726417824551281486517), (430175670470175857980911638782874571002996681574769379831026072572793933118315771393910581482005463, 270993691189007476920644094478582062592113354853102518746771216959931198584971303064589652836140818), (24295243791912391617170162821581859291307438896520304492592906393026029826021784907062919821641315393, 15305044532879079931631703097249034799287674783737173571910858172647674173873801698034845110105372325), (267677857381506483646852702676183326775384824543298118798352996395859122019357949749086028619536474786, 168626483552858886724869378164217964854756535975962011809766211116084347111196789981447885863995236393), (559650958554925358910875568173948512842077087983116542089298899184744273864737684405234977060714264965, 352558011638596853381370459425684964508800746735661197191443280404816368396267381660930616838095845111), (827328815936431842557728270850131839617461912526414660887651895580603395884095634154321005680250739751, 521184495191455740106239837589902929363557282711623209001209491520900715507464171642378502702091081504), (6350952670109948256814973464124871390164310475668019168302862168248968045053407123485482016822469443222, 4000849477978787034125049322555005470053701725717023660199909721051121376948516583157580135752733415639), (7178281486046380099372701734975003229781772388194433829190514063829571440937502757639803022502720182973, 4522033973170242774231289160144908399417259008428646869201119212572022092455980754799958638454824497143), (20707515642202708455560376934074877849727855252056886826683890295908110926928412638765088061827909809168, 13044917424319272582587627642844822268888219742574317398602148146195165561860478092757497412662382409925), (27885797128249088554933078669049881079509627640251320655874404359737682367865915396404891084330629992141, 17566951397489515356818916802989730668305478751002964267803267358767187654316458847557456051117206907068), (132250704155199062675292691610274402167766365813062169450181507734858840398392074224384652399150429777732, 83312723014277334009863294854803744942110134746586174469815217581263916179126313482987321617131210038197), (160136501283448151230225770279324283247275993453313490106055912094596522766257989620789543483481059769873, 100879674411766849366682211657793475610415613497589138737618484940031103833442772330544777668248416945265), (292387205438647213905518461889598685415042359266375659556237419829455363164650063845174195882631489547605, 184192397426044183376545506512597220552525748244175313207433702521295020012569085813532099285379626983462), (2791621350231273076379891927285712451982657226850694426112192690559694791248108564227357306427164465698318, 1758611251246164499755591770271168460583147347695166957604521807631686283946564544652333671236665059796423), (3084008555669920290285410389175311137397699586117070085668430110389150154412758628072531502309795955245923, 1942803648672208683132137276783765681135673095939342270811955510152981303959133630465865770522044686779885), (15127655572910954237521533483986957001573455571318974768785913132116295408899143076517483315666348286682010, 9529825845934999232284140877406231185125839731452536040852343848243611499783099066515796753324843806915963), (63594630847313737240371544325123139143691521871392969160812082638854331790009330934142464764975189101973963, 40062107032412205612268700786408690421639032021749486434221330903127427303091529896529052783821419914443737), (587479333198734589400865432410095209294797152413855697216094656881805281518983121483799666200443050204447677, 370088789137644849742702447955084444979877127927197913948844321976390457227606868135277271807717623036909596), (651073964046048326641236976735218348438488674285248666376906739520659613308992452417942130965418239306421640, 410150896170057055354971148741493135401516159948947400383065652879517884530698398031806324591539042951353333), (1889627261290831242683339385880531906171774500984353029969908135923124508136968026319683928131279528817290957, 1190390581477758960452644745438070715782909447825092714714975627735426226289003664198889920990795708939616262), (2540701225336879569324576362615750254610263175269601696346814875443784121445960478737626059096697768123712597, 1600541477647816015807615894179563851184425607774040115098041280614944110819702062230696245582334751890969595), (12052432162638349519981644836343532924612827202062759815357167637698260993920809941270188164518070601312141345, 7592556492069023023683108322156326120520611878921253175107140750195202669567811913121674903320134716503494642), (14593133387975229089306221198959283179223090377332361511703982513142045115366770420007814223614768369435853942, 9193097969716839039490724216335889971705037486695293290205182030810146780387513975352371148902469468394464237), (260135699758217244038187405218651346971405363616712905514324870361113027955155907081403029965969132881721658359, 163875221977255286695025419999866455639506249152741239108595235273967697936155549494111984434662115679209386671), (274728833146192473127493626417610630150628453994045267026028852874255073070522677501410844189583901251157512301, 173068319946972125734516144216202345611211286639436532398800417304777844716543063469464355583564585147603850908), (534864532904409717165681031636261977122033817610758172540353723235368101025678584582813874155553034132879170660, 336943541924227412429541564216068801250717535792177771507395652578745542652698612963576340018226700826813237579), (2414186964763831341790217752962658538638763724437077957187443745815727477173237015832666340811796037782674194941, 1520842487643881775452682401080477550614081429808147618428383027619760015327337515323769715656471388454856801224), (63303725616764024603711342608665383981729890652974785059413891114444282507529840996232138735262250016482408239126, 39878848220665153574199283992308485117216834710804015850645354370692505941163474011381588947086482800653090069403), (255629089431819929756635588187624194465558326336336218194843008203592857507292601000761221281860796103712307151445, 161036235370304496072249818370314418019481420273024211021009800510389783779981233560850125504002402591067217078836), (318932815048583954360346930796289578447288216989311003254256899318037140014822441996993360017123046120194715390571, 200915083590969649646449102362622903136698254983828226871655154881082289721144707572231714451088885391720307148239), (574561904480403884116982518983913772912846543325647221449099907521629997522115042997754581298983842223907022542016, 361951318961274145718698920732937321156179675256852437892664955391472073501125941133081839955091287982787524227075), (893494719528987838477329449780203351360134760314958224703356806839667137536937484994747941316106888344101737932587, 562866402552243795365148023095560224292877930240680664764320110272554363222270648705313554406180173374507831375314), (11296498538828257945844935916346353989234463667105145917889381589597635647965364862934729877092266502353127877733060, 7116348149588199690100475197879660012670714838145020415064506278662124432168373725596844492829253368476881500730843)]

private def chain_eq_1_6_5 : List (ℕ × ℕ) := [(1, 1), (2, 1), (9, 5), (20, 11), (149, 82), (467, 257), (237385, 130638), (237852, 130895), (1426645, 785113), (7371077, 4056460), (8797722, 4841573), (16168799, 8898033), (24966521, 13739606), (66101841, 36377245), (91068362, 50116851), (157170203, 86494096), (3863153234, 2125975155), (4020323437, 2212469251), (7883476671, 4338444406), (11903800108, 6550913657), (43594876995, 23991185377), (142688431093, 78524469788), (4324247809785, 2379725279017), (17439679670233, 9597425585856), (178721044512115, 98353981137577), (28255364712584403, 15549526445323022), (169710909320018533, 93395512653075709), (197966274032602936, 108945039098398731), (367677183352621469, 202340551751474440), (933320640737845874, 513626142601347611), (11567524872206771957, 6365854262967645772), (12500845512944617831, 6879480405568993383), (136575980001652950267, 75160658318657579602), (149076825514597568098, 82040138724226572985), (285652805516250518365, 157200797042884152587), (1006035242063349123193, 553642529852879030746), (2297723289642948764751, 1264485856748642214079), (3303758531706297887944, 1818128386601521244825), (5601481821349246652695, 3082614243350163458904), (501835640631789249977799, 276170796044766069087281), (507437122453138496630494, 279253410288116232546185), (1009272763084927746608293, 555424206332882301633466), (2525982648622993989847080, 1390101822953880835813117), (3535255411707921736455373, 1945526029286763137446583), (6061238060330915726302453, 3335627852240643973259700), (9596493472038837462757826, 5281153881527407110706283), (34850718476447428114575931, 19179089496822865305378549), (44447211948486265577333757, 24460243378350272416084832), (123745142373419959269243445, 68099576253523410137548213), (168192354321906224846577202, 92559819631873682553633045), (1301091622626763533195283859, 716018313676639188012979528)]

private def chain_eq_3_4_1 : List (ℕ × ℕ) := [(1, 1), (10, 9), (11, 10), (164, 149), (175, 159), (339, 308), (514, 467), (130381, 118459), (130895, 118926), (1570226, 1426645), (3271347, 2972216), (4841573, 4398861), (22637639, 20567660), (50116851, 45534181), (172988192, 157170203), (2125975155, 1931576617), (6550913657, 5951900054), (47982370754, 43594876995), (54533284411, 49546777049), (102515655165, 93141654044), (157048939576, 142688431093), (2301200809229, 2090779689346), (2458249748805, 2233468120439), (4759450558034, 4324247809785), (7217700306839, 6557715930224), (11977150864873, 10881963740009), (19194851171712, 17439679670233), (88756555551721, 80640682420941), (107951406723433, 98080362091174), (196707962275154, 178721044512115), (15451172464185445, 14038321834036144), (15647880426460599, 14217042878548259), (31099052890646044, 28255364712584403), (77845986207752687, 70727772303717065), (108945039098398731, 98983137016301468), (404681103502948880, 367677183352621469), (513626142601347611, 466660320368922937), (13245334668536639155, 12034185192575694894), (13758960811137986766, 12500845512944617831), (68281177913088586219, 62037567244354166218), (82040138724226572985, 74538412757298784049), (314401594085768305174, 285652805516250518365), (396441732809994878159, 360191218273549302414), (710843326895763183333, 645844023789799820779), (1818128386601521244825, 1651879265853148943972), (6165228486700326917808, 5601481821349246652695), (273088181801415905628377, 248117079405220001662552), (279253410288116232546185, 253718561226569248315247), (1110848412665764603266932, 1009272763084927746608293), (1390101822953880835813117, 1262991324311496994923540), (5281153881527407110706283, 4798246736019418731378913), (43639332875173137721463381, 39648965212466846845954844), (92559819631873682553633045, 84096177160953112423288601), (1524596446985152058579592101, 1385187799787716645618572460)]

private def chain_eq_7_12_5 : List (ℕ × ℕ) := [(1, 1), (6, 5), (73, 61), (152, 127), (225, 188), (602, 503), (827, 691), (2256, 1885), (41435, 34621), (85126, 71127), (467065, 390256), (1019256, 851639), (21871441, 18274675), (22890697, 19126314), (456794684, 381674641), (479685381, 400800955), (11969243828, 10000897561), (72295148349, 60406186321), (84264392177, 70407083882), (325088324880, 271627437967), (409352717057, 342034521849), (734441041937, 613661959816), (8488204178364, 7092316079825), (17710849398665, 14798294119466), (61620752374359, 51487198438223), (387435363644819, 323721484748804), (449056116019178, 375208683187027), (2183659827721531, 1824556217496912), (2632715943740709, 2199764900683939), (12714523602684367, 10623615820232668), (28061763149109443, 23446996541149275), (5428634811380806866, 4535893948262042743)]

private def chain_eq_5_12_7 : List (ℕ × ℕ) := [(1, 1), (3, 2), (4, 3), (79, 59), (162, 121), (403, 301), (968, 723), (28475, 21268), (29443, 21991), (116804, 87241), (263051, 196473), (379855, 283714), (1402616, 1047615), (1782471, 1331329), (12097442, 9035589), (23857938095, 17819512837), (357881168867, 267301728144), (381739106962, 285121240981), (739620275829, 552422969125), (1860979658620, 1389967179231), (6322559251689, 4722324506818), (8183538910309, 6112291686049), (14506098161998, 10834616192867), (22689637072307, 16946907878916), (37195735234305, 27781524071783), (1064170223632847, 794829581888840), (1101365958867152, 822611105960623), (6571000017968607, 4907885111691955), (7672365976835759, 5730496217652578), (14243365994804366, 10638381329344533), (50402463961248857, 37645640205686177), (165450757878550937, 123575301946403064), (215853221839799794, 161220942152089241), (597157201558150525, 446017186250581546), (3201639229630552419, 2391306873404996971), (3798796431188702944, 2837324059655578517), (421069246660387876259, 314496953435518633841), (18530845649488255258340, 13840703275222475467521), (18951914896148643134599, 14155200228657994101362), (113290420130231470931335, 84616704418512445974331), (245532755156611584997269, 183388609065682886050024), (604355930443454640925873, 451393922549878218074379), (1454244616043520866849015, 1086176454165439322198782)]

private def chain_eq_5_14_9 : List (ℕ × ℕ) := [(1, 1), (3, 2), (7, 5), (24, 17), (31, 22), (148, 105), (179, 127), (864, 613), (1043, 740), (6079, 4313), (7122, 5053), (13201, 9366), (86328, 61249), (99529, 70615), (185857, 131864), (1400528, 993663), (33798529, 23979776), (35199057, 24973439), (68997586, 48953215), (104196643, 73926654), (173194229, 122879869), (277390872, 196806523), (450585101, 319686392), (727975973, 516492915), (1906537047, 1352672222), (2634513020, 1869165137), (136266701067, 96680094209), (138901214087, 98549259346), (552970343328, 392327872247), (691871557415, 490877131593), (1244841900743, 883205003840), (11895448664102, 8439722166153), (36931187893049, 26202371502299), (233482576022396, 165653951179947), (737378915960237, 523164225042140), (970861491982633, 688818176222087), (2679101899925503, 1900800577486314), (6329065291833639, 4490419331194715), (40653493650927337, 28843316564654604), (209596533546470324, 148707002154467735), (250250027197397661, 177550318719122339), (459846560743867985, 326257320873590074), (1169943148685133631, 830064960466302487), (1629789709429001616, 1156322281339892561), (2799732858114135247, 1986387241806195048), (4429522567543136863, 3142709523146087609), (7229255425657272110, 5129096764952282657), (18888033418857681083, 13400903053050652923), (26117288844514953193, 18529999818002935580), (332295499553037119399, 235760900869085879883), (358412788397552072592, 254290900687088815463), (1049121076348141264583, 744342702243263510809), (9800502475530823453839, 6953375220876460412744), (10849623551878964718422, 7697717923119723923553), (129146361546199435356481, 91628272375193423571827), (139995985098078400074903, 99325990298313147495380), (1669102197625061836180414, 1184214165656638046021007), (15161915763723634925698629, 10757253481208055561684443), (16831017961348696761879043, 11941467646864693607705450), (82485987609118421973214801, 58523124068666829992506243), (99317005570467118735093844, 70464591715531523600211693), (479754009890986896913590177, 340381490930792924393353015), (2018333045134414706389454552, 1431990555438703221173623753), (2498087055025401603303044729, 1772372046369496145566976768), (4516420100159816309692499281, 3204362601808199366740600521), (11530927255345034222688043291, 8181097249985894879048177810), (39109201866194918977756629154, 27747654351765884003885133951), (167967734720124710133714559907, 119171714657049430894588713614), (543012406026569049378900308875, 385262798322914176687651274793), (1253992546773262808891515177657, 889697311302877784269891263200), (1797004952799831858270415486532, 1274960109625791960957542537993), (3050997499573094667161930664189, 2164657420928669745227433801193), (4848002452372926525432346150721, 3439617530554461706184976339186), (22443007309064800768891315267073, 15923127543146516569967339157937), (27291009761437727294323661417794, 19362745073700978276152315497123), (240771085400566619123480606609425, 170825088132754342779185863134921), (5565025973974469967134377613434569, 3948339772127050862197427167600306), (100411238616941026027542277648431667, 71240940986419669862332874879940429), (105976264590915495994676655261866236, 75189280758546720724530302047540735), (736268826162434001995602209219629083, 522376625537699994209514687165184839), (842245090753349497990278864481495319, 597565906296246714934044989212725574), (4105249189175831993956717667145610359, 2912640250722686853945694644016087135), (4947494279929181491946996531627105678, 3510206157018933568879739633228812709), (9052743469105013485903714198772716037, 6422846407741620422825434277244899844), (68316698563664275893272995923036117937, 48470131011210276528657779573943111617), (145686140596433565272449706044844951911, 103363108430162173480140993425131123078), (214002839160097841165722701967881069848, 151833239441372450008798772999074234695), (2071711693037314135763954023755774580543, 1469862263402514223559329950416799235333), (2285714532197411976929676725723655650391, 1621695502843886673568128723415873470028), (164357443479053564497771001550135325758304, 116610242965318468046896469312943815607321), (331000601490304540972471679825994307166999, 234842181433480822767361067349303504684670), (1157359247949967187415186041028118247259301, 821136787265760936348979671360854329661331), (2645719097390238915802843761882230801685601, 1877115755965002695465320410071012164007332), (6448797442730445019020873564792579850630503, 4575368299195766327279620491502878657675995), (15543313982851128953844590891467390502946607, 11027852354356535350024561393076769479359322), (68622053374134960834399237130662141862416931, 48686777716621907727377866063809956575113283), (84165367356986089788243828022129532365363538, 59714630070978443077402427456886726054472605), (1836094767870842846387519625595382321535051229, 1302694009207169212352828842658431203719037988), (3756354903098671782563283079212894175435465996, 2665102648485316867783060112773749133492548581), (9348804574068186411514085784021170672405983221, 6632899306177802947918949068205929470704135150), (13105159477166858194077368863234064847841449217, 9298001954663119815702009180979678604196683731), (61769442482735619187823561236957430063771780089, 43824907124830282210726985792124643887490870074), (74874601959902477381900930100191494911613229306, 53122909079493402026428994973104322491687553805), (211518646402540573951625421437340419886998238701, 150070725283817086263584975738333288870865977684), (286393248362443051333526351537531914798611468007, 203193634363310488290013970711437611362553531489), (784305143127426676618678124512404249484221174715, 556457994010438062843612917161208511595973040662), (1070698391489869727952204476049936164282832642722, 759651628373748551133626887872646122958526572151), (3996400317597035860475291552662212742332719102881, 2835412879131683716244493580779146880471552757115), (5067098709086905588427496028712148906615551745603, 3595064507505432267378120468651793003430079329266), (44533189990292280567895259782359403995257133067705, 31595928939175141855269457329993490907912187391243), (49600288699379186156322755811071552901872684813308, 35190993446680574122647577798645283911342266720509), (4657360039032556593105911550212013823869416820705349, 3304358319480468535261494192604004894662742992398580), (14021680405797048965474057406447113024510123146929355, 9948265951888086179907130155610659967899571243916249), (32700720850626654524054026363106239872889663114564059, 23200890223256640895075754503825324830461885480231078), (210226005509556976109798215585084552261848101834313709, 149153607291427931550361657178562608950670884125302717), (1083830748398411535073045104288529001182130172286132604, 768968926680396298646884040396638369583816306106744663), (2377887502306380046255888424162142554626108446406578917, 1687091460652220528844129737971839348118303496338792043), (3461718250704791581328933528450671555808238618692711521, 2456060387332616827491013778368477717702119802445536706), (5839605753011171627584821952612814110434347065099290438, 4143151847984837356335143516340317065820423298784328749), (9301324003715963208913755481063485666242585683792001959, 6599212235317454183826157294708794783522543101229865455), (61647549775306950881067354838993728107889861167851302192, 43738425259889562459292087284593085766955681906163521479), (70948873779022914089981110320057213774132446851643304151, 50337637495207016643118244579301880550478225007393386934), (132596423554329864971048465159050941882022308019494606343, 94076062755096579102410331863894966317433906913556908413), (866527415105002103916271901274362865066266294968610942209, 614794014025786491257580235762671678455081666488734837412), (999123838659331968887320366433413806948288602988105548552, 708870076780883070359990567626566644772515573402291745825), (12856013479016985730564116298475328548445729530825877524833, 9121234935396383335577467047281471415725268547316235787312), (13855137317676317699451436664908742355394018133813983073385, 9830105012177266405937457614908038060497784120718527533137), (40566288114369621129466989628292813259233765798453843671603, 28781444959750916147452382277097547536720836788753290853586), (176120289775154802217319395178079995392329081327629357759797, 124955884851180930995746986723298228207381131275731690947481), (921167736990143632216063965518692790220879172436600632470588, 653560869215655571126187315893588688573626493167411745590991), (3860791237735729331081575257252851156275845771074031887642149, 2739199361713803215500496250297652982501887103945378673311445), (12503541450197331625460789737277246259048416485658696295397035, 8871158954357065217627676066786547636079287805003547765525326), (16364332687933060956542364994530097415324262256732728183039184, 11610358316070868433128172317084200618581174908948926438836771)]


private lemma cubefree_of_lt_eight {C : ℕ} (hC0 : 0 < C) (hC8 : C < 8) :
    ∀ d : ℕ, d ^ 3 ∣ C → d = 1 := by
  intro d hd
  have hle : d ^ 3 ≤ C := Nat.le_of_dvd hC0 hd
  have : d < 2 := by
    by_contra! h2; have := Nat.pow_le_pow_left h2 3; omega
  have : 0 < d := by by_contra! h0; rw [show d = 0 by omega] at hd; simp at hd; omega
  omega

private lemma cubefree_nine : ∀ d : ℕ, d ^ 3 ∣ 9 → d = 1 := by
  intro d hd
  have hle : d ^ 3 ≤ 9 := Nat.le_of_dvd (by decide) hd
  have hd3 : d ≤ 2 := by
    by_contra! h3
    have : 3 ^ 3 ≤ d ^ 3 := Nat.pow_le_pow_left h3 3
    norm_num at this; omega
  interval_cases d <;> norm_num at hd
  rfl

/-- **Thue Equation 1**: `p^3 - 4 * q^3 = 3` has NO positive integer solutions! -/
theorem no_sol_1_4_3 {p q : ℕ} (hq : 1 ≤ q) : p ^ 3 ≠ 4 * q ^ 3 + 3 := by
  intro heq
  by_cases hq1 : q = 1
  · subst hq1
    have hp2 : p ≤ 2 := by
      by_contra! h3
      have : 3 ^ 3 ≤ p ^ 3 := Nat.pow_le_pow_left h3 3
      norm_num at this; omega
    interval_cases p <;> norm_num at heq
  · have hqle : q ≤ 10 ^ 114 :=
      thue_q_bound_YX (A := 1) (B := 4) (C := 3) (X := 128) (Y := 125) (k := 3) (c3_sq := 3)
        (u := 8) (v := 5) (m := 47) (d := 24) (Qmax := 10 ^ 114) (r_lo := 251 / 100)
        (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
        (by decide) (by decide) (by decide) (by decide) (by norm_num) (by norm_num)
        (Or.inl ⟨by decide, rfl⟩) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
        (by norm_num) (by norm_num) hq (by simpa using heq)
    have hchk : checkChain 1 4 3 0 chain_eq_1_4_3 (10 ^ 114) = true := by decide
    have hq0 := no_sol_of_checkChain (r_lo := 251 / 100) (by decide) (by decide) (by decide)
      (cubefree_of_lt_eight (by decide) (by decide)) (by norm_num) (by norm_num) (by norm_num)
      hchk (by omega) hqle (by simpa using heq)
    omega

/-- **Thue Equation 2**: `p^3 - 6 * q^3 = 5` has the UNIQUE positive integer solution `(467, 257)`! -/
theorem only_sol_1_6_5 {p q : ℕ} (hq : 1 ≤ q) (heq : p ^ 3 = 6 * q ^ 3 + 5) :
    p = 467 ∧ q = 257 := by
  by_cases hq1 : q = 1
  · subst hq1
    have hp3 : p ≤ 3 := by
      by_contra! h4
      have : 4 ^ 3 ≤ p ^ 3 := Nat.pow_le_pow_left h4 3
      norm_num at this; omega
    interval_cases p <;> norm_num at heq
  · have hqle : q ≤ 10 ^ 26 :=
      thue_q_bound_YX (A := 1) (B := 6) (C := 5) (X := 101847563) (Y := 101847558) (k := 5)
        (c3_sq := 27) (u := 467) (v := 257) (m := 23) (d := 16) (Qmax := 10 ^ 26) (r_lo := 33 / 10)
        (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
        (by decide) (by decide) (by decide) (by decide) (by norm_num) (by norm_num)
        (Or.inr rfl) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
        (by norm_num) (by norm_num) hq (by simpa using heq)
    have hchk : checkChain 1 6 5 257 chain_eq_1_6_5 (10 ^ 26) = true := by decide
    have hq257 := no_sol_of_checkChain (r_lo := 33 / 10) (by decide) (by decide) (by decide)
      (cubefree_of_lt_eight (by decide) (by decide)) (by norm_num) (by norm_num) (by norm_num)
      hchk (by omega) hqle (by simpa using heq)
    subst hq257
    refine ⟨?_, rfl⟩
    by_contra hne
    rcases lt_or_gt_of_ne hne with hlt | hgt
    · have : p ^ 3 < 467 ^ 3 := Nat.pow_lt_pow_left hlt (by decide)
      norm_num at heq this; omega
    · have : 467 ^ 3 < p ^ 3 := Nat.pow_lt_pow_left hgt (by decide)
      norm_num at heq this; omega

/-- **Thue Equation 3**: `3 * p^3 - 4 * q^3 = 1` has NO positive integer solutions! -/
theorem no_sol_3_4_1 {p q : ℕ} (hq : 1 ≤ q) : 3 * p ^ 3 ≠ 4 * q ^ 3 + 1 := by
  intro heq
  by_cases hq1 : q = 1
  · subst hq1
    have hp2 : p ≤ 2 := by by_contra! h3; have := Nat.pow_le_pow_left h3 3; omega
    interval_cases p <;> norm_num at heq
  · have hqle : q ≤ 10 ^ 26 :=
      thue_q_bound_XY (A := 3) (B := 4) (C := 1) (X := 101847563) (Y := 101847558) (k := 5)
        (c3_sq := 27) (u := 514) (v := 467) (m := 23) (d := 16) (Qmax := 10 ^ 26) (r_lo := 41 / 50)
        (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
        (by decide) (by decide) (by decide) (by decide) (by norm_num) (by norm_num)
        (Or.inr rfl) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
        (by norm_num) (by norm_num) hq heq
    have hchk : checkChain 3 4 1 0 chain_eq_3_4_1 (10 ^ 26) = true := by decide
    have hq0 := no_sol_of_checkChain (r_lo := 12 / 10) (by decide) (by decide) (by decide)
      (cubefree_of_lt_eight (by decide) (by decide)) (by norm_num) (by norm_num) (by norm_num)
      hchk (by omega) hqle heq
    omega

/-- **Thue Equation 4**: `7 * p^3 - 12 * q^3 = 5` has NO positive integer solutions! -/
theorem no_sol_7_12_5 {p q : ℕ} (hq : 1 ≤ q) : 7 * p ^ 3 ≠ 12 * q ^ 3 + 5 := by
  intro heq
  by_cases hq1 : q = 1
  · subst hq1
    have hp2 : p ≤ 2 := by by_contra! h3; have := Nat.pow_le_pow_left h3 3; omega
    interval_cases p <;> norm_num at heq
  · have hqle : q ≤ 10 ^ 17 :=
      thue_q_bound_YX (A := 7) (B := 12) (C := 5) (X := 126) (Y := 125) (k := 1) (c3_sq := 27)
        (u := 6) (v := 5) (m := 50) (d := 29) (Qmax := 10 ^ 17) (r_lo := 143 / 100)
        (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
        (by decide) (by decide) (by decide) (by decide) (by norm_num) (by norm_num)
        (Or.inr rfl) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
        (by norm_num) (by norm_num) hq heq
    have hchk : checkChain 7 12 5 0 chain_eq_7_12_5 (10 ^ 17) = true := by decide
    have hq0 := no_sol_of_checkChain (r_lo := 143 / 100) (by decide) (by decide) (by decide)
      (cubefree_of_lt_eight (by decide) (by decide)) (by norm_num) (by norm_num) (by norm_num)
      hchk (by omega) hqle heq
    omega

/-- **Thue Equation 5**: `5 * p^3 - 12 * q^3 = 7` has NO positive integer solutions! -/
theorem no_sol_5_12_7 {p q : ℕ} (hq : 1 ≤ q) : 5 * p ^ 3 ≠ 12 * q ^ 3 + 7 := by
  intro heq
  by_cases hq1 : q = 1
  · subst hq1
    have hp2 : p ≤ 2 := by by_contra! h3; have := Nat.pow_le_pow_left h3 3; omega
    interval_cases p <;> norm_num at heq
  · have hqle : q ≤ 10 ^ 24 :=
      thue_q_bound_XY (A := 5) (B := 12) (C := 7) (X := 81) (Y := 80) (k := 1) (c3_sq := 27)
        (u := 4) (v := 3) (m := 56) (d := 31) (Qmax := 10 ^ 24) (r_lo := 11 / 20)
        (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
        (by decide) (by decide) (by decide) (by decide) (by norm_num) (by norm_num)
        (Or.inr rfl) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
        (by norm_num) (by norm_num) hq heq
    have hchk : checkChain 5 12 7 0 chain_eq_5_12_7 (10 ^ 24) = true := by decide
    have hq0 := no_sol_of_checkChain (r_lo := 17 / 10) (by decide) (by decide) (by decide)
      (cubefree_of_lt_eight (by decide) (by decide)) (by norm_num) (by norm_num) (by norm_num)
      hchk (by omega) hqle heq
    omega

/-- **Thue Equation 6**: `5 * p^3 - 14 * q^3 = 9` has NO positive integer solutions! -/
theorem no_sol_5_14_9 {p q : ℕ} (hq : 1 ≤ q) : 5 * p ^ 3 ≠ 14 * q ^ 3 + 9 := by
  intro heq
  by_cases hq1 : q = 1
  · subst hq1
    have hp2 : p ≤ 2 := by by_contra! h3; have := Nat.pow_le_pow_left h3 3; omega
    interval_cases p <;> norm_num at heq
  · have hqle : q ≤ 10 ^ 61 :=
      thue_q_bound_XY (A := 5) (B := 14) (C := 9) (X := 50) (Y := 49) (k := 1) (c3_sq := 27)
        (u := 7) (v := 5) (m := 23) (d := 12) (Qmax := 10 ^ 61) (r_lo := 1 / 2)
        (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
        (by decide) (by decide) (by decide) (by decide) (by norm_num) (by norm_num)
        (Or.inr rfl) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
        (by norm_num) (by norm_num) hq heq
    have hchk : checkChain 5 14 9 0 chain_eq_5_14_9 (10 ^ 61) = true := by decide
    have hq0 := no_sol_of_checkChain (r_lo := 19 / 10) (by decide) (by decide) (by decide)
      cubefree_nine (by norm_num) (by norm_num) (by norm_num)
      hchk (by omega) hqle heq
    omega

/-! ## Section 7: Seven Non-Doubling Cube-Pair Obstructions & Five New `√n`-Primes -/

theorem no_cubes_7_28 {n : ℕ} : ¬(Erdos647Expanded.CubeAt n 7 ∧ Erdos647Expanded.CubeAt n 28) := by
  rintro ⟨⟨p, _, hp⟩, ⟨q, hq, hqeq⟩⟩
  exact no_sol_1_4_3 (p := p) hq.pos (by omega)

theorem no_cubes_15_60 {n : ℕ} : ¬(Erdos647Expanded.CubeAt n 15 ∧ Erdos647Expanded.CubeAt n 60) := by
  rintro ⟨⟨p, _, hp⟩, ⟨q, hq, hqeq⟩⟩
  exact no_sol_1_4_3 (p := p) hq.pos (by omega)

theorem no_cubes_7_42 {n : ℕ} (hn : 10 ^ 22 < n) :
    ¬(Erdos647Expanded.CubeAt n 7 ∧ Erdos647Expanded.CubeAt n 42) := by
  rintro ⟨⟨p, _, hp⟩, ⟨q, hq, hqeq⟩⟩
  obtain ⟨rfl, rfl⟩ := only_sol_1_6_5 (p := p) hq.pos (by omega)
  norm_num at hp; omega

theorem no_cubes_21_28 {n : ℕ} : ¬(Erdos647Expanded.CubeAt n 21 ∧ Erdos647Expanded.CubeAt n 28) := by
  rintro ⟨⟨p, _, hp⟩, ⟨q, hq, hqeq⟩⟩
  exact no_sol_3_4_1 (p := p) hq.pos (by omega)

theorem no_cubes_21_36 {n : ℕ} : ¬(Erdos647Expanded.CubeAt n 21 ∧ Erdos647Expanded.CubeAt n 36) := by
  rintro ⟨⟨p, _, hp⟩, ⟨q, hq, hqeq⟩⟩
  exact no_sol_7_12_5 (p := p) hq.pos (by omega)

theorem no_cubes_15_36 {n : ℕ} : ¬(Erdos647Expanded.CubeAt n 15 ∧ Erdos647Expanded.CubeAt n 36) := by
  rintro ⟨⟨p, _, hp⟩, ⟨q, hq, hqeq⟩⟩
  exact no_sol_5_12_7 (p := p) hq.pos (by omega)

theorem no_cubes_15_42 {n : ℕ} : ¬(Erdos647Expanded.CubeAt n 15 ∧ Erdos647Expanded.CubeAt n 42) := by
  rintro ⟨⟨p, _, hp⟩, ⟨q, hq, hqeq⟩⟩
  exact no_sol_5_14_9 (p := p) hq.pos (by omega)

private lemma simple_prime_extract {n h : ℕ} (hn : 10 ^ 22 < n) (hh : 0 < h) (hle : h ≤ 60)
    (hs : Erdos647Expanded.SimpleAt n h) :
    ∃ p : ℕ, p.Prime ∧ p ∣ n - h ∧ ¬p ^ 2 ∣ n - h ∧ n < 120 * p ^ 2 := by
  rcases hs with ⟨d, p, hd, hp, heq⟩ | ⟨p, q, hp, hq, hpq, heq⟩
  · have hnh : n - h = d * p := by omega
    have hp_big : 10 ^ 17 < p := by
      by_contra! hle'
      have := Nat.mul_le_mul hd hle'
      omega
    have hnd : ¬p ∣ d := fun hpd => by
      have hd0 : 0 < d := by by_contra! h0; rw [show d = 0 by omega, zero_mul] at heq; omega
      have := Nat.le_of_dvd hd0 hpd
      omega
    have hnsq : ¬p ^ 2 ∣ n - h := by
      rw [hnh, pow_two]
      intro hdvd
      exact hnd ((Nat.mul_dvd_mul_iff_right hp.pos).mp hdvd)
    refine ⟨p, hp, hnh ▸ dvd_mul_left p d, hnsq, ?_⟩
    have : d * p ≤ 14406 * p := Nat.mul_le_mul_right p hd
    have : 14406 * p < 100 * p ^ 2 := by nlinarith
    omega
  · have hnh : n - h = h * (p * q) := by omega
    have hq_big : 10 ^ 9 < q := by
      by_contra! hle'
      have hp_le : p ≤ 10 ^ 9 := by omega
      have h1 : p * q ≤ 10 ^ 9 * 10 ^ 9 := Nat.mul_le_mul hp_le hle'
      have h2 : h * (p * q) ≤ 60 * (10 ^ 9 * 10 ^ 9) := Nat.mul_le_mul hle h1
      omega
    have hnqh : ¬q ∣ h := fun hd => by have := Nat.le_of_dvd hh hd; omega
    have hnqp : ¬q ∣ p := fun hd => by have := Nat.le_of_dvd hp.pos hd; omega
    have hnsq : ¬q ^ 2 ∣ n - h := by
      rw [hnh, pow_two, ← mul_assoc]
      intro hdvd
      have hd' : q ∣ h * p := (Nat.mul_dvd_mul_iff_right hq.pos).mp hdvd
      exact (hq.dvd_mul.mp hd').elim hnqh hnqp
    refine ⟨q, hq, hnh ▸ dvd_mul_of_dvd_right (dvd_mul_left q p) h, hnsq, ?_⟩
    have h1 : p * q < q * q := Nat.mul_lt_mul_of_pos_right hpq hq.pos
    have h2 : h * (p * q) ≤ 60 * (q * q) := Nat.mul_le_mul hle h1.le
    have : q * q = q ^ 2 := (pow_two q).symm
    omega

/-- **Headline Theorem (`five_sqrt_primes`)**:
Every Erdős–Selfridge candidate `n > 10^22` has **at least 5 pairwise distinct primes `p`**
dividing `n - h` for `h ∈ {7, 14, 15, 21, 28, 30, 42, 60}` with **multiplicity 1** (`¬p^2 ∣ n - h`)
and `n < 120 * p^2` (improving `Paired.lean`'s 3 new `√n`-primes to **5**)! -/
theorem five_sqrt_primes {n : ℕ} (hn : 10 ^ 22 < n) (hc : Erdos647Mod.Cand n) :
    ∃ P : Finset ℕ, P.card = 5 ∧
      ∀ p ∈ P, p.Prime ∧ ∃ h ∈ ({7, 14, 15, 21, 28, 30, 42, 60} : Finset ℕ),
        p ∣ n - h ∧ ¬p ^ 2 ∣ n - h ∧ n < 120 * p ^ 2 := by
  have hS := fun h (hh : h ∈ Erdos647Expanded.shifts9) => Erdos647Expanded.nine_shapes hn hc hh
  have no_dbl : ∀ h : ℕ, 0 < h → h ≤ 30 →
      ¬(Erdos647Expanded.CubeAt n h ∧ Erdos647Expanded.CubeAt n (2 * h)) := fun h hh hle =>
    Erdos647Expanded.no_paired_odd_powers hn hh (by omega) (by decide : Nat.Prime 3)
      (by decide) (by decide) (by decide)
  -- Triangle `{7, 14, 28}` ⇒ at least 2 of `{7, 14, 28}` are `SimpleAt`!
  have htri1 : ∃ a b : ℕ, a ∈ ({7, 14, 28} : Finset ℕ) ∧ b ∈ ({7, 14, 28} : Finset ℕ) ∧ a ≠ b ∧
      Erdos647Expanded.SimpleAt n a ∧ Erdos647Expanded.SimpleAt n b := by
    rcases hS 7 (by decide) with s7 | c7
    · rcases hS 14 (by decide) with s14 | c14
      · exact ⟨7, 14, by decide, by decide, by decide, s7, s14⟩
      · rcases hS 28 (by decide) with s28 | c28
        · exact ⟨7, 28, by decide, by decide, by decide, s7, s28⟩
        · exact (no_dbl 14 (by decide) (by decide) ⟨c14, c28⟩).elim
    · rcases hS 14 (by decide) with s14 | c14
      · rcases hS 28 (by decide) with s28 | c28
        · exact ⟨14, 28, by decide, by decide, by decide, s14, s28⟩
        · exact (no_cubes_7_28 ⟨c7, c28⟩).elim
      · exact (no_dbl 7 (by decide) (by decide) ⟨c7, c14⟩).elim
  -- Triangle `{15, 30, 60}` ⇒ at least 2 of `{15, 30, 60}` are `SimpleAt`!
  have htri2 : ∃ a b : ℕ, a ∈ ({15, 30, 60} : Finset ℕ) ∧ b ∈ ({15, 30, 60} : Finset ℕ) ∧ a ≠ b ∧
      Erdos647Expanded.SimpleAt n a ∧ Erdos647Expanded.SimpleAt n b := by
    rcases hS 15 (by decide) with s15 | c15
    · rcases hS 30 (by decide) with s30 | c30
      · exact ⟨15, 30, by decide, by decide, by decide, s15, s30⟩
      · rcases hS 60 (by decide) with s60 | c60
        · exact ⟨15, 60, by decide, by decide, by decide, s15, s60⟩
        · exact (no_dbl 30 (by decide) (by decide) ⟨c30, c60⟩).elim
    · rcases hS 30 (by decide) with s30 | c30
      · rcases hS 60 (by decide) with s60 | c60
        · exact ⟨30, 60, by decide, by decide, by decide, s30, s60⟩
        · exact (no_cubes_15_60 ⟨c15, c60⟩).elim
      · exact (no_dbl 15 (by decide) (by decide) ⟨c15, c30⟩).elim
  -- Pair `{21, 42}` ⇒ at least 1 of `{21, 42}` is `SimpleAt`!
  have hpair3 : ∃ a : ℕ, a ∈ ({21, 42} : Finset ℕ) ∧ Erdos647Expanded.SimpleAt n a := by
    rcases hS 21 (by decide) with s21 | c21
    · exact ⟨21, by decide, s21⟩
    · rcases hS 42 (by decide) with s42 | c42
      · exact ⟨42, by decide, s42⟩
      · exact (no_dbl 21 (by decide) (by decide) ⟨c21, c42⟩).elim
  obtain ⟨a1, b1, ha1, hb1, hab1, hs1, hs2⟩ := htri1
  obtain ⟨a2, b2, ha2, hb2, hab2, hs3, hs4⟩ := htri2
  obtain ⟨a3, ha3, hs5⟩ := hpair3
  let H : Finset ℕ := {a1, b1, a2, b2, a3}
  have hdisj : a1 ≠ a2 ∧ a1 ≠ b2 ∧ a1 ≠ a3 ∧ b1 ≠ a2 ∧ b1 ≠ b2 ∧ b1 ≠ a3 ∧ a2 ≠ a3 ∧ b2 ≠ a3 := by
    have hall : ∀ x ∈ ({7, 14, 28} : Finset ℕ), ∀ y ∈ ({15, 30, 60} : Finset ℕ),
        ∀ z ∈ ({21, 42} : Finset ℕ), x ≠ y ∧ x ≠ z ∧ y ≠ z := by decide
    exact ⟨(hall a1 ha1 a2 ha2 a3 ha3).1, (hall a1 ha1 b2 hb2 a3 ha3).1,
      (hall a1 ha1 a2 ha2 a3 ha3).2.1, (hall b1 hb1 a2 ha2 a3 ha3).1,
      (hall b1 hb1 b2 hb2 a3 ha3).1, (hall b1 hb1 a2 ha2 a3 ha3).2.1,
      (hall a1 ha1 a2 ha2 a3 ha3).2.2, (hall a1 ha1 b2 hb2 a3 ha3).2.2⟩
  have hH_card : H.card = 5 := by
    dsimp [H]
    rw [Finset.card_insert_of_notMem (by simp [hab1, hdisj.1, hdisj.2.1, hdisj.2.2.1]),
      Finset.card_insert_of_notMem (by simp [hdisj.2.2.2.1, hdisj.2.2.2.2.1, hdisj.2.2.2.2.2.1]),
      Finset.card_insert_of_notMem (by simp [hab2, hdisj.2.2.2.2.2.2.1]),
      Finset.card_insert_of_notMem (by simp [hdisj.2.2.2.2.2.2.2]),
      Finset.card_singleton]
  have hH_sub : H ⊆ ({7, 14, 15, 21, 28, 30, 42, 60} : Finset ℕ) := by
    intro x hx
    dsimp [H] at hx; simp only [Finset.mem_insert, Finset.mem_singleton] at hx
    have hsub1 : ({7, 14, 28} : Finset ℕ) ⊆ {7, 14, 15, 21, 28, 30, 42, 60} := by decide
    have hsub2 : ({15, 30, 60} : Finset ℕ) ⊆ {7, 14, 15, 21, 28, 30, 42, 60} := by decide
    have hsub3 : ({21, 42} : Finset ℕ) ⊆ {7, 14, 15, 21, 28, 30, 42, 60} := by decide
    rcases hx with rfl | rfl | rfl | rfl | rfl
    · exact hsub1 ha1
    · exact hsub1 hb1
    · exact hsub2 ha2
    · exact hsub2 hb2
    · exact hsub3 ha3
  have hH_ex : ∀ h ∈ H, ∃ p : ℕ, p.Prime ∧ p ∣ n - h ∧ ¬p ^ 2 ∣ n - h ∧ n < 120 * p ^ 2 := by
    intro h hh
    have hbnd : ∀ t ∈ ({7, 14, 15, 21, 28, 30, 42, 60} : Finset ℕ), 0 < t ∧ t ≤ 60 := by decide
    have ⟨hpos, hle⟩ := hbnd h (hH_sub hh)
    dsimp [H] at hh; simp only [Finset.mem_insert, Finset.mem_singleton] at hh
    rcases hh with rfl | rfl | rfl | rfl | rfl
    · exact simple_prime_extract hn hpos hle hs1
    · exact simple_prime_extract hn hpos hle hs2
    · exact simple_prime_extract hn hpos hle hs3
    · exact simple_prime_extract hn hpos hle hs4
    · exact simple_prime_extract hn hpos hle hs5
  let pick : ℕ → ℕ := fun h => if hh : h ∈ H then Classical.choose (hH_ex h hh) else 0
  have hpick_spec : ∀ h ∈ H, (pick h).Prime ∧ pick h ∣ n - h ∧ ¬(pick h) ^ 2 ∣ n - h ∧
      n < 120 * (pick h) ^ 2 := by
    intro h hh; dsimp [pick]; rw [dif_pos hh]; exact Classical.choose_spec (hH_ex h hh)
  refine ⟨H.image pick, ?_, ?_⟩
  · rw [Finset.card_image_of_injOn, hH_card]
    intro h1 hh1 h2 hh2 heq
    obtain ⟨_, hd1, _, hlt1⟩ := hpick_spec h1 hh1
    obtain ⟨_, hd2, _, _⟩ := hpick_spec h2 hh2
    have hbnd : ∀ t ∈ ({7, 14, 15, 21, 28, 30, 42, 60} : Finset ℕ), t ≤ 60 := by decide
    have h1le := hbnd h1 (hH_sub hh1)
    have h2le := hbnd h2 (hH_sub hh2)
    have hp60 : 60 < pick h1 := by
      by_contra! hle; have := Nat.mul_le_mul_left 120 (Nat.pow_le_pow_left hle 2); omega
    by_contra hne
    rcases lt_or_gt_of_ne hne with hlt | hgt
    · have hd := Nat.dvd_sub hd1 (heq ▸ hd2)
      rw [show (n - h1) - (n - h2) = h2 - h1 by omega] at hd
      have := Nat.le_of_dvd (by omega) hd; omega
    · have hd := Nat.dvd_sub (heq ▸ hd2) hd1
      rw [show (n - h2) - (n - h1) = h1 - h2 by omega] at hd
      have := Nat.le_of_dvd (by omega) hd; omega
  · intro p hp
    obtain ⟨h, hh, rfl⟩ := Finset.mem_image.mp hp
    obtain ⟨hpr, hpd, hnsq, hlt⟩ := hpick_spec h hh
    exact ⟨hpr, h, hH_sub hh, hpd, hnsq, hlt⟩

end Erdos647CubicThue

#print axioms Erdos647CubicThue.no_sol_1_4_3
#print axioms Erdos647CubicThue.only_sol_1_6_5
#print axioms Erdos647CubicThue.no_sol_3_4_1
#print axioms Erdos647CubicThue.no_sol_7_12_5
#print axioms Erdos647CubicThue.no_sol_5_12_7
#print axioms Erdos647CubicThue.no_sol_5_14_9
#print axioms Erdos647CubicThue.no_cubes_7_28
#print axioms Erdos647CubicThue.no_cubes_15_60
#print axioms Erdos647CubicThue.no_cubes_7_42
#print axioms Erdos647CubicThue.no_cubes_21_28
#print axioms Erdos647CubicThue.no_cubes_21_36
#print axioms Erdos647CubicThue.no_cubes_15_36
#print axioms Erdos647CubicThue.no_cubes_15_42
#print axioms Erdos647CubicThue.five_sqrt_primes
