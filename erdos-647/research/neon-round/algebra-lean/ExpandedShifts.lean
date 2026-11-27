import Structural

/-!
# Expanded Low-Budget Shifts, Odd-Power Pair Obstructions, Distinct Primes, and Semiprime Gap Bounds

Extends `Paired.lean` from the 6 shifts `{7,14,15,21,30,42}` to all 36 shifts
`B₄ ∪ B₆ ∪ B₈` forced solely by `360360 ∣ n` (for every Erdős–Selfridge candidate `n > 10^22`):
1. `nine_shapes`: `SimpleAt n h ∨ CubeAt n h` for all 9 exact `B₆` shifts `{7,14,15,21,28,30,36,42,60}`.
2. `cube_primes_nine`: `n = h*(q^3+1) → ((q-1)/2).Prime ∧ (q^2+q+1).Prime` for ALL 9 shifts.
3. `no_paired_odd_powers`: `¬(n = h*(p^a+1) ∧ n = 2*h*(q^b+1))` for every odd prime `a` and `b ≥ 1`.
4. `twenty_seven_cube_root_primes`: ≥ 27 distinct primes `p` with `n < 1000 * p^3` (up from 20).
5. `thirty_six_fifth_root_primes`: ≥ 36 distinct primes `p` with `n < 1000 * p^5`.
6. `quadruple_shift_gap` & `pair_7_28_15_60_gap`: sharp `n^(1/4)` semiprime half-gap bound on `(h, 4h)`.
7. `four_square_product_gap` & `doubling_pairs_gap`: unconditional `n^(1/8)` semiprime half-gap bound
   on any 4 shifts whose squarefree parts multiply to a square without pairwise square products.
-/

open Finset ArithmeticFunction

namespace Erdos647Expanded

/-! ## Elementary divisor-count classifications -/

private theorem tau_ge_three {a : ℕ} (ha : 1 < a) (hn : ¬a.Prime) : 3 ≤ sigma 0 a := by
  let p := a.minFac
  have hp : p.Prime := Nat.minFac_prime ha.ne'
  have hpd : p ∣ a := Nat.minFac_dvd a
  have ha0 : a ≠ 0 := by omega
  have hne : p ≠ a := fun h => hn (h ▸ hp)
  have sub : ({1, p, a} : Finset ℕ) ⊆ a.divisors := by
    intro x hx
    simp only [mem_insert, mem_singleton] at hx
    rcases hx with h | h | h <;> subst x <;> simp [Nat.mem_divisors, ha0, hpd]
  have hh := card_le_card sub
  rw [sigma_zero_apply]
  simpa [ha.ne, hp.ne_one.symm, hne] using hh

private theorem tau_eq_two {p : ℕ} (hp : p.Prime) : sigma 0 p = 2 := by
  simpa only [pow_one] using sigma_zero_apply_prime_pow (i := 1) hp

private theorem low_tau_three {w : ℕ} (hw : 0 < w) (hns : ¬IsSquare w) (ht : sigma 0 w ≤ 3) :
    w.Prime := by
  have hw1 : w ≠ 1 := by rintro rfl; exact hns ⟨1, rfl⟩
  by_contra hnp
  let p := w.minFac
  have hp : p.Prime := Nat.minFac_prime hw1
  obtain ⟨a, t, hnt, hfac⟩ := Nat.exists_eq_pow_mul_and_not_dvd hw.ne' p hp.ne_one
  have hcop := (hp.coprime_iff_not_dvd.mpr hnt).pow_left a
  have ha : 0 < a := by
    by_contra! h
    have : a = 0 := by omega
    apply hnt
    have hpd : p ∣ w := Nat.minFac_dvd w
    simpa [hfac, this] using hpd
  rw [hfac, isMultiplicative_sigma.map_mul_of_coprime hcop, sigma_zero_apply_prime_pow hp] at ht
  by_cases hone : t = 1
  · subst t
    simp only [mul_one] at hfac
    rw [show sigma 0 1 = 1 by decide, mul_one] at ht
    have hbound : a ≤ 2 := by omega
    interval_cases a
    · exact hnp (by simpa only [hfac, pow_one] using hp)
    · exact hns ⟨p, by rw [hfac, pow_two]⟩
  · have ht0 : 0 < t := by by_contra! hz; simp [show t = 0 by omega] at hfac; omega
    have ht2 : 2 ≤ sigma 0 t := by
      by_cases hp' : t.Prime
      · exact (tau_eq_two hp').ge
      · exact (by decide : 2 ≤ 3).trans (tau_ge_three (by omega) hp')
    nlinarith only [ht, Nat.mul_le_mul_left (a + 1) ht2, ha]

private theorem low_tau_five {w : ℕ} (hw : 0 < w) (hns : ¬IsSquare w) (ht : sigma 0 w ≤ 5) :
    w.Prime ∨ (∃ p q : ℕ, p.Prime ∧ q.Prime ∧ p < q ∧ w = p * q) ∨
      (∃ p : ℕ, p.Prime ∧ w = p ^ 3) := by
  let p := w.minFac
  have hw1 : w ≠ 1 := by rintro rfl; exact hns ⟨1, rfl⟩
  have hp : p.Prime := Nat.minFac_prime hw1
  obtain ⟨a, t, hnt, hfac⟩ := Nat.exists_eq_pow_mul_and_not_dvd hw.ne' p hp.ne_one
  have hcop := (hp.coprime_iff_not_dvd.mpr hnt).pow_left a
  have ha : 0 < a := by
    by_contra! h
    have : a = 0 := by omega
    apply hnt
    have hpd : p ∣ w := Nat.minFac_dvd w
    simpa [hfac, this] using hpd
  have hτ := ht
  rw [hfac, isMultiplicative_sigma.map_mul_of_coprime hcop, sigma_zero_apply_prime_pow hp] at hτ
  by_cases hone : t = 1
  · subst t
    simp only [mul_one] at hfac
    rw [show sigma 0 1 = 1 by decide, mul_one] at hτ
    have hbound : a ≤ 4 := by omega
    interval_cases a
    · exact Or.inl (by simpa only [hfac, pow_one] using hp)
    · exact (hns ⟨p, by rw [hfac, pow_two]⟩).elim
    · exact Or.inr (Or.inr ⟨p, hp, hfac⟩)
    · exact (hns ⟨p ^ 2, by rw [hfac]; ring⟩).elim
  · have ht0 : 0 < t := by by_contra! hz; simp [show t = 0 by omega] at hfac; omega
    have ht2 : 2 ≤ sigma 0 t := by
      by_cases hp' : t.Prime
      · exact (tau_eq_two hp').ge
      · exact (by decide : 2 ≤ 3).trans (tau_ge_three (by omega) hp')
    have ha1 : a = 1 := by nlinarith only [hτ, Nat.mul_le_mul_left (a + 1) ht2, ha]
    have htprime : t.Prime := by
      by_contra! h
      have hh := tau_ge_three (by omega : 1 < t) h
      rw [ha1] at hτ
      omega
    have hpt : p < t := by
      have hh : p ≤ t := Nat.minFac_le_of_dvd htprime.two_le (hfac ▸ dvd_mul_left t (p ^ a))
      exact lt_of_le_of_ne hh (fun he => hnt (he ▸ dvd_refl p))
    exact Or.inr (Or.inl ⟨p, t, hp, htprime, hpt, by simpa [ha1] using hfac⟩)

private theorem low_tau_seven {w : ℕ} (hw : 0 < w) (hns : ¬IsSquare w) (ht : sigma 0 w ≤ 7) :
    w.Prime ∨
    (∃ p q : ℕ, p.Prime ∧ q.Prime ∧ p < q ∧ w = p * q) ∨
    (∃ p : ℕ, p.Prime ∧ w = p ^ 3) ∨
    (∃ p q : ℕ, p.Prime ∧ q.Prime ∧ p ≠ q ∧ w = p ^ 2 * q) ∨
    (∃ p : ℕ, p.Prime ∧ w = p ^ 5) := by
  let p := w.minFac
  have hw1 : w ≠ 1 := by rintro rfl; exact hns ⟨1, rfl⟩
  have hp : p.Prime := Nat.minFac_prime hw1
  obtain ⟨a, t, hnt, hfac⟩ := Nat.exists_eq_pow_mul_and_not_dvd hw.ne' p hp.ne_one
  have hcop := (hp.coprime_iff_not_dvd.mpr hnt).pow_left a
  have ha : 0 < a := by
    by_contra! h
    have : a = 0 := by omega
    apply hnt
    have hpd : p ∣ w := Nat.minFac_dvd w
    simpa [hfac, this] using hpd
  have hτ := ht
  rw [hfac, isMultiplicative_sigma.map_mul_of_coprime hcop, sigma_zero_apply_prime_pow hp] at hτ
  by_cases hone : t = 1
  · subst t
    simp only [mul_one] at hfac
    rw [show sigma 0 1 = 1 by decide, mul_one] at hτ
    have hbound : a ≤ 6 := by omega
    interval_cases a
    · exact Or.inl (by simpa only [hfac, pow_one] using hp)
    · exact (hns ⟨p, by rw [hfac, pow_two]⟩).elim
    · exact Or.inr (Or.inr (Or.inl ⟨p, hp, hfac⟩))
    · exact (hns ⟨p ^ 2, by rw [hfac]; ring⟩).elim
    · exact Or.inr (Or.inr (Or.inr (Or.inr ⟨p, hp, hfac⟩)))
    · exact (hns ⟨p ^ 3, by rw [hfac]; ring⟩).elim
  · have ht0 : 0 < t := by by_contra! hz; simp [show t = 0 by omega] at hfac; omega
    have ht2 : 2 ≤ sigma 0 t := by
      by_cases hp' : t.Prime
      · exact (tau_eq_two hp').ge
      · exact (by decide : 2 ≤ 3).trans (tau_ge_three (by omega) hp')
    have ha2 : a ≤ 2 := by nlinarith only [hτ, Nat.mul_le_mul_left (a + 1) ht2, ha]
    interval_cases a
    · rw [show (1 : ℕ) + 1 = 2 by rfl] at hτ
      have ht3 : sigma 0 t ≤ 3 := by omega
      by_cases htsq : IsSquare t
      · obtain ⟨q, hqeq⟩ := htsq
        have hq1 : 1 < q := by
          by_contra! hq
          interval_cases q <;> simp at hqeq <;> omega
        have hqp : q.Prime := by
          by_contra! hnp
          let r := q.minFac
          have hr : r.Prime := Nat.minFac_prime (by omega)
          have hrd : r ∣ q := Nat.minFac_dvd q
          have hrne : r ≠ q := fun he => hnp (he ▸ hr)
          have hq0 : q ≠ 0 := by omega
          have hsub : ({1, r, q, r * q, q * q} : Finset ℕ) ⊆ (q * q).divisors := by
            intro x hx
            simp only [mem_insert, mem_singleton] at hx
            rcases hx with hx | hx | hx | hx | hx <;> subst x
            · simp [Nat.mem_divisors, hq0]
            · exact Nat.mem_divisors.mpr ⟨hrd.trans (dvd_mul_left q q), by positivity⟩
            · exact Nat.mem_divisors.mpr ⟨dvd_mul_left q q, by positivity⟩
            · exact Nat.mem_divisors.mpr ⟨mul_dvd_mul_right hrd q, by positivity⟩
            · exact Nat.mem_divisors.mpr ⟨dvd_refl _, by positivity⟩
          have hrlt : r < q := lt_of_le_of_ne (Nat.le_of_dvd (by omega) hrd) hrne
          have hcard := card_le_card hsub
          rw [← hqeq, ← sigma_zero_apply] at hcard
          have h1r : (1 : ℕ) ≠ r := hr.ne_one.symm
          have h1q : (1 : ℕ) ≠ q := by omega
          have h1rq : (1 : ℕ) ≠ r * q := by nlinarith [hr.two_le]
          have h1qq : (1 : ℕ) ≠ q * q := by nlinarith
          have hrq : r ≠ r * q := by nlinarith [hr.two_le]
          have hrqq : r ≠ q * q := by nlinarith [hr.two_le]
          have hqrq : q ≠ r * q := by nlinarith [hr.two_le]
          have hqqq : q ≠ q * q := by nlinarith
          have hrqqq : r * q ≠ q * q := by nlinarith
          have hcard5 : ({1, r, q, r * q, q * q} : Finset ℕ).card = 5 := by
            rw [card_insert_of_notMem (by simp [h1r, h1q, h1rq, h1qq]),
              card_insert_of_notMem (by simp [hrne, hrq, hrqq]),
              card_insert_of_notMem (by simp [hqrq, hqqq]),
              card_insert_of_notMem (by simp [hrqqq]),
              card_singleton]
          rw [hqeq, hcard5] at hcard
          rw [hqeq] at ht3
          omega
        have hqp_ne : q ≠ p := fun he => hnt (by rw [hqeq, he]; exact dvd_mul_left _ _)
        exact Or.inr (Or.inr (Or.inr (Or.inl ⟨q, p, hqp, hp, hqp_ne, by rw [hfac, hqeq]; ring⟩)))
      · have htp : t.Prime := low_tau_three ht0 htsq ht3
        have hpt : p < t := by
          have hh : p ≤ t := Nat.minFac_le_of_dvd htp.two_le (hfac ▸ dvd_mul_left t (p ^ 1))
          exact lt_of_le_of_ne hh (fun he => hnt (he ▸ dvd_refl p))
        exact Or.inr (Or.inl ⟨p, t, hp, htp, hpt, by simpa only [pow_one] using hfac⟩)
    · have htp : t.Prime := by
        by_contra! h
        have hh := tau_ge_three (by omega : 1 < t) h
        omega
      have hpne : p ≠ t := fun he => hnt (he ▸ dvd_refl p)
      exact Or.inr (Or.inr (Or.inr (Or.inl ⟨p, t, hp, htp, hpne, hfac⟩)))

/-! ## Modular non-square obstructions (0, 1, or 2 free primes of 360360) -/

private theorem no_square_one {n h d r j w b0 b1 : ℕ}
    (hm : 360360 ∣ n) (hsplit : n = h + d * r ^ j * w)
    (hb0 : 0 < b0) (hb1 : 0 < b1)
    (hdiv0 : d * b0 ∣ 360360) (hdiv1 : d * b1 ∣ 360360)
    (hd : d ∣ h)
    (hns0 : ∀ a : Fin b0, ¬b0 ∣ a.val ^ 2 + h / d)
    (hns1 : ∀ a : Fin b1, ¬b1 ∣ r * a.val ^ 2 + h / d) :
    ¬IsSquare w := by
  have hd0 : 0 < d := by
    by_contra! hz
    have : d = 0 := by omega
    subst this
    simp at hdiv0
  obtain ⟨h', hh'⟩ := hd
  have hdiv_eq : h / d = h' := by rw [hh', Nat.mul_div_cancel_left _ hd0]
  rintro ⟨v, rfl⟩
  rcases Nat.even_or_odd j with ⟨t, ht⟩ | ⟨t, ht⟩
  · have h0 : d * b0 ∣ d * (r ^ (t + t) * (v * v) + h') := by
      have : h + d * r ^ j * (v * v) = d * (r ^ (t + t) * (v * v) + h') := by
        rw [hh', ht]; ring
      rw [← this, ← hsplit]
      exact hdiv0.trans hm
    have hb0d : b0 ∣ r ^ (t + t) * (v * v) + h' := (Nat.mul_dvd_mul_iff_left hd0).mp h0
    have heq : r ^ (t + t) * (v * v) = (r ^ t * v) ^ 2 := by
      rw [mul_pow, ← pow_mul, mul_comm t 2, two_mul, pow_two v]
    rw [heq] at hb0d
    have hm' := (((Nat.mod_modEq (r ^ t * v) b0).pow 2).add_right h').trans
      (Nat.modEq_zero_iff_dvd.mpr hb0d)
    have := hns0 ⟨(r ^ t * v) % b0, Nat.mod_lt _ hb0⟩
    rw [hdiv_eq] at this
    exact this (Nat.modEq_zero_iff_dvd.mp hm')
  · have h1 : d * b1 ∣ d * (r ^ (2 * t + 1) * (v * v) + h') := by
      have : h + d * r ^ j * (v * v) = d * (r ^ (2 * t + 1) * (v * v) + h') := by
        rw [hh', ht]; ring
      rw [← this, ← hsplit]
      exact hdiv1.trans hm
    have hb1d : b1 ∣ r ^ (2 * t + 1) * (v * v) + h' := (Nat.mul_dvd_mul_iff_left hd0).mp h1
    have heq : r ^ (2 * t + 1) * (v * v) = r * (r ^ t * v) ^ 2 := by
      rw [pow_succ, mul_pow, ← pow_mul, mul_comm t 2, pow_two v]; ring
    rw [heq] at hb1d
    have hm' := ((((Nat.mod_modEq (r ^ t * v) b1).pow 2).mul_left r).add_right h').trans
      (Nat.modEq_zero_iff_dvd.mpr hb1d)
    have := hns1 ⟨(r ^ t * v) % b1, Nat.mod_lt _ hb1⟩
    rw [hdiv_eq] at this
    exact this (Nat.modEq_zero_iff_dvd.mp hm')

private theorem no_square_two {n h d r1 r2 j1 j2 w b00 b10 b01 b11 : ℕ}
    (hm : 360360 ∣ n) (hsplit : n = h + d * r1 ^ j1 * r2 ^ j2 * w)
    (hb00 : 0 < b00) (hb10 : 0 < b10) (hb01 : 0 < b01) (hb11 : 0 < b11)
    (hdiv00 : d * b00 ∣ 360360) (hdiv10 : d * b10 ∣ 360360)
    (hdiv01 : d * b01 ∣ 360360) (hdiv11 : d * b11 ∣ 360360)
    (hd : d ∣ h)
    (hns00 : ∀ a : Fin b00, ¬b00 ∣ a.val ^ 2 + h / d)
    (hns10 : ∀ a : Fin b10, ¬b10 ∣ r1 * a.val ^ 2 + h / d)
    (hns01 : ∀ a : Fin b01, ¬b01 ∣ r2 * a.val ^ 2 + h / d)
    (hns11 : ∀ a : Fin b11, ¬b11 ∣ r1 * r2 * a.val ^ 2 + h / d) :
    ¬IsSquare w := by
  have hd0 : 0 < d := by
    by_contra! hz
    have : d = 0 := by omega
    subst this
    simp at hdiv00
  obtain ⟨h', hh'⟩ := hd
  have hdiv_eq : h / d = h' := by rw [hh', Nat.mul_div_cancel_left _ hd0]
  rintro ⟨v, rfl⟩
  have step {b c : ℕ} (hb : 0 < b) (hdiv : d * b ∣ 360360)
      (hns : ∀ a : Fin b, ¬b ∣ c * a.val ^ 2 + h / d)
      (u : ℕ) (hu : r1 ^ j1 * r2 ^ j2 * (v * v) = c * u ^ 2) : False := by
    have h0 : d * b ∣ d * (c * u ^ 2 + h') := by
      have : h + d * r1 ^ j1 * r2 ^ j2 * (v * v) = d * (c * u ^ 2 + h') := by
        rw [hh', mul_assoc d, mul_assoc d, hu]; ring
      rw [← this, ← hsplit]
      exact hdiv.trans hm
    have hbd : b ∣ c * u ^ 2 + h' := (Nat.mul_dvd_mul_iff_left hd0).mp h0
    have hm' := ((((Nat.mod_modEq u b).pow 2).mul_left c).add_right h').trans
      (Nat.modEq_zero_iff_dvd.mpr hbd)
    have := hns ⟨u % b, Nat.mod_lt _ hb⟩
    rw [hdiv_eq] at this
    exact this (Nat.modEq_zero_iff_dvd.mp hm')
  rcases Nat.even_or_odd j1 with ⟨t1, ht1⟩ | ⟨t1, ht1⟩ <;>
  rcases Nat.even_or_odd j2 with ⟨t2, ht2⟩ | ⟨t2, ht2⟩
  · refine step (c := 1) hb00 hdiv00 (by simpa only [one_mul] using hns00) (r1 ^ t1 * r2 ^ t2 * v) ?_
    rw [ht1, ht2, ← two_mul, ← two_mul, pow_mul, pow_mul, mul_pow, mul_pow, pow_two v]; ring
  · refine step hb01 hdiv01 hns01 (r1 ^ t1 * r2 ^ t2 * v) ?_
    rw [ht1, ht2, ← two_mul, pow_succ, pow_mul, pow_mul, mul_pow, mul_pow, pow_two v]; ring
  · refine step hb10 hdiv10 hns10 (r1 ^ t1 * r2 ^ t2 * v) ?_
    rw [ht1, ht2, ← two_mul, pow_succ, pow_mul, pow_mul, mul_pow, mul_pow, pow_two v]; ring
  · refine step hb11 hdiv11 hns11 (r1 ^ t1 * r2 ^ t2 * v) ?_
    rw [ht1, ht2, pow_succ, pow_succ, pow_mul, pow_mul, mul_pow, mul_pow, pow_two v]; ring

private theorem coprime_of_rad {s rad u h' : ℕ} (hradu : rad ∣ u + h')
    (hcop_h' : s.Coprime h')
    (hrad : ∀ p : Fin 14, p.val.Prime → p.val ∣ s → p.val ∣ rad)
    (hs13 : ∀ p : ℕ, p.Prime → p ∣ s → p ≤ 13) :
    s.Coprime u := by
  apply Nat.coprime_of_dvd
  intro p hp hps hpu
  have hple := hs13 p hp hps
  have hpr : p ∣ rad := hrad ⟨p, by omega⟩ hp hps
  have hph' : p ∣ h' := (Nat.dvd_add_right hpu).mp (hpr.trans hradu)
  exact hp.not_dvd_one (hcop_h'.gcd_eq_one ▸ Nat.dvd_gcd hps hph')

/-! ## All 9 exact `B₆` shifts `{7,14,15,21,28,30,36,42,60}` -/

def SimpleAt (n h : ℕ) : Prop :=
  (∃ d p : ℕ, d ≤ 14406 ∧ p.Prime ∧ n = h + d * p) ∨
    (∃ p q : ℕ, p.Prime ∧ q.Prime ∧ p < q ∧ n = h + h * (p * q))

def CubeAt (n h : ℕ) : Prop := ∃ p : ℕ, p.Prime ∧ n = h * (p ^ 3 + 1)

def shifts9 : Finset ℕ := {7, 14, 15, 21, 28, 30, 36, 42, 60}

private theorem shapes_pow_rad {n s rad r e b0 b1 : ℕ} (hn : 10 ^ 22 < n) (hcand : Erdos647Mod.Cand n)
    (hs : 0 < s) (hr : r.Prime) (_he : 0 < e) (hcop : s.Coprime r)
    (hb0 : 0 < b0) (hb1 : 0 < b1)
    (hraddiv : rad * (s * r ^ e) ∣ 360360)
    (hrad_spec : ∀ p : Fin 14, p.val.Prime → p.val ∣ s → p.val ∣ rad)
    (hs_small : s ≤ 13)
    (hdiv0 : s * r ^ e * b0 ∣ 360360) (hdiv1 : s * r ^ e * b1 ∣ 360360)
    (hns0 : ∀ a : Fin b0, ¬b0 ∣ a.val ^ 2 + 1)
    (hns1 : ∀ a : Fin b1, ¬b1 ∣ r * a.val ^ 2 + 1)
    (hsmall : s * r ^ e ≤ 60)
    (hbudget : s * r ^ e + 2 < 6 * (e + 1) * sigma 0 s)
    (hforce4 : s * r ^ e + 2 < 4 * (e + 2) * sigma 0 s)
    (hcap : ∀ j : Fin 62, 2 * (j.val + e + 1) * sigma 0 s ≤ s * r ^ e + 2 →
      s * r ^ (j.val + e) ≤ 14406) :
    SimpleAt n (s * r ^ e) ∨ CubeAt n (s * r ^ e) := by
  let h := s * r ^ e
  have hh : 0 < h := Nat.mul_pos hs (pow_pos hr.pos e)
  have hm := Erdos647Mod.mod360360_of_cand (by omega) hcand
  have hhn : h ∣ n := (dvd_mul_left h rad).trans (hraddiv.trans hm)
  obtain ⟨x, hx⟩ := hhn
  have hxl : 1 < x := by
    by_contra! hle
    have := Nat.mul_le_mul_left h hle
    dsimp [h] at hx this
    omega
  let u := x - 1
  have hu : 0 < u := by dsimp [u]; omega
  have hxu : u + 1 = x := by dsimp [u]; omega
  have hradu : rad ∣ u + 1 := by
    have hd := hraddiv.trans hm
    rw [hx, mul_comm rad h] at hd
    rw [hxu]
    exact (Nat.mul_dvd_mul_iff_left hh).mp hd
  have hsuC : s.Coprime u := coprime_of_rad hradu (Nat.coprime_one_right s) hrad_spec
    (fun p _ hps => (Nat.le_of_dvd hs hps).trans hs_small)
  obtain ⟨j, w, hnr, hw⟩ := Nat.exists_eq_pow_mul_and_not_dvd hu.ne' r hr.ne_one
  have hw0 : 0 < w := by by_contra! hz; simp [show w = 0 by omega] at hw; omega
  have hsplit : n = h + h * r ^ j * w := by rw [hx, ← hxu, hw]; dsimp [h]; ring
  have hnw : ¬IsSquare w := no_square_one hm hsplit hb0 hb1 hdiv0 hdiv1 (dvd_refl h)
    (by simpa only [Nat.div_self hh] using hns0)
    (by simpa only [Nat.div_self hh] using hns1)
  have hsw : s.Coprime w := hsuC.coprime_dvd_right (show w ∣ u by rw [hw]; exact dvd_mul_left _ _)
  have hrt : (r ^ (j + e)).Coprime w := (hr.coprime_iff_not_dvd.mpr hnr).pow_left (j + e)
  have hsplit' : n = h + (s * r ^ (j + e)) * w := by
    rw [hsplit]; dsimp [h]; rw [pow_add]; ring
  have hcount := Erdos647Mod.cand_budget hcand hh (show h ≤ n by omega)
  rw [hsplit', Nat.add_sub_cancel_left,
    isMultiplicative_sigma.map_mul_of_coprime (hsw.mul_left hrt),
    isMultiplicative_sigma.map_mul_of_coprime (hcop.pow_right (j + e)),
    sigma_zero_apply_prime_pow hr] at hcount
  have hsτ : 0 < sigma 0 s := by
    rw [sigma_zero_apply]; exact card_pos.mpr ⟨1, Nat.one_mem_divisors.mpr hs.ne'⟩
  have ht : sigma 0 w ≤ 5 := by
    by_contra! hbad
    have h1 := Nat.mul_le_mul_left (sigma 0 s) (show e + 1 ≤ j + e + 1 by omega)
    have h2 := Nat.mul_le_mul h1 hbad
    dsimp only [h] at hcount
    nlinarith only [h2, hbudget, hcount]
  have forceZero (hfour : 4 ≤ sigma 0 w) : j = 0 := by
    by_contra! hj
    have h1 := Nat.mul_le_mul_left (sigma 0 s) (show e + 2 ≤ j + e + 1 by omega)
    have h2 := Nat.mul_le_mul h1 hfour
    dsimp only [h] at hcount
    nlinarith only [h2, hforce4, hcount]
  rcases low_tau_five hw0 hnw ht with hprime | ⟨p, q, hp', hq', hpq, hw'⟩ | ⟨p, hp', hw'⟩
  · rw [tau_eq_two hprime] at hcount
    have hj : j < 62 := by
      have hh' := Nat.mul_le_mul_right (j + e + 1) hsτ
      dsimp only [h] at hcount
      nlinarith only [hh', hcount, hsmall]
    exact Or.inl (Or.inl ⟨_, w,
      hcap ⟨j, hj⟩ (by dsimp [h] at hcount; nlinarith only [hcount]), hprime, hsplit'⟩)
  · have h4 : sigma 0 w = 4 := by
      rw [hw', isMultiplicative_sigma.map_mul_of_coprime ((Nat.coprime_primes hp' hq').mpr hpq.ne),
        tau_eq_two hp', tau_eq_two hq']
      decide
    have hz := forceZero h4.ge
    rw [hz, zero_add, hw'] at hsplit'
    exact Or.inl (Or.inr ⟨p, q, hp', hq', hpq, by simpa [h] using hsplit'⟩)
  · have h4 : sigma 0 w = 4 := by rw [hw', sigma_zero_apply_prime_pow hp']
    have hz := forceZero h4.ge
    rw [hz, zero_add, hw'] at hsplit'
    exact Or.inr ⟨p, hp', by dsimp [h] at hsplit' ⊢; nlinarith only [hsplit']⟩

theorem nine_shapes {n h : ℕ} (hn : 10 ^ 22 < n) (hc : Erdos647Mod.Cand n) (hh : h ∈ shifts9) :
    SimpleAt n h ∨ CubeAt n h := by
  simp only [shifts9, mem_insert, mem_singleton] at hh
  rcases hh with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl
  · exact shapes_pow_rad (s:=1) (rad:=1) (r:=7) (e:=1) (b0:=8) (b1:=9) hn hc (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact shapes_pow_rad (s:=2) (rad:=2) (r:=7) (e:=1) (b0:=4) (b1:=9) hn hc (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact shapes_pow_rad (s:=3) (rad:=3) (r:=5) (e:=1) (b0:=8) (b1:=8) hn hc (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact shapes_pow_rad (s:=3) (rad:=3) (r:=7) (e:=1) (b0:=8) (b1:=3) hn hc (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact shapes_pow_rad (s:=4) (rad:=2) (r:=7) (e:=1) (b0:=9) (b1:=9) hn hc (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact shapes_pow_rad (s:=6) (rad:=6) (r:=5) (e:=1) (b0:=4) (b1:=4) hn hc (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact shapes_pow_rad (s:=4) (rad:=2) (r:=3) (e:=2) (b0:=7) (b1:=5) hn hc (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact shapes_pow_rad (s:=6) (rad:=6) (r:=7) (e:=1) (b0:=4) (b1:=3) hn hc (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact shapes_pow_rad (s:=12) (rad:=6) (r:=5) (e:=1) (b0:=3) (b1:=11) hn hc (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)

/-! ## Generalized `cube_primes` for all 5 shifts `{7,14,15,21,30}` whose double lies in `B₆` -/

private theorem not_sq_quad (q : ℕ) (hq : 0 < q) : ¬IsSquare (q ^ 2 + q + 1) := by
  rintro ⟨m, hm⟩
  have h1 : q * q < m * m := by nlinarith
  have h2 : m * m < (q + 1) * (q + 1) := by nlinarith
  have hqm : q < m := by nlinarith
  have hmq : m < q + 1 := by nlinarith
  omega

private theorem half_pred_not_sq_mod11 {q : ℕ} (hq : q.Prime) (hq11 : 11 ∣ q ^ 3 + 1) :
    ¬IsSquare ((q - 1) / 2) := by
  have hqmod : q % 11 = 10 := by
    have hlt : q % 11 < 11 := Nat.mod_lt q (by decide)
    have h3 : (q % 11) ^ 3 % 11 = 10 := by
      have hm := (Nat.mod_modEq q 11).pow 3
      have hz : (q ^ 3 + 1) % 11 = 0 := Nat.mod_eq_zero_of_dvd hq11
      change (q % 11) ^ 3 % 11 = q ^ 3 % 11 at hm
      omega
    interval_cases h : q % 11 <;> norm_num at h3
    rfl
  have hq2 : 2 < q := by
    by_contra! h
    have := hq.two_le
    interval_cases q; norm_num at hq11
  obtain ⟨a, ha⟩ := hq.odd_of_ne_two (by omega)
  have hdiv : (q - 1) / 2 = a := by omega
  rw [hdiv]
  have hamod : a % 11 = 10 := by omega
  rintro ⟨m, hm⟩
  have hm11 : (m % 11) ^ 2 % 11 = 10 := by
    have h1 := (Nat.mod_modEq m 11).pow 2
    change (m % 11) ^ 2 % 11 = m ^ 2 % 11 at h1
    rw [pow_two m, ← hm] at h1
    omega
  have hmlt : m % 11 < 11 := Nat.mod_lt m (by decide)
  interval_cases h : m % 11 <;> norm_num at hm11

/-- At EVERY shift `h ∈ {7,14,15,21,30}` (extending `Paired.lean`'s `{7,15,21}` to all 5 shifts
whose double lies in `B₆`), a cubic branch `n = h*(q^3+1)` forces BOTH `(q-1)/2` and `q^2+q+1` prime. -/
theorem cube_primes_five {n h q : ℕ} (hn : 10 ^ 22 < n) (hc : Erdos647Mod.Cand n)
    (hh : h ∈ ({7, 14, 15, 21, 30} : Finset ℕ)) (hq : q.Prime) (he : n = h * (q ^ 3 + 1)) :
    ((q - 1) / 2).Prime ∧ (q ^ 2 + q + 1).Prime := by
  have hinfo : ∀ t ∈ ({7, 14, 15, 21, 30} : Finset ℕ),
      0 < t ∧ t ≤ 30 ∧ ¬11 ∣ t ∧ 2 * t ∣ 360360 ∧ 2 * t + 2 < 8 * sigma 0 (2 * t) ∧
      (∀ p : Fin 14, p.val.Prime → p.val ∣ 2 * t → 2 * t + 2 < 4 * sigma 0 (2 * t * p.val)) := by
    decide
  obtain ⟨ht0, htle, hnd11, h2div, hbud8, _⟩ := hinfo h hh
  have hm := Erdos647Mod.mod360360_of_cand (by omega) hc
  have h11n : 11 ∣ n := (show 11 ∣ 360360 by decide).trans hm
  rw [he] at h11n
  have h11q : 11 ∣ q ^ 3 + 1 := (Nat.prime_eleven.dvd_mul.mp h11n).resolve_left hnd11
  have hqbig : 50000 < q := by
    by_contra! hle
    have := Nat.mul_le_mul htle (Nat.add_le_add_right (Nat.pow_le_pow_left hle 3) 1)
    omega
  obtain ⟨a, ha⟩ := hq.odd_of_ne_two (by omega)
  let b := q ^ 2 + q + 1
  have ha_eq : (q - 1) / 2 = a := by omega
  have ha1 : 1 < a := by omega
  have hb1 : 1 < b := by dsimp [b]; omega
  have hab_eq : n - 2 * h = 2 * h * (a * b) := by
    have : n = 2 * h + 2 * h * (a * b) := by rw [he, ha]; dsimp [b]; rw [ha]; ring
    omega
  have hcount := Erdos647Mod.cand_budget hc (by omega : 1 ≤ 2 * h) (by omega : 2 * h ≤ n)
  rw [hab_eq] at hcount
  have hcop_2h_ab : (2 * h).Coprime (a * b) := by
    by_contra hnc
    obtain ⟨p, hp, hp2h, hpab⟩ := Nat.Prime.not_coprime_iff_dvd.mp hnc
    have hple : p ≤ 13 := by
      have hdiv360 : p ∣ 360360 := hp2h.trans h2div
      have hprimes : ∀ x : Fin 121, x.val.Prime → x.val ∣ 360360 → x.val ≤ 13 := by decide
      exact hprimes ⟨p, by have := Nat.le_of_dvd (by omega) hp2h; omega⟩ hp hdiv360
    have hbud4 := (hinfo h hh).2.2.2.2.2 ⟨p, by omega⟩ hp hp2h
    change 2 * h + 2 < 4 * sigma 0 (2 * h * p) at hbud4
    have h2hp_pos : 0 < 2 * h * p := Nat.mul_pos (by omega) hp.pos
    have h2hp_le : 2 * h * p ≤ 1560 := by nlinarith
    have hgt : ∀ u v : ℕ, 1560 < u → 1560 < v → a * b = p * (u * v) → ¬v ∣ 2 * h * p * u → False := by
      intro u v hu hv heq hnd
      have h1 := Erdos647Mod.two_mul_tau_le (2 * h * p) u h2hp_pos (by omega)
      have hprod : 2 * h * (a * b) = (2 * h * p * u) * v := by rw [heq]; ring
      have hpos_all : 2 * h * p * u * v ≠ 0 := by
        have : 0 < 2 * h * p * u * v := Nat.mul_pos (Nat.mul_pos h2hp_pos (by omega)) (by omega)
        omega
      have h2 : 2 * sigma 0 (2 * h * p * u) ≤ sigma 0 (2 * h * (a * b)) := by
        rw [hprod]
        simp only [sigma_zero_apply]
        let A := (2 * h * p * u).divisors
        let B := A.image (v * ·)
        have hdisj : Disjoint A B := by
          rw [Finset.disjoint_left]
          intro x hx hx'
          obtain ⟨y, _, rfl⟩ := Finset.mem_image.mp hx'
          exact hnd ((dvd_mul_right v y).trans (Nat.mem_divisors.mp hx).1)
        have hsub : A ∪ B ⊆ (2 * h * p * u * v).divisors := by
          intro x hx
          rcases Finset.mem_union.mp hx with h' | h'
          · exact Nat.mem_divisors.mpr ⟨(Nat.mem_divisors.mp h').1.trans (dvd_mul_right _ _), hpos_all⟩
          · obtain ⟨y, hy, rfl⟩ := Finset.mem_image.mp h'
            exact Nat.mem_divisors.mpr
              ⟨by rw [mul_comm _ v]; exact mul_dvd_mul_left v (Nat.mem_divisors.mp hy).1, hpos_all⟩
        have hcard : B.card = A.card :=
          Finset.card_image_of_injective _ (mul_right_injective₀ (by omega))
        have hle := Finset.card_le_card hsub
        rw [Finset.card_union_of_disjoint hdisj, hcard] at hle
        dsimp [A] at hle
        omega
      omega
    rcases hp.dvd_mul.mp hpab with hpa | hpb
    · obtain ⟨u, hu⟩ := hpa
      have hu_big : 1560 < u := by nlinarith
      have hb_big : 1560 < b := by dsimp [b]; nlinarith
      have hnd : ¬b ∣ 2 * h * p * u := by
        intro hd
        have hle := Nat.le_of_dvd (Nat.mul_pos h2hp_pos (by omega)) hd
        have : u ≤ a := by nlinarith [hp.two_le]
        dsimp [b] at hle
        nlinarith
      exact hgt u b hu_big hb_big (by rw [hu]; ring) hnd
    · obtain ⟨v, hv⟩ := hpb
      have hv_big : 1560 < v := by dsimp [b] at hv; nlinarith
      have ha_big : 1560 < a := by omega
      have hnd : ¬v ∣ 2 * h * p * a := by
        intro hd
        have hle := Nat.le_of_dvd (Nat.mul_pos h2hp_pos (by omega)) hd
        dsimp [b] at hv
        nlinarith
      exact hgt a v ha_big hv_big (by rw [hv]; ring) hnd
  have hcop_ab : a.Coprime b := by
    apply Nat.coprime_of_dvd
    intro r hr hra hrb
    have hrm : Nat.ModEq r q 1 := by
      rw [ha]
      simpa only [zero_add] using ((dvd_mul_of_dvd_right hra 2).modEq_zero_nat.add_right 1)
    have hr3 : r ∣ 3 := Nat.modEq_zero_iff_dvd.mp
      ((((hrm.pow 2).add hrm).add_right 1).symm.trans hrb.modEq_zero_nat)
    have hr_eq : r = 3 := (Nat.prime_dvd_prime_iff_eq hr Nat.prime_three).mp hr3
    subst r
    have h3n : 3 ∣ n := (show 3 ∣ 360360 by decide).trans hm
    rw [he] at h3n
    have h3q : ¬3 ∣ q ^ 3 + 1 := by
      have hq1 : q % 3 = 1 := by omega
      have hq3 : (q ^ 3 + 1) % 3 = 2 := by
        have hm3 := (Nat.mod_modEq q 3).pow 3
        change (q % 3) ^ 3 % 3 = q ^ 3 % 3 at hm3
        rw [hq1] at hm3
        omega
      omega
    have h3h : 3 ∣ h := (Nat.prime_three.dvd_mul.mp h3n).resolve_right h3q
    exact Nat.prime_three.not_dvd_one
      (hcop_2h_ab.gcd_eq_one ▸ Nat.dvd_gcd (dvd_mul_of_dvd_right h3h 2) (dvd_mul_of_dvd_left hra b))
  rw [isMultiplicative_sigma.map_mul_of_coprime hcop_2h_ab,
    isMultiplicative_sigma.map_mul_of_coprime hcop_ab] at hcount
  have hprod_le : sigma 0 a * sigma 0 b ≤ 7 := by
    by_contra! h8
    have h1 := Nat.mul_le_mul_left (sigma 0 (2 * h)) h8
    nlinarith only [h1, hbud8, hcount]
  have hns_a : ¬IsSquare a := ha_eq ▸ half_pred_not_sq_mod11 hq h11q
  have hns_b : ¬IsSquare b := not_sq_quad q hq.pos
  have ha2 : 2 ≤ sigma 0 a := by
    by_cases hp : a.Prime
    · exact (tau_eq_two hp).ge
    · exact (by decide : 2 ≤ 3).trans (tau_ge_three ha1 hp)
  have hb2 : 2 ≤ sigma 0 b := by
    by_cases hp : b.Prime
    · exact (tau_eq_two hp).ge
    · exact (by decide : 2 ≤ 3).trans (tau_ge_three hb1 hp)
  have ha3 : sigma 0 a ≤ 3 := by nlinarith
  have hb3 : sigma 0 b ≤ 3 := by nlinarith
  exact ⟨ha_eq ▸ low_tau_three (by omega) hns_a ha3, low_tau_three (by omega) hns_b hb3⟩

/-! ## Generalized Odd-Power Doubling Obstruction -/

theorem odd_powers_do_not_double {p q a b : ℕ} (hp : p.Prime) (hq : q.Prime) (ha : a.Prime)
    (ha_odd : a ≠ 2) (hpa : a < p) (hqa : a < q) (heq : p ^ a + 1 = 2 * (q ^ b + 1)) : False := by
  have hp2 : p ≠ 2 := by have := ha.two_le; omega
  obtain ⟨u, hu⟩ := hp.odd_of_ne_two hp2
  have hu1 : 1 < u := by have := ha.two_le; omega
  let S := ∑ i ∈ range a, p ^ i
  have hgeom : (p - 1) * S = p ^ a - 1 := by
    have h2 : S * (p - 1) + 1 = p ^ a := by
      have hstep : ∀ k : ℕ, (∑ i ∈ range k, p ^ i) * p + 1 = (∑ i ∈ range k, p ^ i) + p ^ k := by
        intro k
        induction k with
        | zero => simp
        | succ k ih =>
          rw [Finset.sum_range_succ, add_mul, pow_succ]
          linarith
      have h1 := hstep a
      have hsub : S * (p - 1) + S = S * p := by
        rw [Nat.mul_sub_left_distrib, mul_one, Nat.sub_add_cancel (Nat.le_mul_of_pos_right S hp.pos)]
      dsimp [S] at hsub ⊢
      omega
    rw [mul_comm]
    omega
  have hS1 : 1 < S := by
    have ha2 : 2 ≤ a := ha.two_le
    have hsub : ({0, 1} : Finset ℕ) ⊆ range a := by
      intro x hx; simp only [mem_insert, mem_singleton] at hx
      rcases hx with rfl | rfl <;> exact mem_range.mpr (by omega)
    have hle := Finset.sum_le_sum_of_subset (f := fun i => p ^ i) hsub
    simp only [Finset.sum_pair (by decide : (0 : ℕ) ≠ 1), pow_zero, pow_one] at hle
    have := hp.two_le
    omega
  have hfac : u * S = q ^ b := by
    have hpa1 : 1 ≤ p ^ a := Nat.one_le_pow a p hp.pos
    have h2u : p - 1 = 2 * u := by omega
    have h2fac : 2 * (u * S) = 2 * q ^ b := by
      calc 2 * (u * S) = (p - 1) * S := by rw [h2u]; ring
        _ = p ^ a - 1 := hgeom
        _ = 2 * q ^ b := by omega
    omega
  have prime_dvd {d : ℕ} (hd : 1 < d) (hdiv : d ∣ q ^ b) : q ∣ d := by
    obtain ⟨i, _, rfl⟩ := (Nat.dvd_prime_pow hq).mp hdiv
    apply dvd_pow_self
    rintro rfl
    simp at hd
  have hqu := prime_dvd hu1 (hfac ▸ dvd_mul_right u S)
  have hqS := prime_dvd hS1 (hfac ▸ dvd_mul_left S u)
  have hpmod : Nat.ModEq q p 1 := by
    rw [hu]
    simpa only [zero_add] using ((dvd_mul_of_dvd_right hqu 2).modEq_zero_nat.add_right 1)
  have hSmod : Nat.ModEq q S a := by
    have hsum : ∀ k, Nat.ModEq q (∑ i ∈ range k, p ^ i) (∑ _i ∈ range k, 1) := by
      intro k
      induction k with
      | zero => simp [Nat.ModEq]
      | succ k ih =>
        rw [Finset.sum_range_succ, Finset.sum_range_succ]
        exact ih.add (by simpa only [one_pow] using hpmod.pow k)
    simpa [S] using hsum a
  have hqa_dvd : q ∣ a := Nat.modEq_zero_iff_dvd.mp (hSmod.symm.trans hqS.modEq_zero_nat)
  have := Nat.le_of_dvd ha.pos hqa_dvd
  omega

theorem no_paired_odd_powers {n h a b : ℕ} (hn : 10 ^ 22 < n) (hh : 0 < h) (hle : h ≤ 120)
    (ha : a.Prime) (ha_odd : a ≠ 2) (ha5 : a ≤ 5) (hb5 : b ≤ 5) :
    ¬((∃ p : ℕ, p.Prime ∧ n = h * (p ^ a + 1)) ∧ (∃ q : ℕ, q.Prime ∧ n = 2 * h * (q ^ b + 1))) := by
  rintro ⟨⟨p, hp, he⟩, ⟨q, hq, he'⟩⟩
  have hbig {c v e : ℕ} (hv : n = c * (v ^ e + 1)) (hc : c ≤ 240) (he5 : e ≤ 5) : 5 < v := by
    by_contra! h
    have h1 : v ^ e ≤ 5 ^ 5 := by
      rcases eq_or_ne v 0 with rfl | hv0
      · cases e <;> norm_num
      · exact (Nat.pow_le_pow_left h e).trans (Nat.pow_le_pow_right (by decide : 0 < 5) he5)
    have := Nat.mul_le_mul hc (Nat.add_le_add_right h1 1)
    omega
  have hd : h * (p ^ a + 1) = h * (2 * (q ^ b + 1)) := by rw [← he, he']; ring
  exact odd_powers_do_not_double hp hq ha ha_odd
    (lt_of_le_of_lt ha5 (hbig he (by omega) ha5))
    (lt_of_le_of_lt ha5 (hbig he' (by omega) hb5))
    (Nat.eq_of_mul_eq_mul_left hh hd)

/-! ## All 36 shifts `B₄ ∪ B₆ ∪ B₈`: 27 distinct primes ≥ c n^{1/3} and 36 ≥ c n^{1/5} -/

/-- Helper extracting a prime factor `p ∣ n - h` from `n - h = D * w` with `σ₀(w) ≤ 7`, `¬IsSquare w`,
and explicit caps on `D`. Gives EITHER `n < 2000 * p^3` OR `n = h + D * p^5` with `D ≤ 240`. -/
private theorem prime_from_cofactor {n h D w : ℕ} (hn : 10 ^ 22 < n) (hh : h ≤ 120)
    (hsplit : n - h = D * w) (hw0 : 0 < w) (hnw : ¬IsSquare w) (ht : sigma 0 w ≤ 7)
    (hD2 : D ≤ 10 ^ 7)
    (hD4 : 4 ≤ sigma 0 w → D ≤ 1200)
    (hD6 : 6 ≤ sigma 0 w → D ≤ 240) :
    (∃ p : ℕ, p.Prime ∧ p ∣ n - h ∧ n < 2000 * p ^ 3) ∨
    (∃ p : ℕ, p.Prime ∧ p ∣ n - h ∧ n = h + D * p ^ 5 ∧ D ≤ 240) := by
  have h1 : 10 ^ 22 - 120 < D * w := by omega
  rcases low_tau_seven hw0 hnw ht with
    hp | ⟨p, q, hp, hq, hpq, hw'⟩ | ⟨p, hp, hw'⟩ | ⟨p, q, hp, hq, hne, hw'⟩ | ⟨p, hp, hw'⟩
  · left
    refine ⟨w, hp, hsplit ▸ dvd_mul_left w D, ?_⟩
    have hw_big : 10 ^ 14 < w := by
      by_contra! hle
      have := Nat.mul_le_mul hD2 hle
      omega
    have hmul : D * w ≤ 10 ^ 7 * w := Nat.mul_le_mul_right w hD2
    have hlt : 10 ^ 7 * w < 1000 * w ^ 3 := by
      have hw2 : 10 ^ 7 < 1000 * (w * w) := by nlinarith
      calc 10 ^ 7 * w < (1000 * (w * w)) * w := Nat.mul_lt_mul_of_pos_right hw2 hw0
        _ = 1000 * w ^ 3 := by ring
    omega
  · left
    have h4 : sigma 0 w = 4 := by
      rw [hw', isMultiplicative_sigma.map_mul_of_coprime ((Nat.coprime_primes hp hq).mpr hpq.ne),
        tau_eq_two hp, tau_eq_two hq]
      decide
    have hDl := hD4 h4.ge
    refine ⟨q, hq, hsplit ▸ hw' ▸ dvd_mul_of_dvd_right (dvd_mul_left q p) D, ?_⟩
    have hq_big : 10 ^ 9 < q := by
      by_contra! hle
      have : p * q ≤ 10 ^ 9 * 10 ^ 9 := Nat.mul_le_mul (by omega) hle
      have : D * (p * q) ≤ 1200 * (10 ^ 9 * 10 ^ 9) := Nat.mul_le_mul hDl this
      rw [hw'] at h1; omega
    have hmul : D * (p * q) ≤ 1200 * q ^ 2 := by
      have : p * q ≤ q * q := Nat.mul_le_mul_right q hpq.le
      rw [pow_two]; exact Nat.mul_le_mul hDl this
    have : 1200 * q ^ 2 < 1000 * q ^ 3 := by
      rw [show q ^ 3 = q ^ 2 * q by ring]; nlinarith [pow_pos hq.pos 2]
    rw [hw'] at hsplit; omega
  · left
    have h4 : sigma 0 w = 4 := by rw [hw', sigma_zero_apply_prime_pow hp]
    have hDl := hD4 h4.ge
    refine ⟨p, hp, hsplit ▸ hw' ▸ dvd_mul_of_dvd_right (dvd_pow_self p (by decide)) D, ?_⟩
    have hp_big : 10 ^ 6 < p := by
      by_contra! hle
      have : D * p ^ 3 ≤ 1200 * (10 ^ 6) ^ 3 := Nat.mul_le_mul hDl (Nat.pow_le_pow_left hle 3)
      rw [hw'] at h1; omega
    have hmul : D * p ^ 3 ≤ 1200 * p ^ 3 := Nat.mul_le_mul_right (p ^ 3) hDl
    have hp3 : 120 < 800 * p ^ 3 := by nlinarith [pow_pos hp.pos 3]
    rw [hw'] at hsplit; omega
  · left
    have h6 : sigma 0 w = 6 := by
      have hcop : (p ^ 2).Coprime q := ((Nat.coprime_primes hp hq).mpr hne).pow_left 2
      rw [hw', isMultiplicative_sigma.map_mul_of_coprime hcop, sigma_zero_apply_prime_pow hp,
        tau_eq_two hq]
      decide
    have hDl := hD6 h6.ge
    rcases le_total p q with hpq | hqp
    · refine ⟨q, hq, hsplit ▸ hw' ▸ dvd_mul_of_dvd_right (dvd_mul_left q (p ^ 2)) D, ?_⟩
      have hmul : D * (p ^ 2 * q) ≤ 240 * q ^ 3 := by
        have : p ^ 2 * q ≤ q ^ 3 := by
          rw [show q ^ 3 = q ^ 2 * q by ring]
          exact Nat.mul_le_mul_right q (Nat.pow_le_pow_left hpq 2)
        exact Nat.mul_le_mul hDl this
      have hq3 : 120 < 1760 * q ^ 3 := by nlinarith [pow_pos hq.pos 3]
      rw [hw'] at hsplit; omega
    · refine ⟨p, hp, hsplit ▸ hw' ▸ dvd_mul_of_dvd_right (dvd_mul_of_dvd_left (dvd_pow_self p (by decide)) q) D, ?_⟩
      have hmul : D * (p ^ 2 * q) ≤ 240 * p ^ 3 := by
        have : p ^ 2 * q ≤ p ^ 3 := by
          rw [show p ^ 3 = p ^ 2 * p by ring]
          exact Nat.mul_le_mul_left (p ^ 2) hqp
        exact Nat.mul_le_mul hDl this
      have hp3 : 120 < 1760 * p ^ 3 := by nlinarith [pow_pos hp.pos 3]
      rw [hw'] at hsplit; omega
  · right
    have h6 : sigma 0 w = 6 := by rw [hw', sigma_zero_apply_prime_pow hp]
    have hDl := hD6 h6.ge
    refine ⟨p, hp, hsplit ▸ hw' ▸ dvd_mul_of_dvd_right (dvd_pow_self p (by decide)) D, ?_, hDl⟩
    rw [hw'] at hsplit; omega

/-- Helper for 0 free primes (`h ∈ {1,2,3,4,6,12}`). -/
private theorem extract_zero_free {n h rad b : ℕ} (hn : 10 ^ 22 < n) (hc : Erdos647Mod.Cand n)
    (hh : 0 < h) (hle : h ≤ 24) (hb : 0 < b)
    (hraddiv : rad * h ∣ 360360)
    (hrad_spec : ∀ p : Fin 14, p.val.Prime → p.val ∣ h → p.val ∣ rad)
    (hdiv : h * b ∣ 360360)
    (hns : ∀ a : Fin b, ¬b ∣ a.val ^ 2 + 1)
    (hbud : h + 2 < 4 * sigma 0 h) :
    ∃ p : ℕ, p.Prime ∧ p ∣ n - h ∧ n < 2000 * p ^ 3 := by
  have hm := Erdos647Mod.mod360360_of_cand (by omega) hc
  have hhn : h ∣ n := (dvd_mul_left h rad).trans (hraddiv.trans hm)
  obtain ⟨x, hx⟩ := hhn
  have hxl : 1 < x := by by_contra! h1; have := Nat.mul_le_mul_left h h1; omega
  let w := x - 1
  have hw0 : 0 < w := by dsimp [w]; omega
  have hxw : x = 1 + w := by dsimp [w]; omega
  have hsplit : n = h + h * 1 ^ 0 * w := by rw [hx, hxw, pow_zero, mul_one]; ring
  have hnw : ¬IsSquare w := no_square_one hm hsplit hb hb hdiv hdiv (dvd_refl h)
    (by simpa only [Nat.div_self hh] using hns)
    (by simpa only [Nat.div_self hh, one_mul] using hns)
  have hradu : rad ∣ w + 1 := by
    have hd := hraddiv.trans hm
    rw [hx, mul_comm rad h] at hd
    rw [show w + 1 = x by dsimp [w]; omega]
    exact (Nat.mul_dvd_mul_iff_left hh).mp hd
  have hcop : h.Coprime w := coprime_of_rad hradu (Nat.coprime_one_right h) hrad_spec
    (fun p hp hph => by
      have hdiv360 : p ∣ 360360 := hph.trans ((dvd_mul_left h rad).trans hraddiv)
      have hle24 : p ≤ 24 := (Nat.le_of_dvd hh hph).trans hle
      have h13 : ∀ q : Fin 25, q.val.Prime → q.val ∣ 360360 → q.val ≤ 13 := by decide
      exact h13 ⟨p, by omega⟩ hp hdiv360)
  have hcount := Erdos647Mod.cand_budget hc hh (by omega)
  have hnh : n - h = h * w := by rw [hsplit, pow_zero, mul_one]; omega
  rw [hnh, isMultiplicative_sigma.map_mul_of_coprime hcop] at hcount
  have ht3 : sigma 0 w ≤ 3 := by
    by_contra! h4
    have := Nat.mul_le_mul_left (sigma 0 h) h4
    omega
  have hwp : w.Prime := low_tau_three hw0 hnw ht3
  refine ⟨w, hwp, hnh ▸ dvd_mul_left w h, ?_⟩
  have hw_big : 10 ^ 20 < w := by
    by_contra! hle'
    have := Nat.mul_le_mul hle hle'
    omega
  have hw_le3 : w ≤ w ^ 3 := Nat.le_self_pow (by decide) w
  have : h * w ≤ 24 * w := Nat.mul_le_mul_right w hle
  omega

/-- Unified extractor for ANY shift `h` with 1 free prime `r` (covers `B₄`, `B₆`, and 1-free `B₈`). -/
private theorem extract_one_free {n h s rad r e b0 b1 : ℕ} (hn : 10 ^ 22 < n)
    (hc : Erdos647Mod.Cand n)
    (hs : 0 < s) (hr : r.Prime) (_he : 0 < e) (hcop : s.Coprime r)
    (hdvd_h : s * r ^ e ∣ h) (hh0 : 0 < h) (hle : h ≤ 120)
    (hcop_h' : s.Coprime (h / (s * r ^ e)))
    (hb0 : 0 < b0) (hb1 : 0 < b1)
    (hraddiv : rad * (s * r ^ e) ∣ 360360)
    (hrad_spec : ∀ p : Fin 14, p.val.Prime → p.val ∣ s → p.val ∣ rad)
    (hs_small : s ≤ 13)
    (hdiv0 : s * r ^ e * b0 ∣ 360360) (hdiv1 : s * r ^ e * b1 ∣ 360360)
    (hns0 : ∀ a : Fin b0, ¬b0 ∣ a.val ^ 2 + h / (s * r ^ e))
    (hns1 : ∀ a : Fin b1, ¬b1 ∣ r * a.val ^ 2 + h / (s * r ^ e))
    (hbud8 : h + 2 < 8 * (e + 1) * sigma 0 s)
    (hcap2 : ∀ j : Fin 122, 2 * (j.val + e + 1) * sigma 0 s ≤ h + 2 → s * r ^ (j.val + e) ≤ 10 ^ 7)
    (hcap4 : ∀ j : Fin 122, 4 * (j.val + e + 1) * sigma 0 s ≤ h + 2 → s * r ^ (j.val + e) ≤ 1200)
    (hcap6 : ∀ j : Fin 122, 6 * (j.val + e + 1) * sigma 0 s ≤ h + 2 → s * r ^ (j.val + e) ≤ 240)
    (hforce6 : h + 2 < 6 * (e + 2) * sigma 0 s) :
    (∃ p : ℕ, p.Prime ∧ p ∣ n - h ∧ n < 2000 * p ^ 3) ∨
    (∃ p : ℕ, p.Prime ∧ p ∣ n - h ∧ n = h + (s * r ^ e) * p ^ 5) := by
  let d := s * r ^ e
  have hd0 : 0 < d := Nat.mul_pos hs (pow_pos hr.pos e)
  have hm := Erdos647Mod.mod360360_of_cand (by omega) hc
  have hdn : d ∣ n := (dvd_mul_left d rad).trans (hraddiv.trans hm)
  obtain ⟨x, hx⟩ := hdn
  obtain ⟨h', hh'⟩ := hdvd_h
  have hh'_eq : h / d = h' := by rw [hh', Nat.mul_div_cancel_left _ hd0]
  have hh'_pos : 0 < h' := by
    by_contra! hz; rw [show h' = 0 by omega, mul_zero] at hh'; omega
  have hxh' : h' < x := by
    by_contra! h1; have := Nat.mul_le_mul_left d h1; dsimp [d] at hx this; omega
  let u := x - h'
  have hu0 : 0 < u := by dsimp [u]; omega
  have hxuh : u + h' = x := by dsimp [u]; omega
  have hradu : rad ∣ u + h' := by
    have hd := hraddiv.trans hm
    rw [hx, mul_comm rad d] at hd
    rw [hxuh]
    exact (Nat.mul_dvd_mul_iff_left hd0).mp hd
  have hsuC : s.Coprime u := coprime_of_rad hradu (hh'_eq ▸ hcop_h') hrad_spec
    (fun p _ hps => (Nat.le_of_dvd hs hps).trans hs_small)
  obtain ⟨j, w, hnr, hw⟩ := Nat.exists_eq_pow_mul_and_not_dvd hu0.ne' r hr.ne_one
  have hw0 : 0 < w := by by_contra! hz; simp [show w = 0 by omega] at hw; omega
  have hsplit : n = h + d * r ^ j * w := by rw [hx, ← hxuh, hw, hh']; ring
  have hnw : ¬IsSquare w := no_square_one hm hsplit hb0 hb1 hdiv0 hdiv1 (hh' ▸ dvd_mul_right d h') hns0 hns1
  have hsw : s.Coprime w := hsuC.coprime_dvd_right (show w ∣ u by rw [hw]; exact dvd_mul_left _ _)
  have hrt : (r ^ (j + e)).Coprime w := (hr.coprime_iff_not_dvd.mpr hnr).pow_left (j + e)
  have hnh : n - h = (s * r ^ (j + e)) * w := by
    have : n = h + (s * r ^ (j + e)) * w := by rw [hsplit]; dsimp [d]; rw [pow_add]; ring
    omega
  have hcount := Erdos647Mod.cand_budget hc hh0 (by omega)
  rw [hnh, isMultiplicative_sigma.map_mul_of_coprime (hsw.mul_left hrt),
    isMultiplicative_sigma.map_mul_of_coprime (hcop.pow_right (j + e)),
    sigma_zero_apply_prime_pow hr] at hcount
  have hsτ : 0 < sigma 0 s := by
    rw [sigma_zero_apply]; exact card_pos.mpr ⟨1, Nat.one_mem_divisors.mpr hs.ne'⟩
  have ht7 : sigma 0 w ≤ 7 := by
    by_contra! h8
    have h1 := Nat.mul_le_mul_left (sigma 0 s) (show e + 1 ≤ j + e + 1 by omega)
    have h2 := Nat.mul_le_mul h1 h8
    nlinarith only [h2, hbud8, hcount]
  have hw2 : 2 ≤ sigma 0 w := by
    by_cases hp : w.Prime
    · exact (tau_eq_two hp).ge
    · have hw1 : 1 < w := by
        by_contra! h1
        have hw_eq : w = 1 := by omega
        exact hnw ⟨1, by rw [hw_eq]⟩
      exact (by decide : 2 ≤ 3).trans (tau_ge_three hw1 hp)
  have hj_lt : j < 122 := by
    have h1 := Nat.mul_le_mul_right (j + e + 1) hsτ
    have h2 := Nat.mul_le_mul_left (sigma 0 s * (j + e + 1)) hw2
    nlinarith only [h1, h2, hcount, hle]
  have hD2 : s * r ^ (j + e) ≤ 10 ^ 7 := hcap2 ⟨j, hj_lt⟩ (by nlinarith only [hcount, hw2])
  have hD4 : 4 ≤ sigma 0 w → s * r ^ (j + e) ≤ 1200 := fun h4 =>
    hcap4 ⟨j, hj_lt⟩ (by nlinarith only [hcount, h4])
  have hD6 : 6 ≤ sigma 0 w → s * r ^ (j + e) ≤ 240 := fun h6 =>
    hcap6 ⟨j, hj_lt⟩ (by nlinarith only [hcount, h6])
  rcases prime_from_cofactor hn hle hnh hw0 hnw ht7 hD2 hD4 hD6 with hcube | ⟨p, hp, hpd, h5, _⟩
  · exact Or.inl hcube
  · right
    have h6 : 6 ≤ sigma 0 w := by
      have : w = p ^ 5 := by
        have hpos : 0 < s * r ^ (j + e) := Nat.mul_pos hs (pow_pos hr.pos _)
        have : s * r ^ (j + e) * w = s * r ^ (j + e) * p ^ 5 := by omega
        exact Nat.eq_of_mul_eq_mul_left hpos this
      rw [this, sigma_zero_apply_prime_pow hp]
    have hj0 : j = 0 := by
      by_contra! hj
      have h1 := Nat.mul_le_mul_left (sigma 0 s) (show e + 2 ≤ j + e + 1 by omega)
      have h2 := Nat.mul_le_mul h1 h6
      nlinarith only [h2, hforce6, hcount]
    rw [hj0, zero_add] at h5
    exact ⟨p, hp, hpd, h5⟩

set_option maxHeartbeats 600000 in
/-- Unified extractor for ANY shift `h` with 2 free primes `r1, r2` (`h ∈ {40,45,56,72,90,120}`). -/
private theorem extract_two_free {n : ℕ} (h : ℕ) {s rad r1 e1 r2 e2 b00 b10 b01 b11 : ℕ}
    (hn : 10 ^ 22 < n) (hc : Erdos647Mod.Cand n)
    (hs : 0 < s) (hr1 : r1.Prime) (hr2 : r2.Prime) (hrne : r1 ≠ r2)
    (he1 : 0 < e1) (he2 : 0 < e2) (hcop1 : s.Coprime r1) (hcop2 : s.Coprime r2)
    (hh_eq : h = s * r1 ^ e1 * r2 ^ e2) (hle : h ≤ 120)
    (hb00 : 0 < b00) (hb10 : 0 < b10) (hb01 : 0 < b01) (hb11 : 0 < b11)
    (hraddiv : rad * h ∣ 360360)
    (hrad_spec : ∀ p : Fin 14, p.val.Prime → p.val ∣ s → p.val ∣ rad)
    (hs_small : s ≤ 13)
    (hdiv00 : h * b00 ∣ 360360) (hdiv10 : h * b10 ∣ 360360)
    (hdiv01 : h * b01 ∣ 360360) (hdiv11 : h * b11 ∣ 360360)
    (hns00 : ∀ a : Fin b00, ¬b00 ∣ a.val ^ 2 + 1)
    (hns10 : ∀ a : Fin b10, ¬b10 ∣ r1 * a.val ^ 2 + 1)
    (hns01 : ∀ a : Fin b01, ¬b01 ∣ r2 * a.val ^ 2 + 1)
    (hns11 : ∀ a : Fin b11, ¬b11 ∣ r1 * r2 * a.val ^ 2 + 1)
    (hbud8 : h + 2 < 8 * (e1 + 1) * (e2 + 1) * sigma 0 s)
    (hcap2 : ∀ j1 : Fin 32, ∀ j2 : Fin 32,
      2 * (j1.val + e1 + 1) * (j2.val + e2 + 1) * sigma 0 s ≤ h + 2 →
      s * r1 ^ (j1.val + e1) * r2 ^ (j2.val + e2) ≤ 10 ^ 7)
    (hcap4 : ∀ j1 : Fin 32, ∀ j2 : Fin 32,
      4 * (j1.val + e1 + 1) * (j2.val + e2 + 1) * sigma 0 s ≤ h + 2 →
      s * r1 ^ (j1.val + e1) * r2 ^ (j2.val + e2) ≤ 1200)
    (hcap6 : ∀ j1 : Fin 32, ∀ j2 : Fin 32,
      6 * (j1.val + e1 + 1) * (j2.val + e2 + 1) * sigma 0 s ≤ h + 2 →
      s * r1 ^ (j1.val + e1) * r2 ^ (j2.val + e2) ≤ 240)
    (hforce6 : h + 2 < 6 * (e1 + 2) * (e2 + 1) * sigma 0 s ∧
      h + 2 < 6 * (e1 + 1) * (e2 + 2) * sigma 0 s ∨ h = 120) :
    (∃ p : ℕ, p.Prime ∧ p ∣ n - h ∧ n < 2000 * p ^ 3) ∨
    (∃ p : ℕ, p.Prime ∧ p ∣ n - h ∧ n < 2000 * p ^ 5 ∧ (h ≠ 120 → n = h * (p ^ 5 + 1))) := by
  have hh0 : 0 < h := by rw [hh_eq]; exact Nat.mul_pos (Nat.mul_pos hs (pow_pos hr1.pos e1)) (pow_pos hr2.pos e2)
  have hm := Erdos647Mod.mod360360_of_cand (by omega) hc
  have hhn : h ∣ n := (dvd_mul_left h rad).trans (hraddiv.trans hm)
  obtain ⟨x, hx⟩ := hhn
  have hxl : 1 < x := by by_contra! h1; have := Nat.mul_le_mul_left h h1; omega
  let u := x - 1
  have hu0 : 0 < u := by dsimp [u]; omega
  have hxu : u + 1 = x := by dsimp [u]; omega
  have hradu : rad ∣ u + 1 := by
    have hd := hraddiv.trans hm
    rw [hx, mul_comm rad h] at hd; rw [hxu]
    exact (Nat.mul_dvd_mul_iff_left hh0).mp hd
  have hsuC : s.Coprime u := coprime_of_rad hradu (Nat.coprime_one_right s) hrad_spec
    (fun p _ hps => (Nat.le_of_dvd hs hps).trans hs_small)
  obtain ⟨j1, u1, hnr1, hu1⟩ := Nat.exists_eq_pow_mul_and_not_dvd hu0.ne' r1 hr1.ne_one
  have hu1_0 : 0 < u1 := by by_contra! hz; simp [show u1 = 0 by omega] at hu1; omega
  obtain ⟨j2, w, hnr2, hw⟩ := Nat.exists_eq_pow_mul_and_not_dvd hu1_0.ne' r2 hr2.ne_one
  have hw0 : 0 < w := by by_contra! hz; simp [show w = 0 by omega] at hw; omega
  have hnr1w : ¬r1 ∣ w := fun hd => hnr1 (hw ▸ dvd_mul_of_dvd_right hd _)
  have hsplit : n = h + h * r1 ^ j1 * r2 ^ j2 * w := by rw [hx, ← hxu, hu1, hw]; ring
  have hnw : ¬IsSquare w := no_square_two hm hsplit hb00 hb10 hb01 hb11 hdiv00 hdiv10 hdiv01 hdiv11
    (dvd_refl h)
    (by simpa only [Nat.div_self hh0] using hns00)
    (by simpa only [Nat.div_self hh0] using hns10)
    (by simpa only [Nat.div_self hh0] using hns01)
    (by simpa only [Nat.div_self hh0] using hns11)
  have hsw : s.Coprime w := hsuC.coprime_dvd_right (show w ∣ u by rw [hu1, hw]; exact dvd_mul_of_dvd_right (dvd_mul_left _ _) _)
  have hr1w : (r1 ^ (j1 + e1)).Coprime w := (hr1.coprime_iff_not_dvd.mpr hnr1w).pow_left _
  have hr2w : (r2 ^ (j2 + e2)).Coprime w := (hr2.coprime_iff_not_dvd.mpr hnr2).pow_left _
  have hr12 : (r1 ^ (j1 + e1)).Coprime (r2 ^ (j2 + e2)) :=
    ((Nat.coprime_primes hr1 hr2).mpr hrne).pow _ _
  have hnh : n - h = (s * r1 ^ (j1 + e1) * r2 ^ (j2 + e2)) * w := by
    have : n = h + (s * r1 ^ (j1 + e1) * r2 ^ (j2 + e2)) * w := by
      rw [hsplit, hh_eq, pow_add, pow_add]; ring
    omega
  have hcount := Erdos647Mod.cand_budget hc hh0 (by omega)
  rw [hnh,
    isMultiplicative_sigma.map_mul_of_coprime ((hsw.mul_left hr1w).mul_left hr2w),
    isMultiplicative_sigma.map_mul_of_coprime ((hcop2.pow_right _).mul_left hr12),
    isMultiplicative_sigma.map_mul_of_coprime (hcop1.pow_right _),
    sigma_zero_apply_prime_pow hr1, sigma_zero_apply_prime_pow hr2] at hcount
  have hsτ : 0 < sigma 0 s := by
    rw [sigma_zero_apply]; exact card_pos.mpr ⟨1, Nat.one_mem_divisors.mpr hs.ne'⟩
  have ht7 : sigma 0 w ≤ 7 := by
    by_contra! h8
    have h1 : (e1 + 1) * (e2 + 1) ≤ (j1 + e1 + 1) * (j2 + e2 + 1) :=
      Nat.mul_le_mul (by omega) (by omega)
    have h2 : sigma 0 s * ((e1 + 1) * (e2 + 1)) * 8 ≤
        sigma 0 s * (j1 + e1 + 1) * (j2 + e2 + 1) * sigma 0 w := by
      have ha := Nat.mul_le_mul_left (sigma 0 s) h1
      have hb := Nat.mul_le_mul ha h8
      nlinarith only [hb]
    nlinarith only [h2, hbud8, hcount]
  have hw2 : 2 ≤ sigma 0 w := by
    by_cases hp : w.Prime
    · exact (tau_eq_two hp).ge
    · have hw1 : 1 < w := by
        by_contra! h1
        have hw_eq : w = 1 := by omega
        exact hnw ⟨1, by rw [hw_eq]⟩
      exact (by decide : 2 ≤ 3).trans (tau_ge_three hw1 hp)
  have hj1_lt : j1 < 32 := by
    have h1 := Nat.mul_le_mul (Nat.mul_le_mul (Nat.mul_le_mul hsτ (le_refl (j1 + e1 + 1)))
      (show 2 ≤ j2 + e2 + 1 by omega)) hw2
    omega
  have hj2_lt : j2 < 32 := by
    have h1 := Nat.mul_le_mul (Nat.mul_le_mul (Nat.mul_le_mul hsτ (show 2 ≤ j1 + e1 + 1 by omega))
      (le_refl (j2 + e2 + 1))) hw2
    omega
  have hD2 : s * r1 ^ (j1 + e1) * r2 ^ (j2 + e2) ≤ 10 ^ 7 :=
    hcap2 ⟨j1, hj1_lt⟩ ⟨j2, hj2_lt⟩ (by nlinarith only [hcount, hw2])
  have hD4 : 4 ≤ sigma 0 w → s * r1 ^ (j1 + e1) * r2 ^ (j2 + e2) ≤ 1200 := fun h4 =>
    hcap4 ⟨j1, hj1_lt⟩ ⟨j2, hj2_lt⟩ (by nlinarith only [hcount, h4])
  have hD6 : 6 ≤ sigma 0 w → s * r1 ^ (j1 + e1) * r2 ^ (j2 + e2) ≤ 240 := fun h6 =>
    hcap6 ⟨j1, hj1_lt⟩ ⟨j2, hj2_lt⟩ (by nlinarith only [hcount, h6])
  rcases prime_from_cofactor hn hle hnh hw0 hnw ht7 hD2 hD4 hD6 with hcube | ⟨p, hp, hpd, h5, hDle⟩
  · exact Or.inl hcube
  · right
    have hp_big : 100 < p := by
      by_contra! hle'
      have : s * r1 ^ (j1 + e1) * r2 ^ (j2 + e2) * p ^ 5 ≤ 240 * 100 ^ 5 :=
        Nat.mul_le_mul hDle (Nat.pow_le_pow_left hle' 5)
      omega
    have hlt5 : n < 2000 * p ^ 5 := by
      have : s * r1 ^ (j1 + e1) * r2 ^ (j2 + e2) * p ^ 5 ≤ 240 * p ^ 5 :=
        Nat.mul_le_mul_right (p ^ 5) hDle
      have : 120 < 1000 * p ^ 5 := by nlinarith [pow_pos hp.pos 5]
      omega
    refine ⟨p, hp, hpd, hlt5, ?_⟩
    intro hne120
    have hff := hforce6.resolve_right hne120
    have h6 : 6 ≤ sigma 0 w := by
      have hpos : 0 < s * r1 ^ (j1 + e1) * r2 ^ (j2 + e2) :=
        Nat.mul_pos (Nat.mul_pos hs (pow_pos hr1.pos _)) (pow_pos hr2.pos _)
      have hsub : s * r1 ^ (j1 + e1) * r2 ^ (j2 + e2) * w =
          s * r1 ^ (j1 + e1) * r2 ^ (j2 + e2) * p ^ 5 := by
        rw [h5, Nat.add_sub_cancel_left] at hnh
        exact hnh.symm
      have : w = p ^ 5 := Nat.eq_of_mul_eq_mul_left hpos hsub
      rw [this, sigma_zero_apply_prime_pow hp]
    have hj1_0 : j1 = 0 := by
      by_contra! hj
      have h1 : (e1 + 2) * (e2 + 1) ≤ (j1 + e1 + 1) * (j2 + e2 + 1) :=
        Nat.mul_le_mul (by omega) (by omega)
      have h2 := Nat.mul_le_mul (Nat.mul_le_mul_left (sigma 0 s) h1) h6
      have h3 : sigma 0 s * ((e1 + 2) * (e2 + 1)) * 6 = 6 * (e1 + 2) * (e2 + 1) * sigma 0 s := by ring
      have h4 : sigma 0 s * ((j1 + e1 + 1) * (j2 + e2 + 1)) * sigma 0 w =
          sigma 0 s * (j1 + e1 + 1) * (j2 + e2 + 1) * sigma 0 w := by ring
      rw [h3, h4] at h2
      omega
    have hj2_0 : j2 = 0 := by
      by_contra! hj
      have h1 : (e1 + 1) * (e2 + 2) ≤ (j1 + e1 + 1) * (j2 + e2 + 1) :=
        Nat.mul_le_mul (by omega) (by omega)
      have h2 := Nat.mul_le_mul (Nat.mul_le_mul_left (sigma 0 s) h1) h6
      have h3 : sigma 0 s * ((e1 + 1) * (e2 + 2)) * 6 = 6 * (e1 + 1) * (e2 + 2) * sigma 0 s := by ring
      have h4 : sigma 0 s * ((j1 + e1 + 1) * (j2 + e2 + 1)) * sigma 0 w =
          sigma 0 s * (j1 + e1 + 1) * (j2 + e2 + 1) * sigma 0 w := by ring
      rw [h3, h4] at h2
      omega
    rw [hj1_0, hj2_0, zero_add, zero_add, ← hh_eq] at h5
    rw [h5]; ring

def shifts24 : Finset ℕ :=
  {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 15, 16, 18, 20, 21, 24, 28, 30, 36, 40, 42, 60}

def shiftsB8 : Finset ℕ := {11, 13, 22, 26, 44, 45, 48, 56, 72, 84, 90, 120}

private theorem cube_root_of_shift24 {n h : ℕ} (hn : 10 ^ 22 < n) (hc : Erdos647Mod.Cand n)
    (hh : h ∈ shifts24) : ∃ p : ℕ, p.Prime ∧ p ∣ n - h ∧ n < 2000 * p ^ 3 := by
  have no5_one {s rad r e b0 b1 : ℕ}
      (hs : 0 < s) (hr : r.Prime) (he : 0 < e) (hcop : s.Coprime r)
      (hdvd : s * r ^ e ∣ h) (h0 : 0 < h) (hle : h ≤ 120) (hch : s.Coprime (h / (s * r ^ e)))
      (hb0 : 0 < b0) (hb1 : 0 < b1) (hrad : rad * (s * r ^ e) ∣ 360360)
      (hspec : ∀ p : Fin 14, p.val.Prime → p.val ∣ s → p.val ∣ rad) (hss : s ≤ 13)
      (hdiv0 : s * r ^ e * b0 ∣ 360360) (hdiv1 : s * r ^ e * b1 ∣ 360360)
      (hns0 : ∀ a : Fin b0, ¬b0 ∣ a.val ^ 2 + h / (s * r ^ e))
      (hns1 : ∀ a : Fin b1, ¬b1 ∣ r * a.val ^ 2 + h / (s * r ^ e))
      (hbud6 : h + 2 < 6 * (e + 1) * sigma 0 s)
      (hcap2 : ∀ j : Fin 122, 2 * (j.val + e + 1) * sigma 0 s ≤ h + 2 → s * r ^ (j.val + e) ≤ 10 ^ 7)
      (hcap4 : ∀ j : Fin 122, 4 * (j.val + e + 1) * sigma 0 s ≤ h + 2 → s * r ^ (j.val + e) ≤ 1200) :
      ∃ p : ℕ, p.Prime ∧ p ∣ n - h ∧ n < 2000 * p ^ 3 := by
    rcases extract_one_free (s:=s) (rad:=rad) (r:=r) (e:=e) (b0:=b0) (b1:=b1) hn hc hs hr he hcop
      hdvd h0 hle hch hb0 hb1 hrad hspec hss hdiv0 hdiv1 hns0 hns1 (by nlinarith) hcap2 hcap4
      (fun j hj => by exfalso; nlinarith) (by nlinarith) with h3 | ⟨p, hp, _, h5⟩
    · exact h3
    · exfalso
      have hnh : n - h = s * r ^ e * p ^ 5 := by omega
      have hbd := Erdos647Mod.cand_budget hc h0 (by omega)
      rw [hnh] at hbd
      have hle1 : s * r ^ e ≤ 120 := (Nat.le_of_dvd h0 hdvd).trans hle
      have hp_big : 13 < p := by
        by_contra! h13
        have : s * r ^ e * p ^ 5 ≤ 120 * 13 ^ 5 := Nat.mul_le_mul hle1 (Nat.pow_le_pow_left h13 5)
        omega
      have hcop_sr : (s * r ^ e).Coprime (p ^ 5) := by
        apply Nat.Coprime.pow_right
        exact (hp.coprime_iff_not_dvd.mpr fun hd => by
          have hdiv360 : p ∣ 360360 := hd.trans ((dvd_mul_left _ rad).trans hrad)
          have hple120 : p ≤ 120 := (Nat.le_of_dvd (Nat.mul_pos hs (pow_pos hr.pos e)) hd).trans hle1
          have h13 : ∀ q : Fin 121, q.val.Prime → q.val ∣ 360360 → q.val ≤ 13 := by decide
          have hp13 := h13 ⟨p, by omega⟩ hp hdiv360
          dsimp at hp13; omega).symm
      rw [isMultiplicative_sigma.map_mul_of_coprime hcop_sr,
        isMultiplicative_sigma.map_mul_of_coprime (hcop.pow_right e),
        sigma_zero_apply_prime_pow hr, sigma_zero_apply_prime_pow hp] at hbd
      nlinarith
  simp only [shifts24, mem_insert, mem_singleton] at hh
  rcases hh with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl
  · exact extract_zero_free (rad:=1) (b:=8) hn hc (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact extract_zero_free (rad:=2) (b:=4) hn hc (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact extract_zero_free (rad:=3) (b:=8) hn hc (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact extract_zero_free (rad:=2) (b:=9) hn hc (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact no5_one (s:=1) (rad:=1) (r:=5) (e:=1) (b0:=8) (b1:=8) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact extract_zero_free (rad:=6) (b:=4) hn hc (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact no5_one (s:=1) (rad:=1) (r:=7) (e:=1) (b0:=8) (b1:=9) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact no5_one (s:=1) (rad:=1) (r:=2) (e:=3) (b0:=9) (b1:=5) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact no5_one (s:=1) (rad:=1) (r:=3) (e:=2) (b0:=8) (b1:=8) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact no5_one (s:=2) (rad:=2) (r:=5) (e:=1) (b0:=4) (b1:=4) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact extract_zero_free (rad:=6) (b:=3) hn hc (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact no5_one (s:=2) (rad:=2) (r:=7) (e:=1) (b0:=4) (b1:=9) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact no5_one (s:=3) (rad:=3) (r:=5) (e:=1) (b0:=8) (b1:=8) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact no5_one (s:=1) (rad:=1) (r:=2) (e:=3) (b0:=5) (b1:=9) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact no5_one (s:=2) (rad:=2) (r:=3) (e:=2) (b0:=4) (b1:=5) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact no5_one (s:=4) (rad:=2) (r:=5) (e:=1) (b0:=9) (b1:=11) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact no5_one (s:=3) (rad:=3) (r:=7) (e:=1) (b0:=8) (b1:=3) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact no5_one (s:=3) (rad:=3) (r:=2) (e:=3) (b0:=3) (b1:=5) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact no5_one (s:=4) (rad:=2) (r:=7) (e:=1) (b0:=9) (b1:=9) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact no5_one (s:=6) (rad:=6) (r:=5) (e:=1) (b0:=4) (b1:=4) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact no5_one (s:=4) (rad:=2) (r:=3) (e:=2) (b0:=7) (b1:=5) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · rcases extract_two_free 40 (s:=1) (rad:=1) (r1:=2) (e1:=3) (r2:=5) (e2:=1)
      (b00:=9) (b10:=7) (b01:=11) (b11:=9) hn hc
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide)
      (fun j1 j2 hj => by exfalso; revert j1 j2 hj; decide) (Or.inl ⟨by decide, by decide⟩) with
      h3 | ⟨p, hp, _, _, h5⟩
    · exact h3
    · exfalso
      have heq := h5 (by decide)
      have hbd := Erdos647Mod.cand_budget hc (by decide : 1 ≤ 40) (by omega)
      have hnh : n - 40 = 40 * p ^ 5 := by omega
      rw [hnh] at hbd
      have hp13 : 13 < p := by
        by_contra! h13; have := Nat.mul_le_mul_left 40 (Nat.pow_le_pow_left h13 5); omega
      have hcop : Nat.Coprime 40 (p ^ 5) :=
        (hp.coprime_iff_not_dvd.mpr fun hd => by
          have hle40 := Nat.le_of_dvd (by decide : 0 < 40) hd
          have h5le : ∀ q : Fin 41, q.val.Prime → q.val ∣ 40 → q.val ≤ 5 := by decide
          have hle5 := h5le ⟨p, by omega⟩ hp hd
          dsimp at hle5; omega).symm.pow_right 5
      rw [isMultiplicative_sigma.map_mul_of_coprime hcop, sigma_zero_apply_prime_pow hp,
        show sigma 0 40 = 8 by decide] at hbd
      omega
  · exact no5_one (s:=6) (rad:=6) (r:=7) (e:=1) (b0:=4) (b1:=3) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact no5_one (s:=12) (rad:=6) (r:=5) (e:=1) (b0:=3) (b1:=11) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)

private theorem b8_branch {n h : ℕ} (hn : 10 ^ 22 < n) (hc : Erdos647Mod.Cand n)
    (hh : h ∈ shiftsB8) :
    (∃ p : ℕ, p.Prime ∧ p ∣ n - h ∧ n < 2000 * p ^ 3) ∨
    (∃ p : ℕ, p.Prime ∧ p ∣ n - h ∧ n < 2000 * p ^ 5 ∧
      (h ∈ ({11, 22, 13, 26, 45, 90} : Finset ℕ) → n = h * (p ^ 5 + 1))) := by
  have from_one {s r e : ℕ} (hres :
      (∃ p : ℕ, p.Prime ∧ p ∣ n - h ∧ n < 2000 * p ^ 3) ∨
      (∃ p : ℕ, p.Prime ∧ p ∣ n - h ∧ n = h + (s * r ^ e) * p ^ 5))
      (hdle : s * r ^ e ≤ 240) (hle : h ≤ 120)
      (heq_h : h ∈ ({11, 22, 13, 26, 45, 90} : Finset ℕ) → s * r ^ e = h) :
      (∃ p : ℕ, p.Prime ∧ p ∣ n - h ∧ n < 2000 * p ^ 3) ∨
      (∃ p : ℕ, p.Prime ∧ p ∣ n - h ∧ n < 2000 * p ^ 5 ∧
        (h ∈ ({11, 22, 13, 26, 45, 90} : Finset ℕ) → n = h * (p ^ 5 + 1))) := by
    rcases hres with h3 | ⟨p, hp, hpd, h5⟩
    · exact Or.inl h3
    · right
      have hp100 : 100 < p := by
        by_contra! h100
        have := Nat.mul_le_mul hdle (Nat.pow_le_pow_left h100 5)
        omega
      have hlt5 : n < 2000 * p ^ 5 := by
        have := Nat.mul_le_mul_right (p ^ 5) hdle
        have : 120 < 1000 * p ^ 5 := by nlinarith [pow_pos hp.pos 5]
        omega
      refine ⟨p, hp, hpd, hlt5, fun hmem => ?_⟩
      rw [heq_h hmem] at h5; nlinarith only [h5]
  simp only [shiftsB8, mem_insert, mem_singleton] at hh
  rcases hh with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl
  · exact from_one (extract_one_free (s:=1) (rad:=1) (r:=11) (e:=1) (b0:=8) (b1:=8) hn hc (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)) (by decide) (by decide) (by decide)
  · exact from_one (extract_one_free (s:=1) (rad:=1) (r:=13) (e:=1) (b0:=8) (b1:=8) hn hc (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)) (by decide) (by decide) (by decide)
  · exact from_one (extract_one_free (s:=2) (rad:=2) (r:=11) (e:=1) (b0:=4) (b1:=7) hn hc (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)) (by decide) (by decide) (by decide)
  · exact from_one (extract_one_free (s:=2) (rad:=2) (r:=13) (e:=1) (b0:=4) (b1:=4) hn hc (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)) (by decide) (by decide) (by decide)
  · exact from_one (extract_one_free (s:=4) (rad:=2) (r:=11) (e:=1) (b0:=9) (b1:=7) hn hc (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)) (by decide) (by decide) (by decide)
  · rcases extract_two_free 45 (s:=1) (rad:=1) (r1:=3) (e1:=2) (r2:=5) (e2:=1)
      (b00:=8) (b10:=8) (b01:=8) (b11:=7) hn hc
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (Or.inl ⟨by decide, by decide⟩) with
      h3 | ⟨p, hp, hpd, hlt5, h5⟩
    · exact Or.inl h3
    · exact Or.inr ⟨p, hp, hpd, hlt5, fun _ => h5 (by decide)⟩
  · exact from_one (extract_one_free (s:=3) (rad:=3) (r:=2) (e:=3) (b0:=5) (b1:=3) hn hc (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)) (by decide) (by decide) (by decide)
  · rcases extract_two_free 56 (s:=1) (rad:=1) (r1:=2) (e1:=3) (r2:=7) (e2:=1)
      (b00:=9) (b10:=5) (b01:=9) (b11:=11) hn hc
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (Or.inl ⟨by decide, by decide⟩) with
      h3 | ⟨p, hp, hpd, hlt5, _⟩
    · exact Or.inl h3
    · exact Or.inr ⟨p, hp, hpd, hlt5, fun h => absurd h (by decide)⟩
  · rcases extract_two_free 72 (s:=1) (rad:=1) (r1:=2) (e1:=3) (r2:=3) (e2:=2)
      (b00:=7) (b10:=5) (b01:=5) (b11:=13) hn hc
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (Or.inl ⟨by decide, by decide⟩) with
      h3 | ⟨p, hp, hpd, hlt5, _⟩
    · exact Or.inl h3
    · exact Or.inr ⟨p, hp, hpd, hlt5, fun h => absurd h (by decide)⟩
  · exact from_one (extract_one_free (s:=12) (rad:=6) (r:=7) (e:=1) (b0:=3) (b1:=3) hn hc (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)) (by decide) (by decide) (by decide)
  · rcases extract_two_free 90 (s:=2) (rad:=2) (r1:=3) (e1:=2) (r2:=5) (e2:=1)
      (b00:=4) (b10:=11) (b01:=4) (b11:=7) hn hc
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (Or.inl ⟨by decide, by decide⟩) with
      h3 | ⟨p, hp, hpd, hlt5, h5⟩
    · exact Or.inl h3
    · exact Or.inr ⟨p, hp, hpd, hlt5, fun _ => h5 (by decide)⟩
  · rcases extract_two_free 120 (s:=3) (rad:=3) (r1:=2) (e1:=3) (r2:=5) (e2:=1)
      (b00:=3) (b10:=7) (b01:=11) (b11:=3) hn hc
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (Or.inr rfl) with
      h3 | ⟨p, hp, hpd, hlt5, _⟩
    · exact Or.inl h3
    · exact Or.inr ⟨p, hp, hpd, hlt5, fun h => absurd h (by decide)⟩

private theorem prime_injective_of_large {n : ℕ} (hn : 10 ^ 22 < n)
    {h1 h2 p : ℕ} (h1le : h1 ≤ 120) (h2le : h2 ≤ 120)
    (hp1 : p ∣ n - h1) (hp2 : p ∣ n - h2) (hbig : n < 2000 * p ^ 5) : h1 = h2 := by
  have hp120 : 120 < p := by
    by_contra! hle
    have := Nat.mul_le_mul_left 2000 (Nat.pow_le_pow_left hle 5)
    omega
  by_contra hne
  rcases lt_or_gt_of_ne hne with hlt | hgt
  · have hd : p ∣ (n - h1) - (n - h2) := Nat.dvd_sub hp1 hp2
    rw [show (n - h1) - (n - h2) = h2 - h1 by omega] at hd
    have := Nat.le_of_dvd (by omega) hd
    omega
  · have hd : p ∣ (n - h2) - (n - h1) := Nat.dvd_sub hp2 hp1
    rw [show (n - h2) - (n - h1) = h1 - h2 by omega] at hd
    have := Nat.le_of_dvd (by omega) hd
    omega

/-- **27 Distinct Cube-Root Primes**: Every Erdős–Selfridge candidate `n > 10^22` has at least
27 pairwise distinct primes `p` dividing `n - h` (`1 ≤ h ≤ 90`) with `n < 2000 * p^3`
(improving the prior 20-prime bound purely from `360360 ∣ n`). -/
theorem twenty_seven_cube_root_primes {n : ℕ} (hn : 10 ^ 22 < n) (hc : Erdos647Mod.Cand n) :
    ∃ P : Finset ℕ, P.card = 27 ∧
      ∀ p ∈ P, p.Prime ∧ ∃ h : ℕ, 1 ≤ h ∧ h ≤ 90 ∧ p ∣ n - h ∧ n < 2000 * p ^ 3 := by
  -- 3 extra cube-root primes from the 3 disjoint `B₈` doubling pairs `(11,22), (13,26), (45,90)`!
  have pair_b8 : ∀ h ∈ ({11, 13, 45} : Finset ℕ),
      ∃ k : ℕ, (k = h ∨ k = 2 * h) ∧ ∃ p : ℕ, p.Prime ∧ p ∣ n - k ∧ n < 2000 * p ^ 3 := by
    intro h hh
    have hinfo : ∀ t ∈ ({11, 13, 45} : Finset ℕ),
        t ∈ shiftsB8 ∧ 2 * t ∈ shiftsB8 ∧ 0 < t ∧ t ≤ 45 ∧
        t ∈ ({11, 22, 13, 26, 45, 90} : Finset ℕ) ∧
        2 * t ∈ ({11, 22, 13, 26, 45, 90} : Finset ℕ) := by decide
    obtain ⟨hm1, hm2, hpos, hle, hs1, hs2⟩ := hinfo h hh
    rcases b8_branch hn hc hm1 with h3 | ⟨p1, hp1, _, _, h51⟩
    · exact ⟨h, Or.inl rfl, h3⟩
    rcases b8_branch hn hc hm2 with h3 | ⟨p2, hp2, _, _, h52⟩
    · exact ⟨2 * h, Or.inr rfl, h3⟩
    exact (no_paired_odd_powers hn hpos (by omega) (by decide : Nat.Prime 5) (by decide)
      (by decide) (by decide) ⟨⟨p1, hp1, h51 hs1⟩, ⟨p2, hp2, h52 hs2⟩⟩).elim
  obtain ⟨k11, hk11, hp11⟩ := pair_b8 11 (by decide)
  obtain ⟨k13, hk13, hp13⟩ := pair_b8 13 (by decide)
  obtain ⟨k45, hk45, hp45⟩ := pair_b8 45 (by decide)
  let H : Finset ℕ := insert k11 (insert k13 (insert k45 shifts24))
  have hH_props : H.card = 27 ∧ ∀ k ∈ H, 1 ≤ k ∧ k ≤ 90 ∧
      ∃ p : ℕ, p.Prime ∧ p ∣ n - k ∧ n < 2000 * p ^ 3 := by
    have hdisj : k11 ∉ shifts24 ∧ k13 ∉ shifts24 ∧ k45 ∉ shifts24 ∧
        k11 ≠ k13 ∧ k11 ≠ k45 ∧ k13 ≠ k45 := by
      rcases hk11 with rfl | rfl <;> rcases hk13 with rfl | rfl <;> rcases hk45 with rfl | rfl <;> decide
    have hcard : H.card = 27 := by
      dsimp [H]
      rw [Finset.card_insert_of_notMem (by simp [hdisj.1, hdisj.2.2.2.1, hdisj.2.2.2.2.1]),
        Finset.card_insert_of_notMem (by simp [hdisj.2.1, hdisj.2.2.2.2.2]),
        Finset.card_insert_of_notMem hdisj.2.2.1]
      decide
    refine ⟨hcard, fun k hk => ?_⟩
    dsimp [H] at hk
    simp only [mem_insert] at hk
    rcases hk with rfl | rfl | rfl | h24
    · exact ⟨by omega, by omega, hp11⟩
    · exact ⟨by omega, by omega, hp13⟩
    · exact ⟨by omega, by omega, hp45⟩
    · have hb : ∀ t ∈ shifts24, 1 ≤ t ∧ t ≤ 90 := by decide
      exact ⟨(hb k h24).1, (hb k h24).2, cube_root_of_shift24 hn hc h24⟩
  let pick : ℕ → ℕ := fun k =>
    if hk : k ∈ H then Classical.choose (hH_props.2 k hk).2.2 else 0
  have hpick_spec : ∀ k ∈ H, (pick k).Prime ∧ pick k ∣ n - k ∧ n < 2000 * (pick k) ^ 3 := by
    intro k hk; dsimp [pick]; rw [dif_pos hk]; exact Classical.choose_spec (hH_props.2 k hk).2.2
  refine ⟨H.image pick, ?_, ?_⟩
  · rw [Finset.card_image_of_injOn, hH_props.1]
    intro k1 hk1 k2 hk2 heq
    obtain ⟨hp1, hd1, hlt1⟩ := hpick_spec k1 hk1
    obtain ⟨_, hd2, _⟩ := hpick_spec k2 hk2
    have hpow : (pick k1) ^ 3 ≤ (pick k1) ^ 5 := Nat.pow_le_pow_right hp1.pos (by decide)
    exact prime_injective_of_large hn (by have := (hH_props.2 k1 hk1).2.1; omega)
      (by have := (hH_props.2 k2 hk2).2.1; omega) hd1 (heq ▸ hd2) (by nlinarith)
  · intro p hp
    obtain ⟨k, hk, rfl⟩ := Finset.mem_image.mp hp
    obtain ⟨hpr, hpd, hlt⟩ := hpick_spec k hk
    exact ⟨hpr, k, (hH_props.2 k hk).1, (hH_props.2 k hk).2.1, hpd, hlt⟩

/-- **36 Distinct Fifth-Root Primes**: Every Erdős–Selfridge candidate `n > 10^22` has at least
36 pairwise distinct primes `p` dividing `n - h` (`1 ≤ h ≤ 120`) with `n < 2000 * p^5`. -/
theorem thirty_six_fifth_root_primes {n : ℕ} (hn : 10 ^ 22 < n) (hc : Erdos647Mod.Cand n) :
    ∃ P : Finset ℕ, P.card = 36 ∧
      ∀ p ∈ P, p.Prime ∧ ∃ h : ℕ, 1 ≤ h ∧ h ≤ 120 ∧ p ∣ n - h ∧ n < 2000 * p ^ 5 := by
  let H : Finset ℕ := shifts24 ∪ shiftsB8
  have hH_card : H.card = 36 := by decide
  have hH_range : ∀ k ∈ H, 1 ≤ k ∧ k ≤ 120 := by decide
  have hH_ex : ∀ k ∈ H, ∃ p : ℕ, p.Prime ∧ p ∣ n - k ∧ n < 2000 * p ^ 5 := by
    intro k hk
    rcases Finset.mem_union.mp hk with h24 | h8
    · obtain ⟨p, hp, hpd, hlt⟩ := cube_root_of_shift24 hn hc h24
      exact ⟨p, hp, hpd, lt_of_lt_of_le hlt (Nat.mul_le_mul_left 2000 (Nat.pow_le_pow_right hp.pos (by decide)))⟩
    · rcases b8_branch hn hc h8 with ⟨p, hp, hpd, hlt⟩ | ⟨p, hp, hpd, hlt, _⟩
      · exact ⟨p, hp, hpd, lt_of_lt_of_le hlt (Nat.mul_le_mul_left 2000 (Nat.pow_le_pow_right hp.pos (by decide)))⟩
      · exact ⟨p, hp, hpd, hlt⟩
  let pick : ℕ → ℕ := fun k => if hk : k ∈ H then Classical.choose (hH_ex k hk) else 0
  have hpick_spec : ∀ k ∈ H, (pick k).Prime ∧ pick k ∣ n - k ∧ n < 2000 * (pick k) ^ 5 := by
    intro k hk; dsimp [pick]; rw [dif_pos hk]; exact Classical.choose_spec (hH_ex k hk)
  refine ⟨H.image pick, ?_, ?_⟩
  · rw [Finset.card_image_of_injOn, hH_card]
    intro k1 hk1 k2 hk2 heq
    obtain ⟨_, hd1, hlt1⟩ := hpick_spec k1 hk1
    obtain ⟨_, hd2, _⟩ := hpick_spec k2 hk2
    exact prime_injective_of_large hn (hH_range k1 hk1).2 (hH_range k2 hk2).2 hd1 (heq ▸ hd2) hlt1
  · intro p hp
    obtain ⟨k, hk, rfl⟩ := Finset.mem_image.mp hp
    obtain ⟨hpr, hpd, hlt⟩ := hpick_spec k hk
    exact ⟨hpr, k, (hH_range k hk).1, (hH_range k hk).2, hpd, hlt⟩

/-! ## Semiprime Gap Lower Bounds: `n^(1/4)` on `(h, 4h)` and `n^(1/8)` Four-Square-Product -/

/-- Represent an odd semiprime `p * q` (`2 < p < q`) as `a^2 - d^2` with `a = (p+q)/2`, `d = (q-p)/2 ≥ 1`. -/
private lemma odd_semiprime_sq_diff {p q : ℕ} (hp : p.Prime) (hq : q.Prime) (hp2 : 2 < p) (hpq : p < q) :
    ∃ a d : ℕ, 1 ≤ d ∧ d < a ∧ d = (q - p) / 2 ∧ p * q + d ^ 2 = a ^ 2 := by
  obtain ⟨u, hu⟩ := hp.odd_of_ne_two (by omega)
  obtain ⟨v, hv⟩ := hq.odd_of_ne_two (by omega)
  refine ⟨u + v + 1, v - u, by omega, by omega, by omega, ?_⟩
  have : u < v := by omega
  zify [this.le]
  rw [hu, hv]
  push_cast
  ring

set_option maxHeartbeats 600000 in
/-- **Sharp `n^(1/4)` Half-Gap Theorem on `(h, 4h)`** (beats the four-square-product `n^(1/8)` bound
by a factor of 2 in the exponent!).
If `n - h = h * p₁ * q₁` and `n - 4h = 4h * p₂ * q₂` with odd primes `pᵢ < qᵢ` and half-gaps
`dᵢ = (qᵢ - pᵢ)/2`, then EITHER `n = h * u^2` (with twin primes at both `h` and `4h`!)
OR `n < 4 * h * (max d₁ d₂)^4`. -/
theorem quadruple_shift_gap {n h p₁ q₁ p₂ q₂ : ℕ} (hh : 0 < h)
    (hp₁ : p₁.Prime) (hq₁ : q₁.Prime) (hp₁2 : 2 < p₁) (h1 : p₁ < q₁)
    (hp₂ : p₂.Prime) (hq₂ : q₂.Prime) (hp₂2 : 2 < p₂) (h2 : p₂ < q₂)
    (heq₁ : n = h + h * (p₁ * q₁)) (heq₂ : n = 4 * h + 4 * h * (p₂ * q₂)) :
    (∃ u : ℕ, n = h * u ^ 2 ∧ (q₁ - p₁) / 2 = 1 ∧ (q₂ - p₂) / 2 = 1) ∨
      n < 4 * h * (max ((q₁ - p₁) / 2) ((q₂ - p₂) / 2)) ^ 4 := by
  obtain ⟨a₁, d₁, hd₁, _, hd₁_eq, hsq₁⟩ := odd_semiprime_sq_diff hp₁ hq₁ hp₁2 h1
  obtain ⟨a₂, d₂, hd₂, _, hd₂_eq, hsq₂⟩ := odd_semiprime_sq_diff hp₂ hq₂ hp₂2 h2
  -- Key 1-line identity: `a₁^2 - (2*a₂)^2 = d₁^2 - 4*d₂^2 + 3`!
  have hrel : (a₁ : ℤ) ^ 2 - (2 * (a₂ : ℤ)) ^ 2 = (d₁ : ℤ) ^ 2 - 4 * (d₂ : ℤ) ^ 2 + 3 := by
    have hE1 : (n : ℤ) + (h : ℤ) * ((d₁ : ℤ) ^ 2 - 1) = (h : ℤ) * (a₁ : ℤ) ^ 2 := by
      have : n + h * d₁ ^ 2 = h + h * a₁ ^ 2 := by rw [heq₁, ← hsq₁]; ring
      zify at this ⊢; linarith
    have hE2 : (n : ℤ) + 4 * (h : ℤ) * ((d₂ : ℤ) ^ 2 - 1) = (h : ℤ) * (2 * (a₂ : ℤ)) ^ 2 := by
      have : n + 4 * h * d₂ ^ 2 = 4 * h + 4 * h * a₂ ^ 2 := by rw [heq₂, ← hsq₂]; ring
      zify at this ⊢; linarith
    have hh0 : (h : ℤ) ≠ 0 := by omega
    apply mul_left_cancel₀ hh0
    linarith
  by_cases heqa : (a₁ : ℤ) = 2 * (a₂ : ℤ)
  · left
    have h0 : (d₁ : ℤ) ^ 2 - 4 * (d₂ : ℤ) ^ 2 + 3 = 0 := by rw [← hrel, heqa, sub_self]
    have hfac : (2 * (d₂ : ℤ) - (d₁ : ℤ)) * (2 * (d₂ : ℤ) + (d₁ : ℤ)) = 3 := by linarith
    have hpos : 0 < 2 * (d₂ : ℤ) + (d₁ : ℤ) := by omega
    have hpos1 : 0 < 2 * (d₂ : ℤ) - (d₁ : ℤ) := by nlinarith
    have hd_eq : d₁ = 1 ∧ d₂ = 1 := by
      have hle3 : 2 * (d₂ : ℤ) + (d₁ : ℤ) ≤ 3 := by nlinarith
      omega
    refine ⟨a₁, ?_, hd₁_eq ▸ hd_eq.1, hd₂_eq ▸ hd_eq.2⟩
    rw [heq₁, ← hsq₁, hd_eq.1]; ring
  · right
    let D : ℤ := max (d₁ : ℤ) (d₂ : ℤ)
    have hD1 : (d₁ : ℤ) ≤ D := le_max_left _ _
    have hD2 : (d₂ : ℤ) ≤ D := le_max_right _ _
    have hDpos : 1 ≤ D := le_trans (by omega) hD1
    have hdiff_ne : (a₁ : ℤ) - 2 * (a₂ : ℤ) ≠ 0 := sub_ne_zero.mpr heqa
    have habs_diff : 1 ≤ |(a₁ : ℤ) - 2 * (a₂ : ℤ)| := Int.one_le_abs hdiff_ne
    have hprod_eq : ((a₁ : ℤ) - 2 * (a₂ : ℤ)) * ((a₁ : ℤ) + 2 * (a₂ : ℤ)) =
        (d₁ : ℤ) ^ 2 - 4 * (d₂ : ℤ) ^ 2 + 3 := by linarith
    have hbound_rhs : |(d₁ : ℤ) ^ 2 - 4 * (d₂ : ℤ) ^ 2 + 3| < 4 * D ^ 2 := by
      have h1' : (d₁ : ℤ) ^ 2 ≤ D ^ 2 := pow_le_pow_left₀ (Nat.cast_nonneg _) hD1 2
      have h2' : (d₂ : ℤ) ^ 2 ≤ D ^ 2 := pow_le_pow_left₀ (Nat.cast_nonneg _) hD2 2
      have h3' : 1 ≤ (d₁ : ℤ) ^ 2 := one_le_pow₀ (by omega : 1 ≤ (d₁ : ℤ))
      have h4' : 1 ≤ (d₂ : ℤ) ^ 2 := one_le_pow₀ (by omega : 1 ≤ (d₂ : ℤ))
      rw [abs_lt]; constructor <;> linarith only [h1', h2', h3', h4']
    have hsum_lt : (a₁ : ℤ) + 2 * (a₂ : ℤ) < 4 * D ^ 2 := by
      have hsum_nn : 0 ≤ (a₁ : ℤ) + 2 * (a₂ : ℤ) := by positivity
      have h1' : |(a₁ : ℤ) + 2 * (a₂ : ℤ)| ≤ |(d₁ : ℤ) ^ 2 - 4 * (d₂ : ℤ) ^ 2 + 3| := by
        rw [← hprod_eq, abs_mul]
        exact le_mul_of_one_le_left (abs_nonneg _) habs_diff
      rw [abs_of_nonneg hsum_nn] at h1'
      linarith only [h1', hbound_rhs]
    have hna1 : (n : ℤ) ≤ (h : ℤ) * (a₁ : ℤ) ^ 2 := by
      have htmp : n + h * d₁ ^ 2 = h + h * a₁ ^ 2 := by rw [heq₁, ← hsq₁]; ring
      have hle' : h ≤ h * d₁ ^ 2 := Nat.le_mul_of_pos_right h (pow_pos (by omega) 2)
      have hna1' : n ≤ h * a₁ ^ 2 := by omega
      exact_mod_cast hna1'
    have hna2 : (n : ℤ) ≤ (h : ℤ) * (2 * (a₂ : ℤ)) ^ 2 := by
      have htmp : n + 4 * h * d₂ ^ 2 = 4 * h + 4 * h * a₂ ^ 2 := by rw [heq₂, ← hsq₂]; ring
      have hle' : 4 * h ≤ 4 * h * d₂ ^ 2 := Nat.le_mul_of_pos_right (4 * h) (pow_pos (by omega) 2)
      have hna2' : n ≤ 4 * h * a₂ ^ 2 := by omega
      have hna2Z : (n : ℤ) ≤ 4 * (h : ℤ) * (a₂ : ℤ) ^ 2 := by exact_mod_cast hna2'
      linarith only [hna2Z, show (h : ℤ) * (2 * (a₂ : ℤ)) ^ 2 = 4 * (h : ℤ) * (a₂ : ℤ) ^ 2 by ring]
    have h4n : 4 * (n : ℤ) ≤ (h : ℤ) * ((a₁ : ℤ) + 2 * (a₂ : ℤ)) ^ 2 := by
      have hmin : 4 * (n : ℤ) ≤ (h : ℤ) * (4 * (min (a₁ : ℤ) (2 * (a₂ : ℤ))) ^ 2) := by
        rcases le_total (a₁ : ℤ) (2 * (a₂ : ℤ)) with hle | hle
        · rw [min_eq_left hle]; linarith only [hna1]
        · rw [min_eq_right hle]; linarith only [hna2]
      have hsq_le : 4 * (min (a₁ : ℤ) (2 * (a₂ : ℤ))) ^ 2 ≤ ((a₁ : ℤ) + 2 * (a₂ : ℤ)) ^ 2 := by
        rcases le_total (a₁ : ℤ) (2 * (a₂ : ℤ)) with hle | hle
        · rw [min_eq_left hle]; nlinarith only [hle, show (0 : ℤ) ≤ (a₁ : ℤ) by positivity]
        · rw [min_eq_right hle]; nlinarith only [hle, show (0 : ℤ) ≤ (a₂ : ℤ) by positivity]
      exact hmin.trans (mul_le_mul_of_nonneg_left hsq_le (by omega))
    have hsq_strict : ((a₁ : ℤ) + 2 * (a₂ : ℤ)) ^ 2 < (4 * D ^ 2) ^ 2 := by
      nlinarith only [hsum_lt, show (0 : ℤ) ≤ (a₁ : ℤ) + 2 * (a₂ : ℤ) by positivity]
    have hfinal : 4 * (n : ℤ) < (h : ℤ) * (16 * D ^ 4) := by
      have := mul_lt_mul_of_pos_left hsq_strict (by omega : (0 : ℤ) < h)
      linarith only [this, h4n, show (4 * D ^ 2) ^ 2 = 16 * D ^ 4 by ring]
    have hDnat : D = ((max d₁ d₂ : ℕ) : ℤ) := by dsimp [D]; push_cast; rfl
    rw [hDnat] at hfinal
    have hfinal' : (n : ℤ) < 4 * (h : ℤ) * ((max d₁ d₂ : ℕ) : ℤ) ^ 4 := by linarith only [hfinal]
    rw [← hd₁_eq, ← hd₂_eq]
    exact_mod_cast hfinal'

private lemma not_sq_7_15 {u v : ℕ} (hu : 0 < u) : 7 * u ^ 2 ≠ 15 * v ^ 2 := by
  intro heq
  have hvpos : v ≠ 0 := by intro h; rw [h] at heq; simp at heq; omega
  have h1 := congrArg (fun m => (Nat.factorization m) 7) heq
  rw [Nat.factorization_mul (by decide) (pow_ne_zero 2 hu.ne'),
    Nat.factorization_mul (by decide) (pow_ne_zero 2 hvpos),
    Finsupp.add_apply, Finsupp.add_apply,
    Nat.factorization_pow, Nat.factorization_pow,
    Finsupp.smul_apply, Finsupp.smul_apply, smul_eq_mul, smul_eq_mul,
    Nat.Prime.factorization_self (by decide : Nat.Prime 7),
    Nat.factorization_eq_zero_of_not_dvd (by decide : ¬7 ∣ 15)] at h1
  omega

/-- **Unconditional `n^(1/4)` Half-Gap Theorem on `{7, 28, 15, 60}`**:
If all four shifts `{7, 28, 15, 60}` are semiprime, at least one of their prime half-gaps
strictly exceeds `(n / 60)^(1/4)` (zero square-family exception, since `7 u^2 ≠ 15 v^2`!). -/
theorem pair_7_28_15_60_gap {n p₁ q₁ p₂ q₂ p₃ q₃ p₄ q₄ : ℕ} (hn : 0 < n)
    (hp₁ : p₁.Prime) (hq₁ : q₁.Prime) (hp₁2 : 2 < p₁) (h1 : p₁ < q₁)
    (hp₂ : p₂.Prime) (hq₂ : q₂.Prime) (hp₂2 : 2 < p₂) (h2 : p₂ < q₂)
    (hp₃ : p₃.Prime) (hq₃ : q₃.Prime) (hp₃2 : 2 < p₃) (h3 : p₃ < q₃)
    (hp₄ : p₄.Prime) (hq₄ : q₄.Prime) (hp₄2 : 2 < p₄) (h4 : p₄ < q₄)
    (heq₁ : n = 7 + 7 * (p₁ * q₁)) (heq₂ : n = 28 + 28 * (p₂ * q₂))
    (heq₃ : n = 15 + 15 * (p₃ * q₃)) (heq₄ : n = 60 + 60 * (p₄ * q₄)) :
    n < 60 * (max (max ((q₁ - p₁) / 2) ((q₂ - p₂) / 2))
                  (max ((q₃ - p₃) / 2) ((q₄ - p₄) / 2))) ^ 4 := by
  let D1 := max ((q₁ - p₁) / 2) ((q₂ - p₂) / 2)
  let D2 := max ((q₃ - p₃) / 2) ((q₄ - p₄) / 2)
  rcases quadruple_shift_gap (by decide : 0 < 7) hp₁ hq₁ hp₁2 h1 hp₂ hq₂ hp₂2 h2 heq₁ heq₂ with
    ⟨u, hu, _, _⟩ | hg1
  · rcases quadruple_shift_gap (by decide : 0 < 15) hp₃ hq₃ hp₃2 h3 hp₄ hq₄ hp₄2 h4 heq₃ heq₄ with
      ⟨v, hv, _, _⟩ | hg2
    · have hu0 : 0 < u := by by_contra! h; rw [show u = 0 by omega] at hu; simp at hu; omega
      exact (not_sq_7_15 hu0 (hu.symm.trans hv)).elim
    · exact lt_of_lt_of_le hg2 (Nat.mul_le_mul_left 60 (Nat.pow_le_pow_left (le_max_right D1 D2) 4))
  · have hle : 28 * D1 ^ 4 ≤ 60 * (max D1 D2) ^ 4 :=
      Nat.mul_le_mul (by decide) (Nat.pow_le_pow_left (le_max_left D1 D2) 4)
    exact lt_of_lt_of_le hg1 hle

set_option maxHeartbeats 1200000 in
/-- **Unconditional `n^(1/8)` Four-Square-Product Half-Gap Theorem**:
For ANY four positive shifts `c₁, c₂, c₃, c₄ ≤ 42` whose product is a square (`c₁ c₂ c₃ c₄ = C^2`)
and NO pairwise product `cᵢ cⱼ` (`i < j`) is a square (e.g. ANY two doubling pairs among
`{(7,14), (15,30), (21,42)}`), if all four are semiprime `n - cᵢ = cᵢ pᵢ qᵢ`, then
`n ≤ 10^10 * (max dᵢ)^8` unconditionally (with zero square-family exceptions!). -/
theorem four_square_product_gap {n c₁ c₂ c₃ c₄ C p₁ q₁ p₂ q₂ p₃ q₃ p₄ q₄ : ℕ}
    (hc₁ : 0 < c₁) (hc₂ : 0 < c₂) (hc₃ : 0 < c₃) (hc₄ : 0 < c₄)
    (hle₁ : c₁ ≤ 42) (hle₂ : c₂ ≤ 42) (hle₃ : c₃ ≤ 42) (hle₄ : c₄ ≤ 42)
    (hprod_sq : c₁ * c₂ * c₃ * c₄ = C ^ 2)
    (hns12 : ¬IsSquare (c₁ * c₂)) (hns13 : ¬IsSquare (c₁ * c₃)) (hns14 : ¬IsSquare (c₁ * c₄))
    (hns23 : ¬IsSquare (c₂ * c₃)) (hns24 : ¬IsSquare (c₂ * c₄)) (hns34 : ¬IsSquare (c₃ * c₄))
    (hp₁ : p₁.Prime) (hq₁ : q₁.Prime) (hp₁2 : 2 < p₁) (h1 : p₁ < q₁)
    (hp₂ : p₂.Prime) (hq₂ : q₂.Prime) (hp₂2 : 2 < p₂) (h2 : p₂ < q₂)
    (hp₃ : p₃.Prime) (hq₃ : q₃.Prime) (hp₃2 : 2 < p₃) (h3 : p₃ < q₃)
    (hp₄ : p₄.Prime) (hq₄ : q₄.Prime) (hp₄2 : 2 < p₄) (h4 : p₄ < q₄)
    (heq₁ : n = c₁ + c₁ * (p₁ * q₁)) (heq₂ : n = c₂ + c₂ * (p₂ * q₂))
    (heq₃ : n = c₃ + c₃ * (p₃ * q₃)) (heq₄ : n = c₄ + c₄ * (p₄ * q₄)) :
    n ≤ 10 ^ 10 * (max (max ((q₁ - p₁) / 2) ((q₂ - p₂) / 2))
                       (max ((q₃ - p₃) / 2) ((q₄ - p₄) / 2))) ^ 8 := by
  obtain ⟨a₁, d₁, hd₁, _, hd₁_eq, hsq₁⟩ := odd_semiprime_sq_diff hp₁ hq₁ hp₁2 h1
  obtain ⟨a₂, d₂, hd₂, _, hd₂_eq, hsq₂⟩ := odd_semiprime_sq_diff hp₂ hq₂ hp₂2 h2
  obtain ⟨a₃, d₃, hd₃, _, hd₃_eq, hsq₃⟩ := odd_semiprime_sq_diff hp₃ hq₃ hp₃2 h3
  obtain ⟨a₄, d₄, hd₄, _, hd₄_eq, hsq₄⟩ := odd_semiprime_sq_diff hp₄ hq₄ hp₄2 h4
  let α₁ : ℤ := (c₁ : ℤ) * ((d₁ : ℤ) ^ 2 - 1)
  let α₂ : ℤ := (c₂ : ℤ) * ((d₂ : ℤ) ^ 2 - 1)
  let α₃ : ℤ := (c₃ : ℤ) * ((d₃ : ℤ) ^ 2 - 1)
  let α₄ : ℤ := (c₄ : ℤ) * ((d₄ : ℤ) ^ 2 - 1)
  have hα₁_nn : 0 ≤ α₁ := mul_nonneg (Nat.cast_nonneg _) (sub_nonneg.mpr (one_le_pow₀ (by omega : 1 ≤ (d₁ : ℤ))))
  have hα₂_nn : 0 ≤ α₂ := mul_nonneg (Nat.cast_nonneg _) (sub_nonneg.mpr (one_le_pow₀ (by omega : 1 ≤ (d₂ : ℤ))))
  have hα₃_nn : 0 ≤ α₃ := mul_nonneg (Nat.cast_nonneg _) (sub_nonneg.mpr (one_le_pow₀ (by omega : 1 ≤ (d₃ : ℤ))))
  have hα₄_nn : 0 ≤ α₄ := mul_nonneg (Nat.cast_nonneg _) (sub_nonneg.mpr (one_le_pow₀ (by omega : 1 ≤ (d₄ : ℤ))))
  have hE1 : (n : ℤ) + α₁ = (c₁ : ℤ) * (a₁ : ℤ) ^ 2 := by
    have : n + c₁ * d₁ ^ 2 = c₁ + c₁ * a₁ ^ 2 := by rw [heq₁, ← hsq₁]; ring
    dsimp [α₁]; zify at this ⊢; linarith only [this]
  have hE2 : (n : ℤ) + α₂ = (c₂ : ℤ) * (a₂ : ℤ) ^ 2 := by
    have : n + c₂ * d₂ ^ 2 = c₂ + c₂ * a₂ ^ 2 := by rw [heq₂, ← hsq₂]; ring
    dsimp [α₂]; zify at this ⊢; linarith only [this]
  have hE3 : (n : ℤ) + α₃ = (c₃ : ℤ) * (a₃ : ℤ) ^ 2 := by
    have : n + c₃ * d₃ ^ 2 = c₃ + c₃ * a₃ ^ 2 := by rw [heq₃, ← hsq₃]; ring
    dsimp [α₃]; zify at this ⊢; linarith only [this]
  have hE4 : (n : ℤ) + α₄ = (c₄ : ℤ) * (a₄ : ℤ) ^ 2 := by
    have : n + c₄ * d₄ ^ 2 = c₄ + c₄ * a₄ ^ 2 := by rw [heq₄, ← hsq₄]; ring
    dsimp [α₄]; zify at this ⊢; linarith only [this]
  -- Pairwise distinctness of `α₁, α₂, α₃, α₄` (since `cᵢ * cⱼ` is never a square!):
  have hne_of_nsq : ∀ {x y u v : ℕ} {β γ : ℤ}, 0 < x → 0 < y → 0 < u → ¬IsSquare (x * y) →
      (n : ℤ) + β = (x : ℤ) * (u : ℤ) ^ 2 → (n : ℤ) + γ = (y : ℤ) * (v : ℤ) ^ 2 → β ≠ γ := by
    intro x y u v β γ hx hy hu hnsq hxE hyE hbg
    rw [hbg] at hxE
    have hEq : x * u ^ 2 = y * v ^ 2 := by exact_mod_cast (hxE.symm.trans hyE)
    -- Multiply by `x`: `(x * u)^2 = (x * y) * v^2` ⇒ `x * y` is a square!
    have hmul : (x * y) * v ^ 2 = (x * u) ^ 2 := by
      calc (x * y) * v ^ 2 = x * (y * v ^ 2) := by ring
        _ = x * (x * u ^ 2) := by rw [← hEq]
        _ = (x * u) ^ 2 := by ring
    have hv0 : v ≠ 0 := by
      intro hv; rw [hv] at hmul; simp at hmul
      have hxu0 : x * u = 0 := eq_zero_of_pow_eq_zero hmul.symm
      rcases mul_eq_zero.mp hxu0 with h | h <;> omega
    apply hnsq
    -- Every prime has even valuation in `x * y` since `(x*y) * v^2 = (x*u)^2`!
    have hxy0 : x * y ≠ 0 := Nat.mul_ne_zero hx.ne' hy.ne'
    let r := ∏ p ∈ (x * y).primeFactors, p ^ ((x * y).factorization p / 2)
    refine ⟨r, ?_⟩
    rw [← pow_two]
    conv_lhs => rw [Nat.prod_primeFactors_pow_factorization hxy0]
    dsimp only [r]
    rw [← Finset.prod_pow]
    apply Finset.prod_congr rfl
    intro p _
    rw [← pow_mul]
    congr 1
    have hfac := congrArg (fun m => (Nat.factorization m) p) hmul
    rw [Nat.factorization_mul hxy0 (pow_ne_zero 2 hv0), Finsupp.add_apply,
      Nat.factorization_pow, Nat.factorization_pow, Finsupp.smul_apply, Finsupp.smul_apply,
      smul_eq_mul, smul_eq_mul] at hfac
    omega
  have ha₁0 : 0 < a₁ := by omega
  have ha₂0 : 0 < a₂ := by omega
  have ha₃0 : 0 < a₃ := by omega
  have hα12 : α₁ ≠ α₂ := hne_of_nsq hc₁ hc₂ ha₁0 hns12 hE1 hE2
  have hα13 : α₁ ≠ α₃ := hne_of_nsq hc₁ hc₃ ha₁0 hns13 hE1 hE3
  have hα14 : α₁ ≠ α₄ := hne_of_nsq hc₁ hc₄ ha₁0 hns14 hE1 hE4
  have hα23 : α₂ ≠ α₃ := hne_of_nsq hc₂ hc₃ ha₂0 hns23 hE2 hE3
  have hα24 : α₂ ≠ α₄ := hne_of_nsq hc₂ hc₄ ha₂0 hns24 hE2 hE4
  have hα34 : α₃ ≠ α₄ := hne_of_nsq hc₃ hc₄ ha₃0 hns34 hE3 hE4
  -- Degree-4 Runge identity:
  -- `(8*Y)^2 - (8*n^2 + 4*e₁*n + (4*e₂ - e₁^2))^2 = R₁*n + R₀`
  let Y : ℤ := (C : ℤ) * (a₁ : ℤ) * (a₂ : ℤ) * (a₃ : ℤ) * (a₄ : ℤ)
  have hY2 : ((n : ℤ) + α₁) * ((n : ℤ) + α₂) * ((n : ℤ) + α₃) * ((n : ℤ) + α₄) = Y ^ 2 := by
    rw [hE1, hE2, hE3, hE4]
    have hC2 : (c₁ : ℤ) * (c₂ : ℤ) * (c₃ : ℤ) * (c₄ : ℤ) = (C : ℤ) ^ 2 := by exact_mod_cast hprod_sq
    dsimp [Y]
    linear_combination ((a₁ : ℤ) ^ 2 * (a₂ : ℤ) ^ 2 * (a₃ : ℤ) ^ 2 * (a₄ : ℤ) ^ 2) * hC2
  let e₁ : ℤ := α₁ + α₂ + α₃ + α₄
  let e₂ : ℤ := α₁ * α₂ + α₁ * α₃ + α₁ * α₄ + α₂ * α₃ + α₂ * α₄ + α₃ * α₄
  let e₃ : ℤ := α₁ * α₂ * α₃ + α₁ * α₂ * α₄ + α₁ * α₃ * α₄ + α₂ * α₃ * α₄
  let e₄ : ℤ := α₁ * α₂ * α₃ * α₄
  let Q : ℤ := 8 * (n : ℤ) ^ 2 + 4 * e₁ * (n : ℤ) + (4 * e₂ - e₁ ^ 2)
  let R₁ : ℤ := 64 * e₃ - 32 * e₁ * e₂ + 8 * e₁ ^ 3
  let R₀ : ℤ := 64 * e₄ - (4 * e₂ - e₁ ^ 2) ^ 2
  have hrunge : (8 * Y - Q) * (8 * Y + Q) = R₁ * (n : ℤ) + R₀ := by
    have hexp : ((n : ℤ) + α₁) * ((n : ℤ) + α₂) * ((n : ℤ) + α₃) * ((n : ℤ) + α₄) =
        (n : ℤ) ^ 4 + e₁ * (n : ℤ) ^ 3 + e₂ * (n : ℤ) ^ 2 + e₃ * (n : ℤ) + e₄ := by
      dsimp [e₁, e₂, e₃, e₄]; ring
    dsimp [Q, R₁, R₀]
    linear_combination 64 * (hY2.symm.trans hexp)
  -- Show `R₁` and `R₀` cannot BOTH be 0 (because `α₁, α₂, α₃, α₄` are pairwise distinct)!
  have hR_not_both : ¬(R₁ = 0 ∧ R₀ = 0) := by
    rintro ⟨hR1, hR0⟩
    have hfac1 : R₁ = 8 * (α₁ + α₂ - α₃ - α₄) * (α₁ + α₃ - α₂ - α₄) * (α₁ + α₄ - α₂ - α₃) := by
      dsimp [R₁, e₁, e₂, e₃]; ring
    rw [hfac1] at hR1
    rcases mul_eq_zero.mp hR1 with h12 | h3
    · rcases mul_eq_zero.mp h12 with h1' | h2'
      · rcases mul_eq_zero.mp h1' with h8 | h1''
        · norm_num at h8
        · have h4eq : α₄ = α₁ + α₂ - α₃ := by linarith only [h1'']
          rw [show R₀ = -16 * ((α₁ - α₃) * (α₂ - α₃)) ^ 2 by dsimp [R₀, e₁, e₂, e₄]; rw [h4eq]; ring] at hR0
          have h0 : (α₁ - α₃) * (α₂ - α₃) = 0 := by nlinarith only [hR0]
          rcases mul_eq_zero.mp h0 with h | h
          · exact hα13 (sub_eq_zero.mp h)
          · exact hα23 (sub_eq_zero.mp h)
      · have h4eq : α₄ = α₁ + α₃ - α₂ := by linarith only [h2']
        rw [show R₀ = -16 * ((α₁ - α₂) * (α₃ - α₂)) ^ 2 by dsimp [R₀, e₁, e₂, e₄]; rw [h4eq]; ring] at hR0
        have h0 : (α₁ - α₂) * (α₃ - α₂) = 0 := by nlinarith only [hR0]
        rcases mul_eq_zero.mp h0 with h | h
        · exact hα12 (sub_eq_zero.mp h)
        · exact hα23 (sub_eq_zero.mp h).symm
    · have h4eq : α₄ = α₂ + α₃ - α₁ := by linarith only [h3]
      rw [show R₀ = -16 * ((α₂ - α₁) * (α₃ - α₁)) ^ 2 by dsimp [R₀, e₁, e₂, e₄]; rw [h4eq]; ring] at hR0
      have h0 : (α₂ - α₁) * (α₃ - α₁) = 0 := by nlinarith only [hR0]
      rcases mul_eq_zero.mp h0 with h | h
      · exact hα12 (sub_eq_zero.mp h).symm
      · exact hα13 (sub_eq_zero.mp h).symm
  -- Size bounds in terms of `D = max(d₁, d₂, d₃, d₄) ≥ 1`:
  let Dnat : ℕ := max (max d₁ d₂) (max d₃ d₄)
  let D : ℤ := (Dnat : ℤ)
  have hD1 : 1 ≤ D := by
    have : 1 ≤ Dnat := le_trans hd₁ (le_trans (le_max_left _ _) (le_max_left _ _))
    dsimp [D]; exact_mod_cast this
  let M : ℤ := 42 * D ^ 2
  have hM_nn : 0 ≤ M := by dsimp [M]; positivity
  have hα_le : ∀ {c d : ℕ}, c ≤ 42 → d ≤ Dnat → (c : ℤ) * ((d : ℤ) ^ 2 - 1) ≤ M := by
    intro c d hc hd
    have hdD : (d : ℤ) ≤ D := by dsimp [D]; exact_mod_cast hd
    have hsq : (d : ℤ) ^ 2 ≤ D ^ 2 := pow_le_pow_left₀ (Nat.cast_nonneg _) hdD 2
    have hsub : (d : ℤ) ^ 2 - 1 ≤ D ^ 2 := by linarith only [hsq]
    have hcZ : (c : ℤ) ≤ 42 := by exact_mod_cast hc
    dsimp [M]
    calc (c : ℤ) * ((d : ℤ) ^ 2 - 1) ≤ (c : ℤ) * D ^ 2 :=
          mul_le_mul_of_nonneg_left hsub (Nat.cast_nonneg _)
      _ ≤ 42 * D ^ 2 := mul_le_mul_of_nonneg_right hcZ (sq_nonneg D)
  have hα₁_le : α₁ ≤ M := hα_le hle₁ (le_trans (le_max_left _ _) (le_max_left _ _))
  have hα₂_le : α₂ ≤ M := hα_le hle₂ (le_trans (le_max_right _ _) (le_max_left _ _))
  have hα₃_le : α₃ ≤ M := hα_le hle₃ (le_trans (le_max_left _ _) (le_max_right _ _))
  have hα₄_le : α₄ ≤ M := hα_le hle₄ (le_trans (le_max_right _ _) (le_max_right _ _))
  have hmul2 : ∀ {x y : ℤ}, 0 ≤ x → 0 ≤ y → x ≤ M → y ≤ M → x * y ≤ M ^ 2 := fun _ hy hx hyM => by
    rw [pow_two]; exact mul_le_mul hx hyM hy hM_nn
  have hmul3 : ∀ {x y z : ℤ}, 0 ≤ x → 0 ≤ y → 0 ≤ z → x ≤ M → y ≤ M → z ≤ M → x * y * z ≤ M ^ 3 :=
    fun hx hy hz hxM hyM hzM => by
      rw [pow_succ]; exact mul_le_mul (hmul2 hx hy hxM hyM) hzM hz (pow_nonneg hM_nn 2)
  have he₁_nn : 0 ≤ e₁ := by dsimp [e₁]; linarith only [hα₁_nn, hα₂_nn, hα₃_nn, hα₄_nn]
  have he₁_le : e₁ ≤ 4 * M := by dsimp [e₁]; linarith only [hα₁_le, hα₂_le, hα₃_le, hα₄_le]
  have he₂_nn : 0 ≤ e₂ := by dsimp [e₂]; positivity
  have he₂_le : e₂ ≤ 6 * M ^ 2 := by
    dsimp [e₂]
    linarith only [hmul2 hα₁_nn hα₂_nn hα₁_le hα₂_le, hmul2 hα₁_nn hα₃_nn hα₁_le hα₃_le,
      hmul2 hα₁_nn hα₄_nn hα₁_le hα₄_le, hmul2 hα₂_nn hα₃_nn hα₂_le hα₃_le,
      hmul2 hα₂_nn hα₄_nn hα₂_le hα₄_le, hmul2 hα₃_nn hα₄_nn hα₃_le hα₄_le]
  have he₃_nn : 0 ≤ e₃ := by dsimp [e₃]; positivity
  have he₃_le : e₃ ≤ 4 * M ^ 3 := by
    dsimp [e₃]
    linarith only [hmul3 hα₁_nn hα₂_nn hα₃_nn hα₁_le hα₂_le hα₃_le,
      hmul3 hα₁_nn hα₂_nn hα₄_nn hα₁_le hα₂_le hα₄_le,
      hmul3 hα₁_nn hα₃_nn hα₄_nn hα₁_le hα₃_le hα₄_le,
      hmul3 hα₂_nn hα₃_nn hα₄_nn hα₂_le hα₃_le hα₄_le]
  have he₄_nn : 0 ≤ e₄ := by dsimp [e₄]; positivity
  have he₄_le : e₄ ≤ M ^ 4 := by
    dsimp [e₄]
    have h123 := hmul3 hα₁_nn hα₂_nn hα₃_nn hα₁_le hα₂_le hα₃_le
    rw [show M ^ 4 = M ^ 3 * M by ring]
    exact mul_le_mul h123 hα₄_le hα₄_nn (pow_nonneg hM_nn 3)
  have hM3 : M ^ 3 = 74088 * D ^ 6 := by dsimp [M]; ring
  have hM4 : M ^ 4 = 3111696 * D ^ 8 := by dsimp [M]; ring
  have hD6 : 0 ≤ D ^ 6 := pow_nonneg (by linarith only [hD1]) 6
  have hD8 : 0 ≤ D ^ 8 := pow_nonneg (by linarith only [hD1]) 8
  have hR₁_abs : |R₁| ≤ 10 ^ 8 * D ^ 6 := by
    dsimp [R₁]; rw [abs_le]
    have he13 : e₁ ^ 3 ≤ 64 * M ^ 3 := by
      have := pow_le_pow_left₀ he₁_nn he₁_le 3
      linarith only [this, show (4 * M) ^ 3 = 64 * M ^ 3 by ring]
    have he12 : e₁ * e₂ ≤ 24 * M ^ 3 := by
      have := mul_le_mul he₁_le he₂_le he₂_nn (by positivity : 0 ≤ 4 * M)
      linarith only [this, show 4 * M * (6 * M ^ 2) = 24 * M ^ 3 by ring]
    have he12_nn : 0 ≤ e₁ * e₂ := mul_nonneg he₁_nn he₂_nn
    have he13_nn : 0 ≤ e₁ ^ 3 := pow_nonneg he₁_nn 3
    constructor <;> linarith only [he₃_nn, he₃_le, he12, he12_nn, he13, he13_nn, hM3, hD6]
  have hR₀_abs : |R₀| ≤ 10 ^ 10 * D ^ 8 := by
    dsimp [R₀]; rw [abs_le]
    have he1_sq : e₁ ^ 2 ≤ 16 * M ^ 2 := by
      have := pow_le_pow_left₀ he₁_nn he₁_le 2
      linarith only [this, show (4 * M) ^ 2 = 16 * M ^ 2 by ring]
    have hmid_lo : -(24 * M ^ 2) ≤ 4 * e₂ - e₁ ^ 2 := by
      linarith only [he₂_nn, he1_sq, pow_nonneg hM_nn 2]
    have hmid_hi : 4 * e₂ - e₁ ^ 2 ≤ 24 * M ^ 2 := by
      linarith only [he₂_le, pow_nonneg he₁_nn 2]
    have hmid_sq : (4 * e₂ - e₁ ^ 2) ^ 2 ≤ 576 * M ^ 4 := by
      have : |4 * e₂ - e₁ ^ 2| ≤ 24 * M ^ 2 := abs_le.mpr ⟨hmid_lo, hmid_hi⟩
      have hsq := pow_le_pow_left₀ (abs_nonneg _) this 2
      rw [sq_abs] at hsq
      linarith only [hsq, show (24 * M ^ 2) ^ 2 = 576 * M ^ 4 by ring]
    have hmid_nn : 0 ≤ (4 * e₂ - e₁ ^ 2) ^ 2 := sq_nonneg _
    constructor <;> linarith only [he₄_nn, he₄_le, hmid_sq, hmid_nn, hM4, hD8]
  -- Case split on `R₁ * n + R₀ = 0` vs `≠ 0`!
  by_contra! hbig
  rw [← hd₁_eq, ← hd₂_eq, ← hd₃_eq, ← hd₄_eq] at hbig
  have hbigZ : 10 ^ 10 * D ^ 8 < (n : ℤ) := by dsimp [D, Dnat]; exact_mod_cast hbig
  by_cases hzero : R₁ * (n : ℤ) + R₀ = 0
  · have hR1_ne : R₁ ≠ 0 := fun h => hR_not_both ⟨h, by rw [h, zero_mul, zero_add] at hzero; exact hzero⟩
    have h1 : 1 ≤ |R₁| := Int.one_le_abs hR1_ne
    have h2 : |R₁| * (n : ℤ) = |R₀| := by
      have habs_n : |(n : ℤ)| = (n : ℤ) := abs_of_nonneg (Nat.cast_nonneg n)
      calc |R₁| * (n : ℤ) = |R₁| * |(n : ℤ)| := by rw [habs_n]
        _ = |R₁ * (n : ℤ)| := (abs_mul R₁ (n : ℤ)).symm
        _ = |-R₀| := by rw [show R₁ * (n : ℤ) = -R₀ by linarith only [hzero]]
        _ = |R₀| := abs_neg R₀
    have : (n : ℤ) ≤ |R₀| := by nlinarith only [h1, h2, Nat.cast_nonneg (α := ℤ) n]
    linarith only [this, hR₀_abs, hbigZ]
  · have hQ_low : 4 * (n : ℤ) ^ 2 ≤ Q := by
      dsimp [Q]
      have he1_sq : e₁ ^ 2 ≤ 16 * M ^ 2 := by
        have := pow_le_pow_left₀ he₁_nn he₁_le 2; linarith only [this, show (4 * M) ^ 2 = 16 * M ^ 2 by ring]
      have hM2 : M ^ 2 = 1764 * D ^ 4 := by dsimp [M]; ring
      have hD4_le_D8 : D ^ 4 ≤ D ^ 8 := pow_le_pow_right₀ hD1 (by decide)
      have he1_lt_n : e₁ ^ 2 < (n : ℤ) := by linarith only [he1_sq, hM2, hD4_le_D8, hD8, hbigZ]
      have hn_pos : 1 ≤ (n : ℤ) := by linarith only [hbigZ, one_le_pow₀ hD1 (n := 8)]
      have hn_sq : (n : ℤ) ≤ (n : ℤ) ^ 2 := by nlinarith only [hn_pos]
      have he1n_nn : 0 ≤ 4 * e₁ * (n : ℤ) := by positivity
      linarith only [he1_lt_n, hn_sq, he1n_nn, he₂_nn]
    have hdiff_ne : 8 * Y - Q ≠ 0 := by intro h; rw [h, zero_mul] at hrunge; exact hzero hrunge.symm
    have h1 : 1 ≤ |8 * Y - Q| := Int.one_le_abs hdiff_ne
    have hY_nn : 0 ≤ Y := by dsimp [Y]; positivity
    have hQ_pos : 0 < Q := by
      have hn_pos : 1 ≤ (n : ℤ) := by linarith only [hbigZ, one_le_pow₀ hD1 (n := 8)]
      nlinarith only [hQ_low, hn_pos]
    have hQ_le : Q ≤ |R₁ * (n : ℤ) + R₀| := by
      have hpos_sum : 0 < 8 * Y + Q := by linarith only [hY_nn, hQ_pos]
      have : Q ≤ |8 * Y - Q| * (8 * Y + Q) :=
        le_trans (by linarith only [hY_nn]) (le_mul_of_one_le_left hpos_sum.le h1)
      rw [← abs_of_pos hpos_sum, ← abs_mul, hrunge] at this
      exact this
    have hrhs_le : |R₁ * (n : ℤ) + R₀| ≤ 10 ^ 8 * D ^ 6 * (n : ℤ) + 10 ^ 10 * D ^ 8 := by
      have habs_n : |(n : ℤ)| = (n : ℤ) := abs_of_nonneg (Nat.cast_nonneg n)
      calc |R₁ * (n : ℤ) + R₀| ≤ |R₁ * (n : ℤ)| + |R₀| := abs_add_le _ _
        _ = |R₁| * (n : ℤ) + |R₀| := by rw [abs_mul, habs_n]
        _ ≤ 10 ^ 8 * D ^ 6 * (n : ℤ) + 10 ^ 10 * D ^ 8 :=
            add_le_add (mul_le_mul_of_nonneg_right hR₁_abs (Nat.cast_nonneg n)) hR₀_abs
    have hD6_le : 10 ^ 8 * D ^ 6 ≤ 10 ^ 10 * D ^ 8 := by
      have h68 : D ^ 6 ≤ D ^ 8 := pow_le_pow_right₀ hD1 (show 6 ≤ 8 by decide)
      linarith only [h68, hD6, hD8]
    have hn_pos : (0 : ℤ) < (n : ℤ) := by linarith only [hbigZ, one_le_pow₀ hD1 (n := 8)]
    have h1' : 10 ^ 8 * D ^ 6 * (n : ℤ) < (n : ℤ) * (n : ℤ) :=
      mul_lt_mul_of_pos_right (lt_of_le_of_lt hD6_le hbigZ) hn_pos
    have h2' : (n : ℤ) ≤ (n : ℤ) ^ 2 := by nlinarith only [hn_pos]
    linarith only [hQ_low, hQ_le, hrhs_le, hbigZ, h1', h2', show (n : ℤ) * (n : ℤ) = (n : ℤ) ^ 2 by ring]

/-- Explicit instantiation of `four_square_product_gap` on ALL THREE pairs of doubling pairs
`{7,14,15,30}`, `{7,14,21,42}`, and `{15,30,21,42}`! -/
theorem doubling_pairs_gap {n h₁ h₂ p₁ q₁ p₂ q₂ p₃ q₃ p₄ q₄ : ℕ}
    (hh₁ : h₁ ∈ ({7, 15, 21} : Finset ℕ)) (hh₂ : h₂ ∈ ({7, 15, 21} : Finset ℕ)) (hne : h₁ ≠ h₂)
    (hp₁ : p₁.Prime) (hq₁ : q₁.Prime) (hp₁2 : 2 < p₁) (h1 : p₁ < q₁)
    (hp₂ : p₂.Prime) (hq₂ : q₂.Prime) (hp₂2 : 2 < p₂) (h2 : p₂ < q₂)
    (hp₃ : p₃.Prime) (hq₃ : q₃.Prime) (hp₃2 : 2 < p₃) (h3 : p₃ < q₃)
    (hp₄ : p₄.Prime) (hq₄ : q₄.Prime) (hp₄2 : 2 < p₄) (h4 : p₄ < q₄)
    (heq₁ : n = h₁ + h₁ * (p₁ * q₁)) (heq₂ : n = 2 * h₁ + 2 * h₁ * (p₂ * q₂))
    (heq₃ : n = h₂ + h₂ * (p₃ * q₃)) (heq₄ : n = 2 * h₂ + 2 * h₂ * (p₄ * q₄)) :
    n ≤ 10 ^ 10 * (max (max ((q₁ - p₁) / 2) ((q₂ - p₂) / 2))
                       (max ((q₃ - p₃) / 2) ((q₄ - p₄) / 2))) ^ 8 := by
  have hns : ∀ a b : ℕ, a ∈ ({7, 15, 21} : Finset ℕ) → b ∈ ({7, 15, 21} : Finset ℕ) → a ≠ b →
      ¬IsSquare (a * (2 * a)) ∧ ¬IsSquare (a * b) ∧ ¬IsSquare (a * (2 * b)) ∧
      ¬IsSquare ((2 * a) * b) ∧ ¬IsSquare ((2 * a) * (2 * b)) ∧ ¬IsSquare (b * (2 * b)) := by
    intro a b ha hb hab
    have hnot : ∀ m ∈ ({98, 105, 147, 210, 294, 315, 420, 450, 588, 630, 882, 1260} : Finset ℕ),
        ¬IsSquare m := by
      intro m hm ⟨r, hr⟩
      have hrle : r ≤ 36 := by
        have hle : ∀ x ∈ ({98, 105, 147, 210, 294, 315, 420, 450, 588, 630, 882, 1260} : Finset ℕ),
            x ≤ 1260 := by decide
        have := hle m hm
        nlinarith
      have hchk : ∀ m ∈ ({98, 105, 147, 210, 294, 315, 420, 450, 588, 630, 882, 1260} : Finset ℕ),
          ∀ r : Fin 37, m ≠ r.val * r.val := by decide
      exact hchk m hm ⟨r, by omega⟩ hr
    simp only [mem_insert, mem_singleton] at ha hb
    rcases ha with rfl | rfl | rfl <;> rcases hb with rfl | rfl | rfl <;> try exact absurd rfl hab
    all_goals exact ⟨hnot _ (by decide), hnot _ (by decide), hnot _ (by decide),
      hnot _ (by decide), hnot _ (by decide), hnot _ (by decide)⟩
  obtain ⟨h12, h13, h14, h23, h24, h34⟩ := hns h₁ h₂ hh₁ hh₂ hne
  have hbnd : ∀ t ∈ ({7, 15, 21} : Finset ℕ), 0 < t ∧ t ≤ 21 := by decide
  obtain ⟨h1pos, h1le⟩ := hbnd h₁ hh₁
  obtain ⟨h2pos, h2le⟩ := hbnd h₂ hh₂
  exact four_square_product_gap (C := 2 * h₁ * h₂) h1pos (by omega) h2pos (by omega)
    (by omega) (by omega) (by omega) (by omega) (by ring)
    h12 h13 h14 h23 h24 h34
    hp₁ hq₁ hp₁2 h1 hp₂ hq₂ hp₂2 h2 hp₃ hq₃ hp₃2 h3 hp₄ hq₄ hp₄2 h4 heq₁ heq₂ heq₃ heq₄

end Erdos647Expanded

#print axioms Erdos647Expanded.nine_shapes
#print axioms Erdos647Expanded.cube_primes_five
#print axioms Erdos647Expanded.no_paired_odd_powers
#print axioms Erdos647Expanded.twenty_seven_cube_root_primes
#print axioms Erdos647Expanded.thirty_six_fifth_root_primes
#print axioms Erdos647Expanded.quadruple_shift_gap
#print axioms Erdos647Expanded.pair_7_28_15_60_gap
#print axioms Erdos647Expanded.four_square_product_gap
#print axioms Erdos647Expanded.doubling_pairs_gap
