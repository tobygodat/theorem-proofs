import OMAReductions.R_Erdos647_erdos_647_R1

/-! The complete small-divisor period and its square shell for Erdős problem 647. -/

open Finset ArithmeticFunction
open scoped BigOperators

namespace Erdos647SquareShell

def period (D : ℕ) : ℕ := (Icc 1 D).lcm id

def smallDivisors (D : ℕ) (t : ℤ) : Finset ℕ :=
  (Icc 1 D).filter (fun d => (d : ℤ) ∣ t)

def B (D : ℕ) (t : ℤ) : ℕ := (smallDivisors D t).card

def C (D : ℕ) (t : ℤ) : ℕ :=
  2 * B D t - if Int.ModEq (period D) t ((D^2 : ℕ) : ℤ) then 1 else 0

def S (D : ℕ) (n : ℤ) : Prop := ∀ k : ℕ, 0 < k → C D (n-k) ≤ k+2

def passes (n : ℕ) : Prop := ∀ k : ℕ, 0 < k → k < n → sigma 0 (n-k) ≤ k+2

private theorem dvdPeriod {d D : ℕ} (hd : 0 < d) (hle : d ≤ D) : d ∣ period D :=
  Finset.dvd_lcm (f := id) (mem_Icc.mpr ⟨hd,hle⟩)

private theorem periodPos (D : ℕ) : 0 < period D :=
  Nat.pos_of_ne_zero <| Finset.lcm_ne_zero_iff.mpr fun x h =>
    show x ≠ 0 by have := (mem_Icc.mp h).1; omega

theorem periodLarge {D : ℕ} (hD : 16 ≤ D) : (D+1)^2 < period D := by
  let a := 3*((D-2)/3)+1
  have ha : 10 ≤ a := by dsimp [a]; omega
  have haD : a+1 ≤ D := by dsimp [a]; omega
  have hDa : D ≤ a+3 := by dsimp [a]; omega
  have h1 : Nat.Coprime 3 a := Nat.prime_three.coprime_iff_not_dvd.mpr (by dsimp [a]; omega)
  have h2 : Nat.Coprime 3 (a+1) :=
    Nat.prime_three.coprime_iff_not_dvd.mpr (by dsimp [a]; omega)
  have h3 : Nat.Coprime a (a+1) := by simp
  have hd : 3*(a*(a+1)) ∣ period D :=
    (h1.mul_right h2).mul_dvd_of_dvd_of_dvd (dvdPeriod (by decide) (by omega))
      (h3.mul_dvd_of_dvd_of_dvd (dvdPeriod (by omega) (by omega))
        (dvdPeriod (by omega) haD))
  have hl := Nat.le_of_dvd (periodPos D) hd
  have hs : (D+1)^2 ≤ (a+4)^2 := Nat.pow_le_pow_left (by omega) 2
  nlinarith [Nat.mul_le_mul_left a ha]

theorem C_periodic {D : ℕ} {x y : ℤ} (h : Int.ModEq (period D) x y) : C D x = C D y := by
  have hb : smallDivisors D x = smallDivisors D y := by
    apply Finset.filter_congr
    intro d hd
    obtain ⟨hd1,hdD⟩ := mem_Icc.mp hd
    have hd' : (d : ℤ) ∣ (period D : ℤ) := by exact_mod_cast dvdPeriod hd1 hdD
    have he := h.of_dvd hd'
    simp only [← Int.modEq_zero_iff_dvd]
    exact ⟨fun hh => he.symm.trans hh, fun hh => he.trans hh⟩
  have he : Int.ModEq (period D) x ((D^2 : ℕ) : ℤ) ↔
      Int.ModEq (period D) y ((D^2 : ℕ) : ℤ) :=
    ⟨fun hh => h.symm.trans hh, fun hh => h.trans hh⟩
  simp only [C,B,hb,he]

theorem S_periodic {D : ℕ} {x y : ℤ} (h : Int.ModEq (period D) x y) : S D x ↔ S D y := by
  unfold S
  simp_rw [fun k : ℕ => C_periodic (h.sub (Int.ModEq.refl (k : ℤ)))]

private theorem B_le (D : ℕ) (t : ℤ) : B D t ≤ D := by
  simpa [B,smallDivisors] using
    (Finset.card_filter_le (Icc 1 D) (fun d : ℕ => (d : ℤ) ∣ t))

theorem C_le (D : ℕ) (t : ℤ) : C D t ≤ 2*D :=
  (Nat.sub_le _ _).trans (Nat.mul_le_mul_left 2 (B_le D t))

private theorem B_succ (D : ℕ) (t : ℤ) :
    B (D+1) t = B D t + if ((D+1 : ℕ) : ℤ) ∣ t then 1 else 0 := by
  have hr : Icc 1 (D+1) = insert (D+1) (Icc 1 D) := by
    ext x
    simp only [mem_Icc,mem_insert]
    omega
  simp only [B,smallDivisors,hr,Finset.filter_insert]
  by_cases h : ((D+1 : ℕ) : ℤ) ∣ t
  · rw [if_pos h,if_pos h,card_insert_of_notMem]
    exact fun hx => (Nat.not_succ_le_self D) (mem_Icc.mp (mem_filter.mp hx).1).2
  · rw [if_neg h,if_neg h,Nat.add_zero]

theorem C_mono (t : ℤ) : Monotone (fun D => C D t) := by
  apply monotone_nat_of_le_succ
  intro D
  have hforce : Int.ModEq (period (D+1)) t (((D+1)^2 : ℕ) : ℤ) → ((D+1 : ℕ) : ℤ) ∣ t := by
    intro h
    have hd : ((D+1 : ℕ) : ℤ) ∣ (period (D+1) : ℤ) := by
      exact_mod_cast dvdPeriod (show 0 < D+1 by omega) (le_refl (D+1))
    have hs : ((D+1 : ℕ) : ℤ) ∣ (((D+1)^2 : ℕ) : ℤ) := by
      exact_mod_cast dvd_pow_self (D+1) (by decide : 2 ≠ 0)
    exact Int.modEq_zero_iff_dvd.mp ((h.of_dvd hd).trans (Int.modEq_zero_iff_dvd.mpr hs))
  by_cases he : Int.ModEq (period (D+1)) t (((D+1)^2 : ℕ) : ℤ)
  · simp only [C,B_succ,if_pos he,if_pos (hforce he)]
    omega
  · simp only [C,B_succ,if_neg he,Nat.sub_zero]
    split_ifs <;> omega

theorem S_antitone {D E : ℕ} {n : ℤ} (hDE : D ≤ E) (h : S E n) : S D n :=
  fun k hk => (C_mono (n-k) hDE).trans (h k hk)

private theorem small_at_nat {D m : ℕ} (hm : 0 < m) :
    smallDivisors D m = m.divisors.filter (· ≤ D) := by
  ext d
  simp only [smallDivisors, mem_filter, mem_Icc, Int.natCast_dvd_natCast,
    Nat.mem_divisors, hm.ne', ne_eq, not_false_eq_true, and_true]
  constructor
  · rintro ⟨⟨_,hD⟩,hd⟩
    exact ⟨hd,hD⟩
  · rintro ⟨hd,hD⟩
    exact ⟨⟨Nat.pos_of_dvd_of_pos hd hm,hD⟩,hd⟩

private theorem countSum {D m : ℕ} (hm : 0 < m) :
    B D m = ∑ d ∈ m.divisors, (if d ≤ D then 1 else 0 : ℕ) := by
  rw [B,small_at_nat hm]
  simp

private theorem divisorPair {m d : ℕ} (hd : d ∈ m.divisors) : d*(m/d) = m :=
  Nat.mul_div_cancel' (Nat.mem_divisors.mp hd).1

private theorem pairCover {m D d : ℕ} (hm : m < (D+1)^2) (hd : d ∈ m.divisors) :
    d ≤ D ∨ m/d ≤ D := by
  by_contra! hh
  have hv := Nat.mul_le_mul hh.1 hh.2
  rw [divisorPair hd] at hv
  nlinarith

/-- In the upper shell the only pair with both coordinates at most D is (D,D). -/
private theorem pairOverlap {m D d : ℕ} (hlo : D^2 < m+D)
    (hd : d ∈ m.divisors) (hx : d ≤ D) (hy : m/d ≤ D) :
    d = D ∧ m = D^2 := by
  have hpair := divisorPair hd
  have equal {x y : ℕ} (h : x*y = m) (hx' : x ≤ D) (hy' : y ≤ D) : x = D := by
    by_contra! hne
    have hprod := Nat.mul_le_mul (show x+1 ≤ D by omega) (le_refl D)
    have hside := Nat.mul_le_mul_left x hy'
    nlinarith
  have h1 := equal hpair hx hy
  have h2 := equal (by simpa only [mul_comm] using hpair) hy hx
  exact ⟨h1,hpair.symm.trans ((congrArg₂ (· * ·) h1 h2).trans (pow_two D).symm)⟩

private theorem twiceB {D m : ℕ} (hm : 0 < m) :
    2*B D m = ∑ d ∈ m.divisors, ((if d ≤ D then 1 else 0 : ℕ) +
      (if m/d ≤ D then 1 else 0 : ℕ)) := by
  rw [sum_add_distrib, Nat.sum_div_divisors m (fun d => if d ≤ D then (1:ℕ) else 0),
    ← countSum hm, two_mul]

theorem tau_le_twiceB {D m : ℕ} (hm : 0 < m) (hu : m < (D+1)^2) :
    sigma 0 m ≤ 2*B D m := by
  rw [sigma_zero_apply, twiceB hm, Finset.card_eq_sum_ones]
  apply Finset.sum_le_sum
  intro d hd
  rcases pairCover hu hd with hl | hr
  · simp [hl]
  · simp [hr]

theorem shellCount {D m : ℕ} (hm : 0 < m) (hl : D^2 < m+D) (hu : m < (D+1)^2) :
    2*B D m = sigma 0 m + if m = D^2 then 1 else 0 := by
  rw [twiceB hm, sigma_zero_apply]
  have hterm (d : ℕ) (hd : d ∈ m.divisors) :
      (if d ≤ D then 1 else 0 : ℕ) + (if m/d ≤ D then 1 else 0 : ℕ) =
        1 + if d = D ∧ m = D^2 then 1 else 0 := by
    have hcover := pairCover hu hd
    have hiff : d ≤ D ∧ m/d ≤ D ↔ d = D ∧ m = D^2 := by
      constructor
      · exact fun h => pairOverlap hl hd h.1 h.2
      · rintro ⟨rfl,rfl⟩
        have hd0 : 0 < d := Nat.pos_of_mem_divisors hd
        simp [pow_two,hd0]
    split_ifs <;> omega
  rw [sum_congr rfl hterm, sum_add_distrib]
  by_cases heq : m = D^2
  · subst m
    have hd : D ∈ (D^2).divisors := Nat.mem_divisors.mpr ⟨dvd_pow_self _ (by decide),hm.ne'⟩
    simp [hd]
  · simp [heq]

private theorem isolatedSquare {D m : ℕ} (hD : 16 ≤ D) (hu : m < (D+1)^2) :
    Int.ModEq (period D) (m : ℤ) ((D^2 : ℕ) : ℤ) ↔ m = D^2 := by
  have hP := periodLarge hD
  have hmP := hu.trans hP
  have hDP : D^2 < period D := by nlinarith
  rw [Int.natCast_modEq_iff, Nat.ModEq, Nat.mod_eq_of_lt hmP, Nat.mod_eq_of_lt hDP]

theorem tau_le_C {D m : ℕ} (hD : 16 ≤ D) (hm : 0 < m) (hu : m < (D+1)^2) :
    sigma 0 m ≤ C D m := by
  simp only [C, isolatedSquare hD hu]
  by_cases he : m = D^2
  · have hh := shellCount hm (show D^2 < m+D by omega) hu
    simp only [he, if_true] at hh ⊢
    omega
  · simpa [he] using tau_le_twiceB hm hu

theorem C_eq_tau {D m : ℕ} (hD : 16 ≤ D) (hm : 0 < m)
    (hl : D^2 < m+D) (hu : m < (D+1)^2) : C D m = sigma 0 m := by
  simp only [C, isolatedSquare hD hu, shellCount hm hl hu, Nat.add_sub_cancel]

private theorem lowerOverlap {q a b : ℕ} (ha : a ≤ q+1) (hb : b ≤ q+1)
    (hl : q^2 < a*b) (hu : a*b ≤ q*(q+1)) :
    (a = q ∧ b = q+1) ∨ (a = q+1 ∧ b = q) := by
  have large : a = q+1 ∨ b = q+1 := by
    by_contra! h
    have := Nat.mul_le_mul (show a ≤ q by omega) (show b ≤ q by omega)
    nlinarith
  have other {w : ℕ} (h1 : q^2 < w*(q+1)) (h2 : w*(q+1) ≤ q*(q+1)) : w = q := by
    have hw := (Nat.mul_le_mul_right_iff (by omega : 0 < q+1)).mp h2
    by_contra he
    have := Nat.mul_le_mul_right (q+1) (show w+1 ≤ q by omega)
    nlinarith
  rcases large with rfl | rfl
  · exact Or.inr ⟨rfl, other (by simpa only [mul_comm] using hl)
      (by simpa only [mul_comm (q+1) b] using hu)⟩
  · exact Or.inl ⟨other hl hu,rfl⟩

/-- The sole discrepancy strictly between adjacent squares occurs at D(D-1). -/
theorem adjacentCount {D m : ℕ} (hD : 16 ≤ D) (hl : (D-1)^2 < m) (hu : m < (D+1)^2) :
    C D m = sigma 0 m + if m = D*(D-1) then 2 else 0 := by
  obtain ⟨q,rfl⟩ := Nat.exists_eq_succ_of_ne_zero (show D ≠ 0 by omega)
  simp only [Nat.succ_eq_add_one,Nat.add_sub_cancel] at hl hu hD ⊢
  have hm : 0 < m := by omega
  by_cases htop : (q+1)^2 < m+(q+1)
  · rw [C_eq_tau hD hm htop hu, if_neg (show m ≠ (q+1)*q by nlinarith), Nat.add_zero]
  have hup : m ≤ q*(q+1) := by nlinarith
  have hsq : m ≠ (q+1)^2 := by nlinarith
  simp only [C, isolatedSquare hD hu,hsq,if_false,Nat.sub_zero,twiceB hm,sigma_zero_apply]
  have hterm (d : ℕ) (hd : d ∈ m.divisors) :
      (if d ≤ q+1 then 1 else 0 : ℕ) + (if m/d ≤ q+1 then 1 else 0 : ℕ) =
        1 + (if d = q ∧ m = (q+1)*q then 1 else 0) +
          (if d = q+1 ∧ m = (q+1)*q then 1 else 0) := by
    have cover := pairCover hu hd
    have hpair := divisorPair hd
    have both : d ≤ q+1 ∧ m/d ≤ q+1 ↔ (d = q ∨ d = q+1) ∧ m = (q+1)*q := by
      constructor
      · rintro ⟨hx,hy⟩
        rcases lowerOverlap hx hy (by rwa [hpair]) (by rwa [hpair]) with ⟨h1,h2⟩ | ⟨h1,h2⟩
        · exact ⟨Or.inl h1, by rw [← hpair,h2,h1,mul_comm]⟩
        · exact ⟨Or.inr h1, by rw [← hpair,h2,h1]⟩
      · rintro ⟨h,rfl⟩
        have hq : 0 < q := by omega
        rcases h with rfl | rfl <;> simp [hq]
    split_ifs <;> omega
  rw [sum_congr rfl hterm,sum_add_distrib,sum_add_distrib]
  by_cases h : m = (q+1)*q
  · subst m
    have h1 := Nat.mem_divisors.mpr ⟨dvd_mul_left q (q+1), hm.ne'⟩
    have h2 := Nat.mem_divisors.mpr ⟨dvd_mul_right (q+1) q, hm.ne'⟩
    simp [h1,h2]
  · simp [h]

private def peak (p : ℕ) : ℕ :=
  match p with
  | 2 => 3
  | 3 => 2
  | 5 | 7 => 1
  | _ => 0

private def smallPrimes : Finset ℕ := (range 8).filter Nat.Prime

private theorem tailStep (a : ℕ) (h : 3 ≤ a) : (a+2)^3 ≤ (a+1)^3*2 := by
  obtain ⟨t,rfl⟩ := Nat.exists_eq_add_of_le h
  ring_nf
  omega

private theorem exponentBound {p : ℕ} (hp : p.Prime) (a : ℕ) :
    (a+1)^3*p^peak p ≤ (peak p+1)^3*p^a := by
  by_cases hsmall : p < 8
  · have table : ∀ p : Fin 8, p.val.Prime → ∀ a : Fin 4,
        (a.val+1)^3*p.val^peak p.val ≤ (peak p.val+1)^3*p.val^a.val := by decide
    induction a with
    | zero => exact table ⟨p,hsmall⟩ hp 0
    | succ a ih =>
      by_cases ha : a < 3
      · exact table ⟨p,hsmall⟩ hp ⟨a+1,by omega⟩
      · calc
          (a+2)^3*p^peak p ≤ ((a+1)^3*2)*p^peak p :=
            Nat.mul_le_mul_right _ (tailStep a (by omega))
          _ = ((a+1)^3*p^peak p)*2 := mul_right_comm _ _ _
          _ ≤ ((a+1)^3*p^peak p)*p := Nat.mul_le_mul_left _ hp.two_le
          _ ≤ _ := by simpa only [pow_succ, mul_assoc] using Nat.mul_le_mul_right p ih
  · have hz : peak p = 0 := by
      obtain ⟨t,ht⟩ := Nat.exists_eq_add_of_le (show 8 ≤ p by omega)
      rw [show p = t+8 by omega]
      rfl
    simpa only [hz, pow_zero, zero_add, one_pow, one_mul, mul_one] using
      (calc (a+1)^3 ≤ (2^a)^3 := Nat.pow_le_pow_left a.lt_two_pow_self _
            _ = (2^3)^a := by rw [← pow_mul, mul_comm, pow_mul]
            _ ≤ p^a := Nat.pow_le_pow_left (by omega) _)

private theorem extendProduct {s t : Finset ℕ} (hst : s ⊆ t) {e : ℕ → ℕ}
    (he : ∀ p ∈ t, p ∉ s → e p = 0) (g : ℕ → ℕ → ℕ) (hg : ∀ p, g p 0 = 1) :
    (∏ p ∈ t, g p (e p)) = ∏ p ∈ s, g p (e p) :=
  (Finset.prod_subset hst (fun p hp hps => by rw [he p hp hps, hg])).symm

theorem tauCube (m : ℕ) : (sigma 0 m)^3 ≤ 44*m := by
  rcases eq_or_ne m 0 with rfl | hm
  · simp
  let s := m.primeFactors ∪ smallPrimes
  have hs {p : ℕ} (hp : p ∈ s) : p.Prime := by
    rcases mem_union.mp hp with h | h
    · exact Nat.prime_of_mem_primeFactors h
    · exact (mem_filter.mp h).2
  have hf {p : ℕ} (_ : p ∈ s) (hp : p ∉ m.primeFactors) : m.factorization p = 0 :=
    Finsupp.notMem_support_iff.mp hp
  have hpeak {p : ℕ} (hp : p ∈ s) (hne : p ∉ smallPrimes) : peak p = 0 := by
    have hlarge : 8 ≤ p := by
      by_contra! h
      exact hne (mem_filter.mpr ⟨mem_range.mpr h, hs hp⟩)
    obtain ⟨t,ht⟩ := Nat.exists_eq_add_of_le hlarge
    rw [show p = t+8 by omega]
    rfl
  have em := extendProduct (e := m.factorization) (t := s) subset_union_left
    (fun _ => hf)
  have ep := extendProduct (e := peak) (t := s) subset_union_right
    (fun _ => hpeak)
  have h := Finset.prod_le_prod' (s := s)
    (fun p hp => exponentBound (hs hp) (m.factorization p))
  rw [prod_mul_distrib, prod_mul_distrib, prod_pow, prod_pow] at h
  rw [em (fun _ a => a+1) (fun _ => rfl), ep (· ^ ·) (fun _ => pow_zero _),
    ep (fun _ a => a+1) (fun _ => rfl), em (· ^ ·) (fun _ => pow_zero _)] at h
  have hd : (∏ p ∈ smallPrimes, p^peak p) = 2520 := by decide
  have ht : (∏ p ∈ smallPrimes, (peak p+1)) = 48 := by decide
  rw [← Nat.card_divisors hm, ← sigma_zero_apply, ← Nat.prod_primeFactors_pow_factorization hm,
    hd, ht] at h
  omega

private theorem B_le_tau {D m : ℕ} (hm : 0 < m) : B D m ≤ sigma 0 m := by
  rw [B,small_at_nat hm,sigma_zero_apply]
  exact card_filter_le _ _

theorem zero_mem (D : ℕ) : S D 0 := by
  intro k hk
  have sub : k.properDivisors ⊆ Icc 1 (k/2) := by
    intro d hd
    have h := Nat.mul_le_mul_left d (Nat.one_lt_div_of_mem_properDivisors hd)
    change d*2 ≤ d*(k/d) at h
    rw [Nat.mul_div_cancel' (Nat.mem_properDivisors.mp hd).1] at h
    exact mem_Icc.mpr ⟨Nat.pos_of_mem_properDivisors hd, by omega⟩
  have hp := Finset.card_le_card sub
  have hcard : k.divisors.card = k.properDivisors.card+1 := by
    rw [← Nat.insert_self_properDivisors hk.ne', card_insert_of_notMem Nat.self_notMem_properDivisors]
  have hb := B_le_tau (D := D) hk
  rw [sigma_zero_apply,hcard] at hb
  simp only [Nat.card_Icc] at hp
  have hneg : B D (0-(k:ℤ)) = B D k := by simp [B,smallDivisors]
  exact (Nat.sub_le _ _).trans (by rw [hneg]; omega)

theorem not_passes_of_factor {n d q : ℕ} (h : n = d*q+1) (hd : 1 < d) (hq : d < q) :
    ¬passes n := by
  have hm : q < d*q := by nlinarith [Nat.mul_le_mul_right q hd]
  have h0 : d*q ≠ 0 := by omega
  have hs : ({1,d,q,d*q} : Finset ℕ) ⊆ (d*q).divisors := by
    intro x hx
    simp only [mem_insert,mem_singleton] at hx
    rcases hx with h | h | h | h <;> subst x <;> simp [Nat.mem_divisors,h0]
  have hfour := card_le_card hs
  have h1q : 1 < q := by omega
  have h1m : 1 < d*q := by omega
  have hdm : d < d*q := by omega
  simp [hd.ne,h1q.ne,h1m.ne,hq.ne,hdm.ne,hm.ne] at hfour
  intro hp
  have hh := hp 1 (by decide) (show 1 < n by omega)
  rw [h,Nat.add_sub_cancel,sigma_zero_apply] at hh
  omega

/-- Every even admissible residue at a fixed level contains arbitrarily large square ties failing at shift one. -/
theorem fixedLevelTies (A r N : ℕ) (hr : S A ((2*r : ℕ):ℤ)) :
    ∃ q e : ℕ, q.Prime ∧ 0 < e ∧
      let D := q^e
      let k := 2*e-1
      let n := D^2+k
      N < D ∧ D^2 < n ∧ n < (D+1)^2 ∧ Nat.ModEq (period A) n (2*r) ∧ S A n ∧
        C D ((n:ℤ)-k) = k+2 ∧ 2*B D ((n:ℤ)-k) = k+3 ∧ ¬passes n := by
  let L := period A
  let e := r+2*L
  let k := 2*e-1
  have hL : 0 < L := periodPos A
  have he : 0 < e := by dsimp [e]; omega
  have hk : 1 < k := by dsimp [k,e]; omega
  obtain ⟨q,hp,hq,hmod⟩ := Nat.exists_prime_gt_modEq_one
    (max (max k N) 16) (show L*k ≠ 0 by positivity)
  let D := q^e
  let n := D^2+k
  have hqD : q ≤ D := Nat.le_self_pow he.ne' q
  have hD : 16 ≤ D := by omega
  have heD : e < D := (Nat.lt_two_pow_self (n := e)).trans_le (Nat.pow_le_pow_left hp.two_le e)
  have hDmod : Nat.ModEq L D 1 := by
    simpa only [D,one_pow] using (hmod.of_dvd (dvd_mul_right L k)).pow e
  have hEmod : Nat.ModEq L (2*e) (2*r) := by
    apply Nat.ModEq.mul_left 2
    simpa only [e,add_zero] using ((dvd_mul_left L 2).modEq_zero_nat.add_left r)
  have hplus : n+1 = D^2+2*e := by dsimp [n,k]; omega
  have hnmod : Nat.ModEq L n (2*r) := by
    apply Nat.ModEq.add_right_cancel (Nat.ModEq.refl 1)
    rw [hplus,add_comm (2*r) 1]
    simpa only [one_pow] using (hDmod.pow 2).add hEmod
  have hint : Int.ModEq (period A) (n:ℤ) ((2*r : ℕ):ℤ) := Int.natCast_modEq_iff.mpr hnmod
  have hs : S A n := (S_periodic hint).mpr hr
  have base : 0 < D^2 := by positivity
  have upper : D^2 < (D+1)^2 := by nlinarith
  have hcount : sigma 0 (D^2) = 2*e+1 := by
    rw [show D^2 = q^(2*e) by dsimp [D]; rw [← pow_mul,mul_comm], sigma_zero_apply_prime_pow hp]
  have hc := C_eq_tau hD base (show D^2 < D^2+D by omega) upper
  have hb := shellCount base (show D^2 < D^2+D by omega) upper
  rw [hcount] at hc hb
  simp only [if_true] at hb
  have diff : (n:ℤ)-k = ((D^2 : ℕ):ℤ) := by simp [n]
  have hKmod : Nat.ModEq k (D^2) 1 := by
    simpa only [D,one_pow] using ((hmod.of_dvd (dvd_mul_left k L)).pow e).pow 2
  have hsplit : D^2-1+k = n-1 := by dsimp [n]; omega
  have hkfac : k ∣ n-1 := hsplit ▸ dvd_add hKmod.symm.dvd' (dvd_refl k)
  obtain ⟨u,hu⟩ := hkfac
  have hku : k < u := by
    by_contra! hle
    have hmul := Nat.mul_le_mul_left k hle
    have hs := Nat.pow_lt_pow_left (show k < D by omega) (by decide : 2 ≠ 0)
    dsimp only [n] at hu
    nlinarith [Nat.sub_add_cancel (show 1 ≤ D^2+k by omega)]
  have hfail : ¬passes n := not_passes_of_factor (d := k) (q := u) (by omega) hk hku
  refine ⟨q,e,hp,he,?_⟩
  change N < D ∧ D^2 < n ∧ n < (D+1)^2 ∧ Nat.ModEq L n (2*r) ∧ S A n ∧
    C D ((n:ℤ)-k) = k+2 ∧ 2*B D ((n:ℤ)-k) = k+3 ∧ ¬passes n
  rw [diff,hc,hb]
  dsimp only [k,n]
  exact ⟨by omega,by omega,by nlinarith [show 2*e-1 ≤ 2*e by omega],
    hnmod,hs,by omega,by omega,hfail⟩

private theorem tailBound {m n J : ℕ} (hm : 0 < m) (hmn : m ≤ n) (hJ : 512*n ≤ J^3)
    (D : ℕ) : C D m ≤ J := by
  have h1 := tauCube m
  have h2 : (2*sigma 0 m)^3 ≤ J^3 := by
    rw [mul_pow]
    omega
  have h3 : 2*sigma 0 m ≤ J := (Nat.pow_le_pow_iff_left (by decide : 3 ≠ 0)).mp h2
  exact ((Nat.sub_le _ _).trans (Nat.mul_le_mul_left 2 (B_le_tau hm))).trans h3

private theorem from_S {D n : ℕ} (hD : 16 ≤ D) (hu : n < (D+1)^2)
    (h : S D n) : passes n := by
  intro k hk hkn
  have hh := h k hk
  rw [← Int.ofNat_sub hkn.le] at hh
  exact (tau_le_C hD (Nat.sub_pos_of_lt hkn) ((Nat.sub_le n k).trans_lt hu)).trans hh

theorem member_large {D n : ℕ} (hD : 16 ≤ D) (hn : 0 < n) (h : S D n) :
    2*D ≤ n+2 := by
  have h0 := h n hn
  rw [sub_self] at h0
  have hP : ¬Int.ModEq (period D) (0:ℤ) ((D^2 : ℕ) : ℤ) := by
    intro he
    have hz := (isolatedSquare (m := 0) hD (by positivity)).mp he
    nlinarith
  rw [C,if_neg hP,Nat.sub_zero] at h0
  simpa [B,smallDivisors] using h0

theorem witness_of_member {D n : ℕ} (hD : 16 ≤ D) (hn : 0 < n) (hu : n < (D+1)^2)
    (h : S D n) : 24 < n ∧ passes n := by
  have := member_large hD hn h
  exact ⟨by omega, from_S hD hu h⟩

def uncorrected (D : ℕ) (n : ℤ) : Prop := ∀ k : ℕ, 0 < k → 2*B D (n-k) ≤ k+2

theorem correction_tie {D n : ℕ} (hD : 16 ≤ D) (hn : 0 < n) (hu : n < (D+1)^2)
    (h : S D n) (hfail : ¬uncorrected D n) :
    ∃ k : ℕ, 0 < k ∧ n = D^2+k ∧ sigma 0 (D^2) = k+2 := by
  unfold uncorrected at hfail
  push Not at hfail
  obtain ⟨k,hk,hbad⟩ := hfail
  have hsize := member_large hD hn h
  have hcap := B_le D ((n : ℤ)-k)
  have hkn : k < n := by omega
  have hbudget := h k hk
  rw [← Int.ofNat_sub hkn.le] at hbudget hbad
  have hu' := (Nat.sub_le n k).trans_lt hu
  simp only [C,isolatedSquare hD hu'] at hbudget
  have he : n-k = D^2 := by
    by_contra hne
    simp only [hne,if_false,Nat.sub_zero] at hbudget
    omega
  have ht := shellCount (D := D) (Nat.sub_pos_of_lt hkn) (show D^2 < n-k+D by omega) hu'
  rw [he] at ht hbad hbudget
  simp only [if_true] at ht hbudget
  exact ⟨k,hk,by omega,by omega⟩

theorem criterion_with_cut {D n J : ℕ} (hD : 16 ≤ D) (hu : n < (D+1)^2)
    (hn : 2*D ≤ n+2) (hshell : D^2+J ≤ n+D) (hcut : 512*n ≤ J^3) :
    S D n ↔ passes n := by
  refine ⟨from_S hD hu, ?_⟩
  intro h k hk
  by_cases hkn : k < n
  · rw [← Int.ofNat_sub hkn.le]
    have hm := Nat.sub_pos_of_lt hkn
    have hu' := (Nat.sub_le n k).trans_lt hu
    by_cases hshort : k < J
    · rw [C_eq_tau hD hm (by omega) hu']
      exact h k hk hkn
    · exact (tailBound hm (Nat.sub_le n k) hcut D).trans (by omega)
  · exact (C_le D _).trans (by omega)

theorem criterion {D n : ℕ} (hD : 1024 ≤ D) (hl : D^2 ≤ n) (hu : n < (D+1)^2) :
    S D n ↔ passes n := by
  have hcube : 512*(D+1)^2 ≤ D^3 := by
    obtain ⟨t,rfl⟩ := Nat.exists_eq_add_of_le hD
    ring_nf
    omega
  apply criterion_with_cut (J := D) (by omega) hu
  · nlinarith [Nat.mul_le_mul_left D (show 2 ≤ D by omega)]
  · omega
  · exact (Nat.mul_le_mul_left _ hu.le).trans hcube

theorem criterion44 {D n : ℕ} (hD : 44 ≤ D) (hl : D^2 ≤ n) (hu : n < (D+1)^2) :
    S D n ↔ passes n := by
  refine ⟨from_S (by omega) hu,?_⟩
  intro h k hk
  by_cases hshort : k < 2*D-2
  · have hd2 : 2*D ≤ D^2 := by nlinarith [Nat.mul_le_mul_right D (show 2 ≤ D by omega)]
    have hkn : k < n := by omega
    rw [← Int.ofNat_sub hkn.le]
    have hD1 : D-1+1 = D := by omega
    have hlow : (D-1)^2 < n-k := by
      have hsq : (D-1+1)^2 = D^2 := by rw [hD1]
      have : (D-1)^2 + 2*D = D^2+1 := by nlinarith
      omega
    rw [adjacentCount (by omega) hlow ((Nat.sub_le n k).trans_lt hu)]
    by_cases he : n-k = D*(D-1)
    · simp only [he,if_true]
      have hprod : D*(D-1)+D = D^2 := by nlinarith [congrArg (D*·) hD1]
      have hd : D ≤ k := by omega
      have hmul := Nat.mul_le_mul hD (show D*(D-1) ≤ D^2 by omega)
      have hc := tauCube (D*(D-1))
      have hpow : (sigma 0 (D*(D-1)))^3 ≤ D^3 := by nlinarith
      exact Nat.add_le_add_right (((Nat.pow_le_pow_iff_left (by decide : 3 ≠ 0)).mp hpow).trans hd) 2
    · simpa [he] using h k hk hkn
  · exact (C_le D _).trans (by omega)

def check (D : ℕ) (n : ℤ) : Bool :=
  (List.range (2*D-2)).all (fun k => decide (0 < k → C D (n-k) ≤ k+2))

theorem check_iff {D : ℕ} {n : ℤ} : check D n = true ↔ S D n := by
  simp only [check,List.all_eq_true,List.mem_range,decide_eq_true_eq]
  constructor
  · intro h k hk
    by_cases hsmall : k < 2*D-2
    · exact h k hsmall hk
    · exact (C_le D _).trans (by omega)
  · exact fun h k _ hk => h k hk

theorem H2_of_check {D n : ℕ} (hD : 16 ≤ D) (hn : 0 < n) (hu : n < (D+1)^2)
    (hcheck : check D n = true) : OMA.R_Erdos647_erdos_647_R1.H2 := by
  obtain ⟨hlarge,h⟩ := witness_of_member hD hn hu (check_iff.mp hcheck)
  refine ⟨n,hlarge,?_⟩
  intro k hk hkn _
  rcases lt_or_eq_of_le hkn with ht | rfl
  · exact h k hk ht
  · simp

/-- On a positive representative in the sufficient interval the lcm never needs computing. -/
def localCheck (D n : ℕ) : Bool :=
  decide (2*D ≤ n+2) && (List.range (2*D-2)).all (fun k =>
    decide (0 < k → 2*B D (n-k : ℕ) - (if n-k = D^2 then 1 else 0) ≤ k+2))

theorem localCheck_iff {D n : ℕ} (hD : 16 ≤ D) (hn : 0 < n) (hu : n < (D+1)^2) :
    localCheck D n = true ↔ S D n := by
  simp only [localCheck,Bool.and_eq_true,decide_eq_true_eq,List.all_eq_true,List.mem_range]
  constructor
  · rintro ⟨hsize,h⟩ k hk
    by_cases hshort : k < 2*D-2
    · have hkn : k ≤ n := by omega
      rw [← Int.ofNat_sub hkn]
      simp only [C,isolatedSquare hD ((Nat.sub_le n k).trans_lt hu)]
      exact h k hshort hk
    · exact (C_le D _).trans (by omega)
  · intro h
    have hsize := member_large hD hn h
    refine ⟨hsize,?_⟩
    intro k hshort hk
    have hkn : k ≤ n := by omega
    have hh := h k hk
    rw [← Int.ofNat_sub hkn, C] at hh
    simpa only [isolatedSquare hD ((Nat.sub_le n k).trans_lt hu)] using hh

theorem H2_of_localCheck {D n : ℕ} (hD : 16 ≤ D) (hn : 0 < n) (hu : n < (D+1)^2)
    (hcheck : localCheck D n = true) : OMA.R_Erdos647_erdos_647_R1.H2 :=
  H2_of_check hD hn hu (check_iff.mpr ((localCheck_iff hD hn hu).mp hcheck))

/-- A verified prefix can also be supplied by an external factor-certificate generator. -/
theorem H2_of_prefix {n J : ℕ} (hn : 24 < n)
    (hcut : 139^6*(n-J) < (J+3)^6)
    (hp : ∀ k : ℕ, 0 < k → k < J → k ≤ n → sigma 0 (n-k) ≤ k+2) :
    OMA.R_Erdos647_erdos_647_R1.H2 := by
  refine ⟨n,hn,?_⟩
  intro k hk hkn htest
  by_cases hshort : k < J
  · exact hp k hk hshort hkn
  · have hlarge : J ≤ k := by omega
    have h1 := Nat.mul_le_mul_left (139^6) (Nat.sub_le_sub_left hlarge n)
    have h2 := Nat.pow_le_pow_left (Nat.add_le_add_right hlarge 3) 6
    omega

def factorCount (m : ℕ) : ℕ :=
  if m = 0 then 0 else ∏ p ∈ m.primeFactors, (m.factorization p + 1)

theorem factorCount_eq (m : ℕ) : factorCount m = sigma 0 m := by
  rcases eq_or_ne m 0 with rfl | hm
  · simp [factorCount]
  · simp only [factorCount,hm,if_false,sigma_zero_apply,Nat.card_divisors hm]

def prefixCheck (n J : ℕ) : Bool :=
  decide (24 < n ∧ 139^6*(n-J) < (J+3)^6) &&
    (List.range (min J (n+1))).all (fun k => decide (0 < k → factorCount (n-k) ≤ k+2))

theorem H2_of_prefixCheck {n J : ℕ} (hc : prefixCheck n J = true) :
    OMA.R_Erdos647_erdos_647_R1.H2 := by
  simp only [prefixCheck,Bool.and_eq_true,decide_eq_true_eq,List.all_eq_true,List.mem_range]
    at hc
  apply H2_of_prefix hc.1.1 hc.1.2
  intro k hk hkJ hkn
  rw [← factorCount_eq]
  exact hc.2 k (lt_min hkJ (by omega)) hk

end Erdos647SquareShell
