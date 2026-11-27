import Structural

/-!
# Perfect powers in Erdős problem 647
-/

open ArithmeticFunction Finset

namespace Erdos647Powers

private theorem divisorBlocks {a b r n : ℕ} (hr : 0 < r) (hn : 0 < n)
    (ha : a ∣ n) (hb : r * b ∣ n) (hsep : ¬r ∣ a) :
    sigma 0 a + sigma 0 b ≤ sigma 0 n := by
  simp only [sigma_zero_apply]
  let t := b.divisors.image (r * ·)
  have hdisj : Disjoint a.divisors t := by
    rw [Finset.disjoint_left]
    intro x hx hx'
    obtain ⟨d, _, rfl⟩ := Finset.mem_image.mp hx'
    exact hsep ((dvd_mul_right r d).trans (Nat.mem_divisors.mp hx).1)
  have hsub : a.divisors ∪ t ⊆ n.divisors := by
    intro x hx
    rcases Finset.mem_union.mp hx with h | h
    · exact Nat.mem_divisors.mpr ⟨(Nat.mem_divisors.mp h).1.trans ha, hn.ne'⟩
    · obtain ⟨d, hd, rfl⟩ := Finset.mem_image.mp h
      exact Nat.mem_divisors.mpr ⟨(mul_dvd_mul_left r (Nat.mem_divisors.mp hd).1).trans hb, hn.ne'⟩
  have hcard : t.card = b.divisors.card :=
    Finset.card_image_of_injective _ (mul_right_injective₀ hr.ne')
  simpa only [Finset.card_union_of_disjoint hdisj, hcard] using Finset.card_le_card hsub

theorem powerLower (c x e : ℕ) (hc : 0 < c) (hx : c < x) :
    (e + 1) * sigma 0 c ≤ sigma 0 (c * x ^ e) := by
  have hx0 : 0 < x := by omega
  induction e with
  | zero => simp
  | succ e ih =>
    have hs : c * x ^ e < x ^ (e+1) := by
      rw [pow_succ, mul_comm (x ^ e)]
      exact Nat.mul_lt_mul_of_pos_right hx (pow_pos hx0 _)
    have hd : c * x ^ e ∣ c * x ^ (e+1) := mul_dvd_mul_left _ (pow_dvd_pow _ (by omega))
    have hh := divisorBlocks (a := c * x ^ e) (b := c) (r := x ^ (e+1))
      (n := c * x ^ (e+1)) (by positivity) (by positivity) hd
      (by rw [mul_comm]) (fun h => (Nat.le_of_dvd (by positivity) h).not_gt hs)
    calc
      (e + 1 + 1) * sigma 0 c = (e + 1) * sigma 0 c + sigma 0 c := by ring
      _ ≤ _ := (Nat.add_le_add_right ih _).trans hh

theorem differenceLower (c x e : ℕ) (hc : 0 < c) (hx : 2*c+1 < x) (he : 2 ≤ e) :
    4 * sigma 0 c ≤ sigma 0 (c * (x ^ e - 1)) := by
  obtain ⟨y, rfl⟩ := Nat.exists_eq_succ_of_ne_zero (show x ≠ 0 by omega)
  let v := ∑ i ∈ range e, (y+1)^i
  have hgeom : (y+1)^e = v * y + 1 := (geom_sum_mul_add y e).symm
  have hy : 0 < y := by omega
  have hv : 0 < v := by
    have h := single_le_sum (f := fun i => (y+1)^i) (fun _ _ => Nat.zero_le _)
      (mem_range.mpr (show 0 < e by omega))
    change 1 ≤ v
    simpa only [pow_zero] using h
  have hn : 0 < c*y*v := by positivity
  have hnondvd : ¬ v ∣ c*y := by
    rcases eq_or_lt_of_le he with h | h
    · subst e
      have hv2 : v = y+2 := by simp [v, Finset.sum_range_succ]; omega
      rw [hv2]
      intro hd
      have hsub := Nat.dvd_sub (dvd_mul_left (y+2) c) hd
      have heq : c*(y+2) - c*y = 2*c := by rw [Nat.mul_add]; omega
      rw [heq] at hsub
      have := Nat.le_of_dvd (show 0 < 2*c by omega) hsub
      omega
    · have h2 : (y+1)^2 ≤ v :=
        single_le_sum (f := fun i => (y+1)^i) (fun _ _ => Nat.zero_le _) (mem_range.mpr h)
      have hlt : c*y < (y+1)^2 := by
        nlinarith only [Nat.mul_le_mul_right y (show c ≤ y by omega), Nat.zero_le y]
      exact fun hd => (Nat.le_of_dvd (by positivity) hd).not_gt (hlt.trans_le h2)
  have hfirst := Erdos647Mod.two_mul_tau_le c y hc (by omega)
  have hsecond := divisorBlocks hv hn (dvd_mul_right (c*y) v)
      (show v*(c*y) ∣ c*y*v by rw [mul_comm]) hnondvd
  rw [hgeom, Nat.add_sub_cancel, mul_comm v y, ← mul_assoc]
  omega

def exceptional : Finset ℕ := {1,2,3,4,5,6,8,9,10,12,16,18,20,24}

private theorem exceptionalInfo : ∀ c ∈ exceptional,
    0 < c ∧ 2*c+1 < 1001 ∧ Nat.Coprime 1001 c ∧ c+2 < 4 * sigma 0 c := by decide

theorem noPower {c x e : ℕ} (hc : c ∈ exceptional) (he : 2 ≤ e)
    (hn : 100000 < c*x^e) : ¬ Erdos647Mod.Cand (c*x^e) := by
  intro cand
  obtain ⟨hc0, hc1, hcop, hbad⟩ := exceptionalInfo c hc
  have hd := (show 1001 ∣ 360360 by decide).trans (Erdos647Mod.mod360360_of_cand hn cand)
  have hdx : 1001 ∣ x^e := hcop.dvd_of_dvd_mul_left hd
  have primeDiv {p : ℕ} (hp : p.Prime) (hdp : p ∣ 1001) : p ∣ x :=
    hp.dvd_of_dvd_pow (hdp.trans hdx)
  have hxd : 1001 ∣ x := (by decide : Nat.Coprime 7 (11*13)).mul_dvd_of_dvd_of_dvd
    (primeDiv (by decide) (by decide)) ((by decide : Nat.Coprime 11 13).mul_dvd_of_dvd_of_dvd
      (primeDiv (by decide) (by decide)) (primeDiv (by decide) (by decide)))
  have hx0 : 0 < x := by
    by_contra! h
    have hz : x = 0 := by omega
    simp [hz, zero_pow (by omega : e ≠ 0)] at hn
  have hx := Nat.le_of_dvd hx0 hxd
  have hlow := differenceLower c x e hc0 (by omega) he
  have hhi := Erdos647Mod.cand_budget cand hc0
    (show c ≤ c*x^e by exact Nat.le_mul_of_pos_right c (pow_pos hx0 _))
  rw [Nat.mul_sub, Nat.mul_one] at hlow
  omega

theorem noShiftedPower {h c x e : ℕ} (hh : 0 < h) (hc : 0 < c) (hx : c < x)
    (hbudget : h+2 < (e+1)*sigma 0 c) : ¬ Erdos647Mod.Cand (h+c*x^e) := by
  intro cand
  have hhi := Erdos647Mod.cand_budget cand hh (Nat.le_add_right h (c*x^e))
  rw [Nat.add_sub_cancel_left] at hhi
  exact hbudget.not_ge ((powerLower c x e hc hx).trans hhi)

def twinCoefficients : Finset ℕ := {7,14,15,21,30,42}

private theorem coefficientFacts : ∀ c ∈ twinCoefficients,
    0 < c ∧ c ≤ 42 ∧ ¬8 ∣ c ∧ c+2 < 6*sigma 0 c ∧
    ∀ p : Fin 43, p.val.Prime → p.val ∣ c →
      c*p.val*p.val ≤ 2058 ∧ 3*sigma 0 c ≤ 2*sigma 0 (c*p.val) := by decide

set_option maxRecDepth 10000 in
set_option maxHeartbeats 2000000 in
private theorem smallSquare : ∀ c ∈ twinCoefficients, ∀ u : Fin 2061,
    360360 ∣ c*u.val^2 → u.val = 0 := by decide

private theorem threeDivisors {a : ℕ} (ha : 2 ≤ a) (hn : ¬a.Prime) :
    3 ≤ sigma 0 a := by
  let p := a.minFac
  have hp : p.Prime := Nat.minFac_prime (by omega)
  have hpd : p ∣ a := Nat.minFac_dvd a
  have ha0 : a ≠ 0 := by omega
  have hn1 : a ≠ 1 := by omega
  have hnp : p ≠ a := fun h => hn (h ▸ hp)
  have hs : ({1,p,a} : Finset ℕ) ⊆ a.divisors := by
    intro x hx
    simp only [mem_insert, mem_singleton] at hx
    rcases hx with hx | hx | hx <;> subst x <;> simp [Nat.mem_divisors, ha0, hpd]
  have hcard := card_le_card hs
  rw [sigma_zero_apply]
  simpa [hn1.symm, hp.ne_one.symm, hnp] using hcard

private theorem compositeProduct {c a : ℕ} (hc : c ∈ twinCoefficients)
    (ha : 2058 < a) (hn : ¬a.Prime) : 3*sigma 0 c ≤ sigma 0 (c*a) := by
  obtain ⟨hc0,hc42,_,_,hpcond⟩ := coefficientFacts c hc
  by_cases hcop : c.Coprime a
  · rw [isMultiplicative_sigma.map_mul_of_coprime hcop, mul_comm (sigma 0 c)]
    exact Nat.mul_le_mul_right _ (threeDivisors (by omega) hn)
  · obtain ⟨p,hp,hpc,hpa⟩ := Nat.Prime.not_coprime_iff_dvd.mp hcop
    have hple := Nat.le_of_dvd hc0 hpc
    obtain ⟨hsize,hratio⟩ := hpcond ⟨p,by omega⟩ hp hpc
    change c*p*p ≤ 2058 at hsize
    obtain ⟨t,rfl⟩ := hpa
    have hlt : c*p < t := by
      by_contra! hle
      have h := Nat.mul_le_mul_left p hle
      rw [mul_comm p (c*p)] at h
      omega
    have hh := Erdos647Mod.two_mul_tau_le (c*p) t (Nat.mul_pos hc0 hp.pos) hlt
    simpa only [Nat.mul_assoc] using hratio.trans hh

private theorem twinFactor {c a b : ℕ} (hc : c ∈ twinCoefficients)
    (ha : 2058 < a) (hb : 2058 < b) (hab : b.Coprime a)
    (h : sigma 0 (c*a*b) ≤ c+2) : a.Prime := by
  obtain ⟨hc0,hc42,_,hbudget,_⟩ := coefficientFacts c hc
  by_contra hn
  have hnot : ¬ b ∣ c*a :=
    fun hd => (Nat.le_of_dvd hc0 (hab.dvd_of_dvd_mul_right hd)).not_gt (by omega)
  have hdouble := divisorBlocks (a := c*a) (b := c*a) (r := b) (n := c*a*b)
    (by omega) (by positivity) (dvd_mul_right _ _) (by rw [mul_comm b]) hnot
  have hl := compositeProduct hc ha hn
  omega

theorem twinsOfSquare {c u : ℕ} (hc : c ∈ twinCoefficients)
    (hn : 100000 < c*u^2) (h : Erdos647Mod.Cand (c*u^2)) :
    (u-1).Prime ∧ (u+1).Prime := by
  obtain ⟨hc0,_,hc8,_,_⟩ := coefficientFacts c hc
  have hM := Erdos647Mod.mod360360_of_cand hn h
  have hlarge : 2060 < u := by
    by_contra! hsmall
    have hz := smallSquare c hc ⟨u,by omega⟩ hM
    change u = 0 at hz
    simp [hz] at hn
  have heven : 2 ∣ u := by
    by_contra hodd
    have hcop : Nat.Coprime 8 (u^2) :=
      ((Nat.prime_two.coprime_iff_not_dvd.mpr hodd).pow_left 3).pow_right 2
    exact hc8 (hcop.dvd_of_dvd_mul_right ((by decide : 8 ∣ 360360).trans hM))
  have hcop : (u-1).Coprime (u+1) := by
    apply Nat.coprime_of_dvd
    intro p hp hleft hright
    have hdiff := Nat.dvd_sub hright hleft
    rw [show u+1-(u-1) = 2 by omega] at hdiff
    have hp2 := (Nat.prime_dvd_prime_iff_eq hp Nat.prime_two).mp hdiff
    subst p
    omega
  have hcu : c ≤ c*u^2 := Nat.le_mul_of_pos_right c (pow_pos (by omega) _)
  have hbudget := Erdos647Mod.cand_budget h hc0 hcu
  have heq : c*u^2-c = c*(u-1)*(u+1) := by
    have hu : u = (u-1)+1 := by omega
    conv_lhs => rw [hu]
    have hs : ((u-1)+1)^2 = (u-1)*(u+1)+1 := by
      nth_rw 3 [hu]
      ring
    rw [hs, Nat.mul_add, Nat.mul_one, Nat.add_sub_cancel]
    ring
  rw [heq] at hbudget
  exact ⟨twinFactor hc (by omega) (by omega) hcop.symm hbudget,
    twinFactor hc (by omega) (by omega) hcop (by rwa [mul_right_comm])⟩

theorem noShiftedDivisor {n h d : ℕ} (hm : 360360 ∣ n) (hh : h ≤ n)
    (ho : ¬360360 ∣ h) (hd : d ∣ n-h) (hbig : 100000 < d) : ¬Erdos647Mod.Cand d := by
  intro cand
  have hsub := Nat.dvd_sub hm ((Erdos647Mod.mod360360_of_cand hbig cand).trans hd)
  rw [show n-(n-h) = h by omega] at hsub
  exact ho hsub

theorem noProperDivisor {q d : ℕ} (hq : q.Prime) (hbig : 100000 < d)
    (hproper : d < 360360*q) (hd : d ∣ 360360*q) : ¬Erdos647Mod.Cand d := by
  intro cand
  obtain ⟨a,rfl⟩ := Erdos647Mod.mod360360_of_cand hbig cand
  have ha := (Nat.dvd_prime hq).mp ((Nat.mul_dvd_mul_iff_left (by decide : 0 < 360360)).mp hd)
  rcases ha with rfl | rfl
  · simp only [Nat.mul_one] at cand
    exact Erdos647Mod.rung cand (k := 1) (d := 173)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact hproper.false

end Erdos647Powers

#print axioms Erdos647Powers.powerLower
#print axioms Erdos647Powers.differenceLower
#print axioms Erdos647Powers.noPower
#print axioms Erdos647Powers.noShiftedPower
#print axioms Erdos647Powers.twinsOfSquare
#print axioms Erdos647Powers.noShiftedDivisor
#print axioms Erdos647Powers.noProperDivisor
