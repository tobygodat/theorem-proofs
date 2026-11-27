import Structural
open ArithmeticFunction

namespace Erdos647Residues

set_option maxRecDepth 40000
set_option maxHeartbeats 0

private def trialPrimes := [2,3,5,7,11,13,17,19,23,29,31]

private def exponent (p n : ℕ) : ℕ :=
  (List.range 13).foldl (fun best e => if p^e ∣ n then e else best) 0

-- A failed split returns the universal lower bound for a positive integer.
private def lower (n : ℕ) : List ℕ → ℕ
  | [] => 1
  | p :: ps =>
    let e := exponent p n
    let m := n/p^e
    if p.Prime ∧ p^e*m = n ∧ (p^e).Coprime m then
      (e+1)*lower m ps
    else 1

private theorem lower_le (ps : List ℕ) {n : ℕ} (hn : n ≠ 0) :
    lower n ps ≤ (sigma 0) n := by
  induction ps generalizing n with
  | nil => exact sigma_pos 0 n hn
  | cons p ps ih =>
    dsimp only [lower]
    split
    next h =>
      obtain ⟨hp,hm,hcop⟩ := h
      have hm0 : n / p ^ exponent p n ≠ 0 := by
        intro hz
        rw [hz, Nat.mul_zero] at hm
        exact hn hm.symm
      apply (Nat.mul_le_mul_left _ (ih hm0)).trans
      conv_rhs => rw [← hm, isMultiplicative_sigma.map_mul_of_coprime hcop,
        sigma_zero_apply_prime_pow hp]
    next _ => exact sigma_pos 0 n hn

private structure Profile where
  divisor : ℕ
  shift : ℕ
  allowed : List ℕ
  deriving Inhabited

private def valid (v : Profile) : Prop :=
  let d := v.divisor
  let b := v.shift+2
  0 < d ∧ d ∣ Nat.factorial 29 ∧ b < 2*lower d trialPrimes ∧
    (lower d trialPrimes ≤ b → 1 ∈ v.allowed) ∧
    (∀ w ∈ v.allowed, w ≤ 34) ∧
    ∀ w ∈ v.allowed, ∀ p : Fin 30, p.val.Prime → p.val ∣ d →
      lower (d*(p.val*w)) trialPrimes ≤ b → p.val*w ∈ v.allowed

private instance (v : Profile) : Decidable (valid v) := by unfold valid; infer_instance

private def profiles : Array Profile := #[
  ⟨32, 8, [1, 2, 4, 8, 16]⟩,
  ⟨272, 16, [1, 2, 4, 8, 16, 17, 34]⟩,
  ⟨152076, 36, []⟩,
  ⟨456228, 108, [1, 2, 3, 19, 23, 29]⟩,
  ⟨510255, 45, []⟩,
  ⟨570285, 45, []⟩,
  ⟨952476, 84, []⟩,
  ⟨1248072, 168, [1, 2]⟩,
  ⟨1496748, 132, [1, 2]⟩,
  ⟨1573656, 168, [1, 2]⟩,
  ⟨1904952, 168, [1, 2]⟩,
  ⟨2129064, 168, [1, 2]⟩,
  ⟨6894112, 152, [1, 2, 4, 8, 17, 19, 23, 29]⟩,
  ⟨18097044, 168, []⟩,
  ⟨28007330, 130, [1]⟩,
  ⟨47397020, 220, [1]⟩]

private theorem checked (i : Fin 16) : valid (profiles[i.val]!) := by
  fin_cases i <;> decide

private theorem tau_mono {a b : ℕ} (hb : b ≠ 0) (h : a ∣ b) :
    (sigma 0) a ≤ (sigma 0) b := by
  simp only [sigma_zero_apply]
  exact Finset.card_le_card (Nat.divisors_subset_of_dvd hb h)

private theorem allowed_multiplier (a : Profile) (ha : valid a) (u : ℕ) (hu : 0 < u)
    (ht : (sigma 0) (a.divisor*u) ≤ a.shift+2) : u ∈ a.allowed := by
  obtain ⟨hd,hfac,hbudget,hbase,_,hstep⟩ := ha
  induction u using Nat.strong_induction_on with
  | h u ih =>
    by_cases h1 : u = 1
    · subst u
      exact hbase ((lower_le _ (by omega)).trans (by simpa using ht))
    obtain ⟨p,hp,hdvd⟩ := Nat.exists_prime_and_dvd h1
    obtain ⟨v,rfl⟩ := hdvd
    have hv : 0 < v := by
      cases v with
      | zero => simp at hu
      | succ v => exact Nat.succ_pos v
    have hlt : v < p*v := lt_mul_of_one_lt_left hv hp.one_lt
    have hne : a.divisor*(p*v) ≠ 0 := (Nat.mul_pos hd hu).ne'
    have hs : a.divisor*v ∣ a.divisor*(p*v) := ⟨p, by ring⟩
    have hvA := ih v hlt hv ((tau_mono hne hs).trans ht)
    by_cases hpd : p ∣ a.divisor
    · have hpb : p ≤ 29 := hp.dvd_factorial.mp (hpd.trans hfac)
      exact hstep v hvA ⟨p,by omega⟩ hp hpd ((lower_le _ hne).trans ht)
    · have hdp : a.divisor*p ∣ a.divisor*(p*v) := ⟨v, by ring⟩
      have hbig := (tau_mono hne hdp).trans ht
      have htwo : (sigma 0) p = 2 := by
        simpa using sigma_zero_apply_prime_pow (i := 1) hp
      rw [isMultiplicative_sigma.map_mul_of_coprime (hp.coprime_iff_not_dvd.mpr hpd).symm,
        htwo] at hbig
      have hl := lower_le trialPrimes (Nat.ne_of_gt hd)
      omega
private structure Row where
  period : ℕ
  residue : ℕ
  shift : ℕ
  factorIndex : ℕ
  deriving Inhabited

private def rows : Array Row := #[
  ⟨215441, 26180, 45, 5⟩,
  ⟨215441, 62832, 108, 3⟩,
  ⟨215441, 25925, 168, 11⟩,
  ⟨215441, 20944, 36, 2⟩,
  ⟨215441, 102885, 45, 4⟩,
  ⟨215441, 37486, 108, 3⟩,
  ⟨215441, 159580, 45, 4⟩,
  ⟨215441, 114224, 45, 4⟩,
  ⟨215441, 68868, 45, 4⟩,
  ⟨215441, 579, 168, 11⟩,
  ⟨215441, 74223, 130, 14⟩,
  ⟨215441, 211039, 36, 2⟩,
  ⟨215441, 193597, 45, 4⟩,
  ⟨215441, 86355, 132, 8⟩,
  ⟨215441, 152910, 45, 5⟩,
  ⟨215441, 97694, 132, 8⟩,
  ⟨215441, 52338, 132, 8⟩,
  ⟨215441, 177067, 132, 8⟩,
  ⟨215441, 13507, 45, 5⟩,
  ⟨215441, 50159, 108, 3⟩,
  ⟨215441, 13252, 168, 11⟩,
  ⟨215441, 8271, 36, 2⟩,
  ⟨215441, 168663, 168, 10⟩,
  ⟨215441, 89545, 45, 5⟩,
  ⟨215441, 9917, 168, 10⟩,
  ⟨215441, 126197, 108, 3⟩,
  ⟨215441, 180002, 168, 10⟩,
  ⟨215441, 154859, 168, 9⟩,
  ⟨215441, 133864, 168, 7⟩,
  ⟨215441, 142, 168, 7⟩,
  ⟨215441, 15000, 168, 7⟩,
  ⟨215441, 22429, 168, 7⟩,
  ⟨215441, 44716, 168, 7⟩,
  ⟨215441, 59574, 168, 7⟩,
  ⟨215441, 74432, 168, 7⟩,
  ⟨215441, 81861, 168, 7⟩,
  ⟨215441, 89290, 168, 13⟩,
  ⟨215441, 104148, 168, 7⟩,
  ⟨215441, 111577, 168, 7⟩,
  ⟨215441, 119006, 168, 7⟩,
  ⟨215441, 126435, 168, 7⟩,
  ⟨215441, 51822, 168, 9⟩,
  ⟨215441, 33088, 168, 9⟩,
  ⟨215441, 23721, 168, 9⟩,
  ⟨215441, 211061, 168, 9⟩,
  ⟨215441, 192327, 168, 9⟩,
  ⟨215441, 173593, 168, 9⟩,
  ⟨215441, 164226, 168, 9⟩,
  ⟨215441, 43934, 168, 10⟩,
  ⟨215441, 84309, 36, 2⟩,
  ⟨215441, 192052, 84, 6⟩,
  ⟨215441, 75891, 220, 15⟩,
  ⟨215441, 124018, 84, 6⟩,
  ⟨215441, 33306, 84, 6⟩,
  ⟨215441, 203391, 84, 6⟩,
  ⟨215441, 160347, 36, 2⟩,
  ⟨215441, 67323, 84, 6⟩,
  ⟨861764, 60268, 16, 1⟩,
  ⟨861764, 275709, 8, 0⟩,
  ⟨861764, 491150, 16, 1⟩,
  ⟨861764, 706591, 152, 12⟩]


private theorem facts : ∀ i : Fin 61,
    let a := rows[i.val]!
    let f := profiles[a.factorIndex]!
    let d := f.divisor
    a.factorIndex < 16 ∧ 1 ≤ a.shift ∧ a.shift = f.shift ∧
      34 < (360360*a.residue-a.shift)/d ∧
      360360*a.residue = d*((360360*a.residue-a.shift)/d)+a.shift ∧
      360360*a.period = d*((360360*a.period)/d) := by decide

private theorem periodic_identity {b s t r k d off stride : ℕ}
    (hm : t % s = r) (hr : b*r = d*off+k) (hs : b*s = d*stride) :
    b*t-k = d*(off+stride*(t/s)) := by
  let j := t/s
  have ht : r + s*j = t := by simpa only [j, hm] using Nat.mod_add_div t s
  have he : b*t = d*(off+stride*j)+k := by
    calc b*t = b*(r+s*j) := congrArg (b * ·) ht.symm
         _ = b*r+(b*s)*j := by ring
         _ = d*(off+stride*j)+k := by rw [hr,hs]; ring
  change b*t-k = d*(off+stride*j)
  rw [he, Nat.add_sub_cancel]


private theorem row_fails {t : ℕ} (i : Fin 61)
    (hm : t % (rows[i.val]!).period = (rows[i.val]!).residue) :
    ¬ Erdos647Mod.Cand (360360*t) := by
  intro hc
  let a := rows[i.val]!
  let f := profiles[a.factorIndex]!
  let d := f.divisor
  let off := (360360*a.residue-a.shift)/d
  let stride := 360360*a.period/d
  let u := off+stride*(t/a.period)
  obtain ⟨hi,hk,hmatch,hoff,hr,hs⟩ := facts i
  have c : valid f := checked ⟨a.factorIndex,hi⟩
  have hhi : 34 < u := by
    change 34 < off+stride*(t/a.period)
    change 34 < off at hoff
    omega
  have hpos := c.1
  have he : 360360*t-a.shift = d*u := periodic_identity hm hr hs
  have hn : a.shift ≤ 360360*t := by
    by_contra! h
    have : 360360*t-a.shift=0 := by omega
    have hgt : 0 < d*u := Nat.mul_pos hpos (by omega)
    omega
  have hbound := Erdos647Mod.cand_budget hc hk hn
  rw [he, hmatch] at hbound
  have hA := allowed_multiplier f c u (by omega) hbound
  have hmax := c.2.2.2.2.1 u hA
  omega

/-- The residues of the 57 single-shift exclusions, followed by the three-shift class. -/
def forbiddenResidues : List ℕ := [

  26180, 62832, 25925, 20944, 102885, 37486, 159580, 114224, 68868, 579, 74223, 211039, 193597, 86355, 152910, 97694, 52338, 177067, 13507, 50159, 13252, 8271, 168663, 89545, 9917, 126197, 180002, 154859, 133864, 142, 15000, 22429, 44716, 59574, 74432, 81861, 89290, 104148, 111577, 119006, 126435, 51822, 33088, 23721, 211061, 192327, 173593, 164226, 43934, 84309, 192052, 75891, 124018, 33306, 203391, 160347, 67323, 60268]

private theorem covered : ∀ i : Fin 57, (rows[i.val]!).period = 215441 := by decide
private theorem residue_mem (r : ℕ) (hr : r ∈ forbiddenResidues) :
    (∃ i : Fin 57, (rows[i.val]!).residue = r) ∨ r = 60268 := by
  have h : ∀ v ∈ forbiddenResidues,
      (∃ i : Fin 57, (rows[i.val]!).residue = v) ∨ v = 60268 := by decide
  exact h r hr

theorem excludes_58 {n : ℕ} (hn : 100000 < n)
    (hc : Erdos647Mod.Cand n) : (n / 360360) % 215441 ∉ forbiddenResidues := by
  obtain ⟨t,rfl⟩ := Erdos647Mod.mod360360_of_cand (by omega) hc
  have hq : 360360*t/360360 = t := by omega
  rw [hq]
  intro hmem
  rcases residue_mem _ hmem with ⟨i,hi⟩ | hr
  · have hm : t % (rows[i.val]!).period = (rows[i.val]!).residue := by
      rw [covered i, hi]
    exact row_fails ⟨i.val,by omega⟩ hm hc
  · have hm : (t % 861764) % 215441 = 60268 := by
      rw [Nat.mod_mod_of_dvd t (by decide : 215441 ∣ 861764), hr]
    have hl := Nat.mod_lt t (by decide : 0 < 861764)
    have cases : t % 861764 = 60268 ∨ t % 861764 = 275709 ∨
        t % 861764 = 491150 ∨ t % 861764 = 706591 := by omega
    rcases cases with e | e | e | e
    · exact row_fails 57 e hc
    · exact row_fails 58 e hc
    · exact row_fails 59 e hc
    · exact row_fails 60 e hc

theorem distinct_classes : forbiddenResidues.Nodup ∧ forbiddenResidues.length = 58 := by decide

end Erdos647Residues
#print axioms Erdos647Residues.excludes_58
#print axioms Erdos647Residues.distinct_classes
