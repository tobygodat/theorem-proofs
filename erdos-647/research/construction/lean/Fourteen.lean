import Mathlib.NumberTheory.LucasPrimality
import Mathlib.NumberTheory.ArithmeticFunction.Misc
import Mathlib.Tactic

namespace Erdos647Tuple
open ArithmeticFunction
set_option maxRecDepth 40000
set_option maxHeartbeats 0

private structure CertifiedPrime where
  value : ℕ
  prime : value.Prime

private def fast {p : ℕ} (a : ZMod p) : ℕ → ℕ → ZMod p
  | 0, _ => 1
  | w+1, e =>
    let b := fast a w (e/2)
    if e%2 = 0 then b*b else b*b*a

private theorem fast_spec {p : ℕ} (a : ZMod p) (w e : ℕ) (he : e < 2^w) :
    fast a w e = a^e := by
  induction w generalizing e with
  | zero =>
    have h : e=0 := by simpa only [pow_zero, Nat.lt_one_iff] using he
    simp [h, fast]
  | succ w ih =>
    rw [pow_succ] at he
    have hhalf : e/2 < 2^w := by omega
    simp only [fast, ih _ hhalf, ← pow_add]
    split
    · congr 1; omega
    · rw [← pow_succ]
      congr 1; omega

private theorem in_product {q : ℕ} (hq : q.Prime) (xs : List CertifiedPrime)
    (h : q ∣ (xs.map CertifiedPrime.value).prod) : ∃ x ∈ xs, x.value = q := by
  induction xs with
  | nil => exact (hq.not_dvd_one (by simpa using h)).elim
  | cons x xs ih =>
    simp only [List.map_cons, List.prod_cons] at h
    rcases hq.dvd_mul.mp h with h | h
    · exact ⟨x, by simp, ((Nat.prime_dvd_prime_iff_eq hq x.prime).mp h).symm⟩
    · obtain ⟨y, hy, hq'⟩ := ih h
      exact ⟨y, by simp [hy], hq'⟩

private theorem lucas (p a : ℕ) (factors : List CertifiedPrime)
    (hsize : p-1 < 2^80) (hprod : (factors.map CertifiedPrime.value).prod = p-1)
    (h1 : fast (a : ZMod p) 80 (p-1) = 1)
    (h2 : factors.all (fun f => decide (fast (a : ZMod p) 80 ((p-1)/f.value) ≠ 1)) = true) :
    p.Prime := by
  apply lucas_primality p a
  · rwa [fast_spec _ _ _ hsize] at h1
  · intro q hq hdvd
    rw [← hprod] at hdvd
    obtain ⟨f,hf,rfl⟩ := in_product hq factors hdvd
    have hsmall : (p-1)/f.value < 2^80 := lt_of_le_of_lt (Nat.div_le_self _ _) hsize
    have good := List.all_eq_true.mp h2 f hf
    simpa only [decide_eq_true_eq, fast_spec _ _ _ hsmall] using good

private theorem p_2 : Nat.Prime 2 := by decide
private theorem p_3 : Nat.Prime 3 := by decide
private theorem p_5 : Nat.Prime 5 := by decide
private theorem p_7 : Nat.Prime 7 := by decide
private theorem p_11 : Nat.Prime 11 := by decide
private theorem p_13 : Nat.Prime 13 := by decide
private theorem p_17 : Nat.Prime 17 := by decide
private theorem p_19 : Nat.Prime 19 := by decide
private theorem p_29 : Nat.Prime 29 := by decide
private theorem p_31 : Nat.Prime 31 := by decide
private theorem p_37 : Nat.Prime 37 := by decide
private theorem p_41 : Nat.Prime 41 := by decide
private theorem p_43 : Nat.Prime 43 := by decide
private theorem p_47 : Nat.Prime 47 := by decide

private theorem p_113 : Nat.Prime 113 :=
  lucas 113 3
    [⟨2, p_2⟩, ⟨2, p_2⟩, ⟨2, p_2⟩, ⟨2, p_2⟩, ⟨7, p_7⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_131 : Nat.Prime 131 :=
  lucas 131 2
    [⟨2, p_2⟩, ⟨5, p_5⟩, ⟨13, p_13⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_137 : Nat.Prime 137 :=
  lucas 137 3
    [⟨2, p_2⟩, ⟨2, p_2⟩, ⟨2, p_2⟩, ⟨17, p_17⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_151 : Nat.Prime 151 :=
  lucas 151 6
    [⟨2, p_2⟩, ⟨3, p_3⟩, ⟨5, p_5⟩, ⟨5, p_5⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_211 : Nat.Prime 211 :=
  lucas 211 2
    [⟨2, p_2⟩, ⟨3, p_3⟩, ⟨5, p_5⟩, ⟨7, p_7⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_223 : Nat.Prime 223 :=
  lucas 223 3
    [⟨2, p_2⟩, ⟨3, p_3⟩, ⟨37, p_37⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_233 : Nat.Prime 233 :=
  lucas 233 3
    [⟨2, p_2⟩, ⟨2, p_2⟩, ⟨2, p_2⟩, ⟨29, p_29⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_241 : Nat.Prime 241 :=
  lucas 241 7
    [⟨2, p_2⟩, ⟨2, p_2⟩, ⟨2, p_2⟩, ⟨2, p_2⟩, ⟨3, p_3⟩, ⟨5, p_5⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_263 : Nat.Prime 263 :=
  lucas 263 5
    [⟨2, p_2⟩, ⟨131, p_131⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_271 : Nat.Prime 271 :=
  lucas 271 6
    [⟨2, p_2⟩, ⟨3, p_3⟩, ⟨3, p_3⟩, ⟨3, p_3⟩, ⟨5, p_5⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_283 : Nat.Prime 283 :=
  lucas 283 3
    [⟨2, p_2⟩, ⟨3, p_3⟩, ⟨47, p_47⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_409 : Nat.Prime 409 :=
  lucas 409 21
    [⟨2, p_2⟩, ⟨2, p_2⟩, ⟨2, p_2⟩, ⟨3, p_3⟩, ⟨17, p_17⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_727 : Nat.Prime 727 :=
  lucas 727 5
    [⟨2, p_2⟩, ⟨3, p_3⟩, ⟨11, p_11⟩, ⟨11, p_11⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_1103 : Nat.Prime 1103 :=
  lucas 1103 5
    [⟨2, p_2⟩, ⟨19, p_19⟩, ⟨29, p_29⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_1201 : Nat.Prime 1201 :=
  lucas 1201 11
    [⟨2, p_2⟩, ⟨2, p_2⟩, ⟨2, p_2⟩, ⟨2, p_2⟩, ⟨3, p_3⟩, ⟨5, p_5⟩, ⟨5, p_5⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_1559 : Nat.Prime 1559 :=
  lucas 1559 19
    [⟨2, p_2⟩, ⟨19, p_19⟩, ⟨41, p_41⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_1627 : Nat.Prime 1627 :=
  lucas 1627 3
    [⟨2, p_2⟩, ⟨3, p_3⟩, ⟨271, p_271⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_1871 : Nat.Prime 1871 :=
  lucas 1871 14
    [⟨2, p_2⟩, ⟨5, p_5⟩, ⟨11, p_11⟩, ⟨17, p_17⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_2143 : Nat.Prime 2143 :=
  lucas 2143 3
    [⟨2, p_2⟩, ⟨3, p_3⟩, ⟨3, p_3⟩, ⟨7, p_7⟩, ⟨17, p_17⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_2707 : Nat.Prime 2707 :=
  lucas 2707 2
    [⟨2, p_2⟩, ⟨3, p_3⟩, ⟨11, p_11⟩, ⟨41, p_41⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_2741 : Nat.Prime 2741 :=
  lucas 2741 2
    [⟨2, p_2⟩, ⟨2, p_2⟩, ⟨5, p_5⟩, ⟨137, p_137⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_2909 : Nat.Prime 2909 :=
  lucas 2909 2
    [⟨2, p_2⟩, ⟨2, p_2⟩, ⟨727, p_727⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_3011 : Nat.Prime 3011 :=
  lucas 3011 2
    [⟨2, p_2⟩, ⟨5, p_5⟩, ⟨7, p_7⟩, ⟨43, p_43⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_6329 : Nat.Prime 6329 :=
  lucas 6329 3
    [⟨2, p_2⟩, ⟨2, p_2⟩, ⟨2, p_2⟩, ⟨7, p_7⟩, ⟨113, p_113⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_6619 : Nat.Prime 6619 :=
  lucas 6619 2
    [⟨2, p_2⟩, ⟨3, p_3⟩, ⟨1103, p_1103⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_8737 : Nat.Prime 8737 :=
  lucas 8737 5
    [⟨2, p_2⟩, ⟨2, p_2⟩, ⟨2, p_2⟩, ⟨2, p_2⟩, ⟨2, p_2⟩, ⟨3, p_3⟩, ⟨7, p_7⟩, ⟨13, p_13⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_9787 : Nat.Prime 9787 :=
  lucas 9787 3
    [⟨2, p_2⟩, ⟨3, p_3⟩, ⟨7, p_7⟩, ⟨233, p_233⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_15601 : Nat.Prime 15601 :=
  lucas 15601 23
    [⟨2, p_2⟩, ⟨2, p_2⟩, ⟨2, p_2⟩, ⟨2, p_2⟩, ⟨3, p_3⟩, ⟨5, p_5⟩, ⟨5, p_5⟩, ⟨13, p_13⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_22619 : Nat.Prime 22619 :=
  lucas 22619 2
    [⟨2, p_2⟩, ⟨43, p_43⟩, ⟨263, p_263⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_23671 : Nat.Prime 23671 :=
  lucas 23671 3
    [⟨2, p_2⟩, ⟨3, p_3⟩, ⟨3, p_3⟩, ⟨5, p_5⟩, ⟨263, p_263⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_34949 : Nat.Prime 34949 :=
  lucas 34949 2
    [⟨2, p_2⟩, ⟨2, p_2⟩, ⟨8737, p_8737⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_173249 : Nat.Prime 173249 :=
  lucas 173249 3
    [⟨2, p_2⟩, ⟨2, p_2⟩, ⟨2, p_2⟩, ⟨2, p_2⟩, ⟨2, p_2⟩, ⟨2, p_2⟩, ⟨2707, p_2707⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_181039 : Nat.Prime 181039 :=
  lucas 181039 3
    [⟨2, p_2⟩, ⟨3, p_3⟩, ⟨11, p_11⟩, ⟨13, p_13⟩, ⟨211, p_211⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_279593 : Nat.Prime 279593 :=
  lucas 279593 3
    [⟨2, p_2⟩, ⟨2, p_2⟩, ⟨2, p_2⟩, ⟨34949, p_34949⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_352333 : Nat.Prime 352333 :=
  lucas 352333 6
    [⟨2, p_2⟩, ⟨2, p_2⟩, ⟨3, p_3⟩, ⟨3, p_3⟩, ⟨9787, p_9787⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_662789 : Nat.Prime 662789 :=
  lucas 662789 10
    [⟨2, p_2⟩, ⟨2, p_2⟩, ⟨7, p_7⟩, ⟨23671, p_23671⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_8406829 : Nat.Prime 8406829 :=
  lucas 8406829 10
    [⟨2, p_2⟩, ⟨2, p_2⟩, ⟨3, p_3⟩, ⟨3, p_3⟩, ⟨3, p_3⟩, ⟨3, p_3⟩, ⟨3, p_3⟩, ⟨3, p_3⟩, ⟨3, p_3⟩, ⟨31, p_31⟩, ⟨31, p_31⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_8541751 : Nat.Prime 8541751 :=
  lucas 8541751 3
    [⟨2, p_2⟩, ⟨3, p_3⟩, ⟨5, p_5⟩, ⟨5, p_5⟩, ⟨5, p_5⟩, ⟨7, p_7⟩, ⟨1627, p_1627⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_38509343 : Nat.Prime 38509343 :=
  lucas 38509343 5
    [⟨2, p_2⟩, ⟨2909, p_2909⟩, ⟨6619, p_6619⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_18804306809 : Nat.Prime 18804306809 :=
  lucas 18804306809 3
    [⟨2, p_2⟩, ⟨2, p_2⟩, ⟨2, p_2⟩, ⟨7, p_7⟩, ⟨1201, p_1201⟩, ⟨279593, p_279593⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_83527024160407 : Nat.Prime 83527024160407 :=
  lucas 83527024160407 3
    [⟨2, p_2⟩, ⟨3, p_3⟩, ⟨211, p_211⟩, ⟨1559, p_1559⟩, ⟨1871, p_1871⟩, ⟨22619, p_22619⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_8394718301733391 : Nat.Prime 8394718301733391 :=
  lucas 8394718301733391 3
    [⟨2, p_2⟩, ⟨3, p_3⟩, ⟨5, p_5⟩, ⟨11, p_11⟩, ⟨241, p_241⟩, ⟨2741, p_2741⟩, ⟨38509343, p_38509343⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_10524405044211283 : Nat.Prime 10524405044211283 :=
  lucas 10524405044211283 3
    [⟨2, p_2⟩, ⟨3, p_3⟩, ⟨3, p_3⟩, ⟨7, p_7⟩, ⟨83527024160407, p_83527024160407⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_10844458250789450983 : Nat.Prime 10844458250789450983 :=
  lucas 10844458250789450983 3
    [⟨2, p_2⟩, ⟨3, p_3⟩, ⟨2143, p_2143⟩, ⟨6329, p_6329⟩, ⟨15601, p_15601⟩, ⟨8541751, p_8541751⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_809719549392279006731 : Nat.Prime 809719549392279006731 :=
  lucas 809719549392279006731 2
    [⟨2, p_2⟩, ⟨5, p_5⟩, ⟨151, p_151⟩, ⟨181039, p_181039⟩, ⟨352333, p_352333⟩, ⟨8406829, p_8406829⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_3886653837082939232309 : Nat.Prime 3886653837082939232309 :=
  lucas 3886653837082939232309 2
    [⟨2, p_2⟩, ⟨2, p_2⟩, ⟨283, p_283⟩, ⟨409, p_409⟩, ⟨8394718301733391, p_8394718301733391⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_4318504263425488035899 : Nat.Prime 4318504263425488035899 :=
  lucas 4318504263425488035899 2
    [⟨2, p_2⟩, ⟨173249, p_173249⟩, ⟨662789, p_662789⟩, ⟨18804306809, p_18804306809⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_4858317296353674040387 : Nat.Prime 4858317296353674040387 :=
  lucas 4858317296353674040387 3
    [⟨2, p_2⟩, ⟨3, p_3⟩, ⟨809719549392279006731, p_809719549392279006731⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_6477756395138232053849 : Nat.Prime 6477756395138232053849 :=
  lucas 6477756395138232053849 3
    [⟨2, p_2⟩, ⟨2, p_2⟩, ⟨2, p_2⟩, ⟨809719549392279006731, p_809719549392279006731⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_7773307674165878464619 : Nat.Prime 7773307674165878464619 :=
  lucas 7773307674165878464619 2
    [⟨2, p_2⟩, ⟨3886653837082939232309, p_3886653837082939232309⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_8637008526850976071799 : Nat.Prime 8637008526850976071799 :=
  lucas 8637008526850976071799 23
    [⟨2, p_2⟩, ⟨4318504263425488035899, p_4318504263425488035899⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_12955512790276464107699 : Nat.Prime 12955512790276464107699 :=
  lucas 12955512790276464107699 2
    [⟨2, p_2⟩, ⟨6477756395138232053849, p_6477756395138232053849⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_15546615348331756929239 : Nat.Prime 15546615348331756929239 :=
  lucas 15546615348331756929239 23
    [⟨2, p_2⟩, ⟨7773307674165878464619, p_7773307674165878464619⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_19433269185414696161549 : Nat.Prime 19433269185414696161549 :=
  lucas 19433269185414696161549 2
    [⟨2, p_2⟩, ⟨2, p_2⟩, ⟨4858317296353674040387, p_4858317296353674040387⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_25911025580552928215399 : Nat.Prime 25911025580552928215399 :=
  lucas 25911025580552928215399 43
    [⟨2, p_2⟩, ⟨12955512790276464107699, p_12955512790276464107699⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_38866538370829392323099 : Nat.Prime 38866538370829392323099 :=
  lucas 38866538370829392323099 2
    [⟨2, p_2⟩, ⟨19433269185414696161549, p_19433269185414696161549⟩]
    (by decide) (by decide) (by decide) (by decide)

private theorem p_77733076741658784646199 : Nat.Prime 77733076741658784646199 :=
  lucas 77733076741658784646199 31
    [⟨2, p_2⟩, ⟨38866538370829392323099, p_38866538370829392323099⟩]
    (by decide) (by decide) (by decide) (by decide)

private structure Point where
  shift : ℕ
  smallPart : ℕ
  largePrime : CertifiedPrime
  smallCount : ℕ

private def points : List Point := [
  ⟨1,1,⟨77733076741658784646199,p_77733076741658784646199⟩,1⟩,
  ⟨2,2,⟨38866538370829392323099,p_38866538370829392323099⟩,2⟩,
  ⟨3,3,⟨25911025580552928215399,p_25911025580552928215399⟩,2⟩,
  ⟨4,4,⟨19433269185414696161549,p_19433269185414696161549⟩,3⟩,
  ⟨5,5,⟨15546615348331756929239,p_15546615348331756929239⟩,2⟩,
  ⟨6,6,⟨12955512790276464107699,p_12955512790276464107699⟩,4⟩,
  ⟨8,16,⟨4858317296353674040387,p_4858317296353674040387⟩,5⟩,
  ⟨9,9,⟨8637008526850976071799,p_8637008526850976071799⟩,3⟩,
  ⟨10,10,⟨7773307674165878464619,p_7773307674165878464619⟩,4⟩,
  ⟨12,12,⟨6477756395138232053849,p_6477756395138232053849⟩,6⟩,
  ⟨18,18,⟨4318504263425488035899,p_4318504263425488035899⟩,6⟩,
  ⟨20,20,⟨3886653837082939232309,p_3886653837082939232309⟩,6⟩,
  ⟨24,96,⟨809719549392279006731,p_809719549392279006731⟩,12⟩,
  ⟨56,7168,⟨10844458250789450983,p_10844458250789450983⟩,22⟩]

def n : ℕ := 77733076741658784646200

def shifts : List ℕ := [1,2,3,4,5,6,8,9,10,12,18,20,24,56]

def cofactors : List ℕ := points.map (fun x => x.largePrime.value)

private theorem pointChecks : ∀ x ∈ points,
    n-x.shift = x.smallPart*x.largePrime.value ∧
    x.smallPart.Coprime x.largePrime.value ∧ (sigma 0) x.smallPart = x.smallCount ∧
    2*x.smallCount ≤ x.shift+2 ∧ 13 < x.largePrime.value ∧
    x.smallPart ∣ 360360^4 := by decide

theorem passes_fourteen :
    shifts.length = 14 ∧ n % 128 = 56 ∧
    cofactors.Nodup ∧
    ∀ k ∈ shifts, ∃ d q : ℕ, q ∈ cofactors ∧ q.Prime ∧ 13 < q ∧ d ∣ 360360^4 ∧
      d.Coprime q ∧ n-k = d*q ∧ (sigma 0) (n-k) ≤ k+2 := by
  refine ⟨by decide, by decide, by decide, ?_⟩
  intro k hk
  have h : points.map Point.shift = shifts := by decide
  rw [← h] at hk
  obtain ⟨x,hx,rfl⟩ := List.mem_map.mp hk
  obtain ⟨he,hcop,ht,hbound,hbig,hsmooth⟩ := pointChecks x hx
  refine ⟨x.smallPart,x.largePrime.value,List.mem_map.mpr ⟨x,hx,rfl⟩,
    x.largePrime.prime,hbig,hsmooth,hcop,he,?_⟩
  have hp2 : (sigma 0) x.largePrime.value = 2 := by
    simpa using sigma_zero_apply_prime_pow (i := 1) x.largePrime.prime
  rw [he,isMultiplicative_sigma.map_mul_of_coprime hcop, hp2,ht]
  omega

private theorem prime_count (p : ℕ) (hp : p.Prime) : (sigma 0) p = 2 := by
  simpa using sigma_zero_apply_prime_pow (i := 1) hp

private theorem four_primes (a b c d : ℕ) (ha : a.Prime) (hb : b.Prime)
    (hc : c.Prime) (hd : d.Prime) (habcd : a.Coprime (b*(c*d)))
    (hbcd : b.Coprime (c*d)) (hcd : c.Coprime d) :
    (sigma 0) (a*(b*(c*d))) = 16 := by
  rw [isMultiplicative_sigma.map_mul_of_coprime habcd,
    isMultiplicative_sigma.map_mul_of_coprime hbcd,
    isMultiplicative_sigma.map_mul_of_coprime hcd,
    prime_count _ ha, prime_count _ hb, prime_count _ hc, prime_count _ hd]
  decide

theorem fails_at_eleven : (sigma 0) (n-11) = 16 ∧ 11+2 < (sigma 0) (n-11) := by
  have he : n-11 = 11*(223*(3011*10524405044211283)) := by decide
  have hs := (congrArg (sigma 0) he).trans
    (four_primes _ _ _ _ p_11 p_223 p_3011 p_10524405044211283
      (by decide) (by decide) (by decide))
  exact ⟨hs, lt_of_lt_of_eq (by decide : 11+2 < 16) hs.symm⟩

end Erdos647Tuple
#print axioms Erdos647Tuple.passes_fourteen
#print axioms Erdos647Tuple.fails_at_eleven
