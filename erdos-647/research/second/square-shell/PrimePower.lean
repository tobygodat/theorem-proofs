import SquareShell
import Structural

/-! An unbounded-base exclusion for the prime-power roots at the square correction. -/

open Finset ArithmeticFunction Erdos647SquareShell

namespace Erdos647PrimePower

theorem square_predecessor_budget {D n : ℕ} (hD : 16 ≤ D) (hn : 0 < n)
    (hu : n < (D+1)^2) (hs : S D n) (hf : ¬uncorrected D n) :
    sigma 0 (D^2-1) ≤ sigma 0 (D^2)+1 := by
  obtain ⟨k,hk,heq,hcount⟩ := correction_tie hD hn hu hs hf
  have h2 := Nat.pow_le_pow_left hD 2
  have ht := (witness_of_member hD hn hu hs).2 (k+1) (by omega) (by norm_num1 at h2; omega)
  rw [show n-(k+1)=D^2-1 by omega] at ht
  omega

private theorem pow_one_of_dvd {q m x : ℕ} (hc : q.Coprime m) (hd : m.totient ∣ x) :
    Nat.ModEq m (q^x) 1 := by
  obtain ⟨a,rfl⟩ := hd
  simpa only [pow_mul,one_pow] using (Nat.ModEq.pow_totient hc).pow a

private theorem force {q m x : ℕ} (hq : 0 < q) (hc : q.Coprime m)
    (hn : m ∣ q^x+x-1) (hphi : m.totient ∣ x) : m ∣ x := by
  have hp : 0 < q^x := pow_pos hq _
  have h1 := (Nat.modEq_zero_iff_dvd.mpr hn).add_right 1
  rw [Nat.sub_add_cancel (show 1 ≤ q^x+x by omega),zero_add] at h1
  have h2 := ((pow_one_of_dvd hc hphi).add_right x).symm.trans h1
  exact Nat.modEq_zero_iff_dvd.mp (Nat.ModEq.add_left_cancel (Nat.ModEq.refl 1)
    (show Nat.ModEq m (1+x) (1+0) by simpa only [add_zero] using h2))

theorem exponent_multiple {q x : ℕ} (hq : q.Prime) (hlarge : 13 < q) (he : 2 ∣ x)
    (hM : 360360 ∣ q^x+x-1) : 360360 ∣ x := by
  have small {p : ℕ} (hp : 0 < p) (hpq : p ≤ 13) : q.Coprime p :=
    hq.coprime_iff_not_dvd.mpr <| fun hd => by have := Nat.le_of_dvd hp hd; omega
  have hcop : q.Coprime 360360 := by
    change q.Coprime (8*9*5*7*11*13)
    repeat' apply Nat.Coprime.mul_right
    all_goals apply small <;> decide
  have step {m : ℕ} (h : m ∣ 360360) (hphi : m.totient ∣ x) : m ∣ x :=
    force hq.pos (hcop.coprime_dvd_right h) (h.trans hM) hphi
  have d3 : 3 ∣ x := step (by decide) (by convert he using 1; decide)
  have d4 : 4 ∣ x := step (by decide) (by convert he using 1; decide)
  have d5 : 5 ∣ x := step (by decide) (by convert d4 using 1; decide)
  have d6 : 6 ∣ x := (by decide : Nat.Coprime 2 3).mul_dvd_of_dvd_of_dvd he d3
  have d7 : 7 ∣ x := step (by decide) (by convert d6 using 1; decide)
  have d8 : 8 ∣ x := step (by decide) (by convert d4 using 1; decide)
  have d9 : 9 ∣ x := step (by decide) (by convert d6 using 1; decide)
  have d10 : 10 ∣ x := (by decide : Nat.Coprime 2 5).mul_dvd_of_dvd_of_dvd he d5
  have d11 : 11 ∣ x := step (by decide) (by convert d10 using 1; decide)
  have d12 : 12 ∣ x := (by decide : Nat.Coprime 4 3).mul_dvd_of_dvd_of_dvd d4 d3
  have d13 : 13 ∣ x := step (by decide) (by convert d12 using 1; decide)
  have d72 := (by decide : Nat.Coprime 8 9).mul_dvd_of_dvd_of_dvd d8 d9
  have d360 := (by decide : Nat.Coprime 72 5).mul_dvd_of_dvd_of_dvd d72 d5
  have d2520 := (by decide : Nat.Coprime 360 7).mul_dvd_of_dvd_of_dvd d360 d7
  have d27720 := (by decide : Nat.Coprime 2520 11).mul_dvd_of_dvd_of_dvd d2520 d11
  exact (by decide : Nat.Coprime 27720 13).mul_dvd_of_dvd_of_dvd d27720 d13

private def primes : Finset ℕ :=
  {2,3,5,7,11,13,19,23,29,31,37,41,43,53,61,67,71,73,79,89,127,131,157,181,199,
   211,281,313,331,397,421,463,521,547,617,631,661,859,911,937,991,1093,1171,1321,
   2003,2311,2341,2521,2731,2861,3433,4621,6007,6553,8009,8191,8581,9241,16381,
   20021,25741,36037,51481,72073,120121,180181}

private def extra (p : ℕ) : ℕ :=
  if p=2 then 3 else if p=3 then 2 else if p≤13 then 1 else 0

set_option maxRecDepth 20000 in
set_option maxHeartbeats 6000000 in
private theorem table : ∀ p ∈ primes, p.Prime ∧ p^(extra p)*(p-1) ∣ 360360 := by
  have primality : ∀ p ∈ primes, p.Prime := by
    unfold primes
    simp only [Finset.forall_mem_insert, Finset.mem_singleton,forall_eq]
    norm_num
  have phi : ∀ p ∈ primes, p^(extra p)*(p-1) ∣ 360360 := by decide
  exact fun p hp => ⟨primality p hp,phi p hp⟩

private theorem copowers {s t : ℕ} (hs : s ∈ primes) (ht : t ∈ primes) (hne : s ≠ t) :
    (s^(extra s+1)).Coprime (t^(extra t+1)) :=
  Nat.coprime_pow_primes _ _ (table s hs).1 (table t ht).1 hne

set_option maxRecDepth 20000 in
set_option maxHeartbeats 1200000 in
private theorem primeProductCount :
    sigma 0 (∏ p ∈ primes, p^(extra p+1)) = 1867732837463092101120 := by
  rw [isMultiplicative_sigma.map_prod (fun p => p^(extra p+1)) primes
    (fun _ hs _ ht hne => copowers hs ht hne)]
  calc ∏ p ∈ primes, sigma 0 (p^(extra p+1)) = ∏ p ∈ primes, (extra p+1+1) :=
        Finset.prod_congr rfl (fun p hp => sigma_zero_apply_prime_pow (table p hp).1)
       _ = _ := by decide

set_option exponentiation.threshold 5000 in
theorem divisor_lower {q x : ℕ} (hq : q.Prime) (hlarge : 13 < q) (hx : 0 < x)
    (hM : 360360 ∣ x) : 1867732837463092101120 ≤ sigma 0 (q^x-1) := by
  let m := q^x-1
  have hpow : q ≤ q^x := Nat.le_self_pow hx.ne' _
  have hm : 0 < m := by dsimp [m]; omega
  have hprod : (∏ p ∈ primes, p^(extra p+1)) ∣ q*m := by
    apply Finset.prod_dvd_of_isRelPrime
    · exact fun _ hs _ ht hne => Nat.coprime_iff_isRelPrime.mp (copowers hs ht hne)
    intro p hp
    rcases eq_or_ne p q with rfl | hne
    · have h0 : extra p = 0 := by simp [extra,show p≠2 by omega,show p≠3 by omega,show ¬p≤13 by omega]
      simp [h0]
    · have hc := ((Nat.coprime_primes hq (table p hp).1).mpr hne.symm).pow_right (extra p+1)
      have hphi : (p^(extra p+1)).totient ∣ x := by
        rw [Nat.totient_prime_pow_succ (table p hp).1]
        exact (table p hp).2.trans hM
      exact dvd_mul_of_dvd_right (pow_one_of_dvd hc hphi).symm.dvd' q
  let W := ∏ p ∈ primes, p^(extra p+1)
  have hW : 0 < W := Finset.prod_pos (fun p hp => pow_pos (table p hp).1.pos _)
  have hsize : W^2 < 2^4096 := by
    let W' := ∏ p ∈ primes, p^(extra p+1)
    have hnum : W' < 2^2048 := by
      set_option maxRecDepth 20000 in decide
    calc W^2 < ((2:ℕ)^2048)^2 := Nat.pow_lt_pow_left hnum (by decide)
         _ = 2^4096 := (pow_mul 2 2048 2).symm
  have hmin : 360360 ≤ x := Nat.le_of_dvd hx hM
  have hqm : q^x ≤ q*m := by
    have hmul := Nat.mul_le_mul_right m hq.two_le
    dsimp only [m] at hm hmul ⊢
    omega
  have hbig := hsize.trans_le <| (Nat.pow_le_pow_right (by decide : 0 < 2)
    (show 4096 ≤ x by omega)).trans ((Nat.pow_le_pow_left hq.two_le x).trans hqm)
  obtain ⟨u,hu⟩ := hprod
  change q*m = W*u at hu
  have hWu : W < u := by
    by_contra! h
    have := Nat.mul_le_mul_left W h
    rw [hu, pow_two] at hbig
    omega
  have hcount := Erdos647Mod.two_mul_tau_le W u hW hWu
  rw [← hu,show sigma 0 W = 1867732837463092101120 from primeProductCount] at hcount
  have hc : q.Coprime m := hq.coprime_iff_not_dvd.mpr <| by
    intro hd
    have hqdiv : q ∣ q^x := dvd_pow_self q hx.ne'
    have heq : m+1=q^x := Nat.sub_add_cancel (by omega)
    have h1 : q ∣ 1 := (Nat.dvd_add_iff_right hd).mpr (heq.symm ▸ hqdiv)
    have := Nat.le_of_dvd (by decide : 0 < 1) h1
    omega
  have hprime : sigma 0 q = 2 := by simpa only [pow_one] using (sigma_zero_apply_prime_pow (i := 1) hq)
  rw [isMultiplicative_sigma.map_mul_of_coprime hc, hprime] at hcount
  dsimp only [m] at hcount
  omega

theorem no_prime_power_tie {q e : ℕ} (hq : q.Prime) (hlarge : 13 < q) (he : 0 < e)
    (hbound : e ≤ 933866418731546050558) :
    ¬passes (q^(2*e)+2*e-1) := by
  let x := 2*e
  let n := q^x+x-1
  intro h
  change passes n at h
  have hc : Erdos647Mod.Cand n := by
    intro m hm
    by_cases h0 : m=0
    · simp [h0]
    · have ht := h (n-m) (by omega) (by omega)
      rw [Nat.sub_sub_self hm.le] at ht
      omega
  have hx : 0 < x := by dsimp [x]; omega
  have h2 : 2 ≤ x := by dsimp [x]; omega
  have hpow : q ≤ q^x := Nat.le_self_pow hx.ne' q
  have ht := h x hx (by dsimp [n]; omega)
  have hdiff : n-x=q^x-1 := by dsimp [n]; omega
  rw [hdiff] at ht
  by_cases hne : 100000 < n
  swap
  · have hsmall : x < 6 := by
      by_contra! h6
      have hh := (Nat.pow_le_pow_left (show 14 ≤ q by omega) 6).trans (Nat.pow_le_pow_right hq.pos h6)
      dsimp only [n] at hne
      norm_num1 at hh
      omega
    have get {a : ℕ} (ha : 0 < a) (hal : a ≤ 13) (hphi : a.totient = 2) : a ∣ q^x-1 := by
      have hcop : q.Coprime a := hq.coprime_iff_not_dvd.mpr <| fun hd => by
        have := Nat.le_of_dvd ha hd
        omega
      exact (pow_one_of_dvd hcop (hphi ▸ dvd_mul_right 2 e)).symm.dvd'
    have hd : 12 ∣ q^x-1 := (by decide : Nat.Coprime 3 4).mul_dvd_of_dvd_of_dvd
      (get (by decide) (by decide) (by decide)) (get (by decide) (by decide) (by decide))
    obtain ⟨v,hv⟩ := hd
    have hbig := (Nat.pow_le_pow_left (show 14 ≤ q by omega) 2).trans (Nat.pow_le_pow_right hq.pos h2)
    have hcount := Erdos647Mod.two_mul_tau_le 12 v (by decide) (by norm_num1 at hbig; omega)
    rw [← hv,show sigma 0 12 = 6 by decide] at hcount
    omega
  have hm := Erdos647Mod.mod360360_of_cand hne hc
  have hdiv := exponent_multiple hq hlarge (dvd_mul_right 2 e) hm
  have hlow := divisor_lower hq hlarge hx hdiv
  dsimp only [x] at ht hlow
  omega

theorem correction_redundant {q e n : ℕ} (hq : q.Prime) (hlarge : 13 < q)
    (he : 0 < e) (hbound : e ≤ 933866418731546050558) (hD : 16 ≤ q^e)
    (hn : 0 < n) (hu : n < (q^e+1)^2) :
    S (q^e) n ↔ uncorrected (q^e) n := by
  constructor
  · intro hs
    by_contra hf
    obtain ⟨k,hk,heq,hcount⟩ := correction_tie hD hn hu hs hf
    have hpow : (q^e)^2 = q^(2*e) := by rw [← pow_mul,mul_comm e 2]
    rw [hpow,sigma_zero_apply_prime_pow hq] at hcount
    rw [hpow] at heq
    have hform : n = q^(2*e)+2*e-1 := by omega
    exact no_prime_power_tie hq hlarge he hbound
      (hform ▸ (witness_of_member hD hn hu hs).2)
  · intro h k hk
    exact (Nat.sub_le _ _).trans (h k hk)

end Erdos647PrimePower

#print axioms Erdos647PrimePower.no_prime_power_tie
#print axioms Erdos647PrimePower.correction_redundant
