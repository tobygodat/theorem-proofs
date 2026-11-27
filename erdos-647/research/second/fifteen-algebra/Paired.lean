import Structural

/-! Primes at paired supplementary shifts for every Erdős–Selfridge candidate. -/

open Finset ArithmeticFunction

namespace Erdos647Paired

private theorem three_divisors {a : ℕ} (ha : 1 < a) (hn : ¬a.Prime) : 3 ≤ sigma 0 a := by
  let p := a.minFac
  have hp : p.Prime := Nat.minFac_prime ha.ne'
  have hpd : p ∣ a := Nat.minFac_dvd a
  have ha0 : a ≠ 0 := by omega
  have hne : p ≠ a := fun h => hn (h ▸ hp)
  have sub : ({1,p,a} : Finset ℕ) ⊆ a.divisors := by
    intro x hx
    simp only [mem_insert,mem_singleton] at hx
    rcases hx with h | h | h <;> subst x <;> simp [Nat.mem_divisors,ha0,hpd]
  have hh := card_le_card sub
  rw [sigma_zero_apply]
  simpa [ha.ne,hp.ne_one.symm,hne] using hh

private theorem low_tau {w : ℕ} (hw : 0 < w) (hns : ¬IsSquare w) (ht : sigma 0 w ≤ 5) :
    w.Prime ∨ (∃ p q : ℕ, p.Prime ∧ q.Prime ∧ p < q ∧ w = p*q) ∨
    (∃ p : ℕ, p.Prime ∧ w = p^3) := by
  let p := w.minFac
  have hw1 : w ≠ 1 := by rintro rfl; exact hns ⟨1,rfl⟩
  have hp : p.Prime := Nat.minFac_prime hw1
  obtain ⟨a,t,hnt,hfac⟩ := Nat.exists_eq_pow_mul_and_not_dvd hw.ne' p hp.ne_one
  have hcop := (hp.coprime_iff_not_dvd.mpr hnt).pow_left a
  have ha : 0 < a := by
    by_contra! h
    have : a=0 := by omega
    apply hnt
    simpa [hfac,this] using (show p ∣ w by exact Nat.minFac_dvd w)
  have hτ := ht
  rw [hfac,isMultiplicative_sigma.map_mul_of_coprime hcop,sigma_zero_apply_prime_pow hp] at hτ
  by_cases hone : t=1
  · subst t
    simp only [mul_one] at hfac
    rw [show sigma 0 1 = 1 by decide,mul_one] at hτ
    have hbound : a ≤ 4 := by omega
    interval_cases a
    · exact Or.inl (by simpa only [hfac,pow_one] using hp)
    · exact (hns ⟨p,by rw [hfac,pow_two]⟩).elim
    · exact Or.inr (Or.inr ⟨p,hp,hfac⟩)
    · exact (hns ⟨p^2,by rw [hfac]; ring⟩).elim
  · have ht0 : 0 < t := by by_contra! hz; simp [show t=0 by omega] at hfac; omega
    have ht2 : 2 ≤ sigma 0 t := by
      by_cases hp' : t.Prime
      · have hh := sigma_zero_apply_prime_pow (i := 1) hp'
        simpa only [pow_one] using hh.ge
      · exact (by decide : 2 ≤ 3).trans (three_divisors (by omega) hp')
    have ha1 : a=1 := by nlinarith only [hτ,Nat.mul_le_mul_left (a+1) ht2,ha]
    have htprime : t.Prime := by
      by_contra! h
      have hh := three_divisors (by omega : 1<t) h
      rw [ha1] at hτ
      omega
    have hpt : p < t := by
      have hh : p ≤ t := Nat.minFac_le_of_dvd htprime.two_le (hfac ▸ dvd_mul_left t (p^a))
      exact lt_of_le_of_ne hh (fun he => hnt (he ▸ dvd_refl p))
    exact Or.inr (Or.inl ⟨p,t,hp,htprime,hpt,by simpa [ha1] using hfac⟩)

private theorem no_square {r b c j w : ℕ} (hb : 0 < b) (hmod : b ∣ r^j*w+1)
    (hr : Nat.ModEq b (c^2) r) (hn : ∀ a : Fin b, ¬b ∣ a.val^2+1) : ¬IsSquare w := by
  rintro ⟨v,rfl⟩
  have he : (c^j*v)^2 = (c^2)^j*(v*v) := by rw [mul_pow,←pow_mul,mul_comm j 2,pow_mul,pow_two v]
  have h1 := (((hr.pow j).mul_right (v*v)).add_right 1).trans (Nat.modEq_zero_iff_dvd.mpr hmod)
  rw [← he] at h1
  have h2 := (((Nat.mod_modEq (c^j*v) b).pow 2).add_right 1).trans h1
  exact hn ⟨_,Nat.mod_lt _ hb⟩ (Nat.modEq_zero_iff_dvd.mp h2)

/-- The split case has only one auxiliary prime besides the exhibited larger prime. -/
def SimpleAt (n h : ℕ) : Prop :=
  (∃ d p : ℕ, d ≤ 14406 ∧ p.Prime ∧ n=h+d*p) ∨
    (∃ p q : ℕ, p.Prime ∧ q.Prime ∧ p<q ∧ n=h+h*(p*q))

def CubeAt (n h : ℕ) : Prop := ∃ p : ℕ, p.Prime ∧ n=h*(p^3+1)

private theorem shapes {n s r b c : ℕ} (hn : 10^22<n) (hcand : Erdos647Mod.Cand n)
    (hs : 0<s) (hp : r.Prime) (hb : 0<b) (hcop : s.Coprime r)
    (hmod : Nat.ModEq b (c^2) r) (hns : ∀ a : Fin b, ¬b ∣ a.val^2+1)
    (hsdiv : s*(s*r) ∣ 360360) (hbdiv : b*(s*r) ∣ 360360)
    (hsmall : s*r≤42) (hbudget : s*r+2<12*sigma 0 s)
    (hcap : ∀ j : Fin 43, 2*(j.val+2)*sigma 0 s ≤ s*r+2 → s*r^(j.val+1)≤14406) :
    SimpleAt n (s*r) ∨ CubeAt n (s*r) := by
  let h := s*r
  have hh : 0<h := Nat.mul_pos hs hp.pos
  have hm := Erdos647Mod.mod360360_of_cand (by omega) hcand
  have hhn : h ∣ n := (dvd_mul_left h s).trans (hsdiv.trans hm)
  obtain ⟨x,hx⟩ := hhn
  have hxl : 1 < x := by
    by_contra! hle
    have := Nat.mul_le_mul_left h hle
    dsimp [h] at hx this
    omega
  let u := x-1
  have hu : 0<u := by dsimp [u];omega
  have hxu : u+1=x := by dsimp [u];omega
  have pull {a : ℕ} (hd : a*h ∣ n) : a ∣ x := by
    rw [hx,mul_comm a h] at hd
    exact (Nat.mul_dvd_mul_iff_left hh).mp hd
  have hsu := pull (hsdiv.trans hm)
  have hbu := pull (hbdiv.trans hm)
  rw [← hxu] at hsu hbu
  have hsuC : s.Coprime u := (show (u+1).Coprime u by simp).coprime_dvd_left hsu
  obtain ⟨j,w,hnr,hw⟩ := Nat.exists_eq_pow_mul_and_not_dvd hu.ne' r hp.ne_one
  have hw0 : 0<w := by by_contra! hz; simp [show w=0 by omega] at hw; omega
  have hnw := no_square hb (hw ▸ hbu) hmod hns
  have hsw := hsuC.coprime_dvd_right (show w ∣ u by rw [hw];exact dvd_mul_left _ _)
  have hrt := (hp.coprime_iff_not_dvd.mpr hnr).pow_left (j+1)
  have hsplit : n=h+(s*r^(j+1))*w := by rw [hx,← hxu,hw];dsimp [h];ring
  have hcount := Erdos647Mod.cand_budget hcand hh (show h ≤ n by omega)
  rw [hsplit,Nat.add_sub_cancel_left,isMultiplicative_sigma.map_mul_of_coprime (hsw.mul_left hrt),
    isMultiplicative_sigma.map_mul_of_coprime (hcop.pow_right (j+1)),sigma_zero_apply_prime_pow hp] at hcount
  have hsτ : 0 < sigma 0 s := by rw [sigma_zero_apply];exact card_pos.mpr ⟨1,Nat.one_mem_divisors.mpr hs.ne'⟩
  have ht : sigma 0 w ≤ 5 := by
    by_contra! hbad
    have h1 := Nat.mul_le_mul_left (sigma 0 s) (show 2 ≤ j+1+1 by omega)
    have h2 := Nat.mul_le_mul h1 hbad
    dsimp only [h] at hcount
    nlinarith only [h2,hbudget,hcount]
  have forceZero (hfour : 4 ≤ sigma 0 w) : j=0 := by
    by_contra! hj
    have h1 := Nat.mul_le_mul_left (sigma 0 s) (show 3 ≤ j+1+1 by omega)
    have h2 := Nat.mul_le_mul h1 hfour
    dsimp only [h] at hcount
    nlinarith only [h2,hbudget,hcount]
  rcases low_tau hw0 hnw ht with hprime | ⟨p,q,hp',hq',hpq,hw'⟩ | ⟨p,hp',hw'⟩
  · have hp2 : sigma 0 w=2 := by simpa only [pow_one] using sigma_zero_apply_prime_pow (i:=1) hprime
    rw [hp2] at hcount
    have hj : j<43 := by
      have hh' := Nat.mul_le_mul_right (j+1+1) hsτ
      dsimp only [h] at hcount
      nlinarith only [hh',hcount,hsmall]
    exact Or.inl (Or.inl ⟨_,w,hcap ⟨j,hj⟩ (by dsimp [h] at hcount; nlinarith only [hcount]),hprime,hsplit⟩)
  · have h4 : sigma 0 w=4 := by
      rw [hw',isMultiplicative_sigma.map_mul_of_coprime ((Nat.coprime_primes hp' hq').mpr hpq.ne)]
      have h1 := sigma_zero_apply_prime_pow (i:=1) hp'
      have h2 := sigma_zero_apply_prime_pow (i:=1) hq'
      simp only [pow_one] at h1 h2
      rw [h1,h2]
      decide
    have hz := forceZero h4.ge
    rw [hz,pow_one,hw'] at hsplit
    exact Or.inl (Or.inr ⟨_,_,hp',hq',hpq,by simpa [h] using hsplit⟩)
  · have h4 := sigma_zero_apply_prime_pow (i:=3) hp'
    rw [← hw'] at h4
    have hz := forceZero h4.ge
    rw [hz,pow_one,hw'] at hsplit
    exact Or.inr ⟨p,hp',by dsimp [h] at hsplit ⊢;nlinarith only [hsplit]⟩

def shifts : Finset ℕ := {7,14,15,30,21,42}

theorem six_shapes {n h : ℕ} (hn : 10^22<n) (hc : Erdos647Mod.Cand n) (hh : h∈shifts) :
    SimpleAt n h ∨ CubeAt n h := by
  simp only [shifts,mem_insert,mem_singleton] at hh
  rcases hh with rfl|rfl|rfl|rfl|rfl|rfl
  · exact shapes (s:=1) (r:=7) (b:=3) (c:=1) hn hc (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact shapes (s:=2) (r:=7) (b:=3) (c:=1) hn hc (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact shapes (s:=3) (r:=5) (b:=11) (c:=4) hn hc (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact shapes (s:=6) (r:=5) (b:=11) (c:=4) hn hc (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact shapes (s:=3) (r:=7) (b:=3) (c:=1) hn hc (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)
  · exact shapes (s:=6) (r:=7) (b:=3) (c:=1) hn hc (by decide) (by decide) (by decide)
      (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)

private theorem cubes_do_not_double {p q : ℕ} (hp : p.Prime) (hq : q.Prime)
    (hp3 : 3<p) (hq3 : 3<q) (heq : p^3+1=2*(q^3+1)) : False := by
  obtain ⟨a,ha⟩ := hp.odd_of_ne_two (by omega)
  have ha1 : 1<a := by omega
  have hb1 : 1<p^2+p+1 := by omega
  have hf : a*(p^2+p+1)=q^3 := by rw [ha] at heq ⊢; nlinarith only [heq]
  have prime_dvd {d : ℕ} (hd : 1<d) (hdiv : d ∣ q^3) : q ∣ d := by
    obtain ⟨i,_,rfl⟩ := (Nat.dvd_prime_pow hq).mp hdiv
    apply dvd_pow_self
    rintro rfl
    simp at hd
  have ha' := prime_dvd ha1 (hf ▸ dvd_mul_right a (p^2+p+1))
  have hb' := prime_dvd hb1 (hf ▸ dvd_mul_left (p^2+p+1) a)
  have hpmod : Nat.ModEq q p 1 := by
    rw [ha]
    simpa only [zero_add] using ((dvd_mul_of_dvd_right ha' 2).modEq_zero_nat.add_right 1)
  have hm := (((hpmod.pow 2).add hpmod).add_right 1).symm.trans hb'.modEq_zero_nat
  have h3 : q∣3 := Nat.modEq_zero_iff_dvd.mp hm
  have := Nat.le_of_dvd (by decide : 0<3) h3
  omega

theorem no_paired_cubes {n h : ℕ} (hn : 10^22<n) (hh : 0<h) (hle : h≤42) :
    ¬(CubeAt n h ∧ CubeAt n (2*h)) := by
  rintro ⟨⟨p,hp,he⟩,⟨q,hq,he'⟩⟩
  have large {a v : ℕ} (hval : n=a*(v^3+1)) (ha : a≤84) : 3<v := by
    by_contra! h
    have := Nat.mul_le_mul ha (Nat.add_le_add_right (Nat.pow_le_pow_left h 3) 1)
    omega
  have hd : h*(p^3+1) = h*(2*(q^3+1)) := by rw [← he,he'];ring
  exact cubes_do_not_double hp hq (large he (by omega)) (large he' (by omega))
    (Nat.eq_of_mul_eq_mul_left hh hd)

theorem paired_shapes {n h : ℕ} (hn : 10^22<n) (hc : Erdos647Mod.Cand n)
    (hb : h∈({7,15,21}:Finset ℕ)) : SimpleAt n h ∨ SimpleAt n (2*h) := by
  have facts : ∀ t ∈ ({7,15,21}:Finset ℕ), t∈shifts ∧ 2*t∈shifts ∧ 0<t ∧ t≤42 := by decide
  obtain ⟨h1,h2,hpos,hle⟩ := facts h hb
  rcases six_shapes hn hc h1 with hs | hcube
  · exact Or.inl hs
  rcases six_shapes hn hc h2 with hs | hcube'
  · exact Or.inr hs
  exact (no_paired_cubes hn hpos hle ⟨hcube,hcube'⟩).elim

theorem large_factor {n h : ℕ} (hn : 10^22<n) (hh : 0<h) (hle : h≤42) (hs : SimpleAt n h) :
    ∃ p : ℕ, p.Prime ∧ p ∣ n-h ∧ ¬p^2 ∣ n-h ∧ n-h < h*p^2 := by
  have finish {a p : ℕ} (hp : p.Prime) (hfac : n-h=a*p) (hnd : ¬p ∣ a)
      (hbig : a*p < h*p^2) : p.Prime ∧ p ∣ n-h ∧ ¬p^2 ∣ n-h ∧ n-h < h*p^2 := by
    rw [hfac]
    exact ⟨hp,dvd_mul_left p a,by rwa [pow_two,Nat.mul_dvd_mul_iff_right hp.pos],hbig⟩
  rcases hs with ⟨d,p,hd,hp,he⟩ | ⟨p,q,hp,hq,hpq,he⟩
  · have hd0 : 0<d := by by_contra! hz; simp [show d=0 by omega] at he; omega
    have hdp : d<p := by
      by_contra! h
      have := Nat.mul_le_mul hd (h.trans hd)
      omega
    refine ⟨p,finish hp (by omega) (fun hdvd => hdp.not_ge (Nat.le_of_dvd hd0 hdvd)) ?_⟩
    exact ((Nat.mul_lt_mul_of_pos_right hdp hp.pos).trans_eq (pow_two p).symm).trans_le
      (Nat.le_mul_of_pos_left _ hh)
  · have hqbig : h<q := by
      by_contra! h
      have hv := Nat.mul_le_mul (hpq.le.trans (h.trans hle)) (h.trans hle)
      have := Nat.mul_le_mul hle hv
      omega
    have hqnh : ¬q ∣ h := fun hd => hqbig.not_ge (Nat.le_of_dvd hh hd)
    have hqnp : ¬q ∣ p := fun hd => hpq.not_ge (Nat.le_of_dvd hp.pos hd)
    have hmul : n-h=(h*p)*q := by rw [he,Nat.add_sub_cancel_left,mul_assoc]
    refine ⟨q,finish hq hmul (by simpa only [hq.dvd_mul,not_or] using And.intro hqnh hqnp) ?_⟩
    rw [mul_assoc,pow_two]
    exact Nat.mul_lt_mul_of_pos_left (Nat.mul_lt_mul_of_pos_right hpq hq.pos) hh

private theorem prime_pair_of_product {a b r s : ℕ} (ha : 1<a) (hb : 1<b)
    (hr : r.Prime) (hs : s.Prime) (he : a*b=r*s) : a.Prime ∧ b.Prime := by
  have ordered {x y : ℕ} (hy : 1<y) (hx : r∣x) (heq : x*y=r*s) : x.Prime ∧ y.Prime := by
    obtain ⟨v,hv⟩ := hx
    rw [hv,mul_assoc] at heq
    have hvy := Nat.eq_of_mul_eq_mul_left hr.pos heq
    have hys : y = s := ((Nat.dvd_prime hs).mp (hvy ▸ dvd_mul_left y v)).resolve_left hy.ne'
    have hv1 : v=1 := Nat.eq_of_mul_eq_mul_right hs.pos (by simpa [hys] using hvy)
    exact ⟨by simpa [hv,hv1] using hr, hys ▸ hs⟩
  have hd : r∣a*b := he ▸ dvd_mul_right r s
  rcases hr.dvd_mul.mp hd with hd | hd
  · exact ordered hb hd he
  · exact (ordered ha hd (by simpa only [mul_comm b a] using he)).symm

/-- A cube at a lower member of one of the three pairs forces two more explicit primes. -/
theorem cube_primes {n h q : ℕ} (hn : 10^22<n) (hc : Erdos647Mod.Cand n)
    (hh : h∈({7,15,21}:Finset ℕ)) (hq : q.Prime) (he : n=h*(q^3+1)) :
    ((q-1)/2).Prime ∧ (q^2+q+1).Prime := by
  have facts : ∀ t∈({7,15,21}:Finset ℕ), 2*t∈shifts ∧ 0<t ∧ t≤21 := by decide
  obtain ⟨hmem,hpos,hle⟩ := facts h hh
  have hqbig : 30000<q := by
    by_contra! h
    have := Nat.mul_le_mul hle (Nat.add_le_add_right (Nat.pow_le_pow_left h 3) 1)
    omega
  obtain ⟨a,ha⟩ := hq.odd_of_ne_two (by omega)
  let b := q^2+q+1
  have hab : n=2*h+2*h*(a*b) := by rw [he,ha]; dsimp [b]; rw [ha]; ring
  have hal : 14406<a := by omega
  have hbl : 14406<b := by dsimp [b];omega
  have hsimple : SimpleAt n (2*h) :=
    (six_shapes hn hc hmem).resolve_right (fun h2 =>
      no_paired_cubes hn hpos (by omega) ⟨⟨q,hq,he⟩,h2⟩)
  have habpr : a.Prime ∧ b.Prime := by
    rcases hsimple with ⟨d,p,hd,hp,hnp⟩ | ⟨r,s,hr,hs,_,hns⟩
    · have heq : d*p=2*h*(a*b) := by omega
      have hp3 : 3<p := by
        by_contra! hh'
        have := Nat.mul_le_mul hd hh'
        omega
      have divides {x : ℕ} (hx : 14406<x) (hxd : x∣a*b) : p∣x := by
        by_contra! hnd
        have hdiv : x∣d*p := heq ▸ (hxd.trans (dvd_mul_left (a*b) (2*h)))
        have hdvd := (hp.coprime_iff_not_dvd.mpr hnd).symm.dvd_of_dvd_mul_right hdiv
        have hd0 : 0<d := by by_contra! hz; simp [show d=0 by omega] at hnp; omega
        have := Nat.le_of_dvd hd0 hdvd
        omega
      have hpa := divides hal (dvd_mul_right a b)
      have hpb := divides hbl (dvd_mul_left b a)
      have hm : Nat.ModEq p q 1 := by
        rw [ha]
        simpa only [zero_add] using ((dvd_mul_of_dvd_right hpa 2).modEq_zero_nat.add_right 1)
      have h3 : p∣3 := Nat.modEq_zero_iff_dvd.mp
        ((((hm.pow 2).add hm).add_right 1).symm.trans hpb.modEq_zero_nat)
      exact (hp3.not_ge (Nat.le_of_dvd (by decide) h3)).elim
    · have heq : 2*h*(a*b)=2*h*(r*s) := by omega
      exact prime_pair_of_product (by omega) (by omega) hr hs
        (Nat.eq_of_mul_eq_mul_left (by omega) heq)
  exact ⟨by simpa [show (q-1)/2=a by omega] using habpr.1,habpr.2⟩

end Erdos647Paired

#print axioms Erdos647Paired.six_shapes
#print axioms Erdos647Paired.paired_shapes
#print axioms Erdos647Paired.large_factor
#print axioms Erdos647Paired.cube_primes
