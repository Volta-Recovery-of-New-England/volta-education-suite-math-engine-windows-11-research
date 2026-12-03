import R106.F5Sym

/-!
# F5 class (b): canonical shape and bounds on `K` (follow-up, 2026-12-02)

Canonical members `{(2,k), (P,e), (Q,f)}` with `P ≠ Q` odd primes. `K = g·T²` is bounded by
`Kb k e f = lcm(k,e,f)² · G`, where `G = 1` if some exponent is 1 and
`G = gcd(k e, k f, e f)` otherwise.
-/

namespace R106.F5Base
open R106.ClosedF2 R106.Unique R106.F5Glue R106.F5Sym

/-- `gcd(aX, bY) ∣ ab` when `X, Y` are coprime. -/
lemma gcd_mul_dvd_of_coprime {a b X Y : ℕ} (h : Nat.Coprime X Y) : Nat.gcd (a * X) (b * Y) ∣ a * b := by
  have h1 : Nat.gcd (a * X) (b * Y) ∣ a * b * X :=
    (Nat.gcd_dvd_left _ _).trans ⟨b, by ring⟩
  have h2 : Nat.gcd (a * X) (b * Y) ∣ a * b * Y :=
    (Nat.gcd_dvd_right _ _).trans ⟨a, by ring⟩
  have := Nat.dvd_gcd h1 h2
  rwa [Nat.gcd_mul_left, h.gcd_eq_one, mul_one] at this

def Gb (k e f : ℕ) : ℕ := if k = 1 ∨ e = 1 ∨ f = 1 then 1 else Nat.gcd (Nat.gcd (k * e) (k * f)) (e * f)
def Kb (k e f : ℕ) : ℕ := Nat.lcm (Nat.lcm k e) f ^ 2 * Gb k e f

lemma lcm_dvd_lcm' {a b a' b' : ℕ} (h1 : a ∣ a') (h2 : b ∣ b') : Nat.lcm a b ∣ Nat.lcm a' b' :=
  Nat.lcm_dvd (h1.trans (Nat.dvd_lcm_left _ _)) (h2.trans (Nat.dvd_lcm_right _ _))

lemma TF_dvd_lcm (p q s α β γ : ℕ) : TF p q s α β γ ∣ Nat.lcm (Nat.lcm α β) γ := by
  unfold TF
  exact lcm_dvd_lcm' (lcm_dvd_lcm' (Nat.div_dvd_of_dvd (Nat.gcd_dvd_left _ _))
    (Nat.div_dvd_of_dvd (Nat.gcd_dvd_left _ _))) (Nat.div_dvd_of_dvd (Nat.gcd_dvd_left _ _))

lemma gF_dvd_Gb {P Q k e f : ℕ} (hP : P.Prime) (hQ : Q.Prime) (hP2 : P ≠ 2) (hQ2 : Q ≠ 2)
    (hPQ : P ≠ Q) (hk : 1 ≤ k) (he : 1 ≤ e) (hf : 1 ≤ f) : gF 2 P Q k e f ∣ Gb k e f := by
  unfold Gb gF
  split_ifs with h1
  · rcases h1 with h | h | h <;> subst h <;> simp
  · have c2P : Nat.Coprime (2 ^ (k - 1)) (P ^ (e - 1)) :=
      Nat.Coprime.pow _ _ ((Nat.coprime_primes Nat.prime_two hP).mpr (Ne.symm hP2))
    have c2Q : Nat.Coprime (2 ^ (k - 1)) (Q ^ (f - 1)) :=
      Nat.Coprime.pow _ _ ((Nat.coprime_primes Nat.prime_two hQ).mpr (Ne.symm hQ2))
    have cPQ : Nat.Coprime (P ^ (e - 1)) (Q ^ (f - 1)) :=
      Nat.Coprime.pow _ _ ((Nat.coprime_primes hP hQ).mpr hPQ)
    apply Nat.dvd_gcd
    · apply Nat.dvd_gcd
      · exact (Nat.gcd_dvd_left _ _).trans (gcd_mul_dvd_of_coprime c2P)
      · exact (Nat.dvd_gcd ((Nat.gcd_dvd_left _ _).trans (Nat.gcd_dvd_left _ _))
          (Nat.gcd_dvd_right _ _)).trans (gcd_mul_dvd_of_coprime c2Q)
    · exact (Nat.dvd_gcd ((Nat.gcd_dvd_left _ _).trans (Nat.gcd_dvd_right _ _))
        (Nat.gcd_dvd_right _ _)).trans (gcd_mul_dvd_of_coprime cPQ)

lemma Gb_pos (k e f : ℕ) (hk : 1 ≤ k) (he : 1 ≤ e) (hf : 1 ≤ f) : 0 < Gb k e f := by
  unfold Gb; split_ifs
  · exact one_pos
  · exact Nat.gcd_pos_of_pos_right _ (Nat.mul_pos (by omega) (by omega))

theorem Kc_le_Kb {P Q k e f : ℕ} (hP : P.Prime) (hQ : Q.Prime) (hP2 : P ≠ 2) (hQ2 : Q ≠ 2)
    (hPQ : P ≠ Q) (hk : 1 ≤ k) (he : 1 ≤ e) (hf : 1 ≤ f) : Kc 2 P Q k e f ≤ Kb k e f := by
  unfold Kc Kb
  have hL : 0 < Nat.lcm (Nat.lcm k e) f :=
    Nat.lcm_pos (Nat.lcm_pos (by omega) (by omega)) (by omega)
  have hT := Nat.le_of_dvd hL (TF_dvd_lcm 2 P Q k e f)
  have hg := Nat.le_of_dvd (Gb_pos k e f hk he hf) (gF_dvd_Gb hP hQ hP2 hQ2 hPQ hk he hf)
  rw [mul_comm (gF 2 P Q k e f)]
  exact Nat.mul_le_mul (Nat.pow_le_pow_left hT 2) hg

lemma Kc_pos {P Q k e f : ℕ} (hP : 0 < P) (hQ : 0 < Q) (hk : 1 ≤ k) (he : 1 ≤ e) (hf : 1 ≤ f) :
    0 < Kc 2 P Q k e f :=
  Nat.mul_pos (gF_pos 2 P Q k e f (by norm_num) hk) (pow_pos (TF_pos 2 P Q k e f hk he hf) 2)

/-- `T` is a multiple of `e/gcd(e,P)`; for odd `P` and `e = 2`, `T ≥ 2`. -/
lemma TF_ge_two_of_e2 {P Q k f : ℕ} (hP : P % 2 = 1) (hk : 1 ≤ k) (hf : 1 ≤ f) :
    2 ≤ TF 2 P Q k 2 f := by
  have hd : 2 / Nat.gcd 2 P ∣ TF 2 P Q k 2 f := dvdTb 2 P Q k 2 f
  have hg : Nat.gcd 2 P = 1 := Nat.coprime_two_left.mpr (Nat.odd_iff.mpr hP)
  rw [hg] at hd
  exact Nat.le_of_dvd (TF_pos 2 P Q k 2 f hk (by norm_num) hf) hd

/-- Class (b) in canonical form. -/
structure CB (k P e Q f : ℕ) : Prop where
  hP : P.Prime
  hQ : Q.Prime
  hP2 : P ≠ 2
  hQ2 : Q ≠ 2
  hPQ : P ≠ Q
  hk : 1 ≤ k
  he : 1 ≤ e
  hf : 1 ≤ f
  cls : ¬ ((k = 1 ∧ e = 1) ∨ (k = 1 ∧ f = 1) ∨ (e = 1 ∧ f = 1))
  rel : 2 ^ k + P ^ e = Q ^ f ∨ 2 ^ k + Q ^ f = P ^ e ∨ P ^ e + Q ^ f = 2 ^ k

lemma CB.swap {k P e Q f : ℕ} (h : CB k P e Q f) : CB k Q f P e where
  hP := h.hQ
  hQ := h.hP
  hP2 := h.hQ2
  hQ2 := h.hP2
  hPQ := Ne.symm h.hPQ
  hk := h.hk
  he := h.hf
  hf := h.he
  cls := by have := h.cls; omega
  rel := by
    rcases h.rel with r | r | r
    · exact Or.inr (Or.inl r)
    · exact Or.inl r
    · exact Or.inr (Or.inr (by rw [← r]; ring))

lemma CB.Podd {k P e Q f : ℕ} (h : CB k P e Q f) : P % 2 = 1 :=
  Nat.odd_iff.mp (h.hP.odd_of_ne_two h.hP2)
lemma CB.Qodd {k P e Q f : ℕ} (h : CB k P e Q f) : Q % 2 = 1 :=
  Nat.odd_iff.mp (h.hQ.odd_of_ne_two h.hQ2)
lemma CB.P3 {k P e Q f : ℕ} (h : CB k P e Q f) : 3 ≤ P := by
  have := h.hP.two_le; have := h.Podd; omega
lemma CB.Q3 {k P e Q f : ℕ} (h : CB k P e Q f) : 3 ≤ Q := by
  have := h.hQ.two_le; have := h.Qodd; omega

/-- `Nec` swap of the two odd members. -/
lemma nec_swapPQ {k P e Q f : ℕ} (h : Nec 2 P Q k e f) : Nec 2 Q P k f e := nec_swap23 h

end R106.F5Base
