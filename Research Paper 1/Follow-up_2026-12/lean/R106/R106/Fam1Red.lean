import R106.Fam1Chk

/-!
# Proof of the F4 reduction `F4Red` (follow-up, 2026-12-02)

* `strict_iff`: `F36Strict` on natural-number casts is the Boolean `strictN`.
* `red_core`: from `¬ F36Strict`, the gcd structure of `B, B'` gives
  (F1) `115 p^{e-1} ≤ 704 e₁e₂r₁r₂`, (F2) `115 e₁r₂ ≤ 589 e₂r₁` and its mirror, and for
  `e₁ = e₂ = 1` the sharper `115 e p^{e-1} ≤ 704 r₁r₂`.
* Elementary growth lemmas bound every case to the boxes of `Fam1Chk`.
* `f4Red : F4Red`.
-/

namespace R106.Fam1Red
open R106.Fam1Proof R106.Fam1Chk R106.Unique R106.F3

lemma strict_iff (A B B' : ℕ) :
    F36Strict (A : ℤ) (B : ℤ) (B' : ℤ) ↔ strictN A B B' = true := by
  simp only [strictN, decide_eq_true_eq]
  unfold F36Strict YY dd gg
  rw [Int.gcd_natCast_natCast, Int.gcd_natCast_natCast]
  constructor <;> intro h <;> exact_mod_cast h

/-- The arithmetic core of the reduction. -/
theorem red_core (p e r1 e1 r2 e2 : ℕ) (hp : p.Prime) (hr1 : r1.Prime) (hr2 : r2.Prime)
    (hpr1 : p ≠ r1) (hpr2 : p ≠ r2) (hr12 : r1 ≠ r2) (he : 2 ≤ e) (he1 : 1 ≤ e1) (he2 : 1 ≤ e2)
    (hns : strictN (e * p ^ (e - 1)) (e1 * r1 ^ (e1 - 1) * r2 ^ e2)
      (e2 * r1 ^ e1 * r2 ^ (e2 - 1)) = false) :
    115 * p ^ (e - 1) ≤ 704 * e1 * e2 * r1 * r2 ∧ 115 * e1 * r2 ≤ 589 * e2 * r1 ∧
      115 * e2 * r1 ≤ 589 * e1 * r2 ∧
      (e1 = 1 → e2 = 1 → 115 * (e * p ^ (e - 1)) ≤ 704 * r1 * r2) := by
  obtain ⟨u, rfl⟩ : ∃ u, e1 = u + 1 := ⟨e1 - 1, by omega⟩
  obtain ⟨v, rfl⟩ : ∃ v, e2 = v + 1 := ⟨e2 - 1, by omega⟩
  simp only [Nat.add_sub_cancel] at hns ⊢
  set X := p ^ (e - 1) with hX
  set K := r1 ^ u * r2 ^ v with hK
  set x := (u + 1) * r2 with hx
  set y := (v + 1) * r1 with hy
  set h := Nat.gcd x y with hh
  have hr1p := hr1.pos
  have hr2p := hr2.pos
  have hKp : 0 < K := by positivity
  have hxp : 0 < x := by positivity
  have hyp : 0 < y := by positivity
  have hhp : 0 < h := Nat.gcd_pos_of_pos_left _ hxp
  have hXp : 0 < X := by have := hp.pos; positivity
  have hep : 0 < e := by omega
  have hB : (u + 1) * r1 ^ u * r2 ^ (v + 1) = K * x := by rw [hK, hx]; ring
  have hB' : (v + 1) * r1 ^ (u + 1) * r2 ^ v = K * y := by rw [hK, hy]; ring
  rw [hB, hB'] at hns
  have hg : Nat.gcd (K * x) (K * y) = K * h := Nat.gcd_mul_left K x y
  have hb1 : K * x / (K * h) = x / h := Nat.mul_div_mul_left x h hKp
  have hb2 : K * y / (K * h) = y / h := Nat.mul_div_mul_left y h hKp
  have hx' : x / h * h = x := Nat.div_mul_cancel (Nat.gcd_dvd_left x y)
  have hy' : y / h * h = y := Nat.div_mul_cancel (Nat.gcd_dvd_right x y)
  simp only [strictN, hg, hb1, hb2] at hns
  set b1 := x / h with hb1d
  set b2 := y / h with hb2d
  set d := Nat.gcd (e * X) (K * h) with hd
  have hdp : 0 < d := Nat.gcd_pos_of_pos_left _ (by positivity)
  have hdA : d ∣ e * X := Nat.gcd_dvd_left _ _
  have hAd : 1 ≤ e * X / d := Nat.div_pos (Nat.le_of_dvd (by positivity) hdA) hdp
  have hAd' : e * X / d * d = e * X := Nat.div_mul_cancel hdA
  have hb1p : 0 < b1 := by
    rcases Nat.eq_zero_or_pos b1 with h0 | h0
    · rw [h0] at hx'; omega
    · exact h0
  have hb2p : 0 < b2 := by
    rcases Nat.eq_zero_or_pos b2 with h0 | h0
    · rw [h0] at hy'; omega
    · exact h0
  -- `115 Y ≤ 704 b₁ b₂`
  set Y := max (e * X / d) (max ((b1 + b2) * max b1 b2) ((b1 + b2) * (K * h / d))) with hYd
  have hY1 : e * X / d ≤ Y := le_max_left _ _
  have hY2 : (b1 + b2) * max b1 b2 ≤ Y := le_trans (le_max_left _ _) (le_max_right _ _)
  have hYp : 0 < Y := by omega
  have hmain : 115 * Y ≤ 704 * (b1 * b2) := by
    have : ¬ (0 < Y ∧ 704 * (Y + b1 * b2) < 819 * Y) := by simpa using hns
    omega
  -- `d ∣ e h`
  have hcop : Nat.Coprime X K := by
    have c1 : Nat.Coprime p r1 := (Nat.coprime_primes hp hr1).mpr hpr1
    have c2 : Nat.Coprime p r2 := (Nat.coprime_primes hp hr2).mpr hpr2
    exact Nat.Coprime.mul_right (Nat.Coprime.pow _ _ c1) (Nat.Coprime.pow _ _ c2)
  have hdeh : d ∣ e * h := by
    have h1 : d ∣ Nat.gcd (K * h) e * Nat.gcd (K * h) X := by
      rw [hd, Nat.gcd_comm]; exact Nat.gcd_mul_right_dvd_mul_gcd _ _ _
    have h2 : Nat.gcd (K * h) X ∣ h := by
      rw [Nat.gcd_comm, Nat.gcd_mul_right_right_of_gcd_eq_one hcop]
      exact Nat.gcd_dvd_right _ _
    exact h1.trans (mul_dvd_mul (Nat.gcd_dvd_right _ _) h2)
  have hdle : d ≤ e * h := Nat.le_of_dvd (by positivity) hdeh
  -- (F1)
  have hA : 115 * (e * X) ≤ 704 * (b1 * b2) * d := by
    have h1 : 115 * (e * X / d) ≤ 704 * (b1 * b2) := by linarith
    have h2 := Nat.mul_le_mul_right d h1
    calc 115 * (e * X) = 115 * (e * X / d) * d := by rw [mul_assoc, hAd']
      _ ≤ 704 * (b1 * b2) * d := h2
  have hF1a : 115 * X ≤ 704 * (b1 * b2) * h := by
    have h3 : 704 * (b1 * b2) * d ≤ 704 * (b1 * b2) * (e * h) := Nat.mul_le_mul_left _ hdle
    have : e * (115 * X) ≤ e * (704 * (b1 * b2) * h) := by
      calc e * (115 * X) = 115 * (e * X) := by ring
        _ ≤ 704 * (b1 * b2) * d := hA
        _ ≤ 704 * (b1 * b2) * (e * h) := h3
        _ = e * (704 * (b1 * b2) * h) := by ring
    exact Nat.le_of_mul_le_mul_left this hep
  have hxy : x * y = b1 * b2 * h * h := by rw [← hx', ← hy']; ring
  refine ⟨?_, ?_, ?_, ?_⟩
  · have h5 : 704 * (b1 * b2) * h ≤ 704 * (b1 * b2) * h * h := Nat.le_mul_of_pos_right _ hhp
    calc 115 * X ≤ 704 * (x * y) := by rw [hxy]; linarith
      _ = 704 * (u + 1) * (v + 1) * r1 * r2 := by rw [hx, hy]; ring
  · -- balance
    have hm1 : b1 ≤ max b1 b2 := le_max_left _ _
    have hm2 : b2 ≤ max b1 b2 := le_max_right _ _
    have hbal : 115 * b1 ≤ 589 * b2 := by
      have h6 := Nat.mul_le_mul_left (b1 + b2) hm1
      have : 115 * ((b1 + b2) * b1) ≤ 704 * (b1 * b2) := by linarith
      have : b1 * (115 * (b1 + b2)) ≤ b1 * (704 * b2) := by linarith
      have := Nat.le_of_mul_le_mul_left this hb1p
      omega
    have : 115 * (b1 * h) ≤ 589 * (b2 * h) := by
      have := Nat.mul_le_mul_right h hbal; linarith
    rw [hx', hy'] at this
    calc 115 * (u + 1) * r2 = 115 * x := by rw [hx]; ring
      _ ≤ 589 * y := this
      _ = 589 * (v + 1) * r1 := by rw [hy]; ring
  · have hm1 : b1 ≤ max b1 b2 := le_max_left _ _
    have hm2 : b2 ≤ max b1 b2 := le_max_right _ _
    have hbal : 115 * b2 ≤ 589 * b1 := by
      have h6 := Nat.mul_le_mul_left (b1 + b2) hm2
      have : 115 * ((b1 + b2) * b2) ≤ 704 * (b1 * b2) := by linarith
      have : b2 * (115 * (b1 + b2)) ≤ b2 * (704 * b1) := by linarith
      have := Nat.le_of_mul_le_mul_left this hb2p
      omega
    have : 115 * (b2 * h) ≤ 589 * (b1 * h) := by
      have := Nat.mul_le_mul_right h hbal; linarith
    rw [hx', hy'] at this
    calc 115 * (v + 1) * r1 = 115 * y := by rw [hy]; ring
      _ ≤ 589 * x := this
      _ = 589 * (u + 1) * r2 := by rw [hx]; ring
  · intro hu hv
    have hu0 : u = 0 := by omega
    have hv0 : v = 0 := by omega
    subst hu0 hv0
    have hK1 : K = 1 := by rw [hK]; simp
    have hh1 : h = 1 := by
      rw [hh, hx, hy]; simp only [zero_add, one_mul]
      exact (Nat.coprime_primes hr2 hr1).mpr (Ne.symm hr12)
    have hd1 : d = 1 := by
      have : d ∣ K * h := Nat.gcd_dvd_right _ _
      rw [hK1, hh1] at this; exact Nat.dvd_one.mp this
    have hb1' : b1 = r2 := by rw [hb1d, hh1, hx]; simp
    have hb2' : b2 = r1 := by rw [hb2d, hh1, hy]; simp
    rw [hd1, hb1', hb2'] at hA
    linarith

/-! ## Growth lemmas -/

lemma growA (b : ℕ) (hb : 20 ≤ b) : 1658624 ^ 2 * b ^ 4 + 13225 ^ 2 < 13225 ^ 2 * 3 ^ b := by
  induction b, hb using Nat.le_induction with
  | base => norm_num
  | succ n hn ih =>
    have h20 : 20 * n ^ 3 ≤ n ^ 4 := by
      rw [show n ^ 4 = n * n ^ 3 by ring]; exact Nat.mul_le_mul_right _ hn
    have h2 : n ^ 2 ≤ n ^ 3 := Nat.pow_le_pow_right (by omega) (by norm_num)
    have h1 : n ≤ n ^ 2 := by nlinarith
    have h4 : (n + 1) ^ 4 ≤ 3 * n ^ 4 := by nlinarith
    rw [pow_succ 3 n]
    nlinarith

lemma growB (n : ℕ) (hn : 7 ≤ n) : 1408 * (n + 1) ^ 2 + 115 < 115 * 3 ^ n := by
  induction n, hn using Nat.le_induction with
  | base => norm_num
  | succ m hm ih =>
    rw [pow_succ 3 m]
    nlinarith

/-! ## Soundness of the checkers -/

lemma rootOk_sound (M e : ℕ) (f : ℕ → Bool) (h : rootOk M e f = true) (p : ℕ) (hp : p ^ e = M)
    (he : 0 < e) : f p = true := by
  unfold rootOk at h
  simp only at h
  split_ifs at h with hk
  · have : p = iroot M e := Nat.pow_left_injective (by omega) (hp.trans hk.symm)
    rw [this]; exact h
  · simp only [decide_eq_true_eq] at h
    exfalso
    rcases lt_or_ge p (iroot M e + 1) with h1 | h1
    · have := Nat.pow_le_pow_left (show p ≤ iroot M e by omega) e
      omega
    · have := Nat.pow_le_pow_left h1 e
      omega

lemma okA_sound (a b t Xm M p e : ℕ) (h : okA a b t Xm M = true) (hpe : p ^ e = M) (he : 2 ≤ e)
    (hp3 : 3 ≤ p) (hX : p ^ (e - 1) ≤ Xm) :
    tupOK (p, e, 2, a, t, b) = true ∧ tupOK (p, e, t, b, 2, a) = true := by
  unfold okA at h
  rw [List.all_eq_true] at h
  have h3 : 3 ^ (e - 1) ≤ Xm := (Nat.pow_le_pow_left hp3 _).trans hX
  have hlog : e < Nat.log2 Xm + 2 := by
    have hXm0 : Xm ≠ 0 := by have := Nat.one_le_pow (e - 1) 3 (by norm_num); omega
    have : e - 1 ≤ Nat.log2 Xm :=
      (Nat.le_log2 hXm0).mpr ((Nat.pow_le_pow_left (by norm_num) _).trans h3)
    omega
  have H := h e (List.mem_range.mpr hlog)
  rw [if_pos ⟨he, h3⟩] at H
  have := rootOk_sound M e _ H p hpe (by omega)
  simpa [Bool.and_eq_true] using this

/-- **Case A** (`p` odd, the even prime power is `2^a`). -/
theorem caseA (p e a t b : ℕ) (hp : p.Prime) (hp2 : p ≠ 2) (ht : t.Prime) (ht2 : t ≠ 2)
    (he : 2 ≤ e) (ha : 1 ≤ a) (hb : 1 ≤ b)
    (heq : p ^ e + 1 = 2 ^ a * t ^ b ∨ 2 ^ a * t ^ b + 1 = p ^ e)
    (hF1 : 115 * p ^ (e - 1) ≤ 1408 * a * b * t) (hF2a : 115 * a * t ≤ 1178 * b)
    (hF2b : 230 * b ≤ 589 * a * t) :
    tupOK (p, e, 2, a, t, b) = true ∧ tupOK (p, e, t, b, 2, a) = true := by
  have hp3 : 3 ≤ p := by have := hp.two_le; omega
  have ht3 : 3 ≤ t := by have := ht.two_le; omega
  have hpX : p ≤ p ^ (e - 1) := by
    calc p = p ^ 1 := (pow_one p).symm
      _ ≤ p ^ (e - 1) := Nat.pow_le_pow_right hp.pos (by omega)
  have hpe : p ^ e = p * p ^ (e - 1) := by
    rw [← pow_succ']; congr 1; omega
  have hN : 2 ^ a * t ^ b ≤ p ^ (e - 1) * p ^ (e - 1) + 1 := by
    have : p * p ^ (e - 1) ≤ p ^ (e - 1) * p ^ (e - 1) := Nat.mul_le_mul_right _ hpX
    omega
  have hXb : 13225 * p ^ (e - 1) ≤ 1658624 * b ^ 2 := by nlinarith
  have h3b : 3 ^ b ≤ 2 ^ a * t ^ b :=
    calc 3 ^ b ≤ t ^ b := Nat.pow_le_pow_left ht3 b
      _ ≤ 2 ^ a * t ^ b := Nat.le_mul_of_pos_left _ (by positivity)
  have hb19 : b ≤ 19 := by
    by_contra hc
    push Not at hc
    have hg := growA b (by omega)
    have h1 : 13225 ^ 2 * 3 ^ b ≤ 13225 ^ 2 * (p ^ (e - 1) * p ^ (e - 1) + 1) :=
      Nat.mul_le_mul_left _ (h3b.trans hN)
    have h2 := Nat.mul_le_mul hXb hXb
    nlinarith
  have ha64 : a ≤ 64 := by nlinarith
  have ht194 : t ≤ 194 := by nlinarith
  have hXm : p ^ (e - 1) ≤ 1408 * a * b * t / 115 :=
    (Nat.le_div_iff_mul_le (by norm_num)).mpr (by linarith)
  have hNm : 2 ^ a * t ^ b ≤ 1408 * a * b * t / 115 * (1408 * a * b * t / 115) + 1 := by
    have := Nat.mul_le_mul hXm hXm; omega
  have hchk := chkA_ok
  unfold chkA at hchk
  rw [List.all_eq_true] at hchk
  have H1 := hchk a (List.mem_range.mpr (by omega))
  rw [List.all_eq_true] at H1
  have H2 := H1 b (List.mem_range.mpr (by omega))
  rw [List.all_eq_true] at H2
  have H3 := H2 t (List.mem_range.mpr (by omega))
  dsimp only at H3
  rw [if_pos ⟨ha, hb, ht3, hF2a, hF2b⟩, if_pos hNm, Bool.and_eq_true] at H3
  rcases heq with h | h
  · exact okA_sound _ _ _ _ _ p e H3.1 (by omega) he hp3 hXm
  · exact okA_sound _ _ _ _ _ p e H3.2 (by omega) he hp3 hXm

/-- **Case B1** (`p = 2`, `e₁ = e₂ = 1`). -/
theorem caseB1 (e r1 r2 : ℕ) (h1 : 3 ≤ r1) (h2 : 3 ≤ r2) (h12 : r1 ≠ r2) (he : 2 ≤ e)
    (heq : 2 ^ e + 1 = r1 * r2 ∨ r1 * r2 + 1 = 2 ^ e)
    (hF : 115 * (e * 2 ^ (e - 1)) ≤ 704 * r1 * r2) :
    tupOK (2, e, r1, 1, r2, 1) = true := by
  have hpe : 2 ^ e = 2 * 2 ^ (e - 1) := by rw [← pow_succ']; congr 1; omega
  have he12 : e ≤ 12 := by
    by_contra hc
    push Not at hc
    have h4096 : 4096 ≤ 2 ^ (e - 1) :=
      calc 4096 = 2 ^ 12 := by norm_num
        _ ≤ 2 ^ (e - 1) := Nat.pow_le_pow_right (by norm_num) (by omega)
    have hN : r1 * r2 ≤ 2 * 2 ^ (e - 1) + 1 := by omega
    nlinarith
  have hchk := chkB1_ok
  unfold chkB1 at hchk
  rw [List.all_eq_true] at hchk
  have H1 := hchk e (List.mem_range.mpr (by omega))
  rw [List.all_eq_true] at H1
  have hr2 : r1 * r2 / r1 = r2 := Nat.mul_div_cancel_left r2 (by omega)
  have hlt : r1 < r1 * r2 := by nlinarith
  rcases heq with h | h
  · have H2 := H1 1 (List.mem_range.mpr (by omega))
    dsimp only at H2
    rw [if_neg (by omega), show 2 ^ e + 1 = r1 * r2 by omega, List.all_eq_true] at H2
    have H3 := H2 r1 (List.mem_range.mpr hlt)
    rw [hr2, if_pos ⟨he, h1, Nat.mul_mod_right _ _, h12⟩] at H3
    exact H3
  · have H2 := H1 0 (List.mem_range.mpr (by omega))
    dsimp only at H2
    rw [if_pos rfl, show 2 ^ e - 1 = r1 * r2 by omega, List.all_eq_true] at H2
    have H3 := H2 r1 (List.mem_range.mpr hlt)
    rw [hr2, if_pos ⟨he, h1, Nat.mul_mod_right _ _, h12⟩] at H3
    exact H3

lemma okB2_sound (r1 e1 r2 e2 M e : ℕ) (h : okB2 r1 e1 r2 e2 M = true) (hM : 2 ^ e = M) :
    tupOK (2, e, r1, e1, r2, e2) = true ∧ tupOK (2, e, r2, e2, r1, e1) = true := by
  unfold okB2 at h
  have hl : Nat.log2 M = e := by rw [← hM, Nat.log2_two_pow]
  rw [hl, if_pos hM, Bool.and_eq_true] at h
  exact h

/-- **Case B2** (`p = 2`, `e₁ ≥ 2`). -/
theorem caseB2 (e r1 e1 r2 e2 : ℕ) (h1 : 3 ≤ r1) (h2 : 3 ≤ r2) (he : 2 ≤ e) (he1 : 2 ≤ e1)
    (he2 : 1 ≤ e2)
    (heq : 2 ^ e + 1 = r1 ^ e1 * r2 ^ e2 ∨ r1 ^ e1 * r2 ^ e2 + 1 = 2 ^ e)
    (hF1 : 115 * 2 ^ (e - 1) ≤ 704 * e1 * e2 * r1 * r2) (hF2 : 115 * e1 * r2 ≤ 589 * e2 * r1) :
    tupOK (2, e, r1, e1, r2, e2) = true ∧ tupOK (2, e, r2, e2, r1, e1) = true := by
  obtain ⟨u, rfl⟩ : ∃ u, e1 = u + 1 := ⟨e1 - 1, by omega⟩
  obtain ⟨v, rfl⟩ : ∃ v, e2 = v + 1 := ⟨e2 - 1, by omega⟩
  have hpe : 2 ^ e = 2 * 2 ^ (e - 1) := by rw [← pow_succ']; congr 1; omega
  have hNK : r1 ^ (u + 1) * r2 ^ (v + 1) = r1 ^ u * r2 ^ v * (r1 * r2) := by ring
  have hKp : 1 ≤ r1 ^ u * r2 ^ v := Nat.one_le_iff_ne_zero.mpr (by positivity)
  -- `115 K ≤ 1408 e₁e₂ + 115`
  have hK : 115 * (r1 ^ u * r2 ^ v) ≤ 1408 * (u + 1) * (v + 1) + 115 := by
    have hN : 115 * (r1 ^ u * r2 ^ v * (r1 * r2)) ≤ 1408 * (u + 1) * (v + 1) * r1 * r2 + 115 := by
      rw [← hNK]; rcases heq with h | h <;> linarith
    by_contra hc
    push Not at hc
    have h9 : 9 ≤ r1 * r2 := by nlinarith
    nlinarith
  have hu3 : 3 ^ u ≤ r1 ^ u := Nat.pow_le_pow_left (by omega) u
  have hv3 : 3 ^ v ≤ r2 ^ v := Nat.pow_le_pow_left (by omega) v
  have h3uv : 3 ^ (u + v) ≤ r1 ^ u * r2 ^ v := by rw [pow_add]; exact Nat.mul_le_mul hu3 hv3
  have huv : u + v ≤ 6 := by
    by_contra hc
    push Not at hc
    have hg := growB (u + v) (by omega)
    have : (u + 1) * (v + 1) ≤ (u + v + 1) ^ 2 := by nlinarith
    nlinarith
  have hr1K : r1 ≤ r1 ^ u * r2 ^ v := by
    calc r1 = r1 ^ 1 * 1 := by ring
      _ ≤ r1 ^ u * r2 ^ v :=
        Nat.mul_le_mul (Nat.pow_le_pow_right (by omega) (by omega)) (Nat.one_le_pow _ _ (by omega))
  have hr1 : r1 < 602 := by
    have : (u + 1) * (v + 1) ≤ 49 := by nlinarith
    nlinarith
  have hr1u : 115 * r1 ^ (u + 1 - 1) ≤ 1408 * (u + 1) * (v + 1) + 115 := by
    simp only [Nat.add_sub_cancel]
    have : r1 ^ u ≤ r1 ^ u * r2 ^ v := Nat.le_mul_of_pos_right _ (by positivity)
    omega
  have hchk := chkB2_ok
  unfold chkB2 at hchk
  rw [List.all_eq_true] at hchk
  have H1 := hchk (u + 1) (List.mem_range.mpr (by omega))
  rw [List.all_eq_true] at H1
  have H2 := H1 (v + 1) (List.mem_range.mpr (by omega))
  rw [List.all_eq_true] at H2
  have H3 := H2 r1 (List.mem_range.mpr hr1)
  rw [if_pos ⟨by omega, by omega, h1, hr1u⟩, List.all_eq_true] at H3
  have hr2b : r2 < (if v + 1 = 1 then 589 * (v + 1) * r1 / (115 * (u + 1)) + 1
      else (1408 * (u + 1) * (v + 1) + 115) / 115 + 1) := by
    split_ifs with hv
    · have : r2 ≤ 589 * (v + 1) * r1 / (115 * (u + 1)) :=
        (Nat.le_div_iff_mul_le (by positivity)).mpr (by linarith)
      omega
    · have hr2K : r2 ≤ r1 ^ u * r2 ^ v := by
        calc r2 = 1 * r2 ^ 1 := by ring
          _ ≤ r1 ^ u * r2 ^ v :=
            Nat.mul_le_mul (Nat.one_le_pow _ _ (by omega)) (Nat.pow_le_pow_right (by omega) (by omega))
      have : r2 ≤ (1408 * (u + 1) * (v + 1) + 115) / 115 :=
        (Nat.le_div_iff_mul_le (by norm_num)).mpr (by linarith)
      omega
  have H4 := H3 r2 (List.mem_range.mpr hr2b)
  simp only [Nat.add_sub_cancel] at H4
  rw [if_pos ⟨h2, by linarith⟩, Bool.and_eq_true] at H4
  rcases heq with h | h
  · exact okB2_sound _ _ _ _ _ e H4.1 (by omega)
  · exact okB2_sound _ _ _ _ _ e H4.2 (by omega)

/-! ## Assembly -/

lemma comp_prime (n : ℕ) (hn : n.Prime) : comp n = false := by
  unfold comp
  rw [List.any_eq_false]
  intro d _ hd
  simp only [decide_eq_true_eq] at hd
  obtain ⟨h2, hlt, hmod⟩ := hd
  rcases hn.eq_one_or_self_of_dvd d (Nat.dvd_of_mod_eq_zero hmod) with h | h <;> omega

lemma mem_of_ok (p e r1 e1 r2 e2 : ℕ) (hp : p.Prime) (hr1 : r1.Prime) (hr2 : r2.Prime)
    (hns : strictN (e * p ^ (e - 1)) (e1 * r1 ^ (e1 - 1) * r2 ^ e2)
      (e2 * r1 ^ e1 * r2 ^ (e2 - 1)) = false)
    (h : tupOK (p, e, r1, e1, r2, e2) = true) : (p, e, r1, e1, r2, e2) ∈ F4List := by
  unfold tupOK at h
  dsimp only [strictT] at h
  simp only [hns, comp_prime p hp, comp_prime r1 hr1, comp_prime r2 hr2, Bool.false_or,
    Bool.or_false, decide_eq_true_eq] at h
  exact h

/-- **Proposition F4, reduction part (machine-checked).** -/
theorem f4Red : F4Red := by
  intro p e r1 e1 r2 e2 hp hr1 hr2 hpr1 hpr2 hr12 he he1 he2 heq hns
  have hns' : strictN (e * p ^ (e - 1)) (e1 * r1 ^ (e1 - 1) * r2 ^ e2)
      (e2 * r1 ^ e1 * r2 ^ (e2 - 1)) = false := by
    rw [strict_iff] at hns; simpa using hns
  obtain ⟨F1, F2a, F2b, F4⟩ :=
    red_core p e r1 e1 r2 e2 hp hr1 hr2 hpr1 hpr2 hr12 he he1 he2 hns'
  apply mem_of_ok p e r1 e1 r2 e2 hp hr1 hr2 hns'
  have hr1t := hr1.two_le
  have hr2t := hr2.two_le
  rcases hp.eq_two_or_odd' with rfl | hodd
  · -- `p = 2`
    have h1 : 3 ≤ r1 := by omega
    have h2 : 3 ≤ r2 := by omega
    by_cases hE1 : 2 ≤ e1
    · exact (caseB2 e r1 e1 r2 e2 h1 h2 he hE1 he2 heq F1 F2a).1
    · by_cases hE2 : 2 ≤ e2
      · refine (caseB2 e r2 e2 r1 e1 h2 h1 he hE2 he1 ?_ (by linarith) F2b).2
        rw [mul_comm (r2 ^ e2)]; exact heq
      · obtain rfl : e1 = 1 := by omega
        obtain rfl : e2 = 1 := by omega
        simp only [pow_one] at heq
        exact caseB1 e r1 r2 h1 h2 hr12 he heq (F4 rfl rfl)
  · -- `p` odd: one of `r₁, r₂` is `2`
    have hp2 : p ≠ 2 := by rintro rfl; norm_num at hodd
    have hpo : Odd (p ^ e) := hodd.pow
    have hev : Even (r1 ^ e1 * r2 ^ e2) := by
      rcases heq with h | h
      · rw [← h]; exact Nat.even_add_one.mpr (Nat.not_even_iff_odd.mpr hpo)
      · by_contra hc
        have : Even (p ^ e) := by
          rw [← h]; exact Nat.even_add_one.mpr hc
        exact (Nat.not_even_iff_odd.mpr hpo) this
    have h2 : 2 ∣ r1 ^ e1 * r2 ^ e2 := even_iff_two_dvd.mp hev
    rcases (Nat.Prime.dvd_mul Nat.prime_two).mp h2 with h | h
    · have := (Nat.prime_dvd_prime_iff_eq Nat.prime_two hr1).mp
        (Nat.Prime.dvd_of_dvd_pow Nat.prime_two h)
      subst this
      exact (caseA p e e1 r2 e2 hp hp2 hr2 (Ne.symm hr12) he he1 he2 heq (by linarith)
        (by linarith) (by linarith)).1
    · have := (Nat.prime_dvd_prime_iff_eq Nat.prime_two hr2).mp
        (Nat.Prime.dvd_of_dvd_pow Nat.prime_two h)
      subst this
      refine (caseA p e e2 r1 e1 hp hp2 hr1 hr12 he he2 he1 ?_ (by linarith)
        (by linarith) (by linarith)).2
      rw [mul_comm (2 ^ e2)]; exact heq

/-- `Fam1Hyp` and `Fam1HypS` hold unconditionally. -/
theorem fam1Hyp : R106.Top.Fam1Hyp := fam1Hyp_of_red f4Red
theorem fam1HypS : Fam1HypS := fam1HypS_of_red f4Red

/-! ## The c₃ theorems with the family-1 hypothesis discharged -/

section c3
open R106.GeomThree R106.TheoremSFull R106.Bridge R106.ClosedF2 R106.Top

/-- **Theorem C3 (c₃ = 819/704), conditional only on the class-(b) case-(ii) inequality.** -/
theorem c3_eq_classB (H2 : ClassBIneqII) :
    (∀ (a b c : ℕ), 0 < a → 0 < b → a + b = c → Nat.Coprime a b →
      (a * b * c).primeFactors.card = 3 → ∀ (P : Fin 3 → ℕ), Function.Injective P →
      (∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) →
      SharpS (819 / 704) (linP a b c P) (wP a b P)) ∧
    (∀ c0 : ℝ, c0 < 819 / 704 → ∃ (a b c : ℕ) (P : Fin 3 → ℕ),
      0 < a ∧ 0 < b ∧ a + b = c ∧ Nat.Coprime a b ∧ (a * b * c).primeFactors.card = 3 ∧
      Function.Injective P ∧ (∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) ∧
      ¬ SharpS c0 (linP a b c P) (wP a b P)) :=
  c3_eq_ineq_ii fam1Hyp H2

/-- **Uniqueness of the extremizer, conditional only on the strict class-(b) case-(ii)
inequality.** -/
theorem c3_unique_classB (H2 : ClassBIneqIIS) (a b c : ℕ) (ha : 0 < a) (hb : 0 < b)
    (hsum : a + b = c) (hcop : Nat.Coprime a b) (h3 : (a * b * c).primeFactors.card = 3)
    (hex : ¬ (a = 1 ∧ b = 2047)) (hex' : ¬ (a = 2047 ∧ b = 1))
    (P : Fin 3 → ℕ) (hPinj : Function.Injective P)
    (hPrange : ∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) :
    StrictS (819 / 704) (linP a b c P) (wP a b P) :=
  c3_unique_ineq fam1HypS H2 a b c ha hb hsum hcop h3 hex hex' P hPinj hPrange

/-- The strict class-(b) inequality implies the non-strict one. -/
theorem classBIneqII_of_IIS (H : ClassBIneqIIS) : ClassBIneqII :=
  fun p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum hnot hii =>
    (H p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum hnot hii).le

/-- **c₃ = 819/704 and the unique extremizer, from the single remaining obligation
`ClassBIneqIIS`.** -/
theorem c3_full_classBS (H : ClassBIneqIIS) :
    ((∀ (a b c : ℕ), 0 < a → 0 < b → a + b = c → Nat.Coprime a b →
      (a * b * c).primeFactors.card = 3 → ∀ (P : Fin 3 → ℕ), Function.Injective P →
      (∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) →
      SharpS (819 / 704) (linP a b c P) (wP a b P)) ∧
    (∀ c0 : ℝ, c0 < 819 / 704 → ∃ (a b c : ℕ) (P : Fin 3 → ℕ),
      0 < a ∧ 0 < b ∧ a + b = c ∧ Nat.Coprime a b ∧ (a * b * c).primeFactors.card = 3 ∧
      Function.Injective P ∧ (∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) ∧
      ¬ SharpS c0 (linP a b c P) (wP a b P))) ∧
    (∀ (a b c : ℕ), 0 < a → 0 < b → a + b = c → Nat.Coprime a b →
      (a * b * c).primeFactors.card = 3 → ¬ (a = 1 ∧ b = 2047) → ¬ (a = 2047 ∧ b = 1) →
      ∀ (P : Fin 3 → ℕ), Function.Injective P →
      (∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) →
      StrictS (819 / 704) (linP a b c P) (wP a b P)) :=
  ⟨c3_eq_classB (classBIneqII_of_IIS H),
    fun a b c ha hb hsum hcop h3 hex hex' P hPinj hPrange =>
      c3_unique_classB H a b c ha hb hsum hcop h3 hex hex' P hPinj hPrange⟩

end c3

end R106.Fam1Red
