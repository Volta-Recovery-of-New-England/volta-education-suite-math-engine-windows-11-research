import R106.F5B1A

/-!
# F5 case B3a (follow-up, 2026-12-02)

`k, e, f ≥ 2`, `e ≠ f`, `Q/f ≤ P/e` and `kQ ≤ 2f`, so `R_Q = Q/f` is the smallest `R`.

* (N1) and `R_med ≤ R_2 = 2/k` give `115·k·R_max ≤ 1178`; every `R` is at most `R_max`.
* (N2−) at each member `y`, with `K ≤ Kb` and `S − R_y ≤ 2·R_max`, gives
  `115³·k²·A_y ≤ 704·1178²·Kb(k,e,f)`.
* With `Kb ≤ k²e³f³` and `P, Q ≥ 3` this gives `e, f ≤ 20`, then `k ≤ 31`.
* The kernel box loops over `(k, e, f, Q)` (with `kQ ≤ 2f`), and finds `P` from the relation
  `P^e ∈ {Q^f − 2^k, 2^k + Q^f, 2^k − Q^f}` with `rootOk`.
-/

namespace R106.F5B3a
open R106.ClosedF2 R106.Unique R106.F5Glue R106.F5Sym R106.F5Base R106.F5Top R106.F5Split
open R106.F5Kit R106.Fam1Chk

/-- One cell `(k, e, Q, f)`: each candidate `P` given by the relation fails `Nec`. -/
def cell (k e Q f : ℕ) : Bool :=
  [Q ^ f - 2 ^ k, 2 ^ k + Q ^ f, 2 ^ k - Q ^ f].all fun M =>
    rootOk M e fun P =>
      !(decide (3 ≤ P ∧ 115 * k * P ≤ 1178 * e ∧ Q * e ≤ P * f)) || !(necB k P e Q f)

/-- One exponent triple. -/
def tripOk (k e f : ℕ) : Bool :=
  !(decide (2 ≤ k ∧ 2 ≤ e ∧ 2 ≤ f ∧
      1520875 * k ^ 2 * (k * 2 ^ (k - 1)) ≤ 976929536 * Kb k e f ∧
      1520875 * k ^ 2 * (e * 3 ^ (e - 1)) ≤ 976929536 * Kb k e f ∧
      1520875 * k ^ 2 * (f * 3 ^ (f - 1)) ≤ 976929536 * Kb k e f)) ||
  (List.range 21).all fun Q =>
    !(decide (3 ≤ Q ∧ k * Q ≤ 2 * f ∧
      1520875 * k ^ 2 * (f * Q ^ (f - 1)) ≤ 976929536 * Kb k e f)) || cell k e Q f

def box : Bool :=
  (List.range 32).all fun k => (List.range 21).all fun e => (List.range 21).all fun f =>
    tripOk k e f

set_option maxRecDepth 100000 in
theorem box_ok : box = true := by decide +kernel

/-! ## Analytic bound -/

lemma key (A K Kb M Sm k : ℝ) (hK0 : 0 ≤ K) (hK : K ≤ Kb) (hM : 0 ≤ M) (hS0 : 0 ≤ Sm)
    (hS : Sm ≤ 2 * M) (hkM0 : 0 ≤ 115 * k * M) (hkM : 115 * k * M ≤ 1178)
    (h : 115 * A ≤ 352 * K * M * Sm) : 1520875 * k ^ 2 * A ≤ 976929536 * Kb := by
  have hKb0 : 0 ≤ Kb := hK0.trans hK
  have h1 : K * M * Sm ≤ Kb * M * (2 * M) :=
    mul_le_mul (mul_le_mul_of_nonneg_right hK hM) hS hS0 (by positivity)
  have h2 : (115 * k * M) ^ 2 ≤ 1178 ^ 2 := pow_le_pow_left₀ hkM0 hkM 2
  calc 1520875 * k ^ 2 * A = (115 * k) ^ 2 * (115 * A) := by ring
    _ ≤ (115 * k) ^ 2 * (352 * K * M * Sm) := mul_le_mul_of_nonneg_left h (by positivity)
    _ = 352 * (115 * k) ^ 2 * (K * M * Sm) := by ring
    _ ≤ 352 * (115 * k) ^ 2 * (Kb * M * (2 * M)) := mul_le_mul_of_nonneg_left h1 (by positivity)
    _ = 704 * Kb * (115 * k * M) ^ 2 := by ring
    _ ≤ 704 * Kb * 1178 ^ 2 := mul_le_mul_of_nonneg_left h2 (by positivity)
    _ = 976929536 * Kb := by ring

/-! ## Growth -/

lemma five_succ_le {m : ℕ} (hm : 21 ≤ m) : (m + 1) ^ 5 ≤ 3 * m ^ 5 := by
  have h1 : (21 * (m + 1)) ^ 5 ≤ (22 * m) ^ 5 := Nat.pow_le_pow_left (by omega) 5
  rw [mul_pow, mul_pow] at h1
  norm_num at h1
  omega

lemma growth : ∀ n, 976929536 * (n + 21) ^ 5 < 1520875 * 3 ^ (n + 20) := by
  intro n
  induction n with
  | zero => norm_num
  | succ n ih =>
    have hm := five_succ_le (m := n + 21) (by omega)
    rw [show n + 1 + 21 = (n + 21) + 1 by ring, show n + 1 + 20 = (n + 20) + 1 by ring]
    calc 976929536 * (n + 21 + 1) ^ 5 ≤ 976929536 * (3 * (n + 21) ^ 5) :=
          Nat.mul_le_mul_left _ hm
      _ = 3 * (976929536 * (n + 21) ^ 5) := by ring
      _ < 3 * (1520875 * 3 ^ (n + 20)) := by omega
      _ = 1520875 * 3 ^ (n + 20 + 1) := by ring

/-- `D·3^(x−1) ≤ C·x^5` forces `x ≤ 20`. -/
lemma le20 {x : ℕ} (h : 1520875 * 3 ^ (x - 1) ≤ 976929536 * x ^ 5) : x ≤ 20 := by
  by_contra hc
  push Not at hc
  have := growth (x - 21)
  rw [show x - 21 + 21 = x by omega, show x - 21 + 20 = x - 1 by omega] at this
  omega

lemma Kb_le (k e f : ℕ) (hk : 2 ≤ k) (he : 2 ≤ e) (hf : 2 ≤ f) :
    Kb k e f ≤ k ^ 2 * e ^ 3 * f ^ 3 := by
  unfold Kb Gb
  split_ifs with hc
  · omega
  have hl1 : Nat.lcm k e ≤ k * e := Nat.div_le_self _ _
  have hl2 : Nat.lcm (Nat.lcm k e) f ≤ Nat.lcm k e * f := Nat.div_le_self _ _
  have hl : Nat.lcm (Nat.lcm k e) f ≤ k * e * f := hl2.trans (Nat.mul_le_mul_right f hl1)
  have hg : Nat.gcd (Nat.gcd (k * e) (k * f)) (e * f) ≤ e * f :=
    Nat.le_of_dvd (Nat.mul_pos (by omega) (by omega)) (Nat.gcd_dvd_right _ _)
  calc Nat.lcm (Nat.lcm k e) f ^ 2 * Nat.gcd (Nat.gcd (k * e) (k * f)) (e * f)
      ≤ (k * e * f) ^ 2 * (e * f) := Nat.mul_le_mul (Nat.pow_le_pow_left hl 2) hg
    _ = k ^ 2 * e ^ 3 * f ^ 3 := by ring

/-! ## The case -/

theorem b3a : B3a := by
  intro k P e Q f h hk he hf _hef hl hkQ hN
  obtain ⟨RF, -, hKb⟩ := cforms h hN
  have hP3 := h.P3
  have hQ3 := h.Q3
  have hkR : (2 : ℝ) ≤ k := by exact_mod_cast hk
  have heR : (2 : ℝ) ≤ e := by exact_mod_cast he
  have hfR : (2 : ℝ) ≤ f := by exact_mod_cast hf
  have r2 : Rr 2 k = 2 / k := by unfold Rr; push_cast; rfl
  have rP0 : 0 ≤ Rr P e := by unfold Rr; positivity
  have rQ0 : 0 ≤ Rr Q f := by unfold Rr; positivity
  have r20 : 0 < Rr 2 k := by rw [r2]; positivity
  have hQ2 : Rr Q f ≤ Rr 2 k := by
    rw [r2]; unfold Rr
    rw [div_le_div_iff₀ (by linarith) (by linarith)]
    have : ((Q * k : ℕ) : ℝ) ≤ ((2 * f : ℕ) : ℝ) := by exact_mod_cast (by linarith [hkQ] : Q * k ≤ 2 * f)
    push_cast at this; linarith
  have hmed : Rmed 2 P Q k e f ≤ 2 / k := by
    rw [← r2]; unfold Rmed med3
    exact max_le (min_le_left _ _) ((min_le_right _ _).trans hQ2)
  set M := Rmax 2 P Q k e f with hMdef
  have m2 : Rr 2 k ≤ M := le_max_left _ _
  have mP : Rr P e ≤ M := (le_max_left _ _).trans (le_max_right _ _)
  have mQ : Rr Q f ≤ M := (le_max_right _ _).trans (le_max_right _ _)
  have hM0 : 0 ≤ M := r20.le.trans m2
  have n1 := RF.n1
  have hkM : 115 * (k : ℝ) * M ≤ 1178 := by
    have hk0 : (0 : ℝ) < k := by linarith
    have : (k : ℝ) * (589 * (2 / k)) = 1178 := by field_simp; ring
    nlinarith
  have hkM0 : 0 ≤ 115 * (k : ℝ) * M := by positivity
  have hK0 : (0 : ℝ) ≤ (Kc 2 P Q k e f : ℝ) := by positivity
  have hKR : (Kc 2 P Q k e f : ℝ) ≤ (Kb k e f : ℝ) := by exact_mod_cast hKb
  -- (N2−) at the three members
  have g2R := key _ _ _ _ _ _ hK0 hKR hM0 (by linarith) (by linarith) hkM0 hkM RF.np
  have gPR := key _ _ _ _ _ _ hK0 hKR hM0 (by linarith) (by linarith) hkM0 hkM RF.nq
  have gQR := key _ _ _ _ _ _ hK0 hKR hM0 (by linarith) (by linarith) hkM0 hkM RF.ns
  have g2 : 1520875 * k ^ 2 * Am 2 k ≤ 976929536 * Kb k e f := by exact_mod_cast g2R
  have gP : 1520875 * k ^ 2 * Am P e ≤ 976929536 * Kb k e f := by exact_mod_cast gPR
  have gQ : 1520875 * k ^ 2 * Am Q f ≤ 976929536 * Kb k e f := by exact_mod_cast gQR
  unfold Am at g2 gP gQ
  -- `P` bound from `R_P ≤ R_max`
  have hPb : 115 * k * P ≤ 1178 * e := by
    have he0 : (0 : ℝ) < e := by linarith
    have : (115 * k * P : ℝ) ≤ 1178 * e := by
      have e1 : (115 * k * P : ℝ) = (115 * k * Rr P e) * e := by unfold Rr; field_simp
      rw [e1]
      have : 115 * (k : ℝ) * Rr P e ≤ 115 * k * M :=
        mul_le_mul_of_nonneg_left mP (by positivity)
      nlinarith
    exact_mod_cast this
  -- exponent bounds
  have gP3 : 1520875 * k ^ 2 * (e * 3 ^ (e - 1)) ≤ 976929536 * Kb k e f :=
    le_trans (Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hP3 _))) gP
  have gQ3 : 1520875 * k ^ 2 * (f * 3 ^ (f - 1)) ≤ 976929536 * Kb k e f :=
    le_trans (Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hQ3 _))) gQ
  have hKb3 := Kb_le k e f hk he hf
  have hC : 976929536 * Kb k e f ≤ 976929536 * (k ^ 2 * e ^ 3 * f ^ 3) :=
    Nat.mul_le_mul_left _ hKb3
  have hk2 : 0 < k ^ 2 := by positivity
  have eP : 1520875 * 3 ^ (e - 1) ≤ 976929536 * (e ^ 2 * f ^ 3) := by
    have : (k ^ 2 * e) * (1520875 * 3 ^ (e - 1)) ≤ (k ^ 2 * e) * (976929536 * (e ^ 2 * f ^ 3)) := by
      calc (k ^ 2 * e) * (1520875 * 3 ^ (e - 1)) = 1520875 * k ^ 2 * (e * 3 ^ (e - 1)) := by ring
        _ ≤ 976929536 * (k ^ 2 * e ^ 3 * f ^ 3) := gP3.trans hC
        _ = (k ^ 2 * e) * (976929536 * (e ^ 2 * f ^ 3)) := by ring
    exact Nat.le_of_mul_le_mul_left this (Nat.mul_pos hk2 (by omega))
  have fQ : 1520875 * 3 ^ (f - 1) ≤ 976929536 * (e ^ 3 * f ^ 2) := by
    have : (k ^ 2 * f) * (1520875 * 3 ^ (f - 1)) ≤ (k ^ 2 * f) * (976929536 * (e ^ 3 * f ^ 2)) := by
      calc (k ^ 2 * f) * (1520875 * 3 ^ (f - 1)) = 1520875 * k ^ 2 * (f * 3 ^ (f - 1)) := by ring
        _ ≤ 976929536 * (k ^ 2 * e ^ 3 * f ^ 3) := gQ3.trans hC
        _ = (k ^ 2 * f) * (976929536 * (e ^ 3 * f ^ 2)) := by ring
    exact Nat.le_of_mul_le_mul_left this (Nat.mul_pos hk2 (by omega))
  have hef20 : e ≤ 20 ∧ f ≤ 20 := by
    rcases le_total f e with hfe | hfe
    · have : e ^ 2 * f ^ 3 ≤ e ^ 5 := by
        calc e ^ 2 * f ^ 3 ≤ e ^ 2 * e ^ 3 := Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hfe 3)
          _ = e ^ 5 := by ring
      have := le20 (eP.trans (Nat.mul_le_mul_left _ this))
      omega
    · have : e ^ 3 * f ^ 2 ≤ f ^ 5 := by
        calc e ^ 3 * f ^ 2 ≤ f ^ 3 * f ^ 2 := Nat.mul_le_mul_right _ (Nat.pow_le_pow_left hfe 3)
          _ = f ^ 5 := by ring
      have := le20 (fQ.trans (Nat.mul_le_mul_left _ this))
      omega
  obtain ⟨he20, hf20⟩ := hef20
  have hk31 : k ≤ 31 := by
    have h6 : e ^ 3 * f ^ 3 ≤ 20 ^ 3 * 20 ^ 3 :=
      Nat.mul_le_mul (Nat.pow_le_pow_left he20 3) (Nat.pow_le_pow_left hf20 3)
    have : k ^ 2 * (1520875 * (k * 2 ^ (k - 1))) ≤ k ^ 2 * (976929536 * (20 ^ 3 * 20 ^ 3)) := by
      calc k ^ 2 * (1520875 * (k * 2 ^ (k - 1))) = 1520875 * k ^ 2 * (k * 2 ^ (k - 1)) := by ring
        _ ≤ 976929536 * (k ^ 2 * e ^ 3 * f ^ 3) := g2.trans hC
        _ = k ^ 2 * (976929536 * (e ^ 3 * f ^ 3)) := by ring
        _ ≤ k ^ 2 * (976929536 * (20 ^ 3 * 20 ^ 3)) :=
          Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ h6)
    have h' := Nat.le_of_mul_le_mul_left this hk2
    by_contra hc
    push Not at hc
    have : 32 * 2 ^ 31 ≤ k * 2 ^ (k - 1) :=
      Nat.mul_le_mul (by omega) (Nat.pow_le_pow_right (by norm_num) (by omega))
    omega
  have hQf : Q ≤ 20 := by
    have : k * Q ≤ 2 * f := hkQ
    have : 2 * Q ≤ k * Q := Nat.mul_le_mul_right Q hk
    omega
  -- kernel box
  have hb := box_ok
  unfold box at hb
  simp only [List.all_eq_true, List.mem_range] at hb
  have hc := hb k (by omega) e (by omega) f (by omega)
  unfold tripOk at hc
  rw [decide_eq_true ⟨hk, he, hf, g2, gP3, gQ3⟩] at hc
  simp only [Bool.not_true, Bool.false_or, List.all_eq_true, List.mem_range] at hc
  have hc2 := hc Q (by omega)
  rw [decide_eq_true ⟨hQ3, hkQ, gQ⟩] at hc2
  simp only [Bool.not_true, Bool.false_or] at hc2
  unfold cell at hc2
  simp only [List.all_cons, List.all_nil, Bool.and_true, Bool.and_eq_true] at hc2
  obtain ⟨c1, c2, c3⟩ := hc2
  have he0 : 0 < e := by omega
  have key2 : ∀ Mv, rootOk Mv e (fun P =>
      !(decide (3 ≤ P ∧ 115 * k * P ≤ 1178 * e ∧ Q * e ≤ P * f)) || !(necB k P e Q f)) = true →
      P ^ e = Mv → ¬ Nec 2 P Q k e f := by
    intro Mv hr hpe
    have := R106.Fam1Red.rootOk_sound Mv e _ hr P hpe he0
    rw [decide_eq_true ⟨hP3, hPb, hl⟩] at this
    simp only [Bool.not_true, Bool.false_or, Bool.not_eq_true'] at this
    exact necB_false this
  rcases h.rel with r | r | r
  · exact key2 _ c1 (by omega) hN
  · exact key2 _ c2 r.symm hN
  · exact key2 _ c3 (by omega) hN

end R106.F5B3a
