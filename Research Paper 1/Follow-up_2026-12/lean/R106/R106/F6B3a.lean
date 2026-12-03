import R106.F6Split
import R106.F5B3eq
import R106.F5B3a

/-!
# F6 cases B3eq and B3a at `14/13` (follow-up, 2026-12-02)

* B3eq (`e = f`, `k, e ≥ 2`): the number theory of `F5B3eq` (constant-free) leaves only
  `2^4 + 3^2 = 5^2` (both labellings); `badB` is false there (kernel check).
* B3a (`kQ ≤ 2f`, `e ≠ f`): `R_Q` is the smallest `R`, so (N1) gives `k·R_max ≤ 24`; (N2−) at
  each member gives `k²·A_y ≤ 7488·Kb(k,e,f)`. With `Kb ≤ k²e³f³` and `P, Q ≥ 3`:
  `3^(x−1) ≤ 7488·x^5` forces `e, f ≤ 23`, then `k·2^(k−1) ≤ 7488·23^6` forces `k ≤ 35`.
  The kernel box loops over `(k, e, f, Q)` and finds `P` from the relation with `rootOk`.
-/

namespace R106.F6B3a
open R106.ClosedF2 R106.Unique R106.F5Glue R106.F5Sym R106.F5Base R106.F5Top R106.F6Glue
open R106.F6Split R106.F5Kit R106.Fam1Chk

/-! ## B3eq -/

set_option maxRecDepth 100000 in
theorem box35 : badB 4 3 2 5 2 = false := by decide +kernel
set_option maxRecDepth 100000 in
theorem box53 : badB 4 5 2 3 2 = false := by decide +kernel

theorem b3eq : B3eq := by
  intro k P Q e h hk he hN
  have hP3 := h.P3
  have hQ3 := h.Q3
  have hPo := h.Podd
  have hQo := h.Qodd
  rcases h.rel with r | r | r
  · obtain ⟨rfl, rfl, rfl, rfl⟩ :=
      R106.F5B3eq.diff_case (k := k) h.hP h.hQ hPo hQo hP3 he (by omega)
    exact badB_false box35 hN
  · obtain ⟨rfl, rfl, rfl, rfl⟩ :=
      R106.F5B3eq.diff_case (k := k) h.hQ h.hP hQo hPo hQ3 he (by omega)
    exact badB_false box53 hN
  · exact R106.F5B3eq.sum_ne hPo hQo hP3 he hk r

/-! ## B3a: kernel box -/

/-- One cell `(k, e, Q, f)`: each candidate `P` given by the relation is not `Bad13`. -/
def cell (k e Q f : ℕ) : Bool :=
  [Q ^ f - 2 ^ k, 2 ^ k + Q ^ f, 2 ^ k - Q ^ f].all fun M =>
    rootOk M e fun P =>
      !(decide (3 ≤ P ∧ k * P ≤ 24 * e ∧ Q * e ≤ P * f)) || !(badB k P e Q f)

/-- One exponent triple. -/
def tripOk (k e f : ℕ) : Bool :=
  !(decide (2 ≤ k ∧ 2 ≤ e ∧ 2 ≤ f ∧
      k ^ 2 * (k * 2 ^ (k - 1)) ≤ 7488 * Kb k e f ∧
      k ^ 2 * (e * 3 ^ (e - 1)) ≤ 7488 * Kb k e f ∧
      k ^ 2 * (f * 3 ^ (f - 1)) ≤ 7488 * Kb k e f)) ||
  (List.range 24).all fun Q =>
    !(decide (3 ≤ Q ∧ k * Q ≤ 2 * f ∧
      k ^ 2 * (f * Q ^ (f - 1)) ≤ 7488 * Kb k e f)) || cell k e Q f

def box : Bool :=
  (List.range 36).all fun k => (List.range 24).all fun e => (List.range 24).all fun f =>
    tripOk k e f

set_option maxRecDepth 100000 in
theorem box_ok : box = true := by decide +kernel

/-! ## Analytic bound -/

lemma key (A K Kb M Sm k : ℝ) (hK0 : 0 ≤ K) (hK : K ≤ Kb) (hM : 0 ≤ M) (hS0 : 0 ≤ Sm)
    (hS : Sm ≤ 2 * M) (hkM0 : 0 ≤ k * M) (hkM : k * M ≤ 24)
    (h : 2 * A ≤ 13 * K * M * Sm) : k ^ 2 * A ≤ 7488 * Kb := by
  have hKb0 : 0 ≤ Kb := hK0.trans hK
  have h1 : K * M * Sm ≤ Kb * M * (2 * M) :=
    mul_le_mul (mul_le_mul_of_nonneg_right hK hM) hS hS0 (by positivity)
  have h2 : (k * M) ^ 2 ≤ 24 ^ 2 := pow_le_pow_left₀ hkM0 hkM 2
  have : 2 * (k ^ 2 * A) ≤ 2 * (7488 * Kb) := by
    calc 2 * (k ^ 2 * A) = k ^ 2 * (2 * A) := by ring
      _ ≤ k ^ 2 * (13 * K * M * Sm) := mul_le_mul_of_nonneg_left h (by positivity)
      _ = 13 * k ^ 2 * (K * M * Sm) := by ring
      _ ≤ 13 * k ^ 2 * (Kb * M * (2 * M)) := mul_le_mul_of_nonneg_left h1 (by positivity)
      _ = 26 * Kb * (k * M) ^ 2 := by ring
      _ ≤ 26 * Kb * 24 ^ 2 := mul_le_mul_of_nonneg_left h2 (by positivity)
      _ = 2 * (7488 * Kb) := by ring
  linarith

/-! ## Growth -/

lemma growth : ∀ n, 7488 * (n + 24) ^ 5 < 3 ^ (n + 23) := by
  intro n
  induction n with
  | zero => norm_num
  | succ n ih =>
    have hm := R106.F5B3a.five_succ_le (m := n + 24) (by omega)
    rw [show n + 1 + 24 = (n + 24) + 1 by ring, show n + 1 + 23 = (n + 23) + 1 by ring]
    calc 7488 * (n + 24 + 1) ^ 5 ≤ 7488 * (3 * (n + 24) ^ 5) := Nat.mul_le_mul_left _ hm
      _ = 3 * (7488 * (n + 24) ^ 5) := by ring
      _ < 3 * 3 ^ (n + 23) := by omega
      _ = 3 ^ (n + 23 + 1) := by ring

/-- `3^(x−1) ≤ 7488·x^5` forces `x ≤ 23`. -/
lemma le23 {x : ℕ} (h : 3 ^ (x - 1) ≤ 7488 * x ^ 5) : x ≤ 23 := by
  by_contra hc
  push Not at hc
  have := growth (x - 24)
  rw [show x - 24 + 24 = x by omega, show x - 24 + 23 = x - 1 by omega] at this
  omega

/-! ## The case -/

theorem b3a : B3a := by
  intro k P e Q f h hk he hf _hef hl hkQ hN
  obtain ⟨RF, -, hKb⟩ := cforms13 h hN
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
    have : ((Q * k : ℕ) : ℝ) ≤ ((2 * f : ℕ) : ℝ) := by
      exact_mod_cast (by linarith [hkQ] : Q * k ≤ 2 * f)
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
  have hkM : (k : ℝ) * M ≤ 24 := by
    have hk0 : (0 : ℝ) < k := by linarith
    have : (k : ℝ) * (12 * (2 / k)) = 24 := by field_simp; ring
    nlinarith
  have hkM0 : 0 ≤ (k : ℝ) * M := by positivity
  have hK0 : (0 : ℝ) ≤ (Kc 2 P Q k e f : ℝ) := by positivity
  have hKR : (Kc 2 P Q k e f : ℝ) ≤ (Kb k e f : ℝ) := by exact_mod_cast hKb
  -- (N2−) at the three members
  have g2R := key _ _ _ _ _ _ hK0 hKR hM0 (by linarith) (by linarith) hkM0 hkM RF.np
  have gPR := key _ _ _ _ _ _ hK0 hKR hM0 (by linarith) (by linarith) hkM0 hkM RF.nq
  have gQR := key _ _ _ _ _ _ hK0 hKR hM0 (by linarith) (by linarith) hkM0 hkM RF.ns
  have g2 : k ^ 2 * Am 2 k ≤ 7488 * Kb k e f := by exact_mod_cast g2R
  have gP : k ^ 2 * Am P e ≤ 7488 * Kb k e f := by exact_mod_cast gPR
  have gQ : k ^ 2 * Am Q f ≤ 7488 * Kb k e f := by exact_mod_cast gQR
  unfold Am at g2 gP gQ
  -- `P` bound from `R_P ≤ R_max`
  have hPb : k * P ≤ 24 * e := by
    have he0 : (0 : ℝ) < e := by linarith
    have : (k * P : ℝ) ≤ 24 * e := by
      have e1 : (k * P : ℝ) = (k * Rr P e) * e := by unfold Rr; field_simp
      rw [e1]
      have : (k : ℝ) * Rr P e ≤ k * M := mul_le_mul_of_nonneg_left mP (by positivity)
      nlinarith
    exact_mod_cast this
  -- exponent bounds
  have gP3 : k ^ 2 * (e * 3 ^ (e - 1)) ≤ 7488 * Kb k e f :=
    le_trans (Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hP3 _))) gP
  have gQ3 : k ^ 2 * (f * 3 ^ (f - 1)) ≤ 7488 * Kb k e f :=
    le_trans (Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hQ3 _))) gQ
  have hKb3 := R106.F5B3a.Kb_le k e f hk he hf
  have hC : 7488 * Kb k e f ≤ 7488 * (k ^ 2 * e ^ 3 * f ^ 3) := Nat.mul_le_mul_left _ hKb3
  have hk2 : 0 < k ^ 2 := by positivity
  have eP : 3 ^ (e - 1) ≤ 7488 * (e ^ 2 * f ^ 3) := by
    have : (k ^ 2 * e) * 3 ^ (e - 1) ≤ (k ^ 2 * e) * (7488 * (e ^ 2 * f ^ 3)) := by
      calc (k ^ 2 * e) * 3 ^ (e - 1) = k ^ 2 * (e * 3 ^ (e - 1)) := by ring
        _ ≤ 7488 * (k ^ 2 * e ^ 3 * f ^ 3) := gP3.trans hC
        _ = (k ^ 2 * e) * (7488 * (e ^ 2 * f ^ 3)) := by ring
    exact Nat.le_of_mul_le_mul_left this (Nat.mul_pos hk2 (by omega))
  have fQ : 3 ^ (f - 1) ≤ 7488 * (e ^ 3 * f ^ 2) := by
    have : (k ^ 2 * f) * 3 ^ (f - 1) ≤ (k ^ 2 * f) * (7488 * (e ^ 3 * f ^ 2)) := by
      calc (k ^ 2 * f) * 3 ^ (f - 1) = k ^ 2 * (f * 3 ^ (f - 1)) := by ring
        _ ≤ 7488 * (k ^ 2 * e ^ 3 * f ^ 3) := gQ3.trans hC
        _ = (k ^ 2 * f) * (7488 * (e ^ 3 * f ^ 2)) := by ring
    exact Nat.le_of_mul_le_mul_left this (Nat.mul_pos hk2 (by omega))
  have hef23 : e ≤ 23 ∧ f ≤ 23 := by
    rcases le_total f e with hfe | hfe
    · have : e ^ 2 * f ^ 3 ≤ e ^ 5 := by
        calc e ^ 2 * f ^ 3 ≤ e ^ 2 * e ^ 3 := Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hfe 3)
          _ = e ^ 5 := by ring
      have := le23 (eP.trans (Nat.mul_le_mul_left _ this))
      omega
    · have : e ^ 3 * f ^ 2 ≤ f ^ 5 := by
        calc e ^ 3 * f ^ 2 ≤ f ^ 3 * f ^ 2 := Nat.mul_le_mul_right _ (Nat.pow_le_pow_left hfe 3)
          _ = f ^ 5 := by ring
      have := le23 (fQ.trans (Nat.mul_le_mul_left _ this))
      omega
  obtain ⟨he23, hf23⟩ := hef23
  have hk35 : k ≤ 35 := by
    have h6 : e ^ 3 * f ^ 3 ≤ 23 ^ 3 * 23 ^ 3 :=
      Nat.mul_le_mul (Nat.pow_le_pow_left he23 3) (Nat.pow_le_pow_left hf23 3)
    have : k ^ 2 * (k * 2 ^ (k - 1)) ≤ k ^ 2 * (7488 * (23 ^ 3 * 23 ^ 3)) := by
      calc k ^ 2 * (k * 2 ^ (k - 1)) ≤ 7488 * (k ^ 2 * e ^ 3 * f ^ 3) := g2.trans hC
        _ = k ^ 2 * (7488 * (e ^ 3 * f ^ 3)) := by ring
        _ ≤ k ^ 2 * (7488 * (23 ^ 3 * 23 ^ 3)) :=
          Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ h6)
    have h' := Nat.le_of_mul_le_mul_left this hk2
    by_contra hc
    push Not at hc
    have : 36 * 2 ^ 35 ≤ k * 2 ^ (k - 1) :=
      Nat.mul_le_mul (by omega) (Nat.pow_le_pow_right (by norm_num) (by omega))
    omega
  have hQf : Q ≤ 23 := by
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
      !(decide (3 ≤ P ∧ k * P ≤ 24 * e ∧ Q * e ≤ P * f)) || !(badB k P e Q f)) = true →
      P ^ e = Mv → ¬ Bad13 2 P Q k e f := by
    intro Mv hr hpe
    have := R106.Fam1Red.rootOk_sound Mv e _ hr P hpe he0
    rw [decide_eq_true ⟨hP3, hPb, hl⟩] at this
    simp only [Bool.not_true, Bool.false_or, Bool.not_eq_true'] at this
    exact badB_false this
  rcases h.rel with r | r | r
  · exact key2 _ c1 (by omega) hN
  · exact key2 _ c2 r.symm hN
  · exact key2 _ c3 (by omega) hN

end R106.F6B3a
