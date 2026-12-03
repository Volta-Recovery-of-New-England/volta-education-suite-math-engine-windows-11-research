import R106.F5Kit

/-!
# F5 case B1A (follow-up, 2026-12-02)

`f = 1`, `k ≥ 2`, `e ≥ 2`, `P ≤ e`. Then `Rmax = Q`, `Rmed ≤ 1`, so (N1) gives `Q ≤ 5`; the relation
gives `3^e ≤ 2^k + 5`, so `e ≤ k`; (N2) at `2^k` gives `2^k ≤ 184 k³`, so `k ≤ 20`. The remaining box
is checked in the kernel.
-/

namespace R106.F5B1A
open R106.ClosedF2 R106.Unique R106.F5Glue R106.F5Sym R106.F5Base R106.F5Top R106.F5Split
open R106.F5Kit

/-- Kernel box. -/
def box : Bool :=
  (List.range 21).all fun k => (List.range 21).all fun e => (List.range 21).all fun P =>
    (List.range 6).all fun Q =>
      !(2 ≤ k && 2 ≤ e && 3 ≤ P && P ≤ e && 3 ≤ Q) ||
      !(2 ^ k + Q = P ^ e || P ^ e + Q = 2 ^ k) || !(necB k P e Q 1)

set_option maxRecDepth 100000 in
theorem box_ok : box = true := by decide +kernel

lemma cube_succ_le {m : ℕ} (hm : 4 ≤ m) : (m + 1) ^ 3 ≤ 2 * m ^ 3 := by
  have h1 : 4 * m ≤ m * m := Nat.mul_le_mul_right m hm
  have h2 : 4 * (m * m) ≤ m * m * m := by nlinarith
  nlinarith

lemma growth : ∀ n, 184 * (n + 21) ^ 3 < 2 ^ (n + 21) := by
  intro n
  induction n with
  | zero => norm_num
  | succ n ih =>
    have hm := cube_succ_le (m := n + 21) (by omega)
    rw [show n + 1 + 21 = (n + 21) + 1 by ring]
    calc 184 * (n + 21 + 1) ^ 3 ≤ 184 * (2 * (n + 21) ^ 3) := Nat.mul_le_mul_left _ hm
      _ = 2 * (184 * (n + 21) ^ 3) := by ring
      _ < 2 * 2 ^ (n + 21) := by omega
      _ = 2 ^ (n + 21 + 1) := by ring

lemma med3_le_max (a b c : ℝ) : med3 a b c ≤ max a b := by
  unfold med3
  exact max_le ((min_le_left _ _).trans (le_max_left _ _)) (min_le_left _ _)

lemma Kb_f1_le (k e : ℕ) (hk : 1 ≤ k) (he : 1 ≤ e) : Kb k e 1 ≤ (k * e) ^ 2 := by
  unfold Kb Gb
  simp only [or_true, ite_true, mul_one, Nat.lcm_one_right]
  exact Nat.pow_le_pow_left (Nat.le_of_dvd (Nat.mul_pos (by omega) (by omega))
    (Nat.lcm_dvd (dvd_mul_right k e) (dvd_mul_left e k))) 2

theorem b1a : B1A := by
  intro k P e Q h hk he hPe hN
  obtain ⟨RF, -, hKb⟩ := cforms h hN
  have hP3 := h.P3
  have hQ3 := h.Q3
  have hkR : (2 : ℝ) ≤ k := by exact_mod_cast hk
  have heR : (2 : ℝ) ≤ e := by exact_mod_cast he
  have hQR : (3 : ℝ) ≤ Q := by exact_mod_cast hQ3
  have r2 : Rr 2 k ≤ 1 := by
    unfold Rr; rw [div_le_one (by linarith)]; push_cast; linarith
  have rP : Rr P e ≤ 1 := by
    unfold Rr; rw [div_le_one (by linarith)]; exact_mod_cast hPe
  have rP0 : 0 ≤ Rr P e := by unfold Rr; positivity
  have rQ : Rr Q 1 = Q := by unfold Rr; simp
  have hmax : Rmax 2 P Q k e 1 = Q := by
    unfold Rmax; rw [rQ, max_eq_right (by linarith : Rr P e ≤ (Q : ℝ)), max_eq_right (by linarith)]
  have hmed : Rmed 2 P Q k e 1 ≤ 1 := (med3_le_max _ _ _).trans (max_le r2 rP)
  have n1 := RF.n1
  rw [hmax] at n1
  have hQ5 : Q ≤ 5 := by
    have : (Q : ℝ) < 6 := by linarith
    have : Q < 6 := by exact_mod_cast this
    omega
  have h4 : 4 ≤ 2 ^ k := by
    calc 4 = 2 ^ 2 := by norm_num
      _ ≤ 2 ^ k := Nat.pow_le_pow_right (by norm_num) hk
  have hPe' : P ≤ P ^ e := Nat.le_self_pow (by omega) P
  have hrel : 2 ^ k + Q = P ^ e ∨ P ^ e + Q = 2 ^ k := by
    rcases h.rel with r | r | r
    · rw [pow_one] at r; omega
    · left; simpa using r
    · right; simpa using r
  have hek : e ≤ k := by
    by_contra hc
    push Not at hc
    have h1 : 3 ^ (k + 1) ≤ P ^ e :=
      (Nat.pow_le_pow_right (by norm_num) hc).trans (Nat.pow_le_pow_left hP3 e)
    have h2 : 2 ^ k ≤ 3 ^ k := Nat.pow_le_pow_left (by norm_num) k
    rw [pow_succ] at h1
    omega
  -- (N2) at `2^k`
  have np := RF.np
  rw [hmax, rQ] at np
  have hke : (k * e) ^ 2 ≤ k ^ 4 := by
    rw [show k ^ 4 = (k * k) ^ 2 by ring]
    exact Nat.pow_le_pow_left (Nat.mul_le_mul_left k hek) 2
  have hKn : Kc 2 P Q k e 1 ≤ k ^ 4 :=
    hKb.trans ((Kb_f1_le k e (by omega) (by omega)).trans hke)
  have hK : (Kc 2 P Q k e 1 : ℝ) ≤ (k : ℝ) ^ 4 := by exact_mod_cast hKn
  have hQ5R : (Q : ℝ) ≤ 5 := by exact_mod_cast hQ5
  have hb1 : 352 * (Kc 2 P Q k e 1 : ℝ) * Q * (Rr P e + Q) ≤ 352 * (k : ℝ) ^ 4 * 5 * 6 := by
    apply mul_le_mul (mul_le_mul (mul_le_mul_of_nonneg_left hK (by norm_num)) hQ5R
      (by positivity) (by positivity)) (by linarith) (by linarith) (by positivity)
  have hA : (115 * Am 2 k : ℕ) ≤ 10560 * k ^ 4 := by
    have : (115 : ℝ) * (Am 2 k : ℝ) ≤ 10560 * (k : ℝ) ^ 4 := by linarith
    exact_mod_cast this
  unfold Am at hA
  have hA2 : k * (115 * 2 ^ (k - 1)) ≤ k * (10560 * k ^ 3) := by
    calc k * (115 * 2 ^ (k - 1)) = 115 * (k * 2 ^ (k - 1)) := by ring
      _ ≤ 10560 * k ^ 4 := hA
      _ = k * (10560 * k ^ 3) := by ring
  have hA3 := Nat.le_of_mul_le_mul_left hA2 (by omega)
  have h2k : 2 ^ k = 2 * 2 ^ (k - 1) := by
    rw [← pow_succ']; congr 1; omega
  have hk20 : k ≤ 20 := by
    by_contra hc
    push Not at hc
    have := growth (k - 21)
    rw [show k - 21 + 21 = k by omega] at this
    omega
  -- kernel box
  have hb := box_ok
  unfold box at hb
  simp only [List.all_eq_true, List.mem_range] at hb
  have hc := hb k (by omega) e (by omega) P (by omega) Q (by omega)
  have g1 : (decide (2 ≤ k) && decide (2 ≤ e) && decide (3 ≤ P) && decide (P ≤ e) &&
      decide (3 ≤ Q)) = true := by simp; omega
  have g2 : (decide (2 ^ k + Q = P ^ e) || decide (P ^ e + Q = 2 ^ k)) = true := by
    simpa using hrel
  rw [g1, g2] at hc
  simp only [Bool.not_true, Bool.false_or, Bool.not_eq_true'] at hc
  exact necB_false hc hN

end R106.F5B1A
