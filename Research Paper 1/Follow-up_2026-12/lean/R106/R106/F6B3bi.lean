import R106.F6Split
import R106.F5B3bi

/-!
# F6 case B3b(i) at `14/13` (follow-up, 2026-12-02)

`k, e, f ≥ 2`, `e ≠ f`, `Q/f ≤ P/e`, `2/k < Q/f` and `2^k` is not the smallest member. So
`R_max = R_P`, `R_med = R_Q`.

* The relation gives `P^e, Q^f < 2^(k+1)` (parity excludes `P^e = 2^k`, `Q^f = 2^k`), and in all
  three relations `2^k ≤ P^e + Q^f`, `P^e ≤ 2^k + Q^f`, `Q^f ≤ 2^k + P^e`.
* (N1): `P·f ≤ 12·Q·e`.
* (N2−) at `2^k`: `k·2^(k−1)·e² ≤ 13·Kb·P²` and `k·2^(k−1)·f² ≤ 1872·Kb·Q²`.
* Hence `P^(e−2)`, `Q^(f−2)` bounds and (cubing) `3^12·2^(k−1) < 16·1872³·k³·(2k+1)^12`, giving
  `k ≤ 137`, then `e ≤ 21`, `f ≤ 25`.
* The kernel box: per `(k, e, f)`, a base bound `h0` from `2^(k+1)`, then the window
  `2^k − W ≤ X^x ≤ 2^k + W` where `W` bounds the other member (from (N1) / the labelling and `h0`);
  the shorter of the two certified intervals for `P` or `Q` is scanned, the other prime is solved
  from the relation, and survivors are checked with `badB`.
-/

namespace R106.F6B3bi
open R106.ClosedF2 R106.Unique R106.F5Glue R106.F5Sym R106.F5Base R106.F5Top R106.F6Glue
open R106.F6Split
open R106.F5B3bi (rt rok rok_sound lor lin3 three_mul_le succ_ratio)

/-! ## Cells -/

/-- Loop over `P`: solve `Q` from the relation. -/
def cellP (k e f P : ℕ) : Bool :=
  [2 ^ k + P ^ e, P ^ e - 2 ^ k, 2 ^ k - P ^ e].all fun M =>
    !(decide ((P * f) ^ f ≤ (12 * e) ^ f * M ∧ M * e ^ f ≤ (P * f) ^ f)) ||
    rok M f fun Q =>
      !(decide (3 ≤ Q ∧ Q * e ≤ P * f ∧ 2 * f < k * Q ∧ P * f ≤ 12 * Q * e)) ||
      !(badB k P e Q f)

/-- Loop over `Q`: solve `P` from the relation. -/
def cellQ (k e f Q : ℕ) : Bool :=
  [Q ^ f - 2 ^ k, 2 ^ k + Q ^ f, 2 ^ k - Q ^ f].all fun M =>
    !(decide ((Q * e) ^ e ≤ M * f ^ e ∧ f ^ e * M ≤ (12 * Q * e) ^ e)) ||
    rok M e fun P =>
      !(decide (3 ≤ P ∧ Q * e ≤ P * f ∧ P * f ≤ 12 * Q * e)) || !(badB k P e Q f)

/-- Bound on `Q^f` when `P ≤ h0`. -/
def WP (e f h0 : ℕ) : ℕ := (h0 * f) ^ f / e ^ f
/-- Bound on `P^e` when `Q ≤ h0`. -/
def WQ (e f h0 : ℕ) : ℕ := (12 * h0 * e) ^ e / f ^ e

def loopP (k e f h0 lo hi : ℕ) : Bool :=
  decide (2 ^ (k + 1) ≤ (h0 + 1) ^ e ∧
    (lo ≤ 3 ∨ (lo - 1) ^ 2 * (13 * Kb k e f) < k * 2 ^ (k - 1) * e ^ 2 ∨
      (lo - 1) ^ e + WP e f h0 < 2 ^ k) ∧
    (h0 ≤ hi ∨ 2 ^ k + WP e f h0 < (hi + 1) ^ e)) &&
  (List.range (hi + 1 - lo)).all fun i => cellP k e f (lo + i)

def loopQ (k e f h0 lo hi : ℕ) : Bool :=
  decide (2 ^ (k + 1) ≤ (h0 + 1) ^ f ∧
    (lo ≤ 3 ∨ (lo - 1) ^ 2 * (1872 * Kb k e f) < k * 2 ^ (k - 1) * f ^ 2 ∨
      (lo - 1) ^ f + WQ e f h0 < 2 ^ k) ∧
    (h0 ≤ hi ∨ 2 ^ k + WQ e f h0 < (hi + 1) ^ f)) &&
  (List.range (hi + 1 - lo)).all fun i => cellQ k e f (lo + i)

/-! Untrusted interval end points (certified by `loopP` / `loopQ`). -/

def h0P (k e : ℕ) : ℕ := rt (2 ^ (k + 1) - 1) e
def h0Q (k f : ℕ) : ℕ := rt (2 ^ (k + 1) - 1) f
def loP (k e f : ℕ) : ℕ :=
  max (max 3 (lor (k * 2 ^ (k - 1) * e ^ 2) (13 * Kb k e f)))
    (if WP e f (h0P k e) < 2 ^ k then rt (2 ^ k - WP e f (h0P k e) - 1) e + 1 else 0)
def hiP (k e f : ℕ) : ℕ := min (h0P k e) (rt (2 ^ k + WP e f (h0P k e)) e)
def loQ (k e f : ℕ) : ℕ :=
  max (max 3 (lor (k * 2 ^ (k - 1) * f ^ 2) (1872 * Kb k e f)))
    (if WQ e f (h0Q k f) < 2 ^ k then rt (2 ^ k - WQ e f (h0Q k f) - 1) f + 1 else 0)
def hiQ (k e f : ℕ) : ℕ := min (h0Q k f) (rt (2 ^ k + WQ e f (h0Q k f)) f)

def guard (k e f : ℕ) : Bool :=
  decide (2 ≤ k ∧ 2 ≤ e ∧ 2 ≤ f ∧ e ≠ f ∧ 3 ^ e < 2 ^ (k + 1) ∧ 3 ^ f < 2 ^ (k + 1) ∧
    k * e ^ 2 * 3 ^ (e - 2) < 52 * Kb k e f ∧
    k * f ^ 2 * 3 ^ (f - 2) < 7488 * Kb k e f ∧
    (e < 3 ∨ k ^ 3 * e ^ 6 * 2 ^ (k - 1) < 35152 * Kb k e f ^ 3) ∧
    (f < 3 ∨ k ^ 3 * f ^ 6 * 2 ^ (k - 1) < 16 * 1872 ^ 3 * Kb k e f ^ 3))

def tripOk (k e f : ℕ) : Bool :=
  !(guard k e f) ||
  (if hiP k e f + 1 - loP k e f ≤ hiQ k e f + 1 - loQ k e f then
    loopP k e f (h0P k e) (loP k e f) (hiP k e f)
  else loopQ k e f (h0Q k f) (loQ k e f) (hiQ k e f))

def boxR (a n : ℕ) : Bool :=
  (List.range n).all fun i => (List.range 22).all fun e => (List.range 26).all fun f =>
    tripOk (a + i) e f

set_option maxRecDepth 100000 in
theorem box1 : boxR 0 40 = true := by decide +kernel
set_option maxRecDepth 100000 in
theorem box2 : boxR 40 98 = true := by decide +kernel

lemma boxR_sound {a n : ℕ} (h : boxR a n = true) {k e f : ℕ} (h1 : a ≤ k) (h2 : k < a + n)
    (he : e < 22) (hf : f < 26) : tripOk k e f = true := by
  unfold boxR at h
  simp only [List.all_eq_true, List.mem_range] at h
  have := h (k - a) (by omega) e he f hf
  rwa [show a + (k - a) = k by omega] at this

lemma box_all {k e f : ℕ} (hk : k < 138) (he : e < 22) (hf : f < 26) : tripOk k e f = true := by
  by_cases c1 : k < 40
  · exact boxR_sound box1 (by omega) (by omega) he hf
  · exact boxR_sound box2 (by omega) (by omega) he hf

/-! ## Soundness of cells and loops -/

lemma cellP_sound {k e f P Q : ℕ} (hc : cellP k e f P = true) (hf : 0 < f)
    (hQ3 : 3 ≤ Q) (hl : Q * e ≤ P * f) (hkQ : 2 * f < k * Q) (hN1 : P * f ≤ 12 * Q * e)
    (rel : 2 ^ k + P ^ e = Q ^ f ∨ 2 ^ k + Q ^ f = P ^ e ∨ P ^ e + Q ^ f = 2 ^ k) :
    ¬ Bad13 2 P Q k e f := by
  unfold cellP at hc
  simp only [List.all_cons, List.all_nil, Bool.and_true, Bool.and_eq_true] at hc
  obtain ⟨c1, c2, c3⟩ := hc
  have key : ∀ M, (!(decide ((P * f) ^ f ≤ (12 * e) ^ f * M ∧ M * e ^ f ≤ (P * f) ^ f)) ||
      rok M f fun Q =>
        !(decide (3 ≤ Q ∧ Q * e ≤ P * f ∧ 2 * f < k * Q ∧ P * f ≤ 12 * Q * e)) ||
        !(badB k P e Q f)) = true → Q ^ f = M → ¬ Bad13 2 P Q k e f := by
    intro M hr hM
    have g1 : (P * f) ^ f ≤ (12 * e) ^ f * M := by
      rw [← hM, ← mul_pow]
      exact Nat.pow_le_pow_left (by linarith) f
    have g2 : M * e ^ f ≤ (P * f) ^ f := by
      rw [← hM, ← mul_pow]
      exact Nat.pow_le_pow_left hl f
    rw [decide_eq_true ⟨g1, g2⟩] at hr
    simp only [Bool.not_true, Bool.false_or] at hr
    have := rok_sound M f _ hr Q hM hf
    rw [decide_eq_true ⟨hQ3, hl, hkQ, hN1⟩] at this
    simp only [Bool.not_true, Bool.false_or, Bool.not_eq_true'] at this
    exact badB_false this
  rcases rel with r | r | r
  · exact key _ c1 r.symm
  · exact key _ c2 (by omega)
  · exact key _ c3 (by omega)

lemma cellQ_sound {k e f P Q : ℕ} (hc : cellQ k e f Q = true) (he : 0 < e)
    (hP3 : 3 ≤ P) (hl : Q * e ≤ P * f) (hN1 : P * f ≤ 12 * Q * e)
    (rel : 2 ^ k + P ^ e = Q ^ f ∨ 2 ^ k + Q ^ f = P ^ e ∨ P ^ e + Q ^ f = 2 ^ k) :
    ¬ Bad13 2 P Q k e f := by
  unfold cellQ at hc
  simp only [List.all_cons, List.all_nil, Bool.and_true, Bool.and_eq_true] at hc
  obtain ⟨c1, c2, c3⟩ := hc
  have key : ∀ M, (!(decide ((Q * e) ^ e ≤ M * f ^ e ∧ f ^ e * M ≤ (12 * Q * e) ^ e)) ||
      rok M e fun P =>
        !(decide (3 ≤ P ∧ Q * e ≤ P * f ∧ P * f ≤ 12 * Q * e)) ||
        !(badB k P e Q f)) = true → P ^ e = M → ¬ Bad13 2 P Q k e f := by
    intro M hr hM
    have g1 : (Q * e) ^ e ≤ M * f ^ e := by
      rw [← hM, ← mul_pow]
      exact Nat.pow_le_pow_left hl e
    have g2 : f ^ e * M ≤ (12 * Q * e) ^ e := by
      rw [← hM, ← mul_pow]
      exact Nat.pow_le_pow_left (by linarith) e
    rw [decide_eq_true ⟨g1, g2⟩] at hr
    simp only [Bool.not_true, Bool.false_or] at hr
    have := rok_sound M e _ hr P hM he
    rw [decide_eq_true ⟨hP3, hl, hN1⟩] at this
    simp only [Bool.not_true, Bool.false_or, Bool.not_eq_true'] at this
    exact badB_false this
  rcases rel with r | r | r
  · exact key _ c1 (by omega)
  · exact key _ c2 r.symm
  · exact key _ c3 (by omega)

lemma loopP_sound {k e f h0 lo hi P Q : ℕ} (h : loopP k e f h0 lo hi = true) (he : 0 < e)
    (hP3 : 3 ≤ P) (hL : k * 2 ^ (k - 1) * e ^ 2 ≤ 13 * Kb k e f * P ^ 2)
    (hU : P ^ e < 2 ^ (k + 1)) (hl : Q * e ≤ P * f)
    (hS1 : 2 ^ k ≤ P ^ e + Q ^ f) (hS2 : P ^ e ≤ 2 ^ k + Q ^ f) :
    cellP k e f P = true := by
  unfold loopP at h
  rw [Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨c0, c1, c2⟩, hall⟩ := h
  have hh0 : P ≤ h0 := by
    by_contra hc
    have : (h0 + 1) ^ e ≤ P ^ e := Nat.pow_le_pow_left (by omega) e
    omega
  have hW : Q ^ f ≤ WP e f h0 := by
    unfold WP
    rw [Nat.le_div_iff_mul_le (by positivity), ← mul_pow]
    calc (Q * e) ^ f ≤ (P * f) ^ f := Nat.pow_le_pow_left hl f
      _ ≤ (h0 * f) ^ f := Nat.pow_le_pow_left (Nat.mul_le_mul_right _ hh0) f
  have hlo : lo ≤ P := by
    rcases c1 with c1 | c1 | c1
    · omega
    · by_contra hc
      have : P ^ 2 ≤ (lo - 1) ^ 2 := Nat.pow_le_pow_left (by omega) 2
      have : P ^ 2 * (13 * Kb k e f) ≤ (lo - 1) ^ 2 * (13 * Kb k e f) :=
        Nat.mul_le_mul_right _ this
      have : 13 * Kb k e f * P ^ 2 = P ^ 2 * (13 * Kb k e f) := by ring
      omega
    · by_contra hc
      have : P ^ e ≤ (lo - 1) ^ e := Nat.pow_le_pow_left (by omega) e
      omega
  have hhi : P ≤ hi := by
    rcases c2 with c2 | c2
    · omega
    · by_contra hc
      have : (hi + 1) ^ e ≤ P ^ e := Nat.pow_le_pow_left (by omega) e
      omega
  simp only [List.all_eq_true, List.mem_range] at hall
  have := hall (P - lo) (by omega)
  rwa [show lo + (P - lo) = P by omega] at this

lemma loopQ_sound {k e f h0 lo hi P Q : ℕ} (h : loopQ k e f h0 lo hi = true) (hf : 0 < f)
    (hQ3 : 3 ≤ Q) (hL : k * 2 ^ (k - 1) * f ^ 2 ≤ 1872 * Kb k e f * Q ^ 2)
    (hU : Q ^ f < 2 ^ (k + 1)) (hN1 : P * f ≤ 12 * Q * e)
    (hS1 : 2 ^ k ≤ P ^ e + Q ^ f) (hS2 : Q ^ f ≤ 2 ^ k + P ^ e) :
    cellQ k e f Q = true := by
  unfold loopQ at h
  rw [Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨c0, c1, c2⟩, hall⟩ := h
  have hh0 : Q ≤ h0 := by
    by_contra hc
    have : (h0 + 1) ^ f ≤ Q ^ f := Nat.pow_le_pow_left (by omega) f
    omega
  have hW : P ^ e ≤ WQ e f h0 := by
    unfold WQ
    rw [Nat.le_div_iff_mul_le (by positivity), ← mul_pow]
    calc (P * f) ^ e ≤ (12 * Q * e) ^ e := Nat.pow_le_pow_left hN1 e
      _ ≤ (12 * h0 * e) ^ e :=
        Nat.pow_le_pow_left (Nat.mul_le_mul_right _ (Nat.mul_le_mul_left _ hh0)) e
  have hlo : lo ≤ Q := by
    rcases c1 with c1 | c1 | c1
    · omega
    · by_contra hc
      have : Q ^ 2 ≤ (lo - 1) ^ 2 := Nat.pow_le_pow_left (by omega) 2
      have : Q ^ 2 * (1872 * Kb k e f) ≤ (lo - 1) ^ 2 * (1872 * Kb k e f) :=
        Nat.mul_le_mul_right _ this
      have : 1872 * Kb k e f * Q ^ 2 = Q ^ 2 * (1872 * Kb k e f) := by ring
      omega
    · by_contra hc
      have : Q ^ f ≤ (lo - 1) ^ f := Nat.pow_le_pow_left (by omega) f
      omega
  have hhi : Q ≤ hi := by
    rcases c2 with c2 | c2
    · omega
    · by_contra hc
      have : (hi + 1) ^ f ≤ Q ^ f := Nat.pow_le_pow_left (by omega) f
      omega
  simp only [List.all_eq_true, List.mem_range] at hall
  have := hall (Q - lo) (by omega)
  rwa [show lo + (Q - lo) = Q by omega] at this

/-! ## Growth -/

lemma growthK : ∀ n, 16 * 1872 ^ 3 * ((n + 138) ^ 3 * (2 * (n + 138) + 1) ^ 12) ≤
    3 ^ 12 * 2 ^ (n + 137) := by
  intro n
  induction n with
  | zero => norm_num
  | succ n ih =>
    have hm := succ_ratio (m := n + 138) (by omega)
    rw [show n + 1 + 138 = (n + 138) + 1 by ring, show n + 1 + 137 = (n + 137) + 1 by ring]
    calc 16 * 1872 ^ 3 * ((n + 138 + 1) ^ 3 * (2 * (n + 138 + 1) + 1) ^ 12)
        ≤ 16 * 1872 ^ 3 * (2 * ((n + 138) ^ 3 * (2 * (n + 138) + 1) ^ 12)) :=
          Nat.mul_le_mul_left _ hm
      _ = 2 * (16 * 1872 ^ 3 * ((n + 138) ^ 3 * (2 * (n + 138) + 1) ^ 12)) := by ring
      _ ≤ 2 * (3 ^ 12 * 2 ^ (n + 137)) := Nat.mul_le_mul_left _ ih
      _ = 3 ^ 12 * 2 ^ (n + 137 + 1) := by ring

lemma k_le {k : ℕ} (h : 3 ^ 12 * 2 ^ (k - 1) < 16 * 1872 ^ 3 * (k ^ 3 * (2 * k + 1) ^ 12)) :
    k ≤ 137 := by
  by_contra hc
  push Not at hc
  have := growthK (k - 138)
  rw [show k - 138 + 138 = k by omega, show k - 138 + 137 = k - 1 by omega] at this
  omega

/-! ## The case -/

theorem b3bi : B3bi := by
  intro k P e Q f h hk he hf hef hl hkQ hns hN
  obtain ⟨RF, hK1, hKb⟩ := cforms13 h hN
  have hP3 := h.P3
  have hQ3 := h.Q3
  have hkR : (2 : ℝ) ≤ k := by exact_mod_cast hk
  have heR : (2 : ℝ) ≤ e := by exact_mod_cast he
  have hfR : (2 : ℝ) ≤ f := by exact_mod_cast hf
  have r2 : Rr 2 k = 2 / k := by unfold Rr; push_cast; rfl
  have hzy : Rr 2 k < Rr Q f := by
    rw [r2]; unfold Rr
    rw [div_lt_div_iff₀ (by linarith) (by linarith)]
    have : ((2 * f : ℕ) : ℝ) < ((k * Q : ℕ) : ℝ) := by exact_mod_cast hkQ
    push_cast at this; linarith
  have hyx : Rr Q f ≤ Rr P e := by
    unfold Rr
    rw [div_le_div_iff₀ (by linarith) (by linarith)]
    have : ((Q * e : ℕ) : ℝ) ≤ ((P * f : ℕ) : ℝ) := by exact_mod_cast hl
    push_cast at this; linarith
  have hzx : Rr 2 k ≤ Rr P e := hzy.le.trans hyx
  have hmax : Rmax 2 P Q k e f = Rr P e := by
    unfold Rmax; rw [max_eq_left hyx, max_eq_right hzx]
  have hmed : Rmed 2 P Q k e f = Rr Q f := by
    unfold Rmed med3
    rw [min_eq_left hzx, max_eq_right hzx, min_eq_right hyx, max_eq_right hzy.le]
  have n1 := RF.n1
  rw [hmax, hmed] at n1
  have np := RF.np
  rw [hmax] at np
  have hxe : Rr P e * e = P := by unfold Rr; field_simp
  have hyf : Rr Q f * f = Q := by unfold Rr; field_simp
  have hx0 : 0 ≤ Rr P e := by unfold Rr; positivity
  have hy0 : 0 ≤ Rr Q f := by unfold Rr; positivity
  have he0 : (0 : ℝ) ≤ e := by linarith
  have hf0 : (0 : ℝ) ≤ f := by linarith
  -- (N1)
  have hN1 : P * f ≤ 12 * Q * e := by
    have h1 : Rr P e * (e * f) ≤ 12 * Rr Q f * (e * f) :=
      mul_le_mul_of_nonneg_right n1 (by positivity)
    have : (P * f : ℝ) ≤ 12 * Q * e := by
      rw [← hxe, ← hyf]; nlinarith
    exact_mod_cast this
  -- (N2−) at `2^k`
  have hKR : (Kc 2 P Q k e f : ℝ) ≤ (Kb k e f : ℝ) := by exact_mod_cast hKb
  have hA : (Am 2 k : ℝ) ≤ 13 * (Kb k e f : ℝ) * Rr P e ^ 2 := by
    have t1 : (Kc 2 P Q k e f : ℝ) * (Rr P e * (Rr P e + Rr Q f)) ≤
        (Kb k e f : ℝ) * (Rr P e * (2 * Rr P e)) :=
      mul_le_mul hKR (by nlinarith) (by positivity) (by positivity)
    have : 2 * (Am 2 k : ℝ) ≤ 2 * (13 * (Kb k e f : ℝ) * Rr P e ^ 2) :=
      calc 2 * (Am 2 k : ℝ) ≤ 13 * (Kc 2 P Q k e f : ℝ) * Rr P e * (Rr P e + Rr Q f) := np
        _ = 13 * ((Kc 2 P Q k e f : ℝ) * (Rr P e * (Rr P e + Rr Q f))) := by ring
        _ ≤ 13 * ((Kb k e f : ℝ) * (Rr P e * (2 * Rr P e))) := by linarith
        _ = 2 * (13 * (Kb k e f : ℝ) * Rr P e ^ 2) := by ring
    linarith
  have hLPR : (Am 2 k : ℝ) * (e : ℝ) ^ 2 ≤ 13 * (Kb k e f : ℝ) * (P : ℝ) ^ 2 := by
    rw [← hxe]
    calc (Am 2 k : ℝ) * (e : ℝ) ^ 2 ≤ 13 * (Kb k e f : ℝ) * Rr P e ^ 2 * (e : ℝ) ^ 2 :=
          mul_le_mul_of_nonneg_right hA (by positivity)
      _ = 13 * (Kb k e f : ℝ) * (Rr P e * e) ^ 2 := by ring
  have hLQR : (Am 2 k : ℝ) * (f : ℝ) ^ 2 ≤ 1872 * (Kb k e f : ℝ) * (Q : ℝ) ^ 2 := by
    have hsq : (Rr P e * f) ^ 2 ≤ (12 * Rr Q f * f) ^ 2 :=
      pow_le_pow_left₀ (by positivity) (mul_le_mul_of_nonneg_right n1 hf0) 2
    rw [← hyf]
    calc (Am 2 k : ℝ) * (f : ℝ) ^ 2
        ≤ (13 * (Kb k e f : ℝ) * Rr P e ^ 2) * (f : ℝ) ^ 2 :=
          mul_le_mul_of_nonneg_right hA (by positivity)
      _ = 13 * (Kb k e f : ℝ) * (Rr P e * f) ^ 2 := by ring
      _ ≤ 13 * (Kb k e f : ℝ) * (12 * Rr Q f * f) ^ 2 :=
          mul_le_mul_of_nonneg_left hsq (by positivity)
      _ = 1872 * (Kb k e f : ℝ) * (Rr Q f * f) ^ 2 := by ring
  have hLP : k * 2 ^ (k - 1) * e ^ 2 ≤ 13 * Kb k e f * P ^ 2 := by
    unfold Am at hLPR; exact_mod_cast hLPR
  have hLQ : k * 2 ^ (k - 1) * f ^ 2 ≤ 1872 * Kb k e f * Q ^ 2 := by
    unfold Am at hLQR; exact_mod_cast hLQR
  -- the relation: `P^e, Q^f < 2^(k+1)`
  have hPo : P ^ e % 2 = 1 := by rw [Nat.pow_mod, h.Podd]; simp
  have hQo : Q ^ f % 2 = 1 := by rw [Nat.pow_mod, h.Qodd]; simp
  have h2k : 2 ^ k = 2 * 2 ^ (k - 1) := by rw [← pow_succ']; congr 1; omega
  have h2k1 : 2 ^ (k + 1) = 2 * 2 ^ k := by ring
  have hns' : 2 ^ k < P ^ e → Q ^ f ≤ 2 ^ k := by
    intro h1; by_contra h2; exact hns ⟨h1, by omega⟩
  have hU : P ^ e < 2 ^ (k + 1) ∧ Q ^ f < 2 ^ (k + 1) := by
    rcases h.rel with r | r | r <;> omega
  obtain ⟨hUP, hUQ⟩ := hU
  have hS1 : 2 ^ k ≤ P ^ e + Q ^ f := by rcases h.rel with r | r | r <;> omega
  have hS2 : P ^ e ≤ 2 ^ k + Q ^ f := by rcases h.rel with r | r | r <;> omega
  have hS3 : Q ^ f ≤ 2 ^ k + P ^ e := by rcases h.rel with r | r | r <;> omega
  have hK0 : 0 < Kb k e f := by omega
  -- guard facts
  have g1 : 3 ^ e < 2 ^ (k + 1) := lt_of_le_of_lt (Nat.pow_le_pow_left hP3 e) hUP
  have g2 : 3 ^ f < 2 ^ (k + 1) := lt_of_le_of_lt (Nat.pow_le_pow_left hQ3 f) hUQ
  have g3 : k * e ^ 2 * 3 ^ (e - 2) < 52 * Kb k e f := by
    have hPe : P ^ e = P ^ 2 * P ^ (e - 2) := by rw [← pow_add]; congr 1; omega
    have : 2 ^ (k - 1) * (k * e ^ 2 * P ^ (e - 2)) < 2 ^ (k - 1) * (52 * Kb k e f) :=
      calc 2 ^ (k - 1) * (k * e ^ 2 * P ^ (e - 2))
          = P ^ (e - 2) * (k * 2 ^ (k - 1) * e ^ 2) := by ring
        _ ≤ P ^ (e - 2) * (13 * Kb k e f * P ^ 2) := Nat.mul_le_mul_left _ hLP
        _ = 13 * Kb k e f * P ^ e := by rw [hPe]; ring
        _ < 13 * Kb k e f * 2 ^ (k + 1) := Nat.mul_lt_mul_of_pos_left hUP (by positivity)
        _ = 2 ^ (k - 1) * (52 * Kb k e f) := by rw [h2k1, h2k]; ring
    exact lt_of_le_of_lt (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hP3 _))
      (Nat.lt_of_mul_lt_mul_left this)
  have g4 : k * f ^ 2 * 3 ^ (f - 2) < 7488 * Kb k e f := by
    have hQf : Q ^ f = Q ^ 2 * Q ^ (f - 2) := by rw [← pow_add]; congr 1; omega
    have : 2 ^ (k - 1) * (k * f ^ 2 * Q ^ (f - 2)) < 2 ^ (k - 1) * (7488 * Kb k e f) :=
      calc 2 ^ (k - 1) * (k * f ^ 2 * Q ^ (f - 2))
          = Q ^ (f - 2) * (k * 2 ^ (k - 1) * f ^ 2) := by ring
        _ ≤ Q ^ (f - 2) * (1872 * Kb k e f * Q ^ 2) := Nat.mul_le_mul_left _ hLQ
        _ = 1872 * Kb k e f * Q ^ f := by rw [hQf]; ring
        _ < 1872 * Kb k e f * 2 ^ (k + 1) := Nat.mul_lt_mul_of_pos_left hUQ (by positivity)
        _ = 2 ^ (k - 1) * (7488 * Kb k e f) := by rw [h2k1, h2k]; ring
    exact lt_of_le_of_lt (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hQ3 _))
      (Nat.lt_of_mul_lt_mul_left this)
  have g5 : 3 ≤ e → k ^ 3 * e ^ 6 * 2 ^ (k - 1) < 35152 * Kb k e f ^ 3 := by
    intro he3
    have hP6 : P ^ 6 < 16 * (2 ^ (k - 1)) ^ 2 := by
      have h1 : P ^ 3 ≤ P ^ e := Nat.pow_le_pow_right (by omega) he3
      have h2 : (P ^ e) ^ 2 < (2 ^ (k + 1)) ^ 2 := Nat.pow_lt_pow_left hUP (by norm_num)
      have h3 : (P ^ 3) ^ 2 ≤ (P ^ e) ^ 2 := Nat.pow_le_pow_left h1 2
      calc P ^ 6 = (P ^ 3) ^ 2 := by ring
        _ < (2 ^ (k + 1)) ^ 2 := lt_of_le_of_lt h3 h2
        _ = 16 * (2 ^ (k - 1)) ^ 2 := by rw [h2k1, h2k]; ring
    have hc : (k * 2 ^ (k - 1) * e ^ 2) ^ 3 ≤ (13 * Kb k e f * P ^ 2) ^ 3 :=
      Nat.pow_le_pow_left hLP 3
    have : (2 ^ (k - 1)) ^ 2 * (k ^ 3 * e ^ 6 * 2 ^ (k - 1)) <
        (2 ^ (k - 1)) ^ 2 * (35152 * Kb k e f ^ 3) :=
      calc (2 ^ (k - 1)) ^ 2 * (k ^ 3 * e ^ 6 * 2 ^ (k - 1))
          = (k * 2 ^ (k - 1) * e ^ 2) ^ 3 := by ring
        _ ≤ (13 * Kb k e f * P ^ 2) ^ 3 := hc
        _ = 13 ^ 3 * Kb k e f ^ 3 * P ^ 6 := by ring
        _ < 13 ^ 3 * Kb k e f ^ 3 * (16 * (2 ^ (k - 1)) ^ 2) :=
          Nat.mul_lt_mul_of_pos_left hP6 (by positivity)
        _ = (2 ^ (k - 1)) ^ 2 * (35152 * Kb k e f ^ 3) := by ring
    exact Nat.lt_of_mul_lt_mul_left this
  have g6 : 3 ≤ f → k ^ 3 * f ^ 6 * 2 ^ (k - 1) < 16 * 1872 ^ 3 * Kb k e f ^ 3 := by
    intro hf3
    have hQ6 : Q ^ 6 < 16 * (2 ^ (k - 1)) ^ 2 := by
      have h1 : Q ^ 3 ≤ Q ^ f := Nat.pow_le_pow_right (by omega) hf3
      have h2 : (Q ^ f) ^ 2 < (2 ^ (k + 1)) ^ 2 := Nat.pow_lt_pow_left hUQ (by norm_num)
      have h3 : (Q ^ 3) ^ 2 ≤ (Q ^ f) ^ 2 := Nat.pow_le_pow_left h1 2
      calc Q ^ 6 = (Q ^ 3) ^ 2 := by ring
        _ < (2 ^ (k + 1)) ^ 2 := lt_of_le_of_lt h3 h2
        _ = 16 * (2 ^ (k - 1)) ^ 2 := by rw [h2k1, h2k]; ring
    have hc : (k * 2 ^ (k - 1) * f ^ 2) ^ 3 ≤ (1872 * Kb k e f * Q ^ 2) ^ 3 :=
      Nat.pow_le_pow_left hLQ 3
    have : (2 ^ (k - 1)) ^ 2 * (k ^ 3 * f ^ 6 * 2 ^ (k - 1)) <
        (2 ^ (k - 1)) ^ 2 * (16 * 1872 ^ 3 * Kb k e f ^ 3) :=
      calc (2 ^ (k - 1)) ^ 2 * (k ^ 3 * f ^ 6 * 2 ^ (k - 1))
          = (k * 2 ^ (k - 1) * f ^ 2) ^ 3 := by ring
        _ ≤ (1872 * Kb k e f * Q ^ 2) ^ 3 := hc
        _ = 1872 ^ 3 * Kb k e f ^ 3 * Q ^ 6 := by ring
        _ < 1872 ^ 3 * Kb k e f ^ 3 * (16 * (2 ^ (k - 1)) ^ 2) :=
          Nat.mul_lt_mul_of_pos_left hQ6 (by positivity)
        _ = (2 ^ (k - 1)) ^ 2 * (16 * 1872 ^ 3 * Kb k e f ^ 3) := by ring
    exact Nat.lt_of_mul_lt_mul_left this
  -- bounds on `k`, `e`, `f`
  have hKb3 := R106.F5B3a.Kb_le k e f hk he hf
  have h3e := three_mul_le g1
  have h3f := three_mul_le g2
  have hpoly : 3 ^ 12 * (e ^ 9 * f ^ 3) ≤ (2 * k + 1) ^ 12 := by
    calc 3 ^ 12 * (e ^ 9 * f ^ 3) = (3 * e) ^ 9 * (3 * f) ^ 3 := by ring
      _ ≤ (2 * k + 1) ^ 9 * (2 * k + 1) ^ 3 :=
        Nat.mul_le_mul (Nat.pow_le_pow_left h3e 9) (Nat.pow_le_pow_left h3f 3)
      _ = (2 * k + 1) ^ 12 := by ring
  have hpoly' : 3 ^ 12 * (e ^ 3 * f ^ 9) ≤ (2 * k + 1) ^ 12 := by
    calc 3 ^ 12 * (e ^ 3 * f ^ 9) = (3 * e) ^ 3 * (3 * f) ^ 9 := by ring
      _ ≤ (2 * k + 1) ^ 3 * (2 * k + 1) ^ 9 :=
        Nat.mul_le_mul (Nat.pow_le_pow_left h3e 3) (Nat.pow_le_pow_left h3f 9)
      _ = (2 * k + 1) ^ 12 := by ring
  have hKb33 : Kb k e f ^ 3 ≤ (k ^ 2 * e ^ 3 * f ^ 3) ^ 3 := Nat.pow_le_pow_left hKb3 3
  have hk137 : k ≤ 137 := by
    apply k_le
    rcases (show 3 ≤ e ∨ 3 ≤ f by omega) with he3 | hf3
    · have : (k ^ 3 * e ^ 6) * 2 ^ (k - 1) <
          (k ^ 3 * e ^ 6) * (35152 * (k ^ 3 * e ^ 3 * f ^ 9)) :=
        calc (k ^ 3 * e ^ 6) * 2 ^ (k - 1) = k ^ 3 * e ^ 6 * 2 ^ (k - 1) := by ring
          _ < 35152 * Kb k e f ^ 3 := g5 he3
          _ ≤ 35152 * (k ^ 2 * e ^ 3 * f ^ 3) ^ 3 := Nat.mul_le_mul_left _ hKb33
          _ = (k ^ 3 * e ^ 6) * (35152 * (k ^ 3 * e ^ 3 * f ^ 9)) := by ring
      have h' := Nat.lt_of_mul_lt_mul_left this
      calc 3 ^ 12 * 2 ^ (k - 1) < 3 ^ 12 * (35152 * (k ^ 3 * e ^ 3 * f ^ 9)) :=
            Nat.mul_lt_mul_of_pos_left h' (by positivity)
        _ = 35152 * (k ^ 3 * (3 ^ 12 * (e ^ 3 * f ^ 9))) := by ring
        _ ≤ 35152 * (k ^ 3 * (2 * k + 1) ^ 12) :=
          Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ hpoly')
        _ ≤ 16 * 1872 ^ 3 * (k ^ 3 * (2 * k + 1) ^ 12) :=
          Nat.mul_le_mul_right _ (by norm_num)
    · have : (k ^ 3 * f ^ 6) * 2 ^ (k - 1) <
          (k ^ 3 * f ^ 6) * (16 * 1872 ^ 3 * (k ^ 3 * e ^ 9 * f ^ 3)) :=
        calc (k ^ 3 * f ^ 6) * 2 ^ (k - 1) = k ^ 3 * f ^ 6 * 2 ^ (k - 1) := by ring
          _ < 16 * 1872 ^ 3 * Kb k e f ^ 3 := g6 hf3
          _ ≤ 16 * 1872 ^ 3 * (k ^ 2 * e ^ 3 * f ^ 3) ^ 3 := Nat.mul_le_mul_left _ hKb33
          _ = (k ^ 3 * f ^ 6) * (16 * 1872 ^ 3 * (k ^ 3 * e ^ 9 * f ^ 3)) := by ring
      have h' := Nat.lt_of_mul_lt_mul_left this
      calc 3 ^ 12 * 2 ^ (k - 1) < 3 ^ 12 * (16 * 1872 ^ 3 * (k ^ 3 * e ^ 9 * f ^ 3)) :=
            Nat.mul_lt_mul_of_pos_left h' (by positivity)
        _ = 16 * 1872 ^ 3 * (k ^ 3 * (3 ^ 12 * (e ^ 9 * f ^ 3))) := by ring
        _ ≤ 16 * 1872 ^ 3 * (k ^ 3 * (2 * k + 1) ^ 12) :=
          Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ hpoly)
  have hf91 : f ≤ 91 := by omega
  have ecore : 3 ^ (e - 2) < 52 * k * e * f ^ 3 := by
    have : (k * e ^ 2) * 3 ^ (e - 2) < (k * e ^ 2) * (52 * k * e * f ^ 3) :=
      calc (k * e ^ 2) * 3 ^ (e - 2) = k * e ^ 2 * 3 ^ (e - 2) := by ring
        _ < 52 * Kb k e f := g3
        _ ≤ 52 * (k ^ 2 * e ^ 3 * f ^ 3) := Nat.mul_le_mul_left _ hKb3
        _ = (k * e ^ 2) * (52 * k * e * f ^ 3) := by ring
    exact Nat.lt_of_mul_lt_mul_left this
  have fcore : 3 ^ (f - 2) < 7488 * k * e ^ 3 * f := by
    have : (k * f ^ 2) * 3 ^ (f - 2) < (k * f ^ 2) * (7488 * k * e ^ 3 * f) :=
      calc (k * f ^ 2) * 3 ^ (f - 2) = k * f ^ 2 * 3 ^ (f - 2) := by ring
        _ < 7488 * Kb k e f := g4
        _ ≤ 7488 * (k ^ 2 * e ^ 3 * f ^ 3) := Nat.mul_le_mul_left _ hKb3
        _ = (k * f ^ 2) * (7488 * k * e ^ 3 * f) := by ring
    exact Nat.lt_of_mul_lt_mul_left this
  have he25 : e ≤ 25 := by
    by_contra hc
    have h1 := lin3 (C := 52 * 137 * 91 ^ 3) (D := 1) (x0 := 26) (by norm_num) (by norm_num) e
      (by omega)
    have h2 : 52 * k * e * f ^ 3 ≤ 52 * 137 * 91 ^ 3 * e := by
      calc 52 * k * e * f ^ 3 ≤ 52 * 137 * e * 91 ^ 3 :=
            Nat.mul_le_mul (Nat.mul_le_mul_right _ (Nat.mul_le_mul_left _ hk137))
              (Nat.pow_le_pow_left hf91 3)
        _ = 52 * 137 * 91 ^ 3 * e := by ring
    omega
  have hf26 : f ≤ 26 := by
    by_contra hc
    have h1 := lin3 (C := 7488 * 137 * 25 ^ 3) (D := 1) (x0 := 27) (by norm_num)
      (by norm_num) f (by omega)
    have h2 : 7488 * k * e ^ 3 * f ≤ 7488 * 137 * 25 ^ 3 * f :=
      Nat.mul_le_mul_right _ (Nat.mul_le_mul (Nat.mul_le_mul_left _ hk137)
        (Nat.pow_le_pow_left he25 3))
    omega
  have he21 : e ≤ 21 := by
    by_contra hc
    have h1 := lin3 (C := 52 * 137 * 26 ^ 3) (D := 1) (x0 := 22) (by norm_num) (by norm_num) e
      (by omega)
    have h2 : 52 * k * e * f ^ 3 ≤ 52 * 137 * 26 ^ 3 * e := by
      calc 52 * k * e * f ^ 3 ≤ 52 * 137 * e * 26 ^ 3 :=
            Nat.mul_le_mul (Nat.mul_le_mul_right _ (Nat.mul_le_mul_left _ hk137))
              (Nat.pow_le_pow_left hf26 3)
        _ = 52 * 137 * 26 ^ 3 * e := by ring
    omega
  have hf25 : f ≤ 25 := by
    by_contra hc
    have h1 := lin3 (C := 7488 * 137 * 21 ^ 3) (D := 1) (x0 := 26) (by norm_num)
      (by norm_num) f (by omega)
    have h2 : 7488 * k * e ^ 3 * f ≤ 7488 * 137 * 21 ^ 3 * f :=
      Nat.mul_le_mul_right _ (Nat.mul_le_mul (Nat.mul_le_mul_left _ hk137)
        (Nat.pow_le_pow_left he21 3))
    omega
  -- kernel box
  have hc := box_all (k := k) (e := e) (f := f) (by omega) (by omega) (by omega)
  have g5' : e < 3 ∨ k ^ 3 * e ^ 6 * 2 ^ (k - 1) < 35152 * Kb k e f ^ 3 := by
    rcases lt_or_ge e 3 with h1 | h1
    · exact Or.inl h1
    · exact Or.inr (g5 h1)
  have g6' : f < 3 ∨ k ^ 3 * f ^ 6 * 2 ^ (k - 1) < 16 * 1872 ^ 3 * Kb k e f ^ 3 := by
    rcases lt_or_ge f 3 with h1 | h1
    · exact Or.inl h1
    · exact Or.inr (g6 h1)
  have hg : guard k e f = true := by
    unfold guard
    exact decide_eq_true ⟨hk, he, hf, hef, g1, g2, g3, g4, g5', g6'⟩
  unfold tripOk at hc
  rw [hg] at hc
  simp only [Bool.not_true, Bool.false_or] at hc
  split_ifs at hc
  · exact cellP_sound (loopP_sound hc (by omega) hP3 hLP hUP hl hS1 hS2) (by omega) hQ3 hl hkQ
      hN1 h.rel hN
  · exact cellQ_sound (loopQ_sound hc (by omega) hQ3 hLQ hUQ hN1 hS1 hS3) (by omega) hP3 hl hN1
      h.rel hN

end R106.F6B3bi
