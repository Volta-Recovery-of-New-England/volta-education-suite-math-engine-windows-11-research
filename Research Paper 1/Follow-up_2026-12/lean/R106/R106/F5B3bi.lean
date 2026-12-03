import R106.F5B3a

/-!
# F5 case B3b(i) (follow-up, 2026-12-02)

`k, e, f ≥ 2`, `e ≠ f`, `Q/f ≤ P/e`, `2/k < Q/f` and `2^k` is not the smallest member. So
`R_max = R_P`, `R_med = R_Q`.

* The relation gives `P^e, Q^f < 2^(k+1)` (parity excludes `P^e = 2^k`, `Q^f = 2^k`).
* (N1): `115·P·f ≤ 589·Q·e`.
* (N2−) at `2^k`: `115·k·2^(k−1)·e² ≤ 704·Kb·P²` and `115³·k·2^(k−1)·f² ≤ 704·589²·Kb·Q²`.
* Hence `P^(e−2)`, `Q^(f−2)` bounds and (cubing) a bound `2^(k−1) ≤ poly(k)`, giving `k ≤ 124`,
  then `e ≤ 20`, `f ≤ 23`.
* The kernel box: per `(k, e, f)`, the shorter of the two intervals
  `P ∈ [loP, hiP]`, `Q ∈ [loQ, hiQ]` (certified by exact integer checks) is scanned, the other prime
  is solved from the relation, each candidate is pruned by the (N1)/labelling window, and the
  survivors are checked with `necB`.
-/

namespace R106.F5B3bi
open R106.ClosedF2 R106.Unique R106.F5Glue R106.F5Sym R106.F5Base R106.F5Top R106.F5Split
open R106.F5Kit

/-! ## Integer roots (untrusted Newton iteration, certified by a bracket) -/

def nwt (M e : ℕ) : ℕ → ℕ → ℕ
  | 0, x => x
  | fuel + 1, x =>
    let y := ((e - 1) * x + M / x ^ (e - 1)) / e
    if y < x then nwt M e fuel y else x

def rt (M e : ℕ) : ℕ := nwt M e 64 (2 ^ (Nat.log2 M / e + 1))

def rok (M e : ℕ) (g : ℕ → Bool) : Bool :=
  if rt M e ^ e = M then g (rt M e) else decide (rt M e ^ e < M ∧ M < (rt M e + 1) ^ e)

lemma rok_sound (M e : ℕ) (g : ℕ → Bool) (h : rok M e g = true) (p : ℕ) (hp : p ^ e = M)
    (he : 0 < e) : g p = true := by
  unfold rok at h
  split_ifs at h with hk
  · have : p = rt M e := Nat.pow_left_injective (by omega) (hp.trans hk.symm)
    rw [this]; exact h
  · simp only [decide_eq_true_eq] at h
    exfalso
    rcases lt_or_ge p (rt M e + 1) with h1 | h1
    · have := Nat.pow_le_pow_left (show p ≤ rt M e by omega) e
      omega
    · have := Nat.pow_le_pow_left h1 e
      omega

/-! ## Cells -/

/-- Loop over `P`: solve `Q` from the relation. -/
def cellP (k e f P : ℕ) : Bool :=
  [2 ^ k + P ^ e, P ^ e - 2 ^ k, 2 ^ k - P ^ e].all fun M =>
    !(decide ((115 * P * f) ^ f ≤ (589 * e) ^ f * M ∧ M * e ^ f ≤ (P * f) ^ f)) ||
    rok M f fun Q =>
      !(decide (3 ≤ Q ∧ Q * e ≤ P * f ∧ 2 * f < k * Q ∧ 115 * P * f ≤ 589 * Q * e)) ||
      !(necB k P e Q f)

/-- Loop over `Q`: solve `P` from the relation. -/
def cellQ (k e f Q : ℕ) : Bool :=
  [Q ^ f - 2 ^ k, 2 ^ k + Q ^ f, 2 ^ k - Q ^ f].all fun M =>
    !(decide ((Q * e) ^ e ≤ M * f ^ e ∧ 115 ^ e * f ^ e * M ≤ (589 * Q * e) ^ e)) ||
    rok M e fun P =>
      !(decide (3 ≤ P ∧ Q * e ≤ P * f ∧ 115 * P * f ≤ 589 * Q * e)) || !(necB k P e Q f)

def loopP (k e f lo hi : ℕ) : Bool :=
  decide ((lo ≤ 3 ∨ (lo - 1) ^ 2 * (704 * Kb k e f) < 115 * (k * 2 ^ (k - 1)) * e ^ 2) ∧
    2 ^ (k + 1) ≤ (hi + 1) ^ e) &&
  (List.range (hi + 1 - lo)).all fun i => cellP k e f (lo + i)

def loopQ (k e f lo hi : ℕ) : Bool :=
  decide ((lo ≤ 3 ∨ (lo - 1) ^ 2 * (244232384 * Kb k e f) <
      1520875 * (k * 2 ^ (k - 1)) * f ^ 2) ∧ 2 ^ (k + 1) ≤ (hi + 1) ^ f) &&
  (List.range (hi + 1 - lo)).all fun i => cellQ k e f (lo + i)

/-- Untrusted: least `x` with `A ≤ x²·B`. -/
def lor (A B : ℕ) : ℕ := if rt (A / B) 2 * rt (A / B) 2 * B < A then rt (A / B) 2 + 1 else rt (A / B) 2

def loP (k e f : ℕ) : ℕ := max 3 (lor (115 * (k * 2 ^ (k - 1)) * e ^ 2) (704 * Kb k e f))
def hiP (k e f : ℕ) : ℕ := rt (2 ^ (k + 1) - 1) e
def loQ (k e f : ℕ) : ℕ :=
  max 3 (lor (1520875 * (k * 2 ^ (k - 1)) * f ^ 2) (244232384 * Kb k e f))
def hiQ (k e f : ℕ) : ℕ := rt (2 ^ (k + 1) - 1) f

def guard (k e f : ℕ) : Bool :=
  decide (2 ≤ k ∧ 2 ≤ e ∧ 2 ≤ f ∧ e ≠ f ∧ 3 ^ e < 2 ^ (k + 1) ∧ 3 ^ f < 2 ^ (k + 1) ∧
    115 * k * e ^ 2 * 3 ^ (e - 2) < 2816 * Kb k e f ∧
    1520875 * k * f ^ 2 * 3 ^ (f - 2) < 976929536 * Kb k e f ∧
    (e < 3 ∨ 1520875 * k ^ 3 * e ^ 6 * 2 ^ (k - 1) < 16 * 704 ^ 3 * Kb k e f ^ 3) ∧
    (f < 3 ∨ 115 ^ 9 * k ^ 3 * f ^ 6 * 2 ^ (k - 1) < 16 * 244232384 ^ 3 * Kb k e f ^ 3))

def tripOk (k e f : ℕ) : Bool :=
  !(guard k e f) ||
  (if hiP k e f + 1 - loP k e f ≤ hiQ k e f + 1 - loQ k e f then
    loopP k e f (loP k e f) (hiP k e f) else loopQ k e f (loQ k e f) (hiQ k e f))

def boxR (a n : ℕ) : Bool :=
  (List.range n).all fun i => (List.range 21).all fun e => (List.range 24).all fun f =>
    tripOk (a + i) e f

set_option maxRecDepth 100000 in
theorem box1 : boxR 0 38 = true := by decide +kernel
set_option maxRecDepth 100000 in
theorem box2 : boxR 38 4 = true := by decide +kernel
set_option maxRecDepth 100000 in
theorem box3 : boxR 42 3 = true := by decide +kernel
set_option maxRecDepth 100000 in
theorem box4 : boxR 45 3 = true := by decide +kernel
set_option maxRecDepth 100000 in
theorem box5 : boxR 48 77 = true := by decide +kernel

lemma boxR_sound {a n : ℕ} (h : boxR a n = true) {k e f : ℕ} (h1 : a ≤ k) (h2 : k < a + n)
    (he : e < 21) (hf : f < 24) : tripOk k e f = true := by
  unfold boxR at h
  simp only [List.all_eq_true, List.mem_range] at h
  have := h (k - a) (by omega) e he f hf
  rwa [show a + (k - a) = k by omega] at this

lemma box_all {k e f : ℕ} (hk : k < 125) (he : e < 21) (hf : f < 24) : tripOk k e f = true := by
  by_cases c1 : k < 38
  · exact boxR_sound box1 (by omega) (by omega) he hf
  by_cases c2 : k < 42
  · exact boxR_sound box2 (by omega) (by omega) he hf
  by_cases c3 : k < 45
  · exact boxR_sound box3 (by omega) (by omega) he hf
  by_cases c4 : k < 48
  · exact boxR_sound box4 (by omega) (by omega) he hf
  · exact boxR_sound box5 (by omega) (by omega) he hf

/-! ## Soundness of cells and loops -/

lemma cellP_sound {k e f P Q : ℕ} (hc : cellP k e f P = true) (he : 0 < e) (hf : 0 < f)
    (hQ3 : 3 ≤ Q) (hl : Q * e ≤ P * f) (hkQ : 2 * f < k * Q) (hN1 : 115 * P * f ≤ 589 * Q * e)
    (rel : 2 ^ k + P ^ e = Q ^ f ∨ 2 ^ k + Q ^ f = P ^ e ∨ P ^ e + Q ^ f = 2 ^ k) :
    ¬ Nec 2 P Q k e f := by
  unfold cellP at hc
  simp only [List.all_cons, List.all_nil, Bool.and_true, Bool.and_eq_true] at hc
  obtain ⟨c1, c2, c3⟩ := hc
  have key : ∀ M, (!(decide ((115 * P * f) ^ f ≤ (589 * e) ^ f * M ∧ M * e ^ f ≤ (P * f) ^ f)) ||
      rok M f fun Q =>
        !(decide (3 ≤ Q ∧ Q * e ≤ P * f ∧ 2 * f < k * Q ∧ 115 * P * f ≤ 589 * Q * e)) ||
        !(necB k P e Q f)) = true → Q ^ f = M → ¬ Nec 2 P Q k e f := by
    intro M hr hM
    have g1 : (115 * P * f) ^ f ≤ (589 * e) ^ f * M := by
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
    exact necB_false this
  rcases rel with r | r | r
  · exact key _ c1 r.symm
  · exact key _ c2 (by omega)
  · exact key _ c3 (by omega)

lemma cellQ_sound {k e f P Q : ℕ} (hc : cellQ k e f Q = true) (he : 0 < e)
    (hP3 : 3 ≤ P) (hl : Q * e ≤ P * f) (hN1 : 115 * P * f ≤ 589 * Q * e)
    (rel : 2 ^ k + P ^ e = Q ^ f ∨ 2 ^ k + Q ^ f = P ^ e ∨ P ^ e + Q ^ f = 2 ^ k) :
    ¬ Nec 2 P Q k e f := by
  unfold cellQ at hc
  simp only [List.all_cons, List.all_nil, Bool.and_true, Bool.and_eq_true] at hc
  obtain ⟨c1, c2, c3⟩ := hc
  have key : ∀ M, (!(decide ((Q * e) ^ e ≤ M * f ^ e ∧ 115 ^ e * f ^ e * M ≤ (589 * Q * e) ^ e)) ||
      rok M e fun P =>
        !(decide (3 ≤ P ∧ Q * e ≤ P * f ∧ 115 * P * f ≤ 589 * Q * e)) ||
        !(necB k P e Q f)) = true → P ^ e = M → ¬ Nec 2 P Q k e f := by
    intro M hr hM
    have g1 : (Q * e) ^ e ≤ M * f ^ e := by
      rw [← hM, ← mul_pow]
      exact Nat.pow_le_pow_left hl e
    have g2 : 115 ^ e * f ^ e * M ≤ (589 * Q * e) ^ e := by
      rw [← hM, ← mul_pow, ← mul_pow]
      exact Nat.pow_le_pow_left (by linarith) e
    rw [decide_eq_true ⟨g1, g2⟩] at hr
    simp only [Bool.not_true, Bool.false_or] at hr
    have := rok_sound M e _ hr P hM he
    rw [decide_eq_true ⟨hP3, hl, hN1⟩] at this
    simp only [Bool.not_true, Bool.false_or, Bool.not_eq_true'] at this
    exact necB_false this
  rcases rel with r | r | r
  · exact key _ c1 (by omega)
  · exact key _ c2 r.symm
  · exact key _ c3 (by omega)

lemma loopP_sound {k e f lo hi P : ℕ} (h : loopP k e f lo hi = true) (hP3 : 3 ≤ P)
    (hL : 115 * (k * 2 ^ (k - 1)) * e ^ 2 ≤ 704 * Kb k e f * P ^ 2) (hU : P ^ e < 2 ^ (k + 1)) :
    cellP k e f P = true := by
  unfold loopP at h
  rw [Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨c1, c2⟩, hall⟩ := h
  have hlo : lo ≤ P := by
    rcases c1 with c1 | c1
    · omega
    · by_contra hc
      have : P ^ 2 ≤ (lo - 1) ^ 2 := Nat.pow_le_pow_left (by omega) 2
      have : P ^ 2 * (704 * Kb k e f) ≤ (lo - 1) ^ 2 * (704 * Kb k e f) :=
        Nat.mul_le_mul_right _ this
      have : 704 * Kb k e f * P ^ 2 = P ^ 2 * (704 * Kb k e f) := by ring
      omega
  have hhi : P ≤ hi := by
    by_contra hc
    have : (hi + 1) ^ e ≤ P ^ e := Nat.pow_le_pow_left (by omega) e
    omega
  simp only [List.all_eq_true, List.mem_range] at hall
  have := hall (P - lo) (by omega)
  rwa [show lo + (P - lo) = P by omega] at this

lemma loopQ_sound {k e f lo hi Q : ℕ} (h : loopQ k e f lo hi = true) (hQ3 : 3 ≤ Q)
    (hL : 1520875 * (k * 2 ^ (k - 1)) * f ^ 2 ≤ 244232384 * Kb k e f * Q ^ 2)
    (hU : Q ^ f < 2 ^ (k + 1)) : cellQ k e f Q = true := by
  unfold loopQ at h
  rw [Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨c1, c2⟩, hall⟩ := h
  have hlo : lo ≤ Q := by
    rcases c1 with c1 | c1
    · omega
    · by_contra hc
      have : Q ^ 2 ≤ (lo - 1) ^ 2 := Nat.pow_le_pow_left (by omega) 2
      have : Q ^ 2 * (244232384 * Kb k e f) ≤ (lo - 1) ^ 2 * (244232384 * Kb k e f) :=
        Nat.mul_le_mul_right _ this
      have : 244232384 * Kb k e f * Q ^ 2 = Q ^ 2 * (244232384 * Kb k e f) := by ring
      omega
  have hhi : Q ≤ hi := by
    by_contra hc
    have : (hi + 1) ^ f ≤ Q ^ f := Nat.pow_le_pow_left (by omega) f
    omega
  simp only [List.all_eq_true, List.mem_range] at hall
  have := hall (Q - lo) (by omega)
  rwa [show lo + (Q - lo) = Q by omega] at this

/-! ## Growth lemmas -/

lemma succ_ratio {m : ℕ} (hm : 125 ≤ m) :
    (m + 1) ^ 3 * (2 * (m + 1) + 1) ^ 12 ≤ 2 * (m ^ 3 * (2 * m + 1) ^ 12) := by
  have h1 : (125 * (m + 1)) ^ 3 * (251 * (2 * (m + 1) + 1)) ^ 12 ≤
      (126 * m) ^ 3 * (253 * (2 * m + 1)) ^ 12 :=
    Nat.mul_le_mul (Nat.pow_le_pow_left (by omega) 3) (Nat.pow_le_pow_left (by omega) 12)
  rw [mul_pow, mul_pow, mul_pow, mul_pow] at h1
  generalize (m + 1) ^ 3 = A at h1 ⊢
  generalize (2 * (m + 1) + 1) ^ 12 = B at h1 ⊢
  generalize m ^ 3 = C at h1 ⊢
  generalize (2 * m + 1) ^ 12 = D at h1 ⊢
  have hc : (126 : ℕ) ^ 3 * 253 ^ 12 ≤ 2 * (125 ^ 3 * 251 ^ 12) := by norm_num
  have h2 : (125 ^ 3 * 251 ^ 12) * (A * B) ≤ (125 ^ 3 * 251 ^ 12) * (2 * (C * D)) := by
    calc (125 ^ 3 * 251 ^ 12) * (A * B) = 125 ^ 3 * A * (251 ^ 12 * B) := by ring
      _ ≤ 126 ^ 3 * C * (253 ^ 12 * D) := h1
      _ = (126 ^ 3 * 253 ^ 12) * (C * D) := by ring
      _ ≤ (2 * (125 ^ 3 * 251 ^ 12)) * (C * D) := Nat.mul_le_mul_right _ hc
      _ = (125 ^ 3 * 251 ^ 12) * (2 * (C * D)) := by ring
  exact Nat.le_of_mul_le_mul_left h2 (by norm_num)

lemma growthK : ∀ n, 16 * 244232384 ^ 3 * ((n + 125) ^ 3 * (2 * (n + 125) + 1) ^ 12) ≤
    115 ^ 9 * 3 ^ 12 * 2 ^ (n + 124) := by
  intro n
  induction n with
  | zero => norm_num
  | succ n ih =>
    have hm := succ_ratio (m := n + 125) (by omega)
    rw [show n + 1 + 125 = (n + 125) + 1 by ring, show n + 1 + 124 = (n + 124) + 1 by ring]
    calc 16 * 244232384 ^ 3 * ((n + 125 + 1) ^ 3 * (2 * (n + 125 + 1) + 1) ^ 12)
        ≤ 16 * 244232384 ^ 3 * (2 * ((n + 125) ^ 3 * (2 * (n + 125) + 1) ^ 12)) :=
          Nat.mul_le_mul_left _ hm
      _ = 2 * (16 * 244232384 ^ 3 * ((n + 125) ^ 3 * (2 * (n + 125) + 1) ^ 12)) := by ring
      _ ≤ 2 * (115 ^ 9 * 3 ^ 12 * 2 ^ (n + 124)) := Nat.mul_le_mul_left _ ih
      _ = 115 ^ 9 * 3 ^ 12 * 2 ^ (n + 124 + 1) := by ring

lemma k_le {k : ℕ} (h : 115 ^ 9 * 3 ^ 12 * 2 ^ (k - 1) < 16 * 244232384 ^ 3 * (k ^ 3 * (2 * k + 1) ^ 12)) :
    k ≤ 124 := by
  by_contra hc
  push Not at hc
  have := growthK (k - 125)
  rw [show k - 125 + 125 = k by omega, show k - 125 + 124 = k - 1 by omega] at this
  omega

lemma lin3 {C D x0 : ℕ} (h0 : C * x0 ≤ D * 3 ^ (x0 - 2)) (hx0 : 2 ≤ x0) :
    ∀ x, x0 ≤ x → C * x ≤ D * 3 ^ (x - 2) := by
  intro x hx
  induction x, hx using Nat.le_induction with
  | base => exact h0
  | succ x hx ih =>
    rw [show x + 1 - 2 = (x - 2) + 1 by omega, pow_succ]
    have : C * (x + 1) ≤ 2 * (C * x) := by nlinarith
    calc C * (x + 1) ≤ 2 * (C * x) := this
      _ ≤ 2 * (D * 3 ^ (x - 2)) := Nat.mul_le_mul_left _ ih
      _ ≤ D * (3 ^ (x - 2) * 3) := by nlinarith [Nat.zero_le (D * 3 ^ (x - 2))]

/-- `3^e < 2^(k+1)` gives `3e ≤ 2k + 1`. -/
lemma three_mul_le {e k : ℕ} (h : 3 ^ e < 2 ^ (k + 1)) : 3 * e ≤ 2 * k + 1 := by
  have h1 : 2 ^ (3 * e) ≤ 3 ^ (2 * e) := by
    rw [pow_mul, pow_mul]; exact Nat.pow_le_pow_left (by norm_num) e
  have h2 : 3 ^ (2 * e) < 2 ^ (2 * (k + 1)) := by
    rw [mul_comm 2 e, mul_comm 2 (k + 1), pow_mul, pow_mul]
    exact Nat.pow_lt_pow_left h (by norm_num)
  have := (Nat.pow_lt_pow_iff_right (by norm_num : 1 < 2)).mp (h1.trans_lt h2)
  omega

/-! ## The case -/

theorem b3bi : B3bi := by
  intro k P e Q f h hk he hf hef hl hkQ hns hN
  obtain ⟨RF, hK1, hKb⟩ := cforms h hN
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
  have hN1 : 115 * P * f ≤ 589 * Q * e := by
    have h1 : 115 * Rr P e * (e * f) ≤ 589 * Rr Q f * (e * f) :=
      mul_le_mul_of_nonneg_right n1 (by positivity)
    have : (115 * P * f : ℝ) ≤ 589 * Q * e := by
      rw [← hxe, ← hyf]; nlinarith
    exact_mod_cast this
  -- (N2−) at `2^k`
  have hKR : (Kc 2 P Q k e f : ℝ) ≤ (Kb k e f : ℝ) := by exact_mod_cast hKb
  have hA : 115 * (Am 2 k : ℝ) ≤ 704 * (Kb k e f : ℝ) * Rr P e ^ 2 := by
    have t1 : (Kc 2 P Q k e f : ℝ) * (Rr P e * (Rr P e + Rr Q f)) ≤
        (Kb k e f : ℝ) * (Rr P e * (2 * Rr P e)) :=
      mul_le_mul hKR (by nlinarith) (by positivity) (by positivity)
    calc 115 * (Am 2 k : ℝ) ≤ 352 * (Kc 2 P Q k e f : ℝ) * Rr P e * (Rr P e + Rr Q f) := np
      _ = 352 * ((Kc 2 P Q k e f : ℝ) * (Rr P e * (Rr P e + Rr Q f))) := by ring
      _ ≤ 352 * ((Kb k e f : ℝ) * (Rr P e * (2 * Rr P e))) := by linarith
      _ = 704 * (Kb k e f : ℝ) * Rr P e ^ 2 := by ring
  have hLPR : 115 * (Am 2 k : ℝ) * (e : ℝ) ^ 2 ≤ 704 * (Kb k e f : ℝ) * (P : ℝ) ^ 2 := by
    rw [← hxe]
    calc 115 * (Am 2 k : ℝ) * (e : ℝ) ^ 2 ≤ 704 * (Kb k e f : ℝ) * Rr P e ^ 2 * (e : ℝ) ^ 2 :=
          mul_le_mul_of_nonneg_right hA (by positivity)
      _ = 704 * (Kb k e f : ℝ) * (Rr P e * e) ^ 2 := by ring
  have hLQR : 1520875 * (Am 2 k : ℝ) * (f : ℝ) ^ 2 ≤
      244232384 * (Kb k e f : ℝ) * (Q : ℝ) ^ 2 := by
    have hsq : (115 * Rr P e * f) ^ 2 ≤ (589 * Rr Q f * f) ^ 2 :=
      pow_le_pow_left₀ (by positivity) (mul_le_mul_of_nonneg_right n1 hf0) 2
    rw [← hyf]
    calc 1520875 * (Am 2 k : ℝ) * (f : ℝ) ^ 2
        = (115 * (Am 2 k : ℝ)) * (115 ^ 2 * (f : ℝ) ^ 2) := by ring
      _ ≤ (704 * (Kb k e f : ℝ) * Rr P e ^ 2) * (115 ^ 2 * (f : ℝ) ^ 2) :=
          mul_le_mul_of_nonneg_right hA (by positivity)
      _ = 704 * (Kb k e f : ℝ) * (115 * Rr P e * f) ^ 2 := by ring
      _ ≤ 704 * (Kb k e f : ℝ) * (589 * Rr Q f * f) ^ 2 :=
          mul_le_mul_of_nonneg_left hsq (by positivity)
      _ = 244232384 * (Kb k e f : ℝ) * (Rr Q f * f) ^ 2 := by ring
  have hLP : 115 * (k * 2 ^ (k - 1)) * e ^ 2 ≤ 704 * Kb k e f * P ^ 2 := by
    unfold Am at hLPR; exact_mod_cast hLPR
  have hLQ : 1520875 * (k * 2 ^ (k - 1)) * f ^ 2 ≤ 244232384 * Kb k e f * Q ^ 2 := by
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
  have hK0 : 0 < Kb k e f := by omega
  have ha0 : 0 < 2 ^ (k - 1) := by positivity
  -- guard facts
  have g1 : 3 ^ e < 2 ^ (k + 1) := lt_of_le_of_lt (Nat.pow_le_pow_left hP3 e) hUP
  have g2 : 3 ^ f < 2 ^ (k + 1) := lt_of_le_of_lt (Nat.pow_le_pow_left hQ3 f) hUQ
  have g3 : 115 * k * e ^ 2 * 3 ^ (e - 2) < 2816 * Kb k e f := by
    have hPe : P ^ e = P ^ 2 * P ^ (e - 2) := by rw [← pow_add]; congr 1; omega
    have : 2 ^ (k - 1) * (115 * k * e ^ 2 * P ^ (e - 2)) < 2 ^ (k - 1) * (2816 * Kb k e f) :=
      calc 2 ^ (k - 1) * (115 * k * e ^ 2 * P ^ (e - 2))
          = P ^ (e - 2) * (115 * (k * 2 ^ (k - 1)) * e ^ 2) := by ring
        _ ≤ P ^ (e - 2) * (704 * Kb k e f * P ^ 2) := Nat.mul_le_mul_left _ hLP
        _ = 704 * Kb k e f * P ^ e := by rw [hPe]; ring
        _ < 704 * Kb k e f * 2 ^ (k + 1) := Nat.mul_lt_mul_of_pos_left hUP (by positivity)
        _ = 2 ^ (k - 1) * (2816 * Kb k e f) := by rw [h2k1, h2k]; ring
    exact lt_of_le_of_lt (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hP3 _))
      (Nat.lt_of_mul_lt_mul_left this)
  have g4 : 1520875 * k * f ^ 2 * 3 ^ (f - 2) < 976929536 * Kb k e f := by
    have hQf : Q ^ f = Q ^ 2 * Q ^ (f - 2) := by rw [← pow_add]; congr 1; omega
    have : 2 ^ (k - 1) * (1520875 * k * f ^ 2 * Q ^ (f - 2)) <
        2 ^ (k - 1) * (976929536 * Kb k e f) :=
      calc 2 ^ (k - 1) * (1520875 * k * f ^ 2 * Q ^ (f - 2))
          = Q ^ (f - 2) * (1520875 * (k * 2 ^ (k - 1)) * f ^ 2) := by ring
        _ ≤ Q ^ (f - 2) * (244232384 * Kb k e f * Q ^ 2) := Nat.mul_le_mul_left _ hLQ
        _ = 244232384 * Kb k e f * Q ^ f := by rw [hQf]; ring
        _ < 244232384 * Kb k e f * 2 ^ (k + 1) := Nat.mul_lt_mul_of_pos_left hUQ (by positivity)
        _ = 2 ^ (k - 1) * (976929536 * Kb k e f) := by rw [h2k1, h2k]; ring
    exact lt_of_le_of_lt (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hQ3 _))
      (Nat.lt_of_mul_lt_mul_left this)
  have g5 : 3 ≤ e → 1520875 * k ^ 3 * e ^ 6 * 2 ^ (k - 1) < 16 * 704 ^ 3 * Kb k e f ^ 3 := by
    intro he3
    have hP6 : P ^ 6 < 16 * (2 ^ (k - 1)) ^ 2 := by
      have h1 : P ^ 3 ≤ P ^ e := Nat.pow_le_pow_right (by omega) he3
      have h2 : (P ^ e) ^ 2 < (2 ^ (k + 1)) ^ 2 := Nat.pow_lt_pow_left hUP (by norm_num)
      have h3 : (P ^ 3) ^ 2 ≤ (P ^ e) ^ 2 := Nat.pow_le_pow_left h1 2
      calc P ^ 6 = (P ^ 3) ^ 2 := by ring
        _ < (2 ^ (k + 1)) ^ 2 := lt_of_le_of_lt h3 h2
        _ = 16 * (2 ^ (k - 1)) ^ 2 := by rw [h2k1, h2k]; ring
    have hc : (115 * (k * 2 ^ (k - 1)) * e ^ 2) ^ 3 ≤ (704 * Kb k e f * P ^ 2) ^ 3 :=
      Nat.pow_le_pow_left hLP 3
    have : (2 ^ (k - 1)) ^ 2 * (1520875 * k ^ 3 * e ^ 6 * 2 ^ (k - 1)) <
        (2 ^ (k - 1)) ^ 2 * (16 * 704 ^ 3 * Kb k e f ^ 3) :=
      calc (2 ^ (k - 1)) ^ 2 * (1520875 * k ^ 3 * e ^ 6 * 2 ^ (k - 1))
          = (115 * (k * 2 ^ (k - 1)) * e ^ 2) ^ 3 := by ring
        _ ≤ (704 * Kb k e f * P ^ 2) ^ 3 := hc
        _ = 704 ^ 3 * Kb k e f ^ 3 * P ^ 6 := by ring
        _ < 704 ^ 3 * Kb k e f ^ 3 * (16 * (2 ^ (k - 1)) ^ 2) :=
          Nat.mul_lt_mul_of_pos_left hP6 (by positivity)
        _ = (2 ^ (k - 1)) ^ 2 * (16 * 704 ^ 3 * Kb k e f ^ 3) := by ring
    exact Nat.lt_of_mul_lt_mul_left this
  have g6 : 3 ≤ f →
      115 ^ 9 * k ^ 3 * f ^ 6 * 2 ^ (k - 1) < 16 * 244232384 ^ 3 * Kb k e f ^ 3 := by
    intro hf3
    have hQ6 : Q ^ 6 < 16 * (2 ^ (k - 1)) ^ 2 := by
      have h1 : Q ^ 3 ≤ Q ^ f := Nat.pow_le_pow_right (by omega) hf3
      have h2 : (Q ^ f) ^ 2 < (2 ^ (k + 1)) ^ 2 := Nat.pow_lt_pow_left hUQ (by norm_num)
      have h3 : (Q ^ 3) ^ 2 ≤ (Q ^ f) ^ 2 := Nat.pow_le_pow_left h1 2
      calc Q ^ 6 = (Q ^ 3) ^ 2 := by ring
        _ < (2 ^ (k + 1)) ^ 2 := lt_of_le_of_lt h3 h2
        _ = 16 * (2 ^ (k - 1)) ^ 2 := by rw [h2k1, h2k]; ring
    have hc : (1520875 * (k * 2 ^ (k - 1)) * f ^ 2) ^ 3 ≤
        (244232384 * Kb k e f * Q ^ 2) ^ 3 := Nat.pow_le_pow_left hLQ 3
    have : (2 ^ (k - 1)) ^ 2 * (115 ^ 9 * k ^ 3 * f ^ 6 * 2 ^ (k - 1)) <
        (2 ^ (k - 1)) ^ 2 * (16 * 244232384 ^ 3 * Kb k e f ^ 3) :=
      calc (2 ^ (k - 1)) ^ 2 * (115 ^ 9 * k ^ 3 * f ^ 6 * 2 ^ (k - 1))
          = (1520875 * (k * 2 ^ (k - 1)) * f ^ 2) ^ 3 := by ring
        _ ≤ (244232384 * Kb k e f * Q ^ 2) ^ 3 := hc
        _ = 244232384 ^ 3 * Kb k e f ^ 3 * Q ^ 6 := by ring
        _ < 244232384 ^ 3 * Kb k e f ^ 3 * (16 * (2 ^ (k - 1)) ^ 2) :=
          Nat.mul_lt_mul_of_pos_left hQ6 (by positivity)
        _ = (2 ^ (k - 1)) ^ 2 * (16 * 244232384 ^ 3 * Kb k e f ^ 3) := by ring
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
  have hk124 : k ≤ 124 := by
    apply k_le
    rcases (show 3 ≤ e ∨ 3 ≤ f by omega) with he3 | hf3
    · have : (k ^ 3 * e ^ 6) * (1520875 * 2 ^ (k - 1)) <
          (k ^ 3 * e ^ 6) * (16 * 704 ^ 3 * (k ^ 3 * e ^ 3 * f ^ 9)) :=
        calc (k ^ 3 * e ^ 6) * (1520875 * 2 ^ (k - 1))
            = 1520875 * k ^ 3 * e ^ 6 * 2 ^ (k - 1) := by ring
          _ < 16 * 704 ^ 3 * Kb k e f ^ 3 := g5 he3
          _ ≤ 16 * 704 ^ 3 * (k ^ 2 * e ^ 3 * f ^ 3) ^ 3 := Nat.mul_le_mul_left _ hKb33
          _ = (k ^ 3 * e ^ 6) * (16 * 704 ^ 3 * (k ^ 3 * e ^ 3 * f ^ 9)) := by ring
      have h' := Nat.lt_of_mul_lt_mul_left this
      calc 115 ^ 9 * 3 ^ 12 * 2 ^ (k - 1) = 115 ^ 6 * 3 ^ 12 * (1520875 * 2 ^ (k - 1)) := by
            ring
        _ < 115 ^ 6 * 3 ^ 12 * (16 * 704 ^ 3 * (k ^ 3 * e ^ 3 * f ^ 9)) :=
          Nat.mul_lt_mul_of_pos_left h' (by positivity)
        _ ≤ 589 ^ 6 * 3 ^ 12 * (16 * 704 ^ 3 * (k ^ 3 * e ^ 3 * f ^ 9)) :=
          Nat.mul_le_mul_right _ (Nat.mul_le_mul_right _ (by norm_num))
        _ = 16 * 244232384 ^ 3 * (k ^ 3 * (3 ^ 12 * (e ^ 3 * f ^ 9))) := by ring
        _ ≤ 16 * 244232384 ^ 3 * (k ^ 3 * (2 * k + 1) ^ 12) :=
          Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ hpoly')
    · have : (k ^ 3 * f ^ 6) * (115 ^ 9 * 2 ^ (k - 1)) <
          (k ^ 3 * f ^ 6) * (16 * 244232384 ^ 3 * (k ^ 3 * e ^ 9 * f ^ 3)) :=
        calc (k ^ 3 * f ^ 6) * (115 ^ 9 * 2 ^ (k - 1))
            = 115 ^ 9 * k ^ 3 * f ^ 6 * 2 ^ (k - 1) := by ring
          _ < 16 * 244232384 ^ 3 * Kb k e f ^ 3 := g6 hf3
          _ ≤ 16 * 244232384 ^ 3 * (k ^ 2 * e ^ 3 * f ^ 3) ^ 3 := Nat.mul_le_mul_left _ hKb33
          _ = (k ^ 3 * f ^ 6) * (16 * 244232384 ^ 3 * (k ^ 3 * e ^ 9 * f ^ 3)) := by ring
      have h' := Nat.lt_of_mul_lt_mul_left this
      calc 115 ^ 9 * 3 ^ 12 * 2 ^ (k - 1) = 3 ^ 12 * (115 ^ 9 * 2 ^ (k - 1)) := by ring
        _ < 3 ^ 12 * (16 * 244232384 ^ 3 * (k ^ 3 * e ^ 9 * f ^ 3)) :=
          Nat.mul_lt_mul_of_pos_left h' (by positivity)
        _ = 16 * 244232384 ^ 3 * (k ^ 3 * (3 ^ 12 * (e ^ 9 * f ^ 3))) := by ring
        _ ≤ 16 * 244232384 ^ 3 * (k ^ 3 * (2 * k + 1) ^ 12) :=
          Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ hpoly)
  have hf83 : f ≤ 83 := by omega
  have ecore : 115 * 3 ^ (e - 2) < 2816 * k * e * f ^ 3 := by
    have : (k * e ^ 2) * (115 * 3 ^ (e - 2)) < (k * e ^ 2) * (2816 * k * e * f ^ 3) :=
      calc (k * e ^ 2) * (115 * 3 ^ (e - 2)) = 115 * k * e ^ 2 * 3 ^ (e - 2) := by ring
        _ < 2816 * Kb k e f := g3
        _ ≤ 2816 * (k ^ 2 * e ^ 3 * f ^ 3) := Nat.mul_le_mul_left _ hKb3
        _ = (k * e ^ 2) * (2816 * k * e * f ^ 3) := by ring
    exact Nat.lt_of_mul_lt_mul_left this
  have fcore : 1520875 * 3 ^ (f - 2) < 976929536 * k * e ^ 3 * f := by
    have : (k * f ^ 2) * (1520875 * 3 ^ (f - 2)) < (k * f ^ 2) * (976929536 * k * e ^ 3 * f) :=
      calc (k * f ^ 2) * (1520875 * 3 ^ (f - 2)) = 1520875 * k * f ^ 2 * 3 ^ (f - 2) := by ring
        _ < 976929536 * Kb k e f := g4
        _ ≤ 976929536 * (k ^ 2 * e ^ 3 * f ^ 3) := Nat.mul_le_mul_left _ hKb3
        _ = (k * f ^ 2) * (976929536 * k * e ^ 3 * f) := by ring
    exact Nat.lt_of_mul_lt_mul_left this
  have he24 : e ≤ 24 := by
    by_contra hc
    have h1 := lin3 (C := 2816 * 124 * 83 ^ 3) (D := 115) (x0 := 25) (by norm_num) (by norm_num) e
      (by omega)
    have h2 : 2816 * k * e * f ^ 3 ≤ 2816 * 124 * 83 ^ 3 * e := by
      calc 2816 * k * e * f ^ 3 ≤ 2816 * 124 * e * 83 ^ 3 :=
            Nat.mul_le_mul (Nat.mul_le_mul_right _ (Nat.mul_le_mul_left _ hk124))
              (Nat.pow_le_pow_left hf83 3)
        _ = 2816 * 124 * 83 ^ 3 * e := by ring
    omega
  have hf23 : f ≤ 23 := by
    by_contra hc
    have h1 := lin3 (C := 976929536 * 124 * 24 ^ 3) (D := 1520875) (x0 := 24) (by norm_num)
      (by norm_num) f (by omega)
    have h2 : 976929536 * k * e ^ 3 * f ≤ 976929536 * 124 * 24 ^ 3 * f :=
      Nat.mul_le_mul_right _ (Nat.mul_le_mul (Nat.mul_le_mul_left _ hk124)
        (Nat.pow_le_pow_left he24 3))
    omega
  have he20 : e ≤ 20 := by
    by_contra hc
    have h1 := lin3 (C := 2816 * 124 * 23 ^ 3) (D := 115) (x0 := 21) (by norm_num) (by norm_num) e
      (by omega)
    have h2 : 2816 * k * e * f ^ 3 ≤ 2816 * 124 * 23 ^ 3 * e := by
      calc 2816 * k * e * f ^ 3 ≤ 2816 * 124 * e * 23 ^ 3 :=
            Nat.mul_le_mul (Nat.mul_le_mul_right _ (Nat.mul_le_mul_left _ hk124))
              (Nat.pow_le_pow_left hf23 3)
        _ = 2816 * 124 * 23 ^ 3 * e := by ring
    omega
  -- kernel box
  have hc := box_all (k := k) (e := e) (f := f) (by omega) (by omega) (by omega)
  have g5' : e < 3 ∨ 1520875 * k ^ 3 * e ^ 6 * 2 ^ (k - 1) < 16 * 704 ^ 3 * Kb k e f ^ 3 := by
    rcases lt_or_ge e 3 with h1 | h1
    · exact Or.inl h1
    · exact Or.inr (g5 h1)
  have g6' : f < 3 ∨
      115 ^ 9 * k ^ 3 * f ^ 6 * 2 ^ (k - 1) < 16 * 244232384 ^ 3 * Kb k e f ^ 3 := by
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
  · exact cellP_sound (loopP_sound hc hP3 hLP hUP) (by omega) (by omega) hQ3 hl hkQ hN1 h.rel hN
  · exact cellQ_sound (loopQ_sound hc hQ3 hLQ hUQ) (by omega) hP3 hl hN1 h.rel hN

end R106.F5B3bi
