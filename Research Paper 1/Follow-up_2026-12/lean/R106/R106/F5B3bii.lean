import R106.F5B3a

/-!
# F5 case B3b(ii) (follow-up, 2026-12-02)

`k, e, f ≥ 2`, `e ≠ f`, `Q/f ≤ P/e`, `2/k < Q/f`, and `2^k` is the smallest member, so
`R_max = R_P`, `R_med = R_Q` and the relation is `2^k + P^e = Q^f` or `2^k + Q^f = P^e`.

* (N1) gives `115·P·f ≤ 589·Q·e`; the top two members are within a factor 2, so `e > f` is
  impossible and `(115f)^f · P^(f−e) < 2·(589e)^f` (G2); hence `115 f < 589 e`.
* (N2−) at `P^e` and at `2^k` (with `R_x + R_y ≤ 2 R_P`, `K ≤ Kb`) give
  `115·e³·P^(e−1) ≤ 704·Kb·P²` and `115·k·2^(k−1)·e² ≤ 704·Kb·P²`.
* For `e ≥ 5`, with `Kb ≤ k²e³f³`, two growth arguments give `e ≤ 26` and `k ≤ 71`.
* The kernel box loops over `e ≤ 26`, `f` (`e < f`, `115f < 589e`), odd `P < Bnd e f` (a bound
  certified at run time from G2, or for `e ≥ 5` from the (N2−) bound at `P^e` with every `k ≤ 71`),
  and `k < e·(log₂ P + 1)`; it solves for `Q` from `Q^f = P^e ∓ 2^k` with `rootOk`.
-/

namespace R106.F5B3bii
open R106.ClosedF2 R106.Unique R106.F5Glue R106.F5Sym R106.F5Base R106.F5Top R106.F5Split
open R106.F5Kit R106.Fam1Chk

/-! ## Kernel box -/

/-- One `(e, f, P, k)` cell. -/
def kOk (e f P k : ℕ) : Bool :=
  !(decide (2 ≤ k ∧ 2 ^ k < P ^ e ∧ 115 * k * 2 ^ (k - 1) * e ^ 2 ≤ 704 * Kb k e f * P ^ 2 ∧
      115 * e ^ 3 * P ^ (e - 1) ≤ 704 * Kb k e f * P ^ 2)) ||
  [P ^ e - 2 ^ k, P ^ e + 2 ^ k].all fun M => rootOk M f fun Q =>
    !(decide (3 ≤ Q ∧ Q * e ≤ P * f ∧ 2 * f < k * Q ∧ 115 * P * f ≤ 589 * Q * e)) ||
      !(necB k P e Q f)

def pOk (e f P : ℕ) : Bool :=
  !(decide (3 ≤ P ∧ P % 2 = 1 ∧ (115 * f) ^ f * P ^ (f - e) < 2 * (589 * e) ^ f)) ||
  (List.range (e * (Nat.log2 P + 1))).all fun k => kOk e f P k

def KM (e f : ℕ) : ℕ := (List.range 72).foldl (fun m k => max m (Kb k e f)) 0
def B2 (e f : ℕ) : ℕ := iroot ((2 * (589 * e) ^ f - 1) / (115 * f) ^ f) (f - e) + 1
def B3 (e f : ℕ) : ℕ := iroot (704 * KM e f / (115 * e ^ 3)) (e - 3) + 1
def Bnd (e f : ℕ) : ℕ := if 5 ≤ e then min (B2 e f) (B3 e f) else B2 e f

def bChk (e f : ℕ) : Bool :=
  decide (2 * (589 * e) ^ f ≤ (115 * f) ^ f * Bnd e f ^ (f - e)) ||
  (decide (5 ≤ e) && (List.range 72).all fun k =>
    !(decide (2 ≤ k)) || decide (704 * Kb k e f < 115 * e ^ 3 * Bnd e f ^ (e - 3)))

def pRange (e f lo n : ℕ) : Bool := (List.range' lo n).all fun P => pOk e f P

def pairChk (e f : ℕ) : Bool :=
  !(decide (2 ≤ e ∧ e < f ∧ 115 * f < 589 * e)) || (bChk e f && pRange e f 0 (Bnd e f))

def boxE (e : ℕ) : Bool := (List.range 134).all fun f => pairChk e f

set_option maxRecDepth 100000 in
theorem box3 : boxE 3 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box2 : boxE 2 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box4 : boxE 4 = true := by decide +kernel

def boxHi : Bool := (List.range' 5 22).all fun e => boxE e

set_option maxRecDepth 100000 in
theorem boxHi_ok : boxHi = true := by decide +kernel

/-! ## Growth -/

lemma grow {A b C d n0 : ℕ} (hn0 : 1 ≤ n0) (h0 : C * n0 ^ d < A * b ^ n0)
    (h1 : (n0 + 1) ^ d ≤ b * n0 ^ d) : ∀ n, n0 ≤ n → C * n ^ d < A * b ^ n := by
  have hb : 0 < b := by
    rcases Nat.eq_zero_or_pos b with h | h
    · subst h; have := Nat.one_le_pow d (n0 + 1) (by omega); omega
    · exact h
  intro n hn
  induction n, hn using Nat.le_induction with
  | base => exact h0
  | succ n hn ih =>
    have e1 : (n0 * (n + 1)) ^ d ≤ ((n0 + 1) * n) ^ d := Nat.pow_le_pow_left (by nlinarith) d
    rw [mul_pow, mul_pow] at e1
    have e2 : n0 ^ d * (n + 1) ^ d ≤ n0 ^ d * (b * n ^ d) := by
      calc n0 ^ d * (n + 1) ^ d ≤ (n0 + 1) ^ d * n ^ d := e1
        _ ≤ b * n0 ^ d * n ^ d := Nat.mul_le_mul_right _ h1
        _ = n0 ^ d * (b * n ^ d) := by ring
    have e3 := Nat.le_of_mul_le_mul_left e2 (by positivity)
    have e4 : b * (C * n ^ d) < b * (A * b ^ n) := Nat.mul_lt_mul_of_pos_left ih hb
    calc C * (n + 1) ^ d ≤ C * (b * n ^ d) := Nat.mul_le_mul_left _ e3
      _ = b * (C * n ^ d) := by ring
      _ < b * (A * b ^ n) := e4
      _ = A * b ^ (n + 1) := by ring

lemma bK84 {k : ℕ} (h : 115 ^ 8 * 2 ^ k ≤ 2 * (704 ^ 2 * 589 ^ 6) * k ^ 10) : k ≤ 84 := by
  by_contra hc
  push Not at hc
  have := grow (A := 115 ^ 8) (b := 2) (C := 2 * (704 ^ 2 * 589 ^ 6)) (d := 10) (n0 := 85)
    (by norm_num) (by norm_num) (by norm_num) k hc
  omega

lemma bE23 {e : ℕ} (h : 115 ^ 4 * 3 ^ e ≤ 27 * (704 * 589 ^ 3) * e ^ 5) : e ≤ 23 := by
  by_contra hc
  push Not at hc
  have := grow (A := 115 ^ 4) (b := 3) (C := 27 * (704 * 589 ^ 3)) (d := 5) (n0 := 24)
    (by norm_num) (by norm_num) (by norm_num) e hc
  omega

lemma bE26 {e : ℕ} (h : 115 ^ 4 * 3 ^ e ≤ 27 * (704 * 589 ^ 3) * 84 ^ 2 * e ^ 3) : e ≤ 26 := by
  by_contra hc
  push Not at hc
  have := grow (A := 115 ^ 4) (b := 3) (C := 27 * (704 * 589 ^ 3) * 84 ^ 2) (d := 3) (n0 := 27)
    (by norm_num) (by norm_num) (by norm_num) e hc
  omega

lemma bK71 {k : ℕ} (h : 115 ^ 8 * 2 ^ k ≤ 2 * (704 ^ 2 * 589 ^ 6) * 26 ^ 7 * k ^ 3) : k ≤ 71 := by
  by_contra hc
  push Not at hc
  have := grow (A := 115 ^ 8) (b := 2) (C := 2 * (704 ^ 2 * 589 ^ 6) * 26 ^ 7) (d := 3) (n0 := 72)
    (by norm_num) (by norm_num) (by norm_num) k hc
  omega

/-- Global bounds for `e ≥ 5`, from (N2−) at `P^e` and at `2^k`. -/
lemma glob {k e f P : ℕ} (hk : 2 ≤ k) (he5 : 5 ≤ e) (hP3 : 3 ≤ P)
    (hf589 : 115 * f < 589 * e)
    (t1 : 115 * P ^ (e - 3) ≤ 704 * k ^ 2 * f ^ 3)
    (t2 : 115 * 2 ^ (k - 1) ≤ 704 * k * e * f ^ 3 * P ^ 2) : e ≤ 26 ∧ k ≤ 71 := by
  have hP2 : P ^ 2 ≤ P ^ (e - 3) := Nat.pow_le_pow_right (by omega) (by omega)
  have hf6 : (115 * f) ^ 6 ≤ (589 * e) ^ 6 := Nat.pow_le_pow_left hf589.le 6
  have hf3 : (115 * f) ^ 3 ≤ (589 * e) ^ 3 := Nat.pow_le_pow_left hf589.le 3
  have i1 : 115 ^ 8 * 2 ^ k ≤ 2 * (704 ^ 2 * 589 ^ 6) * (k ^ 3 * e ^ 7) := by
    have u1 : 115 ^ 2 * 2 ^ (k - 1) ≤ 704 ^ 2 * k ^ 3 * e * f ^ 6 := by
      calc 115 ^ 2 * 2 ^ (k - 1) = 115 * (115 * 2 ^ (k - 1)) := by ring
        _ ≤ 115 * (704 * k * e * f ^ 3 * P ^ 2) := Nat.mul_le_mul_left _ t2
        _ = (704 * k * e * f ^ 3) * (115 * P ^ 2) := by ring
        _ ≤ (704 * k * e * f ^ 3) * (115 * P ^ (e - 3)) :=
          Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ hP2)
        _ ≤ (704 * k * e * f ^ 3) * (704 * k ^ 2 * f ^ 3) := Nat.mul_le_mul_left _ t1
        _ = 704 ^ 2 * k ^ 3 * e * f ^ 6 := by ring
    have h2k : 2 ^ k = 2 * 2 ^ (k - 1) := by rw [← pow_succ']; congr 1; omega
    calc 115 ^ 8 * 2 ^ k = 2 * (115 ^ 6 * (115 ^ 2 * 2 ^ (k - 1))) := by rw [h2k]; ring
      _ ≤ 2 * (115 ^ 6 * (704 ^ 2 * k ^ 3 * e * f ^ 6)) :=
        Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ u1)
      _ = 2 * (704 ^ 2 * k ^ 3 * e * (115 * f) ^ 6) := by ring
      _ ≤ 2 * (704 ^ 2 * k ^ 3 * e * (589 * e) ^ 6) :=
        Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ hf6)
      _ = 2 * (704 ^ 2 * 589 ^ 6) * (k ^ 3 * e ^ 7) := by ring
  have i2 : 115 ^ 4 * 3 ^ e ≤ 27 * (704 * 589 ^ 3) * (k ^ 2 * e ^ 3) := by
    have h3 : 3 ^ e = 27 * 3 ^ (e - 3) := by
      rw [show (27 : ℕ) = 3 ^ 3 by rfl, ← pow_add]; congr 1; omega
    have h3P : 3 ^ (e - 3) ≤ P ^ (e - 3) := Nat.pow_le_pow_left hP3 _
    calc 115 ^ 4 * 3 ^ e = 27 * (115 ^ 3 * (115 * 3 ^ (e - 3))) := by rw [h3]; ring
      _ ≤ 27 * (115 ^ 3 * (115 * P ^ (e - 3))) :=
        Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ h3P))
      _ ≤ 27 * (115 ^ 3 * (704 * k ^ 2 * f ^ 3)) :=
        Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ t1)
      _ = 27 * (704 * k ^ 2 * (115 * f) ^ 3) := by ring
      _ ≤ 27 * (704 * k ^ 2 * (589 * e) ^ 3) :=
        Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ hf3)
      _ = 27 * (704 * 589 ^ 3) * (k ^ 2 * e ^ 3) := by ring
  have hm : k ≤ 84 ∧ e ≤ 84 := by
    rcases le_total e k with hek | hke
    · have : k ^ 3 * e ^ 7 ≤ k ^ 10 := by
        calc k ^ 3 * e ^ 7 ≤ k ^ 3 * k ^ 7 := Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hek 7)
          _ = k ^ 10 := by ring
      have := bK84 (i1.trans (Nat.mul_le_mul_left _ this))
      omega
    · have : k ^ 2 * e ^ 3 ≤ e ^ 5 := by
        calc k ^ 2 * e ^ 3 ≤ e ^ 2 * e ^ 3 := Nat.mul_le_mul_right _ (Nat.pow_le_pow_left hke 2)
          _ = e ^ 5 := by ring
      have := bE23 (i2.trans (Nat.mul_le_mul_left _ this))
      omega
  have he26 : e ≤ 26 := by
    apply bE26
    calc 115 ^ 4 * 3 ^ e ≤ 27 * (704 * 589 ^ 3) * (k ^ 2 * e ^ 3) := i2
      _ ≤ 27 * (704 * 589 ^ 3) * (84 ^ 2 * e ^ 3) :=
        Nat.mul_le_mul_left _ (Nat.mul_le_mul_right _ (Nat.pow_le_pow_left hm.1 2))
      _ = 27 * (704 * 589 ^ 3) * 84 ^ 2 * e ^ 3 := by ring
  refine ⟨he26, bK71 ?_⟩
  calc 115 ^ 8 * 2 ^ k ≤ 2 * (704 ^ 2 * 589 ^ 6) * (k ^ 3 * e ^ 7) := i1
    _ ≤ 2 * (704 ^ 2 * 589 ^ 6) * (k ^ 3 * 26 ^ 7) :=
      Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left he26 7))
    _ = 2 * (704 ^ 2 * 589 ^ 6) * 26 ^ 7 * k ^ 3 := by ring

/-! ## Real-number step for (N2−) when `R_max = P/e` -/

lemma key3 (A K Kb M S P e : ℝ) (hK0 : 0 ≤ K) (hK : K ≤ Kb) (hM : 0 ≤ M) (hS0 : 0 ≤ S)
    (hS : S ≤ 2 * M) (hMe : M * e = P) (h : 115 * A ≤ 352 * K * M * S) :
    115 * A * e ^ 2 ≤ 704 * Kb * P ^ 2 := by
  have hKb0 : 0 ≤ Kb := hK0.trans hK
  have h1 : K * M * S ≤ Kb * M * (2 * M) :=
    mul_le_mul (mul_le_mul_of_nonneg_right hK hM) hS hS0 (by positivity)
  have h2 : 115 * A ≤ 704 * Kb * M ^ 2 := by nlinarith
  calc 115 * A * e ^ 2 ≤ 704 * Kb * M ^ 2 * e ^ 2 := mul_le_mul_of_nonneg_right h2 (sq_nonneg e)
    _ = 704 * Kb * (M * e) ^ 2 := by ring
    _ = 704 * Kb * P ^ 2 := by rw [hMe]

/-! ## Box coverage -/

lemma boxAll (e : ℕ) (h1 : 2 ≤ e) (h2 : e ≤ 26) : boxE e = true := by
  rcases (by omega : e = 2 ∨ e = 3 ∨ e = 4 ∨ 5 ≤ e) with rfl | rfl | rfl | h5
  · exact box2
  · exact box3
  · exact box4
  · have hb := boxHi_ok
    unfold boxHi at hb
    simp only [List.all_eq_true, List.mem_range'_1] at hb
    exact hb e ⟨h5, by omega⟩

/-! ## The case -/

theorem b3bii : B3bii := by
  intro k P e Q f h hk he hf hef hl hkQ h2P h2Q hN
  obtain ⟨RF, -, hKb⟩ := cforms h hN
  have hP3 := h.P3
  have hQ3 := h.Q3
  have hPodd := h.Podd
  have h2k0 : 0 < 2 ^ k := by positivity
  have hPe0 : 0 < P ^ e := by positivity
  have hQf0 : 0 < Q ^ f := by positivity
  have hrel : 2 ^ k + P ^ e = Q ^ f ∨ 2 ^ k + Q ^ f = P ^ e := by
    rcases h.rel with r | r | r
    · exact Or.inl r
    · exact Or.inr r
    · exfalso; linarith [Nat.zero_le (Q ^ f)]
  have hQ2P : Q ^ f < 2 * P ^ e := by rcases hrel with r | r <;> linarith
  -- real forms
  have hkR : (2 : ℝ) ≤ k := by exact_mod_cast hk
  have heR : (2 : ℝ) ≤ e := by exact_mod_cast he
  have hfR : (2 : ℝ) ≤ f := by exact_mod_cast hf
  have hk0 : (0 : ℝ) < k := by linarith
  have he0 : (0 : ℝ) < e := by linarith
  have hf0 : (0 : ℝ) < f := by linarith
  have r2 : Rr 2 k = 2 / k := by unfold Rr; push_cast; rfl
  have r2Q : Rr 2 k < Rr Q f := by
    rw [r2]; unfold Rr
    rw [div_lt_div_iff₀ hk0 hf0]
    have : ((2 * f : ℕ) : ℝ) < ((k * Q : ℕ) : ℝ) := by exact_mod_cast hkQ
    push_cast at this; linarith
  have rQP : Rr Q f ≤ Rr P e := by
    unfold Rr
    rw [div_le_div_iff₀ hf0 he0]
    have : ((Q * e : ℕ) : ℝ) ≤ ((P * f : ℕ) : ℝ) := by exact_mod_cast hl
    push_cast at this; linarith
  have r2P : Rr 2 k ≤ Rr P e := r2Q.le.trans rQP
  have hmax : Rmax 2 P Q k e f = Rr P e := by
    unfold Rmax; rw [max_eq_left rQP, max_eq_right r2P]
  have hmed : Rmed 2 P Q k e f = Rr Q f := by
    unfold Rmed med3
    rw [min_eq_left r2P, max_eq_right r2P, min_eq_right rQP, max_eq_right r2Q.le]
  have rPe : Rr P e * e = P := by unfold Rr; field_simp
  have rP0 : 0 ≤ Rr P e := by unfold Rr; positivity
  have rQ0 : 0 ≤ Rr Q f := by unfold Rr; positivity
  have r20 : 0 ≤ Rr 2 k := by rw [r2]; positivity
  -- (N1)
  have hN1 : 115 * P * f ≤ 589 * Q * e := by
    have n1 := RF.n1
    rw [hmax, hmed] at n1
    have key : (115 * P * f : ℝ) ≤ 589 * Q * e := by
      have h1 : (115 * P * f : ℝ) = 115 * Rr P e * (e * f) := by unfold Rr; field_simp
      have h2 : (589 * Q * e : ℝ) = 589 * Rr Q f * (e * f) := by unfold Rr; field_simp
      rw [h1, h2]; exact mul_le_mul_of_nonneg_right n1 (by positivity)
    exact_mod_cast key
  -- `e < f`
  have hef' : e < f := by
    rcases Nat.lt_or_gt_of_ne hef with h1 | h1
    · exact h1
    exfalso
    have hP2Q : P ^ e < 2 * Q ^ f := by rcases hrel with r | r <;> linarith
    have a1 : f ^ f < e ^ f := Nat.pow_lt_pow_left h1 (by omega)
    have a2 : (Q * e) ^ f ≤ (P * f) ^ f := Nat.pow_le_pow_left hl f
    rw [mul_pow, mul_pow] at a2
    have a3 : Q ^ f < P ^ f := by
      by_contra hc
      push Not at hc
      have b1 : P ^ f * e ^ f ≤ Q ^ f * e ^ f := Nat.mul_le_mul_right _ hc
      have b2 : P ^ f * f ^ f < P ^ f * e ^ f := Nat.mul_lt_mul_of_pos_left a1 (by positivity)
      linarith
    have a4 : P ^ (f + 1) ≤ P ^ e := Nat.pow_le_pow_right (by omega) h1
    rw [pow_succ] at a4
    have a5 : P ^ f * 3 ≤ P ^ f * P := Nat.mul_le_mul_left _ hP3
    linarith
  -- (G2)
  have hG2 : (115 * f) ^ f * P ^ (f - e) < 2 * (589 * e) ^ f := by
    have a1 : (115 * f * P) ^ f ≤ (589 * e * Q) ^ f :=
      Nat.pow_le_pow_left (by linarith [hN1]) f
    rw [mul_pow (115 * f) P, mul_pow (589 * e) Q] at a1
    have hPf : P ^ f = P ^ (f - e) * P ^ e := by rw [← pow_add]; congr 1; omega
    have hpos : 0 < (589 * e) ^ f := by positivity
    have a2 : (589 * e) ^ f * Q ^ f < (589 * e) ^ f * (2 * P ^ e) :=
      Nat.mul_lt_mul_of_pos_left hQ2P hpos
    have a3 : ((115 * f) ^ f * P ^ (f - e)) * P ^ e < (2 * (589 * e) ^ f) * P ^ e := by
      calc ((115 * f) ^ f * P ^ (f - e)) * P ^ e = (115 * f) ^ f * P ^ f := by rw [hPf]; ring
        _ ≤ (589 * e) ^ f * Q ^ f := a1
        _ < (589 * e) ^ f * (2 * P ^ e) := a2
        _ = (2 * (589 * e) ^ f) * P ^ e := by ring
    exact Nat.lt_of_mul_lt_mul_right a3
  have hf589 : 115 * f < 589 * e := by
    by_contra hc
    push Not at hc
    have a1 : (589 * e) ^ f ≤ (115 * f) ^ f := Nat.pow_le_pow_left hc f
    have a2 : 3 ≤ P ^ (f - e) := le_trans hP3 (Nat.le_self_pow (by omega) P)
    have a3 : (589 * e) ^ f * 3 ≤ (115 * f) ^ f * P ^ (f - e) := Nat.mul_le_mul a1 a2
    omega
  -- (N2−) at `P^e` and at `2^k`
  have hK0 : (0 : ℝ) ≤ (Kc 2 P Q k e f : ℝ) := by positivity
  have hKR : (Kc 2 P Q k e f : ℝ) ≤ (Kb k e f : ℝ) := by exact_mod_cast hKb
  have nq := RF.nq
  have np := RF.np
  rw [hmax] at nq np
  have gPR := key3 _ _ _ _ _ _ _ hK0 hKR rP0 (by linarith) (by linarith) rPe nq
  have g2R := key3 _ _ _ _ _ _ _ hK0 hKR rP0 (by linarith) (by linarith) rPe np
  have gP0 : 115 * Am P e * e ^ 2 ≤ 704 * Kb k e f * P ^ 2 := by exact_mod_cast gPR
  have g20 : 115 * Am 2 k * e ^ 2 ≤ 704 * Kb k e f * P ^ 2 := by exact_mod_cast g2R
  unfold Am at gP0 g20
  have gP : 115 * e ^ 3 * P ^ (e - 1) ≤ 704 * Kb k e f * P ^ 2 := by
    calc 115 * e ^ 3 * P ^ (e - 1) = 115 * (e * P ^ (e - 1)) * e ^ 2 := by ring
      _ ≤ _ := gP0
  have g2 : 115 * k * 2 ^ (k - 1) * e ^ 2 ≤ 704 * Kb k e f * P ^ 2 := by
    calc 115 * k * 2 ^ (k - 1) * e ^ 2 = 115 * (k * 2 ^ (k - 1)) * e ^ 2 := by ring
      _ ≤ _ := g20
  have G3 : 3 ≤ e → 115 * e ^ 3 * P ^ (e - 3) ≤ 704 * Kb k e f := by
    intro he3
    have hpe : P ^ (e - 1) = P ^ (e - 3) * P ^ 2 := by rw [← pow_add]; congr 1; omega
    have hP2 : 0 < P ^ 2 := by positivity
    refine Nat.le_of_mul_le_mul_right ?_ hP2
    calc (115 * e ^ 3 * P ^ (e - 3)) * P ^ 2 = 115 * e ^ 3 * P ^ (e - 1) := by rw [hpe]; ring
      _ ≤ 704 * Kb k e f * P ^ 2 := gP
  -- global bounds
  have hKb3 := R106.F5B3a.Kb_le k e f hk he hf
  have hglob : 5 ≤ e → e ≤ 26 ∧ k ≤ 71 := by
    intro he5
    have t1 : 115 * P ^ (e - 3) ≤ 704 * k ^ 2 * f ^ 3 := by
      have : e ^ 3 * (115 * P ^ (e - 3)) ≤ e ^ 3 * (704 * k ^ 2 * f ^ 3) := by
        calc e ^ 3 * (115 * P ^ (e - 3)) = 115 * e ^ 3 * P ^ (e - 3) := by ring
          _ ≤ 704 * Kb k e f := G3 (by omega)
          _ ≤ 704 * (k ^ 2 * e ^ 3 * f ^ 3) := Nat.mul_le_mul_left _ hKb3
          _ = e ^ 3 * (704 * k ^ 2 * f ^ 3) := by ring
      exact Nat.le_of_mul_le_mul_left this (by positivity)
    have t2 : 115 * 2 ^ (k - 1) ≤ 704 * k * e * f ^ 3 * P ^ 2 := by
      have : (k * e ^ 2) * (115 * 2 ^ (k - 1)) ≤ (k * e ^ 2) * (704 * k * e * f ^ 3 * P ^ 2) := by
        calc (k * e ^ 2) * (115 * 2 ^ (k - 1)) = 115 * k * 2 ^ (k - 1) * e ^ 2 := by ring
          _ ≤ 704 * Kb k e f * P ^ 2 := g2
          _ ≤ 704 * (k ^ 2 * e ^ 3 * f ^ 3) * P ^ 2 :=
            Nat.mul_le_mul_right _ (Nat.mul_le_mul_left _ hKb3)
          _ = (k * e ^ 2) * (704 * k * e * f ^ 3 * P ^ 2) := by ring
      exact Nat.le_of_mul_le_mul_left this (by positivity)
    exact glob hk he5 hP3 hf589 t1 t2
  have he26 : e ≤ 26 := by
    by_cases he5 : 5 ≤ e
    · exact (hglob he5).1
    · omega
  -- kernel box
  have hb := boxAll e he he26
  unfold boxE at hb
  simp only [List.all_eq_true, List.mem_range] at hb
  have hc := hb f (by omega)
  unfold pairChk at hc
  rw [decide_eq_true ⟨he, hef', hf589⟩] at hc
  simp only [Bool.not_true, Bool.false_or, Bool.and_eq_true] at hc
  obtain ⟨hbc, hpr⟩ := hc
  have hPB : P < Bnd e f := by
    by_contra hc
    push Not at hc
    unfold bChk at hbc
    simp only [Bool.or_eq_true, Bool.and_eq_true, decide_eq_true_eq] at hbc
    rcases hbc with h1 | ⟨h5, h2⟩
    · have : (115 * f) ^ f * Bnd e f ^ (f - e) ≤ (115 * f) ^ f * P ^ (f - e) :=
        Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hc _)
      omega
    · simp only [List.all_eq_true, List.mem_range] at h2
      have hk71 := (hglob h5).2
      have h3 := h2 k (by omega)
      rw [decide_eq_true hk] at h3
      simp only [Bool.not_true, Bool.false_or, decide_eq_true_eq] at h3
      have : 115 * e ^ 3 * Bnd e f ^ (e - 3) ≤ 115 * e ^ 3 * P ^ (e - 3) :=
        Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hc _)
      have := G3 (by omega)
      omega
  unfold pRange at hpr
  simp only [List.all_eq_true, List.mem_range'_1] at hpr
  have hp := hpr P ⟨by omega, by omega⟩
  unfold pOk at hp
  rw [decide_eq_true ⟨hP3, hPodd, hG2⟩] at hp
  simp only [Bool.not_true, Bool.false_or, List.all_eq_true, List.mem_range] at hp
  have hkr : k < e * (Nat.log2 P + 1) := by
    have hPl : P < 2 ^ (Nat.log2 P + 1) := Nat.lt_log2_self
    have : P ^ e < 2 ^ (e * (Nat.log2 P + 1)) := by
      rw [pow_mul']
      exact Nat.pow_lt_pow_left hPl (by omega)
    exact (Nat.pow_lt_pow_iff_right (by norm_num)).mp (h2P.trans this)
  have hk2 := hp k hkr
  unfold kOk at hk2
  rw [decide_eq_true ⟨hk, h2P, g2, gP⟩] at hk2
  simp only [Bool.not_true, Bool.false_or, List.all_cons, List.all_nil, Bool.and_true,
    Bool.and_eq_true] at hk2
  obtain ⟨c1, c2⟩ := hk2
  have hf0' : 0 < f := by omega
  have fin : ∀ Mv, rootOk Mv f (fun Q =>
      !(decide (3 ≤ Q ∧ Q * e ≤ P * f ∧ 2 * f < k * Q ∧ 115 * P * f ≤ 589 * Q * e)) ||
        !(necB k P e Q f)) = true → Q ^ f = Mv → ¬ Nec 2 P Q k e f := by
    intro Mv hr hq
    have := R106.Fam1Red.rootOk_sound Mv f _ hr Q hq hf0'
    rw [decide_eq_true ⟨hQ3, hl, hkQ, hN1⟩] at this
    simp only [Bool.not_true, Bool.false_or, Bool.not_eq_true'] at this
    exact necB_false this
  rcases hrel with r | r
  · exact fin _ c2 (by omega) hN
  · exact fin _ c1 (by omega) hN

end R106.F5B3bii
