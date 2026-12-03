import R106.F6Split
import R106.F5B1BC

/-!
# F6 cases B1A, B1B, B1C at `δ = 1/13` (follow-up, 2026-12-02)

`f = 1`, `k ≥ 2`, `e ≥ 2`.

* B1A (`P ≤ e`): `Rmax = Q`, `Rmed ≤ 1`, so (N1) gives `Q ≤ 12`; the relation gives `e ≤ k`;
  (N2−) at `2^k` gives `2^k ≤ 2028 k³`, so `k ≤ 24`. Kernel box over `k, e, P ≤ 24`.
* B1B (`e ≥ 3`, `P > e`): (N1) gives `e·Q ≤ 12·P`, so `Q ≤ 4P < P^e` and `P^e < 2^(k+1)`;
  (N2−) at `2^k` gives `2^k ≤ 2028·k·P²`, hence `2^k ≤ 4·2028³·k³`, so `k ≤ 52`, and `e ≤ 26`.
  Since consecutive `e`-th powers differ by more than `4P`, `P ∈ {r, r+1}` with `r` the integer
  `e`-th root of `2^k` (computed by `iroot`, bracket checked in the kernel).
* B1C (`e = 2`): (N1) gives `Q ≤ 6P`; (N2+) fails at `P²` and at `Q`; at `2^k` it gives `k ≤ 13`,
  then `P ≤ 93`. All three arrangements of the relation are enumerated.
-/

namespace R106.F6B1
open R106.ClosedF2 R106.Unique R106.F5Glue R106.F5Sym R106.F5Base R106.F5Top R106.F6Glue
open R106.F6Split

/-- `|M − N|`. -/
def dist (M N : ℕ) : ℕ := if M ≤ N then N - M else M - N

/-! ## Kernel boxes -/

def cellA (k e P : ℕ) : Bool :=
  let Q := dist (2 ^ k) (P ^ e)
  !(2 ≤ k && 2 ≤ e && 3 ≤ P && P ≤ e && 3 ≤ Q && Q ≤ 12) || !(badB k P e Q 1)

def boxA : Bool :=
  (List.range 25).all fun k => (List.range 25).all fun e => (List.range 25).all fun P =>
    cellA k e P

set_option maxRecDepth 100000 in
theorem boxA_ok : boxA = true := by decide +kernel

def cellB (k e P : ℕ) : Bool :=
  let Q := dist (2 ^ k) (P ^ e)
  !(2 ≤ k && 3 ≤ e && e < P && e * Q ≤ 12 * P && 3 ≤ Q) || !(badB k P e Q 1)

def rowB (k e : ℕ) : Bool :=
  let r := R106.Fam1Chk.iroot (2 ^ k) e
  decide (r ^ e ≤ 2 ^ k ∧ 2 ^ k < (r + 1) ^ e) && cellB k e r && cellB k e (r + 1)

def boxB : Bool :=
  (List.range 53).all fun k => (List.range' 3 24).all fun e => rowB k e

set_option maxRecDepth 100000 in
theorem boxB_ok : boxB = true := by decide +kernel

def okC (k P Q : ℕ) : Bool :=
  !(2 ≤ k && 3 ≤ P && 3 ≤ Q && Q ≤ 6 * P) || !(badB k P 2 Q 1)

def cellC (k P : ℕ) : Bool :=
  okC k P (dist (2 ^ k) (P ^ 2)) && okC k P (2 ^ k + P ^ 2)

def boxC : Bool := (List.range 14).all fun k => (List.range 94).all fun P => cellC k P

set_option maxRecDepth 100000 in
theorem boxC_ok : boxC = true := by decide +kernel

/-! ## Helpers -/

lemma dist_eq {M N Q : ℕ} (h : M + Q = N ∨ N + Q = M) : dist M N = Q := by
  unfold dist; split_ifs <;> omega

lemma n1_common {k P e Q : ℕ} (hk : 2 ≤ k) (he : 1 ≤ e) (hPe : e < P) (hQ3 : 3 ≤ Q)
    (n1 : Rmax 2 P Q k e 1 ≤ 12 * Rmed 2 P Q k e 1) :
    Rmax 2 P Q k e 1 = max (Rr P e) (Q : ℝ) ∧ 1 < Rr P e ∧ Rr P e * e = P ∧
      e * Q ≤ 12 * P := by
  have hkR : (2 : ℝ) ≤ k := by exact_mod_cast hk
  have heR : (1 : ℝ) ≤ e := by exact_mod_cast he
  have hQR : (3 : ℝ) ≤ Q := by exact_mod_cast hQ3
  have hPeR : (e : ℝ) < P := by exact_mod_cast hPe
  have r2 : Rr 2 k ≤ 1 := by
    unfold Rr; rw [div_le_one (by linarith)]; push_cast; linarith
  have rP : 1 < Rr P e := by
    unfold Rr; rw [one_lt_div (by linarith)]; exact hPeR
  have rPe : Rr P e * e = P := by
    unfold Rr; field_simp
  have rQ : Rr Q 1 = Q := by unfold Rr; simp
  have hmax : Rmax 2 P Q k e 1 = max (Rr P e) (Q : ℝ) := by
    unfold Rmax; rw [rQ, R106.F5B1BC.max3_eq (by linarith)]
  have hmed : Rmed 2 P Q k e 1 = min (Rr P e) (Q : ℝ) := by
    unfold Rmed; rw [rQ, R106.F5B1BC.med3_eq (by linarith) (by linarith)]
  rw [hmax, hmed] at n1
  have h1 : (Q : ℝ) ≤ 12 * Rr P e :=
    calc (Q : ℝ) ≤ max (Rr P e) (Q : ℝ) := le_max_right _ _
      _ ≤ 12 * min (Rr P e) (Q : ℝ) := n1
      _ ≤ 12 * Rr P e := by have := min_le_left (Rr P e) (Q : ℝ); linarith
  have h2 : (e * Q : ℝ) ≤ 12 * P := by
    rw [← rPe]
    have : (0 : ℝ) ≤ e := by linarith
    nlinarith
  refine ⟨hmax, rP, rPe, ?_⟩
  exact_mod_cast h2

/-- Consecutive `e`-th powers (`e ≥ 3`) differ by at least `3m² + 3m + 1`. -/
lemma gap (m : ℕ) : ∀ e, 3 ≤ e → m ^ e + (3 * m ^ 2 + 3 * m + 1) ≤ (m + 1) ^ e := by
  intro e he
  induction e, he using Nat.le_induction with
  | base => exact le_of_eq (by ring)
  | succ n hn ih =>
    have h1 := Nat.mul_le_mul_right (m + 1) ih
    rw [pow_succ m n, pow_succ (m + 1) n]
    nlinarith [Nat.zero_le (m ^ n), Nat.zero_le (m ^ 2), Nat.zero_le (m ^ 3)]

/-! ## B1A -/

lemma growthA : ∀ n, 2028 * (n + 25) ^ 3 < 2 ^ (n + 25) := by
  intro n
  induction n with
  | zero => norm_num
  | succ n ih =>
    have hm := R106.F5B1A.cube_succ_le (m := n + 25) (by omega)
    rw [show n + 1 + 25 = (n + 25) + 1 by ring]
    calc 2028 * (n + 25 + 1) ^ 3 ≤ 2028 * (2 * (n + 25) ^ 3) := Nat.mul_le_mul_left _ hm
      _ = 2 * (2028 * (n + 25) ^ 3) := by ring
      _ < 2 * 2 ^ (n + 25) := by omega
      _ = 2 ^ (n + 25 + 1) := by ring

theorem b1a : B1A := by
  intro k P e Q h hk he hPe hN
  obtain ⟨RF, -, hKb⟩ := cforms13 h hN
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
  have hmed : Rmed 2 P Q k e 1 ≤ 1 := (R106.F5B1A.med3_le_max _ _ _).trans (max_le r2 rP)
  have n1 := RF.n1
  rw [hmax] at n1
  have hQ12 : Q ≤ 12 := by
    have : (Q : ℝ) < 13 := by linarith
    have : Q < 13 := by exact_mod_cast this
    omega
  have h4 : 4 ≤ 2 ^ k := by
    calc 4 = 2 ^ 2 := by norm_num
      _ ≤ 2 ^ k := Nat.pow_le_pow_right (by norm_num) hk
  have h9 : 9 ≤ 3 ^ k := by
    calc 9 = 3 ^ 2 := by norm_num
      _ ≤ 3 ^ k := Nat.pow_le_pow_right (by norm_num) hk
  have hPe' : P ≤ P ^ e := Nat.le_self_pow (by omega) P
  have hP9 : 9 ≤ P ^ e :=
    calc 9 = 3 ^ 2 := by norm_num
      _ ≤ P ^ 2 := Nat.pow_le_pow_left hP3 2
      _ ≤ P ^ e := Nat.pow_le_pow_right (by omega) he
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
  -- (N2−) at `2^k`
  have np := RF.np
  rw [hmax, rQ] at np
  have hke : (k * e) ^ 2 ≤ k ^ 4 := by
    rw [show k ^ 4 = (k * k) ^ 2 by ring]
    exact Nat.pow_le_pow_left (Nat.mul_le_mul_left k hek) 2
  have hKn : Kc 2 P Q k e 1 ≤ k ^ 4 :=
    hKb.trans ((R106.F5B1A.Kb_f1_le k e (by omega) (by omega)).trans hke)
  have hK : (Kc 2 P Q k e 1 : ℝ) ≤ (k : ℝ) ^ 4 := by exact_mod_cast hKn
  have hQ12R : (Q : ℝ) ≤ 12 := by exact_mod_cast hQ12
  have hb1 : 13 * (Kc 2 P Q k e 1 : ℝ) * Q * (Rr P e + Q) ≤ 13 * (k : ℝ) ^ 4 * 12 * 13 := by
    apply mul_le_mul (mul_le_mul (mul_le_mul_of_nonneg_left hK (by norm_num)) hQ12R
      (by positivity) (by positivity)) (by linarith) (by linarith) (by positivity)
  have hA : (2 * Am 2 k : ℕ) ≤ 2028 * k ^ 4 := by
    have : (2 : ℝ) * (Am 2 k : ℝ) ≤ 2028 * (k : ℝ) ^ 4 := by linarith
    exact_mod_cast this
  unfold Am at hA
  have h2k : 2 ^ k = 2 * 2 ^ (k - 1) := by
    rw [← pow_succ']; congr 1; omega
  have hA2 : k * 2 ^ k ≤ k * (2028 * k ^ 3) := by
    calc k * 2 ^ k = 2 * (k * 2 ^ (k - 1)) := by rw [h2k]; ring
      _ ≤ 2028 * k ^ 4 := hA
      _ = k * (2028 * k ^ 3) := by ring
  have hA3 := Nat.le_of_mul_le_mul_left hA2 (by omega)
  have hk24 : k ≤ 24 := by
    by_contra hc
    push Not at hc
    have := growthA (k - 25)
    rw [show k - 25 + 25 = k by omega] at this
    omega
  -- kernel box
  have hb := boxA_ok
  unfold boxA at hb
  simp only [List.all_eq_true, List.mem_range] at hb
  have hc := hb k (by omega) e (by omega) P (by omega)
  unfold cellA at hc
  simp only [dist_eq hrel] at hc
  have g1 : (decide (2 ≤ k) && decide (2 ≤ e) && decide (3 ≤ P) && decide (P ≤ e) &&
      decide (3 ≤ Q) && decide (Q ≤ 12)) = true := by
    simp only [Bool.and_eq_true, decide_eq_true_eq]
    exact ⟨⟨⟨⟨⟨hk, he⟩, hP3⟩, hPe⟩, hQ3⟩, hQ12⟩
  rw [g1] at hc
  simp only [Bool.not_true, Bool.false_or, Bool.not_eq_true'] at hc
  exact badB_false hc hN

/-! ## B1B -/

lemma growthB : ∀ n, 33362903808 * (n + 53) ^ 3 < 2 ^ (n + 53) := by
  intro n
  induction n with
  | zero => norm_num
  | succ n ih =>
    have hm := R106.F5B1A.cube_succ_le (m := n + 53) (by omega)
    rw [show n + 1 + 53 = (n + 53) + 1 by ring]
    calc 33362903808 * (n + 53 + 1) ^ 3 ≤ 33362903808 * (2 * (n + 53) ^ 3) :=
          Nat.mul_le_mul_left _ hm
      _ = 2 * (33362903808 * (n + 53) ^ 3) := by ring
      _ < 2 * 2 ^ (n + 53) := by omega
      _ = 2 ^ (n + 53 + 1) := by ring

theorem b1b : B1B := by
  intro k P e Q h hk he hPe hN
  obtain ⟨RF, -, hKb⟩ := cforms13 h hN
  have hP3 := h.P3
  have hQ3 := h.Q3
  obtain ⟨hmax, rP, rPe, hQe⟩ := n1_common hk (by omega) hPe hQ3 RF.n1
  -- `Q ≤ 4P`
  have hQ4P : Q ≤ 4 * P := by
    have : 3 * Q ≤ e * Q := Nat.mul_le_mul_right Q he
    omega
  have hP4 : 4 ≤ P := by omega
  have hP3e : P ^ 3 ≤ P ^ e := Nat.pow_le_pow_right (by omega) he
  have h16P : 16 * P ≤ P ^ 3 := by
    have h3 : 4 * P ≤ P * P := Nat.mul_le_mul_right P hP4
    have : 16 * P ≤ P * P * P := by nlinarith
    calc 16 * P ≤ P * P * P := this
      _ = P ^ 3 := by ring
  have hrel := R106.F5B1BC.rel_diff h (by omega)
  -- `P^e < 2^(k+1)`
  have hN2 : P ^ e < 2 * 2 ^ k := by omega
  -- (N2−) at `2^k`: `2^k ≤ 2028·k·P²`
  have np := RF.np
  rw [hmax] at np
  have rQ : Rr Q 1 = Q := by unfold Rr; simp
  rw [rQ] at np
  have heR : (3 : ℝ) ≤ e := by exact_mod_cast he
  have hQR : (e * Q : ℝ) ≤ 12 * P := by exact_mod_cast hQe
  have hQb : (Q : ℝ) ≤ 12 * Rr P e := by
    rw [← rPe] at hQR
    have : (0 : ℝ) < e := by linarith
    nlinarith
  have hmaxb : max (Rr P e) (Q : ℝ) ≤ 12 * Rr P e :=
    max_le (by linarith) (by linarith)
  have hsumb : Rr P e + Q ≤ 13 * Rr P e := by linarith
  have hKn : Kc 2 P Q k e 1 ≤ (k * e) ^ 2 :=
    hKb.trans (R106.F5B1A.Kb_f1_le k e (by omega) (by omega))
  have hK : (Kc 2 P Q k e 1 : ℝ) ≤ ((k : ℝ) * e) ^ 2 := by exact_mod_cast hKn
  have hb0 : 0 ≤ Rr P e := by linarith
  have hb1 : 13 * (Kc 2 P Q k e 1 : ℝ) * max (Rr P e) (Q : ℝ) * (Rr P e + Q) ≤
      13 * ((k : ℝ) * e) ^ 2 * (12 * Rr P e) * (13 * Rr P e) := by
    apply mul_le_mul (mul_le_mul (mul_le_mul_of_nonneg_left hK (by norm_num)) hmaxb
      (le_max_of_le_left hb0) (by positivity)) hsumb (by positivity) (by positivity)
  have hb2 : 13 * ((k : ℝ) * e) ^ 2 * (12 * Rr P e) * (13 * Rr P e) =
      2028 * (k : ℝ) ^ 2 * (Rr P e * e) ^ 2 := by ring
  rw [hb2, rPe] at hb1
  have hA : (2 * Am 2 k : ℕ) ≤ 2028 * k ^ 2 * P ^ 2 := by
    have : (2 : ℝ) * (Am 2 k : ℝ) ≤ 2028 * (k : ℝ) ^ 2 * (P : ℝ) ^ 2 := by linarith
    exact_mod_cast this
  unfold Am at hA
  have h2k : 2 ^ k = 2 * 2 ^ (k - 1) := by
    rw [← pow_succ']; congr 1; omega
  have hA2 : k * 2 ^ k ≤ k * (2028 * (k * P ^ 2)) := by
    calc k * 2 ^ k = 2 * (k * 2 ^ (k - 1)) := by rw [h2k]; ring
      _ ≤ 2028 * k ^ 2 * P ^ 2 := hA
      _ = k * (2028 * (k * P ^ 2)) := by ring
  have hY := Nat.le_of_mul_le_mul_left hA2 (by omega)
  -- cube: `2^k ≤ 4·2028³·k³`
  have hc1 : (2 ^ k) ^ 3 ≤ (2028 * (k * P ^ 2)) ^ 3 := Nat.pow_le_pow_left hY 3
  have hc2 : (P ^ 3) ^ 2 ≤ (2 * 2 ^ k) ^ 2 := Nat.pow_le_pow_left (by omega) 2
  have hc3 : (2028 * (k * P ^ 2)) ^ 3 = 8340725952 * k ^ 3 * (P ^ 3) ^ 2 := by ring
  have hc4 : 2 ^ k * (2 ^ k) ^ 2 ≤ 33362903808 * k ^ 3 * (2 ^ k) ^ 2 := by
    calc 2 ^ k * (2 ^ k) ^ 2 = (2 ^ k) ^ 3 := by ring
      _ ≤ 8340725952 * k ^ 3 * (P ^ 3) ^ 2 := hc3 ▸ hc1
      _ ≤ 8340725952 * k ^ 3 * (2 * 2 ^ k) ^ 2 := Nat.mul_le_mul_left _ hc2
      _ = 33362903808 * k ^ 3 * (2 ^ k) ^ 2 := by ring
  have hc5 := Nat.le_of_mul_le_mul_right hc4 (by positivity)
  have hk52 : k ≤ 52 := by
    by_contra hc
    push Not at hc
    have := growthB (k - 53)
    rw [show k - 53 + 53 = k by omega] at this
    omega
  have he26 : e ≤ 26 := by
    by_contra hc
    push Not at hc
    have h1 : 4 ^ 27 ≤ P ^ e :=
      (Nat.pow_le_pow_right (by norm_num) hc).trans (Nat.pow_le_pow_left hP4 e)
    have h2 : 2 ^ k ≤ 2 ^ 52 := Nat.pow_le_pow_right (by norm_num) hk52
    norm_num at h1 h2
    omega
  -- kernel box
  have hb := boxB_ok
  unfold boxB at hb
  simp only [List.all_eq_true, List.mem_range, List.mem_range'_1] at hb
  have hrow := hb k (by omega) e ⟨he, by omega⟩
  unfold rowB at hrow
  simp only [Bool.and_eq_true, decide_eq_true_eq] at hrow
  obtain ⟨⟨⟨hlo, hhi⟩, hcr⟩, hcr1⟩ := hrow
  set r := R106.Fam1Chk.iroot (2 ^ k) e with hr
  -- `P ∈ {r, r+1}`
  have hPr : P = r ∨ P = r + 1 := by
    by_contra hc
    push Not at hc
    rcases Nat.lt_or_ge P r with h1 | h1
    · have g := gap P e he
      have : (P + 1) ^ e ≤ r ^ e := Nat.pow_le_pow_left (by omega) e
      have : 3 * P ^ 2 + 3 * P + 1 > 4 * P := by nlinarith
      omega
    · have hm : r + 1 ≤ P - 1 := by omega
      have g := gap (P - 1) e he
      rw [show P - 1 + 1 = P by omega] at g
      have : (r + 1) ^ e ≤ (P - 1) ^ e := Nat.pow_le_pow_left hm e
      have : 3 * (P - 1) ^ 2 + 3 * (P - 1) + 1 ≥ 4 * P := by
        obtain ⟨m, hm⟩ : ∃ m, P = m + 1 := ⟨P - 1, by omega⟩
        subst hm
        simp only [Nat.add_sub_cancel]
        have : 3 ≤ m := by omega
        nlinarith
      omega
  have hcP : cellB k e P = true := by rcases hPr with h1 | h1 <;> rw [h1] <;> assumption
  unfold cellB at hcP
  simp only [dist_eq hrel] at hcP
  have g1 : (decide (2 ≤ k) && decide (3 ≤ e) && decide (e < P) &&
      decide (e * Q ≤ 12 * P) && decide (3 ≤ Q)) = true := by
    simp only [Bool.and_eq_true, decide_eq_true_eq]
    exact ⟨⟨⟨⟨hk, he⟩, hPe⟩, hQe⟩, hQ3⟩
  rw [g1] at hcP
  simp only [Bool.not_true, Bool.false_or, Bool.not_eq_true'] at hcP
  exact badB_false hcP hN

/-! ## B1C -/

theorem b1c : B1C := by
  intro k P Q h hk hN
  obtain ⟨RF, -, -⟩ := cforms13 h hN
  have hP3 := h.P3
  have hQ3 := h.Q3
  obtain ⟨hmax, rP, rPe, hQe⟩ := n1_common hk (by norm_num) (by omega) hQ3 RF.n1
  have hQ6P : Q ≤ 6 * P := by omega
  have hrel3 : 2 ^ k + P ^ 2 = Q ∨ 2 ^ k + Q = P ^ 2 ∨ P ^ 2 + Q = 2 ^ k := by
    rcases h.rel with r | r | r
    · left; simpa using r
    · right; left; simpa using r
    · right; right; simpa using r
  have h2k0 : 0 < 2 ^ k := by positivity
  have hP20 : 0 < P ^ 2 := by positivity
  have hMle : 2 ^ k ≤ P ^ 2 + Q := by omega
  have hPle : P ^ 2 ≤ 2 ^ k + Q := by omega
  -- `T ≥ 2`, `2T ≥ k`, so `K ≥ 4` and `k² ≤ 4K`
  have hT2 : 2 ≤ TF 2 P Q k 2 1 := TF_ge_two_of_e2 h.Podd (by omega) (le_refl 1)
  have hTk : k ≤ 2 * TF 2 P Q k 2 1 := by
    have hd : k / Nat.gcd k 2 ∣ TF 2 P Q k 2 1 := dvdTa 2 P Q k 2 1
    have hle := Nat.le_of_dvd (by omega) hd
    have hg : Nat.gcd k 2 ≤ 2 := Nat.le_of_dvd (by norm_num) (Nat.gcd_dvd_right k 2)
    have hm : Nat.gcd k 2 * (k / Nat.gcd k 2) = k := Nat.mul_div_cancel' (Nat.gcd_dvd_left k 2)
    have : Nat.gcd k 2 * (k / Nat.gcd k 2) ≤ 2 * (k / Nat.gcd k 2) := Nat.mul_le_mul_right _ hg
    omega
  have hg1 : 1 ≤ gF 2 P Q k 2 1 := gF_pos 2 P Q k 2 1 (by norm_num) (by omega)
  have hTK : TF 2 P Q k 2 1 ^ 2 ≤ Kc 2 P Q k 2 1 := by
    unfold Kc
    calc TF 2 P Q k 2 1 ^ 2 = 1 * TF 2 P Q k 2 1 ^ 2 := (one_mul _).symm
      _ ≤ _ := Nat.mul_le_mul_right _ hg1
  have hK4 : 4 ≤ Kc 2 P Q k 2 1 := by nlinarith
  have hKk : k ^ 2 ≤ 4 * Kc 2 P Q k 2 1 := by nlinarith
  have hK4R : (4 : ℝ) ≤ Kc 2 P Q k 2 1 := by exact_mod_cast hK4
  have hKkR : (k : ℝ) ^ 2 ≤ 4 * Kc 2 P Q k 2 1 := by exact_mod_cast hKk
  have rQ : Rr Q 1 = Q := by unfold Rr; simp
  have rP2 : Rr P 2 = (P : ℝ) / 2 := by unfold Rr; norm_num
  have hPR : (3 : ℝ) ≤ P := by exact_mod_cast hP3
  have hQR : (3 : ℝ) ≤ Q := by exact_mod_cast hQ3
  have hkR : (2 : ℝ) ≤ k := by exact_mod_cast hk
  have r2 : 0 ≤ Rr 2 k := by unfold Rr; positivity
  have hRm : Rr P 2 ≤ max (Rr P 2) (Q : ℝ) := le_max_left _ _
  have hK0 : (0 : ℝ) ≤ Kc 2 P Q k 2 1 := by linarith
  have plus := RF.plus
  rw [hmax, rQ] at plus
  rcases plus with p1 | p2 | p3
  · -- at `2^k`
    have hAm : 2 * Am 2 k ≤ k * (P ^ 2 + Q) := by
      unfold Am
      have h2k : 2 ^ k = 2 * 2 ^ (k - 1) := by
        rw [← pow_succ']; congr 1; omega
      calc 2 * (k * 2 ^ (k - 1)) = k * (2 * 2 ^ (k - 1)) := by ring
        _ = k * 2 ^ k := by rw [← h2k]
        _ ≤ k * (P ^ 2 + Q) := Nat.mul_le_mul_left k hMle
    have hAmR : 2 * (Am 2 k : ℝ) ≤ k * ((P : ℝ) ^ 2 + Q) := by exact_mod_cast hAm
    have hs0 : 0 ≤ Rr P 2 + Q := by rw [rP2]; linarith
    have e1 : 15 * (Kc 2 P Q k 2 1 : ℝ) * Rr P 2 * (Rr P 2 + Q) ≤
        15 * (Kc 2 P Q k 2 1 : ℝ) * max (Rr P 2) (Q : ℝ) * (Rr P 2 + Q) := by
      apply mul_le_mul_of_nonneg_right _ hs0
      exact mul_le_mul_of_nonneg_left hRm (by positivity)
    have hbb : ((P : ℝ) ^ 2 + Q) / 4 ≤ Rr P 2 * (Rr P 2 + Q) := by
      rw [rP2]; nlinarith
    -- `15 k² (P²+Q)/4 ≤ 15·4K·b(b+Q) ≤ 4·13·k(P²+Q)`
    have e2 : 15 * (k : ℝ) ^ 2 * (((P : ℝ) ^ 2 + Q) / 4) ≤
        4 * (15 * (Kc 2 P Q k 2 1 : ℝ) * Rr P 2 * (Rr P 2 + Q)) := by
      have : (k : ℝ) ^ 2 * (((P : ℝ) ^ 2 + Q) / 4) ≤
          (4 * Kc 2 P Q k 2 1) * (Rr P 2 * (Rr P 2 + Q)) :=
        mul_le_mul hKkR hbb (by positivity) (by positivity)
      nlinarith
    have e3 : 15 * (k : ℝ) ^ 2 * (((P : ℝ) ^ 2 + Q) / 4) ≤ 52 * k * ((P : ℝ) ^ 2 + Q) := by
      linarith
    have hpos : (0 : ℝ) < k * ((P : ℝ) ^ 2 + Q) := by positivity
    have e4 : (k * ((P : ℝ) ^ 2 + Q)) * (15 * k) ≤ (k * ((P : ℝ) ^ 2 + Q)) * 208 := by
      nlinarith
    have e5 : (15 : ℝ) * k ≤ 208 := le_of_mul_le_mul_left e4 hpos
    have hk13 : k ≤ 13 := by
      have : 15 * k ≤ 208 := by exact_mod_cast e5
      omega
    have h8192 : 2 ^ k ≤ 8192 := (Nat.pow_le_pow_right (by norm_num) hk13).trans (by norm_num)
    have hP93 : P ≤ 93 := by
      by_contra hc
      push Not at hc
      have : 94 * P ≤ P ^ 2 := by rw [pow_two]; exact Nat.mul_le_mul_right P hc
      omega
    -- kernel box
    have hb := boxC_ok
    unfold boxC at hb
    simp only [List.all_eq_true, List.mem_range] at hb
    have hc := hb k (by omega) P (by omega)
    unfold cellC at hc
    simp only [Bool.and_eq_true] at hc
    have hok : okC k P Q = true := by
      rcases hrel3 with r | r | r
      · rw [← r]; exact hc.2
      · rw [← dist_eq (Or.inl r)]; exact hc.1
      · rw [← dist_eq (Or.inr r)]; exact hc.1
    unfold okC at hok
    have g1 : (decide (2 ≤ k) && decide (3 ≤ P) && decide (3 ≤ Q) && decide (Q ≤ 6 * P)) = true := by
      simp only [Bool.and_eq_true, decide_eq_true_eq]
      exact ⟨⟨⟨hk, hP3⟩, hQ3⟩, hQ6P⟩
    rw [g1] at hok
    simp only [Bool.not_true, Bool.false_or, Bool.not_eq_true'] at hok
    exact badB_false hok hN
  · -- at `P²`: `15·K·R_max·(R₂ + Q) ≥ 15·4·(P/2)·3 > 26·2P`
    exfalso
    have hAm : (Am P 2 : ℝ) = 2 * P := by unfold Am; push_cast; ring
    rw [hAm] at p2
    have e1 : 15 * 4 * Rr P 2 * 3 ≤
        15 * (Kc 2 P Q k 2 1 : ℝ) * max (Rr P 2) (Q : ℝ) * (Rr 2 k + Q) := by
      apply mul_le_mul (mul_le_mul (mul_le_mul_of_nonneg_left hK4R (by norm_num)) hRm
        (by rw [rP2]; positivity) (by positivity)) (by linarith) (by norm_num) (by positivity)
    linarith [rP2]
  · -- at `Q`: `15·K·R_max·(R₂ + R_P) ≥ 15·4·(P/2)² > 26`
    exfalso
    have hAm : (Am Q 1 : ℝ) = 1 := by unfold Am; simp
    rw [hAm] at p3
    have e1 : 15 * 4 * Rr P 2 * Rr P 2 ≤
        15 * (Kc 2 P Q k 2 1 : ℝ) * max (Rr P 2) (Q : ℝ) * (Rr 2 k + Rr P 2) := by
      apply mul_le_mul (mul_le_mul (mul_le_mul_of_nonneg_left hK4R (by norm_num)) hRm
        (by rw [rP2]; positivity) (by positivity)) (by linarith) (by rw [rP2]; positivity)
        (by positivity)
    have hb94 : (9 : ℝ) / 4 ≤ Rr P 2 * Rr P 2 := by rw [rP2]; nlinarith
    linarith

end R106.F6B1
