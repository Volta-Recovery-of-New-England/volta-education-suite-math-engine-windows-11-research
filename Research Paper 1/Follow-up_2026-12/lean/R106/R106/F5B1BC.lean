import R106.F5B1A

/-!
# F5 cases B1B and B1C (follow-up, 2026-12-02)

`f = 1`, `k ≥ 2`, `P > e ≥ 2`. Write `b = R_P = P/e > 1 ≥ R₂`. Then `R_max = max(b, Q)` and
`R_med = min(b, Q)`, so (N1) gives `115·e·Q ≤ 589·P`; hence `Q < P^e` and `Q = |2^k − P^e|`.

* B1B (`e ≥ 3`): `Q < 2P`, so `P^e < 2^(k+1)`. (N2−) at `2^k` gives `2^k ≤ 192·k·P²`, and with
  `P³ < 2^(k+1)` this gives `2^k ≤ 28311552·k³`, so `k ≤ 40`. Also `P < 2^((k+1)/e + 1)`.
* B1C (`e = 2`): `T ≥ 2` and `2T ≥ k`, so `K ≥ 4` and `4K ≥ k²`. (N2+) fails at `P²` and at `Q`;
  at `2^k`, with `2^k ≤ P² + Q`, it gives `467·k ≤ 5632`, so `k ≤ 12`, and then `P ≤ 65`.

The remaining boxes are checked in the kernel.
-/

namespace R106.F5B1BC
open R106.ClosedF2 R106.Unique R106.F5Glue R106.F5Sym R106.F5Base R106.F5Top R106.F5Split
open R106.F5Kit R106.F5B1A

/-! ## Kernel boxes -/

/-- One cell of the B1B box: the candidate `Q = |2^k − P^e|`. -/
def cellB (k e P : ℕ) : Bool :=
  let M := 2 ^ k
  let N := P ^ e
  let Q := if M ≤ N then N - M else M - N
  !(2 ≤ k && 3 ≤ e && e < P && 115 * e * Q ≤ 589 * P && 3 ≤ Q) || !(necB k P e Q 1)

def boxB : Bool :=
  (List.range 41).all fun k => (List.range' 3 24).all fun e =>
    (List.range (2 ^ ((k + 1) / e + 1))).all fun P => cellB k e P

set_option maxRecDepth 100000 in
theorem boxB_ok : boxB = true := by decide +kernel

/-- One cell of the B1C box. -/
def cellC (k P : ℕ) : Bool :=
  let M := 2 ^ k
  let N := P ^ 2
  let Q := if M ≤ N then N - M else M - N
  !(2 ≤ k && 3 ≤ P && 3 ≤ Q) || !(necB k P 2 Q 1)

def boxC : Bool := (List.range 13).all fun k => (List.range 66).all fun P => cellC k P

set_option maxRecDepth 100000 in
theorem boxC_ok : boxC = true := by decide +kernel

/-! ## Real-number helpers -/

lemma med3_eq {a b c : ℝ} (hab : a ≤ b) (hac : a ≤ c) : med3 a b c = min b c := by
  unfold med3
  rw [min_eq_left hab, max_eq_right hab]
  exact max_eq_right (le_min hab hac)

lemma max3_eq {a b c : ℝ} (hab : a ≤ b) : max a (max b c) = max b c :=
  max_eq_right (hab.trans (le_max_left _ _))

/-- Common start for B1 with `e < P`: `R_max = max(b, Q)`, `R_med = min(b, Q)`,
and (N1) gives `115·e·Q ≤ 589·P`. -/
lemma n1_common {k P e Q : ℕ} (hk : 2 ≤ k) (he : 1 ≤ e) (hPe : e < P) (hQ3 : 3 ≤ Q)
    (n1 : 115 * Rmax 2 P Q k e 1 ≤ 589 * Rmed 2 P Q k e 1) :
    Rmax 2 P Q k e 1 = max (Rr P e) (Q : ℝ) ∧ 1 < Rr P e ∧ Rr P e * e = P ∧
      115 * e * Q ≤ 589 * P := by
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
    unfold Rmax; rw [rQ, max3_eq (by linarith)]
  have hmed : Rmed 2 P Q k e 1 = min (Rr P e) (Q : ℝ) := by
    unfold Rmed; rw [rQ, med3_eq (by linarith) (by linarith)]
  rw [hmax, hmed] at n1
  have h1 : 115 * (Q : ℝ) ≤ 589 * Rr P e :=
    calc 115 * (Q : ℝ) ≤ 115 * max (Rr P e) (Q : ℝ) := by
          have := le_max_right (Rr P e) (Q : ℝ); linarith
      _ ≤ 589 * min (Rr P e) (Q : ℝ) := n1
      _ ≤ 589 * Rr P e := by have := min_le_left (Rr P e) (Q : ℝ); linarith
  have h2 : (115 * e * Q : ℝ) ≤ 589 * P := by
    rw [← rPe]
    have : (0 : ℝ) ≤ e := by linarith
    nlinarith
  refine ⟨hmax, rP, rPe, ?_⟩
  exact_mod_cast h2

/-- The relation for `f = 1` once `Q < P^e`: `Q = |2^k − P^e|`. -/
lemma rel_diff {k P e Q : ℕ} (h : CB k P e Q 1) (hQ : Q < P ^ e) :
    2 ^ k + Q = P ^ e ∨ P ^ e + Q = 2 ^ k := by
  rcases h.rel with r | r | r
  · exfalso
    have r' : 2 ^ k + P ^ e = Q := by simpa using r
    have : P ^ e ≤ Q := r' ▸ Nat.le_add_left _ _
    exact absurd hQ (Nat.not_lt.mpr this)
  · left; simpa using r
  · right; simpa using r

lemma diff_eq {M N Q : ℕ} (h : M + Q = N ∨ N + Q = M) :
    (if M ≤ N then N - M else M - N) = Q := by
  split_ifs <;> omega

/-! ## B1B -/

lemma growthB : ∀ n, 28311552 * (n + 41) ^ 3 < 2 ^ (n + 41) := by
  intro n
  induction n with
  | zero => norm_num
  | succ n ih =>
    have hm := cube_succ_le (m := n + 41) (by omega)
    rw [show n + 1 + 41 = (n + 41) + 1 by ring]
    calc 28311552 * (n + 41 + 1) ^ 3 ≤ 28311552 * (2 * (n + 41) ^ 3) := Nat.mul_le_mul_left _ hm
      _ = 2 * (28311552 * (n + 41) ^ 3) := by ring
      _ < 2 * 2 ^ (n + 41) := by omega
      _ = 2 ^ (n + 41 + 1) := by ring

theorem b1b : B1B := by
  intro k P e Q h hk he hPe hN
  obtain ⟨RF, -, hKb⟩ := cforms h hN
  have hP3 := h.P3
  have hQ3 := h.Q3
  obtain ⟨hmax, rP, rPe, hQe⟩ := n1_common hk (by omega) hPe hQ3 RF.n1
  -- `Q < 2P`
  have hQ2P : Q < 2 * P := by
    have : 115 * 3 * Q ≤ 115 * e * Q := Nat.mul_le_mul_right Q (Nat.mul_le_mul_left 115 he)
    omega
  have hP3e : P ^ 3 ≤ P ^ e := Nat.pow_le_pow_right (by omega) he
  have h9P : 9 * P ≤ P ^ 3 := by
    have h3 : 3 * P ≤ P * P := Nat.mul_le_mul_right P hP3
    have : 9 * P ≤ P * P * P := by nlinarith
    calc 9 * P ≤ P * P * P := this
      _ = P ^ 3 := by ring
  have hrel := rel_diff h (by omega)
  -- `P^e < 2^(k+1)`
  have hN2 : P ^ e < 2 * 2 ^ k := by omega
  -- `P < 2^((k+1)/e + 1)`
  have hPb : P < 2 ^ ((k + 1) / e + 1) := by
    by_contra hc
    push Not at hc
    have h1 : (2 ^ ((k + 1) / e + 1)) ^ e ≤ P ^ e := Nat.pow_le_pow_left hc e
    rw [← pow_mul] at h1
    have h2 : k + 1 ≤ ((k + 1) / e + 1) * e := by
      have := Nat.div_add_mod (k + 1) e
      have := Nat.mod_lt (k + 1) (show 0 < e by omega)
      nlinarith
    have h3 : 2 ^ (k + 1) ≤ 2 ^ (((k + 1) / e + 1) * e) := Nat.pow_le_pow_right (by norm_num) h2
    rw [pow_succ] at h3
    omega
  -- (N2−) at `2^k`: `2^k ≤ 192·k·P²`
  have np := RF.np
  rw [hmax] at np
  have rQ : Rr Q 1 = Q := by unfold Rr; simp
  rw [rQ] at np
  have heR : (3 : ℝ) ≤ e := by exact_mod_cast he
  have hQR : (115 * e * Q : ℝ) ≤ 589 * P := by exact_mod_cast hQe
  have hQb : (115 : ℝ) * Q ≤ 589 * Rr P e := by
    rw [← rPe] at hQR
    have : (0 : ℝ) < e := by linarith
    nlinarith
  have hmaxb : max (Rr P e) (Q : ℝ) ≤ 589 / 115 * Rr P e :=
    max_le (by linarith) (by linarith)
  have hsumb : Rr P e + Q ≤ 704 / 115 * Rr P e := by linarith
  have hKn : Kc 2 P Q k e 1 ≤ (k * e) ^ 2 := hKb.trans (Kb_f1_le k e (by omega) (by omega))
  have hK : (Kc 2 P Q k e 1 : ℝ) ≤ ((k : ℝ) * e) ^ 2 := by exact_mod_cast hKn
  have hb0 : 0 ≤ Rr P e := by linarith
  have hb1 : 352 * (Kc 2 P Q k e 1 : ℝ) * max (Rr P e) (Q : ℝ) * (Rr P e + Q) ≤
      352 * ((k : ℝ) * e) ^ 2 * (589 / 115 * Rr P e) * (704 / 115 * Rr P e) := by
    apply mul_le_mul (mul_le_mul (mul_le_mul_of_nonneg_left hK (by norm_num)) hmaxb
      (le_max_of_le_left hb0) (by positivity)) hsumb (by positivity) (by positivity)
  have hb2 : 352 * ((k : ℝ) * e) ^ 2 * (589 / 115 * Rr P e) * (704 / 115 * Rr P e) =
      145958912 / 13225 * (k : ℝ) ^ 2 * (Rr P e * e) ^ 2 := by ring
  rw [hb2, rPe] at hb1
  have hA : (1520875 * Am 2 k : ℕ) ≤ 145958912 * k ^ 2 * P ^ 2 := by
    have : (1520875 : ℝ) * (Am 2 k : ℝ) ≤ 145958912 * (k : ℝ) ^ 2 * (P : ℝ) ^ 2 := by
      nlinarith
    exact_mod_cast this
  unfold Am at hA
  have hA2 : k * (1520875 * 2 ^ (k - 1)) ≤ k * (145958912 * (k * P ^ 2)) := by
    calc k * (1520875 * 2 ^ (k - 1)) = 1520875 * (k * 2 ^ (k - 1)) := by ring
      _ ≤ 145958912 * k ^ 2 * P ^ 2 := hA
      _ = k * (145958912 * (k * P ^ 2)) := by ring
  have hA3 := Nat.le_of_mul_le_mul_left hA2 (by omega)
  have h2k : 2 ^ k = 2 * 2 ^ (k - 1) := by
    rw [← pow_succ']; congr 1; omega
  have hY : 2 ^ k ≤ 192 * (k * P ^ 2) := by omega
  -- cube: `2^k ≤ 28311552·k³`
  have hc1 : (2 ^ k) ^ 3 ≤ (192 * (k * P ^ 2)) ^ 3 := Nat.pow_le_pow_left hY 3
  have hc2 : (P ^ 3) ^ 2 ≤ (2 * 2 ^ k) ^ 2 := Nat.pow_le_pow_left (by omega) 2
  have hc3 : (192 * (k * P ^ 2)) ^ 3 = 7077888 * k ^ 3 * (P ^ 3) ^ 2 := by ring
  have hc4 : 2 ^ k * (2 ^ k) ^ 2 ≤ 28311552 * k ^ 3 * (2 ^ k) ^ 2 := by
    calc 2 ^ k * (2 ^ k) ^ 2 = (2 ^ k) ^ 3 := by ring
      _ ≤ 7077888 * k ^ 3 * (P ^ 3) ^ 2 := hc3 ▸ hc1
      _ ≤ 7077888 * k ^ 3 * (2 * 2 ^ k) ^ 2 := Nat.mul_le_mul_left _ hc2
      _ = 28311552 * k ^ 3 * (2 ^ k) ^ 2 := by ring
  have hc5 := Nat.le_of_mul_le_mul_right hc4 (by positivity)
  have hk40 : k ≤ 40 := by
    by_contra hc
    push Not at hc
    have := growthB (k - 41)
    rw [show k - 41 + 41 = k by omega] at this
    omega
  have he26 : e ≤ 26 := by
    by_contra hc
    push Not at hc
    have h1 : 3 ^ 27 ≤ P ^ e :=
      (Nat.pow_le_pow_right (by norm_num) hc).trans (Nat.pow_le_pow_left hP3 e)
    have h2 : 2 ^ k ≤ 2 ^ 40 := Nat.pow_le_pow_right (by norm_num) hk40
    norm_num at h1 h2
    omega
  -- kernel box
  have hb := boxB_ok
  unfold boxB at hb
  simp only [List.all_eq_true, List.mem_range, List.mem_range'_1] at hb
  have hc := hb k (by omega) e ⟨he, by omega⟩ P hPb
  unfold cellB at hc
  simp only [diff_eq hrel] at hc
  have g1 : (decide (2 ≤ k) && decide (3 ≤ e) && decide (e < P) &&
      decide (115 * e * Q ≤ 589 * P) && decide (3 ≤ Q)) = true := by
    simp only [Bool.and_eq_true, decide_eq_true_eq]
    exact ⟨⟨⟨⟨hk, he⟩, hPe⟩, hQe⟩, hQ3⟩
  rw [g1] at hc
  simp only [Bool.not_true, Bool.false_or, Bool.not_eq_true'] at hc
  exact necB_false hc hN

/-! ## B1C -/

theorem b1c : B1C := by
  intro k P Q h hk hN
  obtain ⟨RF, -, -⟩ := cforms h hN
  have hP3 := h.P3
  have hQ3 := h.Q3
  obtain ⟨hmax, rP, rPe, hQe⟩ := n1_common hk (by norm_num) (by omega) hQ3 RF.n1
  have hQ3P : Q < 3 * P := by omega
  have hPP : 3 * P ≤ P ^ 2 := by rw [pow_two]; exact Nat.mul_le_mul_right P hP3
  have hrel := rel_diff h (by omega)
  have hMle : 2 ^ k ≤ P ^ 2 + Q := by omega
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
    have e1 : 467 * (Kc 2 P Q k 2 1 : ℝ) * Rr P 2 * (Rr P 2 + Q) ≤
        467 * (Kc 2 P Q k 2 1 : ℝ) * max (Rr P 2) (Q : ℝ) * (Rr P 2 + Q) := by
      apply mul_le_mul_of_nonneg_right _ hs0
      exact mul_le_mul_of_nonneg_left hRm (by positivity)
    have hbb : ((P : ℝ) ^ 2 + Q) / 4 ≤ Rr P 2 * (Rr P 2 + Q) := by
      rw [rP2]; nlinarith
    -- `467 k² (P²+Q)/4 ≤ 467·4K·b(b+Q) ≤ 4·352·k(P²+Q)`
    have e2 : 467 * (k : ℝ) ^ 2 * (((P : ℝ) ^ 2 + Q) / 4) ≤
        4 * (467 * (Kc 2 P Q k 2 1 : ℝ) * Rr P 2 * (Rr P 2 + Q)) := by
      have : (k : ℝ) ^ 2 * (((P : ℝ) ^ 2 + Q) / 4) ≤
          (4 * Kc 2 P Q k 2 1) * (Rr P 2 * (Rr P 2 + Q)) :=
        mul_le_mul hKkR hbb (by positivity) (by positivity)
      nlinarith
    have e3 : 467 * (k : ℝ) ^ 2 * (((P : ℝ) ^ 2 + Q) / 4) ≤ 1408 * k * ((P : ℝ) ^ 2 + Q) := by
      linarith
    have hpos : (0 : ℝ) < k * ((P : ℝ) ^ 2 + Q) := by positivity
    have e4 : (k * ((P : ℝ) ^ 2 + Q)) * (467 * k) ≤ (k * ((P : ℝ) ^ 2 + Q)) * 5632 := by
      nlinarith
    have e5 : (467 : ℝ) * k ≤ 5632 := le_of_mul_le_mul_left e4 hpos
    have hk12 : k ≤ 12 := by
      have : 467 * k ≤ 5632 := by exact_mod_cast e5
      omega
    have h4096 : 2 ^ k ≤ 2 ^ 12 := Nat.pow_le_pow_right (by norm_num) hk12
    have hP65 : P ≤ 65 := by
      by_contra hc
      push Not at hc
      have : 66 * P ≤ P ^ 2 := by rw [pow_two]; exact Nat.mul_le_mul_right P hc
      have : P ^ 2 ≤ 2 ^ k + Q := by omega
      norm_num at h4096
      omega
    -- kernel box
    have hb := boxC_ok
    unfold boxC at hb
    simp only [List.all_eq_true, List.mem_range] at hb
    have hc := hb k (by omega) P (by omega)
    unfold cellC at hc
    simp only [diff_eq hrel] at hc
    have g1 : (decide (2 ≤ k) && decide (3 ≤ P) && decide (3 ≤ Q)) = true := by
      simp only [Bool.and_eq_true, decide_eq_true_eq]
      exact ⟨⟨hk, hP3⟩, hQ3⟩
    rw [g1] at hc
    simp only [Bool.not_true, Bool.false_or, Bool.not_eq_true'] at hc
    exact necB_false hc hN
  · -- at `P²`: `467·K·R_max·(R₂ + Q) ≥ 467·4·(P/2)·3 > 704·2P`
    exfalso
    have hAm : (Am P 2 : ℝ) = 2 * P := by unfold Am; push_cast; ring
    rw [hAm] at p2
    have e1 : 467 * 4 * Rr P 2 * 3 ≤
        467 * (Kc 2 P Q k 2 1 : ℝ) * max (Rr P 2) (Q : ℝ) * (Rr 2 k + Q) := by
      apply mul_le_mul (mul_le_mul (mul_le_mul_of_nonneg_left hK4R (by norm_num)) hRm
        (by rw [rP2]; positivity) (by positivity)) (by linarith) (by norm_num) (by positivity)
    linarith [rP2]
  · -- at `Q`: `467·K·R_max·(R₂ + R_P) ≥ 467·4·(P/2)² > 704`
    exfalso
    have hAm : (Am Q 1 : ℝ) = 1 := by unfold Am; simp
    rw [hAm] at p3
    have e1 : 467 * 4 * Rr P 2 * Rr P 2 ≤
        467 * (Kc 2 P Q k 2 1 : ℝ) * max (Rr P 2) (Q : ℝ) * (Rr 2 k + Rr P 2) := by
      apply mul_le_mul (mul_le_mul (mul_le_mul_of_nonneg_left hK4R (by norm_num)) hRm
        (by rw [rP2]; positivity) (by positivity)) (by linarith) (by rw [rP2]; positivity)
        (by positivity)
    have hb94 : (9 : ℝ) / 4 ≤ Rr P 2 * Rr P 2 := by rw [rP2]; nlinarith
    linarith

end R106.F5B1BC
