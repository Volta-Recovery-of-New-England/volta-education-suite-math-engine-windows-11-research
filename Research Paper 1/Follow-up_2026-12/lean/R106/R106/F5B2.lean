import R106.F5B1A

/-!
# F5 case B2 (follow-up, 2026-12-02)

`k = 1`, members `2, P^e, Q^f` with `e, f ≥ 2`, labelled so that `Q/f ≤ P/e`; the relation is
`|P^e − Q^f| = 2`, and `K ≤ Kb 1 e f = lcm(e,f)² ≤ (ef)²`.

* `B2a` (`P < 2e`): `R_max = 2`, (N2−) at both odd members gives `115·P^(e−1) ≤ 2816·e·f²` and
  `115·Q^(f−1) ≤ 2816·e²·f`, so `e, f ≤ 10`; box over `(e, f, P)`, `Q` from the relation.
* `B2b` (`P ≥ 2e`, `Q < 2f`): `R_max = R_P`, `R_med = 2`; (N1) gives `115 P ≤ 1178 e`, (N2−) gives
  `115·P^(e−2) ≤ 1408 f²` and `115³·Q^(f−1) ≤ 583835648·e²·f`, so `e, f ≤ 13`; box over
  `(f, Q, e)`, `P` from the relation.
* `B2c` (`Q ≥ 2f`): `e > f` and `e = f` are impossible by the relation, so `e < f`; (N1) gives
  `(115 f)^f · P^(f−e) ≤ 2·(589 e)^f` (hence `115 f < 589 e`), (N2−) at `P^e` gives
  `115·e³·P^(e−3) ≤ 704·Kb 1 e f` for `e ≥ 3`, hence `e ≤ 15`. Both conditions are monotone in `P`;
  a kernel-computed cap `pb e f` at which they fail bounds `P`; box over `(e, f, P)`.
-/

namespace R106.F5B2
open R106.ClosedF2 R106.Unique R106.F5Glue R106.F5Sym R106.F5Base R106.F5Top R106.F5Split
open R106.F5Kit R106.Fam1Chk

/-! ## Common helpers -/

lemma grow (a b n0 : ℕ) (hn0 : 4 ≤ n0) (h0 : a * n0 ^ 3 < b * 3 ^ n0) :
    ∀ n, n0 ≤ n → a * n ^ 3 < b * 3 ^ n := by
  intro n hn
  induction n, hn using Nat.le_induction with
  | base => exact h0
  | succ m _ ih =>
    have hc := R106.F5B1A.cube_succ_le (m := m) (by omega)
    calc a * (m + 1) ^ 3 ≤ a * (2 * m ^ 3) := Nat.mul_le_mul_left _ hc
      _ = 2 * (a * m ^ 3) := by ring
      _ ≤ 3 * (a * m ^ 3) := by omega
      _ < 3 * (b * 3 ^ m) := by omega
      _ = b * 3 ^ (m + 1) := by ring

lemma Kb1_le (e f : ℕ) (he : 1 ≤ e) (hf : 1 ≤ f) : Kb 1 e f ≤ (e * f) ^ 2 := by
  unfold Kb Gb
  simp only [true_or, ite_true, mul_one, Nat.lcm_one_left]
  exact Nat.pow_le_pow_left (Nat.le_of_dvd (Nat.mul_pos (by omega) (by omega))
    (Nat.lcm_dvd (dvd_mul_right e f) (dvd_mul_left f e))) 2

lemma ef2 {P e Q f : ℕ} (h : CB 1 P e Q f) : 2 ≤ e ∧ 2 ≤ f := by
  have := h.cls; have := h.he; have := h.hf; omega

lemma rel2 {P e Q f : ℕ} (h : CB 1 P e Q f) : Q ^ f = P ^ e + 2 ∨ P ^ e = Q ^ f + 2 := by
  have h1 : P ≤ P ^ e := Nat.le_self_pow (by have := h.he; omega) P
  have h3 := h.P3
  rcases h.rel with r | r | r
  · left; rw [pow_one] at r; omega
  · right; rw [pow_one] at r; omega
  · rw [pow_one] at r; omega

lemma rr2 : Rr 2 1 = 2 := by unfold Rr; norm_num

lemma rr_le {P e Q f : ℕ} (he : 1 ≤ e) (hf : 1 ≤ f) (h : Q * e ≤ P * f) : Rr Q f ≤ Rr P e := by
  unfold Rr
  rw [div_le_div_iff₀ (Nat.cast_pos.mpr (by omega)) (Nat.cast_pos.mpr (by omega))]
  exact_mod_cast h

lemma two_le_rr {P e : ℕ} (he : 1 ≤ e) (h : 2 * e ≤ P) : 2 ≤ Rr P e := by
  unfold Rr
  rw [le_div_iff₀ (Nat.cast_pos.mpr (by omega))]
  exact_mod_cast h

lemma rr_lt_two {P e : ℕ} (he : 1 ≤ e) (h : P < 2 * e) : Rr P e < 2 := by
  unfold Rr
  rw [div_lt_iff₀ (Nat.cast_pos.mpr (by omega))]
  exact_mod_cast h

lemma rr_mul {P e : ℕ} (he : 1 ≤ e) : Rr P e * e = P := by
  unfold Rr
  have : (e : ℝ) ≠ 0 := by exact_mod_cast (show e ≠ 0 by omega)
  field_simp

lemma rr_nonneg (P e : ℕ) : 0 ≤ Rr P e := by unfold Rr; positivity

/-- From the rootOk box entry to `¬ Nec`. -/
lemma of_root {M e p : ℕ} {g : ℕ → Bool} (h : rootOk M e g = true) (hp : p ^ e = M) (he : 1 ≤ e) :
    g p = true :=
  R106.Fam1Red.rootOk_sound M e g h p hp (by omega)

/-! ## B2a -/

def boxA : Bool :=
  (List.range 11).all fun e => (List.range 11).all fun f => (List.range 20).all fun P =>
    !(2 ≤ e && 2 ≤ f && 3 ≤ P && P < 2 * e) ||
      (rootOk (P ^ e + 2) f (fun Q => !necB 1 P e Q f) &&
        rootOk (P ^ e - 2) f (fun Q => !necB 1 P e Q f))

set_option maxRecDepth 100000 in
theorem boxA_ok : boxA = true := by decide +kernel

/-- `115·m^(m−1)`-type bound: `115·3^(m−1) ≤ 2816·m³` forces `m ≤ 10`. -/
lemma le10 {m : ℕ} (_hm : 1 ≤ m) (h : 115 * 3 ^ (m - 1) ≤ 2816 * m ^ 3) : m ≤ 10 := by
  by_contra hc
  have g := grow 8448 115 11 (by norm_num) (by norm_num) m (by omega)
  have h3 : 3 ^ m = 3 * 3 ^ (m - 1) := by rw [← pow_succ']; congr 1; omega
  omega

theorem b2a : B2a := by
  intro P e Q f h hl hP2e hN
  obtain ⟨RF, -, hKb⟩ := cforms h hN
  obtain ⟨he, hf⟩ := ef2 h
  have hP3 := h.P3
  have hQ3 := h.Q3
  set K := Kc 2 P Q 1 e f with hKdef
  have hK0 : (0 : ℝ) ≤ K := by positivity
  have hRp : Rr P e < 2 := rr_lt_two (by omega) hP2e
  have hRq : Rr Q f ≤ Rr P e := rr_le (by omega) (by omega) hl
  have hRq0 := rr_nonneg Q f
  have hRp0 := rr_nonneg P e
  have hmax : Rmax 2 P Q 1 e f = 2 := by
    unfold Rmax; rw [rr2]; exact max_eq_left (max_le hRp.le (hRq.trans hRp.le))
  have nq := RF.nq
  have ns := RF.ns
  rw [hmax, rr2] at nq ns
  have nq' : (115 * Am P e : ℕ) ≤ 2816 * K := by
    have : 115 * (Am P e : ℝ) ≤ 2816 * (K : ℝ) := by
      nlinarith [mul_nonneg hK0 (by linarith : (0 : ℝ) ≤ 2 - Rr Q f)]
    exact_mod_cast this
  have ns' : (115 * Am Q f : ℕ) ≤ 2816 * K := by
    have : 115 * (Am Q f : ℝ) ≤ 2816 * (K : ℝ) := by
      nlinarith [mul_nonneg hK0 (by linarith : (0 : ℝ) ≤ 2 - Rr P e)]
    exact_mod_cast this
  have hKn : K ≤ (e * f) ^ 2 := hKb.trans (Kb1_le e f (by omega) (by omega))
  unfold Am at nq' ns'
  have hA : 115 * P ^ (e - 1) ≤ 2816 * (e * f ^ 2) := by
    have : e * (115 * P ^ (e - 1)) ≤ e * (2816 * (e * f ^ 2)) := by
      calc e * (115 * P ^ (e - 1)) = 115 * (e * P ^ (e - 1)) := by ring
        _ ≤ 2816 * K := nq'
        _ ≤ 2816 * (e * f) ^ 2 := Nat.mul_le_mul_left _ hKn
        _ = e * (2816 * (e * f ^ 2)) := by ring
    exact Nat.le_of_mul_le_mul_left this (by omega)
  have hB : 115 * Q ^ (f - 1) ≤ 2816 * (e ^ 2 * f) := by
    have : f * (115 * Q ^ (f - 1)) ≤ f * (2816 * (e ^ 2 * f)) := by
      calc f * (115 * Q ^ (f - 1)) = 115 * (f * Q ^ (f - 1)) := by ring
        _ ≤ 2816 * K := ns'
        _ ≤ 2816 * (e * f) ^ 2 := Nat.mul_le_mul_left _ hKn
        _ = f * (2816 * (e ^ 2 * f)) := by ring
    exact Nat.le_of_mul_le_mul_left this (by omega)
  have h3P : 3 ^ (e - 1) ≤ P ^ (e - 1) := Nat.pow_le_pow_left hP3 _
  have h3Q : 3 ^ (f - 1) ≤ Q ^ (f - 1) := Nat.pow_le_pow_left hQ3 _
  have hef : e ≤ 10 ∧ f ≤ 10 := by
    rcases le_total e f with hle | hle
    · have : e ^ 2 * f ≤ f ^ 3 := by
        calc e ^ 2 * f ≤ f ^ 2 * f := Nat.mul_le_mul_right _ (Nat.pow_le_pow_left hle 2)
          _ = f ^ 3 := by ring
      have := le10 (m := f) (by omega) (by
        calc 115 * 3 ^ (f - 1) ≤ 115 * Q ^ (f - 1) := Nat.mul_le_mul_left _ h3Q
          _ ≤ 2816 * (e ^ 2 * f) := hB
          _ ≤ 2816 * f ^ 3 := Nat.mul_le_mul_left _ this)
      omega
    · have : e * f ^ 2 ≤ e ^ 3 := by
        calc e * f ^ 2 ≤ e * e ^ 2 := Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hle 2)
          _ = e ^ 3 := by ring
      have := le10 (m := e) (by omega) (by
        calc 115 * 3 ^ (e - 1) ≤ 115 * P ^ (e - 1) := Nat.mul_le_mul_left _ h3P
          _ ≤ 2816 * (e * f ^ 2) := hA
          _ ≤ 2816 * e ^ 3 := Nat.mul_le_mul_left _ this)
      omega
  -- kernel box
  have hb := boxA_ok
  unfold boxA at hb
  simp only [List.all_eq_true, List.mem_range] at hb
  have hc := hb e (by omega) f (by omega) P (by omega)
  have g1 : (decide (2 ≤ e) && decide (2 ≤ f) && decide (3 ≤ P) && decide (P < 2 * e)) = true := by
    simp; omega
  rw [g1] at hc
  simp only [Bool.not_true, Bool.false_or, Bool.and_eq_true] at hc
  obtain ⟨c1, c2⟩ := hc
  rcases rel2 h with r | r
  · have := of_root c1 r (by omega)
    simp only [Bool.not_eq_true'] at this
    exact necB_false this hN
  · have := of_root c2 (show Q ^ f = P ^ e - 2 by omega) (by omega)
    simp only [Bool.not_eq_true'] at this
    exact necB_false this hN

/-! ## B2b -/

def boxB : Bool :=
  (List.range 14).all fun f => (List.range 26).all fun Q => (List.range 14).all fun e =>
    !(2 ≤ e && 2 ≤ f && 3 ≤ Q && Q < 2 * f) ||
      (rootOk (Q ^ f + 2) e (fun P => !necB 1 P e Q f) &&
        rootOk (Q ^ f - 2) e (fun P => !necB 1 P e Q f))

set_option maxRecDepth 100000 in
theorem boxB_ok : boxB = true := by decide +kernel

theorem b2b : B2b := by
  intro P e Q f h hl hP2e hQ2f hN
  obtain ⟨RF, -, hKb⟩ := cforms h hN
  obtain ⟨he, hf⟩ := ef2 h
  have hP3 := h.P3
  have hQ3 := h.Q3
  set K := Kc 2 P Q 1 e f with hKdef
  have hK0 : (0 : ℝ) ≤ K := by positivity
  have hRp : 2 ≤ Rr P e := two_le_rr (by omega) hP2e
  have hRq : Rr Q f < 2 := rr_lt_two (by omega) hQ2f
  have hRq0 := rr_nonneg Q f
  have hRp0 := rr_nonneg P e
  have hRe := rr_mul (P := P) (by omega : 1 ≤ e)
  have he0 : (0 : ℝ) ≤ e := by positivity
  have hmax : Rmax 2 P Q 1 e f = Rr P e := by
    unfold Rmax; rw [rr2, max_eq_left (by linarith : Rr Q f ≤ Rr P e), max_eq_right hRp]
  have hmed : Rmed 2 P Q 1 e f = 2 := by
    unfold Rmed med3
    rw [rr2, min_eq_left hRp, max_eq_right hRp, min_eq_right (by linarith : Rr Q f ≤ Rr P e),
      max_eq_left hRq.le]
  have n1 := RF.n1
  rw [hmax, hmed] at n1
  have hP115 : 115 * P ≤ 1178 * e := by
    have : (115 : ℝ) * P ≤ 1178 * e := by
      have := mul_le_mul_of_nonneg_right n1 he0
      calc (115 : ℝ) * P = 115 * Rr P e * e := by rw [mul_assoc, hRe]
        _ ≤ 589 * 2 * e := this
        _ = 1178 * e := by ring
    exact_mod_cast this
  have nq := RF.nq
  have ns := RF.ns
  rw [hmax, rr2] at nq ns
  have nq' : (115 * Am P e * e : ℕ) ≤ 1408 * K * P := by
    have t1 : 115 * (Am P e : ℝ) ≤ 1408 * K * Rr P e := by
      nlinarith [mul_nonneg (mul_nonneg hK0 hRp0) (by linarith : (0 : ℝ) ≤ 2 - Rr Q f)]
    have : 115 * (Am P e : ℝ) * e ≤ 1408 * K * P := by
      calc 115 * (Am P e : ℝ) * e ≤ 1408 * K * Rr P e * e := mul_le_mul_of_nonneg_right t1 he0
        _ = 1408 * K * P := by rw [mul_assoc (1408 * (K : ℝ)), hRe]
    exact_mod_cast this
  have ns' : (115 ^ 3 * Am Q f : ℕ) ≤ 583835648 * K := by
    have hP115R : (115 : ℝ) * Rr P e ≤ 1178 := by linarith
    have hprod : (115 * Rr P e) * (115 * (2 + Rr P e)) ≤ 1178 * 1408 :=
      mul_le_mul hP115R (by linarith) (by positivity) (by norm_num)
    have : (115 : ℝ) ^ 3 * (Am Q f : ℝ) ≤ 583835648 * K := by
      have h1 : (115 : ℝ) ^ 3 * (Am Q f : ℝ) ≤ 115 ^ 2 * (352 * K * Rr P e * (2 + Rr P e)) := by
        nlinarith
      have h2 : (115 : ℝ) ^ 2 * (352 * K * Rr P e * (2 + Rr P e)) =
          352 * K * ((115 * Rr P e) * (115 * (2 + Rr P e))) := by ring
      have h3 : 352 * (K : ℝ) * ((115 * Rr P e) * (115 * (2 + Rr P e))) ≤
          352 * K * (1178 * 1408) := mul_le_mul_of_nonneg_left hprod (by positivity)
      nlinarith
    exact_mod_cast this
  have hKn : K ≤ (e * f) ^ 2 := hKb.trans (Kb1_le e f (by omega) (by omega))
  unfold Am at nq' ns'
  have hA : 115 * P ^ (e - 2) ≤ 1408 * f ^ 2 := by
    have hpe : P ^ (e - 1) = P ^ (e - 2) * P := by rw [← pow_succ]; congr 1; omega
    have : (e ^ 2 * P) * (115 * P ^ (e - 2)) ≤ (e ^ 2 * P) * (1408 * f ^ 2) := by
      calc (e ^ 2 * P) * (115 * P ^ (e - 2)) = 115 * (e * P ^ (e - 1)) * e := by rw [hpe]; ring
        _ ≤ 1408 * K * P := nq'
        _ ≤ 1408 * (e * f) ^ 2 * P := Nat.mul_le_mul_right _ (Nat.mul_le_mul_left _ hKn)
        _ = (e ^ 2 * P) * (1408 * f ^ 2) := by ring
    exact Nat.le_of_mul_le_mul_left this (Nat.mul_pos (by positivity) (by omega))
  have hB : 115 ^ 3 * Q ^ (f - 1) ≤ 583835648 * (e ^ 2 * f) := by
    have : f * (115 ^ 3 * Q ^ (f - 1)) ≤ f * (583835648 * (e ^ 2 * f)) := by
      calc f * (115 ^ 3 * Q ^ (f - 1)) = 115 ^ 3 * (f * Q ^ (f - 1)) := by ring
        _ ≤ 583835648 * K := ns'
        _ ≤ 583835648 * (e * f) ^ 2 := Nat.mul_le_mul_left _ hKn
        _ = f * (583835648 * (e ^ 2 * f)) := by ring
    exact Nat.le_of_mul_le_mul_left this (by omega)
  have h3P : 3 ^ (e - 2) ≤ P ^ (e - 2) := Nat.pow_le_pow_left hP3 _
  have h3Q : 3 ^ (f - 1) ≤ Q ^ (f - 1) := Nat.pow_le_pow_left hQ3 _
  have hef : e ≤ 13 ∧ f ≤ 13 := by
    rcases le_total e f with hle | hle
    · have hf3 : e ^ 2 * f ≤ f ^ 3 := by
        calc e ^ 2 * f ≤ f ^ 2 * f := Nat.mul_le_mul_right _ (Nat.pow_le_pow_left hle 2)
          _ = f ^ 3 := by ring
      have hm : 115 ^ 3 * 3 ^ (f - 1) ≤ 583835648 * f ^ 3 :=
        calc 115 ^ 3 * 3 ^ (f - 1) ≤ 115 ^ 3 * Q ^ (f - 1) := Nat.mul_le_mul_left _ h3Q
          _ ≤ 583835648 * (e ^ 2 * f) := hB
          _ ≤ 583835648 * f ^ 3 := Nat.mul_le_mul_left _ hf3
      have : f ≤ 13 := by
        by_contra hc
        have g := grow 1751506944 (115 ^ 3) 14 (by norm_num) (by norm_num) f (by omega)
        have h3 : 3 ^ f = 3 * 3 ^ (f - 1) := by rw [← pow_succ']; congr 1; omega
        rw [h3] at g
        omega
      omega
    · have he3 : f ^ 2 ≤ e ^ 3 := by
        calc f ^ 2 ≤ e ^ 2 := Nat.pow_le_pow_left hle 2
          _ ≤ e ^ 3 := Nat.pow_le_pow_right (by omega) (by norm_num)
      have hm : 115 * 3 ^ (e - 2) ≤ 1408 * e ^ 3 :=
        calc 115 * 3 ^ (e - 2) ≤ 115 * P ^ (e - 2) := Nat.mul_le_mul_left _ h3P
          _ ≤ 1408 * f ^ 2 := hA
          _ ≤ 1408 * e ^ 3 := Nat.mul_le_mul_left _ he3
      have : e ≤ 10 := by
        by_contra hc
        have g := grow 12672 115 11 (by norm_num) (by norm_num) e (by omega)
        have h3 : 3 ^ e = 9 * 3 ^ (e - 2) := by
          rw [show (9 : ℕ) = 3 ^ 2 by norm_num, ← pow_add]; congr 1; omega
        rw [h3] at g
        omega
      omega
  -- kernel box
  have hb := boxB_ok
  unfold boxB at hb
  simp only [List.all_eq_true, List.mem_range] at hb
  have hc := hb f (by omega) Q (by omega) e (by omega)
  have g1 : (decide (2 ≤ e) && decide (2 ≤ f) && decide (3 ≤ Q) && decide (Q < 2 * f)) = true := by
    simp; omega
  rw [g1] at hc
  simp only [Bool.not_true, Bool.false_or, Bool.and_eq_true] at hc
  obtain ⟨c1, c2⟩ := hc
  rcases rel2 h with r | r
  · have := of_root c2 (show P ^ e = Q ^ f - 2 by omega) (by omega)
    simp only [Bool.not_eq_true'] at this
    exact necB_false this hN
  · have := of_root c1 r (by omega)
    simp only [Bool.not_eq_true'] at this
    exact necB_false this hN

/-! ## B2c -/

/-- The two `P`-monotone conditions of case B2c. -/
def Gc (e f P : ℕ) : Bool :=
  decide ((115 * f) ^ f * P ^ (f - e) ≤ 2 * (589 * e) ^ f) &&
    (decide (e < 3) || decide (115 * e ^ 3 * P ^ (e - 3) ≤ 704 * Kb 1 e f))

lemma Gc_mono {e f P P' : ℕ} (hle : P ≤ P') (h : Gc e f P' = true) : Gc e f P = true := by
  unfold Gc at *
  simp only [Bool.and_eq_true, Bool.or_eq_true, decide_eq_true_eq] at *
  obtain ⟨h1, h2⟩ := h
  refine ⟨le_trans (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hle _)) h1, ?_⟩
  rcases h2 with h2 | h2
  · exact Or.inl h2
  · exact Or.inr (le_trans (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hle _)) h2)

/-- Untrusted search for the first `P ≥ 3` at which `Gc` fails (checked in the box). -/
def srch (e f : ℕ) : ℕ → ℕ → ℕ
  | 0, P => P
  | n + 1, P => if Gc e f P then srch e f n (P + 1) else P

def pb (e f : ℕ) : ℕ := srch e f 500 3

def boxC : Bool :=
  (List.range 16).all fun e => (List.range 77).all fun f =>
    !(2 ≤ e && e < f && 115 * f < 589 * e) ||
      (!Gc e f (pb e f) && (List.range (pb e f)).all fun P =>
        !(3 ≤ P) ||
          (rootOk (P ^ e + 2) f (fun Q => !necB 1 P e Q f) &&
            rootOk (P ^ e - 2) f (fun Q => !necB 1 P e Q f)))

set_option maxRecDepth 100000 in
theorem boxC_ok : boxC = true := by decide +kernel

lemma succ2_pow (Q n : ℕ) (hQ : 3 ≤ Q) (hn : 1 ≤ n) : Q ^ (n + 1) + 10 ≤ (Q + 2) ^ (n + 1) := by
  have h1 : Q ^ n ≤ (Q + 2) ^ n := Nat.pow_le_pow_left (by omega) n
  have h2 : Q + 2 ≤ (Q + 2) ^ n := Nat.le_self_pow (by omega) _
  rw [pow_succ, pow_succ]
  have h3 : Q ^ n * Q ≤ (Q + 2) ^ n * Q := Nat.mul_le_mul_right Q h1
  calc Q ^ n * Q + 10 ≤ (Q + 2) ^ n * Q + 2 * (Q + 2) ^ n := by omega
    _ = (Q + 2) ^ n * (Q + 2) := by ring

/-- In B2c, `e < f`. -/
lemma e_lt_f {P e Q f : ℕ} (h : CB 1 P e Q f) (hl : Q * e ≤ P * f) : e < f := by
  obtain ⟨he, hf⟩ := ef2 h
  have hP3 := h.P3
  have hQ3 := h.Q3
  have hr := rel2 h
  by_contra hc
  rcases Nat.lt_or_ge f e with hfe | hfe
  · -- `f < e`
    have hQP : Q < P := by
      by_contra hQ
      have : P * f < Q * e := by
        calc P * f < P * e := Nat.mul_lt_mul_of_pos_left hfe (by omega)
          _ ≤ Q * e := Nat.mul_le_mul_right _ (by omega)
      omega
    have a1 : Q ^ f < P ^ f := Nat.pow_lt_pow_left hQP (by omega)
    have a2 : P ^ f ≤ P ^ (e - 1) := Nat.pow_le_pow_right (by omega) (by omega)
    have a3 : P ^ e = P * P ^ (e - 1) := by rw [← pow_succ']; congr 1; omega
    have a4 : 3 * P ^ (e - 1) ≤ P * P ^ (e - 1) := Nat.mul_le_mul_right _ hP3
    have a5 : 1 ≤ P ^ (e - 1) := Nat.one_le_pow _ _ (by omega)
    omega
  · -- `f = e`
    have hfe' : f = e := by omega
    subst hfe'
    have hQP : Q ≤ P := Nat.le_of_mul_le_mul_right hl (by omega)
    have hne := h.hPQ
    have hPo := h.Podd
    have hQo := h.Qodd
    have hQ2 : Q + 2 ≤ P := by omega
    have a1 : Q ^ f < P ^ f := Nat.pow_lt_pow_left (by omega) (by omega)
    have a2 : (Q + 2) ^ f ≤ P ^ f := Nat.pow_le_pow_left hQ2 f
    have a3 := succ2_pow Q (f - 1) hQ3 (by omega)
    rw [show f - 1 + 1 = f by omega] at a3
    omega

theorem b2c : B2c := by
  intro P e Q f h hl hQ2f hN
  obtain ⟨RF, -, hKb⟩ := cforms h hN
  obtain ⟨he, hf⟩ := ef2 h
  have hP3 := h.P3
  have hQ3 := h.Q3
  have hef := e_lt_f h hl
  set K := Kc 2 P Q 1 e f with hKdef
  have hK0 : (0 : ℝ) ≤ K := by positivity
  have hRq2 : 2 ≤ Rr Q f := two_le_rr (by omega) hQ2f
  have hRq : Rr Q f ≤ Rr P e := rr_le (by omega) (by omega) hl
  have hRp : 2 ≤ Rr P e := hRq2.trans hRq
  have hRp0 := rr_nonneg P e
  have hRe := rr_mul (P := P) (by omega : 1 ≤ e)
  have hRf := rr_mul (P := Q) (by omega : 1 ≤ f)
  have he0 : (0 : ℝ) ≤ e := by positivity
  have hmax : Rmax 2 P Q 1 e f = Rr P e := by
    unfold Rmax; rw [rr2, max_eq_left hRq, max_eq_right hRp]
  have hmed : Rmed 2 P Q 1 e f = Rr Q f := by
    unfold Rmed med3
    rw [rr2, min_eq_left hRp, max_eq_right hRp, min_eq_right hRq, max_eq_right hRq2]
  -- (N1): `115 P f ≤ 589 Q e`
  have n1 := RF.n1
  rw [hmax, hmed] at n1
  have hN1 : 115 * P * f ≤ 589 * Q * e := by
    have : (115 : ℝ) * P * f ≤ 589 * Q * e := by
      have h := mul_le_mul_of_nonneg_right n1 (by positivity : (0 : ℝ) ≤ e * f)
      calc (115 : ℝ) * P * f = 115 * Rr P e * (e * f) := by rw [← hRe]; ring
        _ ≤ 589 * Rr Q f * (e * f) := h
        _ = 589 * Q * e := by rw [← hRf]; ring
    exact_mod_cast this
  -- the relation bound `G1`
  have hQf : Q ^ f ≤ 2 * P ^ e := by
    have : 3 ≤ P ^ e := hP3.trans (Nat.le_self_pow (by omega) P)
    rcases rel2 h with r | r <;> omega
  have hG1 : (115 * f) ^ f * P ^ (f - e) ≤ 2 * (589 * e) ^ f := by
    have hPe : 0 < P ^ e := pow_pos (by omega) e
    have : (115 * f) ^ f * P ^ (f - e) * P ^ e ≤ 2 * (589 * e) ^ f * P ^ e := by
      calc (115 * f) ^ f * P ^ (f - e) * P ^ e = (115 * P * f) ^ f := by
            rw [mul_assoc, ← pow_add, show f - e + e = f by omega, mul_pow, mul_pow, mul_pow]
            ring
        _ ≤ (589 * Q * e) ^ f := Nat.pow_le_pow_left hN1 f
        _ = (589 * e) ^ f * Q ^ f := by rw [mul_pow, mul_pow, mul_pow]; ring
        _ ≤ (589 * e) ^ f * (2 * P ^ e) := Nat.mul_le_mul_left _ hQf
        _ = 2 * (589 * e) ^ f * P ^ e := by ring
    exact Nat.le_of_mul_le_mul_right this hPe
  have hf589 : 115 * f < 589 * e := by
    by_contra hc
    have a1 : (589 * e) ^ f ≤ (115 * f) ^ f := Nat.pow_le_pow_left (by omega) f
    have a2 : 3 ≤ P ^ (f - e) := hP3.trans (Nat.le_self_pow (by omega) P)
    have a3 : (589 * e) ^ f * 3 ≤ (115 * f) ^ f * P ^ (f - e) := Nat.mul_le_mul a1 a2
    have a4 : 0 < (589 * e) ^ f := pow_pos (by omega) f
    omega
  -- (N2−) at `P^e`: `115 e³ P^(e−1) ≤ 704 K P²`
  have nq := RF.nq
  rw [hmax, rr2] at nq
  have nq' : (115 * Am P e * e ^ 2 : ℕ) ≤ 704 * K * P ^ 2 := by
    have t1 : 115 * (Am P e : ℝ) ≤ 704 * K * Rr P e ^ 2 := by
      nlinarith [mul_nonneg (mul_nonneg hK0 hRp0) (by linarith : (0 : ℝ) ≤ 2 * Rr P e - 2 - Rr Q f)]
    have : 115 * (Am P e : ℝ) * e ^ 2 ≤ 704 * K * P ^ 2 := by
      calc 115 * (Am P e : ℝ) * e ^ 2 ≤ 704 * K * Rr P e ^ 2 * e ^ 2 :=
            mul_le_mul_of_nonneg_right t1 (by positivity)
        _ = 704 * K * (Rr P e * e) ^ 2 := by ring
        _ = 704 * K * P ^ 2 := by rw [hRe]
    exact_mod_cast this
  unfold Am at nq'
  have hG2 : 3 ≤ e → 115 * e ^ 3 * P ^ (e - 3) ≤ 704 * Kb 1 e f := by
    intro he3
    have hpe : P ^ (e - 1) = P ^ (e - 3) * P ^ 2 := by rw [← pow_add]; congr 1; omega
    have : P ^ 2 * (115 * e ^ 3 * P ^ (e - 3)) ≤ P ^ 2 * (704 * Kb 1 e f) := by
      calc P ^ 2 * (115 * e ^ 3 * P ^ (e - 3)) = 115 * (e * P ^ (e - 1)) * e ^ 2 := by
            rw [hpe]; ring
        _ ≤ 704 * K * P ^ 2 := nq'
        _ ≤ 704 * Kb 1 e f * P ^ 2 := Nat.mul_le_mul_right _ (Nat.mul_le_mul_left _ hKb)
        _ = P ^ 2 * (704 * Kb 1 e f) := by ring
    exact Nat.le_of_mul_le_mul_left this (pow_pos (by omega) 2)
  -- `e ≤ 15`
  have he15 : e ≤ 15 := by
    by_contra hc
    have hG := hG2 (by omega)
    have hKn : Kb 1 e f ≤ (e * f) ^ 2 := Kb1_le e f (by omega) (by omega)
    have b1 : 115 * e * P ^ (e - 3) ≤ 704 * f ^ 2 := by
      have : e ^ 2 * (115 * e * P ^ (e - 3)) ≤ e ^ 2 * (704 * f ^ 2) := by
        calc e ^ 2 * (115 * e * P ^ (e - 3)) = 115 * e ^ 3 * P ^ (e - 3) := by ring
          _ ≤ 704 * Kb 1 e f := hG
          _ ≤ 704 * (e * f) ^ 2 := Nat.mul_le_mul_left _ hKn
          _ = e ^ 2 * (704 * f ^ 2) := by ring
      exact Nat.le_of_mul_le_mul_left this (pow_pos (by omega) 2)
    have b2 : 115 * e * 3 ^ (e - 3) ≤ 704 * f ^ 2 :=
      le_trans (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hP3 _)) b1
    have b3 : (115 * f) ^ 2 < (589 * e) ^ 2 := Nat.pow_lt_pow_left hf589 (by norm_num)
    have b4 : e * (115 ^ 3 * 3 ^ (e - 3)) < e * (244232384 * e) := by
      calc e * (115 ^ 3 * 3 ^ (e - 3)) = 115 ^ 2 * (115 * e * 3 ^ (e - 3)) := by ring
        _ ≤ 115 ^ 2 * (704 * f ^ 2) := Nat.mul_le_mul_left _ b2
        _ = 704 * (115 * f) ^ 2 := by ring
        _ < 704 * (589 * e) ^ 2 := by omega
        _ = e * (244232384 * e) := by ring
    have b5 : 115 ^ 3 * 3 ^ (e - 3) < 244232384 * e := Nat.lt_of_mul_lt_mul_left b4
    have b6 : e ≤ e ^ 3 := Nat.le_self_pow (by norm_num) e
    have g := grow 6594274368 (115 ^ 3) 16 (by norm_num) (by norm_num) e (by omega)
    have h3 : 3 ^ e = 27 * 3 ^ (e - 3) := by
      rw [show (27 : ℕ) = 3 ^ 3 by norm_num, ← pow_add]; congr 1; omega
    rw [h3] at g
    omega
  have hf76 : f ≤ 76 := by omega
  -- the cap `pb e f`
  have hGc : Gc e f P = true := by
    unfold Gc
    simp only [Bool.and_eq_true, Bool.or_eq_true, decide_eq_true_eq]
    refine ⟨hG1, ?_⟩
    by_cases he3 : e < 3
    · exact Or.inl he3
    · exact Or.inr (hG2 (by omega))
  have hb := boxC_ok
  unfold boxC at hb
  simp only [List.all_eq_true, List.mem_range] at hb
  have hc := hb e (by omega) f (by omega)
  have g1 : (decide (2 ≤ e) && decide (e < f) && decide (115 * f < 589 * e)) = true := by
    simp; omega
  rw [g1] at hc
  simp only [Bool.not_true, Bool.false_or, Bool.and_eq_true] at hc
  obtain ⟨c0, c1⟩ := hc
  have hPb : P < pb e f := by
    by_contra hc
    have := Gc_mono (show pb e f ≤ P by omega) hGc
    rw [this] at c0
    exact absurd c0 (by decide)
  rw [List.all_eq_true] at c1
  have hcP := c1 P (List.mem_range.2 hPb)
  have g2 : decide (3 ≤ P) = true := by simp; omega
  rw [g2] at hcP
  simp only [Bool.not_true, Bool.false_or, Bool.and_eq_true] at hcP
  obtain ⟨d1, d2⟩ := hcP
  rcases rel2 h with r | r
  · have := of_root d1 r (by omega)
    simp only [Bool.not_eq_true'] at this
    exact necB_false this hN
  · have := of_root d2 (show Q ^ f = P ^ e - 2 by omega) (by omega)
    simp only [Bool.not_eq_true'] at this
    exact necB_false this hN

end R106.F5B2
