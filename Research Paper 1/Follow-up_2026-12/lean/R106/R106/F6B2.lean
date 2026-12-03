import R106.F6Split
import R106.F5B2

/-!
# F6 case B2 at `14/13` (follow-up, 2026-12-02)

`k = 1`, members `2, P^e, Q^f` with `e, f ≥ 2`, labelled so that `Q/f ≤ P/e`; the relation is
`|P^e − Q^f| = 2`, and `K ≤ Kb 1 e f = lcm(e,f)² ≤ (ef)²`. Adapted from `F5B2` (constant-free
helpers are reused from there) with the `Nec13` constants (`RForms13`, `cforms13`, `badB`).

* `B2a` (`P < 2e`): `R_max = 2`, (N2−) at both odd members gives `P^(e−1) ≤ 52·e·f²` and
  `Q^(f−1) ≤ 52·e²·f`, so `e, f ≤ 11`; box over `(e, f, P)`, `Q` from the relation.
* `B2b` (`P ≥ 2e`, `Q < 2f`): `R_max = R_P`, `R_med = 2`; (N1) gives `P ≤ 24 e`, (N2−) gives
  `P^(e−2) ≤ 26 f²` and `Q^(f−1) ≤ 4056·e²·f`, so `e, f ≤ 16`; box over `(f, Q, e)`, `P` from the
  relation.
* `B2c` (`Q ≥ 2f`): `e < f` (`F5B2.e_lt_f`); (N1) gives `f^f · P^(f−e) ≤ 2·(12 e)^f` (hence
  `f < 12 e`), (N2−) at `P^e` gives `e³·P^(e−3) ≤ 13·Kb 1 e f` for `e ≥ 3`, hence `e ≤ 17`. Both
  conditions are monotone in `P`; an untrusted bisection gives a cap `pb e f` at which they fail
  (checked in the box); box over `(e, f, odd P)`, `Q` from the relation. The heavy pairs
  `(2,3)` and `(3,4)` are separate kernel checks.
-/

namespace R106.F6B2
open R106.ClosedF2 R106.F5Sym R106.F5Base R106.F6Glue R106.F6Split R106.Fam1Chk

/-! ## B2a -/

def boxA : Bool :=
  (List.range 12).all fun e => (List.range 12).all fun f => (List.range 22).all fun P =>
    !(2 ≤ e && 2 ≤ f && 3 ≤ P && P < 2 * e) ||
      (rootOk (P ^ e + 2) f (fun Q => !badB 1 P e Q f) &&
        rootOk (P ^ e - 2) f (fun Q => !badB 1 P e Q f))

set_option maxRecDepth 100000 in
theorem boxA_ok : boxA = true := by decide +kernel

/-- `3^(m−1) ≤ 52·m³` forces `m ≤ 11`. -/
lemma le11 {m : ℕ} (_hm : 1 ≤ m) (h : 3 ^ (m - 1) ≤ 52 * m ^ 3) : m ≤ 11 := by
  by_contra hc
  have g := R106.F5B2.grow 156 1 12 (by norm_num) (by norm_num) m (by omega)
  have h3 : 3 ^ m = 3 * 3 ^ (m - 1) := by rw [← pow_succ']; congr 1; omega
  omega

theorem b2a : B2a := by
  intro P e Q f h hl hP2e hN
  obtain ⟨RF, -, hKb⟩ := cforms13 h hN
  obtain ⟨he, hf⟩ := R106.F5B2.ef2 h
  have hP3 := h.P3
  have hQ3 := h.Q3
  set K := Kc 2 P Q 1 e f with hKdef
  have hK0 : (0 : ℝ) ≤ K := by positivity
  have hRp : Rr P e < 2 := R106.F5B2.rr_lt_two (by omega) hP2e
  have hRq : Rr Q f ≤ Rr P e := R106.F5B2.rr_le (by omega) (by omega) hl
  have hRq0 := R106.F5B2.rr_nonneg Q f
  have hRp0 := R106.F5B2.rr_nonneg P e
  have hmax : Rmax 2 P Q 1 e f = 2 := by
    unfold Rmax; rw [R106.F5B2.rr2]; exact max_eq_left (max_le hRp.le (hRq.trans hRp.le))
  have nq := RF.nq
  have ns := RF.ns
  rw [hmax, R106.F5B2.rr2] at nq ns
  have nq' : (Am P e : ℕ) ≤ 52 * K := by
    have : (Am P e : ℝ) ≤ 52 * (K : ℝ) := by
      nlinarith [mul_nonneg hK0 (by linarith : (0 : ℝ) ≤ 2 - Rr Q f)]
    exact_mod_cast this
  have ns' : (Am Q f : ℕ) ≤ 52 * K := by
    have : (Am Q f : ℝ) ≤ 52 * (K : ℝ) := by
      nlinarith [mul_nonneg hK0 (by linarith : (0 : ℝ) ≤ 2 - Rr P e)]
    exact_mod_cast this
  have hKn : K ≤ (e * f) ^ 2 := hKb.trans (R106.F5B2.Kb1_le e f (by omega) (by omega))
  unfold Am at nq' ns'
  have hA : P ^ (e - 1) ≤ 52 * (e * f ^ 2) := by
    have : e * P ^ (e - 1) ≤ e * (52 * (e * f ^ 2)) := by
      calc e * P ^ (e - 1) ≤ 52 * K := nq'
        _ ≤ 52 * (e * f) ^ 2 := Nat.mul_le_mul_left _ hKn
        _ = e * (52 * (e * f ^ 2)) := by ring
    exact Nat.le_of_mul_le_mul_left this (by omega)
  have hB : Q ^ (f - 1) ≤ 52 * (e ^ 2 * f) := by
    have : f * Q ^ (f - 1) ≤ f * (52 * (e ^ 2 * f)) := by
      calc f * Q ^ (f - 1) ≤ 52 * K := ns'
        _ ≤ 52 * (e * f) ^ 2 := Nat.mul_le_mul_left _ hKn
        _ = f * (52 * (e ^ 2 * f)) := by ring
    exact Nat.le_of_mul_le_mul_left this (by omega)
  have h3P : 3 ^ (e - 1) ≤ P ^ (e - 1) := Nat.pow_le_pow_left hP3 _
  have h3Q : 3 ^ (f - 1) ≤ Q ^ (f - 1) := Nat.pow_le_pow_left hQ3 _
  have hef : e ≤ 11 ∧ f ≤ 11 := by
    rcases le_total e f with hle | hle
    · have : e ^ 2 * f ≤ f ^ 3 := by
        calc e ^ 2 * f ≤ f ^ 2 * f := Nat.mul_le_mul_right _ (Nat.pow_le_pow_left hle 2)
          _ = f ^ 3 := by ring
      have := le11 (m := f) (by omega) (by
        calc 3 ^ (f - 1) ≤ Q ^ (f - 1) := h3Q
          _ ≤ 52 * (e ^ 2 * f) := hB
          _ ≤ 52 * f ^ 3 := Nat.mul_le_mul_left _ this)
      omega
    · have : e * f ^ 2 ≤ e ^ 3 := by
        calc e * f ^ 2 ≤ e * e ^ 2 := Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hle 2)
          _ = e ^ 3 := by ring
      have := le11 (m := e) (by omega) (by
        calc 3 ^ (e - 1) ≤ P ^ (e - 1) := h3P
          _ ≤ 52 * (e * f ^ 2) := hA
          _ ≤ 52 * e ^ 3 := Nat.mul_le_mul_left _ this)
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
  rcases R106.F5B2.rel2 h with r | r
  · have := R106.F5B2.of_root c1 r (by omega)
    simp only [Bool.not_eq_true'] at this
    exact badB_false this hN
  · have := R106.F5B2.of_root c2 (show Q ^ f = P ^ e - 2 by omega) (by omega)
    simp only [Bool.not_eq_true'] at this
    exact badB_false this hN

/-! ## B2b -/

def boxB : Bool :=
  (List.range 17).all fun f => (List.range 32).all fun Q => (List.range 17).all fun e =>
    !(2 ≤ e && 2 ≤ f && 3 ≤ Q && Q < 2 * f) ||
      (rootOk (Q ^ f + 2) e (fun P => !badB 1 P e Q f) &&
        rootOk (Q ^ f - 2) e (fun P => !badB 1 P e Q f))

set_option maxRecDepth 100000 in
theorem boxB_ok : boxB = true := by decide +kernel

theorem b2b : B2b := by
  intro P e Q f h hl hP2e hQ2f hN
  obtain ⟨RF, -, hKb⟩ := cforms13 h hN
  obtain ⟨he, hf⟩ := R106.F5B2.ef2 h
  have hP3 := h.P3
  have hQ3 := h.Q3
  set K := Kc 2 P Q 1 e f with hKdef
  have hK0 : (0 : ℝ) ≤ K := by positivity
  have hRp : 2 ≤ Rr P e := R106.F5B2.two_le_rr (by omega) hP2e
  have hRq : Rr Q f < 2 := R106.F5B2.rr_lt_two (by omega) hQ2f
  have hRq0 := R106.F5B2.rr_nonneg Q f
  have hRp0 := R106.F5B2.rr_nonneg P e
  have hRe := R106.F5B2.rr_mul (P := P) (by omega : 1 ≤ e)
  have he0 : (0 : ℝ) ≤ e := by positivity
  have hmax : Rmax 2 P Q 1 e f = Rr P e := by
    unfold Rmax
    rw [R106.F5B2.rr2, max_eq_left (by linarith : Rr Q f ≤ Rr P e), max_eq_right hRp]
  have hmed : Rmed 2 P Q 1 e f = 2 := by
    unfold Rmed med3
    rw [R106.F5B2.rr2, min_eq_left hRp, max_eq_right hRp,
      min_eq_right (by linarith : Rr Q f ≤ Rr P e), max_eq_left hRq.le]
  have n1 := RF.n1
  rw [hmax, hmed] at n1
  have hP24R : Rr P e ≤ 24 := by linarith
  have nq := RF.nq
  have ns := RF.ns
  rw [hmax, R106.F5B2.rr2] at nq ns
  have nq' : (Am P e * e : ℕ) ≤ 26 * K * P := by
    have t1 : (Am P e : ℝ) ≤ 26 * K * Rr P e := by
      nlinarith [mul_nonneg (mul_nonneg hK0 hRp0) (by linarith : (0 : ℝ) ≤ 2 - Rr Q f)]
    have : (Am P e : ℝ) * e ≤ 26 * K * P := by
      calc (Am P e : ℝ) * e ≤ 26 * K * Rr P e * e := mul_le_mul_of_nonneg_right t1 he0
        _ = 26 * K * P := by rw [mul_assoc (26 * (K : ℝ)), hRe]
    exact_mod_cast this
  have ns' : (Am Q f : ℕ) ≤ 4056 * K := by
    have hprod : Rr P e * (2 + Rr P e) ≤ 24 * 26 :=
      mul_le_mul hP24R (by linarith) (by positivity) (by norm_num)
    have : (Am Q f : ℝ) ≤ 4056 * K := by
      have h3 : (K : ℝ) * (Rr P e * (2 + Rr P e)) ≤ K * (24 * 26) :=
        mul_le_mul_of_nonneg_left hprod hK0
      nlinarith
    exact_mod_cast this
  have hKn : K ≤ (e * f) ^ 2 := hKb.trans (R106.F5B2.Kb1_le e f (by omega) (by omega))
  unfold Am at nq' ns'
  have hA : P ^ (e - 2) ≤ 26 * f ^ 2 := by
    have hpe : P ^ (e - 1) = P ^ (e - 2) * P := by rw [← pow_succ]; congr 1; omega
    have : (e ^ 2 * P) * P ^ (e - 2) ≤ (e ^ 2 * P) * (26 * f ^ 2) := by
      calc (e ^ 2 * P) * P ^ (e - 2) = (e * P ^ (e - 1)) * e := by rw [hpe]; ring
        _ ≤ 26 * K * P := nq'
        _ ≤ 26 * (e * f) ^ 2 * P := Nat.mul_le_mul_right _ (Nat.mul_le_mul_left _ hKn)
        _ = (e ^ 2 * P) * (26 * f ^ 2) := by ring
    exact Nat.le_of_mul_le_mul_left this (Nat.mul_pos (by positivity) (by omega))
  have hB : Q ^ (f - 1) ≤ 4056 * (e ^ 2 * f) := by
    have : f * Q ^ (f - 1) ≤ f * (4056 * (e ^ 2 * f)) := by
      calc f * Q ^ (f - 1) ≤ 4056 * K := ns'
        _ ≤ 4056 * (e * f) ^ 2 := Nat.mul_le_mul_left _ hKn
        _ = f * (4056 * (e ^ 2 * f)) := by ring
    exact Nat.le_of_mul_le_mul_left this (by omega)
  have h3P : 3 ^ (e - 2) ≤ P ^ (e - 2) := Nat.pow_le_pow_left hP3 _
  have h3Q : 3 ^ (f - 1) ≤ Q ^ (f - 1) := Nat.pow_le_pow_left hQ3 _
  have hef : e ≤ 16 ∧ f ≤ 16 := by
    rcases le_total e f with hle | hle
    · have hf3 : e ^ 2 * f ≤ f ^ 3 := by
        calc e ^ 2 * f ≤ f ^ 2 * f := Nat.mul_le_mul_right _ (Nat.pow_le_pow_left hle 2)
          _ = f ^ 3 := by ring
      have hm : 3 ^ (f - 1) ≤ 4056 * f ^ 3 :=
        calc 3 ^ (f - 1) ≤ Q ^ (f - 1) := h3Q
          _ ≤ 4056 * (e ^ 2 * f) := hB
          _ ≤ 4056 * f ^ 3 := Nat.mul_le_mul_left _ hf3
      have : f ≤ 16 := by
        by_contra hc
        have g := R106.F5B2.grow 12168 1 17 (by norm_num) (by norm_num) f (by omega)
        have h3 : 3 ^ f = 3 * 3 ^ (f - 1) := by rw [← pow_succ']; congr 1; omega
        omega
      omega
    · have he3 : f ^ 2 ≤ e ^ 3 := by
        calc f ^ 2 ≤ e ^ 2 := Nat.pow_le_pow_left hle 2
          _ ≤ e ^ 3 := Nat.pow_le_pow_right (by omega) (by norm_num)
      have hm : 3 ^ (e - 2) ≤ 26 * e ^ 3 :=
        calc 3 ^ (e - 2) ≤ P ^ (e - 2) := h3P
          _ ≤ 26 * f ^ 2 := hA
          _ ≤ 26 * e ^ 3 := Nat.mul_le_mul_left _ he3
      have : e ≤ 11 := by
        by_contra hc
        have g := R106.F5B2.grow 234 1 12 (by norm_num) (by norm_num) e (by omega)
        have h3 : 3 ^ e = 9 * 3 ^ (e - 2) := by
          rw [show (9 : ℕ) = 3 ^ 2 by norm_num, ← pow_add]; congr 1; omega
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
  rcases R106.F5B2.rel2 h with r | r
  · have := R106.F5B2.of_root c2 (show P ^ e = Q ^ f - 2 by omega) (by omega)
    simp only [Bool.not_eq_true'] at this
    exact badB_false this hN
  · have := R106.F5B2.of_root c1 r (by omega)
    simp only [Bool.not_eq_true'] at this
    exact badB_false this hN

/-! ## B2c -/

/-- The two `P`-monotone conditions of case B2c. -/
def Gc (e f P : ℕ) : Bool :=
  decide (f ^ f * P ^ (f - e) ≤ 2 * (12 * e) ^ f) &&
    (decide (e < 3) || decide (e ^ 3 * P ^ (e - 3) ≤ 13 * Kb 1 e f))

lemma Gc_mono {e f P P' : ℕ} (hle : P ≤ P') (h : Gc e f P' = true) : Gc e f P = true := by
  unfold Gc at *
  simp only [Bool.and_eq_true, Bool.or_eq_true, decide_eq_true_eq] at *
  obtain ⟨h1, h2⟩ := h
  refine ⟨le_trans (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hle _)) h1, ?_⟩
  rcases h2 with h2 | h2
  · exact Or.inl h2
  · exact Or.inr (le_trans (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hle _)) h2)

/-- Untrusted bisection for the first `P` at which `Gc` fails (only `Gc e f (pb e f) = false` is
used, and it is checked in the box). -/
def bsG (e f : ℕ) : ℕ → ℕ → ℕ → ℕ
  | 0, _, hi => hi
  | n + 1, lo, hi =>
    if hi ≤ lo + 1 then hi
    else if Gc e f ((lo + hi) / 2) then bsG e f n ((lo + hi) / 2) hi
    else bsG e f n lo ((lo + hi) / 2)

def pb (e f : ℕ) : ℕ := bsG e f 20 2 32768

/-- The check for one pair `(e, f)`: the cap fails `Gc`, and every odd `3 ≤ P < cap` is cleared. -/
def cellC (e f : ℕ) : Bool :=
  !Gc e f (pb e f) && (List.range (pb e f)).all fun P =>
    !(decide (3 ≤ P) && decide (P % 2 = 1)) ||
      (rootOk (P ^ e + 2) f (fun Q => !badB 1 P e Q f) &&
        rootOk (P ^ e - 2) f (fun Q => !badB 1 P e Q f))

/-- All pairs except the two heavy ones. -/
def boxC : Bool :=
  (List.range 18).all fun e => (List.range 205).all fun f =>
    !(decide (2 ≤ e) && decide (e < f) && decide (f < 12 * e)) ||
      decide (e = 2 ∧ f = 3) || decide (e = 3 ∧ f = 4) || cellC e f

set_option maxRecDepth 100000 in
theorem boxC_ok : boxC = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem cellC_2_3 : cellC 2 3 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem cellC_3_4 : cellC 3 4 = true := by decide +kernel

lemma cellC_ok {e f : ℕ} (he : 2 ≤ e) (hef : e < f) (hf : f < 12 * e) (he17 : e ≤ 17) :
    cellC e f = true := by
  by_cases h23 : e = 2 ∧ f = 3
  · obtain ⟨rfl, rfl⟩ := h23; exact cellC_2_3
  by_cases h34 : e = 3 ∧ f = 4
  · obtain ⟨rfl, rfl⟩ := h34; exact cellC_3_4
  have hb := boxC_ok
  unfold boxC at hb
  simp only [List.all_eq_true, List.mem_range] at hb
  have hc := hb e (by omega) f (by omega)
  have g1 : (decide (2 ≤ e) && decide (e < f) && decide (f < 12 * e)) = true := by
    simp only [Bool.and_eq_true, decide_eq_true_eq]; omega
  rw [g1, decide_eq_false h23, decide_eq_false h34] at hc
  simpa using hc

theorem b2c : B2c := by
  intro P e Q f h hl hQ2f hN
  obtain ⟨RF, -, hKb⟩ := cforms13 h hN
  obtain ⟨he, hf⟩ := R106.F5B2.ef2 h
  have hP3 := h.P3
  have hQ3 := h.Q3
  have hPo := h.Podd
  have hef := R106.F5B2.e_lt_f h hl
  set K := Kc 2 P Q 1 e f with hKdef
  have hK0 : (0 : ℝ) ≤ K := by positivity
  have hRq2 : 2 ≤ Rr Q f := R106.F5B2.two_le_rr (by omega) hQ2f
  have hRq : Rr Q f ≤ Rr P e := R106.F5B2.rr_le (by omega) (by omega) hl
  have hRp : 2 ≤ Rr P e := hRq2.trans hRq
  have hRp0 := R106.F5B2.rr_nonneg P e
  have hRe := R106.F5B2.rr_mul (P := P) (by omega : 1 ≤ e)
  have hRf := R106.F5B2.rr_mul (P := Q) (by omega : 1 ≤ f)
  have hmax : Rmax 2 P Q 1 e f = Rr P e := by
    unfold Rmax; rw [R106.F5B2.rr2, max_eq_left hRq, max_eq_right hRp]
  have hmed : Rmed 2 P Q 1 e f = Rr Q f := by
    unfold Rmed med3
    rw [R106.F5B2.rr2, min_eq_left hRp, max_eq_right hRp, min_eq_right hRq, max_eq_right hRq2]
  -- (N1): `P f ≤ 12 Q e`
  have n1 := RF.n1
  rw [hmax, hmed] at n1
  have hN1 : P * f ≤ 12 * Q * e := by
    have : (P : ℝ) * f ≤ 12 * Q * e := by
      have h := mul_le_mul_of_nonneg_right n1 (by positivity : (0 : ℝ) ≤ e * f)
      calc (P : ℝ) * f = Rr P e * (e * f) := by rw [← hRe]; ring
        _ ≤ 12 * Rr Q f * (e * f) := h
        _ = 12 * Q * e := by rw [← hRf]; ring
    exact_mod_cast this
  -- the relation bound `G1`
  have hQf : Q ^ f ≤ 2 * P ^ e := by
    have : 3 ≤ P ^ e := hP3.trans (Nat.le_self_pow (by omega) P)
    rcases R106.F5B2.rel2 h with r | r <;> omega
  have hG1 : f ^ f * P ^ (f - e) ≤ 2 * (12 * e) ^ f := by
    have hPe : 0 < P ^ e := pow_pos (by omega) e
    have : f ^ f * P ^ (f - e) * P ^ e ≤ 2 * (12 * e) ^ f * P ^ e := by
      calc f ^ f * P ^ (f - e) * P ^ e = (P * f) ^ f := by
            rw [mul_assoc, ← pow_add, show f - e + e = f by omega, mul_pow]
            ring
        _ ≤ (12 * Q * e) ^ f := Nat.pow_le_pow_left hN1 f
        _ = (12 * e) ^ f * Q ^ f := by rw [mul_pow, mul_pow, mul_pow]; ring
        _ ≤ (12 * e) ^ f * (2 * P ^ e) := Nat.mul_le_mul_left _ hQf
        _ = 2 * (12 * e) ^ f * P ^ e := by ring
    exact Nat.le_of_mul_le_mul_right this hPe
  have hf12 : f < 12 * e := by
    by_contra hc
    have a1 : (12 * e) ^ f ≤ f ^ f := Nat.pow_le_pow_left (by omega) f
    have a2 : 3 ≤ P ^ (f - e) := hP3.trans (Nat.le_self_pow (by omega) P)
    have a3 : (12 * e) ^ f * 3 ≤ f ^ f * P ^ (f - e) := Nat.mul_le_mul a1 a2
    have a4 : 0 < (12 * e) ^ f := pow_pos (by omega) f
    omega
  -- (N2−) at `P^e`: `e³ P^(e−1) ≤ 13 K P²`
  have nq := RF.nq
  rw [hmax, R106.F5B2.rr2] at nq
  have nq' : (Am P e * e ^ 2 : ℕ) ≤ 13 * K * P ^ 2 := by
    have t1 : (Am P e : ℝ) ≤ 13 * K * Rr P e ^ 2 := by
      nlinarith [mul_nonneg (mul_nonneg hK0 hRp0) (by linarith : (0 : ℝ) ≤ 2 * Rr P e - 2 - Rr Q f)]
    have : (Am P e : ℝ) * e ^ 2 ≤ 13 * K * P ^ 2 := by
      calc (Am P e : ℝ) * e ^ 2 ≤ 13 * K * Rr P e ^ 2 * e ^ 2 :=
            mul_le_mul_of_nonneg_right t1 (by positivity)
        _ = 13 * K * (Rr P e * e) ^ 2 := by ring
        _ = 13 * K * P ^ 2 := by rw [hRe]
    exact_mod_cast this
  unfold Am at nq'
  have hG2 : 3 ≤ e → e ^ 3 * P ^ (e - 3) ≤ 13 * Kb 1 e f := by
    intro he3
    have hpe : P ^ (e - 1) = P ^ (e - 3) * P ^ 2 := by rw [← pow_add]; congr 1; omega
    have : P ^ 2 * (e ^ 3 * P ^ (e - 3)) ≤ P ^ 2 * (13 * Kb 1 e f) := by
      calc P ^ 2 * (e ^ 3 * P ^ (e - 3)) = (e * P ^ (e - 1)) * e ^ 2 := by
            rw [hpe]; ring
        _ ≤ 13 * K * P ^ 2 := nq'
        _ ≤ 13 * Kb 1 e f * P ^ 2 := Nat.mul_le_mul_right _ (Nat.mul_le_mul_left _ hKb)
        _ = P ^ 2 * (13 * Kb 1 e f) := by ring
    exact Nat.le_of_mul_le_mul_left this (pow_pos (by omega) 2)
  -- `e ≤ 17`
  have he17 : e ≤ 17 := by
    by_contra hc
    have hG := hG2 (by omega)
    have hKn : Kb 1 e f ≤ (e * f) ^ 2 := R106.F5B2.Kb1_le e f (by omega) (by omega)
    have b1 : e * P ^ (e - 3) ≤ 13 * f ^ 2 := by
      have : e ^ 2 * (e * P ^ (e - 3)) ≤ e ^ 2 * (13 * f ^ 2) := by
        calc e ^ 2 * (e * P ^ (e - 3)) = e ^ 3 * P ^ (e - 3) := by ring
          _ ≤ 13 * Kb 1 e f := hG
          _ ≤ 13 * (e * f) ^ 2 := Nat.mul_le_mul_left _ hKn
          _ = e ^ 2 * (13 * f ^ 2) := by ring
      exact Nat.le_of_mul_le_mul_left this (pow_pos (by omega) 2)
    have b2 : e * 3 ^ (e - 3) ≤ 13 * f ^ 2 :=
      le_trans (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hP3 _)) b1
    have b3 : f ^ 2 < (12 * e) ^ 2 := Nat.pow_lt_pow_left hf12 (by norm_num)
    have b4 : e * 3 ^ (e - 3) < e * (1872 * e) := by
      calc e * 3 ^ (e - 3) ≤ 13 * f ^ 2 := b2
        _ < 13 * (12 * e) ^ 2 := by omega
        _ = e * (1872 * e) := by ring
    have b5 : 3 ^ (e - 3) < 1872 * e := Nat.lt_of_mul_lt_mul_left b4
    have b6 : e ≤ e ^ 3 := Nat.le_self_pow (by norm_num) e
    have g := R106.F5B2.grow 50544 1 18 (by norm_num) (by norm_num) e (by omega)
    have h3 : 3 ^ e = 27 * 3 ^ (e - 3) := by
      rw [show (27 : ℕ) = 3 ^ 3 by norm_num, ← pow_add]; congr 1; omega
    omega
  -- the cap `pb e f`
  have hGc : Gc e f P = true := by
    unfold Gc
    simp only [Bool.and_eq_true, Bool.or_eq_true, decide_eq_true_eq]
    refine ⟨hG1, ?_⟩
    by_cases he3 : e < 3
    · exact Or.inl he3
    · exact Or.inr (hG2 (by omega))
  have hc := cellC_ok (by omega) hef hf12 he17
  unfold cellC at hc
  simp only [Bool.and_eq_true] at hc
  obtain ⟨c0, c1⟩ := hc
  have hPb : P < pb e f := by
    by_contra hc
    have := Gc_mono (show pb e f ≤ P by omega) hGc
    rw [this] at c0
    exact absurd c0 (by decide)
  rw [List.all_eq_true] at c1
  have hcP := c1 P (List.mem_range.2 hPb)
  have g2 : (decide (3 ≤ P) && decide (P % 2 = 1)) = true := by
    simp only [Bool.and_eq_true, decide_eq_true_eq]; omega
  rw [g2] at hcP
  simp only [Bool.not_true, Bool.false_or, Bool.and_eq_true] at hcP
  obtain ⟨d1, d2⟩ := hcP
  rcases R106.F5B2.rel2 h with r | r
  · have := R106.F5B2.of_root d1 r (by omega)
    simp only [Bool.not_eq_true'] at this
    exact badB_false this hN
  · have := R106.F5B2.of_root d2 (show Q ^ f = P ^ e - 2 by omega) (by omega)
    simp only [Bool.not_eq_true'] at this
    exact badB_false this hN

end R106.F6B2
