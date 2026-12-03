import R106.Fam1Red
import R106.F6Tri

/-!
# Family 1 at `14/13` (F6, 2026-12-02)

The family-1 half of the `14/13` gap theorem, following the `819/704` formalization
(`Fam1Chk`, `Fam1Red`, `Fam1Proof`, `Fam1Tri`):

* `F36Strict13`: the F3.6 bound `1 + b₁b₂/Y` is strictly below `14/13`; it gives the strict bound
  via `F3b_family1a/1b` (`strict13_1a`, `strict13_1b`).
* `red_core13`: from `¬ F36Strict13`, (F1) `p^{e-1} ≤ 13 e₁e₂r₁r₂`, (F2) `e₁r₂ ≤ 12 e₂r₁` and its
  mirror, and for `e₁ = e₂ = 1`, `e p^{e-1} ≤ 13 r₁r₂`.
* Growth lemmas proved here bound every case to finite boxes (case A: `a ≤ 36`, `b ≤ 23`,
  `t ≤ 24b/a`; case B1: `e ≤ 26`, smaller factor `≤ √M`; case B2: `e₁ + e₂ ≤ 8`, `r₁ ≤ 416`),
  which are checked by the kernel (`decide +kernel`; no primality testing, untrusted integer roots
  certified at run time).
* `f4Red13 : F4Red13`: every family-1 tuple with `e ≥ 2` and `¬ F36Strict13` is one of the 34
  tuples of `F4List13` (17 triples, both orderings).
* Per-triple certificates `SharpS 1` (`Fam1Tri`, `F6Tri`), except `1 + 64 = 65` (`SharpS (14/13)`,
  `sharp65`) and `1 + 2047 = 2048`, which are excluded in `Fam1HypS13`.
* `fam1HypS13 : Fam1HypS13`.
-/

namespace R106.F6Fam1
open R106.GeomThree R106.TheoremSFull R106.Bridge R106.Top R106.Unique R106.F3 R106.Fam1Cert
open R106.Fam1Chk (iroot rootOk comp)
open R106.Fam1Red (rootOk_sound comp_prime)

/-- Strict F3.6 bound at `14/13`. -/
def F36Strict13 (A B B' : ℤ) : Prop :=
  0 < R106.F3.YY A B B' ∧
    13 * (R106.F3.YY A B B' + (B / R106.F3.gg B B') * (B' / R106.F3.gg B B'))
      < 14 * R106.F3.YY A B B'

/-- **Family 1 at `14/13`**: every family-1 triple other than `1 + 64 = 65` and `1 + 2047 = 2048`
satisfies the strict bound with constant `14/13`. -/
def Fam1HypS13 : Prop :=
  (∀ q r s β ρ σ : ℕ, q.Prime → r.Prime → s.Prime → q ≠ r → q ≠ s → r ≠ s → 1 ≤ β → 1 ≤ ρ →
     1 ≤ σ → 1 + q ^ β = r ^ ρ * s ^ σ → q ^ β ≠ 64 →
     StrictS (14 / 13) (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]) (wP 1 (q ^ β) ![q, r, s])) ∧
  (∀ q r s β ρ σ : ℕ, q.Prime → r.Prime → s.Prime → q ≠ r → q ≠ s → r ≠ s → 1 ≤ β → 1 ≤ ρ →
     1 ≤ σ → 1 + q ^ β * r ^ ρ = s ^ σ → q ^ β * r ^ ρ ≠ 2047 →
     StrictS (14 / 13) (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s])
       (wP 1 (q ^ β * r ^ ρ) ![q, r, s]))

/-! ## The exceptional list and the kernel checkers -/

/-- The 34 exceptional tuples `(p, e, r₁, e₁, r₂, e₂)` at `14/13`. -/
def F4List13 : List (ℕ × ℕ × ℕ × ℕ × ℕ × ℕ) :=
  [(2, 4, 3, 1, 5, 1), (2, 4, 5, 1, 3, 1), (2, 5, 3, 1, 11, 1), (2, 5, 11, 1, 3, 1),
   (2, 6, 3, 2, 7, 1), (2, 6, 5, 1, 13, 1), (2, 6, 7, 1, 3, 2), (2, 6, 13, 1, 5, 1),
   (2, 9, 7, 1, 73, 1), (2, 9, 73, 1, 7, 1), (2, 11, 23, 1, 89, 1), (2, 11, 89, 1, 23, 1),
   (3, 2, 2, 1, 5, 1), (3, 2, 5, 1, 2, 1), (3, 3, 2, 1, 13, 1), (3, 3, 2, 2, 7, 1),
   (3, 3, 7, 1, 2, 2), (3, 3, 13, 1, 2, 1), (3, 4, 2, 4, 5, 1), (3, 4, 5, 1, 2, 4),
   (3, 5, 2, 1, 11, 2), (3, 5, 11, 2, 2, 1), (5, 2, 2, 1, 13, 1), (5, 2, 2, 3, 3, 1),
   (5, 2, 3, 1, 2, 3), (5, 2, 13, 1, 2, 1), (7, 2, 2, 1, 5, 2), (7, 2, 2, 4, 3, 1),
   (7, 2, 3, 1, 2, 4), (7, 2, 5, 2, 2, 1), (17, 2, 2, 5, 3, 2), (17, 2, 3, 2, 2, 5),
   (41, 2, 2, 1, 29, 2), (41, 2, 29, 2, 2, 1)]

/-- `F36Strict13` evaluated on natural numbers. -/
def strictN13 (A B B' : ℕ) : Bool :=
  let g := Nat.gcd B B'
  let d := Nat.gcd A g
  let b1 := B / g
  let b2 := B' / g
  let Y := max (A / d) (max ((b1 + b2) * max b1 b2) ((b1 + b2) * (g / d)))
  decide (0 < Y ∧ 13 * (Y + b1 * b2) < 14 * Y)

def strictT13 (t : ℕ × ℕ × ℕ × ℕ × ℕ × ℕ) : Bool :=
  strictN13 (t.2.1 * t.1 ^ (t.2.1 - 1))
    (t.2.2.2.1 * t.2.2.1 ^ (t.2.2.2.1 - 1) * t.2.2.2.2.1 ^ t.2.2.2.2.2)
    (t.2.2.2.2.2 * t.2.2.1 ^ t.2.2.2.1 * t.2.2.2.2.1 ^ (t.2.2.2.2.2 - 1))

def tupOK13 (t : ℕ × ℕ × ℕ × ℕ × ℕ × ℕ) : Bool :=
  strictT13 t || decide (t ∈ F4List13) || comp t.1 || comp t.2.2.1 || comp t.2.2.2.2.1

/-! ## Case A: `p` odd, one of `r₁, r₂` equal to `2` -/

def okA13 (a b t Xm M : ℕ) : Bool :=
  (List.range (Nat.log2 Xm + 2)).all fun e =>
    if 2 ≤ e ∧ 3 ^ (e - 1) ≤ Xm then
      rootOk M e (fun k => tupOK13 (k, e, 2, a, t, b) && tupOK13 (k, e, t, b, 2, a))
    else true

def chkA13 : Bool :=
  (List.range 37).all fun a => (List.range 24).all fun b =>
    if 1 ≤ a ∧ 1 ≤ b then
      (List.range (24 * b / a + 1)).all fun t =>
        if 3 ≤ t ∧ 2 * b ≤ 12 * a * t then
          let N := 2 ^ a * t ^ b
          let Xm := 26 * a * b * t
          if N ≤ Xm * Xm + 1 then okA13 a b t Xm (N - 1) && okA13 a b t Xm (N + 1) else true
        else true
    else true

/-! ## Case B1: `p = 2`, `e₁ = e₂ = 1` -/

def chkB1_13 : Bool :=
  (List.range 27).all fun e => (List.range 2).all fun s =>
    let M := if s = 0 then 2 ^ e - 1 else 2 ^ e + 1
    let k := iroot M 2
    decide (M < (k + 1) * (k + 1)) &&
    (List.range (k + 1)).all fun m =>
      if 2 ≤ e ∧ 3 ≤ m ∧ M % m = 0 ∧ m < M / m then
        tupOK13 (2, e, m, 1, M / m, 1) && tupOK13 (2, e, M / m, 1, m, 1)
      else true

/-! ## Case B2: `p = 2`, `e₁ ≥ 2` -/

def okB2_13 (r1 e1 r2 e2 M : ℕ) : Bool :=
  if 2 ^ Nat.log2 M = M then
    tupOK13 (2, Nat.log2 M, r1, e1, r2, e2) && tupOK13 (2, Nat.log2 M, r2, e2, r1, e1)
  else true

def chkB2_13 : Bool :=
  (List.range 8).all fun e1 => (List.range 8).all fun e2 => (List.range 417).all fun r1 =>
    if 2 ≤ e1 ∧ 1 ≤ e2 ∧ 3 ≤ r1 ∧ r1 ^ (e1 - 1) ≤ 26 * e1 * e2 then
      (List.range (if e2 = 1 then 12 * e2 * r1 / e1 + 1 else 26 * e1 * e2 + 1)).all fun r2 =>
        if 3 ≤ r2 ∧ r1 ^ (e1 - 1) * r2 ^ (e2 - 1) ≤ 26 * e1 * e2 then
          let N := r1 ^ e1 * r2 ^ e2
          okB2_13 r1 e1 r2 e2 (N - 1) && okB2_13 r1 e1 r2 e2 (N + 1)
        else true
    else true

set_option maxRecDepth 100000 in
theorem chkA13_ok : chkA13 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem chkB1_13_ok : chkB1_13 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem chkB2_13_ok : chkB2_13 = true := by decide +kernel

/-! ## The reduction core -/

lemma strict_iff13 (A B B' : ℕ) :
    F36Strict13 (A : ℤ) (B : ℤ) (B' : ℤ) ↔ strictN13 A B B' = true := by
  simp only [strictN13, decide_eq_true_eq]
  unfold F36Strict13 YY dd gg
  rw [Int.gcd_natCast_natCast, Int.gcd_natCast_natCast]
  constructor <;> intro h <;> exact_mod_cast h

/-- The arithmetic core of the reduction at `14/13`. -/
theorem red_core13 (p e r1 e1 r2 e2 : ℕ) (hp : p.Prime) (hr1 : r1.Prime) (hr2 : r2.Prime)
    (hpr1 : p ≠ r1) (hpr2 : p ≠ r2) (hr12 : r1 ≠ r2) (he : 2 ≤ e) (he1 : 1 ≤ e1) (he2 : 1 ≤ e2)
    (hns : strictN13 (e * p ^ (e - 1)) (e1 * r1 ^ (e1 - 1) * r2 ^ e2)
      (e2 * r1 ^ e1 * r2 ^ (e2 - 1)) = false) :
    p ^ (e - 1) ≤ 13 * e1 * e2 * r1 * r2 ∧ e1 * r2 ≤ 12 * e2 * r1 ∧
      e2 * r1 ≤ 12 * e1 * r2 ∧
      (e1 = 1 → e2 = 1 → e * p ^ (e - 1) ≤ 13 * r1 * r2) := by
  obtain ⟨u, rfl⟩ : ∃ u, e1 = u + 1 := ⟨e1 - 1, by omega⟩
  obtain ⟨v, rfl⟩ : ∃ v, e2 = v + 1 := ⟨e2 - 1, by omega⟩
  simp only [Nat.add_sub_cancel] at hns ⊢
  set X := p ^ (e - 1) with hX
  set K := r1 ^ u * r2 ^ v with hK
  set x := (u + 1) * r2 with hx
  set y := (v + 1) * r1 with hy
  set h := Nat.gcd x y with hh
  have hr1p := hr1.pos
  have hr2p := hr2.pos
  have hKp : 0 < K := by positivity
  have hxp : 0 < x := by positivity
  have hyp : 0 < y := by positivity
  have hhp : 0 < h := Nat.gcd_pos_of_pos_left _ hxp
  have hXp : 0 < X := by have := hp.pos; positivity
  have hep : 0 < e := by omega
  have hB : (u + 1) * r1 ^ u * r2 ^ (v + 1) = K * x := by rw [hK, hx]; ring
  have hB' : (v + 1) * r1 ^ (u + 1) * r2 ^ v = K * y := by rw [hK, hy]; ring
  rw [hB, hB'] at hns
  have hg : Nat.gcd (K * x) (K * y) = K * h := Nat.gcd_mul_left K x y
  have hb1 : K * x / (K * h) = x / h := Nat.mul_div_mul_left x h hKp
  have hb2 : K * y / (K * h) = y / h := Nat.mul_div_mul_left y h hKp
  have hx' : x / h * h = x := Nat.div_mul_cancel (Nat.gcd_dvd_left x y)
  have hy' : y / h * h = y := Nat.div_mul_cancel (Nat.gcd_dvd_right x y)
  simp only [strictN13, hg, hb1, hb2] at hns
  set b1 := x / h with hb1d
  set b2 := y / h with hb2d
  set d := Nat.gcd (e * X) (K * h) with hd
  have hdp : 0 < d := Nat.gcd_pos_of_pos_left _ (by positivity)
  have hdA : d ∣ e * X := Nat.gcd_dvd_left _ _
  have hAd : 1 ≤ e * X / d := Nat.div_pos (Nat.le_of_dvd (by positivity) hdA) hdp
  have hAd' : e * X / d * d = e * X := Nat.div_mul_cancel hdA
  have hb1p : 0 < b1 := by
    rcases Nat.eq_zero_or_pos b1 with h0 | h0
    · rw [h0] at hx'; omega
    · exact h0
  have hb2p : 0 < b2 := by
    rcases Nat.eq_zero_or_pos b2 with h0 | h0
    · rw [h0] at hy'; omega
    · exact h0
  -- `Y ≤ 13 b₁ b₂`
  set Y := max (e * X / d) (max ((b1 + b2) * max b1 b2) ((b1 + b2) * (K * h / d))) with hYd
  have hY1 : e * X / d ≤ Y := le_max_left _ _
  have hY2 : (b1 + b2) * max b1 b2 ≤ Y := le_trans (le_max_left _ _) (le_max_right _ _)
  have hYp : 0 < Y := by omega
  have hmain : Y ≤ 13 * (b1 * b2) := by
    have : ¬ (0 < Y ∧ 13 * (Y + b1 * b2) < 14 * Y) := by simpa using hns
    omega
  -- `d ∣ e h`
  have hcop : Nat.Coprime X K := by
    have c1 : Nat.Coprime p r1 := (Nat.coprime_primes hp hr1).mpr hpr1
    have c2 : Nat.Coprime p r2 := (Nat.coprime_primes hp hr2).mpr hpr2
    exact Nat.Coprime.mul_right (Nat.Coprime.pow _ _ c1) (Nat.Coprime.pow _ _ c2)
  have hdeh : d ∣ e * h := by
    have h1 : d ∣ Nat.gcd (K * h) e * Nat.gcd (K * h) X := by
      rw [hd, Nat.gcd_comm]; exact Nat.gcd_mul_right_dvd_mul_gcd _ _ _
    have h2 : Nat.gcd (K * h) X ∣ h := by
      rw [Nat.gcd_comm, Nat.gcd_mul_right_right_of_gcd_eq_one hcop]
      exact Nat.gcd_dvd_right _ _
    exact h1.trans (mul_dvd_mul (Nat.gcd_dvd_right _ _) h2)
  have hdle : d ≤ e * h := Nat.le_of_dvd (by positivity) hdeh
  -- (F1)
  have hA : e * X ≤ 13 * (b1 * b2) * d := by
    have h1 : e * X / d ≤ 13 * (b1 * b2) := le_trans hY1 hmain
    have h2 := Nat.mul_le_mul_right d h1
    calc e * X = e * X / d * d := hAd'.symm
      _ ≤ 13 * (b1 * b2) * d := h2
  have hF1a : X ≤ 13 * (b1 * b2) * h := by
    have h3 : 13 * (b1 * b2) * d ≤ 13 * (b1 * b2) * (e * h) := Nat.mul_le_mul_left _ hdle
    have : e * X ≤ e * (13 * (b1 * b2) * h) := by
      calc e * X ≤ 13 * (b1 * b2) * d := hA
        _ ≤ 13 * (b1 * b2) * (e * h) := h3
        _ = e * (13 * (b1 * b2) * h) := by ring
    exact Nat.le_of_mul_le_mul_left this hep
  have hxy : x * y = b1 * b2 * h * h := by rw [← hx', ← hy']; ring
  refine ⟨?_, ?_, ?_, ?_⟩
  · have h5 : 13 * (b1 * b2) * h ≤ 13 * (b1 * b2) * h * h := Nat.le_mul_of_pos_right _ hhp
    calc X ≤ 13 * (x * y) := by rw [hxy]; linarith
      _ = 13 * (u + 1) * (v + 1) * r1 * r2 := by rw [hx, hy]; ring
  · -- balance
    have hm1 : b1 ≤ max b1 b2 := le_max_left _ _
    have hbal : b1 ≤ 12 * b2 := by
      have h6 : (b1 + b2) * b1 ≤ 13 * (b1 * b2) :=
        le_trans (le_trans (Nat.mul_le_mul_left (b1 + b2) hm1) hY2) hmain
      have : b1 * (b1 + b2) ≤ b1 * (13 * b2) := by
        calc b1 * (b1 + b2) = (b1 + b2) * b1 := by ring
          _ ≤ 13 * (b1 * b2) := h6
          _ = b1 * (13 * b2) := by ring
      have := Nat.le_of_mul_le_mul_left this hb1p
      omega
    have : b1 * h ≤ 12 * (b2 * h) := by
      have := Nat.mul_le_mul_right h hbal; linarith
    rw [hx', hy'] at this
    calc (u + 1) * r2 = x := by rw [hx]
      _ ≤ 12 * y := this
      _ = 12 * (v + 1) * r1 := by rw [hy]; ring
  · have hm2 : b2 ≤ max b1 b2 := le_max_right _ _
    have hbal : b2 ≤ 12 * b1 := by
      have h6 : (b1 + b2) * b2 ≤ 13 * (b1 * b2) :=
        le_trans (le_trans (Nat.mul_le_mul_left (b1 + b2) hm2) hY2) hmain
      have : b2 * (b1 + b2) ≤ b2 * (13 * b1) := by
        calc b2 * (b1 + b2) = (b1 + b2) * b2 := by ring
          _ ≤ 13 * (b1 * b2) := h6
          _ = b2 * (13 * b1) := by ring
      have := Nat.le_of_mul_le_mul_left this hb2p
      omega
    have : b2 * h ≤ 12 * (b1 * h) := by
      have := Nat.mul_le_mul_right h hbal; linarith
    rw [hx', hy'] at this
    calc (v + 1) * r1 = y := by rw [hy]
      _ ≤ 12 * x := this
      _ = 12 * (u + 1) * r2 := by rw [hx]; ring
  · intro hu hv
    have hu0 : u = 0 := by omega
    have hv0 : v = 0 := by omega
    subst hu0 hv0
    have hK1 : K = 1 := by rw [hK]; simp
    have hh1 : h = 1 := by
      rw [hh, hx, hy]; simp only [zero_add, one_mul]
      exact (Nat.coprime_primes hr2 hr1).mpr (Ne.symm hr12)
    have hd1 : d = 1 := by
      have : d ∣ K * h := Nat.gcd_dvd_right _ _
      rw [hK1, hh1] at this; exact Nat.dvd_one.mp this
    have hb1' : b1 = r2 := by rw [hb1d, hh1, hx]; simp
    have hb2' : b2 = r1 := by rw [hb2d, hh1, hy]; simp
    rw [hd1, hb1', hb2'] at hA
    linarith

/-! ## Growth lemmas -/

lemma growA13 (b : ℕ) (hb : 24 ≤ b) : 389376 * b ^ 4 + 1 < 3 ^ b := by
  induction b, hb using Nat.le_induction with
  | base => norm_num
  | succ n hn ih =>
    have h20 : 24 * n ^ 3 ≤ n ^ 4 := by
      rw [show n ^ 4 = n * n ^ 3 by ring]; exact Nat.mul_le_mul_right _ hn
    have h2 : n ^ 2 ≤ n ^ 3 := Nat.pow_le_pow_right (by omega) (by norm_num)
    have h1 : n ≤ n ^ 2 := by nlinarith
    have h4 : (n + 1) ^ 4 ≤ 3 * n ^ 4 := by nlinarith
    rw [pow_succ 3 n]
    nlinarith

lemma growB13 (n : ℕ) (hn : 7 ≤ n) : 26 * (n + 1) ^ 2 < 3 ^ n := by
  induction n, hn using Nat.le_induction with
  | base => norm_num
  | succ m hm ih =>
    rw [pow_succ 3 m]
    nlinarith

/-! ## Soundness of the checkers -/

lemma okA13_sound (a b t Xm M p e : ℕ) (h : okA13 a b t Xm M = true) (hpe : p ^ e = M)
    (he : 2 ≤ e) (hp3 : 3 ≤ p) (hX : p ^ (e - 1) ≤ Xm) :
    tupOK13 (p, e, 2, a, t, b) = true ∧ tupOK13 (p, e, t, b, 2, a) = true := by
  unfold okA13 at h
  rw [List.all_eq_true] at h
  have h3 : 3 ^ (e - 1) ≤ Xm := (Nat.pow_le_pow_left hp3 _).trans hX
  have hlog : e < Nat.log2 Xm + 2 := by
    have hXm0 : Xm ≠ 0 := by have := Nat.one_le_pow (e - 1) 3 (by norm_num); omega
    have : e - 1 ≤ Nat.log2 Xm :=
      (Nat.le_log2 hXm0).mpr ((Nat.pow_le_pow_left (by norm_num) _).trans h3)
    omega
  have H := h e (List.mem_range.mpr hlog)
  rw [if_pos ⟨he, h3⟩] at H
  have := rootOk_sound M e _ H p hpe (by omega)
  simpa [Bool.and_eq_true] using this

/-- **Case A** (`p` odd, the even prime power is `2^a`). -/
theorem caseA13 (p e a t b : ℕ) (hp : p.Prime) (hp2 : p ≠ 2)
    (ht : t.Prime) (ht2 : t ≠ 2) (he : 2 ≤ e) (ha : 1 ≤ a) (hb : 1 ≤ b)
    (heq : p ^ e + 1 = 2 ^ a * t ^ b ∨ 2 ^ a * t ^ b + 1 = p ^ e)
    (hF1 : p ^ (e - 1) ≤ 26 * a * b * t) (hF2a : a * t ≤ 24 * b)
    (hF2b : 2 * b ≤ 12 * a * t) :
    tupOK13 (p, e, 2, a, t, b) = true ∧ tupOK13 (p, e, t, b, 2, a) = true := by
  have hp3 : 3 ≤ p := by have := hp.two_le; omega
  have ht3 : 3 ≤ t := by have := ht.two_le; omega
  have hpX : p ≤ p ^ (e - 1) := by
    calc p = p ^ 1 := (pow_one p).symm
      _ ≤ p ^ (e - 1) := Nat.pow_le_pow_right hp.pos (by omega)
  have hpe : p ^ e = p * p ^ (e - 1) := by
    rw [← pow_succ']; congr 1; omega
  have hN : 2 ^ a * t ^ b ≤ p ^ (e - 1) * p ^ (e - 1) + 1 := by
    have : p * p ^ (e - 1) ≤ p ^ (e - 1) * p ^ (e - 1) := Nat.mul_le_mul_right _ hpX
    omega
  have hXb : p ^ (e - 1) ≤ 624 * b ^ 2 := by
    calc p ^ (e - 1) ≤ 26 * a * b * t := hF1
      _ = 26 * b * (a * t) := by ring
      _ ≤ 26 * b * (24 * b) := Nat.mul_le_mul_left _ hF2a
      _ = 624 * b ^ 2 := by ring
  have hXX : p ^ (e - 1) * p ^ (e - 1) ≤ 389376 * b ^ 4 := by
    calc p ^ (e - 1) * p ^ (e - 1) ≤ (624 * b ^ 2) * (624 * b ^ 2) := Nat.mul_le_mul hXb hXb
      _ = 389376 * b ^ 4 := by ring
  have h3b : 3 ^ b ≤ 2 ^ a * t ^ b :=
    calc 3 ^ b ≤ t ^ b := Nat.pow_le_pow_left ht3 b
      _ ≤ 2 ^ a * t ^ b := Nat.le_mul_of_pos_left _ (by positivity)
  have hb23 : b ≤ 23 := by
    by_contra hc
    push Not at hc
    have hg := growA13 b (by omega)
    omega
  have hX330 : p ^ (e - 1) ≤ 330096 := by
    have : b ^ 2 ≤ 23 ^ 2 := Nat.pow_le_pow_left hb23 2
    omega
  have ha36 : a ≤ 36 := by
    by_contra hc
    push Not at hc
    have h2a : 2 ^ 37 ≤ 2 ^ a := Nat.pow_le_pow_right (by norm_num) (by omega)
    have h2N : 2 ^ a ≤ 2 ^ a * t ^ b := Nat.le_mul_of_pos_right _ (by positivity)
    have := Nat.mul_le_mul hX330 hX330
    norm_num at h2a this
    omega
  have hta : t ≤ 24 * b / a := (Nat.le_div_iff_mul_le (by omega)).mpr (by linarith)
  have hXm : p ^ (e - 1) ≤ 26 * a * b * t := hF1
  have hNm : 2 ^ a * t ^ b ≤ 26 * a * b * t * (26 * a * b * t) + 1 := by
    have := Nat.mul_le_mul hXm hXm; omega
  have hchk := chkA13_ok
  unfold chkA13 at hchk
  rw [List.all_eq_true] at hchk
  have H1 := hchk a (List.mem_range.mpr (by omega))
  rw [List.all_eq_true] at H1
  have H2 := H1 b (List.mem_range.mpr (by omega))
  rw [if_pos ⟨ha, hb⟩, List.all_eq_true] at H2
  have H3 := H2 t (List.mem_range.mpr (by omega))
  dsimp only at H3
  rw [if_pos ⟨ht3, hF2b⟩, if_pos hNm, Bool.and_eq_true] at H3
  rcases heq with h | h
  · exact okA13_sound _ _ _ _ _ p e H3.1 (by omega) he hp3 hXm
  · exact okA13_sound _ _ _ _ _ p e H3.2 (by omega) he hp3 hXm

/-- Case B1 core: the smaller factor `m` of `M = 2^e ∓ 1` is found by the scan. -/
lemma caseB1_aux (e m n : ℕ) (he : 2 ≤ e) (he26 : e ≤ 26)
    (hm3 : 3 ≤ m) (hmn : m < n) (heq : 2 ^ e + 1 = m * n ∨ m * n + 1 = 2 ^ e) :
    tupOK13 (2, e, m, 1, n, 1) = true ∧ tupOK13 (2, e, n, 1, m, 1) = true := by
  have hdiv : m * n / m = n := Nat.mul_div_cancel_left n (by omega)
  have hmm : m * m < m * n := Nat.mul_lt_mul_of_pos_left hmn (by omega)
  have he27 : e < 27 := by omega
  have hchk := chkB1_13_ok
  unfold chkB1_13 at hchk
  rw [List.all_eq_true] at hchk
  have H1 := hchk e (List.mem_range.mpr he27)
  rw [List.all_eq_true] at H1
  have key : ∀ M : ℕ, M = m * n →
      (decide (M < (iroot M 2 + 1) * (iroot M 2 + 1)) &&
        (List.range (iroot M 2 + 1)).all fun j =>
          if 2 ≤ e ∧ 3 ≤ j ∧ M % j = 0 ∧ j < M / j then
            tupOK13 (2, e, j, 1, M / j, 1) && tupOK13 (2, e, M / j, 1, j, 1)
          else true) = true →
      tupOK13 (2, e, m, 1, n, 1) = true ∧ tupOK13 (2, e, n, 1, m, 1) = true := by
    rintro M rfl H
    rw [Bool.and_eq_true, decide_eq_true_eq, List.all_eq_true] at H
    obtain ⟨hk, H⟩ := H
    have hmk : m < iroot (m * n) 2 + 1 := by
      by_contra hc
      push Not at hc
      have := Nat.mul_le_mul hc hc
      omega
    have H3 := H m (List.mem_range.mpr hmk)
    rw [hdiv, if_pos ⟨he, hm3, Nat.mul_mod_right _ _, hmn⟩, Bool.and_eq_true] at H3
    exact H3
  rcases heq with h | h
  · have H2 := H1 1 (List.mem_range.mpr (by omega))
    dsimp only at H2
    rw [if_neg (by omega)] at H2
    exact key _ h H2
  · have H2 := H1 0 (List.mem_range.mpr (by omega))
    dsimp only at H2
    rw [if_pos rfl] at H2
    exact key _ (by omega) H2

/-- **Case B1** (`p = 2`, `e₁ = e₂ = 1`). -/
theorem caseB1_13 (e r1 r2 : ℕ) (h1 : 3 ≤ r1) (h2 : 3 ≤ r2)
    (h12 : r1 ≠ r2) (he : 2 ≤ e)
    (heq : 2 ^ e + 1 = r1 * r2 ∨ r1 * r2 + 1 = 2 ^ e)
    (hF : e * 2 ^ (e - 1) ≤ 13 * r1 * r2) :
    tupOK13 (2, e, r1, 1, r2, 1) = true := by
  have hpe : 2 ^ e = 2 * 2 ^ (e - 1) := by rw [← pow_succ']; congr 1; omega
  have he26 : e ≤ 26 := by
    by_contra hc
    push Not at hc
    have h4096 : 2 ^ 26 ≤ 2 ^ (e - 1) := Nat.pow_le_pow_right (by norm_num) (by omega)
    have hN : r1 * r2 ≤ 2 * 2 ^ (e - 1) + 1 := by omega
    nlinarith
  rcases Nat.lt_or_gt_of_ne h12 with hlt | hlt
  · exact (caseB1_aux e r1 r2 he he26 h1 hlt heq).1
  · refine (caseB1_aux e r2 r1 he he26 h2 hlt ?_).2
    rw [mul_comm r2 r1]; exact heq

lemma okB2_13_sound (r1 e1 r2 e2 M e : ℕ) (h : okB2_13 r1 e1 r2 e2 M = true) (hM : 2 ^ e = M) :
    tupOK13 (2, e, r1, e1, r2, e2) = true ∧ tupOK13 (2, e, r2, e2, r1, e1) = true := by
  unfold okB2_13 at h
  have hl : Nat.log2 M = e := by rw [← hM, Nat.log2_two_pow]
  rw [hl, if_pos hM, Bool.and_eq_true] at h
  exact h

/-- **Case B2** (`p = 2`, `e₁ ≥ 2`). -/
theorem caseB2_13 (e r1 e1 r2 e2 : ℕ) (h1 : 3 ≤ r1) (h2 : 3 ≤ r2)
    (he : 2 ≤ e) (he1 : 2 ≤ e1) (he2 : 1 ≤ e2)
    (heq : 2 ^ e + 1 = r1 ^ e1 * r2 ^ e2 ∨ r1 ^ e1 * r2 ^ e2 + 1 = 2 ^ e)
    (hF1 : 2 ^ (e - 1) ≤ 13 * e1 * e2 * r1 * r2) (hF2 : e1 * r2 ≤ 12 * e2 * r1) :
    tupOK13 (2, e, r1, e1, r2, e2) = true ∧ tupOK13 (2, e, r2, e2, r1, e1) = true := by
  obtain ⟨u, rfl⟩ : ∃ u, e1 = u + 1 := ⟨e1 - 1, by omega⟩
  obtain ⟨v, rfl⟩ : ∃ v, e2 = v + 1 := ⟨e2 - 1, by omega⟩
  have hpe : 2 ^ e = 2 * 2 ^ (e - 1) := by rw [← pow_succ']; congr 1; omega
  have hNK : r1 ^ (u + 1) * r2 ^ (v + 1) = r1 ^ u * r2 ^ v * (r1 * r2) := by ring
  have hKp : 1 ≤ r1 ^ u * r2 ^ v := Nat.one_le_iff_ne_zero.mpr (by positivity)
  -- `K ≤ 26 e₁e₂`
  have hK : r1 ^ u * r2 ^ v ≤ 26 * (u + 1) * (v + 1) := by
    have hN : r1 ^ u * r2 ^ v * (r1 * r2) ≤ 26 * (u + 1) * (v + 1) * (r1 * r2) + 1 := by
      rw [← hNK]; rcases heq with h | h <;> nlinarith
    by_contra hc
    push Not at hc
    have h9 : 9 ≤ r1 * r2 := by nlinarith
    have := Nat.mul_le_mul_right (r1 * r2) hc
    nlinarith
  have hu3 : 3 ^ u ≤ r1 ^ u := Nat.pow_le_pow_left (by omega) u
  have hv3 : 3 ^ v ≤ r2 ^ v := Nat.pow_le_pow_left (by omega) v
  have h3uv : 3 ^ (u + v) ≤ r1 ^ u * r2 ^ v := by rw [pow_add]; exact Nat.mul_le_mul hu3 hv3
  have huv : u + v ≤ 6 := by
    by_contra hc
    push Not at hc
    have hg := growB13 (u + v) (by omega)
    have : (u + 1) * (v + 1) ≤ (u + v + 1) ^ 2 := by nlinarith
    nlinarith
  have hr1K : r1 ≤ r1 ^ u * r2 ^ v := by
    calc r1 = r1 ^ 1 * 1 := by ring
      _ ≤ r1 ^ u * r2 ^ v :=
        Nat.mul_le_mul (Nat.pow_le_pow_right (by omega) (by omega)) (Nat.one_le_pow _ _ (by omega))
  have h16 : (u + 1) * (v + 1) ≤ 16 := by
    have hu6 : u ≤ 6 := by omega
    have hv6 : v ≤ 6 := by omega
    interval_cases u <;> interval_cases v <;> omega
  have hr1 : r1 < 417 := by nlinarith
  have hr1u : r1 ^ (u + 1 - 1) ≤ 26 * (u + 1) * (v + 1) := by
    simp only [Nat.add_sub_cancel]
    have : r1 ^ u ≤ r1 ^ u * r2 ^ v := Nat.le_mul_of_pos_right _ (by positivity)
    omega
  have hchk := chkB2_13_ok
  unfold chkB2_13 at hchk
  rw [List.all_eq_true] at hchk
  have H1 := hchk (u + 1) (List.mem_range.mpr (by omega))
  rw [List.all_eq_true] at H1
  have H2 := H1 (v + 1) (List.mem_range.mpr (by omega))
  rw [List.all_eq_true] at H2
  have H3 := H2 r1 (List.mem_range.mpr hr1)
  rw [if_pos ⟨by omega, by omega, h1, hr1u⟩, List.all_eq_true] at H3
  have hr2b : r2 < (if v + 1 = 1 then 12 * (v + 1) * r1 / (u + 1) + 1
      else 26 * (u + 1) * (v + 1) + 1) := by
    split_ifs with hv
    · have : r2 ≤ 12 * (v + 1) * r1 / (u + 1) :=
        (Nat.le_div_iff_mul_le (by positivity)).mpr (by linarith)
      omega
    · have hr2K : r2 ≤ r1 ^ u * r2 ^ v := by
        calc r2 = 1 * r2 ^ 1 := by ring
          _ ≤ r1 ^ u * r2 ^ v :=
            Nat.mul_le_mul (Nat.one_le_pow _ _ (by omega)) (Nat.pow_le_pow_right (by omega) (by omega))
      omega
  have H4 := H3 r2 (List.mem_range.mpr hr2b)
  simp only [Nat.add_sub_cancel] at H4
  rw [if_pos ⟨h2, hK⟩, Bool.and_eq_true] at H4
  rcases heq with h | h
  · exact okB2_13_sound _ _ _ _ _ e H4.1 (by omega)
  · exact okB2_13_sound _ _ _ _ _ e H4.2 (by omega)

/-! ## The reduction `F4Red13` -/

/-- **The F4 reduction at `14/13` (integer statement).** -/
def F4Red13 : Prop :=
  ∀ p e r1 e1 r2 e2 : ℕ, p.Prime → r1.Prime → r2.Prime → p ≠ r1 → p ≠ r2 → r1 ≠ r2 →
    2 ≤ e → 1 ≤ e1 → 1 ≤ e2 →
    (p ^ e + 1 = r1 ^ e1 * r2 ^ e2 ∨ r1 ^ e1 * r2 ^ e2 + 1 = p ^ e) →
    ¬ F36Strict13 ((e * p ^ (e - 1) : ℕ) : ℤ) ((e1 * r1 ^ (e1 - 1) * r2 ^ e2 : ℕ) : ℤ)
      ((e2 * r1 ^ e1 * r2 ^ (e2 - 1) : ℕ) : ℤ) →
    (p, e, r1, e1, r2, e2) ∈ F4List13

lemma mem_of_ok13 (p e r1 e1 r2 e2 : ℕ) (hp : p.Prime) (hr1 : r1.Prime) (hr2 : r2.Prime)
    (hns : strictN13 (e * p ^ (e - 1)) (e1 * r1 ^ (e1 - 1) * r2 ^ e2)
      (e2 * r1 ^ e1 * r2 ^ (e2 - 1)) = false)
    (h : tupOK13 (p, e, r1, e1, r2, e2) = true) : (p, e, r1, e1, r2, e2) ∈ F4List13 := by
  unfold tupOK13 at h
  dsimp only [strictT13] at h
  simp only [hns, comp_prime p hp, comp_prime r1 hr1, comp_prime r2 hr2, Bool.false_or,
    Bool.or_false, decide_eq_true_eq] at h
  exact h

/-- **Proposition F4 at `14/13`, reduction part (machine-checked).** -/
theorem f4Red13 : F4Red13 := by
  intro p e r1 e1 r2 e2 hp hr1 hr2 hpr1 hpr2 hr12 he he1 he2 heq hns
  have hns' : strictN13 (e * p ^ (e - 1)) (e1 * r1 ^ (e1 - 1) * r2 ^ e2)
      (e2 * r1 ^ e1 * r2 ^ (e2 - 1)) = false := by
    rw [strict_iff13] at hns; simpa using hns
  obtain ⟨F1, F2a, F2b, F4⟩ :=
    red_core13 p e r1 e1 r2 e2 hp hr1 hr2 hpr1 hpr2 hr12 he he1 he2 hns'
  apply mem_of_ok13 p e r1 e1 r2 e2 hp hr1 hr2 hns'
  have hr1t := hr1.two_le
  have hr2t := hr2.two_le
  rcases hp.eq_two_or_odd' with rfl | hodd
  · -- `p = 2`
    have h1 : 3 ≤ r1 := by omega
    have h2 : 3 ≤ r2 := by omega
    by_cases hE1 : 2 ≤ e1
    · exact (caseB2_13 e r1 e1 r2 e2 h1 h2 he hE1 he2 heq F1 F2a).1
    · by_cases hE2 : 2 ≤ e2
      · refine (caseB2_13 e r2 e2 r1 e1 h2 h1 he hE2 he1 ?_ (by linarith) F2b).2
        rw [mul_comm (r2 ^ e2)]; exact heq
      · obtain rfl : e1 = 1 := by omega
        obtain rfl : e2 = 1 := by omega
        simp only [pow_one] at heq
        exact caseB1_13 e r1 r2 h1 h2 hr12 he heq (F4 rfl rfl)
  · -- `p` odd: one of `r₁, r₂` is `2`
    have hp2 : p ≠ 2 := by rintro rfl; norm_num at hodd
    have hpo : Odd (p ^ e) := hodd.pow
    have hev : Even (r1 ^ e1 * r2 ^ e2) := by
      rcases heq with h | h
      · rw [← h]; exact Nat.even_add_one.mpr (Nat.not_even_iff_odd.mpr hpo)
      · by_contra hc
        have : Even (p ^ e) := by
          rw [← h]; exact Nat.even_add_one.mpr hc
        exact (Nat.not_even_iff_odd.mpr hpo) this
    have h2 : 2 ∣ r1 ^ e1 * r2 ^ e2 := even_iff_two_dvd.mp hev
    rcases (Nat.Prime.dvd_mul Nat.prime_two).mp h2 with h | h
    · have := (Nat.prime_dvd_prime_iff_eq Nat.prime_two hr1).mp
        (Nat.Prime.dvd_of_dvd_pow Nat.prime_two h)
      subst this
      exact (caseA13 p e e1 r2 e2 hp hp2 hr2 (Ne.symm hr12) he he1 he2 heq
        (by linarith) (by linarith) (by linarith)).1
    · have := (Nat.prime_dvd_prime_iff_eq Nat.prime_two hr2).mp
        (Nat.Prime.dvd_of_dvd_pow Nat.prime_two h)
      subst this
      refine (caseA13 p e e2 r1 e1 hp hp2 hr1 hr12 he he2 he1 ?_ (by linarith)
        (by linarith) (by linarith)).2
      rw [mul_comm (2 ^ e2)]; exact heq

/-! ## The strict F3.6 case -/

lemma of_F36Zs13 (M D : ℝ) (Y b : ℤ) (hD : 0 < D) (hY : 0 < Y) (hb : 13 * (Y + b) < 14 * Y)
    (h : M * (Y : ℝ) ≤ ((Y + b : ℤ) : ℝ) * D) : M < 14 / 13 * D := by
  push_cast at h
  have hY' : (0 : ℝ) < Y := by exact_mod_cast hY
  have hb' : (13 : ℝ) * (Y + b) < 14 * Y := by exact_mod_cast hb
  have h1 : M * Y < 14 / 13 * D * Y := by nlinarith
  exact lt_of_mul_lt_mul_right h1 hY'.le

theorem strict13_1a (q r s β ρ σ : ℕ) (hq : q.Prime) (hr : r.Prime)
    (hs : s.Prime) (hqr : q ≠ r) (hqs : q ≠ s) (hrs : r ≠ s) (hβ : 1 ≤ β) (hρ : 1 ≤ ρ)
    (hσ : 1 ≤ σ) (hsum : 1 + q ^ β = r ^ ρ * s ^ σ)
    (hg : F36Strict13 ((β * q ^ (β - 1) : ℕ) : ℤ) ((ρ * r ^ (ρ - 1) * s ^ σ : ℕ) : ℤ)
      ((σ * r ^ ρ * s ^ (σ - 1) : ℕ) : ℤ)) :
    StrictS (14 / 13) (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]) (wP 1 (q ^ β) ![q, r, s]) := by
  intro z u L1 Δ M lam hz hzK hWz hL1 hu hWu hΔ _hM hMmin hlam _hlammin
  have h := F3b_family1a q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum z u L1 Δ M lam
    hz hzK hWz hL1 hu hWu hΔ hMmin hlam
  simp only at h
  obtain ⟨hY, hb⟩ := hg
  exact of_F36Zs13 M _ _ _ (max_pos_of Δ L1 lam hΔ hL1) hY hb h

theorem strict13_1b (q r s β ρ σ : ℕ) (hq : q.Prime) (hr : r.Prime)
    (hs : s.Prime) (hqr : q ≠ r) (hqs : q ≠ s) (hrs : r ≠ s) (hβ : 1 ≤ β) (hρ : 1 ≤ ρ)
    (hσ : 1 ≤ σ) (hsum : 1 + q ^ β * r ^ ρ = s ^ σ)
    (hg : F36Strict13 ((σ * s ^ (σ - 1) : ℕ) : ℤ) ((β * q ^ (β - 1) * r ^ ρ : ℕ) : ℤ)
      ((ρ * q ^ β * r ^ (ρ - 1) : ℕ) : ℤ)) :
    StrictS (14 / 13) (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s])
      (wP 1 (q ^ β * r ^ ρ) ![q, r, s]) := by
  intro z u L1 Δ M lam hz hzK hWz hL1 hu hWu hΔ _hM hMmin hlam _hlammin
  have h := F3b_family1b q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum z u L1 Δ M lam
    hz hzK hWz hL1 hu hWu hΔ hMmin hlam
  simp only at h
  obtain ⟨hY, hb⟩ := hg
  exact of_F36Zs13 M _ _ _ (max_pos_of Δ L1 lam hΔ hL1) hY hb h

/-! ## Assembly -/

lemma c13 : (1 : ℝ) < 14 / 13 := by norm_num

/-- Family (1a), `β ≥ 2`, `¬ F36Strict13`, `q^β ≠ 64`: the certificate list. -/
theorem list13_1a (q r s β ρ σ : ℕ) (hq : q.Prime) (hr : r.Prime)
    (hs : s.Prime) (hqr : q ≠ r) (hqs : q ≠ s) (hrs : r ≠ s) (hβ : 2 ≤ β) (hρ : 1 ≤ ρ)
    (hσ : 1 ≤ σ) (hsum : 1 + q ^ β = r ^ ρ * s ^ σ) (h64 : q ^ β ≠ 64)
    (hng : ¬ F36Strict13 ((β * q ^ (β - 1) : ℕ) : ℤ) ((ρ * r ^ (ρ - 1) * s ^ σ : ℕ) : ℤ)
        ((σ * r ^ ρ * s ^ (σ - 1) : ℕ) : ℤ)) :
    StrictS (14 / 13) (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]) (wP 1 (q ^ β) ![q, r, s]) := by
  have hmem := f4Red13 q β r ρ s σ hq hr hs hqr hqs hrs hβ hρ hσ (Or.inl (by omega)) hng
  simp only [F4List13, List.mem_cons, Prod.mk.injEq, List.not_mem_nil, or_false] at hmem
  rcases hmem with
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩
  · norm_num at hsum
  · norm_num at hsum
  · exact strictS_of_sharpS c13 R106.Fam1Cert.sharp_t33
  · exact strictS_of_sharpS c13 R106.Fam1Cert.sharp_t33s
  · norm_num at hsum
  · exact absurd (by norm_num) h64
  · norm_num at hsum
  · exact absurd (by norm_num) h64
  · norm_num at hsum
  · norm_num at hsum
  · norm_num at hsum
  · norm_num at hsum
  · exact strictS_of_sharpS c13 R106.Fam1Cert.sharp_t10
  · exact strictS_of_sharpS c13 R106.Fam1Cert.sharp_t10s
  · norm_num at hsum
  · exact strictS_of_sharpS c13 R106.F6Tri.sharp_t28
  · exact strictS_of_sharpS c13 R106.F6Tri.sharp_t28s
  · norm_num at hsum
  · norm_num at hsum
  · norm_num at hsum
  · norm_num at hsum
  · norm_num at hsum
  · exact strictS_of_sharpS c13 R106.F6Tri.sharp_t26
  · norm_num at hsum
  · norm_num at hsum
  · exact strictS_of_sharpS c13 R106.F6Tri.sharp_t26s
  · exact strictS_of_sharpS c13 R106.Fam1Cert.sharp_t50
  · norm_num at hsum
  · norm_num at hsum
  · exact strictS_of_sharpS c13 R106.Fam1Cert.sharp_t50s
  · norm_num at hsum
  · norm_num at hsum
  · exact strictS_of_sharpS c13 R106.F6Tri.sharp_t1682
  · exact strictS_of_sharpS c13 R106.F6Tri.sharp_t1682s

/-- Family (1b), `σ ≥ 2`, `¬ F36Strict13`, `q^β r^ρ ≠ 2047`: the certificate list. -/
theorem list13_1b (q r s β ρ σ : ℕ) (hq : q.Prime) (hr : r.Prime)
    (hs : s.Prime) (hqr : q ≠ r) (hqs : q ≠ s) (hrs : r ≠ s) (hβ : 1 ≤ β) (hρ : 1 ≤ ρ)
    (hσ : 2 ≤ σ) (hsum : 1 + q ^ β * r ^ ρ = s ^ σ) (h2047 : q ^ β * r ^ ρ ≠ 2047)
    (hng : ¬ F36Strict13 ((σ * s ^ (σ - 1) : ℕ) : ℤ) ((β * q ^ (β - 1) * r ^ ρ : ℕ) : ℤ)
        ((ρ * q ^ β * r ^ (ρ - 1) : ℕ) : ℤ)) :
    StrictS (14 / 13) (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s])
      (wP 1 (q ^ β * r ^ ρ) ![q, r, s]) := by
  have hmem := f4Red13 s σ q β r ρ hs hq hr (Ne.symm hqs) (Ne.symm hrs) hqr hσ hβ hρ
    (Or.inr (by omega)) hng
  simp only [F4List13, List.mem_cons, Prod.mk.injEq, List.not_mem_nil, or_false] at hmem
  rcases hmem with
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩
  · exact strictS_of_sharpS c13 R106.Fam1Cert.sharp_t16
  · exact strictS_of_sharpS c13 R106.Fam1Cert.sharp_t16s
  · norm_num at hsum
  · norm_num at hsum
  · exact strictS_of_sharpS c13 R106.Fam1Cert.sharp_t64
  · norm_num at hsum
  · exact strictS_of_sharpS c13 R106.Fam1Cert.sharp_t64s
  · norm_num at hsum
  · exact strictS_of_sharpS c13 R106.F6Tri.sharp_t512
  · exact strictS_of_sharpS c13 R106.F6Tri.sharp_t512s
  · exact absurd (by norm_num) h2047
  · exact absurd (by norm_num) h2047
  · norm_num at hsum
  · norm_num at hsum
  · exact strictS_of_sharpS c13 R106.F6Tri.sharp_t27
  · norm_num at hsum
  · norm_num at hsum
  · exact strictS_of_sharpS c13 R106.F6Tri.sharp_t27s
  · exact strictS_of_sharpS c13 R106.F6Tri.sharp_t81
  · exact strictS_of_sharpS c13 R106.F6Tri.sharp_t81s
  · exact strictS_of_sharpS c13 R106.F6Tri.sharp_t243
  · exact strictS_of_sharpS c13 R106.F6Tri.sharp_t243s
  · norm_num at hsum
  · exact strictS_of_sharpS c13 R106.Fam1Cert.sharp_t25
  · exact strictS_of_sharpS c13 R106.Fam1Cert.sharp_t25s
  · norm_num at hsum
  · norm_num at hsum
  · exact strictS_of_sharpS c13 R106.F6Tri.sharp_t49
  · exact strictS_of_sharpS c13 R106.F6Tri.sharp_t49s
  · norm_num at hsum
  · exact strictS_of_sharpS c13 R106.F6Tri.sharp_t289
  · exact strictS_of_sharpS c13 R106.F6Tri.sharp_t289s
  · norm_num at hsum
  · norm_num at hsum

/-- **Family 1 at `14/13` (machine-checked).** -/
theorem fam1HypS13 : Fam1HypS13 := by
  refine ⟨?_, ?_⟩
  · intro q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum h64
    rcases Nat.lt_or_ge β 2 with hβ1 | hβ2
    · obtain rfl : β = 1 := by omega
      exact strictS_of_sharpS c13
        (R106.Fam1Proof.sharp1_1a q r s ρ σ hq hr hs hqr hqs hrs hρ hσ hsum)
    · by_cases hg : F36Strict13 ((β * q ^ (β - 1) : ℕ) : ℤ) ((ρ * r ^ (ρ - 1) * s ^ σ : ℕ) : ℤ)
          ((σ * r ^ ρ * s ^ (σ - 1) : ℕ) : ℤ)
      · exact strict13_1a q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum hg
      · exact list13_1a q r s β ρ σ hq hr hs hqr hqs hrs hβ2 hρ hσ hsum h64 hg
  · intro q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum h2047
    rcases Nat.lt_or_ge σ 2 with hσ1 | hσ2
    · obtain rfl : σ = 1 := by omega
      exact strictS_of_sharpS c13
        (R106.Fam1Proof.sharp1_1b q r s β ρ hq hr hs hqr hqs hrs hβ hρ hsum)
    · by_cases hg : F36Strict13 ((σ * s ^ (σ - 1) : ℕ) : ℤ) ((β * q ^ (β - 1) * r ^ ρ : ℕ) : ℤ)
          ((ρ * q ^ β * r ^ (ρ - 1) : ℕ) : ℤ)
      · exact strict13_1b q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum hg
      · exact list13_1b q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ2 hsum h2047 hg

/-- **The record `1 + 64 = 65`** has ratio exactly `14/13`. -/
theorem sharp65 : ∀ q r s β ρ σ : ℕ, q.Prime → r.Prime → s.Prime → q ≠ r → q ≠ s → r ≠ s →
    1 ≤ β → 1 ≤ ρ → 1 ≤ σ → 1 + q ^ β = r ^ ρ * s ^ σ → q ^ β = 64 →
    SharpS (14 / 13) (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]) (wP 1 (q ^ β) ![q, r, s]) := by
  intro q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum h64
  have hq2 : q = 2 := by
    have h1 : q ∣ 2 ^ 6 := by rw [show (2 : ℕ) ^ 6 = 64 by norm_num, ← h64]; exact dvd_pow_self q (by omega)
    exact (Nat.prime_dvd_prime_iff_eq hq Nat.prime_two).mp (hq.dvd_of_dvd_pow h1)
  subst hq2
  have hβ6 : β = 6 := Nat.pow_right_injective (le_refl 2) (by simpa using h64)
  subst hβ6
  have h65 : r ^ ρ * s ^ σ = 5 * 13 := by omega
  have hmem : ∀ x k : ℕ, x.Prime → 1 ≤ k → x ^ k ∣ 5 * 13 → (x = 5 ∨ x = 13) := by
    intro x k hx hk hd
    have hx' : x ∣ 5 * 13 := (dvd_pow_self x (by omega)).trans hd
    rcases (Nat.Prime.dvd_mul hx).mp hx' with h | h
    · exact Or.inl ((Nat.prime_dvd_prime_iff_eq hx (by norm_num)).mp h)
    · exact Or.inr ((Nat.prime_dvd_prime_iff_eq hx (by norm_num)).mp h)
  have hrd : r ^ ρ ∣ 5 * 13 := ⟨s ^ σ, h65.symm⟩
  have hsd : s ^ σ ∣ 5 * 13 := ⟨r ^ ρ, by rw [← h65, mul_comm]⟩
  have hρ2 : ρ ≤ 2 := by
    have hle := Nat.le_of_dvd (by norm_num) hrd
    by_contra hc
    push Not at hc
    have : 5 ^ 3 ≤ r ^ ρ :=
      (Nat.pow_le_pow_left (by have := hr.two_le; rcases hmem r ρ hr hρ hrd with h | h <;> omega) 3).trans
        (Nat.pow_le_pow_right hr.pos hc)
    omega
  have hσ2 : σ ≤ 2 := by
    have hle := Nat.le_of_dvd (by norm_num) hsd
    by_contra hc
    push Not at hc
    have : 5 ^ 3 ≤ s ^ σ :=
      (Nat.pow_le_pow_left (by have := hs.two_le; rcases hmem s σ hs hσ hsd with h | h <;> omega) 3).trans
        (Nat.pow_le_pow_right hs.pos hc)
    omega
  rcases hmem r ρ hr hρ hrd with rfl | rfl <;> rcases hmem s σ hs hσ hsd with rfl | rfl
  · exact absurd rfl hrs
  · interval_cases ρ <;> interval_cases σ <;> first | (norm_num at h65; done) | exact sharp_t65
  · interval_cases ρ <;> interval_cases σ <;> first | (norm_num at h65; done) | exact sharp_t65s
  · exact absurd rfl hrs

end R106.F6Fam1
