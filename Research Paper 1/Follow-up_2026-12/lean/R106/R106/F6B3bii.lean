import R106.F6Split
import R106.F5B3a
import R106.F5B3bii

/-!
# F6 case B3b(ii) at `14/13` (follow-up, 2026-12-02)

`k, e, f ≥ 2`, `e ≠ f`, `Q/f ≤ P/e`, `2/k < Q/f`, and `2^k` is the smallest member, so
`R_max = R_P`, `R_med = R_Q` and the relation is `2^k + P^e = Q^f` or `2^k + Q^f = P^e`.
Same structure as `F5B3bii`, with the `1/13` constants of `RForms13`.

* (N1) gives `P·f ≤ 12·Q·e`; the top two members are within a factor 2, so `e > f` is
  impossible and `f^f · P^(f−e) < 2·(12e)^f` (G2); hence `f < 12 e`.
* (N2−) at `P^e` and at `2^k` (with `R_x + R_y ≤ 2 R_P`, `K ≤ Kb`) give
  `e³·P^(e−1) ≤ 13·Kb·P²` and `k·2^(k−1)·e² ≤ 13·Kb·P²`.
* For `e ≥ 5`, with `Kb ≤ k²e³f³`, two growth arguments give `e ≤ 29` and `k ≤ 83`.
* The kernel box loops over `e ≤ 29`, `f` (`e < f < 12e`), odd `P < Bnd e f` (a bound
  certified at run time from G2, or for `e ≥ 5` from the (N2−) bound at `P^e` with every `k ≤ 83`),
  and `k < e·(log₂ P + 1)`; it solves for `Q` from `Q^f = P^e ∓ 2^k` with `rootOk`.
  For `f ∈ {4, 5}` a cheap residue sieve (`sv`, certified by `sOk_true`) rules out most
  `f`-th powers before the root is computed. The large pair `(e, f) = (4, 5)` (`P < 163075`)
  is split into two boxes.
-/

namespace R106.F6B3bii

-- The kernel boxes below are large; check them one after another to bound peak memory.
set_option Elab.async false
open R106.ClosedF2 R106.Unique R106.F5Glue R106.F5Sym R106.F5Base R106.F5Top R106.F6Glue
open R106.F6Split R106.F5Kit R106.Fam1Chk

/-! ## Residue sieve for `f`-th powers -/

/-- Bit `r` of `mk`. -/
def bit (mk r : ℕ) : Bool := decide (mk / 2 ^ r % 2 = 1)

/-- Pairs `(m, mask)`: bit `r` of `mask` is set for every `f`-th power residue `r` mod `m`. -/
def sieve (f : ℕ) : List (ℕ × ℕ) :=
  if f = 4 then [(17, 73747), (29, 59834499), (37, 25836983939), (41, 1239140336659),
    (53, 796115423306755), (16, 3), (5, 3), (13, 523)]
  else if f = 5 then [(41, 1378818736651), (61, 1154470721324345347),
    (71, 1180594192085416935427), (101, 1309914647515054879075645670467), (25, 17039491),
    (131, 1361145207472481878536924095327897387011), (11, 1027), (31, 1174405219)]
  else []

/-- `false` certifies that `M` is not an `f`-th power. -/
def sv (f M : ℕ) : Bool := (sieve f).all fun p => bit p.2 (M % p.1)

def sOk : Bool := [4, 5].all fun f => (sieve f).all fun p =>
  decide (0 < p.1) && (List.range p.1).all fun x => bit p.2 (x ^ f % p.1)

theorem sOk_true : sOk = true := by decide +kernel

lemma sv_pow (f Q : ℕ) : sv f (Q ^ f) = true := by
  unfold sv
  rw [List.all_eq_true]
  intro p hp
  have hf : f ∈ [4, 5] := by
    unfold sieve at hp
    split_ifs at hp with h4 h5
    · simp [h4]
    · simp [h5]
    · simp at hp
  have h := sOk_true
  unfold sOk at h
  rw [List.all_eq_true] at h
  have h2 : (sieve f).all (fun p =>
      decide (0 < p.1) && (List.range p.1).all fun x => bit p.2 (x ^ f % p.1)) = true := h f hf
  rw [List.all_eq_true] at h2
  have h3 : (decide (0 < p.1) && (List.range p.1).all fun x => bit p.2 (x ^ f % p.1)) = true :=
    h2 p hp
  rw [Bool.and_eq_true, decide_eq_true_eq, List.all_eq_true] at h3
  rw [Nat.pow_mod]
  exact h3.2 _ (List.mem_range.mpr (Nat.mod_lt _ h3.1))

/-- Fourth-power residues mod `1040 = 16·5·13` and fifth-power residues mod `682 = 2·11·31`. -/
def mask4 : ℕ := 638668899348513721425595880739461975585035969930300903944061755462211581039883975213358751108550996249181853284095732233655989947188730221582845089211863998899920808521038620972233272607279068122054462743462467589600884477264379030027309812260622658137423081861377656997727014595525806569619459
def mask5 : ℕ := 10032913024898176781919573024640915814792202298024743863649333671032246203691737921150783458311748920295088747184540520679747274305351148466605400575872692105975057223406337591857922886898295406274692513795

theorem mask4_ok : (List.range 1040).all (fun x => bit mask4 (x ^ 4 % 1040)) = true := by
  decide +kernel
theorem mask5_ok : (List.range 682).all (fun x => bit mask5 (x ^ 5 % 682)) = true := by
  decide +kernel

/-! ## Kernel box -/

/-- The root check of one `(e, f, P, k)` cell: no `Q` with `Q^f = P^e ∓ 2^k` is `Bad13`. -/
def cellB (e f P k : ℕ) : Bool :=
  [P ^ e - 2 ^ k, P ^ e + 2 ^ k].all fun M => !(sv f M) || rootOk M f fun Q =>
    !(decide (3 ≤ Q ∧ Q * e ≤ P * f ∧ 2 * f < k * Q ∧ P * f ≤ 12 * Q * e)) ||
      !(badB k P e Q f)

/-- One `(e, f, P, k)` cell. -/
def kOk (e f P k : ℕ) : Bool :=
  !(decide (2 ≤ k ∧ 2 ^ k < P ^ e ∧ k * 2 ^ (k - 1) * e ^ 2 ≤ 13 * Kb k e f * P ^ 2 ∧
      e ^ 3 * P ^ (e - 1) ≤ 13 * Kb k e f * P ^ 2)) || cellB e f P k

def pOk (e f P : ℕ) : Bool :=
  !(decide (3 ≤ P ∧ P % 2 = 1 ∧ f ^ f * P ^ (f - e) < 2 * (12 * e) ^ f)) ||
  (List.range (e * (Nat.log2 P + 1))).all fun k => kOk e f P k

def KM (e f : ℕ) : ℕ := (List.range 84).foldl (fun m k => max m (Kb k e f)) 0
def B2 (e f : ℕ) : ℕ := iroot ((2 * (12 * e) ^ f - 1) / f ^ f) (f - e) + 1
def B3 (e f : ℕ) : ℕ := iroot (13 * KM e f / e ^ 3) (e - 3) + 1
def Bnd (e f : ℕ) : ℕ := if 5 ≤ e then min (B2 e f) (B3 e f) else B2 e f

def bChk (e f : ℕ) : Bool :=
  decide (2 * (12 * e) ^ f ≤ f ^ f * Bnd e f ^ (f - e)) ||
  (decide (5 ≤ e) && (List.range 84).all fun k =>
    !(decide (2 ≤ k)) || decide (13 * Kb k e f < e ^ 3 * Bnd e f ^ (e - 3)))

def pRange (e f lo n : ℕ) : Bool := (List.range' lo n).all fun P => pOk e f P

/-- The heavy pairs `(3, 4)` and `(4, 5)` are checked separately (`hBox`). -/
def heavy (e f : ℕ) : Prop := (e = 3 ∧ f = 4) ∨ (e = 4 ∧ f = 5)

instance (e f : ℕ) : Decidable (heavy e f) := by unfold heavy; infer_instance

def pairChk (e f : ℕ) : Bool :=
  !(decide (2 ≤ e ∧ e < f ∧ f < 12 * e)) || decide (2 * (12 * e) ^ f ≤ f ^ f * 3 ^ (f - e)) ||
    (bChk e f && (decide (heavy e f) || pRange e f 0 (Bnd e f)))

def boxE (e : ℕ) : Bool := (List.range (12 * e)).all fun f => pairChk e f

set_option maxRecDepth 100000 in
theorem box2 : boxE 2 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box3 : boxE 3 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box4 : boxE 4 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box5 : boxE 5 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box6 : boxE 6 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box7 : boxE 7 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box8 : boxE 8 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box9 : boxE 9 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box10 : boxE 10 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box11 : boxE 11 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box12 : boxE 12 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box13 : boxE 13 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box14 : boxE 14 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box15 : boxE 15 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box16 : boxE 16 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box17 : boxE 17 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box18 : boxE 18 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box19 : boxE 19 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box20 : boxE 20 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box21 : boxE 21 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box22 : boxE 22 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box23 : boxE 23 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box24 : boxE 24 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box25 : boxE 25 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box26 : boxE 26 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box27 : boxE 27 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box28 : boxE 28 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem box29 : boxE 29 = true := by decide +kernel

/-! ### Heavy pairs: `k` outer, `P` restricted to residue classes mod `m` and to a window -/

/-- `r` (odd) is a possible residue of `P` mod `m`: `P^e ± 2^k` is an `f`-th power residue. -/
def allowed (e m mk k r : ℕ) : Bool :=
  decide (r % 2 = 1) && (bit mk ((r ^ e + 2 ^ k) % m) || bit mk ((r ^ e + (m - 2 ^ k % m)) % m))

/-- Lower bound for `P` from (N2−) at `2^k` (self-certifying). -/
def lo1 (e f k : ℕ) : ℕ :=
  if 13 * Kb k e f * (iroot (k * 2 ^ (k - 1) * e ^ 2 / (13 * Kb k e f)) 2 - 1) ^ 2 <
      k * 2 ^ (k - 1) * e ^ 2 then iroot (k * 2 ^ (k - 1) * e ^ 2 / (13 * Kb k e f)) 2 else 0

/-- Lower bound for `P` from `2^k < P^e` (self-certifying). -/
def lo2 (e k : ℕ) : ℕ := if iroot (2 ^ k) e ^ e ≤ 2 ^ k then iroot (2 ^ k) e + 1 else 0

def loB (e f k : ℕ) : ℕ := max (lo1 e f k) (lo2 e k)

/-- Upper bound for `P`: `Bnd`, and for `e = 4` the (N2−) bound `64 P ≤ 13 Kb` at `P^e`. -/
def hiB (e f k : ℕ) : ℕ := if e = 4 then min (Bnd e f) (13 * Kb k e f / 64 + 1) else Bnd e f

def hBox (e f m mk k0 n : ℕ) : Bool := (List.range' k0 n).all fun k => (List.range m).all fun r =>
  !(allowed e m mk k r) ||
    (List.range' (loB e f k / m) (hiB e f k / m + 1 - loB e f k / m)).all fun j =>
      cellB e f (r + m * j) k

theorem bnd34 : Bnd 3 4 = 13122 := by decide +kernel
theorem bnd45 : Bnd 4 5 = 163075 := by decide +kernel

set_option maxRecDepth 100000 in
theorem h34 : hBox 3 4 1040 mask4 0 42 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem h45a : hBox 4 5 682 mask5 0 29 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem h45b : hBox 4 5 682 mask5 29 4 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem h45c : hBox 4 5 682 mask5 33 5 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem h45d : hBox 4 5 682 mask5 38 4 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem h45e : hBox 4 5 682 mask5 42 28 = true := by decide +kernel

/-! ## Growth -/

lemma bK95 {k : ℕ} (h : 2 ^ k ≤ 2 * (13 ^ 2 * 12 ^ 6) * k ^ 10) : k ≤ 95 := by
  by_contra hc
  push Not at hc
  have := R106.F5B3bii.grow (A := 1) (b := 2) (C := 2 * (13 ^ 2 * 12 ^ 6)) (d := 10) (n0 := 96)
    (by norm_num) (by norm_num) (by norm_num) k hc
  linarith

lemma bE27 {e : ℕ} (h : 3 ^ e ≤ 27 * (13 * 12 ^ 3) * e ^ 5) : e ≤ 27 := by
  by_contra hc
  push Not at hc
  have := R106.F5B3bii.grow (A := 1) (b := 3) (C := 27 * (13 * 12 ^ 3)) (d := 5) (n0 := 28)
    (by norm_num) (by norm_num) (by norm_num) e hc
  linarith

lemma bE29 {e : ℕ} (h : 3 ^ e ≤ 27 * (13 * 12 ^ 3) * 95 ^ 2 * e ^ 3) : e ≤ 29 := by
  by_contra hc
  push Not at hc
  have := R106.F5B3bii.grow (A := 1) (b := 3) (C := 27 * (13 * 12 ^ 3) * 95 ^ 2) (d := 3)
    (n0 := 30) (by norm_num) (by norm_num) (by norm_num) e hc
  linarith

lemma bK83 {k : ℕ} (h : 2 ^ k ≤ 2 * (13 ^ 2 * 12 ^ 6) * 29 ^ 7 * k ^ 3) : k ≤ 83 := by
  by_contra hc
  push Not at hc
  have := R106.F5B3bii.grow (A := 1) (b := 2) (C := 2 * (13 ^ 2 * 12 ^ 6) * 29 ^ 7) (d := 3)
    (n0 := 84) (by norm_num) (by norm_num) (by norm_num) k hc
  linarith

/-- Global bounds for `e ≥ 5`, from (N2−) at `P^e` and at `2^k`. -/
lemma glob {k e f P : ℕ} (hk : 2 ≤ k) (he5 : 5 ≤ e) (hP3 : 3 ≤ P)
    (hf12 : f < 12 * e)
    (t1 : P ^ (e - 3) ≤ 13 * k ^ 2 * f ^ 3)
    (t2 : 2 ^ (k - 1) ≤ 13 * k * e * f ^ 3 * P ^ 2) : e ≤ 29 ∧ k ≤ 83 := by
  have hP2 : P ^ 2 ≤ P ^ (e - 3) := Nat.pow_le_pow_right (by omega) (by omega)
  have hf6 : f ^ 6 ≤ (12 * e) ^ 6 := Nat.pow_le_pow_left hf12.le 6
  have hf3 : f ^ 3 ≤ (12 * e) ^ 3 := Nat.pow_le_pow_left hf12.le 3
  have i1 : 2 ^ k ≤ 2 * (13 ^ 2 * 12 ^ 6) * (k ^ 3 * e ^ 7) := by
    have u1 : 2 ^ (k - 1) ≤ 13 ^ 2 * k ^ 3 * e * f ^ 6 := by
      calc 2 ^ (k - 1) ≤ 13 * k * e * f ^ 3 * P ^ 2 := t2
        _ ≤ 13 * k * e * f ^ 3 * P ^ (e - 3) := Nat.mul_le_mul_left _ hP2
        _ ≤ 13 * k * e * f ^ 3 * (13 * k ^ 2 * f ^ 3) := Nat.mul_le_mul_left _ t1
        _ = 13 ^ 2 * k ^ 3 * e * f ^ 6 := by ring
    have h2k : 2 ^ k = 2 * 2 ^ (k - 1) := by rw [← pow_succ']; congr 1; omega
    calc 2 ^ k = 2 * 2 ^ (k - 1) := h2k
      _ ≤ 2 * (13 ^ 2 * k ^ 3 * e * f ^ 6) := Nat.mul_le_mul_left _ u1
      _ ≤ 2 * (13 ^ 2 * k ^ 3 * e * (12 * e) ^ 6) :=
        Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ hf6)
      _ = 2 * (13 ^ 2 * 12 ^ 6) * (k ^ 3 * e ^ 7) := by ring
  have i2 : 3 ^ e ≤ 27 * (13 * 12 ^ 3) * (k ^ 2 * e ^ 3) := by
    have h3 : 3 ^ e = 27 * 3 ^ (e - 3) := by
      rw [show (27 : ℕ) = 3 ^ 3 by rfl, ← pow_add]; congr 1; omega
    have h3P : 3 ^ (e - 3) ≤ P ^ (e - 3) := Nat.pow_le_pow_left hP3 _
    calc 3 ^ e = 27 * 3 ^ (e - 3) := h3
      _ ≤ 27 * P ^ (e - 3) := Nat.mul_le_mul_left _ h3P
      _ ≤ 27 * (13 * k ^ 2 * f ^ 3) := Nat.mul_le_mul_left _ t1
      _ ≤ 27 * (13 * k ^ 2 * (12 * e) ^ 3) :=
        Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ hf3)
      _ = 27 * (13 * 12 ^ 3) * (k ^ 2 * e ^ 3) := by ring
  have hm : k ≤ 95 ∧ e ≤ 95 := by
    rcases le_total e k with hek | hke
    · have : k ^ 3 * e ^ 7 ≤ k ^ 10 := by
        calc k ^ 3 * e ^ 7 ≤ k ^ 3 * k ^ 7 := Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hek 7)
          _ = k ^ 10 := by ring
      have := bK95 (i1.trans (Nat.mul_le_mul_left _ this))
      omega
    · have : k ^ 2 * e ^ 3 ≤ e ^ 5 := by
        calc k ^ 2 * e ^ 3 ≤ e ^ 2 * e ^ 3 := Nat.mul_le_mul_right _ (Nat.pow_le_pow_left hke 2)
          _ = e ^ 5 := by ring
      have := bE27 (i2.trans (Nat.mul_le_mul_left _ this))
      omega
  have he29 : e ≤ 29 := by
    apply bE29
    calc 3 ^ e ≤ 27 * (13 * 12 ^ 3) * (k ^ 2 * e ^ 3) := i2
      _ ≤ 27 * (13 * 12 ^ 3) * (95 ^ 2 * e ^ 3) :=
        Nat.mul_le_mul_left _ (Nat.mul_le_mul_right _ (Nat.pow_le_pow_left hm.1 2))
      _ = 27 * (13 * 12 ^ 3) * 95 ^ 2 * e ^ 3 := by ring
  refine ⟨he29, bK83 ?_⟩
  calc 2 ^ k ≤ 2 * (13 ^ 2 * 12 ^ 6) * (k ^ 3 * e ^ 7) := i1
    _ ≤ 2 * (13 ^ 2 * 12 ^ 6) * (k ^ 3 * 29 ^ 7) :=
      Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left he29 7))
    _ = 2 * (13 ^ 2 * 12 ^ 6) * 29 ^ 7 * k ^ 3 := by ring

/-! ## Real-number step for (N2−) when `R_max = P/e` -/

lemma key3 (A K Kb M S P e : ℝ) (hK0 : 0 ≤ K) (hK : K ≤ Kb) (hM : 0 ≤ M) (hS0 : 0 ≤ S)
    (hS : S ≤ 2 * M) (hMe : M * e = P) (h : 2 * A ≤ 13 * K * M * S) :
    A * e ^ 2 ≤ 13 * Kb * P ^ 2 := by
  have hKb0 : 0 ≤ Kb := hK0.trans hK
  have h1 : K * M * S ≤ Kb * M * (2 * M) :=
    mul_le_mul (mul_le_mul_of_nonneg_right hK hM) hS hS0 (by positivity)
  have h2 : A ≤ 13 * Kb * M ^ 2 := by nlinarith
  calc A * e ^ 2 ≤ 13 * Kb * M ^ 2 * e ^ 2 := mul_le_mul_of_nonneg_right h2 (sq_nonneg e)
    _ = 13 * Kb * (M * e) ^ 2 := by ring
    _ = 13 * Kb * P ^ 2 := by rw [hMe]

/-! ## Box coverage -/

lemma boxAll (e : ℕ) (h1 : 2 ≤ e) (h2 : e ≤ 29) : boxE e = true := by
  interval_cases e
  · exact box2
  · exact box3
  · exact box4
  · exact box5
  · exact box6
  · exact box7
  · exact box8
  · exact box9
  · exact box10
  · exact box11
  · exact box12
  · exact box13
  · exact box14
  · exact box15
  · exact box16
  · exact box17
  · exact box18
  · exact box19
  · exact box20
  · exact box21
  · exact box22
  · exact box23
  · exact box24
  · exact box25
  · exact box26
  · exact box27
  · exact box28
  · exact box29

/-- Residue step for the second relation `Q^f + 2^k = P^e`. -/
lemma mod_sub_step {m a b c r : ℕ} (hm : 0 < m) (hrc : r % m = c % m) (habc : a + b = c) :
    (r + (m - b % m)) % m = a % m := by
  have h1 : (r + (m - b % m)) % m = (c + (m - b % m)) % m := by
    rw [Nat.add_mod r, hrc, ← Nat.add_mod]
  have hb := Nat.div_add_mod b m
  have hbl := Nat.mod_lt b hm
  have h2 : c + (m - b % m) = a + m * (b / m + 1) := by
    rw [Nat.mul_add, Nat.mul_one]
    generalize m * (b / m) = u at hb ⊢
    omega
  rw [h1, h2, Nat.add_mul_mod_self_left]

lemma hBox_sound {e f m mk k0 n k P Q : ℕ} (hb : hBox e f m mk k0 n = true) (hm : 0 < m)
    (hm2 : m % 2 = 0) (hmk : ∀ x, x < m → bit mk (x ^ f % m) = true) (hk : k0 ≤ k)
    (hk' : k < k0 + n) (hPo : P % 2 = 1) (hlo : loB e f k ≤ P) (hhi : P < hiB e f k)
    (hrel : 2 ^ k + P ^ e = Q ^ f ∨ 2 ^ k + Q ^ f = P ^ e) : cellB e f P k = true := by
  unfold hBox at hb
  simp only [List.all_eq_true, List.mem_range'_1, List.mem_range] at hb
  have h1 := hb k ⟨hk, hk'⟩ (P % m) (Nat.mod_lt _ hm)
  have hrP : (P % m) ^ e % m = P ^ e % m := (Nat.pow_mod P e m).symm
  have hal : allowed e m mk k (P % m) = true := by
    unfold allowed
    simp only [Bool.and_eq_true, decide_eq_true_eq, Bool.or_eq_true]
    refine ⟨?_, ?_⟩
    · have : P % m % 2 = P % 2 := Nat.mod_mod_of_dvd P (Nat.dvd_of_mod_eq_zero hm2)
      omega
    rcases hrel with r | r
    · left
      have : ((P % m) ^ e + 2 ^ k) % m = (Q % m) ^ f % m := by
        rw [Nat.add_mod, hrP, ← Nat.add_mod, ← Nat.pow_mod, ← r, Nat.add_comm]
      rw [this]; exact hmk _ (Nat.mod_lt _ hm)
    · right
      have : ((P % m) ^ e + (m - 2 ^ k % m)) % m = (Q % m) ^ f % m := by
        rw [← Nat.pow_mod]
        exact mod_sub_step hm hrP (by rw [Nat.add_comm]; exact r)
      rw [this]; exact hmk _ (Nat.mod_lt _ hm)
  rw [hal] at h1
  simp only [Bool.not_true, Bool.false_or, List.all_eq_true, List.mem_range'_1] at h1
  have hd1 : loB e f k / m ≤ P / m := Nat.div_le_div_right hlo
  have hd2 : P / m ≤ hiB e f k / m := Nat.div_le_div_right hhi.le
  have := h1 (P / m) ⟨hd1, by omega⟩
  rwa [Nat.mod_add_div] at this

lemma lo_le {e f k P : ℕ} (h2P : 2 ^ k < P ^ e)
    (g2 : k * 2 ^ (k - 1) * e ^ 2 ≤ 13 * Kb k e f * P ^ 2) : loB e f k ≤ P := by
  unfold loB
  refine max_le ?_ ?_
  · unfold lo1
    split_ifs with h
    · by_contra hc
      push Not at hc
      have h3 : P ^ 2 ≤ (iroot (k * 2 ^ (k - 1) * e ^ 2 / (13 * Kb k e f)) 2 - 1) ^ 2 :=
        Nat.pow_le_pow_left (by omega) 2
      have h4 := Nat.mul_le_mul_left (13 * Kb k e f) h3
      omega
    · exact Nat.zero_le _
  · unfold lo2
    split_ifs with h
    · by_contra hc
      push Not at hc
      have h3 : P ^ e ≤ iroot (2 ^ k) e ^ e := Nat.pow_le_pow_left (by omega) e
      omega
    · exact Nat.zero_le _

lemma hi_lt {e f k P : ℕ} (hPB : P < Bnd e f) (G4 : e = 4 → 64 * P ≤ 13 * Kb k e f) :
    P < hiB e f k := by
  unfold hiB
  split_ifs with h
  · have := G4 h
    refine lt_min hPB ?_
    have : P ≤ 13 * Kb k e f / 64 := (Nat.le_div_iff_mul_le (by norm_num)).mpr (by linarith)
    omega
  · exact hPB

lemma hm4 : ∀ x, x < 1040 → bit mask4 (x ^ 4 % 1040) = true := by
  have h := mask4_ok
  simp only [List.all_eq_true, List.mem_range] at h
  exact h

lemma hm5 : ∀ x, x < 682 → bit mask5 (x ^ 5 % 682) = true := by
  have h := mask5_ok
  simp only [List.all_eq_true, List.mem_range] at h
  exact h

/-- The heavy pairs. -/
lemma heavy_cell {e f k P Q : ℕ} (hH : heavy e f) (hPo : P % 2 = 1) (h2P : 2 ^ k < P ^ e)
    (hPB : P < Bnd e f) (g2 : k * 2 ^ (k - 1) * e ^ 2 ≤ 13 * Kb k e f * P ^ 2)
    (G4 : e = 4 → 64 * P ≤ 13 * Kb k e f)
    (hrel : 2 ^ k + P ^ e = Q ^ f ∨ 2 ^ k + Q ^ f = P ^ e) : cellB e f P k = true := by
  have hlo := lo_le h2P g2
  have hhi := hi_lt hPB G4
  rcases hH with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
  · rw [bnd34] at hPB
    have hk : k < 42 := by
      have : P ^ 3 < 2 ^ 42 :=
        lt_of_lt_of_le (Nat.pow_lt_pow_left hPB (by norm_num)) (by norm_num)
      exact (Nat.pow_lt_pow_iff_right (by norm_num)).mp (h2P.trans this)
    exact hBox_sound h34 (by norm_num) (by norm_num) hm4 (Nat.zero_le _) (by omega) hPo hlo hhi
      hrel
  · rw [bnd45] at hPB
    have hk : k < 70 := by
      have : P ^ 4 < 2 ^ 70 :=
        lt_of_lt_of_le (Nat.pow_lt_pow_left hPB (by norm_num)) (by norm_num)
      exact (Nat.pow_lt_pow_iff_right (by norm_num)).mp (h2P.trans this)
    rcases (by omega : k < 29 ∨ (29 ≤ k ∧ k < 33) ∨ (33 ≤ k ∧ k < 38) ∨ (38 ≤ k ∧ k < 42) ∨
      42 ≤ k) with h | h | h | h | h
    · exact hBox_sound h45a (by norm_num) (by norm_num) hm5 (Nat.zero_le _) (by omega) hPo hlo
        hhi hrel
    · exact hBox_sound h45b (by norm_num) (by norm_num) hm5 h.1 (by omega) hPo hlo hhi hrel
    · exact hBox_sound h45c (by norm_num) (by norm_num) hm5 h.1 (by omega) hPo hlo hhi hrel
    · exact hBox_sound h45d (by norm_num) (by norm_num) hm5 h.1 (by omega) hPo hlo hhi hrel
    · exact hBox_sound h45e (by norm_num) (by norm_num) hm5 h (by omega) hPo hlo hhi hrel

/-! ## The case -/

theorem b3bii : B3bii := by
  intro k P e Q f h hk he hf hef hl hkQ h2P h2Q hN
  obtain ⟨RF, -, hKb⟩ := cforms13 h hN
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
  have hN1 : P * f ≤ 12 * Q * e := by
    have n1 := RF.n1
    rw [hmax, hmed] at n1
    have key : (P * f : ℝ) ≤ 12 * Q * e := by
      have h1 : (P * f : ℝ) = Rr P e * (e * f) := by unfold Rr; field_simp
      have h2 : (12 * Q * e : ℝ) = 12 * Rr Q f * (e * f) := by unfold Rr; field_simp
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
  have hG2 : f ^ f * P ^ (f - e) < 2 * (12 * e) ^ f := by
    have a1 : (f * P) ^ f ≤ (12 * e * Q) ^ f :=
      Nat.pow_le_pow_left (by linarith [hN1]) f
    rw [mul_pow f P, mul_pow (12 * e) Q] at a1
    have hPf : P ^ f = P ^ (f - e) * P ^ e := by rw [← pow_add]; congr 1; omega
    have hpos : 0 < (12 * e) ^ f := by positivity
    have a2 : (12 * e) ^ f * Q ^ f < (12 * e) ^ f * (2 * P ^ e) :=
      Nat.mul_lt_mul_of_pos_left hQ2P hpos
    have a3 : (f ^ f * P ^ (f - e)) * P ^ e < (2 * (12 * e) ^ f) * P ^ e := by
      calc (f ^ f * P ^ (f - e)) * P ^ e = f ^ f * P ^ f := by rw [hPf]; ring
        _ ≤ (12 * e) ^ f * Q ^ f := a1
        _ < (12 * e) ^ f * (2 * P ^ e) := a2
        _ = (2 * (12 * e) ^ f) * P ^ e := by ring
    exact Nat.lt_of_mul_lt_mul_right a3
  have hf12 : f < 12 * e := by
    by_contra hc
    push Not at hc
    have a1 : (12 * e) ^ f ≤ f ^ f := Nat.pow_le_pow_left hc f
    have a2 : 3 ≤ P ^ (f - e) := le_trans hP3 (Nat.le_self_pow (by omega) P)
    have a3 : (12 * e) ^ f * 3 ≤ f ^ f * P ^ (f - e) := Nat.mul_le_mul a1 a2
    omega
  -- (N2−) at `P^e` and at `2^k`
  have hK0 : (0 : ℝ) ≤ (Kc 2 P Q k e f : ℝ) := by positivity
  have hKR : (Kc 2 P Q k e f : ℝ) ≤ (Kb k e f : ℝ) := by exact_mod_cast hKb
  have nq := RF.nq
  have np := RF.np
  rw [hmax] at nq np
  have gPR := key3 _ _ _ _ _ _ _ hK0 hKR rP0 (by linarith) (by linarith) rPe nq
  have g2R := key3 _ _ _ _ _ _ _ hK0 hKR rP0 (by linarith) (by linarith) rPe np
  have gP0 : Am P e * e ^ 2 ≤ 13 * Kb k e f * P ^ 2 := by exact_mod_cast gPR
  have g20 : Am 2 k * e ^ 2 ≤ 13 * Kb k e f * P ^ 2 := by exact_mod_cast g2R
  unfold Am at gP0 g20
  have gP : e ^ 3 * P ^ (e - 1) ≤ 13 * Kb k e f * P ^ 2 := by
    calc e ^ 3 * P ^ (e - 1) = (e * P ^ (e - 1)) * e ^ 2 := by ring
      _ ≤ _ := gP0
  have g2 : k * 2 ^ (k - 1) * e ^ 2 ≤ 13 * Kb k e f * P ^ 2 := g20
  have G3 : 3 ≤ e → e ^ 3 * P ^ (e - 3) ≤ 13 * Kb k e f := by
    intro he3
    have hpe : P ^ (e - 1) = P ^ (e - 3) * P ^ 2 := by rw [← pow_add]; congr 1; omega
    have hP2 : 0 < P ^ 2 := by positivity
    refine Nat.le_of_mul_le_mul_right ?_ hP2
    calc (e ^ 3 * P ^ (e - 3)) * P ^ 2 = e ^ 3 * P ^ (e - 1) := by rw [hpe]; ring
      _ ≤ 13 * Kb k e f * P ^ 2 := gP
  -- global bounds
  have hKb3 := R106.F5B3a.Kb_le k e f hk he hf
  have hglob : 5 ≤ e → e ≤ 29 ∧ k ≤ 83 := by
    intro he5
    have t1 : P ^ (e - 3) ≤ 13 * k ^ 2 * f ^ 3 := by
      have : e ^ 3 * P ^ (e - 3) ≤ e ^ 3 * (13 * k ^ 2 * f ^ 3) := by
        calc e ^ 3 * P ^ (e - 3) ≤ 13 * Kb k e f := G3 (by omega)
          _ ≤ 13 * (k ^ 2 * e ^ 3 * f ^ 3) := Nat.mul_le_mul_left _ hKb3
          _ = e ^ 3 * (13 * k ^ 2 * f ^ 3) := by ring
      exact Nat.le_of_mul_le_mul_left this (by positivity)
    have t2 : 2 ^ (k - 1) ≤ 13 * k * e * f ^ 3 * P ^ 2 := by
      have : (k * e ^ 2) * 2 ^ (k - 1) ≤ (k * e ^ 2) * (13 * k * e * f ^ 3 * P ^ 2) := by
        calc (k * e ^ 2) * 2 ^ (k - 1) = k * 2 ^ (k - 1) * e ^ 2 := by ring
          _ ≤ 13 * Kb k e f * P ^ 2 := g2
          _ ≤ 13 * (k ^ 2 * e ^ 3 * f ^ 3) * P ^ 2 :=
            Nat.mul_le_mul_right _ (Nat.mul_le_mul_left _ hKb3)
          _ = (k * e ^ 2) * (13 * k * e * f ^ 3 * P ^ 2) := by ring
      exact Nat.le_of_mul_le_mul_left this (by positivity)
    exact glob hk he5 hP3 hf12 t1 t2
  have he29 : e ≤ 29 := by
    by_cases he5 : 5 ≤ e
    · exact (hglob he5).1
    · omega
  -- kernel box
  have hb := boxAll e he he29
  unfold boxE at hb
  simp only [List.all_eq_true, List.mem_range] at hb
  have hc := hb f (by omega)
  unfold pairChk at hc
  rw [decide_eq_true ⟨he, hef', hf12⟩] at hc
  have hF : ¬ (2 * (12 * e) ^ f ≤ f ^ f * 3 ^ (f - e)) := by
    intro h
    have : f ^ f * 3 ^ (f - e) ≤ f ^ f * P ^ (f - e) :=
      Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hP3 _)
    omega
  rw [decide_eq_false hF] at hc
  simp only [Bool.not_true, Bool.false_or, Bool.and_eq_true] at hc
  obtain ⟨hbc, hpr⟩ := hc
  have hPB : P < Bnd e f := by
    by_contra hc
    push Not at hc
    unfold bChk at hbc
    simp only [Bool.or_eq_true, Bool.and_eq_true, decide_eq_true_eq] at hbc
    rcases hbc with h1 | ⟨h5, h2⟩
    · have : f ^ f * Bnd e f ^ (f - e) ≤ f ^ f * P ^ (f - e) :=
        Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hc _)
      omega
    · simp only [List.all_eq_true, List.mem_range] at h2
      have hk83 := (hglob h5).2
      have h3 := h2 k (by omega)
      rw [decide_eq_true hk] at h3
      simp only [Bool.not_true, Bool.false_or, decide_eq_true_eq] at h3
      have : e ^ 3 * Bnd e f ^ (e - 3) ≤ e ^ 3 * P ^ (e - 3) :=
        Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hc _)
      have := G3 (by omega)
      omega
  have hcell : cellB e f P k = true := by
    by_cases hH : heavy e f
    · refine heavy_cell hH hPodd h2P hPB g2 ?_ hrel
      intro he4
      subst he4
      have := G3 (by norm_num)
      simpa using this
    · rw [decide_eq_false hH] at hpr
      simp only [Bool.false_or] at hpr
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
      simpa using hk2
  unfold cellB at hcell
  simp only [List.all_cons, List.all_nil, Bool.and_true, Bool.and_eq_true] at hcell
  obtain ⟨c1, c2⟩ := hcell
  have hf0' : 0 < f := by omega
  have fin : ∀ Mv, (!(sv f Mv) || rootOk Mv f (fun Q =>
      !(decide (3 ≤ Q ∧ Q * e ≤ P * f ∧ 2 * f < k * Q ∧ P * f ≤ 12 * Q * e)) ||
        !(badB k P e Q f))) = true → Q ^ f = Mv → ¬ Bad13 2 P Q k e f := by
    intro Mv hr hq
    subst hq
    rw [sv_pow] at hr
    simp only [Bool.not_true, Bool.false_or] at hr
    have := R106.Fam1Red.rootOk_sound (Q ^ f) f _ hr Q rfl hf0'
    rw [decide_eq_true ⟨hQ3, hl, hkQ, hN1⟩] at this
    simp only [Bool.not_true, Bool.false_or, Bool.not_eq_true'] at this
    exact badB_false this
  rcases hrel with r | r
  · exact fin _ c2 (by omega) hN
  · exact fin _ c1 (by omega) hN

end R106.F6B3bii
