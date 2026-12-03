import R106.Fam1Proof

/-!
# Kernel-checked finite search for the F4 reduction (follow-up, 2026-12-02)

Boolean checkers over explicit finite boxes, evaluated by the Lean kernel (`decide +kernel`,
GMP-accelerated `Nat` arithmetic; no `native_decide`, no `Lean.ofReduceBool`).
Integer roots are computed by an untrusted bisection; the checker verifies the bracket
`k^e < M < (k+1)^e` at run time whenever `k^e ≠ M`, so no correctness proof of the bisection
is needed. Primality is never tested: a candidate is accepted if it is F3.6-strict, in
`F4List`, or has an explicit divisor below 50.
-/

namespace R106.Fam1Chk
open R106.Fam1Proof

/-- `F36Strict` evaluated on natural numbers. -/
def strictN (A B B' : ℕ) : Bool :=
  let g := Nat.gcd B B'
  let d := Nat.gcd A g
  let b1 := B / g
  let b2 := B' / g
  let Y := max (A / d) (max ((b1 + b2) * max b1 b2) ((b1 + b2) * (g / d)))
  decide (0 < Y ∧ 704 * (Y + b1 * b2) < 819 * Y)

def strictT (t : ℕ × ℕ × ℕ × ℕ × ℕ × ℕ) : Bool :=
  strictN (t.2.1 * t.1 ^ (t.2.1 - 1))
    (t.2.2.2.1 * t.2.2.1 ^ (t.2.2.2.1 - 1) * t.2.2.2.2.1 ^ t.2.2.2.2.2)
    (t.2.2.2.2.2 * t.2.2.1 ^ t.2.2.2.1 * t.2.2.2.2.1 ^ (t.2.2.2.2.2 - 1))

/-- An explicit proper divisor below 50. -/
def comp (n : ℕ) : Bool := (List.range 50).any fun d => decide (2 ≤ d ∧ d < n ∧ n % d = 0)

def tupOK (t : ℕ × ℕ × ℕ × ℕ × ℕ × ℕ) : Bool :=
  strictT t || decide (t ∈ F4List) || comp t.1 || comp t.2.2.1 || comp t.2.2.2.2.1

/-- Untrusted bisection. -/
def bs (M e : ℕ) : ℕ → ℕ → ℕ → ℕ
  | 0, lo, _ => lo
  | fuel + 1, lo, hi =>
    if hi ≤ lo + 1 then lo
    else if ((lo + hi) / 2) ^ e ≤ M then bs M e fuel ((lo + hi) / 2) hi
    else bs M e fuel lo ((lo + hi) / 2)

def iroot (M e : ℕ) : ℕ := bs M e 100 0 (2 ^ (Nat.log2 M / e + 1))

/-- Either the computed root is exact (then `f` is checked at it), or its bracket certifies that
`M` is not an `e`-th power. -/
def rootOk (M e : ℕ) (f : ℕ → Bool) : Bool :=
  let k := iroot M e
  if k ^ e = M then f k else decide (k ^ e < M ∧ M < (k + 1) ^ e)

/-! ## Case A: `p` odd, one of `r₁, r₂` equal to `2` -/

def okA (a b t Xm M : ℕ) : Bool :=
  (List.range (Nat.log2 Xm + 2)).all fun e =>
    if 2 ≤ e ∧ 3 ^ (e - 1) ≤ Xm then
      rootOk M e (fun k => tupOK (k, e, 2, a, t, b) && tupOK (k, e, t, b, 2, a))
    else true

def chkA : Bool :=
  (List.range 65).all fun a => (List.range 20).all fun b => (List.range 195).all fun t =>
    if 1 ≤ a ∧ 1 ≤ b ∧ 3 ≤ t ∧ 115 * a * t ≤ 1178 * b ∧ 230 * b ≤ 589 * a * t then
      let N := 2 ^ a * t ^ b
      let Xm := 1408 * a * b * t / 115
      if N ≤ Xm * Xm + 1 then okA a b t Xm (N - 1) && okA a b t Xm (N + 1) else true
    else true

/-! ## Case B1: `p = 2`, `e₁ = e₂ = 1` -/

def chkB1 : Bool :=
  (List.range 13).all fun e => (List.range 2).all fun s =>
    let M := if s = 0 then 2 ^ e - 1 else 2 ^ e + 1
    (List.range M).all fun r1 =>
      if 2 ≤ e ∧ 3 ≤ r1 ∧ M % r1 = 0 ∧ r1 ≠ M / r1 then tupOK (2, e, r1, 1, M / r1, 1) else true

/-! ## Case B2: `p = 2`, `e₁ ≥ 2` -/

def okB2 (r1 e1 r2 e2 M : ℕ) : Bool :=
  if 2 ^ Nat.log2 M = M then
    tupOK (2, Nat.log2 M, r1, e1, r2, e2) && tupOK (2, Nat.log2 M, r2, e2, r1, e1)
  else true

def chkB2 : Bool :=
  (List.range 8).all fun e1 => (List.range 8).all fun e2 => (List.range 602).all fun r1 =>
    if 2 ≤ e1 ∧ 1 ≤ e2 ∧ 3 ≤ r1 ∧ 115 * r1 ^ (e1 - 1) ≤ 1408 * e1 * e2 + 115 then
      (List.range (if e2 = 1 then 589 * e2 * r1 / (115 * e1) + 1
          else (1408 * e1 * e2 + 115) / 115 + 1)).all fun r2 =>
        if 3 ≤ r2 ∧ 115 * r1 ^ (e1 - 1) * r2 ^ (e2 - 1) ≤ 1408 * e1 * e2 + 115 then
          let N := r1 ^ e1 * r2 ^ e2
          okB2 r1 e1 r2 e2 (N - 1) && okB2 r1 e1 r2 e2 (N + 1)
        else true
    else true

set_option maxRecDepth 100000 in
theorem chkB1_ok : chkB1 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem chkB2_ok : chkB2 = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem chkA_ok : chkA = true := by decide +kernel

end R106.Fam1Chk
