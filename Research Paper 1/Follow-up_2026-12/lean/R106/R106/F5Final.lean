import R106.F5B1A
import R106.F5B1BC
import R106.F5B2
import R106.F5B3eq
import R106.F5B3a
import R106.F5B3bii
import R106.F5B3bi
import R106.Fam1Red
import R106.Record

/-!
# F5 assembled (follow-up, 2026-12-02)

`pieces_of_b3bi` assembles the ten class-(b) pieces (taking `B3bi` as an argument, for modularity);
`R106.F5Done` supplies the proved `R106.F5B3bi.b3bi` and states the unconditional results:
`c3_full` (c₃ = 819/704 for the non-strict bound, optimality, strictness off 1 + 2047 = 2048) and
`not_strict_2048` (attainment). Note: c₃ is the best constant for the `≤`-form; for the strict
`<`-form the infimum 819/704 is not attained.
-/

namespace R106.F5Final
open R106.F5Split R106.F5Top R106.Fam1Red

theorem pieces_of_b3bi (h : B3bi) : Pieces :=
  ⟨R106.F5B1A.b1a, R106.F5B1BC.b1b, R106.F5B1BC.b1c, R106.F5B2.b2a, R106.F5B2.b2b,
    R106.F5B2.b2c, R106.F5B3eq.b3eq, R106.F5B3a.b3a, h, R106.F5B3bii.b3bii⟩

theorem classBIneqIIS_of_b3bi (h : B3bi) : R106.Unique.ClassBIneqIIS :=
  classBIneqIIS_of_pieces (pieces_of_b3bi h)

end R106.F5Final

/-! ## Unconditional results -/
namespace R106.F5Done
open R106.F5Split R106.F5Top R106.Fam1Red R106.F5Final
open R106.GeomThree R106.TheoremSFull R106.Bridge R106.ClosedF2 R106.Top R106.Unique

/-- All ten class-(b) pieces. -/
theorem pieces : Pieces := pieces_of_b3bi R106.F5B3bi.b3bi

/-- The strict class-(b) case-(ii) inequality, unconditionally. -/
theorem classBIneqIIS : R106.Unique.ClassBIneqIIS := classBIneqIIS_of_b3bi R106.F5B3bi.b3bi

/-- **Theorem C3 and the unique extremizer, unconditional.** For every ω = 3 coprime triple the
sharp three-prime bound holds with `c₃ = 819/704`; no smaller constant works; and the inequality is
strict for every triple other than `1 + 2047 = 2048`. -/
theorem c3_full :
    ((∀ (a b c : ℕ), 0 < a → 0 < b → a + b = c → Nat.Coprime a b →
      (a * b * c).primeFactors.card = 3 → ∀ (P : Fin 3 → ℕ), Function.Injective P →
      (∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) →
      SharpS (819 / 704) (linP a b c P) (wP a b P)) ∧
    (∀ c0 : ℝ, c0 < 819 / 704 → ∃ (a b c : ℕ) (P : Fin 3 → ℕ),
      0 < a ∧ 0 < b ∧ a + b = c ∧ Nat.Coprime a b ∧ (a * b * c).primeFactors.card = 3 ∧
      Function.Injective P ∧ (∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) ∧
      ¬ SharpS c0 (linP a b c P) (wP a b P))) ∧
    (∀ (a b c : ℕ), 0 < a → 0 < b → a + b = c → Nat.Coprime a b →
      (a * b * c).primeFactors.card = 3 → ¬ (a = 1 ∧ b = 2047) → ¬ (a = 2047 ∧ b = 1) →
      ∀ (P : Fin 3 → ℕ), Function.Injective P →
      (∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) →
      StrictS (819 / 704) (linP a b c P) (wP a b P)) :=
  c3_full_classBS classBIneqIIS


/-- **Attainment at `1 + 2047 = 2048`.** The strict bound fails there (the ratio is exactly
`819/704`), so `1 + 2047 = 2048` is an extremizer; with `c3_full` it is the unique one. -/
theorem not_strict_2048 :
    ¬ StrictS (819 / 704) (linP 1 2047 2048 ![23, 89, 2]) (wP 1 2047 ![23, 89, 2]) := by
  intro h
  rw [R106.Record.linP_record, R106.Record.wP_record] at h
  obtain ⟨hz0, hzK, hzW⟩ := R106.Record.L1_attained
  have := h R106.Record.zL R106.Record.xM 112 11264 117 89 hz0 hzK hzW (by norm_num)
    R106.Record.xM_mem R106.Record.xM_W (by norm_num) R106.Record.M_attained R106.Record.M_lower
    R106.Record.lam_attained R106.Record.lam_lower
  have e : max ((11264 : ℝ) / 112) 89 = 704 / 7 := by norm_num
  rw [e] at this
  norm_num at this

end R106.F5Done
