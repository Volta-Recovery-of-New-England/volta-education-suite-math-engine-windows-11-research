import R106.F6B1
import R106.F6B2
import R106.F6B3a
import R106.F6B3bi
import R106.F6B3bii
import R106.F6Gap
import R106.F6Fam1
import R106.Record65
import R106.Top

/-!
# F6 assembled: the `14/13` gap theorem (follow-up, 2026-12-02)

`pieces_of_b3bii` assembles the ten class-(b) pieces at `δ = 1/13` (taking `B3bii` as an argument,
for modularity); `gap13_of_b3bii` is the gap theorem from that single input. The unconditional
version (`R106.F6Done.gap13`) supplies the proved `R106.F6B3bii.b3bii`.

Content of the gap theorem, for every coprime `a + b = c` with exactly three primes dividing `abc`
and every ordering `P` of those primes:
1. if the triple is neither `1 + 64 = 65` nor `1 + 2047 = 2048` (either order), the strict bound
   `M < (14/13) · max(Δ/L₁, λ₁)` holds;
2. if the triple is not `1 + 2047 = 2048`, the sharp bound `M ≤ (14/13) · max(Δ/L₁, λ₁)` holds;
3. the strict bound fails at `(a, b) = (1, 64)` for the two orderings `![2,5,13]` and `![2,13,5]`
   (stated only for these; with item 2, the ratio there is exactly `14/13`);
4. the sharp `14/13` bound fails at `(a, b) = (1, 2047)` with ordering `![23,89,2]` (its ratio is
   `819/704 > 14/13`; stated only for this ordering).
So `1 + 2047 = 2048` is the only triple with ratio above `14/13`.
-/

namespace R106.F6Final
open R106.GeomThree R106.TheoremSFull R106.Bridge R106.ClosedF2 R106.Top R106.Unique
open R106.F6Split R106.F6Gap

theorem pieces_of_b3bii (h : B3bii) : Pieces :=
  ⟨R106.F6B1.b1a, R106.F6B1.b1b, R106.F6B1.b1c, R106.F6B2.b2a, R106.F6B2.b2b, R106.F6B2.b2c,
    R106.F6B3a.b3eq, R106.F6B3a.b3a, R106.F6B3bi.b3bi, h⟩

theorem classBNoBad13_of_b3bii (h : B3bii) : ClassBNoBad13 :=
  classBNoBad13_of_pieces (pieces_of_b3bii h)

theorem fam1HypS13 : Fam1HypS13 := R106.F6Fam1.fam1HypS13

theorem sharp65 : Sharp65 := R106.F6Fam1.sharp65

/-- The statement of the `14/13` gap theorem (items 1–4 of the module docstring). -/
def Gap13 : Prop :=
  (∀ (a b c : ℕ), 0 < a → 0 < b → a + b = c → Nat.Coprime a b →
      (a * b * c).primeFactors.card = 3 →
      ¬ (a = 1 ∧ b = 64) → ¬ (a = 64 ∧ b = 1) → ¬ (a = 1 ∧ b = 2047) → ¬ (a = 2047 ∧ b = 1) →
      ∀ (P : Fin 3 → ℕ), Function.Injective P →
      (∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) →
      StrictS (14 / 13) (linP a b c P) (wP a b P)) ∧
  (∀ (a b c : ℕ), 0 < a → 0 < b → a + b = c → Nat.Coprime a b →
      (a * b * c).primeFactors.card = 3 → ¬ (a = 1 ∧ b = 2047) → ¬ (a = 2047 ∧ b = 1) →
      ∀ (P : Fin 3 → ℕ), Function.Injective P →
      (∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) →
      SharpS (14 / 13) (linP a b c P) (wP a b P)) ∧
  ¬ StrictS (14 / 13) (linP 1 64 65 ![2, 5, 13]) (wP 1 64 ![2, 5, 13]) ∧
  ¬ StrictS (14 / 13) (linP 1 64 65 ![2, 13, 5]) (wP 1 64 ![2, 13, 5]) ∧
  ¬ SharpS (14 / 13) (linP 1 2047 2048 ![23, 89, 2]) (wP 1 2047 ![23, 89, 2])

/-- **The `14/13` gap theorem, from `B3bii`.** -/
theorem gap13_of_b3bii (h : B3bii) : Gap13 := by
  have H2 := classBNoBad13_of_b3bii h
  refine ⟨?_, ?_, R106.Record65.not_strict_65, R106.Record65.not_strict_65s,
    c3_lower (14 / 13) (by norm_num)⟩
  · intro a b c ha hb hsum hcop h3 h65 h65' hex hex' P hPinj hPrange
    exact strict13_of H2 fam1HypS13 a b c ha hb hsum hcop h3 hex hex' h65 h65' P hPinj hPrange
  · intro a b c ha hb hsum hcop h3 hex hex' P hPinj hPrange
    exact sharp13_of H2 fam1HypS13 sharp65 a b c ha hb hsum hcop h3 hex hex' P hPinj hPrange

lemma pf65 : (1 * 64 * 65 : ℕ).primeFactors = {2, 5, 13} := by
  rw [show (1 * 64 * 65 : ℕ) = 2 ^ 6 * 5 * 13 by norm_num]
  rw [Nat.primeFactors_mul (by norm_num) (by norm_num),
    Nat.primeFactors_mul (by norm_num) (by norm_num),
    Nat.primeFactors_pow _ (by norm_num), Nat.Prime.primeFactors (by norm_num),
    Nat.Prime.primeFactors (by norm_num), Nat.Prime.primeFactors (by norm_num)]
  decide

/-- Nonvacuity of item 3: `1 + 64 = 65` satisfies every hypothesis of items 1–2 except the
exclusion, with both orderings used in item 3. -/
theorem triple65_ok : Nat.Coprime 1 64 ∧ (1 * 64 * 65 : ℕ).primeFactors.card = 3 ∧
    Function.Injective (![2, 5, 13] : Fin 3 → ℕ) ∧
    (∀ p, p ∈ (1 * 64 * 65 : ℕ).primeFactors ↔ ∃ i, (![2, 5, 13] : Fin 3 → ℕ) i = p) ∧
    Function.Injective (![2, 13, 5] : Fin 3 → ℕ) ∧
    (∀ p, p ∈ (1 * 64 * 65 : ℕ).primeFactors ↔ ∃ i, (![2, 13, 5] : Fin 3 → ℕ) i = p) := by
  refine ⟨by norm_num, by rw [pf65]; decide, ?_, ?_, ?_, ?_⟩
  · intro i j hij; fin_cases i <;> fin_cases j <;> simp_all
  · intro p; rw [pf65]; simp only [Finset.mem_insert, Finset.mem_singleton]
    constructor
    · rintro (h | h | h)
      · exact ⟨0, by simp [h]⟩
      · exact ⟨1, by simp [h]⟩
      · exact ⟨2, by simp [h]⟩
    · rintro ⟨i, rfl⟩; fin_cases i <;> simp
  · intro i j hij; fin_cases i <;> fin_cases j <;> simp_all
  · intro p; rw [pf65]; simp only [Finset.mem_insert, Finset.mem_singleton]
    constructor
    · rintro (h | h | h)
      · exact ⟨0, by simp [h]⟩
      · exact ⟨2, by simp [h]⟩
      · exact ⟨1, by simp [h]⟩
    · rintro ⟨i, rfl⟩; fin_cases i <;> simp

end R106.F6Final

/-! ## Unconditional results -/
namespace R106.F6Done
open R106.GeomThree R106.TheoremSFull R106.Bridge R106.ClosedF2 R106.Top R106.Unique
open R106.F6Split R106.F6Gap R106.F6Final

/-- All ten class-(b) pieces at `δ = 1/13`. -/
theorem pieces : Pieces := pieces_of_b3bii R106.F6B3bii.b3bii

/-- No canonical class-(b) configuration lies in `Bad13`. -/
theorem classBNoBad13 : ClassBNoBad13 := classBNoBad13_of_b3bii R106.F6B3bii.b3bii

/-- **The `14/13` gap theorem, unconditional.** See the module docstring of `F6Final`. -/
theorem gap13 : Gap13 := gap13_of_b3bii R106.F6B3bii.b3bii

end R106.F6Done
