import R106.F6Final
import R106.F5Final

/-!
# Extremal triples under every ordering (follow-up V2, 2026-12-02)

`Gap13` (items 3–4) and `F5Done.not_strict_2048` state the failures at `65` and `2048` for one or two
specific orderings of the primes. Since `BoundS` is invariant under permuting the primes
(`Top.boundS_of_canonical`) and under swapping `a, b` (`linP_swap`, `wP_swap`, `boundS_neg`), the
failures hold for **every** ordering of the primes and **both** orders of `a, b`. No new certificate
is used. `not_sharp_65_all` also records that no constant below `14/13` works at `65`.
-/

namespace R106.F6Attain
open R106.GeomThree R106.TheoremSFull R106.Bridge R106.Omega3 R106.Top R106.Unique

/-- If a bound fails for one enumeration of the primes of `a b c`, it fails for every enumeration,
and also with `a, b` swapped. -/
theorem not_bound_all (R : ℝ → ℝ → Prop) (a b c : ℕ) (Q : Fin 3 → ℕ) (hQinj : Function.Injective Q)
    (hQr : ∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, Q i = p)
    (hQ : ¬ BoundS R (linP a b c Q) (wP a b Q)) :
    (∀ P : Fin 3 → ℕ, Function.Injective P → (∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) →
      ¬ BoundS R (linP a b c P) (wP a b P)) ∧
    (∀ P : Fin 3 → ℕ, Function.Injective P → (∀ p, p ∈ (b * a * c).primeFactors ↔ ∃ i, P i = p) →
      ¬ BoundS R (linP b a c P) (wP b a P)) := by
  have main : ∀ P : Fin 3 → ℕ, Function.Injective P →
      (∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) →
      ¬ BoundS R (linP a b c P) (wP a b P) := by
    intro P hPinj hPr H
    have hr : Set.range Q = Set.range P := by
      ext p; simp only [Set.mem_range]; rw [← hQr, hPr]
    exact hQ (boundS_of_canonical R a b c Q P hQinj hPinj hr H)
  refine ⟨main, ?_⟩
  intro P hPinj hPr H
  rw [linP_swap, wP_swap] at H
  have H' := boundS_neg R H
  rw [neg_neg] at H'
  exact main P hPinj (by intro p; rw [mul_comm a b]; exact hPr p) H'

lemma pf2048 : (1 * 2047 * 2048 : ℕ).primeFactors = {2, 23, 89} := by
  rw [show (1 * 2047 * 2048 : ℕ) = 2 ^ 11 * 23 * 89 by norm_num]
  rw [Nat.primeFactors_mul (by norm_num) (by norm_num),
    Nat.primeFactors_mul (by norm_num) (by norm_num),
    Nat.primeFactors_pow _ (by norm_num), Nat.Prime.primeFactors (by norm_num),
    Nat.Prime.primeFactors (by norm_num), Nat.Prime.primeFactors (by norm_num)]
  decide

lemma enum2048 : Function.Injective (![23, 89, 2] : Fin 3 → ℕ) ∧
    (∀ p, p ∈ (1 * 2047 * 2048 : ℕ).primeFactors ↔ ∃ i, (![23, 89, 2] : Fin 3 → ℕ) i = p) := by
  refine ⟨?_, ?_⟩
  · intro i j hij; fin_cases i <;> fin_cases j <;> simp_all
  · intro p; rw [pf2048]; simp only [Finset.mem_insert, Finset.mem_singleton]
    constructor
    · rintro (h | h | h)
      · exact ⟨2, by simp [h]⟩
      · exact ⟨0, by simp [h]⟩
      · exact ⟨1, by simp [h]⟩
    · rintro ⟨i, rfl⟩; fin_cases i <;> simp

/-- **`65` under every ordering.** The strict `14/13` bound fails at `1 + 64 = 65` and at
`64 + 1 = 65`, for every enumeration `P` of the primes `2, 5, 13`. With `Gap13` item 2, the ratio is
exactly `14/13` there. -/
theorem not_strict_65_all :
    (∀ P : Fin 3 → ℕ, Function.Injective P → (∀ p, p ∈ (1 * 64 * 65).primeFactors ↔ ∃ i, P i = p) →
      ¬ StrictS (14 / 13) (linP 1 64 65 P) (wP 1 64 P)) ∧
    (∀ P : Fin 3 → ℕ, Function.Injective P → (∀ p, p ∈ (64 * 1 * 65).primeFactors ↔ ∃ i, P i = p) →
      ¬ StrictS (14 / 13) (linP 64 1 65 P) (wP 64 1 P)) := by
  obtain ⟨-, -, hinj, hr, -, -⟩ := R106.F6Final.triple65_ok
  exact not_bound_all _ 1 64 65 ![2, 5, 13] hinj hr R106.Record65.not_strict_65

/-- **`14/13` is optimal at `65`, under every ordering.** For every `c0 < 14/13`, the sharp bound fails at
`1 + 64 = 65` and `64 + 1 = 65`, for every enumeration of the primes `2, 5, 13` (optimality of the
secondary bound). -/
theorem not_sharp_65_all (c0 : ℝ) (hc : c0 < 14 / 13) :
    (∀ P : Fin 3 → ℕ, Function.Injective P → (∀ p, p ∈ (1 * 64 * 65).primeFactors ↔ ∃ i, P i = p) →
      ¬ SharpS c0 (linP 1 64 65 P) (wP 1 64 P)) ∧
    (∀ P : Fin 3 → ℕ, Function.Injective P → (∀ p, p ∈ (64 * 1 * 65).primeFactors ↔ ∃ i, P i = p) →
      ¬ SharpS c0 (linP 64 1 65 P) (wP 64 1 P)) := by
  obtain ⟨-, -, hinj, hr, -, -⟩ := R106.F6Final.triple65_ok
  exact not_bound_all _ 1 64 65 ![2, 5, 13] hinj hr
    (fun H => R106.Record65.not_strict_65 (strictS_of_sharpS hc H))

/-- **`2048` under every ordering.** For every `c0 < 819/704`, the sharp bound fails at
`1 + 2047 = 2048` and `2047 + 1 = 2048`, for every enumeration of the primes `2, 23, 89`; in particular
for `c0 = 14/13`. -/
theorem not_sharp_2048_all (c0 : ℝ) (hc : c0 < 819 / 704) :
    (∀ P : Fin 3 → ℕ, Function.Injective P →
      (∀ p, p ∈ (1 * 2047 * 2048).primeFactors ↔ ∃ i, P i = p) →
      ¬ SharpS c0 (linP 1 2047 2048 P) (wP 1 2047 P)) ∧
    (∀ P : Fin 3 → ℕ, Function.Injective P →
      (∀ p, p ∈ (2047 * 1 * 2048).primeFactors ↔ ∃ i, P i = p) →
      ¬ SharpS c0 (linP 2047 1 2048 P) (wP 2047 1 P)) :=
  not_bound_all _ 1 2047 2048 ![23, 89, 2] enum2048.1 enum2048.2 (c3_lower c0 hc)

/-- **`2048` is attained under every ordering:** the strict `819/704` bound fails there for every
enumeration of the primes and both orders of `a, b`. -/
theorem not_strict_2048_all :
    (∀ P : Fin 3 → ℕ, Function.Injective P →
      (∀ p, p ∈ (1 * 2047 * 2048).primeFactors ↔ ∃ i, P i = p) →
      ¬ StrictS (819 / 704) (linP 1 2047 2048 P) (wP 1 2047 P)) ∧
    (∀ P : Fin 3 → ℕ, Function.Injective P →
      (∀ p, p ∈ (2047 * 1 * 2048).primeFactors ↔ ∃ i, P i = p) →
      ¬ StrictS (819 / 704) (linP 2047 1 2048 P) (wP 2047 1 P)) :=
  not_bound_all _ 1 2047 2048 ![23, 89, 2] enum2048.1 enum2048.2 R106.F5Done.not_strict_2048

end R106.F6Attain
