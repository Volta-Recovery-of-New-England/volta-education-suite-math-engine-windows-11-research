import Mathlib
import R106.GeomThree
import R106.ThreePrimes

/-!
# Theorem S on the actual lattice

`intPlane lin` is `Λ`: the integer points of the plane `lin · x = 0` in `ℝ³`.

* `reduction`: for any `lin ≠ 0`, `w`, any `z` with `lin · z = 0`, `supn z ≤ 1`, `W z = L₁ > 0`,
  any `Δ > 0` in `W(Λ)`, with `M` the minimum of `supn` over `x ∈ Λ`, `W x ≠ 0` and `λ` the
  minimum of `supn` over `Λ ∖ {0}`: if no *equality configuration* exists, then
  `M < (3/2) max(Δ / L₁, λ)`. An equality configuration is a nonzero `y ∈ Λ` with `W y = 0`,
  `supn y = λ = Δ / L₁`, `M = Δ / L₁ + λ / 2`, and coordinates `i ≠ k` with
  `|y i| = |y k| = supn y`, `|z i| = |z k| = 1`, `z i y i > 0 > z k y k`.

  This is Theorems A, A′ and the equality step of Theorem S, for every rank-2 lattice of this
  form; the family-specific part is ruling out the equality configuration.
-/

namespace R106.TheoremSFull

open R106.GeomThree

/-- The integer points of the plane `lin · x = 0`. -/
def intPlane (lin : Fin 3 → ℝ) : AddSubgroup (Fin 3 → ℝ) where
  carrier := {x | (∀ i, ∃ k : ℤ, x i = k) ∧ dot lin x = 0}
  add_mem' := by
    rintro x y ⟨hx, hx'⟩ ⟨hy, hy'⟩
    refine ⟨fun i => ?_, by rw [dot_add, hx', hy', add_zero]⟩
    obtain ⟨a, ha⟩ := hx i; obtain ⟨b, hb⟩ := hy i
    exact ⟨a + b, by simp [ha, hb]⟩
  zero_mem' := ⟨fun _ => ⟨0, by simp⟩, by simp [dot]⟩
  neg_mem' := by
    rintro x ⟨hx, hx'⟩
    refine ⟨fun i => ?_, ?_⟩
    · obtain ⟨a, ha⟩ := hx i; exact ⟨-a, by simp [ha]⟩
    · have : dot lin (-x) = -dot lin x := by simp only [dot, Pi.neg_apply]; ring
      rw [this, hx', neg_zero]

lemma mem_intPlane {lin x : Fin 3 → ℝ} :
    x ∈ intPlane lin ↔ (∀ i, ∃ k : ℤ, x i = k) ∧ dot lin x = 0 := Iff.rfl

/-- The norm of a nonzero integer vector is a positive integer. -/
lemma supn_int {x : Fin 3 → ℝ} (hx : ∀ i, ∃ k : ℤ, x i = k) : ∃ n : ℕ, supn x = n := by
  obtain ⟨i, hi⟩ := exists_abs_eq_supn x
  obtain ⟨k, hk⟩ := hx i
  exact ⟨k.natAbs, by rw [← hi, hk, Nat.cast_natAbs, Int.cast_abs]⟩

lemma one_le_supn_int {x : Fin 3 → ℝ} (hx : ∀ i, ∃ k : ℤ, x i = k) (h0 : x ≠ 0) :
    1 ≤ supn x := by
  obtain ⟨n, hn⟩ := supn_int hx
  have hpos := supn_pos h0
  rw [hn] at hpos ⊢
  have : 0 < n := by exact_mod_cast hpos
  exact_mod_cast this

/-- Minima of `supn` over a nonempty set of integer vectors exist (the values lie in `ℕ`). -/
lemma exists_min_supn (P : (Fin 3 → ℝ) → Prop) (hP : ∀ x, P x → ∀ i, ∃ k : ℤ, x i = k)
    (hne : ∃ x, P x) : ∃ x, P x ∧ ∀ x', P x' → supn x ≤ supn x' := by
  classical
  have hex : ∃ n : ℕ, ∃ x, P x ∧ supn x = n := by
    obtain ⟨x, hx⟩ := hne
    obtain ⟨n, hn⟩ := supn_int (hP x hx)
    exact ⟨n, x, hx, hn⟩
  obtain ⟨x, hx, hxn⟩ := Nat.find_spec hex
  refine ⟨x, hx, fun x' hx' => ?_⟩
  obtain ⟨n', hn'⟩ := supn_int (hP x' hx')
  have := Nat.find_min' hex ⟨x', hx', hn'⟩
  rw [hxn, hn']; exact_mod_cast this

/-- **Reduction of Theorem S** to ruling out an equality configuration (see the module doc). -/
theorem reduction (lin w z u : Fin 3 → ℝ) (L1 Δ M lam : ℝ)
    (hlin : lin ≠ 0) (hz : dot lin z = 0) (hzK : supn z ≤ 1) (hWz : dot w z = L1)
    (hL1 : 0 < L1) (hu : u ∈ intPlane lin) (hWu : dot w u = Δ) (hΔ : 0 < Δ)
    (hM : ∃ x ∈ intPlane lin, dot w x ≠ 0 ∧ supn x = M)
    (hMmin : ∀ x ∈ intPlane lin, dot w x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane lin, y ≠ 0 ∧ supn y = lam)
    (hlammin : ∀ y ∈ intPlane lin, y ≠ 0 → lam ≤ supn y)
    (hno : ∀ y ∈ intPlane lin, y ≠ 0 → dot w y = 0 → supn y = lam → Δ / L1 = lam →
      M = Δ / L1 + lam / 2 → ∀ i k : Fin 3, i ≠ k → |y i| = supn y → |y k| = supn y →
      |z i| = 1 → |z k| = 1 → 0 < z i * y i → z k * y k < 0 → False) :
    M < 3 / 2 * max (Δ / L1) lam := by
  have hΛ : ∀ x ∈ intPlane lin, dot lin x = 0 := fun x hx => hx.2
  obtain ⟨y, hy, hy0, hylam⟩ := hlam
  obtain ⟨x, hx, hWx, hxM⟩ := hM
  have hlampos : 0 < lam := hylam ▸ supn_pos hy0
  have hmaxpos : 0 < max (Δ / L1) lam := lt_of_lt_of_le hlampos (le_max_right _ _)
  by_cases hWy : dot w y = 0
  · -- case (ii): `y` is a shortest vector with `W y = 0`
    have hWz' : 0 < dot w z := hWz ▸ hL1
    obtain ⟨x', hx', hWx', hx'le⟩ := theoremA'_lattice lin w z u y (intPlane lin) Δ hlin hΛ hz
      hzK hWz' hu hWu hΔ.le hy hWy hy0
    rw [hWz, hylam] at hx'le
    have hMle : M ≤ Δ / L1 + lam / 2 :=
      le_trans (hMmin x' hx' (by rw [hWx']; exact hΔ.ne')) hx'le
    rcases lt_or_eq_of_le (R106.ThreePrimes.three_halves M (Δ / L1) lam hMle) with h | h
    · exact h
    exfalso
    obtain ⟨hLl, hMeq⟩ := R106.ThreePrimes.equality_forces M (Δ / L1) lam hMle h
    obtain ⟨i, k, hik, h1, h2, h3, h4, h5, h6⟩ := equality_two_max lin w z u y (intPlane lin) Δ
      hlin hΛ hz hzK hWz' hu hWu hΔ hy hWy hy0
      (fun x hx hWx => by rw [hWz, hylam, ← hMeq]; exact hMmin x hx hWx)
    exact hno y hy hy0 hWy hylam hLl hMeq i k hik h1 h2 h3 h4 h5 h6
  · -- case (i): `M = λ`
    have h1 : M ≤ lam := hylam ▸ hMmin y hy hWy
    have h2 : lam ≤ M := by
      rw [← hxM]; apply hlammin x hx; rintro rfl; apply hWx; simp [dot]
    have : M ≤ max (Δ / L1) lam := le_trans h1 (le_max_right _ _)
    linarith

end R106.TheoremSFull
