import R106.APrime2

/-!
# Consequences of Theorem A'' used in the class-(b) reduction (follow-up v1, 2026-12)

* `bridge_caseii`: case (ii) in the M-sense (`‖v₀‖ < M`) together with A′ (`M ≤ L* + ‖v₀‖/2`)
  implies the hypothesis of `theoremA''_lattice` (`‖v₀‖ < ‖x‖` for EVERY lattice point with `W ≠ 0`).
* `ratio_le_of_A2`: in case (ii), `ratio = M / max(L*, min(M, ‖v₀‖)) ≤ min(L*/‖v₀‖ + c, 1 + (‖v₀‖/L*) c)`,
  `c = σ₂/(‖v₀‖ + σ₂)`.
* `necessary_of_ratio`: `1 + δ ≤ min(1/t + c, 1 + c t)` with `0 < c ≤ 1/2` forces `δ ≤ c`,
  `δ/c ≤ t` and `t ≤ 1/(1 + δ - c)` (conditions N1, N2 of the F5 note).

The class-(b) finite reduction itself and the family-2 closed forms are NOT formalised here.
-/

namespace R106.ClassB
open R106.GeomThree

lemma supn_neg (x : Fin 3 → ℝ) : supn (-x) = supn x := by
  unfold supn; simp [abs_neg]

/-- Case (ii) in the M-sense plus A′ gives the all-points hypothesis of `theoremA''_lattice`. -/
theorem bridge_caseii (w v : Fin 3 → ℝ) (Λ : AddSubgroup (Fin 3 → ℝ)) (Δ L1 M : ℝ)
    (hΔ : 0 < Δ) (hL1 : 0 < L1)
    (hW : ∀ x ∈ Λ, ∃ j : ℤ, dot w x = j * Δ)
    (hE1 : ∀ x, |dot w x| ≤ L1 * supn x)
    (hM : ∀ x ∈ Λ, dot w x = Δ → M ≤ supn x)
    (hv : supn v < M) (hA' : M ≤ Δ / L1 + supn v / 2) :
    ∀ x ∈ Λ, dot w x ≠ 0 → supn v < supn x := by
  intro x hx hWx
  obtain ⟨j, hj⟩ := hW x hx
  have hj0 : j ≠ 0 := by rintro rfl; simp at hj; exact hWx hj
  have hv2 : supn v < 2 * (Δ / L1) := by linarith
  rcases (show j = 1 ∨ j = -1 ∨ 2 ≤ |j| by
      rcases lt_trichotomy j 0 with h | h | h
      · rcases (show j = -1 ∨ j ≤ -2 by omega) with h1 | h1
        · exact Or.inr (Or.inl h1)
        · right; right; rw [abs_of_neg h]; omega
      · exact absurd h hj0
      · rcases (show j = 1 ∨ 2 ≤ j by omega) with h1 | h1
        · exact Or.inl h1
        · right; right; rw [abs_of_pos h]; exact h1) with h1 | h1 | h1
  · subst h1; have := hM x hx (by simpa using hj); linarith
  · subst h1
    have hneg : -x ∈ Λ := Λ.neg_mem hx
    have hWn : dot w (-x) = Δ := by
      have : dot w (-x) = -dot w x := by
        have := dot_smul w x (-1); simpa [neg_one_smul] using this
      rw [this, hj]; push_cast; ring
    have := hM (-x) hneg hWn
    rw [supn_neg] at this; linarith
  · have h2 : (2 : ℝ) ≤ |(j : ℝ)| := by
      have : ((2 : ℤ) : ℝ) ≤ ((|j| : ℤ) : ℝ) := by exact_mod_cast h1
      simpa [Int.cast_abs] using this
    have habs : |dot w x| = |(j : ℝ)| * Δ := by rw [hj, abs_mul, abs_of_pos hΔ]
    have hge : 2 * Δ ≤ L1 * supn x := by
      have := hE1 x; rw [habs] at this; nlinarith
    have : 2 * (Δ / L1) ≤ supn x := by
      rw [show 2 * (Δ / L1) = (2 * Δ) / L1 by ring, div_le_iff₀ hL1]; linarith
    linarith

/-- In case (ii), A'' bounds the ratio `M / max(L*, λ₁)` (with `λ₁ = min(M, ‖v₀‖)`, (E2)). -/
theorem ratio_le_of_A2 (M L v s2 : ℝ) (hL : 0 < L) (hv : 0 < v) (hs2 : 0 ≤ s2)
    (hcase : v < M) (hA : M ≤ L + v * s2 / (v + s2)) :
    M / max L (min M v) ≤ L / v + s2 / (v + s2) ∧
    M / max L (min M v) ≤ 1 + (v / L) * (s2 / (v + s2)) := by
  have hmin : min M v = v := min_eq_right hcase.le
  rw [hmin]
  have hvs : 0 < v + s2 := by linarith
  have hM0 : 0 < M := by linarith
  constructor
  · calc M / max L v ≤ M / v := div_le_div_of_nonneg_left hM0.le hv (le_max_right _ _)
      _ ≤ (L + v * s2 / (v + s2)) / v := div_le_div_of_nonneg_right hA hv.le
      _ = L / v + s2 / (v + s2) := by field_simp
  · calc M / max L v ≤ M / L := div_le_div_of_nonneg_left hM0.le hL (le_max_left _ _)
      _ ≤ (L + v * s2 / (v + s2)) / L := div_le_div_of_nonneg_right hA hL.le
      _ = 1 + (v / L) * (s2 / (v + s2)) := by field_simp

/-- The window: `1 + δ ≤ 1/t + c` and `1 + δ ≤ 1 + c t` force N1 and N2. -/
theorem necessary_of_ratio (δ c t : ℝ) (hδ : 0 < δ) (hc : 0 < c) (hc2 : c ≤ 1 / 2) (ht : 0 < t)
    (h1 : 1 + δ ≤ 1 / t + c) (h2 : 1 + δ ≤ 1 + c * t) :
    δ ≤ c ∧ δ / c ≤ t ∧ t ≤ 1 / (1 + δ - c) := by
  have hd : 0 < 1 + δ - c := by linarith
  have hup : t ≤ 1 / (1 + δ - c) := by
    rw [le_div_iff₀ hd]
    have : (1 + δ - c) ≤ 1 / t := by linarith
    have := mul_le_mul_of_nonneg_left this ht.le
    rw [mul_one_div_cancel ht.ne'] at this; linarith [mul_comm t (1 + δ - c)]
  have hlo : δ / c ≤ t := by rw [div_le_iff₀ hc]; linarith
  refine ⟨?_, hlo, hup⟩
  have := hlo.trans hup
  rw [div_le_div_iff₀ hc hd] at this
  nlinarith

end R106.ClassB
