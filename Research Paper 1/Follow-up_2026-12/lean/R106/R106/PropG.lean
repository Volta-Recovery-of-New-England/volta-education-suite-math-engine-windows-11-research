import Mathlib

/-!
# Proposition G (R10.6 theory, §5)

The rank-2 lattice `Λ = {x ∈ ℤ³ : 8 x₁ + x₂ + 5 x₃ = 0}` (that is, `lin = (8, 1, 5)`) with the
linear form `W(x) = x₂ + x₃` (that is, `w = (0, 1, 1)`) and the sup norm.
The paper states: `Δ = 4`, `L₁ = 2`, `L* = Δ / L₁ = 2`, `v₀ = (-1, -2, 2)`,
`λ₁ = ‖v₀‖ = 2` and `M = 3 = (3/2) · max(L*, λ₁)`.
-/

namespace R106.PropG

/-- `lin · x` for `lin = (8, 1, 5)`. -/
def lin (x₁ x₂ x₃ : ℤ) : ℤ := 8 * x₁ + x₂ + 5 * x₃

/-- The Wronskian form `W(x) = w · x` for `w = (0, 1, 1)`. -/
def W (x₂ x₃ : ℤ) : ℤ := x₂ + x₃

/-- The sup norm on `ℤ³`. -/
def nrm (x₁ x₂ x₃ : ℤ) : ℤ := max |x₁| (max |x₂| |x₃|)

/-- `Δ = 4`, first half: `W(Λ) ⊆ 4ℤ`. -/
theorem four_dvd_W (x₁ x₂ x₃ : ℤ) (h : lin x₁ x₂ x₃ = 0) : 4 ∣ W x₂ x₃ := by
  unfold lin at h; unfold W; omega

/-- `Δ = 4`, second half: `W` takes the value `4` on `Λ`, at `(-1, 3, 1)`. -/
theorem W_eq_four_witness : lin (-1) 3 1 = 0 ∧ W 3 1 = 4 := by
  decide

/-- The Wronskian-free sublattice is `Λ₀ = ℤ v₀` with `v₀ = (-1, -2, 2)`. -/
theorem Lambda0_eq (x₁ x₂ x₃ : ℤ) (h : lin x₁ x₂ x₃ = 0) (hW : W x₂ x₃ = 0) :
    ∃ k : ℤ, x₁ = -k ∧ x₂ = -2 * k ∧ x₃ = 2 * k := by
  unfold lin at h; unfold W at hW
  exact ⟨x₃ / 2, by omega, by omega, by omega⟩

theorem v0_mem : lin (-1) (-2) 2 = 0 ∧ W (-2) 2 = 0 ∧ nrm (-1) (-2) 2 = 2 := by
  decide

/-- `λ₁ = 2`: every non-zero vector of `Λ` has sup norm at least 2 (and `v₀` has norm 2). -/
theorem lambda1 (x₁ x₂ x₃ : ℤ) (h : lin x₁ x₂ x₃ = 0) (h0 : ¬ (x₁ = 0 ∧ x₂ = 0 ∧ x₃ = 0)) :
    2 ≤ nrm x₁ x₂ x₃ := by
  unfold lin at h; unfold nrm
  by_contra hc
  push Not at hc
  have h1 : |x₁| ≤ 1 := by omega
  have h2 : |x₂| ≤ 1 := by omega
  have h3 : |x₃| ≤ 1 := by omega
  rw [abs_le] at h1 h2 h3
  omega

/-- `M = 3`, lower half: every vector of `Λ` with `W ≠ 0` has sup norm at least 3. -/
theorem M_ge_three (x₁ x₂ x₃ : ℤ) (h : lin x₁ x₂ x₃ = 0) (hW : W x₂ x₃ ≠ 0) :
    3 ≤ nrm x₁ x₂ x₃ := by
  unfold lin at h; unfold W at hW; unfold nrm
  by_contra hc
  push Not at hc
  have h1 : |x₁| ≤ 2 := by omega
  have h2 : |x₂| ≤ 2 := by omega
  have h3 : |x₃| ≤ 2 := by omega
  rw [abs_le] at h1 h2 h3
  obtain ⟨h1l, h1u⟩ := h1
  obtain ⟨h3l, h3u⟩ := h3
  interval_cases x₁ <;> interval_cases x₃ <;> omega

/-- `M = 3`, upper half: `(-1, 3, 1) ∈ Λ`, `W = 4 ≠ 0`, norm 3. -/
theorem M_witness : lin (-1) 3 1 = 0 ∧ W 3 1 ≠ 0 ∧ nrm (-1) 3 1 = 3 := by
  decide

/-- `L₁ = 2`, upper half: on the real span of `Λ`, `‖x‖∞ ≤ 1` implies `W(x) ≤ 2`. -/
theorem L1_le (x₁ x₂ x₃ : ℝ) (_h : 8 * x₁ + x₂ + 5 * x₃ = 0)
    (h1 : |x₁| ≤ 1) (h2 : |x₂| ≤ 1) (h3 : |x₃| ≤ 1) : x₂ + x₃ ≤ 2 := by
  have := (abs_le.mp h2).2; have := (abs_le.mp h3).2; linarith

/-- `L₁ = 2`, attained at `z* = (-3/4, 1, 1)`. -/
theorem L1_attained :
    8 * (-3/4 : ℝ) + 1 + 5 * 1 = 0 ∧ |(-3/4 : ℝ)| ≤ 1 ∧ (1 : ℝ) + 1 = 2 := by
  refine ⟨by norm_num, ?_, by norm_num⟩
  rw [abs_le]; constructor <;> norm_num

/-- Summary: with `Δ = 4` and `L₁ = 2`, `L* = Δ / L₁ = 2`, `λ₁ = 2` and `M = 3`,
so `M = (3/2) · max(L*, λ₁)`. -/
theorem M_eq_three_halves_max : (3 : ℚ) = 3 / 2 * max (4 / 2) 2 := by norm_num

end R106.PropG
