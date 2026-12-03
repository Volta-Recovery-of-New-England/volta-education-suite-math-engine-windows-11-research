import R106.Unique

/-!
# Exact bounds for the eight family-1 triples left by the F4 reduction (follow-up, 2026-12-02)

Generic certificate lemma `sharp_of_facts`: from
* `W(Λ) ⊆ Δ₀ ℤ`,
* `W ≤ L₀` on the section `{lin·z = 0, ‖z‖∞ ≤ 1}`,
* a point `x ∈ Λ` with `W x ≠ 0` and `‖x‖∞ ≤ m`,
* `‖y‖∞ ≥ λ₀` for every nonzero `y ∈ Λ`,
* `m ≤ c · max(Δ₀/L₀, λ₀)`,

it gives `SharpS c lin w` (for every admissible `Δ`, `L₁`, `M`, `λ₁` of Theorem S's hypotheses).
Every per-triple fact is a finite integer statement closed by `omega` / `linarith`
(kernel-checked; no compiled evaluation).
-/

namespace R106.Fam1Cert
open R106.GeomThree R106.TheoremSFull R106.Bridge R106.Top

/-- Monotonicity of `SharpS` in the constant. -/
lemma sharpS_mono {c c' : ℝ} (hc : c ≤ c') {lin w : Fin 3 → ℝ} (h : SharpS c lin w) :
    SharpS c' lin w := by
  intro z u L1 Δ M lam hz hzK hWz hL1 hu hWu hΔ hM hMmin hlam hlammin
  have h1 : M ≤ c * max (Δ / L1) lam :=
    h z u L1 Δ M lam hz hzK hWz hL1 hu hWu hΔ hM hMmin hlam hlammin
  have hD := max_pos_of Δ L1 lam hΔ hL1
  show M ≤ c' * max (Δ / L1) lam
  nlinarith

/-- **Generic certificate.** -/
theorem sharp_of_facts {lin w : Fin 3 → ℝ} (c m Δ0 L0 l0 : ℝ) (hc : 0 ≤ c) (hΔ0 : 0 < Δ0)
    (hL0 : 0 < L0)
    (hW : ∀ x ∈ intPlane lin, ∃ k : ℤ, dot w x = Δ0 * k)
    (hL : ∀ z, dot lin z = 0 → supn z ≤ 1 → dot w z ≤ L0)
    (hx : ∃ x ∈ intPlane lin, dot w x ≠ 0 ∧ supn x ≤ m)
    (hl : ∀ y ∈ intPlane lin, y ≠ 0 → l0 ≤ supn y)
    (hfin : m ≤ c * max (Δ0 / L0) l0) : SharpS c lin w := by
  intro z u L1 Δ M lam hz hzK hWz hL1 hu hWu hΔ _hM hMmin hlam _hlammin
  -- `Δ ≥ Δ₀`
  obtain ⟨k, hk⟩ := hW u hu
  have hk1 : (1 : ℝ) ≤ k := by
    have hkpos : (0 : ℝ) < k := by
      by_contra hneg; push Not at hneg
      have : Δ0 * (k : ℝ) ≤ 0 := mul_nonpos_of_nonneg_of_nonpos hΔ0.le hneg
      linarith
    have : (0 : ℤ) < k := by exact_mod_cast hkpos
    exact_mod_cast (show (1 : ℤ) ≤ k by omega)
  have hΔge : Δ0 ≤ Δ := by rw [← hWu, hk]; nlinarith
  -- `L₁ ≤ L₀`
  have hL1le : L1 ≤ L0 := hWz ▸ hL z hz hzK
  -- `Δ₀/L₀ ≤ Δ/L₁`
  have hq : Δ0 / L0 ≤ Δ / L1 := by
    rw [div_le_div_iff₀ hL0 hL1]
    nlinarith
  -- `λ₀ ≤ lam`
  obtain ⟨y, hy, hy0, hylam⟩ := hlam
  have hlge : l0 ≤ lam := hylam ▸ hl y hy hy0
  -- `M ≤ m`
  obtain ⟨x, hxm, hxW, hxn⟩ := hx
  have hMm : M ≤ m := le_trans (hMmin x hxm hxW) hxn
  have hmax : max (Δ0 / L0) l0 ≤ max (Δ / L1) lam := max_le_max hq hlge
  calc M ≤ m := hMm
    _ ≤ c * max (Δ0 / L0) l0 := hfin
    _ ≤ c * max (Δ / L1) lam := mul_le_mul_of_nonneg_left hmax hc

/-- Integer coordinates and the integer plane equation, for an integer `lin`. -/
lemma int_coords_gen (a b c : ℤ) {x : Fin 3 → ℝ}
    (hx : x ∈ intPlane (![(a : ℝ), b, c])) :
    ∃ k0 k1 k2 : ℤ, x 0 = k0 ∧ x 1 = k1 ∧ x 2 = k2 ∧ a * k0 + b * k1 + c * k2 = 0 := by
  obtain ⟨k0, h0⟩ := hx.1 0
  obtain ⟨k1, h1⟩ := hx.1 1
  obtain ⟨k2, h2⟩ := hx.1 2
  refine ⟨k0, k1, k2, h0, h1, h2, ?_⟩
  have := hx.2
  simp only [dot, h0, h1, h2] at this
  simp at this
  exact_mod_cast this

/-- If `‖x‖∞ < t + 1` for an integer point, every coordinate is at most `t` in absolute value. -/
lemma coord_bound {x : Fin 3 → ℝ} {k : ℤ} (i : Fin 3) (hk : x i = k) (t : ℤ)
    (h : supn x < (t : ℝ) + 1) : -t ≤ k ∧ k ≤ t := by
  have h1 : |(k : ℝ)| < (t : ℝ) + 1 := hk ▸ lt_of_le_of_lt (abs_le_supn x i) h
  have h2 : |k| < t + 1 := by exact_mod_cast h1
  constructor <;> [skip; skip] <;> cases abs_lt.mp h2 <;> omega

/-- Lattice point from integers. -/
lemma mem_of_ints (a b c : ℤ) (k0 k1 k2 : ℤ) (he : a * k0 + b * k1 + c * k2 = 0) :
    (![(k0 : ℝ), k1, k2]) ∈ intPlane (![(a : ℝ), b, c]) := by
  refine ⟨fun i => ?_, ?_⟩
  · fin_cases i
    · exact ⟨k0, by simp⟩
    · exact ⟨k1, by simp⟩
    · exact ⟨k2, by simp⟩
  · simp only [dot]
    simp
    exact_mod_cast he

lemma supn_ints (k0 k1 k2 : ℤ) : supn (![(k0 : ℝ), k1, k2]) = (max |k0| (max |k1| |k2|) : ℤ) := by
  simp [supn]

end R106.Fam1Cert
