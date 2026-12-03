import Mathlib
import R106.F1
import R106.F2
import R106.F3

/-!
# The lower half, and "ratio = 1" as an equality

Follow-up v1 (2026-12). `F1.lean`, `F2.lean` and `F3.lean` prove the upper half
`M ≤ max(Δ/L1, lam)`. The lower half is the elementary pair (E1)/(E2) of
`F1_F2_ratio_one.md`: when `L1` is the **true** maximum of `W` on the section and `Δ` the
**true** positive generator of `W(Λ)`,

* (E1) `Δ/L1 ≤ M`: a point `x` with `W x ≠ 0` has `Δ ≤ |W x| ≤ L1 ‖x‖∞`;
* (E2) `lam ≤ M`: such an `x` is a nonzero lattice vector.

`lower_half` proves this for **every** plane, and the corollaries combine it with the upper
halves: under the true `Δ`, `L1`, the ratio `M / max(L*, λ₁)` is exactly `1`
(`M = max(Δ/L1, lam)`) for F1, F2, and every family-1 triple satisfying F3.4's criterion.
-/

namespace R106.Exact

open R106.GeomThree R106.TheoremSFull R106.Bridge

/-- `L1` is the true `L₁`: the maximum of `W` on the section `{lin·z = 0, ‖z‖∞ ≤ 1}`. -/
def TrueL1 (lin w : Fin 3 → ℝ) (L1 : ℝ) : Prop :=
  (∃ z, dot lin z = 0 ∧ supn z ≤ 1 ∧ dot w z = L1) ∧
    ∀ z, dot lin z = 0 → supn z ≤ 1 → dot w z ≤ L1

/-- `Δ` is the true `Δ`: a value of `W` on `Λ` dividing every value of `W` on `Λ`. -/
def TrueDelta (lin w : Fin 3 → ℝ) (Δ : ℝ) : Prop :=
  (∃ u ∈ intPlane lin, dot w u = Δ) ∧ ∀ x ∈ intPlane lin, ∃ k : ℤ, dot w x = Δ * k

lemma supn_smul (c : ℝ) (x : Fin 3 → ℝ) : supn (c • x) ≤ |c| * supn x :=
  supn_le fun i => by
    rw [Pi.smul_apply, smul_eq_mul, abs_mul]
    exact mul_le_mul_of_nonneg_left (abs_le_supn x i) (abs_nonneg c)

/-- **(E1)+(E2): the lower half, for every plane.** -/
theorem lower_half (lin w : Fin 3 → ℝ) (L1 Δ M lam : ℝ) (hL1 : 0 < L1) (hΔ : 0 < Δ)
    (hL1max : ∀ z, dot lin z = 0 → supn z ≤ 1 → dot w z ≤ L1)
    (hdvd : ∀ x ∈ intPlane lin, ∃ k : ℤ, dot w x = Δ * k)
    (hM : ∃ x ∈ intPlane lin, dot w x ≠ 0 ∧ supn x = M)
    (hlammin : ∀ y ∈ intPlane lin, y ≠ 0 → lam ≤ supn y) :
    max (Δ / L1) lam ≤ M := by
  obtain ⟨x, hx, hW, rfl⟩ := hM
  have hx0 : x ≠ 0 := by
    rintro rfl; apply hW; simp [dot]
  refine max_le ?_ (hlammin x hx hx0)
  set t := supn x with ht
  have htpos : 0 < t := supn_pos hx0
  -- `|W x| ≥ Δ`
  obtain ⟨k, hk⟩ := hdvd x hx
  have hk0 : k ≠ 0 := by rintro rfl; apply hW; rw [hk]; simp
  have hk1 : (1 : ℝ) ≤ |(k : ℝ)| := by
    have : (1 : ℤ) ≤ |k| := Int.one_le_abs hk0
    exact_mod_cast this
  have hWge : Δ ≤ |dot w x| := by
    rw [hk, abs_mul, abs_of_pos hΔ]; nlinarith
  -- `|W x| ≤ L1 t`
  have hsec : ∀ c : ℝ, |c| = t⁻¹ → c * dot w x ≤ L1 := by
    intro c hc
    have h1 : dot lin (c • x) = 0 := by rw [dot_smul, hx.2, mul_zero]
    have h2 : supn (c • x) ≤ 1 := by
      calc supn (c • x) ≤ |c| * t := supn_smul c x
        _ = 1 := by rw [hc]; field_simp
    have := hL1max (c • x) h1 h2
    rwa [dot_smul] at this
  have hpos := hsec t⁻¹ (abs_of_pos (inv_pos.mpr htpos))
  have hneg := hsec (-t⁻¹) (by rw [abs_neg, abs_of_pos (inv_pos.mpr htpos)])
  have hWle : |dot w x| ≤ L1 * t := by
    rw [abs_le]
    constructor
    · have : -(t⁻¹ * dot w x) ≤ L1 := by linarith
      have h := mul_le_mul_of_nonneg_left this htpos.le
      field_simp at h
      nlinarith
    · have h := mul_le_mul_of_nonneg_left hpos htpos.le
      field_simp at h
      nlinarith
  rw [div_le_iff₀ hL1]
  linarith

/-- Upper half plus lower half. -/
lemma eq_of_halves {M m : ℝ} (hup : M ≤ m) (hlo : m ≤ M) : M = m := le_antisymm hup hlo

/-- **Proposition F2, exact.** Family (2) with at least two prime members: with the true
`Δ`, `L1`, `M = max(Δ/L1, lam)`, i.e. ratio exactly `1`. -/
theorem F2_exact (p q s α β γ : ℕ) (hp : p.Prime) (hq : q.Prime) (hs : s.Prime)
    (hpq : p ≠ q) (hps : p ≠ s) (hqs : q ≠ s) (hα : 1 ≤ α) (hβ : 1 ≤ β) (hγ : 1 ≤ γ)
    (hsum : p ^ α + q ^ β = s ^ γ)
    (htwo : (α = 1 ∧ β = 1) ∨ (α = 1 ∧ γ = 1) ∨ (β = 1 ∧ γ = 1))
    (L1 Δ M lam : ℝ) (hL1 : 0 < L1) (hΔ : 0 < Δ)
    (hL1t : TrueL1 (linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s]) (wP (p ^ α) (q ^ β) ![p, q, s]) L1)
    (hΔt : TrueDelta (linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s]) (wP (p ^ α) (q ^ β) ![p, q, s]) Δ)
    (hM : ∃ x ∈ intPlane (linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s]),
      dot (wP (p ^ α) (q ^ β) ![p, q, s]) x ≠ 0 ∧ supn x = M)
    (hMmin : ∀ x ∈ intPlane (linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s]),
      dot (wP (p ^ α) (q ^ β) ![p, q, s]) x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane (linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s]), y ≠ 0 ∧ supn y = lam)
    (hlammin : ∀ y ∈ intPlane (linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s]), y ≠ 0 →
      lam ≤ supn y) :
    M = max (Δ / L1) lam :=
  eq_of_halves
    (F2_family2_pasten p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum htwo L1 Δ M lam hMmin hlam)
    (lower_half _ _ L1 Δ M lam hL1 hΔ hL1t.2 hΔt.2 hM hlammin)

/-- **Corollary F3.4, exact, family (1a)** (`1 + q^β = r^ρ s^σ`, any exponents, criterion
`crit`): with the true `Δ`, `L1`, `M = max(Δ/L1, lam)`. With `β = 1` the criterion holds
automatically (`crit_of_A_one`), which is Proposition F1. -/
theorem F3_exact_1a (q r s β ρ σ : ℕ) (hq : q.Prime) (hr : r.Prime) (hs : s.Prime)
    (hqr : q ≠ r) (hqs : q ≠ s) (hrs : r ≠ s) (hβ : 1 ≤ β) (hρ : 1 ≤ ρ) (hσ : 1 ≤ σ)
    (hsum : 1 + q ^ β = r ^ ρ * s ^ σ)
    (hcrit : R106.F3.crit ((β * q ^ (β - 1) : ℕ) : ℤ) ((ρ * r ^ (ρ - 1) * s ^ σ : ℕ) : ℤ)
      ((σ * r ^ ρ * s ^ (σ - 1) : ℕ) : ℤ))
    (L1 Δ M lam : ℝ) (hL1 : 0 < L1) (hΔ : 0 < Δ)
    (hL1t : TrueL1 (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]) (wP 1 (q ^ β) ![q, r, s]) L1)
    (hΔt : TrueDelta (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]) (wP 1 (q ^ β) ![q, r, s]) Δ)
    (hM : ∃ x ∈ intPlane (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]),
      dot (wP 1 (q ^ β) ![q, r, s]) x ≠ 0 ∧ supn x = M)
    (hMmin : ∀ x ∈ intPlane (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]),
      dot (wP 1 (q ^ β) ![q, r, s]) x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]), y ≠ 0 ∧ supn y = lam)
    (hlammin : ∀ y ∈ intPlane (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]), y ≠ 0 →
      lam ≤ supn y) :
    M = max (Δ / L1) lam := by
  obtain ⟨⟨z, hz, hzK, hWz⟩, hL1max⟩ := hL1t
  obtain ⟨⟨u, hu, hWu⟩, hdvd⟩ := hΔt
  exact eq_of_halves
    (R106.F3.F3_family1a q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum hcrit z u L1 Δ M lam
      hz hzK hWz hL1 hu hWu hΔ hMmin hlam)
    (lower_half _ _ L1 Δ M lam hL1 hΔ hL1max hdvd hM hlammin)

/-- **Corollary F3.4, exact, family (1b)** (`1 + q^β r^ρ = s^σ`, any exponents, criterion
`crit`). With `σ = 1` the criterion holds automatically: Proposition F1. -/
theorem F3_exact_1b (q r s β ρ σ : ℕ) (hq : q.Prime) (hr : r.Prime) (hs : s.Prime)
    (hqr : q ≠ r) (hqs : q ≠ s) (hrs : r ≠ s) (hβ : 1 ≤ β) (hρ : 1 ≤ ρ) (hσ : 1 ≤ σ)
    (hsum : 1 + q ^ β * r ^ ρ = s ^ σ)
    (hcrit : R106.F3.crit ((σ * s ^ (σ - 1) : ℕ) : ℤ) ((β * q ^ (β - 1) * r ^ ρ : ℕ) : ℤ)
      ((ρ * q ^ β * r ^ (ρ - 1) : ℕ) : ℤ))
    (L1 Δ M lam : ℝ) (hL1 : 0 < L1) (hΔ : 0 < Δ)
    (hL1t : TrueL1 (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s])
      (wP 1 (q ^ β * r ^ ρ) ![q, r, s]) L1)
    (hΔt : TrueDelta (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s])
      (wP 1 (q ^ β * r ^ ρ) ![q, r, s]) Δ)
    (hM : ∃ x ∈ intPlane (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s]),
      dot (wP 1 (q ^ β * r ^ ρ) ![q, r, s]) x ≠ 0 ∧ supn x = M)
    (hMmin : ∀ x ∈ intPlane (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s]),
      dot (wP 1 (q ^ β * r ^ ρ) ![q, r, s]) x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s]),
      y ≠ 0 ∧ supn y = lam)
    (hlammin : ∀ y ∈ intPlane (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s]), y ≠ 0 →
      lam ≤ supn y) :
    M = max (Δ / L1) lam := by
  obtain ⟨⟨z, hz, hzK, hWz⟩, hL1max⟩ := hL1t
  obtain ⟨⟨u, hu, hWu⟩, hdvd⟩ := hΔt
  exact eq_of_halves
    (R106.F3.F3_family1b q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum hcrit z u L1 Δ M lam
      hz hzK hWz hL1 hu hWu hΔ hMmin hlam)
    (lower_half _ _ L1 Δ M lam hL1 hΔ hL1max hdvd hM hlammin)

/-- **Proposition F1, exact (1a)**: `1 + q = r^ρ s^σ`, `q` prime. With the true `Δ`, `L1`,
the ratio is exactly `1`. -/
theorem F1_exact_1a (q r s ρ σ : ℕ) (hq : q.Prime) (hr : r.Prime) (hs : s.Prime)
    (hqr : q ≠ r) (hqs : q ≠ s) (hrs : r ≠ s) (hρ : 1 ≤ ρ) (hσ : 1 ≤ σ)
    (hsum : 1 + q = r ^ ρ * s ^ σ)
    (L1 Δ M lam : ℝ) (hL1 : 0 < L1) (hΔ : 0 < Δ)
    (hL1t : TrueL1 (linP 1 q (r ^ ρ * s ^ σ) ![q, r, s]) (wP 1 q ![q, r, s]) L1)
    (hΔt : TrueDelta (linP 1 q (r ^ ρ * s ^ σ) ![q, r, s]) (wP 1 q ![q, r, s]) Δ)
    (hM : ∃ x ∈ intPlane (linP 1 q (r ^ ρ * s ^ σ) ![q, r, s]),
      dot (wP 1 q ![q, r, s]) x ≠ 0 ∧ supn x = M)
    (hMmin : ∀ x ∈ intPlane (linP 1 q (r ^ ρ * s ^ σ) ![q, r, s]),
      dot (wP 1 q ![q, r, s]) x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane (linP 1 q (r ^ ρ * s ^ σ) ![q, r, s]), y ≠ 0 ∧ supn y = lam)
    (hlammin : ∀ y ∈ intPlane (linP 1 q (r ^ ρ * s ^ σ) ![q, r, s]), y ≠ 0 →
      lam ≤ supn y) :
    M = max (Δ / L1) lam := by
  obtain ⟨⟨z, hz, hzK, hWz⟩, hL1max⟩ := hL1t
  obtain ⟨⟨u, hu, hWu⟩, hdvd⟩ := hΔt
  exact eq_of_halves
    (R106.F1.F1_family1a_pasten q r s ρ σ hq hr hs hqr hqs hrs hρ hσ hsum z u L1 Δ M lam
      hz hzK hWz hL1 hu hWu hΔ hMmin hlam)
    (lower_half _ _ L1 Δ M lam hL1 hΔ hL1max hdvd hM hlammin)

/-- **Proposition F1, exact (1b)**: `1 + q^β r^ρ = s`, `s` prime. -/
theorem F1_exact_1b (q r s β ρ : ℕ) (hq : q.Prime) (hr : r.Prime) (hs : s.Prime)
    (hqr : q ≠ r) (hqs : q ≠ s) (hrs : r ≠ s) (hβ : 1 ≤ β) (hρ : 1 ≤ ρ)
    (hsum : 1 + q ^ β * r ^ ρ = s)
    (L1 Δ M lam : ℝ) (hL1 : 0 < L1) (hΔ : 0 < Δ)
    (hL1t : TrueL1 (linP 1 (q ^ β * r ^ ρ) s ![q, r, s]) (wP 1 (q ^ β * r ^ ρ) ![q, r, s]) L1)
    (hΔt : TrueDelta (linP 1 (q ^ β * r ^ ρ) s ![q, r, s]) (wP 1 (q ^ β * r ^ ρ) ![q, r, s]) Δ)
    (hM : ∃ x ∈ intPlane (linP 1 (q ^ β * r ^ ρ) s ![q, r, s]),
      dot (wP 1 (q ^ β * r ^ ρ) ![q, r, s]) x ≠ 0 ∧ supn x = M)
    (hMmin : ∀ x ∈ intPlane (linP 1 (q ^ β * r ^ ρ) s ![q, r, s]),
      dot (wP 1 (q ^ β * r ^ ρ) ![q, r, s]) x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane (linP 1 (q ^ β * r ^ ρ) s ![q, r, s]), y ≠ 0 ∧ supn y = lam)
    (hlammin : ∀ y ∈ intPlane (linP 1 (q ^ β * r ^ ρ) s ![q, r, s]), y ≠ 0 →
      lam ≤ supn y) :
    M = max (Δ / L1) lam := by
  obtain ⟨⟨z, hz, hzK, hWz⟩, hL1max⟩ := hL1t
  obtain ⟨⟨u, hu, hWu⟩, hdvd⟩ := hΔt
  exact eq_of_halves
    (R106.F1.F1_family1b_pasten q r s β ρ hq hr hs hqr hqs hrs hβ hρ hsum z u L1 Δ M lam
      hz hzK hWz hL1 hu hWu hΔ hMmin hlam)
    (lower_half _ _ L1 Δ M lam hL1 hΔ hL1max hdvd hM hlammin)

end R106.Exact
