import Mathlib
import R106.GeomThree

/-!
# Theorem A″: a two-slope refinement of Theorem A′ in case (ii)  (follow-up v1, 2026-12)

Setting as in `GeomThree`: `Λ` an additive subgroup inside the plane `lin · x = 0`, `W = dot w`,
`z` in the plane with `supn z ≤ 1` and `W z > 0`, `u ∈ Λ` with `W u = Δ > 0`, `v ∈ Λ` nonzero with
`W v = 0`.

**Theorem A″** (`theoremA''_lattice`). Suppose (case (ii)) every `x ∈ Λ` with `W x ≠ 0` has
`supn x > supn v`. Let `i₁` be any index and `σ₂ ≥ 0` bound `|v i|` for every `i ≠ i₁`. Then some
`x ∈ Λ` has `W x = Δ` and

  `supn x ≤ Δ / W z + σ₁ σ₂ / (σ₁ + σ₂)`,   `σ₁ = supn v`.

With `W z = L₁`, `v = v₀` and `i₁` the index of the largest `|v₀ i|`, `σ₂` the second largest,
this is `M ≤ L* + σ₁σ₂/(σ₁+σ₂)`. Since `σ₂ ≤ σ₁` the extra term is at most `σ₁/2`, so this
refines `theoremA'_lattice` (`M ≤ L* + ‖v₀‖/2`) whenever the two largest coordinates of `v₀`
differ.

Proof idea: the coset points are `b + τ v` with `b = (Δ / W z) z`. Take the two consecutive ones
with `τ_L ∈ (-1, 0]`, `τ_R = τ_L + 1`. In a coordinate where `b i` and `τ v i` have opposite signs,
`|b i + τ v i| ≤ max(|b i|, |τ v i|)`, and the case-(ii) hypothesis rules out the second value. So
the right point's norm is `≤ s + τ_R |v i|` for some `i` with `b i v i > 0`, and the left point's
is `≤ s + |τ_L| |v i'|` for some `i'` with `b i' v i' < 0`. Then `i ≠ i'`, so one of them is not
`i₁`, and `min(τ_R a, |τ_L| b) ≤ ab/(a+b)` finishes.
-/

namespace R106.APrime2

open R106.GeomThree

/-- If `a` and `y` have opposite signs (weakly), `|a + y| ≤ max |a| |y|`. -/
lemma abs_add_le_max_of_mul_nonpos {a y : ℝ} (h : a * y ≤ 0) : |a + y| ≤ max |a| |y| := by
  have m1 := le_max_left |a| |y|
  have m2 := le_max_right |a| |y|
  have a1 := le_abs_self a
  have a2 := neg_abs_le a
  have y1 := le_abs_self y
  have y2 := neg_abs_le y
  rcases le_total 0 a with ha | ha <;> rcases le_total 0 y with hy | hy
  · have : a * y = 0 := le_antisymm h (mul_nonneg ha hy)
    rcases mul_eq_zero.mp this with h0 | h0 <;> simp [h0]
  · rw [abs_le]; constructor <;> linarith
  · rw [abs_le]; constructor <;> linarith
  · have : a * y = 0 := le_antisymm h (by nlinarith)
    rcases mul_eq_zero.mp this with h0 | h0 <;> simp [h0]

/-- One coset point: if every lattice point off `ker W` is longer than `σ₁ ≥ |τ| supn v`, then the
point `b + τ v` (with `supn b ≤ s`) either has norm `≤ s`, or has norm `≤ s + |τ| |v i|` for some
`i` with `b i * (τ * v i) > 0`. -/
lemma one_side (b v : Fin 3 → ℝ) (s τ : ℝ) (hb : ∀ i, |b i| ≤ s) (hτ : |τ| ≤ 1)
    (hlong : supn v < supn (b + τ • v)) :
    supn (b + τ • v) ≤ s ∨
      ∃ i, 0 < b i * (τ * v i) ∧ supn (b + τ • v) ≤ s + |τ| * |v i| := by
  obtain ⟨i, hi⟩ := exists_abs_eq_supn (b + τ • v)
  simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul] at hi
  by_cases hs : 0 < b i * (τ * v i)
  · right; refine ⟨i, hs, ?_⟩
    rw [← hi]
    calc |b i + τ * v i| ≤ |b i| + |τ * v i| := abs_add_le _ _
      _ ≤ s + |τ| * |v i| := by rw [abs_mul]; linarith [hb i]
  · left
    have h1 := abs_add_le_max_of_mul_nonpos (not_lt.mp hs)
    have h2 : |τ * v i| ≤ supn v := by
      rw [abs_mul]
      calc |τ| * |v i| ≤ 1 * |v i| := by gcongr
        _ = |v i| := one_mul _
        _ ≤ supn v := abs_le_supn v i
    rw [← hi]
    rcases le_total |b i| |τ * v i| with h | h
    · rw [max_eq_right h] at h1
      exfalso; rw [hi] at h1; linarith
    · rw [max_eq_left h] at h1; linarith [hb i]

/-- `min(d a, e b) ≤ A B / (A + B)` with `d + e = 1`, `a ≤ A`, `b ≤ B`, as a disjunction. -/
lemma two_slope_arith (a b A B d e : ℝ) (hd : 0 ≤ d) (he : 0 ≤ e) (hde : d + e = 1)
    (ha : a ≤ A) (hb : b ≤ B) (hA : 0 ≤ A) (hB : 0 ≤ B) (hAB : 0 < A + B) :
    d * a ≤ A * B / (A + B) ∨ e * b ≤ A * B / (A + B) := by
  by_contra hcon
  rw [not_or, not_le, not_le] at hcon
  obtain ⟨h1, h2⟩ := hcon
  rw [div_lt_iff₀ hAB] at h1 h2
  have h3 : d * a * (A + B) ≤ d * A * (A + B) :=
    mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left ha hd) hAB.le
  have h4 : e * b * (A + B) ≤ e * B * (A + B) :=
    mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hb he) hAB.le
  rcases eq_or_lt_of_le hA with hA0 | hApos
  · rw [← hA0] at h1 h3; nlinarith
  rcases eq_or_lt_of_le hB with hB0 | hBpos
  · rw [← hB0] at h2 h4; nlinarith
  -- `B < d (A+B)` and `A < e (A+B)` sum to `A + B < A + B`
  have h5 : B < d * (A + B) := by
    by_contra h; push Not at h; nlinarith
  have h6 : A < e * (A + B) := by
    by_contra h; push Not at h; nlinarith
  nlinarith

/-- **Theorem A″** (lattice form, case (ii)). See the module docstring. -/
theorem theoremA''_lattice (lin w z u v : Fin 3 → ℝ) (Λ : AddSubgroup (Fin 3 → ℝ)) (Δ : ℝ)
    (hlin : lin ≠ 0) (hΛ : ∀ x ∈ Λ, dot lin x = 0) (hz : dot lin z = 0) (hzK : supn z ≤ 1)
    (hWz : 0 < dot w z) (hu : u ∈ Λ) (hWu : dot w u = Δ) (hΔ : 0 < Δ)
    (hv : v ∈ Λ) (hWv : dot w v = 0) (hv0 : v ≠ 0)
    (hcase : ∀ x ∈ Λ, dot w x ≠ 0 → supn v < supn x)
    (i₁ : Fin 3) (σ₂ : ℝ) (hσ₂0 : 0 ≤ σ₂) (hσ₂ : ∀ i, i ≠ i₁ → |v i| ≤ σ₂) :
    ∃ x ∈ Λ, dot w x = Δ ∧
      supn x ≤ Δ / dot w z + supn v * σ₂ / (supn v + σ₂) := by
  obtain ⟨c, hc⟩ := line_param lin w z u v hlin hz hWz (hΛ u hu) (hΛ v hv) hWv hv0
  rw [hWu] at hc
  set s := Δ / dot w z with hsdef
  have hs0 : 0 ≤ s := div_nonneg hΔ.le hWz.le
  set b := s • z with hbdef
  have hb : ∀ i, |b i| ≤ s := by
    intro i
    simp only [hbdef, Pi.smul_apply, smul_eq_mul, abs_mul, abs_of_nonneg hs0]
    calc s * |z i| ≤ s * 1 := by gcongr; exact (abs_le_supn z i).trans hzK
      _ = s := mul_one s
  have hσ₁ : 0 < supn v := supn_pos hv0
  have hK0 : 0 ≤ supn v * σ₂ / (supn v + σ₂) :=
    div_nonneg (mul_nonneg hσ₁.le hσ₂0) (by linarith)
  -- the two consecutive coset points
  set j : ℤ := ⌊-c⌋ with hjdef
  have hj1 : (j : ℝ) ≤ -c := Int.floor_le _
  have hj2 : -c < (j : ℝ) + 1 := Int.lt_floor_add_one _
  set τL := c + j with hτL
  set τR := c + (j + 1 : ℤ) with hτR
  have hτR' : τR = τL + 1 := by simp [hτL, hτR]; ring
  have hτL0 : τL ≤ 0 := by simp only [hτL]; linarith
  have hτL1 : -1 < τL := by simp only [hτL]; linarith
  obtain ⟨hxL, hWxL, hxLe⟩ := coset_point Λ w z u v s c j hu hv hWv hc
  obtain ⟨hxR, hWxR, hxRe⟩ := coset_point Λ w z u v s c (j + 1) hu hv hWv hc
  have hLlong : supn v < supn (b + τL • v) := by
    have := hcase _ hxL (by rw [hWxL, hWu]; exact hΔ.ne')
    rwa [hxLe] at this
  have hRlong : supn v < supn (b + τR • v) := by
    have := hcase _ hxR (by rw [hWxR, hWu]; exact hΔ.ne')
    rwa [hxRe] at this
  have habsL : |τL| ≤ 1 := abs_le.mpr ⟨by linarith, by linarith⟩
  have habsR : |τR| ≤ 1 := abs_le.mpr ⟨by rw [hτR']; linarith, by rw [hτR']; linarith⟩
  have hL := one_side b v s τL hb habsL hLlong
  have hR := one_side b v s τR hb habsR hRlong
  have hWL : dot w (u + j • v) = Δ := by rw [hWxL, hWu]
  have hWR : dot w (u + (j + 1) • v) = Δ := by rw [hWxR, hWu]
  -- easy exits: a point of norm `≤ s`
  rcases hL with hL | ⟨i', hi'pos, hi'⟩
  · exact ⟨_, hxL, hWL, by rw [hxLe]; linarith⟩
  rcases hR with hR | ⟨i, hipos, hi⟩
  · exact ⟨_, hxR, hWR, by rw [hxRe]; linarith⟩
  -- signs: `b i v i > 0` (right, `τR > 0`) and `b i' v i' < 0` (left, `τL < 0`)
  have hτRpos : 0 < τR := by rw [hτR']; linarith
  have hsignR : 0 < b i * v i := by
    have : 0 < τR * (b i * v i) := by linarith [show b i * (τR * v i) = τR * (b i * v i) by ring]
    exact pos_of_mul_pos_right this hτRpos.le
  have hsignL : b i' * v i' < 0 := by
    have hτLneg : τL < 0 := by
      rcases lt_or_eq_of_le hτL0 with h | h
      · exact h
      · exfalso; rw [h] at hi'pos; simp at hi'pos
    have : 0 < τL * (b i' * v i') := by
      linarith [show b i' * (τL * v i') = τL * (b i' * v i') by ring]
    nlinarith
  have hne : i ≠ i' := by
    rintro rfl; linarith
  have habsτL : |τL| = -τL := abs_of_nonpos hτL0
  have habsτR : |τR| = τR := abs_of_pos hτRpos
  have hde : τR + -τL = 1 := by rw [hτR']; ring
  have hAB : 0 < supn v + σ₂ := by linarith
  -- one of `i, i'` is not `i₁`
  by_cases hi1 : i = i₁
  · -- `i' ≠ i₁`: right slope ≤ σ₁, left slope ≤ σ₂
    have hb' : |v i'| ≤ σ₂ := hσ₂ i' (by rw [← hi1]; exact fun h => hne h.symm)
    rcases two_slope_arith (|v i|) (|v i'|) (supn v) σ₂ τR (-τL) hτRpos.le (by linarith) hde
      (abs_le_supn v i) hb' hσ₁.le hσ₂0 hAB with h | h
    · exact ⟨_, hxR, hWR, by rw [hxRe]; rw [habsτR] at hi; linarith⟩
    · exact ⟨_, hxL, hWL, by rw [hxLe]; rw [habsτL] at hi'; linarith⟩
  · -- `i ≠ i₁`: right slope ≤ σ₂, left slope ≤ σ₁
    have ha' : |v i| ≤ σ₂ := hσ₂ i hi1
    rcases two_slope_arith (|v i|) (|v i'|) σ₂ (supn v) τR (-τL) hτRpos.le (by linarith) hde
      ha' (abs_le_supn v i') hσ₂0 hσ₁.le (by linarith) with h | h
    · refine ⟨_, hxR, hWR, ?_⟩
      rw [hxRe]; rw [habsτR] at hi
      have : σ₂ * supn v / (σ₂ + supn v) = supn v * σ₂ / (supn v + σ₂) := by ring
      linarith
    · refine ⟨_, hxL, hWL, ?_⟩
      rw [hxLe]; rw [habsτL] at hi'
      have : σ₂ * supn v / (σ₂ + supn v) = supn v * σ₂ / (supn v + σ₂) := by ring
      linarith

end R106.APrime2
