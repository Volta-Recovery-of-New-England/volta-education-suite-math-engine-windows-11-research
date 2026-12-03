import R106.Top
import R106.APrime2

/-!
# From explicit plane data to the sharp bound, and the family-2 closed forms (follow-up v1, 2026-12)

* `sharpS_of_A2data` (generic): if a plane comes with
  - a section point `z0` attaining `L1t` and the universal bound `W z ≤ L1t` on the section,
  - a lattice point `u0` with `W u0 = Δt` and the universal bound `Δt ≤ |W x|` for `W x ≠ 0`,
  - a generator `v0` of `Λ ∩ ker W`,
  - `σ₂` bounding all coordinates of `v0` except one,
  and the A'' bound `Δt/L1t + ‖v0‖σ₂/(‖v0‖+σ₂)` is at most `c0 · max(Δt/L1t, ‖v0‖)` with `c0 ≥ 1`,
  then `SharpS c0 lin w` holds (case (ii) by Theorem A'', case (i) by `M ≤ λ₁`).
-/

namespace R106.ClosedF2
open R106.GeomThree R106.TheoremSFull R106.Top

lemma supn_smul_eq (c : ℝ) (x : Fin 3 → ℝ) : supn (c • x) = |c| * supn x := by
  simp only [supn, Pi.smul_apply, smul_eq_mul, abs_mul]
  rw [mul_max_of_nonneg _ _ (abs_nonneg c), mul_max_of_nonneg _ _ (abs_nonneg c)]

lemma supn_zsmul_ge (j : ℤ) (hj : j ≠ 0) (x : Fin 3 → ℝ) : supn x ≤ supn (j • x) := by
  have : (j • x) = (j : ℝ) • x := by
    funext i; simp [zsmul_eq_mul]
  rw [this, supn_smul_eq]
  have h1 : (1 : ℝ) ≤ |(j : ℝ)| := by
    have : (1 : ℤ) ≤ |j| := Int.one_le_abs hj
    have := (Int.cast_le (R := ℝ)).mpr this
    simpa [Int.cast_abs] using this
  nlinarith [supn_nonneg x]

/-- As `sharpS_of_A2data`, but the A'' inequality is only required in case (ii)
(`‖v0‖ < ‖x‖` for every lattice point `x` with `W x ≠ 0`); case (i) needs no inequality. -/
theorem sharpS_of_A2data_ii (lin w v0 z0 u0 : Fin 3 → ℝ) (L1t Δt c0 σ₂ : ℝ) (i₁ : Fin 3)
    (hlin : lin ≠ 0)
    (hz0 : dot lin z0 = 0) (hz0K : supn z0 ≤ 1) (hWz0 : dot w z0 = L1t) (hL1t : 0 < L1t)
    (hu0 : u0 ∈ intPlane lin) (hWu0 : dot w u0 = Δt) (hΔt : 0 < Δt)
    (hL1 : ∀ z, dot lin z = 0 → supn z ≤ 1 → dot w z ≤ L1t)
    (hΔ : ∀ x ∈ intPlane lin, dot w x ≠ 0 → Δt ≤ |dot w x|)
    (hv0 : v0 ∈ intPlane lin) (hWv0 : dot w v0 = 0) (hv00 : v0 ≠ 0)
    (hgen : ∀ y ∈ intPlane lin, dot w y = 0 → ∃ j : ℤ, y = j • v0)
    (hσ₂0 : 0 ≤ σ₂) (hσ₂ : ∀ i ≠ i₁, |v0 i| ≤ σ₂) (hc0 : 1 ≤ c0)
    (hineq : (∀ x ∈ intPlane lin, dot w x ≠ 0 → supn v0 < supn x) →
      Δt / L1t + supn v0 * σ₂ / (supn v0 + σ₂) ≤ c0 * max (Δt / L1t) (supn v0)) :
    SharpS c0 lin w := by
  intro z u L1 Δ M lam hz hzK hWz hL1pos hu hWu hΔpos hMex hMmin hlamex hlammin
  obtain ⟨y, hy, hy0, hsy⟩ := hlamex
  -- admissible data dominate the true data
  have hΔge : Δt ≤ Δ := by
    have := hΔ u hu (by rw [hWu]; exact hΔpos.ne'); rwa [hWu, abs_of_pos hΔpos] at this
  have hL1le : L1 ≤ L1t := by rw [← hWz]; exact hL1 z hz hzK
  have hD : Δt / L1t ≤ Δ / L1 :=
    div_le_div₀ hΔpos.le hΔge hL1pos hL1le
  -- kernel points are at least as long as v0
  have hker : ∀ y ∈ intPlane lin, y ≠ 0 → dot w y = 0 → supn v0 ≤ supn y := by
    intro y hy hy0 hWy
    obtain ⟨j, rfl⟩ := hgen y hy hWy
    have hj : j ≠ 0 := by rintro rfl; simp at hy0
    exact supn_zsmul_ge j hj v0
  have hmax0 : 0 ≤ max (Δ / L1) lam :=
    le_trans (div_pos hΔpos hL1pos).le (le_max_left _ _)
  by_cases hcase : ∀ x ∈ intPlane lin, dot w x ≠ 0 → supn v0 < supn x
  · -- case (ii): Theorem A''
    obtain ⟨x, hx, hWx, hsx⟩ := R106.APrime2.theoremA''_lattice lin w z0 u0 v0 (intPlane lin) Δt
      hlin (fun x hx => hx.2) hz0 hz0K (by rw [hWz0]; exact hL1t) hu0 hWu0 hΔt hv0 hWv0
      hv00 hcase i₁ σ₂ hσ₂0 hσ₂
    have hMx : M ≤ supn x := hMmin x hx (by rw [hWx]; exact hΔt.ne')
    rw [hWz0] at hsx
    have hlam : supn v0 ≤ lam := by
      rw [← hsy]
      by_cases hWy : dot w y = 0
      · exact hker y hy hy0 hWy
      · exact (hcase y hy hWy).le
    have : max (Δt / L1t) (supn v0) ≤ max (Δ / L1) lam := max_le_max hD hlam
    calc M ≤ supn x := hMx
      _ ≤ _ := hsx
      _ ≤ c0 * max (Δt / L1t) (supn v0) := hineq hcase
      _ ≤ c0 * max (Δ / L1) lam := by gcongr
  · -- case (i): M ≤ λ₁
    push Not at hcase
    obtain ⟨x, hx, hWx, hsx⟩ := hcase
    have hMx : M ≤ supn x := hMmin x hx hWx
    have hMlam : M ≤ lam := by
      rw [← hsy]
      by_cases hWy : dot w y = 0
      · exact le_trans hMx (le_trans hsx (hker y hy hy0 hWy))
      · exact hMmin y hy hWy
    calc M ≤ lam := hMlam
      _ ≤ max (Δ / L1) lam := le_max_right _ _
      _ ≤ c0 * max (Δ / L1) lam := by nlinarith

theorem sharpS_of_A2data (lin w v0 z0 u0 : Fin 3 → ℝ) (L1t Δt c0 σ₂ : ℝ) (i₁ : Fin 3)
    (hlin : lin ≠ 0)
    (hz0 : dot lin z0 = 0) (hz0K : supn z0 ≤ 1) (hWz0 : dot w z0 = L1t) (hL1t : 0 < L1t)
    (hu0 : u0 ∈ intPlane lin) (hWu0 : dot w u0 = Δt) (hΔt : 0 < Δt)
    (hL1 : ∀ z, dot lin z = 0 → supn z ≤ 1 → dot w z ≤ L1t)
    (hΔ : ∀ x ∈ intPlane lin, dot w x ≠ 0 → Δt ≤ |dot w x|)
    (hv0 : v0 ∈ intPlane lin) (hWv0 : dot w v0 = 0) (hv00 : v0 ≠ 0)
    (hgen : ∀ y ∈ intPlane lin, dot w y = 0 → ∃ j : ℤ, y = j • v0)
    (hσ₂0 : 0 ≤ σ₂) (hσ₂ : ∀ i ≠ i₁, |v0 i| ≤ σ₂) (hc0 : 1 ≤ c0)
    (hineq : Δt / L1t + supn v0 * σ₂ / (supn v0 + σ₂) ≤ c0 * max (Δt / L1t) (supn v0)) :
    SharpS c0 lin w :=
  sharpS_of_A2data_ii lin w v0 z0 u0 L1t Δt c0 σ₂ i₁ hlin hz0 hz0K hWz0 hL1t hu0 hWu0 hΔt hL1 hΔ
    hv0 hWv0 hv00 hgen hσ₂0 hσ₂ hc0 (fun _ => hineq)

/-! ## Family 2 in abstract real form

`lin = (Ap, Aq, -As)`, `w = (-b Ap, a Aq, 0)` with `a + b = c`, and `v0 = (va, vb, vc)` with
`va Ap = T a`, `vb Aq = T b`, `vc As = T c` (the closed form `v0 = T (p/α, q/β, s/γ)`). -/

section core
variable (Ap Aq As a b c T g : ℝ) (va vb vc : ℤ)

def linF (Ap Aq As : ℝ) : Fin 3 → ℝ := ![Ap, Aq, -As]
def wF (Ap Aq a b : ℝ) : Fin 3 → ℝ := ![-(b * Ap), a * Aq, 0]
def v0F (va vb vc : ℤ) : Fin 3 → ℝ := ![(va : ℝ), vb, vc]
noncomputable def L1F (Ap Aq As a b c : ℝ) : ℝ := min (min (b * Ap + a * Aq) (c * Aq + b * As)) (c * Ap + a * As)

lemma dot_linF (x : Fin 3 → ℝ) : dot (linF Ap Aq As) x = Ap * x 0 + Aq * x 1 - As * x 2 := by
  simp [dot, linF]; ring
lemma dot_wF (x : Fin 3 → ℝ) : dot (wF Ap Aq a b) x = -(b * Ap) * x 0 + a * Aq * x 1 := by
  simp [dot, wF]

lemma abs_le_one_of_supn {z : Fin 3 → ℝ} (h : supn z ≤ 1) (i : Fin 3) : -1 ≤ z i ∧ z i ≤ 1 :=
  abs_le.mp ((abs_le_supn z i).trans h)

/-- Weak duality: three explicit multipliers bound `W` on the section. -/
theorem L1F_upper (hAp : 0 ≤ Ap) (hAq : 0 ≤ Aq) (hAs : 0 ≤ As) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hc : a + b = c) (z : Fin 3 → ℝ) (hz : dot (linF Ap Aq As) z = 0) (hzK : supn z ≤ 1) :
    dot (wF Ap Aq a b) z ≤ L1F Ap Aq As a b c := by
  rw [dot_linF] at hz; rw [dot_wF]
  obtain ⟨h0l, h0u⟩ := abs_le_one_of_supn hzK 0
  obtain ⟨h1l, h1u⟩ := abs_le_one_of_supn hzK 1
  obtain ⟨h2l, h2u⟩ := abs_le_one_of_supn hzK 2
  have e1 : -(b * Ap) * z 0 + a * Aq * z 1 ≤ b * Ap + a * Aq := by
    nlinarith [mul_nonneg hb hAp, mul_nonneg ha hAq, mul_nonneg (mul_nonneg hb hAp) (by linarith : 0 ≤ z 0 + 1),
      mul_nonneg (mul_nonneg ha hAq) (by linarith : 0 ≤ 1 - z 1)]
  have e2 : -(b * Ap) * z 0 + a * Aq * z 1 ≤ c * Aq + b * As := by
    have : -(b * Ap) * z 0 + a * Aq * z 1 = c * Aq * z 1 - b * As * z 2 := by
      rw [← hc]; linear_combination (-b) * hz
    rw [this]
    nlinarith [mul_nonneg (mul_nonneg (by linarith : (0:ℝ) ≤ c) hAq) (by linarith : 0 ≤ 1 - z 1),
      mul_nonneg (mul_nonneg hb hAs) (by linarith : 0 ≤ z 2 + 1)]
  have e3 : -(b * Ap) * z 0 + a * Aq * z 1 ≤ c * Ap + a * As := by
    have : -(b * Ap) * z 0 + a * Aq * z 1 = -(c * Ap) * z 0 + a * As * z 2 := by
      rw [← hc]; linear_combination a * hz
    rw [this]
    nlinarith [mul_nonneg (mul_nonneg (by linarith : (0:ℝ) ≤ c) hAp) (by linarith : 0 ≤ z 0 + 1),
      mul_nonneg (mul_nonneg ha hAs) (by linarith : 0 ≤ 1 - z 2)]
  unfold L1F
  exact le_min (le_min e1 e2) e3

lemma supn_le_one {z : Fin 3 → ℝ} (h0 : |z 0| ≤ 1) (h1 : |z 1| ≤ 1) (h2 : |z 2| ≤ 1) : supn z ≤ 1 :=
  max_le h0 (max_le h1 h2)

lemma vertex1 (hAs : 0 < As) (hP : Ap ≤ Aq + As) (hQ : Aq ≤ Ap + As) :
    ∃ z, dot (linF Ap Aq As) z = 0 ∧ supn z ≤ 1 ∧ dot (wF Ap Aq a b) z = b * Ap + a * Aq := by
  refine ⟨![-1, 1, (Aq - Ap) / As], ?_, ?_, ?_⟩
  · rw [dot_linF]; simp; field_simp; ring
  · apply supn_le_one <;> simp
    rw [abs_div, abs_of_pos hAs, div_le_one hAs, abs_le]; constructor <;> linarith
  · rw [dot_wF]; simp

lemma vertex2 (hAp : 0 < Ap) (hAq : 0 ≤ Aq) (hAs : 0 ≤ As) (hc : a + b = c) (h : Aq + As ≤ Ap) :
    ∃ z, dot (linF Ap Aq As) z = 0 ∧ supn z ≤ 1 ∧ dot (wF Ap Aq a b) z = c * Aq + b * As := by
  refine ⟨![-(Aq + As) / Ap, 1, -1], ?_, ?_, ?_⟩
  · rw [dot_linF]; simp; field_simp; ring
  · apply supn_le_one <;> simp
    rw [abs_div, abs_of_pos hAp, div_le_one hAp, abs_le]; constructor <;> linarith
  · rw [dot_wF]; simp; field_simp; rw [← hc]; ring

lemma vertex3 (hAq : 0 < Aq) (hAp : 0 ≤ Ap) (hAs : 0 ≤ As) (hc : a + b = c) (h : Ap + As ≤ Aq) :
    ∃ z, dot (linF Ap Aq As) z = 0 ∧ supn z ≤ 1 ∧ dot (wF Ap Aq a b) z = c * Ap + a * As := by
  refine ⟨![-1, (Ap + As) / Aq, 1], ?_, ?_, ?_⟩
  · rw [dot_linF]; simp; field_simp; ring
  · apply supn_le_one <;> simp
    rw [abs_div, abs_of_pos hAq, div_le_one hAq, abs_le]; constructor <;> linarith
  · rw [dot_wF]; simp; field_simp; rw [← hc]; ring

/-- The maximum is attained at a vertex of the section. -/
theorem L1F_attained (hAp : 0 < Ap) (hAq : 0 < Aq) (hAs : 0 < As) (ha : 0 < a) (hb : 0 < b)
    (hc : a + b = c) :
    ∃ z, dot (linF Ap Aq As) z = 0 ∧ supn z ≤ 1 ∧ dot (wF Ap Aq a b) z = L1F Ap Aq As a b c := by
  unfold L1F
  set X := b * Ap + a * Aq
  set Y := c * Aq + b * As
  set Z := c * Ap + a * As
  by_cases h1 : X ≤ Y ∧ X ≤ Z
  · rw [min_eq_left h1.1, min_eq_left h1.2]
    apply vertex1 _ _ _ _ _ hAs
    · have : b * Ap ≤ b * (Aq + As) := by have := h1.1; simp only [X, Y] at this; rw [← hc] at this; nlinarith
      exact le_of_mul_le_mul_left this hb
    · have : a * Aq ≤ a * (Ap + As) := by have := h1.2; simp only [X, Z] at this; rw [← hc] at this; nlinarith
      exact le_of_mul_le_mul_left this ha
  by_cases h2 : Y ≤ Z ∧ Y ≤ X
  · rw [min_eq_right h2.2, min_eq_left h2.1]
    apply vertex2 _ _ _ _ _ _ hAp hAq.le hAs.le hc
    have : b * (Aq + As) ≤ b * Ap := by have := h2.2; simp only [X, Y] at this; rw [← hc] at this; nlinarith
    exact le_of_mul_le_mul_left this hb
  have h3 : Z ≤ X ∧ Z ≤ Y := by
    rcases le_total X Y with h | h
    · have : ¬ X ≤ Z := fun h' => h1 ⟨h, h'⟩
      constructor <;> linarith
    · have : ¬ Y ≤ Z := fun h' => h2 ⟨h', h⟩
      constructor <;> linarith
  rw [min_eq_right (le_min h3.1 h3.2)]
  apply vertex3 _ _ _ _ _ _ hAq hAp.le hAs.le hc
  have : a * (Ap + As) ≤ a * Aq := by have := h3.1; simp only [X, Z] at this; rw [← hc] at this; nlinarith
  exact le_of_mul_le_mul_left this ha

lemma v0F_mem (hA : (va : ℝ) * Ap = T * a) (hB : (vb : ℝ) * Aq = T * b) (hC : (vc : ℝ) * As = T * c)
    (hc : a + b = c) : v0F va vb vc ∈ intPlane (linF Ap Aq As) := by
  refine ⟨fun i => ?_, ?_⟩
  · fin_cases i
    · exact ⟨va, by simp [v0F]⟩
    · exact ⟨vb, by simp [v0F]⟩
    · exact ⟨vc, by simp [v0F]⟩
  · rw [dot_linF]; simp [v0F]; linear_combination hA + hB - hC + T * hc

lemma W_v0F (hA : (va : ℝ) * Ap = T * a) (hB : (vb : ℝ) * Aq = T * b) :
    dot (wF Ap Aq a b) (v0F va vb vc) = 0 := by
  rw [dot_wF]; simp [v0F]; linear_combination (-b) * hA + a * hB

lemma v0F_ne (hva : 0 < va) : v0F va vb vc ≠ 0 := by
  intro h; have := congrFun h 0; simp [v0F] at this; omega

/-- Every value of `W` on the lattice is an integer multiple of `Ap Aq As / (g T)`
(cross-product identity, with `g = k Ap + l Aq + m As`). -/
theorem W_mult (k l m : ℤ) (hbez : (k : ℝ) * Ap + l * Aq + m * As = g)
    (hA : (va : ℝ) * Ap = T * a) (hB : (vb : ℝ) * Aq = T * b) (hC : (vc : ℝ) * As = T * c)
    (hc : a + b = c) (ha : a ≠ 0) (x : Fin 3 → ℝ) (hx : x ∈ intPlane (linF Ap Aq As)) :
    ∃ n : ℤ, g * T * dot (wF Ap Aq a b) x = n * (Ap * Aq * As) := by
  obtain ⟨hxi, hlx⟩ := hx
  obtain ⟨X0, hX0⟩ := hxi 0
  obtain ⟨X1, hX1⟩ := hxi 1
  obtain ⟨X2, hX2⟩ := hxi 2
  rw [dot_linF] at hlx
  rw [dot_wF]
  have hlv : Ap * va + Aq * vb - As * vc = 0 := by linear_combination hA + hB - hC + T * hc
  have hWv : -(b * Ap) * va + a * Aq * vb = 0 := by linear_combination (-b) * hA + a * hB
  set d0 : ℝ := x 1 * vc - x 2 * vb with hd0
  set d1 : ℝ := x 2 * va - x 0 * vc with hd1
  set d2 : ℝ := x 0 * vb - x 1 * va with hd2
  have R0 : Ap * d2 + As * d0 = 0 := by rw [hd0, hd2]; linear_combination (vb : ℝ) * hlx - x 1 * hlv
  have R1 : Aq * d2 + As * d1 = 0 := by rw [hd1, hd2]; linear_combination x 0 * hlv - (va : ℝ) * hlx
  refine ⟨k * (X1 * vc - X2 * vb) + l * (X2 * va - X0 * vc) - m * (X0 * vb - X1 * va), ?_⟩
  set n : ℝ := k * d0 + l * d1 - m * d2 with hn
  have hncast : ((k * (X1 * vc - X2 * vb) + l * (X2 * va - X0 * vc) - m * (X0 * vb - X1 * va) : ℤ) : ℝ) = n := by
    rw [hn, hd0, hd1, hd2, hX0, hX1, hX2]; push_cast; ring
  rw [hncast]
  have G : g * d2 = -(n * As) := by
    rw [hn]; linear_combination (-d2) * hbez + (k : ℝ) * R0 + (l : ℝ) * R1
  have Wva : (-(b * Ap) * x 0 + a * Aq * x 1) * va = -(a * Aq * d2) + x 0 * (-(b * Ap) * va + a * Aq * vb) := by
    rw [hd2]; ring
  have key : a * (g * T * (-(b * Ap) * x 0 + a * Aq * x 1)) = a * (n * (Ap * Aq * As)) := by
    calc a * (g * T * (-(b * Ap) * x 0 + a * Aq * x 1))
        = g * Ap * ((-(b * Ap) * x 0 + a * Aq * x 1) * va) := by linear_combination (-(g * (-(b * Ap) * x 0 + a * Aq * x 1))) * hA
      _ = g * Ap * (-(a * Aq * d2)) := by rw [Wva, hWv]; ring
      _ = -(a * Ap * Aq) * (g * d2) := by ring
      _ = a * (n * (Ap * Aq * As)) := by rw [G]; ring
  exact mul_left_cancel₀ ha key

theorem W_ge (k l m : ℤ) (hbez : (k : ℝ) * Ap + l * Aq + m * As = g) (hg : 0 < g) (hT : 0 < T)
    (hP : 0 < Ap * Aq * As)
    (hA : (va : ℝ) * Ap = T * a) (hB : (vb : ℝ) * Aq = T * b) (hC : (vc : ℝ) * As = T * c)
    (hc : a + b = c) (ha : a ≠ 0) (x : Fin 3 → ℝ) (hx : x ∈ intPlane (linF Ap Aq As))
    (hW : dot (wF Ap Aq a b) x ≠ 0) :
    Ap * Aq * As / (g * T) ≤ |dot (wF Ap Aq a b) x| := by
  obtain ⟨n, hn⟩ := W_mult Ap Aq As a b c T g va vb vc k l m hbez hA hB hC hc ha x hx
  have hgT : 0 < g * T := mul_pos hg hT
  have hn0 : n ≠ 0 := by
    rintro rfl; simp at hn; rcases hn with (h | h) | h
    · linarith
    · linarith
    · exact hW h
  have h1 : (1 : ℝ) ≤ |(n : ℝ)| := by
    have := (Int.cast_le (R := ℝ)).mpr (Int.one_le_abs hn0); simpa [Int.cast_abs] using this
  rw [div_le_iff₀ hgT]
  have : |dot (wF Ap Aq a b) x| * (g * T) = |(n : ℝ)| * (Ap * Aq * As) := by
    rw [← abs_of_pos hgT, ← abs_mul, mul_comm, hn, abs_mul, abs_of_pos hP]
  rw [this]; nlinarith

/-- Kernel generation from a Bézout relation for the coordinates of `v0`. -/
theorem gen_v0F (k l m : ℤ) (hbez : k * va + l * vb + m * vc = 1)
    (hlin : linF Ap Aq As ≠ 0) (z0 : Fin 3 → ℝ) (hz0 : dot (linF Ap Aq As) z0 = 0)
    (hWz0 : dot (wF Ap Aq a b) z0 ≠ 0)
    (hv : v0F va vb vc ∈ intPlane (linF Ap Aq As)) (hWv : dot (wF Ap Aq a b) (v0F va vb vc) = 0)
    (hv0 : v0F va vb vc ≠ 0) :
    ∀ y ∈ intPlane (linF Ap Aq As), dot (wF Ap Aq a b) y = 0 → ∃ j : ℤ, y = j • v0F va vb vc := by
  intro y hy hWy
  obtain ⟨r, hr⟩ := kernel_line _ _ z0 y _ hlin hz0 hWz0 hy.2 hWy hv.2 hWv hv0
  obtain ⟨Y0, hY0⟩ := hy.1 0
  obtain ⟨Y1, hY1⟩ := hy.1 1
  obtain ⟨Y2, hY2⟩ := hy.1 2
  have e0 : y 0 = r * va := by rw [hr]; simp [v0F]
  have e1 : y 1 = r * vb := by rw [hr]; simp [v0F]
  have e2 : y 2 = r * vc := by rw [hr]; simp [v0F]
  have hrJ : r = ((k * Y0 + l * Y1 + m * Y2 : ℤ) : ℝ) := by
    have hb : ((k * va + l * vb + m * vc : ℤ) : ℝ) = 1 := by exact_mod_cast hbez
    push_cast at hb ⊢
    rw [← hY0, ← hY1, ← hY2, e0, e1, e2]
    linear_combination (-r) * hb
  refine ⟨k * Y0 + l * Y1 + m * Y2, ?_⟩
  rw [hr, hrJ, Int.cast_smul_eq_zsmul]

/-- Median of three reals. -/
noncomputable def med3 (x y z : ℝ) : ℝ := max (min x y) (min (max x y) z)

lemma med3_spec (x y z : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z) :
    ∃ i₁ : Fin 3, ∀ i ≠ i₁, |(![x, y, z] : Fin 3 → ℝ) i| ≤ med3 x y z := by
  unfold med3
  rcases le_total x y with h1 | h1 <;> rcases le_total y z with h2 | h2 <;>
    rcases le_total x z with h3 | h3
  all_goals first
    | (refine ⟨2, fun i hi => ?_⟩; fin_cases i <;> simp_all [abs_of_nonneg] <;>
        simp only [max_def, min_def] <;> split_ifs <;> linarith)
    | (refine ⟨1, fun i hi => ?_⟩; fin_cases i <;> simp_all [abs_of_nonneg] <;>
        simp only [max_def, min_def] <;> split_ifs <;> linarith)
    | (refine ⟨0, fun i hi => ?_⟩; fin_cases i <;> simp_all [abs_of_nonneg] <;>
        simp only [max_def, min_def] <;> split_ifs <;> linarith)

lemma med3_nonneg (x y z : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) : 0 ≤ med3 x y z :=
  le_trans (le_min hx hy) (le_max_left _ _)

lemma supn_v0F (va vb vc : ℤ) (ha : 0 ≤ va) (hb : 0 ≤ vb) (hc : 0 ≤ vc) :
    supn (v0F va vb vc) = max (va : ℝ) (max (vb : ℝ) vc) := by
  simp [supn, v0F, abs_of_nonneg, ha, hb, hc]

/-- **Family 2, abstract form.** The closed-form data give the sharp bound whenever the A'' bound
computed from them is at most `c0`. Remaining inputs: a lattice point attaining the closed-form `Δ`
(`hu0`) and Bézout relations for `g` and for the coordinates of `v0`. -/
theorem sharp_family2_core (Ap Aq As a b c T g c0 : ℝ) (va vb vc k l m k' l' m' : ℤ)
    (hAp : 0 < Ap) (hAq : 0 < Aq) (hAs : 0 < As) (ha : 0 < a) (hb : 0 < b) (hT : 0 < T) (hg : 0 < g)
    (hc : a + b = c)
    (hA : (va : ℝ) * Ap = T * a) (hB : (vb : ℝ) * Aq = T * b) (hC : (vc : ℝ) * As = T * c)
    (hva : 0 < va) (hvb : 0 < vb) (hvc : 0 < vc)
    (hbez : (k : ℝ) * Ap + l * Aq + m * As = g) (hbez' : k' * va + l' * vb + m' * vc = 1)
    (hu0 : ∃ u ∈ intPlane (linF Ap Aq As), dot (wF Ap Aq a b) u = Ap * Aq * As / (g * T))
    (hc0 : 1 ≤ c0)
    (hineq : (Ap * Aq * As / (g * T)) / L1F Ap Aq As a b c
        + max (va : ℝ) (max (vb : ℝ) vc) * med3 va vb vc / (max (va : ℝ) (max (vb : ℝ) vc) + med3 va vb vc)
        ≤ c0 * max ((Ap * Aq * As / (g * T)) / L1F Ap Aq As a b c) (max (va : ℝ) (max (vb : ℝ) vc))) :
    SharpS c0 (linF Ap Aq As) (wF Ap Aq a b) := by
  obtain ⟨z0, hz0, hz0K, hWz0⟩ := L1F_attained Ap Aq As a b c hAp hAq hAs ha hb hc
  have hcpos : 0 < c := by linarith
  have hL1 : 0 < L1F Ap Aq As a b c := by
    unfold L1F
    exact lt_min (lt_min (by positivity) (by positivity)) (by positivity)
  have hlin : linF Ap Aq As ≠ 0 := by
    intro h; have := congrFun h 0; simp [linF] at this; linarith
  obtain ⟨u0, hu0m, hWu0⟩ := hu0
  have hP : 0 < Ap * Aq * As := by positivity
  have hv := v0F_mem Ap Aq As a b c T va vb vc hA hB hC hc
  have hWv := W_v0F Ap Aq a b T va vb vc hA hB
  have hv0 := v0F_ne va vb vc hva
  obtain ⟨i₁, hi₁⟩ := med3_spec va vb vc (by exact_mod_cast hva.le) (by exact_mod_cast hvb.le)
    (by exact_mod_cast hvc.le)
  have hsup := supn_v0F va vb vc hva.le hvb.le hvc.le
  refine sharpS_of_A2data (linF Ap Aq As) (wF Ap Aq a b) (v0F va vb vc) z0 u0
    (L1F Ap Aq As a b c) (Ap * Aq * As / (g * T)) c0 (med3 va vb vc) i₁ hlin hz0 hz0K hWz0 hL1
    hu0m hWu0 (by positivity)
    (fun z hz hzK => L1F_upper Ap Aq As a b c hAp.le hAq.le hAs.le ha.le hb.le hc z hz hzK)
    (fun x hx hW => W_ge Ap Aq As a b c T g va vb vc k l m hbez hg hT hP hA hB hC hc ha.ne' x hx hW)
    hv hWv hv0
    (gen_v0F Ap Aq As a b va vb vc k' l' m' hbez' hlin z0 hz0 (by rw [hWz0]; exact hL1.ne') hv hWv hv0)
    (med3_nonneg _ _ _ (by exact_mod_cast hva.le) (by exact_mod_cast hvb.le))
    (fun i hi => by simpa [v0F] using hi₁ i hi) hc0 (by rw [hsup]; exact hineq)

/-- As `sharp_family2_core`, with the A'' inequality required only in case (ii). -/
theorem sharp_family2_core_ii (Ap Aq As a b c T g c0 : ℝ) (va vb vc k l m k' l' m' : ℤ)
    (hAp : 0 < Ap) (hAq : 0 < Aq) (hAs : 0 < As) (ha : 0 < a) (hb : 0 < b) (hT : 0 < T) (hg : 0 < g)
    (hc : a + b = c)
    (hA : (va : ℝ) * Ap = T * a) (hB : (vb : ℝ) * Aq = T * b) (hC : (vc : ℝ) * As = T * c)
    (hva : 0 < va) (hvb : 0 < vb) (hvc : 0 < vc)
    (hbez : (k : ℝ) * Ap + l * Aq + m * As = g) (hbez' : k' * va + l' * vb + m' * vc = 1)
    (hu0 : ∃ u ∈ intPlane (linF Ap Aq As), dot (wF Ap Aq a b) u = Ap * Aq * As / (g * T))
    (hc0 : 1 ≤ c0)
    (hineq : (∀ x ∈ intPlane (linF Ap Aq As), dot (wF Ap Aq a b) x ≠ 0 → supn (v0F va vb vc) < supn x) →
      (Ap * Aq * As / (g * T)) / L1F Ap Aq As a b c
        + max (va : ℝ) (max (vb : ℝ) vc) * med3 va vb vc / (max (va : ℝ) (max (vb : ℝ) vc) + med3 va vb vc)
        ≤ c0 * max ((Ap * Aq * As / (g * T)) / L1F Ap Aq As a b c) (max (va : ℝ) (max (vb : ℝ) vc))) :
    SharpS c0 (linF Ap Aq As) (wF Ap Aq a b) := by
  obtain ⟨z0, hz0, hz0K, hWz0⟩ := L1F_attained Ap Aq As a b c hAp hAq hAs ha hb hc
  have hcpos : 0 < c := by linarith
  have hL1 : 0 < L1F Ap Aq As a b c := by
    unfold L1F
    exact lt_min (lt_min (by positivity) (by positivity)) (by positivity)
  have hlin : linF Ap Aq As ≠ 0 := by
    intro h; have := congrFun h 0; simp [linF] at this; linarith
  obtain ⟨u0, hu0m, hWu0⟩ := hu0
  have hP : 0 < Ap * Aq * As := by positivity
  have hv := v0F_mem Ap Aq As a b c T va vb vc hA hB hC hc
  have hWv := W_v0F Ap Aq a b T va vb vc hA hB
  have hv0 := v0F_ne va vb vc hva
  obtain ⟨i₁, hi₁⟩ := med3_spec va vb vc (by exact_mod_cast hva.le) (by exact_mod_cast hvb.le)
    (by exact_mod_cast hvc.le)
  have hsup := supn_v0F va vb vc hva.le hvb.le hvc.le
  refine sharpS_of_A2data_ii (linF Ap Aq As) (wF Ap Aq a b) (v0F va vb vc) z0 u0
    (L1F Ap Aq As a b c) (Ap * Aq * As / (g * T)) c0 (med3 va vb vc) i₁ hlin hz0 hz0K hWz0 hL1
    hu0m hWu0 (by positivity)
    (fun z hz hzK => L1F_upper Ap Aq As a b c hAp.le hAq.le hAs.le ha.le hb.le hc z hz hzK)
    (fun x hx hW => W_ge Ap Aq As a b c T g va vb vc k l m hbez hg hT hP hA hB hC hc ha.ne' x hx hW)
    hv hWv hv0
    (gen_v0F Ap Aq As a b va vb vc k' l' m' hbez' hlin z0 hz0 (by rw [hWz0]; exact hL1.ne') hv hWv hv0)
    (med3_nonneg _ _ _ (by exact_mod_cast hva.le) (by exact_mod_cast hvb.le))
    (fun i hi => by simpa [v0F] using hi₁ i hi) hc0 (fun h => by rw [hsup]; exact hineq h)

end core

/-! ## Family 2 over ℕ: the closed-form data and the reduction of `ClassBHyp` -/

section nat
open R106.Bridge R106.Family2

/-- `T = lcm(α/gcd(α,p), β/gcd(β,q), γ/gcd(γ,s))`. -/
def TF (p q s α β γ : ℕ) : ℕ :=
  Nat.lcm (Nat.lcm (α / Nat.gcd α p) (β / Nat.gcd β q)) (γ / Nat.gcd γ s)
/-- `g = gcd(α p^(α-1), β q^(β-1), γ s^(γ-1))`. -/
def gF (p q s α β γ : ℕ) : ℕ :=
  Nat.gcd (Nat.gcd (α * p ^ (α - 1)) (β * q ^ (β - 1))) (γ * s ^ (γ - 1))
/-- The coordinates of the closed-form `v₀ = T (p/α, q/β, s/γ)`. -/
def vaF (p q s α β γ : ℕ) : ℕ := TF p q s α β γ * p / α
def vbF (p q s α β γ : ℕ) : ℕ := TF p q s α β γ * q / β
def vcF (p q s α β γ : ℕ) : ℕ := TF p q s α β γ * s / γ

/-- The closed-form `Δ = Ap Aq As/(g T)` (in Pasten's units for `w`). -/
noncomputable def DeltaCF (p q s α β γ : ℕ) : ℝ :=
  ((α * p ^ (α - 1) * (β * q ^ (β - 1)) * (γ * s ^ (γ - 1)) : ℕ) : ℝ) /
    ((gF p q s α β γ : ℝ) * (TF p q s α β γ : ℝ))
/-- The closed-form `L₁` (minimum of the three weak-duality values). -/
noncomputable def L1CF (p q s α β γ : ℕ) : ℝ :=
  L1F ((α * p ^ (α - 1) : ℕ) : ℝ) ((β * q ^ (β - 1) : ℕ) : ℝ) ((γ * s ^ (γ - 1) : ℕ) : ℝ)
    ((p ^ α : ℕ) : ℝ) ((q ^ β : ℕ) : ℝ) ((s ^ γ : ℕ) : ℝ)
/-- `‖v₀‖` and the median coordinate. -/
noncomputable def sig1CF (p q s α β γ : ℕ) : ℝ :=
  max (vaF p q s α β γ : ℝ) (max (vbF p q s α β γ : ℝ) (vcF p q s α β γ : ℝ))
noncomputable def sig2CF (p q s α β γ : ℕ) : ℝ :=
  med3 (vaF p q s α β γ : ℝ) (vbF p q s α β γ : ℝ) (vcF p q s α β γ : ℝ)

/-- The two closed-form facts: `v₀` is primitive, and `Δ` is attained. Originally hypotheses; both are
now proved for every family-2 triple (`Prim.lean`: `v0_primitive`; `Attain.lean`: `closedF2Facts_holds`). -/
def ClosedF2Facts (p q s α β γ : ℕ) : Prop :=
  Nat.gcd (Nat.gcd (vaF p q s α β γ) (vbF p q s α β γ)) (vcF p q s α β γ) = 1 ∧
  ∃ u ∈ intPlane (linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s]),
    dot (wP (p ^ α) (q ^ β) ![p, q, s]) u = DeltaCF p q s α β γ

/-- The A'' inequality in closed form: `L* + σ₁σ₂/(σ₁+σ₂) ≤ c0 · max(L*, σ₁)`. Pure arithmetic in
`p, q, s, α, β, γ`; this is what the F5 reduction and computation establish for class (b). -/
def F5Ineq (c0 : ℝ) (p q s α β γ : ℕ) : Prop :=
  DeltaCF p q s α β γ / L1CF p q s α β γ
      + sig1CF p q s α β γ * sig2CF p q s α β γ / (sig1CF p q s α β γ + sig2CF p q s α β γ)
    ≤ c0 * max (DeltaCF p q s α β γ / L1CF p q s α β γ) (sig1CF p q s α β γ)

/-- The residual of `ClassBHyp` after this file: closed-form facts and the A'' inequality. -/
def ClassBRed : Prop :=
  ∀ p q s α β γ : ℕ, p.Prime → q.Prime → s.Prime → p ≠ q → p ≠ s → q ≠ s →
    1 ≤ α → 1 ≤ β → 1 ≤ γ → p ^ α + q ^ β = s ^ γ →
    ¬ ((α = 1 ∧ β = 1) ∨ (α = 1 ∧ γ = 1) ∨ (β = 1 ∧ γ = 1)) →
    ClosedF2Facts p q s α β γ ∧ F5Ineq (819 / 704) p q s α β γ

lemma div_gcd_pos {e P : ℕ} (he : 1 ≤ e) : 0 < e / Nat.gcd e P :=
  Nat.div_pos (Nat.gcd_le_left P he) (Nat.gcd_pos_of_pos_left P he)

lemma TF_pos (p q s α β γ : ℕ) (hα : 1 ≤ α) (hβ : 1 ≤ β) (hγ : 1 ≤ γ) : 0 < TF p q s α β γ :=
  Nat.lcm_pos (Nat.lcm_pos (div_gcd_pos hα) (div_gcd_pos hβ)) (div_gcd_pos hγ)

lemma dvd_T_mul {e P T : ℕ} (he : 1 ≤ e) (hT : e / Nat.gcd e P ∣ T) : e ∣ T * P := by
  have h1 : e = e / Nat.gcd e P * Nat.gcd e P := (Nat.div_mul_cancel (Nat.gcd_dvd_left e P)).symm
  rw [h1]; exact mul_dvd_mul hT (Nat.gcd_dvd_right e P)

lemma v_mul {e P T : ℕ} (he : 1 ≤ e) (hT : e / Nat.gcd e P ∣ T) :
    T * P / e * (e * P ^ (e - 1)) = T * P ^ e := by
  have h := Nat.div_mul_cancel (dvd_T_mul he hT)
  calc T * P / e * (e * P ^ (e - 1)) = (T * P / e * e) * P ^ (e - 1) := by ring
    _ = T * P * P ^ (e - 1) := by rw [h]
    _ = T * P ^ e := by
      rw [mul_assoc, ← pow_succ']; congr 2; omega

lemma v_pos {e P T : ℕ} (he : 1 ≤ e) (hP : 0 < P) (hT0 : 0 < T) (hT : e / Nat.gcd e P ∣ T) :
    0 < T * P / e :=
  Nat.div_pos (Nat.le_of_dvd (Nat.mul_pos hT0 hP) (dvd_T_mul he hT)) he

lemma bezout3 (x y z : ℕ) : ∃ k l m : ℤ,
    (k : ℤ) * x + l * y + m * z = (Nat.gcd (Nat.gcd x y) z : ℤ) := by
  refine ⟨Nat.gcdA x y * Nat.gcdA (Nat.gcd x y) z, Nat.gcdB x y * Nat.gcdA (Nat.gcd x y) z,
    Nat.gcdB (Nat.gcd x y) z, ?_⟩
  rw [Nat.gcd_eq_gcd_ab (Nat.gcd x y) z, Nat.gcd_eq_gcd_ab x y]; ring

/-- **Per triple.** For any family-2 triple, the closed-form facts and the closed-form A''
inequality with `c0 ≥ 1` give the sharp bound `SharpS c0` for Pasten's `lin`, `w`. -/
theorem sharp_family2_of_closed (c0 : ℝ) (hc0 : 1 ≤ c0) {p q s α β γ : ℕ} (hp : p.Prime) (hq : q.Prime)
    (hs : s.Prime) (hpq : p ≠ q) (hps : p ≠ s) (hqs : q ≠ s) (hα : 1 ≤ α) (hβ : 1 ≤ β)
    (hγ : 1 ≤ γ) (hsum : p ^ α + q ^ β = s ^ γ) (hF : ClosedF2Facts p q s α β γ)
    (hineq : F5Ineq c0 p q s α β γ) :
    SharpS c0 (linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s]) (wP (p ^ α) (q ^ β) ![p, q, s]) := by
  obtain ⟨hprim, hu0⟩ := hF
  have hlin := linP_family2 hp hq hs hpq hps hqs hα hβ hγ
  have hw := wP_family2 γ hp hq hpq hps hqs hα hβ
  rw [hlin, hw] at hu0 ⊢
  set T := TF p q s α β γ with hTdef
  have hT0 : 0 < T := TF_pos p q s α β γ hα hβ hγ
  have hTa : α / Nat.gcd α p ∣ T := (Nat.dvd_lcm_left _ _).trans (Nat.dvd_lcm_left _ _)
  have hTb : β / Nat.gcd β q ∣ T := (Nat.dvd_lcm_right _ _).trans (Nat.dvd_lcm_left _ _)
  have hTc : γ / Nat.gcd γ s ∣ T := Nat.dvd_lcm_right _ _
  have hA := v_mul hα hTa
  have hB := v_mul hβ hTb
  have hC := v_mul hγ hTc
  have hlin2 : lin2 p q s α β γ = linF ((α * p ^ (α - 1) : ℕ) : ℝ) ((β * q ^ (β - 1) : ℕ) : ℝ)
      ((γ * s ^ (γ - 1) : ℕ) : ℝ) := by
    funext i; fin_cases i <;> simp [lin2, linF]
  have hw2 : w2 p q s α β γ = wF ((α * p ^ (α - 1) : ℕ) : ℝ) ((β * q ^ (β - 1) : ℕ) : ℝ)
      ((p ^ α : ℕ) : ℝ) ((q ^ β : ℕ) : ℝ) := by
    funext i; fin_cases i <;> simp [w2, wF]
  rw [hlin2, hw2] at hu0 ⊢
  obtain ⟨k, l, m, hbez⟩ := bezout3 (α * p ^ (α - 1)) (β * q ^ (β - 1)) (γ * s ^ (γ - 1))
  obtain ⟨k', l', m', hbez'⟩ := bezout3 (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ)
  rw [hprim] at hbez'
  have hp0 := hp.pos; have hq0 := hq.pos; have hs0 := hs.pos
  have hApos : 0 < α * p ^ (α - 1) := Nat.mul_pos hα (pow_pos hp0 _)
  have hBpos : 0 < β * q ^ (β - 1) := Nat.mul_pos hβ (pow_pos hq0 _)
  have hCpos : 0 < γ * s ^ (γ - 1) := Nat.mul_pos hγ (pow_pos hs0 _)
  refine sharp_family2_core _ _ _ _ _ ((s ^ γ : ℕ) : ℝ) (T : ℝ) (gF p q s α β γ : ℝ) c0
    (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ) k l m k' l' m'
    (by exact_mod_cast hApos) (by exact_mod_cast hBpos) (by exact_mod_cast hCpos)
    (by exact_mod_cast pow_pos hp0 α) (by exact_mod_cast pow_pos hq0 β) (by exact_mod_cast hT0)
    (by exact_mod_cast Nat.gcd_pos_of_pos_right _ hCpos)
    (by exact_mod_cast hsum)
    (by have := congrArg (fun n : ℕ => (n : ℝ)) hA; push_cast at this ⊢; simpa [vaF] using this)
    (by have := congrArg (fun n : ℕ => (n : ℝ)) hB; push_cast at this ⊢; simpa [vbF] using this)
    (by have := congrArg (fun n : ℕ => (n : ℝ)) hC; push_cast at this ⊢; simpa [vcF] using this)
    (by exact_mod_cast v_pos hα hp0 hT0 hTa) (by exact_mod_cast v_pos hβ hq0 hT0 hTb)
    (by exact_mod_cast v_pos hγ hs0 hT0 hTc)
    (by have := congrArg (fun n : ℤ => (n : ℝ)) hbez; push_cast at this ⊢; simpa [gF] using this)
    (by exact_mod_cast hbez')
    (by simpa [DeltaCF] using hu0)
    hc0
    (by simpa [F5Ineq, DeltaCF, L1CF, sig1CF, sig2CF] using hineq)

/-- Case (ii) for the closed-form `v₀` of a family-2 triple, on Pasten's plane: every lattice point
with `W ≠ 0` is strictly longer than `v₀`. (Exactly the case in which Theorem A'' is used.) -/
def CaseIIP (p q s α β γ : ℕ) : Prop :=
  ∀ x ∈ intPlane (linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s]), dot (wP (p ^ α) (q ^ β) ![p, q, s]) x ≠ 0 →
    supn (v0F (vaF p q s α β γ : ℤ) (vbF p q s α β γ : ℤ) (vcF p q s α β γ : ℤ)) < supn x

/-- **Per triple, case (ii) only.** As `sharp_family2_of_closed`, but the closed-form A''
inequality is only assumed when `CaseIIP` holds; with `c0 ≥ 1` this gives the sharp bound
`SharpS c0` for Pasten's `lin`, `w`. -/
theorem sharp_family2_of_closed_ii (c0 : ℝ) (hc0 : 1 ≤ c0) {p q s α β γ : ℕ} (hp : p.Prime) (hq : q.Prime)
    (hs : s.Prime) (hpq : p ≠ q) (hps : p ≠ s) (hqs : q ≠ s) (hα : 1 ≤ α) (hβ : 1 ≤ β)
    (hγ : 1 ≤ γ) (hsum : p ^ α + q ^ β = s ^ γ) (hF : ClosedF2Facts p q s α β γ)
    (hineq : CaseIIP p q s α β γ → F5Ineq c0 p q s α β γ) :
    SharpS c0 (linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s]) (wP (p ^ α) (q ^ β) ![p, q, s]) := by
  obtain ⟨hprim, hu0⟩ := hF
  have hlin := linP_family2 hp hq hs hpq hps hqs hα hβ hγ
  have hw := wP_family2 γ hp hq hpq hps hqs hα hβ
  unfold CaseIIP at hineq
  rw [hlin, hw] at hu0 hineq ⊢
  set T := TF p q s α β γ with hTdef
  have hT0 : 0 < T := TF_pos p q s α β γ hα hβ hγ
  have hTa : α / Nat.gcd α p ∣ T := (Nat.dvd_lcm_left _ _).trans (Nat.dvd_lcm_left _ _)
  have hTb : β / Nat.gcd β q ∣ T := (Nat.dvd_lcm_right _ _).trans (Nat.dvd_lcm_left _ _)
  have hTc : γ / Nat.gcd γ s ∣ T := Nat.dvd_lcm_right _ _
  have hA := v_mul hα hTa
  have hB := v_mul hβ hTb
  have hC := v_mul hγ hTc
  have hlin2 : lin2 p q s α β γ = linF ((α * p ^ (α - 1) : ℕ) : ℝ) ((β * q ^ (β - 1) : ℕ) : ℝ)
      ((γ * s ^ (γ - 1) : ℕ) : ℝ) := by
    funext i; fin_cases i <;> simp [lin2, linF]
  have hw2 : w2 p q s α β γ = wF ((α * p ^ (α - 1) : ℕ) : ℝ) ((β * q ^ (β - 1) : ℕ) : ℝ)
      ((p ^ α : ℕ) : ℝ) ((q ^ β : ℕ) : ℝ) := by
    funext i; fin_cases i <;> simp [w2, wF]
  rw [hlin2, hw2] at hu0 hineq ⊢
  obtain ⟨k, l, m, hbez⟩ := bezout3 (α * p ^ (α - 1)) (β * q ^ (β - 1)) (γ * s ^ (γ - 1))
  obtain ⟨k', l', m', hbez'⟩ := bezout3 (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ)
  rw [hprim] at hbez'
  have hp0 := hp.pos; have hq0 := hq.pos; have hs0 := hs.pos
  have hApos : 0 < α * p ^ (α - 1) := Nat.mul_pos hα (pow_pos hp0 _)
  have hBpos : 0 < β * q ^ (β - 1) := Nat.mul_pos hβ (pow_pos hq0 _)
  have hCpos : 0 < γ * s ^ (γ - 1) := Nat.mul_pos hγ (pow_pos hs0 _)
  refine sharp_family2_core_ii _ _ _ _ _ ((s ^ γ : ℕ) : ℝ) (T : ℝ) (gF p q s α β γ : ℝ) c0
    (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ) k l m k' l' m'
    (by exact_mod_cast hApos) (by exact_mod_cast hBpos) (by exact_mod_cast hCpos)
    (by exact_mod_cast pow_pos hp0 α) (by exact_mod_cast pow_pos hq0 β) (by exact_mod_cast hT0)
    (by exact_mod_cast Nat.gcd_pos_of_pos_right _ hCpos)
    (by exact_mod_cast hsum)
    (by have := congrArg (fun n : ℕ => (n : ℝ)) hA; push_cast at this ⊢; simpa [vaF] using this)
    (by have := congrArg (fun n : ℕ => (n : ℝ)) hB; push_cast at this ⊢; simpa [vbF] using this)
    (by have := congrArg (fun n : ℕ => (n : ℝ)) hC; push_cast at this ⊢; simpa [vcF] using this)
    (by exact_mod_cast v_pos hα hp0 hT0 hTa) (by exact_mod_cast v_pos hβ hq0 hT0 hTb)
    (by exact_mod_cast v_pos hγ hs0 hT0 hTc)
    (by have := congrArg (fun n : ℤ => (n : ℝ)) hbez; push_cast at this ⊢; simpa [gF] using this)
    (by exact_mod_cast hbez')
    (by simpa [DeltaCF] using hu0)
    hc0
    (fun h => by simpa [F5Ineq, DeltaCF, L1CF, sig1CF, sig2CF] using hineq h)

/-- `ClassBHyp` reduces to the closed-form facts plus the closed-form A'' inequality. -/
theorem classB_of_red (H : ClassBRed) : ClassBHyp := by
  intro p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum hnot
  obtain ⟨hF, hineq⟩ := H p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum hnot
  exact sharp_family2_of_closed (819 / 704) (by norm_num) hp hq hs hpq hps hqs hα hβ hγ hsum hF hineq

/-- **Non-vacuity / concrete instance.** `2 + 5² = 3³` is in class (b); every hypothesis is checked,
so the sharp bound holds for it with no residual assumption. -/
theorem sharp_2_25_27 :
    SharpS (819 / 704) (linP (2 ^ 1) (5 ^ 2) (3 ^ 3) ![2, 5, 3]) (wP (2 ^ 1) (5 ^ 2) ![2, 5, 3]) := by
  have h2 : Nat.Prime 2 := by norm_num
  have h5 : Nat.Prime 5 := by norm_num
  have h3 : Nat.Prime 3 := by norm_num
  have hT : TF 2 5 3 1 2 3 = 2 := by decide
  have hg : gF 2 5 3 1 2 3 = 1 := by decide
  refine sharp_family2_of_closed (819 / 704) (by norm_num) h2 h5 h3 (by norm_num) (by norm_num)
    (by norm_num) le_rfl (by norm_num) (by norm_num) (by norm_num) ⟨?_, ?_⟩ ?_
  · simp [vaF, vbF, vcF, hT]
  · rw [linP_family2 h2 h5 h3 (by norm_num) (by norm_num) (by norm_num) le_rfl (by norm_num) (by norm_num),
      wP_family2 3 h2 h5 (by norm_num) (by norm_num) (by norm_num) le_rfl (by norm_num)]
    refine ⟨![-3, 3, 1], ⟨fun i => ?_, ?_⟩, ?_⟩
    · fin_cases i
      · exact ⟨-3, by simp⟩
      · exact ⟨3, by simp⟩
      · exact ⟨1, by simp⟩
    · rw [dot_lin2]; norm_num
    · rw [dot_w2, DeltaCF, hT, hg]; norm_num
  · simp only [F5Ineq, DeltaCF, L1CF, L1F, sig1CF, sig2CF, med3, vaF, vbF, vcF, hT, hg]
    norm_num

/-- **Top-level theorem with the family-2 geometry discharged.** Same conclusion as `Top.c3_eq`,
CONDITIONAL on `Fam1Hyp` (F4) and `ClassBRed` (closed-form primitivity of `v₀`, attainment of the
closed-form `Δ`, and the closed-form A'' inequality for class (b)). -/
theorem c3_eq_red (H1 : Fam1Hyp) (H2 : ClassBRed) :
    (∀ (a b c : ℕ), 0 < a → 0 < b → a + b = c → Nat.Coprime a b →
      (a * b * c).primeFactors.card = 3 → ∀ (P : Fin 3 → ℕ), Function.Injective P →
      (∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) →
      SharpS (819 / 704) (linP a b c P) (wP a b P)) ∧
    (∀ c0 : ℝ, c0 < 819 / 704 → ∃ (a b c : ℕ) (P : Fin 3 → ℕ),
      0 < a ∧ 0 < b ∧ a + b = c ∧ Nat.Coprime a b ∧ (a * b * c).primeFactors.card = 3 ∧
      Function.Injective P ∧ (∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) ∧
      ¬ SharpS c0 (linP a b c P) (wP a b P)) :=
  c3_eq H1 (classB_of_red H2)

end nat

end R106.ClosedF2
