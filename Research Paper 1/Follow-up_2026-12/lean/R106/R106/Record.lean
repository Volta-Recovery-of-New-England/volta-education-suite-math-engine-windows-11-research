import Mathlib
import R106.Family1
import R106.Bridge

/-!
# The record triple `1 + 2047 = 2048`: ratio exactly `819/704`

Follow-up v1 (2026-12). `2047 = 23 · 89`, `2048 = 2^11`: family (1b) with `q = 23`, `r = 89`,
`s = 2`, `β = ρ = 1`, `σ = 11`. Pasten's vectors are `lin = (89, 23, -11264)` and
`w = (89, 23, 0)`, so on the plane `W(x) = 89 x₀ + 23 x₁ = 11264 x₂`.

All four quantities are computed exactly, each as "attained" plus "optimal":

* `Δ = 11264`: every `W` value on `Λ` is a multiple of `11264`, and `11264` is attained;
* `L₁ = 112`: `W z ≤ 112` on the section `{lin·z = 0, ‖z‖∞ ≤ 1}`, attained at `(1, 1, 112/11264)`;
* `M = 117`: every `x ∈ Λ` with `W x ≠ 0` has `‖x‖∞ ≥ 117`, attained at `(117, 37, 1)`;
* `λ₁ = 89`: every nonzero `x ∈ Λ` has `‖x‖∞ ≥ 89`, attained at `(23, -89, 0)`.

Hence `L* = Δ/L₁ = 704/7` and the ratio is `M / max(L*, λ₁) = 117 · 7/704 = 819/704 > 1`.
Together with Theorem S (`theoremS_omega3'`), the best constant `c₃` with
`M ≤ c₃ · max(L*, λ₁)` for all ω = 3 triples satisfies `819/704 ≤ c₃ ≤ 3/2`.
The finite arithmetic is done by `omega` (kernel-checked, no compiled evaluation).
-/

namespace R106.Record

open R106.GeomThree R106.TheoremSFull R106.Bridge

/-- `lin` for `1 + 2047 = 2048`, ordering `![23, 89, 2]`. -/
noncomputable def linR : Fin 3 → ℝ := ![89, 23, -11264]

/-- `w` for `1 + 2047 = 2048`. -/
noncomputable def wR : Fin 3 → ℝ := ![89, 23, 0]

lemma dot_linR (x : Fin 3 → ℝ) : dot linR x = 89 * x 0 + 23 * x 1 - 11264 * x 2 := by
  simp [dot, linR]; ring

lemma dot_wR (x : Fin 3 → ℝ) : dot wR x = 89 * x 0 + 23 * x 1 := by
  simp [dot, wR]

/-- Pasten's `lin` for the triple is `linR`. -/
theorem linP_record : linP 1 2047 2048 ![23, 89, 2] = linR := by
  have h := R106.Bridge.linP_family1b (q := 23) (r := 89) (s := 2) (β := 1) (ρ := 1) (σ := 11)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    le_rfl le_rfl (by norm_num)
  norm_num at h
  rw [h]
  funext i; fin_cases i <;> simp [R106.Family1.lin1b, linR] <;> norm_num

/-- Pasten's `w` for the triple is `wR`. -/
theorem wP_record : wP 1 2047 ![23, 89, 2] = wR := by
  have h := R106.Bridge.wP_family1b (q := 23) (r := 89) (s := 2) (β := 1) (ρ := 1)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) le_rfl le_rfl
  norm_num at h
  rw [h]
  funext i; fin_cases i <;> simp [R106.Family1.w1b, wR]

/-- Integer coordinates of a point of `Λ`, and the plane equation over `ℤ`. -/
lemma int_coords {x : Fin 3 → ℝ} (hx : x ∈ intPlane linR) :
    ∃ k0 k1 k2 : ℤ, x 0 = k0 ∧ x 1 = k1 ∧ x 2 = k2 ∧ 89 * k0 + 23 * k1 = 11264 * k2 := by
  obtain ⟨k0, h0⟩ := hx.1 0
  obtain ⟨k1, h1⟩ := hx.1 1
  obtain ⟨k2, h2⟩ := hx.1 2
  refine ⟨k0, k1, k2, h0, h1, h2, ?_⟩
  have := hx.2
  rw [dot_linR, h0, h1, h2] at this
  have : ((89 * k0 + 23 * k1 - 11264 * k2 : ℤ) : ℝ) = 0 := by push_cast; linarith
  have := (Int.cast_eq_zero).mp this
  linarith

/-- If `‖x‖∞ < t + 1` for an integer point, every coordinate is at most `t` in absolute value. -/
lemma coord_bound {x : Fin 3 → ℝ} {k : ℤ} (i : Fin 3) (hk : x i = k) (t : ℤ)
    (h : supn x < (t : ℝ) + 1) : -t ≤ k ∧ k ≤ t := by
  have h1 : |(k : ℝ)| < (t : ℝ) + 1 := hk ▸ lt_of_le_of_lt (abs_le_supn x i) h
  have h2 : |k| < t + 1 := by exact_mod_cast h1
  constructor <;> [skip; skip] <;> cases abs_lt.mp h2 <;> omega

/-- Every point of `Λ` is `k₂ · (117, 37, 1) + t · (23, -89, 0)`. -/
lemma basis_rep (k0 k1 k2 : ℤ) (he : 89 * k0 + 23 * k1 = 11264 * k2) :
    ∃ t : ℤ, k0 = 117 * k2 + 23 * t ∧ k1 = 37 * k2 - 89 * t := by
  have h1 : (23 : ℤ) ∣ 89 * (k0 - 117 * k2) := ⟨37 * k2 - k1, by linarith⟩
  have hc : IsCoprime (23 : ℤ) 89 := by
    rw [Int.isCoprime_iff_gcd_eq_one]; rfl
  obtain ⟨t, ht⟩ := hc.dvd_of_dvd_mul_left h1
  exact ⟨t, by linarith, by linarith⟩

/-- **`W(Λ) ⊆ 11264 ℤ`.** -/
theorem W_mult (x : Fin 3 → ℝ) (hx : x ∈ intPlane linR) : ∃ k : ℤ, dot wR x = 11264 * k := by
  obtain ⟨k0, k1, k2, h0, h1, h2, he⟩ := int_coords hx
  refine ⟨k2, ?_⟩
  rw [dot_wR, h0, h1]
  have : ((89 * k0 + 23 * k1 : ℤ) : ℝ) = ((11264 * k2 : ℤ) : ℝ) := by rw [he]
  push_cast at this; linarith

/-- The point `(117, 37, 1)`. -/
noncomputable def xM : Fin 3 → ℝ := ![117, 37, 1]

lemma xM_mem : xM ∈ intPlane linR :=
  ⟨fun i => by fin_cases i
               · exact ⟨117, by simp [xM]⟩
               · exact ⟨37, by simp [xM]⟩
               · exact ⟨1, by simp [xM]⟩,
   by rw [dot_linR]; simp [xM]; norm_num⟩

lemma xM_W : dot wR xM = 11264 := by rw [dot_wR]; simp [xM]; norm_num

lemma xM_supn : supn xM = 117 := by
  simp [supn, xM]; norm_num

/-- **`Δ = 11264`**: attained. -/
theorem delta_attained : ∃ u ∈ intPlane linR, dot wR u = 11264 := ⟨xM, xM_mem, xM_W⟩

/-- **`M ≥ 117`.** -/
theorem M_lower (x : Fin 3 → ℝ) (hx : x ∈ intPlane linR) (hW : dot wR x ≠ 0) :
    117 ≤ supn x := by
  obtain ⟨k0, k1, k2, h0, h1, h2, he⟩ := int_coords hx
  have hk2 : k2 ≠ 0 := by
    rintro rfl
    apply hW
    rw [dot_wR, h0, h1]
    have : ((89 * k0 + 23 * k1 : ℤ) : ℝ) = 0 := by rw [he]; simp
    push_cast at this; linarith
  by_contra hlt
  push Not at hlt
  have hlt' : supn x < ((116 : ℤ) : ℝ) + 1 := by push_cast; linarith
  obtain ⟨a0, b0⟩ := coord_bound 0 h0 116 hlt'
  obtain ⟨a1, b1⟩ := coord_bound 1 h1 116 hlt'
  obtain ⟨a2, b2⟩ := coord_bound 2 h2 116 hlt'
  obtain ⟨t, rfl, rfl⟩ := basis_rep k0 k1 k2 he
  have hk : k2 = 1 ∨ k2 = -1 := by omega
  rcases hk with rfl | rfl <;> omega

/-- **`M = 117`**: attained with `W ≠ 0`. -/
theorem M_attained : ∃ x ∈ intPlane linR, dot wR x ≠ 0 ∧ supn x = 117 :=
  ⟨xM, xM_mem, by rw [xM_W]; norm_num, xM_supn⟩

/-- The kernel vector `(23, -89, 0)`. -/
noncomputable def v0 : Fin 3 → ℝ := ![23, -89, 0]

lemma v0_mem : v0 ∈ intPlane linR :=
  ⟨fun i => by fin_cases i
               · exact ⟨23, by simp [v0]⟩
               · exact ⟨-89, by simp [v0]⟩
               · exact ⟨0, by simp [v0]⟩,
   by rw [dot_linR]; simp [v0]; norm_num⟩

/-- **`λ₁ ≥ 89`.** -/
theorem lam_lower (y : Fin 3 → ℝ) (hy : y ∈ intPlane linR) (hne : y ≠ 0) : 89 ≤ supn y := by
  obtain ⟨k0, k1, k2, h0, h1, h2, he⟩ := int_coords hy
  have hnz : k0 ≠ 0 ∨ k1 ≠ 0 ∨ k2 ≠ 0 := by
    by_contra h
    push Not at h
    obtain ⟨e0, e1, e2⟩ := h
    apply hne
    funext i; fin_cases i
    · simp [h0, e0]
    · simp [h1, e1]
    · simp [h2, e2]
  by_contra hlt
  push Not at hlt
  have hlt' : supn y < ((88 : ℤ) : ℝ) + 1 := by push_cast; linarith
  obtain ⟨a0, b0⟩ := coord_bound 0 h0 88 hlt'
  obtain ⟨a1, b1⟩ := coord_bound 1 h1 88 hlt'
  obtain ⟨a2, b2⟩ := coord_bound 2 h2 88 hlt'
  obtain ⟨t, rfl, rfl⟩ := basis_rep k0 k1 k2 he
  have hk : k2 = 0 := by omega
  subst hk
  omega

/-- **`λ₁ = 89`**: attained. -/
theorem lam_attained : ∃ y ∈ intPlane linR, y ≠ 0 ∧ supn y = 89 := by
  refine ⟨v0, v0_mem, ?_, ?_⟩
  · intro h
    have := congrFun h 0
    simp [v0] at this
  · simp [supn, v0]; norm_num

/-- **`L₁ ≤ 112`** on the section. -/
theorem L1_upper (z : Fin 3 → ℝ) (_hz : dot linR z = 0) (hzK : supn z ≤ 1) :
    dot wR z ≤ 112 := by
  rw [dot_wR]
  have h0 := (abs_le.mp (le_trans (abs_le_supn z 0) hzK)).2
  have h1 := (abs_le.mp (le_trans (abs_le_supn z 1) hzK)).2
  linarith

/-- The section point `(1, 1, 112/11264)`. -/
noncomputable def zL : Fin 3 → ℝ := ![1, 1, 112 / 11264]

/-- **`L₁ = 112`**: attained. -/
theorem L1_attained : dot linR zL = 0 ∧ supn zL ≤ 1 ∧ dot wR zL = 112 := by
  refine ⟨?_, ?_, ?_⟩
  · rw [dot_linR]; simp [zL]; norm_num
  · simp [supn, zL]; norm_num
  · rw [dot_wR]; simp [zL]; norm_num

/-- **The ratio of `1 + 2047 = 2048` is exactly `819/704`.** For any `M` and `lam` that are the
minima in the sense of Theorem S's hypotheses, and the true `Δ = 11264`, `L₁ = 112`
(certified above as attained and optimal): `M = 117`, `lam = 89`, and
`M / max(Δ/L₁, lam) = 819/704`. -/
theorem ratio_record (M lam : ℝ)
    (hM : ∃ x ∈ intPlane linR, dot wR x ≠ 0 ∧ supn x = M)
    (hMmin : ∀ x ∈ intPlane linR, dot wR x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane linR, y ≠ 0 ∧ supn y = lam)
    (hlammin : ∀ y ∈ intPlane linR, y ≠ 0 → lam ≤ supn y) :
    M = 117 ∧ lam = 89 ∧ M / max (11264 / 112) lam = 819 / 704 := by
  have hM117 : M = 117 := by
    obtain ⟨x, hx, hW, rfl⟩ := hM
    obtain ⟨y, hy, hWy, hy117⟩ := M_attained
    have := hMmin y hy hWy
    have := M_lower x hx hW
    linarith
  have hl89 : lam = 89 := by
    obtain ⟨y, hy, hne, rfl⟩ := hlam
    have := lam_lower y hy hne
    have := hlammin v0 v0_mem (by intro h; have := congrFun h 0; simp [v0] at this)
    have hv : supn v0 = 89 := by simp [supn, v0]; norm_num
    linarith
  refine ⟨hM117, hl89, ?_⟩
  rw [hM117, hl89]
  norm_num

/-- **Lower bound for the optimal constant.** No constant `c < 819/704` satisfies
`M ≤ c · max(L*, λ₁)` for `1 + 2047 = 2048` with the true `Δ`, `L₁`, `M`, `λ₁`; stated with
Pasten's general `lin`, `w`. -/
theorem no_better_constant (c : ℝ) (hc : c < 819 / 704) :
    ∃ (z u : Fin 3 → ℝ) (L1 Δ M lam : ℝ),
      dot (linP 1 2047 2048 ![23, 89, 2]) z = 0 ∧ supn z ≤ 1 ∧
      dot (wP 1 2047 ![23, 89, 2]) z = L1 ∧ 0 < L1 ∧
      u ∈ intPlane (linP 1 2047 2048 ![23, 89, 2]) ∧ dot (wP 1 2047 ![23, 89, 2]) u = Δ ∧
      0 < Δ ∧
      (∃ x ∈ intPlane (linP 1 2047 2048 ![23, 89, 2]),
        dot (wP 1 2047 ![23, 89, 2]) x ≠ 0 ∧ supn x = M) ∧
      (∀ x ∈ intPlane (linP 1 2047 2048 ![23, 89, 2]),
        dot (wP 1 2047 ![23, 89, 2]) x ≠ 0 → M ≤ supn x) ∧
      (∃ y ∈ intPlane (linP 1 2047 2048 ![23, 89, 2]), y ≠ 0 ∧ supn y = lam) ∧
      (∀ y ∈ intPlane (linP 1 2047 2048 ![23, 89, 2]), y ≠ 0 → lam ≤ supn y) ∧
      -- `L1` is the maximum of `W` on the section and `Δ` generates `W(Λ)`:
      (∀ z', dot (linP 1 2047 2048 ![23, 89, 2]) z' = 0 → supn z' ≤ 1 →
        dot (wP 1 2047 ![23, 89, 2]) z' ≤ L1) ∧
      (∀ x ∈ intPlane (linP 1 2047 2048 ![23, 89, 2]),
        ∃ k : ℤ, dot (wP 1 2047 ![23, 89, 2]) x = Δ * k) ∧
      c * max (Δ / L1) lam < M := by
  rw [linP_record, wP_record]
  obtain ⟨hz0, hzK, hzW⟩ := L1_attained
  refine ⟨zL, xM, 112, 11264, 117, 89, hz0, hzK, hzW, by norm_num, xM_mem, xM_W, by norm_num,
    M_attained, M_lower, lam_attained, lam_lower, L1_upper, W_mult, ?_⟩
  have : max ((11264 : ℝ) / 112) 89 = 704 / 7 := by norm_num
  rw [this]
  nlinarith

end R106.Record
