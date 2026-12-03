import Mathlib
import R106.Dual

/-!
# Theorem A′ as a lattice statement, and its equality case (rank 2, cube sections)

Setting (R10.6 theory, §1 and §5, `r = 3`): vectors are `Fin 3 → ℝ`, `dot f x = ∑ f i x i`,
`supn x = max |x 0| (max |x 1| |x 2|)` (the `ℓ∞` norm). `Λ` is any additive subgroup of `ℝ³`
inside `{lin · x = 0}` (in the paper, the integer points of that plane), `W = dot w`.

* `kernel_line`: if `lin ≠ 0` and `W` is not identically `0` on the plane `lin · x = 0`, the
  real solutions of `lin · y = 0`, `w · y = 0` form a line: any nonzero solution spans them.
* `theoremA'_lattice` (**Theorem A′**, lattice form): for any `z` in the plane with `supn z ≤ 1`
  and `W z > 0`, any `u ∈ Λ` with `W u = Δ ≥ 0` and any nonzero `v ∈ Λ` with `W v = 0`, some
  `x ∈ Λ` has `W x = Δ` and `supn x ≤ Δ / W z + supn v / 2`. With `z = z*` (so `W z = L₁`) and
  `v = v₀` this is `M ≤ L* + ‖v₀‖/2`.
* `equality_two_max` (equality case, replacing Lemma E): if moreover every `x ∈ Λ` with
  `W x ≠ 0` has `supn x ≥ Δ / W z + supn v / 2`, then two different coordinates `i ≠ k` have
  `|v i| = |v k| = supn v`, `|z i| = |z k| = 1`, `z i v i > 0` and `z k v k < 0`.

The paper's Lemma E says equality forces the rhombus `K = conv(±e, ±z*)`. Theorem S only uses
what the rhombus implies for the coordinates, and `equality_two_max` proves that directly: it
needs no convexity argument and no choice of the generator `v₀` of `Λ₀` (any nonzero `v ∈ Λ₀`
works, in particular a shortest vector of `Λ` in case (ii)).
-/

namespace R106.GeomThree

open Finset

/-- `dot f x = ∑ᵢ f i * x i`. -/
def dot (f x : Fin 3 → ℝ) : ℝ := f 0 * x 0 + f 1 * x 1 + f 2 * x 2

/-- The `ℓ∞` norm on `ℝ³`. -/
def supn (x : Fin 3 → ℝ) : ℝ := max |x 0| (max |x 1| |x 2|)

lemma supn_nonneg (x : Fin 3 → ℝ) : 0 ≤ supn x :=
  le_trans (abs_nonneg _) (le_max_left _ _)

lemma abs_le_supn (x : Fin 3 → ℝ) (i : Fin 3) : |x i| ≤ supn x := by
  unfold supn
  fin_cases i
  · exact le_max_left _ _
  · exact le_trans (le_max_left _ _) (le_max_right _ _)
  · exact le_trans (le_max_right _ _) (le_max_right _ _)

lemma supn_le {x : Fin 3 → ℝ} {t : ℝ} (h : ∀ i, |x i| ≤ t) : supn x ≤ t :=
  max_le (h 0) (max_le (h 1) (h 2))

/-- Some coordinate attains the norm. -/
lemma exists_abs_eq_supn (x : Fin 3 → ℝ) : ∃ i, |x i| = supn x := by
  unfold supn
  rcases le_total |x 1| |x 2| with h12 | h12
  · rw [max_eq_right h12]
    rcases le_total |x 0| |x 2| with h | h
    · exact ⟨2, (max_eq_right h).symm⟩
    · exact ⟨0, (max_eq_left h).symm⟩
  · rw [max_eq_left h12]
    rcases le_total |x 0| |x 1| with h | h
    · exact ⟨1, (max_eq_right h).symm⟩
    · exact ⟨0, (max_eq_left h).symm⟩

lemma supn_pos {x : Fin 3 → ℝ} (hx : x ≠ 0) : 0 < supn x := by
  rcases (supn_nonneg x).lt_or_eq with h | h
  · exact h
  · exfalso; apply hx; funext i
    have := abs_le_supn x i; rw [← h] at this
    simpa using abs_nonpos_iff.mp this

lemma dot_add (f x y : Fin 3 → ℝ) : dot f (x + y) = dot f x + dot f y := by
  simp only [dot, Pi.add_apply]; ring

lemma dot_smul (f x : Fin 3 → ℝ) (c : ℝ) : dot f (c • x) = c * dot f x := by
  simp only [dot, Pi.smul_apply, smul_eq_mul]; ring

lemma dot_sub (f x y : Fin 3 → ℝ) : dot f (x - y) = dot f x - dot f y := by
  simp only [dot, Pi.sub_apply]; ring

lemma dot_zsmul (f x : Fin 3 → ℝ) (j : ℤ) : dot f (j • x) = j * dot f x := by
  rw [← dot_smul]; congr 1; funext i; simp

/-- Two equations in `ℝ³` with a solution line: if `lin ≠ 0`, `lin · z = 0`, `w · z ≠ 0`, then any
two solutions `y, v` of `lin · _ = 0 = w · _` with `v ≠ 0` satisfy `y = c v`. -/
theorem kernel_line (lin w z y v : Fin 3 → ℝ) (hlin : lin ≠ 0) (hz : dot lin z = 0)
    (hWz : dot w z ≠ 0) (hy1 : dot lin y = 0) (hy2 : dot w y = 0) (hv1 : dot lin v = 0)
    (hv2 : dot w v = 0) (hv : v ≠ 0) : ∃ c : ℝ, y = c • v := by
  simp only [dot] at *
  -- `d = y × v`
  set d0 := y 1 * v 2 - y 2 * v 1
  set d1 := y 2 * v 0 - y 0 * v 2
  set d2 := y 0 * v 1 - y 1 * v 0
  -- `lin × d = 0` and `w × d = 0`
  have l01 : lin 0 * d1 - lin 1 * d0 = 0 := by
    simp only [d0, d1]; linear_combination (-(v 2)) * hy1 + y 2 * hv1
  have l02 : lin 0 * d2 - lin 2 * d0 = 0 := by
    simp only [d0, d2]; linear_combination v 1 * hy1 - y 1 * hv1
  have l12 : lin 1 * d2 - lin 2 * d1 = 0 := by
    simp only [d1, d2]; linear_combination (-(v 0)) * hy1 + y 0 * hv1
  have w01 : w 0 * d1 - w 1 * d0 = 0 := by
    simp only [d0, d1]; linear_combination (-(v 2)) * hy2 + y 2 * hv2
  have w02 : w 0 * d2 - w 2 * d0 = 0 := by
    simp only [d0, d2]; linear_combination v 1 * hy2 - y 1 * hv2
  have w12 : w 1 * d2 - w 2 * d1 = 0 := by
    simp only [d1, d2]; linear_combination (-(v 0)) * hy2 + y 0 * hv2
  -- `d_k (lin · z) = lin_k (d · z)` and the same for `w`
  set Lz := lin 0 * z 0 + lin 1 * z 1 + lin 2 * z 2
  set Wz := w 0 * z 0 + w 1 * z 1 + w 2 * z 2
  set Dz := d0 * z 0 + d1 * z 1 + d2 * z 2
  have E0l : d0 * Lz - lin 0 * Dz = 0 := by
    simp only [Lz, Dz]; linear_combination (-(z 1)) * l01 - z 2 * l02
  have E1l : d1 * Lz - lin 1 * Dz = 0 := by
    simp only [Lz, Dz]; linear_combination z 0 * l01 - z 2 * l12
  have E2l : d2 * Lz - lin 2 * Dz = 0 := by
    simp only [Lz, Dz]; linear_combination z 0 * l02 + z 1 * l12
  have E0w : d0 * Wz - w 0 * Dz = 0 := by
    simp only [Wz, Dz]; linear_combination (-(z 1)) * w01 - z 2 * w02
  have E1w : d1 * Wz - w 1 * Dz = 0 := by
    simp only [Wz, Dz]; linear_combination z 0 * w01 - z 2 * w12
  have E2w : d2 * Wz - w 2 * Dz = 0 := by
    simp only [Wz, Dz]; linear_combination z 0 * w02 + z 1 * w12
  have F0 : d0 * lin 0 * Wz = 0 := by linear_combination lin 0 * E0w - w 0 * E0l + w 0 * d0 * hz
  have F1 : d1 * lin 1 * Wz = 0 := by linear_combination lin 1 * E1w - w 1 * E1l + w 1 * d1 * hz
  have F2 : d2 * lin 2 * Wz = 0 := by linear_combination lin 2 * E2w - w 2 * E2l + w 2 * d2 * hz
  have hlin0 : ¬ (lin 0 = 0 ∧ lin 1 = 0 ∧ lin 2 = 0) := by
    rintro ⟨h0, h1, h2⟩; apply hlin; funext i; fin_cases i <;> simpa
  have cancel : ∀ a b : ℝ, a * b * Wz = 0 → a ≠ 0 → b = 0 := fun a b h ha => by
    rcases mul_eq_zero.mp h with h | h
    · exact (mul_eq_zero.mp h).resolve_left ha
    · exact absurd h hWz
  have hd0 : d0 = 0 := by
    by_contra h
    have a0 := cancel _ _ F0 h
    apply hlin0
    refine ⟨a0, ?_, ?_⟩
    · have : lin 1 * d0 = 0 := by linear_combination -l01 + d1 * a0
      exact (mul_eq_zero.mp this).resolve_right h
    · have : lin 2 * d0 = 0 := by linear_combination -l02 + d2 * a0
      exact (mul_eq_zero.mp this).resolve_right h
  have hd1 : d1 = 0 := by
    by_contra h
    have a1 := cancel _ _ F1 h
    apply hlin0
    refine ⟨?_, a1, ?_⟩
    · have : lin 0 * d1 = 0 := by linear_combination l01 + d0 * a1
      exact (mul_eq_zero.mp this).resolve_right h
    · have : lin 2 * d1 = 0 := by linear_combination -l12 + d2 * a1
      exact (mul_eq_zero.mp this).resolve_right h
  have hd2 : d2 = 0 := by
    by_contra h
    have a2 := cancel _ _ F2 h
    apply hlin0
    refine ⟨?_, ?_, a2⟩
    · have : lin 0 * d2 = 0 := by linear_combination l02 + d0 * a2
      exact (mul_eq_zero.mp this).resolve_right h
    · have : lin 1 * d2 = 0 := by linear_combination l12 + d1 * a2
      exact (mul_eq_zero.mp this).resolve_right h
  -- `y × v = 0` and `v ≠ 0` give `y = c v`
  have e0 : y 1 * v 2 - y 2 * v 1 = 0 := hd0
  have e1 : y 2 * v 0 - y 0 * v 2 = 0 := hd1
  have e2 : y 0 * v 1 - y 1 * v 0 = 0 := hd2
  have ratio : ∀ a b c d : ℝ, d ≠ 0 → a * d = c * b → a = c / d * b := fun a b c d h e => by
    rw [div_mul_eq_mul_div, eq_div_iff h]; linarith
  have hv' : v 0 ≠ 0 ∨ v 1 ≠ 0 ∨ v 2 ≠ 0 := by
    by_contra h; push_neg at h; apply hv; funext i; fin_cases i <;> simp [h.1, h.2.1, h.2.2]
  rcases hv' with h | h | h
  · refine ⟨y 0 / v 0, ?_⟩
    funext i; fin_cases i <;> simp [Pi.smul_apply] <;> field_simp <;> linarith
  · refine ⟨y 1 / v 1, ?_⟩
    funext i; fin_cases i <;> simp [Pi.smul_apply] <;> field_simp <;> linarith
  · refine ⟨y 2 / v 2, ?_⟩
    funext i; fin_cases i <;> simp [Pi.smul_apply] <;> field_simp <;> linarith

/-! ## Theorem A′ on the lattice -/

/-- `supn (s z + τ v) ≤ s supn z + |τ| supn v` for `s ≥ 0`. -/
lemma supn_comb_le (z v : Fin 3 → ℝ) (s τ : ℝ) (hs : 0 ≤ s) :
    supn (s • z + τ • v) ≤ s * supn z + |τ| * supn v := by
  apply supn_le; intro i
  simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]
  calc |s * z i + τ * v i| ≤ |s * z i| + |τ * v i| := abs_add_le _ _
    _ = s * |z i| + |τ| * |v i| := by rw [abs_mul, abs_mul, abs_of_nonneg hs]
    _ ≤ s * supn z + |τ| * supn v := by
      gcongr
      · exact abs_le_supn z i
      · exact abs_le_supn v i

/-- The line `{W = Δ}` of the plane: `u = (Δ / W z) z + c v` for some real `c`. -/
lemma line_param (lin w z u v : Fin 3 → ℝ) (hlin : lin ≠ 0) (hz : dot lin z = 0)
    (hWz : 0 < dot w z) (hu : dot lin u = 0) (hv1 : dot lin v = 0) (hv2 : dot w v = 0)
    (hv : v ≠ 0) : ∃ c : ℝ, u = (dot w u / dot w z) • z + c • v := by
  obtain ⟨c, hc⟩ := kernel_line lin w z (u - (dot w u / dot w z) • z) v hlin hz hWz.ne'
    (by rw [dot_sub, dot_smul, hu, hz]; ring)
    (by rw [dot_sub, dot_smul]; field_simp; ring) hv1 hv2 hv
  exact ⟨c, by rw [← hc]; abel⟩

/-- The coset points: `u + k v = (Δ / W z) z + (c + k) v` lies in `Λ` with `W = Δ`. -/
lemma coset_point (Λ : AddSubgroup (Fin 3 → ℝ)) (w z u v : Fin 3 → ℝ) (s c : ℝ) (k : ℤ)
    (hu : u ∈ Λ) (hv : v ∈ Λ) (hWv : dot w v = 0) (hpar : u = s • z + c • v) :
    u + k • v ∈ Λ ∧ dot w (u + k • v) = dot w u ∧ u + k • v = s • z + (c + k) • v := by
  refine ⟨Λ.add_mem hu (Λ.zsmul_mem hv k), by rw [dot_add, dot_zsmul, hWv]; ring, ?_⟩
  rw [hpar, add_smul, ← Int.cast_smul_eq_zsmul ℝ]; abel

/-- **Theorem A′** (lattice form). For `z` in the plane with `supn z ≤ 1`, `W z > 0`, any
`u ∈ Λ` with `W u = Δ ≥ 0` and any nonzero `v ∈ Λ` with `W v = 0`, some `x ∈ Λ` has `W x = Δ`
and `supn x ≤ Δ / W z + supn v / 2`. With `W z = L₁`, `Δ / L₁ = L*`; with `v = v₀`,
`M ≤ L* + ‖v₀‖ / 2`. -/
theorem theoremA'_lattice (lin w z u v : Fin 3 → ℝ) (Λ : AddSubgroup (Fin 3 → ℝ)) (Δ : ℝ)
    (hlin : lin ≠ 0) (hΛ : ∀ x ∈ Λ, dot lin x = 0) (hz : dot lin z = 0) (hzK : supn z ≤ 1)
    (hWz : 0 < dot w z) (hu : u ∈ Λ) (hWu : dot w u = Δ) (hΔ : 0 ≤ Δ)
    (hv : v ∈ Λ) (hWv : dot w v = 0) (hv0 : v ≠ 0) :
    ∃ x ∈ Λ, dot w x = Δ ∧ supn x ≤ Δ / dot w z + supn v / 2 := by
  obtain ⟨c, hc⟩ := line_param lin w z u v hlin hz hWz (hΛ u hu) (hΛ v hv) hWv hv0
  rw [hWu] at hc
  obtain ⟨j, hj1, hj2⟩ := R106.Dual.segment_contains_coset_point (-1 / 2) (1 / 2) 1 c one_pos
    (by norm_num)
  obtain ⟨hx, hWx, hxe⟩ := coset_point Λ w z u v _ c j hu hv hWv hc
  refine ⟨u + j • v, hx, by rw [hWx, hWu], ?_⟩
  have hs : 0 ≤ Δ / dot w z := div_nonneg hΔ hWz.le
  have hτ : |c + j| ≤ 1 / 2 := abs_le.mpr ⟨by linarith, by linarith⟩
  rw [hxe]
  calc supn ((Δ / dot w z) • z + (c + j) • v)
      ≤ Δ / dot w z * supn z + |c + j| * supn v := by
        simpa using supn_comb_le z v (Δ / dot w z) (c + j) hs
    _ ≤ Δ / dot w z * 1 + 1 / 2 * supn v := by
        gcongr
        · exact supn_nonneg v
    _ = Δ / dot w z + supn v / 2 := by ring

/-! ## The equality case -/

/-- Equality in the triangle inequality: `|a| ≤ A`, `|b| ≤ B`, `A, B > 0` and `|a + b| ≥ A + B`
give `|a| = A`, `|b| = B` and `a b > 0`. -/
lemma abs_add_eq (a b A B : ℝ) (hA : 0 < A) (hB : 0 < B) (ha : |a| ≤ A) (hb : |b| ≤ B)
    (h : A + B ≤ |a + b|) : |a| = A ∧ |b| = B ∧ 0 < a * b := by
  have htri := abs_add_le a b
  refine ⟨by linarith, by linarith, ?_⟩
  rcases abs_cases a with ⟨h1, h2⟩ | ⟨h1, h2⟩ <;> rcases abs_cases b with ⟨h3, h4⟩ | ⟨h3, h4⟩ <;>
    rcases abs_cases (a + b) with ⟨h5, h6⟩ | ⟨h5, h6⟩ <;> nlinarith

/-- **Equality case of Theorem A′** (replaces Lemma E for Theorem S). If no `x ∈ Λ` with `W x ≠ 0`
is shorter than `Δ / W z + supn v / 2` (with `Δ > 0`), then two different coordinates `i ≠ k`
have `|v i| = |v k| = supn v`, `|z i| = |z k| = 1`, `z i v i > 0` and `z k v k < 0`. -/
theorem equality_two_max (lin w z u v : Fin 3 → ℝ) (Λ : AddSubgroup (Fin 3 → ℝ)) (Δ : ℝ)
    (hlin : lin ≠ 0) (hΛ : ∀ x ∈ Λ, dot lin x = 0) (hz : dot lin z = 0) (hzK : supn z ≤ 1)
    (hWz : 0 < dot w z) (hu : u ∈ Λ) (hWu : dot w u = Δ) (hΔ : 0 < Δ)
    (hv : v ∈ Λ) (hWv : dot w v = 0) (hv0 : v ≠ 0)
    (hmin : ∀ x ∈ Λ, dot w x ≠ 0 → Δ / dot w z + supn v / 2 ≤ supn x) :
    ∃ i k : Fin 3, i ≠ k ∧ |v i| = supn v ∧ |v k| = supn v ∧ |z i| = 1 ∧ |z k| = 1 ∧
      0 < z i * v i ∧ z k * v k < 0 := by
  obtain ⟨c, hc⟩ := line_param lin w z u v hlin hz hWz (hΛ u hu) (hΛ v hv) hWv hv0
  rw [hWu] at hc
  set s := Δ / dot w z with hs_def
  have hs : 0 < s := div_pos hΔ hWz
  have hV : 0 < supn v := supn_pos hv0
  -- every coset point `s z + τ v` (`τ ∈ c + ℤ`) has norm `≥ s + V/2`
  have key : ∀ k : ℤ, s + supn v / 2 ≤ supn (s • z + (c + k) • v) := by
    intro k
    obtain ⟨hx, hWx, hxe⟩ := coset_point Λ w z u v s c k hu hv hWv hc
    rw [← hxe]; exact hmin _ hx (by rw [hWx, hWu]; exact hΔ.ne')
  obtain ⟨j, hj1, hj2⟩ := R106.Dual.segment_contains_coset_point (-1 / 2) (1 / 2) 1 c one_pos
    (by norm_num)
  -- `c + j = ± 1/2`
  have hends : ∃ k1 k2 : ℤ, c + k1 = 1 / 2 ∧ c + k2 = -1 / 2 := by
    have hj1' : -1 / 2 ≤ c + j := by simpa using hj1
    have hj2' : c + j ≤ 1 / 2 := by simpa using hj2
    rcases eq_or_lt_of_le hj2' with h | h
    · exact ⟨j, j - 1, h, by push_cast; linarith⟩
    rcases eq_or_lt_of_le hj1' with h' | h'
    · exact ⟨j + 1, j, by push_cast; linarith, h'.symm⟩
    exfalso
    have hτ : |c + j| < 1 / 2 := abs_lt.mpr ⟨by linarith, h⟩
    have h1 := key j
    have h2 := supn_comb_le z v s (c + j) hs.le
    have h3 : s * supn z ≤ s := by nlinarith
    have h4 : |c + j| * supn v < 1 / 2 * supn v := mul_lt_mul_of_pos_right hτ hV
    linarith
  obtain ⟨k1, k2, hk1, hk2⟩ := hends
  -- a coordinate attaining the norm of the point with `τ = 1/2`
  have hcoord : ∀ (τ : ℝ) (k : ℤ), c + k = τ → |τ| = 1 / 2 →
      ∃ i : Fin 3, |v i| = supn v ∧ |z i| = 1 ∧ 0 < (s * z i) * (τ * v i) := by
    intro τ k hk hτ
    have h1 := key k
    rw [hk] at h1
    obtain ⟨i, hi⟩ := exists_abs_eq_supn (s • z + τ • v)
    simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul] at hi
    have hza : |s * z i| ≤ s := by
      rw [abs_mul, abs_of_pos hs]; nlinarith [abs_le_supn z i]
    have hvb : |τ * v i| ≤ supn v / 2 := by
      rw [abs_mul, hτ]; linarith [abs_le_supn v i]
    obtain ⟨e1, e2, e3⟩ := abs_add_eq (s * z i) (τ * v i) s (supn v / 2) hs (by linarith) hza hvb
      (by rw [hi]; exact h1)
    refine ⟨i, ?_, ?_, e3⟩
    · rw [abs_mul, hτ] at e2; linarith
    · rw [abs_mul, abs_of_pos hs] at e1
      have : s * (|z i| - 1) = 0 := by linarith
      have := (mul_eq_zero.mp this).resolve_left hs.ne'
      linarith
  obtain ⟨i, hi1, hi2, hi3⟩ := hcoord (1 / 2) k1 hk1 (by norm_num)
  obtain ⟨k, hk1', hk2', hk3⟩ := hcoord (-1 / 2) k2 hk2 (by norm_num)
  have pi : 0 < z i * v i := by nlinarith
  have pk : z k * v k < 0 := by nlinarith
  refine ⟨i, k, ?_, hi1, hk1', hi2, hk2', pi, pk⟩
  rintro rfl; linarith

end R106.GeomThree
