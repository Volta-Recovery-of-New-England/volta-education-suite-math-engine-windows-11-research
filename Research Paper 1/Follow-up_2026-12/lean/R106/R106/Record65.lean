import Mathlib
import R106.Fam1Tri

/-!
# The triple `1 + 64 = 65` attains the ratio `14/13` exactly

`65 = 5 · 13`, `64 = 2^6`: family (1a) with `q = 2`, `r = 5`, `s = 13`. With the ordering
`![2, 5, 13]` Pasten's vectors are `lin = (192, -13, -5)`, `w = (192, 0, 0)`; for `![2, 13, 5]`
they are `lin = (192, -5, -13)`, `w = (192, 0, 0)`.

* `Δ = 192`, attained at `(1, 14, 2)` (resp. `(1, 2, 14)`);
* `L₁ = 18`, attained at `(18/192, 1, 1)`;
* `M = 14`: every `x ∈ Λ` with `W x ≠ 0` has `‖x‖∞ ≥ 14`, attained at `(1, 14, 2)`;
* `λ₁ = 13`: every nonzero `x ∈ Λ` has `‖x‖∞ ≥ 13`, attained at `(0, 5, -13)` (resp. `(0, -13, 5)`).

So `max(Δ/L₁, λ₁) = max(32/3, 13) = 13` and `M = 14 = (14/13) · 13`: the strict bound
`M < (14/13) · max(Δ/L₁, λ₁)` fails. Finite arithmetic by `omega`.
-/

namespace R106.Record65

open R106.GeomThree R106.TheoremSFull R106.Bridge R106.Top R106.Unique R106.Fam1Cert

/-- Generic attainment lemma for `lin = (192, b, c)`, `w = (192, 0, 0)` with the data above. -/
theorem not_strict_gen (b c : ℤ) (m0 m1 m2 v1 v2 : ℤ)
    (hm : 192 * m0 + b * m1 + c * m2 = 0) (hm0 : m0 = 1)
    (hmsup : max |m0| (max |m1| |m2|) = 14)
    (hv : b * v1 + c * v2 = 0) (hvsup : max |(0 : ℤ)| (max |v1| |v2|) = 13)
    (hbc : (b = -13 ∧ c = -5) ∨ (b = -5 ∧ c = -13)) :
    ¬ StrictS (14 / 13) (![((192 : ℤ) : ℝ), (b : ℝ), (c : ℝ)])
      (![((192 : ℤ) : ℝ), ((0 : ℤ) : ℝ), ((0 : ℤ) : ℝ)]) := by
  intro h
  have hdotw : ∀ x : Fin 3 → ℝ,
      dot (![((192 : ℤ) : ℝ), ((0 : ℤ) : ℝ), ((0 : ℤ) : ℝ)]) x = 192 * x 0 := by
    intro x; simp [dot]
  have hdotl : ∀ x : Fin 3 → ℝ,
      dot (![((192 : ℤ) : ℝ), (b : ℝ), (c : ℝ)]) x = 192 * x 0 + b * x 1 + c * x 2 := by
    intro x; simp [dot]
  -- section point
  let zL : Fin 3 → ℝ := ![18 / 192, 1, 1]
  have hz0 : dot (![((192 : ℤ) : ℝ), (b : ℝ), (c : ℝ)]) zL = 0 := by
    rw [hdotl]
    rcases hbc with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ <;> norm_num [zL]
  have hzK : supn zL ≤ 1 := by simp [supn, zL]; norm_num
  have hzW : dot (![((192 : ℤ) : ℝ), ((0 : ℤ) : ℝ), ((0 : ℤ) : ℝ)]) zL = 18 := by
    rw [hdotw]; norm_num [zL]
  -- the point realising Δ and M
  let xM : Fin 3 → ℝ := ![(m0 : ℝ), m1, m2]
  have hxM : xM ∈ intPlane (![((192 : ℤ) : ℝ), (b : ℝ), (c : ℝ)]) := mem_of_ints _ _ _ _ _ _ hm
  have hxW : dot (![((192 : ℤ) : ℝ), ((0 : ℤ) : ℝ), ((0 : ℤ) : ℝ)]) xM = 192 := by
    rw [hdotw]; simp [xM, hm0]
  have hxs : supn xM = 14 := by
    simp only [xM]; rw [supn_ints, hmsup]; norm_num
  -- the kernel vector realising λ
  let v : Fin 3 → ℝ := ![((0 : ℤ) : ℝ), v1, v2]
  have hvm : v ∈ intPlane (![((192 : ℤ) : ℝ), (b : ℝ), (c : ℝ)]) :=
    mem_of_ints _ _ _ _ _ _ (by linarith)
  have hvs : supn v = 13 := by
    simp only [v]; rw [supn_ints, hvsup]; norm_num
  have hvne : v ≠ 0 := by
    intro h0
    have := congrArg supn h0
    rw [hvs] at this
    simp [supn] at this
  -- minimality of M
  have hMmin : ∀ x ∈ intPlane (![((192 : ℤ) : ℝ), (b : ℝ), (c : ℝ)]),
      dot (![((192 : ℤ) : ℝ), ((0 : ℤ) : ℝ), ((0 : ℤ) : ℝ)]) x ≠ 0 → 14 ≤ supn x := by
    intro x hx hW
    obtain ⟨k0, k1, k2, h0, h1, h2, he⟩ := int_coords_gen _ _ _ hx
    have hk0 : k0 ≠ 0 := by
      rintro rfl
      apply hW; rw [hdotw, h0]; simp
    by_contra hlt
    push Not at hlt
    have hlt' : supn x < ((13 : ℤ) : ℝ) + 1 := by push_cast; linarith
    obtain ⟨a0, b0⟩ := coord_bound 0 h0 13 hlt'
    obtain ⟨a1, b1⟩ := coord_bound 1 h1 13 hlt'
    obtain ⟨a2, b2⟩ := coord_bound 2 h2 13 hlt'
    clear hmsup hvsup hm hv hW h
    rcases hbc with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ <;> interval_cases k0 <;> omega
  -- minimality of λ
  have hlammin : ∀ y ∈ intPlane (![((192 : ℤ) : ℝ), (b : ℝ), (c : ℝ)]), y ≠ 0 → 13 ≤ supn y := by
    intro y hy hne
    obtain ⟨k0, k1, k2, h0, h1, h2, he⟩ := int_coords_gen _ _ _ hy
    have hnz : k0 ≠ 0 ∨ k1 ≠ 0 ∨ k2 ≠ 0 := by
      by_contra hc
      push Not at hc
      obtain ⟨e0, e1, e2⟩ := hc
      apply hne
      funext i; fin_cases i
      · simp [h0, e0]
      · simp [h1, e1]
      · simp [h2, e2]
    by_contra hlt
    push Not at hlt
    have hlt' : supn y < ((12 : ℤ) : ℝ) + 1 := by push_cast; linarith
    obtain ⟨a0, b0⟩ := coord_bound 0 h0 12 hlt'
    obtain ⟨a1, b1⟩ := coord_bound 1 h1 12 hlt'
    obtain ⟨a2, b2⟩ := coord_bound 2 h2 12 hlt'
    clear hmsup hvsup hm hv hne h
    rcases hbc with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ <;> interval_cases k0 <;> omega
  have key := h zL xM 18 192 14 13 hz0 hzK hzW (by norm_num) hxM hxW (by norm_num)
    ⟨xM, hxM, by rw [hxW]; norm_num, hxs⟩ hMmin ⟨v, hvm, hvne, hvs⟩ hlammin
  have e : max ((192 : ℝ) / 18) 13 = 13 := by norm_num
  rw [e] at key
  norm_num at key

/-- **`1 + 64 = 65` attains `14/13`** (ordering `![2, 5, 13]`). -/
theorem not_strict_65 :
    ¬ StrictS (14 / 13) (linP 1 64 65 ![2, 5, 13]) (wP 1 64 ![2, 5, 13]) := by
  have hl : linP 1 64 65 ![2, 5, 13] = ![((192 : ℤ) : ℝ), ((-13 : ℤ) : ℝ), ((-5 : ℤ) : ℝ)] := by
    have h := R106.Bridge.linP_family1a (q := 2) (r := 5) (s := 13) (β := 6) (ρ := 1) (σ := 1)
      (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
      (by norm_num) (by norm_num) (by norm_num)
    norm_num at h
    rw [h]
    funext i; fin_cases i <;> norm_num [R106.Family1.lin1a]
  have hw : wP 1 64 ![2, 5, 13] = ![((192 : ℤ) : ℝ), ((0 : ℤ) : ℝ), ((0 : ℤ) : ℝ)] := by
    have h := R106.Bridge.wP_family1a (q := 2) (r := 5) (s := 13) (β := 6)
      (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    norm_num at h
    rw [h]
    funext i; fin_cases i <;> norm_num [R106.Family1.w1a]
  rw [hl, hw]
  exact not_strict_gen (-13) (-5) 1 14 2 5 (-13) (by norm_num) rfl (by norm_num) (by norm_num)
    (by norm_num) (Or.inl ⟨rfl, rfl⟩)

/-- **`1 + 64 = 65` attains `14/13`** (ordering `![2, 13, 5]`). -/
theorem not_strict_65s :
    ¬ StrictS (14 / 13) (linP 1 64 65 ![2, 13, 5]) (wP 1 64 ![2, 13, 5]) := by
  have hl : linP 1 64 65 ![2, 13, 5] = ![((192 : ℤ) : ℝ), ((-5 : ℤ) : ℝ), ((-13 : ℤ) : ℝ)] := by
    have h := R106.Bridge.linP_family1a (q := 2) (r := 13) (s := 5) (β := 6) (ρ := 1) (σ := 1)
      (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
      (by norm_num) (by norm_num) (by norm_num)
    norm_num at h
    rw [h]
    funext i; fin_cases i <;> norm_num [R106.Family1.lin1a]
  have hw : wP 1 64 ![2, 13, 5] = ![((192 : ℤ) : ℝ), ((0 : ℤ) : ℝ), ((0 : ℤ) : ℝ)] := by
    have h := R106.Bridge.wP_family1a (q := 2) (r := 13) (s := 5) (β := 6)
      (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    norm_num at h
    rw [h]
    funext i; fin_cases i <;> norm_num [R106.Family1.w1a]
  rw [hl, hw]
  exact not_strict_gen (-5) (-13) 1 2 14 (-13) 5 (by norm_num) rfl (by norm_num) (by norm_num)
    (by norm_num) (Or.inr ⟨rfl, rfl⟩)

end R106.Record65

