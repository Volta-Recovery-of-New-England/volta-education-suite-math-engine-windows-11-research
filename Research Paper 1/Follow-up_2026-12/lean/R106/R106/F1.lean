import Mathlib
import R106.Family1
import R106.Bridge

/-!
# Proposition F1: ratio 1 in family (1) when the prime-power member is a prime

Follow-up v1 (2026-12), written proof in `docs/followup_2026-12/F1_F2_ratio_one.md`.

Family (1a) with `β = 1` (`b = q` prime), or (1b) with `σ = 1` (`c = s` prime). On the plane,
one coordinate `x_i` is an integer combination `B x_j + B' x_k` of the other two, and
`W(x) = x_i`. Write `g = gcd(B, B')`, `β₁ = B/g`, `β₂ = B'/g`, `m = max(β₁, β₂)`.

* `Λ₀` (the points with `W = 0`) is `ℤ · (0, β₂, -β₁)`, so `λ(Λ₀) = m`.
* Bezout with a nonnegative residue gives `x ∈ Λ` with `W(x) = g` and `‖x‖∞ ≤ max(g, m - 1)`.
* Every admissible `Δ` is a positive multiple of `g`, and every admissible `L1` is `≤ 1`.

Hence **`M ≤ max(Δ/L1, lam)`**, which is the ratio-1 statement.
-/

namespace R106.F1

open R106.GeomThree R106.TheoremSFull

/-- Bezout with small coefficients. -/
lemma bezout_small (b1 b2 : ℤ) (h1 : 0 < b1) (h2 : 0 < b2) (hc : IsCoprime b1 b2) :
    ∃ x1 x2 : ℤ, b1 * x1 + b2 * x2 = 1 ∧ |x1| ≤ max 1 (max b1 b2 - 1) ∧
      |x2| ≤ max 1 (max b1 b2 - 1) := by
  obtain ⟨u, v, huv⟩ := hc
  refine ⟨u % b2, v + b1 * (u / b2), ?_, ?_, ?_⟩
  · have := Int.emod_add_mul_ediv u b2
    linear_combination huv + b1 * this
  · have h0 : 0 ≤ u % b2 := Int.emod_nonneg u h2.ne'
    have hlt : u % b2 < b2 := Int.emod_lt_of_pos u h2
    rw [abs_of_nonneg h0]
    have : b2 ≤ max b1 b2 := le_max_right _ _
    exact le_max_of_le_right (by omega)
  · set x1 := u % b2
    set x2 := v + b1 * (u / b2)
    have h0 : 0 ≤ x1 := Int.emod_nonneg u h2.ne'
    have hlt : x1 < b2 := Int.emod_lt_of_pos u h2
    have heq : b1 * x1 + b2 * x2 = 1 := by
      have := Int.emod_add_mul_ediv u b2
      linear_combination huv + b1 * this
    have hup : x2 ≤ 1 := by
      by_contra h
      push Not at h
      nlinarith
    have hlo : -b1 < x2 := by
      by_contra h
      push Not at h
      nlinarith
    have : b1 ≤ max b1 b2 := le_max_left _ _
    rw [abs_le]
    constructor
    · have := le_max_right (1 : ℤ) (max b1 b2 - 1); omega
    · exact le_max_of_le_left hup

/-- A nonzero vector of the kernel line is long. -/
lemma kernel_large (b1 b2 y1 y2 : ℤ) (h1 : 0 < b1) (h2 : 0 < b2) (hc : IsCoprime b1 b2)
    (hy : b1 * y1 + b2 * y2 = 0) (hne : y1 ≠ 0 ∨ y2 ≠ 0) :
    max b1 b2 ≤ max |y1| |y2| := by
  have hy1 : y1 ≠ 0 := by
    rintro rfl
    rcases hne with h | h
    · exact h rfl
    · have : b2 * y2 = 0 := by linarith
      exact h ((mul_eq_zero.mp this).resolve_left h2.ne')
  have hy2 : y2 ≠ 0 := by
    rintro rfl
    have : b1 * y1 = 0 := by linarith
    exact hy1 ((mul_eq_zero.mp this).resolve_left h1.ne')
  have d1 : b2 ∣ y1 := by
    have : b2 ∣ b1 * y1 := ⟨-y2, by linarith⟩
    exact hc.symm.dvd_of_dvd_mul_left this
  have d2 : b1 ∣ y2 := by
    have : b1 ∣ b2 * y2 := ⟨-y1, by linarith⟩
    exact hc.dvd_of_dvd_mul_left this
  have e1 : b2 ≤ |y1| := Int.le_of_dvd (abs_pos.mpr hy1) ((dvd_abs _ _).mpr d1)
  have e2 : b1 ≤ |y2| := Int.le_of_dvd (abs_pos.mpr hy2) ((dvd_abs _ _).mpr d2)
  exact max_le (le_max_of_le_right e2) (le_max_of_le_left e1)

lemma cover3 (i j k m : Fin 3) (hij : i ≠ j) (hik : i ≠ k) (hjk : j ≠ k) :
    m = i ∨ m = j ∨ m = k := by
  revert i j k m; decide

/-- **Proposition F1, abstract form.** -/
theorem ratio_one (lin w z u : Fin 3 → ℝ) (L1 Δ M lam : ℝ) (i j k : Fin 3)
    (hij : i ≠ j) (hik : i ≠ k) (hjk : j ≠ k) (B B' : ℤ) (hB : 0 < B) (hB' : 0 < B')
    (hplane : ∀ x, dot lin x = 0 ↔ x i = B * x j + B' * x k)
    (hW : ∀ x, dot lin x = 0 → dot w x = x i)
    (hz : dot lin z = 0) (hzK : supn z ≤ 1) (hWz : dot w z = L1) (hL1 : 0 < L1)
    (hu : u ∈ intPlane lin) (hWu : dot w u = Δ) (hΔ : 0 < Δ)
    (hMmin : ∀ x ∈ intPlane lin, dot w x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane lin, y ≠ 0 ∧ supn y = lam) :
    M ≤ max (Δ / L1) lam := by
  -- gcd and the coprime quotients
  set g : ℤ := (Int.gcd B B' : ℤ) with hgdef
  have hgpos' : 0 < Int.gcd B B' := Int.gcd_pos_of_ne_zero_left _ hB.ne'
  have hg : 0 < g := by rw [hgdef]; exact_mod_cast hgpos'
  have hgB : g ∣ B := Int.gcd_dvd_left B B'
  have hgB' : g ∣ B' := Int.gcd_dvd_right B B'
  set b1 := B / g
  set b2 := B' / g
  have hB1 : B = g * b1 := (Int.mul_ediv_cancel' hgB).symm
  have hB2 : B' = g * b2 := (Int.mul_ediv_cancel' hgB').symm
  have hb1 : 0 < b1 := by
    by_contra h; push Not at h; nlinarith
  have hb2 : 0 < b2 := by
    by_contra h; push Not at h; nlinarith
  have hcop : IsCoprime b1 b2 := by
    have hbez := Int.gcd_eq_gcd_ab B B'
    refine ⟨Int.gcdA B B', Int.gcdB B B', ?_⟩
    have h' : g * (Int.gcdA B B' * b1 + Int.gcdB B B' * b2) = g * 1 := by
      rw [hgdef] at hB1 hB2 ⊢
      linear_combination -hbez - Int.gcdA B B' * hB1 - Int.gcdB B B' * hB2
    exact mul_left_cancel₀ hg.ne' h'
  set m := max b1 b2
  -- L1 ≤ 1
  have hL1le : L1 ≤ 1 := by
    rw [← hWz, hW z hz]
    exact le_trans (le_abs_self _) (le_trans (abs_le_supn z i) hzK)
  -- g ≤ Δ / L1
  have hgΔ : (g : ℝ) ≤ Δ / L1 := by
    obtain ⟨uj, huj⟩ := hu.1 j
    obtain ⟨uk, huk⟩ := hu.1 k
    have hΔeq : Δ = ((B * uj + B' * uk : ℤ) : ℝ) := by
      rw [← hWu, hW u hu.2, (hplane u).mp hu.2, huj, huk]; push_cast; ring
    have hDpos : 0 < B * uj + B' * uk := by
      have : (0 : ℝ) < ((B * uj + B' * uk : ℤ) : ℝ) := hΔeq ▸ hΔ
      exact_mod_cast this
    have hdvd : g ∣ B * uj + B' * uk :=
      dvd_add (dvd_mul_of_dvd_left hgB _) (dvd_mul_of_dvd_left hgB' _)
    have hgD : (g : ℝ) ≤ Δ := by
      rw [hΔeq]; exact_mod_cast Int.le_of_dvd hDpos hdvd
    calc (g : ℝ) ≤ Δ := hgD
      _ ≤ Δ / L1 := by rw [le_div_iff₀ hL1]; nlinarith
  -- the short vector with `W = g`
  obtain ⟨x1, x2, hx12, hx1, hx2⟩ := bezout_small b1 b2 hb1 hb2 hcop
  have hbound : max 1 (m - 1) ≤ max g (m - 1) := max_le_max (by omega) le_rfl
  let x : Fin 3 → ℝ := fun n => if n = i then (g : ℝ) else if n = j then (x1 : ℝ) else (x2 : ℝ)
  have hxi : x i = g := by simp [x]
  have hxj : x j = x1 := by simp [x, hij.symm]
  have hxk : x k = x2 := by simp [x, hik.symm, hjk.symm]
  have hxint : ∀ n, ∃ e : ℤ, x n = e := by
    intro n
    rcases cover3 i j k n hij hik hjk with rfl | rfl | rfl
    · exact ⟨g, hxi⟩
    · exact ⟨x1, hxj⟩
    · exact ⟨x2, hxk⟩
  have hxpl : dot lin x = 0 := by
    rw [hplane x, hxi, hxj, hxk]
    have : g = B * x1 + B' * x2 := by rw [hB1, hB2]; linear_combination (-g) * hx12
    exact_mod_cast this
  have hxW : dot w x ≠ 0 := by
    rw [hW x hxpl, hxi]; exact_mod_cast hg.ne'
  have hxn : supn x ≤ ((max g (m - 1) : ℤ) : ℝ) := by
    apply supn_le
    intro n
    rcases cover3 i j k n hij hik hjk with rfl | rfl | rfl
    · rw [hxi, abs_of_pos (by exact_mod_cast hg)]; exact_mod_cast le_max_left _ _
    · rw [hxj, ← Int.cast_abs]; exact_mod_cast hx1.trans hbound
    · rw [hxk, ← Int.cast_abs]; exact_mod_cast hx2.trans hbound
  have hMx : M ≤ ((max g (m - 1) : ℤ) : ℝ) := (hMmin x ⟨hxint, hxpl⟩ hxW).trans hxn
  -- the minimal vector
  obtain ⟨y, hy, hy0, hylam⟩ := hlam
  by_cases hWy : dot w y = 0
  · have hyi : y i = 0 := by rw [← hW y hy.2]; exact hWy
    obtain ⟨yj, hyj⟩ := hy.1 j
    obtain ⟨yk, hyk⟩ := hy.1 k
    have hker : b1 * yj + b2 * yk = 0 := by
      have h := (hplane y).mp hy.2
      rw [hyi, hyj, hyk] at h
      have h' : B * yj + B' * yk = 0 := by exact_mod_cast h.symm
      rw [hB1, hB2] at h'
      have : g * (b1 * yj + b2 * yk) = 0 := by linear_combination h'
      exact (mul_eq_zero.mp this).resolve_left hg.ne'
    have hne : yj ≠ 0 ∨ yk ≠ 0 := by
      by_contra h
      push Not at h
      apply hy0
      funext n
      rcases cover3 i j k n hij hik hjk with rfl | rfl | rfl
      · exact hyi
      · rw [hyj, h.1]; simp
      · rw [hyk, h.2]; simp
    have hm := kernel_large b1 b2 yj yk hb1 hb2 hcop hker hne
    have hmlam : (m : ℝ) ≤ lam := by
      rw [← hylam]
      have a1 : ((|yj| : ℤ) : ℝ) ≤ supn y := by rw [Int.cast_abs, ← hyj]; exact abs_le_supn y j
      have a2 : ((|yk| : ℤ) : ℝ) ≤ supn y := by rw [Int.cast_abs, ← hyk]; exact abs_le_supn y k
      calc (m : ℝ) ≤ ((max |yj| |yk| : ℤ) : ℝ) := by exact_mod_cast hm
        _ = max ((|yj| : ℤ) : ℝ) ((|yk| : ℤ) : ℝ) := by push_cast; rfl
        _ ≤ supn y := max_le a1 a2
    calc M ≤ ((max g (m - 1) : ℤ) : ℝ) := hMx
      _ = max (g : ℝ) ((m : ℝ) - 1) := by push_cast; rfl
      _ ≤ max (Δ / L1) lam := max_le_max hgΔ (by linarith)
  · exact le_max_of_le_right (hylam ▸ hMmin y hy hWy)


open R106.Family1 R106.Bridge

/-- **Proposition F1, family (1a) with `b = q` prime** (`1 + q = r^ρ s^σ`). -/
theorem F1_family1a (q r s ρ σ : ℕ) (hq : q.Prime) (hr : r.Prime) (hs : s.Prime)
    (hρ : 1 ≤ ρ) (hσ : 1 ≤ σ)
    (z u : Fin 3 → ℝ) (L1 Δ M lam : ℝ)
    (hz : dot (lin1a q r s 1 ρ σ) z = 0) (hzK : supn z ≤ 1) (hWz : dot (w1a q 1) z = L1)
    (hL1 : 0 < L1) (hu : u ∈ intPlane (lin1a q r s 1 ρ σ)) (hWu : dot (w1a q 1) u = Δ)
    (hΔ : 0 < Δ)
    (hMmin : ∀ x ∈ intPlane (lin1a q r s 1 ρ σ), dot (w1a q 1) x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane (lin1a q r s 1 ρ σ), y ≠ 0 ∧ supn y = lam) :
    M ≤ max (Δ / L1) lam := by
  have _ := hq
  have hBpos : 0 < ((ρ * r ^ (ρ - 1) * s ^ σ : ℕ) : ℤ) := by
    have := hr.pos; have := hs.pos; positivity
  have hB'pos : 0 < ((σ * r ^ ρ * s ^ (σ - 1) : ℕ) : ℤ) := by
    have := hr.pos; have := hs.pos; positivity
  refine ratio_one _ _ z u L1 Δ M lam 0 1 2 (by decide) (by decide) (by decide) _ _ hBpos hB'pos
    ?_ ?_ hz hzK hWz hL1 hu hWu hΔ hMmin hlam
  · intro x
    simp only [dot, lin1a]
    push_cast
    simp
    constructor <;> intro h <;> linarith
  · intro x _
    simp [dot, w1a]

/-- **Proposition F1, family (1b) with `c = s` prime** (`1 + q^β r^ρ = s`). -/
theorem F1_family1b (q r s β ρ : ℕ) (hq : q.Prime) (hr : r.Prime) (_hs : s.Prime)
    (hβ : 1 ≤ β) (hρ : 1 ≤ ρ)
    (z u : Fin 3 → ℝ) (L1 Δ M lam : ℝ)
    (hz : dot (lin1b q r s β ρ 1) z = 0) (hzK : supn z ≤ 1) (hWz : dot (w1b q r β ρ) z = L1)
    (hL1 : 0 < L1) (hu : u ∈ intPlane (lin1b q r s β ρ 1)) (hWu : dot (w1b q r β ρ) u = Δ)
    (hΔ : 0 < Δ)
    (hMmin : ∀ x ∈ intPlane (lin1b q r s β ρ 1), dot (w1b q r β ρ) x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane (lin1b q r s β ρ 1), y ≠ 0 ∧ supn y = lam) :
    M ≤ max (Δ / L1) lam := by
  have hBpos : 0 < ((β * q ^ (β - 1) * r ^ ρ : ℕ) : ℤ) := by
    have := hr.pos; have := hq.pos; positivity
  have hB'pos : 0 < ((ρ * q ^ β * r ^ (ρ - 1) : ℕ) : ℤ) := by
    have := hr.pos; have := hq.pos; positivity
  refine ratio_one _ _ z u L1 Δ M lam 2 0 1 (by decide) (by decide) (by decide) _ _ hBpos hB'pos
    ?_ ?_ hz hzK hWz hL1 hu hWu hΔ hMmin hlam
  · intro x
    simp only [dot, lin1b]
    push_cast
    simp
    constructor <;> intro h <;> linarith
  · intro x hx
    simp only [dot, lin1b] at hx
    simp only [dot, w1b]
    simp at hx ⊢
    linarith

/-- **Proposition F1 (1a)** with Pasten's general `lin`, `w`: `1 + q = r^ρ s^σ`, `q` prime. -/
theorem F1_family1a_pasten (q r s ρ σ : ℕ) (hq : q.Prime) (hr : r.Prime) (hs : s.Prime)
    (hqr : q ≠ r) (hqs : q ≠ s) (hrs : r ≠ s) (hρ : 1 ≤ ρ) (hσ : 1 ≤ σ)
    (_hsum : 1 + q = r ^ ρ * s ^ σ)
    (z u : Fin 3 → ℝ) (L1 Δ M lam : ℝ)
    (hz : dot (linP 1 q (r ^ ρ * s ^ σ) ![q, r, s]) z = 0) (hzK : supn z ≤ 1)
    (hWz : dot (wP 1 q ![q, r, s]) z = L1) (hL1 : 0 < L1)
    (hu : u ∈ intPlane (linP 1 q (r ^ ρ * s ^ σ) ![q, r, s]))
    (hWu : dot (wP 1 q ![q, r, s]) u = Δ) (hΔ : 0 < Δ)
    (hMmin : ∀ x ∈ intPlane (linP 1 q (r ^ ρ * s ^ σ) ![q, r, s]),
      dot (wP 1 q ![q, r, s]) x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane (linP 1 q (r ^ ρ * s ^ σ) ![q, r, s]), y ≠ 0 ∧ supn y = lam) :
    M ≤ max (Δ / L1) lam := by
  have hl := linP_family1a (β := 1) hq hr hs hqr hqs hrs le_rfl hρ hσ
  have hw := wP_family1a (r := r) (s := s) (β := 1) hq hqr hqs le_rfl
  rw [pow_one] at hl hw
  rw [hl] at hz hu hMmin hlam
  rw [hw] at hWz hWu hMmin
  exact F1_family1a q r s ρ σ hq hr hs hρ hσ z u L1 Δ M lam hz hzK hWz hL1 hu hWu hΔ hMmin hlam

/-- **Proposition F1 (1b)** with Pasten's general `lin`, `w`: `1 + q^β r^ρ = s`, `s` prime. -/
theorem F1_family1b_pasten (q r s β ρ : ℕ) (hq : q.Prime) (hr : r.Prime) (hs : s.Prime)
    (hqr : q ≠ r) (hqs : q ≠ s) (hrs : r ≠ s) (hβ : 1 ≤ β) (hρ : 1 ≤ ρ)
    (_hsum : 1 + q ^ β * r ^ ρ = s)
    (z u : Fin 3 → ℝ) (L1 Δ M lam : ℝ)
    (hz : dot (linP 1 (q ^ β * r ^ ρ) s ![q, r, s]) z = 0) (hzK : supn z ≤ 1)
    (hWz : dot (wP 1 (q ^ β * r ^ ρ) ![q, r, s]) z = L1) (hL1 : 0 < L1)
    (hu : u ∈ intPlane (linP 1 (q ^ β * r ^ ρ) s ![q, r, s]))
    (hWu : dot (wP 1 (q ^ β * r ^ ρ) ![q, r, s]) u = Δ) (hΔ : 0 < Δ)
    (hMmin : ∀ x ∈ intPlane (linP 1 (q ^ β * r ^ ρ) s ![q, r, s]),
      dot (wP 1 (q ^ β * r ^ ρ) ![q, r, s]) x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane (linP 1 (q ^ β * r ^ ρ) s ![q, r, s]), y ≠ 0 ∧ supn y = lam) :
    M ≤ max (Δ / L1) lam := by
  have hl := linP_family1b (σ := 1) hq hr hs hqr hqs hrs hβ hρ le_rfl
  have hw := wP_family1b hq hr hqr hqs hrs hβ hρ
  rw [pow_one] at hl
  rw [hl] at hz hu hMmin hlam
  rw [hw] at hWz hWu hMmin
  exact F1_family1b q r s β ρ hq hr hs hβ hρ z u L1 Δ M lam hz hzK hWz hL1 hu hWu hΔ hMmin hlam

end R106.F1
