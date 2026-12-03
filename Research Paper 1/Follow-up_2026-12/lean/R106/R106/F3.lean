import Mathlib
import R106.F1

/-!
# Proposition F3.4: a ratio-1 criterion for all of family (1)

Follow-up v1 (2026-12), written proof in `docs/followup_2026-12/F3_family1_reduction.md` (F3.3, F3.4).

On the plane `A·x_i = B·x_j + B'·x_k` with `W(x) = A·x_i` (`A, B, B' > 0`), put `g = gcd(B, B')`,
`b₁ = B/g`, `b₂ = B'/g`, `d = gcd(A, g)`, `A' = A/d`, `g' = g/d`, `m = max(b₁, b₂)`.

**Criterion.** If `A' + (b₁ - 1)(b₂ - 1) ≤ (b₁ + b₂)·max(g', m)`, then `M ≤ max(Δ/L1, lam)`
(ratio 1). F1 is the case `A = 1` (`crit_of_A_one`).

Ingredients: every admissible `Δ` is `≥ A·g'` and every admissible `L1` is `≤ A`, so `g' ≤ Δ/L1`;
the Frobenius-type bound (`small_sol`) gives `x ∈ Λ` with `W(x) = A g' ≠ 0` and `‖x‖∞ ≤ max(g', m)`;
`Λ₀` vectors have norm `≥ m` (`F1.kernel_large`).
-/

namespace R106.F3

open R106.GeomThree R106.TheoremSFull

/-- Frobenius-type bound, case `b₂ ≤ b₁`. -/
lemma small_sol_le (b1 b2 n K : ℤ) (h1 : 0 < b1) (h2 : 0 < b2) (hc : IsCoprime b1 b2)
    (hle : b2 ≤ b1) (hn : 0 ≤ n) (hK1 : b1 - 1 ≤ 2 * K)
    (hK2 : (b1 - 1) * (b2 - 1) ≤ (b1 + b2) * K - n) :
    ∃ x1 x2 : ℤ, b1 * x1 + b2 * x2 = n ∧ |x1| ≤ K ∧ |x2| ≤ K := by
  obtain ⟨u, v, huv⟩ := hc
  set x := (b1 + b2) * K - n with hx
  set i2 := (x * v) % b1 with hi2
  set q := (x * v) / b1 with hq
  set i1 := x * u + b2 * q with hi1
  have hdiv : (x * v) % b1 + b1 * ((x * v) / b1) = x * v := Int.emod_add_mul_ediv _ _
  have hid : b1 * i1 + b2 * i2 = x := by
    rw [hi1, hi2]
    linear_combination b2 * hdiv + x * huv
  have h20 : 0 ≤ i2 := Int.emod_nonneg _ h1.ne'
  have h2lt : i2 < b1 := Int.emod_lt_of_pos _ h1
  have hK0 : 0 ≤ K := by omega
  have h10 : 0 ≤ i1 := by
    by_contra h
    push Not at h
    have : b1 * i1 ≤ -b1 := by nlinarith
    nlinarith
  have h1le : i1 ≤ 2 * K := by
    by_contra h
    push Not at h
    have : b1 * (2 * K) < b1 * i1 := by nlinarith
    nlinarith
  refine ⟨K - i1, K - i2, ?_, ?_, ?_⟩
  · linear_combination -hid
  · rw [abs_le]; constructor <;> omega
  · rw [abs_le]; constructor <;> omega

/-- Frobenius-type bound (F3.3, upper bound): `b₁x₁ + b₂x₂ = n` has a solution with
`|x_i| ≤ K` once `max(b₁, b₂) - 1 ≤ 2K` and `(b₁ - 1)(b₂ - 1) ≤ (b₁ + b₂)K - n`. -/
lemma small_sol (b1 b2 n K : ℤ) (h1 : 0 < b1) (h2 : 0 < b2) (hc : IsCoprime b1 b2)
    (hn : 0 ≤ n) (hK1 : max b1 b2 - 1 ≤ 2 * K)
    (hK2 : (b1 - 1) * (b2 - 1) ≤ (b1 + b2) * K - n) :
    ∃ x1 x2 : ℤ, b1 * x1 + b2 * x2 = n ∧ |x1| ≤ K ∧ |x2| ≤ K := by
  rcases le_total b2 b1 with hle | hle
  · exact small_sol_le b1 b2 n K h1 h2 hc hle hn
      (le_trans (by simp) hK1) hK2
  · obtain ⟨y1, y2, hy, hy1, hy2⟩ := small_sol_le b2 b1 n K h2 h1 hc.symm hle hn
      (le_trans (by simp) hK1) (by linarith [mul_comm (b1 - 1) (b2 - 1)])
    exact ⟨y2, y1, by linarith, hy2, hy1⟩

/-- The criterion of Corollary F3.4, in terms of `A, B, B'`. -/
def crit (A B B' : ℤ) : Prop :=
  let g : ℤ := (Int.gcd B B' : ℤ)
  let d : ℤ := (Int.gcd A g : ℤ)
  A / d + (B / g - 1) * (B' / g - 1) ≤ (B / g + B' / g) * max (g / d) (max (B / g) (B' / g))

/-- Coprime quotients by a gcd. -/
lemma coprime_div_gcd (B B' : ℤ) (hB : 0 < B) :
    IsCoprime (B / (Int.gcd B B' : ℤ)) (B' / (Int.gcd B B' : ℤ)) := by
  set g : ℤ := (Int.gcd B B' : ℤ) with hgdef
  have hg : 0 < g := by rw [hgdef]; exact_mod_cast Int.gcd_pos_of_ne_zero_left _ hB.ne'
  have hB1 : B = g * (B / g) := (Int.mul_ediv_cancel' (Int.gcd_dvd_left B B')).symm
  have hB2 : B' = g * (B' / g) := (Int.mul_ediv_cancel' (Int.gcd_dvd_right B B')).symm
  have hbez := Int.gcd_eq_gcd_ab B B'
  refine ⟨Int.gcdA B B', Int.gcdB B B', ?_⟩
  have h' : g * (Int.gcdA B B' * (B / g) + Int.gcdB B B' * (B' / g)) = g * 1 := by
    rw [hgdef] at hB1 hB2 ⊢
    linear_combination -hbez - Int.gcdA B B' * hB1 - Int.gcdB B B' * hB2
  exact mul_left_cancel₀ hg.ne' h'

/-- **Corollary F3.4, abstract form.** -/
theorem ratio_one_crit (lin w z u : Fin 3 → ℝ) (L1 Δ M lam : ℝ) (i j k : Fin 3)
    (hij : i ≠ j) (hik : i ≠ k) (hjk : j ≠ k) (A B B' : ℤ) (hA : 0 < A) (hB : 0 < B)
    (hB' : 0 < B')
    (hplane : ∀ x, dot lin x = 0 ↔ (A : ℝ) * x i = B * x j + B' * x k)
    (hW : ∀ x, dot lin x = 0 → dot w x = A * x i)
    (hcrit : crit A B B')
    (hz : dot lin z = 0) (hzK : supn z ≤ 1) (hWz : dot w z = L1) (hL1 : 0 < L1)
    (hu : u ∈ intPlane lin) (hWu : dot w u = Δ) (hΔ : 0 < Δ)
    (hMmin : ∀ x ∈ intPlane lin, dot w x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane lin, y ≠ 0 ∧ supn y = lam) :
    M ≤ max (Δ / L1) lam := by
  -- g, b₁, b₂
  set g : ℤ := (Int.gcd B B' : ℤ) with hgdef
  have hg : 0 < g := by rw [hgdef]; exact_mod_cast Int.gcd_pos_of_ne_zero_left _ hB.ne'
  have hB1 : B = g * (B / g) := (Int.mul_ediv_cancel' (Int.gcd_dvd_left B B')).symm
  have hB2 : B' = g * (B' / g) := (Int.mul_ediv_cancel' (Int.gcd_dvd_right B B')).symm
  set b1 := B / g with hb1def
  set b2 := B' / g with hb2def
  have hb1 : 0 < b1 := by by_contra h; push Not at h; nlinarith
  have hb2 : 0 < b2 := by by_contra h; push Not at h; nlinarith
  have hcop : IsCoprime b1 b2 := coprime_div_gcd B B' hB
  -- d, A', g'
  set d : ℤ := (Int.gcd A g : ℤ) with hddef
  have hd : 0 < d := by rw [hddef]; exact_mod_cast Int.gcd_pos_of_ne_zero_left _ hA.ne'
  have hA1 : A = d * (A / d) := (Int.mul_ediv_cancel' (Int.gcd_dvd_left A g)).symm
  have hg1 : g = d * (g / d) := (Int.mul_ediv_cancel' (Int.gcd_dvd_right A g)).symm
  set A' := A / d with hA'def
  set g' := g / d with hg'def
  have hA' : 0 < A' := by by_contra h; push Not at h; nlinarith
  have hg' : 0 < g' := by by_contra h; push Not at h; nlinarith
  have hcop' : IsCoprime A' g' := coprime_div_gcd A g hA
  set m := max b1 b2 with hmdef
  have hcrit' : A' + (b1 - 1) * (b2 - 1) ≤ (b1 + b2) * max g' m := hcrit
  -- L1 ≤ A
  have hL1le : L1 ≤ A := by
    rw [← hWz, hW z hz]
    have hzi : |z i| ≤ 1 := le_trans (abs_le_supn z i) hzK
    have hAr : (0 : ℝ) < A := by exact_mod_cast hA
    nlinarith [le_abs_self (z i)]
  -- g' ≤ Δ / L1
  have hgΔ : (g' : ℝ) ≤ Δ / L1 := by
    obtain ⟨ui, hui⟩ := hu.1 i
    obtain ⟨uj, huj⟩ := hu.1 j
    obtain ⟨uk, huk⟩ := hu.1 k
    have hpl : A * ui = B * uj + B' * uk := by
      have h := (hplane u).mp hu.2
      rw [hui, huj, huk] at h
      exact_mod_cast h
    have hΔeq : Δ = ((A * ui : ℤ) : ℝ) := by
      rw [← hWu, hW u hu.2, hui]; push_cast; ring
    have hpos : 0 < A * ui := by
      have : (0 : ℝ) < ((A * ui : ℤ) : ℝ) := hΔeq ▸ hΔ
      exact_mod_cast this
    have hui0 : 0 < ui := by
      by_contra h; push Not at h; nlinarith
    have hdv : g' ∣ A' * ui := by
      refine ⟨b1 * uj + b2 * uk, ?_⟩
      have : d * (A' * ui) = d * (g' * (b1 * uj + b2 * uk)) := by
        rw [hA1, hB1, hB2, hg1] at hpl
        linear_combination hpl
      exact mul_left_cancel₀ hd.ne' this
    have hdv' : g' ∣ ui := hcop'.symm.dvd_of_dvd_mul_left hdv
    have hgui : g' ≤ ui := Int.le_of_dvd hui0 hdv'
    have hr1 : (g' : ℝ) ≤ ui := by exact_mod_cast hgui
    have hAr : (0 : ℝ) < A := by exact_mod_cast hA
    have hg'r : (0 : ℝ) < g' := by exact_mod_cast hg'
    rw [le_div_iff₀ hL1, hΔeq]
    push_cast
    nlinarith
  -- the short vector with `W = A g'`
  set K := max g' m with hKdef
  have hmK : m ≤ K := le_max_right _ _
  obtain ⟨x1, x2, hx12, hx1, hx2⟩ := small_sol b1 b2 A' K hb1 hb2 hcop hA'.le (by omega)
    (by linarith)
  let x : Fin 3 → ℝ := fun n => if n = i then (g' : ℝ) else if n = j then (x1 : ℝ) else (x2 : ℝ)
  have hxi : x i = g' := by simp [x]
  have hxj : x j = x1 := by simp [x, hij.symm]
  have hxk : x k = x2 := by simp [x, hik.symm, hjk.symm]
  have hxint : ∀ n, ∃ e : ℤ, x n = e := by
    intro n
    rcases F1.cover3 i j k n hij hik hjk with rfl | rfl | rfl
    · exact ⟨g', hxi⟩
    · exact ⟨x1, hxj⟩
    · exact ⟨x2, hxk⟩
  have hxpl : dot lin x = 0 := by
    rw [hplane x, hxi, hxj, hxk]
    have : A * g' = B * x1 + B' * x2 := by
      rw [hB1, hB2, hA1, hg1]; linear_combination (-(d * g')) * hx12
    exact_mod_cast this
  have hxW : dot w x ≠ 0 := by
    rw [hW x hxpl, hxi]
    have : (0 : ℝ) < (A : ℝ) * g' := by
      have := hA; have := hg'; positivity
    exact this.ne'
  have hxn : supn x ≤ (K : ℝ) := by
    apply supn_le
    intro n
    rcases F1.cover3 i j k n hij hik hjk with rfl | rfl | rfl
    · rw [hxi, abs_of_pos (by exact_mod_cast hg')]; exact_mod_cast le_max_left _ _
    · rw [hxj, ← Int.cast_abs]; exact_mod_cast hx1
    · rw [hxk, ← Int.cast_abs]; exact_mod_cast hx2
  have hMx : M ≤ (K : ℝ) := (hMmin x ⟨hxint, hxpl⟩ hxW).trans hxn
  -- the minimal vector
  obtain ⟨y, hy, hy0, hylam⟩ := hlam
  by_cases hWy : dot w y = 0
  · have hyi : y i = 0 := by
      have h := hW y hy.2
      rw [hWy] at h
      have hAr : (A : ℝ) ≠ 0 := by exact_mod_cast hA.ne'
      exact (mul_eq_zero.mp h.symm).resolve_left hAr
    obtain ⟨yj, hyj⟩ := hy.1 j
    obtain ⟨yk, hyk⟩ := hy.1 k
    have hker : b1 * yj + b2 * yk = 0 := by
      have h := (hplane y).mp hy.2
      rw [hyi, hyj, hyk] at h
      have h' : B * yj + B' * yk = 0 := by
        have : ((B * yj + B' * yk : ℤ) : ℝ) = 0 := by push_cast; linarith
        exact_mod_cast this
      rw [hB1, hB2] at h'
      have : g * (b1 * yj + b2 * yk) = 0 := by linear_combination h'
      exact (mul_eq_zero.mp this).resolve_left hg.ne'
    have hne : yj ≠ 0 ∨ yk ≠ 0 := by
      by_contra h
      push Not at h
      apply hy0
      funext n
      rcases F1.cover3 i j k n hij hik hjk with rfl | rfl | rfl
      · exact hyi
      · rw [hyj, h.1]; simp
      · rw [hyk, h.2]; simp
    have hm := F1.kernel_large b1 b2 yj yk hb1 hb2 hcop hker hne
    have hmlam : (m : ℝ) ≤ lam := by
      rw [← hylam]
      have a1 : ((|yj| : ℤ) : ℝ) ≤ supn y := by rw [Int.cast_abs, ← hyj]; exact abs_le_supn y j
      have a2 : ((|yk| : ℤ) : ℝ) ≤ supn y := by rw [Int.cast_abs, ← hyk]; exact abs_le_supn y k
      calc (m : ℝ) ≤ ((max |yj| |yk| : ℤ) : ℝ) := by exact_mod_cast hm
        _ = max ((|yj| : ℤ) : ℝ) ((|yk| : ℤ) : ℝ) := by push_cast; rfl
        _ ≤ supn y := max_le a1 a2
    calc M ≤ (K : ℝ) := hMx
      _ = max (g' : ℝ) (m : ℝ) := by rw [hKdef]; push_cast; rfl
      _ ≤ max (Δ / L1) lam := max_le_max hgΔ hmlam
  · exact le_max_of_le_right (hylam ▸ hMmin y hy hWy)

/-- F1 is the case `A = 1` of the criterion. -/
lemma crit_of_A_one (B B' : ℤ) (hB : 0 < B) (hB' : 0 < B') : crit 1 B B' := by
  show (1 : ℤ) / _ + _ ≤ _
  set g : ℤ := (Int.gcd B B' : ℤ) with hgdef
  have hg : 0 < g := by rw [hgdef]; exact_mod_cast Int.gcd_pos_of_ne_zero_left _ hB.ne'
  have hB1 : B = g * (B / g) := (Int.mul_ediv_cancel' (Int.gcd_dvd_left B B')).symm
  have hB2 : B' = g * (B' / g) := (Int.mul_ediv_cancel' (Int.gcd_dvd_right B B')).symm
  have hb1 : 0 < B / g := by by_contra h; push Not at h; nlinarith
  have hb2 : 0 < B' / g := by by_contra h; push Not at h; nlinarith
  have hd : ((Int.gcd 1 g : ℕ) : ℤ) = 1 := by simp
  rw [hd, Int.ediv_one]
  have hm : B / g ≤ max (g / 1) (max (B / g) (B' / g)) :=
    le_max_of_le_right (le_max_left _ _)
  have hm' : B' / g ≤ max (g / 1) (max (B / g) (B' / g)) :=
    le_max_of_le_right (le_max_right _ _)
  nlinarith

open R106.Family1 R106.Bridge

/-- **Corollary F3.4, family (1a)**, any exponent: `1 + q^β = r^ρ s^σ`. -/
theorem F3_family1a (q r s β ρ σ : ℕ) (hq : q.Prime) (hr : r.Prime) (hs : s.Prime)
    (hqr : q ≠ r) (hqs : q ≠ s) (hrs : r ≠ s) (hβ : 1 ≤ β) (hρ : 1 ≤ ρ) (hσ : 1 ≤ σ)
    (_hsum : 1 + q ^ β = r ^ ρ * s ^ σ)
    (hcrit : crit ((β * q ^ (β - 1) : ℕ) : ℤ) ((ρ * r ^ (ρ - 1) * s ^ σ : ℕ) : ℤ)
      ((σ * r ^ ρ * s ^ (σ - 1) : ℕ) : ℤ))
    (z u : Fin 3 → ℝ) (L1 Δ M lam : ℝ)
    (hz : dot (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]) z = 0) (hzK : supn z ≤ 1)
    (hWz : dot (wP 1 (q ^ β) ![q, r, s]) z = L1) (hL1 : 0 < L1)
    (hu : u ∈ intPlane (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]))
    (hWu : dot (wP 1 (q ^ β) ![q, r, s]) u = Δ) (hΔ : 0 < Δ)
    (hMmin : ∀ x ∈ intPlane (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]),
      dot (wP 1 (q ^ β) ![q, r, s]) x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]), y ≠ 0 ∧ supn y = lam) :
    M ≤ max (Δ / L1) lam := by
  rw [linP_family1a hq hr hs hqr hqs hrs hβ hρ hσ] at hz hu hMmin hlam
  rw [wP_family1a hq hqr hqs hβ] at hWz hWu hMmin
  have hApos : 0 < ((β * q ^ (β - 1) : ℕ) : ℤ) := by
    have := hq.pos; have : 0 < β := hβ; positivity
  have hBpos : 0 < ((ρ * r ^ (ρ - 1) * s ^ σ : ℕ) : ℤ) := by
    have := hr.pos; have := hs.pos; have : 0 < ρ := hρ; positivity
  have hB'pos : 0 < ((σ * r ^ ρ * s ^ (σ - 1) : ℕ) : ℤ) := by
    have := hr.pos; have := hs.pos; have : 0 < σ := hσ; positivity
  refine ratio_one_crit _ _ z u L1 Δ M lam 0 1 2 (by decide) (by decide) (by decide) _ _ _
    hApos hBpos hB'pos ?_ ?_ hcrit hz hzK hWz hL1 hu hWu hΔ hMmin hlam
  · intro x
    simp only [dot, lin1a]
    push_cast
    simp
    constructor <;> intro h <;> linarith
  · intro x _
    simp [dot, w1a]

/-- **Corollary F3.4, family (1b)**, any exponent: `1 + q^β r^ρ = s^σ`. -/
theorem F3_family1b (q r s β ρ σ : ℕ) (hq : q.Prime) (hr : r.Prime) (hs : s.Prime)
    (hqr : q ≠ r) (hqs : q ≠ s) (hrs : r ≠ s) (hβ : 1 ≤ β) (hρ : 1 ≤ ρ) (hσ : 1 ≤ σ)
    (_hsum : 1 + q ^ β * r ^ ρ = s ^ σ)
    (hcrit : crit ((σ * s ^ (σ - 1) : ℕ) : ℤ) ((β * q ^ (β - 1) * r ^ ρ : ℕ) : ℤ)
      ((ρ * q ^ β * r ^ (ρ - 1) : ℕ) : ℤ))
    (z u : Fin 3 → ℝ) (L1 Δ M lam : ℝ)
    (hz : dot (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s]) z = 0) (hzK : supn z ≤ 1)
    (hWz : dot (wP 1 (q ^ β * r ^ ρ) ![q, r, s]) z = L1) (hL1 : 0 < L1)
    (hu : u ∈ intPlane (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s]))
    (hWu : dot (wP 1 (q ^ β * r ^ ρ) ![q, r, s]) u = Δ) (hΔ : 0 < Δ)
    (hMmin : ∀ x ∈ intPlane (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s]),
      dot (wP 1 (q ^ β * r ^ ρ) ![q, r, s]) x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s]),
      y ≠ 0 ∧ supn y = lam) :
    M ≤ max (Δ / L1) lam := by
  rw [linP_family1b hq hr hs hqr hqs hrs hβ hρ hσ] at hz hu hMmin hlam
  rw [wP_family1b hq hr hqr hqs hrs hβ hρ] at hWz hWu hMmin
  have hApos : 0 < ((σ * s ^ (σ - 1) : ℕ) : ℤ) := by
    have := hs.pos; have : 0 < σ := hσ; positivity
  have hBpos : 0 < ((β * q ^ (β - 1) * r ^ ρ : ℕ) : ℤ) := by
    have := hr.pos; have := hq.pos; have : 0 < β := hβ; positivity
  have hB'pos : 0 < ((ρ * q ^ β * r ^ (ρ - 1) : ℕ) : ℤ) := by
    have := hr.pos; have := hq.pos; have : 0 < ρ := hρ; positivity
  refine ratio_one_crit _ _ z u L1 Δ M lam 2 0 1 (by decide) (by decide) (by decide) _ _ _
    hApos hBpos hB'pos ?_ ?_ hcrit hz hzK hWz hL1 hu hWu hΔ hMmin hlam
  · intro x
    simp only [dot, lin1b]
    push_cast
    simp
    constructor <;> intro h <;> linarith
  · intro x hx
    simp only [dot, lin1b] at hx
    simp only [dot, w1b]
    push_cast at hx ⊢
    simp at hx ⊢
    linarith

end R106.F3
