import Mathlib
import R106.F3

/-!
# Proposition F3.6: an explicit bound on the ratio in family (1)

Follow-up v1 (2026-12), written proof in `docs/followup_2026-12/F3_family1_reduction.md` (F3.6).

Same setting as `F3.lean`: plane `A·x_i = B·x_j + B'·x_k`, `W(x) = A·x_i`, with `g`, `b₁`, `b₂`, `d`,
`A'`, `g'`, `m` as there. Put `Y = max(A', (b₁+b₂)·m, (b₁+b₂)·g')`. Then, with no criterion,

  `M · Y ≤ (Y + b₁b₂) · max(Δ/L1, lam)`,

i.e. `M ≤ (1 + b₁b₂/Y)·max(Δ/L1, lam)`, for every admissible `z, u` and every attained `lam`.
-/

namespace R106.F3

open R106.GeomThree R106.TheoremSFull

/-- `g = gcd(B, B')`. -/
def gg (B B' : ℤ) : ℤ := (Int.gcd B B' : ℤ)
/-- `d = gcd(A, g)`. -/
def dd (A B B' : ℤ) : ℤ := (Int.gcd A (gg B B') : ℤ)
/-- `Y = max(A', (b₁+b₂)·m, (b₁+b₂)·g')`. -/
def YY (A B B' : ℤ) : ℤ :=
  max (A / dd A B B')
    (max ((B / gg B B' + B' / gg B B') * max (B / gg B B') (B' / gg B B'))
      ((B / gg B B' + B' / gg B B') * (gg B B' / dd A B B')))

/-- **Proposition F3.6, abstract form.** -/
theorem ratio_bound (lin w z u : Fin 3 → ℝ) (L1 Δ M lam : ℝ) (i j k : Fin 3)
    (hij : i ≠ j) (hik : i ≠ k) (hjk : j ≠ k) (A B B' : ℤ) (hA : 0 < A) (hB : 0 < B)
    (hB' : 0 < B')
    (hplane : ∀ x, dot lin x = 0 ↔ (A : ℝ) * x i = B * x j + B' * x k)
    (hW : ∀ x, dot lin x = 0 → dot w x = A * x i)
    (hz : dot lin z = 0) (hzK : supn z ≤ 1) (hWz : dot w z = L1) (hL1 : 0 < L1)
    (hu : u ∈ intPlane lin) (hWu : dot w u = Δ) (hΔ : 0 < Δ)
    (hMmin : ∀ x ∈ intPlane lin, dot w x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane lin, y ≠ 0 ∧ supn y = lam) :
    M * (YY A B B' : ℝ) ≤
      ((YY A B B' + (B / gg B B') * (B' / gg B B') : ℤ) : ℝ) * max (Δ / L1) lam := by
  -- g, b₁, b₂
  set g : ℤ := gg B B' with hgdef
  have hg : 0 < g := by
    rw [hgdef, gg]; exact_mod_cast Int.gcd_pos_of_ne_zero_left _ hB.ne'
  have hB1 : B = g * (B / g) := (Int.mul_ediv_cancel' (Int.gcd_dvd_left B B')).symm
  have hB2 : B' = g * (B' / g) := (Int.mul_ediv_cancel' (Int.gcd_dvd_right B B')).symm
  set b1 := B / g with hb1def
  set b2 := B' / g with hb2def
  have hb1 : 0 < b1 := by by_contra h; push Not at h; nlinarith
  have hb2 : 0 < b2 := by by_contra h; push Not at h; nlinarith
  have hcop : IsCoprime b1 b2 := coprime_div_gcd B B' hB
  -- d, A', g'
  set d : ℤ := dd A B B' with hddef
  have hd : 0 < d := by
    rw [hddef, dd]; exact_mod_cast Int.gcd_pos_of_ne_zero_left _ hA.ne'
  have hA1 : A = d * (A / d) := (Int.mul_ediv_cancel' (Int.gcd_dvd_left A g)).symm
  have hg1 : g = d * (g / d) := (Int.mul_ediv_cancel' (Int.gcd_dvd_right A g)).symm
  set A' := A / d with hA'def
  set g' := g / d with hg'def
  have hA' : 0 < A' := by by_contra h; push Not at h; nlinarith
  have hg' : 0 < g' := by by_contra h; push Not at h; nlinarith
  have hcop' : IsCoprime A' g' := coprime_div_gcd A g hA
  set m := max b1 b2 with hmdef
  set Bs := b1 + b2 with hBsdef
  have hBs : 0 < Bs := by omega
  set Y := YY A B B' with hYdef
  have hYeq : Y = max A' (max (Bs * m) (Bs * g')) := rfl
  have hY0 : 0 < Y := lt_of_lt_of_le hA' (le_max_left _ _)
  -- admissible Δ ≥ A g', admissible L1 ≤ B + B'
  have hΔA : (A : ℝ) * g' ≤ Δ := by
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
    have hgui : g' ≤ ui := Int.le_of_dvd hui0 (hcop'.symm.dvd_of_dvd_mul_left hdv)
    have : A * g' ≤ A * ui := mul_le_mul_of_nonneg_left hgui hA.le
    rw [hΔeq]; exact_mod_cast this
  have hL1A : L1 ≤ A := by
    rw [← hWz, hW z hz]
    have hzi : |z i| ≤ 1 := le_trans (abs_le_supn z i) hzK
    have hAr : (0 : ℝ) < A := by exact_mod_cast hA
    nlinarith [le_abs_self (z i)]
  have hL1B : L1 ≤ (B : ℝ) + B' := by
    rw [← hWz, hW z hz, (hplane z).mp hz]
    have hzj : |z j| ≤ 1 := le_trans (abs_le_supn z j) hzK
    have hzk : |z k| ≤ 1 := le_trans (abs_le_supn z k) hzK
    have hBr : (0 : ℝ) < B := by exact_mod_cast hB
    have hB'r : (0 : ℝ) < B' := by exact_mod_cast hB'
    nlinarith [le_abs_self (z j), le_abs_self (z k)]
  set D := max (Δ / L1) lam with hDdef
  have hDΔ : Δ / L1 ≤ D := le_max_left _ _
  have hAr : (0 : ℝ) < A := by exact_mod_cast hA
  have hg'r : (0 : ℝ) < g' := by exact_mod_cast hg'
  -- g' ≤ Δ/L1 and A' ≤ Bs·Δ/L1
  have hgD : (g' : ℝ) ≤ D := by
    refine le_trans ?_ hDΔ
    rw [le_div_iff₀ hL1]; nlinarith
  have hAD : (A' : ℝ) ≤ Bs * D := by
    have hq : (A' : ℝ) * L1 ≤ Bs * Δ := by
      have e1 : (B : ℝ) + B' = d * g' * Bs := by
        rw [hBsdef]; push_cast
        rw [hB1, hB2, hg1]; push_cast; ring
      have e2 : (A : ℝ) = d * A' := by rw [hA1]; push_cast; ring
      have hdr : (0 : ℝ) < d := by exact_mod_cast hd
      have hA'r : (0 : ℝ) < A' := by exact_mod_cast hA'
      have hBsr : (0 : ℝ) < Bs := by exact_mod_cast hBs
      calc (A' : ℝ) * L1 ≤ A' * (d * g' * Bs) := by
              rw [← e1]; exact mul_le_mul_of_nonneg_left hL1B hA'r.le
        _ = Bs * (A * g') := by rw [e2]; ring
        _ ≤ Bs * Δ := mul_le_mul_of_nonneg_left hΔA hBsr.le
    have hBsr : (0 : ℝ) < Bs := by exact_mod_cast hBs
    have : (A' : ℝ) ≤ Bs * (Δ / L1) := by
      rw [mul_div_assoc', le_div_iff₀ hL1]; exact hq
    exact this.trans (mul_le_mul_of_nonneg_left hDΔ hBsr.le)
  have hD0 : 0 < D := lt_of_lt_of_le hg'r hgD
  have hYr : (0 : ℝ) < Y := by exact_mod_cast hY0
  have hbb : (0 : ℝ) < ((b1 * b2 : ℤ) : ℝ) := by
    have := mul_pos hb1 hb2; exact_mod_cast this
  have hcast : ((Y + b1 * b2 : ℤ) : ℝ) = (Y : ℝ) + ((b1 * b2 : ℤ) : ℝ) := by push_cast; ring
  -- the minimal vector
  obtain ⟨y, hy, hy0, hylam⟩ := hlam
  by_cases hWy : dot w y = 0
  · -- kernel case: lam ≥ m
    have hyi : y i = 0 := by
      have h := hW y hy.2
      rw [hWy] at h
      have hAr' : (A : ℝ) ≠ 0 := hAr.ne'
      exact (mul_eq_zero.mp h.symm).resolve_left hAr'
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
    have hmD : (m : ℝ) ≤ D := by
      refine le_trans ?_ (le_max_right _ _)
      rw [← hylam]
      have a1 : ((|yj| : ℤ) : ℝ) ≤ supn y := by rw [Int.cast_abs, ← hyj]; exact abs_le_supn y j
      have a2 : ((|yk| : ℤ) : ℝ) ≤ supn y := by rw [Int.cast_abs, ← hyk]; exact abs_le_supn y k
      calc (m : ℝ) ≤ ((max |yj| |yk| : ℤ) : ℝ) := by exact_mod_cast hm
        _ = max ((|yj| : ℤ) : ℝ) ((|yk| : ℤ) : ℝ) := by push_cast; rfl
        _ ≤ supn y := max_le a1 a2
    -- Y ≤ Bs·D
    have hBsr : (0 : ℝ) < Bs := by exact_mod_cast hBs
    have hYD : (Y : ℝ) ≤ Bs * D := by
      rw [hYeq]; push_cast
      refine max_le hAD (max_le ?_ ?_)
      · exact mul_le_mul_of_nonneg_left hmD hBsr.le
      · exact mul_le_mul_of_nonneg_left hgD hBsr.le
    -- the short vector
    set Kf := (A' + b1 * b2) / Bs with hKf
    have hdiv : (A' + b1 * b2) % Bs + Bs * Kf = A' + b1 * b2 := Int.emod_add_mul_ediv _ _
    have hr0 : 0 ≤ (A' + b1 * b2) % Bs := Int.emod_nonneg _ hBs.ne'
    have hrlt : (A' + b1 * b2) % Bs < Bs := Int.emod_lt_of_pos _ hBs
    set K := max Kf m with hKdef
    have hKf_le : Kf ≤ K := le_max_left _ _
    have hm_le : m ≤ K := le_max_right _ _
    obtain ⟨x1, x2, hx12, hx1, hx2⟩ := small_sol b1 b2 A' K hb1 hb2 hcop hA'.le (by omega)
      (by nlinarith)
    let x : Fin 3 → ℝ :=
      fun n => if n = i then (g' : ℝ) else if n = j then (x1 : ℝ) else (x2 : ℝ)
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
      rw [hW x hxpl, hxi]; exact (mul_pos hAr hg'r).ne'
    -- g' ≤ m? not needed: bound the first coordinate by D directly
    have hMK : M ≤ max (g' : ℝ) (K : ℝ) := by
      refine (hMmin x ⟨hxint, hxpl⟩ hxW).trans (supn_le ?_)
      intro n
      rcases F1.cover3 i j k n hij hik hjk with rfl | rfl | rfl
      · rw [hxi, abs_of_pos hg'r]; exact le_max_left _ _
      · rw [hxj, ← Int.cast_abs]; exact le_max_of_le_right (by exact_mod_cast hx1)
      · rw [hxk, ← Int.cast_abs]; exact le_max_of_le_right (by exact_mod_cast hx2)
    -- D·Y ≤ (Y + b₁b₂)·D
    have hDY : D * Y ≤ ((Y + b1 * b2 : ℤ) : ℝ) * D := by
      rw [hcast]; nlinarith
    -- Kf·Y ≤ (Y + b₁b₂)·D
    have hKfY : (Kf : ℝ) * Y ≤ ((Y + b1 * b2 : ℤ) : ℝ) * D := by
      have h1 : (Bs : ℝ) * Kf ≤ Y + ((b1 * b2 : ℤ) : ℝ) := by
        have : Bs * Kf ≤ A' + b1 * b2 := by omega
        have hA'Y : A' ≤ Y := by rw [hYeq]; exact le_max_left _ _
        have : Bs * Kf ≤ Y + b1 * b2 := by omega
        exact_mod_cast this
      have h3 : (Bs : ℝ) * (Kf * Y) ≤ Bs * (((Y + b1 * b2 : ℤ) : ℝ) * D) := by
        rw [hcast]
        have hpos : (0 : ℝ) ≤ Y + ((b1 * b2 : ℤ) : ℝ) := by positivity
        calc (Bs : ℝ) * (Kf * Y) = (Bs * Kf) * Y := by ring
          _ ≤ (Y + ((b1 * b2 : ℤ) : ℝ)) * Y := mul_le_mul_of_nonneg_right h1 hYr.le
          _ ≤ (Y + ((b1 * b2 : ℤ) : ℝ)) * (Bs * D) := mul_le_mul_of_nonneg_left hYD hpos
          _ = Bs * ((Y + ((b1 * b2 : ℤ) : ℝ)) * D) := by ring
      exact le_of_mul_le_mul_left h3 hBsr
    have hmY : (m : ℝ) * Y ≤ ((Y + b1 * b2 : ℤ) : ℝ) * D :=
      (mul_le_mul_of_nonneg_right hmD hYr.le).trans hDY
    have hg'Y : (g' : ℝ) * Y ≤ ((Y + b1 * b2 : ℤ) : ℝ) * D :=
      (mul_le_mul_of_nonneg_right hgD hYr.le).trans hDY
    calc M * Y ≤ max (g' : ℝ) (K : ℝ) * Y := mul_le_mul_of_nonneg_right hMK hYr.le
      _ ≤ ((Y + b1 * b2 : ℤ) : ℝ) * D := by
          rcases le_total (g' : ℝ) (K : ℝ) with h | h
          · rw [max_eq_right h]
            rcases le_total Kf m with h' | h'
            · rw [hKdef, max_eq_right h']; exact hmY
            · rw [hKdef, max_eq_left h']; exact hKfY
          · rw [max_eq_left h]; exact hg'Y
  · -- W(y) ≠ 0: M ≤ lam ≤ D
    have hML : M ≤ D := le_max_of_le_right (hylam ▸ hMmin y hy hWy)
    rw [hcast]
    nlinarith

open R106.Family1 R106.Bridge

/-- **Proposition F3.6, family (1a)**, any exponent, Pasten's `lin`, `w`. -/
theorem F3b_family1a (q r s β ρ σ : ℕ) (hq : q.Prime) (hr : r.Prime) (hs : s.Prime)
    (hqr : q ≠ r) (hqs : q ≠ s) (hrs : r ≠ s) (hβ : 1 ≤ β) (hρ : 1 ≤ ρ) (hσ : 1 ≤ σ)
    (_hsum : 1 + q ^ β = r ^ ρ * s ^ σ)
    (z u : Fin 3 → ℝ) (L1 Δ M lam : ℝ)
    (hz : dot (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]) z = 0) (hzK : supn z ≤ 1)
    (hWz : dot (wP 1 (q ^ β) ![q, r, s]) z = L1) (hL1 : 0 < L1)
    (hu : u ∈ intPlane (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]))
    (hWu : dot (wP 1 (q ^ β) ![q, r, s]) u = Δ) (hΔ : 0 < Δ)
    (hMmin : ∀ x ∈ intPlane (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]),
      dot (wP 1 (q ^ β) ![q, r, s]) x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]), y ≠ 0 ∧ supn y = lam) :
    let A : ℤ := ((β * q ^ (β - 1) : ℕ) : ℤ)
    let B : ℤ := ((ρ * r ^ (ρ - 1) * s ^ σ : ℕ) : ℤ)
    let B' : ℤ := ((σ * r ^ ρ * s ^ (σ - 1) : ℕ) : ℤ)
    M * (YY A B B' : ℝ) ≤ ((YY A B B' + (B / gg B B') * (B' / gg B B') : ℤ) : ℝ) * max (Δ / L1) lam := by
  intro A B B'
  rw [linP_family1a hq hr hs hqr hqs hrs hβ hρ hσ] at hz hu hMmin hlam
  rw [wP_family1a hq hqr hqs hβ] at hWz hWu hMmin
  have hApos : 0 < A := by
    have := hq.pos; have : 0 < β := hβ; positivity
  have hBpos : 0 < B := by
    have := hr.pos; have := hs.pos; have : 0 < ρ := hρ; positivity
  have hB'pos : 0 < B' := by
    have := hr.pos; have := hs.pos; have : 0 < σ := hσ; positivity
  refine ratio_bound _ _ z u L1 Δ M lam 0 1 2 (by decide) (by decide) (by decide) A B B'
    hApos hBpos hB'pos ?_ ?_ hz hzK hWz hL1 hu hWu hΔ hMmin hlam
  · intro x
    simp only [dot, lin1a, A, B, B']
    push_cast
    simp
    constructor <;> intro h <;> linarith
  · intro x _
    simp [dot, w1a, A]

/-- **Proposition F3.6, family (1b)**, any exponent, Pasten's `lin`, `w`. -/
theorem F3b_family1b (q r s β ρ σ : ℕ) (hq : q.Prime) (hr : r.Prime) (hs : s.Prime)
    (hqr : q ≠ r) (hqs : q ≠ s) (hrs : r ≠ s) (hβ : 1 ≤ β) (hρ : 1 ≤ ρ) (hσ : 1 ≤ σ)
    (_hsum : 1 + q ^ β * r ^ ρ = s ^ σ)
    (z u : Fin 3 → ℝ) (L1 Δ M lam : ℝ)
    (hz : dot (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s]) z = 0) (hzK : supn z ≤ 1)
    (hWz : dot (wP 1 (q ^ β * r ^ ρ) ![q, r, s]) z = L1) (hL1 : 0 < L1)
    (hu : u ∈ intPlane (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s]))
    (hWu : dot (wP 1 (q ^ β * r ^ ρ) ![q, r, s]) u = Δ) (hΔ : 0 < Δ)
    (hMmin : ∀ x ∈ intPlane (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s]),
      dot (wP 1 (q ^ β * r ^ ρ) ![q, r, s]) x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s]),
      y ≠ 0 ∧ supn y = lam) :
    let A : ℤ := ((σ * s ^ (σ - 1) : ℕ) : ℤ)
    let B : ℤ := ((β * q ^ (β - 1) * r ^ ρ : ℕ) : ℤ)
    let B' : ℤ := ((ρ * q ^ β * r ^ (ρ - 1) : ℕ) : ℤ)
    M * (YY A B B' : ℝ) ≤ ((YY A B B' + (B / gg B B') * (B' / gg B B') : ℤ) : ℝ) * max (Δ / L1) lam := by
  intro A B B'
  rw [linP_family1b hq hr hs hqr hqs hrs hβ hρ hσ] at hz hu hMmin hlam
  rw [wP_family1b hq hr hqr hqs hrs hβ hρ] at hWz hWu hMmin
  have hApos : 0 < A := by
    have := hs.pos; have : 0 < σ := hσ; positivity
  have hBpos : 0 < B := by
    have := hr.pos; have := hq.pos; have : 0 < β := hβ; positivity
  have hB'pos : 0 < B' := by
    have := hr.pos; have := hq.pos; have : 0 < ρ := hρ; positivity
  refine ratio_bound _ _ z u L1 Δ M lam 2 0 1 (by decide) (by decide) (by decide) A B B'
    hApos hBpos hB'pos ?_ ?_ hz hzK hWz hL1 hu hWu hΔ hMmin hlam
  · intro x
    simp only [dot, lin1b, A, B, B']
    push_cast
    simp
    constructor <;> intro h <;> linarith
  · intro x hx
    simp only [dot, lin1b] at hx
    simp only [dot, w1b, A]
    push_cast at hx ⊢
    simp at hx ⊢
    linarith

end R106.F3
