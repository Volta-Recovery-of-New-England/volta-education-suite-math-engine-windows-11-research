import Mathlib
import R106.TheoremSFull

/-!
# Theorem S, family (1), on the actual lattice

Family (1): `a = 1`, one of `b, c` is a prime power and the other has exactly two prime factors.
With `c_p(n) = n v_p(n) / p`, `lin_p = c_p(a) + c_p(b) - c_p(c)` and `w_p = a c_p(b) - b c_p(a)`:

* (1a) `b = q^β`, `c = r^ρ s^σ`. In coordinates `(q, r, s)`:
  `lin = (β q^(β-1), -ρ r^(ρ-1) s^σ, -σ r^ρ s^(σ-1))` and `w = (β q^(β-1), 0, 0)`.
* (1b) `b = q^β r^ρ`, `c = s^σ`:
  `lin = (β q^(β-1) r^ρ, ρ q^β r^(ρ-1), -σ s^(σ-1))` and `w = (β q^(β-1) r^ρ, ρ q^β r^(ρ-1), 0)`.

In both subcases, every `y ∈ Λ₀` has a zero coordinate (`y_q = 0`, resp. `y_s = 0`).
`hno_of_zero` shows that this alone rules out the equality configuration of
`TheoremSFull.reduction`. If two coordinates of `y` attain `‖y‖∞` and the third is `0`, then
`y / ‖y‖∞` is a vector of `Λ` of norm 1. So `λ = 1` and `M = 3/2`, which is impossible for an
integer. This is Lemma R together with the family (1) step of Theorem S.

The proofs do not use primality, coprimality or `1 + b = c`. They need only that the
coefficient `β q^(β-1)` (resp. `σ s^(σ-1)`) is nonzero. Those hypotheses are kept in the
statements so that they match the paper's setting.
-/

namespace R106.Family1

open R106.GeomThree R106.TheoremSFull

lemma third (i k j m : Fin 3) (hik : i ≠ k) (hji : j ≠ i) (hjk : j ≠ k) :
    m = i ∨ m = k ∨ m = j := by
  revert i k j m; decide

/-- **No equality configuration when every `y ∈ Λ₀` has a zero coordinate.** -/
theorem hno_of_zero (lin w z : Fin 3 → ℝ) (L1 Δ M lam : ℝ)
    (hM : ∃ x ∈ intPlane lin, dot w x ≠ 0 ∧ supn x = M)
    (hlammin : ∀ y ∈ intPlane lin, y ≠ 0 → lam ≤ supn y)
    (hzero : ∀ y ∈ intPlane lin, dot w y = 0 → ∃ j, y j = 0) :
    ∀ y ∈ intPlane lin, y ≠ 0 → dot w y = 0 → supn y = lam → Δ / L1 = lam →
      M = Δ / L1 + lam / 2 → ∀ i k : Fin 3, i ≠ k → |y i| = supn y → |y k| = supn y →
      |z i| = 1 → |z k| = 1 → 0 < z i * y i → z k * y k < 0 → False := by
  intro y hy hy0 hWy hylam hLl hMeq i k hik hyi hyk _ _ _ _
  obtain ⟨j, hj⟩ := hzero y hy hWy
  have hS : 0 < supn y := supn_pos hy0
  have hji : j ≠ i := by rintro rfl; rw [hj, abs_zero] at hyi; linarith
  have hjk : j ≠ k := by rintro rfl; rw [hj, abs_zero] at hyk; linarith
  set S := supn y with hSdef
  set v : Fin 3 → ℝ := S⁻¹ • y with hv
  have hvm : ∀ m, v m = S⁻¹ * y m := fun m => rfl
  have hpm : ∀ m, |y m| = S → ∃ e : ℤ, v m = e := by
    intro m hm
    rcases (abs_eq hS.le).mp hm with h | h
    · exact ⟨1, by rw [hvm, h, inv_mul_cancel₀ hS.ne']; simp⟩
    · exact ⟨-1, by rw [hvm, h, mul_neg, inv_mul_cancel₀ hS.ne']; simp⟩
  have hvint : ∀ m, ∃ e : ℤ, v m = e := by
    intro m
    rcases third i k j m hik hji hjk with rfl | rfl | rfl
    · exact hpm _ hyi
    · exact hpm _ hyk
    · exact ⟨0, by rw [hvm, hj, mul_zero]; simp⟩
  have hvl : dot lin v = 0 := by rw [hv, dot_smul, hy.2, mul_zero]
  have hv0 : v ≠ 0 := by
    intro h
    have := congrFun h i
    rw [hvm, Pi.zero_apply] at this
    rcases mul_eq_zero.mp this with h' | h'
    · exact (inv_ne_zero hS.ne') h'
    · rw [h', abs_zero] at hyi; linarith
  have hv1 : supn v ≤ 1 := by
    apply supn_le
    intro m
    rw [hvm, abs_mul, abs_inv, abs_of_pos hS]
    calc S⁻¹ * |y m| ≤ S⁻¹ * S := mul_le_mul_of_nonneg_left (abs_le_supn y m) (by positivity)
      _ = 1 := inv_mul_cancel₀ hS.ne'
  have hlam_le : lam ≤ 1 := le_trans (hlammin v ⟨hvint, hvl⟩ hv0) hv1
  have hlam_ge : 1 ≤ lam := hylam ▸ one_le_supn_int hy.1 hy0
  have hlam1 : lam = 1 := le_antisymm hlam_le hlam_ge
  obtain ⟨x, hx, -, hxM⟩ := hM
  obtain ⟨N, hN⟩ := supn_int hx.1
  have h2 : (2 * N : ℝ) = 3 := by rw [← hN, hxM, hMeq, hLl, hlam1]; norm_num
  have : 2 * N = 3 := by exact_mod_cast h2
  omega

/-- The common shape of the family (1) theorems: `reduction` plus `hno_of_zero`. -/
theorem theoremS_of_zero (lin w z u : Fin 3 → ℝ) (L1 Δ M lam : ℝ)
    (hlin : lin ≠ 0) (hz : dot lin z = 0) (hzK : supn z ≤ 1) (hWz : dot w z = L1)
    (hL1 : 0 < L1) (hu : u ∈ intPlane lin) (hWu : dot w u = Δ) (hΔ : 0 < Δ)
    (hM : ∃ x ∈ intPlane lin, dot w x ≠ 0 ∧ supn x = M)
    (hMmin : ∀ x ∈ intPlane lin, dot w x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane lin, y ≠ 0 ∧ supn y = lam)
    (hlammin : ∀ y ∈ intPlane lin, y ≠ 0 → lam ≤ supn y)
    (hzero : ∀ y ∈ intPlane lin, dot w y = 0 → ∃ j, y j = 0) :
    M < 3 / 2 * max (Δ / L1) lam :=
  reduction lin w z u L1 Δ M lam hlin hz hzK hWz hL1 hu hWu hΔ hM hMmin hlam hlammin
    (hno_of_zero lin w z L1 Δ M lam hM hlammin hzero)

/-! ## (1a) `b = q^β`, `c = r^ρ s^σ` -/

noncomputable def lin1a (q r s β ρ σ : ℕ) : Fin 3 → ℝ :=
  ![(β : ℝ) * (q : ℝ) ^ (β - 1), -((ρ : ℝ) * (r : ℝ) ^ (ρ - 1) * (s : ℝ) ^ σ),
    -((σ : ℝ) * (r : ℝ) ^ ρ * (s : ℝ) ^ (σ - 1))]

noncomputable def w1a (q β : ℕ) : Fin 3 → ℝ := ![(β : ℝ) * (q : ℝ) ^ (β - 1), 0, 0]

/-- **Theorem S, family (1a).** -/
theorem theoremS_family1a (q r s β ρ σ : ℕ) (hq : q.Prime) (_hr : r.Prime) (_hs : s.Prime)
    (_hqr : q ≠ r) (_hqs : q ≠ s) (_hrs : r ≠ s) (hβ : 1 ≤ β) (_hρ : 1 ≤ ρ) (_hσ : 1 ≤ σ)
    (_hsum : 1 + q ^ β = r ^ ρ * s ^ σ)
    (z u : Fin 3 → ℝ) (L1 Δ M lam : ℝ)
    (hz : dot (lin1a q r s β ρ σ) z = 0) (hzK : supn z ≤ 1) (hWz : dot (w1a q β) z = L1)
    (hL1 : 0 < L1) (hu : u ∈ intPlane (lin1a q r s β ρ σ)) (hWu : dot (w1a q β) u = Δ)
    (hΔ : 0 < Δ)
    (hM : ∃ x ∈ intPlane (lin1a q r s β ρ σ), dot (w1a q β) x ≠ 0 ∧ supn x = M)
    (hMmin : ∀ x ∈ intPlane (lin1a q r s β ρ σ), dot (w1a q β) x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane (lin1a q r s β ρ σ), y ≠ 0 ∧ supn y = lam)
    (hlammin : ∀ y ∈ intPlane (lin1a q r s β ρ σ), y ≠ 0 → lam ≤ supn y) :
    M < 3 / 2 * max (Δ / L1) lam := by
  have hB : (0 : ℝ) < (β : ℝ) * (q : ℝ) ^ (β - 1) :=
    mul_pos (by exact_mod_cast (show 0 < β by omega)) (pow_pos (by exact_mod_cast hq.pos) _)
  refine theoremS_of_zero _ _ z u L1 Δ M lam ?_ hz hzK hWz hL1 hu hWu hΔ hM hMmin hlam
    hlammin ?_
  · intro h
    have h0 := congrFun h 0
    have e : lin1a q r s β ρ σ 0 = (β : ℝ) * (q : ℝ) ^ (β - 1) := rfl
    rw [e, Pi.zero_apply] at h0
    exact hB.ne' h0
  · intro y _ hWy
    refine ⟨0, ?_⟩
    have : dot (w1a q β) y = (β : ℝ) * (q : ℝ) ^ (β - 1) * y 0 := by simp [dot, w1a]
    rw [this] at hWy
    exact (mul_eq_zero.mp hWy).resolve_left hB.ne'

/-! ## (1b) `b = q^β r^ρ`, `c = s^σ` -/

noncomputable def lin1b (q r s β ρ σ : ℕ) : Fin 3 → ℝ :=
  ![(β : ℝ) * (q : ℝ) ^ (β - 1) * (r : ℝ) ^ ρ, (ρ : ℝ) * (q : ℝ) ^ β * (r : ℝ) ^ (ρ - 1),
    -((σ : ℝ) * (s : ℝ) ^ (σ - 1))]

noncomputable def w1b (q r β ρ : ℕ) : Fin 3 → ℝ :=
  ![(β : ℝ) * (q : ℝ) ^ (β - 1) * (r : ℝ) ^ ρ, (ρ : ℝ) * (q : ℝ) ^ β * (r : ℝ) ^ (ρ - 1), 0]

/-- **Theorem S, family (1b).** -/
theorem theoremS_family1b (q r s β ρ σ : ℕ) (_hq : q.Prime) (_hr : r.Prime) (hs : s.Prime)
    (_hqr : q ≠ r) (_hqs : q ≠ s) (_hrs : r ≠ s) (_hβ : 1 ≤ β) (_hρ : 1 ≤ ρ) (hσ : 1 ≤ σ)
    (_hsum : 1 + q ^ β * r ^ ρ = s ^ σ)
    (z u : Fin 3 → ℝ) (L1 Δ M lam : ℝ)
    (hz : dot (lin1b q r s β ρ σ) z = 0) (hzK : supn z ≤ 1) (hWz : dot (w1b q r β ρ) z = L1)
    (hL1 : 0 < L1) (hu : u ∈ intPlane (lin1b q r s β ρ σ)) (hWu : dot (w1b q r β ρ) u = Δ)
    (hΔ : 0 < Δ)
    (hM : ∃ x ∈ intPlane (lin1b q r s β ρ σ), dot (w1b q r β ρ) x ≠ 0 ∧ supn x = M)
    (hMmin : ∀ x ∈ intPlane (lin1b q r s β ρ σ), dot (w1b q r β ρ) x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane (lin1b q r s β ρ σ), y ≠ 0 ∧ supn y = lam)
    (hlammin : ∀ y ∈ intPlane (lin1b q r s β ρ σ), y ≠ 0 → lam ≤ supn y) :
    M < 3 / 2 * max (Δ / L1) lam := by
  have hC : (0 : ℝ) < (σ : ℝ) * (s : ℝ) ^ (σ - 1) :=
    mul_pos (by exact_mod_cast (show 0 < σ by omega)) (pow_pos (by exact_mod_cast hs.pos) _)
  refine theoremS_of_zero _ _ z u L1 Δ M lam ?_ hz hzK hWz hL1 hu hWu hΔ hM hMmin hlam
    hlammin ?_
  · intro h
    have h2 := congrFun h 2
    have e : lin1b q r s β ρ σ 2 = -((σ : ℝ) * (s : ℝ) ^ (σ - 1)) := rfl
    rw [e, Pi.zero_apply, neg_eq_zero] at h2
    exact hC.ne' h2
  · intro y hy hWy
    refine ⟨2, ?_⟩
    have hl := hy.2
    have e1 : dot (lin1b q r s β ρ σ) y = dot (w1b q r β ρ) y
        - (σ : ℝ) * (s : ℝ) ^ (σ - 1) * y 2 := by
      simp [dot, lin1b, w1b]; ring
    rw [e1, hWy, zero_sub, neg_eq_zero] at hl
    exact (mul_eq_zero.mp hl).resolve_left hC.ne'

end R106.Family1
