import Mathlib
import R106.Family2
import R106.Bridge

/-!
# Proposition F2: ratio 1 in family (2) when at least two members are primes

Follow-up v1 (2026-12). The written proof in `docs/followup_2026-12/F1_F2_ratio_one.md` goes
through the criterion `‖v₀‖ ≥ 2L*` and Theorem A′. The Lean proof below is shorter and
proves more: when two of `a = p^α`, `b = q^β`, `c = s^γ` are primes (exponent 1), their Pasten
coefficients are `1`, and the plane contains an integer point of sup-norm `1` with `W ≠ 0`:

* `α = β = 1`: `lin = (1, 1, -C)`, point `(1, -1, 0)`, `W = -(q + p)`;
* `α = γ = 1`: `lin = (1, B, -1)`, point `(1, 0, 1)`, `W = -q^β`;
* `β = γ = 1`: `lin = (A, 1, -1)`, point `(0, 1, 1)`, `W = p^α`.

So `M ≤ 1`, while every nonzero integer vector has sup-norm `≥ 1`, so `M ≤ 1 ≤ lam`, and
**`M ≤ max(Δ/L1, lam)`** for all `Δ, L1` (so for every admissible `z, u`). This is the upper half of "ratio = 1";
the lower half `M ≥ max(L*, λ₁)` is the elementary (E1)/(E2), as for F1. Stated for the
prime ordering `![p, q, s]` with `a`, `b` in the given order.
-/

namespace R106.F2

open R106.GeomThree R106.TheoremSFull R106.Family2

/-- A nonzero integer vector has sup-norm at least `1`. -/
lemma one_le_supn (lin y : Fin 3 → ℝ) (hy : y ∈ intPlane lin) (hne : y ≠ 0) : 1 ≤ supn y := by
  obtain ⟨n, hn⟩ : ∃ n, y n ≠ 0 := by
    by_contra h
    push Not at h
    exact hne (funext h)
  obtain ⟨k, hk⟩ := hy.1 n
  have hk0 : k ≠ 0 := by rintro rfl; exact hn (by simp [hk])
  have h1 : (1 : ℝ) ≤ |y n| := by
    rw [hk]
    have : (1 : ℤ) ≤ |k| := Int.one_le_abs hk0
    exact_mod_cast this
  exact le_trans h1 (abs_le_supn y n)

/-- **Abstract form.** A point of sup-norm `≤ 1` with `W ≠ 0` forces `M ≤ lam`. -/
theorem ratio_one_of_unit (lin w x : Fin 3 → ℝ) (L1 Δ M lam : ℝ)
    (hx : x ∈ intPlane lin) (hxn : supn x ≤ 1) (hxW : dot w x ≠ 0)
    (hMmin : ∀ x ∈ intPlane lin, dot w x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane lin, y ≠ 0 ∧ supn y = lam) :
    M ≤ max (Δ / L1) lam := by
  obtain ⟨y, hy, hne, rfl⟩ := hlam
  exact le_max_of_le_right
    (le_trans (hMmin x hx hxW) (le_trans hxn (one_le_supn lin y hy hne)))

lemma int3 (a b c : ℤ) : ∀ i, ∃ k : ℤ, (![(a : ℝ), (b : ℝ), (c : ℝ)] : Fin 3 → ℝ) i = k := by
  intro i; fin_cases i
  · exact ⟨a, rfl⟩
  · exact ⟨b, rfl⟩
  · exact ⟨c, rfl⟩

/-- **Proposition F2 (`a = p`, `b = q` prime).** -/
theorem F2_ab (p q s γ : ℕ) (hp : p.Prime) (hq : q.Prime) (_hs : s.Prime)
    (L1 Δ M lam : ℝ)
    (hMmin : ∀ x ∈ intPlane (lin2 p q s 1 1 γ), dot (w2 p q s 1 1 γ) x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane (lin2 p q s 1 1 γ), y ≠ 0 ∧ supn y = lam) :
    M ≤ max (Δ / L1) lam := by
  have hpos : (0 : ℝ) < (p : ℝ) + q := by
    have := hp.pos; have := hq.pos; positivity
  refine ratio_one_of_unit _ _ ![(1 : ℤ), (-1 : ℤ), (0 : ℤ)] L1 Δ M lam ?_ ?_ ?_ hMmin hlam
  · refine ⟨by simpa using int3 1 (-1) 0, ?_⟩
    rw [dot_lin2]; simp
  · simp [supn_vec]
  · rw [dot_w2]; simp; intro h; linarith

/-- **Proposition F2 (`a = p`, `c = s` prime).** -/
theorem F2_ac (p q s β : ℕ) (_hp : p.Prime) (hq : q.Prime) (_hs : s.Prime)
    (L1 Δ M lam : ℝ)
    (hMmin : ∀ x ∈ intPlane (lin2 p q s 1 β 1), dot (w2 p q s 1 β 1) x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane (lin2 p q s 1 β 1), y ≠ 0 ∧ supn y = lam) :
    M ≤ max (Δ / L1) lam := by
  refine ratio_one_of_unit _ _ ![(1 : ℤ), (0 : ℤ), (1 : ℤ)] L1 Δ M lam ?_ ?_ ?_ hMmin hlam
  · refine ⟨by simpa using int3 1 0 1, ?_⟩
    rw [dot_lin2]; simp
  · simp [supn_vec]
  · rw [dot_w2]; simp; intro h; exact absurd h hq.ne_zero

/-- **Proposition F2 (`b = q`, `c = s` prime).** -/
theorem F2_bc (p q s α : ℕ) (hp : p.Prime) (_hq : q.Prime) (_hs : s.Prime)
    (L1 Δ M lam : ℝ)
    (hMmin : ∀ x ∈ intPlane (lin2 p q s α 1 1), dot (w2 p q s α 1 1) x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane (lin2 p q s α 1 1), y ≠ 0 ∧ supn y = lam) :
    M ≤ max (Δ / L1) lam := by
  refine ratio_one_of_unit _ _ ![(0 : ℤ), (1 : ℤ), (1 : ℤ)] L1 Δ M lam ?_ ?_ ?_ hMmin hlam
  · refine ⟨by simpa using int3 0 1 1, ?_⟩
    rw [dot_lin2]; simp
  · simp [supn_vec]
  · rw [dot_w2]; simp; intro h; exact absurd h hp.ne_zero

end R106.F2

namespace R106.Bridge

open R106.GeomThree R106.TheoremSFull R106.Family2

/-- **Proposition F2, with Pasten's general `lin` and `w`.** For a family-(2) triple
`p^α + q^β = s^γ` in which at least two of the exponents equal `1`, for all reals `Δ, L1`
(in particular every admissible pair) `M ≤ max(Δ/L1, lam)`; in fact `M ≤ 1 ≤ lam`. -/
theorem F2_family2_pasten (p q s α β γ : ℕ) (hp : p.Prime) (hq : q.Prime) (hs : s.Prime)
    (hpq : p ≠ q) (hps : p ≠ s) (hqs : q ≠ s) (hα : 1 ≤ α) (hβ : 1 ≤ β) (hγ : 1 ≤ γ)
    (_hsum : p ^ α + q ^ β = s ^ γ)
    (htwo : (α = 1 ∧ β = 1) ∨ (α = 1 ∧ γ = 1) ∨ (β = 1 ∧ γ = 1))
    (L1 Δ M lam : ℝ)
    (hMmin : ∀ x ∈ intPlane (linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s]),
      dot (wP (p ^ α) (q ^ β) ![p, q, s]) x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane (linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s]), y ≠ 0 ∧ supn y = lam) :
    M ≤ max (Δ / L1) lam := by
  rw [linP_family2 hp hq hs hpq hps hqs hα hβ hγ] at hMmin hlam
  rw [wP_family2 γ hp hq hpq hps hqs hα hβ] at hMmin
  rcases htwo with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
  · exact R106.F2.F2_ab p q s γ hp hq hs L1 Δ M lam hMmin hlam
  · exact R106.F2.F2_ac p q s β hp hq hs L1 Δ M lam hMmin hlam
  · exact R106.F2.F2_bc p q s α hp hq hs L1 Δ M lam hMmin hlam

end R106.Bridge
