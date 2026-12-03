import Mathlib
import R106.Omega3

/-!
# Non-vacuity of Theorem S for every `ω(abc) = 3` triple

Follow-up v1 (2026-12). `Omega3.hyps_satisfiable` shows that the hypotheses of `TheoremS` can
all be met once the plane has a section point `z` (`‖z‖∞ ≤ 1`, `W z > 0`) and `Λ` has a vector `u`
with `W u > 0`. Here both are produced for **every** coprime `a + b = c` with `ω(abc) = 3` and
**every** ordering `P` of the primes (both orders of `a, b`), so `theoremS_omega3'` is never
vacuous.

* An explicit integer `u` in each family (`lin`, `w` from `Bridge.lean`):
  family (2) `u = (-β q^(β-1), α p^(α-1), 0)`, `W u = c · α p^(α-1) · β q^(β-1)`;
  family (1a) `u = (ρ r^(ρ-1) s^σ, β q^(β-1), 0)`; family (1b) `u = (σ s^(σ-1), 0, β q^(β-1) r^ρ)`.
* `z = u / ‖u‖∞`.
* Transfer to every ordering by permutation, and to `a > b` by `w ↦ -w`, `u ↦ -u`.
-/

namespace R106.NonVacuity

open R106.GeomThree R106.TheoremSFull R106.Bridge R106.Omega3 R106.Family1 R106.Family2

/-- `Λ` contains a vector on which `W` is positive. -/
def Witness (lin w : Fin 3 → ℝ) : Prop := ∃ u ∈ intPlane lin, 0 < dot w u

lemma witness_perm (σ : Equiv.Perm (Fin 3)) {lin w : Fin 3 → ℝ} (h : Witness lin w) :
    Witness (lin ∘ σ) (w ∘ σ) := by
  obtain ⟨u, hu, hW⟩ := h
  exact ⟨u ∘ σ, (mem_intPlane_perm σ lin u).mpr hu, by rw [dot_perm]; exact hW⟩

lemma witness_neg {lin w : Fin 3 → ℝ} (h : Witness lin w) : Witness lin (-w) := by
  obtain ⟨u, hu, hW⟩ := h
  exact ⟨-u, (intPlane lin).neg_mem hu, by rw [dot_neg_right, dot_neg_left, neg_neg]; exact hW⟩

/-- A lattice witness gives a section point: `z = u / ‖u‖∞`. -/
lemma section_of_witness {lin w u : Fin 3 → ℝ} (hu : u ∈ intPlane lin) (hW : 0 < dot w u) :
    ∃ z : Fin 3 → ℝ, dot lin z = 0 ∧ supn z ≤ 1 ∧ 0 < dot w z := by
  have hu0 : u ≠ 0 := by rintro rfl; simp [dot] at hW
  have hs : 1 ≤ supn u := one_le_supn_int hu.1 hu0
  have hs0 : 0 < supn u := by linarith
  have hlin : dot lin u = 0 := hu.2
  have hsm : ∀ f : Fin 3 → ℝ, dot f ((supn u)⁻¹ • u) = (supn u)⁻¹ * dot f u := by
    intro f; simp only [dot, Pi.smul_apply, smul_eq_mul]; ring
  refine ⟨(supn u)⁻¹ • u, by rw [hsm, hlin, mul_zero], ?_, by rw [hsm]; positivity⟩
  apply supn_le
  intro i
  rw [Pi.smul_apply, smul_eq_mul, abs_mul, abs_of_pos (inv_pos.mpr hs0)]
  calc (supn u)⁻¹ * |u i| ≤ (supn u)⁻¹ * supn u :=
        mul_le_mul_of_nonneg_left (abs_le_supn u i) (inv_pos.mpr hs0).le
    _ = 1 := inv_mul_cancel₀ hs0.ne'

lemma natpos {n : ℕ} (h : 1 ≤ n) : (0 : ℝ) < n := Nat.cast_pos.mpr (by omega)

/-! ### Explicit witnesses in each family -/

lemma witness_fam2 (p q s α β γ : ℕ) (hp : p.Prime) (hq : q.Prime) (hα : 1 ≤ α) (hβ : 1 ≤ β) :
    Witness (lin2 p q s α β γ) (w2 p q s α β γ) := by
  have hA : (0 : ℝ) < (α : ℝ) * (p : ℝ) ^ (α - 1) :=
    mul_pos (natpos hα) (pow_pos (natpos hp.one_lt.le) _)
  have hB : (0 : ℝ) < (β : ℝ) * (q : ℝ) ^ (β - 1) :=
    mul_pos (natpos hβ) (pow_pos (natpos hq.one_lt.le) _)
  refine ⟨![-((β : ℝ) * (q : ℝ) ^ (β - 1)), (α : ℝ) * (p : ℝ) ^ (α - 1), 0], ?_, ?_⟩
  · rw [mem_intPlane]
    refine ⟨fun i => ?_, by simp [dot, lin2]; ring⟩
    fin_cases i
    · exact ⟨-((β * q ^ (β - 1) : ℕ) : ℤ), by simp⟩
    · exact ⟨((α * p ^ (α - 1) : ℕ) : ℤ), by simp⟩
    · exact ⟨0, by simp⟩
  · have : dot (w2 p q s α β γ)
        ![-((β : ℝ) * (q : ℝ) ^ (β - 1)), (α : ℝ) * (p : ℝ) ^ (α - 1), 0] =
        ((q : ℝ) ^ β + (p : ℝ) ^ α) * ((α : ℝ) * (p : ℝ) ^ (α - 1)) *
          ((β : ℝ) * (q : ℝ) ^ (β - 1)) := by
      simp [dot, w2]; ring
    rw [this]
    have hc : (0 : ℝ) < (q : ℝ) ^ β + (p : ℝ) ^ α := by
      have := pow_pos (natpos hq.one_lt.le) β
      have := pow_pos (natpos hp.one_lt.le) α
      linarith
    exact mul_pos (mul_pos hc hA) hB

lemma witness_fam1a (q r s β ρ σ : ℕ) (hq : q.Prime) (hr : r.Prime) (hs : s.Prime)
    (hβ : 1 ≤ β) (hρ : 1 ≤ ρ) :
    Witness (lin1a q r s β ρ σ) (w1a q β) := by
  have hA : (0 : ℝ) < (β : ℝ) * (q : ℝ) ^ (β - 1) :=
    mul_pos (natpos hβ) (pow_pos (natpos hq.one_lt.le) _)
  have hB : (0 : ℝ) < (ρ : ℝ) * (r : ℝ) ^ (ρ - 1) * (s : ℝ) ^ σ :=
    mul_pos (mul_pos (natpos hρ) (pow_pos (natpos hr.one_lt.le) _))
      (pow_pos (natpos hs.one_lt.le) _)
  refine ⟨![(ρ : ℝ) * (r : ℝ) ^ (ρ - 1) * (s : ℝ) ^ σ, (β : ℝ) * (q : ℝ) ^ (β - 1), 0], ?_, ?_⟩
  · rw [mem_intPlane]
    refine ⟨fun i => ?_, by simp [dot, lin1a]; ring⟩
    fin_cases i
    · exact ⟨((ρ * r ^ (ρ - 1) * s ^ σ : ℕ) : ℤ), by simp⟩
    · exact ⟨((β * q ^ (β - 1) : ℕ) : ℤ), by simp⟩
    · exact ⟨0, by simp⟩
  · have : dot (w1a q β)
        ![(ρ : ℝ) * (r : ℝ) ^ (ρ - 1) * (s : ℝ) ^ σ, (β : ℝ) * (q : ℝ) ^ (β - 1), 0] =
        ((β : ℝ) * (q : ℝ) ^ (β - 1)) * ((ρ : ℝ) * (r : ℝ) ^ (ρ - 1) * (s : ℝ) ^ σ) := by
      simp [dot, w1a]
    rw [this]
    exact mul_pos hA hB

lemma witness_fam1b (q r s β ρ σ : ℕ) (hq : q.Prime) (hr : r.Prime) (hs : s.Prime)
    (hβ : 1 ≤ β) (hσ : 1 ≤ σ) :
    Witness (lin1b q r s β ρ σ) (w1b q r β ρ) := by
  have hA : (0 : ℝ) < (β : ℝ) * (q : ℝ) ^ (β - 1) * (r : ℝ) ^ ρ :=
    mul_pos (mul_pos (natpos hβ) (pow_pos (natpos hq.one_lt.le) _))
      (pow_pos (natpos hr.one_lt.le) _)
  have hC : (0 : ℝ) < (σ : ℝ) * (s : ℝ) ^ (σ - 1) :=
    mul_pos (natpos hσ) (pow_pos (natpos hs.one_lt.le) _)
  refine ⟨![(σ : ℝ) * (s : ℝ) ^ (σ - 1), 0, (β : ℝ) * (q : ℝ) ^ (β - 1) * (r : ℝ) ^ ρ], ?_, ?_⟩
  · rw [mem_intPlane]
    refine ⟨fun i => ?_, by simp [dot, lin1b]; ring⟩
    fin_cases i
    · exact ⟨((σ * s ^ (σ - 1) : ℕ) : ℤ), by simp⟩
    · exact ⟨0, by simp⟩
    · exact ⟨((β * q ^ (β - 1) * r ^ ρ : ℕ) : ℤ), by simp⟩
  · have : dot (w1b q r β ρ)
        ![(σ : ℝ) * (s : ℝ) ^ (σ - 1), 0, (β : ℝ) * (q : ℝ) ^ (β - 1) * (r : ℝ) ^ ρ] =
        ((β : ℝ) * (q : ℝ) ^ (β - 1) * (r : ℝ) ^ ρ) * ((σ : ℝ) * (s : ℝ) ^ (σ - 1)) := by
      simp [dot, w1b]
    rw [this]
    exact mul_pos hA hC

/-! ### Every `ω = 3` triple, every ordering -/

theorem witness_omega3 (a b c : ℕ) (ha : 0 < a) (hab : a < b) (hsum : a + b = c)
    (hcop : Nat.Coprime a b) (h3 : (a * b * c).primeFactors.card = 3)
    (P : Fin 3 → ℕ) (hPinj : Function.Injective P)
    (hPrange : ∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) :
    Witness (linP a b c P) (wP a b P) := by
  have ha0 : a ≠ 0 := by omega
  have hb0 : b ≠ 0 := by omega
  have hc0 : c ≠ 0 := by omega
  have habc : a * b * c ≠ 0 := mul_ne_zero (mul_ne_zero ha0 hb0) hc0
  suffices key : ∃ Q : Fin 3 → ℕ, Function.Injective Q ∧
      (∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, Q i = p) ∧ Witness (linP a b c Q) (wP a b Q) by
    obtain ⟨Q, hQinj, hQrange, hS⟩ := key
    have hr : Set.range P = Set.range Q := by
      ext p; simp only [Set.mem_range]; rw [← hPrange, hQrange]
    obtain ⟨σ, rfl⟩ := exists_perm hPinj hQinj hr
    rw [linP_comp, wP_comp]
    exact witness_perm σ hS
  have inj3 : ∀ x y z : ℕ, x ≠ y → x ≠ z → y ≠ z → Function.Injective ![x, y, z] := by
    intro x y z hxy hxz hyz i j hij
    fin_cases i <;> fin_cases j <;> simp_all [eq_comm]
  rcases R106.Classify.classify a b c ha hab hsum hcop h3 with
    ⟨p, q, s, α, β, γ, hp, hq, hs, hpq, hps, hqs, hα, hβ, hγ, rfl, rfl, rfl⟩ |
    ⟨rfl, q, r, s, β, ρ, σ, hq, hr, hs, hqr, hqs, hrs, hβ, hρ, hσ, rfl, rfl⟩ |
    ⟨rfl, q, r, s, β, ρ, σ, hq, hr, hs, hqr, hqs, hrs, hβ, hρ, hσ, rfl, rfl⟩
  · refine ⟨![p, q, s], inj3 p q s hpq hps hqs, ?_, ?_⟩
    · intro x
      rw [Nat.mem_primeFactors]
      constructor
      · rintro ⟨hx, hdvd, -⟩
        rcases (Nat.Prime.dvd_mul hx).mp hdvd with h | h
        · rcases (Nat.Prime.dvd_mul hx).mp h with h | h
          · exact ⟨0, by simpa using ((Nat.prime_dvd_prime_iff_eq hx hp).mp
              (hx.dvd_of_dvd_pow h)).symm⟩
          · exact ⟨1, by simpa using ((Nat.prime_dvd_prime_iff_eq hx hq).mp
              (hx.dvd_of_dvd_pow h)).symm⟩
        · exact ⟨2, by simpa using ((Nat.prime_dvd_prime_iff_eq hx hs).mp
            (hx.dvd_of_dvd_pow h)).symm⟩
      · rintro ⟨i, rfl⟩
        refine ⟨?_, ?_, habc⟩
        · fin_cases i <;> simpa
        · fin_cases i
          · exact Dvd.dvd.mul_right (Dvd.dvd.mul_right (dvd_pow_self p (by omega)) _) _
          · exact Dvd.dvd.mul_right (Dvd.dvd.mul_left (dvd_pow_self q (by omega)) _) _
          · exact Dvd.dvd.mul_left (dvd_pow_self s (by omega)) _
    · rw [linP_family2 hp hq hs hpq hps hqs hα hβ hγ, wP_family2 γ hp hq hpq hps hqs hα hβ]
      exact witness_fam2 p q s α β γ hp hq hα hβ
  · refine ⟨![q, r, s], inj3 q r s hqr hqs hrs, ?_, ?_⟩
    · intro x
      rw [Nat.mem_primeFactors]
      constructor
      · rintro ⟨hx, hdvd, -⟩
        rcases (Nat.Prime.dvd_mul hx).mp hdvd with h | h
        · rcases (Nat.Prime.dvd_mul hx).mp h with h | h
          · exact absurd (Nat.le_of_dvd one_pos h) (by have := hx.two_le; omega)
          · exact ⟨0, by simpa using ((Nat.prime_dvd_prime_iff_eq hx hq).mp
              (hx.dvd_of_dvd_pow h)).symm⟩
        · rcases (Nat.Prime.dvd_mul hx).mp h with h | h
          · exact ⟨1, by simpa using ((Nat.prime_dvd_prime_iff_eq hx hr).mp
              (hx.dvd_of_dvd_pow h)).symm⟩
          · exact ⟨2, by simpa using ((Nat.prime_dvd_prime_iff_eq hx hs).mp
              (hx.dvd_of_dvd_pow h)).symm⟩
      · rintro ⟨i, rfl⟩
        refine ⟨?_, ?_, habc⟩
        · fin_cases i <;> simpa
        · fin_cases i
          · exact Dvd.dvd.mul_right (Dvd.dvd.mul_left (dvd_pow_self q (by omega)) _) _
          · exact Dvd.dvd.mul_left (Dvd.dvd.mul_right (dvd_pow_self r (by omega)) _) _
          · exact Dvd.dvd.mul_left (Dvd.dvd.mul_left (dvd_pow_self s (by omega)) _) _
    · rw [linP_family1a hq hr hs hqr hqs hrs hβ hρ hσ, wP_family1a hq hqr hqs hβ]
      exact witness_fam1a q r s β ρ σ hq hr hs hβ hρ
  · refine ⟨![q, r, s], inj3 q r s hqr hqs hrs, ?_, ?_⟩
    · intro x
      rw [Nat.mem_primeFactors]
      constructor
      · rintro ⟨hx, hdvd, -⟩
        rcases (Nat.Prime.dvd_mul hx).mp hdvd with h | h
        · rcases (Nat.Prime.dvd_mul hx).mp h with h | h
          · exact absurd (Nat.le_of_dvd one_pos h) (by have := hx.two_le; omega)
          · rcases (Nat.Prime.dvd_mul hx).mp h with h | h
            · exact ⟨0, by simpa using ((Nat.prime_dvd_prime_iff_eq hx hq).mp
                (hx.dvd_of_dvd_pow h)).symm⟩
            · exact ⟨1, by simpa using ((Nat.prime_dvd_prime_iff_eq hx hr).mp
                (hx.dvd_of_dvd_pow h)).symm⟩
        · exact ⟨2, by simpa using ((Nat.prime_dvd_prime_iff_eq hx hs).mp
            (hx.dvd_of_dvd_pow h)).symm⟩
      · rintro ⟨i, rfl⟩
        refine ⟨?_, ?_, habc⟩
        · fin_cases i <;> simpa
        · fin_cases i
          · exact Dvd.dvd.mul_right (Dvd.dvd.mul_left
              (Dvd.dvd.mul_right (dvd_pow_self q (by omega)) _) _) _
          · exact Dvd.dvd.mul_right (Dvd.dvd.mul_left
              (Dvd.dvd.mul_left (dvd_pow_self r (by omega)) _) _) _
          · exact Dvd.dvd.mul_left (dvd_pow_self s (by omega)) _
    · rw [linP_family1b hq hr hs hqr hqs hrs hβ hρ hσ, wP_family1b hq hr hqr hqs hrs hβ hρ]
      exact witness_fam1b q r s β ρ σ hq hr hs hβ hσ

/-- The witness for every ordering of `a, b`. -/
theorem witness_omega3' (a b c : ℕ) (ha : 0 < a) (hb : 0 < b) (hsum : a + b = c)
    (hcop : Nat.Coprime a b) (h3 : (a * b * c).primeFactors.card = 3)
    (P : Fin 3 → ℕ) (hPinj : Function.Injective P)
    (hPrange : ∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) :
    Witness (linP a b c P) (wP a b P) := by
  rcases lt_trichotomy a b with hab | rfl | hab
  · exact witness_omega3 a b c ha hab hsum hcop h3 P hPinj hPrange
  · have h1 : a = 1 := by simpa using hcop
    subst h1; subst hsum
    norm_num at h3
  · have h3' : (b * a * c).primeFactors.card = 3 := by rwa [mul_comm b a]
    have hr : ∀ p, p ∈ (b * a * c).primeFactors ↔ ∃ i, P i = p := by
      intro p; rw [mul_comm b a]; exact hPrange p
    have H := witness_omega3 b a c hb hab (by omega) hcop.symm h3' P hPinj hr
    rw [linP_swap, wP_swap] at H
    have H' := witness_neg H
    rwa [neg_neg] at H'

/-- **Non-vacuity of `theoremS_omega3'`.** For every coprime `a + b = c` with `ω(abc) = 3` and
every ordering `P` of its primes, there are `z, u, L₁, Δ, M, λ` satisfying **all** hypotheses of
`TheoremS (linP a b c P) (wP a b P)`. -/
theorem theoremS_omega3_nonvacuous (a b c : ℕ) (ha : 0 < a) (hb : 0 < b) (hsum : a + b = c)
    (hcop : Nat.Coprime a b) (h3 : (a * b * c).primeFactors.card = 3)
    (P : Fin 3 → ℕ) (hPinj : Function.Injective P)
    (hPrange : ∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) :
    ∃ (z u : Fin 3 → ℝ) (L1 Δ M lam : ℝ),
      dot (linP a b c P) z = 0 ∧ supn z ≤ 1 ∧ dot (wP a b P) z = L1 ∧ 0 < L1 ∧
      u ∈ intPlane (linP a b c P) ∧ dot (wP a b P) u = Δ ∧ 0 < Δ ∧
      (∃ x ∈ intPlane (linP a b c P), dot (wP a b P) x ≠ 0 ∧ supn x = M) ∧
      (∀ x ∈ intPlane (linP a b c P), dot (wP a b P) x ≠ 0 → M ≤ supn x) ∧
      (∃ y ∈ intPlane (linP a b c P), y ≠ 0 ∧ supn y = lam) ∧
      (∀ y ∈ intPlane (linP a b c P), y ≠ 0 → lam ≤ supn y) := by
  obtain ⟨u, hu, hWu⟩ := witness_omega3' a b c ha hb hsum hcop h3 P hPinj hPrange
  obtain ⟨z, hz, hzK, hWz⟩ := section_of_witness hu hWu
  obtain ⟨L1, Δ, M, lam, h⟩ := hyps_satisfiable _ _ z u hz hzK hWz hu hWu
  exact ⟨z, u, L1, Δ, M, lam, h⟩

end R106.NonVacuity
