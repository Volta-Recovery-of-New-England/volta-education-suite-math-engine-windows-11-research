import R106.Attain

/-!
# Conditional uniqueness of the extremal triple (follow-up, 2026-12-02)

`c3_unique`: CONDITIONAL on two strict hypotheses (`Fam1HypS`, `ClassBHypS`), every ω = 3 triple
other than `1 + 2047 = 2048` (either order of `a, b`) satisfies the STRICT bound
`M < (819/704) · max(Δ/L₁, λ₁)` for every ordering of its primes and all admissible `Δ, L₁`.
With `Top.c3_attained` (ratio exactly `819/704` at 2048) this says the constant is attained only at
2048, conditionally. The hypotheses are strict analogues of `Fam1Hyp` / `ClassBHyp`; on paper they
follow from F6 (the F4 and F5 §3 reductions at their stated thresholds, plus exact computation; the
δ = 1/13 reruns are a sufficient cross-check, not needed). The strict bound at the true
`Δ, L₁` gives it for all admissible ones (true `Δ` least, true `L₁` greatest), as in the non-strict case.
Machine-checked here: the classification, F2 (two prime members), and F3.6 with a strict numerical check.
`c3_unique_ineq`: the same, with `ClassBHypS` replaced by the strict closed-form inequality
`ClassBIneqIIS` (case (ii) only; `classBHypS_of_ineqIIS`), so the class-(b) hypothesis is pure arithmetic
once `CaseIIP` is given, as for `c3_eq_ineq_ii`.
-/

namespace R106.Unique
open R106.GeomThree R106.TheoremSFull R106.Bridge R106.Omega3 R106.Top

/-- The strict bound with constant `c0`: `M < c0 · max(Δ/L₁, λ₁)`. -/
def StrictS (c0 : ℝ) (lin w : Fin 3 → ℝ) : Prop := BoundS (fun M D => M < c0 * D) lin w

lemma inj3 (x y z : ℕ) (hxy : x ≠ y) (hxz : x ≠ z) (hyz : y ≠ z) :
    Function.Injective ![x, y, z] := by
  intro i j hij
  fin_cases i <;> fin_cases j <;> simp_all [eq_comm]

/-- Generic assembly over the classification, `a < b`, for any conclusion `R`, from per-family
bounds; the family-1b bound may assume the triple is not `1 + 2047 = 2048`. -/
theorem boundS_lt_gen (R : ℝ → ℝ → Prop)
    (hF2 : ∀ p q s α β γ : ℕ, p.Prime → q.Prime → s.Prime → p ≠ q → p ≠ s → q ≠ s →
      1 ≤ α → 1 ≤ β → 1 ≤ γ → p ^ α + q ^ β = s ^ γ →
      BoundS R (linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s]) (wP (p ^ α) (q ^ β) ![p, q, s]))
    (hF1a : ∀ q r s β ρ σ : ℕ, q.Prime → r.Prime → s.Prime → q ≠ r → q ≠ s → r ≠ s →
      1 ≤ β → 1 ≤ ρ → 1 ≤ σ → 1 + q ^ β = r ^ ρ * s ^ σ →
      BoundS R (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]) (wP 1 (q ^ β) ![q, r, s]))
    (hF1b : ∀ q r s β ρ σ : ℕ, q.Prime → r.Prime → s.Prime → q ≠ r → q ≠ s → r ≠ s →
      1 ≤ β → 1 ≤ ρ → 1 ≤ σ → 1 + q ^ β * r ^ ρ = s ^ σ → q ^ β * r ^ ρ ≠ 2047 →
      BoundS R (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s]) (wP 1 (q ^ β * r ^ ρ) ![q, r, s]))
    (a b c : ℕ) (ha : 0 < a) (hab : a < b)
    (hsum : a + b = c) (hcop : Nat.Coprime a b) (h3 : (a * b * c).primeFactors.card = 3)
    (hex : ¬ (a = 1 ∧ b = 2047))
    (P : Fin 3 → ℕ) (hPinj : Function.Injective P)
    (hPrange : ∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) :
    BoundS R (linP a b c P) (wP a b P) := by
  have ha0 : a ≠ 0 := by omega
  have hb0 : b ≠ 0 := by omega
  have hc0 : c ≠ 0 := by omega
  have habc : a * b * c ≠ 0 := mul_ne_zero (mul_ne_zero ha0 hb0) hc0
  suffices key : ∃ Q : Fin 3 → ℕ, Function.Injective Q ∧
      (∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, Q i = p) ∧
      BoundS R (linP a b c Q) (wP a b Q) by
    obtain ⟨Q, hQinj, hQrange, hS⟩ := key
    have hr : Set.range P = Set.range Q := by
      ext p; simp only [Set.mem_range]; rw [← hPrange, hQrange]
    exact boundS_of_canonical _ a b c P Q hPinj hQinj hr hS
  rcases R106.Classify.classify a b c ha hab hsum hcop h3 with
    ⟨p, q, s, α, β, γ, hp, hq, hs, hpq, hps, hqs, hα, hβ, hγ, rfl, rfl, rfl⟩ |
    ⟨rfl, q, r, s, β, ρ, σ, hq, hr, hs, hqr, hqs, hrs, hβ, hρ, hσ, rfl, rfl⟩ |
    ⟨rfl, q, r, s, β, ρ, σ, hq, hr, hs, hqr, hqs, hrs, hβ, hρ, hσ, rfl, rfl⟩
  · refine ⟨![p, q, s], inj3 p q s hpq hps hqs, ?_,
      hF2 p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum⟩
    intro x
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
  · refine ⟨![q, r, s], inj3 q r s hqr hqs hrs, ?_,
      hF1a q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum⟩
    intro x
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
  · refine ⟨![q, r, s], inj3 q r s hqr hqs hrs, ?_,
      hF1b q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum
        (fun h => hex ⟨rfl, h⟩)⟩
    intro x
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


/-- Strict version of `F36Good`: the F3.6 bound `1 + b₁b₂/Y` is strictly below `819/704`. -/
def F36Strict (A B B' : ℤ) : Prop :=
  0 < R106.F3.YY A B B' ∧
    704 * (R106.F3.YY A B B' + (B / R106.F3.gg B B') * (B' / R106.F3.gg B B'))
      < 819 * R106.F3.YY A B B'

lemma of_F36Zs (M D : ℝ) (Y b : ℤ) (hD : 0 < D) (hY : 0 < Y) (hb : 704 * (Y + b) < 819 * Y)
    (h : M * (Y : ℝ) ≤ ((Y + b : ℤ) : ℝ) * D) : M < 819 / 704 * D := by
  push_cast at h
  have hY' : (0 : ℝ) < Y := by exact_mod_cast hY
  have hb' : (704 : ℝ) * (Y + b) < 819 * Y := by exact_mod_cast hb
  have h1 : M * Y < 819 / 704 * D * Y := by nlinarith
  exact lt_of_mul_lt_mul_right h1 hY'.le

/-- **Strict hypothesis 1 (F6 on paper).** Family-1 triples whose F3.6 bound is not strictly below
`819/704`, other than `1 + 2047 = 2048`, satisfy the strict bound. -/
def Fam1HypS : Prop :=
  (∀ q r s β ρ σ : ℕ, q.Prime → r.Prime → s.Prime → q ≠ r → q ≠ s → r ≠ s →
    1 ≤ β → 1 ≤ ρ → 1 ≤ σ → 1 + q ^ β = r ^ ρ * s ^ σ →
    ¬ F36Strict ((β * q ^ (β - 1) : ℕ) : ℤ) ((ρ * r ^ (ρ - 1) * s ^ σ : ℕ) : ℤ)
        ((σ * r ^ ρ * s ^ (σ - 1) : ℕ) : ℤ) →
    StrictS (819 / 704) (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]) (wP 1 (q ^ β) ![q, r, s])) ∧
  (∀ q r s β ρ σ : ℕ, q.Prime → r.Prime → s.Prime → q ≠ r → q ≠ s → r ≠ s →
    1 ≤ β → 1 ≤ ρ → 1 ≤ σ → 1 + q ^ β * r ^ ρ = s ^ σ → q ^ β * r ^ ρ ≠ 2047 →
    ¬ F36Strict ((σ * s ^ (σ - 1) : ℕ) : ℤ) ((β * q ^ (β - 1) * r ^ ρ : ℕ) : ℤ)
        ((ρ * q ^ β * r ^ (ρ - 1) : ℕ) : ℤ) →
    StrictS (819 / 704) (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s])
      (wP 1 (q ^ β * r ^ ρ) ![q, r, s]))

/-- **Strict hypothesis 2 (F6, class (b), on paper).** -/
def ClassBHypS : Prop :=
  ∀ p q s α β γ : ℕ, p.Prime → q.Prime → s.Prime → p ≠ q → p ≠ s → q ≠ s →
    1 ≤ α → 1 ≤ β → 1 ≤ γ → p ^ α + q ^ β = s ^ γ →
    ¬ ((α = 1 ∧ β = 1) ∨ (α = 1 ∧ γ = 1) ∨ (β = 1 ∧ γ = 1)) →
    StrictS (819 / 704) (linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s]) (wP (p ^ α) (q ^ β) ![p, q, s])

theorem strict_family2 (H : ClassBHypS) (p q s α β γ : ℕ) (hp : p.Prime) (hq : q.Prime)
    (hs : s.Prime) (hpq : p ≠ q) (hps : p ≠ s) (hqs : q ≠ s) (hα : 1 ≤ α) (hβ : 1 ≤ β)
    (hγ : 1 ≤ γ) (hsum : p ^ α + q ^ β = s ^ γ) :
    StrictS (819 / 704) (linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s])
      (wP (p ^ α) (q ^ β) ![p, q, s]) := by
  by_cases htwo : (α = 1 ∧ β = 1) ∨ (α = 1 ∧ γ = 1) ∨ (β = 1 ∧ γ = 1)
  · intro z u L1 Δ M lam _hz _hzK _hWz hL1 _hu _hWu hΔ _hM hMmin hlam _hlammin
    have h := R106.Bridge.F2_family2_pasten p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum htwo
      L1 Δ M lam hMmin hlam
    have hD := max_pos_of Δ L1 lam hΔ hL1
    show M < 819 / 704 * max (Δ / L1) lam
    nlinarith
  · exact H p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum htwo

open R106.F3 in
theorem strict_family1a (H : Fam1HypS) (q r s β ρ σ : ℕ) (hq : q.Prime) (hr : r.Prime)
    (hs : s.Prime) (hqr : q ≠ r) (hqs : q ≠ s) (hrs : r ≠ s) (hβ : 1 ≤ β) (hρ : 1 ≤ ρ)
    (hσ : 1 ≤ σ) (hsum : 1 + q ^ β = r ^ ρ * s ^ σ) :
    StrictS (819 / 704) (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]) (wP 1 (q ^ β) ![q, r, s]) := by
  by_cases hg : F36Strict ((β * q ^ (β - 1) : ℕ) : ℤ) ((ρ * r ^ (ρ - 1) * s ^ σ : ℕ) : ℤ)
      ((σ * r ^ ρ * s ^ (σ - 1) : ℕ) : ℤ)
  · intro z u L1 Δ M lam hz hzK hWz hL1 hu hWu hΔ _hM hMmin hlam _hlammin
    have h := F3b_family1a q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum z u L1 Δ M lam
      hz hzK hWz hL1 hu hWu hΔ hMmin hlam
    simp only at h
    obtain ⟨hY, hb⟩ := hg
    exact of_F36Zs M _ _ _ (max_pos_of Δ L1 lam hΔ hL1) hY hb h
  · exact H.1 q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum hg

open R106.F3 in
theorem strict_family1b (H : Fam1HypS) (q r s β ρ σ : ℕ) (hq : q.Prime) (hr : r.Prime)
    (hs : s.Prime) (hqr : q ≠ r) (hqs : q ≠ s) (hrs : r ≠ s) (hβ : 1 ≤ β) (hρ : 1 ≤ ρ)
    (hσ : 1 ≤ σ) (hsum : 1 + q ^ β * r ^ ρ = s ^ σ) (hex : q ^ β * r ^ ρ ≠ 2047) :
    StrictS (819 / 704) (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s])
      (wP 1 (q ^ β * r ^ ρ) ![q, r, s]) := by
  by_cases hg : F36Strict ((σ * s ^ (σ - 1) : ℕ) : ℤ) ((β * q ^ (β - 1) * r ^ ρ : ℕ) : ℤ)
      ((ρ * q ^ β * r ^ (ρ - 1) : ℕ) : ℤ)
  · intro z u L1 Δ M lam hz hzK hWz hL1 hu hWu hΔ _hM hMmin hlam _hlammin
    have h := F3b_family1b q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum z u L1 Δ M lam
      hz hzK hWz hL1 hu hWu hΔ hMmin hlam
    simp only at h
    obtain ⟨hY, hb⟩ := hg
    exact of_F36Zs M _ _ _ (max_pos_of Δ L1 lam hΔ hL1) hY hb h
  · exact H.2 q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum hex hg

/-- **Conditional uniqueness (CONDITIONAL on `Fam1HypS` and `ClassBHypS`).** Every coprime
`a + b = c` with exactly three primes dividing `abc`, other than `{a, b} = {1, 2047}`, satisfies the
strict bound `M < (819/704) · max(Δ/L₁, λ₁)` for every ordering of its primes and all admissible
`Δ, L₁`. -/
theorem c3_unique (H1 : Fam1HypS) (H2 : ClassBHypS) (a b c : ℕ) (ha : 0 < a) (hb : 0 < b)
    (hsum : a + b = c) (hcop : Nat.Coprime a b) (h3 : (a * b * c).primeFactors.card = 3)
    (hex : ¬ (a = 1 ∧ b = 2047)) (hex' : ¬ (a = 2047 ∧ b = 1))
    (P : Fin 3 → ℕ) (hPinj : Function.Injective P)
    (hPrange : ∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) :
    StrictS (819 / 704) (linP a b c P) (wP a b P) := by
  have gen := boundS_lt_gen (fun M D => M < 819 / 704 * D)
    (fun p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum =>
      strict_family2 H2 p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum)
    (fun q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum =>
      strict_family1a H1 q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum)
    (fun q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum hne =>
      strict_family1b H1 q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum hne)
  rcases lt_trichotomy a b with hab | rfl | hab
  · exact gen a b c ha hab hsum hcop h3 hex P hPinj hPrange
  · have h1 : a = 1 := by simpa using hcop
    subst h1; subst hsum
    norm_num at h3
  · have h3' : (b * a * c).primeFactors.card = 3 := by rwa [mul_comm b a]
    have hr : ∀ p, p ∈ (b * a * c).primeFactors ↔ ∃ i, P i = p := by
      intro p; rw [mul_comm b a]; exact hPrange p
    have H := gen b a c hb hab (by omega) hcop.symm h3' (fun h => hex' ⟨h.2, h.1⟩) P hPinj hr
    rw [linP_swap, wP_swap] at H
    have H' := boundS_neg _ H
    rwa [neg_neg] at H'

/-! ## Reduction of `ClassBHypS` to a strict closed-form inequality -/

section strictB
open R106.ClosedF2

/-- The strict closed-form A'' inequality `L* + σ₁σ₂/(σ₁+σ₂) < c0 · max(L*, σ₁)`. -/
def F5IneqS (c0 : ℝ) (p q s α β γ : ℕ) : Prop :=
  DeltaCF p q s α β γ / L1CF p q s α β γ
      + sig1CF p q s α β γ * sig2CF p q s α β γ / (sig1CF p q s α β γ + sig2CF p q s α β γ)
    < c0 * max (DeltaCF p q s α β γ / L1CF p q s α β γ) (sig1CF p q s α β γ)

/-- **Strict class-(b) residual, case (ii) only** (pure arithmetic in `p, q, s, α, β, γ` once
`CaseIIP` is given). Strict analogue of `ClassBIneqII`. -/
def ClassBIneqIIS : Prop :=
  ∀ p q s α β γ : ℕ, p.Prime → q.Prime → s.Prime → p ≠ q → p ≠ s → q ≠ s →
    1 ≤ α → 1 ≤ β → 1 ≤ γ → p ^ α + q ^ β = s ^ γ →
    ¬ ((α = 1 ∧ β = 1) ∨ (α = 1 ∧ γ = 1) ∨ (β = 1 ∧ γ = 1)) →
    CaseIIP p q s α β γ → F5IneqS (819 / 704) p q s α β γ

/-- A sharp bound with a smaller constant gives the strict bound. -/
lemma strictS_of_sharpS {c' c0 : ℝ} (hc : c' < c0) {lin w : Fin 3 → ℝ} (h : SharpS c' lin w) :
    StrictS c0 lin w := by
  intro z u L1 Δ M lam hz hzK hWz hL1 hu hWu hΔ hM hMmin hlam hlammin
  have h1 : M ≤ c' * max (Δ / L1) lam :=
    h z u L1 Δ M lam hz hzK hWz hL1 hu hWu hΔ hM hMmin hlam hlammin
  have hD := max_pos_of Δ L1 lam hΔ hL1
  show M < c0 * max (Δ / L1) lam
  nlinarith

/-- A strict inequality `x < c0 · y` with `1 < c0` leaves room for a constant `1 ≤ c' < c0`. -/
lemma exists_const_lt (x y c0 : ℝ) (hc0 : 1 < c0) (h : x < c0 * y) :
    ∃ c', 1 ≤ c' ∧ c' < c0 ∧ x ≤ c' * y := by
  by_cases hy : 0 < y
  · refine ⟨max 1 (x / y), le_max_left _ _, max_lt hc0 ((div_lt_iff₀ hy).mpr h), ?_⟩
    calc x = x / y * y := by field_simp
      _ ≤ max 1 (x / y) * y := by gcongr; exact le_max_right _ _
  · push Not at hy
    exact ⟨1, le_rfl, hc0, by nlinarith⟩

theorem classBHypS_of_ineqIIS (H : ClassBIneqIIS) : ClassBHypS := by
  intro p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum hnot
  have hF := closedF2Facts_holds hp hq hs hpq hps hqs hα hβ hγ hsum
  by_cases hii : CaseIIP p q s α β γ
  · obtain ⟨c', hc'1, hc'lt, hc'⟩ := exists_const_lt _ _ (819 / 704) (by norm_num)
      (H p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum hnot hii)
    exact strictS_of_sharpS hc'lt
      (sharp_family2_of_closed_ii c' hc'1 hp hq hs hpq hps hqs hα hβ hγ hsum hF (fun _ => hc'))
  · exact strictS_of_sharpS (by norm_num : (1 : ℝ) < 819 / 704)
      (sharp_family2_of_closed_ii 1 le_rfl hp hq hs hpq hps hqs hα hβ hγ hsum hF
        (fun h => absurd h hii))

/-- **Conditional uniqueness with an arithmetic class-(b) hypothesis.** As `c3_unique`, with
`ClassBHypS` replaced by the strict closed-form inequality `ClassBIneqIIS` (case (ii) only). -/
theorem c3_unique_ineq (H1 : Fam1HypS) (H2 : ClassBIneqIIS) (a b c : ℕ) (ha : 0 < a) (hb : 0 < b)
    (hsum : a + b = c) (hcop : Nat.Coprime a b) (h3 : (a * b * c).primeFactors.card = 3)
    (hex : ¬ (a = 1 ∧ b = 2047)) (hex' : ¬ (a = 2047 ∧ b = 1))
    (P : Fin 3 → ℕ) (hPinj : Function.Injective P)
    (hPrange : ∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) :
    StrictS (819 / 704) (linP a b c P) (wP a b P) :=
  c3_unique H1 (classBHypS_of_ineqIIS H2) a b c ha hb hsum hcop h3 hex hex' P hPinj hPrange

end strictB

end R106.Unique

