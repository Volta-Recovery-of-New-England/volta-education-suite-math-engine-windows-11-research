import R106.F6Split
import R106.Unique

/-!
# F6: assembly of the `14/13` gap theorem (follow-up, 2026-12-02)

Conditional assembly. The inputs are named hypotheses, discharged in `F6Final`:
* `ClassBNoBad13` (class (b), `F6Split`, ten pieces);
* `Fam1HypS13`: strict `14/13` bound for every family-1 triple other than `1 + 64 = 65` and
  `1 + 2047 = 2048`;
* `Sharp65`: the sharp `14/13` bound at `1 + 64 = 65`.
Class (a) (two exponents equal to 1) is unconditional (`F2_family2_pasten`, constant 1).
-/

namespace R106.F6Gap
open R106.GeomThree R106.TheoremSFull R106.Bridge R106.Omega3 R106.Top R106.Unique R106.ClosedF2
open R106.F6Split

/-- Generic assembly over the classification, `a < b`, for any conclusion `R`, from per-family
bounds; the family-1b bound may assume the triple is not `1 + 2047 = 2048`, and the family-1a bound that it is not `1 + 64 = 65` (copy of `Unique.boundS_lt_gen` with that extra exclusion). -/
theorem boundS_lt_gen65 (R : ℝ → ℝ → Prop)
    (hF2 : ∀ p q s α β γ : ℕ, p.Prime → q.Prime → s.Prime → p ≠ q → p ≠ s → q ≠ s →
      1 ≤ α → 1 ≤ β → 1 ≤ γ → p ^ α + q ^ β = s ^ γ →
      BoundS R (linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s]) (wP (p ^ α) (q ^ β) ![p, q, s]))
    (hF1a : ∀ q r s β ρ σ : ℕ, q.Prime → r.Prime → s.Prime → q ≠ r → q ≠ s → r ≠ s →
      1 ≤ β → 1 ≤ ρ → 1 ≤ σ → 1 + q ^ β = r ^ ρ * s ^ σ → q ^ β ≠ 64 →
      BoundS R (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]) (wP 1 (q ^ β) ![q, r, s]))
    (hF1b : ∀ q r s β ρ σ : ℕ, q.Prime → r.Prime → s.Prime → q ≠ r → q ≠ s → r ≠ s →
      1 ≤ β → 1 ≤ ρ → 1 ≤ σ → 1 + q ^ β * r ^ ρ = s ^ σ → q ^ β * r ^ ρ ≠ 2047 →
      BoundS R (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s]) (wP 1 (q ^ β * r ^ ρ) ![q, r, s]))
    (a b c : ℕ) (ha : 0 < a) (hab : a < b)
    (hsum : a + b = c) (hcop : Nat.Coprime a b) (h3 : (a * b * c).primeFactors.card = 3)
    (hex : ¬ (a = 1 ∧ b = 2047)) (hex65 : ¬ (a = 1 ∧ b = 64))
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
      hF1a q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum
        (fun h => hex65 ⟨rfl, h⟩)⟩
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

/-- The strict family-1 hypothesis at `14/13` (both forms), excluding `65` and `2048`. -/
def Fam1HypS13 : Prop :=
  (∀ q r s β ρ σ : ℕ, q.Prime → r.Prime → s.Prime → q ≠ r → q ≠ s → r ≠ s →
    1 ≤ β → 1 ≤ ρ → 1 ≤ σ → 1 + q ^ β = r ^ ρ * s ^ σ → q ^ β ≠ 64 →
    StrictS (14 / 13) (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]) (wP 1 (q ^ β) ![q, r, s])) ∧
  (∀ q r s β ρ σ : ℕ, q.Prime → r.Prime → s.Prime → q ≠ r → q ≠ s → r ≠ s →
    1 ≤ β → 1 ≤ ρ → 1 ≤ σ → 1 + q ^ β * r ^ ρ = s ^ σ → q ^ β * r ^ ρ ≠ 2047 →
    StrictS (14 / 13) (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s]) (wP 1 (q ^ β * r ^ ρ) ![q, r, s]))

/-- The sharp `14/13` bound at `1 + 64 = 65` (family 1a with `q^β = 64`). -/
def Sharp65 : Prop :=
  ∀ q r s β ρ σ : ℕ, q.Prime → r.Prime → s.Prime → q ≠ r → q ≠ s → r ≠ s →
    1 ≤ β → 1 ≤ ρ → 1 ≤ σ → 1 + q ^ β = r ^ ρ * s ^ σ → q ^ β = 64 →
    SharpS (14 / 13) (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]) (wP 1 (q ^ β) ![q, r, s])

lemma sharp_of_strict {c0 : ℝ} {lin w : Fin 3 → ℝ} (h : StrictS c0 lin w) : SharpS c0 lin w := by
  intro z u L1 Δ M lam hz hzK hWz hL1 hu hWu hΔ hM hMmin hlam hlammin
  exact (h z u L1 Δ M lam hz hzK hWz hL1 hu hWu hΔ hM hMmin hlam hlammin).le

/-- Family 2 at `14/13`, strict: class (a) from `F2_family2_pasten`; class (b) from `ClassBNoBad13`. -/
theorem strict13_family2 (H : ClassBNoBad13) (p q s α β γ : ℕ) (hp : p.Prime) (hq : q.Prime)
    (hs : s.Prime) (hpq : p ≠ q) (hps : p ≠ s) (hqs : q ≠ s) (hα : 1 ≤ α) (hβ : 1 ≤ β)
    (hγ : 1 ≤ γ) (hsum : p ^ α + q ^ β = s ^ γ) :
    StrictS (14 / 13) (linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s])
      (wP (p ^ α) (q ^ β) ![p, q, s]) := by
  by_cases htwo : (α = 1 ∧ β = 1) ∨ (α = 1 ∧ γ = 1) ∨ (β = 1 ∧ γ = 1)
  · intro z u L1 Δ M lam _hz _hzK _hWz hL1 _hu _hWu hΔ _hM hMmin hlam _hlammin
    have h := R106.Bridge.F2_family2_pasten p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum htwo
      L1 Δ M lam hMmin hlam
    have hD := max_pos_of Δ L1 lam hΔ hL1
    show M < 14 / 13 * max (Δ / L1) lam
    nlinarith
  · have hF := closedF2Facts_holds hp hq hs hpq hps hqs hα hβ hγ hsum
    obtain ⟨c', hc'1, hc'lt, hc'⟩ := exists_const_lt _ _ (14 / 13) (by norm_num)
      (F5IneqS13_of_noBad13 H hp hq hs hpq hps hqs hα hβ hγ hsum htwo)
    exact strictS_of_sharpS hc'lt
      (sharp_family2_of_closed_ii c' hc'1 hp hq hs hpq hps hqs hα hβ hγ hsum hF (fun _ => hc'))

/-- **Strict `14/13` bound (CONDITIONAL on `ClassBNoBad13` and `Fam1HypS13`).** Every coprime
`a + b = c` with exactly three primes dividing `abc`, other than `1 + 64 = 65` and
`1 + 2047 = 2048` (either order), satisfies `M < (14/13) · max(Δ/L₁, λ₁)` for every ordering of its
primes. -/
theorem strict13_of (H2 : ClassBNoBad13) (H1 : Fam1HypS13) (a b c : ℕ) (ha : 0 < a) (hb : 0 < b)
    (hsum : a + b = c) (hcop : Nat.Coprime a b) (h3 : (a * b * c).primeFactors.card = 3)
    (hex : ¬ (a = 1 ∧ b = 2047)) (hex' : ¬ (a = 2047 ∧ b = 1))
    (h65 : ¬ (a = 1 ∧ b = 64)) (h65' : ¬ (a = 64 ∧ b = 1))
    (P : Fin 3 → ℕ) (hPinj : Function.Injective P)
    (hPrange : ∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) :
    StrictS (14 / 13) (linP a b c P) (wP a b P) := by
  have gen := boundS_lt_gen65 (fun M D => M < 14 / 13 * D)
    (fun p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum =>
      strict13_family2 H2 p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum)
    (fun q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum hne =>
      H1.1 q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum hne)
    (fun q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum hne =>
      H1.2 q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum hne)
  rcases lt_trichotomy a b with hab | rfl | hab
  · exact gen a b c ha hab hsum hcop h3 hex h65 P hPinj hPrange
  · have h1 : a = 1 := by simpa using hcop
    subst h1; subst hsum
    norm_num at h3
  · have h3' : (b * a * c).primeFactors.card = 3 := by rwa [mul_comm b a]
    have hr : ∀ p, p ∈ (b * a * c).primeFactors ↔ ∃ i, P i = p := by
      intro p; rw [mul_comm b a]; exact hPrange p
    have H := gen b a c hb hab (by omega) hcop.symm h3' (fun h => hex' ⟨h.2, h.1⟩)
      (fun h => h65' ⟨h.2, h.1⟩) P hPinj hr
    rw [linP_swap, wP_swap] at H
    have H' := boundS_neg _ H
    rwa [neg_neg] at H'

/-- **Sharp `14/13` bound (CONDITIONAL on the three inputs).** Every coprime `a + b = c` with exactly
three primes dividing `abc`, other than `1 + 2047 = 2048` (either order), satisfies
`M ≤ (14/13) · max(Δ/L₁, λ₁)` for every ordering of its primes. -/
theorem sharp13_of (H2 : ClassBNoBad13) (H1 : Fam1HypS13) (H65 : Sharp65) (a b c : ℕ) (ha : 0 < a)
    (hb : 0 < b) (hsum : a + b = c) (hcop : Nat.Coprime a b)
    (h3 : (a * b * c).primeFactors.card = 3)
    (hex : ¬ (a = 1 ∧ b = 2047)) (hex' : ¬ (a = 2047 ∧ b = 1))
    (P : Fin 3 → ℕ) (hPinj : Function.Injective P)
    (hPrange : ∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) :
    SharpS (14 / 13) (linP a b c P) (wP a b P) := by
  have gen := boundS_lt_gen (fun M D => M ≤ 14 / 13 * D)
    (fun p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum =>
      sharp_of_strict (strict13_family2 H2 p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum))
    (fun q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum => by
      by_cases h64 : q ^ β = 64
      · exact H65 q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum h64
      · exact sharp_of_strict (H1.1 q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum h64))
    (fun q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum hne =>
      sharp_of_strict (H1.2 q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum hne))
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

end R106.F6Gap
