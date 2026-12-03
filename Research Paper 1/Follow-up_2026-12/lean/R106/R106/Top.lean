import R106.Omega3
import R106.F2
import R106.F3b
import R106.Record

/-!
# The sharp constant for ω = 3: top-level statement (follow-up v1, 2026-12)

**This file proves a CONDITIONAL theorem.** `c3_of_hyps` derives the sharp bound
`M ≤ (819/704)·max(Δ/L₁, λ₁)` for **every** coprime triple with `ω(abc) = 3`, every ordering of
its primes and either order of `a, b`, from two explicitly named hypotheses:

* `Fam1Hyp`: the bound for those family-1 triples where the machine-checked F3.6 bound
  (`F3b.lean`) is **not** already `≤ 819/704`. On paper this is Proposition F4's finite
  candidate set; it is **not** proved in Lean.
* `ClassBHyp`: the bound for family-2 triples with at most one prime member (class (b)).
  On paper this is F5 (Theorem A″ + closed forms + finite reduction); it is **not** proved in Lean.

Everything else is discharged here from machine-checked results: the classification
(`Classify.lean`), F2 for family-2 triples with two prime members (`F2.lean`), F3.6 for all
other family-1 triples (`F3b.lean`), and the invariance under permuting primes and swapping
`a, b`.

`c3_lower` (unconditional) shows no constant `< 819/704` works, from `Record.lean`.
`c3_attained` (unconditional) shows `1 + 2047 = 2048` has ratio exactly `819/704`.
-/

namespace R106.Top

open R106.GeomThree R106.TheoremSFull R106.Bridge R106.Omega3

/-- Theorem S's hypotheses, with an arbitrary conclusion `R M (max (Δ/L₁) λ)`. -/
def BoundS (R : ℝ → ℝ → Prop) (lin w : Fin 3 → ℝ) : Prop :=
  ∀ (z u : Fin 3 → ℝ) (L1 Δ M lam : ℝ),
    dot lin z = 0 → supn z ≤ 1 → dot w z = L1 → 0 < L1 →
    u ∈ intPlane lin → dot w u = Δ → 0 < Δ →
    (∃ x ∈ intPlane lin, dot w x ≠ 0 ∧ supn x = M) →
    (∀ x ∈ intPlane lin, dot w x ≠ 0 → M ≤ supn x) →
    (∃ y ∈ intPlane lin, y ≠ 0 ∧ supn y = lam) →
    (∀ y ∈ intPlane lin, y ≠ 0 → lam ≤ supn y) →
    R M (max (Δ / L1) lam)

/-- The bound with constant `c0`: `M ≤ c0 · max(Δ/L₁, λ₁)`. -/
def SharpS (c0 : ℝ) (lin w : Fin 3 → ℝ) : Prop := BoundS (fun M D => M ≤ c0 * D) lin w

lemma TheoremS_iff (lin w : Fin 3 → ℝ) :
    TheoremS lin w ↔ BoundS (fun M D => M < 3 / 2 * D) lin w := Iff.rfl

theorem boundS_perm (R : ℝ → ℝ → Prop) (σ : Equiv.Perm (Fin 3)) {lin w : Fin 3 → ℝ}
    (H : BoundS R lin w) : BoundS R (lin ∘ σ) (w ∘ σ) := by
  intro z u L1 Δ M lam hz hzK hWz hL1 hu hWu hΔ hM hMmin hlam hlammin
  have tr : ∀ x : Fin 3 → ℝ, x ∈ intPlane (lin ∘ σ) ↔ x ∘ σ.symm ∈ intPlane lin := by
    intro x
    have h := mem_intPlane_perm σ.symm (lin ∘ σ) x
    rw [show (lin ∘ σ) ∘ σ.symm = lin from by funext i; simp] at h
    exact h.symm
  have trd : ∀ f x : Fin 3 → ℝ, dot (f ∘ σ) x = dot f (x ∘ σ.symm) := by
    intro f x
    have h := dot_perm σ.symm (f ∘ σ) x
    rw [show (f ∘ σ) ∘ σ.symm = f from by funext i; simp] at h
    exact h.symm
  have trs : ∀ x : Fin 3 → ℝ, supn x = supn (x ∘ σ.symm) := fun x => (supn_perm σ.symm x).symm
  apply H (z ∘ σ.symm) (u ∘ σ.symm) L1 Δ M lam
  · rw [← trd]; exact hz
  · rw [← trs]; exact hzK
  · rw [← trd]; exact hWz
  · exact hL1
  · exact (tr u).mp hu
  · rw [← trd]; exact hWu
  · exact hΔ
  · obtain ⟨x, hx, hWx, hxM⟩ := hM
    exact ⟨x ∘ σ.symm, (tr x).mp hx, by rw [← trd]; exact hWx, by rw [← trs]; exact hxM⟩
  · intro x hx hWx
    have h1 : x ∘ σ ∈ intPlane (lin ∘ σ) := (mem_intPlane_perm σ lin x).mpr hx
    have h2 : dot (w ∘ σ) (x ∘ σ) ≠ 0 := by rw [dot_perm]; exact hWx
    have := hMmin (x ∘ σ) h1 h2
    rwa [supn_perm] at this
  · obtain ⟨y, hy, hy0, hylam⟩ := hlam
    exact ⟨y ∘ σ.symm, (tr y).mp hy, comp_ne_zero σ.symm hy0, by rw [← trs]; exact hylam⟩
  · intro y hy hy0
    have h1 : y ∘ σ ∈ intPlane (lin ∘ σ) := (mem_intPlane_perm σ lin y).mpr hy
    have := hlammin (y ∘ σ) h1 (comp_ne_zero σ hy0)
    rwa [supn_perm] at this

theorem boundS_neg (R : ℝ → ℝ → Prop) {lin w : Fin 3 → ℝ} (H : BoundS R lin w) :
    BoundS R lin (-w) := by
  intro z u L1 Δ M lam hz hzK hWz hL1 hu hWu hΔ hM hMmin hlam hlammin
  apply H (-z) (-u) L1 Δ M lam
  · rw [dot_neg_right, hz, neg_zero]
  · rwa [supn_neg]
  · rw [dot_neg_right, ← dot_neg_left]; exact hWz
  · exact hL1
  · exact (intPlane lin).neg_mem hu
  · rw [dot_neg_right, ← dot_neg_left]; exact hWu
  · exact hΔ
  · obtain ⟨x, hx, hWx, hxM⟩ := hM
    exact ⟨x, hx, fun h => hWx (by rw [dot_neg_left, h, neg_zero]), hxM⟩
  · intro x hx hWx
    exact hMmin x hx (by rw [dot_neg_left]; exact neg_ne_zero.mpr hWx)
  · exact hlam
  · exact hlammin

/-! ### The two hypotheses -/

open R106.F3 in
/-- The F3.6 bound `1 + b₁b₂/Y` is at most `819/704` (and `Y > 0`). -/
def F36Good (A B B' : ℤ) : Prop :=
  0 < YY A B B' ∧ 704 * (YY A B B' + (B / gg B B') * (B' / gg B B')) ≤ 819 * YY A B B'

/-- **Hypothesis 1 (not proved in Lean; Proposition F4 on paper).** The sharp bound for the
family-1 triples (both forms) whose F3.6 bound exceeds `819/704`. -/
def Fam1Hyp : Prop :=
  (∀ q r s β ρ σ : ℕ, q.Prime → r.Prime → s.Prime → q ≠ r → q ≠ s → r ≠ s →
    1 ≤ β → 1 ≤ ρ → 1 ≤ σ → 1 + q ^ β = r ^ ρ * s ^ σ →
    ¬ F36Good ((β * q ^ (β - 1) : ℕ) : ℤ) ((ρ * r ^ (ρ - 1) * s ^ σ : ℕ) : ℤ)
        ((σ * r ^ ρ * s ^ (σ - 1) : ℕ) : ℤ) →
    SharpS (819 / 704) (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]) (wP 1 (q ^ β) ![q, r, s])) ∧
  (∀ q r s β ρ σ : ℕ, q.Prime → r.Prime → s.Prime → q ≠ r → q ≠ s → r ≠ s →
    1 ≤ β → 1 ≤ ρ → 1 ≤ σ → 1 + q ^ β * r ^ ρ = s ^ σ →
    ¬ F36Good ((σ * s ^ (σ - 1) : ℕ) : ℤ) ((β * q ^ (β - 1) * r ^ ρ : ℕ) : ℤ)
        ((ρ * q ^ β * r ^ (ρ - 1) : ℕ) : ℤ) →
    SharpS (819 / 704) (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s]) (wP 1 (q ^ β * r ^ ρ) ![q, r, s]))

/-- **Hypothesis 2 (not proved in Lean; F5 on paper).** The sharp bound for family-2 triples
`p^α + q^β = s^γ` with at most one exponent equal to 1 (class (b)). -/
def ClassBHyp : Prop :=
  ∀ p q s α β γ : ℕ, p.Prime → q.Prime → s.Prime → p ≠ q → p ≠ s → q ≠ s →
    1 ≤ α → 1 ≤ β → 1 ≤ γ → p ^ α + q ^ β = s ^ γ →
    ¬ ((α = 1 ∧ β = 1) ∨ (α = 1 ∧ γ = 1) ∨ (β = 1 ∧ γ = 1)) →
    SharpS (819 / 704) (linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s]) (wP (p ^ α) (q ^ β) ![p, q, s])

/-! ### Discharging the machine-checked cases -/

lemma max_pos_of (Δ L1 lam : ℝ) (hΔ : 0 < Δ) (hL1 : 0 < L1) : 0 < max (Δ / L1) lam :=
  lt_of_lt_of_le (div_pos hΔ hL1) (le_max_left _ _)

lemma of_F36 (M D Y b : ℝ) (hD : 0 ≤ D) (hY : 0 < Y) (hb : 704 * (Y + b) ≤ 819 * Y)
    (h : M * Y ≤ (Y + b) * D) : M ≤ 819 / 704 * D := by
  have h1 : M * Y ≤ 819 / 704 * Y * D := by nlinarith
  have := le_of_mul_le_mul_right (by linarith : M * Y ≤ 819 / 704 * D * Y) hY
  exact this

lemma of_F36Z (M D : ℝ) (Y b : ℤ) (hD : 0 ≤ D) (hY : 0 < Y) (hb : 704 * (Y + b) ≤ 819 * Y)
    (h : M * (Y : ℝ) ≤ ((Y + b : ℤ) : ℝ) * D) : M ≤ 819 / 704 * D := by
  push_cast at h
  exact of_F36 M D Y b hD (by exact_mod_cast hY) (by exact_mod_cast hb) h

open R106.F3 in
theorem sharp_family1a (H : Fam1Hyp) (q r s β ρ σ : ℕ) (hq : q.Prime) (hr : r.Prime)
    (hs : s.Prime) (hqr : q ≠ r) (hqs : q ≠ s) (hrs : r ≠ s) (hβ : 1 ≤ β) (hρ : 1 ≤ ρ)
    (hσ : 1 ≤ σ) (hsum : 1 + q ^ β = r ^ ρ * s ^ σ) :
    SharpS (819 / 704) (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]) (wP 1 (q ^ β) ![q, r, s]) := by
  by_cases hg : F36Good ((β * q ^ (β - 1) : ℕ) : ℤ) ((ρ * r ^ (ρ - 1) * s ^ σ : ℕ) : ℤ)
      ((σ * r ^ ρ * s ^ (σ - 1) : ℕ) : ℤ)
  · intro z u L1 Δ M lam hz hzK hWz hL1 hu hWu hΔ _hM hMmin hlam _hlammin
    have h := F3b_family1a q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum z u L1 Δ M lam
      hz hzK hWz hL1 hu hWu hΔ hMmin hlam
    simp only at h
    obtain ⟨hY, hb⟩ := hg
    exact of_F36Z M _ _ _ (max_pos_of Δ L1 lam hΔ hL1).le hY hb h
  · exact H.1 q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum hg

open R106.F3 in
theorem sharp_family1b (H : Fam1Hyp) (q r s β ρ σ : ℕ) (hq : q.Prime) (hr : r.Prime)
    (hs : s.Prime) (hqr : q ≠ r) (hqs : q ≠ s) (hrs : r ≠ s) (hβ : 1 ≤ β) (hρ : 1 ≤ ρ)
    (hσ : 1 ≤ σ) (hsum : 1 + q ^ β * r ^ ρ = s ^ σ) :
    SharpS (819 / 704) (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s])
      (wP 1 (q ^ β * r ^ ρ) ![q, r, s]) := by
  by_cases hg : F36Good ((σ * s ^ (σ - 1) : ℕ) : ℤ) ((β * q ^ (β - 1) * r ^ ρ : ℕ) : ℤ)
      ((ρ * q ^ β * r ^ (ρ - 1) : ℕ) : ℤ)
  · intro z u L1 Δ M lam hz hzK hWz hL1 hu hWu hΔ _hM hMmin hlam _hlammin
    have h := F3b_family1b q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum z u L1 Δ M lam
      hz hzK hWz hL1 hu hWu hΔ hMmin hlam
    simp only at h
    obtain ⟨hY, hb⟩ := hg
    exact of_F36Z M _ _ _ (max_pos_of Δ L1 lam hΔ hL1).le hY hb h
  · exact H.2 q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum hg

theorem sharp_family2 (H : ClassBHyp) (p q s α β γ : ℕ) (hp : p.Prime) (hq : q.Prime)
    (hs : s.Prime) (hpq : p ≠ q) (hps : p ≠ s) (hqs : q ≠ s) (hα : 1 ≤ α) (hβ : 1 ≤ β)
    (hγ : 1 ≤ γ) (hsum : p ^ α + q ^ β = s ^ γ) :
    SharpS (819 / 704) (linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s]) (wP (p ^ α) (q ^ β) ![p, q, s]) := by
  by_cases htwo : (α = 1 ∧ β = 1) ∨ (α = 1 ∧ γ = 1) ∨ (β = 1 ∧ γ = 1)
  · intro z u L1 Δ M lam _hz _hzK _hWz hL1 _hu _hWu hΔ _hM hMmin hlam _hlammin
    have h := R106.Bridge.F2_family2_pasten p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum htwo
      L1 Δ M lam hMmin hlam
    have hD := max_pos_of Δ L1 lam hΔ hL1
    nlinarith
  · exact H p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum htwo

/-! ### Assembly -/

/-- The canonical-ordering step of `Omega3.theoremS_omega3`, for an arbitrary conclusion. -/
theorem boundS_of_canonical (R : ℝ → ℝ → Prop) (a b c : ℕ) (P Q : Fin 3 → ℕ)
    (hPinj : Function.Injective P) (hQinj : Function.Injective Q)
    (hr : Set.range P = Set.range Q) (hS : BoundS R (linP a b c Q) (wP a b Q)) :
    BoundS R (linP a b c P) (wP a b P) := by
  obtain ⟨σ, rfl⟩ := exists_perm hPinj hQinj hr
  rw [linP_comp, wP_comp]
  exact boundS_perm R σ hS

/-- **Conditional sharp bound, `a < b`.** -/
theorem c3_of_hyps_lt (H1 : Fam1Hyp) (H2 : ClassBHyp) (a b c : ℕ) (ha : 0 < a) (hab : a < b)
    (hsum : a + b = c) (hcop : Nat.Coprime a b) (h3 : (a * b * c).primeFactors.card = 3)
    (P : Fin 3 → ℕ) (hPinj : Function.Injective P)
    (hPrange : ∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) :
    SharpS (819 / 704) (linP a b c P) (wP a b P) := by
  have ha0 : a ≠ 0 := by omega
  have hb0 : b ≠ 0 := by omega
  have hc0 : c ≠ 0 := by omega
  have habc : a * b * c ≠ 0 := mul_ne_zero (mul_ne_zero ha0 hb0) hc0
  suffices key : ∃ Q : Fin 3 → ℕ, Function.Injective Q ∧
      (∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, Q i = p) ∧
      SharpS (819 / 704) (linP a b c Q) (wP a b Q) by
    obtain ⟨Q, hQinj, hQrange, hS⟩ := key
    have hr : Set.range P = Set.range Q := by
      ext p; simp only [Set.mem_range]; rw [← hPrange, hQrange]
    exact boundS_of_canonical _ a b c P Q hPinj hQinj hr hS
  have inj3 : ∀ x y z : ℕ, x ≠ y → x ≠ z → y ≠ z → Function.Injective ![x, y, z] := by
    intro x y z hxy hxz hyz i j hij
    fin_cases i <;> fin_cases j <;> simp_all [eq_comm]
  rcases R106.Classify.classify a b c ha hab hsum hcop h3 with
    ⟨p, q, s, α, β, γ, hp, hq, hs, hpq, hps, hqs, hα, hβ, hγ, rfl, rfl, rfl⟩ |
    ⟨rfl, q, r, s, β, ρ, σ, hq, hr, hs, hqr, hqs, hrs, hβ, hρ, hσ, rfl, rfl⟩ |
    ⟨rfl, q, r, s, β, ρ, σ, hq, hr, hs, hqr, hqs, hrs, hβ, hρ, hσ, rfl, rfl⟩
  · refine ⟨![p, q, s], inj3 p q s hpq hps hqs, ?_,
      sharp_family2 H2 p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum⟩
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
      sharp_family1a H1 q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum⟩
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
      sharp_family1b H1 q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum⟩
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

/-- **Main theorem (CONDITIONAL on `Fam1Hyp` and `ClassBHyp`).** For every coprime `a + b = c`
with exactly three primes dividing `abc`, every ordering `P` of those primes, and either order of
`a, b`: `M ≤ (819/704) · max(Δ/L₁, λ₁)` for Pasten's `lin`, `w`. -/
theorem c3_of_hyps (H1 : Fam1Hyp) (H2 : ClassBHyp) (a b c : ℕ) (ha : 0 < a) (hb : 0 < b)
    (hsum : a + b = c) (hcop : Nat.Coprime a b) (h3 : (a * b * c).primeFactors.card = 3)
    (P : Fin 3 → ℕ) (hPinj : Function.Injective P)
    (hPrange : ∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) :
    SharpS (819 / 704) (linP a b c P) (wP a b P) := by
  rcases lt_trichotomy a b with hab | rfl | hab
  · exact c3_of_hyps_lt H1 H2 a b c ha hab hsum hcop h3 P hPinj hPrange
  · have h1 : a = 1 := by simpa using hcop
    subst h1; subst hsum
    norm_num at h3
  · have h3' : (b * a * c).primeFactors.card = 3 := by rwa [mul_comm b a]
    have hr : ∀ p, p ∈ (b * a * c).primeFactors ↔ ∃ i, P i = p := by
      intro p; rw [mul_comm b a]; exact hPrange p
    have H := c3_of_hyps_lt H1 H2 b a c hb hab (by omega) hcop.symm h3' P hPinj hr
    rw [linP_swap, wP_swap] at H
    have H' := boundS_neg _ H
    rwa [neg_neg] at H'

/-- **Lower bound (unconditional).** No constant below `819/704` gives the bound for all
ω = 3 triples: it already fails for `1 + 2047 = 2048` with the ordering `![23, 89, 2]`. -/
theorem c3_lower (c0 : ℝ) (hc : c0 < 819 / 704) :
    ¬ SharpS c0 (linP 1 2047 2048 ![23, 89, 2]) (wP 1 2047 ![23, 89, 2]) := by
  intro H
  obtain ⟨z, u, L1, Δ, M, lam, hz, hzK, hWz, hL1, hu, hWu, hΔ, hM, hMmin, hlam, hlammin,
    -, -, hlt⟩ := R106.Record.no_better_constant c0 hc
  have := H z u L1 Δ M lam hz hzK hWz hL1 hu hWu hΔ hM hMmin hlam hlammin
  linarith

/-- **Attainment (unconditional).** For `1 + 2047 = 2048`, with the true `Δ = 11264`,
`L₁ = 112` (both certified in `Record.lean`), the minima are `M = 117`, `λ₁ = 89`, and
`M / max(Δ/L₁, λ₁) = 819/704`. -/
theorem c3_attained (M lam : ℝ)
    (hM : ∃ x ∈ intPlane (linP 1 2047 2048 ![23, 89, 2]),
      dot (wP 1 2047 ![23, 89, 2]) x ≠ 0 ∧ supn x = M)
    (hMmin : ∀ x ∈ intPlane (linP 1 2047 2048 ![23, 89, 2]),
      dot (wP 1 2047 ![23, 89, 2]) x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane (linP 1 2047 2048 ![23, 89, 2]), y ≠ 0 ∧ supn y = lam)
    (hlammin : ∀ y ∈ intPlane (linP 1 2047 2048 ![23, 89, 2]), y ≠ 0 → lam ≤ supn y) :
    M / max (11264 / 112) lam = 819 / 704 := by
  rw [R106.Record.linP_record, R106.Record.wP_record] at *
  exact (R106.Record.ratio_record M lam hM hMmin hlam hlammin).2.2

/-- **The sharp constant, packaged (CONDITIONAL on `Fam1Hyp` and `ClassBHyp`).** `819/704`
works for every ω = 3 triple and ordering, and no smaller constant does. -/
theorem c3_eq (H1 : Fam1Hyp) (H2 : ClassBHyp) :
    (∀ (a b c : ℕ), 0 < a → 0 < b → a + b = c → Nat.Coprime a b →
      (a * b * c).primeFactors.card = 3 → ∀ (P : Fin 3 → ℕ), Function.Injective P →
      (∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) →
      SharpS (819 / 704) (linP a b c P) (wP a b P)) ∧
    (∀ c0 : ℝ, c0 < 819 / 704 → ∃ (a b c : ℕ) (P : Fin 3 → ℕ),
      0 < a ∧ 0 < b ∧ a + b = c ∧ Nat.Coprime a b ∧ (a * b * c).primeFactors.card = 3 ∧
      Function.Injective P ∧ (∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) ∧
      ¬ SharpS c0 (linP a b c P) (wP a b P)) := by
  refine ⟨fun a b c ha hb hsum hcop h3 P hPinj hPrange =>
    c3_of_hyps H1 H2 a b c ha hb hsum hcop h3 P hPinj hPrange, fun c0 hc => ?_⟩
  refine ⟨1, 2047, 2048, ![23, 89, 2], by norm_num, by norm_num, by norm_num, by norm_num,
    ?_, ?_, ?_, c3_lower c0 hc⟩
  · have : (1 * 2047 * 2048 : ℕ).primeFactors = {2, 23, 89} := by
      rw [show (1 * 2047 * 2048 : ℕ) = 2 ^ 11 * 23 * 89 by norm_num]
      rw [Nat.primeFactors_mul (by norm_num) (by norm_num),
        Nat.primeFactors_mul (by norm_num) (by norm_num),
        Nat.primeFactors_pow _ (by norm_num), Nat.Prime.primeFactors (by norm_num),
        Nat.Prime.primeFactors (by norm_num), Nat.Prime.primeFactors (by norm_num)]
      decide
    rw [this]; decide
  · intro i j hij; fin_cases i <;> fin_cases j <;> simp_all
  · intro p
    have : (1 * 2047 * 2048 : ℕ).primeFactors = {2, 23, 89} := by
      rw [show (1 * 2047 * 2048 : ℕ) = 2 ^ 11 * 23 * 89 by norm_num]
      rw [Nat.primeFactors_mul (by norm_num) (by norm_num),
        Nat.primeFactors_mul (by norm_num) (by norm_num),
        Nat.primeFactors_pow _ (by norm_num), Nat.Prime.primeFactors (by norm_num),
        Nat.Prime.primeFactors (by norm_num), Nat.Prime.primeFactors (by norm_num)]
      decide
    rw [this]
    constructor
    · intro hp
      simp only [Finset.mem_insert, Finset.mem_singleton] at hp
      rcases hp with rfl | rfl | rfl
      · exact ⟨2, rfl⟩
      · exact ⟨0, rfl⟩
      · exact ⟨1, rfl⟩
    · rintro ⟨i, rfl⟩
      fin_cases i <;> simp

end R106.Top
