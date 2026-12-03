import Mathlib
import R106.Family1
import R106.Family2

/-!
# From Pasten's general formulas to the explicit `lin` / `w` of the family files

Pasten's coefficient is `c_p(n) = n v_p(n) / p`. For a triple `a + b = c` and an ordering
`P : Fin 3 → ℕ` of the three primes of `abc`, the paper defines

* `lin_i = c_{P i}(a) + c_{P i}(b) - c_{P i}(c)` (so `Λ = {x ∈ ℤ³ : lin · x = 0}`), and
* `w_i = a c_{P i}(b) - b c_{P i}(a)` (so `W = w · x`).

Here `cp`, `linP`, `wP` are exactly these, with `v_p = Nat.factorization`. The lemmas below show
that for the three families they are the vectors `lin2`/`w2`, `lin1a`/`w1a` and `lin1b`/`w1b`
used in `Family2.lean` and `Family1.lean`. The corollaries restate Theorem S with `linP`/`wP`, so
the explicit vectors are no longer an unproved input.
-/

namespace R106.Bridge

open R106.GeomThree R106.TheoremSFull R106.Family1 R106.Family2

/-- Pasten's coefficient `c_p(n) = n v_p(n) / p`. -/
noncomputable def cp (n p : ℕ) : ℝ := (n : ℝ) * (n.factorization p : ℝ) / p

/-- `lin_i = c_{P i}(a) + c_{P i}(b) - c_{P i}(c)`. -/
noncomputable def linP (a b c : ℕ) (P : Fin 3 → ℕ) : Fin 3 → ℝ :=
  fun i => cp a (P i) + cp b (P i) - cp c (P i)

/-- `w_i = a c_{P i}(b) - b c_{P i}(a)`. -/
noncomputable def wP (a b : ℕ) (P : Fin 3 → ℕ) : Fin 3 → ℝ :=
  fun i => (a : ℝ) * cp b (P i) - (b : ℝ) * cp a (P i)

lemma cp_one (p : ℕ) : cp 1 p = 0 := by simp [cp]

lemma cp_of_fact_zero {n p : ℕ} (h : n.factorization p = 0) : cp n p = 0 := by
  simp [cp, h]

lemma fact_pow_self {p : ℕ} (hp : p.Prime) (α : ℕ) : (p ^ α).factorization p = α := by
  rw [Nat.factorization_pow, Finsupp.smul_apply, hp.factorization_self, smul_eq_mul, mul_one]

lemma fact_pow_other {p q : ℕ} (hp : p.Prime) (hpq : p ≠ q) (α : ℕ) :
    (p ^ α).factorization q = 0 := by
  rw [Nat.factorization_pow, Finsupp.smul_apply, hp.factorization, Finsupp.single_apply,
    if_neg hpq, smul_zero]

lemma cp_pow_self {p : ℕ} (hp : p.Prime) {α : ℕ} (hα : 1 ≤ α) :
    cp (p ^ α) p = (α : ℝ) * (p : ℝ) ^ (α - 1) := by
  have hp0 : (p : ℝ) ≠ 0 := by exact_mod_cast hp.ne_zero
  unfold cp
  rw [fact_pow_self hp]
  have : (p : ℝ) ^ α = p * p ^ (α - 1) := by
    rw [← pow_succ']; congr 1; omega
  push_cast
  rw [this]; field_simp

lemma cp_pow_other {p q : ℕ} (hp : p.Prime) (hpq : p ≠ q) (α : ℕ) : cp (p ^ α) q = 0 :=
  cp_of_fact_zero (fact_pow_other hp hpq α)

lemma fact_mul2 {q r : ℕ} (hq : q.Prime) (hr : r.Prime) (β ρ x : ℕ) :
    (q ^ β * r ^ ρ).factorization x = (q ^ β).factorization x + (r ^ ρ).factorization x := by
  rw [Nat.factorization_mul (pow_ne_zero _ hq.ne_zero) (pow_ne_zero _ hr.ne_zero)]
  rfl

lemma cp_mul2_left {q r : ℕ} (hq : q.Prime) (hr : r.Prime) (hqr : q ≠ r) {β : ℕ} (hβ : 1 ≤ β)
    (ρ : ℕ) : cp (q ^ β * r ^ ρ) q = (β : ℝ) * (q : ℝ) ^ (β - 1) * (r : ℝ) ^ ρ := by
  have hq0 : (q : ℝ) ≠ 0 := by exact_mod_cast hq.ne_zero
  unfold cp
  rw [fact_mul2 hq hr, fact_pow_self hq, fact_pow_other hr (Ne.symm hqr), add_zero]
  have : (q : ℝ) ^ β = q * q ^ (β - 1) := by
    rw [← pow_succ']; congr 1; omega
  push_cast
  rw [this]; field_simp

lemma cp_mul2_right {q r : ℕ} (hq : q.Prime) (hr : r.Prime) (hqr : q ≠ r) (β : ℕ) {ρ : ℕ}
    (hρ : 1 ≤ ρ) : cp (q ^ β * r ^ ρ) r = (ρ : ℝ) * (q : ℝ) ^ β * (r : ℝ) ^ (ρ - 1) := by
  have hr0 : (r : ℝ) ≠ 0 := by exact_mod_cast hr.ne_zero
  unfold cp
  rw [fact_mul2 hq hr, fact_pow_self hr, fact_pow_other hq hqr, zero_add]
  have : (r : ℝ) ^ ρ = r * r ^ (ρ - 1) := by
    rw [← pow_succ']; congr 1; omega
  push_cast
  rw [this]; field_simp

lemma cp_mul2_other {q r s : ℕ} (hq : q.Prime) (hr : r.Prime) (hqs : q ≠ s) (hrs : r ≠ s)
    (β ρ : ℕ) : cp (q ^ β * r ^ ρ) s = 0 := by
  apply cp_of_fact_zero
  rw [fact_mul2 hq hr, fact_pow_other hq hqs, fact_pow_other hr hrs]

/-! ## Family (2): `a = p^α`, `b = q^β`, `c = s^γ` -/

theorem linP_family2 {p q s α β γ : ℕ} (hp : p.Prime) (hq : q.Prime) (hs : s.Prime)
    (hpq : p ≠ q) (hps : p ≠ s) (hqs : q ≠ s) (hα : 1 ≤ α) (hβ : 1 ≤ β) (hγ : 1 ≤ γ) :
    linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s] = lin2 p q s α β γ := by
  funext i
  fin_cases i <;>
    simp [linP, lin2, cp_pow_self, cp_pow_other, hp, hq, hs, hpq, hps, hqs, Ne.symm hpq,
      Ne.symm hps, Ne.symm hqs, hα, hβ, hγ]

theorem wP_family2 {p q s α β : ℕ} (γ : ℕ) (hp : p.Prime) (hq : q.Prime)
    (hpq : p ≠ q) (hps : p ≠ s) (hqs : q ≠ s) (hα : 1 ≤ α) (hβ : 1 ≤ β) :
    wP (p ^ α) (q ^ β) ![p, q, s] = w2 p q s α β γ := by
  funext i
  fin_cases i <;>
    simp [wP, w2, cp_pow_self, cp_pow_other, hp, hq, hpq, hps, hqs, Ne.symm hpq, hα, hβ]

/-! ## Family (1a): `a = 1`, `b = q^β`, `c = r^ρ s^σ` -/

theorem linP_family1a {q r s β ρ σ : ℕ} (hq : q.Prime) (hr : r.Prime) (hs : s.Prime)
    (hqr : q ≠ r) (hqs : q ≠ s) (hrs : r ≠ s) (hβ : 1 ≤ β) (hρ : 1 ≤ ρ) (hσ : 1 ≤ σ) :
    linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s] = lin1a q r s β ρ σ := by
  funext i
  fin_cases i
  · simp [linP, lin1a, cp_one, cp_pow_self hq hβ, cp_mul2_other hr hs (Ne.symm hqr) (Ne.symm hqs)]
  · simp [linP, lin1a, cp_one, cp_pow_other hq hqr, cp_mul2_left hr hs hrs hρ]
  · simp [linP, lin1a, cp_one, cp_pow_other hq hqs, cp_mul2_right hr hs hrs ρ hσ]

theorem wP_family1a {q r s β : ℕ} (hq : q.Prime) (hqr : q ≠ r) (hqs : q ≠ s)
    (hβ : 1 ≤ β) :
    wP 1 (q ^ β) ![q, r, s] = w1a q β := by
  funext i
  fin_cases i
  · simp [wP, w1a, cp_one, cp_pow_self hq hβ]
  · simp [wP, w1a, cp_one, cp_pow_other hq hqr]
  · simp [wP, w1a, cp_one, cp_pow_other hq hqs]

/-! ## Family (1b): `a = 1`, `b = q^β r^ρ`, `c = s^σ` -/

theorem linP_family1b {q r s β ρ σ : ℕ} (hq : q.Prime) (hr : r.Prime) (hs : s.Prime)
    (hqr : q ≠ r) (hqs : q ≠ s) (hrs : r ≠ s) (hβ : 1 ≤ β) (hρ : 1 ≤ ρ) (hσ : 1 ≤ σ) :
    linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s] = lin1b q r s β ρ σ := by
  funext i
  fin_cases i
  · simp [linP, lin1b, cp_one, cp_mul2_left hq hr hqr hβ, cp_pow_other hs (Ne.symm hqs)]
  · simp [linP, lin1b, cp_one, cp_mul2_right hq hr hqr β hρ, cp_pow_other hs (Ne.symm hrs)]
  · simp [linP, lin1b, cp_one, cp_mul2_other hq hr hqs hrs, cp_pow_self hs hσ]

theorem wP_family1b {q r s β ρ : ℕ} (hq : q.Prime) (hr : r.Prime) (hqr : q ≠ r) (hqs : q ≠ s)
    (hrs : r ≠ s) (hβ : 1 ≤ β) (hρ : 1 ≤ ρ) :
    wP 1 (q ^ β * r ^ ρ) ![q, r, s] = w1b q r β ρ := by
  funext i
  fin_cases i
  · simp [wP, w1b, cp_one, cp_mul2_left hq hr hqr hβ]
  · simp [wP, w1b, cp_one, cp_mul2_right hq hr hqr β hρ]
  · simp [wP, w1b, cp_one, cp_mul2_other hq hr hqs hrs]

end R106.Bridge

/-! ## Theorem S stated with Pasten's general `lin` and `w` -/

namespace R106.Bridge

open R106.GeomThree R106.TheoremSFull R106.Family1 R106.Family2

/-- **Theorem S, family (2)**, with `lin`, `w` given by Pasten's general formulas. -/
theorem theoremS_family2_pasten (p q s α β γ : ℕ) (hp : p.Prime) (hq : q.Prime) (hs : s.Prime)
    (hpq : p ≠ q) (hps : p ≠ s) (hqs : q ≠ s) (hα : 1 ≤ α) (hβ : 1 ≤ β) (hγ : 1 ≤ γ)
    (hsum : p ^ α + q ^ β = s ^ γ)
    (z u : Fin 3 → ℝ) (L1 Δ M lam : ℝ)
    (hz : dot (linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s]) z = 0) (hzK : supn z ≤ 1)
    (hWz : dot (wP (p ^ α) (q ^ β) ![p, q, s]) z = L1) (hL1 : 0 < L1)
    (hu : u ∈ intPlane (linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s]))
    (hWu : dot (wP (p ^ α) (q ^ β) ![p, q, s]) u = Δ) (hΔ : 0 < Δ)
    (hM : ∃ x ∈ intPlane (linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s]),
      dot (wP (p ^ α) (q ^ β) ![p, q, s]) x ≠ 0 ∧ supn x = M)
    (hMmin : ∀ x ∈ intPlane (linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s]),
      dot (wP (p ^ α) (q ^ β) ![p, q, s]) x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane (linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s]), y ≠ 0 ∧ supn y = lam)
    (hlammin : ∀ y ∈ intPlane (linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s]), y ≠ 0 →
      lam ≤ supn y) :
    M < 3 / 2 * max (Δ / L1) lam := by
  rw [linP_family2 hp hq hs hpq hps hqs hα hβ hγ] at hz hu hM hMmin hlam hlammin
  rw [wP_family2 γ hp hq hpq hps hqs hα hβ] at hWz hWu hM hMmin
  exact theoremS_family2 p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum z u L1 Δ M lam hz hzK hWz
    hL1 hu hWu hΔ hM hMmin hlam hlammin

/-- **Theorem S, family (1a)** (`1 + q^β = r^ρ s^σ`), with Pasten's general `lin`, `w`. -/
theorem theoremS_family1a_pasten (q r s β ρ σ : ℕ) (hq : q.Prime) (hr : r.Prime) (hs : s.Prime)
    (hqr : q ≠ r) (hqs : q ≠ s) (hrs : r ≠ s) (hβ : 1 ≤ β) (hρ : 1 ≤ ρ) (hσ : 1 ≤ σ)
    (hsum : 1 + q ^ β = r ^ ρ * s ^ σ)
    (z u : Fin 3 → ℝ) (L1 Δ M lam : ℝ)
    (hz : dot (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]) z = 0) (hzK : supn z ≤ 1)
    (hWz : dot (wP 1 (q ^ β) ![q, r, s]) z = L1) (hL1 : 0 < L1)
    (hu : u ∈ intPlane (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]))
    (hWu : dot (wP 1 (q ^ β) ![q, r, s]) u = Δ) (hΔ : 0 < Δ)
    (hM : ∃ x ∈ intPlane (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]),
      dot (wP 1 (q ^ β) ![q, r, s]) x ≠ 0 ∧ supn x = M)
    (hMmin : ∀ x ∈ intPlane (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]),
      dot (wP 1 (q ^ β) ![q, r, s]) x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]), y ≠ 0 ∧ supn y = lam)
    (hlammin : ∀ y ∈ intPlane (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]), y ≠ 0 →
      lam ≤ supn y) :
    M < 3 / 2 * max (Δ / L1) lam := by
  rw [linP_family1a hq hr hs hqr hqs hrs hβ hρ hσ] at hz hu hM hMmin hlam hlammin
  rw [wP_family1a hq hqr hqs hβ] at hWz hWu hM hMmin
  exact theoremS_family1a q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum z u L1 Δ M lam hz hzK
    hWz hL1 hu hWu hΔ hM hMmin hlam hlammin

/-- **Theorem S, family (1b)** (`1 + q^β r^ρ = s^σ`), with Pasten's general `lin`, `w`. -/
theorem theoremS_family1b_pasten (q r s β ρ σ : ℕ) (hq : q.Prime) (hr : r.Prime) (hs : s.Prime)
    (hqr : q ≠ r) (hqs : q ≠ s) (hrs : r ≠ s) (hβ : 1 ≤ β) (hρ : 1 ≤ ρ) (hσ : 1 ≤ σ)
    (hsum : 1 + q ^ β * r ^ ρ = s ^ σ)
    (z u : Fin 3 → ℝ) (L1 Δ M lam : ℝ)
    (hz : dot (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s]) z = 0) (hzK : supn z ≤ 1)
    (hWz : dot (wP 1 (q ^ β * r ^ ρ) ![q, r, s]) z = L1) (hL1 : 0 < L1)
    (hu : u ∈ intPlane (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s]))
    (hWu : dot (wP 1 (q ^ β * r ^ ρ) ![q, r, s]) u = Δ) (hΔ : 0 < Δ)
    (hM : ∃ x ∈ intPlane (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s]),
      dot (wP 1 (q ^ β * r ^ ρ) ![q, r, s]) x ≠ 0 ∧ supn x = M)
    (hMmin : ∀ x ∈ intPlane (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s]),
      dot (wP 1 (q ^ β * r ^ ρ) ![q, r, s]) x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s]), y ≠ 0 ∧ supn y = lam)
    (hlammin : ∀ y ∈ intPlane (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s]), y ≠ 0 →
      lam ≤ supn y) :
    M < 3 / 2 * max (Δ / L1) lam := by
  rw [linP_family1b hq hr hs hqr hqs hrs hβ hρ hσ] at hz hu hM hMmin hlam hlammin
  rw [wP_family1b hq hr hqr hqs hrs hβ hρ] at hWz hWu hM hMmin
  exact theoremS_family1b q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum z u L1 Δ M lam hz hzK
    hWz hL1 hu hWu hΔ hM hMmin hlam hlammin

end R106.Bridge
