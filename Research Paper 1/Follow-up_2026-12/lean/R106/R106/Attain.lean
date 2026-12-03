import R106.Prim

/-!
# Attainment of the closed-form `Δ` for family 2 (follow-up)

`delta_attained`: for every family-2 triple `p^α + q^β = s^γ` (distinct primes, exponents `≥ 1`),
some point of the integer plane of Pasten's `lin` has `W = Δ_cf = A_p A_q A_s / (g T)`.

Construction (`F1_F2_ratio_one.md`, step 3, made explicit). Let `n = lin / g`, which is integral.
Let `z` be a Bézout vector for the coordinates of `v₀`, so `z · v₀ = 1`; it exists by
`v0_primitive`. Then `u = -(n × z)` lies in the integer plane, and `g T W(u) = A_p A_q A_s`.
The last step uses `vₐ A_p = T a`, `v_b A_q = T b`, `v_c A_s = T c`, `a + b = c` and `z · v₀ = 1`.

With `W_mult` (every `W`-value is a multiple of `Δ_cf`), this gives `Δ = Δ_cf` exactly. The
residual of `ClassBHyp` is then only the closed-form A'' inequality `F5Ineq (819/704)`.
-/

namespace R106.ClosedF2
open R106.GeomThree R106.TheoremSFull R106.Top R106.Bridge R106.Family2

section core
variable (g T a b c : ℝ) (Ap' Aq' As' va vb vc k l m : ℤ)

/-- The explicit attaining point, `-(n × z)` with `n = (Ap', Aq', -As')` and `z = (k, l, m)`. -/
def uAtt : Fin 3 → ℝ :=
  ![((-(Aq' * m) - As' * l : ℤ) : ℝ), ((As' * k + Ap' * m : ℤ) : ℝ), ((Aq' * k - Ap' * l : ℤ) : ℝ)]

theorem delta_attained_core (hg : 0 < g) (hT : 0 < T)
    (hA : (va : ℝ) * (g * Ap') = T * a) (hB : (vb : ℝ) * (g * Aq') = T * b)
    (hC : (vc : ℝ) * (g * As') = T * c) (hc : a + b = c)
    (hbez : (k : ℝ) * va + l * vb + m * vc = 1) :
    uAtt Ap' Aq' As' k l m ∈ intPlane (linF (g * Ap') (g * Aq') (g * As')) ∧
    dot (wF (g * Ap') (g * Aq') a b) (uAtt Ap' Aq' As' k l m)
      = (g * Ap') * (g * Aq') * (g * As') / (g * T) := by
  refine ⟨⟨fun i => ?_, ?_⟩, ?_⟩
  · fin_cases i
    · exact ⟨_, rfl⟩
    · exact ⟨_, rfl⟩
    · exact ⟨_, rfl⟩
  · rw [dot_linF]; simp only [uAtt]; push_cast
    ring
  · have hgT : g * T ≠ 0 := (mul_pos hg hT).ne'
    rw [eq_div_iff hgT, dot_wF]; simp only [uAtt]; push_cast
    linear_combination
      (g ^ 2 * Ap' * (-(Aq' * m : ℝ) - As' * l)) * hB
      + (-(g ^ 2) * Aq' * ((As' : ℝ) * k + Ap' * m)) * hA
      + (g ^ 2 * Ap' * Aq' * m) * (hA + hB - hC + T * hc)
      + (g ^ 3 * Ap' * Aq' * As') * hbez

/-- `delta_attained_core` with `A_p, A_q, A_s` kept abstract and `A = g · A'`. -/
theorem delta_attained_core' (Ap Aq As : ℝ) (hg : 0 < g) (hT : 0 < T)
    (hAp : Ap = g * Ap') (hAq : Aq = g * Aq') (hAs : As = g * As')
    (hA : (va : ℝ) * Ap = T * a) (hB : (vb : ℝ) * Aq = T * b) (hC : (vc : ℝ) * As = T * c)
    (hc : a + b = c) (hbez : (k : ℝ) * va + l * vb + m * vc = 1) :
    ∃ u ∈ intPlane (linF Ap Aq As), dot (wF Ap Aq a b) u = Ap * Aq * As / (g * T) := by
  subst hAp hAq hAs
  exact ⟨_, (delta_attained_core g T a b c Ap' Aq' As' va vb vc k l m hg hT hA hB hC hc hbez).1,
    (delta_attained_core g T a b c Ap' Aq' As' va vb vc k l m hg hT hA hB hC hc hbez).2⟩

end core

/-- **Attainment of `Δ_cf`.** For every family-2 triple, some point of the integer plane of
Pasten's `lin` has `W = Δ_cf`. Together with `v0_primitive` this discharges `ClosedF2Facts`. -/
theorem delta_attained {p q s α β γ : ℕ} (hp : p.Prime) (hq : q.Prime) (hs : s.Prime)
    (hpq : p ≠ q) (hps : p ≠ s) (hqs : q ≠ s) (hα : 1 ≤ α) (hβ : 1 ≤ β) (hγ : 1 ≤ γ)
    (hsum : p ^ α + q ^ β = s ^ γ) :
    ∃ u ∈ intPlane (linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s]),
      dot (wP (p ^ α) (q ^ β) ![p, q, s]) u = DeltaCF p q s α β γ := by
  have hlin := linP_family2 hp hq hs hpq hps hqs hα hβ hγ
  have hw := wP_family2 γ hp hq hpq hps hqs hα hβ
  rw [hlin, hw]
  set T := TF p q s α β γ with hTdef
  have hT0 : 0 < T := TF_pos p q s α β γ hα hβ hγ
  have hTa : α / Nat.gcd α p ∣ T := (Nat.dvd_lcm_left _ _).trans (Nat.dvd_lcm_left _ _)
  have hTb : β / Nat.gcd β q ∣ T := (Nat.dvd_lcm_right _ _).trans (Nat.dvd_lcm_left _ _)
  have hTc : γ / Nat.gcd γ s ∣ T := Nat.dvd_lcm_right _ _
  have hA := v_mul hα hTa
  have hB := v_mul hβ hTb
  have hC := v_mul hγ hTc
  have hlin2 : lin2 p q s α β γ = linF ((α * p ^ (α - 1) : ℕ) : ℝ) ((β * q ^ (β - 1) : ℕ) : ℝ)
      ((γ * s ^ (γ - 1) : ℕ) : ℝ) := by
    funext i; fin_cases i <;> simp [lin2, linF]
  have hw2 : w2 p q s α β γ = wF ((α * p ^ (α - 1) : ℕ) : ℝ) ((β * q ^ (β - 1) : ℕ) : ℝ)
      ((p ^ α : ℕ) : ℝ) ((q ^ β : ℕ) : ℝ) := by
    funext i; fin_cases i <;> simp [w2, wF]
  rw [hlin2, hw2]
  obtain ⟨k', l', m', hbez'⟩ := bezout3 (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ)
  rw [v0_primitive hp hq hs hpq hps hqs hα hβ hγ] at hbez'
  have hp0 := hp.pos; have hq0 := hq.pos; have hs0 := hs.pos
  have hCpos : 0 < γ * s ^ (γ - 1) := Nat.mul_pos hγ (pow_pos hs0 _)
  set G := gF p q s α β γ with hGdef
  have hG0 : 0 < G := Nat.gcd_pos_of_pos_right _ hCpos
  have dA : G ∣ α * p ^ (α - 1) := (Nat.gcd_dvd_left _ _).trans (Nat.gcd_dvd_left _ _)
  have dB : G ∣ β * q ^ (β - 1) := (Nat.gcd_dvd_left _ _).trans (Nat.gcd_dvd_right _ _)
  have dC : G ∣ γ * s ^ (γ - 1) := Nat.gcd_dvd_right _ _
  have eA : ((α * p ^ (α - 1) : ℕ) : ℝ) = (G : ℝ) * (((α * p ^ (α - 1) / G : ℕ) : ℤ) : ℝ) := by
    rw [Int.cast_natCast, ← Nat.cast_mul, Nat.mul_div_cancel' dA]
  have eB : ((β * q ^ (β - 1) : ℕ) : ℝ) = (G : ℝ) * (((β * q ^ (β - 1) / G : ℕ) : ℤ) : ℝ) := by
    rw [Int.cast_natCast, ← Nat.cast_mul, Nat.mul_div_cancel' dB]
  have eC : ((γ * s ^ (γ - 1) : ℕ) : ℝ) = (G : ℝ) * (((γ * s ^ (γ - 1) / G : ℕ) : ℤ) : ℝ) := by
    rw [Int.cast_natCast, ← Nat.cast_mul, Nat.mul_div_cancel' dC]
  have key := delta_attained_core' (G : ℝ) (T : ℝ) ((p ^ α : ℕ) : ℝ) ((q ^ β : ℕ) : ℝ)
    ((s ^ γ : ℕ) : ℝ) _ _ _ (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ) k' l' m'
    _ _ _ (by exact_mod_cast hG0) (by exact_mod_cast hT0) eA eB eC
    (by have := congrArg (fun n : ℕ => (n : ℝ)) hA; push_cast at this ⊢; simpa [vaF] using this)
    (by have := congrArg (fun n : ℕ => (n : ℝ)) hB; push_cast at this ⊢; simpa [vbF] using this)
    (by have := congrArg (fun n : ℕ => (n : ℝ)) hC; push_cast at this ⊢; simpa [vcF] using this)
    (by exact_mod_cast hsum) (by exact_mod_cast hbez')
  simpa [DeltaCF] using key

/-- The closed-form facts hold for every family-2 triple: `ClosedF2Facts` is a theorem. -/
theorem closedF2Facts_holds {p q s α β γ : ℕ} (hp : p.Prime) (hq : q.Prime) (hs : s.Prime)
    (hpq : p ≠ q) (hps : p ≠ s) (hqs : q ≠ s) (hα : 1 ≤ α) (hβ : 1 ≤ β) (hγ : 1 ≤ γ)
    (hsum : p ^ α + q ^ β = s ^ γ) : ClosedF2Facts p q s α β γ :=
  ⟨v0_primitive hp hq hs hpq hps hqs hα hβ hγ,
    delta_attained hp hq hs hpq hps hqs hα hβ hγ hsum⟩

/-- **The residual of `ClassBHyp` is now only the closed-form A'' inequality** for class-(b) triples:
pure arithmetic in `p, q, s, α, β, γ`. -/
def ClassBIneq : Prop :=
  ∀ p q s α β γ : ℕ, p.Prime → q.Prime → s.Prime → p ≠ q → p ≠ s → q ≠ s →
    1 ≤ α → 1 ≤ β → 1 ≤ γ → p ^ α + q ^ β = s ^ γ →
    ¬ ((α = 1 ∧ β = 1) ∨ (α = 1 ∧ γ = 1) ∨ (β = 1 ∧ γ = 1)) →
    F5Ineq (819 / 704) p q s α β γ

theorem classBRed_of_ineq (H : ClassBIneq) : ClassBRed := by
  intro p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum hnot
  exact ⟨closedF2Facts_holds hp hq hs hpq hps hqs hα hβ hγ hsum,
    H p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum hnot⟩

theorem classB_of_ineq (H : ClassBIneq) : ClassBHyp := classB_of_red (classBRed_of_ineq H)

/-- `c3_eq` with the class-(b) hypothesis reduced to the closed-form inequality `ClassBIneq`. -/
theorem c3_eq_ineq (H1 : Fam1Hyp) (H2 : ClassBIneq) :
    (∀ (a b c : ℕ), 0 < a → 0 < b → a + b = c → Nat.Coprime a b →
      (a * b * c).primeFactors.card = 3 → ∀ (P : Fin 3 → ℕ), Function.Injective P →
      (∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) →
      SharpS (819 / 704) (linP a b c P) (wP a b P)) ∧
    (∀ c0 : ℝ, c0 < 819 / 704 → ∃ (a b c : ℕ) (P : Fin 3 → ℕ),
      0 < a ∧ 0 < b ∧ a + b = c ∧ Nat.Coprime a b ∧ (a * b * c).primeFactors.card = 3 ∧
      Function.Injective P ∧ (∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) ∧
      ¬ SharpS c0 (linP a b c P) (wP a b P)) :=
  c3_eq_red H1 (classBRed_of_ineq H2)

/-- **Case-(ii)-only residual.** The closed-form A'' inequality is required only for class-(b) triples in
case (ii) (`CaseIIP`: every lattice point with `W ≠ 0` is strictly longer than `v₀`), the only case where
the proof uses it. Implied by `ClassBIneq` (`classBIneqII_of_ineq`), so no stronger; whether it is strictly weaker is not established. -/
def ClassBIneqII : Prop :=
  ∀ p q s α β γ : ℕ, p.Prime → q.Prime → s.Prime → p ≠ q → p ≠ s → q ≠ s →
    1 ≤ α → 1 ≤ β → 1 ≤ γ → p ^ α + q ^ β = s ^ γ →
    ¬ ((α = 1 ∧ β = 1) ∨ (α = 1 ∧ γ = 1) ∨ (β = 1 ∧ γ = 1)) →
    CaseIIP p q s α β γ → F5Ineq (819 / 704) p q s α β γ

theorem classBIneqII_of_ineq (H : ClassBIneq) : ClassBIneqII :=
  fun p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum hnot _ =>
    H p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum hnot

/-- Also implied by "case (ii) never occurs in class (b)". -/
theorem classBIneqII_of_noCaseII
    (H : ∀ p q s α β γ : ℕ, p.Prime → q.Prime → s.Prime → p ≠ q → p ≠ s → q ≠ s →
      1 ≤ α → 1 ≤ β → 1 ≤ γ → p ^ α + q ^ β = s ^ γ →
      ¬ ((α = 1 ∧ β = 1) ∨ (α = 1 ∧ γ = 1) ∨ (β = 1 ∧ γ = 1)) → ¬ CaseIIP p q s α β γ) :
    ClassBIneqII :=
  fun p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum hnot hii =>
    absurd hii (H p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum hnot)

theorem classB_of_ineqII (H : ClassBIneqII) : ClassBHyp := by
  intro p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum hnot
  exact sharp_family2_of_closed_ii (819 / 704) (by norm_num) hp hq hs hpq hps hqs hα hβ hγ hsum
    (closedF2Facts_holds hp hq hs hpq hps hqs hα hβ hγ hsum)
    (H p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum hnot)

/-- `c3_eq` CONDITIONAL on `Fam1Hyp` and the weaker, case-(ii)-only `ClassBIneqII`. -/
theorem c3_eq_ineq_ii (H1 : Fam1Hyp) (H2 : ClassBIneqII) :
    (∀ (a b c : ℕ), 0 < a → 0 < b → a + b = c → Nat.Coprime a b →
      (a * b * c).primeFactors.card = 3 → ∀ (P : Fin 3 → ℕ), Function.Injective P →
      (∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) →
      SharpS (819 / 704) (linP a b c P) (wP a b P)) ∧
    (∀ c0 : ℝ, c0 < 819 / 704 → ∃ (a b c : ℕ) (P : Fin 3 → ℕ),
      0 < a ∧ 0 < b ∧ a + b = c ∧ Nat.Coprime a b ∧ (a * b * c).primeFactors.card = 3 ∧
      Function.Injective P ∧ (∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) ∧
      ¬ SharpS c0 (linP a b c P) (wP a b P)) :=
  c3_eq H1 (classB_of_ineqII H2)

end R106.ClosedF2

#print axioms R106.ClosedF2.delta_attained_core
#print axioms R106.ClosedF2.closedF2Facts_holds
#print axioms R106.ClosedF2.c3_eq_ineq
#print axioms R106.ClosedF2.c3_eq_ineq_ii
#print axioms R106.ClosedF2.classBIneqII_of_ineq
