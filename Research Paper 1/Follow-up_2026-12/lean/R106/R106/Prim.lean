import R106.ClosedF2

/-!
# Primitivity of the closed-form `v₀` (follow-up)

`v0_primitive`: for distinct primes `p, q, s` and exponents `α, β, γ ≥ 1`, the closed-form vector
`v₀ = T (p/α, q/β, s/γ)` with `T = lcm(α/gcd(α,p), β/gcd(β,q), γ/gcd(γ,s))` is primitive:
`gcd(vaF, vbF, vcF) = 1`. No relation `p^α + q^β = s^γ` is needed.
-/

namespace R106.ClosedF2
open R106.GeomThree R106.TheoremSFull R106.Top R106.Bridge R106.Family2

/-- One index: with `d = e / gcd(e,P)`, `d ∣ T`, if a prime `r` divides `T` but not `T / d`, then
`r` does not divide `v = T P / e`. -/
lemma prim_one_index {r P e T : ℕ} (hr : r.Prime) (hP : P.Prime) (he : 1 ≤ e)
    (hT : e / Nat.gcd e P ∣ T) (hk : ¬ r ∣ T / (e / Nat.gcd e P)) (hrv : r ∣ T * P / e)
    (hrT : r ∣ T) : False := by
  have hd0 : 0 < e / Nat.gcd e P := div_gcd_pos he
  have hv : T * P / e * e = T * P := Nat.div_mul_cancel (dvd_T_mul he hT)
  have he' : e = e / Nat.gcd e P * Nat.gcd e P :=
    (Nat.div_mul_cancel (Nat.gcd_dvd_left e P)).symm
  generalize T * P / e = v at hv hrv
  generalize hg : Nat.gcd e P = g at hT hk he' hd0
  generalize hd : e / g = d at hT hk he' hd0
  obtain ⟨k, rfl⟩ := hT
  rw [Nat.mul_div_cancel_left k hd0] at hk
  have hvg : v * g = k * P := by
    have h2 : d * (v * g) = d * (k * P) := by
      rw [he'] at hv
      calc d * (v * g) = v * (d * g) := by ring
        _ = d * k * P := hv
        _ = d * (k * P) := by ring
    exact Nat.eq_of_mul_eq_mul_left hd0 h2
  by_cases hPr : P = r
  · subst hPr
    rcases hP.eq_one_or_self_of_dvd g (hg ▸ Nat.gcd_dvd_right e P) with h1 | h1
    · subst h1
      have hde : d = e := by rw [he']; ring
      have hne : ¬ P ∣ e := by
        intro h; have := Nat.dvd_gcd h (dvd_refl P); rw [hg] at this
        exact hP.one_lt.ne' (Nat.dvd_one.1 this)
      rcases hP.dvd_mul.1 hrT with h | h
      · exact hne (hde ▸ h)
      · exact hk h
    · subst h1
      have : v = k := Nat.eq_of_mul_eq_mul_right hP.pos hvg
      exact hk (this ▸ hrv)
  · have : r ∣ k * P := hvg ▸ dvd_mul_of_dvd_left hrv g
    rcases hr.dvd_mul.1 this with h | h
    · exact hk h
    · exact hPr ((Nat.prime_dvd_prime_iff_eq hr hP).1 h).symm

/-- If a prime `r ∤ T` divides `T P / e` (with `e ∣ T P`), then `r = P`. -/
lemma prim_eq_of_not_dvd {r P e T : ℕ} (hr : r.Prime) (hP : P.Prime) (he : 1 ≤ e)
    (hT : e / Nat.gcd e P ∣ T) (hrv : r ∣ T * P / e) (hrT : ¬ r ∣ T) : r = P := by
  have hv : T * P / e * e = T * P := Nat.div_mul_cancel (dvd_T_mul he hT)
  have : r ∣ T * P := hv ▸ dvd_mul_of_dvd_left hrv e
  rcases hr.dvd_mul.1 this with h | h
  · exact absurd h hrT
  · exact (Nat.prime_dvd_prime_iff_eq hr hP).1 h

/-- **Primitivity of the closed-form `v₀`**: for distinct primes `p, q, s` and `α, β, γ ≥ 1`,
`gcd(vaF, vbF, vcF) = 1`. -/
theorem v0_primitive {p q s α β γ : ℕ} (hp : p.Prime) (hq : q.Prime) (hs : s.Prime)
    (hpq : p ≠ q) (hps : p ≠ s) (hqs : q ≠ s) (hα : 1 ≤ α) (hβ : 1 ≤ β) (hγ : 1 ≤ γ) :
    Nat.gcd (Nat.gcd (vaF p q s α β γ) (vbF p q s α β γ)) (vcF p q s α β γ) = 1 := by
  rw [Nat.eq_one_iff_not_exists_prime_dvd]
  intro r hr hdvd
  have hT0 : 0 < TF p q s α β γ := TF_pos p q s α β γ hα hβ hγ
  have hTa : α / Nat.gcd α p ∣ TF p q s α β γ :=
    dvd_trans (Nat.dvd_lcm_left _ _) (Nat.dvd_lcm_left _ _)
  have hTb : β / Nat.gcd β q ∣ TF p q s α β γ :=
    dvd_trans (Nat.dvd_lcm_right _ _) (Nat.dvd_lcm_left _ _)
  have hTc : γ / Nat.gcd γ s ∣ TF p q s α β γ := Nat.dvd_lcm_right _ _
  have ha : r ∣ vaF p q s α β γ :=
    dvd_trans hdvd (dvd_trans (Nat.gcd_dvd_left _ _) (Nat.gcd_dvd_left _ _))
  have hb : r ∣ vbF p q s α β γ :=
    dvd_trans hdvd (dvd_trans (Nat.gcd_dvd_left _ _) (Nat.gcd_dvd_right _ _))
  have hc : r ∣ vcF p q s α β γ := dvd_trans hdvd (Nat.gcd_dvd_right _ _)
  unfold vaF at ha; unfold vbF at hb; unfold vcF at hc
  by_cases hrT : r ∣ TF p q s α β γ
  · -- some index has `¬ r ∣ T / dᵢ`, otherwise `T ∣ T / r`
    by_cases h1 : r ∣ TF p q s α β γ / (α / Nat.gcd α p)
    · by_cases h2 : r ∣ TF p q s α β γ / (β / Nat.gcd β q)
      · by_cases h3 : r ∣ TF p q s α β γ / (γ / Nat.gcd γ s)
        · exfalso
          have k1 : α / Nat.gcd α p ∣ TF p q s α β γ / r := Nat.dvd_div_of_mul_dvd (by rw [mul_comm]; exact Nat.mul_dvd_of_dvd_div hTa h1)
          have k2 : β / Nat.gcd β q ∣ TF p q s α β γ / r := Nat.dvd_div_of_mul_dvd (by rw [mul_comm]; exact Nat.mul_dvd_of_dvd_div hTb h2)
          have k3 : γ / Nat.gcd γ s ∣ TF p q s α β γ / r := Nat.dvd_div_of_mul_dvd (by rw [mul_comm]; exact Nat.mul_dvd_of_dvd_div hTc h3)
          have hL : TF p q s α β γ ∣ TF p q s α β γ / r :=
            Nat.lcm_dvd (Nat.lcm_dvd k1 k2) k3
          have hpos : 0 < TF p q s α β γ / r := Nat.div_pos (Nat.le_of_dvd hT0 hrT) hr.pos
          have := Nat.le_of_dvd hpos hL
          have := Nat.div_lt_self hT0 hr.one_lt
          omega
        · exact prim_one_index hr hs hγ hTc h3 hc hrT
      · exact prim_one_index hr hq hβ hTb h2 hb hrT
    · exact prim_one_index hr hp hα hTa h1 ha hrT
  · exact hpq ((prim_eq_of_not_dvd hr hp hα hTa ha hrT).symm.trans
      (prim_eq_of_not_dvd hr hq hβ hTb hb hrT))

/-- `ClassBRed` with the primitivity conjunct removed (it is now `v0_primitive`): what remains per
class-(b) triple is attainment of `Δ_cf` on the integer plane and the closed-form A'' inequality. -/
def ClassBRed' : Prop :=
  ∀ p q s α β γ : ℕ, p.Prime → q.Prime → s.Prime → p ≠ q → p ≠ s → q ≠ s →
    1 ≤ α → 1 ≤ β → 1 ≤ γ → p ^ α + q ^ β = s ^ γ →
    ¬ ((α = 1 ∧ β = 1) ∨ (α = 1 ∧ γ = 1) ∨ (β = 1 ∧ γ = 1)) →
    (∃ u ∈ intPlane (linP (p ^ α) (q ^ β) (s ^ γ) ![p, q, s]),
      dot (wP (p ^ α) (q ^ β) ![p, q, s]) u = DeltaCF p q s α β γ) ∧
    F5Ineq (819 / 704) p q s α β γ

theorem classBRed_of_red' (H : ClassBRed') : ClassBRed := by
  intro p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum hnot
  obtain ⟨hu, hineq⟩ := H p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum hnot
  exact ⟨⟨v0_primitive hp hq hs hpq hps hqs hα hβ hγ, hu⟩, hineq⟩

theorem classB_of_red' (H : ClassBRed') : ClassBHyp := classB_of_red (classBRed_of_red' H)

/-- `c3_eq` with the class-(b) hypothesis reduced to `ClassBRed'`. -/
theorem c3_eq_red' (H1 : Fam1Hyp) (H2 : ClassBRed') :
    (∀ (a b c : ℕ), 0 < a → 0 < b → a + b = c → Nat.Coprime a b →
      (a * b * c).primeFactors.card = 3 → ∀ (P : Fin 3 → ℕ), Function.Injective P →
      (∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) →
      SharpS (819 / 704) (linP a b c P) (wP a b P)) ∧
    (∀ c0 : ℝ, c0 < 819 / 704 → ∃ (a b c : ℕ) (P : Fin 3 → ℕ),
      0 < a ∧ 0 < b ∧ a + b = c ∧ Nat.Coprime a b ∧ (a * b * c).primeFactors.card = 3 ∧
      Function.Injective P ∧ (∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) ∧
      ¬ SharpS c0 (linP a b c P) (wP a b P)) :=
  c3_eq_red H1 (classBRed_of_red' H2)

end R106.ClosedF2

#print axioms R106.ClosedF2.v0_primitive
#print axioms R106.ClosedF2.c3_eq_red'
