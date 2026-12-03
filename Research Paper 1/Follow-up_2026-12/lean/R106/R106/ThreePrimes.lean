import Mathlib
import R106.TheoremS

/-!
# Three primes: Lemma R (algebraic parts) and the arithmetic chain of Theorem S

Family (2): `a = p^α`, `b = q^β`, `c = s^γ`, `a + b = c`. With `A = lin_p = c_p(a) = α p^(α-1)`,
`lin_q = c_q(b)`, `lin_s = -c_s(c)` and `w = (-b A, a c_q(b), 0)`.

What is formalised here:

* `rho_one_forces_split`: `|r_q| = |r_s|` at `t = -b` (`ρ = 1`) gives `β s = γ q`, hence (with
  `TheoremS.exponent_split`) `β = q m`, `γ = s m`.
* `W_on_Lambda`: with `β = qm`, `γ = sm`, on `Λ` we have `W = c b m (x_q - x_s)`.
* `dominance_forces`: `|lin_p| ≥ |lin_q| + |lin_s|` gives `α > p m`.
* `Lambda0_coords`, `Lambda0_classify`, `v0_norm_le`: `Λ₀` is cut out by `x_q = x_s` and
  `α x_p = p m x_q`; its generator is `(pm, α, α)/g`, of norm `α/g ≤ α` (and `1` when `pm = α`).
* `L1_le`, `L1_attained`: `L₁ = 2 c b m` (uses dominance for the attaining point).
* `Lstar_eq`: `L* = Δ / L₁ = δ / 2` when `Δ = c b m δ`.
* `delta_dvd`: Lemma V gives `p^(α - 1 - v_p(m)) ∣ x_q - x_s` on `Λ`.
* `equality_forces`: `M ≤ L* + v/2` and `M = (3/2) max(L*, v)` force `L* = v`.
* `theoremS_family2_p`, `theoremS_family2_s`: the chain from `L* = v` to a contradiction.
* `theoremS_family1`: `L* = v = 1` and `M = L* + v/2` is impossible for integer `M`.

Not formalised: Lemma E (the planar convexity step that equality in Theorem A′ forces a
rhombus body), the identification of the rhombus with dominance plus `ρ = 1`, Theorem A and A′
themselves, and the fact that `δ` (the gcd of `x_q - x_s` over `Λ`) is attained.
-/

namespace R106.ThreePrimes

/-! ## Lemma R, family (2), `i₀ = p` -/

/-- `ρ = 1` at `t = -b`: `c b β / q = b c γ / s` forces `β s = γ q`. -/
theorem rho_one_forces_split (b c q s β γ : ℕ) (hb : 0 < b) (hc : 0 < c) (hq : 0 < q) (hs : 0 < s)
    (h : (c * b * β / q : ℚ) = b * c * γ / s) : β * s = γ * q := by
  have hq' : (q : ℚ) ≠ 0 := by exact_mod_cast hq.ne'
  have hs' : (s : ℚ) ≠ 0 := by exact_mod_cast hs.ne'
  have hbc : (b * c : ℚ) ≠ 0 := by positivity
  rw [div_eq_div_iff hq' hs'] at h
  have : (b * c : ℚ) * (β * s) = (b * c) * (γ * q) := by linear_combination h
  have := mul_left_cancel₀ hbc this
  exact_mod_cast this

/-- On `Λ` (`A x_p + b m x_q - c m x_s = 0`), `W = -b A x_p + a b m x_q = c b m (x_q - x_s)`. -/
theorem W_on_Lambda (a b c m A xp xq xs : ℤ) (hsum : a + b = c)
    (hlin : A * xp + b * m * xq - c * m * xs = 0) :
    -b * A * xp + a * (b * m) * xq = c * b * m * (xq - xs) := by
  subst hsum; linear_combination (-b) * hlin

/-- Dominance `A ≥ (b + c) m` with `A p = a α` forces `α > p m`. -/
theorem dominance_forces (a b c m p α A : ℤ) (ha : 0 < a) (hb : 0 < b) (hm : 0 < m) (hp : 0 < p)
    (hsum : a + b = c) (hA : A * p = a * α) (hdom : (b + c) * m ≤ A) : p * m < α := by
  subst hsum
  have h1 : (b + (a + b)) * m * p ≤ A * p := Int.mul_le_mul_of_nonneg_right hdom hp.le
  have hbmp : 0 < b * m * p := by positivity
  have e : (b + (a + b)) * m * p = a * (m * p) + 2 * (b * m * p) := by ring
  have h2 : a * (m * p) < (b + (a + b)) * m * p := by rw [e]; linarith
  have h3 : a * (p * m) < a * α := by nlinarith
  exact lt_of_mul_lt_mul_left h3 ha.le

/-- On `Λ₀` (`lin · x = 0`, `W = 0`): `x_q = x_s` and `α x_p = p m x_q`. -/
theorem Lambda0_coords (p α m b c xp xq xs : ℤ) (hα : 1 ≤ α) (hp : p ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0)
    (hm : m ≠ 0) (hsum : p ^ α.toNat + b = c)
    (hlin : (α * p ^ (α.toNat - 1)) * xp + b * m * xq - c * m * xs = 0)
    (hW : -b * (α * p ^ (α.toNat - 1)) * xp + p ^ α.toNat * (b * m) * xq = 0) :
    xq = xs ∧ α * xp = p * m * xq := by
  have hW' := W_on_Lambda _ b c m _ xp xq xs hsum hlin
  rw [hW] at hW'
  have hqs : xq = xs := by
    have : c * b * m ≠ 0 := mul_ne_zero (mul_ne_zero hc hb) hm
    have := (mul_eq_zero.mp hW'.symm).resolve_left this
    linarith
  refine ⟨hqs, ?_⟩
  subst hqs
  have ea : p ^ α.toNat = p ^ (α.toNat - 1) * p := by
    rw [← pow_succ]; congr 1; omega
  have hpow : p ^ (α.toNat - 1) ≠ 0 := pow_ne_zero _ hp
  have : p ^ (α.toNat - 1) * (α * xp) = p ^ (α.toNat - 1) * (p * m * xq) := by
    rw [← hsum, ea] at hlin; linear_combination hlin
  exact mul_left_cancel₀ hpow this

/-- Integer solutions of `α x = P y` (`α, P > 0`) are the multiples of `(P/g, α/g)`, `g = gcd(α, P)`. -/
theorem Lambda0_classify (α P x y : ℤ) (hα : 0 < α) (h : α * x = P * y) :
    ∃ k : ℤ, x = k * (P / Int.gcd α P) ∧ y = k * (α / Int.gcd α P) := by
  set g : ℤ := ((Int.gcd α P : ℕ) : ℤ) with hg
  have hg0 : 0 < g := by
    rw [hg]; exact_mod_cast Int.gcd_pos_of_ne_zero_left P hα.ne'
  obtain ⟨α', hα'⟩ : g ∣ α := Int.gcd_dvd_left α P
  obtain ⟨P', hP'⟩ : g ∣ P := Int.gcd_dvd_right α P
  have hcop : IsCoprime (α / g) (P / g) :=
    Int.isCoprime_iff_gcd_eq_one.mpr (Int.gcd_div_gcd_div_gcd (Int.gcd_pos_of_ne_zero_left P hα.ne'))
  have eα : α / g = α' := by rw [hα']; exact Int.mul_ediv_cancel_left _ hg0.ne'
  have eP : P / g = P' := by rw [hP']; exact Int.mul_ediv_cancel_left _ hg0.ne'
  rw [eα, eP] at hcop ⊢
  have h' : α' * x = P' * y := by
    have : g * (α' * x) = g * (P' * y) := by rw [hα', hP'] at h; linear_combination h
    exact mul_left_cancel₀ hg0.ne' this
  -- `α' ∣ P' y`, coprime, so `α' ∣ y`
  have hdy : α' ∣ y := hcop.dvd_of_dvd_mul_left ⟨x, by linarith⟩
  obtain ⟨k, rfl⟩ := hdy
  refine ⟨k, ?_, by ring⟩
  have hα'0 : α' ≠ 0 := by rintro rfl; simp at hα'; omega
  have : α' * x = α' * (k * P') := by rw [h']; ring
  exact mul_left_cancel₀ hα'0 this

/-- `‖v₀‖ = max(P/g, α/g) = α/g ≤ α` when `P < α`; and `‖v₀‖ = 1` when `P = α`. -/
theorem v0_norm_le (α P : ℤ) (hα : 0 < α) (hPα : P ≤ α) :
    max (P / Int.gcd α P) (α / Int.gcd α P) = α / Int.gcd α P ∧ α / Int.gcd α P ≤ α := by
  have hg0 : (0 : ℤ) < Int.gcd α P := by exact_mod_cast Int.gcd_pos_of_ne_zero_left P hα.ne'
  refine ⟨max_eq_right (Int.ediv_le_ediv hg0 hPα), Int.ediv_le_self _ hα.le⟩

theorem v0_norm_one (α : ℤ) (hα : 0 < α) : α / Int.gcd α α = 1 := by
  rw [Int.gcd_self, Int.natAbs_of_nonneg hα.le]; exact Int.ediv_self hα.ne'

/-- `L₁ ≤ 2 c b m`: on the real span, `‖x‖∞ ≤ 1` gives `c b m (x_q - x_s) ≤ 2 c b m`. -/
theorem L1_le (cbm xq xs : ℝ) (h : 0 ≤ cbm) (hq : |xq| ≤ 1) (hs : |xs| ≤ 1) :
    cbm * (xq - xs) ≤ 2 * cbm := by
  have := (abs_le.mp hq).2; have := (abs_le.mp hs).1; nlinarith

/-- `L₁ = 2 c b m` is attained at `(-(b + c) m / A, 1, -1)`, which lies in `K` by dominance. -/
theorem L1_attained (A b c m : ℝ) (hA : 0 < A) (hbcm : 0 ≤ (b + c) * m) (hdom : (b + c) * m ≤ A) :
    A * (-((b + c) * m) / A) + b * m * 1 - c * m * (-1) = 0 ∧
    |(-((b + c) * m) / A)| ≤ 1 ∧ c * b * m * (1 - (-1)) = 2 * (c * b * m) := by
  refine ⟨by field_simp; ring, ?_, by ring⟩
  rw [abs_div, abs_neg, abs_of_nonneg hbcm, abs_of_pos hA, div_le_one hA]
  exact hdom

/-- `L* = Δ / L₁ = (c b m δ) / (2 c b m) = δ / 2`. -/
theorem Lstar_eq (cbm δ : ℝ) (h : cbm ≠ 0) : (cbm * δ) / (2 * cbm) = δ / 2 := by
  field_simp

/-- Lemma V gives `p^(α-1) ∣ W = c b m d`; with `p ∤ c b`, `p^(α - 1 - v_p(m)) ∣ d`. -/
theorem delta_dvd (p α m : ℕ) (hp : p.Prime) (hm : m ≠ 0) (cb d : ℤ)
    (hcop : IsCoprime (p : ℤ) cb) (h : (p : ℤ) ^ (α - 1) ∣ cb * m * d) :
    (p : ℤ) ^ (α - 1 - multiplicity p m) ∣ d := by
  have h1 : (p : ℤ) ^ (α - 1) ∣ m * d := by
    have hc : IsCoprime ((p : ℤ) ^ (α - 1)) cb := hcop.pow_left
    rw [mul_assoc] at h
    exact hc.dvd_of_dvd_mul_left h
  have hfin : FiniteMultiplicity p m := Nat.finiteMultiplicity_iff.mpr ⟨hp.ne_one, Nat.pos_of_ne_zero hm⟩
  obtain ⟨m', hm', hndvd⟩ := hfin.exists_eq_pow_mul_and_not_dvd
  set v := multiplicity p m
  rcases le_or_gt v (α - 1) with hle | hgt
  · have e : α - 1 = v + (α - 1 - v) := by omega
    rw [e, hm', pow_add] at h1
    push_cast at h1
    rw [mul_assoc] at h1
    have hpv : ((p : ℤ) ^ v) ≠ 0 := pow_ne_zero _ (by exact_mod_cast hp.ne_zero)
    have h2 : (p : ℤ) ^ (α - 1 - v) ∣ (m' : ℤ) * d := (mul_dvd_mul_iff_left hpv).mp h1
    have hcop' : IsCoprime ((p : ℤ) ^ (α - 1 - v)) (m' : ℤ) := by
      apply IsCoprime.pow_left
      rw [Nat.isCoprime_iff_coprime]
      exact (Nat.Prime.coprime_iff_not_dvd hp).mpr hndvd
    exact hcop'.dvd_of_dvd_mul_left h2
  · have : α - 1 - v = 0 := by omega
    rw [this, pow_zero]; exact one_dvd d

/-! ## Theorem S -/

/-- In case (ii), `M ≤ L* + v/2`. If also `M = (3/2) max(L*, v)`, then `L* = v` and
`M = L* + v/2`. -/
theorem equality_forces (M L v : ℝ) (hle : M ≤ L + v / 2)
    (heq : M = 3 / 2 * max L v) : L = v ∧ M = L + v / 2 := by
  rcases lt_trichotomy L v with h | h | h
  · rw [max_eq_right h.le] at heq; linarith
  · subst h; rw [max_self] at heq; exact ⟨rfl, by linarith⟩
  · rw [max_eq_left h.le] at heq; linarith

/-- `M ≤ L* + v/2 ≤ (3/2) max(L*, v)`. -/
theorem three_halves (M L v : ℝ) (hle : M ≤ L + v / 2) : M ≤ 3 / 2 * max L v := by
  have := le_max_left L v; have := le_max_right L v; linarith

/-- Family (1): `v = 1`, so equality would need `M = 3/2`, impossible for an integer `M`. -/
theorem theoremS_family1 (M : ℤ) (L : ℝ) (hL : L = 1) (hM : (M : ℝ) = L + 1 / 2) : False := by
  rw [hL] at hM
  have h1 : (M : ℝ) < 2 := by linarith
  have h2 : (1 : ℝ) < M := by linarith
  have h1' : M < 2 := by exact_mod_cast h1
  have h2' : 1 < M := by exact_mod_cast h2
  omega

/-- Theorem S, family (2), `i₀ = p`: the arithmetic chain. Here `δ > 0` with
`p^(α - 1 - v_p(m)) ∣ δ` (from `delta_dvd`), `L* = δ / 2`, `v = ‖v₀‖ ≤ α` and `p m < α`
(Lemma R). Equality `L* = v` is impossible. -/
theorem theoremS_family2_p (p q s m α δ v : ℕ) (hp : p.Prime) (hq : q.Prime) (hs : s.Prime)
    (hqp : q ≠ p) (hsp : s ≠ p) (hqs : q ≠ s) (hm : 1 ≤ m) (hα : p * m < α)
    (hsum : p ^ α + q ^ (q * m) = s ^ (s * m))
    (hδ : 0 < δ) (hdvd : p ^ (α - 1 - multiplicity p m) ∣ δ)
    (hLv : (δ : ℚ) / 2 = v) (hv : v ≤ α) : False := by
  have hδv : δ = 2 * v := by
    have : (δ : ℚ) = 2 * v := by linarith
    exact_mod_cast this
  have hle : p ^ (α - 1 - multiplicity p m) ≤ 2 * α :=
    le_trans (Nat.le_of_dvd hδ hdvd) (by omega)
  obtain ⟨rfl, hcases⟩ := TheoremS.exhaustion p m α hp hm hα hle
  have hq3 : 3 ≤ q := by have := hq.two_le; omega
  have hs3 : 3 ≤ s := by have := hs.two_le; omega
  apply TheoremS.gap_sub q s m hq3 hs3 hqs hm
  have hz : ((s : ℤ) ^ (s * m) - (q : ℤ) ^ (q * m)) = (2 : ℤ) ^ α := by
    have : ((2 ^ α + q ^ (q * m) : ℕ) : ℤ) = ((s ^ (s * m) : ℕ) : ℤ) := by rw [hsum]
    push_cast at this; linarith
  rw [hz]
  rcases hcases with ⟨rfl, -⟩ | ⟨rfl, -⟩ | ⟨rfl, -⟩ <;> simp

/-- Theorem S, family (2), `i₀ = s` with `γ > s m`: the arithmetic chain. Here `α = p m`,
`β = q m` (Lemma R), `δ' > 0` with `s^(γ - 1 - v_s(m)) ∣ δ'`, `L* = δ'/2`, `v ≤ γ`. -/
theorem theoremS_family2_s (p q s m γ δ v : ℕ) (hp : p.Prime) (hq : q.Prime) (hs : s.Prime)
    (hps : p ≠ s) (hqs : q ≠ s) (hm : 1 ≤ m) (hγ : s * m < γ)
    (hsum : p ^ (p * m) + q ^ (q * m) = s ^ γ)
    (hδ : 0 < δ) (hdvd : s ^ (γ - 1 - multiplicity s m) ∣ δ)
    (hLv : (δ : ℚ) / 2 = v) (hv : v ≤ γ) : False := by
  have hδv : δ = 2 * v := by
    have : (δ : ℚ) = 2 * v := by linarith
    exact_mod_cast this
  have hle : s ^ (γ - 1 - multiplicity s m) ≤ 2 * γ :=
    le_trans (Nat.le_of_dvd hδ hdvd) (by omega)
  obtain ⟨rfl, hcases⟩ := TheoremS.exhaustion s m γ hs hm hγ hle
  have hp3 : 3 ≤ p := by have := hp.two_le; omega
  have hq3 : 3 ≤ q := by have := hq.two_le; omega
  apply TheoremS.gap_add p q m hp3 hq3 hm
  rw [hsum]
  rcases hcases with ⟨rfl, -⟩ | ⟨rfl, -⟩ | ⟨rfl, -⟩ <;> simp

end R106.ThreePrimes
