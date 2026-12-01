import Mathlib

/-!
# §3.1, §3.2, §10.1 (weak direction), and the elementary steps of Theorems A, A′, B and
# Proposition Q (R10.6 theory)

* `W_eq_residual` (§3.1): on `Λ`, `W(x) = ∑ r_p(t) x_p` with `r(t) = w - t lin`, for every real `t`.
* `L1_le_residual` (§3.1, weak LP duality): `‖x‖∞ ≤ N` on `Λ` gives `W(x) ≤ N ∑ |r_p(t)|`, so
  `L₁ ≤ min_t ∑ |r_p(t)|`. The reverse inequality (strong duality) is NOT formalised.
* `sum_abs_residual`, `breakpoint_values`, `S_mul` (§3.1): the closed form of `∑ |r_p(t)|`
  and its values at `t = -b, 0, a`.
* `deviation_identity`, `deviation_nonneg`, `layer_bound` (§3.2 and consequence (a)).
* `lemmaD_weak` (§10.1, weak direction): `y_j ≤ m ‖f‖₁ - f · p'` and `y_j ≥ -m ‖f‖₁ - f · p'`.
* `segment_contains_coset_point`, `theoremA'_core` (Theorem A′, the one-dimensional step):
  a closed segment at least as long as the spacing contains a point of the coset.
* `theoremA_ratio`, `theoremA'_ratio`: the ratio statements of Theorems A and A′.
* `propQ_ineq`, `propQ_branch`, `propQ_ratio`: the algebra of Proposition Q.
* `theoremB_algebra`: the final computation in the proof of Theorem B.

The geometric inputs (Minkowski's second theorem, Lemmas 1 and 2, the section lengths of `K`,
Lemma E) are not formalised; each theorem here states the step it covers as hypotheses.
-/

namespace R106.Dual

open Finset

variable {ι : Type*} [Fintype ι]

/-! ## §3.1 -/

/-- On `Λ` (`lin · x = 0`), `W(x) = ∑ r_p(t) x_p` with `r(t) = w - t lin`. -/
theorem W_eq_residual (w lin x : ι → ℝ) (t : ℝ) (h : ∑ i, lin i * x i = 0) :
    ∑ i, w i * x i = ∑ i, (w i - t * lin i) * x i := by
  have e : ∑ i, (w i - t * lin i) * x i = ∑ i, w i * x i - t * ∑ i, lin i * x i := by
    rw [mul_sum, ← sum_sub_distrib]
    exact sum_congr rfl fun i _ => by ring
  rw [e, h]; ring

/-- Weak duality: on `Λ`, `‖x‖∞ ≤ N` gives `W(x) ≤ N ∑ |r_p(t)|` for every `t`. -/
theorem L1_le_residual (w lin x : ι → ℝ) (t N : ℝ) (h : ∑ i, lin i * x i = 0)
    (hx : ∀ i, |x i| ≤ N) : ∑ i, w i * x i ≤ N * ∑ i, |w i - t * lin i| := by
  rw [W_eq_residual w lin x t h, mul_sum]
  apply sum_le_sum
  intro i _
  calc (w i - t * lin i) * x i ≤ |(w i - t * lin i) * x i| := le_abs_self _
    _ = |w i - t * lin i| * |x i| := abs_mul _ _
    _ ≤ |w i - t * lin i| * N := mul_le_mul_of_nonneg_left (hx i) (abs_nonneg _)
    _ = N * |w i - t * lin i| := mul_comm _ _

/-- The closed form `∑ |r_p(t)| = |b + t| T_a + |a - t| T_b + |t| T_c`, where the primes split
into those of `a`, `b`, `c` and `r_p(t) = -(b+t) c_p(a)`, `(a-t) c_p(b)`, `t c_p(c)` with all
`c_p ≥ 0`, and `T_n = ∑_{p ∣ n} c_p(n)`. -/
theorem sum_abs_residual {κ : Type*} (A B C : Finset κ) (cp : κ → ℝ) (hcp : ∀ i, 0 ≤ cp i)
    (a b t : ℝ) :
    ∑ i ∈ A, |-(b + t) * cp i| + ∑ i ∈ B, |(a - t) * cp i| + ∑ i ∈ C, |t * cp i| =
      |b + t| * ∑ i ∈ A, cp i + |a - t| * ∑ i ∈ B, cp i + |t| * ∑ i ∈ C, cp i := by
  simp only [abs_mul, abs_neg, abs_of_nonneg (hcp _), mul_sum]

/-- The values at the breakpoints, with `T_n = n S(n)` and `S(bc) = S(b) + S(c)` etc.:
`F(-b) = ab (c/a) S(bc)`, `F(0) = ab S(ab)`, `F(a) = ab (c/b) S(ac)`. -/
theorem breakpoint_values (a b c Sa Sb Sc : ℝ) (ha : 0 < a) (hb : 0 < b) (hc : c = a + b) :
    let F := fun t : ℝ => |b + t| * (a * Sa) + |a - t| * (b * Sb) + |t| * (c * Sc)
    F (-b) = a * b * (c / a * (Sb + Sc)) ∧ F 0 = a * b * (Sa + Sb) ∧
      F a = a * b * (c / b * (Sa + Sc)) := by
  intro F
  simp only [F]
  refine ⟨?_, ?_, ?_⟩
  · rw [show b + -b = (0 : ℝ) by ring, abs_zero, show a - -b = c by rw [hc]; ring,
      abs_neg, abs_of_pos hb, abs_of_pos (show 0 < c by rw [hc]; linarith)]
    field_simp; ring
  · rw [add_zero, sub_zero, abs_zero, abs_of_pos hb, abs_of_pos ha]; ring
  · rw [show b + a = c by rw [hc]; ring, sub_self, abs_zero, abs_of_pos ha,
      abs_of_pos (show 0 < c by rw [hc]; linarith)]
    field_simp; ring

/-- `S(n) = ∑_{p ∣ n} v_p(n) / p`. -/
def S (n : ℕ) : ℚ := ∑ p ∈ n.primeFactors, (n.factorization p : ℚ) / p

/-- `S` is additive on coprime arguments, e.g. `S(bc) = S(b) + S(c)`. -/
theorem S_mul {m n : ℕ} (h : Nat.Coprime m n) : S (m * n) = S m + S n := by
  unfold S
  rw [Nat.Coprime.primeFactors_mul h, sum_union h.disjoint_primeFactors]
  congr 1
  · refine sum_congr rfl fun p hp => ?_
    rw [Nat.factorization_mul_apply_of_coprime h]
    have : n.factorization p = 0 := by
      apply Nat.factorization_eq_zero_of_not_dvd
      intro hpn
      exact (Nat.Prime.coprime_iff_not_dvd (Nat.prime_of_mem_primeFactors hp)).mp
        (Nat.Coprime.coprime_dvd_left (Nat.dvd_of_mem_primeFactors hp) h) hpn
    rw [this, add_zero]
  · refine sum_congr rfl fun p hp => ?_
    rw [Nat.factorization_mul_apply_of_coprime h]
    have : m.factorization p = 0 := by
      apply Nat.factorization_eq_zero_of_not_dvd
      intro hpm
      exact (Nat.Prime.coprime_iff_not_dvd (Nat.prime_of_mem_primeFactors hp)).mp
        (Nat.Coprime.coprime_dvd_left (Nat.dvd_of_mem_primeFactors hp) h.symm) hpm
    rw [this, zero_add]

/-! ## §3.2 -/

/-- The deviation identity `(*)`: with `d_p = N - sign(r_p) x_p`,
`∑ |r_p| d_p = N ∑ |r_p| - ∑ r_p x_p`. (Terms with `r_p = 0` contribute nothing, so this is the
paper's sum over `r_p ≠ 0`.) -/
theorem deviation_identity (r x : ι → ℝ) (N : ℝ) :
    ∑ i, |r i| * (N - (SignType.sign (r i) : ℝ) * x i) = N * ∑ i, |r i| - ∑ i, r i * x i := by
  rw [mul_sum, ← sum_sub_distrib]
  refine sum_congr rfl fun i _ => ?_
  have := abs_mul_sign (r i)
  calc |r i| * (N - (SignType.sign (r i) : ℝ) * x i)
      = N * |r i| - (|r i| * (SignType.sign (r i) : ℝ)) * x i := by ring
    _ = N * |r i| - r i * x i := by rw [this]

/-- `d_p ∈ [0, 2N]` when `|x_p| ≤ N`. -/
theorem deviation_nonneg (r x N : ℝ) (hx : |x| ≤ N) :
    0 ≤ N - (SignType.sign r : ℝ) * x ∧ N - (SignType.sign r : ℝ) * x ≤ 2 * N := by
  have h1 := (abs_le.mp hx).1; have h2 := (abs_le.mp hx).2
  rcases lt_trichotomy r 0 with h | h | h
  · rw [sign_neg h, SignType.coe_neg_one]; constructor <;> linarith
  · rw [h, sign_zero, SignType.coe_zero]; constructor <;> linarith
  · rw [sign_pos h, SignType.coe_one]; constructor <;> linarith

/-- Consequence (a): if `‖x‖∞ ≤ N` and `W(x) = ∑ r_p x_p = k Δ` with `L₁ = ∑ |r_p|`, then
`k Δ ≤ N L₁`, i.e. `k ≤ N / L*` with `L* = Δ / L₁`. -/
theorem layer_bound (r x : ι → ℝ) (N k Δ : ℝ) (hx : ∀ i, |x i| ≤ N)
    (hW : ∑ i, r i * x i = k * Δ) (hΔ : 0 < Δ) :
    k ≤ N / (Δ / ∑ i, |r i|) := by
  have hdev := deviation_identity r x N
  have hnn : 0 ≤ ∑ i, |r i| * (N - (SignType.sign (r i) : ℝ) * x i) :=
    sum_nonneg fun i _ => mul_nonneg (abs_nonneg _) (deviation_nonneg (r i) (x i) N (hx i)).1
  rw [div_div_eq_mul_div, le_div_iff₀ hΔ]
  linarith

/-! ## §10.1, weak direction -/

/-- Lemma D, weak direction. If `f · b_i = 0` for `i ≠ j`, `f · b_j = 1`, and
`x = p' + ∑ y_i b_i` has `‖x‖∞ ≤ m`, then `-m ‖f‖₁ - f · p' ≤ y_j ≤ m ‖f‖₁ - f · p'`. -/
theorem lemmaD_weak {κ : Type*} [Fintype κ] [DecidableEq κ] (f p' : ι → ℝ) (b : κ → ι → ℝ)
    (y : κ → ℝ) (j : κ) (m : ℝ)
    (hf0 : ∀ i, i ≠ j → ∑ t, f t * b i t = 0) (hf1 : ∑ t, f t * b j t = 1)
    (hm : ∀ t, |p' t + ∑ i, y i * b i t| ≤ m) :
    y j ≤ m * ∑ t, |f t| - ∑ t, f t * p' t ∧ -m * ∑ t, |f t| - ∑ t, f t * p' t ≤ y j := by
  set x : ι → ℝ := fun t => p' t + ∑ i, y i * b i t with hx
  have hfx : ∑ t, f t * x t = ∑ t, f t * p' t + y j := by
    have e1 : ∑ t, f t * x t = ∑ t, f t * p' t + ∑ i, y i * ∑ t, f t * b i t := by
      simp only [hx, mul_add, sum_add_distrib, mul_sum]
      congr 1
      rw [sum_comm]
      exact sum_congr rfl fun i _ => sum_congr rfl fun t _ => by ring
    rw [e1, sum_eq_single j (fun i _ hi => by rw [hf0 i hi, mul_zero]) (by simp), hf1, mul_one]
  have hbound : |∑ t, f t * x t| ≤ m * ∑ t, |f t| := by
    calc |∑ t, f t * x t| ≤ ∑ t, |f t * x t| := abs_sum_le_sum_abs _ _
      _ = ∑ t, |f t| * |x t| := sum_congr rfl fun t _ => abs_mul _ _
      _ ≤ ∑ t, |f t| * m := sum_le_sum fun t _ => mul_le_mul_of_nonneg_left (hm t) (abs_nonneg _)
      _ = m * ∑ t, |f t| := by rw [mul_sum]; exact sum_congr rfl fun t _ => mul_comm _ _
  rw [hfx] at hbound
  have := abs_le.mp hbound
  constructor <;> linarith [this.1, this.2]

/-! ## Theorems A, A′ and Proposition Q: the elementary steps -/

/-- A closed segment `[lo, hi]` at least as long as the spacing `d > 0` contains a point of every
coset `u + d ℤ`. -/
theorem segment_contains_coset_point (lo hi d u : ℝ) (hd : 0 < d) (hlen : d ≤ hi - lo) :
    ∃ j : ℤ, lo ≤ u + j * d ∧ u + j * d ≤ hi := by
  refine ⟨⌈(lo - u) / d⌉, ?_, ?_⟩
  · have := Int.le_ceil ((lo - u) / d)
    rw [div_le_iff₀ hd] at this
    linarith
  · have := Int.ceil_lt_add_one ((lo - u) / d)
    have h2 : (⌈(lo - u) / d⌉ : ℝ) * d < ((lo - u) / d + 1) * d := mul_lt_mul_of_pos_right this hd
    rw [add_mul, div_mul_cancel₀ _ hd.ne'] at h2
    linarith

/-- Theorem A′, the one-dimensional step: at `t = L* + ‖v₀‖/2` the section of the triangle
`conv(te, -te, t z*)` by `{W = Δ}` is the segment of half-length `t - L* = ‖v₀‖/2` (in units of
`‖e‖`) about `L* z*`, and the lattice points on that line are a coset `u + ‖v₀‖ ℤ`. So the
section contains a lattice point. -/
theorem theoremA'_core (L v u : ℝ) (hv : 0 < v) :
    let t := L + v / 2
    ∃ j : ℤ, -(t - L) ≤ u + j * v ∧ u + j * v ≤ t - L := by
  intro t
  apply segment_contains_coset_point _ _ v u hv
  simp only [t]; linarith

/-- The section of `conv(te, -te, t z*)` at relative height `s = L*/t` has half-length
`t (1 - s) = t - L*`. -/
theorem section_halflength (t L : ℝ) (ht : t ≠ 0) : t * (1 - L / t) = t - L := by
  field_simp

/-- Theorem A, ratio: in case (i) `M = λ₁`; in case (ii) `L* ≤ M ≤ 2 L*`. With `M ≥ L*` and
`M ≥ λ₁` in both cases, `max(L*, λ₁) ≤ M ≤ 2 max(L*, λ₁)`. -/
theorem theoremA_ratio (M L l : ℝ) (hL : 0 ≤ L) (hML : L ≤ M) (hMl : l ≤ M)
    (hcase : M = l ∨ M ≤ 2 * L) : max L l ≤ M ∧ M ≤ 2 * max L l := by
  refine ⟨max_le hML hMl, ?_⟩
  have := le_max_left L l; have := le_max_right L l
  rcases hcase with h | h <;> linarith

/-- Theorem A′, ratio: in case (i) `M = λ₁`; in case (ii) `‖v₀‖ = λ₁` and `M ≤ L* + ‖v₀‖/2`.
Either way `M ≤ (3/2) max(L*, λ₁)`. -/
theorem theoremA'_ratio (M L l : ℝ) (hL : 0 ≤ L)
    (hcase : M = l ∨ M ≤ L + l / 2) : M ≤ 3 / 2 * max L l := by
  have := le_max_left L l; have := le_max_right L l
  rcases hcase with h | h <;> linarith

/-- Proposition Q: `(1 + 3ρ)(1 - ρ) ≤ (1 + ρ)²`. -/
theorem propQ_ineq (ρ : ℝ) : (1 + 3 * ρ) * (1 - ρ) ≤ (1 + ρ) ^ 2 := by
  nlinarith [sq_nonneg ρ]

/-- Proposition Q, the main step. With `0 < ρ ≤ 1`, `s₀ = (1-ρ)/(1+ρ)`,
`t₁ = L* + ‖v₀‖ ρ/(1+ρ)`, and `0 < ‖v₀‖ < 2 L*` (case (ii)):
`L*/t₁ > s₀` (so `t₁` is on the linear branch), and there
`t₁ · l(L*/t₁) = t₁ · 2(1 - L*/t₁)/(1 - s₀) = ‖v₀‖`. -/
theorem propQ_branch (L v ρ : ℝ) (hρ : 0 < ρ) (hρ1 : ρ ≤ 1) (hL : 0 < L) (hv0 : 0 < v)
    (hv : v < 2 * L) :
    let s₀ := (1 - ρ) / (1 + ρ)
    let t₁ := L + v * ρ / (1 + ρ)
    s₀ < L / t₁ ∧ t₁ * (2 * (1 - L / t₁) / (1 - s₀)) = v := by
  intro s₀ t₁
  have h1ρ : 0 < 1 + ρ := by linarith
  have ht : 0 < t₁ := by simp only [t₁]; positivity
  constructor
  · simp only [s₀]
    rw [div_lt_div_iff₀ h1ρ ht]
    simp only [t₁]
    rw [mul_add, mul_div_assoc']
    have key : (1 - ρ) * (L * (1 + ρ) + v * ρ) < L * (1 + ρ) ^ 2 := by
      rcases eq_or_lt_of_le hρ1 with h | h
      · subst h; nlinarith
      · have h1 : 0 < 1 - ρ := by linarith
        have h2 : (1 - ρ) * (v * ρ) < (1 - ρ) * (2 * L * ρ) := by
          apply mul_lt_mul_of_pos_left _ h1; nlinarith
        nlinarith [propQ_ineq ρ]
    have e : (1 - ρ) * (L + v * ρ / (1 + ρ)) * (1 + ρ) = (1 - ρ) * (L * (1 + ρ) + v * ρ) := by
      field_simp
    calc (1 - ρ) * L + (1 - ρ) * (v * ρ) / (1 + ρ) = (1 - ρ) * (L + v * ρ / (1 + ρ)) := by ring
      _ < L * (1 + ρ) := by
        rw [← mul_lt_mul_iff_of_pos_right h1ρ, e]; nlinarith
  · simp only [s₀, t₁]
    have hρ0 : ρ ≠ 0 := hρ.ne'
    have e : (1 : ℝ) - (1 - ρ) / (1 + ρ) = 2 * ρ / (1 + ρ) := by field_simp; ring
    rw [e]
    field_simp
    ring

/-- Proposition Q, ratio form: `M ≤ L* + ‖v₀‖ ρ/(1+ρ)` with `‖v₀‖ = λ₁` gives
`M ≤ (1 + ρ/(1+ρ)) max(L*, λ₁)`. -/
theorem propQ_ratio (M L l ρ : ℝ) (hρ : 0 ≤ ρ) (hM : M ≤ L + l * (ρ / (1 + ρ))) :
    M ≤ (1 + ρ / (1 + ρ)) * max L l := by
  have h0 : 0 ≤ ρ / (1 + ρ) := by positivity
  have := le_max_left L l; have := le_max_right L l
  have : l * (ρ / (1 + ρ)) ≤ max L l * (ρ / (1 + ρ)) := mul_le_mul_of_nonneg_right ‹_› h0
  nlinarith

/-! ## Theorem B: the final computation -/

/-- The last display in the proof of Theorem B:
`2ⁿ det Λ₀ (Δ/‖g‖) (n-1)! vol K₀ / ((2/n) h vol K₀ · 2ⁿ⁻¹ det Λ₀) = n! Δ / (h ‖g‖) = n! L*`
when `h ‖g‖ = L₁` and `L* = Δ / L₁`. -/
theorem theoremB_algebra (n : ℕ) (hn : 1 ≤ n) (det0 Δ g h V L1 : ℝ) (hdet : det0 ≠ 0)
    (hg : g ≠ 0) (hh : h ≠ 0) (hV : V ≠ 0) (hL1 : h * g = L1) :
    (2 : ℝ) ^ n * det0 * (Δ / g) * ((n - 1).factorial : ℝ) * V /
        ((2 / n) * h * V * ((2 : ℝ) ^ (n - 1) * det0)) = (n.factorial : ℝ) * (Δ / L1) := by
  have hn0 : (n : ℝ) ≠ 0 := by exact_mod_cast (show n ≠ 0 by omega)
  have hfac : (n.factorial : ℝ) = n * ((n - 1).factorial : ℝ) := by
    obtain ⟨k, rfl⟩ : ∃ k, n = k + 1 := ⟨n - 1, by omega⟩
    simp [Nat.factorial_succ]
  have h2 : (2 : ℝ) ^ n = 2 * 2 ^ (n - 1) := by
    obtain ⟨k, rfl⟩ : ∃ k, n = k + 1 := ⟨n - 1, by omega⟩
    simp [pow_succ]; ring
  rw [hfac, h2, ← hL1]
  field_simp

end R106.Dual
