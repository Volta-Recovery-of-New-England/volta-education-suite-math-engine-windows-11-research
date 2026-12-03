import Mathlib

/-!
# Theorem S, arithmetic steps (R10.6 theory, §5)

These are the number-theoretic steps of the proof of Theorem S, family (2).
They are NOT the whole of Theorem S: the reduction to these steps uses
Theorem A′, Lemma E and Lemma R (planar geometry), and the identity `L* = δ/2`,
none of which is formalised here.

* `exponent_split` (Lemma R, ρ = 1 step): `β s = γ q` with `q, s` distinct primes forces
  `β = q m`, `γ = s m`.
* `exhaustion` (step (i)): `p^(α - 1 - v_p(m)) ≤ 2α` (with `v_p(m) = multiplicity p m`) with `p` prime, `m ≥ 1`, `α > p m`
  forces `p = 2` and `(α, m) ∈ {(3,1), (4,1), (5,2)}`.
* `gap_sub` (step (ii), case `i₀ = p`): `s^(s m) - q^(q m) ∉ {8, 16, 32}` for distinct
  `q, s ≥ 3` and `m ≥ 1`. (Lean proves `|s^(sm) - q^(qm)| > 32`, which is what the proof needs;
  the paper's sharper "at least 3098" is not formalised.)
* `gap_add` (step (iii), case `i₀ = s`): `p^(p m) + q^(q m) ∉ {8, 16, 32}` for `p, q ≥ 3`.
-/

namespace R106.TheoremS

/-- Lemma R, `ρ = 1` step: from `β s = γ q` with distinct primes `q, s`, `β = q m` and `γ = s m`. -/
theorem exponent_split (q s β γ : ℕ) (hq : q.Prime) (hs : s.Prime) (hqs : q ≠ s)
    (h : β * s = γ * q) : ∃ m, β = q * m ∧ γ = s * m := by
  have hcop : Nat.Coprime q s := (Nat.coprime_primes hq hs).mpr hqs
  have hqβ : q ∣ β := by
    have : q ∣ β * s := ⟨γ, by rw [h]; ring⟩
    exact (Nat.Coprime.dvd_mul_right hcop).mp this
  obtain ⟨m, rfl⟩ := hqβ
  refine ⟨m, rfl, ?_⟩
  have hq0 : 0 < q := hq.pos
  have : q * (s * m) = q * γ := by nlinarith [h]
  exact (Nat.eq_of_mul_eq_mul_left hq0 this).symm

lemma three_pow_ge (n : ℕ) (hn : 4 ≤ n) : 2 * n ^ 2 ≤ 3 ^ n := by
  induction n, hn using Nat.le_induction with
  | base => norm_num
  | succ k hk ih =>
    rw [pow_succ 3 k]
    nlinarith

lemma two_pow_ge (n : ℕ) (hn : 7 ≤ n) : 2 * n ^ 2 ≤ 2 ^ n := by
  induction n, hn using Nat.le_induction with
  | base => norm_num
  | succ k hk ih =>
    rw [pow_succ 2 k]
    nlinarith

/-- Step (i) of Theorem S, family (2), `i₀ = p`. -/
theorem exhaustion (p m α : ℕ) (hp : p.Prime) (hm : 1 ≤ m) (hα : p * m < α)
    (h : p ^ (α - 1 - multiplicity p m) ≤ 2 * α) :
    p = 2 ∧ ((α = 3 ∧ m = 1) ∨ (α = 4 ∧ m = 1) ∨ (α = 5 ∧ m = 2)) := by
  set v := multiplicity p m with hv
  have hp2 : 2 ≤ p := hp.two_le
  have hpv : p ^ v ≤ m := Nat.le_of_dvd (by omega) (pow_multiplicity_dvd p m)
  -- `v < α - 1`, so the subtraction does not truncate.
  have hv_lt : v + 1 < α := by
    have h1 : v < p ^ v := Nat.lt_pow_self (by omega)
    have h2 : 2 * m ≤ p * m := Nat.mul_le_mul_right m hp2
    omega
  have hsplit : p ^ (α - 1) = p ^ (α - 1 - v) * p ^ v := by
    rw [← pow_add]; congr 1; omega
  -- `p^α < 2 α²`
  have key : p ^ α < 2 * α ^ 2 := by
    have e : p ^ α = p * p ^ (α - 1) := by rw [← pow_succ']; congr 1; omega
    have h3 : p ^ (α - 1) ≤ 2 * α * m := by
      rw [hsplit]; exact Nat.mul_le_mul h hpv
    have h4 : p * (2 * α * m) < 2 * α ^ 2 := by
      have hα0 : 0 < α := by omega
      calc p * (2 * α * m) = 2 * α * (p * m) := by ring
        _ < 2 * α * α := Nat.mul_lt_mul_of_pos_left hα (by omega)
        _ = 2 * α ^ 2 := by ring
    calc p ^ α = p * p ^ (α - 1) := e
      _ ≤ p * (2 * α * m) := Nat.mul_le_mul_left p h3
      _ < 2 * α ^ 2 := h4
  rcases Nat.lt_or_ge p 3 with hp3 | hp3
  · -- p = 2
    have hp2' : p = 2 := by omega
    subst hp2'
    have hα6 : α ≤ 6 := by
      by_contra hc
      have := two_pow_ge α (by omega)
      omega
    have hm2 : m ≤ 2 := by omega
    refine ⟨rfl, ?_⟩
    have e1 : multiplicity 2 1 = 0 := multiplicity_eq_zero_of_not_dvd (by norm_num)
    have e2 : multiplicity 2 2 = 1 := Nat.multiplicity_self (by norm_num)
    rcases (show m = 1 ∨ m = 2 by omega) with rfl | rfl
    · have hv0 : v = 0 := by rw [hv]; exact e1
      rw [hv0] at h
      interval_cases α <;> first | omega | (norm_num at h)
    · have hv1 : v = 1 := by rw [hv]; exact e2
      rw [hv1] at h
      interval_cases α <;> first | omega | (norm_num at h)
  · -- p ≥ 3 is impossible
    exfalso
    have hα4 : 4 ≤ α := by
      have : 3 ≤ p * m := le_trans hp3 (Nat.le_mul_of_pos_right p hm)
      omega
    have h1 := three_pow_ge α hα4
    have h2 : 3 ^ α ≤ p ^ α := Nat.pow_le_pow_left hp3 α
    omega

/-- Step (ii) of Theorem S, family (2), `i₀ = p`: `s^(sm) - q^(qm) ∉ {8, 16, 32}`. -/
theorem gap_sub (q s m : ℕ) (hq : 3 ≤ q) (hs : 3 ≤ s) (hqs : q ≠ s) (hm : 1 ≤ m) :
    ((s : ℤ) ^ (s * m) - (q : ℤ) ^ (q * m)) ∉ ({8, 16, 32} : Set ℤ) := by
  -- the larger base gives a value more than 32 above the smaller one
  have big : ∀ x y : ℕ, 3 ≤ x → x < y → x ^ (x * m) + 33 ≤ y ^ (y * m) := by
    intro x y hx hxy
    have h27 : 27 ≤ x ^ (x * m) := by
      calc 27 = 3 ^ 3 := by norm_num
        _ ≤ x ^ 3 := Nat.pow_le_pow_left hx 3
        _ ≤ x ^ (x * m) := Nat.pow_le_pow_right (by omega) (by nlinarith)
    have h1 : (x + 1) ^ (x * m) ≥ x ^ (x * m) := Nat.pow_le_pow_left (by omega) _
    have h2 : (x + 1) ^ m ≥ x + 1 := by
      calc (x + 1) ^ m ≥ (x + 1) ^ 1 := Nat.pow_le_pow_right (by omega) hm
        _ = x + 1 := pow_one _
    have h3 : (x + 1) ^ ((x + 1) * m) = (x + 1) ^ (x * m) * (x + 1) ^ m := by
      rw [← pow_add]; congr 1; ring
    have h4 : (x + 1) ^ ((x + 1) * m) ≤ y ^ (y * m) := by
      calc (x + 1) ^ ((x + 1) * m) ≤ y ^ ((x + 1) * m) := Nat.pow_le_pow_left hxy _
        _ ≤ y ^ (y * m) := Nat.pow_le_pow_right (by omega) (Nat.mul_le_mul_right m hxy)
    have h5 : x ^ (x * m) * (x + 1) ≤ (x + 1) ^ ((x + 1) * m) := by
      rw [h3]; exact Nat.mul_le_mul h1 h2
    nlinarith
  intro hmem
  have hmem' : (s : ℤ) ^ (s * m) - (q : ℤ) ^ (q * m) = 8 ∨
      (s : ℤ) ^ (s * m) - (q : ℤ) ^ (q * m) = 16 ∨
      (s : ℤ) ^ (s * m) - (q : ℤ) ^ (q * m) = 32 := by simpa using hmem
  rcases Nat.lt_or_gt_of_ne hqs with hlt | hlt
  · have := big q s hq hlt
    have : ((q ^ (q * m) + 33 : ℕ) : ℤ) ≤ ((s ^ (s * m) : ℕ) : ℤ) := by exact_mod_cast this
    push_cast at this
    omega
  · have := big s q hs hlt
    have : ((s ^ (s * m) + 33 : ℕ) : ℤ) ≤ ((q ^ (q * m) : ℕ) : ℤ) := by exact_mod_cast this
    push_cast at this
    omega

/-- Step (iii) of Theorem S, family (2), `i₀ = s`: `a + b = p^(pm) + q^(qm) ∉ {8, 16, 32}`. -/
theorem gap_add (p q m : ℕ) (hp : 3 ≤ p) (hq : 3 ≤ q) (hm : 1 ≤ m) :
    p ^ (p * m) + q ^ (q * m) ∉ ({8, 16, 32} : Set ℕ) := by
  have h27 : ∀ x : ℕ, 3 ≤ x → 27 ≤ x ^ (x * m) := by
    intro x hx
    calc 27 = 3 ^ 3 := by norm_num
      _ ≤ x ^ 3 := Nat.pow_le_pow_left hx 3
      _ ≤ x ^ (x * m) := Nat.pow_le_pow_right (by omega) (by nlinarith)
  have := h27 p hp; have := h27 q hq
  intro hmem
  simp only [Set.mem_insert_iff, Set.mem_singleton_iff] at hmem
  omega

end R106.TheoremS
