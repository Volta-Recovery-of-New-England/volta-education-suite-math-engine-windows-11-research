import Mathlib
import R106.Rad

/-!
# Lemma P (R10.6 theory, §6), for any number of primes

A derivation is given by its values `x p` on primes; on `n ≠ 0` it is
`ψ(n) = ∑_{p ∣ n} c_p(n) x_p` with `c_p(n) = (n / p) · v_p(n)`.

**Lemma P.** Let `a + b = c` with `a, b` coprime and positive (so `a, b, c` are pairwise coprime),
let `x` satisfy `ψ(a) + ψ(b) = ψ(c)` (that is, `x ∈ Λ`) and `a ψ(b) = b ψ(a)` (that is, `W(x) = 0`,
so `x ∈ Λ₀`). If `P` is a prime dividing `n ∈ {a, b, c}` with `P ∤ v_P(n)`, then `P ∣ x_P`.

`lemmaP_distance` is the second sentence: a point of the span whose `P`-coordinate is `P/2`
is at distance at least `P/2`, in that coordinate, from every vector with `P ∣ x_P`.
-/

namespace R106.LemmaP

open Finset

/-- The derivation with values `x` on primes, evaluated at `n`: `∑_{p ∣ n} (n/p) v_p(n) x_p`. -/
def psi (x : ℕ → ℤ) (n : ℕ) : ℤ :=
  ∑ p ∈ n.primeFactors, ((n / p : ℕ) : ℤ) * (n.factorization p : ℤ) * x p

/-- `ψ(n) / n = ∑_{p ∣ n} v_p(n) x_p / p`. -/
def tau (x : ℕ → ℤ) (n : ℕ) : ℚ :=
  ∑ p ∈ n.primeFactors, (n.factorization p : ℚ) * x p / p

/-- `rad(n) · ψ(n) / n`, an integer: `∑_{p ∣ n} v_p(n) x_p ∏_{q ∣ n, q ≠ p} q`. -/
def S (x : ℕ → ℤ) (n : ℕ) : ℤ :=
  ∑ p ∈ n.primeFactors, (n.factorization p : ℤ) * x p * ((∏ q ∈ n.primeFactors.erase p, q : ℕ) : ℤ)

lemma psi_eq (x : ℕ → ℤ) (n : ℕ) : (psi x n : ℚ) = n * tau x n := by
  unfold psi tau
  rw [Int.cast_sum, mul_sum]
  refine sum_congr rfl fun p hp => ?_
  have hpp := Nat.prime_of_mem_primeFactors hp
  have hpd : p ∣ n := Nat.dvd_of_mem_primeFactors hp
  have hp0 : (p : ℚ) ≠ 0 := by exact_mod_cast hpp.ne_zero
  rw [Int.cast_mul, Int.cast_mul, Int.cast_natCast, Int.cast_natCast, Nat.cast_div hpd hp0]
  field_simp

lemma tau_mul_rad (x : ℕ → ℤ) (n : ℕ) : tau x n * rad n = (S x n : ℚ) := by
  unfold tau S rad
  push_cast
  rw [sum_mul]
  refine sum_congr rfl fun p hp => ?_
  have hpp := Nat.prime_of_mem_primeFactors hp
  have hp0 : (p : ℚ) ≠ 0 := by exact_mod_cast hpp.ne_zero
  rw [← mul_prod_erase n.primeFactors (fun q => (q : ℚ)) hp]
  field_simp

/-- If `t · A` and `t · B` are integers with `A, B` coprime, then `t` is an integer. -/
lemma int_of_coprime (t : ℚ) (A B : ℕ) (hAB : Nat.Coprime A B) (kA kB : ℤ)
    (hA : t * A = kA) (hB : t * B = kB) : ∃ k : ℤ, t = k := by
  have hg : ((Nat.gcd A B : ℕ) : ℤ) = A * Nat.gcdA A B + B * Nat.gcdB A B := Nat.gcd_eq_gcd_ab A B
  rw [hAB, Nat.cast_one] at hg
  refine ⟨kA * Nat.gcdA A B + kB * Nat.gcdB A B, ?_⟩
  have hg' : (1 : ℚ) = A * Nat.gcdA A B + B * Nat.gcdB A B := by exact_mod_cast hg
  push_cast
  rw [← hA, ← hB]
  calc t = t * 1 := (mul_one t).symm
    _ = _ := by rw [hg']; ring

/-- The congruence step: if `k · rad n = S(n)`, `P ∣ n` is prime and `P ∤ v_P(n)`, then `P ∣ x_P`. -/
lemma dvd_of_S (x : ℕ → ℤ) (n P : ℕ) (k : ℤ) (hn : n ≠ 0) (hP : P.Prime) (hPn : P ∣ n)
    (hv : ¬ P ∣ n.factorization P) (hk : k * rad n = S x n) : (P : ℤ) ∣ x P := by
  have hmem : P ∈ n.primeFactors := Nat.mem_primeFactors.mpr ⟨hP, hPn, hn⟩
  have hPz : Prime (P : ℤ) := Nat.prime_iff_prime_int.mp hP
  -- `P` divides the left side
  have hrad : (P : ℤ) ∣ k * rad n :=
    Dvd.dvd.mul_left (Int.natCast_dvd_natCast.mpr (Finset.dvd_prod_of_mem _ hmem)) k
  -- `P` divides every term of `S` with `p ≠ P`
  have hrest : (P : ℤ) ∣ ∑ p ∈ n.primeFactors.erase P,
      (n.factorization p : ℤ) * x p * ((∏ q ∈ n.primeFactors.erase p, q : ℕ) : ℤ) := by
    apply Finset.dvd_sum
    intro p hp
    have hpP : p ≠ P := Finset.ne_of_mem_erase hp
    have hPin : P ∈ n.primeFactors.erase p := Finset.mem_erase.mpr ⟨hpP.symm, hmem⟩
    exact Dvd.dvd.mul_left (Int.natCast_dvd_natCast.mpr (Finset.dvd_prod_of_mem _ hPin)) _
  unfold S at hk
  rw [← Finset.add_sum_erase _ _ hmem] at hk
  have hterm : (P : ℤ) ∣ (n.factorization P : ℤ) * x P *
      ((∏ q ∈ n.primeFactors.erase P, q : ℕ) : ℤ) := by
    have : (n.factorization P : ℤ) * x P * ((∏ q ∈ n.primeFactors.erase P, q : ℕ) : ℤ) =
        k * rad n - ∑ p ∈ n.primeFactors.erase P,
          (n.factorization p : ℤ) * x p * ((∏ q ∈ n.primeFactors.erase p, q : ℕ) : ℤ) := by
      rw [hk]; ring
    rw [this]
    exact dvd_sub hrad hrest
  -- `P` divides neither `v_P(n)` nor `∏_{q ≠ P} q`
  have hE : ¬ (P : ℤ) ∣ ((∏ q ∈ n.primeFactors.erase P, q : ℕ) : ℤ) := by
    rw [Int.natCast_dvd_natCast]
    intro hd
    obtain ⟨q, hq, hPq⟩ := (Prime.dvd_finsetProd_iff hP.prime _).mp hd
    have hqp := Nat.prime_of_mem_primeFactors (Finset.mem_of_mem_erase hq)
    have : P = q := (Nat.prime_dvd_prime_iff_eq hP hqp).mp hPq
    exact Finset.ne_of_mem_erase hq this.symm
  have hV : ¬ (P : ℤ) ∣ (n.factorization P : ℤ) := by
    rw [Int.natCast_dvd_natCast]; exact hv
  rcases hPz.dvd_or_dvd hterm with h | h
  · rcases hPz.dvd_or_dvd h with h' | h'
    · exact absurd h' hV
    · exact h'
  · exact absurd h hE

/-- **Lemma P.** -/
theorem lemmaP (x : ℕ → ℤ) (a b c : ℕ) (ha : 0 < a) (hb : 0 < b) (hab : Nat.Coprime a b)
    (hsum : a + b = c)
    (hlin : psi x a + psi x b = psi x c)        -- `x ∈ Λ`
    (hW : (a : ℤ) * psi x b - (b : ℤ) * psi x a = 0)  -- `W(x) = 0`
    (n P : ℕ) (hn : n = a ∨ n = b ∨ n = c) (hP : P.Prime) (hPn : P ∣ n)
    (hv : ¬ P ∣ n.factorization P) : (P : ℤ) ∣ x P := by
  have ha' : (a : ℚ) ≠ 0 := by exact_mod_cast ha.ne'
  have hb' : (b : ℚ) ≠ 0 := by exact_mod_cast hb.ne'
  have hc' : (c : ℚ) ≠ 0 := by exact_mod_cast (show c ≠ 0 by omega)
  -- `ψ(a)/a = ψ(b)/b = ψ(c)/c`
  have hWq : (a : ℚ) * psi x b - (b : ℚ) * psi x a = 0 := by exact_mod_cast hW
  rw [psi_eq, psi_eq] at hWq
  have hab' : tau x b = tau x a := by
    have : (a : ℚ) * b * (tau x b - tau x a) = 0 := by linear_combination hWq
    rcases mul_eq_zero.mp this with h | h
    · exact absurd h (mul_ne_zero ha' hb')
    · linarith
  have hlq : (psi x a : ℚ) + psi x b = psi x c := by exact_mod_cast hlin
  rw [psi_eq, psi_eq, psi_eq, hab'] at hlq
  have hcq : (c : ℚ) = a + b := by exact_mod_cast hsum.symm
  have hac : tau x c = tau x a := by
    have : (c : ℚ) * (tau x c - tau x a) = 0 := by rw [hcq] at hlq ⊢; linear_combination -hlq
    rcases mul_eq_zero.mp this with h | h
    · exact absurd h hc'
    · linarith
  -- `t = ψ(a)/a` is an integer
  have hcop : Nat.Coprime (rad a) (rad b) :=
    Nat.Coprime.coprime_dvd_right (rad_dvd b) (Nat.Coprime.coprime_dvd_left (rad_dvd a) hab)
  obtain ⟨k, hk⟩ := int_of_coprime (tau x a) (rad a) (rad b) hcop (S x a) (S x b)
    (tau_mul_rad x a) (by rw [← hab']; exact tau_mul_rad x b)
  have htn : tau x n = k := by
    rcases hn with rfl | rfl | rfl
    · exact hk
    · rw [hab', hk]
    · rw [hac, hk]
  have hkS : k * rad n = S x n := by
    have := tau_mul_rad x n
    rw [htn] at this
    exact_mod_cast this
  have hn0 : n ≠ 0 := by rcases hn with rfl | rfl | rfl <;> omega
  exact dvd_of_S x n P k hn0 hP hPn hv hkS

/-- Lemma P, second sentence (the distance step): a real point whose `P`-coordinate is
`P/2 + j P` is at distance at least `P/2` in that coordinate from every integer `z` with `P ∣ z`. -/
theorem lemmaP_distance (P : ℕ) (hP : 0 < P) (j : ℤ) (z : ℤ) (hz : (P : ℤ) ∣ z) :
    (P : ℝ) / 2 ≤ |((P : ℝ) / 2 + j * P) - z| := by
  obtain ⟨m, rfl⟩ := hz
  have hP' : (0 : ℝ) < P := by exact_mod_cast hP
  have e : (P : ℝ) / 2 + j * P - ((P * m : ℤ) : ℝ) = P * ((1 : ℝ) / 2 + ((j - m : ℤ) : ℝ)) := by
    push_cast; ring
  rw [e, abs_mul, abs_of_pos hP']
  have key : (1 : ℝ) / 2 ≤ |(1 : ℝ) / 2 + ((j - m : ℤ) : ℝ)| := by
    rw [le_abs]
    rcases le_or_gt 0 (j - m) with h | h
    · left
      have : (0 : ℝ) ≤ ((j - m : ℤ) : ℝ) := by exact_mod_cast h
      linarith
    · right
      have : ((j - m : ℤ) : ℝ) ≤ -1 := by exact_mod_cast (show j - m ≤ -1 by omega)
      linarith
  nlinarith

/-- The point exists in the span when the `P`-coordinate is not identically zero on `Λ₀`:
scaling a vector `v` with `v_P ≠ 0` by `(P/2) / v_P` gives `P`-coordinate exactly `P/2`. -/
theorem lemmaP_point_exists (P : ℕ) (vP : ℤ) (hv : vP ≠ 0) :
    ((P : ℝ) / 2 / vP) * vP = (P : ℝ) / 2 := by
  have : (vP : ℝ) ≠ 0 := by exact_mod_cast hv
  field_simp

end R106.LemmaP
