import Mathlib
import R106.Rad
import R106.LemmaP

/-!
# Lemma V in general (R10.6 theory, §3.3; [LM, Lemma 4.1], [P, Lemma 3.4])

For pairwise coprime positive `a, b, c` with `a + b = c`, and any `x` with `ψ(a) + ψ(b) = ψ(c)`
(that is, `x ∈ Λ`), `abc / rad(abc)` divides `W(x) = a ψ(b) - b ψ(a)`. Hence `abc / rad(abc) ∣ Δ`.

The paper proves only the prime-power case (formalised in `LemmaV.lean`); this file gives the
general statement, for any number of primes.

Also `swap_symmetry` (used in Theorem S, case `i₀ = q`): exchanging `a` and `b` leaves
`lin · x = ψ(a) + ψ(b) - ψ(c)` unchanged and changes the sign of `W`.
-/

namespace R106.LemmaVGeneral

open Finset R106.LemmaP

/-- `n / rad n` divides `n / p` for every prime `p ∣ n`. -/
lemma quot_dvd_div (n p : ℕ) (hp : p ∈ n.primeFactors) : n / rad n ∣ n / p := by
  have hpp := Nat.prime_of_mem_primeFactors hp
  set E := ∏ q ∈ n.primeFactors.erase p, q
  have hr : rad n = p * E := (mul_prod_erase n.primeFactors (fun q => q) hp).symm
  have hn : n = rad n * (n / rad n) := (Nat.mul_div_cancel' (rad_dvd n)).symm
  have hnp : n / p = E * (n / rad n) := by
    apply Nat.div_eq_of_eq_mul_right hpp.pos
    calc n = rad n * (n / rad n) := hn
      _ = p * (E * (n / rad n)) := by rw [hr]; ring
  rw [hnp]
  exact Dvd.intro_left E rfl

/-- `n / rad n` divides `ψ(n)`. -/
lemma quot_dvd_psi (x : ℕ → ℤ) (n : ℕ) : ((n / rad n : ℕ) : ℤ) ∣ psi x n := by
  unfold psi
  apply dvd_sum
  intro p hp
  rw [mul_assoc]
  exact Dvd.dvd.mul_right (Int.natCast_dvd_natCast.mpr (quot_dvd_div n p hp)) _

/-- **Lemma V** (general): `abc / rad(abc) ∣ W(x) = a ψ(b) - b ψ(a)` for every `x ∈ Λ`. -/
theorem lemmaV (x : ℕ → ℤ) (a b c : ℕ)
    (hab : Nat.Coprime a b) (hac : Nat.Coprime a c) (hbc : Nat.Coprime b c)
    (hsum : a + b = c) (hlin : psi x a + psi x b = psi x c) :
    ((a * b * c / rad (a * b * c) : ℕ) : ℤ) ∣ (a : ℤ) * psi x b - (b : ℤ) * psi x a := by
  -- `abc / rad(abc) = (a / rad a)(b / rad b)(c / rad c)`
  have hrad : rad (a * b * c) = rad a * rad b * rad c := by
    rw [rad_mul_of_coprime (Nat.Coprime.mul_left hac hbc), rad_mul_of_coprime hab]
  have hq : a * b * c / rad (a * b * c) = (a / rad a) * (b / rad b) * (c / rad c) := by
    rw [hrad, Nat.div_mul_div_comm (rad_dvd a) (rad_dvd b),
      Nat.div_mul_div_comm (Nat.mul_dvd_mul (rad_dvd a) (rad_dvd b)) (rad_dvd c)]
  rw [hq]
  push_cast
  set qa : ℤ := ((a / rad a : ℕ) : ℤ)
  set qb : ℤ := ((b / rad b : ℕ) : ℤ)
  set qc : ℤ := ((c / rad c : ℕ) : ℤ)
  have dqa : qa ∣ (a : ℤ) := Int.natCast_dvd_natCast.mpr (Nat.div_dvd_of_dvd (rad_dvd a))
  have dqb : qb ∣ (b : ℤ) := Int.natCast_dvd_natCast.mpr (Nat.div_dvd_of_dvd (rad_dvd b))
  have dqc : qc ∣ (c : ℤ) := Int.natCast_dvd_natCast.mpr (Nat.div_dvd_of_dvd (rad_dvd c))
  set W := (a : ℤ) * psi x b - (b : ℤ) * psi x a
  have ha : qa ∣ W := dvd_sub (dqa.mul_right _) ((quot_dvd_psi x a).mul_left _)
  have hb : qb ∣ W := dvd_sub ((quot_dvd_psi x b).mul_left _) (dqb.mul_right _)
  have hc : qc ∣ W := by
    have e : W = (a : ℤ) * psi x c - (c : ℤ) * psi x a := by
      have : (c : ℤ) = a + b := by exact_mod_cast hsum.symm
      simp only [W]; rw [← hlin, this]; ring
    rw [e]
    exact dvd_sub ((quot_dvd_psi x c).mul_left _) (dqc.mul_right _)
  have cop : ∀ {m n m' n' : ℕ}, Nat.Coprime m n → m' ∣ m → n' ∣ n →
      IsCoprime (m' : ℤ) (n' : ℤ) := fun h h1 h2 =>
    Nat.isCoprime_iff_coprime.mpr ((h.coprime_dvd_left h1).coprime_dvd_right h2)
  have cab : IsCoprime qa qb := cop hab (Nat.div_dvd_of_dvd (rad_dvd a)) (Nat.div_dvd_of_dvd (rad_dvd b))
  have cac : IsCoprime qa qc := cop hac (Nat.div_dvd_of_dvd (rad_dvd a)) (Nat.div_dvd_of_dvd (rad_dvd c))
  have cbc : IsCoprime qb qc := cop hbc (Nat.div_dvd_of_dvd (rad_dvd b)) (Nat.div_dvd_of_dvd (rad_dvd c))
  exact (IsCoprime.mul_left cac cbc).mul_dvd (cab.mul_dvd ha hb) hc

/-- Exchanging `a` and `b`: `lin · x` is unchanged and `W` changes sign. -/
theorem swap_symmetry (x : ℕ → ℤ) (a b c : ℕ) :
    psi x b + psi x a - psi x c = psi x a + psi x b - psi x c ∧
    (b : ℤ) * psi x a - (a : ℤ) * psi x b = -((a : ℤ) * psi x b - (b : ℤ) * psi x a) := by
  constructor <;> ring

end R106.LemmaVGeneral
