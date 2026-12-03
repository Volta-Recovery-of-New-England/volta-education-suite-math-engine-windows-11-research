import Mathlib

/-!
# The radical `rad n = ∏_{p ∣ n} p` and the facts about it used in the R10.6 appendix
-/

namespace R106

/-- `rad n`, the product of the distinct primes dividing `n` (`rad 0 = rad 1 = 1`). -/
def rad (n : ℕ) : ℕ := ∏ p ∈ n.primeFactors, p

lemma rad_pos (n : ℕ) : 0 < rad n :=
  Finset.prod_pos fun _ hp => (Nat.prime_of_mem_primeFactors hp).pos

lemma rad_dvd (n : ℕ) : rad n ∣ n := Nat.prod_primeFactors_dvd n

lemma rad_squarefree (n : ℕ) : Squarefree (rad n) := Nat.squarefree_prod_primeFactors n

lemma primeFactors_rad (n : ℕ) : (rad n).primeFactors = n.primeFactors :=
  Nat.primeFactors_prod fun _ hp => Nat.prime_of_mem_primeFactors hp

lemma rad_of_squarefree {n : ℕ} (hn : Squarefree n) : rad n = n :=
  Nat.prod_primeFactors_of_squarefree hn

/-- A prime dividing `n ≠ 0` divides `rad n`, so `p ≤ rad n`. -/
lemma le_rad_of_prime_dvd {n p : ℕ} (hn : n ≠ 0) (hp : p.Prime) (hpn : p ∣ n) : p ≤ rad n :=
  Nat.le_of_dvd (rad_pos n)
    (Finset.dvd_prod_of_mem _ (Nat.mem_primeFactors.mpr ⟨hp, hpn, hn⟩))

lemma two_le_rad {n : ℕ} (hn : 2 ≤ n) : 2 ≤ rad n := by
  obtain ⟨p, hp, hpn⟩ := Nat.exists_prime_and_dvd (show n ≠ 1 by omega)
  exact le_trans hp.two_le (le_rad_of_prime_dvd (by omega) hp hpn)

/-- `rad` is multiplicative on coprime arguments. -/
lemma rad_mul_of_coprime {a b : ℕ} (h : Nat.Coprime a b) : rad (a * b) = rad a * rad b := by
  unfold rad
  rw [Nat.Coprime.primeFactors_mul h, Finset.prod_union h.disjoint_primeFactors]

/-- If every prime factor of `m ≠ 0` divides the squarefree `r`, then `rad (r m) = r`. -/
lemma rad_mul_eq {r m : ℕ} (hr : Squarefree r) (hm : m ≠ 0)
    (hsub : m.primeFactors ⊆ r.primeFactors) : rad (r * m) = r := by
  have hr0 : r ≠ 0 := hr.ne_zero
  unfold rad
  rw [Nat.primeFactors_mul hr0 hm, Finset.union_eq_left.mpr hsub]
  exact Nat.prod_primeFactors_of_squarefree hr

lemma rad_prime_pow {q e : ℕ} (hq : q.Prime) (he : e ≠ 0) : rad (q ^ e) = q := by
  unfold rad
  rw [Nat.primeFactors_prime_pow he hq, Finset.prod_singleton]

end R106
