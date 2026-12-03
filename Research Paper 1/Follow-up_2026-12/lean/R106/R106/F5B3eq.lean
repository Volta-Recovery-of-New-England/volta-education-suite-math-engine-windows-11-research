import R106.F5Kit

/-!
# F5 case B3eq (follow-up, 2026-12-02)

`k, e ≥ 2`, `f = e`. The relation is `2^k + P^e = Q^e` (up to swapping) or `P^e + Q^e = 2^k`.
The only solution is `2^4 + 3^2 = 5^2`, and `Nec` fails there (kernel check, both labellings).

* Odd exponent: the cofactor `(x^n - y^n)/(x - y)` is odd, hence `±1` when `x^n - y^n` is a power
  of two (`cof_unit`). This rules out odd `e` in both relations, and odd `m ≥ 3` in `a^m + 1 = 2^j`.
* Even exponent, sum: both odd squares are `1 mod 4`, `2^k` is `0 mod 4`.
* Even exponent `e = 2m`, difference: `(v - u)(v + u) = 2^k` forces `v = u + 2`, `u + 1 = 2^j`
  with `u = a^m`; then `m = 1` (`m` even fails mod 4, `m ≥ 3` odd fails by `cof_unit`), and
  `a, a + 1, a + 2` with `a, a + 2` prime and `a + 1 = 2^j` forces `a = 3` (mod 3).
-/

namespace R106.F5B3eq
open R106.ClosedF2 R106.Unique R106.F5Glue R106.F5Sym R106.F5Base R106.F5Top R106.F5Split
open R106.F5Kit

set_option maxRecDepth 100000 in
theorem box35 : necB 4 3 2 5 2 = false := by decide +kernel
set_option maxRecDepth 100000 in
theorem box53 : necB 4 5 2 3 2 = false := by decide +kernel

/-- For odd `x, y, n`, if `x^n - y^n` is a power of two then the geometric cofactor is `±1`. -/
lemma cof_unit {x y : ℤ} {n k : ℕ} (hx : Odd x) (hy : Odd y) (hn : Odd n)
    (h : x ^ n - y ^ n = 2 ^ k) :
    (∑ i ∈ Finset.range n, x ^ i * y ^ (n - 1 - i)) = 1 ∨
      (∑ i ∈ Finset.range n, x ^ i * y ^ (n - 1 - i)) = -1 := by
  set S := ∑ i ∈ Finset.range n, x ^ i * y ^ (n - 1 - i) with hSdef
  have hS : S * (x - y) = 2 ^ k := by rw [hSdef, geom_sum₂_mul, h]
  have hodd : Odd S := by
    have h2 : (2 : ℤ) ∣ S - n := by
      have : S - n = ∑ i ∈ Finset.range n, (x ^ i * y ^ (n - 1 - i) - 1) := by
        rw [Finset.sum_sub_distrib]; simp [hSdef]
      rw [this]
      apply Finset.dvd_sum
      intro i _
      obtain ⟨c, hc⟩ := (hx.pow (n := i)).mul (hy.pow (n := n - 1 - i))
      exact ⟨c, by rw [hc]; ring⟩
    obtain ⟨c, hc⟩ := h2
    obtain ⟨d, hd⟩ := hn
    refine ⟨c + d, ?_⟩
    have : ((n : ℕ) : ℤ) = 2 * d + 1 := by rw [hd]; push_cast; ring
    linarith
  have hdvd : S.natAbs ∣ 2 ^ k := by
    have h1 : S ∣ (2 : ℤ) ^ k := ⟨x - y, hS.symm⟩
    have h2 := Int.natAbs_dvd_natAbs.mpr h1
    simpa [Int.natAbs_pow] using h2
  obtain ⟨i, -, hi⟩ := (Nat.dvd_prime_pow Nat.prime_two).1 hdvd
  have hi0 : i = 0 := by
    by_contra hne
    have he : Even S.natAbs := by rw [hi]; exact Nat.even_pow.2 ⟨even_two, hne⟩
    exact (Nat.not_even_iff_odd.2 (Int.natAbs_odd.2 hodd)) he
  rw [hi0, pow_zero] at hi
  rcases Int.natAbs_eq S with h1 | h1 <;> rw [hi] at h1 <;> simp_all

lemma oddsq4 {x : ℕ} (hx : x % 2 = 1) : x ^ 2 % 4 = 1 := by
  have : x % 4 = 1 ∨ x % 4 = 3 := by omega
  rw [Nat.pow_mod]; rcases this with h | h <;> rw [h]

lemma pow_odd {a m : ℕ} (ha : a % 2 = 1) : a ^ m % 2 = 1 := by
  rw [Nat.pow_mod, ha, one_pow]; rfl

lemma two_pow_mod4 {k : ℕ} (hk : 2 ≤ k) : 2 ^ k % 4 = 0 := by
  apply Nat.mod_eq_zero_of_dvd
  obtain ⟨j, rfl⟩ := Nat.exists_eq_add_of_le hk
  rw [pow_add]; exact dvd_mul_right _ _

lemma oddZ {a : ℕ} (ha : a % 2 = 1) : Odd (a : ℤ) := by
  have : Odd a := Nat.odd_iff.2 ha
  exact_mod_cast this.natCast (R := ℤ)

/-- `3 a ≤ a ^ e` for `a ≥ 3`, `e ≥ 2`. -/
lemma three_mul_le_pow {a e : ℕ} (ha : 3 ≤ a) (he : 2 ≤ e) : 3 * a ≤ a ^ e := by
  have h1 : a ^ 2 ≤ a ^ e := Nat.pow_le_pow_right (by omega) he
  have h2 : 3 * a ≤ a ^ 2 := by rw [sq]; exact Nat.mul_le_mul_right a ha
  omega

/-- No odd `a, b` (`a ≥ 3`) and `e, k ≥ 2` with `a^e + b^e = 2^k`. -/
lemma sum_ne {a b e k : ℕ} (ha : a % 2 = 1) (hb : b % 2 = 1) (ha3 : 3 ≤ a)
    (he : 2 ≤ e) (hk : 2 ≤ k) : a ^ e + b ^ e ≠ 2 ^ k := by
  intro h
  rcases Nat.even_or_odd e with ⟨m, rfl⟩ | ho
  · rw [show m + m = m * 2 by ring, pow_mul, pow_mul] at h
    have h1 := oddsq4 (pow_odd (m := m) ha)
    have h2 := oddsq4 (pow_odd (m := m) hb)
    have h3 := two_pow_mod4 hk
    omega
  · have hz : (b : ℤ) ^ e - (-(a : ℤ)) ^ e = 2 ^ k := by
      rw [ho.neg_pow]; have := congrArg (fun t : ℕ => (t : ℤ)) h; push_cast at this; linarith
    have hS := geom_sum₂_mul (b : ℤ) (-(a : ℤ)) e
    rw [hz] at hS
    have hb1 : b ≤ b ^ e := Nat.le_self_pow (by omega) b
    have ha1 := three_mul_le_pow ha3 he
    have hzz : ((a ^ e + b ^ e : ℕ) : ℤ) = 2 ^ k := by exact_mod_cast h
    rcases cof_unit (oddZ hb) (oddZ ha).neg ho hz with h1 | h1 <;> rw [h1] at hS
    · have : ((a ^ e + b ^ e : ℕ) : ℤ) = ((a + b : ℕ) : ℤ) := by push_cast at hzz ⊢; linarith
      have := Nat.cast_injective this
      omega
    · have : ((a ^ e + b ^ e : ℕ) : ℤ) + ((a + b : ℕ) : ℤ) = 0 := by
        push_cast at hzz ⊢; linarith
      omega

/-- Odd squares differing by a power of two: `u^2 + 2^k = v^2` gives `v = u + 2`, `u + 1 = 2^j`. -/
lemma sq_diff {u v k : ℕ} (hu : u % 2 = 1) (hv : v % 2 = 1) (h : u ^ 2 + 2 ^ k = v ^ 2) :
    v = u + 2 ∧ ∃ j, u + 1 = 2 ^ j := by
  have hlt : u < v := by
    have h0 : 0 < 2 ^ k := by positivity
    have : u ^ 2 < v ^ 2 := by omega
    exact lt_of_pow_lt_pow_left₀ 2 (Nat.zero_le _) this
  have hprod : (v + u) * (v - u) = 2 ^ k := by
    have h1 : v ^ 2 - u ^ 2 = 2 ^ k := by rw [← h, Nat.add_sub_cancel_left]
    rw [Nat.sq_sub_sq] at h1; exact h1
  obtain ⟨t, -, ht⟩ := (Nat.dvd_prime_pow Nat.prime_two).1 (Dvd.intro _ hprod)
  obtain ⟨s, -, hs⟩ := (Nat.dvd_prime_pow Nat.prime_two).1 (Dvd.intro_left _ hprod)
  have hs1 : s = 1 := by
    rcases Nat.lt_or_ge s 2 with h2 | h2
    · interval_cases s
      · simp at hs; omega
      · rfl
    · have h4s : 4 ∣ 2 ^ s := by
        have := pow_dvd_pow 2 h2; simpa using this
      have ht2 : 2 ≤ t := by
        by_contra hc
        have : 2 ^ t ≤ 2 ^ 1 := Nat.pow_le_pow_right (by norm_num) (by omega)
        omega
      have h4t : 4 ∣ 2 ^ t := by
        have := pow_dvd_pow 2 ht2; simpa using this
      omega
  subst hs1
  refine ⟨by omega, t - 1, ?_⟩
  have ht1 : 1 ≤ t := by
    by_contra hc
    have : t = 0 := by omega
    subst this; simp at ht; omega
  have : 2 ^ t = 2 * 2 ^ (t - 1) := by rw [← pow_succ']; congr 1; omega
  omega

/-- `a^m + 1 = 2^j` with `a ≥ 3` odd and `m ≥ 1` forces `m = 1`. -/
lemma pow_add_one {a m j : ℕ} (ha : a % 2 = 1) (ha3 : 3 ≤ a) (hm : 1 ≤ m)
    (h : a ^ m + 1 = 2 ^ j) : m = 1 := by
  have ham : a ≤ a ^ m := Nat.le_self_pow (by omega) a
  rcases Nat.even_or_odd m with ⟨c, rfl⟩ | ho
  · have hj : 2 ≤ j := by
      by_contra hc
      have : 2 ^ j ≤ 2 ^ 1 := Nat.pow_le_pow_right (by norm_num) (by omega)
      omega
    rw [show c + c = c * 2 by ring, pow_mul] at h
    have h1 := oddsq4 (pow_odd (m := c) ha)
    have h3 := two_pow_mod4 hj
    omega
  · by_contra hne
    have hz : (a : ℤ) ^ m - (-1 : ℤ) ^ m = 2 ^ j := by
      rw [ho.neg_one_pow]; have := congrArg (fun t : ℕ => (t : ℤ)) h; push_cast at this; linarith
    have hS := geom_sum₂_mul (a : ℤ) (-1 : ℤ) m
    rw [hz] at hS
    have ha1 := three_mul_le_pow ha3 (show 2 ≤ m by omega)
    have hzz : ((a ^ m + 1 : ℕ) : ℤ) = 2 ^ j := by exact_mod_cast h
    rcases cof_unit (oddZ ha) odd_one.neg ho hz with h1 | h1 <;> rw [h1] at hS
    · have : ((a ^ m + 1 : ℕ) : ℤ) = ((a + 1 : ℕ) : ℤ) := by push_cast at hzz ⊢; linarith
      have := Nat.cast_injective this
      omega
    · have : ((a ^ m + 1 : ℕ) : ℤ) + ((a + 1 : ℕ) : ℤ) = 0 := by
        push_cast at hzz ⊢; linarith
      omega

/-- The difference case: `a^e + 2^k = b^e` with odd primes `a, b` and `e ≥ 2` is only
`3^2 + 2^4 = 5^2`. -/
lemma diff_case {a b e k : ℕ} (hap : a.Prime) (hbp : b.Prime) (ha : a % 2 = 1) (hb : b % 2 = 1)
    (ha3 : 3 ≤ a) (he : 2 ≤ e) (h : a ^ e + 2 ^ k = b ^ e) :
    e = 2 ∧ k = 4 ∧ a = 3 ∧ b = 5 := by
  rcases Nat.even_or_odd e with ⟨m, rfl⟩ | ho
  · rw [show m + m = m * 2 by ring, pow_mul, pow_mul] at h
    obtain ⟨hv, j, hj⟩ := sq_diff (pow_odd (m := m) ha) (pow_odd (m := m) hb) h
    have hm1 : m = 1 := pow_add_one ha ha3 (by omega) hj
    subst hm1
    simp only [pow_one] at hv hj h
    have ha3' : a = 3 := by
      have hc : a % 3 = 0 ∨ a % 3 = 1 ∨ a % 3 = 2 := by omega
      rcases hc with hc | hc | hc
      · exact ((Nat.prime_dvd_prime_iff_eq Nat.prime_three hap).1 (Nat.dvd_of_mod_eq_zero hc)).symm
      · have h3 : 3 ∣ b := Nat.dvd_of_mod_eq_zero (by omega)
        have := (Nat.prime_dvd_prime_iff_eq Nat.prime_three hbp).1 h3
        omega
      · have h3 : 3 ∣ 2 ^ j := by rw [← hj]; exact Nat.dvd_of_mod_eq_zero (by omega)
        have := Nat.prime_three.dvd_of_dvd_pow h3
        omega
    subst ha3'
    subst hv
    refine ⟨rfl, ?_, rfl, rfl⟩
    have h16 : 2 ^ k = 2 ^ 4 := by norm_num at h ⊢; omega
    exact Nat.pow_right_injective (le_refl 2) h16
  · exfalso
    have hz : (b : ℤ) ^ e - (a : ℤ) ^ e = 2 ^ k := by
      have := congrArg (fun t : ℕ => (t : ℤ)) h; push_cast at this; linarith
    have hge : (e : ℤ) ≤ ∑ i ∈ Finset.range e, (b : ℤ) ^ i * (a : ℤ) ^ (e - 1 - i) := by
      have := Finset.card_nsmul_le_sum (Finset.range e)
        (fun i => (b : ℤ) ^ i * (a : ℤ) ^ (e - 1 - i)) 1 (by
          intro i _
          have hb1 : (1 : ℤ) ≤ b := by have := hbp.two_le; omega
          have ha1 : (1 : ℤ) ≤ a := by omega
          exact one_le_mul_of_one_le_of_one_le (one_le_pow₀ hb1) (one_le_pow₀ ha1))
      simpa using this
    rcases cof_unit (oddZ hb) (oddZ ha) ho hz with h1 | h1 <;> rw [h1] at hge <;> omega

theorem b3eq : B3eq := by
  intro k P Q e h hk he hN
  have hP3 := h.P3
  have hQ3 := h.Q3
  have hPo := h.Podd
  have hQo := h.Qodd
  rcases h.rel with r | r | r
  · obtain ⟨rfl, rfl, rfl, rfl⟩ := diff_case (k := k) h.hP h.hQ hPo hQo hP3 he (by omega)
    exact necB_false box35 hN
  · obtain ⟨rfl, rfl, rfl, rfl⟩ := diff_case (k := k) h.hQ h.hP hQo hPo hQ3 he (by omega)
    exact necB_false box53 hN
  · exact sum_ne hPo hQo hP3 he hk r

end R106.F5B3eq
