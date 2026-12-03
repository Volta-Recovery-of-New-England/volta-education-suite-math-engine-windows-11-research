import Mathlib
import R106.Rad

/-!
# Appendix §10.3, §10.4, §10.5 of the R10.6 theory (correctness of list generation)

* `exact_list_sizes` (§10.3): `#{n ≤ N : rad n ≤ R} = ∑_{r ≤ R squarefree} #{m ≤ N / r : primes of m divide r}`.
* `residual_a`, `residual_b`, `residual_c` (§10.4): the residual prime-power shortcut.
* `radical_split` (§10.5): the split (A) / (B) used to enumerate abc triples.
-/

namespace R106.Appendix

open Finset

/-! ## §10.3 -/

/-- §10.3: exact list sizes. Here `n` ranges over `1, …, N`, and `r` over squarefree `1, …, R`. -/
theorem exact_list_sizes (N R : ℕ) :
    ((Icc 1 N).filter (fun n => rad n ≤ R)).card =
      ∑ r ∈ (Icc 1 R).filter Squarefree,
        ((Icc 1 (N / r)).filter (fun m => m.primeFactors ⊆ r.primeFactors)).card := by
  rw [← card_sigma]
  refine card_nbij' (fun n => ⟨rad n, n / rad n⟩) (fun x => x.1 * x.2) ?_ ?_ ?_ ?_
  · intro n hn
    simp only [coe_filter, mem_Icc, Set.mem_ofPred_eq] at hn
    obtain ⟨⟨h1, hN⟩, hR⟩ := hn
    have hr := rad_pos n
    have hd := rad_dvd n
    simp only [coe_sigma, coe_filter, mem_Icc, Set.mem_sigma_iff, Set.mem_ofPred_eq]
    refine ⟨⟨⟨hr, hR⟩, rad_squarefree n⟩, ⟨?_, Nat.div_le_div_right hN⟩, ?_⟩
    · exact Nat.div_pos (Nat.le_of_dvd (by omega) hd) hr
    · rw [primeFactors_rad]
      exact Nat.primeFactors_mono (Nat.div_dvd_of_dvd hd) (by omega)
  · intro x hx
    simp only [coe_sigma, coe_filter, mem_Icc, Set.mem_sigma_iff, Set.mem_ofPred_eq] at hx
    obtain ⟨⟨⟨hr1, hrR⟩, hsq⟩, ⟨hm1, hmN⟩, hsub⟩ := hx
    simp only [coe_filter, mem_Icc, Set.mem_ofPred_eq]
    have hle : x.2 * x.1 ≤ N := (Nat.le_div_iff_mul_le hr1).mp hmN
    refine ⟨⟨Nat.one_le_iff_ne_zero.mpr (Nat.mul_ne_zero (by omega) (by omega)), ?_⟩, ?_⟩
    · nlinarith
    · rw [rad_mul_eq hsq (by omega) hsub]; exact hrR
  · intro n hn
    simp only [coe_filter, mem_Icc, Set.mem_ofPred_eq] at hn
    exact Nat.mul_div_cancel' (rad_dvd n)
  · intro x hx
    simp only [coe_sigma, coe_filter, mem_Icc, Set.mem_sigma_iff, Set.mem_ofPred_eq] at hx
    obtain ⟨⟨⟨hr1, _⟩, hsq⟩, ⟨hm1, _⟩, hsub⟩ := hx
    have hrad : rad (x.1 * x.2) = x.1 := rad_mul_eq hsq (by omega) hsub
    ext
    · simp [hrad]
    · simp only [hrad]
      exact heq_of_eq (Nat.mul_div_cancel_left x.2 (by omega))

/-! ## §10.4

`b = f r`, `F = rad f`, every prime of `r` is at least `p`, and `U = ⌊u / F⌋`. The paper's
setting has `f` and `r` coprime (`f` collects the prime powers already removed). -/

/-- §10.4 (a): if `p > U` and `r > 1`, then `rad b > u`. -/
theorem residual_a (f r p u : ℕ) (hcop : Nat.Coprime f r) (hr : 1 < r)
    (hge : ∀ q, q.Prime → q ∣ r → p ≤ q) (hpU : u / rad f < p) : u < rad (f * r) := by
  rw [rad_mul_of_coprime hcop]
  obtain ⟨q, hq, hqr⟩ := Nat.exists_prime_and_dvd (show r ≠ 1 by omega)
  have h1 : p ≤ rad r := le_trans (hge q hq hqr) (le_rad_of_prime_dvd (by omega) hq hqr)
  have hF := rad_pos f
  have h2 : u < p * rad f := (Nat.div_lt_iff_lt_mul hF).mp hpU
  calc u < p * rad f := h2
    _ ≤ rad r * rad f := Nat.mul_le_mul_right _ h1
    _ = rad f * rad r := by ring

/-- §10.4 (b): if `p² > U` (and every prime of `r > 1` is at least `p`), then `rad b ≤ u` iff
`r = q^e` for a prime `q ≤ U` and some `e ≥ 1`; and then `rad b = F q`. -/
theorem residual_b (f r p u : ℕ) (hcop : Nat.Coprime f r) (hr : 1 < r)
    (hge : ∀ q, q.Prime → q ∣ r → p ≤ q) (hpU : u / rad f < p ^ 2) :
    rad (f * r) ≤ u ↔ ∃ q e, q.Prime ∧ q ≤ u / rad f ∧ e ≠ 0 ∧ r = q ^ e := by
  have hF := rad_pos f
  rw [rad_mul_of_coprime hcop]
  constructor
  · intro h
    have hU : rad r ≤ u / rad f := by
      rw [Nat.le_div_iff_mul_le hF]; linarith [mul_comm (rad f) (rad r)]
    obtain ⟨q, hq, hqr⟩ := Nat.exists_prime_and_dvd (show r ≠ 1 by omega)
    -- every prime of `r` equals `q`
    have huniq : ∀ {d : ℕ}, d.Prime → d ∣ r → d = q := by
      intro d hd hdr
      by_contra hne
      have hdq : d * q ∣ rad r := by
        have hcp : Nat.Coprime d q := (Nat.coprime_primes hd hq).mpr hne
        apply hcp.mul_dvd_of_dvd_of_dvd
        · exact Finset.dvd_prod_of_mem _ (Nat.mem_primeFactors.mpr ⟨hd, hdr, by omega⟩)
        · exact Finset.dvd_prod_of_mem _ (Nat.mem_primeFactors.mpr ⟨hq, hqr, by omega⟩)
      have h3 : d * q ≤ rad r := Nat.le_of_dvd (rad_pos r) hdq
      have h4 : p * p ≤ d * q := Nat.mul_le_mul (hge d hd hdr) (hge q hq hqr)
      nlinarith
    have hpow := Nat.eq_prime_pow_of_unique_prime_dvd (show r ≠ 0 by omega) huniq
    have he : r.primeFactorsList.length ≠ 0 := by
      intro h0; rw [h0, pow_zero] at hpow; omega
    refine ⟨q, r.primeFactorsList.length, hq, ?_, he, hpow⟩
    exact le_trans (le_rad_of_prime_dvd (by omega) hq hqr) hU
  · rintro ⟨q, e, hq, hqU, he, rfl⟩
    rw [rad_prime_pow hq he]
    calc rad f * q ≤ rad f * (u / rad f) := Nat.mul_le_mul_left _ hqU
      _ ≤ u := Nat.mul_div_le u (rad f)

/-- §10.4 (b), value: for `r = q^e`, `e ≥ 1`, `rad b = F q`. -/
theorem residual_b_value (f q e : ℕ) (hq : q.Prime) (he : e ≠ 0) (hcop : Nat.Coprime f (q ^ e)) :
    rad (f * q ^ e) = rad f * q := by
  rw [rad_mul_of_coprime hcop, rad_prime_pow hq he]

/-- §10.4 (c): in case (b), `e ≥ 2` and `p^e ≤ r ≤ U^e`, i.e. `ln r / ln U ≤ e ≤ ln r / ln p`. -/
theorem residual_c (r p q e U : ℕ) (hq : q.Prime) (hr : r = q ^ e) (hpr : p ^ 2 ≤ r)
    (hpU : U < p ^ 2) (hqU : q ≤ U) (hpq : p ≤ q) :
    2 ≤ e ∧ p ^ e ≤ r ∧ r ≤ U ^ e := by
  subst hr
  refine ⟨?_, Nat.pow_le_pow_left hpq e, Nat.pow_le_pow_left hqU e⟩
  have := hq.two_le
  by_contra h
  interval_cases e <;> simp only [pow_zero, pow_one] at hpr <;> omega

/-- §10.4 (c), logarithmic form. -/
theorem residual_c_log (r p e U : ℕ) (hp : 2 ≤ p) (hU : 2 ≤ U)
    (h1 : p ^ e ≤ r) (h2 : r ≤ U ^ e) :
    Real.log r / Real.log U ≤ e ∧ (e : ℝ) ≤ Real.log r / Real.log p := by
  have hpl : 0 < Real.log p := Real.log_pos (by exact_mod_cast hp)
  have hUl : 0 < Real.log U := Real.log_pos (by exact_mod_cast hU)
  have hp0 : (0 : ℝ) < p ^ e := by positivity
  constructor
  · rw [div_le_iff₀ hUl, ← Real.log_pow]
    exact Real.log_le_log (by exact_mod_cast (lt_of_lt_of_le (by positivity) h1 : 0 < r))
      (by exact_mod_cast h2)
  · rw [le_div_iff₀ hpl, ← Real.log_pow]
    exact Real.log_le_log hp0 (by exact_mod_cast h1)

/-! ## §10.5 -/

/-- §10.5, quality form: `log c / log rad ≥ q` with `rad > 1` is `rad ≤ c^(1/q)`. -/
theorem quality_iff (c R q : ℝ) (hc : 1 ≤ c) (hR : 1 < R) (hq : 0 < q) :
    q ≤ Real.log c / Real.log R ↔ R ≤ c ^ (1 / q) := by
  have hlR : 0 < Real.log R := Real.log_pos hR
  have hR0 : 0 < R := by linarith
  rw [le_div_iff₀ hlR, ← Real.log_le_log_iff hR0 (by positivity),
    Real.log_rpow (by linarith), one_div, ← div_eq_inv_mul, le_div_iff₀ hq, mul_comm]

/-- §10.5: the radical split. With `T(c) = c^(1/q) / rad c` and `T_max = N^(1/q) / 2`:
`rad a · rad b ≤ T(c) ≤ T_max`, and if `rad a > T₀ ≥ 1` then `rad b < T(c)/T₀ ≤ T_max/T₀`
and `rad c < T_max / T₀`. -/
theorem radical_split (a b c N : ℕ) (q T₀ : ℝ) (hq : 0 < q)
    (hab : Nat.Coprime a b) (hac : Nat.Coprime a c) (hbc : Nat.Coprime b c)
    (ha : 1 ≤ a) (hlt : a < b) (hsum : a + b = c) (hN : c ≤ N)
    (hqual : (rad (a * b * c) : ℝ) ≤ (c : ℝ) ^ (1 / q)) :
    ((rad a * rad b : ℝ) ≤ (c : ℝ) ^ (1 / q) / rad c ∧
      (c : ℝ) ^ (1 / q) / rad c ≤ (N : ℝ) ^ (1 / q) / 2) ∧
    (1 ≤ T₀ → T₀ < rad a →
      (rad b : ℝ) < ((c : ℝ) ^ (1 / q) / rad c) / T₀ ∧
      ((c : ℝ) ^ (1 / q) / rad c) / T₀ ≤ ((N : ℝ) ^ (1 / q) / 2) / T₀ ∧
      (rad c : ℝ) < ((N : ℝ) ^ (1 / q) / 2) / T₀) := by
  have hmul : rad (a * b * c) = rad a * rad b * rad c := by
    rw [rad_mul_of_coprime (Nat.Coprime.mul_left hac hbc), rad_mul_of_coprime hab]
  rw [hmul] at hqual
  push_cast at hqual
  have hb2 : (2 : ℝ) ≤ rad b := by exact_mod_cast two_le_rad (show 2 ≤ b by omega)
  have hc2 : (2 : ℝ) ≤ rad c := by exact_mod_cast two_le_rad (show 2 ≤ c by omega)
  have ha1 : (1 : ℝ) ≤ rad a := by exact_mod_cast rad_pos a
  have hcN : (c : ℝ) ^ (1 / q) ≤ (N : ℝ) ^ (1 / q) :=
    Real.rpow_le_rpow (by positivity) (by exact_mod_cast hN) (by positivity)
  have hcpos : (0 : ℝ) ≤ (c : ℝ) ^ (1 / q) := by positivity
  have hrc0 : (0 : ℝ) < rad c := by linarith
  have first : (rad a * rad b : ℝ) ≤ (c : ℝ) ^ (1 / q) / rad c := by
    rw [le_div_iff₀ hrc0]; linarith
  have second : (c : ℝ) ^ (1 / q) / rad c ≤ (N : ℝ) ^ (1 / q) / 2 := by
    rw [div_le_div_iff₀ hrc0 (by norm_num)]
    nlinarith
  refine ⟨⟨first, second⟩, fun hT0 hTa => ⟨?_, ?_, ?_⟩⟩
  · have hT : (0 : ℝ) < T₀ := by linarith
    rw [lt_div_iff₀ hT]
    have : (rad b : ℝ) * T₀ < rad a * rad b := by nlinarith
    linarith
  · exact div_le_div_of_nonneg_right second (by linarith)
  · have hT : (0 : ℝ) < T₀ := by linarith
    rw [lt_div_iff₀ hT]
    -- rad c · rad a · rad b ≤ c^(1/q) ≤ N^(1/q), rad a > T₀, rad b ≥ 2
    have h1 : (rad c : ℝ) * (T₀ * 2) < rad c * (rad a * rad b) := by
      apply mul_lt_mul_of_pos_left _ hrc0
      nlinarith
    nlinarith

end R106.Appendix
