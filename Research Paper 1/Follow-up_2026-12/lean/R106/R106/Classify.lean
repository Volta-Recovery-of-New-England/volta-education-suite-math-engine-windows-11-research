import Mathlib

/-!
# The families with `ω(abc) = 3`

If `0 < a < b`, `a + b = c`, `gcd(a, b) = 1` and `abc` has exactly three prime factors, then
exactly one of these holds (the paper's §5 "two families", with family (1) split by which of
`b, c` is the prime power):

* **(2)** `a = p^α`, `b = q^β`, `c = s^γ`;
* **(1a)** `a = 1`, `b = q^β`, `c = r^ρ s^σ`;
* **(1b)** `a = 1`, `b = q^β r^ρ`, `c = s^σ`;

with distinct primes and exponents `≥ 1`. These are the hypotheses of `theoremS_family2_pasten`,
`theoremS_family1a_pasten` and `theoremS_family1b_pasten` (file `Bridge.lean`).
-/

namespace R106.Classify

lemma pp_of_card_one {n : ℕ} (hn : n ≠ 0) (h : n.primeFactors.card = 1) :
    ∃ p k, p.Prime ∧ 1 ≤ k ∧ n = p ^ k ∧ n.primeFactors = {p} := by
  obtain ⟨p, hp⟩ := Finset.card_eq_one.mp h
  have hpp : p ∈ n.primeFactors := by rw [hp]; exact Finset.mem_singleton_self p
  have hprime : p.Prime := Nat.prime_of_mem_primeFactors hpp
  have hdvd : p ∣ n := Nat.dvd_of_mem_primeFactors hpp
  refine ⟨p, n.factorization p, hprime, hprime.factorization_pos_of_dvd hn hdvd, ?_, hp⟩
  apply Nat.eq_pow_of_factorization_eq_single hn
  ext q
  by_cases hq : q = p
  · subst hq; simp
  · rw [Finsupp.single_apply, if_neg (Ne.symm hq)]
    by_contra hne
    have hs : q ∈ n.factorization.support := Finsupp.mem_support_iff.mpr hne
    rw [Nat.support_factorization, hp, Finset.mem_singleton] at hs
    exact hq hs

lemma two_of_card_two {n : ℕ} (hn : n ≠ 0) (h : n.primeFactors.card = 2) :
    ∃ q r β ρ, q.Prime ∧ r.Prime ∧ q ≠ r ∧ 1 ≤ β ∧ 1 ≤ ρ ∧ n = q ^ β * r ^ ρ ∧
      n.primeFactors = {q, r} := by
  obtain ⟨q, r, hqr, hqr'⟩ := Finset.card_eq_two.mp h
  have hq : q ∈ n.primeFactors := by rw [hqr']; simp
  have hqp : q.Prime := Nat.prime_of_mem_primeFactors hq
  have hqd : q ∣ n := Nat.dvd_of_mem_primeFactors hq
  have hmn : q ^ n.factorization q * (n / q ^ n.factorization q) = n :=
    Nat.ordProj_mul_ordCompl_eq_self n q
  have hm0 : n / q ^ n.factorization q ≠ 0 := by
    intro h0; rw [h0, mul_zero] at hmn; exact hn hmn.symm
  have hmpf : (n / q ^ n.factorization q).primeFactors = {r} := by
    rw [← Nat.support_factorization, Nat.factorization_ordCompl, Finsupp.support_erase,
      Nat.support_factorization, hqr']
    exact Finset.erase_insert (by simpa using hqr)
  obtain ⟨r', ρ, hr', hρ, hmeq, hpf'⟩ := pp_of_card_one hm0 (by rw [hmpf]; rfl)
  have hrr : r' = r := Finset.singleton_inj.mp (hpf'.symm.trans hmpf)
  subst hrr
  refine ⟨q, r', n.factorization q, ρ, hqp, hr', hqr, hqp.factorization_pos_of_dvd hn hqd, hρ,
    ?_, hqr'⟩
  rw [← hmeq]; exact hmn.symm

lemma ne_of_disj {s t : Finset ℕ} (h : Disjoint s t) {p q : ℕ} (hp : p ∈ s) (hq : q ∈ t) :
    p ≠ q := by
  rintro rfl; exact Finset.disjoint_left.mp h hp hq

/-- **Classification of the triples with `ω(abc) = 3`.** -/
theorem classify (a b c : ℕ) (ha : 0 < a) (hab : a < b) (hsum : a + b = c)
    (hcop : Nat.Coprime a b) (h3 : (a * b * c).primeFactors.card = 3) :
    (∃ p q s α β γ : ℕ, p.Prime ∧ q.Prime ∧ s.Prime ∧ p ≠ q ∧ p ≠ s ∧ q ≠ s ∧
        1 ≤ α ∧ 1 ≤ β ∧ 1 ≤ γ ∧ a = p ^ α ∧ b = q ^ β ∧ c = s ^ γ) ∨
    (a = 1 ∧ ∃ q r s β ρ σ : ℕ, q.Prime ∧ r.Prime ∧ s.Prime ∧ q ≠ r ∧ q ≠ s ∧ r ≠ s ∧
        1 ≤ β ∧ 1 ≤ ρ ∧ 1 ≤ σ ∧ b = q ^ β ∧ c = r ^ ρ * s ^ σ) ∨
    (a = 1 ∧ ∃ q r s β ρ σ : ℕ, q.Prime ∧ r.Prime ∧ s.Prime ∧ q ≠ r ∧ q ≠ s ∧ r ≠ s ∧
        1 ≤ β ∧ 1 ≤ ρ ∧ 1 ≤ σ ∧ b = q ^ β * r ^ ρ ∧ c = s ^ σ) := by
  have ha0 : a ≠ 0 := by omega
  have hb0 : b ≠ 0 := by omega
  have hc0 : c ≠ 0 := by omega
  have hac : Nat.Coprime a c := by
    rw [← hsum, add_comm]; exact Nat.coprime_add_self_right.mpr hcop
  have hbc : Nat.Coprime b c := by
    rw [← hsum]; exact Nat.coprime_add_self_right.mpr hcop.symm
  have dab := hcop.disjoint_primeFactors
  have dac := hac.disjoint_primeFactors
  have dbc := hbc.disjoint_primeFactors
  have hpf : (a * b * c).primeFactors = a.primeFactors ∪ b.primeFactors ∪ c.primeFactors := by
    rw [Nat.primeFactors_mul (mul_ne_zero ha0 hb0) hc0, Nat.primeFactors_mul ha0 hb0]
  have hcard : a.primeFactors.card + b.primeFactors.card + c.primeFactors.card = 3 := by
    rw [← h3, hpf, Finset.card_union_of_disjoint (Finset.disjoint_union_left.mpr ⟨dac, dbc⟩),
      Finset.card_union_of_disjoint dab]
  have hb1 : 1 ≤ b.primeFactors.card :=
    Finset.card_pos.mpr (Nat.nonempty_primeFactors.mpr (by omega))
  have hc1 : 1 ≤ c.primeFactors.card :=
    Finset.card_pos.mpr (Nat.nonempty_primeFactors.mpr (by omega))
  rcases Nat.eq_zero_or_pos a.primeFactors.card with hx | hx
  · -- `a = 1`
    have ha1 : a = 1 := by
      rcases Nat.primeFactors_eq_empty.mp (Finset.card_eq_zero.mp hx) with h | h
      · exact absurd h ha0
      · exact h
    have hyz : (b.primeFactors.card = 1 ∧ c.primeFactors.card = 2) ∨
        (b.primeFactors.card = 2 ∧ c.primeFactors.card = 1) := by omega
    rcases hyz with ⟨hy, hz⟩ | ⟨hy, hz⟩
    · right; left
      obtain ⟨q, β, hq, hβ, hbq, hbpf⟩ := pp_of_card_one hb0 hy
      obtain ⟨r, s, ρ, σ, hr, hs, hrs, hρ, hσ, hcrs, hcpf⟩ := two_of_card_two hc0 hz
      have hqmem : q ∈ b.primeFactors := by rw [hbpf]; simp
      have hrmem : r ∈ c.primeFactors := by rw [hcpf]; simp
      have hsmem : s ∈ c.primeFactors := by rw [hcpf]; simp
      exact ⟨ha1, q, r, s, β, ρ, σ, hq, hr, hs, ne_of_disj dbc hqmem hrmem,
        ne_of_disj dbc hqmem hsmem, hrs, hβ, hρ, hσ, hbq, hcrs⟩
    · right; right
      obtain ⟨q, r, β, ρ, hq, hr, hqr, hβ, hρ, hbqr, hbpf⟩ := two_of_card_two hb0 hy
      obtain ⟨s, σ, hs, hσ, hcs, hcpf⟩ := pp_of_card_one hc0 hz
      have hqmem : q ∈ b.primeFactors := by rw [hbpf]; simp
      have hrmem : r ∈ b.primeFactors := by rw [hbpf]; simp
      have hsmem : s ∈ c.primeFactors := by rw [hcpf]; simp
      exact ⟨ha1, q, r, s, β, ρ, σ, hq, hr, hs, hqr, ne_of_disj dbc hqmem hsmem,
        ne_of_disj dbc hrmem hsmem, hβ, hρ, hσ, hbqr, hcs⟩
  · left
    have h1 : a.primeFactors.card = 1 ∧ b.primeFactors.card = 1 ∧ c.primeFactors.card = 1 := by
      omega
    obtain ⟨p, α, hp, hα, hap, hapf⟩ := pp_of_card_one ha0 h1.1
    obtain ⟨q, β, hq, hβ, hbq, hbpf⟩ := pp_of_card_one hb0 h1.2.1
    obtain ⟨s, γ, hs, hγ, hcs, hcpf⟩ := pp_of_card_one hc0 h1.2.2
    have hpm : p ∈ a.primeFactors := by rw [hapf]; simp
    have hqm : q ∈ b.primeFactors := by rw [hbpf]; simp
    have hsm : s ∈ c.primeFactors := by rw [hcpf]; simp
    exact ⟨p, q, s, α, β, γ, hp, hq, hs, ne_of_disj dab hpm hqm, ne_of_disj dac hpm hsm,
      ne_of_disj dbc hqm hsm, hα, hβ, hγ, hap, hbq, hcs⟩

end R106.Classify
