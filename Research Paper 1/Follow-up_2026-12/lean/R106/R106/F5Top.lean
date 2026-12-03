import R106.F5Base

/-!
# F5: `ClassBIneqIIS` from the canonical statement `ClassBNoNec` (follow-up, 2026-12-02)

`ClassBNoNec`: no canonical class-(b) configuration `{2^k, P^e, Q^f}` satisfies the integer
necessary conditions `Nec`. By parity one member of a class-(b) triple is a power of 2, and `Nec`
is symmetric, so `ClassBNoNec → ClassBIneqIIS` (in fact the strict closed-form inequality for
every class-(b) triple, with no case-(ii) hypothesis).
-/

namespace R106.F5Top
open R106.ClosedF2 R106.Unique R106.F5Glue R106.F5Sym R106.F5Base

def ClassBNoNec : Prop := ∀ k P e Q f : ℕ, CB k P e Q f → ¬ Nec 2 P Q k e f

lemma odd_of_prime_ne_two {p : ℕ} (hp : p.Prime) (h2 : p ≠ 2) : p % 2 = 1 :=
  Nat.odd_iff.mp (hp.odd_of_ne_two h2)

/-- The strict closed-form inequality for every class-(b) triple (all cases), from `ClassBNoNec`. -/
theorem F5IneqS_of_noNec (H : ClassBNoNec) {p q s α β γ : ℕ} (hp : p.Prime) (hq : q.Prime)
    (hs : s.Prime) (hpq : p ≠ q) (hps : p ≠ s) (hqs : q ≠ s) (hα : 1 ≤ α) (hβ : 1 ≤ β)
    (hγ : 1 ≤ γ) (hsum : p ^ α + q ^ β = s ^ γ)
    (hnot : ¬ ((α = 1 ∧ β = 1) ∨ (α = 1 ∧ γ = 1) ∨ (β = 1 ∧ γ = 1))) :
    F5IneqS (819 / 704) p q s α β γ := by
  by_contra hF
  have hN := nec_of_not_F5IneqS hp.pos hq.pos hs.pos hα hβ hγ hF
  by_cases h2p : p = 2
  · subst h2p
    have hq2 : q ≠ 2 := Ne.symm hpq
    have hs2 : s ≠ 2 := Ne.symm hps
    exact H α q β s γ ⟨hq, hs, hq2, hs2, hqs, hα, hβ, hγ, by omega, Or.inl hsum⟩ hN
  by_cases h2q : q = 2
  · subst h2q
    exact H β p α s γ ⟨hp, hs, h2p, Ne.symm hqs, hps, hβ, hα, hγ, by omega,
      Or.inl (by rw [← hsum]; ring)⟩ (nec_swap12 hN)
  by_cases h2s : s = 2
  · subst h2s
    exact H γ p α q β ⟨hp, hq, h2p, h2q, hpq, hγ, hα, hβ, by omega, Or.inr (Or.inr hsum)⟩
      (nec_swap12 (nec_swap23 hN))
  -- all odd: parity contradiction
  exfalso
  have h1 : p ^ α % 2 = 1 := by rw [Nat.pow_mod, odd_of_prime_ne_two hp h2p]; simp
  have h2 : q ^ β % 2 = 1 := by rw [Nat.pow_mod, odd_of_prime_ne_two hq h2q]; simp
  have h3 : s ^ γ % 2 = 1 := by rw [Nat.pow_mod, odd_of_prime_ne_two hs h2s]; simp
  omega

theorem classBIneqIIS_of_noNec (H : ClassBNoNec) : ClassBIneqIIS :=
  fun _ _ _ _ _ _ hp hq hs hpq hps hqs hα hβ hγ hsum hnot _ =>
    F5IneqS_of_noNec H hp hq hs hpq hps hqs hα hβ hγ hsum hnot

end R106.F5Top
