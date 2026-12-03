import R106.Fam1Tri

/-!
# `Fam1Hyp` and `Fam1HypS` from the F4 reduction (follow-up, 2026-12-02)

`F4Red` is the integer content of Proposition F4's reduction (with the strict-failure trigger
`¬ F36Strict`, which is implied by `¬ F36Good`): a prime power `p^e` (`e ≥ 2`) adjacent to a
product `r₁^{e₁} r₂^{e₂}` of two other prime powers, whose F3.6 bound is not strictly below
`819/704`, is one of 16 explicit tuples (8 triples, both orderings of `r₁, r₂`).

`fam1Hyp_of_red : F4Red → Fam1Hyp` and `fam1HypS_of_red : F4Red → Fam1HypS` are proved here from:
* the prime-member slice (exponent 1 of the prime power): F3.4 with `A = 1` (`crit_of_A_one`);
* the per-triple certificates of `Fam1Tri.lean`.
-/

namespace R106.Fam1Proof
open R106.GeomThree R106.TheoremSFull R106.Bridge R106.Top R106.Unique R106.Fam1Cert R106.F3

/-- The 16 exceptional tuples `(p, e, r₁, e₁, r₂, e₂)`. -/
def F4List : List (ℕ × ℕ × ℕ × ℕ × ℕ × ℕ) :=
  [(3, 2, 2, 1, 5, 1), (3, 2, 5, 1, 2, 1),       -- 1 + 9 = 10
   (5, 2, 2, 3, 3, 1), (5, 2, 3, 1, 2, 3),       -- 1 + 24 = 25
   (7, 2, 2, 1, 5, 2), (7, 2, 5, 2, 2, 1),       -- 1 + 49 = 50
   (2, 4, 3, 1, 5, 1), (2, 4, 5, 1, 3, 1),       -- 1 + 15 = 16
   (2, 5, 3, 1, 11, 1), (2, 5, 11, 1, 3, 1),     -- 1 + 32 = 33
   (2, 6, 5, 1, 13, 1), (2, 6, 13, 1, 5, 1),     -- 1 + 64 = 65
   (2, 6, 3, 2, 7, 1), (2, 6, 7, 1, 3, 2),       -- 1 + 63 = 64
   (2, 11, 23, 1, 89, 1), (2, 11, 89, 1, 23, 1)] -- 1 + 2047 = 2048

/-- **The F4 reduction (integer statement).** -/
def F4Red : Prop :=
  ∀ p e r1 e1 r2 e2 : ℕ, p.Prime → r1.Prime → r2.Prime → p ≠ r1 → p ≠ r2 → r1 ≠ r2 →
    2 ≤ e → 1 ≤ e1 → 1 ≤ e2 →
    (p ^ e + 1 = r1 ^ e1 * r2 ^ e2 ∨ r1 ^ e1 * r2 ^ e2 + 1 = p ^ e) →
    ¬ F36Strict ((e * p ^ (e - 1) : ℕ) : ℤ) ((e1 * r1 ^ (e1 - 1) * r2 ^ e2 : ℕ) : ℤ)
      ((e2 * r1 ^ e1 * r2 ^ (e2 - 1) : ℕ) : ℤ) →
    (p, e, r1, e1, r2, e2) ∈ F4List

lemma strict_of_good {A B B' : ℤ} (h : F36Strict A B B') : F36Good A B B' :=
  ⟨h.1, h.2.le⟩

/-- Prime-member slice, family (1a): `β = 1`, ratio `≤ 1`. -/
theorem sharp1_1a (q r s ρ σ : ℕ) (hq : q.Prime) (hr : r.Prime) (hs : s.Prime)
    (hqr : q ≠ r) (hqs : q ≠ s) (hrs : r ≠ s) (hρ : 1 ≤ ρ) (hσ : 1 ≤ σ)
    (hsum : 1 + q ^ 1 = r ^ ρ * s ^ σ) :
    SharpS 1 (linP 1 (q ^ 1) (r ^ ρ * s ^ σ) ![q, r, s]) (wP 1 (q ^ 1) ![q, r, s]) := by
  intro z u L1 Δ M lam hz hzK hWz hL1 hu hWu hΔ _hM hMmin hlam _hlammin
  have hB : 0 < ((ρ * r ^ (ρ - 1) * s ^ σ : ℕ) : ℤ) := by
    have := hr.pos; have := hs.pos; have : 0 < ρ := hρ; positivity
  have hB' : 0 < ((σ * r ^ ρ * s ^ (σ - 1) : ℕ) : ℤ) := by
    have := hr.pos; have := hs.pos; have : 0 < σ := hσ; positivity
  have hc := crit_of_A_one _ _ hB hB'
  have h := F3_family1a q r s 1 ρ σ hq hr hs hqr hqs hrs le_rfl hρ hσ hsum
    (by simpa using hc) z u L1 Δ M lam hz hzK hWz hL1 hu hWu hΔ hMmin hlam
  simpa using h

/-- Prime-member slice, family (1b): `σ = 1`, ratio `≤ 1`. -/
theorem sharp1_1b (q r s β ρ : ℕ) (hq : q.Prime) (hr : r.Prime) (hs : s.Prime)
    (hqr : q ≠ r) (hqs : q ≠ s) (hrs : r ≠ s) (hβ : 1 ≤ β) (hρ : 1 ≤ ρ)
    (hsum : 1 + q ^ β * r ^ ρ = s ^ 1) :
    SharpS 1 (linP 1 (q ^ β * r ^ ρ) (s ^ 1) ![q, r, s]) (wP 1 (q ^ β * r ^ ρ) ![q, r, s]) := by
  intro z u L1 Δ M lam hz hzK hWz hL1 hu hWu hΔ _hM hMmin hlam _hlammin
  have hB : 0 < ((β * q ^ (β - 1) * r ^ ρ : ℕ) : ℤ) := by
    have := hr.pos; have := hq.pos; have : 0 < β := hβ; positivity
  have hB' : 0 < ((ρ * q ^ β * r ^ (ρ - 1) : ℕ) : ℤ) := by
    have := hr.pos; have := hq.pos; have : 0 < ρ := hρ; positivity
  have hc := crit_of_A_one _ _ hB hB'
  have h := F3_family1b q r s β ρ 1 hq hr hs hqr hqs hrs hβ hρ le_rfl hsum
    (by simpa using hc) z u L1 Δ M lam hz hzK hWz hL1 hu hWu hΔ hMmin hlam
  simpa using h

lemma c1_lt : (1 : ℝ) < 819 / 704 := by norm_num

/-- Family (1a), non-exceptional exponent `β ≥ 2` with `¬ F36Strict`: the certificate list. -/
theorem sharp_1a_list (HR : F4Red) (q r s β ρ σ : ℕ) (hq : q.Prime) (hr : r.Prime)
    (hs : s.Prime) (hqr : q ≠ r) (hqs : q ≠ s) (hrs : r ≠ s) (hβ : 2 ≤ β) (hρ : 1 ≤ ρ)
    (hσ : 1 ≤ σ) (hsum : 1 + q ^ β = r ^ ρ * s ^ σ)
    (hng : ¬ F36Strict ((β * q ^ (β - 1) : ℕ) : ℤ) ((ρ * r ^ (ρ - 1) * s ^ σ : ℕ) : ℤ)
        ((σ * r ^ ρ * s ^ (σ - 1) : ℕ) : ℤ)) :
    ∃ c : ℝ, c < 819 / 704 ∧
      SharpS c (linP 1 (q ^ β) (r ^ ρ * s ^ σ) ![q, r, s]) (wP 1 (q ^ β) ![q, r, s]) := by
  have hmem := HR q β r ρ s σ hq hr hs hqr hqs hrs hβ hρ hσ (Or.inl (by omega)) hng
  simp only [F4List, List.mem_cons, Prod.mk.injEq, List.not_mem_nil, or_false] at hmem
  rcases hmem with ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ <;>
    first
    | (norm_num at hsum; done)
    | exact ⟨1, c1_lt, sharp_t10⟩ | exact ⟨1, c1_lt, sharp_t10s⟩
    | exact ⟨1, c1_lt, sharp_t50⟩ | exact ⟨1, c1_lt, sharp_t50s⟩
    | exact ⟨1, c1_lt, sharp_t33⟩ | exact ⟨1, c1_lt, sharp_t33s⟩
    | exact ⟨14 / 13, by norm_num, sharp_t65⟩ | exact ⟨14 / 13, by norm_num, sharp_t65s⟩

/-- Family (1b), `σ ≥ 2` with `¬ F36Strict`, other than `2047`: the certificate list. The
record `1 + 2047 = 2048` gives `SharpS (819/704)` only. -/
theorem sharp_1b_list (HR : F4Red) (q r s β ρ σ : ℕ) (hq : q.Prime) (hr : r.Prime)
    (hs : s.Prime) (hqr : q ≠ r) (hqs : q ≠ s) (hrs : r ≠ s) (hβ : 1 ≤ β) (hρ : 1 ≤ ρ)
    (hσ : 2 ≤ σ) (hsum : 1 + q ^ β * r ^ ρ = s ^ σ)
    (hng : ¬ F36Strict ((σ * s ^ (σ - 1) : ℕ) : ℤ) ((β * q ^ (β - 1) * r ^ ρ : ℕ) : ℤ)
        ((ρ * q ^ β * r ^ (ρ - 1) : ℕ) : ℤ)) :
    (q ^ β * r ^ ρ ≠ 2047 → ∃ c : ℝ, c < 819 / 704 ∧
      SharpS c (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s]) (wP 1 (q ^ β * r ^ ρ) ![q, r, s])) ∧
    SharpS (819 / 704) (linP 1 (q ^ β * r ^ ρ) (s ^ σ) ![q, r, s])
      (wP 1 (q ^ β * r ^ ρ) ![q, r, s]) := by
  have hmem := HR s σ q β r ρ hs hq hr (Ne.symm hqs) (Ne.symm hrs) hqr hσ hβ hρ
    (Or.inr (by omega)) hng
  simp only [F4List, List.mem_cons, Prod.mk.injEq, List.not_mem_nil, or_false] at hmem
  rcases hmem with ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ <;>
    first
    | (norm_num at hsum; done)
    | exact ⟨fun _ => ⟨1, c1_lt, sharp_t25⟩, sharpS_mono c1_lt.le sharp_t25⟩
    | exact ⟨fun _ => ⟨1, c1_lt, sharp_t25s⟩, sharpS_mono c1_lt.le sharp_t25s⟩
    | exact ⟨fun _ => ⟨1, c1_lt, sharp_t16⟩, sharpS_mono c1_lt.le sharp_t16⟩
    | exact ⟨fun _ => ⟨1, c1_lt, sharp_t16s⟩, sharpS_mono c1_lt.le sharp_t16s⟩
    | exact ⟨fun _ => ⟨1, c1_lt, sharp_t64⟩, sharpS_mono c1_lt.le sharp_t64⟩
    | exact ⟨fun _ => ⟨1, c1_lt, sharp_t64s⟩, sharpS_mono c1_lt.le sharp_t64s⟩
    | exact ⟨fun h => absurd (by norm_num) h, sharp_t2048⟩
    | exact ⟨fun h => absurd (by norm_num) h, sharp_t2048s⟩

/-- **`Fam1Hyp` from the F4 reduction.** -/
theorem fam1Hyp_of_red (HR : F4Red) : Fam1Hyp := by
  refine ⟨?_, ?_⟩
  · intro q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum hng
    rcases Nat.lt_or_ge β 2 with hβ1 | hβ2
    · obtain rfl : β = 1 := by omega
      exact sharpS_mono c1_lt.le (sharp1_1a q r s ρ σ hq hr hs hqr hqs hrs hρ hσ hsum)
    · obtain ⟨c, hc, h⟩ := sharp_1a_list HR q r s β ρ σ hq hr hs hqr hqs hrs hβ2 hρ hσ hsum
        (fun h => hng (strict_of_good h))
      exact sharpS_mono hc.le h
  · intro q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum hng
    rcases Nat.lt_or_ge σ 2 with hσ1 | hσ2
    · obtain rfl : σ = 1 := by omega
      exact sharpS_mono c1_lt.le (sharp1_1b q r s β ρ hq hr hs hqr hqs hrs hβ hρ hsum)
    · exact (sharp_1b_list HR q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ2 hsum
        (fun h => hng (strict_of_good h))).2

/-- **`Fam1HypS` from the F4 reduction.** -/
theorem fam1HypS_of_red (HR : F4Red) : Fam1HypS := by
  refine ⟨?_, ?_⟩
  · intro q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum hng
    rcases Nat.lt_or_ge β 2 with hβ1 | hβ2
    · obtain rfl : β = 1 := by omega
      exact strictS_of_sharpS c1_lt (sharp1_1a q r s ρ σ hq hr hs hqr hqs hrs hρ hσ hsum)
    · obtain ⟨c, hc, h⟩ := sharp_1a_list HR q r s β ρ σ hq hr hs hqr hqs hrs hβ2 hρ hσ hsum hng
      exact strictS_of_sharpS hc h
  · intro q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum h2047 hng
    rcases Nat.lt_or_ge σ 2 with hσ1 | hσ2
    · obtain rfl : σ = 1 := by omega
      exact strictS_of_sharpS c1_lt (sharp1_1b q r s β ρ hq hr hs hqr hqs hrs hβ hρ hsum)
    · obtain ⟨c, hc, h⟩ :=
        (sharp_1b_list HR q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ2 hsum hng).1 h2047
      exact strictS_of_sharpS hc h

end R106.Fam1Proof
