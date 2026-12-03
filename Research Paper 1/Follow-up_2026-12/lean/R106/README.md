# R106: Lean 4 checks for the R10.6 theory

> **V2 note.** This README is the one published with the original package (V1) and is kept unchanged below.
> For the V2 project (the Molossian theorem, build steps, resources and the list of headline theorems) read
> `REPRODUCE.md` first; `../../LEAN_STATUS.md` gives the full status.


Lean 4.36.0, Mathlib v4.36.0. Build with `lake build`. `lake env lean Axioms.lean` prints the
axioms each theorem uses; the output is saved in `AXIOMS.txt`.

All 80 theorems compile with no `sorry`, no `admit` and no `native_decide`. Each uses only
Lean's standard axioms (`propext`, `Classical.choice`, `Quot.sound`) or a subset of them.

A Lean proof shows that the Lean statement is true. It does not show that the Lean statement
says the same thing as the paper. That comparison still needs a human reader. The docstrings
give the paper's wording next to each statement. Status: pending human review.

## What is checked

| Paper | File | Lean theorems | What they prove |
|---|---|---|---|
| radical | `Rad.lean` | `rad_*`, `two_le_rad`, `le_rad_of_prime_dvd`, `primeFactors_rad` | basic facts about `rad` used below |
| §3.1 | `Dual.lean` | `W_eq_residual`, `L1_le_residual`, `sum_abs_residual`, `breakpoint_values`, `S_mul` | `W = ∑ r_p(t) x_p` on Λ; weak duality `L₁ ≤ ∑ \|r_p(t)\|` for every `t`; the closed form of `∑ \|r_p(t)\|`; its values at the breakpoints; `S(mn) = S(m) + S(n)` for coprime `m, n` |
| §3.2 | `Dual.lean` | `deviation_identity`, `deviation_nonneg`, `layer_bound` | identity (*); `d_p ∈ [0, 2N]`; consequence (a) |
| §3.3 Lemma V | `LemmaVGeneral.lean`, `LemmaV.lean` | `lemmaV`, `lemmaV_prime_power` | `abc/rad(abc) ∣ W(x)` for every `x ∈ Λ`, any number of primes; the prime-power case separately |
| §4 Theorem B | `Dual.lean` | `theoremB_algebra` | the last display of the proof (`= n! L*`), given Lemma 1, Lemma 2 and Minkowski as inputs |
| §5 Theorem A | `Dual.lean` | `theoremA_ratio` | `max(L*, λ₁) ≤ M ≤ 2 max(L*, λ₁)` from the two cases |
| §5 Theorem A′ | `Dual.lean` | `segment_contains_coset_point`, `theoremA'_core`, `section_halflength`, `theoremA'_ratio` | the one-dimensional step (a segment at least as long as the spacing contains a coset point); the section half-length; `M ≤ (3/2) max(L*, λ₁)` from the two cases |
| §5 Proposition G | `PropG.lean` | all 10 theorems | every claim: `Δ = 4`, `Λ₀ = ℤv₀`, `λ₁ = 2`, `M = 3`, `L₁ = 2` |
| §5 Proposition Q | `Dual.lean` | `propQ_ineq`, `propQ_branch`, `propQ_ratio` | the inequality `(1+3ρ)(1−ρ) ≤ (1+ρ)²`; `t₁` lies on the linear branch; the ratio form |
| §5 Lemma R | `ThreePrimes.lean` | `rho_one_forces_split`, `W_on_Lambda`, `dominance_forces`, `Lambda0_coords`, `Lambda0_classify`, `v0_norm_le`, `v0_norm_one`, `L1_le`, `L1_attained`, `Lstar_eq`, `delta_dvd` | `ρ = 1` gives `β = qm`, `γ = sm`; `W = cbm(x_q − x_s)` on Λ; dominance gives `α > pm`; the shape of Λ₀ and its generator, with norm `≤ α` and norm 1 when `pm = α`; `L₁ = 2cbm` (bound and attaining point); `L* = δ/2`; `p^(α−1−v_p(m)) ∣ δ` |
| §5 Theorem S | `ThreePrimes.lean`, `TheoremS.lean`, `LemmaVGeneral.lean` | `equality_forces`, `three_halves`, `theoremS_family1`, `theoremS_family2_p`, `theoremS_family2_s`, `exponent_split`, `exhaustion`, `gap_sub`, `gap_add`, `swap_symmetry` | family (1) cannot reach 3/2; for family (2) the arithmetic chain ends in a contradiction for `i₀ = p` and `i₀ = s`; the `a ↔ b` symmetry used for `i₀ = q` |
| §6 Lemma P | `LemmaP.lean` | `lemmaP`, `lemmaP_distance`, `lemmaP_point_exists` | `P ∣ x_P` on Λ₀ for any number of primes; the distance step `≥ P/2` |
| §10.1 Lemma D | `Dual.lean` | `lemmaD_weak` | the weak direction (both bounds on `y_j`) |
| §10.3 | `Appendix.lean` | `exact_list_sizes` | the exact count identity (a bijection) |
| §10.4 | `Appendix.lean` | `residual_a`, `residual_b`, `residual_b_value`, `residual_c`, `residual_c_log` | (a); (b) both directions and the value of `rad b`; (c) integer and logarithm forms |
| §10.5 | `Appendix.lean` | `quality_iff`, `radical_split` | quality `≥ q` ⇔ `rad ≤ c^(1/q)`; the radical split (A)/(B) with every inequality |

## What is not checked

- **Geometry of numbers.** Minkowski's second theorem is not in Mathlib. Lemma 1, Lemma 2, Theorem B and Corollary B′ are not formalised beyond the closing algebra.
- **Theorems A and A′ as statements about lattices.** The case split, and the facts that the section of K is a segment and that the lattice points on a line form one coset, are not formalised. Only the one-dimensional and ratio steps are.
- **Lemma E** (equality forces a rhombus) and the step from a rhombus to dominance plus `ρ = 1`.
- **Proposition Q's section-length formula** (the geometry). The algebra after it is checked.
- **The definitions of Δ and δ.** That `W(Λ) = Δℤ`, `Δ = cbm δ`, and that δ is the gcd of `x_q − x_s` over Λ, enter as hypotheses.
- **§3.1 strong duality** (`L₁ = min_t ∑ |r_p(t)|`).
- **§10.1 strong direction** (LP duality and basic solutions) and **§10.2** (the search theorem).
- **Corollary B′**, **Conjecture C** and every data claim.

So Theorem S as a whole is not machine-checked. Its arithmetic, from Lemma R's exponent
divisibility to the final contradiction, is checked. Its geometric reduction (Theorem A′,
Lemma E, the rhombus) is not.
