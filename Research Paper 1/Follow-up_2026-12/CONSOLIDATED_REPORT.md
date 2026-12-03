# Consolidated report: follow-up 2026-12 (V2) to the R10.6 Zenodo package

**Dates.** 2026-12-01 → 2026-12-02 (overnight).

**This is separate, versioned follow-up material.** The published Zenodo package is unchanged.

**Detail files:**

| File | Contents |
|---|---|
| `LEAN_STATUS.md` | the Lean formalisation |
| `F1_F2_ratio_one.md` | new written proofs (F1, F2) |
| `F3_family1_reduction.md` | exact reduction of family 1 (F3) |
| `COMPUTATIONS.md` | runs and validations |
| `REFEREE_REPORT.md` | an adversarial review, classified by severity |
| `F4_family1_supremum.md` | the family-1 supremum (F4) |
| `F5_theoremA2_classb.md`, `F5_AUDIT.md` | Theorem A″, the class-(b) reduction, and its independent audit |
| `F6_gap_and_uniqueness.md` | second-largest ratio 14/13 (gap), uniqueness of 2048, family constants |
| `certs/` | independent exact certificates in PARI/GP (COMPUTATIONS §5–6) |
| `lean/R106/` | snapshot of the follow-up Lean files (Top, ClosedF2, Prim, Attain, …) |

**Update 2026-12-02 (afternoon).** F4 is machine-checked: `Fam1Hyp` and `Fam1HypS` are theorems
(`Fam1Red.lean`, commit `e716f9f`, standard axioms). `c₃ = 819/704` with optimality and the unique extremizer
2048 is now `R106.Fam1Red.c3_full_classBS`, which is conditional on **one** hypothesis only,
`ClassBIneqIIS` (strict F5 closed-form inequality, class (b), case (ii)). That hypothesis is the sole
remaining obligation for the unconditional result; see `LEAN_STATUS.md`.

## Principal result

**The Molossian Sharp Three-Prime Extremal and Gap Theorem.** For coprime positive integers `a + b = c` with exactly three primes dividing `abc`
(ω = 3), let ρ = `M / max(Δ/L₁, λ₁)` (Pasten derivation norms; any ordering of the three primes).
The theorem consists of four principal findings:

1. **Universal optimal bound: `819/704`.** Every such triple has ρ ≤ 819/704, and no smaller constant
   works (`c₃ = 819/704`).
2. **Unique global extremizer: `1 + 2047 = 2048`.** ρ = 819/704 holds only there (in either order of
   `a, b`); every other triple has ρ < 819/704.
3. **Optimal secondary bound: `14/13`.** Every triple other than `1 + 2047 = 2048` has ρ ≤ 14/13, and
   no smaller constant works.
4. **Unique secondary extremizer: `1 + 64 = 65`.** Apart from `2048`, ρ = 14/13 holds only there (in
   either order); every other triple has ρ < 14/13.

Status: machine-checked **unconditionally** in Lean 4 + Mathlib, standard axioms only (`propext`,
`Classical.choice`, `Quot.sound`). Parts 1–2: `R106.F5Done.c3_full`, `R106.F5Done.not_strict_2048`;
parts 3–4: `R106.F6Done.gap13`, with optimality of `14/13` stated as `R106.F6Attain.not_sharp_65_all` (every `c0 < 14/13` fails at `65`); failures at `65` and `2048` under every ordering:
`R106.F6Attain.not_strict_65_all`, `not_sharp_2048_all`, `not_strict_2048_all`. Written proofs: F4, F5
(parts 1–2) and F6 (parts 3–4). Not yet read by a mathematician. (Earlier sections of this material
refer to these results as `c₃ = 819/704`, Corollary F6.2 and Theorem F6.1.)

**Headline status (2026-12-02, afternoon; superseded by the principal result above).**

| Claim | Status |
|---|---|
| `819/704 ≤ c₃ ≤ 3/2` | **fully machine-checked** (Lean, standard axioms) |
| `c₃ = 819/704`, attained only at `1 + 2047 = 2048` | written reductions (F4, F5 §3) + exact computation; in Lean **conditional on exactly two named hypotheses**, `Fam1Hyp` (F4's finite set) and `ClassBIneq` (a pure inequality between closed forms for class-(b) triples): `R106.ClosedF2.c3_eq_ineq` (file `Attain.lean`); weaker second hypothesis `ClassBIneqII` (case (ii) only): `c3_eq_ineq_ii`; "only at 2048": in Lean conditional on the strict hypotheses `Fam1HypS`, `ClassBHypS` (`R106.Unique.c3_unique`), or with the arithmetic strict class-(b) hypothesis `ClassBIneqIIS` (`c3_unique_ineq`) |
| second-largest ratio is `14/13`, only at `1 + 64 = 65` | written reductions at δ = 1/13 + exact computation (F6); not machine-checked |
| every class-(b) triple has ratio `< 26/25` | written reduction at δ = 1/25 + computation; every computed class-(b) ratio is 1 (observation, not proved) |

## 1. New proven results (written proofs; not yet read by a mathematician)

- **Proposition F1.** Family 1 (`a = 1`), where the prime-power member is a prime:
  `M = max(L*, λ₁)`, so the ratio is 1.
- **Proposition F2.** Family 2 (`a, b, c` all prime powers), with at least two of them primes:
  `‖v₀‖ ≥ 2L*`, so by Theorem A′ the ratio is 1. (Shorter, machine-checked route: such a triple
  has `M = 1`, see `F2.lean`.)
  - Along the way, closed forms for `v₀`, `Δ` and `L₁` in family 2.
- **Proposition F3 (family 1, any exponent).** An exact reduction of `M` to a two-variable
  problem over the numerical semigroup `⟨b₁, b₂⟩`. Consequences:
  - an explicit ratio-1 criterion `K₀ ≤ max(g′, m)`, which contains F1;
  - ratio > 1 forces `A′ ≥ m² + B` (the `p`-part must dominate);
  - **`ratio ≤ 1 + b₁b₂/max(A′, Bm, Bg′) < 3/2` for every family-1 triple**, a second proof of
    Theorem S for family 1, independent of the published and Lean proofs;
  - in the regime `A′ ≥ B·max(g′, m)`, the exact value `ratio = 1 + j*/A′`. It gives
    `819/704` for `1 + 2047 = 2048` and `14/13` for `1 + 64 = 65` (via the F3.5 bound), matching the computations.
  - F3 is a written proof by an AI, asserted claim by claim on every family-1 triple checked (COMPUTATIONS §4).
- **Proposition F4 (the family-1 supremum; `F4_family1_supremum.md`).** For every family-1
  triple, **ratio ≤ 819/704, with equality only for `1 + 2047 = 2048`**. Proof: F3.6
  (machine-checked) forces `δA′ ≤ b₁b₂` and `m ≤ ρ·min(b₁, b₂)` (`δ = 115/704`); elementary
  arithmetic of the exponents then confines `p^e` to an explicit finite set (for `p` odd one
  of `r₁, r₂` is 2, and `p^{e−1} ≤ 125.4·e₂²`; for `p = 2`, `e ≤ 14`). The 608 family-1 triples in that
  set were all solved exactly by two independent methods (0 disagreements). So the supremum
  over family 1 is exactly `819/704` and is attained. Written reduction + exhaustive computation;
  the reduction is not machine-checked. **Consequence:** `c₃ = 819/704` for ω = 3 follows once
  family 2 class (b) (at most one prime member) is shown to have ratio ≤ 819/704.
- **Theorem A″ and family 2 class (b) (`F5_theoremA2_classb.md`).** A″ sharpens A′ in case (ii)
  (machine-checked). With the family-2 closed forms it gives `ratio ≤ min(1/t + c, 1 + ct)`, and
  `ratio ≥ 819/704` then forces arithmetic conditions that confine class (b) to an explicit finite
  set (written reduction, subclasses B1–B3, no Diophantine finiteness theorem used). All 4,373
  class-(b) triples in that set were found by exact enumeration; on all of them the A″ bound is
  `≤ 47/45 < 819/704` (and the solver gives ratio exactly 1).
- **Theorem (c₃ = 819/704).** Combining Classify, F2, F4, F5 and `Record.lean`: **for ω = 3 the best
  constant in Theorem S is `819/704`, attained only at `1 + 2047 = 2048`.** Status: the ingredients
  A″, F2, F3.6, Classify and the record are in Lean; the family-2 closed forms, the F4 reduction
  and the F5 class-(b) reduction are **written proofs** (F5 independently audited by another AI
  instance: no critical issue; S2 gaps fixed, `F5_AUDIT.md`); the two finite evaluations are exact
  computations. **Not machine-checked as a whole, and not read by a mathematician.**
  *Update:* the family-2 closed forms are now machine-checked (`ClosedF2`, `Prim`, `Attain`), so
  what remains outside Lean is exactly F4's reduction (`Fam1Hyp`) and F5 §3–4 (`ClassBIneq`); see §3.
  Both finite sets were re-evaluated by an independent PARI/GP certificate (COMPUTATIONS §5).
- **Theorem F6.1 (gap; `F6_gap_and_uniqueness.md`).** Every ω = 3 triple other than
  `1 + 2047 = 2048` has ratio `≤ 14/13`, with equality only at `1 + 64 = 65` (gap `791/9152`).
  Proof: the F4 and F5 §3 reductions rerun at δ = 1/13 (each δ-dependent step re-checked; one prose
  step of F5 B1-B, `s < p²`, fails at δ = 1/13 for `p ∈ {3,5}` but the enumeration does not use it).
  Family 1: 2,812 triples, two solvers, 0 disagreements. Class (b): 95,020 triples, max closed-form
  A″ bound 47/45 < 14/13. **Corollary F6.2:** ratio = c₃ only at 2048.
- **Status.** F1 is now **machine-checked in Lean** (`F1.lean`, standard axioms only; see §2), F2's conclusion too (`F2.lean`, `M ≤ 1 ≤ λ₁`; the written criterion proof is not formalised), and so is F3's ratio-1 criterion F3.4 (`F3.lean`); with `Exact.lean` all three are machine-checked as the equality ratio = 1 for the true `Δ`, `L₁`. Also checked: F3's explicit bound F3.6 (`F3b.lean`, `M ≤ (1 + b₁b₂/Y)·max(Δ/L1, lam)` for every family-1 triple, no hypothesis). F2's criterion proof and closed forms, and F3.1–F3.2, F3.5, F3.7, are written proofs by an AI, consistent with all the data (§4).
  Nobody else has checked them.

## 2. Fully machine-checked results (Lean 4 + Mathlib)

**Theorem S for every ω(abc) = 3 coprime triple: `R106.Omega3.theoremS_omega3'`.**

- **Coverage.** Any enumeration of the three primes, either order of `a, b`, on the actual
  integer plane, with Pasten's formulas for `lin` and `w`.
- **Main new pieces, formalised tonight:**
  - Theorem A′ as a lattice statement;
  - minimisers exist;
  - the equality configuration is excluded in each family;
  - the bridge from Pasten's formula to the per-family vectors;
  - the classification of ω = 3 triples;
  - invariance under permuting the primes and swapping `a, b`.
- **Checks.**
  - `#print axioms` gives only `propext`, `Classical.choice`, `Quot.sound`.
  - There are no `sorry`, `admit`, `native_decide` or `axiom`.
  - There are 313 declarations (235 at the first report; since then `Top`, `ClosedF2`, `Prim`, `Attain`, the case-(ii) refinement, and `Unique`).
- **Non-vacuity (new, machine-checked):** `NonVacuity.theoremS_omega3_nonvacuous`. For every
  ω = 3 triple and ordering, values meeting all of Theorem S's hypotheses exist, so the theorem
  is never vacuous. Standard axioms only.
- **Follow-up propositions in Lean.** `F1.lean` (F1), `F2.lean` (F2: two prime members in family 2
  give `M ≤ 1 ≤ lam`, all `Δ, L1`; `AXIOMS_F2.txt`) and `F3.lean` (F3.4: for every family-1
  triple with any exponents satisfying the decidable criterion `crit`, `M ≤ max(Δ/L1, lam)`;
  F1 is the special case `crit_of_A_one`). Up to `c ≤ 10^5`, 3,103 of the 3,106 family-1 triples
  satisfy `crit` (computed by `fam1red.py`). `F3b.lean` (F3.6, unconditional: for every
  family-1 triple, any exponents, `M·Y ≤ (Y + b₁b₂)·max(Δ/L1, lam)` with `Y = max(A′, Bm, Bg′)`).
  This is a second, machine-checked route to a family-1 bound below 3/2 that does not use the
  Theorem S proof. Standard axioms only (`AXIOMS_F1.txt`, `AXIOMS_F3.txt`, `AXIOMS_F3b.txt`).
- **"Ratio = 1" as an equality (new, machine-checked): `Exact.lean`.** `lower_half` proves the
  elementary half (E1)+(E2) for every plane: if `L1` is the true maximum of `W` on the section
  and `Δ` the true generator of `W(Λ)`, then `max(Δ/L1, lam) ≤ M`. Combined with the upper
  halves above, `F1_exact_1a/1b`, `F2_exact` and `F3_exact_1a/1b` state `M = max(Δ/L1, lam)`
  exactly (with the true `Δ`, `L₁`), so F1, F2 (two prime members) and F3.4 are now
  machine-checked as **equalities**, not only upper bounds. Standard axioms only (`AXIOMS_Exact.txt`).
- **The record triple, exactly (new, machine-checked): `Record.ratio_record`,
  `Record.no_better_constant`.** For `1 + 2047 = 2048`, with Pasten's `lin`, `w`, Lean
  certifies each quantity as attained and optimal: `Δ = 11264` (generator of `W(Λ)`),
  `L₁ = 112` (maximum on the section), `M = 117`, `λ₁ = 89`. So the ratio is exactly
  `819/704`, and no constant `c < 819/704` can replace `3/2` in Theorem S. With
  `theoremS_omega3'` this gives, fully machine-checked: **the best ω = 3 constant `c₃` satisfies
  `819/704 ≤ c₃ ≤ 3/2`.** (Theorem S's strict `<` holds per triple; for the supremum it gives `≤`.)
  The finite arithmetic is by `omega`, after an explicit lattice basis. Standard axioms only
  (`AXIOMS_Record.txt`).
- **Caveat.** Whether the Lean definitions say what the paper says needs one human reading.
  See REFEREE_REPORT M2.

## 3. Conditionally verified results

- **`c₃ = 819/704` in Lean, conditional: `R106.ClosedF2.c3_eq_ineq (H1 : Fam1Hyp) (H2 : ClassBIneq)`** (file `Attain.lean`),
  and the sharper `c3_eq_ineq_ii (H1 : Fam1Hyp) (H2 : ClassBIneqII)`. Uniqueness, conditional:
  `R106.Unique.c3_unique (H1 : Fam1HypS) (H2 : ClassBHypS)`, which gives the STRICT bound for every triple other than
  `{a, b} = {1, 2047}` (file `Unique.lean`; strict analogues of the hypotheses; F6 on paper; standard axioms). `c3_unique_ineq (H1 : Fam1HypS)
  (H2 : ClassBIneqIIS)`: the same, with the class-(b) hypothesis reduced to the strict closed-form inequality
  (case (ii) only), which the GP certificate meets on all 4,373 F5 candidate triples (max 47/45).
  For every ω = 3 triple, every prime ordering and both orders of `a, b`, `M′ ≤ (819/704)·max(Δ/L1, λ₁)`
  for all admissible `Δ, L1`; and no smaller constant works (unconditional, via `Record`).
  - `Fam1Hyp`: family-1 triples whose F3.6 bound exceeds 819/704 satisfy the sharp bound — F4's
    finite set (608 triples, two solvers + GP).
  - `ClassBIneq`: for every class-(b) triple, the closed-form A″ inequality `F5Ineq (819/704)` — F5
    §3–4 (4,373 region triples, GP max 47/45; an independent auditor re-derived it on all 15,715
    class-(b) triples with `c ≤ 10^9`, max 47/45).
  - Machine-checked on the way: family-2 closed forms, `gcd(v₀) = 1` (`v0_primitive`), attainment of
    `Δ_cf` (`delta_attained`), the case split, classification, F2, F3.6, A″. Standard axioms only;
    313 declarations; 0 `sorry`/`axiom`/`native_decide`.
  - Fresh read-only audit (2026-12-02): no critical or major finding; the two hypotheses are the only
    ones, pure arithmetic, non-vacuous; two stale LEAN_STATUS sentences fixed. Remark: `ClassBIneq` is
    asked for every class-(b) triple although the proof uses it only in case (ii).
  - **Case-(ii)-only refinement (2026-12-02, ~02:30):** `ClassBIneqII` asks for `F5Ineq (819/704)` only for class-(b) triples satisfying `CaseIIP` (every lattice point with `W ≠ 0` strictly longer than the closed-form `v₀`), the only case where Theorem A″ is used. `classBIneqII_of_ineq : ClassBIneq → ClassBIneqII`, so it is weaker (implied by `ClassBIneq`), and `c3_eq_ineq_ii (H1 : Fam1Hyp) (H2 : ClassBIneqII)` has the same conclusion as `c3_eq_ineq`. `classBIneqII_of_noCaseII` shows it would also follow from "case (ii) never occurs in class (b)" (observed on every swept triple, see COMPUTATIONS §4, but not proved). To do this, `sharpS_of_A2data`, `sharp_family2_core` and `sharp_family2_of_closed` (in `ClosedF2.lean`) were generalised to `_ii` versions; the old theorems are kept with unchanged statements as one-line corollaries.

- **Statements for r ≥ 4 are formalised only in their final algebra.** These are Theorem B,
  Corollary B′, Lemmas 1–2 and Proposition Q's section formula. They are conditional on
  geometry-of-numbers inputs (Minkowski's second theorem, covering radius) that Mathlib lacks.

## 4. Computational contributions (exact arithmetic, run on the user's machine)

- **The ratio for ω = 3, from an independent implementation (`r3sweep.py`).**
  - The implementation was validated against three independent sources with 0 mismatches.
    It also reproduces the published family-2 census at `10^7` exactly: 1,306,186 triples,
    case (ii) 0.
  - It covered:
    - family 1 with prime-power member `≤ 10^8`: 963,159 triples;
    - family 1 with prime-power member a higher power, up to `10^30` (with the stated limits
      on `s`): 385,449 triples;
    - family 2, all triples with `c ≤ 10^8`: 11,178,238 triples, case (ii) 0, ratio > 1: 0;
    - family 2 class (b) (at most one prime member; the only family-2 class F2 leaves open),
      complete for `c ≤ 10^16`: 24,142,729 triples, case (ii) 0, ratio > 1: 0;
    - family 1, targeted S-unit search (`fam1s.py`): `N = r₁^{e₁}r₂^{e₂}` with `N ≤ 10^40`
      (primes `≤ 2000`), `≤ 10^100` (primes `≤ 100`), `≤ 10^20` (primes `≤ 20000`): 55,208
      triples, 0 cross-check failures; see COMPUTATIONS §4.
- **Result.** Over all of these, **ratio > 1 occurs only for `1 + 64 = 65` (1.0769) and
  `1 + 2047 = 2048` (1.1634)**. Both are in family 1 with a prime-power member of exponent
  ≥ 2.
- **F2's closed forms** match direct computation on 157,422 triples.
- **Corollary B′ rerun** of the 482 rows the published run left at the budget, with a 50× larger
  node budget: **finished, 0 violations** (holds 383, still at budget 99; COMPUTATIONS §4). Rows
  that hit the budget are untested, not passed.
- **Independent PARI/GP certificate** (`certs/`): exact ratio from the raw triple only (kernel by
  `matkerint`, complete exact enumeration of minima). Reproduces the F4 set (608) and the F5 region
  (4,373) exactly, and certifies 14/13 at 65 and 819/704 at 2048.
- **Gap reruns at δ = 1/13** (COMPUTATIONS §6). `fam1red check 3·10^6` finished (46,978 triples, 0 bad,
  ratio > 1 only at 65 and 2048). `pp 10^14` and `pp 10^30` were still running at freeze time; interim
  output shows only 65 and 2048.

## 5. Refuted conjectures and failed approaches

These were all refuted or abandoned before tonight, and are kept on record:

- **Constants.** The constants "ratio ≤ 2 for all rows" and "≤ 1.1 for 90 % of rows" are
  refuted for r ≥ 4. The largest r = 4 ratio seen is 1058.
- **The circular lower-bound count** (`λ₁ = min(M, λ₁(Λ₀))`) was withdrawn in commit `71788ce`.
- **The old certificate checker** missed witnesses beyond slice `K + 1`. Its output is kept as
  `cert_check_oldchecker_INVALID.tsv`; the fix is in commit `ad7a360`.

From tonight:

- **The layer method for M** (`solve`) is too slow for the family-2 sweep. It was replaced by
  Lagrange reduction (`solve_fast`), and the two were cross-validated on 4,215 triples.
- **The first ratio sweep** had a logging bug. It is superseded by `run2/`.
- **The first family-2 `10^8` launch** died silently and was relaunched.
- **A constant below 3/2 for ω = 3.** *(Superseded: now `c₃ = 819/704` via F4 + F5, written proofs, §1.)* Earlier status: proved for family 1 (F4: `≤ 819/704`, sharp); open for
  family 2 class (b). The data point to about
  1.164 (`819/704`, attained at `1 + 2047 = 2048`; the lower bound `c₃ ≥ 819/704` is now
  machine-checked, §2). For family 1, F4 now gives the sharp uniform bound `819/704`; finiteness of the ratio > 1
  coincidences `A′ ≥ m² + B` was not proved (only ratios `≥ 819/704` are controlled). Family 2 class (b) (at most one prime member)
  had no proof at that point; only the fam2b sweep (complete to `c ≤ 10^16`, no ratio > 1).
- **The criterion `‖v₀‖ ≥ 2L*` cannot settle class (b).** F2's route fails there: `2 + 25 = 27` has
  `t = ‖v₀‖/L* = 5/3 < 2`. The F5 proof replaces it with A″ and the window conditions.
- **The first class-(b) self-test at δ′ = 1/50** aborted: the B1-B pinning lemma is false below
  δ′ ≈ 1/26, so the test only exists at δ′ = 1/25, where its target set has one triple (weak).
- **First δ = 1/13 family-1 run** checked `2^e` only to `e = 25` (a cap tuned to δ = 115/704); kept,
  superseded by v2 (`e ≤ 32`), same result.
- **A″ equality cases.** No characterisation was found; only sharpness on random planes (stress test)
  is known. Not claimed. (V2: sharpness is now backed by an exact witness, `lin = (−1, 1, 3)`, `w = (−6, 6, −3)`,
  `M = 2 = L* + σ₁σ₂/(σ₁+σ₂)`, hand-checked; see `F5_theoremA2_classb.md`. The *characterisation* of
  equality remains open and is not needed by any V2 theorem.)
- **Unconditional uniqueness in Lean.** Not attempted (needs F4/F5/F6 formalised); the conditional form is done (`c3_unique`, `c3_unique_ineq`, §3).

## 6. Limitations

- **Checking.** Every proof and computation here was produced and checked by an AI.
  Mathematicians have not reviewed any of it.
- **Lean.**
  - Statement faithfulness has not been checked by a human.
  - Nothing for r ≥ 4 depends on geometry-of-numbers input proved in Lean.
- **Sweeps.** They are finite and limited per family, as stated in COMPUTATIONS.md. The
  family-2 `10^8` run had no checkpoint (it completed).
- **Not done:** the optional recheck of 11 slow certificates and 5 timeout rows.

## 7. Items needing literature review

- **Theorem A″.** Whether this two-coordinate sharpening of A′ is in the restricted-minima literature.
- **Class (b).** The equations `|p^e − s^f| = 2`, `2^k ± p^e = s^f` are Pillai/Catalan-type; F5 only
  bounds them under (N1)/(N2). A human should check that the elementary bounds don't duplicate or
  contradict known results (e.g. Bennett's work on `|a^x − b^y| = c`).
- **Family 2.** Whether its closed forms (`Δ`, `L₁`, `v₀`) are already in
  L-M §5 or in Pasten.
- **Theorem A′ and Corollary B′.** Their relation to Henk–Thiel restricted successive minima
  and to Kannan–Lovász covering-radius bounds. The earlier review rates their novelty low.
- **Lemma R.** Whether it, or the rhombus classification, appears anywhere. The earlier
  review rates it plausibly new but narrow.
- **F3.3** is the elementary Frobenius bound for a two-generator numerical semigroup, and F3.7
  uses the least semigroup element in a residue class (Apéry-set material). Cite; do not claim.
- **F3 as a whole**: whether the family-1 reduction is in L-M §5 or Pasten.
- **The a = 1 splitting** is L-M Prop. 5.2. Lemma V is L-M Lemma 4.1. Credit is to be given,
  not claimed.

## Update 2026-12-02 (evening): F5 formalized; c₃ = 819/704 and its unique extremizer are unconditional

**Headline (machine-checked, no hypotheses).** `R106.F5Done.c3_full` together with
`R106.F5Done.not_strict_2048` (`R106/F5Final.lean`):

- the non-strict bound `SharpS (819/704)` holds for every coprime ω = 3 triple and every ordering of
  its primes;
- for every `c0 < 819/704` some triple fails `SharpS c0`;
- `StrictS (819/704)` holds for every triple other than `1 + 2047 = 2048`;
- `StrictS (819/704)` fails at `1 + 2047 = 2048`, so the constant is attained there and only there.

`c₃` is the best constant for the `≤`-form. For the strict `<`-form the infimum 819/704 is not attained.

**Axioms** (`AxF5.lean`, `AXIOMS_F5.txt`): `c3_full`, `not_strict_2048`, `classBIneqIIS` and `pieces`
depend only on `[propext, Classical.choice, Quot.sound]`. No `sorry`, custom axiom, `native_decide`,
`implemented_by`, `extern` or `ofReduceBool` appears anywhere in `R106/*.lean`. The finite checks use
`decide +kernel`, which is the standard kernel with GMP-backed `Nat`.

**Clean build.** All R106 build outputs were deleted; Mathlib's were kept and nothing was fetched. Then
`lake build R106` ran: exit 0, 1012 s wall, 18,350 jobs. Toolchain `leanprover/lean4:v4.36.0`, Mathlib
rev `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`. Log: `lean/build_logs/clean_build_2026-12-02.log`.
After a docstring-only edit to `F5Final.lean`, an incremental rebuild also succeeded.

**F5 structure.**

| File | Content |
|---|---|
| `F5Glue` | failure of the closed-form inequality implies the integer conditions `Nec` |
| `F5Sym` | symmetries of `Nec` and per-member real forms |
| `F5Base` | `K ≤ Kb`, canonical class (b) `CB` |
| `F5Top` | `ClassBNoNec → ClassBIneqIIS` by parity, with no case-(ii) hypothesis |
| `F5Split` | ten case Props and an exhaustive assembly |
| `F5Kit` | exact Boolean `necB` |
| `F5B1A`, `F5B1BC`, `F5B2`, `F5B3eq`, `F5B3a`, `F5B3bi`, `F5B3bii` | the ten cases |
| `F5Final` | assembly and headline theorems |

**Where the Lean proofs differ from F5 §3.** In every case the statements are the fixed F5Split Props;
only bounds and boxes differ.

- **B1A:** `Q ≤ 5`, `e ≤ k ≤ 20` (doc `k ≤ 19`).
- **B1B:** `k ≤ 40`, `e ≤ 26`, as in the doc. The "pinning" step is not used; instead about 120k kernel
  cells are filtered by the proved guard `115eQ ≤ 589P`.
- **B1C:** `k ≤ 12`, `P ≤ 65`, as in the doc. The doc's `T² ≥ k²/4` is proved as `2T ≥ k`.
- **B2:** looser bounds than the doc.
  - B2a: `e, f ≤ 10` (doc 12).
  - B2b: `e, f ≤ 13` (doc 18).
  - B2c: `e ≤ 15`, `f ≤ 76`, `P` cap 436, with a monotone cap certified in the kernel (doc `e ≤ 8`, `p ≤ 233`).
- **B3eq:** elementary cofactor and mod arguments. The second Catalan-type fact in the doc is not
  needed. The only triple is `9 + 16 = 25`, which fails `Nec`.
- **B3a:** `e, f ≤ 20`, `k ≤ 31`, `Q ≤ 20`, with exact `Kb` guards. The doc's `2.14e8` member cap is not used.
- **B3bi:** `k ≤ 124` (doc 159), `e ≤ 20`, `f ≤ 23`.
  - 490 triples have a nonempty interval (doc 522). The largest `k` that actually occurs is 49.
  - 104,020 kernel cells; about 73 s of kernel time.
- **B3bii:** `e ≤ 26`, `k ≤ 71` for `e ≥ 5`, `115f < 589e`, `P ≤ 2309` (as in the doc).
  - 187 pairs have a nonempty range (doc 183), because the `Kb` bound is used only from `e ≥ 5`.
  - 34,599 cells.
- **All boxes:** composite members are never excluded, since there is no primality test in the boxes. No
  cell needed a divisor witness: `necB` is false on every candidate reached. Every Lean box was first
  mirrored in Python with an exact port of `Nec`.

**Independent fidelity audit** (a separate agent with no access to our conclusions; read-only). It
covered:

- the definitions against Pasten (arXiv 2106.16165) and R10.6 §0;
- the admissible-value slack in `BoundS` (equivalent for the upper bound, harmless for optimality,
  sound for uniqueness and attainment);
- nonvacuity (`NonVacuity.theoremS_omega3_nonvacuous`, Record witnesses);
- the quantifier structure;
- axiom integrity;
- exhaustiveness of the F5 case split.

Verdict: faithful, no critical or moderate findings. The minor points were:

- the ≤/< wording (now documented);
- the missing axiom printout for the headline (now `AxF5.lean`);
- stale "conditional" docstrings in the older files `Top.lean` and `Unique.lean`. These describe the
  conditional intermediate theorems, which remain correct as stated. Those files are left unchanged.

This audit was done by AI agents and is no substitute for a human referee.

**Unresolved obligations (explicit).**

1. **F6 (the 14/13 gap and the family constants)** is not formalized. Two pitfalls are already known:
   - At δ = 1/13, `2 + 25 = 27` satisfies `Nec`, so the F5 pattern "`necB` false everywhere" cannot
     close class (b). It needs an exact closed-form evaluator for the surviving cells (47/45 < 14/13).
   - The F4 Lean files are specialized to 819/704, and family 1 at δ = 1/13 reaches `p ≤ 330067` for
     `e = 2`.
2. The completeness test in the δ = 1/13 audit is weak, with only one target triple.
3. Equality in Theorem A″ and strict weakness of the case-(ii) refinement are not investigated; they
   are deferred by the directive.
4. Everything listed under "Still not formalised" above (r ≥ 4 geometry of numbers, etc.) is unchanged.

## Update 2026-12-02 (night): F6 formalized; the 14/13 gap theorem is unconditional

**Headline (machine-checked, no hypotheses).** `R106.F6Done.gap13 : Gap13` (`R106/F6Final.lean`).
For every coprime `a + b = c` with exactly three primes dividing `abc` and every ordering `P` of
those primes (injective, range exactly `(a*b*c).primeFactors`):

1. `StrictS (14/13)` holds unless `(a, b)` is `(1, 64)`, `(64, 1)`, `(1, 2047)` or `(2047, 1)`;
2. `SharpS (14/13)` holds unless `(a, b)` is `(1, 2047)` or `(2047, 1)`;
3. `StrictS (14/13)` fails at `(1, 64)` for the orderings `![2,5,13]` and `![2,13,5]`, so with item 2
   the ratio there is exactly `14/13` (`Record65.lean`: `L₁ = 18`, `Δ = 192`, `M = 14`, `λ₁ = 13`);
4. `SharpS (14/13)` fails at `(1, 2047)` with ordering `![23,89,2]` (ratio `819/704`, `Top.c3_lower`).

Items 3–4 are stated only for the listed orderings. `triple65_ok` checks that `1 + 64 = 65` meets all
side conditions of items 1–2, so the exclusion of 65 is not vacuous. With `F5Done.c3_full`: the two
largest ratios over ω = 3 are `819/704` (only at 2048) and `14/13` (attained at 65; every other triple
other than 2048 is strictly below).

**Axioms** (`AxF6.lean`, `AXIOMS_F6.txt`, produced after the clean build): `gap13`, `classBNoBad13`,
`pieces`, `triple65_ok`, `fam1HypS13`, `sharp65`, `f4Red13`, `not_strict_65`, `not_strict_65s`,
`c3_full`, `not_strict_2048` all depend only on `[propext, Classical.choice, Quot.sound]`. No `sorry`,
custom axiom, `native_decide`, `implemented_by`, `extern`, `unsafe`, `opaque`, `csimp`, `ofReduceBool`
or `trustCompiler` appears in `R106/*.lean`. Finite checks use `decide +kernel`.

**Clean build.** All R106 build outputs deleted (Mathlib's kept, nothing fetched), then
`lake build R106`: exit 0, 1235 s wall, 18,374 jobs, toolchain `leanprover/lean4:v4.36.0`, same Mathlib
rev as before. Log: `lean/build_logs/clean_build_F6_2026-12-02.log`. A docstring-only edit to
`F6Final.lean` (narrowing the wording of items 3–4) was then rebuilt incrementally, exit 0.

**F6 structure.**

| File | Content |
|---|---|
| `F6Glue` | `Nec13`, `IneqN`, `Bad13 := Nec13 ∧ ¬IneqN`; failure of `F5IneqS (14/13)` gives `Bad13`; symmetries; real forms |
| `F6Split` | `ClassBNoBad13`; parity reduction to `F5IneqS (14/13)`; ten case Props and assembly; exact Boolean `badB` with `badB_false` |
| `F6Gap` | conditional assembly `strict13_of` / `sharp13_of` (copy of `Unique.boundS_lt_gen` with the extra exclusion of 65) |
| `Record65` | `not_strict_65`, `not_strict_65s` (explicit witnesses and minimality) |
| `F6B1`, `F6B2`, `F6B3a`, `F6B3bi`, `F6B3bii` | the ten class-(b) cases at δ = 1/13 |
| `F6Tri` | 18 new `SharpS 1` certificates for family-1 triples (generated like `Fam1Tri`) |
| `F6Fam1` | `F4Red13` (family 1 reduces to 34 explicit tuples), `fam1HypS13`, `sharp65` |
| `F6Final` | `Gap13`, `gap13_of_b3bii`, `triple65_ok`; `F6Done.gap13` |

**Class (b) at δ = 1/13.** Unlike F5, `Nec13` alone does not close class (b): `2 + 25 = 27` passes it.
`badB` evaluates the full `Bad13` (Nec13 together with failure of the exact closed-form inequality), so
such cells are accepted when the inequality holds (`badB 1 5 2 3 3 = false`; A″ bound 47/45 < 14/13).
No cell in any box had `badB = true`. Bounds (all derived in Lean):

- B1: `k ≤ 24`; root-pinned `k ≤ 52`; `k ≤ 13` with `P ≤ 93`.
- B2: `e, f ≤ 11` / `≤ 16` / `e ≤ 17` with a monotone `P` cap and `Q` pinned by `rootOk`.
- B3eq, B3a: `e, f ≤ 23`, `k ≤ 35`.
- B3bi: `k ≤ 137`, `e ≤ 21`, `f ≤ 25`; a proved window lemma cuts the box to 7,080 cells.
- B3bii: `e ≤ 29`, `k ≤ 83` for `e ≥ 5`; per-`e` boxes; certified f-th-power residue sieves for
  `f = 4, 5`; the heavy pairs (3,4), (4,5) in residue-class boxes. Peak memory of the whole file 7.0 GB.

**Family 1 at δ = 1/13.** `F4Red13`: every family-1 configuration with composite member and failing
the integer strict inequality `F36Strict13` is one of 34 explicit tuples (case A `b ≤ 23`, `a ≤ 36`;
case B1 `e ≤ 26`; case B2 `(e1−1)+(e2−1) ≤ 6`, `r1 ≤ 416`). Each tuple is closed by a `SharpS 1`
certificate (12 old, 18 in `F6Tri`), by the `≠ 64` / `≠ 2047` exclusions, or by orientation. Prime
members use `Fam1Proof.sharp1_1a/1b`. `sharp65` reduces `q^β = 64` to `Fam1Cert.sharp_t65(s)`.

**Independent adversarial audit** (separate agent, read-only, no Lean runs). It checked statement
fidelity (`Gap13` → `StrictS`/`SharpS` → `BoundS` → `linP`, `wP`, `cp`, `intPlane`, `dot`, `supn`),
the quantifier direction (∀ admissible `L₁`, `Δ` is equivalent to the true values for the upper bound
and stays faithful for the negated items), nonvacuity (Record65 witnesses use the true `L₁`, `Δ`),
coverage of the case splits, trust (no banned tokens, macros, `partial`, `@[reducible]` tricks;
Bool reflections proved sound; `set_option Elab.async false` only affects scheduling), and that the
duplicated named hypotheses (`Fam1HypS13`, `Sharp65`) are identical. An independent Python evaluation
from the Lean definitions gives ratio 14/13 at 65 and 819/704 at 2048, and no other triple with
`c ≤ 700` within 1% of 14/13. **Verdict: nothing blocking.** Minor points:
- items 3–4 were described as broader than stated (docstring now narrowed);
- the headers of `Top.lean` and `Unique.lean` still describe their (correct) conditional theorems as
  the main result; those files are left unchanged, superseded by `F5Done` / `F6Done`;
- the definitions were matched against the project's own documentation of Pasten's definitions
  (as in the F5 audit, which did read arXiv 2106.16165), not re-read against the paper.

This audit was done by AI agents and is no substitute for a human referee.

**Unresolved obligations (explicit), superseding the list in the previous update.**

1. ~~F6 not formalized~~: **resolved** by `F6Done.gap13`.
2. Items 3–4 of `Gap13` are stated for specific orderings only (enough for attainment and for 2048
   lying above 14/13). Failure for all six orderings of 65 is not formalized.
3. The supremum over family 1 without 2048 and 65, and the class-(b) supremum (observed to be 1), are
   not determined; the δ′ = 1/25 class-(b) bound `< 26/25` (F6.3) is not formalized.
4. Equality in Theorem A″ and strict weakness of the case-(ii) refinement: not investigated (deferred
   by the directive until the principal objectives were met; they now are).
5. The Lean sources are tracked only as snapshots under `docs/followup_2026-12/lean/`; the
   author's local Lean checkout was not itself under version control for these files.
6. Everything under "Still not formalised" above (r ≥ 4 geometry of numbers, etc.) is unchanged.

## Update 2026-12-02 (late night): V2 consolidation — source audit, every ordering, version control, clean-checkout build

Scope: consolidation only. No new theorem targets, no new enumeration, no change to the published Zenodo
package, nothing pushed.

**1. Source-to-formalization fidelity audit** (against Pasten, arXiv 2106.16165, (2.1), (2.2), §2.2, and
Łaniewski–Müller, arXiv 2610.26490, §4, §7).
- The Lean definitions of `lin`, `w`, Λ, `W`, the sup norm, Δ, L₁, M, λ₁ match the published
  definitions.
- Published worked values reproduced by the Lean values: Łaniewski–Müller's examples 81 and 128;
  for 2048, Δ = 11264 and L₁ = 112; for 65, Δ = 192 and L₁ = 18.
- **Attribution correction.** Neither source states Theorem S, the constant 3/2, c₃ = 819/704, or the
  14/13 gap; these are results of the R10.6 paper and of this follow-up. Docstrings in `Bridge.lean`
  ("the paper defines lin/w") and the `*_pasten` lemma names are loose wording: they refer to
  definitions taken from Pasten, not to theorems proved by Pasten. Corrected in the documentation
  (`REPRODUCE.md`); the Lean files are unchanged, so the verified build is unchanged.
- Not checked against any published value: M = 117 and λ₁ = 89 at 2048 (they are kernel-checked in Lean,
  but no source states them).

**2. Extremal failures under every ordering** (`R106/F6Attain.lean`, no new certificate).
`not_bound_all`: a failure of `BoundS` for one enumeration of the primes transfers to every enumeration
(`Top.boundS_of_canonical`) and to the swapped pair `(b, a)` (`linP_swap`, `wP_swap`, `boundS_neg`).
Consequences:
- `F6Attain.not_strict_65_all`: strict 14/13 fails at `1 + 64 = 65` and `64 + 1 = 65` for all six
  orderings of `2, 5, 13`.
- `F6Attain.not_sharp_2048_all c0 (c0 < 819/704)`: sharp `c0` fails at `1 + 2047` and `2047 + 1`, all six
  orderings (in particular `c0 = 14/13`).
- `F6Attain.not_strict_2048_all`: strict 819/704 fails at 2048 for all orderings and both orders.
- `F6Attain.not_sharp_65_all c0 (c0 < 14/13)`: sharp `c0` fails at 65 for all orderings and both orders
  (optimality of 14/13 as an explicit theorem; added after the fresh-clone build, rebuilt with exit 0).
Axioms of all of them: `[propext, Classical.choice, Quot.sound]` (`AXIOMS_F6.txt`).
`Gap13` itself is unchanged (items 3–4 still name specific orderings); the all-orderings statements are
separate theorems.

**3. Version control and reproducibility.**
- The author's local Lean checkout is now its own git repository (branch `main`, no remote): `0d60b11` (sources,
  lakefile, manifest, toolchain, axiom scripts and outputs), `f071f39` (`REPRODUCE.md`).
- `REPRODUCE.md`: toolchain and Mathlib pins, clean-checkout commands, resources (about 7 GB peak in
  `F6B3bii`), headline theorem table, attribution note.
- **Fresh-clone build**: `git clone` of that repository into an empty directory (Mathlib packages linked
  from the existing pinned checkout, R106 built from nothing): `lake build R106` exit 0, 18,376 jobs,
  1336 s; `AxF6` exit 0; axiom output byte-identical to the committed `AXIOMS_F6.txt`. Log:
  `lean/build_logs/clone_build_V2_2026-12-02.log`.
- Snapshot copies (`lean/R106/`) updated: `F6Attain.lean`, `R106.lean`, `AxF6.lean`, `AXIOMS_F6.txt`,
  `REPRODUCE.md`.

**Unresolved obligations (explicit), superseding the previous list.**
1. ~~Items 3–4 only for specific orderings~~: **resolved** by `F6Attain` (as separate theorems).
2. ~~Lean sources not under version control~~: **resolved** (local repository; not pushed anywhere).
3. The supremum over family 1 without 2048 and 65, and the class-(b) supremum, are not determined; the
   δ′ = 1/25 bound (F6.3) is not formalized.
4. Equality in Theorem A″ and strict weakness of the case-(ii) refinement: **deferred**, not started
   (outside the V2 scope; requires explicit go-ahead).
5. M = 117 and λ₁ = 89 have no published cross-check.
6. No independent human review of the Lean statements has been done; the audits are machine/agent audits.
7. Everything under "Still not formalised" (r ≥ 4 geometry of numbers, etc.) is unchanged.
