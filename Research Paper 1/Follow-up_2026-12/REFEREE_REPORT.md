# Adversarial referee report: R10.6 package and follow-up 2026-12 (V2)

- **Date:** 2026-12-01, updated 2026-12-02.
- **Reviewer:** Claude (AI). This is not a substitute for review by a mathematician.
- **Scope:**
  - the published Zenodo package: theory note, Lean `R106` sources, data;
  - the follow-up material in this folder.
- **Earlier review.** This report builds on `precode/frontier/notes/R10.6_adversarial_review.md`
  (the "earlier review"). Its corrections C1–C7 are already in the published theory note, and
  are not repeated unless something new was found.

## Severity scale

| Level | Meaning |
|---|---|
| **S1: critical** | A stated result is false, or a claim of proof or verification is wrong. |
| **S2: major** | The result stands, but the stated status or scope overstates what was done. |
| **S3: minor** | Wording, documentation or reproducibility gaps that a reader could trip on. |
| **S4: note** | Suggestions and open questions. |

## S1: critical

**None found.** Specifically:

- Theorem S was re-proved in Lean as `Omega3.theoremS_omega3'`, covering every ordering of the
  primes and both orders of `a, b`. The proof uses only the standard axioms and contains no
  `sorry`. It matches the published written proof.
- No sweep found a counterexample to Theorem S. Coverage:
  - family 1 with prime-power member `≤ 10^8`;
  - family 1 with `P = s^g`, `g ≥ 2`, up to `10^30`;
  - family 2 up to `10^8` (completed: 11,178,238 triples), and family-2 class (b) complete to `c ≤ 10^16`.
- No Corollary B′ violation was found among the budget rows rerun so far (272 of 482 at 20:24; see COMPUTATIONS.md).

## S2: major

**M1. The published Lean README undersells and misdescribes the formalisation.**

- **Problem.** The README shipped in the Zenodo package says Theorem A′ "as a lattice
  statement" is not formalised, and counts 80 theorems.
- **Status now.** Both are now false, in the conservative direction: tonight's work adds the
  lattice form and 235 declarations.
- **Older gap.** In the published version, Theorem S was proved only for **given** explicit
  `lin`/`w` vectors in each family. The bridge to Pasten's general formula and the
  classification of ω = 3 triples were not formalised; the earlier review's §2.11 point 1
  flagged this.
- **Fix.** `LEAN_STATUS.md` supersedes the README in follow-up material. The Zenodo record
  itself must stay unchanged, per the user's instruction. A GitHub README patch is prepared in
  `docs/published_patches/` but **not pushed**.

**M2. "Machine-checked" must be qualified by statement faithfulness.**

- **The issue.** The Lean theorem is about the Lean definitions `cp`, `linP`, `wP`,
  `intPlane`, `supn` and `TheoremS`. Lean cannot check that they match the paper's prose.
- **Most delicate point.** `TheoremS` quantifies over any admissible `z` and `Δ`, rather than
  over the maximiser and the generator. This makes the statement **stronger**, so it implies
  the paper's version, but a reader must check that direction.
- **Required.** One human pass over `Bridge.lean` and `TheoremSFull.lean` before the result is
  described as "formally verified" in any outward-facing text.

**M3. Lean non-vacuity was shown only partially. RESOLVED (follow-up, `NonVacuity.lean`).**

- **Was.** `hyps_satisfiable` needed some `z`, `u` with `W > 0` as input; only `2 + 25 = 27`
  was shown concretely.
- **Now.** `theoremS_omega3_nonvacuous` proves, for every ω = 3 triple, every ordering of the
  primes and both orders of `a, b`, that values meeting all hypotheses exist. It uses an
  explicit integer `u` per family and `z = u/‖u‖∞`. Standard axioms only (`AXIOMS_NV.txt`).

**M4. Coverage claims for the ratio sweeps must state their coverage precisely.**

- **Family 1 (`fam1pp`).** Bounded by `s`: `s ≤ 10^8` for `g = 2`, `s ≤ 10^7` for `g = 3`,
  `s ≤ 10^6` for `g ≥ 4`. It is **not** a sweep of all `c ≤ 10^30`.
- **Family 2.** The run to `10^8` had no checkpointing; it completed (COMPUTATIONS §4).
- COMPUTATIONS.md states this. Any summary must keep the qualifiers.

## S3: minor

**m1. Propositions F1 and F2 are written proofs, not checked by anyone but the author AI.**

- **Evidence.** Both agree with the data:
  - F1: all 468 case-(ii) family-1 triples with prime member, `c ≤ 10^7`, have ratio 1;
  - F2: 0 formula or criterion mismatches on 157,422 family-2 triples.
- **Weakest step in F1.** Reducing to a nonnegative residue `0 ≤ x ≤ β₂ − 1`, with the norm
  bound `|x′| < β₁`. It should be re-read.
- **Weakest step in F2.** The case `y = k` with `P | e`, which uses `e·P^{e−1} ≥ 4`.
- **Update (follow-up, later the same night).** F1, and F2's conclusion, are now machine-checked
  (`F1.lean`, `F2.lean`). F2's Lean proof uses a shorter route (an explicit point of norm 1 with
  `W ≠ 0`, so `M = 1`) and does not check the criterion `‖v₀‖ ≥ 2L*`.

**m2. The earlier sweep had a logging bug.**

- `ratio_sweep/` (the parent folder) contains a first run whose summary lines were wrong.
- It is superseded by `run2/` and marked with `SUPERSEDED_README.txt`. **Do not cite it.**

**m3. `cert_check_oldchecker_INVALID.tsv` is kept on purpose.**

- It was produced by a checker that scanned too few slices. That bug was fixed in commit
  `ad7a360`: 68 rows that previously showed NO CERT were then checked by GP.
- The file is kept as a negative record and must not be read as data.

**m4. Reproducibility.**

- **Environment.** The scripts need the project venv (python-flint) and PARI/GP for the
  certificates. Python is not on the default PATH on the author's machine.
- **Lean.** The build needs about 18,000 Mathlib jobs. The pinned `lake-manifest.json` is in
  `lean/R106/`.

**m5. The family-2 1e8 run died once silently.**

- The first launch produced empty output and no process. It was relaunched unbuffered as
  `fam2_1e8_r_*`.
- **Cause.** Not determined. It was probably buffered stdout lost at an exit, with no
  traceback written.
- See `fam2_1e8_DEAD_README.txt`.

## S4: notes and open questions

1. **Is 3/2 sharp for abc triples?** The largest ratio seen for ω = 3 is 1.163352
   (`1 + 2047 = 2048`). F1 and F2 show that ratio 1 holds for most of family 1 and family 2.
   The remaining classes are family 1 where the prime-power member has exponent ≥ 2 (where
   F3.6 gives a per-triple bound `< 3/2`) and family 2 with at most one prime member (class (b),
   swept to `10^16`; see Update 2). This suggests a constant `< 3/2`, perhaps `≤ 1.17`, for ω = 3.
   **Update:** for family 1 the sharp bound `ratio ≤ 819/704` is now proved (F4, written reduction
   + exhaustive exact computation, `F4_family1_supremum.md`), so `c₃ = 819/704` reduces to family 2
   class (b). The lower bound `c₃ ≥ 819/704` is machine-checked (`Record.lean`).
   **Update 2:** family 2 class (b) is now handled (F5: Theorem A″ in Lean + written finite
   reduction + exact enumeration of 4,373 triples, A″ bound `≤ 47/45` on all). So **`c₃ = 819/704`**,
   as a written proof with machine-checked and computational parts, independently audited by another
   AI instance (`F5_AUDIT.md`: no S1; two S2 gaps fixed). It needs a human reader before any
   outward claim; the weakest link is the B1–B3 case analysis.
   **Update 3 (2026-12-02, early morning):** the family-2 closed forms are now fully machine-checked
   (`ClosedF2.lean`, `Prim.lean`, `Attain.lean`: `v0_primitive`, `delta_attained`, `closedF2Facts_holds`).
   The top-level Lean theorem `c3_eq_ineq` is conditional on exactly two hypotheses: `Fam1Hyp` (F4) and
   `ClassBIneq`, the closed-form A″ inequality for class (b) (F5 §3 + §4). An independent PARI/GP
   certificate recomputes both finite candidate sets exactly (`COMPUTATIONS.md` §5).
   **Update 4 (2026-12-02, ~02:00):** gap and uniqueness (`F6_gap_and_uniqueness.md`). Every ω = 3
   triple other than `1 + 2047 = 2048` has ratio `≤ 14/13`, with equality only at `1 + 64 = 65`; so
   `c₃` is attained only at 2048 and the gap is `791/9152`. Status: written parametric reductions (F4
   and F5 §3 rerun at `δ = 1/13`) + exact computation (two solvers, a PARI/GP certificate, and an
   independent brute-force audit). Not machine-checked. Two fresh adversarial audits (Lean statements;
   the δ = 1/13 reductions) found no S1/S2 issue; one wording fix (class (b): each triple `< 26/25`).
   Remaining weakest links: (i) the F4/F5 written case analyses are unformalised; (ii) `ClassBIneq` was
   stronger than needed in case (i) of F5 (**resolved ~02:30:** `c3_eq_ineq_ii` takes the weaker (implied by `ClassBIneq`)
   case-(ii)-only `ClassBIneqII`; standard axioms, 302 declarations at that point); (iii) some comments in `classb_reduce.py` still
   describe the old default threshold only (documented in `F6` §5). No characterisation of equality in
   A″ was found. **Update ~02:45:** `R106.Unique.c3_unique` proves uniqueness of 2048 CONDITIONALLY on the
   strict hypotheses `Fam1HypS`, `ClassBHypS` (F6 on paper); standard axioms; 309 declarations; and (~02:50) `c3_unique_ineq` with
   the class-(b) hypothesis reduced to the strict closed-form inequality `ClassBIneqIIS` (313 declarations). Fresh read-only audit:
   no critical/major finding; the exclusion removes exactly 2048; `Fam1HypS` also covers triples whose F3.6
   bound equals 819/704 exactly (needed, harmless); a docstring's "rerun at δ = 1/13" was corrected.
2. **Lean formalisation of the rest of F3.** F1, F2 (conclusion), F3.4 and F3.6 are now in Lean
   (`F1.lean`, `F2.lean`, `F3.lean`, `F3b.lean`). F3.1–F3.2 (the exact formula) and F3.7 (the closed form) remain feasible targets. The F2 closed forms are now machine-checked (Update 3).
3. **ω ≥ 4.** Conjecture C (no absolute constant) remains open in both directions.
   Minkowski's second theorem is missing from Mathlib, which blocks formalising Theorem B.
4. **Literature still needs a human check:**
   - whether the closed forms for family 2 (`Δ`, `L₁`, `v₀`) already appear in L-M §5 or in
     Pasten;
   - Henk–Thiel-type restricted minima results that may already contain A′.
