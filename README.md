# VES:ME research: certified minimal norms of Pasten derivations

This repository holds one research paper and a later follow-up to it.

| Folder | What it is | Status |
|---|---|---|
| `Research Paper 1/` | **V1.** The R10.6 paper: certified minimal norms `M` of Pasten derivations of abc triples, the theory note (Theorems A, A′, B, S; Corollary B′; Conjecture C), the Lean project (80 theorems), data and solvers. | Closed in its scope. Published on Zenodo. The V2 addition changes none of its existing files. |
| `Follow-up_2026-12/` (inside `Research Paper 1/`) | **V2.** New results found on 2026-12-01/02: the sharp constant for ω = 3, its unique extremizer, and a gap theorem. Written proofs, a Lean project (702 declarations), exact computations, adversarial reviews. | Prepared as a separate, versioned addition. Not uploaded to Zenodo. |
| `LICENSE` | Apache-2.0 for the whole repository. | |

**The Zenodo deposit is the reference copy of V1.** The `Research Paper 1/` folder here was assembled
and edited on GitHub on 2026-12-01 (theory rewrite for readability, certificate-coverage wording,
licence cleanup; see `git log -- "Research Paper 1"`). It has not been compared byte-for-byte with the
Zenodo files, so cite the Zenodo record, not this folder, for V1.

**Nothing here has been read by a mathematician.** All proofs, code, Lean statements and reviews were
produced with an AI (Claude, Anthropic). Agreement between AI systems is not counted as verification.

---

## 1. How the work evolved

1. **V1 (published).** For coprime `a + b = c` with `r = ω(abc)` primes, V1 certified the minimal
   norm `M` on 22,630 abc triples and compared it with the lower bound `max(L*, λ₁)`, where
   `L* = Δ/L₁` (Łaniewski–Müller). For `r = 3` it proved `M ≤ L* + ‖v₀‖/2`, so the ratio
   `ρ = M / max(L*, λ₁)` is at most `3/2` (Theorem A′), and that `3/2` is never attained by an abc
   triple (Theorem S). On the data, the largest ratio for `r = 3` was `1.163352`, at `1 + 2047 = 2048`.
   V1 left open whether the supremum is strictly below `3/2` (theory note §8, question 1).
2. **V2, first stage (2026-12-01/02).** Written proofs that the ratio is exactly 1 for most of the
   two ω = 3 families (F1, F2), an exact reduction of family 1 (F3), and the family-1 supremum
   `819/704` (F4). At that stage the full result `c₃ = 819/704` and the gap `14/13` were stated in Lean
   only **conditionally** (on hypotheses such as `Fam1Hyp`, `ClassBIneq`).
3. **V2, final stage (2026-12-02).** The class-(b) case was closed by Theorem A″ (F5), the gap and
   uniqueness were proved (F6), and every conditional hypothesis was discharged in Lean. The result is:

> **The Molossian Sharp Three-Prime Extremal and Gap Theorem.** For coprime positive `a + b = c`
> with exactly three primes dividing `abc`, and `ρ = M / max(Δ/L₁, λ₁)` (any ordering of the primes):
>
> 1. **Universal optimal bound `819/704`.** Every such triple has `ρ ≤ 819/704`, and no smaller constant works.
> 2. **Unique global extremizer `1 + 2047 = 2048`.** Equality holds only there (either order of `a, b`).
> 3. **Optimal secondary bound `14/13`.** Every other triple has `ρ ≤ 14/13`, and no smaller constant works.
> 4. **Unique secondary extremizer `1 + 64 = 65`.** Apart from 2048, equality holds only there.
>
> Machine-checked **unconditionally** in Lean 4 + Mathlib with only the standard axioms
> (`propext`, `Classical.choice`, `Quot.sound`): `R106.F5Done.c3_full`, `R106.F5Done.not_strict_2048`,
> `R106.F6Done.gap13`, `R106.F6Attain.*`. Earlier V2 text calls these results `c₃ = 819/704`,
> Corollary F6.2 and Theorem F6.1.

Start reading V2 at `Research Paper 1/Follow-up_2026-12/README_V2.md`.

---

## 2. Contradictions and corrections since V1

This section lists every place where a later statement disagrees with an earlier one, or where an
earlier claim was found to be wrong, overstated or out of date. Each item names where it is recorded;
file names without a folder are in `Research Paper 1/Follow-up_2026-12/`.

### 2.1 Statements in V1 that V2 makes out of date

These are not errors in V1's mathematics. V1 stays unchanged, so a reader comparing the two will see
them disagree.

| V1 says | Now | Where recorded |
|---|---|---|
| For `r = 3` the ratio is at most `3/2`, never attained (Theorems A′, S); whether the supremum is below `3/2` is open (§8 Q1); "Theorem S gives no uniform gap". | The supremum is `819/704 ≈ 1.16335`, **attained** at `1 + 2047 = 2048` and nowhere else; the next value is `14/13`, attained only at `1 + 64 = 65`. | `Follow-up_2026-12/CONSOLIDATED_REPORT.md` §1 |
| `3/2` is attained by a rank-2 lattice (Proposition G). | Still true. It is a statement about general lattices; for abc triples the sharp constant is `819/704`. The two do not conflict. | V1 theory §5; V2 F4, F5 |
| The Lean project checks 80 theorems; Theorem A′ "as a lattice statement" is not formalised; no theorem, Theorem S included, is fully formally verified. | 702 `theorem`/`lemma` declarations (counted the same way). A′ in lattice form, Theorem S for every ω = 3 triple (`Omega3.theoremS_omega3'`) and the Molossian theorem are fully checked. `LEAN_STATUS.md` supersedes the V1 Lean README where they disagree. | `REFEREE_REPORT.md` M1; `LEAN_STATUS.md` |
| In V1's Lean, Theorem S was proved only for given explicit `lin`/`w` vectors per family; the bridge to Pasten's general formula was not formalised. | The bridge and the classification of ω = 3 triples are formalised; non-vacuity of the hypotheses is proved for every triple (`NonVacuity.lean`). | `REFEREE_REPORT.md` M1, M3 |
| Corollary B′: 482 of 8,699 rows hit the search budget and are untested. | Rerun: 0 violations; 99 rows still at budget, so still untested. | `CHANGELOG_V2.md`; `COMPUTATIONS.md` |

### 2.2 Claims withdrawn or corrected

Found before V1's text and data were finalised. These corrections came from the earlier adversarial
review and are recorded in this repository's copy of the V1 theory note and
`Research Paper 1/LIMITATIONS.md` ("Corrected claims"), or in the V2 record of refuted approaches
(the last two items are dated before the V1 folder was added here). They are repeated because they
reverse earlier drafts.

- **Upper bounds for `M` already existed.** Pasten's Siegel-lemma bound (recalled by Łaniewski–Müller)
  predates Theorems A, A′, B. Those are lattice-geometric bounds of a different kind, not the first bounds.
- **Conjecture C is refuted** for the constant 2 and for the "≤ 1.1 on 90 % of rows" form; ratios
  reach 1058.04 for `r = 4`. Whether any absolute constant exists is open.
- **"Every r ≤ 4 row has ratio ≤ 1.095" was false.** It came from 18 rows; 81 of 323 rows with
  `r = 4` have ratio > 2.
- **Lemma P** needs its stated hypothesis, and shows only that the Corollary B′ bound is at least
  `L* + P/2`. **Theorem B's corollary** needs `n ≥ 2`.
- **Originality.** Theorem A′ is a specialisation of covering-radius rounding; the `a = 1` splitting
  is Łaniewski–Müller Prop. 5.2; Lemma V is their Lemma 4.1. Theorem S is the one V1 item with
  plausible originality, pending a literature search with library access.
- **A circular lower-bound count** (`λ₁ = min(M, λ₁(Λ₀))`) was withdrawn. (`CONSOLIDATED_REPORT.md` §5)
- **An old certificate checker** missed witnesses beyond slice `K + 1`. Its output is kept only as a
  negative record (`cert_check_oldchecker_INVALID.tsv`, kept in the working repository, not in this
  bundle) and must not be read as data. (`REFEREE_REPORT.md` m3)

Found during V2:

- **Attribution.** Neither Pasten nor Łaniewski–Müller states Theorem S, the constant `3/2`,
  `c₃ = 819/704` or the `14/13` gap. They supply the definitions (`lin`, `w`, Λ, `Δ`, `L₁`, `M`, `λ₁`).
  Docstrings in the V2 Lean file `Bridge.lean` ("the paper defines lin/w") and lemma names ending in
  `_pasten` can be read otherwise; they refer to the definitions only. The Lean files were left
  unchanged so the verified build stays unchanged. (`LEAN_STATUS.md`, "Attribution correction")
- **The first ratio sweep** had a logging bug; it is superseded by
  `precode/runs/frontier/ratio_sweep/run2/`. The first run is not in this bundle; do not cite it.
  (`REFEREE_REPORT.md` m2)
- **The criterion `‖v₀‖ ≥ 2L*` cannot settle class (b):** `2 + 25 = 27` has `‖v₀‖/L* = 5/3`. F5
  uses Theorem A″ instead. (`CONSOLIDATED_REPORT.md` §5)
- **A pinning lemma used in a class-(b) self-test is false** below `δ′ ≈ 1/26`; the test only exists
  at `δ′ = 1/25`. (`CONSOLIDATED_REPORT.md` §5)
- **Sharpness of Theorem A″** was first supported only by a rounded numerical value `1.0000`. It now
  rests on an exact witness, `lin = (−1, 1, 3)`, `w = (−6, 6, −3)`, with `M = 2` equal to the bound.
  A characterisation of the equality cases is still not known. (`F5_theoremA2_classb.md`)

### 2.3 Changes of status within V2

- **Conditional → unconditional.** Earlier V2 sections state `c₃ = 819/704` and the uniqueness of 2048
  in Lean only under hypotheses (`c3_eq_ineq`, `c3_unique`, …). Those statements remain in the
  sources but are superseded by `F5Done` / `F6Done`. Where an older section says "conditional" or
  "not machine-checked", the "Principal result" block (at the top of `README_V2.md`, `CONSOLIDATED_REPORT.md` and
  `LEAN_STATUS.md`) takes precedence.
- **Two long confirmation runs** (`fam1red pp 1e14 e≥2`, `pp 1e30 e≥4`) were stopped on 2026-12-02
  without finishing. Their partial output shows ratio > 1 only at 65 and 2048. No claim depends on them.

---

## 3. What is still open or unchecked

- **Human review.** No mathematician has read any proof, and no human has checked that the Lean
  statements say what the papers say (`REFEREE_REPORT.md` M2). Until then, "machine-checked" means
  only that the Lean statements are proved from the standard axioms.
- **Class-(b) bound `26/25`** (Proposition F6.3) is a written reduction plus computation; it is not in Lean.
- **Equality in Theorem A″** has no characterisation.
- **`r ≥ 4`.** Theorem B and Corollary B′ need Minkowski's second theorem, which is not in Mathlib;
  only their final algebra is formalised. Whether any absolute constant bounds the ratio is open.
- **Does the ratio tend to 1 as `c` grows?** (V1 §8 Q1, second part.) Not addressed.
- **Literature.** Items for a human literature check are listed in `REFEREE_REPORT.md` S4.4.
- **V1 data gaps** still stand: 11 certificates whose PARI/GP check exceeded 120 s, and the one
  R10.6 table row (`33480783 + 445068860000000`) with no certificate. The 5 four-hour timeout rows
  listed in `COMPUTATIONS.md` §3 were not rechecked either.
