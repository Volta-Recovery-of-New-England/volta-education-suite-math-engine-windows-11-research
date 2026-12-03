# VES:ME research: certified minimal norms of Pasten derivations

This repository holds one research paper and a later follow-up to it.

| Folder | What it is | Status |
|---|---|---|
| `Research Paper 1/` | **V1.** The R10.6 paper: certified minimal norms `M` of Pasten derivations of abc triples, the theory note (Theorems A, A′, B, S; Corollary B′; Conjecture C), the Lean project (80 theorems), data and solvers. | Closed in its scope. Published on Zenodo. The V2 addition changes none of its existing files. |
| `Follow-up_2026-12/` (inside `Research Paper 1/`) | **V2.** New results found on 2026-12-01/02: the sharp constant for coprime triples with ω = 3, its unique extremizer, and a gap theorem. Written proofs, a Lean project (702 declarations), exact computations, adversarial reviews. | A separate, versioned addition. Published on GitHub (this repository, 2026-12-02; release commit `2b63c28`) and deposited on Zenodo as version 2 (2026-12-03, DOI 10.5281/zenodo.24766315). |
| `LICENSE` | Apache-2.0 for the whole repository. | |

**The Zenodo deposit is the reference copy of V1.** The `Research Paper 1/` folder here was assembled
and edited on GitHub on 2026-12-01 (theory rewrite for readability, certificate-coverage wording,
licence cleanup; see `git log -- "Research Paper 1"`). It has not been compared byte-for-byte with the
Zenodo files, so cite the Zenodo record, not this folder, for V1.

**V2 on Zenodo.** V2 is deposited as the Zenodo record [10.5281/zenodo.24766315](https://doi.org/10.5281/zenodo.24766315) (version 2, 2026-12-03; all versions: [10.5281/zenodo.24705746](https://doi.org/10.5281/zenodo.24705746)). That record holds the V2 overview
manuscript and a pointer to the source code; the Lean project, data, certificates and follow-up notes
themselves are in this repository at commit `2b63c2804e72a0c386fa70a6e60a7c5f1e386820`. The V1 record
(10.5281/zenodo.24705747) is unchanged.

**Nothing here has been read by a mathematician.** All proofs, code, Lean statements and reviews were
produced with an AI (Claude, Anthropic). Agreement between AI systems is not counted as verification.

**Terminology.** In this README an *abc triple* is a coprime triple `a + b = c` with `rad(abc) < c`, as
in V1's `LIMITATIONS.md`. The ω = 3 theorems below are about **all coprime** triples with ω(abc) = 3,
not only abc triples. (V1's theory note is not consistent on this; see §2.2.)

---

## 1. How the work evolved

1. **V1 (published).** For coprime `a + b = c` with `r = ω(abc)` primes, V1 certified the minimal
   norm `M` on 22,630 abc triples and compared it with the lower bound `max(L*, λ₁)`, where
   `L* = Δ/L₁` (Łaniewski–Müller). For `r = 3` it proved `M ≤ L* + ‖v₀‖/2`, so the ratio
   `ρ = M / max(L*, λ₁)` is at most `3/2` (Theorem A′), and that `3/2` is never attained by any coprime
   triple with ω = 3 (Theorem S). The 18 certified abc triples with `r = 3` all have ratio 1. In a
   separate exhaustive test of all 1,436,740 coprime ω = 3 triples with `c ≤ 10^7`, the largest ratio
   was `1.163352`, at `1 + 2047 = 2048`. V1 left open whether the supremum is strictly below `3/2`
   (theory note §8, question 1).
2. **V2, first stage (2026-12-01/02).** Written proofs: ratio exactly 1 for most of the two ω = 3
   families (F1, F2); an exact reduction of family 1 (F3); the family-1 supremum `819/704` (F4);
   Theorem A″ and the class-(b) reduction (F5); the `14/13` gap and the uniqueness of 2048 (F6). In Lean
   at that stage, `c₃ = 819/704` and the uniqueness of 2048 were proved only **conditionally** (on
   hypotheses such as `Fam1Hyp`, `ClassBIneq`); the `14/13` gap was a written proof plus computation,
   not in Lean.
3. **V2, final stage (2026-12-02).** F4, F5 and F6 were formalised in Lean and every conditional
   hypothesis was discharged. The result is:

> **The Molossian Sharp Three-Prime Extremal and Gap Theorem.** For coprime positive `a + b = c`
> with exactly three primes dividing `abc`, and `ρ = M / max(Δ/L₁, λ₁)` (any ordering of the primes):
>
> 1. **Universal optimal bound `819/704`.** Every such triple has `ρ ≤ 819/704`, and no smaller constant works.
> 2. **Unique global extremizer `1 + 2047 = 2048`.** Equality holds only there (either order of `a, b`).
> 3. **Optimal secondary bound `14/13`.** Every other triple has `ρ ≤ 14/13`, and no smaller constant works.
> 4. **Unique secondary extremizer `1 + 64 = 65`.** Apart from 2048, equality holds only there.
>
> The bounds are in the `≤` form; for the strict `<` form, `819/704` is the infimum of valid
> constants and is not itself valid. Machine-checked **unconditionally** in Lean 4 + Mathlib with only
> the standard axioms (`propext`, `Classical.choice`, `Quot.sound`): `R106.F5Done.c3_full`,
> `R106.F5Done.not_strict_2048`, `R106.F6Done.gap13`, `R106.F6Attain.*`. Earlier V2 text calls these
> results `c₃ = 819/704`, Corollary F6.2 and Theorem F6.1.
>
> Neither extremizer is an abc triple: `rad(1·2047·2048) = 4094 > 2048` and `rad(1·64·65) = 130 > 65`.

Start reading V2 at `Research Paper 1/Follow-up_2026-12/README_V2.md`.

---

## 2. Contradictions and corrections since V1

This section lists the places found so far where a later statement disagrees with an earlier one, or
where an earlier claim was found to be wrong, overstated or out of date. Each item names where it is
recorded; file names without a folder are in `Research Paper 1/Follow-up_2026-12/`.

### 2.1 Statements in V1 that V2 makes out of date

These are not errors in V1's mathematics. V1 stays unchanged, so a reader comparing the two will see
them disagree.

| V1 says | Now | Where recorded |
|---|---|---|
| For `r = 3` the ratio is at most `3/2`, never attained (Theorems A′, S); whether the supremum is below `3/2` is open (§8 Q1); "Theorem S gives no uniform gap". | Over all coprime ω = 3 triples the supremum is `819/704 ≈ 1.16335`, **attained** at `1 + 2047 = 2048` and nowhere else; the next value is `14/13`, attained only at `1 + 64 = 65`. Over abc triples in the strict sense the question stays open (§3). | "Principal result" block at the top of `README_V2.md`, `CONSOLIDATED_REPORT.md`, `LEAN_STATUS.md` |
| `3/2` is attained by a rank-2 lattice (Proposition G). | Still true. It is a statement about general lattices; for coprime ω = 3 triples the sharp constant is `819/704`. The two do not conflict. | V1 theory §5; V2 F4, F5 |
| The Lean project checks 80 theorems; Theorem A′ "as a lattice statement" is not formalised; no theorem, Theorem S included, is fully formally verified. | 702 `theorem`/`lemma` declarations (counted the same way). A′ in lattice form, Theorem S for every ω = 3 triple (`Omega3.theoremS_omega3'`) and the Molossian theorem are fully checked. `LEAN_STATUS.md` supersedes the V1 Lean README where they disagree. | `REFEREE_REPORT.md` M1; `LEAN_STATUS.md` |
| In V1's Lean, Theorem S was proved only for given explicit `lin`/`w` vectors per family; the bridge to Pasten's general formula was not formalised. | The bridge and the classification of ω = 3 triples are formalised; non-vacuity of the hypotheses is proved for every triple (`NonVacuity.lean`). | `REFEREE_REPORT.md` M1, M3 |
| Corollary B′: 482 of 8,699 rows hit the search budget and are untested. | Rerun with budget `10^8`: 383 hold, 0 violations; 99 rows still at budget, so still untested. | `CHANGELOG_V2.md`; `COMPUTATIONS.md` §4 |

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

- **"abc triple" in V1's theory note.** Its headings say "abc triples" (Theorem S: "3/2 is never
  attained for abc triples"; §8 Q1: "over abc triples with ω(abc) = 3"), but Theorem S is stated and
  proved for every coprime triple with ω = 3, and V1's `LIMITATIONS.md` uses the strict meaning
  `rad(abc) < c`. Read the strict way, §8 Q1 is **not** settled by V2 (both extremizers have
  `rad(abc) > c`). (V1 theory §5, §8; V1 `LIMITATIONS.md`)
- **Attribution.** Neither Pasten nor Łaniewski–Müller states Theorem S, the constant `3/2`,
  `c₃ = 819/704` or the `14/13` gap. They supply the definitions (`lin`, `w`, Λ, `Δ`, `L₁`, `M`, `λ₁`).
  Docstrings in the V2 Lean file `Bridge.lean` ("the paper defines lin/w") and lemma names ending in
  `_pasten` can be read otherwise; they refer to the definitions only. The Lean files were left
  unchanged so the verified build stays unchanged. (`LEAN_STATUS.md`, "Attribution correction")
- **Two checks quoted as evidence for F5 were empty.** The F5 audit (S2-2) found that two re-checks
  cited in F5's status table covered no triples. They were replaced by an all-cases closed-form
  comparison (20,088 triples, 0 mismatches) and the exact A″ bound maximum `47/45`. The same audit
  (S2-1) found unargued "loop box" bounds, now written out in F5 §3. (`F5_AUDIT.md`)
- **Definition of `M` in F5 §1.** F5 §1 defines `M` as the minimum over `W(x) = Δ`; the ratio and the
  Lean statements use the minimum over `W(x) ≠ 0`. (`F5_AUDIT.md` S3-1)
- **A prose step of F5 fails at δ = 1/13.** The step `s < p²` in F5 B1-B fails for `p ∈ {3, 5}` at
  δ = 1/13; the F6 enumeration does not use it. (`CONSOLIDATED_REPORT.md` §1)
- **The B1-B pinning lemma of F5** holds at the δ values used (`115/704`, `1/13`) but is false below
  `δ′ ≈ 1/26`. So the class-(b) completeness self-test exists only at `δ′ = 1/25`, where its target
  set has a single triple (a weak test). (`CONSOLIDATED_REPORT.md` §5)
- **Lean case counts differ from the written F5 counts:** 490 triples with a nonempty interval in
  case B3bi (the written proof says 522) and 187 pairs in B3bii (written: 183). The Lean bounds are
  the checked ones. (`CONSOLIDATED_REPORT.md`, F5 formalisation notes)
- **The criterion `‖v₀‖ ≥ 2L*` cannot settle class (b):** `2 + 25 = 27` has `‖v₀‖/L* = 5/3`. F5
  uses Theorem A″ instead. (`CONSOLIDATED_REPORT.md` §5)
- **Sharpness of Theorem A″** was first supported only by a rounded numerical value `1.0000`. It now
  rests on an exact witness, `lin = (−1, 1, 3)`, `w = (−6, 6, −3)`, with `M = 2` equal to the bound.
  A characterisation of the equality cases is still not known. (`F5_theoremA2_classb.md`)
- **Proof-text corrections of 2026-12-02 (final stage).** Three justifications in the written
  proofs had defects. The statements they support were true, and they are unchanged:
  - F3.2 step 4: the witness given for `L₁ = min(A, G₁ + G₂)` did not satisfy the constraint
    `Ay = G₁x₁ + G₂x₂` when `A < G₁ + G₂`. It is replaced by a witness for each case. (`F3_family1_reduction.md`)
  - F4 step 3b: the chain "`e ≤ (2/δ)(1 + 2⁻ᵉ) < 12.25`" was not valid for small `e`. It is replaced by
    a contradiction argument for `e ≥ 13`. (`F4_family1_supremum.md`)
  - F4 step 3a: the finiteness of the odd-`p` region was argued informally. It is now argued
    rigorously, with the case `e = 1` stated. The region (4,744 pairs `(p, e)`) is unchanged and was
    recomputed exactly. (`F4_family1_supremum.md`)
- **Paraphrase of the Lean statements.** `LEAN_STATUS.md` gave the conclusion of
  `TheoremS`/`BoundS`/`SharpS` as `M ≤ c · max(Δ/L₁, λ₁)`. In Lean, `TheoremS` is strict
  (`M < 3/2 · max(…)`), `SharpS c0` is `M ≤ c0 · max(…)`, `StrictS c0` is strict, and `BoundS R` takes an
  arbitrary relation `R`. The text now says exactly this. (`LEAN_STATUS.md`)
- **Clarifications with no change of content:** the F6 bound `s ≤ 12` at δ = 1/13 is now stated as
  `s ≤ 11` (`s` is an odd prime; the script's cap 12 is a superset); F5 B2 now gives the sharper
  `|pᵉ − sᵉ| ≥ 2·49`; and the F5 audit's non-sharp threshold "`X ≥ 40`" now notes the exact one,
  `X ≥ 26`.
- **Superseded runs.** The first ratio sweep had a logging bug and is superseded by
  `precode/runs/frontier/ratio_sweep/run2/` (the first run is not in this bundle; do not cite it;
  `REFEREE_REPORT.md` m2). The first δ = 1/13 family-1 run checked `2^e` only to `e = 25` and is
  superseded by a run to `e ≤ 32`, with the same result. The first family-2 `10^8` launch died
  silently and was relaunched (`REFEREE_REPORT.md` m5). A first PARI/GP version using `qfminim`
  aborted and was replaced (`COMPUTATIONS.md`).

### 2.3 Changes of status within V2, and stale text

- **Conditional → unconditional.** Earlier V2 sections state `c₃ = 819/704` and the uniqueness of 2048
  in Lean only under hypotheses (`c3_eq_ineq`, `c3_unique`, …). Those statements remain in the
  sources but are superseded by `F5Done` / `F6Done`.
- **Stale text in V2 files.** Several V2 files keep text written before the final stage. Where an
  older section says "conditional", "not machine-checked", "still open in Lean", "not attempted",
  "sole/only remaining obligation or hypothesis" or "no gap theorem is claimed", or gives an interim
  count (235 or 313 declarations; 272 of 482 B′ rows; runs "still running"), the "Principal result"
  block (top of `README_V2.md`, `CONSOLIDATED_REPORT.md`, `LEAN_STATUS.md`) and this README take
  precedence. Examples: `LEAN_STATUS.md` ("The unconditional c₃ theorem is therefore still open in
  Lean"), `F1_F2_ratio_one.md` ("No gap theorem is claimed"), `F4_family1_supremum.md` ("NOT
  machine-checked"), `REFEREE_REPORT.md` (235 declarations; 272 of 482).
- **Two long confirmation runs** (`fam1red pp 1e14 e≥2`, `pp 1e30 e≥4`) were stopped on 2026-12-02
  without finishing. Their partial output shows ratio > 1 only at 65 and 2048. No claim depends on them.
- **Pointers to files not in the bundle.** Some V2 files mention `SUPERSEDED_README.txt` or
  `docs/published_patches/`; these stayed in the working repository and are not part of this addition.

---

## 3. What is still open or unchecked

- **Human review.** No mathematician has read any proof, and no human has checked that the Lean
  statements say what the papers say (`REFEREE_REPORT.md` M2). Until then, "machine-checked" means
  only that the Lean statements are proved from the standard axioms.
- **abc triples in the strict sense.** The supremum of the ratio over abc triples (`rad(abc) < c`)
  with ω = 3 is not determined. All 18 certified ones have ratio 1.
- **Below the two extremizers.** The supremum over family 1 without 65 and 2048, and the class-(b)
  supremum, are not determined; computed class-(b) ratios are all 1 (an observation, not a proof).
  (`CONSOLIDATED_REPORT.md`, unresolved obligations)
- **Class-(b) bound `26/25`** (Proposition F6.3) is a written reduction plus computation; it is not in Lean.
- **Completeness of the written F5 region** is a written argument, partially tested, not certified
  (`F5_theoremA2_classb.md`). The Lean proof does not depend on it.
- **Equality in Theorem A″** has no characterisation.
- **Does the ratio tend to 1 as `c` grows?** (V1 §8 Q1, second part.) Not settled. Ratio > 1 was found
  only at 65 and 2048, but whether only finitely many triples have ratio > 1 is unproved
  (`F4_family1_supremum.md`).
- **`M = 117` and `λ₁ = 89` at 2048** have no published cross-check.
- **`r ≥ 4`.** Theorem B and Corollary B′ need Minkowski's second theorem, which is not in Mathlib;
  only their final algebra is formalised. Whether any absolute constant bounds the ratio is open.
- **Literature.** Items for a human literature check are listed in `REFEREE_REPORT.md` S4.4.
- **The Lean repository** used for the build is local and has not been pushed anywhere; the snapshot
  in `Follow-up_2026-12/lean/R106/` is identical to the built sources.
- **Unchecked certificates.** V1: 11 certificates whose PARI/GP check exceeded 120 s were skipped
  (9 of them have no certificate file), and one R10.6 table row (`33480783 + 445068860000000`) has no
  certificate. V2 also mentions 5 four-hour timeout rows (`COMPUTATIONS.md` §3) that were not
  rechecked; they are not identified in this bundle.
