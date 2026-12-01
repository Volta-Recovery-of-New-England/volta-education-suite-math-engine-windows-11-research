# Limitations

DRAFT for the author's approval. The theorems and proofs are in `Theoretical Mathematics/R10.6_theory.md`; the review record is in `Theoretical Mathematics/R10.6_adversarial_review.md`.

## AI involvement and verification status

- The solvers, scripts, certificates and the adversarial review were produced with AI assistance (Claude, Anthropic).
- Only an AI has checked the proofs in `R10.6_theory.md`. No mathematician has read them yet.
  - Every theorem, lemma and proposition is therefore **pending independent mathematical review**, including Theorem S.
  - Agreement between AI systems is not counted as verification.
- Nothing is formally verified (no Lean or other proof assistant).
  - "Tested" means exact integer or rational computation over finite ranges.
  - "Re-derived" means a step-by-step reconstruction by an AI.

## What the computations do and do not show

- **Certified minimal norms.** Each value in `merged_all.out` comes from an exact branch-and-bound search.
  - Each certificate is checked separately by `Solvers/PARI-GP/check_cert.gp`.
  - That checker was also written with AI assistance. It rejects every corrupted certificate in `tamper_test.gp`, but it has not been reviewed by a person.
- **Certificates not included.** The R10.6 tables name certificate files `certs/<a>_<b>.gp` from an older run, and these files are not in this repository. Only the rows that are also in `abc Triples/` have a certificate here.
- **Population tested.** The 22,630 rows are abc triples (rad(abc) < c), not all coprime triples. Theorem checks on them are evidence about that population only.
- **Finite ranges.** Finite data cannot prove or refute a statement about all triples. Absence of violations is evidence, not proof.
- **Corollary B′ test.** 482 of the 8,699 rows in `bprime.tsv` hit the search budget. They are untested, not passed.

## Corrected claims

These corrections were found by the adversarial review (its §1) and are now made in `R10.6_theory.md`.

- **Upper bounds for M already exist.** Pasten's Siegel-lemma bound, recalled by Laniewski–Müller, gives M ≤ ω(abc)·c·log c/(2 log 2). Theorems A, A′ and B are not the first upper bounds. They are lattice-geometric bounds of a different kind.
- **Lemma P.** It needs its stated hypothesis: the P-coordinate is not identically 0 on Λ₀. It shows only that the bound in Corollary B′ is at least L* + P/2. That this bound is loose is an observation on data.
- **Conjecture C.** It is refuted only for the constant 2 and for the "≤ 1.1 on 90 % of rows" form. Ratios reach 1058.04 (r = 4) on these data. Whether any absolute constant exists is open.
- **The figure "every r ≤ 4 row has ratio ≤ 1.095" is out of date and false.** It came from 18 rows. On the current data, 81 of the 323 rows with r = 4 have ratio > 2.
- **Theorem B's corollary needs n ≥ 2.** For n = 1, M = L*.
- **Originality.**
  - Theorem A′ is a specialisation of covering-radius rounding.
  - The two-sided form of Theorem A follows from A′ in one line.
  - The a = 1 splitting is Laniewski–Müller Prop. 5.2.
  - Lemma V is Laniewski–Müller Lemma 4.1.
  - Theorem S is the one item with plausible originality, subject to a literature search with library access.

## Licensing

- The repository is Apache-2.0.
- `Solvers/CSharp/vendor/VoltaMathEngine` keeps the license text of the engine it was copied from (`vendor/LICENSE.txt`).
