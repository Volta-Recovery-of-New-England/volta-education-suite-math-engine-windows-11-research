# Limitations

DRAFT for the author's approval. The theorems and proofs are in `Theoretical Mathematics/R10.6_theory.md`; the review record is in `Theoretical Mathematics/R10.6_adversarial_review.md`.

## AI involvement and verification status

- The solvers, scripts, certificates and the adversarial review were produced with AI assistance (Claude, Anthropic).
- Only an AI has checked the proofs in `R10.6_theory.md`. No mathematician has read them yet.
  - Every theorem, lemma and proposition is therefore **pending independent mathematical review**, including Theorem S.
  - Agreement between AI systems is not counted as verification.
- Formal verification is partial. `Lean/` checks 80 theorems in Lean 4 with Mathlib, with no `sorry` and only Lean's standard axioms (`Lean/AXIOMS.txt`).
  - Covered: Proposition G; Lemma V (general case); Lemma P; the algebraic parts of Lemma R; the arithmetic of Theorem S; §3.1 weak duality and breakpoint values; §3.2; Lemma D (weak direction); the one-dimensional and ratio steps of Theorems A, A′, B and Proposition Q; appendix §10.3–10.5.
  - Not covered: Minkowski's second theorem (not in Mathlib), Lemmas 1, 2 and E, the lattice geometry of Theorems A, A′ and B, strong LP duality (§3.1 equality, §10.1 strong direction), §10.2, Corollary B′, Conjecture C. So no theorem, Theorem S included, is fully formally verified.
  - A Lean proof shows the Lean statement is true. Whether each Lean statement says what the paper says has been checked only by an AI.
  - "Tested" means exact integer or rational computation over finite ranges.
  - "Re-derived" means a step-by-step reconstruction by an AI.

## What the computations do and do not show

- **Certified minimal norms.** Each value in `merged_all.out` comes from an exact branch-and-bound search.
  - Each certificate is checked separately by `Solvers/PARI-GP/check_cert.gp`.
  - That checker was also written with AI assistance. It rejects every corrupted certificate in `tamper_test.gp`, but it has not been reviewed by a person.
- **Certificates not checked.** 11 of the 22,784 rows in `gp_check_all.tsv` were skipped because the certificate took over 120 s; 9 of them have no certificate file. The other 22,773 passed.
  One R10.6 table row (33480783 + 445068860000000) has no certificate and no PARI/GP check, because writing the certificate took over 7,200 s.
- **Population tested.** The 22,630 rows are abc triples (rad(abc) < c), not all coprime triples. Theorem checks on them are evidence about that population only.
- **Finite ranges.** Finite data cannot prove or refute a statement about all triples. Absence of violations is evidence, not proof.
- **Corollary B′ test.** 482 of the 8,699 rows in `bprime.tsv` hit the search budget. They are untested, not passed.

## Deferred work (research applications)

Research Paper 1 is closed in its current scope. The following are not part of it and are left for later work:

- Formalising the rest of the theory in Lean: Minkowski's second theorem and Lemmas 1 and 2 (Theorem B, Corollary B′); Lemma E and the lattice geometry of Theorems A and A′ (completing Theorem S); strong LP duality (§3.1, §10.1); the search theorem of §10.2.
- Independent mathematical review of every proof, and human review of each Lean statement against the paper.
- A literature search with library access on the originality of Theorem S.
- The 482 Corollary B′ rows that hit the search budget, the 11 certificates whose PARI/GP check exceeded 120 s, and the one R10.6 table row whose check exceeded 7,200 s.
- Conjecture C: whether any absolute constant exists (§8 of the theory lists the open questions).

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
- This includes the vendored VES:ME V2027 engine in `Solvers/CSharp/vendor/`, which the copyright holder releases here under Apache-2.0.
- `vendor/VoltaMathEngine/NumericalMethods/Approximation/SobolDirectionNumbers.cs` contains Sobol direction numbers by F. Y. Kuo and S. Joe and keeps their BSD-style notice, as that notice requires.
