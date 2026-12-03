# Changelog

## V2 (2026-12-02; published on GitHub at commit `2b63c28`; deposited on Zenodo 2026-12-03, DOI 10.5281/zenodo.24766315)

Added the folder `Follow-up_2026-12/`. No V1 file changed.

### Principal result

**The Molossian Sharp Three-Prime Extremal and Gap Theorem**, in four parts:

1. universal optimal bound `819/704`;
2. unique global extremizer `1 + 2047 = 2048`;
3. optimal secondary bound `14/13`;
4. unique secondary extremizer `1 + 64 = 65`.

It is machine-checked unconditionally in Lean (`R106.F5Done.c3_full`, `not_strict_2048`,
`R106.F6Done.gap13`, `R106.F6Attain.*`, including `not_sharp_65_all` for the optimality of `14/13`;
standard axioms only). **The conditional Lean statements listed below are superseded by it.**

### Written proofs

F1–F6:

- ratio 1 for most of families 1 and 2;
- exact reduction of family 1;
- family-1 supremum 819/704;
- Theorem A″ and class (b);
- `c₃ = 819/704`;
- gap 14/13 and uniqueness of 2048.

### Lean

- `theorem`/`lemma` declarations in `R106/*.lean`, counted the same way for both: V1 80, now 702
  (622 added). This is a count of declarations, not a measure of mathematical weight.
- New, fully checked: F1, F2, F3.4, F3.6, ratio-1 equalities, the record triple exactly
  (`c₃ ≥ 819/704`), A″, family-2 closed forms, non-vacuity of Theorem S.
- *Intermediate conditional statements (superseded by the unconditional theorem above):*
  - `c3_eq_ineq` gives `c₃ = 819/704` conditional on `Fam1Hyp` and `ClassBIneq`;
  - `c3_eq_ineq_ii` needs only the weaker, case-(ii)-only `ClassBIneqII`;
  - `c3_unique` gives the strict bound for every triple other than `1 + 2047 = 2048`, conditional on
    the strict hypotheses `Fam1HypS` and `ClassBHypS`;
  - `c3_unique_ineq` replaces `ClassBHypS` by the strict closed-form inequality `ClassBIneqIIS`.

### Computation

- Independent ratio solver and sweeps (families 1 and 2; class (b) to `10^16`).
- Corollary B′ rerun of the 482 budget rows: 0 violations; 99 rows still at budget, which means
  untested.
- PARI/GP certificates.
- δ = 1/13 gap reruns.

### Adversarial reviews

`REFEREE_REPORT.md` (Updates 1–4), `F5_AUDIT.md`, `audit_gap/`.
