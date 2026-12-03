# 2026-12 follow-up (V2) to "Research Paper 1"

**What this folder is.** New results obtained after the V1 Zenodo package was published. They are
kept separate from V1 and versioned on their own.

**Status.**

- **Published on GitHub** (2026-12-02), in the `main` branch of the public research repository, as
  `Research Paper 1/Follow-up_2026-12/` (release commit `2b63c2804e72a0c386fa70a6e60a7c5f1e386820`).
- **Deposited on Zenodo** (2026-12-03) as the Zenodo record [10.5281/zenodo.24766315](https://doi.org/10.5281/zenodo.24766315) (version 2, 2026-12-03; all versions: [10.5281/zenodo.24705746](https://doi.org/10.5281/zenodo.24705746)).
  The record holds the V2 overview manuscript and a pointer to the source code; the files of this
  folder are cited from this repository at the commit above. The V1 Zenodo record
  (10.5281/zenodo.24705747) is unchanged.
- **Take the V1 files from the Zenodo record itself, not from the local Downloads copy.** The local
  copy's `README.md` was overwritten after publication. V1's `SHA256SUMS` lists only the data files,
  not the top-level README/LIMITATIONS, so it cannot detect that.
- All proofs and code here were produced with an AI (Claude). **No mathematician has read them yet.**

## Contents

1. [Principal result](#1-principal-result)
2. [What is new, by status](#2-what-is-new-by-status)
3. [Where to start reading](#3-where-to-start-reading)
4. [What is in this folder](#4-what-is-in-this-folder)
5. [How to read the raw output files](#5-how-to-read-the-raw-output-files)
6. [Toolchain used](#6-toolchain-used)
7. [Known limitations](#7-known-limitations)

## 1. Principal result

**The Molossian Sharp Three-Prime Extremal and Gap Theorem.**

**Setting.** Take coprime positive integers with $`a + b = c`$ such that exactly three primes divide
$`abc`$ (that is, $`\omega(abc) = 3`$). Its *ratio* is

```math
\rho = \frac{M}{\max(\Delta/L_1,\ \lambda_1)},
```

built from Pasten's derivation norms (for any ordering of the three primes).

The theorem has four parts.

1. **Universal optimal bound: `819/704`.** Every such triple has $`\rho \le 819/704`$, and no smaller
   constant works ($`c_3 = 819/704`$).
2. **Unique global extremizer: `1 + 2047 = 2048`.** $`\rho = 819/704`$ holds only there (in either
   order of $`a, b`$); every other triple has $`\rho \lt 819/704`$.
3. **Optimal secondary bound: `14/13`.** Every triple other than `1 + 2047 = 2048` has
   $`\rho \le 14/13`$, and no smaller constant works.
4. **Unique secondary extremizer: `1 + 64 = 65`.** Apart from `2048`, $`\rho = 14/13`$ holds only
   there (in either order); every other triple has $`\rho \lt 14/13`$.

**Status.** Machine-checked **unconditionally** in Lean 4 + Mathlib, using only the standard axioms
(`propext`, `Classical.choice`, `Quot.sound`).

| Part | Lean theorem(s) |
|---|---|
| 1–2 | `R106.F5Done.c3_full`, `R106.F5Done.not_strict_2048` |
| 3–4 | `R106.F6Done.gap13` |
| optimality of `14/13` | `R106.F6Attain.not_sharp_65_all` (every `c0 < 14/13` fails at `65`) |
| failures at `65` and `2048` under every ordering | `R106.F6Attain.not_strict_65_all`, `not_sharp_2048_all`, `not_strict_2048_all` |

- Written proofs: F4 and F5 (parts 1–2), F6 (parts 3–4). Not yet read by a mathematician.
- Earlier sections of this material refer to these results as `c₃ = 819/704`, Corollary F6.2 and
  Theorem F6.1.

## 2. What is new, by status

All claims concern $`\omega = 3`$ and Pasten's derivation norms.

| Claim | Status |
|---|---|
| `819/704 ≤ c₃ ≤ 3/2` | **fully machine-checked** (Lean 4 + Mathlib; only `propext`, `Classical.choice`, `Quot.sound`) |
| F1, F2 (two prime members), F3.4, F3.6; ratio = 1 as an equality for these classes; family-2 closed forms, `gcd(v₀) = 1`, `Δ` attained; Theorem A″ | **fully machine-checked** |
| `c₃ = 819/704` (Molossian theorem, part 1) | written proof (F4 + F5) + exact computation; **fully machine-checked, unconditional** (`R106.F5Done.c3_full`) |
| ratio = `c₃` only at `1 + 2047 = 2048`; every other triple `≤ 14/13`, equality only at `1 + 64 = 65` (Molossian theorem, parts 2–4; F6) | written reductions + exact computation; **fully machine-checked, unconditional** (`R106.F5Done.c3_full`, `not_strict_2048`, `R106.F6Done.gap13`, `R106.F6Attain.*`) |
| every class-(b) triple has ratio `< 26/25` | written reduction + computation |
| every computed class-(b) ratio equals 1 | computational observation only |
| characterisation of equality in A″ | **not found** (open) |
| Theorem B / Corollary B′ for r ≥ 4 | only the final algebra is formalised; it needs Minkowski's second theorem, which is absent from Mathlib |

## 3. Where to start reading

1. `CONSOLIDATED_REPORT.md`: the overview.
2. `REFEREE_REPORT.md`: an adversarial review, listing the weakest links.
3. `LEAN_STATUS.md`: what is formalised, theorem by theorem.
4. `COMPUTATIONS.md`: every computer run and its result.

## 4. What is in this folder

- **Written proofs:** `F1_F2_ratio_one.md`, `F3_family1_reduction.md`, `F4_family1_supremum.md`,
  `F5_theoremA2_classb.md`, `F5_AUDIT.md`, `F6_gap_and_uniqueness.md`.
- **`lean/R106/`: the Lean project snapshot.**
  - It is identical to the sources that were built. Build with `lake exe cache get && lake build`.
  - 702 `theorem`/`lemma` declarations; no `sorry`, `axiom` or `native_decide`.
  - Built from a fresh clone on 2026-12-02: exit 0, axiom output identical to `AXIOMS_F6.txt`. See
    `lean/R106/REPRODUCE.md`.
  - `AXIOMS_*.txt` are the `#print axioms` outputs. `AXIOMS_geom_fam.txt` is an axiom printout kept
    from an earlier stage of this follow-up (its driver was later merged into the other `Ax*.lean`
    files); it is a record, not a build input.
- **`certs/`:** independent PARI/GP certificates (run `gp -q ratio_cert.gp gap_cert.gp`, etc.).
- **`audit_gap/`:** scripts and outputs of the independent adversarial audit of F6.
- **`precode/frontier/theory/{adversarial,classb}/`:** the Python solvers, at the paths the docs cite.
- **`precode/runs/frontier/...`:** exact run outputs cited in `COMPUTATIONS.md`.
- **`SHA256SUMS`:** SHA-256 of every file in this folder.

## 5. How to read the raw output files

The `.txt`, `.tsv`, `.out` and `.err` files are **exact machine outputs**. They are kept byte for byte
as the programs wrote them (their hashes are in `SHA256SUMS`), so they have not been rewritten for
readability. In short:

- **Run outputs** (`precode/runs/frontier/...`) are line-based. Each line starts with a tag: `GT1`
  marks a triple with ratio > 1, `DONE`, `STATS` or `SUMMARY` gives the totals, and a final `OK`
  means every built-in check passed. A file with no `DONE`/`OK` line is a run that did not finish.
- **`.tsv` files** are tab-separated tables with a header row.
- **Certificates** (`certs/*_cert.txt`) have one line per triple with its exact ratio, then a
  `SUMMARY` line.
- **`AXIOMS_*.txt`** have one line per Lean theorem, listing the axioms it depends on; it should read
  `[propext, Classical.choice, Quot.sound]`.
- **`*.err`** files are the captured error stream of a run. An empty one means the run reported no
  errors.

`COMPUTATIONS.md` §7 gives a file-by-file table.

## 6. Toolchain used

- Lean `leanprover/lean4:v4.36.0` with Mathlib (pinned in `lake-manifest.json`).
- Python 3.14.6 with python-flint 0.9.0.
- PARI/GP 2.19.1.
- Windows 11.

## 7. Known limitations

- *(Superseded on the night of 2026-12-02.)* The F4, F5 and F6 case analyses are now formalised, and
  the class-(b) hypothesis is discharged in Lean; see `LEAN_STATUS.md`. Proposition F6.3, the
  class-(b) bound `26/25`, remains unformalised.
- Two long confirmation runs (`fam1red pp 1e14 e≥2`, `pp 1e30 e≥4`) were stopped on 2026-12-02
  without finishing. Their files hold partial output only (ratio > 1 only at 65 and 2048). No claim
  depends on them.
- Some comments in `classb_reduce.py` still quote the 115/704 constants. The code itself is
  parameterised; see F6 §5.
- Literature items for a human check are listed in `REFEREE_REPORT.md` S4.4.
