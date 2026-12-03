# How to build and check the R106 Lean proofs (V2, 2026-12-02)

This file tells you how to rebuild the R106 Lean project from a clean checkout and confirm that the
headline theorems depend only on Lean's standard axioms.

## 1. Pinned versions

- Toolchain: `leanprover/lean4:v4.36.0` (`lean-toolchain`).
- Mathlib: tag `v4.36.0`, rev `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`. All transitive dependencies
  are pinned in `lake-manifest.json`.
- No dependencies beyond Mathlib's. No `native_decide`, `implemented_by`, `extern`, custom axioms or
  `sorry`; finite checks use `decide +kernel` (kernel evaluation with GMP-backed `Nat`).

## 2. Build from a clean checkout

```sh
git clone <this repository> R106 && cd R106
lake exe cache get        # downloads prebuilt Mathlib oleans for the pinned rev (optional; else Mathlib builds from source)
lake build R106           # builds every module listed in R106.lean
lake env lean AxF6.lean   # prints the axioms of the headline theorems; compare with AXIOMS_F6.txt
lake env lean AxF5.lean   # same for the c3 = 819/704 theorems; compare with AXIOMS_F5.txt
```

Expected: `lake build` exits 0; every line of the axiom printout reads
`depends on axioms: [propext, Classical.choice, Quot.sound]`.

## 3. Time and memory needed

- Wall time of `lake build R106` with Mathlib prebuilt: about 20 minutes on the author's machine
  (1235 s, 18,374 jobs, 2026-12-02).
- Peak memory: the largest single module (`R106/F6B3bii.lean`) peaks at about 7 GB. Build with at most
  2 parallel jobs on machines with less than 16 GB RAM (`LAKE_JOBS` / `-j`).
- The longest kernel checks are in `F6B3bii`, `F6B2`, `F6B3bi`, `F5B3bi`, `F6Fam1` (minutes each).

## 4. Headline theorems

Together these formalize **The Molossian Sharp Three-Prime Extremal and Gap Theorem**:

- universal optimal bound $`819/704`$;
- unique global extremizer $`1 + 2047 = 2048`$;
- optimal secondary bound $`14/13`$;
- unique secondary extremizer $`1 + 64 = 65`$.

| Name | File | Statement |
|---|---|---|
| `R106.F5Done.c3_full` | `R106/F5Final.lean` | sharp bound with $`c_3 = 819/704`$ for every $`\omega = 3`$ triple; optimality; strict off $`1 + 2047 = 2048`$ |
| `R106.F5Done.not_strict_2048` | `R106/F5Final.lean` | the strict $`819/704`$ bound fails at $`2048`$ (attainment) |
| `R106.F6Done.gap13` | `R106/F6Final.lean` | the $`14/13`$ gap theorem (`Gap13`, items 1–4) |
| `R106.F6Attain.not_strict_65_all` | `R106/F6Attain.lean` | strict $`14/13`$ fails at $`65`$ for every ordering of the primes and both orders of $`a, b`$ |
| `R106.F6Attain.not_sharp_65_all` | `R106/F6Attain.lean` | for every `c0 < 14/13`, sharp `c0` fails at $`65`$ for every ordering and both orders (optimality of $`14/13`$) |
| `R106.F6Attain.not_sharp_2048_all` | `R106/F6Attain.lean` | for every `c0 < 819/704`, sharp `c0` fails at $`2048`$ for every ordering and both orders |
| `R106.F6Attain.not_strict_2048_all` | `R106/F6Attain.lean` | strict $`819/704`$ fails at $`2048`$ for every ordering and both orders |

## 5. Verification records (build logs)

- Clean build (R106 outputs deleted, Mathlib kept): log `clean_build_F6_2026-12-02.log`.
- Fresh-clone build of this repository: log `clone_build_V2_2026-12-02.log`.

Both logs are kept with the follow-up material (`docs/followup_2026-12/lean/build_logs/`).

## 6. What a successful build does and does not show

It shows that the Lean statements are proved from Lean's standard axioms. Whether the Lean statements
say what the paper says is a separate question: see the definitions audits in `LEAN_STATUS.md`.

The quantities `lin`, `w`, Λ, `W`, sup norm, `Δ`, `L₁`, `M`, `λ₁` follow Pasten (arXiv 2106.16165,
(2.1), (2.2), §2.2) and Łaniewski–Müller (arXiv 2610.26490, §4, §7). The ratio bound itself
(Theorem S, `3/2`, `c₃`) is from the R10.6 paper, not from either of those sources.
