# Follow-up (2026-12) to "Research Paper 1" — local Zenodo V2 bundle

**Status: prepared locally, NOT uploaded.** Nothing here has been published. The V1 Zenodo package
is unchanged. A V2 deposit would carry every V1 file unchanged and add this folder (or
`Follow-up_2026-12.zip`). **Take the V1 files from the Zenodo record itself, not from the local
Downloads copy:** the local copy's `README.md` was overwritten after publication, and V1's
`SHA256SUMS` lists only the data files, not the top-level README/LIMITATIONS, so it cannot detect that.

All proofs and code here were produced with an AI (Claude). **No mathematician has read them yet.**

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

## What is new, by status

| Claim (ω = 3, Pasten derivation norms) | Status |
|---|---|
| `819/704 ≤ c₃ ≤ 3/2` | **fully machine-checked** (Lean 4 + Mathlib; only `propext`, `Classical.choice`, `Quot.sound`) |
| F1, F2 (two prime members), F3.4, F3.6; ratio = 1 as an equality for these classes; family-2 closed forms, `gcd(v₀) = 1`, `Δ` attained; Theorem A″ | **fully machine-checked** |
| `c₃ = 819/704` (Molossian theorem, part 1) | written proof (F4 + F5) + exact computation; **fully machine-checked, unconditional** (`R106.F5Done.c3_full`) |
| ratio = `c₃` only at `1 + 2047 = 2048`; every other triple `≤ 14/13`, equality only at `1 + 64 = 65` (Molossian theorem, parts 2–4; F6) | written reductions + exact computation; **fully machine-checked, unconditional** (`R106.F5Done.c3_full`, `not_strict_2048`, `R106.F6Done.gap13`, `R106.F6Attain.*`) |
| every class-(b) triple has ratio `< 26/25` | written reduction + computation |
| every computed class-(b) ratio equals 1 | computational observation only |
| characterisation of equality in A″ | **not found** (open) |
| Theorem B / Corollary B′ for r ≥ 4 | only final algebra formalised; needs Minkowski's second theorem (absent from Mathlib) |

Read first: `CONSOLIDATED_REPORT.md` (overview), then `REFEREE_REPORT.md` (adversarial review,
weakest links), `LEAN_STATUS.md`, `COMPUTATIONS.md`.

## Contents

- `F1_F2_ratio_one.md`, `F3_family1_reduction.md`, `F4_family1_supremum.md`,
  `F5_theoremA2_classb.md`, `F5_AUDIT.md`, `F6_gap_and_uniqueness.md`: written proofs.
- `lean/R106/`: the Lean project snapshot (identical to the sources that were built; build with
  `lake exe cache get && lake build`; `AXIOMS_*.txt` are the `#print axioms` outputs; 702 `theorem`/`lemma` declarations,
  no `sorry`/`axiom`/`native_decide`). Built from a fresh clone on 2026-12-02: exit 0, axiom output identical to
  `AXIOMS_F6.txt`; see `lean/R106/REPRODUCE.md`.
  `AXIOMS_geom_fam.txt` is an axiom printout kept from an earlier stage of this follow-up (its driver was later merged into
  the other `Ax*.lean` files); it is a record, not a build input.
- `certs/`: independent PARI/GP certificates (run `gp -q ratio_cert.gp gap_cert.gp`, etc.).
- `audit_gap/`: scripts and outputs of the independent adversarial audit of F6.
- `precode/frontier/theory/{adversarial,classb}/`: the Python solvers, at the paths the docs cite.
- `precode/runs/frontier/...`: exact run outputs cited in `COMPUTATIONS.md`. Each `*.err` file is the
  captured error stream of a run; an empty one means the run reported no errors.
- `SHA256SUMS`: SHA-256 of every file in this folder.

## Toolchain used

Lean `leanprover/lean4:v4.36.0` with Mathlib (pinned in `lake-manifest.json`); Python 3.14.6 with
python-flint 0.9.0; PARI/GP 2.19.1. Windows 11.

## Known limitations

- (Superseded 2026-12-02 night: the F4, F5 and F6 case analyses are now formalised and the class-(b)
  hypothesis is discharged in Lean; see `LEAN_STATUS.md`. Proposition F6.3, the class-(b) bound `26/25`,
  remains unformalised.)
- Two long confirmation runs (`fam1red pp 1e14 e≥2`, `pp 1e30 e≥4`) were stopped on 2026-12-02
  without finishing; their files hold partial output only (ratio > 1 only at 65 and 2048). No claim depends on them.
- Some comments in `classb_reduce.py` still quote the 115/704 constants (code is parameterised; see F6 §5).
- Literature items for a human check are listed in `REFEREE_REPORT.md` S4.4.
