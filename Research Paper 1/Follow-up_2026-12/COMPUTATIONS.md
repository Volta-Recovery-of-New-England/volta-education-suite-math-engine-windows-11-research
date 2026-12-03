# Computations of the 2026-12 follow-up (V2)

**What this file is.** A record of every computer run in the follow-up: what each run computed, how
far it went, what it found, and where its output file is. The runs took place on 2026-12-01 and
2026-12-02.

**Status.**

- All runs used exact arithmetic: python-flint `fmpz`/`fmpz_mat` and Python's `fractions.Fraction`
  (the PARI/GP certificates in §5 use exact integer arithmetic too).
- All runs were launched hidden, at BelowNormal priority, on the author's machine. No cloud compute
  was used.
- These computations were run by an AI. Nobody else has reproduced them yet.
- **Finite searches are evidence, not proof.** The proofs are the written notes F1–F6 and the Lean
  project (`LEAN_STATUS.md`).

**The ratio.** Throughout, the *ratio* of a triple is

```math
\rho = \frac{M}{\max(L^*, \lambda_1)}, \qquad L^* = \frac{\Delta}{L_1},
```

with $`M`$, $`\Delta`$, $`L_1`$, $`\lambda_1`$ as in the V1 theory note §1. V1's Theorem S says
$`\rho \lt 3/2`$ for every triple with $`\omega(abc) = 3`$. Family 1 means $`a = 1`$; family 2 means
$`a \gt 1`$; "class (b)" is the part of family 2 with at most one prime member; "case (i)" and "case (ii)"
are the two cases of V1 §5.

## Contents

1. [Ratio sweeps for three primes](#1-ratio-sweeps-for-three-primes)
2. [Corollary B′ rerun of the 482 budget rows](#2-corollary-b-rerun-of-the-482-budget-rows)
3. [What was not run](#3-what-was-not-run)
4. [All runs and their final status](#4-all-runs-and-their-final-status)
5. [Independent exact certificate in PARI/GP](#5-independent-exact-certificate-in-parigp)
6. [Gap reruns at δ = 1/13](#6-gap-reruns-at-δ--113)
7. [How to read the output files](#7-how-to-read-the-output-files)

## 1. Ratio sweeps for three primes

**Script:** `precode/frontier/theory/adversarial/r3sweep.py`. It was written independently of the
main pipeline and of `fam1.py`.

**Method.**

- $`L_1`$ by exact enumeration of the vertices of the cube section.
- The lattice $`\Lambda`$ by LLL reduction.
- $`v_0 = (\mathrm{lin} \times w)/\gcd`$.
- $`M`$ by Lagrange reduction (`solve_fast`). Points with $`W = 0`$ are excluded by convexity. The
  docstring justifies the search window $`\lvert j \rvert \le 2`$.
- $`\lambda_1 = \min(M, \lVert v_0 \rVert)`$.

### 1.1 Validation before the sweeps

| Check | Triples | Mismatches |
|---|---|---|
| against `fam1.py` (closed form, independent code), prime powers up to 20000 | 956 | 0 |
| against the published pipeline: all 18 rows with $`r = 3`$ of `va_now.tsv`, plus 5 certified $`r = 3`$ rows | 23 | 0 |
| `solve` (layer method) against `solve_fast` (Lagrange reduction) | 4,215 | 0 |
| `fam1.py` against `solve_fast`, $`s \lt 200`$, $`c \le 10^{30}`$ | 149 | 0 |
| **family 2, $`c \le 10^7`$: count and case (ii) against the published V1 §5 census** | **1,306,186** (published: 1,306,186) | case (ii): 0 (published: 0) |

### 1.2 Results

Outputs are in `precode/runs/frontier/ratio_sweep/run2/`. The files in the parent folder
`ratio_sweep/` are a superseded first run with a logging bug (see `SUPERSEDED_README.txt` there). **Do not cite the first run.**

| Run | Coverage | Triples | Case (ii) | Ratio > 1 | Max ratio |
|---|---|---|---|---|---|
| `fam1_1e8_{0,1,2}` | family 1, prime-power member $`P \le 10^8`$ (so $`c \le 10^8 + 1`$) | 963,159 | 909 | 2 | 1.163352 (`1+2047=2048`) |
| `fam1pp_{0,1,2}` | family 1, $`P = s^g`$ with $`g \ge 2`$, $`P \le 10^{30}`$ ($`g = 2`$: $`s \le 10^8`$; $`g = 3`$: $`s \le 10^7`$; $`g \ge 4`$: $`s \le 10^6`$) | 385,449 | 6 | 2 | 1.163352 (same) |
| `fam2_1e7_validation` | family 2, $`c \le 10^7`$ | 1,306,186 | 0 | 0 | 1 |
| `fam2_1e8_r_{0,1,2}` | family 2, $`c \le 10^8`$ | 11,178,238 | 0 | 0 | 1 |

- The **only** triples with ratio > 1 found anywhere are `1 + 64 = 65` (ratio 1.076923) and
  `1 + 2047 = 2048` (ratio 1.163352). Both are in family 1, and in both the prime-power member has
  exponent at least 2. That is consistent with Proposition F1.
- **Family 1, case (ii), $`c \le 10^7`$:** 130,554 triples, 474 of them in case (ii). This matches the
  474 published in V1. All 468 case-(ii) triples whose prime-power member has exponent 1 have
  $`M = L^*`$.
- The `fam1pp` coverage is bounded by $`s`$ as shown; it is **not** a sweep of all $`c \le 10^{30}`$.

### 1.3 Family-2 closed forms (Proposition F2)

Checked against direct computation on 157,422 family-2 triples with $`c \le 10^6`$:

- formula mismatches: 0;
- criterion mismatches: 0;
- triples with at least two prime members: 156,344, of which 0 fail the criterion.

## 2. Corollary B′ rerun of the 482 budget rows

**Folder:** `precode/runs/frontier/q101/bp2/`.

- **Why.** V1's final run of Corollary B′ left 482 rows untested because they hit the search budget.
- **Setup.** Those rows were rerun with a node budget of $`10^8`$ per row (the published run used
  $`2 \cdot 10^6`$, the default of `bprime.py`), in 10 shards: `in_k.tsv` → `out_k.tsv`.
- **The published `bprime_final.tsv` is unchanged.**
- **Final result** (all 10 shards finished; checked 2026-12-02 about 01:20): 383 rows hold, 99 rows hit
  the budget again, **0 violations**. See the `q101/bp2` row in §4.
- Rows that hit the budget are **untested, not passed**.
- *Interim status, kept for the record:* at 20:24 on 2026-12-01, 272 of the 482 rows were done
  (224 hold, 48 at budget, 0 violations).

## 3. What was not run

- **Rechecks.** The 11 certificates whose check took over 120 s, and the 5 four-hour timeout rows,
  were not rechecked. This was optional, and the B′ shards were using the cores. (The 5 timeout rows
  are not identified individually in this bundle.)
- **Cloud compute.** None was used, under the user's safeguards.

## 4. All runs and their final status

This table was kept up to date during the night of 2026-12-01 (last full update about 23:30 EST,
with interim updates at 21:25 and 22:15) and completed on 2026-12-02. Outputs are in
`precode/runs/frontier/ratio_sweep/run2/` unless stated otherwise. Every job ran hidden at BelowNormal
priority on the author's machine; no cloud compute.

### 4.1 Sweeps

| Job | Coverage | Status | Triples | Case (ii) | Ratio > 1 | Cross-check failures |
|---|---|---|---|---|---|---|
| `fam2_1e8_r_{0,1,2}` (`r3sweep.py`) | family 2, $`c \le 10^8`$ | **done** | 3,725,685 + 3,727,169 + 3,725,384 = 11,178,238 | 0 | 0 | — |
| `fam2b_1e16_{0..3}` (`fam2b.py`) | family 2 class (b) (at most one prime member), odd member $`p^e`$, $`e \ge 2`$, $`p^e \le 10^{16}`$ | **done** (each shard about 3,310 s) | 6,030,648 + 6,036,090 + 6,038,336 + 6,037,655 = **24,142,729** | 0 | 0 | 0 |
| `fam1s_1e40_R2000` (`fam1s.py`) | family 1, $`N = r_1^{e_1} r_2^{e_2} \le 10^{40}`$, $`r_1 \lt r_2 \le 2000`$, $`N \pm 1`$ a prime power | **done** | 15,486 | — | 2 (65, 2048) | 0 |
| `fam1s_1e100_R100` | same, $`N \le 10^{100}`$, primes up to 100 | **done** | 7,867 | — | 2 (same) | 0 |
| `fam1s_1e20_R20000` | same, $`N \le 10^{20}`$, primes up to 20000 | **done** | 31,855 | — | 2 (same) | 0 |
| `fam1red_check_3e6` (`fam1red.py check`) | every family-1 triple with prime-power member up to $`3 \cdot 10^6`$; all F3 assertions | **done** 2026-12-02 02:06 (started 2026-12-01 20:52; `STATS … OK`) | 46,978 | 0 | 2 (65, 2048) | 0 |
| `fam1red_pp_1e14_e2`, `fam1red_pp_1e30_e4` | family 1 with $`P = p^e`$, $`e \ge 2`$ (resp. $`e \ge 4`$), $`P \le 10^{14}`$ (resp. $`10^{30}`$); all F3 assertions | **stopped without finishing** (see note below) | — | — | 2 so far (each) | 0 so far |
| `fam1red_synth` | random reduced data: brute-force $`M`$ against the F3 formula | **done**: 2,000,000 instances, `bad 0`, `OK` | — | — | — | 0 |

**Note on the two stopped runs.** Both started 2026-12-01 20:52. At the freeze (2026-12-02 07:25)
they were still running with no `DONE` line, and their output files were committed as they stood.
They were stopped on 2026-12-02 without finishing; the files were not changed afterwards.

- `pp_1e14_e2`: `PAIRS 50548`, then `GT1` lines for `1+64=65` (ratio 1.076923) and `1+2047=2048`
  (ratio 1.163352) only.
- `pp_1e30_e4`: `PAIRS 159423` (written 04:44), then the same two `GT1` lines only.

No claim depends on these two runs.

### 4.2 Finite candidate sets, Corollary B′ and Theorem A″ checks

| Job | Coverage | Status | Triples | Ratio > 1 | Cross-check failures |
|---|---|---|---|---|---|
| `q101/bp2` (`bprime.py`, budget $`10^8`$) | the 482 published budget rows of Corollary B′ | **done** (all 10 shards; checked 2026-12-02 about 01:20) | holds 383, budget 99 (sum 482) | | **0 violations** |
| `fam1_sup` (`fam1_sup.py`) | the finite candidate set of Proposition F4: every family-1 triple that could have ratio $`\ge 819/704`$ | **done** (43 s) | 608 | 2 (65, 2048); $`\ge 819/704`$ only 2048 | 0 (F3 formula against `solve_fast`) |
| `classb_reduce run` (`theory/classb/classb_reduce.py`) | the finite candidate set of the F5 §3 reduction: every class-(b) triple that could have A″ bound $`\ge 819/704`$ (1,294 jobs, 245,100 cells) | **done** | 4,373 (largest $`c`$ about $`1.68 \cdot 10^{15}`$) | 0; none $`\ge 819/704`$ | 0 (all solved) |
| `classb_reduce_firstwindow` | same, with the earlier B1-B window $`[r-1, r+2]`$ (first run, kept) | **done** | 4,388, a superset of the 4,373; the 15 extra have A″ bound 1 | 0 | 0 |
| `selftest.py 1/25` | the reduction rerun at $`\delta' = 1/25`$, compared with brute force over all class-(b) triples with $`c \le X`$: every triple with A″ bound $`\ge 1 + \delta'`$ must be enumerated | **PASS** (single target `2+25=27`; 619,487 enumerated). At $`\delta' = 1/50`$ the precondition of the B1-B lemma fails and the script aborts by design | — | — | 0 |
| `verify_cf.py` | F5 closed forms ($`v_0`$, $`L^*`$, $`t`$, $`c`$) against `solve_fast`, all cases | **done** | 4,373 (region) + 15,715 (all class (b), $`c \le 10^9`$) = 20,088 | — | **0 mismatches**; 0 triples with A″ bound $`\ge 819/704`$ |
| `stress_A2.py` | Theorem A″ on random integer planes, $`M`$ by brute force over a box | **done** | 4,500 planes (171 in case (ii)) | — | 0 violations; largest $`(M - L^*)/(\sigma_1\sigma_2/(\sigma_1+\sigma_2))`$ = 1.0000 (sharp) |

### 4.3 Remarks

- In `fam1s`, every triple with $`A' \ge m^2 + B`$ (the necessary condition of F3.4 for ratio > 1), and
  every ratio > 1 triple, was re-solved with the lattice solver `solve_fast`; all agreed. Across all
  `fam1s` runs only **4** triples meet the necessary condition, and only `1 + 64 = 65` and
  `1 + 2047 = 2048` have ratio > 1.
- `fam2b` targets exactly the part of family 2 not covered by Proposition F2 (F2 is machine-checked).
  Since `kmax = bit_length(X) = 54`, the run is **complete for every class-(b) triple with
  $`c \le 10^{16}`$** (and covers some larger ones). It found no case-(ii) triple and no ratio > 1.
  The smallest $`\lVert v_0 \rVert / L^*`$ seen is $`5/3`$, at `2 + 25 = 27` (ratio 1, case (i)); the
  next values are $`5/2`$ and 68.1.
- These are finite searches. They are evidence for, not a proof of, the statement "the only triples
  with ratio > 1 are 65 and 2048".

## 5. Independent exact certificate in PARI/GP

**Folder:** `certs/`, 2026-12-02.

**Purpose.** To recompute the ratio on both finite candidate sets (F4: 608 triples; F5 §3: 4,373
triples) with code that shares nothing with the Python pipeline (`solve_fast`, `fam1_sup.py`,
`closed.py`), and to check Lean's family-2 closed forms (`ClosedF2.lean`) against exact lattice values.

**Method (`ratio_cert.gp`).** It starts from the raw triple $`(a, b, c)`$ only.

1. It builds Pasten's `lin` and `w` from the factorisation.
2. The integer plane comes from `matkerint` followed by `qflll`.
3. $`\Delta`$ is the gcd of $`W`$ on a basis.
4. $`L_1`$ is the maximum of $`W`$ over the vertices of the section.
5. $`M'`$ and $`\lambda_1`$ come from a **complete** enumeration of the lattice points with squared
   Euclidean norm at most $`3B^2`$, where $`B`$ bounds both minima. The enumeration (`enum2`) uses
   exact integer arithmetic.

A first version used `qfminim`, which aborted with "precision too low" on a class-(b) triple with
large entries. It was replaced; the outputs below come from the exact version.

**Inputs.**

- `f4_triples.gp`: dumped from `fam1_sup.py` by `precode/frontier/theory/adversarial/fam1_sup_dump.py`.
- `classb_region_triples.gp`: extracted from `precode/runs/frontier/classb/classb_reduce_run.txt`.

**Results.**

| Input | Triples | Largest exact ratio | Ratio > 1 | Ratio > 819/704 | Closed-form checks (family 2) |
|---|---|---|---|---|---|
| F4 set (`f4_cert.txt`) | 608 | **819/704** at `1 + 2047 = 2048` | `1+64=65` (14/13), `1+2047=2048` (819/704) | 0 | — |
| F5 class-(b) set (`classb_cert.txt`) | 4,373 | **1** (every triple) | none | 0 | **0 failures**: $`\gcd(v_0) = 1`$, $`\Delta_{\mathrm{cf}}`$ = exact $`\Delta`$, $`L_{1,\mathrm{cf}}`$ = exact $`L_1`$ on all 4,373; largest Lean A″ bound (`F5Ineq` left/right) = **47/45** |

**What this shows.**

- Both finite sets agree exactly with the Python results of §4.
- On the class-(b) set, `F5Ineq (819/704)` holds for every triple checked. When this was written, it
  (or its case-(ii)-only form `ClassBIneqII`, or the strict form `ClassBIneqIIS`) was the only
  remaining Lean hypothesis for class (b) (`ClassBIneq`, `Attain.lean`).
  > **Update (2026-12-02, final stage).** That hypothesis has since been discharged in Lean; the
  > c₃ theorem is unconditional (`R106.F5Done.c3_full`). See `LEAN_STATUS.md`.
- $`\gcd(v_0) = 1`$ and the attainment of $`\Delta`$ also agree with the lattice values here; both are
  Lean theorems for every family-2 triple.
- This is a computation on the finite candidate sets. It does not prove the written F4 and F5
  reductions to those sets.

**SHA-256** of the bytes as stored (`certs/.gitattributes` disables line-ending conversion; the two
`*_cert.txt` outputs have CRLF line endings, as written by GP on Windows):

| File | SHA-256 |
|---|---|
| `ratio_cert.gp` | `cd8ade835633b0a80ae8ee2e0c470607acb04e9452549cdf167b5ed92fb12b1f` |
| `f4_triples.gp` | `7998769f9c0e443f6b45d5e837ee400fd9313abb4aa8a7e3afc1e46c11d33dbb` |
| `classb_region_triples.gp` | `bd85607c506c22aa1285bf832bf4bc2b5b229148bd57aa5acf426ba7ea1d8300` |
| `f4_cert.txt` | `f0adcfa87f56264ae49b1ec9d2fc8e5f20434ba947691e08fff835a9b1061a56` |
| `classb_cert.txt` | `80e942b67729ffc5a72ca4d8780c386bde3c824e742327012ee77a9d43df7d93` |

## 6. Gap reruns at δ = 1/13

These support `F6_gap_and_uniqueness.md` (2026-12-02). Outputs are in
`precode/runs/frontier/gap_1_13/`. Run hidden and locally; no cloud compute.

| Job | Coverage | Result |
|---|---|---|
| `fam1_sup.py` with `FAM1_DELTA=1/13` (v2, the run of record: `fam1_sup_1_13_v2.txt`) | the F4 region at $`\delta = 1/13`$: 28,128 odd $`(p, e)`$, 946 shape rows with $`p = 2`$ ($`N \le 620729`$), $`2^e`$ for $`e \le 32`$ | **2,812** triples, 0 disagreements (F3 formula against `solve_fast`); ratio $`\ge 14/13`$ only at `1+64=65` (14/13) and `1+2047=2048` |
| same, v1 (`fam1_sup_1_13.txt`, kept, superseded) | as v2, but $`2^e`$ only for $`e \le 25`$ (E0 was hard-coded for $`\delta = 115/704`$; shape (1,1) needs $`e \le 26`$) | 2,809 triples, same result |
| `fam1_sup.py` at the default δ (`fam1_sup_default_rerun.txt`) | regression test after the script edits | identical to `ratio_sweep/run2/fam1_sup.txt` (608 triples) except for the output label |
| `classb_reduce.py run` with `CLASSB_DELTA=1/13` (`classb_reduce_1_13.txt`) | the F5 §3 region at $`\delta = 1/13`$: 2,102 jobs, 13.3 M cells | **95,020** class-(b) triples, all solved; largest ratio **1**; largest closed-form A″ bound **47/45** (at 2+25=27); none $`\ge 14/13`$; 0 `t` mismatches; 50 s. The field printed as `ge_819/704` means $`\ge 1 +`$ `CLASSB_DELTA` (the label was fixed afterwards in the script) |
| `certs/gap_cert.gp` (GP, with `ratio_cert.gp`) | the triples 65, 2048, 13, 17, 29, 27, from the raw triples | ratios 14/13, 819/704, 1, 1, 1, 1 |

SHA-256:

```
87d6ac18a486fa9cd779310151cebfe21a15b431ce6324e7840eb31fb15ab5e0  gap_cert.gp
64e60c596d8957909b1a72853c053989909c7fe57aa23578343fb57960e6a721  gap_cert.txt
```

## 7. How to read the output files

The `.txt`, `.tsv`, `.out` and `.err` files are **exact program outputs**. They are kept byte for byte
as the programs wrote them and are not edited for readability; this section explains how to read them.

| Files | What they contain | How to read them |
|---|---|---|
| `precode/runs/frontier/ratio_sweep/run2/fam1_*.txt`, `fam2_*.txt` (sweeps by `r3sweep.py`) | sweep output, one file per shard | A `GT1` line is a triple with ratio > 1 (ratio, then the triple, then $`M`$, $`L^*`$, $`\lVert v_0 \rVert`$ and the case). The `DONE` line gives the shard's totals (`triples`, `case_ii`, `ratio_gt_1`). The `TOP` lines list the largest ratios seen. |
| `ratio_sweep/run2/fam2b_*.txt`, `fam1s_*.txt`, `fam1red_*.txt` | class (b), `fam1s` and F3-reduction checks | `REC` (fam2b) and `CAND` (fam1s) lines are individual triples worth recording; `CKPT` lines are checkpoints; the `DONE` line gives the totals (`bad` = failed cross-checks). The `fam1red` files print `PAIRS`, `GT1` lines, then a `STATS {...}` line and a final `OK` when every assertion passed. A file with no `DONE` or `OK` line is a run that did not finish (§4.1). |
| `ratio_sweep/run2/fam1_sup.txt`, `gap_1_13/fam1_sup_*.txt` | the F4 candidate set | Header lines (`ODD`, `TWO`) describe the region searched; `GT1` lines are the triples with ratio > 1; the `DONE` line gives the number of triples, `bad` (disagreements with `solve_fast`) and the maximum ratio. |
| `classb/classb_reduce_*.txt`, `gap_1_13/classb_reduce_1_13.txt` | the F5 §3 candidate region | `PLAN` lines give the search bounds; each `TRIPLE` line is one class-(b) triple with its subcase, its closed-form A″ bound (`Abound`), its exact ratio and its case; the `DONE` line gives the totals. |
| `q101/bp2/out_*.tsv` | Corollary B′ rerun | Tab-separated with a header row; one row per triple. The `status` column reads `holds`, or `budget` (the node budget ran out: untested). |
| `certs/*_cert.txt`, `certs/gap_cert.txt` | PARI/GP certificates | One line per triple: the triple, its exact ratio, $`M'`$, $`\lambda_1`$, $`\Delta`$, $`L_1`$. The final `SUMMARY` line gives the count, the maximum ratio and the triples with ratio > 1. |
| `audit_gap/out*.txt`, `audit_gap/log_f1.txt` | outputs of the independent audit of F6 | Printed by the scripts in the same folder (`*.gp`, `*.py`). |
| `lean/R106/AXIOMS_*.txt` | Lean `#print axioms` output | One line per theorem: `'R106.…' depends on axioms: [propext, Classical.choice, Quot.sound]`. Those three are Lean's standard axioms. |
| `*.err` | the error stream captured from a run | Empty means the run reported no errors. |
