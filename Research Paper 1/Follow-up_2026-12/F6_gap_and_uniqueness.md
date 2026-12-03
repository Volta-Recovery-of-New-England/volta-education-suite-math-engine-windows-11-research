# Second-largest ratio, uniqueness of the extremal triple, and family constants (F6)

**Status: new, unpublished. A written reduction by an AI (not read by a mathematician) plus exhaustive exact computation. NOT machine-checked.** The reductions are those of F4 (family 1) and F5 §3 (class (b)), rerun at the smaller threshold $`\delta = 1/13`$. Their analytic inputs are machine-checked in Lean:

- F3.6 (`F3b.lean`);
- Theorem A″ (`APrime2.lean`);
- F2 (`F2.lean`, family 2 with $`\ge 2`$ prime members has ratio 1);
- the classification (`Classify.lean`);
- the record value (`Record.lean`).

Uniqueness of 2048 (F6.2) is in Lean conditionally: `R106.Unique.c3_unique` / `c3_unique_ineq` (`Unique.lean`). The 14/13 gap is not.

Follow-up 2026-12 (V2), 2026-12-02. The Zenodo package is unchanged.

> **Update 2026-12-02 (night):** Theorem F6.1 (the 14/13 gap, with attainment at 65) and Corollary F6.2 (uniqueness of 2048) are now **machine-checked unconditionally** in Lean: `R106.F6Done.gap13` (`R106/F6Final.lean`) and `R106.F5Done.c3_full` / `not_strict_2048`. Axioms: `[propext, Classical.choice, Quot.sound]`; clean build 2026-12-02. See `LEAN_STATUS.md` (F6 section) for the exact statement (items 3–4 are stated for specific orderings). Proposition F6.3 (family constants beyond 14/13, the class-(b) bound 26/25) is **not** machine-checked. The status line above is kept as written before formalization.
>
> **Update 2026-12-02 (late night, final stage):** the failures at 65 and 2048 are now also machine-checked under every ordering of the primes and both orders of $`a, b`$, and the optimality of $`14/13`$ is an explicit theorem: `R106.F6Attain.not_sharp_65_all`, `R106.F6Attain.not_strict_65_all`, `R106.F6Attain.not_sharp_2048_all`, `R106.F6Attain.not_strict_2048_all` (separate theorems; `Gap13` itself is unchanged). See `LEAN_STATUS.md`.

## Contents

- [Notation](#notation)
1. [Statements](#1-statements)
2. [Proof of F6.1 (reductions at delta = 1/13)](#2-proof-of-f61-reductions-at-delta--113)
   - [2.1 Family 1](#21-family-1)
   - [2.2 Class (b)](#22-class-b)
   - [2.3 Conclusion](#23-conclusion)
3. [Independent checks](#3-independent-checks)
4. [A″ equality: what is and is not known](#4-a-equality-what-is-and-is-not-known)
5. [Records](#5-records)

## Notation

Notation as in F3–F5. The general symbols ($`\Lambda`$, $`W`$, $`\Delta`$, $`L_1`$, $`L^*`$, $`M`$, $`\lambda_1`$, $`v_0`$, ratio $`= M/\max(L^*, \lambda_1)`$) are recalled in `F1_F2_ratio_one.md`; the family-1 symbols ($`p^e`$, $`r_i`$, $`e_i`$, $`m`$, $`K_0`$) in `F3_family1_reduction.md` §1; $`\rho = (1-\delta)/\delta`$ (a constant, not the ratio) and $`C = 4\rho/\delta`$ in `F4_family1_supremum.md` §2; the class-(b) quantities ($`\gamma`$, $`\tau`$, the necessary conditions (N1), (N2−), (N2+), the steps B1–B3 and the A″ bound) in `F5_theoremA2_classb.md` §2–§3. $`c_3`$ is the best constant in Theorem S for $`\omega = 3`$. In the table of §3, the column $`M'`$ is named as in the GP certificate output.

## 1. Statements

> Theorem F6.1 and Corollary F6.2, together with $`c_3 = 819/704`$ (F4, F5), form **The Molossian Sharp Three-Prime Extremal and Gap Theorem**: universal optimal bound $`819/704`$; unique global extremizer $`1 + 2047 = 2048`$; optimal secondary bound $`14/13`$; unique secondary extremizer $`1 + 64 = 65`$. Machine-checked unconditionally (see the update note above).

**Theorem F6.1 (gap).** Every $`\omega = 3`$ coprime triple $`a + b = c`$ other than $`1 + 2047 = 2048`$ has

```math
\text{ratio} \le 14/13,
```

with equality only for $`1 + 64 = 65`$.

So the two largest values of the ratio over $`\omega = 3`$ are $`819/704 = 1.16335\ldots`$ (only at 2048) and $`14/13 = 1.07692\ldots`$ (only at 65), and the gap is $`819/704 - 14/13 = 791/9152`$.

**Corollary F6.2 (uniqueness).** $`\text{ratio} = c_3 = 819/704`$ holds for exactly one $`\omega = 3`$ triple, $`1 + 2047 = 2048`$.

**Proof.**

1. This needs only the original thresholds: F4 gives equality in family 1 only at 2048.
2. F5 §3–4 shows that no class-(b) triple has A″ bound $`\ge 819/704`$. Both F4 and F5 use the non-strict $`\ge 1 + \delta`$.
3. F2 gives ratio 1 for the rest of family 2.
4. F6.1 gives the same conclusion independently. ∎

**Proposition F6.3 (family constants).**

| Family | Supremum of the ratio | Attained at | Status |
|---|---|---|---|
| family 1 ($`1 + b = c`$) | $`819/704`$ | $`1 + 2047 = 2048`$ only | F4 (written reduction + computation); value at 2048 Lean (`Record.lean`) |
| family 1 without 2048 | $`14/13`$ | $`1 + 64 = 65`$ only | F6.1 (written reduction + computation, two solvers + GP at 65) |
| family 1 without 2048, 65 | $`\le 14/13`$ (each such triple has ratio $`\lt 14/13`$); exact value not determined | — | F6.1 |
| family 2, $`\ge 2`$ prime members | $`1`$ (every triple) | every triple | **Lean** (`F2.lean`) |
| family 2, class (b) | $`\le 26/25`$ (each triple has ratio $`\lt 26/25`$) | — | written reduction (F5 §3 at $`\delta' = 1/25`$) + computation |

- **Class (b), computational observation.** The exact ratio equals 1 for every class-(b) triple ever computed. That covers
  - the complete search with $`c \le 10^{16}`$ (`fam2b`, 24.1 M triples);
  - the $`\delta = 1/13`$ region (95,020 triples);
  - the $`\delta' = 1/25`$ region (619,487 triples).
- **This is not a proof that the class-(b) supremum is 1.** The reductions only exclude A″ bounds $`\ge 1 + \delta`$, and the A″ bound exceeds 1 on some triples. For example, at $`2 + 25 = 27`$ the bound is $`47/45`$ while the ratio is 1.

## 2. Proof of F6.1 (reductions at delta = 1/13)

Put $`\delta = 1/13`$. A triple with ratio $`\ge 1 + \delta = 14/13`$ is not in family 2 with $`\ge 2`$ prime members (F2). By the classification it is in family 1 or in class (b).

### 2.1 Family 1

F4 §2 is written for general $`\delta`$ ($`\rho = (1 - \delta)/\delta`$, $`C = 4\rho/\delta`$). Every step uses only ratio $`\ge 1 + \delta`$ and $`\delta`$-free arithmetic. The constants at $`\delta = 1/13`$ are:

- $`\rho = 12`$ and $`C = 624`$;
- shape $`(1,1)`$ for $`p = 2`$: $`e \le (2/\delta)(1 + 2^{-e})`$, that is, $`e \le 26`$;
- $`e = 1`$ (prime member) has ratio 1 by F1, that is, F3.4 with $`K_0 \le m`$ (F3 §4); no $`\delta`$ is involved.

`fam1_sup.py` with `FAM1_DELTA=1/13` enumerates the region exactly:

| Item | $`\delta = 115/704`$ (F4) | $`\delta = 1/13`$ |
|---|---|---|
| odd $`(p, e)`$ pairs | 4,744 ($`e = 2`$: $`p \le 45263`$) | 28,128 ($`e = 2`$: $`p \le 330067`$; $`e \le 11`$) |
| $`p = 2`$, other shapes: rows / $`N_{\max}`$ | 150 / 28,037 | 946 / 620,729 |
| $`p = 2`$ exponents evaluated | $`e \le 20`$ | $`e \le 32`$ (v2; covers $`e \le 26`$) |
| family-1 triples evaluated | 608 | 2,812 |
| F3 formula vs `solve_fast` disagreements | 0 | 0 |
| ratio $`\ge 1 + \delta`$ | $`1+2047=2048`$ | $`1+64=65`$ (14/13), $`1+2047=2048`$ (819/704) |

**Hard caps checked.** At $`\delta = 1/13`$ the largest enumerated values are

- $`r_1, r_2 \le 281`$ (cap $`10^4`$);
- $`e_1, e_2 \le 5`$ (cap 11). No pair with $`\max(e_1, e_2) \ge 10`$ passes the $`3^{e_1+e_2-2}`$ test.

The odd-$`p`$ loop's stopping rule is justified by the monotonicity in F4 §2, which does not involve $`\delta`$.

### 2.2 Class (b)

F5 §2 (necessary conditions (N1), (N2−), (N2+)) is written for general $`\delta`$. Here $`\gamma = \delta/(1 - \delta) = 1/12`$ and $`\tau = 1/(1/2 + \delta) = 26/15`$.

F5 §3 was written with the constants of $`\delta = 115/704`$. Re-reading it at $`\delta = 1/13`$:

| §3 step | $`\delta`$-dependent ingredient | At $`\delta = 1/13`$ |
|---|---|---|
| B1-A | $`s \le 1/\gamma`$ | $`s \le 1/\gamma = 12`$, so $`s \le 11`$ since $`s`$ is an odd prime (as the auditor's recomputation below uses). The script uses the larger cap `smax` $`= \lfloor 1/\gamma\rfloor = 12`$ (a superset), constants `smax(smax+1)/δ` and `smax(smax+1)/(2δ)` (the note's "30", "15" are the `smax = 5` values) |
| B1-B, $`R_p \gt 1`$ | $`\mathrm{term}_s \ge 3R_p \gt \tau`$ | needs $`\tau \lt 3`$: $`26/15`$ ✓ |
| B1-B, $`e \ge 3`$ | $`s \le p/(e\gamma) \lt p^e`$ and the pinning lemma, both from $`e\gamma\cdot 3^{e-1} \gt 1`$ | $`3\cdot 9/12 \gt 1`$; asserted at runtime (`den > 0`) ✓ |
| B1-B, $`e = 2`$ | $`\mathrm{term}_{p^2} \ge s \ge 3 \gt \tau`$; $`k \le 8\tau`$; $`p^2 \le 2^k + s`$ | $`k \le 13`$, $`p \le 93`$. The job enumerates **every** arrangement of the third member ($`p^2 \pm 2^k`$, $`2^k - p^2`$). So it does not need $`s \lt p^2`$, which fails at $`\delta = 1/13`$ for $`p \in \{3, 5\}`$. The resulting triples $`4+9=13`$, $`8+9=17`$, $`4+25=29`$ are enumerated (A″ bound 1, ratio 1; GP-certified, §3) |
| B2, B3 | caps from (N1)/(N2−) with $`\gamma`$, $`\delta`$; $`e \gt f`$ and $`e = f`$ exclusions are $`\delta`$-free | computed exactly from $`\gamma`$, $`\delta`$; loop-box asserts pass |

`classb_reduce.py` with `CLASSB_DELTA=1/13` gives:

- 2,102 jobs and 13.3 M cells;
- **95,020** class-(b) triples, every one solved by `solve_fast`;
- maximal exact ratio **1**;
- 0 closed-form $`t`$ mismatches;
- no triple with ratio $`\ge 14/13`$ (the DONE field tests the A″ bound only for unsolved triples, and none was unsolved);
- the A″ bound column (6 decimals) has maximum 1.044444, at $`2 + 25 = 27`$ (exactly 47/45). No exact rational re-check of the A″ bound over this region was made. The margin to 14/13 = 1.076923 is wide, and an independent GP pass computed the exact ratio of all 95,020 triples (§3).

In fact the **maximal closed-form A″ bound over the region is 47/45** (at $`2 + 25 = 27`$). It is below $`14/13`$, so the class-(b) half of F6.1 needs only the Lean A″ bound and the closed forms, not the lattice solver.

The output field labelled `ge_819/704` in `classb_reduce_1_13.txt` is the set {ratio $`\ge`$ 1 + `CLASSB_DELTA`, or unsolved with A″ bound $`\ge`$ 1 + `CLASSB_DELTA`}, here with threshold 14/13. The label was fixed in the script afterwards; the run was not repeated.

**Constants of the written §3 argument, recomputed at $`\delta = 1/13`$** (by the independent auditor, §3). F5's prose displays the 115/704 values. At 1/13:

- B1-A: $`s \le 11`$; box inequality fails for $`X \ge 30`$ (box 400);
- B1-B pinning factor $`1/(1 - 1/(e\gamma 3^{e-1})) \le 9/5`$;
- B3a box: last true at $`X = 62`$ (box 200);
- B2 ($`R_s \ge 2`$) box: last true at $`e = 12`$ (box 60).

All of these lie inside the script's boxes. Latent limit: the B1-B $`e`$-range (`classb_reduce.py:116`) assumes $`p^e \lt 2^{k+1}`$, that is, a pinning factor $`\le 2`$. That holds at 1/13 (9/5) but fails near $`\delta \approx 1/28`$. Some comments in `classb_reduce.py` still quote the 115/704 values (L7–10, L98, L101, L122). The code does not use them.

### 2.3 Conclusion

The only triples with ratio $`\ge 14/13`$ are $`1 + 64 = 65`$ (exactly 14/13) and $`1 + 2047 = 2048`$. ∎

## 3. Independent checks

- **GP certificate** (`certs/gap_cert.gp`, run with `ratio_cert.gp`; output `certs/gap_cert.txt`). It computes exact ratios from the raw triples only:

  | Triple | ratio | $`M'`$ | $`\lambda_1`$ | $`\Delta`$ | $`L_1`$ |
  |---|---|---|---|---|---|
  | $`1+64=65`$ | **14/13** | 14 | 13 | 192 | 18 |
  | $`1+2047=2048`$ | **819/704** | 117 | 89 | 11264 | 112 |
  | $`4+9=13`$ | 1 | 2 | 2 | 12 | 56 |
  | $`8+9=17`$ | 1 | 2 | 2 | 12 | 111 |
  | $`4+25=29`$ | 1 | 2 | 2 | 20 | 120 |
  | $`2+25=27`$ | 1 | 3 | 3 | 135 | 45 |

- **Independent adversarial audit (fresh agent, own code; `audit_gap/`).**
  - No critical or major finding.
  - Brute force with its own sieve, ratios by GP `exact()`:
    - **family 1, $`c \le 10^7`$:** 130,554 triples. Ratio $`\gt 1`$ only at 65 and 2048. One triple ($`1+8503056=8503057`$, prime member) overflowed GP's stack and was done by hand: ratio 1.
    - **family 1 with $`p^e \pm 1`$, $`p^e \le 10^{12}`$ ($`e \ge 2`$) and $`2^k \pm 1`$, $`k \le 64`$:** 7,115 triples, containing the whole $`\delta = 1/13`$ F4 region. Ratio $`\gt 1`$ only at 65 and 2048.
    - **class (b), $`c \le 10^7`$:** 2,491 triples, all ratio 1. Every one with $`c \lt 1{,}062{,}961`$ is in the region output.
    - **class (b), complete to $`c \approx 4.4\cdot 10^{10}`$:** filtering by (N1), (N2−), (N2+) at $`\delta = 1/13`$ leaves only $`2+25=27`$, which is in the region. This is a weak test: one target.
    - **family 2 with $`\ge 2`$ primes, $`c \le 10^5`$:** 19,013 triples, all ratio 1.
  - **GP pass over all 95,020 region triples:** 0 failures, max ratio 1.
  - Independent rewrite of `two_shapes`: same 946 rows.
  - Caveat: `exact()` can exhaust the stack on degenerate lattices with huge $`M'`$. Wrap it in `iferr` for large runs.
- **F4 regression.** After the edits to `fam1_sup.py` ($`\delta`$ from the environment; the shape-$`(1,1)`$ exponent bound follows $`\delta`$), the default-$`\delta`$ rerun reproduces `ratio_sweep/run2/fam1_sup.txt`: 608 triples, the same GT1 lines, the same maximum. Only the output label differs.
- **First $`\delta = 1/13`$ family-1 run (v1, kept, superseded).** It evaluated $`2^e`$ only up to $`e = 25`$, because `E0 = max(12, …)` was hard-coded for $`\delta = 115/704`$. Its result is identical on what it covered. A separate check of $`p = 2`$, $`e \le 40`$ with the F3 formula found only 65 and 2048.

## 4. A″ equality: what is and is not known

Theorem A″ ($`\text{ratio} \le \min(1/t + c,\ 1 + ct)`$ in case (ii)) is sharp as an inequality on general plane lattices. In `stress_A2.py` (4,500 random planes), the maximum of $`(M - L^*)/(\sigma_1\sigma_2/(\sigma_1+\sigma_2))`$ was 1.0000.

**No characterisation of the equality cases was proved.** On $`\omega = 3`$ triples the bound is never attained with ratio $`\gt 1`$. Every class-(b) triple computed has ratio 1, while its A″ bound can exceed 1 (47/45 at 27). This is an open item, not a result.

## 5. Records

- `precode/runs/frontier/gap_1_13/fam1_sup_1_13.txt`: v1, superseded.
- `precode/runs/frontier/gap_1_13/fam1_sup_1_13_v2.txt`: run of record.
- `precode/runs/frontier/gap_1_13/fam1_sup_default_rerun.txt`: F4 regression.
- `precode/runs/frontier/gap_1_13/classb_reduce_1_13.txt`: 95,032 lines.
- `docs/followup_2026-12/certs/gap_cert.gp`, `gap_cert.txt`.
