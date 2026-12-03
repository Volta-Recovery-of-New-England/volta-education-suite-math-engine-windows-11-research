# Computations: follow-up 2026-12 (V2) (2026-12-01 → 2026-12-02)

## Conventions

- All runs used exact arithmetic: python-flint `fmpz`/`fmpz_mat` and `fractions.Fraction`.
- All runs were launched hidden, at BelowNormal priority, on the user's machine. No cloud
  compute was used.
- These are AI-run computations. Nobody else has reproduced them yet.
- **Ratio** = `M / max(L*, λ₁)`. Theorem S says it is `< 3/2` for every ω = 3 triple.

## 1. Ratio sweeps for ω = 3: `precode/frontier/theory/adversarial/r3sweep.py`

The code was written independently of the main pipeline and of `fam1.py`. Method:

- `L₁` by exact vertex enumeration of the cube section.
- `Λ` by LLL.
- `v₀ = (lin × w)/gcd`.
- `M` by Lagrange reduction (`solve_fast`). Points with `W = 0` are excluded by convexity. The
  docstring justifies the window `|j| ≤ 2`.
- `λ₁ = min(M, ‖v₀‖)`.

**Validation before the sweeps.**

| Check | Triples | Mismatches |
|---|---|---|
| vs `fam1.py` (closed form, independent code), prime powers `≤ 20000` | 956 | 0 |
| vs the published pipeline, all 18 `r = 3` rows of `va_now.tsv`, plus 5 certified `r = 3` rows | 23 | 0 |
| `solve` (layer method) vs `solve_fast` (Lagrange) | 4,215 | 0 |
| `fam1.py` vs `solve_fast`, `s < 200`, `c ≤ 10^30` | 149 | 0 |
| **family 2, `c ≤ 10^7`, count and case (ii) vs the published §5 census** | **1,306,186** (published: 1,306,186) | case (ii): 0 (published: 0) |

**Results.** Outputs are in `precode/runs/frontier/ratio_sweep/run2/`. The files in the parent
`ratio_sweep/` folder are a superseded first run with a logging bug; see `SUPERSEDED_README.txt`
there.

| Run | Coverage | Triples | Case (ii) | Ratio > 1 | Max ratio |
|---|---|---|---|---|---|
| `fam1_1e8_{0,1,2}` | family 1, prime-power member `P ≤ 10^8` (`c ≤ 10^8 + 1`) | 963,159 | 909 | 2 | 1.163352 (`1+2047=2048`) |
| `fam1pp_{0,1,2}` | family 1, `P = s^g`, `g ≥ 2`, `P ≤ 10^30` (`g = 2`: `s ≤ 10^8`; `g = 3`: `s ≤ 10^7`; `g ≥ 4`: `s ≤ 10^6`) | 385,449 | 6 | 2 | 1.163352 (same) |
| `fam2_1e7_validation` | family 2, `c ≤ 10^7` | 1,306,186 | 0 | 0 | 1 |
| `fam2_1e8_r_{0,1,2}` | family 2, `c ≤ 10^8` | 11,178,238 | 0 | 0 | 1 |

- The **only** triples with ratio > 1 found anywhere are `1 + 64 = 65` (1.076923) and
  `1 + 2047 = 2048` (1.163352). Both lie in family 1, and in both the prime-power member has
  exponent ≥ 2. That is consistent with Proposition F1.
- **Family 1 case-(ii) breakdown, `c ≤ 10^7`**: 130,554 triples, 474 in case (ii). That
  matches the published 474. All 468 case-(ii) triples where the prime-power member has
  exponent 1 have `M = L*`.

**Family-2 closed forms (Proposition F2).** Checked against direct computation on 157,422
family-2 triples with `c ≤ 10^6`:

- formula mismatches: 0;
- criterion mismatches: 0;
- triples with at least two prime members: 156,344, of which 0 fail the criterion.

## 2. Corollary B′ rerun of the 482 "budget" rows: `precode/runs/frontier/q101/bp2/`

- **Setup.** The published final run left 482 rows untested at the node budget. They were
  rerun with a node budget of `10^8` per row (the published run used `2·10^6`, the default of `bprime.py`), in 10 shards: `in_k.tsv` → `out_k.tsv`.
- **The published `bprime_final.tsv` is unchanged.**
- **Status at 20:24:** 272 of 482 rows done, holds 224, budget 48,
  **VIOLATION 0**. The final status is in §4.
- Rows that hit the budget are untested, **not** passed.

## 3. What was not run

- **Rechecks.** The 11 certificates over 120 s and the 5 four-hour timeout rows were not
  rechecked. This was optional, and the bp2 shards occupied the cores.
- **Cloud compute.** None was used, under the user's safeguards.

## 4. Overnight status

**Updated 2026-12-01 ~23:30 EST** (interims 21:25, 22:15). Rows marked *running* are updated when the jobs end.
All outputs are in `precode/runs/frontier/ratio_sweep/run2/` unless stated. Every job runs hidden
at BelowNormal priority on this machine; no cloud compute.

| Job | Coverage | Status | Triples | Case (ii) | Ratio > 1 | Cross-check failures |
|---|---|---|---|---|---|---|
| `fam2_1e8_r_{0,1,2}` (`r3sweep.py`) | family 2, `c ≤ 10^8` | **done** | 3,725,685 + 3,727,169 + 3,725,384 = 11,178,238 | 0 | 0 | — |
| `fam2b_1e16_{0..3}` (`fam2b.py`) | family 2, class (b) (at most one prime member), odd member `p^e`, `e ≥ 2`, `p^e ≤ 10^16` | **done** (each shard ≈ 3,310 s) | 6,030,648 + 6,036,090 + 6,038,336 + 6,037,655 = **24,142,729** | 0 | 0 | 0 |
| `fam1s_1e40_R2000` (`fam1s.py`) | family 1, `N = r₁^{e₁} r₂^{e₂} ≤ 10^40`, `r₁ < r₂ ≤ 2000`, `N ± 1` a prime power | **done** | 15,486 | — | 2 (65, 2048) | 0 |
| `fam1s_1e100_R100` | same, `N ≤ 10^100`, primes `≤ 100` | **done** | 7,867 | — | 2 (same) | 0 |
| `fam1s_1e20_R20000` | same, `N ≤ 10^20`, primes `≤ 20000` | **done** | 31,855 | — | 2 (same) | 0 |
| `fam1red_check_3e6` (`fam1red.py check`) | every family-1 triple with prime-power member `≤ 3·10^6`, all F3 assertions | **done** 2026-12-02 02:06 (started 2026-12-01 20:52; `STATS … OK`) | 46,978 | 0 | 2 (65, 2048) | 0 |
| `fam1red_pp_1e14_e2`, `fam1red_pp_1e30_e4` | family 1 with `P = p^e`, `e ≥ 2` (resp. `e ≥ 4`), `P ≤ 10^14` (resp. `10^30`), all F3 assertions | **incomplete at freeze** (2026-12-02 07:25; started 2026-12-01 20:52; still running, no DONE line; output files committed as they stand; stopped 2026-12-02 without finishing, files unchanged). `pp_1e14_e2`: `PAIRS 50548`, then `GT1` lines for `1+64=65` (ratio 1.076923) and `1+2047=2048` (ratio 1.163352) only. `pp_1e30_e4`: `PAIRS 159423` (written 04:44), then the same two `GT1` lines only | — | — | 2 so far (each) | 0 so far |
| `fam1red_synth` | random reduced data, brute-force `M` vs the F3 formula | **done**: 2,000,000 instances, `bad 0`, `OK` | — | — | — | 0 |
| `q101/bp2` (`bprime.py`, budget `10^8`) | the 482 published "budget" rows of Corollary B′ | **done** (all 10 shards finished; checked 2026-12-02 ~01:20) | holds 383, budget 99 (sum 482) | | | **VIOLATION 0** |
| `fam1_sup` (`fam1_sup.py`) | the finite candidate set of Proposition F4 (every family-1 triple that could have ratio ≥ 819/704) | **done** (43 s) | 608 | — | 2 (65, 2048); ≥ 819/704 only 2048 | 0 (F3 formula vs `solve_fast`) |
| `classb_reduce run` (`theory/classb/classb_reduce.py`) | the finite candidate set of the F5 §3 reduction: every family-2 class-(b) triple that could have A″ bound ≥ 819/704 (1,294 jobs, 245,100 cells) | **done** | 4,373 (max `c` ≈ 1.68·10^15) | — | 0; none ≥ 819/704 | 0 (all solved) |
| `classb_reduce_firstwindow` | same, earlier B1-B window `[r−1, r+2]` (first run, kept) | **done** | 4,388 ⊇ the 4,373; the 15 extra have A″ bound 1 | — | 0 | 0 |
| `selftest.py 1/25` | reduction rerun at δ′ = 1/25 vs brute force over all class-(b) triples `c ≤ X`: every triple with A″ bound ≥ 1+δ′ must be enumerated | **PASS** (single target `2+25=27`; 619,487 enumerated). At δ′ = 1/50 the B1-B lemma's precondition fails and the script aborts by design | — | — | — | 0 |
| `verify_cf.py` | F5 closed forms (`v₀` vector, `L*`, `t`, `c`) vs `solve_fast`, all cases | **done** | 4,373 (region) + 15,715 (all class (b), `c ≤ 10^9`) = 20,088 | — | — | **0 mismatches**; 0 triples with A″ bound ≥ 819/704 |
| `stress_A2.py` | Theorem A″ on random integer planes, `M` by brute force over a box | **done** | 4,500 planes | 171 | — | 0 violations; max `(M−L*)/(σ₁σ₂/(σ₁+σ₂))` = 1.0000 (sharp) |

- In `fam1s`, every triple with `A′ ≥ m² + B` (the necessary condition of F3.4 for ratio > 1)
  and every ratio > 1 triple was re-solved with the lattice solver `solve_fast`; all agreed.
  Across all `fam1s` runs so far only **4** triples meet the necessary condition, and only
  `1 + 64 = 65` and `1 + 2047 = 2048` have ratio > 1.
- `fam2b` targets exactly the family-2 class not covered by F2 (now machine-checked). Since
  `kmax = bit_length(X) = 54`, the run is **complete for every class-(b) triple with `c ≤ 10^16`**
  (and covers some larger ones). It found no case-(ii) triple and no ratio > 1. The smallest
  `‖v₀‖/L*` seen is `5/3`, at `2 + 25 = 27` (ratio 1, case (i)); the next are `5/2` and `68.1`.
- These are finite searches. They are evidence for, not a proof of, "the only ratio > 1
  triples are 65 and 2048".

## 5. Independent exact certificate in PARI/GP (`certs/`, 2026-12-02)

- **Purpose.** To recompute the ratio of both finite candidate sets (F4: 608 triples; F5 §3:
  4,373 triples) with code that shares nothing with the Python pipeline (`solve_fast`, `fam1_sup.py`,
  `closed.py`), and to check Lean's family-2 closed forms (`ClosedF2.lean`) against exact lattice values.
- **Method (`ratio_cert.gp`).** It starts from the raw triple `(a,b,c)` only.
  - It builds Pasten's `lin` and `w` from the factorisation.
  - The integer plane comes from `matkerint` + `qflll`.
  - `Δ` is the gcd of `W` on a basis.
  - `L₁` is the maximum of `W` over the vertices of the section.
  - `M′` and `λ₁` come from **complete** enumeration of lattice points with squared Euclidean
    norm `≤ 3B²`, where `B` bounds both minima. The enumeration (`enum2`) uses exact integer
    arithmetic.
  - A first version used `qfminim`, which aborted with "precision too low" on a class-(b) triple
    with large entries. It was replaced; the outputs below are from the exact version.
- **Inputs.**
  - `f4_triples.gp`: dumped from `fam1_sup.py` by `precode/frontier/theory/adversarial/fam1_sup_dump.py`.
  - `classb_region_triples.gp`: extracted from `precode/runs/frontier/classb/classb_reduce_run.txt`.
- **Results.**

| Input | Triples | Max exact ratio | Ratio > 1 | Ratio > 819/704 | Closed-form checks (family 2) |
|---|---|---|---|---|---|
| F4 set (`f4_cert.txt`) | 608 | **819/704** at `1 + 2047 = 2048` | `1+64=65` (14/13), `1+2047=2048` (819/704) | 0 | — |
| F5 class-(b) set (`classb_cert.txt`) | 4,373 | **1** (every triple) | none | 0 | **0 failures**: `gcd(v₀) = 1`, `Δ_cf` = exact `Δ`, `L1_cf` = exact `L₁` on all 4,373; max Lean A″ bound (`F5Ineq` left/right) = **47/45** |

- **What this shows.** Both finite sets agree exactly with the Python results (§4). On the class-(b)
  set, `F5Ineq (819/704)` holds for every triple checked. It (or its case-(ii)-only form `ClassBIneqII`; strict form `ClassBIneqIIS`) is the only remaining Lean hypothesis
  for class (b) (`ClassBIneq`, `Attain.lean`). `gcd(v₀) = 1` and Δ attainment also agree with the
  lattice values here, and both are now Lean theorems for every family-2 triple.
  This is a computation on the finite candidate set. It does not prove the F4 and F5
  reductions to those sets, which remain written proofs.
- **SHA-256** of the bytes as stored (`certs/.gitattributes` disables line-ending conversion; the two `*_cert.txt` outputs have CRLF endings as written by GP on Windows):
  - `ratio_cert.gp`: `cd8ade835633b0a80ae8ee2e0c470607acb04e9452549cdf167b5ed92fb12b1f`
  - `f4_triples.gp`: `7998769f9c0e443f6b45d5e837ee400fd9313abb4aa8a7e3afc1e46c11d33dbb`
  - `classb_region_triples.gp`: `bd85607c506c22aa1285bf832bf4bc2b5b229148bd57aa5acf426ba7ea1d8300`
  - `f4_cert.txt`: `f0adcfa87f56264ae49b1ec9d2fc8e5f20434ba947691e08fff835a9b1061a56`
  - `classb_cert.txt`: `80e942b67729ffc5a72ca4d8780c386bde3c824e742327012ee77a9d43df7d93`

## 6. Gap reruns at δ = 1/13 (`F6_gap_and_uniqueness.md`, 2026-12-02)

Outputs in `precode/runs/frontier/gap_1_13/`. Hidden, local, no cloud compute.

| Job | Coverage | Result |
|---|---|---|
| `fam1_sup.py`, `FAM1_DELTA=1/13` (v2, run of record: `fam1_sup_1_13_v2.txt`) | the F4 region at δ = 1/13: 28,128 odd `(p,e)`, 946 `p = 2` shape rows (`N ≤ 620729`), `2^e` for `e ≤ 32` | **2,812** triples, 0 disagreements (F3 formula vs `solve_fast`); ratio ≥ 14/13 only `1+64=65` (14/13) and `1+2047=2048` |
| same, v1 (`fam1_sup_1_13.txt`, kept, superseded) | as v2 but `2^e` only for `e ≤ 25` (E0 hard-coded for δ = 115/704; shape (1,1) needs `e ≤ 26`) | 2,809 triples, same result |
| `fam1_sup.py` default δ (`fam1_sup_default_rerun.txt`) | regression after the script edits | identical to `ratio_sweep/run2/fam1_sup.txt` (608 triples) except the output label |
| `classb_reduce.py run`, `CLASSB_DELTA=1/13` (`classb_reduce_1_13.txt`) | the F5 §3 region at δ = 1/13: 2,102 jobs, 13.3 M cells | **95,020** class-(b) triples, all solved; max ratio **1**; max closed-form A″ bound **47/45** (at 2+25=27); none ≥ 14/13; 0 `t` mismatches; 50 s. The field printed as `ge_819/704` means `≥ 1 + CLASSB_DELTA` (label fixed afterwards in the script) |
| `certs/gap_cert.gp` (GP, with `ratio_cert.gp`) | 65, 2048, 13, 17, 29, 27 from the raw triples | 14/13, 819/704, 1, 1, 1, 1 |

- SHA-256:
```
87d6ac18a486fa9cd779310151cebfe21a15b431ce6324e7840eb31fb15ab5e0  gap_cert.gp
64e60c596d8957909b1a72853c053989909c7fe57aa23578343fb57960e6a721  gap_cert.txt
```
