# F5 audit: Theorem A″ consequences and the family-2 class-(b) reduction

**Auditor:** an independent AI referee, working adversarially. Date: 2026-12-01.

**Scope:** `F5_theoremA2_classb.md` §1–§4, the closed forms of `F1_F2_ratio_one.md` (used as input), `classb_reduce.py`,
`closed.py`, the statement of `APrime2.theoremA''_lattice`, and the run output `classb_reduce_run.txt`.

**Audit scripts:** `precode/frontier/theory/classb/audit/`. No existing file was modified.

**Severity scale:**

- **S1:** a claimed step is false, or the conclusion does not follow.
- **S2:** a gap that can be fixed.
- **S3:** minor.

## Verdict

**No S1 found.**

Each inequality in §1–§3 was re-derived by hand. Each one follows from what precedes it, and the case splits are
exhaustive. The code implements a superset of the region the math allows. That was checked three ways:

- re-deriving every hard-coded cap over much larger boxes;
- a synthetic superset test at the real δ;
- a coverage test at smaller δ.

One structural finding **strengthens** the argument. The §4 conclusion does **not** need `solve_fast`. The A″ bound
`max(1, min(1/t + c, 1 + ct))` is a valid upper bound on the ratio in both cases: case (i) gives ratio 1 by (E3), and
case (ii) is covered by A″. Recomputed exactly (in `Fraction`) for all 4,373 enumerated triples, its maximum is
**47/45 ≈ 1.0444**, attained at `2 + 25 = 27`, which is below 819/704. So the chain needs only three ingredients, with
the solver as a cross-check:

- A″ (Lean);
- the family-2 closed forms (written);
- the §3 region (written, audited here).

Remaining issues: two S2 gaps (unargued loop boxes, and an empty consistency check) and several S3 points.

(Results of the long-running synthetic test are appended in §5.)

## 1. Theorem A″ and its consequence

- **The Lean statement matches its use.**
  - Take `z` to be a maximiser of `W` on `{lin·z = 0, ‖z‖∞ ≤ 1}`. One exists by compactness, and `W z = L₁ > 0`.
  - Take `u` with `W u = Δ`, and `v = v₀`.
  - `hcase` is exactly case (ii) as defined in F1_F2: `M > ‖v₀‖`, where `M` is the minimum over `W ≠ 0`.
  - Take `i₁` to be an index of the largest `|v₀,ᵢ|`, and `σ₂` the second largest.
  - The conclusion then gives a point with `W = Δ` and sup norm `≤ L* + σ₁σ₂/(σ₁+σ₂)`.
  - The Lean theorem needs neither primitivity of `v` nor minimality of `Δ`, so nothing is assumed beyond what the note
    supplies.
- **The consequence `ratio ≤ min(1/t + c, 1 + ct)` is correct.**
  - In case (ii), `λ₁ = ‖v₀‖ = σ₁` by (E2), and `M ≤ L* + σ₁c` with `c = σ₂/(σ₁+σ₂)`.
  - Divide by `L*` to get the bound `1 + ct`; divide by `σ₁` to get `1/t + c`.
  - Both denominators are `≤ max(L*, λ₁)`.
- **`c` is computed correctly from `v₀ = T·(Rᵢ)`.**
  - Up to sign, the coordinates are `T·Rᵢ`, so `σ₁ = T·R₍₁₎`, `σ₂ = T·R₍₂₎` and `c = R₍₂₎/(R₍₁₎+R₍₂₎)`.
  - Primitivity of `T·(Pᵢ/eᵢ)` was re-proved (F1_F2, step 2): correct.
  - The cross-product identity for `Δ` and the LP-duality breakpoints for `L₁` were recomputed: both correct.
- **Closed forms against the solver on the region.** `cf_check.py` compares `‖v₀‖ = T·R_max` and
  `t = ‖v₀‖/L*` with `solve_fast` on **all 4,373 run triples, both cases**: 0 mismatches.

**S3-1 (definition of M).** §1 defines `M = min{‖x‖ : W(x) = Δ}`, but F1_F2 and the ratio use the minimum over
`W(x) ≠ 0`.

- The F1_F2 value is `≤` the §1 value, so the bound transfers in the safe direction.
- The note should say this explicitly, or use one definition.

## 2. Necessary conditions (§2)

**Correct:**

- `δ/c ≤ t ≤ 1/(1+δ−c)`, which is non-empty if and only if `c ≥ δ`, if and only if (N1).
- `c ≤ 1/2`, which gives (N2−) `t ≥ 2δ` and (N2+) `t ≤ τ`.
- `term_y` equals the closed form: `t = T²g·R_max·m·ΠRᵢ`, and `(Σu − u_y)·ΠR = R_y(S − R_y)`.
- `term_y` is symmetric in which member is the sum.

**K bounds: correct.**

- `T = lcm(k/(k,2), e/(e,p), f/(f,s))` divides `lcm(k,e,f)` and is a multiple of `k/gcd(k,2)`.
- For a prime `r`, at least one of `Pᵢ, Pⱼ` differs from `r`, say `Pᵢ`. Then
  `v_r(g) ≤ v_r(Aᵢ) = v_r(eᵢ) ≤ max(v_r(eᵢ), v_r(eⱼ))`.
- If some exponent is 1, then `A = 1`.
- In the code, `Kb ≥ K` throughout, and lower bounds on `K` are used only through `T² ≥ k²/4` and `T² ≥ 4` (B1-B,
  `e = 2`).

## 3. Subclass inequalities (§3)

All of the following were re-derived; each is correct as written, except where an issue is listed.

**Exhaustiveness.**

- Exactly one member is even. The exponent patterns split as:
  - `k = 1` (B2);
  - `k ≥ 2` with one odd exponent 1 (B1);
  - none equal to 1 (B3).
- B1: Case A `R_p ≤ 1` / Case B `R_p > 1`, with Case B split into `e ≥ 3` / `e = 2`.
- B2 (with `R_p ≥ R_s`): `R_p < 2` / `R_p ≥ 2 > R_s` / `R_s ≥ 2`.
- B3: `e = f` / B3a `2/k ≥ R_s` / B3b `2/k < R_s`, with B3b split by whether `2^k` is the smallest member.
- Ties are harmless: the labelling `R_p ≥ R_s` can be taken either way, and every bound used for `p` holds under either
  choice.
- The code loops over all ordered `(e, f)` pairs, so the labelled `p` is always the one enumerated in the matching
  iteration.

**B1-A.**

- `R₍₂₎ ≤ 1`, so `s ≤ 1/γ`, so `s ∈ {3, 5}`.
- (N2−) at `2^k`: `≤ 5·(2/k)·6/(2δ)`.
- (N2−) at `p^e`: `≤ 5·1·6/(2δ)`.
- `K = T² ≤ lcm(k,e)²`.
- The job enumerates `s` (`h = 1`), `k ≤ 19`, and all three sign patterns for the third member: correct.

**B1-B, `e ≥ 3`.**

- `s ≤ R_p/γ` in both orders.
- `eγp^{e−1} > 1`, so `s < p^e`, so `s = |2^k − p^e|`.
- Pinning:
  - The code's `den` uses `3^{e−1} ≤ p^{e−1}` in the safe direction.
  - `P0 − 1 ≥ p`, so `X ≥ s`.
  - The interval `[iroot(2^k − X), iroot(2^k + X) + 1]` is safe.
- k-cap: `K·R_p² ≤ k²p²` and `p³ ≤ p^e ≤ 2^k/den ≤ 2·2^k`, which gives `2^k ≤ (k·c_B)³·4`.
  - The text writes "`p^e ≤ 2·2^k`" as if it came from the general fact. It actually comes from the pinning (`1/den ≤ 1.23`).
  - It is true either way (S3-2, wording).
- The `e` range `≤ int((k+1)/log₂3) + 1` is safe: verified, no violations for `e` up to 40 beyond the bound.

**B1-B, `e = 2`.**

- `term_{p²} ≥ s` (using `T ≥ 2`).
- `term_s ≥ 3R_p`.
- `term_{2^k} ≥ (k/8)(p² + 2ps)/2^k ≥ k/8`, using `2^k ≤ p² + s`.
- Hence `k ≤ 12`, `p² ≤ 2^{12} + p/(2γ)`, and `p ≤ 65`.

**B2.**

- `R_p < 2`: `p^e, s^f ≤ 8K/δ`, `p ≤ 2e − 1`, and the cap applies to the larger exponent through `lcm² ≤ E⁴`.
- `R_p ≥ 2 > R_s`: `R_p ≤ 2/γ`, `p^e ≤ K·R_p³/δ` (using `2 + R_s < 4 ≤ 2R_p`), and `s^f ≤ p^e + 2`.
- `R_s ≥ 2`, `e > f`: `p^e − 2 ≤ s^f < p^f`, impossible.
- `e = f`:
  - odd `e`: `|p − s|·(p^{e−1} + … + s^{e−1}) ≥ 2·49`;
  - even `e`: the difference is `≡ 0 (mod 8)`.
- `e < f`: `(γfp/e)^f ≤ p^e(1 + 2/3^e)`. For `e ≥ 4`, `p^{e−3} ≤ K/(δe³)`, using `S − R_p ≤ 2R_p`.

**B3, `e = f`.**

- Odd `e`: the cofactor is odd and `> 1`.
- Even `e`: the sum is `≡ 2 (mod 4)`.
- The difference factors as `(A − B)(A + B)`, with `gcd = 2`, so `A − B = 2`.
- `m = e/2 ≥ 2` is impossible, by the B2 argument.
- So `p = 2^{k−2} + 1` and `s = 2^{k−2} − 1` are both prime, which forces `k − 2 = 2`.
- S3-3: the step "both factors are powers of 2 with gcd 2, so the smaller one is 2" is left implicit.

**B3a.**

- All `R ≤ 2/(kγ)`.
- `N_y ≤ K·r·r·2r/(2δ)`.
- `p ≤ e·r`.

**B3b(i).**

- `max(p^e, s^f) < 2^{k+1}`, since the largest member is less than twice the middle one.
- (N2−) at `2^k`, with `R_max = R_p` and `S − 2/k ≤ 2R_p`, gives `2^k ≤ 2K·R_p²/(kδ)`.
- The bounds on `p^{e−2}` and `s^{f−2}` follow (the latter via `R_p ≤ R_s/γ`).
- The `R` lower bounds use `Kb ≥ K` in the safe direction.
- `plo` and `slo` are floors of `√`, which is safe.
- `phi` and `shi` use `iroot_lt` for strict inequalities: correct.
- Choosing either prime is valid, because both intervals are necessary conditions.
- k-cap: if `e ≥ 3`, divide by `e² ≥ 9`. If `e = 2`, then `f ≥ 3`; divide by `f²γ² ≥ 9γ²`. So the stated bound covers
  both cases.
  - Recomputed with an exact `log₂3` (mpmath): `kc = 159`, the same as the code's float predicate.

**B3b(ii).**

- `e > f` is impossible: `p^e/2 < s^f ≤ (f/e)^f·p^f < p^f`, so `p^{e−f} < 2`.
- `p^{f−e} < 2(e/(γf))^f`.
- For `e ≥ 4`, `p^{e−3} ≤ K/(δe³)` with `k < e·log₂p`, which is used with a +1 margin.

**`iroot` / `iroot_lt`.** Both are exact (integer root, then exact adjustment with `Fraction`). Each call site rounds in
the safe direction.

**Enumeration (§4).**

- The third member is tested in all three sign patterns.
- `odd_prime_power` is correct: it finds the first `j` with an exact prime root.
- Equal primes are rejected.
- The class-(b) filter is "at most one exponent equal to 1".
- Dedupe is by the sorted triple.
- The segmented sieve in `primes_in` is correct.
- The run reports `unsolved = 0`, so the `bd ≥ 1+δ or c < 10^30` gate skipped nothing. The largest member is
  `1.68·10^15`.

## 4. Issues

### S2-1. Loop boxes with no written argument

The code scans fixed boxes, and its asserts check only that the maximum found lies **inside** the box:

- B1-A: `k, e < 400`;
- B3a: `k, e, f < 200`;
- B2c: `e < 60`;
- B3b(ii): `e < 60`, `f ≤ 1.6e/γ + 2`.

The note says "a polynomial against an exponential" but gives no inequality. The missing arguments are below; each was
checked numerically in `caps.py`.

- **B1-A.** Let `X = max(k, e)`. Then `2^X ≤ max(2^k, 3^e) ≤ max(30X³/δ, 15X⁴/δ)`, which fails for `X ≥ 40`. A
  re-scan of a 1000×1000 box gives the same `k ≤ 19`, `e ≤ 14`, 130 pairs.
- **B3a.** Let `X = max(k, e, f)`. Then
  `2^X ≤ max(2^k, 3^e, 3^f) ≤ Nb ≤ Kb·r³/δ ≤ X⁸/(γ³δ)`, using `Kb ≤ k²e³f³` and `r ≤ 1/γ`. This fails beyond the
  value printed by `caps.py` (§5), which is far below 200.
- **B2c.** `f > e/γ` gives `(e/(γf))^f·(1 + 2/9) < 3`, so it is infeasible; the code's `f ≤ int(e/γ) + 1` is right.
  For `e ≥ 4`, `3^{e−3} ≤ lcm(e,f)²/(δe³) ≤ f²/(δe) ≤ e/(γ²δ)`, which fails for `e ≥ 10`. Re-scan with `e < 400` and
  `f` up to `3e/γ`: the same 33 rows, `max e = 8`, `p ≤ 233`.
- **B3b(ii).** `p^{f−e} ≥ 3` needs `2(e/(γf))^f > 3`, which forces `f < e/γ`, inside the `1.6e/γ` range. For `e ≥ 4`
  the `K` bound is polynomial in `e` and `log p`. The re-scan result is in §5.
- **`first_fail`.** Its docstring says the tail is "asserted again over a long stretch", but there is no such assert.
  Every use is a monotone exponential-against-polynomial predicate. Recomputed over `k` or `E` up to 3000: `kB = 40`,
  `Ecap = 12`, `Ecap2 = 18`, `kc = 159`, `pB2 = 65`, all identical.

**Fix:** add these one-line inequalities to §3, and correct or remove the misleading docstring.

### S2-2. Two checks quoted as evidence are empty

- The status table says the closed forms were "also re-checked on every case-(ii) triple of §4". The §4 table lists
  "closed-form t vs solver (case (ii)): 0 mismatches".
- But **none** of the 4,373 region triples is in case (ii) (`cf_check.py`: `case ii = 0`). Both statements are
  vacuously true.
- `cf_check.py` now compares `‖v₀‖` and `t` on all 4,373 triples in both cases, with 0 mismatches. This is a real
  check; report it instead.
- Relatedly, at the true δ, **no** class-(b) triple up to `10^9` meets even the weak necessary conditions (`coverage.py`).
  At δ = 1/10, 1/20 and 1/25 exactly one triple does, and it is covered.
- So the "adversarial self-test" at δ′ = 1/25 (a 1-element target set) is a weak test. The synthetic test in §5 is
  stronger.
- Below δ ≈ 1/26 the script asserts and stops (`den > 0` fails in B1-B), so smaller δ cannot be used.

### S3 (minor)

- **S3-1.** The definition of `M` (see §1 above).
- **S3-2.** B1-B: "`p^e ≤ 2·2^k`" comes from the pinning, not from the general fact.
- **S3-3.** B3 `e = f`: the gcd-2 step is implicit.
- **S3-4.** The `closed.bound` docstring is garbled ("valid always: case (i) has ratio 1 <= this when ... use max(1,.)").
  The function itself is right.
- **S3-5.** In B3b(i), `m` is built from the float `LOG23`. This is harmless: an exact recomputation gives the same
  `kc = 159`, and the `e, f` loop ranges carry a +1 margin.
- **S3-6.** The §3 prose under B1-B ("one or two integers") describes the pinning more tightly than the code uses. The
  code uses a safe general interval, so this is fine.
- **S3-7.** The whole result still rests on the **written** family-2 closed forms. The audit re-derived them, and
  `cf_check.py` matched them on the region. They are not machine-checked; this should stay flagged in §5 of the note.

## 5. Long-running checks (appended)

### 5.1 Cap re-derivation (`caps.py`, δ = 115/704)

Every cap matches the code. Each is re-derived over a much larger box, or with an exact predicate.

| Cap | Box or method | Result |
|---|---|---|
| B1-A | 1000 × 1000 box | `k ≤ 19`, `e ≤ 14`, 130 pairs |
| B1-B `e`-range | up to 40 past the code bound | 0 violations |
| B1-B, `e ≥ 3` | — | `kB = 40` |
| B1-B, `e = 2` | — | `pB2 = 65` |
| B2a | `E < 3000` | `Ecap = 12` |
| B2b | `E < 3000` | `Ecap2 = 18` |
| B2c | `e < 400`, `f ≤ 3e/γ` | 33 rows, `max e = 8`, `max f·γ/e = 0.51`, `p ≤ 233` |
| B3b(i) | exact `log₂3` (mpmath) | `kc = 159`; the code's float predicate also gives 159 |
| B3b(ii) | `e < 300`, `f ≤ 4e/γ` | 183 rows, `max e = 20`, `max f = 34`, `p ≤ 2309` |
| B3a (analytic) | largest `X` with `2^X ≤ X⁸/(γ³δ)` | `X = 56`, so every feasible `k, e, f ≤ 56`, inside the 200 box |

The B3b(ii) and B3a rows close S2-1 numerically. The written one-line arguments of S2-1 still need to go into the
note.

### 5.2 Exact A″ bound over the region (`exact_bound.py`)

- Over all 4,373 triples, the maximum of `max(1, min(1/t+c, 1+ct))` is `47/45`, at `2+25=27`, which is below 819/704.
- That maximum occurs in subclass B2a. Every other subclass has a maximum bound of exactly 1.
- Triples per tag:

  | Tag | Triples |
  |---|---|
  | B1A | 3 |
  | B1B | 123 |
  | B1B2 | 93 |
  | B2a | 1 |
  | B3a | 132 |
  | B3bi | 1300 |
  | B3bii | 2721 |

### 5.3 Closed forms against the solver (`cf_check.py`)

- `‖v₀‖` and `t` were compared on all 4,373 triples: 0 mismatches.
- 0 of the triples are in case (ii).

### 5.4 Coverage at smaller δ (`coverage.py`, `c ≤ 10^8` and `10^9`)

| δ | Triples meeting the weak necessary conditions | Covered |
|---|---|---|
| 115/704 | 0 | — |
| 1/10 | 1 | yes |
| 1/20 | 1 | yes |
| 1/25 | 1 | yes |
| 1/30, 1/35, 1/40 | — | the script asserts (`den > 0`) and stops |

### 5.5 Synthetic superset test (`synth.py`, real δ = 115/704)

This test checks the code region directly against the math at the real δ.

**What it generates.** Tuples `(2^k, p^e, s^f)` **without** the relation `a + b = c`, with:

- `p ≠ s` odd primes, and `k ≥ 2`;
- `e ≥ 2`, and `p^e ≤ 10^10` (squares) or `≤ 10^16` (higher powers), with `p < 10^5`;
- `s^f` from the same list, plus primes `s ≤ 2000` (with `f = 1`, only when `R_p ≤ 1`, i.e. B1-A);
- `e ≠ f`;
- largest member `< 2·` middle member.

These are exactly the hypotheses that B1-A, B3a, B3b(i) and B3b(ii) use.

**What it checks.** It keeps every tuple that satisfies (N1), (N2−) and (N2+) with the true `K`, and checks that each one
lies in a job cell `(p, e, k)` or `(s, f, k)`.

**Result.** The run was stopped at the time budget after `k = 2…30`: **63,747 tuples kept, 0 missed**.

- This exercises the B3a, B3b(i) and B3b(ii) caps.
- It also exercises the `iroot`/`iroot_lt` rounding and the "shorter interval" prime choice, on many instances near
  the boundaries.
- It does not cover `k > 30`. That range is covered only by the written argument and the cap re-derivation (§5.1).

**Checked by hand only.** B1-B, B2 and B3 with `e = f` use the exact relation, so they cannot be tested this way. All
three were re-derived in §3.

## 6. Bottom line

**No S1.** On the stated inputs, the reduction of §3 is sound. Those inputs are:

- A″ (Lean);
- (E1)/(E2) (Lean);
- the written family-2 closed forms.

The code's region contains everything the math allows, on every test made. Every triple in the region has an exact A″
bound of at most 47/45 < 819/704.

So class (b) has ratio < 819/704 **independently of `solve_fast`**.

**Before calling §3 complete:**

- **S2-1:** write the missing one-line box arguments.
- **S2-2:** replace the vacuous "case-(ii) re-check" claims with the all-cases check.

The S3 items are editorial.


## 6. Author's disposition (appended by the main session, not the auditor)

- S2-1: the loop-box inequalities are now in F5 §3 ("Loop boxes"); thresholds recomputed exactly
  (B1-A `X ≥ 26`, B3a `X ≥ 57`, B2c `e ≥ 10`).
- S2-2: the vacuous case-(ii) claims were replaced by the all-cases closed-form comparison
  (`verify_cf.py`, 20,088 triples, 0 mismatches) and the exact A″ bound maximum 47/45.
- S3-1, S3-2, S3-3: fixed in the note. S3-4: docstrings corrected (comment-only). S3-5, S3-6: no
  change needed. S3-7: kept as a stated limitation.
- The synthetic superset test is recorded as **partial** (k ≤ 30; B1-B, B2, B3 e=f hand-checked only).
