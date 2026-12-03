# F5 audit: Theorem A″ consequences and the family-2 class-(b) reduction

**Status.** This file is an adversarial audit of `F5_theoremA2_classb.md` §1–§4 (Theorem A″, its consequence, the necessary conditions and the class-(b) reduction) and of the scripts behind it. Each inequality was re-derived by hand, and the code was checked with separate audit scripts (re-derived caps, a synthetic superset test, a coverage test). The auditor is an AI, and no mathematician has read this audit or the note it audits. Verdict: **no S1**; two S2 gaps and several S3 points, all with a recorded disposition (see [the resolution list](#6-authors-disposition-appended-by-the-main-session-not-the-auditor)).

> **Update (2026-12-02, final stage).** Since this audit was written, the family-2 closed forms have been machine-checked in Lean (`closedF2Facts_holds`), and the class-(b) conclusion, with $`c_3 = 819/704`$ and its unique extremizer $`1 + 2047 = 2048`$, is machine-checked unconditionally in Lean (`R106.F5Done.c3_full`, `R106.F5Done.not_strict_2048`); see `LEAN_STATUS.md`. The Lean proofs use their own bounds and boxes, so this does not change what the audit says about the written §3. The text below records the status when this audit was written (for example S3-7 and the §6 inputs call the closed forms "written").

**Auditor:** an independent AI referee, working adversarially. Date: 2026-12-01.

**Scope:** `F5_theoremA2_classb.md` §1–§4, the closed forms of `F1_F2_ratio_one.md` (used as input), `classb_reduce.py`, `closed.py`, the statement of `APrime2.theoremA''_lattice`, and the run output `classb_reduce_run.txt`.

**Audit scripts:** `precode/frontier/theory/classb/audit/`. No existing file was modified.

**Severity scale:**

- **S1:** a claimed step is false, or the conclusion does not follow.
- **S2:** a gap that can be fixed.
- **S3:** minor.

## Contents

- [Notation](#notation)
- [Verdict](#verdict)
- [Findings at a glance](#findings-at-a-glance)
- [1. Theorem A″ and its consequence](#1-theorem-a-and-its-consequence)
- [2. Necessary conditions (§2)](#2-necessary-conditions-2)
- [3. Subclass inequalities (§3)](#3-subclass-inequalities-3)
- [4. Issues](#4-issues)
  - [S2-1. Loop boxes with no written argument](#s2-1-loop-boxes-with-no-written-argument)
  - [S2-2. Two checks quoted as evidence are empty](#s2-2-two-checks-quoted-as-evidence-are-empty)
  - [S3 (minor)](#s3-minor)
- [5. Long-running checks (appended)](#5-long-running-checks-appended)
- [6. Bottom line](#6-bottom-line)
- [6. Author's disposition (appended by the main session, not the auditor)](#6-authors-disposition-appended-by-the-main-session-not-the-auditor)

## Notation

The symbols are those of `F5_theoremA2_classb.md` (see its Notation section) and `F1_F2_ratio_one.md`:

- $`\Lambda`$, $`W`$, $`\Delta`$, $`L_1`$, $`L^* = \Delta/L_1`$, $`v_0`$ (generator of $`\Lambda \cap \ker W`$), $`\lambda_1`$, and the ratio $`M/\max(L^*, \lambda_1)`$;
- $`\sigma_1 \ge \sigma_2`$: the two largest $`\lvert v_{0,i}\rvert`$; $`c = \sigma_2/(\sigma_1+\sigma_2)`$ and $`t = \lVert v_0\rVert/L^*`$;
- case (ii): $`M \gt \lVert v_0\rVert`$ (with $`M`$ the minimum over $`W \neq 0`$); case (i): otherwise;
- $`\delta = 115/704`$, $`\gamma = \delta/(1-\delta)`$, $`\tau = 1/(1/2+\delta)`$; $`R_i = P_i/e_i`$, $`S`$, $`T`$, $`g`$, $`K = T^2 g`$, $`K_b`$ (written `Kb` in the code), $`\mathrm{term}_y`$, and the conditions (N1), (N2−), (N2+) (F5 §2);
- (E1), (E2), (E3): the elementary facts of `F1_F2_ratio_one.md`;
- the subclass names B1-A, B1-B, B2 (with B2a/B2b/B2c for its three cases $`R_p \lt 2`$, $`R_p \ge 2 \gt R_s`$, $`R_s \ge 2`$), B3, B3a, B3b(i), B3b(ii) (F5 §3).

On the definition of $`M`$, see finding [S3-1](#s3-1-definition-of-m).

## Verdict

**No S1 found.**

Each inequality in §1–§3 was re-derived by hand. Each one follows from what precedes it, and the case splits are exhaustive. The code implements a superset of the region the math allows. That was checked three ways:

- re-deriving every hard-coded cap over much larger boxes;
- a synthetic superset test at the real $`\delta`$;
- a coverage test at smaller $`\delta`$.

One structural finding **strengthens** the argument. The §4 conclusion does **not** need `solve_fast`. The A″ bound $`\max(1, \min(1/t + c, 1 + ct))`$ is a valid upper bound on the ratio in both cases: case (i) gives ratio 1 by (E3), and case (ii) is covered by A″. Recomputed exactly (in `Fraction`) for all 4,373 enumerated triples, its maximum is **47/45 ≈ 1.0444**, attained at $`2 + 25 = 27`$, which is below 819/704. So the chain needs only three ingredients, with the solver as a cross-check:

- A″ (Lean);
- the family-2 closed forms (written);
- the §3 region (written, audited here).

Remaining issues: two S2 gaps (unargued loop boxes, and an empty consistency check) and several S3 points.

(Results of the long-running synthetic test are appended in §5.)

## Findings at a glance

| Finding | Severity | Short description | Resolution (from the author's disposition) |
|---|---|---|---|
| [S2-1](#s2-1-loop-boxes-with-no-written-argument) | S2 | Loop boxes with no written argument | Inequalities added to F5 §3 ("Loop boxes") |
| [S2-2](#s2-2-two-checks-quoted-as-evidence-are-empty) | S2 | Two checks quoted as evidence are empty | Replaced by the all-cases comparison and the exact A″ maximum |
| [S3-1](#s3-1-definition-of-m) | S3 | Definition of $`M`$ | Fixed in the note |
| [S3-2](#s3-2-b1-b-pinning-wording) | S3 | B1-B: source of "$`p^e \le 2\cdot 2^k`$" | Fixed in the note |
| [S3-3](#s3-3-b3-e--f-gcd-2-step) | S3 | B3 $`e = f`$: gcd-2 step implicit | Fixed in the note |
| [S3-4](#s3-4-closedbound-docstring) | S3 | Garbled `closed.bound` docstring | Docstrings corrected (comment-only) |
| [S3-5](#s3-5-float-log23-in-b3bi) | S3 | Float `LOG23` in B3b(i) | No change needed |
| [S3-6](#s3-6-b1-b-pinning-prose) | S3 | B1-B pinning prose tighter than the code | No change needed |
| [S3-7](#s3-7-closed-forms-are-written) | S3 | Result rests on written closed forms | Kept as a stated limitation |

The resolution column summarises; the exact wording is given with each finding in §4 and in the [disposition list](#6-authors-disposition-appended-by-the-main-session-not-the-auditor).

## 1. Theorem A″ and its consequence

### The Lean statement matches its use

- Take $`z`$ to be a maximiser of $`W`$ on $`\{\mathrm{lin}\cdot z = 0,\ \lVert z\rVert_\infty \le 1\}`$. One exists by compactness, and $`W z = L_1 \gt 0`$.
- Take $`u`$ with $`W u = \Delta`$, and $`v = v_0`$.
- `hcase` is exactly case (ii) as defined in F1_F2: $`M \gt \lVert v_0\rVert`$, where $`M`$ is the minimum over $`W \neq 0`$.
- Take $`i_1`$ to be an index of the largest $`\lvert v_{0,i}\rvert`$, and $`\sigma_2`$ the second largest.
- The conclusion then gives a point with $`W = \Delta`$ and sup norm $`\le L^* + \sigma_1\sigma_2/(\sigma_1+\sigma_2)`$.
- The Lean theorem needs neither primitivity of $`v`$ nor minimality of $`\Delta`$, so nothing is assumed beyond what the note supplies.

### The consequence ratio ≤ min(1/t + c, 1 + ct) is correct

- In case (ii), $`\lambda_1 = \lVert v_0\rVert = \sigma_1`$ by (E2), and $`M \le L^* + \sigma_1 c`$ with $`c = \sigma_2/(\sigma_1+\sigma_2)`$.
- Divide by $`L^*`$ to get the bound $`1 + ct`$; divide by $`\sigma_1`$ to get $`1/t + c`$.
- Both denominators are $`\le \max(L^*, \lambda_1)`$.

### c is computed correctly from v₀ = T·(Rᵢ)

- Up to sign, the coordinates are $`T\cdot R_i`$, so $`\sigma_1 = T\cdot R_{(1)}`$, $`\sigma_2 = T\cdot R_{(2)}`$ and $`c = R_{(2)}/(R_{(1)}+R_{(2)})`$.
- Primitivity of $`T\cdot(P_i/e_i)`$ was re-proved (F1_F2, step 2): correct.
- The cross-product identity for $`\Delta`$ and the LP-duality breakpoints for $`L_1`$ were recomputed: both correct.

### Closed forms against the solver on the region

`cf_check.py` compares $`\lVert v_0\rVert = T\cdot R_{\max}`$ and $`t = \lVert v_0\rVert/L^*`$ with `solve_fast` on **all 4,373 run triples, both cases**: 0 mismatches.

### Finding S3-1 raised here

See [S3-1](#s3-1-definition-of-m) in §4: §1 defines $`M = \min\{\lVert x\rVert : W(x) = \Delta\}`$, but F1_F2 and the ratio use the minimum over $`W(x) \neq 0`$.

## 2. Necessary conditions (§2)

**Correct:**

- $`\delta/c \le t \le 1/(1+\delta-c)`$, which is non-empty if and only if $`c \ge \delta`$, if and only if (N1).
- $`c \le 1/2`$, which gives (N2−) $`t \ge 2\delta`$ and (N2+) $`t \le \tau`$.
- $`\mathrm{term}_y`$ equals the closed form: $`t = T^2 g\cdot R_{\max}\cdot m\cdot\prod R_i`$, and $`(\sum u - u_y)\cdot\prod R = R_y(S - R_y)`$.
- $`\mathrm{term}_y`$ is symmetric in which member is the sum.

**K bounds: correct.**

- $`T = \mathrm{lcm}(k/(k,2),\ e/(e,p),\ f/(f,s))`$ divides $`\mathrm{lcm}(k,e,f)`$ and is a multiple of $`k/\gcd(k,2)`$.
- For a prime $`r`$, at least one of $`P_i, P_j`$ differs from $`r`$, say $`P_i`$. Then
  ```math
  v_r(g) \le v_r(A_i) = v_r(e_i) \le \max(v_r(e_i), v_r(e_j)).
  ```
- If some exponent is 1, then $`A = 1`$.
- In the code, `Kb ≥ K` throughout, and lower bounds on $`K`$ are used only through $`T^2 \ge k^2/4`$ and $`T^2 \ge 4`$ (B1-B, $`e = 2`$).

## 3. Subclass inequalities (§3)

All of the following were re-derived; each is correct as written, except where an issue is listed.

### Exhaustiveness

- Exactly one member is even. The exponent patterns split as:
  - $`k = 1`$ (B2);
  - $`k \ge 2`$ with one odd exponent 1 (B1);
  - none equal to 1 (B3).
- B1: Case A $`R_p \le 1`$ / Case B $`R_p \gt 1`$, with Case B split into $`e \ge 3`$ / $`e = 2`$.
- B2 (with $`R_p \ge R_s`$): $`R_p \lt 2`$ / $`R_p \ge 2 \gt R_s`$ / $`R_s \ge 2`$.
- B3: $`e = f`$ / B3a $`2/k \ge R_s`$ / B3b $`2/k \lt R_s`$, with B3b split by whether $`2^k`$ is the smallest member.
- Ties are harmless: the labelling $`R_p \ge R_s`$ can be taken either way, and every bound used for $`p`$ holds under either choice.
- The code loops over all ordered $`(e, f)`$ pairs, so the labelled $`p`$ is always the one enumerated in the matching iteration.

### B1-A

- $`R_{(2)} \le 1`$, so $`s \le 1/\gamma`$, so $`s \in \{3, 5\}`$.
- (N2−) at $`2^k`$: $`\le 5\cdot(2/k)\cdot 6/(2\delta)`$.
- (N2−) at $`p^e`$: $`\le 5\cdot 1\cdot 6/(2\delta)`$.
- $`K = T^2 \le \mathrm{lcm}(k,e)^2`$.
- The job enumerates $`s`$ (`h = 1`), $`k \le 19`$, and all three sign patterns for the third member: correct.

### B1-B, e ≥ 3

- $`s \le R_p/\gamma`$ in both orders.
- $`e\gamma p^{e-1} \gt 1`$, so $`s \lt p^e`$, so $`s = \lvert 2^k - p^e\rvert`$.
- Pinning:
  - The code's `den` uses $`3^{e-1} \le p^{e-1}`$ in the safe direction.
  - $`P_0 - 1 \ge p`$, so $`X \ge s`$.
  - The interval $`[\mathrm{iroot}(2^k - X),\ \mathrm{iroot}(2^k + X) + 1]`$ is safe.
- k-cap: $`K\cdot R_p^2 \le k^2 p^2`$ and $`p^3 \le p^e \le 2^k/\mathrm{den} \le 2\cdot 2^k`$, which gives $`2^k \le (k\cdot c_B)^3\cdot 4`$.
  - The text writes "$`p^e \le 2\cdot 2^k`$" as if it came from the general fact. It actually comes from the pinning ($`1/\mathrm{den} \le 1.23`$).
  - It is true either way ([S3-2](#s3-2-b1-b-pinning-wording), wording).
- The $`e`$ range $`\le \mathrm{int}((k+1)/\log_2 3) + 1`$ is safe: verified, no violations for $`e`$ up to 40 beyond the bound.

### B1-B, e = 2

- $`\mathrm{term}_{p^2} \ge s`$ (using $`T \ge 2`$).
- $`\mathrm{term}_s \ge 3R_p`$.
- $`\mathrm{term}_{2^k} \ge (k/8)(p^2 + 2ps)/2^k \ge k/8`$, using $`2^k \le p^2 + s`$.
- Hence $`k \le 12`$, $`p^2 \le 2^{12} + p/(2\gamma)`$, and $`p \le 65`$.

### B2

- $`R_p \lt 2`$: $`p^e, s^f \le 8K/\delta`$, $`p \le 2e - 1`$, and the cap applies to the larger exponent through $`\mathrm{lcm}^2 \le E^4`$.
- $`R_p \ge 2 \gt R_s`$: $`R_p \le 2/\gamma`$, $`p^e \le K\cdot R_p^3/\delta`$ (using $`2 + R_s \lt 4 \le 2R_p`$), and $`s^f \le p^e + 2`$.
- $`R_s \ge 2`$, $`e \gt f`$: $`p^e - 2 \le s^f \lt p^f`$, impossible.
- $`e = f`$:
  - odd $`e`$: $`\lvert p - s\rvert\cdot(p^{e-1} + \dots + s^{e-1}) \ge 2\cdot 49`$;
  - even $`e`$: the difference is $`\equiv 0 \pmod 8`$.
- $`e \lt f`$: $`(\gamma fp/e)^f \le p^e(1 + 2/3^e)`$. For $`e \ge 4`$, $`p^{e-3} \le K/(\delta e^3)`$, using $`S - R_p \le 2R_p`$.

### B3, e = f

- Odd $`e`$: the cofactor is odd and $`\gt 1`$.
- Even $`e`$: the sum is $`\equiv 2 \pmod 4`$.
- The difference factors as $`(A - B)(A + B)`$, with $`\gcd = 2`$, so $`A - B = 2`$.
- $`m = e/2 \ge 2`$ is impossible, by the B2 argument.
- So $`p = 2^{k-2} + 1`$ and $`s = 2^{k-2} - 1`$ are both prime, which forces $`k - 2 = 2`$.
- [S3-3](#s3-3-b3-e--f-gcd-2-step): the step "both factors are powers of 2 with gcd 2, so the smaller one is 2" is left implicit.

### B3a

- All $`R \le 2/(k\gamma)`$.
- $`N_y \le K\cdot r\cdot r\cdot 2r/(2\delta)`$.
- $`p \le e\cdot r`$.

### B3b(i)

- $`\max(p^e, s^f) \lt 2^{k+1}`$, since the largest member is less than twice the middle one.
- (N2−) at $`2^k`$, with $`R_{\max} = R_p`$ and $`S - 2/k \le 2R_p`$, gives $`2^k \le 2K\cdot R_p^2/(k\delta)`$.
- The bounds on $`p^{e-2}`$ and $`s^{f-2}`$ follow (the latter via $`R_p \le R_s/\gamma`$).
- The $`R`$ lower bounds use `Kb ≥ K` in the safe direction.
- `plo` and `slo` are floors of $`\sqrt{\cdot}`$, which is safe.
- `phi` and `shi` use `iroot_lt` for strict inequalities: correct.
- Choosing either prime is valid, because both intervals are necessary conditions.
- k-cap: if $`e \ge 3`$, divide by $`e^2 \ge 9`$. If $`e = 2`$, then $`f \ge 3`$; divide by $`f^2\gamma^2 \ge 9\gamma^2`$. So the stated bound covers both cases.
  - Recomputed with an exact $`\log_2 3`$ (mpmath): `kc = 159`, the same as the code's float predicate.

### B3b(ii)

- $`e \gt f`$ is impossible: $`p^e/2 \lt s^f \le (f/e)^f\cdot p^f \lt p^f`$, so $`p^{e-f} \lt 2`$.
- $`p^{f-e} \lt 2(e/(\gamma f))^f`$.
- For $`e \ge 4`$, $`p^{e-3} \le K/(\delta e^3)`$ with $`k \lt e\cdot\log_2 p`$, which is used with a +1 margin.

### iroot and iroot_lt

`iroot` and `iroot_lt` are both exact (integer root, then exact adjustment with `Fraction`). Each call site rounds in the safe direction.

### Enumeration (§4)

- The third member is tested in all three sign patterns.
- `odd_prime_power` is correct: it finds the first $`j`$ with an exact prime root.
- Equal primes are rejected.
- The class-(b) filter is "at most one exponent equal to 1".
- Dedupe is by the sorted triple.
- The segmented sieve in `primes_in` is correct.
- The run reports `unsolved = 0`, so the `bd ≥ 1+δ or c < 10^30` gate skipped nothing. The largest member is $`1.68\cdot 10^{15}`$.

## 4. Issues

Each finding below gives its severity, the finding, the evidence, the fix the auditor asked for, and the resolution recorded in the [author's disposition](#6-authors-disposition-appended-by-the-main-session-not-the-auditor) (quoted unchanged).

### S2-1. Loop boxes with no written argument

**Severity.** S2.

**Finding.** The code scans fixed boxes, and its asserts check only that the maximum found lies **inside** the box:

- B1-A: $`k, e \lt 400`$;
- B3a: $`k, e, f \lt 200`$;
- B2c: $`e \lt 60`$;
- B3b(ii): $`e \lt 60`$, $`f \le 1.6e/\gamma + 2`$.

The note says "a polynomial against an exponential" but gives no inequality.

**Evidence (the missing arguments).** Each was checked numerically in `caps.py`.

- **B1-A.** Let $`X = \max(k, e)`$. Then $`2^X \le \max(2^k, 3^e) \le \max(30X^3/\delta, 15X^4/\delta)`$, which fails for $`X \ge 40`$ (true but not sharp; the exact threshold, recomputed in the Resolution below, is $`X \ge 26`$). A re-scan of a 1000×1000 box gives the same $`k \le 19`$, $`e \le 14`$, 130 pairs.
- **B3a.** Let $`X = \max(k, e, f)`$. Then
  ```math
  2^X \le \max(2^k, 3^e, 3^f) \le N_b \le K_b\cdot r^3/\delta \le X^8/(\gamma^3\delta),
  ```
  using $`K_b \le k^2 e^3 f^3`$ and $`r \le 1/\gamma`$. This fails beyond the value printed by `caps.py` (§5), which is far below 200.
- **B2c.** $`f \gt e/\gamma`$ gives $`(e/(\gamma f))^f\cdot(1 + 2/9) \lt 3`$, so it is infeasible; the code's `f ≤ int(e/γ) + 1` is right. For $`e \ge 4`$, $`3^{e-3} \le \mathrm{lcm}(e,f)^2/(\delta e^3) \le f^2/(\delta e) \le e/(\gamma^2\delta)`$, which fails for $`e \ge 10`$. Re-scan with $`e \lt 400`$ and $`f`$ up to $`3e/\gamma`$: the same 33 rows, $`\max e = 8`$, $`p \le 233`$.
- **B3b(ii).** $`p^{f-e} \ge 3`$ needs $`2(e/(\gamma f))^f \gt 3`$, which forces $`f \lt e/\gamma`$, inside the $`1.6e/\gamma`$ range. For $`e \ge 4`$ the $`K`$ bound is polynomial in $`e`$ and $`\log p`$. The re-scan result is in §5.
- **`first_fail`.** Its docstring says the tail is "asserted again over a long stretch", but there is no such assert. Every use is a monotone exponential-against-polynomial predicate. Recomputed over $`k`$ or $`E`$ up to 3000: `kB = 40`, `Ecap = 12`, `Ecap2 = 18`, `kc = 159`, `pB2 = 65`, all identical.

**Fix.** Add these one-line inequalities to §3, and correct or remove the misleading docstring.

**Resolution.** "S2-1: the loop-box inequalities are now in F5 §3 ("Loop boxes"); thresholds recomputed exactly (B1-A `X ≥ 26`, B3a `X ≥ 57`, B2c `e ≥ 10`)." For the docstring: "S3-4: docstrings corrected (comment-only)." (F5 §4, "Code comments", records the `first_fail` docstring as corrected.)

### S2-2. Two checks quoted as evidence are empty

**Severity.** S2.

**Finding.** The status table says the closed forms were "also re-checked on every case-(ii) triple of §4". The §4 table lists "closed-form t vs solver (case (ii)): 0 mismatches".

**Evidence.**

- **None** of the 4,373 region triples is in case (ii) (`cf_check.py`: `case ii = 0`). Both statements are vacuously true.
- As of this audit (2026-12-01), `cf_check.py` compares $`\lVert v_0\rVert`$ and $`t`$ on all 4,373 triples in both cases, with 0 mismatches. This is a real check; report it instead.
- Relatedly, at the true $`\delta`$, **no** class-(b) triple up to $`10^9`$ meets even the weak necessary conditions (`coverage.py`). At $`\delta`$ = 1/10, 1/20 and 1/25 exactly one triple does, and it is covered.
- So the "adversarial self-test" at $`\delta'`$ = 1/25 (a 1-element target set) is a weak test. The synthetic test in §5 is stronger.
- Below $`\delta \approx 1/26`$ the script asserts and stops (`den > 0` fails in B1-B), so smaller $`\delta`$ cannot be used.

**Fix.** Replace the vacuous "case-(ii) re-check" claims with the all-cases check (see [§6, Bottom line](#6-bottom-line)).

**Resolution.** "S2-2: the vacuous case-(ii) claims were replaced by the all-cases closed-form comparison (`verify_cf.py`, 20,088 triples, 0 mismatches) and the exact A″ bound maximum 47/45."

### S3 (minor)

The S3 items are editorial. The fixes are those implied by each finding; the resolutions are from the disposition list.

#### S3-1. Definition of M

- **Severity.** S3.
- **Finding.** §1 defines $`M = \min\{\lVert x\rVert : W(x) = \Delta\}`$, but F1_F2 and the ratio use the minimum over $`W(x) \neq 0`$.
- **Evidence.** The F1_F2 value is $`\le`$ the §1 value, so the bound transfers in the safe direction.
- **Fix.** The note should say this explicitly, or use one definition.
- **Resolution.** "S3-1, S3-2, S3-3: fixed in the note."

#### S3-2. B1-B pinning wording

- **Severity.** S3.
- **Finding.** B1-B: "$`p^e \le 2\cdot 2^k`$" comes from the pinning, not from the general fact.
- **Evidence.** See [B1-B, e ≥ 3](#b1-b-e--3) in §3: it comes from $`1/\mathrm{den} \le 1.23`$; it is true either way.
- **Fix.** Wording.
- **Resolution.** "S3-1, S3-2, S3-3: fixed in the note."

#### S3-3. B3 e = f gcd-2 step

- **Severity.** S3.
- **Finding.** B3 $`e = f`$: the gcd-2 step is implicit.
- **Evidence.** See [B3, e = f](#b3-e--f) in §3: the step "both factors are powers of 2 with gcd 2, so the smaller one is 2" is left implicit.
- **Fix.** Make the step explicit.
- **Resolution.** "S3-1, S3-2, S3-3: fixed in the note."

#### S3-4. closed.bound docstring

- **Severity.** S3.
- **Finding.** The `closed.bound` docstring is garbled ("valid always: case (i) has ratio 1 <= this when ... use max(1,.)").
- **Evidence.** The function itself is right.
- **Fix.** Correct the docstring.
- **Resolution.** "S3-4: docstrings corrected (comment-only)."

#### S3-5. Float LOG23 in B3b(i)

- **Severity.** S3.
- **Finding.** In B3b(i), `m` is built from the float `LOG23`.
- **Evidence.** This is harmless: an exact recomputation gives the same `kc = 159`, and the $`e, f`$ loop ranges carry a +1 margin.
- **Fix.** None required.
- **Resolution.** "S3-5, S3-6: no change needed."

#### S3-6. B1-B pinning prose

- **Severity.** S3.
- **Finding.** The §3 prose under B1-B ("one or two integers") describes the pinning more tightly than the code uses.
- **Evidence.** The code uses a safe general interval, so this is fine.
- **Fix.** None required.
- **Resolution.** "S3-5, S3-6: no change needed."

#### S3-7. Closed forms are written

- **Severity.** S3.
- **Finding.** The whole result still rests on the **written** family-2 closed forms.
- **Evidence.** The audit re-derived them, and `cf_check.py` matched them on the region. They are not machine-checked; this should stay flagged in §5 of the note.
- **Fix.** Keep the limitation flagged.
- **Resolution.** "S3-7: kept as a stated limitation." (See the update in the Status block for the later Lean status.)

## 5. Long-running checks (appended)

### 5.1 Cap re-derivation (caps.py, δ = 115/704)

Every cap matches the code. Each is re-derived over a much larger box, or with an exact predicate.

| Cap | Box or method | Result |
|---|---|---|
| B1-A | 1000 × 1000 box | $`k \le 19`$, $`e \le 14`$, 130 pairs |
| B1-B $`e`$-range | up to 40 past the code bound | 0 violations |
| B1-B, $`e \ge 3`$ | — | `kB = 40` |
| B1-B, $`e = 2`$ | — | `pB2 = 65` |
| B2a | $`E \lt 3000`$ | `Ecap = 12` |
| B2b | $`E \lt 3000`$ | `Ecap2 = 18` |
| B2c | $`e \lt 400`$, $`f \le 3e/\gamma`$ | 33 rows, $`\max e = 8`$, $`\max f\gamma/e = 0.51`$, $`p \le 233`$ |
| B3b(i) | exact $`\log_2 3`$ (mpmath) | `kc = 159`; the code's float predicate also gives 159 |
| B3b(ii) | $`e \lt 300`$, $`f \le 4e/\gamma`$ | 183 rows, $`\max e = 20`$, $`\max f = 34`$, $`p \le 2309`$ |
| B3a (analytic) | largest $`X`$ with $`2^X \le X^8/(\gamma^3\delta)`$ | $`X = 56`$, so every feasible $`k, e, f \le 56`$, inside the 200 box |

The B3b(ii) and B3a rows close S2-1 numerically. The written one-line arguments of S2-1 still need to go into the note.

### 5.2 Exact A″ bound over the region (exact_bound.py)

- Over all 4,373 triples, the maximum of $`\max(1, \min(1/t+c, 1+ct))`$ is $`47/45`$, at $`2+25=27`$, which is below 819/704.
- That maximum occurs in subclass B2a. Every other subclass has a maximum bound of exactly 1.
- Triples per tag:

  | Tag | Triples |
  |---|---|
  | `B1A` | 3 |
  | `B1B` | 123 |
  | `B1B2` | 93 |
  | `B2a` | 1 |
  | `B3a` | 132 |
  | `B3bi` | 1300 |
  | `B3bii` | 2721 |

### 5.3 Closed forms against the solver (cf_check.py)

- $`\lVert v_0\rVert`$ and $`t`$ were compared on all 4,373 triples: 0 mismatches.
- 0 of the triples are in case (ii).

### 5.4 Coverage at smaller δ (coverage.py)

Run with $`c \le 10^8`$ and $`10^9`$.

| $`\delta`$ | Triples meeting the weak necessary conditions | Covered |
|---|---|---|
| 115/704 | 0 | — |
| 1/10 | 1 | yes |
| 1/20 | 1 | yes |
| 1/25 | 1 | yes |
| 1/30, 1/35, 1/40 | — | the script asserts (`den > 0`) and stops |

### 5.5 Synthetic superset test (synth.py, real δ = 115/704)

This test checks the code region directly against the math at the real $`\delta`$.

**What it generates.** Tuples $`(2^k, p^e, s^f)`$ **without** the relation $`a + b = c`$, with:

- $`p \neq s`$ odd primes, and $`k \ge 2`$;
- $`e \ge 2`$, and $`p^e \le 10^{10}`$ (squares) or $`\le 10^{16}`$ (higher powers), with $`p \lt 10^5`$;
- $`s^f`$ from the same list, plus primes $`s \le 2000`$ (with $`f = 1`$, only when $`R_p \le 1`$, that is, B1-A);
- $`e \neq f`$;
- largest member $`\lt 2\cdot`$ middle member.

These are exactly the hypotheses that B1-A, B3a, B3b(i) and B3b(ii) use.

**What it checks.** It keeps every tuple that satisfies (N1), (N2−) and (N2+) with the true $`K`$, and checks that each one lies in a job cell $`(p, e, k)`$ or $`(s, f, k)`$.

**Result.** The run was stopped at the time budget after $`k = 2\ldots 30`$: **63,747 tuples kept, 0 missed**.

- This exercises the B3a, B3b(i) and B3b(ii) caps.
- It also exercises the `iroot`/`iroot_lt` rounding and the "shorter interval" prime choice, on many instances near the boundaries.
- It does not cover $`k \gt 30`$. That range is covered only by the written argument and the cap re-derivation (§5.1).

**Checked by hand only.** B1-B, B2 and B3 with $`e = f`$ use the exact relation, so they cannot be tested this way. All three were re-derived in §3.

## 6. Bottom line

**No S1.** On the stated inputs, the reduction of §3 is sound. Those inputs are:

- A″ (Lean);
- (E1)/(E2) (Lean);
- the written family-2 closed forms.

The code's region contains everything the math allows, on every test made. Every triple in the region has an exact A″ bound of at most 47/45 < 819/704.

So class (b) has ratio < 819/704 **independently of `solve_fast`**.

**Before calling §3 complete:**

- **S2-1:** write the missing one-line box arguments.
- **S2-2:** replace the vacuous "case-(ii) re-check" claims with the all-cases check.

The S3 items are editorial.

## 6. Author's disposition (appended by the main session, not the auditor)

This is the resolution list referred to with each finding above.

- S2-1: the loop-box inequalities are now in F5 §3 ("Loop boxes"); thresholds recomputed exactly (B1-A `X ≥ 26`, B3a `X ≥ 57`, B2c `e ≥ 10`).
- S2-2: the vacuous case-(ii) claims were replaced by the all-cases closed-form comparison (`verify_cf.py`, 20,088 triples, 0 mismatches) and the exact A″ bound maximum 47/45.
- S3-1, S3-2, S3-3: fixed in the note. S3-4: docstrings corrected (comment-only). S3-5, S3-6: no change needed. S3-7: kept as a stated limitation.
- The synthetic superset test is recorded as **partial** (k ≤ 30; B1-B, B2, B3 e=f hand-checked only).
