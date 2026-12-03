# The exact supremum of the ratio over family 1 (Proposition F4)

**Status: new, unpublished. A written reduction by an AI (not read by a mathematician) plus an exhaustive exact computation over the finite set the reduction leaves. The analytic input, Proposition F3.6, is machine-checked in Lean (`F3b.lean`, stated in the raw exponent data, standard axioms only). The reduction (§2) and the computation (§3) are NOT machine-checked.** Follow-up 2026-12 (V2), 2026-12-01/02. The Zenodo package is unchanged.

> **Update (2026-12-02, final stage).** The conclusion of F4 is now machine-checked in Lean, by a Lean reduction of its own to explicit finite boxes (cases A, B1, B2) checked by the kernel: `R106.Fam1Red.f4Red`, `fam1Hyp`, `fam1HypS` (files `Fam1Chk.lean`, `Fam1Red.lean`). The written reduction of §2 and the computation of §3 are not themselves formalised. Together with F5, F4 is part of the Molossian Sharp Three-Prime Extremal and Gap Theorem, machine-checked unconditionally (`R106.F5Done.c3_full`, `R106.F5Done.not_strict_2048`). This supersedes the statement in [§4](#4-consequence-for-the-three-prime-constant) that family 2, class (b) "is not settled", as far as $`c_3`$ is concerned: the class-(b) bound ratio $`\le 819/704`$ is now proved in Lean (F5), so $`c_3 = 819/704`$ is proved. The class-(b) supremum itself is still not determined. See `LEAN_STATUS.md`. The status text above records the status when this file was written.

## Contents

- [Notation](#notation)
1. [Statement](#1-statement)
2. [Reduction to a finite set](#2-reduction-to-a-finite-set)
3. [Exhaustive computation](#3-exhaustive-computation)
4. [Consequence for the three-prime constant](#4-consequence-for-the-three-prime-constant)
5. [Dependencies](#5-dependencies)
6. [Literature](#6-literature)

## Notation

Notation as in `F3_family1_reduction.md`: the general symbols ($`\Lambda`$, $`W`$, $`\Delta`$, $`L_1`$, $`L^*`$, $`M`$, $`\lambda_1`$, $`v_0`$, ratio) are recalled in `F1_F2_ratio_one.md` (Setting and notation); the family-1 symbols $`p^e`$, $`N = r_1^{e_1}r_2^{e_2}`$, $`b_1, b_2`$, $`B = b_1 + b_2`$, $`m = \max(b_1, b_2)`$, $`g`$, $`h`$, $`d`$, $`A'`$, $`g'`$ are defined in F3 §1. In this file:

- $`\rho = (1 - \delta)/\delta`$ is a constant (§2); it is not the ratio and not an exponent;
- **(A)**, **(bal)** and **(A′)** are labels of inequalities (§2); the label (A′) names an inequality, not the integer $`A'`$, and it is not Theorem A′.

## 1. Statement

**Proposition F4.** For every family-1 triple ($`1 + b = c`$, $`\omega(bc) = 3`$),

```math
\text{ratio} \le 819/704 = 1.16335\ldots,
```

with equality **only** for $`1 + 2047 = 2048`$.

Together with `Record.lean` (the ratio of $`1 + 2047 = 2048`$ is exactly $`819/704`$, machine-checked), the supremum of the ratio over family 1 is $`819/704`$, and it is attained.

The only other family-1 triple with ratio $`\gt 1`$ in the finite set of §2 is $`1 + 64 = 65`$ (ratio $`14/13`$). F4 does **not** assert that these are the only ratio $`\gt 1`$ triples in family 1; it controls only ratios $`\ge 819/704`$.

## 2. Reduction to a finite set

Put $`\delta = 115/704`$ and $`\rho = (1 - \delta)/\delta = 589/115`$. Suppose ratio $`\ge 1 + \delta`$.

**Step 1 (F3.6).** $`\text{ratio} \le 1 + b_1b_2 / \max(A', B\cdot m, B\cdot g')`$ (Lean: `F3b_family1a/1b`). Hence

- **(A)** $`\delta\cdot A' \le b_1b_2`$;
- **(bal)** $`\delta\cdot B\cdot m \le b_1b_2 = m\cdot\min(b_1, b_2)`$, that is, $`\delta(m + \min) \le \min`$, that is, **$`m \le \rho\cdot\min(b_1, b_2)`$**.

**Step 2 (arithmetic of the data).** With $`h = \gcd(e_1r_2, e_2r_1)`$:

- $`g = r_1^{e_1-1} r_2^{e_2-1} h`$, $`b_1 = e_1r_2/h`$, $`b_2 = e_2r_1/h`$, so $`b_1b_2 = e_1e_2r_1r_2/h^2`$;
- $`d = \gcd(e\cdot p^{e-1}, g) \le e\cdot h`$.
  - For a prime $`q \neq p`$, $`v_q(d) \le v_q(e)`$.
  - For $`q = p`$, $`v_p(d) \le v_p(g) = v_p(h)`$, because $`p \nmid r_1r_2`$.

Then (A) gives $`\delta\cdot e\cdot p^{e-1}/d \le e_1e_2r_1r_2/h^2`$, so

**(A′)**

```math
p^{e-1} \le \frac{e_1e_2r_1r_2}{\delta\cdot h}.
```

**Step 3a ($`p`$ odd).**

1. $`N = p^e \pm 1`$ is even. Label $`r_1 = 2`$ and $`r_2 = r`$, an odd prime.
2. Then $`b_1 = e_1r/h`$ and $`b_2 = 2e_2/h`$. By (bal), $`e_1r \le 2\rho e_2`$, so $`r \le 2\rho e_2/e_1`$.
3. Putting this into (A′) gives $`p^{e-1} \le 2e_1e_2r/\delta \le (4\rho/\delta)\cdot e_2^2`$.
4. Since $`r \ge 3`$ and $`N \le p^e + 1`$, we have $`e_2 \le \lfloor \log_3(p^e + 1)\rfloor`$, so
   ```math
   p^{e-1} \le C\cdot\lfloor \log_3(p^e + 1)\rfloor^2, \qquad C = 4\rho/\delta = 125.4\ldots
   ```

**Why this region is finite.**

- $`f(x) = x^{e-1}/\log_3(x^e + 1)^2`$ satisfies
  ```math
  f'/f \ge \big((e-1) - 2e/\ln(x^e + 1)\big)/x.
  ```
  So $`f`$ is increasing once $`\ln(x^e + 1) \gt 2e/(e-1)`$. That holds for $`x \ge 8`$ when $`e = 2`$, and for $`x \ge 3`$ when $`e \ge 3`$.
- So for each $`e`$, the condition fails for every $`p`$ beyond the first failure at some $`p \ge 8`$.
- Once the condition fails at $`p = 3`$ (for $`e \ge 3`$), it fails for all $`p`$, and for all larger $`e`$, because $`3^{e-1}`$ gains a factor 3 per step while $`(e+1)^2`$ gains less.

The region is: $`e = 2`$, $`p \le 45263`$; $`e = 3`$, $`p \le 139`$; $`e = 4`$, $`p \le 23`$; $`e = 5`$, $`p \le 7`$; $`e = 6`$, $`p \le 5`$; $`e = 7, 8, 9`$, $`p = 3`$. That is 4,744 pairs $`(p, e)`$.

**Step 3b ($`p = 2`$).** $`N`$ is odd, so $`r_1, r_2 \ge 3`$.

- **Shape $`e_1 = e_2 = 1`$.**
  - Here $`h = g = d = 1`$ and $`A' = e\cdot 2^{e-1}`$.
  - (A) gives $`\delta\cdot e\cdot 2^{e-1} \le r_1r_2 = N \le 2^e + 1`$.
  - So $`e \le (2/\delta)(1 + 2^{-e}) \lt 12.25`$, that is, $`e \le 12`$.
- **Other shapes.**
  - $`2^{e-1} \ge (N - 1)/2`$, so (A′) gives $`N - 1 \le 2e_1e_2r_1r_2/\delta`$, that is,
    ```math
    r_1^{e_1-1} r_2^{e_2-1} \le 2e_1e_2/\delta + 1/9.
    ```
    - This bounds $`(e_1, e_2)`$, since $`3^{e_1+e_2-2}`$ must stay below the right side.
    - It bounds any prime whose exponent is $`\ge 2`$.
  - The remaining prime has exponent 1. (bal) then bounds it: $`e_2r_1 \le \rho e_1r_2`$ and $`e_1r_2 \le \rho e_2r_1`$.
  - Enumerating every allowed $`(e_1, e_2, r_1, r_2)`$ gives 150 rows, with $`N \le 28037`$, hence $`e \le 14`$.

So a family-1 triple with ratio $`\ge 819/704`$ has prime-power member $`p^e`$ in this explicit finite set.

## 3. Exhaustive computation

- **Script and run.** `precode/frontier/theory/adversarial/fam1_sup.py`; output in `precode/runs/frontier/ratio_sweep/run2/fam1_sup.txt`; run time 43 s.
- **What it covers.**
  - Every $`p^e`$ of §2, plus every $`2^e`$ up to $`e = 20`$ as a margin.
  - Both $`p^e + 1`$ and $`p^e - 1`$.
  - Every family-1 triple arising this way.
- **How each triple is evaluated.** Twice and exactly:
  - by the F3 formula (`fam1red.reduced`);
  - by the independent lattice solver `r3sweep.solve_fast`, which was validated against three independent sources in the first report.

| Quantity | Value |
|---|---|
| family-1 triples evaluated | 608 |
| disagreements between the two solvers | **0** |
| triples with ratio $`\gt 1`$ | $`1 + 2047 = 2048`$ ($`819/704`$), $`1 + 64 = 65`$ ($`14/13`$) |
| triples with ratio $`\ge 819/704`$ | $`1 + 2047 = 2048`$ only |

The same conclusion is consistent with every earlier sweep: `fam1pp`, `fam1red`, and the three `fam1s` S-unit searches, the largest of which reaches $`N \le 10^{100}`$ with primes $`\le 100`$.

## 4. Consequence for the three-prime constant

Combining these results:

- F4 (family 1, this note);
- F2 (family 2 with at least two prime members, ratio exactly 1; Lean);
- `Record.lean` (lower bound; Lean);
- the classification (`Classify.lean`: every $`\omega = 3`$ coprime triple is in family 1a, 1b or 2).

The best constant $`c_3`$ in Theorem S for $`\omega = 3`$ satisfies

```math
819/704 \le c_3 \le \max\big(819/704,\ \sup \text{over family 2, class (b)}\big).
```

So **$`c_3 = 819/704`$ follows as soon as family 2, class (b) (at most one prime member) has ratio $`\le 819/704`$**. That class is not settled. The `fam2b` sweep (complete for $`c \le 10^{16}`$) found ratio 1 for all of its 24,142,729 triples.

> *Update (2026-12-02):* the class-(b) bound ratio $`\le 819/704`$ is now proved in Lean (F5), so $`c_3 = 819/704`$ is machine-checked unconditionally; the class-(b) supremum itself is still not determined. See the update at the top of this file.

## 5. Dependencies

| Step | Uses | Status |
|---|---|---|
| Step 1 | F3.6 | Lean (`F3b.lean`) |
| Step 2 | $`g`$, $`b_i`$, $`d`$ in terms of the exponents (F3 table) | elementary, written |
| Step 3a/3b | parity, (bal), (A′), monotonicity of $`f`$ | written; the enumeration bounds are re-derived in `fam1_sup.py` |
| §3 | finite computation, two independent exact solvers | computational |

## 6. Literature

The argument uses only F3.6 and elementary arithmetic. It needs no S-unit or Baker-type finiteness: the condition ratio $`\ge 819/704`$ is strong enough on its own to bound everything. Whether the weaker condition ratio $`\gt 1`$ has only finitely many solutions remains open (F3 §5), and it would need such tools.
