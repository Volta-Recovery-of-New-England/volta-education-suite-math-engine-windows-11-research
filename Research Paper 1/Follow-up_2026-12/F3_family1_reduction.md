# An exact reduction of family 1 (Proposition F3)

**Status: new, unpublished, a written proof by an AI, not read by a mathematician. Corollary F3.4 (with F3.3's upper bound, which it uses) is machine-checked in Lean (`lean/R106/R106/F3.lean`), and so is the bound F3.6 (`lean/R106/R106/F3b.lean`, unconditional), both with standard axioms; with the lower half (`Exact.lean`) F3.4 is checked as the equality ratio = 1, only; F3.1–F3.2, F3.5 and F3.7 are NOT machine-checked.** Every claim below is also asserted, triple by triple, by `precode/frontier/theory/adversarial/fam1red.py`; the validation counts are in [§6](#6-validation). Follow-up 2026-12 (V2), 2026-12-01/02. The Zenodo package is unchanged.

> **Update (2026-12-02, final stage).** The status above is still accurate as stated, with these precisions from `LEAN_STATUS.md`: F3.4 is machine-checked under its explicit arithmetic hypothesis `crit` (`ratio_one_crit`, `F3_family1a`, `F3_family1b` in `F3.lean`); F3.6 is machine-checked as `ratio_bound`, `F3b_family1a`, `F3b_family1b` in `F3b.lean`, while the one-line deduction "$`\lt 3/2`$" from it is a paper step and not itself formalised; F3.1–F3.2, F3.5 and F3.7 are written proofs only. The supremum question left open in [§5](#5-what-f3-does-not-settle) is now settled and machine-checked unconditionally as part of the Molossian Sharp Three-Prime Extremal and Gap Theorem (`R106.F5Done.c3_full`, `R106.F5Done.not_strict_2048`); finiteness of the triples with ratio $`\gt 1`$ is still open.

## Contents

- [Notation](#notation)
1. [Setting](#1-setting)
2. [Proposition F3 (exact reduction)](#2-proposition-f3-exact-reduction)
3. [The two-variable problem](#3-the-two-variable-problem)
4. [Consequences](#4-consequences)
5. [What F3 does not settle](#5-what-f3-does-not-settle)
6. [Validation](#6-validation)
7. [Dependencies](#7-dependencies)

## Notation

Notation is that of `F1_F2_ratio_one.md` (Setting and notation): Pasten's $`\mathrm{lin}`$, $`w`$; $`\Lambda`$, $`W`$, $`\Delta`$, $`L_1`$, $`L^* = \Delta/L_1`$, $`M`$, $`\lambda_1`$, $`v_0`$; the sup norm; facts E1–E3. The symbols special to family 1 ($`A`$, $`G_i`$, $`g`$, $`b_i`$, $`B`$, $`m`$, $`d`$, $`A'`$, $`g'`$, $`N(n)`$, $`K_0`$, $`X`$) are defined in the table of §1. Note that $`A'`$ is an integer defined in §1; it is unrelated to Theorem A′. F3 contains F1 as a special case (§4, Corollary F3.4).

## 1. Setting

Family 1: $`1 + b = c`$, $`\omega(bc) = 3`$. One of $`b, c`$ is a prime power $`P = p^e`$ ($`e \ge 1`$), the other is $`N = r_1^{e_1} r_2^{e_2}`$. Put

| Symbol | Definition |
|---|---|
| $`A`$ | $`c_p(P) = e\cdot p^{e-1}`$ |
| $`G_i`$ | $`c_{r_i}(N) = e_i N / r_i`$ |
| $`g`$ | $`\gcd(G_1, G_2)`$ |
| $`b_i`$ | $`G_i / g`$ (so $`\gcd(b_1, b_2) = 1`$) |
| $`B`$, $`m`$ | $`b_1 + b_2`$, $`\max(b_1, b_2)`$ |
| $`d`$, $`A'`$, $`g'`$ | $`\gcd(A, g)`$, $`A/d`$, $`g/d`$ (so $`\gcd(A', g') = 1`$) |
| $`N(n)`$ | $`\min\{ \max(\lvert x_1\rvert, \lvert x_2\rvert) : b_1x_1 + b_2x_2 = n,\ x \in \mathbb{Z}^2 \}`$ |
| $`K_0`$ | $`\lceil (A' + (b_1 - 1)(b_2 - 1)) / B \rceil`$ |
| $`X`$ | $`\max(g', m)`$ |

Explicitly $`b_1 = e_1r_2/h`$, $`b_2 = e_2r_1/h`$ with $`h = \gcd(e_1r_2, e_2r_1)`$, and $`g = r_1^{e_1-1} r_2^{e_2-1} h`$.

## 2. Proposition F3 (exact reduction)

**Proposition F3.**

**(F3.1)** $`\Delta = A g'`$, $`L_1 = \min(A, G_1 + G_2)`$, hence

```math
L^* = \max(g', A'/B).
```

**(F3.2)** $`\Lambda = \{(g't, x_1, x_2) : t \in \mathbb{Z},\ b_1x_1 + b_2x_2 = A't\}`$, $`v_0 = (0, b_2, -b_1)`$, $`\lVert v_0\rVert = m`$, and

```math
M = \min_{t \ge 1} \max\big(g't,\ N(A't)\big).
```

**Proof.** Coordinates are ordered $`(p, r_1, r_2)`$; $`c_q(1) = 0`$.

1. **The lattice.**
   - *Case (1a): $`b = P`$, $`c = N`$.* $`\mathrm{lin} = (A, -G_1, -G_2)`$ and $`w = (c_\cdot(b)) = (A, 0, 0)`$, so $`W(x) = A\cdot y`$ with $`y = x_p`$.
   - *Case (1b): $`c = P`$, $`b = N`$.* $`\mathrm{lin} = (-A, G_1, G_2)`$ and $`w = (0, G_1, G_2)`$; on $`\Lambda`$, $`W(x) = \mathrm{lin}\cdot x + A\cdot y = A\cdot y`$.
   - In both cases $`\Lambda = \{(y, x_1, x_2) \in \mathbb{Z}^3 : A y = G_1x_1 + G_2x_2\}`$ and $`W = A y`$.
2. **Description of $`\Lambda`$.** Dividing by $`d`$: $`A'y = g'(b_1x_1 + b_2x_2)`$. As $`\gcd(A', g') = 1`$, $`g' \mid y`$; write $`y = g't`$, then $`b_1x_1 + b_2x_2 = A't`$. Conversely every such $`(t, x)`$ gives a point. This is the description of $`\Lambda`$.
3. **$`\Delta`$.** $`W = A g' t`$, and $`t = 1`$ is attained ($`\gcd(b_1, b_2) = 1`$), so $`W(\Lambda) = A g' \mathbb{Z}`$ and $`\Delta = A g'`$.
4. **$`L_1`$ and $`L^*`$.** $`L_1 = \max\{A y : \lvert y\rvert, \lvert x_1\rvert, \lvert x_2\rvert \le 1,\ A y = G_1x_1 + G_2x_2\} = \min(A, G_1 + G_2)`$. Upper bound: $`A y \le A`$ because $`\lvert y\rvert \le 1`$, and $`A y = G_1x_1 + G_2x_2 \le G_1 + G_2`$. Attainment: if $`A \le G_1 + G_2`$, take $`y = 1`$ and $`x_1 = x_2 = A/(G_1+G_2)`$; if $`A \gt G_1 + G_2`$, take $`x_1 = x_2 = 1`$ and $`y = (G_1+G_2)/A`$. Then
   ```math
   L^* = A g' / \min(A, G_1+G_2) = \max\big(g',\ A g'/(gB)\big) = \max(g', A'/B).
   ```
5. **$`v_0`$.** $`\Lambda_0 = \{t = 0\} = \{(0, x_1, x_2) : b_1x_1 + b_2x_2 = 0\} = \mathbb{Z}\cdot(0, b_2, -b_1)`$ by coprimality.
6. **$`M`$.** $`W(x) \neq 0`$ if and only if $`t \neq 0`$; the symmetry $`x \mapsto -x`$ lets us take $`t \ge 1`$; for fixed $`t`$ the least norm is $`\max(g't, N(A't))`$. ∎

## 3. The two-variable problem

**Lemma F3.3 (semigroup form and bounds).** For $`n \ge 0`$:

- $`N(n) = \min\{K : BK - n = b_1i_1 + b_2i_2 \text{ for some integers } 0 \le i_1, i_2 \le 2K\}`$;
- $`\lceil n/B\rceil \le N(n) \le \max\big(\lceil (m - 1)/2\rceil,\ \lceil (n + (b_1-1)(b_2-1))/B\rceil\big)`$.

**Proof.**

1. **Semigroup form.** Substitute $`x_j = K - i_j`$: $`|x_j| \le K`$ if and only if $`0 \le i_j \le 2K`$, and $`b_1x_1 + b_2x_2 = n`$ if and only if $`b_1i_1 + b_2i_2 = BK - n`$. The set of feasible $`K`$ is upward closed, which gives the first line.
2. **Lower bound.** $`n = b_1x_1 + b_2x_2 \le BK`$.
3. **Upper bound.** Say $`b_1 \ge b_2`$ (the other case is symmetric). Let $`K`$ be at least both terms of the max and put $`x = BK - n \ge (b_1-1)(b_2-1)`$.
   - Choose $`i_2 \in [0, b_1-1]`$ with $`b_2i_2 \equiv x \pmod{b_1}`$ ($`b_2`$ is invertible mod $`b_1`$).
   - Then $`x - b_2i_2 \ge (b_1-1)(b_2-1) - b_2(b_1-1) = -(b_1-1) \gt -b_1`$ and is divisible by $`b_1`$, hence $`\ge 0`$; put $`i_1 = (x - b_2i_2)/b_1 \ge 0`$.
   - Now $`i_2 \le b_1 - 1 \le 2K`$ because $`K \ge \lceil (m-1)/2\rceil`$, and $`i_1 \le x/b_1 = (BK - n)/b_1 \le 2K`$ because $`(b_2 - b_1)K \le 0 \le n`$. ∎

(This is the elementary Frobenius bound for $`\langle b_1, b_2\rangle`$; see §7 of the consolidated report: standard material, cited not claimed.)

## 4. Consequences

**Corollary F3.4 (ratio-1 criterion).** If $`K_0 \le X = \max(g', m)`$, the ratio is 1.

**Proof.** $`M \le \max(g', N(A')) \le \max(g', \lceil (m-1)/2\rceil, K_0) \le X`$ by F3.2 ($`t = 1`$) and F3.3. If $`M \le m`$, the ratio is 1 by E3. Otherwise $`M \le g' \le L^*`$, so $`M = L^*`$ by E1. ∎

**F1 is the case $`e = 1`$.** Then $`A = A' = 1`$ and $`1 + (b_1-1)(b_2-1) \le b_1b_2 \le Bm`$, so $`K_0 \le m`$.

The criterion holds whenever $`A' \le BX - (b_1-1)(b_2-1)`$. Since $`BX \ge Bm = m^2 + b_1b_2`$ (taking $`m = b_1`$), **ratio $`\gt 1`$ forces $`A' \ge m^2 + B`$.**

**Bound F3.5.** Always

```math
\text{ratio} \le \frac{\max(X, K_0)}{\max(X, A'/B)}.
```

**Proof.** If $`M \le m`$ the ratio is 1 (and the right side is $`\ge 1`$ since $`K_0 \ge A'/B`$). Otherwise $`\lambda_1 = m`$ (E2), the denominator is $`\max(L^*, m) = \max(X, A'/B)`$, and $`M \le \max(X, K_0)`$ as in F3.4. ∎

**Bound F3.6.** Always

```math
\text{ratio} \le 1 + \frac{b_1b_2}{\max(A',\ B\cdot m,\ B\cdot g')}.
```

In particular $`\text{ratio} \le 1 + \min(b_1, b_2)/B \le 3/2`$, and in fact **ratio $`\lt 3/2`$ for every family-1 triple**.

**Proof.**

1. If $`K_0 \le X`$, the ratio is 1.
2. Otherwise, by F3.5, $`\text{ratio} \le K_0 / \max(X, A'/B)`$, and
   $`K_0 \le (A' + (b_1-1)(b_2-1) + B - 1)/B = (A' + b_1b_2)/B`$. So
   ```math
   \text{ratio} \le \frac{A' + b_1b_2}{\max(BX, A')} \le 1 + \frac{b_1b_2}{\max(BX, A')}.
   ```
3. With $`m = b_1`$, $`b_1b_2/(Bm) = b_2/B = \min(b_1,b_2)/B \le 1/2`$, with equality only for $`b_1 = b_2 = 1`$.
4. In that case $`K_0 = \lceil A'/2\rceil`$, and either $`A' \le 2`$ (then $`K_0 = 1 \le X`$, ratio 1) or $`\text{ratio} \le 1 + 1/A' \le 4/3`$. ∎

This re-proves Theorem S for family 1 by a route independent of the published proof (and of the Lean proof), with an explicit, usually much smaller, constant.

**F3.7 (exact formula in the regime $`A' \ge B\cdot X`$).** Let $`k = (-A'\cdot b_1^{-1}) \bmod B`$ ($`b_1`$ is a unit mod $`B`$) and $`j^* = \min(b_1k,\ b_2(B - k))`$. If $`A' \ge B\cdot\max(g', m)`$, then $`t = 1`$ is optimal and

```math
\text{ratio} = 1 + j^*/A', \qquad \text{with } j^* \le b_1b_2.
```

**Proof.**

1. **The least semigroup element in the class of $`-A'`$.** Elements $`b_1i_1 + b_2i_2`$ ($`i \ge 0`$) are $`\equiv b_1(i_1 - i_2) \pmod B`$, so those $`\equiv -A'`$ have $`i_1 - i_2 \equiv k`$. For $`i_1 - i_2 = k + sB`$: $`s \ge 0`$ gives value $`\ge b_1k`$ (at $`s = 0, i_2 = 0`$), and $`s \le -1`$ gives $`\ge b_2(B - k)`$ (at $`s = -1, i_1 = 0`$). So $`j^*`$ is the least element of the semigroup in the class of $`-A'`$.
2. **$`N(A')`$.** Its indices are $`\le B - 1 \lt 2m \le 2A'/B \le 2K`$ for $`K = (A' + j^*)/B`$, so by F3.3 $`N(A') = (A' + j^*)/B`$.
3. **$`j^* \le b_1b_2`$.** If $`k \le b_2`$, then $`b_1k \le b_1b_2`$; otherwise $`B - k \lt b_1`$.
4. **$`M = N(A')`$.** Since $`A' \ge Bm \ge b_1b_2 \ge j^*`$, $`N(A') \le 2A'/B \le N(A't)`$ for $`t \ge 2`$, and $`N(A') \ge A'/B \ge g'`$; hence $`M = N(A')`$.
5. **The ratio.** Finally $`L^* = A'/B \ge m \ge \lambda_1`$, so $`\text{ratio} = B\cdot N(A')/A' = 1 + j^*/A'`$. ∎

**Check on the record triple.** For $`1 + 2047 = 2048`$: $`p^e = 2^{11}`$, $`2047 = 23\cdot 89`$, $`b = (89, 23)`$, $`B = 112`$, $`A' = 11264 \ge B\cdot m = 9968`$, $`k = 32`$, $`j^* = \min(89\cdot 32,\ 23\cdot 80) = 1840`$, and

```math
\text{ratio} = 1 + 1840/11264 = 819/704 = 1.163352\ldots,
```

exactly the computed value. F3.6 gives $`\le 1.1817`$.

The triple $`1 + 64 = 65`$ lies in the middle zone ($`B\cdot X - (b_1-1)(b_2-1) \lt A' \lt B\cdot X`$): $`b = (13, 5)`$, $`A' = 192`$, $`K_0 = 14`$, and F3.5 gives $`14/13`$, which is the exact ratio.

## 5. What F3 does not settle

- **Supremum over family 1.** F3.6 gives $`\lt 3/2`$, and F3.4 says ratio $`\gt 1`$ needs $`A' \ge m^2 + B`$, that is,
  ```math
  e\cdot p^{e-1}/d \ge \big(\max(e_1r_2, e_2r_1)/h\big)^2 + B \quad\text{with}\quad r_1^{e_1}r_2^{e_2} = p^e \pm 1.
  ```
  This is a near-coincidence of S-unit type (the $`N`$-part must be built from small primes relative to $`\sqrt{e\, p^{e-1}}`$). Whether it has finitely many solutions, and whether $`819/704`$ is the supremum, is **open**. No finiteness argument is claimed here. *Update:* the supremum question is settled in `F4_family1_supremum.md` (sup $`= 819/704`$, attained only at $`2048`$); finiteness of ratio $`\gt 1`$ is still open.
- **Family 2, class (b)** (at most one prime member) is not covered by F2 or F3; see the fam2b sweep in `COMPUTATIONS.md`.

## 6. Validation

Script: `fam1red.py`; outputs in `precode/runs/frontier/ratio_sweep/run2/fam1red_*`.

Each family-1 triple is solved by the independent lattice solver `r3sweep.solve_fast`, and F3.1/F3.2 ($`M`$, $`L^*`$, $`\lVert v_0\rVert`$), the semigroup form, F3.3's bounds, F3.4, F3.5, F3.6 and F3.7 are all **asserted on every triple** (F3.7 is asserted whenever its hypothesis holds; it is not used as a filter). A synthetic mode checks F3.3–F3.7 on random reduced data $`(b_1, b_2, A', g')`$ against a brute-force $`M`$.

| Run | Coverage | Triples | Failures |
|---|---|---|---|
| `check 1e5` | all family-1 triples, $`c \le 10^5`$ | 3,106 | 0 |
| `synth 2e4 60` | random $`b_i \le 60`$ | 20,000 draws | 0 |
| `check 3e6`, `pp 1e14 2`, `pp 1e30 4`, `synth 2e6 400` | see `COMPUTATIONS.md` §4 | *final counts there* | |

## 7. Dependencies

| Step | Uses |
|---|---|
| F3.1, F3.2 | Pasten's $`\mathrm{lin}`$, $`w`$ for $`a = 1`$; $`\gcd(b_1,b_2) = \gcd(A',g') = 1`$ |
| F3.3 | elementary (Frobenius-type bound) |
| F3.4 | F3.2, F3.3, E1–E3 |
| F3.5, F3.6 | F3.2, F3.3, E1, E2 |
| F3.7 | F3.2, F3.3, E2 |

None uses Theorem A′ or Theorem S.
