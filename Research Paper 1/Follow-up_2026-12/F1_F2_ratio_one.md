# Two classes of three-prime triples with ratio exactly 1 (Propositions F1 and F2)

**Status: new, unpublished. F1 is machine-checked in Lean (`lean/R106/R106/F1.lean`, 2026-12-01 evening); F2's conclusion (ratio 1) is machine-checked in Lean by a shorter route (`lean/R106/R106/F2.lean`, see the remark after Claim F2); the criterion proof $`\lVert v_0\rVert \ge 2L^*`$ below and the closed forms remain written proofs, NOT machine-checked.** The written proofs are by an AI (Claude); no mathematician has read them. This is follow-up material to the R10.6 package posted on Zenodo, which stays unchanged. Version: follow-up 2026-12 (V2), 2026-12-01.

> **Update (2026-12-02, final stage).** Two statements of this file are out of date; the text above and below records the status when it was written.
> - The family-2 closed forms `Δ_cf`, `L1_cf` and `v₀` (see [Closed forms](#closed-forms)) are now machine-checked: `ClosedF2.lean`, `Prim.lean`, `Attain.lean` (see `LEAN_STATUS.md`). This supersedes the "closed forms remain written proofs" part of the status line and the "F2 closed forms" row of the [Dependencies](#dependencies) table. The criterion $`\lVert v_0\rVert \ge 2L^*`$ itself is still a written proof only.
> - "No gap theorem is claimed" (in [What F1 and F2 do and do not give](#what-f1-and-f2-do-and-do-not-give)) is superseded. The Molossian Sharp Three-Prime Extremal and Gap Theorem (optimal bound $`819/704`$, unique extremizer $`1 + 2047 = 2048`$, optimal secondary bound $`14/13`$, unique secondary extremizer $`1 + 64 = 65`$) is machine-checked unconditionally in Lean: `R106.F5Done.c3_full`, `R106.F5Done.not_strict_2048`, `R106.F6Done.gap13`, `R106.F6Attain.not_sharp_65_all`, `R106.F6Attain.not_strict_65_all`, `R106.F6Attain.not_sharp_2048_all`, `R106.F6Attain.not_strict_2048_all`. See `LEAN_STATUS.md` and `F6_gap_and_uniqueness.md`.

## Contents

1. [Setting and notation](#setting-and-notation)
2. [Proposition F1: family 1 with a prime as the prime-power member](#proposition-f1-family-1-with-a-prime-as-the-prime-power-member)
3. [Proposition F2: family 2 with at least two prime members](#proposition-f2-family-2-with-at-least-two-prime-members)
   - [Closed forms](#closed-forms)
   - [Criterion](#criterion)
   - [Claim F2](#claim-f2)
4. [What F1 and F2 do and do not give](#what-f1-and-f2-do-and-do-not-give)
5. [Dependencies](#dependencies)

## Setting and notation

The setting is that of R10.6 §5 (V1 theory note, §1 and §5).

**Triples.** $`a + b = c`$, $`0 \lt a \lt b`$, $`\gcd(a, b) = 1`$, and $`abc`$ has exactly three prime factors.

**Pasten's vectors.** For each prime $`p \mid abc`$,

```math
\mathrm{lin}_p = c_p(a) + c_p(b) - c_p(c), \qquad w_p = a\,c_p(b) - b\,c_p(a), \qquad c_p(n) = \frac{n\,v_p(n)}{p}.
```

$`\Lambda = \{x \in \mathbb{Z}^3 : \mathrm{lin}\cdot x = 0\}`$ and $`W(x) = w\cdot x`$. The norm $`\lVert\cdot\rVert`$ is the sup norm.

| Symbol | Meaning |
|---|---|
| $`L_1`$ | maximum of $`W`$ on $`\{z : \mathrm{lin}\cdot z = 0,\ \lVert z\rVert \le 1\}`$ |
| $`\Delta`$ | positive generator of $`W(\Lambda)`$ |
| $`L^* = \Delta/L_1`$ | |
| $`M`$ | minimum of $`\lVert x\rVert`$ over $`x \in \Lambda`$ with $`W(x) \neq 0`$ |
| $`\lambda_1`$ | shortest nonzero vector of $`\Lambda`$ |
| $`v_0`$ | primitive generator of $`\Lambda_0 = \Lambda \cap \ker W`$ |
| ratio | $`M / \max(L^*, \lambda_1)`$ |

In F1, $`\rho`$ and $`\sigma`$ denote exponents (as in $`r^\rho s^\sigma`$), not the ratio.

**Scaling.** Multiplying $`\mathrm{lin}`$ by a nonzero scalar changes nothing. Multiplying $`w`$ by $`t \gt 0`$ multiplies $`\Delta`$ and $`L_1`$ by $`t`$, and leaves $`\Lambda`$, $`\Lambda_0`$, $`v_0`$, $`M`$, $`\lambda_1`$, $`L^* = \Delta/L_1`$ and the ratio unchanged. Below, $`w`$ is replaced by a convenient positive multiple. The $`\Delta`$ and $`L_1`$ values quoted are for that multiple; only $`L^*`$ is used.

**Three elementary facts** are used throughout:

- **(E1)** $`M \ge L^*`$. Indeed, if $`W(x) \neq 0`$, then $`\Delta \le |W(x)| \le L_1\lVert x\rVert`$.
- **(E2)** $`\lambda_1 = \min(M, \lVert v_0\rVert)`$. Indeed, a nonzero vector of $`\Lambda`$ either has $`W \neq 0`$, or it is a nonzero multiple of $`v_0`$.
- **(E3)** By (E1) and (E2), ratio $`\ge 1`$. Ratio $`= 1`$ as soon as $`M = L^*`$ or $`M \le \lVert v_0\rVert`$.

(E3) is the only route to "ratio $`= 1`$" used below. Theorem A′ (§5, published) adds the fact that case (ii) needs $`\lVert v_0\rVert \lt M \le L^* + \lVert v_0\rVert/2`$. Hence **$`\lVert v_0\rVert \ge 2L^*`$ forces ratio 1**.

## Proposition F1: family 1 with a prime as the prime-power member

**Proposition F1.** In family 1 ($`a = 1`$), suppose the member that is a prime power is a prime. That is, either $`b = q`$ in (1a) with $`c = r^\rho s^\sigma`$, or $`c = s`$ in (1b) with $`b = q^\beta r^\rho`$. Then ratio $`= 1`$.

**Proof.**

1. **Case (1a), $`\beta = 1`$.** We have $`c_q(b) = 1`$, $`c_r(c) = \rho\, r^{\rho-1}s^\sigma =: B_2`$ and $`c_s(c) = \sigma\, r^\rho s^{\sigma-1} =: B_3`$. So $`\mathrm{lin} = (1, -B_2, -B_3)`$ and $`w = (1, 0, 0)`$, since $`c_r(b) = c_s(b) = 0`$ and $`c_p(1) = 0`$.
   - $`\Lambda = \{(B_2x_2 + B_3x_3,\ x_2,\ x_3)\}`$ and $`W(x) = x_1`$.
2. **Case (1b), $`\sigma = 1`$.** We have $`\mathrm{lin} = (B_1, B_2, -1)`$, with $`B_1 = c_q(b)`$ and $`B_2 = c_r(b)`$, and $`w = (B_1, B_2, 0)`$.
   - On $`\Lambda`$, $`W(x) = \mathrm{lin}\cdot x + x_3 = x_3`$.
   - So, after reordering coordinates, both cases are the same lattice:
     $`\Lambda = \{(y, x, x') \in \mathbb{Z}^3 : y = Bx + B'x'\}`$ with $`W = y`$, where $`B, B' \ge 1`$.
3. **Compute $`\Delta`$, $`L_1`$, $`L^*`$ and $`v_0`$.**
   - Let $`g = \gcd(B, B')`$ and write $`B = g\beta_1`$, $`B' = g\beta_2`$, so $`\gcd(\beta_1, \beta_2) = 1`$.
   - $`W(\Lambda) = g\mathbb{Z}`$, so $`\Delta = g`$.
   - $`L_1 = \max\{y : y = Bx + B'x',\ |x|, |x'|, |y| \le 1\} = \min(1, B + B') = 1`$, so $`L^* = g`$.
   - $`\Lambda_0 = \{y = 0\}`$ is generated by $`v_0 = (0, \beta_2, -\beta_1)`$, with $`\lVert v_0\rVert = \max(\beta_1, \beta_2)`$. By coprimality, every $`(0, x, x')`$ with $`\beta_1x + \beta_2x' = 0`$ is an integer multiple of $`v_0`$.
4. **A point on the layer $`W = g`$.** By Bezout, reducing $`x`$ mod $`\beta_2`$, there is $`(x, x')`$ with $`\beta_1x + \beta_2x' = 1`$ and $`0 \le x \le \beta_2 - 1`$. The point $`(g, x, x') \in \Lambda`$ has $`W = g \neq 0`$.
   - **If $`\beta_2 = 1`$.** Then $`x = 0`$ and $`x' = 1`$. The point has norm $`\max(g, 0, 1) = g = L^*`$, so $`M = L^*`$ by (E1).
   - **If $`\beta_2 \ge 2`$.** $`x = 0`$ is impossible ($`\beta_2 \nmid 1`$), so $`1 \le x \le \beta_2 - 1`$, and
     $`|x'| = (\beta_1x - 1)/\beta_2 \le (\beta_1(\beta_2 - 1) - 1)/\beta_2 \lt \beta_1`$. Both $`|x|`$ and $`|x'|`$ are $`\lt \max(\beta_1, \beta_2) = \lVert v_0\rVert`$. So either the norm is $`\le g`$ (then $`M = L^*`$ by (E1)), or $`M \lt \lVert v_0\rVert`$.
5. In every case (E3) gives ratio $`= 1`$. ∎

**Consistency with the computations.** Family 1 up to $`c \le 10^7`$ has 130,554 triples. Of these, 468 triples with exponent 1 fall in case (ii), and every one of them has $`M = L^*`$ exactly (the "norm $`\le g`$" branch of step 4). The two triples with ratio $`\gt 1`$ that are known, $`1 + 64 = 65`$ and $`1 + 2047 = 2048`$, both have a prime-power member with exponent $`\ge 2`$ ($`2^6`$ and $`2^{11}`$), outside F1.

## Proposition F2: family 2 with at least two prime members

Family 2: $`a = p^\alpha`$, $`b = q^\beta`$, $`c = s^\gamma`$. Write:

- $`u = (u_p, u_q, u_s) = (\alpha/p,\ \beta/q,\ \gamma/s)`$;
- $`A_p = \alpha\, p^{\alpha-1} = a\,u_p`$, $`A_q = b\,u_q`$, $`A_s = c\,u_s`$ (positive integers);
- $`g_l = \gcd(A_p, A_q, A_s)`$;
- $`T = \mathrm{lcm}\big(\alpha/\gcd(\alpha,p),\ \beta/\gcd(\beta,q),\ \gamma/\gcd(\gamma,s)\big)`$.

### Closed forms

The closed forms are derived below; they were also checked by computer.

| Quantity | Value |
|---|---|
| $`\mathrm{lin}`$ (scaled) | $`(a u_p,\ b u_q,\ -c u_s)`$ |
| $`w`$ (scaled) | $`(-u_p,\ u_q,\ 0)`$ |
| $`v_0`$ | $`T\cdot(1/u_p, 1/u_q, 1/u_s)`$, so $`\lVert v_0\rVert = T\cdot\max_i(1/u_i)`$ |
| $`\Delta`$ | $`c\, u_p u_q u_s/(g_l T)`$ |
| $`L_1`$ | $`c\cdot m`$, with $`m = \min\big((u_p+u_q)/c,\ (u_p+u_s)/b,\ (u_q+u_s)/a\big)`$ |
| $`L^*`$ | $`u_p u_q u_s/(g_l T m)`$ |

**Derivations.**

1. **$`\mathrm{lin}`$ and $`w`$.** $`c_p(a) = a u_p`$, $`c_q(b) = b u_q`$, $`c_s(c) = c u_s`$, and all the other $`c_\cdot(\cdot)`$ vanish.
   - This gives $`\mathrm{lin} = (a u_p, b u_q, -c u_s)`$ and $`w = ab\cdot(-u_p, u_q, 0)`$.
   - The primitive integer form of $`\mathrm{lin}`$ is $`(A_p, A_q, -A_s)/g_l`$.
2. **$`v_0`$.** $`\Lambda_0`$ is cut out by $`u_p x_p = u_q x_q`$ and $`\mathrm{lin}\cdot x = 0`$. Using $`a + b = c`$, its direction is $`(1/u_p, 1/u_q, 1/u_s) = (p/\alpha, q/\beta, s/\gamma)`$.
   - The smallest integer multiple is $`T\cdot(p/\alpha, q/\beta, s/\gamma)`$.
   - This multiple is primitive. A common prime factor $`r`$ of all three entries cannot divide every $`T/(e_i/\gcd(e_i, P_i))`$, by the definition of lcm. So $`r`$ must come from some $`P_i/\gcd(e_i, P_i)`$, say $`r = p \nmid \alpha`$.
   - But then $`v_p(\alpha/\gcd(\alpha, p)) = 0`$, and $`p`$ dividing the other two entries forces $`v_p(T) \ge 1`$. So $`p \mid T/(\alpha/\gcd(\alpha, p))`$ after all, a contradiction.
3. **$`\Delta`$, general identity.** Take $`\mathrm{lin}`$ primitive and integral, and $`w`$ with $`w\cdot v_0 = 0`$. Write $`\mathrm{lin} \times w = k\cdot v_0`$. Then $`\Delta = |k|`$.
   - Proof: take a basis $`\{v_0, y\}`$ of $`\Lambda`$. Then $`v_0 \times y = \pm\mathrm{lin}`$ (the primitive normal of a primitive 2-dimensional sublattice).
   - Also $`(v_0 \times y) \times w = y\,(v_0\cdot w) - v_0\,(y\cdot w) = -W(y)\cdot v_0`$.
   - So $`W(y) = \mp k`$, and $`W(\Lambda) = W(y)\mathbb{Z}`$.
4. **$`\Delta`$ for family 2.** With $`\mathrm{lin} = (A_p, A_q, -A_s)/g_l`$ and $`w = (-u_p, u_q, 0)`$, a direct computation using $`a + b = c`$ gives
   ```math
   \mathrm{lin} \times w = (c/g_l)\cdot u_p u_q u_s\cdot(1/u_p, 1/u_q, 1/u_s).
   ```
   By step 3, $`\Delta = c\, u_p u_q u_s/(g_l T)`$.
5. **$`L_1`$.** LP duality gives $`L_1 = \min_t \lVert w - t\cdot\mathrm{lin}\rVert_1`$. The function is convex and piecewise linear, so the minimum is at a breakpoint, $`t \in \{0, -1/a, 1/b\}`$. The three values are $`u_p + u_q`$, $`c(u_q + u_s)/a`$ and $`c(u_p + u_s)/b`$, so $`L_1 = c\cdot m`$.

All five closed forms, and the criterion below, were compared with direct lattice computation on 157,422 family-2 triples up to $`c \le 10^6`$. There were 0 mismatches.

### Criterion

**Criterion.**

```math
\lVert v_0\rVert \ge 2L^* \iff T^2\cdot g_l\cdot m\cdot \max_i(1/u_i) \ge 2\, u_p u_q u_s .
```

This follows directly from the table.

### Claim F2

**Claim F2.** If at least two of $`a, b, c`$ are primes (exponent 1), then $`\lVert v_0\rVert \ge 2L^*`$, so the triple is in case (i) and has ratio 1.

**Proof.**

1. **Setup.** Let $`i, j`$ be the two prime members and $`k`$ the third, with exponent $`e = e_k \ge 1`$ and $`P = P_k`$.
   - Then $`u_i = 1/P_i`$, $`u_j = 1/P_j`$, $`A_i = A_j = 1`$, so $`g_l = 1`$.
   - $`T = e/\gcd(e, P)`$ and $`u_k = e/P`$.
   - $`m`$ is a minimum over three terms, one for each member $`y`$: $`(\Sigma u - u_y)/N_y`$, where $`N_y`$ is that member. It is enough to show
     ```math
     T^2\cdot\max(1/u)\cdot\frac{\Sigma u - u_y}{N_y} \ge \frac{2e}{P_i P_j P}
     ```
     for each $`y`$.
2. **The term $`y = i`$ ($`N_i = P_i`$).** The inequality becomes $`T^2\cdot\max(1/u)\cdot(P + e\cdot P_j) \ge 2e`$. It holds, since $`\max(1/u) \ge P_i \ge 2`$, $`T \ge 1`$ and $`P_j \ge 2`$. The case $`y = j`$ is the same.
3. **The term $`y = k`$ ($`N_k = P^e`$).** The inequality becomes $`T^2\cdot\max(1/u)\cdot(P_i + P_j) \ge 2e\cdot P^{e-1}`$.
   - Each member of $`a + b = c`$ is at most the sum of the other two, so $`P^e \le P_i + P_j`$.
   - **If $`P \nmid e`$.** Then $`T = e`$. Use $`\max(1/u) \ge 1/u_k = P/e`$: the left side is at least $`e^2(P/e)P^e = e\cdot P^{e+1} \ge 2e\cdot P^{e-1}`$.
   - **If $`P \mid e`$.** Then $`T = e/P`$ and $`e \ge P \ge 2`$. Use $`\max(1/u) \ge \max(P_i, P_j) \ge (P_i+P_j)/2`$: the left side is at least $`(e/P)^2\cdot P^{2e}/2`$. This is $`\ge 2e\cdot P^{e-1}`$ exactly when $`e\cdot P^{e-1} \ge 4`$, which holds because $`e \ge 2`$ and $`P \ge 2`$.
4. All three terms satisfy the inequality, so the minimum does as well. ∎

**Remark (shorter proof; this is the one machine-checked in `F2.lean`).** If two members are primes, their coefficients $`A_i`$ are $`1`$, and the plane contains an integer point of sup-norm 1 with $`W \neq 0`$:

- $`(1, -1, 0)`$ if $`a, b`$ are prime ($`W = -(p + q)`$);
- $`(1, 0, 1)`$ if $`a, c`$ are prime ($`W = -q^\beta`$);
- $`(0, 1, 1)`$ if $`b, c`$ are prime ($`W = p^\alpha`$).

So $`M = 1`$, and since every nonzero integer vector has norm $`\ge 1`$, $`M \le \lambda_1`$ and ratio $`= 1`$ by (E3). The criterion proof above is stronger than ratio 1 needs (it also places these triples in case (i) with room to spare). `solve_fast` gives $`M = 1`$ on $`3+5=8`$, $`2+7=9`$, $`7+2=9`$, $`4+3=7`$, $`16+3=19`$, $`9+2=11`$, and $`M = 3`$ on $`2+25=27`$ (one prime member, outside F2).

**Consistency with the computations.**

- Up to $`c \le 10^6`$: 156,344 family-2 triples have at least two prime members, and none fails the criterion. The only family-2 triple up to $`10^6`$ with $`\lVert v_0\rVert \lt 2L^*`$ is $`2 + 25 = 27`$, which is still case (i).
- Up to $`10^7`$: 1,306,186 family-2 triples, 0 in case (ii). This matches the published count.

## What F1 and F2 do and do not give

This section concerns Open Question 1 (V1 theory note, §8).

Combining F1, F2 and Theorem S (ratio $`\lt 3/2`$, machine-checked for all $`\omega = 3`$ triples as of 2026-12-01; see `LEAN_STATUS.md`), a ratio $`\gt 1`$ can only come from one of two places:

- (a) family 1 where the prime-power member has exponent $`\ge 2`$;
- (b) family 2 with at most one prime member.

This narrows Open Question 1 for $`\omega = 3`$, but it does **not** settle whether $`\sup \text{ratio} \lt 3/2`$ is attained or approached, or whether the ratio tends to 1. **No gap theorem is claimed.** Numerically, the largest value stays $`1.163352`$ ($`1 + 2047 = 2048`$) over all the searches in `COMPUTATIONS.md`.

> *Update (2026-12-02):* see the update at the top of this file; the gap theorem is now proved and machine-checked (`R106.F6Done.gap13`).

## Dependencies

| Result | Uses | Status |
|---|---|---|
| (E1), (E2), (E3) | definitions only | elementary; (E1)+(E2) **Lean-checked** for every plane (`Exact.lower_half`) |
| "$`\lVert v_0\rVert \ge 2L^*`$ ⇒ case (i)" | Theorem A′ (R10.6 §5) | published; Lean-checked in lattice form (`GeomThree.theoremA'_lattice`, follow-up, clean axioms) |
| F1 | (E1)–(E3), Bezout | written proof; **Lean-checked** (`F1.ratio_one`, `F1_family1a_pasten`, `F1_family1b_pasten`; standard axioms only); equality `Exact.F1_exact_1a/1b` |
| F2 closed forms | cross-product identity, LP duality (§3.1, weak direction Lean-checked) | written derivation, numerically confirmed |
| F2 claim | closed forms, Theorem A′ | written proof (criterion route) not Lean-checked; the conclusion is **Lean-checked** by the shorter route of the Remark (`F2.lean`, equality `Exact.F2_exact`) |
