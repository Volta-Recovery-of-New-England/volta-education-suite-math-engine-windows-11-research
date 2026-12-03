# Theorem A″ and the family-2 class-(b) reduction

**Status.** This follow-up note proves Theorem A″ and shows that family 2 class (b) has ratio $`\lt 819/704`$ (so, together with F4, $`c_3 = 819/704`$). It is new and unpublished. It was written by an AI, and no mathematician has read it yet. An independent AI audit is in [§6](#6-audit).

- **Theorem A″ ([§1](#1-theorem-a-general-plane-lattices)).** Machine-checked in Lean: `APrime2.theoremA''_lattice`, standard axioms only, no `sorry`.
- **Family-2 closed forms (`F1_F2_ratio_one.md`).** **Machine-checked (follow-up, `ClosedF2.lean`, `Prim.lean`, `Attain.lean`).**
  - Machine-checked: $`L_1`$ exactly; every $`W`$-value is a multiple of $`\Delta_{cf}`$; $`v_0 \in \Lambda \cap \ker W`$; generation of $`\Lambda \cap \ker W`$ from coprimality; and the step from the closed-form A″ inequality to the sharp bound (`classB_of_red`).
  - Primitivity of $`v_0`$ (`v0_primitive`) and attainment of $`\Delta_{cf}`$ (`delta_attained`), which were written and computer-checked on 20,088 class-(b) triples ([§4](#4-exhaustive-evaluation)), are now machine-checked too: `closedF2Facts_holds`.
  - This note's §2–§4 now need only establish `F5Ineq` (the closed-form A″ inequality) for class (b). That is exactly Lean's remaining hypothesis `ClassBIneq` (`c3_eq_ineq`), or the case-(ii)-only `ClassBIneqII` (`c3_eq_ineq_ii`); strict form `ClassBIneqIIS` (`c3_unique_ineq`).
- **Bridge, ratio bound, window (N1/N2) ([§1](#1-theorem-a-general-plane-lattices)–[§2](#2-necessary-conditions-in-family-2)).** Machine-checked in Lean: `ClassB.lean` (`bridge_caseii`, `ratio_le_of_A2`, `necessary_of_ratio`), standard axioms only.
- **Class-(b) finite reduction ([§3](#3-class-b-reduction-to-an-explicit-finite-set)).** Written; independently audited (`F5_AUDIT.md`: no S1; S2 items fixed in this version).
- **Evaluation of the finite set ([§4](#4-exhaustive-evaluation)).** Exhaustive exact computation.

Follow-up 2026-12 (V2), 2026-12-01/02. The Zenodo package is unchanged.

> **Update (2026-12-02, final stage).** The remaining hypothesis named above (`ClassBIneqIIS`), and with it $`c_3 = 819/704`$ and its unique extremizer $`1 + 2047 = 2048`$, are now machine-checked unconditionally in Lean (`R106.F5Done.c3_full`, `R106.F5Done.not_strict_2048`; standard axioms only); see `LEAN_STATUS.md`. The Lean case proofs follow the case split of §3 but use their own bounds and boxes ("Where the Lean proofs differ from F5 §3" in `LEAN_STATUS.md`); the Lean result covers the conclusion, not the written text of §3. The text of this file records the status when it was written.

## Contents

- [Notation](#notation)
- [1. Theorem A″ (general plane lattices)](#1-theorem-a-general-plane-lattices)
- [2. Necessary conditions in family 2](#2-necessary-conditions-in-family-2)
- [3. Class (b): reduction to an explicit finite set](#3-class-b-reduction-to-an-explicit-finite-set)
- [4. Exhaustive evaluation](#4-exhaustive-evaluation)
- [5. Conclusion](#5-conclusion)
- [6. Audit](#6-audit)
- [7. Literature](#7-literature)

## Notation

A reminder of the symbols used below. They are defined in `F1_F2_ratio_one.md` (setting and notation, as in R10.6 §5) and in §1–§2 of this note.

- $`a + b = c`$ is a coprime triple whose product has exactly three prime factors ($`\omega = 3`$); $`\lVert\cdot\rVert`$ (also written $`\lVert\cdot\rVert_\infty`$) is the sup norm.
- $`\Lambda`$ is the lattice in the plane $`\mathrm{lin}\cdot x = 0`$, $`W = w\cdot x`$ is the Wronskian, $`\Delta`$ is the least positive value of $`W`$ on $`\Lambda`$, $`L_1`$ is the maximum of $`W`$ on the unit section, and $`L^* = \Delta/L_1`$.
- $`v_0`$ generates $`\Lambda \cap \ker W`$, and $`\lambda_1`$ is the length of a shortest nonzero vector of $`\Lambda`$.
- $`\sigma_1 \ge \sigma_2`$ are the largest and second-largest $`\lvert v_{0,i}\rvert`$.
- **The two definitions of $`M`$ (audit S3-1).** In §1 below, $`M = \min\{\lVert x\rVert_\infty : x \in \Lambda,\ W(x) = \Delta\}`$. The ratio in `F1_F2_ratio_one.md` uses $`M' = \min\{\lVert x\rVert_\infty : W(x) \neq 0\}`$. How the two relate is stated in §1.
- The **ratio** is $`M / \max(L^*, \lambda_1)`$ (computed with the $`W(x) \neq 0`$ minimum, as in `F1_F2_ratio_one.md`).
- **Case (ii)** means $`\lVert v_0\rVert_\infty \lt \lVert x\rVert_\infty`$ for every $`x \in \Lambda`$ with $`W(x) \neq 0`$ (§1); case (i) is the complementary case.
- **(E1), (E2), (E3)** are the three elementary facts of `F1_F2_ratio_one.md`: (E1) $`M \ge L^*`$; (E2) $`\lambda_1 = \min(M, \lVert v_0\rVert)`$; (E3) ratio $`\ge 1`$, with ratio $`= 1`$ as soon as $`M = L^*`$ or $`M \le \lVert v_0\rVert`$.
- **F2, F4**: the other follow-up notes (F2 in `F1_F2_ratio_one.md`; F4 for family 1). **Theorem S**, **Theorem A′**: the published R10.6 results.
- The family-2 quantities $`R_i, S, T, g, K, K_b, \mathrm{term}_y`$ and the constants $`\delta, \gamma, \tau`$ are defined at the start of [§2](#2-necessary-conditions-in-family-2).

## 1. Theorem A″ (general plane lattices)

### Setting

As in Theorem A′ (`GeomThree.theoremA'_lattice`):

- $`\Lambda \subset \mathbb{R}^3`$ is a lattice in a plane $`\mathrm{lin}\cdot x = 0`$, and $`W = w\cdot x`$;
- $`\Delta`$ is the least positive value of $`W`$ on $`\Lambda`$, and $`L_1 = \max\{W(z) : \mathrm{lin}\cdot z = 0,\ \lVert z\rVert_\infty \le 1\}`$;
- $`L^* = \Delta/L_1`$;
- $`v_0`$ generates $`\Lambda \cap \ker W`$;
- $`M = \min\{\lVert x\rVert_\infty : x \in \Lambda,\ W(x) = \Delta\}`$.

(The ratio in `F1_F2_ratio_one.md` uses $`M' = \min\{\lVert x\rVert_\infty : W(x) \neq 0\}`$. Since $`M' \le M`$, every upper bound proved here for $`M`$ also holds for $`M'`$; and in case (ii) the two coincide by the bridge below.)

### Statement

**Theorem A″.** Suppose we are in case (ii), meaning $`\lVert v_0\rVert_\infty \lt \lVert x\rVert_\infty`$ for every $`x \in \Lambda`$ with $`W(x) \neq 0`$. Suppose also that $`\lvert v_{0,i}\rvert \le \sigma_2`$ for every coordinate $`i`$ except one, $`i_1`$. Then

```math
M \le L^* + \frac{\lVert v_0\rVert\,\sigma_2}{\lVert v_0\rVert + \sigma_2}.
```

Taking $`\sigma_2`$ to be the second-largest $`\lvert v_{0,i}\rvert`$, the bound improves A′ ($`M \le L^* + \lVert v_0\rVert/2`$) whenever $`\sigma_2 \lt \lVert v_0\rVert`$.

### Proof


1. **The two candidate points.** Let $`b`$ lie on the line $`\{W = \Delta\}`$ in the plane, with $`\lVert b\rVert = L^*`$. Every point $`x \in \Lambda`$ with $`W(x) = \Delta`$ has the form $`b + \tau v_0`$, and these points are spaced by 1 in $`\tau`$. So there are consecutive such points with parameters $`\tau_L \in (-1, 0]`$ and $`\tau_R = \tau_L + 1 \in (0, 1]`$.
2. **One coordinate at a time.** For a coordinate $`i`$ with $`b_i\cdot\tau v_i \le 0`$, we have
   ```math
   \lvert b_i + \tau v_i\rvert \le \max(\lvert b_i\rvert, \lvert\tau v_i\rvert) \le \max(L^*, \lVert v_0\rVert).
   ```
3. **Using case (ii).** Each candidate point has $`W \neq 0`$, so its norm exceeds $`\lVert v_0\rVert`$. Hence its norm is either at most $`L^*`$ (and then $`M = L^*`$), or it is attained at a coordinate with $`b_i\cdot\tau v_i \gt 0`$, where it is at most $`L^* + \lvert\tau\rvert\lvert v_i\rvert`$.
4. **The two points use different coordinates.** For the right point ($`\tau \gt 0`$) that coordinate has $`b_i v_i \gt 0`$. For the left point ($`\tau \lt 0`$) it has $`b_{i'} v_{i'} \lt 0`$. So $`i \neq i'`$, and at least one of $`\lvert v_i\rvert`$, $`\lvert v_{i'}\rvert`$ is at most $`\sigma_2`$.
5. **Conclusion.** Then
   ```math
   M - L^* \le \min\big(\tau_R\cdot A,\ (1 - \tau_R)\cdot B\big), \qquad \{A, B\} \subset \{\lVert v_0\rVert, \sigma_2\}, \quad \min(A, B) \le \sigma_2.
   ```
   Since $`\min(d\cdot A, (1-d)\cdot B) \le AB/(A+B)`$, this is at most $`\lVert v_0\rVert\sigma_2/(\lVert v_0\rVert+\sigma_2)`$. ∎

### Lean

`R106/APrime2.lean`, stated in the lattice form of `theoremA'_lattice` (`AXIOMS_A2.txt`: `propext`, `Classical.choice`, `Quot.sound`).

### Bridge (Lean, `ClassB.bridge_caseii`)

The Lean hypothesis asks $`\lVert v_0\rVert \lt \lVert x\rVert`$ for **every** $`x \in \Lambda`$ with $`W(x) \neq 0`$. This follows from $`\lVert v_0\rVert \lt M`$ and A′:

- A′ gives $`\lVert v_0\rVert \lt 2L^*`$;
- points with $`W = \pm\Delta`$ have norm $`\ge M \gt \lVert v_0\rVert`$;
- points with $`\lvert W\rvert \ge 2\Delta`$ have norm $`\ge 2L^*`$ by (E1).

### Tests

- **Random planes (exact brute-force $`M`$).** 4,500 trials (two runs), 171 of them case (ii), 0 violations. The ratio $`(M - L^*)/(\sigma_1\sigma_2/(\sigma_1+\sigma_2))`$ reaches exactly 1, so the bound is sharp.
  - V2 check, 2026-12-02: the printed maximum `1.0000` was a rounded `Fraction`. An explicit exact witness is $`\mathrm{lin} = (-1, 1, 3)`$, $`w = (-6, 6, -3)`$.
  - On the plane $`y = x - 3z`$, $`W = -21z`$, so $`\Delta = 21`$; $`v_0 = (1, 1, 0)`$, $`\lVert v_0\rVert = 1`$.
  - Points with $`z = \pm 1`$ are $`(x, x \mp 3, \pm 1)`$, minimum norm $`M = 2`$ (at $`(1, -2, 1)`$); $`L_1 = 14`$, $`L^* = 3/2`$.
  - $`\sigma_1 = \sigma_2 = 1`$, so the A″ bound is $`3/2 + 1/2 = 2 = M`$, with $`\lVert v_0\rVert = 1 \lt M`$ (case (ii)). Equality holds.
- **All $`\omega = 3`$ triples with $`c \le 3000`$.** 57 case-(ii) triples, 0 violations.

### Consequence

Write $`c = \sigma_2/(\sigma_1+\sigma_2) \le 1/2`$ and $`t = \lVert v_0\rVert/L^*`$. In case (ii), $`\lambda_1 = \lVert v_0\rVert`$ and $`\max(L^*, \lambda_1) \ge`$ both, so

```math
\text{ratio} \le \min\Big(\frac{1}{t} + c,\ 1 + c\,t\Big).
```

Case (i) has ratio 1 (E3). So $`\max(1, \min(1/t + c, 1 + ct))`$ is an upper bound on the ratio in every case (Lean: `ClassB.ratio_le_of_A2`, and `necessary_of_ratio` for the window below).

## 2. Necessary conditions in family 2

This section derives necessary conditions for ratio $`\ge 819/704`$ in family 2.

### Constants

Put

```math
\delta = \frac{115}{704}, \qquad \gamma = \frac{\delta}{1-\delta} = \frac{115}{589}, \qquad \tau = \frac{1}{1/2 + \delta} = \frac{704}{467}.
```

### Family-2 data

Members are $`N_i = P_i^{e_i}`$. Write:

- $`R_i = P_i/e_i`$ and $`S = \sum R_i`$;
- $`T = \mathrm{lcm}(e_i/\gcd(e_i, P_i))`$;
- $`g = \gcd(e_i P_i^{e_i-1})`$, and $`K = T^2 g`$.

The closed forms of `F1_F2_ratio_one.md` give:

- $`v_0 = T\cdot(R_i)`$, so $`c = R_{(2)}/(R_{(1)} + R_{(2)})`$;
- $`t = \min_y \mathrm{term}_y`$, with $`\mathrm{term}_y = K\cdot R_{\max}\cdot R_y\cdot(S - R_y)/N_y`$.

### What ratio ≥ 1 + δ forces

By §1, we need case (ii), $`1/t + c \ge 1 + \delta`$ and $`1 + ct \ge 1 + \delta`$, that is,

```math
\frac{\delta}{c} \le t \le \frac{1}{1 + \delta - c}.
```

This window is non-empty only if $`c \ge \delta`$. Since $`c \le 1/2`$:

- **(N1)** $`R_{(2)} \ge \gamma\cdot R_{(1)}`$;
- **(N2−)** $`\mathrm{term}_y \ge t \ge 2\delta`$ for every member $`y`$;
- **(N2+)** $`\mathrm{term}_y \le \tau`$ for some member $`y`$.

### Bounds on K

- $`T`$ divides $`\mathrm{lcm}(k, e, f)`$ and is a multiple of $`k/\gcd(k, 2)`$.
- $`g`$ divides $`\mathrm{lcm}(e_i, e_j)`$ for every pair: for each prime $`r`$, $`v_r(g) \le \max(v_r(e_i), v_r(e_j))`$.
- $`g = 1`$ if some exponent is 1, since that member's $`A`$-value is 1.

So

```math
1 \le K \le K_b = \mathrm{lcm}(k,e,f)^2\cdot\gcd\big(\mathrm{lcm}(k,e),\ \mathrm{lcm}(k,f),\ \mathrm{lcm}(e,f)\big),
```

with the gcd factor replaced by 1 if some exponent is 1.

## 3. Class (b): reduction to an explicit finite set

### Class (b) and notation

**Class (b).** By F2 (Lean), ratio 1 holds when two members are prime, so class (b) is what remains. Parity forces one member to be a power of 2, so the members are $`\{2^k, p^e, s^f\}`$ with $`p \neq s`$ odd primes, and at most one exponent equals 1.

**Notation.** Write $`R_1 = 2/k`$, $`R_p = p/e`$ and $`R_s = s/f`$.

**General fact.** One member is the sum of the other two, so the largest member is less than twice the middle one.

### B1: k ≥ 2, s prime (f = 1), e ≥ 2

Here $`k \ge 2`$, $`s`$ is prime ($`f = 1`$) and $`e \ge 2`$. Then $`g = 1`$, and $`T \ge 2`$ if $`e = 2`$.

#### B1-A (Case A: R_p ≤ 1)

Case $`R_p \le 1`$.

1. The top $`R`$ is $`s`$, and $`R_{(2)} \le 1`$. So (N1) gives $`s \le 1/\gamma`$, that is, $`s \in \{3, 5\}`$.
2. (N2−) at $`2^k`$ gives $`2^k \le 30\cdot\mathrm{lcm}(k,e)^2/(k\delta)`$.
3. (N2−) at $`p^e`$, with $`p \le e`$, gives $`3^e \le p^e \le 15\cdot\mathrm{lcm}(k,e)^2/\delta`$.
4. So $`k \le 19`$. **Enumerate** $`s \in \{3, 5\}`$ and $`k \le 19`$; the third member is then determined.

#### B1-B (Case B: R_p > 1)

Case $`R_p \gt 1`$.

1. The top two $`R`$'s are $`s`$ and $`R_p`$, so (N1) gives $`\gamma \le s/R_p \le 1/\gamma`$.
2. Hence $`s \le p/(e\gamma) \lt p^e`$, and so $`s = \lvert 2^k - p^e\rvert`$.
3. $`\mathrm{term}_s = K\cdot R_{\max}\cdot(S - s) \ge 3\cdot R_p \gt \tau`$, so (N2+) holds at $`2^k`$ or at $`p^e`$.

##### B1-B, subcase e ≥ 3

1. $`\lvert p^e - 2^k\rvert \le p/(e\gamma)`$. Since $`e\gamma\cdot 3^{e-1} \gt 1`$, this pins $`p`$ to an interval of one or two integers around $`2^{k/e}`$.
2. (N2−) at $`2^k`$, using $`R_{\max} \le R_p/\gamma`$ and $`s + R_p \le R_p(1+\gamma)/\gamma`$, gives
   ```math
   2^k \le \frac{K\cdot R_p^2\cdot(1+\gamma)}{k\gamma^2\delta}.
   ```
3. The pinning gives $`p^e \le 2^k/(1 - 1/(e\gamma 3^{e-1})) \le 1.23\cdot 2^k \le 2\cdot 2^k`$ (this is from the pinning, not from the general fact), and this gives $`2^k \le (k(1+\gamma)/(\gamma^2\delta))^3\cdot 4`$, so $`k \le 40`$.

##### B1-B, subcase e = 2

1. $`\mathrm{term}_{p^2} \ge 4\cdot(p/2)(p/2)\cdot s/p^2 = s \ge 3 \gt \tau`$. So (N2+) holds at $`2^k`$.
2. Using $`T^2 \ge k^2/4`$, $`R_{\max} \ge p/2`$ and $`2^k \le p^2 + s`$, we get $`\mathrm{term}_{2^k} \ge k/8`$.
3. So $`k \le 8\tau \lt 12.1`$, and then $`p^2 \le 2^{12} + p/(2\gamma)`$, so $`p \le 65`$.

### B2: k = 1 (the member 2), e, f ≥ 2

Here $`k = 1`$ (the member $`2`$) and $`e, f \ge 2`$. Then $`\lvert p^e - s^f\rvert = 2`$ and $`g = 1`$. Label the primes so that $`R_p \ge R_s`$.

#### B2, R_p < 2

- $`R_{\max} = 2`$, so (N2−) gives $`p^e, s^f \le 8K/\delta \le 8\cdot\mathrm{lcm}(e,f)^2/\delta`$.
- Also $`p \le 2e - 1`$, and the exponents are at most 12.

#### B2, R_p ≥ 2 > R_s

- (N1) gives $`R_p \le 2/\gamma`$.
- (N2−) at $`p^e`$ gives $`p^e \le K\cdot R_p^3/\delta`$.
- The exponents are at most 18.

#### B2, R_p ≥ R_s ≥ 2

1. **$`e \gt f`$ is impossible.** $`s \le fp/e`$ would give
   ```math
   p^e - 2 \le s^f \le (f/e)^f\cdot p^f \lt p^f.
   ```
2. **$`e = f`$ is impossible.** For odd $`e`$ (so $`e \ge 3`$), $`\lvert p^e - s^e\rvert = \lvert p - s\rvert\,(p^{e-1} + p^{e-2}s + \dots + s^{e-1}) \ge 2\cdot(p^2 + ps + s^2) \ge 2\cdot 49`$, since $`p, s`$ are distinct odd primes. For even $`e`$, odd squares are $`\equiv 1 \pmod 8`$, so $`p^e - s^e`$ is a nonzero multiple of 8.
3. **So $`e \lt f`$.** Then $`s \ge \gamma fp/e`$ together with $`s^f \le p^e + 2`$ gives
   ```math
   p^{f-e} \le \Big(\frac{e}{\gamma f}\Big)^f\cdot\Big(1 + \frac{2}{3^e}\Big).
   ```
4. If $`e \ge 4`$, (N2−) also gives $`p^{e-3} \le \mathrm{lcm}(e,f)^2/(\delta e^3)`$.
5. Result: 33 pairs $`(e, f)`$, with $`p \le 233`$.

### B3: k ≥ 2, e, f ≥ 2

Here $`k \ge 2`$ and $`e, f \ge 2`$.

#### B3, e = f

The only triple is $`9 + 16 = 25`$.

1. For odd $`e`$, $`p^e \pm s^e = (p \pm s)\cdot(\text{odd number} \gt 1)`$ is never a power of 2.
2. For even $`e`$, $`p^e + s^e \equiv 2 \pmod 4`$.
3. For even $`e`$, $`p^{e/2} \pm s^{e/2}`$ are both powers of 2 with gcd exactly 2 (both are even, and any odd common factor or a factor 4 would divide $`2p^{e/2}`$ and $`2s^{e/2}`$); so the smaller one, $`p^{e/2} - s^{e/2}`$, equals 2.
4. $`p^{e/2} - s^{e/2} = 2`$ forces $`e = 2`$. Then $`p - s = 2`$ and $`p + s = 2^{k-1}`$, so $`2^{k-2} \pm 1`$ are both prime, which forces $`k = 4`$.

Otherwise ($`e \neq f`$) label the primes so that $`R_p \ge R_s`$.

#### B3a: 2/k ≥ R_s

Case $`2/k \ge R_s`$.

- Every $`R`$ is at most $`r = 2/(k\gamma)`$.
- (N2−) at each member gives $`N_y \le K_b\cdot r^3/\delta`$. Also $`p \le e\cdot r`$ and $`s \le f\cdot r`$.
- All members are at most $`2.14\cdot 10^8`$.

#### B3b(i): 2/k < R_s, and 2^k is not the smallest member

Case $`2/k \lt R_s`$, and $`2^k`$ is not the smallest member.

1. $`\max(p^e, s^f) \lt 2^{k+1}`$.
2. (N2−) at $`2^k`$: $`2^k \le 2K_b\cdot R_p^2/(k\delta)`$. This gives:
   - $`p^{e-2} \lt 4K_b/(e^2 k\delta)`$ when $`e \ge 3`$;
   - $`s^{f-2} \lt 4K_b/(f^2\gamma^2 k\delta)`$ when $`f \ge 3`$;
   - $`R_p \ge \sqrt{2^k\cdot k\delta/(2K_b)}`$ and $`R_s \ge \gamma R_p`$.
3. Since $`K_b \le k^2 e^3 f^3`$ and $`e, f \lt (k+1)/\log_2 3`$, we get
   ```math
   2^{(k-2)/3} \le \frac{2k\cdot\big((k+1)/\log_2 3\big)^6}{9\delta\gamma^2},
   ```
   so $`k \le 159`$.
4. For each of the 522 feasible $`(k, e, f)`$, enumerate the prime with the shorter interval.

#### B3b(ii): 2^k is the smallest member

Case: $`2^k`$ is the smallest member.

1. Now $`p^e`$ and $`s^f`$ are the top two members, so they are within a factor 2, and $`R_s \in [\gamma R_p, R_p]`$.
2. As in B2, $`e \gt f`$ is impossible and $`e \lt f`$, with
   ```math
   p^{f-e} \lt 2\cdot\Big(\frac{e}{\gamma f}\Big)^f.
   ```
3. If $`e \ge 4`$, also $`p^{e-3} \le K_b/(\delta e^3)`$ with $`k \lt e\cdot\log_2 p`$.
4. Result: 183 pairs $`(e, f)`$, with $`p \le 2309`$.

### Exact caps

Each step's numerical cap is computed exactly by `classb_reduce.py`, with `Fraction` arithmetic and integer roots.

### Loop boxes (audit S2-1)

The script scans fixed boxes; each is justified by an explicit inequality of the form $`2^X \le \mathrm{poly}(X)`$, whose two sides cross once (the ratio $`2^X/X^d`$ increases for $`X \gt d/\ln 2`$). Exact thresholds (computed with `Fraction`, and confirmed to hold for 500 further values):

- **B1-A** (box $`k, e \lt 400`$). With $`X = \max(k, e)`$: $`2^X \le \max(2^k, 3^e) \le \max(30X^3/\delta, 15X^4/\delta)`$, false for $`X \ge 26`$. Actual: $`k \le 19`$, $`e \le 14`$.
- **B3a** (box $`k, e, f \lt 200`$). With $`X = \max(k, e, f)`$, $`K_b \le k^2 e^3 f^3`$ and $`r \le 1/\gamma`$: $`2^X \le N_b \le X^8/(\gamma^3\delta)`$, false for $`X \ge 57`$.
- **B2, $`R_s \ge 2`$** (box $`e \lt 60`$). $`f \gt e/\gamma`$ makes $`(e/(\gamma f))^f(1 + 2/9) \lt 3 \le p^{f-e}`$ impossible, so $`f \le e/\gamma`$; for $`e \ge 4`$, $`3^{e-3} \le \mathrm{lcm}(e,f)^2/(\delta e^3) \le e/(\gamma^2\delta)`$, false for $`e \ge 10`$. Actual: $`e \le 8`$.
- **B3b(ii)** (box $`e \lt 60`$, $`f \le 1.6e/\gamma + 2`$). $`p^{f-e} \ge 3`$ needs $`2(e/(\gamma f))^f \gt 3`$, which forces $`f \lt e/\gamma`$, inside the scanned range; for $`e \ge 4`$ the $`K_b`$ bound is polynomial in $`e`$ and $`\log p`$ (audit `caps.py`, re-scan with larger boxes gives the same set).

The audit re-ran every `first_fail` cap over $`k`$ or $`E`$ up to 3000: identical values (`kB = 40`, `Ecap = 12`, `Ecap2 = 18`, `kc = 159`, `pB2 = 65`).

## 4. Exhaustive evaluation

### Script and output

- Script: `precode/frontier/theory/classb/classb_reduce.py run`.
- Output: `precode/runs/frontier/classb/classb_reduce_run.txt`.

### What the enumeration does

1,294 jobs cover 245,100 cells, each a pair (prime $`q`$, $`k`$). For each cell:

- the third member $`x \in \{q^h \pm 2^k,\ 2^k - q^h\}`$ is tested for being an odd prime power, using FLINT's proven primality test;
- every class-(b) triple found is evaluated by the closed-form A″ bound **and** by the independent lattice solver `r3sweep.solve_fast`.

### Results

| Quantity | Value |
|---|---|
| class-(b) triples in the region | 4,373 (largest member $`1.68\cdot 10^{15}`$) |
| solved exactly | 4,373, none capped |
| case (ii) | **0** (none of the 4,373 is in case (ii)) |
| max of the A″ bound $`\max(1, \min(1/t + c, 1 + ct))`$, exact | **47/45 ≈ 1.0444** (at $`2 + 25 = 27`$) < 819/704 |
| ratio > 1 (solver) | **0** (every triple has ratio exactly 1) |
| closed forms ($`v_0`$ vector, $`L^*`$, $`t`$, $`c`$) vs solver, all cases (`verify_cf.py`) | 0 mismatches on the 4,373, and on all 15,715 class-(b) triples with $`c \le 10^9`$ |

**The solver is not load-bearing.** The A″ bound alone is below 819/704 on the whole region, so the conclusion needs only A″ (Lean), the closed forms (Lean, follow-up) and §3 (written). The solver `solve_fast` is a cross-check.

### Two runs

A first run used a narrower B1-B window $`[r-1, r+2]`$ (`classb_reduce_run_firstwindow.txt`, 4,388 triples); the current window is the safe general interval. The 4,373 are a subset of the 4,388, and the 15 extra triples have A″ bound 1.

### Adversarial self-test (`selftest.py`)

- **$`\delta' = 1/25`$.** The reduction is rerun with this smaller $`\delta'`$ (larger region, 619,487 triples). It enumerates every class-(b) triple with $`c \le 10^9`$ whose A″ bound is at least $`1 + \delta'`$. That set is $`\{2 + 25 = 27\}`$. Result: **PASS**. This is a **weak** test: the target set has one element (at the true $`\delta`$ no class-(b) triple with $`c \le 10^9`$ meets even the necessary conditions). The audit's synthetic superset test (`F5_AUDIT.md` §5) is stronger.
- **$`\delta' = 1/50`$.** The B1-B pinning lemma ($`e\gamma\cdot 3^{e-1} \gt 1`$) is false at this $`\delta'`$. The script then refuses to run (assertion) instead of returning a wrong region. This is the intended behaviour.

### Synthetic superset test (audit, partial)

Tuples $`(2^k, p^e, s^f)`$ *without* the relation $`a + b = c`$, filtered only by the inequalities B1-A, B3a, B3b(i), B3b(ii) actually use, with the true $`K`$: for $`k = 2..30`$, 63,747 tuples meet (N1), (N2−), (N2+), and **none** lies outside the job region. The test stopped at its time budget; $`k = 31..159`$ rests on the written argument and the re-derived caps. B1-B, B2 and B3 with $`e = f`$ use the relation itself, so they cannot be tested this way and were checked by hand only. **So the completeness of the region is a written argument, partially tested; it is not certified.**

### Independent second route for the region

The region's largest member is $`1.68\cdot 10^{15} \lt 10^{16}`$, and the separate `fam2b` sweep enumerates every class-(b) triple with $`c \le 10^{16}`$ (ratio 1 on all 24,142,729). This is a cross-check with a different enumeration, not a replacement for §3: `fam2b`'s ratios come from `solve_fast`, and its completeness (`kmax = bit_length(X)`) is a written argument.

### Code comments

The misleading `first_fail` docstring and the garbled `closed.bound` docstring (audit S3-4) were corrected (comment-only edits; no output changes).

### Consistency

This is consistent with the separate `fam2b` sweep: class (b) is complete for $`c \le 10^{16}`$, 24,142,729 triples, all with ratio 1.

## 5. Conclusion

**Theorem ($`c_3`$).** For $`\omega = 3`$, the best constant in Theorem S is **$`c_3 = 819/704`$**. It is attained only at $`1 + 2047 = 2048`$.

| Ingredient | Status |
|---|---|
| Classification (families 1a, 1b, 2) | Lean `Classify.lean` |
| Family 1: F4 | F3.6 in Lean + written reduction + exhaustive exact computation |
| Family 2, ≥ 2 prime members: F2 | Lean |
| Family 2, class (b): this note | A″, bridge, window and closed forms in Lean + §3 (written, audited) + §4 (exact computation): A″ bound ≤ 47/45 < 819/704 on the whole candidate region (solver: ratio = 1 there) |
| Lower bound: $`1 + 2047 = 2048`$ has ratio exactly 819/704 | Lean `Record.lean` |

The whole proof is **not** machine-checked. The written links are:

- the F4 reduction;
- the class-(b) reduction in §3.

The computational links are F4 §3 and §4 here.

> **Update (2026-12-02, final stage).** The theorem above ($`c_3 = 819/704`$, attained only at $`1 + 2047 = 2048`$) is now machine-checked unconditionally in Lean (`R106.F5Done.c3_full`, `R106.F5Done.not_strict_2048`); see `LEAN_STATUS.md`. The Lean proof of class (b) follows the case split of §3 but uses its own bounds and boxes, checked by the kernel. The paragraph above records the status when this file was written.

## 6. Audit

See `F5_AUDIT.md` (independent AI audit of §1–§4 and the script). Verdict: no S1. Its S2 items (unargued loop boxes; a vacuous "case-(ii) check") and S3 wording points are fixed above. The audit is by an AI, not a mathematician.

## 7. Literature

No Diophantine finiteness theorem is used. The lattice bound A″ makes ratio $`\ge 819/704`$ restrictive enough to bound everything elementarily.

The cases $`\lvert p^e - s^f\rvert = 2`$ and $`p^2 - s^3 = \pm 2`$ are Pillai/Mordell-type equations. They are **not** solved here. They are only bounded under the extra constraints (N1)/(N2). Whether A″ already appears in the literature on restricted successive minima is a question for a human literature check.
