# Follow-up note: Proposition F4, the exact supremum of the ratio over family 1

**Status: new, unpublished. A written reduction by an AI (not read by a mathematician) plus an
exhaustive exact computation over the finite set the reduction leaves. The analytic input,
Proposition F3.6, is machine-checked in Lean (`F3b.lean`, stated in the raw exponent data,
standard axioms only). The reduction (§2) and the computation (§3) are NOT machine-checked.**
Follow-up 2026-12 (V2), 2026-12-01/02. The Zenodo package is unchanged. Notation as in
`F3_family1_reduction.md`.

## 1. Statement

**Proposition F4.** For every family-1 triple (`1 + b = c`, `ω(bc) = 3`),

  **ratio ≤ 819/704 = 1.16335…**, with equality **only** for `1 + 2047 = 2048`.

Together with `Record.lean` (ratio of `1 + 2047 = 2048` is exactly `819/704`, machine-checked),
the supremum of the ratio over family 1 is `819/704`, and it is attained.

The only other family-1 triple with ratio > 1 in the finite set of §2 is `1 + 64 = 65`
(ratio `14/13`). F4 does **not** assert that these are the only ratio > 1 triples in family 1;
it controls only ratios `≥ 819/704`.

## 2. Reduction to a finite set

Put `δ = 115/704` and `ρ = (1 − δ)/δ = 589/115`. Suppose ratio `≥ 1 + δ`.

**Step 1 (F3.6).** `ratio ≤ 1 + b₁b₂ / max(A′, B·m, B·g′)` (Lean: `F3b_family1a/1b`). Hence

- **(A)** `δ·A′ ≤ b₁b₂`;
- **(bal)** `δ·B·m ≤ b₁b₂ = m·min(b₁, b₂)`, i.e. `δ(m + min) ≤ min`, i.e. **`m ≤ ρ·min(b₁, b₂)`**.

**Step 2 (arithmetic of the data).** With `h = gcd(e₁r₂, e₂r₁)`:

- `g = r₁^{e₁−1} r₂^{e₂−1} h`, `b₁ = e₁r₂/h`, `b₂ = e₂r₁/h`, so `b₁b₂ = e₁e₂r₁r₂/h²`;
- `d = gcd(e·p^{e−1}, g) ≤ e·h`.
  - For a prime `q ≠ p`, `v_q(d) ≤ v_q(e)`.
  - For `q = p`, `v_p(d) ≤ v_p(g) = v_p(h)`, because `p ∤ r₁r₂`.

Then (A) gives `δ·e·p^{e−1}/d ≤ e₁e₂r₁r₂/h²`, so

  **(A′)** `p^{e−1} ≤ e₁e₂r₁r₂ / (δ·h)`.

**Step 3a (`p` odd).**

- `N = p^e ± 1` is even. Label `r₁ = 2` and `r₂ = r`, an odd prime.
- Then `b₁ = e₁r/h` and `b₂ = 2e₂/h`. By (bal), `e₁r ≤ 2ρe₂`, so `r ≤ 2ρe₂/e₁`.
- Putting this into (A′) gives `p^{e−1} ≤ 2e₁e₂r/δ ≤ (4ρ/δ)·e₂²`.
- Since `r ≥ 3` and `N ≤ p^e + 1`, we have `e₂ ≤ ⌊log₃(p^e + 1)⌋`, so

  `p^{e−1} ≤ C·⌊log₃(p^e + 1)⌋²`, with `C = 4ρ/δ = 125.4…`.

**Why this region is finite.**

- `f(x) = x^{e−1}/log₃(x^e + 1)²` satisfies
  `f′/f ≥ ((e−1) − 2e/ln(x^e + 1))/x`.
  So `f` is increasing once `ln(x^e + 1) > 2e/(e−1)`. That holds for `x ≥ 8` when `e = 2`, and for `x ≥ 3` when `e ≥ 3`.
- So for each `e`, the condition fails for every `p` beyond the first failure at some `p ≥ 8`.
- Once the condition fails at `p = 3` (for `e ≥ 3`), it fails for all `p`, and for all larger `e`, because `3^{e−1}` gains a factor 3 per step while `(e+1)²` gains less.

The region is: `e = 2`, `p ≤ 45263`; `e = 3`, `p ≤ 139`; `e = 4`, `p ≤ 23`; `e = 5`, `p ≤ 7`; `e = 6`, `p ≤ 5`; `e = 7, 8, 9`, `p = 3`. That is 4,744 pairs `(p, e)`.

**Step 3b (`p = 2`).** `N` is odd, so `r₁, r₂ ≥ 3`.

- **Shape `e₁ = e₂ = 1`.**
  - Here `h = g = d = 1` and `A′ = e·2^{e−1}`.
  - (A) gives `δ·e·2^{e−1} ≤ r₁r₂ = N ≤ 2^e + 1`.
  - So `e ≤ (2/δ)(1 + 2^{−e}) < 12.25`, i.e. `e ≤ 12`.
- **Other shapes.**
  - `2^{e−1} ≥ (N − 1)/2`, so (A′) gives `N − 1 ≤ 2e₁e₂r₁r₂/δ`, i.e.
    `r₁^{e₁−1} r₂^{e₂−1} ≤ 2e₁e₂/δ + 1/9`.
    - This bounds `(e₁, e₂)`, since `3^{e₁+e₂−2}` must stay below the right side.
    - It bounds any prime whose exponent is ≥ 2.
  - The remaining prime has exponent 1. (bal) then bounds it: `e₂r₁ ≤ ρe₁r₂` and `e₁r₂ ≤ ρe₂r₁`.
  - Enumerating every allowed `(e₁, e₂, r₁, r₂)` gives 150 rows, with `N ≤ 28037`, hence `e ≤ 14`.

So a family-1 triple with ratio `≥ 819/704` has prime-power member `p^e` in this explicit finite set.

## 3. Exhaustive computation

- **Script and run.** `precode/frontier/theory/adversarial/fam1_sup.py`; output in `precode/runs/frontier/ratio_sweep/run2/fam1_sup.txt`; run time 43 s.
- **What it covers.**
  - Every `p^e` of §2, plus every `2^e` up to `e = 20` as a margin.
  - Both `p^e + 1` and `p^e − 1`.
  - Every family-1 triple arising this way.
- **How each triple is evaluated.** Twice and exactly:
  - by the F3 formula (`fam1red.reduced`);
  - by the independent lattice solver `r3sweep.solve_fast`, which was validated against three independent sources in the first report.

| Quantity | Value |
|---|---|
| family-1 triples evaluated | 608 |
| disagreements between the two solvers | **0** |
| triples with ratio > 1 | `1 + 2047 = 2048` (`819/704`), `1 + 64 = 65` (`14/13`) |
| triples with ratio ≥ 819/704 | `1 + 2047 = 2048` only |

The same conclusion is consistent with every earlier sweep: `fam1pp`, `fam1red`, and the three
`fam1s` S-unit searches, the largest of which reaches `N ≤ 10^100` with primes ≤ 100.

## 4. Consequence for the ω = 3 constant

Combining these results:

- F4 (family 1, this note);
- F2 (family 2 with at least two prime members, ratio exactly 1; Lean);
- `Record.lean` (lower bound; Lean);
- the classification (`Classify.lean`: every ω = 3 coprime triple is in family 1a, 1b or 2).

The best constant `c₃` in Theorem S for ω = 3 satisfies
`819/704 ≤ c₃ ≤ max(819/704, sup over family 2, class (b))`.

So **`c₃ = 819/704` follows as soon as family 2, class (b) (at most one prime member) has
ratio ≤ 819/704**. That class is not settled. The `fam2b` sweep (complete for `c ≤ 10^16`) found
ratio 1 for all of its 24,142,729 triples.

## 5. Dependencies

| Step | Uses | Status |
|---|---|---|
| Step 1 | F3.6 | Lean (`F3b.lean`) |
| Step 2 | `g`, `b_i`, `d` in terms of the exponents (F3 table) | elementary, written |
| Step 3a/3b | parity, (bal), (A′), monotonicity of `f` | written; the enumeration bounds are re-derived in `fam1_sup.py` |
| §3 | finite computation, two independent exact solvers | computational |

## 6. Literature

The argument uses only F3.6 and elementary arithmetic. It needs no S-unit or Baker-type
finiteness: the condition `ratio ≥ 819/704` is strong enough on its own to bound everything.
Whether the weaker condition `ratio > 1` has only finitely many solutions remains open (F3 §5), and
it would need such tools.
