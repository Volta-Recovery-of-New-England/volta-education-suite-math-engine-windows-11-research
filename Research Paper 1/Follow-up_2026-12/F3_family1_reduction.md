# Follow-up note: Proposition F3, an exact reduction of family 1

**Status: new, unpublished, a written proof by an AI, not read by a mathematician. Corollary F3.4
(with F3.3's upper bound, which it uses) is machine-checked in Lean (`lean/R106/R106/F3.lean`),
and so is the bound F3.6 (`lean/R106/R106/F3b.lean`, unconditional), both with standard axioms; with the lower half (`Exact.lean`) F3.4 is checked as the equality ratio = 1,
only; F3.1–F3.2, F3.5 and F3.7 are NOT machine-checked.** Every claim below is also asserted, triple by triple, by
`precode/frontier/theory/adversarial/fam1red.py`; the validation counts are in §6.
Follow-up 2026-12 (V2), 2026-12-01/02. The Zenodo package is unchanged.

Notation is that of `F1_F2_ratio_one.md` (Pasten's `lin`, `w`; `Λ`, `W`, `Δ`, `L₁`,
`L* = Δ/L₁`, `M`, `λ₁`, `v₀`, sup norm; facts E1–E3). F3 contains F1 as a special case
(§4, Corollary F3.4).

## 1. Setting

Family 1: `1 + b = c`, `ω(bc) = 3`. One of `b, c` is a prime power `P = p^e` (`e ≥ 1`), the
other is `N = r₁^{e₁} r₂^{e₂}`. Put

| Symbol | Definition |
|---|---|
| `A` | `c_p(P) = e·p^{e−1}` |
| `G_i` | `c_{r_i}(N) = e_i N / r_i` |
| `g` | `gcd(G₁, G₂)` |
| `b_i` | `G_i / g` (so `gcd(b₁, b₂) = 1`) |
| `B`, `m` | `b₁ + b₂`, `max(b₁, b₂)` |
| `d`, `A′`, `g′` | `gcd(A, g)`, `A/d`, `g/d` (so `gcd(A′, g′) = 1`) |
| `N(n)` | `min{ max(|x₁|, |x₂|) : b₁x₁ + b₂x₂ = n, x ∈ ℤ² }` |
| `K₀` | `⌈(A′ + (b₁ − 1)(b₂ − 1)) / B⌉` |
| `X` | `max(g′, m)` |

Explicitly `b₁ = e₁r₂/h`, `b₂ = e₂r₁/h` with `h = gcd(e₁r₂, e₂r₁)`, and
`g = r₁^{e₁−1} r₂^{e₂−1} h`.

## 2. Proposition F3 (exact reduction)

**(F3.1)** `Δ = A g′`, `L₁ = min(A, G₁ + G₂)`, hence **`L* = max(g′, A′/B)`**.

**(F3.2)** `Λ = {(g′t, x₁, x₂) : t ∈ ℤ, b₁x₁ + b₂x₂ = A′t}`, `v₀ = (0, b₂, −b₁)`, `‖v₀‖ = m`, and

  **`M = min_{t ≥ 1} max(g′t, N(A′t))`.**

**Proof.** (Coordinates ordered `(p, r₁, r₂)`; `c_q(1) = 0`.)

1. *(1a) `b = P`, `c = N`.* `lin = (A, −G₁, −G₂)`, `w = (c_·(b)) = (A, 0, 0)`, so `W(x) = A·y`
   with `y = x_p`.
   *(1b) `c = P`, `b = N`.* `lin = (−A, G₁, G₂)`, `w = (0, G₁, G₂)`; on `Λ`,
   `W(x) = lin·x + A·y = A·y`.
   In both cases `Λ = {(y, x₁, x₂) ∈ ℤ³ : A y = G₁x₁ + G₂x₂}` and `W = A y`.
2. Dividing by `d`: `A′y = g′(b₁x₁ + b₂x₂)`. As `gcd(A′, g′) = 1`, `g′ | y`; write `y = g′t`, then
   `b₁x₁ + b₂x₂ = A′t`. Conversely every such `(t, x)` gives a point. This is the description of `Λ`.
3. `W = A g′ t`, and `t = 1` is attained (`gcd(b₁, b₂) = 1`), so `W(Λ) = A g′ ℤ`, `Δ = A g′`.
4. `L₁ = max{A y : |y|, |x₁|, |x₂| ≤ 1, A y = G₁x₁ + G₂x₂} = min(A, G₁ + G₂)` (take `x₁ = x₂ = 1`
   and `y = min(1, (G₁+G₂)/A)`; neither bound can be exceeded). Then
   `L* = A g′ / min(A, G₁+G₂) = max(g′, A g′/(gB)) = max(g′, A′/B)`.
5. `Λ₀ = {t = 0}` = `{(0, x₁, x₂) : b₁x₁ + b₂x₂ = 0}` = `ℤ·(0, b₂, −b₁)` by coprimality.
6. `W(x) ≠ 0` iff `t ≠ 0`; `x ↦ −x` lets us take `t ≥ 1`; for fixed `t` the least norm is
   `max(g′t, N(A′t))`. ∎

## 3. The two-variable problem

**(F3.3) Lemma (semigroup form and bounds).** For `n ≥ 0`:

- `N(n) = min{K : BK − n = b₁i₁ + b₂i₂ for some integers 0 ≤ i₁, i₂ ≤ 2K}`;
- `⌈n/B⌉ ≤ N(n) ≤ max(⌈(m − 1)/2⌉, ⌈(n + (b₁−1)(b₂−1))/B⌉)`.

**Proof.** Substitute `x_j = K − i_j`: `|x_j| ≤ K` iff `0 ≤ i_j ≤ 2K`, and
`b₁x₁ + b₂x₂ = n` iff `b₁i₁ + b₂i₂ = BK − n`. The set of feasible `K` is upward closed, which
gives the first line. Lower bound: `n = b₁x₁ + b₂x₂ ≤ BK`.
Upper bound: say `b₁ ≥ b₂` (the other case is symmetric). Let `K` be at least both terms of the
max and put `x = BK − n ≥ (b₁−1)(b₂−1)`. Choose `i₂ ∈ [0, b₁−1]` with `b₂i₂ ≡ x (mod b₁)`
(`b₂` is invertible mod `b₁`). Then `x − b₂i₂ ≥ (b₁−1)(b₂−1) − b₂(b₁−1) = −(b₁−1) > −b₁` and is
divisible by `b₁`, hence `≥ 0`; put `i₁ = (x − b₂i₂)/b₁ ≥ 0`. Now `i₂ ≤ b₁ − 1 ≤ 2K` because
`K ≥ ⌈(m−1)/2⌉`, and `i₁ ≤ x/b₁ = (BK − n)/b₁ ≤ 2K` because `(b₂ − b₁)K ≤ 0 ≤ n`. ∎

(This is the elementary Frobenius bound for `⟨b₁, b₂⟩`; see §7 of the consolidated report:
standard material, cited not claimed.)

## 4. Consequences

**(F3.4) Corollary (ratio-1 criterion).** If `K₀ ≤ X = max(g′, m)`, the ratio is 1.

*Proof.* `M ≤ max(g′, N(A′)) ≤ max(g′, ⌈(m−1)/2⌉, K₀) ≤ X` by F3.2 (`t = 1`) and F3.3. If
`M ≤ m`, ratio 1 by E3. Otherwise `M ≤ g′ ≤ L*`, so `M = L*` by E1. ∎

*F1 is the case `e = 1`*: then `A = A′ = 1` and `1 + (b₁−1)(b₂−1) ≤ b₁b₂ ≤ Bm`, so `K₀ ≤ m`.
The criterion holds whenever `A′ ≤ BX − (b₁−1)(b₂−1)`; since `BX ≥ Bm = m² + b₁b₂` (taking
`m = b₁`), **ratio > 1 forces `A′ ≥ m² + B`.**

**(F3.5) Bound.** Always `ratio ≤ max(X, K₀) / max(X, A′/B)`.

*Proof.* If `M ≤ m` the ratio is 1 (and the right side is `≥ 1` since `K₀ ≥ A′/B`). Otherwise
`λ₁ = m` (E2), the denominator is `max(L*, m) = max(X, A′/B)`, and `M ≤ max(X, K₀)` as in F3.4. ∎

**(F3.6) Bound.** Always **`ratio ≤ 1 + b₁b₂ / max(A′, B·m, B·g′)`**. In particular
`ratio ≤ 1 + min(b₁, b₂)/B ≤ 3/2`, and in fact **ratio < 3/2 for every family-1 triple**.

*Proof.* If `K₀ ≤ X`, ratio 1. Otherwise by F3.5 `ratio ≤ K₀ / max(X, A′/B)`, and
`K₀ ≤ (A′ + (b₁−1)(b₂−1) + B − 1)/B = (A′ + b₁b₂)/B`; so
`ratio ≤ (A′ + b₁b₂)/max(BX, A′) ≤ 1 + b₁b₂/max(BX, A′)`. With `m = b₁`,
`b₁b₂/(Bm) = b₂/B = min(b₁,b₂)/B ≤ 1/2`, equality only for `b₁ = b₂ = 1`. In that case
`K₀ = ⌈A′/2⌉`, and either `A′ ≤ 2` (then `K₀ = 1 ≤ X`, ratio 1) or
`ratio ≤ 1 + 1/A′ ≤ 4/3`. ∎

This re-proves Theorem S for family 1 by a route independent of the published proof (and
of the Lean proof), with an explicit, usually much smaller, constant.

**(F3.7) Exact formula in the regime `A′ ≥ B·X`.** Let `k = (−A′·b₁⁻¹) mod B` (`b₁` is a unit
mod `B`) and `j* = min(b₁k, b₂(B − k))`. If `A′ ≥ B·max(g′, m)`, then `t = 1` is optimal and

  **`ratio = 1 + j*/A′`**, with `j* ≤ b₁b₂`.

*Proof.* Elements `b₁i₁ + b₂i₂` (`i ≥ 0`) are `≡ b₁(i₁ − i₂) (mod B)`, so those `≡ −A′` have
`i₁ − i₂ ≡ k`. For `i₁ − i₂ = k + sB`: `s ≥ 0` gives value `≥ b₁k` (at `s = 0, i₂ = 0`),
`s ≤ −1` gives `≥ b₂(B − k)` (at `s = −1, i₁ = 0`). So `j*` is the least element of the semigroup
in the class of `−A′`. Its indices are `≤ B − 1 < 2m ≤ 2A′/B ≤ 2K` for `K = (A′ + j*)/B`, so by
F3.3 `N(A′) = (A′ + j*)/B`. `j* ≤ b₁b₂` (if `k ≤ b₂`, `b₁k ≤ b₁b₂`; else `B − k < b₁`). Since
`A′ ≥ Bm ≥ b₁b₂ ≥ j*`, `N(A′) ≤ 2A′/B ≤ N(A′t)` for `t ≥ 2`, and `N(A′) ≥ A′/B ≥ g′`; hence
`M = N(A′)`. Finally `L* = A′/B ≥ m ≥ λ₁`, so `ratio = B·N(A′)/A′ = 1 + j*/A′`. ∎

**Check on the record triple.** `1 + 2047 = 2048`: `p^e = 2^{11}`, `2047 = 23·89`, `b = (89, 23)`,
`B = 112`, `A′ = 11264 ≥ B·m = 9968`, `k = 32`, `j* = min(89·32, 23·80) = 1840`,
ratio `= 1 + 1840/11264 = 819/704 = 1.163352…`, exactly the computed value. F3.6 gives `≤ 1.1817`.
`1 + 64 = 65` lies in the middle zone (`B·X − (b₁−1)(b₂−1) < A′ < B·X`): `b = (13, 5)`, `A′ = 192`,
`K₀ = 14`, and F3.5 gives `14/13`, which is the exact ratio.

## 5. What F3 does not settle

- **Supremum over family 1.** F3.6 gives `< 3/2`, and F3.4 says ratio > 1 needs
  `A′ ≥ m² + B`, i.e. `e·p^{e−1}/d ≥ (max(e₁r₂, e₂r₁)/h)² + B` with `r₁^{e₁}r₂^{e₂} = p^e ± 1`. This is
  a near-coincidence of S-unit type (the `N`-part must be built from small primes relative to
  `√(e p^{e−1})`). Whether it has finitely many solutions, and whether `819/704` is the supremum,
  is **open**. No finiteness argument is claimed here. *Update:* the supremum question is settled in `F4_family1_supremum.md` (sup = `819/704`, attained only at `2048`); finiteness of ratio > 1 is still open.
- **Family 2, class (b)** (at most one prime member) is not covered by F2 or F3; see the fam2b
  sweep in COMPUTATIONS.md.

## 6. Validation (`fam1red.py`; outputs in `precode/runs/frontier/ratio_sweep/run2/fam1red_*`)

Each family-1 triple is solved by the independent lattice solver `r3sweep.solve_fast`, and
F3.1/F3.2 (`M`, `L*`, `‖v₀‖`), the semigroup form, F3.3's bounds, F3.4, F3.5, F3.6 and F3.7 are all
**asserted on every triple** (F3.7 is asserted whenever its hypothesis holds; it is not used as a
filter). A synthetic mode checks F3.3–F3.7 on random reduced data `(b₁, b₂, A′, g′)` against a
brute-force `M`.

| Run | Coverage | Triples | Failures |
|---|---|---|---|
| `check 1e5` | all family-1 triples, `c ≤ 10^5` | 3,106 | 0 |
| `synth 2e4 60` | random `b_i ≤ 60` | 20,000 draws | 0 |
| `check 3e6`, `pp 1e14 2`, `pp 1e30 4`, `synth 2e6 400` | see COMPUTATIONS.md §4 | *final counts there* | |

## 7. Dependencies

| Step | Uses |
|---|---|
| F3.1, F3.2 | Pasten's `lin`, `w` for `a = 1`; `gcd(b₁,b₂) = gcd(A′,g′) = 1` |
| F3.3 | elementary (Frobenius-type bound) |
| F3.4 | F3.2, F3.3, E1–E3 |
| F3.5, F3.6 | F3.2, F3.3, E1, E2 |
| F3.7 | F3.2, F3.3, E2 |

None uses Theorem A′ or Theorem S.
