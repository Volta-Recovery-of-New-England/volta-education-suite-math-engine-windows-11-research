# Follow-up note: Theorem A″, and family 2 class (b) has ratio < 819/704 (so c₃ = 819/704)

**Status: new, unpublished. Written by an AI and not yet read by a mathematician. An independent
AI audit is in §6.**

| Part | Status |
|---|---|
| Theorem A″ (§1) | Machine-checked in Lean: `APrime2.theoremA''_lattice`, standard axioms only, no `sorry`. |
| Family-2 closed forms (`F1_F2_ratio_one.md`) | **Machine-checked (follow-up, `ClosedF2.lean`, `Prim.lean`, `Attain.lean`).**
<br>• Machine-checked: `L₁` exactly; every `W`-value is a multiple of `Δ_cf`; `v₀ ∈ Λ ∩ ker W`; generation of `Λ ∩ ker W` from coprimality; and the step from the closed-form A″ inequality to the sharp bound (`classB_of_red`).
<br>• Primitivity of `v₀` (`v0_primitive`) and attainment of `Δ_cf` (`delta_attained`), which were written and computer-checked on 20,088 class-(b) triples (§4), are now machine-checked too: `closedF2Facts_holds`.
<br>• This note's §2–§4 now need only establish `F5Ineq` (the closed-form A″ inequality) for class (b). That is exactly Lean's remaining hypothesis `ClassBIneq` (`c3_eq_ineq`), or the case-(ii)-only `ClassBIneqII` (`c3_eq_ineq_ii`); strict form `ClassBIneqIIS` (`c3_unique_ineq`). |
| Bridge, ratio bound, window (N1/N2) (§1–§2) | Machine-checked in Lean: `ClassB.lean` (`bridge_caseii`, `ratio_le_of_A2`, `necessary_of_ratio`), standard axioms only. |
| Class-(b) finite reduction (§3) | Written; independently audited (`F5_AUDIT.md`: no S1; S2 items fixed in this version). |
| Evaluation of the finite set (§4) | Exhaustive exact computation. |

Follow-up 2026-12 (V2), 2026-12-01/02. The Zenodo package is unchanged.

## 1. Theorem A″ (general plane lattices)

**Setting.** As in Theorem A′ (`GeomThree.theoremA'_lattice`):

- `Λ ⊂ ℝ³` is a lattice in a plane `lin·x = 0`, and `W = w·x`;
- `Δ` is the least positive value of `W` on `Λ`, and `L₁ = max{W(z) : lin·z = 0, ‖z‖∞ ≤ 1}`;
- `L* = Δ/L₁`;
- `v₀` generates `Λ ∩ ker W`;
- `M = min{‖x‖∞ : x ∈ Λ, W(x) = Δ}`.

(The ratio in `F1_F2_ratio_one.md` uses `M′ = min{‖x‖∞ : W(x) ≠ 0}`. Since `M′ ≤ M`, every upper
bound proved here for `M` also holds for `M′`; and in case (ii) the two coincide by the bridge below.)

**Theorem A″.** Suppose we are in case (ii), meaning `‖v₀‖∞ < ‖x‖∞` for every `x ∈ Λ` with
`W(x) ≠ 0`. Suppose also that `|v₀,ᵢ| ≤ σ₂` for every coordinate `i` except one, `i₁`. Then

  `M ≤ L* + ‖v₀‖·σ₂ / (‖v₀‖ + σ₂)`.

Taking `σ₂` to be the second-largest `|v₀,ᵢ|`, the bound improves A′ (`M ≤ L* + ‖v₀‖/2`) whenever
`σ₂ < ‖v₀‖`.

**Proof.**

1. **The two candidate points.** Let `b` lie on the line `{W = Δ}` in the plane, with
   `‖b‖ = L*`. Every point `x ∈ Λ` with `W(x) = Δ` has the form `b + τv₀`, and these points are
   spaced by 1 in `τ`. So there are consecutive such points with parameters `τ_L ∈ (−1, 0]` and
   `τ_R = τ_L + 1 ∈ (0, 1]`.
2. **One coordinate at a time.** For a coordinate `i` with `bᵢ·τvᵢ ≤ 0`, we have
   `|bᵢ + τvᵢ| ≤ max(|bᵢ|, |τvᵢ|) ≤ max(L*, ‖v₀‖)`.
3. **Using case (ii).** Each candidate point has `W ≠ 0`, so its norm exceeds `‖v₀‖`. Hence its
   norm is either at most `L*` (and then `M = L*`), or it is attained at a coordinate with
   `bᵢ·τvᵢ > 0`, where it is at most `L* + |τ||vᵢ|`.
4. **The two points use different coordinates.** For the right point (`τ > 0`) that coordinate
   has `bᵢvᵢ > 0`. For the left point (`τ < 0`) it has `bᵢ′vᵢ′ < 0`. So `i ≠ i′`, and at least
   one of `|vᵢ|`, `|vᵢ′|` is at most `σ₂`.
5. **Conclusion.** Then
   `M − L* ≤ min(τ_R·A, (1 − τ_R)·B)`, with `{A, B} ⊂ {‖v₀‖, σ₂}` and `min(A, B) ≤ σ₂`.
   Since `min(d·A, (1−d)·B) ≤ AB/(A+B)`, this is at most `‖v₀‖σ₂/(‖v₀‖+σ₂)`. ∎

**Lean.** `R106/APrime2.lean`, stated in the lattice form of `theoremA'_lattice`
(`AXIOMS_A2.txt`: `propext`, `Classical.choice`, `Quot.sound`).

**Bridge (Lean, `ClassB.bridge_caseii`).** The Lean hypothesis asks `‖v₀‖ < ‖x‖` for **every**
`x ∈ Λ` with `W(x) ≠ 0`. This follows from `‖v₀‖ < M` and A′: A′ gives `‖v₀‖ < 2L*`; points with
`W = ±Δ` have norm `≥ M > ‖v₀‖`; and points with `|W| ≥ 2Δ` have norm `≥ 2L*` by (E1).

**Tests.**

- **Random planes (exact brute-force M).** 4,500 trials (two runs), 171 of them case (ii), 0 violations. The
  ratio `(M − L*)/(σ₁σ₂/(σ₁+σ₂))` reaches exactly 1, so the bound is sharp (V2 check, 2026-12-02: the printed
  maximum `1.0000` was a rounded `Fraction`; an explicit exact witness is `lin = (−1, 1, 3)`,
  `w = (−6, 6, −3)`. On the plane `y = x − 3z`, `W = −21z`, so `Δ = 21`; `v₀ = (1, 1, 0)`, `‖v₀‖ = 1`;
  points with `z = ±1` are `(x, x ∓ 3, ±1)`, minimum norm `M = 2` (at `(1, −2, 1)`); `L₁ = 14`, `L* = 3/2`;
  `σ₁ = σ₂ = 1`, so the A″ bound is `3/2 + 1/2 = 2 = M`, with `‖v₀‖ = 1 < M` (case (ii)). Equality holds.)
- **All ω = 3 triples with `c ≤ 3000`.** 57 case-(ii) triples, 0 violations.

**Consequence.** Write `c = σ₂/(σ₁+σ₂) ≤ 1/2` and `t = ‖v₀‖/L*`. In case (ii),
`λ₁ = ‖v₀‖` and `max(L*, λ₁) ≥ both`, so

  **ratio ≤ min(1/t + c, 1 + c·t)**.

Case (i) has ratio 1 (E3). So `max(1, min(1/t + c, 1 + ct))` is an upper bound on the ratio in
every case (Lean: `ClassB.ratio_le_of_A2`, and `necessary_of_ratio` for the window below).

## 2. Necessary conditions for ratio ≥ 819/704 in family 2

Put `δ = 115/704`, `γ = δ/(1−δ) = 115/589` and `τ = 1/(1/2 + δ) = 704/467`.

**Family-2 data.** Members are `Nᵢ = Pᵢ^{eᵢ}`. Write:

- `Rᵢ = Pᵢ/eᵢ` and `S = ΣRᵢ`;
- `T = lcm(eᵢ/gcd(eᵢ, Pᵢ))`;
- `g = gcd(eᵢPᵢ^{eᵢ−1})`, and `K = T²g`.

The closed forms of `F1_F2_ratio_one.md` give:

- `v₀ = T·(Rᵢ)`, so `c = R₍₂₎/(R₍₁₎ + R₍₂₎)`;
- `t = min_y term_y`, with `term_y = K·R_max·R_y·(S − R_y)/N_y`.

**What ratio ≥ 1 + δ forces.** By §1, we need case (ii), `1/t + c ≥ 1 + δ` and `1 + ct ≥ 1 + δ`,
that is, `δ/c ≤ t ≤ 1/(1 + δ − c)`. This window is non-empty only if `c ≥ δ`. Since `c ≤ 1/2`:

- **(N1)** `R₍₂₎ ≥ γ·R₍₁₎`;
- **(N2−)** `term_y ≥ t ≥ 2δ` for every member `y`;
- **(N2+)** `term_y ≤ τ` for some member `y`.

**Bounds on `K`.**

- `T` divides `lcm(k, e, f)` and is a multiple of `k/gcd(k, 2)`.
- `g` divides `lcm(eᵢ, eⱼ)` for every pair: for each prime `r`, `v_r(g) ≤ max(v_r(eᵢ), v_r(eⱼ))`.
- `g = 1` if some exponent is 1, since that member's `A`-value is 1.

So `1 ≤ K ≤ K_b = lcm(k,e,f)²·gcd(lcm(k,e), lcm(k,f), lcm(e,f))`, with the gcd factor replaced by 1
if some exponent is 1.

## 3. Class (b): reduction to an explicit finite set

**Class (b).** By F2 (Lean), ratio 1 holds when two members are prime, so class (b) is what
remains. Parity forces one member to be a power of 2, so the members are `{2^k, p^e, s^f}` with
`p ≠ s` odd primes, and at most one exponent equals 1.

**Notation.** Write `R₁ = 2/k`, `R_p = p/e` and `R_s = s/f`.

**General fact.** One member is the sum of the other two, so the largest member is less than twice
the middle one.

**B1: `k ≥ 2`, and `s` is prime (`f = 1`), `e ≥ 2`.** Here `g = 1`, and `T ≥ 2` if `e = 2`.

- **Case A: `R_p ≤ 1`.**
  - The top `R` is `s`, and `R₍₂₎ ≤ 1`. So (N1) gives `s ≤ 1/γ`, that is, `s ∈ {3, 5}`.
  - (N2−) at `2^k` gives `2^k ≤ 30·lcm(k,e)²/(kδ)`.
  - (N2−) at `p^e`, with `p ≤ e`, gives `3^e ≤ p^e ≤ 15·lcm(k,e)²/δ`.
  - So `k ≤ 19`. **Enumerate** `s ∈ {3, 5}` and `k ≤ 19`; the third member is then determined.
- **Case B: `R_p > 1`.**
  - The top two `R`'s are `s` and `R_p`, so (N1) gives `γ ≤ s/R_p ≤ 1/γ`.
  - Hence `s ≤ p/(eγ) < p^e`, and so `s = |2^k − p^e|`.
  - `term_s = K·R_max·(S − s) ≥ 3·R_p > τ`, so (N2+) holds at `2^k` or at `p^e`.
  - **Subcase `e ≥ 3`.**
    - `|p^e − 2^k| ≤ p/(eγ)`. Since `eγ·3^{e−1} > 1`, this pins `p` to an interval of one or two
      integers around `2^{k/e}`.
    - (N2−) at `2^k`, using `R_max ≤ R_p/γ` and `s + R_p ≤ R_p(1+γ)/γ`, gives
      `2^k ≤ K·R_p²·(1+γ)/(kγ²δ)`.
    - The pinning gives `p^e ≤ 2^k/(1 − 1/(eγ3^{e−1})) ≤ 1.23·2^k ≤ 2·2^k` (this is from the
      pinning, not from the general fact), and this gives `2^k ≤ (k(1+γ)/(γ²δ))³·4`, so `k ≤ 40`.
  - **Subcase `e = 2`.**
    - `term_{p²} ≥ 4·(p/2)(p/2)·s/p² = s ≥ 3 > τ`. So (N2+) holds at `2^k`.
    - Using `T² ≥ k²/4`, `R_max ≥ p/2` and `2^k ≤ p² + s`, we get `term_{2^k} ≥ k/8`.
    - So `k ≤ 8τ < 12.1`, and then `p² ≤ 2^{12} + p/(2γ)`, so `p ≤ 65`.

**B2: `k = 1` (the member `2`), `e, f ≥ 2`.** Then `|p^e − s^f| = 2` and `g = 1`.
Label the primes so that `R_p ≥ R_s`.

- **`R_p < 2`.**
  - `R_max = 2`, so (N2−) gives `p^e, s^f ≤ 8K/δ ≤ 8·lcm(e,f)²/δ`.
  - Also `p ≤ 2e − 1`, and the exponents are at most 12.
- **`R_p ≥ 2 > R_s`.**
  - (N1) gives `R_p ≤ 2/γ`.
  - (N2−) at `p^e` gives `p^e ≤ K·R_p³/δ`.
  - The exponents are at most 18.
- **`R_p ≥ R_s ≥ 2`.**
  - **`e > f` is impossible.** `s ≤ fp/e` would give
    `p^e − 2 ≤ s^f ≤ (f/e)^f·p^f < p^f`.
  - **`e = f` is impossible.** For odd `e`, `|p^e − s^e| ≥ 2·9`. For even `e`, it is `≡ 0 (mod 8)`.
  - **So `e < f`.** Then `s ≥ γfp/e` together with `s^f ≤ p^e + 2` gives
    **`p^{f−e} ≤ (e/(γf))^f·(1 + 2/3^e)`**.
  - If `e ≥ 4`, (N2−) also gives `p^{e−3} ≤ lcm(e,f)²/(δe³)`.
  - Result: 33 pairs `(e, f)`, with `p ≤ 233`.

**B3: `k ≥ 2`, `e, f ≥ 2`.**

- **`e = f`.** The only triple is `9 + 16 = 25`.
  - For odd `e`, `p^e ± s^e = (p ± s)·(odd number > 1)` is never a power of 2.
  - For even `e`, `p^e + s^e ≡ 2 (mod 4)`.
  - For even `e`, `p^{e/2} ± s^{e/2}` are both powers of 2 with gcd exactly 2 (both are even, and
    any odd common factor or a factor 4 would divide `2p^{e/2}` and `2s^{e/2}`); so the smaller one,
    `p^{e/2} − s^{e/2}`, equals 2.
  - `p^{e/2} − s^{e/2} = 2` forces `e = 2`. Then `p − s = 2` and `p + s = 2^{k−1}`, so `2^{k−2} ± 1`
    are both prime, which forces `k = 4`.
- Otherwise label the primes so that `R_p ≥ R_s`.
- **B3a: `2/k ≥ R_s`.**
  - Every `R` is at most `r = 2/(kγ)`.
  - (N2−) at each member gives `N_y ≤ K_b·r³/δ`. Also `p ≤ e·r` and `s ≤ f·r`.
  - All members are at most `2.14·10^8`.
- **B3b(i): `2/k < R_s`, and `2^k` is not the smallest member.**
  - `max(p^e, s^f) < 2^{k+1}`.
  - (N2−) at `2^k`: `2^k ≤ 2K_b·R_p²/(kδ)`. This gives:
    - `p^{e−2} < 4K_b/(e²kδ)` when `e ≥ 3`;
    - `s^{f−2} < 4K_b/(f²γ²kδ)` when `f ≥ 3`;
    - `R_p ≥ √(2^k·kδ/(2K_b))` and `R_s ≥ γR_p`.
  - Since `K_b ≤ k²e³f³` and `e, f < (k+1)/log₂3`, we get
    `2^{(k−2)/3} ≤ 2k·((k+1)/log₂3)⁶/(9δγ²)`, so `k ≤ 159`.
  - For each of the 522 feasible `(k, e, f)`, enumerate the prime with the shorter interval.
- **B3b(ii): `2^k` is the smallest member.**
  - Now `p^e` and `s^f` are the top two members, so they are within a factor 2, and
    `R_s ∈ [γR_p, R_p]`.
  - As in B2, `e > f` is impossible and `e < f`, with **`p^{f−e} < 2·(e/(γf))^f`**.
  - If `e ≥ 4`, also `p^{e−3} ≤ K_b/(δe³)` with `k < e·log₂p`.
  - Result: 183 pairs `(e, f)`, with `p ≤ 2309`.

Each step's numerical cap is computed exactly by `classb_reduce.py`, with `Fraction` arithmetic and
integer roots.

**Loop boxes (audit S2-1).** The script scans fixed boxes; each is justified by an explicit
inequality of the form `2^X ≤ poly(X)`, whose two sides cross once (the ratio `2^X/X^d` increases
for `X > d/ln 2`). Exact thresholds (computed with `Fraction`, and confirmed to hold for 500 further
values):

- **B1-A** (box `k, e < 400`). With `X = max(k, e)`: `2^X ≤ max(2^k, 3^e) ≤ max(30X³/δ, 15X⁴/δ)`,
  false for `X ≥ 26`. Actual: `k ≤ 19`, `e ≤ 14`.
- **B3a** (box `k, e, f < 200`). With `X = max(k, e, f)`, `K_b ≤ k²e³f³` and `r ≤ 1/γ`:
  `2^X ≤ N_b ≤ X⁸/(γ³δ)`, false for `X ≥ 57`.
- **B2, `R_s ≥ 2`** (box `e < 60`). `f > e/γ` makes `(e/(γf))^f(1 + 2/9) < 3 ≤ p^{f−e}`
  impossible, so `f ≤ e/γ`; for `e ≥ 4`, `3^{e−3} ≤ lcm(e,f)²/(δe³) ≤ e/(γ²δ)`, false for `e ≥ 10`.
  Actual: `e ≤ 8`.
- **B3b(ii)** (box `e < 60`, `f ≤ 1.6e/γ + 2`). `p^{f−e} ≥ 3` needs `2(e/(γf))^f > 3`, which forces
  `f < e/γ`, inside the scanned range; for `e ≥ 4` the `K_b` bound is polynomial in `e` and `log p`
  (audit `caps.py`, re-scan with larger boxes gives the same set).

The audit re-ran every `first_fail` cap over `k` or `E` up to 3000: identical values
(`kB = 40`, `Ecap = 12`, `Ecap2 = 18`, `kc = 159`, `pB2 = 65`).

## 4. Exhaustive evaluation

**Script and output.**

- Script: `precode/frontier/theory/classb/classb_reduce.py run`.
- Output: `precode/runs/frontier/classb/classb_reduce_run.txt`.

**What the enumeration does.** 1,294 jobs cover 245,100 cells, each a pair (prime `q`, `k`). For
each cell:

- the third member `x ∈ {q^h ± 2^k, 2^k − q^h}` is tested for being an odd prime power, using
  FLINT's proven primality test;
- every class-(b) triple found is evaluated by the closed-form A″ bound **and** by the independent
  lattice solver `r3sweep.solve_fast`.

| Quantity | Value |
|---|---|
| class-(b) triples in the region | 4,373 (largest member `1.68·10^15`) |
| solved exactly | 4,373, none capped |
| case (ii) | **0** (none of the 4,373 is in case (ii)) |
| max of the A″ bound `max(1, min(1/t + c, 1 + ct))`, exact | **47/45 ≈ 1.0444** (at `2 + 25 = 27`) < 819/704 |
| ratio > 1 (solver) | **0** (every triple has ratio exactly 1) |
| closed forms (`v₀` vector, `L*`, `t`, `c`) vs solver, all cases (`verify_cf.py`) | 0 mismatches on the 4,373, and on all 15,715 class-(b) triples with `c ≤ 10^9` |

**The solver is not load-bearing.** The A″ bound alone is below 819/704 on the whole region, so
the conclusion needs only A″ (Lean), the closed forms (Lean, follow-up) and §3 (written). The solver
`solve_fast` is a cross-check.

**Two runs.** A first run used a narrower B1-B window `[r−1, r+2]`
(`classb_reduce_run_firstwindow.txt`, 4,388 triples); the current window is the safe general
interval. The 4,373 are a subset of the 4,388, and the 15 extra triples have A″ bound 1.

**Adversarial self-test (`selftest.py`).**

- **δ′ = 1/25.** The reduction is rerun with this smaller δ′ (larger region, 619,487 triples). It
  enumerates every class-(b) triple with `c ≤ 10^9` whose A″ bound is at least `1 + δ′`. That set is
  `{2 + 25 = 27}`. Result: **PASS**. This is a **weak** test: the target set has one element (at
  the true δ no class-(b) triple with `c ≤ 10^9` meets even the necessary conditions). The audit's
  synthetic superset test (`F5_AUDIT.md` §5) is stronger.

**Synthetic superset test (audit, partial).** Tuples `(2^k, p^e, s^f)` *without* the relation
`a + b = c`, filtered only by the inequalities B1-A, B3a, B3b(i), B3b(ii) actually use, with the true
`K`: for `k = 2..30`, 63,747 tuples meet (N1), (N2−), (N2+), and **none** lies outside the job
region. The test stopped at its time budget; `k = 31..159` rests on the written argument and the
re-derived caps. B1-B, B2 and B3 with `e = f` use the relation itself, so they cannot be tested this
way and were checked by hand only. **So the completeness of the region is a written argument,
partially tested; it is not certified.**

**Independent second route for the region.** The region's largest member is `1.68·10^15 < 10^16`,
and the separate `fam2b` sweep enumerates every class-(b) triple with `c ≤ 10^16` (ratio 1 on all
24,142,729). This is a cross-check with a different enumeration, not a replacement for §3: `fam2b`'s
ratios come from `solve_fast`, and its completeness (`kmax = bit_length(X)`) is a written argument.

**Code comments.** The misleading `first_fail` docstring and the garbled `closed.bound` docstring
(audit S3-4) were corrected (comment-only edits; no output changes).
- **δ′ = 1/50.** The B1-B pinning lemma (`eγ·3^{e−1} > 1`) is false at this δ′. The script then
  refuses to run (assertion) instead of returning a wrong region. This is the intended behaviour.

**Consistency.** This is consistent with the separate `fam2b` sweep: class (b) is complete for
`c ≤ 10^16`, 24,142,729 triples, all with ratio 1.

## 5. Conclusion

**Theorem (c₃).** For ω = 3, the best constant in Theorem S is **c₃ = 819/704**. It is attained
only at `1 + 2047 = 2048`.

| Ingredient | Status |
|---|---|
| Classification (families 1a, 1b, 2) | Lean `Classify.lean` |
| Family 1: F4 | F3.6 in Lean + written reduction + exhaustive exact computation |
| Family 2, ≥ 2 prime members: F2 | Lean |
| Family 2, class (b): this note | A″, bridge, window and closed forms in Lean + §3 (written, audited) + §4 (exact computation): A″ bound ≤ 47/45 < 819/704 on the whole candidate region (solver: ratio = 1 there) |
| Lower bound: `1 + 2047 = 2048` has ratio exactly 819/704 | Lean `Record.lean` |

The whole proof is **not** machine-checked. The written links are:

- the F4 reduction;
- the class-(b) reduction in §3.

The computational links are F4 §3 and §4 here.

## 6. Audit

See `F5_AUDIT.md` (independent AI audit of §1–§4 and the script). Verdict: no S1. Its S2 items
(unargued loop boxes; a vacuous "case-(ii) check") and S3 wording points are fixed above. The
audit is by an AI, not a mathematician.

## 7. Literature

No Diophantine finiteness theorem is used. The lattice bound A″ makes `ratio ≥ 819/704`
restrictive enough to bound everything elementarily.

The cases `|p^e − s^f| = 2` and `p² − s³ = ±2` are Pillai/Mordell-type equations. They are **not**
solved here. They are only bounded under the extra constraints (N1)/(N2). Whether A″ already
appears in the literature on restricted successive minima is a question for a human literature
check.
