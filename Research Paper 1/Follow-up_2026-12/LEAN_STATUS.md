# Lean status: follow-up 2026-12 (V2) (2026-12-01, updated 2026-12-02)

**This file supersedes `lean/R106/README.md`** wherever the two disagree. That README is the
version shipped with the Zenodo package. It is copied here unchanged, and its claims "80
theorems" and "Theorem A′ as a lattice statement … not formalised" are now out of date.

- **Toolchain.** Lean 4.36.0, Mathlib v4.36.0.
- **Build.** `lake build R106`, which completed with no errors.
- **Axiom audit.**
  - `lake env lean AxOmega3.lean` → `AXIOMS_followup.txt`
  - `AxGeom.lean`, `AxFam2.lean` → `AXIOMS_geom_fam.txt`
  - `Axioms.lean` → `AXIOMS.txt` (the published theorems)
- **Size.** 313 `theorem`/`lemma` declarations in `R106/*.lean` (at the time of this header; 702 as of V2).
- **Banned constructs.** `grep` finds 0 occurrences of `sorry`, `admit`, `native_decide` or
  `axiom`.
- **Axioms used.** Every audited theorem depends only on `[propext, Classical.choice,
  Quot.sound]`, the standard axioms of Lean/Mathlib.

## Principal result

**The Molossian Sharp Three-Prime Extremal and Gap Theorem.** For coprime positive integers `a + b = c` with exactly three primes dividing `abc`
(ω = 3), let ρ = `M / max(Δ/L₁, λ₁)` (Pasten derivation norms; any ordering of the three primes).
The theorem consists of four principal findings:

1. **Universal optimal bound: `819/704`.** Every such triple has ρ ≤ 819/704, and no smaller constant
   works (`c₃ = 819/704`).
2. **Unique global extremizer: `1 + 2047 = 2048`.** ρ = 819/704 holds only there (in either order of
   `a, b`); every other triple has ρ < 819/704.
3. **Optimal secondary bound: `14/13`.** Every triple other than `1 + 2047 = 2048` has ρ ≤ 14/13, and
   no smaller constant works.
4. **Unique secondary extremizer: `1 + 64 = 65`.** Apart from `2048`, ρ = 14/13 holds only there (in
   either order); every other triple has ρ < 14/13.

Status: machine-checked **unconditionally** in Lean 4 + Mathlib, standard axioms only (`propext`,
`Classical.choice`, `Quot.sound`). Parts 1–2: `R106.F5Done.c3_full`, `R106.F5Done.not_strict_2048`;
parts 3–4: `R106.F6Done.gap13`, with optimality of `14/13` stated as `R106.F6Attain.not_sharp_65_all` (every `c0 < 14/13` fails at `65`); failures at `65` and `2048` under every ordering:
`R106.F6Attain.not_strict_65_all`, `not_sharp_2048_all`, `not_strict_2048_all`. Written proofs: F4, F5
(parts 1–2) and F6 (parts 3–4). Not yet read by a mathematician. (Earlier sections of this material
refer to these results as `c₃ = 819/704`, Corollary F6.2 and Theorem F6.1.)

## Update 2026-12-02 (afternoon): F4 machine-checked

- **`Fam1Hyp` and `Fam1HypS` are now theorems** (files `Fam1Chk.lean`, `Fam1Red.lean`, commit `e716f9f`).
  `R106.Fam1Red.f4Red : F4Red` reduces every family-1 triple with F3.6 bound ≥ 819/704 to explicit
  finite boxes (cases A, B1, B2: gcd structure plus growth lemmas `growA`, `growB`). The boxes are
  then checked by the kernel (`decide +kernel`, no `native_decide`, no `ofReduceBool`). Primality
  is never tested: a candidate passes if it is F3.6-strict, in `F4List`, or has an explicit
  divisor below 50. Integer roots come from an untrusted bisection whose bracket is checked.
  The theorems `fam1Hyp : R106.Top.Fam1Hyp` and `fam1HypS : Fam1HypS` follow. Axioms:
  `AXIOMS_Fam1.txt` (standard three only).
- **The sharp constant and the unique extremizer now rest on exactly one hypothesis.**
  `R106.Fam1Red.c3_full_classBS (H : ClassBIneqIIS)` proves three things:
  - `SharpS (819/704)` for every ω = 3 triple;
  - optimality: every `c < 819/704` fails at some triple;
  - `StrictS (819/704)` for every triple other than `{a, b} = {1, 2047}`.

  `classBIneqII_of_IIS : ClassBIneqIIS → ClassBIneqII`. Also available: `c3_eq_classB`
  (from `ClassBIneqII`) and `c3_unique_classB` (from `ClassBIneqIIS`).
- **Unresolved obligation (explicit):** `ClassBIneqIIS` (`Unique.lean`), i.e.
  `F5IneqS (819/704)` for class-(b) triples in case (ii). On paper this is F5 §3 (written
  reduction) plus the GP certificate on 4,373 triples. It is **not** formalised. **The
  unconditional c₃ theorem is therefore still open in Lean.**

## Main new result (machine-checked)

**`R106.Omega3.theoremS_omega3'`** (file `Omega3.lean`). The hypotheses are:

- `a, b > 0`, `a + b = c`, `gcd(a, b) = 1`;
- `(abc).primeFactors.card = 3`;
- `P : Fin 3 → ℕ` is **any** injective enumeration of the three primes of `abc`.

Under these hypotheses `TheoremS (linP a b c P) (wP a b P)` holds, with:

- `linP_i = c_{P i}(a) + c_{P i}(b) − c_{P i}(c)`;
- `wP_i = a·c_{P i}(b) − b·c_{P i}(a)`;
- `c_p(n) = n·v_p(n)/p`, with `v_p = Nat.factorization`.

`TheoremS lin w` means: for all `z, u ∈ ℝ³` and all `L1, Δ, M, lam ∈ ℝ` such that

1. `lin·z = 0`, `‖z‖∞ ≤ 1`, `w·z = L1 > 0`;
2. `u ∈ Λ := {x ∈ ℤ³ : lin·x = 0}` and `w·u = Δ > 0`;
3. `M` is attained by some `x ∈ Λ` with `W x ≠ 0`, and is `≤ ‖x‖∞` for every such `x`;
4. `lam` is attained on `Λ ∖ {0}`, and is `≤ ‖y‖∞` for every `y ∈ Λ ∖ {0}`;

we have **`M < (3/2)·max(Δ/L1, lam)`**.

### How this relates to the paper's statement (read this before citing)

- **Δ and L₁.** The statement quantifies over **any** admissible `z` and `Δ`. The paper's
  `L₁` (the maximum of `W` on the section, attained at some `z*`) and `Δ` (the positive
  generator of `W(Λ)`) are particular instances. So the Lean theorem implies the paper's
  Theorem S. For other admissible choices, `Δ/L1 ≥ L*`, so it says no more there.
- **Non-vacuity: now proved in Lean for every triple** (`NonVacuity.theoremS_omega3_nonvacuous`).
  For every coprime `a + b = c` with `ω(abc) = 3`, every ordering `P` of the primes and both
  orders of `a, b`, there exist `z, u, L1, Δ, M, lam` meeting **all** hypotheses of
  `TheoremS (linP a b c P) (wP a b P)`. Pieces:
  - an explicit integer `u ∈ Λ` with `W u > 0` in each family: family 2
    `u = (−βq^(β−1), αp^(α−1), 0)`; family 1a `u = (ρr^(ρ−1)s^σ, βq^(β−1), 0)`; family 1b
    `u = (σs^(σ−1), 0, βq^(β−1)r^ρ)`;
  - `z = u/‖u‖∞`;
  - transfer to any ordering and to `a > b`, then `hyps_satisfiable` (minima exist).

  So `theoremS_omega3'` is never vacuous. (The earlier concrete `2 + 25 = 27` example is kept.)
- **Statement faithfulness.** Whether the Lean definitions (`cp`, `linP`, `wP`, `intPlane`,
  `supn`, `TheoremS`) say what the paper says still needs **a human reader**. The docstrings
  give the paper's wording. A Lean proof shows that the Lean statement is true, nothing more.

## What was formalised tonight

The hypotheses were removed step by step:

| File | Main declarations | Removes the hypothesis … |
|---|---|---|
| `GeomThree.lean` | `theoremA'_lattice`, `equality_two_max`, `kernel_line` | Theorem A′ was only checked in one-dimensional/ratio form; now it is a lattice statement. `equality_two_max` replaces Lemma E (only the coordinate consequence is needed, with no convexity argument). |
| `TheoremSFull.lean` | `intPlane`, `reduction`, `exists_min_supn` | Λ was abstract; now it is the actual integer plane. Minimisers exist. |
| `Family2.lean` | `hno_family2`, `theoremS_family2`, `theoremS_family2_min` | the equality configuration for family 2, on the actual lattice |
| `Family1.lean` | `hno_of_zero`, `theoremS_family1a`, `theoremS_family1b` | the same for family 1 |
| `Bridge.lean` | `cp`, `linP`, `wP`, `linP_family*`, `wP_family*`, `theoremS_family*_pasten` | The explicit `lin`/`w` vectors were inputs; now they are derived from Pasten's general formula. |
| `Classify.lean` | `classify` | "ω = 3 coprime ⇒ family 1a, 1b or 2" was used informally; now it is proved. This was point 1 of the earlier review's §2.11. |
| `Omega3.lean` | `theoremS_perm`, `theoremS_neg`, `theoremS_omega3`, `theoremS_omega3'`, `hyps_satisfiable` | The ordering of the primes and the normalisation `a < b` were fixed; now any ordering and either order of `a, b` is allowed. |
| `NonVacuity.lean` | `Witness`, `section_of_witness`, `witness_fam2/1a/1b`, `witness_omega3'`, `theoremS_omega3_nonvacuous` | **Follow-up, closes REFEREE_REPORT M3.** The hypotheses of `theoremS_omega3'` are satisfiable for every ω = 3 triple and ordering. Axioms: `AXIOMS_NV.txt` (standard three only). |
| `F1.lean` | `bezout_small`, `kernel_large`, `ratio_one`, `F1_family1a(_pasten)`, `F1_family1b(_pasten)` | **Proposition F1 (follow-up), machine-checked.** For `1 + q = r^ρ s^σ` (`q` prime) and `1 + q^β r^ρ = s` (`s` prime), with Pasten's `lin`/`w`: `M ≤ max(Δ/L1, lam)` for every admissible `z, u`. This is the upper half of "ratio = 1"; the lower half (E1, E2) holds only for the true `L₁`, `Δ` (for a non-optimal admissible `Δ/L1` it can fail) and is in `Exact.lean`, which gives the equality `F1_exact_1a/1b`. Axioms: `AXIOMS_F1.txt` (standard three only). |
| `Record.lean` | `linP_record`, `wP_record`, `basis_rep`, `W_mult`, `M_lower`, `lam_lower`, `L1_upper`, `ratio_record`, `no_better_constant` | **The record triple `1 + 2047 = 2048` (follow-up), machine-checked exactly.** Pasten's `lin = (89, 23, −11264)`, `w = (89, 23, 0)` (ordering `![23, 89, 2]`). Each of `Δ = 11264`, `L₁ = 112`, `M = 117`, `λ₁ = 89` is proved attained **and** optimal, so the ratio is exactly `819/704` (`ratio_record`), and `no_better_constant`: for every `c < 819/704` there is fully admissible data (with `L1` the true maximum and `Δ` the true generator) with `c·max(Δ/L1, lam) < M`. With `theoremS_omega3'`: `819/704 ≤ c₃ ≤ 3/2`. Axioms: `AXIOMS_Record.txt` (standard three only). |
| `F2.lean` | `one_le_supn`, `ratio_one_of_unit`, `F2_ab`, `F2_ac`, `F2_bc`, `F2_family2_pasten` | **Proposition F2 (follow-up), machine-checked.** For a family-2 triple `p^α + q^β = s^γ` with at least two exponents equal to 1, with Pasten's `lin`/`w` and for all reals `Δ, L1`: `M ≤ max(Δ/L1, lam)`, in fact `M ≤ 1 ≤ lam`. Proof by an explicit plane point of sup-norm 1 with `W ≠ 0` (shorter than the written criterion proof, which is not formalised). Ordering `![p, q, s]`, `a, b` in the given order. Lower half and equality: see `Exact.lean`. Axioms: `AXIOMS_F2.txt` (standard three only). |
| `F3.lean` | `small_sol_le`, `small_sol`, `coprime_div_gcd`, `ratio_one_crit`, `crit_of_A_one`, `F3_family1a`, `F3_family1b` | **Corollary F3.4 (follow-up), machine-checked.** For every family-1 triple `1 + q^β = r^ρ s^σ` or `1 + q^β r^ρ = s^σ` (any exponents), with Pasten's `lin`/`w`, **under the explicit arithmetic hypothesis `crit`** (`A′ + (b₁−1)(b₂−1) ≤ (b₁+b₂)·max(g′, m)`, decidable for each triple): `M ≤ max(Δ/L1, lam)`. `crit` is a hypothesis of the theorem, not an assumption about the world: it is the statement of F3.4 and fails for exactly the rare triples with ratio > 1 (e.g. `1 + 2047 = 2048`). `crit_of_A_one` shows it always holds when the prime-power member is prime, so F1 is recovered. Lower half and equality: see `Exact.lean`. Axioms: `AXIOMS_F3.txt` (standard three only). |
| `F3b.lean` | `ratio_bound`, `F3b_family1a`, `F3b_family1b` | **Proposition F3.6 (follow-up), machine-checked, unconditional.** For every family-1 triple (both orderings, any exponents), with Pasten's `lin`/`w` and no extra hypothesis: `M · Y ≤ (Y + b₁b₂) · max(Δ/L1, lam)`, where `Y = max(A′, (b₁+b₂)·m, (b₁+b₂)·g′)`, i.e. `M ≤ (1 + b₁b₂/Y)·max(Δ/L1, lam)`. The deduction `1 + b₁b₂/Y < 3/2` from `Y ≥ (b₁+b₂)·m` is a one-line paper step and is not itself formalised. Lower half and equality: see `Exact.lean`. Axioms: `AXIOMS_F3b.txt` (standard three only). |
| `Exact.lean` | `TrueL1`, `TrueDelta`, `lower_half`, `F1_exact_1a/1b`, `F2_exact`, `F3_exact_1a/1b` | **The lower half (E1)+(E2), for every plane, and "ratio = 1" as an equality (follow-up).** `lower_half`: if `L1` is the true maximum of `W` on the section and `Δ` divides every value of `W` on `Λ`, then `max(Δ/L1, lam) ≤ M`. Combined with the upper halves, with the true `Δ`, `L₁` (predicates `TrueL1`, `TrueDelta`): `M = max(Δ/L1, lam)` exactly for F1 (both forms), F2 (two prime members) and every family-1 triple satisfying `crit` (F3.4). Axioms: `AXIOMS_Exact.txt` (standard three only). |
| `APrime2.lean` | `theoremA''_lattice` | **Theorem A″ (follow-up).** In case (ii) (every lattice point with `W ≠ 0` has norm > `‖v₀‖`), if all coordinates of `v₀` but one are `≤ σ₂`, then some point with `W = Δ` has norm `≤ L* + ‖v₀‖σ₂/(‖v₀‖+σ₂)`. Sharpens A′. Axioms: `AXIOMS_A2.txt` (standard three only). |
| `ClassB.lean` | `bridge_caseii`, `ratio_le_of_A2`, `necessary_of_ratio` | **Consequences of A″ used for family 2 class (b) (follow-up).** Case (ii) in the `M`-sense plus A′ implies A″'s all-points hypothesis; in case (ii) `ratio ≤ min(1/t + c, 1 + ct)`; and `ratio ≥ 1+δ` forces `δ ≤ c`, `δ/c ≤ t ≤ 1/(1+δ−c)`. The class-(b) finite reduction is **not** formalised (the family-2 closed forms are now machine-checked, see the `ClosedF2`/`Prim`/`Attain` rows). Axioms: `AXIOMS_ClassB.txt` (standard three only). |
| `Top.lean` | `SharpS`, `TheoremS_iff`, `Fam1Hyp`, `ClassBHyp`, `c3_of_hyps`, `c3_lower`, `c3_attained`, `c3_eq` | **Top-level sharp-constant theorem (follow-up), CONDITIONAL.** `c3_eq H1 H2`: for every ω = 3 triple, every prime ordering and both orders of `a, b`, `M ≤ (819/704)·max(Δ/L1, lam)` for all admissible data, **and** for every `c < 819/704` some triple (`1+2047=2048`) violates it. It takes exactly two named hypotheses as arguments: `Fam1Hyp` (the bound for family-1 triples whose machine-checked F3.6 bound `1 + b₁b₂/Y` exceeds `819/704`; on paper this is F4: 608 exceptional triples, written reduction + exact computation) and `ClassBHyp` (the bound for family-2 triples in which at most one of the three exponents equals 1 (class (b)); on paper this is F5). Everything else (classification, F2, F3.6 → 819/704 when `Y` is large enough, prime permutations, swap of `a, b`) is discharged in Lean. `c3_lower` and `c3_attained` are unconditional. `SharpS` quantifies over admissible `z, Δ` exactly like `TheoremS` (`TheoremS_iff` checks they share hypotheses); it is equivalent to the true-value form by monotonicity (paper step). Axioms: `AXIOMS_Top.txt` (standard three only). **This is not an unconditional Lean proof of c₃ = 819/704.** The strongest form is now `c3_eq_ineq` (`Attain.lean`). It has the same conclusion, with `ClassBHyp` replaced by the arithmetic `ClassBIneq`. |
| `ClosedF2.lean` | `sharpS_of_A2data`, `L1F_upper`, `L1F_attained`, `W_mult`, `W_ge`, `gen_v0F`, `sharp_family2_core`, `sharp_family2_of_closed`, `ClosedF2Facts`, `F5Ineq`, `ClassBRed`, `classB_of_red`, `sharp_2_25_27`, `c3_eq_red` | **Family-2 closed forms and the geometry of class (b) (follow-up).** For every family-2 triple, with Pasten's `lin`, `w`, the following are proved:
<br>• `L₁ = min(bA_p + aA_q, cA_q + bA_s, cA_p + aA_s)` **exactly**: weak duality, plus an explicit attaining vertex.
<br>• Every `W`-value on the lattice is an integer multiple of `Δ_cf = A_pA_qA_s/(gT)`, by the cross-product identity.
<br>• `v₀ = T(p/α, q/β, s/γ)` lies in `Λ ∩ ker W`, and it generates `Λ ∩ ker W` if its coordinates are coprime.
<br>Then `sharp_family2_of_closed` gives `SharpS c0` from the closed-form A″ inequality `F5Ineq`. So `classB_of_red : ClassBRed → ClassBHyp`. The residual `ClassBRed` asks, for each class-(b) triple, for exactly three things:
<br>(i) `gcd(v₀) = 1`;
<br>(ii) some lattice point has `W = Δ_cf`;
<br>(iii) `F5Ineq (819/704)`, which is pure arithmetic in `p, q, s, α, β, γ`.
<br>Items (i) and (ii) were written proofs (`F1_F2_ratio_one.md`, steps 2–4), computer-checked on 20,088 class-(b) triples (`verify_cf`); **both are now machine-checked** (`Prim.lean`, `Attain.lean`). Item (iii) is the F5 reduction plus computation. `sharp_2_25_27` discharges every hypothesis for `2 + 5² = 3³`, a fully machine-checked class-(b) instance. `c3_eq_red H1 H2` is `c3_eq`, conditional on `Fam1Hyp` and `ClassBRed`. Axioms: `AXIOMS_ClosedF2.txt` (standard three only). **Items (i) and (ii) are now proved: see `Prim.lean` and `Attain.lean`.** |
| `Prim.lean` | `prim_one_index`, `prim_eq_of_not_dvd`, `v0_primitive`, `ClassBRed'`, `classBRed_of_red'`, `classB_of_red'`, `c3_eq_red'` | **Primitivity of `v₀` (follow-up).** `v0_primitive`: for distinct primes `p, q, s` and exponents `α, β, γ ≥ 1`, `gcd(T·p/α, T·q/β, T·s/γ) = 1`, where `T = lcm(e/gcd(e,P))`. It needs no sum relation, and the proof is by divisibility alone. This removes item (i) from `ClassBRed`. `ClassBRed'` keeps (ii) and (iii); `c3_eq_red'` is `c3_eq` conditional on `Fam1Hyp` and `ClassBRed'`. Both are superseded by `Attain.lean`. Axioms: `AXIOMS_PrimAttain.txt` (standard three only). |
| `Attain.lean` | `delta_attained_core`, `delta_attained_core'`, `delta_attained`, `closedF2Facts_holds`, `ClassBIneq`, `classBRed_of_ineq`, `classB_of_ineq`, `c3_eq_ineq`, `ClassBIneqII`, `classBIneqII_of_ineq`, `classBIneqII_of_noCaseII`, `classB_of_ineqII`, `c3_eq_ineq_ii` | **Attainment of `Δ_cf` (follow-up).** `delta_attained`: for every family-2 triple (distinct primes, exponents `≥ 1`, `p^α + q^β = s^γ`), some point of the integer plane of Pasten's `lin` has `W = Δ_cf = A_pA_qA_s/(gT)`. The point is explicit: `u = −(n × z)`, where `n = lin/g` and `z` is a Bézout vector for `v₀` (`z·v₀ = 1`, from `v0_primitive`). So `closedF2Facts_holds` proves `ClosedF2Facts` for **every** family-2 triple. The class-(b) residual is now only `ClassBIneq`: `F5Ineq (819/704)` for every class-(b) triple, which is pure arithmetic in `p, q, s, α, β, γ`. `c3_eq_ineq H1 H2`: `c3_eq` conditional on `Fam1Hyp` and `ClassBIneq`. **Case-(ii)-only refinement (2026-12-02, ~02:30):** `ClassBIneqII` asks for `F5Ineq (819/704)` only for class-(b) triples satisfying `CaseIIP` (every lattice point with `W ≠ 0` strictly longer than the closed-form `v₀`), the only case where Theorem A″ is used. `classBIneqII_of_ineq : ClassBIneq → ClassBIneqII`, so it is weaker (implied by `ClassBIneq`), and `c3_eq_ineq_ii (H1 : Fam1Hyp) (H2 : ClassBIneqII)` has the same conclusion as `c3_eq_ineq`. `classBIneqII_of_noCaseII` shows it would also follow from "case (ii) never occurs in class (b)" (observed on every swept triple, see COMPUTATIONS §4, but not proved). To do this, `sharpS_of_A2data`, `sharp_family2_core` and `sharp_family2_of_closed` (in `ClosedF2.lean`) were generalised to `_ii` versions; the old theorems are kept with unchanged statements as one-line corollaries. **`c3_eq_ineq_ii` is now the strongest conditional form of `c₃ = 819/704`.** On paper each hypothesis is a written finite reduction (F4, F5 §3) plus exact computation. The GP certificate (`COMPUTATIONS.md` §5) checks `F5Ineq (819/704)` exactly on all 4,373 triples of the F5 candidate set (maximum left/right ratio 47/45). The reduction to that set is not formalised. Axioms: `AXIOMS_PrimAttain.txt` (standard three only). |
| `Unique.lean` | `StrictS`, `inj3`, `boundS_lt_gen`, `F36Strict`, `of_F36Zs`, `Fam1HypS`, `ClassBHypS`, `strict_family2`, `strict_family1a`, `strict_family1b`, `c3_unique`, `F5IneqS`, `ClassBIneqIIS`, `strictS_of_sharpS`, `exists_const_lt`, `classBHypS_of_ineqIIS`, `c3_unique_ineq` | `R106.Unique.c3_unique` (file `Unique.lean`, 2026-12-02 ~02:45): CONDITIONAL uniqueness. Under the strict hypotheses `Fam1HypS` and `ClassBHypS`, every coprime `a + b = c` with exactly three primes dividing `abc`, other than `{a, b} = {1, 2047}`, satisfies the strict bound `M < (819/704)·max(Δ/L₁, λ₁)` for every prime ordering and all admissible `Δ, L₁`. `Fam1HypS`: the strict bound for family-1 triples whose F3.6 bound is not strictly below 819/704, with `1 + 2047 = 2048` excluded. `ClassBHypS`: the strict bound for class-(b) triples. Both are strict analogues of `Fam1Hyp`/`ClassBHyp`. On paper they follow from F6 (written, plus exact computation); in Lean they are hypotheses. Machine-checked: the classification, F2 (strict, since the ratio there is ≤ 1), and F3.6 with a strict numerical check. Together with `c3_attained` this says 819/704 is attained only at 2048, conditionally. `c3_unique_ineq (H1 : Fam1HypS) (H2 : ClassBIneqIIS)` (~02:50): the same conclusion with `ClassBHypS` replaced by `ClassBIneqIIS`, the strict closed-form A″ inequality `F5IneqS (819/704)` for class-(b) triples in case (ii) (`classBHypS_of_ineqIIS`; proof: a strict inequality leaves room for a constant `1 ≤ c′ < 819/704`, then `sharp_family2_of_closed_ii c′`; case (i) uses `c′ = 1`). So the class-(b) hypothesis is pure arithmetic, as for `c3_eq_ineq_ii`. The GP certificate (COMPUTATIONS §5) gives `F5Ineq` left/right ≤ 47/45 < 819/704 on all 4,373 F5 candidate triples, so `F5IneqS` holds there; the reduction to that set is written (F5 §3), not formalised. Axioms: `AXIOMS_Unique.txt` (standard three only). |

## Dependency graph (new part)

```
Dual.theoremA'_core ─┐
                     ├─ GeomThree.theoremA'_lattice ─┐
GeomThree.kernel_line┘  GeomThree.equality_two_max ──┤
                                                      ├─ TheoremSFull.reduction ─┬─ Family2.theoremS_family2 ─┐
ThreePrimes (Lemma R algebra, exhaustion, gaps) ──────┘                          │   (hno_family2)          │
                                                                                 └─ Family1.theoremS_family1a/b┤
                                                                                     (hno_of_zero)            │
Bridge.cp/linP/wP + linP_family*/wP_family* ─────────────────────────────────────────────────────────────────┤
Classify.classify ────────────────────────────────────────────────────────────────────────────────────────────┤
Omega3.theoremS_perm, theoremS_neg, exists_perm ──────────────────────────────────────────────────────────────┴─ Omega3.theoremS_omega3'
```

## Still not formalised

- **Geometry of numbers for r ≥ 4.** Minkowski's second theorem is not in Mathlib. Theorem
  B, Corollary B′, Lemma 1 and Lemma 2 are formalised only in their final algebra, as before.
- **Proposition Q's section-length formula.** Only the algebra is checked, as before.
- **Theorem A as a lattice statement** (the factor 2 of case (ii)) is not formalised separately.
  It is not needed, since A′ gives the stronger 3/2.
- **Proposition F2**: its conclusion is machine-checked (`F2.lean`); the written criterion `‖v₀‖ ≥ 2L*` is not. (The family-2 closed forms `Δ_cf`, `L1_cf`, `v₀` are now machine-checked: `ClosedF2.lean`, `Prim.lean`, `Attain.lean`.) **F1 is now machine-checked** (`F1.lean`), stated for the prime ordering `![q, r, s]`. **F3.4 (the ratio-1 criterion of Proposition F3) is machine-checked** (`F3.lean`) for any exponents, same ordering. **F3.6 (the explicit bound) is machine-checked** (`F3b.lean`), unconditionally. F3.1–F3.2 (the exact formula for `M`), F3.5 and F3.7 (the middle-zone bound and the closed form) are written proofs only.
- **Any statement for ω(abc) ≥ 4.**

## Definitions audit (follow-up, 2026-12-01)

I checked each Lean definition that a top-level statement depends on against the written note. This audit was done by the author AI, so it is no substitute for a human reader.

| Lean | Meaning | Matches the note? |
|---|---|---|
| `cp n p` | `n · v_p(n) / p`, i.e. the `p`-component of the arithmetic derivative of `n` | yes |
| `linP` | `cp a + cp b − cp c`, one coordinate per prime (Pasten's linear form) | yes |
| `wP` | `a·cp b − b·cp a` per prime (the functional `W`) | yes |
| `intPlane lin` | the integer points `x` with `dot lin x = 0` | yes (it is the lattice Λ) |
| `supn` | `max_i |x_i|` | yes (the sup norm) |
| `TheoremS` / `BoundS` / `SharpS` | for every real `z` in the plane with `supn z ≤ 1` and `W(z) = L1 > 0`, every `u ∈ intPlane` with `W(u) = Δ > 0` (no divisibility condition: `Δ` is any positive `W`-value), `M` = the minimum of `supn` over lattice points with `W ≠ 0` (this is the `M′` quantity of the notes, not the minimum over `W = Δ`), and `lam` = λ₁: `M ≤ c · max(Δ/L1, lam)` | It is **stronger** than the true-value statement. The true `L₁` (maximum of `W` on the section) and the true `Δ` (the least positive `W`-value) are admissible, and any admissible pair has `Δ ≥ Δ_true` and `L1 ≤ L₁_true`, so `Δ/L1 ≥ L*`. Taking the true values gives the paper's statement in the `M′` form. Bounds proved for `M` (the minimum over `W = Δ`) transfer because `M′ ≤ M`. |

`c3_lower` uses fully true values (`L1` the true maximum, `Δ` the true generator, from `Record.lean`), so the lower bound is not an artefact of admissible-value slack.

## Update 2026-12-02 (evening): F5 formalized; c₃ = 819/704 and its unique extremizer are unconditional

**Headline (machine-checked, no hypotheses).** `R106.F5Done.c3_full` together with
`R106.F5Done.not_strict_2048` (`R106/F5Final.lean`):

- the non-strict bound `SharpS (819/704)` holds for every coprime ω = 3 triple and every ordering of
  its primes;
- for every `c0 < 819/704` some triple fails `SharpS c0`;
- `StrictS (819/704)` holds for every triple other than `1 + 2047 = 2048`;
- `StrictS (819/704)` fails at `1 + 2047 = 2048`, so the constant is attained there and only there.

`c₃` is the best constant for the `≤`-form. For the strict `<`-form the infimum 819/704 is not attained.

**Axioms** (`AxF5.lean`, `AXIOMS_F5.txt`): `c3_full`, `not_strict_2048`, `classBIneqIIS` and `pieces`
depend only on `[propext, Classical.choice, Quot.sound]`. No `sorry`, custom axiom, `native_decide`,
`implemented_by`, `extern` or `ofReduceBool` appears anywhere in `R106/*.lean`. The finite checks use
`decide +kernel`, which is the standard kernel with GMP-backed `Nat`.

**Clean build.** All R106 build outputs were deleted; Mathlib's were kept and nothing was fetched. Then
`lake build R106` ran: exit 0, 1012 s wall, 18,350 jobs. Toolchain `leanprover/lean4:v4.36.0`, Mathlib
rev `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`. Log: `lean/build_logs/clean_build_2026-12-02.log`.
After a docstring-only edit to `F5Final.lean`, an incremental rebuild also succeeded.

**F5 structure.**

| File | Content |
|---|---|
| `F5Glue` | failure of the closed-form inequality implies the integer conditions `Nec` |
| `F5Sym` | symmetries of `Nec` and per-member real forms |
| `F5Base` | `K ≤ Kb`, canonical class (b) `CB` |
| `F5Top` | `ClassBNoNec → ClassBIneqIIS` by parity, with no case-(ii) hypothesis |
| `F5Split` | ten case Props and an exhaustive assembly |
| `F5Kit` | exact Boolean `necB` |
| `F5B1A`, `F5B1BC`, `F5B2`, `F5B3eq`, `F5B3a`, `F5B3bi`, `F5B3bii` | the ten cases |
| `F5Final` | assembly and headline theorems |

**Where the Lean proofs differ from F5 §3.** In every case the statements are the fixed F5Split Props;
only bounds and boxes differ.

- **B1A:** `Q ≤ 5`, `e ≤ k ≤ 20` (doc `k ≤ 19`).
- **B1B:** `k ≤ 40`, `e ≤ 26`, as in the doc. The "pinning" step is not used; instead about 120k kernel
  cells are filtered by the proved guard `115eQ ≤ 589P`.
- **B1C:** `k ≤ 12`, `P ≤ 65`, as in the doc. The doc's `T² ≥ k²/4` is proved as `2T ≥ k`.
- **B2:** looser bounds than the doc.
  - B2a: `e, f ≤ 10` (doc 12).
  - B2b: `e, f ≤ 13` (doc 18).
  - B2c: `e ≤ 15`, `f ≤ 76`, `P` cap 436, with a monotone cap certified in the kernel (doc `e ≤ 8`, `p ≤ 233`).
- **B3eq:** elementary cofactor and mod arguments. The second Catalan-type fact in the doc is not
  needed. The only triple is `9 + 16 = 25`, which fails `Nec`.
- **B3a:** `e, f ≤ 20`, `k ≤ 31`, `Q ≤ 20`, with exact `Kb` guards. The doc's `2.14e8` member cap is not used.
- **B3bi:** `k ≤ 124` (doc 159), `e ≤ 20`, `f ≤ 23`.
  - 490 triples have a nonempty interval (doc 522). The largest `k` that actually occurs is 49.
  - 104,020 kernel cells; about 73 s of kernel time.
- **B3bii:** `e ≤ 26`, `k ≤ 71` for `e ≥ 5`, `115f < 589e`, `P ≤ 2309` (as in the doc).
  - 187 pairs have a nonempty range (doc 183), because the `Kb` bound is used only from `e ≥ 5`.
  - 34,599 cells.
- **All boxes:** composite members are never excluded, since there is no primality test in the boxes. No
  cell needed a divisor witness: `necB` is false on every candidate reached. Every Lean box was first
  mirrored in Python with an exact port of `Nec`.

**Independent fidelity audit** (a separate agent with no access to our conclusions; read-only). It
covered:

- the definitions against Pasten (arXiv 2106.16165) and R10.6 §0;
- the admissible-value slack in `BoundS` (equivalent for the upper bound, harmless for optimality,
  sound for uniqueness and attainment);
- nonvacuity (`NonVacuity.theoremS_omega3_nonvacuous`, Record witnesses);
- the quantifier structure;
- axiom integrity;
- exhaustiveness of the F5 case split.

Verdict: faithful, no critical or moderate findings. The minor points were:

- the ≤/< wording (now documented);
- the missing axiom printout for the headline (now `AxF5.lean`);
- stale "conditional" docstrings in the older files `Top.lean` and `Unique.lean`. These describe the
  conditional intermediate theorems, which remain correct as stated. Those files are left unchanged.

This audit was done by AI agents and is no substitute for a human referee.

**Unresolved obligations (explicit).**

1. **F6 (the 14/13 gap and the family constants)** is not formalized. Two pitfalls are already known:
   - At δ = 1/13, `2 + 25 = 27` satisfies `Nec`, so the F5 pattern "`necB` false everywhere" cannot
     close class (b). It needs an exact closed-form evaluator for the surviving cells (47/45 < 14/13).
   - The F4 Lean files are specialized to 819/704, and family 1 at δ = 1/13 reaches `p ≤ 330067` for
     `e = 2`.
2. The completeness test in the δ = 1/13 audit is weak, with only one target triple.
3. Equality in Theorem A″ and strict weakness of the case-(ii) refinement are not investigated; they
   are deferred by the directive.
4. Everything listed under "Still not formalised" above (r ≥ 4 geometry of numbers, etc.) is unchanged.

## Update 2026-12-02 (night): F6 formalized; the 14/13 gap theorem is unconditional

**Headline (machine-checked, no hypotheses).** `R106.F6Done.gap13 : Gap13` (`R106/F6Final.lean`).
For every coprime `a + b = c` with exactly three primes dividing `abc` and every ordering `P` of
those primes (injective, range exactly `(a*b*c).primeFactors`):

1. `StrictS (14/13)` holds unless `(a, b)` is `(1, 64)`, `(64, 1)`, `(1, 2047)` or `(2047, 1)`;
2. `SharpS (14/13)` holds unless `(a, b)` is `(1, 2047)` or `(2047, 1)`;
3. `StrictS (14/13)` fails at `(1, 64)` for the orderings `![2,5,13]` and `![2,13,5]`, so with item 2
   the ratio there is exactly `14/13` (`Record65.lean`: `L₁ = 18`, `Δ = 192`, `M = 14`, `λ₁ = 13`);
4. `SharpS (14/13)` fails at `(1, 2047)` with ordering `![23,89,2]` (ratio `819/704`, `Top.c3_lower`).

Items 3–4 are stated only for the listed orderings. `triple65_ok` checks that `1 + 64 = 65` meets all
side conditions of items 1–2, so the exclusion of 65 is not vacuous. With `F5Done.c3_full`: the two
largest ratios over ω = 3 are `819/704` (only at 2048) and `14/13` (attained at 65; every other triple
other than 2048 is strictly below).

**Axioms** (`AxF6.lean`, `AXIOMS_F6.txt`, produced after the clean build): `gap13`, `classBNoBad13`,
`pieces`, `triple65_ok`, `fam1HypS13`, `sharp65`, `f4Red13`, `not_strict_65`, `not_strict_65s`,
`c3_full`, `not_strict_2048` all depend only on `[propext, Classical.choice, Quot.sound]`. No `sorry`,
custom axiom, `native_decide`, `implemented_by`, `extern`, `unsafe`, `opaque`, `csimp`, `ofReduceBool`
or `trustCompiler` appears in `R106/*.lean`. Finite checks use `decide +kernel`.

**Clean build.** All R106 build outputs deleted (Mathlib's kept, nothing fetched), then
`lake build R106`: exit 0, 1235 s wall, 18,374 jobs, toolchain `leanprover/lean4:v4.36.0`, same Mathlib
rev as before. Log: `lean/build_logs/clean_build_F6_2026-12-02.log`. A docstring-only edit to
`F6Final.lean` (narrowing the wording of items 3–4) was then rebuilt incrementally, exit 0.

**F6 structure.**

| File | Content |
|---|---|
| `F6Glue` | `Nec13`, `IneqN`, `Bad13 := Nec13 ∧ ¬IneqN`; failure of `F5IneqS (14/13)` gives `Bad13`; symmetries; real forms |
| `F6Split` | `ClassBNoBad13`; parity reduction to `F5IneqS (14/13)`; ten case Props and assembly; exact Boolean `badB` with `badB_false` |
| `F6Gap` | conditional assembly `strict13_of` / `sharp13_of` (copy of `Unique.boundS_lt_gen` with the extra exclusion of 65) |
| `Record65` | `not_strict_65`, `not_strict_65s` (explicit witnesses and minimality) |
| `F6B1`, `F6B2`, `F6B3a`, `F6B3bi`, `F6B3bii` | the ten class-(b) cases at δ = 1/13 |
| `F6Tri` | 18 new `SharpS 1` certificates for family-1 triples (generated like `Fam1Tri`) |
| `F6Fam1` | `F4Red13` (family 1 reduces to 34 explicit tuples), `fam1HypS13`, `sharp65` |
| `F6Final` | `Gap13`, `gap13_of_b3bii`, `triple65_ok`; `F6Done.gap13` |

**Class (b) at δ = 1/13.** Unlike F5, `Nec13` alone does not close class (b): `2 + 25 = 27` passes it.
`badB` evaluates the full `Bad13` (Nec13 together with failure of the exact closed-form inequality), so
such cells are accepted when the inequality holds (`badB 1 5 2 3 3 = false`; A″ bound 47/45 < 14/13).
No cell in any box had `badB = true`. Bounds (all derived in Lean):

- B1: `k ≤ 24`; root-pinned `k ≤ 52`; `k ≤ 13` with `P ≤ 93`.
- B2: `e, f ≤ 11` / `≤ 16` / `e ≤ 17` with a monotone `P` cap and `Q` pinned by `rootOk`.
- B3eq, B3a: `e, f ≤ 23`, `k ≤ 35`.
- B3bi: `k ≤ 137`, `e ≤ 21`, `f ≤ 25`; a proved window lemma cuts the box to 7,080 cells.
- B3bii: `e ≤ 29`, `k ≤ 83` for `e ≥ 5`; per-`e` boxes; certified f-th-power residue sieves for
  `f = 4, 5`; the heavy pairs (3,4), (4,5) in residue-class boxes. Peak memory of the whole file 7.0 GB.

**Family 1 at δ = 1/13.** `F4Red13`: every family-1 configuration with composite member and failing
the integer strict inequality `F36Strict13` is one of 34 explicit tuples (case A `b ≤ 23`, `a ≤ 36`;
case B1 `e ≤ 26`; case B2 `(e1−1)+(e2−1) ≤ 6`, `r1 ≤ 416`). Each tuple is closed by a `SharpS 1`
certificate (12 old, 18 in `F6Tri`), by the `≠ 64` / `≠ 2047` exclusions, or by orientation. Prime
members use `Fam1Proof.sharp1_1a/1b`. `sharp65` reduces `q^β = 64` to `Fam1Cert.sharp_t65(s)`.

**Independent adversarial audit** (separate agent, read-only, no Lean runs). It checked statement
fidelity (`Gap13` → `StrictS`/`SharpS` → `BoundS` → `linP`, `wP`, `cp`, `intPlane`, `dot`, `supn`),
the quantifier direction (∀ admissible `L₁`, `Δ` is equivalent to the true values for the upper bound
and stays faithful for the negated items), nonvacuity (Record65 witnesses use the true `L₁`, `Δ`),
coverage of the case splits, trust (no banned tokens, macros, `partial`, `@[reducible]` tricks;
Bool reflections proved sound; `set_option Elab.async false` only affects scheduling), and that the
duplicated named hypotheses (`Fam1HypS13`, `Sharp65`) are identical. An independent Python evaluation
from the Lean definitions gives ratio 14/13 at 65 and 819/704 at 2048, and no other triple with
`c ≤ 700` within 1% of 14/13. **Verdict: nothing blocking.** Minor points:
- items 3–4 were described as broader than stated (docstring now narrowed);
- the headers of `Top.lean` and `Unique.lean` still describe their (correct) conditional theorems as
  the main result; those files are left unchanged, superseded by `F5Done` / `F6Done`;
- the definitions were matched against the project's own documentation of Pasten's definitions
  (as in the F5 audit, which did read arXiv 2106.16165), not re-read against the paper.

This audit was done by AI agents and is no substitute for a human referee.

**Unresolved obligations (explicit), superseding the list in the previous update.**

1. ~~F6 not formalized~~: **resolved** by `F6Done.gap13`.
2. Items 3–4 of `Gap13` are stated for specific orderings only (enough for attainment and for 2048
   lying above 14/13). Failure for all six orderings of 65 is not formalized.
3. The supremum over family 1 without 2048 and 65, and the class-(b) supremum (observed to be 1), are
   not determined; the δ′ = 1/25 class-(b) bound `< 26/25` (F6.3) is not formalized.
4. Equality in Theorem A″ and strict weakness of the case-(ii) refinement: not investigated (deferred
   by the directive until the principal objectives were met; they now are).
5. The Lean sources are tracked only as snapshots under `docs/followup_2026-12/lean/`; the
   author's local Lean checkout was not itself under version control for these files.
6. Everything under "Still not formalised" above (r ≥ 4 geometry of numbers, etc.) is unchanged.

## Update 2026-12-02 (late night): V2 consolidation — source audit, every ordering, version control, clean-checkout build

Scope: consolidation only. No new theorem targets, no new enumeration, no change to the published Zenodo
package, nothing pushed.

**1. Source-to-formalization fidelity audit** (against Pasten, arXiv 2106.16165, (2.1), (2.2), §2.2, and
Łaniewski–Müller, arXiv 2610.26490, §4, §7).
- The Lean definitions of `lin`, `w`, Λ, `W`, the sup norm, Δ, L₁, M, λ₁ match the published
  definitions.
- Published worked values reproduced by the Lean values: Łaniewski–Müller's examples 81 and 128;
  for 2048, Δ = 11264 and L₁ = 112; for 65, Δ = 192 and L₁ = 18.
- **Attribution correction.** Neither source states Theorem S, the constant 3/2, c₃ = 819/704, or the
  14/13 gap; these are results of the R10.6 paper and of this follow-up. Docstrings in `Bridge.lean`
  ("the paper defines lin/w") and the `*_pasten` lemma names are loose wording: they refer to
  definitions taken from Pasten, not to theorems proved by Pasten. Corrected in the documentation
  (`REPRODUCE.md`); the Lean files are unchanged, so the verified build is unchanged.
- Not checked against any published value: M = 117 and λ₁ = 89 at 2048 (they are kernel-checked in Lean,
  but no source states them).

**2. Extremal failures under every ordering** (`R106/F6Attain.lean`, no new certificate).
`not_bound_all`: a failure of `BoundS` for one enumeration of the primes transfers to every enumeration
(`Top.boundS_of_canonical`) and to the swapped pair `(b, a)` (`linP_swap`, `wP_swap`, `boundS_neg`).
Consequences:
- `F6Attain.not_strict_65_all`: strict 14/13 fails at `1 + 64 = 65` and `64 + 1 = 65` for all six
  orderings of `2, 5, 13`.
- `F6Attain.not_sharp_2048_all c0 (c0 < 819/704)`: sharp `c0` fails at `1 + 2047` and `2047 + 1`, all six
  orderings (in particular `c0 = 14/13`).
- `F6Attain.not_strict_2048_all`: strict 819/704 fails at 2048 for all orderings and both orders.
- `F6Attain.not_sharp_65_all c0 (c0 < 14/13)`: sharp `c0` fails at 65 for all orderings and both orders
  (optimality of 14/13 as an explicit theorem; added after the fresh-clone build, rebuilt with exit 0).
Axioms of all of them: `[propext, Classical.choice, Quot.sound]` (`AXIOMS_F6.txt`).
`Gap13` itself is unchanged (items 3–4 still name specific orderings); the all-orderings statements are
separate theorems.

**3. Version control and reproducibility.**
- The author's local Lean checkout is now its own git repository (branch `main`, no remote): `0d60b11` (sources,
  lakefile, manifest, toolchain, axiom scripts and outputs), `f071f39` (`REPRODUCE.md`).
- `REPRODUCE.md`: toolchain and Mathlib pins, clean-checkout commands, resources (about 7 GB peak in
  `F6B3bii`), headline theorem table, attribution note.
- **Fresh-clone build**: `git clone` of that repository into an empty directory (Mathlib packages linked
  from the existing pinned checkout, R106 built from nothing): `lake build R106` exit 0, 18,376 jobs,
  1336 s; `AxF6` exit 0; axiom output byte-identical to the committed `AXIOMS_F6.txt`. Log:
  `lean/build_logs/clone_build_V2_2026-12-02.log`.
- Snapshot copies (`lean/R106/`) updated: `F6Attain.lean`, `R106.lean`, `AxF6.lean`, `AXIOMS_F6.txt`,
  `REPRODUCE.md`.

**Unresolved obligations (explicit), superseding the previous list.**
1. ~~Items 3–4 only for specific orderings~~: **resolved** by `F6Attain` (as separate theorems).
2. ~~Lean sources not under version control~~: **resolved** (local repository; not pushed anywhere).
3. The supremum over family 1 without 2048 and 65, and the class-(b) supremum, are not determined; the
   δ′ = 1/25 bound (F6.3) is not formalized.
4. Equality in Theorem A″ and strict weakness of the case-(ii) refinement: **deferred**, not started
   (outside the V2 scope; requires explicit go-ahead).
5. M = 117 and λ₁ = 89 have no published cross-check.
6. No independent human review of the Lean statements has been done; the audits are machine/agent audits.
7. Everything under "Still not formalised" (r ≥ 4 geometry of numbers, etc.) is unchanged.
