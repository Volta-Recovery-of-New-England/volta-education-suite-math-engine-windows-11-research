using System.Collections.Immutable;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.PolynomialOptimization;

/// <summary>An exact identity target = Σ wₖ·gₖ·ℓₖ², checked in rational arithmetic before it is reported.</summary>
public sealed record ModuleIdentity(ExactPolynomial Target, ImmutableArray<WeightedSquare> Terms, string Route)
{
    public bool Holds => Terms.Aggregate(ExactPolynomial.Zero(Target.Variables), static (s, t) => s.Add(t.Multiplier.Multiply(t.Root.Power(2)).Scale(t.Weight))).Equals(Target)
        && Terms.All(static t => t.Weight >= Rational.Zero);
}

/// <summary>The Archimedean test: an exact identity N − Σxᵢ² ∈ M, a ray that proves K unbounded, or unknown with the numeric N*ₜ when one was computed.</summary>
public sealed record ArchimedeanResult(string Status, Rational? N, double? NumericN, ModuleIdentity? Identity, ImmutableArray<Rational>? Ray, string Detail);

/// <summary>One block of a membership certificate: the multiplier g, the monomial basis of its SOS factor, and the exact Gram matrix when one was found.</summary>
public sealed record MemberBlock(ExactPolynomial Multiplier, ImmutableArray<Monomial> Basis, Rational[,]? Gram, bool FaceBasis);

/// <summary>A membership search p ∈ Mₜ or p ∈ Tₜ: the status, the checked identity, and every Gram block of the program.</summary>
public sealed record MemberResult(string Status, ModuleIdentity? Identity, ImmutableArray<MemberBlock> Blocks, string Detail);

/// <summary>A Positivstellensatz search: the exact identity, the numeric value of the Putinar bound, and the Putinar applicability notes.</summary>
public sealed record PsatzResult(string Status, ModuleIdentity? Identity, double? NumericBound, Rational? ExactBound, ImmutableArray<string> Notes, string Detail);

/// <summary>
/// Quadratic modules and preorderings of a basic closed semialgebraic set: the Archimedean certificate (exact templates for balls, boxes and
/// polytopes, then the semidefinite search with exact rounding), the non-compactness refutation by a ray, the Positivstellensatz infeasibility
/// certificate −1 ∈ M, and positivity certificates p ∈ M with the Putinar lower bound. A failed search is never a statement of non-membership.
/// </summary>
public static class QuadraticModules
{
    /// <summary>The trace cap that keeps margin programs over unbounded certificate cones bounded.</summary>
    public const double TraceCap = 1e4;

    /// <summary>The largest generator count for which the 2ᵐ preordering products are built.</summary>
    public const int PreorderingGeneratorCap = 6;

    // ---- generators and programs --------------------------------------------------------------------------------------------------------------

    /// <summary>The module generators (equations split into ±h), with every product of two or more inequalities added for the preordering.</summary>
    public static ImmutableArray<ExactPolynomial> Generators(SemialgebraicSet set, bool preordering)
    {
        var list = set.ModuleGenerators(splitEquations: true).ToList();
        if (!preordering) return [.. list];
        var g = set.Inequalities;
        if (g.Length > PreorderingGeneratorCap)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.UnsupportedSizeCap,
                $"the preordering of {g.Length} inequalities has {(1L << g.Length) - 1} products; the cap is {PreorderingGeneratorCap} inequalities");
        for (var mask = 1; mask < 1 << g.Length; mask++)
        {
            if (System.Numerics.BitOperations.PopCount((uint)mask) < 2) continue;
            var product = ExactPolynomial.Constant(set.Variables, Rational.One);
            for (var i = 0; i < g.Length; i++) if ((mask >> i & 1) == 1) product = product.Multiply(g[i]);
            list.Add(product);
        }
        return [.. list];
    }

    /// <summary>The Gram blocks of Mₜ: σ₀ on monomials of degree ≤ t and σⱼ on degree ≤ t − ⌈deg gⱼ/2⌉ (generators with no room are left out).</summary>
    public static ImmutableArray<GramBlock> Blocks(int variables, IEnumerable<ExactPolynomial> generators, int order)
    {
        var size = Monomial.CountUpTo(variables, order);
        if (size > SemialgebraicSet.GramSizeCap)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.UnsupportedSizeCap, $"the Gram basis at order {order} has {size} monomials; the cap is {SemialgebraicSet.GramSizeCap}");
        var blocks = new List<GramBlock> { new(ExactPolynomial.Constant(variables, Rational.One), Monomial.UpTo(variables, order)) };
        foreach (var g in generators)
        {
            var room = order - (g.Degree + 1) / 2;
            if (room >= 0) blocks.Add(new(g, Monomial.UpTo(variables, room)));
        }
        return [.. blocks];
    }

    /// <summary>Converts an exact Gram certificate of a one-identity program into a checked identity.</summary>
    internal static ModuleIdentity? Identity(ExactPolynomial target, CertificationOutcome outcome)
    {
        if (outcome.Certificate is not { } certificate) return null;
        var identity = new ModuleIdentity(target, SosCertificates.Squares(outcome.Program, certificate), outcome.Detail);
        return identity.Holds ? identity : null;
    }

    // ---- the Archimedean property --------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Looks for an exact identity N − Σxᵢ² ∈ M(g): first the polytope and separable-quadratic templates, then the semidefinite minimization of N at
    /// orders 1 … maxOrder with exact rounding. A ray inside K refutes the property exactly (K is unbounded); otherwise the verdict stays unknown.
    /// </summary>
    public static ArchimedeanResult Archimedean(SemialgebraicSet set, int maxOrder)
    {
        var n = set.Variables;
        if (set.EmptyByConstant)
        {
            var target = SumOfSquaresTarget(n, Rational.Zero);
            return new(PolynomialOptimizationCodes.ArchimedeanCertified, Rational.Zero, null, set.EmptyIdentity(target), null,
                $"{set.EmptyNote}; so −1 lies in the module and every polynomial (−Σxᵢ² included) is in M");
        }
        if (Ray(set) is { } ray)
            return new(PolynomialOptimizationCodes.ArchimedeanRefuted, null, null, null, ray,
                $"every generator stays nonnegative (and every equation zero) along t·({string.Join(", ", ray)}) for all large t, so K is unbounded and no N − Σxᵢ² ≥ 0 holds on K");
        if (IntervalTemplate(set) is { } interval)
            return new(PolynomialOptimizationCodes.ArchimedeanCertified, interval.N, null, interval.Identity, null,
                $"exact identity {interval.N} − Σxᵢ² ∈ M from coordinate bounds that are nonnegative combinations of the linear generators, using 1 − s² = (1 − s)·(1 + s²) + s·(1 − s)²");
        if (QuadraticTemplate(set) is { } quadratic)
            return new(PolynomialOptimizationCodes.ArchimedeanCertified, quadratic.N, null, quadratic.Identity, null,
                $"exact identity {quadratic.N} − Σxᵢ² ∈ M from generators of the form c − Σ bᵢxᵢ², combined with nonnegative weights");

        var generators = Generators(set, preordering: false);
        double? numeric = null;
        var details = new List<string>();
        for (var t = 1; t <= maxOrder; t++)
        {
            var blocks = Blocks(n, generators, t);
            var squares = SumOfSquaresTarget(n, Rational.Zero);
            var program = new GramProgram(n, 1, [new(squares, [ExactPolynomial.Constant(n, Rational.One)], blocks)], [-1.0], [], false);
            GramSolution solution;
            try { solution = GramPrograms.Solve(program, 1e-8); }
            catch (PolynomialOptimizationRefusal refusal) { details.Add($"t = {t}: {refusal.Message}"); continue; }
            if (!solution.Converged) { details.Add($"t = {t}: {PolynomialOptimizationCodes.NotConverged} ({solution.Status})"); continue; }
            var value = solution.Unknowns[0];
            numeric = value;
            details.Add($"t = {t}: numeric N* = {value:G10}");
            foreach (var slack in new[] { 1e-6, 1e-3, 1e-1, 1.0 })
            {
                var candidate = GramPrograms.Nearest(value + slack * Math.Max(1, Math.Abs(value)), 1000);
                if (candidate.ToDouble() <= value) continue;
                var target = SumOfSquaresTarget(n, candidate);
                var outcome = SosCertificates.Certify(_ => new GramProgram(n, 0, [new(target, [], blocks)], [], [], true, TraceCap), [], semidefiniteFallback: true);
                if (Identity(target, outcome) is { } identity)
                    return new(PolynomialOptimizationCodes.ArchimedeanCertified, candidate, value, identity, null,
                        $"exact identity {candidate} − Σxᵢ² ∈ M at order {t} (numeric minimum N* = {value:G10}); {outcome.Detail}");
            }
        }
        return new(PolynomialOptimizationCodes.ArchimedeanUnknown, null, numeric, null, null,
            $"no exact identity was found up to order {maxOrder} ({string.Join("; ", details)}); this is not a claim that the module is not Archimedean");
    }

    private static ExactPolynomial SumOfSquaresTarget(int n, Rational constant)
        => Enumerable.Range(0, n).Aggregate(ExactPolynomial.Constant(n, constant), (s, i) => s.Subtract(ExactPolynomial.Variable(n, i).Power(2)));

    /// <summary>A rational direction d with g(t·d) ≥ 0 for all large t for every inequality and h(t·d) ≡ 0 for every equation, which proves K unbounded.</summary>
    internal static ImmutableArray<Rational>? Ray(SemialgebraicSet set)
    {
        var n = set.Variables;
        foreach (var d in Directions(n))
        {
            if (set.Equations.Any(h => Along(h, d).Any(static c => c != Rational.Zero))) continue;
            if (set.Inequalities.All(g =>
            {
                var c = Along(g, d);
                var top = Array.FindLastIndex(c, static v => v != Rational.Zero);
                return top < 0 || c[top] > Rational.Zero;
            }))
                return [.. d];
        }
        return null;
    }

    /// <summary>The coefficients of t ↦ p(t·d), lowest degree first.</summary>
    private static Rational[] Along(ExactPolynomial p, IReadOnlyList<Rational> d)
    {
        var c = Enumerable.Repeat(Rational.Zero, Math.Max(p.Degree, 0) + 1).ToArray();
        foreach (var (m, value) in p.Terms)
        {
            var term = value;
            for (var i = 0; i < m.Count; i++) for (var k = 0; k < m[i]; k++) term *= d[i];
            c[m.Degree] += term;
        }
        return c;
    }

    private static IEnumerable<Rational[]> Directions(int n)
    {
        if (n <= 5)
        {
            var total = (int)Math.Pow(3, n);
            for (var code = 1; code < total; code++)
            {
                var d = new Rational[n];
                var x = code;
                for (var i = 0; i < n; i++) { d[i] = new Rational(x % 3 - 1, 1); x /= 3; }
                if (d.Any(static v => v != Rational.Zero)) yield return d;
            }
            yield break;
        }
        for (var i = 0; i < n; i++)
            foreach (var s in new[] { 1, -1 })
            {
                var d = Enumerable.Repeat(Rational.Zero, n).ToArray();
                d[i] = new Rational(s, 1);
                yield return d;
                for (var j = i + 1; j < n; j++)
                    foreach (var r in new[] { 1, -1 })
                    {
                        var e = (Rational[])d.Clone();
                        e[j] = new Rational(r, 1);
                        yield return e;
                    }
            }
    }

    /// <summary>
    /// For each coordinate, the tightest bounds a ≤ xᵢ ≤ b that are nonnegative combinations of the linear generators (an exact LP each); with
    /// u = xᵢ − a, v = b − xᵢ, L = b − a and s = u/L, the identity L²(1 − s²) = L·v·(1 + s²) + L·u·(1 − s)² gives M − xᵢ² ∈ M.
    /// </summary>
    private static (Rational N, ModuleIdentity Identity)? IntervalTemplate(SemialgebraicSet set)
    {
        var n = set.Variables;
        var linear = set.ModuleGenerators(splitEquations: true).Where(static g => g.Degree == 1).ToList();
        if (linear.Count == 0 || linear.Count > LinearProgramming.MaximumVariables) return null;
        var terms = new List<WeightedSquare>();
        var total = Rational.Zero;
        var one = ExactPolynomial.Constant(n, Rational.One);
        for (var i = 0; i < n; i++)
        {
            // upper: Σ λ g = b − xᵢ ; lower: Σ μ g = xᵢ − a (as −a + xᵢ).
            var upper = Bound(linear, n, i, -1);
            var lower = Bound(linear, n, i, +1);
            if (upper is null || lower is null) return null;
            var b = upper.Value.Constant;
            var a = -lower.Value.Constant;
            var length = b - a;
            if (length <= Rational.Zero) return null;   // a degenerate interval: leave it to the semidefinite route
            var x = ExactPolynomial.Variable(n, i);
            var s = x.Subtract(ExactPolynomial.Constant(n, a)).Scale(Rational.One / length);
            var oneMinusS = one.Subtract(s);
            for (var k = 0; k < linear.Count; k++)
            {
                var lambda = upper.Value.Weights[k];
                var mu = lower.Value.Weights[k];
                if (lambda != Rational.Zero) { terms.Add(new(length * lambda, linear[k], one)); terms.Add(new(length * lambda, linear[k], s)); }
                if (mu != Rational.Zero) terms.Add(new(length * mu, linear[k], oneMinusS));
                if (a <= Rational.Zero && mu != Rational.Zero && a != Rational.Zero) terms.Add(new(new Rational(-2, 1) * a * mu, linear[k], one));
                if (a > Rational.Zero && lambda != Rational.Zero) terms.Add(new(new Rational(2, 1) * a * lambda, linear[k], one));
            }
            total += a > Rational.Zero ? b * b : a * a + length * length;
        }
        var identity = new ModuleIdentity(SumOfSquaresTarget(n, total), [.. terms], "coordinate-interval template");
        return identity.Holds ? (total, identity) : null;
    }

    /// <summary>The nonnegative combination of linear generators equal to c + sign·xᵢ with the smallest constant c, by the exact simplex method.</summary>
    private static (Rational Constant, ImmutableArray<Rational> Weights)? Bound(List<ExactPolynomial> linear, int n, int i, int sign)
    {
        var constraints = new List<LpConstraint>();
        for (var j = 0; j < n; j++)
        {
            var unit = Monomial.Unit(n, j);
            constraints.Add(new([.. linear.Select(g => g[unit])], LpRelation.Equal, j == i ? new Rational(sign, 1) : Rational.Zero));
        }
        var objective = linear.Select(static g => g.ConstantTerm).ToImmutableArray();
        // Constant terms may be negative, so the objective is bounded below only when the bound is finite; the solver reports Unbounded otherwise.
        var solution = LinearProgramming.Minimize(objective, constraints);
        if (solution.Status != LpStatus.Optimal) return null;
        return (solution.Objective, solution.X);
    }

    /// <summary>Generators c − Σ bᵢxᵢ² with every bᵢ ≥ 0, weighted by an exact LP so that each xᵢ² gets total weight at least 1.</summary>
    private static (Rational N, ModuleIdentity Identity)? QuadraticTemplate(SemialgebraicSet set)
    {
        var n = set.Variables;
        var squares = Enumerable.Range(0, n).Select(i => new Monomial(Enumerable.Range(0, n).Select(j => j == i ? 2 : 0))).ToArray();
        var candidates = set.Inequalities.Where(g => g.Terms.Keys.All(m => m.Degree == 0 || squares.Contains(m)) && squares.All(m => g[m] <= Rational.Zero)
            && squares.Any(m => g[m] < Rational.Zero)).ToList();
        if (candidates.Count == 0 || candidates.Count > LinearProgramming.MaximumVariables) return null;
        var constraints = squares.Select(m => new LpConstraint([.. candidates.Select(g => -g[m])], LpRelation.GreaterOrEqual, Rational.One)).ToList();
        var solution = LinearProgramming.Minimize([.. candidates.Select(static g => g.ConstantTerm)], constraints);
        if (solution.Status != LpStatus.Optimal) return null;
        var one = ExactPolynomial.Constant(n, Rational.One);
        var terms = new List<WeightedSquare>();
        for (var k = 0; k < candidates.Count; k++)
            if (solution.X[k] != Rational.Zero) terms.Add(new(solution.X[k], candidates[k], one));
        for (var i = 0; i < n; i++)
        {
            var excess = candidates.Select((g, k) => -g[squares[i]] * solution.X[k]).Aggregate(Rational.Zero, static (s, v) => s + v) - Rational.One;
            if (excess != Rational.Zero) terms.Add(new(excess, one, ExactPolynomial.Variable(n, i)));
        }
        var identity = new ModuleIdentity(SumOfSquaresTarget(n, solution.Objective), [.. terms], "separable quadratic template");
        return identity.Holds ? (solution.Objective, identity) : null;
    }

    // ---- the Positivstellensatz ----------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Searches −1 = σ₀ + Σ σⱼgⱼ at order t (with the products of the inequalities for the preordering form). An exact identity proves K empty;
    /// a failed search proves nothing about emptiness.
    /// </summary>
    public static PsatzResult Infeasible(SemialgebraicSet set, int order, bool preordering)
    {
        var n = set.Variables;
        var minusOne = ExactPolynomial.Constant(n, -Rational.One);
        if (set.EmptyByConstant)
            return new(PolynomialOptimizationCodes.PsatzInfeasible, set.EmptyIdentity(minusOne), null, null, [set.EmptyNote], "a constant generator is negative, which is already an exact certificate that K is empty");
        var generators = Generators(set, preordering);
        var blocks = Blocks(n, generators, order);
        var outcome = SosCertificates.Certify(_ => new GramProgram(n, 0, [new(minusOne, [], blocks)], [], [], true, TraceCap), [], semidefiniteFallback: true);
        if (Identity(minusOne, outcome) is { } identity)
            return new(PolynomialOptimizationCodes.PsatzInfeasible, identity, null, null, [],
                $"exact identity −1 = σ₀ + Σ σⱼgⱼ at order {order}, so K is empty (Positivstellensatz, Laurent Thm 3.12); {outcome.Detail}");
        return outcome.Kind == CertificationOutcome.Numeric
            ? new(PolynomialOptimizationCodes.PsatzNumeric, null, null, null, [], $"{outcome.Detail}; no exact identity, so emptiness is not claimed")
            : new(PolynomialOptimizationCodes.PsatzNone, null, null, null, [], $"no certificate at order {order} ({outcome.Detail}); this is not a claim that K is nonempty");
    }

    /// <summary>
    /// Searches p ∈ Mₜ (or the preordering) exactly, with facial reduction at rational zeros of p on K, and computes the Putinar bound
    /// sup {ρ : p − ρ ∈ Mₜ} numerically with an exact certificate at a rational ρ just below it.
    /// </summary>
    public static PsatzResult Positive(ExactPolynomial p, SemialgebraicSet set, int order, bool preordering, int archimedeanOrder = 2)
    {
        var n = set.Variables;
        if (set.EmptyIdentity(p) is { } empty)
            return new(PolynomialOptimizationCodes.PsatzPositive, empty, null, null, [set.EmptyNote],
                "K is empty by a constant generator, so every polynomial lies in the module and p ≥ 0 on K holds vacuously");
        var generators = Generators(set, preordering);
        var blocks = Blocks(n, generators, order);
        var notes = new List<string>();
        var archimedean = Archimedean(set, archimedeanOrder);
        notes.Add($"module: {archimedean.Status}");
        var zeros = ZerosOnK(p, set);
        if (archimedean.Status != PolynomialOptimizationCodes.ArchimedeanCertified)
            notes.Add($"{PolynomialOptimizationCodes.PutinarNotApplicable}: the module is not certified Archimedean, so Putinar's theorem gives no guarantee here");
        if (zeros.Count > 0)
            notes.Add($"{PolynomialOptimizationCodes.PutinarNeedsStrict}: p vanishes on K at {SosCertificates.Points(zeros)}, so neither Putinar nor Schmüdgen guarantees a certificate");

        var outcome = SosCertificates.Certify(z => FacedProgram(p, n, blocks, z), zeros, semidefiniteFallback: true);
        var identity = Identity(p, outcome);

        // The Putinar bound: maximize ρ with p − ρ ∈ Mₜ.
        var (bound, exactBound, boundNote) = LowerBound(p, n, blocks);
        if (bound is null) notes.Add($"Putinar bound: {boundNote}");
        if (exactBound is { } eb) notes.Add($"exact lower bound p ≥ {eb} on K (an identity p − ({eb}) ∈ M at order {order})");

        if (identity is not null)
            return new(PolynomialOptimizationCodes.PsatzPositive, identity, bound, exactBound, [.. notes], $"exact identity p = σ₀ + Σ σⱼgⱼ at order {order}, so p ≥ 0 on K; {outcome.Detail}");
        return outcome.Kind == CertificationOutcome.Numeric
            ? new(PolynomialOptimizationCodes.PsatzNumeric, null, bound, exactBound, [.. notes], $"{outcome.Detail}; no exact identity")
            : new(PolynomialOptimizationCodes.PsatzNone, null, bound, exactBound, [.. notes], $"no certificate at order {order} ({outcome.Detail}); this is not a claim that p is outside the module");
    }

    /// <summary>The feasibility program target = Σ blocks, with each block restricted to the face of the zeros where its multiplier does not vanish.</summary>
    private static GramProgram FacedProgram(ExactPolynomial target, int n, ImmutableArray<GramBlock> blocks, IReadOnlyList<ImmutableArray<Rational>>? z)
    {
        if (z is not { Count: > 0 }) return new(n, 0, [new(target, [], blocks)], [], [], true, TraceCap);
        var faced = blocks.Select(b =>
        {
            var active = z.Where(point => b.Multiplier.Evaluate(point) != Rational.Zero).Select(static q => (IReadOnlyList<Rational>)q).ToList();
            return active.Count == 0 ? b : b with { Face = GramPrograms.FaceFor(b.Basis, active) };
        }).ToImmutableArray();
        return new(n, 0, [new(target, [], faced)], [], [], true, TraceCap);
    }

    // ---- membership in the module and the preordering ------------------------------------------------------------------------------------------

    /// <summary>
    /// Searches p ∈ Mₜ (or Tₜ for the preordering) at one order, with facial reduction at rational zeros of p on K. An exact identity is
    /// member:certified-exact; a feasible numeric point that does not round is member:numeric-only; otherwise member:not-found-at-order-t, which is
    /// never a statement that p lies outside the module.
    /// </summary>
    public static MemberResult Member(ExactPolynomial p, SemialgebraicSet set, int order, bool preordering)
    {
        var n = set.Variables;
        var kind = preordering ? "preordering T" : "quadratic module M";
        if (set.EmptyIdentity(p) is { } empty)
            return new(PolynomialOptimizationCodes.MemberCertified, empty, [], $"{set.EmptyNote}; the {kind} is then the whole polynomial ring");
        var blocks = Blocks(n, Generators(set, preordering), order);
        var zeros = ZerosOnK(p, set);
        var outcome = SosCertificates.Certify(z => FacedProgram(p, n, blocks, z), zeros, semidefiniteFallback: true);
        var identity = Identity(p, outcome);
        var programBlocks = outcome.Program.Identities[0].Blocks;
        var report = programBlocks.Select((b, k) => new MemberBlock(b.Multiplier, b.Basis, identity is null ? null : outcome.Certificate!.Grams[0][k], b.Face is not null)).ToImmutableArray();
        if (identity is not null)
            return new(PolynomialOptimizationCodes.MemberCertified, identity, report, $"exact identity p = σ₀ + Σ σⱼgⱼ in the {kind} at order {order}; {outcome.Detail}");
        return outcome.Kind == CertificationOutcome.Numeric
            ? new(PolynomialOptimizationCodes.MemberNumeric, null, report, $"{outcome.Detail}; no exact identity, so membership is not claimed")
            : new(PolynomialOptimizationCodes.MemberNotFound, null, report, $"no certificate in the {kind} at order {order} ({outcome.Detail}); this is not a claim that p lies outside it");
    }

    // ---- Stengle's forms ------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Stengle's certificate of p ≥ 0 on K: p·f = p²ᵏ + g with f, g in the preordering. Written as p²ᵏ = Σ σ_I·(p·g_I) + Σ τ_I·(−g_I) over every
    /// product g_I (g_∅ = 1), searched for k = 1, 2, … while 2k·deg p ≤ 2t. There is deliberately no block with multiplier 1: p²ᵏ is a square, so such
    /// a block would certify every p. If p(x) &lt; 0 at a point of K, the left side p·f is ≤ 0 while p²ᵏ + g &gt; 0, so an identity proves p ≥ 0 on K.
    /// </summary>
    public static PsatzResult Stengle(ExactPolynomial p, SemialgebraicSet set, int order)
    {
        var n = set.Variables;
        if (set.EmptyIdentity(p) is { } empty)
            return new(PolynomialOptimizationCodes.PsatzPositive, empty, null, null, [set.EmptyNote], "K is empty by a constant generator, so p ≥ 0 on K holds vacuously");
        if (p.IsZero)
            return new(PolynomialOptimizationCodes.PsatzPositive, new ModuleIdentity(p, [], "zero polynomial"), null, null, [], "p is the zero polynomial, so p ≥ 0 everywhere");
        if (p.Degree == 0)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, "p is a constant; its sign is known without a certificate");
        var one = ExactPolynomial.Constant(n, Rational.One);
        var products = new[] { one }.Concat(Generators(set, preordering: true)).ToList();
        var notes = new List<string>();
        var numeric = false;
        for (var k = 1; 2 * k * p.Degree <= 2 * order; k++)
        {
            var target = p.Power(2 * k);
            var blocks = new List<GramBlock>();
            foreach (var g in products)
            {
                var times = p.Multiply(g);
                var room = order - (times.Degree + 1) / 2;
                if (room >= 0) blocks.Add(new(times, Monomial.UpTo(n, room)));
                room = order - (g.Degree + 1) / 2;
                if (room >= 0) blocks.Add(new(g.Negate(), Monomial.UpTo(n, room)));
            }
            if (blocks.Max(static b => b.Basis.Length) > SemialgebraicSet.GramSizeCap)
                throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.UnsupportedSizeCap, $"a Gram basis at order {order} exceeds the cap of {SemialgebraicSet.GramSizeCap}");
            var program = new GramProgram(n, 0, [new(target, [], [.. blocks])], [], [], true, TraceCap);
            var outcome = SosCertificates.Certify(_ => program, [], semidefiniteFallback: true);
            if (Identity(target, outcome) is { } identity)
                return new(PolynomialOptimizationCodes.PsatzPositive, identity, null, null, [.. notes],
                    $"exact identity p^{2 * k} = Σ σ_I·(p·g_I) + Σ τ_I·(−g_I) at order {order}, that is p·f = p^{2 * k} + g with f, g in the preordering; at a point of K with p < 0 the left side would be ≤ 0 and the right side > 0, so p ≥ 0 on K (Stengle's Positivstellensatz); {outcome.Detail}");
            numeric |= outcome.Kind == CertificationOutcome.Numeric;
            notes.Add($"k = {k}: {outcome.Detail}");
        }
        if (notes.Count == 0)
            notes.Add($"no exponent fits: 2k·deg p = {2 * p.Degree} already exceeds 2t = {2 * order}");
        return numeric
            ? new(PolynomialOptimizationCodes.PsatzNumeric, null, null, null, [.. notes], "a numeric Stengle certificate was found but no exact identity")
            : new(PolynomialOptimizationCodes.PsatzNone, null, null, null, [.. notes], $"no Stengle certificate at order {order}; this is not a claim that p takes a negative value on K");
    }

    /// <summary>
    /// Stengle's certificate of p = 0 on K: −p²ᵏ ∈ T, searched for k = 1, 2, … while 2k·deg p ≤ 2t. On K every element of T is ≥ 0, so −p²ᵏ ≥ 0
    /// forces p = 0 there. The status is the membership status of −p²ᵏ in the preordering.
    /// </summary>
    public static PsatzResult Vanishing(ExactPolynomial p, SemialgebraicSet set, int order)
    {
        var n = set.Variables;
        if (set.EmptyIdentity(p.Power(2).Negate()) is { } empty)
            return new(PolynomialOptimizationCodes.MemberCertified, empty, null, null, [set.EmptyNote], "K is empty by a constant generator, so p = 0 on K holds vacuously");
        if (p.IsZero)
            return new(PolynomialOptimizationCodes.MemberCertified, new ModuleIdentity(p, [], "zero polynomial"), null, null, [], "p is the zero polynomial");
        if (p.Degree == 0)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, "p is a nonzero constant, which vanishes nowhere; K is empty exactly when psatz(gens, vars, t) certifies it");
        var blocks = Blocks(n, Generators(set, preordering: true), order);
        var notes = new List<string>();
        var numeric = false;
        for (var k = 1; 2 * k * p.Degree <= 2 * order; k++)
        {
            var target = p.Power(2 * k).Negate();
            var program = new GramProgram(n, 0, [new(target, [], blocks)], [], [], true, TraceCap);
            var outcome = SosCertificates.Certify(_ => program, [], semidefiniteFallback: true);
            if (Identity(target, outcome) is { } identity)
                return new(PolynomialOptimizationCodes.MemberCertified, identity, null, null, [.. notes],
                    $"exact identity −p^{2 * k} = σ₀ + Σ σ_I g_I in the preordering at order {order}; every element of the preordering is ≥ 0 on K, so −p^{2 * k} ≥ 0 and p = 0 on K (Stengle's Positivstellensatz); {outcome.Detail}");
            numeric |= outcome.Kind == CertificationOutcome.Numeric;
            notes.Add($"k = {k}: {outcome.Detail}");
        }
        if (notes.Count == 0)
            notes.Add($"no exponent fits: 2k·deg p = {2 * p.Degree} already exceeds 2t = {2 * order}");
        return numeric
            ? new(PolynomialOptimizationCodes.MemberNumeric, null, null, null, [.. notes], "a numeric certificate for −p²ᵏ in the preordering was found but no exact identity")
            : new(PolynomialOptimizationCodes.MemberNotFound, null, null, null, [.. notes], $"no certificate −p²ᵏ in the preordering at order {order}; this is not a claim that p is nonzero somewhere on K");
    }

    /// <summary>
    /// sup {ρ : p − ρ = Σ blocks} numerically, and an exact certificate at a nearby simple rational or a rational just below the numeric value.
    /// A non-converged solve gives no value.
    /// </summary>
    public static (double? Value, Rational? Exact, string Note) LowerBound(ExactPolynomial p, int n, ImmutableArray<GramBlock> blocks)
    {
        var one = ExactPolynomial.Constant(n, Rational.One);
        var program = new GramProgram(n, 1, [new(p, [one.Negate()], blocks)], [1.0], [], false);
        GramSolution solution;
        try { solution = SolveLadder(program); }
        catch (PolynomialOptimizationRefusal refusal) { return (null, null, $"{refusal.Code}: {refusal.Message}"); }
        if (!solution.Converged) return (null, null, $"{PolynomialOptimizationCodes.NotConverged} ({solution.Status}); the value is discarded");
        var value = solution.Unknowns[0];
        var scale = Math.Max(1, Math.Abs(value));
        // A nearby simple rational first (the bound is often attained at a rational value), then values just below the numeric bound.
        var candidates = new System.Numerics.BigInteger[] { 1, 2, 4, 10, 100 }.Select(limit => GramPrograms.Nearest(value, limit))
            .Where(r => Math.Abs(r.ToDouble() - value) <= 1e-6 * scale)
            .Concat(new[] { 1e-9, 1e-6, 1e-3 }.Select(slack => Floor(value - slack * scale))).Distinct().ToList();
        foreach (var rho in candidates)
            if (CertifyBound(p, n, blocks, rho)) return (value, rho, $"numeric {value:G10}; exact {rho}");
        return (value, null, $"numeric {value:G10}; no exact certificate below it was recovered");
    }

    /// <summary>True when an exact identity p − ρ = Σ blocks is recovered (verified in rational arithmetic).</summary>
    public static bool CertifyBound(ExactPolynomial p, int n, ImmutableArray<GramBlock> blocks, Rational rho)
    {
        var shifted = p.Subtract(ExactPolynomial.Constant(n, rho));
        var check = SosCertificates.Certify(_ => new GramProgram(n, 0, [new(shifted, [], blocks)], [], [], true, TraceCap), [], semidefiniteFallback: true);
        return Identity(shifted, check) is not null;
    }

    /// <summary>Solves at a tight gap first and relaxes it (1e-9, 1e-8, 1e-7) only when the solver does not converge; the first converged solution is kept.</summary>
    internal static GramSolution SolveLadder(GramProgram program)
    {
        GramSolution? last = null;
        foreach (var gap in new[] { 1e-9, 1e-8, 1e-7 })
        {
            last = GramPrograms.Solve(program, gap);
            if (last.Converged) return last;
        }
        return last!;
    }

    /// <summary>A rational number at most x with a small denominator (the largest of k/1000 below x, or a coarser one when that is exact).</summary>
    internal static Rational Floor(double x)
    {
        foreach (var d in new long[] { 1, 2, 4, 10, 100, 1000, 1_000_000 })
        {
            var r = new Rational((long)Math.Floor(x * d), d);
            if (Math.Abs(r.ToDouble() - x) <= 1e-9 * Math.Max(1, Math.Abs(x)) || d == 1_000_000) return r;
        }
        return new Rational((long)Math.Floor(x * 1_000_000), 1_000_000);
    }

    /// <summary>Exact rational zeros of p that lie in K: local minimizers of p on K snapped to small denominators.</summary>
    internal static List<ImmutableArray<Rational>> ZerosOnK(ExactPolynomial p, SemialgebraicSet set)
    {
        var zeros = new List<ImmutableArray<Rational>>();
        for (var round = 0; round < 3; round++)
        {
            var found = NumericKernels.LocalMinimum(p, set, 2, 12, 17 + 31 * round);
            if (found is not { } f || Math.Abs(f.Value) > 1e-6) continue;
            foreach (var limit in new System.Numerics.BigInteger[] { 1, 2, 4, 10, 100 })
            {
                var z = f.Point.Select(x => GramPrograms.Nearest(x, limit)).ToImmutableArray();
                if (p.Evaluate(z) == Rational.Zero && set.Member(z).Status != PolynomialOptimizationCodes.Outside)
                {
                    if (!zeros.Any(q => q.SequenceEqual(z))) zeros.Add(z);
                    break;
                }
            }
        }
        return zeros;
    }
}
