using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.PolynomialOptimization;

/// <summary>One weighted square w·g·ℓ² of a decomposition read from an exact Gram matrix by LDLᵀ; g is the block's multiplier.</summary>
public sealed record WeightedSquare(Rational Weight, ExactPolynomial Multiplier, ExactPolynomial Root);

/// <summary>The outcome of trying to certify a fixed Gram program: an exact certificate, a numeric-only point, or nothing at this order.</summary>
public sealed record CertificationOutcome(string Kind, GramProgram Program, GramSolution? Solution, GramCertificate? Certificate, bool UsedFace, string Detail)
{
    public const string Exact = "exact";
    public const string Numeric = "numeric";
    public const string None = "none";
}

/// <summary>The verdict of the sum-of-squares decision for one polynomial, with the exact evidence when there is one.</summary>
public sealed record SosDecision(
    string Status,
    ImmutableArray<Monomial> Basis,
    string? Equation,
    ImmutableArray<Rational>? Witness,
    CertificationOutcome? Outcome,
    double? Margin,
    string Detail);

/// <summary>A Hilbert-17 search: the exponent k with (Σxᵢ²)ᵏ·p a certified sum of squares, or the reason none was found up to kmax.</summary>
public sealed record Hilbert17Result(string Status, int? K, ExactPolynomial Multiplier, SosDecision Decision, ImmutableArray<string> Attempts);

/// <summary>
/// Sums of squares of polynomials: the half-Newton basis, an exact non-SOS argument from coefficient matching, the numeric Gram feasibility test, exact
/// rounding (with facial reduction at rational zeros) and the Hilbert-17 multiplier search. Exact verdicts carry no tolerance; a numeric margin is
/// never read as a proof that a polynomial is not a sum of squares.
/// </summary>
public static class SosCertificates
{
    /// <summary>The largest half-Newton basis the decision builds.</summary>
    public const int BasisCap = 500;

    /// <summary>A margin at or above this value counts as numerically feasible.</summary>
    public const double FeasibleMargin = -1e-7;

    // ---- the half-Newton basis -------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The lattice points a with 2a in the Newton polytope of p (Reznick). Candidates come from the degree slab and the coordinate box of the support,
    /// membership of 2a in the convex hull is decided by the exact rational simplex method, and monomials whose diagonal Gram entry is forced to zero
    /// are then pruned. When the support has more than 60 points the hull test is skipped, which keeps a superset of the basis (still valid).
    /// </summary>
    public static ImmutableArray<Monomial> HalfNewtonBasis(ExactPolynomial p)
    {
        var n = p.Variables;
        if (p.IsZero) return [];
        var support = p.Terms.Keys.ToList();
        var high = p.Degree / 2;
        var low = (p.LowestDegree + 1) / 2;
        var lo = Enumerable.Range(0, n).Select(i => support.Min(m => m[i])).ToArray();
        var hi = Enumerable.Range(0, n).Select(i => support.Max(m => m[i])).ToArray();
        var candidates = Monomial.UpTo(n, high).Where(m => m.Degree >= low && Enumerable.Range(0, n).All(i => 2 * m[i] >= lo[i] && 2 * m[i] <= hi[i])).ToList();
        if (support.Count <= LinearProgramming.MaximumVariables && n + 1 <= LinearProgramming.MaximumConstraints)
            candidates = candidates.Where(m => InHull(support, m)).ToList();
        return GramPrograms.Prune(candidates, new HashSet<Monomial>(support));
    }

    private static bool InHull(IReadOnlyList<Monomial> support, Monomial half)
    {
        var n = half.Count;
        var k = support.Count;
        var constraints = new List<LpConstraint> { new([.. Enumerable.Repeat(Rational.One, k)], LpRelation.Equal, Rational.One) };
        for (var i = 0; i < n; i++)
            constraints.Add(new([.. support.Select(s => new Rational(s[i], 1))], LpRelation.Equal, new Rational(2 * half[i], 1)));
        var solution = LinearProgramming.Minimize([.. Enumerable.Repeat(Rational.Zero, k)], constraints);
        return solution.Status switch
        {
            LpStatus.Optimal => true,
            LpStatus.Infeasible => false,
            _ => true,   // a size or pivot limit keeps the candidate, which only enlarges the basis
        };
    }

    // ---- the decision ----------------------------------------------------------------------------------------------------------------------------

    /// <summary>Decides whether p is a sum of squares as far as exact arguments and the rounding procedure allow.</summary>
    public static SosDecision Decide(ExactPolynomial p, int seed = 17)
    {
        var n = p.Variables;
        if (p.IsZero)
            return new(PolynomialOptimizationCodes.SosCertified, [], null, null, null, null, "the zero polynomial is the empty sum of squares");
        if (p.Degree % 2 == 1)
            return new(PolynomialOptimizationCodes.NonnegRefutedByDegree, [], null, OddWitness(p), null, null,
                $"the degree {p.Degree} is odd, so p takes negative values along some line and is not nonnegative");
        if (p.Degree == 0)
            return p.ConstantTerm >= Rational.Zero
                ? new(PolynomialOptimizationCodes.SosCertified, [Monomial.One(n)], null, null, null, null, $"the constant {p.ConstantTerm} is {p.ConstantTerm}·1²")
                : new(PolynomialOptimizationCodes.NonnegRefutedByWitness, [], null, [.. Enumerable.Repeat(Rational.Zero, n)], null, null, $"the constant {p.ConstantTerm} is negative");

        var basis = HalfNewtonBasis(p);
        if (basis.Length > BasisCap)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.UnsupportedSizeCap, $"the half-Newton basis has {basis.Length} monomials; the cap is {BasisCap}");
        if (basis.IsEmpty)
            return new(PolynomialOptimizationCodes.SosProvedNotSos, basis, "the half-Newton polytope contains no lattice point, so no Gram matrix exists", null, null, null,
                "no monomial can appear in a square, so p is not a sum of squares");

        var witness = Witness(p, seed);
        if (witness is { } w)
            return new(PolynomialOptimizationCodes.NonnegRefutedByWitness, basis, null, w, null, null,
                $"p({string.Join(", ", w)}) = {p.Evaluate(w)} < 0, so p is not nonnegative and not a sum of squares");

        GramProgram Build(IReadOnlyList<ImmutableArray<Rational>>? zeros)
        {
            var block = new GramBlock(ExactPolynomial.Constant(n, Rational.One), basis);
            if (zeros is { Count: > 0 }) block = block with { Face = GramPrograms.FaceFor(basis, zeros.Select(static z => (IReadOnlyList<Rational>)z)) };
            return new(n, 0, [new(p, [], [block])], [], [], true);
        }

        var plain = Build(null);
        if (NotSos(plain, basis) is { } equation)
            return new(PolynomialOptimizationCodes.SosProvedNotSos, basis, equation, null, null, null, "an exact linear argument forbids every positive semidefinite Gram matrix");

        var zeros = RationalZeros(p, seed);
        if (zeros.Count > 0)
        {
            // Every Gram matrix of p vanishes on z(x*) at a zero x*, so the face is exact and an argument on it is still a proof.
            GramProgram faced;
            try { faced = Build(zeros); }
            catch (PolynomialOptimizationRefusal) { faced = plain; }
            if (!ReferenceEquals(faced, plain) && NotSos(faced, basis) is { } faceEquation)
                return new(PolynomialOptimizationCodes.SosProvedNotSos, basis, faceEquation, null, null, null,
                    $"on the face fixed by the exact zeros {Points(zeros)} an exact linear argument forbids every positive semidefinite Gram matrix");
        }

        var outcome = Certify(Build, zeros, semidefiniteFallback: true);
        var margin = outcome.Solution?.Margin;
        return outcome.Kind switch
        {
            CertificationOutcome.Exact => new(PolynomialOptimizationCodes.SosCertified, basis, null, null, outcome, margin, outcome.Detail),
            CertificationOutcome.Numeric => new(PolynomialOptimizationCodes.SosNumericFeasible, basis, null, null, outcome, margin, outcome.Detail),
            _ => new(PolynomialOptimizationCodes.SosUndecided, basis, null, null, outcome, margin, outcome.Detail),
        };
    }

    /// <summary>
    /// The exact non-SOS test on coefficient matching: an inconsistent system, a Gram diagonal entry fixed to a negative value, a diagonal fixed to zero
    /// with a fixed nonzero entry in its row, a fixed 2×2 principal minor that is negative, or a unique Gram matrix that fails the exact LDLᵀ test.
    /// </summary>
    internal static string? NotSos(GramProgram program, ImmutableArray<Monomial> basis)
    {
        GramStructure structure;
        try { structure = GramPrograms.Analyze(program); }
        catch (PolynomialOptimizationRefusal refusal) when (refusal.Code == PolynomialOptimizationCodes.InfeasibleLinear)
        {
            return $"coefficient matching has no solution in this basis: {refusal.Message}";
        }
        var block = program.Identities[0].Blocks[0];
        var label = block.Face is null ? (Func<int, string>)(i => MonomialText(basis[i])) : i => $"face column {i + 1}";
        var entries = structure.Fixed.Where(static e => e.Identity == 0 && e.Block == 0).ToDictionary(static e => (e.Row, e.Col), static e => e.Value);
        foreach (var ((r, c), v) in entries)
            if (r == c && v < Rational.Zero)
                return $"coefficient matching forces Q[{label(r)}, {label(r)}] = {v}, a negative diagonal entry";
        foreach (var ((r, c), v) in entries)
        {
            if (r == c || v == Rational.Zero) continue;
            if (entries.TryGetValue((r, r), out var a) && entries.TryGetValue((c, c), out var b) && a * b < v * v)
                return $"coefficient matching forces Q[{label(r)}, {label(r)}]·Q[{label(c)}, {label(c)}] = {a * b} below Q[{label(r)}, {label(c)}]² = {v * v}, a negative 2×2 minor";
        }
        if (structure.Free == 0 && block.Size > 0)
        {
            var q = new Rational[block.Size, block.Size];
            foreach (var ((r, c), v) in entries) { q[r, c] = v; q[c, r] = v; }
            var ldl = ExactPsd.Ldl(q);
            if (ldl.Verdict == PsdVerdict.NotPositiveSemidefinite)
                return $"coefficient matching fixes the whole Gram matrix, and its exact LDLᵀ fails at step {ldl.FailedAt + 1}";
        }
        return null;
    }

    /// <summary>
    /// The shared certification route for a fixed program: maximize the margin; round a strictly feasible point; if the margin is zero to solver
    /// accuracy, restrict to the face of the known zeros and try again, and finally try small-denominator snapping of the semidefinite point.
    /// </summary>
    internal static CertificationOutcome Certify(Func<IReadOnlyList<ImmutableArray<Rational>>?, GramProgram> build, IReadOnlyList<ImmutableArray<Rational>> zeros,
        bool semidefiniteFallback)
    {
        var program = build(null);
        GramSolution solution;
        try { solution = GramPrograms.Solve(program, 1e-8); }
        catch (PolynomialOptimizationRefusal refusal) when (refusal.Code == PolynomialOptimizationCodes.InfeasibleLinear)
        {
            return new(CertificationOutcome.None, program, null, null, false, $"coefficient matching has no solution: {refusal.Message}");
        }
        if (solution.Status == NumericalStatus.InvalidArgument)
        {
            // No free parameter: the Gram matrices are fixed exactly.
            var fixedCertificate = FixedCertificate(program);
            return fixedCertificate is { } fc
                ? new(CertificationOutcome.Exact, program, null, fc, false, "coefficient matching fixes every Gram entry, and the exact LDLᵀ test passes")
                : new(CertificationOutcome.None, program, null, null, false, "coefficient matching fixes every Gram entry, and the exact LDLᵀ test fails");
        }
        if (!solution.Converged)
            return new(CertificationOutcome.None, program, solution, null, false, $"the semidefinite solver stopped with status {solution.Status}: {solution.Diagnostic}");
        if (solution.Margin > 0)
        {
            var rounded = GramPrograms.Round(program, solution);
            if (rounded.Certificate is { } certificate)
                return new(CertificationOutcome.Exact, program, solution, certificate, false, $"strictly feasible margin {solution.Margin:G4}; exact identity after rounding ({rounded.Detail})");
        }
        if (solution.Margin >= FeasibleMargin)
        {
            if (zeros.Count > 0)
            {
                try
                {
                    var faced = build(zeros);
                    var interior = GramPrograms.Solve(faced, 1e-8);
                    if (interior.Status == NumericalStatus.InvalidArgument && FixedCertificate(faced) is { } fixedOnFace)
                        return new(CertificationOutcome.Exact, faced, interior, fixedOnFace, true, $"on the face of the exact zeros {Points(zeros)} the Gram matrix is fixed and passes the exact LDLᵀ test");
                    if (interior.Converged && interior.Margin > 0)
                    {
                        var rounded = GramPrograms.Round(faced, interior);
                        if (rounded.Certificate is { } certificate)
                            return new(CertificationOutcome.Exact, faced, interior, certificate, true,
                                $"facial reduction at the exact zeros {Points(zeros)}; margin {interior.Margin:G4} on the face; exact identity after rounding ({rounded.Detail})");
                    }
                }
                catch (PolynomialOptimizationRefusal) { }
            }
            if (semidefiniteFallback)
            {
                var snapped = GramPrograms.Round(program, solution, null, allowSemidefinite: true,
                    roundings: new BigInteger[] { 1, 2, 4, 10, 100, 1000 }.Select(limit => (Func<double, Rational>)(x => GramPrograms.Nearest(x, limit))));
                if (snapped.Certificate is { } certificate)
                    return new(CertificationOutcome.Exact, program, solution, certificate, false, $"margin {solution.Margin:G4}; exact semidefinite identity after snapping to small denominators");
            }
            return new(CertificationOutcome.Numeric, program, solution, null, false,
                $"the solver found a feasible point with margin {solution.Margin:G4}, but no exact identity was recovered from it");
        }
        return new(CertificationOutcome.None, program, solution, null, false, $"the largest margin is {solution.Margin:G4}, below zero, so no certificate was found at this size");
    }

    private static GramCertificate? FixedCertificate(GramProgram program)
    {
        GramStructure structure;
        try { structure = GramPrograms.Analyze(program); }
        catch (PolynomialOptimizationRefusal) { return null; }
        if (structure.Free != 0 || program.Unknowns != 0) return null;
        var grams = program.Identities.Select(identity => identity.Blocks.Select(static b => Zeros(b.Size)).ToArray()).ToArray();
        foreach (var e in structure.Fixed) { grams[e.Identity][e.Block][e.Row, e.Col] = e.Value; grams[e.Identity][e.Block][e.Col, e.Row] = e.Value; }
        var ldl = grams.Select(static list => list.Select(ExactPsd.Ldl).ToImmutableArray()).ToImmutableArray();
        if (ldl.SelectMany(static l => l).Any(static v => v.Verdict == PsdVerdict.NotPositiveSemidefinite)) return null;
        var certificate = new GramCertificate([], [.. grams.Select(static g => g.ToImmutableArray())], ldl,
            ldl.SelectMany(static l => l).All(static v => v.Verdict == PsdVerdict.PositiveDefinite), "fixed by coefficient matching");
        return GramPrograms.Verify(program, certificate) ? certificate : null;
    }

    private static Rational[,] Zeros(int size)
    {
        var m = new Rational[size, size];
        for (var i = 0; i < size; i++) for (var j = 0; j < size; j++) m[i, j] = Rational.Zero;
        return m;
    }

    // ---- Hilbert 17 ------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Searches k = 0 … kmax for a certified sum of squares (Σxᵢ²)ᵏ·p. A found identity proves p is a sum of squares of rational functions; a refutation
    /// of the product refutes p (the multiplier is nonnegative); running out of k is not a claim of nonexistence.
    /// </summary>
    public static Hilbert17Result Hilbert17(ExactPolynomial p, int kmax, int seed = 17)
    {
        var n = p.Variables;
        var square = Enumerable.Range(0, n).Aggregate(ExactPolynomial.Zero(n), (s, i) => s.Add(ExactPolynomial.Variable(n, i).Power(2)));
        var attempts = new List<string>();
        SosDecision? last = null;
        for (var k = 0; k <= kmax; k++)
        {
            var multiplier = square.Power(k);
            var decision = Decide(multiplier.Multiply(p), seed);
            last = decision;
            attempts.Add($"k = {k}: {decision.Status}");
            if (decision.Status == PolynomialOptimizationCodes.SosCertified)
                return new(PolynomialOptimizationCodes.Hilbert17Certified, k, multiplier, decision, [.. attempts]);
            if (decision.Status is PolynomialOptimizationCodes.NonnegRefutedByDegree or PolynomialOptimizationCodes.NonnegRefutedByWitness)
                return new(decision.Status, null, multiplier, decision, [.. attempts]);
        }
        return new(PolynomialOptimizationCodes.Hilbert17NotFound, null, square.Power(kmax), last!, [.. attempts]);
    }

    // ---- decomposition ----------------------------------------------------------------------------------------------------------------------------

    /// <summary>The weighted squares g·w·ℓ² of every block of an exact certificate, read off by exact LDLᵀ (ℓ in the block's element basis).</summary>
    public static ImmutableArray<WeightedSquare> Squares(GramProgram program, GramCertificate certificate)
    {
        var result = new List<WeightedSquare>();
        for (var i = 0; i < program.Identities.Length; i++)
            for (var b = 0; b < program.Identities[i].Blocks.Length; b++)
            {
                var block = program.Identities[i].Blocks[b];
                var a = (Rational[,])certificate.Grams[i][b].Clone();
                var size = block.Size;
                for (var k = 0; k < size; k++)
                {
                    var pivot = a[k, k];
                    if (pivot == Rational.Zero) continue;
                    var root = ExactPolynomial.Zero(program.Variables);
                    for (var j = k; j < size; j++)
                        if (a[j, k] != Rational.Zero) root = root.Add(block.Element(j).Scale(a[j, k] / pivot));
                    result.Add(new(pivot, block.Multiplier, root));
                    for (var r = k + 1; r < size; r++)
                    {
                        if (a[r, k] == Rational.Zero) continue;
                        var factor = a[r, k] / pivot;
                        for (var c = k + 1; c < size; c++) a[r, c] -= factor * a[k, c];
                    }
                }
            }
        return [.. result];
    }

    // ---- witnesses and zeros ----------------------------------------------------------------------------------------------------------------------

    /// <summary>A rational point where p is negative, from a multistart local search with the minimizer rounded to nearby rationals.</summary>
    internal static ImmutableArray<Rational>? Witness(ExactPolynomial p, int seed)
    {
        var set = SemialgebraicSet.Create([.. Enumerable.Range(0, p.Variables).Select(i => $"x{i}")], [], []);
        var found = NumericKernels.LocalMinimum(p, set, 2, 16, seed);
        if (found is not { } f || f.Value >= -1e-12) return null;
        foreach (var limit in new BigInteger[] { 1, 2, 10, 100, 1000, 10_000, 1_000_000 })
        {
            var point = f.Point.Select(x => GramPrograms.Nearest(x, limit)).ToImmutableArray();
            if (p.Evaluate(point) < Rational.Zero) return point;
        }
        return null;
    }

    /// <summary>An exact witness for odd degree: along a coordinate direction where the leading form is nonzero, a point far enough out.</summary>
    private static ImmutableArray<Rational>? OddWitness(ExactPolynomial p)
    {
        var n = p.Variables;
        var top = p.Homogeneous(p.Degree);
        var directions = new List<Rational[]>();
        for (var i = 0; i < n; i++) { var d = new Rational[n]; for (var j = 0; j < n; j++) d[j] = j == i ? Rational.One : Rational.Zero; directions.Add(d); }
        directions.Add([.. Enumerable.Repeat(Rational.One, n)]);
        foreach (var d in directions)
        {
            var lead = top.Evaluate(d);
            if (lead == Rational.Zero) continue;
            var sign = lead > Rational.Zero ? -Rational.One : Rational.One;   // odd degree: the sign flips with the direction
            for (var scale = 1; scale <= 1 << 20; scale *= 2)
            {
                var point = d.Select(x => x * sign * new Rational(scale, 1)).ToImmutableArray();
                if (p.Evaluate(point) < Rational.Zero) return point;
            }
        }
        return null;
    }

    /// <summary>
    /// Exact rational zeros of a nonnegative candidate: snapped local minimizers with p = 0 exactly, the origin when p(0) = 0, and every sign copy of a
    /// zero when p is even in each variable.
    /// </summary>
    internal static List<ImmutableArray<Rational>> RationalZeros(ExactPolynomial p, int seed)
    {
        var n = p.Variables;
        var zeros = new List<ImmutableArray<Rational>>();
        void Add(ImmutableArray<Rational> z)
        {
            if (p.Evaluate(z) == Rational.Zero && !zeros.Any(q => q.SequenceEqual(z))) zeros.Add(z);
        }
        Add([.. Enumerable.Repeat(Rational.Zero, n)]);
        var set = SemialgebraicSet.Create([.. Enumerable.Range(0, n).Select(i => $"x{i}")], [], []);
        var random = new Random(seed);
        for (var round = 0; round < 3; round++)
        {
            var found = NumericKernels.LocalMinimum(p, set, 2, 12, seed + 31 * round);
            if (found is not { } f || Math.Abs(f.Value) > 1e-6) continue;
            foreach (var limit in new BigInteger[] { 1, 2, 4, 10, 100 })
            {
                var z = f.Point.Select(x => GramPrograms.Nearest(x, limit)).ToImmutableArray();
                if (p.Evaluate(z) == Rational.Zero) { Add(z); break; }
            }
        }
        var even = Enumerable.Range(0, n).All(i => p.Terms.Keys.All(m => m[i] % 2 == 0));
        if (even && n <= 6)
            foreach (var z in zeros.ToList())
                for (var mask = 1; mask < 1 << n; mask++)
                    Add([.. z.Select((x, i) => (mask >> i & 1) == 1 ? -x : x)]);
        _ = random;
        return zeros;
    }

    internal static string Points(IEnumerable<ImmutableArray<Rational>> points) => string.Join(", ", points.Select(static p => $"({string.Join(", ", p)})"));

    internal static string MonomialText(Monomial m)
    {
        var parts = new List<string>();
        for (var i = 0; i < m.Count; i++)
            if (m[i] > 0) parts.Add(m[i] == 1 ? $"x{i + 1}" : $"x{i + 1}^{m[i]}");
        return parts.Count == 0 ? "1" : string.Join("·", parts);
    }
}
