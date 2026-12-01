using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Symbolics;

/// <summary>
/// The strict margin a certificate must carry. <see cref="None"/> proves p ≥ 0. <see cref="Constant"/> proves p − ε is a sum of squares for a rational
/// ε &gt; 0, so p ≥ ε &gt; 0 everywhere. <see cref="PerVariable"/> proves p − Σᵢ Σₖ εᵢₖ·xᵢ^(2k) is a sum of squares with every εᵢₖ ≥ 0 rational and,
/// for every variable xᵢ, some εᵢₖ &gt; 0; then p(x) ≥ Σᵢ Σₖ εᵢₖ·xᵢ^(2k), which is positive for x ≠ 0 and grows without bound as |x| → ∞ because the
/// largest coordinate |xᵢ| ≥ |x|/√n does. A margin term xᵢ^(2k) is offered only when it already appears in p and is a product of two basis monomials.
/// </summary>
internal enum SumOfSquaresMargin { None, Constant, PerVariable }

internal enum SumOfSquaresOutcome
{
    /// <summary>A rounded rational certificate passed the exact check of <see cref="SumOfSquaresCertificate.Verify"/>.</summary>
    Certified,
    /// <summary>No exactly verified certificate was produced. Nothing is concluded about p.</summary>
    NotCertified,
    /// <summary>The problem exceeds the resource profile and was not attempted.</summary>
    ResourceLimited,
}

/// <summary>Limits on the problems the search attempts: polynomial size, Gram matrix size, semidefinite program size and solver budget.</summary>
internal sealed record SumOfSquaresProfile(int MaximumVariables, int MaximumDegree, int MaximumBasisSize, int MaximumSdpVariables, int MaximumNewtonSteps)
{
    internal static SumOfSquaresProfile Standard { get; } = new(4, 8, 20, 600, 600);

    public override string ToString() =>
        $"at most {MaximumVariables} variables, degree {MaximumDegree}, {MaximumBasisSize} basis monomials per Gram matrix and {MaximumSdpVariables} semidefinite-program variables";
}

/// <summary>One margin term weight·variable^power of a certificate; the variable is null for the constant margin.</summary>
internal sealed record SumOfSquaresMarginTerm(string? Variable, int Power, Rational Weight);

/// <summary>
/// The result of a certificate search. When <see cref="Outcome"/> is <see cref="SumOfSquaresOutcome.Certified"/>, p − Σ margin = zᵀQz was checked exactly
/// with z = <see cref="Basis"/> and Q = <see cref="Gram"/> positive semidefinite, and the margin terms satisfy the requirement of <see cref="Margin"/>.
/// </summary>
internal sealed record SumOfSquaresSearchResult(
    SumOfSquaresOutcome Outcome,
    SumOfSquaresMargin Margin,
    ImmutableArray<SumOfSquaresMarginTerm> MarginTerms,
    ImmutableArray<PolynomialMonomial> Basis,
    ExactMatrix? Gram,
    string Detail)
{
    internal bool Certified => Outcome == SumOfSquaresOutcome.Certified;
}

/// <summary>A polynomial that depends linearly on unknown coefficients u: p(u) = Σₖ uₖ·PerUnknown[k]. There is no constant part.</summary>
internal sealed record LinearPolynomialFamily(ImmutableArray<SparsePolynomial> PerUnknown);

internal enum CandidateSearchOutcome { Candidates, NotFound, ResourceLimited }

/// <summary>
/// Rounded rational coefficient vectors suggested by a joint semidefinite program, coarsest first. They are suggestions only: every one satisfies the exact
/// linear constraints of the search, but whether it makes each polynomial a sum of squares must be decided by an exact check.
/// </summary>
internal sealed record CandidateSearchResult(CandidateSearchOutcome Outcome, ImmutableArray<ImmutableArray<Rational>> Candidates, string Detail);

/// <summary>
/// Sum-of-squares certificate search. A Gram basis z is taken from the half Newton polytope of the support (exact rational linear programming, then
/// pruning of basis monomials whose square cannot be matched), the program "maximize t subject to Q(y) − tI ⪰ 0" over the affine space of Gram matrices
/// with zᵀQz = p is solved numerically, Q is rounded to rationals, projected exactly back onto that affine space (each Gram entry feeds exactly one
/// coefficient, so the projection spreads each coefficient residual evenly over the entries that produce it), and the result is handed to
/// <see cref="SumOfSquaresCertificate.Verify"/>. Only a certificate that passes that exact check counts; the floating-point solution never decides anything,
/// and failing to find a certificate says nothing about p.
/// </summary>
internal static class SumOfSquaresSearch
{
    internal const string Route = "sum-of-squares certificate";
    private static readonly int[] Denominators = [.. Enumerable.Range(0, 25).Select(static k => 1 << k)];

    // ---- certifying one polynomial ------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Searches for a certificate that p minus the requested margin is a sum of squares in <paramref name="variables"/>. For
    /// <see cref="SumOfSquaresMargin.PerVariable"/> the margin is required in <paramref name="marginVariables"/> only (all variables by default), so with
    /// parameters among the variables a certificate proves p ≥ Σ εᵢₖ·xᵢ^(2k) over the margin variables for every value of the others.
    /// </summary>
    internal static SumOfSquaresSearchResult Certify(SparsePolynomial p, IReadOnlyList<string> variables, SumOfSquaresMargin margin, SumOfSquaresProfile? profile = null,
        IReadOnlyList<string>? marginVariables = null)
    {
        profile ??= SumOfSquaresProfile.Standard;
        var vars = variables.ToImmutableArray();
        var marginVars = (marginVariables ?? variables).ToImmutableArray();
        if (marginVars.Any(m => !vars.Contains(m, StringComparer.OrdinalIgnoreCase))) throw new ArgumentException("Margin variables must be among the variables.", nameof(marginVariables));
        if (Symbols(p).Any(s => !vars.Contains(s, StringComparer.OrdinalIgnoreCase)))
            return NotCertified(margin, "the polynomial has symbols outside the variable list");
        if (p.IsZero)
        {
            if (margin != SumOfSquaresMargin.None) return NotCertified(margin, "the zero polynomial has no strict margin");
            var one = new PolynomialMonomial();
            var zero = new ExactMatrix(1, 1, [Rational.Zero]);
            return new(SumOfSquaresOutcome.Certified, margin, [], [one], zero, "the polynomial is identically zero");
        }
        if (vars.Length > profile.MaximumVariables || p.TotalDegree > profile.MaximumDegree)
            return Limited(margin, $"the polynomial has {vars.Length} variables and degree {p.TotalDegree}; the search allows {profile}");

        var support = p.Terms.Keys.Select(m => Exponents(m, vars)).ToList();
        var structure = GramStructure.Build(support, vars);
        if (structure.Basis.Count == 0) return NotCertified(margin, "the half Newton polytope of the support contains no monomial, so p is not a sum of squares");
        var coefficients = p.Terms.ToDictionary(t => Key(Exponents(t.Key, vars)), t => t.Value);
        if (coefficients.Keys.FirstOrDefault(k => !structure.Products.ContainsKey(k)) is { } stray)
            return NotCertified(margin, $"p has the term {Show(stray, vars)}, which no product of two half-Newton-polytope monomials produces, so p is not a sum of squares");
        foreach (var (key, pairs) in structure.Products)
            if (pairs.Count == 1 && pairs[0].A == pairs[0].B && coefficients.GetValueOrDefault(key, Rational.Zero) < Rational.Zero)
                return NotCertified(margin, $"the term {Show(key, vars)} has a negative coefficient and only the square of one basis monomial produces it, so p is not a sum of squares");

        if (MarginCandidates(margin, vars, marginVars, coefficients.Keys, structure) is not { } candidates)
            return NotCertified(margin, MarginUnavailable(margin));
        if (structure.Basis.Count > profile.MaximumBasisSize)
            return Limited(margin, $"the Gram basis has {structure.Basis.Count} monomials; the search allows {profile}");

        // The program is solved for p / s with s the largest coefficient magnitude; the certificate is scaled back exactly.
        var scale = coefficients.Values.Select(Abs).Aggregate(Rational.Zero, static (a, b) => a > b ? a : b);
        var scaled = coefficients.ToDictionary(static c => c.Key, c => c.Value / scale);
        var constraint = new ConstraintBlock(structure, scaled.ToDictionary(static c => c.Key, c => new double[] { ToDouble(c.Value) }), candidates, Unknowns: 0);
        var program = ProgramBuilder.Build([constraint], unknowns: 0, normalize: false);
        if (program.Problem.VariableCount > profile.MaximumSdpVariables)
            return Limited(margin, $"the semidefinite program has {program.Problem.VariableCount} variables; the search allows {profile}");
        var solution = SemidefiniteProgramming.Maximize(program.Problem, SdpOptions.Standard with { MaximumNewtonSteps = profile.MaximumNewtonSteps });
        if (solution.Y is not { } y)
            return NotCertified(margin, $"the semidefinite solver stopped ({solution.Status}: {solution.Diagnostic}) without a candidate Gram matrix");

        var gram = program.GramValues(0, y);
        var weights = program.MarginValues(0, y);
        var (result, rejection) = RoundAndVerify(p, vars, marginVars, structure, gram, candidates, weights, margin, scale);
        if (result is not null) return result;
        return NotCertified(margin,
            $"the semidefinite solver reported {solution.Status} with smallest Gram eigenvalue margin {solution.Objective:G3}, and no rounding of its solution passed the exact check"
            + (rejection is null ? "" : $" (last rejection: {rejection})"));
    }

    /// <summary>
    /// Rounds a numerical Gram matrix (for p itself, no margin) to rationals at increasing denominators, projects it exactly onto the affine space of Gram
    /// matrices of p and verifies each result exactly. Exposed so that deliberately wrong numerical candidates can be fed to the exact check.
    /// </summary>
    internal static SumOfSquaresSearchResult RoundAndVerify(SparsePolynomial p, IReadOnlyList<string> variables, double[,] gram)
    {
        var vars = variables.ToImmutableArray();
        var support = p.Terms.Keys.Select(m => Exponents(m, vars)).ToList();
        var structure = GramStructure.Build(support, vars);
        if (gram.GetLength(0) != structure.Basis.Count || gram.GetLength(1) != structure.Basis.Count)
            return NotCertified(SumOfSquaresMargin.None, $"the numerical Gram matrix is not {structure.Basis.Count}×{structure.Basis.Count}");
        var (result, rejection) = RoundAndVerify(p, vars, vars, structure, gram, [], [], SumOfSquaresMargin.None, Rational.One);
        return result ?? NotCertified(SumOfSquaresMargin.None,
            "no rounding of the numerical Gram matrix passed the exact check" + (rejection is null ? "" : $" (last rejection: {rejection})"));
    }

    /// <summary>The half-Newton-polytope Gram basis of p over the variables, after pruning; exposed for independent checks of certificates.</summary>
    internal static ImmutableArray<PolynomialMonomial> GramBasis(SparsePolynomial p, IReadOnlyList<string> variables)
    {
        var vars = variables.ToImmutableArray();
        var structure = GramStructure.Build([.. p.Terms.Keys.Select(m => Exponents(m, vars))], vars);
        return [.. structure.Basis.Select(e => Monomial(e, vars))];
    }

    private static (SumOfSquaresSearchResult? Result, string? Rejection) RoundAndVerify(
        SparsePolynomial p, ImmutableArray<string> vars, ImmutableArray<string> marginVars, GramStructure structure, double[,] gram, IReadOnlyList<MarginCandidate> candidates, double[] weights,
        SumOfSquaresMargin margin, Rational scale)
    {
        var basis = structure.Basis.Select(e => Monomial(e, vars)).ToImmutableArray();
        var n = basis.Length;
        string? lastRejection = null;
        foreach (var d in Denominators)
        {
            var denominator = new Rational(d, 1);
            var roundedWeights = weights.Select(w => Round(Math.Max(0, w), d) / denominator).ToArray();
            var terms = candidates.Select((c, k) => new SumOfSquaresMarginTerm(c.Variable, c.Power, roundedWeights[k] * scale)).ToImmutableArray();
            if (!MarginSatisfied(margin, marginVars, terms)) continue;

            var target = p;
            foreach (var term in terms)
                if (term.Weight != Rational.Zero) target = target.Subtract(SparsePolynomial.FromTerm(MarginMonomial(term), term.Weight));
            var coefficients = target.Terms.ToDictionary(t => Key(Exponents(t.Key, vars)), t => t.Value);
            if (coefficients.Keys.Any(k => !structure.Products.ContainsKey(k))) continue;

            var q = new Rational[n, n];
            for (var a = 0; a < n; a++)
                for (var b = a; b < n; b++)
                {
                    var value = Round(0.5 * (gram[a, b] + gram[b, a]), d) / denominator * scale;
                    q[a, b] = value;
                    q[b, a] = value;
                }
            Project(q, structure, coefficients);
            if (!NearlyPositiveSemidefinite(q)) continue;

            var matrix = new ExactMatrix(n, n, Flatten(q));
            var check = SumOfSquaresCertificate.Verify(target, basis, matrix, vars);
            if (check.Verdict == SumOfSquaresVerdict.Rejected) { lastRejection = check.Detail; continue; }
            var described = Describe(terms.Where(static t => t.Weight != Rational.Zero));
            var detail = described.Length == 0
                ? $"p = zᵀQz with z = [{string.Join(", ", basis.Select(m => Show(m)))}] and Q verified positive semidefinite in exact arithmetic"
                : $"p − ({described}) = zᵀQz with z = [{string.Join(", ", basis.Select(m => Show(m)))}] and Q verified positive semidefinite in exact arithmetic";
            return (new(SumOfSquaresOutcome.Certified, margin, terms, basis, matrix, detail), null);
        }
        return (null, lastRejection);
    }

    /// <summary>
    /// Adds to every Gram entry that produces coefficient μ the share r/N of the residual r = c_μ − Σ Q_ab over the N ordered pairs (a, b) with
    /// z_a·z_b = μ. Each entry belongs to exactly one μ and both triangles receive the same share, so afterwards zᵀQz = p exactly and Q stays symmetric.
    /// </summary>
    private static void Project(Rational[,] q, GramStructure structure, IReadOnlyDictionary<string, Rational> coefficients)
    {
        foreach (var (key, pairs) in structure.Products)
        {
            var sum = Rational.Zero;
            var count = 0;
            foreach (var (a, b) in pairs)
            {
                if (a == b) { sum += q[a, a]; count += 1; }
                else { sum += q[a, b] + q[b, a]; count += 2; }
            }
            var residual = coefficients.GetValueOrDefault(key, Rational.Zero) - sum;
            if (residual == Rational.Zero) continue;
            var share = residual / new Rational(count, 1);
            foreach (var (a, b) in pairs)
            {
                q[a, b] += share;
                if (a != b) q[b, a] += share;
            }
        }
    }

    // ---- joint search for unknown coefficients ------------------------------------------------------------------------------------------------

    /// <summary>
    /// Searches for coefficients u, not all zero, that make every family member pᵢ(u) minus a per-variable margin a sum of squares, as one semidefinite
    /// program. Coefficients that must vanish for a Gram certificate to exist (terms outside the half-Newton-polytope products) are eliminated exactly
    /// first, so every returned candidate satisfies them. The scale of u is fixed by bounding the total trace of the Gram matrices.
    /// </summary>
    internal static CandidateSearchResult SearchCoefficients(IReadOnlyList<LinearPolynomialFamily> families, IReadOnlyList<string> variables, SumOfSquaresProfile? profile = null)
    {
        profile ??= SumOfSquaresProfile.Standard;
        var vars = variables.ToImmutableArray();
        if (families.Count == 0) throw new ArgumentException("At least one polynomial family is needed.", nameof(families));
        var unknowns = families[0].PerUnknown.Length;
        if (unknowns == 0 || families.Any(f => f.PerUnknown.Length != unknowns)) throw new ArgumentException("Every family needs the same positive number of unknowns.", nameof(families));
        if (families.SelectMany(static f => f.PerUnknown).Any(q => Symbols(q).Any(s => !vars.Contains(s, StringComparer.OrdinalIgnoreCase))))
            return new(CandidateSearchOutcome.NotFound, [], "a polynomial has symbols outside the variable list");
        if (vars.Length > profile.MaximumVariables || families.SelectMany(static f => f.PerUnknown).Any(q => q.TotalDegree > profile.MaximumDegree))
            return new(CandidateSearchOutcome.ResourceLimited, [], $"the search allows {profile}");

        // reduction[k] expresses u_k in terms of reduced unknowns w: u = N·w. It starts as the identity.
        var reduction = Enumerable.Range(0, unknowns).Select(k => Enumerable.Range(0, unknowns).Select(j => j == k ? Rational.One : Rational.Zero).ToImmutableArray()).ToList();
        List<(GramStructure Structure, Dictionary<string, Rational[]> Coefficients)> blocks;
        while (true)
        {
            var reduced = reduction[0].Length;
            blocks = [];
            var rows = new List<Rational[]>();
            foreach (var family in families)
            {
                var coefficients = new Dictionary<string, Rational[]>();
                for (var k = 0; k < unknowns; k++)
                    foreach (var (monomial, value) in family.PerUnknown[k].Terms)
                    {
                        var key = Key(Exponents(monomial, vars));
                        if (!coefficients.TryGetValue(key, out var row)) coefficients[key] = row = Zeros(reduced);
                        for (var j = 0; j < reduced; j++) if (reduction[k][j] != Rational.Zero) row[j] += value * reduction[k][j];
                    }
                foreach (var key in coefficients.Where(static c => c.Value.All(static v => v == Rational.Zero)).Select(static c => c.Key).ToList()) coefficients.Remove(key);
                var structure = GramStructure.Build([.. coefficients.Keys.Select(Parse)], vars);
                rows.AddRange(coefficients.Where(c => !structure.Products.ContainsKey(c.Key)).Select(static c => c.Value));
                blocks.Add((structure, coefficients));
            }
            if (rows.Count == 0) break;
            var nullSpace = new ExactMatrix(rows.Count, reduced, rows.SelectMany(static r => r)).NullSpaceBasis();
            if (nullSpace.Length == 0)
                return new(CandidateSearchOutcome.NotFound, [], "only the zero coefficient vector satisfies the exact constraints of a Gram certificate");
            reduction = [.. reduction.Select(row => Enumerable.Range(0, nullSpace.Length)
                .Select(j => Enumerable.Range(0, reduced).Aggregate(Rational.Zero, (s, i) => s + row[i] * nullSpace[j][i])).ToImmutableArray())];
        }

        var reducedCount = reduction[0].Length;
        var constraints = new List<ConstraintBlock>();
        foreach (var (structure, coefficients) in blocks)
        {
            if (structure.Basis.Count == 0) return new(CandidateSearchOutcome.NotFound, [], "a family member has an empty Gram basis");
            if (structure.Basis.Count > profile.MaximumBasisSize)
                return new(CandidateSearchOutcome.ResourceLimited, [], $"a Gram basis has {structure.Basis.Count} monomials; the search allows {profile}");
            if (MarginCandidates(SumOfSquaresMargin.PerVariable, vars, vars, coefficients.Keys, structure) is not { } candidates)
                return new(CandidateSearchOutcome.NotFound, [], MarginUnavailable(SumOfSquaresMargin.PerVariable));
            var magnitude = coefficients.Values.SelectMany(static r => r).Select(ToDouble).Select(Math.Abs).DefaultIfEmpty(1).Max();
            if (magnitude == 0) magnitude = 1;
            var numeric = coefficients.ToDictionary(static c => c.Key, c => c.Value.Select(v => ToDouble(v) / magnitude).ToArray());
            constraints.Add(new ConstraintBlock(structure, numeric, candidates, reducedCount));
        }

        var program = ProgramBuilder.Build(constraints, reducedCount, normalize: true);
        if (program.Problem.VariableCount > profile.MaximumSdpVariables)
            return new(CandidateSearchOutcome.ResourceLimited, [], $"the semidefinite program has {program.Problem.VariableCount} variables; the search allows {profile}");
        var solution = SemidefiniteProgramming.Maximize(program.Problem, SdpOptions.Standard with { MaximumNewtonSteps = profile.MaximumNewtonSteps });
        if (solution.Y is not { } y)
            return new(CandidateSearchOutcome.NotFound, [], $"the semidefinite solver stopped ({solution.Status}: {solution.Diagnostic}) without a candidate");
        if (!(solution.Objective > 0))
            return new(CandidateSearchOutcome.NotFound, [],
                $"the semidefinite solver reported {solution.Status} with largest margin {solution.Objective:G3} ≤ 0, so it suggested no candidate; this does not show that none exists");

        var w = Enumerable.Range(0, reducedCount).Select(i => y[i]).ToArray();
        var u = reduction.Select(row => Enumerable.Range(0, reducedCount).Sum(j => ToDouble(row[j]) * w[j])).ToArray();
        var largest = u.Select(Math.Abs).Max();
        if (!(largest > 0)) return new(CandidateSearchOutcome.NotFound, [], "the semidefinite solver returned the zero coefficient vector");
        var candidatesOut = new List<ImmutableArray<Rational>>();
        foreach (var d in Denominators.Take(17))
        {
            var denominator = new Rational(d, 1);
            var roundedW = w.Select(v => Round(v / largest, d) / denominator).ToArray();
            var exact = reduction.Select(row => Enumerable.Range(0, reducedCount).Aggregate(Rational.Zero, (s, j) => s + row[j] * roundedW[j])).ToImmutableArray();
            if (exact.All(static v => v == Rational.Zero)) continue;
            if (candidatesOut.Any(c => c.SequenceEqual(exact))) continue;
            candidatesOut.Add(exact);
        }
        return new(CandidateSearchOutcome.Candidates, [.. candidatesOut],
            $"the joint semidefinite program reported {solution.Status} with margin {solution.Objective:G3}; {candidatesOut.Count} rounded candidates");
    }

    // ---- shared structure -----------------------------------------------------------------------------------------------------------------------

    private sealed record MarginCandidate(string? Variable, int Power, string Key, int Group);

    /// <summary>The margin terms the program may use, or null when the requested margin cannot be formed for this support.</summary>
    private static List<MarginCandidate>? MarginCandidates(SumOfSquaresMargin margin, ImmutableArray<string> vars, ImmutableArray<string> marginVars, IEnumerable<string> supportKeys,
        GramStructure structure)
    {
        var support = supportKeys.ToHashSet();
        bool Usable(string key) => support.Contains(key) && structure.Products.ContainsKey(key);
        switch (margin)
        {
            case SumOfSquaresMargin.None: return [];
            case SumOfSquaresMargin.Constant:
                var constant = Key(new int[vars.Length]);
                return Usable(constant) ? [new(null, 0, constant, 0)] : null;
            default:
                var result = new List<MarginCandidate>();
                for (var i = 0; i < vars.Length; i++)
                {
                    if (!marginVars.Contains(vars[i], StringComparer.OrdinalIgnoreCase)) continue;
                    var found = false;
                    for (var power = 2; power <= 2 * structure.MaxDegree[i]; power += 2)
                    {
                        var exponents = new int[vars.Length];
                        exponents[i] = power;
                        var key = Key(exponents);
                        if (!Usable(key)) continue;
                        result.Add(new(vars[i], power, key, i));
                        found = true;
                    }
                    if (!found) return null;
                }
                return result;
        }
    }

    private static string MarginUnavailable(SumOfSquaresMargin margin) => margin == SumOfSquaresMargin.Constant
        ? "a strictly positive margin needs a constant term that is a product of basis monomials"
        : "a strictly positive margin needs, for every variable, an even pure power of it among the terms that are products of basis monomials";

    private static bool MarginSatisfied(SumOfSquaresMargin margin, ImmutableArray<string> vars, IReadOnlyList<SumOfSquaresMarginTerm> terms) => margin switch
    {
        SumOfSquaresMargin.None => true,
        SumOfSquaresMargin.Constant => terms.Any(static t => t.Variable is null && t.Weight > Rational.Zero),
        _ => vars.All(v => terms.Any(t => string.Equals(t.Variable, v, StringComparison.OrdinalIgnoreCase) && t.Weight > Rational.Zero)),
    };

    private static PolynomialMonomial MarginMonomial(SumOfSquaresMarginTerm term) =>
        term.Variable is null ? new PolynomialMonomial() : new PolynomialMonomial(new Dictionary<string, int> { [term.Variable] = term.Power });

    /// <summary>The Gram basis of a support and, for every product of two basis monomials, the unordered index pairs (a ≤ b) that produce it.</summary>
    private sealed class GramStructure
    {
        internal required List<int[]> Basis { get; init; }
        internal required Dictionary<string, List<(int A, int B)>> Products { get; init; }
        internal required int[] MaxDegree { get; init; }

        internal static GramStructure Build(IReadOnlyList<int[]> support, ImmutableArray<string> vars)
        {
            var n = vars.Length;
            if (support.Count == 0) return new() { Basis = [], Products = [], MaxDegree = new int[n] };
            var maxDegree = Enumerable.Range(0, n).Select(i => support.Max(e => e[i]) / 2).ToArray();
            var minDegree = Enumerable.Range(0, n).Select(i => (support.Min(e => e[i]) + 1) / 2).ToArray();
            var maxTotal = support.Max(static e => e.Sum()) / 2;
            var minTotal = (support.Min(static e => e.Sum()) + 1) / 2;

            var candidates = new List<int[]>();
            Enumerate(new int[n], 0, minDegree, maxDegree, minTotal, maxTotal, candidates);
            var basis = support.Count + 1 <= LinearProgramming.MaximumVariables && n + 1 <= LinearProgramming.MaximumConstraints
                ? candidates.Where(c => InHull(c, support)).ToList()
                : candidates;

            // A basis monomial whose square is not in the support and is not the product of two other basis monomials must have a zero Gram row.
            var supportKeys = support.Select(Key).ToHashSet();
            var pruned = true;
            while (pruned)
            {
                pruned = false;
                var keys = basis.Select(static b => Key(b)).ToList();
                for (var a = 0; a < basis.Count; a++)
                {
                    var square = Key(Times(basis[a], basis[a]));
                    if (supportKeys.Contains(square)) continue;
                    var crossed = false;
                    for (var b = 0; b < basis.Count && !crossed; b++)
                        for (var c = b + 1; c < basis.Count && !crossed; c++)
                            if (b != a && c != a && Key(Times(basis[b], basis[c])) == square) crossed = true;
                    if (crossed) continue;
                    basis.RemoveAt(a);
                    pruned = true;
                    break;
                }
            }

            var products = new Dictionary<string, List<(int, int)>>();
            for (var a = 0; a < basis.Count; a++)
                for (var b = a; b < basis.Count; b++)
                {
                    var key = Key(Times(basis[a], basis[b]));
                    if (!products.TryGetValue(key, out var list)) products[key] = list = [];
                    list.Add((a, b));
                }
            return new() { Basis = basis, Products = products, MaxDegree = Enumerable.Range(0, n).Select(i => support.Max(e => e[i])).ToArray() };
        }

        private static void Enumerate(int[] current, int index, int[] min, int[] max, int minTotal, int maxTotal, List<int[]> output)
        {
            if (index == current.Length)
            {
                var total = current.Sum();
                if (total >= minTotal && total <= maxTotal) output.Add((int[])current.Clone());
                return;
            }
            for (var e = min[index]; e <= max[index]; e++)
            {
                current[index] = e;
                if (current.Take(index + 1).Sum() > maxTotal) break;
                Enumerate(current, index + 1, min, max, minTotal, maxTotal, output);
            }
            current[index] = 0;
        }

        /// <summary>Whether 2α lies in the convex hull of the support, by an exact feasibility linear program over convex weights.</summary>
        private static bool InHull(int[] alpha, IReadOnlyList<int[]> support)
        {
            var count = support.Count;
            var constraints = new List<LpConstraint>();
            for (var i = 0; i < alpha.Length; i++)
                constraints.Add(new([.. support.Select(s => new Rational(s[i], 1))], LpRelation.Equal, new Rational(2 * alpha[i], 1)));
            constraints.Add(new([.. Enumerable.Repeat(Rational.One, count)], LpRelation.Equal, Rational.One));
            var solution = LinearProgramming.Minimize([.. Enumerable.Repeat(Rational.Zero, count)], constraints);
            // A linear program the solver cannot settle keeps the monomial: a larger basis is still a valid basis.
            return solution.Status != LpStatus.Infeasible;
        }
    }

    /// <summary>One sum-of-squares constraint: its Gram structure, its coefficients (as affine functions of the unknowns: [unknown 0, …] or [constant]) and margins.</summary>
    private sealed record ConstraintBlock(GramStructure Structure, Dictionary<string, double[]> Coefficients, List<MarginCandidate> Margins, int Unknowns);

    /// <summary>
    /// Builds "maximize t" subject to, for each constraint j, Gram_j − tI ⪰ 0 where Gram_j is a particular Gram matrix of the constraint's polynomial minus
    /// its margin plus free directions that keep zᵀ·Gram_j·z fixed; each margin weight ε ≥ 0; for each margin group Σ ε − t ≥ 0; and, when normalizing,
    /// Σ_j trace(Gram_j) ≤ Σ_j size_j. Variables are ordered as unknowns, then per constraint the free Gram directions, then the margin weights, then t.
    /// </summary>
    private sealed class ProgramBuilder
    {
        internal required SdpProblem Problem { get; init; }
        private List<List<(int Variable, int A, int B, double Value)>> _gramTerms = [];
        private List<int> _marginOffsets = [];
        private List<int> _marginCounts = [];

        internal double[,] GramValues(int constraint, ImmutableArray<double> y)
        {
            var terms = _gramTerms[constraint];
            var size = Problem.BlockSizes[constraint];
            var q = new double[size, size];
            foreach (var (variable, a, b, value) in terms)
            {
                var amount = variable < 0 ? value : value * y[variable];
                q[a, b] += amount;
                if (a != b) q[b, a] += amount;
            }
            return q;
        }

        internal double[] MarginValues(int constraint, ImmutableArray<double> y) =>
            [.. Enumerable.Range(_marginOffsets[constraint], _marginCounts[constraint]).Select(i => y[i])];

        /// <summary>The entry that carries a coefficient in the particular Gram matrix: a diagonal pair when one produces the monomial, otherwise the first pair.</summary>
        private static (int A, int B) Representative(List<(int A, int B)> pairs)
        {
            foreach (var pair in pairs) if (pair.A == pair.B) return pair;
            return pairs[0];
        }

        internal static ProgramBuilder Build(IReadOnlyList<ConstraintBlock> constraints, int unknowns, bool normalize)
        {
            var next = unknowns;
            var gramTerms = new List<List<(int, int, int, double)>>();
            foreach (var constraint in constraints)
            {
                var terms = new List<(int, int, int, double)>();
                foreach (var (key, pairs) in constraint.Structure.Products)
                {
                    var representative = Representative(pairs);
                    var weight = representative.A == representative.B ? 1.0 : 2.0;
                    if (constraint.Coefficients.TryGetValue(key, out var affine))
                    {
                        if (constraint.Unknowns == 0) terms.Add((-1, representative.A, representative.B, affine[0] / weight));
                        else for (var k = 0; k < constraint.Unknowns; k++) if (affine[k] != 0) terms.Add((k, representative.A, representative.B, affine[k] / weight));
                    }
                    foreach (var pair in pairs)
                    {
                        if (pair == representative) continue;
                        var pairWeight = pair.A == pair.B ? 1.0 : 2.0;
                        terms.Add((next, pair.A, pair.B, 1.0));
                        terms.Add((next, representative.A, representative.B, -pairWeight / weight));
                        next++;
                    }
                }
                gramTerms.Add(terms);
            }
            var marginOffsets = new List<int>();
            var marginCounts = new List<int>();
            for (var j = 0; j < constraints.Count; j++)
            {
                marginOffsets.Add(next);
                marginCounts.Add(constraints[j].Margins.Count);
                foreach (var margin in constraints[j].Margins)
                {
                    var pairs = constraints[j].Structure.Products[margin.Key];
                    var representative = Representative(pairs);
                    var weight = representative.A == representative.B ? 1.0 : 2.0;
                    gramTerms[j].Add((next, representative.A, representative.B, -1.0 / weight));
                    next++;
                }
            }
            var t = next++;

            var blockSizes = new List<int>();
            var constant = new List<SdpEntry>();
            var coefficients = Enumerable.Range(0, next).Select(static _ => new List<SdpEntry>()).ToArray();
            for (var j = 0; j < constraints.Count; j++)
            {
                var block = blockSizes.Count;
                var size = constraints[j].Structure.Basis.Count;
                blockSizes.Add(size);
                foreach (var (variable, a, b, value) in gramTerms[j])
                {
                    var (row, column) = a >= b ? (a, b) : (b, a);
                    if (variable < 0) constant.Add(new(block, row, column, value));
                    else coefficients[variable].Add(new(block, row, column, value));
                }
                for (var k = 0; k < size; k++) coefficients[t].Add(new(block, k, k, -1));
            }
            for (var j = 0; j < constraints.Count; j++)
            {
                for (var k = 0; k < marginCounts[j]; k++)
                {
                    coefficients[marginOffsets[j] + k].Add(new(blockSizes.Count, 0, 0, 1));
                    blockSizes.Add(1);
                }
                foreach (var group in constraints[j].Margins.Select((m, k) => (m.Group, Index: k)).GroupBy(static g => g.Group))
                {
                    var block = blockSizes.Count;
                    blockSizes.Add(1);
                    foreach (var (_, index) in group) coefficients[marginOffsets[j] + index].Add(new(block, 0, 0, 1));
                    coefficients[t].Add(new(block, 0, 0, -1));
                }
            }
            if (normalize)
            {
                var block = blockSizes.Count;
                blockSizes.Add(1);
                constant.Add(new(block, 0, 0, constraints.Sum(static c => c.Structure.Basis.Count)));
                // The bound covers the Gram matrices before the margins are subtracted. Counting the margins too would leave the direction that raises
                // a coefficient and its margin together unbounded; without them, trace(Gram_j) ≥ 0 bounds every margin that sits on a diagonal entry by Σ size_j.
                var trace = new Dictionary<int, double>();
                var firstMargin = marginOffsets.Count > 0 ? marginOffsets[0] : t;
                for (var j = 0; j < constraints.Count; j++)
                    foreach (var (variable, a, b, value) in gramTerms[j])
                        if (a == b && variable >= 0 && variable < firstMargin) trace[variable] = trace.GetValueOrDefault(variable) + value;
                foreach (var (variable, value) in trace)
                    if (value != 0) coefficients[variable].Add(new(block, 0, 0, -value));
            }
            var objective = new double[next];
            objective[t] = 1;
            var problem = new SdpProblem([.. blockSizes], [.. constant], [.. coefficients.Select(static c => c.ToImmutableArray())], [.. objective]);
            return new ProgramBuilder { Problem = problem, _gramTerms = gramTerms, _marginOffsets = marginOffsets, _marginCounts = marginCounts };
        }
    }

    // ---- small helpers ------------------------------------------------------------------------------------------------------------------------

    private static SumOfSquaresSearchResult NotCertified(SumOfSquaresMargin margin, string detail) => new(SumOfSquaresOutcome.NotCertified, margin, [], [], null, detail);
    private static SumOfSquaresSearchResult Limited(SumOfSquaresMargin margin, string detail) => new(SumOfSquaresOutcome.ResourceLimited, margin, [], [], null, detail);

    private static List<string> Symbols(SparsePolynomial p) => [.. p.Terms.Keys.SelectMany(static m => m.Exponents.Keys).Distinct(StringComparer.OrdinalIgnoreCase)];

    private static int[] Exponents(PolynomialMonomial monomial, ImmutableArray<string> vars)
    {
        var e = new int[vars.Length];
        foreach (var (name, power) in monomial.Exponents)
            for (var i = 0; i < vars.Length; i++)
                if (string.Equals(vars[i], name, StringComparison.OrdinalIgnoreCase)) e[i] = power;
        return e;
    }

    private static PolynomialMonomial Monomial(int[] exponents, ImmutableArray<string> vars) =>
        new(Enumerable.Range(0, vars.Length).Where(i => exponents[i] != 0).ToDictionary(i => vars[i], i => exponents[i]));

    private static string Key(int[] exponents) => string.Join(",", exponents);
    private static int[] Parse(string key) => [.. key.Split(',').Select(int.Parse)];
    private static int[] Times(int[] a, int[] b) => [.. a.Zip(b, static (x, y) => x + y)];
    private static Rational[] Zeros(int n) => [.. Enumerable.Repeat(Rational.Zero, n)];

    private static Rational Round(double value, int denominator) => new(new BigInteger(Math.Round(value * denominator)), BigInteger.One);

    private static double ToDouble(Rational value) => value.ToDouble();
    private static Rational Abs(Rational value) => value.Numerator.Sign < 0 ? -value : value;

    private static IEnumerable<Rational> Flatten(Rational[,] q)
    {
        for (var i = 0; i < q.GetLength(0); i++) for (var j = 0; j < q.GetLength(1); j++) yield return q[i, j];
    }

    /// <summary>A floating-point screen before the exact check: it only skips matrices that are clearly indefinite, never accepts anything.</summary>
    private static bool NearlyPositiveSemidefinite(Rational[,] q)
    {
        var n = q.GetLength(0);
        var data = new double[n * n];
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) data[i * n + j] = ToDouble(q[i, j]);
        if (data.Any(static v => !double.IsFinite(v))) return true;
        var eigen = DenseSpectral.SymmetricEigenSystem(new DenseMatrix(n, n, data));
        if (!eigen.IsOk || eigen.Value is null) return true;
        var scale = Math.Max(1, data.Max(Math.Abs));
        return eigen.Value.Values.Min() >= -1e-9 * scale;
    }

    private static string Show(string key, ImmutableArray<string> vars) => Show(Monomial(Parse(key), vars));
    private static string Show(PolynomialMonomial monomial) => Ui.ReadableMathFormatter.Format(SparsePolynomial.FromTerm(monomial, Rational.One).ToDisplayExpression());

    private static string Describe(IEnumerable<SumOfSquaresMarginTerm> terms) =>
        string.Join(" + ", terms.Select(static t => t.Variable is null ? t.Weight.ToString() : $"{t.Weight}·{t.Variable}^{t.Power}"));
}
