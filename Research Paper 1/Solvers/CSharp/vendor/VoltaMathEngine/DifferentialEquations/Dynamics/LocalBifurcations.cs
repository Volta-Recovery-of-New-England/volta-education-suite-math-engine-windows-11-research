using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.DifferentialEquations.Dynamics;

internal enum BifurcationKind
{
    Fold,
    Transcritical,
    Pitchfork,
    Hopf,
    /// <summary>
    /// A double zero eigenvalue with a single eigenvector and nonzero quadratic normal-form coefficients a and b. The point has codimension two, so
    /// the transversality of a two-parameter unfolding is not checked from a one-parameter family and the classification is never generic.
    /// </summary>
    BogdanovTakens,
    /// <summary>A genericity coefficient is zero or its sign could not be decided, or the spectrum is more degenerate than a codimension-one point.</summary>
    DegenerateOrHigherCodimension,
    /// <summary>The equilibrium is hyperbolic, so no local bifurcation happens there.</summary>
    Hyperbolic,
    /// <summary>No classification: the input was refused or a declaration did not hold.</summary>
    Unclassified,
}

internal enum BifurcationCriticality { NotApplicable, Supercritical, Subcritical, Undecided }

/// <summary>
/// Structure the caller asserts about the family, which every classification verifies exactly before using. A trivial branch means F(0, μ) ≡ 0. A
/// reflection is the diagonal matrix S = diag(±1) with F(Sx, μ) = S·F(x, μ) for every x and μ.
/// </summary>
internal sealed record BifurcationDeclaration(bool TrivialBranch, ImmutableArray<int> Reflection)
{
    internal static BifurcationDeclaration None { get; } = new(false, []);
    internal static BifurcationDeclaration TrivialBranchAtOrigin { get; } = new(true, []);
    internal static BifurcationDeclaration Symmetric(params int[] diagonal) => new(false, [.. diagonal]);
    internal bool HasReflection => !Reflection.IsDefaultOrEmpty;
    internal bool IsNone => !TrivialBranch && !HasReflection;
}

/// <summary>A point found by the symbolic location routes. Values are exact solver output; rationals are also given as <see cref="Rational"/>.</summary>
internal sealed record LocatedPoint(
    string Parameter,
    ExpressionNode ParameterExpression,
    Rational? ParameterValue,
    double ParameterApproximation,
    ImmutableArray<ExpressionNode> StateExpressions,
    ImmutableArray<Rational?> ExactState,
    ImmutableArray<double> ApproximateState,
    string Note)
{
    internal bool IsRational => ParameterValue is not null && ExactState.All(static v => v is not null);
    internal Rational[] RationalState => [.. ExactState.Select(static v => v!.Value)];
}

/// <summary>The outcome of a symbolic location route.</summary>
/// <param name="Complete">True only when the solver proved that the list of points is complete.</param>
/// <param name="Excluded">Solutions of the defining system rejected by an exact or stated filter, such as neutral saddles for the Hopf route.</param>
internal sealed record BifurcationLocation(
    string Route,
    DynamicsDisposition Disposition,
    AmpStatus Status,
    bool Complete,
    ImmutableArray<LocatedPoint> Points,
    ImmutableArray<LocatedPoint> Excluded,
    ImmutableArray<DynamicsCondition> Conditions,
    string Detail);

/// <summary>A named coefficient. <see cref="Exact"/> or <see cref="Surd"/> is set when the value is exact; <see cref="Sign"/> is null when undecided.</summary>
internal sealed record BifurcationCoefficient(string Name, Rational? Exact, SurdReal? Surd, double Approximation, int? Sign, AmpStatus Status);

/// <param name="Candidate">The family suggested by the spectrum: Fold for a simple zero eigenvalue, Hopf for a simple imaginary pair.</param>
/// <param name="Generic">
/// True only when every genericity and transversality condition was computed and has a known nonzero sign. A sign known only in floating point counts
/// here, so the flag is the same as for the proven case, but the disposition is then Unverified rather than Proven.
/// </param>
/// <param name="Disposition">
/// Proven when every condition was decided by an exact or certified route; Unverified, with the family label and criticality kept, when the label rests
/// on conditions that hold only numerically.
/// </param>
/// <param name="Status">
/// The weakest status among the computed conditions. Conditions whose provider is missing were not computed and do not enter it. An Unverified
/// classification has status Formal, because nothing about the label was proven.
/// </param>
internal sealed record BifurcationClassification(
    BifurcationKind Kind,
    BifurcationKind Candidate,
    BifurcationCriticality Criticality,
    bool Generic,
    DynamicsDisposition Disposition,
    AmpStatus Status,
    ImmutableArray<DynamicsCondition> Conditions,
    ImmutableArray<BifurcationCoefficient> Coefficients,
    string Detail)
{
    internal BifurcationCoefficient? Coefficient(string name) => Coefficients.FirstOrDefault(c => c.Name == name);

    internal static BifurcationClassification Refused(string detail, params DynamicsCondition[] conditions) =>
        new(BifurcationKind.Unclassified, BifurcationKind.Unclassified, BifurcationCriticality.NotApplicable, false, DynamicsDisposition.Refused,
            AmpStatus.Exact, [.. conditions], [], detail);
}

/// <summary>
/// Codimension-one local bifurcations of equilibria of a polynomial family F(x, μ). Location is symbolic: the defining systems go to the exact
/// system solver and its completeness is reported unchanged. Classification at a rational point is exact (except the first Lyapunov coefficient in
/// dimension three and higher); at an irrational point the location stays exact and the coefficients come from the double-precision route. A label
/// that rests on a double-precision sign is kept but reported Unverified, because floating-point agreement is not a proof.
/// </summary>
internal static class LocalBifurcations
{
    internal const string Lambda = "λ";
    private static readonly Rational Half = new(1, 2);
    private static readonly Rational Sixth = new(1, 6);
    private static readonly Rational Three = new(3, 1);

    // ---- symbolic linear algebra on polynomial matrices ----

    /// <summary>Coefficients c₀ … cₙ of det(λI − A), constant term first and cₙ = 1, as polynomials in the entries' symbols.</summary>
    internal static SparsePolynomial[] CharacteristicCoefficients(SparsePolynomial[,] a)
    {
        var n = a.GetLength(0);
        var shifted = new SparsePolynomial[n, n];
        var lambda = PolynomialVectorField.Variable(Lambda);
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
                shifted[i, j] = i == j ? lambda.Subtract(a[i, j]) : a[i, j].Scale(-Rational.One);
        if (!SymbolicMatrixAlgebra.TryPolynomialDeterminant(shifted, out var determinant, out var diagnostic))
            throw new ArgumentException($"The characteristic polynomial could not be formed exactly: {diagnostic}");
        return [.. Enumerable.Range(0, n + 1).Select(k => determinant.CoefficientOf(Lambda, k))];
    }

    /// <summary>
    /// The bialternate product 2A⊙I on pairs (p, q) with p &gt; q. Its eigenvalues are the sums λᵢ + λⱼ for i &lt; j, so its determinant vanishes
    /// exactly when two eigenvalues of A sum to zero: an imaginary pair, a real pair ±κ (a neutral saddle) or a double zero.
    /// </summary>
    internal static SparsePolynomial[,] Bialternate(SparsePolynomial[,] a)
    {
        var n = a.GetLength(0);
        var pairs = new List<(int P, int Q)>();
        for (var p = 1; p < n; p++)
            for (var q = 0; q < p; q++) pairs.Add((p, q));
        var m = pairs.Count;
        var result = new SparsePolynomial[m, m];
        for (var row = 0; row < m; row++)
            for (var column = 0; column < m; column++)
            {
                var (p, q) = pairs[row];
                var (r, s) = pairs[column];
                result[row, column] =
                    r == p && s == q ? a[p, p].Add(a[q, q]) :
                    r == p ? a[q, s] :
                    s == q ? a[p, r] :
                    r == q ? a[p, s].Scale(-Rational.One) :
                    s == p ? a[q, r].Scale(-Rational.One) :
                    SparsePolynomial.Zero;
            }
        return result;
    }

    // ---- location ----

    /// <summary>Folds and other zero-eigenvalue points: F = 0 and det DₓF = 0, solved exactly for the parameter and the state.</summary>
    internal static BifurcationLocation LocateFolds(PolynomialVectorField field, string parameter)
    {
        ArgumentNullException.ThrowIfNull(field);
        if (ResolveParameter(field, parameter, out var mu) is { } refusal) return RefusedLocation("fold", refusal);
        if (!SymbolicMatrixAlgebra.TryPolynomialDeterminant(field.Jacobian(), out var determinant, out var diagnostic))
            return RefusedLocation("fold", $"det DₓF could not be formed exactly: {diagnostic}");
        return Locate("fold: F = 0 and det DₓF = 0", field, mu, [.. field.Components, determinant], null);
    }

    /// <summary>
    /// Hopf points: F = 0 with trace A = 0 (n = 2), c₂c₁ − c₀ = 0 (n = 3) or det(2A⊙I) = 0 (n = 4), where det(λI − A) = λⁿ + … + c₁λ + c₀.
    /// Solutions where ω² is not positive are excluded as neutral saddles; ω² is det A, c₁, and c₁/c₃ respectively.
    /// </summary>
    internal static BifurcationLocation LocateHopf(PolynomialVectorField field, string parameter)
    {
        ArgumentNullException.ThrowIfNull(field);
        if (ResolveParameter(field, parameter, out var mu) is { } refusal) return RefusedLocation("hopf", refusal);
        var n = field.Dimension;
        if (n < 2) return RefusedLocation("hopf", "a Hopf point needs at least two state variables");
        if (n > 4) return RefusedLocation("hopf", "the symbolic Hopf route is built for at most four state variables");
        var jacobian = field.Jacobian();
        var c = CharacteristicCoefficients(jacobian);
        SparsePolynomial test;
        string route;
        switch (n)
        {
            case 2:
                test = jacobian[0, 0].Add(jacobian[1, 1]);
                route = "hopf: F = 0 and trace A = 0, keeping det A > 0";
                break;
            case 3:
                test = c[2].Multiply(c[1]).Subtract(c[0]);
                route = "hopf: F = 0 and c₂c₁ − c₀ = 0, keeping c₁ > 0";
                break;
            default:
                if (!SymbolicMatrixAlgebra.TryPolynomialDeterminant(Bialternate(jacobian), out test, out var diagnostic))
                    return RefusedLocation("hopf", $"det(2A⊙I) could not be formed exactly: {diagnostic}");
                route = "hopf: F = 0 and det(2A⊙I) = 0, keeping ω² = c₁/c₃ > 0 with ω⁴ − c₂ω² + c₀ = 0";
                break;
        }
        return Locate(route, field, mu, [.. field.Components, test], point => HopfFilter(n, c, point, field.Variables));
    }

    /// <summary>
    /// Pseudo-arclength continuation of the equilibrium branch through the start, from <paramref name="startParameter"/> towards
    /// <paramref name="endParameter"/>. Folds, branch points and Hopf points found on the way are the located points (numerical); neutral saddles are
    /// excluded. The list is never claimed complete.
    /// </summary>
    internal static BifurcationLocation ContinueNumerically(PolynomialVectorField field, string parameter, IReadOnlyList<double> start, double startParameter,
        double endParameter, ContinuationSettings? settings = null)
    {
        ArgumentNullException.ThrowIfNull(field);
        ArgumentNullException.ThrowIfNull(start);
        return NumericalBifurcations.Continue(field, parameter, start, startParameter, endParameter, settings);
    }

    /// <summary>Newton refinement of an approximate fold or Hopf point, the kind chosen from the spectrum at the guess.</summary>
    internal static BifurcationLocation RefineNumerically(PolynomialVectorField field, string parameter, IReadOnlyList<double> guess, double guessParameter)
    {
        ArgumentNullException.ThrowIfNull(field);
        ArgumentNullException.ThrowIfNull(guess);
        return NumericalBifurcations.Refine(field, parameter, guess, guessParameter);
    }

    /// <summary>Newton refinement of an approximate point of the stated kind (fold or Hopf) on its minimally extended defining system.</summary>
    internal static BifurcationLocation RefineNumerically(PolynomialVectorField field, string parameter, IReadOnlyList<double> guess, double guessParameter, SpecialPointKind kind)
    {
        ArgumentNullException.ThrowIfNull(field);
        ArgumentNullException.ThrowIfNull(guess);
        return NumericalBifurcations.Refine(field, parameter, guess, guessParameter, kind);
    }

    private static string? ResolveParameter(PolynomialVectorField field, string parameter, out string mu)
    {
        mu = parameter;
        if (string.IsNullOrWhiteSpace(parameter)) return "the bifurcation parameter must be named";
        if (field.Variables.Contains(parameter, StringComparer.OrdinalIgnoreCase)) return $"{parameter} is a state variable, not a parameter";
        var others = field.Parameters.Where(p => !p.Equals(parameter, StringComparison.OrdinalIgnoreCase)).ToList();
        if (others.Count > 0) return $"every parameter other than {parameter} must have a rational value; unsubstituted: {string.Join(", ", others)}";
        mu = field.Parameters.FirstOrDefault(p => p.Equals(parameter, StringComparison.OrdinalIgnoreCase)) ?? parameter;
        return null;
    }

    private static string LowerFirst(string text) =>
        text.Length > 1 && char.IsUpper(text[0]) && !char.IsUpper(text[1]) ? char.ToLowerInvariant(text[0]) + text[1..] : text;

    private static string SolverWords(SolveStatus status, SolutionCompleteness completeness) => status switch
    {
        SolveStatus.Partial => "the solver found some solutions but did not prove it found them all",
        SolveStatus.Unsupported => "the system solver cannot solve these equations",
        SolveStatus.ProviderUnavailable => "the system solver needs an engine that is not registered",
        _ => completeness switch
        {
            SolutionCompleteness.ProvenComplete => "the system solver proved its list complete",
            SolutionCompleteness.CompleteWithinDeclaredFiniteDomain => "the system solver's list is complete within the declared domain",
            SolutionCompleteness.SearchLimited => "the system solver searched a limited region",
            SolutionCompleteness.LocalOnly => "the system solver found local solutions only",
            _ => "the system solver did not decide whether its list is complete",
        },
    };

    private static BifurcationLocation RefusedLocation(string route, string detail) =>
        new(route, DynamicsDisposition.Refused, AmpStatus.Exact, false, [], [], [], detail);

    private sealed record FilterOutcome(bool Keep, AmpStatus Status, string Note);

    private static BifurcationLocation Locate(string route, PolynomialVectorField field, string mu, IReadOnlyList<SparsePolynomial> equations,
        Func<LocatedPoint, FilterOutcome>? filter)
    {
        ExpressionNode? relation = null;
        foreach (var equation in equations)
        {
            var node = new BinaryExpression("=", equation.ToExpression(), LiteralExpression.Integer(0));
            relation = relation is null ? node : new BinaryExpression("and", relation, node);
        }
        var targets = new List<string> { mu };
        targets.AddRange(field.Variables);
        var result = SystemSolver.Solve(new SolverRequest(relation!, targets));
        var solverNote = SolverWords(result.Status, result.Completeness) +
                         (result.CompletenessNote is { } note ? $": {LowerFirst(note.TrimEnd('.'))}" : "") + (result.FallbackReason is { } reason ? $"; {reason}" : "");
        switch (result.Status)
        {
            case SolveStatus.ProviderUnavailable:
            {
                var missing = DynamicsCondition.Missing(route, result.ProviderId!, solverNote);
                return NumericalFallback(new(route, DynamicsDisposition.ProviderMissing, AmpStatus.Formal, false, [], [], [missing], solverNote), field, mu, equations, filter);
            }
            case SolveStatus.Unsupported:
            {
                var limited = result.FallbackReason?.Contains("larger resultant", StringComparison.OrdinalIgnoreCase) == true;
                var disposition = limited ? DynamicsDisposition.ResourceLimited : DynamicsDisposition.Unknown;
                return NumericalFallback(new(route, disposition, AmpStatus.Exact, false, [], [],
                    [new DynamicsCondition(route, disposition, AmpStatus.Exact, "system-solver", solverNote)], solverNote), field, mu, equations, filter);
            }
        }

        var points = new List<LocatedPoint>();
        var excluded = new List<LocatedPoint>();
        var status = AmpStatus.Exact;
        if (result.Solutions is TupleSolutionSet tuples)
        {
            foreach (var tuple in tuples.Tuples)
            {
                var point = ToPoint(tuples.Unknowns, tuple, mu, field.Variables);
                if (filter is null) { points.Add(point); continue; }
                var outcome = filter(point);
                status = AmpStatusRules.Weakest(status, outcome.Status);
                (outcome.Keep ? points : excluded).Add(point with { Note = outcome.Note });
            }
        }
        // Only isolated points or the empty set can be a complete answer; a universal set or a parametric family means the solutions are not isolated.
        var isolated = result.Solutions is TupleSolutionSet or EmptySolutionSet;
        var complete = isolated && result.ClaimsAllSolutions;
        var disposition2 = complete ? DynamicsDisposition.Proven : DynamicsDisposition.Unknown;
        var detail = $"{solverNote}; " + (isolated
            ? $"{points.Count} point(s) kept, {excluded.Count} excluded"
            : $"the solutions are not isolated points ({result.Solutions.GetType().Name}), so no point is reported");
        return new(route, disposition2, status, complete, [.. points], [.. excluded],
            [new DynamicsCondition(route, disposition2, status, "system-solver", detail)], detail);
    }

    /// <summary>
    /// When the exact solver cannot finish, the same defining system is scanned numerically. Points the scan finds are reported with the exact
    /// route's condition kept, so a missing provider or an unsupported system stays visible; the list is never complete. With no point found the
    /// exact route's outcome is returned unchanged apart from the scan's note.
    /// </summary>
    private static BifurcationLocation NumericalFallback(BifurcationLocation exact, PolynomialVectorField field, string mu, IReadOnlyList<SparsePolynomial> equations,
        Func<LocatedPoint, FilterOutcome>? filter)
    {
        var unknowns = new List<string> { mu };
        unknowns.AddRange(field.Variables);
        var scan = BifurcationScan.Scan(equations, unknowns);
        var scanCondition = new DynamicsCondition("numerical scan of the defining system", DynamicsDisposition.Unknown, AmpStatus.Numerical,
            "multi-start damped Newton", scan.Detail);
        if (scan.Roots.Count == 0)
            return exact with { Conditions = [.. exact.Conditions, scanCondition], Detail = $"{exact.Detail}; numerical fallback: {scan.Detail}" };

        var points = new List<LocatedPoint>();
        var excluded = new List<LocatedPoint>();
        var status = AmpStatus.Exact;
        foreach (var root in scan.Roots)
        {
            LocatedPoint point;
            if (root.Exact is { } q)
            {
                point = new(mu, VoltaMathEngine.Calculus.Ex.Rat(q[0]), q[0], ExactMatrix.ToDouble(q[0]), [.. q[1..].Select(VoltaMathEngine.Calculus.Ex.Rat)],
                    [.. q[1..].Select(static v => (Rational?)v)], [.. q[1..].Select(ExactMatrix.ToDouble)], "");
            }
            else
            {
                status = AmpStatusRules.Weakest(status, AmpStatus.Numerical);
                ExpressionNode Approximate(double v) => new NumericValueExpression(NumericValue.Approximate(v));
                point = new(mu, Approximate(root.Values[0]), null, root.Values[0], [.. root.Values[1..].Select(Approximate)],
                    [.. root.Values[1..].Select(static _ => (Rational?)null)], [.. root.Values[1..]], "");
            }
            var origin = root.Exact is null
                ? $"found by the numerical scan (residual {root.Residual:G3})"
                : "found by the numerical scan and confirmed exactly: every defining equation vanishes at this rational point";
            if (filter is null) { points.Add(point with { Note = origin }); continue; }
            var outcome = filter(point);
            status = AmpStatusRules.Weakest(status, outcome.Status);
            (outcome.Keep ? points : excluded).Add(point with { Note = $"{origin}; {outcome.Note}" });
        }
        var detail = $"{exact.Detail}; numerical fallback: {scan.Detail}; {points.Count} point(s) kept, {excluded.Count} excluded";
        return new(exact.Route, DynamicsDisposition.Unknown, status, false, [.. points], [.. excluded], [.. exact.Conditions, scanCondition], detail);
    }

    private static LocatedPoint ToPoint(ImmutableArray<string> unknowns, SolutionTuple tuple, string mu, ImmutableArray<string> variables)
    {
        SolutionEntry Entry(string name) => tuple.Values[unknowns.IndexOf(unknowns.First(u => u.Equals(name, StringComparison.OrdinalIgnoreCase)))];
        static (Rational? Exact, double Approximation) Value(SolutionEntry entry)
        {
            if (VoltaMathEngine.Calculus.Ex.TryRational(entry.Value, out var exact)) return (exact, ExactMatrix.ToDouble(exact));
            return (null, entry.Approximation ?? entry.Algebraic?.Approximate() ?? double.NaN);
        }
        var parameter = Entry(mu);
        var (parameterValue, parameterApproximation) = Value(parameter);
        var state = variables.Select(Entry).ToList();
        var values = state.Select(Value).ToList();
        return new(mu, parameter.Value, parameterValue, parameterApproximation, [.. state.Select(static e => e.Value)],
            [.. values.Select(static v => v.Exact)], [.. values.Select(static v => v.Approximation)], "");
    }

    /// <summary>A polynomial at a located point: exact when the point is rational or the radical value collapses to a rational, otherwise a double.</summary>
    private static (Rational? Exact, double Approximation) EvaluateAt(SparsePolynomial polynomial, LocatedPoint point, IReadOnlyList<string> variables)
    {
        var doubles = new Dictionary<string, double>(StringComparer.OrdinalIgnoreCase) { [point.Parameter] = point.ParameterApproximation };
        for (var k = 0; k < variables.Count; k++) doubles[variables[k]] = point.ApproximateState[k];
        var approximation = PolynomialVectorField.EvaluateDouble(polynomial, doubles);
        if (point.IsRational)
        {
            var exactValues = new Dictionary<string, Rational>(StringComparer.OrdinalIgnoreCase) { [point.Parameter] = point.ParameterValue!.Value };
            for (var k = 0; k < variables.Count; k++) exactValues[variables[k]] = point.ExactState[k]!.Value;
            return (PolynomialVectorField.Evaluate(polynomial, exactValues), approximation);
        }
        var expressions = new Dictionary<string, ExpressionNode>(StringComparer.OrdinalIgnoreCase) { [point.Parameter] = point.ParameterExpression };
        for (var k = 0; k < variables.Count; k++) expressions[variables[k]] = point.StateExpressions[k];
        var radical = RadicalSum.TryFrom(SymbolicEngine.Substitute(polynomial.ToExpression(), expressions));
        return (radical is { IsRational: true } ? radical.RationalPart : null, approximation);
    }

    private sealed record OmegaSquared(Rational? Exact, double Approximation, bool Excluded, bool Undetermined, string Note);

    /// <summary>ω² at a candidate: det A for n = 2, c₁ for n = 3, c₁/c₃ for n = 4 together with the real-part equation ω⁴ − c₂ω² + c₀ = 0.</summary>
    private static OmegaSquared OmegaSquaredAt(int n, SparsePolynomial[] c, LocatedPoint point, IReadOnlyList<string> variables)
    {
        (Rational? Exact, double Approximation) At(SparsePolynomial p) => EvaluateAt(p, point, variables);
        if (n == 2) { var d = At(c[0]); return new(d.Exact, d.Approximation, false, false, $"ω² = det A = {Show(d)}"); }
        if (n == 3) { var c1 = At(c[1]); return new(c1.Exact, c1.Approximation, false, false, $"ω² = c₁ = {Show(c1)}"); }
        var (k0, k1, k2, k3) = (At(c[0]), At(c[1]), At(c[2]), At(c[3]));
        if (k0.Exact is { } e0 && k1.Exact is { } e1 && k2.Exact is { } e2 && k3.Exact is { } e3)
        {
            if (e3 == Rational.Zero) return new(null, double.NaN, false, true, "c₃ = 0, so ω² is not determined by c₁/c₃");
            var w2 = e1 / e3;
            if (w2 * w2 - e2 * w2 + e0 != Rational.Zero)
                return new(w2, ExactMatrix.ToDouble(w2), true, false, $"ω² = c₁/c₃ = {w2} but ω⁴ − c₂ω² + c₀ ≠ 0, so the zero of det(2A⊙I) is not an imaginary pair");
            return new(w2, ExactMatrix.ToDouble(w2), false, false, $"ω² = c₁/c₃ = {w2}");
        }
        var scale = Math.Max(1, Math.Abs(k3.Approximation));
        if (Math.Abs(k3.Approximation) < 1e-12 * scale) return new(null, double.NaN, false, true, "c₃ is numerically zero, so ω² is not determined by c₁/c₃");
        var approximate = k1.Approximation / k3.Approximation;
        var residual = approximate * approximate - k2.Approximation * approximate + k0.Approximation;
        var tolerance = 1e-9 * (approximate * approximate + Math.Abs(k2.Approximation * approximate) + Math.Abs(k0.Approximation) + 1);
        return Math.Abs(residual) > tolerance
            ? new(null, approximate, true, false, $"ω² ≈ {approximate:R} but ω⁴ − c₂ω² + c₀ ≈ {residual:E3}, so the zero is not an imaginary pair")
            : new(null, approximate, false, false, $"ω² ≈ {approximate:R}");
    }

    private static string Show((Rational? Exact, double Approximation) value) => value.Exact?.ToString() ?? $"≈ {value.Approximation:R}";

    private static FilterOutcome HopfFilter(int n, SparsePolynomial[] c, LocatedPoint point, IReadOnlyList<string> variables)
    {
        var w = OmegaSquaredAt(n, c, point, variables);
        var status = w.Exact is null && !double.IsNaN(w.Approximation) ? AmpStatus.Numerical : AmpStatus.Exact;
        if (w.Excluded) return new(false, status, w.Note);
        if (w.Undetermined) return new(true, status, w.Note + "; classification decides");
        if (w.Exact is { } exact)
            return exact > Rational.Zero ? new(true, AmpStatus.Exact, w.Note) : new(false, AmpStatus.Exact, w.Note + " ≤ 0: a neutral saddle, not a Hopf point");
        var tolerance = 1e-9 * Math.Max(1, Math.Abs(w.Approximation));
        if (w.Approximation > tolerance) return new(true, AmpStatus.Numerical, w.Note);
        if (w.Approximation < -tolerance) return new(false, AmpStatus.Numerical, w.Note + " < 0: a neutral saddle, not a Hopf point");
        return new(true, AmpStatus.Numerical, w.Note + "; the sign of ω² is undecided");
    }

    // ---- classification ----

    /// <summary>Classifies a located point: exactly when it is rational, otherwise through the double-precision route with the exact ω² when known.</summary>
    internal static BifurcationClassification Classify(PolynomialVectorField field, string parameter, LocatedPoint point, BifurcationDeclaration? declaration = null)
    {
        ArgumentNullException.ThrowIfNull(field);
        ArgumentNullException.ThrowIfNull(point);
        if (point.IsRational) return Classify(field, parameter, point.ParameterValue!.Value, point.RationalState, declaration);
        if (ResolveParameter(field, parameter, out var mu) is { } refusal) return BifurcationClassification.Refused(refusal);
        if (double.IsNaN(point.ParameterApproximation) || point.ApproximateState.Any(double.IsNaN))
            return BifurcationClassification.Refused("the located point has no numerical approximation");
        double? omegaSquared = null;
        if (field.Dimension is >= 2 and <= 4)
        {
            var w = OmegaSquaredAt(field.Dimension, CharacteristicCoefficients(field.Jacobian()), point with { Parameter = mu }, field.Variables);
            if (!w.Excluded && !w.Undetermined && w.Approximation > 0) omegaSquared = w.Exact is { } exact ? ExactMatrix.ToDouble(exact) : w.Approximation;
        }
        var result = ClassifyNumerically(field, mu, point.ParameterApproximation, point.ApproximateState, declaration, omegaSquared);
        return result with { Detail = "location exact, coefficients numerical; " + result.Detail };
    }

    /// <summary>Exact classification at a rational equilibrium of the family at a rational parameter value.</summary>
    internal static BifurcationClassification Classify(PolynomialVectorField field, string parameter, Rational parameterValue, IReadOnlyList<Rational> state,
        BifurcationDeclaration? declaration = null)
    {
        ArgumentNullException.ThrowIfNull(field);
        ArgumentNullException.ThrowIfNull(state);
        declaration ??= BifurcationDeclaration.None;
        if (ResolveParameter(field, parameter, out var mu) is { } refusal) return BifurcationClassification.Refused(refusal);
        var n = field.Dimension;
        if (state.Count != n) return BifurcationClassification.Refused("the point needs one coordinate per state variable");
        var at = field.WithValues(new Dictionary<string, Rational>(StringComparer.OrdinalIgnoreCase) { [mu] = parameterValue });
        if (at.EvaluateAt(state) is not { } residual || residual.Any(static v => v != Rational.Zero))
            return BifurcationClassification.Refused($"the point is not an equilibrium at {mu} = {parameterValue}");
        var values = field.Point(state);
        values[mu] = parameterValue;
        var tensors = VectorFieldDerivatives.Exact(at, at.Point(state))!;
        var a = at.JacobianAt(state)!;
        var characteristic = a.CharacteristicPolynomial();
        if (!characteristic.IsOk) return BifurcationClassification.Refused("the characteristic polynomial could not be formed: " + characteristic.Diagnostic);
        var chi = characteristic.Value;
        var fmu = new Rational[n];
        var amu = new Rational[n, n];
        for (var i = 0; i < n; i++)
        {
            var di = field.Components[i].Derivative(mu);
            fmu[i] = PolynomialVectorField.Evaluate(di, values)!.Value;
            for (var j = 0; j < n; j++) amu[i, j] = PolynomialVectorField.Evaluate(di.Derivative(field.Variables[j]), values)!.Value;
        }

        var zeroMultiplicity = chi.TakeWhile(static c => c == Rational.Zero).Count();
        var (pairs, axisComplete) = ImaginaryAxis(chi);
        var pairCount = pairs.Sum(static r => r.Multiplicity);
        var spectrum = $"det(λI − A) has coefficients [{string.Join(", ", chi)}] (constant first); zero eigenvalue of multiplicity {zeroMultiplicity}; " +
                       $"{pairCount} nonzero imaginary pair(s)";
        var spectrumCondition = new DynamicsCondition("spectrum on the imaginary axis", axisComplete ? DynamicsDisposition.Proven : DynamicsDisposition.Unknown,
            AmpStatus.Exact, "gcd of Re and Im of det(iωI − A)", spectrum);
        if (!axisComplete)
            return new(BifurcationKind.Unclassified, BifurcationKind.Unclassified, BifurcationCriticality.NotApplicable, false, DynamicsDisposition.Unknown,
                AmpStatus.Exact, [spectrumCondition], [], "the eigenvalues on the imaginary axis could not be isolated; " + spectrum);

        if (zeroMultiplicity == 0 && pairCount == 0)
            return new(BifurcationKind.Hyperbolic, BifurcationKind.Hyperbolic, BifurcationCriticality.NotApplicable, false, DynamicsDisposition.Proven,
                AmpStatus.Exact, [spectrumCondition], [], "hyperbolic equilibrium: " + spectrum);
        if (zeroMultiplicity > 0 && pairCount > 0)
            return Degenerate(BifurcationKind.Fold, spectrumCondition, "a zero eigenvalue together with an imaginary pair: " + spectrum);
        if (zeroMultiplicity >= 2)
        {
            var nullity = a.NullSpaceBasis().Length;
            if (zeroMultiplicity == 2 && nullity == 1)
                return BogdanovTakens(a, tensors, chi, spectrumCondition, spectrum);
            return Degenerate(BifurcationKind.Fold, spectrumCondition, $"zero eigenvalue of multiplicity {zeroMultiplicity} with {nullity} eigenvector(s): " + spectrum);
        }
        if (zeroMultiplicity == 1)
            return SteadyState(field, mu, state, a, tensors, fmu, amu, declaration, spectrumCondition);
        if (pairCount == 1)
            return HopfExact(field, at, mu, state, values, a, fmu, pairs[0], spectrumCondition);
        return Degenerate(BifurcationKind.Hopf, spectrumCondition, "more than one imaginary pair: " + spectrum);
    }

    /// <summary>
    /// The quadratic Bogdanov–Takens coefficients of w₀' = w₁, w₁' = a w₀² + b w₀w₁ at a double zero eigenvalue with one eigenvector. With the Jordan
    /// chain A q₀ = 0, A q₁ = q₀ completed by a basis of the kernel of χ_h(A), where χ = λ²χ_h, the first two rows p₀, p₁ of T⁻¹ satisfy
    /// p₁A = 0, p₀A = p₁ and pᵢqⱼ = δᵢⱼ, and a = ½ p₁B(q₀, q₀), b = p₀B(q₀, q₀) + p₁B(q₀, q₁). The centre-manifold correction enters only at cubic
    /// order, so these are exact. Both are invariant under q₁ ↦ q₁ + cq₀ and scale by s under q₀ ↦ sq₀, so the sign of ab does not depend on the chain
    /// chosen.
    /// </summary>
    private static BifurcationClassification BogdanovTakens(ExactMatrix a, VectorFieldDerivatives.ExactTensors tensors, ImmutableArray<Rational> chi,
        DynamicsCondition spectrumCondition, string spectrum)
    {
        var n = a.Rows;
        var q0 = a.NullSpaceBasis()[0];
        var chain = a.Solve(q0);
        var hyperbolic = chi.Skip(2).ToArray();
        var complement = hyperbolic.Length == 1 ? [] : a.EvaluatePolynomial(hyperbolic).NullSpaceBasis();
        if (chain.Kind == SolutionKind.Inconsistent || complement.Length != n - 2)
            return new(BifurcationKind.DegenerateOrHigherCodimension, BifurcationKind.BogdanovTakens, BifurcationCriticality.NotApplicable, false,
                DynamicsDisposition.Contradiction, AmpStatus.Exact, [spectrumCondition], [],
                "the Jordan chain of the double zero eigenvalue or the kernel of the hyperbolic factor did not have the expected dimension; " + spectrum);
        var q1 = chain.Particular;
        var columns = new[] { q0, q1 }.Concat(complement).ToArray();
        var inverse = new ExactMatrix(n, n, Enumerable.Range(0, n * n).Select(k => columns[k % n][k / n])).Inverse();
        if (!inverse.IsOk)
            return new(BifurcationKind.DegenerateOrHigherCodimension, BifurcationKind.BogdanovTakens, BifurcationCriticality.NotApplicable, false,
                DynamicsDisposition.Contradiction, AmpStatus.Exact, [spectrumCondition], [], "the Jordan chain and the hyperbolic kernel are not independent; " + spectrum);
        var p0 = Enumerable.Range(0, n).Select(j => inverse.Value![0, j]).ToArray();
        var p1 = Enumerable.Range(0, n).Select(j => inverse.Value![1, j]).ToArray();
        var b00 = Bilinear(tensors.B, q0, q0);
        var coefficientA = new Rational(1, 2) * Dot(p1, b00);
        var coefficientB = Dot(p0, b00) + Dot(p1, Bilinear(tensors.B, q0, q1));
        DynamicsCondition Nonzero(string name, Rational value, string formula) =>
            new(name, value == Rational.Zero ? DynamicsDisposition.Failed : DynamicsDisposition.Proven, AmpStatus.Exact, "exact Jordan chain and adjoint chain",
                $"{formula} = {value}");
        var conditionA = Nonzero("Bogdanov–Takens coefficient a ≠ 0", coefficientA, "a = ½ p₁·B(q₀, q₀)");
        var conditionB = Nonzero("Bogdanov–Takens coefficient b ≠ 0", coefficientB, "b = p₀·B(q₀, q₀) + p₁·B(q₀, q₁)");
        var unfolding = new DynamicsCondition("two-parameter unfolding transversality", DynamicsDisposition.Unknown, AmpStatus.Exact, "not checked",
            "a Bogdanov–Takens point has codimension two; the transversality of its unfolding needs two parameters and is not checked from a one-parameter family");
        var chainText = $"q₀ = ({string.Join(", ", q0)}), q₁ = ({string.Join(", ", q1)}), p₀ = ({string.Join(", ", p0)}), p₁ = ({string.Join(", ", p1)})";
        var coefficients = ImmutableArray.Create(Exact("a", coefficientA), Exact("b", coefficientB));
        if (coefficientA == Rational.Zero || coefficientB == Rational.Zero)
            return new(BifurcationKind.DegenerateOrHigherCodimension, BifurcationKind.BogdanovTakens, BifurcationCriticality.NotApplicable, false,
                DynamicsDisposition.Proven, AmpStatus.Exact, [spectrumCondition, conditionA, conditionB, unfolding], coefficients,
                $"degenerate or higher-codimension point: double zero eigenvalue with one eigenvector but a = {coefficientA}, b = {coefficientB}; {chainText}; " + spectrum);
        return new(BifurcationKind.BogdanovTakens, BifurcationKind.BogdanovTakens, BifurcationCriticality.NotApplicable, false,
            DynamicsDisposition.Proven, AmpStatus.Exact, [spectrumCondition, conditionA, conditionB, unfolding], coefficients,
            $"Bogdanov–Takens point: w₀' = w₁, w₁' = {coefficientA}·w₀² + {coefficientB}·w₀w₁ + …, with {chainText}; the unfolding was not checked; " + spectrum);
    }

    private static BifurcationClassification Degenerate(BifurcationKind candidate, DynamicsCondition spectrum, string detail) =>
        new(BifurcationKind.DegenerateOrHigherCodimension, candidate, BifurcationCriticality.NotApplicable, false, DynamicsDisposition.Proven,
            spectrum.Status, [spectrum], [], "degenerate or higher-codimension point: " + detail);

    /// <summary>The positive ω with iω an eigenvalue, from the real roots of gcd(Re χ(iω), Im χ(iω)).</summary>
    internal static (List<RealRoot> Pairs, bool Complete) ImaginaryAxis(ImmutableArray<Rational> chi)
    {
        const string W = "ω";
        var omega = PolynomialVectorField.Variable(W);
        var re = SparsePolynomial.Zero;
        var im = SparsePolynomial.Zero;
        for (var k = 0; k < chi.Length; k++)
        {
            if (chi[k] == Rational.Zero) continue;
            var term = omega.Power(k).Scale(chi[k]);
            switch (k % 4)
            {
                case 0: re = re.Add(term); break;
                case 1: im = im.Add(term); break;
                case 2: re = re.Subtract(term); break;
                default: im = im.Subtract(term); break;
            }
        }
        var g = re.IsZero ? im : im.IsZero ? re : re.Gcd(im, W);
        if (g.TotalDegree <= 0) return ([], true);
        var analysis = PolynomialRealRoots.Analyze(g, W, CasResourceProfile.Standard);
        var positive = analysis.Roots.Where(static r => r.Rational is { } q ? q > Rational.Zero : r.Algebraic!.Approximate() > 0).ToList();
        return (positive, analysis.Complete);
    }

    private static BifurcationClassification SteadyState(PolynomialVectorField field, string mu, IReadOnlyList<Rational> state, ExactMatrix a,
        VectorFieldDerivatives.ExactTensors tensors, Rational[] fmu, Rational[,] amu, BifurcationDeclaration declaration, DynamicsCondition spectrum)
    {
        var n = field.Dimension;
        var q = a.NullSpaceBasis()[0].ToArray();
        var p = a.Transpose().NullSpaceBasis()[0].ToArray();
        var pq = Dot(p, q);
        p = [.. p.Select(v => v / pq)];
        var bqq = Bilinear(tensors.B, q, q);
        var quadratic = Half * Dot(p, bqq);
        var beta = Dot(p, fmu);
        var vectors = $"q = ({string.Join(", ", q)}), p = ({string.Join(", ", p)}) with ⟨p, q⟩ = 1";
        var coefficients = new List<BifurcationCoefficient> { Exact("a", quadratic), Exact("beta", beta) };
        var conditions = new List<DynamicsCondition> { spectrum };

        if (declaration.HasReflection)
        {
            var s = declaration.Reflection;
            if (s.Length != n || s.Any(static v => v is not (1 or -1)))
                return BifurcationClassification.Refused("the reflection must be a diagonal of ±1 with one entry per state variable", spectrum);
            if (!ReflectionHolds(field, s)) return BifurcationClassification.Refused("the declared reflection is not a symmetry of the family: F(Sx, μ) ≠ S·F(x, μ)", spectrum);
            if (Enumerable.Range(0, n).Any(k => s[k] == -1 && state[k] != Rational.Zero))
                return BifurcationClassification.Refused("the equilibrium is not fixed by the declared reflection", spectrum);
            if (Enumerable.Range(0, n).Any(k => s[k] == 1 && q[k] != Rational.Zero))
                return BifurcationClassification.Refused("the critical eigenvector is not odd under the declared reflection, so the symmetry does not force a pitchfork", spectrum);
            conditions.Add(new("declared reflection", DynamicsDisposition.Proven, AmpStatus.Exact, "exact polynomial identity",
                $"F(Sx, μ) = S·F(x, μ) with S = diag({string.Join(", ", s)}), Sx* = x*, Sq = −q"));
            if (quadratic != Rational.Zero)
                return BifurcationClassification.Refused($"contradiction: the symmetry forces a = 0 but a = {quadratic}", spectrum);
            var v = Bordered(a, p, [.. fmu.Select(static f => -f)]);
            var rhs = bqq.Zip(q, (b, qk) => -(b - Dot(p, bqq) * qk)).ToArray();
            var h2 = Bordered(a, p, rhs);
            if (v is null || h2 is null) return BifurcationClassification.Refused("the bordered systems for the branch tangent and h₂ have no unique solution", spectrum);
            var tau = Dot(p, Add(MatVec(amu, q), Bilinear(tensors.B, q, v)));
            var cubic = Sixth * Dot(p, Add(Trilinear(tensors.C, q, q, q), Scale(Three, Bilinear(tensors.B, q, h2))));
            coefficients.Add(Exact("c", cubic));
            coefficients.Add(Exact("tau", tau));
            conditions.Add(Genericity("cubic coefficient c = (1/6)⟨p, C(q, q, q) + 3B(q, h₂)⟩", cubic));
            conditions.Add(Genericity("transversality τ = ⟨p, F_xμ q + B(q, dx*/dμ)⟩", tau));
            var side = cubic == Rational.Zero || tau == Rational.Zero ? "" : $"; the nontrivial branches exist where {mu} − {mu}* has the sign of −τ/c, {Rational.Zero.CompareTo(tau / cubic) switch { > 0 => "+", _ => "−" }}";
            return Finish(BifurcationKind.Pitchfork, conditions, coefficients, cubic.Numerator.Sign,
                $"{vectors}; h₂ = ({string.Join(", ", h2)}); c = {cubic}; τ = {tau}; c < 0 is supercritical{side}");
        }
        if (declaration.TrivialBranch)
        {
            if (state.Any(static x => x != Rational.Zero)) return BifurcationClassification.Refused("a trivial branch is declared but the point is not the origin", spectrum);
            var origin = field.Variables.ToDictionary(static v => v, static _ => Rational.Zero, StringComparer.OrdinalIgnoreCase);
            if (field.Components.Any(c => !PolynomialVectorField.Substitute(c, origin).IsZero))
                return BifurcationClassification.Refused("the declared trivial branch does not hold: F(0, μ) is not identically zero", spectrum);
            conditions.Add(new("declared trivial branch", DynamicsDisposition.Proven, AmpStatus.Exact, "exact polynomial identity", "F(0, μ) ≡ 0"));
            var tau = Dot(p, MatVec(amu, q));
            coefficients.Add(Exact("tau", tau));
            conditions.Add(Genericity("quadratic coefficient a = ½⟨p, B(q, q)⟩", quadratic));
            conditions.Add(Genericity("transversality τ = ⟨p, F_xμ q⟩", tau));
            return Finish(BifurcationKind.Transcritical, conditions, coefficients, null, $"{vectors}; a = {quadratic}; τ = {tau}");
        }
        conditions.Add(Genericity("quadratic coefficient a = ½⟨p, B(q, q)⟩", quadratic));
        conditions.Add(Genericity("transversality β = ⟨p, F_μ⟩", beta));
        var note = beta == Rational.Zero ? "; no trivial branch or symmetry was declared, so a transcritical or pitchfork classification was not attempted" : "";
        var cusp = quadratic == Rational.Zero ? "; a = 0 makes this a cusp candidate" : "";
        return Finish(BifurcationKind.Fold, conditions, coefficients, null, $"{vectors}; a = {quadratic}; β = {beta}{cusp}{note}");
    }

    private static BifurcationClassification HopfExact(PolynomialVectorField field, PolynomialVectorField at, string mu, IReadOnlyList<Rational> state,
        Dictionary<string, Rational> values, ExactMatrix a, Rational[] fmu, RealRoot pair, DynamicsCondition spectrum)
    {
        var n = field.Dimension;
        var conditions = new List<DynamicsCondition> { spectrum };
        var tangent = a.Solve([.. fmu.Select(static f => -f)]);
        if (tangent.Kind != SolutionKind.Unique) return BifurcationClassification.Refused("A is not invertible at the Hopf candidate", spectrum);
        var dxdmu = tangent.Particular;
        if (n == 2)
        {
            var planar = HopfCoefficient.Planar(at, state);
            if (planar.Disposition != DynamicsDisposition.Proven) return BifurcationClassification.Refused(planar.Detail, spectrum);
            var trace = field.Components[0].Derivative(field.Variables[0]).Add(field.Components[1].Derivative(field.Variables[1]));
            var total = PolynomialVectorField.Evaluate(trace.Derivative(mu), values)!.Value;
            for (var k = 0; k < n; k++) total += PolynomialVectorField.Evaluate(trace.Derivative(field.Variables[k]), values)!.Value * dxdmu[k];
            var speed = Half * total;
            var l1 = planar.FirstLyapunov!.Value;
            var coefficients = new List<BifurcationCoefficient>
            {
                new("l1", l1.IsRational ? l1.A : null, l1, l1.Approximate(), planar.Sign, AmpStatus.Exact),
                new("l1 unit", null, planar.UnitNormalizedFirstLyapunov, planar.UnitNormalizedFirstLyapunov!.Value.Approximate(), planar.Sign, AmpStatus.Exact),
                Exact("omega^2", planar.OmegaSquared),
                Exact("dRe", speed),
            };
            conditions.Add(new("ω > 0", DynamicsDisposition.Proven, AmpStatus.Exact, "det A > 0", $"ω² = {planar.OmegaSquared}"));
            conditions.Add(Genericity("transversality d(Re λ)/dμ = ½ d(trace A)/dμ along the branch", speed));
            conditions.Add(new("first Lyapunov coefficient l₁ ≠ 0", SignDisposition(planar.Sign), AmpStatus.Exact, "planar exact in Q(√ω²)(i)", planar.Detail));
            return Finish(BifurcationKind.Hopf, conditions, coefficients, planar.Sign,
                $"l₁ = {l1}; d(Re λ)/dμ = {speed}; l₁ < 0 is supercritical, l₁ > 0 subcritical");
        }

        var doubles = state.Select(ExactMatrix.ToDouble).ToArray();
        var omegaSquared = pair.Rational is { } w ? ExactMatrix.ToDouble(w * w) : Math.Pow(pair.Algebraic!.Approximate(), 2);
        var numeric = HopfCoefficient.Numerical(at, doubles, null, omegaSquared);
        var parameters = new Dictionary<string, double>(StringComparer.OrdinalIgnoreCase) { [mu] = ExactMatrix.ToDouble(values[mu]) };
        return HopfFromNumeric(field, mu, doubles, parameters, numeric, conditions, "exact location and spectrum; l₁ and transversality numerical", true);
    }

    /// <summary>
    /// Hopf classification with l₁ and the transversality from double precision. Their signs hold only numerically, so a Hopf label resting on them is
    /// not verified. <paramref name="omegaExact"/> is true when ω is a positive root isolated exactly from the characteristic polynomial, so ω &gt; 0 is
    /// proven; otherwise ω &gt; 0 also holds only numerically.
    /// </summary>
    private static BifurcationClassification HopfFromNumeric(PolynomialVectorField field, string mu, double[] state, Dictionary<string, double> parameters,
        NumericalHopfCoefficient numeric, List<DynamicsCondition> conditions, string route, bool omegaExact)
    {
        if (numeric.Disposition == DynamicsDisposition.Refused)
            return new(BifurcationKind.Unclassified, BifurcationKind.Hopf, BifurcationCriticality.Undecided, false, DynamicsDisposition.Unknown,
                AmpStatus.Numerical, [.. conditions], [], "the numerical first Lyapunov coefficient was refused: " + numeric.Detail);
        var values = new Dictionary<string, double>(parameters, StringComparer.OrdinalIgnoreCase);
        for (var k = 0; k < state.Length; k++) values[field.Variables[k]] = state[k];
        var tensors = VectorFieldDerivatives.Double(field, values)!;
        var (speed, bound) = NumericTransversality(field, mu, values, tensors, numeric.Q, numeric.P);
        int? speedSign = double.IsFinite(speed) && Math.Abs(speed) > bound ? Math.Sign(speed) : null;
        var coefficients = new List<BifurcationCoefficient>
        {
            new("l1 unit", null, null, numeric.FirstLyapunov, numeric.Sign, AmpStatus.Numerical),
            new("omega^2", null, null, numeric.Omega * numeric.Omega, 1, AmpStatus.Numerical),
            new("dRe", null, null, speed, speedSign, AmpStatus.Numerical),
        };
        conditions.Add(omegaExact
            ? new("ω > 0", DynamicsDisposition.Proven, AmpStatus.Exact, "positive real root of gcd(Re, Im) of det(iωI − A)", $"ω = {numeric.Omega:R}, isolated exactly as a positive root")
            : DynamicsCondition.Numerically("ω > 0", "double-precision eigenvalues", $"ω = {numeric.Omega:R}"));
        conditions.Add(NumericalSignCondition("transversality d(Re λ)/dμ ≠ 0", speedSign, "Re⟨p, (dA/dμ) q⟩ along the branch",
            $"d(Re λ)/dμ = {speed:R}, stated bound {bound:E3}"));
        conditions.Add(NumericalSignCondition("first Lyapunov coefficient l₁ ≠ 0", numeric.Sign, "invariant formula in double precision", numeric.Detail));
        return Finish(BifurcationKind.Hopf, conditions, coefficients, numeric.Sign,
            $"{route}; l₁ = {numeric.FirstLyapunov:R} (⟨q, q⟩ = 1, bound {numeric.ErrorBound:E3}); d(Re λ)/dμ = {speed:R}; l₁ < 0 is supercritical, l₁ > 0 subcritical");
    }

    /// <summary>
    /// Re λ'(μ) = Re⟨p, (A_μ + Σₖ A_{xₖ} vₖ) q⟩ with v = dx*/dμ = −A⁻¹F_μ and ⟨p, q⟩ = 1. The stated bound is 10⁻⁸ times the sum of the magnitudes
    /// of the terms, a tolerance for the eigenvector and solve errors rather than an enclosure.
    /// </summary>
    private static (double Value, double Bound) NumericTransversality(PolynomialVectorField field, string mu, Dictionary<string, double> values,
        VectorFieldDerivatives.DoubleTensors tensors, ImmutableArray<Complex> q, ImmutableArray<Complex> p)
    {
        var n = field.Dimension;
        var fmu = new double[n];
        var amu = new double[n, n];
        for (var i = 0; i < n; i++)
        {
            var di = field.Components[i].Derivative(mu);
            fmu[i] = PolynomialVectorField.EvaluateDouble(di, values);
            for (var j = 0; j < n; j++) amu[i, j] = PolynomialVectorField.EvaluateDouble(di.Derivative(field.Variables[j]), values);
        }
        var a = new DenseMatrix(n, n, Enumerable.Range(0, n * n).Select(k => tensors.A[k / n, k % n]));
        var solved = a.Solve([.. fmu.Select(static f => -f)]);
        if (!solved.IsOk) return (double.NaN, double.PositiveInfinity);
        var v = solved.Value!;
        var sum = Complex.Zero;
        var magnitude = 0.0;
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                var m = amu[i, j];
                for (var k = 0; k < n; k++) m += tensors.B[i, j, k] * v[k];
                var term = Complex.Conjugate(p[i]) * m * q[j];
                sum += term;
                magnitude += Complex.Abs(term);
            }
        return (sum.Real, 1e-8 * magnitude + 1e-14);
    }

    /// <summary>
    /// Classification in double precision at a numerical point. Eigenvalues within 10⁻⁷·max(1, ‖A‖_F) of zero or of the imaginary axis count as
    /// critical; coefficient signs are reported only when they exceed the stated bound. Declarations are verified exactly only at rational points.
    /// Every condition met here holds only numerically, so a family or hyperbolic label is kept but reported Unverified, never Proven.
    /// </summary>
    internal static BifurcationClassification ClassifyNumerically(PolynomialVectorField field, string parameter, double parameterValue, IReadOnlyList<double> state,
        BifurcationDeclaration? declaration = null, double? omegaSquared = null)
    {
        ArgumentNullException.ThrowIfNull(field);
        ArgumentNullException.ThrowIfNull(state);
        declaration ??= BifurcationDeclaration.None;
        if (ResolveParameter(field, parameter, out var mu) is { } refusal) return BifurcationClassification.Refused(refusal);
        var n = field.Dimension;
        if (state.Count != n) return BifurcationClassification.Refused("the point needs one coordinate per state variable");
        var values = new Dictionary<string, double>(StringComparer.OrdinalIgnoreCase) { [mu] = parameterValue };
        for (var k = 0; k < n; k++) values[field.Variables[k]] = state[k];
        if (VectorFieldDerivatives.Double(field, values) is not { } tensors) return BifurcationClassification.Refused("a derivative is not finite at the point");
        var a = new DenseMatrix(n, n, Enumerable.Range(0, n * n).Select(k => tensors.A[k / n, k % n]));
        var scale = Math.Max(1, a.FrobeniusNorm());
        var residual = field.Components.Max(c => Math.Abs(PolynomialVectorField.EvaluateDouble(c, values)));
        if (residual > 1e-8 * scale) return BifurcationClassification.Refused($"the point is not an equilibrium within the tolerance (residual {residual:E3})");
        var spectrum = DenseSpectral.Eigenvalues(a);
        if (!spectrum.IsOk) return BifurcationClassification.Refused("the eigenvalues could not be computed: " + spectrum.Diagnostic);
        var tolerance = 1e-7 * scale;
        var zeros = spectrum.Value!.Count(l => Complex.Abs(l) <= tolerance);
        var pairs = spectrum.Value!.Count(l => l.Imaginary > tolerance && Math.Abs(l.Real) <= tolerance);
        var detail = $"eigenvalues [{string.Join(", ", spectrum.Value!.Select(static l => $"{l.Real:G6}{(l.Imaginary >= 0 ? "+" : "−")}{Math.Abs(l.Imaginary):G6}i"))}]";
        var hyperbolic = zeros == 0 && pairs == 0;
        var conditions = new List<DynamicsCondition>
        {
            hyperbolic
                ? DynamicsCondition.Numerically("spectrum off the imaginary axis", $"double-precision eigenvalues, tolerance {tolerance:E2}",
                    $"no eigenvalue lies within the tolerance of the imaginary axis; {detail}")
                : DynamicsCondition.Numerically("spectrum on the imaginary axis", $"double-precision eigenvalues, tolerance {tolerance:E2}",
                    $"{zeros} eigenvalue(s) within the tolerance of zero and {pairs} pair(s) within the tolerance of the imaginary axis; {detail}"),
        };
        if (!declaration.IsNone)
            conditions.Add(new("declaration", DynamicsDisposition.Refused, AmpStatus.Numerical, "not verified",
                "declarations are verified exactly only at rational points; the point is classified as undeclared"));

        if (hyperbolic)
            return new(BifurcationKind.Hyperbolic, BifurcationKind.Hyperbolic, BifurcationCriticality.NotApplicable, false, DynamicsDisposition.Unverified,
                AmpStatus.Formal, [.. conditions], [],
                "hyperbolic within the tolerance, which holds only numerically and is not a proof, so the hyperbolic classification is not verified: " + detail);
        if (zeros == 1 && pairs == 0) return FoldNumeric(field, mu, values, tensors, a, conditions);
        if (zeros == 0 && pairs == 1)
        {
            var numeric = HopfCoefficient.Numerical(field, state, new Dictionary<string, double> { [mu] = parameterValue }, omegaSquared);
            return HopfFromNumeric(field, mu, [.. state], new Dictionary<string, double>(StringComparer.OrdinalIgnoreCase) { [mu] = parameterValue },
                numeric, conditions, "numerical classification", false);
        }
        return new(BifurcationKind.DegenerateOrHigherCodimension, zeros > 0 ? BifurcationKind.Fold : BifurcationKind.Hopf, BifurcationCriticality.NotApplicable,
            false, DynamicsDisposition.Unknown, AmpStatus.Numerical, [.. conditions], [],
            $"degenerate or higher-codimension point within the tolerance: {zeros} zero eigenvalue(s) and {pairs} imaginary pair(s); {detail}");
    }

    private static BifurcationClassification FoldNumeric(PolynomialVectorField field, string mu, Dictionary<string, double> values,
        VectorFieldDerivatives.DoubleTensors tensors, DenseMatrix a, List<DynamicsCondition> conditions)
    {
        var n = field.Dimension;
        var q = RealNullVector(a);
        var p = RealNullVector(a.Transpose());
        if (q is null || p is null) return BifurcationClassification.Refused("the null vectors could not be computed");
        var pq = q.Zip(p, static (x, y) => x * y).Sum();
        if (Math.Abs(pq) < 1e-12) return BifurcationClassification.Refused("⟨p, q⟩ vanishes, so the zero eigenvalue is not simple");
        for (var k = 0; k < n; k++) p[k] /= pq;
        double quadratic = 0, quadraticMagnitude = 0, beta = 0, betaMagnitude = 0;
        for (var i = 0; i < n; i++)
        {
            for (var j = 0; j < n; j++)
                for (var k = 0; k < n; k++)
                {
                    var term = 0.5 * p[i] * tensors.B[i, j, k] * q[j] * q[k];
                    quadratic += term;
                    quadraticMagnitude += Math.Abs(term);
                }
            var f = p[i] * PolynomialVectorField.EvaluateDouble(field.Components[i].Derivative(mu), values);
            beta += f;
            betaMagnitude += Math.Abs(f);
        }
        int? Sign(double value, double magnitude) => Math.Abs(value) > 1e-8 * magnitude + 1e-14 ? Math.Sign(value) : null;
        var aSign = Sign(quadratic, quadraticMagnitude);
        var betaSign = Sign(beta, betaMagnitude);
        conditions.Add(NumericalSignCondition("quadratic coefficient a = ½⟨p, B(q, q)⟩", aSign, "double precision", $"a = {quadratic:R}"));
        conditions.Add(NumericalSignCondition("transversality β = ⟨p, F_μ⟩", betaSign, "double precision", $"β = {beta:R}"));
        return Finish(BifurcationKind.Fold, conditions,
            [new("a", null, null, quadratic, aSign, AmpStatus.Numerical), new("beta", null, null, beta, betaSign, AmpStatus.Numerical)], null,
            $"numerical fold test: a = {quadratic:R}, β = {beta:R}; a sign is reported only above 10⁻⁸ of the term magnitudes");
    }

    private static double[]? RealNullVector(DenseMatrix m)
    {
        var svd = DenseSpectral.SingularValueDecomposition(m);
        if (!svd.IsOk) return null;
        var s = svd.Value!.SingularValues;
        var smallest = 0;
        for (var k = 1; k < s.Length; k++) if (s[k] < s[smallest]) smallest = k;
        return svd.Value.V.Column(smallest);
    }

    // ---- assembly ----

    private static DynamicsDisposition SignDisposition(int? sign) => sign switch
    {
        null => DynamicsDisposition.Unknown,
        0 => DynamicsDisposition.Failed,
        _ => DynamicsDisposition.Proven,
    };

    private static bool HoldsNumerically(DynamicsCondition condition) => condition.HoldsNumerically && condition.Disposition == DynamicsDisposition.Unverified;

    /// <summary>
    /// A sign condition decided in double precision against a stated bound. A sign above the bound holds only numerically and is not verified; a sign
    /// within the bound is undecided; a zero is a failure.
    /// </summary>
    private static DynamicsCondition NumericalSignCondition(string name, int? sign, string route, string detail) => sign switch
    {
        null => new(name, DynamicsDisposition.Unknown, AmpStatus.Numerical, route, detail),
        0 => new(name, DynamicsDisposition.Failed, AmpStatus.Numerical, route, detail),
        _ => DynamicsCondition.Numerically(name, route, detail),
    };

    private static DynamicsCondition Genericity(string name, Rational value) =>
        new(name + " ≠ 0", SignDisposition(value.Numerator.Sign), AmpStatus.Exact, "exact rational arithmetic", $"{name} = {value}");

    private static BifurcationCoefficient Exact(string name, Rational value) =>
        new(name, value, SurdReal.Of(value, Rational.One), ExactMatrix.ToDouble(value), value.Numerator.Sign, AmpStatus.Exact);

    /// <summary>
    /// The family label is given when every condition is proven, refused or holds numerically. A condition that failed (a coefficient exactly zero) or
    /// whose sign is unknown turns the result into a degenerate or higher-codimension point naming that condition. When every condition is proven or
    /// refused the label is Proven. When at least one holds only numerically the label, criticality and generic flag are kept but the disposition is
    /// Unverified with status Formal, because floating-point agreement is not a proof.
    /// </summary>
    private static BifurcationClassification Finish(BifurcationKind family, List<DynamicsCondition> conditions, List<BifurcationCoefficient> coefficients,
        int? criticalSign, string detail)
    {
        var computed = conditions.Where(static c => c.Disposition != DynamicsDisposition.ProviderMissing).Select(static c => c.Status).ToArray();
        var status = computed.Length == 0 ? AmpStatus.Exact : AmpStatusRules.Weakest(computed);
        var vanished = conditions.Where(static c => c.Disposition == DynamicsDisposition.Failed).Select(static c => c.Name).ToList();
        var undecided = conditions.Where(static c => c.Disposition is DynamicsDisposition.Unknown || (c.Disposition is DynamicsDisposition.Unverified && !HoldsNumerically(c)))
            .Select(static c => c.Name).ToList();
        var numerical = conditions.Where(HoldsNumerically).Select(static c => c.Name).ToList();
        var hasCriticality = family is BifurcationKind.Pitchfork or BifurcationKind.Hopf;
        var generic = vanished.Count == 0 && undecided.Count == 0
            && conditions.All(static c => c.IsProven || c.Disposition == DynamicsDisposition.Refused || HoldsNumerically(c));
        if (generic)
        {
            var criticality = !hasCriticality ? BifurcationCriticality.NotApplicable
                : criticalSign < 0 ? BifurcationCriticality.Supercritical : BifurcationCriticality.Subcritical;
            if (numerical.Count == 0) return new(family, family, criticality, true, DynamicsDisposition.Proven, status, [.. conditions], [.. coefficients], detail);
            var name = family == BifurcationKind.Hopf ? "Hopf" : family.ToString().ToLowerInvariant();
            return new(family, family, criticality, true, DynamicsDisposition.Unverified, AmpStatus.Formal, [.. conditions], [.. coefficients],
                $"these conditions hold only numerically, which is not a proof, so the {name} classification is not verified ({string.Join("; ", numerical)}); {detail}");
        }
        var reasons = new List<string>();
        if (vanished.Count > 0) reasons.Add("vanishing: " + string.Join("; ", vanished));
        if (undecided.Count > 0) reasons.Add("sign undecided: " + string.Join("; ", undecided));
        return new(BifurcationKind.DegenerateOrHigherCodimension, family, hasCriticality ? BifurcationCriticality.Undecided : BifurcationCriticality.NotApplicable,
            false, vanished.Count == 0 ? DynamicsDisposition.Unknown : DynamicsDisposition.Proven, status, [.. conditions], [.. coefficients],
            $"degenerate or higher-codimension point ({string.Join("; ", reasons)}); {detail}");
    }

    // ---- exact vectors ----

    private static bool ReflectionHolds(PolynomialVectorField field, ImmutableArray<int> s)
    {
        for (var i = 0; i < field.Dimension; i++)
        {
            var reflected = field.Components[i];
            for (var k = 0; k < field.Dimension; k++)
                if (s[k] == -1) reflected = reflected.Compose(field.Variables[k], PolynomialVectorField.Variable(field.Variables[k]).Scale(-Rational.One));
            var expected = s[i] == 1 ? field.Components[i] : field.Components[i].Scale(-Rational.One);
            if (!reflected.Subtract(expected).IsZero) return false;
        }
        return true;
    }

    /// <summary>The unique solution of A v = r with ⟨p, v⟩ = 0, through the exact (n + 1) × n bordered system, or null.</summary>
    private static Rational[]? Bordered(ExactMatrix a, Rational[] p, Rational[] r)
    {
        var n = a.Rows;
        var entries = new List<Rational>();
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) entries.Add(a[i, j]);
        entries.AddRange(p);
        var solution = new ExactMatrix(n + 1, n, entries).Solve([.. r, Rational.Zero]);
        return solution.Kind == SolutionKind.Unique ? [.. solution.Particular] : null;
    }

    private static Rational Dot(IReadOnlyList<Rational> u, IReadOnlyList<Rational> v)
    {
        var sum = Rational.Zero;
        for (var k = 0; k < u.Count; k++) sum += u[k] * v[k];
        return sum;
    }

    private static Rational[] Add(Rational[] u, Rational[] v) => [.. u.Zip(v, static (x, y) => x + y)];
    private static Rational[] Scale(Rational s, Rational[] u) => [.. u.Select(x => s * x)];

    private static Rational[] MatVec(Rational[,] m, IReadOnlyList<Rational> v)
    {
        var n = v.Count;
        var result = new Rational[n];
        for (var i = 0; i < n; i++) { var sum = Rational.Zero; for (var j = 0; j < n; j++) sum += m[i, j] * v[j]; result[i] = sum; }
        return result;
    }

    private static Rational[] Bilinear(Rational[,,] b, IReadOnlyList<Rational> u, IReadOnlyList<Rational> v)
    {
        var n = u.Count;
        var result = new Rational[n];
        for (var i = 0; i < n; i++)
        {
            var sum = Rational.Zero;
            for (var j = 0; j < n; j++) for (var k = 0; k < n; k++) if (b[i, j, k] != Rational.Zero) sum += b[i, j, k] * u[j] * v[k];
            result[i] = sum;
        }
        return result;
    }

    private static Rational[] Trilinear(Rational[,,,] c, IReadOnlyList<Rational> u, IReadOnlyList<Rational> v, IReadOnlyList<Rational> w)
    {
        var n = u.Count;
        var result = new Rational[n];
        for (var i = 0; i < n; i++)
        {
            var sum = Rational.Zero;
            for (var j = 0; j < n; j++) for (var k = 0; k < n; k++) for (var l = 0; l < n; l++)
                if (c[i, j, k, l] != Rational.Zero) sum += c[i, j, k, l] * u[j] * v[k] * w[l];
            result[i] = sum;
        }
        return result;
    }
}
