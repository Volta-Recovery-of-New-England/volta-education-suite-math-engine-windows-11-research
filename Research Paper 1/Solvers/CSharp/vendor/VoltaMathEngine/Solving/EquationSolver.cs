using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Substrate;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Verification;
using static VoltaMathEngine.Solving.SolverSupport;

namespace VoltaMathEngine.Solving;

/// <summary>The identifiers of engines that own work this solver layer deliberately does not duplicate.</summary>
public static class SolverProviders
{
    /// <summary>Linear systems are delegated to the matrix engine.</summary>
    public const string LinearAlgebra = StructuralProviders.MatrixOperations;
    /// <summary>Bracketing, Newton-type and complex numerical root methods belong to the numerical methods engine.</summary>
    public const string NumericalRootMethods = "numerical-root-methods";
    /// <summary>Lambert W and similar special-function inversions belong to the special functions engine.</summary>
    public const string SpecialFunctions = "special-functions";
    /// <summary>Monotonicity evidence is an enrichment from the calculus engine.</summary>
    public const string Calculus = StructuralProviders.DifferentialCalculus;
}

/// <summary>A candidate value produced by a strategy before it is checked against the original relation.</summary>
internal sealed record Candidate(ExpressionNode Value, int Multiplicity = 1, double? Approximation = null, AlgebraicNumber? Algebraic = null, Rational? RationalValue = null, bool Trusted = false);

internal abstract record StrategyOutcome;
internal sealed record Declined(string Reason) : StrategyOutcome;
internal sealed record Produced(SolveResult Result) : StrategyOutcome;

internal interface ISolveStrategy
{
    string Id { get; }
    StrategyOutcome Attempt(SolverRequest request, ExpressionNode left, ExpressionNode right);
}

/// <summary>
/// Solves one equation in one unknown. The dispatcher tries the strategies in a fixed order, records which one answered and why
/// the earlier ones passed, and never substitutes another engine for a missing provider.
/// </summary>
public static class EquationSolver
{
    private static readonly ISolveStrategy[] Strategies =
    [
        new PolynomialStrategy(),
        new RationalStrategy(),
        new ParametricLinearStrategy(),
        new ParametricQuadraticStrategy(),
        new AbsoluteValueStrategy(),
        new AbsoluteValueSumStrategy(),
        new RadicalStrategy(),
        new LogarithmicStrategy(),
        new ExponentialStrategy(),
        new TrigonometricStrategy(),
        new HyperbolicStrategy(),
        new SubstitutionStrategy(),
        new LiteralEquationStrategy(),
        new IsolatedValueStrategy(),
    ];

    /// <summary>The strategies in dispatch order, as stable identifiers.</summary>
    public static IReadOnlyList<string> StrategyOrder => [.. Strategies.Select(static s => s.Id)];

    public static SolveResult Solve(SolverRequest request)
    {
        ArgumentNullException.ThrowIfNull(request);
        if (request.Targets.Length != 1) return SolveResult.Unsupported(request, "dispatch", "An equation solver call takes one unknown.");
        if (!TryEquation(request.Relation, out var left, out var right))
            return SolveResult.Unsupported(request, "dispatch", "The relation is not an equation.");
        if (StructuralProviders.FirstRequired(request.Relation) is { } provider)
            return SolveResult.ProviderMissing(request, "structural-form", provider);

        var declined = new List<string>();
        foreach (var strategy in Strategies)
        {
            var outcome = strategy.Attempt(request, left, right);
            if (outcome is Produced produced)
                return declined.Count == 0 ? produced.Result : WithFallback(produced.Result, string.Join("; ", declined));
            declined.Add(strategy.Id + ": " + ((Declined)outcome).Reason);
        }
        return Fallback(request, left, right, declined);
    }

    private static SolveResult WithFallback(SolveResult result, string fallback)
        => result.FallbackReason is null
            ? new(result.Problem, result.Status, result.Solutions, result.Completeness, result.Strategy, fallback, result.Steps, result.Rejected, result.Diagnostics, result.Domain, result.ProviderId, result.CompletenessNote)
            : result;

    /// <summary>No exact strategy applied. Name the engine that would take over rather than guess.</summary>
    private static SolveResult Fallback(SolverRequest request, ExpressionNode left, ExpressionNode right, List<string> declined)
    {
        var reason = string.Join("; ", declined);
        var f = Sub(left, right);
        if (LooksLikeLambert(f, request.Variable))
            return SolveResult.ProviderMissing(request, "lambert-w", SolverProviders.SpecialFunctions) is var missing
                ? new(request, missing.Status, missing.Solutions, missing.Completeness, missing.Strategy, reason, providerId: missing.ProviderId, diagnostics: missing.Diagnostics)
                : missing;
        if (request.Preference == SolvePreference.NumericalAllowed && request.Domain == SolveDomain.Real && request.NumericalRoots is not null)
            return NumericalRootRun.Run(request, left, right, reason);
        if (request.Preference == SolvePreference.NumericalAllowed && request.Domain == SolveDomain.Real)
        {
            var numeric = SolveResult.ProviderMissing(request, "numerical-fallback", SolverProviders.NumericalRootMethods);
            return new(request, numeric.Status, numeric.Solutions, numeric.Completeness, numeric.Strategy, reason, providerId: numeric.ProviderId, diagnostics: numeric.Diagnostics);
        }
        return SolveResult.Unsupported(request, "dispatch", "No exact strategy handles this equation. " + reason, reason);
    }

    /// <summary>A term that multiplies a polynomial in the unknown by an exponential or logarithm of the unknown.</summary>
    private static bool LooksLikeLambert(ExpressionNode f, string variable)
    {
        foreach (var node in f.TraversePreOrder())
        {
            if (node is BinaryExpression { Operator: "*" } product
                && Mentions(product.Left, variable) && Mentions(product.Right, variable)
                && (HasTranscendental(product.Left, variable) ^ HasTranscendental(product.Right, variable)))
                return true;
        }
        return false;

        static bool HasTranscendental(ExpressionNode node, string v)
            => node.TraversePreOrder().Any(n => n is BinaryExpression { Operator: "^" } p && Mentions(p.Right, v)
                || n is FunctionExpression { Name: "exp" or "log" or "ln" } && Mentions(n, v));
    }

    // ---- shared result assembly ----

    internal static SolveResult Finite(SolverRequest request, string strategy, IEnumerable<SolveStep> steps, IEnumerable<Candidate> candidates,
        IEnumerable<RejectedCandidate>? preRejected = null, SolutionCompleteness completeness = SolutionCompleteness.ProvenComplete, string? note = null,
        bool checkAgainstOriginal = true)
    {
        TryEquation(request.Relation, out var left, out var right);
        var rejected = new List<RejectedCandidate>(preRejected ?? []);
        var entries = new List<(SolutionEntry Entry, double Order)>();
        var indeterminate = false;
        var seen = new HashSet<string>(StringComparer.Ordinal);
        foreach (var candidate in candidates)
        {
            if (!seen.Add(candidate.Value.CanonicalForm)) continue;
            if (!InScope(request.SearchScope, candidate))
            {
                rejected.Add(new(candidate.Value, RejectionReason.ExcludedByAssumption, "The value lies outside the requested search interval."));
                continue;
            }
            SolutionVerification verification;
            if (candidate.Trusted && !checkAgainstOriginal) verification = SolutionVerification.VerifiedExact;
            else
            {
                var check = CheckCandidate(left, right, request.Variable, candidate.Value, candidate.Approximation, candidate.Value is FunctionExpression { Name: "polyroot" });
                if (check.Rejection is { } reason) { rejected.Add(new(candidate.Value, reason, check.Detail)); continue; }
                verification = check.Verification;
            }
            if (verification == SolutionVerification.Indeterminate) indeterminate = true;
            entries.Add((new SolutionEntry(candidate.Value, candidate.Multiplicity, verification, candidate.Approximation, candidate.Algebraic),
                candidate.Approximation ?? double.MaxValue));
        }
        var ordered = entries.OrderBy(static e => e.Order).Select(static e => e.Entry).ToImmutableArray();
        var diagnostics = new List<SolverDiagnosticNote>();
        var stepList = steps.ToList();
        if (stepList.Any(static s => s.ImplicationOnly)) diagnostics.Add(new(Application.CasDiagnosticCode.TransformationNotEquivalent, "Candidates were checked against the original equation."));
        if (ordered.IsEmpty)
        {
            if (rejected.Count > 0 && rejected.All(static r => r.Reason == RejectionReason.OutsideDomain))
                diagnostics.Add(new(Application.CasDiagnosticCode.DomainContradiction, "Every candidate lies outside the domain of the equation."));
            return new(request, SolveStatus.Solved, new EmptySolutionSet(), indeterminate ? SolutionCompleteness.SearchLimited : completeness, strategy,
                steps: stepList, rejected: rejected, diagnostics: diagnostics, completenessNote: note);
        }
        if (indeterminate)
        {
            diagnostics.Add(new(Application.CasDiagnosticCode.IncompleteSearch, "At least one candidate could not be checked in the original equation."));
            return new(request, SolveStatus.Partial, new FiniteSolutionSet(ordered), SolutionCompleteness.SearchLimited, strategy,
                steps: stepList, rejected: rejected, diagnostics: diagnostics, completenessNote: note);
        }
        return new(request, SolveStatus.Solved, new FiniteSolutionSet(ordered), completeness, strategy,
            steps: stepList, rejected: rejected, diagnostics: diagnostics, completenessNote: note);
    }

    private static bool InScope(IntervalSet? scope, Candidate candidate)
    {
        if (scope is null) return true;
        if (candidate.RationalValue is { } rational) return scope.Contains(rational);
        if (candidate.Algebraic is { } algebraic)
        {
            var bound = SolutionBound.Of(new RealRoot(null, algebraic, 1));
            return scope.Intervals.Any(interval =>
                (interval.Lower is null || Side(SolutionBound.Compare(bound, SolutionBound.Of(interval.Lower.Value)), interval.LowerClosed, lower: true))
                && (interval.Upper is null || Side(SolutionBound.Compare(bound, SolutionBound.Of(interval.Upper.Value)), interval.UpperClosed, lower: false)));
        }
        if (candidate.Approximation is not { } x) return true;
        return scope.Intervals.Any(interval =>
            (interval.Lower is null || (interval.LowerClosed ? x >= RealRoot.ToDouble(interval.Lower.Value) : x > RealRoot.ToDouble(interval.Lower.Value)))
            && (interval.Upper is null || (interval.UpperClosed ? x <= RealRoot.ToDouble(interval.Upper.Value) : x < RealRoot.ToDouble(interval.Upper.Value))));

        static bool Side(int comparison, bool closed, bool lower) => lower ? (closed ? comparison >= 0 : comparison > 0) : (closed ? comparison <= 0 : comparison < 0);
    }

    internal static SolveStep Step(string rule, SolverTransformationKind kind, ExpressionNode before, ExpressionNode after, string note) => new(rule, kind, before, after, note);

    internal static SolveResult Decide(SolverRequest request, string strategy, SolutionSet set, IEnumerable<SolveStep>? steps = null, IEnumerable<RejectedCandidate>? rejected = null,
        SolutionCompleteness completeness = SolutionCompleteness.ProvenComplete, string? note = null)
        => new(request, SolveStatus.Solved, set, completeness, strategy, steps: steps, rejected: rejected, completenessNote: note);

    // ---- decomposition used by the transcendental strategies ----

    /// <summary>The additive terms of an expression, each as a rational coefficient and a body.</summary>
    internal static List<(Rational Coefficient, ExpressionNode Body)> AdditiveTerms(ExpressionNode expression, Rational sign)
    {
        switch (expression)
        {
            case BinaryExpression { Operator: "+" } sum: return [.. AdditiveTerms(sum.Left, sign), .. AdditiveTerms(sum.Right, sign)];
            case BinaryExpression { Operator: "-" } difference: return [.. AdditiveTerms(difference.Left, sign), .. AdditiveTerms(difference.Right, -sign)];
            case UnaryExpression { Operator: "-", Operand: var operand }: return AdditiveTerms(operand, -sign);
            case BinaryExpression { Operator: "*" } product when ConstantValue(product.Left) is { } leftConstant:
                return [(sign * leftConstant, product.Right)];
            case BinaryExpression { Operator: "*" } product when ConstantValue(product.Right) is { } rightConstant:
                return [(sign * rightConstant, product.Left)];
            case BinaryExpression { Operator: "/" } quotient when ConstantValue(quotient.Right) is { } divisor && divisor != Rational.Zero:
                return [(sign / divisor, quotient.Left)];
            default:
                return [(sign, expression)];
        }
    }

    internal static Rational? ConstantValue(ExpressionNode expression)
    {
        if (Symbols(expression).Any() || expression.TraversePreOrder().Any(static n => n is SymbolExpression)) return null;
        if (!TryPolynomial(expression, out var polynomial)) return null;
        if (polynomial.IsZero) return Rational.Zero;
        return polynomial.Terms.Count == 1 && polynomial.Terms.Keys.Single().Exponents.Count == 0 ? polynomial.Terms.Values.Single() : null;
    }

    /// <summary>Splits the additive terms of f into special terms (grouped by body) and a polynomial remainder, or null if a term is neither.</summary>
    internal static (List<(Rational Coefficient, ExpressionNode Body)> Specials, SparsePolynomial Remainder)? Decompose(ExpressionNode f, Func<ExpressionNode, bool> isSpecial)
    {
        var specials = new Dictionary<string, (Rational, ExpressionNode)>(StringComparer.Ordinal);
        var rest = SparsePolynomial.Zero;
        foreach (var (coefficient, body) in AdditiveTerms(f, Rational.One))
        {
            if (isSpecial(body))
            {
                var key = body.CanonicalForm;
                specials[key] = specials.TryGetValue(key, out var existing) ? (existing.Item1 + coefficient, body) : (coefficient, body);
            }
            else if (TryPolynomial(body, out var poly)) rest = rest.Add(poly.Scale(coefficient));
            else return null;
        }
        return ([.. specials.Values.Where(static s => s.Item1 != Rational.Zero).Select(static s => (s.Item1, s.Item2))], rest);
    }

    internal static string FreshParameter(IEnumerable<string> taken)
    {
        var used = new HashSet<string>(taken, StringComparer.Ordinal);
        foreach (var name in new[] { "n", "k", "m", "j", "l", "p" }) if (!used.Contains(name)) return name;
        for (var i = 1; ; i++) if (!used.Contains("n" + i)) return "n" + i;
    }
}
