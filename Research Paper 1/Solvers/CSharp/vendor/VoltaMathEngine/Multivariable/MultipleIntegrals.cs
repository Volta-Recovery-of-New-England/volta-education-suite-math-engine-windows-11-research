using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Multivariable;

/// <summary>One level of an iterated integral. The bounds may mention only variables of the levels written outside this one.</summary>
public sealed record IteratedLevel(string Variable, ExpressionNode Lower, ExpressionNode Upper);

/// <summary>
/// An iterated integral with an explicit nesting. Levels run from the outermost integral to the innermost, so <c>∫ a..b ∫ g..h f dy dx</c>
/// lists x first and y second. The order is part of the object and is never sorted.
/// </summary>
public sealed record IteratedIntegral
{
    public IteratedIntegral(ExpressionNode integrand, ImmutableArray<IteratedLevel> levels)
    {
        Integrand = integrand ?? throw new ArgumentNullException(nameof(integrand));
        if (levels.IsDefaultOrEmpty) throw new ArgumentException("An iterated integral needs at least one level.", nameof(levels));
        if (levels.Select(static l => l.Variable).Distinct(StringComparer.Ordinal).Count() != levels.Length)
            throw new ArgumentException("Each level must integrate a different variable.", nameof(levels));
        for (var k = 0; k < levels.Length; k++)
            for (var j = k; j < levels.Length; j++)
                if (Ex.Mentions(levels[k].Lower, levels[j].Variable) || Ex.Mentions(levels[k].Upper, levels[j].Variable))
                    throw new ArgumentException("The bounds of '" + levels[k].Variable + "' mention '" + levels[j].Variable + "', which is not integrated outside it.", nameof(levels));
        Levels = levels;
    }

    public ExpressionNode Integrand { get; }
    public ImmutableArray<IteratedLevel> Levels { get; }
    public int Dimension => Levels.Length;
    public ImmutableArray<string> Variables => [.. Levels.Select(static l => l.Variable)];

    /// <summary>True when no bound mentions another integration variable, so the region is a box and the order does not change the value.</summary>
    public bool IsRectangular => Levels.All(l => Variables.All(v => !Ex.Mentions(l.Lower, v) && !Ex.Mentions(l.Upper, v)));

    public static IteratedIntegral Of(ExpressionNode integrand, params IteratedLevel[] levels) => new(integrand, [.. levels]);

    /// <summary>The unevaluated nested object, innermost integral first in the tree.</summary>
    public ExpressionNode ToExpression()
    {
        var current = Integrand;
        for (var k = Levels.Length - 1; k >= 0; k--)
            current = new BoundExpression("integral", Levels[k].Variable, current, Levels[k].Lower, Levels[k].Upper);
        return current;
    }

    public IteratedIntegral WithIntegrand(ExpressionNode integrand) => new(integrand, Levels);
}

public enum MultipleIntegralBasis { None, ExactIteration, NestedQuadrature }

/// <summary>What the nested quadrature did: the value, the resource profile it ran under and requested versus achieved error.</summary>
public sealed record NestedQuadratureReport(double Value, string ProviderId, string Method, int Dimension, double RequestedTolerance, double AchievedError,
    QuadratureErrorKind ErrorKind, int Evaluations, int EvaluationBudget, bool Converged, string? Note = null);

public sealed record MultipleIntegralResult(CalculusStatus Status, IteratedIntegral Integral, MultipleIntegralBasis Basis, ExpressionNode? ExactValue,
    NestedQuadratureReport? Numerical, ImmutableArray<DefiniteIntegralResult> InnerResults, NumericalAgreement CrossCheck = NumericalAgreement.NotChecked, string? Diagnostic = null)
{
    public bool IsExact => Status == CalculusStatus.Exact && ExactValue is not null;
    public bool HasApproximation => Numerical is { Converged: true };

    public double? Approximate
        => HasApproximation ? Numerical!.Value
            : IsExact && DoubleFunction.TryCompile(ExactValue!, "\u0000", out var f, out _) && double.IsFinite(f(0)) ? f(0) : null;
}

/// <summary>The declared limits a multiple integral runs under. Anything beyond them is refused, not truncated.</summary>
public sealed record MultipleIntegralProfile(int MaximumDimension = 6, int MaximumEvaluations = 4_000_000, double Tolerance = 1e-8, double CrossCheckTolerance = 1e-5)
{
    public static MultipleIntegralProfile Default { get; } = new();
}

public enum MultipleIntegralMode { Auto, ExactOnly, NumericalOnly }

/// <summary>
/// Evaluates iterated integrals. The exact route integrates from the innermost level outward through the single-variable integrator. The numerical
/// route nests the registered one-dimensional quadrature provider under a total evaluation budget; it never supplies its own quadrature rule.
/// </summary>
public sealed class MultipleIntegrator(MultivariableOptions? options = null, MultipleIntegralProfile? profile = null)
{
    private readonly MultivariableOptions _options = options ?? MultivariableOptions.Default;
    private readonly MultipleIntegralProfile _profile = profile ?? MultipleIntegralProfile.Default;

    public MultipleIntegralProfile Profile => _profile;

    public MultipleIntegralResult Integrate(IteratedIntegral integral, MultipleIntegralMode mode = MultipleIntegralMode.Auto, bool crossCheck = false)
    {
        ArgumentNullException.ThrowIfNull(integral);
        if (integral.Dimension > _profile.MaximumDimension)
            return Refused(integral, CalculusStatus.Unsupported, "The dimension " + integral.Dimension + " exceeds the declared maximum of " + _profile.MaximumDimension + ".");

        MultipleIntegralResult? exact = null;
        if (mode != MultipleIntegralMode.NumericalOnly)
        {
            exact = IntegrateExactly(integral);
            if (exact.IsExact && !crossCheck) return exact;
            if (mode == MultipleIntegralMode.ExactOnly) return exact;
        }

        var numerical = IntegrateNumerically(integral);
        if (exact is { IsExact: true })
        {
            var agreement = numerical.Status != CalculusStatus.Exact ? NumericalAgreement.NotChecked : Agreement(exact.Approximate, numerical.Numerical!.Value, numerical.Numerical.AchievedError);
            return exact with { Numerical = numerical.Numerical, CrossCheck = agreement, Status = agreement == NumericalAgreement.Disagrees ? CalculusStatus.Unevaluated : CalculusStatus.Exact,
                Diagnostic = agreement == NumericalAgreement.Disagrees ? "The exact value and the nested quadrature disagree, so the exact value is rejected." : null };
        }
        return numerical with { InnerResults = exact?.InnerResults ?? [], Diagnostic = numerical.Diagnostic ?? exact?.Diagnostic };
    }

    private NumericalAgreement Agreement(double? exact, double numeric, double error)
    {
        if (exact is null) return NumericalAgreement.NotChecked;
        var allowance = Math.Max(_profile.CrossCheckTolerance * Math.Max(1.0, Math.Abs(exact.Value)), 10 * error);
        return Math.Abs(exact.Value - numeric) <= allowance ? NumericalAgreement.Agrees : NumericalAgreement.Disagrees;
    }

    // ---- exact ----



    private static MultipleIntegralResult IntegrateExactly(IteratedIntegral integral)
    {
        var current = integral.Integrand;
        var inner = new List<DefiniteIntegralResult>();
        for (var k = integral.Dimension - 1; k >= 0; k--)
        {
            var level = integral.Levels[k];
            var result = DefiniteIntegrator.Integrate(new DefiniteIntegralRequest(current, level.Variable, level.Lower, level.Upper));
            var value = result.IsProven ? result.ExactValue : null;
            if (result.IsProven && value is not null) inner.Add(result);
            else
            {
                // The single-variable integrator classifies singular points numerically, which a free parameter or a symbolic bound prevents. When the integrand has
                // no singular point at all in this variable, a verified antiderivative is valid between any two bounds, so it is evaluated there.
                value = EvaluateVerifiedAntiderivative(current, level);
            }
            if (value is null)
                return new(result.Status == CalculusStatus.Exact ? CalculusStatus.Unevaluated : result.Status, integral, MultipleIntegralBasis.None, null, null, [.. inner, result], NumericalAgreement.NotChecked,
                    "The integral over '" + level.Variable + "' has no exact value here" + (result.Diagnostic is null ? "." : ": " + result.Diagnostic));
            current = Ex.SimplifyKeeping(value, []);
        }
        return new(CalculusStatus.Exact, integral, MultipleIntegralBasis.ExactIteration, current, null, [.. inner]);
    }

    private static ExpressionNode? EvaluateVerifiedAntiderivative(ExpressionNode integrand, IteratedLevel level)
    {
        var anti = SymbolicIntegrator.Integrate(integrand, level.Variable);
        if (!anti.IsExact) return null;
        var singular = SingularityAnalyzer.Find(integrand, level.Variable, null);
        if (!singular.IsComplete || !singular.Points.IsEmpty) return null;
        var upper = Ex.Substitute(anti.Antiderivative, level.Variable, level.Upper);
        var lower = Ex.Substitute(anti.Antiderivative, level.Variable, level.Lower);
        return Ex.SimplifyKeeping(Ex.Sub(upper, lower), []);
    }

    // ---- nested quadrature ----

    private MultipleIntegralResult IntegrateNumerically(IteratedIntegral integral)
    {
        var provider = _options.Quadrature;
        var names = integral.Variables;
        if (!DoubleFunction.TryCompileN(integral.Integrand, names, out var f))
            return Refused(integral, CalculusStatus.Unevaluated, "The integrand cannot be compiled for numerical work.");

        var lowers = new Func<double[], double>[integral.Dimension];
        var uppers = new Func<double[], double>[integral.Dimension];
        for (var k = 0; k < integral.Dimension; k++)
        {
            var outer = names.Take(k).ToImmutableArray();
            if (!Compile(integral.Levels[k].Lower, outer, out lowers[k]) || !Compile(integral.Levels[k].Upper, outer, out uppers[k]))
                return Refused(integral, CalculusStatus.Unevaluated, "A bound cannot be compiled for numerical work.");
        }

        var run = new NestedRun(provider, _profile, integral, f, lowers, uppers);
        var value = run.Level(0, new double[integral.Dimension]);
        var report = new NestedQuadratureReport(value, provider.ProviderId, "nested adaptive quadrature", integral.Dimension, _profile.Tolerance, run.Error(0),
            QuadratureErrorKind.Estimate, run.Evaluations, _profile.MaximumEvaluations, run.Failure is null && double.IsFinite(value), run.Failure);
        if (run.Unavailable) return new(CalculusStatus.ProviderUnavailable, integral, MultipleIntegralBasis.None, null, report, [], NumericalAgreement.NotChecked, run.Failure);
        if (run.Failure is not null || !double.IsFinite(value))
            return new(CalculusStatus.Unevaluated, integral, MultipleIntegralBasis.NestedQuadrature, null, report, [], NumericalAgreement.NotChecked, run.Failure ?? "The nested quadrature produced a non-finite value.");
        return new(CalculusStatus.Exact, integral, MultipleIntegralBasis.NestedQuadrature, null, report, []);
    }

    private static bool Compile(ExpressionNode bound, ImmutableArray<string> outer, out Func<double[], double> compiled)
    {
        if (outer.IsEmpty)
        {
            if (DoubleFunction.TryCompile(bound, "\u0000", out var constant, out _)) { compiled = _ => constant(0); return true; }
            compiled = _ => double.NaN;
            return false;
        }
        return DoubleFunction.TryCompileN(bound, outer, out compiled);
    }

    private static MultipleIntegralResult Refused(IteratedIntegral integral, CalculusStatus status, string diagnostic)
        => new(status, integral, MultipleIntegralBasis.None, null, null, [], NumericalAgreement.NotChecked, diagnostic);

    private sealed class NestedRun(IQuadratureProvider provider, MultipleIntegralProfile profile, IteratedIntegral integral, Func<double[], double> f,
        Func<double[], double>[] lowers, Func<double[], double>[] uppers)
    {
        private readonly double[] _errors = new double[integral.Dimension + 1];
        public int Evaluations { get; private set; }
        public string? Failure { get; private set; }
        public bool Unavailable { get; private set; }

        public double Error(int level) => _errors[level];

        public double Level(int k, double[] values)
        {
            var lower = lowers[k](values);
            var upper = uppers[k](values);
            if (!double.IsFinite(lower) || !double.IsFinite(upper))
            {
                Failure ??= "A bound of '" + integral.Levels[k].Variable + "' is not finite.";
                return double.NaN;
            }
            var last = k == integral.Dimension - 1;
            var tolerance = profile.Tolerance / integral.Dimension;
            Func<double, double> function = t =>
            {
                if (Failure is not null) return double.NaN;
                values[k] = t;
                if (!last) return Level(k + 1, values);
                if (++Evaluations > profile.MaximumEvaluations)
                {
                    Failure ??= "The evaluation budget of " + profile.MaximumEvaluations + " was exhausted.";
                    return double.NaN;
                }
                return f(values);
            };
            var request = new QuadratureRequest(integral.Integrand, integral.Levels[k].Variable, function, lower, upper, QuadratureMethod.Adaptive, tolerance,
                Math.Max(1, profile.MaximumEvaluations - Evaluations), 0);
            var outcome = provider.Integrate(request);
            if (Failure is not null) return double.NaN;
            if (outcome.Termination == QuadratureTermination.Unavailable)
            {
                Unavailable = true;
                Failure = outcome.Diagnostic;
                return double.NaN;
            }
            if (!outcome.Finished)
            {
                Failure ??= "The quadrature over '" + integral.Levels[k].Variable + "' ended with " + outcome.Termination + (outcome.Diagnostic is null ? "." : ": " + outcome.Diagnostic);
                return double.NaN;
            }
            var width = Math.Abs(upper - lower);
            _errors[k] = Math.Max(_errors[k], outcome.AchievedError + _errors[k + 1] * width);
            return outcome.Value;
        }
    }

    // ---- region indicator ----

    /// <summary>
    /// Integrates f over the part of a box that satisfies a region. The innermost variable's cross-section intervals are found by scanning and
    /// bisection, so the result is a numerical geometry approximation: the boundary is located to a fixed resolution and the error is not certified.
    /// </summary>
    public MultipleIntegralResult IntegrateRegion(ExpressionNode integrand, ImmutableArray<string> variables, MultivariableDomain region, IReadOnlyList<(double Lower, double Upper)> box)
    {
        var placeholder = new IteratedIntegral(integrand, [.. variables.Select((v, i) => new IteratedLevel(v, Ex.Literal(box[i].Lower), Ex.Literal(box[i].Upper)))]);
        if (variables.Length != box.Count || variables.Length != region.Variables.Length || !variables.SequenceEqual(region.Variables))
            return Refused(placeholder, CalculusStatus.Unsupported, "The region, variables and bounding box must describe the same variables in the same order.");
        if (variables.Length > _profile.MaximumDimension)
            return Refused(placeholder, CalculusStatus.Unsupported, "The dimension exceeds the declared maximum of " + _profile.MaximumDimension + ".");
        if (!region.IsFullyResolved)
            return Refused(placeholder, CalculusStatus.Unevaluated, "The region is not fully described, so its membership cannot be decided.");
        if (!DoubleFunction.TryCompileN(integrand, variables, out var f))
            return Refused(placeholder, CalculusStatus.Unevaluated, "The integrand cannot be compiled for numerical work.");

        var provider = _options.Quadrature;
        var n = variables.Length;
        var errors = new double[n + 1];
        var evaluations = 0;
        string? failure = null;
        var unavailable = false;

        double Level(int k, double[] values)
        {
            var (lower, upper) = box[k];
            var tolerance = _profile.Tolerance / n;
            double Integrate(double a, double b, Func<double, double> function)
            {
                var outcome = provider.Integrate(new QuadratureRequest(integrand, variables[k], function, a, b, QuadratureMethod.Adaptive, tolerance, Math.Max(1, _profile.MaximumEvaluations - evaluations), 0));
                if (failure is not null) return double.NaN;
                if (outcome.Termination == QuadratureTermination.Unavailable) { unavailable = true; failure = outcome.Diagnostic; return double.NaN; }
                if (!outcome.Finished) { failure ??= "The quadrature over '" + variables[k] + "' ended with " + outcome.Termination + "."; return double.NaN; }
                errors[k] = Math.Max(errors[k], outcome.AchievedError + errors[k + 1] * (b - a));
                return outcome.Value;
            }

            if (k < n - 1)
                return Integrate(lower, upper, t => { if (failure is not null) return double.NaN; values[k] = t; return Level(k + 1, values); });

            var total = 0.0;
            foreach (var (a, b) in InsideIntervals(region, values, k, lower, upper))
            {
                total += Integrate(a, b, t =>
                {
                    if (failure is not null) return double.NaN;
                    values[k] = t;
                    if (++evaluations > _profile.MaximumEvaluations) { failure ??= "The evaluation budget of " + _profile.MaximumEvaluations + " was exhausted."; return double.NaN; }
                    return f(values);
                });
                if (failure is not null) return double.NaN;
            }
            return total;
        }

        var value = Level(0, new double[n]);
        var report = new NestedQuadratureReport(value, provider.ProviderId, "nested adaptive quadrature over bisected cross-sections", n, _profile.Tolerance, errors[0],
            QuadratureErrorKind.Estimate, evaluations, _profile.MaximumEvaluations, failure is null && double.IsFinite(value),
            "Numerical geometry approximation: the region boundary is located by scanning and bisection and its error is not certified.");
        if (unavailable) return new(CalculusStatus.ProviderUnavailable, placeholder, MultipleIntegralBasis.None, null, report, [], NumericalAgreement.NotChecked, failure);
        return failure is null && double.IsFinite(value)
            ? new(CalculusStatus.Exact, placeholder, MultipleIntegralBasis.NestedQuadrature, null, report, [])
            : new(CalculusStatus.Unevaluated, placeholder, MultipleIntegralBasis.NestedQuadrature, null, report, [], NumericalAgreement.NotChecked, failure ?? "The integral was not finite.");
    }

    private static IEnumerable<(double Lower, double Upper)> InsideIntervals(MultivariableDomain region, double[] values, int variable, double lower, double upper)
    {
        const int scan = 96;
        bool Inside(double t)
        {
            values[variable] = t;
            return region.Contains(values) == DomainMembership.Inside;
        }
        double Edge(double outside, double inside)
        {
            for (var i = 0; i < 60; i++)
            {
                var mid = 0.5 * (outside + inside);
                if (Inside(mid)) inside = mid; else outside = mid;
            }
            return inside;
        }

        var step = (upper - lower) / scan;
        double? start = null;
        var previous = lower;
        var previousInside = Inside(lower);
        if (previousInside) start = lower;
        for (var i = 1; i <= scan; i++)
        {
            var t = i == scan ? upper : lower + i * step;
            var inside = Inside(t);
            if (inside && !previousInside) start = Edge(previous, t);
            if (!inside && previousInside && start is { } s) { yield return (s, Edge(t, previous)); start = null; }
            previous = t;
            previousInside = inside;
        }
        if (start is { } tail && tail < upper) yield return (tail, upper);
    }
}
