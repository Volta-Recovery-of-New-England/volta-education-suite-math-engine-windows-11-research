using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Calculus;

/// <summary>A Taylor polynomial request. The domain is where the remainder is bounded; the center need not lie inside it, since the bound uses the hull of both.</summary>
public sealed record TaylorRequest(ExpressionNode Function, string Variable, ExpressionNode Center, int Order, CalculusInterval? Domain = null)
{
    public const int MaxOrder = 30;

    public static TaylorRequest Create(ExpressionNode function, string variable, ExpressionNode center, int order, CalculusInterval? domain = null)
    {
        ArgumentNullException.ThrowIfNull(function);
        ArgumentNullException.ThrowIfNull(center);
        ArgumentException.ThrowIfNullOrWhiteSpace(variable);
        if (order < 0 || order > MaxOrder) throw new ArgumentOutOfRangeException(nameof(order), "The order must be between 0 and " + MaxOrder + ".");
        if (Ex.Mentions(center, variable)) throw new ArgumentException("The center must not mention the variable.");
        return new(function, variable, center, order, domain);
    }

    public static TaylorRequest Maclaurin(ExpressionNode function, string variable, int order, CalculusInterval? domain = null)
        => Create(function, variable, Ex.Int(0), order, domain);

    public bool IsMaclaurin => Ex.IsZero(Center);
}

/// <summary>One row of the coefficient table: f^(k)(a), the factorial, and the coefficient.</summary>
public sealed record TaylorCoefficient(int Order, ExpressionNode? Derivative, ExpressionNode? Coefficient, double? CoefficientValue, bool Exact, string Note);

public enum RemainderBoundStatus { Verified, Unverified }

/// <summary>
/// The Lagrange remainder |R_n(x)| &lt;= M |x - a|^(n+1) / (n+1)!. M is an enclosing bound on the next derivative over the hull of the center and the domain,
/// obtained by interval evaluation. When no enclosure exists the bound is Unverified and no figure is offered as a bound.
/// </summary>
public sealed record TaylorRemainder(ExpressionNode Form, RemainderBoundStatus Status, double? DerivativeBound, double Reach, double? BoundOverDomain, int Order, string Method, string Note)
{
    public bool IsVerified => Status == RemainderBoundStatus.Verified && DerivativeBound is not null;

    /// <summary>The bound at a distance |x - a| from the center, or null when unverified.</summary>
    public double? BoundAt(double distance)
    {
        if (!IsVerified) return null;
        var value = DerivativeBound!.Value * Math.Pow(Math.Abs(distance), Order + 1);
        for (var k = 2; k <= Order + 1; k++) value /= k;
        return value;
    }
}

public sealed record TaylorResult(
    CalculusStatus Status,
    TaylorRequest Request,
    ExpressionNode? Polynomial,
    ImmutableArray<TaylorCoefficient> Coefficients,
    TaylorRemainder? Remainder,
    ImmutableArray<TheoremApplication> Theorems,
    ImmutableArray<CalculusRuleStep> Steps,
    string? Diagnostic = null)
{
    public bool IsExact => Status == CalculusStatus.Exact && Polynomial is not null;
}

public sealed record TaylorEvaluation(double At, double? Polynomial, double? Function, double? ActualError, double? Bound, bool? WithinBound);

public sealed record TaylorOverlaySample(double At, double? Function, double Polynomial, double? ActualError, double? Bound);

public sealed record TaylorVerification(bool Passed, bool DerivativesMatch, bool ErrorWithinBound, int SamplesUsed, string? Reason);

/// <summary>What a series provider returns for a general term. The default says it is unavailable.</summary>
public sealed record SeriesOutcome(bool Available, ExpressionNode? GeneralTerm, ExpressionNode? RadiusOfConvergence, string? Diagnostic);

/// <summary>The seam to the sequences-and-series group. K supplies the Taylor polynomial; recognising the general term and the radius of convergence belongs there.</summary>
public interface ISeriesProvider
{
    string ProviderId { get; }
    SeriesOutcome Recognise(TaylorRequest request);
}

public sealed class UnavailableSeriesProvider : ISeriesProvider
{
    public static UnavailableSeriesProvider Instance { get; } = new();
    private UnavailableSeriesProvider() { }
    public string ProviderId => CalculusStrategyCatalog.SeriesProvider;
    public SeriesOutcome Recognise(TaylorRequest request) => new(false, null, null, "No series provider is registered, so the general term and radius of convergence are unavailable.");
}

public sealed record TaylorSeriesBridge(CalculusStatus Status, TaylorResult Polynomial, SeriesOutcome? Series, string? Diagnostic);

public static class TaylorAnalyzer
{
    public static TaylorResult Expand(TaylorRequest request)
    {
        ArgumentNullException.ThrowIfNull(request);
        var steps = new List<CalculusRuleStep>();
        var x = request.Variable;
        var n = request.Order;
        var centerValue = Numeric(request.Center);
        TaylorResult Refuse(CalculusStatus status, string diagnostic, ImmutableArray<TaylorCoefficient>? rows = null)
            => new(status, request, null, rows ?? [], null, [], [.. steps], diagnostic);
        if (!double.IsFinite(centerValue)) return Refuse(CalculusStatus.Unsupported, "The center must be a finite real constant.");

        var engine = new HigherDerivatives();
        var rows = ImmutableArray.CreateBuilder<TaylorCoefficient>(n + 1);
        var terms = new List<ExpressionNode>();
        BigInteger factorial = BigInteger.One;
        for (var k = 0; k <= n; k++)
        {
            if (k > 1) factorial *= k;
            var at = engine.AtPoint(request.Function, x, request.Center, k);
            if (at.Existence != PointExistence.Exists || at.Exact is null)
            {
                var note = at.Existence == PointExistence.Exists ? "The value could not be evaluated exactly." : "The derivative of order " + k + " does not exist at the center (" + at.Existence + ").";
                rows.Add(new(k, null, null, null, false, note));
                steps.Add(new("taylor-coefficient", note));
                return Refuse(at.Status == CalculusStatus.ProviderUnavailable ? CalculusStatus.ProviderUnavailable : CalculusStatus.Unevaluated,
                    "The Taylor polynomial is not defined at this center: " + note, rows.ToImmutable());
            }
            var coefficient = Ex.SimplifyKeeping(Ex.Div(at.Exact, LiteralExpression.Integer(factorial)), []);
            var value = Numeric(coefficient);
            rows.Add(new(k, at.Exact, coefficient, double.IsFinite(value) ? value : null, true, "f^(" + k + ")(a) / " + k + "!"));
            if (Ex.IsZero(coefficient)) continue;
            var shift = Ex.IsZero(request.Center) ? Ex.Sym(x) : Ex.Sub(Ex.Sym(x), request.Center);
            terms.Add(Ex.Mul(coefficient, Ex.Pow(shift, k)));
        }
        var polynomial = terms.Count == 0 ? Ex.Int(0) : terms.Aggregate(Ex.Add);
        steps.Add(new("taylor-polynomial", "The polynomial is the sum of f^(k)(a)/k! times (" + x + " - a)^k for k up to " + n + ".", request.Function, polynomial));

        var remainder = BuildRemainder(request, engine, steps, out var theorem);
        return new(CalculusStatus.Exact, request, polynomial, rows.ToImmutable(), remainder, theorem is null ? [] : [theorem], [.. steps]);
    }

    private static TaylorRemainder BuildRemainder(TaylorRequest request, HigherDerivatives engine, List<CalculusRuleStep> steps, out TheoremApplication? theorem)
    {
        var x = request.Variable;
        var n = request.Order;
        var xi = Ex.Sym("xi");
        var next = engine.Nth(request.Function, x, n + 1);
        var factorial = Enumerable.Range(2, Math.Max(0, n)).Aggregate(BigInteger.One, (acc, k) => acc * k);
        factorial *= n + 1;
        theorem = null;
        if (!next.IsExact || next.Expression is null)
            return new(Ex.Int(0), RemainderBoundStatus.Unverified, null, 0, null, n, "none", "The next derivative could not be found exactly.");
        var shift = Ex.IsZero(request.Center) ? Ex.Sym(x) : Ex.Sub(Ex.Sym(x), request.Center);
        var form = Ex.Mul(Ex.Div(Ex.Substitute(next.Expression, x, xi), LiteralExpression.Integer(factorial)), Ex.Pow(shift, n + 1));
        if (request.Domain is not { IsBounded: true } domain)
            return new(form, RemainderBoundStatus.Unverified, null, 0, null, n, "none", "No bounded domain was given, so the remainder is stated in Lagrange form without a numerical bound.");

        var center = Numeric(request.Center);
        var low = Math.Min(center, domain.LowerValue);
        var high = Math.Max(center, domain.UpperValue);
        var enclosure = IntervalEnclosure.Of(next.Expression, x, low, high);
        var hull = CalculusInterval.Closed(low, high);
        var continuity = ContinuityAnalyzer.OnInterval(request.Function, x, hull);
        var reach = Math.Max(Math.Abs(low - center), Math.Abs(high - center));
        theorem = new TheoremApplication("taylor-theorem-lagrange-remainder", [
            new("The function is continuous on the closed range", continuity.Status switch
            {
                IntervalContinuityStatus.Continuous => PrerequisiteStatus.Verified,
                IntervalContinuityStatus.HasDiscontinuity => PrerequisiteStatus.Disproven,
                _ => PrerequisiteStatus.Unknown
            }, "Continuity check on " + hull + ": " + continuity.Status + "."),
            new("The derivative of order n+1 is defined and bounded on the closed range, built only from operations that are continuous there", enclosure is not null ? PrerequisiteStatus.Verified : PrerequisiteStatus.Unknown,
                enclosure is { } e ? "Interval evaluation encloses it within [" + e.Low.ToString("G6", System.Globalization.CultureInfo.InvariantCulture) + ", " + e.High.ToString("G6", System.Globalization.CultureInfo.InvariantCulture) + "]." : "No enclosure could be computed.")]);
        if (enclosure is not { } bound || !theorem.IsApplicable)
        {
            steps.Add(new("taylor-remainder", "The remainder is stated in Lagrange form; a numerical bound could not be verified."));
            return new(form, RemainderBoundStatus.Unverified, null, reach, null, n, "interval-evaluation", enclosure is null
                ? "Interval evaluation could not enclose the next derivative over the range, so no bound is claimed."
                : "A hypothesis of the theorem was not verified, so no bound is claimed.");
        }
        var remainder = new TaylorRemainder(form, RemainderBoundStatus.Verified, bound.MaxAbs, reach, null, n, "interval-evaluation", "The bound uses an enclosure of the next derivative over [" + low.ToString("G6", System.Globalization.CultureInfo.InvariantCulture) + ", " + high.ToString("G6", System.Globalization.CultureInfo.InvariantCulture) + "].");
        remainder = remainder with { BoundOverDomain = remainder.BoundAt(reach) };
        steps.Add(new("taylor-remainder", "The remainder is bounded by M |x - a|^" + (n + 1) + " / " + (n + 1) + "! with M from interval evaluation of the next derivative.", form, null));
        return remainder;
    }

    public static TaylorEvaluation Evaluate(TaylorResult result, double at)
    {
        ArgumentNullException.ThrowIfNull(result);
        if (result.Polynomial is null) return new(at, null, null, null, null, null);
        var p = DoubleFunction.Compile(result.Polynomial, result.Request.Variable)(at);
        var f = DoubleFunction.Compile(result.Request.Function, result.Request.Variable)(at);
        double? error = double.IsFinite(p) && double.IsFinite(f) ? Math.Abs(f - p) : null;
        var bound = result.Remainder?.BoundAt(at - Numeric(result.Request.Center));
        // Rounding in the two double evaluations is allowed for so a tight true bound is not reported broken.
        bool? within = error is { } e && bound is { } b ? e <= b + 1e-12 * Math.Max(1, Math.Abs(f)) : null;
        return new(at, double.IsFinite(p) ? p : null, double.IsFinite(f) ? f : null, error, bound, within);
    }

    /// <summary>Sample data for drawing the function, its polynomial and the error band in the Graph.</summary>
    public static ImmutableArray<TaylorOverlaySample> Overlay(TaylorResult result, double from, double to, int count = 101)
    {
        ArgumentNullException.ThrowIfNull(result);
        if (result.Polynomial is null || count < 2 || !(from < to)) return [];
        var rows = ImmutableArray.CreateBuilder<TaylorOverlaySample>(count);
        for (var i = 0; i < count; i++)
        {
            var at = from + (to - from) * i / (count - 1);
            var e = Evaluate(result, at);
            if (e.Polynomial is null) continue;
            rows.Add(new(at, e.Function, e.Polynomial.Value, e.ActualError, e.Bound));
        }
        return rows.ToImmutable();
    }

    /// <summary>Checks the polynomial against the function: its derivatives at the center must equal the function's, and the error must stay inside the verified bound.</summary>
    public static TaylorVerification Verify(TaylorResult result, int samples = 41)
    {
        ArgumentNullException.ThrowIfNull(result);
        if (result.Polynomial is null) return new(false, false, false, 0, "There is no polynomial to verify.");
        var engine = new HigherDerivatives();
        var x = result.Request.Variable;
        var center = result.Request.Center;
        var derivativesMatch = true;
        for (var k = 0; k <= result.Request.Order; k++)
        {
            var fromPolynomial = engine.AtPoint(result.Polynomial, x, center, k);
            var fromFunction = engine.AtPoint(result.Request.Function, x, center, k);
            var a = fromPolynomial.Exact is null ? double.NaN : Numeric(fromPolynomial.Exact);
            var b = fromFunction.Exact is null ? double.NaN : Numeric(fromFunction.Exact);
            if (!double.IsFinite(a) || !double.IsFinite(b) || Math.Abs(a - b) > 1e-9 * Math.Max(1, Math.Abs(b))) { derivativesMatch = false; break; }
        }
        var within = true;
        var used = 0;
        if (result.Remainder is { IsVerified: true } && result.Request.Domain is { IsBounded: true } domain)
        {
            for (var i = 0; i < samples; i++)
            {
                var e = Evaluate(result, domain.LowerValue + domain.Width * i / (samples - 1));
                if (e.WithinBound is null) continue;
                used++;
                if (e.WithinBound == false) { within = false; break; }
            }
        }
        var passed = derivativesMatch && within;
        return new(passed, derivativesMatch, within, used, passed ? null : !derivativesMatch ? "The polynomial's derivatives at the center differ from the function's." : "The error exceeded the stated bound at a sample point.");
    }

    /// <summary>The general term and radius of convergence, taken from the series provider. Without one the result says so and gives only the polynomial.</summary>
    public static TaylorSeriesBridge Series(TaylorRequest request, ISeriesProvider? provider = null)
    {
        provider ??= UnavailableSeriesProvider.Instance;
        var polynomial = Expand(request);
        var outcome = provider.Recognise(request);
        return outcome.Available
            ? new(polynomial.Status, polynomial, outcome, null)
            : new(CalculusStatus.ProviderUnavailable, polynomial, outcome, "provider-unavailable:" + provider.ProviderId + ": " + outcome.Diagnostic);
    }

    private static double Numeric(ExpressionNode node) => DoubleFunction.TryCompile(node, "\u0001", out var f, out _) ? f(0) : double.NaN;
}
