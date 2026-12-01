using System.Collections.Immutable;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Calculus;

public enum DerivativeTheoremKind { Rolle, MeanValue, CauchyMeanValue }

/// <summary>A point c inside the open interval where the theorem's equation holds. <see cref="Residual"/> is the checked size of the equation at c.</summary>
public sealed record DerivativeTheoremPoint(ExpressionNode Point, double Approximation, double Residual);

/// <summary>
/// Rolle, the mean value theorem or Cauchy's mean value theorem for one range. The theorem name is available only when every hypothesis was verified;
/// otherwise the result says which one failed or stayed unknown. Located points are reported with their residual and are never claimed to be the only ones.
/// </summary>
public sealed record DerivativeTheoremResult(
    DerivativeTheoremKind Kind,
    CalculusStatus Status,
    TheoremApplication Theorem,
    ExpressionNode? Slope,
    ImmutableArray<DerivativeTheoremPoint> Points,
    bool PointsComplete,
    string? Diagnostic = null)
{
    public bool Applies => Theorem.IsApplicable;
    public string? TheoremName => Applies ? Theorem.Theorem : null;

    /// <summary>True when the hypotheses hold, so a point exists whether or not the solver could name it.</summary>
    public bool GuaranteesAPoint => Applies;
}

public static class DerivativeTheoremAnalyzer
{
    public static DerivativeTheoremResult Rolle(ExpressionNode function, string variable, ExpressionNode lower, ExpressionNode upper)
        => Run(DerivativeTheoremKind.Rolle, function, null, variable, lower, upper);

    public static DerivativeTheoremResult MeanValue(ExpressionNode function, string variable, ExpressionNode lower, ExpressionNode upper)
        => Run(DerivativeTheoremKind.MeanValue, function, null, variable, lower, upper);

    /// <summary>Cauchy's form: a point c with f'(c) (g(b) - g(a)) = g'(c) (f(b) - f(a)). Both functions must satisfy the hypotheses.</summary>
    public static DerivativeTheoremResult CauchyMeanValue(ExpressionNode f, ExpressionNode g, string variable, ExpressionNode lower, ExpressionNode upper)
        => Run(DerivativeTheoremKind.CauchyMeanValue, f, g, variable, lower, upper);

    private static DerivativeTheoremResult Run(DerivativeTheoremKind kind, ExpressionNode f, ExpressionNode? g, string variable, ExpressionNode lower, ExpressionNode upper)
    {
        ArgumentNullException.ThrowIfNull(f);
        ArgumentException.ThrowIfNullOrWhiteSpace(variable);
        var name = kind switch { DerivativeTheoremKind.Rolle => "rolle-theorem", DerivativeTheoremKind.MeanValue => "mean-value-theorem", _ => "cauchy-mean-value-theorem" };
        CalculusInterval closed;
        CalculusInterval open;
        try
        {
            closed = CalculusInterval.Closed(lower, upper);
            open = CalculusInterval.Open(lower, upper);
        }
        catch (ArgumentException exception)
        {
            return Refused(kind, name, exception.Message);
        }
        if (closed.Width <= 0) return Refused(kind, name, "The range must have a positive width.");

        var prerequisites = new List<TheoremPrerequisite>();
        var functions = g is null ? new[] { (Label: "The function", Node: f) } : new[] { (Label: "The first function", Node: f), (Label: "The second function", Node: g) };
        var derivatives = new List<ExpressionNode?>();
        foreach (var (label, node) in functions)
        {
            var continuity = ContinuityAnalyzer.OnInterval(node, variable, closed);
            prerequisites.Add(new(label + " is continuous on the closed range", continuity.Status switch
            {
                IntervalContinuityStatus.Continuous => PrerequisiteStatus.Verified,
                IntervalContinuityStatus.HasDiscontinuity => PrerequisiteStatus.Disproven,
                _ => PrerequisiteStatus.Unknown
            }, "Continuity check on " + closed + ": " + continuity.Status + "."));
            var derivative = new CalculusDifferentiator().Differentiate(node, variable);
            derivatives.Add(derivative.IsExact ? derivative.Expression : null);
            prerequisites.Add(Differentiable(label, node, derivative, variable, open, continuity.Status == IntervalContinuityStatus.Continuous));
        }

        var fa = Ex.SimplifyKeeping(Ex.Substitute(f, variable, lower), []);
        var fb = Ex.SimplifyKeeping(Ex.Substitute(f, variable, upper), []);
        ExpressionNode? slope = null;
        ExpressionNode? equation = null;
        var fPrime = derivatives[0];
        if (kind == DerivativeTheoremKind.Rolle)
        {
            prerequisites.Add(EqualEnds(fa, fb));
            if (fPrime is not null) equation = fPrime;
        }
        else if (kind == DerivativeTheoremKind.MeanValue)
        {
            slope = Ex.SimplifyKeeping(Ex.Div(Ex.Sub(fb, fa), Ex.Sub(upper, lower)), []);
            if (fPrime is not null) equation = Ex.Sub(fPrime, slope);
        }
        else
        {
            var ga = Ex.SimplifyKeeping(Ex.Substitute(g!, variable, lower), []);
            var gb = Ex.SimplifyKeeping(Ex.Substitute(g!, variable, upper), []);
            if (fPrime is not null && derivatives[1] is { } gPrime)
                equation = Ex.Sub(Ex.Mul(fPrime, Ex.Sub(gb, ga)), Ex.Mul(gPrime, Ex.Sub(fb, fa)));
        }

        var theorem = new TheoremApplication(name, [.. prerequisites]);
        var points = ImmutableArray<DerivativeTheoremPoint>.Empty;
        var complete = false;
        string? diagnostic = null;
        if (!theorem.IsApplicable)
            diagnostic = "A hypothesis was " + (theorem.Status == PrerequisiteStatus.Disproven ? "disproven" : "not established") + ", so the theorem is not cited and no point is guaranteed.";
        if (equation is not null)
        {
            var roots = SingularityAnalyzer.RootsOf(Ex.SimplifyKeeping(equation, []), variable, open);
            var located = ImmutableArray.CreateBuilder<DerivativeTheoremPoint>();
            if (DoubleFunction.TryCompile(equation, variable, out var residual, out _))
                foreach (var root in roots.Roots)
                {
                    var size = Math.Abs(residual(root.Approximation));
                    if (root.Approximation > closed.LowerValue && root.Approximation < closed.UpperValue && double.IsFinite(size) && size < 1e-7)
                        located.Add(new(root.Point, root.Approximation, size));
                }
            points = located.ToImmutable();
            complete = roots.Complete;
            if (theorem.IsApplicable && points.IsEmpty)
            {
                // The hypotheses guarantee a point. When the equation has no closed-form root the point is located numerically and is flagged as an approximation.
                if (DoubleFunction.TryCompile(equation, variable, out var function, out _))
                    points = [.. AccumulationAnalyzer.LocateEqualValues(function, closed.LowerValue, closed.UpperValue, 0)
                        .Where(static p => p.Residual < 1e-7).Select(static p => new DerivativeTheoremPoint(Ex.Literal(p.At), p.At, p.Residual))];
                complete = false;
                diagnostic = points.IsEmpty
                    ? "The hypotheses hold, so a point exists, but it could not be located."
                    : "The equation has no exact root the solver could name, so the points are numerical approximations and the list may not be complete.";
            }
        }
        else diagnostic ??= "The derivative could not be found exactly.";
        return new(kind, theorem.IsApplicable ? CalculusStatus.Exact : CalculusStatus.Unevaluated, theorem, slope, points, complete, diagnostic);
    }

    private static DerivativeTheoremResult Refused(DerivativeTheoremKind kind, string name, string why)
        => new(kind, CalculusStatus.Unsupported, new(name, [new("The range is a proper closed interval", PrerequisiteStatus.Disproven, why)]), null, [], false, why);

    private static TheoremPrerequisite Differentiable(string label, ExpressionNode node, DerivativeResult derivative, string variable, CalculusInterval open, bool continuousOnClosed)
    {
        var hypothesis = label + " is differentiable on the open range";
        if (!derivative.IsExact || derivative.Expression is null)
            return new(hypothesis, PrerequisiteStatus.Unknown, "The derivative could not be found exactly.");
        var derivativeContinuity = ContinuityAnalyzer.OnInterval(derivative.Expression, variable, open);
        if (derivativeContinuity.Status == IntervalContinuityStatus.Continuous)
            return new(hypothesis, PrerequisiteStatus.Verified, "The derivative formula is defined and continuous at every point of " + open + ".");
        if (derivativeContinuity.Status == IntervalContinuityStatus.HasDiscontinuity && continuousOnClosed)
        {
            foreach (var point in derivativeContinuity.Discontinuities)
            {
                var left = CalculusLimits.Evaluate(LimitRequest.At(derivative.Expression, variable, point.Point, LimitDirection.FromLeft));
                var right = CalculusLimits.Evaluate(LimitRequest.At(derivative.Expression, variable, point.Point, LimitDirection.FromRight));
                if (Breaks(left, right))
                    return new(hypothesis, PrerequisiteStatus.Disproven, "At " + point.Point.CanonicalForm + " the function is continuous but its slope from the two sides is not the same finite number, so it has no derivative there.");
            }
        }
        return new(hypothesis, PrerequisiteStatus.Unknown, "The derivative formula fails to be continuous somewhere on " + open + ", which does not by itself show the function is not differentiable.");
    }

    private static bool Breaks(LimitResult left, LimitResult right)
    {
        if (left.Outcome is LimitOutcome.PositiveInfinity or LimitOutcome.NegativeInfinity || right.Outcome is LimitOutcome.PositiveInfinity or LimitOutcome.NegativeInfinity) return true;
        if (left.Outcome != LimitOutcome.Finite || right.Outcome != LimitOutcome.Finite || left.Value is null || right.Value is null) return false;
        var a = Numeric(left.Value);
        var b = Numeric(right.Value);
        return double.IsFinite(a) && double.IsFinite(b) && Math.Abs(a - b) > 1e-9 * Math.Max(1, Math.Max(Math.Abs(a), Math.Abs(b)));
    }

    private static TheoremPrerequisite EqualEnds(ExpressionNode fa, ExpressionNode fb)
    {
        const string hypothesis = "The function takes the same value at both ends";
        var difference = Ex.SimplifyKeeping(Ex.Sub(fa, fb), []);
        if (Ex.IsZero(difference)) return new(hypothesis, PrerequisiteStatus.Verified, "The two end values simplify to the same number.");
        var gap = Numeric(difference);
        if (double.IsFinite(gap) && Math.Abs(gap) > 1e-9) return new(hypothesis, PrerequisiteStatus.Disproven, "The end values differ by about " + gap.ToString("G6", System.Globalization.CultureInfo.InvariantCulture) + ".");
        return new(hypothesis, PrerequisiteStatus.Unknown, "The end values agree numerically but were not shown equal exactly.");
    }

    private static double Numeric(ExpressionNode node) => DoubleFunction.TryCompile(node, "\u0001", out var function, out _) ? function(0) : double.NaN;
}
