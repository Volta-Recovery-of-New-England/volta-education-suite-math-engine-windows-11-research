using System.Collections.Immutable;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Calculus;

/// <summary>One sampled comparison of a claimed derivative with an independent estimate.</summary>
public sealed record DerivativeSample(double At, double Claimed, double Reference, double Error, bool Agrees);

/// <summary>
/// The outcome of checking a derivative numerically. <see cref="Passed"/> is false when any sampled point disagrees, and when too few points were
/// defined to say anything; a verification that cannot fail would be an assertion, not evidence.
/// </summary>
public sealed record DerivativeVerification(bool Passed, int SamplesUsed, int SamplesSkipped, double MaxError, ImmutableArray<DerivativeSample> Samples, string? Reason = null);

/// <summary>Compares a symbolic derivative with a Richardson-extrapolated central difference of the original at sample points where both are defined.</summary>
public static class DerivativeVerifier
{
    public const int MinimumUsableSamples = 3;

    public static DerivativeVerification Verify(ExpressionNode function, ExpressionNode derivative, string variable, IReadOnlyList<double> points, double relativeTolerance = 1e-5)
    {
        ArgumentNullException.ThrowIfNull(function);
        ArgumentNullException.ThrowIfNull(derivative);
        if (!DoubleFunction.TryCompile(function, variable, out var f, out var fProblem)) return Failed("The function could not be evaluated numerically: " + fProblem);
        if (!DoubleFunction.TryCompile(derivative, variable, out var d, out var dProblem)) return Failed("The derivative could not be evaluated numerically: " + dProblem);
        return VerifyDelegates(f, d, points, relativeTolerance);
    }

    public static DerivativeVerification VerifyDelegates(Func<double, double> f, Func<double, double> claimed, IReadOnlyList<double> points, double relativeTolerance = 1e-5)
    {
        var samples = ImmutableArray.CreateBuilder<DerivativeSample>();
        var skipped = 0;
        var maxError = 0.0;
        foreach (var x in points)
        {
            var claim = claimed(x);
            var reference = Richardson(f, x);
            if (!double.IsFinite(claim) || !double.IsFinite(reference)) { skipped++; continue; }
            var scale = Math.Max(1.0, Math.Max(Math.Abs(claim), Math.Abs(reference)));
            var error = Math.Abs(claim - reference) / scale;
            maxError = Math.Max(maxError, error);
            samples.Add(new(x, claim, reference, error, error <= relativeTolerance));
        }
        var passed = samples.Count >= MinimumUsableSamples && samples.All(static s => s.Agrees);
        var reason = samples.Count < MinimumUsableSamples ? "Fewer than " + MinimumUsableSamples + " sample points were defined for both the function and its derivative."
            : passed ? null : "The claimed derivative disagrees with the finite-difference estimate at " + samples.First(static s => !s.Agrees).At + ".";
        return new(passed, samples.Count, skipped, maxError, samples.ToImmutable(), reason);
    }

    /// <summary>Checks dy/dx of an implicit relation at points on the curve by following the branch with Newton's method and differencing it.</summary>
    public static DerivativeVerification VerifyImplicit(ExpressionNode relation, ExpressionNode claimedSlope, string independent, string dependent,
        IReadOnlyList<(double X, double Y)> pointsOnCurve, double relativeTolerance = 1e-5)
    {
        if (relation is not BinaryExpression { Operator: "==" or "=" } equation) return Failed("The relation is not an equation.");
        var difference = Ex.Sub(equation.Left, equation.Right);
        var compile = Compile2(difference, independent, dependent);
        var slope = Compile2(claimedSlope, independent, dependent);
        if (compile is null || slope is null) return Failed("The relation or its slope could not be evaluated numerically.");
        var samples = ImmutableArray.CreateBuilder<DerivativeSample>();
        var skipped = 0;
        var maxError = 0.0;
        foreach (var (x, y) in pointsOnCurve)
        {
            if (Math.Abs(compile(x, y)) > 1e-8) { skipped++; continue; }
            const double h = 1e-4;
            var plus = FollowBranch(compile, x + h, y);
            var minus = FollowBranch(compile, x - h, y);
            var claim = slope(x, y);
            if (!double.IsFinite(plus) || !double.IsFinite(minus) || !double.IsFinite(claim)) { skipped++; continue; }
            var reference = (plus - minus) / (2 * h);
            var error = Math.Abs(claim - reference) / Math.Max(1.0, Math.Max(Math.Abs(claim), Math.Abs(reference)));
            maxError = Math.Max(maxError, error);
            samples.Add(new(x, claim, reference, error, error <= relativeTolerance));
        }
        var passed = samples.Count >= 1 && samples.All(static s => s.Agrees);
        return new(passed, samples.Count, skipped, maxError, samples.ToImmutable(), passed ? null : samples.Count == 0 ? "No point lay on the curve with a followable branch." : "The claimed slope disagrees with the followed branch.");
    }

    private static double Richardson(Func<double, double> f, double x)
    {
        var h = 1e-3 * Math.Max(1.0, Math.Abs(x));
        double Central(double step) => (f(x + step) - f(x - step)) / (2 * step);
        var a = Central(h);
        var b = Central(h / 2);
        return b + (b - a) / 3;
    }

    private static double FollowBranch(Func<double, double, double> relation, double x, double yStart)
    {
        var y = yStart;
        for (var i = 0; i < 60; i++)
        {
            var value = relation(x, y);
            var step = 1e-7 * Math.Max(1.0, Math.Abs(y));
            var slope = (relation(x, y + step) - relation(x, y - step)) / (2 * step);
            if (!double.IsFinite(value) || !double.IsFinite(slope) || Math.Abs(slope) < 1e-14) return double.NaN;
            var next = y - value / slope;
            if (Math.Abs(next - y) < 1e-13 * Math.Max(1.0, Math.Abs(y))) return next;
            y = next;
        }
        return double.NaN;
    }

    private static Func<double, double, double>? Compile2(ExpressionNode expression, string first, string second)
    {
        return DoubleFunction.TryCompile2(expression, first, second, out var function) ? function : null;
    }

    private static DerivativeVerification Failed(string reason) => new(false, 0, 0, double.NaN, [], reason);
}
