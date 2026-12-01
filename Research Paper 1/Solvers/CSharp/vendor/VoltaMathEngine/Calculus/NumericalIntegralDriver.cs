using System.Collections.Immutable;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Calculus;

/// <summary>
/// Runs a numerical integral through a quadrature provider. K owns what is asked: the segmentation at known singular points, the fixed or adaptive
/// choice, the precision escalation and the independent re-check. The provider owns the arithmetic of each segment.
/// </summary>
internal static class NumericalIntegralDriver
{
    internal static NumericalIntegralReport Run(ExpressionNode integrand, string variable, double lower, double upper, IReadOnlyList<double> breakpoints, IntegralKind kind, DefiniteIntegralOptions options)
    {
        var provider = options.Quadrature;
        var tolerance = options.PrecisionDigits > 0 ? Math.Pow(10, -options.PrecisionDigits) : options.Tolerance;
        NumericalIntegralReport Refused(QuadratureTermination termination, string diagnostic)
            => new(double.NaN, provider.ProviderId, "none", tolerance, double.PositiveInfinity, QuadratureErrorKind.None, false, termination, kind, options.PrecisionDigits, 0, [], [],
                new(NumericalAgreement.NotChecked, double.NaN, double.NaN, "none", diagnostic), diagnostic);

        if (!(tolerance > 0) || double.IsNaN(lower) || double.IsNaN(upper) || lower > upper)
            return Refused(QuadratureTermination.UnsupportedRequest, "The range or the tolerance is not valid for numerical integration.");
        if (Ex.FreeSymbols(integrand).Any(name => name != variable))
            return Refused(QuadratureTermination.UnsupportedRequest, "The integrand still has free parameters, so it has no single numerical value.");
        if (!DoubleFunction.TryCompile(integrand, variable, out var function, out var compileDiagnostic))
            return Refused(QuadratureTermination.UnsupportedRequest, "The integrand cannot be evaluated numerically: " + compileDiagnostic);

        var method = options.FixedPartition is null ? QuadratureMethod.Adaptive : QuadratureMethod.FixedPartition;
        var needed = method == QuadratureMethod.Adaptive ? QuadratureCapabilities.Adaptive : QuadratureCapabilities.FixedPartition;
        var highPrecision = options.PrecisionDigits > 15 || tolerance < 1e-13;
        if (highPrecision) needed |= QuadratureCapabilities.HighPrecision;
        if (double.IsInfinity(lower) || double.IsInfinity(upper)) needed |= QuadratureCapabilities.InfiniteRange;
        if (provider.Capabilities == QuadratureCapabilities.None)
            return Refused(QuadratureTermination.Unavailable, "No numerical quadrature provider is registered, so this integral is available only as an exact object.");
        if ((provider.Capabilities & needed) != needed)
            return Refused(QuadratureTermination.UnsupportedRequest, "The registered provider lacks a required capability: " + (needed & ~provider.Capabilities) + ".");

        var edges = Boundaries(lower, upper, [.. breakpoints, .. Kinks(integrand, variable, lower, upper)]);
        var attempts = new List<int>();
        var digits = highPrecision ? Math.Max(options.PrecisionDigits + 4, 20) : 0;
        Pass pass;
        while (true)
        {
            attempts.Add(digits);
            pass = RunPass(provider, integrand, variable, function, edges, method, tolerance, options, digits, options.FixedPartition);
            var enough = pass.Finished && (digits == 0 || pass.AchievedDigits >= options.PrecisionDigits || pass.Error <= tolerance);
            if (enough || digits == 0 || digits >= options.MaximumPrecisionDigits || !pass.Finished && pass.Termination != QuadratureTermination.ToleranceNotReached) break;
            digits = Math.Min(options.MaximumPrecisionDigits, digits * 2);
        }

        var error = pass.Error;
        var errorKind = pass.ErrorKind;
        if (method == QuadratureMethod.FixedPartition && pass.Finished)
        {
            // A fixed rule has no stopping test of its own; the doubled partition gives an estimate, which refinement alone can leave at zero when a rule aliases.
            var doubled = FixedPartitionPlan.Create(options.FixedPartition!.Rule, options.FixedPartition.Subintervals * 2);
            var second = RunPass(provider, integrand, variable, function, edges, method, tolerance, options, digits, doubled);
            if (second.Finished) { error = Math.Abs(second.Value - pass.Value); errorKind = QuadratureErrorKind.Estimate; }
        }

        var converged = method == QuadratureMethod.Adaptive ? pass.Finished && error <= tolerance : pass.Finished;
        var termination = pass.Finished && method == QuadratureMethod.Adaptive && error > tolerance ? QuadratureTermination.ToleranceNotReached : pass.Termination;
        var verification = options.VerifyNumerically && pass.Finished ? Verify(provider, integrand, variable, function, edges, method, tolerance, options, digits, pass, error) : new(NumericalAgreement.NotChecked, double.NaN, double.NaN, "none", "Verification was not requested or the first evaluation did not finish.");
        var diagnostic = pass.Diagnostic;
        if (verification.Agreement == NumericalAgreement.Disagrees) { converged = false; diagnostic = verification.Note; }
        return new(pass.Value, provider.ProviderId, pass.Method, tolerance, error, errorKind, converged, termination, kind, options.PrecisionDigits, pass.AchievedDigits, [.. attempts],
            pass.Segments, verification, diagnostic);
    }

    /// <summary>
    /// The points where the argument of abs or sign changes sign. The integrand bends or jumps there, and a smooth rule converges slowly across such a point
    /// (abs(sin(1000x)) has 318 of them on [0, 1]), so the range is split at each one. The argument is scanned at 8192 points and each sign change is bisected
    /// to the last bit. More than a thousand points are not split at; the adaptive rule then handles the kinks itself.
    /// </summary>
    private static List<double> Kinks(ExpressionNode integrand, string variable, double lower, double upper)
    {
        var roots = new List<double>();
        if (!double.IsFinite(lower) || !double.IsFinite(upper) || !(upper > lower)) return roots;
        foreach (var node in integrand.TraversePreOrder().OfType<FunctionExpression>().Where(static f => f.Name is "abs" or "sign" && f.Arguments.Length == 1))
        {
            if (!DoubleFunction.TryCompile(node.Arguments[0], variable, out var g, out _)) continue;
            const int samples = 8192;
            var (previousX, previousValue) = (lower, g(lower));
            for (var i = 1; i <= samples; i++)
            {
                var x = i == samples ? upper : lower + (upper - lower) * i / samples;
                var value = g(x);
                if (value == 0 && i < samples) roots.Add(x);
                else if (double.IsFinite(previousValue) && double.IsFinite(value) && previousValue != 0 && value != 0 && previousValue < 0 != value < 0)
                {
                    var (low, high, lowValue) = (previousX, x, previousValue);
                    while (true)
                    {
                        var middle = low + (high - low) / 2;
                        if (middle <= low || middle >= high) break;
                        var middleValue = g(middle);
                        if (!double.IsFinite(middleValue) || middleValue == 0) { low = high = middle; break; }
                        if (middleValue < 0 == lowValue < 0) (low, lowValue) = (middle, middleValue); else high = middle;
                    }
                    roots.Add(low + (high - low) / 2);
                }
                if (roots.Count > 1000) return [];
                (previousX, previousValue) = (x, value);
            }
        }
        return roots;
    }

    private static List<double> Boundaries(double lower, double upper, IReadOnlyList<double> breakpoints)
    {
        var edges = new List<double> { lower };
        edges.AddRange(breakpoints.Where(b => double.IsFinite(b) && b > lower && b < upper).Distinct().Order());
        edges.Add(upper);
        return edges;
    }

    private sealed record Pass(bool Finished, QuadratureTermination Termination, double Value, double Error, QuadratureErrorKind ErrorKind, int AchievedDigits, string Method,
        ImmutableArray<NumericalSegmentReport> Segments, string? Diagnostic);

    private static Pass RunPass(IQuadratureProvider provider, ExpressionNode integrand, string variable, Func<double, double> function, List<double> edges, QuadratureMethod method,
        double tolerance, DefiniteIntegralOptions options, int digits, FixedPartitionPlan? plan)
    {
        var segments = ImmutableArray.CreateBuilder<NumericalSegmentReport>();
        var count = edges.Count - 1;
        double value = 0, error = 0;
        var kind = QuadratureErrorKind.Certified;
        var achieved = int.MaxValue;
        var names = new SortedSet<string>(StringComparer.Ordinal);
        var termination = method == QuadratureMethod.Adaptive ? QuadratureTermination.Converged : QuadratureTermination.FixedRuleCompleted;
        string? diagnostic = null;
        var finished = true;
        for (var i = 0; i < count; i++)
        {
            var request = new QuadratureRequest(integrand, variable, function, edges[i], edges[i + 1], method, tolerance / count, Math.Max(1, options.MaximumEvaluations / count), digits, plan);
            var outcome = provider.Integrate(request);
            segments.Add(new(edges[i], edges[i + 1], outcome));
            names.Add(outcome.Method);
            if (!outcome.Finished || !double.IsFinite(outcome.Value))
            {
                finished = false;
                termination = outcome.Finished ? QuadratureTermination.NonFiniteValue : outcome.Termination;
                diagnostic = outcome.Diagnostic ?? "A segment did not finish.";
                break;
            }
            value += outcome.Value;
            error += outcome.AchievedError;
            kind = (QuadratureErrorKind)Math.Min((int)kind, (int)outcome.ErrorKind);
            achieved = Math.Min(achieved, outcome.AchievedDigits);
        }
        return new(finished, termination, finished ? value : double.NaN, finished ? error : double.PositiveInfinity, finished ? kind : QuadratureErrorKind.None, finished && achieved != int.MaxValue ? achieved : 0,
            string.Join("+", names), segments.ToImmutable(), diagnostic);
    }

    private static NumericalVerification Verify(IQuadratureProvider provider, ExpressionNode integrand, string variable, Func<double, double> function, List<double> edges,
        QuadratureMethod method, double tolerance, DefiniteIntegralOptions options, int digits, Pass first, double error)
    {
        if (method == QuadratureMethod.FixedPartition)
        {
            // Refinement of a fixed rule cannot expose aliasing, so the check is a different method.
            if ((provider.Capabilities & QuadratureCapabilities.Adaptive) == 0)
                return new(NumericalAgreement.SingleEvaluation, double.NaN, double.NaN, "none", "The provider has no adaptive method, so the fixed-partition value has no independent check.");
            var adaptive = RunPass(provider, integrand, variable, function, edges, QuadratureMethod.Adaptive, tolerance, options, digits, null);
            if (!adaptive.Finished) return new(NumericalAgreement.SingleEvaluation, double.NaN, double.NaN, "adaptive", "The independent adaptive run did not finish: " + adaptive.Diagnostic);
            var difference = Math.Abs(adaptive.Value - first.Value);
            var allowed = Math.Max(tolerance, 4 * (error + adaptive.Error));
            return difference <= allowed
                ? new(NumericalAgreement.Agrees, adaptive.Value, difference, "adaptive", "The fixed-partition value agrees with an adaptive run.")
                : new(NumericalAgreement.Disagrees, adaptive.Value, difference, "adaptive", "The fixed-partition value differs from an independent adaptive run by " + difference.ToString("G6", System.Globalization.CultureInfo.InvariantCulture) + ", more than its error estimate allows, so the partition is too coarse to trust.");
        }
        var refined = new List<double> { edges[0] };
        for (var i = 1; i < edges.Count; i++)
        {
            if (double.IsFinite(edges[i - 1]) && double.IsFinite(edges[i])) refined.Add(edges[i - 1] + (edges[i] - edges[i - 1]) / 2);
            refined.Add(edges[i]);
        }
        var second = RunPass(provider, integrand, variable, function, refined, QuadratureMethod.Adaptive, tolerance / 16, options, digits, null);
        if (!second.Finished) return new(NumericalAgreement.SingleEvaluation, double.NaN, double.NaN, "refinement", "The refined run did not finish: " + second.Diagnostic);
        var gap = Math.Abs(second.Value - first.Value);
        return gap <= Math.Max(tolerance, first.Error + second.Error)
            ? new(NumericalAgreement.Agrees, second.Value, gap, "refinement", "A tighter tolerance on a finer segmentation agrees.")
            : new(NumericalAgreement.Disagrees, second.Value, gap, "refinement", "A tighter tolerance on a finer segmentation changed the value by " + gap.ToString("G6", System.Globalization.CultureInfo.InvariantCulture) + ", more than the reported error, so the first value is not trusted.");
    }
}
