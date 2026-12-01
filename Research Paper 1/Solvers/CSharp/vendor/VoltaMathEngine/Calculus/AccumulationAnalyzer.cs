using System.Collections.Immutable;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Calculus;

/// <summary>
/// Accumulation functions, variable-limit differentiation, average value, net change and the explanations that go with them. Every theorem is recorded with
/// each hypothesis, and a theorem name is offered only when all of them are verified. A result is still reported without the name when the direct check holds.
/// </summary>
public static class AccumulationAnalyzer
{
    public static AccumulationResult Accumulate(AccumulationRequest request)
    {
        ArgumentNullException.ThrowIfNull(request);
        var t = request.IntegrationVariable;
        var x = request.Variable;
        var steps = new List<CalculusRuleStep>();
        var hull = Hull(request.Lower, request.Domain);
        var continuity = ContinuityAnalyzer.OnInterval(request.Integrand, t, hull);

        var theorem = new TheoremApplication("fundamental-theorem-part-1", [
            new("The integrand is continuous on the closed range from the lower limit across the whole domain", ToStatus(continuity.Status), continuity.Status switch
            {
                IntervalContinuityStatus.Continuous => "No discontinuity was found and the search was complete on " + hull + ".",
                IntervalContinuityStatus.HasDiscontinuity => "A discontinuity was found at " + string.Join(", ", continuity.Discontinuities.Select(static d => d.Point.CanonicalForm)) + ".",
                _ => "The search for discontinuities on " + hull + " could not be completed."
            }),
            new("The lower limit is a constant", PrerequisiteStatus.Verified, "The lower limit does not depend on " + x + ".")]);

        var antiderivative = SymbolicIntegrator.Integrate(request.Integrand, t);
        if (!antiderivative.IsExact)
        {
            steps.Add(new("accumulation-function", "No verified antiderivative was found, so the accumulation function is kept as an unevaluated object."));
            return new(CalculusStatus.Unevaluated, request, null, null, false, continuity, antiderivative, [theorem], [.. steps],
                "The accumulation function has no closed form among the supported antiderivatives; this does not mean it has none.");
        }

        var conditions = new List<DomainCondition>();
        var upper = Ex.Substitute(antiderivative.Antiderivative, t, Ex.Sym(x));
        var lower = Ex.SimplifyKeeping(Ex.Substitute(antiderivative.Antiderivative, t, request.Lower), conditions);
        var lowerValue = Numeric(lower);
        if (!double.IsFinite(lowerValue))
        {
            steps.Add(new("accumulation-function", "The antiderivative is not defined at the lower limit, so no closed form is offered."));
            return new(CalculusStatus.Unevaluated, request, null, null, false, continuity, antiderivative, [theorem], [.. steps],
                "The antiderivative is undefined at the lower limit.");
        }
        var closed = Ex.SimplifyKeeping(Ex.Sub(upper, lower), conditions);
        steps.Add(new("accumulation-function", "The accumulation is F(" + x + ") - F(" + request.Lower.CanonicalForm + ") for the verified antiderivative F.", request.Integrand, closed));

        var derivative = new CalculusDifferentiator().Differentiate(closed, x);
        var target = Ex.Substitute(request.Integrand, t, Ex.Sym(x));
        var matches = false;
        if (derivative.IsExact && derivative.Expression is not null)
        {
            var points = Samples(hull, 41);
            var check = DerivativeVerifier.Verify(closed, derivative.Expression, x, points);
            var direct = DoubleFunction.TryCompile(target, x, out var integrandFunction, out _) && DoubleFunction.TryCompile(derivative.Expression, x, out var derivativeFunction, out _)
                && Agreement(integrandFunction, derivativeFunction, SamplesIn(request.Domain), out var agreeing) && agreeing >= 3;
            matches = check.Passed && direct;
            steps.Add(new("fundamental-theorem-part-1", matches
                ? "The derivative of the accumulation equals the integrand at every defined sample point."
                : "The derivative of the accumulation did not match the integrand at the sample points.", closed, derivative.Expression));
        }
        var status = matches ? CalculusStatus.Exact : CalculusStatus.Unevaluated;
        return new(status, request, matches ? closed : null, derivative.Expression, matches, continuity, antiderivative, [theorem], [.. steps],
            matches ? null : "The closed form could not be confirmed against the integrand.");
    }

    public static VariableLimitDerivative DifferentiateVariableLimits(ExpressionNode integrand, string integrationVariable, string variable, ExpressionNode? lowerLimit, ExpressionNode? upperLimit, CalculusInterval domain)
    {
        ArgumentNullException.ThrowIfNull(integrand);
        ArgumentNullException.ThrowIfNull(domain);
        var steps = new List<CalculusRuleStep>();
        VariableLimitDerivative Refuse(CalculusStatus status, string diagnostic, ImmutableArray<TheoremApplication>? theorems = null)
            => new(status, integrand, integrationVariable, variable, lowerLimit, upperLimit, null, theorems ?? [], [.. steps], false, diagnostic);
        if (lowerLimit is null && upperLimit is null) return Refuse(CalculusStatus.Unsupported, "At least one limit must depend on the variable.");
        if (lowerLimit is null || upperLimit is null) return Refuse(CalculusStatus.Unsupported, "An infinite limit makes the integral improper; differentiating through it needs its convergence established first.");
        if (!domain.IsBounded) return Refuse(CalculusStatus.Unsupported, "The domain of the variable must be bounded so the range swept by the limits can be checked.");
        if (Ex.Mentions(integrand, variable) && variable != integrationVariable) return Refuse(CalculusStatus.Unsupported, "The integrand also depends on the outer variable, which needs differentiation under the integral sign and is not covered by this rule.");

        var differentiator = new CalculusDifferentiator();
        var upperDerivative = differentiator.Differentiate(upperLimit, variable);
        var lowerDerivative = differentiator.Differentiate(lowerLimit, variable);
        if (!upperDerivative.IsExact || !lowerDerivative.IsExact || upperDerivative.Expression is null || lowerDerivative.Expression is null)
            return Refuse(CalculusStatus.Unevaluated, "A limit could not be differentiated exactly.");

        // The values the limits take across the domain decide which stretch of the integrand must be continuous.
        var gF = DoubleFunction.Compile(lowerLimit, variable);
        var hF = DoubleFunction.Compile(upperLimit, variable);
        double low = double.PositiveInfinity, high = double.NegativeInfinity;
        foreach (var point in SamplesIn(domain))
        {
            foreach (var value in new[] { gF(point), hF(point) })
            {
                if (!double.IsFinite(value)) continue;
                low = Math.Min(low, value);
                high = Math.Max(high, value);
            }
        }
        var rangeKnown = double.IsFinite(low) && double.IsFinite(high);
        var reach = rangeKnown ? CalculusInterval.Closed(low, Math.Max(low, high)) : domain;
        var continuity = ContinuityAnalyzer.OnInterval(integrand, integrationVariable, reach);
        var theorem = new TheoremApplication("fundamental-theorem-part-1-chain-rule", [
            new("The integrand is continuous over every value either limit takes on the domain", rangeKnown ? ToStatus(continuity.Status) : PrerequisiteStatus.Unknown,
                rangeKnown ? "Checked on " + reach + "; " + continuity.Status + "." : "The limits were not finite at the sample points."),
            new("Both limits are differentiable on the domain", PrerequisiteStatus.Verified, "Each limit has an exact derivative.")]);

        var integrandAtUpper = Ex.Substitute(integrand, integrationVariable, upperLimit);
        var integrandAtLower = Ex.Substitute(integrand, integrationVariable, lowerLimit);
        var conditions = new List<DomainCondition>();
        var result = Ex.SimplifyKeeping(Ex.Sub(Ex.Mul(integrandAtUpper, upperDerivative.Expression), Ex.Mul(integrandAtLower, lowerDerivative.Expression)), conditions);
        steps.Add(new("variable-limit-differentiation", "The derivative is f(h) h' - f(g) g' for upper limit h and lower limit g.", integrand, result));

        // An independent check against the closed form of the integral, when one exists.
        var checkedAgainst = false;
        var antiderivative = SymbolicIntegrator.Integrate(integrand, integrationVariable);
        if (antiderivative.IsExact)
        {
            var closed = Ex.Sub(Ex.Substitute(antiderivative.Antiderivative, integrationVariable, upperLimit), Ex.Substitute(antiderivative.Antiderivative, integrationVariable, lowerLimit));
            if (DoubleFunction.TryCompile(closed, variable, out var closedFunction, out _) && DoubleFunction.TryCompile(result, variable, out var resultFunction, out _))
            {
                var verification = DerivativeVerifier.VerifyDelegates(closedFunction, resultFunction, SamplesIn(domain));
                checkedAgainst = verification.Passed;
                steps.Add(new("variable-limit-differentiation", verification.Passed
                    ? "The result agrees with a finite-difference derivative of the integral's closed form."
                    : "The result disagrees with the closed form: " + verification.Reason));
                if (!verification.Passed) return Refuse(CalculusStatus.Unevaluated, "The chain-rule result did not match the closed form, so it is not reported: " + verification.Reason, [theorem]);
            }
        }
        return new(CalculusStatus.Exact, integrand, integrationVariable, variable, lowerLimit, upperLimit, result, [theorem], [.. steps], checkedAgainst,
            checkedAgainst ? null : "No closed form was available to check against, so the result rests on the chain rule alone.");
    }

    public static AverageValueResult AverageValue(ExpressionNode integrand, string variable, ExpressionNode lower, ExpressionNode upper, DefiniteIntegralOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(integrand);
        var steps = new List<CalculusRuleStep>();
        AverageValueResult Refuse(CalculusStatus status, string diagnostic) => new(status, integrand, variable, lower, upper, null, null, [], [], [.. steps], diagnostic);
        var a = Numeric(lower);
        var b = Numeric(upper);
        if (!double.IsFinite(a) || !double.IsFinite(b)) return Refuse(CalculusStatus.Unsupported, "The bounds must be finite constants.");
        if (!(a < b)) return Refuse(CalculusStatus.Unsupported, "The average value needs a range of positive length; the lower bound must be below the upper bound.");

        var integral = DefiniteIntegrator.Integrate(new(integrand, variable, lower, upper), options);
        var continuity = ContinuityAnalyzer.OnInterval(integrand, variable, CalculusInterval.Closed(lower, upper));
        var theorem = new TheoremApplication("mean-value-theorem-for-integrals", [
            new("The integrand is continuous on the closed range", ToStatus(continuity.Status), "Continuity check on [" + lower.CanonicalForm + ", " + upper.CanonicalForm + "]: " + continuity.Status + "."),
            new("The range has positive length", PrerequisiteStatus.Verified, "The lower bound is below the upper bound.")]);

        ExpressionNode? average = null;
        double? approximation = null;
        var status = CalculusStatus.Unevaluated;
        if (integral.IsExact)
        {
            average = Ex.SimplifyKeeping(Ex.Div(integral.ExactValue!, Ex.Sub(upper, lower)), []);
            approximation = Numeric(average);
            status = CalculusStatus.Exact;
            steps.Add(new("average-value", "The average is the integral divided by the length of the range.", integral.ExactValue, average));
        }
        else if (integral.HasApproximation)
        {
            approximation = integral.Numerical!.Value / (b - a);
            status = CalculusStatus.Unevaluated;
            steps.Add(new("average-value", "No exact value was found; the average is the numerical integral divided by the length of the range, so it is an approximation."));
        }
        else
        {
            return new(integral.Status, integrand, variable, lower, upper, null, null, [], [theorem], [.. steps], integral.Diagnostic ?? "The integral could not be evaluated.");
        }

        var points = ImmutableArray<MeanValuePoint>.Empty;
        if (theorem.IsApplicable && approximation is { } target && DoubleFunction.TryCompile(integrand, variable, out var function, out _))
        {
            points = [.. LocateEqualValues(function, a, b, target)];
            steps.Add(new("mean-value-theorem-for-integrals", points.Length == 0
                ? "The theorem guarantees a point where the integrand equals its average, but none was located numerically at the sampling used."
                : "Points where the integrand equals its average were located numerically; there may be others."));
        }
        return new(status, integrand, variable, lower, upper, average, approximation, points, [theorem], [.. steps], null);
    }

    public static NetChangeResult NetChange(ExpressionNode rate, string variable, ExpressionNode lower, ExpressionNode upper, DefiniteIntegralOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(rate);
        var steps = new List<CalculusRuleStep>();
        NetChangeResult Refuse(CalculusStatus status, string diagnostic) => new(status, rate, variable, lower, upper, null, null, null, [], false, [.. steps], diagnostic);
        var a = Numeric(lower);
        var b = Numeric(upper);
        if (!double.IsFinite(a) || !double.IsFinite(b)) return Refuse(CalculusStatus.Unsupported, "The bounds must be finite constants.");
        var integral = DefiniteIntegrator.Integrate(new(rate, variable, lower, upper), options);
        ExpressionNode? net = integral.IsExact ? integral.ExactValue : null;
        double? approximate = net is not null ? Numeric(net) : integral.HasApproximation ? integral.Numerical!.Value : null;
        if (approximate is null) return Refuse(integral.Status, integral.Diagnostic ?? "The net change could not be evaluated.");
        steps.Add(new("net-change", "The net change is the integral of the rate over the range.", rate, net));

        double? total = null;
        var changes = ImmutableArray<double>.Empty;
        var complete = false;
        var antiderivative = SymbolicIntegrator.Integrate(rate, variable);
        if (antiderivative.IsExact && DoubleFunction.TryCompile(rate, variable, out var rateFunction, out _) && DoubleFunction.TryCompile(antiderivative.Antiderivative, variable, out var potential, out _))
        {
            var lo = Math.Min(a, b);
            var hi = Math.Max(a, b);
            var roots = LocateEqualValues(rateFunction, lo, hi, 0).Select(static p => p.At).ToList();
            changes = [.. roots];
            var edges = new List<double> { lo };
            edges.AddRange(roots.Where(r => r > lo && r < hi));
            edges.Add(hi);
            var sum = 0.0;
            for (var i = 0; i + 1 < edges.Count; i++) sum += Math.Abs(potential(edges[i + 1]) - potential(edges[i]));
            total = double.IsFinite(sum) ? sum : null;
            complete = antiderivative.IsExact;
            steps.Add(new("net-change-total", "The total magnitude adds the absolute change over each stretch between sign changes of the rate; sign changes were located numerically."));
        }
        return new(net is not null ? CalculusStatus.Exact : CalculusStatus.Unevaluated, rate, variable, lower, upper, net, approximate, total, changes, complete, [.. steps],
            net is null ? "Only a numerical value is available." : null);
    }

    public static AccumulationTable BuildTable(AccumulationRequest request, IReadOnlyList<double> points, DefiniteIntegralOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(request);
        ArgumentNullException.ThrowIfNull(points);
        var accumulation = Accumulate(request);
        var rows = ImmutableArray.CreateBuilder<AccumulationRow>();
        Func<double, double>? closed = accumulation.IsExact && DoubleFunction.TryCompile(accumulation.ClosedForm!, request.Variable, out var compiled, out _) ? compiled : null;
        foreach (var at in points)
        {
            if (!request.Domain.ContainsApproximately(at))
            {
                rows.Add(new(at, null, null, null, AccumulationRowBasis.Unavailable, "The point lies outside the accumulation domain."));
                continue;
            }
            if (closed is not null)
            {
                var value = closed(at);
                var exact = Ex.SimplifyKeeping(Ex.Substitute(accumulation.ClosedForm!, request.Variable, Ex.Literal(at)), []);
                rows.Add(double.IsFinite(value)
                    ? new(at, exact, value, 0, AccumulationRowBasis.ClosedForm, "Evaluated from the closed form.")
                    : new(at, null, null, null, AccumulationRowBasis.Unavailable, "The closed form is not defined at this point."));
                continue;
            }
            var numeric = DefiniteIntegrator.Integrate(new(request.Integrand, request.IntegrationVariable, request.Lower, Ex.Literal(at)), options);
            rows.Add(numeric.HasApproximation
                ? new(at, null, numeric.Numerical!.Value, numeric.Numerical.AchievedError, AccumulationRowBasis.Numerical, "Computed numerically by " + numeric.Numerical.ProviderId + ".")
                : new(at, null, null, null, AccumulationRowBasis.Unavailable, numeric.Diagnostic ?? "No closed form and no numerical provider."));
        }
        return new(request, rows.ToImmutable(), rows.All(static r => r.Basis != AccumulationRowBasis.Unavailable));
    }

    /// <summary>A worked statement of the fundamental theorem. The name is given only when every hypothesis is verified; otherwise the lines say what was missing.</summary>
    public static FundamentalTheoremExplanation Explain(TheoremApplication theorem, string part)
    {
        ArgumentNullException.ThrowIfNull(theorem);
        var lines = new List<string>();
        var named = theorem.IsApplicable;
        var label = part == "2" ? "the second part of the fundamental theorem of calculus" : "the first part of the fundamental theorem of calculus";
        lines.Add(part == "2"
            ? "If f is continuous on [a, b] and F is an antiderivative of f, then the integral of f from a to b equals F(b) - F(a)."
            : "If f is continuous on an interval containing a, then A(x), the integral of f from a to x, is differentiable and A'(x) = f(x).");
        foreach (var p in theorem.Prerequisites) lines.Add((p.Status == PrerequisiteStatus.Verified ? "Verified: " : p.Status == PrerequisiteStatus.Disproven ? "Not satisfied: " : "Not established: ") + p.Hypothesis + ". " + p.Evidence);
        lines.Add(named
            ? "Every hypothesis holds, so " + label + " applies."
            : "Not every hypothesis was verified, so the result is not attributed to " + label + ".");
        return new(part, named, named ? theorem.Theorem : null, [.. lines], theorem.Prerequisites);
    }

    // ---- helpers ----

    private static PrerequisiteStatus ToStatus(IntervalContinuityStatus status) => status switch
    {
        IntervalContinuityStatus.Continuous => PrerequisiteStatus.Verified,
        IntervalContinuityStatus.HasDiscontinuity => PrerequisiteStatus.Disproven,
        _ => PrerequisiteStatus.Unknown
    };

    private static double Numeric(ExpressionNode node) => DoubleFunction.TryCompile(node, "\u0001", out var f, out _) ? f(0) : double.NaN;

    private static CalculusInterval Hull(ExpressionNode lower, CalculusInterval domain)
    {
        var a = Numeric(lower);
        var low = Math.Min(a, domain.LowerValue);
        var high = Math.Max(a, domain.UpperValue);
        return CalculusInterval.Closed(low, high);
    }

    private static IReadOnlyList<double> Samples(CalculusInterval interval, int count)
    {
        var list = new List<double>(count);
        for (var i = 0; i < count; i++) list.Add(interval.LowerValue + interval.Width * (i + 0.5) / count);
        return list;
    }

    private static IReadOnlyList<double> SamplesIn(CalculusInterval domain) => Samples(domain, 41);

    private static bool Agreement(Func<double, double> expected, Func<double, double> actual, IReadOnlyList<double> points, out int agreeing)
    {
        agreeing = 0;
        foreach (var p in points)
        {
            var e = expected(p);
            var v = actual(p);
            if (!double.IsFinite(e) || !double.IsFinite(v)) continue;
            if (Math.Abs(e - v) > 1e-7 * Math.Max(1, Math.Abs(e))) return false;
            agreeing++;
        }
        return true;
    }

    /// <summary>Points in [a, b] where f(x) = target, found by scanning for sign changes and refining by bisection. Each is re-evaluated to report its residual.</summary>
    internal static IEnumerable<MeanValuePoint> LocateEqualValues(Func<double, double> f, double a, double b, double target)
    {
        const int cells = 600;
        var found = new List<MeanValuePoint>();
        var previousX = a;
        var previous = f(a) - target;
        for (var i = 1; i <= cells; i++)
        {
            var x = a + (b - a) * i / cells;
            var current = f(x) - target;
            if (double.IsFinite(previous) && double.IsFinite(current))
            {
                if (current == 0) AddPoint(found, f, x, target);
                else if (i == 1 && previous == 0) AddPoint(found, f, previousX, target);
                else if (previous * current < 0)
                {
                    double lo = previousX, hi = x, flo = previous;
                    for (var step = 0; step < 100; step++)
                    {
                        var mid = (lo + hi) / 2;
                        var fm = f(mid) - target;
                        if (!double.IsFinite(fm)) break;
                        if (fm == 0) { lo = hi = mid; break; }
                        if (flo * fm < 0) hi = mid; else { lo = mid; flo = fm; }
                    }
                    AddPoint(found, f, (lo + hi) / 2, target);
                }
            }
            previousX = x;
            previous = current;
        }
        return found;
    }

    private static void AddPoint(List<MeanValuePoint> found, Func<double, double> f, double at, double target)
    {
        if (found.Any(p => Math.Abs(p.At - at) < 1e-9)) return;
        var value = f(at);
        found.Add(new(at, value, Math.Abs(value - target)));
    }
}
