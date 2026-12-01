using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.MinimalSurfaces;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Graphing.Analysis;

internal static partial class GraphAnalysisOperations
{
    /// <summary>
    /// areabetween(f, g, x, a, b). The crossings of f and g inside (a, b) split the interval; on each piece f − g keeps one sign, so the area is the sum
    /// of the absolute values of the pieces' signed integrals. Crossings are exact (real roots isolated exactly) when f − g is a polynomial, and found
    /// by sign changes on a fine grid refined by bisection otherwise. Each piece is integrated by the definite integrator, exactly when it can.
    /// </summary>
    private static SymbolicResult AreaBetween(FunctionExpression call)
    {
        var f = call.Arguments[0];
        var g = call.Arguments[1];
        var x = Name(call.Arguments[2], "variable");
        var a = call.Arguments[3];
        var b = call.Arguments[4];
        double lo = Number(a, "lower limit"), hi = Number(b, "upper limit");
        if (!(lo < hi)) throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, "the lower limit must be less than the upper limit");
        var h = Normal(Ex.Sub(f, g));
        var notes = new List<string?>();
        var exactCrossings = true;
        var crossings = new List<(double At, ExpressionNode Node)>();
        if (SparsePolynomial.TryFromExpression(h, out var polynomial) && polynomial.Terms.Keys.All(m => m.Exponents.Keys.All(k => k == x)) && !polynomial.IsZero)
        {
            var roots = PolynomialRealRoots.Analyze(polynomial, x, CasResourceProfile.Standard);
            if (!roots.Complete) throw new GraphAnalysisRefusal(GraphAnalysisCodes.ResourceLimited, $"the real roots of f − g were not all isolated: {roots.IncompleteReason}");
            foreach (var root in roots.Roots)
            {
                var at = root.Approximate();
                if (at > lo && at < hi) crossings.Add((at, root.ToRadicalExpression()));
                if (at > lo && at < hi && root.Multiplicity % 2 == 0) notes.Add($"At x = {Show(root.ToRadicalExpression())} the graphs touch without crossing (a root of even multiplicity {root.Multiplicity}).");
            }
            notes.Add("f − g is a polynomial, so its real roots in the interval were isolated exactly.");
        }
        else
        {
            exactCrossings = false;
            var d = Compile(h, x);
            const int grid = 4000;
            var step = (hi - lo) / grid;
            var previous = d(lo + step * 1e-9);
            for (var i = 1; i <= grid; i++)
            {
                var t = i == grid ? hi - step * 1e-9 : lo + i * step;
                var value = d(t);
                if (double.IsFinite(previous) && double.IsFinite(value) && Math.Sign(previous) * Math.Sign(value) < 0)
                {
                    double l = t - step, r = t, fl = previous;
                    for (var k = 0; k < 200 && r - l > 1e-15 * Math.Max(1, Math.Abs(l)); k++)
                    {
                        var m = (l + r) / 2; var fm = d(m);
                        if (Math.Sign(fm) == Math.Sign(fl)) { l = m; fl = fm; } else r = m;
                    }
                    crossings.Add(((l + r) / 2, Rounded((l + r) / 2)));
                }
                previous = value;
            }
            notes.Add($"f − g is not a polynomial, so its sign changes were found on a grid of {grid} steps and refined by bisection; a touching point without a sign change does not split the area and is not listed.");
        }
        crossings.Sort(static (p, q) => p.At.CompareTo(q.At));

        var bounds = new List<ExpressionNode> { a };
        bounds.AddRange(crossings.Select(static c => c.Node));
        bounds.Add(b);
        var options = new DefiniteIntegralOptions { Quadrature = new NumericalQuadratureProvider() };
        var allExact = exactCrossings;
        ExpressionNode? signedExact = Ex.Int(0), areaExact = Ex.Int(0);
        double signed = 0, area = 0;
        var pieces = new List<string>();
        for (var i = 0; i + 1 < bounds.Count; i++)
        {
            var result = DefiniteIntegrator.Integrate(new DefiniteIntegralRequest(h, x, bounds[i], bounds[i + 1]), options);
            double value;
            if (result.IsExact && NumericalOperationsBridge.TryConstant(result.ExactValue!, out var exact) && exactCrossings)
            {
                value = exact;
                var piece = Tidy(result.ExactValue!);
                signedExact = signedExact is null ? null : Tidy(Ex.Add(signedExact, piece));
                areaExact = areaExact is null ? null : Tidy(Ex.Add(areaExact, value < 0 ? Ex.Neg(piece) : piece));
                pieces.Add($"[{Show(bounds[i])}, {Show(bounds[i + 1])}]: {Show(piece)}");
            }
            else if (result.IsExact && NumericalOperationsBridge.TryConstant(result.ExactValue!, out var atDecimalBounds))
            {
                // A crossing found numerically is a decimal, so an exact antiderivative evaluated there is only as good as that decimal.
                value = atDecimalBounds;
                allExact = false; signedExact = null; areaExact = null;
                pieces.Add($"[{Show(bounds[i])}, {Show(bounds[i + 1])}]: {Show(value)}");
            }
            else if (result.Numerical is { } numerical && double.IsFinite(numerical.Value))
            {
                value = numerical.Value;
                allExact = false; signedExact = null; areaExact = null;
                pieces.Add($"[{Show(bounds[i])}, {Show(bounds[i + 1])}]: {Show(value)} (numerical, error about {Show(numerical.AchievedError)})");
            }
            else throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, $"the integral of f − g over [{Show(bounds[i])}, {Show(bounds[i + 1])}] was not computed: {result.Diagnostic}");
            signed += value;
            area += Math.Abs(value);
        }
        notes.Add("Signed integral of f − g on each piece: " + string.Join("; ", pieces) + ".");
        notes.Add($"Total area {Show(area)}, signed integral {Show(signed)}.");
        var answer = Ex.Fn("vector", List(crossings.Select(static c => c.Node)), signedExact ?? Rounded(signed), areaExact ?? Rounded(area));
        notes.Insert(0, "Read as vector(crossings inside the interval, signed integral of f − g, total area).");
        return Report(AreaBetweenName, answer, allExact && signedExact is not null ? ApproximationStatus.Exact : ApproximationStatus.Numerical, notes);
    }

    /// <summary>The shorter of the two simplifier outputs, so sums of radicals collapse when either simplifier can collapse them.</summary>
    private static ExpressionNode Tidy(ExpressionNode expression)
    {
        var first = ReduceSurd(Simplify(expression));
        var engine = SymbolicEngine.Simplify(first, new SymbolicContext(AssumptionContext.Empty));
        return engine.IsSuccess && engine.Expression is { } second && Show(second).Length < Show(first).Length ? second : first;
    }

    /// <summary>The iterates of x → g(x) from x0 and what they settle on: a fixed point, a cycle of some period, divergence, or nothing within n steps.</summary>
    internal sealed record CobwebRun(IReadOnlyList<double> Iterates, string Outcome, IReadOnlyList<double> Limit, double? Multiplier);

    internal static CobwebRun RunCobweb(ExpressionNode g, string x, double x0, int n)
    {
        var map = Compile(g, x);
        var iterates = new List<double> { x0 };
        var current = x0;
        for (var k = 0; k < n; k++)
        {
            current = map(current);
            iterates.Add(current);
            if (!double.IsFinite(current) || Math.Abs(current) > 1e12) return new(iterates, "diverges", [], null);
        }
        Func<double, double>? slope = null;
        try { slope = Compile(D(g, x), x); } catch (GraphAnalysisRefusal) { } catch (Calculus.Variations.VariationsStop) { }

        // A cycle of the smallest period p ≤ 64 that the last iterates repeat to within a relative 1e-9.
        var tail = iterates.Count / 2;
        for (var p = 1; p <= Math.Min(64, tail / 2); p++)
        {
            var repeats = true;
            for (var k = iterates.Count - 1; k >= iterates.Count - Math.Max(2 * p, 8) && k - p >= 0; k--)
                if (Math.Abs(iterates[k] - iterates[k - p]) > 1e-9 * Math.Max(1, Math.Abs(iterates[k]))) { repeats = false; break; }
            if (!repeats) continue;
            var cycle = iterates.Skip(iterates.Count - p).ToArray();
            if (p == 1)
            {
                // Polish the fixed point with Newton's method on g(x) − x, which the iteration only approaches linearly.
                var root = cycle[0];
                for (var k = 0; k < 50 && slope is not null; k++)
                {
                    var denominator = slope(root) - 1;
                    if (!double.IsFinite(denominator) || Math.Abs(denominator) < 1e-14) break;
                    var next = root - (map(root) - root) / denominator;
                    if (!double.IsFinite(next) || Math.Abs(next - root) > 1e-6 * Math.Max(1, Math.Abs(root))) break;
                    var done = Math.Abs(next - root) <= 1e-16 * Math.Max(1, Math.Abs(root));
                    root = next;
                    if (done) break;
                }
                cycle[0] = root;
            }
            // The multiplier of a p-cycle is the product of g′ over its points; |λ| < 1 is attracting.
            double? multiplier = slope is null ? null : cycle.Aggregate(1.0, (product, point) => product * slope(point));
            return new(iterates, p == 1 ? "fixedpoint" : "cycle", cycle, multiplier);
        }
        return new(iterates, "nolimit", [], null);
    }

    /// <summary>cobweb(g, x, x0, n): the run, reported with the fixed point or cycle it settles on and its multiplier. Values are floating point.</summary>
    private static SymbolicResult Cobweb(FunctionExpression call)
    {
        var g = call.Arguments[0];
        var x = Name(call.Arguments[1], "variable");
        var x0 = Number(call.Arguments[2], "starting value");
        var n = Count(call.Arguments[3], "number of steps", 1, 100_000);
        var run = RunCobweb(g, x, x0, n);
        var notes = new List<string?>
        {
            "Read as vector(outcome, limit points, multiplier, last iterate).",
            "First iterates: " + string.Join(", ", run.Iterates.Take(8).Select(Show)) + (run.Iterates.Count > 8 ? ", …" : "") + ".",
        };
        switch (run.Outcome)
        {
            case "diverges":
                notes.Add($"The iterates left every bounded region after {run.Iterates.Count - 1} steps.");
                break;
            case "nolimit":
                notes.Add($"{GraphAnalysisCodes.NoLimit}: within {n} steps the iterates neither settled on a fixed point nor repeated a cycle of period up to 64; more steps may settle them, or the orbit may be chaotic.");
                break;
            default:
                var kind = run.Outcome == "fixedpoint" ? "fixed point" : $"cycle of period {run.Limit.Count}";
                notes.Add($"The iterates settle on a {kind}: {string.Join(", ", run.Limit.Select(Show))}.");
                if (run.Multiplier is { } m)
                    notes.Add($"Multiplier {(run.Outcome == "fixedpoint" ? "g′(x*)" : "the product of g′ over the cycle")} = {Show(m)}: {(Math.Abs(m) < 1 ? "|λ| < 1, so it attracts nearby starting values" : Math.Abs(m) > 1 ? "|λ| > 1, so it repels; the iterates reached it only by landing on it" : "|λ| = 1, so the linear test does not decide stability")}.");
                break;
        }
        var answer = Ex.Fn("vector", Ex.Sym(run.Outcome), List(run.Limit.Select(Num)), run.Multiplier is { } λ ? Num(λ) : Ex.Sym("none"), Num(run.Iterates[^1]));
        return Report(CobwebName, answer, run.Outcome == "nolimit" ? ApproximationStatus.Unverified : ApproximationStatus.Numerical, notes);
    }
    /// <summary>
    /// graphtangent(f, x, a): the tangent line y = f(a) + f′(a)(x − a) and the normal line through (a, f(a)), with the slope. Where f′(a) is
    /// infinite the tangent is the vertical line x = a and the normal is horizontal; where the one-sided slopes differ there is no tangent.
    /// </summary>
    private static SymbolicResult Tangent(FunctionExpression call)
    {
        var f = call.Arguments[0];
        var x = Name(call.Arguments[1], "variable");
        var a = call.Arguments[2];
        Number(a, "point");
        var value = Simplify(At(f, x, a));
        if (!NumericalOperationsBridge.TryConstant(value, out var fa) || !double.IsFinite(fa))
            throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, $"f is not defined at x = {Show(a)}, so the graph has no point there; graphpoint(f, x, a) describes the break");
        var slope = Simplify(At(D(f, x), x, a));
        var notes = new List<string?> { "Read as vector(tangent line, normal line, slope); the lines are equations in x and y." };
        var px = Ex.Sym(x); var py = Ex.Sym("y");
        if (NumericalOperationsBridge.TryConstant(slope, out var m) && double.IsFinite(m))
        {
            var tangent = new BinaryExpression("=", py, Line(Ex.Add(value, Ex.Mul(slope, Ex.Sub(px, a)))));
            ExpressionNode normal = Ex.TryRational(slope, out var exactSlope) && exactSlope == Rational.Zero
                ? new BinaryExpression("=", px, a)
                : new BinaryExpression("=", py, Line(Ex.Sub(value, Ex.Div(Ex.Sub(px, a), slope))));
            notes.Add($"f({Show(a)}) = {Show(value)} and f′({Show(a)}) = {Show(slope)}; the normal has slope −1/f′(a){(Ex.TryRational(slope, out var z) && z == Rational.Zero ? ", which is vertical here" : "")}.");
            return Report(TangentName, Ex.Fn("vector", tangent, normal, slope), ApproximationStatus.Exact, notes);
        }
        // An infinite or undefined derivative: decide from the one-sided slopes.
        var left = OneSided(D(f, x), x, a, LimitDirection.FromLeft).Outcome;
        var right = OneSided(D(f, x), x, a, LimitDirection.FromRight).Outcome;
        if (left == right && left is LimitOutcome.PositiveInfinity or LimitOutcome.NegativeInfinity)
        {
            var up = left == LimitOutcome.PositiveInfinity;
            notes.Add($"f′ tends to {(up ? "+∞" : "−∞")} from both sides of x = {Show(a)}, so the tangent is vertical and the normal horizontal.");
            return Report(TangentName, Ex.Fn("vector", new BinaryExpression("=", px, a), new BinaryExpression("=", py, value), Infinity(up ? 1 : -1)), ApproximationStatus.Exact, notes);
        }
        throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, $"the one-sided slopes at x = {Show(a)} differ or were not found, so the graph has no single tangent there (a corner or cusp); graphpoint(f, x, a) shows them");
    }

    /// <summary>A line's right side in the shorter of its expanded form (m x + c) and its simplified point-slope form.</summary>
    private static ExpressionNode Line(ExpressionNode expression)
    {
        var tidy = Tidy(expression);
        var expanded = Simplify(Normal(expression));
        return Show(expanded).Length <= Show(tidy).Length ? expanded : tidy;
    }

    /// <summary>
    /// graphlength(f, x, a, b): the arc length ∫ √(1 + f′²) dx of the graph over [a, b], exactly when the definite integrator finds a closed form and
    /// by adaptive quadrature otherwise.
    /// </summary>
    private static SymbolicResult ArcLength(FunctionExpression call)
    {
        var f = call.Arguments[0];
        var x = Name(call.Arguments[1], "variable");
        var a = call.Arguments[2]; var b = call.Arguments[3];
        double lo = Number(a, "lower limit"), hi = Number(b, "upper limit");
        if (!(lo < hi)) throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, "the lower limit must be less than the upper limit");
        var integrand = Simplify(Ex.Fn("sqrt", Ex.Add(Ex.Int(1), Ex.Pow(D(f, x), 2))));
        var result = DefiniteIntegrator.Integrate(new DefiniteIntegralRequest(integrand, x, a, b), new DefiniteIntegralOptions { Quadrature = new NumericalQuadratureProvider() });
        var notes = new List<string?> { $"Arc length = ∫ from {Show(a)} to {Show(b)} of {Show(integrand)} dx." };
        if (result.IsExact && result.ExactValue is { } exact && NumericalOperationsBridge.TryConstant(exact, out var value) && double.IsFinite(value))
        {
            notes.Add($"Exact, about {Show(value)}.");
            return Report(ArcLengthName, Tidy(exact), ApproximationStatus.Exact, notes);
        }
        if (result.Numerical is { } numerical && double.IsFinite(numerical.Value))
        {
            notes.Add($"No closed form was found, so the integral was computed by adaptive quadrature (error about {Show(numerical.AchievedError)}).");
            return Report(ArcLengthName, Rounded(numerical.Value), ApproximationStatus.Numerical, notes);
        }
        throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, $"the arc length integral was not computed: {result.Diagnostic}");
    }
}
