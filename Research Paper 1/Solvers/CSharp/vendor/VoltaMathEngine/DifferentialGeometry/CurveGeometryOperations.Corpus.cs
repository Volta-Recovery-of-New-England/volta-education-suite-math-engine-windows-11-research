using VoltaMathEngine.Expressions;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.MinimalSurfaces;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.DifferentialGeometry;

internal static partial class CurveGeometryOperations
{
    /// <summary>
    /// One corpus case: the typed call, the feature it exercises, and a check that returns null when the answer is right and a reason when it is not.
    /// A must-fail case passes only when the call refuses, or flags its answer, with the named code; an answer without that code fails it.
    /// </summary>
    internal sealed record GeometryCase(string Input, string Feature, Func<SymbolicResult, string?> Check, string? MustFailCode = null);

    private const double CorpusTolerance = 1e-9;

    private const string Sphere = "vector(cos(u)*cos(v), cos(u)*sin(v), sin(u))";

    internal static IReadOnlyList<GeometryCase> Cases =>
    [
        new("curvature(vector(2*cos(t), 2*sin(t), t), t, 1)", "curvature and torsion of the helix (2cos t, 2sin t, t)", r => Values(r, 0.4, 0.2)),
        new("curvature(vector(2*cos(2*s), 2*sin(2*s), 2*s), s, 0.5)", "curvature and torsion are unchanged by the reparametrization t = 2s", r => Values(r, 0.4, 0.2)),
        new("frenet(vector(2*cos(t), 2*sin(t), t), t, 0.8)", "the Frenet frame of the helix is orthonormal and right-handed", Orthonormal),
        new("curvature(vector(3*cos(t), 3*sin(t)), t, 0.4)", "the circle of radius 3 has curvature 1/3", r => Values(r, 1.0 / 3)),
        new("curvature(t^3, t, 0.5)", "signed curvature of y = x³ at x = 0.5", r => Values(r, 1.536)),
        new("curvature(t^3, t, -0.5)", "signed curvature of y = x³ at x = −0.5", r => Values(r, -1.536)),
        new("curvature(t^3, t, 0)", "y = x³ has an inflection at 0", r => Values(r, 0.0)),
        new("osccircle(vector(3*cos(t), 3*sin(t)), t, 0.7)", "the osculating circle of a circle is the circle itself", r => Values(r, 0, 0, 3)),
        new("osccircle(vector(cos(t) + t*sin(t), sin(t) - t*cos(t)), t, 1)", "the osculating circle of the involute of the unit circle is centred on the circle with radius t", r => Values(r, Math.Cos(1), Math.Sin(1), 1)),
        new("evolute(vector(2*cos(t), sin(t)), t, 0.7)", "the evolute of the ellipse x²/4 + y² = 1 is (3/2 cos³t, −3 sin³t)", r => Values(r, 1.5 * Math.Pow(Math.Cos(0.7), 3), -3 * Math.Pow(Math.Sin(0.7), 3))),
        new("evolute(vector(cos(t) + t*sin(t), sin(t) - t*cos(t)), t, 1.3)", "the evolute of the involute of the unit circle is the unit circle", r => Values(r, Math.Cos(1.3), Math.Sin(1.3))),
        new("involute(vector(cos(t), sin(t)), t, 0, 1)", "the involute of the unit circle from t = 0", r => Values(r, Math.Cos(1) + Math.Sin(1), Math.Sin(1) - Math.Cos(1))),
        new("envelope(x*cos(c) + y*sin(c) - 1, c)", "the envelope of the tangent lines of the unit circle is x² + y² = 1",
            r => Envelope(r, [(Math.Cos(0.3), Math.Sin(0.3)), (-0.6, 0.8)], [(0.5, 0.5), (0, 0)])),
        new("envelope(y - c*x + c^2, c)", "the envelope of the lines y = cx − c² is x² = 4y",
            r => Envelope(r, [(2, 1), (-4, 4)], [(0, 1), (1, 0)])),
        new("curveoverlay(vector(t, t^3), t, vector(-0.5, 0.5), vector(-1.2, 1.2))", "the overlay of y = x³ draws two circles and an evolute in two branches", r => Values(r, 2, 2, 2)),
        new($"gaussmean({Sphere.Replace("cos(u)*", "2*cos(u)*").Replace("sin(u))", "2*sin(u))")}, u, v, 0.3, 0.4)", "the sphere of radius 2 has K = 1/4 and |H| = 1/2", SphereCurvatures),
        new("fundforms(vector(u, v, u^2 + v^2), u, v, 0, 0)", "the fundamental forms of the paraboloid z = u² + v² at its vertex", r => Values(r, 1, 0, 1, 2, 0, 2)),
        new("principalcurv(vector(u, v, u^2 - v^2), u, v, 0, 0)", "the saddle z = u² − v² has principal curvatures 2 and −2 at the origin", Saddle),
        new("frenet(vector(t, t^3), t, 0)", "the Frenet normal is undefined at the inflection of y = x³", Refused, CurveGeometryCodes.ZeroCurvature),
        new("frenet(vector(t^2, t^3), t, 0)", "the cusp of the semicubical parabola is not a regular point", Refused, CurveGeometryCodes.NonRegular),
        new($"principalcurv({Sphere}, u, v, 0.3, 0.4)", "every point of the sphere is umbilic, so it has no principal directions", Refused, "unsupported:umbilic"),
        new($"fundforms({Sphere}, u, v, pi/2, 0)", "the pole of the latitude–longitude sphere is not a regular point", Refused, "unsupported:non-regular"),
    ];

    private static readonly HashSet<string> SurfaceCalls = new(StringComparer.Ordinal) { "fundforms", "gaussmean", "principalcurv", "curvoverlay", "curvloci" };

    /// <summary>True when the case exercises a surface call rather than a curve call.</summary>
    internal static bool IsSurfaceCase(GeometryCase item) => SurfaceCalls.Contains(item.Input[..item.Input.IndexOf('(')]);

    private static SymbolicResult Corpus(FunctionExpression call)
    {
        var scope = call.Arguments[0] is SymbolExpression { Name: var name } ? name : "";
        var cases = scope switch
        {
            "all" => Cases,
            "curves" => [.. Cases.Where(c => !IsSurfaceCase(c))],
            "surfaces" => Cases.Where(IsSurfaceCase).ToList(),
            _ => throw new CurveGeometryRefusal(CurveGeometryCodes.InvalidArgument, "Choose the cases with geomcorpus(all), geomcorpus(curves) or geomcorpus(surfaces)."),
        };
        var notes = new List<string?>();
        var verified = 0;
        foreach (var item in cases)
        {
            var reason = Run(item);
            if (reason is null) verified++;
            notes.Add($"{(reason is null ? "verified" : "unverified")}: {item.Feature}: {item.Input}{(item.MustFailCode is null ? "" : $" (must fail with {item.MustFailCode})")}{(reason is null ? "" : $" — {reason}")}");
        }
        var unverified = cases.Count - verified;
        notes.Insert(0, $"{cases.Count} {scope} cases, {verified} verified, {unverified} unverified. Each case is sent through the typed-call path the calculator uses; a must-fail case is verified only when the call refuses or flags its answer with the named code.");
        return Report(CorpusName, Vector([Num(cases.Count), Num(verified), Num(unverified)]), unverified == 0 ? ApproximationStatus.Numerical : ApproximationStatus.Unverified, notes);
    }

    /// <summary>Runs one case and returns null when it is verified, or why it is not.</summary>
    internal static string? Run(GeometryCase item)
    {
        var parsed = new Parsing.MathExpressionParser().Parse(item.Input);
        if (!parsed.IsSuccess || parsed.Expression is not FunctionExpression call) return "the input does not parse as a call";
        SymbolicResult? result;
        try { result = ProviderCalls.TryEvaluate(call, new SymbolicContext(AssumptionContext.Empty)); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException) { return $"the call threw: {ex.Message}"; }
        if (result is null) return $"no registered operation owns {call.Name}";
        if (item.MustFailCode is { } code)
        {
            var said = string.Join(" ", new[] { result.Diagnostic }.Concat(result.Notes ?? []));
            return said.Contains(code, StringComparison.Ordinal) ? null : $"expected the code {code}, got {(result.IsSuccess ? "an answer without it" : result.Diagnostic)}";
        }
        if (!result.IsSuccess) return $"refused: {result.Diagnostic}";
        if ((result.Notes ?? []).Contains(ApproximationStatuses.StatusLine(ApproximationStatus.Unverified))) return "the call reported its own answer as unverified";
        return item.Check(result);
    }

    private static string? Refused(SymbolicResult result) => null;

    private static List<double> Flatten(ExpressionNode? node)
    {
        var values = new List<double>();
        void Walk(ExpressionNode n)
        {
            if (n is FunctionExpression { Name: "vector" } v) { foreach (var a in v.Arguments) Walk(a); return; }
            values.Add(NumericalOperationsBridge.TryConstant(n, out var x) ? x : double.NaN);
        }
        if (node is not null) Walk(node);
        return values;
    }

    /// <summary>The leading entries of the answer, read in order through nested vectors, must match the expected values.</summary>
    private static string? Values(SymbolicResult result, params double[] expected)
    {
        var got = Flatten(result.Expression);
        if (got.Count < expected.Length) return $"expected at least {expected.Length} values, got {got.Count}";
        for (var i = 0; i < expected.Length; i++)
            if (!(Math.Abs(got[i] - expected[i]) <= CorpusTolerance * Math.Max(1, Math.Abs(expected[i]))))
                return $"entry {i + 1} is {G(got[i])}, expected {G(expected[i])}";
        return null;
    }

    private static string? Orthonormal(SymbolicResult result)
    {
        var got = Flatten(result.Expression);
        if (got.Count < 9 || got.Take(9).Any(v => !double.IsFinite(v))) return "expected T, N and B as nine numbers";
        double[] t = [got[0], got[1], got[2]], n = [got[3], got[4], got[5]], b = [got[6], got[7], got[8]];
        double[][] frame = [t, n, b];
        for (var i = 0; i < 3; i++)
            for (var j = 0; j < 3; j++)
                if (Math.Abs(VectorMath.Dot(frame[i], frame[j]) - (i == j ? 1 : 0)) > CorpusTolerance) return "the frame is not orthonormal";
        var txn = VectorMath.Cross(t, n);
        return Enumerable.Range(0, 3).All(k => Math.Abs(txn[k] - b[k]) <= CorpusTolerance) ? null : "B is not T × N";
    }

    private static string? SphereCurvatures(SymbolicResult result)
    {
        var got = Flatten(result.Expression);
        if (got.Count < 2) return "expected K and H";
        if (!(Math.Abs(got[0] - 0.25) <= CorpusTolerance)) return $"K is {G(got[0])}, expected 0.25";
        return Math.Abs(Math.Abs(got[1]) - 0.5) <= CorpusTolerance ? null : $"H is {G(got[1])}, expected ±0.5 (the sign follows the normal)";
    }

    private static string? Saddle(SymbolicResult result)
    {
        var got = Flatten(result.Expression);
        if (got.Count < 2) return "expected two principal curvatures";
        var (high, low) = (Math.Max(got[0], got[1]), Math.Min(got[0], got[1]));
        return Math.Abs(high - 2) <= CorpusTolerance && Math.Abs(low + 2) <= CorpusTolerance ? null : $"got {G(got[0])} and {G(got[1])}, expected 2 and −2";
    }

    /// <summary>The answer must hold exactly one envelope component, vanishing on the points that lie on it and not on the points that do not.</summary>
    private static string? Envelope(SymbolicResult result, (double X, double Y)[] on, (double X, double Y)[] off)
    {
        if (result.Expression is not FunctionExpression { Name: "vector", Arguments: [FunctionExpression { Name: "vector", Arguments: [var component] }, ..] })
            return "expected exactly one envelope component";
        if (!DoubleFunction.TryCompileN(component, ["x", "y"], out var f)) return "the envelope component is not a function of x and y";
        foreach (var (x, y) in on)
            if (!(Math.Abs(f([x, y])) <= CorpusTolerance)) return $"the envelope does not pass through ({G(x)}, {G(y)})";
        foreach (var (x, y) in off)
            if (!(Math.Abs(f([x, y])) > 1e-6)) return $"the envelope passes through ({G(x)}, {G(y)}), which is off it";
        return null;
    }
}
