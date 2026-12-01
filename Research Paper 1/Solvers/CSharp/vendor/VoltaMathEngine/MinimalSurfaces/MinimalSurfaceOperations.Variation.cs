using VoltaMathEngine.Calculus;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.MinimalSurfaces;

internal static partial class MinimalSurfaceOperations
{
    /// <summary>The fixed test function φ = (1 − t²)³(1 + ½ cos s + 0.3 sin 2s) and its partial derivatives.</summary>
    internal static (double Phi, double PhiT, double PhiS) TestFunction(double t, double s)
    {
        var w = 1 - t * t;
        var a = 1 + 0.5 * Math.Cos(s) + 0.3 * Math.Sin(2 * s);
        return (w * w * w * a, -6 * t * w * w * a, w * w * w * (-0.5 * Math.Sin(s) + 0.6 * Math.Cos(2 * s)));
    }

    private sealed record Totals(double Area, double Predicted, double[] Varied);

    private static readonly double[] Offsets = [1e-4, -1e-4, 2e-4, -2e-4];

    private static SymbolicResult FirstVariation(FunctionExpression call)
    {
        if (call.Arguments.Length > 3)
        {
            if (Name(call.Arguments[3]) is "second" or "secondvariation")
                throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.SecondVariation, "The second variation of area (the Jacobi operator and stability) is not computed; only the first variation is.");
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "The fourth argument of firstvar may only be second.");
        }
        if (call.Arguments[0] is not FunctionExpression { Name: "vector" } v || v.Arguments.Length != 3)
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "Give the surface as vector(x(t, s), y(t, s), z(t, s)).");
        var tName = (call.Arguments[1] as SymbolExpression)?.Name ?? throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "The second argument must be the parameter t.");
        var sName = (call.Arguments[2] as SymbolExpression)?.Name ?? throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "The third argument must be the parameter s.");
        if (tName == sName) throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "The two parameters must differ.");
        var components = v.Arguments.ToArray();
        var extra = components.SelectMany(Ex.FreeSymbols).Distinct().Where(n => n != tName && n != sName).ToList();
        if (extra.Count > 0) throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, $"X depends on {string.Join(", ", extra)} besides {tName} and {sName}.");
        ExpressionNode[] D(ExpressionNode[] x, string by) => [.. x.Select(e => Partial(e, by))];
        var xt = D(components, tName); var xs = D(components, sName);
        var xtt = D(xt, tName); var xts = D(xt, sName); var xss = D(xs, sName);
        var compiled = new[] { components, xt, xs, xtt, xts, xss }.Select(set => set.Select(e =>
            DoubleFunction.TryCompileN(e, [tName, sName], out var f) ? f : throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, $"{ReadableMathFormatter.Format(e)} cannot be evaluated numerically.")).ToArray()).ToArray();
        double[] Eval(int set, double t, double s) => [compiled[set][0]([t, s]), compiled[set][1]([t, s]), compiled[set][2]([t, s])];

        // The variation φN is defined on the whole region only if X closes up in s with N agreeing across the seam. A seam that closes with t reversed
        // (X(t, 2π) = X(−t, 0)) is a Möbius band, where N comes back reversed.
        static double Gap(double[] a, double[] b) { var d = Sub3(a, b); return Math.Sqrt(Dot(d, d)) / Math.Max(1, Math.Sqrt(Dot(b, b))); }
        bool closed = true, flipped = true;
        for (var k = 0; k <= 8; k++)
        {
            var t = -1 + k / 4.0;
            var end = Eval(0, t, 2 * Math.PI);
            if (Gap(end, Eval(0, t, 0)) > 1e-9) closed = false;
            if (Gap(end, Eval(0, -t, 0)) > 1e-9) flipped = false;
        }
        if (!closed && flipped)
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.NonOrientable, $"X({tName}, 2π) = X(−{tName}, 0): the surface closes up with {tName} reversed, a Möbius band, so its normal comes back reversed and a normal variation φN is not defined.");
        if (!closed)
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.VariationNotCompact, $"X({tName}, 0) and X({tName}, 2π) differ, so the surface does not close up in {sName} and the test variation φ, which does not vanish at {sName} = 0 and 2π, is not compactly supported on it.");
        for (var k = 0; k <= 8; k++)
        {
            var t = -1 + k / 4.0;
            var n0 = Cross(Eval(1, t, 0), Eval(2, t, 0)); var n1 = Cross(Eval(1, t, 2 * Math.PI), Eval(2, t, 2 * Math.PI));
            if (Dot(n0, n1) < 0)
                throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.NonOrientable, $"The normal at {sName} = 2π is the opposite of the normal at {sName} = 0 (t = {G(t)}), so the surface is not orientable and a normal variation φN is not defined.");
        }
        var coarse = Totals80(Eval, 80, 256);
        var fine = Totals80(Eval, 160, 512);
        var areaGap = Math.Abs(fine.Area - coarse.Area) / Math.Max(1, Math.Abs(fine.Area));
        var predictedGap = Math.Abs(fine.Predicted - coarse.Predicted) / Math.Max(1, Math.Abs(fine.Predicted));
        if (areaGap > 1e-9 || predictedGap > 1e-9)
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.QuadratureUnconverged, $"Doubling the quadrature (80 × 256 to 160 × 512 nodes) changed the area by {G(areaGap)} and −∫2Hφ dA by {G(predictedGap)} relatively, beyond 1e-9.");
        var varied = coarse.Varied;
        var d1 = (varied[0] - varied[1]) / (2 * Offsets[0]);
        var d2 = (varied[2] - varied[3]) / (2 * Offsets[2]);
        var derivative = (4 * d1 - d2) / 3;
        var predicted = coarse.Predicted;
        var scale = Math.Max(1, Math.Abs(coarse.Area));
        var agree = Math.Abs(derivative - predicted) <= 1e-6 * scale;
        var notes = new List<string>();
        notes.Add(Math.Abs(derivative) <= 1e-6 * scale && Math.Abs(predicted) <= 1e-6 * scale
            ? $"{MinimalSurfaceCodes.Critical}: d/dε A(X + εφN) at ε = 0 is {G(derivative)}, zero within 1e-6; the surface is critical for area under this variation, as a minimal surface (H ≡ 0) must be."
            : $"{MinimalSurfaceCodes.NonCritical}: d/dε A(X + εφN) at ε = 0 is {G(derivative)}, so the surface is not critical for area; −∫2Hφ dA = {G(predicted)} shows H is not identically zero.");
        notes.Add(agree
            ? $"The finite difference {G(derivative)} and the first-variation formula −∫2Hφ dA = {G(predicted)} agree to {G(Math.Abs(derivative - predicted))}."
            : $"{MinimalSurfaceCodes.FirstVariationMismatch}: the finite difference {G(derivative)} and −∫2Hφ dA = {G(predicted)} differ by {G(Math.Abs(derivative - predicted))}, beyond 1e-6.");
        notes.Add($"Area of X over |{tName}| ≤ 1, 0 ≤ {sName} ≤ 2π: {G(coarse.Area)}. φ = (1 − {tName}²)³(1 + ½ cos {sName} + 0.3 sin 2{sName}); N = X_{tName} × X_{sName} / |X_{tName} × X_{sName}|.");
        notes.Add($"Central differences in ε at 1e-4 and 2e-4 ({G(d1)} and {G(d2)}) combined by Richardson extrapolation; quadrature 80 Gauss–Legendre nodes in {tName} by 256 trapezoid nodes in {sName}, checked against 160 × 512 (relative change {G(Math.Max(areaGap, predictedGap))}).");
        return Report(FirstVariationName, Vector(Num(coarse.Area), Num(derivative), Num(predicted)), ApproximationStatus.Numerical, notes);
    }

    private static Totals Totals80(Func<int, double, double, double[]> eval, int tNodes, int sNodes)
    {
        var (x, w) = Quadrature.Rule(tNodes);
        double area = 0, predicted = 0;
        var varied = new double[Offsets.Length];
        var ds = 2 * Math.PI / sNodes;
        for (var a = 0; a < tNodes; a++)
        {
            var t = x[a];
            for (var b = 0; b < sNodes; b++)
            {
                var s = b * ds;
                var weight = w[a] * ds;
                double[] xt = eval(1, t, s), xs = eval(2, t, s), xtt = eval(3, t, s), xts = eval(4, t, s), xss = eval(5, t, s);
                var n = Cross(xt, xs);
                var length = Math.Sqrt(Dot(n, n));
                if (!(length > 0) || !double.IsFinite(length))
                    throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, $"X_t × X_s vanishes or is undefined at ({G(t)}, {G(s)}), so the parametrization is not regular there.");
                double[] normal = [n[0] / length, n[1] / length, n[2] / length];
                // N_t and N_s: the derivative of n/|n| is (n′ − N(N·n′))/|n|.
                var nt = Add3(Cross(xtt, xs), Cross(xt, xts));
                var ns = Add3(Cross(xts, xs), Cross(xt, xss));
                var normalT = Scale(Sub3(nt, Scale(normal, Dot(normal, nt))), 1 / length);
                var normalS = Scale(Sub3(ns, Scale(normal, Dot(normal, ns))), 1 / length);
                double e = Dot(xtt, normal), f = Dot(xts, normal), g = Dot(xss, normal);
                double E = Dot(xt, xt), F = Dot(xt, xs), G2 = Dot(xs, xs);
                var h = (e * G2 - 2 * f * F + g * E) / (2 * (E * G2 - F * F));
                var (phi, phiT, phiS) = TestFunction(t, s);
                area += weight * length;
                predicted += weight * (-2 * h * phi * length);
                var dt = Add3(Scale(normal, phiT), Scale(normalT, phi));
                var dsv = Add3(Scale(normal, phiS), Scale(normalS, phi));
                for (var k = 0; k < Offsets.Length; k++)
                {
                    var eps = Offsets[k];
                    var c = Cross(Add3(xt, Scale(dt, eps)), Add3(xs, Scale(dsv, eps)));
                    varied[k] += weight * Math.Sqrt(Dot(c, c));
                }
            }
        }
        return new(area, predicted, varied);
    }

    private static double[] Add3(double[] a, double[] b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
    private static double[] Sub3(double[] a, double[] b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    private static double[] Scale(double[] a, double k) => [a[0] * k, a[1] * k, a[2] * k];
}
