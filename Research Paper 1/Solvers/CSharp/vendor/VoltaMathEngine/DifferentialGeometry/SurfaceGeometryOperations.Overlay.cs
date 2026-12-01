using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.DifferentialGeometry;

internal static partial class SurfaceGeometryOperations
{
    internal enum OverlayKind { Gaussian, Mean, Kappa1, Kappa2 }

    /// <summary>
    /// A curvature overlay on an n × n parameter grid. Vertex (i, j) sits at u = u0 + (u1 − u0) i/(n − 1), v = v0 + (v1 − v0) j/(n − 1) and has index
    /// i·n + j. A missing value is null, never 0; a position that is not finite is null too. Segments are principal-direction segments for κ1 or κ2.
    /// </summary>
    internal sealed record OverlayGrid(OverlayKind Kind, string Label, int Size, double[] Us, double[] Vs, double[]?[] Positions, double?[] Values,
        int Missing, double Minimum, double Maximum, double DisplayMinimum, double DisplayMaximum, bool Widened,
        IReadOnlyList<(double[] From, double[] To)> Segments, int SkippedUmbilics, int Stride, double SegmentLength, IReadOnlyList<string> Notes);

    internal const int DefaultOverlaySize = 24;
    internal const int MaximumOverlaySize = 200;

    /// <summary>The percentiles the display range is clipped at, so a few outliers do not wash out the colouring.</summary>
    internal const double DisplayLowerPercentile = 0.02, DisplayUpperPercentile = 0.98;

    /// <summary>The segment length as a fraction of the diagonal of the box around the drawn vertices.</summary>
    internal const double SegmentFraction = 0.04;

    /// <summary>The note on the 3D page's colouring, stated rather than faked.</summary>
    internal const string ColouringNote = "On the 3D graph page the surface is coloured by value with a legend: a quantity that takes both signs on a diverging map centred at 0, otherwise on a sequential map; triangles that touch a missing vertex are left out as gaps.";

    private static SymbolicResult Overlay(FunctionExpression call)
    {
        var grid = BuildOverlay(call);
        return Report(OverlayName, Vector(Num(grid.Minimum), Num(grid.Maximum), Ex.Int(grid.Missing), Ex.Int(grid.Values.Length)), ApproximationStatus.Numerical, grid.Notes);
    }

    internal static OverlayKind ReadKind(ExpressionNode node) => node switch
    {
        SymbolExpression { Name: "K" or "k" or "gauss" or "gaussian" } => OverlayKind.Gaussian,
        SymbolExpression { Name: "H" or "h" or "mean" } => OverlayKind.Mean,
        SymbolExpression { Name: "k1" or "κ1" or "kappa1" } => OverlayKind.Kappa1,
        SymbolExpression { Name: "k2" or "κ2" or "kappa2" } => OverlayKind.Kappa2,
        _ => throw new SurfaceGeometryRefusal(SurfaceGeometryCodes.UnknownKind, $"The overlay kind must be K, H, k1 or k2; {Show(node)} is not one of them."),
    };

    private static (double Low, double High) Range(ExpressionNode node, string what)
    {
        if (node is not FunctionExpression { Name: "vector", Arguments.Length: 2 } pair)
            throw new SurfaceGeometryRefusal(SurfaceGeometryCodes.InvalidArgument, $"Give the {what} range as vector(low, high).");
        var low = Value(Coordinate(pair.Arguments[0], $"lower end of the {what} range"));
        var high = Value(Coordinate(pair.Arguments[1], $"upper end of the {what} range"));
        if (!(high > low)) throw new SurfaceGeometryRefusal(SurfaceGeometryCodes.InvalidArgument, $"The {what} range must have its upper end above its lower end; it is [{G(low)}, {G(high)}].");
        return (low, high);
    }

    private static double Value(ExpressionNode node)
        => NumericalMethods.NumericalOperations.TryConstant(node, out var value) ? value : double.NaN;

    private static int Size(ExpressionNode node)
    {
        if (!Ex.TryRational(node, out var r) || !r.Denominator.IsOne || r.Numerator < 2 || r.Numerator > MaximumOverlaySize)
            throw new SurfaceGeometryRefusal(SurfaceGeometryCodes.InvalidArgument, $"The grid size n must be a whole number from 2 to {MaximumOverlaySize}; {Show(node)} is not.");
        return (int)r.Numerator;
    }

    private static Func<double[], double> CompileOrRefuse(ExpressionNode expression, Surface surface)
        => DoubleFunction.TryCompileN(expression, surface.Names, out var f)
            ? f
            : throw new SurfaceGeometryRefusal(SurfaceGeometryCodes.InvalidArgument, $"{Show(expression)} cannot be evaluated numerically.");

    internal static OverlayGrid BuildOverlay(FunctionExpression call)
    {
        if (call.Arguments.Length is < 6 or > 7)
            throw new SurfaceGeometryRefusal(SurfaceGeometryCodes.InvalidArgument, "curvoverlay takes the surface, its two parameters, the kind, the u range, the v range and optionally n.");
        var surface = ReadSurface(call);
        var kind = ReadKind(call.Arguments[3]);
        var (u0, u1) = Range(call.Arguments[4], surface.U);
        var (v0, v1) = Range(call.Arguments[5], surface.V);
        var n = call.Arguments.Length == 7 ? Size(call.Arguments[6]) : DefaultOverlaySize;
        var forms = Compute(surface);
        var position = surface.R.Select(c => CompileOrRefuse(c, surface)).ToArray();
        var ru = forms.Ru.Select(c => CompileOrRefuse(c, surface)).ToArray();
        var rv = forms.Rv.Select(c => CompileOrRefuse(c, surface)).ToArray();
        Func<double[], double> e = CompileOrRefuse(forms.E, surface), f = CompileOrRefuse(forms.F, surface), g = CompileOrRefuse(forms.G, surface),
            lt = CompileOrRefuse(forms.Lt, surface), mt = CompileOrRefuse(forms.Mt, surface), nt = CompileOrRefuse(forms.Nt, surface), w = CompileOrRefuse(forms.W, surface);

        var us = Enumerable.Range(0, n).Select(i => i == n - 1 ? u1 : u0 + (u1 - u0) * i / (n - 1)).ToArray();
        var vs = Enumerable.Range(0, n).Select(j => j == n - 1 ? v1 : v0 + (v1 - v0) * j / (n - 1)).ToArray();
        var positions = new double[]?[n * n];
        var values = new double?[n * n];
        var local = new (double E, double F, double G, double L, double M, double N, double K, double H)?[n * n];
        var missing = 0;
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                var index = i * n + j;
                double[] at = [us[i], vs[j]];
                double[] p = [position[0](at), position[1](at), position[2](at)];
                positions[index] = p.All(double.IsFinite) ? p : null;
                double E = e(at), F = f(at), Gv = g(at), W = w(at);
                var scale = (E + Gv) * (E + Gv);
                if (!double.IsFinite(W) || !double.IsFinite(scale) || !(W > RegularityTolerance * scale)) { missing++; continue; }
                var root = Math.Sqrt(W);
                double L = lt(at) / root, M = mt(at) / root, N = nt(at) / root;
                var K = (lt(at) * nt(at) - mt(at) * mt(at)) / (W * W);
                var H = (E * N - 2 * F * M + Gv * L) / (2 * W);
                var spread = Math.Sqrt(Math.Max(0, H * H - K));
                var value = kind switch { OverlayKind.Gaussian => K, OverlayKind.Mean => H, OverlayKind.Kappa1 => H - spread, _ => H + spread };
                if (!double.IsFinite(value) || positions[index] is null) { missing++; continue; }
                values[index] = value;
                local[index] = (E, F, Gv, L, M, N, K, H);
            }
        var finite = values.OfType<double>().ToArray();
        var label = kind switch { OverlayKind.Gaussian => "K", OverlayKind.Mean => "H", OverlayKind.Kappa1 => "κ1", _ => "κ2" };
        if (finite.Length == 0)
            throw new SurfaceGeometryRefusal(SurfaceGeometryCodes.NonRegular, $"None of the {n * n} vertices is regular (EG − F² > 0 with finite values), so there is nothing to overlay.");
        var minimum = finite.Min();
        var maximum = finite.Max();
        var sorted = finite.Order().ToArray();
        var displayLow = sorted[(int)Math.Floor(DisplayLowerPercentile * (sorted.Length - 1))];
        var displayHigh = sorted[(int)Math.Ceiling(DisplayUpperPercentile * (sorted.Length - 1))];
        var widened = false;
        var minimumWidth = 1e-6 * Math.Max(1, Math.Max(Math.Abs(displayLow), Math.Abs(displayHigh)));
        if (displayHigh - displayLow < minimumWidth)
        {
            var middle = 0.5 * (displayLow + displayHigh);
            (displayLow, displayHigh, widened) = (middle - minimumWidth / 2, middle + minimumWidth / 2, true);
        }

        var segments = new List<(double[] From, double[] To)>();
        var skipped = 0;
        var stride = Math.Max(1, (n - 1) / 8);
        var drawn = positions.OfType<double[]>().ToArray();
        var lower = Enumerable.Range(0, 3).Select(k => drawn.Min(p => p[k])).ToArray();
        var upper = Enumerable.Range(0, 3).Select(k => drawn.Max(p => p[k])).ToArray();
        var diagonal = Math.Sqrt(Enumerable.Range(0, 3).Sum(k => (upper[k] - lower[k]) * (upper[k] - lower[k])));
        var segmentLength = SegmentFraction * (diagonal > 0 ? diagonal : 1);
        if (kind is OverlayKind.Kappa1 or OverlayKind.Kappa2)
        {
            for (var i = 0; i < n; i += stride)
                for (var j = 0; j < n; j += stride)
                {
                    var index = i * n + j;
                    if (local[index] is not { } q || positions[index] is not { } p) continue;
                    if (Math.Abs(q.H * q.H - q.K) <= UmbilicTolerance * Math.Max(1, q.H * q.H)) { skipped++; continue; }
                    var kappa = values[index]!.Value;
                    double pRow = q.L - kappa * q.E, qRow = q.M - kappa * q.F, rRow = q.N - kappa * q.G;
                    var (a, b) = pRow * pRow + qRow * qRow >= qRow * qRow + rRow * rRow ? (qRow, -pRow) : (rRow, -qRow);
                    double[] at = [us[i], vs[j]];
                    double[] t = [a * ru[0](at) + b * rv[0](at), a * ru[1](at) + b * rv[1](at), a * ru[2](at) + b * rv[2](at)];
                    var length = Math.Sqrt(t[0] * t[0] + t[1] * t[1] + t[2] * t[2]);
                    if (!(length > 0) || !double.IsFinite(length)) continue;
                    var half = 0.5 * segmentLength / length;
                    segments.Add(([p[0] - half * t[0], p[1] - half * t[1], p[2] - half * t[2]], [p[0] + half * t[0], p[1] + half * t[1], p[2] + half * t[2]]));
                }
        }

        var notes = new List<string>
        {
            $"True range of {label} over the {finite.Length} regular vertices of the {n} × {n} grid on [{G(u0)}, {G(u1)}] × [{G(v0)}, {G(v1)}]: [{G(minimum)}, {G(maximum)}]; every finite vertex value lies in it.",
            $"Values come from the exact forms (E, F, G and r_{surface.U}{surface.U}, r_{surface.U}{surface.V}, r_{surface.V}{surface.V} dotted with r_{surface.U} × r_{surface.V}), evaluated in floating point at each vertex.",
            NormalNote,
            missing == 0
                ? "Every vertex is regular."
                : $"{missing} of the {n * n} vertices are not regular (EG − F² ≤ {G(RegularityTolerance)}·(E + G)², or a value or position is not finite) and are reported as missing, not as 0.",
            widened
                ? $"{label} is constant to within {G(minimumWidth)} over the regular vertices, so the display range is widened to the minimum width {G(minimumWidth)}: [{G(displayLow)}, {G(displayHigh)}], for display only; the true range above is kept."
                : $"Display range for colouring, clipped at the 2nd and 98th percentiles of the vertex values: [{G(displayLow)}, {G(displayHigh)}]. It is for display only; the true range above is kept.",
            "No colour map is claimed (a diverging map centred at 0 is recommended).",
            ColouringNote,
        };
        if (kind is OverlayKind.Kappa1 or OverlayKind.Kappa2)
            notes.Add($"{segments.Count} principal-direction segments for {label}, at {(stride == 1 ? "every vertex" : $"every vertex whose grid indices are both multiples of {stride}")}, each of length {G(segmentLength)} centred on its vertex; {skipped} umbilic vertices (H² − K within {G(UmbilicTolerance)}·max(1, H²)) are skipped because every direction is principal there.");
        return new(kind, label, n, us, vs, positions, values, missing, minimum, maximum, displayLow, displayHigh, widened, segments, skipped, stride, segmentLength, notes);
    }
}
