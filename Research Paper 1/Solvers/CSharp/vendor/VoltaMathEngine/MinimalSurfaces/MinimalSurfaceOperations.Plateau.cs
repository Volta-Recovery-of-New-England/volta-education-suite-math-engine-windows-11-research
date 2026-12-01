using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.MinimalSurfaces;

internal static partial class MinimalSurfaceOperations
{
    internal const int MaximumTpmsGrid = 96;
    internal const int MaximumPolylinePoints = 2000;

    /// <summary>The grid and the two Gaussian widths of the coarea estimate, extrapolated in ε².</summary>
    internal const int CoareaGrid = 200;
    internal static readonly double[] CoareaWidths = [0.05, 0.025];

    internal static NodalKind ReadNodal(ExpressionNode node) => Name(node) switch
    {
        "p" or "schwarzp" or "schwarz_p" => NodalKind.SchwarzP,
        "d" or "schwarzd" or "schwarz_d" => NodalKind.SchwarzD,
        "g" or "gyroid" => NodalKind.Gyroid,
        _ => throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "Name the nodal surface: P (Schwarz P), D (Schwarz D) or G (gyroid)."),
    };

    private static SymbolicResult Tpms(FunctionExpression call)
    {
        var kind = ReadNodal(call.Arguments[0]);
        if (call.Arguments.Length > 1 && Name(call.Arguments[1]) is "weierstrass" or "exact")
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.ExactWeierstrassTpms, $"Exact Weierstrass data for the {NodalSurfaces.Title(kind)} surface are not offered; only its nodal approximation {NodalSurfaces.Formula(kind)} = t is measured.");
        var t = call.Arguments.Length > 1 ? Real(call.Arguments[1], "level t") : 0;
        var n = call.Arguments.Length > 2 ? Integer(call.Arguments[2], "grid size N", 8, MaximumTpmsGrid) : MaximumTpmsGrid;
        if (n % 4 != 0) throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, $"The grid size N = {n} must be a multiple of 4, because the area is also computed at N/4 and N/2.");
        if (kind == NodalKind.SchwarzP && Math.Abs(t) >= 3)
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.LevelEmptyOrFull, $"cos x + cos y + cos z takes values in [−3, 3], so the level {G(t)} is {(Math.Abs(t) == 3 ? "a set of isolated points" : "empty")} and {{f < t}} is {(t > 0 ? "the whole cell" : "empty")}.");
        var levels = new[] { n / 4, n / 2, n };
        var results = levels.Select(m => NodalSurfaces.Measure(kind, m, t)).ToArray();
        var finest = results[^1];
        if (finest.Area == 0)
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.LevelEmptyOrFull, $"No grid vertex lies on the other side of the level {G(t)}: the nodal function ranges over [{G(finest.Min)}, {G(finest.Max)}] on the {n}³ grid, so the level set is empty there and {{f < t}} fills {G(finest.VolumeFraction)} of the cell.");
        var a = results.Select(r => r.Area).ToArray();
        var ratio = (a[0] - a[1]) / (a[1] - a[2]);
        var richardson = a[2] + (a[2] - a[1]) / 3;
        var change = Math.Abs(a[2] - a[1]) / Math.Abs(a[2]);
        var notes = new List<string>
        {
            $"{MinimalSurfaceCodes.NotMinimal}: {NodalSurfaces.Formula(kind)} = {G(t)} is a nodal approximation of the {NodalSurfaces.Title(kind)} surface; its mean curvature is not zero.",
        };
        if (ratio < 3 || ratio > 5 || change > 1e-2)
            notes.Add($"{MinimalSurfaceCodes.GridUnconverged}: the area differences shrink by a factor {G(ratio)} (second order needs about 4, accepted in [3, 5]) and the finest step changed the area by {G(change)} relatively, so the extrapolation is not trusted.");
        notes.Add($"Area per cell by marching tetrahedra at N = {levels[0]}, {levels[1]}, {levels[2]}: {G(a[0])}, {G(a[1])}, {G(a[2])}; Richardson extrapolation assuming O(h²): {G(richardson)}.");
        var smoothed = NodalSurfaces.CoareaAreas(kind, t, CoareaGrid, CoareaWidths);
        var coarea = (4 * smoothed[1] - smoothed[0]) / 3;
        var coareaGap = Math.Abs(coarea - richardson) / Math.Abs(richardson);
        notes.Add($"Independent check by the coarea formula: ∫ δ_ε(f − t)|∇f| dV with a Gaussian δ_ε and the exact gradient on the {CoareaGrid}³ grid gives {G(smoothed[0])} at ε = {G(CoareaWidths[0])} and {G(smoothed[1])} at ε = {G(CoareaWidths[1])}, extrapolated in ε² to {G(coarea)}; relative difference from the Richardson area {G(coareaGap)}.");
        if (coareaGap > 1e-4)
            notes.Add($"{MinimalSurfaceCodes.CoareaMismatch}: the coarea and marching-tetrahedra areas differ by {G(coareaGap)} relatively, more than 1e-4, so neither is trusted to that accuracy.");
        var symmetric = t == 0;
        notes.Add(symmetric
            ? $"The volume fraction of {{f < 0}} is exactly 1/2, because {(kind == NodalKind.Gyroid ? "f(−x, −y, −z) = −f" : "f(x + π, y + π, z + π) = −f")} carries {{f < 0}} onto {{f > 0}}; the grid gives {G(finest.VolumeFraction)}."
            : $"The volume fraction of {{f < {G(t)}}} on the {n}³ grid is {G(finest.VolumeFraction)} (at N = {levels[1]}: {G(results[1].VolumeFraction)}).");
        notes.Add($"{MinimalSurfaceCodes.TopologyUnchecked}: the genus and connectivity of the level set are not computed.");
        var fraction = symmetric ? Ex.Rat(new Rational(1, 2)) : Num(finest.VolumeFraction);
        return Report(TpmsName, Vector(Num(richardson), fraction, Vector(a), Num(coarea)), ApproximationStatus.Numerical, notes);
    }

    // ---- Plateau ----------------------------------------------------------------------------------------------------------------------------------

    internal static double[][] ReadPoints(ExpressionNode node, string what, int maximum)
    {
        List<ExpressionNode[]> rows;
        if (node is MatrixExpression m)
            rows = [.. Enumerable.Range(0, m.Rows).Select(i => Enumerable.Range(0, m.Columns).Select(j => m[i, j]).ToArray())];
        else if (node is FunctionExpression { Name: "vector" or "list" } v && v.Arguments.All(a => a is FunctionExpression { Name: "vector" }))
            rows = [.. v.Arguments.Select(a => ((FunctionExpression)a).Arguments.ToArray())];
        else throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, $"The {what} must be a list of points, vector(vector(x, y, z), …).");
        if (rows.Count < 3) throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, $"The {what} needs at least 3 points.");
        if (rows.Count > maximum) throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, $"The {what} has {rows.Count} points; at most {maximum} are accepted.");
        if (rows.Any(r => r.Length is < 2 or > 3)) throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, $"Every point of the {what} must have 2 or 3 coordinates.");
        return [.. rows.Select((r, i) =>
        {
            var p = r.Select((c, j) => Real(c, $"coordinate {j + 1} of point {i + 1}")).ToList();
            if (p.Count == 2) p.Add(0);
            return p.ToArray();
        })];
    }

    private static SymbolicResult Plateau(FunctionExpression call)
    {
        if (Name(call.Arguments[0]) is "solve" or "surface" or "solver")
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.GeneralSolver, "A general Plateau solver is not available; give a closed polyline to test whether it bounds a disc-type solution, or use catcircles for two coaxial circles.");
        var points = ReadPoints(call.Arguments[0], "polyline", MaximumPolylinePoints);
        var (jordan, length, minimum, pair) = Jordan(points);
        var notes = new List<string>();
        if (!jordan)
        {
            notes.Add(pair.B == pair.A + 1 || pair.B == 0 && pair.A == points.Length - 1
                ? $"{MinimalSurfaceCodes.PlateauNotJordan}: the polyline turns straight back at point {pair.B + 1}, so segments {pair.A + 1} and {pair.B + 1} overlap; it is not a Jordan curve and the Douglas–Radó theorem does not apply."
                : $"{MinimalSurfaceCodes.PlateauNotJordan}: segments {pair.A + 1} and {pair.B + 1} of the closed polyline {(minimum == 0 ? "meet" : $"come within {G(minimum)} of each other")} (a Jordan curve needs non-adjacent segments more than 1e-9 of the total length apart), so it is not a Jordan curve and the Douglas–Radó theorem does not apply.");
        }
        else
        {
            notes.Add($"{MinimalSurfaceCodes.PlateauExistence}: the closed polyline is a Jordan curve, so by the Douglas–Radó theorem it bounds a disc-type minimal surface of least area.");
            notes.Add($"{MinimalSurfaceCodes.GeneralSolver}: the surface itself is not computed; this engine has no general Plateau solver.");
        }
        notes.Add(double.IsPositiveInfinity(minimum)
            ? $"{points.Length} points, length {G(length)}; a triangle has no non-adjacent segments."
            : $"{points.Length} points, length {G(length)}; the smallest distance between non-adjacent segments is {G(minimum)}.");
        return Report(PlateauName, Vector(Num(jordan ? 1 : 0), Num(length), Num(minimum)), ApproximationStatus.Numerical, notes);
    }

    /// <summary>Whether a closed polyline is simple: every pair of non-adjacent segments more than 1e-9 apart after scaling to unit length.</summary>
    internal static (bool Jordan, double Length, double MinimumDistance, (int A, int B) Pair) Jordan(double[][] points)
    {
        var n = points.Length;
        double length = 0;
        for (var i = 0; i < n; i++)
        {
            var d = Distance(points[i], points[(i + 1) % n]);
            if (d == 0) throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, $"Points {i + 1} and {(i + 1) % n + 1} coincide, so segment {i + 1} has no length.");
            length += d;
        }
        var minimum = double.MaxValue;
        var pair = (0, 0);
        var locker = new object();
        Parallel.For(0, n, i =>
        {
            var best = double.MaxValue; var bestJ = -1;
            for (var j = i + 2; j < n; j++)
            {
                if (i == 0 && j == n - 1) continue;
                var d = SegmentDistance(points[i], points[(i + 1) % n], points[j], points[(j + 1) % n]);
                if (d < best) { best = d; bestJ = j; }
            }
            if (bestJ < 0) return;
            lock (locker) if (best < minimum) { minimum = best; pair = (i, bestJ); }
        });
        if (minimum == double.MaxValue) minimum = double.PositiveInfinity;
        // Adjacent segments overlap exactly when the polyline turns back on itself at their shared vertex.
        for (var i = 0; i < n; i++)
        {
            var before = Sub(points[i], points[(i + n - 1) % n]);
            var after = Sub(points[(i + 1) % n], points[i]);
            var cross = Cross(before, after);
            if (Dot(before, after) < 0 && Math.Sqrt(Dot(cross, cross)) <= 1e-12 * Math.Sqrt(Dot(before, before) * Dot(after, after)))
                return (false, length, 0, ((i + n - 1) % n, i));
        }
        return (minimum / length > 1e-9, length, minimum, pair);
    }

    private static double[] Sub(double[] a, double[] b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];

    private static double Distance(double[] a, double[] b) { var d = Sub(a, b); return Math.Sqrt(Dot(d, d)); }

    /// <summary>The distance between segments [p1, q1] and [p2, q2] (closest points by clamped parameters, as in Ericson's Real-Time Collision Detection).</summary>
    internal static double SegmentDistance(double[] p1, double[] q1, double[] p2, double[] q2)
    {
        var d1 = Sub(q1, p1); var d2 = Sub(q2, p2); var r = Sub(p1, p2);
        double a = Dot(d1, d1), e = Dot(d2, d2), f = Dot(d2, r);
        double s, t;
        var c = Dot(d1, r);
        var b = Dot(d1, d2);
        var denom = a * e - b * b;
        s = denom > 1e-300 * a * e ? Math.Clamp((b * f - c * e) / denom, 0, 1) : 0;
        t = (b * s + f) / e;
        if (t < 0) { t = 0; s = Math.Clamp(-c / a, 0, 1); }
        else if (t > 1) { t = 1; s = Math.Clamp((b - c) / a, 0, 1); }
        var c1 = new[] { p1[0] + d1[0] * s, p1[1] + d1[1] * s, p1[2] + d1[2] * s };
        var c2 = new[] { p2[0] + d2[0] * t, p2[1] + d2[1] * t, p2[2] + d2[2] * t };
        return Distance(c1, c2);
    }

    // ---- catenoids between coaxial circles ------------------------------------------------------------------------------------------------------

    /// <summary>u* with u tanh u = 1, where the two catenoids merge: h_max/R = u*/cosh u*.</summary>
    internal static double CriticalU()
    {
        double lo = 1, hi = 1.5;
        for (var k = 0; k < 200; k++) { var mid = 0.5 * (lo + hi); if (mid * Math.Tanh(mid) < 1) lo = mid; else hi = mid; }
        return 0.5 * (lo + hi);
    }

    internal static double CatenoidArea(double a, double h) => 2 * Math.PI * (a * h + 0.5 * a * a * Math.Sinh(2 * h / a));

    private static SymbolicResult CatenoidCircles(FunctionExpression call)
    {
        var radius = Real(call.Arguments[0], "radius R");
        var h = Real(call.Arguments[1], "half-separation h");
        if (radius <= 0 || h <= 0) throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "The radius R and the half-separation h must be positive.");
        var u = CriticalU();
        var hMax = radius * u / Math.Cosh(u);
        var aStar = hMax / u;
        var discs = 2 * Math.PI * radius * radius;
        var crossover = radius * Crossover();
        var notes = new List<string>();
        var answers = new List<ExpressionNode>();
        if (Math.Abs(h - hMax) <= 1e-12 * radius)
        {
            notes.Add($"{MinimalSurfaceCodes.PlateauOneCatenoid}: h equals the critical half-separation h_max = {G(hMax)}, where the two catenoids merge into one with a = {G(aStar)}.");
            answers.Add(Vector(Num(aStar), Num(CatenoidArea(aStar, h))));
        }
        else if (h > hMax)
        {
            notes.Add($"{MinimalSurfaceCodes.PlateauNoCatenoid}: h = {G(h)} exceeds h_max = {G(hMax)} (2h/R = {G(2 * hMax / radius)} at the limit), so no catenoid spans the circles; the least-area spanning surface is the pair of discs (the Goldschmidt solution), area {G(discs)}.");
        }
        else
        {
            var roots = NeckRoots(radius, h);
            if (roots.Count != 2)
                throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, $"The root search for a cosh(h/a) = R found {roots.Count} roots below h_max; this should not happen.");
            notes.Add($"{MinimalSurfaceCodes.PlateauTwoCatenoids}: a cosh(h/a) = R has two roots, a = {G(roots[0])} (the thin, unstable catenoid) and a = {G(roots[1])} (the wide one).");
            foreach (var a in roots) answers.Add(Vector(Num(a), Num(CatenoidArea(a, h))));
            var wide = CatenoidArea(roots[1], h);
            notes.Add($"Areas 2π(ah + (a²/2) sinh(2h/a)): {G(CatenoidArea(roots[0], h))} and {G(wide)}; two discs: {G(discs)}. " + (wide < discs
                ? "The wide catenoid has less area than the discs."
                : "The discs have less area than either catenoid, so the wide catenoid is only a local minimum."));
        }
        notes.Add($"For R = {G(radius)}: h_max = {G(hMax)} at a* = {G(aStar)}; the wide catenoid and the discs have equal area at h = {G(crossover)}.");
        return Report(CatenoidCirclesName, Vector([.. answers.Append(Num(discs))]), ApproximationStatus.Numerical, notes);
    }

    /// <summary>The roots of a cosh(h/a) = R on [1e-4 R, R] from a 4001-point grid, each refined by bisection-secant (Brent) to 1e-14.</summary>
    internal static List<double> NeckRoots(double radius, double h)
    {
        double F(double a) { var x = h / a; return x > 700 ? double.PositiveInfinity : a * Math.Cosh(x) - radius; }
        var roots = new List<double>();
        const int count = 4001;
        var lo = 1e-4 * radius;
        var previousA = lo; var previousF = F(lo);
        for (var k = 1; k < count; k++)
        {
            var a = lo + (radius - lo) * k / (count - 1);
            var fa = F(a);
            if (fa == 0) roots.Add(a);
            else if (double.IsFinite(previousF) && Math.Sign(fa) != Math.Sign(previousF)) roots.Add(Brent(F, previousA, a, 1e-14 * radius));
            else if (!double.IsFinite(previousF) && fa < 0) roots.Add(Brent(F, previousA, a, 1e-14 * radius));
            previousA = a; previousF = fa;
        }
        return roots;
    }

    /// <summary>h/R where the wide catenoid's area equals 2πR², by bisection on (0, h_max/R).</summary>
    internal static double Crossover()
    {
        var u = CriticalU();
        double lo = 0.05, hi = u / Math.Cosh(u) - 1e-9;
        double Gap(double h) { var r = NeckRoots(1, h); return CatenoidArea(r[^1], h) - 2 * Math.PI; }
        for (var k = 0; k < 80; k++) { var mid = 0.5 * (lo + hi); if (Gap(mid) < 0) lo = mid; else hi = mid; }
        return 0.5 * (lo + hi);
    }

    internal static double Brent(Func<double, double> f, double a, double b, double tolerance)
    {
        double fa = f(a), fb = f(b);
        if (!double.IsFinite(fa)) { fa = 1e300; }
        if (Math.Abs(fa) < Math.Abs(fb)) { (a, b) = (b, a); (fa, fb) = (fb, fa); }
        double c = a, fc = fa, d = b - a;
        var bisected = true;
        for (var iteration = 0; iteration < 300; iteration++)
        {
            if (fb == 0 || Math.Abs(b - a) < tolerance) return b;
            double s;
            if (fa != fc && fb != fc) s = a * fb * fc / ((fa - fb) * (fa - fc)) + b * fa * fc / ((fb - fa) * (fb - fc)) + c * fa * fb / ((fc - fa) * (fc - fb));
            else s = b - fb * (b - a) / (fb - fa);
            var lower = (3 * a + b) / 4;
            if (!(s > Math.Min(lower, b) && s < Math.Max(lower, b)) || (bisected && Math.Abs(s - b) >= Math.Abs(b - c) / 2) || (!bisected && Math.Abs(s - b) >= Math.Abs(c - d) / 2))
            { s = 0.5 * (a + b); bisected = true; }
            else bisected = false;
            var fs = f(s);
            if (!double.IsFinite(fs)) fs = 1e300;
            d = c; c = b; fc = fb;
            if (Math.Sign(fa) * Math.Sign(fs) < 0) { b = s; fb = fs; } else { a = s; fa = fs; }
            if (Math.Abs(fa) < Math.Abs(fb)) { (a, b) = (b, a); (fa, fb) = (fb, fa); }
        }
        return b;
    }
}
