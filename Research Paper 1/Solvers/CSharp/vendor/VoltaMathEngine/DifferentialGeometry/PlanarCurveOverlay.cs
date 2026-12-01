using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.DifferentialGeometry;

/// <summary>
/// What the planar overlay draws for a plane curve: the curve over a parameter range, and at each listed parameter a point marker, the unit tangent
/// and the signed normal as short segments, and the osculating circle. The evolute is sampled over the same range and split into separate branches
/// wherever κ changes sign or vanishes, so no chord is drawn through the point at infinity. A circle whose radius would leave the clip box (κ → 0) is
/// not drawn and is flagged; a centre of curvature outside the clip box breaks the evolute there.
/// </summary>
internal sealed record PlanarOverlay(
    IReadOnlyList<IReadOnlyList<double[]>> Paths,
    int Points,
    int Circles,
    int EvoluteBranches,
    IReadOnlyList<string> Notes);

internal static class PlanarCurveOverlay
{
    /// <summary>Samples of the curve and of its evolute over the parameter range at the Balanced detail level; other levels scale it.</summary>
    public const int RangeSamples = 600;

    /// <summary>Points on each drawn osculating circle at the Balanced detail level; other levels scale it.</summary>
    public const int CircleSamples = 160;

    /// <summary>Overlays are drawn for at most this many parameters at the Balanced detail level. A higher level allows more; a lower level never allows fewer.</summary>
    public const int MaximumPoints = 40;

    public static PlanarOverlay Build(ParametricCurve curve, IReadOnlyList<double> ts, double from, double to, VoltaMathEngine.Graphing.Graph2DDetailProfile? profile = null)
    {
        profile ??= VoltaMathEngine.Graphing.Graph2DDetailProfile.Balanced;
        var rangeSamples = profile.ScaleCurve(RangeSamples);
        var circleSamples = profile.ScaleCurve(CircleSamples);
        var maximumPoints = Math.Max(MaximumPoints, profile.ScaleCurve(MaximumPoints));
        if (!curve.Planar) throw new CurveGeometryRefusal(CurveGeometryCodes.InvalidArgument, "The planar overlay is for plane curves vector(x(t), y(t)) or graphs y = f(x).");
        if (ts.Count == 0 || ts.Count > maximumPoints) throw new CurveGeometryRefusal(CurveGeometryCodes.InvalidArgument, $"List from 1 to {maximumPoints} parameters.");
        if (!(to > from)) throw new CurveGeometryRefusal(CurveGeometryCodes.InvalidArgument, "The parameter range needs its start below its end.");
        var numeric = curve.Numeric();
        var paths = new List<IReadOnlyList<double[]>>();
        var notes = new List<string>();

        // The curve, broken where it is undefined.
        var curvePath = new List<double[]>();
        var minX = double.PositiveInfinity; var maxX = double.NegativeInfinity; var minY = double.PositiveInfinity; var maxY = double.NegativeInfinity;
        void Flush(List<double[]> path) { if (path.Count >= 2) paths.Add([.. path]); path.Clear(); }
        for (var i = 0; i <= rangeSamples; i++)
        {
            var t = from + (to - from) * i / rangeSamples;
            var p = numeric.R(t);
            if (p.Any(v => !double.IsFinite(v))) { Flush(curvePath); continue; }
            curvePath.Add(p);
            (minX, maxX, minY, maxY) = (Math.Min(minX, p[0]), Math.Max(maxX, p[0]), Math.Min(minY, p[1]), Math.Max(maxY, p[1]));
        }
        Flush(curvePath);
        if (!double.IsFinite(minX)) throw new CurveGeometryRefusal(CurveGeometryCodes.InvalidArgument, "The curve has no finite point in the parameter range.");
        var diagonal = Math.Max(Math.Sqrt((maxX - minX) * (maxX - minX) + (maxY - minY) * (maxY - minY)), 1e-6);
        // The clip box is the curve's bounding box enlarged by one diagonal on every side.
        var (clipX0, clipX1, clipY0, clipY1) = (minX - diagonal, maxX + diagonal, minY - diagonal, maxY + diagonal);
        bool Inside(double[] p) => p[0] >= clipX0 && p[0] <= clipX1 && p[1] >= clipY0 && p[1] <= clipY1;
        var segment = 0.12 * diagonal;
        var marker = 0.015 * diagonal;

        var circles = 0;
        foreach (var t in ts)
        {
            var p = numeric.R(t);
            var f = numeric.Frame(t);
            if (p.Concat(f.T).Any(v => !double.IsFinite(v)) || !(f.Speed > 1e-12))
            {
                notes.Add($"{curve.Parameter} = {CurveGeometryOperations.G(t)}: {CurveGeometryCodes.NonRegular}: the curve is not regular there, so nothing is drawn.");
                continue;
            }
            paths.Add([[p[0] - marker, p[1]], [p[0] + marker, p[1]]]);
            paths.Add([[p[0], p[1] - marker], [p[0], p[1] + marker]]);
            paths.Add([p, [p[0] + segment * f.T[0], p[1] + segment * f.T[1]]]);
            paths.Add([p, [p[0] + segment * f.N[0], p[1] + segment * f.N[1]]]);
            var radius = Math.Abs(1 / f.Kappa);
            if (!double.IsFinite(radius) || Math.Abs(f.Kappa) <= 1e-12)
            {
                notes.Add($"{curve.Parameter} = {CurveGeometryOperations.G(t)}: {CurveGeometryCodes.ZeroCurvature}: κ = 0, so the osculating circle is the tangent line; no circle is drawn.");
                continue;
            }
            double[] centre = [p[0] + f.N[0] / f.Kappa, p[1] + f.N[1] / f.Kappa];
            if (radius > 10 * diagonal)
            {
                notes.Add($"{curve.Parameter} = {CurveGeometryOperations.G(t)}: κ = {CurveGeometryOperations.G(f.Kappa)} is near 0 (radius {CurveGeometryOperations.G(radius)}, more than ten times the size of the curve), so the circle is not drawn.");
                continue;
            }
            // The circle is drawn only inside the clip box, broken where it leaves it.
            var arc = new List<double[]>();
            for (var k = 0; k <= circleSamples; k++)
            {
                var a = 2 * Math.PI * k / circleSamples;
                double[] q = [centre[0] + radius * Math.Cos(a), centre[1] + radius * Math.Sin(a)];
                if (Inside(q)) arc.Add(q); else Flush(arc);
            }
            Flush(arc);
            circles++;
            notes.Add($"{curve.Parameter} = {CurveGeometryOperations.G(t)}: point ({CurveGeometryOperations.G(p[0])}, {CurveGeometryOperations.G(p[1])}), κ = {CurveGeometryOperations.G(f.Kappa)}, centre of curvature ({CurveGeometryOperations.G(centre[0])}, {CurveGeometryOperations.G(centre[1])}), radius {CurveGeometryOperations.G(radius)}{(Inside(centre) ? "" : " (centre outside the clip box; the circle is clipped)")}.");
        }

        // The evolute, split where κ vanishes or changes sign and where the centre leaves the clip box.
        var branches = 0;
        var evolute = new List<double[]>();
        var lastSign = 0;
        void Close() { if (evolute.Count >= 2) { paths.Add([.. evolute]); branches++; } evolute.Clear(); }
        for (var i = 0; i <= rangeSamples; i++)
        {
            var t = from + (to - from) * i / rangeSamples;
            var f = numeric.Frame(t);
            var p = numeric.R(t);
            var sign = Math.Abs(f.Kappa) <= 1e-12 || !double.IsFinite(f.Kappa) ? 0 : Math.Sign(f.Kappa);
            if (sign == 0 || sign != lastSign) Close();
            lastSign = sign;
            if (sign == 0) continue;
            double[] centre = [p[0] + f.N[0] / f.Kappa, p[1] + f.N[1] / f.Kappa];
            if (centre.Any(v => !double.IsFinite(v)) || !Inside(centre)) { Close(); continue; }
            evolute.Add(centre);
        }
        Close();
        notes.Add($"Evolute sampled at {rangeSamples + 1} parameters over [{CurveGeometryOperations.G(from)}, {CurveGeometryOperations.G(to)}] in {branches} branch{(branches == 1 ? "" : "es")}, split where κ vanishes or changes sign and where the centre of curvature leaves the clip box (the curve's bounding box enlarged by its diagonal on each side).");
        notes.Add($"Tangent and normal segments have length {CurveGeometryOperations.G(segment)}; the normal is the signed normal (T turned a quarter turn counterclockwise).");
        return new(paths, ts.Count, circles, branches, notes);
    }

    /// <summary>Reads the calculator form curveoverlay(curve, t, vector(t1, …)) or curveoverlay(curve, t, vector(t1, …), vector(a, b)).</summary>
    public static (ParametricCurve Curve, double[] Ts, double From, double To) Read(FunctionExpression call)
    {
        var curve = ParametricCurve.Parse(call.Arguments[0], call.Arguments[1]);
        if (call.Arguments[2] is not FunctionExpression { Name: "vector" } list || list.Arguments.Length == 0)
            throw new CurveGeometryRefusal(CurveGeometryCodes.InvalidArgument, "List the parameters as vector(t1, t2, …).");
        var ts = list.Arguments.Select(a => Number(a, "parameter")).ToArray();
        double from, to;
        if (call.Arguments.Length == 4)
        {
            if (call.Arguments[3] is not FunctionExpression { Name: "vector", Arguments.Length: 2 } range)
                throw new CurveGeometryRefusal(CurveGeometryCodes.InvalidArgument, "Give the parameter range as vector(a, b).");
            (from, to) = (Number(range.Arguments[0], "range start"), Number(range.Arguments[1], "range end"));
        }
        else
        {
            var span = Math.Max(ts.Max() - ts.Min(), 1);
            (from, to) = (ts.Min() - span / 2, ts.Max() + span / 2);
        }
        return (curve, ts, from, to);
    }

    private static double Number(ExpressionNode node, string what)
        => MinimalSurfaces.NumericalOperationsBridge.TryConstant(node, out var v) && double.IsFinite(v) ? v
            : throw new CurveGeometryRefusal(CurveGeometryCodes.InvalidArgument, $"The {what} must be a finite real number.");
}
