using VoltaMathEngine.DifferentialGeometry;

namespace VoltaMathEngine.Graphing;

/// <summary>
/// <c>curveoverlay(vector(x, y), t, vector(t1, …))</c> or <c>curveoverlay(vector(x, y), t, vector(t1, …), vector(a, b))</c> draws a plane curve with,
/// at each listed parameter, a point marker, the unit tangent and signed normal and the osculating circle, together with the evolute split into
/// branches where κ vanishes or changes sign. A circle with κ near 0 is not drawn and the note says so.
/// </summary>
public static class CurveOverlay2D
{
    public const string Shape = "Write it as curveoverlay(vector(x, y), t, vector(t1, t2, …)) or with a parameter range vector(a, b) as a fourth argument, for example curveoverlay(vector(t, t^3), t, vector(-0.5, 0.5), vector(-1.2, 1.2)).";

    public static bool IsOverlay(string? text) => text?.TrimStart().StartsWith("curveoverlay(", StringComparison.OrdinalIgnoreCase) == true;

    public static OdeCurveResult TryBuild(string text, Graph2DDetailProfile? profile = null)
    {
        var parsed = new Parsing.MathExpressionParser().Parse(text);
        if (!parsed.IsSuccess || parsed.Expression is not Expressions.FunctionExpression call || call.Arguments.Length is < 3 or > 4) return new(null, Shape, null);
        try
        {
            var (curve, ts, from, to) = PlanarCurveOverlay.Read(call);
            var overlay = PlanarCurveOverlay.Build(curve, ts, from, to, profile ?? Graph2DDetailProfile.Balanced);
            var samples = new List<GraphPathSample>();
            foreach (var path in overlay.Paths)
                for (var i = 0; i < path.Count; i++)
                    samples.Add(new(samples.Count, new GraphCoordinate(path[i][0], path[i][1]), IsSegmentBreak: i == 0));
            var note = $"{overlay.Points} points, {overlay.Circles} osculating circle{(overlay.Circles == 1 ? "" : "s")}, evolute in {overlay.EvoluteBranches} branch{(overlay.EvoluteBranches == 1 ? "" : "es")}; status Numerical. " + string.Join(" ", overlay.Notes);
            return new(samples, null, note);
        }
        catch (CurveGeometryRefusal stop) { return new(null, $"{stop.Code}: {stop.Message}", null); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException or Calculus.Variations.VariationsStop)
        {
            return new(null, ex.Message + " " + Shape, null);
        }
    }
}
