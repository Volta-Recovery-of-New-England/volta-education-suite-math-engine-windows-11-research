using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.DifferentialGeometry;

internal static partial class CurveGeometryOperations
{
    /// <summary>
    /// curveoverlay(curve, t, vector(t1, …)[, vector(a, b)]): the drawing the 2D graph shows for the same text, reported as
    /// vector(points, circles drawn, evolute branches) with one note per listed parameter. Every value is floating point.
    /// </summary>
    private static SymbolicResult Overlay(FunctionExpression call)
    {
        var (curve, ts, from, to) = PlanarCurveOverlay.Read(call);
        var overlay = PlanarCurveOverlay.Build(curve, ts, from, to);
        var notes = new List<string?> { $"Curve {Text(Vector(curve.R))} over {curve.Parameter} in [{G(from)}, {G(to)}]; drawn on the 2D graph by entering the same call there." };
        notes.AddRange(overlay.Notes);
        return Report(OverlayName, Vector([Num(overlay.Points), Num(overlay.Circles), Num(overlay.EvoluteBranches)]), ApproximationStatus.Numerical, notes);
    }
}
