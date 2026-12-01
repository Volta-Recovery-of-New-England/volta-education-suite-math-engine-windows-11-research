using VoltaMathEngine.Application;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Graphing;

public sealed class Graph3DProbeService
{
    private readonly Graph3DExpressionEvaluator? _evaluator;
    public Graph3DProbeService(IMathApplicationService? application = null) => _evaluator = application is null ? null : new Graph3DExpressionEvaluator(application);
    public IReadOnlyList<Graph3DParametricProbe> ProbeCurve(Graph3DParametricCurve curve, Graph3DPolyline geometry, Graph3DPoint target, double tolerance = double.PositiveInfinity)
    {
        curve.Validate(); ArgumentNullException.ThrowIfNull(geometry); if (!target.IsFinite || (!double.IsFinite(tolerance) && !double.IsPositiveInfinity(tolerance)) || tolerance < 0) throw new ArgumentOutOfRangeException(nameof(tolerance));
        if (_evaluator is null) return VertexCurveProbes(curve, geometry, target, tolerance);

        var context = (curve.Context ?? new(EvaluationIntent.Approximate)).Validate(); var candidates = new List<Graph3DParametricProbe>(); var evaluations = 0; const int maximumEvaluations = 512;
        foreach (var segment in geometry.Segments is { Count: > 0 } retained ? retained : [geometry.Vertices])
        {
            var ordered = segment.Where(vertex => vertex.Position.IsFinite && vertex.Parameter is { } parameter && double.IsFinite(parameter)).OrderBy(vertex => vertex.Parameter!.Value).ToArray();
            foreach (var vertex in ordered) Add(vertex.Parameter!.Value, vertex.Position);
            for (var index = 0; index + 1 < ordered.Length && evaluations < maximumEvaluations; index++)
            {
                var left = ordered[index].Parameter!.Value; var right = ordered[index + 1].Parameter!.Value; if (right <= left) continue;
                var best = RefineInterval(left, right, context, ref evaluations); if (best is { } refined) Add(refined.Parameter, refined.Point);
            }
        }
        return candidates.Where(probe => probe.Distance <= tolerance).GroupBy(probe => Math.Round(probe.Parameters[0], 7)).Select(group => group.OrderBy(probe => probe.Distance).First()).OrderBy(probe => probe.Parameters[0]).ToArray();

        void Add(double parameter, Graph3DPoint point)
        {
            var distance = Distance(point, target); if (double.IsFinite(distance)) candidates.Add(new(curve.Id, point, [parameter], distance, curve.Revision));
        }

        (double Parameter, Graph3DPoint Point)? RefineInterval(double left, double right, EvaluationContext evaluationContext, ref int budget)
        {
            var first = Evaluate(left, evaluationContext, ref budget); var second = Evaluate(right, evaluationContext, ref budget); if (first is null || second is null) return null;
            var a = left; var b = right; var phi = (Math.Sqrt(5) - 1) / 2; var x1 = b - phi * (b - a); var x2 = a + phi * (b - a); var f1 = SquaredDistance(x1, evaluationContext, ref budget); var f2 = SquaredDistance(x2, evaluationContext, ref budget);
            for (var iteration = 0; iteration < 18 && budget < maximumEvaluations && double.IsFinite(f1) && double.IsFinite(f2); iteration++)
            {
                if (f1 <= f2) { b = x2; x2 = x1; f2 = f1; x1 = b - phi * (b - a); f1 = SquaredDistance(x1, evaluationContext, ref budget); }
                else { a = x1; x1 = x2; f1 = f2; x2 = a + phi * (b - a); f2 = SquaredDistance(x2, evaluationContext, ref budget); }
            }
            var parameter = f1 <= f2 ? x1 : x2; var point = Evaluate(parameter, evaluationContext, ref budget); return point is { } value ? (parameter, value) : null;
        }

        double SquaredDistance(double parameter, EvaluationContext evaluationContext, ref int budget)
        {
            var point = Evaluate(parameter, evaluationContext, ref budget); if (point is not { } value) return double.PositiveInfinity; var delta = value - target; return Graph3DVector.Dot(delta, delta);
        }

        Graph3DPoint? Evaluate(double parameter, EvaluationContext evaluationContext, ref int budget)
        {
            if (budget++ >= maximumEvaluations) return null;
            var variables = new Dictionary<string, double> { [curve.Parameter] = parameter }; var x = _evaluator!.Evaluate(curve.XExpression, variables, evaluationContext).Value; var y = _evaluator.Evaluate(curve.YExpression, variables, evaluationContext).Value; var z = _evaluator.Evaluate(curve.ZExpression, variables, evaluationContext).Value;
            return x is { } xv && y is { } yv && z is { } zv && double.IsFinite(xv) && double.IsFinite(yv) && double.IsFinite(zv) ? new Graph3DPoint(xv, yv, zv) : null;
        }
    }
    public IReadOnlyList<Graph3DParametricProbe> ProbeSurface(Graph3DParametricSurface surface, Graph3DMesh geometry, Graph3DPoint target, double tolerance = double.PositiveInfinity)
    {
        surface.Validate(); ArgumentNullException.ThrowIfNull(geometry); if (!target.IsFinite || (!double.IsFinite(tolerance) && !double.IsPositiveInfinity(tolerance)) || tolerance < 0) throw new ArgumentOutOfRangeException(nameof(tolerance));
        if (_evaluator is null) return VertexSurfaceProbes(surface, geometry, target, tolerance);
        var context = (surface.Context ?? new(EvaluationIntent.Approximate)).Validate(); var candidates = new List<Graph3DParametricProbe>(); var evaluations = 0; const int maximumEvaluations = 2048;
        foreach (var vertex in geometry.Vertices.Where(vertex => vertex.Position.IsFinite && vertex.U is { } && vertex.V is { })) Add(vertex.U!.Value, vertex.V!.Value, vertex.Position);
        foreach (var patch in geometry.Patches.Where(patch => patch.Count > 0).OrderBy(patch => PatchDistance(patch, target)))
        {
            var finite = patch.Where(vertex => vertex.Position.IsFinite && vertex.U is { } && vertex.V is { }).ToArray(); if (finite.Length == 0) continue;
            var u0 = finite.Min(vertex => vertex.U!.Value); var u1 = finite.Max(vertex => vertex.U!.Value); var v0 = finite.Min(vertex => vertex.V!.Value); var v1 = finite.Max(vertex => vertex.V!.Value); var best = RefinePatch(u0, u1, v0, v1, context, ref evaluations); if (best is { } refined) Add(refined.U, refined.V, refined.Point);
            if (evaluations >= maximumEvaluations) break;
        }
        return candidates.Where(probe => probe.Distance <= tolerance).GroupBy(probe => $"{Math.Round(probe.Parameters[0], 7)}:{Math.Round(probe.Parameters[1], 7)}").Select(group => group.OrderBy(probe => probe.Distance).First()).OrderBy(probe => probe.Distance).ToArray();

        void Add(double u, double v, Graph3DPoint point)
        {
            var distance = Distance(point, target); if (double.IsFinite(distance)) candidates.Add(new(surface.Id, point, [u, v], distance, surface.Revision));
        }

        (double U, double V, Graph3DPoint Point)? RefinePatch(double u0, double u1, double v0, double v1, EvaluationContext evaluationContext, ref int budget)
        {
            (double U, double V, Graph3DPoint Point, double Distance)? best = null;
            for (var iteration = 0; iteration < 10 && budget < maximumEvaluations; iteration++)
            {
                var du = (u1 - u0) / 2; var dv = (v1 - v0) / 2;
                for (var iu = 0; iu <= 2; iu++) for (var iv = 0; iv <= 2; iv++)
                {
                    var u = u0 + du * iu; var v = v0 + dv * iv; var point = Evaluate(u, v, evaluationContext, ref budget); if (point is not { } value) continue; var distance = Distance(value, target); if (best is null || distance < best.Value.Distance) best = (u, v, value, distance);
                }
                if (best is not { } selected) break; var spanU = Math.Max((u1 - u0) / 2, 1e-12); var spanV = Math.Max((v1 - v0) / 2, 1e-12); u0 = Math.Max(u0, selected.U - spanU / 2); u1 = Math.Min(u1, selected.U + spanU / 2); v0 = Math.Max(v0, selected.V - spanV / 2); v1 = Math.Min(v1, selected.V + spanV / 2);
            }
            return best is { } result ? (result.U, result.V, result.Point) : null;
        }

        Graph3DPoint? Evaluate(double u, double v, EvaluationContext evaluationContext, ref int budget)
        {
            if (budget++ >= maximumEvaluations) return null; var variables = new Dictionary<string, double> { [surface.UParameter] = u, [surface.VParameter] = v }; var x = _evaluator!.Evaluate(surface.XExpression, variables, evaluationContext).Value; var y = _evaluator.Evaluate(surface.YExpression, variables, evaluationContext).Value; var z = _evaluator.Evaluate(surface.ZExpression, variables, evaluationContext).Value; return x is { } xv && y is { } yv && z is { } zv && double.IsFinite(xv) && double.IsFinite(yv) && double.IsFinite(zv) ? new Graph3DPoint(xv, yv, zv) : null;
        }

        static double PatchDistance(IReadOnlyList<Graph3DMeshVertex> patch, Graph3DPoint target)
        {
            var finite = patch.Where(vertex => vertex.Position.IsFinite).Select(vertex => vertex.Position).ToArray(); if (finite.Length == 0) return double.PositiveInfinity; var x = Math.Clamp(target.X, finite.Min(point => point.X), finite.Max(point => point.X)); var y = Math.Clamp(target.Y, finite.Min(point => point.Y), finite.Max(point => point.Y)); var z = Math.Clamp(target.Z, finite.Min(point => point.Z), finite.Max(point => point.Z)); return (new Graph3DPoint(x, y, z) - target).Length;
        }
    }
    public IReadOnlyList<Graph3DDataPointProbe> ProbePointCloud(Graph3DPointCloud cloud, Graph3DPointCloudGeometry geometry, Graph3DPoint target, double tolerance = double.PositiveInfinity)
    {
        cloud.Validate(); ArgumentNullException.ThrowIfNull(geometry); if (double.IsNaN(tolerance) || tolerance < 0) throw new ArgumentOutOfRangeException(nameof(tolerance)); return geometry.Samples.Select(sample => new { Sample = sample, Distance = Distance(sample.Position, target) }).Where(item => item.Distance <= tolerance).OrderBy(item => item.Distance).Select(item => new Graph3DDataPointProbe(cloud.Id, item.Sample.SourceDatasetId, item.Sample.RowId, item.Sample.Position, item.Sample.SourceValues, cloud.Revision)).ToArray();
    }
    private static IReadOnlyList<Graph3DParametricProbe> VertexCurveProbes(Graph3DParametricCurve curve, Graph3DPolyline geometry, Graph3DPoint target, double tolerance)
    {
        return geometry.Vertices.Where(vertex => vertex.Position.IsFinite).Select(vertex => new Graph3DParametricProbe(curve.Id, vertex.Position, vertex.Parameter is { } value ? [value] : [], Distance(vertex.Position, target), curve.Revision)).Where(probe => probe.Distance <= tolerance).OrderBy(probe => probe.Distance).ToArray();
    }
    private static IReadOnlyList<Graph3DParametricProbe> VertexSurfaceProbes(Graph3DParametricSurface surface, Graph3DMesh geometry, Graph3DPoint target, double tolerance)
    {
        return geometry.Vertices.Where(vertex => vertex.Position.IsFinite).Select(vertex => new Graph3DParametricProbe(surface.Id, vertex.Position, vertex.U is { } u && vertex.V is { } v ? [u, v] : [], Distance(vertex.Position, target), surface.Revision)).Where(probe => probe.Distance <= tolerance).OrderBy(probe => probe.Distance).ToArray();
    }
    private static double Distance(Graph3DPoint left, Graph3DPoint right) => (left - right).Length;
}
