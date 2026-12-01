using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Graphing;

/// <summary>
/// A numerically solved differential equation drawn on the 2D graph. The source is the text the user typed, so the curve is solved again
/// when a workspace is restored or the sampling detail changes.
/// </summary>
public sealed record OdeCurveObject(string Id, string Source, GraphDomainInterval ParameterDomain, GraphPresentationMetadata? Presentation = null)
    : GraphPathObject(Id, Source, ParameterDomain, Presentation);

public sealed record OdeCurveResult(IReadOnlyList<GraphPathSample>? Samples, string? Error, string? Note);

/// <summary>
/// Two ways to draw a solved equation. <c>ode(f(x, y), x0, y0, x1)</c> is the solution of y' = f(x, y) through (x0, y0), followed from x0 to x1 in either direction.
/// <c>trajectory(vector(f1, f2), vector(x0, y0), T)</c> is the path of the planar system x' = f1, y' = f2 from (x0, y0) for time T. Both are
/// numerical (adaptive Dormand-Prince 5(4)), not symbolic.
/// </summary>
public static class OdeCurve2D
{
    public const string OdeShape = "Write it as ode(f(x, y), x0, y0, x1), for example ode(x - y, 0, 1, 5) for y' = x - y with y(0) = 1.";

    public static bool IsOdeCurve(string? text) => AnalysisRoutes2D.IsRoute(text) || DynamicsVisual.IsDynamics(text) || RasterLayer2D.IsRaster(text) || OptimizationVisual2D.IsOptimization(text) || NumericalVisual2D.IsVisual(text) || ShapeVisual2D.IsShape(text) || FieldGlyphs2D.IsField(text) || PortraitVisual2D.IsPortrait(text) || StreamlineVisual2D.IsStreamplot(text) || CurveOverlay2D.IsOverlay(text) || Cobweb2D.IsCobweb(text) || DerivativeGraph2D.IsDerivativeGraph(text) || AnalysisVisual2D.IsAnalysis(text) || NonclassicalViews2D.IsView(text) || text is not null && (text.TrimStart().StartsWith("ode(", StringComparison.OrdinalIgnoreCase) || OdeTrajectory.IsTrajectory(text));

    // A drawn curve depends only on its text and sample count, and the graph asks for it again after every pan and zoom.
    // Solving a periodic orbit or a manifold takes a noticeable fraction of a second, so each result is kept and handed back.
    private const int CacheLimit = 64;
    private static readonly System.Collections.Concurrent.ConcurrentDictionary<(string Text, int? SampleCount, Graph2DDetailProfile Profile), OdeCurveResult> Solved = new();

    /// <summary>
    /// Builds what <paramref name="text"/> draws. The counts come from <paramref name="profile"/> (Balanced when omitted, which keeps the counts the
    /// engine used before detail levels existed); a <paramref name="sampleCount"/> passed by the caller still wins for a solved curve.
    /// </summary>
    public static OdeCurveResult TryBuild(string text, int? sampleCount = null, Graph2DDetailProfile? profile = null)
    {
        profile ??= Graph2DDetailProfile.Balanced;
        var key = (text, sampleCount, profile);
        if (Solved.TryGetValue(key, out var known)) return known;
        var result = Build(text, sampleCount, profile);
        if (Solved.Count >= CacheLimit) Solved.Clear();
        return Solved.GetOrAdd(key, result);
    }

    private static OdeCurveResult Build(string text, int? sampleCount, Graph2DDetailProfile profile)
    {
        // Analysis views with their own router; checked first so the Riemann-problem form of riemann( is not read as a Riemann sum.
        if (AnalysisRoutes2D.IsRoute(text)) return AnalysisRoutes2D.TryBuild(text, profile);
        if (DynamicsVisual.IsDynamics(text)) return DynamicsVisual.TryBuild2D(text);
        if (RasterLayer2D.IsRaster(text)) return RasterLayer2D.TryBuild(text);
        if (OptimizationVisual2D.IsOptimization(text)) return OptimizationVisual2D.TryBuild(text);
        if (NumericalVisual2D.IsVisual(text)) return NumericalVisual2D.TryBuild(text);
        if (ShapeVisual2D.IsShape(text)) return ShapeVisual2D.TryBuild(text);
        if (FieldGlyphs2D.IsField(text)) return FieldGlyphs2D.TryBuild(text);
        if (PortraitVisual2D.IsPortrait(text)) return PortraitVisual2D.TryBuild(text);
        if (StreamlineVisual2D.IsStreamplot(text)) return StreamlineVisual2D.TryBuild(text);
        if (CurveOverlay2D.IsOverlay(text)) return CurveOverlay2D.TryBuild(text, profile);
        if (Cobweb2D.IsCobweb(text)) return Cobweb2D.TryBuild(text, profile);
        if (DerivativeGraph2D.IsDerivativeGraph(text)) return DerivativeGraph2D.TryBuild(text, null, profile);
        if (AnalysisVisual2D.IsAnalysis(text)) return AnalysisVisual2D.TryBuild(text, profile);
        if (NonclassicalViews2D.IsView(text)) return NonclassicalViews2D.TryBuild(text, profile);
        var samples = Math.Max(2, sampleCount ?? profile.CurveSamples);
        if (OdeTrajectory.IsTrajectory(text)) return FromTrajectory(text, samples);

        var parsed = new Parsing.MathExpressionParser().Parse(text);
        if (!parsed.IsSuccess || parsed.Expression is not FunctionExpression { Name: "ode", Arguments.Length: 4 } call) return new(null, OdeShape, null);
        var evaluator = new NumericalEvaluator();
        if (!Real(evaluator, call.Arguments[1], out var x0) || !Real(evaluator, call.Arguments[2], out var y0) || !Real(evaluator, call.Arguments[3], out var x1))
            return new(null, "The starting point and the end of the interval must be real numbers. " + OdeShape, null);
        if (x1 == x0) return new(null, "The end of the interval must differ from the starting x.", null);

        var forward = x1 > x0;
        var solved = OdeTrajectory.BuildFrom([OdeTrajectory.Number(1), call.Arguments[0]], [x0, y0], Math.Abs(x1 - x0), samples, forward ? 1 : -1);
        return Convert(solved, vertex => vertex.Position.X);
    }

    /// <summary>The samples of a stored curve, found again from its source.</summary>
    public static IReadOnlyList<GraphPathSample> Sample(OdeCurveObject curve, int? sampleCount = null, Graph2DDetailProfile? profile = null)
    {
        var result = TryBuild(curve.Source, sampleCount, profile);
        return result.Samples ?? [];
    }

    private static OdeCurveResult FromTrajectory(string text, int samples)
    {
        var parsed = new Parsing.MathExpressionParser().Parse(text);
        if (parsed.IsSuccess && parsed.Expression is FunctionExpression { Arguments.Length: 3 } call && call.Arguments[0] is FunctionExpression { Name: "vector", Arguments.Length: not 2 })
            return new(null, "A 2D graph draws a planar system, so give two equations: trajectory(vector(f1, f2), vector(x0, y0), T). Three equations are drawn on the 3D graph.", null);
        return Convert(OdeTrajectory.TryBuild(text, samples), vertex => vertex.Parameter ?? 0);
    }

    private static OdeCurveResult Convert(OdeTrajectoryResult solved, Func<Graph3DMeshVertex, double> parameter)
    {
        if (solved.Curve is not { } curve) return new(null, solved.Error, null);
        var points = curve.Vertices.Select(vertex => new GraphPathSample(parameter(vertex), new GraphCoordinate(vertex.Position.X, vertex.Position.Y))).ToArray();
        return points.Length < 2 ? new(null, "The curve is too short to draw.", solved.Note) : new(points, null, solved.Note);
    }

    private static bool Real(NumericalEvaluator evaluator, ExpressionNode node, out double value)
    {
        var result = evaluator.Evaluate(node);
        value = result.IsSuccess && result.Value!.Kind != NumericKind.Complex ? result.Value.ToDouble() : double.NaN;
        return double.IsFinite(value);
    }
}
