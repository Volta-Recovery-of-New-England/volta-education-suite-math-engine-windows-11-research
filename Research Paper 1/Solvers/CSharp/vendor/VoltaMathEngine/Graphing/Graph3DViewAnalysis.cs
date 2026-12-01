using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Application;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Parsing;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Graphing;

public sealed record Graph3DCamera(
    Graph3DPoint Target = default,
    double Distance = 20,
    double Yaw = 0,
    double Pitch = 0.4,
    Graph3DProjectionKind Projection = Graph3DProjectionKind.Perspective,
    double FieldOfViewDegrees = 45,
    double NearPlane = 0.01,
    double FarPlane = 10_000)
{
    public Graph3DCamera Validate()
    {
        if (!Target.IsFinite || !double.IsFinite(Distance) || Distance <= 0 || !double.IsFinite(Yaw) || !double.IsFinite(Pitch) || Pitch < -Math.PI / 2 || Pitch > Math.PI / 2 || !Enum.IsDefined(Projection) || !double.IsFinite(FieldOfViewDegrees) || FieldOfViewDegrees is <= 1 or >= 179 || !double.IsFinite(NearPlane) || NearPlane <= 0 || !double.IsFinite(FarPlane) || FarPlane <= NearPlane) throw new ArgumentException("The 3D camera state is invalid.");
        return this;
    }
    public Graph3DCamera Orbit(double deltaYaw, double deltaPitch) => (this with { Yaw = WrapAngle(Yaw + deltaYaw), Pitch = Math.Clamp(Pitch + deltaPitch, -Math.PI / 2, Math.PI / 2) }).Validate();

    // Yaw is a bare double with no periodic bound, so unwrapped it grows without limit
    // under sustained orbiting (mouse-drag, held WASD, or a scripted spin) — cosmetically
    // (HUD shows e.g. "-2642°") and eventually numerically, as double precision thins out
    // for huge magnitudes. Wrap back into (-pi, pi]; sin/cos are periodic so the camera's
    // actual orientation is unaffected.
    private static double WrapAngle(double radians)
    {
        var wrapped = radians % (2 * Math.PI);
        if (wrapped <= -Math.PI) wrapped += 2 * Math.PI;
        else if (wrapped > Math.PI) wrapped -= 2 * Math.PI;
        return wrapped;
    }
    public Graph3DCamera Dolly(double factor)
    {
        if (!double.IsFinite(factor) || factor <= 0) throw new ArgumentOutOfRangeException(nameof(factor));
        var minimumDistance = NearPlane * 2; var maximumDistance = Math.Max(minimumDistance, FarPlane * .5); return (this with { Distance = Math.Clamp(Distance * factor, minimumDistance, maximumDistance) }).Validate();
    }
    public Graph3DCamera Pan(Graph3DVector delta) => (this with { Target = Target + delta }).Validate();
    public Graph3DCamera FitToPoints(IEnumerable<Graph3DPoint> points, double margin = 1.2)
    {
        ArgumentNullException.ThrowIfNull(points); if (!double.IsFinite(margin) || margin < 1) throw new ArgumentOutOfRangeException(nameof(margin)); var finite = points.Where(point => point.IsFinite).ToArray(); if (finite.Length == 0) return this;
        var target = new Graph3DPoint(finite.Average(point => point.X), finite.Average(point => point.Y), finite.Average(point => point.Z));
        var forward = new Graph3DVector(Math.Cos(Pitch) * Math.Sin(Yaw), Math.Cos(Pitch) * Math.Cos(Yaw), Math.Sin(Pitch)).Normalize();
        var upReference = Math.Abs(Graph3DVector.Dot(forward, new Graph3DVector(0, 0, 1))) > .999 ? new Graph3DVector(0, 1, 0) : new Graph3DVector(0, 0, 1);
        var right = Graph3DVector.Cross(forward, upReference).Normalize(); var up = Graph3DVector.Cross(right, forward).Normalize();
        var horizontalExtent = finite.Max(point => Math.Abs(Graph3DVector.Dot(point - target, right))); var verticalExtent = finite.Max(point => Math.Abs(Graph3DVector.Dot(point - target, up))); var depthExtent = finite.Max(point => Math.Abs(Graph3DVector.Dot(point - target, forward)));
        var fovRadians = FieldOfViewDegrees * Math.PI / 180; var minimumDistance = NearPlane * 2; var maximumDistance = Math.Max(minimumDistance, FarPlane * .5); var projectedExtent = Math.Max(horizontalExtent, verticalExtent); var requestedDistance = Projection == Graph3DProjectionKind.Perspective ? Math.Max(minimumDistance, projectedExtent * margin / Math.Tan(fovRadians / 2) + depthExtent * .15) : Math.Max(minimumDistance, projectedExtent * margin); var distance = double.IsFinite(requestedDistance) ? Math.Clamp(requestedDistance, minimumDistance, maximumDistance) : maximumDistance; return (this with { Target = target, Distance = distance }).Validate();
    }
}

public readonly record struct Graph3DViewportSize(double Width, double Height)
{
    public Graph3DViewportSize Validate() => !double.IsFinite(Width) || !double.IsFinite(Height) || Width <= 0 || Height <= 0 ? throw new ArgumentException("A 3D viewport size must be positive.") : this;
}

public readonly record struct Graph3DRay(Graph3DPoint Origin, Graph3DVector Direction)
{
    public Graph3DRay Validate() { if (!Origin.IsFinite || !Direction.IsFinite || Direction.Length <= 1e-12) throw new ArgumentException("A 3D ray is invalid."); return this; }
    public Graph3DPoint At(double distance) => Origin + Direction * distance;
}

public sealed record Graph3DRayHit(string SourceId, Graph3DPoint Point, double Distance, int TriangleIndex, long SourceRevision);
public sealed class Graph3DRayPicker
{
    public IReadOnlyList<Graph3DRayHit> Pick(Graph3DRay ray, Graph3DMesh mesh, double tolerance = 1e-10)
    {
        ray.Validate(); ArgumentNullException.ThrowIfNull(mesh); if (!double.IsFinite(tolerance) || tolerance < 0) throw new ArgumentOutOfRangeException(nameof(tolerance));
        var hits = new List<Graph3DRayHit>();
        for (var index = 0; index < mesh.Triangles.Count; index++)
        {
            var triangle = mesh.Triangles[index]; if ((uint)triangle.A >= mesh.Vertices.Count || (uint)triangle.B >= mesh.Vertices.Count || (uint)triangle.C >= mesh.Vertices.Count) continue;
            var a = mesh.Vertices[triangle.A].Position; var b = mesh.Vertices[triangle.B].Position; var c = mesh.Vertices[triangle.C].Position; if (!TryIntersect(ray, a, b, c, tolerance, out var distance)) continue;
            hits.Add(new(mesh.Vertices[triangle.A].SourceId ?? string.Empty, ray.At(distance), distance, index, mesh.SourceRevision));
        }
        return hits.OrderBy(hit => hit.Distance).ToArray();
    }

    private static bool TryIntersect(Graph3DRay ray, Graph3DPoint a, Graph3DPoint b, Graph3DPoint c, double tolerance, out double distance)
    {
        var edge1 = b - a; var edge2 = c - a; var cross = Graph3DVector.Cross(ray.Direction, edge2); var determinant = Graph3DVector.Dot(edge1, cross); if (Math.Abs(determinant) <= tolerance) { distance = 0; return false; }
        var inverse = 1 / determinant; var origin = ray.Origin - a; var u = Graph3DVector.Dot(origin, cross) * inverse; if (u < -tolerance || u > 1 + tolerance) { distance = 0; return false; }
        var q = Graph3DVector.Cross(origin, edge1); var v = Graph3DVector.Dot(ray.Direction, q) * inverse; if (v < -tolerance || u + v > 1 + tolerance) { distance = 0; return false; }
        distance = Graph3DVector.Dot(edge2, q) * inverse; return distance >= -tolerance;
    }
}

public sealed class Graph3DProjection
{
    private readonly Matrix4x4 _viewProjection;
    private readonly Matrix4x4 _inverse;
    public Graph3DProjection(Graph3DCamera camera, Graph3DViewportSize size)
    {
        Camera = camera.Validate(); Size = size.Validate();
        var forward = Forward(Camera);
        var position = Camera.Target - forward * Camera.Distance;
        // The up direction is the world z axis with its component along the view removed, written out so that it stays exact when the camera looks straight down or up
        // (a fixed z up vector is parallel to the view there, and the view matrix degenerates).
        var up = new Vector3((float)(-Math.Sin(Camera.Pitch) * Math.Sin(Camera.Yaw)), (float)(-Math.Sin(Camera.Pitch) * Math.Cos(Camera.Yaw)), (float)Math.Cos(Camera.Pitch));
        var view = Matrix4x4.CreateLookAt(ToNumerics(position), ToNumerics(Camera.Target), up);
        var aspect = Size.Width / Size.Height;
        var projection = Camera.Projection == Graph3DProjectionKind.Perspective
            ? Matrix4x4.CreatePerspectiveFieldOfView((float)(Camera.FieldOfViewDegrees * Math.PI / 180), (float)aspect, (float)Camera.NearPlane, (float)Camera.FarPlane)
            : Matrix4x4.CreateOrthographic((float)(Camera.Distance * aspect), (float)Camera.Distance, (float)Camera.NearPlane, (float)Camera.FarPlane);
        _viewProjection = view * projection;
        if (!Matrix4x4.Invert(_viewProjection, out _inverse)) throw new InvalidOperationException("The 3D projection matrix is not invertible.");
    }
    public Graph3DCamera Camera { get; }
    public Graph3DViewportSize Size { get; }
    public (double X, double Y, double Depth, bool IsVisible) ToScreen(Graph3DPoint point)
    {
        if (!point.IsFinite) throw new ArgumentException("The 3D point must be finite.", nameof(point));
        var clip = Vector4.Transform(ToNumerics(point), _viewProjection);
        if (Math.Abs(clip.W) <= 1e-7) return (double.NaN, double.NaN, double.NaN, false);
        var ndc = clip / clip.W;
        return ((ndc.X + 1) * .5 * Size.Width, (1 - ndc.Y) * .5 * Size.Height, ndc.Z, ndc.Z >= -1 && ndc.Z <= 1);
    }
    public Graph3DRay ScreenToRay(double x, double y)
    {
        if (!double.IsFinite(x) || !double.IsFinite(y)) throw new ArgumentException("Screen coordinates must be finite.");
        var near = Unproject(x, y, -1);
        var far = Unproject(x, y, 1);
        var direction = far - near;
        return new Graph3DRay(Camera.Projection == Graph3DProjectionKind.Perspective ? CameraPosition(Camera) : near, direction.Normalize()).Validate();
    }
    public Graph3DPoint FitToPoints(IEnumerable<Graph3DPoint> points)
    {
        var finite = points.Where(p => p.IsFinite).ToArray();
        if (finite.Length == 0) return Camera.Target;
        return new Graph3DPoint(finite.Average(p => p.X), finite.Average(p => p.Y), finite.Average(p => p.Z));
    }
    private Graph3DPoint Unproject(double x, double y, double z) { var ndc = new Vector4((float)(2 * x / Size.Width - 1), (float)(1 - 2 * y / Size.Height), (float)z, 1); var world = Vector4.Transform(ndc, _inverse); return new(world.X / world.W, world.Y / world.W, world.Z / world.W); }
    private static Vector3 ToNumerics(Graph3DPoint point) => new((float)point.X, (float)point.Y, (float)point.Z);
    private static Graph3DVector Forward(Graph3DCamera camera) => new Graph3DVector(Math.Cos(camera.Pitch) * Math.Sin(camera.Yaw), Math.Cos(camera.Pitch) * Math.Cos(camera.Yaw), Math.Sin(camera.Pitch)).Normalize();
    private static Graph3DPoint CameraPosition(Graph3DCamera camera) => camera.Target + Forward(camera) * -camera.Distance;
}

public sealed class Graph3DExpressionEvaluator
{
    private readonly IMathApplicationService _application;
    public Graph3DExpressionEvaluator(IMathApplicationService application) => _application = application ?? throw new ArgumentNullException(nameof(application));
    public (double? Value, GraphDiagnostic? Diagnostic) Evaluate(string source, IReadOnlyDictionary<string, double> variables, EvaluationContext context, SymbolTable? symbols = null)
    {
        if (string.IsNullOrWhiteSpace(source)) return (null, new(GraphDiagnosticKind.EvaluationFailure, "graph3d.empty-expression", "The 3D expression is empty."));
        if (symbols is null && Graph3DFastEvaluator.TryEvaluate(source, variables, context) is { } fast) return (fast, null);
        var parsed = _application.Evaluate(source, context.Validate(), symbols);
        if (!parsed.Parse.IsSuccess || parsed.Parse.Expression is null) return (null, new(GraphDiagnosticKind.EvaluationFailure, "graph3d.parse-failed", parsed.Parse.Diagnostic ?? "The 3D expression could not be parsed."));
        var substitutions = variables.Select(pair => new KeyValuePair<string, ExpressionNode>(pair.Key, new NumericValueExpression(NumericValue.Approximate(pair.Value)))).ToArray();
        var substituted = SubstitutionService.Apply(parsed.Parse.Expression, substitutions, SubstitutionMode.Simultaneous);
        if (!substituted.IsSuccess || substituted.Expression is null) return (null, new(GraphDiagnosticKind.EvaluationFailure, "graph3d.substitution-failed", substituted.Diagnostic ?? "The 3D expression could not be evaluated."));
        var result = _application.Evaluate(ExpressionSourceSerializer.Serialize(substituted.Expression), context.Validate(), symbols);
        if (result.Evaluation?.IsSuccess != true || result.Evaluation.Value!.Kind == NumericKind.Complex) return (null, new(GraphDiagnosticKind.EvaluationFailure, "graph3d.evaluation-failed", result.Evaluation?.Diagnostic ?? "The 3D expression is not real at this point."));
        var value = result.Evaluation.Value.ToDouble();
        return double.IsFinite(value) ? (value, null) : (null, new(GraphDiagnosticKind.EvaluationFailure, "graph3d.non-finite", "The 3D expression produced a non-finite value."));
    }
}

public enum Graph3DEvaluationClass { VeryLow, Low, Moderate, High, VeryHigh, Extreme, HpcClass }

public sealed record Graph3DWorkloadEstimate(
    long EstimatedCells,
    long MaximumCells,
    bool Converged,
    long EstimatedGeometryMemoryBytes,
    long EstimatedPeakMemoryBytes,
    Graph3DEvaluationClass EvaluationClass,
    long RecommendedRamBytes,
    string RecommendedRamLabel,
    bool Extrapolated = false)
{
    /// <summary>The cell count as the page shows it: exact when the probe was the whole run, "about" when projected from the probe's growth,
    /// and "up to" the budget when the projection reaches it.</summary>
    public string CellsLabel => Converged ? $"{EstimatedCells:N0}" : Extrapolated ? $"about {EstimatedCells:N0}" : $"up to {EstimatedCells:N0}";
}

// Runs a small, cheap probe sample of the requested surface/domain to project how
// much of the caller's detail budget the adaptive quadtree will actually spend,
// rather than assuming every request consumes its full ceiling. Estimated <= Maximum,
// always; when the probe itself cannot resolve the surface, we report the ceiling as
// an honest "up to" figure instead of fabricating false precision.
public sealed class Graph3DWorkloadEstimator
{
    // Approximate managed footprint per structure, reasoned from the actual field
    // layout of Graph3DMeshVertex et al. (object header + inline value fields +
    // reference-sized slots on a 64-bit CLR) rather than an arbitrary constant.
    // Graph3DMeshVertex is a reference type, so Unsafe.SizeOf<T>() would only report
    // a pointer's width for it and cannot be used directly here.
    private const long VertexObjectBytes = 96; // 16 header + 24 Position + 3x16 Nullable<double> + 8 SourceId ref
    private const long TriangleIndexBytes = 12; // (int,int,int) stored inline in the List<T> backing array
    private const long PatchOverheadBytes = 56; // per-cell wrapper array reusing the same vertex refs + list slot
    private const long TransientSampleBytes = 80; // sample dictionary entry, live only during generation
    private const long TransientQueueEntryBytes = 40; // quadtree refinement-queue entry, live only during generation
    private const double PeakSafetyFactor = 1.25; // GC/list-growth headroom
    private const double RecommendedRamUtilizationTarget = 0.35; // keep the engine from monopolizing memory
    private const int SampleWidth = 2_048; // cells tested per depth once a depth outgrows an exhaustive walk
    private static readonly long[] RamTierBytes = new long[] { 8, 16, 32, 64, 128, 256, 512, 1024, 2048 }.Select(gib => gib * 1024L * 1024L * 1024L).ToArray();
    private static readonly string[] RamTierLabels = ["8 GB", "16 GB", "32 GB", "64 GB", "128 GB", "256 GB", "512 GB", "1 TB", "2 TB"];

    public Graph3DWorkloadEstimate Estimate(Graph3DExplicitSurface surface, Graph3DDetailProfile requested, Graph3DGeometrySampler sampler, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(surface); requested = requested.Validate(); ArgumentNullException.ThrowIfNull(sampler);
        long estimatedCells; bool converged; var extrapolated = false;
        try
        {
            var (cells, exact) = sampler.EstimateVisitedCells(surface, requested, SampleWidth, cancellationToken);
            estimatedCells = cells; converged = exact; extrapolated = !exact && cells < requested.MaximumSurfaceCells;
        }
        catch (Exception error) when (error is not OperationCanceledException)
        {
            estimatedCells = requested.MaximumSurfaceCells;
            converged = false;
        }
        var geometryBytes = estimatedCells * (4 * VertexObjectBytes + 2 * TriangleIndexBytes + PatchOverheadBytes);
        var peakBytes = (long)((geometryBytes + estimatedCells * (TransientSampleBytes + TransientQueueEntryBytes)) * PeakSafetyFactor);
        var evaluationClass = ClassifyEvaluation(estimatedCells);
        var (recommendedRamBytes, recommendedRamLabel) = RecommendRam(peakBytes);
        return new Graph3DWorkloadEstimate(estimatedCells, requested.MaximumSurfaceCells, converged, geometryBytes, peakBytes, evaluationClass, recommendedRamBytes, recommendedRamLabel, extrapolated);
    }

    // The largest surface-cell ceiling whose estimated peak memory stays within the given
    // share of the memory that is free right now. Uses the same per-structure sizes as
    // Estimate so a hardware ceiling and a workload estimate can never disagree.
    public static long MaximumCellsWithinMemory(long availableMemoryBytes, double memoryShare = RecommendedRamUtilizationTarget)
    {
        if (availableMemoryBytes <= 0 || !double.IsFinite(memoryShare) || memoryShare <= 0) return 0;
        const double bytesPerCell = (4 * VertexObjectBytes + 2 * TriangleIndexBytes + PatchOverheadBytes + TransientSampleBytes + TransientQueueEntryBytes) * PeakSafetyFactor;
        return (long)Math.Floor(availableMemoryBytes * Math.Min(memoryShare, 1d) / bytesPerCell);
    }

    private static Graph3DEvaluationClass ClassifyEvaluation(long estimatedCells) => estimatedCells switch
    {
        < 10_000 => Graph3DEvaluationClass.VeryLow,
        < 50_000 => Graph3DEvaluationClass.Low,
        < 250_000 => Graph3DEvaluationClass.Moderate,
        < 1_000_000 => Graph3DEvaluationClass.High,
        < 10_000_000 => Graph3DEvaluationClass.VeryHigh,
        < 50_000_000 => Graph3DEvaluationClass.Extreme,
        _ => Graph3DEvaluationClass.HpcClass
    };

    private static (long Bytes, string Label) RecommendRam(long peakBytes)
    {
        var target = peakBytes / RecommendedRamUtilizationTarget;
        for (var index = 0; index < RamTierBytes.Length; index++) if (RamTierBytes[index] >= target) return (RamTierBytes[index], RamTierLabels[index]);
        return (RamTierBytes[^1], RamTierLabels[^1] + "+");
    }
}

// A point-in-time hardware snapshot. AvailablePhysicalMemoryBytes is deliberately
// separate from TotalPhysicalMemoryBytes: risk must be judged against what is free
// right now, not what is installed — a 64 GB machine with 58 GB already in use is not
// an idle 64 GB workstation.
public sealed record Graph3DHardwareSnapshot(long TotalPhysicalMemoryBytes, long AvailablePhysicalMemoryBytes, int LogicalProcessors)
{
    public Graph3DHardwareSnapshot Validate()
    {
        if (TotalPhysicalMemoryBytes <= 0 || AvailablePhysicalMemoryBytes < 0 || AvailablePhysicalMemoryBytes > TotalPhysicalMemoryBytes || LogicalProcessors <= 0)
            throw new ArgumentException("The hardware snapshot must describe a physically consistent machine.");
        return this;
    }
}

public enum Graph3DResourceVerdict { NoConcern, Moderate, High, Severe, Critical }

public sealed record Graph3DRiskAssessment(Graph3DResourceVerdict Verdict, double PeakMemoryUtilization, bool RequiresConfirmation, string Headline, string Detail);

// Pure, hardware-injectable risk logic: takes a workload estimate and a hardware
// snapshot and returns a verdict. Deliberately has no knowledge of which preset name
// (e.g. "Research") produced the estimate — the verdict comes from workload vs. actual
// machine, never from the label the user picked.
public sealed class Graph3DRiskAssessor
{
    public Graph3DRiskAssessment Assess(Graph3DWorkloadEstimate estimate, Graph3DHardwareSnapshot hardware)
    {
        ArgumentNullException.ThrowIfNull(estimate); hardware = hardware.Validate();
        var utilization = hardware.AvailablePhysicalMemoryBytes <= 0 ? 1d : (double)estimate.EstimatedPeakMemoryBytes / hardware.AvailablePhysicalMemoryBytes;
        var verdict = utilization switch
        {
            < 0.20 => Graph3DResourceVerdict.NoConcern,
            < 0.35 => Graph3DResourceVerdict.Moderate,
            < 0.50 => Graph3DResourceVerdict.High,
            < 0.70 => Graph3DResourceVerdict.Severe,
            _ => Graph3DResourceVerdict.Critical
        };
        // A CPU-bound refinement pass on a handful of cores takes proportionally
        // longer than the same workload on a many-core workstation; escalate one step
        // when the machine is thin on cores and the workload is already substantial,
        // so an 8-thread laptop and a 192-thread server are not judged identically.
        if (hardware.LogicalProcessors <= 4 && estimate.EvaluationClass >= Graph3DEvaluationClass.High && verdict < Graph3DResourceVerdict.Critical)
            verdict = (Graph3DResourceVerdict)((int)verdict + 1);
        var requiresConfirmation = verdict >= Graph3DResourceVerdict.High;
        var headline = verdict switch
        {
            Graph3DResourceVerdict.NoConcern => "No resource concern detected.",
            Graph3DResourceVerdict.Moderate => "Moderate resource demand detected.",
            Graph3DResourceVerdict.High => "High resource demand detected.",
            Graph3DResourceVerdict.Severe => "Severe resource demand detected.",
            _ => "This workload may exhaust available system resources."
        };
        var detail = verdict switch
        {
            Graph3DResourceVerdict.NoConcern => "The detected system resources substantially exceed the estimated requirements.",
            Graph3DResourceVerdict.Moderate => "This is a computationally expensive operation; the detected system resources should comfortably absorb it.",
            _ => "This operation may consume substantial CPU and memory resources and may temporarily make the application or the operating system unresponsive."
        };
        return new(verdict, utilization, requiresConfirmation, headline, detail);
    }
}

// A render pass over millions of triangles is a synchronous WPF DrawingContext call on
// the UI thread — unlike sampling, it cannot be backgrounded. Rather than let a large
// Research/Custom mesh make the window "Not Responding" on every repaint, the renderer
// draws a coarser copy of the surface bounded by a fixed budget. That copy is for the
// viewport only: probing, analysis and export keep reading the full mesh.
public static class Graph3DRenderBudget
{
    /// <summary>
    /// A copy of <paramref name="mesh"/> with at most <paramref name="budget"/> triangles that still covers the same surface
    /// without gaps, or the mesh itself when it is already within the budget.
    /// </summary>
    /// <remarks>
    /// <para>
    /// The samplers refine some cells further than their neighbours, so a coarse cell's edge meets two or more finer edges and
    /// the finer side has a vertex partway along the coarse edge. Simplifying such a mesh vertex by vertex moves that vertex off
    /// the coarse edge and opens a sliver between the two sides. So where the mesh is laid out over a plane of two parameters, the
    /// copy is not taken from its vertices at all: a regular grid is laid over that plane, each grid node takes the point of the
    /// full mesh's own surface above it, interpolated within the triangle that contains it, and neighbouring grid cells share
    /// their corners. The copy is then one gap-free surface by construction. A grid cell with a corner over no triangle, where
    /// the function is undefined, is left out, so no region the original leaves empty is bridged.
    /// </para>
    /// <para>
    /// A parametric surface carries each vertex's parameters, and is laid out over those; a mesh without them, as an explicit
    /// surface z = f(x, y) comes, is tried over x and y. A mesh that does not lie over its plane once, because it folds over it
    /// or stands upright on it as a closed level set does, is simplified by <see cref="Cluster"/> instead, which keeps it
    /// connected but carries over any crack its sampler left between cells of different size.
    /// </para>
    /// <para>
    /// Triangles with an undefined corner are left out of both, as the viewport could not draw them anyway.
    /// </para>
    /// </remarks>
    public static Graph3DMesh SimplifyForDisplay(Graph3DMesh mesh, int budget)
    {
        ArgumentNullException.ThrowIfNull(mesh);
        if (budget <= 0 || mesh.Triangles.Count <= budget) return mesh;

        var vertices = mesh.Vertices;
        var usable = new List<(int A, int B, int C)>(mesh.Triangles.Count);
        var min = new[] { double.PositiveInfinity, double.PositiveInfinity, double.PositiveInfinity };
        var max = new[] { double.NegativeInfinity, double.NegativeInfinity, double.NegativeInfinity };
        var area = 0d;
        void Include(Graph3DPoint point)
        {
            min[0] = Math.Min(min[0], point.X); min[1] = Math.Min(min[1], point.Y); min[2] = Math.Min(min[2], point.Z);
            max[0] = Math.Max(max[0], point.X); max[1] = Math.Max(max[1], point.Y); max[2] = Math.Max(max[2], point.Z);
        }
        foreach (var triangle in mesh.Triangles)
        {
            if ((uint)triangle.A >= (uint)vertices.Count || (uint)triangle.B >= (uint)vertices.Count || (uint)triangle.C >= (uint)vertices.Count) continue;
            var a = vertices[triangle.A].Position; var b = vertices[triangle.B].Position; var c = vertices[triangle.C].Position;
            if (!a.IsFinite || !b.IsFinite || !c.IsFinite) continue;
            usable.Add(triangle);
            Include(a); Include(b); Include(c);
            area += Graph3DVector.Cross(b - a, c - a).Length / 2;
        }
        // The viewport skips a triangle with an undefined corner anyway, so a mesh that is over budget only by those is drawn whole.
        if (usable.Count <= budget) return mesh;

        var withParameters = 0;
        foreach (var vertex in vertices) if (vertex.U is { } u && vertex.V is { } v && double.IsFinite(u) && double.IsFinite(v)) withParameters++;
        if ((withParameters == vertices.Count || withParameters == 0) && Resample(mesh, usable, budget, withParameters > 0) is { } resampled) return resampled;

        // A surface sampled about one vertex per cell triangulates into about two triangles per cell, so a cell of side h leaves
        // about 2·area/h² triangles. Aim a little under the budget and correct from the count each lattice actually gives.
        var extent = Math.Max(max[0] - min[0], Math.Max(max[1] - min[1], max[2] - min[2]));
        // Every corner at one point: nothing has any area to draw.
        if (!(extent > 0)) return new(vertices, [], [], mesh.Diagnostics, mesh.SourceRevision);
        var target = 0.9 * budget;
        var cell = area > 0 ? Math.Sqrt(2 * area / target) : extent / Math.Sqrt(target);
        cell = Math.Clamp(cell, extent * 1e-9, extent);
        Graph3DMesh? best = null;
        for (var attempt = 0; attempt < 16; attempt++)
        {
            var candidate = Cluster(mesh, usable, min, max, cell);
            var count = candidate.Triangles.Count;
            if (count <= budget)
            {
                if (best is null || count > best.Triangles.Count) best = candidate;
                if (count >= 0.75 * budget || cell <= extent * 1e-9) break;
                cell = Math.Max(extent * 1e-9, cell * Math.Max(0.7, Math.Sqrt(Math.Max(count, 1) / target)));
            }
            else
            {
                cell *= Math.Max(1.05, Math.Sqrt(count / target));
            }
        }
        // Each pass above at least grows the cell by 5% while over budget, so this is reached only if the search ran out of
        // attempts; doubling reaches one cell per axis, at most eight clusters, in a bounded number of steps.
        while (best is null)
        {
            var candidate = Cluster(mesh, usable, min, max, cell);
            if (candidate.Triangles.Count <= budget || cell >= extent * 2) best = candidate;
            cell *= 2;
        }
        if (best.Triangles.Count > budget) best = best with { Triangles = best.Triangles.Take(budget).ToArray() };
        return best;
    }

    /// <summary>
    /// The mesh's surface sampled on a regular grid over its parameter plane, (U, V) when <paramref name="byParameters"/> and
    /// (x, y) otherwise, with as many cells as the budget allows; or null when the surface does not lie over that plane once,
    /// because its triangles overlap there or some of it stands upright and covers none of it.
    /// </summary>
    private static Graph3DMesh? Resample(Graph3DMesh mesh, List<(int A, int B, int C)> triangles, int budget, bool byParameters)
    {
        var vertices = mesh.Vertices;
        (double S, double T) At(int vertex) => byParameters ? (vertices[vertex].U!.Value, vertices[vertex].V!.Value) : (vertices[vertex].Position.X, vertices[vertex].Position.Y);
        double s0 = double.PositiveInfinity, s1 = double.NegativeInfinity, t0 = double.PositiveInfinity, t1 = double.NegativeInfinity;
        foreach (var (a, b, c) in triangles)
            foreach (var vertex in (ReadOnlySpan<int>)[a, b, c])
            {
                var (s, t) = At(vertex);
                s0 = Math.Min(s0, s); s1 = Math.Max(s1, s); t0 = Math.Min(t0, t); t1 = Math.Max(t1, t);
            }
        if (!(s1 > s0) || !(t1 > t0)) return null;

        // Triangles are binned by the part of the plane they cover, so finding the one under a grid node looks at a handful.
        var bins = (int)Math.Clamp(Math.Sqrt(triangles.Count), 1, 1024);
        int Bin(double value, double low, double high) => (int)Math.Clamp((value - low) / (high - low) * bins, 0, bins - 1);
        var binStart = new int[bins * bins + 1];
        void ForEachBin(int triangle, Action<int> visit)
        {
            var (a, b, c) = triangles[triangle];
            var (sa, ta) = At(a); var (sb, tb) = At(b); var (sc, tc) = At(c);
            var fromS = Bin(Math.Min(sa, Math.Min(sb, sc)), s0, s1); var toS = Bin(Math.Max(sa, Math.Max(sb, sc)), s0, s1);
            var fromT = Bin(Math.Min(ta, Math.Min(tb, tc)), t0, t1); var toT = Bin(Math.Max(ta, Math.Max(tb, tc)), t0, t1);
            for (var bt = fromT; bt <= toT; bt++) for (var bs = fromS; bs <= toS; bs++) visit(bt * bins + bs);
        }
        for (var triangle = 0; triangle < triangles.Count; triangle++) ForEachBin(triangle, bin => binStart[bin + 1]++);
        for (var bin = 0; bin < bins * bins; bin++) binStart[bin + 1] += binStart[bin];
        var binned = new int[binStart[^1]];
        var fill = binStart[..^1].ToArray();
        for (var triangle = 0; triangle < triangles.Count; triangle++) { var current = triangle; ForEachBin(triangle, bin => binned[fill[bin]++] = current); }

        // Cells as close to square in the plane as whole counts allow, two triangles each, within the budget.
        var cells = budget / 2;
        var columns = (int)Math.Clamp(Math.Floor(Math.Sqrt(cells * (s1 - s0) / (t1 - t0))), 1, cells);
        var rows = Math.Max(1, cells / columns);
        double NodeS(int column) => column == columns ? s1 : s0 + (s1 - s0) * column / columns;
        double NodeT(int row) => row == rows ? t1 : t0 + (t1 - t0) * row / rows;

        // A node takes the first triangle that holds it, edges included. In a plane the mesh lays out once, no node lies strictly
        // inside two triangles; a mesh where many do is folded over that plane, and resampling it would keep only one layer.
        const double OnEdge = 1e-9, Inside = 1e-7;
        var nodes = new Graph3DMeshVertex?[(columns + 1) * (rows + 1)];
        var folded = 0;
        for (var row = 0; row <= rows; row++)
            for (var column = 0; column <= columns; column++)
            {
                var (s, t) = (NodeS(column), NodeT(row));
                var bin = Bin(t, t0, t1) * bins + Bin(s, s0, s1);
                var strictlyInside = 0;
                for (var entry = binStart[bin]; entry < binStart[bin + 1]; entry++)
                {
                    var (a, b, c) = triangles[binned[entry]];
                    var (sa, ta) = At(a); var (sb, tb) = At(b); var (sc, tc) = At(c);
                    var determinant = (sb - sa) * (tc - ta) - (sc - sa) * (tb - ta);
                    if (Math.Abs(determinant) <= 1e-300 || !double.IsFinite(determinant)) continue;
                    var wb = ((s - sa) * (tc - ta) - (sc - sa) * (t - ta)) / determinant;
                    var wc = ((sb - sa) * (t - ta) - (s - sa) * (tb - ta)) / determinant;
                    var wa = 1 - wb - wc;
                    if (wa < -OnEdge || wb < -OnEdge || wc < -OnEdge) continue;
                    if (wa > Inside && wb > Inside && wc > Inside) strictlyInside++;
                    if (nodes[row * (columns + 1) + column] is not null) continue;
                    var pa = vertices[a].Position; var pb = vertices[b].Position; var pc = vertices[c].Position;
                    var point = new Graph3DPoint(wa * pa.X + wb * pb.X + wc * pc.X, wa * pa.Y + wb * pb.Y + wc * pc.Y, wa * pa.Z + wb * pb.Z + wc * pc.Z);
                    // An explicit surface's node sits exactly over its grid point rather than wherever rounding puts the blend.
                    if (!byParameters) point = point with { X = s, Y = t };
                    nodes[row * (columns + 1) + column] = byParameters ? new Graph3DMeshVertex(point, U: s, V: t, SourceId: vertices[a].SourceId) : new Graph3DMeshVertex(point, SourceId: vertices[a].SourceId);
                }
                if (strictlyInside > 1) folded++;
            }
        if (folded > nodes.Length / 1000) return null;

        var index = new int[nodes.Length];
        Array.Fill(index, -1);
        var displayVertices = new List<Graph3DMeshVertex>();
        int Index(int node)
        {
            if (index[node] < 0) { index[node] = displayVertices.Count; displayVertices.Add(nodes[node]!); }
            return index[node];
        }
        var displayTriangles = new List<(int A, int B, int C)>(2 * columns * rows);
        for (var row = 0; row < rows; row++)
            for (var column = 0; column < columns; column++)
            {
                var a = row * (columns + 1) + column; var b = a + 1; var c = a + columns + 1; var d = c + 1;
                if (nodes[a] is null || nodes[b] is null || nodes[c] is null || nodes[d] is null) continue;
                // Split as the samplers split their cells.
                displayTriangles.Add((Index(a), Index(b), Index(c)));
                displayTriangles.Add((Index(b), Index(d), Index(c)));
            }

        // Part of a surface standing upright over the plane, as a level set's walls can, covers no area of it and so gets no
        // nodes, without lying over the rest. The copy then lacks that part's area, which the full mesh's own area shows; a
        // copy only missing thin strips along the edges of undefined regions keeps nearly all of it.
        double Area(IReadOnlyList<Graph3DMeshVertex> points, List<(int A, int B, int C)> faces)
        {
            var total = 0d;
            foreach (var (a, b, c) in faces)
            {
                var piece = Graph3DVector.Cross(points[b].Position - points[a].Position, points[c].Position - points[a].Position).Length / 2;
                if (double.IsFinite(piece)) total += piece;
            }
            return total;
        }
        if (!(Area(displayVertices, displayTriangles) >= 0.9 * Area(vertices, triangles))) return null;
        return new(displayVertices, displayTriangles, [], mesh.Diagnostics, mesh.SourceRevision);
    }

    /// <summary>
    /// The fallback for a mesh with no parameter plane. Vertices are clustered on a lattice of near-cubic cells laid over the
    /// mesh's bounds, with lattice nodes on both ends of every axis; each cluster is represented by the sampled vertex nearest
    /// its node, every triangle is re-pointed at its corners' representatives, and triangles that collapse or repeat are
    /// dropped. Triangles that met along an edge still meet along that edge's image, and vertices that only coincide in
    /// position are joined, so the copy is at least as connected as the original. No point moves farther than one cell
    /// diagonal, and since only existing triangles are re-pointed, nothing is drawn farther than that from the original.
    /// </summary>
    private static Graph3DMesh Cluster(Graph3DMesh mesh, List<(int A, int B, int C)> triangles, double[] min, double[] max, double cell)
    {
        var vertices = mesh.Vertices;
        // Each axis gets a whole number of steps, so nodes fall on both of its ends and the outline of the domain is kept.
        var counts = new int[3]; var steps = new double[3];
        for (var axis = 0; axis < 3; axis++)
        {
            var span = max[axis] - min[axis];
            counts[axis] = span > 0 ? (int)Math.Clamp(Math.Round(span / cell), 1, 1 << 20) : 0;
            steps[axis] = counts[axis] > 0 ? span / counts[axis] : 0;
        }
        int Node(double value, int axis) => steps[axis] > 0 ? (int)Math.Clamp(Math.Round((value - min[axis]) / steps[axis], MidpointRounding.AwayFromZero), 0, counts[axis]) : 0;

        var clusterOf = new int[vertices.Count];
        Array.Fill(clusterOf, -1);
        var clusterByNode = new Dictionary<long, int>();
        var representative = new List<int>();
        var representativeDistance = new List<double>();
        int ClusterOf(int vertex)
        {
            if (clusterOf[vertex] >= 0) return clusterOf[vertex];
            var point = vertices[vertex].Position;
            var x = Node(point.X, 0); var y = Node(point.Y, 1); var z = Node(point.Z, 2);
            var key = ((long)x * (counts[1] + 1) + y) * (counts[2] + 1) + z;
            var dx = point.X - (min[0] + x * steps[0]); var dy = point.Y - (min[1] + y * steps[1]); var dz = point.Z - (min[2] + z * steps[2]);
            var distance = dx * dx + dy * dy + dz * dz;
            if (!clusterByNode.TryGetValue(key, out var cluster))
            {
                cluster = representative.Count;
                clusterByNode.Add(key, cluster);
                representative.Add(vertex);
                representativeDistance.Add(distance);
            }
            else if (distance < representativeDistance[cluster])
            {
                representative[cluster] = vertex;
                representativeDistance[cluster] = distance;
            }
            return clusterOf[vertex] = cluster;
        }

        foreach (var (a, b, c) in triangles) { ClusterOf(a); ClusterOf(b); ClusterOf(c); }

        var seen = new HashSet<(int, int, int)>();
        var kept = new List<(int A, int B, int C)>();
        foreach (var (a, b, c) in triangles)
        {
            var ca = clusterOf[a]; var cb = clusterOf[b]; var cc = clusterOf[c];
            if (ca == cb || cb == cc || ca == cc) continue;
            // A triangle and its mirror image cover the same ground; drawing both would paint a translucent surface twice.
            var low = Math.Min(ca, Math.Min(cb, cc)); var high = Math.Max(ca, Math.Max(cb, cc)); var middle = ca + cb + cc - low - high;
            if (seen.Add((low, middle, high))) kept.Add((ca, cb, cc));
        }

        // Only clusters a kept triangle uses become vertices, numbered in the order they are first used.
        var index = new int[representative.Count];
        Array.Fill(index, -1);
        var displayVertices = new List<Graph3DMeshVertex>();
        int Index(int cluster)
        {
            if (index[cluster] < 0) { index[cluster] = displayVertices.Count; displayVertices.Add(vertices[representative[cluster]]); }
            return index[cluster];
        }
        var displayTriangles = new (int A, int B, int C)[kept.Count];
        for (var position = 0; position < kept.Count; position++) displayTriangles[position] = (Index(kept[position].A), Index(kept[position].B), Index(kept[position].C));
        return new(displayVertices, displayTriangles, [], mesh.Diagnostics, mesh.SourceRevision);
    }
}

public sealed record Graph3DSampleProgress(long CellsVisited, long ElapsedMilliseconds);
