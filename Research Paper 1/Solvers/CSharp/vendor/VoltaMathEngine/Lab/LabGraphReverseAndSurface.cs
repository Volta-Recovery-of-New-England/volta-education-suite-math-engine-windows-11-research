using System.Globalization;
using VoltaMathEngine.Application;
using VoltaMathEngine.Graphing;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Lab;

/// <summary>
/// One candidate expression for selected points. Closeness is stated as the engine's own difference at each point,
/// and a candidate that passes through the points only because it has as many parameters as points says so.
/// </summary>
public sealed record LabCandidateFit(string Source, int ParameterCount, double LargestDifference, IReadOnlyList<double> Differences, bool PassesByConstruction);

public sealed record LabReverseParseOutcome(IReadOnlyList<LabCandidateFit> Candidates, int Discarded, LabMessage? Refusal);

/// <summary>
/// Proposes expressions for points on a graph. Candidates are proposals only: each one is evaluated by the engine at
/// every selected point, and a candidate that does not fit is discarded. Nothing is chosen for the person.
/// </summary>
public sealed class LabReverseParser
{
    private const int MaximumDegree = 3;
    private readonly ApplicationGraphExpressionService _graph;

    public LabReverseParser(IMathApplicationService? application = null) => _graph = new(application ?? new MathApplicationService());

    public LabReverseParseOutcome Propose(IReadOnlyList<GraphCoordinate> selected, double relativeTolerance = 1e-6)
    {
        ArgumentNullException.ThrowIfNull(selected);
        var points = selected.Where(point => point.IsFinite).DistinctBy(point => point.X).ToArray();
        if (points.Length < 2) return new([], 0, LabMessages.ReverseNeedsPoints);
        if (!double.IsFinite(relativeTolerance) || relativeTolerance < 0) relativeTolerance = 1e-6;
        var scale = Math.Max(1, points.Max(point => Math.Abs(point.Y)));
        var kept = new List<LabCandidateFit>();
        var discarded = 0;
        for (var degree = 0; degree <= Math.Min(MaximumDegree, points.Length - 1); degree++)
        {
            var coefficients = Fit(points, degree);
            if (coefficients is null) { discarded++; continue; }
            var source = Format(coefficients);
            var differences = Check(source, points);
            if (differences is null || differences.Max() > relativeTolerance * scale) { discarded++; continue; }
            if (kept.Any(existing => existing.Source == source)) continue;
            kept.Add(new(source, degree + 1, differences.Max(), differences, degree + 1 == points.Length));
        }
        return new(kept, discarded, kept.Count == 0 ? LabMessages.ReverseNoCandidates : null);
    }

    /// <summary>The engine's difference from each selected output, or null if the engine cannot evaluate the candidate there.</summary>
    private double[]? Check(string source, GraphCoordinate[] points)
    {
        var prepared = _graph.Prepare(source, "x", new EvaluationContext(EvaluationIntent.Approximate));
        if (!prepared.IsSuccess) return null;
        var differences = new double[points.Length];
        for (var i = 0; i < points.Length; i++)
        {
            var sample = _graph.Evaluate(prepared, points[i].X);
            if (sample.Coordinate is not { } coordinate || !coordinate.IsFinite) return null;
            differences[i] = Math.Abs(coordinate.Y - points[i].Y);
        }
        return differences;
    }

    private static double[]? Fit(GraphCoordinate[] points, int degree)
    {
        var size = degree + 1;
        var matrix = new double[size, size + 1];
        foreach (var point in points)
            for (var row = 0; row < size; row++)
            {
                for (var column = 0; column < size; column++) matrix[row, column] += Math.Pow(point.X, row + column);
                matrix[row, size] += Math.Pow(point.X, row) * point.Y;
            }
        for (var pivot = 0; pivot < size; pivot++)
        {
            var best = pivot;
            for (var row = pivot + 1; row < size; row++) if (Math.Abs(matrix[row, pivot]) > Math.Abs(matrix[best, pivot])) best = row;
            if (Math.Abs(matrix[best, pivot]) < 1e-12) return null;
            if (best != pivot) for (var column = 0; column <= size; column++) (matrix[pivot, column], matrix[best, column]) = (matrix[best, column], matrix[pivot, column]);
            for (var row = 0; row < size; row++)
            {
                if (row == pivot) continue;
                var factor = matrix[row, pivot] / matrix[pivot, pivot];
                for (var column = pivot; column <= size; column++) matrix[row, column] -= factor * matrix[pivot, column];
            }
        }
        var result = new double[size];
        for (var i = 0; i < size; i++) result[i] = matrix[i, size] / matrix[i, i];
        return result.All(double.IsFinite) ? result : null;
    }

    private static string Format(double[] coefficients)
    {
        var terms = new List<string>();
        for (var power = coefficients.Length - 1; power >= 0; power--)
        {
            var value = Clean(coefficients[power]);
            if (value == 0 && coefficients.Length > 1) continue;
            var magnitude = Math.Abs(value).ToString("G6", CultureInfo.InvariantCulture);
            var body = power == 0 ? magnitude : (Math.Abs(value) == 1 ? "" : magnitude + "*") + (power == 1 ? "x" : $"x^{power}");
            terms.Add((terms.Count == 0 ? (value < 0 ? "-" : "") : value < 0 ? " - " : " + ") + body);
        }
        return terms.Count == 0 ? "0" : string.Concat(terms);
    }

    private static double Clean(double value)
    {
        var rounded = Math.Round(value);
        return Math.Abs(value - rounded) < 1e-9 * Math.Max(1, Math.Abs(value)) ? rounded : double.Parse(value.ToString("G6", CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);
    }
}

public enum LabSurfaceStyle { Shaded, Wireframe }

/// <summary>Camera for a 3D view. Rotating, zooming and panning change only how the surface is seen.</summary>
public sealed record LabSurfaceCamera(double YawDegrees, double PitchDegrees, double Zoom, double PanX, double PanY)
{
    public static LabSurfaceCamera Default { get; } = new(35, 25, 1, 0, 0);
    public const double MinimumZoom = 0.1;
    public const double MaximumZoom = 50;

    public LabSurfaceCamera Rotate(double yawDelta, double pitchDelta) =>
        this with { YawDegrees = ((YawDegrees + yawDelta) % 360 + 360) % 360, PitchDegrees = Math.Clamp(PitchDegrees + pitchDelta, -89, 89) };

    public LabSurfaceCamera ZoomBy(double factor) =>
        !double.IsFinite(factor) || factor <= 0 ? this : this with { Zoom = Math.Clamp(Zoom * factor, MinimumZoom, MaximumZoom) };

    public LabSurfaceCamera Pan(double deltaX, double deltaY) => this with { PanX = PanX + deltaX, PanY = PanY + deltaY };
}

/// <summary>A sampled surface. Triangles that touch an undefined sample are removed, so undefined regions show as gaps.</summary>
public sealed record LabSurface(
    string Expression,
    Graph3DRectangularDomain Domain,
    IReadOnlyList<Graph3DMeshVertex> Vertices,
    IReadOnlyList<(int A, int B, int C)> DrawableTriangles,
    int OmittedTriangles,
    IReadOnlyList<GraphDiagnostic> Diagnostics,
    bool Succeeded);

public sealed class LabSurfacePlotter
{
    private readonly Graph3DGeometrySampler _sampler;

    public LabSurfacePlotter(IMathApplicationService? application = null) => _sampler = new(application ?? new MathApplicationService());

    /// <summary>Samples z = f(x, y) with the engine's adaptive sampler. Progress is reported as the engine visits cells.</summary>
    public LabSurface Plot(string source, double xMinimum, double xMaximum, double yMinimum, double yMaximum, Graph3DDetailProfile? profile = null, IProgress<Graph3DSampleProgress>? progress = null, CancellationToken cancellationToken = default)
    {
        var domain = new Graph3DRectangularDomain(Graph3DDomainInterval.FromDoubles(xMinimum, xMaximum), Graph3DDomainInterval.FromDoubles(yMinimum, yMaximum));
        var result = _sampler.SampleExplicit(new Graph3DExplicitSurface("lab-surface", source, domain), profile, progress, cancellationToken);
        if (result.Geometry is not { } mesh) return new(source, domain, [], [], 0, result.Diagnostics, false);
        var drawable = mesh.Triangles.Where(triangle => IsDefined(mesh, triangle.A) && IsDefined(mesh, triangle.B) && IsDefined(mesh, triangle.C)).ToArray();
        return new(source, domain, mesh.Vertices, drawable, mesh.Triangles.Count - drawable.Length, result.Diagnostics, result.IsSuccess);
    }

    private static bool IsDefined(Graph3DMesh mesh, int index) => index >= 0 && index < mesh.Vertices.Count && mesh.Vertices[index].IsFinite;
}
