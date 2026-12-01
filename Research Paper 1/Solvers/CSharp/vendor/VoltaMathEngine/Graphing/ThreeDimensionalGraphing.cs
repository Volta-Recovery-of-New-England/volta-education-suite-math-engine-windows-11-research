using System.Collections.ObjectModel;
using System.Numerics;
using System.Text.Json;
using System.Text.Json.Serialization;
using VoltaMathEngine.Application;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Parsing;
using VoltaMathEngine.Symbolics;
namespace VoltaMathEngine.Graphing;

public readonly record struct Graph3DPoint(double X, double Y, double Z)
{
    public bool IsFinite => double.IsFinite(X) && double.IsFinite(Y) && double.IsFinite(Z);
    public static Graph3DPoint operator +(Graph3DPoint left, Graph3DVector right) => new(left.X + right.X, left.Y + right.Y, left.Z + right.Z);
    public static Graph3DPoint operator -(Graph3DPoint left, Graph3DVector right) => new(left.X - right.X, left.Y - right.Y, left.Z - right.Z);
    public static Graph3DVector operator -(Graph3DPoint left, Graph3DPoint right) => new(left.X - right.X, left.Y - right.Y, left.Z - right.Z);
}

public readonly record struct Graph3DVector(double X, double Y, double Z)
{
    public bool IsFinite => double.IsFinite(X) && double.IsFinite(Y) && double.IsFinite(Z);
    public double Length => Math.Sqrt(X * X + Y * Y + Z * Z);
    public Graph3DVector Normalize(double tolerance = 1e-12) => Length <= tolerance ? throw new InvalidOperationException("A zero vector cannot be normalized.") : new(X / Length, Y / Length, Z / Length);
    public static Graph3DVector operator +(Graph3DVector left, Graph3DVector right) => new(left.X + right.X, left.Y + right.Y, left.Z + right.Z);
    public static Graph3DVector operator -(Graph3DVector left, Graph3DVector right) => new(left.X - right.X, left.Y - right.Y, left.Z - right.Z);
    public static Graph3DVector operator *(Graph3DVector value, double factor) => new(value.X * factor, value.Y * factor, value.Z * factor);
    public static double Dot(Graph3DVector left, Graph3DVector right) => left.X * right.X + left.Y * right.Y + left.Z * right.Z;
    public static Graph3DVector Cross(Graph3DVector left, Graph3DVector right) => new(left.Y * right.Z - left.Z * right.Y, left.Z * right.X - left.X * right.Z, left.X * right.Y - left.Y * right.X);
}

public enum Graph3DSceneObjectKind { Surface, Curve, Field, PointCloud, Plane, Slice, Analysis }
public enum Graph3DProjectionKind { Perspective, Orthographic }
public enum Graph3DNormalMethod { AnalyticGradient, Numerical, Undefined }
public enum Graph3DOrientationStatus { Defined, Undefined }
public enum Graph3DRenderLayerKind { Grid, Axes, Geometry, Data, Analysis, Trace, Interaction }
public enum Graph3DCoordinateSystemKind { Cartesian, Cylindrical, Spherical }

public static class Graph3DCapabilityCatalog
{
    public static IReadOnlySet<string> For(Graph3DSceneObjectKind kind) => kind switch
    {
        Graph3DSceneObjectKind.Surface => new HashSet<string>(["sample", "probe", "normal"], StringComparer.Ordinal),
        Graph3DSceneObjectKind.Curve => new HashSet<string>(["sample", "probe", "calculus-bridge"], StringComparer.Ordinal),
        Graph3DSceneObjectKind.Field => new HashSet<string>(["sample", "vector-calculus"], StringComparer.Ordinal),
        Graph3DSceneObjectKind.PointCloud => new HashSet<string>(["sample", "probe", "pick"], StringComparer.Ordinal),
        Graph3DSceneObjectKind.Plane => new HashSet<string>(["geometry", "slice"], StringComparer.Ordinal),
        Graph3DSceneObjectKind.Slice => new HashSet<string>(["sample", "probe"], StringComparer.Ordinal),
        Graph3DSceneObjectKind.Analysis => new HashSet<string>(["analyze", "persist"], StringComparer.Ordinal),
        _ => throw new ArgumentOutOfRangeException(nameof(kind))
    };
}

public sealed record Graph3DCoordinateSystemMetadata(Graph3DCoordinateSystemKind Kind, IReadOnlyList<string> Components, string? TransformProvenance = null)
{
    public Graph3DCoordinateSystemMetadata Validate()
    {
        var expected = Kind switch { Graph3DCoordinateSystemKind.Cartesian => 3, Graph3DCoordinateSystemKind.Cylindrical => 3, Graph3DCoordinateSystemKind.Spherical => 3, _ => 0 }; if (!Enum.IsDefined(Kind) || Components is null || Components.Count != expected || Components.Any(component => string.IsNullOrWhiteSpace(component)) || TransformProvenance is not null && string.IsNullOrWhiteSpace(TransformProvenance)) throw new ArgumentException("3D coordinate-system metadata must declare three named source components."); return this;
    }
    public static Graph3DCoordinateSystemMetadata Cartesian { get; } = new(Graph3DCoordinateSystemKind.Cartesian, ["x", "y", "z"], "identity");
}

public sealed record Graph3DCoordinateProbe(string SourceObjectId, Graph3DCoordinateSystemMetadata CoordinateSystem, IReadOnlyList<double> SourceCoordinates, Graph3DPoint CartesianPosition, long SourceRevision, string Provenance)
{
    public Graph3DCoordinateProbe Validate()
    {
        CoordinateSystem.Validate(); if (string.IsNullOrWhiteSpace(SourceObjectId) || SourceCoordinates is null || SourceCoordinates.Count != 3 || SourceCoordinates.Any(value => !double.IsFinite(value)) || !CartesianPosition.IsFinite || string.IsNullOrWhiteSpace(Provenance) || SourceRevision < 0) throw new ArgumentException("A 3D coordinate probe must preserve finite source and Cartesian coordinates."); return this;
    }
}

public sealed class Graph3DCoordinateProbeService
{
    public Graph3DCoordinateProbe Create(string sourceObjectId, Graph3DCoordinateSystemMetadata coordinateSystem, IReadOnlyList<double> sourceCoordinates, Func<IReadOnlyList<double>, Graph3DPoint> toCartesian, long sourceRevision = 0)
    {
        ArgumentNullException.ThrowIfNull(coordinateSystem); ArgumentNullException.ThrowIfNull(sourceCoordinates); ArgumentNullException.ThrowIfNull(toCartesian); coordinateSystem.Validate(); if (string.IsNullOrWhiteSpace(sourceObjectId) || sourceCoordinates.Count != 3 || sourceCoordinates.Any(value => !double.IsFinite(value)) || sourceRevision < 0) throw new ArgumentException("A coordinate probe requires three finite source coordinates and a valid source identity.");
        var cartesian = toCartesian(sourceCoordinates); return new Graph3DCoordinateProbe(sourceObjectId, coordinateSystem, sourceCoordinates.ToArray(), cartesian, sourceRevision, coordinateSystem.TransformProvenance ?? "external-coordinate-mapper").Validate();
    }
}

public sealed class Graph3DStringSetJsonConverter : JsonConverter<IReadOnlySet<string>?>
{
    public override IReadOnlySet<string>? Read(ref Utf8JsonReader reader, Type typeToConvert, JsonSerializerOptions options)
    {
        if (reader.TokenType == JsonTokenType.Null) return null;
        var values = JsonSerializer.Deserialize<string[]>(ref reader, options) ?? [];
        return new HashSet<string>(values, StringComparer.Ordinal);
    }
    public override void Write(Utf8JsonWriter writer, IReadOnlySet<string>? value, JsonSerializerOptions options) => JsonSerializer.Serialize(writer, value?.OrderBy(item => item, StringComparer.Ordinal).ToArray(), options);
}

public record Graph3DSceneObjectContract(
    string Id,
    Graph3DSceneObjectKind Kind,
    long Revision = 0,
    [property: JsonConverter(typeof(Graph3DStringSetJsonConverter))] IReadOnlySet<string>? Dependencies = null,
    string? SourceRevision = null,
    bool IsImplemented = false)
{
    public Graph3DCoordinateSystemMetadata CoordinateSystem { get; init; } = Graph3DCoordinateSystemMetadata.Cartesian;
    [JsonConverter(typeof(Graph3DStringSetJsonConverter))] public IReadOnlySet<string>? Capabilities { get; init; }
    public Graph3DSceneObjectContract Validate()
    {
        if (string.IsNullOrWhiteSpace(Id)) throw new ArgumentException("A 3D scene object requires an identity.", nameof(Id));
        if (!Enum.IsDefined(Kind) || Revision < 0) throw new ArgumentException("The 3D scene object contract is invalid.");
        CoordinateSystem.Validate();
        var capabilities = Capabilities ?? Graph3DCapabilityCatalog.For(Kind); if (capabilities.Any(capability => string.IsNullOrWhiteSpace(capability))) throw new ArgumentException("3D scene capabilities must be non-empty identifiers.");
        return this with { Dependencies = Dependencies ?? new HashSet<string>(StringComparer.Ordinal), Capabilities = capabilities };
    }
}

public sealed record Graph3DDetailProfile(
    int MaximumSurfaceCells = 16_384,
    int MaximumCurveSamples = 4_096,
    int MaximumSupplementalSamples = 4_096,
    int MaximumRefinementDepth = 8,
    int MaximumContourResolution = 256,
    int MaximumVectorSamples = 4_096,
    int MaximumImplicitResolution = 128,
    double ProjectedErrorPixels = 1.5,
    double CurvatureThreshold = 0.05,
    double VariationThreshold = 0.05,
    double DiscontinuityJump = 1_000,
    long? MaximumGeometryMemoryBytes = null)
{
    // Custom/HPC workloads are allowed up to 250M cells (see Graph3DDetailMode.Custom);
    // cellsVisited etc. stay within Int32 range at that ceiling, but every byte-size
    // computation derived from it (Graph3DWorkloadEstimator) must use long/double math.
    private const int MaximumSurfaceCellsLimit = 250_000_000;
    private const int MaximumCurveSamplesLimit = 1_000_000;
    private const int MaximumSupplementalSamplesLimit = 1_000_000;
    private const int MaximumRefinementDepthLimit = 32;
    private const int MaximumContourResolutionLimit = 4_096;
    private const int MaximumVectorSamplesLimit = 1_000_000;
    private const int MaximumImplicitResolutionLimit = 512;
    private const long MinimumGeometryMemoryBudgetBytes = 4_096;

    /// <summary>The profile for a cell target and refinement depth, with the curve, supplemental and vector sample limits scaled with it so that every kind of object follows the detail level, not only surfaces.</summary>
    public static Graph3DDetailProfile ForCells(int cells, int depth)
    {
        var curveSamples = (int)Math.Clamp(cells * 2L, 512, MaximumCurveSamplesLimit);
        return new Graph3DDetailProfile(
            MaximumSurfaceCells: cells,
            MaximumCurveSamples: curveSamples,
            MaximumSupplementalSamples: curveSamples,
            MaximumRefinementDepth: depth,
            MaximumVectorSamples: (int)Math.Clamp(cells * 2L, 512, 65_536));
    }
    public Graph3DDetailProfile Validate()
    {
        if (MaximumSurfaceCells is < 4 or > MaximumSurfaceCellsLimit || MaximumCurveSamples is < 2 or > MaximumCurveSamplesLimit || MaximumSupplementalSamples is < 0 or > MaximumSupplementalSamplesLimit || MaximumRefinementDepth is < 0 or > MaximumRefinementDepthLimit || MaximumContourResolution is < 2 or > MaximumContourResolutionLimit || MaximumVectorSamples is < 1 or > MaximumVectorSamplesLimit || MaximumImplicitResolution is < 2 or > MaximumImplicitResolutionLimit)
            throw new ArgumentOutOfRangeException(nameof(MaximumSurfaceCells), "3D detail limits must be positive and bounded.");
        if (!double.IsFinite(ProjectedErrorPixels) || ProjectedErrorPixels <= 0 || !double.IsFinite(CurvatureThreshold) || CurvatureThreshold < 0 || !double.IsFinite(VariationThreshold) || VariationThreshold < 0 || !double.IsFinite(DiscontinuityJump) || DiscontinuityJump <= 0)
            throw new ArgumentOutOfRangeException(nameof(ProjectedErrorPixels), "3D detail thresholds are invalid.");
        if (MaximumGeometryMemoryBytes is { } memoryBudget)
        {
            if (memoryBudget < MinimumGeometryMemoryBudgetBytes) throw new ArgumentOutOfRangeException(nameof(MaximumGeometryMemoryBytes), "The 3D geometry memory budget is below the minimum supported workload.");
            const long bytesPerWorkItem = 1_024;
            var itemBudget = (int)Math.Clamp(memoryBudget / bytesPerWorkItem, 4, MaximumSurfaceCellsLimit);
            var contourBudget = (int)Math.Clamp(Math.Sqrt(memoryBudget / (double)bytesPerWorkItem), 2, MaximumContourResolutionLimit);
            return this with
            {
                MaximumSurfaceCells = Math.Min(MaximumSurfaceCells, itemBudget),
                MaximumCurveSamples = Math.Min(MaximumCurveSamples, Math.Max(2, itemBudget)),
                MaximumSupplementalSamples = Math.Min(MaximumSupplementalSamples, itemBudget),
                MaximumContourResolution = Math.Min(MaximumContourResolution, contourBudget),
                MaximumVectorSamples = Math.Min(MaximumVectorSamples, itemBudget),
                MaximumImplicitResolution = Math.Min(MaximumImplicitResolution, Math.Max(2, (int)Math.Cbrt(itemBudget / 8d)))
            };
        }
        return this;
    }

    public Graph3DDetailProfile WithMemoryCap(long availableMemoryBytes, double capPercent)
    {
        if (availableMemoryBytes <= 0 || !double.IsFinite(capPercent) || capPercent is < 5 or > 75)
            throw new ArgumentOutOfRangeException(nameof(capPercent), "A memory cap requires available memory and a percentage from 5 through 75.");
        var budget = (long)Math.Floor(availableMemoryBytes * (capPercent / 100d));
        return (this with { MaximumGeometryMemoryBytes = budget }).Validate();
    }
}

public sealed record Graph3DMathematicalBound(string Source, double ApproximateValue, Exactness Exactness = Exactness.Approximate)
{
    public Graph3DMathematicalBound Validate()
    {
        if (string.IsNullOrWhiteSpace(Source) || !double.IsFinite(ApproximateValue)) throw new ArgumentException("A mathematical bound requires a finite value and source.");
        return this;
    }
    public static Graph3DMathematicalBound FromDouble(double value) => new(value.ToString("G17", System.Globalization.CultureInfo.InvariantCulture), value);
    public static Graph3DMathematicalBound FromExact(NumericValue value) => new(value.ToString(), value.ToDouble(), Exactness.Exact);
}

public sealed record Graph3DDomainInterval(Graph3DMathematicalBound Minimum, Graph3DMathematicalBound Maximum, bool IncludeMinimum = true, bool IncludeMaximum = true)
{
    public Graph3DDomainInterval Validate()
    {
        Minimum.Validate(); Maximum.Validate();
        if (Minimum.ApproximateValue > Maximum.ApproximateValue) throw new ArgumentException("3D domain bounds must be ordered.");
        if (Minimum.ApproximateValue == Maximum.ApproximateValue && (!IncludeMinimum || !IncludeMaximum)) throw new ArgumentException("An empty point interval is not a valid sampling domain.");
        return this;
    }
    public bool Contains(double value) => value >= Minimum.ApproximateValue && value <= Maximum.ApproximateValue && (IncludeMinimum || value != Minimum.ApproximateValue) && (IncludeMaximum || value != Maximum.ApproximateValue);
    public static Graph3DDomainInterval FromDoubles(double minimum, double maximum, bool includeMinimum = true, bool includeMaximum = true) => new Graph3DDomainInterval(Graph3DMathematicalBound.FromDouble(minimum), Graph3DMathematicalBound.FromDouble(maximum), includeMinimum, includeMaximum).Validate();
}

public sealed record Graph3DRectangularDomain(Graph3DDomainInterval X, Graph3DDomainInterval Y)
{
    public Graph3DRectangularDomain Validate() { X.Validate(); Y.Validate(); return this; }
    public bool Contains(double x, double y) => X.Contains(x) && Y.Contains(y);
}

public sealed record Graph3DBoxDomain(Graph3DDomainInterval X, Graph3DDomainInterval Y, Graph3DDomainInterval Z)
{
    public Graph3DBoxDomain Validate() { X.Validate(); Y.Validate(); Z.Validate(); return this; }
    public bool Contains(double x, double y, double z) => X.Contains(x) && Y.Contains(y) && Z.Contains(z);
}

public sealed record Graph3DImplicitSurface(
    string Id,
    string Expression,
    Graph3DBoxDomain Domain,
    Graph3DMathematicalBound Level,
    EvaluationContext? Context = null,
    IReadOnlySet<string>? Dependencies = null,
    long Revision = 0) : Graph3DSceneObjectContract(Id, Graph3DSceneObjectKind.Surface, Revision, Dependencies, IsImplemented: true)
{
    public new Graph3DImplicitSurface Validate()
    {
        base.Validate();
        if (string.IsNullOrWhiteSpace(Expression)) throw new ArgumentException("An implicit surface expression is required.", nameof(Expression));
        Domain.Validate(); Level.Validate(); Context?.Validate();
        return this;
    }
    /// <summary>
    /// The level set expression = 0. An equation L = R is taken as the level set (L) - (R) = 0: evaluated as written it is a comparison, which is 0 (false)
    /// at almost every point, so every cell would seem to lie on the surface.
    /// </summary>
    public static Graph3DImplicitSurface ZeroLevel(string id, string expression, Graph3DBoxDomain domain, EvaluationContext? context = null, IReadOnlySet<string>? dependencies = null, long revision = 0) => new(id, LevelFunction(expression), domain, Graph3DMathematicalBound.FromDouble(0), context, dependencies, revision);

    /// <summary>(L) - (R) for a single top-level equation L = R (an = inside brackets belongs to an argument); any other text is returned unchanged.</summary>
    public static string LevelFunction(string expression)
    {
        if (string.IsNullOrWhiteSpace(expression)) return expression;
        var index = -1; var depth = 0;
        for (var i = 0; i < expression.Length; i++)
        {
            if (expression[i] is '(' or '[' or '{') depth++;
            else if (expression[i] is ')' or ']' or '}') depth--;
            if (expression[i] != '=' || depth != 0) continue;
            var before = i > 0 ? expression[i - 1] : ' ';
            var after = i + 1 < expression.Length ? expression[i + 1] : ' ';
            if (before is '<' or '>' or '!' or '=' || after == '=') return expression;
            if (index >= 0) return expression;
            index = i;
        }
        if (index < 0) return expression;
        var left = expression[..index].Trim(); var right = expression[(index + 1)..].Trim();
        return left.Length == 0 || right.Length == 0 ? expression : right == "0" ? left : $"({left})-({right})";
    }
}

public enum Graph3DSliceAxis { X, Y, Z }
public sealed record Graph3DPlane(Graph3DPoint Point, Graph3DVector Normal)
{
    public Graph3DPlane Validate() { if (!Point.IsFinite || !Normal.IsFinite || Normal.Length <= 1e-12) throw new ArgumentException("A slice plane requires a finite point and non-zero normal."); return this with { Normal = Normal.Normalize() }; }
}
public sealed record Graph3DPlaneObject(string Id, Graph3DPlane Plane, IReadOnlySet<string>? Dependencies = null, long Revision = 0)
    : Graph3DSceneObjectContract(Id, Graph3DSceneObjectKind.Plane, Revision, Dependencies, IsImplemented: true)
{
    public new Graph3DPlaneObject Validate() { base.Validate(); return this with { Plane = Plane.Validate() }; }
}

public sealed record Graph3DCoordinateSlice(string Id, string SourceObjectId, Graph3DSliceAxis Axis, Graph3DMathematicalBound Value, IReadOnlySet<string>? Dependencies = null, long Revision = 0)
    : Graph3DSceneObjectContract(Id, Graph3DSceneObjectKind.Slice, Revision, Dependencies, IsImplemented: true)
{
    public new Graph3DCoordinateSlice Validate() { base.Validate(); Value.Validate(); return this; }
}
public sealed class Graph3DCoordinateSliceBridge
{
    public Graph3DCoordinateSlice Update(Graph3DCoordinateSlice slice, Graph3DSliceAxis axis, Graph3DMathematicalBound value)
    {
        ArgumentNullException.ThrowIfNull(slice); slice.Validate(); value.Validate(); return (slice with { Axis = axis, Value = value, Revision = slice.Revision + 1 }).Validate();
    }
}
public sealed record Graph3DPlaneSlice(string Id, string SourceObjectId, Graph3DPlane Plane, IReadOnlySet<string>? Dependencies = null, long Revision = 0)
    : Graph3DSceneObjectContract(Id, Graph3DSceneObjectKind.Slice, Revision, Dependencies, IsImplemented: true)
{
    public new Graph3DPlaneSlice Validate() { base.Validate(); if (string.IsNullOrWhiteSpace(SourceObjectId)) throw new ArgumentException("A plane slice requires a source object identity."); return this with { Plane = Plane.Validate() }; }
}

public sealed record Graph3DExplicitContour(string Id, string SourceSurfaceId, Graph3DMathematicalBound Level, bool ProjectToBasePlane = false, IReadOnlySet<string>? Dependencies = null, long Revision = 0)
    : Graph3DSceneObjectContract(Id, Graph3DSceneObjectKind.Analysis, Revision, Dependencies, IsImplemented: true)
{
    public new Graph3DExplicitContour Validate() { base.Validate(); if (string.IsNullOrWhiteSpace(SourceSurfaceId)) throw new ArgumentException("A contour requires a source surface identity."); Level.Validate(); return this; }
}

public sealed record Graph3DContourExportResult(bool IsSupported, ImplicitRelationPlotObject? Relation, string SourceObjectId, Graph3DMathematicalBound Level, string Provenance, IReadOnlyList<GraphDiagnostic> Diagnostics);
public sealed class Graph3DContourExportService
{
    public Graph3DContourExportResult Export(Graph3DExplicitSurface surface, Graph3DMathematicalBound level)
    {
        surface.Validate(); level.Validate(); if (surface.Branches is { Count: > 0 }) return new(false, null, surface.Id, level, "unsupported-piecewise-2d-export", [new(GraphDiagnosticKind.UnsupportedValue, "graph3d.contour-export-unsupported", "This piecewise surface requires a branch-aware 2D export contract.")]);
        var source = $"({surface.Expression})-({level.Source})=0"; var relation = new ImplicitRelationPlotObject($"{surface.Id}:contour:{level.Source}", source, new GraphDomainInterval(surface.Domain.X.Minimum.ApproximateValue, surface.Domain.X.Maximum.ApproximateValue, surface.Domain.X.IncludeMinimum, surface.Domain.X.IncludeMaximum), new GraphDomainInterval(surface.Domain.Y.Minimum.ApproximateValue, surface.Domain.Y.Maximum.ApproximateValue, surface.Domain.Y.IncludeMinimum, surface.Domain.Y.IncludeMaximum), new GraphPresentationMetadata($"{surface.Expression} = {(level.Exactness == Exactness.Exact ? level.Source : level.ApproximateValue.ToString("G10", System.Globalization.CultureInfo.InvariantCulture))}"), Context: surface.Context); return new(true, relation, surface.Id, level, $"3d-explicit-contour-to-2d:{surface.Id}:{level.Source}", []);
    }
}

public sealed record Graph3DVectorField(
    string Id,
    string XExpression,
    string YExpression,
    string ZExpression,
    Graph3DBoxDomain Domain,
    EvaluationContext? Context = null,
    IReadOnlySet<string>? Dependencies = null,
    long Revision = 0) : Graph3DSceneObjectContract(Id, Graph3DSceneObjectKind.Field, Revision, Dependencies, IsImplemented: true)
{
    public new Graph3DVectorField Validate()
    {
        base.Validate();
        if (string.IsNullOrWhiteSpace(XExpression) || string.IsNullOrWhiteSpace(YExpression) || string.IsNullOrWhiteSpace(ZExpression)) throw new ArgumentException("A vector field requires three component expressions.");
        Domain.Validate(); Context?.Validate(); return this;
    }
}

public sealed record Graph3DDataRow(string RowId, IReadOnlyDictionary<string, double> Values);
public sealed record Graph3DPointCloud(string Id, string SourceDatasetId, IReadOnlyList<Graph3DDataRow> Rows, string XColumn, string YColumn, string ZColumn, string? SourceRevision = null, IReadOnlySet<string>? Dependencies = null, long Revision = 0)
    : Graph3DSceneObjectContract(Id, Graph3DSceneObjectKind.PointCloud, Revision, Dependencies, SourceRevision, IsImplemented: true)
{
    public new Graph3DPointCloud Validate()
    {
        base.Validate(); if (string.IsNullOrWhiteSpace(SourceDatasetId) || Rows is null || Rows.Any(row => string.IsNullOrWhiteSpace(row.RowId) || row.Values is null) || Rows.Select(row => row.RowId).Distinct(StringComparer.Ordinal).Count() != Rows.Count || string.IsNullOrWhiteSpace(XColumn) || string.IsNullOrWhiteSpace(YColumn) || string.IsNullOrWhiteSpace(ZColumn)) throw new ArgumentException("A 3D point cloud requires source, column, and row identities.");
        if (SourceRevision is not null && string.IsNullOrWhiteSpace(SourceRevision)) throw new ArgumentException("A point-cloud source revision cannot be blank."); return this;
    }
}

public sealed class Graph3DDataLayerLinkService
{
    public Graph3DPointCloud FromDataset(GraphDataset dataset, string? cloudId = null)
    {
        ArgumentNullException.ThrowIfNull(dataset);
        dataset.Validate();
        var id = cloudId ?? $"3d-data:{dataset.Id}";
        var rows = dataset.Rows.Select(row => new Graph3DDataRow(
            row.RowId,
            new Dictionary<string, double>(StringComparer.Ordinal)
            {
                ["x"] = row.X,
                ["y"] = row.Y,
                ["z"] = 0
            })).ToArray();
        var revision = long.TryParse(dataset.SourceRevision, out var parsed) && parsed >= 0 ? parsed : 0;
        return new Graph3DPointCloud(id, dataset.Id, rows, "x", "y", "z", dataset.SourceRevision, new HashSet<string>([dataset.Id], StringComparer.Ordinal), revision).Validate();
    }
}

public sealed record Graph3DGradientFieldLink(string Id, string SourceObjectId, Graph3DVectorField Field, bool IsAnalytic, IReadOnlyList<GraphDiagnostic> Diagnostics);
public sealed class Graph3DGradientFieldService
{
    public Graph3DGradientFieldLink Create(Graph3DImplicitSurface source, string? fieldId = null)
    {
        source.Validate(); var parsed = new MathExpressionParser().Parse(source.Expression); if (!parsed.IsSuccess || parsed.Expression is null)
            return new(fieldId ?? $"gradient:{source.Id}", source.Id, new Graph3DVectorField(fieldId ?? $"gradient:{source.Id}", "0", "0", "0", source.Domain, source.Context, new HashSet<string> { source.Id }, source.Revision), false, [new(GraphDiagnosticKind.EvaluationFailure, "graph3d.gradient-parse-failed", "The scalar expression could not be differentiated for a gradient link.")]);
        var differentiator = new SymbolicDifferentiator(); var derivatives = new[] { differentiator.Differentiate(parsed.Expression, "x"), differentiator.Differentiate(parsed.Expression, "y"), differentiator.Differentiate(parsed.Expression, "z") };
        if (derivatives.Any(result => !result.IsSuccess || result.Expression is null))
            return new(fieldId ?? $"gradient:{source.Id}", source.Id, new Graph3DVectorField(fieldId ?? $"gradient:{source.Id}", "0", "0", "0", source.Domain, source.Context, new HashSet<string> { source.Id }, source.Revision), false, [new(GraphDiagnosticKind.EvaluationFailure, "graph3d.gradient-unsupported", "The scalar expression does not expose an analytic gradient link.")]);
        var id = fieldId ?? $"gradient:{source.Id}"; var field = new Graph3DVectorField(id, ExpressionSourceSerializer.Serialize(derivatives[0].Expression!), ExpressionSourceSerializer.Serialize(derivatives[1].Expression!), ExpressionSourceSerializer.Serialize(derivatives[2].Expression!), source.Domain, source.Context, new HashSet<string> { source.Id }, source.Revision); return new(id, source.Id, field, true, []);
    }
}

public sealed record Graph3DVectorCalculusAnalysis(string Id, string SourceFieldId, string? DivergenceExpression, IReadOnlyList<string> CurlExpressions, bool IsAnalytic, IReadOnlySet<string> Dependencies, IReadOnlyList<GraphDiagnostic> Diagnostics, long SourceRevision);
public sealed class Graph3DVectorCalculusAnalysisService
{
    public Graph3DVectorCalculusAnalysis Analyze(Graph3DVectorField field, string? analysisId = null)
    {
        field.Validate(); var id = analysisId ?? $"vector-analysis:{field.Id}"; var parsed = new MathExpressionParser(); var differentiator = new SymbolicDifferentiator(); var expressions = new[] { field.XExpression, field.YExpression, field.ZExpression }; var nodes = expressions.Select(expression => parsed.Parse(expression)).ToArray(); var dependencies = new HashSet<string>([field.Id], StringComparer.Ordinal);
        if (nodes.Any(result => !result.IsSuccess || result.Expression is null)) return new(id, field.Id, null, [], false, dependencies, [new(GraphDiagnosticKind.EvaluationFailure, "graph3d.vector-analysis-parse-failed", "The vector field could not be parsed for symbolic analysis.")], field.Revision);
        var dx = differentiator.Differentiate(nodes[0].Expression!, "x"); var dy = differentiator.Differentiate(nodes[1].Expression!, "y"); var dz = differentiator.Differentiate(nodes[2].Expression!, "z"); var dRdy = differentiator.Differentiate(nodes[2].Expression!, "y"); var dQdz = differentiator.Differentiate(nodes[1].Expression!, "z"); var dPdz = differentiator.Differentiate(nodes[0].Expression!, "z"); var dRdx = differentiator.Differentiate(nodes[2].Expression!, "x"); var dQdx = differentiator.Differentiate(nodes[1].Expression!, "x"); var dPdy = differentiator.Differentiate(nodes[0].Expression!, "y");
        var all = new[] { dx, dy, dz, dRdy, dQdz, dPdz, dRdx, dQdx, dPdy }; if (all.Any(result => !result.IsSuccess || result.Expression is null)) return new(id, field.Id, null, [], false, dependencies, [new(GraphDiagnosticKind.EvaluationFailure, "graph3d.vector-analysis-unsupported", "The vector field does not expose a complete analytic divergence and curl.")], field.Revision);
        var curlComponents = new[] { new BinaryExpression("-", dRdy.Expression!, dQdz.Expression!), new BinaryExpression("-", dPdz.Expression!, dRdx.Expression!), new BinaryExpression("-", dQdx.Expression!, dPdy.Expression!) };
        return new(id, field.Id, ExpressionSourceSerializer.Serialize(new BinaryExpression("+", new BinaryExpression("+", dx.Expression!, dy.Expression!), dz.Expression!)), curlComponents.Select(ExpressionSourceSerializer.Serialize).ToArray(), true, dependencies, [], field.Revision);
    }
}

public sealed record Graph3DVectorCalculusProbe(Graph3DPoint Position, double? Divergence, Graph3DVector? Curl, string SourceFieldId, string Method, IReadOnlyList<GraphDiagnostic> Diagnostics, long SourceRevision);
public sealed class Graph3DVectorCalculusProbeService
{
    private readonly Graph3DExpressionEvaluator _evaluator;
    public Graph3DVectorCalculusProbeService(IMathApplicationService application) => _evaluator = new(application);
    public Graph3DVectorCalculusProbe Probe(Graph3DVectorField field, Graph3DVectorCalculusAnalysis analysis, Graph3DPoint position, double step = 1e-5)
    {
        field.Validate(); ArgumentNullException.ThrowIfNull(analysis); if (!string.Equals(field.Id, analysis.SourceFieldId, StringComparison.Ordinal)) throw new ArgumentException("The vector calculus analysis must reference the selected field."); if (!double.IsFinite(step) || step <= 0) throw new ArgumentOutOfRangeException(nameof(step));
        var diagnostics = new List<GraphDiagnostic>(); var context = (field.Context ?? new(EvaluationIntent.Approximate)).Validate();
        if (analysis.SourceRevision != field.Revision)
        {
            diagnostics.Add(new(GraphDiagnosticKind.StaleResult, "graph3d.vector-probe-stale-analysis", "The vector-calculus analysis belongs to an older field revision."));
            return new(position, null, null, field.Id, "undefined", diagnostics, field.Revision);
        }
        if (!position.IsFinite || !field.Domain.Contains(position.X, position.Y, position.Z)) { diagnostics.Add(new(GraphDiagnosticKind.DomainExhausted, "graph3d.vector-probe-domain", "The selected vector-calculus probe is outside the field domain.")); return new(position, null, null, field.Id, "undefined", diagnostics, field.Revision); }
        var variables = new Dictionary<string, double> { ["x"] = position.X, ["y"] = position.Y, ["z"] = position.Z };
        if (analysis.IsAnalytic && analysis.DivergenceExpression is not null && analysis.CurlExpressions.Count == 3)
        {
            var divergence = _evaluator.Evaluate(analysis.DivergenceExpression, variables, context); var curlValues = analysis.CurlExpressions.Select(expression => _evaluator.Evaluate(expression, variables, context)).ToArray(); if (divergence.Value is double divergenceValue && curlValues.All(result => result.Value is double)) return new(position, divergenceValue, new Graph3DVector(curlValues[0].Value!.Value, curlValues[1].Value!.Value, curlValues[2].Value!.Value), field.Id, "analytic-symbolic", diagnostics, field.Revision);
            diagnostics.AddRange(curlValues.Where(result => result.Diagnostic is not null).Select(result => result.Diagnostic!)); if (divergence.Diagnostic is not null) diagnostics.Add(divergence.Diagnostic);
        }
        var xPlus = EvaluateAt(position + new Graph3DVector(step, 0, 0)); var xMinus = EvaluateAt(position - new Graph3DVector(step, 0, 0)); var yPlus = EvaluateAt(position + new Graph3DVector(0, step, 0)); var yMinus = EvaluateAt(position - new Graph3DVector(0, step, 0)); var zPlus = EvaluateAt(position + new Graph3DVector(0, 0, step)); var zMinus = EvaluateAt(position - new Graph3DVector(0, 0, step));
        if (xPlus is not { } xp || xMinus is not { } xm || yPlus is not { } yp || yMinus is not { } ym || zPlus is not { } zp || zMinus is not { } zm) { diagnostics.Add(new(GraphDiagnosticKind.EvaluationFailure, "graph3d.vector-probe-undefined", "The selected vector-calculus probe is undefined at the requested finite-difference neighborhood.")); return new(position, null, null, field.Id, "undefined", diagnostics, field.Revision); }
        var dPdx = (xp.X - xm.X) / (2 * step); var dPdy = (yp.X - ym.X) / (2 * step); var dPdz = (zp.X - zm.X) / (2 * step); var dQdx = (xp.Y - xm.Y) / (2 * step); var dQdy = (yp.Y - ym.Y) / (2 * step); var dQdz = (zp.Y - zm.Y) / (2 * step); var dRdx = (xp.Z - xm.Z) / (2 * step); var dRdy = (yp.Z - ym.Z) / (2 * step); var dRdz = (zp.Z - zm.Z) / (2 * step); var divergenceValueNumerical = dPdx + dQdy + dRdz; var curl = new Graph3DVector(dRdy - dQdz, dPdz - dRdx, dQdx - dPdy);
        return new(position, double.IsFinite(divergenceValueNumerical) && curl.IsFinite ? divergenceValueNumerical : null, curl.IsFinite ? curl : null, field.Id, "numerical-finite-difference", diagnostics, field.Revision);

        Graph3DVector? EvaluateAt(Graph3DPoint point)
        {
            if (!field.Domain.Contains(point.X, point.Y, point.Z)) return null; var values = new Dictionary<string, double> { ["x"] = point.X, ["y"] = point.Y, ["z"] = point.Z }; var x = _evaluator.Evaluate(field.XExpression, values, context).Value; var y = _evaluator.Evaluate(field.YExpression, values, context).Value; var z = _evaluator.Evaluate(field.ZExpression, values, context).Value; return x is { } xv && y is { } yv && z is { } zv && double.IsFinite(xv) && double.IsFinite(yv) && double.IsFinite(zv) ? new Graph3DVector(xv, yv, zv) : null;
        }
    }
}

public sealed record Graph3DDirectionalDerivativeResult(Graph3DPoint Position, Graph3DVector OriginalDirection, Graph3DVector NormalizedDirection, double? Value, Graph3DVector? Gradient, bool IsAnalytic, string SourceId, IReadOnlyList<GraphDiagnostic> Diagnostics, long SourceRevision);
public sealed class Graph3DDirectionalDerivativeService
{
    private readonly Graph3DExpressionEvaluator _evaluator;
    public Graph3DDirectionalDerivativeService(IMathApplicationService application) => _evaluator = new(application);
    public Graph3DDirectionalDerivativeResult Compute(Graph3DImplicitSurface scalar, Graph3DPoint position, Graph3DVector direction)
    {
        scalar.Validate(); if (!position.IsFinite || !direction.IsFinite || direction.Length <= 1e-12) throw new ArgumentException("A directional derivative requires finite position and nonzero direction."); var normalized = direction.Normalize(); var context = (scalar.Context ?? new(EvaluationIntent.Approximate)).Validate(); var variables = new Dictionary<string, double> { ["x"] = position.X, ["y"] = position.Y, ["z"] = position.Z }; var parser = new MathExpressionParser(); var parsed = parser.Parse(scalar.Expression); var diagnostics = new List<GraphDiagnostic>();
        if (parsed.IsSuccess && parsed.Expression is not null)
        {
            var differentiator = new SymbolicDifferentiator(); var derivatives = new[] { differentiator.Differentiate(parsed.Expression, "x"), differentiator.Differentiate(parsed.Expression, "y"), differentiator.Differentiate(parsed.Expression, "z") }; if (derivatives.All(result => result.IsSuccess && result.Expression is not null))
            {
                var values = derivatives.Select(result => _evaluator.Evaluate(ExpressionSourceSerializer.Serialize(result.Expression!), variables, context)).ToArray(); if (values.All(result => result.Value is double)) { var gradient = new Graph3DVector(values[0].Value!.Value, values[1].Value!.Value, values[2].Value!.Value); return new(position, direction, normalized, Graph3DVector.Dot(gradient, normalized), gradient, true, scalar.Id, diagnostics, scalar.Revision); }
            }
        }
        var step = 1e-5; var forward = _evaluator.Evaluate(scalar.Expression, new Dictionary<string, double> { ["x"] = position.X + normalized.X * step, ["y"] = position.Y + normalized.Y * step, ["z"] = position.Z + normalized.Z * step }, context); var backward = _evaluator.Evaluate(scalar.Expression, new Dictionary<string, double> { ["x"] = position.X - normalized.X * step, ["y"] = position.Y - normalized.Y * step, ["z"] = position.Z - normalized.Z * step }, context); if (forward.Value is double f && backward.Value is double b) return new(position, direction, normalized, (f - b) / (2 * step), null, false, scalar.Id, diagnostics, scalar.Revision);
        diagnostics.Add(new(GraphDiagnosticKind.EvaluationFailure, "graph3d.directional-derivative-undefined", "The directional derivative is undefined at the selected point.")); return new(position, direction, normalized, null, null, false, scalar.Id, diagnostics, scalar.Revision);
    }
}

public sealed record Graph3DSurfaceBranch(string Condition, string Expression, bool IncludeBoundary = true)
{
    public Graph3DSurfaceBranch Validate() { if (string.IsNullOrWhiteSpace(Condition) || string.IsNullOrWhiteSpace(Expression)) throw new ArgumentException("A surface branch requires a condition and expression."); return this; }
}

public sealed record Graph3DExplicitSurface(
    string Id,
    string Expression,
    Graph3DRectangularDomain Domain,
    EvaluationContext? Context = null,
    IReadOnlyList<Graph3DSurfaceBranch>? Branches = null,
    IReadOnlySet<string>? Dependencies = null,
    long Revision = 0) : Graph3DSceneObjectContract(Id, Graph3DSceneObjectKind.Surface, Revision, Dependencies, IsImplemented: true)
{
    public new Graph3DExplicitSurface Validate()
    {
        base.Validate();
        if (string.IsNullOrWhiteSpace(Expression)) throw new ArgumentException("A surface expression is required.", nameof(Expression));
        Domain.Validate(); Context?.Validate();
        foreach (var branch in Branches ?? []) branch.Validate();
        return this;
    }
}

public sealed record Graph3DParametricCurve(
    string Id,
    string XExpression,
    string YExpression,
    string ZExpression,
    string Parameter,
    Graph3DDomainInterval Domain,
    EvaluationContext? Context = null,
    IReadOnlySet<string>? Dependencies = null,
    long Revision = 0) : Graph3DSceneObjectContract(Id, Graph3DSceneObjectKind.Curve, Revision, Dependencies, IsImplemented: true)
{
    public new Graph3DParametricCurve Validate()
    {
        base.Validate();
        if (string.IsNullOrWhiteSpace(XExpression) || string.IsNullOrWhiteSpace(YExpression) || string.IsNullOrWhiteSpace(ZExpression) || string.IsNullOrWhiteSpace(Parameter) || Parameter.Any(char.IsWhiteSpace)) throw new ArgumentException("A parametric curve requires three expressions and a parameter.");
        Domain.Validate(); Context?.Validate(); return this;
    }
}

public sealed record Graph3DParametricSurface(
    string Id,
    string XExpression,
    string YExpression,
    string ZExpression,
    string UParameter,
    string VParameter,
    Graph3DRectangularDomain Domain,
    EvaluationContext? Context = null,
    IReadOnlySet<string>? Dependencies = null,
    long Revision = 0) : Graph3DSceneObjectContract(Id, Graph3DSceneObjectKind.Surface, Revision, Dependencies, IsImplemented: true)
{
    public new Graph3DParametricSurface Validate()
    {
        base.Validate();
        if (string.IsNullOrWhiteSpace(XExpression) || string.IsNullOrWhiteSpace(YExpression) || string.IsNullOrWhiteSpace(ZExpression) || string.IsNullOrWhiteSpace(UParameter) || string.IsNullOrWhiteSpace(VParameter) || UParameter == VParameter) throw new ArgumentException("A parametric surface requires three expressions and two distinct parameters.");
        Domain.Validate(); Context?.Validate(); return this;
    }
}

public sealed record Graph3DMeshVertex(Graph3DPoint Position, double? U = null, double? V = null, double? Parameter = null, string? SourceId = null)
{
    public bool IsFinite => Position.IsFinite && (U is null || double.IsFinite(U.Value)) && (V is null || double.IsFinite(V.Value)) && (Parameter is null || double.IsFinite(Parameter.Value));
}

public sealed record Graph3DMesh(IReadOnlyList<Graph3DMeshVertex> Vertices, IReadOnlyList<(int A, int B, int C)> Triangles, IReadOnlyList<IReadOnlyList<Graph3DMeshVertex>> Patches, IReadOnlyList<GraphDiagnostic> Diagnostics, long SourceRevision)
{
    public int TriangleCount => Triangles.Count;
}

public sealed record Graph3DPolyline(IReadOnlyList<Graph3DMeshVertex> Vertices, IReadOnlyList<GraphDiagnostic> Diagnostics, long SourceRevision, IReadOnlyList<IReadOnlyList<Graph3DMeshVertex>>? Segments = null);
public sealed record Graph3DContourGeometry(IReadOnlyList<IReadOnlyList<Graph3DMeshVertex>> Segments, IReadOnlyList<GraphDiagnostic> Diagnostics, long SourceRevision);
public sealed record Graph3DVectorSample(Graph3DPoint Position, Graph3DVector Value, string SourceId);
public sealed record Graph3DVectorFieldGeometry(IReadOnlyList<Graph3DVectorSample> Samples, IReadOnlyList<GraphDiagnostic> Diagnostics, long SourceRevision);
public sealed record Graph3DSurfaceProbe(string ObjectId, Graph3DPoint WorldPoint, double X, double Y, double DistanceFromCandidate, long SourceRevision, string Method, GraphDiagnostic? Diagnostic = null);
public enum Graph3DVectorDisplayMode { PreserveMagnitude, NormalizeDirection }
public sealed record Graph3DVectorGlyph(Graph3DPoint Start, Graph3DPoint End, Graph3DVector MathematicalValue, Graph3DVector DisplayVector, string SourceId);
public sealed class Graph3DVectorFieldPresenter
{
    public IReadOnlyList<Graph3DVectorGlyph> Build(Graph3DVectorFieldGeometry geometry, Graph3DVectorDisplayMode mode = Graph3DVectorDisplayMode.PreserveMagnitude, double scale = 1)
    {
        ArgumentNullException.ThrowIfNull(geometry); if (!double.IsFinite(scale) || scale < 0) throw new ArgumentOutOfRangeException(nameof(scale));
        return geometry.Samples.Select(sample => { var display = sample.Value.Length <= 1e-12 || mode == Graph3DVectorDisplayMode.PreserveMagnitude ? sample.Value * scale : sample.Value.Normalize() * scale; return new Graph3DVectorGlyph(sample.Position, sample.Position + display, sample.Value, display, sample.SourceId); }).ToArray();
    }
}
public sealed record Graph3DPointCloudSample(string RowId, Graph3DPoint Position, IReadOnlyDictionary<string, double> SourceValues, string SourceDatasetId);
public sealed record Graph3DPointCloudGeometry(IReadOnlyList<Graph3DPointCloudSample> Samples, IReadOnlySet<string> MissingRowIds, IReadOnlyList<GraphDiagnostic> Diagnostics, long SourceRevision);
public interface IGraph3DPointCloudSource
{
    string DatasetId { get; }
    string? Revision { get; }
    IReadOnlyList<Graph3DDataRow> Rows { get; }
}
public sealed record Graph3DPointCloudSourceSnapshot(string DatasetId, string? Revision, IReadOnlyList<Graph3DDataRow> Rows) : IGraph3DPointCloudSource;
public sealed class Graph3DPointCloudSampler
{
    public Graph3DPointCloud Refresh(Graph3DPointCloud cloud, IGraph3DPointCloudSource source)
    {
        cloud.Validate(); ArgumentNullException.ThrowIfNull(source); if (!string.Equals(cloud.SourceDatasetId, source.DatasetId, StringComparison.Ordinal)) throw new ArgumentException("The refreshed point-cloud source does not match the scene dataset identity.", nameof(source)); if (string.IsNullOrWhiteSpace(source.Revision)) throw new ArgumentException("A point-cloud refresh requires a source revision.", nameof(source)); return (cloud with { Rows = source.Rows.ToArray(), SourceRevision = source.Revision, Revision = checked(cloud.Revision + 1) }).Validate();
    }
    public Graph3DGenerationResult<Graph3DPointCloudGeometry> Sample(Graph3DPointCloud cloud, IGraph3DPointCloudSource source, CancellationToken cancellationToken = default)
    {
        cloud.Validate(); ArgumentNullException.ThrowIfNull(source); if (string.IsNullOrWhiteSpace(source.DatasetId) || source.Rows is null) throw new ArgumentException("A point-cloud source must provide dataset identity and rows.", nameof(source));
        if (!string.Equals(cloud.SourceDatasetId, source.DatasetId, StringComparison.Ordinal)) return new(null, [new(GraphDiagnosticKind.EvaluationFailure, "graph3d.point-cloud-source-mismatch", "The selected point-cloud source does not match the scene dataset identity.")], cloud.Revision, true);
        if (cloud.SourceRevision is not null && !string.Equals(cloud.SourceRevision, source.Revision, StringComparison.Ordinal)) return new(null, [new(GraphDiagnosticKind.StaleResult, "graph3d.point-cloud-source-stale", "The point-cloud source revision is newer than the scene-linked revision.")], cloud.Revision, true);
        return Sample(cloud with { Rows = source.Rows.ToArray() }, cancellationToken);
    }

    public Graph3DGenerationResult<Graph3DPointCloudGeometry> Sample(Graph3DPointCloud cloud, CancellationToken cancellationToken = default)
    {
        cloud.Validate(); var samples = new List<Graph3DPointCloudSample>(); var missing = new HashSet<string>(StringComparer.Ordinal); var diagnostics = new List<GraphDiagnostic>();
        foreach (var row in cloud.Rows)
        {
            cancellationToken.ThrowIfCancellationRequested(); if (!row.Values.TryGetValue(cloud.XColumn, out var x) || !row.Values.TryGetValue(cloud.YColumn, out var y) || !row.Values.TryGetValue(cloud.ZColumn, out var z) || !double.IsFinite(x) || !double.IsFinite(y) || !double.IsFinite(z)) { missing.Add(row.RowId); continue; }
            samples.Add(new(row.RowId, new Graph3DPoint(x, y, z), row.Values, cloud.SourceDatasetId));
        }
        if (missing.Count > 0) diagnostics.Add(new(GraphDiagnosticKind.DomainExhausted, "graph3d.point-cloud-missing-values", "Rows with missing or non-finite 3D coordinates were omitted from the point-cloud geometry."));
        if (samples.Count == 0) { diagnostics.Add(new(GraphDiagnosticKind.DomainExhausted, "graph3d.point-cloud-empty", "The linked point-cloud source has no finite 3D rows.")); return new(null, diagnostics, cloud.Revision, true); }
        return new(new Graph3DPointCloudGeometry(samples, missing, diagnostics, cloud.Revision), diagnostics, cloud.Revision, true);
    }
}
public sealed record Graph3DDataPointProbe(string PointCloudId, string SourceDatasetId, string RowId, Graph3DPoint Position, IReadOnlyDictionary<string, double> SourceValues, long SourceRevision);
public sealed record Graph3DDataPointHit(Graph3DDataPointProbe Probe, double RayDistance, double PerpendicularDistance);
public sealed class Graph3DDataPointPicker
{
    public IReadOnlyList<Graph3DDataPointHit> Pick(Graph3DPointCloud cloud, Graph3DPointCloudGeometry geometry, Graph3DRay ray, double tolerance = 0.05)
    {
        ArgumentNullException.ThrowIfNull(cloud); cloud.Validate(); return Pick(cloud.Id, geometry, ray, tolerance);
    }

    public IReadOnlyList<Graph3DDataPointHit> Pick(string pointCloudId, Graph3DPointCloudGeometry geometry, Graph3DRay ray, double tolerance = 0.05)
    {
        if (string.IsNullOrWhiteSpace(pointCloudId)) throw new ArgumentException("A point-cloud identity is required.", nameof(pointCloudId));
        ray.Validate(); ArgumentNullException.ThrowIfNull(geometry); if (!double.IsFinite(tolerance) || tolerance < 0) throw new ArgumentOutOfRangeException(nameof(tolerance));
        var direction = ray.Direction.Normalize();
        return geometry.Samples.Select(sample =>
        {
            var offset = sample.Position - ray.Origin; var distance = Graph3DVector.Dot(offset, direction); var closest = distance < 0 ? ray.Origin : ray.Origin + direction * distance; var perpendicular = (sample.Position - closest).Length; var probe = new Graph3DDataPointProbe(pointCloudId, sample.SourceDatasetId, sample.RowId, sample.Position, sample.SourceValues, geometry.SourceRevision); return new Graph3DDataPointHit(probe, distance, perpendicular);
        }).Where(hit => hit.RayDistance >= 0 && hit.PerpendicularDistance <= tolerance).OrderBy(hit => hit.RayDistance).ThenBy(hit => hit.Probe.RowId, StringComparer.Ordinal).ToArray();
    }
}
public enum Graph3DFeatureKind { CriticalPoint, Intersection, DataPoint, Curve, Surface, Contour, Slice }
public sealed record Graph3DFeatureCandidate(string FeatureId, Graph3DFeatureKind Kind, Graph3DPoint Position, double ScreenDistance, string SourceObjectId, IReadOnlyDictionary<string, string>? Metadata = null, long SourceRevision = 0);
public sealed record Graph3DSnapResult(Graph3DFeatureCandidate? Selected, IReadOnlyList<Graph3DFeatureCandidate> Candidates, int CycleIndex, IReadOnlyList<GraphDiagnostic> Diagnostics);
public sealed class Graph3DNearestFeatureSnapService
{
    public Graph3DSnapResult Snap(IEnumerable<Graph3DFeatureCandidate> candidates, double thresholdPixels, int cycleIndex = 0, IReadOnlyDictionary<string, long>? sourceRevisions = null)
    {
        ArgumentNullException.ThrowIfNull(candidates); if (!double.IsFinite(thresholdPixels) || thresholdPixels < 0) throw new ArgumentOutOfRangeException(nameof(thresholdPixels)); var diagnostics = new List<GraphDiagnostic>(); var filtered = new List<Graph3DFeatureCandidate>();
        foreach (var candidate in candidates)
        {
            if (string.IsNullOrWhiteSpace(candidate.FeatureId) || string.IsNullOrWhiteSpace(candidate.SourceObjectId) || !candidate.Position.IsFinite || !double.IsFinite(candidate.ScreenDistance) || candidate.ScreenDistance < 0 || candidate.ScreenDistance > thresholdPixels || candidate.SourceRevision < 0) continue;
            if (sourceRevisions is not null && sourceRevisions.TryGetValue(candidate.SourceObjectId, out var currentRevision) && currentRevision != candidate.SourceRevision) { diagnostics.Add(new(GraphDiagnosticKind.StaleResult, "graph3d.snap-stale-feature", $"Feature '{candidate.FeatureId}' belongs to an older source revision.")); continue; }
            filtered.Add(candidate);
        }
        var ordered = filtered.OrderBy(candidate => candidate.ScreenDistance).ThenBy(candidate => candidate.FeatureId, StringComparer.Ordinal).ToArray(); if (ordered.Length == 0) { diagnostics.Add(new(GraphDiagnosticKind.DomainExhausted, "graph3d.snap-no-feature", "No known mathematical feature is within the bounded snap threshold.")); return new(null, [], 0, diagnostics); }
        var normalizedIndex = ((cycleIndex % ordered.Length) + ordered.Length) % ordered.Length; return new(ordered[normalizedIndex], ordered, normalizedIndex, diagnostics);
    }
}
public enum Graph3DHandoffTarget { Calculator, Statistics }
public sealed record Graph3DProbeHandoff(string Id, Graph3DHandoffTarget Target, Graph3DSceneObjectKind SourceKind, string SourceObjectId, Graph3DPoint WorldPoint, IReadOnlyList<double> Parameters, IReadOnlyDictionary<string, double> Values, string Provenance, Exactness Exactness, long SourceRevision, string? SourceDatasetId = null, string? SourceRowId = null)
{
    public Graph3DProbeHandoff Validate()
    {
        if (string.IsNullOrWhiteSpace(Id) || !Enum.IsDefined(Target) || !Enum.IsDefined(SourceKind) || string.IsNullOrWhiteSpace(SourceObjectId) || !WorldPoint.IsFinite || Parameters is null || Parameters.Any(value => !double.IsFinite(value)) || Values is null || Values.Any(item => string.IsNullOrWhiteSpace(item.Key) || !double.IsFinite(item.Value)) || string.IsNullOrWhiteSpace(Provenance) || SourceRevision < 0 || SourceDatasetId is not null && string.IsNullOrWhiteSpace(SourceDatasetId) || SourceRowId is not null && string.IsNullOrWhiteSpace(SourceRowId)) throw new ArgumentException("A 3D probe handoff must preserve structured source identity and finite mathematical values."); return this;
    }
}
public sealed class Graph3DProbeHandoffService
{
    public Graph3DProbeHandoff FromDataPoint(Graph3DDataPointProbe probe, Graph3DHandoffTarget target)
    {
        ArgumentNullException.ThrowIfNull(probe); var values = probe.SourceValues.ToDictionary(item => item.Key, item => item.Value, StringComparer.Ordinal); return new Graph3DProbeHandoff($"handoff:{probe.PointCloudId}:{probe.RowId}:{target}", target, Graph3DSceneObjectKind.PointCloud, probe.PointCloudId, probe.Position, [], values, $"point-cloud:{probe.SourceDatasetId}:{probe.RowId}", Exactness.Approximate, probe.SourceRevision, probe.SourceDatasetId, probe.RowId).Validate();
    }
    public GraphStatisticsHandoff ToStatistics(Graph3DProbeHandoff handoff, GraphDataset dataset)
    {
        ArgumentNullException.ThrowIfNull(handoff); ArgumentNullException.ThrowIfNull(dataset); handoff.Validate(); dataset.Validate();
        if (handoff.Target != Graph3DHandoffTarget.Statistics || !string.Equals(handoff.SourceDatasetId, dataset.Id, StringComparison.Ordinal)) throw new ArgumentException("The 3D probe handoff does not reference the selected statistics dataset.", nameof(handoff));
        var rowIds = handoff.SourceRowId is null ? new HashSet<string>(StringComparer.Ordinal) : new HashSet<string>([handoff.SourceRowId], StringComparer.Ordinal);
        return new GraphStatisticsHandoff(dataset.Id, null, rowIds, "inspection").Validate(dataset);
    }
    public Graph3DProbeHandoff FromParametric(Graph3DParametricProbe probe, Graph3DHandoffTarget target)
    {
        ArgumentNullException.ThrowIfNull(probe); var values = new Dictionary<string, double> { ["x"] = probe.WorldPoint.X, ["y"] = probe.WorldPoint.Y, ["z"] = probe.WorldPoint.Z }; return new Graph3DProbeHandoff($"handoff:{probe.ObjectId}:{target}", target, Graph3DSceneObjectKind.Curve, probe.ObjectId, probe.WorldPoint, probe.Parameters, values, $"parametric-probe:{probe.ObjectId}:{probe.SourceRevision}", Exactness.Approximate, probe.SourceRevision).Validate();
    }
    public Graph3DProbeHandoff FromParametricSurface(Graph3DParametricProbe probe, Graph3DHandoffTarget target)
    {
        ArgumentNullException.ThrowIfNull(probe); var values = new Dictionary<string, double> { ["x"] = probe.WorldPoint.X, ["y"] = probe.WorldPoint.Y, ["z"] = probe.WorldPoint.Z }; return new Graph3DProbeHandoff($"handoff:{probe.ObjectId}:surface:{target}", target, Graph3DSceneObjectKind.Surface, probe.ObjectId, probe.WorldPoint, probe.Parameters, values, $"parametric-surface-probe:{probe.ObjectId}:{probe.SourceRevision}", Exactness.Approximate, probe.SourceRevision).Validate();
    }
    public Graph3DProbeHandoff FromSurface(Graph3DSurfaceProbe probe, Graph3DHandoffTarget target)
    {
        ArgumentNullException.ThrowIfNull(probe); var values = new Dictionary<string, double> { ["x"] = probe.X, ["y"] = probe.Y, ["z"] = probe.WorldPoint.Z }; return new Graph3DProbeHandoff($"handoff:{probe.ObjectId}:surface:{target}", target, Graph3DSceneObjectKind.Surface, probe.ObjectId, probe.WorldPoint, [], values, $"explicit-surface-probe:{probe.ObjectId}:{probe.SourceRevision}", Exactness.Approximate, probe.SourceRevision).Validate();
    }
    public Graph3DProbeHandoff FromVectorCalculus(Graph3DVectorCalculusProbe probe, Graph3DHandoffTarget target)
    {
        ArgumentNullException.ThrowIfNull(probe); var values = new Dictionary<string, double>(); if (probe.Divergence is { } divergence && double.IsFinite(divergence)) values["divergence"] = divergence; if (probe.Curl is { } curl) { values["curl.x"] = curl.X; values["curl.y"] = curl.Y; values["curl.z"] = curl.Z; } return new Graph3DProbeHandoff($"handoff:{probe.SourceFieldId}:calculus:{target}", target, Graph3DSceneObjectKind.Analysis, probe.SourceFieldId, probe.Position, [], values, $"vector-calculus-probe:{probe.SourceFieldId}:{probe.SourceRevision}", Exactness.Approximate, probe.SourceRevision).Validate();
    }
    public Graph3DProbeHandoff FromDirectionalDerivative(Graph3DDirectionalDerivativeResult result, Graph3DHandoffTarget target)
    {
        ArgumentNullException.ThrowIfNull(result); var values = new Dictionary<string, double> { ["direction.x"] = result.OriginalDirection.X, ["direction.y"] = result.OriginalDirection.Y, ["direction.z"] = result.OriginalDirection.Z }; if (result.Value is { } value && double.IsFinite(value)) values["directional-derivative"] = value; return new Graph3DProbeHandoff($"handoff:{result.SourceId}:directional:{target}", target, Graph3DSceneObjectKind.Analysis, result.SourceId, result.Position, [], values, $"directional-derivative:{result.SourceId}:{result.SourceRevision}", Exactness.Approximate, result.SourceRevision).Validate();
    }
}
public sealed record Graph3DNormal(Graph3DVector? Value, Graph3DNormalMethod Method, string Provenance, GraphDiagnostic? Diagnostic = null, long SourceRevision = 0);
public sealed record Graph3DNormalGeometry(IReadOnlyList<Graph3DNormal> VertexNormals, IReadOnlyList<GraphDiagnostic> Diagnostics, long SourceRevision);
public sealed class Graph3DNormalSampler
{
    private readonly Graph3DGeometrySampler _sampler;
    public Graph3DNormalSampler(IMathApplicationService application) => _sampler = new(application);
    public Graph3DNormalGeometry Sample(Graph3DExplicitSurface surface, Graph3DMesh mesh, CancellationToken cancellationToken = default)
    {
        surface.Validate(); ArgumentNullException.ThrowIfNull(mesh); var normals = new List<Graph3DNormal>(mesh.Vertices.Count); var diagnostics = new List<GraphDiagnostic>();
        foreach (var vertex in mesh.Vertices)
        {
            cancellationToken.ThrowIfCancellationRequested(); var normal = _sampler.Normal(surface, vertex.Position.X, vertex.Position.Y); normals.Add(normal with { SourceRevision = surface.Revision }); if (normal.Diagnostic is not null && !diagnostics.Contains(normal.Diagnostic)) diagnostics.Add(normal.Diagnostic);
        }
        return new(normals, diagnostics, surface.Revision);
    }
}
public sealed record Graph3DDomainRestrictionEvidence(string Kind, string Expression);
public sealed record Graph3DDomainIntersectionEvidence(Graph3DRectangularDomain RequestedDomain, bool IsEmpty, int DefinedSampleCount, int UndefinedSampleCount, bool SymbolicDomainAnalysisKnown, IReadOnlyList<GraphDiagnostic> Diagnostics, IReadOnlyList<Graph3DDomainRestrictionEvidence>? Restrictions = null);
/// <summary>What an adaptive surface refinement did. For the explicit-surface quadtree, <see cref="Levels"/> gives, per depth, the cells visited, the cells
/// whose samples asked for a split (whether or not the split was allowed) and the splits refused because the cell budget was full.</summary>
public sealed record Graph3DRefinementEvidence(bool Curvature, bool ProjectedError, bool EvaluationVariation, bool Discontinuity, int RefinementDepth, int CellsVisited, IReadOnlyList<Graph3DRefinementLevel>? Levels = null);
public sealed record Graph3DRefinementLevel(int Depth, int Visited, int WantedSplit, int RefusedForBudget);
public sealed record Graph3DGenerationResult<T>(T? Geometry, IReadOnlyList<GraphDiagnostic> Diagnostics, long SourceRevision, bool IsCurrent, Graph3DRefinementEvidence? Evidence = null, Graph3DDomainIntersectionEvidence? DomainIntersection = null) where T : class
{
    public bool IsSuccess => Geometry is not null && !Diagnostics.Any(d => d.Kind == GraphDiagnosticKind.EvaluationFailure);
}
public sealed record Graph3DProjectedVertex(Graph3DMeshVertex Source, double X, double Y, double Depth, bool IsVisible);
public sealed record Graph3DPresentationGeometry(IReadOnlyList<Graph3DProjectedVertex> Vertices, long SourceRevision, long PresentationRevision, IReadOnlyList<GraphDiagnostic> Diagnostics);
public sealed record Graph3DPresentationRefinementEvidence(bool ProjectedError, int SupplementalSamples, bool BudgetExhausted);
public sealed record Graph3DPresentationRefinementResult(Graph3DPresentationGeometry Geometry, Graph3DPresentationRefinementEvidence Evidence);
public sealed record Graph3DRenderLayer(Graph3DRenderLayerKind Kind, int ZIndex, IReadOnlyList<Graph3DProjectedVertex> Vertices, long Revision);
public sealed record Graph3DLineSegment(Graph3DPoint Start, Graph3DPoint End, double Depth, string SourceId);
/// <summary>A layer of line segments. A layer with <paramref name="ColorHex"/> (#RRGGBB) is drawn in that colour instead of the colour of its kind.</summary>
public sealed record Graph3DRenderLineLayer(Graph3DRenderLayerKind Kind, int ZIndex, IReadOnlyList<Graph3DLineSegment> Segments, long Revision, string? ColorHex = null, bool Dashed = false);
public sealed record Graph3DRenderState(IReadOnlyList<Graph3DRenderLayer> Layers, IReadOnlyList<GraphDiagnostic> Diagnostics, long PresentationRevision, IReadOnlyList<Graph3DRenderLineLayer>? LineLayers = null);
public sealed record Graph3DAxisTick(string Axis, double Value, string Label, Graph3DPoint Position);
public sealed record Graph3DAxisGridGeometry(IReadOnlyList<Graph3DLineSegment> Segments, IReadOnlyList<Graph3DAxisTick> Ticks, IReadOnlyList<GraphDiagnostic> Diagnostics);
public sealed record Graph3DAxisLabelPlacement(string Axis, string Label, double X, double Y, double Width, double Height, bool IsVisible);
public sealed record Graph3DAxisLabelLayout(IReadOnlyList<Graph3DAxisLabelPlacement> Placements, IReadOnlyList<GraphDiagnostic> Diagnostics);
public sealed class Graph3DAxisLabelLayoutService
{
    public Graph3DAxisLabelLayout Layout(Graph3DAxisGridGeometry geometry, Graph3DProjection projection, Graph3DViewportSize viewport, double characterWidth = 7, double labelHeight = 14)
    {
        ArgumentNullException.ThrowIfNull(geometry); ArgumentNullException.ThrowIfNull(projection); viewport.Validate();
        if (!double.IsFinite(characterWidth) || characterWidth <= 0 || !double.IsFinite(labelHeight) || labelHeight <= 0) throw new ArgumentOutOfRangeException(nameof(characterWidth));
        var candidates = geometry.Ticks.Select(tick =>
        {
            var screen = projection.ToScreen(tick.Position); var width = Math.Max(characterWidth, tick.Label.Length * characterWidth); return (Tick: tick, X: screen.X + 4, Y: screen.Y - labelHeight - 2, Width: width, Height: labelHeight, Visible: screen.IsVisible);
        }).Where(candidate => candidate.Visible && candidate.X >= 0 && candidate.Y >= 0 && candidate.X + candidate.Width <= viewport.Width && candidate.Y + candidate.Height <= viewport.Height).OrderBy(candidate => Math.Abs(candidate.Tick.Value) <= 1e-12 ? 0 : 1).ThenBy(candidate => candidate.Tick.Axis, StringComparer.Ordinal).ThenBy(candidate => Math.Abs(candidate.Tick.Value)).ToArray();
        var accepted = new List<Graph3DAxisLabelPlacement>();
        foreach (var candidate in candidates)
        {
            var overlaps = accepted.Any(existing => candidate.X < existing.X + existing.Width && existing.X < candidate.X + candidate.Width && candidate.Y < existing.Y + existing.Height && existing.Y < candidate.Y + candidate.Height);
            if (!overlaps) accepted.Add(new(candidate.Tick.Axis, candidate.Tick.Label, candidate.X, candidate.Y, candidate.Width, candidate.Height, true));
        }
        var hidden = geometry.Ticks.Count - accepted.Count;
        var diagnostics = hidden > 0 ? new[] { new GraphDiagnostic(GraphDiagnosticKind.InsufficientConfidence, "graph3d.axis-labels-suppressed", $"{hidden} overlapping or off-screen 3D axis labels were suppressed.") } : Array.Empty<GraphDiagnostic>();
        return new(accepted, diagnostics);
    }
}
public sealed class Graph3DAxisGridGenerator
{
    public Graph3DAxisGridGeometry Generate(Graph3DBoxDomain domain, int maximumTicksPerAxis = 9, bool includeGridPlanes = true)
    {
        domain.Validate(); if (maximumTicksPerAxis < 2 || maximumTicksPerAxis > 128) throw new ArgumentOutOfRangeException(nameof(maximumTicksPerAxis)); var diagnostics = new List<GraphDiagnostic>(); var segments = new List<Graph3DLineSegment>(); var ticks = new List<Graph3DAxisTick>(); var x = (domain.X.Minimum.ApproximateValue, domain.X.Maximum.ApproximateValue); var y = (domain.Y.Minimum.ApproximateValue, domain.Y.Maximum.ApproximateValue); var z = (domain.Z.Minimum.ApproximateValue, domain.Z.Maximum.ApproximateValue); var anchorX = x.Item1 <= 0 && x.Item2 >= 0 ? 0 : Math.Abs(x.Item1) < Math.Abs(x.Item2) ? x.Item1 : x.Item2; var anchorY = y.Item1 <= 0 && y.Item2 >= 0 ? 0 : Math.Abs(y.Item1) < Math.Abs(y.Item2) ? y.Item1 : y.Item2; var anchorZ = z.Item1 <= 0 && z.Item2 >= 0 ? 0 : Math.Abs(z.Item1) < Math.Abs(z.Item2) ? z.Item1 : z.Item2;
        segments.Add(new(new(x.Item1, anchorY, anchorZ), new(x.Item2, anchorY, anchorZ), 0, "axis:x")); segments.Add(new(new(anchorX, y.Item1, anchorZ), new(anchorX, y.Item2, anchorZ), 0, "axis:y")); segments.Add(new(new(anchorX, anchorY, z.Item1), new(anchorX, anchorY, z.Item2), 0, "axis:z"));
        AddAxis("x", x, maximumTicksPerAxis, value => new Graph3DPoint(value, anchorY, anchorZ)); AddAxis("y", y, maximumTicksPerAxis, value => new Graph3DPoint(anchorX, value, anchorZ)); AddAxis("z", z, maximumTicksPerAxis, value => new Graph3DPoint(anchorX, anchorY, value));
        if (includeGridPlanes) { foreach (var value in ticks.Where(tick => tick.Axis == "x")) { segments.Add(new(new(value.Value, y.Item1, anchorZ), new(value.Value, y.Item2, anchorZ), 0, "grid:x")); segments.Add(new(new(value.Value, anchorY, z.Item1), new(value.Value, anchorY, z.Item2), 0, "grid:x")); } foreach (var value in ticks.Where(tick => tick.Axis == "y")) { segments.Add(new(new(x.Item1, value.Value, anchorZ), new(x.Item2, value.Value, anchorZ), 0, "grid:y")); segments.Add(new(new(anchorX, value.Value, z.Item1), new(anchorX, value.Value, z.Item2), 0, "grid:y")); } foreach (var value in ticks.Where(tick => tick.Axis == "z")) { segments.Add(new(new(x.Item1, anchorY, value.Value), new(x.Item2, anchorY, value.Value), 0, "grid:z")); segments.Add(new(new(anchorX, y.Item1, value.Value), new(anchorX, y.Item2, value.Value), 0, "grid:z")); } }
        return new(segments, ticks, diagnostics);
        void AddAxis(string axis, (double Minimum, double Maximum) range, int count, Func<double, Graph3DPoint> position)
        {
            var step = NiceStep((range.Maximum - range.Minimum) / Math.Max(1, count - 1));
            var value = Math.Ceiling(range.Minimum / step) * step;
            var tickCount = 0;
            while (double.IsFinite(value) && value <= range.Maximum + step * 1e-9 && tickCount < count)
            {
                ticks.Add(new(axis, value, value.ToString("G6", System.Globalization.CultureInfo.InvariantCulture), position(value)));
                tickCount++;
                var next = value + step;
                if (!(next > value)) break;
                value = next;
            }
        }
    }
    private static double NiceStep(double raw) { if (!double.IsFinite(raw) || raw <= 0) return 1; var exponent = Math.Floor(Math.Log10(raw)); var scale = Math.Pow(10, exponent); var normalized = raw / scale; var factor = normalized <= 1 ? 1 : normalized <= 2 ? 2 : normalized <= 5 ? 5 : 10; return factor * scale; }
}



public sealed record Graph3DParametricProbe(string ObjectId, Graph3DPoint WorldPoint, IReadOnlyList<double> Parameters, double Distance, long SourceRevision);

public sealed record Graph3DCriticalPoint(Graph3DPoint Position, double GradientMagnitude, string Classification, string SourceId, long SourceRevision);
public sealed record Graph3DCriticalPointGeometry(IReadOnlyList<Graph3DCriticalPoint> Points, IReadOnlyList<GraphDiagnostic> Diagnostics, long SourceRevision);
public sealed class Graph3DCriticalPointAnalyzer
{
    private readonly Graph3DExpressionEvaluator _evaluator;
    public Graph3DCriticalPointAnalyzer(IMathApplicationService application) => _evaluator = new(application);
    public Graph3DGenerationResult<Graph3DCriticalPointGeometry> FindExplicitSurfacePoints(Graph3DExplicitSurface surface, Graph3DDetailProfile? profile = null, CancellationToken cancellationToken = default)
    {
        surface.Validate(); var settings = (profile ?? new()).Validate(); var diagnostics = new List<GraphDiagnostic>(); var points = new List<Graph3DCriticalPoint>(); var context = (surface.Context ?? new(EvaluationIntent.Approximate)).Validate();
        var budget = Math.Min(settings.MaximumSupplementalSamples, settings.MaximumSurfaceCells); if (budget == 0) { diagnostics.Add(new(GraphDiagnosticKind.BudgetExhausted, "graph3d.critical-point-budget", "The bounded critical-point sampling budget was exhausted before analysis began.")); return new(new Graph3DCriticalPointGeometry([], diagnostics, surface.Revision), diagnostics, surface.Revision, true); }
        var side = Math.Max(2, (int)Math.Sqrt(budget)); var x0 = surface.Domain.X.Minimum.ApproximateValue; var x1 = surface.Domain.X.Maximum.ApproximateValue; var y0 = surface.Domain.Y.Minimum.ApproximateValue; var y1 = surface.Domain.Y.Maximum.ApproximateValue; var dx = (x1 - x0) / side; var dy = (y1 - y0) / side; var stepX = Math.Max(Math.Abs(dx) * .25, 1e-6); var stepY = Math.Max(Math.Abs(dy) * .25, 1e-6); var visited = 0;
        for (var iy = 0; iy <= side; iy++) for (var ix = 0; ix <= side; ix++)
        {
            cancellationToken.ThrowIfCancellationRequested(); if (++visited > budget) { diagnostics.Add(new(GraphDiagnosticKind.BudgetExhausted, "graph3d.critical-point-budget", "The bounded critical-point sampling budget was exhausted deterministically.")); goto Finished; }
            var x = x0 + (x1 - x0) * ix / side; var y = y0 + (y1 - y0) * iy / side; if (!surface.Domain.Contains(x, y)) continue;
            var hasLeft = surface.Domain.Contains(x - stepX, y); var hasRight = surface.Domain.Contains(x + stepX, y); var hasDown = surface.Domain.Contains(x, y - stepY); var hasUp = surface.Domain.Contains(x, y + stepY); var center = Evaluate(surface.Expression, x, y, context); var left = hasLeft ? Evaluate(surface.Expression, x - stepX, y, context) : null; var right = hasRight ? Evaluate(surface.Expression, x + stepX, y, context) : null; var down = hasDown ? Evaluate(surface.Expression, x, y - stepY, context) : null; var up = hasUp ? Evaluate(surface.Expression, x, y + stepY, context) : null; if (center is null || left is null && right is null || down is null && up is null) continue;
            var tolerance = Math.Max(settings.VariationThreshold, 1e-3); var boundaryX = !hasLeft || !hasRight; var boundaryY = !hasDown || !hasUp; var gradientX = hasLeft && hasRight ? (right!.Value - left!.Value) / (2 * stepX) : 0; var gradientY = hasDown && hasUp ? (up!.Value - down!.Value) / (2 * stepY) : 0; var tangentMagnitude = Math.Sqrt((boundaryX ? 0 : gradientX) * (boundaryX ? 0 : gradientX) + (boundaryY ? 0 : gradientY) * (boundaryY ? 0 : gradientY)); if (!double.IsFinite(tangentMagnitude) || tangentMagnitude > tolerance) continue;
            var z = center.Value; if (points.Any(point => Math.Abs(point.Position.X - x) <= stepX && Math.Abs(point.Position.Y - y) <= stepY)) continue; string classification;
            if (boundaryX || boundaryY)
            {
                var inwardChanges = new List<double>(); if (!hasLeft && right is { } rightValue) inwardChanges.Add(rightValue - z); if (!hasRight && left is { } leftValue) inwardChanges.Add(leftValue - z); if (!hasDown && up is { } upValue) inwardChanges.Add(upValue - z); if (!hasUp && down is { } downValue) inwardChanges.Add(downValue - z);
                var signTolerance = Math.Max(settings.CurvatureThreshold * 1e-3, 1e-9); var positive = inwardChanges.Count > 0 && inwardChanges.All(change => change > signTolerance); var negative = inwardChanges.Count > 0 && inwardChanges.All(change => change < -signTolerance); classification = positive ? "boundary-minimum" : negative ? "boundary-maximum" : "boundary-degenerate";
            }
            else
            {
                var downLeft = Evaluate(surface.Expression, x - stepX, y - stepY, context); var downRight = Evaluate(surface.Expression, x + stepX, y - stepY, context); var upLeft = Evaluate(surface.Expression, x - stepX, y + stepY, context); var upRight = Evaluate(surface.Expression, x + stepX, y + stepY, context); if (downLeft is null || downRight is null || upLeft is null || upRight is null) continue;
                var magnitude = Math.Sqrt(gradientX * gradientX + gradientY * gradientY); if (!double.IsFinite(magnitude) || magnitude > tolerance) continue; var secondX = (right!.Value - 2 * z + left!.Value) / (stepX * stepX); var secondY = (up!.Value - 2 * z + down!.Value) / (stepY * stepY); var mixed = (upRight.Value - upLeft.Value - downRight.Value + downLeft.Value) / (4 * stepX * stepY); var determinant = secondX * secondY - mixed * mixed; var hessianTolerance = Math.Max(settings.CurvatureThreshold, 1e-6); classification = determinant < -hessianTolerance ? "saddle" : determinant > hessianTolerance ? secondX + secondY > 0 ? "local-minimum" : secondX + secondY < 0 ? "local-maximum" : "degenerate" : "degenerate"; tangentMagnitude = magnitude;
            }
            points.Add(new(new Graph3DPoint(x, y, z), tangentMagnitude, classification, surface.Id, surface.Revision));
        }
    Finished:
        if (points.Count == 0) diagnostics.Add(new(GraphDiagnosticKind.InsufficientConfidence, "graph3d.no-critical-points", "No finite critical points were identified within the bounded sampling profile."));
        return new(new Graph3DCriticalPointGeometry(points, diagnostics, surface.Revision), diagnostics, surface.Revision, true);
    }
    private double? Evaluate(string expression, double x, double y, EvaluationContext context)
    {
        var result = _evaluator.Evaluate(expression, new Dictionary<string, double> { ["x"] = x, ["y"] = y }, context); return result.Value;
    }
}


public sealed record Graph3DOrientationResult(Graph3DVector? Normal, Graph3DOrientationStatus Status, string Method, string Provenance, GraphDiagnostic? Diagnostic = null);
public sealed class Graph3DParametricOrientationService
{
    private readonly Graph3DExpressionEvaluator _evaluator;
    public Graph3DParametricOrientationService(IMathApplicationService application) => _evaluator = new(application);
    public Graph3DOrientationResult Compute(Graph3DParametricSurface surface, double u, double v, double step = 1e-5)
    {
        surface.Validate(); var context = (surface.Context ?? new(EvaluationIntent.Approximate)).Validate();
        var du = Derivative(surface, surface.UParameter, u, v, step, context); var dv = Derivative(surface, surface.VParameter, u, v, step, context);
        if (du is null || dv is null) return new(null, Graph3DOrientationStatus.Undefined, "numerical", $"parametric-surface:{surface.Id}:undefined-orientation", new(GraphDiagnosticKind.EvaluationFailure, "graph3d.orientation-undefined", "Parametric surface orientation is undefined at this point."));
        var normal = Graph3DVector.Cross(du.Value, dv.Value);
        if (normal.Length <= 1e-12) return new(null, Graph3DOrientationStatus.Undefined, "numerical", $"parametric-surface:{surface.Id}:singular-orientation", new(GraphDiagnosticKind.EvaluationFailure, "graph3d.orientation-singular", "Parametric surface orientation is undefined at a singular point."));
        return new(normal.Normalize(), Graph3DOrientationStatus.Defined, "numerical-ordered-cross-product", $"parametric-surface:{surface.Id}:du-cross-dv");
    }
    private Graph3DVector? Derivative(Graph3DParametricSurface surface, string parameter, double u, double v, double step, EvaluationContext context)
    {
        var plus = Evaluate(surface, u + (parameter == surface.UParameter ? step : 0), v + (parameter == surface.VParameter ? step : 0), context); var minus = Evaluate(surface, u - (parameter == surface.UParameter ? step : 0), v - (parameter == surface.VParameter ? step : 0), context);
        return plus is { } p && minus is { } m ? (p - m) * (1 / (2 * step)) : null;
    }
    private Graph3DPoint? Evaluate(Graph3DParametricSurface surface, double u, double v, EvaluationContext context)
    {
        var variables = new Dictionary<string, double> { [surface.UParameter] = u, [surface.VParameter] = v }; var values = new double[3]; var expressions = new[] { surface.XExpression, surface.YExpression, surface.ZExpression };
        for (var index = 0; index < expressions.Length; index++) { var result = _evaluator.Evaluate(expressions[index], variables, context); if (result.Value is not { } value) return null; values[index] = value; }
        return new Graph3DPoint(values[0], values[1], values[2]);
    }
}

public sealed record Graph3DMathematicalSamplingKey(string ObjectId, long SourceRevision, string MathematicalDomainKey, Graph3DDetailProfile DetailProfile);

public sealed record Graph3DCalculusBridgeValue(string ObjectId, IReadOnlyList<string> Components, IReadOnlyList<string> Parameters, IReadOnlyList<Graph3DDomainInterval> Domains, Graph3DOrientationStatus Orientation, EvaluationContext Context, string Provenance);
public sealed class Graph3DCalculusBridge
{
    public Graph3DCalculusBridgeValue Expose(Graph3DParametricCurve curve) { curve.Validate(); return new(curve.Id, [curve.XExpression, curve.YExpression, curve.ZExpression], [curve.Parameter], [curve.Domain], Graph3DOrientationStatus.Defined, curve.Context ?? new(EvaluationIntent.Approximate), $"parametric-curve:{curve.Id}:{curve.Revision}"); }
    public Graph3DCalculusBridgeValue Expose(Graph3DParametricSurface surface) { surface.Validate(); return new(surface.Id, [surface.XExpression, surface.YExpression, surface.ZExpression], [surface.UParameter, surface.VParameter], [surface.Domain.X, surface.Domain.Y], Graph3DOrientationStatus.Defined, surface.Context ?? new(EvaluationIntent.Approximate), $"parametric-surface:{surface.Id}:{surface.Revision}"); }
}



public sealed record Graph3DResidualVector(string RowId, Graph3DPoint Observed, Graph3DPoint Predicted, double Residual, string ModelId, string DatasetId, long SourceRevision);
public sealed record Graph3DResidualVectorGeometry(IReadOnlyList<Graph3DResidualVector> Vectors, IReadOnlySet<string> MissingRowIds, IReadOnlyList<GraphDiagnostic> Diagnostics, long SourceRevision);
public sealed class Graph3DResidualVectorSampler
{
    private readonly IMathApplicationService _application;
    public Graph3DResidualVectorSampler(IMathApplicationService application) => _application = application ?? throw new ArgumentNullException(nameof(application));
    public Graph3DGenerationResult<Graph3DResidualVectorGeometry> Sample(GraphRegressionModelContract model, GraphDataset dataset, CancellationToken cancellationToken = default)
    {
        model.Validate(dataset); var evaluator = new Graph3DExpressionEvaluator(_application); var symbols = new SymbolTable(); foreach (var parameter in model.Parameters) symbols.Define(new(parameter.Key, SymbolEntryKind.Variable, null, NumericValue.Approximate(parameter.Value), $"regression:{model.ModelId}", new HashSet<string>()), allowReassignment: true);
        var vectors = new List<Graph3DResidualVector>(); var missing = new HashSet<string>(StringComparer.Ordinal); var diagnostics = new List<GraphDiagnostic>(); var context = new EvaluationContext(EvaluationIntent.Approximate);
        foreach (var row in dataset.Rows)
        {
            cancellationToken.ThrowIfCancellationRequested(); var evaluated = evaluator.Evaluate(model.Equation, new Dictionary<string, double> { ["x"] = row.X }, context, symbols);
            if (evaluated.Value is not double predicted || !double.IsFinite(predicted)) { missing.Add(row.RowId); if (evaluated.Diagnostic is not null) diagnostics.Add(evaluated.Diagnostic); continue; }
            vectors.Add(new(row.RowId, new Graph3DPoint(row.X, row.Y, 0), new Graph3DPoint(row.X, predicted, 0), row.Y - predicted, model.ModelId, dataset.Id, ParseRevision(model.SourceRevision)));
        }
        if (missing.Count > 0) diagnostics.Add(new(GraphDiagnosticKind.DomainExhausted, "graph3d.residual-missing-values", "Rows without a finite model prediction were omitted from the residual geometry."));
        if (vectors.Count == 0) { diagnostics.Add(new(GraphDiagnosticKind.DomainExhausted, "graph3d.residual-empty", "The linked model produced no finite residual vectors.")); return new(null, diagnostics, ParseRevision(model.SourceRevision), true); }
        return new(new Graph3DResidualVectorGeometry(vectors, missing, diagnostics, ParseRevision(model.SourceRevision)), diagnostics, ParseRevision(model.SourceRevision), true);
    }
    private static long ParseRevision(string? revision) => long.TryParse(revision, out var value) && value >= 0 ? value : 0;
}

public sealed class Graph3DScenarioHarness
{
    private readonly IMathApplicationService _application;
    public Graph3DScenarioHarness(IMathApplicationService application) => _application = application ?? throw new ArgumentNullException(nameof(application));
    public Graph3DScenarioResult Run(CancellationToken cancellationToken = default)
    {
        var sampler = new Graph3DGeometrySampler(_application); var scene = new Graph3DScene(); var surface = new Graph3DExplicitSurface("scenario-surface", "x*x+y*y", new(Graph3DDomainInterval.FromDoubles(-1, 1), Graph3DDomainInterval.FromDoubles(-1, 1))); var curve = new Graph3DParametricCurve("scenario-curve", "cos(t)", "sin(t)", "t", "t", Graph3DDomainInterval.FromDoubles(0, Math.PI * 2)); var implicitSurface = Graph3DImplicitSurface.ZeroLevel("scenario-implicit", "x*x+y*y+z*z-1", new(Graph3DDomainInterval.FromDoubles(-1.5, 1.5), Graph3DDomainInterval.FromDoubles(-1.5, 1.5), Graph3DDomainInterval.FromDoubles(-1.5, 1.5))); var field = new Graph3DVectorField("scenario-field", "-y", "x", "z", new(Graph3DDomainInterval.FromDoubles(-1, 1), Graph3DDomainInterval.FromDoubles(-1, 1), Graph3DDomainInterval.FromDoubles(-1, 1))); var cloud = new Graph3DPointCloud("scenario-cloud", "scenario-dataset", [new Graph3DDataRow("row-1", new Dictionary<string, double> { ["x"] = 0, ["y"] = 0, ["z"] = 0 }), new Graph3DDataRow("row-2", new Dictionary<string, double> { ["x"] = 1, ["y"] = 1, ["z"] = 1 })], "x", "y", "z", "scenario-revision"); scene.Add(surface); scene.Add(curve); scene.Add(implicitSurface); scene.Add(field); scene.Add(cloud); var profile = new Graph3DDetailProfile(MaximumSurfaceCells: 64, MaximumContourResolution: 32); var surfaceResult = sampler.SampleExplicit(surface, cancellationToken: cancellationToken); var curveResult = sampler.SampleCurve(curve, cancellationToken: cancellationToken); var implicitResult = sampler.SampleImplicit(implicitSurface, profile, cancellationToken); var sliceResult = sampler.SampleImplicitPlaneSlice(implicitSurface, new Graph3DPlane(new(0, 0, 0), new(0, 0, 1)), profile, cancellationToken); var intersection = new Graph3DAnalyticIntersectionService().SpherePlane(new Graph3DSphereSurface("scenario-sphere", new(0, 0, 0), 1), new Graph3DPlane(new(0, 0, 0), new(0, 0, 1)), 32); var fieldResult = sampler.SampleVectorField(field, new Graph3DDetailProfile(MaximumVectorSamples: 27), cancellationToken); var cloudResult = new Graph3DPointCloudSampler().Sample(cloud, cancellationToken); var vectorAnalysis = new Graph3DVectorCalculusAnalysisService().Analyze(field); var diagnostics = surfaceResult.Diagnostics.Concat(curveResult.Diagnostics).Concat(implicitResult.Diagnostics).Concat(sliceResult.Diagnostics).Concat(intersection.Diagnostics).Concat(fieldResult.Diagnostics).Concat(cloudResult.Diagnostics).Concat(vectorAnalysis.Diagnostics).ToArray(); return new(surfaceResult.IsSuccess && curveResult.IsSuccess && implicitResult.IsSuccess && sliceResult.IsSuccess && intersection.Topology != Graph3DIntersectionTopology.NoIntersection && fieldResult.IsSuccess && cloudResult.IsSuccess && vectorAnalysis.IsAnalytic, surfaceResult.Geometry?.Vertices.Count ?? 0, curveResult.Geometry?.Vertices.Count ?? 0, implicitResult.Geometry?.TriangleCount ?? 0, fieldResult.Geometry?.Samples.Count ?? 0, diagnostics, cloudResult.Geometry?.Samples.Count ?? 0, sliceResult.Geometry?.Segments.Count ?? 0, intersection.Segments.Sum(segment => segment.Count));
    }
}

public sealed record Graph3DScenarioResult(bool IsSuccess, int SurfaceVertexCount, int CurveVertexCount, int ImplicitTriangleCount, int VectorSampleCount, IReadOnlyList<GraphDiagnostic> Diagnostics, int PointCloudSampleCount = 0, int SliceSegmentCount = 0, int IntersectionPointCount = 0);
