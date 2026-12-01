using System.Globalization;
using System.Text.RegularExpressions;
using VoltaMathEngine.Application;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Parsing;

namespace VoltaMathEngine.Graphing;

/// <summary>What an entry's text describes. A slice reads another entry, which must be a surface z = f(x, y). A plane is "a; b; c; d" for
/// a·x + b·y + c·z = d; a point cloud is rows "x, y, z" separated by semicolons; a contour is "f; c" for the level set f(x, y) = c drawn at height c;
/// a call is one of the calls the page draws from its own builders (<see cref="Graph3DEntryCalls"/>). New kinds go at the end: documents store the number.</summary>
public enum Graph3DEntryKind { Surface, ImplicitSurface, ParametricCurve, ParametricSurface, VectorField, CoordinateSlice, Plane, PointCloud, Call, Contour }

/// <summary>Pending: not evaluated since it last changed. Current: its result matches its definition. Stale: a source it reads has changed or gone.
/// Invalid: its own definition cannot be evaluated; it reports why and draws nothing.</summary>
public enum Graph3DEntryState { Pending, Current, Stale, Invalid }

public static class Graph3DEntryCodes
{
    public const string InvalidExpression = "invalid:expression";
    public const string InvalidDomain = "invalid:domain";
    public const string StaleDependency = "stale:dependency";
    public const string UnsupportedTypeCombination = "unsupported:type-combination";
    public const string ConflictIdentity = "conflict:identity";
}

/// <summary>
/// One entry of a 3D scene: its own text, kind, domain, parameters and presentation. Components of a curve, parametric surface or field are separated
/// by semicolons. <see cref="Parameters"/> belong to this entry alone; <see cref="SharedParameters"/> names scene-level parameters it reads.
/// </summary>
public sealed record Graph3DEntry(string Id, Graph3DEntryKind Kind, string Text)
{
    public GraphPresentationMetadata Presentation { get; init; } = new();
    public IReadOnlyDictionary<string, double>? Parameters { get; init; }
    public IReadOnlyList<string>? SharedParameters { get; init; }
    public IReadOnlyList<Graph3DDomainInterval>? Domains { get; init; }
    public string? SourceEntryId { get; init; }
    public Graph3DSliceAxis? SliceAxis { get; init; }
    public double? SliceValue { get; init; }
    public Graph3DEntryColoring? Coloring { get; init; }
    [System.Text.Json.Serialization.JsonIgnore] public bool IsVisible => Presentation.IsVisible;

    public Graph3DEntry Validate()
    {
        if (string.IsNullOrWhiteSpace(Id) || !Enum.IsDefined(Kind) || Text is null) throw new ArgumentException("A 3D entry needs an identity, a kind and text.");
        Presentation.Validate(); Coloring?.Validate();
        var reserved = new HashSet<string>(["x", "y", "z", "t", "u", "v"], StringComparer.Ordinal);
        foreach (var name in (Parameters?.Keys ?? []).Concat(SharedParameters ?? []))
            if (!Graph3DEntryEvaluator.IsParameterName(name) || reserved.Contains(name)) throw new ArgumentException($"'{name}' cannot be a parameter name.");
        if (Parameters?.Keys.Intersect(SharedParameters ?? []).Any() == true) throw new ArgumentException("A parameter cannot be both scoped to the entry and shared.");
        if (Kind == Graph3DEntryKind.CoordinateSlice && (string.IsNullOrWhiteSpace(SourceEntryId) || SliceAxis is null || SliceValue is null)) throw new ArgumentException("A slice names its source entry, an axis and a value.");
        return this;
    }

    [System.Text.Json.Serialization.JsonIgnore] public IReadOnlySet<string> Dependencies => SourceEntryId is null ? new HashSet<string>(StringComparer.Ordinal) : new HashSet<string>([SourceEntryId], StringComparer.Ordinal);
}

/// <summary>The latest evaluation of one entry. A stale entry keeps the geometry it last had, so it stays on screen marked stale.</summary>
public sealed record Graph3DEntryResult(string EntryId, long Revision, Graph3DEntryState State, IReadOnlyList<GraphDiagnostic> Diagnostics, Graph3DMesh? Mesh = null, Graph3DPolyline? Curve = null, Graph3DVectorFieldGeometry? Field = null, Graph3DContourGeometry? Slice = null, Graph3DColorField? Colors = null)
{
    /// <summary>Lines with their own colours and dash, as a call entry draws them.</summary>
    public IReadOnlyList<Graph3DEntryLineLayer>? Lines { get; init; }
    /// <summary>Marked points: a point cloud's rows, or a call's points by kind.</summary>
    public IReadOnlyList<Graph3DEntryPointLayer>? Marks { get; init; }
    /// <summary>When set, each mesh vertex is coloured by <c>RegionPalette[(int)Parameter % count]</c>.</summary>
    public IReadOnlyList<string>? RegionPalette { get; init; }
    /// <summary>What a call or plane entry says about its result (exact, certified or numerical, and counts).</summary>
    public string? Message { get; init; }

    public bool HasGeometry => Mesh is { Vertices.Count: > 0 } || Curve is { Vertices.Count: > 0 } || Field is { Samples.Count: > 0 } || Slice is { Segments.Count: > 0 }
        || Lines?.Any(static l => l.Lines.Vertices.Count > 0) == true || Marks?.Any(static m => m.Points.Count > 0) == true;

    public IEnumerable<Graph3DPoint> Points()
    {
        IEnumerable<Graph3DPoint> points = [];
        if (Mesh is not null) points = points.Concat(Mesh.Vertices.Select(static v => v.Position));
        if (Curve is not null) points = points.Concat(Curve.Vertices.Select(static v => v.Position));
        if (Field is not null) points = points.Concat(Field.Samples.Select(static s => s.Position));
        if (Slice is not null) points = points.Concat(Slice.Segments.SelectMany(static s => s).Select(static v => v.Position));
        if (Lines is not null) points = points.Concat(Lines.SelectMany(static l => l.Lines.Vertices).Select(static v => v.Position));
        if (Marks is not null) points = points.Concat(Marks.SelectMany(static m => m.Points));
        return points.Where(static p => p.IsFinite);
    }
}

public sealed record Graph3DEntryStatus(Graph3DEntryState State, IReadOnlyList<GraphDiagnostic> Diagnostics, long Revision);

/// <summary>The persisted entries: their order, definitions and last state, and the scene-level shared parameters.</summary>
public sealed record Graph3DEntryDocument(IReadOnlyList<Graph3DEntry> Entries, IReadOnlyDictionary<string, double>? SharedParameters = null, IReadOnlyDictionary<string, Graph3DEntryStatus>? Statuses = null);

public sealed record Graph3DEntryImport(IReadOnlyDictionary<string, string> IdMapping, IReadOnlyList<GraphDiagnostic> Diagnostics);

public sealed record Graph3DEntryProbe(string EntryId, Graph3DPoint? Point, GraphDiagnostic? Diagnostic);

/// <summary>Evaluates one entry on its own: nothing it does reads or changes another entry, except a slice reading its source's definition.</summary>
public sealed partial class Graph3DEntryEvaluator(IMathApplicationService application)
{
    private readonly Graph3DGeometrySampler _sampler = new(application);
    private readonly Graph3DExpressionEvaluator _expressions = new(application);
    private static readonly EvaluationContext Approximate = new(EvaluationIntent.Approximate);

    [GeneratedRegex(@"^[A-Za-z][A-Za-z0-9_]*$", RegexOptions.CultureInvariant)] private static partial Regex Identifier();
    public static bool IsParameterName(string name) => Identifier().IsMatch(name);

    /// <summary>The text with every parameter replaced by its value in brackets. A name followed by an opening bracket is a function call and is left alone.</summary>
    public static string Bind(string text, IReadOnlyDictionary<string, double> values)
    {
        foreach (var (name, value) in values.OrderByDescending(static p => p.Key.Length))
            text = Regex.Replace(text, $@"(?<![A-Za-z0-9_]){Regex.Escape(name)}(?![A-Za-z0-9_]|\s*\()", "(" + value.ToString("R", CultureInfo.InvariantCulture) + ")", RegexOptions.CultureInvariant);
        return text;
    }

    public Graph3DEntryResult Evaluate(Graph3DEntry entry, long revision, IReadOnlyDictionary<string, double> bindings, Func<string, Graph3DEntry?> sourceOf, Graph3DDetailProfile? profile = null)
    {
        try { entry.Validate(); }
        catch (ArgumentException error) { return Invalid(entry, revision, Graph3DEntryCodes.InvalidExpression, error.Message); }
        switch (entry.Kind)
        {
            case Graph3DEntryKind.Call: return EvaluateCall(entry, revision, bindings, profile);
            case Graph3DEntryKind.Plane: return EvaluatePlane(entry, revision, bindings);
            case Graph3DEntryKind.PointCloud: return EvaluatePointCloud(entry, revision, bindings);
        }
        var parts = entry.Text.Split(';').Select(part => Bind(part.Trim(), bindings)).ToArray();
        if (entry.Kind != Graph3DEntryKind.CoordinateSlice)
        {
            var expected = entry.Kind is Graph3DEntryKind.ParametricCurve or Graph3DEntryKind.ParametricSurface or Graph3DEntryKind.VectorField ? 3 : entry.Kind == Graph3DEntryKind.Contour ? 2 : 1;
            if (parts.Length != expected || parts.Any(string.IsNullOrWhiteSpace)) return Invalid(entry, revision, Graph3DEntryCodes.InvalidExpression, $"This entry takes {expected} expression{(expected == 1 ? "" : "s separated by semicolons")}; {parts.Count(static p => p.Length > 0)} were given.");
            foreach (var part in parts)
            {
                var parsed = new MathExpressionParser().Parse(part.Contains('=') && entry.Kind == Graph3DEntryKind.ImplicitSurface ? Graph3DImplicitSurface.ZeroLevel("check", part, Box(null)).Expression : part);
                if (!parsed.IsSuccess) return Invalid(entry, revision, Graph3DEntryCodes.InvalidExpression, parsed.Diagnostic ?? $"'{part}' could not be read.");
            }
        }
        Graph3DDomainInterval[] domains;
        try { domains = [.. (entry.Domains ?? []).Select(static d => d.Validate())]; }
        catch (ArgumentException error) { return Invalid(entry, revision, Graph3DEntryCodes.InvalidDomain, error.Message); }
        if (domains.Any(static d => !(d.Maximum.ApproximateValue > d.Minimum.ApproximateValue))) return Invalid(entry, revision, Graph3DEntryCodes.InvalidDomain, "Each domain interval must have its maximum above its minimum.");

        var id = entry.Id;
        switch (entry.Kind)
        {
            case Graph3DEntryKind.Surface:
            {
                var result = _sampler.SampleExplicit(new Graph3DExplicitSurface(id, parts[0], Rectangle(domains, -5, 5, -5, 5), Approximate, Revision: revision), profile);
                return Finish(entry, revision, result.Diagnostics, mesh: result.Geometry);
            }
            case Graph3DEntryKind.ImplicitSurface:
            {
                var result = _sampler.SampleImplicit(Graph3DImplicitSurface.ZeroLevel(id, parts[0], Box(domains), Approximate, revision: revision), profile);
                return Finish(entry, revision, result.Diagnostics, mesh: result.Geometry);
            }
            case Graph3DEntryKind.ParametricCurve:
            {
                var domain = domains.Length > 0 ? domains[0] : Graph3DDomainInterval.FromDoubles(0, 2 * Math.PI);
                var result = _sampler.SampleCurve(new Graph3DParametricCurve(id, parts[0], parts[1], parts[2], "t", domain, Approximate, Revision: revision), profile);
                return Finish(entry, revision, result.Diagnostics, curve: result.Geometry);
            }
            case Graph3DEntryKind.ParametricSurface:
            {
                var result = _sampler.SampleParametricSurface(new Graph3DParametricSurface(id, parts[0], parts[1], parts[2], "u", "v", Rectangle(domains, 0, 2 * Math.PI, 0, 2 * Math.PI), Approximate, Revision: revision), profile);
                return Finish(entry, revision, result.Diagnostics, mesh: result.Geometry);
            }
            case Graph3DEntryKind.VectorField:
            {
                var box = domains.Length == 3 ? new Graph3DBoxDomain(domains[0], domains[1], domains[2]) : new Graph3DBoxDomain(Graph3DDomainInterval.FromDoubles(-2.5, 2.5), Graph3DDomainInterval.FromDoubles(-2.5, 2.5), Graph3DDomainInterval.FromDoubles(-2.5, 2.5));
                var result = _sampler.SampleVectorField(new Graph3DVectorField(id, parts[0], parts[1], parts[2], box, Approximate, Revision: revision), profile);
                return Finish(entry, revision, result.Diagnostics, field: result.Geometry);
            }
            case Graph3DEntryKind.Contour:
            {
                var (level, levelError) = _expressions.Evaluate(parts[1], new Dictionary<string, double>(), Approximate);
                if (level is not { } c || !double.IsFinite(c)) return Invalid(entry, revision, Graph3DEntryCodes.InvalidExpression, levelError?.Message ?? $"The level '{parts[1]}' is not a finite number.");
                var result = _sampler.SampleExplicitContour(new Graph3DExplicitSurface(id, parts[0], Rectangle(domains, -5, 5, -5, 5), Approximate, Revision: revision), Graph3DMathematicalBound.FromDouble(c), profile: profile);
                return Finish(entry, revision, result.Diagnostics, slice: result.Geometry);
            }
            default:
            {
                if (sourceOf(entry.SourceEntryId!) is not { } source) return new(id, revision, Graph3DEntryState.Stale, [Stale(entry.SourceEntryId!)]);
                if (source.Kind != Graph3DEntryKind.Surface) return Invalid(entry, revision, Graph3DEntryCodes.UnsupportedTypeCombination, $"A coordinate slice reads a surface z = f(x, y); entry '{source.Id}' is a {source.Kind}.");
                var sourceText = Bind(source.Text.Trim(), bindings);
                var surface = new Graph3DExplicitSurface(source.Id, sourceText, Rectangle([.. source.Domains ?? []], -5, 5, -5, 5), Approximate, Revision: revision);
                var result = _sampler.SampleExplicitCoordinateSlice(surface, entry.SliceAxis!.Value, Graph3DMathematicalBound.FromDouble(entry.SliceValue!.Value), profile);
                return Finish(entry, revision, result.Diagnostics, slice: result.Geometry);
            }
        }
    }

    /// <summary>The point of a surface entry above (x, y), reported with the entry it was taken from.</summary>
    public Graph3DEntryProbe Probe(Graph3DEntry entry, double x, double y, IReadOnlyDictionary<string, double> bindings)
    {
        if (entry.Kind != Graph3DEntryKind.Surface) return new(entry.Id, null, new(GraphDiagnosticKind.UnsupportedValue, Graph3DEntryCodes.UnsupportedTypeCombination, "A probe above (x, y) reads a surface z = f(x, y)."));
        var (value, diagnostic) = _expressions.Evaluate(Bind(entry.Text.Trim(), bindings), new Dictionary<string, double> { ["x"] = x, ["y"] = y }, Approximate);
        return new(entry.Id, value is { } z ? new Graph3DPoint(x, y, z) : null, diagnostic);
    }

    private static Graph3DEntryResult EvaluateCall(Graph3DEntry entry, long revision, IReadOnlyDictionary<string, double> bindings, Graph3DDetailProfile? profile)
    {
        var text = Bind(entry.Text.Trim(), bindings);
        if (Graph3DEntryCalls.Build(text, profile) is not { } scene)
            return Invalid(entry, revision, Graph3DEntryCodes.InvalidExpression, "This is not a call the 3D page draws: a polytope, minimal surface, streamline, stream tube or ribbon, curvature overlay, surface analysis or trajectory.");
        // A refused call (a missing provider, a bad argument) reports the builder's own reason and draws nothing.
        if (scene.IsRefused) return Invalid(entry, revision, Graph3DEntryCodes.InvalidExpression, scene.Message);
        return new(entry.Id, revision, Graph3DEntryState.Current, scene.Mesh?.Diagnostics ?? [], scene.Mesh is { Triangles.Count: > 0 } ? scene.Mesh : null, Colors: scene.Colors)
        { Lines = scene.Lines, Marks = scene.Points, RegionPalette = scene.RegionPalette, Message = scene.Message };
    }

    /// <summary>The plane a·x + b·y + c·z = d cut exactly by the box: the convex polygon where it meets the box, fanned into triangles. No sampling.</summary>
    private Graph3DEntryResult EvaluatePlane(Graph3DEntry entry, long revision, IReadOnlyDictionary<string, double> bindings)
    {
        var parts = entry.Text.Split(';').Select(part => Bind(part.Trim(), bindings)).ToArray();
        if (parts.Length != 4 || parts.Any(string.IsNullOrWhiteSpace)) return Invalid(entry, revision, Graph3DEntryCodes.InvalidExpression, "A plane takes four numbers a; b; c; d for a·x + b·y + c·z = d.");
        var k = new double[4];
        for (var i = 0; i < 4; i++)
        {
            var (value, error) = _expressions.Evaluate(parts[i], new Dictionary<string, double>(), Approximate);
            if (value is not { } v || !double.IsFinite(v)) return Invalid(entry, revision, Graph3DEntryCodes.InvalidExpression, error?.Message ?? $"'{parts[i]}' is not a finite number.");
            k[i] = v;
        }
        if (k[0] == 0 && k[1] == 0 && k[2] == 0) return Invalid(entry, revision, Graph3DEntryCodes.InvalidExpression, "A plane needs a nonzero normal (a, b, c).");
        Graph3DDomainInterval[] domains;
        try { domains = [.. (entry.Domains ?? []).Select(static d => d.Validate())]; }
        catch (ArgumentException error) { return Invalid(entry, revision, Graph3DEntryCodes.InvalidDomain, error.Message); }
        var box = Box(domains);
        var polygon = PlaneInBox(k[0], k[1], k[2], k[3], box);
        var equation = string.Create(CultureInfo.InvariantCulture, $"{k[0]:G6}·x + {k[1]:G6}·y + {k[2]:G6}·z = {k[3]:G6}");
        if (polygon.Count < 3)
            return new(entry.Id, revision, Graph3DEntryState.Current, [new(GraphDiagnosticKind.UnsupportedValue, "plane:outside-box", $"The plane {equation} does not cross the box.")]) { Message = $"The plane {equation} does not cross the box." };
        var vertices = polygon.Select(static p => new Graph3DMeshVertex(p, SourceId: "plane")).ToArray();
        var triangles = Enumerable.Range(1, polygon.Count - 2).Select(static i => (0, i, i + 1)).ToArray();
        var mesh = new Graph3DMesh(vertices, triangles, [vertices], [], revision);
        return Finish(entry, revision, [], mesh: mesh) with { Message = $"The plane {equation}, cut exactly by the box: a polygon with {polygon.Count} corners." };
    }

    /// <summary>The corners of the plane's section of the box, in order around it. Each corner is where the plane meets a box edge, found exactly by one
    /// division; corners closer than a millionth of the box diagonal are merged (the plane through a box vertex meets three edges there).</summary>
    public static IReadOnlyList<Graph3DPoint> PlaneInBox(double a, double b, double c, double d, Graph3DBoxDomain box)
    {
        double[] xs = [box.X.Minimum.ApproximateValue, box.X.Maximum.ApproximateValue], ys = [box.Y.Minimum.ApproximateValue, box.Y.Maximum.ApproximateValue], zs = [box.Z.Minimum.ApproximateValue, box.Z.Maximum.ApproximateValue];
        var corners = new List<Graph3DPoint>();
        double F(Graph3DPoint p) => a * p.X + b * p.Y + c * p.Z - d;
        void Edge(Graph3DPoint p, Graph3DPoint q)
        {
            double fp = F(p), fq = F(q);
            if (fp == 0) corners.Add(p);
            if (fq == 0) corners.Add(q);
            if (fp * fq < 0) { var s = fp / (fp - fq); corners.Add(new(p.X + s * (q.X - p.X), p.Y + s * (q.Y - p.Y), p.Z + s * (q.Z - p.Z))); }
        }
        foreach (var y in ys) foreach (var z in zs) Edge(new(xs[0], y, z), new(xs[1], y, z));
        foreach (var x in xs) foreach (var z in zs) Edge(new(x, ys[0], z), new(x, ys[1], z));
        foreach (var x in xs) foreach (var y in ys) Edge(new(x, y, zs[0]), new(x, y, zs[1]));
        var diagonal = Math.Sqrt(Math.Pow(xs[1] - xs[0], 2) + Math.Pow(ys[1] - ys[0], 2) + Math.Pow(zs[1] - zs[0], 2));
        var unique = new List<Graph3DPoint>();
        foreach (var p in corners)
            if (!unique.Any(q => Math.Sqrt(Math.Pow(p.X - q.X, 2) + Math.Pow(p.Y - q.Y, 2) + Math.Pow(p.Z - q.Z, 2)) <= 1e-6 * diagonal)) unique.Add(p);
        if (unique.Count < 3) return unique;
        // Order the corners by angle about their centre in a basis of the plane.
        var centre = new Graph3DPoint(unique.Average(static p => p.X), unique.Average(static p => p.Y), unique.Average(static p => p.Z));
        var n = new Graph3DVector(a, b, c);
        var helper = Math.Abs(a) <= Math.Abs(b) && Math.Abs(a) <= Math.Abs(c) ? new Graph3DVector(1, 0, 0) : Math.Abs(b) <= Math.Abs(c) ? new Graph3DVector(0, 1, 0) : new Graph3DVector(0, 0, 1);
        var e1 = Cross(n, helper); var e2 = Cross(n, e1);
        return [.. unique.OrderBy(p => Math.Atan2(Dot(p, centre, e2), Dot(p, centre, e1)))];
        static Graph3DVector Cross(Graph3DVector u, Graph3DVector v) => new(u.Y * v.Z - u.Z * v.Y, u.Z * v.X - u.X * v.Z, u.X * v.Y - u.Y * v.X);
        static double Dot(Graph3DPoint p, Graph3DPoint o, Graph3DVector e) => (p.X - o.X) * e.X + (p.Y - o.Y) * e.Y + (p.Z - o.Z) * e.Z;
    }

    /// <summary>Rows "x, y, z" separated by semicolons; each coordinate may be an expression in the entry's parameters. Every row must give three finite numbers.</summary>
    private Graph3DEntryResult EvaluatePointCloud(Graph3DEntry entry, long revision, IReadOnlyDictionary<string, double> bindings)
    {
        var rows = entry.Text.Split(';', StringSplitOptions.TrimEntries | StringSplitOptions.RemoveEmptyEntries);
        if (rows.Length == 0) return Invalid(entry, revision, Graph3DEntryCodes.InvalidExpression, "A point cloud takes rows x, y, z separated by semicolons.");
        var points = new List<Graph3DPoint>(rows.Length);
        for (var r = 0; r < rows.Length; r++)
        {
            var row = rows[r];
            var coordinates = SplitTopLevel(row);
            // A row may be written (x, y, z).
            if (coordinates.Count == 1 && row.StartsWith('(') && row.EndsWith(')')) coordinates = SplitTopLevel(row[1..^1]);
            if (coordinates.Count != 3) return Invalid(entry, revision, Graph3DEntryCodes.InvalidExpression, $"Row {r + 1} of the point cloud has {coordinates.Count} coordinates; each row takes x, y, z.");
            var xyz = new double[3];
            for (var i = 0; i < 3; i++)
            {
                var (value, error) = _expressions.Evaluate(Bind(coordinates[i], bindings), new Dictionary<string, double>(), Approximate);
                if (value is not { } v || !double.IsFinite(v)) return Invalid(entry, revision, Graph3DEntryCodes.InvalidExpression, error?.Message ?? $"Row {r + 1}: '{coordinates[i]}' is not a finite number.");
                xyz[i] = v;
            }
            points.Add(new(xyz[0], xyz[1], xyz[2]));
        }
        return new(entry.Id, revision, Graph3DEntryState.Current, []) { Marks = [new("Points", null, points)], Message = $"{points.Count} point{(points.Count == 1 ? "" : "s")}." };
    }

    /// <summary>The text split at the commas that are not inside brackets.</summary>
    public static IReadOnlyList<string> SplitTopLevel(string text)
    {
        var parts = new List<string>();
        var depth = 0; var start = 0;
        for (var i = 0; i < text.Length; i++)
        {
            switch (text[i])
            {
                case '(' or '[' or '{': depth++; break;
                case ')' or ']' or '}': depth--; break;
                case ',' when depth == 0: parts.Add(text[start..i].Trim()); start = i + 1; break;
            }
        }
        parts.Add(text[start..].Trim());
        return parts.Any(string.IsNullOrEmpty) ? [] : parts;
    }

    public static GraphDiagnostic Stale(string sourceId) => new(GraphDiagnosticKind.StaleResult, Graph3DEntryCodes.StaleDependency, $"The entry this reads, '{sourceId}', has changed or been removed.");

    private static Graph3DEntryResult Invalid(Graph3DEntry entry, long revision, string code, string message)
        => new(entry.Id, revision, Graph3DEntryState.Invalid, [new(code == Graph3DEntryCodes.InvalidDomain ? GraphDiagnosticKind.DomainExhausted : code == Graph3DEntryCodes.UnsupportedTypeCombination ? GraphDiagnosticKind.UnsupportedValue : GraphDiagnosticKind.EvaluationFailure, code, message)]);

    private static Graph3DEntryResult Finish(Graph3DEntry entry, long revision, IReadOnlyList<GraphDiagnostic> diagnostics, Graph3DMesh? mesh = null, Graph3DPolyline? curve = null, Graph3DVectorFieldGeometry? field = null, Graph3DContourGeometry? slice = null)
    {
        var drawn = mesh is { Triangles.Count: > 0 } || curve is { Vertices.Count: > 1 } || field is { Samples.Count: > 0 } || slice is { Segments.Count: > 0 };
        // Nothing to draw from text that parsed means no point of the domain evaluated (an unknown name, say): the entry is invalid, not empty.
        // A slice or contour level that misses the domain is a correct empty answer, not a failure.
        if (!drawn && entry.Kind is not (Graph3DEntryKind.CoordinateSlice or Graph3DEntryKind.Contour))
            return new(entry.Id, revision, Graph3DEntryState.Invalid, [new(GraphDiagnosticKind.EvaluationFailure, Graph3DEntryCodes.InvalidExpression, (diagnostics.Count > 0 ? diagnostics[0].Message : null) ?? "No point of the domain could be evaluated."), .. diagnostics]);
        return new(entry.Id, revision, Graph3DEntryState.Current, diagnostics, mesh, curve, field, slice, Color(entry, mesh, curve));
    }

    private static Graph3DColorField? Color(Graph3DEntry entry, Graph3DMesh? mesh, Graph3DPolyline? curve)
    {
        if (entry.Coloring is not { Mode: Graph3DColorMode.ByValue } coloring) return null;
        var vertices = (IReadOnlyList<Graph3DMeshVertex>?)mesh?.Vertices ?? curve?.Vertices;
        if (vertices is null) return null;
        var values = vertices.Select(v => coloring.Quantity == Graph3DColorQuantity.Height ? (double?)v.Position.Z : v.Parameter).ToArray();
        return Graph3DColorMap.Build(coloring.Quantity == Graph3DColorQuantity.Height ? "Height z" : "Value", values, coloring.Map, coloring.Minimum, coloring.Maximum);
    }

    private static Graph3DRectangularDomain Rectangle(IReadOnlyList<Graph3DDomainInterval> domains, double x0, double x1, double y0, double y1)
        => domains.Count >= 2 ? new(domains[0], domains[1]) : new(Graph3DDomainInterval.FromDoubles(x0, x1), Graph3DDomainInterval.FromDoubles(y0, y1));

    private static Graph3DBoxDomain Box(IReadOnlyList<Graph3DDomainInterval>? domains)
        => domains is { Count: 3 } ? new(domains[0], domains[1], domains[2]) : new(Graph3DDomainInterval.FromDoubles(-5, 5), Graph3DDomainInterval.FromDoubles(-5, 5), Graph3DDomainInterval.FromDoubles(-5, 5));
}

/// <summary>
/// An ordered set of independently defined 3D entries over one <see cref="Graph3DScene"/>. Each entry keeps its own definition, state and diagnostics;
/// changing, hiding, removing or breaking one never touches another's result, except that entries reading a changed or removed source become stale.
/// </summary>
public sealed class Graph3DEntryScene
{
    private readonly List<string> _order = [];
    private readonly Dictionary<string, Graph3DEntry> _entries = new(StringComparer.Ordinal);
    private readonly Dictionary<string, Graph3DEntryResult> _results = new(StringComparer.Ordinal);
    private readonly Dictionary<string, long> _revisions = new(StringComparer.Ordinal);
    private readonly Dictionary<string, double> _shared = new(StringComparer.Ordinal);
    private readonly Dictionary<string, int> _evaluations = new(StringComparer.Ordinal);
    private readonly Graph3DEntryEvaluator _evaluator;
    private int _nextId = 1;

    public Graph3DEntryScene(IMathApplicationService application, Graph3DScene? scene = null) { _evaluator = new(application); Scene = scene ?? new Graph3DScene(); }

    public Graph3DScene Scene { get; }
    public Graph3DDetailProfile? Profile { get; set; }
    public IReadOnlyList<string> Order => _order.ToArray();
    public IReadOnlyList<Graph3DEntry> Entries => [.. _order.Select(id => _entries[id])];
    public IReadOnlyDictionary<string, double> SharedParameters => new Dictionary<string, double>(_shared, StringComparer.Ordinal);
    public Graph3DEntry this[string id] => _entries[id];
    public bool Contains(string id) => _entries.ContainsKey(id);
    public Graph3DEntryResult Result(string id) => _results[id];
    /// <summary>How many times the entry has been evaluated: lets a caller check an edit re-evaluated exactly the entries it should.</summary>
    public int EvaluationCount(string id) => _evaluations.GetValueOrDefault(id);

    /// <summary>An identity no entry has, of the form entry-N.</summary>
    public string NewId() { string id; do id = $"entry-{_nextId++}"; while (_entries.ContainsKey(id)); return id; }

    public Graph3DEntry Add(Graph3DEntry entry, int? index = null)
    {
        entry.Validate();
        if (_entries.ContainsKey(entry.Id)) throw new ArgumentException($"{Graph3DEntryCodes.ConflictIdentity}: an entry with identity '{entry.Id}' already exists.");
        _entries[entry.Id] = entry;
        _order.Insert(Math.Clamp(index ?? _order.Count, 0, _order.Count), entry.Id);
        _revisions[entry.Id] = 0;
        _results[entry.Id] = new(entry.Id, 0, Graph3DEntryState.Pending, []);
        Register(entry);
        return entry;
    }

    /// <summary>Replaces the entry's definition. It becomes pending, and every entry that reads it, directly or through others, becomes stale.</summary>
    public void Update(Graph3DEntry entry)
    {
        entry.Validate();
        if (!_entries.ContainsKey(entry.Id)) throw new KeyNotFoundException($"3D entry '{entry.Id}' was not found.");
        var before = _entries[entry.Id];
        _entries[entry.Id] = entry;
        Register(entry);
        if (OnlyPresentationChanged(before, entry)) return;
        Touch(entry.Id);
        MarkDependentsStale(entry.Id);
    }

    public void Rename(string id, string? label) => Update(_entries[id] with { Presentation = _entries[id].Presentation with { Label = label } });
    public void SetVisibility(string id, bool visible) => Update(_entries[id] with { Presentation = _entries[id].Presentation with { IsVisible = visible } });
    public void SetColor(string id, string colorHex) => Update(_entries[id] with { Presentation = _entries[id].Presentation with { ColorHex = colorHex, ColorToken = null } });

    /// <summary>Removes the entry. Entries that read it stay, visible, keep their last geometry, and are reported stale.</summary>
    public bool Remove(string id)
    {
        if (!_entries.Remove(id)) return false;
        _order.Remove(id); _results.Remove(id); _revisions.Remove(id); _evaluations.Remove(id);
        Scene.Remove(id);
        MarkDependentsStale(id);
        return true;
    }

    public void Reorder(string id, int index)
    {
        if (!_order.Remove(id)) throw new KeyNotFoundException($"3D entry '{id}' was not found.");
        _order.Insert(Math.Clamp(index, 0, _order.Count), id);
    }

    /// <summary>A copy with a new identity, placed right after the original. Identical text makes two distinct entries.</summary>
    public Graph3DEntry Duplicate(string id)
    {
        var copy = _entries[id] with { Id = NewId() };
        return Add(copy, _order.IndexOf(id) + 1);
    }

    /// <summary>Sets a scene-level parameter. Exactly the entries that list it become pending; the ids returned.</summary>
    public IReadOnlySet<string> SetSharedParameter(string name, double value)
    {
        if (!Graph3DEntryEvaluator.IsParameterName(name) || !double.IsFinite(value)) throw new ArgumentException("A shared parameter needs an identifier name and a finite value.");
        _shared[name] = value;
        var users = _order.Where(id => _entries[id].SharedParameters?.Contains(name) == true).ToHashSet(StringComparer.Ordinal);
        foreach (var user in users) { Touch(user); MarkDependentsStale(user); }
        return users;
    }

    /// <summary>The entries that read the shared parameter.</summary>
    public IReadOnlyList<string> UsersOf(string name) => [.. _order.Where(id => _entries[id].SharedParameters?.Contains(name) == true)];

    /// <summary>Evaluates every pending or stale entry, sources before the entries that read them; the ids evaluated, in that order.</summary>
    public IReadOnlyList<string> Evaluate(CancellationToken cancellationToken = default)
    {
        var done = new List<string>();
        var visiting = new HashSet<string>(StringComparer.Ordinal);
        void Visit(string id)
        {
            if (!_entries.TryGetValue(id, out var entry) || !visiting.Add(id)) return;
            if (entry.SourceEntryId is { } source && _entries.ContainsKey(source)) Visit(source);
            var state = _results[id].State;
            if (state == Graph3DEntryState.Stale && entry.SourceEntryId is { } gone && !_entries.ContainsKey(gone)) return;
            if (state is not (Graph3DEntryState.Pending or Graph3DEntryState.Stale) || done.Contains(id)) return;
            cancellationToken.ThrowIfCancellationRequested();
            EvaluateOne(entry);
            done.Add(id);
        }
        foreach (var id in _order.ToArray()) Visit(id);
        return done;
    }

    /// <summary>Marks every entry pending and evaluates them all, as after a document is opened.</summary>
    public IReadOnlyList<string> EvaluateAll(CancellationToken cancellationToken = default)
    {
        foreach (var id in _order)
            if (!(_entries[id].SourceEntryId is { } source && !_entries.ContainsKey(source))) _results[id] = _results[id] with { State = Graph3DEntryState.Pending };
        return Evaluate(cancellationToken);
    }

    public Graph3DEntryProbe Probe(string entryId, double x, double y) => _evaluator.Probe(_entries[entryId], x, y, Bindings(_entries[entryId]));

    /// <summary>The points that frame the scene: every visible entry's geometry, and hidden ones only when asked.</summary>
    public IEnumerable<Graph3DPoint> FitPoints(bool includeHidden = false)
        => _order.Where(id => includeHidden || _entries[id].IsVisible).SelectMany(id => _results[id].Points());

    /// <summary>The camera framing the visible entries; with nothing to frame, the given camera (or a default one), which is always valid.</summary>
    public Graph3DCamera Fit(Graph3DCamera? camera = null, bool includeHidden = false)
    {
        var start = (camera ?? new Graph3DCamera()).Validate();
        var points = FitPoints(includeHidden).ToArray();
        return points.Length == 0 ? start : start.FitToPoints(points).Validate();
    }

    /// <summary>Adds entries from elsewhere. An identity already in use gets a new one, recorded in the mapping with a conflict diagnostic; nothing is overwritten.
    /// Slices among the imported entries follow their source's new identity.</summary>
    public Graph3DEntryImport Import(IEnumerable<Graph3DEntry> entries)
    {
        var incoming = entries.ToArray();
        var mapping = new Dictionary<string, string>(StringComparer.Ordinal);
        var diagnostics = new List<GraphDiagnostic>();
        foreach (var entry in incoming)
        {
            if (!_entries.ContainsKey(entry.Id) && !mapping.ContainsValue(entry.Id) && !mapping.ContainsKey(entry.Id)) { mapping[entry.Id] = entry.Id; continue; }
            var fresh = NewId();
            while (incoming.Any(e => e.Id == fresh)) fresh = NewId();
            mapping[entry.Id] = fresh;
            diagnostics.Add(new(GraphDiagnosticKind.UnsupportedValue, Graph3DEntryCodes.ConflictIdentity, $"An imported entry's identity '{entry.Id}' was already in use, so it was given '{fresh}'."));
        }
        foreach (var entry in incoming)
            Add(entry with { Id = mapping[entry.Id], SourceEntryId = entry.SourceEntryId is { } s && mapping.TryGetValue(s, out var moved) ? moved : entry.SourceEntryId });
        return new(mapping, diagnostics);
    }

    public Graph3DEntryDocument Capture()
        => new([.. Entries], new Dictionary<string, double>(_shared, StringComparer.Ordinal), _order.ToDictionary(id => id, id => new Graph3DEntryStatus(_results[id].State, _results[id].Diagnostics, _revisions[id]), StringComparer.Ordinal));

    /// <summary>Replaces the entries with the document's, keeping their order, identities, states and diagnostics. Geometry is not stored; evaluate to draw.</summary>
    public void Restore(Graph3DEntryDocument? document)
    {
        foreach (var id in _order.ToArray()) Scene.Remove(id);
        _order.Clear(); _entries.Clear(); _results.Clear(); _revisions.Clear(); _shared.Clear(); _evaluations.Clear();
        if (document is null) return;
        foreach (var (name, value) in document.SharedParameters ?? new Dictionary<string, double>()) _shared[name] = value;
        foreach (var entry in document.Entries)
        {
            Add(entry);
            if (document.Statuses?.TryGetValue(entry.Id, out var status) == true) { _revisions[entry.Id] = status.Revision; _results[entry.Id] = new(entry.Id, status.Revision, status.State, status.Diagnostics); }
            if (int.TryParse(entry.Id.StartsWith("entry-", StringComparison.Ordinal) ? entry.Id[6..] : null, NumberStyles.None, CultureInfo.InvariantCulture, out var n)) _nextId = Math.Max(_nextId, n + 1);
        }
    }

    public Graph3DWorkspaceState CaptureWorkspace() => Scene.Capture() with { Entries = Capture() };
    public void RestoreWorkspace(Graph3DWorkspaceState state) { Scene.Restore(state); var document = state.Entries; foreach (var entry in document?.Entries ?? []) Scene.Remove(entry.Id); Restore(document); }

    private void EvaluateOne(Graph3DEntry entry)
    {
        var revision = _revisions[entry.Id];
        var bindings = Bindings(entry);
        var missing = (entry.SharedParameters ?? []).Where(name => !_shared.ContainsKey(name)).ToArray();
        Graph3DEntryResult result;
        if (missing.Length > 0)
            result = new(entry.Id, revision, Graph3DEntryState.Invalid, [new(GraphDiagnosticKind.EvaluationFailure, Graph3DEntryCodes.InvalidExpression, $"The shared parameter{(missing.Length == 1 ? "" : "s")} {string.Join(", ", missing)} {(missing.Length == 1 ? "has" : "have")} no value in this scene.")]);
        else
        {
            result = _evaluator.Evaluate(entry, revision, bindings, id => _entries.GetValueOrDefault(id), Profile);
            // A slice whose source is gone keeps what it last drew.
            if (result.State == Graph3DEntryState.Stale && _results.TryGetValue(entry.Id, out var previous)) result = previous with { State = Graph3DEntryState.Stale, Diagnostics = result.Diagnostics };
        }
        _results[entry.Id] = result;
        _evaluations[entry.Id] = EvaluationCount(entry.Id) + 1;
    }

    private Dictionary<string, double> Bindings(Graph3DEntry entry)
    {
        var bindings = new Dictionary<string, double>(StringComparer.Ordinal);
        foreach (var name in entry.SharedParameters ?? []) if (_shared.TryGetValue(name, out var value)) bindings[name] = value;
        foreach (var (name, value) in entry.Parameters ?? new Dictionary<string, double>()) bindings[name] = value;
        return bindings;
    }

    private void Touch(string id)
    {
        _revisions[id]++;
        _results[id] = _results[id] with { State = Graph3DEntryState.Pending };
        if (Scene.Objects.ContainsKey(id)) Scene.ChangeSource(id);
    }

    private void MarkDependentsStale(string sourceId)
    {
        var pending = new Queue<string>([sourceId]);
        var seen = new HashSet<string>(StringComparer.Ordinal) { sourceId };
        while (pending.Count > 0)
        {
            var current = pending.Dequeue();
            foreach (var id in _order.Where(id => _entries[id].SourceEntryId == current && seen.Add(id)))
            {
                var source = _entries[id].SourceEntryId!;
                _results[id] = _results[id] with { State = Graph3DEntryState.Stale, Diagnostics = [Graph3DEntryEvaluator.Stale(source)] };
                pending.Enqueue(id);
            }
        }
    }

    private void Register(Graph3DEntry entry)
    {
        var kind = entry.Kind switch
        {
            Graph3DEntryKind.ParametricCurve or Graph3DEntryKind.Contour => Graph3DSceneObjectKind.Curve,
            Graph3DEntryKind.PointCloud => Graph3DSceneObjectKind.PointCloud,
            Graph3DEntryKind.Plane => Graph3DSceneObjectKind.Plane,
            Graph3DEntryKind.Call => Graph3DSceneObjectKind.Analysis,
            Graph3DEntryKind.VectorField => Graph3DSceneObjectKind.Field,
            Graph3DEntryKind.CoordinateSlice => Graph3DSceneObjectKind.Slice,
            _ => Graph3DSceneObjectKind.Surface,
        };
        Scene.Add(new Graph3DSceneObjectContract(entry.Id, kind, _revisions.GetValueOrDefault(entry.Id), entry.Dependencies, IsImplemented: true));
    }

    private static bool OnlyPresentationChanged(Graph3DEntry before, Graph3DEntry after)
        => before with { Presentation = after.Presentation } == after;
}
