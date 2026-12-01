using System.Collections.Immutable;
using System.Globalization;
using System.Text;
using System.Text.Json;
using VoltaMathEngine.Graphing;
using VoltaMathEngine.NumericalMethods;

namespace VoltaMathEngine.Multivariable.Streamlines;

public enum HandoffConsumer { Graph2D, Graph3D, Trajectories }

public sealed record HandoffLine(ImmutableArray<double[]> Points, ImmutableArray<double> Parameters, string StopReason, string? BackwardStopReason, string Status,
    string? ScalarKind, ImmutableArray<double> Scalars);

/// <summary>
/// What a streamline result hands to a consumer: the polylines in field coordinates with their parameters, stop reasons and statuses, the
/// tolerances, the field's identity, per-point scalars, and the record's status, which is never stronger than its weakest line. No consumer may
/// treat any of it as exact: every line is numerical. A line cut short by a resource limit is passed with that status, never trimmed silently.
/// Trajectories take the lines only because a steady field is an autonomous system. Rendering and styling are the consumer's.
/// </summary>
public sealed record StreamlineHandoff(
    HandoffConsumer Consumer,
    string FieldIdentity,
    int Dimension,
    ImmutableArray<HandoffLine> Lines,
    string Status,
    NumericalTolerance Tolerance,
    string? Units,
    string? Diagnostic)
{
    public const string Format = "volta-streamline-handoff";
    public const int Version = 1;
    public const string ExactConsumers = "none";

    public static StreamlineHandoff Build(StreamField field, IReadOnlyList<FieldLine> lines, HandoffConsumer consumer, IReadOnlyList<LineScalarResult?>? scalars = null, string? units = null)
    {
        StreamlineHandoff Refuse(string status, string message) => new(consumer, field.Identity, field.Dimension, [], status, StopRules.DefaultTolerance, units, $"{status}: {message}");
        if (lines.Count == 0) return Refuse(StreamlineStatus.Seed, "there are no lines to hand over.");
        if (lines.FirstOrDefault(l => StreamlineStatus.IsRefusal(l.Status)) is { } refused)
            return Refuse(refused.Status, "a refused line is not passed on: " + (refused.Diagnostic ?? refused.Status));
        if (lines.Any(l => l.Dimension != field.Dimension)) return Refuse(StreamlineStatus.Dimension, "every line must have the field's dimension.");
        if (consumer == HandoffConsumer.Graph2D && field.Dimension != 2) return Refuse(StreamlineStatus.Dimension, "the 2D graph takes planar lines only.");
        if (scalars is not null && scalars.Count != lines.Count) return Refuse(StreamlineStatus.Form, "give one scalar result per line, or none.");
        var status = StreamlineStatus.Numerical;
        var built = ImmutableArray.CreateBuilder<HandoffLine>();
        for (var i = 0; i < lines.Count; i++)
        {
            var line = lines[i];
            status = StreamlineStatus.Weakest(status, line.Status);
            var scalar = scalars?[i];
            built.Add(new(line.Points, line.Parameters, line.StopReason, line.BackwardStopReason, line.Status, scalar?.Kind.ToString().ToLowerInvariant(), scalar?.Values ?? []));
        }
        var tolerance = lines[0].Tolerance;
        return new(consumer, field.Identity, field.Dimension, built.ToImmutable(), status, tolerance, units, null);
    }

    /// <summary>The lines as 2D graph samples, each line starting a new segment.</summary>
    public IReadOnlyList<GraphPathSample> ToGraph2D()
    {
        if (Dimension != 2) throw new InvalidOperationException("The 2D graph takes planar lines only.");
        var samples = new List<GraphPathSample>();
        foreach (var line in Lines)
            for (var i = 0; i < line.Points.Length; i++)
                samples.Add(new(line.Parameters[i], new GraphCoordinate(line.Points[i][0], line.Points[i][1]), SourceValue: line.Scalars.IsDefaultOrEmpty ? null : line.Scalars[i], IsSegmentBreak: i == 0));
        return samples;
    }

    /// <summary>The lines as one 3D polyline with a segment per line; planar lines lie in z = 0.</summary>
    public Graph3DPolyline ToGraph3D(long revision = 0)
    {
        var segments = new List<IReadOnlyList<Graph3DMeshVertex>>();
        foreach (var line in Lines)
            segments.Add([.. line.Points.Select((p, i) => new Graph3DMeshVertex(new(p[0], p[1], p.Length == 3 ? p[2] : 0), Parameter: line.Parameters[i], SourceId: "streamline"))]);
        var diagnostics = Lines.Where(static l => l.Status == StreamlineStatus.ResourceLimited)
            .Select(static l => new GraphDiagnostic(GraphDiagnosticKind.BudgetExhausted, "streamline.resource-limited", "This line was cut short by a resource limit.")).ToList();
        return new([.. segments.SelectMany(static s => s)], diagnostics, revision, segments);
    }

    /// <summary>Each line as a trajectory of the autonomous system x' = v(x), with its status and stop reason in the note.</summary>
    public IReadOnlyList<OdeTrajectoryResult> ToTrajectories(long revision = 0)
    {
        if (Consumer != HandoffConsumer.Trajectories) throw new InvalidOperationException("This record was not built for trajectories.");
        return [.. Lines.Select(l => new OdeTrajectoryResult(
            new Graph3DPolyline([.. l.Points.Select((p, i) => new Graph3DMeshVertex(new(p[0], p[1], p.Length == 3 ? p[2] : 0), Parameter: l.Parameters[i], SourceId: "streamline"))], [], revision),
            null, $"A {l.Status} streamline of a steady field, stopped by {l.StopReason}{(l.BackwardStopReason is { } b ? $" forward and {b} backward" : "")}."))];
    }

    // ---- record ----------------------------------------------------------------------------------------------------------------------------------

    public string Serialize()
    {
        using var stream = new MemoryStream();
        using (var writer = new Utf8JsonWriter(stream, new JsonWriterOptions { Encoder = System.Text.Encodings.Web.JavaScriptEncoder.UnsafeRelaxedJsonEscaping }))
        {
            writer.WriteStartObject();
            writer.WriteString("format", Format);
            writer.WriteNumber("version", Version);
            writer.WriteString("consumer", Consumer.ToString());
            writer.WriteString("field", FieldIdentity);
            writer.WriteNumber("dimension", Dimension);
            writer.WriteString("status", Status);
            writer.WriteString("exactConsumers", ExactConsumers);
            writer.WriteString("absoluteTolerance", D(Tolerance.Absolute));
            writer.WriteString("relativeTolerance", D(Tolerance.Relative));
            if (Units is not null) writer.WriteString("units", Units);
            writer.WriteStartArray("lines");
            foreach (var line in Lines)
            {
                writer.WriteStartObject();
                writer.WriteString("status", line.Status);
                writer.WriteString("stop", line.StopReason);
                if (line.BackwardStopReason is not null) writer.WriteString("backwardStop", line.BackwardStopReason);
                writer.WriteStartArray("parameters");
                foreach (var p in line.Parameters) writer.WriteStringValue(D(p));
                writer.WriteEndArray();
                writer.WriteStartArray("points");
                foreach (var p in line.Points)
                {
                    writer.WriteStartArray();
                    foreach (var c in p) writer.WriteStringValue(D(c));
                    writer.WriteEndArray();
                }
                writer.WriteEndArray();
                if (line.ScalarKind is not null)
                {
                    writer.WriteString("scalarKind", line.ScalarKind);
                    writer.WriteStartArray("scalars");
                    foreach (var s in line.Scalars) writer.WriteStringValue(D(s));
                    writer.WriteEndArray();
                }
                writer.WriteEndObject();
            }
            writer.WriteEndArray();
            writer.WriteEndObject();
        }
        return Encoding.UTF8.GetString(stream.ToArray());
    }

    public sealed record ParseResult(StreamlineHandoff? Record, string Status, string? Diagnostic);

    private static readonly string[] Required = ["format", "version", "consumer", "field", "dimension", "status", "absoluteTolerance", "relativeTolerance", "lines"];
    private static readonly string[] RequiredLine = ["status", "stop", "parameters", "points"];

    public static ParseResult Parse(string text)
    {
        JsonDocument document;
        try { document = JsonDocument.Parse(text); }
        catch (JsonException ex) { return new(null, StreamlineStatus.ParseError, ex.Message); }
        using (document)
        {
            try
            {
                var root = document.RootElement;
                if (root.ValueKind != JsonValueKind.Object) return new(null, StreamlineStatus.ParseError, "The record must be a JSON object.");
                foreach (var name in Required)
                    if (!root.TryGetProperty(name, out _)) return new(null, StreamlineStatus.MissingField, $"{StreamlineStatus.MissingField}: the record has no \"{name}\".");
                if (root.GetProperty("format").GetString() != Format) return new(null, StreamlineStatus.ParseError, "The format name is not a streamline handoff record.");
                if (root.GetProperty("version").GetInt32() != Version) return new(null, StreamlineStatus.ParseError, $"Only version {Version} is read.");
                if (!Enum.TryParse<HandoffConsumer>(root.GetProperty("consumer").GetString(), out var consumer)) return new(null, StreamlineStatus.ParseError, "The consumer is not known.");
                var dimension = root.GetProperty("dimension").GetInt32();
                var tolerance = new NumericalTolerance(P(root.GetProperty("absoluteTolerance")), P(root.GetProperty("relativeTolerance")));
                var lines = ImmutableArray.CreateBuilder<HandoffLine>();
                foreach (var element in root.GetProperty("lines").EnumerateArray())
                {
                    foreach (var name in RequiredLine)
                        if (!element.TryGetProperty(name, out _)) return new(null, StreamlineStatus.MissingField, $"{StreamlineStatus.MissingField}: a line has no \"{name}\".");
                    var parameters = element.GetProperty("parameters").EnumerateArray().Select(P).ToImmutableArray();
                    var points = element.GetProperty("points").EnumerateArray().Select(p => p.EnumerateArray().Select(P).ToArray()).ToImmutableArray();
                    if (points.Length != parameters.Length || points.Any(p => p.Length != dimension)) return new(null, StreamlineStatus.ParseError, "A line's points and parameters do not match.");
                    var kind = element.TryGetProperty("scalarKind", out var k) ? k.GetString() : null;
                    var scalars = element.TryGetProperty("scalars", out var s) ? s.EnumerateArray().Select(P).ToImmutableArray() : [];
                    lines.Add(new(points, parameters, element.GetProperty("stop").GetString()!, element.TryGetProperty("backwardStop", out var b) ? b.GetString() : null,
                        element.GetProperty("status").GetString()!, kind, scalars));
                }
                var units = root.TryGetProperty("units", out var u) ? u.GetString() : null;
                return new(new(consumer, root.GetProperty("field").GetString()!, dimension, lines.ToImmutable(), root.GetProperty("status").GetString()!, tolerance, units, null), root.GetProperty("status").GetString()!, null);
            }
            catch (Exception ex) when (ex is InvalidOperationException or FormatException or KeyNotFoundException)
            {
                return new(null, StreamlineStatus.ParseError, ex.Message);
            }
        }
    }

    private static string D(double value) => value.ToString("R", CultureInfo.InvariantCulture);

    private static double P(JsonElement element)
        => element.ValueKind == JsonValueKind.String && double.TryParse(element.GetString(), NumberStyles.Float, CultureInfo.InvariantCulture, out var d)
            ? d : throw new FormatException("A number in the record is not readable.");
}
