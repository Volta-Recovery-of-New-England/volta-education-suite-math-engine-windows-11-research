using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using System.Text;
using System.Text.Json;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.NumericalMethods;

public enum LpValueKind { Exact, Float, PositiveInfinity, NegativeInfinity }

/// <summary>One number in a report: an exact rational, a double, or an explicit infinity (never a large stand-in number).</summary>
public sealed record LpValue(LpValueKind Kind, Rational ExactValue = default, double FloatValue = 0)
{
    public static LpValue Of(Rational value) => new(LpValueKind.Exact, value);
    public static LpValue Of(double value) => double.IsPositiveInfinity(value) ? new(LpValueKind.PositiveInfinity) : double.IsNegativeInfinity(value) ? new(LpValueKind.NegativeInfinity) : new(LpValueKind.Float, default, value);
    public static LpValue Lower(Rational? value) => value is { } v ? Of(v) : new(LpValueKind.NegativeInfinity);
    public static LpValue Upper(Rational? value) => value is { } v ? Of(v) : new(LpValueKind.PositiveInfinity);

    /// <summary>"7/2" for an exact value, "f:0.1" for a double in its shortest round-trip form, "+inf" and "-inf" for the infinities.</summary>
    public string Encode() => Kind switch
    {
        LpValueKind.Exact => ExactValue.ToString(),
        LpValueKind.Float => "f:" + FloatValue.ToString("R", CultureInfo.InvariantCulture),
        LpValueKind.PositiveInfinity => "+inf",
        _ => "-inf",
    };

    public static bool TryDecode(string text, out LpValue value)
    {
        value = new(LpValueKind.PositiveInfinity);
        if (text == "+inf") return true;
        if (text == "-inf") { value = new(LpValueKind.NegativeInfinity); return true; }
        if (text.StartsWith("f:", StringComparison.Ordinal))
        {
            if (!double.TryParse(text.AsSpan(2), NumberStyles.Float, CultureInfo.InvariantCulture, out var d) || !double.IsFinite(d)) return false;
            value = new(LpValueKind.Float, default, d);
            return true;
        }
        var slash = text.IndexOf('/');
        var numeratorText = slash < 0 ? text : text[..slash];
        var denominatorText = slash < 0 ? "1" : text[(slash + 1)..];
        if (!BigInteger.TryParse(numeratorText, NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out var numerator)
            || !BigInteger.TryParse(denominatorText, NumberStyles.None, CultureInfo.InvariantCulture, out var denominator) || denominator.IsZero) return false;
        value = Of(new Rational(numerator, denominator));
        return true;
    }

    public bool Equals(LpValue? other) => other is not null && other.Kind == Kind && (Kind switch
    {
        LpValueKind.Exact => other.ExactValue == ExactValue,
        LpValueKind.Float => other.FloatValue.Equals(FloatValue),
        _ => true,
    });

    public override int GetHashCode() => HashCode.Combine(Kind, Kind == LpValueKind.Exact ? ExactValue.GetHashCode() : Kind == LpValueKind.Float ? FloatValue.GetHashCode() : 0);
}

/// <summary>A named field with its own status: a list of values, or a list of [lower, upper] intervals.</summary>
public sealed record LpReportField(string Name, string Status, ImmutableArray<LpValue> Values, bool Intervals)
{
    public bool Equals(LpReportField? other) => other is not null && other.Name == Name && other.Status == Status && other.Intervals == Intervals && other.Values.SequenceEqual(Values);
    public override int GetHashCode() => HashCode.Combine(Name, Status, Intervals, Values.Length);
}

/// <summary>The whole LP sensitivity record. Every field keeps its status, and the record keeps the sign convention and the tolerance.</summary>
public sealed record LpReport(string Status, string SignConvention, LpValue Tolerance, string Classification, ImmutableArray<LpReportField> Fields)
{
    public LpReportField? Field(string name) => Fields.FirstOrDefault(f => f.Name == name);

    public bool Equals(LpReport? other) => other is not null && other.Status == Status && other.SignConvention == SignConvention && other.Tolerance.Equals(Tolerance)
        && other.Classification == Classification && other.Fields.SequenceEqual(Fields);

    public override int GetHashCode() => HashCode.Combine(Status, Classification, Fields.Length);
}

public sealed record LpReportParse(LpReport? Report, string Status, string? Diagnostic);

/// <summary>
/// Serializes the LP sensitivity record as JSON with stable field names. Exact values are fractions, doubles are their shortest round-trip decimal
/// marked "f:", and infinite range ends are "+inf" or "-inf". Parsing the text gives back the same record.
/// </summary>
public static class LpReportSerializer
{
    public const string Format = "volta-lp-sensitivity-report";
    public const int Version = 1;
    public static readonly ImmutableArray<string> RequiredFields = ["x", "objective", "y", "reducedCosts", "slacks", "rhsRanges", "objectiveRanges", "shadowPriceSlopes"];

    /// <summary>Assembles the record from an analysis. The record is refused when there is no optimum, and validated against the optimality report of the solver's own pair.</summary>
    public static LpReport Build(LpAnalysis analysis)
    {
        if (!analysis.HasBasis) throw new InvalidOperationException(analysis.Diagnostic ?? "There is no optimal basis to report.");
        var problem = analysis.Problem;
        var verdict = LpDuality.Optimality(problem, analysis.X, analysis.Y, Rational.Zero);
        var prices = LpDuality.ShadowPrices(analysis);
        var degeneracy = LpDuality.Degeneracy(analysis, prices);
        var rhs = LpDuality.RhsRanges(analysis);
        var objective = LpDuality.ObjectiveRanges(analysis);
        var exact = verdict.Verdict == LpReportStatus.Optimal && verdict.Status == LpReportStatus.Certified ? LpReportStatus.Exact : LpReportStatus.Unverified;
        var basisStatus = degeneracy.PrimalDegenerate ? LpReportStatus.BasisDependent : exact;
        // With alternative optima the reported vertex is one of several, so x and the objective ranges belong to the vertex the solver chose.
        var vertexStatus = degeneracy.AlternativeOptimaProved ? LpReportStatus.BasisDependent : exact;
        return new(
            analysis.Status,
            LpDuality.SignConvention,
            LpValue.Of(Rational.Zero),
            degeneracy.Classification,
            [
                new("x", vertexStatus, [.. analysis.X.Select(LpValue.Of)], false),
                new("objective", exact, [LpValue.Of(analysis.Value)], false),
                new("y", basisStatus, [.. analysis.Y.Select(LpValue.Of)], false),
                new("reducedCosts", basisStatus, [.. LpDuality.ReducedCosts(problem, analysis.Y).Select(LpValue.Of)], false),
                new("slacks", exact, [.. analysis.Slacks.Select(LpValue.Of)], false),
                new("rhsRanges", rhs.Any(static r => r.Status == LpReportStatus.BasisDependent) || degeneracy.PrimalDegenerate ? LpReportStatus.BasisDependent : exact, [.. rhs.SelectMany(static r => new[] { LpValue.Lower(r.Range.Lower), LpValue.Upper(r.Range.Upper) })], true),
                new("objectiveRanges", degeneracy.AlternativeOptimaProved ? LpReportStatus.BasisDependent : basisStatus, [.. objective.SelectMany(static r => new[] { LpValue.Lower(r.Range.Lower), LpValue.Upper(r.Range.Upper) })], true),
                new("shadowPriceSlopes", prices.Any(static p => p.Status == LpReportStatus.OneSided) ? LpReportStatus.OneSided : prices.Any(static p => p.Status == LpReportStatus.Unverified) ? LpReportStatus.Unverified : exact,
                    [.. prices.SelectMany(static p => new[] { LpValue.Upper(p.LeftSlope), LpValue.Lower(p.RightSlope) })], true),
            ]);
    }

    public static string Serialize(LpReport report)
    {
        using var stream = new MemoryStream();
        using (var writer = new Utf8JsonWriter(stream, new JsonWriterOptions { Indented = false, Encoder = System.Text.Encodings.Web.JavaScriptEncoder.UnsafeRelaxedJsonEscaping }))
        {
            writer.WriteStartObject();
            writer.WriteString("format", Format);
            writer.WriteNumber("version", Version);
            writer.WriteString("status", report.Status);
            writer.WriteString("signConvention", report.SignConvention);
            writer.WriteString("tolerance", report.Tolerance.Encode());
            writer.WriteString("classification", report.Classification);
            writer.WriteStartObject("fields");
            foreach (var field in report.Fields)
            {
                writer.WriteStartObject(field.Name);
                writer.WriteString("status", field.Status);
                if (field.Intervals)
                {
                    writer.WriteStartArray("intervals");
                    for (var k = 0; k + 1 < field.Values.Length; k += 2)
                    {
                        writer.WriteStartArray();
                        writer.WriteStringValue(field.Values[k].Encode());
                        writer.WriteStringValue(field.Values[k + 1].Encode());
                        writer.WriteEndArray();
                    }
                    writer.WriteEndArray();
                }
                else
                {
                    writer.WriteStartArray("values");
                    foreach (var value in field.Values) writer.WriteStringValue(value.Encode());
                    writer.WriteEndArray();
                }
                writer.WriteEndObject();
            }
            writer.WriteEndObject();
            writer.WriteEndObject();
        }
        return Encoding.UTF8.GetString(stream.ToArray());
    }

    public static LpReportParse Parse(string text)
    {
        JsonDocument document;
        try { document = JsonDocument.Parse(text); }
        catch (JsonException ex) { return new(null, LpReportStatus.ParseError, ex.Message); }
        using (document)
        {
            var root = document.RootElement;
            if (root.ValueKind != JsonValueKind.Object) return new(null, LpReportStatus.ParseError, "The record must be a JSON object.");
            foreach (var name in new[] { "format", "status", "signConvention", "tolerance", "classification", "fields" })
                if (!root.TryGetProperty(name, out _)) return new(null, LpReportStatus.MissingField, $"The record has no \"{name}\".");
            if (root.GetProperty("format").GetString() != Format) return new(null, LpReportStatus.ParseError, "The format name is not an LP sensitivity report.");
            if (!LpValue.TryDecode(root.GetProperty("tolerance").GetString() ?? "", out var tolerance)) return new(null, LpReportStatus.ParseError, "The tolerance is not a value.");
            var fieldsElement = root.GetProperty("fields");
            if (fieldsElement.ValueKind != JsonValueKind.Object) return new(null, LpReportStatus.ParseError, "\"fields\" must be an object.");
            var fields = new List<LpReportField>();
            foreach (var property in fieldsElement.EnumerateObject())
            {
                var element = property.Value;
                if (element.ValueKind != JsonValueKind.Object || !element.TryGetProperty("status", out var status) || status.ValueKind != JsonValueKind.String)
                    return new(null, LpReportStatus.MissingField, $"The field \"{property.Name}\" has no status.");
                var values = new List<LpValue>();
                bool intervals;
                if (element.TryGetProperty("intervals", out var pairs))
                {
                    intervals = true;
                    if (pairs.ValueKind != JsonValueKind.Array) return new(null, LpReportStatus.ParseError, $"\"{property.Name}\" intervals must be an array.");
                    foreach (var pair in pairs.EnumerateArray())
                    {
                        if (pair.ValueKind != JsonValueKind.Array || pair.GetArrayLength() != 2) return new(null, LpReportStatus.ParseError, $"Every interval in \"{property.Name}\" needs two ends.");
                        foreach (var end in pair.EnumerateArray())
                        {
                            if (end.ValueKind != JsonValueKind.String || !LpValue.TryDecode(end.GetString()!, out var v)) return new(null, LpReportStatus.ParseError, $"\"{property.Name}\" holds a value that is not a number.");
                            values.Add(v);
                        }
                    }
                }
                else if (element.TryGetProperty("values", out var list))
                {
                    intervals = false;
                    if (list.ValueKind != JsonValueKind.Array) return new(null, LpReportStatus.ParseError, $"\"{property.Name}\" values must be an array.");
                    foreach (var item in list.EnumerateArray())
                    {
                        if (item.ValueKind != JsonValueKind.String || !LpValue.TryDecode(item.GetString()!, out var v)) return new(null, LpReportStatus.ParseError, $"\"{property.Name}\" holds a value that is not a number.");
                        values.Add(v);
                    }
                }
                else return new(null, LpReportStatus.MissingField, $"The field \"{property.Name}\" has neither values nor intervals.");
                fields.Add(new(property.Name, status.GetString()!, [.. values], intervals));
            }
            foreach (var required in RequiredFields)
                if (fields.All(f => f.Name != required)) return new(null, LpReportStatus.MissingField, $"The record has no \"{required}\" field.");
            var report = new LpReport(root.GetProperty("status").GetString() ?? "", root.GetProperty("signConvention").GetString() ?? "", tolerance, root.GetProperty("classification").GetString() ?? "", [.. fields]);
            return new(report, LpReportStatus.Exact, null);
        }
    }

    /// <summary>A plain table for people: one line per variable and per row, with the sign convention stated.</summary>
    public static string Table(LpAnalysis analysis)
    {
        var report = Build(analysis);
        var problem = analysis.Problem;
        var objectiveRanges = LpDuality.ObjectiveRanges(analysis);
        var rhsRanges = LpDuality.RhsRanges(analysis);
        var lines = new List<string> { $"optimal value {analysis.Value} ({report.Field("objective")!.Status}); {report.Classification}" };
        for (var j = 0; j < problem.Variables; j++)
            lines.Add($"x{j + 1} = {analysis.X[j]}, reduced cost {LpDuality.ReducedCosts(problem, analysis.Y)[j]}, c{j + 1} range {objectiveRanges[j].Range}");
        for (var i = 0; i < problem.Rows; i++)
            lines.Add($"row {i + 1}: slack {analysis.Slacks[i]}, y{i + 1} = {analysis.Y[i]}, b{i + 1} range {rhsRanges[i].Range}");
        lines.Add("convention: " + LpDuality.SignConvention);
        return string.Join("; ", lines);
    }
}
