using System.Globalization;
using System.Text.Json;
using VoltaMathEngine.Application;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Statistics;

public sealed class StatisticsWorkspaceAdapter
{
    private const string DocumentType = "statistics-dataset";
    private readonly JsonSerializerOptions _json = new(JsonSerializerDefaults.General);

    public MathDocument CreateDocument(StatisticalDataset dataset, DocumentIdentity? documentId = null)
    {
        ArgumentNullException.ThrowIfNull(dataset);
        var metadata = new DocumentMetadata(dataset.Metadata.Name, DateTimeOffset.UtcNow, DateTimeOffset.UtcNow, DocumentType, dataset.Metadata.Description);
        return new(documentId ?? DocumentIdentity.Create(), metadata, JsonSerializer.Serialize(ToStorage(dataset), _json));
    }

    public StatisticalDataset ReadDocument(MathDocument document)
    {
        ArgumentNullException.ThrowIfNull(document); document.Validate();
        if (!StringComparer.Ordinal.Equals(document.Metadata.Type, DocumentType)) throw new ArgumentException("The document is not a statistical dataset document.");
        try { var storage = JsonSerializer.Deserialize<DatasetStorage>(document.CanonicalContent, _json) ?? throw new ArgumentException("The statistical dataset document is empty."); return FromStorage(storage); }
        catch (JsonException exception) { throw new ArgumentException("The statistical dataset document is invalid.", exception); }
    }

    private static DatasetStorage ToStorage(StatisticalDataset dataset) => new(dataset.Id.ToString(), dataset.Version, dataset.Metadata.Name, dataset.Metadata.Description, dataset.Metadata.Source,
        dataset.Columns.Select(column => new ColumnStorage(column.Id.ToString(), column.Name, column.Type, column.Role, column.Description, column.SourceExpression, column.SourceDependencies?.Select(item => item.ToString()).ToArray())).ToArray(),
        dataset.Rows.Select(row => new RowStorage(row.Id.ToString(), row.Values.ToDictionary(item => item.Key.ToString(), item => ToValue(item.Value), StringComparer.Ordinal))).ToArray());

    private static StatisticalDataset FromStorage(DatasetStorage storage)
    {
        var columns = storage.Columns.Select(column => new DatasetColumn(DatasetColumnIdentity.Parse(column.Id), column.Name, column.Type, column.Role, column.Description, column.SourceExpression, column.SourceDependencies?.Select(DatasetColumnIdentity.Parse).ToHashSet())).ToArray();
        var rows = storage.Rows.Select(row => new DatasetRow(DatasetRowIdentity.Parse(row.Id), row.Values.ToDictionary(item => DatasetColumnIdentity.Parse(item.Key), item => FromValue(item.Value)))).ToArray();
        return new(DatasetIdentity.Parse(storage.Id), storage.Version, new(storage.Name, storage.Description, storage.Source), columns, rows);
    }

    private static ValueStorage ToValue(DatasetValue value) => value.Kind switch
    {
        DatasetValueKind.Missing => new("missing", null, null, null),
        DatasetValueKind.Text => new("text", value.Text, null, null),
        DatasetValueKind.Boolean => new("boolean", null, value.Boolean.ToString(), null),
        DatasetValueKind.Date => new("date", value.Date!.Value.ToString("O", CultureInfo.InvariantCulture), null, null),
        DatasetValueKind.Numeric => new("numeric", value.Number!.ToString(), null, value.Number.Kind.ToString()),
        _ => throw new ArgumentException("Dataset value kind is unsupported.")
    };

    private static DatasetValue FromValue(ValueStorage value) => value.Kind switch
    {
        "missing" => DatasetValue.Missing,
        "text" => DatasetValue.TextValue(value.Text ?? string.Empty),
        "boolean" when bool.TryParse(value.Boolean, out var boolean) => DatasetValue.BooleanValue(boolean),
        "date" when DateTimeOffset.TryParse(value.Text, CultureInfo.InvariantCulture, DateTimeStyles.RoundtripKind, out var date) => DatasetValue.DateValue(date),
        "numeric" => DatasetValue.Numeric(ParseNumeric(value.Text ?? string.Empty, value.NumericKind)),
        _ => throw new ArgumentException("Dataset value storage is invalid.")
    };

    private static NumericValue ParseNumeric(string value, string? kind)
    {
        if (StringComparer.Ordinal.Equals(kind, NumericKind.Integer.ToString()) && System.Numerics.BigInteger.TryParse(value, out var integer)) return NumericValue.Integer(integer);
        if (StringComparer.Ordinal.Equals(kind, NumericKind.Rational.ToString())) { var parts = value.Split('/'); if (parts.Length == 2 && System.Numerics.BigInteger.TryParse(parts[0], out var numerator) && System.Numerics.BigInteger.TryParse(parts[1], out var denominator)) return NumericValue.Rational(new Rational(numerator, denominator)); }
        if (double.TryParse(value, System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out var approximate)) return NumericValue.Approximate(approximate);
        throw new ArgumentException("Numeric dataset value storage is invalid.");
    }

    private sealed record DatasetStorage(string Id, long Version, string Name, string? Description, string? Source, IReadOnlyList<ColumnStorage> Columns, IReadOnlyList<RowStorage> Rows);
    private sealed record ColumnStorage(string Id, string Name, DatasetColumnType Type, DatasetColumnRole Role, string? Description, string? SourceExpression, IReadOnlyList<string>? SourceDependencies);
    private sealed record RowStorage(string Id, IReadOnlyDictionary<string, ValueStorage> Values);
    private sealed record ValueStorage(string Kind, string? Text, string? Boolean, string? NumericKind);
}
