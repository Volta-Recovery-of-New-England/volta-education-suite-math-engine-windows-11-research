using System.Collections.ObjectModel;
using System.Globalization;
using System.IO;
using System.Numerics;
using System.Text;
using VoltaMathEngine.Application;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Parsing;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Statistics;

public sealed record DatasetCellEdit(DatasetRowIdentity RowId, DatasetColumnIdentity ColumnId, DatasetValue Value);
public sealed record DatasetEditResult(StatisticalDataset Dataset, IReadOnlyList<StatisticalDiagnostic> Diagnostics);
public sealed class DatasetEditHistory
{
    private readonly DatasetTableEditor _editor = new();
    private readonly HistoryManager _history = new();
    public StatisticalDataset Current { get; private set; }
    public DatasetEditHistory(StatisticalDataset initial) => Current = initial ?? throw new ArgumentNullException(nameof(initial));
    public bool CanUndo => _history.CanUndo;
    public bool CanRedo => _history.CanRedo;
    public DatasetEditResult Execute(IEnumerable<DatasetCellEdit> edits)
    {
        var before = Current; var result = _editor.Apply(Current, edits); if (result.Diagnostics.All(diagnostic => diagnostic.Severity is not Application.ErrorSeverity.Error and not Application.ErrorSeverity.Critical)) { var after = result.Dataset; _history.Execute(new HistoryOperation("dataset.edit", () => Current = after, () => Current = before)); } return result;
    }
    public DatasetEditResult AddRow()
    {
        var before = Current;
        var after = Current.AddRow();
        _history.Execute(new HistoryOperation("dataset.add-row", () => Current = after, () => Current = before));
        return new(after, []);
    }
    public DatasetEditResult RemoveRow(DatasetRowIdentity rowId)
    {
        var before = Current;
        var after = Current.RemoveRow(rowId);
        _history.Execute(new HistoryOperation("dataset.remove-row", () => Current = after, () => Current = before));
        return new(after, []);
    }
    public bool Undo() { if (!_history.CanUndo) return false; _history.Undo(); return true; }
    public bool Redo() { if (!_history.CanRedo) return false; _history.Redo(); return true; }
}
public sealed record DerivedColumnDefinition(DatasetColumn Column, string Expression, IReadOnlySet<DatasetColumnIdentity> Dependencies)
{
    public DerivedColumnDefinition Validate(StatisticalDataset dataset)
    {
        Column.Validate(); if (string.IsNullOrWhiteSpace(Expression) || Dependencies.Count == 0 || Dependencies.Any(dependency => dataset.Columns.All(column => column.Id != dependency))) throw new ArgumentException("Derived column definition is invalid."); return this;
    }
}

public sealed record DerivedColumnResult(StatisticalDataset Dataset, DerivedColumnDefinition Definition, IReadOnlyList<StatisticalDiagnostic> Diagnostics, IReadOnlySet<DatasetRowIdentity> FailedRows);

public sealed class DerivedColumnService
{
    public DerivedColumnResult Add(StatisticalDataset dataset, DerivedColumnDefinition definition, IMathApplicationService mathService)
    {
        ArgumentNullException.ThrowIfNull(mathService);
        return Add(dataset, definition, values =>
        {
            var symbols = new SymbolTable();
            foreach (var dependency in definition.Dependencies)
            {
                var value = values.TryGetValue(dependency, out var candidate) ? candidate : DatasetValue.Missing;
                if (value.Kind != DatasetValueKind.Numeric) throw new ArgumentException("Derived expression requires numeric source values.");
                var column = dataset.Column(dependency);
                symbols.Define(new SymbolEntry(column.Name, SymbolEntryKind.Variable, null, value.Number, $"dataset:{dataset.Id}:{dependency}", new HashSet<string>()));
            }

            var evaluation = mathService.Evaluate(definition.Expression, new EvaluationContext(EvaluationIntent.Exact), symbols).Evaluation;
            return evaluation?.IsSuccess == true && evaluation.Value is { } result
                ? DatasetValue.Numeric(result)
                : throw new InvalidOperationException(evaluation?.Diagnostic ?? "Derived expression evaluation failed.");
        });
    }

    public DerivedColumnResult Add(StatisticalDataset dataset, DerivedColumnDefinition definition, Func<IReadOnlyDictionary<DatasetColumnIdentity, DatasetValue>, DatasetValue> evaluator)
    {
        ArgumentNullException.ThrowIfNull(dataset); ArgumentNullException.ThrowIfNull(evaluator); definition.Validate(dataset); definition = definition with { Column = definition.Column with { SourceExpression = definition.Expression, SourceDependencies = definition.Dependencies.ToHashSet() } };
        var diagnostics = new List<StatisticalDiagnostic>(); var failures = new HashSet<DatasetRowIdentity>(); var values = new List<(DatasetRowIdentity RowId, DatasetValue Value)>();
        foreach (var row in dataset.Rows)
        {
            try { var value = evaluator(row.Values); if (value is null) throw new InvalidOperationException("Derived expression returned no value."); value.Validate(); values.Add((row.Id, value)); }
            catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or KeyNotFoundException) { failures.Add(row.Id); diagnostics.Add(new("dataset.derived.row-failed", exception.Message, Application.ErrorSeverity.Warning, new Dictionary<string, string> { ["row-id"] = row.Id.ToString() })); values.Add((row.Id, DatasetValue.Missing)); }
        }
        var added = dataset.AddColumn(definition.Column, values); return new(added, definition, diagnostics, failures);
    }
}

public sealed class DatasetTableEditor
{
    public DatasetEditResult Apply(StatisticalDataset dataset, IEnumerable<DatasetCellEdit> edits)
    {
        ArgumentNullException.ThrowIfNull(dataset);
        var pending = (edits ?? throw new ArgumentNullException(nameof(edits))).ToArray();
        var diagnostics = new List<StatisticalDiagnostic>();
        var candidate = dataset;
        try
        {
            foreach (var edit in pending)
            {
                var column = candidate.Column(edit.ColumnId);
                ValidateValue(column, edit.Value);
            }
            candidate = candidate.WithCells(pending.Select(edit => (edit.RowId, edit.ColumnId, edit.Value)));
            return new(candidate, diagnostics);
        }
        catch (ArgumentException exception)
        {
            diagnostics.Add(new("dataset.edit.invalid", exception.Message, Application.ErrorSeverity.Error));
            return new(dataset, diagnostics);
        }
        catch (KeyNotFoundException exception)
        {
            diagnostics.Add(new("dataset.edit.missing", exception.Message, Application.ErrorSeverity.Error));
            return new(dataset, diagnostics);
        }
    }

    public DatasetEditResult Paste(StatisticalDataset dataset, DatasetRowIdentity startRow, DatasetColumnIdentity startColumn, IReadOnlyList<IReadOnlyList<string?>> cells, IFormatProvider? culture = null)
    {
        ArgumentNullException.ThrowIfNull(cells);
        var rowIndex = dataset.Rows.Select((row, index) => (row, index)).FirstOrDefault(item => item.row.Id == startRow).index;
        var columnIndex = dataset.Columns.Select((column, index) => (column, index)).FirstOrDefault(item => item.column.Id == startColumn).index;
        if (!dataset.Rows.Any(row => row.Id == startRow) || !dataset.Columns.Any(column => column.Id == startColumn)) return new(dataset, [new("dataset.paste.anchor-missing", "The paste anchor does not belong to the dataset.", Application.ErrorSeverity.Error)]);
        var edits = new List<DatasetCellEdit>();
        for (var rowOffset = 0; rowOffset < cells.Count; rowOffset++)
        {
            if (rowIndex + rowOffset >= dataset.Rows.Count) break;
            for (var columnOffset = 0; columnOffset < cells[rowOffset].Count; columnOffset++)
            {
                if (columnIndex + columnOffset >= dataset.Columns.Count) break;
                var column = dataset.Columns[columnIndex + columnOffset];
                var parsed = ParseCell(cells[rowOffset][columnOffset], column, culture ?? CultureInfo.InvariantCulture);
                if (!parsed.IsSuccess) return new(dataset, [parsed.Diagnostic!]);
                edits.Add(new(dataset.Rows[rowIndex + rowOffset].Id, column.Id, parsed.Value!));
            }
        }
        return Apply(dataset, edits);
    }

    private static void ValidateValue(DatasetColumn column, DatasetValue value)
    {
        value.Validate();
        if (value.IsMissing) return;
        var compatible = column.Type switch
        {
            DatasetColumnType.Numeric => value.Kind == DatasetValueKind.Numeric,
            DatasetColumnType.Boolean => value.Kind == DatasetValueKind.Boolean,
            DatasetColumnType.Date => value.Kind == DatasetValueKind.Date,
            _ => value.Kind == DatasetValueKind.Text
        };
        if (!compatible) throw new ArgumentException($"Value is incompatible with column '{column.Name}'.");
    }

    private static (bool IsSuccess, DatasetValue? Value, StatisticalDiagnostic? Diagnostic) ParseCell(string? raw, DatasetColumn column, IFormatProvider culture)
    {
        if (string.IsNullOrWhiteSpace(raw) || raw is "NA" or "N/A" or "null") return (true, DatasetValue.Missing, null);
        if (column.Type == DatasetColumnType.Numeric && BigInteger.TryParse(raw, NumberStyles.Integer, culture, out var integer)) return (true, DatasetValue.Numeric(NumericValue.Integer(integer)), null);
        if (column.Type == DatasetColumnType.Numeric && double.TryParse(raw, NumberStyles.Float | NumberStyles.AllowThousands, culture, out var number)) return (true, DatasetValue.Numeric(NumericValue.Approximate(number)), null);
        if (column.Type == DatasetColumnType.Boolean && bool.TryParse(raw, out var boolean)) return (true, DatasetValue.BooleanValue(boolean), null);
        if (column.Type == DatasetColumnType.Date && DateTimeOffset.TryParse(raw, culture, DateTimeStyles.AllowWhiteSpaces, out var date)) return (true, DatasetValue.DateValue(date), null);
        if (column.Type is DatasetColumnType.Categorical or DatasetColumnType.Ordinal or DatasetColumnType.Label) return (true, DatasetValue.TextValue(raw), null);
        return (false, null, new("dataset.cell.invalid", $"The value '{raw}' is invalid for column '{column.Name}'.", Application.ErrorSeverity.Error));
    }
}

public sealed record CsvImportOptions(char Delimiter = ',', bool HasHeader = true, IFormatProvider? Culture = null, IReadOnlySet<string>? MissingTokens = null)
{
    public IFormatProvider EffectiveCulture => Culture ?? CultureInfo.InvariantCulture;
    public IReadOnlySet<string> EffectiveMissingTokens => MissingTokens ?? new HashSet<string>(["", "NA", "N/A", "null"], StringComparer.OrdinalIgnoreCase);
}
public sealed record CsvExportOptions(char Delimiter = ',', IFormatProvider? Culture = null, string MissingValue = "", IReadOnlySet<DatasetRowIdentity>? SelectedRows = null)
{
    public IFormatProvider EffectiveCulture => Culture ?? CultureInfo.InvariantCulture;
}

public sealed record CsvImportPreview(IReadOnlyList<string> Headers, IReadOnlyList<IReadOnlyList<string>> Rows, IReadOnlyList<StatisticalDiagnostic> Diagnostics);
public sealed record CsvImportResult(StatisticalDataset? Dataset, IReadOnlyList<StatisticalDiagnostic> Diagnostics)
{
    public bool IsSuccess => Dataset is not null && Diagnostics.All(diagnostic => diagnostic.Severity is not Application.ErrorSeverity.Error and not Application.ErrorSeverity.Critical);
}

public sealed class CsvDatasetCodec
{
    public CsvImportPreview Preview(string content, CsvImportOptions? options = null, int maxRows = 25)
    {
        if (content is null) throw new ArgumentNullException(nameof(content));
        if (maxRows < 0) throw new ArgumentOutOfRangeException(nameof(maxRows));
        options ??= new();
        var diagnostics = new List<StatisticalDiagnostic>();
        var rows = ParseRows(content, options.Delimiter, diagnostics).Take(maxRows).ToArray();
        var headers = options.HasHeader && rows.Length > 0 ? rows[0].ToArray() : Enumerable.Range(1, rows.FirstOrDefault()?.Count ?? 0).Select(index => $"Column {index}").ToArray();
        return new(headers, (options.HasHeader ? rows.Skip(1) : rows).ToArray(), diagnostics);
    }

    public CsvImportResult Import(string content, string name, CsvImportOptions? options = null)
    {
        if (content is null) throw new ArgumentNullException(nameof(content));
        if (string.IsNullOrWhiteSpace(name)) throw new ArgumentException("Dataset name is required.", nameof(name));
        options ??= new();
        var diagnostics = new List<StatisticalDiagnostic>();
        var rawRows = ParseRows(content, options.Delimiter, diagnostics).ToArray();
        if (rawRows.Length == 0) return new(null, [new("csv.empty", "CSV input contains no rows.", Application.ErrorSeverity.Error)]);
        var headers = options.HasHeader ? rawRows[0].ToArray() : Enumerable.Range(1, rawRows[0].Count).Select(index => $"Column {index}").ToArray();
        if (headers.Any(string.IsNullOrWhiteSpace) || headers.Distinct(StringComparer.OrdinalIgnoreCase).Count() != headers.Length) return new(null, [new("csv.headers.invalid", "CSV headers must be non-empty and unique.", Application.ErrorSeverity.Error)]);
        var dataRows = options.HasHeader ? rawRows.Skip(1).ToArray() : rawRows;
        var columns = headers.Select((header, index) => InferColumn(header, dataRows.Select(row => row.ElementAtOrDefault(index)), options)).ToArray();
        var rows = new List<DatasetRow>();
        for (var rowIndex = 0; rowIndex < dataRows.Length; rowIndex++)
        {
            var raw = dataRows[rowIndex];
            if (raw.Count != headers.Length) { diagnostics.Add(new("csv.row.width", $"Row {rowIndex + 1} has {raw.Count} fields; expected {headers.Length}.", Application.ErrorSeverity.Error, new Dictionary<string, string> { ["row"] = (rowIndex + 1).ToString(CultureInfo.InvariantCulture), ["raw"] = string.Join(options.Delimiter, raw) })); continue; }
            var values = new Dictionary<DatasetColumnIdentity, DatasetValue>();
            for (var columnIndex = 0; columnIndex < columns.Length; columnIndex++)
            {
                var token = raw[columnIndex];
                if (options.EffectiveMissingTokens.Contains(token.Trim())) values[columns[columnIndex].Id] = DatasetValue.Missing;
                else if (!TryParse(token, columns[columnIndex].Type, options.EffectiveCulture, out var value)) diagnostics.Add(new("csv.value.invalid", $"Row {rowIndex + 1}, column '{headers[columnIndex]}' could not be parsed without coercion.", Application.ErrorSeverity.Error, new Dictionary<string, string> { ["row"] = (rowIndex + 1).ToString(CultureInfo.InvariantCulture), ["column"] = headers[columnIndex], ["raw"] = token }));
                else values[columns[columnIndex].Id] = value!;
            }
            if (values.Count == columns.Length) rows.Add(new(DatasetRowIdentity.Create(), new ReadOnlyDictionary<DatasetColumnIdentity, DatasetValue>(values)));
        }
        if (diagnostics.Any(diagnostic => diagnostic.Severity is Application.ErrorSeverity.Error or Application.ErrorSeverity.Critical)) return new(null, diagnostics);
        return new(new(DatasetIdentity.Create(), 1, new(name, Source: "csv"), columns, rows), diagnostics);
    }

    public string Export(StatisticalDataset dataset, IEnumerable<DatasetRowIdentity>? selectedRows = null, IFormatProvider? culture = null)
    {
        return Export(dataset, new CsvExportOptions(Culture: culture, SelectedRows: selectedRows?.ToHashSet()));
    }

    public string Export(StatisticalDataset dataset, CsvExportOptions options)
    {
        ArgumentNullException.ThrowIfNull(dataset); ArgumentNullException.ThrowIfNull(options);
        var rowSet = options.SelectedRows ?? dataset.Rows.Select(row => row.Id).ToHashSet();
        var builder = new StringBuilder();
        builder.AppendLine(string.Join(options.Delimiter, dataset.Columns.Select(column => Escape(column.Name, options.Delimiter))));
        foreach (var row in dataset.Rows.Where(row => rowSet.Contains(row.Id))) builder.AppendLine(string.Join(options.Delimiter, dataset.Columns.Select(column => Escape(Format(row.Get(column.Id), options), options.Delimiter))));
        return builder.ToString();
    }

    private static DatasetColumn InferColumn(string header, IEnumerable<string?> values, CsvImportOptions options)
    {
        var nonMissing = values.Where(value => value is not null && !options.EffectiveMissingTokens.Contains(value.Trim())).ToArray();
        var numeric = nonMissing.Length > 0 && nonMissing.All(value => TryParseNumeric(value!, options.EffectiveCulture, out _));
        var boolean = nonMissing.Length > 0 && nonMissing.All(value => bool.TryParse(value, out _));
        return new(DatasetColumnIdentity.Create(), header, numeric ? DatasetColumnType.Numeric : boolean ? DatasetColumnType.Boolean : DatasetColumnType.Categorical);
    }

    private static bool TryParse(string token, DatasetColumnType type, IFormatProvider culture, out DatasetValue? value)
    {
        value = null;
        if (type == DatasetColumnType.Numeric && TryParseNumeric(token, culture, out var number)) { value = DatasetValue.Numeric(number); return true; }
        if (type == DatasetColumnType.Boolean && bool.TryParse(token, out var boolean)) { value = DatasetValue.BooleanValue(boolean); return true; }
        if (type == DatasetColumnType.Date && DateTimeOffset.TryParse(token, culture, DateTimeStyles.AllowWhiteSpaces, out var date)) { value = DatasetValue.DateValue(date); return true; }
        if (type != DatasetColumnType.Numeric && type != DatasetColumnType.Boolean) { value = DatasetValue.TextValue(token); return true; }
        return false;
    }

    private static bool TryParseNumeric(string token, IFormatProvider culture, out NumericValue value)
    {
        var rationalParts = token.Split('/');
        if (rationalParts.Length == 2
            && BigInteger.TryParse(rationalParts[0], NumberStyles.Integer, CultureInfo.InvariantCulture, out var numerator)
            && BigInteger.TryParse(rationalParts[1], NumberStyles.Integer, CultureInfo.InvariantCulture, out var denominator)
            && denominator != BigInteger.Zero)
        {
            value = NumericValue.Rational(new Rational(numerator, denominator));
            return true;
        }
        if (BigInteger.TryParse(token, NumberStyles.Integer, CultureInfo.InvariantCulture, out var exactInteger)
            || BigInteger.TryParse(token, NumberStyles.Integer, culture, out exactInteger))
        {
            value = NumericValue.Integer(exactInteger);
            return true;
        }
        if (double.TryParse(token, NumberStyles.Float, CultureInfo.InvariantCulture, out var invariantNumber)
            || double.TryParse(token, NumberStyles.Float | NumberStyles.AllowThousands, culture, out invariantNumber))
        {
            value = NumericValue.Approximate(invariantNumber);
            return true;
        }
        value = null!;
        return false;
    }

    private static IEnumerable<IReadOnlyList<string>> ParseRows(string content, char delimiter, List<StatisticalDiagnostic> diagnostics)
    {
        var row = new List<string>(); var field = new StringBuilder(); var quoted = false;
        for (var index = 0; index < content.Length; index++)
        {
            var ch = content[index];
            if (ch == '"') { if (quoted && index + 1 < content.Length && content[index + 1] == '"') { field.Append('"'); index++; } else quoted = !quoted; continue; }
            if (!quoted && ch == delimiter) { row.Add(field.ToString()); field.Clear(); continue; }
            if (!quoted && ch is '\r' or '\n') { if (ch == '\r' && index + 1 < content.Length && content[index + 1] == '\n') index++; row.Add(field.ToString()); field.Clear(); if (row.Count > 1 || row[0].Length > 0) yield return row.ToArray(); row.Clear(); continue; }
            field.Append(ch);
        }
        if (quoted) diagnostics.Add(new("csv.quote.unclosed", "CSV input contains an unclosed quoted field.", Application.ErrorSeverity.Error));
        if (field.Length > 0 || row.Count > 0) { row.Add(field.ToString()); yield return row.ToArray(); }
    }

    private static string Format(DatasetValue value, CsvExportOptions options) => value.Kind switch { DatasetValueKind.Missing => options.MissingValue, DatasetValueKind.Numeric => FormatNumeric(value.Number!), DatasetValueKind.Text => value.Text!, DatasetValueKind.Boolean => value.Boolean.ToString(options.EffectiveCulture), DatasetValueKind.Date => value.Date!.Value.ToString("O", options.EffectiveCulture), _ => "" };
    private static string FormatNumeric(NumericValue value) => value.Kind switch
    {
        NumericKind.Integer => value.IntegerValue.ToString(CultureInfo.InvariantCulture),
        NumericKind.Rational => $"{value.RationalValue.Numerator.ToString(CultureInfo.InvariantCulture)}/{value.RationalValue.Denominator.ToString(CultureInfo.InvariantCulture)}",
        _ => value.ToDouble().ToString("R", CultureInfo.InvariantCulture)
    };
    private static string Escape(string value, char delimiter) => value.Contains(delimiter) || value.Contains('"') || value.Contains('\n') || value.Contains('\r') ? $"\"{value.Replace("\"", "\"\"")}\"" : value;
}

public sealed class CsvDatasetImporter : IImporter<StatisticalDataset>
{
    private readonly CsvDatasetCodec _codec = new();
    public string FormatId => "csv";
    public PipelineResult<ImportPreview<StatisticalDataset>> Import(ImportRequest request, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(request); cancellationToken.ThrowIfCancellationRequested();
        if (!StringComparer.OrdinalIgnoreCase.Equals(request.FormatId, FormatId)) return PipelineResult<ImportPreview<StatisticalDataset>>.Failure(PipelineResultStatus.InvalidInput, new PipelineIssue("format.mismatch", "The CSV importer received a different format."));
        var options = ParseOptions(request.Options); var result = _codec.Import(request.Content, request.Options?.GetValueOrDefault("name") ?? "csv", options);
        if (result.Dataset is null) return PipelineResult<ImportPreview<StatisticalDataset>>.Failure(PipelineResultStatus.InvalidInput, result.Diagnostics.Select(diagnostic => new PipelineIssue(diagnostic.Code, diagnostic.Message)).ToArray());
        var warnings = result.Diagnostics.Select(diagnostic => new PipelineIssue(diagnostic.Code, diagnostic.Message)).ToArray(); return PipelineResult<ImportPreview<StatisticalDataset>>.Success(new ImportPreview<StatisticalDataset>(result.Dataset, warnings, result.Diagnostics.Count > 0));
    }
    private static CsvImportOptions ParseOptions(IReadOnlyDictionary<string, string>? options)
    {
        var delimiter = options?.TryGetValue("delimiter", out var delimiterText) == true && delimiterText.Length == 1 ? delimiterText[0] : ','; var hasHeader = options?.TryGetValue("header", out var headerText) != true || !bool.TryParse(headerText, out var parsedHeader) || parsedHeader; return new(delimiter, hasHeader);
    }
}

public sealed class CsvDatasetFileExporter
{
    private readonly CsvDatasetExporter _exporter = new();

    public void Export(StatisticalDataset dataset, string destination)
    {
        ArgumentNullException.ThrowIfNull(dataset);
        if (string.IsNullOrWhiteSpace(destination)) throw new ArgumentException("An export destination is required.", nameof(destination));
        var result = _exporter.Export(dataset, new ExportRequest("csv"));
        if (!result.IsSuccess || result.Value is null) throw new InvalidOperationException(string.Join(Environment.NewLine, result.Issues.Select(issue => issue.Message)));
        File.WriteAllText(destination, result.Value, new UTF8Encoding(false));
    }
}
public sealed record CsvFileImportResult(string Content, StatisticalDataset? Dataset, IReadOnlyList<StatisticalDiagnostic> Diagnostics);
public sealed class CsvDatasetFileImporter
{
    private readonly CsvDatasetCodec _codec = new();

    public CsvFileImportResult Import(string source, string? name = null)
    {
        if (string.IsNullOrWhiteSpace(source)) throw new ArgumentException("An import source is required.", nameof(source));
        var content = File.ReadAllText(source);
        var result = _codec.Import(content, name ?? Path.GetFileNameWithoutExtension(source));
        return new(content, result.Dataset, result.Diagnostics);
    }
}
public sealed class CsvDatasetExporter : IExporter<StatisticalDataset>
{
    private readonly CsvDatasetCodec _codec = new();
    public string FormatId => "csv";
    public PipelineResult<string> Export(StatisticalDataset value, ExportRequest request, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(value); ArgumentNullException.ThrowIfNull(request); cancellationToken.ThrowIfCancellationRequested();
        if (!StringComparer.OrdinalIgnoreCase.Equals(request.FormatId, FormatId)) return PipelineResult<string>.Failure(PipelineResultStatus.InvalidInput, new PipelineIssue("format.mismatch", "The CSV exporter received a different format."));
        var delimiter = request.Options?.TryGetValue("delimiter", out var text) == true && text.Length == 1 ? text[0] : ','; return PipelineResult<string>.Success(_codec.Export(value, new CsvExportOptions(delimiter)));
    }
}

public sealed record DatasetFilterResult(StatisticalDataset Dataset, IReadOnlyList<DatasetRowIdentity> IncludedRows, IReadOnlyList<StatisticalDiagnostic> Diagnostics);
public sealed class DatasetFilterService
{
    public DatasetFilterResult Apply(StatisticalDataset dataset, IEnumerable<AnalysisFilter> filters)
    {
        ArgumentNullException.ThrowIfNull(dataset);
        var conditions = (filters ?? throw new ArgumentNullException(nameof(filters))).Select(filter => filter.Validate()).ToArray();
        var included = dataset.Rows.Where(row => conditions.All(condition => Matches(dataset, row, condition))).Select(row => row.Id).ToArray();
        return new(dataset, included, []);
    }

    private static bool Matches(StatisticalDataset dataset, DatasetRow row, AnalysisFilter filter)
    {
        var column = dataset.Columns.FirstOrDefault(candidate => string.Equals(candidate.Name, filter.ColumnName, StringComparison.OrdinalIgnoreCase)) ?? throw new ArgumentException($"Filter column '{filter.ColumnName}' was not found.");
        var current = row.Get(column.Id);
        if (current.IsMissing) return filter.Operator.Equals("is-missing", StringComparison.OrdinalIgnoreCase);
        if (filter.Operator.Equals("is-missing", StringComparison.OrdinalIgnoreCase)) return false;
        var filterValue = filter.Value;
        if (filterValue is null || filterValue.Kind != current.Kind) throw new ArgumentException($"Filter value kind does not match column '{column.Name}'.");
        if (current.Kind == DatasetValueKind.Numeric && filterValue.Kind == DatasetValueKind.Numeric)
        {
            var left = current.Number!; var right = filterValue.Number!;
            return filter.Operator switch { "=" => left.CompareTo(right) == 0, "!=" => left.CompareTo(right) != 0, "<" => left.CompareTo(right) < 0, "<=" => left.CompareTo(right) <= 0, ">" => left.CompareTo(right) > 0, ">=" => left.CompareTo(right) >= 0, "between" when filter.SecondValue?.Kind == DatasetValueKind.Numeric => left.CompareTo(right) >= 0 && left.CompareTo(filter.SecondValue.Number!) <= 0, _ => throw new ArgumentException($"Filter operator '{filter.Operator}' is not supported.") };
        }
        if (current.Kind == DatasetValueKind.Text && filter.Operator.Equals("in", StringComparison.OrdinalIgnoreCase)) return (filterValue.Text ?? string.Empty).Split(',', StringSplitOptions.TrimEntries | StringSplitOptions.RemoveEmptyEntries).Contains(current.Text, StringComparer.Ordinal);
        if (current.Kind == DatasetValueKind.Text && filter.Operator.Equals("contains", StringComparison.OrdinalIgnoreCase)) return current.Text?.Contains(filterValue.Text ?? string.Empty, StringComparison.Ordinal) == true;
        return (current.Kind, filterValue.Kind) switch
        {
            (DatasetValueKind.Text, DatasetValueKind.Text) => filter.Operator switch { "=" => current.Text == filterValue.Text, "!=" => current.Text != filterValue.Text, _ => throw new ArgumentException($"Filter operator '{filter.Operator}' is not supported.") },
            (DatasetValueKind.Boolean, DatasetValueKind.Boolean) => filter.Operator switch { "=" => current.Boolean == filterValue.Boolean, "!=" => current.Boolean != filterValue.Boolean, _ => throw new ArgumentException($"Filter operator '{filter.Operator}' is not supported.") },
            (DatasetValueKind.Date, DatasetValueKind.Date) => filter.Operator switch { "=" => current.Date == filterValue.Date, "!=" => current.Date != filterValue.Date, _ => throw new ArgumentException($"Filter operator '{filter.Operator}' is not supported.") },
            _ => throw new ArgumentException($"Filter operator '{filter.Operator}' is not supported.")
        };
    }
}
