using System.Collections.ObjectModel;
using System.Numerics;
using VoltaMathEngine.Application;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Statistics;

public enum DatasetColumnType { Numeric, Categorical, Ordinal, Label, Boolean, Date }
public enum DatasetColumnRole { None, Weight, Frequency, Grouping, Ignored }
public enum DatasetValueKind { Missing, Numeric, Text, Boolean, Date }

public readonly record struct DatasetIdentity(Guid Value)
{
    public static DatasetIdentity Create() => new(Guid.NewGuid());
    public static DatasetIdentity Parse(string value) => Guid.TryParse(value, out var id) && id != Guid.Empty ? new(id) : throw new FormatException("Dataset identity is invalid.");
    public override string ToString() => Value.ToString("D");
}

public readonly record struct DatasetColumnIdentity(Guid Value)
{
    public static DatasetColumnIdentity Create() => new(Guid.NewGuid());
    public static DatasetColumnIdentity Parse(string value) => Guid.TryParse(value, out var id) && id != Guid.Empty ? new(id) : throw new FormatException("Dataset column identity is invalid.");
    public override string ToString() => Value.ToString("D");
}

public readonly record struct DatasetRowIdentity(Guid Value)
{
    public static DatasetRowIdentity Create() => new(Guid.NewGuid());
    public static DatasetRowIdentity Parse(string value) => Guid.TryParse(value, out var id) && id != Guid.Empty ? new(id) : throw new FormatException("Dataset row identity is invalid.");
    public override string ToString() => Value.ToString("D");
}

public sealed record DatasetValue
{
    private DatasetValue(DatasetValueKind kind, NumericValue? number, string? text, bool boolean, DateTimeOffset? date = null)
        => (Kind, Number, Text, Boolean, Date) = (kind, number, text, boolean, date);

    public DatasetValueKind Kind { get; }
    public NumericValue? Number { get; }
    public string? Text { get; }
    public bool Boolean { get; }
    public DateTimeOffset? Date { get; }
    public bool IsMissing => Kind == DatasetValueKind.Missing;
    public static DatasetValue Missing { get; } = new(DatasetValueKind.Missing, null, null, false);
    public static DatasetValue Numeric(NumericValue value) => new(DatasetValueKind.Numeric, value ?? throw new ArgumentNullException(nameof(value)), null, false);
    public static DatasetValue TextValue(string value) => new(DatasetValueKind.Text, null, value ?? throw new ArgumentNullException(nameof(value)), false);
    public static DatasetValue BooleanValue(bool value) => new(DatasetValueKind.Boolean, null, null, value);
    public static DatasetValue DateValue(DateTimeOffset value) => new(DatasetValueKind.Date, null, null, false, value);
    public DatasetValue Validate() => Kind switch
    {
        DatasetValueKind.Missing => this,
        DatasetValueKind.Numeric when Number is not null && Number.Kind != NumericKind.Complex => this,
        DatasetValueKind.Text when Text is not null => this,
        DatasetValueKind.Boolean => this,
        DatasetValueKind.Date when Date is not null => this,
        _ => throw new ArgumentException("Dataset value is invalid.")
    };
}

public sealed record DatasetColumn(
    DatasetColumnIdentity Id,
    string Name,
    DatasetColumnType Type,
    DatasetColumnRole Role = DatasetColumnRole.None,
    string? Description = null,
    string? SourceExpression = null,
    IReadOnlySet<DatasetColumnIdentity>? SourceDependencies = null)
{
    public DatasetColumn Validate()
    {
        if (Id.Value == Guid.Empty || string.IsNullOrWhiteSpace(Name) || Name.Length > 200) throw new ArgumentException("Dataset column identity or name is invalid.");
        if (!Enum.IsDefined(Type) || !Enum.IsDefined(Role)) throw new ArgumentException("Dataset column type or role is invalid.");
        if (Role is DatasetColumnRole.Weight or DatasetColumnRole.Frequency && Type != DatasetColumnType.Numeric) throw new ArgumentException("Weight and frequency roles require numeric columns.");
        if (SourceExpression is null && SourceDependencies is { Count: > 0 } || SourceExpression is not null && SourceDependencies is not { Count: > 0 }) throw new ArgumentException("Derived column provenance must contain both an expression and dependencies.");
        return this;
    }
}

public sealed record DatasetRow(DatasetRowIdentity Id, IReadOnlyDictionary<DatasetColumnIdentity, DatasetValue> Values)
{
    public DatasetRow Validate(IEnumerable<DatasetColumn> columns)
    {
        if (Id.Value == Guid.Empty || Values is null) throw new ArgumentException("Dataset row is invalid.");
        var columnIds = columns.Select(column => column.Id).ToHashSet();
        if (Values.Keys.Any(id => !columnIds.Contains(id)) || Values.Values.Any(value => value is null)) throw new ArgumentException("Dataset row contains an unknown column or null value.");
        return this;
    }

    public DatasetValue Get(DatasetColumnIdentity columnId) => Values.TryGetValue(columnId, out var value) ? value : DatasetValue.Missing;
}

public sealed record DatasetMetadata(string Name, string? Description = null, string? Source = null)
{
    public DatasetMetadata Validate()
    {
        if (string.IsNullOrWhiteSpace(Name) || Name.Length > 200 || Description?.Length > 2000 || Source?.Length > 500) throw new ArgumentException("Dataset metadata is invalid.");
        return this;
    }
}

public sealed class StatisticalDataset
{
    private readonly IReadOnlyList<DatasetColumn> _columns;
    private readonly IReadOnlyList<DatasetRow> _rows;
    private readonly IReadOnlyDictionary<DatasetColumnIdentity, DatasetColumn> _columnIndex;

    public StatisticalDataset(DatasetIdentity id, long version, DatasetMetadata metadata, IEnumerable<DatasetColumn> columns, IEnumerable<DatasetRow> rows)
    {
        if (id.Value == Guid.Empty || version < 1) throw new ArgumentException("Dataset identity or version is invalid.");
        Id = id;
        Version = version;
        Metadata = (metadata ?? throw new ArgumentNullException(nameof(metadata))).Validate();
        _columns = (columns ?? throw new ArgumentNullException(nameof(columns))).Select(column => column.Validate()).ToArray();
        if (_columns.Count != _columns.Select(column => column.Id).Distinct().Count() || _columns.Select(column => column.Name).Distinct(StringComparer.OrdinalIgnoreCase).Count() != _columns.Count) throw new ArgumentException("Dataset columns must have stable unique identities and names.");
        _columnIndex = new ReadOnlyDictionary<DatasetColumnIdentity, DatasetColumn>(_columns.ToDictionary(column => column.Id));
        _rows = (rows ?? throw new ArgumentNullException(nameof(rows))).Select(row =>
        {
            row.Validate(_columns);
            var values = new Dictionary<DatasetColumnIdentity, DatasetValue>(row.Values);
            foreach (var (columnId, value) in values)
            {
                value.Validate();
                var column = _columnIndex[columnId];
                var matchesColumnType = value.IsMissing || column.Type switch
                {
                    DatasetColumnType.Numeric => value.Kind == DatasetValueKind.Numeric,
                    DatasetColumnType.Boolean => value.Kind == DatasetValueKind.Boolean,
                    DatasetColumnType.Date => value.Kind == DatasetValueKind.Date,
                    DatasetColumnType.Categorical or DatasetColumnType.Ordinal or DatasetColumnType.Label => value.Kind == DatasetValueKind.Text,
                    _ => false
                };
                if (!matchesColumnType) throw new ArgumentException($"Dataset cell value does not match column '{column.Name}'.");
            }
            return row with { Values = new ReadOnlyDictionary<DatasetColumnIdentity, DatasetValue>(values) };
        }).ToArray();
        if (_rows.Count != _rows.Select(row => row.Id).Distinct().Count()) throw new ArgumentException("Dataset rows must have stable unique identities.");
    }

    public DatasetIdentity Id { get; }
    public long Version { get; }
    public DatasetMetadata Metadata { get; }
    public IReadOnlyList<DatasetColumn> Columns => _columns;
    public IReadOnlyList<DatasetRow> Rows => _rows;

    public DatasetColumn Column(DatasetColumnIdentity id) => _columnIndex.TryGetValue(id, out var column) ? column : throw new KeyNotFoundException("Dataset column was not found.");

    public StatisticalDataset WithCell(DatasetRowIdentity rowId, DatasetColumnIdentity columnId, DatasetValue value)
        => WithCells([(rowId, columnId, value)]);

    internal StatisticalDataset WithCells(IEnumerable<(DatasetRowIdentity RowId, DatasetColumnIdentity ColumnId, DatasetValue Value)> edits)
    {
        var pending = (edits ?? throw new ArgumentNullException(nameof(edits))).ToArray();
        var rows = _rows.ToArray();
        foreach (var (rowId, columnId, value) in pending)
        {
            ArgumentNullException.ThrowIfNull(value); value.Validate(); Column(columnId);
            var rowIndex = Array.FindIndex(rows, row => row.Id == rowId);
            if (rowIndex < 0) throw new KeyNotFoundException("Dataset row was not found.");
            var values = new Dictionary<DatasetColumnIdentity, DatasetValue>(rows[rowIndex].Values) { [columnId] = value };
            rows[rowIndex] = rows[rowIndex] with { Values = new ReadOnlyDictionary<DatasetColumnIdentity, DatasetValue>(values) };
        }
        return new(Id, checked(Version + 1), Metadata, _columns, rows);
    }

    public StatisticalDataset AddRow(IReadOnlyDictionary<DatasetColumnIdentity, DatasetValue>? values = null)
    {
        var supplied = values ?? new Dictionary<DatasetColumnIdentity, DatasetValue>();
        if (supplied.Keys.Any(columnId => !_columnIndex.ContainsKey(columnId))) throw new KeyNotFoundException("Dataset row contains an unknown column.");
        var rowValues = _columns.ToDictionary(column => column.Id, column => supplied.GetValueOrDefault(column.Id, DatasetValue.Missing));
        foreach (var value in rowValues.Values) value.Validate();
        var row = new DatasetRow(DatasetRowIdentity.Create(), new ReadOnlyDictionary<DatasetColumnIdentity, DatasetValue>(rowValues));
        return new(Id, checked(Version + 1), Metadata, _columns, _rows.Append(row));
    }
    public StatisticalDataset RemoveRow(DatasetRowIdentity rowId)
    {
        if (!_rows.Any(row => row.Id == rowId)) throw new KeyNotFoundException("Dataset row was not found.");
        return new(Id, checked(Version + 1), Metadata, _columns, _rows.Where(row => row.Id != rowId));
    }
    public StatisticalDataset WithColumnRole(DatasetColumnIdentity columnId, DatasetColumnRole role)
    {
        var selected = Column(columnId);
        var columns = _columns.Select(column => column.Id == columnId ? column with { Role = role } : column).ToArray();
        return new(Id, checked(Version + 1), Metadata, columns, _rows);
    }

    public StatisticalDataset AddColumn(DatasetColumn column, IEnumerable<(DatasetRowIdentity RowId, DatasetValue Value)>? values = null)
    {
        column.Validate();
        if (_columnIndex.ContainsKey(column.Id) || _columns.Any(existing => string.Equals(existing.Name, column.Name, StringComparison.OrdinalIgnoreCase))) throw new ArgumentException("Dataset column identity or name is already used.");
        var supplied = (values ?? []).ToDictionary(item => item.RowId, item => item.Value.Validate());
        var rows = _rows.Select(row => row with { Values = new ReadOnlyDictionary<DatasetColumnIdentity, DatasetValue>(new Dictionary<DatasetColumnIdentity, DatasetValue>(row.Values) { [column.Id] = supplied.GetValueOrDefault(row.Id, DatasetValue.Missing) }) }).ToArray();
        return new(Id, checked(Version + 1), Metadata, _columns.Append(column), rows);
    }
}

public sealed record AnalysisFilter(string ColumnName, string Operator, DatasetValue? Value = null, DatasetValue? SecondValue = null)
{
    public AnalysisFilter Validate()
    {
        if (string.IsNullOrWhiteSpace(ColumnName) || string.IsNullOrWhiteSpace(Operator)) throw new ArgumentException("Analysis filter is invalid.");
        return this;
    }
}

public sealed record StatisticalAnalysisRequest(
    DatasetIdentity DatasetId,
    long DatasetVersion,
    IReadOnlyList<DatasetColumnIdentity> SelectedColumns,
    IReadOnlyList<AnalysisFilter>? Filters = null,
    DatasetColumnIdentity? WeightColumn = null,
    DatasetColumnIdentity? FrequencyColumn = null,
    EvaluationContext? Precision = null,
    IReadOnlyDictionary<string, string>? Options = null)
{
    public StatisticalAnalysisRequest Validate(StatisticalDataset dataset)
    {
        ArgumentNullException.ThrowIfNull(dataset);
        if (DatasetId != dataset.Id) throw new InvalidOperationException("The analysis dataset identity does not match the selected dataset.");
        if (DatasetVersion != dataset.Version) throw new InvalidOperationException("The analysis request targets a stale dataset version.");
        if (SelectedColumns is null || SelectedColumns.Count == 0 || SelectedColumns.Any(id => !dataset.Columns.Any(column => column.Id == id))) throw new ArgumentException("Analysis column selection is invalid.");
        foreach (var filter in Filters ?? []) filter.Validate();
        if (WeightColumn is not null && dataset.Column(WeightColumn.Value).Type != DatasetColumnType.Numeric) throw new ArgumentException("The weight column must be numeric.");
        if (FrequencyColumn is not null && dataset.Column(FrequencyColumn.Value).Type != DatasetColumnType.Numeric) throw new ArgumentException("The frequency column must be numeric.");
        ValidateNonNegative(dataset, WeightColumn, "weight"); ValidateNonNegative(dataset, FrequencyColumn, "frequency");
        (Precision ?? new EvaluationContext()).Validate();
        return this;
    }

    private static void ValidateNonNegative(StatisticalDataset dataset, DatasetColumnIdentity? columnId, string role)
    {
        if (columnId is null) return;
        foreach (var row in dataset.Rows)
            if (row.Get(columnId.Value).Kind == DatasetValueKind.Numeric && (!double.IsFinite(row.Get(columnId.Value).Number!.ToDouble()) || row.Get(columnId.Value).Number!.ToDouble() < 0))
                throw new ArgumentException($"The {role} column must contain finite non-negative values.");
    }
}

public enum StatisticalResultKind { ScalarSummary, TabularSummary, Test, Interval, RegressionModel, Distribution, Simulation, Diagnostic }
public sealed record StatisticalDiagnostic(string Code, string Message, ErrorSeverity Severity = ErrorSeverity.Warning, IReadOnlyDictionary<string, string>? Metadata = null);
public abstract record StatisticalResult(
    string ResultId,
    StatisticalResultKind Kind,
    DatasetIdentity DatasetId,
    long DatasetVersion,
    IReadOnlyList<DatasetColumnIdentity> SourceColumns,
    Exactness Exactness,
    IReadOnlyList<StatisticalDiagnostic> Diagnostics)
{
    public string Provenance => $"statistics:{DatasetId}:{DatasetVersion}:{ResultId}";
    public bool IsUsable => Diagnostics.All(diagnostic => diagnostic.Severity is not ErrorSeverity.Error and not ErrorSeverity.Critical);
}

public sealed record ScalarSummaryResult(string ResultId, DatasetIdentity DatasetId, long DatasetVersion, IReadOnlyList<DatasetColumnIdentity> SourceColumns, IReadOnlyDictionary<string, NumericValue?> Values, Exactness Exactness, IReadOnlyList<StatisticalDiagnostic> Diagnostics, IReadOnlyDictionary<string, string>? Metadata = null)
    : StatisticalResult(ResultId, StatisticalResultKind.ScalarSummary, DatasetId, DatasetVersion, SourceColumns, Exactness, Diagnostics);

public sealed record TableSummaryRow(string Key, IReadOnlyDictionary<string, DatasetValue> Values, IReadOnlyList<DatasetRowIdentity> SourceRows);
public sealed record TableSummaryResult(string ResultId, DatasetIdentity DatasetId, long DatasetVersion, IReadOnlyList<DatasetColumnIdentity> SourceColumns, IReadOnlyList<TableSummaryRow> Rows, Exactness Exactness, IReadOnlyList<StatisticalDiagnostic> Diagnostics)
    : StatisticalResult(ResultId, StatisticalResultKind.TabularSummary, DatasetId, DatasetVersion, SourceColumns, Exactness, Diagnostics);

public sealed record RegressionModelResult(string ResultId, DatasetIdentity DatasetId, long DatasetVersion, IReadOnlyList<DatasetColumnIdentity> SourceColumns, string ModelExpression, IReadOnlyDictionary<string, NumericValue> Parameters, IReadOnlyList<NumericValue?> FittedValues, IReadOnlyList<NumericValue?> Residuals, Exactness Exactness, IReadOnlyList<StatisticalDiagnostic> Diagnostics)
    : StatisticalResult(ResultId, StatisticalResultKind.RegressionModel, DatasetId, DatasetVersion, SourceColumns, Exactness, Diagnostics);

public sealed record StatisticalTestResult(string ResultId, DatasetIdentity DatasetId, long DatasetVersion, IReadOnlyList<DatasetColumnIdentity> SourceColumns, string NullHypothesis, string Alternative, NumericValue? Statistic, NumericValue? PValue, NumericValue? DegreesOfFreedom, IReadOnlyDictionary<string, string> Assumptions, Exactness Exactness, IReadOnlyList<StatisticalDiagnostic> Diagnostics)
    : StatisticalResult(ResultId, StatisticalResultKind.Test, DatasetId, DatasetVersion, SourceColumns, Exactness, Diagnostics);
public sealed record StatisticalIntervalResult(string ResultId, DatasetIdentity DatasetId, long DatasetVersion, IReadOnlyList<DatasetColumnIdentity> SourceColumns, NumericValue Estimate, NumericValue Lower, NumericValue Upper, NumericValue ConfidenceLevel, string Method, IReadOnlyDictionary<string, string> Metadata, Exactness Exactness, IReadOnlyList<StatisticalDiagnostic> Diagnostics)
    : StatisticalResult(ResultId, StatisticalResultKind.Interval, DatasetId, DatasetVersion, SourceColumns, Exactness, Diagnostics);
public sealed record StatisticalDistributionResult(string ResultId, DatasetIdentity DatasetId, long DatasetVersion, IReadOnlyList<DatasetColumnIdentity> SourceColumns, string Distribution, IReadOnlyDictionary<string, NumericValue> Parameters, Exactness Exactness, IReadOnlyList<StatisticalDiagnostic> Diagnostics)
    : StatisticalResult(ResultId, StatisticalResultKind.Distribution, DatasetId, DatasetVersion, SourceColumns, Exactness, Diagnostics);
public sealed record StatisticalSimulationResult(string ResultId, DatasetIdentity DatasetId, long DatasetVersion, IReadOnlyList<DatasetColumnIdentity> SourceColumns, IReadOnlyList<DatasetRowIdentity> SourceRows, IReadOnlyList<NumericValue> Values, int Seed, int ReplicateCount, string Generator, string Method, Exactness Exactness, IReadOnlyList<StatisticalDiagnostic> Diagnostics)
    : StatisticalResult(ResultId, StatisticalResultKind.Simulation, DatasetId, DatasetVersion, SourceColumns, Exactness, Diagnostics);
public sealed record StatisticalDiagnosticResult(string ResultId, DatasetIdentity DatasetId, long DatasetVersion, IReadOnlyList<DatasetColumnIdentity> SourceColumns, IReadOnlyList<StatisticalDiagnostic> Items, Exactness Exactness)
    : StatisticalResult(ResultId, StatisticalResultKind.Diagnostic, DatasetId, DatasetVersion, SourceColumns, Exactness, Items);

public enum StatisticsSelectionKind { Row, Column, Point, Bin, ModelCurve, Residual, ResultCell }
public sealed record StatisticsSelection(StatisticsSelectionKind Kind, DatasetIdentity DatasetId, IReadOnlySet<DatasetRowIdentity> Rows, IReadOnlySet<DatasetColumnIdentity> Columns, string? ResultId = null)
{
    public StatisticsSelection Validate(StatisticalDataset dataset)
    {
        if (dataset.Id != DatasetId || Rows.Any(row => !dataset.Rows.Any(candidate => candidate.Id == row)) || Columns.Any(column => !dataset.Columns.Any(candidate => candidate.Id == column))) throw new ArgumentException("Statistics selection does not belong to the dataset.");
        return this;
    }
}

public sealed class StatisticsDependencyGraph
{
    private readonly Dictionary<string, (DatasetIdentity DatasetId, long Version, IReadOnlySet<DatasetColumnIdentity> Columns)> _dependencies = new(StringComparer.Ordinal);
    private readonly HashSet<string> _stale = new(StringComparer.Ordinal);
    public void Register(StatisticalResult result) => Register(result.ResultId, result.DatasetId, result.DatasetVersion, result.SourceColumns);
    public void Register(RegressionModelContract model) => Register(model.ModelId, model.DatasetId, model.DatasetVersion, model.PredictorColumns.Append(model.ResponseColumn));
    public void Register(string resultId, DatasetIdentity datasetId, long version, IEnumerable<DatasetColumnIdentity> columns)
    {
        if (string.IsNullOrWhiteSpace(resultId)) throw new ArgumentException("Result identity is required.", nameof(resultId));
        _dependencies[resultId] = (datasetId, version, (columns ?? throw new ArgumentNullException(nameof(columns))).ToHashSet());
        _stale.Remove(resultId);
    }
    public IReadOnlySet<string> Invalidate(DatasetIdentity datasetId, long version, IEnumerable<DatasetColumnIdentity> changedColumns)
    {
        var changed = (changedColumns ?? throw new ArgumentNullException(nameof(changedColumns))).ToHashSet();
        var invalidated = _dependencies.Where(item => item.Value.DatasetId == datasetId && item.Value.Version < version && item.Value.Columns.Overlaps(changed)).Select(item => item.Key).ToHashSet(StringComparer.Ordinal);
        _stale.UnionWith(invalidated);
        return invalidated;
    }
    public bool IsStale(string resultId) => _stale.Contains(resultId);
    public IReadOnlySet<string> StaleResults => _stale;
}

public sealed class StatisticsAnalysisCoordinator
{
    private readonly StatisticsDependencyGraph _dependencies;
    private long _requestSequence;
    public StatisticsAnalysisCoordinator(StatisticsDependencyGraph? dependencies = null) => _dependencies = dependencies ?? new();
    public StatisticsDependencyGraph Dependencies => _dependencies;

    public async Task<CommandResult<T>> RunAsync<T>(StatisticalDatasetStore store, StatisticalAnalysisRequest request, Func<StatisticalAnalysisRequest, CancellationToken, Task<T>> operation, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(store);
        var dataset = store.Current;
        if (dataset is null) return CommandResult<T>.Failure(CommandResultStatus.ValidationFailed, "statistics.dataset.missing", "No dataset is open.");
        try
        {
            request.Validate(dataset);
            var result = await operation(request, cancellationToken).ConfigureAwait(false);
            cancellationToken.ThrowIfCancellationRequested();
            return store.IsCurrent(request.DatasetId, request.DatasetVersion)
                ? CommandResult<T>.Success(result)
                : CommandResult<T>.Failure(CommandResultStatus.Conflict, "statistics.stale-result", "The analysis completed for an obsolete dataset version.");
        }
        catch (OperationCanceledException) { return CommandResult<T>.Failure(CommandResultStatus.Canceled, "statistics.canceled", "The statistical analysis was canceled."); }
        catch (InvalidOperationException exception) { return CommandResult<T>.Failure(CommandResultStatus.Conflict, "statistics.invalid-request", exception.Message); }
        catch (ArgumentException exception) { return CommandResult<T>.Validation([new("statistics.invalid-request", exception.Message)]); }
    }

    public async Task<CommandResult<T>> RunAsync<T>(StatisticalDataset dataset, StatisticalAnalysisRequest request, Func<StatisticalAnalysisRequest, CancellationToken, Task<T>> operation, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(dataset); ArgumentNullException.ThrowIfNull(operation);
        try
        {
            request.Validate(dataset);
            var requestId = Interlocked.Increment(ref _requestSequence);
            var result = await operation(request, cancellationToken).ConfigureAwait(false);
            cancellationToken.ThrowIfCancellationRequested();
            if (dataset.Version != request.DatasetVersion) return CommandResult<T>.Failure(CommandResultStatus.Conflict, "statistics.stale-result", "The analysis completed for an obsolete dataset version.");
            _ = requestId;
            return CommandResult<T>.Success(result);
        }
        catch (OperationCanceledException) { return CommandResult<T>.Failure(CommandResultStatus.Canceled, "statistics.canceled", "The statistical analysis was canceled."); }
        catch (InvalidOperationException exception) { return CommandResult<T>.Failure(CommandResultStatus.Conflict, "statistics.invalid-request", exception.Message); }
        catch (ArgumentException exception) { return CommandResult<T>.Validation([new("statistics.invalid-request", exception.Message)]); }
    }
}
