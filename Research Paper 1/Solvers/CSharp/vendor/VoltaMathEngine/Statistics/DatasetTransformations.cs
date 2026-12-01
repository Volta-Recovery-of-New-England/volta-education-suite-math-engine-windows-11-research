using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Statistics;

public enum DatasetTransformationKind { Select, Filter, Derive, Standardize, Center, Scale, LogTransform, Recode }
public sealed record DatasetTransformation(string Id, DatasetTransformationKind Kind, IReadOnlySet<DatasetColumnIdentity> Dependencies, IReadOnlySet<DatasetColumnIdentity> Outputs, string Definition)
{
    public DatasetTransformation Validate()
    {
        var viewOnly = Kind is DatasetTransformationKind.Select or DatasetTransformationKind.Filter;
        if (string.IsNullOrWhiteSpace(Id) || (!viewOnly && Outputs.Count == 0) || (viewOnly && Outputs.Count != 0) || Dependencies.Overlaps(Outputs)) throw new ArgumentException("Dataset transformation identity or lineage is invalid.");
        return this;
    }
}
public sealed record DatasetTransformationPipeline(IReadOnlyList<DatasetTransformation> Steps, IReadOnlySet<DatasetColumnIdentity>? SourceColumns = null)
{
    public DatasetTransformationPipeline Validate()
    {
        var steps = Steps ?? throw new ArgumentNullException(nameof(Steps)); var ids = new HashSet<string>(StringComparer.Ordinal); var available = SourceColumns is null ? [] : new HashSet<DatasetColumnIdentity>(SourceColumns);
        foreach (var step in steps) { step.Validate(); if (!ids.Add(step.Id)) throw new ArgumentException("Transformation identities must be unique."); if (!step.Dependencies.IsSubsetOf(available) && step.Dependencies.Count > 0) throw new InvalidOperationException("Transformation dependencies must refer to source or earlier output columns."); available.UnionWith(step.Outputs); }
        return this;
    }
}

public sealed record DatasetView(StatisticalDataset Source, IReadOnlyList<DatasetRowIdentity> RowOrder, IReadOnlyList<DatasetTransformation> Lineage)
{
    public DatasetView Validate() { if (RowOrder.Any(row => Source.Rows.All(candidate => candidate.Id != row))) throw new ArgumentException("Dataset view contains an unknown row."); return this; }
}
public sealed record DatasetTransformationResult(StatisticalDataset Dataset, DatasetTransformation Transformation, IReadOnlyList<StatisticalDiagnostic> Diagnostics);

public sealed class DatasetTransformationService
{
    public DatasetView Filter(StatisticalDataset dataset, IEnumerable<AnalysisFilter> filters)
    {
        var result = new DatasetFilterService().Apply(dataset, filters); return new DatasetView(dataset, result.IncludedRows, new[] { new DatasetTransformation("filter", DatasetTransformationKind.Filter, filters.Select(filter => dataset.Columns.First(column => string.Equals(column.Name, filter.ColumnName, StringComparison.OrdinalIgnoreCase)).Id).ToHashSet(), new HashSet<DatasetColumnIdentity>(), string.Join(" and ", filters.Select(filter => filter.ColumnName + filter.Operator))) }).Validate();
    }
    public DatasetView Sort(StatisticalDataset dataset, IReadOnlyList<DatasetColumnIdentity> columns, bool descending = false)
    {
        if (columns.Count == 0 || columns.Any(column => dataset.Columns.All(candidate => candidate.Id != column))) throw new ArgumentException("Sort columns are invalid.");
        IEnumerable<DatasetRow> order = dataset.Rows.OrderBy(row => SortKey(row.Get(columns[0]))); if (descending) order = order.Reverse(); return new DatasetView(dataset, order.Select(row => row.Id).ToArray(), new[] { new DatasetTransformation("sort", DatasetTransformationKind.Select, columns.ToHashSet(), new HashSet<DatasetColumnIdentity>(), string.Join(",", columns)) }).Validate();
    }
    public DatasetView Sort(StatisticalDataset dataset, IReadOnlyList<(DatasetColumnIdentity ColumnId, bool Descending)> keys)
    {
        if (keys is null || keys.Count == 0) throw new ArgumentException("Sort keys are required.");
        if (keys.Any(key => dataset.Columns.All(column => column.Id != key.ColumnId))) throw new ArgumentException("Sort columns are invalid.");
        IOrderedEnumerable<DatasetRow>? ordered = null;
        foreach (var key in keys) ordered = ordered is null ? (key.Descending ? dataset.Rows.OrderByDescending(row => SortKey(row.Get(key.ColumnId))) : dataset.Rows.OrderBy(row => SortKey(row.Get(key.ColumnId)))) : (key.Descending ? ordered.ThenByDescending(row => SortKey(row.Get(key.ColumnId))) : ordered.ThenBy(row => SortKey(row.Get(key.ColumnId))));
        return new DatasetView(dataset, ordered!.Select(row => row.Id).ToArray(), new[] { new DatasetTransformation("sort", DatasetTransformationKind.Select, keys.Select(key => key.ColumnId).ToHashSet(), new HashSet<DatasetColumnIdentity>(), string.Join(",", keys.Select(key => $"{key.ColumnId}:{key.Descending}"))) }).Validate();
    }
    public DatasetTransformationResult ApplyNumeric(StatisticalDataset dataset, DatasetColumnIdentity sourceColumn, DatasetColumn outputColumn, DatasetTransformationKind kind, IReadOnlyDictionary<string, string>? recode = null)
    {
        if (kind is not (DatasetTransformationKind.Standardize or DatasetTransformationKind.Center or DatasetTransformationKind.Scale or DatasetTransformationKind.LogTransform or DatasetTransformationKind.Recode)) throw new ArgumentException("The transformation kind is not a supported numeric transformation.");
        var source = dataset.Column(sourceColumn); if (source.Type != DatasetColumnType.Numeric && kind != DatasetTransformationKind.Recode) throw new ArgumentException("Numeric transformations require a numeric source column.");
        var numbers = dataset.Rows.Select(row => row.Get(sourceColumn)).Where(value => value.Kind == DatasetValueKind.Numeric).Select(value => value.Number!.ToDouble()).ToArray(); var mean = numbers.Length == 0 ? 0 : numbers.Average(); var deviation = numbers.Length <= 1 ? 0 : Math.Sqrt(numbers.Sum(value => Math.Pow(value - mean, 2)) / numbers.Length); var diagnostics = new List<StatisticalDiagnostic>();
        var values = dataset.Rows.Select(row =>
        {
            var value = row.Get(sourceColumn); if (value.IsMissing) return (row.Id, DatasetValue.Missing);
            if (kind == DatasetTransformationKind.Recode) return (row.Id, recode is not null && value.Text is not null && recode.TryGetValue(value.Text, out var mapped) ? DatasetValue.TextValue(mapped) : value);
            if (value.Kind != DatasetValueKind.Numeric) { diagnostics.Add(new("dataset.transform.non-numeric", "A numeric transformation excluded a non-numeric source value.")); return (row.Id, DatasetValue.Missing); }
            var number = value.Number!.ToDouble(); var transformed = kind switch { DatasetTransformationKind.Standardize => deviation == 0 ? 0 : (number - mean) / deviation, DatasetTransformationKind.Center => number - mean, DatasetTransformationKind.Scale => number * (deviation == 0 ? 1 : deviation), DatasetTransformationKind.LogTransform when number > 0 => Math.Log(number), _ => double.NaN };
            if (!double.IsFinite(transformed)) { diagnostics.Add(new("dataset.transform.domain", "The transformation excluded a value outside its mathematical domain.")); return (row.Id, DatasetValue.Missing); }
            return (row.Id, DatasetValue.Numeric(NumericValue.Approximate(transformed)));
        }).ToArray();
        var transformation = new DatasetTransformation($"{kind.ToString().ToLowerInvariant()}-{outputColumn.Id}", kind, new HashSet<DatasetColumnIdentity> { sourceColumn }, new HashSet<DatasetColumnIdentity> { outputColumn.Id }, kind.ToString());
        var output = outputColumn with { SourceExpression = kind.ToString(), SourceDependencies = new HashSet<DatasetColumnIdentity> { sourceColumn } };
        return new(dataset.AddColumn(output, values), transformation, diagnostics);
    }
    public DatasetTransformationPipeline Add(DatasetTransformationPipeline pipeline, DatasetTransformation transformation) => new DatasetTransformationPipeline((pipeline.Steps ?? []).Append(transformation.Validate()).ToArray(), pipeline.SourceColumns).Validate();
    private static (int Kind, double Number, string Text) SortKey(DatasetValue value) => value.Kind switch { DatasetValueKind.Missing => (0, 0, string.Empty), DatasetValueKind.Numeric => (1, value.Number!.ToDouble(), string.Empty), DatasetValueKind.Text => (2, 0, value.Text!), DatasetValueKind.Boolean => (3, value.Boolean ? 1 : 0, string.Empty), _ => (4, 0, string.Empty) };
}
