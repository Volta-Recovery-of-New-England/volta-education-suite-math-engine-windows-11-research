using VoltaMathEngine.Graphing;
using VoltaMathEngine.Application;

namespace VoltaMathEngine.Statistics;

public sealed record StatisticsEndToEndResult(StatisticalDataset Dataset, ScalarSummaryResult Summary, ScatterPlotState Scatter, RegressionModelContract Regression, GraphRegressionModelContract GraphRegression, IReadOnlyList<StatisticalDiagnostic> Diagnostics);

public sealed class StatisticsEndToEndHarness
{
    public CsvImportResult InspectImport(string csv, string name = "analysis", CsvImportOptions? options = null) => new CsvDatasetCodec().Import(csv, name, options);

    public StatisticsProviderCapability InspectProvider(StatisticsProviderKind kind, StatisticsProviderRegistry? providers = null) =>
        (providers ?? StatisticsProviderRegistry.CreateVitalProviders()).Capability(kind);

    public Task<CommandResult<StatisticalResult>> RunProviderAsync(StatisticsProviderKind kind, StatisticalDataset dataset, StatisticalAnalysisRequest request, StatisticsProviderRegistry? providers = null, CancellationToken cancellationToken = default) =>
        (providers ?? StatisticsProviderRegistry.CreateVitalProviders()).ExecuteAsync(kind, dataset, request, cancellationToken);

    public Task<CommandResult<StatisticalResult>> RunIntervalAsync(StatisticalDataset dataset, StatisticalAnalysisRequest request, StatisticalIntervalRequest interval, StatisticsProviderRegistry? providers = null, CancellationToken cancellationToken = default) =>
        new StatisticalProviderWorkflow(providers).RunIntervalAsync(dataset, request, interval, cancellationToken);

    public Task<CommandResult<StatisticalResult>> RunHypothesisTestAsync(StatisticalDataset dataset, StatisticalAnalysisRequest request, StatisticalHypothesisTestRequest test, StatisticsProviderRegistry? providers = null, CancellationToken cancellationToken = default) =>
        new StatisticalProviderWorkflow(providers).RunHypothesisTestAsync(dataset, request, test, cancellationToken);

    public Task<CommandResult<StatisticalResult>> RunSamplingAsync(StatisticalDataset dataset, StatisticalAnalysisRequest request, StatisticalSamplingRequest sampling, StatisticsProviderRegistry? providers = null, CancellationToken cancellationToken = default) =>
        new StatisticalProviderWorkflow(providers).RunSamplingAsync(dataset, request, sampling, cancellationToken);

    public StatisticsEndToEndResult RunCsv(string csv, string name = "analysis")
    {
        var import = new CsvDatasetCodec().Import(csv, name);
        if (!import.IsSuccess || import.Dataset is null) throw new InvalidOperationException("The end-to-end dataset import failed.");
        var dataset = import.Dataset;
        var numeric = dataset.Columns.Where(column => column.Type == DatasetColumnType.Numeric).Take(2).ToArray();
        if (numeric.Length < 2) throw new InvalidOperationException("The end-to-end harness requires two numeric columns.");
        var request = new StatisticalAnalysisRequest(dataset.Id, dataset.Version, [numeric[0].Id, numeric[1].Id]);
        var summary = new DescriptiveStatisticsService().ToResult(dataset, request);
        var scatter = new StatisticalPlotService().Scatter(dataset, numeric[0].Id, numeric[1].Id);
        var regression = new RegressionService().FitSimpleLinear(dataset, numeric[0].Id, numeric[1].Id);
        var domain = new GraphDomainInterval(scatter.Points.Min(point => point.X), scatter.Points.Max(point => point.X));
        var graphRegression = regression.ToGraphContract(domain);
        return new(dataset, summary, scatter, regression, graphRegression, import.Diagnostics.Concat(summary.Diagnostics).Concat(regression.Diagnostics).ToArray());
    }
}
