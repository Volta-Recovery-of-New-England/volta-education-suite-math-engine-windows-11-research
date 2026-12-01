using VoltaMathEngine.Application;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Statistics;

public sealed record StatisticsPageState(bool IsOpen, DatasetIdentity? SelectedDatasetId, DatasetColumnIdentity? SelectedColumnId, StatisticalResult? LastResult, object? SelectedPlot, IReadOnlyList<StatisticsSelection>? Selections = null);

public sealed class StatisticalDatasetStore
{
    private readonly object _gate = new();
    private StatisticalDataset? _current;
    public event EventHandler<StatisticalDataset>? Changed;
    public StatisticalDataset? Current { get { lock (_gate) return _current; } }
    public void Open(StatisticalDataset dataset) { ArgumentNullException.ThrowIfNull(dataset); lock (_gate) _current = dataset; Changed?.Invoke(this, dataset); }
    public bool TryUpdate(Func<StatisticalDataset, StatisticalDataset> update)
    {
        ArgumentNullException.ThrowIfNull(update); StatisticalDataset? changed;
        lock (_gate) { if (_current is null) return false; changed = update(_current); if (changed.Id != _current.Id || changed.Version <= _current.Version) throw new InvalidOperationException("Dataset updates must preserve identity and advance version."); _current = changed; }
        Changed?.Invoke(this, changed); return true;
    }
    public bool IsCurrent(DatasetIdentity id, long version) { lock (_gate) return _current?.Id == id && _current.Version == version; }
}

public sealed class StatisticsPage
{
    public const string RouteId = "statistics";
    private readonly DescriptiveStatisticsService _descriptive = new();
    public StatisticsPage(StatisticalDatasetStore? datasets = null) => Datasets = datasets ?? new();
    public StatisticalDatasetStore Datasets { get; }
    public StatisticsPageState State { get; private set; } = new(false, null, null, null, null);
    public void Open() => State = State with { IsOpen = true };
    public void CreateDataset(StatisticalDataset dataset) { Datasets.Open(dataset); Open(); SelectDataset(dataset.Id); }
    public void Register(ViewRouter router, NavigationState navigation)
    {
        ArgumentNullException.ThrowIfNull(router); ArgumentNullException.ThrowIfNull(navigation); navigation.SetRouteAvailability(RouteId, NavigationAvailability.Available); router.Register(new RouteDefinition(RouteId, _ => this));
    }
    public RouteResult Open(ViewRouter router, NavigationState navigation)
    {
        ArgumentNullException.ThrowIfNull(router); ArgumentNullException.ThrowIfNull(navigation); var result = router.Navigate(RouteId); if (result.IsSuccess) { navigation.Open(RouteId); Open(); } return result;
    }
    public void SelectDataset(DatasetIdentity id)
    {
        var dataset = Datasets.Current ?? throw new InvalidOperationException("No dataset is open.");
        if (dataset.Id != id) throw new KeyNotFoundException("Dataset is not available.");
        State = State with { IsOpen = true, SelectedDatasetId = id, SelectedColumnId = dataset.Columns.Count == 0 ? null : dataset.Columns[0].Id };
    }
    public void SelectColumn(DatasetColumnIdentity id)
    {
        var dataset = Datasets.Current ?? throw new InvalidOperationException("No dataset is open.");
        dataset.Column(id); State = State with { SelectedColumnId = id };
    }
    public CommandResult<StatisticalResult> ComputeSummary(StatisticalAnalysisRequest request)
    {
        var dataset = Datasets.Current;
        if (!State.IsOpen || dataset is null) return CommandResult<StatisticalResult>.Failure(CommandResultStatus.ValidationFailed, "statistics.page.closed", "Statistics page is not open with a dataset.");
        try { var result = _descriptive.ToResult(dataset, request); State = State with { LastResult = result }; return CommandResult<StatisticalResult>.Success(result); }
        catch (ArgumentException exception) { return CommandResult<StatisticalResult>.Validation([new("statistics.summary.invalid", exception.Message)]); }
        catch (InvalidOperationException exception) { return CommandResult<StatisticalResult>.Failure(CommandResultStatus.Conflict, "statistics.summary.stale", exception.Message); }
    }
    public void SetPlot(object plot) => State = State with { SelectedPlot = plot ?? throw new ArgumentNullException(nameof(plot)) };
    public void Select(StatisticsSelection selection)
    {
        var dataset = Datasets.Current ?? throw new InvalidOperationException("No dataset is open.");
        selection.Validate(dataset);
        State = State with { Selections = (State.Selections ?? []).Append(selection).ToArray() };
    }
    public StatisticsRenderModel Render(IStatisticsRenderer? renderer = null) => (renderer ?? new StatisticsRenderer()).Render(State, State.Selections);
}
