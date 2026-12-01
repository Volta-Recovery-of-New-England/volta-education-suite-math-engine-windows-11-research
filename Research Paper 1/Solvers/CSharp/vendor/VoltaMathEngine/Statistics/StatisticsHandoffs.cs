using VoltaMathEngine.Application;

namespace VoltaMathEngine.Statistics;

public sealed record StatisticalDatasetReference(
    DatasetIdentity DatasetId,
    DocumentIdentity DocumentId,
    long DatasetVersion,
    string DocumentType = "statistics-dataset")
{
    public StatisticalDatasetReference Validate()
    {
        if (DatasetId.Value == Guid.Empty || DocumentId.Value == Guid.Empty || DatasetVersion < 1 || string.IsNullOrWhiteSpace(DocumentType))
            throw new ArgumentException("The statistical dataset reference is invalid.");
        return this;
    }
}

public sealed record StatisticalResultHandoff(
    string HandoffId,
    StatisticalResult Result,
    StatisticsHandoffTarget Target,
    DatasetIdentity DatasetId,
    long DatasetVersion,
    IReadOnlySet<DatasetRowIdentity> SourceRows,
    string? DestinationId = null)
{
    public StatisticalResultHandoff Validate(StatisticalDataset dataset)
    {
        ArgumentNullException.ThrowIfNull(dataset);
        ArgumentNullException.ThrowIfNull(Result);
        if (string.IsNullOrWhiteSpace(HandoffId) || DatasetId != dataset.Id || DatasetVersion != dataset.Version || Result.DatasetId != dataset.Id || Result.DatasetVersion != dataset.Version)
            throw new ArgumentException("The statistical result handoff is stale or does not belong to the dataset.");
        if (SourceRows is null || SourceRows.Any(row => dataset.Rows.All(candidate => candidate.Id != row)))
            throw new ArgumentException("The statistical result handoff contains an unknown source row.");
        if (!Enum.IsDefined(Target)) throw new ArgumentException("The statistical handoff target is invalid.");
        return this;
    }
}

public enum StatisticsHandoffTarget { Calculator, Notes, Graphs, History }

public sealed class StatisticsWorkspaceReferenceService
{
    private readonly StatisticsWorkspaceAdapter _adapter;

    public StatisticsWorkspaceReferenceService(StatisticsWorkspaceAdapter? adapter = null) => _adapter = adapter ?? new();

    public (MathDocument Document, StatisticalDatasetReference Reference) CreateDocumentReference(StatisticalDataset dataset, DocumentIdentity? documentId = null)
    {
        ArgumentNullException.ThrowIfNull(dataset);
        var document = _adapter.CreateDocument(dataset, documentId);
        return (document, new StatisticalDatasetReference(dataset.Id, document.Id, dataset.Version).Validate());
    }

    public StatisticalDataset Resolve(WorkspaceAggregate workspace, StatisticalDatasetReference reference)
    {
        ArgumentNullException.ThrowIfNull(workspace);
        ArgumentNullException.ThrowIfNull(reference);
        reference.Validate();
        var document = workspace.Documents.SingleOrDefault(candidate => candidate.Id == reference.DocumentId);
        if (document is null) throw new KeyNotFoundException("The referenced statistical dataset document was not found.");
        var dataset = _adapter.ReadDocument(document);
        if (dataset.Id != reference.DatasetId || dataset.Version != reference.DatasetVersion)
            throw new InvalidOperationException("The referenced statistical dataset is stale or has been replaced.");
        return dataset;
    }
}

public sealed class StatisticsResultHandoffService
{
    public StatisticalResultHandoff Create(StatisticalResult result, StatisticsHandoffTarget target, StatisticalDataset dataset, IEnumerable<DatasetRowIdentity>? sourceRows = null, string? destinationId = null)
    {
        ArgumentNullException.ThrowIfNull(result);
        ArgumentNullException.ThrowIfNull(dataset);
        var handoff = new StatisticalResultHandoff(Guid.NewGuid().ToString("N"), result, target, dataset.Id, dataset.Version, (sourceRows ?? []).ToHashSet(), destinationId);
        return handoff.Validate(dataset);
    }
}
