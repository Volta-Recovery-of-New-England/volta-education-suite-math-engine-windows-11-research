using VoltaMathEngine.Expressions;
using VoltaMathEngine.Verification;

namespace VoltaMathEngine.Application;

public sealed record NoteDerivationStepReference(string NodeId, int Order, string OperationId, string BeforeSource, string AfterSource,
    VerificationStatus Verification, IReadOnlyList<StepExplanationCondition> Conditions, string? ParentNodeId = null, bool IsAlternative = false);

public sealed record NoteDerivationProvenanceLink(string DerivationId, ProvenanceCoverage Coverage, IReadOnlyList<NoteDerivationStepReference> Steps)
{
    public NoteDerivationProvenanceLink Validate()
    {
        if (string.IsNullOrWhiteSpace(DerivationId) || !Enum.IsDefined(Coverage) || Steps is null || Steps.Count == 0 ||
            Steps.Any(step => step is null || string.IsNullOrWhiteSpace(step.NodeId) || step.Order < 1 || string.IsNullOrWhiteSpace(step.OperationId) ||
                string.IsNullOrWhiteSpace(step.BeforeSource) || string.IsNullOrWhiteSpace(step.AfterSource) || !Enum.IsDefined(step.Verification) || step.Conditions is null))
            throw new ArgumentException("Scratchwork derivation links require complete source and provenance references.");
        if (Steps.Select(step => step.NodeId).Distinct(StringComparer.Ordinal).Count() != Steps.Count) throw new ArgumentException("Derivation link node identities must be unique.");
        return this;
    }
}

public sealed record NoteScratchworkState(string GroupId, IReadOnlyList<string> BlockIds, IReadOnlyList<string>? DerivationReferences = null,
    IReadOnlyList<NoteDerivationProvenanceLink>? DerivationLinks = null)
{
    internal NoteScratchworkState ValidateStructure()
    {
        if (string.IsNullOrWhiteSpace(GroupId) || BlockIds is null || BlockIds.Count == 0) throw new ArgumentException("Scratchwork groups require ordered existing block identities.");
        var blockIds = new HashSet<string>(BlockIds.Count, StringComparer.Ordinal);
        foreach (var blockId in BlockIds)
            if (string.IsNullOrWhiteSpace(blockId) || !blockIds.Add(blockId)) throw new ArgumentException("Scratchwork groups require ordered existing block identities.");
        if (DerivationReferences is not null)
            foreach (var reference in DerivationReferences)
                if (string.IsNullOrWhiteSpace(reference)) throw new ArgumentException("Scratchwork derivation references cannot be blank.");
        if (DerivationLinks is not null)
        {
            foreach (var link in DerivationLinks) link.Validate();
            if (DerivationLinks.Select(link => link.DerivationId).Distinct(StringComparer.Ordinal).Count() != DerivationLinks.Count)
                throw new ArgumentException("Scratchwork derivation identities must be unique.");
        }
        return this;
    }
    internal NoteScratchworkState ValidateBlockIdentities(IReadOnlySet<string> blockIds)
    {
        foreach (var id in BlockIds)
            if (!blockIds.Contains(id)) throw new ArgumentException("Scratchwork groups require ordered existing block identities.");
        return this;
    }
    public NoteScratchworkState Validate(IReadOnlyList<NoteBlock> blocks)
    {
        ValidateStructure();
        var blockIds = new HashSet<string>(blocks.Count, StringComparer.Ordinal);
        foreach (var block in blocks) blockIds.Add(block.Id);
        ValidateBlockIdentities(blockIds);
        return this;
    }

    public NoteDerivationProvenanceLink LinkDerivation(HierarchicalDerivation derivation)
    {
        ArgumentNullException.ThrowIfNull(derivation);
        derivation.Validate();
        var steps = new List<NoteDerivationStepReference>();
        void Collect(HierarchicalDerivationNode node, string? parent, bool isAlternative)
        {
            var explanation = new DeterministicStepExplanationBuilder().Build(node.Transformation);
            steps.Add(new(node.Id, steps.Count + 1, node.Transformation.OperationId,
                ExpressionSourceSerializer.Serialize(node.Transformation.Before), ExpressionSourceSerializer.Serialize(node.Transformation.After),
                explanation.Verification, explanation.RequiredConditions ?? [], parent, isAlternative));
            foreach (var child in node.Children) Collect(child, node.Id, false);
            foreach (var alternative in node.Alternatives) Collect(alternative.Root, node.Id, true);
        }
        Collect(derivation.Root, null, false);
        return new NoteDerivationProvenanceLink(derivation.Root.Id, derivation.Coverage, steps).Validate();
    }
}

public sealed record NoteColumnLayout(IReadOnlyList<IReadOnlyList<string>> Columns)
{
    internal IReadOnlyList<string> ValidateStructure()
    {
        if (Columns is null || Columns.Count == 0) throw new ArgumentException("Note columns require unique existing block identities.");
        var columnIds = new List<string>(Columns.Count);
        var identities = new HashSet<string>(Columns.Count, StringComparer.Ordinal);
        foreach (var column in Columns)
        {
            if (column is null || column.Count == 0) throw new ArgumentException("Note columns require unique existing block identities.");
            foreach (var id in column)
                if (!identities.Add(id)) throw new ArgumentException("Note columns require unique existing block identities.");
                else columnIds.Add(id);
        }
        return columnIds;
    }
    internal NoteColumnLayout ValidateBlockIdentities(IReadOnlySet<string> blockIds, IEnumerable<string>? columnIds = null)
    {
        if (columnIds is not null)
        {
            foreach (var id in columnIds)
                if (!blockIds.Contains(id)) throw new ArgumentException("Note columns require unique existing block identities.");
        }
        else
        {
            foreach (var column in Columns)
                foreach (var id in column)
                    if (!blockIds.Contains(id)) throw new ArgumentException("Note columns require unique existing block identities.");
        }
        return this;
    }
    public NoteColumnLayout Validate(IReadOnlyList<NoteBlock> blocks)
    {
        var columnIds = ValidateStructure();
        ArgumentNullException.ThrowIfNull(blocks);
        var blockIds = new HashSet<string>(blocks.Count, StringComparer.Ordinal);
        foreach (var block in blocks) blockIds.Add(block.Id);
        ValidateBlockIdentities(blockIds, columnIds);
        return this;
    }
}

public sealed class NoteAutosaveBridge(AutosaveCoordinator autosave)
{
    private readonly AutosaveCoordinator _autosave = autosave ?? throw new ArgumentNullException(nameof(autosave));
    public void MarkPersistentEdit() => _autosave.MarkDirty();
    public Task FlushAsync(CancellationToken cancellationToken = default) => _autosave.FlushAsync(cancellationToken);
}

public sealed class NoteRecoveryBridge(RecoverySnapshotStore snapshots, IWorkspaceSerializer serializer)
{
    private readonly RecoverySnapshotStore _snapshots = snapshots ?? throw new ArgumentNullException(nameof(snapshots));
    private readonly IWorkspaceSerializer _serializer = serializer ?? throw new ArgumentNullException(nameof(serializer));
    public string Capture(WorkspaceAggregate workspace) { ArgumentNullException.ThrowIfNull(workspace); return _snapshots.Save(_serializer.Serialize(workspace)); }
    public IReadOnlyList<WorkspaceAggregate> LoadValid()
    {
        var workspaces = new List<WorkspaceAggregate>();
        foreach (var snapshot in _snapshots.LoadValid(_serializer)) workspaces.Add(_serializer.Deserialize(snapshot.WorkspaceContent));
        return workspaces;
    }
}

public sealed class NoteBlockTransformService
{
    public NotesDocument Transform(NotesDocument document, string blockId, NoteBlockKind kind)
    {
        ArgumentNullException.ThrowIfNull(document);
        if (string.IsNullOrWhiteSpace(blockId)) throw new KeyNotFoundException("Note block is not present.");
        var current = document.GetBlock(blockId);
        if (current.Kind == kind) return document;
        var transformed = NotesCommandSet.RebuildContent(current with { Kind = kind }, current.Content, current.Id, checked(current.Revision + 1), preserveMathPresentation: (current.Kind is NoteBlockKind.InlineMath or NoteBlockKind.DisplayMath) && (kind is NoteBlockKind.InlineMath or NoteBlockKind.DisplayMath));
        new NotesCommandSet(document).Replace(transformed);
        return document;
    }
}
