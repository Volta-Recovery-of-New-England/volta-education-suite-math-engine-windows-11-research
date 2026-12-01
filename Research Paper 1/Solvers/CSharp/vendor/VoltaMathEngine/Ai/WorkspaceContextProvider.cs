namespace VoltaMathEngine.Ai;

public sealed record WorkspaceContextSnapshot(Guid WorkspaceId, string? ActiveExpression, string? ActiveDerivation, IReadOnlyDictionary<string, string> DocumentMetadata);
public sealed record WorkspaceContextRequest(Guid WorkspaceId, bool IncludeExpression, bool IncludeDerivation, bool IncludeDocumentMetadata, IReadOnlyDictionary<string, string> InclusionReasons, IReadOnlySet<string>? SelectedDocumentKeys = null);
public sealed class WorkspaceContextProvider
{
    public IReadOnlyList<ContextItem> Build(WorkspaceContextSnapshot snapshot, WorkspaceContextRequest request)
    {
        if (snapshot.WorkspaceId != request.WorkspaceId) return [];
        var context = new StructuredAiContext();
        if (request.IncludeExpression && snapshot.ActiveExpression is not null) { RequireReason("expression", request); context.Add(new(ContextItemType.Expression, snapshot.ActiveExpression, "active-workspace-expression", 10, 1, ContextVerification.Verified, Math.Max(1, snapshot.ActiveExpression.Length / 4))); }
        if (request.IncludeDerivation && snapshot.ActiveDerivation is not null) { RequireReason("derivation", request); context.Add(new(ContextItemType.Derivation, snapshot.ActiveDerivation, "active-workspace-derivation", 8, .9, ContextVerification.Verified, Math.Max(1, snapshot.ActiveDerivation.Length / 4))); }
        if (request.IncludeDocumentMetadata) { RequireReason("document-metadata", request); if (request.SelectedDocumentKeys is null) throw new ArgumentException("Selected document metadata keys are required."); foreach (var item in snapshot.DocumentMetadata.Where(pair => request.SelectedDocumentKeys.Contains(pair.Key)).OrderBy(pair => pair.Key, StringComparer.Ordinal)) context.Add(new(ContextItemType.Workspace, $"{item.Key}: {item.Value}", "selected-document-metadata", 2, .2, ContextVerification.Unknown, Math.Max(1, item.Value.Length / 4))); }
        return context.OrderedItems;
    }
    private static void RequireReason(string category, WorkspaceContextRequest request) { if (!request.InclusionReasons.TryGetValue(category, out var reason) || string.IsNullOrWhiteSpace(reason)) throw new ArgumentException($"An explicit inclusion reason is required for {category}."); }
}
