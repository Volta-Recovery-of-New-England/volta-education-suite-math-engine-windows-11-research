namespace VoltaMathEngine.Ui;

public enum NavigationAvailability { Available, Restricted, Unavailable }
public enum CloseDecision { Close, KeepOpen, SaveAndClose }
public sealed record NavigationSnapshot(string WorkspaceId, IReadOnlyList<string> Documents, string? SelectedDocument, string? Overlay);

public sealed class NavigationState
{
    private readonly List<string> _documents = [];
    private readonly Dictionary<string, NavigationAvailability> _routeAvailability = new(StringComparer.Ordinal);
    public string WorkspaceId { get; private set; } = "default";
    public IReadOnlyList<string> Documents => _documents.ToArray();
    public string? SelectedDocument { get; private set; }
    public string? Overlay { get; private set; }
    public void SetWorkspace(string workspaceId)
    {
        if (string.IsNullOrWhiteSpace(workspaceId)) throw new ArgumentException("Workspace identity is required.", nameof(workspaceId));
        WorkspaceId = workspaceId; SelectedDocument = null; Overlay = null; _documents.Clear();
    }
    public void SetRouteAvailability(string route, NavigationAvailability availability)
    {
        if (string.IsNullOrWhiteSpace(route)) throw new ArgumentException("Route identity is required.", nameof(route));
        _routeAvailability[route] = availability;
    }
    public NavigationAvailability GetRouteAvailability(string route) => _routeAvailability.TryGetValue(route, out var availability) ? availability : NavigationAvailability.Available;
    public void Open(string documentId)
    {
        if (string.IsNullOrWhiteSpace(documentId)) throw new ArgumentException("Document identity is required.", nameof(documentId));
        if (GetRouteAvailability(documentId) != NavigationAvailability.Available) throw new InvalidOperationException("The requested route is unavailable or restricted.");
        if (!_documents.Contains(documentId, StringComparer.Ordinal)) _documents.Add(documentId);
        SelectedDocument = documentId;
    }
    public void Select(string documentId) { if (!_documents.Contains(documentId, StringComparer.Ordinal)) throw new KeyNotFoundException("The document is not open."); SelectedDocument = documentId; }
    public bool Close(string documentId, CloseDecision decision)
    {
        if (decision == CloseDecision.KeepOpen) return false;
        if (!_documents.Remove(documentId)) return false;
        SelectedDocument = SelectedDocument == documentId ? _documents.LastOrDefault() : SelectedDocument;
        return true;
    }
    public void Reorder(string documentId, int index)
    {
        if (index < 0 || index >= _documents.Count) throw new ArgumentOutOfRangeException(nameof(index));
        if (!_documents.Remove(documentId)) throw new KeyNotFoundException("The document is not open.");
        _documents.Insert(index, documentId);
    }
    public void ShowOverlay(string overlay) { if (string.IsNullOrWhiteSpace(overlay)) throw new ArgumentException("Overlay identity is required.", nameof(overlay)); Overlay = overlay; }
    public void DismissOverlay() => Overlay = null;
    public NavigationSnapshot Snapshot() => new(WorkspaceId, Documents, SelectedDocument, Overlay);
}
