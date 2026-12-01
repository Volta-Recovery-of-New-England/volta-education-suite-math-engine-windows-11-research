namespace VoltaMathEngine.Verification;

public sealed record DerivationNavigationEntry(
    string Id,
    string? ParentId,
    HierarchicalDerivationNode Node,
    DerivationAlternative? Branch);

/// <summary>Stable, UI-agnostic selection and history state for keyboard-accessible derivation detail views.</summary>
public sealed class DerivationNavigation
{
    private readonly IReadOnlyDictionary<string, DerivationNavigationEntry> _entries;
    private readonly List<DerivationNavigationEntry> _ordered = [];
    private readonly List<string> _back = [];
    private readonly List<string> _forward = [];
    public string CurrentId { get; private set; }
    public DerivationNavigationEntry Current => _entries[CurrentId];
    public string FocusAutomationId => $"derivation-step:{CurrentId}";

    public DerivationNavigation(HierarchicalDerivation derivation)
    {
        ArgumentNullException.ThrowIfNull(derivation);
        derivation.Validate();
        var entries = new Dictionary<string, DerivationNavigationEntry>(StringComparer.Ordinal);
        Add(derivation.Root, null, null, entries, _ordered);
        _entries = entries;
        CurrentId = derivation.Root.Id;
    }

    /// <summary>Entries in derivation reading order: each node, then its children, then its alternatives.</summary>
    public IReadOnlyList<DerivationNavigationEntry> Entries => _ordered;

    public bool NavigateTo(string id)
    {
        if (!_entries.ContainsKey(id) || id == CurrentId) return false;
        _back.Add(CurrentId);
        CurrentId = id;
        _forward.Clear();
        return true;
    }

    public bool Back()
    {
        if (_back.Count == 0) return false;
        _forward.Add(CurrentId);
        CurrentId = _back[^1];
        _back.RemoveAt(_back.Count - 1);
        return true;
    }

    public bool Forward()
    {
        if (_forward.Count == 0) return false;
        _back.Add(CurrentId);
        CurrentId = _forward[^1];
        _forward.RemoveAt(_forward.Count - 1);
        return true;
    }

    private static void Add(
        HierarchicalDerivationNode node,
        string? parentId,
        DerivationAlternative? branch,
        IDictionary<string, DerivationNavigationEntry> entries,
        List<DerivationNavigationEntry> ordered)
    {
        var entry = new DerivationNavigationEntry(node.Id, parentId, node, branch);
        entries.Add(node.Id, entry);
        ordered.Add(entry);
        foreach (var child in node.Children) Add(child, node.Id, branch, entries, ordered);
        foreach (var alternative in node.Alternatives) Add(alternative.Root, node.Id, alternative, entries, ordered);
    }
}
