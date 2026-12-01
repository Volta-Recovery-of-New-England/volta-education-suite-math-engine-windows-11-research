namespace VoltaMathEngine.Formulas;

/// <summary>Maintains a local back/forward trail for formula detail navigation.</summary>
public sealed class FormulaNavigationHistory
{
    private readonly List<string> _entries = [];
    private int _current = -1;

    public string? Current => _current >= 0 ? _entries[_current] : null;
    public bool CanGoBack => _current > 0;
    public bool CanGoForward => _current >= 0 && _current < _entries.Count - 1;

    public void Navigate(string formulaId)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(formulaId);
        if (Current == formulaId) return;
        if (_current < _entries.Count - 1) _entries.RemoveRange(_current + 1, _entries.Count - _current - 1);
        _entries.Add(formulaId);
        _current = _entries.Count - 1;
    }

    public string? Back() => CanGoBack ? _entries[--_current] : null;
    public string? Forward() => CanGoForward ? _entries[++_current] : null;
}

/// <summary>Connects formula relationship edges to a validated, back/forward detail-navigation trail.</summary>
public sealed class FormulaRelatedNavigationService
{
    private readonly IReadOnlyDictionary<string, FormulaLibraryEntry> _entries;
    private readonly FormulaRelationshipGraph _graph;

    public FormulaRelatedNavigationService(IEnumerable<FormulaLibraryEntry> entries, FormulaNavigationHistory? history = null)
    {
        ArgumentNullException.ThrowIfNull(entries);
        var catalog = entries.Select(entry => entry.Validate()).ToArray();
        _entries = catalog.ToDictionary(entry => entry.Id, StringComparer.Ordinal);
        _graph = new FormulaRelationshipGraph(catalog);
        History = history ?? new FormulaNavigationHistory();
        if (History.Current is { } current && !_entries.ContainsKey(current))
            throw new KeyNotFoundException($"Formula '{current}' in navigation history is not in the current catalog.");
    }

    public FormulaNavigationHistory History { get; }
    public FormulaLibraryEntry? Current => History.Current is { } id ? _entries[id] : null;

    public IReadOnlyList<(FormulaRelationshipEdge Relationship, FormulaLibraryEntry Formula)> Related()
    {
        if (History.Current is not { } current) return [];
        return _graph.GetRelated(current).Select(edge => (edge, _entries[edge.TargetFormulaId])).ToArray();
    }

    public FormulaLibraryEntry NavigateTo(string formulaId)
    {
        if (!_entries.TryGetValue(formulaId, out var entry)) throw new KeyNotFoundException($"Formula '{formulaId}' is not in the current catalog.");
        History.Navigate(formulaId);
        return entry;
    }

    public FormulaLibraryEntry NavigateRelated(string formulaId)
    {
        if (History.Current is not { } current || !_graph.GetRelated(current).Any(edge => edge.TargetFormulaId == formulaId))
            throw new KeyNotFoundException($"Formula '{formulaId}' is not related to the current formula.");
        return NavigateTo(formulaId);
    }

    public FormulaLibraryEntry? Back() => History.Back() is { } id ? _entries[id] : null;
    public FormulaLibraryEntry? Forward() => History.Forward() is { } id ? _entries[id] : null;
}
