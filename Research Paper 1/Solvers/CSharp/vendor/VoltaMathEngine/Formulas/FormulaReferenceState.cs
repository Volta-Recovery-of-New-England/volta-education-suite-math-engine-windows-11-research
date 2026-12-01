namespace VoltaMathEngine.Formulas;

using System.Text.Json;

public sealed record FormulaReferenceSnapshot(IReadOnlyList<string> FavoriteFormulaIds, IReadOnlyList<string> RecentFormulaIds);

/// <summary>Local formula references with deterministic, bounded recent history.</summary>
public sealed class FormulaReferenceState(IEnumerable<FormulaLibraryEntry> catalog, int recentLimit = 20)
{
    private readonly HashSet<string> _knownIds = (catalog ?? throw new ArgumentNullException(nameof(catalog)))
        .Select(entry => entry.Validate().Id).ToHashSet(StringComparer.Ordinal);
    private readonly HashSet<string> _favorites = new(StringComparer.Ordinal);
    private readonly LinkedList<string> _recent = new();

    public FormulaReferenceState(IEnumerable<FormulaLibraryEntry> catalog, FormulaReferenceSnapshot snapshot, int recentLimit = 20)
        : this(catalog, recentLimit)
    {
        ArgumentNullException.ThrowIfNull(snapshot);
        if (snapshot.FavoriteFormulaIds is null || snapshot.RecentFormulaIds is null)
            throw new ArgumentException("Formula reference snapshots require favorite and recent collections.", nameof(snapshot));
        foreach (var id in snapshot.FavoriteFormulaIds.Where(_knownIds.Contains)) SetFavorite(id, true);
        foreach (var id in snapshot.RecentFormulaIds.Reverse().Where(_knownIds.Contains)) RecordUse(id);
    }

    public void SetFavorite(string formulaId, bool isFavorite)
    {
        EnsureKnown(formulaId);
        if (isFavorite) _favorites.Add(formulaId); else _favorites.Remove(formulaId);
    }

    public void RecordUse(string formulaId)
    {
        EnsureKnown(formulaId);
        _recent.Remove(formulaId);
        _recent.AddFirst(formulaId);
        while (_recent.Count > RecentLimit) _recent.RemoveLast();
    }

    public FormulaReferenceSnapshot Snapshot() => new(_favorites.OrderBy(id => id, StringComparer.Ordinal).ToArray(), _recent.ToArray());
    public string Serialize() => JsonSerializer.Serialize(Snapshot());
    public static FormulaReferenceState Deserialize(IEnumerable<FormulaLibraryEntry> catalog, string serialized, int recentLimit = 20)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(serialized);
        var snapshot = JsonSerializer.Deserialize<FormulaReferenceSnapshot>(serialized)
            ?? throw new ArgumentException("Formula reference data is empty.", nameof(serialized));
        if (snapshot.FavoriteFormulaIds is null || snapshot.RecentFormulaIds is null) throw new ArgumentException("Formula reference data is incomplete.", nameof(serialized));
        return new FormulaReferenceState(catalog, snapshot, recentLimit);
    }
    private int RecentLimit { get; } = recentLimit > 0 ? recentLimit : throw new ArgumentOutOfRangeException(nameof(recentLimit));
    private void EnsureKnown(string id)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(id);
        if (!_knownIds.Contains(id)) throw new KeyNotFoundException($"Formula '{id}' is not in the catalog.");
    }
}

/// <summary>Reads and writes formula references through MU1's atomic local-file persistence contract.</summary>
public sealed class FormulaReferenceStateStore(VoltaMathEngine.Application.AtomicFileStore? fileStore = null)
{
    private readonly VoltaMathEngine.Application.AtomicFileStore _fileStore = fileStore ?? new();

    public FormulaReferenceState Load(string path, IEnumerable<FormulaLibraryEntry> catalog, int recentLimit = 20)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(path);
        ArgumentNullException.ThrowIfNull(catalog);
        return File.Exists(path)
            ? FormulaReferenceState.Deserialize(catalog, File.ReadAllText(path), recentLimit)
            : new FormulaReferenceState(catalog, recentLimit);
    }

    public void Save(string path, FormulaReferenceState state)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(path);
        ArgumentNullException.ThrowIfNull(state);
        _fileStore.Save(path, state.Serialize());
    }
}
