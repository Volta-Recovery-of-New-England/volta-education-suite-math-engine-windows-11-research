namespace VoltaMathEngine.Formulas;

public sealed record FormulaRelationshipEdge(string SourceFormulaId, string TargetFormulaId, FormulaRelationshipKind Kind);

/// <summary>Stores navigational links between catalog entries; edges carry no equivalence proof.</summary>
public sealed class FormulaRelationshipGraph
{
    private readonly IReadOnlyDictionary<string, IReadOnlyList<FormulaRelationshipEdge>> _outgoing;

    public FormulaRelationshipGraph(IEnumerable<FormulaLibraryEntry> entries)
    {
        ArgumentNullException.ThrowIfNull(entries);
        var formulas = entries.ToArray();
        if (formulas.Any(entry => entry is null)) throw new ArgumentException("Formula graph entries cannot be null.", nameof(entries));
        foreach (var entry in formulas) entry.Validate();
        var byId = formulas.ToDictionary(entry => entry.Id, StringComparer.Ordinal);
        var outgoing = byId.Keys.ToDictionary(id => id, _ => new List<FormulaRelationshipEdge>(), StringComparer.Ordinal);
        foreach (var entry in formulas)
        foreach (var relationship in entry.RelatedFormulas)
        {
            relationship.Validate();
            if (!byId.ContainsKey(relationship.FormulaId)) throw new ArgumentException($"Formula '{entry.Id}' references missing formula '{relationship.FormulaId}'.", nameof(entries));
            outgoing[entry.Id].Add(new(entry.Id, relationship.FormulaId, relationship.Kind));
            if (relationship.IsBidirectional && relationship.FormulaId != entry.Id)
                outgoing[relationship.FormulaId].Add(new(relationship.FormulaId, entry.Id, relationship.Kind));
        }
        _outgoing = outgoing.ToDictionary(pair => pair.Key,
            pair => (IReadOnlyList<FormulaRelationshipEdge>)pair.Value.Distinct().OrderBy(edge => edge.Kind).ThenBy(edge => edge.TargetFormulaId, StringComparer.Ordinal).ToArray(),
            StringComparer.Ordinal);
    }

    public IReadOnlyList<FormulaRelationshipEdge> GetRelated(string formulaId, IReadOnlySet<FormulaRelationshipKind>? kinds = null)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(formulaId);
        if (!_outgoing.TryGetValue(formulaId, out var edges)) throw new KeyNotFoundException($"Formula '{formulaId}' is not in the relationship graph.");
        return edges.Where(edge => kinds is null || kinds.Contains(edge.Kind)).ToArray();
    }

    public IReadOnlyList<string> Traverse(string formulaId, IReadOnlySet<FormulaRelationshipKind>? kinds = null)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(formulaId);
        if (!_outgoing.ContainsKey(formulaId)) throw new KeyNotFoundException($"Formula '{formulaId}' is not in the relationship graph.");
        var visited = new HashSet<string>(StringComparer.Ordinal) { formulaId };
        var queue = new Queue<string>();
        var ordered = new List<string>();
        queue.Enqueue(formulaId);
        while (queue.TryDequeue(out var current))
        {
            foreach (var edge in GetRelated(current, kinds))
            {
                if (!visited.Add(edge.TargetFormulaId)) continue;
                ordered.Add(edge.TargetFormulaId);
                queue.Enqueue(edge.TargetFormulaId);
            }
        }
        return ordered;
    }
}
