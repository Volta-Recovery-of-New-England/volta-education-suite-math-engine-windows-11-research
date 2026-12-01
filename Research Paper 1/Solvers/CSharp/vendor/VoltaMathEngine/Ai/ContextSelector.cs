namespace VoltaMathEngine.Ai;

public sealed record ContextSelectionResult(
    IReadOnlyList<ContextItem> Items,
    IReadOnlyList<string> Diagnostics,
    int TotalTokenCost);

public sealed class ContextSelector
{
    public ContextSelectionResult Select(IEnumerable<ContextItem> source, int maxTokenCost)
    {
        if (source is null || maxTokenCost <= 0) throw new ArgumentException("Context selection input is invalid.");
        var candidates = source.Select(item => item.Validate()).ToArray();
        var required = candidates.Where(IsRequired).ToArray();
        var requiredCost = required.Sum(item => item.TokenCost);
        if (requiredCost > maxTokenCost)
        {
            throw new ArgumentException("The context budget cannot retain required mathematical evidence.");
        }

        var ranked = candidates
            .OrderByDescending(Authority)
            .ThenByDescending(item => item.Relevance)
            .ThenByDescending(item => item.Priority)
            .ThenBy(item => item.Type)
            .ThenBy(item => item.Provenance, StringComparer.Ordinal)
            .ThenBy(item => item.Content, StringComparer.Ordinal)
            .ToArray();
        var retained = new List<ContextItem>(required);
        var retainedKeys = retained.Select(Key).ToHashSet(StringComparer.Ordinal);
        var total = requiredCost;
        foreach (var item in ranked)
        {
            if (retainedKeys.Contains(Key(item)) || total + item.TokenCost > maxTokenCost) continue;
            retained.Add(item);
            retainedKeys.Add(Key(item));
            total += item.TokenCost;
        }

        var diagnostics = retained.Count == candidates.Length
            ? Array.Empty<string>()
            : new[] { $"trimmed={candidates.Length - retained.Count}; retained={retained.Count}; token-cost={total}; budget={maxTokenCost}" };
        return new ContextSelectionResult(retained.OrderByDescending(Authority).ThenByDescending(item => item.Relevance).ThenBy(item => item.Content, StringComparer.Ordinal).ToArray(), diagnostics, total);
    }

    private static bool IsRequired(ContextItem item) =>
        item.Verification == ContextVerification.Verified && (item.Type is ContextItemType.Expression or ContextItemType.Derivation or ContextItemType.ToolResult);

    private static int Authority(ContextItem item) =>
        (item.Verification == ContextVerification.Verified ? 100 : item.Verification == ContextVerification.Unverified ? 40 : 10)
        + item.Type switch
        {
            ContextItemType.Expression => 30,
            ContextItemType.Derivation => 30,
            ContextItemType.ToolResult => 20,
            ContextItemType.Workspace => 10,
            _ => 0
        };

    private static string Key(ContextItem item) => $"{item.Type}|{item.Provenance}|{item.Content}";
}
