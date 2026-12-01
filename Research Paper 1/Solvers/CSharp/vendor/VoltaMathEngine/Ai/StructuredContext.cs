using System.Text.Json;

namespace VoltaMathEngine.Ai;

public enum ContextItemType { Expression, Derivation, Workspace, UserTurn, ToolResult }
public enum ContextVerification { Verified, Unverified, Unknown }
public sealed record ContextItem(ContextItemType Type, string Content, string Provenance, int Priority, double Relevance, ContextVerification Verification, int TokenCost)
{
    public ContextItem Validate() => string.IsNullOrWhiteSpace(Content) || string.IsNullOrWhiteSpace(Provenance) || Priority < 0 || Relevance is < 0 or > 1 || TokenCost < 0 ? throw new ArgumentException("Context item is invalid.") : this;
}
public sealed class StructuredAiContext
{
    private readonly List<ContextItem> _items = [];
    public IReadOnlyList<ContextItem> Items => _items;
    public void Add(ContextItem item) { _items.Add(item.Validate()); }
    public void Clear() => _items.Clear();
    public IReadOnlyList<ContextItem> OrderedItems => _items.OrderByDescending(item => item.Priority).ThenByDescending(item => item.Relevance).ThenBy(item => item.Type).ThenBy(item => item.Provenance, StringComparer.Ordinal).ToArray();
    public IReadOnlyList<string> ToMessages() => OrderedItems.Select(item => $"[{item.Type}; verification={item.Verification}; provenance={item.Provenance}] {item.Content}").ToArray();
    public string Serialize() => JsonSerializer.Serialize(OrderedItems);
}
