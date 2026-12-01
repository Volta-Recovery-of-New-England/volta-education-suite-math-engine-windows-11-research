using System.Collections.Immutable;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Calculus;

public enum CalculusLinkStatus { Linked, Frozen, Broken }

/// <summary>
/// A derivative handed to the Graph or Notes surfaces as a canonical expression. The source is the serialized expression, not a copied plot or text,
/// so the consumer evaluates it itself. A frozen link keeps the revision and the derivation it was made from.
/// </summary>
public sealed record CalculusExpressionLink(
    string LinkId,
    string SourceId,
    int Order,
    long SourceRevision,
    CalculusLinkStatus Status,
    string Variable,
    ExpressionNode? Expression,
    string? Source,
    bool Exact,
    string Provenance,
    ImmutableArray<string> DerivationRules,
    string? Diagnostic = null)
{
    public bool IsLive => Status == CalculusLinkStatus.Linked;
}

/// <summary>A signed-area shading request for Group B. It carries the typed integral region and nothing computed by the graph.</summary>
public sealed record CalculusAreaLink(string LinkId, string SourceId, long SourceRevision, IntegralAreaRegion Region, string Provenance)
{
    public bool IsExact => Region.Status == CalculusStatus.Exact && Region.ExactValue is not null;
    public bool IsApproximate => !IsExact && Region.ApproximateValue is not null;
}

public static class CalculusGraphBridge
{
    /// <summary>One link per derivative order, from the function itself through <paramref name="maxOrder"/>, all tied to the same source and revision.</summary>
    public static ImmutableArray<CalculusExpressionLink> DerivativeLinks(string sourceId, ExpressionNode expression, string variable, int maxOrder, long revision, HigherDerivatives? engine = null)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(sourceId);
        ArgumentNullException.ThrowIfNull(expression);
        var derivatives = engine ?? new HigherDerivatives(useCache: false);
        var rows = derivatives.Sequence(expression, variable, maxOrder);
        var links = ImmutableArray.CreateBuilder<CalculusExpressionLink>();
        foreach (var row in rows)
        {
            var rules = row.Order == 0 ? ImmutableArray<string>.Empty : [.. derivatives.Nth(expression, variable, row.Order).Chain.SelectMany(static c => c.RuleIds).Distinct()];
            links.Add(new($"{sourceId}:derivative:{row.Order}", sourceId, row.Order, revision, CalculusLinkStatus.Linked, variable, row.Expression,
                ExpressionSourceSerializer.Serialize(row.Expression), row.Exact, $"calculus-derivative:{sourceId}:{row.Order}", rules,
                row.Exact ? null : "The derivative has parts the engine could not differentiate; they are kept as unevaluated derivative objects."));
        }
        return links.ToImmutable();
    }

    /// <summary>
    /// Brings live links up to a changed source. A frozen link is returned as it was, so a result frozen in Notes keeps its original derivation, and a link
    /// whose new source cannot be differentiated is marked broken instead of keeping a stale expression.
    /// </summary>
    public static ImmutableArray<CalculusExpressionLink> Refresh(IEnumerable<CalculusExpressionLink> links, ExpressionNode newExpression, long newRevision, HigherDerivatives? engine = null)
    {
        ArgumentNullException.ThrowIfNull(links);
        ArgumentNullException.ThrowIfNull(newExpression);
        var current = links.ToList();
        if (current.Count == 0) return [];
        var live = current.Where(static l => l.IsLive).ToList();
        if (live.Count == 0) return [.. current];
        var sourceId = live[0].SourceId;
        var variable = live[0].Variable;
        var fresh = DerivativeLinks(sourceId, newExpression, variable, current.Max(static l => l.Order), newRevision, engine).ToDictionary(static l => l.Order);
        var result = ImmutableArray.CreateBuilder<CalculusExpressionLink>();
        foreach (var link in current)
        {
            if (!link.IsLive) result.Add(link);
            else if (fresh.TryGetValue(link.Order, out var replacement)) result.Add(replacement);
            else result.Add(link with { Status = CalculusLinkStatus.Broken, Expression = null, Source = null, SourceRevision = newRevision,
                Diagnostic = "The new source has no derivative of order " + link.Order + " because an earlier derivative is zero or could not be formed." });
        }
        return result.ToImmutable();
    }

    public static ImmutableArray<CalculusExpressionLink> Freeze(IEnumerable<CalculusExpressionLink> links)
        => [.. links.Select(static l => l.IsLive ? l with { Status = CalculusLinkStatus.Frozen } : l)];

    /// <summary>The shading request for a definite integral. The Graph reads the typed region; it does not integrate.</summary>
    public static CalculusAreaLink AreaLink(string sourceId, DefiniteIntegralResult result, long revision)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(sourceId);
        ArgumentNullException.ThrowIfNull(result);
        return new($"{sourceId}:area", sourceId, revision, result.ToAreaRegion(), $"calculus-definite-integral:{sourceId}");
    }
}
