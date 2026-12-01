using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Symbolics;

public sealed record RewriteResult(bool Matched, ExpressionNode? Expression, string? Rule, string? Diagnostic)
{
    public static RewriteResult NoMatch(string rule) => new(false, null, rule, null);
    public static RewriteResult Applied(string rule, ExpressionNode expression) => new(true, expression, rule, null);
    public static RewriteResult Failed(string rule, string diagnostic) => new(false, null, rule, diagnostic);
}

public sealed class RewriteRule
{
    private readonly Func<ExpressionNode, ExpressionNode?> _match;
    private readonly Func<ExpressionNode, ExpressionNode> _transform;
    public RewriteRule(string name, Func<ExpressionNode, ExpressionNode?> match, Func<ExpressionNode, ExpressionNode> transform)
    {
        if (string.IsNullOrWhiteSpace(name)) throw new ArgumentException("Rule name is required.", nameof(name));
        Name = name; _match = match ?? throw new ArgumentNullException(nameof(match)); _transform = transform ?? throw new ArgumentNullException(nameof(transform));
    }
    public string Name { get; }
    public RewriteResult Apply(ExpressionNode expression)
    {
        try { var match = _match(expression); return match is null ? RewriteResult.NoMatch(Name) : RewriteResult.Applied(Name, _transform(match)); }
        catch (Exception error) when (error is ArgumentException or InvalidOperationException) { return RewriteResult.Failed(Name, error.Message); }
    }
}

public sealed class RewriteEngine
{
    private readonly IReadOnlyList<RewriteRule> _rules;
    public RewriteEngine(IEnumerable<RewriteRule> rules) => _rules = rules?.ToArray() ?? throw new ArgumentNullException(nameof(rules));
    public RewriteResult ApplyOnce(ExpressionNode expression) => _rules.Select(rule => rule.Apply(expression)).FirstOrDefault(result => result.Matched || result.Diagnostic is not null) ?? RewriteResult.NoMatch("none");
    public (ExpressionNode Expression, IReadOnlyList<string> AppliedRules, bool BudgetExhausted) ApplyToFixpoint(ExpressionNode expression, int budget = 100)
    {
        if (budget < 0) throw new ArgumentOutOfRangeException(nameof(budget));
        if (budget == 0) return (expression, Array.Empty<string>(), false);
        var current = expression; var applied = new List<string>();
        for (var i = 0; i < budget; i++)
        {
            var result = ApplyAtAnyNode(current); if (!result.Matched) return (current, applied, false);
            if (result.Expression!.Equals(current)) return (current, applied, false);
            current = result.Expression!; applied.Add(result.Rule!);
        }
        return (current, applied, true);
    }
    private RewriteResult ApplyAtAnyNode(ExpressionNode expression)
    {
        var direct = ApplyOnce(expression); if (direct.Matched || direct.Diagnostic is not null) return direct;
        foreach (var child in expression.Children)
        {
            var childResult = ApplyAtAnyNode(child); if (!childResult.Matched && childResult.Diagnostic is null) continue;
            return childResult.Matched ? RewriteResult.Applied(childResult.Rule!, SymbolicTraversal.Replace(expression, node => node.Equals(child) ? childResult.Expression : null)) : childResult;
        }
        return RewriteResult.NoMatch("none");
    }
}
