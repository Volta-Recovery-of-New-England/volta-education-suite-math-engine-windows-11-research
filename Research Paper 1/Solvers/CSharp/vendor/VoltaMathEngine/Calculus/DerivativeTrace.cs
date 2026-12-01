using System.Collections.Immutable;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Verification;

namespace VoltaMathEngine.Calculus;

/// <summary>One user-facing step after deterministic compression, with the indexes of the recorded steps it stands for.</summary>
public sealed record TraceStep(string RuleId, string Note, ExpressionNode? Input, ExpressionNode? Output, ImmutableArray<int> SourceIndexes);

/// <summary>One order of a repeated derivative: the expression it started from, the one it produced, its recorded steps and its compressed steps.</summary>
public sealed record DerivativeOrderTrace(int Order, ExpressionNode Before, ExpressionNode After, ImmutableArray<CalculusRuleStep> Recorded, ImmutableArray<TraceStep> Compressed);

/// <summary>
/// The derivation of an n-th derivative as one clean child per order. Each order owns only the steps of its own differentiation, so no
/// sub-trace appears twice, and compression never merges steps whose rule or stated condition differs.
/// </summary>
public static class DerivativeTrace
{
    /// <summary>Rules that only restate the same mechanical move and may collapse when adjacent with identical notes.</summary>
    private static readonly HashSet<string> Repetitive = new(StringComparer.Ordinal) { "constant-multiple", "sum-rule", "constant" };

    public static ImmutableArray<DerivativeOrderTrace> Orders(HigherDerivativeResult result)
    {
        ArgumentNullException.ThrowIfNull(result);
        var orders = ImmutableArray.CreateBuilder<DerivativeOrderTrace>();
        var before = result.Source;
        for (var i = 0; i < result.Chain.Length; i++)
        {
            var link = result.Chain[i];
            var recorded = Distinct(link.Steps);
            var after = link.Expression ?? before;
            orders.Add(new(i + 1, before, after, recorded, Compress(recorded)));
            before = after;
        }
        return orders.ToImmutable();
    }

    /// <summary>Drops a step that repeats the previous step exactly, which is how an inner replay would show up.</summary>
    private static ImmutableArray<CalculusRuleStep> Distinct(IEnumerable<CalculusRuleStep> steps)
    {
        var kept = ImmutableArray.CreateBuilder<CalculusRuleStep>();
        foreach (var step in steps)
            if (kept.Count == 0 || kept[^1] != step) kept.Add(step);
        return kept.ToImmutable();
    }

    /// <summary>Adjacent steps with the same repetitive rule and the same note become one step. Anything else stays as recorded.</summary>
    public static ImmutableArray<TraceStep> Compress(IReadOnlyList<CalculusRuleStep> recorded)
    {
        var result = ImmutableArray.CreateBuilder<TraceStep>();
        for (var i = 0; i < recorded.Count; i++)
        {
            var step = recorded[i];
            var indexes = ImmutableArray.CreateBuilder<int>();
            indexes.Add(i);
            var last = step;
            while (i + 1 < recorded.Count && Repetitive.Contains(step.RuleId) && recorded[i + 1].RuleId == step.RuleId && recorded[i + 1].Note == step.Note)
            {
                i++;
                last = recorded[i];
                indexes.Add(i);
            }
            result.Add(new(step.RuleId, step.Note, step.Input, last.Output, indexes.ToImmutable()));
        }
        return result.ToImmutable();
    }

    /// <summary>The derivation as a tree: a root for the whole operation, one child per order, and one leaf per recorded step.</summary>
    public static HierarchicalDerivation Hierarchy(HigherDerivativeResult result)
    {
        ArgumentNullException.ThrowIfNull(result);
        if (result.Expression is null) throw new ArgumentException("A derivative with no result has no derivation.", nameof(result));
        var orders = Orders(result);
        var children = new List<HierarchicalDerivationNode>();
        foreach (var order in orders)
        {
            var leaves = new List<HierarchicalDerivationNode>();
            for (var j = 0; j < order.Recorded.Length; j++)
            {
                var step = order.Recorded[j];
                leaves.Add(new($"d{order.Order}.s{j + 1}", j + 1, Record(step.Input ?? order.Before, step.Output ?? order.After, step.RuleId), [], []));
            }
            children.Add(new($"d{order.Order}", order.Order, Record(order.Before, order.After, "differentiate"), leaves, []));
        }
        var root = new HierarchicalDerivationNode("diff", 1, Record(result.Source, result.Expression, "differentiate-" + result.Order), children, []);
        return new HierarchicalDerivation(root, ProvenanceCoverage.Complete).Validate();
    }

    private static TransformationRecord Record(ExpressionNode before, ExpressionNode after, string rule)
        => new(before, after, "calculus.differentiate", rule, new Dictionary<string, string>(), SymbolicResultStatus.Evaluated);
}
