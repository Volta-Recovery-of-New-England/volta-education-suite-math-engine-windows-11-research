using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Verification;

public sealed record DerivationCompressionPolicy(
    IReadOnlySet<string> RepetitiveRuleIds,
    IReadOnlySet<string> DomainChangingOperationIds)
{
    public DerivationCompressionPolicy Validate()
    {
        ArgumentNullException.ThrowIfNull(RepetitiveRuleIds);
        ArgumentNullException.ThrowIfNull(DomainChangingOperationIds);
        if (RepetitiveRuleIds.Any(string.IsNullOrWhiteSpace) || DomainChangingOperationIds.Any(string.IsNullOrWhiteSpace))
            throw new ArgumentException("Compression rule identifiers must be non-empty.");
        return this;
    }
}

/// <summary>A compact presentation segment that keeps references to every source step.</summary>
public sealed record CompressedDerivationStep(
    int FirstStepNumber,
    int LastStepNumber,
    ExpressionNode Before,
    ExpressionNode After,
    string? RuleId,
    IReadOnlyList<DerivationStep> SourceSteps);

public sealed class DerivationProvenanceCompressor
{
    public IReadOnlyList<CompressedDerivationStep> Compress(Derivation derivation, DerivationCompressionPolicy policy)
    {
        ArgumentNullException.ThrowIfNull(derivation);
        ArgumentNullException.ThrowIfNull(policy);
        policy.Validate();
        if (!derivation.IsValid) throw new ArgumentException("Only valid derivations can be compressed.", nameof(derivation));

        var result = new List<CompressedDerivationStep>();
        var index = 0;
        while (index < derivation.Steps.Count)
        {
            var current = derivation.Steps[index];
            var sources = new List<DerivationStep> { current };
            while (index + 1 < derivation.Steps.Count && CanCombine(sources[^1], derivation.Steps[index + 1], policy))
                sources.Add(derivation.Steps[++index]);
            var first = sources[0];
            var last = sources[^1];
            result.Add(new(first.Number, last.Number, first.Transformation.Before, last.Transformation.After, first.Transformation.RuleId, sources.ToArray()));
            index++;
        }
        return result;
    }

    private static bool CanCombine(DerivationStep previous, DerivationStep next, DerivationCompressionPolicy policy)
    {
        var ruleId = previous.Transformation.RuleId;
        return ruleId is not null &&
            policy.RepetitiveRuleIds.Contains(ruleId) &&
            string.Equals(next.Transformation.RuleId, ruleId, StringComparison.Ordinal) &&
            !policy.DomainChangingOperationIds.Contains(previous.Transformation.OperationId) &&
            !policy.DomainChangingOperationIds.Contains(next.Transformation.OperationId) &&
            previous.Verification == next.Verification &&
            AssumptionsEqual(previous.Transformation.Assumptions, next.Transformation.Assumptions) &&
            previous.Transformation.After.Equals(next.Transformation.Before) &&
            next.ParentSteps.SequenceEqual([previous.Number]);
    }

    private static bool AssumptionsEqual(IReadOnlyDictionary<string, string> left, IReadOnlyDictionary<string, string> right)
        => left.Count == right.Count && left.All(pair => right.TryGetValue(pair.Key, out var value) && string.Equals(pair.Value, value, StringComparison.Ordinal));
}
