using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Verification;

public sealed record StepExplanation(
    string OperationId,
    string? RuleId,
    ExpressionNode Before,
    ExpressionNode After,
    IReadOnlyDictionary<string, string> Assumptions,
    VerificationStatus Verification,
    string Text,
    IReadOnlyList<StepExplanationCondition>? RequiredConditions = null);

public sealed record StepExplanationCondition(string Key, string Predicate);

/// <summary>Builds stable step explanations from mathematical records without consulting a language model.</summary>
public sealed class DeterministicStepExplanationBuilder
{
    public StepExplanation Build(
        TransformationRecord transformation,
        IReadOnlyDictionary<string, string>? parameters = null,
        RuleExplanationTemplateCatalog? catalog = null,
        ExplanationDetailLevel detailLevel = ExplanationDetailLevel.Standard,
        VerificationStatus verification = VerificationStatus.Unverified)
    {
        if (!Enum.IsDefined(verification)) throw new ArgumentOutOfRangeException(nameof(verification));
        ArgumentNullException.ThrowIfNull(transformation);
        if (transformation.Before is null || transformation.After is null || string.IsNullOrWhiteSpace(transformation.OperationId) || transformation.Assumptions is null)
            throw new ArgumentException("A step explanation requires complete transformation metadata.", nameof(transformation));
        var detail = parameters ?? new Dictionary<string, string>(StringComparer.Ordinal);
        if (detail.Any(pair => string.IsNullOrWhiteSpace(pair.Key) || pair.Value is null))
            throw new ArgumentException("Explanation parameters must have non-empty keys and values.", nameof(parameters));
        var text = transformation.RuleId is { Length: > 0 } knownRule && catalog is null
            ? $"Apply rule {knownRule}."
            : $"Apply operation {transformation.OperationId}.";
        if (catalog is not null && transformation.RuleId is { Length: > 0 } ruleId)
        {
            catalog.Validate();
            if (catalog.TryGet(ruleId, out var template))
            {
                var values = new Dictionary<string, string>(StringComparer.Ordinal)
                {
                    ["principle"] = template!.PrincipleName,
                    ["operation"] = transformation.OperationId,
                    ["before"] = ExpressionSourceSerializer.Serialize(transformation.Before),
                    ["after"] = ExpressionSourceSerializer.Serialize(transformation.After)
                };
                foreach (var assumption in transformation.Assumptions) values[$"assumption.{assumption.Key}"] = assumption.Value;
                foreach (var parameter in detail) values[parameter.Key] = parameter.Value;
                var source = template.For(detailLevel);
                // One pass over the template: substituted values are never rescanned, so a value that
                // itself contains "{name}" stays literal instead of being expanded by a later step.
                text = System.Text.RegularExpressions.Regex.Replace(source, @"{([A-Za-z][A-Za-z0-9_.-]*)}", match =>
                    values.TryGetValue(match.Groups[1].Value, out var value)
                        ? value
                        : throw new ArgumentException($"Explanation parameter '{match.Groups[1].Value}' is missing.", nameof(parameters)));
            }
        }
        var assumptions = new Dictionary<string, string>(transformation.Assumptions, StringComparer.Ordinal);
        var conditions = assumptions.OrderBy(pair => pair.Key, StringComparer.Ordinal)
            .Select(pair => new StepExplanationCondition(pair.Key, pair.Value)).ToArray();
        if (conditions.Length > 0)
            text += $" Required conditions: {string.Join("; ", conditions.Select(condition => $"{condition.Key} = {condition.Predicate}"))}.";
        return new(transformation.OperationId, transformation.RuleId, transformation.Before, transformation.After,
            assumptions, verification, text, conditions);
    }
}
