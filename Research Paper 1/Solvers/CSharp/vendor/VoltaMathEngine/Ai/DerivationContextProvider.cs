using VoltaMathEngine.Verification;

namespace VoltaMathEngine.Ai;

public sealed record DerivationContextRequest(
    Derivation? Derivation,
    int? SelectedStepNumber = null,
    int MaxSteps = 32,
    int MaxTokenCost = 4096)
{
    public DerivationContextRequest Validate()
    {
        if (SelectedStepNumber is <= 0 || MaxSteps <= 0 || MaxTokenCost <= 0)
        {
            throw new ArgumentException("Derivation context limits are invalid.");
        }

        return this;
    }
}

public sealed class DerivationContextProvider
{
    public IReadOnlyList<ContextItem> Build(DerivationContextRequest request)
    {
        request.Validate();
        if (request.Derivation is null || request.Derivation.Steps.Count == 0)
        {
            return [];
        }

        var selected = request.Derivation.Steps
            .Where(step => request.SelectedStepNumber is null || step.Number == request.SelectedStepNumber.Value)
            .OrderBy(step => step.Number)
            .Take(request.MaxSteps)
            .Select(step => CreateItem(step, request.SelectedStepNumber == step.Number))
            .ToArray();

        var result = new List<ContextItem>(selected.Length);
        var totalCost = 0;
        foreach (var item in selected)
        {
            if (totalCost + item.TokenCost > request.MaxTokenCost)
            {
                break;
            }

            result.Add(item);
            totalCost += item.TokenCost;
        }

        return result;
    }

    private static ContextItem CreateItem(DerivationStep step, bool selected)
    {
        var transformation = step.Transformation;
        var assumptions = transformation.Assumptions.Count == 0
            ? "none"
            : string.Join(", ", transformation.Assumptions.OrderBy(pair => pair.Key).Select(pair => $"{pair.Key}={pair.Value}"));
        var parents = step.ParentSteps.Count == 0 ? "none" : string.Join(",", step.ParentSteps.Order());
        var provenance = transformation.Provenance ?? "math-engine:derivation";
        var content = string.Join("; ",
            $"step={step.Number}",
            $"selected={selected}",
            $"label={step.Label}",
            $"before={transformation.Before.CanonicalForm}",
            $"after={transformation.After.CanonicalForm}",
            $"operation={transformation.OperationId}",
            $"rule={transformation.RuleId ?? "none"}",
            $"assumptions={assumptions}",
            $"parents={parents}",
            $"verification={step.Verification}");
        var verification = step.Verification == VerificationStatus.Verified
            ? ContextVerification.Verified
            : step.Verification == VerificationStatus.Unverified
                ? ContextVerification.Unverified
                : ContextVerification.Unknown;
        var priority = selected ? 100 : (int)Math.Clamp(80L - step.Number, 0L, 80L);
        var tokenCost = Math.Max(1, (content.Length + 3) / 4);
        return new ContextItem(ContextItemType.Derivation, content, provenance, priority, selected ? 1 : 0.9, verification, tokenCost);
    }
}
