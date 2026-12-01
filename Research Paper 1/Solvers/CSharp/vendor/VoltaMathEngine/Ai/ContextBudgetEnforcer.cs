namespace VoltaMathEngine.Ai;

public sealed record ContextBudgetLimits(int ConfiguredContextTokens, int? ModelContextTokens, int ReservedOutputTokens, int ToolSchemaTokens)
{
    public ContextBudgetLimits Validate()
    {
        if (ConfiguredContextTokens < 1 || ModelContextTokens is <= 0 || ReservedOutputTokens < 1 || ToolSchemaTokens < 0)
        {
            throw new ArgumentException("Context budget limits are invalid.");
        }

        return this;
    }
}

public sealed record ContextBudgetDecision(bool IsAllowed, InferenceRequest? Request, int InputTokenCost, int AvailableInputTokens, string? Diagnostic)
{
    public static ContextBudgetDecision Rejected(string category, int inputCost, int available) => new(false, null, inputCost, available, $"context-budget-category={category}");
}

public sealed class ContextBudgetEnforcer
{
    public ContextBudgetDecision Enforce(InferenceRequest request, ContextBudgetLimits limits, IReadOnlyList<ContextItem>? mandatoryContext = null)
    {
        request.Validate();
        limits.Validate();
        mandatoryContext ??= [];
        var capacity = Math.Min(limits.ConfiguredContextTokens, limits.ModelContextTokens ?? limits.ConfiguredContextTokens);
        var available = capacity - limits.ReservedOutputTokens - limits.ToolSchemaTokens;
        var inputCost = request.Messages.Sum(EstimateTokens);
        var mandatoryCost = mandatoryContext.Sum(item => item.Validate().TokenCost);
        if (available < 1) return ContextBudgetDecision.Rejected("capacity", inputCost, available);
        if (mandatoryCost > available) return ContextBudgetDecision.Rejected("mandatory-context", inputCost, available);
        if (inputCost > available) return ContextBudgetDecision.Rejected("request-context", inputCost, available);

        var outputCapacity = capacity - limits.ToolSchemaTokens - inputCost;
        var outputTokens = Math.Min(request.MaxTokens, Math.Min(limits.ReservedOutputTokens, outputCapacity));
        if (outputTokens < 1) return ContextBudgetDecision.Rejected("output", inputCost, available);
        var adjusted = request with { MaxTokens = outputTokens };
        var diagnostic = outputTokens < request.MaxTokens ? "context-budget-category=output-capped" : null;
        return new(true, adjusted, inputCost, available, diagnostic);
    }

    private static int EstimateTokens(string message) => Math.Max(1, (message.Length + 3) / 4);
}
