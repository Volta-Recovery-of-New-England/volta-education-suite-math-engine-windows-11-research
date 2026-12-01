using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Verification;

namespace VoltaMathEngine.Ai;

public sealed record CurrentExpressionState(Guid WorkspaceId, ExpressionNode Input, ExpressionNode? SelectedSubexpression, EvaluationResult? Result, VerificationStatus Verification, ExpressionMetadata? Source);
public sealed class CurrentExpressionContextProvider
{
    public IReadOnlyList<ContextItem> Build(CurrentExpressionState state)
    {
        var context = new StructuredAiContext();
        var source = state.Source is null ? "current-expression" : $"{state.Source.Origin}:{state.Source.SourceStart}+{state.Source.SourceLength}";
        var verification = state.Verification == VerificationStatus.Verified ? ContextVerification.Verified : ContextVerification.Unknown;
        Add(context, ContextItemType.Expression, $"input={state.Input.CanonicalForm}; selected={(state.SelectedSubexpression?.CanonicalForm ?? "none")}", source, 10, 1, verification);
        if (state.Result is not null) Add(context, ContextItemType.ToolResult, state.Result.IsSuccess ? $"value={state.Result.Value}; exactness={state.Result.Value!.Exactness}" : $"failure={state.Result.FailureKind}; diagnostic={state.Result.Diagnostic}", "numerical-evaluator", 9, .95, verification);
        return context.OrderedItems;
    }

    private static void Add(StructuredAiContext context, ContextItemType type, string content, string provenance, int priority, double relevance, ContextVerification verification)
    {
        var serialized = $"[{type}; verification={verification}; provenance={provenance}] {content}";
        var tokenCost = Math.Max(1, serialized.Length / 4 + (serialized.Length % 4 == 0 ? 0 : 1));
        context.Add(new(type, content, provenance, priority, relevance, verification, tokenCost));
    }
}
