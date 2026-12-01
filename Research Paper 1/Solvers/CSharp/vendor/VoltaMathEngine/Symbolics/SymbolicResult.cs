using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Symbolics;

public enum SymbolicResultStatus { Evaluated, Unchanged, Conditional, Incomplete, Failed }
public sealed record SymbolicResult(ExpressionNode? Expression, SymbolicResultStatus Status, IReadOnlyDictionary<string, string> Assumptions, string? Diagnostic = null, string? Operation = null, ComplexBranchConvention? BranchConvention = null, EvaluationDomainPreference? DomainPreference = null, IReadOnlyList<ExpressionNode>? Conditions = null, IReadOnlyList<string>? Rules = null)
{
    /// <summary>Names of the rewrite rules applied, in application order; empty when none were retained.</summary>
    public IReadOnlyList<string> AppliedRules => Rules ?? [];
    public IReadOnlyList<ExpressionNode> ValidityConditions => Conditions ?? [];
    /// <summary>Plain lines the provider wants shown beside its answer, such as how each condition was decided; empty when it reported none.</summary>
    public IReadOnlyList<string>? Notes { get; init; }
    public SymbolicResult WithCondition(ExpressionNode condition)
    {
        ArgumentNullException.ThrowIfNull(condition);
        return this with { Status = Status == SymbolicResultStatus.Failed ? Status : SymbolicResultStatus.Conditional, Conditions = ValidityConditions.Append(condition).ToArray() };
    }
    public SymbolicResult Compose(SymbolicResult next)
    {
        ArgumentNullException.ThrowIfNull(next);
        if (!IsSuccess || !next.IsSuccess) return Failed(next.Diagnostic ?? Diagnostic ?? "A conditional result could not be composed.", next.Operation ?? Operation);
        return next with { Conditions = ValidityConditions.Concat(next.ValidityConditions).ToArray(), Status = ValidityConditions.Count > 0 || next.ValidityConditions.Count > 0 ? SymbolicResultStatus.Conditional : next.Status };
    }
    public bool IsSuccess => Status != SymbolicResultStatus.Failed;
    public static SymbolicResult Evaluated(ExpressionNode expression, string? operation = null, IReadOnlyDictionary<string, string>? assumptions = null) => new(expression, SymbolicResultStatus.Evaluated, assumptions ?? new Dictionary<string, string>(), Operation: operation);
    public static SymbolicResult Unchanged(ExpressionNode expression, string? operation = null) => new(expression, SymbolicResultStatus.Unchanged, new Dictionary<string, string>(), Operation: operation);
    public static SymbolicResult Conditional(ExpressionNode expression, IReadOnlyDictionary<string, string> assumptions, string? operation = null, IReadOnlyList<ExpressionNode>? conditions = null) => new(expression, SymbolicResultStatus.Conditional, assumptions, Operation: operation, Conditions: conditions);
    public static SymbolicResult Incomplete(ExpressionNode expression, string diagnostic, string? operation = null) => new(expression, SymbolicResultStatus.Incomplete, new Dictionary<string, string>(), diagnostic, operation);
    public static SymbolicResult Failed(string diagnostic, string? operation = null) => new(null, SymbolicResultStatus.Failed, new Dictionary<string, string>(), diagnostic, operation);
}
