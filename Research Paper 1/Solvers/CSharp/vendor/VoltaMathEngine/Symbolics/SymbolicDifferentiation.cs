using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Symbolics;

public sealed record SymbolicDerivativeResult(bool IsSuccess, ExpressionNode? Expression, string? Diagnostic)
{
    public static SymbolicDerivativeResult Success(ExpressionNode expression) => new(true, expression, null);
    public static SymbolicDerivativeResult Failure(string diagnostic) => new(false, null, diagnostic);
}

/// <summary>
/// A thin adapter over the calculus differentiation engine for callers that need only an expression or a failure. A derivative that kept any part
/// unevaluated is reported as a failure here, never as a partial expression.
/// </summary>
public sealed class SymbolicDifferentiator
{
    private readonly CalculusDifferentiator _engine = new();

    public SymbolicDerivativeResult Differentiate(ExpressionNode expression, string variable)
    {
        ArgumentNullException.ThrowIfNull(expression);
        if (string.IsNullOrWhiteSpace(variable)) throw new ArgumentException("A differentiation variable is required.", nameof(variable));
        var result = _engine.Differentiate(expression, variable);
        if (result.IsExact && result.Expression is not null) return SymbolicDerivativeResult.Success(result.Expression);
        return SymbolicDerivativeResult.Failure(result.Diagnostic ?? "The derivative could not be computed exactly.");
    }
}
