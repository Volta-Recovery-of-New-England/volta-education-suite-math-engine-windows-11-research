using VoltaMathEngine.Expressions;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Calculus;

/// <summary>
/// Routes the calculus objects a person types into the calculator (diff, limit and integral) to the single-variable calculus engine.
/// Anything that is not one of those objects returns null so the caller keeps its own handling.
/// </summary>
public static class CalculusCommands
{
    public const string Limit = "limit";

    public static bool IsCalculusObject(ExpressionNode expression) => expression switch
    {
        BoundExpression { BinderKind: "integral" } => true,
        FunctionExpression function => function.Name.ToLowerInvariant() is "diff" or "limit" or "lim",
        _ => false
    };

    public static bool IsCalculusOperation(string? operation)
        => operation is CalculusOperations.Differentiate or CalculusOperations.Integrate or Limit;

    public static SymbolicResult? TryEvaluate(ExpressionNode expression, SymbolicContext context)
    {
        ArgumentNullException.ThrowIfNull(expression);
        return expression switch
        {
            BoundExpression { BinderKind: "integral" } => CalculusOperations.EvaluateIntegral(expression, context),
            FunctionExpression function when function.Name.Equals("diff", StringComparison.OrdinalIgnoreCase) => CalculusOperations.Evaluate(expression, context),
            FunctionExpression function when function.Name.ToLowerInvariant() is "limit" or "lim" => EvaluateLimit(function),
            _ => null
        };
    }

    private static SymbolicResult EvaluateLimit(FunctionExpression call)
    {
        if (call.Arguments.Length != 3 || call.Arguments[1] is not SymbolExpression variable)
            return SymbolicResult.Failed("A limit needs an expression, a variable and a point, as in limit(f, x, 3) or limit(x to 3, f).", Limit);
        LimitRequest request;
        try
        {
            request = LimitRequestFor(call)!;
        }
        catch (ArgumentException exception)
        {
            return SymbolicResult.Failed(exception.Message, Limit);
        }
        var result = CalculusLimits.Evaluate(request);
        var rules = result.RuleIds.ToArray();
        return result.Outcome switch
        {
            LimitOutcome.Finite when result.Value is not null => SymbolicResult.Evaluated(result.Value, Limit) with { Rules = rules },
            LimitOutcome.PositiveInfinity => SymbolicResult.Evaluated(new SymbolExpression("infinity"), Limit) with { Rules = rules },
            LimitOutcome.NegativeInfinity => SymbolicResult.Evaluated(new UnaryExpression("-", new SymbolExpression("infinity")), Limit) with { Rules = rules },
            LimitOutcome.Unknown => AmpCalculusBridge.TryLimit(call.Arguments[0], variable.Name, call.Arguments[2], call, Limit)
                ?? SymbolicResult.Incomplete(call, result.Diagnostic ?? "No registered strategy decides this limit.", Limit),
            LimitOutcome.Oscillatory => SymbolicResult.Failed(result.Diagnostic ?? "The limit does not exist because the expression oscillates.", Limit),
            LimitOutcome.OutsideDomain => SymbolicResult.Failed(result.Diagnostic ?? "The expression is undefined near that point.", Limit),
            _ => SymbolicResult.Failed(result.Diagnostic ?? "The limit does not exist.", Limit)
        };
    }

    /// <summary>The request a limit(f, x, a) call stands for, or null when the call is not of that shape.</summary>
    internal static LimitRequest? LimitRequestFor(FunctionExpression call)
    {
        if (call.Name.ToLowerInvariant() is not ("limit" or "lim")) return null;
        if (call.Arguments.Length != 3 || call.Arguments[1] is not SymbolExpression variable) return null;
        return Infinity(call.Arguments[2]) is int sign
            ? LimitRequest.AtInfinity(call.Arguments[0], variable.Name, sign)
            : LimitRequest.At(call.Arguments[0], variable.Name, call.Arguments[2]);
    }

    private static int? Infinity(ExpressionNode point) => point switch
    {
        SymbolExpression { Name: var name } when IsInfinity(name) => 1,
        UnaryExpression { Operator: "-", Operand: SymbolExpression { Name: var name } } when IsInfinity(name) => -1,
        UnaryExpression { Operator: "+", Operand: SymbolExpression { Name: var name } } when IsInfinity(name) => 1,
        _ => null
    };

    private static bool IsInfinity(string name) => name.ToLowerInvariant() is "inf" or "infinity" or "oo";
}
