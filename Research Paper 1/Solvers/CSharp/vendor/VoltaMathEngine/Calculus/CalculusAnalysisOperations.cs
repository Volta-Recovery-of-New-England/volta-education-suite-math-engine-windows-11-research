using System.Collections.Immutable;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Calculus;

/// <summary>
/// Typed calls for single-variable calculus engines that had no way to be typed: Taylor polynomials, implicit derivatives and Cauchy principal values.
/// Each handler refuses a call that is not its own in the same wording as the other provider operations, which is how the call name is found.
/// </summary>
public static class CalculusAnalysisOperations
{
    public const string Taylor = "taylor-polynomial";
    public const string Maclaurin = "maclaurin-polynomial";
    public const string ImplicitDerivative = "implicit-derivative";
    public const string PrincipalValue = "principal-value";
    public const string Continuity = "continuity-classification";
    public const string CriticalPoints = "critical-points";
    public const string InflectionPoints = "inflection-points";
    public const string DerivativeAtPoint = "derivative-at-point";

    public static IEnumerable<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All { get; } =
    [
        (Taylor, "Taylor polynomial of a function about a center, as taylor(f, x, a, n)", EvaluateTaylor),
        (Maclaurin, "Maclaurin polynomial of a function about zero, as maclaurin(f, x, n)", EvaluateMaclaurin),
        (ImplicitDerivative, "Implicit derivative dy/dx of a relation F(x, y) = G(x, y), as implicitdiff(relation, x, y)", EvaluateImplicit),
        (PrincipalValue, "Cauchy principal value of an integral over a pole, as pvintegral(f, x, a, b)", EvaluatePrincipalValue),
        (Continuity, "Kind of continuity or discontinuity at a point, as continuity(f, x, a)", EvaluateContinuity),
        (CriticalPoints, "Critical points of a function, as critpoints(f, x)", EvaluateCriticalPoints),
        (InflectionPoints, "Inflection points of a function, as inflections(f, x)", EvaluateInflections),
        (DerivativeAtPoint, "Derivative of a given order at a point, as derivat(f, x, a) or derivat(f, x, a, n)", EvaluateDerivativeAtPoint)
    ];

    private static bool TryCall(ExpressionNode expression, string name, string operation, int min, int max, out FunctionExpression call, out SymbolicResult? failure)
    {
        if (expression is FunctionExpression function && function.Name.Equals(name, StringComparison.OrdinalIgnoreCase) && function.Arguments.Length >= min && function.Arguments.Length <= max)
        {
            call = function;
            failure = null;
            return true;
        }

        call = null!;
        failure = SymbolicResult.Failed($"The {operation} operation expects {name} with {(min == max ? min.ToString() : min + " to " + max)} arguments.", operation);
        return false;
    }

    private static bool TryOrder(ExpressionNode node, out int order)
    {
        order = 0;
        if (!DifferentialEquations.OdeOperations.TryNumber(node, out var value) || value != Math.Floor(value) || value < 0 || value > int.MaxValue) return false;
        order = (int)value;
        return true;
    }

    private static SymbolicResult EvaluateTaylor(ExpressionNode expression, SymbolicContext context)
    {
        if (!TryCall(expression, "taylor", Taylor, 4, 4, out var call, out var failure)) return failure!;
        return Expand(expression, call.Arguments[0], call.Arguments[1], call.Arguments[2], call.Arguments[3], Taylor);
    }

    private static SymbolicResult EvaluateMaclaurin(ExpressionNode expression, SymbolicContext context)
    {
        if (!TryCall(expression, "maclaurin", Maclaurin, 3, 3, out var call, out var failure)) return failure!;
        return Expand(expression, call.Arguments[0], call.Arguments[1], Ex.Int(0), call.Arguments[2], Maclaurin);
    }

    private static SymbolicResult Expand(ExpressionNode expression, ExpressionNode function, ExpressionNode variableNode, ExpressionNode center, ExpressionNode orderNode, string operation)
    {
        if (variableNode is not SymbolExpression variable) return SymbolicResult.Failed("The second argument must be the variable name.", operation);
        if (!TryOrder(orderNode, out var order)) return SymbolicResult.Failed("The order must be a whole number.", operation);
        TaylorResult result;
        try
        {
            result = TaylorAnalyzer.Expand(TaylorRequest.Create(function, variable.Name, center, order));
        }
        catch (Exception exception) when (exception is ArgumentException)
        {
            return SymbolicResult.Failed(exception.Message, operation);
        }

        return result.IsExact
            ? SymbolicResult.Evaluated(Ex.Tidy(result.Polynomial!), operation)
            : Unsettled(expression, result.Status, result.Diagnostic, operation);
    }

    private static SymbolicResult EvaluateImplicit(ExpressionNode expression, SymbolicContext context)
    {
        if (!TryCall(expression, "implicitdiff", ImplicitDerivative, 3, 4, out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not SymbolExpression independent || call.Arguments[2] is not SymbolExpression dependent) return SymbolicResult.Failed("The second and third arguments must be the independent and dependent variable names.", ImplicitDerivative);
        var order = 1;
        if (call.Arguments.Length == 4 && !TryOrder(call.Arguments[3], out order)) return SymbolicResult.Failed("The order must be 1 or 2.", ImplicitDerivative);
        if (independent.Name == dependent.Name) return SymbolicResult.Failed("The independent and dependent variables must be distinct names.", ImplicitDerivative);
        var result = ImplicitDifferentiation.Differentiate(call.Arguments[0], independent.Name, dependent.Name, order);
        var answer = order == 2 ? result.Second : result.First;
        if (!result.IsExact || answer is null) return Unsettled(expression, result.Status, result.Diagnostic, ImplicitDerivative);
        var needed = result.Conditions.Select(static c => c.ToExpression()).ToArray();
        return needed.Length == 0
            ? SymbolicResult.Evaluated(Ex.Tidy(answer), ImplicitDerivative)
            : SymbolicResult.Conditional(Ex.Tidy(answer), new Dictionary<string, string>(), ImplicitDerivative, needed);
    }

    private static SymbolicResult EvaluatePrincipalValue(ExpressionNode expression, SymbolicContext context)
    {
        if (!TryCall(expression, "pvintegral", PrincipalValue, 4, 4, out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not SymbolExpression variable) return SymbolicResult.Failed("The second argument must be the variable of integration.", PrincipalValue);
        PrincipalValueResult result;
        try
        {
            result = PrincipalValueIntegrator.Compute(new DefiniteIntegralRequest(call.Arguments[0], variable.Name, call.Arguments[2], call.Arguments[3], allowImproper: true));
        }
        catch (ArgumentException exception)
        {
            return SymbolicResult.Failed(exception.Message, PrincipalValue);
        }

        return result.IsExact
            ? SymbolicResult.Evaluated(Ex.Tidy(result.Value!), PrincipalValue)
            : Unsettled(expression, result.Status, result.Diagnostic, PrincipalValue);
    }

    private static SymbolicResult EvaluateContinuity(ExpressionNode expression, SymbolicContext context)
    {
        if (!TryCall(expression, "continuity", Continuity, 3, 3, out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not SymbolExpression variable) return SymbolicResult.Failed("The second argument must be the variable name.", Continuity);
        var result = ContinuityAnalyzer.AtPoint(call.Arguments[0], variable.Name, call.Arguments[2]);
        return result.Kind == ContinuityKind.Undetermined
            ? SymbolicResult.Incomplete(expression, result.Explanation, Continuity)
            : SymbolicResult.Evaluated(new SymbolExpression(result.Kind.ToString().ToLowerInvariant()), Continuity);
    }

    private static SymbolicResult EvaluateCriticalPoints(ExpressionNode expression, SymbolicContext context)
    {
        if (!TryCall(expression, "critpoints", CriticalPoints, 2, 2, out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not SymbolExpression variable) return SymbolicResult.Failed("The second argument must be the variable name.", CriticalPoints);
        var summary = CurveAnalyzer.Analyze(call.Arguments[0], variable.Name);
        if (!summary.IsAnalysed) return SymbolicResult.Failed(summary.Diagnostic ?? "The function could not be analysed.", CriticalPoints);
        return Points(summary.CriticalPoints.Where(static p => p.Kind != CriticalKind.Endpoint).Select(static p => p.Exact ?? Ex.Literal(p.At)), summary, "critical points", CriticalPoints, expression);
    }

    private static SymbolicResult EvaluateInflections(ExpressionNode expression, SymbolicContext context)
    {
        if (!TryCall(expression, "inflections", InflectionPoints, 2, 2, out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not SymbolExpression variable) return SymbolicResult.Failed("The second argument must be the variable name.", InflectionPoints);
        var summary = CurveAnalyzer.Analyze(call.Arguments[0], variable.Name);
        if (!summary.IsAnalysed) return SymbolicResult.Failed(summary.Diagnostic ?? "The function could not be analysed.", InflectionPoints);
        return Points(summary.Inflections.Select(static p => p.Point.Exact ?? Ex.Literal(p.Point.At)), summary, "inflection points", InflectionPoints, expression);
    }

    private static SymbolicResult Points(IEnumerable<ExpressionNode> points, CurveSummary summary, string what, string operation, ExpressionNode original)
    {
        var list = points.Select(static p => Ex.Tidy(p)).ToArray();
        if (list.Length == 0)
            return summary.RootSearchComplete
                ? SymbolicResult.Failed($"There are no {what} on the domain.", operation)
                : SymbolicResult.Incomplete(original, $"No {what} were found, but the search was not complete.", operation);
        return SymbolicResult.Evaluated(Ex.Fn("vector", list), operation);
    }

    private static SymbolicResult EvaluateDerivativeAtPoint(ExpressionNode expression, SymbolicContext context)
    {
        if (!TryCall(expression, "derivat", DerivativeAtPoint, 3, 4, out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not SymbolExpression variable) return SymbolicResult.Failed("The second argument must be the variable name.", DerivativeAtPoint);
        var order = 1;
        if (call.Arguments.Length == 4 && !TryOrder(call.Arguments[3], out order)) return SymbolicResult.Failed("The order must be a whole number.", DerivativeAtPoint);
        PointDerivativeResult result;
        try
        {
            result = new HigherDerivatives().AtPoint(call.Arguments[0], variable.Name, call.Arguments[2], order);
        }
        catch (ArgumentException exception)
        {
            return SymbolicResult.Failed(exception.Message, DerivativeAtPoint);
        }

        return result.Exact is { } exact && result.Existence == PointExistence.Exists
            ? SymbolicResult.Evaluated(Ex.Tidy(exact), DerivativeAtPoint)
            : result.Existence == PointExistence.FormulaInvalidAtPoint
                ? SymbolicResult.Failed(result.Diagnostic ?? "The derivative formula is not valid at that point.", DerivativeAtPoint)
                : SymbolicResult.Incomplete(expression, result.Diagnostic ?? "The derivative at the point was not established.", DerivativeAtPoint);
    }
    private static SymbolicResult Unsettled(ExpressionNode original, CalculusStatus status, string? diagnostic, string operation)
        => status == CalculusStatus.Unsupported || (diagnostic?.StartsWith("provider-unavailable", StringComparison.Ordinal) ?? false)
            ? SymbolicResult.Failed(diagnostic ?? "The expression is outside the supported forms.", operation)
            : SymbolicResult.Incomplete(original, diagnostic ?? "No registered rule settles this expression.", operation);
}
