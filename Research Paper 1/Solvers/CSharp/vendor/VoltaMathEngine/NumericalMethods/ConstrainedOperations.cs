using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.NumericalMethods;

/// <summary>
/// Typed calls for numerical constrained optimization: cminimize finds a minimum under constraints and kkt checks the first-order optimality conditions at a point.
/// Constraints are written as relations inside vector(...), such as vector(x+y&gt;=1, x=y), and the variables come last. A result that does not meet the
/// requested tolerance is a refusal with its status, never an answer.
/// </summary>
public static class ConstrainedOperations
{
    public const string Minimize = "constrained-minimum";
    public const string Kkt = "kkt-check";

    public static IEnumerable<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All { get; } =
    [
        (Minimize, "Minimum point of f under constraints, as cminimize(f, vector(start), vector(constraints), x, y)", (e, _) => Run(e, "cminimize", Minimize, EvaluateMinimize)),
        (Kkt, "Checks the first-order optimality conditions at a point, as kkt(f, vector(point), vector(constraints), x, y)", (e, _) => Run(e, "kkt", Kkt, EvaluateKkt))
    ];

    private static SymbolicResult Run(ExpressionNode expression, string name, string operation, Func<FunctionExpression, string, SymbolicResult> body)
    {
        if (expression is not FunctionExpression call || !call.Name.Equals(name, StringComparison.OrdinalIgnoreCase) || call.Arguments.Length < 4)
            return SymbolicResult.Failed($"The {operation} operation expects {name} with 4 or more arguments.", operation);
        try
        {
            return body(call, operation);
        }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException)
        {
            return SymbolicResult.Failed(exception.Message, operation);
        }
    }

    private static bool TryProblem(FunctionExpression call, string operation, out Func<double[], double> f, out double[] point, out ConstraintSet constraints, out SymbolicResult? failure)
    {
        f = null!;
        point = [];
        constraints = null!;
        var names = new List<string>();
        foreach (var node in call.Arguments.Skip(3))
        {
            if (node is not SymbolExpression symbol) { failure = SymbolicResult.Failed("Each variable must be a plain name.", operation); return false; }
            names.Add(symbol.Name);
        }

        if (names.Distinct(StringComparer.Ordinal).Count() != names.Count) { failure = SymbolicResult.Failed("List each variable once.", operation); return false; }
        if (call.Arguments[1] is not FunctionExpression { Name: "vector" } start || start.Arguments.Length != names.Count)
        {
            failure = SymbolicResult.Failed("The point must be written vector(...) with one entry per variable.", operation);
            return false;
        }

        point = new double[names.Count];
        for (var i = 0; i < point.Length; i++)
            if (!NumericalOperations.TryConstant(start.Arguments[i], out point[i])) { failure = SymbolicResult.Failed("Every coordinate of the point must be a finite number.", operation); return false; }
        if (!DoubleFunction.TryCompileN(call.Arguments[0], names, out f)) { failure = SymbolicResult.Failed("The function could not be evaluated numerically.", operation); return false; }
        if (call.Arguments[2] is not FunctionExpression { Name: "vector" } list) { failure = SymbolicResult.Failed("The constraints must be written vector(...), each as a relation such as x+y>=1.", operation); return false; }
        var inequalities = new List<Func<double[], double>>();
        var equalities = new List<Func<double[], double>>();
        foreach (var node in list.Arguments)
        {
            if (node is not BinaryExpression relation || relation.Operator is not ("=" or "==" or "<=" or "<" or ">=" or ">"))
            {
                failure = SymbolicResult.Failed("Each constraint must be a relation such as x+y>=1, x^2+y^2<=4 or x=y.", operation);
                return false;
            }

            var greater = relation.Operator is ">=" or ">";
            var difference = greater ? Ex.Sub(relation.Right, relation.Left) : Ex.Sub(relation.Left, relation.Right);
            if (!DoubleFunction.TryCompileN(difference, names, out var g)) { failure = SymbolicResult.Failed("A constraint could not be evaluated numerically.", operation); return false; }
            (relation.Operator is "=" or "==" ? equalities : inequalities).Add(g);
        }

        constraints = new ConstraintSet { Inequalities = [.. inequalities], Equalities = [.. equalities] };
        failure = null;
        return true;
    }

    private static SymbolicResult EvaluateMinimize(FunctionExpression call, string operation)
    {
        if (!TryProblem(call, operation, out var f, out var start, out var constraints, out var failure)) return failure!;
        var settings = NumericalSettings.Active;
        var outcome = ConstrainedOptimizers.Penalty(f, null, constraints, start, 1e-6, settings.Tolerance, settings.Budget);
        return outcome.Converged && outcome.Value is { } optimum && optimum.X.All(double.IsFinite)
            ? SymbolicResult.Evaluated(Ex.Fn("vector", optimum.X.Select(NumericalOperations.Number).ToArray()), operation)
            : SymbolicResult.Failed($"{outcome.Method}: {outcome.Status}. {outcome.Diagnostic}", operation);
    }

    private static SymbolicResult EvaluateKkt(FunctionExpression call, string operation)
    {
        if (!TryProblem(call, operation, out var f, out var point, out var constraints, out var failure)) return failure!;
        var report = KktConditions.Verify(f, constraints, point, 1e-6);
        if (report.Satisfied) return SymbolicResult.Evaluated(new SymbolExpression("satisfied"), operation);
        var broken = new List<string>();
        if (!report.Stationary) broken.Add($"the gradient is not balanced by the constraints (residual {report.StationarityResidual:G3})");
        if (!report.PrimalFeasible) broken.Add($"the point breaks a constraint by {report.PrimalViolation:G3}");
        if (!report.DualFeasible) broken.Add("an inequality multiplier is negative");
        if (!report.ComplementarySlack) broken.Add("an inactive constraint has a nonzero multiplier");
        return SymbolicResult.Failed("The optimality conditions are not satisfied: " + string.Join("; ", broken) + (report.Diagnostic is { } note ? ". " + note : "."), operation);
    }
}
