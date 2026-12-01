using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Calculus.AutoDiff;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Optimization.Nonlinear;
using VoltaMathEngine.Symbolics;
using Ex = VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.Optimization.QuasiNewton;

/// <summary>
/// Calculator calls for line-search quasi-Newton minimization, with the gradient from automatic differentiation.
/// lbfgs(f, vector(x, y), vector(a, b)) runs L-BFGS from (a, b); qnmin takes the same three arguments and picks bfgs, lbfgs or lbfgsb by the
/// dispatcher's rule unless method= names one, and accepts lower=vector(...) and upper=vector(...) bounds (inf, infinity, oo or ∞ for a free side).
/// Both accept options as name=value: m, epsilon, c1, c2, gtol, ftol, xtol, window, maxiter, maxeval, lsmaxeval, and for qnmin's automatic choice
/// threshold. The answer is the last point. Only a gradient-norm stop claims first-order stationarity, and no stop classifies the point as a minimum.
/// </summary>
internal static class QuasiNewtonOperations
{
    internal const string LimitedName = "limited-memory-bfgs-minimum";

    internal const string DispatchName = "quasi-newton-minimum";

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (LimitedName, "A stationary point by L-BFGS with automatic-differentiation gradients: lbfgs(f, vector(x, y), vector(a, b)), with options such as m=10 or gtol=1e-8", (e, _) => Guard(e, LimitedName, call => Run(call, LimitedName, "lbfgs"))),
        (DispatchName, "A stationary point by a quasi-Newton method picked for the problem: qnmin(f, vector(x, y), vector(a, b)), optionally with method=bfgs, lbfgs or lbfgsb, lower=vector(...), upper=vector(...) and options", (e, _) => Guard(e, DispatchName, call => Run(call, DispatchName, "qnmin"))),
    ];

    private static SymbolicResult Guard(ExpressionNode expression, string operation, Func<FunctionExpression, SymbolicResult> handler)
    {
        try { return expression is FunctionExpression call ? handler(call) : SymbolicResult.Failed($"The {operation} operation expects a call.", operation); }
        catch (AdException ex) { return VariationsOperations.Report(operation, VariationsOperations.Symbol("none"), VariationsDisposition.Refused, AmpStatus.Formal, [], ex.Message); }
        catch (VariationsStop stop) { return VariationsOperations.Report(operation, VariationsOperations.Symbol("none"), stop.Disposition, AmpStatus.Formal, [], stop.Message); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    private static SymbolicResult Run(FunctionExpression call, string operation, string callName)
    {
        if (call.Name != callName || call.Arguments.Length < 3)
            return SymbolicResult.Failed($"The {operation} operation expects {callName} with a function, a vector of variables, a starting point and then options written name=value.", operation);
        var f = call.Arguments[0];
        var variables = AutoDiffOperations.Names(call.Arguments[1], "variables");
        var start = AutoDiffOperations.Numbers(call.Arguments[2], "starting point", variables.Length);
        string? method = callName == "lbfgs" ? LimitedMemoryBfgs.LimitedName : null;
        double[]? lower = null, upper = null;
        var options = new List<KeyValuePair<string, double>>();
        foreach (var argument in call.Arguments.Skip(3))
        {
            if (argument is not BinaryExpression { Operator: "=" or "==", Left: SymbolExpression { Name: var rawKey }, Right: var value })
                throw new AdException("After the starting point every argument is an option written name=value, such as m=10.");
            var key = rawKey.ToLowerInvariant();
            switch (key)
            {
                case "method" when callName == "qnmin":
                    if (method is not null) throw new AdException("The option method is given more than once.");
                    method = value is SymbolExpression { Name: var word } ? word.ToLowerInvariant() : throw new AdException("method= names a method: auto, bfgs, lbfgs or lbfgsb.");
                    break;
                case "lower" when callName == "qnmin":
                    if (lower is not null) throw new AdException("The option lower is given more than once.");
                    lower = Bounds(value, "lower", variables.Length);
                    break;
                case "upper" when callName == "qnmin":
                    if (upper is not null) throw new AdException("The option upper is given more than once.");
                    upper = Bounds(value, "upper", variables.Length);
                    break;
                case "method" or "lower" or "upper":
                    throw new AdException($"{QuasiNewtonCodes.UnknownOption}: {callName} has no option {key}; qnmin takes method=, lower= and upper=.");
                default:
                    if (!NumericalOperations.TryConstant(value, out var number)) throw new AdException($"The option {key} must be a finite number.");
                    options.Add(new(key, number));
                    break;
            }
        }

        var objective = new AdObjective(f, variables);
        var flags = new SortedSet<string>(StringComparer.Ordinal);
        ObjectiveValue? Evaluate(double[] x)
        {
            if (objective.Evaluate(x) is not { } p) return null;
            foreach (var flag in p.Flags) flags.Add(flag);
            return new ObjectiveValue(p.F, p.Gradient);
        }
        var dispatch = QuasiNewtonDispatcher.Run(Evaluate, start, method, options, lower, upper);
        return Answer(operation, variables, dispatch, flags);
    }

    private static double[] Bounds(ExpressionNode node, string side, int count)
    {
        var items = AutoDiffOperations.Items(node);
        if (items.Count != count) throw new AdException($"Give one {side} bound per variable ({count}).");
        var values = new double[count];
        for (var i = 0; i < count; i++)
        {
            if (IsInfinity(items[i], out var sign)) values[i] = sign * double.PositiveInfinity;
            else if (!NumericalOperations.TryConstant(items[i], out values[i])) throw new AdException($"Each {side} bound must be a number or ±infinity.");
        }
        return values;
    }

    private static bool IsInfinity(ExpressionNode node, out int sign)
    {
        sign = 1;
        if (node is UnaryExpression { Operator: "-", Operand: var inner } && IsInfinity(inner, out var s)) { sign = -s; return true; }
        if (node is UnaryExpression { Operator: "+", Operand: var plus }) return IsInfinity(plus, out sign);
        return node is SymbolExpression { Name: var name } && name.ToLowerInvariant() is "inf" or "infinity" or "oo" or "∞"
            || node is NamedConstantExpression { Name: "infinity" or "∞" };
    }

    internal static SymbolicResult Answer(string operation, IReadOnlyList<string> variables, QuasiNewtonDispatch dispatch, IReadOnlyCollection<string> flags)
    {
        var result = dispatch.Result;
        var notes = new List<string>
        {
            $"Status: {QuasiNewtonStatusRules.Word(result.Status)}.",
            $"Method: {MethodName(dispatch.Method)}; {VariationsOperations.Capitalize(dispatch.Selection)}" + (dispatch.Automatic ? $" (switch dimension {dispatch.SwitchDimension})." : "."),
            $"Options: {result.Options.Describe(dispatch.Method)}.",
        };
        if (result.Code is { } code)
        {
            notes.AddRange(result.Notes);
            var disposition = code.StartsWith("provider-missing:", StringComparison.Ordinal) ? VariationsDisposition.ProviderMissing : VariationsDisposition.Refused;
            return VariationsOperations.Report(operation, VariationsOperations.Symbol("none"), disposition, AmpStatus.Formal, [], $"{code}: {result.Detail}", notes);
        }

        var d = result.Diagnostics;
        var at = Point(variables, result.X);
        notes.Add($"Stopped by: {StopReasons.Describe(d.Reason)}. {Sentence(result.Detail)}");
        notes.Add($"{d.Iterations} iterations and {d.Evaluations} evaluations of f and its gradient; {d.AdmittedPairs} curvature pairs admitted and {d.SkippedPairs} skipped"
            + (result.Memory > 0 ? $"; {result.HistoryCount} of at most {result.Memory} pairs stored at the end" : "")
            + (d.Restarts > 0 ? $"; {d.Restarts} restart{(d.Restarts == 1 ? "" : "s")} along {(result.ProjectedGradientNorm is null ? "−∇f" : "the projected steepest-descent step")}." : "."));
        notes.AddRange(result.Notes);
        if (flags.Count > 0)
            notes.Add($"The objective is not differentiable everywhere it was evaluated ({string.Join(", ", flags)}); the gradient used there is one-sided, and the method assumes a smooth f.");

        var numeric = Ex.Fn("vector", [.. result.X.Select(NumericalOperations.Number)]);
        var gtol = result.Options.GradientTolerance;
        var bounded = result.ProjectedGradientNorm is not null;
        var firstOrder = new VariationsCondition("first order",
            result.Converged ? VariationsDisposition.Proven : VariationsDisposition.Unverified, AmpStatus.Numerical,
            bounded
                ? $"‖P(x − ∇f) − x‖∞ = {LimitedMemoryBfgs.Format(result.ProjectedGradientNorm!.Value)} at {at} on the box, tolerance {LimitedMemoryBfgs.Format(gtol)}; ‖∇f‖∞ = {LimitedMemoryBfgs.Format(result.GradientNorm)}"
                : $"‖∇f‖∞ = {LimitedMemoryBfgs.Format(result.GradientNorm)} at {at}, tolerance {LimitedMemoryBfgs.Format(gtol)}");
        var value = $"f = {result.F.ToString("G12", CultureInfo.InvariantCulture)}";
        if (result.Converged && bounded)
            return VariationsOperations.Report(operation, numeric, VariationsDisposition.Unverified, AmpStatus.Numerical, [firstOrder],
                $"the projected-gradient norm is below the tolerance at {at}, {value}; the point meets the first-order conditions on the box in floating point"
                + (result.Status == QuasiNewtonStatus.Numerical ? "" : $", and the result is {QuasiNewtonStatusRules.Word(result.Status)} for the reason given in the notes")
                + "; whether it is a minimum of the bounded problem is not decided", notes);
        if (result.Converged)
            return VariationsOperations.Report(operation, numeric, VariationsDisposition.Unverified, AmpStatus.Numerical, [firstOrder],
                $"the gradient norm is below the tolerance at {at}, {value}; the point is stationary in floating point"
                + (result.Status == QuasiNewtonStatus.Numerical ? "" : $", and the result is {QuasiNewtonStatusRules.Word(result.Status)} for the reason given in the notes")
                + "; whether it is a minimum, a saddle point or a maximum is not decided", notes);
        return result.Status switch
        {
            QuasiNewtonStatus.ResourceLimited => VariationsOperations.Report(operation, numeric, VariationsDisposition.ResourceLimited, AmpStatus.Numerical, [firstOrder],
                $"{result.Detail}; the last point is {at}, {value}, where it was not shown to be stationary", notes),
            _ => VariationsOperations.Report(operation, numeric, VariationsDisposition.Unverified, AmpStatus.Numerical, [firstOrder],
                $"{result.Detail}; the last point is {at}, {value}, where it was not shown to be stationary", notes),
        };
    }

    private static string MethodName(string method) => method switch
    {
        LimitedMemoryBfgs.DenseName => "full-memory BFGS",
        LimitedMemoryBfgs.LimitedName => "L-BFGS",
        LimitedMemoryBfgs.BoundedName => "L-BFGS-B",
        _ => method,
    };

    private static string Point(IReadOnlyList<string> variables, double[] x)
        => x.Length == variables.Count
            ? "(" + string.Join(", ", variables.Select((v, i) => $"{v} = {x[i].ToString("G10", CultureInfo.InvariantCulture)}")) + ")"
            : LimitedMemoryBfgs.Point(x);

    private static string Sentence(string text) => VariationsOperations.Sentence(text);
}
