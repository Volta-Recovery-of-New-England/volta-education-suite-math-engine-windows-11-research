using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Multivariable;

/// <summary>
/// Bridges the multivariable calculus engine into the symbolic operation registry. Every operation takes a function object whose first argument is the
/// expression (or a <c>vector(...)</c> of components) and whose remaining arguments are the variables, in order. Results that need the matrix provider
/// or a quadrature provider are never invented: they fail with the provider diagnostic or stay unevaluated.
/// </summary>
public static class MultivariableOperations
{
    public const string PartialDerivative = "partial-derivative";
    public const string Gradient = "gradient";
    public const string Divergence = "divergence";
    public const string Curl = "curl";
    public const string Laplacian = "laplacian";
    public const string Hessian = "hessian";
    public const string Jacobian = "jacobian";
    public const string JacobianDeterminant = "jacobian-determinant";
    public const string ConstrainedExtrema = "constrained-extrema";
    public const string GlobalExtrema = "global-extrema";
    public const string CriticalPointClassification = "critical-point-classification";
    public const string MultipleIntegral = "multiple-integral";

    public static SymbolicResult EvaluatePartial(ExpressionNode expression, SymbolicContext context)
    {
        if (!TryCall(expression, "partial", PartialDerivative, 2, out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not SymbolExpression variable) return SymbolicResult.Failed("partial expects a variable as its second argument.", PartialDerivative);
        var order = 1;
        if (call.Arguments.Length == 3)
        {
            if (!Ex.TryRational(call.Arguments[2], out var n) || n.Denominator != System.Numerics.BigInteger.One || n.Numerator < 1 || n.Numerator > PartialDerivatives.MaxOrder)
                return SymbolicResult.Failed("The order of a partial derivative must be a whole number of at least 1.", PartialDerivative);
            order = (int)n.Numerator;
        }
        else if (call.Arguments.Length > 3) return SymbolicResult.Failed("partial takes an expression, a variable and an optional order.", PartialDerivative);
        var function = new MultivariableFunction([variable.Name], call.Arguments[0]);
        var result = new PartialDerivatives().Nth(function, variable.Name, order);
        return result.IsExact
            ? Done(result.Expression!, result.Conditions, PartialDerivative)
            : Unsettled(expression, result.Status, result.Diagnostic, PartialDerivative);
    }

    public static SymbolicResult EvaluateGradient(ExpressionNode expression, SymbolicContext context)
    {
        if (!TryFunction(expression, "grad", Gradient, out var function, out var failure)) return failure!;
        var result = new GradientOperator().Gradient(function);
        return result.IsExact
            ? Done(result.Vector!.ToExpression(), result.Conditions, Gradient)
            : Unsettled(expression, result.Status, result.Diagnostic, Gradient);
    }

    public static SymbolicResult EvaluateLaplacian(ExpressionNode expression, SymbolicContext context)
    {
        if (!TryFunction(expression, "laplacian", Laplacian, out var function, out var failure)) return failure!;
        var result = new VectorFieldOperator().Laplacian(function);
        return result.IsExact
            ? Done(result.Expression!, result.Conditions, Laplacian)
            : Unsettled(expression, result.Status, result.Diagnostic, Laplacian);
    }

    public static SymbolicResult EvaluateDivergence(ExpressionNode expression, SymbolicContext context)
    {
        if (!TryField(expression, "divergence", Divergence, out var field, out var failure)) return failure!;
        var result = new VectorFieldOperator().Divergence(field);
        return result.IsExact
            ? Done(result.Expression!, result.Conditions, Divergence)
            : Unsettled(expression, result.Status, result.Diagnostic, Divergence);
    }

    public static SymbolicResult EvaluateCurl(ExpressionNode expression, SymbolicContext context)
    {
        if (!TryField(expression, "curl", Curl, out var field, out var failure)) return failure!;
        var result = new VectorFieldOperator().Curl(field);
        if (!result.IsExact) return Unsettled(expression, result.Status, result.Diagnostic, Curl);
        return Done(result.Vector?.ToExpression() ?? result.Scalar!, result.Conditions, Curl);
    }

    public static SymbolicResult EvaluateHessian(ExpressionNode expression, SymbolicContext context)
    {
        if (!TryFunction(expression, "hessian", Hessian, out var function, out var failure)) return failure!;
        var result = new JacobianOperator().Hessian(function);
        return result.IsExact
            ? Done(result.Matrix!.ToExpression(), result.Conditions, Hessian)
            : Unsettled(expression, result.Status, result.Diagnostic, Hessian);
    }

    public static SymbolicResult EvaluateJacobian(ExpressionNode expression, SymbolicContext context)
    {
        if (!TryCall(expression, "jacobian", Jacobian, 2, out var call, out var failure)) return failure!;
        if (call.Arguments[0] is not FunctionExpression { Name: "vector" } vector) return SymbolicResult.Failed("jacobian expects vector(...) as its first argument.", Jacobian);
        if (!TryVariables(call.Arguments.Skip(1), Jacobian, out var variables, out failure)) return failure!;
        var result = new JacobianOperator(LinearAlgebra.LinearAlgebraProvider.Options).Jacobian(new VectorFunction(variables, vector.Arguments));
        return result.IsExact
            ? Done(result.Matrix!.ToExpression(), result.Conditions, Jacobian)
            : Unsettled(expression, result.Status, result.Diagnostic, Jacobian);
    }

    public static SymbolicResult EvaluateJacobianDeterminant(ExpressionNode expression, SymbolicContext context)
    {
        if (!TryCall(expression, "jacobiandet", JacobianDeterminant, 2, out var call, out var failure)) return failure!;
        if (call.Arguments[0] is not FunctionExpression { Name: "vector" } vector) return SymbolicResult.Failed("jacobiandet expects vector(...) as its first argument.", JacobianDeterminant);
        if (!TryVariables(call.Arguments.Skip(1), JacobianDeterminant, out var variables, out failure)) return failure!;
        var op = new JacobianOperator(LinearAlgebra.LinearAlgebraProvider.Options);
        var jacobian = op.Jacobian(new VectorFunction(variables, vector.Arguments));
        var det = op.Determinant(jacobian);
        return det.Status == CalculusStatus.Exact && det.Value is not null
            ? Done(det.Value, jacobian.Conditions, JacobianDeterminant)
            : Unsettled(expression, det.Status, det.Diagnostic, JacobianDeterminant);
    }

    /// <summary><c>classify(f, x, y, a, b)</c>: n variables followed by the n coordinates of a point. The answer is the kind of critical point, named as a symbol.</summary>
    public static SymbolicResult EvaluateClassification(ExpressionNode expression, SymbolicContext context)
    {
        if (!TryCall(expression, "classify", CriticalPointClassification, 3, out var call, out var failure)) return failure!;
        if (call.Arguments.Length % 2 == 0) return SymbolicResult.Failed("classify takes a function, n variables and the n coordinates of the point.", CriticalPointClassification);
        var n = (call.Arguments.Length - 1) / 2;
        if (!TryVariables(call.Arguments.Skip(1).Take(n), CriticalPointClassification, out var variables, out failure)) return failure!;
        var point = call.Arguments.Skip(1 + n).ToArray();
        var result = new CriticalPointClassifier(LinearAlgebra.LinearAlgebraProvider.Options).Classify(new MultivariableFunction(variables, call.Arguments[0]), point);
        return result.Kind is CriticalPointKind.LocalMinimum or CriticalPointKind.LocalMaximum or CriticalPointKind.Saddle
            ? SymbolicResult.Evaluated(new SymbolExpression(result.Kind.ToString().ToLowerInvariant()), CriticalPointClassification)
            : SymbolicResult.Failed($"The point is {result.Kind}. {result.Diagnostic}", CriticalPointClassification);
    }

    /// <summary><c>lagrange(f, g, level, x, y, ...)</c>: one equality constraint g = level. The answer is vector(vector(point..., value), ...), one row per candidate.</summary>
    public static SymbolicResult EvaluateConstrainedExtrema(ExpressionNode expression, SymbolicContext context)
    {
        if (!TryCall(expression, "lagrange", ConstrainedExtrema, 4, out var call, out var failure)) return failure!;
        if (!TryVariables(call.Arguments.Skip(3), ConstrainedExtrema, out var variables, out failure)) return failure!;
        var result = new ConstrainedOptimizer(LinearAlgebra.LinearAlgebraProvider.Options).Solve(
            new MultivariableFunction(variables, call.Arguments[0]), [new ConstraintEquation(new MultivariableFunction(variables, call.Arguments[1]), call.Arguments[2])]);
        if (result.Status != ConstrainedStatus.Solved || result.Candidates.IsDefaultOrEmpty)
        {
            var seen = result.Candidates.IsDefaultOrEmpty ? [] : result.Candidates.Where(static c => c.ValueApproximate is not null).Select(static c => c.ValueApproximate!.Value).ToArray();
            var found = seen.Length == 0 ? "" : string.Format(System.Globalization.CultureInfo.InvariantCulture,
                " {0} stationary points were found, with objective values from {1:G6} to {2:G6}, but the list is not complete, so none of them is claimed to be the maximum or the minimum.", seen.Length, seen.Min(), seen.Max());
            return SymbolicResult.Failed($"The constrained problem is {result.Status}. {result.Diagnostic}{found}", ConstrainedExtrema);
        }
        var kept = new List<DomainCondition>();
        ExpressionNode Clean(ExpressionNode node) => Ex.Tidy(RadicalReduction.Reduce(Ex.SimplifyKeeping(node, kept)));
        // The proven global maximum leads and the proven global minimum closes the list, so the extremes are readable without scanning every stationary point.
        var ordered = result.Candidates.Where(static c => c.Value is not null).OrderByDescending(static c => c.ValueApproximate ?? double.NegativeInfinity).ToList();
        var rows = ordered.Select(c => Ex.Fn("vector", [.. c.Point.Select(Clean), Clean(c.Value!)])).ToArray();
        if (rows.Length == 0) return SymbolicResult.Failed("No candidate had an exact value.", ConstrainedExtrema);
        var evaluated = SymbolicResult.Evaluated(Ex.Fn("vector", rows), ConstrainedExtrema);
        return result.GlobalMaximum is { Value: not null } high && result.GlobalMinimum is { Value: not null } low
            ? evaluated with { Diagnostic = $"Each row is a stationary point followed by the objective value there. The maximum is {Clean(high.Value).CanonicalForm}, first row, and the minimum is {Clean(low.Value).CanonicalForm}, last row; both are proven by the extreme value theorem." }
            : evaluated;
    }

    /// <summary><c>globalextrema(f, x, a, b, y, c, d, ...)</c> over a box. The answer is vector(minimum, maximum) and is given only when both are proven.</summary>
    public static SymbolicResult EvaluateGlobalExtrema(ExpressionNode expression, SymbolicContext context)
    {
        if (!TryCall(expression, "globalextrema", GlobalExtrema, 4, out var call, out var failure)) return failure!;
        if ((call.Arguments.Length - 1) % 3 != 0) return SymbolicResult.Failed("globalextrema takes a function and then a variable with its lower and upper bound, for each variable.", GlobalExtrema);
        var bounds = new List<BoxBound>();
        for (var i = 1; i < call.Arguments.Length; i += 3)
        {
            if (call.Arguments[i] is not SymbolExpression symbol) return SymbolicResult.Failed("Each variable must be a plain name.", GlobalExtrema);
            bounds.Add(new(symbol.Name, call.Arguments[i + 1], call.Arguments[i + 2]));
        }
        var function = new MultivariableFunction([.. bounds.Select(static b => b.Variable)], call.Arguments[0]);
        var result = new GlobalExtremaFinder(LinearAlgebra.LinearAlgebraProvider.Options).Find(function, new BoxRegion([.. bounds]));
        return result.IsDetermined
            ? SymbolicResult.Evaluated(Ex.Fn("vector", result.Minimum!.Value, result.Maximum!.Value), GlobalExtrema)
            : SymbolicResult.Failed($"The extrema were not established ({result.Status}). {result.Diagnostic}", GlobalExtrema);
    }

    /// <summary>Exact-only: <c>integral2(f, x, a, b, y, c, d)</c> or <c>integral3(...)</c>, levels listed outermost first.</summary>
    public static SymbolicResult EvaluateMultipleIntegral(ExpressionNode expression, SymbolicContext context)
    {
        if (expression is not FunctionExpression { Name: "integral2" or "integral3" } call)
            return SymbolicResult.Failed("The multiple-integral operation expects an integral2 or integral3 object.", MultipleIntegral);
        var dimension = call.Name == "integral2" ? 2 : 3;
        if (call.Arguments.Length != 1 + 3 * dimension)
            return SymbolicResult.Failed(call.Name + " takes the integrand and, for each variable, the variable and its two bounds.", MultipleIntegral);
        var levels = new List<IteratedLevel>();
        for (var k = 0; k < dimension; k++)
        {
            if (call.Arguments[1 + 3 * k] is not SymbolExpression name) return SymbolicResult.Failed("Each integration level starts with a variable.", MultipleIntegral);
            levels.Add(new(name.Name, call.Arguments[2 + 3 * k], call.Arguments[3 + 3 * k]));
        }
        IteratedIntegral integral;
        try { integral = new(call.Arguments[0], [.. levels]); }
        catch (ArgumentException ex) { return SymbolicResult.Failed(ex.Message, MultipleIntegral); }
        var result = new MultipleIntegrator().Integrate(integral, MultipleIntegralMode.ExactOnly);
        return result.IsExact
            ? SymbolicResult.Evaluated(result.ExactValue!, MultipleIntegral)
            : Unsettled(expression, result.Status, result.Diagnostic, MultipleIntegral);
    }

    private static SymbolicResult Done(ExpressionNode value, ImmutableArray<DomainCondition> conditions, string operation)
    {
        value = Ex.Tidy(TrigReduction.Reduce(value));
        var needed = conditions.Select(static c => c.ToExpression()).ToArray();
        return needed.Length == 0
            ? SymbolicResult.Evaluated(value, operation)
            : SymbolicResult.Conditional(value, new Dictionary<string, string>(), operation, needed);
    }

    private static SymbolicResult Unsettled(ExpressionNode original, CalculusStatus status, string? diagnostic, string operation)
        => status == CalculusStatus.Unsupported || (diagnostic?.StartsWith("provider-unavailable", StringComparison.Ordinal) ?? false)
            ? SymbolicResult.Failed(diagnostic ?? "The expression is outside the supported forms.", operation)
            : SymbolicResult.Incomplete(original, diagnostic ?? "No registered rule settles this expression.", operation);

    private static bool TryCall(ExpressionNode expression, string name, string operation, int minimumArguments, out FunctionExpression call, out SymbolicResult? failure)
    {
        if (expression is FunctionExpression function && function.Name == name && function.Arguments.Length >= minimumArguments)
        {
            call = function;
            failure = null;
            return true;
        }
        call = null!;
        failure = SymbolicResult.Failed("The " + operation + " operation expects " + name + "(expression, variable, ...).", operation);
        return false;
    }

    private static bool TryVariables(IEnumerable<ExpressionNode> nodes, string operation, out ImmutableArray<string> variables, out SymbolicResult? failure)
    {
        var names = new List<string>();
        foreach (var node in nodes)
        {
            if (node is not SymbolExpression symbol) { variables = default; failure = SymbolicResult.Failed("Each variable must be a plain name.", operation); return false; }
            names.Add(symbol.Name);
        }
        if (names.Count == 0 || names.Distinct(StringComparer.Ordinal).Count() != names.Count)
        {
            variables = default;
            failure = SymbolicResult.Failed("List each variable once, at least one.", operation);
            return false;
        }
        variables = [.. names];
        failure = null;
        return true;
    }

    private static bool TryFunction(ExpressionNode expression, string name, string operation, out MultivariableFunction function, out SymbolicResult? failure)
    {
        function = null!;
        if (!TryCall(expression, name, operation, 2, out var call, out failure)) return false;
        if (!TryVariables(call.Arguments.Skip(1), operation, out var variables, out failure)) return false;
        function = new MultivariableFunction(variables, call.Arguments[0]);
        return true;
    }

    private static bool TryField(ExpressionNode expression, string name, string operation, out VectorField field, out SymbolicResult? failure)
    {
        field = null!;
        if (!TryCall(expression, name, operation, 2, out var call, out failure)) return false;
        if (call.Arguments[0] is not FunctionExpression { Name: "vector" } vector) { failure = SymbolicResult.Failed(name + " expects vector(...) as its first argument.", operation); return false; }
        if (!TryVariables(call.Arguments.Skip(1), operation, out var variables, out failure)) return false;
        if (vector.Arguments.Length != variables.Length) { failure = SymbolicResult.Failed("The field needs one component per variable.", operation); return false; }
        field = new VectorField(variables, vector.Arguments);
        return true;
    }
}

/// <summary>The machine-readable list of multivariable strategies and what each needs. A strategy not listed is not supported.</summary>
public static class MultivariableStrategyCatalog
{
    public const string MatrixProvider = StructuralProviders.MatrixOperations;
    public const string QuadratureProvider = CalculusStrategyCatalog.QuadratureProvider;

    public static ImmutableArray<CalculusStrategy> All { get; } =
    [
        new("partial-derivative", CalculusStrategyKind.Derivative, "The other variables are held constant; the single-variable differentiation rules apply to the chosen one."),
        new("mixed-partial", CalculusStrategyKind.Derivative, "Applied in the stated order; equality of mixed orders is claimed only with continuity of the partials established."),
        new("gradient", CalculusStrategyKind.Derivative, "Every first partial exists as an exact expression."),
        new("divergence", CalculusStrategyKind.Derivative, "A field with one component per variable; each diagonal partial exists."),
        new("curl", CalculusStrategyKind.Derivative, "A three-component field in three variables, or a two-component field for the scalar curl."),
        new("laplacian", CalculusStrategyKind.Derivative, "Every second partial in each variable exists as an exact expression."),
        new("hessian", CalculusStrategyKind.Derivative, "All second partials exist; symmetry is reported separately from the matrix."),
        new("jacobian", CalculusStrategyKind.Derivative, "A vector of components over a list of variables; every first partial exists."),
        new("multiple-integral-exact", CalculusStrategyKind.DefiniteIntegral, "Iterated bounds where each bound mentions only outer variables; every inner integral has an exact antiderivative."),
        new("multiple-integral-nested-quadrature", CalculusStrategyKind.DefiniteIntegral, "A registered quadrature provider; the dimension and evaluation count stay inside the declared profile.", StrategyAvailability.ProviderGated, QuadratureProvider),
        new("line-integral", CalculusStrategyKind.DefiniteIntegral, "A parametrized curve with an interval that is ordered and a field defined along it."),
        new("surface-integral", CalculusStrategyKind.DefiniteIntegral, "A parametrized surface whose normal does not vanish on the parameter rectangle."),
        new("green-theorem", CalculusStrategyKind.Theorem, "A two-dimensional field and a simple region with ordered bounds; applicability is separate from numerical agreement."),
        new("stokes-theorem", CalculusStrategyKind.Theorem, "A three-dimensional field and an oriented parametrized surface whose boundary is traced with the induced orientation."),
        new("divergence-theorem", CalculusStrategyKind.Theorem, "A three-dimensional field defined and smooth on a closed solid with ordered bounds and outward orientation."),
        new("lagrange-multipliers", CalculusStrategyKind.CurveAnalysis, "A single equality constraint with a nonvanishing constraint gradient at the candidate."),
        new("hessian-classification", CalculusStrategyKind.Theorem, "A critical point; the sign pattern of the Hessian eigenvalues is read through the registered matrix provider."),
        new("jacobian-determinant", CalculusStrategyKind.Theorem, "A square Jacobian; the determinant is computed through the registered matrix provider.")
    ];

    public static CalculusStrategy? Find(string id) => All.FirstOrDefault(s => s.Id == id);
}
