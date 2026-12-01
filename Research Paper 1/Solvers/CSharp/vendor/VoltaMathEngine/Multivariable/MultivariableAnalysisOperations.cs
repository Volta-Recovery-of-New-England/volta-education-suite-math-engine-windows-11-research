using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Multivariable;

/// <summary>
/// Typed calls for the gradient-based multivariable engines that had no way to be typed: directional derivatives, the greatest rate of increase,
/// tangent planes, linearizations and joint limits. The point and any direction are written as vector(...), and the variables come last.
/// A handler refuses a call that is not its own in the shared wording, which is how the call name is found.
/// </summary>
public static class MultivariableAnalysisOperations
{
    public const string DirectionalDerivative = "directional-derivative";
    public const string MaximumRate = "maximum-rate";
    public const string MaximumDirection = "maximum-direction";
    public const string TangentPlane = "tangent-plane";
    public const string Linearization = "linearization";
    public const string JointLimit = "joint-limit";

    public static IEnumerable<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All { get; } =
    [
        (DirectionalDerivative, "Directional derivative at a point, as dirderiv(f, vector(point), vector(direction), x, y)", EvaluateDirectional),
        (MaximumRate, "Greatest rate of increase at a point, as maxrate(f, vector(point), x, y)", EvaluateMaximumRate),
        (MaximumDirection, "Direction of greatest increase at a point, as maxdir(f, vector(point), x, y)", EvaluateMaximumDirection),
        (TangentPlane, "Tangent plane to z = f(x, y) at a point, as tangentplane(f, vector(point), x, y)", EvaluateTangentPlane),
        (Linearization, "Linear approximation at a point, as linearize(f, vector(point), x, y)", EvaluateLinearization),
        (JointLimit, "Limit of a function of several variables at a point, as jointlimit(f, vector(point), x, y)", EvaluateJointLimit)
    ];

    private static bool TryCall(ExpressionNode expression, string name, string operation, int minimum, out FunctionExpression call, out SymbolicResult? failure)
    {
        if (expression is FunctionExpression function && function.Name.Equals(name, StringComparison.OrdinalIgnoreCase) && function.Arguments.Length >= minimum)
        {
            call = function;
            failure = null;
            return true;
        }

        call = null!;
        failure = SymbolicResult.Failed($"The {operation} operation expects {name} with {minimum} or more arguments.", operation);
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

    private static bool TryVector(ExpressionNode node, string what, string operation, int arity, out ImmutableArray<ExpressionNode> components, out SymbolicResult? failure)
    {
        components = default;
        if (node is not FunctionExpression { Name: "vector" } vector) { failure = SymbolicResult.Failed($"The {what} must be written as vector(...).", operation); return false; }
        if (vector.Arguments.Length != arity) { failure = SymbolicResult.Failed($"The {what} needs {arity} components, one per variable.", operation); return false; }
        components = [.. vector.Arguments];
        failure = null;
        return true;
    }

    /// <summary>Reads f, vector(point) and the trailing variables, which start after <paramref name="fixedArguments"/> arguments.</summary>
    private static bool TryAtPoint(ExpressionNode expression, string name, string operation, int fixedArguments, out MultivariableFunction function, out ImmutableArray<ExpressionNode> point, out FunctionExpression call, out SymbolicResult? failure)
    {
        function = null!;
        point = default;
        if (!TryCall(expression, name, operation, fixedArguments + 1, out call, out failure)) return false;
        if (!TryVariables(call.Arguments.Skip(fixedArguments), operation, out var variables, out failure)) return false;
        if (!TryVector(call.Arguments[1], "point", operation, variables.Length, out point, out failure)) return false;
        function = new MultivariableFunction(variables, call.Arguments[0]);
        return true;
    }

    private static SymbolicResult EvaluateDirectional(ExpressionNode expression, SymbolicContext context)
    {
        if (!TryAtPoint(expression, "dirderiv", DirectionalDerivative, 3, out var function, out var point, out var call, out var failure)) return failure!;
        if (!TryVector(call.Arguments[2], "direction", DirectionalDerivative, function.Arity, out var direction, out failure)) return failure!;
        var result = new GradientOperator().Directional(function, point, new ExpressionVector(direction, function.Variables));
        return result.Value is { } value
            ? SymbolicResult.Evaluated(Ex.Tidy(value), DirectionalDerivative)
            : Unsettled(expression, result.Diagnostic, DirectionalDerivative);
    }

    private static SymbolicResult EvaluateMaximumRate(ExpressionNode expression, SymbolicContext context)
    {
        if (!TryAtPoint(expression, "maxrate", MaximumRate, 2, out var function, out var point, out _, out var failure)) return failure!;
        var result = new GradientOperator().Maximum(function, point);
        return result.Magnitude is { } magnitude
            ? SymbolicResult.Evaluated(Ex.Tidy(magnitude), MaximumRate)
            : Unsettled(expression, result.Diagnostic, MaximumRate);
    }

    private static SymbolicResult EvaluateMaximumDirection(ExpressionNode expression, SymbolicContext context)
    {
        if (!TryAtPoint(expression, "maxdir", MaximumDirection, 2, out var function, out var point, out _, out var failure)) return failure!;
        var result = new GradientOperator().Maximum(function, point);
        return result.Direction is { } direction
            ? SymbolicResult.Evaluated(direction.ToExpression(), MaximumDirection)
            : Unsettled(expression, result.Diagnostic, MaximumDirection);
    }

    private static SymbolicResult EvaluateTangentPlane(ExpressionNode expression, SymbolicContext context)
    {
        if (!TryAtPoint(expression, "tangentplane", TangentPlane, 2, out var function, out var point, out _, out var failure)) return failure!;
        var result = new GradientOperator().TangentToGraph(function, point);
        return result.Status == TangentPlaneStatus.Regular && result.Equation is { } equation
            ? SymbolicResult.Evaluated(equation, TangentPlane)
            : Unsettled(expression, result.Diagnostic, TangentPlane);
    }

    private static SymbolicResult EvaluateLinearization(ExpressionNode expression, SymbolicContext context)
    {
        if (!TryAtPoint(expression, "linearize", Linearization, 2, out var function, out var point, out _, out var failure)) return failure!;
        var result = new GradientOperator().Linearize(function, point);
        return result.Approximation is { } approximation
            ? SymbolicResult.Evaluated(Ex.Tidy(approximation), Linearization)
            : Unsettled(expression, result.Diagnostic, Linearization);
    }

    private static SymbolicResult EvaluateJointLimit(ExpressionNode expression, SymbolicContext context)
    {
        if (!TryAtPoint(expression, "jointlimit", JointLimit, 2, out var function, out var point, out _, out var failure)) return failure!;
        var result = MultivariableLimits.Evaluate(function, point, DefaultPaths(function.Arity));
        return result.Status switch
        {
            JointLimitStatus.Exists when result.Value is { } value => SymbolicResult.Evaluated(Ex.Tidy(value), JointLimit),
            JointLimitStatus.DoesNotExist => SymbolicResult.Failed(result.Diagnostic ?? "Two approach paths give different limits, so the limit does not exist.", JointLimit),
            _ => Unsettled(expression, result.Diagnostic ?? "The limit was not established by any registered rule.", JointLimit)
        };
    }

    /// <summary>Straight lines along each axis, the diagonals and one steeper line; enough to refute a limit, never to prove one.</summary>
    private static IReadOnlyList<ApproachPath> DefaultPaths(int arity)
    {
        var paths = new List<ApproachPath>();
        for (var axis = 0; axis < arity; axis++)
        {
            var direction = new long[arity];
            direction[axis] = 1;
            paths.Add(ApproachPath.Line("axis-" + axis, direction));
        }

        paths.Add(ApproachPath.Line("diagonal", [.. Enumerable.Repeat(1L, arity)]));
        if (arity >= 2)
        {
            var mixed = Enumerable.Repeat(1L, arity).ToArray();
            mixed[1] = -1;
            paths.Add(ApproachPath.Line("antidiagonal", mixed));
            var steep = Enumerable.Repeat(1L, arity).ToArray();
            steep[1] = 2;
            paths.Add(ApproachPath.Line("steep", steep));
        }

        return paths;
    }

    private static SymbolicResult Unsettled(ExpressionNode original, string? diagnostic, string operation)
        => diagnostic is not null && (diagnostic.Contains("not established", StringComparison.OrdinalIgnoreCase) || diagnostic.Contains("no registered", StringComparison.OrdinalIgnoreCase))
            ? SymbolicResult.Incomplete(original, diagnostic, operation)
            : SymbolicResult.Failed(diagnostic ?? "The expression is outside the supported forms.", operation);
}
