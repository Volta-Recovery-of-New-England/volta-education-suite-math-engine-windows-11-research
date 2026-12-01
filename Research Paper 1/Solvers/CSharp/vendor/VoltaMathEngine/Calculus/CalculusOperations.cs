using VoltaMathEngine.Expressions;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Calculus;

/// <summary>Bridges the calculus engine into the symbolic operation registry. The operation takes a <c>diff(f, x)</c> or <c>diff(f, x, n)</c> object.</summary>
public static class CalculusOperations
{
    public const string Differentiate = "differentiate";
    public const string Integrate = "integrate";

    /// <summary>The integrate operation takes an indefinite <c>integral</c> object and returns its antiderivative, conditions attached, or keeps the object unevaluated.</summary>
    public static SymbolicResult EvaluateIntegral(ExpressionNode expression, SymbolicContext context)
    {
        ArgumentNullException.ThrowIfNull(expression);
        if (expression is not BoundExpression { BinderKind: "integral" } integral)
            return SymbolicResult.Failed("The integrate operation expects an integral object.", Integrate);
        if (integral.Lower is not null != integral.Upper is not null)
            return SymbolicResult.Failed("A definite integral needs both bounds.", Integrate);
        if (integral.Body.TraversePreOrder().Any(static n => n is BoundExpression { BinderKind: "integral" }))
        {
            // An inner integral is evaluated first, so the outer one sees its closed form (with the outer variable in it) instead of an opaque object.
            var changed = false;
            var inner = SymbolicTraversal.Replace(integral.Body, node =>
            {
                if (node is not BoundExpression { BinderKind: "integral" } nested || EvaluateIntegral(nested, context) is not { Status: SymbolicResultStatus.Evaluated, Expression: { } value }) return null;
                changed = true;
                return value;
            });
            if (changed)
                return EvaluateIntegral(new BoundExpression(integral.BinderKind, integral.BinderName, inner, integral.Lower, integral.Upper), context);
            if (TryPolarDisk(integral, context) is { } polar) return polar;
            if (TryIterated(integral) is { } iterated) return iterated;
        }
        if (StructuralProviders.FirstRequired(integral.Body) is { } provider && provider != StructuralProviders.DifferentialCalculus)
            return SymbolicResult.Failed("provider-unavailable:" + provider, Integrate);
        if (integral.Lower is not null)
            return EvaluateDefinite(integral, expression);
        var result = SymbolicIntegrator.Integrate(integral.Body, integral.BinderName);
        if (result.Status != CalculusStatus.Exact)
            return AmpCalculusBridge.TryIndefinite(integral.Body, integral.BinderName, expression, Integrate) ?? (result.Status == CalculusStatus.Unsupported
                ? SymbolicResult.Failed(result.Diagnostic ?? "The integrand is outside the supported forms.", Integrate)
                : SymbolicResult.Incomplete(expression, result.Diagnostic ?? "No registered rule integrates this expression.", Integrate));
        var needed = result.Conditions.Select(static c => c.ToExpression()).ToArray();
        var value = needed.Length == 0
            ? SymbolicResult.Evaluated(result.WithConstant, Integrate)
            : SymbolicResult.Conditional(result.WithConstant, new Dictionary<string, string>(), Integrate, needed);
        return value with { Rules = [.. result.Steps.Select(static step => step.RuleId).Distinct(StringComparer.Ordinal)] };
    }

    /// <summary>
    /// A double integral over a disk (or half or quarter of one centred at the origin) of an integrand that depends on x and y only through x^2 + y^2 is done in polar form:
    /// angle fraction times the integral of F(r^2) r over [0, R]. Declines unless the integrand is visibly radial and the bounds are exactly such a region.
    /// </summary>
    private static SymbolicResult? TryPolarDisk(BoundExpression outer, SymbolicContext context)
    {
        if (outer.Lower is null || outer.Upper is null || outer.Body is not BoundExpression { BinderKind: "integral", Lower: { } innerLower, Upper: { } innerUpper } inner) return null;
        if (!Ex.TryRational(outer.Lower, out var xLow) || !Ex.TryRational(outer.Upper, out var radius) || radius <= Numerics.Rational.Zero) return null;
        string x = outer.BinderName, y = inner.BinderName;
        if (x == y) return null;

        bool IsRoot(ExpressionNode node) => node is FunctionExpression { Name: "sqrt", Arguments.Length: 1 } root
            && root.Arguments[0] is BinaryExpression { Operator: "-" } difference && Ex.TryRational(difference.Left, out var square) && square == radius * radius
            && difference.Right is BinaryExpression { Operator: "^", Left: SymbolExpression xs, Right: var two } && xs.Name == x && Ex.TryRational(two, out var e) && e == new Numerics.Rational(2, 1);
        var upperRoot = IsRoot(innerUpper);
        var lowerRoot = innerLower is UnaryExpression { Operator: "-", Operand: var negated } && IsRoot(negated);
        var lowerZero = Ex.IsZero(innerLower);
        if (!upperRoot || !(lowerRoot || lowerZero)) return null;
        long quarters;
        if (xLow == -radius) quarters = lowerRoot ? 4 : 2;
        else if (xLow == Numerics.Rational.Zero) quarters = lowerRoot ? 2 : 1;
        else return null;

        const string radial = "polarradius";
        var used = inner.Body.TraversePreOrder().OfType<SymbolExpression>().Select(static s => s.Name).ToHashSet(StringComparer.Ordinal);
        if (used.Contains(radial)) return null;
        bool IsSquare(ExpressionNode n, string name) => n is BinaryExpression { Operator: "^", Left: SymbolExpression s, Right: var p } && s.Name == name && Ex.TryRational(p, out var k) && k == new Numerics.Rational(2, 1);
        var body = SymbolicTraversal.Replace(inner.Body, n => n is BinaryExpression { Operator: "+" } sum
            && ((IsSquare(sum.Left, x) && IsSquare(sum.Right, y)) || (IsSquare(sum.Left, y) && IsSquare(sum.Right, x))) ? Ex.Sym(radial) : null);
        if (body.TraversePreOrder().OfType<SymbolExpression>().Any(s => s.Name == x || s.Name == y)) return null;

        const string r = "polarr";
        if (used.Contains(r)) return null;
        var radialBody = Ex.Mul(SymbolicTraversal.Replace(body, n => n is SymbolExpression { Name: radial } ? Ex.Pow(Ex.Sym(r), 2) : null), Ex.Sym(r));
        var reduced = EvaluateIntegral(new BoundExpression("integral", r, radialBody, Ex.Int(0), outer.Upper), context);
        if (reduced is not { Status: SymbolicResultStatus.Evaluated, Expression: { } value }) return null;
        var angle = Ex.Mul(Ex.Rat(new Numerics.Rational(quarters, 2)), Ex.Pi);
        return SymbolicResult.Evaluated(Ex.Tidy(Ex.Mul(angle, value)), Integrate) with { Rules = ["polar-disk-integral"] };
    }

    /// <summary>
    /// A chain of directly nested definite integrals whose inner level has no closed form on its own (a free outer variable stops the single-variable
    /// integrator classifying singular points) is handed to the multiple integrator as one iterated integral: exact iteration first, then nested quadrature.
    /// </summary>
    private static SymbolicResult? TryIterated(BoundExpression integral)
    {
        var levels = new List<Multivariable.IteratedLevel>();
        ExpressionNode current = integral;
        while (current is BoundExpression { BinderKind: "integral", Lower: { } lower, Upper: { } upper } level)
        {
            if (lower.TraversePreOrder().Any(static n => n is SymbolExpression { Name: "inf" or "infinity" or "∞" })
                || upper.TraversePreOrder().Any(static n => n is SymbolExpression { Name: "inf" or "infinity" or "∞" })) return null;
            levels.Add(new(level.BinderName, lower, upper));
            current = level.Body;
        }
        if (levels.Count < 2 || current.TraversePreOrder().Any(static n => n is BoundExpression)) return null;
        Multivariable.IteratedIntegral iterated;
        try { iterated = new(current, [.. levels]); } catch (ArgumentException) { return null; }
        if (Ex.FreeSymbols(current).Any(name => levels.All(l => l.Variable != name))) return null;
        var options = new Multivariable.MultivariableOptions(Multivariable.UnavailableMatrixProvider.Instance, NumericalMethods.NumericalQuadratureProvider.Instance);
        var result = new Multivariable.MultipleIntegrator(options).Integrate(iterated);
        if (result.IsExact) return SymbolicResult.Evaluated(Ex.Tidy(result.ExactValue!), Integrate) with { Rules = ["iterated-integral"] };
        if (result.Numerical is { Converged: true } numerical && double.IsFinite(numerical.Value))
            return SymbolicResult.Incomplete(new NumericValueExpression(Numerics.NumericValue.Approximate(numerical.Value)), "not exact: numerical value", Integrate) with
            {
                Notes = [$"Not exact: no registered rule found a closed form, so this is a numerical value (nested {numerical.Method}, estimated error {numerical.AchievedError.ToString("G3", System.Globalization.CultureInfo.InvariantCulture)})."]
            };
        return null;
    }

    private static SymbolicResult EvaluateDefinite(BoundExpression integral, ExpressionNode expression)
    {
        DefiniteIntegralRequest? request;
        try
        {
            // Typing a definite integral is the explicit request: an improper one (unbounded at an end) is evaluated as the limit, not refused.
            request = DefiniteIntegralRequest.FromObject(integral, allowImproper: true);
        }
        catch (ArgumentException exception)
        {
            return SymbolicResult.Failed(exception.Message, Integrate);
        }
        if (request is null) return SymbolicResult.Failed("The bounds of this integral are not supported: an infinite lower bound must be minus infinity and an infinite upper bound plus infinity.", Integrate);
        // The calculator registers the engine's own quadrature, so an integral with no exact rule still gets a number, labelled as one.
        var result = DefiniteIntegrator.Integrate(request, new DefiniteIntegralOptions { Quadrature = NumericalMethods.NumericalQuadratureProvider.Instance, MaximumEvaluations = 2_000_000 });
        if (result.IsExact)
            return SymbolicResult.Evaluated(result.ExactValue!, Integrate) with { Rules = [.. result.Steps.Select(static step => step.RuleId).Distinct(StringComparer.Ordinal)] };
        if (result.Basis == IntegralValueBasis.Numerical && result.Numerical is { } numerical && double.IsFinite(numerical.Value))
        {
            var error = numerical.ErrorKind is QuadratureErrorKind.Certified or QuadratureErrorKind.Bound ? "error bound " : "estimated error ";
            var notes = new List<string>
            {
                $"Not exact: no registered rule found a closed form, so this is a numerical value ({numerical.Method}, {error}{numerical.AchievedError.ToString("G3", System.Globalization.CultureInfo.InvariantCulture)}).",
            };
            if (DefiniteIntegrator.ShortOfTolerance(numerical))
                notes.Add($"The requested tolerance {numerical.RequestedTolerance.ToString("G3", System.Globalization.CultureInfo.InvariantCulture)} was not reached; the estimated error is what the evaluation budget and double precision allowed.");
            if (numerical.Verification.Agreement == NumericalAgreement.Agrees)
                notes.Add("A second quadrature method agrees with it.");
            return SymbolicResult.Incomplete(new NumericValueExpression(Numerics.NumericValue.Approximate(numerical.Value)), "not exact: numerical value", Integrate) with { Notes = notes };
        }
        return result.Status == CalculusStatus.Unsupported
            ? SymbolicResult.Failed(result.Diagnostic ?? "The integral is outside the supported forms.", Integrate)
            : SymbolicResult.Incomplete(expression, result.Diagnostic ?? "The integral has no exact value from a registered rule.", Integrate);
    }

    public static SymbolicResult Evaluate(ExpressionNode expression, SymbolicContext context)
    {
        ArgumentNullException.ThrowIfNull(expression);
        if (expression is not FunctionExpression { Name: var name } call || !name.Equals("diff", StringComparison.OrdinalIgnoreCase)
            || call.Arguments.Length is not (2 or 3) || call.Arguments[1] is not SymbolExpression variable)
            return SymbolicResult.Failed("The differentiate operation expects diff(expression, variable) or diff(expression, variable, order).", Differentiate);

        var source = call.Arguments[0];
        if (call.Arguments.Length == 2)
        {
            var result = new CalculusDifferentiator().Differentiate(source, variable.Name);
            return Convert(result.Status, result.Expression, result.Conditions, result.RuleIds, result.Diagnostic, source);
        }
        var higher = new HigherDerivatives().Nth(source, variable.Name, call.Arguments[2]);
        return Convert(higher.Status, higher.Expression, higher.Conditions, higher.Chain.SelectMany(static c => c.RuleIds).Distinct(StringComparer.Ordinal), higher.Diagnostic, source);
    }

    private static SymbolicResult Convert(CalculusStatus status, ExpressionNode? value, IEnumerable<DomainCondition> conditions, IEnumerable<string> rules, string? diagnostic, ExpressionNode source)
    {
        if (status != CalculusStatus.Exact || value is null)
            return status == CalculusStatus.Unevaluated
                ? SymbolicResult.Incomplete(source, diagnostic ?? "No registered rule differentiates this expression.", Differentiate)
                : SymbolicResult.Failed(diagnostic ?? "The derivative could not be computed.", Differentiate);
        var needed = conditions.Select(static c => c.ToExpression()).ToArray();
        var result = needed.Length == 0
            ? SymbolicResult.Evaluated(value, Differentiate)
            : SymbolicResult.Conditional(value, new Dictionary<string, string>(), Differentiate, needed);
        return result with { Rules = [.. rules] };
    }
}
