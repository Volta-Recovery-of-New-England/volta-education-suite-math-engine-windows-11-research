using System.Collections.Immutable;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Calculus;

/// <summary>dy/dx (and optionally d2y/dx2) of a relation F(x, y) = 0, written in x and y, with the condition that makes the derivative exist.</summary>
public sealed record ImplicitDerivativeResult(CalculusStatus Status, ExpressionNode Relation, string Independent, string Dependent, ExpressionNode? First,
    ExpressionNode? Second, ImmutableArray<DomainCondition> Conditions, ImmutableArray<CalculusRuleStep> Steps, string? Diagnostic = null)
{
    public bool IsExact => Status == CalculusStatus.Exact;
}

/// <summary>
/// Implicit differentiation by the implicit function theorem: with F(x, y) = 0 and F_y nonzero, dy/dx = -F_x / F_y. The condition F_y != 0 is
/// always recorded because it is what makes y a function of x near a point; where it fails the result says nothing about the curve.
/// </summary>
public static class ImplicitDifferentiation
{
    public static ImplicitDerivativeResult Differentiate(ExpressionNode relation, string independent, string dependent, int order = 1)
    {
        ArgumentNullException.ThrowIfNull(relation);
        if (independent == dependent || string.IsNullOrWhiteSpace(independent) || string.IsNullOrWhiteSpace(dependent))
            throw new ArgumentException("The independent and dependent variables must be distinct names.");
        if (order is < 1 or > 2) return Refused(CalculusStatus.Unsupported, relation, independent, dependent, "Only the first and second implicit derivatives are supported.");

        ExpressionNode f;
        if (relation is BinaryExpression { Operator: "==" or "=" } equation) f = Ex.Sub(equation.Left, equation.Right);
        else return Refused(CalculusStatus.Unsupported, relation, independent, dependent, "An implicit relation must be an equation.");
        f = Ex.SimplifyKeeping(f, []);

        var engine = new CalculusDifferentiator();
        var fx = engine.Differentiate(f, independent);
        var fy = engine.Differentiate(f, dependent);
        if (!fx.IsExact || !fy.IsExact) return Refused(fx.IsExact ? fy.Status : fx.Status, relation, independent, dependent, fx.Diagnostic ?? fy.Diagnostic ?? "A partial derivative could not be computed.");

        var steps = ImmutableArray.CreateBuilder<CalculusRuleStep>();
        steps.Add(new("implicit-differentiation", "Moved the right side across and differentiated F(x, y) = 0 with y treated as a function of x.", relation, f));
        var denominator = fy.Expression!;
        if (Ex.IsZero(denominator)) return Refused(CalculusStatus.Unsupported, relation, independent, dependent, "F_y is identically zero, so y is not determined by x.");
        var first = Ex.SimplifyKeeping(Ex.Div(Ex.Neg(fx.Expression!), denominator), []);
        steps.Add(new("implicit-function-theorem", "dy/dx = -F_x / F_y wherever F_y is nonzero.", f, first));
        var conditions = ImmutableArray.CreateBuilder<DomainCondition>();
        conditions.Add(new(denominator, DomainRelation.NonZero, "F_y must be nonzero for y to be a differentiable function of x"));
        foreach (var condition in fx.Conditions.Concat(fy.Conditions)) conditions.Add(condition);
        if (order == 1) return new(CalculusStatus.Exact, relation, independent, dependent, first, null, conditions.ToImmutable(), steps.ToImmutable());

        // d/dx of g(x, y(x)) = g_x + g_y * y'.
        var gx = engine.Differentiate(first, independent);
        var gy = engine.Differentiate(first, dependent);
        if (!gx.IsExact || !gy.IsExact) return Refused(CalculusStatus.Unevaluated, relation, independent, dependent, "The second derivative needs a partial derivative that is not exact.");
        var second = Ex.SimplifyKeeping(Ex.Add(gx.Expression!, Ex.Mul(gy.Expression!, first)), []);
        steps.Add(new("implicit-second-derivative", "d2y/dx2 = d/dx(y') with y substituted by y(x) through the chain rule.", first, second));
        return new(CalculusStatus.Exact, relation, independent, dependent, first, second, conditions.ToImmutable(), steps.ToImmutable());
    }

    private static ImplicitDerivativeResult Refused(CalculusStatus status, ExpressionNode relation, string independent, string dependent, string diagnostic)
        => new(status, relation, independent, dependent, null, null, [], [], diagnostic);
}
