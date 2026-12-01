using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Calculus.Variations;

/// <summary>How one boundary datum y^(m)(endpoint) is declared.</summary>
internal enum DatumKind { Prescribed, Free, OnCurve }

internal sealed record EndpointDatum(DatumKind Kind, ExpressionNode? Value);

/// <summary>An endpoint: its position, fixed or free under a name, and one datum for each derivative order below the order of the Lagrangian.</summary>
internal sealed record Endpoint(ExpressionNode Position, string? FreeName, IReadOnlyList<EndpointDatum> Data)
{
    internal bool PositionFree => FreeName is not null;
}

/// <summary>One generated condition, as an equation at an endpoint, with where it came from.</summary>
internal sealed record BoundaryCondition(ExpressionNode Equation, string Source, int? Order, ExpressionNode Point);

internal sealed record NaturalConditionSet(IReadOnlyList<BoundaryCondition> Conditions, int Needed, IReadOnlyList<string> Notes)
{
    internal bool Balanced => Conditions.Count == Needed;
}

/// <summary>
/// Natural boundary and transversality conditions. The boundary term of the first variation is Σ_m p_m Δy^(m) + (L − Σ_m p_m y^(m+1)) Δx at each end, written
/// with total endpoint variations. Every coefficient whose variation is not forced to vanish by the declared data is set to zero: a free y^(m)(b) gives
/// p_m = 0, a free position gives the transversality condition, and an endpoint on a curve y = φ(x) ties Δy to φ′ Δx. Which case applies is read from the
/// declared data only, never inferred.
/// </summary>
internal static class NaturalConditions
{
    internal static NaturalConditionSet Generate(ExpressionNode lagrangian, JetSpace space, int k, Endpoint left, Endpoint right)
    {
        var y = space.Unknowns[0];
        var notes = new List<string>();
        var conditions = new List<BoundaryCondition>();
        var coefficients = Enumerable.Range(0, k).Select(m => space.BoundaryCoefficient(lagrangian, y, m)).ToArray();
        foreach (var (endpoint, side) in new[] { (left, "left"), (right, "right") })
        {
            if (endpoint.Data.Count != k)
                throw new VariationsStop(VariationsDisposition.Refused, $"the {side} endpoint needs {k} data, one for each of {string.Join(", ", Enumerable.Range(0, k).Select(m => JetSpace.Name(y, m)))}, each a value, free or oncurve(φ)");
            var point = endpoint.PositionFree ? Ex.Sym(endpoint.FreeName!) : endpoint.Position;
            ExpressionNode? slope = null;
            for (var m = 0; m < k; m++)
            {
                var datum = endpoint.Data[m];
                var jetAtPoint = At(space, JetSpace.Jet(y, m), point, k);
                switch (datum.Kind)
                {
                    case DatumKind.Prescribed:
                        Add(conditions, notes, new(EulerLagrange.Equation(jetAtPoint, datum.Value!), "prescribed", m, point));
                        break;
                    case DatumKind.Free:
                        if (VariationalAlgebra.DecideZero(coefficients[m]).Value == true)
                            notes.Add($"At the {side} endpoint the boundary term does not depend on {JetSpace.Name(y, m)}, so its natural condition is empty.");
                        else Add(conditions, notes, new(EulerLagrange.Equation(At(space, coefficients[m], point, k), Ex.Int(0)), "natural", m, point));
                        break;
                    case DatumKind.OnCurve:
                        var curve = datum.Value!;
                        try { slope = JetSpace.Compact(VariationalAlgebra.D(curve, space.Independent)); }
                        catch (VariationsStop stop) { throw new VariationsStop(VariationsDisposition.Refused, $"the curve {ReadableMathFormatter.Format(curve)} must be differentiable at the contact point ({stop.Message})"); }
                        Add(conditions, notes, new(EulerLagrange.Equation(jetAtPoint, Ex.Substitute(curve, space.Independent, point)), "on the curve", m, point));
                        break;
                }
            }
            if (!endpoint.PositionFree) continue;

            // The coefficient of Δx: L − Σ_m p_m y^(m+1), plus p_0 φ′ when y(b) moves along the curve.
            var transversal = lagrangian;
            for (var m = 0; m < k; m++) transversal = Ex.Sub(transversal, Ex.Mul(coefficients[m], JetSpace.Jet(y, m + 1)));
            if (slope is not null) transversal = Ex.Add(transversal, Ex.Mul(coefficients[0], slope));
            transversal = JetSpace.Compact(transversal);
            if (VariationalAlgebra.DecideZero(transversal).Value == true)
                notes.Add($"At the {side} endpoint the boundary term does not depend on the position {endpoint.FreeName}, so its transversality condition is empty.");
            else Add(conditions, notes, new(EulerLagrange.Equation(At(space, transversal, point, k), Ex.Int(0)), "transversality", null, point));
            if (k == 1 && endpoint.Data[0].Kind == DatumKind.Free)
                notes.Add($"At the {side} endpoint both the position and the value are free, so the two conditions together give L = 0 there.");
        }

        var free = (left.PositionFree ? 1 : 0) + (right.PositionFree ? 1 : 0);
        var needed = 2 * k + free;
        notes.Add($"The equation has order {2 * k} where ∂²L/∂{JetSpace.Name(y, k)}² is not zero, so it needs {2 * k} conditions{(free > 0 ? $", plus one for each of the {free} free endpoint position{(free == 1 ? "" : "s")}" : "")}: {needed} in all.");
        return new(conditions, needed, notes);
    }

    /// <summary>The expression at an endpoint: x becomes the point, and each jet symbol y_j becomes y_j(point).</summary>
    private static ExpressionNode At(JetSpace space, ExpressionNode expression, ExpressionNode point, int k)
    {
        var y = space.Unknowns[0];
        var names = new List<string> { space.Independent };
        var values = new List<ExpressionNode> { point };
        for (var j = 0; j <= Math.Max(2 * k, space.OrderIn(expression, y)); j++)
        {
            names.Add(JetSpace.Name(y, j));
            values.Add(Ex.Fn(JetSpace.Name(y, j), point));
        }
        return VariationalAlgebra.Display(VariationalAlgebra.Substitute(expression, names, values));
    }

    /// <summary>A condition equal to one already present is kept once, and the repeat is noted.</summary>
    private static void Add(List<BoundaryCondition> conditions, List<string> notes, BoundaryCondition condition)
    {
        var difference = Difference(condition.Equation);
        foreach (var existing in conditions)
        {
            var other = Difference(existing.Equation);
            if (VariationalAlgebra.DecideZero(Ex.Sub(difference, other)).Value == true || VariationalAlgebra.DecideZero(Ex.Add(difference, other)).Value == true)
            {
                notes.Add($"The {condition.Source} condition {ReadableMathFormatter.Format(condition.Equation)} coincides with the {existing.Source} condition, so it is kept once.");
                return;
            }
        }
        conditions.Add(condition);
    }

    private static ExpressionNode Difference(ExpressionNode equation) =>
        equation is BinaryExpression { Operator: "=", Left: var l, Right: var r } ? Ex.Sub(l, r) : equation;

    /// <summary>
    /// The condition as odecondcheck's vector(x0, m, v), when it fixes one derivative at a rational point to a rational value: a prescribed value, or a
    /// natural condition that is linear in a single derivative with rational coefficients.
    /// </summary>
    internal static ExpressionNode? AsConditionTriple(BoundaryCondition condition, string unknown)
    {
        if (!Ex.TryRational(condition.Point, out var x0)) return null;
        var difference = Difference(condition.Equation);
        var calls = new List<(int Order, FunctionExpression Call)>();
        Collect(difference);
        if (calls.Select(static c => c.Order).Distinct().Count() != 1) return null;
        var order = calls[0].Order;
        var placeholder = "zz_condition_value";
        var replaced = Replace(difference);
        if (!SparsePolynomial.TryFromExpression(Ex.Tidy(replaced), out var polynomial)) return null;
        var slope = polynomial.Derivative(placeholder);
        if (!slope.Derivative(placeholder).IsZero) return null;
        var c1 = Ex.Tidy(slope.ToExpression());
        var c0 = Ex.Tidy(Ex.Substitute(replaced, placeholder, Ex.Int(0)));
        if (!Ex.TryRational(c1, out var a) || a == Rational.Zero) return null;
        if (!Ex.TryRational(c0, out var b)) return null;
        return Ex.Fn("vector", Ex.Rat(x0), Ex.Int(order), Ex.Rat(-b / a));

        void Collect(ExpressionNode node)
        {
            if (node is FunctionExpression f && f.Arguments.Length == 1 && Order(f.Name) is { } k) { calls.Add((k, f)); return; }
            if (!node.Children.IsDefaultOrEmpty) foreach (var child in node.Children) Collect(child);
        }

        ExpressionNode Replace(ExpressionNode node)
        {
            if (node is FunctionExpression f && f.Arguments.Length == 1 && Order(f.Name) is not null) return Ex.Sym(placeholder);
            return node.Children.IsDefaultOrEmpty ? node : SymbolicTraversal.Rebuild(node, [.. node.Children.Select(Replace)]);
        }

        int? Order(string name)
        {
            if (name == unknown) return 0;
            return name.StartsWith(unknown, StringComparison.Ordinal) && name.Length > unknown.Length && name[unknown.Length..].All(char.IsDigit)
                ? int.Parse(name[unknown.Length..], System.Globalization.CultureInfo.InvariantCulture) : null;
        }
    }
}
