using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Calculus;

internal sealed partial class IntegrationEngine
{
    internal ExpressionNode? RequestedSubstitution { get; init; }
    internal (ExpressionNode U, ExpressionNode Dv)? RequestedParts { get; init; }

    internal static ExpressionNode Replace(ExpressionNode node, Func<ExpressionNode, ExpressionNode?> mapper)
    {
        var mapped = mapper(node);
        if (mapped is not null) return mapped;
        if (node.Children.IsDefaultOrEmpty) return node;
        var children = node.Children.Select(child => Replace(child, mapper)).ToImmutableArrayCompat();
        return SymbolicTraversal.Rebuild(node, children);
    }

    /// <summary>Rewrites the integrand's variable part in terms of t = u(x); returns null when some occurrence of x cannot be expressed through t.</summary>
    private ExpressionNode? Express(ExpressionNode expression, ExpressionNode u, string t)
    {
        var tNode = Ex.Sym(t);
        // Decompose u as L^q so that powers of L map onto powers of t.
        ExpressionNode uBase = u;
        var q = Rational.One;
        if (u is BinaryExpression { Operator: "^" } power && Ex.TryRational(power.Right, out var exponent) && exponent != Rational.Zero) { uBase = power.Left; q = exponent; }
        else if (u is FunctionExpression { Name: "sqrt", Arguments.Length: 1 } root) { uBase = root.Arguments[0]; q = new Rational(1, 2); }

        ExpressionNode? powerMapper(ExpressionNode node)
        {
            if (node.CanonicalForm == u.CanonicalForm) return tNode;
            if (q == Rational.One) return null;
            Rational m;
            ExpressionNode target;
            if (node is BinaryExpression { Operator: "^" } p && Ex.TryRational(p.Right, out var pm)) { target = p.Left; m = pm; }
            else if (node is FunctionExpression { Name: "sqrt", Arguments.Length: 1 } r) { target = r.Arguments[0]; m = new Rational(1, 2); }
            else { target = node; m = Rational.One; }
            if (target.CanonicalForm != uBase.CanonicalForm) return null;
            var ratio = m / q;
            if (!ratio.Denominator.IsOne || System.Numerics.BigInteger.Abs(ratio.Numerator) > 24) return null;
            return ratio == Rational.One ? tNode : Ex.Pow(tNode, Ex.Rat(ratio));
        }

        ExpressionNode? eulerMapper(ExpressionNode node)
        {
            if (node.CanonicalForm == u.CanonicalForm) return tNode;
            if (!FactorForm.IsEulerPower(node) || !FactorForm.IsEulerPower(u)) return null;
            var vu = ((BinaryExpression)u).Right;
            var vn = ((BinaryExpression)node).Right;
            if (!LinearArgument.TryGet(vu, _x, out var lu) || !LinearArgument.TryGet(vn, _x, out var ln) || lu.SlopeValue is not { } su || ln.SlopeValue is not { } sn) return null;
            var k = sn / su;
            var remainder = Ex.SimplifyKeeping(Ex.Sub(vn, Ex.Mul(Ex.Rat(k), vu)), []);
            if (Ex.Mentions(remainder, _x)) return null;
            var scaled = k == Rational.One ? (ExpressionNode)tNode : Ex.Pow(tNode, Ex.Rat(k));
            return Ex.IsZero(remainder) ? scaled : Ex.Mul(Ex.Pow(Ex.E, remainder), scaled);
        }

        var result = Replace(expression, FactorForm.IsEulerPower(u) ? eulerMapper : powerMapper);
        if (Ex.Mentions(result, _x) && LinearArgument.TryGet(u, _x, out var linear) && linear.SlopeValue is { } slope && linear.OffsetValue is { } offset)
        {
            var inverse = Ex.Div(Ex.Sub(tNode, Ex.Rat(offset)), Ex.Rat(slope));
            result = Ex.Substitute(result, _x, inverse);
        }
        return Ex.Mentions(result, _x) ? null : result;
    }

    private IEnumerable<ExpressionNode> SubstitutionCandidates(ExpressionNode integrand)
    {
        var seen = new HashSet<string>(StringComparer.Ordinal) { integrand.CanonicalForm };
        var candidates = new List<ExpressionNode>();
        foreach (var node in integrand.TraversePreOrder())
        {
            if (node is SymbolExpression or LiteralExpression or NamedConstantExpression or NumericValueExpression or BoundExpression or PiecewiseExpression) continue;
            if (node is BinaryExpression { Operator: "*" or "/" } or UnaryExpression) continue;
            if (!Ex.Mentions(node, _x)) continue;
            if (!seen.Add(node.CanonicalForm)) continue;
            candidates.Add(node);
        }
        return candidates.OrderBy(Ex.NodeCount).ThenBy(static c => c.CanonicalForm, StringComparer.Ordinal).Take(14);
    }

    private ExpressionNode? USubstitution(ExpressionNode integrand, FactorForm form, bool onlyRequested = false)
    {
        if (_depth > 2) return null;
        if (RequestedSubstitution is { } requested)
        {
            var explicitResult = TrySubstitution(integrand, form, NormalizeExponentials(requested), requested: true);
            if (explicitResult is not null || onlyRequested) return explicitResult;
        }
        else if (onlyRequested) return null;
        foreach (var candidate in SubstitutionCandidates(integrand))
        {
            var result = TrySubstitution(integrand, form, candidate, requested: false);
            if (result is not null) return result;
            if (_budget.Remaining <= 0) return null;
        }
        return null;
    }

    private ExpressionNode? TrySubstitution(ExpressionNode integrand, FactorForm form, ExpressionNode u, bool requested)
    {
        if (!Ex.Mentions(u, _x)) return null;
        var du = Derivative(u, _x);
        if (du is null || Ex.IsZero(du)) return null;
        var quotient = form.DividedBy(FactorForm.Parse(du, _x));
        if (quotient is null) return null;
        var t = FreshVariable(integrand);
        var transformed = Express(quotient.ToExpression(), u, t);
        if (transformed is null) return null;
        var child = Child(t);
        var antiderivative = child.Solve(transformed);
        if (antiderivative is null) return null;
        Absorb(child, c => Ex.Substitute(c, t, u));
        Step("u-substitution", (requested ? "With the requested substitution " : "With the substitution ") + t + " = " + u.CanonicalForm + " and d" + t + " = (" + du.CanonicalForm + ") d" + _x + ", the integral becomes one in " + t + ".", integrand, null);
        return Ex.Substitute(antiderivative, t, u);
    }

    // ---- integration by parts ----

    private static int LiateRank(ExpressionNode factorBase, string variable)
    {
        if (factorBase is FunctionExpression function)
        {
            if (InverseFunctions.Contains(function.Name) || function.Name is "acot" or "asec" or "acsc") return 0;
            if (function.Name is "ln" or "log") return 1;
            if (function.Name is "sin" or "cos" or "tan" or "cot" or "sec" or "csc" or "sinh" or "cosh" or "tanh") return 3;
            return 5;
        }
        if (FactorForm.IsEulerPower(factorBase) || factorBase is BinaryExpression { Operator: "^" } p && Ex.IsConstantNode(p.Left, variable)) return 4;
        return RPoly.TryParse(factorBase, variable, out _) || factorBase is SymbolExpression ? 2 : 5;
    }

    private ExpressionNode? AutomaticParts(FactorForm form, bool onlyRequested = false)
    {
        if (_depth > 2 || !form.HasUnitConstant) return null;
        if (RequestedParts is { } requested)
        {
            var explicitResult = PartsWith(form, requested.U, requested.Dv, requested: true);
            if (explicitResult is not null || onlyRequested) return explicitResult;
        }
        else if (onlyRequested) return null;
        var ordered = form.Factors.Select((f, i) => (Factor: f, Index: i)).OrderBy(p => LiateRank(p.Factor.Base, _x)).ThenBy(p => p.Index).Take(3).ToList();
        foreach (var ((b, e), _) in ordered)
        {
            var key = b.CanonicalForm;
            var u = FactorForm.Power(b, e);
            var dv = form.Without(f => f.Base.CanonicalForm == key).ToExpression();
            var result = PartsWith(form, u, dv, requested: false);
            if (result is not null) return result;
            if (_budget.Remaining <= 0) return null;
        }
        return null;
    }

    private ExpressionNode? PartsWith(FactorForm form, ExpressionNode u, ExpressionNode dv, bool requested)
    {
        u = NormalizeExponentials(u);
        dv = NormalizeExponentials(dv);
        if (!FactorsMatch(form, FactorForm.Parse(Ex.Mul(u, dv), _x))) return null;
        var du = Derivative(u, _x);
        if (du is null) return null;
        var v = SolveNested(dv);
        if (v is null) return null;
        var next = Ex.Mul(v, du);
        var nextForm = FactorForm.Parse(next, _x);
        if (nextForm.Constants.Count == 0 && nextForm.Factors.Count > 0 && SameVariablePart(nextForm, form))
        {
            // The integral returned to a multiple of itself: I = u v - k I, so I = u v / (1 + k).
            var k = nextForm.Coefficient / form.Coefficient;
            if (k == -Rational.One) return null;
            Step("integration-by-parts-cycle", "Integration by parts returned a multiple of the original integral; solving the resulting equation for the integral gives the result.", form.ToExpression(), null);
            return Ex.Div(Ex.Mul(u, v), Ex.Rat(Rational.One + k));
        }
        var inner = SolveNested(next);
        if (inner is null) return null;
        Step("integration-by-parts", (requested ? "With the requested split u = " : "With u = ") + u.CanonicalForm + " and dv = (" + dv.CanonicalForm + ") d" + _x + ", the integral is u v minus the integral of v du.", form.ToExpression(), null);
        return Ex.Sub(Ex.Mul(u, v), inner);
    }

    private static bool FactorsMatch(FactorForm a, FactorForm b)
        => a.Coefficient == b.Coefficient && a.Constants.Count == b.Constants.Count && SameVariablePart(a, b)
            && a.Constants.All(f => b.Constants.Any(g => g.Base.CanonicalForm == f.Base.CanonicalForm && g.Exponent == f.Exponent));

    private static bool SameVariablePart(FactorForm a, FactorForm b)
        => a.Factors.Count == b.Factors.Count && a.Factors.All(f => b.Factors.Any(g => g.Base.CanonicalForm == f.Base.CanonicalForm && g.Exponent == f.Exponent));
}

internal static class ImmutableArrayCompat
{
    internal static System.Collections.Immutable.ImmutableArray<ExpressionNode> ToImmutableArrayCompat(this IEnumerable<ExpressionNode> source) => [.. source];
}
