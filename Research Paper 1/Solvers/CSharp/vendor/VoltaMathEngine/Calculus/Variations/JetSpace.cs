using System.Globalization;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Calculus.Variations;

/// <summary>
/// Functions of one independent variable and their derivatives as independent symbols, the jet convention the differential-equation calls already use:
/// for an unknown y, the symbol y is y itself, y1 is y′, y2 is y″, and so on. The total derivative applies the chain rule with every jet symbol treated
/// as a function of x, which is what turns a partial derivative of a Lagrangian into an ordinary derivative along a curve.
/// </summary>
internal sealed class JetSpace
{
    /// <summary>The highest derivative order a jet symbol may name; it bounds the work for higher-order Lagrangians.</summary>
    internal const int MaximumOrder = 12;

    internal JetSpace(string independent, IReadOnlyList<string> unknowns)
    {
        if (unknowns.Count == 0) throw new VariationsStop(VariationsDisposition.Refused, "name at least one unknown function");
        foreach (var u in unknowns)
        {
            if (u.Length > 0 && char.IsDigit(u[^1]))
                throw new VariationsStop(VariationsDisposition.Refused, $"the unknown {u} ends in a digit, so its derivatives {u}1, {u}2 could not be told apart from other names; rename it");
            if (u == independent) throw new VariationsStop(VariationsDisposition.Refused, $"{u} cannot be both the independent variable and an unknown");
        }
        if (IsJetOfAny(independent, unknowns, out _, out _))
            throw new VariationsStop(VariationsDisposition.Refused, $"the independent variable {independent} is also the name of a derivative of an unknown");
        Independent = independent;
        Unknowns = unknowns;
    }

    internal string Independent { get; }

    internal IReadOnlyList<string> Unknowns { get; }

    /// <summary>The symbol for the j-th derivative of u.</summary>
    internal static string Name(string unknown, int order) => order == 0 ? unknown : unknown + order.ToString(CultureInfo.InvariantCulture);

    internal static ExpressionNode Jet(string unknown, int order) => Ex.Sym(Name(unknown, order));

    /// <summary>True when the symbol names a derivative of one of the unknowns, with which one and its order.</summary>
    internal bool IsJet(string symbol, out string unknown, out int order) => IsJetOfAny(symbol, Unknowns, out unknown, out order);

    private static bool IsJetOfAny(string symbol, IReadOnlyList<string> unknowns, out string unknown, out int order)
    {
        foreach (var u in unknowns)
        {
            if (symbol == u) { unknown = u; order = 0; return true; }
            if (symbol.Length > u.Length && symbol.StartsWith(u, StringComparison.Ordinal) && symbol[u.Length] != '0'
                && symbol[u.Length..].All(char.IsDigit) && int.TryParse(symbol[u.Length..], NumberStyles.None, CultureInfo.InvariantCulture, out var k))
            {
                unknown = u;
                order = k;
                return true;
            }
        }
        unknown = "";
        order = -1;
        return false;
    }

    /// <summary>The highest order of a derivative of the unknown that the expression mentions, or −1 when it mentions none.</summary>
    internal int OrderIn(ExpressionNode expression, string unknown)
    {
        var highest = -1;
        foreach (var symbol in Ex.FreeSymbols(expression))
            if (IsJet(symbol, out var u, out var k) && u == unknown) highest = Math.Max(highest, k);
        if (highest > MaximumOrder) throw new VariationsStop(VariationsDisposition.ResourceLimited, $"derivatives up to order {MaximumOrder} are supported");
        return highest;
    }

    /// <summary>The highest derivative order of any unknown in the expression (zero when it mentions only the unknowns themselves).</summary>
    internal int Order(ExpressionNode expression) => Math.Max(0, Unknowns.Max(u => OrderIn(expression, u)));

    /// <summary>The partial derivative with respect to one symbol, treating every jet symbol as independent.</summary>
    internal static ExpressionNode Partial(ExpressionNode expression, string symbol) =>
        Ex.Mentions(expression, symbol) ? Compact(VariationalAlgebra.D(expression, symbol)) : Ex.Int(0);

    /// <summary>D f = ∂f/∂x + Σ ∂f/∂u_j · u_(j+1), the derivative along a curve with every jet symbol a function of x.</summary>
    internal ExpressionNode Total(ExpressionNode expression)
    {
        var sum = Partial(expression, Independent);
        foreach (var u in Unknowns)
        {
            var top = OrderIn(expression, u);
            if (top + 1 > MaximumOrder) throw new VariationsStop(VariationsDisposition.ResourceLimited, $"derivatives up to order {MaximumOrder} are supported");
            for (var j = 0; j <= top; j++)
            {
                var name = Name(u, j);
                if (!Ex.Mentions(expression, name)) continue;
                sum = Ex.Add(sum, Ex.Mul(Partial(expression, name), Jet(u, j + 1)));
            }
        }
        return Compact(sum);
    }

    /// <summary>The total derivative taken n times.</summary>
    internal ExpressionNode Total(ExpressionNode expression, int times)
    {
        var current = expression;
        for (var i = 0; i < times; i++) current = Total(current);
        return current;
    }

    /// <summary>The Euler operator Σ_j (−1)^j D^j(∂L/∂u_j), which is the Euler–Lagrange expression for u (Euler–Poisson when L has higher derivatives).</summary>
    internal ExpressionNode Euler(ExpressionNode lagrangian, string unknown)
    {
        var k = Math.Max(0, OrderIn(lagrangian, unknown));
        ExpressionNode sum = Ex.Int(0);
        for (var j = 0; j <= k; j++)
        {
            var term = Total(Partial(lagrangian, Name(unknown, j)), j);
            sum = j % 2 == 0 ? Ex.Add(sum, term) : Ex.Sub(sum, term);
        }
        return Compact(sum);
    }

    /// <summary>
    /// The coefficient p_m of the m-th derivative of the variation in the boundary term left by integrating by parts:
    /// p_m = Σ_(j=m+1..k) (−1)^(j−1−m) D^(j−1−m)(∂L/∂u_j). For a first-order Lagrangian p_0 = ∂L/∂u′.
    /// </summary>
    internal ExpressionNode BoundaryCoefficient(ExpressionNode lagrangian, string unknown, int m)
    {
        var k = Math.Max(0, OrderIn(lagrangian, unknown));
        ExpressionNode sum = Ex.Int(0);
        for (var j = m + 1; j <= k; j++)
        {
            var term = Total(Partial(lagrangian, Name(unknown, j)), j - 1 - m);
            sum = (j - 1 - m) % 2 == 0 ? Ex.Add(sum, term) : Ex.Sub(sum, term);
        }
        return Compact(sum);
    }

    /// <summary>The expression along curves u = c(x): every jet symbol u_j becomes the j-th derivative of c.</summary>
    internal ExpressionNode AlongCurve(ExpressionNode expression, IReadOnlyDictionary<string, ExpressionNode> curves)
    {
        var names = new List<string>();
        var values = new List<ExpressionNode>();
        foreach (var (u, curve) in curves)
        {
            var top = OrderIn(expression, u);
            var derivative = curve;
            for (var j = 0; j <= top; j++)
            {
                names.Add(Name(u, j));
                values.Add(derivative);
                if (j < top) derivative = Compact(VariationalAlgebra.D(derivative, Independent));
            }
        }
        return Compact(VariationalAlgebra.Substitute(expression, names, values));
    }

    /// <summary>The smaller of the tidied and the simplified form, so repeated differentiation does not grow faster than it must.</summary>
    internal static ExpressionNode Compact(ExpressionNode expression)
    {
        if (RationalForm.TryFrom(expression) is { } rational) return rational.ToExpression();
        var tidy = Ex.Tidy(expression);
        var simplified = VariationalAlgebra.Simplify(tidy);
        return VariationalAlgebra.Smaller(Ex.NodeCount(simplified) <= Ex.NodeCount(tidy) ? simplified : tidy);
    }
}
