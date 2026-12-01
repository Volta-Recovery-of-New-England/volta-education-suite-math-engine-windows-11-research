using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

/// <summary>Exact helpers over rational functions that the analytic ODE engines share.</summary>
internal static class RationalFunctionTools
{
    internal static RPoly Lcm(RPoly a, RPoly b)
    {
        if (a.IsZero || b.IsZero) return RPoly.Zero;
        var g = RPoly.Gcd(a, b);
        return g.Degree > 0 ? AmpPoly.ExactDivide(a.Mul(b), g).Monic() : a.Mul(b).Monic();
    }

    /// <summary>Multiplicity of x0 as a root of a nonzero polynomial.</summary>
    internal static int RootMultiplicity(RPoly p, Rational x0) => FactorMultiplicity(p, new RPoly([-x0, Rational.One]));

    /// <summary>Multiplicity of a nonconstant polynomial g as a factor of a nonzero polynomial p.</summary>
    internal static int FactorMultiplicity(RPoly p, RPoly g)
    {
        if (p.IsZero) throw new ArgumentException("The zero polynomial has no factor multiplicity.", nameof(p));
        if (g.Degree < 1) throw new ArgumentException("The factor must be nonconstant.", nameof(g));
        var count = 0;
        while (p.Degree >= g.Degree)
        {
            var (quotient, remainder) = p.DivRem(g);
            if (!remainder.IsZero) break;
            p = quotient;
            count++;
        }
        return count;
    }

    /// <summary>Order of vanishing of f along the irreducible polynomial g (negative for a pole).</summary>
    internal static int ValuationAlong(RFunc f, RPoly g) =>
        f.IsZero ? int.MaxValue : FactorMultiplicity(f.Num, g) - FactorMultiplicity(f.Den, g);

    /// <summary>Order of vanishing of f at x0 (negative for a pole); <see cref="int.MaxValue"/> for the zero function.</summary>
    internal static int ValuationAt(RFunc f, Rational x0) =>
        f.IsZero ? int.MaxValue : RootMultiplicity(f.Num, x0) - RootMultiplicity(f.Den, x0);

    /// <summary>Degree of f at infinity: the exponent e with f ~ c·x^e; <see cref="int.MinValue"/> for the zero function.</summary>
    internal static int DegreeAtInfinity(RFunc f) => f.IsZero ? int.MinValue : f.Num.Degree - f.Den.Degree;

    /// <summary>A pairwise-coprime set of monic polynomials such that every input is a product of powers of members.</summary>
    internal static List<RPoly> CoprimeBase(IEnumerable<RPoly> inputs)
    {
        var items = new List<RPoly>();
        var queue = new Queue<RPoly>(inputs.Where(p => p.Degree >= 1).Select(p => p.Monic()));
        while (queue.Count > 0)
        {
            var q = queue.Dequeue();
            if (q.Degree < 1) continue;
            var split = false;
            for (var i = 0; i < items.Count; i++)
            {
                var g = RPoly.Gcd(items[i], q).Monic();
                if (g.Degree < 1) continue;
                var b = items[i];
                items.RemoveAt(i);
                queue.Enqueue(AmpPoly.ExactDivide(b, g).Monic());
                queue.Enqueue(g);
                queue.Enqueue(AmpPoly.ExactDivide(q, g).Monic());
                split = true;
                break;
            }
            if (!split) items.Add(q);
        }
        return items;
    }

    /// <summary>p(x + δ) as a polynomial in δ.</summary>
    internal static RPoly TaylorShift(RPoly p, Rational x)
    {
        var result = RPoly.Zero;
        var u = new RPoly([x, Rational.One]);
        for (var k = p.Degree; k >= 0; k--) result = result.Mul(u).Add(RPoly.Const(p[k]));
        return result;
    }

    internal static RFunc Constant(long n, long d = 1) => RFunc.FromRational(new Rational(n, d));
}

/// <summary>
/// A homogeneous linear ordinary differential equation Σ c_j(x)·y^(j) = 0 whose coefficients are exact rational functions over Q.
/// c_j multiplies the j-th derivative, so c_n is the leading coefficient.
/// </summary>
internal sealed class LinearOde
{
    private readonly RFunc[] _c;

    internal LinearOde(IEnumerable<RFunc> coefficients)
    {
        var list = coefficients.ToList();
        while (list.Count > 0 && list[^1].IsZero) list.RemoveAt(list.Count - 1);
        if (list.Count < 2) throw new ArgumentException("A differential equation needs a nonzero leading coefficient of order at least one.", nameof(coefficients));
        _c = [.. list];
    }

    internal int Order => _c.Length - 1;
    internal RFunc this[int j] => j >= 0 && j < _c.Length ? _c[j] : RFunc.Zero;
    internal IReadOnlyList<RFunc> Coefficients => _c;
    internal RFunc Leading => _c[^1];

    internal static LinearOde FromPolynomials(params RPoly[] coefficients) => new(coefficients.Select(RFunc.FromPoly));

    /// <summary>The second-order equation y″ + f·y′ + g·y = 0.</summary>
    internal static LinearOde SecondOrder(RFunc f, RFunc g) => new([g, f, RFunc.One]);

    /// <summary>The normalized coefficient p_i of y^(n−i) after division by the leading coefficient, for i = 1…n.</summary>
    internal RFunc P(int i) => this[Order - i] / Leading;

    internal LinearOde Normalized() => new(_c.Select(c => c / Leading));

    /// <summary>
    /// Polynomial coefficients A_j with A_j = c_j·L for the least L clearing every denominator, divided by the gcd of all A_j.
    /// Returns the gcd that was divided out, which carries the common zeros of every coefficient.
    /// </summary>
    internal (RPoly[] Coefficients, RPoly CommonFactor) ToPolynomial()
    {
        var lcm = RPoly.One;
        foreach (var c in _c) lcm = RationalFunctionTools.Lcm(lcm, c.Den);
        var a = _c.Select(c => c.IsZero ? RPoly.Zero : AmpPoly.ExactDivide(c.Num.Mul(lcm), c.Den)).ToArray();
        var gcd = RPoly.Zero;
        foreach (var p in a)
            if (!p.IsZero) gcd = gcd.IsZero ? p : RPoly.Gcd(gcd, p);
        gcd = gcd.Monic();
        if (gcd.Degree > 0) a = a.Select(p => p.IsZero ? p : AmpPoly.ExactDivide(p, gcd)).ToArray();
        // Make the leading coefficient's own content canonical: scale so the leading coefficient is monic.
        var scale = Rational.One / a[^1].Lead;
        a = a.Select(p => p.Scale(scale)).ToArray();
        return (a, gcd);
    }

    /// <summary>
    /// The equation satisfied by Y(t) = y(φ(t)). Derivatives transform through D = (1/φ′)·d/dt, computed exactly.
    /// </summary>
    internal LinearOde Compose(RFunc phi)
    {
        var dphi = phi.Derivative();
        if (dphi.IsZero) throw new ArgumentException("The substitution must be non-constant.", nameof(phi));
        var inverse = RFunc.One / dphi;
        var power = new List<RFunc> { RFunc.One }; // D^0 as an operator in d/dt
        var result = Enumerable.Repeat(RFunc.Zero, Order + 1).ToArray();
        for (var j = 0; j <= Order; j++)
        {
            var coefficient = _c[j].Compose(phi);
            if (!coefficient.IsZero)
                for (var k = 0; k < power.Count; k++) result[k] = result[k] + coefficient * power[k];
            if (j == Order) break;
            var next = Enumerable.Repeat(RFunc.Zero, power.Count + 1).ToList();
            for (var k = 0; k < power.Count; k++)
            {
                next[k] = next[k] + inverse * power[k].Derivative();
                next[k + 1] = next[k + 1] + inverse * power[k];
            }
            power = next;
        }
        return new LinearOde(result);
    }

    /// <summary>The equation in u = x − x0 (the point x0 moves to the origin).</summary>
    internal LinearOde ShiftTo(Rational x0) =>
        x0 == Rational.Zero ? this : Compose(RFunc.FromPoly(new RPoly([x0, Rational.One])));

    /// <summary>The equation satisfied by Y(t) = y(1/t); the point t = 0 of the result is the point at infinity of the original.</summary>
    internal LinearOde AtInfinity() => Compose(new RFunc(RPoly.One, RPoly.X));

    internal bool SameEquationAs(LinearOde other)
    {
        if (Order != other.Order) return false;
        var a = Normalized();
        var b = other.Normalized();
        for (var j = 0; j <= Order; j++)
            if (!a[j].SameAs(b[j])) return false;
        return true;
    }
}
