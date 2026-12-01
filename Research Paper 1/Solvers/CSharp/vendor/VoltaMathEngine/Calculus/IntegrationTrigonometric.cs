using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus;

/// <summary>A finite Fourier sum: a constant plus cos(f*theta) and sin(f*theta) terms at positive rational frequencies. Products are expanded by the product-to-sum identities.</summary>
internal sealed class TrigPoly
{
    internal Dictionary<Rational, Rational> Cos { get; } = [];
    internal Dictionary<Rational, Rational> Sin { get; } = [];

    internal static TrigPoly Constant(Rational value)
    {
        var poly = new TrigPoly();
        poly.AddCos(Rational.Zero, value);
        return poly;
    }

    internal static TrigPoly Basis(bool sine, Rational frequency)
    {
        var poly = new TrigPoly();
        if (sine) poly.AddSin(frequency, Rational.One);
        else poly.AddCos(frequency, Rational.One);
        return poly;
    }

    internal void AddCos(Rational frequency, Rational coefficient)
    {
        if (frequency < Rational.Zero) frequency = -frequency;
        Cos[frequency] = Cos.GetValueOrDefault(frequency, Rational.Zero) + coefficient;
        if (Cos[frequency] == Rational.Zero) Cos.Remove(frequency);
    }

    internal void AddSin(Rational frequency, Rational coefficient)
    {
        if (frequency == Rational.Zero) return;
        if (frequency < Rational.Zero) { frequency = -frequency; coefficient = -coefficient; }
        Sin[frequency] = Sin.GetValueOrDefault(frequency, Rational.Zero) + coefficient;
        if (Sin[frequency] == Rational.Zero) Sin.Remove(frequency);
    }

    internal int TermCount => Cos.Count + Sin.Count;

    internal TrigPoly Multiply(TrigPoly other)
    {
        var half = new Rational(1, 2);
        var result = new TrigPoly();
        foreach (var (f1, c1) in Cos)
        {
            foreach (var (f2, c2) in other.Cos)
            {
                result.AddCos(f1 - f2, half * c1 * c2);
                result.AddCos(f1 + f2, half * c1 * c2);
            }
            foreach (var (f2, s2) in other.Sin)
            {
                result.AddSin(f2 + f1, half * c1 * s2);
                result.AddSin(f2 - f1, half * c1 * s2);
            }
        }
        foreach (var (f1, s1) in Sin)
        {
            foreach (var (f2, c2) in other.Cos)
            {
                result.AddSin(f1 + f2, half * s1 * c2);
                result.AddSin(f1 - f2, half * s1 * c2);
            }
            foreach (var (f2, s2) in other.Sin)
            {
                result.AddCos(f1 - f2, half * s1 * s2);
                result.AddCos(f1 + f2, -half * s1 * s2);
            }
        }
        return result;
    }

    internal TrigPoly Power(int exponent)
    {
        var result = Constant(Rational.One);
        for (var i = 0; i < exponent; i++)
        {
            result = result.Multiply(this);
            if (result.TermCount > 400) throw new InvalidOperationException("The trigonometric expansion grew beyond its bound.");
        }
        return result;
    }

    internal static ExpressionNode Angle(Rational frequency, ExpressionNode theta) => frequency == Rational.One ? theta : Ex.Mul(Ex.Rat(frequency), theta);

    /// <summary>The terms of the sum as expressions in theta, in a fixed order.</summary>
    internal IEnumerable<ExpressionNode> Terms(ExpressionNode theta)
    {
        foreach (var (f, c) in Cos.OrderBy(p => p.Key))
            yield return f == Rational.Zero ? Ex.Rat(c) : Ex.Mul(Ex.Rat(c), Ex.Fn("cos", Angle(f, theta)));
        foreach (var (f, s) in Sin.OrderBy(p => p.Key))
            yield return Ex.Mul(Ex.Rat(s), Ex.Fn("sin", Angle(f, theta)));
    }

    /// <summary>The antiderivative with respect to theta.</summary>
    internal ExpressionNode Integrate(ExpressionNode theta)
    {
        ExpressionNode? sum = null;
        void Append(ExpressionNode term) => sum = sum is null ? term : term is UnaryExpression { Operator: "-", Operand: var inner } ? Ex.Sub(sum, inner) : Ex.Add(sum, term);
        foreach (var (f, c) in Cos.OrderBy(p => p.Key))
            Append(f == Rational.Zero ? Ex.Mul(Ex.Rat(c), theta) : Ex.Mul(Ex.Rat(c / f), Ex.Fn("sin", Angle(f, theta))));
        foreach (var (f, s) in Sin.OrderBy(p => p.Key))
            Append(Ex.Mul(Ex.Rat(-s / f), Ex.Fn("cos", Angle(f, theta))));
        return sum ?? Ex.Int(0);
    }
}

internal sealed partial class IntegrationEngine
{
    private static readonly HashSet<string> TrigNames = ["sin", "cos", "tan", "cot", "sec", "csc"];

    internal string FreshVariable(ExpressionNode expression)
    {
        var used = expression.TraversePreOrder().OfType<SymbolExpression>().Select(s => s.Name).ToHashSet(StringComparer.Ordinal);
        used.Add(_x);
        foreach (var name in new[] { "t", "u", "v", "w", "s", "z", "p", "q" })
            if (!used.Contains(name)) return name;
        for (var i = 1; ; i++)
            if (!used.Contains("t" + i)) return "t" + i;
    }

    private ExpressionNode? Trigonometric(FactorForm form)
    {
        if (!form.HasUnitConstant) return null;
        var trig = new List<(string Name, ExpressionNode Argument, int Exponent)>();
        foreach (var (b, e) in form.Factors)
        {
            if (!e.Denominator.IsOne || b is not FunctionExpression { Arguments.Length: 1 } function || !TrigNames.Contains(function.Name)) return null;
            trig.Add((function.Name, function.Arguments[0], (int)e.Numerator));
        }
        if (trig.Count == 0) return null;
        var arguments = trig.Select(t => t.Argument.CanonicalForm).Distinct(StringComparer.Ordinal).ToList();
        return arguments.Count == 1 ? TrigSingleArgument(form, trig) : TrigMixedFrequencies(form, trig);
    }

    private ExpressionNode? TrigMixedFrequencies(FactorForm form, List<(string Name, ExpressionNode Argument, int Exponent)> trig)
    {
        var poly = TrigPoly.Constant(Rational.One);
        foreach (var (name, argument, exponent) in trig)
        {
            if (exponent < 0 || name is not ("sin" or "cos")) return null;
            if (!LinearArgument.TryGet(argument, _x, out var linear) || linear.SlopeValue is not { } slope || linear.OffsetValue != Rational.Zero) return null;
            poly = poly.Multiply(TrigPoly.Basis(name == "sin", slope).Power(exponent));
        }
        Step("trig-product-to-sum", "Products of sines and cosines of different multiples of " + _x + " are rewritten as sums by the product-to-sum identities, then integrated term by term.", form.ToExpression(), null);
        return poly.Integrate(Ex.Sym(_x));
    }

    private ExpressionNode? TrigSingleArgument(FactorForm form, List<(string Name, ExpressionNode Argument, int Exponent)> trig)
    {
        var u = trig[0].Argument;
        if (!LinearArgument.TryGet(u, _x, out var linear)) return null;
        int a = 0, b = 0;
        foreach (var (name, _, n) in trig)
            switch (name)
            {
                case "sin": a += n; break;
                case "cos": b += n; break;
                case "tan": a += n; b -= n; break;
                case "cot": a -= n; b += n; break;
                case "sec": b -= n; break;
                case "csc": a -= n; break;
            }
        if (Math.Abs(a) > 24 || Math.Abs(b) > 24) return null;
        if (b < 0) Need(Ex.Fn("cos", u), DomainRelation.NonZero, "A negative power of the cosine has poles where the cosine is zero");
        if (a < 0) Need(Ex.Fn("sin", u), DomainRelation.NonZero, "A negative power of the sine has poles where the sine is zero");

        ExpressionNode? result;
        if (a >= 0 && b >= 0 && a % 2 == 0 && b % 2 == 0)
        {
            var poly = TrigPoly.Basis(true, Rational.One).Power(a).Multiply(TrigPoly.Basis(false, Rational.One).Power(b));
            result = poly.Integrate(u);
            Step("trig-product-to-sum", "Even powers of sine and cosine are rewritten with the power-reduction identities, then integrated term by term.", form.ToExpression(), null);
        }
        else if (a % 2 != 0)
        {
            var t = FreshVariable(u);
            var m = (a - 1) / 2;
            var g = Ex.Mul(Ex.Pow(Ex.Sub(Ex.Int(1), Ex.Pow(Ex.Sym(t), 2)), m), Ex.Pow(Ex.Sym(t), b));
            var inner = SolveSubstituted(g, t, Ex.Fn("cos", u));
            if (inner is null) return null;
            result = Ex.Neg(inner);
            Step("trig-odd-power-substitution", "An odd power of the sine: split off one sine and write the rest in the cosine, then substitute c = cos(u).", form.ToExpression(), null);
        }
        else if (b % 2 != 0)
        {
            var t = FreshVariable(u);
            var m = (b - 1) / 2;
            var g = Ex.Mul(Ex.Pow(Ex.Sym(t), a), Ex.Pow(Ex.Sub(Ex.Int(1), Ex.Pow(Ex.Sym(t), 2)), m));
            result = SolveSubstituted(g, t, Ex.Fn("sin", u));
            if (result is null) return null;
            Step("trig-odd-power-substitution", "An odd power of the cosine: split off one cosine and write the rest in the sine, then substitute s = sin(u).", form.ToExpression(), null);
        }
        else
        {
            var t = FreshVariable(u);
            var exponent = -(a + b) / 2 - 1;
            var g = Ex.Mul(Ex.Pow(Ex.Sym(t), a), Ex.Pow(Ex.Add(Ex.Int(1), Ex.Pow(Ex.Sym(t), 2)), exponent));
            result = SolveSubstituted(g, t, Ex.Fn("tan", u));
            if (result is null) return null;
            Step("trig-tangent-substitution", "Even powers with a negative exponent: substitute t = tan(u), so sin^2 = t^2/(1+t^2), cos^2 = 1/(1+t^2) and du = dt/(1+t^2).", form.ToExpression(), null);
        }
        return DivideBySlope(result, linear);
    }

    /// <summary>Integrates g(t) in a fresh variable and writes the answer back in terms of the replacement for t.</summary>
    internal ExpressionNode? SolveSubstituted(ExpressionNode g, string t, ExpressionNode replacement)
    {
        var child = Child(t);
        var antiderivative = child.Solve(g);
        if (antiderivative is null) return null;
        Absorb(child, c => Ex.Substitute(c, t, replacement));
        // atan(tan(v)) equals v up to a constant on each interval between the poles of the tangent.
        return Replace(Ex.Substitute(antiderivative, t, replacement), static n => n is FunctionExpression { Name: "atan", Arguments: [FunctionExpression { Name: "tan", Arguments.Length: 1 } inner] } ? inner.Arguments[0] : null);
    }
}
