using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Transforms;

/// <summary>
/// The one-sided Laplace transform of sums of c t^n exp(a t) sin(w t + p) and c t^n exp(a t) cos(w t + p) where c, a, w and p are free of t and s
/// (names such as a, k, omega). The parameters are taken to be real, so each exponential gives the condition s &gt; a. The result is checked against
/// the numerical transform integral at sample parameter values, so a wrong closed form is never returned.
/// </summary>
internal static class SymbolicLaplace
{
    private enum Kind { None, Sin, Cos }

    private sealed record Term(ExpressionNode Coefficient, Rational Power, ExpressionNode Exponent, Kind Kind, ExpressionNode Frequency);

    private static readonly ExpressionNode Zero = Ex.Int(0);

    internal static bool TryTransform(ExpressionNode function, string t, string s, out ExpressionNode transform, out List<ExpressionNode> abscissas)
    {
        transform = Zero;
        abscissas = [];
        if (Ex.Mentions(function, s)) return false;
        var terms = Decompose(function, t);
        if (terms is null) return false;
        var seen = new HashSet<string>();
        ExpressionNode? total = null;
        var minusOne = new Rational(-1, 1);
        foreach (var term in terms)
        {
            if (Ex.IsZero(term.Coefficient)) continue;
            // t^-1 terms are integrated from s to infinity below; any more singular power has no transform.
            var minusTwo = new Rational(-2, 1);
            if (term.Power == minusOne || term.Power == minusTwo) continue;
            if (term.Power < minusOne) return false;
            var piece = Transform(term, s);
            total = total is null ? piece : Ex.Add(total, piece);
            if (seen.Add(term.Exponent.CanonicalForm)) abscissas.Add(term.Exponent);
        }
        // L{f(t)/t}(s) = int_s^inf L{f}: the 1/t part of the terms, which must have no net constant at infinity (checked numerically by the caller).
        foreach (var term in terms)
        {
            if (Ex.IsZero(term.Coefficient) || term.Power != minusOne) continue;
            var u = Ex.IsZero(term.Exponent) ? Ex.Sym(s) : Ex.Sub(Ex.Sym(s), term.Exponent);
            ExpressionNode piece = term.Kind switch
            {
                Kind.None => Ex.Neg(Ex.Mul(term.Coefficient, Ex.Fn("ln", u))),
                Kind.Cos => Ex.Neg(Ex.Mul(Ex.Mul(Ex.Rat(new Rational(1, 2)), term.Coefficient), Ex.Fn("ln", Ex.Add(Ex.Pow(u, 2), Ex.Pow(term.Frequency, 2))))),
                _ => Ex.Mul(term.Coefficient, Ex.Fn("atan", Ex.Div(term.Frequency, u)))
            };
            total = total is null ? piece : Ex.Add(total, piece);
            if (seen.Add(term.Exponent.CanonicalForm)) abscissas.Add(term.Exponent);
        }
        // L{f/t^2}(s) = int_s^inf L{f/t}: the finite part of the second antiderivative, whose growing parts cancel when f = O(t^2) at 0.
        foreach (var term in terms)
        {
            if (Ex.IsZero(term.Coefficient) || term.Power != new Rational(-2, 1)) continue;
            var u = Ex.IsZero(term.Exponent) ? Ex.Sym(s) : Ex.Sub(Ex.Sym(s), term.Exponent);
            var c = term.Coefficient;
            var w = term.Frequency;
            ExpressionNode piece;
            if (term.Kind == Kind.None)
                piece = Ex.Mul(c, Ex.Sub(Ex.Mul(u, Ex.Fn("ln", u)), u));
            else
            {
                var radius = Ex.Add(Ex.Pow(u, 2), Ex.Pow(w, 2));
                piece = term.Kind == Kind.Cos
                    ? Ex.Sub(Ex.Sub(Ex.Mul(Ex.Mul(Ex.Rat(new Rational(1, 2)), c), Ex.Mul(u, Ex.Fn("ln", radius))), Ex.Mul(c, u)), Ex.Mul(Ex.Mul(c, w), Ex.Fn("atan", Ex.Div(w, u))))
                    : Ex.Sub(Ex.Mul(c, w), Ex.Mul(c, Ex.Add(Ex.Mul(u, Ex.Fn("atan", Ex.Div(w, u))), Ex.Mul(Ex.Mul(Ex.Rat(new Rational(1, 2)), w), Ex.Fn("ln", radius)))));
            }
            total = total is null ? piece : Ex.Add(total, piece);
            if (seen.Add(term.Exponent.CanonicalForm)) abscissas.Add(term.Exponent);
        }
        transform = total ?? Zero;
        return true;
    }

    /// <summary>Compares the closed form to the numerical transform integral at fixed sample values of the free parameters. Null when the check cannot run.</summary>
    internal static bool? Verify(ExpressionNode function, ExpressionNode transform, string t, string s, List<ExpressionNode> abscissas)
    {
        var parameters = Ex.FreeSymbols(function).Concat(Ex.FreeSymbols(transform)).Concat(abscissas.SelectMany(Ex.FreeSymbols))
            .Where(n => n != t && n != s && n != "e" && n != "pi" && n != "i").Distinct().OrderBy(n => n, StringComparer.Ordinal).ToList();
        double[] samples = [0.37, 0.61, 0.83, 0.29, 0.53, 0.71, 0.43, 0.97];
        if (parameters.Count > samples.Length) return null;
        var substitution = new Dictionary<string, ExpressionNode>();
        for (var i = 0; i < parameters.Count; i++) substitution[parameters[i]] = Ex.Rat(new Rational((long)Math.Round(samples[i] * 100), 100));
        var f = Symbolics.SymbolicEngine.Substitute(function, substitution);
        var g = Symbolics.SymbolicEngine.Substitute(transform, substitution);
        var abscissa = double.NegativeInfinity;
        foreach (var a in abscissas)
        {
            if (!DoubleFunction.TryCompile(Symbolics.SymbolicEngine.Substitute(a, substitution), "\u0001", out var af, out _)) return null;
            abscissa = Math.Max(abscissa, af(0));
        }
        if (double.IsNegativeInfinity(abscissa)) abscissa = 0;
        if (!DoubleFunction.TryCompile(f, t, out var time, out _) || !DoubleFunction.TryCompile(g, s, out var freq, out _)) return null;
        var sample = Math.Max(abscissa, 0) + 2.0;
        // t = x^k, with k the least common denominator of the powers of t, turns the transform integral into int k x^(k-1) f(x^k) e^(-s x^k) dx,
        // whose integrand is smooth even for t^p with -1 < p and for a removable 1/t.
        var order = RootOrder(Decompose(function, t)?.Select(x => x.Power) ?? []);
        if (order > 24) return null;
        var end = Math.Pow(30.0, 1.0 / order);
        const int intervals = 60_000;
        var h = end / intervals;
        try
        {
            double Integrand(double x0)
            {
                var x = Math.Max(x0, 1e-7);
                var time0 = Math.Pow(x, order);
                return order * Math.Pow(x, order - 1) * time(time0) * Math.Exp(-sample * time0);
            }
            var sum = Integrand(0) + Integrand(end);
            for (var i = 1; i < intervals; i++) sum += Integrand(i * h) * (i % 2 == 1 ? 4 : 2);
            sum *= h / 3;
            var expected = freq(sample);
            if (!double.IsFinite(sum) || !double.IsFinite(expected)) return null;
            return Math.Abs(sum - expected) <= 1e-6 * Math.Max(1, Math.Abs(expected));
        }
        catch (Exception) { return null; }
    }

    // ---- decomposition -------------------------------------------------------------------------------------------------------------

    /// <summary>The least common denominator of the given rational powers, so that t = x^order makes every power of t integral.</summary>
    internal static int RootOrder(IEnumerable<Rational> powers)
    {
        System.Numerics.BigInteger order = 1;
        foreach (var p in powers)
        {
            order = order / System.Numerics.BigInteger.GreatestCommonDivisor(order, p.Denominator) * p.Denominator;
            if (order > 1000) return 1000;
        }
        return (int)order;
    }

    private static bool Free(ExpressionNode node, string t) => !Ex.Mentions(node, t);

    /// <summary>node = slope * t + intercept with slope and intercept free of t.</summary>
    private static bool TryLinear(ExpressionNode node, string t, out ExpressionNode slope, out ExpressionNode intercept)
    {
        slope = Zero; intercept = node;
        if (Free(node, t)) return true;
        switch (node)
        {
            case SymbolExpression { Name: var name } when name == t:
                slope = Ex.Int(1); intercept = Zero; return true;
            case UnaryExpression { Operator: "-", Operand: var operand } when TryLinear(operand, t, out var s0, out var i0):
                slope = Ex.Neg(s0); intercept = Ex.Neg(i0); return true;
            case UnaryExpression { Operator: "+", Operand: var operand } when TryLinear(operand, t, out var s1, out var i1):
                slope = s1; intercept = i1; return true;
            case BinaryExpression { Operator: "+" or "-" } sum when TryLinear(sum.Left, t, out var ls, out var li) && TryLinear(sum.Right, t, out var rs, out var ri):
                slope = sum.Operator == "+" ? Ex.Add(ls, rs) : Ex.Sub(ls, rs);
                intercept = sum.Operator == "+" ? Ex.Add(li, ri) : Ex.Sub(li, ri); return true;
            case BinaryExpression { Operator: "*" } product when Free(product.Left, t) && TryLinear(product.Right, t, out var s2, out var i2):
                slope = Ex.Mul(product.Left, s2); intercept = Ex.Mul(product.Left, i2); return true;
            case BinaryExpression { Operator: "*" } product when Free(product.Right, t) && TryLinear(product.Left, t, out var s3, out var i3):
                slope = Ex.Mul(product.Right, s3); intercept = Ex.Mul(product.Right, i3); return true;
            case BinaryExpression { Operator: "/" } quotient when Free(quotient.Right, t) && !Ex.IsZero(quotient.Right) && TryLinear(quotient.Left, t, out var s4, out var i4):
                slope = Ex.Div(s4, quotient.Right); intercept = Ex.Div(i4, quotient.Right); return true;
            default:
                return false;
        }
    }

    /// <summary>node = t^q for a rational q (t itself is q = 1).</summary>
    private static bool TryPowerOfT(ExpressionNode node, string t, out Rational power)
    {
        power = Rational.Zero;
        switch (node)
        {
            case SymbolExpression { Name: var name } when name == t: power = Rational.One; return true;
            case BinaryExpression { Operator: "^", Left: SymbolExpression { Name: var b }, Right: var e } when b == t && Free(e, t) && Ex.TryRational(e, out var q): power = q; return true;
            case FunctionExpression { Name: "sqrt", Arguments.Length: 1 } root when TryPowerOfT(root.Arguments[0], t, out var inner): power = inner / new Rational(2, 1); return true;
            default: return false;
        }
    }

    private static Term Plain(ExpressionNode coefficient) => new(coefficient, Rational.Zero, Zero, Kind.None, Zero);

    private static List<Term>? Decompose(ExpressionNode node, string t)
    {
        if (Free(node, t)) return Ex.IsZero(node) ? [] : [Plain(node)];
        switch (node)
        {
            case UnaryExpression { Operator: "-", Operand: var operand }:
                return Decompose(operand, t) is { } inner ? inner.Select(x => x with { Coefficient = Ex.Neg(x.Coefficient) }).ToList() : null;
            case UnaryExpression { Operator: "+", Operand: var operand }:
                return Decompose(operand, t);
            case BinaryExpression { Operator: "+" or "-" } sum:
                var l = Decompose(sum.Left, t);
                var r = Decompose(sum.Right, t);
                if (l is null || r is null) return null;
                if (sum.Operator == "-") r = r.Select(x => x with { Coefficient = Ex.Neg(x.Coefficient) }).ToList();
                return [.. l, .. r];
            case BinaryExpression { Operator: "*" } product:
                var a = Decompose(product.Left, t);
                var b = Decompose(product.Right, t);
                return a is null || b is null ? null : Multiply(a, b);
            case BinaryExpression { Operator: "/" } byPower when !Free(byPower.Right, t) && TryPowerOfT(byPower.Right, t, out var divisor):
                return Decompose(byPower.Left, t) is { } shifted ? shifted.Select(x => x with { Power = x.Power - divisor }).ToList() : null;
            case FunctionExpression { Name: "sqrt", Arguments.Length: 1 } root when TryPowerOfT(root.Arguments[0], t, out var rootPower):
                return [new(Ex.Int(1), rootPower / new Rational(2, 1), Zero, Kind.None, Zero)];
            case BinaryExpression { Operator: "^", Left: SymbolExpression { Name: var powerBase }, Right: var realExponent } when powerBase == t && Free(realExponent, t) && Ex.TryRational(realExponent, out var q):
                return [new(Ex.Int(1), q, Zero, Kind.None, Zero)];
            case BinaryExpression { Operator: "/" } quotient when Free(quotient.Right, t) && !Ex.IsZero(quotient.Right):
                return Decompose(quotient.Left, t) is { } numerator ? numerator.Select(x => x with { Coefficient = Ex.Div(x.Coefficient, quotient.Right) }).ToList() : null;
            case BinaryExpression { Operator: "^", Left: NamedConstantExpression { Name: "e" } } exponential when TryLinear(exponential.Right, t, out var es, out var ei):
                return Exponential(es, ei);
            case FunctionExpression { Name: "exp", Arguments.Length: 1 } exp when TryLinear(exp.Arguments[0], t, out var xs, out var xi):
                return Exponential(xs, xi);
            case BinaryExpression { Operator: "^" } power when Ex.TryRational(power.Right, out var k) && k.Denominator.IsOne && k.Numerator >= 0 && k.Numerator <= 8 && Ex.Mentions(power.Left, t):
                var baseTerms = Decompose(power.Left, t);
                if (baseTerms is null) return null;
                var acc = new List<Term> { Plain(Ex.Int(1)) };
                for (var i = 0; i < (int)k.Numerator; i++) { acc = Multiply(acc, baseTerms); if (acc is null) return null; }
                return acc;
            case FunctionExpression { Name: "sin" or "cos", Arguments.Length: 1 } trig when TryLinear(trig.Arguments[0], t, out var ts, out var ti) && !Ex.IsZero(ts):
                var phase = ti;
                if (Ex.IsZero(phase))
                    return [new(Ex.Int(1), Rational.Zero, Zero, trig.Name == "sin" ? Kind.Sin : Kind.Cos, ts)];
                // sin(w t + p) = cos p sin w t + sin p cos w t;  cos(w t + p) = cos p cos w t - sin p sin w t
                var cosP = Ex.Fn("cos", phase);
                var sinP = Ex.Fn("sin", phase);
                return trig.Name == "sin"
                    ? [new(cosP, Rational.Zero, Zero, Kind.Sin, ts), new(sinP, Rational.Zero, Zero, Kind.Cos, ts)]
                    : [new(cosP, Rational.Zero, Zero, Kind.Cos, ts), new(Ex.Neg(sinP), Rational.Zero, Zero, Kind.Sin, ts)];
            case FunctionExpression { Name: "sinh" or "cosh", Arguments.Length: 1 } hyperbolic when TryLinear(hyperbolic.Arguments[0], t, out var hs, out var hi) && !Ex.IsZero(hs):
                var up = Exponential(hs, hi);
                var down = Exponential(Ex.Neg(hs), Ex.Neg(hi));
                var half = Ex.Rat(new Rational(1, 2));
                var sign = hyperbolic.Name == "sinh" ? Ex.Rat(new Rational(-1, 2)) : half;
                return [.. up.Select(x => x with { Coefficient = Ex.Mul(half, x.Coefficient) }), .. down.Select(x => x with { Coefficient = Ex.Mul(sign, x.Coefficient) })];
            case SymbolExpression { Name: var name } when name == t:
                return [new(Ex.Int(1), Rational.One, Zero, Kind.None, Zero)];
            default:
                return null;
        }
    }

    private static List<Term> Exponential(ExpressionNode slope, ExpressionNode intercept)
    {
        var coefficient = Ex.IsZero(intercept) ? Ex.Int(1) : Ex.Fn("exp", intercept);
        return [new(coefficient, Rational.Zero, slope, Kind.None, Zero)];
    }

    private static List<Term>? Multiply(List<Term> left, List<Term> right)
    {
        var result = new List<Term>();
        foreach (var x in left)
            foreach (var y in right)
            {
                var coefficient = Ex.Mul(x.Coefficient, y.Coefficient);
                var power = x.Power + y.Power;
                if (power > new Rational(40, 1)) return null;
                var exponent = Ex.IsZero(x.Exponent) ? y.Exponent : Ex.IsZero(y.Exponent) ? x.Exponent : Ex.Add(x.Exponent, y.Exponent);
                if (x.Kind != Kind.None && y.Kind != Kind.None)
                {
                    var half = Ex.Rat(new Rational(1, 2));
                    var difference = Ex.Sub(x.Frequency, y.Frequency);
                    var total = Ex.Add(x.Frequency, y.Frequency);
                    var sameFrequency = x.Frequency.CanonicalForm == y.Frequency.CanonicalForm;
                    void Add(Kind kind, ExpressionNode frequency, ExpressionNode factor, bool zero)
                    {
                        var c = Ex.Mul(coefficient, factor);
                        if (zero) { if (kind == Kind.Cos) result.Add(new(c, power, exponent, Kind.None, Zero)); return; }
                        result.Add(new(c, power, exponent, kind, frequency));
                    }
                    if (x.Kind == Kind.Sin && y.Kind == Kind.Sin) { Add(Kind.Cos, difference, half, sameFrequency); Add(Kind.Cos, total, Ex.Neg(half), false); }
                    else if (x.Kind == Kind.Cos && y.Kind == Kind.Cos) { Add(Kind.Cos, difference, half, sameFrequency); Add(Kind.Cos, total, half, false); }
                    else
                    {
                        var (sinFrequency, cosFrequency) = x.Kind == Kind.Sin ? (x.Frequency, y.Frequency) : (y.Frequency, x.Frequency);
                        var same = sinFrequency.CanonicalForm == cosFrequency.CanonicalForm;
                        Add(Kind.Sin, Ex.Add(sinFrequency, cosFrequency), half, false);
                        Add(Kind.Sin, Ex.Sub(sinFrequency, cosFrequency), half, same);
                    }
                    continue;
                }
                var trigTerm = x.Kind != Kind.None ? x : y;
                result.Add(new(coefficient, power, exponent, trigTerm.Kind, trigTerm.Frequency));
            }
        return result;
    }

    // ---- transform -----------------------------------------------------------------------------------------------------------------

    private static ExpressionNode Transform(Term term, string s)
    {
        var u = Ex.IsZero(term.Exponent) ? Ex.Sym(s) : Ex.Sub(Ex.Sym(s), term.Exponent);
        if (!term.Power.Denominator.IsOne) return NonIntegerPower(term, u);
        var power = (int)term.Power.Numerator;
        long factorial = 1;
        for (var i = 2; i <= power; i++) factorial *= i;
        var scale = factorial == 1 ? term.Coefficient : Ex.Mul(term.Coefficient, Ex.Int(factorial));
        if (term.Kind == Kind.None) return Ex.Div(scale, Ex.Pow(u, power + 1));
        // (u + i w)^(n+1) = re + i im; the sine transform takes im and the cosine transform re, over (u^2 + w^2)^(n+1).
        ExpressionNode re = Ex.Int(1), im = Zero;
        for (var i = 0; i < power + 1; i++)
            (re, im) = (Ex.Sub(Ex.Mul(re, u), Ex.Mul(im, term.Frequency)), Ex.Add(Ex.Mul(re, term.Frequency), Ex.Mul(im, u)));
        var numerator = term.Kind == Kind.Sin ? im : re;
        var denominator = Ex.Pow(Ex.Add(Ex.Pow(u, 2), Ex.Pow(term.Frequency, 2)), power + 1);
        return Ex.Div(Ex.Mul(scale, numerator), denominator);
    }

    /// <summary>Gamma(q) for a rational q &gt; 0: exact for integers and half-integers, otherwise the gamma function of the rational.</summary>
    internal static ExpressionNode GammaOf(Rational q)
    {
        if (q.Denominator.IsOne)
        {
            System.Numerics.BigInteger f = 1;
            for (var i = 2; i < (int)q.Numerator; i++) f *= i;
            return Ex.Rat(new Rational(f, 1));
        }
        if (q.Denominator == 2)
        {
            // Gamma(m + 1/2) = (2m)! / (4^m m!) sqrt(pi)
            var m = (int)((q.Numerator - 1) / 2);
            System.Numerics.BigInteger top = 1, bottom = 1;
            for (var i = 2; i <= 2 * m; i++) top *= i;
            for (var i = 2; i <= m; i++) bottom *= i;
            bottom *= System.Numerics.BigInteger.Pow(4, m);
            return Ex.Mul(Ex.Rat(new Rational(top, bottom)), Ex.Fn("sqrt", Ex.Pi));
        }
        return Ex.Fn("gamma", Ex.Rat(q));
    }

    /// <summary>
    /// L{t^p e^(a t)} = Gamma(p+1) / u^(p+1) and, with u = s - a, L{t^p e^(a t) sin(w t)} = Gamma(p+1) sin((p+1) atan(w/u)) / (u^2 + w^2)^((p+1)/2), the cosine with cos,
    /// all for a non-integer p &gt; -1 and u &gt; 0.
    /// </summary>
    private static ExpressionNode NonIntegerPower(Term term, ExpressionNode u)
    {
        var q = term.Power + Rational.One;
        var gamma = Ex.Mul(term.Coefficient, GammaOf(q));
        if (term.Kind == Kind.None) return Ex.Div(gamma, new BinaryExpression("^", u, Ex.Rat(q)));
        var angle = Ex.Mul(Ex.Rat(q), Ex.Fn("atan", Ex.Div(term.Frequency, u)));
        var radius = new BinaryExpression("^", Ex.Add(Ex.Pow(u, 2), Ex.Pow(term.Frequency, 2)), Ex.Rat(q / new Rational(2, 1)));
        return Ex.Div(Ex.Mul(gamma, Ex.Fn(term.Kind == Kind.Sin ? "sin" : "cos", angle)), radius);
    }
}
