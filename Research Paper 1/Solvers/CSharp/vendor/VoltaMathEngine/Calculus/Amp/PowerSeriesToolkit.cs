using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus.Amp;

/// <summary>
/// Exact truncated power series over the rationals (coefficient index = power). Every routine is exact; truncation length is explicit and results
/// carry only as many coefficients as the inputs justify.
/// </summary>
internal static class PowerSeriesToolkit
{
    private static Rational Zero => Rational.Zero;

    internal static Rational[] Multiply(Rational[] a, Rational[] b, int length)
    {
        var r = new Rational[length];
        for (var i = 0; i < length; i++) r[i] = Zero;
        for (var i = 0; i < a.Length && i < length; i++)
            for (var j = 0; j < b.Length && i + j < length; j++)
                r[i + j] += a[i] * b[j];
        return r;
    }

    /// <summary>1/a where a[0] != 0.</summary>
    internal static Rational[]? Reciprocal(Rational[] a, int length)
    {
        if (a.Length == 0 || a[0] == Zero) return null;
        var r = new Rational[length];
        r[0] = Rational.One / a[0];
        for (var n = 1; n < length; n++)
        {
            var s = Zero;
            for (var k = 1; k <= n && k < a.Length; k++) s += a[k] * r[n - k];
            r[n] = -s / a[0];
        }
        return r;
    }

    /// <summary>(1 + ε)^q for ε with ε(0) = 0 and rational q, via the binomial series.</summary>
    internal static Rational[] BinomialPower(Rational[] eps, Rational q, int length)
    {
        var result = new Rational[length];
        for (var i = 0; i < length; i++) result[i] = Zero;
        var power = new Rational[length];
        for (var i = 0; i < length; i++) power[i] = Zero;
        power[0] = Rational.One;
        var coefficient = Rational.One;
        for (var k = 0; k < length; k++)
        {
            for (var i = 0; i < length; i++) result[i] += coefficient * power[i];
            coefficient = coefficient * (q - new Rational(k, 1)) / new Rational(k + 1, 1);
            power = Multiply(power, eps, length);
        }
        return result;
    }

    /// <summary>exp(ε) for ε(0) = 0.</summary>
    internal static Rational[] Exp(Rational[] eps, int length)
    {
        var result = new Rational[length];
        for (var i = 0; i < length; i++) result[i] = Zero;
        var power = new Rational[length];
        for (var i = 0; i < length; i++) power[i] = Zero;
        power[0] = Rational.One;
        var factorial = Rational.One;
        for (var k = 0; k < length; k++)
        {
            for (var i = 0; i < length; i++) result[i] += power[i] / factorial;
            factorial *= new Rational(k + 1, 1);
            power = Multiply(power, eps, length);
        }
        return result;
    }

    /// <summary>log(1 + ε) for ε(0) = 0.</summary>
    internal static Rational[] Log1p(Rational[] eps, int length)
    {
        var result = new Rational[length];
        for (var i = 0; i < length; i++) result[i] = Zero;
        var power = new Rational[length];
        for (var i = 0; i < length; i++) power[i] = Zero;
        power[0] = Rational.One;
        for (var k = 1; k < length; k++)
        {
            power = Multiply(power, eps, length);
            var sign = k % 2 == 1 ? Rational.One : -Rational.One;
            for (var i = 0; i < length; i++) result[i] += sign * power[i] / new Rational(k, 1);
        }
        return result;
    }

    /// <summary>f(g(u)) with g(0) = 0.</summary>
    internal static Rational[] Compose(Rational[] f, Rational[] g, int length)
    {
        var result = new Rational[length];
        for (var i = 0; i < length; i++) result[i] = Zero;
        var power = new Rational[length];
        for (var i = 0; i < length; i++) power[i] = Zero;
        power[0] = Rational.One;
        for (var k = 0; k < f.Length && k < length; k++)
        {
            for (var i = 0; i < length; i++) result[i] += f[k] * power[i];
            power = Multiply(power, g, length);
        }
        return result;
    }

    /// <summary>
    /// Series reversion: given y = a1 x + a2 x^2 + ... with a1 != 0 (a[0] must be 0), returns x = b1 y + b2 y^2 + ... . Exact; found by
    /// solving composition coefficient by coefficient.
    /// </summary>
    internal static Rational[]? Reversion(Rational[] a, int length)
    {
        if (a.Length < 2 || a[0] != Zero || a[1] == Zero) return null;
        var b = new Rational[length];
        for (var i = 0; i < length; i++) b[i] = Zero;
        if (length > 1) b[1] = Rational.One / a[1];
        for (var n = 2; n < length; n++)
        {
            // coefficient of y^n in a(b(y)) must vanish for n >= 2; b[n] enters through a1*b[n].
            var composed = Compose(a, b, n + 1);
            b[n] = -composed[n] / a[1];
        }
        return b;
    }
}
