namespace VoltaMathEngine.Calculus.AutoDiff;

/// <summary>Stable status codes and provenance labels for automatic differentiation.</summary>
internal static class AdCodes
{
    internal const string UnsupportedPrimitive = "unsupported:ad-primitive";
    internal const string TaylorModelEnclosure = "unsupported:taylor-model-enclosure";
    internal const string ResourceLimited = "resource-limited";
    internal const string Forward = "ad.forward";
    internal const string Reverse = "ad.reverse";
    internal const string Taylor = "ad.taylor";
}

/// <summary>A refusal raised while tracing or sweeping. The message is shown to the user as the diagnostic.</summary>
internal sealed class AdException(string message) : Exception(message);

/// <summary>
/// One entry of the primitive table that forward, reverse and Taylor mode all read: the value, the first and second derivatives (the tangent rule, its
/// transpose for adjoints, and the extra term forward-over-reverse needs), the Taylor coefficient recurrence, and the non-differentiable set with the
/// convention used there. A primitive that is not in the table has no rule, and no finite difference is ever substituted.
/// </summary>
internal sealed record AdPrimitive(
    string Name,
    Func<double, double> Value,
    Func<double, double> First,
    Func<double, double> Second,
    Func<double[], double[]> Taylor,
    Func<double, string?> Kink);

internal static class AdPrimitives
{
    private static readonly Dictionary<string, string> Aliases = new(StringComparer.Ordinal)
    {
        ["arcsin"] = "asin", ["arccos"] = "acos", ["arctan"] = "atan", ["arsinh"] = "asinh", ["arcsinh"] = "asinh",
        ["arcosh"] = "acosh", ["arccosh"] = "acosh", ["artanh"] = "atanh", ["arctanh"] = "atanh", ["log"] = "ln", ["ceiling"] = "ceil",
    };

    private static readonly Dictionary<string, AdPrimitive> Table = Build().ToDictionary(static p => p.Name, StringComparer.Ordinal);

    internal static bool TryGet(string name, out AdPrimitive primitive)
    {
        var key = name.ToLowerInvariant();
        if (Aliases.TryGetValue(key, out var canonical)) key = canonical;
        return Table.TryGetValue(key, out primitive!);
    }

    internal static IEnumerable<string> Names => Table.Keys;

    private static string? Smooth(double _) => null;

    private static IEnumerable<AdPrimitive> Build()
    {
        yield return new("sin", Math.Sin, Math.Cos, static u => -Math.Sin(u), static u => Jet.SinCos(u).Sin, Smooth);
        yield return new("cos", Math.Cos, static u => -Math.Sin(u), static u => -Math.Cos(u), static u => Jet.SinCos(u).Cos, Smooth);
        yield return new("tan", Math.Tan, static u => 1 / (Math.Cos(u) * Math.Cos(u)), static u => 2 * Math.Tan(u) / (Math.Cos(u) * Math.Cos(u)),
            static u => { var (s, c) = Jet.SinCos(u); return Jet.Div(s, c); }, Smooth);
        yield return new("exp", Math.Exp, Math.Exp, Math.Exp, Jet.Exp, Smooth);
        yield return new("ln", static u => u > 0 ? Math.Log(u) : double.NaN, static u => 1 / u, static u => -1 / (u * u), Jet.Log, Smooth);
        yield return new("sqrt", static u => u >= 0 ? Math.Sqrt(u) : double.NaN, static u => 0.5 / Math.Sqrt(u), static u => -0.25 / (u * Math.Sqrt(u)), Jet.Sqrt, Smooth);
        yield return new("asin", static u => Math.Abs(u) <= 1 ? Math.Asin(u) : double.NaN, static u => 1 / Math.Sqrt(1 - u * u), static u => u / Math.Pow(1 - u * u, 1.5),
            static u => Jet.Integrate(Jet.Div(Jet.Derivative(u), Jet.Sqrt(Jet.AddConstant(Jet.Scale(Jet.Mul(u, u), -1), 1), "asin")), Math.Asin(u[0])), Smooth);
        yield return new("acos", static u => Math.Abs(u) <= 1 ? Math.Acos(u) : double.NaN, static u => -1 / Math.Sqrt(1 - u * u), static u => -u / Math.Pow(1 - u * u, 1.5),
            static u => Jet.Integrate(Jet.Scale(Jet.Div(Jet.Derivative(u), Jet.Sqrt(Jet.AddConstant(Jet.Scale(Jet.Mul(u, u), -1), 1), "acos")), -1), Math.Acos(u[0])), Smooth);
        yield return new("atan", Math.Atan, static u => 1 / (1 + u * u), static u => -2 * u / ((1 + u * u) * (1 + u * u)),
            static u => Jet.Integrate(Jet.Div(Jet.Derivative(u), Jet.AddConstant(Jet.Mul(u, u), 1)), Math.Atan(u[0])), Smooth);
        yield return new("sinh", Math.Sinh, Math.Cosh, Math.Sinh, static u => Jet.SinhCosh(u).Sinh, Smooth);
        yield return new("cosh", Math.Cosh, Math.Sinh, Math.Cosh, static u => Jet.SinhCosh(u).Cosh, Smooth);
        yield return new("tanh", Math.Tanh, static u => 1 / (Math.Cosh(u) * Math.Cosh(u)), static u => -2 * Math.Tanh(u) / (Math.Cosh(u) * Math.Cosh(u)),
            static u => { var (s, c) = Jet.SinhCosh(u); return Jet.Div(s, c); }, Smooth);
        yield return new("asinh", Math.Asinh, static u => 1 / Math.Sqrt(1 + u * u), static u => -u / Math.Pow(1 + u * u, 1.5),
            static u => Jet.Integrate(Jet.Div(Jet.Derivative(u), Jet.Sqrt(Jet.AddConstant(Jet.Mul(u, u), 1), "asinh")), Math.Asinh(u[0])), Smooth);
        yield return new("acosh", static u => u >= 1 ? Math.Acosh(u) : double.NaN, static u => 1 / Math.Sqrt(u * u - 1), static u => -u / Math.Pow(u * u - 1, 1.5),
            static u => Jet.Integrate(Jet.Div(Jet.Derivative(u), Jet.Sqrt(Jet.AddConstant(Jet.Mul(u, u), -1), "acosh")), Math.Acosh(u[0])), Smooth);
        yield return new("atanh", static u => Math.Abs(u) < 1 ? Math.Atanh(u) : double.NaN, static u => 1 / (1 - u * u), static u => 2 * u / ((1 - u * u) * (1 - u * u)),
            static u => Jet.Integrate(Jet.Div(Jet.Derivative(u), Jet.AddConstant(Jet.Scale(Jet.Mul(u, u), -1), 1)), Math.Atanh(u[0])), Smooth);
        yield return new("abs", Math.Abs, static u => Math.Sign(u), static _ => 0, static u => Jet.Scale(u, Math.Sign(u[0])),
            static u => u == 0 ? "|u| is not differentiable at u = 0; the derivative uses the subgradient 0, the one of least size" : null);
        yield return new("floor", Math.Floor, static _ => 0, static _ => 0, static u => Jet.Constant(Math.Floor(u[0]), u.Length),
            static u => u == Math.Floor(u) ? "floor jumps at an integer; the derivative uses 0, the derivative from the right" : null);
        yield return new("ceil", Math.Ceiling, static _ => 0, static _ => 0, static u => Jet.Constant(Math.Ceiling(u[0]), u.Length),
            static u => u == Math.Floor(u) ? "ceil jumps at an integer; the derivative uses 0, the derivative from the left" : null);
        yield return new("sign", static u => Math.Sign(u), static _ => 0, static _ => 0, static u => Jet.Constant(Math.Sign(u[0]), u.Length),
            static u => u == 0 ? "sign jumps at 0; the derivative uses 0, its value on either side" : null);
    }
}

/// <summary>
/// Truncated Taylor arithmetic. A jet c of length d + 1 holds the normalized coefficients c_k = f⁽ᵏ⁾/k! of t ↦ f(x + t v) through degree d; every
/// operation truncates above d. Products are Cauchy convolutions, so each operation costs O(d²).
/// </summary>
internal static class Jet
{
    internal static double[] Constant(double value, int length)
    {
        var c = new double[length];
        c[0] = value;
        return c;
    }

    internal static double[] Add(double[] a, double[] b) { var c = new double[a.Length]; for (var k = 0; k < c.Length; k++) c[k] = a[k] + b[k]; return c; }

    internal static double[] Sub(double[] a, double[] b) { var c = new double[a.Length]; for (var k = 0; k < c.Length; k++) c[k] = a[k] - b[k]; return c; }

    internal static double[] Scale(double[] a, double s) { var c = new double[a.Length]; for (var k = 0; k < c.Length; k++) c[k] = s * a[k]; return c; }

    internal static double[] AddConstant(double[] a, double s) { var c = (double[])a.Clone(); c[0] += s; return c; }

    internal static double[] Mul(double[] a, double[] b)
    {
        var c = new double[Math.Min(a.Length, b.Length)];
        for (var k = 0; k < c.Length; k++)
        {
            var sum = 0.0;
            for (var j = 0; j <= k; j++) sum += a[j] * b[k - j];
            c[k] = sum;
        }
        return c;
    }

    internal static double[] Div(double[] a, double[] b)
    {
        if (b[0] == 0) throw new AdException("The series of a quotient needs a nonzero denominator at the expansion point.");
        var q = new double[Math.Min(a.Length, b.Length)];
        for (var k = 0; k < q.Length; k++)
        {
            var sum = a[k];
            for (var j = 1; j <= k; j++) sum -= b[j] * q[k - j];
            q[k] = sum / b[0];
        }
        return q;
    }

    /// <summary>The jet of t ↦ d/dt u, one degree shorter: p_m = (m + 1) u_(m+1).</summary>
    internal static double[] Derivative(double[] u)
    {
        var p = new double[Math.Max(u.Length - 1, 0)];
        for (var m = 0; m < p.Length; m++) p[m] = (m + 1) * u[m + 1];
        return p;
    }

    /// <summary>The jet one degree longer whose derivative is q and whose value is c0: y_k = q_(k−1)/k.</summary>
    internal static double[] Integrate(double[] q, double c0)
    {
        var y = new double[q.Length + 1];
        y[0] = c0;
        for (var k = 1; k < y.Length; k++) y[k] = q[k - 1] / k;
        return y;
    }

    /// <summary>y = e^u by k y_k = Σ_(j=1..k) j u_j y_(k−j).</summary>
    internal static double[] Exp(double[] u)
    {
        var y = new double[u.Length];
        y[0] = Math.Exp(u[0]);
        for (var k = 1; k < y.Length; k++)
        {
            var sum = 0.0;
            for (var j = 1; j <= k; j++) sum += j * u[j] * y[k - j];
            y[k] = sum / k;
        }
        return y;
    }

    /// <summary>y = ln u by y′ = u′/u. The branch point u = 0 and the cut u &lt; 0 are refused.</summary>
    internal static double[] Log(double[] u)
    {
        if (!(u[0] > 0)) throw new AdException($"ln has a branch point at 0 and no real value below it, so its series at u = {u[0]} is refused.");
        return Integrate(Div(Derivative(u), u[..^1]), Math.Log(u[0]));
    }

    /// <summary>y = √u by 2 y₀ y_k = u_k − Σ_(j=1..k−1) y_j y_(k−j). The branch point u = 0 is refused.</summary>
    internal static double[] Sqrt(double[] u) => Sqrt(u, "sqrt");

    internal static double[] Sqrt(double[] u, string name)
    {
        if (!(u[0] > 0)) throw new AdException($"{name} meets a square root with a branch point at 0 and no real value below it, so its series at {u[0]} is refused.");
        var y = new double[u.Length];
        y[0] = Math.Sqrt(u[0]);
        for (var k = 1; k < y.Length; k++)
        {
            var sum = u[k];
            for (var j = 1; j < k; j++) sum -= y[j] * y[k - j];
            y[k] = sum / (2 * y[0]);
        }
        return y;
    }

    /// <summary>s = sin u and c = cos u together, by k s_k = Σ j u_j c_(k−j) and k c_k = −Σ j u_j s_(k−j).</summary>
    internal static (double[] Sin, double[] Cos) SinCos(double[] u)
    {
        var (s, c) = (new double[u.Length], new double[u.Length]);
        s[0] = Math.Sin(u[0]);
        c[0] = Math.Cos(u[0]);
        for (var k = 1; k < u.Length; k++)
        {
            double ss = 0, cc = 0;
            for (var j = 1; j <= k; j++) { ss += j * u[j] * c[k - j]; cc -= j * u[j] * s[k - j]; }
            s[k] = ss / k;
            c[k] = cc / k;
        }
        return (s, c);
    }

    internal static (double[] Sinh, double[] Cosh) SinhCosh(double[] u)
    {
        var (s, c) = (new double[u.Length], new double[u.Length]);
        s[0] = Math.Sinh(u[0]);
        c[0] = Math.Cosh(u[0]);
        for (var k = 1; k < u.Length; k++)
        {
            double ss = 0, cc = 0;
            for (var j = 1; j <= k; j++) { ss += j * u[j] * c[k - j]; cc += j * u[j] * s[k - j]; }
            s[k] = ss / k;
            c[k] = cc / k;
        }
        return (s, c);
    }

    /// <summary>y = u^c. A non-negative integer power multiplies; otherwise k u₀ y_k = Σ_(j=1..k) ((c + 1) j − k) u_j y_(k−j), which needs u₀ ≠ 0.</summary>
    internal static double[] Pow(double[] u, double c)
    {
        if (c >= 0 && c == Math.Floor(c) && c <= 64)
        {
            var result = Constant(1, u.Length);
            var square = u;
            for (var e = (int)c; e > 0; e >>= 1)
            {
                if ((e & 1) == 1) result = Mul(result, square);
                if (e > 1) square = Mul(square, square);
            }
            return result;
        }
        if (u[0] == 0) throw new AdException($"u^{c} has a branch point or a pole at u = 0, so its series there is refused.");
        if (u[0] < 0 && c != Math.Floor(c)) throw new AdException($"u^{c} has no real value for u = {u[0]} < 0.");
        var y = new double[u.Length];
        y[0] = Math.Pow(u[0], c);
        for (var k = 1; k < y.Length; k++)
        {
            var sum = 0.0;
            for (var j = 1; j <= k; j++) sum += ((c + 1) * j - k) * u[j] * y[k - j];
            y[k] = sum / (k * u[0]);
        }
        return y;
    }
}
