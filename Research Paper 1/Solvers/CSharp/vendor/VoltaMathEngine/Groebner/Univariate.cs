using System.Numerics;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Groebner;

/// <summary>Exact univariate polynomials over Q as coefficient arrays, constant term first, with no trailing zeros (the zero polynomial is empty).</summary>
internal static class Univariate
{
    internal const string Variable = "T";

    internal static Rational[] Trim(IEnumerable<Rational> coefficients)
    {
        var list = coefficients.ToList();
        while (list.Count > 0 && list[^1] == Rational.Zero) list.RemoveAt(list.Count - 1);
        return [.. list];
    }

    internal static int Degree(Rational[] p) => p.Length - 1;

    internal static Rational[] Add(Rational[] a, Rational[] b)
        => Trim(Enumerable.Range(0, Math.Max(a.Length, b.Length)).Select(i => (i < a.Length ? a[i] : Rational.Zero) + (i < b.Length ? b[i] : Rational.Zero)));

    internal static Rational[] Scale(Rational[] a, Rational c) => c == Rational.Zero ? [] : [.. a.Select(x => x * c)];

    internal static Rational[] Sub(Rational[] a, Rational[] b) => Add(a, Scale(b, -Rational.One));

    internal static Rational[] Multiply(Rational[] a, Rational[] b)
    {
        if (a.Length == 0 || b.Length == 0) return [];
        var r = Enumerable.Repeat(Rational.Zero, a.Length + b.Length - 1).ToArray();
        for (var i = 0; i < a.Length; i++)
            if (a[i] != Rational.Zero)
                for (var j = 0; j < b.Length; j++) r[i + j] += a[i] * b[j];
        return Trim(r);
    }

    internal static (Rational[] Quotient, Rational[] Remainder) DivMod(Rational[] a, Rational[] b)
    {
        if (b.Length == 0) throw new DivideByZeroException("division by the zero polynomial");
        var r = a.ToArray();
        var q = Enumerable.Repeat(Rational.Zero, Math.Max(0, a.Length - b.Length + 1)).ToArray();
        for (var d = a.Length - b.Length; d >= 0; d--)
        {
            var c = r[d + b.Length - 1] / b[^1];
            q[d] = c;
            if (c == Rational.Zero) continue;
            for (var j = 0; j < b.Length; j++) r[d + j] -= c * b[j];
        }
        return (Trim(q), Trim(r));
    }

    internal static Rational[] Mod(Rational[] a, Rational[] b) => DivMod(a, b).Remainder;

    internal static Rational[] Monic(Rational[] a) => a.Length == 0 ? a : Scale(a, Rational.One / a[^1]);

    internal static Rational[] Derivative(Rational[] a) => Trim(Enumerable.Range(1, Math.Max(0, a.Length - 1)).Select(i => a[i] * new Rational(i, 1)));

    internal static Rational[] Gcd(Rational[] a, Rational[] b)
    {
        while (b.Length > 0) (a, b) = (b, Mod(a, b));
        return Monic(a);
    }

    internal static Rational[] SquareFreePart(Rational[] a) => Monic(DivMod(a, Gcd(a, Derivative(a))).Quotient);

    internal static Rational Evaluate(Rational[] p, Rational x)
    {
        var v = Rational.Zero;
        for (var i = p.Length - 1; i >= 0; i--) v = v * x + p[i];
        return v;
    }

    internal static Complex Evaluate(Rational[] p, Complex x)
    {
        var v = Complex.Zero;
        for (var i = p.Length - 1; i >= 0; i--) v = v * x + p[i].ToDouble();
        return v;
    }

    /// <summary>An enclosure of p over the rational interval [lo, hi], by Horner's rule in exact interval arithmetic.</summary>
    internal static (Rational Lo, Rational Hi) Enclose(Rational[] p, Rational lo, Rational hi)
    {
        (Rational Lo, Rational Hi) v = (Rational.Zero, Rational.Zero);
        for (var i = p.Length - 1; i >= 0; i--)
        {
            Rational[] products = [v.Lo * lo, v.Lo * hi, v.Hi * lo, v.Hi * hi];
            v = (products.Min() + p[i], products.Max() + p[i]);
        }
        return v;
    }

    internal static SparsePolynomial ToSparse(Rational[] p)
        => Solving.PolynomialRealRoots.FromCoefficients([.. p.Reverse()], Variable);

    internal static Rational[] FromSparse(SparsePolynomial p) => Trim(p.CoefficientList(Variable).Reverse());

    internal static IReadOnlyList<(Rational[] Part, int Multiplicity)> SquareFreeDecomposition(Rational[] p)
        => [.. Solving.PolynomialRealRoots.SquareFreeDecomposition(ToSparse(p), Variable).Select(static x => (FromSparse(x.Part), x.Multiplicity))];

    /// <summary>All complex roots by Durand–Kerner iteration with a Newton polish, in floating point; no error bound is claimed.</summary>
    internal static Complex[] NumericRoots(Rational[] p)
        => Degree(p) < 1 ? [] : Transforms.Conformal.ZeroLocalization.PolynomialRoots([.. p.Reverse().Select(static c => new Complex(c.ToDouble(), 0))]);

    internal static Complex[] NumericRoots(Complex[] ascending)
    {
        var list = ascending.ToList();
        while (list.Count > 0 && list[^1] == Complex.Zero) list.RemoveAt(list.Count - 1);
        return list.Count < 2 ? [] : Transforms.Conformal.ZeroLocalization.PolynomialRoots([.. Enumerable.Reverse(list)]);
    }

    internal static string Text(Rational[] p, string variable = Variable)
    {
        if (p.Length == 0) return "0";
        var parts = new List<string>();
        for (var i = p.Length - 1; i >= 0; i--)
        {
            var c = p[i];
            if (c == Rational.Zero) continue;
            var magnitude = c < Rational.Zero ? -c : c;
            var sign = c < Rational.Zero ? "−" : "+";
            var power = i == 0 ? "" : i == 1 ? variable : $"{variable}^{i}";
            var coefficient = i > 0 && magnitude == Rational.One ? "" : magnitude.ToString();
            var body = i > 0 && coefficient.Length > 0 ? $"{coefficient}·{power}" : coefficient + power;
            parts.Add(parts.Count == 0 ? (sign == "−" ? "−" + body : body) : $" {sign} {body}");
        }
        return string.Concat(parts);
    }
}

/// <summary>Exact dense linear algebra over Q for the quotient algebra: characteristic polynomials and linear solves.</summary>
internal static class ExactLinear
{
    /// <summary>det(T·I − A), constant term first, by reduction to upper Hessenberg form and the Hessenberg recurrence.</summary>
    internal static Rational[] CharacteristicPolynomial(Rational[,] source, GroebnerBudget budget)
    {
        var n = source.GetLength(0);
        var h = (Rational[,])source.Clone();
        for (var k = 0; k < n - 2; k++)
        {
            var pivot = Enumerable.Range(k + 1, n - k - 1).FirstOrDefault(i => h[i, k] != Rational.Zero, -1);
            if (pivot < 0) continue;
            if (pivot != k + 1)
            {
                for (var j = 0; j < n; j++) (h[pivot, j], h[k + 1, j]) = (h[k + 1, j], h[pivot, j]);
                for (var i = 0; i < n; i++) (h[i, pivot], h[i, k + 1]) = (h[i, k + 1], h[i, pivot]);
            }
            for (var i = k + 2; i < n; i++)
            {
                var factor = h[i, k] / h[k + 1, k];
                if (factor == Rational.Zero) continue;
                budget.Step();
                for (var j = 0; j < n; j++) h[i, j] -= factor * h[k + 1, j];
                for (var r = 0; r < n; r++) h[r, k + 1] += factor * h[r, i];
            }
        }
        var p = new Rational[n + 1][];
        p[0] = [Rational.One];
        for (var k = 1; k <= n; k++)
        {
            budget.Step();
            var current = Univariate.Multiply([-h[k - 1, k - 1], Rational.One], p[k - 1]);
            var product = Rational.One;
            for (var i = k - 1; i >= 1; i--)
            {
                product *= h[i, i - 1];
                if (product == Rational.Zero) break;
                current = Univariate.Sub(current, Univariate.Scale(p[i - 1], product * h[i - 1, k - 1]));
            }
            p[k] = current;
        }
        return p[n];
    }

    /// <summary>The unique solution of A·x = b for a nonsingular square A, or null when A is singular.</summary>
    internal static Rational[]? Solve(Rational[,] source, Rational[] b)
    {
        var n = b.Length;
        var a = new Rational[n, n + 1];
        for (var i = 0; i < n; i++) { for (var j = 0; j < n; j++) a[i, j] = source[i, j]; a[i, n] = b[i]; }
        for (var c = 0; c < n; c++)
        {
            var pivot = Enumerable.Range(c, n - c).FirstOrDefault(r => a[r, c] != Rational.Zero, -1);
            if (pivot < 0) return null;
            for (var j = 0; j <= n; j++) (a[c, j], a[pivot, j]) = (a[pivot, j], a[c, j]);
            for (var r = 0; r < n; r++)
            {
                if (r == c || a[r, c] == Rational.Zero) continue;
                var factor = a[r, c] / a[c, c];
                for (var j = c; j <= n; j++) a[r, j] -= factor * a[c, j];
            }
        }
        return [.. Enumerable.Range(0, n).Select(i => a[i, n] / a[i, i])];
    }
}
