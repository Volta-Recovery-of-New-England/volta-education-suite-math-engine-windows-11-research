using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus.AutoDiff;

/// <summary>
/// Mixed partial derivatives of order d from univariate Taylor propagations (the interpolation approach of Griewank, Utke and Walther). Along a
/// direction γ the coefficient of degree d of t ↦ h(a + t γ) is Σ_(|β| = d) (∂^β h(a)/β!) γ^β. Taking γ over every multi-index of size d gives a square
/// system with the exact matrix [γ^β], which is checked to be nonsingular in exact arithmetic before it is inverted.
/// </summary>
internal static class TaylorTensor
{
    /// <summary>The largest interpolation system inverted exactly; the system has C(d + n − 1, n − 1) rows for order d in n variables.</summary>
    internal const int MaximumDirections = 36;

    /// <summary>The multi-indices of size d in n variables, in lexicographic order with the first variable's exponent falling.</summary>
    internal static List<int[]> OfSize(int n, int d)
    {
        var result = new List<int[]>();
        void Fill(int[] current, int index, int left)
        {
            if (index == n - 1) { current[index] = left; result.Add((int[])current.Clone()); return; }
            for (var k = left; k >= 0; k--) { current[index] = k; Fill(current, index + 1, left - k); }
        }
        Fill(new int[n], 0, d);
        return result;
    }

    /// <summary>
    /// ∂^α h(a), where <paramref name="coefficient"/> returns the coefficient of degree |α| along a direction. The directions used are reported so the
    /// caller can say how many propagations ran.
    /// </summary>
    internal static (double Value, int Directions) Partial(int[] alpha, Func<double[], double> coefficient)
    {
        var n = alpha.Length;
        var d = alpha.Sum();
        var factorial = Factorial(alpha);
        if (d == 0) return (coefficient(new double[n]), 1);
        if (n == 1) return (coefficient([1]) * Factorial([d]), 1);
        if (Binomial(d + n - 1, n - 1) > MaximumDirections)
            throw new AdException($"{AdCodes.ResourceLimited}: a mixed partial of order {d} in {n} variables needs more than {MaximumDirections} directional propagations; ask for a lower order.");
        var basis = OfSize(n, d);
        var size = basis.Count;
        var rows = new Rational[size][];
        for (var g = 0; g < size; g++)
        {
            rows[g] = new Rational[size];
            for (var b = 0; b < size; b++)
            {
                var product = Rational.One;
                for (var i = 0; i < n; i++) product *= new Rational(System.Numerics.BigInteger.Pow(basis[g][i], basis[b][i]), 1);
                rows[g][b] = product;
            }
        }
        var matrix = ExactMatrix.FromRows(rows);
        if (matrix.Determinant().Value == Rational.Zero || matrix.Inverse().Value is not { } inverse)
            throw new AdException("The interpolation system for the mixed partial is singular, so the partial is not recovered.");
        var target = basis.FindIndex(b => b.SequenceEqual(alpha));
        var sum = 0.0;
        for (var g = 0; g < size; g++)
        {
            var weight = inverse[target, g];
            if (weight == Rational.Zero) continue;
            sum += weight.ToDouble() * coefficient([.. basis[g].Select(static v => (double)v)]);
        }
        return (sum * factorial, size);
    }

    private static double Binomial(int n, int k)
    {
        var b = 1.0;
        for (var i = 1; i <= k; i++) b = b * (n - k + i) / i;
        return b;
    }

    private static double Factorial(int[] alpha)
    {
        var f = 1.0;
        foreach (var a in alpha) for (var k = 2; k <= a; k++) f *= k;
        return f;
    }
}
