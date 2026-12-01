using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus.Amp;

/// <summary>An exact rational function of one variable over Q, always in lowest terms with a monic denominator.</summary>
internal readonly struct RFunc
{
    internal RFunc(RPoly numerator, RPoly denominator)
    {
        if (denominator.IsZero) throw new DivideByZeroException();
        if (numerator.IsZero) { Num = RPoly.Zero; Den = RPoly.One; return; }
        var g = RPoly.Gcd(numerator, denominator);
        var n = g.Degree > 0 ? AmpPoly.ExactDivide(numerator, g) : numerator;
        var d = g.Degree > 0 ? AmpPoly.ExactDivide(denominator, g) : denominator;
        var lead = d.Lead;
        Num = n.Scale(Rational.One / lead);
        Den = d.Scale(Rational.One / lead);
    }

    internal RPoly Num { get; }
    internal RPoly Den { get; }
    internal bool IsZero => Num.IsZero;
    internal static RFunc Zero => new(RPoly.Zero, RPoly.One);
    internal static RFunc One => new(RPoly.One, RPoly.One);
    internal static RFunc FromPoly(RPoly p) => new(p, RPoly.One);
    internal static RFunc FromRational(Rational r) => new(RPoly.Const(r), RPoly.One);

    public static RFunc operator +(RFunc a, RFunc b) => new(a.Num.Mul(b.Den).Add(b.Num.Mul(a.Den)), a.Den.Mul(b.Den));
    public static RFunc operator -(RFunc a, RFunc b) => new(a.Num.Mul(b.Den).Sub(b.Num.Mul(a.Den)), a.Den.Mul(b.Den));
    public static RFunc operator *(RFunc a, RFunc b) => new(a.Num.Mul(b.Num), a.Den.Mul(b.Den));
    public static RFunc operator -(RFunc a) => new(a.Num.Neg(), a.Den);
    public static RFunc operator /(RFunc a, RFunc b)
    {
        if (b.IsZero) throw new DivideByZeroException();
        return new(a.Num.Mul(b.Den), a.Den.Mul(b.Num));
    }

    internal RFunc Derivative() => new(Num.Derivative().Mul(Den).Sub(Num.Mul(Den.Derivative())), Den.Mul(Den));

    internal bool TryEvaluate(Rational x, out Rational value)
    {
        var d = Den.Evaluate(x);
        value = Rational.Zero;
        if (d == Rational.Zero) return false;
        value = Num.Evaluate(x) / d;
        return true;
    }

    /// <summary>The composition this(a(x)) for a rational function a.</summary>
    internal RFunc Compose(RFunc a)
    {
        RFunc Poly(RPoly p)
        {
            var result = Zero;
            for (var k = p.Degree; k >= 0; k--) result = result * a + FromRational(p[k]);
            return result;
        }
        return Poly(Num) / Poly(Den);
    }

    internal bool SameAs(RFunc other) => Num.SameAs(other.Num) && Den.SameAs(other.Den);
}

internal static class FieldLinearAlgebra
{
    /// <summary>
    /// Feeds vectors over Q(x) one at a time and reports the first linear dependency among them.
    /// Returns coefficients c with Σ c[i]·vectors[i] = 0 and c[last] ≠ 0, or null while the vectors are independent.
    /// </summary>
    internal sealed class DependencyFinder
    {
        private readonly List<(RFunc[] Row, RFunc[] Combo, int Pivot)> _rows = [];
        private int _count;

        internal RFunc[]? Add(RFunc[] vector)
        {
            var index = _count++;
            var row = (RFunc[])vector.Clone();
            var combo = Enumerable.Repeat(RFunc.Zero, index + 1).ToArray();
            combo[index] = RFunc.One;
            foreach (var (prow, pcombo, pivot) in _rows)
            {
                if (row[pivot].IsZero) continue;
                var factor = row[pivot] / prow[pivot];
                for (var c = 0; c < row.Length; c++) row[c] = row[c] - factor * prow[c];
                for (var c = 0; c < pcombo.Length; c++) combo[c] = combo[c] - factor * pcombo[c];
            }
            var pivotColumn = Array.FindIndex(row, e => !e.IsZero);
            if (pivotColumn < 0) return combo;
            _rows.Add((row, combo, pivotColumn));
            return null;
        }
    }

    /// <summary>A zero-filled matrix; a default Rational has a zero denominator, so cells must be set explicitly.</summary>
    internal static Rational[,] NewMatrix(int rows, int cols)
    {
        var m = new Rational[rows, cols];
        for (var i = 0; i < rows; i++) for (var j = 0; j < cols; j++) m[i, j] = Rational.Zero;
        return m;
    }

    private const long Prime = 2147483647;

    /// <summary>
    /// A sound fast screen: the rank of a matrix modulo a prime never exceeds its rank over Q, so a zero nullity modulo the prime proves the rational nullspace is trivial.
    /// Returns null when a denominator vanishes modulo the prime (the screen then proves nothing).
    /// </summary>
    internal static int? NullityModPrime(Rational[,] matrix)
    {
        var rows = matrix.GetLength(0);
        var cols = matrix.GetLength(1);
        var a = new long[rows, cols];
        for (var i = 0; i < rows; i++)
            for (var j = 0; j < cols; j++)
            {
                var num = (long)(((matrix[i, j].Numerator % Prime) + Prime) % Prime);
                var den = (long)(((matrix[i, j].Denominator % Prime) + Prime) % Prime);
                if (den == 0) return null;
                a[i, j] = num * PowMod(den, Prime - 2) % Prime;
            }
        var r = 0;
        for (var c = 0; c < cols && r < rows; c++)
        {
            var p = -1;
            for (var i = r; i < rows; i++) if (a[i, c] != 0) { p = i; break; }
            if (p < 0) continue;
            if (p != r) for (var j = 0; j < cols; j++) (a[r, j], a[p, j]) = (a[p, j], a[r, j]);
            var inv = PowMod(a[r, c], Prime - 2);
            for (var i = r + 1; i < rows; i++)
            {
                if (a[i, c] == 0) continue;
                var f = a[i, c] * inv % Prime;
                for (var j = c; j < cols; j++) a[i, j] = ((a[i, j] - f * a[r, j]) % Prime + Prime) % Prime;
            }
            r++;
        }
        return cols - r;
    }

    private static long PowMod(long b, long e)
    {
        long result = 1;
        b %= Prime;
        while (e > 0)
        {
            if ((e & 1) == 1) result = result * b % Prime;
            b = b * b % Prime;
            e >>= 1;
        }
        return result;
    }

    internal static List<Rational[]> Nullspace(Rational[,] matrix)
    {
        var rows = matrix.GetLength(0);
        var cols = matrix.GetLength(1);
        var a = (Rational[,])matrix.Clone();
        var pivotColumns = new List<int>();
        var r = 0;
        for (var c = 0; c < cols && r < rows; c++)
        {
            var p = -1;
            for (var i = r; i < rows; i++) if (a[i, c] != Rational.Zero) { p = i; break; }
            if (p < 0) continue;
            for (var j = 0; j < cols; j++) (a[r, j], a[p, j]) = (a[p, j], a[r, j]);
            var inv = Rational.One / a[r, c];
            for (var j = 0; j < cols; j++) a[r, j] *= inv;
            for (var i = 0; i < rows; i++)
            {
                if (i == r || a[i, c] == Rational.Zero) continue;
                var f = a[i, c];
                for (var j = 0; j < cols; j++) a[i, j] -= f * a[r, j];
            }
            pivotColumns.Add(c);
            r++;
        }
        var result = new List<Rational[]>();
        for (var free = 0; free < cols; free++)
        {
            if (pivotColumns.Contains(free)) continue;
            var v = Enumerable.Repeat(Rational.Zero, cols).ToArray();
            v[free] = Rational.One;
            for (var i = 0; i < pivotColumns.Count; i++) v[pivotColumns[i]] = -a[i, free];
            result.Add(v);
        }
        return result;
    }
}
