using System.Numerics;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Polytopes;

/// <summary>
/// Gaussian elimination over Q(√5) for the small dense systems the polytope enumerations solve many thousands of times. It is a hot-path helper
/// with no row-operation record (the linear algebra provider's ExactMatrix keeps one, which these loops do not need); it is not a second
/// linear algebra provider and offers only rank, null space and unique solution.
/// </summary>
internal static class ExactLinear
{
    /// <summary>Reduced row echelon form in place; returns the pivot columns.</summary>
    internal static List<int> Reduce(Q5[][] m, int columns)
    {
        var pivots = new List<int>();
        var row = 0;
        for (var c = 0; c < columns && row < m.Length; c++)
        {
            var p = -1;
            for (var r = row; r < m.Length; r++) if (!m[r][c].IsZero) { p = r; break; }
            if (p < 0) continue;
            (m[row], m[p]) = (m[p], m[row]);
            var inv = Q5.One / m[row][c];
            for (var j = c; j < m[row].Length; j++) m[row][j] *= inv;
            for (var r = 0; r < m.Length; r++)
            {
                if (r == row || m[r][c].IsZero) continue;
                var f = m[r][c];
                for (var j = c; j < m[r].Length; j++) m[r][j] -= f * m[row][j];
            }
            pivots.Add(c);
            row++;
        }
        return pivots;
    }

    internal static Q5[][] Copy(IReadOnlyList<Q5[]> rows) => rows.Select(r => (Q5[])r.Clone()).ToArray();

    internal static int Rank(IReadOnlyList<Q5[]> rows, int columns) => rows.Count == 0 ? 0 : Reduce(Copy(rows), columns).Count;

    /// <summary>A basis of {x : M x = 0}.</summary>
    internal static List<Q5[]> NullSpace(IReadOnlyList<Q5[]> rows, int columns)
    {
        var m = Copy(rows);
        var pivots = rows.Count == 0 ? [] : Reduce(m, columns);
        var basis = new List<Q5[]>();
        for (var free = 0; free < columns; free++)
        {
            if (pivots.Contains(free)) continue;
            var v = Enumerable.Repeat(Q5.Zero, columns).ToArray();
            v[free] = Q5.One;
            for (var i = 0; i < pivots.Count; i++) v[pivots[i]] = -m[i][free];
            basis.Add(v);
        }
        return basis;
    }

    /// <summary>The unique solution of A x = b for square A, or null when A is singular.</summary>
    internal static Q5[]? Solve(IReadOnlyList<Q5[]> a, IReadOnlyList<Q5> b)
    {
        var n = a.Count;
        var m = new Q5[n][];
        for (var i = 0; i < n; i++) { m[i] = new Q5[n + 1]; Array.Copy(a[i], m[i], n); m[i][n] = b[i]; }
        var pivots = Reduce(m, n);
        if (pivots.Count < n) return null;
        return m.Select(r => r[n]).ToArray();
    }

    internal static Q5 Dot(IReadOnlyList<Q5> x, IReadOnlyList<Q5> y)
    {
        var s = Q5.Zero;
        for (var i = 0; i < x.Count; i++) if (!x[i].IsZero && !y[i].IsZero) s += x[i] * y[i];
        return s;
    }

    internal static Q5[] Sub(IReadOnlyList<Q5> x, IReadOnlyList<Q5> y) => x.Select((v, i) => v - y[i]).ToArray();
    internal static Q5[] Add(IReadOnlyList<Q5> x, IReadOnlyList<Q5> y) => x.Select((v, i) => v + y[i]).ToArray();
    internal static Q5[] Scale(IReadOnlyList<Q5> x, Q5 s) => x.Select(v => v * s).ToArray();

    internal static Q5 Determinant(IReadOnlyList<Q5[]> rows)
    {
        var n = rows.Count;
        var m = Copy(rows);
        var det = Q5.One;
        for (var c = 0; c < n; c++)
        {
            var p = -1;
            for (var r = c; r < n; r++) if (!m[r][c].IsZero) { p = r; break; }
            if (p < 0) return Q5.Zero;
            if (p != c) { (m[c], m[p]) = (m[p], m[c]); det = -det; }
            det *= m[c][c];
            var inv = Q5.One / m[c][c];
            for (var r = c + 1; r < n; r++)
            {
                if (m[r][c].IsZero) continue;
                var f = m[r][c] * inv;
                for (var j = c; j < n; j++) m[r][j] -= f * m[c][j];
            }
        }
        return det;
    }

    /// <summary>Scales a rational vector to coprime integers with the same direction; a vector with a √5 part is scaled so its first nonzero entry is ±1.</summary>
    internal static Q5[] Primitive(Q5[] v)
    {
        if (v.All(x => x.IsRational))
        {
            BigInteger lcm = BigInteger.One;
            foreach (var x in v) lcm = lcm / BigInteger.GreatestCommonDivisor(lcm, x.A.Denominator) * x.A.Denominator;
            var ints = v.Select(x => x.A.Numerator * (lcm / x.A.Denominator)).ToArray();
            var g = BigInteger.Zero;
            foreach (var x in ints) g = BigInteger.GreatestCommonDivisor(g, x);
            if (g.IsZero) return v;
            return ints.Select(x => new Q5(new Rational(x / g, 1))).ToArray();
        }
        var first = v.First(x => !x.IsZero).Abs;
        return v.Select(x => x / first).ToArray();
    }

    internal static long Binomial(int n, int k)
    {
        if (k < 0 || k > n || n < 0) return 0;
        k = Math.Min(k, n - k);
        long r = 1;
        for (var i = 1; i <= k; i++) r = checked(r * (n - k + i) / i);
        return r;
    }

    /// <summary>Every k-subset of 0..n−1 in lexicographic order.</summary>
    internal static IEnumerable<int[]> Subsets(int n, int k)
    {
        if (k > n || k < 0) yield break;
        var idx = Enumerable.Range(0, k).ToArray();
        while (true)
        {
            yield return (int[])idx.Clone();
            var i = k - 1;
            while (i >= 0 && idx[i] == n - k + i) i--;
            if (i < 0) yield break;
            idx[i]++;
            for (var j = i + 1; j < k; j++) idx[j] = idx[j - 1] + 1;
        }
    }

    internal static string Key(IEnumerable<Q5> v) => string.Join(",", v.Select(x => x.ToString()));

    internal static int CompareLex(Q5[] x, Q5[] y)
    {
        for (var i = 0; i < x.Length; i++) { var c = x[i].CompareTo(y[i]); if (c != 0) return c; }
        return 0;
    }
}
