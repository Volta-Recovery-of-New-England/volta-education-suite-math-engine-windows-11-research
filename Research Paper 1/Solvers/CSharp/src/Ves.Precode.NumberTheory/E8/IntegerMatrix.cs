using System.Numerics;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.NumberTheory.Lattices;

/// <summary>
/// E8 Integer Lattice Engine (V2028 Q15), working on the Group O matrix contract: inputs and outputs are V2027 engine
/// <see cref="ExactMatrix"/> values with integer entries (Q15.1 section 1: no parallel matrix type). Internally the
/// algorithms run on BigInteger rows for speed; this class converts at the boundary.
/// </summary>
public static class IntegerMatrix
{
    /// <summary>
    /// Dimension limit for HNF/SNF (manifest entry for the precode E8). Measured 2026-11-28 with random entries up to 1000:
    /// square HNF/SNF 50x50 in 0.65 s and 80x80 in 5.6 s; tall 60x40 in 26 s (transform entries near 5000 bits). Without the
    /// modular DKT method, larger inputs are refused as resource-limited.
    /// </summary>
    public const int MaximumDimension = 80;

    public static bool IsInteger(ExactMatrix a)
    {
        ArgumentNullException.ThrowIfNull(a);
        for (int i = 0; i < a.Rows; i++)
        {
            for (int j = 0; j < a.Columns; j++)
            {
                if (!a[i, j].Denominator.IsOne)
                {
                    return false;
                }
            }
        }

        return true;
    }

    public static BigInteger[][] ToRows(ExactMatrix a)
    {
        ArgumentNullException.ThrowIfNull(a);
        if (!IsInteger(a))
        {
            throw new ArgumentException("E8 requires a Group O matrix with the integer scalar domain.", nameof(a));
        }

        var rows = new BigInteger[a.Rows][];
        for (int i = 0; i < a.Rows; i++)
        {
            rows[i] = new BigInteger[a.Columns];
            for (int j = 0; j < a.Columns; j++)
            {
                rows[i][j] = a[i, j].Numerator;
            }
        }

        return rows;
    }

    public static ExactMatrix FromRows(BigInteger[][] rows, int columns)
    {
        ArgumentNullException.ThrowIfNull(rows);
        if (rows.Length == 0 || columns == 0)
        {
            throw new ArgumentException("Group O matrices need at least one row and one column; use an empty basis list instead.");
        }

        return new ExactMatrix(rows.Length, columns, rows.SelectMany(r => r.Select(v => new Rational(v, BigInteger.One))));
    }

    public static ExactMatrix FromRows(long[][] rows) => ExactMatrix.FromRows(rows);

    public static BigInteger[][] Identity(int n)
    {
        var id = new BigInteger[n][];
        for (int i = 0; i < n; i++)
        {
            id[i] = new BigInteger[n];
            id[i][i] = BigInteger.One;
        }

        return id;
    }

    public static BigInteger[][] Clone(BigInteger[][] a) => a.Select(r => (BigInteger[])r.Clone()).ToArray();

    public static BigInteger[][] Transpose(BigInteger[][] a, int columns)
    {
        var t = new BigInteger[columns][];
        for (int j = 0; j < columns; j++)
        {
            t[j] = new BigInteger[a.Length];
            for (int i = 0; i < a.Length; i++)
            {
                t[j][i] = a[i][j];
            }
        }

        return t;
    }

    public static BigInteger[][] Multiply(BigInteger[][] a, BigInteger[][] b, int bColumns)
    {
        var c = new BigInteger[a.Length][];
        for (int i = 0; i < a.Length; i++)
        {
            c[i] = new BigInteger[bColumns];
            for (int k = 0; k < b.Length; k++)
            {
                BigInteger aik = a[i][k];
                if (aik.IsZero)
                {
                    continue;
                }

                for (int j = 0; j < bColumns; j++)
                {
                    c[i][j] += aik * b[k][j];
                }
            }
        }

        return c;
    }

    public static bool Equal(BigInteger[][] a, BigInteger[][] b) =>
        a.Length == b.Length && a.Zip(b).All(p => p.First.AsSpan().SequenceEqual(p.Second));

    /// <summary>Exact determinant through Group O over the rationals (Q15.1 section 2 unimodularity check).</summary>
    public static Rational Determinant(BigInteger[][] square)
    {
        var outcome = FromRows(square, square.Length).Determinant();
        return outcome.IsOk ? outcome.Value : throw new InvalidOperationException("Group O determinant failed: " + outcome.Diagnostic);
    }

    public static bool IsUnimodular(BigInteger[][] square)
    {
        Rational d = Determinant(square);
        return d.Denominator.IsOne && BigInteger.Abs(d.Numerator).IsOne;
    }

    /// <summary>Extended gcd: returns (g, s, t) with s a + t b = g = gcd(a, b) &gt;= 0.</summary>
    public static (BigInteger G, BigInteger S, BigInteger T) ExtendedGcd(BigInteger a, BigInteger b)
    {
        BigInteger oldR = a, r = b, oldS = 1, s = 0, oldT = 0, t = 1;
        while (!r.IsZero)
        {
            BigInteger q = BigInteger.Divide(oldR, r);
            (oldR, r) = (r, oldR - (q * r));
            (oldS, s) = (s, oldS - (q * s));
            (oldT, t) = (t, oldT - (q * t));
        }

        return oldR.Sign < 0 ? (-oldR, -oldS, -oldT) : (oldR, oldS, oldT);
    }

    /// <summary>Floor division for BigInteger.</summary>
    public static BigInteger FloorDiv(BigInteger a, BigInteger b)
    {
        BigInteger q = BigInteger.DivRem(a, b, out BigInteger r);
        return !r.IsZero && (r.Sign < 0) != (b.Sign < 0) ? q - 1 : q;
    }

    /// <summary>Nearest integer to a/b (ties toward +infinity), b != 0.</summary>
    public static BigInteger RoundDiv(BigInteger a, BigInteger b) => FloorDiv((2 * a) + b, 2 * b);

    public static BigInteger Dot(BigInteger[] a, BigInteger[] b)
    {
        BigInteger s = BigInteger.Zero;
        for (int i = 0; i < a.Length; i++)
        {
            s += a[i] * b[i];
        }

        return s;
    }

    /// <summary>Row operation on a pair: (r_i, r_j) &lt;- (s r_i + t r_j, u r_i + v r_j).</summary>
    internal static void Combine(BigInteger[][] m, int i, int j, BigInteger s, BigInteger t, BigInteger u, BigInteger v)
    {
        BigInteger[] ri = m[i], rj = m[j];
        for (int c = 0; c < ri.Length; c++)
        {
            BigInteger x = ri[c], y = rj[c];
            ri[c] = (s * x) + (t * y);
            rj[c] = (u * x) + (v * y);
        }
    }

    public static void AddMultiple(BigInteger[][] m, int target, int source, BigInteger q)
    {
        if (q.IsZero)
        {
            return;
        }

        BigInteger[] rt = m[target], rs = m[source];
        for (int c = 0; c < rt.Length; c++)
        {
            rt[c] += q * rs[c];
        }
    }

    internal static void NegateRow(BigInteger[][] m, int i)
    {
        for (int c = 0; c < m[i].Length; c++)
        {
            m[i][c] = -m[i][c];
        }
    }
}
