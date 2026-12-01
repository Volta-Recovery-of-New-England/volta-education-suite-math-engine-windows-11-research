using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.LinearSystems;

/// <summary>A commutative ring in which one-step fraction-free elimination runs: every Bareiss division is exact.</summary>
internal interface IEliminationRing<T>
{
    T Zero { get; }
    bool IsZero(T value);
    T Multiply(T a, T b);
    T Subtract(T a, T b);
    T Negate(T value);

    /// <summary>a / b when b divides a; anything else is a bug in the elimination and throws.</summary>
    T ExactDivide(T a, T b);

    /// <summary>Throws a resource-limited refusal when the entry has grown past the cap of this ring.</summary>
    void CheckSize(T value);
}

/// <summary>The integers, with a cap on the bit length of an entry.</summary>
internal sealed class IntegerRing(long maximumBits) : IEliminationRing<BigInteger>
{
    internal const long DefaultMaximumBits = 65_536;
    internal static IntegerRing Default { get; } = new(DefaultMaximumBits);

    public long MaximumBits { get; } = maximumBits;
    public BigInteger Zero => BigInteger.Zero;
    public bool IsZero(BigInteger value) => value.IsZero;
    public BigInteger Multiply(BigInteger a, BigInteger b) => a * b;
    public BigInteger Subtract(BigInteger a, BigInteger b) => a - b;
    public BigInteger Negate(BigInteger value) => -value;

    public BigInteger ExactDivide(BigInteger a, BigInteger b)
    {
        var q = BigInteger.DivRem(a, b, out var remainder);
        if (!remainder.IsZero) throw new InvalidOperationException("A fraction-free elimination step did not divide exactly.");
        return q;
    }

    public void CheckSize(BigInteger value)
    {
        if (value.GetBitLength() > MaximumBits)
            throw new LinearSystemRefusal(LinearSystemCodes.ResourceLimited, $"an entry of the elimination grew past {MaximumBits} bits, the size limit of exact elimination here");
    }
}

/// <summary>Q[a], polynomials in one parameter with rational coefficients, with caps on degree and coefficient size.</summary>
internal sealed class PolynomialRing : IEliminationRing<RPoly>
{
    internal const int MaximumDegree = 96;
    internal const long MaximumCoefficientBits = 16_384;
    internal static PolynomialRing Default { get; } = new();

    public RPoly Zero => RPoly.Zero;
    public bool IsZero(RPoly value) => value.IsZero;
    public RPoly Multiply(RPoly a, RPoly b) => a.Mul(b);
    public RPoly Subtract(RPoly a, RPoly b) => a.Sub(b);
    public RPoly Negate(RPoly value) => value.Neg();

    public RPoly ExactDivide(RPoly a, RPoly b)
    {
        var (q, r) = a.DivRem(b);
        if (!r.IsZero) throw new InvalidOperationException("A fraction-free elimination step did not divide exactly.");
        return q;
    }

    public void CheckSize(RPoly value)
    {
        if (value.Degree > MaximumDegree)
            throw new LinearSystemRefusal(LinearSystemCodes.ResourceLimited, $"an entry of the elimination reached degree {value.Degree} in the parameter, past the limit of {MaximumDegree}");
        foreach (var c in value.Coefficients)
            if (c.Numerator.GetBitLength() + c.Denominator.GetBitLength() > MaximumCoefficientBits)
                throw new LinearSystemRefusal(LinearSystemCodes.ResourceLimited, $"a coefficient of the elimination grew past {MaximumCoefficientBits} bits");
    }
}

/// <summary>The row-echelon form left by fraction-free elimination: the matrix, its pivot columns, the sign of the row permutation and the pivots in order.</summary>
internal sealed record Echelon<T>(T[,] Matrix, ImmutableArray<int> PivotColumns, int Sign, ImmutableArray<T> Pivots, ImmutableArray<int> RowOrder)
{
    public int Rank => PivotColumns.Length;
}

internal static class FractionFreeElimination
{
    /// <summary>
    /// One-step fraction-free (Bareiss) elimination of an m × c matrix over an integral domain, pivoting on the first nonzero entry of each column.
    /// After a pivot in column k every entry below and to the right is the determinant of a minor of the input, so each division by the previous pivot
    /// is exact and every entry stays in the ring. Columns at or beyond <paramref name="stopColumn"/> are carried along but never used as pivots unless
    /// <paramref name="pivotAll"/> is set.
    /// </summary>
    internal static Echelon<T> Eliminate<T>(T[,] input, IEliminationRing<T> ring, int columnLimit = int.MaxValue)
    {
        var m = input.GetLength(0);
        var c = input.GetLength(1);
        var a = (T[,])input.Clone();
        var order = Enumerable.Range(0, m).ToArray();
        var pivots = ImmutableArray.CreateBuilder<int>();
        var pivotValues = ImmutableArray.CreateBuilder<T>();
        var sign = 1;
        var previous = default(T);
        var hasPrevious = false;
        var row = 0;
        for (var col = 0; col < Math.Min(c, columnLimit) && row < m; col++)
        {
            var p = -1;
            for (var i = row; i < m; i++) if (!ring.IsZero(a[i, col])) { p = i; break; }
            if (p < 0) continue;
            if (p != row)
            {
                for (var j = 0; j < c; j++) (a[p, j], a[row, j]) = (a[row, j], a[p, j]);
                (order[p], order[row]) = (order[row], order[p]);
                sign = -sign;
            }
            var pivot = a[row, col];
            for (var i = row + 1; i < m; i++)
            {
                var factor = a[i, col];
                for (var j = col + 1; j < c; j++)
                {
                    var value = ring.Subtract(ring.Multiply(pivot, a[i, j]), ring.Multiply(factor, a[row, j]));
                    if (hasPrevious) value = ring.ExactDivide(value, previous!);
                    ring.CheckSize(value);
                    a[i, j] = value;
                }
                a[i, col] = ring.Zero;
            }
            // rows below whose pivot-column entry was zero were still multiplied through by the pivot above; the division keeps them minors too
            pivots.Add(col);
            pivotValues.Add(pivot);
            previous = pivot;
            hasPrevious = true;
            row++;
        }
        return new(a, pivots.ToImmutable(), sign, pivotValues.ToImmutable(), [.. order]);
    }

    /// <summary>Each row multiplied by the least common multiple of its denominators, so the rows have integer entries; the multipliers are returned.</summary>
    internal static (BigInteger[,] Scaled, BigInteger[] RowScales) ClearDenominators(Rational[,] matrix)
    {
        var m = matrix.GetLength(0);
        var c = matrix.GetLength(1);
        var scaled = new BigInteger[m, c];
        var scales = new BigInteger[m];
        for (var i = 0; i < m; i++)
        {
            var l = BigInteger.One;
            for (var j = 0; j < c; j++) l = l / BigInteger.GreatestCommonDivisor(l, matrix[i, j].Denominator) * matrix[i, j].Denominator;
            scales[i] = l;
            for (var j = 0; j < c; j++) scaled[i, j] = matrix[i, j].Numerator * (l / matrix[i, j].Denominator);
        }
        return (scaled, scales);
    }
}

/// <summary>The exact solution set of A x = b over Q, read from a fraction-free echelon form of [A | b].</summary>
internal sealed record ExactSolution(
    int Rows,
    int Unknowns,
    int RankA,
    int RankAugmented,
    ImmutableArray<int> PivotColumns,
    ImmutableArray<int> FreeColumns,
    Rational[]? Particular,
    ImmutableArray<Rational[]> NullspaceBasis,
    Rational? Determinant,
    ImmutableArray<BigInteger> Pivots,
    long LargestEntryBits)
{
    public bool Consistent => RankA == RankAugmented;
    public bool Unique => Consistent && RankA == Unknowns;
}

internal static class ExactLinearSolver
{
    /// <summary>
    /// Solves A x = b exactly: the rows of [A | b] are scaled to integers, eliminated fraction-free, and the solution is read off by exact back-substitution.
    /// The particular solution sets every free unknown to 0; the nullspace basis has one vector per free column, with that unknown 1 and the other free
    /// ones 0. Before returning, A·x_p = b and A·v = 0 are checked exactly.
    /// </summary>
    internal static ExactSolution Solve(Rational[,] a, Rational[] b, IntegerRing? ring = null)
    {
        ring ??= IntegerRing.Default;
        var m = a.GetLength(0);
        var n = a.GetLength(1);
        var augmented = new Rational[m, n + 1];
        for (var i = 0; i < m; i++)
        {
            for (var j = 0; j < n; j++) augmented[i, j] = a[i, j];
            augmented[i, n] = b[i];
        }
        var (scaled, scales) = FractionFreeElimination.ClearDenominators(augmented);
        foreach (var v in scaled) ring.CheckSize(v);
        var echelon = FractionFreeElimination.Eliminate(scaled, ring);
        var pivotsA = echelon.PivotColumns.Where(p => p < n).ToImmutableArray();
        var rankA = pivotsA.Length;
        var rankAb = echelon.Rank;
        var free = Enumerable.Range(0, n).Where(j => !pivotsA.Contains(j)).ToImmutableArray();
        long largest = 0;
        foreach (var v in echelon.Matrix) largest = Math.Max(largest, v.GetBitLength());

        Rational? determinant = null;
        if (m == n)
        {
            if (n == 0) determinant = Rational.One;
            else if (rankA < n) determinant = Rational.Zero;
            else
            {
                // the last pivot of a full-rank Bareiss run is ± det of the scaled matrix; undo the row scaling of A (the b column does not enter)
                var last = echelon.Pivots[n - 1];
                var product = BigInteger.One;
                foreach (var s in scales) product *= s;
                determinant = new Rational(echelon.Sign * last, product);
            }
        }

        Rational[]? particular = null;
        var basis = ImmutableArray.CreateBuilder<Rational[]>();
        if (rankA == rankAb)
        {
            particular = BackSubstitute(echelon, n, pivotsA, free, freeColumn: -1);
            foreach (var f in free) basis.Add(BackSubstitute(echelon, n, pivotsA, free, f));
            Check(a, b, particular, basis);
        }
        return new(m, n, rankA, rankAb, pivotsA, free, particular, basis.ToImmutable(), determinant, echelon.Pivots, largest);
    }

    /// <summary>The exact rank of a rational matrix by fraction-free elimination.</summary>
    internal static int Rank(Rational[,] a, IntegerRing? ring = null)
    {
        if (a.GetLength(0) == 0 || a.GetLength(1) == 0) return 0;
        var (scaled, _) = FractionFreeElimination.ClearDenominators(a);
        return FractionFreeElimination.Eliminate(scaled, ring ?? IntegerRing.Default).Rank;
    }

    /// <summary>
    /// Back-substitution on the echelon rows. With <paramref name="freeColumn"/> = −1 it gives the particular solution (b column used, free unknowns 0);
    /// otherwise the nullspace vector of that free column (b column ignored, that unknown 1, the other free unknowns 0).
    /// </summary>
    private static Rational[] BackSubstitute(Echelon<BigInteger> e, int n, ImmutableArray<int> pivots, ImmutableArray<int> free, int freeColumn)
    {
        var x = new Rational[n];
        for (var j = 0; j < n; j++) x[j] = Rational.Zero;
        if (freeColumn >= 0) x[freeColumn] = Rational.One;
        for (var k = pivots.Length - 1; k >= 0; k--)
        {
            var p = pivots[k];
            var sum = freeColumn >= 0 ? Rational.Zero : new Rational(e.Matrix[k, n], BigInteger.One);
            for (var j = p + 1; j < n; j++)
                if (!e.Matrix[k, j].IsZero && x[j] != Rational.Zero) sum -= new Rational(e.Matrix[k, j], BigInteger.One) * x[j];
            x[p] = sum / new Rational(e.Matrix[k, p], BigInteger.One);
        }
        return x;
    }

    private static void Check(Rational[,] a, Rational[] b, Rational[] particular, IEnumerable<Rational[]> basis)
    {
        var m = a.GetLength(0);
        var n = a.GetLength(1);
        for (var i = 0; i < m; i++)
        {
            var sum = Rational.Zero;
            for (var j = 0; j < n; j++) sum += a[i, j] * particular[j];
            if (sum != b[i]) throw new InvalidOperationException("The exact back-substitution failed its check A·x = b.");
        }
        foreach (var v in basis)
            for (var i = 0; i < m; i++)
            {
                var sum = Rational.Zero;
                for (var j = 0; j < n; j++) sum += a[i, j] * v[j];
                if (sum != Rational.Zero) throw new InvalidOperationException("A nullspace vector failed its check A·v = 0.");
            }
    }
}
