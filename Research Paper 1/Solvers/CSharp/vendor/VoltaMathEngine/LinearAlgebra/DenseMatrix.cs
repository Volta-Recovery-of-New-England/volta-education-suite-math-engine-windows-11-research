using System.Collections.Immutable;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>
/// A rectangular matrix of double-precision numbers. Every decision that depends on a tolerance (rank, singularity, definiteness) takes a
/// <see cref="LinearTolerance"/> and records it in the answer. Supported scalar domain: real doubles; complex spectra are returned by <see cref="DenseSpectral"/>.
/// </summary>
public sealed class DenseMatrix : IEquatable<DenseMatrix>
{
    private readonly double[] _data;

    public DenseMatrix(int rows, int columns, IEnumerable<double> data)
    {
        if (rows < 1 || columns < 1) throw new ArgumentException("A matrix needs at least one row and one column.");
        if (rows > LinearResourceProfile.Standard.MaximumDimension || columns > LinearResourceProfile.Standard.MaximumDimension)
            throw new ArgumentException("The matrix is larger than the supported dimension bound of " + LinearResourceProfile.Standard.MaximumDimension + ".");
        _data = data.ToArray();
        if (_data.Length != rows * columns) throw new ArgumentException("The entry count does not match the dimensions.");
        if (_data.Any(static v => !double.IsFinite(v))) throw new ArgumentException("A matrix entry is not a finite number.");
        Rows = rows;
        Columns = columns;
    }

    public int Rows { get; }
    public int Columns { get; }
    public bool IsSquare => Rows == Columns;
    public double this[int row, int column] => _data[row * Columns + column];

    public static DenseMatrix FromRows(params double[][] rows)
    {
        if (rows.Length == 0 || rows.Any(r => r.Length != rows[0].Length)) throw new ArgumentException("The rows must be rectangular and nonempty.");
        return new(rows.Length, rows[0].Length, rows.SelectMany(static r => r));
    }

    public static DenseMatrix Identity(int n) => new(n, n, Enumerable.Range(0, n * n).Select(i => i / n == i % n ? 1.0 : 0.0));
    public static DenseMatrix Zero(int rows, int columns) => new(rows, columns, new double[rows * columns]);
    public static DenseMatrix Diagonal(IReadOnlyList<double> values) => new(values.Count, values.Count, Enumerable.Range(0, values.Count * values.Count).Select(i => i / values.Count == i % values.Count ? values[i / values.Count] : 0.0));
    public static DenseMatrix FromColumns(IReadOnlyList<double[]> columns) => new(columns[0].Length, columns.Count, Enumerable.Range(0, columns[0].Length).SelectMany(i => columns.Select(c => c[i])));

    public double[][] ToArrays() => Enumerable.Range(0, Rows).Select(i => Enumerable.Range(0, Columns).Select(j => this[i, j]).ToArray()).ToArray();
    public double[] Column(int j) => Enumerable.Range(0, Rows).Select(i => this[i, j]).ToArray();
    public double[] Row(int i) => Enumerable.Range(0, Columns).Select(j => this[i, j]).ToArray();

    /// <summary>A content hash used as the revision identity of a source matrix. A factorization is valid only for the revision it was computed from.</summary>
    public long Revision
    {
        get
        {
            unchecked
            {
                long hash = 1469598103934665603L ^ Rows ^ ((long)Columns << 20);
                foreach (var v in _data) hash = (hash ^ BitConverter.DoubleToInt64Bits(v)) * 1099511628211L;
                return hash;
            }
        }
    }

    public bool Equals(DenseMatrix? other) => other is not null && Rows == other.Rows && Columns == other.Columns && _data.AsSpan().SequenceEqual(other._data);
    public override bool Equals(object? obj) => Equals(obj as DenseMatrix);
    public override int GetHashCode() => Revision.GetHashCode();

    public static DenseMatrix operator +(DenseMatrix a, DenseMatrix b) { RequireSame(a, b); return new(a.Rows, a.Columns, a._data.Zip(b._data, static (x, y) => x + y)); }
    public static DenseMatrix operator -(DenseMatrix a, DenseMatrix b) { RequireSame(a, b); return new(a.Rows, a.Columns, a._data.Zip(b._data, static (x, y) => x - y)); }
    public static DenseMatrix operator *(double s, DenseMatrix a) => new(a.Rows, a.Columns, a._data.Select(v => s * v));

    public static DenseMatrix operator *(DenseMatrix a, DenseMatrix b)
    {
        if (a.Columns != b.Rows) throw new ArgumentException($"Cannot multiply a {a.Rows}x{a.Columns} matrix by a {b.Rows}x{b.Columns} matrix.");
        var result = new double[a.Rows * b.Columns];
        for (var i = 0; i < a.Rows; i++)
            for (var j = 0; j < b.Columns; j++)
            {
                var sum = new CompensatedSum();
                for (var k = 0; k < a.Columns; k++) sum.AddProduct(a[i, k], b[k, j]);
                result[i * b.Columns + j] = double.IsFinite(sum.Value) ? sum.Value : ScaledDotProduct(a.Row(i), b.Column(j));
            }
        return new(a.Rows, b.Columns, result);
    }

    public double[] Multiply(IReadOnlyList<double> x)
    {
        if (x.Count != Columns) throw new ArgumentException("The vector length must equal the number of columns.");
        var y = new double[Rows];
        for (var i = 0; i < Rows; i++)
        {
            var sum = new CompensatedSum();
            for (var j = 0; j < Columns; j++) sum.AddProduct(this[i, j], x[j]);
            y[i] = double.IsFinite(sum.Value) ? sum.Value : ScaledDotProduct(Row(i), x);
        }
        return y;
    }

    /// <summary>
    /// A dot-product accumulator that keeps the rounding error of every product and every addition (twice-the-working-precision, after Ogita, Rump and Oishi),
    /// so 1e16 + 1 - 1e16 gives 1 rather than 0. A zero factor contributes nothing, so a structural zero never turns an infinity into NaN.
    /// </summary>
    private struct CompensatedSum
    {
        private double _sum;
        private double _error;

        public void AddProduct(double a, double b)
        {
            if (a == 0 || b == 0) return;
            var product = a * b;
            if (!double.IsFinite(product) || !double.IsFinite(_sum)) { _sum += product; return; }
            var productError = Math.FusedMultiplyAdd(a, b, -product);
            var total = _sum + product;
            var virtualProduct = total - _sum;
            var addError = (_sum - (total - virtualProduct)) + (product - virtualProduct);
            _sum = total;
            _error += addError + productError;
        }

        public readonly double Value => double.IsFinite(_sum) ? _sum + _error : _sum;
    }

    /// <summary>
    /// The dot product of two vectors, used only when the plain accumulation leaves the finite range. Both factors are divided by powers of two
    /// taken from their largest magnitudes, which is exact, so the products stay finite and the result is the exact dot product whenever that is representable.
    /// </summary>
    private static double ScaledDotProduct(IReadOnlyList<double> left, IReadOnlyList<double> right)
    {
        var leftLargest = 0.0;
        var rightLargest = 0.0;
        for (var k = 0; k < left.Count; k++)
        {
            leftLargest = Math.Max(leftLargest, Math.Abs(left[k]));
            rightLargest = Math.Max(rightLargest, Math.Abs(right[k]));
        }
        if (leftLargest == 0 || rightLargest == 0) return 0;
        var leftExponent = Math.ILogB(leftLargest);
        var rightExponent = Math.ILogB(rightLargest);
        var sum = new CompensatedSum();
        for (var k = 0; k < left.Count; k++) sum.AddProduct(Math.ScaleB(left[k], -leftExponent), Math.ScaleB(right[k], -rightExponent));
        return Math.ScaleB(sum.Value, leftExponent + rightExponent);
    }

    /// <summary>The Euclidean norm of finite values, computed from the entries divided by the largest one so that no square can overflow.</summary>
    private static double ScaledEuclideanNorm(IReadOnlyList<double> values)
    {
        var largest = 0.0;
        for (var i = 0; i < values.Count; i++) largest = Math.Max(largest, Math.Abs(values[i]));
        if (largest == 0) return 0;
        var sum = 0.0;
        for (var i = 0; i < values.Count; i++)
        {
            var scaled = values[i] / largest;
            sum += scaled * scaled;
        }
        return largest * Math.Sqrt(sum);
    }

    private static void RequireSame(DenseMatrix a, DenseMatrix b)
    {
        if (a.Rows != b.Rows || a.Columns != b.Columns) throw new ArgumentException("The matrices must have the same dimensions.");
    }

    public DenseMatrix Transpose()
    {
        var result = new double[Rows * Columns];
        for (var i = 0; i < Rows; i++) for (var j = 0; j < Columns; j++) result[j * Rows + i] = this[i, j];
        return new(Columns, Rows, result);
    }

    public double Trace()
    {
        if (!IsSquare) throw new InvalidOperationException("The trace is defined only for square matrices.");
        return Enumerable.Range(0, Rows).Sum(i => this[i, i]);
    }

    public double FrobeniusNorm() => ScaledEuclideanNorm(_data);
    public double Norm1() => Enumerable.Range(0, Columns).Max(j => Enumerable.Range(0, Rows).Sum(i => Math.Abs(this[i, j])));
    public double NormInfinity() => Enumerable.Range(0, Rows).Max(i => Enumerable.Range(0, Columns).Sum(j => Math.Abs(this[i, j])));

    public LinearOutcome<DenseMatrix> Power(int exponent)
    {
        if (!IsSquare) return LinearOutcome<DenseMatrix>.Fail(LinearStatus.NotSquare, "power", "Only square matrices have powers.");
        if (Math.Abs((long)exponent) > 4096) return LinearOutcome<DenseMatrix>.Fail(LinearStatus.ResourceLimit, "power", "The exponent is larger than the supported bound of 4096.");
        var baseMatrix = this;
        if (exponent < 0)
        {
            var inverse = Inverse();
            if (!inverse.IsOk) return LinearOutcome<DenseMatrix>.Fail(inverse.Status, "power", "A negative power needs an invertible matrix.");
            baseMatrix = inverse.Value!;
            exponent = -exponent;
        }
        var result = Identity(Rows);
        var factor = baseMatrix;
        while (exponent > 0)
        {
            if ((exponent & 1) == 1) result *= factor;
            exponent >>= 1;
            if (exponent > 0) factor *= factor;
        }
        return LinearOutcome<DenseMatrix>.Ok(result, "exponentiation-by-squaring", LinearExactness.Numerical);
    }

    // ---- LU ---------------------------------------------------------------------------------------------------------------------------------------

    /// <summary>PA = LU with partial pivoting (largest magnitude in the column). The factorization remembers the revision of its source.</summary>
    public sealed record Lu(DenseMatrix L, DenseMatrix U, ImmutableArray<int> Permutation, int Sign, long SourceRevision, double SmallestPivot, double LargestPivot)
    {
        public LinearOutcome<double[]> Solve(DenseMatrix source, IReadOnlyList<double> b)
        {
            if (source.Revision != SourceRevision) return LinearOutcome<double[]>.Fail(LinearStatus.InvalidArgument, "lu-solve", "The factorization belongs to a different matrix revision and cannot be reused.");
            var n = L.Rows;
            if (b.Count != n) return LinearOutcome<double[]>.Fail(LinearStatus.DimensionMismatch, "lu-solve", "The right-hand side length does not match.");
            var y = new double[n];
            for (var i = 0; i < n; i++)
            {
                var sum = b[Permutation[i]];
                for (var j = 0; j < i; j++) sum -= L[i, j] * y[j];
                y[i] = sum;
            }
            var x = new double[n];
            for (var i = n - 1; i >= 0; i--)
            {
                var sum = y[i];
                for (var j = i + 1; j < n; j++) sum -= U[i, j] * x[j];
                x[i] = sum / U[i, i];
            }
            var residual = Residual(source, x, b);
            return LinearOutcome<double[]>.Ok(x, "lu-partial-pivoting", LinearExactness.Numerical, residual);
        }

        /// <summary>The determinant read from the factors without refactoring: sign times the product of the pivots.</summary>
        public double Determinant()
        {
            // the pivots are multiplied as a mantissa and a binary exponent, so an intermediate product beyond the double range
            // (diag(1e200, 1e200, 1e-250, 1e-250)) does not turn a representable determinant into infinity or zero
            double mantissa = Sign;
            var exponent = 0;
            for (var i = 0; i < U.Rows; i++)
            {
                var pivot = U[i, i];
                if (pivot == 0 || !double.IsFinite(pivot)) return Sign * Enumerable.Range(0, U.Rows).Aggregate(1.0, (p, k) => p * U[k, k]);
                var e = Math.ILogB(pivot);
                mantissa *= Math.ScaleB(pivot, -e);
                exponent += e;
                var me = Math.ILogB(mantissa);
                mantissa = Math.ScaleB(mantissa, -me);
                exponent += me;
            }
            return Math.ScaleB(mantissa, exponent);
        }

        public double LogAbsDeterminant() => Enumerable.Range(0, U.Rows).Sum(i => Math.Log(Math.Abs(U[i, i])));
    }

    public static double Residual(DenseMatrix a, IReadOnlyList<double> x, IReadOnlyList<double> b)
    {
        var ax = a.Multiply(x);
        return ScaledEuclideanNorm(ax.Zip(b, static (p, q) => p - q).ToArray());
    }

    public LinearOutcome<Lu> LuDecomposition(LinearTolerance? tolerance = null)
    {
        tolerance ??= LinearTolerance.Standard;
        if (!IsSquare) return LinearOutcome<Lu>.Fail(LinearStatus.NotSquare, "lu", "LU factorization here is for square matrices.");
        var n = Rows;
        var u = ToArrays();
        var l = new double[n][];
        for (var i = 0; i < n; i++) l[i] = new double[n];
        var perm = Enumerable.Range(0, n).ToArray();
        var sign = 1;
        // singularity is judged against the size of the pivot row's own entries, so scaling a row or column (diag(1e-9, 1, 1e9)) cannot make a nonsingular matrix look singular
        var rowScale = u.Select(static r => r.Max(Math.Abs)).ToArray();
        var smallest = double.PositiveInfinity;
        var largest = 0.0;
        for (var k = 0; k < n; k++)
        {
            var pivot = k;
            for (var r = k + 1; r < n; r++) if (Math.Abs(u[r][k]) > Math.Abs(u[pivot][k])) pivot = r;
            var threshold = tolerance.Threshold(rowScale[pivot]) * n;
            if (Math.Abs(u[pivot][k]) <= threshold)
                return new(LinearStatus.Singular, null, "lu", LinearExactness.NotProduced, double.NaN, $"The pivot in column {k + 1} is {u[pivot][k]:G3}, below the singularity threshold {threshold:G3} for its row (tolerance {tolerance}); a tighter tolerance accepts a smaller pivot.", tolerance);
            if (pivot != k)
            {
                (u[k], u[pivot]) = (u[pivot], u[k]);
                (l[k], l[pivot]) = (l[pivot], l[k]);
                (perm[k], perm[pivot]) = (perm[pivot], perm[k]);
                (rowScale[k], rowScale[pivot]) = (rowScale[pivot], rowScale[k]);
                sign = -sign;
            }
            smallest = Math.Min(smallest, Math.Abs(u[k][k]));
            largest = Math.Max(largest, Math.Abs(u[k][k]));
            for (var r = k + 1; r < n; r++)
            {
                var multiplier = u[r][k] / u[k][k];
                l[r][k] = multiplier;
                for (var c = k; c < n; c++) u[r][c] -= multiplier * u[k][c];
            }
        }
        for (var i = 0; i < n; i++) l[i][i] = 1;
        return LinearOutcome<Lu>.Ok(new(FromRows(l), FromRows(u), [.. perm], sign, Revision, smallest, largest), "lu-partial-pivoting", LinearExactness.Numerical, 0, tolerance);
    }

    public LinearOutcome<double> Determinant()
    {
        if (!IsSquare) return LinearOutcome<double>.Fail(LinearStatus.NotSquare, "determinant", "The determinant is defined only for square matrices.");
        var lu = LuDecomposition(new(0, 0));
        // an exactly zero pivot is the only singular verdict here; tiny pivots still give a determinant near zero
        if (lu.Status == LinearStatus.Singular) return LinearOutcome<double>.Ok(0, "lu-partial-pivoting", LinearExactness.Numerical);
        return LinearOutcome<double>.Ok(lu.Value!.Determinant(), "lu-partial-pivoting", LinearExactness.Numerical);
    }

    /// <summary>The note attached to a solve whose pivots span many orders of magnitude, so its digits are fewer than the residual alone suggests.</summary>
    private static string? ConditioningNote(Lu lu)
        => lu.LargestPivot / lu.SmallestPivot is var ratio && ratio > 1e8
            ? $"The pivots span a ratio of {ratio:G3}, so the matrix is ill-conditioned and about {Math.Log10(ratio):F0} digits of the answer may be lost; check the residual."
            : null;

    public LinearOutcome<double[]> Solve(IReadOnlyList<double> b, LinearTolerance? tolerance = null)
    {
        var lu = LuDecomposition(tolerance ?? LinearTolerance.PrecisionFloor);
        if (lu.IsOk && lu.Value!.Solve(this, b) is { IsOk: true } solved) return solved with { Diagnostic = ConditioningNote(lu.Value) };
        return lu.IsOk ? lu.Value!.Solve(this, b) : new(lu.Status, null, "solve", LinearExactness.NotProduced, double.NaN, lu.Diagnostic ?? "factorization failed", lu.Tolerance);
    }

    /// <summary>Solves AX = B for several right-hand sides with one factorization, keeping each column's position.</summary>
    public LinearOutcome<DenseMatrix> SolveMany(DenseMatrix b, LinearTolerance? tolerance = null)
    {
        var lu = LuDecomposition(tolerance ??= LinearTolerance.PrecisionFloor);
        if (!lu.IsOk) return new(lu.Status, null, "solve-many", LinearExactness.NotProduced, double.NaN, lu.Diagnostic ?? "factorization failed", lu.Tolerance);
        var columns = new List<double[]>();
        double worst = 0;
        for (var c = 0; c < b.Columns; c++)
        {
            var solved = lu.Value!.Solve(this, b.Column(c));
            if (!solved.IsOk) return LinearOutcome<DenseMatrix>.Fail(solved.Status, "solve-many", solved.Diagnostic ?? "");
            columns.Add(solved.Value!);
            worst = Math.Max(worst, solved.Residual);
        }
        return LinearOutcome<DenseMatrix>.Ok(FromColumns(columns), "lu-partial-pivoting", LinearExactness.Numerical, worst, tolerance) with { Diagnostic = ConditioningNote(lu.Value!) };
    }

    public LinearOutcome<DenseMatrix> Inverse(LinearTolerance? tolerance = null)
    {
        if (!IsSquare) return LinearOutcome<DenseMatrix>.Fail(LinearStatus.NotSquare, "inverse", "Only square matrices have inverses.");
        var solved = SolveMany(Identity(Rows), tolerance);
        if (!solved.IsOk) return LinearOutcome<DenseMatrix>.Fail(solved.Status, "inverse", solved.Diagnostic ?? "The matrix is singular.");
        var residual = (this * solved.Value! - Identity(Rows)).FrobeniusNorm();
        return LinearOutcome<DenseMatrix>.Ok(solved.Value!, "lu-partial-pivoting", LinearExactness.Numerical, residual, tolerance) with { Diagnostic = solved.Diagnostic };
    }

    // ---- QR ---------------------------------------------------------------------------------------------------------------------------------------

    public sealed record Qr(DenseMatrix Q, DenseMatrix R, bool Economy, long SourceRevision);

    /// <summary>Householder QR. Full form gives Q as m x m and R as m x n; economy form gives Q as m x k and R as k x n with k = min(m, n).</summary>
    public LinearOutcome<Qr> QrDecomposition(bool economy = false)
    {
        var m = Rows;
        var n = Columns;
        var r = ToArrays();
        var q = Identity(m).ToArrays();
        for (var k = 0; k < Math.Min(m - 1, n); k++)
        {
            // the column is divided by its largest entry before the reflector is formed, so no squared entry or reflector component can overflow;
            // a Householder reflector depends only on the direction of its vector, so the scaled vector gives the same transformation
            var columnScale = Enumerable.Range(k, m - k).Max(i => Math.Abs(r[i][k]));
            if (columnScale == 0) continue;
            var scaled = new double[m];
            for (var i = k; i < m; i++) scaled[i] = r[i][k] / columnScale;
            var norm = Math.Sqrt(Enumerable.Range(k, m - k).Sum(i => scaled[i] * scaled[i]));
            var alpha = scaled[k] > 0 ? -norm : norm;
            var v = new double[m];
            for (var i = k; i < m; i++) v[i] = scaled[i];
            v[k] -= alpha;
            var vnorm2 = v.Sum(static x => x * x);
            if (vnorm2 == 0) continue;
            for (var j = 0; j < n; j++)
            {
                var dot = 0.0;
                for (var i = k; i < m; i++) dot += v[i] * r[i][j];
                var factor = 2 * dot / vnorm2;
                for (var i = k; i < m; i++) r[i][j] -= factor * v[i];
            }
            for (var i = 0; i < m; i++)
            {
                var dot = 0.0;
                for (var j = k; j < m; j++) dot += q[i][j] * v[j];
                var factor = 2 * dot / vnorm2;
                for (var j = k; j < m; j++) q[i][j] -= factor * v[j];
            }
        }
        for (var i = 0; i < m; i++) for (var j = 0; j < Math.Min(i, n); j++) r[i][j] = 0;
        var qm = FromRows(q);
        var rm = FromRows(r);
        if (economy && m > n)
        {
            qm = new(m, n, Enumerable.Range(0, m).SelectMany(i => Enumerable.Range(0, n).Select(j => qm[i, j])));
            rm = new(n, n, Enumerable.Range(0, n).SelectMany(i => Enumerable.Range(0, n).Select(j => rm[i, j])));
        }
        return LinearOutcome<Qr>.Ok(new(qm, rm, economy, Revision), "householder", LinearExactness.Numerical);
    }

    // ---- Cholesky ---------------------------------------------------------------------------------------------------------------------------------

    public LinearOutcome<DenseMatrix> Cholesky(LinearTolerance? tolerance = null)
    {
        tolerance ??= LinearTolerance.Standard;
        if (!IsSquare) return LinearOutcome<DenseMatrix>.Fail(LinearStatus.NotSquare, "cholesky", "Cholesky needs a square matrix.");
        var scale = _data.Max(Math.Abs);
        if (!IsSymmetric(tolerance)) return LinearOutcome<DenseMatrix>.Fail(LinearStatus.NotPositiveDefinite, "cholesky", "The matrix is not symmetric within the tolerance, so Cholesky does not apply.");
        var n = Rows;
        var l = new double[n][];
        for (var i = 0; i < n; i++) l[i] = new double[n];
        for (var j = 0; j < n; j++)
        {
            var d = this[j, j];
            for (var k = 0; k < j; k++) d -= l[j][k] * l[j][k];
            if (d <= tolerance.Threshold(scale))
                return new(LinearStatus.NotPositiveDefinite, null, "cholesky", LinearExactness.NotProduced, double.NaN, $"The pivot in row {j + 1} is {d:G3}: the matrix is not positive definite within the tolerance.", tolerance);
            l[j][j] = Math.Sqrt(d);
            for (var i = j + 1; i < n; i++)
            {
                var s = this[i, j];
                for (var k = 0; k < j; k++) s -= l[i][k] * l[j][k];
                l[i][j] = s / l[j][j];
            }
        }
        return LinearOutcome<DenseMatrix>.Ok(FromRows(l), "cholesky", LinearExactness.Numerical, 0, tolerance);
    }

    public bool IsSymmetric(LinearTolerance? tolerance = null)
    {
        tolerance ??= LinearTolerance.Standard;
        if (!IsSquare) return false;
        var scale = _data.Max(Math.Abs);
        for (var i = 0; i < Rows; i++) for (var j = i + 1; j < Columns; j++) if (Math.Abs(this[i, j] - this[j, i]) > tolerance.Threshold(scale)) return false;
        return true;
    }

    // ---- Gram-Schmidt ---------------------------------------------------------------------------------------------------------------------------

    /// <summary>Modified Gram-Schmidt on the columns. Columns whose remaining length falls below the tolerance are reported as dependent and left out of Q.</summary>
    public (DenseMatrix? Q, ImmutableArray<int> DependentColumns) GramSchmidt(LinearTolerance? tolerance = null)
    {
        tolerance ??= LinearTolerance.Standard;
        var vectors = Enumerable.Range(0, Columns).Select(Column).ToList();
        var basis = new List<double[]>();
        var dependent = new List<int>();
        var scale = _data.Max(Math.Abs);
        for (var k = 0; k < vectors.Count; k++)
        {
            var v = vectors[k];
            foreach (var b in basis)
            {
                var dot = v.Zip(b, static (x, y) => x * y).Sum();
                for (var i = 0; i < v.Length; i++) v[i] -= dot * b[i];
            }
            var norm = Math.Sqrt(v.Sum(static x => x * x));
            if (norm <= tolerance.Threshold(scale) * Rows) { dependent.Add(k); continue; }
            basis.Add(v.Select(x => x / norm).ToArray());
        }
        return (basis.Count == 0 ? null : FromColumns(basis), [.. dependent]);
    }
}
