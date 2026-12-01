using System.Collections.Immutable;
using System.Numerics;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>A = Q T Q^H with Q unitary and T upper triangular; the diagonal of T holds the eigenvalues.</summary>
public sealed record ComplexSchur(ComplexDenseMatrix Q, ComplexDenseMatrix T);

/// <summary>Eigenvalues (real, ascending) and orthonormal eigenvectors (columns) of a Hermitian matrix.</summary>
public sealed record HermitianEigen(double[] Values, ComplexDenseMatrix Vectors);

/// <summary>
/// A dense complex matrix in double precision, with the operations the verified complex paths need: product, conjugate transpose, determinant by LU with
/// partial pivoting on the modulus, the Schur form, the Hermitian eigenproblem and the structural property analysis.
/// </summary>
public sealed class ComplexDenseMatrix
{
    private readonly Complex[,] _data;

    public ComplexDenseMatrix(Complex[,] data)
    {
        _data = (Complex[,])data.Clone();
    }

    public int Rows => _data.GetLength(0);
    public int Columns => _data.GetLength(1);
    public bool IsSquare => Rows == Columns;

    public Complex this[int row, int column]
    {
        get => _data[row, column];
        internal set => _data[row, column] = value;
    }

    public static ComplexDenseMatrix FromRows(Complex[][] rows)
    {
        var columns = rows.Length == 0 ? 0 : rows[0].Length;
        if (rows.Any(r => r.Length != columns)) throw new ArgumentException("Every row needs the same number of entries.");
        var data = new Complex[rows.Length, columns];
        for (var i = 0; i < rows.Length; i++) for (var j = 0; j < columns; j++) data[i, j] = rows[i][j];
        return new(data);
    }

    public static ComplexDenseMatrix Identity(int n)
    {
        var data = new Complex[n, n];
        for (var i = 0; i < n; i++) data[i, i] = Complex.One;
        return new(data);
    }

    public static ComplexDenseMatrix FromReal(DenseMatrix matrix)
    {
        var data = new Complex[matrix.Rows, matrix.Columns];
        for (var i = 0; i < matrix.Rows; i++) for (var j = 0; j < matrix.Columns; j++) data[i, j] = matrix[i, j];
        return new(data);
    }

    public Complex[,] ToArray() => (Complex[,])_data.Clone();

    public ComplexDenseMatrix ConjugateTranspose()
    {
        var data = new Complex[Columns, Rows];
        for (var i = 0; i < Rows; i++) for (var j = 0; j < Columns; j++) data[j, i] = Complex.Conjugate(_data[i, j]);
        return new(data);
    }

    public static ComplexDenseMatrix operator *(ComplexDenseMatrix a, ComplexDenseMatrix b)
    {
        if (a.Columns != b.Rows) throw new ArgumentException("The inner dimensions must agree.");
        var data = new Complex[a.Rows, b.Columns];
        for (var i = 0; i < a.Rows; i++)
            for (var k = 0; k < a.Columns; k++)
            {
                var x = a._data[i, k];
                if (x == Complex.Zero) continue;
                for (var j = 0; j < b.Columns; j++) data[i, j] += x * b._data[k, j];
            }
        return new(data);
    }

    public static ComplexDenseMatrix operator -(ComplexDenseMatrix a, ComplexDenseMatrix b)
    {
        if (a.Rows != b.Rows || a.Columns != b.Columns) throw new ArgumentException("The dimensions must agree.");
        var data = new Complex[a.Rows, a.Columns];
        for (var i = 0; i < a.Rows; i++) for (var j = 0; j < a.Columns; j++) data[i, j] = a._data[i, j] - b._data[i, j];
        return new(data);
    }

    public double FrobeniusNorm()
    {
        double sum = 0;
        foreach (var v in _data) sum += v.Real * v.Real + v.Imaginary * v.Imaginary;
        return Math.Sqrt(sum);
    }

    /// <summary>The determinant by LU with partial pivoting on the modulus. An exactly zero pivot column gives the determinant zero.</summary>
    public LinearOutcome<Complex> Determinant()
    {
        if (!IsSquare) return LinearOutcome<Complex>.Fail(LinearStatus.NotSquare, "complex-lu", "The determinant is defined only for square matrices.");
        var n = Rows;
        if (n == 0) return LinearOutcome<Complex>.Ok(Complex.One, "complex-lu", LinearExactness.Numerical);
        var u = ToArray();
        var determinant = Complex.One;
        for (var k = 0; k < n; k++)
        {
            var pivot = k;
            for (var r = k + 1; r < n; r++) if (Complex.Abs(u[r, k]) > Complex.Abs(u[pivot, k])) pivot = r;
            if (u[pivot, k] == Complex.Zero) return LinearOutcome<Complex>.Ok(Complex.Zero, "complex-lu", LinearExactness.Numerical);
            if (pivot != k)
            {
                for (var c = 0; c < n; c++) (u[k, c], u[pivot, c]) = (u[pivot, c], u[k, c]);
                determinant = -determinant;
            }
            determinant *= u[k, k];
            for (var r = k + 1; r < n; r++)
            {
                var multiplier = u[r, k] / u[k, k];
                if (multiplier == Complex.Zero) continue;
                for (var c = k; c < n; c++) u[r, c] -= multiplier * u[k, c];
            }
        }
        return LinearOutcome<Complex>.Ok(determinant, "complex-lu", LinearExactness.Numerical);
    }

    public LinearOutcome<ComplexSchur> Schur() => DenseSpectral.SchurOf(_data);

    public bool IsHermitian(LinearTolerance? tolerance = null)
    {
        if (!IsSquare) return false;
        var threshold = (tolerance ?? LinearTolerance.Standard).Threshold(Math.Max(FrobeniusNorm(), 1e-300));
        for (var i = 0; i < Rows; i++) for (var j = i; j < Columns; j++) if (Complex.Abs(_data[i, j] - Complex.Conjugate(_data[j, i])) > threshold) return false;
        return true;
    }

    /// <summary>The eigenvalues and an orthonormal eigenbasis of a Hermitian matrix, from its Schur form (which is diagonal for a normal matrix).</summary>
    public LinearOutcome<HermitianEigen> HermitianEigenSystem(LinearTolerance? tolerance = null)
    {
        tolerance ??= LinearTolerance.Standard;
        if (!IsSquare) return LinearOutcome<HermitianEigen>.Fail(LinearStatus.NotSquare, "hermitian-schur", "Eigenvalues need a square matrix.");
        if (!IsHermitian(tolerance)) return LinearOutcome<HermitianEigen>.Fail(LinearStatus.InvalidArgument, "hermitian-schur", "The matrix is not Hermitian within the tolerance.");
        var schur = Schur();
        if (!schur.IsOk) return LinearOutcome<HermitianEigen>.Fail(schur.Status, "hermitian-schur", schur.Diagnostic ?? "");
        var n = Rows;
        var order = Enumerable.Range(0, n).OrderBy(i => schur.Value!.T[i, i].Real).ToArray();
        var values = order.Select(i => schur.Value!.T[i, i].Real).ToArray();
        var vectors = new Complex[n, n];
        for (var j = 0; j < n; j++) for (var i = 0; i < n; i++) vectors[i, j] = schur.Value!.Q[i, order[j]];
        var vm = new ComplexDenseMatrix(vectors);
        var diagonal = new Complex[n, n];
        for (var i = 0; i < n; i++) diagonal[i, i] = values[i];
        var residual = (this * vm - vm * new ComplexDenseMatrix(diagonal)).FrobeniusNorm();
        return LinearOutcome<HermitianEigen>.Ok(new(values, vm), "hermitian-schur", LinearExactness.Numerical, residual, tolerance);
    }

    /// <summary>Structural properties of a complex matrix, each Verified, Disproven or Unknown within the tolerance.</summary>
    public MatrixPropertyReport AnalyzeProperties(LinearTolerance? tolerance = null)
    {
        tolerance ??= LinearTolerance.Standard;
        var scale = Math.Max(FrobeniusNorm(), 1e-300);
        var threshold = tolerance.Threshold(scale);
        var properties = ImmutableDictionary.CreateBuilder<string, PropertyStatus>();
        PropertyStatus Of(bool value) => value ? PropertyStatus.Verified : PropertyStatus.Disproven;
        properties["square"] = Of(IsSquare);
        if (IsSquare)
        {
            var n = Rows;
            bool All(Func<int, int, bool> condition) { for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) if (!condition(i, j)) return false; return true; }
            properties["diagonal"] = Of(All((i, j) => i == j || Complex.Abs(_data[i, j]) <= threshold));
            properties["upper-triangular"] = Of(All((i, j) => i <= j || Complex.Abs(_data[i, j]) <= threshold));
            properties["lower-triangular"] = Of(All((i, j) => i >= j || Complex.Abs(_data[i, j]) <= threshold));
            properties["symmetric"] = Of(All((i, j) => Complex.Abs(_data[i, j] - _data[j, i]) <= threshold));
            properties["hermitian"] = Of(All((i, j) => Complex.Abs(_data[i, j] - Complex.Conjugate(_data[j, i])) <= threshold));
            properties["skew-hermitian"] = Of(All((i, j) => Complex.Abs(_data[i, j] + Complex.Conjugate(_data[j, i])) <= threshold));
            var h = ConjugateTranspose();
            properties["unitary"] = Of((h * this - Identity(n)).FrobeniusNorm() <= threshold * n);
            properties["normal"] = Of((h * this - this * h).FrobeniusNorm() <= threshold * n);
            var smallest = SmallestPivotModulus();
            properties["singular"] = smallest == 0 ? PropertyStatus.Verified : smallest > 1e3 * threshold ? PropertyStatus.Disproven : PropertyStatus.Unknown;
            if (properties["hermitian"] == PropertyStatus.Verified)
            {
                var eigen = HermitianEigenSystem(tolerance);
                properties["positive-definite"] = !eigen.IsOk ? PropertyStatus.Unknown
                    : eigen.Value!.Values.Min() > threshold ? PropertyStatus.Verified
                    : eigen.Value.Values.Min() < -threshold ? PropertyStatus.Disproven : PropertyStatus.Unknown;
            }
            else properties["positive-definite"] = PropertyStatus.Disproven;
        }
        return new(properties.ToImmutable(), tolerance, LinearExactness.Numerical);
    }

    private double SmallestPivotModulus()
    {
        var n = Rows;
        var u = ToArray();
        var smallest = double.PositiveInfinity;
        for (var k = 0; k < n; k++)
        {
            var pivot = k;
            for (var r = k + 1; r < n; r++) if (Complex.Abs(u[r, k]) > Complex.Abs(u[pivot, k])) pivot = r;
            if (u[pivot, k] == Complex.Zero) return 0;
            if (pivot != k) for (var c = 0; c < n; c++) (u[k, c], u[pivot, c]) = (u[pivot, c], u[k, c]);
            smallest = Math.Min(smallest, Complex.Abs(u[k, k]));
            for (var r = k + 1; r < n; r++)
            {
                var m = u[r, k] / u[k, k];
                for (var c = k; c < n; c++) u[r, c] -= m * u[k, c];
            }
        }
        return smallest;
    }
}
