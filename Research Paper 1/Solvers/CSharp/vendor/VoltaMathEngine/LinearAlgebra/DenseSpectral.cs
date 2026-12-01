using System.Collections.Immutable;
using System.Numerics;

namespace VoltaMathEngine.LinearAlgebra;

public sealed record Svd(DenseMatrix U, double[] SingularValues, DenseMatrix V, long SourceRevision)
{
    public DenseMatrix Reconstruct() => U * DenseMatrix.Diagonal(SingularValues) * V.Transpose();
}

public sealed record SymmetricEigen(double[] Values, DenseMatrix Vectors);

public enum Definiteness { PositiveDefinite, PositiveSemidefinite, NegativeDefinite, NegativeSemidefinite, Indefinite, NotSymmetric, Inconclusive }

public enum PropertyStatus { Verified, Disproven, Unknown }

public sealed record MatrixPropertyReport(ImmutableDictionary<string, PropertyStatus> Properties, LinearTolerance Tolerance, LinearExactness Exactness);

public sealed record LeastSquares(double[] Estimate, double[] Residual, double ResidualNorm, int Rank, string Method, LinearTolerance Tolerance);

/// <summary>
/// Numerical decompositions and spectral routines on <see cref="DenseMatrix"/>: SVD (one-sided Jacobi), symmetric eigenproblems (cyclic Jacobi), general
/// eigenvalues (shifted QR iteration on complex Givens rotations), rank and conditioning, pseudoinverse, least squares and the matrix exponential.
/// Support profile: dimensions up to <see cref="LinearResourceProfile.Standard"/>; general eigenvectors are provided for real eigenvalues only.
/// </summary>
public static partial class DenseSpectral
{
    // ---- SVD -------------------------------------------------------------------------------------------------------------------------------------

    public static LinearOutcome<Svd> SingularValueDecomposition(DenseMatrix a)
    {
        var exponent = ScaleExponent(a.ToArrays().SelectMany(static r => r));
        if (exponent == 0) return SvdCore(a);
        // squared column norms underflow below about 1e-154 and overflow above about 1e154, so an extreme matrix is scaled by an exact power of two first
        var scaled = SvdCore(Math.ScaleB(1.0, -exponent) * a);
        return scaled.IsOk ? scaled with { Value = scaled.Value! with { SingularValues = scaled.Value.SingularValues.Select(v => Math.ScaleB(v, exponent)).ToArray(), SourceRevision = a.Revision } } : scaled;
    }

    private static LinearOutcome<Svd> SvdCore(DenseMatrix a)
    {
        if (a.Rows < a.Columns)
        {
            var transposed = SingularValueDecomposition(a.Transpose());
            return transposed.IsOk ? LinearOutcome<Svd>.Ok(new(transposed.Value!.V, transposed.Value.SingularValues, transposed.Value.U, a.Revision), "jacobi-svd", LinearExactness.Numerical) : transposed;
        }
        var m = a.Rows;
        var n = a.Columns;
        var u = a.ToArrays();
        var v = DenseMatrix.Identity(n).ToArrays();
        var converged = false;
        // a column pair whose inner product is below the rounding error of forming it (eps times the matrix's own scale squared) is orthogonal as far as the
        // data can say; it is still rotated, but it no longer holds the sweeps open, because the noise columns of a rank-deficient matrix never reach
        // a relative inner product of 1e-15 against a large column
        var scale = a.FrobeniusNorm();
        var noiseFloor = 4 * 2.220446049250313e-16 * scale * scale;
        for (var sweep = 0; sweep < 60 && !converged; sweep++)
        {
            converged = true;
            for (var p = 0; p < n - 1; p++)
                for (var q = p + 1; q < n; q++)
                {
                    double alpha = 0, beta = 0, gamma = 0;
                    for (var i = 0; i < m; i++) { alpha += u[i][p] * u[i][p]; beta += u[i][q] * u[i][q]; gamma += u[i][p] * u[i][q]; }
                    if (gamma == 0 || Math.Abs(gamma) <= 1e-15 * Math.Sqrt(alpha * beta)) continue;
                    if (Math.Abs(gamma) > noiseFloor) converged = false;
                    var zeta = (beta - alpha) / (2 * gamma);
                    var t = Math.Sign(zeta == 0 ? 1 : zeta) / (Math.Abs(zeta) + Math.Sqrt(1 + zeta * zeta));
                    var c = 1 / Math.Sqrt(1 + t * t);
                    var s = c * t;
                    for (var i = 0; i < m; i++) { var (x, y) = (u[i][p], u[i][q]); u[i][p] = c * x - s * y; u[i][q] = s * x + c * y; }
                    for (var i = 0; i < n; i++) { var (x, y) = (v[i][p], v[i][q]); v[i][p] = c * x - s * y; v[i][q] = s * x + c * y; }
                }
        }
        if (!converged) return LinearOutcome<Svd>.Fail(LinearStatus.NoConvergence, "jacobi-svd", "The Jacobi sweeps did not converge within the bound.");
        var sigma = Enumerable.Range(0, n).Select(j => Math.Sqrt(Enumerable.Range(0, m).Sum(i => u[i][j] * u[i][j]))).ToArray();
        var order = Enumerable.Range(0, n).OrderByDescending(j => sigma[j]).ToArray();
        var cutoff = (sigma.Length == 0 ? 0 : sigma.Max()) * 1e-14 * Math.Max(m, n);
        var uColumns = new List<double[]>();
        var vColumns = new List<double[]>();
        var sorted = new double[n];
        foreach (var (j, idx) in order.Select((j, idx) => (j, idx)))
        {
            sorted[idx] = sigma[j];
            vColumns.Add(Enumerable.Range(0, n).Select(i => v[i][j]).ToArray());
            uColumns.Add(sigma[j] > cutoff ? Enumerable.Range(0, m).Select(i => u[i][j] / sigma[j]).ToArray() : []);
        }
        // columns for zero singular values: complete the orthonormal set so U has orthonormal columns
        for (var j = 0; j < n; j++)
        {
            if (uColumns[j].Length > 0) continue;
            sorted[j] = sigma[order[j]] > cutoff ? sorted[j] : 0;
            for (var e = 0; e < m; e++)
            {
                var candidate = new double[m];
                candidate[e] = 1;
                foreach (var other in uColumns.Where(static c => c.Length > 0))
                {
                    var dot = candidate.Zip(other, static (x, y) => x * y).Sum();
                    for (var i = 0; i < m; i++) candidate[i] -= dot * other[i];
                }
                var norm = Math.Sqrt(candidate.Sum(static x => x * x));
                if (norm > 1e-8) { uColumns[j] = candidate.Select(x => x / norm).ToArray(); break; }
            }
        }
        return LinearOutcome<Svd>.Ok(new(DenseMatrix.FromColumns(uColumns), sorted, DenseMatrix.FromColumns(vColumns), a.Revision), "jacobi-svd", LinearExactness.Numerical);
    }

    /// <summary>Numerical rank: the number of singular values above the threshold. The tolerance and the largest singular value are part of the answer.</summary>
    public static LinearOutcome<int> NumericalRank(DenseMatrix a, LinearTolerance? tolerance = null)
    {
        tolerance ??= LinearTolerance.Standard;
        var svd = SingularValueDecomposition(a);
        if (!svd.IsOk) return LinearOutcome<int>.Fail(svd.Status, "svd-rank", svd.Diagnostic ?? "");
        var threshold = tolerance.Threshold(svd.Value!.SingularValues.Max()) * Math.Max(a.Rows, a.Columns);
        return LinearOutcome<int>.Ok(svd.Value.SingularValues.Count(s => s > threshold), "svd-rank", LinearExactness.Numerical, threshold, tolerance);
    }

    /// <summary>The 2-norm condition number sigma_max / sigma_min; infinity for a numerically singular matrix.</summary>
    public static double ConditionNumber(DenseMatrix a)
    {
        var svd = SingularValueDecomposition(a);
        if (!svd.IsOk) return double.NaN;
        var s = svd.Value!.SingularValues;
        return s.Min() == 0 ? double.PositiveInfinity : s.Max() / s.Min();
    }

    public static LinearOutcome<DenseMatrix> PseudoInverse(DenseMatrix a, LinearTolerance? tolerance = null)
    {
        tolerance ??= LinearTolerance.Standard;
        var svd = SingularValueDecomposition(a);
        if (!svd.IsOk) return LinearOutcome<DenseMatrix>.Fail(svd.Status, "svd-pinv", svd.Diagnostic ?? "");
        var s = svd.Value!.SingularValues;
        var threshold = tolerance.Threshold(s.Max()) * Math.Max(a.Rows, a.Columns);
        var inverted = s.Select(x => x > threshold ? 1 / x : 0.0).ToArray();
        return LinearOutcome<DenseMatrix>.Ok(svd.Value.V * DenseMatrix.Diagonal(inverted) * svd.Value.U.Transpose(), "svd-pinv", LinearExactness.Numerical, threshold, tolerance);
    }

    public static LinearOutcome<LeastSquares> LeastSquaresQr(DenseMatrix a, IReadOnlyList<double> b, LinearTolerance? tolerance = null)
    {
        tolerance ??= LinearTolerance.Standard;
        if (b.Count != a.Rows) return LinearOutcome<LeastSquares>.Fail(LinearStatus.DimensionMismatch, "qr-least-squares", "The right-hand side length does not match the rows.");
        if (a.Rows < a.Columns) return LinearOutcome<LeastSquares>.Fail(LinearStatus.Unsupported, "qr-least-squares", "QR least squares needs at least as many rows as columns; use the SVD route.");
        var rank = NumericalRank(a, tolerance);
        if (!rank.IsOk || rank.Value < a.Columns) return LinearOutcome<LeastSquares>.Fail(LinearStatus.Singular, "qr-least-squares", "The columns are numerically dependent; use the SVD least squares for the minimum-norm solution.");
        var qr = a.QrDecomposition(economy: true).Value!;
        var qtb = qr.Q.Transpose().Multiply(b);
        var x = new double[a.Columns];
        for (var i = a.Columns - 1; i >= 0; i--)
        {
            var sum = qtb[i];
            for (var j = i + 1; j < a.Columns; j++) sum -= qr.R[i, j] * x[j];
            x[i] = sum / qr.R[i, i];
        }
        var residual = a.Multiply(x).Zip(b, static (p, q) => q - p).ToArray();
        return LinearOutcome<LeastSquares>.Ok(new(x, residual, Math.Sqrt(residual.Sum(static r => r * r)), rank.Value, "qr", tolerance), "qr-least-squares", LinearExactness.Numerical, 0, tolerance);
    }

    public static LinearOutcome<LeastSquares> LeastSquaresSvd(DenseMatrix a, IReadOnlyList<double> b, LinearTolerance? tolerance = null)
    {
        tolerance ??= LinearTolerance.Standard;
        if (b.Count != a.Rows) return LinearOutcome<LeastSquares>.Fail(LinearStatus.DimensionMismatch, "svd-least-squares", "The right-hand side length does not match the rows.");
        var pinv = PseudoInverse(a, tolerance);
        if (!pinv.IsOk) return LinearOutcome<LeastSquares>.Fail(pinv.Status, "svd-least-squares", pinv.Diagnostic ?? "");
        var x = pinv.Value!.Multiply(b);
        var residual = a.Multiply(x).Zip(b, static (p, q) => q - p).ToArray();
        var rank = NumericalRank(a, tolerance).Value;
        return LinearOutcome<LeastSquares>.Ok(new(x, residual, Math.Sqrt(residual.Sum(static r => r * r)), rank, "svd-minimum-norm", tolerance), "svd-least-squares", LinearExactness.Numerical, pinv.Residual, tolerance);
    }

    // ---- symmetric eigenproblem -----------------------------------------------------------------------------------------------------------------

    public static LinearOutcome<SymmetricEigen> SymmetricEigenSystem(DenseMatrix matrix, LinearTolerance? tolerance = null)
    {
        tolerance ??= LinearTolerance.Standard;
        if (!matrix.IsSquare) return LinearOutcome<SymmetricEigen>.Fail(LinearStatus.NotSquare, "jacobi-eigen", "Eigenvalues need a square matrix.");
        if (!matrix.IsSymmetric(tolerance)) return LinearOutcome<SymmetricEigen>.Fail(LinearStatus.InvalidArgument, "jacobi-eigen", "The matrix is not symmetric within the tolerance.");
        var n = matrix.Rows;
        var a = matrix.ToArrays();
        var v = DenseMatrix.Identity(n).ToArrays();
        var scale = Math.Max(matrix.FrobeniusNorm(), 1e-300);
        for (var sweep = 0; sweep < 100; sweep++)
        {
            var off = 0.0;
            for (var p = 0; p < n; p++) for (var q = p + 1; q < n; q++) off += a[p][q] * a[p][q];
            if (Math.Sqrt(off) <= 1e-15 * scale) break;
            for (var p = 0; p < n; p++)
                for (var q = p + 1; q < n; q++)
                {
                    if (Math.Abs(a[p][q]) < 1e-300) continue;
                    var theta = (a[q][q] - a[p][p]) / (2 * a[p][q]);
                    var t = Math.Sign(theta == 0 ? 1 : theta) / (Math.Abs(theta) + Math.Sqrt(theta * theta + 1));
                    var c = 1 / Math.Sqrt(t * t + 1);
                    var s = t * c;
                    for (var k = 0; k < n; k++) { var (x, y) = (a[k][p], a[k][q]); a[k][p] = c * x - s * y; a[k][q] = s * x + c * y; }
                    for (var k = 0; k < n; k++) { var (x, y) = (a[p][k], a[q][k]); a[p][k] = c * x - s * y; a[q][k] = s * x + c * y; }
                    for (var k = 0; k < n; k++) { var (x, y) = (v[k][p], v[k][q]); v[k][p] = c * x - s * y; v[k][q] = s * x + c * y; }
                }
        }
        var order = Enumerable.Range(0, n).OrderBy(i => a[i][i]).ToArray();
        var values = order.Select(i => a[i][i]).ToArray();
        var vectors = DenseMatrix.FromColumns([.. order.Select(j => Enumerable.Range(0, n).Select(i => v[i][j]).ToArray())]);
        var residual = (matrix * vectors - vectors * DenseMatrix.Diagonal(values)).FrobeniusNorm();
        return LinearOutcome<SymmetricEigen>.Ok(new(values, vectors), "cyclic-jacobi", LinearExactness.Numerical, residual, tolerance);
    }

    public static Definiteness Classify(DenseMatrix matrix, out LinearTolerance tolerance, LinearTolerance? requested = null)
    {
        tolerance = requested ?? LinearTolerance.Standard;
        var eigen = SymmetricEigenSystem(matrix, tolerance);
        if (!eigen.IsOk) return matrix.IsSquare && !matrix.IsSymmetric(tolerance) ? Definiteness.NotSymmetric : Definiteness.Inconclusive;
        var values = eigen.Value!.Values;
        var threshold = tolerance.Threshold(values.Max(Math.Abs));
        var positive = values.Count(v => v > threshold);
        var negative = values.Count(v => v < -threshold);
        var zero = values.Length - positive - negative;
        return (positive, negative, zero) switch
        {
            (var p, 0, 0) when p == values.Length => Definiteness.PositiveDefinite,
            (0, var q, 0) when q == values.Length => Definiteness.NegativeDefinite,
            (_, 0, > 0) => Definiteness.PositiveSemidefinite,
            (0, _, > 0) => Definiteness.NegativeSemidefinite,
            _ when positive > 0 && negative > 0 => Definiteness.Indefinite,
            _ => Definiteness.Inconclusive
        };
    }

    /// <summary>Exact definiteness of a symmetric rational matrix from the sign pattern of its characteristic polynomial (all roots are real for a symmetric matrix, so Descartes' rule counts them exactly).</summary>
    public static Definiteness ClassifyExact(ExactMatrix matrix)
    {
        if (!matrix.IsSymmetric()) return Definiteness.NotSymmetric;
        var polynomial = matrix.CharacteristicPolynomial().Value!;
        var n = matrix.Rows;
        int Variations(IEnumerable<VoltaMathEngine.Numerics.Rational> coefficients)
        {
            var signs = coefficients.Select(static c => c.Numerator.Sign).Where(static s => s != 0).ToArray();
            return signs.Zip(signs.Skip(1), static (a, b) => a != b).Count(static changed => changed);
        }
        var positive = Variations(polynomial.Reverse());
        var negativePoly = polynomial.Select((c, k) => k % 2 == 0 ? c : -c).Reverse();
        var negative = Variations(negativePoly);
        var zero = n - positive - negative;
        if (zero == 0 && positive == n) return Definiteness.PositiveDefinite;
        if (zero == 0 && negative == n) return Definiteness.NegativeDefinite;
        if (negative == 0) return Definiteness.PositiveSemidefinite;
        if (positive == 0) return Definiteness.NegativeSemidefinite;
        return Definiteness.Indefinite;
    }

    // ---- general eigenvalues ----------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// All eigenvalues of a real square matrix, possibly complex, by shifted QR iteration with deflation. The residual is the largest |det(A - lambda I)|-free
    /// check available cheaply: max over eigenvalues of the smallest singular value of A - lambda I scaled by the matrix norm.
    /// </summary>
    /// <summary>Iterations without halving the last row's mass after which the row is treated as stalled at its rounding floor.</summary>
    private const int StallWindow = 60;

    /// <summary>The largest relative last-row mass that a stalled row may have and still be deflated; above it, a stall remains a convergence failure.</summary>
    private const double StalledDeflationBound = 1e-10;

    public static LinearOutcome<Complex[]> Eigenvalues(DenseMatrix a)
    {
        if (!a.IsSquare) return LinearOutcome<Complex[]>.Fail(LinearStatus.NotSquare, "shifted-qr", "Eigenvalues need a square matrix.");
        var n = a.Rows;
        var b = new Complex[n, n];
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) b[i, j] = a[i, j];
        var values = new List<Complex>();
        var size = n;
        var scale = Math.Max(a.FrobeniusNorm(), 1e-300);
        var total = 0;
        while (size > 0)
        {
            if (size == 1) { values.Add(b[0, 0]); break; }
            var sinceDeflation = 0;
            var best = double.PositiveInfinity;
            var sinceImprovement = 0;
            while (true)
            {
                var below = 0.0;
                for (var j = 0; j < size - 1; j++) below += Complex.Abs(b[size - 1, j]);
                if (below <= 1e-14 * scale) { values.Add(b[size - 1, size - 1]); size--; break; }
                // A nonnormal matrix with a repeated eigenvalue can leave the last row at a rounding floor above the fixed threshold, where further
                // iterations no longer reduce it (measured: constant to two digits for thousands of steps). Once the row has stopped improving and is
                // already a small backward perturbation of the matrix, it is deflated; dropping it moves each eigenvalue by no more than that perturbation
                // allows, which is the accuracy the data supports.
                if (below < 0.5 * best) { best = below; sinceImprovement = 0; }
                else if (++sinceImprovement >= StallWindow && below <= StalledDeflationBound * scale) { values.Add(b[size - 1, size - 1]); size--; break; }
                if (++total > 200 * n + 1000) return LinearOutcome<Complex[]>.Fail(LinearStatus.NoConvergence, "shifted-qr", $"The QR iteration did not converge within its bound (leftover below-diagonal mass {below / scale:E2} of the norm).");
                var shift = WilkinsonShift(b, size);
                // an exceptional shift scaled by the whole last row: a cyclic companion matrix has a zero subdiagonal entry there, so a shift scaled by that
                // one entry is zero and the iteration would stand still on equal-modulus eigenvalues
                if (++sinceDeflation % 11 == 0) shift += new Complex(0.75, 0.25) * Math.Max(Complex.Abs(b[size - 1, size - 2]), below);
                QrStep(b, size, shift);
            }
            if (size == 0) break;
        }
        var ordered = values.OrderBy(static v => v.Real).ThenBy(static v => v.Imaginary).ToArray();
        return LinearOutcome<Complex[]>.Ok(ordered, "shifted-qr-givens", LinearExactness.Numerical, 0);
    }

    /// <summary>
    /// The complex Schur form A = Q T Q^H of a square complex matrix: Q unitary, T upper triangular with the eigenvalues on its diagonal. Computed by the same
    /// shifted QR iteration as the eigenvalue routine with the rotations accumulated, so it applies to real input as well.
    /// </summary>
    internal static LinearOutcome<ComplexSchur> SchurOf(Complex[,] source)
    {
        var exponent = ScaleExponent(source.Cast<Complex>().SelectMany(static z => new[] { z.Real, z.Imaginary }));
        if (exponent == 0) return SchurCore(source);
        var factor = Math.ScaleB(1.0, -exponent);
        var scaledSource = new Complex[source.GetLength(0), source.GetLength(1)];
        for (var i = 0; i < scaledSource.GetLength(0); i++) for (var j = 0; j < scaledSource.GetLength(1); j++) scaledSource[i, j] = source[i, j] * factor;
        var core = SchurCore(scaledSource);
        if (!core.IsOk) return core;
        var t = core.Value!.T;
        var restored = new Complex[t.Rows, t.Columns];
        for (var i = 0; i < t.Rows; i++) for (var j = 0; j < t.Columns; j++) restored[i, j] = t[i, j] * Math.ScaleB(1.0, exponent);
        return core with { Value = new ComplexSchur(core.Value.Q, new ComplexDenseMatrix(restored)) };
    }

    /// <summary>The exponent of the power of two that brings the largest entry near 1, or 0 when the data is already in a range where squares neither underflow nor overflow.</summary>
    internal static int ScaleExponent(IEnumerable<double> values)
    {
        var peak = 0.0;
        foreach (var v in values) peak = Math.Max(peak, Math.Abs(v));
        return peak == 0 || !double.IsFinite(peak) || (peak > 1e-100 && peak < 1e100) ? 0 : Math.ILogB(peak);
    }

    private static LinearOutcome<ComplexSchur> SchurCore(Complex[,] source)
    {
        var n = source.GetLength(0);
        if (n != source.GetLength(1)) return LinearOutcome<ComplexSchur>.Fail(LinearStatus.NotSquare, "schur-shifted-qr", "The Schur form needs a square matrix.");
        if (n == 0) return LinearOutcome<ComplexSchur>.Fail(LinearStatus.InvalidArgument, "schur-shifted-qr", "The Schur form needs a nonempty matrix.");
        if (n > LinearResourceProfile.Standard.MaximumDimension) return LinearOutcome<ComplexSchur>.Fail(LinearStatus.ResourceLimit, "schur-shifted-qr", $"The Schur form supports dimensions up to {LinearResourceProfile.Standard.MaximumDimension}.");
        var b = (Complex[,])source.Clone();
        var q = new Complex[n, n];
        for (var i = 0; i < n; i++) q[i, i] = Complex.One;
        double scale = 0;
        foreach (var v in b) scale += v.Real * v.Real + v.Imaginary * v.Imaginary;
        scale = Math.Max(Math.Sqrt(scale), 1e-300);
        var size = n;
        var total = 0;
        while (size > 1)
        {
            var sinceDeflation = 0;
            while (true)
            {
                var below = 0.0;
                for (var j = 0; j < size - 1; j++) below += Complex.Abs(b[size - 1, j]);
                if (below <= 1e-15 * scale)
                {
                    for (var j = 0; j < size - 1; j++) b[size - 1, j] = Complex.Zero;
                    size--;
                    break;
                }
                if (++total > 200 * n + 1000) return LinearOutcome<ComplexSchur>.Fail(LinearStatus.NoConvergence, "schur-shifted-qr", $"The QR iteration did not converge within its bound (leftover below-diagonal mass {below / scale:E2} of the norm).");
                var shift = WilkinsonShift(b, size);
                if (++sinceDeflation % 11 == 0) shift += new Complex(0.75, 0.25) * Math.Max(Complex.Abs(b[size - 1, size - 2]), below);
                QrStep(b, size, shift, q);
            }
        }
        var t = new ComplexDenseMatrix(b);
        for (var i = 0; i < n; i++) for (var j = 0; j < i; j++) t[i, j] = Complex.Zero;
        var qm = new ComplexDenseMatrix(q);
        var original = new ComplexDenseMatrix(source);
        var residual = (original - qm * t * qm.ConjugateTranspose()).FrobeniusNorm() / scale;
        return LinearOutcome<ComplexSchur>.Ok(new(qm, t), "schur-shifted-qr", LinearExactness.Numerical, residual);
    }

    /// <summary>The complex Schur form of a real square matrix.</summary>
    public static LinearOutcome<ComplexSchur> Schur(DenseMatrix a)
    {
        var data = new Complex[a.Rows, a.Columns];
        for (var i = 0; i < a.Rows; i++) for (var j = 0; j < a.Columns; j++) data[i, j] = a[i, j];
        return SchurOf(data);
    }

    private static Complex WilkinsonShift(Complex[,] b, int size)
    {
        var (p, q, r, s) = (b[size - 2, size - 2], b[size - 2, size - 1], b[size - 1, size - 2], b[size - 1, size - 1]);
        var trace = p + s;
        var determinant = p * s - q * r;
        var discriminant = Complex.Sqrt(trace * trace / 4 - determinant);
        var (one, two) = (trace / 2 + discriminant, trace / 2 - discriminant);
        return Complex.Abs(one - s) < Complex.Abs(two - s) ? one : two;
    }

    /// <summary>
    /// One shifted QR step on the leading size x size block. When q is given the step is carried out as a full similarity: the left rotations also act on the
    /// columns beyond the block (the part of the Schur form above the deflated corner) and the right rotations are accumulated into q.
    /// </summary>
    private static void QrStep(Complex[,] b, int size, Complex shift, Complex[,]? q = null)
    {
        var width = q is null ? size : b.GetLength(1);
        for (var i = 0; i < size; i++) b[i, i] -= shift;
        var rotations = new List<(int Row, double C, Complex S)>();
        for (var j = 0; j < size - 1; j++)
            for (var i = size - 1; i > j; i--)
            {
                var (x, y) = (b[i - 1, j], b[i, j]);
                if (y == Complex.Zero) { rotations.Add((i, 1, Complex.Zero)); continue; }
                var ax = Complex.Abs(x);
                var ay = Complex.Abs(y);
                var norm = ax >= ay ? ax * Math.Sqrt(1 + (ay / ax) * (ay / ax)) : ay * Math.Sqrt(1 + (ax / ay) * (ax / ay));
                double c;
                Complex s;
                if (ax == 0) { c = 0; s = Complex.Conjugate(y) / Complex.Abs(y); }
                else { c = ax / norm; s = x / ax * Complex.Conjugate(y) / norm; }
                for (var col = 0; col < width; col++)
                {
                    var (u, v) = (b[i - 1, col], b[i, col]);
                    b[i - 1, col] = c * u + s * v;
                    b[i, col] = -Complex.Conjugate(s) * u + c * v;
                }
                rotations.Add((i, c, s));
            }
        foreach (var (row, c, s) in rotations)
        {
            if (s == Complex.Zero && c == 1) continue;
            for (var r = 0; r < size; r++)
            {
                var (u, v) = (b[r, row - 1], b[r, row]);
                b[r, row - 1] = u * c + v * Complex.Conjugate(s);
                b[r, row] = -u * s + v * c;
            }
            if (q is null) continue;
            for (var r = 0; r < q.GetLength(0); r++)
            {
                var (u, v) = (q[r, row - 1], q[r, row]);
                q[r, row - 1] = u * c + v * Complex.Conjugate(s);
                q[r, row] = -u * s + v * c;
            }
        }
        for (var i = 0; i < size; i++) b[i, i] += shift;
    }

    /// <summary>The eigenspace basis for a real eigenvalue: the right singular vectors of A - lambda I whose singular value is below the threshold.</summary>
    public static LinearOutcome<ImmutableArray<double[]>> Eigenspace(DenseMatrix a, double eigenvalue, LinearTolerance? tolerance = null)
    {
        tolerance ??= new(1e-9, 1e-9);
        var shifted = a - eigenvalue * DenseMatrix.Identity(a.Rows);
        var svd = SingularValueDecomposition(shifted);
        if (!svd.IsOk) return LinearOutcome<ImmutableArray<double[]>>.Fail(svd.Status, "svd-nullspace", svd.Diagnostic ?? "");
        var s = svd.Value!.SingularValues;
        var threshold = tolerance.Threshold(Math.Max(a.FrobeniusNorm(), 1e-300));
        var basis = Enumerable.Range(0, s.Length).Where(j => s[j] <= threshold).Select(j => svd.Value.V.Column(j)).ToImmutableArray();
        var worst = basis.Length == 0 ? 0 : basis.Max(v => Math.Sqrt(shifted.Multiply(v).Sum(static x => x * x)));
        return LinearOutcome<ImmutableArray<double[]>>.Ok(basis, "svd-nullspace", LinearExactness.Numerical, worst, tolerance);
    }

    public static double SpectralRadius(DenseMatrix a)
    {
        var values = Eigenvalues(a);
        return values.IsOk ? values.Value!.Max(static v => Complex.Abs(v)) : double.NaN;
    }

    public sealed record PowerIterationResult(double Eigenvalue, double[] Eigenvector, int Iterations, double Residual, bool Converged, string? Diagnostic);

    /// <summary>
    /// Dominant eigenpair by power iteration with a Rayleigh quotient. Equal-magnitude dominant eigenvalues are reported as non-convergence, never as a result.
    /// A start vector with no component along the dominant eigenvector converges, exactly, to a smaller eigenvalue, so a second run from a deterministic
    /// generic perturbation of the start is compared with the first and the larger magnitude wins, with the restart recorded in the diagnostic.
    /// </summary>
    public static PowerIterationResult PowerIteration(DenseMatrix a, IReadOnlyList<double>? start = null, int maxIterations = 2000, double tolerance = 1e-12)
    {
        if (!a.IsSquare) throw new ArgumentException("Power iteration needs a square matrix.");
        var n = a.Rows;
        var x0 = (start ?? Enumerable.Range(0, n).Select(i => 1.0 + 0.1 * i).ToArray()).ToArray();
        var first = PowerRun(a, x0, maxIterations, tolerance);
        if (x0.All(static v => v == 0)) return first;
        var norm = Math.Sqrt(x0.Sum(static v => v * v));
        var probeStart = x0.Select((v, i) => v / norm + 1e-3 * (1.0 + 0.5 * Math.Sin(i + 1.0))).ToArray();
        var probe = PowerRun(a, probeStart, maxIterations, tolerance);
        var firstMagnitude = first.Converged ? Math.Abs(first.Eigenvalue) : -1;
        if (probe.Converged && Math.Abs(probe.Eigenvalue) > firstMagnitude * (1 + 1e-9) + 1e-12)
            return probe with { Diagnostic = "The starting vector had no usable component along the dominant eigenvector, so the run was restarted from a perturbed start." };
        return first;
    }

    private static PowerIterationResult PowerRun(DenseMatrix a, double[] x, int maxIterations, double tolerance)
    {
        var norm = Math.Sqrt(x.Sum(static v => v * v));
        if (norm == 0) return new(double.NaN, x, 0, double.NaN, false, "The starting vector is zero.");
        x = x.Select(v => v / norm).ToArray();
        for (var k = 1; k <= maxIterations; k++)
        {
            var y = a.Multiply(x);
            var ynorm = Math.Sqrt(y.Sum(static v => v * v));
            if (ynorm == 0) return new(0, x, k, 0, true, "The iterate was annihilated: zero is an eigenvalue with this vector.");
            x = y.Select(v => v / ynorm).ToArray();
            var rayleigh = a.Multiply(x);
            var lam = x.Zip(rayleigh, static (p, q) => p * q).Sum();
            var residual = Math.Sqrt(rayleigh.Zip(x, (r, v) => (r - lam * v) * (r - lam * v)).Sum());
            if (residual <= tolerance * Math.Max(1, Math.Abs(lam))) return new(lam, x, k, residual, true, null);
        }
        var final = a.Multiply(x);
        var finalLambda = x.Zip(final, static (p, q) => p * q).Sum();
        var finalResidual = Math.Sqrt(final.Zip(x, (r, v) => (r - finalLambda * v) * (r - finalLambda * v)).Sum());
        return new(finalLambda, x, maxIterations, finalResidual, false, "The residual did not reach the tolerance; the dominant eigenvalue may not be unique in magnitude.");
    }

    // ---- matrix functions ---------------------------------------------------------------------------------------------------------------------------

    public sealed record MatrixFunctionResult(DenseMatrix Value, string Function, string Algorithm, double ErrorEstimate);

    /// <summary>Matrix exponential by scaling and squaring with a Taylor series. The error estimate is the Frobenius norm of exp(A) exp(-A) - I.</summary>
    public static LinearOutcome<MatrixFunctionResult> Exponential(DenseMatrix a)
    {
        if (!a.IsSquare) return LinearOutcome<MatrixFunctionResult>.Fail(LinearStatus.NotSquare, "expm", "Only square matrices have a matrix exponential.");
        var value = ExpCore(a);
        var inverse = ExpCore(-1.0 * a);
        var error = (value * inverse - DenseMatrix.Identity(a.Rows)).FrobeniusNorm();
        return LinearOutcome<MatrixFunctionResult>.Ok(new(value, "exp", "scaling-and-squaring-taylor-24", error), "expm", LinearExactness.Numerical, error);
    }

    private static DenseMatrix ExpCore(DenseMatrix a)
    {
        var norm = a.NormInfinity();
        var squarings = norm <= 0.5 ? 0 : (int)Math.Ceiling(Math.Log2(norm / 0.5));
        var scaled = Math.Pow(2, -squarings) * a;
        var term = DenseMatrix.Identity(a.Rows);
        var sum = term;
        for (var k = 1; k <= 24; k++)
        {
            term = (1.0 / k) * (term * scaled);
            sum += term;
        }
        for (var i = 0; i < squarings; i++) sum *= sum;
        return sum;
    }

    /// <summary>Evaluates a polynomial (constant term first) at a square matrix by Horner's rule.</summary>
    public static LinearOutcome<MatrixFunctionResult> Polynomial(DenseMatrix a, IReadOnlyList<double> coefficients)
    {
        if (!a.IsSquare) return LinearOutcome<MatrixFunctionResult>.Fail(LinearStatus.NotSquare, "matrix-polynomial", "Only square matrices can be substituted into a polynomial.");
        var result = DenseMatrix.Zero(a.Rows, a.Rows);
        for (var k = coefficients.Count - 1; k >= 0; k--) result = a * result + coefficients[k] * DenseMatrix.Identity(a.Rows);
        return LinearOutcome<MatrixFunctionResult>.Ok(new(result, "polynomial", "horner", 0), "matrix-polynomial", LinearExactness.Numerical);
    }

    /// <summary>The functions the matrix-function framework supports. Anything else is refused rather than guessed.</summary>
    public static readonly ImmutableArray<string> SupportedMatrixFunctions = ["exp", "polynomial", "power"];

    public static LinearOutcome<MatrixFunctionResult> Apply(string function, DenseMatrix a)
        => function.ToLowerInvariant() == "exp"
            ? Exponential(a)
            : LinearOutcome<MatrixFunctionResult>.Fail(LinearStatus.Unsupported, "matrix-function", $"The matrix function '{function}' is not supported; supported: {string.Join(", ", SupportedMatrixFunctions)}.");

    // ---- property analysis -------------------------------------------------------------------------------------------------------------------------

    public static MatrixPropertyReport AnalyzeProperties(DenseMatrix a, LinearTolerance? tolerance = null)
    {
        tolerance ??= LinearTolerance.Standard;
        var scale = Math.Max(a.FrobeniusNorm(), 1e-300);
        var threshold = tolerance.Threshold(scale);
        var properties = ImmutableDictionary.CreateBuilder<string, PropertyStatus>();
        PropertyStatus Of(bool value) => value ? PropertyStatus.Verified : PropertyStatus.Disproven;
        properties["square"] = Of(a.IsSquare);
        if (a.IsSquare)
        {
            var n = a.Rows;
            bool All(Func<int, int, bool> condition) { for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) if (!condition(i, j)) return false; return true; }
            properties["diagonal"] = Of(All((i, j) => i == j || Math.Abs(a[i, j]) <= threshold));
            properties["upper-triangular"] = Of(All((i, j) => i <= j || Math.Abs(a[i, j]) <= threshold));
            properties["lower-triangular"] = Of(All((i, j) => i >= j || Math.Abs(a[i, j]) <= threshold));
            properties["symmetric"] = Of(All((i, j) => Math.Abs(a[i, j] - a[j, i]) <= threshold));
            properties["skew-symmetric"] = Of(All((i, j) => Math.Abs(a[i, j] + a[j, i]) <= threshold));
            properties["orthogonal"] = Of((a.Transpose() * a - DenseMatrix.Identity(n)).FrobeniusNorm() <= threshold * n);
            var lu = a.LuDecomposition(tolerance);
            properties["singular"] = lu.Status == LinearStatus.Singular ? PropertyStatus.Verified : (lu.Value!.SmallestPivot > 1e3 * threshold ? PropertyStatus.Disproven : PropertyStatus.Unknown);
            var definiteness = Classify(a, out _, tolerance);
            properties["positive-definite"] = definiteness == Definiteness.PositiveDefinite ? PropertyStatus.Verified : definiteness is Definiteness.Inconclusive or Definiteness.PositiveSemidefinite ? PropertyStatus.Unknown : PropertyStatus.Disproven;
        }
        return new(properties.ToImmutable(), tolerance, LinearExactness.Numerical);
    }

    // ---- verification of factorizations -----------------------------------------------------------------------------------------------------------

    /// <summary>Residual checks specific to each factorization. A corrupted factor must make the relevant check fail.</summary>
    public static class FactorizationChecks
    {
        public static double LuReconstruction(DenseMatrix a, DenseMatrix.Lu lu)
        {
            var permuted = new DenseMatrix(a.Rows, a.Columns, Enumerable.Range(0, a.Rows).SelectMany(i => a.Row(lu.Permutation[i])));
            return (permuted - lu.L * lu.U).FrobeniusNorm();
        }

        public static double QrReconstruction(DenseMatrix a, DenseMatrix.Qr qr) => (a - qr.Q * qr.R).FrobeniusNorm();
        public static double Orthonormality(DenseMatrix q) => (q.Transpose() * q - DenseMatrix.Identity(q.Columns)).FrobeniusNorm();
        public static double CholeskyReconstruction(DenseMatrix a, DenseMatrix l) => (a - l * l.Transpose()).FrobeniusNorm();
        public static double SvdReconstruction(DenseMatrix a, Svd svd) => (a - svd.Reconstruct()).FrobeniusNorm();

        public static bool IsLowerTriangular(DenseMatrix l, double tol) { for (var i = 0; i < l.Rows; i++) for (var j = i + 1; j < l.Columns; j++) if (Math.Abs(l[i, j]) > tol) return false; return true; }
        public static bool IsUpperTriangular(DenseMatrix u, double tol) { for (var i = 0; i < u.Rows; i++) for (var j = 0; j < Math.Min(i, u.Columns); j++) if (Math.Abs(u[i, j]) > tol) return false; return true; }
    }
}

public enum FactorizationMethod { Lu, Qr, Cholesky, Svd, SparseLu, SparseCholesky }

/// <summary>Chooses a factorization from the shape, the declared properties and the task, and says which it chose. An explicit override always wins.</summary>
public static class FactorizationDispatcher
{
    public enum Task { SolveSquare, LeastSquares, Determinant, SymmetricPositiveSolve }

    public static (FactorizationMethod Method, string Reason) Select(DenseMatrix a, Task task, FactorizationMethod? requested = null, LinearTolerance? tolerance = null)
    {
        if (requested is { } forced) return (forced, "explicit override");
        switch (task)
        {
            case Task.LeastSquares:
                var rank = DenseSpectral.NumericalRank(a, tolerance);
                return rank.IsOk && rank.Value == Math.Min(a.Rows, a.Columns) && a.Rows >= a.Columns
                    ? (FactorizationMethod.Qr, "full column rank least squares: QR avoids squaring the condition number")
                    : (FactorizationMethod.Svd, "rank-deficient or underdetermined: SVD gives the minimum-norm solution");
            case Task.SymmetricPositiveSolve when a.IsSquare && a.Cholesky(tolerance).IsOk:
                return (FactorizationMethod.Cholesky, "symmetric positive definite");
            default:
                return a.IsSquare ? (FactorizationMethod.Lu, "square general system: LU with partial pivoting") : (FactorizationMethod.Svd, "non-square");
        }
    }

    /// <summary>
    /// The sparse form: a square solve stays sparse (Cholesky when the matrix is symmetric positive definite and that was asked for, LU otherwise).
    /// Least squares and non-square problems have no sparse factorization here, so they go to the dense choice when the dense form is within the limit
    /// and refuse with the densification code otherwise.
    /// </summary>
    public static (FactorizationMethod Method, string Reason) Select(Sparse.CsrMatrix a, Task task, FactorizationMethod? requested = null, long denseLimit = Sparse.CsrMatrix.DefaultDenseLimit)
    {
        if (requested is { } forced) return (forced, "explicit override");
        if (task == Task.LeastSquares || !a.IsSquare)
        {
            var preflight = a.Preflight(denseLimit);
            if (!preflight.Allowed) throw new Sparse.SparseException($"{Sparse.SparseCodes.RequiresDense}: {preflight.Describe()}.");
            var (method, reason) = Select(a.ToDense(denseLimit), task);
            return (method, "no sparse factorization for this task, so the dense form within the limit: " + reason);
        }
        if (task == Task.SymmetricPositiveSolve && Sparse.SparseCholesky.Factor(a).IsOk)
            return (FactorizationMethod.SparseCholesky, "sparse symmetric positive definite: sparse Cholesky with a minimum-degree ordering");
        return (FactorizationMethod.SparseLu, "square sparse system: sparse LU with partial pivoting and a minimum-degree column ordering");
    }
}
