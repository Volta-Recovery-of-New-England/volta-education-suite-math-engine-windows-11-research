using System.Numerics;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Transforms;

namespace VoltaMathEngine.StructuredLinearAlgebra;

/// <summary>
/// Fast algorithms for Toeplitz, Hankel and circulant matrices. A circulant C with first column c is diagonalized by the inverse DFT matrix:
/// C = F⁻¹ diag(ĉ) F with ĉ = DFT(c), ĉₖ = Σⱼ cⱼ e^(−2πijk/n), so its eigenvalues are ĉ and its eigenvectors are the columns of the inverse DFT.
/// A Toeplitz product is a circulant product after embedding in a circulant of power-of-two order at least 2n − 1, so it costs O(n log n).
/// Symmetric positive definite and Hermitian positive definite Toeplitz systems are solved by Levinson–Durbin in O(n²), and their Cholesky factor
/// comes from the generalized Schur algorithm on the rank-2 displacement generator; other Toeplitz systems are refused, because the fast solvers'
/// stability is not known for them. A matrix given entrywise is checked for its structure, not assumed to have it.
/// </summary>
internal sealed record CirculantSolution(double[] Solution, double Condition, int[] NullModes, double Inconsistency, double ConsistencyTolerance);

internal static class StructuredMatrices
{
    /// <summary>The largest order accepted by the fast routines.</summary>
    internal const int MaximumOrder = 1 << 16;

    /// <summary>The largest circulant order whose transform may fall back to the O(n²) direct DFT when it is not a power of two.</summary>
    internal const int MaximumDirectOrder = 4096;

    /// <summary>The largest order of a Toeplitz Cholesky factor, which is stored densely.</summary>
    internal const int MaximumFactorOrder = 2048;

    private const double Epsilon = 2.220446049250313e-16;

    private static (double Re, double Im)[] Forward(IReadOnlyList<(double Re, double Im)> x)
    {
        var n = x.Count;
        if ((n & (n - 1)) == 0) return TransformOperations.RadixTwo(x);
        if (n > MaximumDirectOrder)
            throw new StructuredRefusal(StructuredCodes.ResourceLimited, $"A circulant of order {n} that is not a power of two exceeds the direct transform limit of {MaximumDirectOrder}.");
        return TransformOperations.DirectDft(x);
    }

    /// <summary>The inverse DFT, (1/n) Σ ĉₖ e^(+2πijk/n), through the forward transform of the conjugate.</summary>
    private static (double Re, double Im)[] Inverse(IReadOnlyList<(double Re, double Im)> x)
    {
        var n = x.Count;
        var conjugated = Forward(x.Select(static z => (z.Re, -z.Im)).ToArray());
        return conjugated.Select(z => (z.Re / n, -z.Im / n)).ToArray();
    }

    private static void RequireFinite(IReadOnlyList<double> values, string what)
    {
        if (values.Count == 0) throw new StructuredRefusal(StructuredCodes.InvalidArgument, $"The {what} is empty.");
        if (values.Count > MaximumOrder) throw new StructuredRefusal(StructuredCodes.ResourceLimited, $"At most {MaximumOrder} entries are accepted for the {what}.");
        if (values.Any(v => !double.IsFinite(v))) throw new StructuredRefusal(StructuredCodes.InvalidDomain, $"Every entry of the {what} must be a finite number.");
    }

    /// <summary>The tolerance for reading structure from a typed matrix: entries that should be equal may differ by 10⁻¹² of the largest entry.</summary>
    internal static double StructureTolerance(DenseMatrix a)
    {
        double largest = 0;
        for (var i = 0; i < a.Rows; i++)
            for (var j = 0; j < a.Columns; j++) largest = Math.Max(largest, Math.Abs(a[i, j]));
        return 1e-12 * Math.Max(1, largest);
    }

    /// <summary>The first column and first row of a Toeplitz matrix, after checking that every diagonal is constant.</summary>
    internal static (double[] Column, double[] Row) ToeplitzOf(DenseMatrix a)
    {
        var tolerance = StructureTolerance(a);
        for (var i = 1; i < a.Rows; i++)
            for (var j = 1; j < a.Columns; j++)
                if (Math.Abs(a[i, j] - a[i - 1, j - 1]) > tolerance)
                    throw new StructuredRefusal(StructuredCodes.InvalidParameters, $"Entry ({i + 1}, {j + 1}) differs from entry ({i}, {j}) on the same diagonal, so the matrix is not Toeplitz; the structure is checked, not assumed.");
        return (Enumerable.Range(0, a.Rows).Select(i => a[i, 0]).ToArray(), Enumerable.Range(0, a.Columns).Select(j => a[0, j]).ToArray());
    }

    /// <summary>The first column of a circulant, after checking that each column is the previous one shifted down cyclically.</summary>
    internal static double[] CirculantOf(DenseMatrix a)
    {
        if (!a.IsSquare) throw new StructuredRefusal(StructuredCodes.InvalidParameters, "A circulant matrix is square.");
        var n = a.Rows;
        var tolerance = StructureTolerance(a);
        for (var i = 0; i < n; i++)
            for (var j = 1; j < n; j++)
            {
                var source = (i - j + n) % n;
                if (Math.Abs(a[i, j] - a[source, 0]) > tolerance)
                    throw new StructuredRefusal(StructuredCodes.InvalidParameters, $"Entry ({i + 1}, {j + 1}) is not entry ({source + 1}, 1) of the first column, so the matrix is not circulant (each column must be the previous one shifted down cyclically); the structure is checked, not assumed.");
            }
        return Enumerable.Range(0, n).Select(i => a[i, 0]).ToArray();
    }

    /// <summary>The first column (r₀, r_(n−1), …, r₁) of the circulant whose first row is r.</summary>
    internal static double[] CirculantColumnFromRow(IReadOnlyList<double> row)
    {
        RequireFinite(row, "first row");
        var n = row.Count;
        return Enumerable.Range(0, n).Select(i => row[(n - i) % n]).ToArray();
    }

    /// <summary>The largest and smallest nonzero eigenvalue magnitudes, and the indices m where ĉₘ is zero to working precision (|ĉₘ| ≤ nε·max|ĉ|).</summary>
    private static (double Largest, double SmallestNonzero, int[] Zero) Spectrum(Complex[] eig)
    {
        var magnitudes = eig.Select(static z => z.Magnitude).ToArray();
        var largest = magnitudes.Max();
        var floor = eig.Length * Epsilon * largest;
        var zero = Enumerable.Range(0, eig.Length).Where(m => magnitudes[m] <= floor).ToArray();
        var nonzero = magnitudes.Where(v => v > floor).ToArray();
        return (largest, nonzero.Length == 0 ? 0 : nonzero.Min(), zero);
    }

    /// <summary>The eigenvalues of the circulant with first column c: ĉ = DFT(c), in the order k = 0, 1, …, n − 1.</summary>
    internal static Complex[] CirculantEigenvalues(IReadOnlyList<double> c)
    {
        RequireFinite(c, "first column");
        return Forward(c.Select(static v => (v, 0.0)).ToArray()).Select(static z => new Complex(z.Re, z.Im)).ToArray();
    }

    /// <summary>
    /// Solves Cx = b for the circulant with first column c by x = F⁻¹(F b / ĉ). When some ĉₘ is zero to working precision, C is singular and Cx = b
    /// is solvable exactly when b̂ₘ vanishes for those m too; a consistent system gets the minimum-norm solution (those components set to zero,
    /// which is the pseudoinverse solution, since the DFT is unitary up to scale), and an inconsistent one is refused with the size of b̂ₘ.
    /// </summary>
    internal static CirculantSolution CirculantSolve(IReadOnlyList<double> c, IReadOnlyList<double> b)
    {
        RequireFinite(c, "first column");
        RequireFinite(b, "right-hand side");
        if (c.Count != b.Count) throw new StructuredRefusal(StructuredCodes.InvalidArgument, $"The first column has {c.Count} entries but the right-hand side has {b.Count}.");
        var n = c.Count;
        var eig = CirculantEigenvalues(c);
        var (largest, smallest, zero) = Spectrum(eig);
        var bh = Forward(b.Select(static v => (v, 0.0)).ToArray());
        // |b̂ₘ| ≤ Σ|bⱼ|, and a b̂ₘ that is zero in exact arithmetic comes out at a few nε of that
        var tolerance = 64 * n * Epsilon * b.Sum(Math.Abs);
        var inconsistency = zero.Length == 0 ? 0 : zero.Max(m => new Complex(bh[m].Re, bh[m].Im).Magnitude);
        if (inconsistency > tolerance)
            throw new StructuredRefusal(StructuredCodes.Singular, $"The circulant is singular: ĉₘ is zero to working precision for m = {string.Join(", ", zero)}, and Cx = b is solvable only if the DFT of b vanishes there too. It reaches |b̂ₘ| = {inconsistency:G3} against the tolerance {tolerance:G3}, so the system is inconsistent and has no solution.");
        var quotient = new (double Re, double Im)[n];
        var nullModes = new HashSet<int>(zero);
        for (var k = 0; k < n; k++)
        {
            if (nullModes.Contains(k)) continue;
            var q = new Complex(bh[k].Re, bh[k].Im) / eig[k];
            quotient[k] = (q.Real, q.Imaginary);
        }
        var condition = smallest > 0 ? largest / smallest : double.PositiveInfinity;
        return new(Inverse(quotient).Select(static z => z.Re).ToArray(), condition, zero, inconsistency, tolerance);
    }

    /// <summary>The first column of C⁻¹, which is again circulant with eigenvalues 1/ĉₘ: F⁻¹(1/ĉ). Refused when some ĉₘ is zero to working precision.</summary>
    internal static (double[] FirstColumn, double Condition) CirculantInverse(IReadOnlyList<double> c)
    {
        RequireFinite(c, "first column");
        var eig = CirculantEigenvalues(c);
        var (largest, smallest, zero) = Spectrum(eig);
        if (zero.Length > 0)
            throw new StructuredRefusal(StructuredCodes.Singular, $"The circulant has ĉₘ = 0 to working precision for m = {string.Join(", ", zero)}, so it is singular and has no inverse.");
        var reciprocal = eig.Select(static z => { var q = Complex.One / z; return (q.Real, q.Imaginary); }).ToArray();
        return (Inverse(reciprocal).Select(static z => z.Re).ToArray(), largest / smallest);
    }

    private static int PowerOfTwoAtLeast(int n)
    {
        var size = 1;
        while (size < n) size <<= 1;
        return size;
    }

    /// <summary>
    /// The product Tx for the m×n Toeplitz matrix with first column col (length m) and first row row (length n, row[0] = col[0]), by embedding T in
    /// a circulant of power-of-two order N ≥ m + n − 1 whose first column is (col, 0, …, 0, row[n−1], …, row[1]).
    /// </summary>
    internal static double[] ToeplitzMultiply(IReadOnlyList<double> col, IReadOnlyList<double> row, IReadOnlyList<double> x)
    {
        RequireFinite(col, "first column");
        RequireFinite(row, "first row");
        RequireFinite(x, "vector");
        if (row.Count != x.Count) throw new StructuredRefusal(StructuredCodes.InvalidArgument, $"The first row has {row.Count} entries but the vector has {x.Count}.");
        if (col[0] != row[0]) throw new StructuredRefusal(StructuredCodes.InvalidArgument, $"The first column starts with {col[0]} and the first row with {row[0]}; they share the corner entry, so they must agree.");
        int m = col.Count, n = row.Count;
        var size = PowerOfTwoAtLeast(m + n - 1);
        var c = new (double Re, double Im)[size];
        for (var i = 0; i < m; i++) c[i] = (col[i], 0);
        for (var j = 1; j < n; j++) c[size - j] = (row[j], 0);
        var padded = new (double Re, double Im)[size];
        for (var j = 0; j < n; j++) padded[j] = (x[j], 0);
        var ch = TransformOperations.RadixTwo(c);
        var xh = TransformOperations.RadixTwo(padded);
        var product = new (double Re, double Im)[size];
        for (var k = 0; k < size; k++)
            product[k] = (ch[k].Re * xh[k].Re - ch[k].Im * xh[k].Im, ch[k].Re * xh[k].Im + ch[k].Im * xh[k].Re);
        return Inverse(product).Take(m).Select(static z => z.Re).ToArray();
    }

    /// <summary>
    /// The product Hx for the n×n Hankel matrix Hᵢⱼ = h_(i+j) with first column (h₀, …, h_(n−1)) and last row (h_(n−1), …, h_(2n−2)). Since H = TJ
    /// with J the reversal and T the Toeplitz matrix Tᵢⱼ = h_(i−j+n−1), Hx = T(Jx).
    /// </summary>
    internal static double[] HankelMultiply(IReadOnlyList<double> firstColumn, IReadOnlyList<double> lastRow, IReadOnlyList<double> x)
    {
        RequireFinite(firstColumn, "first column");
        RequireFinite(lastRow, "last row");
        RequireFinite(x, "vector");
        var n = firstColumn.Count;
        if (lastRow.Count != n || x.Count != n) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The first column, the last row and the vector must have the same length.");
        if (firstColumn[n - 1] != lastRow[0]) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The last entry of the first column and the first entry of the last row share a corner, so they must agree.");
        var h = firstColumn.Concat(lastRow.Skip(1)).ToArray();
        var col = Enumerable.Range(0, n).Select(i => h[i + n - 1]).ToArray();
        var row = Enumerable.Range(0, n).Select(j => h[n - 1 - j]).ToArray();
        return ToeplitzMultiply(col, row, x.Reverse().ToArray());
    }

    /// <summary>
    /// Solves Tx = b for the symmetric Toeplitz matrix with first column t by the Levinson recursion, which is weakly stable for positive definite T.
    /// Positive definiteness is decided along the way: T is positive definite exactly when t₀ &gt; 0 and every prediction error stays positive.
    /// </summary>
    internal static double[] LevinsonSolve(IReadOnlyList<double> t, IReadOnlyList<double> b)
    {
        RequireFinite(t, "first column");
        RequireFinite(b, "right-hand side");
        var n = t.Count;
        if (b.Count != n) throw new StructuredRefusal(StructuredCodes.InvalidArgument, $"The first column has {n} entries but the right-hand side has {b.Count}.");
        var scale = t.Max(Math.Abs);
        if (!(t[0] > 1e-14 * scale)) throw Stop("Levinson recursion", 1, t[0], scale);
        var x = new double[n];
        var a = new double[n];   // the forward predictor of order k, a[0] = 1 implied
        var error = t[0];
        x[0] = b[0] / t[0];
        for (var k = 1; k < n; k++)
        {
            // reflection coefficient for the predictor of order k
            double gamma = t[k];
            for (var j = 1; j < k; j++) gamma += a[j] * t[k - j];
            var reflection = -gamma / error;
            var updated = new double[k + 1];
            updated[k] = reflection;
            for (var j = 1; j < k; j++) updated[j] = a[j] + reflection * a[k - j];
            for (var j = 1; j <= k; j++) a[j] = updated[j];
            error *= 1 - reflection * reflection;
            if (!(error > 1e-14 * scale)) throw Stop("Levinson recursion", k + 1, error, scale);
            // extend the solution with the backward predictor (the reversal of the forward one for a symmetric matrix)
            double mu = b[k];
            for (var j = 0; j < k; j++) mu -= t[k - j] * x[j];
            var coefficient = mu / error;
            for (var j = 0; j < k; j++) x[j] += coefficient * a[k - j];
            x[k] = coefficient;
        }
        return x;
    }

    /// <summary>
    /// Where a Toeplitz recursion stopped. The prediction error at order k is det(Tₖ)/det(Tₖ₋₁) for the leading principal submatrices, so a zero
    /// error (to working precision) means a singular leading minor and a negative one an indefinite matrix.
    /// </summary>
    private static StructuredRefusal Stop(string algorithm, int order, double error, double scale)
        => Math.Abs(error) <= 1e-14 * scale
            ? new(StructuredCodes.Singular, $"The {algorithm} stopped at order {order}: the leading principal minor of order {order} is singular to working precision (prediction error {error:G3} against max|tₖ| = {scale:G3}), so the next step is undefined. The fast algorithm is refused; use a dense solver.")
            : new(StructuredCodes.WeakStabilityUnknown, $"The {algorithm} stopped at order {order}: the prediction error there is {error:G3} < 0, so the leading principal minor of order {order} is negative and the Toeplitz matrix is not positive definite. The recursion is weakly stable only for positive definite matrices, and for others no fast solver here has known stability, so it is refused; use a dense solver.");

    /// <summary>
    /// Solves Tx = b for the Hermitian Toeplitz matrix with first column t (T_ij = t_(i−j) on and below the diagonal, conj(t_(j−i)) above), by the
    /// Levinson recursion with forward and backward vectors. It is the complex analogue of the symmetric case: the prediction error, which is the
    /// ratio of consecutive leading minors, must stay positive, and a stop is reported with its order. The general complex case is not claimed.
    /// </summary>
    internal static Complex[] HermitianLevinsonSolve(IReadOnlyList<Complex> t, IReadOnlyList<Complex> b)
    {
        var n = t.Count;
        if (n == 0) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The first column is empty.");
        if (n > MaximumOrder) throw new StructuredRefusal(StructuredCodes.ResourceLimited, $"At most {MaximumOrder} entries are accepted for the first column.");
        if (b.Count != n) throw new StructuredRefusal(StructuredCodes.InvalidArgument, $"The first column has {n} entries but the right-hand side has {b.Count}.");
        if (t.Concat(b).Any(static z => !double.IsFinite(z.Real) || !double.IsFinite(z.Imaginary)))
            throw new StructuredRefusal(StructuredCodes.InvalidDomain, "Every entry must be a finite number.");
        var scale = t.Max(static z => z.Magnitude);
        if (Math.Abs(t[0].Imaginary) > 1e-12 * Math.Max(1, scale))
            throw new StructuredRefusal(StructuredCodes.InvalidParameters, $"t₀ = {t[0]} is the diagonal of the Toeplitz matrix, which must be real for the matrix to be Hermitian.");
        double error = t[0].Real;
        if (!(error > 1e-14 * scale)) throw Stop("Hermitian Levinson recursion", 1, error, scale);
        var forward = new[] { Complex.One / error };   // T_m f = e₁
        var backward = new[] { Complex.One / error };  // T_m g = e_m
        var x = new[] { b[0] / error };
        for (var m = 1; m < n; m++)
        {
            var ef = Complex.Zero;
            for (var j = 0; j < m; j++) ef += t[m - j] * forward[j];
            var eb = Complex.Zero;
            for (var j = 1; j <= m; j++) eb += Complex.Conjugate(t[j]) * backward[j - 1];
            var denominator = Complex.One - ef * eb;
            // for a Hermitian matrix ef·eb = |ef|²·(prediction error)², so the denominator is real and the new error is the old one times it
            error *= denominator.Real;
            if (!(error > 1e-14 * scale)) throw Stop("Hermitian Levinson recursion", m + 1, error, scale);
            var nextForward = new Complex[m + 1];
            var nextBackward = new Complex[m + 1];
            for (var j = 0; j <= m; j++)
            {
                var f = j < m ? forward[j] : Complex.Zero;
                var g = j > 0 ? backward[j - 1] : Complex.Zero;
                nextForward[j] = (f - ef * g) / denominator;
                nextBackward[j] = (g - eb * f) / denominator;
            }
            (forward, backward) = (nextForward, nextBackward);
            var ex = Complex.Zero;
            for (var j = 0; j < m; j++) ex += t[m - j] * x[j];
            var next = new Complex[m + 1];
            for (var j = 0; j <= m; j++) next[j] = (j < m ? x[j] : Complex.Zero) + (b[m] - ex) * backward[j];
            x = next;
        }
        return x;
    }

    /// <summary>
    /// The Cholesky factor T = LLᵀ (row-major, n×n) of a symmetric positive definite Toeplitz matrix by the generalized Schur algorithm in O(n²).
    /// With Z the lower shift, T − ZTZᵀ = GJGᵀ with J = diag(1, −1) and generator columns u = t/√t₀ and v = (0, t₁, …, t_(n−1))/√t₀, which is the
    /// displacement rank 2 of a Toeplitz matrix. Step k applies the hyperbolic rotation that zeroes v at position k, takes u as column k of L, and
    /// shifts u down by one. The rotation needs |ρ| &lt; 1, which holds exactly while the leading minors are positive; a stop is reported with its order.
    /// </summary>
    internal static double[] SchurCholesky(IReadOnlyList<double> t)
    {
        RequireFinite(t, "first column");
        var n = t.Count;
        if (n > MaximumFactorOrder) throw new StructuredRefusal(StructuredCodes.ResourceLimited, $"The Cholesky factor is stored densely, so at most order {MaximumFactorOrder} is accepted.");
        var scale = t.Max(Math.Abs);
        if (!(t[0] > 1e-14 * scale)) throw Stop("generalized Schur algorithm", 1, t[0], scale);
        var root = Math.Sqrt(t[0]);
        var u = t.Select(v => v / root).ToArray();
        var w = u.ToArray();
        w[0] = 0;
        var l = new double[n * n];
        var error = t[0];
        for (var k = 0; k < n; k++)
        {
            if (k > 0)
            {
                var rho = w[k] / u[k];
                error *= 1 - rho * rho;
                if (!(error > 1e-14 * scale) || !(Math.Abs(rho) < 1)) throw Stop("generalized Schur algorithm", k + 1, error, scale);
                var s = Math.Sqrt((1 - rho) * (1 + rho));
                for (var i = k; i < n; i++) (u[i], w[i]) = ((u[i] - rho * w[i]) / s, (w[i] - rho * u[i]) / s);
            }
            for (var i = k; i < n; i++) l[i * n + k] = u[i];
            for (var i = n - 1; i > k; i--) u[i] = u[i - 1];
            u[k] = 0;
        }
        return l;
    }

    /// <summary>
    /// The displacement ∇A = A − ZAZᵀ with Z the down-shift, and its singular values. A Toeplitz matrix has displacement rank at most 2; the rank is
    /// counted against the tolerance n·ε·σ₁.
    /// </summary>
    internal static (double[] SingularValues, int Rank, double Tolerance) DisplacementRank(DenseMatrix a)
    {
        if (!a.IsSquare) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "Displacement rank is defined here for square matrices.");
        var n = a.Rows;
        var data = new double[n * n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
                data[i * n + j] = a[i, j] - (i > 0 && j > 0 ? a[i - 1, j - 1] : 0);
        var svd = DenseSpectral.SingularValueDecomposition(new DenseMatrix(n, n, data));
        if (!svd.IsOk) throw new StructuredRefusal(StructuredCodes.InvalidDomain, svd.Diagnostic ?? "The singular value decomposition failed.");
        var values = svd.Value!.SingularValues;
        var tolerance = n * 2.220446049250313e-16 * (values.Length == 0 ? 0 : values[0]);
        return (values, values.Count(v => v > tolerance), tolerance);
    }
}
