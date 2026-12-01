using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>
/// One generalized eigenvalue of the pencil A − λB, kept as the pair (α, β) with λ = α/β. β is real and nonnegative. β = 0 is an infinite eigenvalue,
/// which is reported as such and never divided.
/// </summary>
public sealed record GeneralizedPair(Complex Alpha, double Beta, bool Infinite)
{
    /// <summary>The finite eigenvalue α/β, or null when the eigenvalue is infinite.</summary>
    public Complex? Eigenvalue => Infinite ? null : Alpha / Beta;
}

/// <summary>The generalized Schur form Qᴴ A Z = S and Qᴴ B Z = T, with Q and Z unitary and S and T upper triangular.</summary>
public sealed record GeneralizedSchurForm(ComplexDenseMatrix Q, ComplexDenseMatrix Z, ComplexDenseMatrix S, ComplexDenseMatrix T);

/// <summary>
/// The answer to a generalized eigenproblem: the pairs, a right eigenvector and residual ‖βAx − αBx‖ / ((|β|‖A‖ + |α|‖B‖)‖x‖) for each, the Schur form
/// when the QZ route ran, and the checks of that form (‖QSZᴴ − A‖, ‖QTZᴴ − B‖ relative to the norms, and the loss of unitarity of Q and Z).
/// </summary>
public sealed record GeneralizedEigenResult(
    ApproximationStatus Status,
    string? Refusal,
    string Method,
    ImmutableArray<GeneralizedPair> Pairs,
    ImmutableArray<Complex[]> Vectors,
    ImmutableArray<double> Residuals,
    GeneralizedSchurForm? Schur,
    double Reconstruction,
    double Unitarity,
    int Iterations,
    string Message)
{
    public bool IsRefused => Refusal is not null;
}

/// <summary>The determinant polynomial det(A − λB) of a pencil with rational entries, found in exact arithmetic.</summary>
public sealed record ExactPencil(
    ImmutableArray<Rational> Coefficients,
    bool Singular,
    int Degree,
    int InfiniteCount,
    ImmutableArray<Complex> FiniteEigenvalues,
    string Message);

/// <summary>Bounds for the QZ iteration.</summary>
public sealed record GeneralizedEigenOptions(int MaximumIterationsPerEigenvalue = 60, int SampledRankLimit = 64)
{
    public static GeneralizedEigenOptions Standard { get; } = new();
}

/// <summary>
/// Generalized eigenproblems A x = λ B x for square matrices. The general route is the complex QZ algorithm of Moler and Stewart: B is made upper
/// triangular by rotations, A is reduced to Hessenberg form with B kept triangular, and single-shift QZ steps drive A to triangular form. A zero on the
/// diagonal of B is chased to the bottom and deflated as an infinite eigenvalue. A symmetric A with a symmetric positive definite B can instead go through
/// the Cholesky factor of B, and a small pencil with rational entries can be decided exactly from its determinant polynomial.
/// </summary>
public static class GeneralizedEigen
{
    private const double Epsilon = 2.220446049250313e-16;

    /// <summary>The largest pencil whose determinant polynomial is formed exactly.</summary>
    public const int ExactDimensionLimit = 8;

    /// <summary>The largest pencil the dense QZ route accepts.</summary>
    public const int DenseDimensionLimit = 400;

    // ---- QZ -------------------------------------------------------------------------------------------------------------------------------------

    /// <summary>Runs QZ on a real pencil.</summary>
    public static GeneralizedEigenResult Qz(DenseMatrix a, DenseMatrix b, GeneralizedEigenOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(b);
        return Qz(ToComplex(a), ToComplex(b), options);
    }

    /// <summary>Runs QZ on a complex pencil.</summary>
    public static GeneralizedEigenResult Qz(Complex[,] a, Complex[,] b, GeneralizedEigenOptions? options = null)
    {
        options ??= GeneralizedEigenOptions.Standard;
        var n = a.GetLength(0);
        if (n != a.GetLength(1) || b.GetLength(0) != n || b.GetLength(1) != n)
            return Refused("qz", "The pencil needs two square matrices of the same size.");
        if (n == 0) return Refused("qz", "The pencil is empty.");
        if (n > DenseDimensionLimit)
            return new(ApproximationStatus.ResourceLimited, null, "qz", [], [], [], null, 0, 0, 0,
                $"The dense QZ route accepts at most {DenseDimensionLimit} rows; this pencil has {n}.");
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
                if (!IsFinite(a[i, j]) || !IsFinite(b[i, j])) return Refused("qz", "Every entry must be finite.");

        var normA = Frobenius(a);
        var normB = Frobenius(b);
        var s = (Complex[,])a.Clone();
        var t = (Complex[,])b.Clone();
        var q = Identity(n);
        var z = Identity(n);

        // B = Q R by rotations, carrying A along.
        for (var j = 0; j < n; j++)
            for (var i = n - 1; i > j; i--)
            {
                var (c, sn) = ZeroSecond(t[i - 1, j], t[i, j]);
                RotateRows(t, i - 1, i, c, sn, j, n - 1);
                RotateRows(s, i - 1, i, c, sn, 0, n - 1);
                AccumulateLeft(q, i - 1, i, c, sn);
                t[i, j] = 0;
            }

        // A to upper Hessenberg form with B kept upper triangular.
        for (var j = 0; j < n - 2; j++)
            for (var i = n - 1; i >= j + 2; i--)
            {
                var (c, sn) = ZeroSecond(s[i - 1, j], s[i, j]);
                RotateRows(s, i - 1, i, c, sn, j, n - 1);
                RotateRows(t, i - 1, i, c, sn, i - 1, n - 1);
                AccumulateLeft(q, i - 1, i, c, sn);
                s[i, j] = 0;
                var (cc, cs) = ZeroLeft(t[i, i - 1], t[i, i]);
                RotateColumns(t, i - 1, cc, cs, 0, i);
                RotateColumns(s, i - 1, cc, cs, 0, n - 1);
                RotateColumns(z, i - 1, cc, cs, 0, n - 1);
                t[i, i - 1] = 0;
            }

        var tolA = Epsilon * Math.Max(normA, double.Epsilon);
        var tolB = Epsilon * Math.Max(normB, double.Epsilon);
        var hi = n - 1;
        var sinceDeflation = 0;
        var iterations = 0;
        var limit = options.MaximumIterationsPerEigenvalue * n;
        while (hi > 0)
        {
            var lo = hi;
            while (lo > 0)
            {
                var sub = Complex.Abs(s[lo, lo - 1]);
                var local = Complex.Abs(s[lo - 1, lo - 1]) + Complex.Abs(s[lo, lo]);
                if (sub <= Epsilon * local || sub <= tolA) { s[lo, lo - 1] = 0; break; }
                lo--;
            }
            if (lo == hi) { hi--; sinceDeflation = 0; continue; }

            var zeroAt = -1;
            for (var k = lo; k <= hi; k++)
                if (Complex.Abs(t[k, k]) <= tolB) { zeroAt = k; break; }
            if (zeroAt >= 0)
            {
                ChaseInfinite(s, t, q, z, lo, hi, zeroAt, n);
                hi--;
                sinceDeflation = 0;
                continue;
            }

            if (++iterations > limit)
                return Finish(a, b, s, t, q, z, normA, normB, iterations, ApproximationStatus.ResourceLimited,
                    $"The QZ iteration did not converge within {limit} steps; {hi + 1} eigenvalues were left undeflated.", options, partial: true);
            sinceDeflation++;
            var shift = Shift(s, t, hi);
            if (sinceDeflation % 10 == 0)
                shift = s[hi, hi] / t[hi, hi] + new Complex(0.75, 0.25) * Complex.Abs(s[hi, hi - 1]) / Math.Max(Complex.Abs(t[hi - 1, hi - 1]), tolB);
            Step(s, t, q, z, lo, hi, shift, n);
        }

        return Finish(a, b, s, t, q, z, normA, normB, iterations, ApproximationStatus.Numerical, "QZ converged.", options, partial: false);
    }

    /// <summary>
    /// Moves a zero diagonal entry of T at position k down to position hi by row rotations, restoring the Hessenberg form of S by column rotations, and then
    /// zeroes S[hi, hi − 1] with a column rotation, which deflates an infinite eigenvalue at the bottom of the active block.
    /// </summary>
    private static void ChaseInfinite(Complex[,] s, Complex[,] t, Complex[,] q, Complex[,] z, int lo, int hi, int k, int n)
    {
        for (var j = k; j < hi; j++)
        {
            var (c, sn) = ZeroSecond(t[j, j + 1], t[j + 1, j + 1]);
            RotateRows(t, j, j + 1, c, sn, j, n - 1);
            RotateRows(s, j, j + 1, c, sn, Math.Max(lo, j - 1), n - 1);
            AccumulateLeft(q, j, j + 1, c, sn);
            t[j + 1, j + 1] = 0;
            t[j, j] = 0;
            if (j - 1 >= lo)
            {
                var (cc, cs) = ZeroLeft(s[j + 1, j - 1], s[j + 1, j]);
                RotateColumns(s, j - 1, cc, cs, 0, Math.Min(j + 1, n - 1));
                RotateColumns(t, j - 1, cc, cs, 0, j);
                RotateColumns(z, j - 1, cc, cs, 0, n - 1);
                s[j + 1, j - 1] = 0;
                t[j, j - 1] = 0;
            }
        }
        var (fc, fs) = ZeroLeft(s[hi, hi - 1], s[hi, hi]);
        RotateColumns(s, hi - 1, fc, fs, 0, hi);
        RotateColumns(t, hi - 1, fc, fs, 0, hi);
        RotateColumns(z, hi - 1, fc, fs, 0, n - 1);
        s[hi, hi - 1] = 0;
        t[hi, hi - 1] = 0;
        t[hi, hi] = 0;
    }

    /// <summary>The eigenvalue of the trailing 2 × 2 pencil closer to S[hi, hi]/T[hi, hi], the analogue of the Wilkinson shift.</summary>
    private static Complex Shift(Complex[,] s, Complex[,] t, int hi)
    {
        var m = hi - 1;
        Complex a11 = s[m, m], a12 = s[m, hi], a21 = s[hi, m], a22 = s[hi, hi];
        Complex b11 = t[m, m], b12 = t[m, hi], b22 = t[hi, hi];
        // M = A B⁻¹ with B⁻¹ = [[1/b11, −b12/(b11 b22)], [0, 1/b22]]
        var m11 = a11 / b11;
        var m12 = (a12 - a11 * b12 / b11) / b22;
        var m21 = a21 / b11;
        var m22 = (a22 - a21 * b12 / b11) / b22;
        var half = (m11 + m22) / 2;
        var root = Complex.Sqrt((m11 - m22) * (m11 - m22) / 4 + m12 * m21);
        var first = half + root;
        var second = half - root;
        var target = a22 / b22;
        return Complex.Abs(first - target) <= Complex.Abs(second - target) ? first : second;
    }

    /// <summary>One implicit single-shift QZ step on rows and columns lo..hi.</summary>
    private static void Step(Complex[,] s, Complex[,] t, Complex[,] q, Complex[,] z, int lo, int hi, Complex shift, int n)
    {
        for (var k = lo; k < hi; k++)
        {
            double c;
            Complex sn;
            if (k == lo)
                (c, sn) = ZeroSecond(s[lo, lo] - shift * t[lo, lo], s[lo + 1, lo]);
            else
            {
                (c, sn) = ZeroSecond(s[k, k - 1], s[k + 1, k - 1]);
            }
            RotateRows(s, k, k + 1, c, sn, k == lo ? lo : k - 1, n - 1);
            RotateRows(t, k, k + 1, c, sn, k, n - 1);
            AccumulateLeft(q, k, k + 1, c, sn);
            if (k > lo) s[k + 1, k - 1] = 0;
            var (cc, cs) = ZeroLeft(t[k + 1, k], t[k + 1, k + 1]);
            RotateColumns(t, k, cc, cs, 0, k + 1);
            RotateColumns(s, k, cc, cs, 0, Math.Min(k + 2, hi));
            RotateColumns(z, k, cc, cs, 0, n - 1);
            t[k + 1, k] = 0;
        }
    }

    private static GeneralizedEigenResult Finish(Complex[,] a, Complex[,] b, Complex[,] s, Complex[,] t, Complex[,] q, Complex[,] z, double normA, double normB,
        int iterations, ApproximationStatus status, string message, GeneralizedEigenOptions options, bool partial)
    {
        var n = a.GetLength(0);
        // Make each diagonal entry of T real and nonnegative by scaling the columns of S, T and Z by a unit phase.
        for (var j = 0; j < n; j++)
        {
            var d = t[j, j];
            var size = Complex.Abs(d);
            if (size == 0 || d.Imaginary == 0 && d.Real > 0) continue;
            var phase = Complex.Conjugate(d) / size;
            for (var i = 0; i < n; i++) { s[i, j] *= phase; t[i, j] *= phase; z[i, j] *= phase; }
            t[j, j] = size;
        }

        var reconstruction = Math.Max(
            Difference(Multiply(Multiply(q, s), ConjugateTranspose(z)), a) / Math.Max(normA, double.Epsilon),
            Difference(Multiply(Multiply(q, t), ConjugateTranspose(z)), b) / Math.Max(normB, double.Epsilon));
        var unitarity = Math.Max(Difference(Multiply(ConjugateTranspose(q), q), Identity(n)), Difference(Multiply(ConjugateTranspose(z), z), Identity(n)));
        var schur = new GeneralizedSchurForm(new(q), new(z), new(s), new(t));
        if (partial)
            return new(status, null, "qz", [], [], [], schur, reconstruction, unitarity, iterations, message);

        var scaleA = Math.Max(normA, double.Epsilon);
        var scaleB = Math.Max(normB, double.Epsilon);
        var pairTolerance = 100 * n * Epsilon;
        var pairs = ImmutableArray.CreateBuilder<GeneralizedPair>(n);
        for (var j = 0; j < n; j++)
        {
            var alpha = s[j, j];
            var beta = t[j, j].Real;
            var relativeAlpha = Complex.Abs(alpha) / scaleA;
            var relativeBeta = beta / scaleB;
            pairs.Add(new(alpha, beta, relativeBeta <= pairTolerance * Math.Max(relativeAlpha, relativeBeta) || beta == 0));
        }

        var vectors = ImmutableArray.CreateBuilder<Complex[]>(n);
        var residuals = ImmutableArray.CreateBuilder<double>(n);
        for (var j = 0; j < n; j++)
        {
            var x = Eigenvector(s, t, z, j, scaleA, scaleB);
            vectors.Add(x);
            residuals.Add(PairResidual(a, b, pairs[j].Alpha, pairs[j].Beta, x, normA, normB));
        }

        var notes = new List<string> { message };
        var singular = SingularPencil(a, b, pairs.ToImmutable(), normA, normB, options, out var singularWhy);
        if (singular)
            return new(ApproximationStatus.Unverified, ApproximationCodes.SingularPencil, "qz", pairs.ToImmutable(), vectors.ToImmutable(), residuals.ToImmutable(), schur,
                reconstruction, unitarity, iterations,
                $"The pencil is singular: {singularWhy} det(A − λB) vanishes for every λ, so its eigenvalues are not defined by the pairs; the Kronecker canonical form that describes it is not computed.");

        var near = pairs.Select(p => Math.Max(Complex.Abs(p.Alpha) / scaleA, p.Beta / scaleB)).Min();
        if (near < 1e-8)
        {
            status = ApproximationStatuses.Weakest(status, ApproximationStatus.Conditional);
            notes.Add(string.Create(CultureInfo.InvariantCulture,
                $"One pair has both α and β small relative to the norms ({near:G3}); the pencil is close to a singular one, so that eigenvalue is ill-determined."));
        }
        var worstResidual = residuals.Count == 0 ? 0 : residuals.Max();
        if (reconstruction > 1e3 * n * Epsilon || unitarity > 1e3 * n * Epsilon)
        {
            status = ApproximationStatuses.Weakest(status, ApproximationStatus.Unverified);
            notes.Add(string.Create(CultureInfo.InvariantCulture, $"The Schur form fails its check: reconstruction {reconstruction:G3}, unitarity {unitarity:G3}."));
        }
        var infinite = pairs.Count(static p => p.Infinite);
        notes.Add(string.Create(CultureInfo.InvariantCulture,
            $"{n - infinite} finite and {infinite} infinite eigenvalues; largest residual {worstResidual:G3}, reconstruction {reconstruction:G3}, unitarity {unitarity:G3}."));
        return new(status, null, "qz", pairs.ToImmutable(), vectors.ToImmutable(), residuals.ToImmutable(), schur, reconstruction, unitarity, iterations,
            string.Join(" ", notes));
    }

    /// <summary>
    /// Decides whether the pencil is singular, that is det(A − λB) ≡ 0. Three tests are used, each of which can only flag: a pair with α and β both at
    /// rounding level; a rank deficiency of [A B] or of [A; B] (a common null vector on either side); and, for pencils up to the sampled-rank limit, the
    /// smallest singular value of A − λB being at rounding level at n + 1 distinct points λ, which a regular pencil allows at no more than n points. The last
    /// test catches singular pencils whose stacked matrices have full rank.
    /// </summary>
    private static bool SingularPencil(Complex[,] a, Complex[,] b, ImmutableArray<GeneralizedPair> pairs, double normA, double normB, GeneralizedEigenOptions options, out string why)
    {
        var n = a.GetLength(0);
        var scaleA = Math.Max(normA, double.Epsilon);
        var scaleB = Math.Max(normB, double.Epsilon);
        var floor = 1e3 * n * Epsilon;
        if (normA == 0 && normB == 0) { why = "both matrices are zero;"; return true; }
        foreach (var pair in pairs)
            if (Complex.Abs(pair.Alpha) / scaleA <= floor && pair.Beta / scaleB <= floor)
            {
                why = "a generalized Schur pair has α and β both at rounding level;";
                return true;
            }

        var wide = new Complex[n, 2 * n];
        var tall = new Complex[2 * n, n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                wide[i, j] = a[i, j] / scaleA; wide[i, n + j] = b[i, j] / scaleB;
                tall[i, j] = a[i, j] / scaleA; tall[n + i, j] = b[i, j] / scaleB;
            }
        if (n <= options.SampledRankLimit)
        {
            if (SmallestSingularValue(wide, n) <= floor) { why = "A and B have a common left null vector;"; return true; }
            if (SmallestSingularValue(tall, n) <= floor) { why = "A and B have a common right null vector;"; return true; }
            var radius = Math.Max(normA, double.Epsilon) / Math.Max(normB, double.Epsilon);
            var all = true;
            for (var k = 0; k <= n && all; k++)
            {
                var angle = 2 * Math.PI * (k + 0.3819660112501051) / (n + 1);
                var lambda = Complex.FromPolarCoordinates(radius * (1 + 0.1 * k / (n + 1.0)), angle);
                var shifted = new Complex[n, n];
                for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) shifted[i, j] = a[i, j] - lambda * b[i, j];
                var scale = normA + Complex.Abs(lambda) * normB;
                all = SmallestSingularValue(shifted, n) <= floor * scale;
            }
            if (all) { why = $"A − λB is singular to rounding level at {n + 1} distinct sample points;"; return true; }
        }
        why = "";
        return false;
    }

    /// <summary>The smallest of the first <paramref name="count"/> singular values of a complex matrix, through the real embedding [[Re, −Im], [Im, Re]].</summary>
    private static double SmallestSingularValue(Complex[,] m, int count)
    {
        var rows = m.GetLength(0);
        var columns = m.GetLength(1);
        var embedded = new double[2 * rows][];
        for (var i = 0; i < 2 * rows; i++) embedded[i] = new double[2 * columns];
        for (var i = 0; i < rows; i++)
            for (var j = 0; j < columns; j++)
            {
                var v = m[i, j];
                embedded[i][j] = v.Real; embedded[i][columns + j] = -v.Imaginary;
                embedded[rows + i][j] = v.Imaginary; embedded[rows + i][columns + j] = v.Real;
            }
        var svd = DenseSpectral.SingularValueDecomposition(DenseMatrix.FromRows(embedded));
        if (!svd.IsOk) return double.PositiveInfinity;
        var values = svd.Value!.SingularValues.OrderByDescending(static v => v).ToArray();
        // Each singular value of the complex matrix appears twice in the embedding.
        var index = 2 * count - 1;
        return index < values.Length ? values[index] : 0;
    }

    /// <summary>A right eigenvector for pair j: back substitution in (β S − α T) y = 0 with y_j = 1, then x = Z y, normalized.</summary>
    private static Complex[] Eigenvector(Complex[,] s, Complex[,] t, Complex[,] z, int j, double scaleA, double scaleB)
    {
        var n = s.GetLength(0);
        Complex alpha = s[j, j];
        var beta = t[j, j].Real;
        var y = new Complex[n];
        y[j] = 1;
        var small = Epsilon * (Math.Abs(beta) * scaleA + Complex.Abs(alpha) * scaleB);
        for (var i = j - 1; i >= 0; i--)
        {
            Complex sum = 0;
            for (var k = i + 1; k <= j; k++) sum += (beta * s[i, k] - alpha * t[i, k]) * y[k];
            var d = beta * s[i, i] - alpha * t[i, i];
            if (Complex.Abs(d) < small) d = small == 0 ? Epsilon : small;
            y[i] = -sum / d;
        }
        var x = new Complex[n];
        for (var i = 0; i < n; i++)
        {
            Complex sum = 0;
            for (var k = 0; k <= j; k++) sum += z[i, k] * y[k];
            x[i] = sum;
        }
        var norm = Math.Sqrt(x.Sum(static v => v.Real * v.Real + v.Imaginary * v.Imaginary));
        if (norm > 0) for (var i = 0; i < n; i++) x[i] /= norm;
        return x;
    }

    /// <summary>‖βAx − αBx‖ / ((|β|‖A‖ + |α|‖B‖)‖x‖), the backward error of the pair (α, β) with vector x.</summary>
    public static double PairResidual(Complex[,] a, Complex[,] b, Complex alpha, double beta, Complex[] x, double normA, double normB)
    {
        var n = a.GetLength(0);
        var sum = 0.0;
        var xNorm = 0.0;
        for (var i = 0; i < n; i++)
        {
            Complex r = 0;
            for (var k = 0; k < n; k++) r += (beta * a[i, k] - alpha * b[i, k]) * x[k];
            sum += r.Real * r.Real + r.Imaginary * r.Imaginary;
            xNorm += x[i].Real * x[i].Real + x[i].Imaginary * x[i].Imaginary;
        }
        var denominator = (Math.Abs(beta) * normA + Complex.Abs(alpha) * normB) * Math.Sqrt(xNorm);
        return denominator == 0 ? Math.Sqrt(sum) : Math.Sqrt(sum) / denominator;
    }

    // ---- symmetric definite pencils -------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// A symmetric A with a symmetric positive definite B: with B = L Lᵀ the problem becomes the standard symmetric eigenproblem of C = L⁻¹ A L⁻ᵀ, whose
    /// eigenvalues are real, and x = L⁻ᵀ y. Refused when B is not positive definite.
    /// </summary>
    public static GeneralizedEigenResult SymmetricDefinite(DenseMatrix a, DenseMatrix b)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(b);
        if (!a.IsSquare || !b.IsSquare || a.Rows != b.Rows) return Refused("cholesky-reduction", "The pencil needs two square matrices of the same size.");
        if (!a.IsSymmetric() || !b.IsSymmetric()) return Refused("cholesky-reduction", "Both matrices must be symmetric for the Cholesky route.");
        var factor = b.Cholesky();
        if (!factor.IsOk) return Refused("cholesky-reduction", "B is not positive definite, so the Cholesky route does not apply; the QZ route handles this pencil.");
        var n = a.Rows;
        var l = factor.Value!.ToArrays();
        // W = L⁻¹ A, then C = W L⁻ᵀ = (L⁻¹ Wᵀ)ᵀ; C is symmetrized to remove rounding asymmetry.
        var w = new double[n][];
        for (var j = 0; j < n; j++) w[j] = ForwardSolve(l, a.Column(j));
        var wt = DenseMatrix.FromColumns(w); // columns of L⁻¹ A
        var c = new double[n][];
        for (var j = 0; j < n; j++) c[j] = ForwardSolve(l, wt.Row(j));
        var cm = DenseMatrix.FromColumns(c);
        var sym = new double[n][];
        for (var i = 0; i < n; i++) { sym[i] = new double[n]; for (var j = 0; j < n; j++) sym[i][j] = (cm[i, j] + cm[j, i]) / 2; }
        var eigen = DenseSpectral.SymmetricEigenSystem(DenseMatrix.FromRows(sym));
        if (!eigen.IsOk) return Refused("cholesky-reduction", eigen.Diagnostic ?? "The symmetric eigensolver failed.");
        var ac = ToComplex(a);
        var bc = ToComplex(b);
        var normA = a.FrobeniusNorm();
        var normB = b.FrobeniusNorm();
        var pairs = ImmutableArray.CreateBuilder<GeneralizedPair>(n);
        var vectors = ImmutableArray.CreateBuilder<Complex[]>(n);
        var residuals = ImmutableArray.CreateBuilder<double>(n);
        for (var k = 0; k < n; k++)
        {
            var x = BackSolveTranspose(l, eigen.Value!.Vectors.Column(k));
            var norm = Math.Sqrt(x.Sum(static v => v * v));
            var xc = x.Select(v => new Complex(v / norm, 0)).ToArray();
            var lambda = eigen.Value.Values[k];
            pairs.Add(new(lambda, 1, false));
            vectors.Add(xc);
            residuals.Add(PairResidual(ac, bc, lambda, 1, xc, normA, normB));
        }
        var worst = residuals.Max();
        var status = worst <= 1e3 * n * Epsilon ? ApproximationStatus.Numerical : ApproximationStatus.Unverified;
        return new(status, null, "cholesky-reduction", pairs.ToImmutable(), vectors.ToImmutable(), residuals.ToImmutable(), null, 0, 0, 0,
            string.Create(CultureInfo.InvariantCulture, $"B = L Lᵀ reduced the pencil to a symmetric eigenproblem; {n} real eigenvalues, largest residual {worst:G3}."));
    }

    private static double[] ForwardSolve(double[][] l, double[] rhs)
    {
        var n = rhs.Length;
        var x = new double[n];
        for (var i = 0; i < n; i++)
        {
            var sum = rhs[i];
            for (var k = 0; k < i; k++) sum -= l[i][k] * x[k];
            x[i] = sum / l[i][i];
        }
        return x;
    }

    private static double[] BackSolveTranspose(double[][] l, double[] rhs)
    {
        var n = rhs.Length;
        var x = new double[n];
        for (var i = n - 1; i >= 0; i--)
        {
            var sum = rhs[i];
            for (var k = i + 1; k < n; k++) sum -= l[k][i] * x[k];
            x[i] = sum / l[i][i];
        }
        return x;
    }

    // ---- exact pencils ----------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The determinant polynomial det(A − λB) of a pencil with rational entries, by exact determinants at λ = 0, 1, ..., n and exact interpolation. The
    /// pencil is singular exactly when the polynomial is identically zero; otherwise n minus its degree is the number of infinite eigenvalues. The finite
    /// eigenvalues are the roots of the polynomial, found numerically.
    /// </summary>
    public static ExactPencil? Exact(ExactMatrix a, ExactMatrix b)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(b);
        if (!a.IsSquare || !b.IsSquare || a.Rows != b.Rows || a.Rows > ExactDimensionLimit) return null;
        var n = a.Rows;
        var values = new Rational[n + 1];
        for (var k = 0; k <= n; k++)
        {
            var shifted = a - new Rational(k, 1) * b;
            var det = shifted.Determinant();
            if (!det.IsOk) return null;
            values[k] = det.Value;
        }
        // Newton divided differences at the nodes 0..n, then expansion into monomial coefficients.
        var dd = (Rational[])values.Clone();
        for (var level = 1; level <= n; level++)
            for (var i = n; i >= level; i--)
                dd[i] = (dd[i] - dd[i - 1]) / new Rational(level, 1);
        var coefficients = new Rational[n + 1];
        for (var i = 0; i <= n; i++) coefficients[i] = Rational.Zero;
        var basis = new Rational[n + 1];
        basis[0] = Rational.One;
        for (var i = 1; i <= n; i++) basis[i] = Rational.Zero;
        for (var i = 0; i <= n; i++)
        {
            for (var k = 0; k <= i; k++) coefficients[k] += dd[i] * basis[k];
            // basis *= (λ − i)
            for (var k = i + 1; k >= 1; k--) if (k <= n) basis[k] = basis[k - 1] - new Rational(i, 1) * basis[k];
            basis[0] = -new Rational(i, 1) * basis[0];
        }
        var degree = -1;
        for (var k = n; k >= 0; k--) if (coefficients[k] != Rational.Zero) { degree = k; break; }
        if (degree < 0)
            return new([.. coefficients], true, -1, 0, [], "det(A − λB) is identically zero: the pencil is singular.");
        var roots = ImmutableArray<Complex>.Empty;
        if (degree >= 1)
        {
            var lead = ExactMatrix.ToDouble(coefficients[degree]);
            var companion = new double[degree][];
            for (var i = 0; i < degree; i++) companion[i] = new double[degree];
            for (var i = 1; i < degree; i++) companion[i][i - 1] = 1;
            for (var i = 0; i < degree; i++) companion[i][degree - 1] = -ExactMatrix.ToDouble(coefficients[i]) / lead;
            var eig = DenseSpectral.Eigenvalues(DenseMatrix.FromRows(companion));
            if (eig.IsOk) roots = [.. eig.Value!];
        }
        return new([.. coefficients], false, degree, n - degree, roots,
            $"det(A − λB) has degree {degree}, so the pencil has {degree} finite and {n - degree} infinite eigenvalues.");
    }

    // ---- dispatcher -------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Chooses the route: the Cholesky reduction for a symmetric A with a symmetric positive definite B, otherwise QZ. A singular pencil found by the exact
    /// determinant polynomial (when exact entries are given) overrides a numerical verdict.
    /// </summary>
    public static GeneralizedEigenResult Solve(DenseMatrix a, DenseMatrix b, ExactMatrix? exactA = null, ExactMatrix? exactB = null)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(b);
        if (exactA is not null && exactB is not null && Exact(exactA, exactB) is { Singular: true } exact)
            return new(ApproximationStatus.Exact, ApproximationCodes.SingularPencil, "exact-determinant", [], [], [], null, 0, 0, 0,
                exact.Message + " The Kronecker canonical form that describes it is not computed.");
        if (a.IsSquare && b.IsSquare && a.Rows == b.Rows && a.IsSymmetric() && b.IsSymmetric() && b.Cholesky().IsOk)
            return SymmetricDefinite(a, b);
        return Qz(a, b);
    }

    // ---- rotations and small helpers --------------------------------------------------------------------------------------------------------------

    /// <summary>A rotation [[c, s], [−s̄, c]] with c real that maps (x, y) to (r, 0).</summary>
    private static (double C, Complex S) ZeroSecond(Complex x, Complex y)
    {
        var ay = Complex.Abs(y);
        if (ay == 0) return (1, Complex.Zero);
        var ax = Complex.Abs(x);
        if (ax == 0) return (0, Complex.Conjugate(y) / ay);
        var r = Hypot(ax, ay);
        return (ax / r, x / ax * Complex.Conjugate(y) / r);
    }

    /// <summary>A rotation R = [[c, s], [−s̄, c]] with c real such that the row (x, y) R = (0, r).</summary>
    private static (double C, Complex S) ZeroLeft(Complex x, Complex y)
    {
        var ax = Complex.Abs(x);
        if (ax == 0) return (1, Complex.Zero);
        var ay = Complex.Abs(y);
        if (ay == 0) return (0, Complex.Conjugate(x) / ax);
        var r = Hypot(ax, ay);
        return (ay / r, Complex.Conjugate(x) * y / (ay * r));
    }

    private static double Hypot(double x, double y)
    {
        var big = Math.Max(x, y);
        var small = Math.Min(x, y);
        if (big == 0) return 0;
        var ratio = small / big;
        return big * Math.Sqrt(1 + ratio * ratio);
    }

    private static void RotateRows(Complex[,] m, int i, int k, double c, Complex s, int from, int to)
    {
        var sc = Complex.Conjugate(s);
        for (var j = from; j <= to; j++)
        {
            var x = m[i, j];
            var y = m[k, j];
            m[i, j] = c * x + s * y;
            m[k, j] = -sc * x + c * y;
        }
    }

    /// <summary>Q ← Q Gᴴ for a row rotation G applied on the left of the pencil, so that Qᴴ A Z stays equal to S.</summary>
    private static void AccumulateLeft(Complex[,] q, int i, int k, double c, Complex s)
    {
        var n = q.GetLength(0);
        var sc = Complex.Conjugate(s);
        for (var r = 0; r < n; r++)
        {
            var x = q[r, i];
            var y = q[r, k];
            q[r, i] = c * x + sc * y;
            q[r, k] = -s * x + c * y;
        }
    }

    /// <summary>Applies R = [[c, s], [−s̄, c]] on the right to columns k and k + 1, rows from..to.</summary>
    private static void RotateColumns(Complex[,] m, int k, double c, Complex s, int from, int to)
    {
        var sc = Complex.Conjugate(s);
        for (var r = from; r <= to; r++)
        {
            var x = m[r, k];
            var y = m[r, k + 1];
            m[r, k] = c * x - sc * y;
            m[r, k + 1] = s * x + c * y;
        }
    }

    internal static Complex[,] ToComplex(DenseMatrix m)
    {
        var result = new Complex[m.Rows, m.Columns];
        for (var i = 0; i < m.Rows; i++) for (var j = 0; j < m.Columns; j++) result[i, j] = m[i, j];
        return result;
    }

    private static Complex[,] Identity(int n)
    {
        var result = new Complex[n, n];
        for (var i = 0; i < n; i++) result[i, i] = 1;
        return result;
    }

    private static Complex[,] Multiply(Complex[,] x, Complex[,] y)
    {
        var n = x.GetLength(0);
        var m = y.GetLength(1);
        var inner = x.GetLength(1);
        var result = new Complex[n, m];
        for (var i = 0; i < n; i++)
            for (var k = 0; k < inner; k++)
            {
                var v = x[i, k];
                if (v == Complex.Zero) continue;
                for (var j = 0; j < m; j++) result[i, j] += v * y[k, j];
            }
        return result;
    }

    private static Complex[,] ConjugateTranspose(Complex[,] x)
    {
        var result = new Complex[x.GetLength(1), x.GetLength(0)];
        for (var i = 0; i < x.GetLength(0); i++) for (var j = 0; j < x.GetLength(1); j++) result[j, i] = Complex.Conjugate(x[i, j]);
        return result;
    }

    private static double Difference(Complex[,] x, Complex[,] y)
    {
        var sum = 0.0;
        for (var i = 0; i < x.GetLength(0); i++)
            for (var j = 0; j < x.GetLength(1); j++)
            {
                var d = x[i, j] - y[i, j];
                sum += d.Real * d.Real + d.Imaginary * d.Imaginary;
            }
        return Math.Sqrt(sum);
    }

    private static double Frobenius(Complex[,] x)
    {
        var sum = 0.0;
        foreach (var v in x) sum += v.Real * v.Real + v.Imaginary * v.Imaginary;
        return Math.Sqrt(sum);
    }

    private static bool IsFinite(Complex z) => double.IsFinite(z.Real) && double.IsFinite(z.Imaginary);

    private static GeneralizedEigenResult Refused(string method, string message)
        => new(ApproximationStatus.Unverified, "refused", method, [], [], [], null, 0, 0, 0, message);
}
