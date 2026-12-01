using VoltaMathEngine.LinearAlgebra;

namespace VoltaMathEngine.StructuredLinearAlgebra;

/// <summary>Ritz values θ₁ ≤ … ≤ θₖ of A on a subspace, each an upper bound for λᵢ (Courant–Fischer), with the residual norms ‖Ayᵢ − θᵢyᵢ‖.</summary>
internal sealed record RitzBounds(double[] RitzValues, double[] Residuals);

/// <summary>
/// Cauchy interlacing between A and the principal submatrix that deletes the rows and columns in Removed (0-based), with the largest violation (zero
/// up to rounding). Deleting r indices gives λᵢ ≤ μᵢ ≤ λᵢ₊ᵣ; for n = 1 the submatrix is empty and the statement is vacuous.
/// </summary>
internal sealed record Interlacing(double[] Full, double[] Leading, int[] Removed, bool Holds, double LargestViolation, double Tolerance)
{
    public bool Vacuous => Leading.Length == 0;
}

/// <summary>A Rayleigh quotient with its residual and, given a lower bound a for λ₂ above ρ, the Kato–Temple lower bound for λ₁.</summary>
internal sealed record KatoTemple(double Rho, double Residual, double Upper, double? Lower, double? Gap, double? SecondEigenvalue = null);

/// <summary>
/// Variational bounds for the eigenvalues of a real symmetric or complex Hermitian matrix. A Hermitian H = A + iB is handled through its real form
/// [[A, −B], [B, A]], which is symmetric exactly when H is Hermitian and has each eigenvalue of H twice; a complex vector x = u + iv becomes (u, v),
/// which keeps x*Hx and ‖Hx − ρx‖, and a complex basis Q = U + iV becomes [[U, −V], [V, U]], whose span is the real form of the complex span. Rayleigh–Ritz on any subspace of dimension k gives upper bounds θᵢ ≥ λᵢ for
/// the k smallest eigenvalues; Cauchy interlacing brackets the eigenvalues of a principal submatrix; and Kato–Temple turns a Rayleigh quotient ρ
/// with residual ε and a lower bound a &gt; ρ for λ₂ into the two-sided enclosure ρ − ε²/(a − ρ) ≤ λ₁ ≤ ρ. Each bound holds in exact arithmetic;
/// in floating point it is shifted by the rounding of the products it is formed from, so none is certified.
/// </summary>
internal static class VariationalEigen
{
    /// <summary>Requires A + iB Hermitian: A symmetric and B antisymmetric (so its diagonal is zero).</summary>
    internal static void RequireHermitian(DenseMatrix a, DenseMatrix? b)
    {
        if (!a.IsSquare) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The matrix must be square.");
        if (b is not null && (b.Rows != a.Rows || b.Columns != a.Columns)) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The real and imaginary parts must have the same size.");
        var scale = a.FrobeniusNorm() + (b?.FrobeniusNorm() ?? 0);
        var tolerance = 1e-12 * Math.Max(1, scale);
        for (var i = 0; i < a.Rows; i++)
        {
            if (b is not null && Math.Abs(b[i, i]) > tolerance)
                throw new StructuredRefusal(StructuredCodes.NotSymmetric, $"Diagonal entry ({i + 1}, {i + 1}) is not real, so the matrix is not Hermitian and the variational characterization of its eigenvalues does not apply.");
            for (var j = i + 1; j < a.Columns; j++)
                if (Math.Abs(a[i, j] - a[j, i]) > tolerance || (b is not null && Math.Abs(b[i, j] + b[j, i]) > tolerance))
                    throw new StructuredRefusal(StructuredCodes.NotSymmetric, b is null
                        ? $"Entries ({i + 1}, {j + 1}) and ({j + 1}, {i + 1}) differ, so the matrix is not symmetric and the variational characterization of its eigenvalues does not apply."
                        : $"Entry ({j + 1}, {i + 1}) is not the conjugate of entry ({i + 1}, {j + 1}), so the matrix is not Hermitian and the variational characterization of its eigenvalues does not apply.");
        }
    }

    /// <summary>The real form [[A, −B], [B, A]] of A + iB, or A itself when B is absent.</summary>
    internal static DenseMatrix Realify(DenseMatrix a, DenseMatrix? b)
    {
        if (b is null) return a;
        int m = a.Rows, n = a.Columns;
        var data = new double[4 * m * n];
        for (var i = 0; i < m; i++)
            for (var j = 0; j < n; j++)
            {
                data[i * 2 * n + j] = a[i, j];
                data[i * 2 * n + n + j] = -b[i, j];
                data[(m + i) * 2 * n + j] = b[i, j];
                data[(m + i) * 2 * n + n + j] = a[i, j];
            }
        return new DenseMatrix(2 * m, 2 * n, data);
    }

    private static DenseMatrix Zero(DenseMatrix like) => new(like.Rows, like.Columns, new double[like.Rows * like.Columns]);

    /// <summary>The real form's sorted eigenvalues come in equal pairs; each pair is one eigenvalue of the Hermitian matrix.</summary>
    private static double[] Halve(double[] doubled) => Enumerable.Range(0, doubled.Length / 2).Select(i => 0.5 * (doubled[2 * i] + doubled[2 * i + 1])).ToArray();

    private static double[] Eigenvalues(DenseMatrix a)
    {
        var eig = DenseSpectral.SymmetricEigenSystem(a);
        if (!eig.IsOk) throw new StructuredRefusal(StructuredCodes.InvalidDomain, eig.Diagnostic ?? "The symmetric eigensolver failed.");
        return eig.Value!.Values.OrderBy(static v => v).ToArray();
    }

    /// <summary>Rayleigh–Ritz on the column span of Q (orthonormalized here by modified Gram–Schmidt).</summary>
    internal static RitzBounds RayleighRitz(DenseMatrix a, DenseMatrix q, DenseMatrix? aImaginary = null, DenseMatrix? qImaginary = null)
    {
        RequireHermitian(a, aImaginary);
        if (q.Rows != a.Rows) throw new StructuredRefusal(StructuredCodes.InvalidArgument, $"The subspace basis has {q.Rows} rows but the matrix has order {a.Rows}.");
        if (aImaginary is not null || qImaginary is not null)
        {
            // the real form of the complex span has twice the dimension and each Ritz value twice
            var real = RayleighRitz(Realify(a, aImaginary ?? Zero(a)), Realify(q, qImaginary ?? Zero(q)));
            return new(Halve(real.RitzValues), Enumerable.Range(0, real.Residuals.Length / 2).Select(i => Math.Max(real.Residuals[2 * i], real.Residuals[2 * i + 1])).ToArray());
        }
        var basis = new List<double[]>();
        for (var j = 0; j < q.Columns; j++)
        {
            var v = q.Column(j);
            var original = Norm(v);
            for (var pass = 0; pass < 2; pass++)
                foreach (var u in basis)
                {
                    var dot = Dot(u, v);
                    for (var i = 0; i < v.Length; i++) v[i] -= dot * u[i];
                }
            var norm = Norm(v);
            if (!(norm > 1e-10 * original))
                throw new StructuredRefusal(StructuredCodes.InvalidArgument, $"Column {j + 1} of the subspace basis depends on the earlier columns, so the subspace has smaller dimension than its column count.");
            basis.Add(v.Select(x => x / norm).ToArray());
        }
        var k = basis.Count;
        var av = basis.Select(a.Multiply).ToArray();
        var h = new double[k * k];
        for (var i = 0; i < k; i++)
            for (var j = 0; j < k; j++)
                h[i * k + j] = 0.5 * (Dot(basis[i], av[j]) + Dot(basis[j], av[i]));
        var small = DenseSpectral.SymmetricEigenSystem(new DenseMatrix(k, k, h));
        if (!small.IsOk) throw new StructuredRefusal(StructuredCodes.InvalidDomain, small.Diagnostic ?? "The projected eigensolver failed.");
        var order = Enumerable.Range(0, k).OrderBy(i => small.Value!.Values[i]).ToArray();
        var theta = order.Select(i => small.Value!.Values[i]).ToArray();
        var residuals = new double[k];
        for (var r = 0; r < k; r++)
        {
            var w = small.Value!.Vectors.Column(order[r]);
            var y = new double[a.Rows];
            var ay = new double[a.Rows];
            for (var c = 0; c < k; c++)
                for (var i = 0; i < a.Rows; i++) { y[i] += w[c] * basis[c][i]; ay[i] += w[c] * av[c][i]; }
            residuals[r] = Norm(ay.Select((v, i) => v - theta[r] * y[i]).ToArray());
        }
        return new(theta, residuals);
    }

    /// <summary>
    /// Checks λᵢ(A) ≤ μᵢ ≤ λᵢ₊ᵣ(A) for the eigenvalues μ of the principal submatrix that deletes the r rows and columns in removed (0-based; the
    /// default deletes the last, giving the leading submatrix of order n − 1).
    /// </summary>
    internal static Interlacing Cauchy(DenseMatrix a, DenseMatrix? imaginary = null, IReadOnlyCollection<int>? removed = null)
    {
        RequireHermitian(a, imaginary);
        var n = a.Rows;
        if (n == 0) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The matrix is empty.");
        var drop = (removed ?? [n - 1]).Distinct().OrderBy(static i => i).ToArray();
        if (drop.Length == 0) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "At least one row and column must be deleted.");
        if (drop.Any(i => i < 0 || i >= n)) throw new StructuredRefusal(StructuredCodes.InvalidArgument, $"The deleted indices must lie between 1 and {n}.");
        var full = HermitianEigenvalues(a, imaginary);
        var keep = Enumerable.Range(0, n).Except(drop).ToArray();
        var k = keep.Length;
        var r = drop.Length;
        if (k == 0) return new(full, [], drop, true, 0, 0);
        DenseMatrix Sub(DenseMatrix m) => new(k, k, keep.SelectMany(i => keep.Select(j => m[i, j])).ToArray());
        var leading = HermitianEigenvalues(Sub(a), imaginary is null ? null : Sub(imaginary));
        var tolerance = 64 * n * 2.220446049250313e-16 * Math.Max(Math.Abs(full[0]), Math.Abs(full[^1]));
        double worst = 0;
        for (var i = 0; i < k; i++)
        {
            worst = Math.Max(worst, full[i] - leading[i]);
            worst = Math.Max(worst, leading[i] - full[i + r]);
        }
        return new(full, leading, drop, worst <= tolerance, Math.Max(0, worst), tolerance);
    }

    private static double[] HermitianEigenvalues(DenseMatrix a, DenseMatrix? imaginary)
        => imaginary is null ? Eigenvalues(a) : Halve(Eigenvalues(Realify(a, imaginary)));

    /// <summary>
    /// The Rayleigh quotient ρ = xᵀAx/xᵀx, the residual ε = ‖Ax − ρx‖/‖x‖ and the upper bound λ₁ ≤ ρ; given a with ρ &lt; a ≤ λ₂, also the Kato–Temple
    /// lower bound λ₁ ≥ ρ − ε²/(a − ρ). The lower bound is only as good as the caller's a, which is not checked.
    /// </summary>
    internal static KatoTemple Bound(DenseMatrix a, IReadOnlyList<double> x, double? lowerForSecond, DenseMatrix? aImaginary = null, IReadOnlyList<double>? xImaginary = null)
        => Bound(a, x, lowerForSecond, aImaginary, xImaginary, realForm: false);

    private static KatoTemple Bound(DenseMatrix a, IReadOnlyList<double> x, double? lowerForSecond, DenseMatrix? aImaginary, IReadOnlyList<double>? xImaginary, bool realForm)
    {
        RequireHermitian(a, aImaginary);
        if (aImaginary is not null || xImaginary is not null)
        {
            if (x.Count != a.Rows || (xImaginary is not null && xImaginary.Count != x.Count))
                throw new StructuredRefusal(StructuredCodes.InvalidArgument, $"The vector has {x.Count} entries but the matrix has order {a.Rows}.");
            // x*Hx and ‖Hx − ρx‖ for x = u + iv equal the real form's values at (u, v)
            return Bound(Realify(a, aImaginary ?? Zero(a)), [.. x, .. xImaginary ?? new double[x.Count]], lowerForSecond, null, null, realForm: true);
        }
        if (x.Count != a.Rows) throw new StructuredRefusal(StructuredCodes.InvalidArgument, $"The vector has {x.Count} entries but the matrix has order {a.Rows}.");
        var norm = Norm(x);
        if (!(norm > 0)) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The vector must be nonzero.");
        var v = x.Select(c => c / norm).ToArray();
        var av = a.Multiply(v);
        var rho = Dot(v, av);
        var residual = Norm(av.Select((c, i) => c - rho * v[i]).ToArray());
        if (lowerForSecond is not { } bound) return new(rho, residual, rho, null, null);
        if (!(bound > rho))
            throw new StructuredRefusal(StructuredCodes.InvalidParameters, $"The lower bound a = {bound:G6} for λ₂ must exceed the Rayleigh quotient ρ = {rho:G6}; otherwise Kato–Temple gives no lower bound.");
        // a must be at most λ₂ for the bound to be proved; it is checked against the direct eigensolver, with a rounding allowance
        // the real form has each eigenvalue of the Hermitian matrix twice, so its pairs are merged before λ₂ is read
        var eigenvalues = realForm ? Halve(Eigenvalues(a)) : Eigenvalues(a);
        if (eigenvalues.Length < 2) throw new StructuredRefusal(StructuredCodes.InvalidParameters, "A matrix of order 1 has no λ₂; its only eigenvalue is ρ itself.");
        var second = eigenvalues[1];
        var allowance = 64 * eigenvalues.Length * 2.220446049250313e-16 * Math.Max(Math.Abs(eigenvalues[0]), Math.Abs(eigenvalues[^1]));
        if (bound > second + allowance)
            throw new StructuredRefusal(StructuredCodes.InvalidParameters, $"The lower bound a = {bound:G6} for λ₂ exceeds λ₂ = {second:G10} from the direct eigensolver, so the Kato–Temple bound would be unproved; give an a with ρ < a ≤ λ₂.");
        return new(rho, residual, rho, rho - residual * residual / (bound - rho), bound - rho, second);
    }

    private static double Dot(IReadOnlyList<double> a, IReadOnlyList<double> b)
    {
        double sum = 0;
        for (var i = 0; i < a.Count; i++) sum += a[i] * b[i];
        return sum;
    }

    private static double Norm(IReadOnlyList<double> a) => Math.Sqrt(Dot(a, a));
}
