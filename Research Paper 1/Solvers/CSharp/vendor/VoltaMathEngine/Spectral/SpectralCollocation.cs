using VoltaMathEngine.LinearAlgebra;

namespace VoltaMathEngine.Spectral;

/// <summary>A Chebyshev collocation solution of a two-point boundary value problem at the nodes of the last N, with the doubling history.</summary>
public sealed record SpectralBoundarySolution(int N, double[] Nodes, double[] Values, bool Converged, double Agreement, double RoundoffEstimate, ObservedConvergence Convergence);

/// <summary>One computed eigenpair: λ, the residual ‖Av − λBv‖∞ for ‖v‖∞ = 1 with the same matrices, the residual relative to ‖A‖∞, and its grade.</summary>
public sealed record SpectralEigenpair(int Index, double Value, double ImaginaryPart, double Residual, double RelativeResidual, bool Reliable);

/// <summary>
/// The first eigenvalues of a Sturm–Liouville problem by Chebyshev collocation: the pairs at the last N, the number of doublings, whether the first
/// requested modes agreed between the last two N, and the largest change between them.
/// </summary>
public sealed record SpectralEigenSolution(int N, IReadOnlyList<SpectralEigenpair> Pairs, bool Converged, double Agreement, IReadOnlyList<int> Sizes);

/// <summary>
/// Chebyshev collocation for linear second-order boundary value problems p y″ + q y′ + r y = f with Dirichlet values, and for Sturm–Liouville
/// eigenproblems −(p u′)′ + q u = λ w u with homogeneous Dirichlet conditions. The second-derivative operator is built on the full grid (D², or
/// D·diag(p)·D) and the boundary rows and columns are deleted after the product, not before. The eigenvalues come from a dense general eigensolver
/// (Hessenberg reduction and the Francis double-shift QR iteration of the linear algebra provider); every eigenpair carries its residual with the same
/// matrices, and a mode beyond about 2N/π is graded unreliable and is never promoted.
/// </summary>
public static class SpectralCollocation
{
    /// <summary>The first N of the doubling sequence.</summary>
    public const int StartN = 16;

    /// <summary>
    /// The largest N the doubling may reach. The dense eigensolve stores the (N − 1)² operator, its Schur factors and a factorization for inverse
    /// iteration, about 5·8·N² bytes, and costs O(N³); at 256 that is about 2.6 MB and well under a second.
    /// </summary>
    public const int MaximumN = 256;

    /// <summary>The memory budget for the dense matrices of one solve, in bytes. An explicit N whose matrices exceed it is refused as resource-limited.</summary>
    public const long DenseBudgetBytes = 64L * 1024 * 1024;

    /// <summary>The relative agreement between successive N at which doubling stops.</summary>
    public const double Tolerance = 1e-10;

    /// <summary>The relative residual above which an eigenpair is not reliable even inside the resolved range.</summary>
    public const double ResidualLimit = 1e-8;

    /// <summary>The bytes the dense matrices of an N-point eigensolve occupy: five (N − 1)² arrays of doubles.</summary>
    public static long DenseBytes(int n) => 5L * 8 * (n - 1) * (long)(n - 1);

    /// <summary>The number of modes an N-point Chebyshev discretization resolves: modes up to 2N/π are reliable.</summary>
    public static int ResolvedModes(int n) => (int)Math.Floor(2.0 * n / Math.PI);

    // ---- boundary value problems ------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Solves p y″ + q y′ + r y = f on [a, b] with y(a) = ya and y(b) = yb at one N: the interior rows of diag(p)D² + diag(q)D + diag(r) with the
    /// known boundary values moved to the right side.
    /// </summary>
    public static double[] SolveBoundaryValue(Func<double, double> p, Func<double, double> q, Func<double, double> r, Func<double, double> f, double a, double b, double ya, double yb, int n)
    {
        SpectralDifferentiation.RequireN(n, MaximumN);
        var x = SpectralDifferentiation.MappedPoints(n, a, b);
        var d = SpectralDifferentiation.MappedMatrix(n, a, b);
        var d2 = SpectralDifferentiation.Multiply(d, d);
        var (pv, qv, rv, fv) = (SpectralDifferentiation.Sample(p, x), SpectralDifferentiation.Sample(q, x), SpectralDifferentiation.Sample(r, x), SpectralDifferentiation.Sample(f, x));
        var m = n - 1;
        var system = new double[m, m];
        var rhs = new double[m];
        // node 0 is x = b and node N is x = a
        for (var i = 1; i < n; i++)
        {
            double Row(int j) => pv[i] * d2[i, j] + qv[i] * d[i, j] + (i == j ? rv[i] : 0);
            for (var j = 1; j < n; j++) system[i - 1, j - 1] = Row(j);
            rhs[i - 1] = fv[i] - Row(0) * yb - Row(n) * ya;
        }
        var interior = Solve(system, rhs) ?? throw new SpectralException(SpectralCodes.InvalidArgument,
            "the collocation matrix is singular, so the boundary value problem has no unique solution (the homogeneous problem has a nontrivial solution).");
        var values = new double[n + 1];
        values[0] = yb;
        values[n] = ya;
        Array.Copy(interior, 0, values, 1, m);
        return values;
    }

    /// <summary>Doubles N from <see cref="StartN"/> until the solutions at N and 2N agree on the shared nodes to the tolerance, or N reaches its maximum.</summary>
    public static SpectralBoundarySolution BoundaryValue(Func<double, double> p, Func<double, double> q, Func<double, double> r, Func<double, double> f, double a, double b, double ya, double yb)
    {
        var sizes = new List<int>();
        var differences = new List<double>();
        var n = StartN;
        var previous = SolveBoundaryValue(p, q, r, f, a, b, ya, yb, n);
        while (true)
        {
            var next = SolveBoundaryValue(p, q, r, f, a, b, ya, yb, 2 * n);
            var difference = 0.0;
            for (var j = 0; j <= n; j++) difference = Math.Max(difference, Math.Abs(previous[j] - next[2 * j]));
            sizes.Add(n);
            differences.Add(difference);
            var scale = Math.Max(1, next.Max(Math.Abs));
            var roundoff = RoundoffEstimate(2 * n, a, b, scale);
            var converged = difference <= Math.Max(Tolerance * scale, roundoff);
            if (converged || 4 * n > MaximumN)
                return new SpectralBoundarySolution(2 * n, SpectralDifferentiation.MappedPoints(2 * n, a, b), next, converged, difference, roundoff,
                    SpectralDifferentiation.Classify(sizes, differences, roundoff));
            previous = next;
            n *= 2;
        }
    }

    /// <summary>The roundoff level of a second-order collocation solution: ε times the norm of the scaled D² (which grows like N⁴) times the solution size, over the N² that the solve recovers in practice.</summary>
    private static double RoundoffEstimate(int n, double a, double b, double scale)
    {
        var jacobian = 2.0 / (b - a);
        return 100 * SpectralDifferentiation.Epsilon * n * (double)n * Math.Max(1, jacobian * jacobian) * scale;
    }

    // ---- eigenproblems ----------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The eigenpairs of −(p u′)′ + q u = λ w u, u(a) = u(b) = 0, at one N. A = −D·diag(p)·D + diag(q) on the full grid with the boundary rows and
    /// columns removed afterwards, B = diag(w) on the interior; the eigenvalues of B⁻¹A come from the real Schur form, each eigenvector from inverse
    /// iteration, and the residual ‖Av − λBv‖∞ (‖v‖∞ = 1) uses the same A and B. Modes are ordered by real part; the first <paramref name="count"/> are returned.
    /// </summary>
    public static IReadOnlyList<SpectralEigenpair> Eigenpairs(Func<double, double> p, Func<double, double> q, Func<double, double> w, double a, double b, int n, int count)
    {
        SpectralDifferentiation.RequireN(n, int.MaxValue);
        if (DenseBytes(n) > DenseBudgetBytes)
            throw new SpectralException(SpectralCodes.ResourceLimited,
                $"N = {n} needs about {DenseBytes(n) / (1024.0 * 1024.0):0} MB for the dense eigensolve, above the budget of {DenseBudgetBytes / (1024 * 1024)} MB.");
        if (count < 1 || count > n - 1) throw new SpectralException(SpectralCodes.InvalidArgument, $"an {n}-point discretization has {n - 1} eigenvalues; ask for 1 to {n - 1}.");
        var x = SpectralDifferentiation.MappedPoints(n, a, b);
        var d = SpectralDifferentiation.MappedMatrix(n, a, b);
        var (pv, qv, wv) = (SpectralDifferentiation.Sample(p, x), SpectralDifferentiation.Sample(q, x), SpectralDifferentiation.Sample(w, x));
        var pd = new double[n + 1, n + 1];
        for (var i = 0; i <= n; i++) for (var j = 0; j <= n; j++) pd[i, j] = pv[i] * d[i, j];
        var full = SpectralDifferentiation.Multiply(d, pd);
        var m = n - 1;
        var operatorA = new double[m, m];
        var weights = new double[m];
        for (var i = 0; i < m; i++)
        {
            weights[i] = wv[i + 1];
            for (var j = 0; j < m; j++) operatorA[i, j] = -full[i + 1, j + 1] + (i == j ? qv[i + 1] : 0);
        }
        var c = new double[m * m];
        for (var i = 0; i < m; i++) for (var j = 0; j < m; j++) c[i * m + j] = operatorA[i, j] / weights[i];
        var schur = DenseSpectral.RealSchur(new DenseMatrix(m, m, c));
        if (!schur.IsOk) throw new SpectralException(SpectralCodes.NotConverged, $"the dense eigensolver failed at N = {n}: {schur.Diagnostic}");
        var values = schur.Value!.Eigenvalues().OrderBy(static z => z.Real).ThenBy(static z => Math.Abs(z.Imaginary)).ToArray();
        var normA = SpectralDifferentiation.NormInfinity(operatorA);
        var resolved = ResolvedModes(n);
        var pairs = new List<SpectralEigenpair>();
        for (var k = 0; k < count; k++)
        {
            var lambda = values[k];
            var vector = InverseIteration(operatorA, weights, lambda.Real);
            var residual = 0.0;
            for (var i = 0; i < m; i++)
            {
                var row = 0.0;
                for (var j = 0; j < m; j++) row += operatorA[i, j] * vector[j];
                residual = Math.Max(residual, Math.Abs(row - lambda.Real * weights[i] * vector[i]));
            }
            var relative = residual / Math.Max(normA, double.Epsilon);
            var reliable = k + 1 <= resolved && relative <= ResidualLimit && Math.Abs(lambda.Imaginary) <= 1e-8 * Math.Max(1, Math.Abs(lambda.Real));
            pairs.Add(new SpectralEigenpair(k + 1, lambda.Real, lambda.Imaginary, residual, relative, reliable));
        }
        return pairs;
    }

    /// <summary>
    /// The first <paramref name="count"/> eigenvalues with N doubled from the smallest power-of-two multiple of <see cref="StartN"/> that resolves them
    /// until they agree between successive N to the tolerance, or N reaches <see cref="MaximumN"/>.
    /// </summary>
    public static SpectralEigenSolution Eigen(Func<double, double> p, Func<double, double> q, Func<double, double> w, double a, double b, int count)
    {
        var n = StartN;
        while (ResolvedModes(n) < count && n < MaximumN) n *= 2;
        if (ResolvedModes(n) < count)
            throw new SpectralException(SpectralCodes.ResourceLimited, $"{count} modes need N above {MaximumN}, the largest N of the doubling.");
        var sizes = new List<int> { n };
        var previous = Eigenpairs(p, q, w, a, b, n, count);
        while (true)
        {
            if (2 * n > MaximumN) return new SpectralEigenSolution(n, previous, false, double.NaN, sizes);
            var next = Eigenpairs(p, q, w, a, b, 2 * n, count);
            sizes.Add(2 * n);
            var agreement = 0.0;
            for (var k = 0; k < count; k++) agreement = Math.Max(agreement, Math.Abs(next[k].Value - previous[k].Value) / Math.Max(1, Math.Abs(next[k].Value)));
            if (agreement <= Tolerance) return new SpectralEigenSolution(2 * n, next, true, agreement, sizes);
            previous = next;
            n *= 2;
        }
    }

    /// <summary>The eigenpairs at one fixed N with no doubling: modes beyond 2N/π come back graded unreliable.</summary>
    public static SpectralEigenSolution EigenAt(Func<double, double> p, Func<double, double> q, Func<double, double> w, double a, double b, int count, int n)
        => new(n, Eigenpairs(p, q, w, a, b, n, count), false, double.NaN, [n]);

    /// <summary>
    /// The eigenvector of (A − λB)v = 0 for a computed λ by inverse iteration on (B⁻¹A − σI): three solves from a fixed start, each normalized to
    /// ‖v‖∞ = 1, with the factorization from the linear-algebra provider. σ = λ can be singular to rounding, so when the provider refuses the
    /// factorization σ is moved by 10⁻¹², 10⁻¹⁰ and then 10⁻⁸ of max(1, |λ|); the iteration still converges to the same eigenvector, at the rate of
    /// that offset over the gap to the next eigenvalue.
    /// </summary>
    private static double[] InverseIteration(double[,] a, double[] weights, double sigma)
    {
        var m = weights.Length;
        foreach (var offset in (double[])[0, 1e-12, 1e-10, 1e-8])
        {
            var shift = sigma + offset * Math.Max(1, Math.Abs(sigma));
            var data = new double[m * m];
            for (var i = 0; i < m; i++) for (var j = 0; j < m; j++) data[i * m + j] = a[i, j] / weights[i] - (i == j ? shift : 0);
            var shifted = new DenseMatrix(m, m, data);
            var factor = shifted.LuDecomposition(LinearTolerance.PrecisionFloor);
            if (!factor.IsOk) continue;
            var v = new double[m];
            for (var i = 0; i < m; i++) v[i] = 1.0 + 0.1 * Math.Sin(1.0 + i);
            for (var iteration = 0; iteration < 3; iteration++)
            {
                var solved = factor.Value!.Solve(shifted, v);
                if (!solved.IsOk) break;
                var next = solved.Value!;
                var largest = next.Max(Math.Abs);
                if (!(largest > 0) || !double.IsFinite(largest)) break;
                for (var i = 0; i < m; i++) next[i] /= largest;
                v = next;
            }
            return v;
        }
        throw new SpectralException(SpectralCodes.NotConverged, $"inverse iteration for the eigenvalue {sigma:G6} found every shifted matrix singular to rounding.");
    }

    /// <summary>The solve of the collocation system by the linear-algebra provider's LU with partial pivoting; null when it finds the system singular to rounding.</summary>
    private static double[]? Solve(double[,] a, double[] b)
    {
        var m = b.Length;
        var data = new double[m * m];
        for (var i = 0; i < m; i++) for (var j = 0; j < m; j++) data[i * m + j] = a[i, j];
        var matrix = new DenseMatrix(m, m, data);
        var factor = matrix.LuDecomposition(LinearTolerance.PrecisionFloor);
        if (!factor.IsOk) return null;
        var solved = factor.Value!.Solve(matrix, b);
        return solved.IsOk ? solved.Value : null;
    }
}
