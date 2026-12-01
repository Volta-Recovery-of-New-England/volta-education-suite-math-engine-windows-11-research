using System.Globalization;
using System.Numerics;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.LinearAlgebra.Sparse;

namespace VoltaMathEngine.NumericalMethods;

/// <summary>Which end of the spectrum a Krylov eigensolver keeps. With a shift, the solver always keeps the eigenvalues nearest the shift.</summary>
public enum EigenTarget { LargestMagnitude, SmallestMagnitude, LargestReal, SmallestReal }

/// <summary>
/// Options for the restarted Krylov eigensolvers. The subspace size defaults to max(2k + 1, 20), capped at n. A Ritz pair counts as converged when its
/// residual estimate ‖f‖·|eₘᵀy| is at most Tolerance·max(|θ|, ε^(2/3)), the test ARPACK uses. Symmetric null means the solver checks the matrix.
/// </summary>
public sealed record KrylovEigenOptions(int? SubspaceSize = null, double Tolerance = 1e-10, int MaximumRestarts = 300, int Seed = 1, bool? Symmetric = null);

/// <summary>
/// The eigenpairs a Krylov eigensolver found, in target order, with the true relative residual ‖Ax − λx‖ / ‖x‖ of each, the number of the k requested that
/// met the convergence test, how many restarts and operator applications it took, the subspace size, the shift and the factorization of A − σI when there was one.
/// </summary>
public sealed record KrylovEigenResult(
    NumericalStatus Status,
    string Method,
    Complex[] Values,
    Complex[][] Vectors,
    double[] Residuals,
    int Requested,
    int Converged,
    int Restarts,
    int OperatorApplications,
    int SubspaceSize,
    double? Shift,
    string? Factorization,
    string Message);

/// <summary>
/// Restarted Arnoldi for a general matrix and restarted Lanczos for a symmetric one, both with full reorthogonalization. Each restart is a thick restart in
/// the manner of Stewart's Krylov–Schur method: it keeps an orthonormal basis of the wanted invariant subspace of the projected matrix (the real and imaginary
/// parts of a complex pair together, so the arithmetic stays real) and discards the rest, which in exact arithmetic is the same as Sorensen's implicit restart
/// with the unwanted Ritz values as exact shifts. With a shift σ the operator is (A − σI)⁻¹ through sparse LU, and λ = σ + 1/θ.
/// <para>
/// One Krylov sequence started from one vector reaches only one copy of a repeated eigenvalue in exact arithmetic, so after a converged run a deflated pass
/// starts again from a fresh vector kept orthogonal to the eigenvectors found. For a symmetric matrix the orthogonal complement of those eigenvectors is
/// invariant, so this pass finds the remaining eigenvalues exactly, and any that outrank the reported ones are merged in; the passes repeat until one adds
/// nothing. For a general matrix the pass can only detect a missed eigenvalue, and the result then reports fewer converged eigenvalues than requested.
/// </para>
/// </summary>
public static class KrylovEigensolvers
{
    public static KrylovEigenResult Eigs(CsrMatrix a, int k, EigenTarget target = EigenTarget.LargestMagnitude, double? shift = null, KrylovEigenOptions? options = null)
    {
        options ??= new();
        var n = a.Rows;
        if (!a.IsSquare) return Refuse(NumericalStatus.InvalidArgument, "Eigenvalues need a square matrix.", k, shift);
        var symmetric = options.Symmetric ?? a.IsSymmetric(1e-12 * Math.Max(a.MaxAbs(), 1e-300));
        if (shift is not { } sigma) return Verified(a.Multiply, a.Multiply, n, k, target, symmetric, null, null, options);
        var lu = SparseLu.Factor(a.AddDiagonal(-sigma));
        if (!lu.IsOk)
            return Refuse(NumericalStatus.Singular, string.Create(CultureInfo.InvariantCulture,
                $"A − σI with σ = {sigma:G6} could not be factored, so the shift is an eigenvalue or too close to one: {lu.Message}"), k, shift);
        return Verified(lu.Factor!.Solve, a.Multiply, n, k, EigenTarget.LargestMagnitude, symmetric, sigma, lu.Statistics!.Describe(), options);
    }

    /// <summary>A converged run followed by deflated passes that look for further copies of repeated eigenvalues (see the class summary).</summary>
    private static KrylovEigenResult Verified(Func<double[], double[]> op, Func<double[], double[]> a, int n, int k, EigenTarget target, bool symmetric, double? shift,
        string? factorization, KrylovEigenOptions options)
    {
        var result = Core(op, a, n, k, target, symmetric, shift, factorization, options);
        if (result.Status != NumericalStatus.Converged) return result;
        double Rank(Complex lambda) => shift is { } s ? (1 / (lambda - s)).Magnitude : Priority(lambda, target);
        bool Outranks(Complex candidate, Complex reported) => Rank(candidate) > Rank(reported) + 1e-8 * Math.Max(Math.Abs(Rank(reported)), 1e-300);
        var values = result.Values.ToList();
        var vectors = result.Vectors.ToList();
        var residuals = result.Residuals.ToList();
        var found = new List<Complex[]>(result.Vectors);
        var restarts = result.Restarts;
        var applications = result.OperatorApplications;
        var added = 0;
        for (var pass = 1; pass <= k; pass++)
        {
            var deflate = new List<double[]>();
            foreach (var x in found)
            {
                AddOrthonormal(deflate, [.. x.Select(static z => z.Real)]);
                if (x.Any(static z => z.Imaginary != 0)) AddOrthonormal(deflate, [.. x.Select(static z => z.Imaginary)]);
            }
            var room = n - deflate.Count - 2;
            if (room < 1)
                return result with
                {
                    Values = [.. values], Vectors = [.. vectors], Residuals = [.. residuals], Restarts = restarts, OperatorApplications = applications,
                    Message = result.Message + Checked(added) + " No room was left for a further check.",
                };
            var check = Core(op, a, n, Math.Min(k, room), target, symmetric, shift, factorization, options with { Seed = options.Seed + pass }, deflate);
            restarts += check.Restarts;
            applications += check.OperatorApplications;
            if (check.Status != NumericalStatus.Converged)
                return result with
                {
                    Status = NumericalStatus.MaxIterations, Values = [.. values], Vectors = [.. vectors], Residuals = [.. residuals], Restarts = restarts,
                    OperatorApplications = applications,
                    Message = result.Message + Checked(added) + " The deflated pass that checks for further copies of a repeated eigenvalue did not converge ("
                        + check.Message + "), so the reported set may miss copies.",
                };
            if (!symmetric)
            {
                if (!Outranks(check.Values[0], values[^1])) break;
                var vouched = values.Count(v => !Outranks(check.Values[0], v));
                return result with
                {
                    Status = NumericalStatus.MaxIterations, Converged = vouched, Restarts = restarts, OperatorApplications = applications,
                    Message = string.Create(CultureInfo.InvariantCulture,
                        $"{result.Message} A deflated pass, orthogonal to the eigenvectors found, then found the eigenvalue {check.Values[0]:G10}, which ranks above some reported ones, so only the first {vouched} reported values are the wanted ones; a repeated eigenvalue was probably reached with fewer copies than its multiplicity."),
                };
            }
            var newcomers = 0;
            for (var c = 0; c < check.Values.Length; c++)
            {
                found.Add(check.Vectors[c]);
                if (!Outranks(check.Values[c], values[^1])) continue;
                var at = values.FindIndex(v => Outranks(check.Values[c], v));
                values.Insert(at, check.Values[c]);
                vectors.Insert(at, check.Vectors[c]);
                residuals.Insert(at, check.Residuals[c]);
                values.RemoveAt(k);
                vectors.RemoveAt(k);
                residuals.RemoveAt(k);
                newcomers++;
            }
            added += newcomers;
            if (newcomers == 0) break;
        }
        return result with
        {
            Values = [.. values], Vectors = [.. vectors], Residuals = [.. residuals], Restarts = restarts, OperatorApplications = applications,
            Message = result.Message + Checked(added),
        };

        static string Checked(int added) => added == 0
            ? " A deflated pass from a fresh start, orthogonal to the eigenvectors found, found no further copy of a repeated eigenvalue among the wanted ones."
            : FormattableString.Invariant($" Deflated passes from fresh starts, orthogonal to the eigenvectors found, added {added} further eigenpairs of a repeated eigenvalue, which one Krylov sequence cannot reach; the multiplicity is shown by the repeated values.");
    }

    private static KrylovEigenResult Refuse(NumericalStatus status, string message, int k, double? shift)
        => new(status, "restarted Krylov eigensolver", [], [], [], k, 0, 0, 0, 0, shift, null, message);

    /// <summary>
    /// The restarted Krylov process. With <paramref name="deflate"/>, an orthonormal basis of an invariant subspace already found, every Krylov vector is kept
    /// orthogonal to it, so the process works on the complement.
    /// </summary>
    internal static KrylovEigenResult Core(Func<double[], double[]> op, Func<double[], double[]> a, int n, int k, EigenTarget target, bool symmetric, double? shift,
        string? factorization, KrylovEigenOptions options, List<double[]>? deflate = null)
    {
        var method = (symmetric ? "thick-restart Lanczos" : "Krylov–Schur restarted Arnoldi") + " with full reorthogonalization" + (shift is null ? "" : ", shift-invert");
        deflate ??= [];
        var room = n - deflate.Count;
        if (k < 1 || k > room - 2)
            return new(NumericalStatus.InvalidArgument, method, [], [], [], k, 0, 0, 0, 0, shift, factorization,
                $"A Krylov eigensolver finds 1 to n − 2 eigenvalues; for n = {n} and k = {k} use the dense eigensolver.");
        var m = Math.Min(room, Math.Max(options.SubspaceSize ?? Math.Max(2 * k + 1, 20), k + 2));
        var rng = new Random(options.Seed);
        var v = new List<double[]>(m + 1);
        var h = new double[m, m];
        var f = Enumerable.Range(0, n).Select(_ => rng.NextDouble() - 0.5).ToArray();
        Orthogonalize(deflate, f, null);
        Orthogonalize(deflate, f, null);
        var applications = 0;
        var restarts = 0;
        var p = 0;
        double[]? restartRow = null;
        var normH = 0.0;
        while (true)
        {
            // Extend the factorization A V = V H + f eᵀ from p to m columns.
            for (var j = p; j < m; j++)
            {
                var beta = Norm(f);
                if (j > 0 && beta <= 1e-14 * Math.Max(normH, 1e-300))
                {
                    // An invariant subspace: continue from a fresh direction orthogonal to it.
                    f = Enumerable.Range(0, n).Select(_ => rng.NextDouble() - 0.5).ToArray();
                    Orthogonalize(deflate, f, null);
                    Orthogonalize(v, f, null);
                    Orthogonalize(deflate, f, null);
                    Orthogonalize(v, f, null);
                    beta = 0;
                    var fresh = Norm(f);
                    v.Add(Scale(f, 1 / fresh));
                }
                else v.Add(Scale(f, 1 / beta));
                if (j > 0 && j == p && restartRow is not null)
                    for (var c = 0; c < j; c++) h[j, c] = beta * restartRow[c];
                else if (j > 0) h[j, j - 1] = beta;
                var w = op(v[j]);
                applications++;
                var coefficients = new double[j + 1];
                Orthogonalize(deflate, w, null);
                Orthogonalize(v, w, coefficients);
                Orthogonalize(deflate, w, null);
                Orthogonalize(v, w, coefficients);
                for (var i = 0; i <= j; i++) h[i, j] = coefficients[i];
                f = w;
                normH = Math.Max(normH, Math.Sqrt(coefficients.Sum(static c => c * c) + Norm(f) * Norm(f)));
            }
            var resNorm = Norm(f);
            var ritz = RitzPairs(h, m, symmetric);
            var order = Enumerable.Range(0, m).OrderByDescending(i => Priority(ritz.Values[i], target)).ThenByDescending(i => ritz.Values[i].Imaginary).ToArray();
            var kept = k;
            if (!symmetric && kept < m && ritz.Values[order[kept - 1]].Imaginary != 0 && IsConjugate(ritz.Values[order[kept]], ritz.Values[order[kept - 1]])) kept++;
            var estimates = order.Select(i => resNorm * ritz.LastRow(i)).ToArray();
            var converged = Enumerable.Range(0, k).Count(i => estimates[i] <= options.Tolerance * Math.Max(ritz.Values[order[i]].Magnitude, Math.Pow(2.2e-16, 2.0 / 3)));
            if (converged == k || restarts >= options.MaximumRestarts || kept >= m)
                return Finish(converged == k ? NumericalStatus.Converged : NumericalStatus.MaxIterations);

            // Thick restart: keep an orthonormal basis U of the wanted invariant subspace of H (real and imaginary parts of each complex pair), so that
            // A (V U) = (V U)(Uᵀ H U) + f (eₘᵀ U) holds exactly; the next column then continues from f with the row ‖f‖·(eₘᵀ U).
            var basis = new List<double[]>();
            foreach (var idx in order.Take(kept))
            {
                var y = ritz.Vector(idx);
                var theta = ritz.Values[idx];
                if (theta.Imaginary < 0 && !symmetric && order.Take(kept).Any(o => o != idx && IsConjugate(ritz.Values[o], theta))) continue;
                AddOrthonormal(basis, [.. y.Select(static z => z.Real)]);
                if (theta.Imaginary != 0 && !symmetric) AddOrthonormal(basis, [.. y.Select(static z => z.Imaginary)]);
            }
            kept = basis.Count;
            if (kept == 0 || kept >= m) return Finish(converged == k ? NumericalStatus.Converged : NumericalStatus.MaxIterations);
            var t = new double[m, m];
            for (var r = 0; r < kept; r++)
                for (var c = 0; c < kept; c++)
                {
                    var sum = 0.0;
                    for (var i = 0; i < m; i++)
                    {
                        var hu = 0.0;
                        for (var l = 0; l < m; l++) hu += h[i, l] * basis[c][l];
                        sum += basis[r][i] * hu;
                    }
                    t[r, c] = sum;
                }
            var newV = new List<double[]>(m + 1);
            for (var c = 0; c < kept; c++)
            {
                var x = new double[n];
                for (var i = 0; i < m; i++) Axpy(x, basis[c][i], v[i]);
                newV.Add(x);
            }
            restartRow = [.. basis.Select(u => u[m - 1])];
            v = newV;
            h = t;
            p = kept;
            restarts++;

            KrylovEigenResult Finish(NumericalStatus status)
            {
                var values = new Complex[k];
                var vectors = new Complex[k][];
                var residuals = new double[k];
                for (var t = 0; t < k; t++)
                {
                    var idx = order[t];
                    var theta = ritz.Values[idx];
                    var lambda = shift is { } sg ? sg + 1 / theta : theta;
                    var y = ritz.Vector(idx);
                    var re = new double[n];
                    var im = new double[n];
                    for (var c = 0; c < m; c++)
                    {
                        Axpy(re, y[c].Real, v[c]);
                        Axpy(im, y[c].Imaginary, v[c]);
                    }
                    var norm = Math.Sqrt(Dot(re, re) + Dot(im, im));
                    var ar = a(re);
                    var ai = lambda.Imaginary != 0 || im.Any(static z => z != 0) ? a(im) : new double[n];
                    var r2 = 0.0;
                    for (var i = 0; i < n; i++)
                    {
                        var rr = ar[i] - (lambda.Real * re[i] - lambda.Imaginary * im[i]);
                        var ri = ai[i] - (lambda.Real * im[i] + lambda.Imaginary * re[i]);
                        r2 += rr * rr + ri * ri;
                    }
                    values[t] = lambda;
                    residuals[t] = Math.Sqrt(r2) / norm;
                    vectors[t] = [.. Enumerable.Range(0, n).Select(i => new Complex(re[i], im[i]) / norm)];
                }
                // A conjugate pair is listed with the positive imaginary part first.
                for (var t = 0; t + 1 < k; t++)
                    if (IsConjugate(values[t], values[t + 1]) && values[t].Imaginary < 0)
                    {
                        (values[t], values[t + 1]) = (values[t + 1], values[t]);
                        (vectors[t], vectors[t + 1]) = (vectors[t + 1], vectors[t]);
                        (residuals[t], residuals[t + 1]) = (residuals[t + 1], residuals[t]);
                        t++;
                    }
                var message = status == NumericalStatus.Converged
                    ? FormattableString.Invariant($"All {k} requested eigenvalues converged after {restarts} restarts and {applications} operator applications (subspace {m}).")
                    : kept >= m
                        ? FormattableString.Invariant($"{converged} of {k} requested eigenvalues converged; the subspace of {m} cannot hold a restart for {kept} wanted values, so raise the subspace size.")
                        : FormattableString.Invariant($"{converged} of {k} requested eigenvalues converged before the limit of {options.MaximumRestarts} restarts ({applications} operator applications, subspace {m}).");
                return new(status, method, values, vectors, residuals, k, converged, restarts, applications, m, shift, factorization, message);
            }
        }
    }

    private static double Priority(Complex z, EigenTarget target) => target switch
    {
        EigenTarget.LargestMagnitude => z.Magnitude,
        EigenTarget.SmallestMagnitude => -z.Magnitude,
        EigenTarget.LargestReal => z.Real,
        _ => -z.Real,
    };

    private sealed class Ritz(Complex[] values, Func<int, Complex[]> vector)
    {
        private readonly Dictionary<int, Complex[]> _cache = [];

        public Complex[] Values { get; } = values;

        public Complex[] Vector(int i) => _cache.TryGetValue(i, out var y) ? y : _cache[i] = vector(i);

        public double LastRow(int i) => Vector(i)[^1].Magnitude;
    }

    private static Ritz RitzPairs(double[,] h, int m, bool symmetric)
    {
        if (symmetric)
        {
            var sym = new double[m * m];
            for (var i = 0; i < m; i++)
                for (var j = 0; j < m; j++) sym[i * m + j] = 0.5 * (h[i, j] + h[j, i]);
            var eig = DenseSpectral.SymmetricEigenSystem(new DenseMatrix(m, m, sym));
            if (!eig.IsOk) throw new InvalidOperationException("The projected symmetric eigenproblem failed: " + eig.Diagnostic);
            var e = eig.Value!;
            return new([.. e.Values.Select(static x => new Complex(x, 0))], i => [.. Enumerable.Range(0, m).Select(r => new Complex(e.Vectors[r, i], 0))]);
        }
        var data = new double[m * m];
        for (var i = 0; i < m; i++)
            for (var j = 0; j < m; j++) data[i * m + j] = h[i, j];
        var values = DenseSpectral.Eigenvalues(new DenseMatrix(m, m, data));
        if (!values.IsOk) throw new InvalidOperationException("The projected eigenproblem failed: " + values.Diagnostic);
        var vals = values.Value!;
        return new(vals, i => InverseIteration(h, m, vals[i]));
    }

    /// <summary>An eigenvector of the small projected matrix for a known eigenvalue, by two steps of complex inverse iteration with a tiny offset.</summary>
    private static Complex[] InverseIteration(double[,] h, int m, Complex lambda)
    {
        var scale = 0.0;
        for (var i = 0; i < m; i++)
            for (var j = 0; j < m; j++) scale = Math.Max(scale, Math.Abs(h[i, j]));
        var mu = lambda + new Complex(1e-10 * Math.Max(scale, 1e-300), 0);
        var y = Enumerable.Repeat(new Complex(1, 0), m).ToArray();
        for (var step = 0; step < 3; step++)
        {
            var a = new Complex[m, m];
            for (var i = 0; i < m; i++)
                for (var j = 0; j < m; j++) a[i, j] = h[i, j] - (i == j ? mu : Complex.Zero);
            y = ComplexSolve(a, y, m);
            var norm = Math.Sqrt(y.Sum(static z => z.Real * z.Real + z.Imaginary * z.Imaginary));
            for (var i = 0; i < m; i++) y[i] /= norm;
        }
        return y;
    }

    private static Complex[] ComplexSolve(Complex[,] a, Complex[] b, int m)
    {
        var x = (Complex[])b.Clone();
        for (var c = 0; c < m; c++)
        {
            var piv = c;
            for (var r = c + 1; r < m; r++) if (a[r, c].Magnitude > a[piv, c].Magnitude) piv = r;
            if (piv != c)
            {
                for (var j = 0; j < m; j++) (a[c, j], a[piv, j]) = (a[piv, j], a[c, j]);
                (x[c], x[piv]) = (x[piv], x[c]);
            }
            if (a[c, c] == Complex.Zero) a[c, c] = new Complex(1e-300, 0);
            for (var r = c + 1; r < m; r++)
            {
                var factor = a[r, c] / a[c, c];
                if (factor == Complex.Zero) continue;
                for (var j = c; j < m; j++) a[r, j] -= factor * a[c, j];
                x[r] -= factor * x[c];
            }
        }
        for (var r = m - 1; r >= 0; r--)
        {
            var s = x[r];
            for (var j = r + 1; j < m; j++) s -= a[r, j] * x[j];
            x[r] = s / a[r, r];
        }
        return x;
    }

    /// <summary>Two passes of classical Gram–Schmidt make w orthogonal to the basis; the coefficients accumulate into <paramref name="coefficients"/>.</summary>
    private static void Orthogonalize(List<double[]> basis, double[] w, double[]? coefficients)
    {
        var c = new double[basis.Count];
        for (var i = 0; i < basis.Count; i++) c[i] = Dot(basis[i], w);
        for (var i = 0; i < basis.Count; i++) Axpy(w, -c[i], basis[i]);
        if (coefficients is not null)
            for (var i = 0; i < c.Length; i++) coefficients[i] += c[i];
    }

    /// <summary>Adds u to an orthonormal set after two Gram–Schmidt passes, unless it is numerically dependent on the set.</summary>
    private static void AddOrthonormal(List<double[]> basis, double[] u)
    {
        var start = Norm(u);
        if (start == 0) return;
        for (var pass = 0; pass < 2; pass++)
            foreach (var b in basis) Axpy(u, -Dot(b, u), b);
        var norm = Norm(u);
        if (norm > 1e-10 * start) basis.Add(Scale(u, 1 / norm));
    }

    private static bool IsConjugate(Complex a, Complex b) => a.Imaginary != 0 && (a - Complex.Conjugate(b)).Magnitude <= 1e-10 * Math.Max(a.Magnitude, 1e-300);

    private static double Dot(double[] a, double[] b)
    {
        var s = 0.0;
        for (var i = 0; i < a.Length; i++) s += a[i] * b[i];
        return s;
    }

    private static double Norm(double[] a) => Math.Sqrt(Dot(a, a));

    private static double[] Scale(double[] a, double s) => [.. a.Select(x => x * s)];

    private static void Axpy(double[] y, double s, double[] x)
    {
        if (s == 0) return;
        for (var i = 0; i < y.Length; i++) y[i] += s * x[i];
    }
}
