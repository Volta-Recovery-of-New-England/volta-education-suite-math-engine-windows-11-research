using System.Collections.Immutable;
using VoltaMathEngine.Calculus.AutoDiff;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.NumericalMethods;

namespace VoltaMathEngine.Optimization.Nonlinear;

/// <summary>A residual vector and its Jacobian at one point, from one automatic-differentiation tape.</summary>
internal sealed record ResidualPoint(double[] X, double[] R, double[][] J, ImmutableArray<string> Flags);

/// <summary>
/// A residual vector r(θ) given as expressions in named parameters. All residuals are traced on one tape; row i of the Jacobian is one reverse sweep
/// seeded at residual i, so the Jacobian is exact up to rounding and no finite difference is used. A point where some residual has no finite real value
/// gives null.
/// </summary>
internal sealed class AdResiduals
{
    private readonly ExpressionNode[] _outputs;

    internal AdResiduals(IReadOnlyList<ExpressionNode> residuals, IReadOnlyList<string> variables)
    {
        _outputs = [.. residuals];
        Variables = [.. variables];
    }

    internal ImmutableArray<string> Variables { get; }

    internal int Dimension => Variables.Length;

    internal int Count => _outputs.Length;

    /// <summary>How many times the residual program was traced.</summary>
    internal int Evaluations { get; private set; }

    internal ResidualPoint? Evaluate(double[] x)
    {
        var tape = Trace(x);
        if (tape is null) return null;
        var r = new double[Count];
        var j = new double[Count][];
        for (var i = 0; i < Count; i++)
        {
            r[i] = tape.Output(i);
            j[i] = ReverseMode.Gradient(tape, i);
            if (!double.IsFinite(r[i]) || j[i].Any(static v => !double.IsFinite(v))) return null;
        }
        return new((double[])x.Clone(), r, j, [.. tape.Flags.Distinct()]);
    }

    /// <summary>The second-order part Σ rᵢ ∇²rᵢ of the Hessian of ‖r‖²/2, by Hessian-vector products; null where it is not finite.</summary>
    internal double[][]? SecondOrderTerm(double[] x, IReadOnlyList<double> r)
    {
        var tape = Trace(x);
        if (tape is null) return null;
        var n = Dimension;
        var s = Dense.Zero(n, n);
        for (var col = 0; col < n; col++)
        {
            var unit = new double[n];
            unit[col] = 1;
            for (var i = 0; i < Count; i++)
            {
                if (r[i] == 0) continue;
                var hv = ReverseMode.HessianVector(tape, unit, i);
                for (var row = 0; row < n; row++) s[row][col] += r[i] * hv[row];
            }
        }
        for (var a = 0; a < n; a++)
            for (var b = a + 1; b < n; b++)
                s[a][b] = s[b][a] = (s[a][b] + s[b][a]) / 2;
        return s.Any(static row => row.Any(static v => !double.IsFinite(v))) ? null : s;
    }

    private AdTape? Trace(double[] x)
    {
        Evaluations++;
        try { return AdTracer.Trace(_outputs, Variables, x); }
        catch (AdException) { return null; }
    }
}

internal sealed record LeastSquaresOptions
{
    /// <summary>The first radius is this multiple of ‖D θ₀‖, or this number when θ₀ = 0.</summary>
    public double InitialFactor { get; init; } = 100;

    /// <summary>The first-order condition is claimed when the largest cosine between r and a column of J is at most this.</summary>
    public double CosineTolerance { get; init; } = 1e-10;

    /// <summary>
    /// The iteration stops when that cosine is at most this. It is far below <see cref="CosineTolerance"/> because a cosine of 1e-10 can still leave
    /// θ wrong in its tenth digit when the columns of J are nearly parallel; the steps then usually stop first, at the rounding level of θ.
    /// </summary>
    public double StoppingCosine { get; init; } = 1e-14;

    /// <summary>Converged when an accepted step has ‖D d‖ at most this multiple of ‖D θ‖.</summary>
    public double StepTolerance { get; init; } = 1e-14;

    /// <summary>Converged when ‖r‖ falls to this multiple of max(1, ‖r(θ₀)‖).</summary>
    public double ZeroResidualTolerance { get; init; } = 1e-14;

    public int MaximumIterations { get; init; } = 200;

    public int MaximumEvaluations { get; init; } = 5000;
}

/// <summary>One Levenberg–Marquardt step: d, the damping λ (0 for the Gauss–Newton step), whether ‖D d‖ = Δ, and the rank of J used for it.</summary>
internal sealed record LeastSquaresStep(double[] D, double Lambda, bool Boundary, int Rank, string? Event);

internal sealed record LeastSquaresIteration(int Iteration, double SumOfSquares, double Cosine, double Radius, double Lambda, double Rho, bool Accepted, string? Event);

/// <summary>
/// The statistics of J at the estimate: rank and condition, and the asymptotic covariance hook s²(JᵀJ)⁻¹ with s² = ‖r‖²/(m − n). The covariance is
/// null when it is undefined: with m = n there are no degrees of freedom, and with J rank-deficient the parameters are not identifiable.
/// </summary>
internal sealed record JacobianSummary(int Rank, double RankThreshold, double Condition, double ScaledCondition, int DegreesOfFreedom, double? Variance,
    double[][]? Covariance, double[]? StandardErrors, string CovarianceNote, double? GaussNewtonRate, double? FullHessianSmallest);

internal sealed record LeastSquaresResult(
    NumericalStatus Status,
    double[] X,
    double[] Residual,
    double ResidualNorm,
    double SumOfSquares,
    double[] Gradient,
    double Cosine,
    string Criterion,
    JacobianSummary? Jacobian,
    ImmutableArray<string> Flags,
    ImmutableArray<LeastSquaresIteration> History,
    int Iterations,
    int Evaluations,
    ImmutableArray<string> Notes,
    string Detail);

/// <summary>
/// Nonlinear least squares, min S(θ) = ‖r(θ)‖², by the Levenberg–Marquardt method in Moré's trust-region form. Each step minimizes ‖J d + r‖ subject to
/// ‖D d‖ ≤ Δ with D diagonal, Dⱼ the largest of 1 and every norm column j of J has had. The Gauss–Newton step comes from the SVD of J D⁻¹ and is the
/// minimum-norm step when J is rank-deficient; when it is longer than Δ, λ > 0 with ‖D d(λ)‖ = Δ is found by safeguarded Newton steps, and each d(λ) is
/// the least-squares solution of J augmented by √λ D below, against r augmented by zeros, through a Householder QR factorization. The normal equations
/// are never formed for a step.
/// </summary>
internal static class LeastSquaresSolver
{
    private const double RankRelative = 1e-12;

    internal static LeastSquaresResult Fit(AdResiduals residuals, double[] start, LeastSquaresOptions? options = null)
    {
        options ??= new LeastSquaresOptions();
        var n = residuals.Dimension;
        var history = new List<LeastSquaresIteration>();
        if (start.Length != n || start.Any(static v => !double.IsFinite(v)))
            return Invalid(start, $"The starting point needs {n} finite numbers, one for each parameter.", residuals);
        var current = residuals.Evaluate(start);
        if (current is null) return Invalid(start, "The residuals are not all defined at the starting point.", residuals);
        var m = current.R.Length;
        if (m < n) return Invalid(start, $"There are {m} residuals for {n} parameters; least squares needs at least as many residuals as parameters.", residuals);

        var startNorm = Dense.Norm(current.R);
        var scale = new double[n];
        for (var j = 0; j < n; j++) scale[j] = Math.Max(1, ColumnNorm(current.J, j));
        var delta = options.InitialFactor * ScaledNorm(scale, current.X);
        if (!(delta > 0)) delta = options.InitialFactor;
        var flags = new HashSet<string>(current.Flags);
        var rankDeficient = false;
        var iterations = 0;
        NumericalStatus status;
        string criterion;
        while (true)
        {
            var s = Dense.Dot(current.R, current.R);
            var cosine = Cosine(current.J, current.R);
            if (Dense.Norm(current.R) <= options.ZeroResidualTolerance * Math.Max(1, startNorm))
            {
                status = NumericalStatus.Converged;
                criterion = "the residual is zero to rounding";
                break;
            }
            if (cosine <= options.StoppingCosine)
            {
                status = NumericalStatus.Converged;
                criterion = $"r is orthogonal to the columns of J: the largest cosine between them is {TrustRegion.Format(cosine)}";
                break;
            }
            if (iterations >= options.MaximumIterations) { status = NumericalStatus.MaxIterations; criterion = $"the iteration budget of {options.MaximumIterations} ran out"; break; }
            if (residuals.Evaluations >= options.MaximumEvaluations) { status = NumericalStatus.EvaluationLimit; criterion = $"the evaluation budget of {options.MaximumEvaluations} ran out"; break; }
            iterations++;

            for (var j = 0; j < n; j++) scale[j] = Math.Max(scale[j], ColumnNorm(current.J, j));
            var step = Step(current.J, current.R, scale, delta);
            if (step.Rank < n) rankDeficient = true;
            var jd = Dense.Times(current.J, step.D);
            var dNorm = ScaledNorm(scale, step.D);
            // The predicted decrease ‖r‖² − ‖r + J d‖² equals ‖J d‖² + 2λ‖D d‖² for these steps, which has no cancellation.
            var predicted = Dense.Dot(jd, jd) + 2 * step.Lambda * dNorm * dNorm;
            if (!(predicted > 0))
            {
                status = NumericalStatus.Stagnated;
                criterion = "the linear model predicts no decrease, although r is not orthogonal to the columns of J";
                break;
            }
            var trial = residuals.Evaluate(Dense.Add(current.X, step.D));
            double rho;
            string? note = step.Event;
            var trialSum = trial is null ? double.NaN : Dense.Dot(trial.R, trial.R);
            if (trial is null) { rho = double.NegativeInfinity; note = Join(note, "rejected: the residuals are not all defined at the trial point"); }
            else rho = (s - trialSum) / predicted;

            var rounding = false;
            var noise = Noise(current);
            if (trial is not null && predicted <= noise && Math.Abs(s - trialSum) <= noise)
            {
                // Near a minimizer with a nonzero residual, S changes only quadratically in the step, so both decreases reach the rounding level of S
                // while θ is still accurate to only about the square root of it. Their ratio then means nothing, and the step is judged by Jᵀr, which
                // changes linearly: it is accepted when ‖Jᵀr‖ falls. When it does not, no further progress can be measured.
                rounding = true;
                var falls = Dense.Norm(Dense.TransposeTimes(trial.J, trial.R)) < Dense.Norm(Dense.TransposeTimes(current.J, current.R));
                if (!falls)
                {
                    history.Add(new(iterations, s, cosine, delta, step.Lambda, 0, false, Join(note, "the decrease is below the rounding level of S and ‖Jᵀr‖ does not fall")));
                    status = NumericalStatus.Converged;
                    criterion = $"neither S nor Jᵀr can be reduced further at working precision; the largest cosine between r and a column of J is {TrustRegion.Format(cosine)}";
                    break;
                }
                rho = 1;
                note = Join(note, "the decrease is below the rounding level of S, so the step was judged by ‖Jᵀr‖");
            }

            if (rho < 0.25) delta = Math.Min(delta, dNorm) / 4;
            else if ((rho > 0.75 || step.Lambda == 0) && !rounding) delta = Math.Max(delta, 2 * dNorm);

            var accepted = rho > 1e-4;
            history.Add(new(iterations, s, cosine, delta, step.Lambda, rho, accepted, note));
            if (accepted)
            {
                current = trial!;
                foreach (var flag in current.Flags) flags.Add(flag);
                if (dNorm <= options.StepTolerance * ScaledNorm(scale, current.X))
                {
                    status = NumericalStatus.Converged;
                    criterion = "the last accepted step is at the rounding level of θ";
                    break;
                }
            }
            if (delta <= 1e-15 * Math.Max(1, ScaledNorm(scale, current.X)))
            {
                status = NumericalStatus.Stagnated;
                criterion = "the trust radius collapsed without r becoming orthogonal to the columns of J, which signals a kink or noise in the residuals";
                break;
            }
        }

        var sum = Dense.Dot(current.R, current.R);
        var gradient = Dense.TransposeTimes(current.J, current.R);
        var finalCosine = Cosine(current.J, current.R);
        var summary = Summarize(residuals, current, sum);
        var notes = new List<string> { "The objective is S(θ) = ‖r(θ)‖²; its gradient is 2Jᵀr, and Jᵀr is reported." };
        notes.Add("The Jacobian comes from automatic differentiation of the residuals; no finite difference is used.");
        if (summary is { } js)
        {
            if (js.Rank < n)
                notes.Add($"J has rank {js.Rank} for {n} parameters (threshold {TrustRegion.Format(js.RankThreshold)} on the singular values of J with unit columns): the parameters are not identifiable from these residuals, and the minimum-norm Gauss–Newton step was used.");
            else if (rankDeficient)
                notes.Add("J was rank-deficient at some iterate, where the minimum-norm Gauss–Newton step was used.");
            if (js.GaussNewtonRate is { } rate && rate >= 0.5)
                notes.Add($"Large residual: near the estimate the second-order term Σ rᵢ∇²rᵢ is not small against JᵀJ (the spectral radius of (JᵀJ)⁻¹Σ rᵢ∇²rᵢ is {TrustRegion.Format(rate)}), so Gauss–Newton steps converge slowly or not at all here; trustmin with the full Hessian of S is recommended.");
            if (js.FullHessianSmallest is { } low && low <= 1e-8)
                notes.Add("The full Hessian of S at the estimate is not positive definite, so the estimate may be a saddle point of S rather than a minimum.");
        }
        if (flags.Count > 0) notes.Add($"Non-differentiable points were passed: {string.Join("; ", flags.OrderBy(static f => f, StringComparer.Ordinal))}.");
        var detail = status == NumericalStatus.Converged ? $"converged: {criterion}" : criterion;
        return new(status, current.X, current.R, Math.Sqrt(sum), sum, gradient, finalCosine, criterion, summary, [.. flags], [.. history], iterations, residuals.Evaluations, [.. notes], detail);
    }

    /// <summary>The Levenberg–Marquardt step for ‖J d + r‖ subject to ‖D d‖ ≤ Δ.</summary>
    internal static LeastSquaresStep Step(double[][] j, double[] r, double[] scale, double delta)
    {
        var m = j.Length;
        var n = scale.Length;
        // The rank is decided on J with unit columns, so the units of the parameters do not decide it.
        var rank = RankOfUnitColumns(j, out _, out _);
        var scaled = new double[m][];
        for (var i = 0; i < m; i++) { scaled[i] = new double[n]; for (var c = 0; c < n; c++) scaled[i][c] = j[i][c] / scale[c]; }
        var gaussNewton = MinimumNormStep(scaled, r, rank);
        string? note = rank < n ? $"J has rank {rank} < {n}; the minimum-norm Gauss–Newton step is used" : null;
        if (gaussNewton is not null)
        {
            var d = new double[n];
            for (var c = 0; c < n; c++) d[c] = gaussNewton[c] / scale[c];
            if (Dense.Norm(gaussNewton) <= delta * (1 + 1e-10)) return new(d, 0, false, rank, note);
        }

        var g = Dense.TransposeTimes(scaled, r);
        var high = Dense.Norm(g) / delta;
        var low = 0.0;
        var lambda = 1e-3 * high;
        double[] best = new double[n];
        for (var iteration = 0; iteration < 100; iteration++)
        {
            var solved = Augmented(j, r, scale, lambda);
            if (solved is null) { lambda = (low + high) / 2; continue; }
            var (step, upper) = solved.Value;
            best = step;
            var q = ScaledNorm(scale, step);
            if (Math.Abs(q - delta) <= 1e-3 * delta || high - low <= 1e-15 * high) break;
            if (q > delta) low = lambda; else high = lambda;
            // Newton's step on 1/‖D d(λ)‖ − 1/Δ, with ‖D d‖' = −‖R⁻ᵀ D² d‖² / ‖D d‖ where RᵀR = JᵀJ + λD².
            var w = new double[n];
            for (var c = 0; c < n; c++) w[c] = scale[c] * scale[c] * step[c] / q;
            var z = ForwardTranspose(upper, w);
            var zz = Dense.Dot(z, z);
            var next = zz > 0 ? lambda + (q - delta) / delta * q / zz : double.NaN;
            lambda = double.IsFinite(next) && next > low && next < high ? next : Math.Max(1e-3 * high, Math.Sqrt(low * high));
        }
        return new(best, lambda, true, rank, note);
    }

    /// <summary>The least-squares solution of [J; √λ D] d ≈ [−r; 0] and the triangular factor R, by Householder QR; null at a zero pivot.</summary>
    internal static (double[] D, double[][] R)? Augmented(double[][] j, double[] r, double[] scale, double lambda)
    {
        var m = j.Length;
        var n = scale.Length;
        var rows = new double[m + n][];
        var rhs = new double[m + n];
        for (var i = 0; i < m; i++) { rows[i] = (double[])j[i].Clone(); rhs[i] = -r[i]; }
        var root = Math.Sqrt(lambda);
        for (var c = 0; c < n; c++) { rows[m + c] = new double[n]; rows[m + c][c] = root * scale[c]; }
        return Householder(rows, rhs);
    }

    /// <summary>Householder QR least squares on a tall matrix: x and the n × n upper triangle R; null when a column is zero below the diagonal.</summary>
    internal static (double[] X, double[][] R)? Householder(double[][] a, double[] b)
    {
        var m = a.Length;
        var n = a[0].Length;
        for (var k = 0; k < n; k++)
        {
            var norm = 0.0;
            for (var i = k; i < m; i++) norm = Hypot(norm, a[i][k]);
            if (norm == 0) return null;
            var alpha = a[k][k] > 0 ? -norm : norm;
            var v = new double[m];
            for (var i = k; i < m; i++) v[i] = a[i][k];
            v[k] -= alpha;
            var vv = 0.0;
            for (var i = k; i < m; i++) vv += v[i] * v[i];
            if (vv == 0) continue;
            for (var c = k; c < n; c++)
            {
                var dot = 0.0;
                for (var i = k; i < m; i++) dot += v[i] * a[i][c];
                var f = 2 * dot / vv;
                for (var i = k; i < m; i++) a[i][c] -= f * v[i];
            }
            var db = 0.0;
            for (var i = k; i < m; i++) db += v[i] * b[i];
            var fb = 2 * db / vv;
            for (var i = k; i < m; i++) b[i] -= fb * v[i];
        }
        var r = Dense.Zero(n, n);
        for (var i = 0; i < n; i++) for (var c = i; c < n; c++) r[i][c] = a[i][c];
        var x = new double[n];
        for (var i = n - 1; i >= 0; i--)
        {
            if (r[i][i] == 0) return null;
            var s = b[i];
            for (var c = i + 1; c < n; c++) s -= r[i][c] * x[c];
            x[i] = s / r[i][i];
        }
        return (x, r);
    }

    private static double Hypot(double a, double b) => Math.Sqrt(a * a + b * b) is var h && double.IsFinite(h) ? h : Math.Abs(a) + Math.Abs(b);

    /// <summary>Solves Rᵀ z = w for upper triangular R.</summary>
    private static double[] ForwardTranspose(double[][] upper, double[] w)
    {
        var n = w.Length;
        var z = new double[n];
        for (var i = 0; i < n; i++)
        {
            var s = w[i];
            for (var k = 0; k < i; k++) s -= upper[k][i] * z[k];
            z[i] = s / upper[i][i];
        }
        return z;
    }

    /// <summary>−A⁺r through the SVD of A, keeping the largest <paramref name="rank"/> singular values; null if the SVD fails.</summary>
    private static double[]? MinimumNormStep(double[][] a, double[] r, int rank)
    {
        var svd = DenseSpectral.SingularValueDecomposition(DenseMatrix.FromRows(a));
        if (!svd.IsOk || svd.Value is not { } value) return null;
        var n = a[0].Length;
        var x = new double[n];
        var order = Enumerable.Range(0, value.SingularValues.Length).OrderByDescending(i => value.SingularValues[i]).Take(rank);
        foreach (var k in order)
        {
            var sigma = value.SingularValues[k];
            if (!(sigma > 0)) continue;
            var ur = 0.0;
            for (var i = 0; i < a.Length; i++) ur += value.U[i, k] * r[i];
            for (var c = 0; c < n; c++) x[c] -= ur / sigma * value.V[c, k];
        }
        return x;
    }

    /// <summary>The numerical rank of J with each column scaled to unit length, its condition number, and the threshold used.</summary>
    internal static int RankOfUnitColumns(double[][] j, out double scaledCondition, out double threshold)
    {
        var m = j.Length;
        var n = j[0].Length;
        var unit = new double[m][];
        for (var i = 0; i < m; i++) unit[i] = new double[n];
        for (var c = 0; c < n; c++)
        {
            var norm = ColumnNorm(j, c);
            for (var i = 0; i < m; i++) unit[i][c] = norm > 0 ? j[i][c] / norm : 0;
        }
        var svd = DenseSpectral.SingularValueDecomposition(DenseMatrix.FromRows(unit));
        if (!svd.IsOk || svd.Value is not { } value) { scaledCondition = double.NaN; threshold = double.NaN; return 0; }
        var max = value.SingularValues.Max();
        threshold = RankRelative * max * Math.Max(m, n);
        var t = threshold;
        var min = value.SingularValues.Min();
        scaledCondition = min > 0 ? max / min : double.PositiveInfinity;
        return value.SingularValues.Count(s => s > t);
    }

    private static JacobianSummary? Summarize(AdResiduals residuals, ResidualPoint point, double sum)
    {
        var j = point.J;
        var m = j.Length;
        var n = j[0].Length;
        var rank = RankOfUnitColumns(j, out var scaledCondition, out var threshold);
        var condition = DenseSpectral.ConditionNumber(DenseMatrix.FromRows(j));
        var dof = m - n;
        double? variance = dof > 0 ? sum / dof : null;

        // (JᵀJ)⁻¹ = C⁻¹ V Σ⁻² Vᵀ C⁻¹ from the SVD U Σ Vᵀ of J C⁻¹, where C holds the column norms of J.
        double[][]? inverse = null;
        double? rate = null, smallest = null;
        var norms = Enumerable.Range(0, n).Select(c => ColumnNorm(j, c) is var v && v > 0 ? v : 1).ToArray();
        var unit = j.Select(row => row.Select((v, c) => v / norms[c]).ToArray()).ToArray();
        var svd = DenseSpectral.SingularValueDecomposition(DenseMatrix.FromRows(unit));
        if (rank == n && svd.IsOk && svd.Value is { } value)
        {
            inverse = Dense.Zero(n, n);
            for (var a = 0; a < n; a++)
                for (var b = 0; b < n; b++)
                {
                    var s = 0.0;
                    for (var k = 0; k < n; k++) s += value.V[a, k] * value.V[b, k] / (value.SingularValues[k] * value.SingularValues[k]);
                    inverse[a][b] = s / (norms[a] * norms[b]);
                }

            // The second-order term against JᵀJ: M = Σ⁻¹ Vᵀ C⁻¹ S C⁻¹ V Σ⁻¹ has the eigenvalues of (JᵀJ)⁻¹S, and the full Hessian JᵀJ + S is positive
            // definite exactly when every eigenvalue of I + M is positive.
            if (residuals.SecondOrderTerm(point.X, point.R) is { } second)
            {
                var mm = Dense.Zero(n, n);
                for (var a = 0; a < n; a++)
                    for (var b = 0; b < n; b++)
                    {
                        var s = 0.0;
                        for (var p = 0; p < n; p++)
                            for (var q = 0; q < n; q++)
                                s += value.V[p, a] * second[p][q] / (norms[p] * norms[q]) * value.V[q, b];
                        mm[a][b] = s / (value.SingularValues[a] * value.SingularValues[b]);
                    }
                if (Dense.SymmetricEigen(mm) is { } eigen)
                {
                    rate = eigen.Values.Max(Math.Abs);
                    smallest = 1 + eigen.Values[0];
                }
            }
        }

        double[][]? covariance = null;
        double[]? errors = null;
        string note;
        if (rank < n)
            note = $"The covariance is undefined: J has rank {rank} for {n} parameters, so the parameters are not identifiable.";
        else if (dof == 0)
            note = "The covariance is undefined: there are as many residuals as parameters, so s² = ‖r‖²/(m − n) has no degrees of freedom.";
        else if (inverse is null)
            note = "The covariance could not be computed because the SVD of J failed.";
        else
        {
            covariance = [.. inverse.Select(row => row.Select(v => variance!.Value * v).ToArray())];
            errors = [.. Enumerable.Range(0, n).Select(i => Math.Sqrt(covariance[i][i]))];
            note = $"The asymptotic covariance s²(JᵀJ)⁻¹ uses s² = ‖r‖²/(m − n) with {dof} degrees of freedom and the SVD of J with unit columns at rank {rank}; its statistical meaning depends on the error model, which is not checked here.";
        }
        return new(rank, threshold, condition, scaledCondition, dof, variance, covariance, errors, note, rate, smallest);
    }

    private static double Cosine(double[][] j, double[] r)
    {
        var rn = Dense.Norm(r);
        if (rn == 0) return 0;
        var worst = 0.0;
        for (var c = 0; c < j[0].Length; c++)
        {
            var cn = ColumnNorm(j, c);
            if (cn == 0) continue;
            var dot = 0.0;
            for (var i = 0; i < j.Length; i++) dot += j[i][c] * r[i];
            worst = Math.Max(worst, Math.Abs(dot) / (cn * rn));
        }
        return worst;
    }

    private static double ColumnNorm(double[][] j, int c)
    {
        var s = 0.0;
        for (var i = 0; i < j.Length; i++) s += j[i][c] * j[i][c];
        return Math.Sqrt(s);
    }

    private static double ScaledNorm(double[] scale, IReadOnlyList<double> v)
    {
        var s = 0.0;
        for (var i = 0; i < v.Count; i++) s += scale[i] * v[i] * scale[i] * v[i];
        return Math.Sqrt(s);
    }

    /// <summary>
    /// The rounding level of S at a point. A residual is computed from terms about as large as |rᵢ| + Σⱼ |Jᵢⱼ θⱼ| (for f(t, θ) − y that is about |y|),
    /// so it carries a rounding error of a few units in the last place of that size, and S carries 2|rᵢ| times it, summed. A change in S below this
    /// cannot be told from rounding.
    /// </summary>
    private static double Noise(ResidualPoint point)
    {
        const double unit = 8 * 2.220446049250313e-16;
        var total = 0.0;
        for (var i = 0; i < point.R.Length; i++)
        {
            var size = Math.Abs(point.R[i]);
            for (var j = 0; j < point.X.Length; j++) size += Math.Abs(point.J[i][j] * point.X[j]);
            var error = unit * size;
            total += 2 * Math.Abs(point.R[i]) * error + error * error;
        }
        return Math.Max(total, 1e-14 * Dense.Dot(point.R, point.R));
    }

    private static string? Join(string? a, string b) => a is null ? b : $"{a}; {b}";

    private static LeastSquaresResult Invalid(double[] start, string detail, AdResiduals residuals) =>
        new(NumericalStatus.InvalidArgument, start, [], double.NaN, double.NaN, [], double.NaN, detail, null, [], [], 0, residuals.Evaluations, [], detail);
}
