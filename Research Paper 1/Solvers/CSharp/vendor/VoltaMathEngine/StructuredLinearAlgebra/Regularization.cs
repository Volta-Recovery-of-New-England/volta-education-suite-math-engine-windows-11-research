using VoltaMathEngine.LinearAlgebra;

namespace VoltaMathEngine.StructuredLinearAlgebra;

/// <summary>A refusal raised by the structured linear algebra core, carrying its code.</summary>
internal sealed class StructuredRefusal(string code, string message) : Exception(message)
{
    public string Code { get; } = code;
}

/// <summary>
/// The singular value expansion of a discrete ill-posed problem Ax ≈ b: σⱼ, βⱼ = uⱼᵀb, the right singular vectors and the part of b outside the
/// range of U, ‖b‖² − Σβⱼ², which no x can fit.
/// </summary>
internal sealed record SingularExpansion(double[] Sigma, double[] Beta, DenseMatrix V, double OutsideRange, double DataNorm, int Rows, int Columns)
{
    /// <summary>The number of nonzero singular values.</summary>
    public int Rank => Sigma.Count(static s => s > 0);
}

/// <summary>A regularized solution with the parameter, the rule that chose it and the residual and solution norms.</summary>
internal sealed record RegularizedSolution(double[] Solution, double Parameter, string Rule, double ResidualNorm, double SolutionNorm, double EffectiveDegrees);

/// <summary>
/// Tikhonov regularization and truncated SVD through filter factors on the singular value expansion, with the parameter chosen by the
/// discrepancy principle (needs the noise level δ), generalized cross-validation (needs nothing) or the L-curve corner (a heuristic, reported as
/// such), and the discrete Picard ratios |uⱼᵀb|/σⱼ that show whether the data carry information on each singular direction.
/// </summary>
internal static class Regularization
{
    /// <summary>Points on the logarithmic grid that GCV and the L-curve search before refining.</summary>
    internal const int GridPoints = 2001;

    /// <summary>The largest matrix the dense SVD accepts here.</summary>
    internal const int MaximumDimension = 256;

    internal static SingularExpansion Expand(DenseMatrix a, IReadOnlyList<double> b)
    {
        if (a.Rows != b.Count) throw new StructuredRefusal(StructuredCodes.InvalidArgument, $"The matrix has {a.Rows} rows but the data have {b.Count} entries.");
        if (a.Rows < a.Columns) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The matrix needs at least as many rows as columns.");
        if (Math.Max(a.Rows, a.Columns) > MaximumDimension) throw new StructuredRefusal(StructuredCodes.ResourceLimited, $"At most {MaximumDimension} rows are accepted.");
        if (b.Any(v => !double.IsFinite(v))) throw new StructuredRefusal(StructuredCodes.InvalidDomain, "Every data value must be a finite number.");
        var (u, sigma, v) = OneSidedJacobi(a);
        var beta = new double[sigma.Length];
        for (var j = 0; j < sigma.Length; j++)
        {
            if (sigma[j] == 0) continue;
            double sum = 0;
            for (var i = 0; i < a.Rows; i++) sum += u[i][j] * b[i];
            beta[j] = sum;
        }
        var dataNorm = Math.Sqrt(b.Sum(static x => x * x));
        // the part of b outside the range: what no x fits, including the directions of exactly zero singular values
        var outside = Math.Max(0, dataNorm * dataNorm - beta.Sum(static x => x * x));
        return new(sigma, beta, new DenseMatrix(a.Columns, a.Columns, v.SelectMany(static r => r)), outside, dataNorm, a.Rows, a.Columns);
    }

    /// <summary>
    /// The SVD by one-sided (Hestenes) Jacobi rotations on the columns of A, run until every column pair is orthogonal to working precision
    /// relative to its own norms, |aₚᵀa_q| ≤ ε‖aₚ‖‖a_q‖. That stopping rule keeps the left singular vectors orthonormal to working precision even for
    /// singular values far below ε‖A‖, which the noise analysis of a regularization problem needs: the noise sits in exactly those directions.
    /// Returns U (m×n, row-major arrays), σ in descending order and V (n×n), with uⱼ = 0 where σⱼ = 0.
    /// </summary>
    private static (double[][] U, double[] Sigma, double[][] V) OneSidedJacobi(DenseMatrix a)
    {
        int m = a.Rows, n = a.Columns;
        var w = a.ToArrays();
        var v = DenseMatrix.Identity(n).ToArrays();
        const double eps = 2.220446049250313e-16;
        var converged = false;
        for (var sweep = 0; sweep < 80 && !converged; sweep++)
        {
            converged = true;
            for (var p = 0; p < n - 1; p++)
                for (var q = p + 1; q < n; q++)
                {
                    double alpha = 0, beta = 0, gamma = 0;
                    for (var i = 0; i < m; i++) { alpha += w[i][p] * w[i][p]; beta += w[i][q] * w[i][q]; gamma += w[i][p] * w[i][q]; }
                    if (gamma == 0 || Math.Abs(gamma) <= eps * Math.Sqrt(alpha * beta)) continue;
                    converged = false;
                    var zeta = (beta - alpha) / (2 * gamma);
                    var t = Math.Sign(zeta == 0 ? 1 : zeta) / (Math.Abs(zeta) + Math.Sqrt(1 + zeta * zeta));
                    var c = 1 / Math.Sqrt(1 + t * t);
                    var s = c * t;
                    for (var i = 0; i < m; i++) { var (x, y) = (w[i][p], w[i][q]); w[i][p] = c * x - s * y; w[i][q] = s * x + c * y; }
                    for (var i = 0; i < n; i++) { var (x, y) = (v[i][p], v[i][q]); v[i][p] = c * x - s * y; v[i][q] = s * x + c * y; }
                }
        }
        if (!converged) throw new StructuredRefusal(StructuredCodes.InvalidDomain, "The Jacobi rotations for the singular value decomposition did not converge within 80 sweeps.");
        var norms = Enumerable.Range(0, n).Select(j => Math.Sqrt(Enumerable.Range(0, m).Sum(i => w[i][j] * w[i][j]))).ToArray();
        var order = Enumerable.Range(0, n).OrderByDescending(j => norms[j]).ToArray();
        var u = new double[m][];
        var vs = new double[n][];
        for (var i = 0; i < m; i++) u[i] = new double[n];
        for (var i = 0; i < n; i++) vs[i] = new double[n];
        var sigma = new double[n];
        for (var k = 0; k < n; k++)
        {
            var j = order[k];
            sigma[k] = norms[j];
            for (var i = 0; i < n; i++) vs[i][k] = v[i][j];
            if (norms[j] > 0) for (var i = 0; i < m; i++) u[i][k] = w[i][j] / norms[j];
        }
        return (u, sigma, vs);
    }

    internal static double Filter(double sigma, double lambda) => sigma == 0 ? 0 : sigma * sigma / (sigma * sigma + lambda * lambda);

    /// <summary>x_λ = Σ fⱼ βⱼ/σⱼ vⱼ with fⱼ = σⱼ²/(σⱼ² + λ²), the minimizer of ‖Ax − b‖² + λ²‖x‖².</summary>
    internal static double[] Tikhonov(SingularExpansion e, double lambda) => Combine(e, j => Filter(e.Sigma[j], lambda));

    /// <summary>The truncated SVD solution from the k largest singular values.</summary>
    internal static double[] Truncated(SingularExpansion e, int k) => Combine(e, j => j < k && e.Sigma[j] > 0 ? 1 : 0);

    private static double[] Combine(SingularExpansion e, Func<int, double> filter)
    {
        var x = new double[e.Columns];
        for (var j = 0; j < e.Sigma.Length; j++)
        {
            var f = filter(j);
            if (f == 0 || e.Sigma[j] == 0) continue;
            var c = f * e.Beta[j] / e.Sigma[j];
            for (var i = 0; i < e.Columns; i++) x[i] += c * e.V[i, j];
        }
        return x;
    }

    internal static double TikhonovResidual(SingularExpansion e, double lambda)
    {
        var sum = e.OutsideRange;
        for (var j = 0; j < e.Sigma.Length; j++)
        {
            if (e.Sigma[j] == 0) continue;
            var r = (1 - Filter(e.Sigma[j], lambda)) * e.Beta[j];
            sum += r * r;
        }
        return Math.Sqrt(sum);
    }

    internal static double TikhonovSolutionNorm(SingularExpansion e, double lambda)
    {
        double sum = 0;
        for (var j = 0; j < e.Sigma.Length; j++)
        {
            if (e.Sigma[j] == 0) continue;
            var c = Filter(e.Sigma[j], lambda) * e.Beta[j] / e.Sigma[j];
            sum += c * c;
        }
        return Math.Sqrt(sum);
    }

    internal static double TruncatedResidual(SingularExpansion e, int k)
    {
        var sum = e.OutsideRange;
        for (var j = k; j < e.Sigma.Length; j++) if (e.Sigma[j] > 0) sum += e.Beta[j] * e.Beta[j];
        return Math.Sqrt(sum);
    }

    private static double EffectiveDegrees(SingularExpansion e, double lambda) => e.Sigma.Sum(s => Filter(s, lambda));

    internal static RegularizedSolution AtParameter(SingularExpansion e, double lambda, string rule)
    {
        if (!(lambda >= 0) || !double.IsFinite(lambda)) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The regularization parameter λ must be a finite number ≥ 0.");
        return new(Tikhonov(e, lambda), lambda, rule, TikhonovResidual(e, lambda), TikhonovSolutionNorm(e, lambda), EffectiveDegrees(e, lambda));
    }

    /// <summary>
    /// The discrepancy principle: the λ with ‖Ax_λ − b‖ = δ. The residual increases strictly with λ from its floor (the part of b no x fits) to ‖b‖,
    /// so the root is unique when δ lies strictly between, and it is found by bisection in log λ to full precision.
    /// </summary>
    internal static RegularizedSolution Discrepancy(SingularExpansion e, double delta)
    {
        if (!(delta > 0) || !double.IsFinite(delta)) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The noise level δ must be a finite number > 0.");
        var floor = Math.Sqrt(e.OutsideRange);
        if (delta <= floor)
            throw new StructuredRefusal(StructuredCodes.NoiseBelowFloor,
                $"The noise level δ = {G(delta)} is not above the residual floor {G(floor)} that even the unregularized solution leaves, so no λ gives ‖Ax − b‖ = δ.");
        if (delta >= e.DataNorm)
            throw new StructuredRefusal(StructuredCodes.NoiseAboveData,
                $"The noise level δ = {G(delta)} is at least ‖b‖ = {G(e.DataNorm)}, so the discrepancy principle selects x = 0: the data hold no signal above the noise.");
        var top = e.Sigma.Max();
        double lo = top * 1e-20, hi = top * 1e10;
        for (var i = 0; i < 300 && hi / lo > 1 + 1e-15; i++)
        {
            var mid = Math.Sqrt(lo * hi);
            if (TikhonovResidual(e, mid) < delta) lo = mid; else hi = mid;
        }
        return AtParameter(e, Math.Sqrt(lo * hi), "discrepancy principle");
    }

    /// <summary>
    /// Generalized cross-validation: λ minimizing ‖Ax_λ − b‖² / (m − Σfⱼ)², searched on a logarithmic grid from σ₁·10⁻⁸ to σ₁ and refined by
    /// golden section between the neighbours of the best grid point. GCV needs no noise level, but it can pick a λ far too small when the noise is
    /// correlated or the minimum is flat; the notes say so.
    /// </summary>
    internal static RegularizedSolution Gcv(SingularExpansion e)
    {
        double Score(double lambda)
        {
            var r = TikhonovResidual(e, lambda);
            var d = e.Rows - EffectiveDegrees(e, lambda);
            return r * r / (d * d);
        }
        var lambda = GridMinimum(e, Score);
        return AtParameter(e, lambda, "generalized cross-validation");
    }

    /// <summary>The point of greatest curvature of the curve (log‖Ax_λ − b‖, log‖x_λ‖); a heuristic diagnostic with no guarantee.</summary>
    internal static RegularizedSolution LCurve(SingularExpansion e)
    {
        double Curvature(double lambda)
        {
            const double h = 1e-3;
            double P(double l) => Math.Log(TikhonovResidual(e, l));
            double Q(double l) => Math.Log(TikhonovSolutionNorm(e, l));
            double l0 = lambda, lm = lambda * Math.Exp(-h), lp = lambda * Math.Exp(h);
            var (p0, pm, pp) = (P(l0), P(lm), P(lp));
            var (q0, qm, qp) = (Q(l0), Q(lm), Q(lp));
            var dp = (pp - pm) / (2 * h); var dq = (qp - qm) / (2 * h);
            var ddp = (pp - 2 * p0 + pm) / (h * h); var ddq = (qp - 2 * q0 + qm) / (h * h);
            var denominator = Math.Pow(dp * dp + dq * dq, 1.5);
            // the corner is where the curve turns most sharply; negative so that the shared search minimizes
            return denominator == 0 || !double.IsFinite(denominator) ? 0 : -(dp * ddq - ddp * dq) / denominator;
        }
        var lambda = GridMinimum(e, Curvature);
        return AtParameter(e, lambda, "L-curve corner");
    }

    private static double GridMinimum(SingularExpansion e, Func<double, double> score)
    {
        var positive = e.Sigma.Where(static s => s > 0).ToArray();
        if (positive.Length == 0) throw new StructuredRefusal(StructuredCodes.InvalidDomain, "The matrix is zero.");
        var top = positive.Max();
        double logLo = Math.Log(top * 1e-8), logHi = Math.Log(top);
        var best = 0;
        var bestValue = double.PositiveInfinity;
        var logs = new double[GridPoints];
        for (var i = 0; i < GridPoints; i++)
        {
            logs[i] = logLo + (logHi - logLo) * i / (GridPoints - 1);
            var v = score(Math.Exp(logs[i]));
            if (v < bestValue) { bestValue = v; best = i; }
        }
        // a minimizer at an end of the range is not a located optimum: the rule would go on decreasing past it, so the extreme λ is refused
        if (best == 0 || best == GridPoints - 1)
            throw new StructuredRefusal(StructuredCodes.ExtremeParameter,
                $"The rule's optimum lies at the {(best == 0 ? "lower" : "upper")} end of the searched range λ ∈ [{G(top * 1e-8)}, {G(top)}] (σ₁·10⁻⁸ to σ₁), so it chose no interior parameter; the extreme λ is refused. Give λ directly or use the discrepancy principle with the noise level.");
        double a = logs[Math.Max(0, best - 1)], b = logs[Math.Min(GridPoints - 1, best + 1)];
        var ratio = (Math.Sqrt(5) - 1) / 2;
        double c = b - ratio * (b - a), d = a + ratio * (b - a);
        double fc = score(Math.Exp(c)), fd = score(Math.Exp(d));
        for (var i = 0; i < 200 && b - a > 1e-12; i++)
        {
            if (fc < fd) { b = d; d = c; fd = fc; c = b - ratio * (b - a); fc = score(Math.Exp(c)); }
            else { a = c; c = d; fc = fd; d = a + ratio * (b - a); fd = score(Math.Exp(d)); }
        }
        var refined = (a + b) / 2;
        return score(Math.Exp(refined)) <= bestValue ? Math.Exp(refined) : Math.Exp(logs[best]);
    }

    /// <summary>The truncated SVD with k chosen as the smallest index whose residual is at most δ.</summary>
    internal static (double[] Solution, int K, double Residual) TruncatedDiscrepancy(SingularExpansion e, double delta)
    {
        if (!(delta > 0) || !double.IsFinite(delta)) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The noise level δ must be a finite number > 0.");
        var floor = Math.Sqrt(e.OutsideRange);
        if (delta < floor)
            throw new StructuredRefusal(StructuredCodes.NoiseBelowFloor, $"The noise level δ = {G(delta)} is below the residual floor {G(floor)}, so no truncation reaches it.");
        if (delta >= e.DataNorm)
            throw new StructuredRefusal(StructuredCodes.NoiseAboveData, $"The noise level δ = {G(delta)} is at least ‖b‖ = {G(e.DataNorm)}, so the discrepancy principle selects x = 0.");
        for (var k = 0; k <= e.Rank; k++)
        {
            var r = TruncatedResidual(e, k);
            if (r <= delta) return (Truncated(e, k), k, r);
        }
        return (Truncated(e, e.Rank), e.Rank, TruncatedResidual(e, e.Rank));
    }

    /// <summary>
    /// The discrete Picard ratios |βⱼ|/σⱼ for the singular values above the rounding floor ε·σ₁ (smaller ones are zero to working precision and
    /// carry no information), the coefficients |βⱼ| themselves, and the index after which |βⱼ| stops decaying.
    /// </summary>
    internal static (double[] Ratios, double[] Coefficients, int NoiseIndex, int Floored) Picard(SingularExpansion e)
    {
        const double eps = 2.220446049250313e-16;
        var top = e.Sigma.Length == 0 ? 0 : e.Sigma.Max();
        var rank = e.Sigma.Count(s => s > eps * top);
        var floored = e.Rank - rank;
        var ratios = new double[rank];
        var coefficients = new double[rank];
        for (var j = 0; j < rank; j++) { coefficients[j] = Math.Abs(e.Beta[j]); ratios[j] = coefficients[j] / e.Sigma[j]; }
        // the noise level of the coefficients: the median |βⱼ| over the trailing half of the spectrum, where white noise dominates
        var tail = coefficients.Skip(rank / 2).OrderBy(static v => v).ToArray();
        var noise = tail.Length == 0 ? 0 : tail[tail.Length / 2];
        var index = rank;
        for (var j = 0; j < rank; j++)
        {
            // the first index from which a moving window of |βⱼ| stays within a factor of 10 of the noise level
            var window = coefficients.Skip(j).Take(Math.Min(4, rank - j)).ToArray();
            if (window.Length > 0 && window.Max() <= 10 * noise) { index = j; break; }
        }
        return (ratios, coefficients, index, floored);
    }

    private static string G(double value) => value.ToString("G6", System.Globalization.CultureInfo.InvariantCulture);
}
