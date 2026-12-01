using System.Collections.Immutable;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.LinearSystems;

/// <summary>The singular values of a matrix (largest first), the rank tolerance τ = max(m, n)·σ₁·ε and the numerical rank it gives.</summary>
internal sealed record NumericalRank(double[] Sigma, double Tau, int Rank, bool NearTolerance)
{
    public double SigmaMax => Sigma.Length == 0 ? 0 : Sigma[0];
    public double SigmaMin => Sigma.Length == 0 ? 0 : Sigma[^1];
}

/// <summary>A floating-point solve: the LU solution, the exact backward error of what was returned, the condition numbers and the status.</summary>
internal sealed record NumericSolution(
    double[]? X,
    string Status,
    double KappaInfinity,
    double Kappa2,
    double BackwardError,
    double BackwardErrorTyped,
    double ForwardEstimate,
    double ResidualInfinity,
    int RefinementSteps,
    double? BackwardErrorBeforeRefinement,
    string? Diagnostic);

internal static class LinearSystemNumerics
{
    /// <summary>ε, the spacing of doubles at 1 (2⁻⁵²), used in the rank tolerance.</summary>
    internal static readonly double Epsilon = Math.ScaleB(1.0, -52);

    /// <summary>u, the unit roundoff of double precision (2⁻⁵³).</summary>
    internal static readonly double UnitRoundoff = Math.ScaleB(1.0, -53);

    /// <summary>The ill-conditioning line of the floating-point solve: κ∞·u above this promises no digits.</summary>
    internal const double IllConditionedLine = 1e-2;

    internal static double[,] Round(Rational[,] a)
    {
        var m = a.GetLength(0);
        var n = a.GetLength(1);
        var d = new double[m, n];
        for (var i = 0; i < m; i++)
            for (var j = 0; j < n; j++) d[i, j] = LinearSystemInput.ToDouble(a[i, j]);
        return d;
    }

    internal static double[] Round(Rational[] v) => [.. v.Select(LinearSystemInput.ToDouble)];

    internal static DenseMatrix Dense(double[,] a) => new(a.GetLength(0), a.GetLength(1), Enumerable.Range(0, a.GetLength(0) * a.GetLength(1)).Select(k => a[k / a.GetLength(1), k % a.GetLength(1)]));

    /// <summary>The exact rational values of the doubles a matrix rounds to: the data a floating-point route actually works on.</summary>
    internal static Rational[,] Exact(double[,] a)
    {
        var m = a.GetLength(0);
        var n = a.GetLength(1);
        var e = new Rational[m, n];
        for (var i = 0; i < m; i++)
            for (var j = 0; j < n; j++) e[i, j] = LinearSystemInput.FromDouble(a[i, j]);
        return e;
    }

    internal static Rational[] Exact(double[] v) => [.. v.Select(LinearSystemInput.FromDouble)];

    /// <summary>
    /// The numerical rank of the rounded matrix: the number of singular values above τ = max(m, n)·σ₁·ε with ε = 2⁻⁵². A wide matrix is padded with zero
    /// rows, which changes no singular value. The rank is flagged as near the tolerance when some σ lies within a factor of 10 of τ.
    /// </summary>
    internal static NumericalRank Rank(double[,] a)
    {
        var m = a.GetLength(0);
        var n = a.GetLength(1);
        if (m == 0 || n == 0) return new([], 0, 0, false);
        var sigma = Sigma(a);
        var tau = Math.Max(m, n) * sigma[0] * Epsilon;
        var rank = sigma.Count(s => s > tau);
        var near = tau > 0 && sigma.Any(s => s >= tau / 10 && s <= tau * 10);
        return new(sigma, tau, rank, near);
    }

    internal static double[] Sigma(double[,] a) => [.. Jacobi(a).Sigma.Take(Math.Min(a.GetLength(0), a.GetLength(1)))];

    /// <summary>A basis of the numerical null space: the right singular vectors whose singular values are at most τ.</summary>
    internal static ImmutableArray<double[]> NullBasis(double[,] a, double tau)
    {
        var (sigma, v, _) = Jacobi(a);
        var basis = ImmutableArray.CreateBuilder<double[]>();
        for (var k = 0; k < sigma.Length; k++)
            if (sigma[k] <= tau) basis.Add(v[k]);
        return basis.ToImmutable();
    }

    /// <summary>
    /// The singular value decomposition of the rounded matrix by one-sided (Hestenes) Jacobi rotations: columns are rotated in pairs until every pair has
    /// cosine at most r·ε for columns of length r (the rounding level of the cosine itself), which leaves each singular value with an error of order ε‖A‖ and no cutoff; a column already at the rounding level ε·‖A‖F is not rotated. A wide matrix is padded
    /// with zero rows, which changes no singular value, and an extreme matrix is scaled by a power of two first. Returns σ largest first, the matching
    /// right singular vectors, and the rotated columns W = U·Σ (so W column k is σₖ·uₖ).
    /// </summary>
    internal static (double[] Sigma, double[][] V, double[][] W) Jacobi(double[,] a)
    {
        var m = a.GetLength(0);
        var n = a.GetLength(1);
        var rows = Math.Max(m, n);
        var largest = 0.0;
        foreach (var x in a) largest = Math.Max(largest, Math.Abs(x));
        if (!double.IsFinite(largest)) throw new ArgumentException("The matrix has an entry that is not a finite number.");
        var exponent = largest == 0 ? 0 : Math.ILogB(largest);
        var w = new double[n][];
        var v = new double[n][];
        for (var j = 0; j < n; j++)
        {
            w[j] = new double[rows];
            for (var i = 0; i < m; i++) w[j][i] = Math.ScaleB(a[i, j], -exponent);
            v[j] = new double[n];
            v[j][j] = 1;
        }
        // the inner product of two columns of length r carries a rounding error up to r·ε·‖w_p‖‖w_q‖, so a cosine below r·ε is zero as far as it can be computed
        var tolerance = rows * Epsilon;
        // a column whose norm is at the rounding level ε·‖A‖F of the data is noise: its direction is not determined, so rotating it against another column
        // only reshuffles rounding error and never meets the cosine test; it is left as it is, and its σ is already within the ε·‖A‖ accuracy claimed
        var frobenius = 0.0;
        foreach (var col in w) foreach (var x in col) frobenius += x * x;
        var noise = Epsilon * Epsilon * frobenius;
        var converged = false;
        for (var sweep = 0; sweep < 100 && !converged; sweep++)
        {
            converged = true;
            for (var p = 0; p < n - 1; p++)
                for (var q = p + 1; q < n; q++)
                {
                    double alpha = 0, beta = 0, gamma = 0;
                    for (var i = 0; i < rows; i++) { alpha += w[p][i] * w[p][i]; beta += w[q][i] * w[q][i]; gamma += w[p][i] * w[q][i]; }
                    if (alpha <= noise || beta <= noise || Math.Abs(gamma) <= tolerance * Math.Sqrt(alpha) * Math.Sqrt(beta)) continue;
                    converged = false;
                    var zeta = (beta - alpha) / (2 * gamma);
                    var t = (zeta >= 0 ? 1 : -1) / (Math.Abs(zeta) + Math.Sqrt(1 + zeta * zeta));
                    var c = 1 / Math.Sqrt(1 + t * t);
                    var s = c * t;
                    for (var i = 0; i < rows; i++) { var (x, y) = (w[p][i], w[q][i]); w[p][i] = c * x - s * y; w[q][i] = s * x + c * y; }
                    for (var i = 0; i < n; i++) { var (x, y) = (v[p][i], v[q][i]); v[p][i] = c * x - s * y; v[q][i] = s * x + c * y; }
                }
        }
        if (!converged) throw new InvalidOperationException("The Jacobi singular value iteration did not converge in 100 sweeps.");
        var sigma = w.Select(static col => Math.Sqrt(col.Sum(static x => x * x))).ToArray();
        var order = Enumerable.Range(0, n).OrderByDescending(j => sigma[j]).ToArray();
        return ([.. order.Select(j => Math.ScaleB(sigma[j], exponent))], [.. order.Select(j => v[j])], [.. order.Select(j => w[j].Take(m).Select(x => Math.ScaleB(x, exponent)).ToArray())]);
    }

    // ---- exact residual arithmetic -----------------------------------------------------------------------------------------------------------------

    internal static Rational[] Residual(Rational[,] a, Rational[] b, Rational[] x)
    {
        var r = new Rational[a.GetLength(0)];
        for (var i = 0; i < r.Length; i++)
        {
            var s = b[i];
            for (var j = 0; j < x.Length; j++) s -= a[i, j] * x[j];
            r[i] = s;
        }
        return r;
    }

    internal static Rational Abs(Rational v) => v < Rational.Zero ? -v : v;

    internal static Rational NormInfinity(Rational[] v) => v.Length == 0 ? Rational.Zero : v.Select(Abs).Max();

    internal static Rational NormInfinity(Rational[,] a)
    {
        var best = Rational.Zero;
        for (var i = 0; i < a.GetLength(0); i++)
        {
            var s = Rational.Zero;
            for (var j = 0; j < a.GetLength(1); j++) s += Abs(a[i, j]);
            if (s > best) best = s;
        }
        return best;
    }

    internal static Rational SquaredNorm(Rational[] v)
    {
        var s = Rational.Zero;
        foreach (var x in v) s += x * x;
        return s;
    }

    internal static double Norm2(Rational[] v) => Math.Sqrt(LinearSystemInput.ToDouble(SquaredNorm(v)));

    /// <summary>The normwise backward error ‖r‖∞ / (‖A‖∞‖x‖∞ + ‖b‖∞), evaluated exactly and rounded once.</summary>
    internal static double BackwardErrorInfinity(Rational[,] a, Rational[] b, Rational[] x)
    {
        var r = NormInfinity(Residual(a, b, x));
        if (r == Rational.Zero) return 0;
        var denominator = NormInfinity(a) * NormInfinity(x) + NormInfinity(b);
        return denominator == Rational.Zero ? double.PositiveInfinity : LinearSystemInput.ToDouble(r / denominator);
    }

    /// <summary>
    /// Solves a square system in double precision by LU with partial pivoting. A pivot that is exactly zero gives singular-to-working-precision; otherwise
    /// the backward error of the returned x is computed exactly against the rounded data, κ∞ comes from the explicit inverse and κ₂ from the SVD, and the
    /// solve is ill-conditioned when κ∞·u &gt; 10⁻². With refinement, each correction solves A d = r for the exact residual rounded once.
    /// </summary>
    internal static NumericSolution Solve(Rational[,] typedA, Rational[] typedB, bool refine)
    {
        var n = typedA.GetLength(0);
        var ad = Round(typedA);
        var bd = Round(typedB);
        var a = Dense(ad);
        var exactA = Exact(ad);
        var exactB = Exact(bd);
        var lu = a.LuDecomposition(new LinearTolerance(0, 0));
        var sigma = Sigma(ad);
        var kappa2 = sigma[^1] == 0 ? double.PositiveInfinity : sigma[0] / sigma[^1];
        if (!lu.IsOk)
            return new(null, LinearSystemCodes.SingularToWorkingPrecision, double.PositiveInfinity, kappa2, double.NaN, double.NaN, double.NaN, double.NaN, 0, null, lu.Diagnostic);
        var factor = lu.Value!;
        var first = factor.Solve(a, bd);
        if (!first.IsOk || first.Value!.Any(static v => !double.IsFinite(v)))
            return new(null, LinearSystemCodes.SingularToWorkingPrecision, double.PositiveInfinity, kappa2, double.NaN, double.NaN, double.NaN, double.NaN, 0, null, first.Diagnostic);
        var x = first.Value!;
        double? before = null;
        var steps = 0;
        if (refine)
        {
            before = BackwardErrorInfinity(exactA, exactB, Exact(x));
            for (; steps < 10; steps++)
            {
                var r = Round(Residual(exactA, exactB, Exact(x)));
                if (r.All(static v => v == 0)) break;
                var d = factor.Solve(a, r);
                if (!d.IsOk) break;
                var next = x.Zip(d.Value!, static (p, q) => p + q).ToArray();
                var dNorm = d.Value!.Max(Math.Abs);
                if (next.SequenceEqual(x)) break;
                x = next;
                if (dNorm <= UnitRoundoff * x.Max(Math.Abs)) { steps++; break; }
            }
        }
        var inverse = a.SolveMany(DenseMatrix.Identity(n), new LinearTolerance(0, 0));
        var kappaInf = inverse.IsOk ? a.NormInfinity() * inverse.Value!.NormInfinity() : double.PositiveInfinity;
        var exactX = Exact(x);
        var eta = BackwardErrorInfinity(exactA, exactB, exactX);
        var etaTyped = BackwardErrorInfinity(typedA, typedB, exactX);
        var residual = LinearSystemInput.ToDouble(NormInfinity(Residual(exactA, exactB, exactX)));
        var status = kappaInf * UnitRoundoff > IllConditionedLine ? LinearSystemCodes.IllConditioned : LinearSystemCodes.Numerical;
        return new(x, status, kappaInf, kappa2, eta, etaTyped, kappaInf * eta, residual, steps, before, null);
    }

    /// <summary>The minimum-norm least-squares point of the rounded data, x = Σ vₖ(uₖ·b)/σₖ over the singular values above τ.</summary>
    internal static (double[] X, int Rank, double Tau, double ResidualNorm) LeastSquares(double[,] a, double[] b)
    {
        var rank = Rank(a);
        var (sigma, v, w) = Jacobi(a);
        var n = a.GetLength(1);
        var x = new double[n];
        for (var k = 0; k < sigma.Length; k++)
        {
            if (sigma[k] <= rank.Tau) continue;
            // W column k is σₖuₖ, so (uₖ·b)/σₖ = (wₖ·b)/σₖ²
            var coefficient = w[k].Zip(b, static (p, q) => p * q).Sum() / sigma[k] / sigma[k];
            for (var j = 0; j < n; j++) x[j] += coefficient * v[k][j];
        }
        var r = Residual(Exact(a), Exact(b), Exact(x));
        return (x, rank.Rank, rank.Tau, Norm2(r));
    }
}
