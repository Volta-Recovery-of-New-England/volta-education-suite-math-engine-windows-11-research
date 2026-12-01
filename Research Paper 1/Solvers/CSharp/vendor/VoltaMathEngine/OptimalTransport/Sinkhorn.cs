using VoltaMathEngine.Numerics;
namespace VoltaMathEngine.OptimalTransport;

/// <summary>The outcome of Sinkhorn's algorithm. Every number is a floating-point value; none is exact.</summary>
internal sealed record SinkhornResult(
    double[,] Plan,
    double[] F,
    double[] G,
    int Iterations,
    bool Converged,
    double MarginalError,
    double? TransportCost,
    double? LowerBound,
    double? UpperBound,
    double? BiasBound,
    double? Contraction,
    double? HilbertError,
    double? RateBound,
    string? RateRefusal,
    bool KernelUnderflows,
    bool StrictlyPositiveKernel);

/// <summary>
/// Entropic optimal transport by Sinkhorn's algorithm in the log domain. With the cost form, P = exp((f ⊕ g − C)/ε); with the kernel form,
/// P = diag(u) K diag(v) and log K stands for −C/ε. The iteration stops when ‖P1 − a‖₁ + ‖Pᵀ1 − b‖₁ ≤ 10⁻⁹ or at the iteration cap.
/// </summary>
internal static class Sinkhorn
{
    internal const double Tolerance = 1e-9;
    internal const int DefaultIterations = 10_000;
    internal const int MaximumIterations = 1_000_000;
    internal const int RateSizeCap = 40;

    /// <summary>The kernel form needs every entry of K above this, so that log K and the scalings stay far from underflow.</summary>
    internal const double KernelFloor = 1e-250;

    /// <summary>Runs the iteration on log K (−C/ε for the cost form) and, for the cost form, builds the bracket and bias bound.</summary>
    internal static SinkhornResult Run(double[] a, double[] b, double[,] logKernel, double[,]? cost, double epsilon, int cap)
    {
        int n = a.Length, m = b.Length;
        double massA = a.Sum(), massB = b.Sum();
        if (Math.Abs(massA - massB) > 1e-12 * Math.Max(massA, massB))
            throw new TransportRefusal(OptimalTransportCodes.MarginalMismatch, $"The first measure has mass {massA:G15} and the second has mass {massB:G15}; a transport plan needs equal masses.");
        var mass = massA;
        for (var i = 0; i < n; i++)
            if (a[i] > 0 && Enumerable.Range(0, m).All(j => b[j] == 0 || double.IsNegativeInfinity(logKernel[i, j])))
                throw new TransportRefusal(OptimalTransportCodes.KernelUnderflow, $"Row {i + 1} of the kernel is zero wherever the second measure has mass, but the first measure has mass there, so no scaling matches the marginals.");
        for (var j = 0; j < m; j++)
            if (b[j] > 0 && Enumerable.Range(0, n).All(i => a[i] == 0 || double.IsNegativeInfinity(logKernel[i, j])))
                throw new TransportRefusal(OptimalTransportCodes.KernelUnderflow, $"Column {j + 1} of the kernel is zero wherever the first measure has mass, but the second measure has mass there, so no scaling matches the marginals.");
        var logA = a.Select(v => Math.Log(v)).ToArray();
        var logB = b.Select(v => Math.Log(v)).ToArray();
        // f and g are in units of log K here: P_ij = exp(f_i + g_j + logK_ij).
        var f = new double[n];
        var g = new double[m];
        var iterations = 0;
        var error = double.PositiveInfinity;
        for (; iterations < cap; iterations++)
        {
            for (var i = 0; i < n; i++) f[i] = a[i] == 0 ? double.NegativeInfinity : logA[i] - LogSumExp(m, j => g[j] + logKernel[i, j]);
            for (var j = 0; j < m; j++) g[j] = b[j] == 0 ? double.NegativeInfinity : logB[j] - LogSumExp(n, i => f[i] + logKernel[i, j]);
            error = MarginalError(a, b, Plan(f, g, logKernel));
            if (double.IsNaN(error)) throw new TransportRefusal(OptimalTransportCodes.KernelUnderflow, "A row or column of the kernel is zero where its measure has mass, so no scaling matches the marginals.");
            if (error <= Tolerance) { iterations++; break; }
        }
        var plan = Plan(f, g, logKernel);
        var converged = error <= Tolerance;
        var positive = true;
        foreach (var v in logKernel) positive &= double.IsFinite(v);
        var underflow = false;
        for (var i = 0; i < n && !underflow; i++)
        {
            var best = double.NegativeInfinity;
            for (var j = 0; j < m; j++) best = Math.Max(best, logKernel[i, j]);
            underflow = best < -745;
        }

        double? transport = null, lower = null, upper = null, bias = null;
        if (cost is not null)
        {
            transport = 0;
            for (var i = 0; i < n; i++) for (var j = 0; j < m; j++) transport += cost[i, j] * plan[i, j];
            // Dual-feasible lower bound: start from g, take the c-transform both ways.
            var gc = new double[m];
            for (var j = 0; j < m; j++) gc[j] = double.IsFinite(g[j]) ? epsilon * g[j] : 0;
            var fl = new double[n];
            for (var i = 0; i < n; i++) { fl[i] = double.PositiveInfinity; for (var j = 0; j < m; j++) fl[i] = Math.Min(fl[i], cost[i, j] - gc[j]); }
            var gl = new double[m];
            for (var j = 0; j < m; j++) { gl[j] = double.PositiveInfinity; for (var i = 0; i < n; i++) gl[j] = Math.Min(gl[j], cost[i, j] - fl[i]); }
            lower = fl.Select((v, i) => v * a[i]).Sum() + gl.Select((v, j) => v * b[j]).Sum();
            var rounded = Round(plan, a, b);
            upper = 0;
            for (var i = 0; i < n; i++) for (var j = 0; j < m; j++) upper += cost[i, j] * rounded[i, j];
            bias = mass * epsilon * Math.Log((double)n * m);
        }

        double? contraction = null, hilbert = null, rate = null;
        string? refusal = null;
        if (!positive) refusal = "The kernel has a zero entry, so it is not strictly positive and the Birkhoff contraction gives no rate.";
        else if (n > RateSizeCap || m > RateSizeCap) refusal = $"The contraction factor is computed only for n, m ≤ {RateSizeCap}.";
        else if (a.Any(v => v <= 0) || b.Any(v => v <= 0)) refusal = "A weight is 0, so the Hilbert projective distance to the marginal is not defined.";
        else
        {
            var logEta = double.NegativeInfinity;
            for (var i = 0; i < n; i++)
                for (var j = 0; j < n; j++)
                    for (var k = 0; k < m; k++)
                        for (var l = 0; l < m; l++)
                            logEta = Math.Max(logEta, logKernel[i, k] + logKernel[j, l] - logKernel[j, k] - logKernel[i, l]);
            var root = Math.Exp(logEta / 2);
            var lambda = double.IsFinite(root) ? (root - 1) / (root + 1) : 1;
            contraction = lambda;
            var gap = 1 - lambda * lambda;
            var ratios = Enumerable.Range(0, n).Select(i => Enumerable.Range(0, m).Sum(j => plan[i, j]) / a[i]).ToArray();
            hilbert = Math.Log(ratios.Max()) - Math.Log(ratios.Min());
            if (gap < 1e-8) refusal = $"The contraction factor λ = {lambda:G6} leaves 1 − λ² = {gap:G3} < 10⁻⁸, so the rate bound is vacuous.";
            else rate = hilbert / gap;
        }
        return new SinkhornResult(plan, f.Select(v => epsilon * v).ToArray(), g.Select(v => epsilon * v).ToArray(), iterations, converged, error,
            transport, lower, upper, bias, contraction, hilbert, rate, refusal, underflow, positive);
    }

    private static double LogSumExp(int count, Func<int, double> term)
    {
        var best = double.NegativeInfinity;
        for (var k = 0; k < count; k++) best = Math.Max(best, term(k));
        if (double.IsNegativeInfinity(best)) return double.NegativeInfinity;
        var sum = 0.0;
        for (var k = 0; k < count; k++) sum += Math.Exp(term(k) - best);
        return best + Math.Log(sum);
    }

    private static double[,] Plan(double[] f, double[] g, double[,] logKernel)
    {
        int n = f.Length, m = g.Length;
        var plan = new double[n, m];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < m; j++)
            {
                var e = f[i] + g[j] + logKernel[i, j];
                plan[i, j] = double.IsNaN(e) || double.IsNegativeInfinity(e) ? 0 : Math.Exp(e);
            }
        return plan;
    }

    internal static double MarginalError(double[] a, double[] b, double[,] plan)
    {
        int n = a.Length, m = b.Length;
        var error = 0.0;
        for (var i = 0; i < n; i++) { var s = 0.0; for (var j = 0; j < m; j++) s += plan[i, j]; error += Math.Abs(s - a[i]); }
        for (var j = 0; j < m; j++) { var s = 0.0; for (var i = 0; i < n; i++) s += plan[i, j]; error += Math.Abs(s - b[j]); }
        return error;
    }

    /// <summary>
    /// Rounds a nearly feasible plan onto the transport polytope (Altschuler, Weed and Rigollet): scale rows down to a, columns down to b, then add
    /// e_a e_bᵀ/‖e_a‖₁ for the remaining deficits. The result is feasible, so its cost is an upper bound for the transport cost.
    /// </summary>
    internal static double[,] Round(double[,] plan, double[] a, double[] b)
    {
        int n = a.Length, m = b.Length;
        var p = (double[,])plan.Clone();
        for (var i = 0; i < n; i++)
        {
            var s = 0.0; for (var j = 0; j < m; j++) s += p[i, j];
            if (s > a[i]) { var r = a[i] / s; for (var j = 0; j < m; j++) p[i, j] *= r; }
        }
        for (var j = 0; j < m; j++)
        {
            var s = 0.0; for (var i = 0; i < n; i++) s += p[i, j];
            if (s > b[j]) { var r = b[j] / s; for (var i = 0; i < n; i++) p[i, j] *= r; }
        }
        var ea = new double[n];
        var eb = new double[m];
        for (var i = 0; i < n; i++) { var s = 0.0; for (var j = 0; j < m; j++) s += p[i, j]; ea[i] = Math.Max(0, a[i] - s); }
        for (var j = 0; j < m; j++) { var s = 0.0; for (var i = 0; i < n; i++) s += p[i, j]; eb[j] = Math.Max(0, b[j] - s); }
        var total = ea.Sum();
        if (total > 0) for (var i = 0; i < n; i++) for (var j = 0; j < m; j++) p[i, j] += ea[i] * eb[j] / total;
        return p;
    }
}
