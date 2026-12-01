namespace VoltaMathEngine.Optimization.QuasiNewton;

/// <summary>
/// The L-BFGS direction d = −H_k g by the two-loop recursion, where H_k is the BFGS inverse-Hessian approximation built from the stored pairs on the
/// base H₀ = γI by H ← VᵀHV + ρssᵀ with V = I − ρysᵀ and ρ = 1/(yᵀs), oldest pair first. H_k is never formed: the cost is about 4mn flops and the
/// storage the 2mn numbers of the pairs. With no pairs the direction is −g.
/// </summary>
internal static class LimitedMemoryDirection
{
    /// <summary>The direction from a history, with γ defaulting to sᵀy/yᵀy of the newest pair (1 when the history is empty).</summary>
    internal static double[] Direction(double[] g, CurvatureHistory history, double? gamma = null)
    {
        if (g.Length != history.Dimension) throw new ArgumentException("The gradient must have the dimension of the history.");
        var count = history.Count;
        var s = new double[count][];
        var y = new double[count][];
        var rho = new double[count];
        for (var i = 0; i < count; i++) (s[i], y[i], rho[i]) = history.Pair(i);
        return TwoLoop(g, s, y, rho, gamma ?? history.DefaultGamma);
    }

    /// <summary>
    /// The direction from pairs given oldest first. Every pair must have sᵀy &gt; 0 and γ must be positive, since otherwise H_k is not the positive
    /// definite approximation the recursion defines.
    /// </summary>
    internal static double[] Direction(double[] g, IReadOnlyList<(double[] S, double[] Y)> pairs, double gamma)
    {
        if (!(gamma > 0) || !double.IsFinite(gamma)) throw new ArgumentOutOfRangeException(nameof(gamma), "The base scaling γ must be positive and finite.");
        var s = new double[pairs.Count][];
        var y = new double[pairs.Count][];
        var rho = new double[pairs.Count];
        for (var i = 0; i < pairs.Count; i++)
        {
            if (pairs[i].S.Length != g.Length || pairs[i].Y.Length != g.Length) throw new ArgumentException("Every pair must have the dimension of the gradient.");
            var sy = Dot(pairs[i].S, pairs[i].Y);
            if (!(sy > 0) || !double.IsFinite(sy)) throw new ArgumentException($"Pair {i + 1} has sᵀy = {sy}, which is not positive.");
            (s[i], y[i], rho[i]) = (pairs[i].S, pairs[i].Y, 1 / sy);
        }
        return TwoLoop(g, s, y, rho, gamma);
    }

    private static double[] TwoLoop(double[] g, double[][] s, double[][] y, double[] rho, double gamma)
    {
        var n = g.Length;
        var m = s.Length;
        var q = (double[])g.Clone();
        var alpha = new double[m];
        for (var i = m - 1; i >= 0; i--)
        {
            alpha[i] = rho[i] * Dot(s[i], q);
            var yi = y[i];
            for (var j = 0; j < n; j++) q[j] -= alpha[i] * yi[j];
        }
        for (var j = 0; j < n; j++) q[j] *= gamma;
        for (var i = 0; i < m; i++)
        {
            var beta = rho[i] * Dot(y[i], q);
            var si = s[i];
            for (var j = 0; j < n; j++) q[j] += si[j] * (alpha[i] - beta);
        }
        for (var j = 0; j < n; j++) q[j] = -q[j];
        return q;
    }

    internal static double Dot(double[] a, double[] b)
    {
        var sum = 0.0;
        for (var i = 0; i < a.Length; i++) sum += a[i] * b[i];
        return sum;
    }
}
