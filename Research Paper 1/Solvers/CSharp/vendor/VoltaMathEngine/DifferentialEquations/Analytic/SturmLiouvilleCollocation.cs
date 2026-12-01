using VoltaMathEngine.LinearAlgebra;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

/// <summary>The lowest eigenvalues from the independent route, each with an error estimate, or the reason the route could not produce them.</summary>
internal sealed record SturmLiouvilleSecondRouteResult(double[] Values, double[] ErrorEstimates, int Size, string? Failure);

/// <summary>An eigenvalue route independent of the Prufer shooting route, used to cross-check it.</summary>
internal interface ISturmLiouvilleSecondRoute
{
    /// <summary>The lowest <paramref name="count"/> eigenvalues in ascending order, repeated eigenvalues repeated.</summary>
    SturmLiouvilleSecondRouteResult LowestEigenvalues(SturmLiouvilleProblem problem, int count);
}

/// <summary>
/// Chebyshev collocation on Gauss-Lobatto nodes. The two boundary values are eliminated through the boundary conditions, leaving an
/// ordinary nonsymmetric eigenproblem on the interior nodes. The error estimate is the change under refinement plus a rounding allowance
/// that grows like the fourth power of the node count (the conditioning of the second-derivative matrix).
/// </summary>
internal sealed class SturmLiouvilleCollocationRoute(bool singularLeft = false, bool singularRight = false) : ISturmLiouvilleSecondRoute
{
    /// <summary>
    /// The largest node count used. Beyond this the dense nonsymmetric eigensolve loses accuracy (measured: lowest eigenvalues corrupted from
    /// about 60 nodes), so indices that need more nodes are reported as not cross-checkable rather than approximated.
    /// </summary>
    internal const int MaxNodes = 52;

    /// <summary>The node counts solved. Each solve is independent; agreement across several is what separates genuine eigenvalues from artifacts.</summary>
    private static readonly int[] Resolutions = [MaxNodes - 16, MaxNodes - 12, MaxNodes - 8, MaxNodes - 4, MaxNodes];

    public SturmLiouvilleSecondRouteResult LowestEigenvalues(SturmLiouvilleProblem problem, int count)
    {
        // The dense nonsymmetric eigensolve is erratic on this matrix class (a given node count can return corrupted low eigenvalues while its
        // neighbours are exact), and collocation adds spurious eigenvalues that move with the node count. A value is accepted only when it
        // reappears, with the same multiplicity, in at least three of the five independent resolutions.
        var runs = new List<double[]>();
        foreach (var size in Resolutions)
        {
            var solved = Solve(problem, size, out var failure, singularLeft, singularRight);
            if (solved is null) return new([], [], size, failure);
            runs.Add(solved);
        }
        var pool = new List<(double Value, int Run)>();
        for (var r = 0; r < runs.Count; r++)
            foreach (var v in runs[r]) pool.Add((v, r));
        pool.Sort((x, y) => x.Value.CompareTo(y.Value));

        var values = new List<double>();
        var errors = new List<double>();
        var index = 0;
        while (index < pool.Count && values.Count < count)
        {
            var start = pool[index].Value;
            var tolerance = 1e-4 * (1 + Math.Abs(start));
            var end = index;
            while (end + 1 < pool.Count && pool[end + 1].Value - start <= tolerance) end++;
            var members = pool.GetRange(index, end - index + 1);
            index = end + 1;
            var perRun = new int[runs.Count];
            foreach (var m in members) perRun[m.Run]++;
            var supporting = perRun.Count(c => c > 0);
            if (supporting < 3) continue;
            var multiplicity = perRun.Where(c => c > 0).GroupBy(c => c).OrderByDescending(g => g.Count()).ThenBy(g => g.Key).First().Key;
            var sorted = members.Select(m => m.Value).OrderBy(v => v).ToArray();
            var median = sorted[sorted.Length / 2];
            var spread = sorted[^1] - sorted[0];
            var error = spread + 4e-16 * Math.Pow(MaxNodes, 4) * (1 + Math.Abs(median));
            for (var k = 0; k < multiplicity && values.Count < count; k++) { values.Add(median); errors.Add(error); }
        }
        if (values.Count < count)
            return new([], [], MaxNodes, "Fewer eigenvalues than requested were reproduced across the collocation resolutions, so the index is beyond what this route can cross-check.");
        return new(values.ToArray(), errors.ToArray(), MaxNodes, null);
    }


    /// <summary>
    /// The collocation eigenvalues at one node count. At an end marked singular (p vanishes there) no boundary condition is imposed: the equation itself
    /// is collocated at the end node, which a polynomial can satisfy only through the bounded solution, so the bounded eigenvalues come out. When w also
    /// vanishes there, that row has no eigenvalue term and is a constraint.
    /// </summary>
    internal static double[]? Solve(SturmLiouvilleProblem problem, int size, out string? failure, bool singularLeft = false, bool singularRight = false)
    {
        failure = null;
        var a = problem.A;
        var b = problem.B;
        var nodes = size + 1;
        var t = new double[nodes];
        var x = new double[nodes];
        for (var j = 0; j < nodes; j++)
        {
            t[j] = -Math.Cos(Math.PI * j / size);
            x[j] = 0.5 * (a + b) + 0.5 * (b - a) * t[j];
        }
        x[0] = a;
        x[size] = b;
        var d1 = new double[nodes, nodes];
        for (var i = 0; i < nodes; i++)
        {
            var rowSum = 0.0;
            for (var j = 0; j < nodes; j++)
            {
                if (i == j) continue;
                var ci = i == 0 || i == size ? 2.0 : 1.0;
                var cj = j == 0 || j == size ? 2.0 : 1.0;
                d1[i, j] = ci / cj * ((i + j) % 2 == 0 ? 1.0 : -1.0) / (t[i] - t[j]) * 2 / (b - a);
                rowSum += d1[i, j];
            }
            d1[i, i] = -rowSum;
        }
        var d2 = new double[nodes, nodes];
        for (var i = 0; i < nodes; i++)
            for (var j = 0; j < nodes; j++)
            {
                var s = 0.0;
                for (var k = 0; k < nodes; k++) s += d1[i, k] * d1[k, j];
                d2[i, j] = s;
            }

        var pFunc = SturmLiouvilleNumerics.Evaluator(problem.P);
        var dpFunc = SturmLiouvilleNumerics.Evaluator(problem.P.Derivative());
        var qFunc = SturmLiouvilleNumerics.Evaluator(problem.Q);
        var wFunc = SturmLiouvilleNumerics.Evaluator(problem.W);

        double Lop(int i, int j) => -pFunc(x[i]) * d2[i, j] - dpFunc(x[i]) * d1[i, j] + (i == j ? qFunc(x[i]) : 0.0);

        // constraint rows c . y = 0, one per endpoint that does not carry an eigenvalue row
        var pa = pFunc(a);
        var pb = pFunc(b);
        var rows = new List<double[]>();
        var constrained = new List<int>();
        if (problem.Periodic)
        {
            var r0 = new double[nodes]; r0[0] = 1; r0[size] = -1;
            var r1 = new double[nodes];
            for (var j = 0; j < nodes; j++) r1[j] = pa * d1[0, j] - pb * d1[size, j];
            rows.Add(r0); rows.Add(r1); constrained.Add(0); constrained.Add(size);
        }
        else
        {
            foreach (var (end, singular, condition) in new[] { (0, singularLeft, problem.LeftCondition), (size, singularRight, problem.RightCondition) })
            {
                var row = new double[nodes];
                if (singular)
                {
                    if (wFunc(x[end]) != 0) continue; // an eigenvalue row, kept with the unknowns
                    for (var j = 0; j < nodes; j++) row[j] = Lop(end, j);
                }
                else
                {
                    var c1 = SturmLiouvilleNumerics.ToDouble(condition.Alpha1);
                    var c2 = SturmLiouvilleNumerics.ToDouble(condition.Alpha2);
                    var pe = end == 0 ? pa : pb;
                    row[end] += c1;
                    for (var j = 0; j < nodes; j++) row[j] += c2 * pe * d1[end, j];
                }
                rows.Add(row);
                constrained.Add(end);
            }
        }
        var unknowns = Enumerable.Range(0, nodes).Where(j => !constrained.Contains(j)).ToArray();

        // the constrained values as linear functions of the unknowns: M y_C = -R y_U
        var count = constrained.Count;
        var elimination = new double[count, unknowns.Length];
        if (count > 0)
        {
            var m = new double[count, count];
            for (var r = 0; r < count; r++)
                for (var c = 0; c < count; c++) m[r, c] = rows[r][constrained[c]];
            var det = count == 1 ? m[0, 0] : m[0, 0] * m[1, 1] - m[0, 1] * m[1, 0];
            var detScale = count == 1 ? Math.Abs(m[0, 0]) : Math.Max(Math.Abs(m[0, 0] * m[1, 1]), Math.Abs(m[0, 1] * m[1, 0]));
            var rowScale = rows.Max(r => r.Max(Math.Abs));
            if (count == 1 ? Math.Abs(det) < 1e-12 * rowScale : Math.Abs(det) < 1e-12 * Math.Max(detScale, 1e-300))
            {
                failure = "The boundary constraints are numerically singular at the collocation nodes.";
                return null;
            }
            for (var u = 0; u < unknowns.Length; u++)
            {
                var j = unknowns[u];
                if (count == 1) elimination[0, u] = -rows[0][j] / det;
                else
                {
                    var r0 = -rows[0][j];
                    var r1 = -rows[1][j];
                    elimination[0, u] = (m[1, 1] * r0 - m[0, 1] * r1) / det;
                    elimination[1, u] = (-m[1, 0] * r0 + m[0, 0] * r1) / det;
                }
            }
        }

        var interior = unknowns.Length;
        var matrix = new double[interior * interior];
        for (var r = 0; r < interior; r++)
        {
            var i = unknowns[r];
            var wi = wFunc(x[i]);
            for (var u = 0; u < interior; u++)
            {
                var value = Lop(i, unknowns[u]);
                for (var c = 0; c < count; c++) value += Lop(i, constrained[c]) * elimination[c, u];
                matrix[r * interior + u] = value / wi;
            }
        }
        // Eigenvalues are computed from the shifted inverse. The inverse maps the low, wanted eigenvalues to the dominant ones, so they are
        // resolved to near machine precision, while the huge spurious eigenvalues of the collocation matrix map near zero and are discarded.
        var minimum = double.PositiveInfinity;
        foreach (var i in unknowns) minimum = Math.Min(minimum, qFunc(x[i]) / wFunc(x[i]));
        var shift = minimum - 0.6180339887498949 * (1 + Math.Abs(minimum)) - 1;
        var shifted = new double[interior * interior];
        for (var i = 0; i < shifted.Length; i++) shifted[i] = matrix[i];
        for (var i = 0; i < interior; i++) shifted[i * interior + i] -= shift;
        var inverse = new DenseMatrix(interior, interior, shifted).Inverse();
        if (!inverse.IsOk || inverse.Value is null) { failure = inverse.Diagnostic ?? "The shifted collocation matrix is singular."; return null; }
        var eigen = DenseSpectral.Eigenvalues(inverse.Value);
        if (!eigen.IsOk || eigen.Value is null) { failure = eigen.Diagnostic ?? "The collocation eigensolve did not converge."; return null; }
        var real = new List<double>();
        foreach (var mu in eigen.Value)
        {
            if (System.Numerics.Complex.Abs(mu) < 1e-9) continue;
            var lambda = shift + 1 / mu;
            if (Math.Abs(lambda.Imaginary) <= 1e-3 * (1 + Math.Abs(lambda.Real))) real.Add(lambda.Real);
        }
        real.Sort();
        return real.ToArray();
    }
}
