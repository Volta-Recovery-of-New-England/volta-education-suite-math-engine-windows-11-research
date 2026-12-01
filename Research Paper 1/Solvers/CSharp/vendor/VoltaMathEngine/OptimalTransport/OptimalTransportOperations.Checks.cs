using VoltaMathEngine.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.OptimalTransport;

/// <summary>
/// The checking and certificate calls around the transport problem: whether an optimal plan is induced by a map, the dimension of the transport
/// polytope, a certificate for a given plan and potentials, the weak-duality lower bound from given potentials, the Bures part of the Gaussian
/// distance, cyclical monotonicity of a given matching, the geodesic property of displacement interpolation, a comparison of probability metrics,
/// pairwise Wasserstein matrices, and the monotone map on the line.
/// </summary>
internal static partial class OptimalTransportOperations
{
    internal const string MongeName = "monge-map";
    internal const string PolytopeName = "transport-polytope-dimension";
    internal const string CertifyName = "transport-certificate";
    internal const string LowerBoundName = "transport-lower-bound";
    internal const string BuresName = "bures-distance";
    internal const string CyclicalName = "cyclical-monotonicity";
    internal const string GeodesicName = "geodesic-check";
    internal const string CompareName = "metric-comparison";
    internal const string WassersteinMatrixName = "wasserstein-matrix";
    internal const string LineMapName = "line-monge-map";

    /// <summary>The search for a map on the tight cells stops after this many partial assignments and reports that it did not decide.</summary>
    internal const int MongeSearchNodes = 200_000;

    private static Rational Abs(Rational v) => v < Rational.Zero ? -v : v;

    // ---- mongemap ----------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Whether some optimal plan is induced by a map i ↦ σ(i). By complementary slackness every optimal plan is supported on the cells where
    /// f_i + g_j = C_ij for any one optimal pair of potentials, and any plan on those cells with the right marginals is optimal. So a map plan is
    /// optimal exactly when it uses only those cells and Σ_{σ(i) = j} a_i = b_j, which an exhaustive search over the tight cells decides.
    /// </summary>
    private static SymbolicResult MongeMap(FunctionExpression f)
    {
        var reader = new Reader();
        var a = reader.Weights(f.Arguments[0], "first weight vector");
        var b = reader.Weights(f.Arguments[1], "second weight vector");
        var cost = reader.Matrix(f.Arguments[2], "cost matrix");
        var solution = TransportProblem.Solve(a, b, cost, testUniqueness: false);
        int n = a.Length, m = b.Length;
        var tight = Enumerable.Range(0, n).Select(i => Enumerable.Range(0, m).Where(j => solution.F[i] + solution.G[j] == cost[i, j]).ToArray()).ToArray();
        var order = Enumerable.Range(0, n).Where(i => a[i] > Rational.Zero).OrderByDescending(i => a[i]).ToArray();
        var left = (Rational[])b.Clone();
        var sigma = new int[n];
        var nodes = 0;
        var capped = false;
        bool Place(int k)
        {
            if (k == order.Length) return left.All(v => v == Rational.Zero);
            if (++nodes > MongeSearchNodes) { capped = true; return false; }
            var i = order[k];
            foreach (var j in tight[i])
            {
                if (left[j] < a[i]) continue;
                left[j] -= a[i];
                sigma[i] = j;
                if (Place(k + 1)) return true;
                left[j] += a[i];
                if (capped) return false;
            }
            return false;
        }
        var found = Place(0);
        var notes = new List<string>
        {
            $"Minimum transport cost {Text(solution.Value)}, with optimal potentials f = {Text(solution.F)} and g = {Text(solution.G)}.",
            "Every optimal plan is supported on the cells where f_i + g_j = C_ij (complementary slackness), and every plan on those cells with marginals a and b is optimal.",
        };
        var exactStatus = reader.Rounded ? ApproximationStatus.Numerical : ApproximationStatus.Exact;
        if (found)
        {
            // Atoms of zero weight carry no mass; send each to a column where its reduced cost is smallest.
            for (var i = 0; i < n; i++)
                if (a[i] == Rational.Zero)
                    sigma[i] = Enumerable.Range(0, m).OrderBy(j => cost[i, j] - solution.G[j]).First();
            var plan = new Rational[n, m];
            for (var i = 0; i < n; i++) for (var j = 0; j < m; j++) plan[i, j] = Rational.Zero;
            for (var i = 0; i < n; i++) plan[i, sigma[i]] += a[i];
            var g = solution.G;
            var fShift = Enumerable.Range(0, n).Select(i => a[i] == Rational.Zero ? Enumerable.Range(0, m).Min(j => cost[i, j] - g[j]) : solution.F[i]).ToArray();
            var certified = TransportProblem.Certify(a, b, cost, plan, fShift, g, out var value);
            notes.Add($"{OptimalTransportCodes.MongeMapExists}: σ = {Text(sigma.Select(j => new Rational(j + 1, 1)))} sends each source atom wholly to one target; the plan it induces is {PlanText(plan)}.");
            notes.Add(certified && value == solution.Value
                ? $"Check: that plan has cost {Text(value)} and passes the exact optimality certificate with the same potentials."
                : $"{OptimalTransportCodes.ResidualAboveTolerance}: the plan induced by σ failed the optimality certificate.");
            if (a.Any(v => v == Rational.Zero)) notes.Add("Source atoms of weight 0 carry no mass, so their targets are arbitrary.");
            return Report(MongeName, Vector([.. sigma.Select(j => Ex.Int(j + 1))]), certified ? exactStatus : ApproximationStatus.Unverified, notes);
        }
        if (capped)
        {
            notes.Add($"{OptimalTransportCodes.IterationLimit}: the search over assignments on the tight cells stopped after {MongeSearchNodes} partial assignments without deciding.");
            return Report(MongeName, VariationsOperations.Symbol("undecided"), ApproximationStatus.ResourceLimited, notes);
        }
        notes.Add($"{OptimalTransportCodes.MongeAtomSplit}: no assignment of the source atoms to tight cells gives the column sums b, checked exhaustively, so every optimal plan splits some source atom and no optimal plan is induced by a map.");
        return Report(MongeName, VariationsOperations.Symbol("none"), exactStatus, notes);
    }

    // ---- otpolytopedim -----------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult PolytopeDimension(FunctionExpression f)
    {
        var reader = new Reader();
        var a = reader.Weights(f.Arguments[0], "first weight vector");
        var b = reader.Weights(f.Arguments[1], "second weight vector");
        TransportProblem.CheckMeasures(a, b);
        var n = a.Count(v => v > Rational.Zero);
        var m = b.Count(v => v > Rational.Zero);
        var dimension = (n - 1) * (m - 1);
        var notes = new List<string>
        {
            $"dim U(a, b) = (n′ − 1)(m′ − 1) = n′m′ − (n′ + m′ − 1) = {dimension}, with n′ = {n} and m′ = {m} the numbers of atoms of positive weight.",
            "Proof: rows and columns of weight 0 force their entries to 0. On the rest, the n′ + m′ marginal equations have rank n′ + m′ − 1 (they sum to the same total), and the product plan abᵀ/M is strictly positive, so it lies in the relative interior and the polytope has the full dimension of the affine space the equations cut out.",
        };
        if (n < a.Length || m < b.Length) notes.Add($"{a.Length - n + b.Length - m} atom(s) of weight 0 were left out of the count.");
        return Report(PolytopeName, Ex.Int(dimension), reader.Rounded ? ApproximationStatus.Numerical : ApproximationStatus.Exact, notes);
    }

    // ---- otcertify ---------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The certificate for a given plan P and potentials f, g: the primal residual (marginal errors and negative entries), the dual residual
    /// (largest f_i + g_j − C_ij), and the gap ⟨C, P⟩ − Σ f a − Σ g b. With exact data every number is exact.
    /// </summary>
    private static SymbolicResult CertifyCall(FunctionExpression f)
    {
        var reader = new Reader();
        var plan = reader.Matrix(f.Arguments[0], "plan");
        var fv = reader.Weights(f.Arguments[1], "potential f");
        var gv = reader.Weights(f.Arguments[2], "potential g");
        var a = reader.Weights(f.Arguments[3], "first weight vector");
        var b = reader.Weights(f.Arguments[4], "second weight vector");
        var cost = reader.Matrix(f.Arguments[5], "cost matrix");
        int n = a.Length, m = b.Length;
        if (plan.GetLength(0) != n || plan.GetLength(1) != m || cost.GetLength(0) != n || cost.GetLength(1) != m || fv.Length != n || gv.Length != m)
            throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"With {n} source and {m} target atoms, the plan and the cost must be {n}×{m}, f must have {n} entries and g {m}.");
        if (a.Any(v => v < Rational.Zero) || b.Any(v => v < Rational.Zero)) throw new TransportRefusal(OptimalTransportCodes.NegativeWeight, "A weight is negative.");
        var primal = Rational.Zero;
        var negative = Rational.Zero;
        var primalValue = Rational.Zero;
        var dualResidual = Rational.Zero;
        for (var i = 0; i < n; i++)
        {
            var row = Rational.Zero;
            for (var j = 0; j < m; j++)
            {
                row += plan[i, j];
                if (plan[i, j] < Rational.Zero) negative -= plan[i, j];
                primalValue += cost[i, j] * plan[i, j];
                var excess = fv[i] + gv[j] - cost[i, j];
                if (excess > dualResidual) dualResidual = excess;
            }
            primal += Abs(row - a[i]);
        }
        for (var j = 0; j < m; j++)
        {
            var column = Rational.Zero;
            for (var i = 0; i < n; i++) column += plan[i, j];
            primal += Abs(column - b[j]);
        }
        primal += negative;
        var dualValue = Rational.Zero;
        for (var i = 0; i < n; i++) dualValue += fv[i] * a[i];
        for (var j = 0; j < m; j++) dualValue += gv[j] * b[j];
        var gap = primalValue - dualValue;
        var feasible = primal == Rational.Zero;
        var dualFeasible = dualResidual == Rational.Zero;
        var notes = new List<string>
        {
            $"Primal residual Σ|P1 − a| + Σ|Pᵀ1 − b| + Σ max(0, −P_ij) = {Text(primal)}; dual residual max(0, max f_i + g_j − C_ij) = {Text(dualResidual)}; gap ⟨C, P⟩ − (Σ f_i a_i + Σ g_j b_j) = {Text(primalValue)} − {Text(dualValue)} = {Text(gap)}.",
        };
        string kind;
        if (feasible && dualFeasible && gap == Rational.Zero)
        {
            kind = "optimal";
            notes.Add(reader.Rounded
                ? $"{OptimalTransportCodes.FloatCertified}: some entries were rounded from floating point to rationals; for the rounded data P is feasible, f ⊕ g ≤ C, and the gap is 0, so P is optimal with value {Text(primalValue)}."
                : $"{OptimalTransportCodes.RationalCertified}: P is feasible, f ⊕ g ≤ C, and the gap is 0, so P is optimal with value {Text(primalValue)}, checked exactly.");
        }
        else if (feasible && dualFeasible)
        {
            kind = "bracket";
            notes.Add($"{OptimalTransportCodes.LowerBound} and {OptimalTransportCodes.UpperBound}: P is feasible and f, g are dual feasible, so {Text(dualValue)} ≤ L ≤ {Text(primalValue)}; the gap {Text(gap)} is positive, so P is not certified optimal by these potentials.");
        }
        else if (feasible)
        {
            kind = "upper-bound";
            notes.Add($"{OptimalTransportCodes.UpperBound}: P is a feasible plan, so its cost {Text(primalValue)} is an upper bound on L; f, g break f_i + g_j ≤ C_ij by up to {Text(dualResidual)}, so they give no lower bound.");
        }
        else if (dualFeasible)
        {
            kind = "lower-bound";
            notes.Add($"{OptimalTransportCodes.LowerBound}: f, g are dual feasible, so Σ f_i a_i + Σ g_j b_j = {Text(dualValue)} is a lower bound on L (weak duality); P is not a feasible plan.");
        }
        else
        {
            kind = "heuristic";
            notes.Add($"{OptimalTransportCodes.Heuristic}: P is not feasible and f, g are not dual feasible, so neither number bounds L.");
        }
        notes.Add($"Kind: {kind}. The answer is (primal residual, dual residual, gap); exact: {(!reader.Rounded ? "true" : "false, some entries were rounded from floating point")}.");
        return Report(CertifyName, Vector(Ex.Rat(primal), Ex.Rat(dualResidual), Ex.Rat(gap)), reader.Rounded ? ApproximationStatus.Numerical : ApproximationStatus.Exact, notes);
    }

    // ---- otlowerbound ------------------------------------------------------------------------------------------------------------------------------

    /// <summary>The weak-duality lower bound from a given f: g_j = min_i (C_ij − f_i) makes (f, g) dual feasible, so Σ f a + Σ g b ≤ L.</summary>
    private static SymbolicResult LowerBoundCall(FunctionExpression f)
    {
        var reader = new Reader();
        var fv = reader.Weights(f.Arguments[0], "potential f");
        var a = reader.Weights(f.Arguments[1], "first weight vector");
        var b = reader.Weights(f.Arguments[2], "second weight vector");
        var cost = reader.Matrix(f.Arguments[3], "cost matrix");
        int n = a.Length, m = b.Length;
        if (cost.GetLength(0) != n || cost.GetLength(1) != m || fv.Length != n)
            throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"With {n} source and {m} target atoms, the cost must be {n}×{m} and f must have {n} entries.");
        TransportProblem.CheckMeasures(a, b);
        var g = Enumerable.Range(0, m).Select(j => Enumerable.Range(0, n).Min(i => cost[i, j] - fv[i])).ToArray();
        var bound = Rational.Zero;
        for (var i = 0; i < n; i++) bound += fv[i] * a[i];
        for (var j = 0; j < m; j++) bound += g[j] * b[j];
        var notes = new List<string>
        {
            $"{OptimalTransportCodes.LowerBound}: with g_j = min_i (C_ij − f_i) = {Text(g)}, the pair (f, g) satisfies f_i + g_j ≤ C_ij, so Σ f_i a_i + Σ g_j b_j = {Text(bound)} ≤ L by weak duality.",
        };
        var status = reader.Rounded ? ApproximationStatus.Numerical : ApproximationStatus.Exact;
        if (n * m <= TransportProblem.MaximumCells)
        {
            var optimum = TransportProblem.Solve(a, b, cost, testUniqueness: false).Value;
            if (bound <= optimum) notes.Add($"Check: the exact optimum is L = {Text(optimum)}, so the bound holds with slack {Text(optimum - bound)}.");
            else { notes.Add($"{OptimalTransportCodes.ResidualAboveTolerance}: the bound exceeds the exact optimum {Text(optimum)}."); status = ApproximationStatus.Unverified; }
        }
        return Report(LowerBoundName, Ex.Rat(bound), status, notes);
    }

    // ---- bures -------------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult BuresCall(FunctionExpression f)
    {
        var s0 = RealMatrix(f.Arguments[0], "first covariance");
        var s1 = RealMatrix(f.Arguments[1], "second covariance");
        var zero0 = new double[s0.Rows];
        var zero1 = new double[s1.Rows];
        var result = GaussianTransport.Distance(new Gaussian(zero0, s0), new Gaussian(zero1, s1));
        var notes = new List<string>
        {
            $"B²(S₀, S₁) = tr(S₀ + S₁ − 2(S₀^½ S₁ S₀^½)^½) = {G(result.CovariancePart)}, the covariance part of W₂² between Gaussians; B = {G(Math.Sqrt(result.CovariancePart))}.",
            $"{OptimalTransportCodes.ClosedFormFloat}: matrix square roots from a symmetric eigendecomposition in floating point.",
        };
        if (result.SourceSingular) notes.Add($"{OptimalTransportCodes.MapUndefinedSingular}: S₀ is singular, so no linear map pushes N(0, S₀) to N(0, S₁) in general; the formula still holds by continuity.");
        notes.Add("The answer is (B², B).");
        return Report(BuresName, Vector(Num(result.CovariancePart), Num(Math.Sqrt(result.CovariancePart))), ApproximationStatus.Numerical, notes);
    }

    // ---- cyclicalcheck -----------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Cyclical monotonicity of the matching {(x_i, y_σ(i))} for the squared distance. The two-point test is reported with its largest violation;
    /// every longer cycle is tested too, exactly, as a negative cycle of the graph with edge weights C(x_i, y_σ(k)) − C(x_k, y_σ(k)).
    /// </summary>
    private static SymbolicResult CyclicalCall(FunctionExpression f)
    {
        var reader = new Reader();
        var x = reader.Points(f.Arguments[0], "first atoms");
        var y = reader.Points(f.Arguments[1], "second atoms");
        var raw = reader.Weights(f.Arguments[2], "matching σ");
        if (Dimension(x, "first atoms") != Dimension(y, "second atoms")) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, "The two point sets live in spaces of different dimension.");
        if (raw.Length != x.Length) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"σ needs one target index per source point: {x.Length}, not {raw.Length}.");
        var sigma = new int[raw.Length];
        for (var i = 0; i < raw.Length; i++)
        {
            if (!raw[i].Denominator.IsOne || raw[i] < Rational.One || raw[i] > new Rational(y.Length, 1))
                throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"Entry {i + 1} of σ must be a whole number from 1 to {y.Length}.");
            sigma[i] = (int)raw[i].Numerator - 1;
        }
        var n = x.Length;
        var c = CostMatrix(x, y, new Rational(2, 1), reader);
        var worst = Rational.Zero;
        (int, int)? worstPair = null;
        for (var i = 0; i < n; i++)
            for (var k = i + 1; k < n; k++)
            {
                var violation = c[i, sigma[i]] + c[k, sigma[k]] - c[i, sigma[k]] - c[k, sigma[i]];
                if (violation > worst) { worst = violation; worstPair = (i, k); }
            }
        var largest = Rational.Zero;
        foreach (var v in c) if (Abs(v) > largest) largest = Abs(v);
        var tolerance = reader.Rounded ? FromDouble(1e-9 * largest.ToDouble()) : Rational.Zero;
        // Every cycle i₁ → i₂ → … → i₁: Σ C(x_iₗ, y_σ(iₗ₊₁)) − Σ C(x_iₗ, y_σ(iₗ)) ≥ 0 means no negative cycle for these edge weights.
        var dist = new Rational[n, n];
        for (var i = 0; i < n; i++) for (var k = 0; k < n; k++) dist[i, k] = i == k ? Rational.Zero : c[i, sigma[k]] - c[k, sigma[k]];
        for (var l = 0; l < n; l++)
            for (var i = 0; i < n; i++)
                for (var k = 0; k < n; k++)
                    if (dist[i, l] + dist[l, k] < dist[i, k]) dist[i, k] = dist[i, l] + dist[l, k];
        var cycle = Rational.Zero;
        for (var i = 0; i < n; i++) if (-dist[i, i] > cycle) cycle = -dist[i, i];
        var twoOk = worst <= tolerance;
        var allOk = cycle <= tolerance;
        var ok = twoOk && allOk;
        var notes = new List<string>
        {
            $"Two-point test for the squared distance: the largest value of C(x_i, y_σ(i)) + C(x_k, y_σ(k)) − C(x_i, y_σ(k)) − C(x_k, y_σ(i)) over all pairs is {Text(worst)}"
                + (worstPair is { } p ? $", at the pair ({p.Item1 + 1}, {p.Item2 + 1})." : "; no pair violates it."),
            reader.Rounded ? $"Some costs were rounded from floating point, so the tolerance is 10⁻⁹·max|C| = {G(tolerance.ToDouble())}." : "The costs are exact rationals, so the tolerance is 0.",
            allOk
                ? "Every longer cycle passes too: the graph with edge weights C(x_i, y_σ(k)) − C(x_k, y_σ(k)) has no negative cycle (Floyd–Warshall, exact)."
                : $"A longer cycle fails: the shortest cycle has total {Text(-cycle)} < 0, so rearranging along it lowers the cost.",
            ok ? "The matching is cyclically monotone." : $"{OptimalTransportCodes.CyclicalMonotoneViolated}: the matching is not cyclically monotone, so it is not the support of an optimal plan for the squared distance.",
            "The answer is (largest two-point violation, ok).",
        };
        return Report(CyclicalName, Vector(Ex.Rat(worst), VariationsOperations.Symbol(ok ? "true" : "false")), reader.Rounded ? ApproximationStatus.Numerical : ApproximationStatus.Exact, notes);
    }

    // ---- geodesiccheck -----------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult GeodesicCall(FunctionExpression f)
        => f.Arguments[1] is FunctionExpression { Name: "vector" } ? DiscreteGeodesic(f) : GaussianGeodesic(f);

    private static List<double> Times(ExpressionNode node, Func<ExpressionNode, double> read)
    {
        var items = node is FunctionExpression { Name: "vector", Arguments: var list } ? list.ToArray() : [node];
        return items.Select(read).ToList();
    }

    /// <summary>
    /// The geodesic property of displacement interpolation: W₂²(α_s, α_t) = (t − s)²·W₂²(α₀, α₁) for every pair of the given times together with
    /// 0 and 1. The answer is the largest error, which is exact for rational data.
    /// </summary>
    private static SymbolicResult DiscreteGeodesic(FunctionExpression f)
    {
        var reader = new Reader();
        var x = reader.Points(f.Arguments[0], "first atoms");
        var a = reader.Weights(f.Arguments[1], "first weight vector");
        var y = reader.Points(f.Arguments[2], "second atoms");
        var b = reader.Weights(f.Arguments[3], "second weight vector");
        SameLength(x.Length, a.Length, "first measure");
        SameLength(y.Length, b.Length, "second measure");
        var d = Dimension(x, "first atoms");
        if (d != Dimension(y, "second atoms")) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, "The two measures live in spaces of different dimension.");
        TransportProblem.CheckMeasures(a, b);
        var given = (f.Arguments[4] is FunctionExpression { Name: "vector", Arguments: var items } ? items.ToArray() : [f.Arguments[4]]).Select(t => reader.Exact(t, "time t")).ToList();
        foreach (var t in given) if (t < Rational.Zero || t > Rational.One) throw new TransportRefusal(OptimalTransportCodes.TimeOutOfRange, $"The time t = {Text(t)} is outside [0, 1].");
        var times = given.Append(Rational.Zero).Append(Rational.One).Distinct().OrderBy(t => t).ToList();
        List<(Rational[] Source, Rational[] Target, Rational Mass)> pieces;
        Rational total;
        if (d == 1)
        {
            var coupling = LineTransport.MonotoneCoupling(new LineMeasure([.. x.Select(p => p[0])], a), new LineMeasure([.. y.Select(p => p[0])], b));
            pieces = [.. coupling.Select(c => (new[] { c.Source }, new[] { c.Target }, c.Mass))];
            total = LineTransport.Cost(coupling, 2);
        }
        else
        {
            var solution = TransportProblem.Solve(a, b, CostMatrix(x, y, new Rational(2, 1), reader), testUniqueness: false);
            pieces = [.. solution.Support.Select(c => (x[c.Row], y[c.Column], solution.Plan[c.Row, c.Column]))];
            total = solution.Value;
        }
        List<(Rational[] Point, Rational Mass)> At(Rational t)
            => MergeAtoms(pieces.Select(p => (p.Source.Zip(p.Target, (u, v) => (Rational.One - t) * u + t * v).ToArray(), p.Mass)));
        var measures = times.ToDictionary(t => t, At);
        Rational Distance2(List<(Rational[] Point, Rational Mass)> first, List<(Rational[] Point, Rational Mass)> second)
        {
            if (d == 1)
                return LineTransport.Cost(LineTransport.MonotoneCoupling(new LineMeasure([.. first.Select(p => p.Point[0])], [.. first.Select(p => p.Mass)]), new LineMeasure([.. second.Select(p => p.Point[0])], [.. second.Select(p => p.Mass)])), 2);
            if (first.Count * second.Count > TransportProblem.MaximumCells)
                throw new TransportRefusal(OptimalTransportCodes.SizeCapExceeded, $"Comparing interpolants with {first.Count} and {second.Count} atoms needs {first.Count * second.Count} plan entries; the exact solver accepts at most {TransportProblem.MaximumCells}.");
            return TransportProblem.Solve([.. first.Select(p => p.Mass)], [.. second.Select(p => p.Mass)], CostMatrix([.. first.Select(p => p.Point)], [.. second.Select(p => p.Point)], new Rational(2, 1), reader), testUniqueness: false).Value;
        }
        var worst = Rational.Zero;
        var lines = new List<string>();
        for (var i = 0; i < times.Count; i++)
            for (var j = i + 1; j < times.Count; j++)
            {
                var (s, t) = (times[i], times[j]);
                var w = Distance2(measures[s], measures[t]);
                var expected = (t - s) * (t - s) * total;
                var error = Abs(w - expected);
                if (error > worst) worst = error;
                if (lines.Count < 12) lines.Add($"({Text(s)}, {Text(t)}): {Text(w)} against {Text(expected)}");
            }
        var ok = worst == Rational.Zero;
        var notes = new List<string>
        {
            $"W₂²(α₀, α₁) = {Text(total)}. Displacement interpolation is a constant-speed geodesic: W₂²(α_s, α_t) = (t − s)²·W₂²(α₀, α₁).",
            "Pairs (s, t), with W₂²(α_s, α_t) against (t − s)²·W₂²: " + string.Join("; ", lines) + (times.Count * (times.Count - 1) / 2 > lines.Count ? "; …" : "") + ".",
            ok ? "Every pair matches exactly." : $"{OptimalTransportCodes.ResidualAboveTolerance}: the largest error is {Text(worst)}.",
            "The answer is the largest error over the pairs of times, with 0 and 1 included.",
        };
        var status = !ok ? ApproximationStatus.Unverified : reader.Rounded ? ApproximationStatus.Numerical : ApproximationStatus.Exact;
        return Report(GeodesicName, Ex.Rat(worst), status, notes);
    }

    private static SymbolicResult GaussianGeodesic(FunctionExpression f)
    {
        var source = ReadGaussian(f.Arguments[0], f.Arguments[1], "first");
        var target = ReadGaussian(f.Arguments[2], f.Arguments[3], "second");
        var given = Times(f.Arguments[4], t => Real(t, "time t"));
        foreach (var t in given) if (t < 0 || t > 1) throw new TransportRefusal(OptimalTransportCodes.TimeOutOfRange, $"The time t = {G(t)} is outside [0, 1].");
        var whole = GaussianTransport.Distance(source, target);
        if (whole.SourceSingular) throw new TransportRefusal(OptimalTransportCodes.MapUndefinedSingular, "S₀ is singular, so the optimal map that defines the geodesic is not defined.");
        var times = given.Append(0).Append(1).Distinct().OrderBy(t => t).ToList();
        var points = times.Select(t => GaussianTransport.Interpolate(source, target, whole.Map!, t)).ToList();
        var worst = 0.0;
        var lines = new List<string>();
        for (var i = 0; i < times.Count; i++)
            for (var j = i + 1; j < times.Count; j++)
            {
                var w = GaussianTransport.Distance(points[i], points[j]).Squared;
                var expected = (times[j] - times[i]) * (times[j] - times[i]) * whole.Squared;
                worst = Math.Max(worst, Math.Abs(w - expected));
                if (lines.Count < 12) lines.Add($"({G(times[i])}, {G(times[j])}): {G(w)} against {G(expected)}");
            }
        var tolerance = 1e-9 * Math.Max(1, whole.Squared);
        var ok = worst <= tolerance;
        var notes = new List<string>
        {
            $"W₂²(N₀, N₁) = {G(whole.Squared)}. The Gaussian geodesic N_t is the push-forward by (1 − t)I + tA, and W₂²(N_s, N_t) = (t − s)²·W₂²(N₀, N₁).",
            "Pairs (s, t): " + string.Join("; ", lines) + ".",
            ok ? $"The largest error {G(worst)} is within 10⁻⁹·max(1, W₂²)." : $"{OptimalTransportCodes.ResidualAboveTolerance}: the largest error {G(worst)} exceeds 10⁻⁹·max(1, W₂²).",
            $"{OptimalTransportCodes.ClosedFormFloat}: evaluated in floating point.",
        };
        return Report(GeodesicName, Num(worst), ok ? ApproximationStatus.Numerical : ApproximationStatus.Unverified, notes);
    }

    // ---- otcompare ---------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// TV, KL and W₁ for two probability measures on the merged support, with the slack in Pinsker's inequality TV ≤ √(KL/2) and in
    /// W₁ ≤ d_max·TV, where d_max is the largest distance between support points.
    /// </summary>
    private static SymbolicResult CompareCall(FunctionExpression f)
    {
        var reader = new Reader();
        var c = Common(f, 4, reader);
        CheckBalanced(c.A, c.B, probability: true);
        var points = c.Points!;
        var k = points.Length;
        var tv = TransportProblem.Sum(c.A.Zip(c.B, (u, v) => Abs(u - v))) * new Rational(1, 2);
        var infinite = Enumerable.Range(0, k).Any(i => c.A[i] > Rational.Zero && c.B[i] == Rational.Zero);
        var kl = infinite ? double.PositiveInfinity : Enumerable.Range(0, k).Where(i => c.A[i] > Rational.Zero).Sum(i => c.A[i].ToDouble() * Math.Log((c.A[i] / c.B[i]).ToDouble()));
        var line = points[0].Length == 1;
        ExpressionNode w1Node, w1Slack;
        double w1;
        var notes = new List<string?> { MergeNote(c) };
        var status = ApproximationStatus.Numerical;
        if (line)
        {
            var xs = points.Select(p => p[0]).ToArray();
            var w = LineTransport.CdfW1(new LineMeasure(xs, c.A), new LineMeasure(xs, c.B));
            var dmax = xs.Max() - xs.Min();
            var slack = dmax * tv - w;
            w1 = w.ToDouble();
            w1Node = Ex.Rat(w);
            w1Slack = Ex.Rat(slack);
            notes.Add($"W₁ = ∫ |F − G| dx = {Text(w)}, exactly; d_max = {Text(dmax)}; d_max·TV − W₁ = {Text(slack)}.");
            if (slack < Rational.Zero) { notes.Add($"{OptimalTransportCodes.ResidualAboveTolerance}: W₁ exceeds d_max·TV, which is impossible."); status = ApproximationStatus.Unverified; }
        }
        else
        {
            if (k * k > TransportProblem.MaximumCells)
                throw new TransportRefusal(OptimalTransportCodes.SizeCapExceeded, $"W₁ on a merged support of {k} points needs {k * k} plan entries; the exact solver accepts at most {TransportProblem.MaximumCells}.");
            var cost = CostMatrix(points, points, Rational.One, reader);
            var w = TransportProblem.Solve(c.A, c.B, cost, testUniqueness: false).Value;
            var dmax = 0.0;
            for (var i = 0; i < k; i++) for (var j = 0; j < k; j++) dmax = Math.Max(dmax, Distance(points[i], points[j]));
            w1 = w.ToDouble();
            var slack = dmax * tv.ToDouble() - w1;
            w1Node = Num(w1);
            w1Slack = Num(slack);
            notes.Add($"W₁ = {G(w1)} from the transport problem with Euclidean costs rounded to rationals; d_max = {G(dmax)}; d_max·TV − W₁ = {G(slack)}.");
            if (slack < -1e-9 * Math.Max(1, w1)) { notes.Add($"{OptimalTransportCodes.ResidualAboveTolerance}: W₁ exceeds d_max·TV, which is impossible."); status = ApproximationStatus.Unverified; }
        }
        var pinsker = Math.Sqrt(kl / 2) - tv.ToDouble();
        notes.Insert(0, $"TV = {Text(tv)}, KL(a‖b) = {(infinite ? "∞" : G(kl))}, W₁ = {G(w1)}, on the merged support of {k} points.");
        notes.Add(infinite
            ? $"{OptimalTransportCodes.KlSupportMismatch}: KL is infinite, so Pinsker's inequality holds with infinite slack."
            : $"Pinsker: √(KL/2) − TV = {G(pinsker)}" + (pinsker >= -1e-12 ? " ≥ 0." : $"; {OptimalTransportCodes.ResidualAboveTolerance}: negative, which Pinsker's inequality forbids."));
        if (!infinite && pinsker < -1e-12) status = ApproximationStatus.Unverified;
        notes.Add($"KL is a sum of logarithms evaluated in floating point; kldiv gives it exactly.");
        notes.Add("The answer is (TV, KL, W₁, Pinsker slack √(KL/2) − TV, slack d_max·TV − W₁).");
        return Report(CompareName, Vector(Ex.Rat(tv), Num(kl), w1Node, Num(pinsker), w1Slack), status, notes);
    }

    // ---- wassersteinmatrix -------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Pairwise W_p between discrete measures, symmetric with an exact zero diagonal, and the metric self-test: the largest value of
    /// W(α, γ) − W(α, β) − W(β, γ) over all triples.
    /// </summary>
    private static SymbolicResult WassersteinMatrixCall(FunctionExpression f)
    {
        if (f.Arguments.Length % 2 == 0) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, "After p, give each measure as a pair: atoms, then weights.");
        var reader = new Reader();
        var p = Exponent(f.Arguments[0], reader);
        if (p < Rational.One) throw new TransportRefusal(OptimalTransportCodes.PBelowOne, "W_p is a metric for p ≥ 1; for p < 1 use wasserstein, which states the cost.");
        var count = (f.Arguments.Length - 1) / 2;
        var measures = new List<(Rational[][] Points, Rational[] Weights)>();
        var merged = false;
        for (var s = 0; s < count; s++)
        {
            var x = reader.Points(f.Arguments[1 + 2 * s], $"atoms of measure {s + 1}");
            var a = reader.Weights(f.Arguments[2 + 2 * s], $"weights of measure {s + 1}");
            SameLength(x.Length, a.Length, $"measure {s + 1}");
            if (s > 0 && Dimension(x, $"atoms of measure {s + 1}") != measures[0].Points[0].Length) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"Measure {s + 1} lives in a space of different dimension.");
            if (s > 0) TransportProblem.CheckMeasures(measures[0].Weights, a);
            var atoms = MergeAtoms(x.Zip(a, (point, mass) => (point, mass)));
            merged |= atoms.Count < x.Length;
            measures.Add(([.. atoms.Select(t => t.Point)], [.. atoms.Select(t => t.Mass)]));
        }
        var d = measures[0].Points[0].Length;
        var whole = p.Denominator.IsOne && p.Numerator <= 64;
        var nodes = new ExpressionNode[count, count];
        var values = new double[count, count];
        for (var i = 0; i < count; i++)
        {
            nodes[i, i] = Ex.Int(0);
            for (var j = i + 1; j < count; j++)
            {
                Rational cost;
                if (d == 1 && whole)
                    cost = LineTransport.Cost(LineTransport.MonotoneCoupling(new LineMeasure([.. measures[i].Points.Select(q => q[0])], measures[i].Weights), new LineMeasure([.. measures[j].Points.Select(q => q[0])], measures[j].Weights)), (int)p.Numerator);
                else
                {
                    if (measures[i].Points.Length * measures[j].Points.Length > TransportProblem.MaximumCells)
                        throw new TransportRefusal(OptimalTransportCodes.SizeCapExceeded, $"Measures {i + 1} and {j + 1} need {measures[i].Points.Length * measures[j].Points.Length} plan entries; the exact solver accepts at most {TransportProblem.MaximumCells}.");
                    cost = TransportProblem.Solve(measures[i].Weights, measures[j].Weights, CostMatrix(measures[i].Points, measures[j].Points, p, reader), testUniqueness: false).Value;
                }
                var root = Root(cost, p);
                nodes[i, j] = nodes[j, i] = root;
                values[i, j] = values[j, i] = Math.Pow(cost.ToDouble(), 1 / p.ToDouble());
            }
        }
        var defect = double.NegativeInfinity;
        var largest = 0.0;
        foreach (var v in values) largest = Math.Max(largest, v);
        for (var i = 0; i < count; i++)
            for (var j = 0; j < count; j++)
                for (var l = 0; l < count; l++)
                    defect = Math.Max(defect, values[i, j] - values[i, l] - values[l, j]);
        var ok = defect <= 1e-12 * Math.Max(1, largest);
        var notes = new List<string?>
        {
            $"Pairwise W_p for p = {Text(p)}: symmetric, with an exact zero diagonal; each entry is the p-th root of an exact transport cost" + (reader.Rounded ? " (some costs were rounded from floating point)." : "."),
            merged ? "Atoms at the same point were merged within each measure first, so that W_p(α, β) = 0 only when α = β." : null,
            ok
                ? $"Metric self-test: the largest W(α, γ) − W(α, β) − W(β, γ) over all triples is {G(defect)} ≤ 0 within 10⁻¹²."
                : $"{OptimalTransportCodes.ResidualAboveTolerance}: the triangle inequality fails by {G(defect)}.",
        };
        var exactAll = !reader.Rounded && Enumerable.Range(0, count * count).All(k => Ex.TryRational(nodes[k / count, k % count], out _));
        var status = !ok ? ApproximationStatus.Unverified : reader.Rounded ? ApproximationStatus.Numerical : ApproximationStatus.Exact;
        if (!exactAll && status == ApproximationStatus.Exact) notes.Add("Entries that are not rational are written as exact radicals.");
        return Report(WassersteinMatrixName, new MatrixExpression(count, count, Enumerable.Range(0, count * count).Select(k => nodes[k / count, k % count])), status, notes);
    }

    // ---- otlinemap and the line branch of brenier --------------------------------------------------------------------------------------------------

    private static readonly HashSet<string> Discontinuous = new(StringComparer.OrdinalIgnoreCase) { "floor", "ceil", "ceiling", "round", "sign", "sgn", "heaviside", "step", "unitstep", "piecewise", "frac", "mod", "fpart", "ipart", "int", "trunc" };

    private static bool HasDiscontinuity(ExpressionNode node) => node switch
    {
        FunctionExpression fn => Discontinuous.Contains(fn.Name) || fn.Arguments.Any(HasDiscontinuity),
        BinaryExpression bin => HasDiscontinuity(bin.Left) || HasDiscontinuity(bin.Right),
        UnaryExpression un => HasDiscontinuity(un.Operand),
        _ => false,
    };

    /// <summary>
    /// T(x) = Q_β(F_α(x)), the nondecreasing map on the line, which is optimal for every convex cost when α has no atoms. F_α is given in x and
    /// Q_β in u. A CDF built from functions that can jump (floor, sign, piecewise and the like) is refused, because an atom of α makes F_α jump
    /// and then no map pushes α to β in general.
    /// </summary>
    private static (ExpressionNode Map, List<string> Notes) LineMap(FunctionExpression f)
    {
        if (f.Arguments[2] is not SymbolExpression { Name: var x } || f.Arguments[3] is not SymbolExpression { Name: var u })
            throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, "The third and fourth arguments name the variables of F_α and Q_β, for example x and u.");
        var cdf = f.Arguments[0];
        var quantile = f.Arguments[1];
        if (HasDiscontinuity(cdf))
            throw new TransportRefusal(OptimalTransportCodes.MapNeedsAtomlessSource, $"The CDF {ReadableMathFormatter.Format(cdf)} is built from a function that can jump, so the source may have atoms; a transport map exists in general only for a source without atoms. Use otline for discrete measures.");
        if (!DoubleFunction.TryCompile(cdf, x, out var fx, out var d1)) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, "The CDF cannot be evaluated: " + d1);
        if (!DoubleFunction.TryCompile(quantile, u, out var qu, out var d2)) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, "The quantile function cannot be evaluated: " + d2);
        // Samples: F must be nondecreasing with values in [0, 1], and Q nondecreasing on (0, 1).
        double last = double.NegativeInfinity;
        for (var k = -400; k <= 400; k++)
        {
            var v = fx(k / 8.0);
            if (double.IsNaN(v)) continue;
            if (v < -1e-12 || v > 1 + 1e-12) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"F_α({k / 8.0}) = {v:G6} is not in [0, 1], so F_α is not a CDF.");
            if (v < last - 1e-12) throw new TransportRefusal(OptimalTransportCodes.QuantileNotMonotone, $"F_α decreases near x = {k / 8.0}; a CDF is nondecreasing.");
            last = v;
        }
        last = double.NegativeInfinity;
        for (var k = 1; k < 400; k++)
        {
            var v = qu(k / 400.0);
            if (!double.IsFinite(v)) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"Q_β is not finite at u = {k / 400.0}.");
            if (v < last - 1e-12 * Math.Max(1, Math.Abs(v))) throw new TransportRefusal(OptimalTransportCodes.QuantileNotMonotone, $"Q_β decreases near u = {k / 400.0}; a quantile function is nondecreasing.");
            last = v;
        }
        var map = Ex.Substitute(quantile, u, cdf);
        var notes = new List<string>
        {
            $"T(x) = Q_β(F_α(x)) = {ReadableMathFormatter.Format(map)}.",
            "F_α is built from continuous functions, so α has no atoms and T pushes α forward to β: F_β(T(x)) = F_α(x). T is nondecreasing, so it is the monotone rearrangement, optimal for every convex cost |x − y|^p with p ≥ 1 whenever the cost is finite.",
            "F_α was checked to be nondecreasing with values in [0, 1] at 801 points of [−50, 50], and Q_β to be nondecreasing at 399 points of (0, 1).",
        };
        return (map, notes);
    }

    private static SymbolicResult LineMapCall(FunctionExpression f)
    {
        var (map, notes) = LineMap(f);
        return Report(LineMapName, map, ApproximationStatus.Exact, notes);
    }

    private static SymbolicResult LineBrenier(FunctionExpression f)
    {
        var (map, notes) = LineMap(f);
        notes.Insert(0, "Hypotheses of Brenier's theorem: squared Euclidean cost, finite second moments, and a source with a density. On the line the optimal map is the monotone rearrangement and needs no Monge–Ampère equation.");
        notes.Add($"{OptimalTransportCodes.BrenierMomentsUnknown}: whether α and β have finite second moments cannot be decided from F_α and Q_β given as formulas, so the theorem's conclusion (that T is the unique optimal map for the squared cost) holds only if they do.");
        notes.Add("Map kind: 1d, the derivative of the convex function ∫ T.");
        return Report(BrenierName, map, ApproximationStatus.Conditional, notes);
    }
}
