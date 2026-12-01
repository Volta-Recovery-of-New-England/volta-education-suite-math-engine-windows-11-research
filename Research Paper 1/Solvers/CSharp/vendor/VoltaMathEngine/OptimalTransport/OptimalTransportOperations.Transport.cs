using VoltaMathEngine.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.OptimalTransport;

internal static partial class OptimalTransportOperations
{
    // ---- kantorovich -------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Kantorovich(FunctionExpression f)
    {
        var options = Options(f, 3, "f0", "merge");
        var reader = new Reader();
        var a = reader.Weights(f.Arguments[0], "first weight vector");
        var b = reader.Weights(f.Arguments[1], "second weight vector");
        var cost = reader.Matrix(f.Arguments[2], "cost matrix");
        string? mergeNote = null;
        if (options.Contains("merge")) (a, b, cost, mergeNote) = MergeEqualCosts(a, b, cost);
        var solution = TransportProblem.Solve(a, b, cost);
        var notes = PlanNotes(solution, cost, reader.Rounded).ToList();
        notes.Insert(0, $"Minimum transport cost ⟨C, P⟩ = {Text(solution.Value)}.");
        if (mergeNote is not null) notes.Insert(1, mergeNote);
        if (!solution.PlanUnique)
        {
            if (a.Length * b.Length <= TransportProblem.FaceRangeCells)
            {
                var ranges = TransportProblem.FaceRanges(a, b, cost, solution.F, solution.G);
                var rows = Enumerable.Range(0, a.Length).Select(i => string.Join(", ", Enumerable.Range(0, b.Length).Select(j => $"[{Text(ranges[i, j].Low)}, {Text(ranges[i, j].High)}]")));
                notes.Add($"Range of each entry over all optimal plans (the optimal face), found by exact linear programs on the cells of zero reduced cost: [{string.Join("; ", rows)}].");
            }
            else notes.Add($"The range of each entry over the optimal face is computed only for plans of at most {TransportProblem.FaceRangeCells} entries.");
        }
        if (options.Contains("f0"))
            notes.Add("Anchor f₁ = 0, as asked; it is also the default. The potentials are determined at most up to f + c, g − c, so one entry has to be fixed, and fixing f₁ changes neither the plan nor the value.");
        return Report(KantorovichName, Ex.Rat(solution.Value), reader.Rounded ? ApproximationStatus.Numerical : ApproximationStatus.Exact, notes);
    }

    /// <summary>The trailing option symbols after the first <paramref name="fixedCount"/> arguments, each of which must be one of <paramref name="allowed"/>.</summary>
    private static HashSet<string> Options(FunctionExpression f, int fixedCount, params string[] allowed)
    {
        var options = new HashSet<string>(StringComparer.Ordinal);
        foreach (var node in f.Arguments.Skip(fixedCount))
        {
            if (node is not SymbolExpression { Name: var name } || !allowed.Contains(name))
                throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"After the first {fixedCount} arguments only the options {string.Join(" and ", allowed)} are accepted.");
            options.Add(name);
        }
        return options;
    }

    /// <summary>
    /// Merges source atoms whose cost rows are identical, adding their weights, and likewise target atoms with identical cost columns. Any optimal
    /// plan of the merged problem splits back in proportion to the weights into an optimal plan of the original one with the same cost.
    /// </summary>
    private static (Rational[] A, Rational[] B, Rational[,] Cost, string? Note) MergeEqualCosts(Rational[] a, Rational[] b, Rational[,] cost)
    {
        int n = a.Length, m = b.Length;
        if (cost.GetLength(0) != n || cost.GetLength(1) != m) return (a, b, cost, null);
        var rowGroups = Enumerable.Range(0, n).GroupBy(i => string.Join(",", Enumerable.Range(0, m).Select(j => cost[i, j].ToString()))).Select(g => g.ToArray()).ToArray();
        var columnGroups = Enumerable.Range(0, m).GroupBy(j => string.Join(",", Enumerable.Range(0, n).Select(i => cost[i, j].ToString()))).Select(g => g.ToArray()).ToArray();
        if (rowGroups.Length == n && columnGroups.Length == m) return (a, b, cost, "Merge: no two source atoms and no two target atoms have identical costs, so nothing was merged.");
        var merged = new Rational[rowGroups.Length, columnGroups.Length];
        for (var r = 0; r < rowGroups.Length; r++) for (var c = 0; c < columnGroups.Length; c++) merged[r, c] = cost[rowGroups[r][0], columnGroups[c][0]];
        var newA = rowGroups.Select(g => TransportProblem.Sum(g.Select(i => a[i]))).ToArray();
        var newB = columnGroups.Select(g => TransportProblem.Sum(g.Select(j => b[j]))).ToArray();
        string Groups(int[][] groups, string what) => string.Join("; ", groups.Where(g => g.Length > 1).Select(g => $"{what} {string.Join(", ", g.Select(i => i + 1))}"));
        var parts = new[] { Groups(rowGroups, "source atoms"), Groups(columnGroups, "target atoms") }.Where(t => t.Length > 0);
        return (newA, newB, merged, $"Merge: atoms with identical costs were merged and their weights added ({string.Join("; ", parts)}), leaving a {rowGroups.Length}×{columnGroups.Length} problem. The plan and potentials below are for the merged atoms; any optimal plan splits back in proportion to the weights with the same cost.");
    }

    private static IEnumerable<string> PlanNotes(TransportSolution s, Rational[,] cost, bool rounded)
    {
        int n = s.Rows, m = s.Columns;
        yield return $"Optimal plan P = {PlanText(s.Plan)} (row i sends source atom i to the targets).";
        yield return $"Dual potentials f = {Text(s.F)} with f₁ = 0, and g = {Text(s.G)}.";
        yield return $"Support: {s.Support.Length} positive entries; a vertex of the transport polytope has at most n + m − 1 = {n + m - 1}.";
        yield return rounded
            ? $"{OptimalTransportCodes.FloatCertified}: some costs were rounded from floating point to rationals. For the rounded costs the plan and potentials pass every exact optimality check; the value is not exact for the costs as written."
            : $"{OptimalTransportCodes.RationalCertified}: P ≥ 0 has row sums a and column sums b, f_i + g_j ≤ C_ij everywhere with equality wherever P_ij > 0, and ⟨C, P⟩ = Σ f_i a_i + Σ g_j b_j. All of this was checked in exact rational arithmetic.";
        var integralCost = true;
        foreach (var c in cost) integralCost &= c.Denominator.IsOne;
        if (integralCost && s.F.All(v => v.Denominator.IsOne) && s.G.All(v => v.Denominator.IsOne))
            yield return "The costs are integers and so are the potentials, as total unimodularity of the marginal constraints guarantees for a vertex dual.";
        var split = s.SplitSources.ToList();
        if (split.Count == 0)
            yield return $"{OptimalTransportCodes.MongeMapExists}: no source atom is split, so this optimal plan is induced by a map that sends each source atom wholly to one target.";
        else
            yield return $"{OptimalTransportCodes.MongeAtomSplit}: the plan splits source atom{(split.Count > 1 ? "s" : "")} {string.Join(", ", split.Select(i => i + 1))}. "
                + (s.PlanUnique ? "This plan is the only optimal one, so no optimal plan is induced by a map." : "Another optimal plan might not split them; that was not searched for.");
        yield return s.PlanUnique
            ? "The optimal plan is unique. Exact check: no feasible plan puts mass on a zero-reduced-cost entry outside the support, and the support has no cycle."
            : $"{OptimalTransportCodes.PlanNonUnique}: another plan has the same cost. The one shown is a vertex of the optimal face.";
        if (s.DualUnique is true) yield return "The potentials are unique apart from the shift fixed by f₁ = 0.";
        else if (s.DualUnique is false) yield return $"{OptimalTransportCodes.DualNonUnique}: other potentials are also optimal. The support splits into pieces that can be shifted against each other without breaking f_i + g_j ≤ C_ij.";
    }

    // ---- krdual ------------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult KantorovichRubinstein(FunctionExpression f)
    {
        var first = f.Arguments[0];
        if (first is not (FunctionExpression { Name: "vector" } or MatrixExpression) && !IsNumber(first))
            throw new TransportRefusal(OptimalTransportCodes.ContinuousDuality, "Kantorovich–Rubinstein duality between continuous measures is a theorem this engine states but does not compute. Give discrete measures as atoms and weights.");
        var reader = new Reader();
        return f.Arguments.Length == 4 ? LineDual(f, reader) : MatrixDual(f, reader);
    }

    private static SymbolicResult LineDual(FunctionExpression f, Reader reader)
    {
        var x = reader.Points(f.Arguments[0], "first atoms");
        var a = reader.Weights(f.Arguments[1], "first weight vector");
        var y = reader.Points(f.Arguments[2], "second atoms");
        var b = reader.Weights(f.Arguments[3], "second weight vector");
        SameLength(x.Length, a.Length, "first measure");
        SameLength(y.Length, b.Length, "second measure");
        if (Dimension(x, "first atoms") != 1 || Dimension(y, "second atoms") != 1)
            throw new TransportRefusal(OptimalTransportCodes.DimensionNotOne, "The line form of krdual takes atoms on the real line; for other spaces give a distance matrix: krdual(D, a, b).");
        TransportProblem.CheckMeasures(a, b);
        var first = new LineMeasure([.. x.Select(p => p[0])], a);
        var second = new LineMeasure([.. y.Select(p => p[0])], b);
        var points = first.Points.Concat(second.Points).Distinct().OrderBy(v => v).ToArray();
        var k = points.Length;
        var mass = points.Select(p => TransportProblem.Sum(first.Points.Select((q, i) => q == p ? a[i] : Rational.Zero)) - TransportProblem.Sum(second.Points.Select((q, j) => q == p ? b[j] : Rational.Zero))).ToArray();
        if (2 * (k - 1) > LinearProgramming.MaximumConstraints)
            throw new TransportRefusal(OptimalTransportCodes.SizeCapExceeded, $"The merged support has {k} points, which needs {2 * (k - 1)} Lipschitz constraints; the exact solver accepts at most {LinearProgramming.MaximumConstraints}.");
        var constraints = new List<LpConstraint>();
        for (var i = 0; i + 1 < k; i++)
        {
            var gap = points[i + 1] - points[i];
            var up = new Rational[k]; Array.Fill(up, Rational.Zero); up[i + 1] = Rational.One; up[i] = -Rational.One;
            var down = new Rational[k]; Array.Fill(down, Rational.Zero); down[i] = Rational.One; down[i + 1] = -Rational.One;
            constraints.Add(new([.. up], LpRelation.LessOrEqual, gap));
            constraints.Add(new([.. down], LpRelation.LessOrEqual, gap));
        }
        var potential = SolveLipschitz(mass, constraints, k, out var value);
        var primal = LineTransport.CdfW1(first, second);
        var lipschitz = Rational.Zero;
        for (var i = 0; i + 1 < k; i++)
        {
            var slope = (potential[i + 1] - potential[i]) / (points[i + 1] - points[i]);
            if (slope < Rational.Zero) slope = -slope;
            if (slope > lipschitz) lipschitz = slope;
        }
        var agrees = value == primal;
        var notes = new List<string>
        {
            $"W₁ = max Σ f(x_k) m_k over 1-Lipschitz f = {Text(value)}, where m = a − b on the merged support {Text(points)}.",
            $"Optimal potential f = {Text(potential)} on those points, with f at the first point set to 0.",
            "On the line only the constraints between neighbouring points are needed: |f(x_{k+1}) − f(x_k)| ≤ x_{k+1} − x_k implies the rest.",
            $"Lipschitz constant of f on the support: {Text(lipschitz)} (at most 1).",
            agrees
                ? $"The primal value ∫ |F − G| dx = {Text(primal)} equals the dual value exactly."
                : $"{OptimalTransportCodes.ResidualAboveTolerance}: the primal value ∫ |F − G| dx = {Text(primal)} differs from the dual value.",
            reader.Rounded ? $"{OptimalTransportCodes.FloatCertified}: some inputs were rounded from floating point to rationals." : $"{OptimalTransportCodes.RationalCertified}: both values are exact rationals.",
        };
        return Report(DualName, Ex.Rat(value), !agrees || lipschitz > Rational.One ? ApproximationStatus.Unverified : reader.Rounded ? ApproximationStatus.Numerical : ApproximationStatus.Exact, notes);
    }

    private static SymbolicResult MatrixDual(FunctionExpression f, Reader reader)
    {
        var d = reader.Matrix(f.Arguments[0], "distance matrix");
        var a = reader.Weights(f.Arguments[1], "first weight vector");
        var b = reader.Weights(f.Arguments[2], "second weight vector");
        var k = d.GetLength(0);
        if (d.GetLength(1) != k || a.Length != k || b.Length != k)
            throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"The distance matrix must be square with one row per atom of the common support; it is {d.GetLength(0)}×{d.GetLength(1)} and the weights have {a.Length} and {b.Length} entries.");
        var defect = MetricDefect(d);
        if (defect is not null && NegativeCycle(d))
            throw new TransportRefusal(OptimalTransportCodes.NotAMetric, $"The distance matrix is not a metric ({defect}), and some cycle of its entries has negative total, so no potential satisfies f_k − f_l ≤ d_kl at all; use kantorovich for the transport cost.");
        TransportProblem.CheckMeasures(a, b);
        if (k * (k - 1) > LinearProgramming.MaximumConstraints)
            throw new TransportRefusal(OptimalTransportCodes.SizeCapExceeded, $"{k} atoms need {k * (k - 1)} Lipschitz constraints; the exact solver accepts at most {LinearProgramming.MaximumConstraints}.");
        var mass = a.Zip(b, (u, v) => u - v).ToArray();
        var constraints = new List<LpConstraint>();
        for (var i = 0; i < k; i++)
            for (var j = 0; j < k; j++)
            {
                if (i == j) continue;
                var row = new Rational[k]; Array.Fill(row, Rational.Zero); row[i] = Rational.One; row[j] = -Rational.One;
                constraints.Add(new([.. row], LpRelation.LessOrEqual, d[i, j]));
            }
        var potential = SolveLipschitz(mass, constraints, k, out var value);
        var lipschitz = Rational.Zero;
        for (var i = 0; i < k; i++)
            for (var j = 0; j < k; j++)
            {
                if (i == j || d[i, j] <= Rational.Zero) continue;
                var slope = (potential[i] - potential[j]) / d[i, j];
                if (slope > lipschitz) lipschitz = slope;
            }
        var notes = new List<string>
        {
            $"W₁ = max Σ f_k (a_k − b_k) subject to f_k − f_l ≤ d_kl = {Text(value)}.",
            $"Optimal potential f = {Text(potential)}, with f₁ = 0.",
            $"Lipschitz constant of f: max (f_k − f_l)/d_kl = {Text(lipschitz)} (at most 1).",
        };
        var status = reader.Rounded ? ApproximationStatus.Numerical : ApproximationStatus.Exact;
        if (defect is not null)
        {
            notes.Add($"{OptimalTransportCodes.LipschitzFormNotValid}: the matrix is not a metric ({defect}). The program above was still solved. Its constraints are the same as those of the shortest-path distance of the matrix, the largest metric below it, so its maximum is exactly W₁ for that shortest-path distance; it is not W₁ for the matrix as given, and it can be smaller than the transport cost with the matrix.");
            status = ApproximationStatus.Unverified;
        }
        if (k * k <= TransportProblem.MaximumCells)
        {
            var primal = TransportProblem.Solve(a, b, d, testUniqueness: false).Value;
            if (primal == value) notes.Add($"The transport problem with cost D has minimum {Text(primal)}, equal to the dual maximum exactly{(defect is null ? "" : " for these weights")}.");
            else if (defect is not null) notes.Add($"The transport problem with cost D has minimum {Text(primal)}, larger than the dual maximum, as can happen when D is not a metric.");
            else { notes.Add($"{OptimalTransportCodes.ResidualAboveTolerance}: the transport problem gives {Text(primal)}, which differs from the dual maximum."); status = ApproximationStatus.Unverified; }
        }
        else notes.Add($"The primal transport problem has {k * k} entries, above the exact solver's {TransportProblem.MaximumCells}, so the two values were not compared.");
        if (lipschitz > Rational.One) status = ApproximationStatus.Unverified;
        notes.Add(reader.Rounded ? $"{OptimalTransportCodes.FloatCertified}: some inputs were rounded from floating point to rationals." : defect is null ? $"{OptimalTransportCodes.RationalCertified}: the value is an exact rational." : "The value is an exact rational, but it is the value of the shortest-path distance, not of D.");
        return Report(DualName, Ex.Rat(value), status, notes);
    }

    /// <summary>Whether some cycle i → j → … → i of off-diagonal entries has negative total, by Floyd–Warshall in exact arithmetic.</summary>
    private static bool NegativeCycle(Rational[,] d)
    {
        var k = d.GetLength(0);
        var dist = new Rational[k, k];
        for (var i = 0; i < k; i++) for (var j = 0; j < k; j++) dist[i, j] = i == j ? Rational.Zero : d[i, j];
        for (var l = 0; l < k; l++)
            for (var i = 0; i < k; i++)
                for (var j = 0; j < k; j++)
                    if (dist[i, l] + dist[l, j] < dist[i, j]) dist[i, j] = dist[i, l] + dist[l, j];
        for (var i = 0; i < k; i++) if (dist[i, i] < Rational.Zero) return true;
        return false;
    }

    /// <summary>
    /// Maximizes Σ m_k h_k over h ≥ 0 with the Lipschitz constraints. Because Σ m_k = 0 the objective ignores a common shift, so h ≥ 0 loses
    /// nothing; the potential is reported as h − h₁.
    /// </summary>
    private static Rational[] SolveLipschitz(Rational[] mass, List<LpConstraint> constraints, int k, out Rational value)
    {
        if (k == 1) { value = Rational.Zero; return [Rational.Zero]; }
        var lp = LinearProgramming.Maximize(mass, constraints);
        if (lp.Status == LpStatus.ResourceLimit) throw new TransportRefusal(OptimalTransportCodes.IterationLimit, lp.Diagnostic ?? "The simplex method reached its pivot limit.");
        if (lp.Status != LpStatus.Optimal) throw new TransportRefusal(OptimalTransportCodes.LpStatus(lp.Status), $"The simplex method returned status {(int)lp.Status} ({lp.Status}): {lp.Diagnostic}");
        if (!LinearProgramming.Verify(mass, constraints, lp, maximize: true).Certified)
            throw new TransportRefusal(OptimalTransportCodes.ResidualAboveTolerance, "The Lipschitz program's solution failed its exact check.");
        value = lp.Objective;
        var shift = lp.X[0];
        return [.. lp.X.Select(v => v - shift)];
    }

    // ---- wasserstein -------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Wasserstein(FunctionExpression f)
    {
        var reader = new Reader();
        Rational[] a, b;
        Rational[,] cost;
        Rational p;
        string? defect = null;
        double? gelbrich = null;
        Rational? scale = null;
        var notes = new List<string>();
        var merge = Options(f, f.Arguments.Length == 6 ? 5 : f.Arguments.Length, "merge").Contains("merge");
        if (f.Arguments.Length == 4)
        {
            a = reader.Weights(f.Arguments[0], "first weight vector");
            b = reader.Weights(f.Arguments[1], "second weight vector");
            var d = reader.Matrix(f.Arguments[2], "distance matrix");
            p = Exponent(f.Arguments[3], reader);
            var k = d.GetLength(0);
            if (d.GetLength(1) != k || a.Length != k || b.Length != k)
                throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"The distance matrix must be square with one row per atom of the common support; it is {d.GetLength(0)}×{d.GetLength(1)} and the weights have {a.Length} and {b.Length} entries.");
            defect = MetricDefect(d);
            cost = new Rational[k, k];
            for (var i = 0; i < k; i++)
                for (var j = 0; j < k; j++)
                    cost[i, j] = Cost([d[i, j]], [Rational.Zero], p, reader);
        }
        else
        {
            var x = reader.Points(f.Arguments[0], "first atoms");
            a = reader.Weights(f.Arguments[1], "first weight vector");
            var y = reader.Points(f.Arguments[2], "second atoms");
            b = reader.Weights(f.Arguments[3], "second weight vector");
            p = Exponent(f.Arguments[4], reader);
            SameLength(x.Length, a.Length, "first measure");
            SameLength(y.Length, b.Length, "second measure");
            if (Dimension(x, "first atoms") != Dimension(y, "second atoms"))
                throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, "The two measures live in spaces of different dimension.");
            if (merge)
            {
                TransportProblem.CheckMeasures(a, b);
                var first = MergeAtoms(x.Zip(a, (point, mass) => (point, mass)));
                var second = MergeAtoms(y.Zip(b, (point, mass) => (point, mass)));
                notes.Add(first.Count < x.Length || second.Count < y.Length
                    ? $"{OptimalTransportCodes.MergeDuplicateAtoms}: atoms at the same point and atoms of weight 0 were merged or dropped within each measure first, leaving {first.Count} and {second.Count} atoms; the value is unchanged and the plan is unique more often."
                    : "Merge: no two atoms of a measure share a point and none has weight 0, so nothing was merged.");
                (x, a) = ([.. first.Select(t => t.Point)], [.. first.Select(t => t.Mass)]);
                (y, b) = ([.. second.Select(t => t.Point)], [.. second.Select(t => t.Mass)]);
            }
            scale = OverflowScale(x, y, p);
            if (scale is { } s)
            {
                x = [.. x.Select(point => point.Select(v => v / s).ToArray())];
                y = [.. y.Select(point => point.Select(v => v / s).ToArray())];
            }
            cost = CostMatrix(x, y, p, reader);
            if (p == new Rational(2, 1)) gelbrich = GelbrichBound(x, a, y, b);
        }
        var solution = TransportProblem.Solve(a, b, cost);
        var value = solution.Value;
        notes.Add($"Optimal plan P = {PlanText(solution.Plan)}.");
        notes.Add(solution.PlanUnique ? "The optimal plan is unique." : $"{OptimalTransportCodes.PlanNonUnique}: another plan has the same cost.");
        notes.Add(reader.Rounded
            ? $"{OptimalTransportCodes.FloatCertified}: the costs ‖x − y‖^p are irrational here and were rounded from floating point to rationals. The value is exact for the rounded costs."
            : $"{OptimalTransportCodes.RationalCertified}: the costs are exact rationals and the plan and potentials pass every exact optimality check.");
        var status = reader.Rounded ? ApproximationStatus.Numerical : ApproximationStatus.Exact;
        ExpressionNode distance;
        if (defect is not null)
        {
            notes.Insert(0, $"Kantorovich cost L = {Text(value)}.");
            notes.Add($"{OptimalTransportCodes.GroundCostNotMetric}: the matrix is not a metric ({defect}), so this number is a Kantorovich cost, not a Wasserstein distance, and no root is taken.");
            return Report(WassersteinName, Ex.Rat(value), status, notes);
        }
        if (p < Rational.One)
        {
            notes.Insert(0, $"W_p = {Text(value)} for p = {Text(p)}.");
            notes.Add($"{OptimalTransportCodes.PBelowOne}: for p < 1, d^p is itself a metric and the transport cost is the distance, so no root is taken.");
            return Report(WassersteinName, Vector(Ex.Rat(value), Ex.Rat(value)), status, notes);
        }
        if (scale is { } factor)
        {
            var root = factor.ToDouble() * Math.Pow(value.ToDouble(), 1 / p.ToDouble());
            notes.Insert(0, $"W_p = s·L′^(1/p) ≈ {G(root)} for p = {Text(p)}, where L′ = {Text(value)} is the transport cost after dividing every distance by s = {Text(factor)}, and W_p^p = L′·s^p.");
            notes.Add($"Rescaled: ‖x − y‖^p would overflow or underflow in floating point for p = {Text(p)}, so the costs are (‖x − y‖/s)^p with s the largest distance, each at most 1. Costs below about 10⁻³⁰⁰ of the largest round to 0.");
            notes.Add("The answer is (W_p^p, W_p).");
            return Report(WassersteinName, Vector(new BinaryExpression("*", Ex.Rat(value), new BinaryExpression("^", Ex.Rat(factor), Ex.Rat(p))), Num(root)), ApproximationStatus.Numerical, notes);
        }
        distance = Root(value, p);
        notes.Insert(0, Ex.TryRational(distance, out var exactRoot)
            ? $"W_p^p = {Text(value)} and W_p = {Text(exactRoot)} exactly, for p = {Text(p)}."
            : $"W_p^p = {Text(value)} and W_p = ({Text(value)})^(1/{Text(p)}) ≈ {G(Math.Pow(value.ToDouble(), 1 / p.ToDouble()))} for p = {Text(p)}.");
        if (gelbrich is { } bound)
        {
            var holds = value.ToDouble() >= bound - 1e-9 * Math.Max(1, bound);
            notes.Add(holds
                ? $"Lower bound (Gelbrich): the Gaussians with the same means and covariances are {G(bound)} apart in W₂², and W₂² ≥ that bound holds."
                : $"{OptimalTransportCodes.ResidualAboveTolerance}: the Gelbrich lower bound {G(bound)} exceeds W₂², which is impossible for a correct value.");
            if (!holds) status = ApproximationStatus.Unverified;
        }
        notes.Add("The answer is (W_p^p, W_p).");
        return Report(WassersteinName, Vector(Ex.Rat(value), distance), status, notes);
    }

    /// <summary>
    /// The scale s for the costs (‖x − y‖/s)^p, used only when p ≥ 1 and the costs are computed in floating point (p not a whole number up to 64,
    /// or odd in dimension above 1) and ‖x − y‖^p would overflow above 10³⁰⁰ or underflow below 10⁻³⁰⁰. s is the largest distance, rounded to a
    /// rational; null when no rescaling is needed.
    /// </summary>
    private static Rational? OverflowScale(Rational[][] x, Rational[][] y, Rational p)
    {
        if (p < Rational.One) return null;
        if (p.Denominator.IsOne && p.Numerator <= 64 && (x[0].Length == 1 || p.Numerator % 2 == 0)) return null;
        double largest = 0, smallest = double.PositiveInfinity;
        foreach (var u in x)
            foreach (var v in y)
            {
                var dist = Distance(u, v);
                if (dist <= 0) continue;
                largest = Math.Max(largest, dist);
                smallest = Math.Min(smallest, dist);
            }
        if (largest == 0) return null;
        var exponent = p.ToDouble();
        var tooLarge = exponent * Math.Log10(largest) > 300;
        var tooSmall = exponent * Math.Log10(smallest) < -300;
        return tooLarge || tooSmall ? FromDouble(largest) : null;
    }

    /// <summary>The Gelbrich bound: mass times W₂² between the Gaussians with the same means and covariances as the normalized measures.</summary>
    private static double GelbrichBound(Rational[][] x, Rational[] a, Rational[][] y, Rational[] b)
    {
        var mass = TransportProblem.Sum(a).ToDouble();
        return mass * GaussianTransport.Distance(Moments(x, a), Moments(y, b)).Squared;
    }

    private static Gaussian Moments(Rational[][] points, Rational[] weights)
    {
        var d = points[0].Length;
        var mass = TransportProblem.Sum(weights).ToDouble();
        var mean = new double[d];
        for (var i = 0; i < points.Length; i++) for (var k = 0; k < d; k++) mean[k] += weights[i].ToDouble() * points[i][k].ToDouble() / mass;
        var data = new double[d * d];
        for (var i = 0; i < points.Length; i++)
            for (var k = 0; k < d; k++)
                for (var l = 0; l < d; l++)
                    data[k * d + l] += weights[i].ToDouble() * (points[i][k].ToDouble() - mean[k]) * (points[i][l].ToDouble() - mean[l]) / mass;
        return new Gaussian(mean, new DenseMatrix(d, d, data));
    }

    // ---- otline ------------------------------------------------------------------------------------------------------------------------------------

    private static (LineMeasure First, LineMeasure Second) LinePair(FunctionExpression f, Reader reader, int offset = 0)
    {
        var x = reader.Points(f.Arguments[offset], "first atoms");
        var a = reader.Weights(f.Arguments[offset + 1], "first weight vector");
        var y = reader.Points(f.Arguments[offset + 2], "second atoms");
        var b = reader.Weights(f.Arguments[offset + 3], "second weight vector");
        SameLength(x.Length, a.Length, "first measure");
        SameLength(y.Length, b.Length, "second measure");
        if (Dimension(x, "first atoms") != 1 || Dimension(y, "second atoms") != 1)
            throw new TransportRefusal(OptimalTransportCodes.DimensionNotOne, "The quantile coupling is optimal only on the real line; for points in the plane or space use wasserstein.");
        if (a.All(v => v >= Rational.Zero) && b.All(v => v >= Rational.Zero) && TransportProblem.Sum(a) != TransportProblem.Sum(b))
            throw new TransportRefusal(OptimalTransportCodes.LineUnbalancedMass, $"The two measures have total masses {Text(TransportProblem.Sum(a))} and {Text(TransportProblem.Sum(b))}; the quantile coupling needs equal masses.");
        return (new LineMeasure([.. x.Select(p => p[0])], a), new LineMeasure([.. y.Select(p => p[0])], b));
    }

    private static SymbolicResult Line(FunctionExpression f)
    {
        var reader = new Reader();
        var (first, second) = LinePair(f, reader);
        var p = Exponent(f.Arguments[4], reader);
        if (p < Rational.One)
            throw new TransportRefusal(OptimalTransportCodes.LineCostConcave, "For p < 1 the cost |x − y|^p is concave and the monotone coupling is not optimal in general; use wasserstein, which solves the transport problem exactly.");
        var coupling = LineTransport.MonotoneCoupling(first, second);
        var whole = p.Denominator.IsOne && p.Numerator <= 64;
        var exact = whole && !reader.Rounded;
        var notes = new List<string>
        {
            "Monotone coupling (source atom → target atom: mass): " + string.Join(", ", coupling.Select(c => $"{Text(c.Source)} → {Text(c.Target)}: {Text(c.Mass)}")) + ".",
        };
        var splits = coupling.GroupBy(c => c.I).Where(g => g.Count() > 1).Select(g => g.First().Source).ToList();
        notes.Add(splits.Count == 0
            ? "No source atom is split, so the coupling is induced by the nondecreasing map that sends each source atom to its target."
            : $"{OptimalTransportCodes.MapNeedsAtomlessSource}: the coupling splits the source atom{(splits.Count > 1 ? "s" : "")} at {string.Join(", ", splits.Select(Text))}. A transport map exists in general only when the source has no atoms.");
        ExpressionNode answer;
        var status = ApproximationStatus.Exact;
        if (whole)
        {
            var value = LineTransport.Cost(coupling, (int)p.Numerator);
            answer = Vector(Ex.Rat(value), Root(value, p));
            notes.Insert(0, $"W_p^p = {Text(value)} for p = {Text(p)}, from the quantile coupling, which is optimal for every convex cost on the line.");
            // Reflection self-test: x ↦ −x is an isometry, so the reflected measures are exactly as far apart.
            var mirrored = LineTransport.Cost(LineTransport.MonotoneCoupling(new LineMeasure([.. first.Points.Select(v => -v)], first.Weights), new LineMeasure([.. second.Points.Select(v => -v)], second.Weights)), (int)p.Numerator);
            if (mirrored == value) notes.Add($"Reflection self-test: the measures reflected by x ↦ −x give W_p^p = {Text(mirrored)}, the same value exactly.");
            else { notes.Add($"{OptimalTransportCodes.ResidualAboveTolerance}: the reflected measures give W_p^p = {Text(mirrored)}, which differs."); status = ApproximationStatus.Unverified; }
            if (p == Rational.One)
            {
                var cdf = LineTransport.CdfW1(first, second);
                if (cdf == value) notes.Add($"Cross-check: ∫ |F − G| dx = {Text(cdf)}, equal to W₁ exactly.");
                else { notes.Add($"{OptimalTransportCodes.ResidualAboveTolerance}: ∫ |F − G| dx = {Text(cdf)} differs from the coupling cost."); status = ApproximationStatus.Unverified; }
            }
            if (first.Points.Length * second.Points.Length <= TransportProblem.MaximumCells)
            {
                var cost = new Rational[first.Points.Length, second.Points.Length];
                for (var i = 0; i < first.Points.Length; i++) for (var j = 0; j < second.Points.Length; j++) cost[i, j] = LineTransport.Power(first.Points[i] - second.Points[j], (int)p.Numerator);
                var lp = TransportProblem.Solve(first.Weights, second.Weights, cost, testUniqueness: false).Value;
                if (lp == value) notes.Add($"Cross-check: the exact transport linear program gives the same value {Text(lp)}.");
                else { notes.Add($"{OptimalTransportCodes.ResidualAboveTolerance}: the transport linear program gives {Text(lp)}."); status = ApproximationStatus.Unverified; }
            }
        }
        else
        {
            var value = LineTransport.Cost(coupling, p.ToDouble());
            answer = Vector(Num(value), Num(Math.Pow(value, 1 / p.ToDouble())));
            notes.Insert(0, $"W_p^p = {G(value)} for p = {G(p.ToDouble())}; the coupling is exact but |x − y|^p is evaluated in floating point.");
            status = ApproximationStatus.Numerical;
        }
        if (reader.Rounded && status == ApproximationStatus.Exact) status = ApproximationStatus.Numerical;
        notes.Add(exact ? $"{OptimalTransportCodes.RationalCertified}: the coupling and its cost are exact rationals." : "Some values were rounded from floating point.");
        notes.Add("The answer is (W_p^p, W_p).");
        return Report(LineName, answer, status, notes);
    }

    // ---- otquantile --------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Quantile(FunctionExpression f)
    {
        if (f.Arguments[2] is not SymbolExpression { Name: var variable })
            throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, "The third argument must be the variable of the quantile functions, for example u.");
        var p = Real(f.Arguments[3], "exponent p");
        if (p < 1) throw new TransportRefusal(OptimalTransportCodes.LineCostConcave, "For p < 1 the cost is concave and the quantile formula does not give the transport cost.");
        if (!DoubleFunction.TryCompile(f.Arguments[0], variable, out var q1, out var d1)) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, "The first quantile function cannot be evaluated: " + d1);
        if (!DoubleFunction.TryCompile(f.Arguments[1], variable, out var q2, out var d2)) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, "The second quantile function cannot be evaluated: " + d2);
        LineTransport.CheckTails(q1, q2, p);
        var result = LineTransport.QuantileIntegral(q1, q2, p);
        if (result.IsRefused) throw new TransportRefusal(OptimalTransportCodes.IterationLimit, "The quadrature did not finish: " + result.Message);
        var distance = Math.Pow(result.Value, 1 / p);
        // Reflection self-test: W_p(α, β) = W_p(−α, −β), and the quantile function of −α is u ↦ −Q(1 − u).
        var reflected = LineTransport.QuantileIntegral(u => -q1(1 - u), u => -q2(1 - u), p);
        var reflectionOk = !reflected.IsRefused && Math.Abs(reflected.Value - result.Value) <= 1e-8 * Math.Max(1, Math.Abs(result.Value));
        var notes = new[]
        {
            $"W_p^p = ∫₀¹ |Q₁(u) − Q₂(u)|^p du ≈ {G(result.Value)} and W_p ≈ {G(distance)} for p = {G(p)}.",
            $"{OptimalTransportCodes.QuadratureEstimate}: the integral was evaluated by adaptive Gauss–Kronrod quadrature, which does not sample the endpoints. The error estimate {G(result.ErrorEstimate)} is not a bound.",
            "The quantile functions were checked to be nondecreasing at 399 points of (0, 1), and u·|Q₁(u) − Q₂(u)|^p was checked to shrink toward both ends, as it must when the p-th moment is finite.",
            reflectionOk
                ? $"Reflection self-test: the reflected measures −α and −β, with quantile functions −Q(1 − u), give W_p^p ≈ {G(reflected.Value)}, the same value within 10⁻⁸."
                : $"{OptimalTransportCodes.ResidualAboveTolerance}: the reflected measures give W_p^p ≈ {(reflected.IsRefused ? "no value" : G(reflected.Value))}, which differs from {G(result.Value)}.",
            "The answer is (W_p^p, W_p).",
        };
        return Report(QuantileName, Vector(Num(result.Value), Num(distance)), reflectionOk ? ApproximationStatus.Estimate : ApproximationStatus.Unverified, notes);
    }
}
