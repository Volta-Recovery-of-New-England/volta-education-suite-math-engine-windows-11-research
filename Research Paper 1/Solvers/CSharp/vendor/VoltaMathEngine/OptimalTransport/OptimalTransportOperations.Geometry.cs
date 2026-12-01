using VoltaMathEngine.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.OptimalTransport;

internal static partial class OptimalTransportOperations
{
    // ---- gaussot -----------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult GaussianDistanceCall(FunctionExpression f)
    {
        if (f.Arguments[1] is FunctionExpression { Name: "vector" })
        {
            var reader = new Reader();
            var x = reader.Points(f.Arguments[0], "first atoms");
            var a = reader.Weights(f.Arguments[1], "first weight vector");
            var y = reader.Points(f.Arguments[2], "second atoms");
            var b = reader.Weights(f.Arguments[3], "second weight vector");
            SameLength(x.Length, a.Length, "first measure");
            SameLength(y.Length, b.Length, "second measure");
            TransportProblem.CheckMeasures(a, b);
            var bound = GelbrichBound(x, a, y, b);
            throw new TransportRefusal(OptimalTransportCodes.NonGaussian, $"The closed form holds only for Gaussian measures, and these are discrete. The Gaussians with the same means and covariances give the lower bound W₂² ≥ {G(bound)} (Gelbrich); wasserstein(x, a, y, b, 2) gives the exact value.");
        }
        var source = ReadGaussian(f.Arguments[0], f.Arguments[1], "first");
        var target = ReadGaussian(f.Arguments[2], f.Arguments[3], "second");
        var result = GaussianTransport.Distance(source, target);
        var distance = Math.Sqrt(result.Squared);
        var notes = new List<string>
        {
            $"W₂² = ‖m₀ − m₁‖² + tr(S₀ + S₁ − 2(S₀^½ S₁ S₀^½)^½) = {G(result.MeanPart)} + {G(result.CovariancePart)} = {G(result.Squared)}, so W₂ = {G(distance)}.",
            $"{OptimalTransportCodes.ClosedFormFloat}: the Bures–Wasserstein formula, with matrix square roots from a symmetric eigendecomposition in floating point.",
        };
        var status = ApproximationStatus.Numerical;
        if (result.SourceSingular)
            notes.Add($"{OptimalTransportCodes.MapUndefinedSingular}: S₀ is singular, so the source has no density and no linear map pushes it forward to the target in general. The distance still holds: the formula extends to positive semidefinite covariances by continuity.");
        else
        {
            var map = result.Map!;
            notes.Add($"Optimal map T(x) = m₁ + A(x − m₀) with A = S₀^−½ (S₀^½ S₁ S₀^½)^½ S₀^−½ = {MatrixText(map)}.");
            var ok = GaussianTransport.MapChecksPass(result.SymmetryResidual, result.PushForwardResidual, result.MapCostResidual);
            notes.Add(ok
                ? $"Map checks: A is symmetric (relative residual {G(result.SymmetryResidual)}), A S₀ A = S₁ (relative residual {G(result.PushForwardResidual)}) and the cost of the map equals W₂² (relative difference {G(result.MapCostResidual)}), all within 10⁻⁹."
                : $"{OptimalTransportCodes.MapCheckFailed}: symmetry residual {G(result.SymmetryResidual)}, ‖A S₀ A − S₁‖ relative residual {G(result.PushForwardResidual)}, map cost difference {G(result.MapCostResidual)}; at least one exceeds 10⁻⁹.");
            if (!ok) status = ApproximationStatus.Unverified;
        }
        notes.Add("The answer is (W₂², W₂).");
        return Report(GaussianName, Vector(Num(result.Squared), Num(distance)), status, notes);
    }

    // ---- brenier -----------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Brenier(FunctionExpression f)
    {
        var first = f.Arguments[0];
        if (f.Arguments.Length == 4 && first is not (FunctionExpression { Name: "vector" } or MatrixExpression) && !IsNumber(first)
            && f.Arguments[2] is SymbolExpression && f.Arguments[3] is SymbolExpression && f.Arguments[1] is not (FunctionExpression { Name: "vector" } or MatrixExpression))
            return LineBrenier(f);
        if (first is not (FunctionExpression { Name: "vector" } or MatrixExpression) && !IsNumber(first))
            throw new TransportRefusal(OptimalTransportCodes.MongeAmpereMissing, "Brenier's map between two densities is the gradient of a convex solution of a Monge–Ampère equation, and this engine has no solver for that equation. Give discrete measures or Gaussians.");
        return f.Arguments[1] is FunctionExpression { Name: "vector" } ? DiscreteBrenier(f) : GaussianBrenier(f);
    }

    private static SymbolicResult DiscreteBrenier(FunctionExpression f)
    {
        var reader = new Reader();
        var x = reader.Points(f.Arguments[0], "first atoms");
        var a = reader.Weights(f.Arguments[1], "first weight vector");
        var y = reader.Points(f.Arguments[2], "second atoms");
        var b = reader.Weights(f.Arguments[3], "second weight vector");
        SameLength(x.Length, a.Length, "first measure");
        SameLength(y.Length, b.Length, "second measure");
        if (Dimension(x, "first atoms") != Dimension(y, "second atoms"))
            throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, "The two measures live in spaces of different dimension.");
        var notes = new List<string>
        {
            "Hypotheses of Brenier's theorem: squared Euclidean cost, finite second moments, and a source that is absolutely continuous (has a density).",
            $"{OptimalTransportCodes.BrenierAtomicSource}: the source is a sum of atoms, so it has no density and the theorem does not apply. Finite second moments hold, since the measures are discrete.",
        };
        if (f.Arguments.Length == 5 && reader.Exact(f.Arguments[4], "exponent p") is var p && p != new Rational(2, 1))
        {
            notes.Add($"{OptimalTransportCodes.BrenierNonQuadratic}: the cost |x − y|^{Text(p)} is not the squared Euclidean cost that Brenier's theorem is about.");
            return Report(BrenierName, VariationsOperations.Symbol("not_applicable"), ApproximationStatus.Exact, notes);
        }
        var cost = CostMatrix(x, y, new Rational(2, 1), reader);
        var solution = TransportProblem.Solve(a, b, cost);
        var violations = TwoPointViolations(cost, solution.Support);
        var split = solution.SplitSources.Any();
        var uniform = a.Length == b.Length && a.All(w => w == a[0]) && b.All(w => w == a[0]);
        var permutation = uniform && !split;
        string kind = permutation ? "permutation" : split ? "none: the optimal plan splits a source atom" : "map: each source atom goes wholly to one target";
        notes.Add($"Evidence: the exact optimal plan for the squared cost is {PlanText(solution.Plan)}, with cost {Text(solution.Value)}.");
        if (uniform) notes.Add("The weights are uniform with n = m, so by Birkhoff's theorem some optimal plan is a permutation; the plan found " + (permutation ? "is one." : "is not, but another optimal plan is."));
        notes.Add($"Map kind: {kind}.");
        notes.Add(violations.Count == 0
            ? $"Two-point cyclical monotonicity holds on the support: c(xᵢ, yⱼ) + c(xₖ, yₗ) ≤ c(xᵢ, yₗ) + c(xₖ, yⱼ) for all {solution.Support.Length * solution.Support.Length} pairs, checked exactly."
            : $"{OptimalTransportCodes.CyclicalMonotoneViolated}: the pairs {string.Join("; ", violations.Take(5))} fail the two-point test.");
        var status = violations.Count > 0 ? ApproximationStatus.Unverified : reader.Rounded ? ApproximationStatus.Numerical : ApproximationStatus.Exact;
        return Report(BrenierName, VariationsOperations.Symbol("not_applicable"), status, notes);
    }

    /// <summary>The pairs of support cells (i, j), (k, l) with c(xᵢ, yⱼ) + c(xₖ, yₗ) > c(xᵢ, yₗ) + c(xₖ, yⱼ), as 1-based text, checked exactly.</summary>
    internal static List<string> TwoPointViolations(Rational[,] cost, IReadOnlyList<(int Row, int Column)> support)
    {
        var violations = new List<string>();
        foreach (var (i, j) in support)
            foreach (var (k, l) in support)
                if (cost[i, j] + cost[k, l] > cost[i, l] + cost[k, j]) violations.Add($"({i + 1}, {j + 1}) with ({k + 1}, {l + 1})");
        return violations;
    }

    private static SymbolicResult GaussianBrenier(FunctionExpression f)
    {
        if (f.Arguments.Length == 5) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, "The Gaussian form of brenier takes four arguments: m0, S0, m1, S1.");
        var source = ReadGaussian(f.Arguments[0], f.Arguments[1], "first");
        var target = ReadGaussian(f.Arguments[2], f.Arguments[3], "second");
        var result = GaussianTransport.Distance(source, target);
        var notes = new List<string> { "Hypotheses of Brenier's theorem: squared Euclidean cost, finite second moments (true for Gaussians), and a source with a density." };
        if (result.SourceSingular)
        {
            notes.Add($"{OptimalTransportCodes.BrenierSingularSource}: S₀ is singular, so the source Gaussian lives on a lower-dimensional subspace and has no density. The theorem does not apply.");
            return Report(BrenierName, VariationsOperations.Symbol("not_applicable"), ApproximationStatus.Numerical, notes);
        }
        var positive = result.SmallestMapEigenvalue > 0 && result.SymmetryResidual <= GaussianTransport.MapTolerance;
        notes.Add("S₀ is nonsingular, so the source has a density and the theorem applies: the optimal map is unique and is the gradient of a convex function.");
        notes.Add($"Map kind: linear, T(x) = m₁ + A(x − m₀) with A = {MatrixText(result.Map!)}, the gradient of the convex quadratic ½(x − m₀)ᵀA(x − m₀) + m₁ᵀx.");
        notes.Add(positive
            ? $"Evidence: A is symmetric and its smallest eigenvalue is {G(result.SmallestMapEigenvalue)} > 0, so A ≻ 0 and T is the gradient of a strictly convex function; A S₀ A = S₁ to relative residual {G(result.PushForwardResidual)}."
            : $"{OptimalTransportCodes.MapCheckFailed}: A is not symmetric positive definite (smallest eigenvalue {G(result.SmallestMapEigenvalue)}).");
        return Report(BrenierName, VariationsOperations.Symbol("applicable"), positive ? ApproximationStatus.Numerical : ApproximationStatus.Unverified, notes);
    }

    // ---- mccann ------------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult McCann(FunctionExpression f)
    {
        var reader = new Reader();
        if (f.Arguments.Length == 6 && reader.Exact(f.Arguments[5], "exponent p") != new Rational(2, 1))
            throw new TransportRefusal(OptimalTransportCodes.GeodesicCostNotQuadratic, "Displacement interpolation is computed here for the squared Euclidean cost only.");
        var x = reader.Points(f.Arguments[0], "first atoms");
        var a = reader.Weights(f.Arguments[1], "first weight vector");
        var y = reader.Points(f.Arguments[2], "second atoms");
        var b = reader.Weights(f.Arguments[3], "second weight vector");
        var t = reader.Exact(f.Arguments[4], "time t");
        if (t < Rational.Zero || t > Rational.One) throw new TransportRefusal(OptimalTransportCodes.TimeOutOfRange, $"The time t = {Text(t)} is outside [0, 1].");
        SameLength(x.Length, a.Length, "first measure");
        SameLength(y.Length, b.Length, "second measure");
        var d = Dimension(x, "first atoms");
        if (d != Dimension(y, "second atoms")) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, "The two measures live in spaces of different dimension.");
        TransportProblem.CheckMeasures(a, b);
        var notes = new List<string>();
        List<(Rational[] Point, Rational Mass)> atoms;
        Rational total;
        var status = reader.Rounded ? ApproximationStatus.Numerical : ApproximationStatus.Exact;
        var s = Rational.One - t;
        if (d == 1)
        {
            var first = new LineMeasure([.. x.Select(p => p[0])], a);
            var second = new LineMeasure([.. y.Select(p => p[0])], b);
            var coupling = LineTransport.MonotoneCoupling(first, second);
            total = LineTransport.Cost(coupling, 2);
            atoms = MergeAtoms(coupling.Select(c => (new[] { s * c.Source + t * c.Target }, c.Mass)));
            notes.Add("On the line the monotone coupling is the unique optimal plan for the squared cost, so the interpolation is unique.");
            var middle = new LineMeasure([.. atoms.Select(p => p.Point[0])], [.. atoms.Select(p => p.Mass)]);
            var w0 = LineTransport.Cost(LineTransport.MonotoneCoupling(first, middle), 2);
            var w1 = LineTransport.Cost(LineTransport.MonotoneCoupling(middle, second), 2);
            status = GeodesicCheck(notes, total, t, w0, w1, status);
        }
        else
        {
            var cost = CostMatrix(x, y, new Rational(2, 1), reader);
            var solution = TransportProblem.Solve(a, b, cost);
            total = solution.Value;
            atoms = MergeAtoms(solution.Support.Select(c => (x[c.Row].Zip(y[c.Column], (u, v) => s * u + t * v).ToArray(), solution.Plan[c.Row, c.Column])));
            notes.Add(solution.PlanUnique
                ? "The optimal plan for the squared cost is unique, checked exactly, so this is the only displacement interpolation."
                : $"{OptimalTransportCodes.GeodesicNonUnique}: the optimal plan is not unique, so this is one of several displacement interpolations.");
            var ma = atoms.Select(p => p.Point).ToArray();
            var mw = atoms.Select(p => p.Mass).ToArray();
            if (x.Length * ma.Length <= TransportProblem.MaximumCells && ma.Length * y.Length <= TransportProblem.MaximumCells)
            {
                var w0 = TransportProblem.Solve(a, mw, CostMatrix(x, ma, new Rational(2, 1), reader), testUniqueness: false).Value;
                var w1 = TransportProblem.Solve(mw, b, CostMatrix(ma, y, new Rational(2, 1), reader), testUniqueness: false).Value;
                status = GeodesicCheck(notes, total, t, w0, w1, status);
            }
            else notes.Add("The geodesic check was skipped: its transport problems exceed the exact solver's size.");
        }
        notes.Insert(0, $"The interpolation at t = {Text(t)} moves each unit of mass in the optimal plan a fraction t of the way, to (1 − t)x + ty. W₂² between the end measures is {Text(total)}.");
        notes.Add("Each row of the answer is an atom's coordinates followed by its mass.");
        return Report(InterpolationName, MeasureNode(atoms), status, notes);
    }

    private static ApproximationStatus GeodesicCheck(List<string> notes, Rational total, Rational t, Rational w0, Rational w1, ApproximationStatus status)
    {
        var s = Rational.One - t;
        var ok = w0 == t * t * total && w1 == s * s * total;
        notes.Add(ok
            ? $"Geodesic check, exact: W₂²(α₀, α_t) = {Text(w0)} = t²·W₂² and W₂²(α_t, α₁) = {Text(w1)} = (1 − t)²·W₂²."
            : $"{OptimalTransportCodes.ResidualAboveTolerance}: W₂²(α₀, α_t) = {Text(w0)} and W₂²(α_t, α₁) = {Text(w1)}, which do not equal t²·W₂² = {Text(t * t * total)} and (1 − t)²·W₂² = {Text(s * s * total)}.");
        return ok ? status : ApproximationStatus.Unverified;
    }

    // ---- gaussinterp -------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult GaussianInterpolation(FunctionExpression f)
    {
        var source = ReadGaussian(f.Arguments[0], f.Arguments[1], "first");
        var target = ReadGaussian(f.Arguments[2], f.Arguments[3], "second");
        var t = Real(f.Arguments[4], "time t");
        if (t < 0 || t > 1) throw new TransportRefusal(OptimalTransportCodes.TimeOutOfRange, $"The time t = {G(t)} is outside [0, 1].");
        var whole = GaussianTransport.Distance(source, target);
        if (whole.SourceSingular)
            throw new TransportRefusal(OptimalTransportCodes.MapUndefinedSingular, "S₀ is singular, so the optimal map that defines the interpolation is not defined.");
        var point = GaussianTransport.Interpolate(source, target, whole.Map!, t);
        var w = Math.Sqrt(whole.Squared);
        var w0 = Math.Sqrt(GaussianTransport.Distance(source, point).Squared);
        var w1 = Math.Sqrt(GaussianTransport.Distance(point, target).Squared);
        var tolerance = 1e-9 * Math.Max(1, w);
        var ok = Math.Abs(w0 - t * w) <= tolerance && Math.Abs(w1 - (1 - t) * w) <= tolerance;
        var notes = new List<string>
        {
            $"N((1 − t)m₀ + t m₁, ((1 − t)I + tA) S₀ ((1 − t)I + tA)) at t = {G(t)}, with A the optimal map.",
            $"Mean {(point.Dimension == 1 ? G(point.Mean[0]) : "(" + string.Join(", ", point.Mean.Select(G)) + ")")}, covariance {MatrixText(point.Covariance)}.",
            ok
                ? $"Geodesic check: W₂(N₀, N_t) = {G(w0)} = t·W₂ and W₂(N_t, N₁) = {G(w1)} = (1 − t)·W₂, within 10⁻⁹, where W₂ = {G(w)}."
                : $"{OptimalTransportCodes.ResidualAboveTolerance}: W₂(N₀, N_t) = {G(w0)} and W₂(N_t, N₁) = {G(w1)} do not equal t·W₂ = {G(t * w)} and (1 − t)·W₂ = {G((1 - t) * w)}.",
            $"{OptimalTransportCodes.ClosedFormFloat}: evaluated in floating point.",
        };
        return Report(GaussianInterpolationName, GaussianNode(point), ok ? ApproximationStatus.Numerical : ApproximationStatus.Unverified, notes);
    }

    // ---- barycenters -------------------------------------------------------------------------------------------------------------------------------

    private static Rational[] BarycenterWeights(ExpressionNode node, int count, Reader reader)
    {
        var lambda = reader.Weights(node, "barycenter weights");
        if (lambda.Length != count) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"There are {lambda.Length} barycenter weights for {count} measures.");
        if (lambda.Any(l => l < Rational.Zero)) throw new TransportRefusal(OptimalTransportCodes.NegativeWeight, "A barycenter weight is negative.");
        if (TransportProblem.Sum(lambda) != Rational.One) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"The barycenter weights sum to {Text(TransportProblem.Sum(lambda))}, not 1.");
        return lambda;
    }

    private static SymbolicResult LineBarycenter(FunctionExpression f)
    {
        if (f.Arguments.Length % 2 == 0) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, "After the weights, give each measure as a pair: atoms, then weights.");
        var reader = new Reader();
        var count = (f.Arguments.Length - 1) / 2;
        var lambda = BarycenterWeights(f.Arguments[0], count, reader);
        var measures = new List<LineMeasure>();
        for (var s = 0; s < count; s++)
        {
            var x = reader.Points(f.Arguments[1 + 2 * s], $"atoms of measure {s + 1}");
            var a = reader.Weights(f.Arguments[2 + 2 * s], $"weights of measure {s + 1}");
            SameLength(x.Length, a.Length, $"measure {s + 1}");
            if (Dimension(x, $"atoms of measure {s + 1}") != 1) throw new TransportRefusal(OptimalTransportCodes.FreeSupport, "Quantile averaging gives the barycenter only on the real line. In higher dimension the barycenter with free support is a nonconvex problem that is not solved here; use barygrid for a fixed support, or barygauss for Gaussians.");
            measures.Add(new LineMeasure([.. x.Select(p => p[0])], a).Normalized(out _));
        }
        foreach (var m in measures.Skip(1)) TransportProblem.CheckMeasures(measures[0].Weights, m.Weights);
        var (atoms, objective) = QuantileBarycenter(lambda, measures);
        var merged = MergeAtoms(atoms.Select(p => (new[] { p.Point }, p.Mass)));
        var bary = new LineMeasure([.. merged.Select(p => p.Point[0])], [.. merged.Select(p => p.Mass)]);
        var check = TransportProblem.Sum(measures.Select((m, s) => lambda[s] * LineTransport.Cost(LineTransport.MonotoneCoupling(bary, m), 2)));
        var notes = new List<string>
        {
            "On the line the Wasserstein-2 barycenter has quantile function Σ λₛ Qₛ, so it is found exactly by averaging quantiles on the merged cumulative-weight breakpoints.",
            $"Objective Σ λₛ W₂²(ν, μₛ) = {Text(objective)}.",
            check == objective
                ? $"Cross-check: the monotone couplings from the barycenter to each measure give the same objective {Text(check)} exactly."
                : $"{OptimalTransportCodes.ResidualAboveTolerance}: the couplings give {Text(check)}.",
            "The barycenter is unique: W₂² is strictly convex in the quantile function.",
            "Each row of the answer is an atom followed by its mass.",
        };
        var status = check != objective ? ApproximationStatus.Unverified : reader.Rounded ? ApproximationStatus.Numerical : ApproximationStatus.Exact;
        return Report(LineBarycenterName, MeasureNode(merged), status, notes);
    }

    internal static (List<(Rational Point, Rational Mass)> Atoms, Rational Objective) QuantileBarycenter(IReadOnlyList<Rational> lambda, IReadOnlyList<LineMeasure> measures)
    {
        var cumulative = measures.Select(m =>
        {
            var c = new Rational[m.Weights.Length];
            var run = Rational.Zero;
            for (var i = 0; i < c.Length; i++) { run += m.Weights[i]; c[i] = run; }
            return c;
        }).ToList();
        var breaks = cumulative.SelectMany(c => c).Append(Rational.Zero).Distinct().OrderBy(v => v).ToArray();
        var atoms = new List<(Rational, Rational)>();
        var objective = Rational.Zero;
        for (var k = 0; k + 1 < breaks.Length; k++)
        {
            var hi = breaks[k + 1];
            var mass = hi - breaks[k];
            var quantiles = measures.Select((m, s) => m.Points[Array.FindIndex(cumulative[s], c => c >= hi)]).ToArray();
            var point = Rational.Zero;
            for (var s = 0; s < measures.Count; s++) point += lambda[s] * quantiles[s];
            for (var s = 0; s < measures.Count; s++) objective += mass * lambda[s] * (point - quantiles[s]) * (point - quantiles[s]);
            atoms.Add((point, mass));
        }
        return (atoms, objective);
    }

    private static SymbolicResult GaussianBarycenterCall(FunctionExpression f)
    {
        if (f.Arguments.Length % 2 == 0) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, "After the weights, give each Gaussian as a pair: mean, then covariance.");
        var count = (f.Arguments.Length - 1) / 2;
        var lambda = Reals(f.Arguments[0], "barycenter weights");
        if (lambda.Length != count) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"There are {lambda.Length} barycenter weights for {count} Gaussians.");
        if (lambda.Any(l => l < 0)) throw new TransportRefusal(OptimalTransportCodes.NegativeWeight, "A barycenter weight is negative.");
        if (Math.Abs(lambda.Sum() - 1) > 1e-12) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"The barycenter weights sum to {G(lambda.Sum())}, not 1.");
        var inputs = Enumerable.Range(0, count).Select(s => ReadGaussian(f.Arguments[1 + 2 * s], f.Arguments[2 + 2 * s], $"Gaussian {s + 1}")).ToList();
        var result = GaussianTransport.Barycenter(lambda, inputs);
        var tolerance = 1e-10 * Math.Max(1, result.Objective);
        var optimal = result.WorstPerturbation >= -tolerance;
        var notes = new List<string>
        {
            $"Mean Σ λₛ mₛ = {(result.Value.Dimension == 1 ? G(result.Value.Mean[0]) : "(" + string.Join(", ", result.Value.Mean.Select(G)) + ")")}; covariance Σ = {MatrixText(result.Value.Covariance)}, the fixed point of Ψ(Σ) = Σ λₛ (Σ^½ Σₛ Σ^½)^½.",
            result.Converged
                ? $"The iteration Σ ← Σ^−½ Ψ(Σ)² Σ^−½ from Σ λₛ Σₛ converged in {result.Iterations} steps: ‖Ψ(Σ) − Σ‖_F = {G(result.Residual)}."
                : $"{OptimalTransportCodes.BarycenterNotConverged}: after {result.Iterations} steps ‖Ψ(Σ) − Σ‖_F = {G(result.Residual)}, above 10⁻¹²·max(1, ‖Σ‖_F).",
            $"Objective Σ λₛ W₂²(ν, μₛ) = {G(result.Objective)}.",
            optimal
                ? $"Local optimality: no symmetric perturbation of size 10⁻⁴·max(1, ‖Σ‖_F) in any coordinate direction lowered the objective (smallest change {G(result.WorstPerturbation)})."
                : $"{OptimalTransportCodes.BarycenterNotOptimal}: a perturbation lowered the objective by {G(-result.WorstPerturbation)}.",
            result.AllSingular
                ? $"{OptimalTransportCodes.BarycenterUniquenessNotClaimed}: every input covariance is singular, and uniqueness is proved only when at least one is nonsingular."
                : "At least one input covariance is nonsingular, so the barycenter is unique.",
            $"{OptimalTransportCodes.ClosedFormFloat}: computed in floating point.",
        };
        var status = !result.Converged ? ApproximationStatus.ResourceLimited : optimal ? ApproximationStatus.Numerical : ApproximationStatus.Unverified;
        return Report(GaussianBarycenterName, GaussianNode(result.Value), status, notes);
    }

    private static SymbolicResult GridBarycenter(FunctionExpression f)
    {
        if (f.Arguments.Length % 2 == 0) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, "After the grid, p and the weights, give each measure as a pair: atoms, then weights.");
        var reader = new Reader();
        if (f.Arguments[0] is SymbolExpression { Name: "free" })
            throw new TransportRefusal(OptimalTransportCodes.FreeSupport, "A barycenter whose support points are also unknowns is a nonconvex problem that is not solved here. Give a grid of candidate points; the barycenter restricted to it is then an exact linear program and an upper bound for the free-support one.");
        var grid = reader.Points(f.Arguments[0], "grid");
        var p = Exponent(f.Arguments[1], reader);
        if (p < Rational.One) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, "The exponent p must be at least 1.");
        var count = (f.Arguments.Length - 3) / 2;
        var lambda = BarycenterWeights(f.Arguments[2], count, reader);
        var d = Dimension(grid, "grid");
        var points = new List<Rational[][]>();
        var weights = new List<Rational[]>();
        for (var s = 0; s < count; s++)
        {
            var x = reader.Points(f.Arguments[3 + 2 * s], $"atoms of measure {s + 1}");
            var a = reader.Weights(f.Arguments[4 + 2 * s], $"weights of measure {s + 1}");
            SameLength(x.Length, a.Length, $"measure {s + 1}");
            if (Dimension(x, $"atoms of measure {s + 1}") != d) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"Measure {s + 1} and the grid have different dimensions.");
            if (s > 0) TransportProblem.CheckMeasures(weights[0], a);
            points.Add(x);
            weights.Add(a);
        }
        TransportProblem.CheckMeasures(weights[0], weights[0]);
        var gsize = grid.Length;
        var offsets = new int[count + 1];
        for (var s = 0; s < count; s++) offsets[s + 1] = offsets[s] + gsize * weights[s].Length;
        var variables = offsets[count];
        var rows = weights.Sum(w => w.Length) + (count - 1) * gsize;
        if (variables > LinearProgramming.MaximumVariables || rows + 1 > LinearProgramming.MaximumConstraints)
            throw new TransportRefusal(OptimalTransportCodes.SizeCapExceeded, $"The linear program has {variables} variables and {rows + 1} constraints with the uniqueness test; the exact solver accepts at most {LinearProgramming.MaximumVariables} and {LinearProgramming.MaximumConstraints}.");
        var objective = Enumerable.Repeat(Rational.Zero, variables).ToArray();
        var constraints = new List<LpConstraint>();
        for (var s = 0; s < count; s++)
        {
            var m = weights[s].Length;
            for (var g = 0; g < gsize; g++) for (var j = 0; j < m; j++) objective[offsets[s] + g * m + j] = lambda[s] * Cost(grid[g], points[s][j], p, reader);
            for (var j = 0; j < m; j++)
            {
                var row = Enumerable.Repeat(Rational.Zero, variables).ToArray();
                for (var g = 0; g < gsize; g++) row[offsets[s] + g * m + j] = Rational.One;
                constraints.Add(new([.. row], LpRelation.Equal, weights[s][j]));
            }
            if (s == 0) continue;
            for (var g = 0; g < gsize; g++)
            {
                var row = Enumerable.Repeat(Rational.Zero, variables).ToArray();
                for (var j = 0; j < m; j++) row[offsets[s] + g * m + j] = Rational.One;
                for (var j = 0; j < weights[0].Length; j++) row[offsets[0] + g * weights[0].Length + j] = -Rational.One;
                constraints.Add(new([.. row], LpRelation.Equal, Rational.Zero));
            }
        }
        var lp = LinearProgramming.Minimize(objective, constraints);
        if (lp.Status == LpStatus.ResourceLimit) throw new TransportRefusal(OptimalTransportCodes.IterationLimit, lp.Diagnostic ?? "The simplex method reached its pivot limit.");
        if (lp.Status != LpStatus.Optimal) throw new TransportRefusal(OptimalTransportCodes.LpStatus(lp.Status), $"The simplex method returned status {(int)lp.Status} ({lp.Status}): {lp.Diagnostic}");
        var certified = LinearProgramming.Verify(objective, constraints, lp, maximize: false).Certified;
        Rational Mass(IReadOnlyList<Rational> x, int g) { var sum = Rational.Zero; for (var j = 0; j < weights[0].Length; j++) sum += x[offsets[0] + g * weights[0].Length + j]; return sum; }
        var q = Enumerable.Range(0, gsize).Select(g => Mass(lp.X, g)).ToArray();

        // Uniqueness of the barycenter weights: fix the optimal value and find the range of each grid weight.
        var fixedValue = new List<LpConstraint>(constraints) { new([.. objective], LpRelation.Equal, lp.Objective) };
        var unique = true;
        for (var g = 0; g < gsize && unique; g++)
        {
            var direction = Enumerable.Repeat(Rational.Zero, variables).ToArray();
            for (var j = 0; j < weights[0].Length; j++) direction[offsets[0] + g * weights[0].Length + j] = Rational.One;
            var low = LinearProgramming.Minimize(direction, fixedValue);
            var high = LinearProgramming.Maximize(direction, fixedValue);
            if (low.Status != LpStatus.Optimal || high.Status != LpStatus.Optimal) throw new TransportRefusal(OptimalTransportCodes.IterationLimit, "The uniqueness test did not finish.");
            unique = low.Objective == high.Objective;
        }
        var atoms = Enumerable.Range(0, gsize).Where(g => q[g] > Rational.Zero).Select(g => (grid[g], q[g])).ToList();
        var notes = new List<string>
        {
            $"Minimum of Σ λₛ W_p^p(ν, μₛ) over measures ν on the grid = {Text(lp.Objective)}, for p = {Text(p)}.",
            $"{OptimalTransportCodes.FixedSupportUpperBound}: the barycenter is restricted to the grid, so this value is an upper bound for the barycenter with free support.",
            certified
                ? (reader.Rounded ? $"{OptimalTransportCodes.FloatCertified}: some costs were rounded from floating point; for the rounded costs the solution passes the exact optimality check." : $"{OptimalTransportCodes.RationalCertified}: the solution passes the exact primal–dual optimality check.")
                : $"{OptimalTransportCodes.ResidualAboveTolerance}: the solution failed the exact optimality check.",
            unique
                ? "The grid weights are unique: with the value fixed at the optimum, each grid weight has a single possible value."
                : $"{OptimalTransportCodes.BarycenterNonUnique}: other grid weights reach the same optimum.",
        };
        var status = !certified ? ApproximationStatus.Unverified : reader.Rounded ? ApproximationStatus.Numerical : ApproximationStatus.Exact;
        if (d == 1 && p == new Rational(2, 1))
        {
            var lines = Enumerable.Range(0, count).Select(s => new LineMeasure([.. points[s].Select(x => x[0])], weights[s]).Normalized(out _)).ToList();
            var free = QuantileBarycenter(lambda, lines).Objective;
            if (free <= lp.Objective) notes.Add($"Cross-check: the free-support barycenter on the line has objective {Text(free)} ≤ {Text(lp.Objective)}, as an upper bound must.");
            else { notes.Add($"{OptimalTransportCodes.ResidualAboveTolerance}: the free-support objective {Text(free)} exceeds the grid value."); status = ApproximationStatus.Unverified; }
        }
        notes.Add("Each row of the answer is a grid point followed by its mass.");
        return Report(GridBarycenterName, MeasureNode(atoms), status, notes);
    }
}
