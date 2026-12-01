using VoltaMathEngine.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.OptimalTransport;

internal static partial class OptimalTransportOperations
{
    // ---- sinkhorn ----------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult SinkhornCall(FunctionExpression f)
    {
        var a = Reals(f.Arguments[0], "first weight vector");
        var b = Reals(f.Arguments[1], "second weight vector");
        if (a.Any(v => v < 0) || b.Any(v => v < 0)) throw new TransportRefusal(OptimalTransportCodes.NegativeWeight, "A weight is negative.");
        var matrix = RealMatrix(f.Arguments[2], "cost matrix");
        if (matrix.Rows != a.Length || matrix.Columns != b.Length)
            throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"The matrix is {matrix.Rows}×{matrix.Columns} but the measures have {a.Length} and {b.Length} atoms.");
        var cap = Sinkhorn.DefaultIterations;
        if (f.Arguments.Length == 5)
        {
            var c = Real(f.Arguments[4], "iteration cap");
            if (c != Math.Floor(c) || c < 1 || c > Sinkhorn.MaximumIterations) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"The iteration cap must be a whole number from 1 to {Sinkhorn.MaximumIterations}.");
            cap = (int)c;
        }
        var kernelForm = f.Arguments[3] is SymbolExpression { Name: "kernel" };
        var logKernel = new double[a.Length, b.Length];
        double[,]? cost = null;
        double epsilon = 1;
        var largestCost = 0.0;
        if (kernelForm)
        {
            for (var i = 0; i < a.Length; i++)
                for (var j = 0; j < b.Length; j++)
                {
                    if (matrix[i, j] < 0) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"Kernel entry ({i + 1}, {j + 1}) is negative.");
                    if (!(matrix[i, j] > Sinkhorn.KernelFloor))
                        throw new TransportRefusal(OptimalTransportCodes.KernelUnderflow, $"Kernel entry ({i + 1}, {j + 1}) is {G(matrix[i, j])}, not above {G(Sinkhorn.KernelFloor)}. The kernel form needs every entry of K strictly positive and far from underflow; give the cost matrix and ε instead, which is run in the log domain.");
                    logKernel[i, j] = Math.Log(matrix[i, j]);
                }
        }
        else
        {
            epsilon = Real(f.Arguments[3], "regularization ε");
            if (epsilon <= 0) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, "The regularization ε must be positive.");
            cost = new double[a.Length, b.Length];
            for (var i = 0; i < a.Length; i++) for (var j = 0; j < b.Length; j++) { cost[i, j] = matrix[i, j]; logKernel[i, j] = -matrix[i, j] / epsilon; }
            largestCost = 0;
            foreach (var v in cost) largestCost = Math.Max(largestCost, Math.Abs(v));
        }
        var r = Sinkhorn.Run(a, b, logKernel, cost, epsilon, cap);
        var plan = new DenseMatrix(a.Length, b.Length, Enumerable.Range(0, a.Length * b.Length).Select(k => r.Plan[k / b.Length, k % b.Length]));
        var notes = new List<string>
        {
            r.Converged
                ? $"Converged in {r.Iterations} iterations: ‖P1 − a‖₁ + ‖Pᵀ1 − b‖₁ = {G(r.MarginalError)} ≤ 10⁻⁹."
                : $"{OptimalTransportCodes.NotConverged}: stopped at the cap of {cap} iterations with ‖P1 − a‖₁ + ‖Pᵀ1 − b‖₁ = {G(r.MarginalError)} > 10⁻⁹.",
            $"Entropic plan P = {MatrixText(plan)}.",
            $"{OptimalTransportCodes.EntropicBiased}: P solves the entropy-regularized problem, not the transport problem itself, and is never exact.",
        };
        if (cost is not null)
        {
            notes.Insert(0, $"⟨C, P_ε⟩ = {G(r.TransportCost!.Value)} for ε = {G(epsilon)}.");
            notes.Add($"Bracket on the unregularized cost L, in floating point: {G(r.LowerBound!.Value)} ≤ L ≤ {G(r.UpperBound!.Value)}. The lower end is the value of the dual-feasible potentials f = (C − g)ᶜ, g = (C − f)ᶜ; the upper end is the cost of P rounded onto the transport polytope.");
            if (r.Converged) notes.Add($"Bias bound for the converged plan: 0 ≤ ⟨C, P_ε⟩ − L ≤ M·ε·log(nm) = {G(r.BiasBound!.Value)}, with M the total mass.");
            if (epsilon < 1e-3 * largestCost)
                notes.Add($"{OptimalTransportCodes.EpsilonSmall}: ε = {G(epsilon)} is below 10⁻³·max|C| = {G(1e-3 * largestCost)}. The log-domain updates stay finite, but convergence slows roughly like max|C|/ε and the contraction factor is close to 1.");
            if (r.KernelUnderflows) notes.Add($"{OptimalTransportCodes.KernelUnderflow}: e^(−C/ε) underflows to 0 for a whole row in floating point; the log-domain updates used here are not affected.");
        }
        else notes.Insert(0, "The answer is the plan diag(u) K diag(v) whose marginals are a and b.");
        if (r.RateBound is { } rate)
            notes.Add($"Rate (Peyré and Cuturi, Theorems 4.1 and 4.2): the Birkhoff contraction factor is λ = {G(r.Contraction!.Value)}, so the Hilbert projective distance of the scaling to its limit is at most d_H(P1, a)/(1 − λ²) = {G(r.HilbertError!.Value)}/{G(1 - r.Contraction.Value * r.Contraction.Value)} = {G(rate)}.");
        else notes.Add($"{OptimalTransportCodes.ContractionVacuous}: {r.RateRefusal} No rate is claimed.");
        var status = r.Converged ? ApproximationStatus.Numerical : ApproximationStatus.ResourceLimited;
        return Report(SinkhornName, cost is not null ? Num(r.TransportCost!.Value) : RealMatrixNode(plan), status, notes);
    }

    // ---- shared support ----------------------------------------------------------------------------------------------------------------------------

    /// <summary>Two measures given by weights on one support, or by atoms and weights merged onto the union of their supports.</summary>
    private sealed record CommonSupport(Rational[][]? Points, Rational[] A, Rational[] B, bool Merged);

    private static CommonSupport Common(FunctionExpression f, int arguments, Reader reader)
    {
        if (arguments == 2)
        {
            var a = reader.Weights(f.Arguments[0], "first weight vector");
            var b = reader.Weights(f.Arguments[1], "second weight vector");
            if (a.Length != b.Length) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"On a common support the weight vectors need the same length; they have {a.Length} and {b.Length} entries.");
            return new CommonSupport(null, a, b, false);
        }
        var x = reader.Points(f.Arguments[0], "first atoms");
        var wa = reader.Weights(f.Arguments[1], "first weight vector");
        var y = reader.Points(f.Arguments[2], "second atoms");
        var wb = reader.Weights(f.Arguments[3], "second weight vector");
        SameLength(x.Length, wa.Length, "first measure");
        SameLength(y.Length, wb.Length, "second measure");
        if (Dimension(x, "first atoms") != Dimension(y, "second atoms")) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, "The two measures live in spaces of different dimension.");
        static string Key(Rational[] p) => string.Join(",", p.Select(v => v.ToString()));
        var merged = x.Select(Key).Distinct().Count() < x.Length || y.Select(Key).Distinct().Count() < y.Length;
        var union = x.Concat(y).GroupBy(Key).Select(g => g.First()).OrderBy(p => p, PointComparer.Instance).ToArray();
        var index = union.Select((p, k) => (Key(p), k)).ToDictionary(e => e.Item1, e => e.k);
        var a2 = Enumerable.Repeat(Rational.Zero, union.Length).ToArray();
        var b2 = Enumerable.Repeat(Rational.Zero, union.Length).ToArray();
        for (var i = 0; i < x.Length; i++) a2[index[Key(x[i])]] += wa[i];
        for (var j = 0; j < y.Length; j++) b2[index[Key(y[j])]] += wb[j];
        return new CommonSupport(union, a2, b2, merged);
    }

    private static void CheckBalanced(Rational[] a, Rational[] b, bool probability)
    {
        if (a.Any(v => v < Rational.Zero) || b.Any(v => v < Rational.Zero)) throw new TransportRefusal(OptimalTransportCodes.NegativeWeight, "A weight is negative.");
        var ma = TransportProblem.Sum(a);
        var mb = TransportProblem.Sum(b);
        if (ma != mb) throw new TransportRefusal(OptimalTransportCodes.UnbalancedMass, $"The first measure has mass {Text(ma)} and the second has mass {Text(mb)}; this metric compares measures of equal mass.");
        if (probability && ma != Rational.One) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"The measures have mass {Text(ma)}; this metric is defined here for probability measures, with mass 1.");
    }

    private static string? MergeNote(CommonSupport c)
        => c.Merged ? $"{OptimalTransportCodes.MergeDuplicateAtoms}: atoms at the same point were merged and their weights added before the metric was computed." : null;

    // ---- tvdist ------------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult TotalVariation(FunctionExpression f)
    {
        if (f.Arguments.Length == 3) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, "tvdist takes two weight vectors on one support, or atoms and weights for each measure.");
        var reader = new Reader();
        var c = Common(f, f.Arguments.Length, reader);
        CheckBalanced(c.A, c.B, probability: false);
        var tv = TransportProblem.Sum(c.A.Zip(c.B, (u, v) => u > v ? u - v : v - u)) * new Rational(1, 2);
        var notes = new List<string?> { $"TV = ½‖a − b‖₁ = {Text(tv)}.", MergeNote(c) };
        var status = reader.Rounded ? ApproximationStatus.Numerical : ApproximationStatus.Exact;
        var k = c.A.Length;
        if (k * k <= TransportProblem.MaximumCells)
        {
            var cost = new Rational[k, k];
            for (var i = 0; i < k; i++) for (var j = 0; j < k; j++) cost[i, j] = i == j ? Rational.Zero : Rational.One;
            var lp = TransportProblem.Solve(c.A, c.B, cost, testUniqueness: false).Value;
            if (lp == tv) notes.Add($"Cross-check: the transport problem with the 0/1 cost has minimum {Text(lp)}, equal to TV exactly.");
            else { notes.Add($"{OptimalTransportCodes.ResidualAboveTolerance}: the transport problem with the 0/1 cost gives {Text(lp)}."); status = ApproximationStatus.Unverified; }
        }
        if (c.Points is { } points && points[0].Length == 1)
        {
            var line = points.Select(p => p[0]).ToArray();
            var w1 = LineTransport.CdfW1(new LineMeasure(line, c.A), new LineMeasure(line, c.B));
            var diameter = line.Max() - line.Min();
            if (w1 <= diameter * tv) notes.Add($"Check: W₁ = {Text(w1)} ≤ diam·TV = {Text(diameter)}·{Text(tv)} = {Text(diameter * tv)}, exactly.");
            else { notes.Add($"{OptimalTransportCodes.ResidualAboveTolerance}: W₁ = {Text(w1)} exceeds diam·TV = {Text(diameter * tv)}."); status = ApproximationStatus.Unverified; }
        }
        return Report(TotalVariationName, Ex.Rat(tv), status, notes);
    }

    // ---- kldiv -------------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult KullbackLeibler(FunctionExpression f)
    {
        var reader = new Reader();
        var count = f.Arguments.Length;
        var pointsForm = count >= 4;
        var c = Common(f, pointsForm ? 4 : 2, reader);
        Rational? delta = null;
        if (count == 3 || count == 5)
        {
            delta = reader.Exact(f.Arguments[count - 1], "smoothing weight δ");
            if (delta <= Rational.Zero || delta >= Rational.One) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, "The smoothing weight δ must lie strictly between 0 and 1.");
        }
        CheckBalanced(c.A, c.B, probability: true);
        var a = c.A;
        var b = c.B;
        var notes = new List<string?> { MergeNote(c) };
        if (delta is { } d)
        {
            var uniform = new Rational(1, b.Length);
            b = [.. b.Select(v => (Rational.One - d) * v + d * uniform)];
            notes.Add($"{OptimalTransportCodes.KlSmoothed}: the second measure was replaced by (1 − δ)b + δ/n with δ = {Text(d)}. The value is KL(a‖b_δ), not KL(a‖b).");
        }
        var tv = TransportProblem.Sum(c.A.Zip(c.B, (u, v) => u > v ? u - v : v - u)) * new Rational(1, 2);
        var missing = Enumerable.Range(0, a.Length).Where(i => a[i] > Rational.Zero && b[i] == Rational.Zero).ToList();
        if (missing.Count > 0)
        {
            notes.Insert(0, "KL(a‖b) = ∞.");
            notes.Add($"{OptimalTransportCodes.KlSupportMismatch}: the first measure has mass where the second has none (atom{(missing.Count > 1 ? "s" : "")} {string.Join(", ", missing.Select(i => i + 1))}), so a is not absolutely continuous with respect to b and the divergence is infinite.");
            return Report(KullbackLeiblerName, Ex.Sym("infinity"), ApproximationStatus.Exact, notes);
        }
        // Group the terms by the ratio aᵢ/bᵢ: KL = Σ over ratios r of (Σ aᵢ with that ratio)·ln r.
        var groups = Enumerable.Range(0, a.Length).Where(i => a[i] > Rational.Zero)
            .GroupBy(i => (a[i] / b[i]).ToString())
            .Select(g => (Ratio: a[g.First()] / b[g.First()], Weight: TransportProblem.Sum(g.Select(i => a[i]))))
            .Where(g => g.Ratio != Rational.One)
            .OrderBy(g => g.Ratio)
            .ToList();
        ExpressionNode? answer = null;
        var value = 0.0;
        foreach (var (ratio, weight) in groups)
        {
            ExpressionNode term = Ex.Fn("ln", Ex.Rat(ratio));
            if (weight != Rational.One) term = new BinaryExpression("*", Ex.Rat(weight), term);
            answer = answer is null ? term : new BinaryExpression("+", answer, term);
            value += weight.ToDouble() * Math.Log(ratio.ToDouble());
        }
        answer ??= Ex.Int(0);
        notes.Insert(0, $"KL(a‖b) = Σ aᵢ ln(aᵢ/bᵢ) ≈ {G(value)}.");
        var pinsker = Math.Sqrt(Math.Max(value, 0) / 2);
        var holds = tv.ToDouble() <= pinsker * (1 + 1e-12) + 1e-15;
        notes.Add(holds
            ? $"Pinsker's inequality holds: TV = {Text(tv)} ≤ √(KL/2) ≈ {G(pinsker)}."
            : $"{OptimalTransportCodes.ResidualAboveTolerance}: TV = {Text(tv)} exceeds √(KL/2) ≈ {G(pinsker)}, which Pinsker's inequality forbids.");
        notes.Add("The value is exact: a sum of rational multiples of logarithms of rationals.");
        return Report(KullbackLeiblerName, answer, holds ? (reader.Rounded ? ApproximationStatus.Numerical : ApproximationStatus.Exact) : ApproximationStatus.Unverified, notes);
    }

    // ---- mmd and energydist ------------------------------------------------------------------------------------------------------------------------

    private const string MmdMetricNote = "Metric: MMD is a metric on probability measures when the kernel is characteristic. The Gaussian and Laplace kernels are; the energy kernel is on measures with a finite first moment. Otherwise MMD is only a pseudometric: it can vanish for two different measures.";

    /// <summary>
    /// MMD² = (a − b)ᵀK(a − b) for a kernel matrix K given on a common support, exact when K and the weights are rational. K must be symmetric;
    /// when it is not positive semidefinite the value is still reported but is not a squared seminorm.
    /// </summary>
    private static SymbolicResult MmdMatrix(FunctionExpression f)
    {
        var reader = new Reader();
        var c = Common(f, 2, reader);
        CheckBalanced(c.A, c.B, probability: true);
        var kernel = reader.Matrix(f.Arguments[2], "kernel matrix");
        var k = c.A.Length;
        if (kernel.GetLength(0) != k || kernel.GetLength(1) != k)
            throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"The kernel matrix must be {k}×{k}, one row and column per support point; it is {kernel.GetLength(0)}×{kernel.GetLength(1)}.");
        for (var i = 0; i < k; i++)
            for (var j = i + 1; j < k; j++)
                if (kernel[i, j] != kernel[j, i])
                    throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"The kernel matrix is not symmetric: entries ({i + 1}, {j + 1}) and ({j + 1}, {i + 1}) differ.");
        var w = c.A.Zip(c.B, (u, v) => u - v).ToArray();
        var squared = Rational.Zero;
        for (var i = 0; i < k; i++) for (var j = 0; j < k; j++) squared += w[i] * kernel[i, j] * w[j];
        var gram = new double[k * k];
        for (var i = 0; i < k; i++) for (var j = 0; j < k; j++) gram[i * k + j] = kernel[i, j].ToDouble();
        var values = GaussianTransport.Eigen(new DenseMatrix(k, k, gram), "kernel matrix").Values;
        double smallest = values.Min(), largest = Math.Max(values.Max(), 0);
        var notes = new List<string?> { $"MMD² = (a − b)ᵀK(a − b) = {Text(squared)} for the given kernel matrix." };
        var status = reader.Rounded ? ApproximationStatus.Numerical : ApproximationStatus.Exact;
        if (smallest < -1e-12 * Math.Max(largest, 1e-300))
        {
            notes.Add($"{OptimalTransportCodes.KernelNotPd}: K has the eigenvalue {G(smallest)} < 0, so (a − b)ᵀK(a − b) is not a squared seminorm and its square root is not a distance.");
            status = ApproximationStatus.Unverified;
        }
        else if (smallest > 1e-12 * largest)
            notes.Add($"K is positive definite (smallest eigenvalue {G(smallest)}, in floating point), so MMD is a metric on measures supported on these points: it vanishes only when a = b.");
        else
            notes.Add($"K is positive semidefinite but singular (smallest eigenvalue {G(smallest)}, in floating point), so MMD is only a pseudometric on these points: a ≠ b can give MMD = 0.");
        var root = squared < Rational.Zero ? Ex.Sym("undefined") : Root(squared, new Rational(2, 1));
        notes.Add("The answer is (MMD², MMD).");
        return Report(MmdName, Vector(Ex.Rat(squared), root), status, notes);
    }

    private static SymbolicResult Mmd(FunctionExpression f)
    {
        if (f.Arguments.Length == 3) return MmdMatrix(f);
        var reader = new Reader();
        var c = Common(f, 4, reader);
        CheckBalanced(c.A, c.B, probability: true);
        var kernel = f.Arguments[4] is SymbolExpression { Name: var name } ? name.ToLowerInvariant() : throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, "The kernel is named: gaussian, laplace or energy.");
        if (kernel is not ("gaussian" or "laplace" or "energy")) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"The kernel {kernel} is not known; use gaussian, laplace or energy.");
        double h = 0;
        if (kernel != "energy")
        {
            if (f.Arguments.Length < 6) throw new TransportRefusal(OptimalTransportCodes.BandwidthRequired, $"The {kernel} kernel needs a bandwidth h, and there is no default; write mmd(x, a, y, b, {kernel}, h).");
            h = Real(f.Arguments[5], "bandwidth h");
            if (h <= 0) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, "The bandwidth h must be positive.");
        }
        else if (f.Arguments.Length == 6) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, "The energy kernel −‖x − y‖ has no bandwidth.");
        var points = c.Points!;
        var k = points.Length;
        var gram = new double[k * k];
        for (var i = 0; i < k; i++)
            for (var j = 0; j < k; j++)
            {
                var d = Distance(points[i], points[j]);
                gram[i * k + j] = kernel switch { "gaussian" => Math.Exp(-d * d / (2 * h * h)), "laplace" => Math.Exp(-d / h), _ => -d };
            }
        var w = c.A.Zip(c.B, (u, v) => (u - v).ToDouble()).ToArray();
        var squared = 0.0;
        for (var i = 0; i < k; i++) for (var j = 0; j < k; j++) squared += w[i] * gram[i * k + j] * w[j];
        var notes = new List<string?>
        {
            $"MMD² = (a − b)ᵀK(a − b) = {G(squared)} on the merged support of {k} points.",
            kernel switch
            {
                "gaussian" => $"Kernel k(x, y) = exp(−‖x − y‖²/(2h²)) with h = {G(h)}.",
                "laplace" => $"Kernel k(x, y) = exp(−‖x − y‖/h) with h = {G(h)}.",
                _ => "Kernel k(x, y) = −‖x − y‖. It is only conditionally positive definite, which suffices because a − b has total mass 0; MMD² is then the energy distance.",
            },
            MergeNote(c),
        };
        var status = ApproximationStatus.Numerical;
        if (kernel != "energy")
        {
            var smallest = GaussianTransport.Eigen(new DenseMatrix(k, k, gram), "Gram matrix").Values.Min();
            if (smallest < -1e-10) { notes.Add($"{OptimalTransportCodes.KernelNotPd}: the Gram matrix has the eigenvalue {G(smallest)} < 0."); status = ApproximationStatus.Unverified; }
            else notes.Add($"The Gram matrix is positive semidefinite to working precision (smallest eigenvalue {G(smallest)}).");
        }
        else if (points[0].Length == 1)
        {
            var line = points.Select(p => p[0]).ToArray();
            var exact = LineTransport.CdfEnergy(new LineMeasure(line, c.A), new LineMeasure(line, c.B)).ToDouble();
            var agrees = Math.Abs(exact - squared) <= 1e-12 * Math.Max(1, exact);
            notes.Add(agrees ? $"Cross-check: 2∫(F − G)² dx = {G(exact)} agrees." : $"{OptimalTransportCodes.ResidualAboveTolerance}: 2∫(F − G)² dx = {G(exact)} disagrees.");
            if (!agrees) status = ApproximationStatus.Unverified;
        }
        notes.Add(MmdMetricNote);
        notes.Add("The answer is (MMD², MMD).");
        return Report(MmdName, Vector(Num(squared), Num(Math.Sqrt(Math.Max(squared, 0)))), status, notes);
    }

    private static SymbolicResult Energy(FunctionExpression f)
    {
        var reader = new Reader();
        var c = Common(f, 4, reader);
        CheckBalanced(c.A, c.B, probability: true);
        var points = c.Points!;
        var k = points.Length;
        var notes = new List<string?>
        {
            "This is the energy distance between two laws. It is not distance covariance, which measures dependence within one joint law.",
            MergeNote(c),
        };
        var w = c.A.Zip(c.B, (u, v) => u - v).ToArray();
        if (points[0].Length == 1)
        {
            // 2E|X − Y| − E|X − X′| − E|Y − Y′| = −Σᵢⱼ wᵢ wⱼ |xᵢ − xⱼ| with w = a − b on the merged support.
            var value = Rational.Zero;
            for (var i = 0; i < k; i++)
                for (var j = 0; j < k; j++)
                {
                    var d = points[i][0] - points[j][0];
                    value -= w[i] * w[j] * (d < Rational.Zero ? -d : d);
                }
            var line = points.Select(p => p[0]).ToArray();
            var cdf = LineTransport.CdfEnergy(new LineMeasure(line, c.A), new LineMeasure(line, c.B));
            notes.Insert(0, $"Energy distance 2E|X − Y| − E|X − X′| − E|Y − Y′| = {Text(value)}.");
            notes.Add(cdf == value ? $"Cross-check: 2∫(F − G)² dx = {Text(cdf)}, equal exactly." : $"{OptimalTransportCodes.ResidualAboveTolerance}: 2∫(F − G)² dx = {Text(cdf)} differs.");
            return Report(EnergyName, Ex.Rat(value), cdf != value ? ApproximationStatus.Unverified : reader.Rounded ? ApproximationStatus.Numerical : ApproximationStatus.Exact, notes);
        }
        var real = 0.0;
        for (var i = 0; i < k; i++) for (var j = 0; j < k; j++) real -= w[i].ToDouble() * w[j].ToDouble() * Distance(points[i], points[j]);
        notes.Insert(0, $"Energy distance 2E|X − Y| − E|X − X′| − E|Y − Y′| = {G(real)}; the Euclidean distances are irrational, so the sum is computed in floating point.");
        return Report(EnergyName, Num(real), ApproximationStatus.Numerical, notes);
    }
}
