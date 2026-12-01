using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Optimization.Conic;

/// <summary>The four answers of the conic solver. Only the first three carry a point or a certificate.</summary>
internal enum ConicOutcome { Optimal, PrimalInfeasible, DualInfeasible, Inconclusive }

/// <summary>
/// Why an inconclusive run stopped. <see cref="IllPosed"/> means the embedding converged with τ and κ both tending to 0, which happens when the problem
/// has a positive duality gap, is weakly infeasible or has no attained optimum. The other three are limits of the method or the budget, not facts about
/// the problem.
/// </summary>
internal enum ConicStop { None, IllPosed, Stagnation, Breakdown, Budget }

/// <summary>The relative tolerance for the residuals and the gap, the iteration budget and the fraction of the step to the boundary that is taken.</summary>
internal sealed record ConicSolverOptions(double Tolerance, int MaximumIterations, double StepFraction)
{
    internal static ConicSolverOptions Standard { get; } = new(1e-8, 100, 0.99);
}

/// <summary>
/// The answer of the conic solver, in the coordinates of the model. For <see cref="ConicOutcome.Optimal"/>, <see cref="X"/>, <see cref="Y"/> and
/// <see cref="S"/> are the primal point, the dual point and the dual slack s = c − Σ yᵢ aᵢ, with the relative residuals ‖Ax − b‖/(1 + ‖b‖),
/// ‖Aᵀy + s − c‖/(1 + ‖c‖) and |pobj − dobj|/(1 + |pobj|). For an infeasible outcome, <see cref="Ray"/> is the certificate in the convention named by
/// <see cref="PrimalCertificateConvention"/> or <see cref="DualCertificateConvention"/>, and <see cref="RayResidual"/> is how far it is from exact.
/// A certificate found by the exact presolve is also given as rationals in <see cref="ExactRay"/>. A numerical answer is never above
/// <see cref="AmpStatus.Numerical"/>; it becomes stronger only when an independent check of its point or certificate passes.
/// </summary>
internal sealed record ConicSolution(
    ConicOutcome Outcome, ConicStop Stop, AmpStatus Status,
    ImmutableArray<double> X, ImmutableArray<double> Y, ImmutableArray<double> S,
    double PrimalObjective, double DualObjective,
    double PrimalResidual, double DualResidual, double GapResidual,
    ImmutableArray<double> Ray, double RayResidual, ImmutableArray<Rational>? ExactRay,
    int Iterations, double Tau, double Kappa,
    ImmutableArray<string> Notes, string Detail)
{
    internal const string Method = "a homogeneous self-dual embedding solved by Mehrotra predictor-corrector steps with Nesterov–Todd scaling";

    /// <summary>The primal is infeasible: for any x ∈ K with ⟨aᵢ, x⟩ = bᵢ, 0 ≤ ⟨Σ yᵢ aᵢ, x⟩ = bᵀy &lt; 0, a contradiction.</summary>
    internal const string PrimalCertificateConvention = "y with Σ yᵢ aᵢ ∈ K* and bᵀy = −1, in the pairing of the model and its dual s = c − Σ yᵢ aᵢ";

    /// <summary>The dual is infeasible: a feasible dual point would give 0 ≤ ⟨s, x⟩ = ⟨c, x⟩ = −1. When the primal is feasible it is unbounded along x.</summary>
    internal const string DualCertificateConvention = "x ∈ K with ⟨aᵢ, x⟩ = 0 for every row and ⟨c, x⟩ = −1";
}

/// <summary>
/// A primal-dual interior-point method for conic programs over products of free, nonnegative, second-order, rotated second-order and semidefinite
/// blocks. The exponential cone is not symmetric, so Nesterov–Todd scaling does not exist for it, and a model with an exponential block is refused.
/// <para>
/// The exact data are presolved first: a dependent row is removed, and an inconsistent one gives an exact certificate of primal infeasibility; a free
/// column that depends on the others is fixed at 0, or gives an exact certificate of dual infeasibility when the objective is not constant along it.
/// Each block is then mapped by x = T z to a self-dual cone with the Euclidean pairing: a second-order block puts t first, a rotated block becomes a
/// second-order block, and a semidefinite block is scaled by √2 off the diagonal. Free coordinates are kept in the Newton system, not split.
/// </para>
/// <para>
/// The homogeneous self-dual embedding finds x, y, s, τ, κ with Ax = bτ, Aᵀy + s = cτ, bᵀy − cᵀx = κ, x ∈ K, s ∈ K*, τ, κ ≥ 0. When τ stays positive,
/// (x, y, s)/τ is optimal; when κ stays positive, y or x is a certificate of infeasibility; when both tend to 0, the problem is ill-posed and nothing is
/// claimed. Steps stop at a fraction of the distance to the boundary.
/// </para>
/// </summary>
internal static class ConicSolver
{
    internal static (ConicSolution? Solution, string? Refusal) Solve(ConicModel model, ConicSolverOptions? options = null)
    {
        options ??= ConicSolverOptions.Standard;
        if (model.Validate() is { } invalid) return (null, invalid);
        if (model.Cones.Any(static b => b.Kind == ConeKind.Exponential))
            return (null, "the exponential cone is not symmetric, so the Nesterov–Todd scaling of this method does not exist for it; a model with an exponential block is not solved");
        var notes = new List<string>();
        var presolved = Presolve(model, notes);
        if (presolved.Certificate is { } exact) return (exact, null);
        var std = StandardForm.Build(model, presolved, notes);
        var run = Run(std, options);
        return (Recover(model, presolved, std, run, notes), null);
    }

    // ---- exact presolve ------------------------------------------------------------------------------------------------------------------------

    private sealed record Presolved(int[] Rows, bool[] Dropped, ConicSolution? Certificate);

    /// <summary>Removes dependent rows and dependent free columns in exact arithmetic, or returns an exact certificate.</summary>
    private static Presolved Presolve(ConicModel model, List<string> notes)
    {
        var n = model.Variables;
        var m = model.Rows;
        var w = model.Weights;
        var a = new Rational[m][];
        for (var i = 0; i < m; i++)
        {
            a[i] = new Rational[n];
            for (var k = 0; k < n; k++) a[i][k] = w[k] * model.A[i][k];
        }

        var basis = new List<(Rational[] Row, Rational Rhs, Rational[] Combo, int Pivot)>();
        var kept = new List<int>();
        for (var i = 0; i < m; i++)
        {
            var row = (Rational[])a[i].Clone();
            var rhs = model.B[i];
            var combo = Unit(m, i);
            foreach (var (r, rr, cc, p) in basis)
            {
                if (row[p] == Rational.Zero) continue;
                var f = row[p] / r[p];
                for (var k = 0; k < n; k++) row[k] -= f * r[k];
                rhs -= f * rr;
                for (var k = 0; k < m; k++) combo[k] -= f * cc[k];
            }
            var pivot = Array.FindIndex(row, static v => v != Rational.Zero);
            if (pivot < 0)
            {
                if (rhs != Rational.Zero)
                {
                    // Σ yⱼ aⱼ = 0 ∈ K* and bᵀy = −1: an exact certificate that no x satisfies the rows at all.
                    var scale = -Rational.One / rhs;
                    var y = combo.Select(v => v * scale).ToImmutableArray();
                    var text = $"row {i + 1} is a combination of earlier rows with a different right side, so the equalities have no solution; y = ({string.Join(", ", y)}) gives Σ yᵢ aᵢ = 0 and bᵀy = −1";
                    return new([], new bool[n], Exact(ConicOutcome.PrimalInfeasible, m, n, [.. y], notes, text));
                }
                notes.Add($"row {i + 1} is a combination of earlier rows with a matching right side and is removed");
                continue;
            }
            basis.Add((row, rhs, combo, pivot));
            kept.Add(i);
        }

        var free = new List<int>();
        foreach (var (block, offset) in model.Blocks())
            if (block.Kind == ConeKind.Free)
                for (var k = 0; k < block.Size; k++) free.Add(offset + k);
        var dropped = new bool[n];
        var columns = new List<(Rational[] Column, Rational[] Combo, int Pivot)>();
        for (var t = 0; t < free.Count; t++)
        {
            var column = kept.Select(i => a[i][free[t]]).ToArray();
            var combo = Unit(free.Count, t);
            foreach (var (col, cc, p) in columns)
            {
                if (column[p] == Rational.Zero) continue;
                var f = column[p] / col[p];
                for (var k = 0; k < column.Length; k++) column[k] -= f * col[k];
                for (var k = 0; k < combo.Length; k++) combo[k] -= f * cc[k];
            }
            var pivot = Array.FindIndex(column, static v => v != Rational.Zero);
            if (pivot >= 0) { columns.Add((column, combo, pivot)); continue; }
            var slope = Rational.Zero;
            for (var k = 0; k < combo.Length; k++) slope += w[free[k]] * model.C[free[k]] * combo[k];
            if (slope != Rational.Zero)
            {
                var ray = new Rational[n];
                Array.Fill(ray, Rational.Zero);
                for (var k = 0; k < combo.Length; k++) ray[free[k]] = -combo[k] / slope;
                var text = $"free coordinate {free[t] + 1} depends on the other free coordinates through the rows, but the objective changes along that direction, so the dual has no feasible point; the direction has ⟨aᵢ, x⟩ = 0 for every row and ⟨c, x⟩ = −1";
                return new([], dropped, Exact(ConicOutcome.DualInfeasible, m, n, [.. ray], notes, text));
            }
            dropped[free[t]] = true;
            notes.Add($"free coordinate {free[t] + 1} depends on the other free coordinates through the rows and does not change the objective, so it is fixed at 0");
        }
        return new([.. kept], dropped, null);
    }

    private static Rational[] Unit(int length, int index)
    {
        var v = new Rational[length];
        Array.Fill(v, Rational.Zero);
        v[index] = Rational.One;
        return v;
    }

    private static ConicSolution Exact(ConicOutcome outcome, int m, int n, ImmutableArray<Rational> ray, List<string> notes, string detail) =>
        new(outcome, ConicStop.None, AmpStatus.Exact, [], [], [], double.NaN, double.NaN, double.NaN, double.NaN, double.NaN,
            [.. ray.Select(ToDouble)], 0, ray, 0, double.NaN, double.NaN, [.. notes, "the certificate was found by exact elimination before any iteration"], detail);

    internal static double ToDouble(Rational r)
    {
        var n = (double)r.Numerator;
        var d = (double)r.Denominator;
        if (double.IsFinite(n) && double.IsFinite(d) && d != 0) return n / d;
        if (r.Numerator.IsZero) return 0;
        return r.Numerator.Sign * Math.Exp(BigInteger.Log(BigInteger.Abs(r.Numerator)) - BigInteger.Log(r.Denominator));
    }

    // ---- the standard form over self-dual cones --------------------------------------------------------------------------------------------------

    private sealed class StandardForm
    {
        internal required int M { get; init; }
        internal required int N { get; init; }
        internal required int Nf { get; init; }
        internal required double[][] A { get; init; }
        internal required double[] B { get; init; }
        internal required double[] C { get; init; }
        internal required List<Block> Blocks { get; init; }

        /// <summary>The model coordinate of each free coordinate of z.</summary>
        internal required int[] FreeIndex { get; init; }

        /// <summary>For each cone block of z, the model offset and the map x = T z, as a dense matrix or a diagonal.</summary>
        internal required List<(int ModelOffset, int Offset, int Dim, double[,]? Dense, double[]? Diagonal)> Maps { get; init; }

        internal static StandardForm Build(ConicModel model, Presolved presolved, List<string> notes)
        {
            var w = model.Weights;
            var rows = presolved.Rows;
            var m = rows.Length;
            var abar = rows.Select(i => Enumerable.Range(0, model.Variables).Select(k => ToDouble(w[k] * model.A[i][k])).ToArray()).ToArray();
            var cbar = Enumerable.Range(0, model.Variables).Select(k => ToDouble(w[k] * model.C[k])).ToArray();

            var freeIndex = new List<int>();
            foreach (var (block, offset) in model.Blocks())
                if (block.Kind == ConeKind.Free)
                    for (var k = 0; k < block.Size; k++)
                        if (!presolved.Dropped[offset + k]) freeIndex.Add(offset + k);
            var nf = freeIndex.Count;

            var blocks = new List<Block>();
            var maps = new List<(int, int, int, double[,]?, double[]?)>();
            var position = nf;
            var described = new HashSet<ConeKind>();
            foreach (var (block, offset) in model.Blocks())
            {
                if (block.Kind == ConeKind.Free) continue;
                var dim = block.Dimension;
                double[,]? dense = null;
                double[]? diagonal = null;
                const double r = 0.70710678118654752440;
                switch (block.Kind)
                {
                    case ConeKind.NonNegative:
                        blocks.Add(new OrthantBlock(position, dim));
                        diagonal = Enumerable.Repeat(1.0, dim).ToArray();
                        break;
                    case ConeKind.SecondOrder:
                        blocks.Add(new LorentzBlock(position, dim));
                        dense = new double[dim, dim];
                        for (var k = 1; k < dim; k++) dense[k - 1, k] = 1;
                        dense[dim - 1, 0] = 1;
                        if (described.Add(block.Kind)) notes.Add("each second-order block (x, t) is read with t first");
                        break;
                    case ConeKind.RotatedSecondOrder:
                        blocks.Add(new LorentzBlock(position, dim));
                        dense = new double[dim, dim];
                        var factor = block.Convention == ConeConvention.RotatedFactorTwo ? 1.0 : 2.0;
                        dense[0, 0] = r; dense[0, 1] = r; dense[1, 0] = factor * r; dense[1, 1] = -factor * r;
                        for (var k = 2; k < dim; k++) dense[k, k] = 1;
                        if (described.Add(block.Kind))
                            notes.Add(block.Convention == ConeConvention.RotatedFactorTwo
                                ? "each rotated block becomes a second-order block by x₁ = (z₀ + z₁)/√2, x₂ = (z₀ − z₁)/√2, so 2 x₁ x₂ = z₀² − z₁²"
                                : "each rotated block without the factor 2 becomes a second-order block by x₁ = (z₀ + z₁)/√2, x₂ = √2 (z₀ − z₁), so x₁ x₂ = z₀² − z₁²");
                        break;
                    default:
                        blocks.Add(new SemidefiniteBlock(position, block.Size));
                        diagonal = new double[dim];
                        var at = 0;
                        for (var i = 0; i < block.Size; i++)
                            for (var j = i; j < block.Size; j++)
                                diagonal[at++] = i == j ? 1 : r;
                        if (described.Add(block.Kind)) notes.Add("each semidefinite block is scaled by √2 off the diagonal, so the pairing of coordinates is the trace");
                        break;
                }
                maps.Add((offset, position, dim, dense, diagonal));
                position += dim;
            }
            var n = position;
            if (freeIndex.Count > 0) notes.Add($"the {nf} free coordinate(s) are kept free in the Newton system, not split into differences of nonnegative parts");

            var a = new double[m][];
            var c = new double[n];
            for (var i = 0; i < m; i++) a[i] = new double[n];
            for (var t = 0; t < nf; t++)
            {
                c[t] = cbar[freeIndex[t]];
                for (var i = 0; i < m; i++) a[i][t] = abar[i][freeIndex[t]];
            }
            foreach (var (modelOffset, offset, dim, dense, diagonal) in maps)
            {
                // c_z = Tᵀ c̄ and (A_z)ᵢ = Tᵀ āᵢ on the block.
                Transpose(cbar, modelOffset, c, offset, dim, dense, diagonal);
                for (var i = 0; i < m; i++) Transpose(abar[i], modelOffset, a[i], offset, dim, dense, diagonal);
            }
            return new()
            {
                M = m, N = n, Nf = nf, A = a, B = [.. rows.Select(i => ToDouble(model.B[i]))], C = c, Blocks = blocks,
                FreeIndex = [.. freeIndex], Maps = maps,
            };
        }

        private static void Transpose(double[] source, int sourceOffset, double[] target, int targetOffset, int dim, double[,]? dense, double[]? diagonal)
        {
            for (var k = 0; k < dim; k++)
            {
                var sum = 0.0;
                if (diagonal is not null) sum = diagonal[k] * source[sourceOffset + k];
                else for (var j = 0; j < dim; j++) sum += dense![j, k] * source[sourceOffset + j];
                target[targetOffset + k] = sum;
            }
        }

        /// <summary>x = T z for the cone blocks, and the free coordinates as they are; a dropped free coordinate is 0.</summary>
        internal double[] ToModel(double[] z, int variables)
        {
            var x = new double[variables];
            for (var t = 0; t < Nf; t++) x[FreeIndex[t]] = z[t];
            foreach (var (modelOffset, offset, dim, dense, diagonal) in Maps)
                for (var k = 0; k < dim; k++)
                {
                    var sum = 0.0;
                    if (diagonal is not null) sum = diagonal[k] * z[offset + k];
                    else for (var j = 0; j < dim; j++) sum += dense![k, j] * z[offset + j];
                    x[modelOffset + k] = sum;
                }
            return x;
        }
    }

    // ---- cones -----------------------------------------------------------------------------------------------------------------------------------

    /// <summary>A self-dual cone block of z with the Euclidean pairing: its identity, its Jordan product and its Nesterov–Todd scaling.</summary>
    internal abstract class Block(int offset, int dim, int degree)
    {
        internal int Offset { get; } = offset;
        internal int Dim { get; } = dim;
        internal int Degree { get; } = degree;
        internal abstract void Identity(Span<double> e);
        internal abstract void Product(ReadOnlySpan<double> u, ReadOnlySpan<double> v, Span<double> result);

        /// <summary>The scaling W with W x = W⁻ᵀ s = λ, or null when x or s is not in the interior of the cone.</summary>
        internal abstract Scaling? Scale(ReadOnlySpan<double> x, ReadOnlySpan<double> s);
    }

    /// <summary>λ and the maps W, Wᵀ, W⁻ᵀ and H⁻¹ = W⁻¹W⁻ᵀ, with the inverse Jordan product λ \ r and the longest step from λ that stays in the cone.</summary>
    internal abstract class Scaling
    {
        internal abstract double[] Lambda { get; }
        internal abstract void W(ReadOnlySpan<double> u, Span<double> result);
        internal abstract void WT(ReadOnlySpan<double> u, Span<double> result);
        internal abstract void WinvT(ReadOnlySpan<double> u, Span<double> result);
        internal abstract void Hinv(ReadOnlySpan<double> u, Span<double> result);
        internal abstract void Divide(ReadOnlySpan<double> r, Span<double> result);

        /// <summary>The largest α with λ + α d in the cone, or +∞.</summary>
        internal abstract double MaxStep(ReadOnlySpan<double> d);
    }

    internal sealed class OrthantBlock(int offset, int dim) : Block(offset, dim, dim)
    {
        internal override void Identity(Span<double> e) => e.Fill(1);

        internal override void Product(ReadOnlySpan<double> u, ReadOnlySpan<double> v, Span<double> result)
        {
            for (var k = 0; k < Dim; k++) result[k] = u[k] * v[k];
        }

        internal override Scaling? Scale(ReadOnlySpan<double> x, ReadOnlySpan<double> s)
        {
            var w = new double[Dim];
            var lambda = new double[Dim];
            for (var k = 0; k < Dim; k++)
            {
                if (!(x[k] > 0) || !(s[k] > 0)) return null;
                w[k] = Math.Sqrt(s[k] / x[k]);
                lambda[k] = Math.Sqrt(x[k] * s[k]);
            }
            return new Diagonal(w, lambda);
        }

        private sealed class Diagonal(double[] w, double[] lambda) : Scaling
        {
            internal override double[] Lambda => lambda;
            internal override void W(ReadOnlySpan<double> u, Span<double> result) { for (var k = 0; k < w.Length; k++) result[k] = w[k] * u[k]; }
            internal override void WT(ReadOnlySpan<double> u, Span<double> result) => W(u, result);
            internal override void WinvT(ReadOnlySpan<double> u, Span<double> result) { for (var k = 0; k < w.Length; k++) result[k] = u[k] / w[k]; }
            internal override void Hinv(ReadOnlySpan<double> u, Span<double> result) { for (var k = 0; k < w.Length; k++) result[k] = u[k] / (w[k] * w[k]); }
            internal override void Divide(ReadOnlySpan<double> r, Span<double> result) { for (var k = 0; k < w.Length; k++) result[k] = r[k] / lambda[k]; }

            internal override double MaxStep(ReadOnlySpan<double> d)
            {
                var best = double.PositiveInfinity;
                for (var k = 0; k < lambda.Length; k++) if (d[k] < 0) best = Math.Min(best, -lambda[k] / d[k]);
                return best;
            }
        }
    }

    /// <summary>The second-order cone {(t, x) : ‖x‖ ≤ t} with t first. J = diag(1, −1, …, −1), and u ∘ v = (uᵀv, u₀v₁ + v₀u₁).</summary>
    internal sealed class LorentzBlock(int offset, int dim) : Block(offset, dim, 1)
    {
        internal override void Identity(Span<double> e) { e.Clear(); e[0] = 1; }

        internal override void Product(ReadOnlySpan<double> u, ReadOnlySpan<double> v, Span<double> result)
        {
            var dot = 0.0;
            for (var k = 0; k < Dim; k++) dot += u[k] * v[k];
            for (var k = 1; k < Dim; k++) result[k] = u[0] * v[k] + v[0] * u[k];
            result[0] = dot;
        }

        internal static double JNorm2(ReadOnlySpan<double> u)
        {
            var tail = 0.0;
            for (var k = 1; k < u.Length; k++) tail += u[k] * u[k];
            return u[0] * u[0] - tail;
        }

        internal override Scaling? Scale(ReadOnlySpan<double> x, ReadOnlySpan<double> s)
        {
            if (!(x[0] > 0) || !(s[0] > 0)) return null;
            var xj = JNorm2(x);
            var sj = JNorm2(s);
            if (!(xj > 0) || !(sj > 0)) return null;
            var xn = Math.Sqrt(xj);
            var sn = Math.Sqrt(sj);
            var dot = 0.0;
            for (var k = 0; k < Dim; k++) dot += x[k] / xn * (s[k] / sn);
            var gamma = Math.Sqrt((1 + dot) / 2);
            // w̄ = (s̄ + J x̄)/(2γ) is the scaling point of the normalized pair, v = (w̄ + e)/√(2(w̄₀ + 1)), W = β(2vvᵀ − J), β = (sᵀJs / xᵀJx)^(1/4).
            var wbar = new double[Dim];
            wbar[0] = (s[0] / sn + x[0] / xn) / (2 * gamma);
            for (var k = 1; k < Dim; k++) wbar[k] = (s[k] / sn - x[k] / xn) / (2 * gamma);
            var v = new double[Dim];
            var norm = Math.Sqrt(2 * (wbar[0] + 1));
            v[0] = (wbar[0] + 1) / norm;
            for (var k = 1; k < Dim; k++) v[k] = wbar[k] / norm;
            var beta = Math.Sqrt(sn / xn);
            var scaling = new Hyperbolic(v, beta);
            var lambda = new double[Dim];
            scaling.W(x, lambda);
            scaling.SetLambda(lambda);
            return scaling;
        }

        private sealed class Hyperbolic(double[] v, double beta) : Scaling
        {
            private double[] _lambda = [];
            internal override double[] Lambda => _lambda;
            internal void SetLambda(double[] lambda) => _lambda = lambda;

            internal override void W(ReadOnlySpan<double> u, Span<double> result)
            {
                var vu = 0.0;
                for (var k = 0; k < v.Length; k++) vu += v[k] * u[k];
                result[0] = beta * (2 * v[0] * vu - u[0]);
                for (var k = 1; k < v.Length; k++) result[k] = beta * (2 * v[k] * vu + u[k]);
            }

            internal override void WT(ReadOnlySpan<double> u, Span<double> result) => W(u, result);

            /// <summary>W⁻¹ = (2 J v vᵀ J − J)/β, which is symmetric, so W⁻ᵀ = W⁻¹.</summary>
            internal override void WinvT(ReadOnlySpan<double> u, Span<double> result)
            {
                var vju = v[0] * u[0];
                for (var k = 1; k < v.Length; k++) vju -= v[k] * u[k];
                result[0] = (2 * v[0] * vju - u[0]) / beta;
                for (var k = 1; k < v.Length; k++) result[k] = (-2 * v[k] * vju + u[k]) / beta;
            }

            internal override void Hinv(ReadOnlySpan<double> u, Span<double> result)
            {
                var buffer = new double[v.Length];
                WinvT(u, buffer);
                WinvT(buffer, result);
            }

            /// <summary>Solves λ ∘ q = r: q₀ = (λ₀r₀ − λ₁ᵀr₁)/(λᵀJλ) and q₁ = (r₁ − q₀λ₁)/λ₀.</summary>
            internal override void Divide(ReadOnlySpan<double> r, Span<double> result)
            {
                var l = _lambda;
                var det = JNorm2(l);
                var cross = 0.0;
                for (var k = 1; k < l.Length; k++) cross += l[k] * r[k];
                var q0 = (l[0] * r[0] - cross) / det;
                result[0] = q0;
                for (var k = 1; k < l.Length; k++) result[k] = (r[k] - q0 * l[k]) / l[0];
            }

            /// <summary>The smallest positive root of (λ₀ + αd₀)² − ‖λ₁ + αd₁‖² = 0, which is where the ray leaves the cone.</summary>
            internal override double MaxStep(ReadOnlySpan<double> d)
            {
                var l = _lambda;
                var a = JNorm2(d);
                var b = l[0] * d[0];
                for (var k = 1; k < l.Length; k++) b -= l[k] * d[k];
                b *= 2;
                var c = JNorm2(l);
                if (Math.Abs(a) <= 1e-300 * Math.Max(1, Math.Abs(b))) return b < 0 ? -c / b : double.PositiveInfinity;
                var disc = b * b - 4 * a * c;
                if (disc < 0) return double.PositiveInfinity;
                var root = Math.Sqrt(disc);
                var q = -0.5 * (b + (b >= 0 ? root : -root));
                var r1 = q / a;
                var r2 = q != 0 ? c / q : double.PositiveInfinity;
                var best = double.PositiveInfinity;
                if (r1 > 0) best = Math.Min(best, r1);
                if (r2 > 0) best = Math.Min(best, r2);
                return best;
            }
        }
    }

    /// <summary>
    /// The semidefinite cone of order n, stored as the upper triangle row by row with √2 off the diagonal, so the Euclidean pairing is the trace and
    /// u ∘ v = (UV + VU)/2. The scaling is R with Rᵀ S R = R⁻¹ X R⁻ᵀ = Λ diagonal, found from X^(1/2) S X^(1/2) = U Λ² Uᵀ and R = X^(1/2) U Λ^(−1/2).
    /// </summary>
    internal sealed class SemidefiniteBlock(int offset, int order) : Block(offset, order * (order + 1) / 2, order)
    {
        private const double Root2 = 1.41421356237309504880;
        internal int Order { get; } = order;

        internal override void Identity(Span<double> e)
        {
            e.Clear();
            var at = 0;
            for (var i = 0; i < Order; i++) { e[at] = 1; at += Order - i; }
        }

        internal double[,] Unpack(ReadOnlySpan<double> u)
        {
            var m = new double[Order, Order];
            var at = 0;
            for (var i = 0; i < Order; i++)
                for (var j = i; j < Order; j++)
                {
                    var value = i == j ? u[at] : u[at] / Root2;
                    m[i, j] = value;
                    m[j, i] = value;
                    at++;
                }
            return m;
        }

        internal void Pack(double[,] m, Span<double> result)
        {
            var at = 0;
            for (var i = 0; i < Order; i++)
                for (var j = i; j < Order; j++)
                    result[at++] = i == j ? m[i, i] : (m[i, j] + m[j, i]) / 2 * Root2;
        }

        internal override void Product(ReadOnlySpan<double> u, ReadOnlySpan<double> v, Span<double> result)
        {
            var a = Unpack(u);
            var b = Unpack(v);
            var ab = Multiply(a, b);
            var sym = new double[Order, Order];
            for (var i = 0; i < Order; i++) for (var j = 0; j < Order; j++) sym[i, j] = (ab[i, j] + ab[j, i]) / 2;
            Pack(sym, result);
        }

        internal override Scaling? Scale(ReadOnlySpan<double> x, ReadOnlySpan<double> s)
        {
            if (Eigen(Unpack(x)) is not { } ex || ex.Values[0] <= 0) return null;
            var n = Order;
            var p = Compose(ex.Vectors, ex.Values.Select(Math.Sqrt).ToArray());
            var pinv = Compose(ex.Vectors, ex.Values.Select(static d => 1 / Math.Sqrt(d)).ToArray());
            var psp = Multiply(Multiply(p, Unpack(s)), p);
            if (Eigen(psp) is not { } em || em.Values[0] <= 0) return null;
            var lambda = em.Values.Select(Math.Sqrt).ToArray();
            var r = new double[n, n];
            var rinv = new double[n, n];
            var pu = Multiply(p, em.Vectors);
            var upinv = Multiply(Transpose(em.Vectors), pinv);
            for (var i = 0; i < n; i++)
                for (var j = 0; j < n; j++)
                {
                    r[i, j] = pu[i, j] / Math.Sqrt(lambda[j]);
                    rinv[i, j] = Math.Sqrt(lambda[i]) * upinv[i, j];
                }
            return new Congruence(this, r, rinv, lambda);
        }

        private static (double[] Values, double[,] Vectors)? Eigen(double[,] m)
        {
            var n = m.GetLength(0);
            var data = new double[n * n];
            for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) data[i * n + j] = (m[i, j] + m[j, i]) / 2;
            var outcome = DenseSpectral.SymmetricEigenSystem(new DenseMatrix(n, n, data), LinearTolerance.PrecisionFloor);
            if (outcome.Value is not { } eigen || eigen.Values.Any(static v => !double.IsFinite(v))) return null;
            var vectors = new double[n, n];
            for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) vectors[i, j] = eigen.Vectors[i, j];
            return (eigen.Values, vectors);
        }

        /// <summary>Q diag(d) Qᵀ.</summary>
        private static double[,] Compose(double[,] q, double[] d)
        {
            var n = d.Length;
            var result = new double[n, n];
            for (var i = 0; i < n; i++)
                for (var j = 0; j < n; j++)
                {
                    var sum = 0.0;
                    for (var k = 0; k < n; k++) sum += q[i, k] * d[k] * q[j, k];
                    result[i, j] = sum;
                }
            return result;
        }

        internal static double[,] Multiply(double[,] a, double[,] b)
        {
            var n = a.GetLength(0);
            var inner = a.GetLength(1);
            var cols = b.GetLength(1);
            var result = new double[n, cols];
            for (var i = 0; i < n; i++)
                for (var k = 0; k < inner; k++)
                {
                    var aik = a[i, k];
                    if (aik == 0) continue;
                    for (var j = 0; j < cols; j++) result[i, j] += aik * b[k, j];
                }
            return result;
        }

        internal static double[,] Transpose(double[,] a)
        {
            var result = new double[a.GetLength(1), a.GetLength(0)];
            for (var i = 0; i < a.GetLength(0); i++) for (var j = 0; j < a.GetLength(1); j++) result[j, i] = a[i, j];
            return result;
        }

        private sealed class Congruence(SemidefiniteBlock block, double[,] r, double[,] rinv, double[] lambda) : Scaling
        {
            private readonly double[,] _rt = Transpose(r);
            private readonly double[,] _rinvT = Transpose(rinv);
            private readonly double[,] _g = Multiply(r, Transpose(r));
            private double[]? _packed;

            internal override double[] Lambda
            {
                get
                {
                    if (_packed is null)
                    {
                        var n = lambda.Length;
                        var d = new double[n, n];
                        for (var i = 0; i < n; i++) d[i, i] = lambda[i];
                        _packed = new double[block.Dim];
                        block.Pack(d, _packed);
                    }
                    return _packed;
                }
            }

            private void Congruent(double[,] left, ReadOnlySpan<double> u, double[,] right, Span<double> result) =>
                block.Pack(Multiply(Multiply(left, block.Unpack(u)), right), result);

            internal override void W(ReadOnlySpan<double> u, Span<double> result) => Congruent(rinv, u, _rinvT, result);
            internal override void WT(ReadOnlySpan<double> u, Span<double> result) => Congruent(_rinvT, u, rinv, result);
            internal override void WinvT(ReadOnlySpan<double> u, Span<double> result) => Congruent(_rt, u, r, result);
            internal override void Hinv(ReadOnlySpan<double> u, Span<double> result) => Congruent(_g, u, _g, result);

            /// <summary>Solves (ΛQ + QΛ)/2 = R entrywise: Qᵢⱼ = 2Rᵢⱼ/(λᵢ + λⱼ).</summary>
            internal override void Divide(ReadOnlySpan<double> rhs, Span<double> result)
            {
                var m = block.Unpack(rhs);
                var n = lambda.Length;
                for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) m[i, j] = 2 * m[i, j] / (lambda[i] + lambda[j]);
                block.Pack(m, result);
            }

            /// <summary>Λ + αΔ ⪰ 0 exactly when I + α Λ^(−1/2) Δ Λ^(−1/2) ⪰ 0, so the step is −1 over the smallest eigenvalue of that matrix when it is negative.</summary>
            internal override double MaxStep(ReadOnlySpan<double> d)
            {
                var m = block.Unpack(d);
                var n = lambda.Length;
                for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) m[i, j] /= Math.Sqrt(lambda[i] * lambda[j]);
                if (Eigen(m) is not { } e) return 0;
                return e.Values[0] < 0 ? -1 / e.Values[0] : double.PositiveInfinity;
            }
        }
    }

    // ---- the embedding -----------------------------------------------------------------------------------------------------------------------------

    private sealed record RunResult(
        ConicOutcome Outcome, ConicStop Stop, double[] Z, double[] Y, double Tau, double Kappa, int Iterations,
        double PrimalResidual, double DualResidual, double GapResidual, double RayResidual, string Detail);

    private static double Dot(ReadOnlySpan<double> a, ReadOnlySpan<double> b)
    {
        var sum = 0.0;
        for (var k = 0; k < a.Length; k++) sum += a[k] * b[k];
        return sum;
    }

    private static double Norm(ReadOnlySpan<double> a) => Math.Sqrt(Dot(a, a));

    private static RunResult Run(StandardForm std, ConicSolverOptions options)
    {
        var (m, n, nf) = (std.M, std.N, std.Nf);
        var a = std.A;
        var x = new double[n];
        var s = new double[n];
        var y = new double[m];
        double tau = 1, kappa = 1;
        foreach (var block in std.Blocks)
        {
            block.Identity(x.AsSpan(block.Offset, block.Dim));
            block.Identity(s.AsSpan(block.Offset, block.Dim));
        }
        var nu = std.Blocks.Sum(static b => b.Degree);
        var normB = Norm(std.B);
        var normC = Norm(std.C);
        var tol = options.Tolerance;
        var mu0 = (Dot(x, s) + tau * kappa) / (nu + 1);
        var bestMu = mu0;
        var sinceProgress = 0;

        var rp = new double[m];
        var rd = new double[n];
        double pres = double.NaN, dres = double.NaN, gapRel = double.NaN;
        for (var iteration = 0; ; iteration++)
        {
            // residuals of the embedding
            for (var i = 0; i < m; i++) rp[i] = Dot(a[i], x) - std.B[i] * tau;
            for (var k = 0; k < n; k++)
            {
                var sum = s[k] - std.C[k] * tau;
                for (var i = 0; i < m; i++) sum += a[i][k] * y[i];
                rd[k] = sum;
            }
            var pobj = Dot(std.C, x);
            var dobj = Dot(std.B, y);
            var rg = pobj - dobj + kappa;
            var mu = (Dot(x.AsSpan(nf), s.AsSpan(nf)) + tau * kappa) / (nu + 1);

            pres = Norm(rp) / tau / (1 + normB);
            dres = Norm(rd) / tau / (1 + normC);
            gapRel = Math.Abs(pobj / tau - dobj / tau) / (1 + Math.Abs(pobj / tau));
            if (pres <= tol && dres <= tol && gapRel <= tol)
                return new(ConicOutcome.Optimal, ConicStop.None, x, y, tau, kappa, iteration, pres, dres, gapRel, double.NaN,
                    $"the relative residuals are {pres:G3} (primal), {dres:G3} (dual) and {gapRel:G3} (gap), all within {tol:G3}");
            if (dobj > 0)
            {
                var aty = new double[n];
                for (var k = 0; k < n; k++) { var sum = s[k]; for (var i = 0; i < m; i++) sum += a[i][k] * y[i]; aty[k] = sum; }
                var residual = Norm(aty) / dobj;
                if (residual <= tol)
                    return new(ConicOutcome.PrimalInfeasible, ConicStop.None, x, y, tau, kappa, iteration, pres, dres, gapRel, residual,
                        $"bᵀy > 0 with ‖Aᵀy + s‖/bᵀy = {residual:G3}, so −y/bᵀy is a certificate of primal infeasibility");
            }
            if (pobj < 0)
            {
                var ax = new double[m];
                for (var i = 0; i < m; i++) ax[i] = Dot(a[i], x);
                var residual = Norm(ax) / -pobj;
                if (residual <= tol)
                    return new(ConicOutcome.DualInfeasible, ConicStop.None, x, y, tau, kappa, iteration, pres, dres, gapRel, residual,
                        $"cᵀx < 0 with ‖Ax‖/|cᵀx| = {residual:G3}, so x/|cᵀx| is a certificate of dual infeasibility");
            }
            if (iteration >= options.MaximumIterations)
                return Stopped(ConicStop.Budget, $"the budget of {options.MaximumIterations} iterations ran out with relative residuals {pres:G3}, {dres:G3} and gap {gapRel:G3}");
            if (mu <= 1e-13 * mu0)
            {
                if (tau <= 1e-6 && kappa <= 1e-6)
                    return Stopped(ConicStop.IllPosed, $"τ = {tau:G3} and κ = {kappa:G3} both tend to 0 as μ falls to {mu:G3}, so the embedding has no solution with τ > 0 or κ > 0; the problem may have a positive duality gap, be weakly infeasible or have an optimum that is not attained");
                return Stopped(ConicStop.Stagnation, $"μ fell to {mu:G3} without meeting the tolerance; the relative residuals are {pres:G3}, {dres:G3} and gap {gapRel:G3}");
            }

            // scaling
            var scalings = new Scaling[std.Blocks.Count];
            for (var b = 0; b < scalings.Length; b++)
            {
                var block = std.Blocks[b];
                if (block.Scale(x.AsSpan(block.Offset, block.Dim), s.AsSpan(block.Offset, block.Dim)) is not { } scaling)
                    return Stopped(ConicStop.Breakdown, $"at iteration {iteration} block {b + 1} left the interior of its cone in floating point, so its scaling could not be formed");
                scalings[b] = scaling;
            }
            var lambda = new double[n];
            foreach (var (block, b) in std.Blocks.Select(static (blk, b) => (blk, b))) scalings[b].Lambda.CopyTo(lambda, block.Offset);

            // H⁻¹ aᵢ on the cone part, the Schur complement M = A_k H⁻¹ A_kᵀ and the saddle matrix [[M, A_f], [A_fᵀ, 0]]
            var ha = new double[m][];
            for (var i = 0; i < m; i++)
            {
                ha[i] = new double[n];
                ApplyHinv(std, scalings, a[i], ha[i]);
            }
            var size = m + nf;
            DenseMatrix? saddle = null;
            DenseMatrix.Lu? lu = null;
            if (size > 0)
            {
                var data = new double[size * size];
                for (var i = 0; i < m; i++)
                {
                    for (var j = 0; j <= i; j++)
                    {
                        var value = Dot(a[i].AsSpan(nf), ha[j].AsSpan(nf));
                        data[i * size + j] = value;
                        data[j * size + i] = value;
                    }
                    for (var t = 0; t < nf; t++)
                    {
                        data[i * size + m + t] = a[i][t];
                        data[(m + t) * size + i] = a[i][t];
                    }
                }
                saddle = new DenseMatrix(size, size, data);
                var factored = saddle.LuDecomposition(LinearTolerance.PrecisionFloor);
                if (factored.Value is null)
                    return Stopped(ConicStop.Breakdown, $"at iteration {iteration} the Newton system was singular in floating point: {factored.Diagnostic}");
                lu = factored.Value;
            }

            double[] SolveSaddle(double[] rhs)
            {
                if (size == 0) return [];
                var solved = lu!.Solve(saddle!, rhs);
                return solved.Value ?? throw new ArithmeticException(solved.Diagnostic ?? "the Newton system could not be solved");
            }

            // the right side for the τ direction: (b + A_k H⁻¹ c_k, c_f)
            var rhs1 = new double[size];
            for (var i = 0; i < m; i++) rhs1[i] = std.B[i] + Dot(ha[i].AsSpan(nf), std.C.AsSpan(nf));
            for (var t = 0; t < nf; t++) rhs1[m + t] = std.C[t];
            double[] sol1;
            try { sol1 = SolveSaddle(rhs1); }
            catch (ArithmeticException ex) { return Stopped(ConicStop.Breakdown, $"at iteration {iteration} the Newton system could not be solved: {ex.Message}"); }
            var dy1 = sol1.AsSpan(0, m).ToArray();
            var dx1 = new double[n];
            for (var t = 0; t < nf; t++) dx1[t] = sol1[m + t];
            {
                var v = new double[n];
                for (var k = nf; k < n; k++) { var sum = -std.C[k]; for (var i = 0; i < m; i++) sum += a[i][k] * dy1[i]; v[k] = sum; }
                ApplyHinv(std, scalings, v, dx1);
            }
            var cdx1 = Dot(std.C, dx1);
            var bdy1 = Dot(std.B, dy1);

            // The reduced system loses accuracy as μ falls, so each direction is refined against the full linear system: the residual of the five
            // equations is solved for again and added, while that makes the residual smaller.
            Direction Newton(double[] r1, double[] r2, double r3, double[] r4, double r5)
            {
                var d = NewtonOnce(r1, r2, r3, r4, r5);
                var (e1, e2, e3, e4, e5, size0) = Residual(d, r1, r2, r3, r4, r5);
                for (var pass = 0; pass < 3 && size0 > 0; pass++)
                {
                    var c = NewtonOnce(e1, e2, e3, e4, e5);
                    var trial = d.Add(c);
                    var next = Residual(trial, r1, r2, r3, r4, r5);
                    if (!(next.Size < 0.5 * size0)) break;
                    (d, e1, e2, e3, e4, e5, size0) = (trial, next.E1, next.E2, next.E3, next.E4, next.E5, next.Size);
                }
                return d;
            }

            (double[] E1, double[] E2, double E3, double[] E4, double E5, double Size) Residual(Direction d, double[] r1, double[] r2, double r3, double[] r4, double r5)
            {
                var e1 = new double[m];
                for (var i = 0; i < m; i++) e1[i] = r1[i] - (Dot(a[i], d.Dx) - std.B[i] * d.Dtau);
                var e2 = new double[n];
                for (var k = 0; k < n; k++)
                {
                    var sum = d.Ds[k] - std.C[k] * d.Dtau;
                    for (var i = 0; i < m; i++) sum += a[i][k] * d.Dy[i];
                    e2[k] = r2[k] - sum;
                }
                var e3 = r3 - (Dot(std.C, d.Dx) - Dot(std.B, d.Dy) + d.Dkappa);
                var e4 = new double[n];
                var sumScaled = new double[n];
                for (var k = nf; k < n; k++) sumScaled[k] = d.Wdx[k] + d.Wds[k];
                foreach (var block in std.Blocks)
                    block.Product(lambda.AsSpan(block.Offset, block.Dim), sumScaled.AsSpan(block.Offset, block.Dim), e4.AsSpan(block.Offset, block.Dim));
                for (var k = nf; k < n; k++) e4[k] = r4[k] - e4[k];
                var e5 = r5 - (kappa * d.Dtau + tau * d.Dkappa);
                var size = Math.Sqrt(Dot(e1, e1) + Dot(e2, e2) + e3 * e3 + Dot(e4, e4) + e5 * e5);
                return (e1, e2, e3, e4, e5, double.IsFinite(size) ? size : double.PositiveInfinity);
            }

            Direction NewtonOnce(double[] r1, double[] r2, double r3, double[] r4, double r5)
            {
                var q4 = new double[n];
                var wq4 = new double[n];
                foreach (var (block, b) in std.Blocks.Select(static (blk, b) => (blk, b)))
                {
                    scalings[b].Divide(r4.AsSpan(block.Offset, block.Dim), q4.AsSpan(block.Offset, block.Dim));
                    scalings[b].WT(q4.AsSpan(block.Offset, block.Dim), wq4.AsSpan(block.Offset, block.Dim));
                }
                var r2k = new double[n];
                for (var k = nf; k < n; k++) r2k[k] = r2[k] - wq4[k];
                var rhs0 = new double[size];
                for (var i = 0; i < m; i++) rhs0[i] = r1[i] + Dot(ha[i].AsSpan(nf), r2k.AsSpan(nf));
                for (var t = 0; t < nf; t++) rhs0[m + t] = r2[t];
                var sol0 = SolveSaddle(rhs0);
                var dy0 = sol0.AsSpan(0, m).ToArray();
                var dx0 = new double[n];
                for (var t = 0; t < nf; t++) dx0[t] = sol0[m + t];
                var v = new double[n];
                for (var k = nf; k < n; k++) { var sum = -r2k[k]; for (var i = 0; i < m; i++) sum += a[i][k] * dy0[i]; v[k] = sum; }
                ApplyHinv(std, scalings, v, dx0);
                var dtau = (r3 - r5 / tau + Dot(std.B, dy0) - Dot(std.C, dx0)) / (cdx1 - bdy1 - kappa / tau);
                var dx = new double[n];
                var dy = new double[m];
                for (var k = 0; k < n; k++) dx[k] = dx0[k] + dtau * dx1[k];
                for (var i = 0; i < m; i++) dy[i] = dy0[i] + dtau * dy1[i];
                var dkappa = (r5 - kappa * dtau) / tau;
                // ds = Wᵀ(q4 − W dx), and the scaled directions W dx and W⁻ᵀ ds for the step and the corrector
                var ds = new double[n];
                var wdx = new double[n];
                var wds = new double[n];
                foreach (var (block, b) in std.Blocks.Select(static (blk, b) => (blk, b)))
                {
                    var span = (block.Offset, block.Dim);
                    scalings[b].W(dx.AsSpan(span.Offset, span.Dim), wdx.AsSpan(span.Offset, span.Dim));
                    var diff = new double[block.Dim];
                    for (var k = 0; k < block.Dim; k++) diff[k] = q4[block.Offset + k] - wdx[block.Offset + k];
                    scalings[b].WT(diff, ds.AsSpan(span.Offset, span.Dim));
                    for (var k = 0; k < block.Dim; k++) wds[block.Offset + k] = diff[k];
                }
                return new(dx, dy, ds, dtau, dkappa, wdx, wds);
            }

            double Step(Direction d)
            {
                var alpha = double.PositiveInfinity;
                foreach (var (block, b) in std.Blocks.Select(static (blk, b) => (blk, b)))
                {
                    alpha = Math.Min(alpha, scalings[b].MaxStep(d.Wdx.AsSpan(block.Offset, block.Dim)));
                    alpha = Math.Min(alpha, scalings[b].MaxStep(d.Wds.AsSpan(block.Offset, block.Dim)));
                }
                if (d.Dtau < 0) alpha = Math.Min(alpha, -tau / d.Dtau);
                if (d.Dkappa < 0) alpha = Math.Min(alpha, -kappa / d.Dkappa);
                return alpha;
            }

            Direction affine, combined;
            try
            {
                var lsq = new double[n];
                foreach (var block in std.Blocks) block.Product(lambda.AsSpan(block.Offset, block.Dim), lambda.AsSpan(block.Offset, block.Dim), lsq.AsSpan(block.Offset, block.Dim));
                var r4a = lsq.Select(static v => -v).ToArray();
                affine = Newton([.. rp.Select(static v => -v)], [.. rd.Select(static v => -v)], -rg, r4a, -tau * kappa);
                var alphaAffine = Math.Min(1, Step(affine));
                var sigma = Math.Pow(1 - alphaAffine, 3);
                var eta = 1 - sigma;
                var r4 = new double[n];
                var e = new double[n];
                var corrector = new double[n];
                foreach (var block in std.Blocks)
                {
                    block.Identity(e.AsSpan(block.Offset, block.Dim));
                    block.Product(affine.Wdx.AsSpan(block.Offset, block.Dim), affine.Wds.AsSpan(block.Offset, block.Dim), corrector.AsSpan(block.Offset, block.Dim));
                }
                for (var k = nf; k < n; k++) r4[k] = -lsq[k] + sigma * mu * e[k] - corrector[k];
                combined = Newton(
                    [.. rp.Select(v => -eta * v)], [.. rd.Select(v => -eta * v)], -eta * rg, r4,
                    -tau * kappa + sigma * mu - affine.Dtau * affine.Dkappa);
            }
            catch (ArithmeticException ex)
            {
                return Stopped(ConicStop.Breakdown, $"at iteration {iteration} the Newton system could not be solved: {ex.Message}");
            }
            var alpha = Math.Min(1, options.StepFraction * Step(combined));
            if (!double.IsFinite(alpha) || alpha <= 0 || combined.Dx.Any(static v => !double.IsFinite(v)) || combined.Dy.Any(static v => !double.IsFinite(v)))
                return Stopped(ConicStop.Breakdown, $"at iteration {iteration} the Newton direction was not finite or allowed no step");
            for (var k = 0; k < n; k++) { x[k] += alpha * combined.Dx[k]; if (k >= nf) s[k] += alpha * combined.Ds[k]; }
            for (var i = 0; i < m; i++) y[i] += alpha * combined.Dy[i];
            tau += alpha * combined.Dtau;
            kappa += alpha * combined.Dkappa;

            if (mu < 0.999 * bestMu) { bestMu = mu; sinceProgress = 0; }
            else if (++sinceProgress >= 10)
                return Stopped(ConicStop.Stagnation, $"μ has not decreased for 10 iterations (μ = {mu:G3}, step {alpha:G3}); the relative residuals are {pres:G3}, {dres:G3} and gap {gapRel:G3}");

            RunResult Stopped(ConicStop stop, string why) =>
                new(ConicOutcome.Inconclusive, stop, x, y, tau, kappa, iteration, pres, dres, gapRel, double.NaN, why);
        }
    }

    private sealed record Direction(double[] Dx, double[] Dy, double[] Ds, double Dtau, double Dkappa, double[] Wdx, double[] Wds)
    {
        internal Direction Add(Direction c) => new(
            Sum(Dx, c.Dx), Sum(Dy, c.Dy), Sum(Ds, c.Ds), Dtau + c.Dtau, Dkappa + c.Dkappa, Sum(Wdx, c.Wdx), Sum(Wds, c.Wds));

        private static double[] Sum(double[] u, double[] v) => [.. u.Select((value, k) => value + v[k])];
    }

    private static void ApplyHinv(StandardForm std, Scaling[] scalings, double[] u, double[] result)
    {
        for (var b = 0; b < scalings.Length; b++)
        {
            var block = std.Blocks[b];
            scalings[b].Hinv(u.AsSpan(block.Offset, block.Dim), result.AsSpan(block.Offset, block.Dim));
        }
    }

    // ---- back to the model ------------------------------------------------------------------------------------------------------------------------

    private static ConicSolution Recover(ConicModel model, Presolved presolved, StandardForm std, RunResult run, List<string> notes)
    {
        var n = model.Variables;
        var m = model.Rows;
        double[] Pad(double[] reduced, double scale)
        {
            var full = new double[m];
            for (var t = 0; t < presolved.Rows.Length; t++) full[presolved.Rows[t]] = reduced[t] * scale;
            return full;
        }
        double[] Slack(double[] y)
        {
            var s = new double[n];
            for (var k = 0; k < n; k++)
            {
                var sum = ToDouble(model.C[k]);
                for (var i = 0; i < m; i++) if (y[i] != 0) sum -= y[i] * ToDouble(model.A[i][k]);
                s[k] = sum;
            }
            return s;
        }
        var allNotes = notes.ToImmutableArray();
        switch (run.Outcome)
        {
            case ConicOutcome.Optimal:
            {
                var x = std.ToModel([.. run.Z.Select(v => v / run.Tau)], n);
                var y = Pad(run.Y, 1 / run.Tau);
                var pobj = Dot(std.C, run.Z) / run.Tau;
                var dobj = Dot(std.B, run.Y) / run.Tau;
                return new(run.Outcome, run.Stop, AmpStatus.Numerical, [.. x], [.. y], [.. Slack(y)], pobj, dobj,
                    run.PrimalResidual, run.DualResidual, run.GapResidual, [], double.NaN, null, run.Iterations, run.Tau, run.Kappa, allNotes, run.Detail);
            }
            case ConicOutcome.PrimalInfeasible:
            {
                var by = Dot(std.B, run.Y);
                var ray = Pad(run.Y, -1 / by);
                return new(run.Outcome, run.Stop, AmpStatus.Numerical, [], [], [], double.NaN, double.NaN,
                    run.PrimalResidual, run.DualResidual, run.GapResidual, [.. ray], run.RayResidual, null, run.Iterations, run.Tau, run.Kappa, allNotes, run.Detail);
            }
            case ConicOutcome.DualInfeasible:
            {
                var cx = Dot(std.C, run.Z);
                var ray = std.ToModel([.. run.Z.Select(v => v / -cx)], n);
                return new(run.Outcome, run.Stop, AmpStatus.Numerical, [], [], [], double.NaN, double.NaN,
                    run.PrimalResidual, run.DualResidual, run.GapResidual, [.. ray], run.RayResidual, null, run.Iterations, run.Tau, run.Kappa, allNotes, run.Detail);
            }
            default:
                return new(run.Outcome, run.Stop, AmpStatus.Numerical, [], [], [], double.NaN, double.NaN,
                    run.PrimalResidual, run.DualResidual, run.GapResidual, [], double.NaN, null, run.Iterations, run.Tau, run.Kappa, allNotes, run.Detail);
        }
    }
}
