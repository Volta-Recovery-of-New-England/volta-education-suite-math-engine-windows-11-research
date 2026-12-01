using System.Collections.Immutable;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Optimization.Nonlinear;

namespace VoltaMathEngine.Optimization.Proximal;

/// <summary>
/// A problem min f(x) + g(z) subject to Ax + Bz = c for ADMM in scaled form, given by its updates: XUpdate(z, u, ρ) minimizes
/// f(x) + (ρ/2)‖Ax + Bz − c + u‖² over x, and ZUpdate(x, u, ρ) minimizes g(z) + (ρ/2)‖Ax + Bz − c + u‖² over z. A, B and Aᵀ are applied as operators.
/// Objective gives f(x) + g(z) for the report.
/// </summary>
internal sealed record AdmmProblem(int XSize, int ZSize, double[] C,
    Func<double[], double[]> ApplyA, Func<double[], double[]> ApplyB, Func<double[], double[]> ApplyATranspose,
    Func<double[], double[], double, double[]> XUpdate, Func<double[], double[], double, double[]> ZUpdate,
    Func<double[], double[], double> Objective);

/// <summary>
/// Options of ADMM. The tolerances are those of Boyd, Parikh, Chu, Peleato and Eckstein, Distributed Optimization and Statistical Learning via the
/// Alternating Direction Method of Multipliers, §3.3.1. With <see cref="Balance"/>, ρ is multiplied by τ when ‖r‖ > μ‖s‖ and divided by τ when
/// ‖s‖ > μ‖r‖ (§3.4.1), and the scaled dual variable u is divided or multiplied by τ to keep y = ρu.
/// </summary>
internal sealed record AdmmOptions(double Rho = 1, double AbsoluteTolerance = 1e-8, double RelativeTolerance = 1e-8, int MaxIterations = 20000,
    bool Balance = true, double Mu = 10, double Tau = 2);

/// <summary>The end of a run: the iterates, the primal residual r = Ax + Bz − c, the dual residual s = ρAᵀB(z_k − z_{k−1}) and their tolerances.</summary>
internal sealed record AdmmResult(NumericalStatus Status, double[] X, double[] Z, double[] U, double Rho, double Objective,
    double PrimalResidual, double DualResidual, double PrimalTolerance, double DualTolerance, int Iterations, int RhoChanges, string Detail);

/// <summary>ADMM in scaled form: x ← XUpdate(z, u, ρ), z ← ZUpdate(x, u, ρ), u ← u + Ax + Bz − c.</summary>
internal static class Admm
{
    internal static AdmmResult Solve(AdmmProblem problem, double[] x0, double[] z0, AdmmOptions? options = null)
    {
        options ??= new();
        var p = problem.C.Length;
        var x = (double[])x0.Clone();
        var z = (double[])z0.Clone();
        var u = new double[p];
        var rho = options.Rho;
        var changes = 0;
        if (!(rho > 0 && double.IsFinite(rho)))
            return new(NumericalStatus.InvalidArgument, x, z, u, rho, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, 0, 0, "ρ must be positive and finite");
        double rNorm = double.NaN, sNorm = double.NaN, ePri = double.NaN, eDual = double.NaN;
        for (var k = 1; k <= options.MaxIterations; k++)
        {
            x = problem.XUpdate(z, u, rho);
            var zPrevious = z;
            z = problem.ZUpdate(x, u, rho);
            var ax = problem.ApplyA(x);
            var bz = problem.ApplyB(z);
            var r = Dense.Add(Dense.Add(ax, bz), problem.C, -1);
            u = Dense.Add(u, r);
            var s = Dense.Scale(problem.ApplyATranspose(problem.ApplyB(Dense.Add(z, zPrevious, -1))), rho);
            rNorm = Dense.Norm(r);
            sNorm = Dense.Norm(s);
            if (!double.IsFinite(rNorm) || !double.IsFinite(sNorm) || x.Any(static v => !double.IsFinite(v)))
                return new(NumericalStatus.NonFinite, x, z, u, rho, double.NaN, rNorm, sNorm, ePri, eDual, k, changes, "an iterate is not finite");
            ePri = Math.Sqrt(p) * options.AbsoluteTolerance + options.RelativeTolerance * Math.Max(Dense.Norm(ax), Math.Max(Dense.Norm(bz), Dense.Norm(problem.C)));
            eDual = Math.Sqrt(problem.XSize) * options.AbsoluteTolerance + options.RelativeTolerance * Dense.Norm(problem.ApplyATranspose(Dense.Scale(u, rho)));
            if (rNorm <= ePri && sNorm <= eDual)
                return new(NumericalStatus.Converged, x, z, u, rho, problem.Objective(x, z), rNorm, sNorm, ePri, eDual, k, changes,
                    $"‖r‖ = {TrustRegion.Format(rNorm)} ≤ {TrustRegion.Format(ePri)} and ‖s‖ = {TrustRegion.Format(sNorm)} ≤ {TrustRegion.Format(eDual)} after {k} iterations");
            if (options.Balance)
            {
                if (rNorm > options.Mu * sNorm) { rho *= options.Tau; u = Dense.Scale(u, 1 / options.Tau); changes++; }
                else if (sNorm > options.Mu * rNorm) { rho /= options.Tau; u = Dense.Scale(u, options.Tau); changes++; }
            }
        }
        return new(NumericalStatus.MaxIterations, x, z, u, rho, problem.Objective(x, z), rNorm, sNorm, ePri, eDual, options.MaxIterations, changes,
            $"the budget of {options.MaxIterations} iterations ran out with ‖r‖ = {TrustRegion.Format(rNorm)} (tolerance {TrustRegion.Format(ePri)}) and ‖s‖ = {TrustRegion.Format(sNorm)} (tolerance {TrustRegion.Format(eDual)})");
    }

    // ---- problems ------------------------------------------------------------------------------------------------------------------------------

    private static double[] Negate(double[] v) => Dense.Scale(v, -1);

    /// <summary>Solves (AᵀA + ρI)x = rhs, refactoring when ρ changes.</summary>
    private sealed class RegularizedSolver(double[][] gram)
    {
        private double rho = double.NaN;
        private double[][]? factor;

        internal double[] Solve(double[] rhs, double newRho)
        {
            if (factor is null || newRho != rho)
            {
                var n = gram.Length;
                var m = Dense.Zero(n, n);
                for (var i = 0; i < n; i++)
                    for (var j = 0; j < n; j++)
                        m[i][j] = gram[i][j] + (i == j ? newRho : 0);
                factor = Dense.Cholesky(m) ?? throw new ProxStop("AᵀA + ρI is not positive definite");
                rho = newRho;
            }
            return Dense.CholeskySolve(factor, rhs);
        }
    }

    private static double[][] Gram(double[][] a)
    {
        var n = a[0].Length;
        var gram = Dense.Zero(n, n);
        foreach (var row in a)
            for (var i = 0; i < n; i++)
                for (var j = 0; j < n; j++)
                    gram[i][j] += row[i] * row[j];
        return gram;
    }

    /// <summary>
    /// The lasso min ½‖Ax − b‖² + λ‖z‖₁ subject to x − z = 0 (Boyd and others, §6.4): x ← (AᵀA + ρI)⁻¹(Aᵀb + ρ(z − u)), z ← S_{λ/ρ}(x + u).
    /// </summary>
    internal static AdmmProblem Lasso(double[][] a, double[] b, double lambda)
    {
        var n = a[0].Length;
        var solver = new RegularizedSolver(Gram(a));
        var atb = Dense.TransposeTimes(a, b);
        return new(n, n, new double[n], static x => x, Negate, static y => y,
            (z, u, rho) => solver.Solve(Dense.Add(atb, Dense.Scale(Dense.Add(z, u, -1), rho)), rho),
            (x, u, rho) => [.. Dense.Add(x, u).Select(v => ProximalRegistry.SoftThreshold(v, lambda / rho))],
            (x, z) => { var r = Dense.Add(Dense.Times(a, x), b, -1); return 0.5 * Dense.Dot(r, r) + lambda * z.Sum(Math.Abs); });
    }

    /// <summary>
    /// Basis pursuit min ‖z‖₁ subject to Ax = b, written as min I_{Ax=b}(x) + ‖z‖₁ subject to x − z = 0 (§6.2): x ← Π(z − u) onto {Ax = b}, which is
    /// v − Aᵀ(AAᵀ)⁻¹(Av − b), and z ← S_{1/ρ}(x + u). A must have full row rank.
    /// </summary>
    internal static AdmmProblem BasisPursuit(double[][] a, double[] b)
    {
        var m = a.Length;
        var n = a[0].Length;
        var aat = Dense.Zero(m, m);
        for (var i = 0; i < m; i++)
            for (var j = 0; j < m; j++)
                aat[i][j] = Dense.Dot(a[i], a[j]);
        var factor = Dense.Cholesky(aat) ?? throw new ProxStop("A does not have full row rank, so AAᵀ is singular");
        double[] Project(double[] v) => Dense.Add(v, Dense.TransposeTimes(a, Dense.CholeskySolve(factor, Dense.Add(Dense.Times(a, v), b, -1))), -1);
        return new(n, n, new double[n], static x => x, Negate, static y => y,
            (z, u, _) => Project(Dense.Add(z, u, -1)),
            (x, u, rho) => [.. Dense.Add(x, u).Select(v => ProximalRegistry.SoftThreshold(v, 1 / rho))],
            (_, z) => z.Sum(Math.Abs));
    }

    /// <summary>
    /// Global consensus min Σᵢ ½‖Aᵢxᵢ − bᵢ‖² + g(z) subject to xᵢ − z = 0 for each block (§7.1): the stacked x has N blocks, B = −[I; ...; I], and
    /// z ← prox_{g/(Nρ)}(mean(xᵢ + uᵢ)).
    /// </summary>
    internal static AdmmProblem Consensus(IReadOnlyList<double[][]> blocks, IReadOnlyList<double[]> rhs, ProxFunction g)
    {
        var count = blocks.Count;
        var n = blocks[0][0].Length;
        var solvers = blocks.Select(block => new RegularizedSolver(Gram(block))).ToArray();
        var atb = blocks.Select((block, i) => Dense.TransposeTimes(block, rhs[i])).ToArray();
        double[] Block(double[] v, int i) => v[(i * n)..((i + 1) * n)];
        double[] Stack(Func<int, double[]> part) => [.. Enumerable.Range(0, count).SelectMany(part)];
        return new(count * n, n, new double[count * n], static x => x, z => Stack(_ => Negate(z)), static y => y,
            (z, u, rho) => Stack(i => solvers[i].Solve(Dense.Add(atb[i], Dense.Scale(Dense.Add(z, Block(u, i), -1), rho)), rho)),
            (x, u, rho) =>
            {
                var mean = Dense.Scale(Enumerable.Range(0, count).Select(i => Dense.Add(Block(x, i), Block(u, i))).Aggregate((s, v) => Dense.Add(s, v)), 1.0 / count);
                return ProximalRegistry.Prox(g, mean, 1 / (count * rho), ProxShape.Vector(n));
            },
            (_, z) => Enumerable.Range(0, count).Sum(i => { var r = Dense.Add(Dense.Times(blocks[i], z), rhs[i], -1); return 0.5 * Dense.Dot(r, r); }) + ProximalRegistry.Value(g, z, ProxShape.Vector(n)));
    }

    /// <summary>
    /// min f(x) + g(z) subject to x − z = 0 with f an expression: the x-update minimizes f(x) + (ρ/2)‖x − z + u‖² by damped Newton steps with the
    /// Hessian from automatic differentiation, shifted when needed so that it is positive definite, and the z-update is prox_{g/ρ}(x + u).
    /// </summary>
    internal static AdmmProblem Split(AdObjective f, ProxFunction g, ProxShape shape)
    {
        var n = f.Dimension;
        double[] XUpdate(double[] z, double[] u, double rho)
        {
            var target = Dense.Add(z, u, -1);
            var x = (double[])target.Clone();
            double Model(double[] point) => (f.Value(point) ?? double.PositiveInfinity) + rho / 2 * Dense.Dot(Dense.Add(point, target, -1), Dense.Add(point, target, -1));
            for (var iteration = 0; iteration < 100; iteration++)
            {
                var point = f.Evaluate(x) ?? throw new ProxStop("f could not be evaluated during the x-update");
                var gradient = Dense.Add(point.Gradient, Dense.Scale(Dense.Add(x, target, -1), rho));
                if (Dense.NormInf(gradient) <= 1e-12 * (1 + Dense.NormInf(point.Gradient) + rho * Dense.NormInf(x))) break;
                var hessian = f.Hessian(x) ?? throw new ProxStop("the Hessian of f could not be evaluated during the x-update");
                double[][]? factor = null;
                for (var shift = 0.0; factor is null; shift = shift == 0 ? 1e-8 * (1 + Dense.Frobenius(hessian)) : shift * 10)
                {
                    var m = Dense.Zero(n, n);
                    for (var i = 0; i < n; i++)
                        for (var j = 0; j < n; j++)
                            m[i][j] = hessian[i][j] + (i == j ? rho + shift : 0);
                    factor = Dense.Cholesky(m);
                    if (shift > 1e12) throw new ProxStop("the Hessian of the x-update could not be made positive definite");
                }
                var step = Dense.Scale(Dense.CholeskySolve(factor, gradient), -1);
                var current = Model(x);
                var alpha = 1.0;
                while (alpha > 1e-12 && !(Model(Dense.Add(x, step, alpha)) <= current + 1e-4 * alpha * Dense.Dot(gradient, step))) alpha /= 2;
                if (alpha <= 1e-12) break;
                x = Dense.Add(x, step, alpha);
            }
            return x;
        }
        return new(n, n, new double[n], static x => x, Negate, static y => y, XUpdate,
            (x, u, rho) => ProximalRegistry.Prox(g, Dense.Add(x, u), 1 / rho, shape),
            (x, z) => (f.Value(x) ?? double.NaN) + ProximalRegistry.Value(g, z, shape));
    }
}
