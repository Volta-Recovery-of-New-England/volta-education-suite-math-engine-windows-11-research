using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.DynamicsControl;

/// <summary>A semi-explicit system x′ = f(t, x, z), 0 = g(t, x, z).</summary>
internal sealed record DaeSystem(ExpressionNode[] F, ExpressionNode[] G, string[] X, string[] Z, string T)
{
    internal string[] Names => [T, .. X, .. Z];
}

/// <summary>
/// The differentiation index found along the flow. <see cref="Levels"/> holds g and its successive total derivatives; the last one has a
/// nonsingular Jacobian in z. <see cref="Decided"/> is false when a determinant could not be decided identically zero or not.
/// </summary>
internal sealed record DaeIndex(int Index, IReadOnlyList<ExpressionNode[]> Levels, ExpressionNode Determinant, bool Decided, bool LinearConstantCoefficient);

/// <summary>A run of an implicit method: the grid, the values of x and z on it, and the largest residuals of both kinds of equation.</summary>
internal sealed record DaeRun(double[] Times, double[][] X, double[][] Z, double DifferentialResidual, double AlgebraicResidual, int NewtonIterations);

/// <summary>
/// Semi-explicit differential-algebraic equations: the differentiation index by repeated total differentiation of the constraint and rank tests on
/// its Jacobian in z, consistent initial values by Newton's method on the constraint or the hidden constraint, and integration by implicit Euler
/// and BDF methods with variable-step coefficients. Index 3 and above is refused, and index 2 is integrated only by fixed-step implicit Euler.
/// </summary>
internal static class DifferentialAlgebraic
{
    internal const int MaximumMethodOrder = 5;

    private const int MaximumNewtonIterations = 25;

    internal const long MaximumSteps = 400_000;

    internal static DaeSystem Read(ExpressionNode f, ExpressionNode g, ExpressionNode x, ExpressionNode z, ExpressionNode t)
    {
        var xs = Names(x, "differential variables");
        var zs = Names(z, "algebraic variables");
        var time = DynamicsSupport.Variable(t, "time variable");
        var fs = Entries(f);
        var gs = Entries(g);
        if (fs.Length != xs.Length) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"there are {fs.Length} differential equations for {xs.Length} differential variables.");
        if (zs.Length == 0) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "a differential-algebraic system needs at least one algebraic variable; without one it is an ordinary differential equation.");
        if (gs.Length != zs.Length) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"there are {gs.Length} constraints for {zs.Length} algebraic variables; a semi-explicit system has as many as it has algebraic variables.");
        var all = xs.Concat(zs).Append(time).ToArray();
        if (all.Distinct(StringComparer.Ordinal).Count() != all.Length) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the variables and the time variable must all be different names.");
        if (xs.Length + zs.Length > 12) throw new DynamicsStop(DynamicsControlCodes.ResourceLimited, "at most 12 unknowns are supported.");
        return new(fs, gs, xs, zs, time);
    }

    private static string[] Names(ExpressionNode node, string what)
        => node is FunctionExpression { Name: "vector", Arguments.Length: 0 } ? [] : DynamicsSupport.Variables(node, what);

    private static ExpressionNode[] Entries(ExpressionNode node) => node switch
    {
        FunctionExpression { Name: "vector" } v => [.. v.Arguments],
        MatrixExpression m when m.Rows == 1 || m.Columns == 1 => Enumerable.Range(0, m.Rows * m.Columns).Select(k => m.Rows == 1 ? m[0, k] : m[k, 0]).ToArray(),
        _ => [node],
    };

    // ---- index ------------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The differentiation index along the flow. When the current constraint level does not involve z at all, it is a constraint on t and x only and
    /// is differentiated along x′ = f; when its Jacobian in z is nonsingular, the level count plus one is the index. A Jacobian that is singular
    /// without vanishing is a system outside the Hessenberg form, which is refused.
    /// </summary>
    internal static DaeIndex Index(DaeSystem s)
    {
        var levels = new List<ExpressionNode[]> { s.G.Select(VariationalAlgebra.Simplify).ToArray() };
        var linear = IsLinearConstant(s);
        for (var level = 0; level <= 3; level++)
        {
            var current = levels[^1];
            var jacobian = current.Select(c => s.Z.Select(z => VariationalAlgebra.Simplify(VariationalAlgebra.D(c, z))).ToArray()).ToArray();
            var zeros = jacobian.SelectMany(static row => row).Select(VariationalAlgebra.IsIdenticallyZero).ToArray();
            if (zeros.All(static d => d == true))
            {
                if (level == 3) break;
                if (s.X.Length == 0)
                    throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "a constraint involves neither the algebraic nor the differential variables, so it cannot determine them.");
                // Total derivative along the flow: ∂c/∂t + Σ ∂c/∂xᵢ fᵢ. The level does not involve z, so z′ does not appear.
                levels.Add(current.Select(c => VariationalAlgebra.Simplify(s.X.Select((x, i) => Ex.Mul(VariationalAlgebra.D(c, x), s.F[i]))
                    .Aggregate(VariationalAlgebra.D(c, s.T), Ex.Add))).ToArray());
                continue;
            }
            var determinant = VariationalAlgebra.Simplify(Determinant(jacobian));
            var singular = VariationalAlgebra.IsIdenticallyZero(determinant);
            if (singular == true)
                throw new DynamicsStop(DynamicsControlCodes.UnsupportedHighIndex, level == 0
                    ? "the Jacobian of the constraints in the algebraic variables is singular without vanishing, so the index is above 1 and the system is not in the Hessenberg form whose index can be raised one level at a time."
                    : $"the Jacobian in the algebraic variables of the constraint differentiated {level} time{(level == 1 ? "" : "s")} is singular without vanishing, which is outside the Hessenberg form.");
            return new(level + 1, levels, determinant, singular is not null && zeros.All(static d => d is not null), linear);
        }
        throw new DynamicsStop(DynamicsControlCodes.UnsupportedHighIndex, "the constraint still does not determine the algebraic variables after three differentiations, so the index is 4 or more.");
    }

    private static ExpressionNode Determinant(ExpressionNode[][] m)
    {
        var n = m.Length;
        if (n == 1) return m[0][0];
        if (n > 6) throw new DynamicsStop(DynamicsControlCodes.ResourceLimited, "at most 6 algebraic variables are supported for the symbolic rank test.");
        ExpressionNode sum = Ex.Int(0);
        for (var j = 0; j < n; j++)
        {
            if (Ex.IsZero(m[0][j])) continue;
            var minor = m.Skip(1).Select(row => row.Where((_, k) => k != j).ToArray()).ToArray();
            var term = Ex.Mul(m[0][j], Determinant(minor));
            sum = j % 2 == 0 ? Ex.Add(sum, term) : Ex.Sub(sum, term);
        }
        return sum;
    }

    private static bool IsLinearConstant(DaeSystem s)
    {
        var unknowns = s.X.Concat(s.Z).ToArray();
        foreach (var e in s.F.Concat(s.G))
            foreach (var u in unknowns)
            {
                var d = VariationalAlgebra.Simplify(VariationalAlgebra.D(e, u));
                if (Ex.FreeSymbols(d).Intersect(unknowns.Append(s.T)).Any()) return false;
            }
        return true;
    }

    // ---- consistent initial values --------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Consistent algebraic values at (t0, x0): Newton's method on the level of the constraint whose Jacobian in z is nonsingular, after checking
    /// that x0 satisfies the levels below it (for index 2, the constraint itself).
    /// </summary>
    internal static (double[] Z, double[] LevelResiduals, int Iterations) Initialize(DaeSystem s, DaeIndex index, double t0, double[] x0, double[] guess)
    {
        if (index.Index >= 3)
            throw new DynamicsStop(DynamicsControlCodes.UnsupportedHighIndex, $"the system has index {index.Index}; consistent initialization and integration are offered for index 1 and the Hessenberg index-2 case only.");
        var lowerResiduals = new List<double>();
        for (var level = 0; level < index.Levels.Count - 1; level++)
            foreach (var c in index.Levels[level])
            {
                var value = DynamicsSupport.Compile(c, s.Names, "the constraint")([t0, .. x0, .. guess]);
                lowerResiduals.Add(value);
                if (!(Math.Abs(value) <= Tolerance(x0)))
                    throw new DynamicsStop(DynamicsControlCodes.InconsistentInitialValues, $"the constraint {VariationalAlgebra.Text(c)} = 0 is {DynamicsSupport.G(value)} at the initial differential values, and for index {index.Index} they are not free: they must satisfy it.");
            }
        var top = index.Levels[^1];
        var residual = top.Select(c => DynamicsSupport.Compile(c, s.Names, "the constraint")).ToArray();
        var jacobian = top.Select(c => s.Z.Select(z => DynamicsSupport.Compile(VariationalAlgebra.Simplify(VariationalAlgebra.D(c, z)), s.Names, "the constraint Jacobian")).ToArray()).ToArray();
        var zs = (double[])guess.Clone();
        for (var iteration = 1; iteration <= 50; iteration++)
        {
            double[] point = [t0, .. x0, .. zs];
            var r = residual.Select(f => f(point)).ToArray();
            var j = new double[zs.Length, zs.Length];
            for (var a = 0; a < zs.Length; a++)
                for (var b = 0; b < zs.Length; b++)
                    j[a, b] = jacobian[a][b](point);
            var step = DynamicsSupport.Solve(j, r)
                ?? throw new DynamicsStop(DynamicsControlCodes.SingularJacobian, $"the Jacobian of {(index.Index == 1 ? "the constraint" : "the hidden constraint")} in the algebraic variables is singular at the point reached, so Newton's method cannot continue; try another guess.");
            for (var k = 0; k < zs.Length; k++) zs[k] -= step[k];
            if (!zs.All(double.IsFinite)) break;
            if (DynamicsSupport.MaxAbs(step) <= 1e-14 * (1 + DynamicsSupport.MaxAbs(zs)))
            {
                double[] final = [t0, .. x0, .. zs];
                var finalResidual = residual.Select(f => f(final)).ToArray();
                if (DynamicsSupport.MaxAbs(finalResidual) <= Tolerance(zs)) return (zs, lowerResiduals.Concat(finalResidual).ToArray(), iteration);
                break;
            }
        }
        throw new DynamicsStop(DynamicsControlCodes.InconsistentInitialValues, $"Newton's method on {(index.Index == 1 ? "the constraint" : "the hidden constraint")} did not reach a solution from the guess within 50 iterations, so no consistent algebraic values were found.");
    }

    internal static double Tolerance(double[] scale) => 1e-9 * (1 + DynamicsSupport.MaxAbs(scale));

    // ---- integration ------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Integrates with the BDF method of the given order (1 is implicit Euler) at nominal step h. The coefficients are those of the variable-step
    /// method: the derivative at the new node of the polynomial through the last order + 1 nodes. The first step is implicit Euler; for orders 3 to 5
    /// the starting values on the first order − 1 nominal steps come from constant substeps with the order raised one at a time.
    /// Each step solves the full system by Newton's method with the exact Jacobian.
    /// </summary>
    internal static DaeRun Integrate(DaeSystem s, int order, double t0, double[] x0, double[] z0, double end, double h)
    {
        if (order < 1 || order > MaximumMethodOrder) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the BDF order must be 1 to 5.");
        if (!(h > 0) || !double.IsFinite(h)) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the step must be positive.");
        var span = end - t0;
        if (!(span > 0)) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the end time must be after the initial time.");
        var steps = Math.Round(span / h);
        if (Math.Abs(steps * h - span) > 1e-9 * span) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"the interval length {DynamicsSupport.G(span)} must be a whole number of steps {DynamicsSupport.G(h)}.");
        if (steps > MaximumSteps) throw new DynamicsStop(DynamicsControlCodes.ResourceLimited, $"the run needs {steps:0} steps and at most {MaximumSteps} are taken.");
        var (nx, nz) = (s.X.Length, s.Z.Length);
        var names = s.Names;
        var f = s.F.Select(e => DynamicsSupport.Compile(e, names, "a differential equation")).ToArray();
        var g = s.G.Select(e => DynamicsSupport.Compile(e, names, "a constraint")).ToArray();
        var unknowns = s.X.Concat(s.Z).ToArray();
        var df = s.F.Select(e => unknowns.Select(u => DynamicsSupport.Compile(VariationalAlgebra.Simplify(VariationalAlgebra.D(e, u)), names, "a Jacobian entry")).ToArray()).ToArray();
        var dg = s.G.Select(e => unknowns.Select(u => DynamicsSupport.Compile(VariationalAlgebra.Simplify(VariationalAlgebra.D(e, u)), names, "a Jacobian entry")).ToArray()).ToArray();

        var nodes = new List<double> { t0 };
        var xs = new List<double[]> { (double[])x0.Clone() };
        var zs = new List<double[]> { (double[])z0.Clone() };
        var schedule = new List<(double Time, int Order, bool Prune)>();
        var count = (int)steps;
        var substeps = 1;
        if (order <= 2)
        {
            for (var i = 1; i <= count; i++) schedule.Add((t0 + i * h, Math.Min(order, i), false));
        }
        else
        {
            // Starting values at t0 + h, ..., t0 + (order − 1)h by constant substeps δ = h/N with the order raised by one each substep, so the
            // implicit Euler start contributes about δ² ≤ h^(order+1); the history is then cut back to the nominal nodes and the method runs at
            // constant step h, where the fixed-step BDF of orders 3 to 5 is zero-stable.
            var lead = Math.Min(order - 1, count);
            substeps = (int)Math.Clamp(Math.Ceiling(2 * Math.Pow(Math.Max(1, 1 / h), (order - 1) / 2.0)), 1, 200_000 / lead);
            for (var k = 1; k <= substeps * lead; k++)
                schedule.Add((k % substeps == 0 ? t0 + k / substeps * h : t0 + h * k / substeps, Math.Min(order, k), k == substeps * lead));
            for (var i = lead + 1; i <= count; i++) schedule.Add((t0 + i * h, order, false));
        }
        var (differential, algebraic, iterations) = (0.0, 0.0, 0);
        var n = nx + nz;
        foreach (var (time, q, prune) in schedule)
        {
            // Variable-step BDF: α_j = L_j′(t_new) over the nodes t_new, t_k, t_(k−1), ..., the last q of them.
            var past = Enumerable.Range(0, q).Select(j => nodes.Count - 1 - j).ToArray();
            double[] tau = [time, .. past.Select(k => nodes[k])];
            var alpha = new double[q + 1];
            for (var j = 0; j <= q; j++)
            {
                if (j == 0) { alpha[0] = tau.Skip(1).Sum(ti => 1 / (time - ti)); continue; }
                double num = 1, den = 1;
                for (var i = 0; i <= q; i++)
                {
                    if (i == j) continue;
                    if (i != 0) num *= time - tau[i];
                    den *= tau[j] - tau[i];
                }
                alpha[j] = num / den;
            }
            var history = new double[nx];
            for (var j = 1; j <= q; j++)
                for (var a = 0; a < nx; a++)
                    history[a] += alpha[j] * xs[past[j - 1]][a];
            var u = xs[^1].Concat(zs[^1]).ToArray();
            var converged = false;
            for (var iteration = 1; iteration <= MaximumNewtonIterations; iteration++)
            {
                iterations++;
                double[] point = [time, .. u];
                var r = new double[n];
                var jac = new double[n, n];
                for (var a = 0; a < nx; a++)
                {
                    r[a] = alpha[0] * u[a] + history[a] - f[a](point);
                    for (var b = 0; b < n; b++) jac[a, b] = (a == b ? alpha[0] : 0) - df[a][b](point);
                }
                for (var a = 0; a < nz; a++)
                {
                    r[nx + a] = g[a](point);
                    for (var b = 0; b < n; b++) jac[nx + a, b] = dg[a][b](point);
                }
                var delta = DynamicsSupport.Solve(jac, r)
                    ?? throw new DynamicsStop(DynamicsControlCodes.SingularJacobian, $"the iteration matrix is singular at t = {DynamicsSupport.G(time)}, which usually means the index is higher than assumed there.");
                for (var k = 0; k < n; k++) u[k] -= delta[k];
                if (!u.All(double.IsFinite)) break;
                if (DynamicsSupport.MaxAbs(delta) <= 1e-13 * (1 + DynamicsSupport.MaxAbs(u)))
                {
                    converged = true;
                    break;
                }
            }
            if (!converged)
                throw new DynamicsStop(DynamicsControlCodes.DidNotConverge, $"Newton's method did not converge within {MaximumNewtonIterations} iterations at t = {DynamicsSupport.G(time)}; a smaller step may help.");
            double[] at = [time, .. u];
            for (var a = 0; a < nx; a++) differential = Math.Max(differential, Math.Abs(alpha[0] * u[a] + history[a] - f[a](at)));
            for (var a = 0; a < nz; a++) algebraic = Math.Max(algebraic, Math.Abs(g[a](at)));
            nodes.Add(time);
            xs.Add(u[..nx]);
            zs.Add(u[nx..]);
            if (prune)
            {
                var nominal = Enumerable.Range(0, nodes.Count).Where(k => k % substeps == 0).ToArray();
                (nodes, xs, zs) = (nominal.Select(k => nodes[k]).ToList(), nominal.Select(k => xs[k]).ToList(), nominal.Select(k => zs[k]).ToList());
            }
        }
        // Report the nominal grid only; the starting substeps were dropped from the history.
        var keep = Enumerable.Range(0, nodes.Count).Where(k => k == 0 || Math.Abs((nodes[k] - t0) / h - Math.Round((nodes[k] - t0) / h)) < 1e-9 && Math.Round((nodes[k] - t0) / h) >= 1).ToArray();
        return new(keep.Select(k => nodes[k]).ToArray(), keep.Select(k => xs[k]).ToArray(), keep.Select(k => zs[k]).ToArray(), differential, algebraic, iterations);
    }
}
