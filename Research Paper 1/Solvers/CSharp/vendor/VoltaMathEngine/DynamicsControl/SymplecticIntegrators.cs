using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;

namespace VoltaMathEngine.DynamicsControl;

/// <summary>A Hamiltonian H(q, p) with its gradient and Hessian compiled over the names q..., p....</summary>
internal sealed class HamiltonianSystem
{
    internal HamiltonianSystem(ExpressionNode h, string[] q, string[] p)
    {
        Expression = h;
        Q = q;
        P = p;
        string[] names = [.. q, .. p];
        Names = names;
        Energy = DynamicsSupport.Compile(h, names, "the Hamiltonian");
        var gradient = names.Select(v => VariationalAlgebra.Simplify(VariationalAlgebra.D(h, v))).ToArray();
        Gradient = gradient.Select(g => DynamicsSupport.Compile(g, names, "a derivative of the Hamiltonian")).ToArray();
        var hessian = gradient.Select(g => names.Select(v => VariationalAlgebra.Simplify(VariationalAlgebra.D(g, v))).ToArray()).ToArray();
        Hessian = hessian.Select(row => row.Select(e => DynamicsSupport.Compile(e, names, "a second derivative of the Hamiltonian")).ToArray()).ToArray();
        var d = q.Length;
        // Separable when every mixed derivative ∂²H/∂qᵢ∂pⱼ vanishes identically.
        var mixed = Enumerable.Range(0, d).SelectMany(i => Enumerable.Range(0, d).Select(j => VariationalAlgebra.IsIdenticallyZero(hessian[i][d + j]))).ToArray();
        Separable = mixed.All(static m => m == true);
        SeparableUndecided = !Separable && mixed.All(static m => m != false);
        Quadratic = hessian.SelectMany(static row => row).All(e => Ex.FreeSymbols(e).Intersect(names).Any() == false);
    }

    internal ExpressionNode Expression { get; }
    internal string[] Q { get; }
    internal string[] P { get; }
    internal string[] Names { get; }
    internal int D => Q.Length;
    internal Func<double[], double> Energy { get; }
    internal Func<double[], double>[] Gradient { get; }
    internal Func<double[], double>[][] Hessian { get; }
    internal bool Separable { get; }
    internal bool SeparableUndecided { get; }

    /// <summary>True when H is a quadratic polynomial in q and p, so the system is linear and H itself is a quadratic first integral.</summary>
    internal bool Quadratic { get; }

    /// <summary>The vector field y′ = J⁻¹∇H: q′ = H_p, p′ = −H_q.</summary>
    internal double[] Field(double[] y)
    {
        var r = new double[2 * D];
        for (var i = 0; i < D; i++)
        {
            r[i] = Gradient[D + i](y);
            r[D + i] = -Gradient[i](y);
        }
        return r;
    }

    /// <summary>The Jacobian of the vector field, [[H_pq, H_pp], [−H_qq, −H_qp]].</summary>
    internal double[,] FieldJacobian(double[] y)
    {
        var n = 2 * D;
        var m = new double[n, n];
        for (var i = 0; i < D; i++)
            for (var j = 0; j < n; j++)
            {
                m[i, j] = Hessian[D + i][j](y);
                m[D + i, j] = -Hessian[i][j](y);
            }
        return m;
    }
}

internal sealed record SymplecticMethod(string Name, string Title, int Order, bool Symplectic, bool Implicit, double[][]? A = null, double[]? B = null);

internal sealed record SymplecticRun(double[] Times, double[][] States, double[] EnergyErrors, double MaxEnergyError, double FinalEnergyError, int NewtonIterations);

/// <summary>
/// Constant-step one-step methods for Hamiltonian systems: Störmer–Verlet and the two symplectic Euler methods, the implicit midpoint rule and
/// the Gauss collocation methods with 2 and 3 stages, and classical fourth-order Runge–Kutta as the non-symplectic comparison. Implicit stages are
/// solved by Newton's method with the exact Hessian of H.
/// </summary>
internal static class SymplecticIntegrators
{
    internal const long MaximumSteps = 2_000_000;

    private const int MaximumNewtonIterations = 25;

    private static readonly double R3 = Math.Sqrt(3) / 6;

    private static readonly double R15 = Math.Sqrt(15);

    internal static readonly SymplecticMethod[] Methods =
    [
        new("verlet", "Störmer–Verlet", 2, true, false),
        new("eulera", "symplectic Euler A (p implicit, q explicit)", 1, true, true),
        new("eulerb", "symplectic Euler B (q implicit, p explicit)", 1, true, true),
        new("midpoint", "implicit midpoint rule (one-stage Gauss method)", 2, true, true, [[0.5]], [1.0]),
        new("gauss4", "two-stage Gauss collocation method", 4, true, true, [[0.25, 0.25 - R3], [0.25 + R3, 0.25]], [0.5, 0.5]),
        new("gauss6", "three-stage Gauss collocation method", 6, true, true,
            [[5.0 / 36, 2.0 / 9 - R15 / 15, 5.0 / 36 - R15 / 30], [5.0 / 36 + R15 / 24, 2.0 / 9, 5.0 / 36 - R15 / 24], [5.0 / 36 + R15 / 30, 2.0 / 9 + R15 / 15, 5.0 / 36]],
            [5.0 / 18, 4.0 / 9, 5.0 / 18]),
        new("rk4", "classical fourth-order Runge–Kutta", 4, false, false),
    ];

    internal static SymplecticMethod Method(string name) => Methods.Single(m => m.Name == name);

    internal static HamiltonianSystem Read(ExpressionNode h, ExpressionNode q, ExpressionNode p)
    {
        var qs = DynamicsSupport.Variables(q, "position variables");
        var ps = DynamicsSupport.Variables(p, "momentum variables");
        if (qs.Length != ps.Length) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"there are {qs.Length} positions and {ps.Length} momenta; they must pair up.");
        if (qs.Intersect(ps).Any()) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the positions and momenta must be different names.");
        if (qs.Length > 10) throw new DynamicsStop(DynamicsControlCodes.ResourceLimited, "at most 10 degrees of freedom are supported.");
        var free = Ex.FreeSymbols(h).Except(qs).Except(ps).ToArray();
        if (free.Length > 0)
            throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"the Hamiltonian must depend on the positions and momenta only; {string.Join(", ", free)} is not one of them. Time-dependent Hamiltonians are not supported.");
        return new HamiltonianSystem(h, qs, ps);
    }

    internal static void RequireApplicable(HamiltonianSystem s, SymplecticMethod method)
    {
        if (method.Name == "verlet" && !s.Separable)
            throw new DynamicsStop(DynamicsControlCodes.NotSeparable, s.SeparableUndecided
                ? "Störmer–Verlet needs a separable Hamiltonian T(p) + V(q), and the mixed derivatives of this one could not be decided zero; the implicit midpoint rule (midpoint) applies to any Hamiltonian."
                : "Störmer–Verlet needs a separable Hamiltonian T(p) + V(q), and this one has a mixed derivative ∂²H/∂q∂p that is not zero; the implicit midpoint rule (midpoint) applies to any Hamiltonian.");
    }

    /// <summary>One step of the method; the Newton iteration count is added to <paramref name="iterations"/>.</summary>
    internal static double[] Step(HamiltonianSystem s, SymplecticMethod method, double[] y, double h, ref int iterations)
    {
        var d = s.D;
        switch (method.Name)
        {
            case "verlet":
            {
                var z = (double[])y.Clone();
                for (var i = 0; i < d; i++) z[d + i] -= h / 2 * s.Gradient[i](z);
                var half = (double[])z.Clone();
                for (var i = 0; i < d; i++) z[i] += h * s.Gradient[d + i](half);
                var grad = Enumerable.Range(0, d).Select(i => s.Gradient[i](z)).ToArray();
                for (var i = 0; i < d; i++) z[d + i] -= h / 2 * grad[i];
                return z;
            }
            case "eulera":
            {
                // p₁ = p − h H_q(q, p₁), q₁ = q + h H_p(q, p₁).
                var z = (double[])y.Clone();
                Newton(z, d, d, k => z[d + k] - y[d + k] + h * s.Gradient[k](z), (a, b) => (a == b ? 1 : 0) + h * s.Hessian[a][d + b](z), ref iterations);
                var p1 = (double[])z.Clone();
                for (var i = 0; i < d; i++) z[i] = y[i] + h * s.Gradient[d + i](p1);
                return z;
            }
            case "eulerb":
            {
                // q₁ = q + h H_p(q₁, p), p₁ = p − h H_q(q₁, p).
                var z = (double[])y.Clone();
                Newton(z, 0, d, k => z[k] - y[k] - h * s.Gradient[d + k](z), (a, b) => (a == b ? 1 : 0) - h * s.Hessian[d + a][b](z), ref iterations);
                var q1 = (double[])z.Clone();
                for (var i = 0; i < d; i++) z[d + i] = y[d + i] - h * s.Gradient[i](q1);
                return z;
            }
            case "rk4":
            {
                var k1 = s.Field(y);
                var k2 = s.Field(Add(y, k1, h / 2));
                var k3 = s.Field(Add(y, k2, h / 2));
                var k4 = s.Field(Add(y, k3, h));
                return y.Select((v, i) => v + h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i])).ToArray();
            }
            default:
                return Collocation(s, method.A!, method.B!, y, h, ref iterations);
        }
    }

    private static double[] Add(double[] y, double[] k, double c) => y.Select((v, i) => v + c * k[i]).ToArray();

    /// <summary>Newton's method on the block z[offset..offset+count] with residual r(k) and Jacobian j(a, b); z is updated in place.</summary>
    private static void Newton(double[] z, int offset, int count, Func<int, double> r, Func<int, int, double> j, ref int iterations)
    {
        for (var iteration = 1; iteration <= MaximumNewtonIterations; iteration++)
        {
            iterations++;
            var residual = Enumerable.Range(0, count).Select(r).ToArray();
            var jacobian = new double[count, count];
            for (var a = 0; a < count; a++)
                for (var b = 0; b < count; b++)
                    jacobian[a, b] = j(a, b);
            var delta = DynamicsSupport.Solve(jacobian, residual)
                ?? throw new DynamicsStop(DynamicsControlCodes.DidNotConverge, "the Newton matrix of an implicit stage is singular; a smaller step may help.");
            for (var k = 0; k < count; k++) z[offset + k] -= delta[k];
            if (!z.All(double.IsFinite)) break;
            if (DynamicsSupport.MaxAbs(delta) <= 1e-15 * (1 + DynamicsSupport.MaxAbs(z.Skip(offset).Take(count))))
                return;
        }
        throw new DynamicsStop(DynamicsControlCodes.DidNotConverge, $"Newton's method on an implicit stage did not converge within {MaximumNewtonIterations} iterations; a smaller step may help.");
    }

    /// <summary>A Gauss collocation step: stage slopes Kᵢ = f(y + h Σⱼ aᵢⱼ Kⱼ) by Newton's method, then y + h Σ bᵢ Kᵢ.</summary>
    private static double[] Collocation(HamiltonianSystem s, double[][] a, double[] b, double[] y, double h, ref int iterations)
    {
        var n = 2 * s.D;
        var stages = b.Length;
        var size = n * stages;
        var f0 = s.Field(y);
        var k = new double[size];
        for (var i = 0; i < stages; i++) Array.Copy(f0, 0, k, i * n, n);
        double[] Stage(int i)
        {
            var point = (double[])y.Clone();
            for (var j = 0; j < stages; j++)
                for (var c = 0; c < n; c++)
                    point[c] += h * a[i][j] * k[j * n + c];
            return point;
        }
        var converged = false;
        for (var iteration = 1; iteration <= MaximumNewtonIterations; iteration++)
        {
            iterations++;
            var residual = new double[size];
            var jacobian = new double[size, size];
            for (var i = 0; i < stages; i++)
            {
                var point = Stage(i);
                var f = s.Field(point);
                var jf = s.FieldJacobian(point);
                for (var c = 0; c < n; c++)
                {
                    residual[i * n + c] = k[i * n + c] - f[c];
                    for (var j = 0; j < stages; j++)
                        for (var e = 0; e < n; e++)
                            jacobian[i * n + c, j * n + e] = (i == j && c == e ? 1 : 0) - h * a[i][j] * jf[c, e];
                }
            }
            var delta = DynamicsSupport.Solve(jacobian, residual)
                ?? throw new DynamicsStop(DynamicsControlCodes.DidNotConverge, "the Newton matrix of the collocation stages is singular; a smaller step may help.");
            for (var c = 0; c < size; c++) k[c] -= delta[c];
            if (!k.All(double.IsFinite)) break;
            if (DynamicsSupport.MaxAbs(delta) <= 1e-15 * (1 + DynamicsSupport.MaxAbs(k)))
            {
                converged = true;
                break;
            }
        }
        if (!converged) throw new DynamicsStop(DynamicsControlCodes.DidNotConverge, $"Newton's method on the collocation stages did not converge within {MaximumNewtonIterations} iterations; a smaller step may help.");
        var result = (double[])y.Clone();
        for (var i = 0; i < stages; i++)
            for (var c = 0; c < n; c++)
                result[c] += h * b[i] * k[i * n + c];
        return result;
    }

    internal static SymplecticRun Integrate(HamiltonianSystem s, SymplecticMethod method, double[] y0, double h, double end, int keep = 11)
    {
        if (!(h > 0) || !double.IsFinite(h)) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the step must be positive.");
        if (!(end > 0) || !double.IsFinite(end)) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the end time must be positive.");
        var steps = Math.Round(end / h);
        if (steps < 1 || Math.Abs(steps * h - end) > 1e-9 * end) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"the end time {DynamicsSupport.G(end)} must be a whole number of steps {DynamicsSupport.G(h)}; the step is constant, since variable steps are not symplectic in general.");
        if (steps > MaximumSteps) throw new DynamicsStop(DynamicsControlCodes.ResourceLimited, $"the run needs {steps:0} steps and at most {MaximumSteps} are taken.");
        var count = (long)steps;
        var sampled = new SortedSet<long>(Enumerable.Range(0, keep).Select(i => (long)Math.Round(i * count / (double)(keep - 1))));
        var times = new List<double>();
        var states = new List<double[]>();
        var errors = new List<double>();
        var e0 = s.Energy(y0);
        var y = (double[])y0.Clone();
        var (worst, iterations) = (0.0, 0);
        for (long n = 0; n <= count; n++)
        {
            if (n > 0) y = Step(s, method, y, h, ref iterations);
            if (!y.All(double.IsFinite))
                throw new DynamicsStop(DynamicsControlCodes.DidNotConverge, $"the numerical solution left the finite range at t = {DynamicsSupport.G(n * h)}; the step is too large for this problem.");
            var error = s.Energy(y) - e0;
            worst = Math.Max(worst, Math.Abs(error));
            if (sampled.Contains(n))
            {
                times.Add(n * h);
                states.Add((double[])y.Clone());
                errors.Add(error);
            }
        }
        return new([.. times], [.. states], [.. errors], worst, Math.Abs(errors[^1]), iterations);
    }

    /// <summary>The one-step Jacobian by central differences with step 10⁻⁶, its determinant, and the defect ‖MᵀJM − J‖ (max norm).</summary>
    internal static (double[,] M, double Determinant, double Defect) StepJacobian(HamiltonianSystem s, SymplecticMethod method, double[] y, double h)
    {
        const double delta = 1e-6;
        var n = 2 * s.D;
        var m = new double[n, n];
        var iterations = 0;
        for (var j = 0; j < n; j++)
        {
            var plus = (double[])y.Clone();
            var minus = (double[])y.Clone();
            plus[j] += delta;
            minus[j] -= delta;
            var a = Step(s, method, plus, h, ref iterations);
            var b = Step(s, method, minus, h, ref iterations);
            for (var i = 0; i < n; i++) m[i, j] = (a[i] - b[i]) / (2 * delta);
        }
        var determinant = Determinant(m);
        var defect = 0.0;
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                double sum = 0;
                for (var a = 0; a < n; a++)
                    for (var b = 0; b < n; b++)
                        sum += m[a, i] * Symplectic(a, b, s.D) * m[b, j];
                defect = Math.Max(defect, Math.Abs(sum - Symplectic(i, j, s.D)));
            }
        return (m, determinant, defect);
    }

    private static double Symplectic(int a, int b, int d) => b == a + d && a < d ? 1 : a == b + d && b < d ? -1 : 0;

    private static double Determinant(double[,] matrix)
    {
        var n = matrix.GetLength(0);
        var m = (double[,])matrix.Clone();
        var det = 1.0;
        for (var c = 0; c < n; c++)
        {
            var pivot = Enumerable.Range(c, n - c).MaxBy(r => Math.Abs(m[r, c]));
            if (m[pivot, c] == 0) return 0;
            if (pivot != c)
            {
                det = -det;
                for (var k = 0; k < n; k++) (m[c, k], m[pivot, k]) = (m[pivot, k], m[c, k]);
            }
            det *= m[c, c];
            for (var r = c + 1; r < n; r++)
            {
                var factor = m[r, c] / m[c, c];
                for (var k = c; k < n; k++) m[r, k] -= factor * m[c, k];
            }
        }
        return det;
    }

    /// <summary>The spectral radius of the vector field's Jacobian at y: the fastest local rate, used for the large-step warning.</summary>
    internal static double LocalRate(HamiltonianSystem s, double[] y)
    {
        var eigen = DenseSpectral.Eigenvalues(DynamicsSupport.Dense(s.FieldJacobian(y)));
        return eigen.IsOk ? eigen.Value!.Max(static v => v.Magnitude) : double.NaN;
    }
}
