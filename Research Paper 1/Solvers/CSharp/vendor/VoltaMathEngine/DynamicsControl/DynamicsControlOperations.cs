using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;
using static VoltaMathEngine.DynamicsControl.DynamicsSupport;

namespace VoltaMathEngine.DynamicsControl;

/// <summary>
/// Calculator calls for delay equations, differential-algebraic equations, symplectic integration, optimal control, dynamic programming and Lie
/// symmetry. Every floating-point answer carries its status; observed orders, energy errors and stability decisions from floating-point roots are
/// numerical evidence and never a proof.
/// </summary>
internal static partial class DynamicsControlOperations
{
    internal const string DelayStepsName = "delay-method-of-steps";

    internal const string DelaySolveName = "delay-runge-kutta";

    internal const string DelayRootsName = "delay-characteristic-roots";

    internal const string DelaySystemRootsName = "delay-system-roots";
    internal const string DaeIndexName = "dae-index";
    internal const string DaeInitializationName = "dae-initialization";
    internal const string DaeIntegrationName = "dae-integration";
    internal const string SymplecticName = "symplectic-integration";
    internal const string SymplecticJacobianName = "symplectic-step-jacobian";
    internal const string ModifiedHamiltonianName = "modified-hamiltonian";
    internal const string PmpName = "pontryagin-conditions";
    internal const string PmpSolveName = "pontryagin-shooting";
    internal const string MinimumTimeName = "minimum-time-control";
    internal const string BangBangName = "bang-bang-simulation";

    internal const string LqrName = "linear-quadratic-regulator";

    internal const string HjbCheckName = "hjb-verification";

    internal const string ValueIterationName = "value-iteration";

    internal const string LieCheckName = "lie-symmetry-check";

    internal const string LieSearchName = "lie-symmetry-search";

    internal const string LieSolveName = "lie-symmetry-reduction";

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (DelayStepsName, "Solves the retarded delay equation y′ = F(t, y(t), y(t − τ)) with history φ on [−τ, 0] in closed form by the method of steps up to time T: ddesteps(F, y, t, τ, φ, T), or the same with a separate initial value y(0)", (e, _) => Guard(e, DelayStepsName, "ddesteps", 6, 7, DelayStepsCall)),
        (DelaySolveName, "Integrates the retarded delay equation y′ = F(t, y(t), y(t − τ)) with history φ by a fourth-order delay Runge–Kutta scheme whose step divides τ: ddesolve(F, y, t, τ, φ, T), or the same with a step and a separate initial value y(0)", (e, _) => Guard(e, DelaySolveName, "ddesolve", 6, 8, DelaySolveCall)),
        (DelayRootsName, "The rightmost characteristic root and the stability of y′ = −a y(t − 1) or y′ = −αy − βy(t − τ) from the Lambert W branches: ddeeig(a), or ddeeig(α, β, τ) with an optional largest branch (3 when omitted)", (e, _) => Guard(e, DelayRootsName, "ddeeig", 1, 4, DelayRootsCall)),
        (DelaySystemRootsName, "The characteristic roots of the linear delay system x′ = A0 x + A1 x(t − τ) with real part at least a left edge (−1 when omitted): ddesyseig(A0, A1, τ), or the same with the left edge", (e, _) => Guard(e, DelaySystemRootsName, "ddesyseig", 3, 4, DelaySystemRootsCall)),
        (DaeIndexName, "The differentiation index of the semi-explicit system x′ = f(t, x, z), 0 = g(t, x, z), by repeated differentiation of the constraint and rank tests on its Jacobian in z: daeindex(f, g, x, z, t), or the same with a point vector(t, x..., z...) at which the Jacobian is also evaluated", (e, _) => Guard(e, DaeIndexName, "daeindex", 5, 6, DaeIndexCall)),
        (DaeInitializationName, "Consistent algebraic initial values of x′ = f(t, x, z), 0 = g(t, x, z) at t0 and x0 by Newton's method on the constraint, or on the hidden constraint for index 2: daeinit(f, g, x, z, t, t0, x0, guess)", (e, _) => Guard(e, DaeInitializationName, "daeinit", 8, 8, DaeInitializationCall)),
        (DaeIntegrationName, "Integrates x′ = f(t, x, z), 0 = g(t, x, z) from consistent values at t = 0 to T with step h by BDF (euler, bdf1 to bdf5, bdf2 when omitted): daesolve(f, g, x, z, t, x0, z0, T, h), or the same with a method", (e, _) => Guard(e, DaeIntegrationName, "daesolve", 9, 10, DaeIntegrationCall)),
        (SymplecticName, "Integrates the Hamiltonian system q′ = ∂H/∂p, p′ = −∂H/∂q with constant step h to time T by Störmer–Verlet (verlet, the default), symplectic Euler (eulera, eulerb), the implicit midpoint rule (midpoint), Gauss collocation (gauss4, gauss6) or classical Runge–Kutta (rk4), with the energy error: symplectic(H, q, p, q0, p0, h, T), or the same with a method", (e, _) => Guard(e, SymplecticName, "symplectic", 7, 8, SymplecticCall)),
        (SymplecticJacobianName, "The determinant of the Jacobian of one step of a Hamiltonian integrator, which is 1 for a symplectic method: symplecticjac(H, q, p, q0, p0, h), or the same with a method", (e, _) => Guard(e, SymplecticJacobianName, "symplecticjac", 6, 7, SymplecticJacobianCall)),
        (ModifiedHamiltonianName, "The modified Hamiltonian of a symplectic integrator from backward error analysis, which is not computed: modham(H, q, p, h), or the same with a method", (e, _) => Guard(e, ModifiedHamiltonianName, "modham", 4, 5, ModifiedHamiltonianCall)),
        (PmpName, "The necessary conditions of the minimum principle for x′ = f(x, u) with cost ∫L dt: the Hamiltonian, the adjoint equations and the minimizing control, bang-bang with a switching function when H is affine in u: pmp(L, f, x, u), or the same with control bounds umin and umax", (e, _) => Guard(e, PmpName, "pmp", 4, 7, PmpCall)),
        (PmpSolveName, "An extremal of the minimum principle for x′ = f(x, u), cost ∫L dt over [0, T], from x0 to a final state or with a free end and an optional terminal cost Φ, by shooting on the initial adjoint: pmpsolve(L, f, x, u, x0, xT or free or free(Φ), T or free), or the same with control bounds umin and umax", (e, _) => Guard(e, PmpSolveName, "pmpsolve", 7, 10, PmpSolveCall)),
        (MinimumTimeName, "The minimum time to steer x′ = Ax + Bu from x0 to the origin with |u| ≤ umax (1 when omitted), from the bang-bang extremals of the minimum principle: mintime(A, B, x0), or the same with umax", (e, _) => Guard(e, MinimumTimeName, "mintime", 3, 4, MinimumTimeCall)),
        (BangBangName, "The state at time T of x′ = Ax + Bu under a piecewise-constant control, integrated exactly: bangbang(A, B, x0, controls, switching times, T)", (e, _) => Guard(e, BangBangName, "bangbang", 6, 6, BangBangCall)),
        (LqrName, "The linear-quadratic regulator for x′ = Ax + Bu with cost ∫ xᵀQx + uᵀRu dt: lqr(A, B, Q, R), or the same with an initial state x0 for the optimal cost", (e, _) => Guard(e, LqrName, "lqr", 4, 5, Lqr)),
        (HjbCheckName, "Checks a candidate value function V in the Hamilton–Jacobi–Bellman equation V_t + min_u [L + ∇V · f] = 0 by substitution: hjbcheck(V, L, f, x, u), or the same with a time variable t", (e, _) => Guard(e, HjbCheckName, "hjbcheck", 5, 6, HjbCheck)),
        (ValueIterationName, "Value iteration for x′ = f(x, u) with cost ∫ L dt on a grid of N points over [a, b] with controls in [umin, umax]: valueiter(L, f, x, u, a, b, N, umin, umax), or the same with the number of control samples and a time step", (e, _) => Guard(e, ValueIterationName, "valueiter", 9, 11, ValueIteration)),
        (LieCheckName, "Checks whether X = ξ∂x + η∂y is a point symmetry of y′ = ω(x, y) by the linearized symmetry condition: liecheck(ω, x, y, ξ, η)", (e, _) => Guard(e, LieCheckName, "liecheck", 5, 5, LieCheckCall)),
        (LieSearchName, "Searches for point symmetries of y′ = ω(x, y) with ξ and η polynomial in x and y: liesearch(ω, x, y), or the same with the largest degree (2 when omitted)", (e, _) => Guard(e, LieSearchName, "liesearch", 3, 4, LieSearchCall)),
        (LieSolveName, "Solves y′ = ω(x, y) with a point symmetry X = ξ∂x + η∂y through canonical coordinates and a quadrature: liesolve(ω, x, y, ξ, η)", (e, _) => Guard(e, LieSolveName, "liesolve", 5, 5, LieSolveCall)),
    ];

    private static SymbolicResult Guard(ExpressionNode expression, string operation, string call, int minimum, int maximum, Func<FunctionExpression, SymbolicResult> handler)
    {
        // The arity check comes first so that a call that is not this one always names the call this operation owns.
        if (expression is not FunctionExpression f || f.Name != call || f.Arguments.Length < minimum || f.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {call} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} to {maximum}")} arguments.", operation);
        try { return handler(f); }
        catch (DynamicsStop stop) { return SymbolicResult.Failed(stop.Message, operation); }
        catch (Calculus.Variations.VariationsStop stop)
        {
            var code = stop.Disposition == Calculus.Variations.VariationsDisposition.ResourceLimited ? DynamicsControlCodes.ResourceLimited : DynamicsControlCodes.InvalidArgument;
            return SymbolicResult.Failed($"{code}: {stop.Message}.", operation);
        }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException or IndexOutOfRangeException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    private static SymbolicResult Report(string operation, ExpressionNode answer, ApproximationStatus status, IEnumerable<string> notes)
        => ApproximationOperations.Report(operation, answer, status, notes);

    // ---- lqr ----------------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Lqr(FunctionExpression call)
    {
        var a = Matrix(call.Arguments[0], "A");
        var b = Matrix(call.Arguments[1], "B");
        var q = Matrix(call.Arguments[2], "Q");
        var r = Matrix(call.Arguments[3], "R");
        double[]? x0 = call.Arguments.Length > 4 ? Numbers(call.Arguments[4], "initial state") : null;
        var result = LinearQuadratic.Solve(a, b, q, r, x0);
        var notes = new List<string>
        {
            "The answer is the gain K = R⁻¹BᵀP, with the control u = −Kx.",
            $"P = {Rows(result.P)}, the stabilizing solution of AᵀP + PA − PBR⁻¹BᵀP + Q = 0 ({result.Method}).",
            $"Riccati residual {G(result.Residual)} in the Frobenius norm, recomputed from P.",
            $"Closed-loop eigenvalues of A − BK: {string.Join(", ", result.ClosedLoopEigenvalues.Select(G))}.",
            "Stabilizability of (A, B) and detectability of (A, Q) were checked by the Popov–Belevitch–Hautus rank test.",
        };
        if (result.Cost is { } cost) notes.Add($"Optimal cost x0ᵀPx0 = {G(cost)}.");
        return Report(LqrName, MatrixNode(result.K), ApproximationStatus.Numerical, notes);
    }

    /// <summary>The indices of at most 11 rows spread evenly over a grid of the given length, both ends included; a table shows at most 16 rows.</summary>
    internal static int[] SampleRows(int length)
        => length <= 11 ? Enumerable.Range(0, length).ToArray() : Enumerable.Range(0, 11).Select(i => (int)Math.Round(i * (length - 1) / 10.0)).Distinct().ToArray();

    private static string Rows(double[,] m)
        => "[" + string.Join("; ", Enumerable.Range(0, m.GetLength(0)).Select(i => string.Join(", ", Enumerable.Range(0, m.GetLength(1)).Select(j => G(m[i, j]))))) + "]";

    // ---- hjbcheck and valueiter ----------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult HjbCheck(FunctionExpression call)
    {
        var x = Variables(call.Arguments[3], "state variables");
        var u = Variables(call.Arguments[4], "control variables");
        var t = call.Arguments.Length > 5 ? Variable(call.Arguments[5], "time variable") : null;
        var check = HamiltonJacobiBellman.Check(call.Arguments[0], call.Arguments[1], Items(call.Arguments[2]), x, u, t);
        var notes = new List<string>
        {
            "The answer is the residual " + (t is null ? "" : "V_t + ") + "min_u [L + ∇V · f] with V substituted.",
            $"Minimizing control: {string.Join(", ", u.Select((name, i) => $"{name} = {Calculus.Variations.VariationalAlgebra.Text(check.Minimizer[i])}"))}, {check.MinimizerRoute}.",
        };
        var status = ApproximationStatus.Exact;
        switch (check.Verified)
        {
            case true when check.GlobalMinimizer:
                notes.Add($"Verified: the residual is identically zero. {DynamicsControlCodes.Conditional}: V is then the value function by the verification theorem provided V is bounded below and V(x(t)) tends to its terminal value along the closed loop" + (t is null ? ", which for an infinite horizon is V(x(t)) → 0" : "") + ".");
                break;
            case true:
                status = ApproximationStatus.Conditional;
                notes.Add($"{DynamicsControlCodes.Conditional}: the residual is identically zero for this control, which is the minimum only where the Hessian of the Hamiltonian in u is positive definite.");
                break;
            case false:
                notes.Add($"{DynamicsControlCodes.NotVerified}: the residual is not zero, so V does not solve the equation.");
                break;
            default:
                status = ApproximationStatus.Unverified;
                notes.Add($"{DynamicsControlCodes.NotVerified}: whether the residual is identically zero was not decided.");
                break;
        }
        return Report(HjbCheckName, check.Residual, status, notes);
    }

    private static SymbolicResult ValueIteration(FunctionExpression call)
    {
        if (Items(call.Arguments[2]).Length != 1 || Items(call.Arguments[3]).Length != 1)
            throw new DynamicsStop(DynamicsControlCodes.UnsupportedDimension, "value iteration runs on a grid in one state and one control; more dimensions belong to a partial differential equation solver.");
        var x = Variable(call.Arguments[2], "state variable");
        var u = Variable(call.Arguments[3], "control variable");
        var cost = Compile(call.Arguments[0], [x, u], "the running cost");
        var dynamics = Compile(call.Arguments[1], [x, u], "the dynamics");
        var a = Number(call.Arguments[4], "left end");
        var b = Number(call.Arguments[5], "right end");
        var points = Count(call.Arguments[6], "number of grid points", 3);
        var umin = Number(call.Arguments[7], "lower control bound");
        var umax = Number(call.Arguments[8], "upper control bound");
        var controls = call.Arguments.Length > 9 ? Count(call.Arguments[9], "number of control samples") : 81;
        double? dt = call.Arguments.Length > 10 ? Number(call.Arguments[10], "time step") : null;
        var result = HamiltonJacobiBellman.Iterate((p, q) => cost([p, q]), (p, q) => dynamics([p, q]), a, b, points, umin, umax, controls, dt);
        var notes = new List<string>
        {
            "Each row is x and the grid value function V(x), at 11 grid points spread evenly over the grid.",
            $"{result.Sweeps} sweeps until the largest change was {G(result.FinalChange)}, below 1e-13; time step {G(result.TimeStep)}, {result.Controls} control samples, linear interpolation, next states clipped to [{G(a)}, {G(b)}].",
            "The grid error is first order in the spacing at best, and the clipping at the ends changes the problem near them; the values are numerical, not bounds.",
        };
        return Report(ValueIterationName, Table(SampleRows(result.Grid.Length).Select(i => new[] { result.Grid[i], result.Values[i] }).ToArray()), ApproximationStatus.Numerical, notes);
    }
}
