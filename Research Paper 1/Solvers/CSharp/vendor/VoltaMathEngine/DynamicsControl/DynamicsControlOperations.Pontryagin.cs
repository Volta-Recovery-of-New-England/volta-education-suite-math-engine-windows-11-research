using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;
using static VoltaMathEngine.DynamicsControl.DynamicsSupport;

namespace VoltaMathEngine.DynamicsControl;

internal static partial class DynamicsControlOperations
{
    private const string NecessaryConditionNote = DynamicsControlCodes.NecessaryCondition + ": the minimum principle is a necessary condition for optimality. Its extremals are candidates, and nothing here proves that one is optimal.";

    /// <summary>Reads optional control bounds at the given positions and refuses state constraints at the position after them.</summary>
    private static (double? Min, double? Max) ControlBounds(FunctionExpression call, int first, string[] states)
    {
        if (call.Arguments.Length > first + 2)
            throw new DynamicsStop(DynamicsControlCodes.UnsupportedStateConstraints, $"the path constraint {VariationalAlgebra.Text(call.Arguments[first + 2])} ≤ 0 on the state needs multipliers that are measures, and state constraints are not supported.");
        if (call.Arguments.Length <= first) return (null, null);
        if (call.Arguments.Length == first + 1) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "give both control bounds umin and umax, or neither.");
        foreach (var bound in call.Arguments.Skip(first).Take(2))
            if (states.Any(s => Ex.Mentions(bound, s)))
                throw new DynamicsStop(DynamicsControlCodes.UnsupportedStateConstraints, $"the control bound {VariationalAlgebra.Text(bound)} depends on the state, which makes it a mixed state and control constraint; only constant bounds are supported.");
        return (Number(call.Arguments[first], "lower control bound"), Number(call.Arguments[first + 1], "upper control bound"));
    }

    private static PmpConditions PmpInput(FunctionExpression call, int boundsAt)
    {
        var states = Variables(call.Arguments[2], "state variables");
        var (lo, hi) = ControlBounds(call, boundsAt, states);
        return Pontryagin.Conditions(call.Arguments[0], call.Arguments[1], call.Arguments[2], call.Arguments[3], lo, hi);
    }

    private static List<string> PmpNotes(PmpConditions c)
    {
        var notes = new List<string>
        {
            $"Hamiltonian H = L + λᵀf = {VariationalAlgebra.Text(c.Hamiltonian)}, in the cost form: minimize ∫L dt. The maximization form of Evans follows with r = −L.",
            $"State equations: {string.Join(", ", c.X.Select((x, i) => $"{x}′ = {VariationalAlgebra.Text(c.F[i])}"))}. Adjoint equations λ′ = −∂H/∂x: {string.Join(", ", c.Lambda.Select((l, i) => $"{l}′ = {VariationalAlgebra.Text(c.Adjoint[i])}"))}.",
            c.Route,
        };
        if (c.Kind == ControlLawKind.BangBang)
            notes.Add($"Switching function σ = {VariationalAlgebra.Text(c.Switching!)}: u = {G(c.Umin!.Value)} where σ > 0 and u = {G(c.Umax!.Value)} where σ < 0.");
        else
            notes.Add($"Control law: {c.U} = {VariationalAlgebra.Text(c.Control!)}" + (c.Kind == ControlLawKind.Saturated ? $", clipped to [{G(c.Umin!.Value)}, {G(c.Umax!.Value)}]." : "."));
        notes.Add("Since the problem is autonomous, H is constant along an extremal. With fixed end states the boundary-value problem fixes x(0) and x(T); with a free end and no terminal cost, λ(T) = 0; with a free final time, H = 0 as well.");
        notes.Add(NecessaryConditionNote);
        return notes;
    }

    private static SymbolicResult PmpCall(FunctionExpression call)
    {
        var c = PmpInput(call, 4);
        var answer = c.Kind == ControlLawKind.BangBang ? c.Switching! : c.Control!;
        var notes = new List<string>
        {
            c.Kind == ControlLawKind.BangBang
                ? $"The answer is the switching function σ; the control is bang-bang, set by the sign of σ."
                : $"The answer is the control {c.U} that minimizes H, as a function of the state and the adjoint{(c.Kind == ControlLawKind.Saturated ? ", before clipping to the bounds" : "")}.",
        };
        notes.AddRange(PmpNotes(c));
        return Report(PmpName, answer, c.GlobalMinimizer ? ApproximationStatus.Exact : ApproximationStatus.Unverified, notes);
    }

    private static SymbolicResult PmpSolveCall(FunctionExpression call)
    {
        var c = PmpInput(call, 7);
        var n = c.X.Length;
        var x0 = Numbers(call.Arguments[4], "initial state");
        if (x0.Length != n) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"the initial state must have {n} entries.");
        double[]? target = null;
        ExpressionNode? terminalCost = null;
        if (call.Arguments[5] is FunctionExpression { Name: "free", Arguments.Length: 1 } withCost)
            terminalCost = withCost.Arguments[0];
        else if (!IsKeyword(call.Arguments[5], "free"))
        {
            target = Numbers(call.Arguments[5], "final state");
            if (target.Length != n) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"the final state must have {n} entries, or be free.");
        }
        double? fixedEnd = IsKeyword(call.Arguments[6], "free") ? null : Number(call.Arguments[6], "final time");
        var extremals = Pontryagin.Shoot(c, x0, target, terminalCost, fixedEnd);
        var best = extremals[0];
        var end = best.Time;
        var condition = target is null
            ? terminalCost is null ? "free-end condition λ(T) = 0" : $"free-end condition λ(T) = ∇Φ(x(T)) for the terminal cost Φ = {VariationalAlgebra.Text(terminalCost)}"
            : "terminal condition x(T) = " + string.Join(", ", target.Select(G));
        var costLabel = terminalCost is null ? "cost ∫L dt" : "cost ∫L dt + Φ(x(T))";
        var notes = new List<string>
        {
            $"Each row is t, then {string.Join(", ", c.X)}, then {c.U}, along the extremal of least cost found, at 11 times over [0, {G(end)}].",
            $"Shooting on λ(0){(fixedEnd is null ? " and T" : "")}: the state and adjoint equations with the minimizing control were integrated by classical Runge–Kutta with {Pontryagin.ShootingSteps} steps, and Newton's method met the {condition}{(fixedEnd is null ? " and the free-time condition H = 0" : "")} to {G(best.TerminalError)}." + (best.Continued ? " Direct shooting failed from every start, and the extremal was reached by continuation from an easier problem in 8 stages." : ""),
            $"λ(0) = ({string.Join(", ", best.Lambda0.Select(v => R(v)))}); {costLabel} = {R(best.Cost)}" + (best.CoarseCost is { } coarse ? $"; with half the steps it is {R(coarse)}, a difference of {G(Math.Abs(best.Cost - coarse))}." : "."),
            $"Check: H varies by {G(best.HamiltonianVariation)} along the extremal, where the minimum principle makes it constant{(fixedEnd is null ? ", and equal to 0 since T is free" : "")}.",
        };
        if (fixedEnd is null)
            notes.Insert(1, $"The final time is free; the extremal found has T = {R(end)}.");
        if (c.Kind == ControlLawKind.BangBang)
            notes.Add($"The control switches {best.Switches} time{(best.Switches == 1 ? "" : "s")} between {G(c.Umin!.Value)} and {G(c.Umax!.Value)}. Each switch is located inside its step by root finding on σ, so every constant piece is integrated to fourth order.");
        if (c.Kind == ControlLawKind.Saturated && !best.BoundActive)
            notes.Add("The control bounds are never active along this extremal, so it satisfies the unconstrained stationarity condition throughout.");
        if (extremals.Count > 1)
            notes.Add($"{extremals.Count} extremals were found, with costs {string.Join(", ", extremals.Select(e => G(e.Cost)))}{(fixedEnd is null ? $" and final times {string.Join(", ", extremals.Select(e => G(e.Time)))}" : "")}; the cheapest is shown. Other extremals may exist, and none is asserted to be globally optimal.");
        notes.AddRange(PmpNotes(c));
        var rows = best.Times.Select((t, i) => new[] { t }.Concat(best.States[i]).Append(best.Controls[i]).ToArray()).ToArray();
        return Report(PmpSolveName, Table(rows), ApproximationStatus.Numerical, notes);
    }

    private static (double[,] A, double[,] B, double[] X0) LinearSystem(FunctionExpression call)
    {
        var a = Matrix(call.Arguments[0], "A");
        var b = Matrix(call.Arguments[1], "B");
        var n = a.GetLength(0);
        if (a.GetLength(1) != n) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "A must be square.");
        if (b.GetLength(0) != n) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"B must have {n} rows.");
        if (b.GetLength(1) != 1) throw new DynamicsStop(DynamicsControlCodes.ResourceLimited, "one scalar control is supported, so B must be a single column.");
        if (n > 4) throw new DynamicsStop(DynamicsControlCodes.ResourceLimited, "at most 4 states are supported.");
        var x0 = Numbers(call.Arguments[2], "initial state");
        if (x0.Length != n) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"the initial state must have {n} entries.");
        return (a, b, x0);
    }

    private static SymbolicResult MinimumTimeCall(FunctionExpression call)
    {
        var (a, b, x0) = LinearSystem(call);
        var umax = call.Arguments.Length > 3 ? Number(call.Arguments[3], "control bound") : 1;
        if (!(umax > 0)) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the control bound must be positive.");
        if (!Pontryagin.Controllable(a, b))
            throw new DynamicsStop(DynamicsControlCodes.UnsupportedSingularArc, "(A, B) is not controllable, so for some adjoint the switching function λᵀe^(−At)B vanishes identically and the minimum condition gives no control; the origin may also be unreachable.");
        if (x0.All(static v => v == 0))
            return Report(MinimumTimeName, Ex.Int(0), ApproximationStatus.Exact, ["The initial state is the origin, so the minimum time is 0."]);
        var extremals = Pontryagin.MinimumTime(a, b, x0, umax);
        if (extremals.Count == 0)
            throw new DynamicsStop(DynamicsControlCodes.DidNotConverge, "shooting on λ(0) and T found no normal or abnormal extremal reaching the origin; with a bounded control the origin may be unreachable from this state.");
        var best = extremals[0];
        var pieces = new List<string>();
        var t = 0.0;
        for (var k = 0; k < best.Controls.Length; k++)
        {
            var next = k < best.SwitchTimes.Length ? best.SwitchTimes[k] : best.Time;
            pieces.Add($"u = {G(best.Controls[k])} on [{G(t)}, {G(next)}]");
            t = next;
        }
        var notes = new List<string>
        {
            $"The answer is the final time T of the extremal that reaches the origin soonest, for x′ = Ax + Bu with |u| ≤ {G(umax)} from ({string.Join(", ", x0.Select(G))}).",
            $"The control is bang-bang, u = −{G(umax)} sign(σ) with switching function σ(t) = λ(t)ᵀB and λ(t) = e^(−Aᵀt)λ(0): {string.Join(", then ", pieces)}, with {best.SwitchTimes.Length} switch{(best.SwitchTimes.Length == 1 ? "" : "es")}" + (best.SwitchTimes.Length > 0 ? $" at t = {string.Join(", ", best.SwitchTimes.Select(s => R(s)))}." : "."),
            $"T = {R(best.Time)}; λ(0) = ({string.Join(", ", best.Lambda0.Select(G))}), normalized to length 1, and the multiplier of the cost from the free-time condition H = 0 is λ_0 = {G(best.CostMultiplier)}.",
            $"Verified by exact simulation with matrix exponentials: the state at T is within {G(best.TerminalError)} of the origin, and H = λ_0 + λᵀ(Ax + Bu) stays within {G(best.HamiltonianVariation)} of 0.",
        };
        if (best.Abnormal)
            notes.Add($"{DynamicsControlCodes.AbnormalExtremal}: the multiplier of the cost is zero, so the conditions hold without the cost and do not single out a time-optimal control.");
        if (extremals.Count > 1)
            notes.Add($"Other extremals reach the origin at T = {string.Join(", ", extremals.Skip(1).Select(e => G(e.Time)))}; they are later, so they are not time-optimal.");
        notes.Add(NecessaryConditionNote);
        return Report(MinimumTimeName, Num(best.Time), ApproximationStatus.Numerical, notes);
    }

    private static SymbolicResult BangBangCall(FunctionExpression call)
    {
        var (a, b, x0) = LinearSystem(call);
        var controls = Numbers(call.Arguments[3], "control values");
        var switches = call.Arguments[4] is FunctionExpression { Name: "vector", Arguments.Length: 0 } ? [] : Numbers(call.Arguments[4], "switching times");
        var end = Number(call.Arguments[5], "final time");
        if (controls.Length != switches.Length + 1) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "there must be one more control value than switching times.");
        if (!(end >= 0)) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the final time must be nonnegative.");
        for (var k = 0; k < switches.Length; k++)
            if (!(switches[k] > (k == 0 ? 0 : switches[k - 1])) || switches[k] > end)
                throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the switching times must increase strictly within (0, T].");
        var x = Pontryagin.Simulate(a, b, x0, controls, switches, end);
        var notes = new List<string>
        {
            $"The answer is the state at t = {G(end)} of x′ = Ax + Bu from ({string.Join(", ", x0.Select(G))}) with u = {string.Join(", then ", controls.Select(G))}" + (switches.Length > 0 ? $", switching at t = {string.Join(", ", switches.Select(G))}." : "."),
            "Each constant piece is integrated exactly by the exponential of the augmented matrix [[A, Bu], [0, 0]].",
            $"State: {string.Join(", ", x.Select(v => R(v)))}.",
        };
        return Report(BangBangName, Vector(x), ApproximationStatus.Numerical, notes);
    }
}
