using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;
using static VoltaMathEngine.DynamicsControl.DynamicsSupport;

namespace VoltaMathEngine.DynamicsControl;

internal static partial class DynamicsControlOperations
{
    private static DaeSystem DaeInput(FunctionExpression call)
        => DifferentialAlgebraic.Read(call.Arguments[0], call.Arguments[1], call.Arguments[2], call.Arguments[3], call.Arguments[4]);

    private static string DaeEquations(DaeSystem s)
    {
        var differential = s.X.Select((x, i) => $"{x}′ = {VariationalAlgebra.Text(s.F[i])}");
        var algebraic = s.G.Select(g => $"0 = {VariationalAlgebra.Text(g)}");
        return string.Join(", ", differential.Concat(algebraic));
    }

    private static string R(double value) => value.ToString("R", CultureInfo.InvariantCulture);

    private static void DaeIndexNotes(List<string> notes, DaeSystem s, DaeIndex index)
    {
        notes.Add("The index computed is the differentiation index: the least number of differentiations in t after which the derivatives of all unknowns are determined as functions of t and the unknowns. Other notions, such as the perturbation index, can differ from it.");
        if (s.X.Length == 0)
            notes.Add("There are no differential equations. One differentiation of 0 = g determines z′ when g_z is nonsingular, so the differentiation index is 1; some texts call a purely algebraic system index 0. It is a nonlinear system for z at each t.");
        for (var level = 1; level < index.Levels.Count; level++)
            notes.Add($"Differentiated {level} time{(level == 1 ? "" : "s")} along the flow, the constraint becomes 0 = {string.Join(", ", index.Levels[level].Select(VariationalAlgebra.Text))}.");
        if (index.Levels.Count > 1)
            notes.Add($"The constraint does not involve the algebraic variables (g_z is identically zero), so it is a constraint on {string.Join(", ", s.X)} only and the index is at least 2.");
        notes.Add($"The Jacobian in {string.Join(", ", s.Z)} of the last level has determinant {VariationalAlgebra.Text(index.Determinant)}, which is not identically zero, so the index is {index.Index}.");
        if (!index.Decided)
            notes.Add($"{DynamicsControlCodes.Unverified}: a Jacobian entry or determinant could not be decided identically zero or not, so the index rests on a test that was not settled symbolically.");
        if (index.LinearConstantCoefficient)
            notes.Add("The system is linear with constant coefficients, so it is the matrix pencil problem E y′ = A y + b(t); its index can also be read from the pencil.");
        if (index.Index == 2)
            notes.Add($"{DynamicsControlCodes.OrderReduction}: for index 2 the algebraic variables are in general computed to a lower order than the differential ones, and only fixed-step implicit Euler is offered.");
        if (index.Index >= 3)
            notes.Add($"{DynamicsControlCodes.UnsupportedHighIndex}: index {index.Index} systems are not initialized or integrated, because the convergence of the available methods is not established for them.");
    }

    private static SymbolicResult DaeIndexCall(FunctionExpression call)
    {
        var s = DaeInput(call);
        var index = DifferentialAlgebraic.Index(s);
        var notes = new List<string> { $"The answer is the differentiation index of {DaeEquations(s)}." };
        DaeIndexNotes(notes, s, index);
        var status = index.Decided ? ApproximationStatus.Exact : ApproximationStatus.Unverified;
        if (call.Arguments.Length > 5)
        {
            var point = Numbers(call.Arguments[5], "point");
            if (point.Length != s.Names.Length)
                throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"the point must list t, the differential variables and the algebraic variables, {s.Names.Length} numbers in all.");
            var determinant = Compile(index.Determinant, s.Names, "the determinant")(point);
            var scale = Tolerance(point);
            notes.Add(Math.Abs(determinant) <= scale
                ? $"{DynamicsControlCodes.SingularJacobian}: at the point ({string.Join(", ", point.Select(G))}) the determinant is {G(determinant)}, zero within {G(scale)}, so the index is higher there and the result holds only away from such points."
                : $"At the point ({string.Join(", ", point.Select(G))}) the determinant is {G(determinant)}, so the index is {index.Index} along solutions through it.");
        }
        else
            notes.Add("The index can change along a solution; it was computed symbolically, valid wherever the determinant above is nonzero.");
        return Report(DaeIndexName, Ex.Int(index.Index), status, notes);
    }

    private static double Tolerance(double[] scale) => DifferentialAlgebraic.Tolerance(scale);

    private static SymbolicResult DaeInitializationCall(FunctionExpression call)
    {
        var s = DaeInput(call);
        var index = DifferentialAlgebraic.Index(s);
        var t0 = Number(call.Arguments[5], "initial time");
        var x0 = s.X.Length == 0 ? [] : Numbers(call.Arguments[6], "initial differential values");
        var guess = Numbers(call.Arguments[7], "guess");
        if (x0.Length != s.X.Length) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"there must be {s.X.Length} initial differential values.");
        if (guess.Length != s.Z.Length) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"the guess must have {s.Z.Length} entries, one for each algebraic variable.");
        var (z, residuals, iterations) = DifferentialAlgebraic.Initialize(s, index, t0, x0, guess);
        var notes = new List<string>
        {
            $"The answer is {string.Join(", ", s.Z)} at t = {G(t0)}, consistent with {DaeEquations(s)} and the given {string.Join(", ", s.X)}.",
            index.Index == 1
                ? $"The system has index 1, so the differential values are free and the algebraic ones solve 0 = g by Newton's method ({iterations} iterations)."
                : $"The system has index 2, so the differential values must satisfy 0 = g, which they do, and the algebraic ones solve the hidden constraint 0 = {string.Join(", ", index.Levels[^1].Select(VariationalAlgebra.Text))} by Newton's method ({iterations} iterations).",
            $"Largest constraint residual at the result: {G(MaxAbs(residuals))}, within the tolerance {G(Tolerance(z))}.",
            $"Values: {string.Join(", ", s.Z.Select((name, k) => $"{name} = {R(z[k])}"))}.",
        };
        return Report(DaeInitializationName, Vector(z), ApproximationStatus.Numerical, notes);
    }

    private static SymbolicResult DaeIntegrationCall(FunctionExpression call)
    {
        var s = DaeInput(call);
        var index = DifferentialAlgebraic.Index(s);
        var x0 = s.X.Length == 0 ? [] : Numbers(call.Arguments[5], "initial differential values");
        var z0 = Numbers(call.Arguments[6], "initial algebraic values");
        if (x0.Length != s.X.Length || z0.Length != s.Z.Length)
            throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"there must be {s.X.Length} initial differential and {s.Z.Length} initial algebraic values.");
        var end = Number(call.Arguments[7], "end time");
        var h = Number(call.Arguments[8], "step");
        var method = call.Arguments.Length > 9 ? Keyword(call.Arguments[9], "method", "euler", "bdf1", "bdf2", "bdf3", "bdf4", "bdf5") : "bdf2";
        var order = method == "euler" ? 1 : method[3] - '0';
        if (index.Index >= 3)
            throw new DynamicsStop(DynamicsControlCodes.UnsupportedHighIndex, $"the system has index {index.Index}; only index 1, and index 2 by fixed-step implicit Euler, are integrated, because the convergence of the methods is not established beyond that.");
        if (index.Index == 2 && order != 1)
            throw new DynamicsStop(DynamicsControlCodes.UnsupportedHighIndex, "the system has index 2, for which only fixed-step implicit Euler (euler) is offered.");
        double[] point = [0, .. x0, .. z0];
        var tolerance = Tolerance([.. x0, .. z0]);
        foreach (var level in index.Levels)
            foreach (var c in level)
            {
                var value = Compile(c, s.Names, "the constraint")(point);
                if (!(Math.Abs(value) <= tolerance))
                    throw new DynamicsStop(DynamicsControlCodes.InconsistentInitialValues, $"the constraint 0 = {VariationalAlgebra.Text(c)} is {G(value)} at the initial values, beyond the tolerance {G(tolerance)}; daeinit finds consistent algebraic values.");
            }

        var run = DifferentialAlgebraic.Integrate(s, order, 0, x0, z0, end, h);
        var notes = new List<string>
        {
            $"Each row is t, then {string.Join(", ", s.X.Concat(s.Z))}, for {DaeEquations(s)}, at up to 11 grid points spread evenly over [0, {G(end)}].",
            order == 1
                ? $"Implicit Euler with fixed step {G(h)}; each step solves the differential and algebraic equations together by Newton's method with the exact Jacobian."
                : $"Variable-step BDF of order {order} with nominal step {G(h)}: the coefficients are the derivatives at the new node of the Lagrange basis through the last {order + 1} nodes. The first step is implicit Euler{(order >= 3 ? $", and the starting values on the first {order - 1} steps come from constant substeps with the order raised one at a time, so the start does not limit the order" : "")}. Each step solves the full system by Newton's method with the exact Jacobian.",
            $"Index {index.Index} (differentiation index); the initial values satisfy the constraint{(index.Index == 2 ? " and the hidden constraint" : "")} within {G(tolerance)}.",
            $"Largest residual over the steps: {G(run.DifferentialResidual)} in the discretized differential equations and {G(run.AlgebraicResidual)} in the constraints, recomputed at each accepted value. {run.NewtonIterations} Newton iterations in all.",
            $"At t = {G(end)}: {string.Join(", ", s.X.Select((name, k) => $"{name} = {R(run.X[^1][k])}").Concat(s.Z.Select((name, k) => $"{name} = {R(run.Z[^1][k])}")))}.",
        };
        if (Math.Round(end / (h / 4)) <= DifferentialAlgebraic.MaximumSteps)
        {
            var half = DifferentialAlgebraic.Integrate(s, order, 0, x0, z0, end, h / 2);
            var quarter = DifferentialAlgebraic.Integrate(s, order, 0, x0, z0, end, h / 4);
            notes.Add($"Observed orders at t = {G(end)} from the steps h, h/2 and h/4: {ObservedOrder(run.X[^1], half.X[^1], quarter.X[^1], "differential")}; {ObservedOrder(run.Z[^1], half.Z[^1], quarter.Z[^1], "algebraic")}. These are numerical evidence and not a proof of order.");
        }
        if (index.Index == 2)
            notes.Add($"{DynamicsControlCodes.OrderReduction}: for index 2 implicit Euler computes the algebraic variables as difference quotients of the constraint, so they are first order at best and may lose further order; only this fixed-step case is offered.");
        if (index.LinearConstantCoefficient)
            notes.Add("The system is linear with constant coefficients.");
        var rows = SampleRows(run.Times.Length).Select(i => new[] { run.Times[i] }.Concat(run.X[i]).Concat(run.Z[i]).ToArray()).ToArray();
        return Report(DaeIntegrationName, Table(rows), ApproximationStatus.Numerical, notes);
    }

    private static string ObservedOrder(double[] coarse, double[] middle, double[] fine, string kind)
    {
        if (coarse.Length == 0) return $"no {kind} variables";
        var first = MaxAbs(coarse.Zip(middle, static (a, b) => a - b));
        var second = MaxAbs(middle.Zip(fine, static (a, b) => a - b));
        var scale = 1e-13 * (1 + MaxAbs(fine));
        if (first <= scale || second <= scale) return $"{kind} variables not measurable, the runs agree to rounding";
        return $"{kind} variables {G(Math.Log2(first / second))} (differences {G(first)} and {G(second)})";
    }
}
