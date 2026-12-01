using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;
using static VoltaMathEngine.DynamicsControl.DynamicsSupport;

namespace VoltaMathEngine.DynamicsControl;

internal static partial class DynamicsControlOperations
{
    private static readonly string[] SymplecticMethodNames = SymplecticIntegrators.Methods.Select(static m => m.Name).ToArray();

    private static (HamiltonianSystem System, double[] Y0) HamiltonianInput(FunctionExpression call)
    {
        var s = SymplecticIntegrators.Read(call.Arguments[0], call.Arguments[1], call.Arguments[2]);
        var q0 = Numbers(call.Arguments[3], "initial positions");
        var p0 = Numbers(call.Arguments[4], "initial momenta");
        if (q0.Length != s.D || p0.Length != s.D) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"there must be {s.D} initial positions and {s.D} initial momenta.");
        double[] y0 = [.. q0, .. p0];
        if (!double.IsFinite(s.Energy(y0))) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the Hamiltonian is not finite at the initial point.");
        return (s, y0);
    }

    private static SymplecticMethod MethodArgument(FunctionExpression call, int index)
        => SymplecticIntegrators.Method(call.Arguments.Length > index ? Keyword(call.Arguments[index], "method", SymplecticMethodNames) : "verlet");

    private static List<string> InvariantNotes(HamiltonianSystem s, SymplecticMethod method)
    {
        var notes = new List<string>();
        if (method.Symplectic)
        {
            var quadratic = method.A is not null
                ? "every quadratic first integral" + (s.Quadratic ? ", which here includes H itself since H is quadratic" : "")
                : "quadratic first integrals of the form qᵀCp, such as angular momentum";
            notes.Add($"Preserved exactly, up to rounding: the symplectic form (the step is a symplectic map) and {quadratic}.");
            notes.Add(s.Quadratic && method.A is not null
                ? "The energy is a quadratic first integral here, so it is conserved up to rounding."
                : "Preserved approximately: the energy. A symplectic method does not conserve H exactly; by backward error analysis the numerical flow is the exact flow of a modified Hamiltonian system, so for small enough steps the energy error stays of size h^r over times that grow like a negative power of h, and exponentially long times for analytic H.");
            notes.Add($"{DynamicsControlCodes.Unverified}: the bounded energy error is observed over this run only; nothing is asserted beyond the time integrated. The modified Hamiltonian is not computed.");
        }
        else
            notes.Add("Classical Runge–Kutta is not symplectic and preserves no invariant exactly; its energy error typically grows linearly over long times.");
        return notes;
    }

    private static SymbolicResult SymplecticCall(FunctionExpression call)
    {
        var (s, y0) = HamiltonianInput(call);
        var h = Number(call.Arguments[5], "step");
        var end = Number(call.Arguments[6], "end time");
        var method = MethodArgument(call, 7);
        SymplecticIntegrators.RequireApplicable(s, method);
        var run = SymplecticIntegrators.Integrate(s, method, y0, h, end);
        var columns = string.Join(", ", s.Q.Concat(s.P));
        var notes = new List<string>
        {
            $"Each row is t, then {columns}, then H − H(0), for H = {VariationalAlgebra.Text(s.Expression)} with q′ = ∂H/∂p and p′ = −∂H/∂q, at 11 times spread evenly over [0, {G(end)}].",
            $"The {method.Title}, order {method.Order}, with constant step {G(h)} ({Math.Round(end / h):0} steps)." + (method.Implicit ? $" The implicit stages were solved by Newton's method with the exact Hessian of H ({run.NewtonIterations} iterations in all)." : ""),
            $"Energy error: largest |H(yₙ) − H(y₀)| over all steps {R(run.MaxEnergyError)}; at t = {G(end)} it is {R(run.FinalEnergyError)}.",
        };
        notes.AddRange(InvariantNotes(s, method));
        if (!s.Separable && method.Name is "eulera" or "eulerb")
            notes.Add("H is not separable, so this symplectic Euler method is implicit and was solved by Newton's method.");
        var rate = SymplecticIntegrators.LocalRate(s, y0);
        if (double.IsFinite(rate) && h * rate >= 1)
            notes.Add($"{DynamicsControlCodes.LargeStep}: h times the fastest local rate at the start is {G(h * rate)}, not small, so the run is outside the small-step hypothesis and no bounded-energy behavior is claimed. Resonances are not checked automatically.");
        else if (double.IsFinite(rate))
            notes.Add($"h times the fastest local rate at the start is {G(h * rate)}. The small-step hypothesis of the energy statement is not checked along the whole run, and resonances are not checked.");
        var rows = run.Times.Select((t, i) => new[] { t }.Concat(run.States[i]).Append(run.EnergyErrors[i]).ToArray()).ToArray();
        return Report(SymplecticName, Table(rows), ApproximationStatus.Numerical, notes);
    }

    private static SymbolicResult SymplecticJacobianCall(FunctionExpression call)
    {
        var (s, y0) = HamiltonianInput(call);
        var h = Number(call.Arguments[5], "step");
        if (!(h > 0) || !double.IsFinite(h)) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the step must be positive.");
        var method = MethodArgument(call, 6);
        SymplecticIntegrators.RequireApplicable(s, method);
        var (_, determinant, defect) = SymplecticIntegrators.StepJacobian(s, method, y0, h);
        var notes = new List<string>
        {
            $"The answer is the determinant of the Jacobian of one step of the {method.Title} with step {G(h)} from ({string.Join(", ", y0.Select(G))}), for H = {VariationalAlgebra.Text(s.Expression)}.",
            "The Jacobian M was formed by central differences with step 10⁻⁶, so its entries carry finite-difference noise of about 10⁻¹⁰.",
            $"det M − 1 = {G(determinant - 1)}; largest entry of MᵀJM − J = {G(defect)}. A symplectic map has MᵀJM = J and so det M = 1; in one degree of freedom the two conditions coincide.",
            method.Symplectic
                ? "The method is symplectic, so the departure from 1 is finite-difference noise."
                : "Classical Runge–Kutta is not symplectic, so a departure from 1 well above the finite-difference noise is expected.",
        };
        return Report(SymplecticJacobianName, Num(determinant), ApproximationStatus.Numerical, notes);
    }

    private static SymbolicResult ModifiedHamiltonianCall(FunctionExpression call)
    {
        var s = SymplecticIntegrators.Read(call.Arguments[0], call.Arguments[1], call.Arguments[2]);
        Number(call.Arguments[3], "step");
        var method = MethodArgument(call, 4);
        throw new DynamicsStop(DynamicsControlCodes.UnsupportedModifiedHamiltonian, $"the modified Hamiltonian of the {method.Title} for H = {VariationalAlgebra.Text(s.Expression)} is not computed; its existence and the energy statements it gives come from backward error analysis, and the energy behavior is shown by integration with symplectic instead.");
    }
}
