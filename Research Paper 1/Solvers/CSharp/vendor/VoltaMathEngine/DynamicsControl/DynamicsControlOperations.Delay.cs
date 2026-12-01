using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;
using static VoltaMathEngine.DynamicsControl.DynamicsSupport;

namespace VoltaMathEngine.DynamicsControl;

internal static partial class DynamicsControlOperations
{
    private static DelayProblem DelayInput(FunctionExpression call, ExpressionNode? start)
    {
        var y = Variable(call.Arguments[1], "unknown");
        var t = Variable(call.Arguments[2], "time variable");
        return DelayEquations.Read(call.Arguments[0], y, t, call.Arguments[3], call.Arguments[4], start);
    }

    private static string Equation(DelayProblem p)
    {
        var shown = Ex.Substitute(p.Rhs, DelayEquations.LagName, Ex.Fn(p.Y, Ex.Sub(Ex.Sym(p.T), p.TauNode)));
        return $"{p.Y}′ = {VariationalAlgebra.Text(shown)}";
    }

    private static void DelayCommonNotes(List<string> notes, DelayProblem p, double end)
    {
        if (!p.HasLag) notes.Add($"The right side has no delayed term, so this is an ordinary differential equation and the history matters only through {p.Y}(0).");
        var points = Enumerable.Range(0, (int)Math.Floor(end / p.Tau + 1e-12) + 1).Select(n => G(n * p.Tau));
        notes.Add($"Breaking points t = {string.Join(", ", points)}: the solution is in general only continuous at 0 and gains one derivative of smoothness at each later multiple of τ = {G(p.Tau)}.");
        if (p.Start is not null)
            notes.Add($"{DynamicsControlCodes.DiscontinuousHistory}: {p.Y}(0) = {VariationalAlgebra.Text(p.Start)} is given apart from the history, so {p.Y} may jump at t = 0; the history is used on [−τ, 0) and the given value from t = 0 on.");
    }

    private static SymbolicResult DelayStepsCall(FunctionExpression call)
    {
        var start = call.Arguments.Length > 6 ? call.Arguments[6] : null;
        var p = DelayInput(call, start);
        var result = DelayEquations.Steps(p, call.Arguments[5]);
        var end = Number(call.Arguments[5], "end time");
        var notes = new List<string>
        {
            $"Each row is an interval [a, b] and the solution of {Equation(p)} on it, with history {p.Y} = {VariationalAlgebra.Text(p.History)} on [−τ, 0]. On each interval the delayed term is the previous piece shifted by τ, so the piece solves an ordinary equation exactly (the method of steps).",
        };
        DelayCommonNotes(notes, p, end);
        notes.Add($"{p.Y}({G(end)}) = {VariationalAlgebra.Text(result.EndValue)}" + (NumericalOperations.TryConstant(result.EndValue, out var value) ? $" ≈ {G(value)}." : "."));
        if (result.SlopeJumps == true)
            notes.Add($"The derivative jumps at t = 0 from {VariationalAlgebra.Text(result.HistorySlope)} (the history) to {VariationalAlgebra.Text(result.SolutionSlope)} (the equation).");
        else if (result.SlopeJumps == false)
            notes.Add("The history slope at t = 0 equals the slope the equation gives there, so the derivative does not jump at 0.");
        var status = ApproximationStatus.Exact;
        if (result.Pieces.All(static piece => piece.Verified == true))
            notes.Add("Verified: every piece satisfies the equation identically on its interval and takes the previous value at its left end.");
        else
        {
            status = ApproximationStatus.Unverified;
            var failed = result.Pieces.Where(static piece => piece.Verified != true).Select(piece => $"[{VariationalAlgebra.Text(piece.Start)}, {VariationalAlgebra.Text(piece.End)}]");
            notes.Add($"{DynamicsControlCodes.Unverified}: the pieces on {string.Join(", ", failed)} were not confirmed by substitution.");
        }
        var entries = result.Pieces.SelectMany(static piece => new[] { piece.Start, piece.End, piece.Piece });
        return Report(DelayStepsName, new MatrixExpression(result.Pieces.Count, 3, entries), status, notes);
    }

    private static SymbolicResult DelaySolveCall(FunctionExpression call)
    {
        var start = call.Arguments.Length > 7 ? call.Arguments[7] : null;
        var p = DelayInput(call, start);
        var end = Number(call.Arguments[5], "end time");
        var step = call.Arguments.Length > 6 ? Number(call.Arguments[6], "step") : p.Tau / Math.Ceiling(p.Tau / 1e-3 - 1e-9);
        var f = Compile(p.Rhs, [p.T, p.Y, DelayEquations.LagName], "the right side");
        var history = Compile(p.History, [p.T], "the history");
        var initial = start is null ? history([0]) : Number(start, "initial value");
        if (!double.IsFinite(initial)) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the history is not finite at t = 0.");
        var run = DelayEquations.Integrate((t, y, lag) => f([t, y, lag]), s => history([s]), initial, p.Tau, end, step);
        var final = run.Values[^1];
        var notes = new List<string>
        {
            $"Each row is t and {p.Y}(t) for {Equation(p)} with history {p.Y} = {VariationalAlgebra.Text(p.History)}, at 11 grid points spread evenly over [0, {G(end)}].",
            $"Classical fourth-order Runge–Kutta with step {G(run.Step)}, which divides τ, so the delayed argument of the first and last stage is a grid point; at half steps the delayed value is the cubic Hermite interpolant of the stored values and slopes, which keeps the scheme fourth order, and in the history it is φ itself.",
        };
        DelayCommonNotes(notes, p, end);
        notes.Add($"{p.Y}({G(end)}) ≈ {final.ToString("R", System.Globalization.CultureInfo.InvariantCulture)}.");
        if (run.Coarse is { } coarse)
            notes.Add($"With twice the step the value is {coarse.ToString("R", System.Globalization.CultureInfo.InvariantCulture)}; for a fourth-order scheme the error of the reported value is about |difference|/15 = {G(Math.Abs(final - coarse) / 15)}. This is an estimate, not a bound.");
        var rows = SampleRows(run.Times.Length).Select(i => new[] { run.Times[i], run.Values[i] }).ToArray();
        return Report(DelaySolveName, Table(rows), ApproximationStatus.Numerical, notes);
    }

    private static SymbolicResult DelayRootsCall(FunctionExpression call)
    {
        if (call.Arguments.Length == 2)
            throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "ddeeig takes a for y′ = −a y(t − 1), or α, β and τ for y′ = −αy − βy(t − τ), with an optional largest branch.");
        var single = call.Arguments.Length == 1;
        var (alpha, beta, tau) = single ? (0.0, Number(call.Arguments[0], "coefficient a"), 1.0)
            : (Number(call.Arguments[0], "coefficient α"), Number(call.Arguments[1], "coefficient β"), Number(call.Arguments[2], "delay τ"));
        var branches = call.Arguments.Length > 3 ? Count(call.Arguments[3], "largest branch", 0) : 3;
        if (branches > 1000) throw new DynamicsStop(DynamicsControlCodes.ResourceLimited, "at most 1000 branches on each side are searched.");
        var spectrum = DelayEquations.Characteristic(alpha, beta, tau, branches);
        var right = spectrum.Rightmost;
        var equation = single ? $"y′ = −{G(beta)} y(t − 1), with characteristic equation λ + a e^(−λ) = 0, so λ = W_k(−a)"
            : $"y′ = −{G(alpha)} y − {G(beta)} y(t − {G(tau)}), with characteristic equation λ + α + βe^(−λτ) = 0, so λ = W_k(−βτe^(ατ))/τ − α";
        var notes = new List<string>
        {
            $"The answer is the rightmost characteristic root of {equation}.",
            $"It lies on branch k = {right.Branch}; the maximum real part over the branches k = {-branches} to {branches} is {right.Lambda.Real.ToString("R", System.Globalization.CultureInfo.InvariantCulture)}. Roots: {string.Join("; ", spectrum.Roots.Select(r => $"k = {r.Branch}: {G(r.Lambda)}"))}.",
            $"Largest relative residual of λ + α + βe^(−λτ) over these roots: {G(spectrum.Roots.Max(static r => r.Residual))}.",
        };
        if (beta == 0) notes.Add("β = 0, so the equation has no delayed term and its only root is λ = −α.");
        var status = ApproximationStatus.Exact;
        switch (spectrum.Decision)
        {
            case "stable":
                notes.Add($"Asymptotically stable: the largest real part on the searched branches is negative, by more than the tolerance {G(spectrum.Tolerance)}. Stability is decided over the stated branches only.");
                break;
            case "unstable":
                notes.Add($"Unstable: a root has positive real part, by more than the tolerance {G(spectrum.Tolerance)}.");
                break;
            default:
                status = ApproximationStatus.Numerical;
                notes.Add($"{DynamicsControlCodes.Marginal}: the largest real part is zero within the tolerance {G(spectrum.Tolerance)}, so stability is not decided; this is never reported as stable.");
                break;
        }
        return Report(DelayRootsName, Num(right.Lambda), status, notes);
    }

    private static SymbolicResult DelaySystemRootsCall(FunctionExpression call)
    {
        var a0 = Matrix(call.Arguments[0], "A0");
        var a1 = Matrix(call.Arguments[1], "A1");
        var tau = Number(call.Arguments[2], "delay");
        var left = call.Arguments.Length > 3 ? Number(call.Arguments[3], "left edge") : -1;
        var result = DelayEquations.SystemRoots(a0, a1, tau, left);
        var zeros = result.Search.Zeros.OrderByDescending(static z => z.Location.Real).ThenByDescending(static z => z.Location.Imaginary).ToArray();
        var notes = new List<string>
        {
            $"The answer lists the roots of det(λI − A0 − A1e^(−λτ)) = 0 with real part at least {G(result.X0)}, rightmost first, each repeated by its multiplicity.",
            $"Every such root is an eigenvalue of A0 + A1e^(−λτ), so |λ| ≤ ‖A0‖ + ‖A1‖e^(−{G(result.X0)}τ) ≤ {G(result.NormBound)}, and the rectangle [{G(result.X0)}, {G(result.X1)}] × [−{G(result.Y)}, {G(result.Y)}] holds them all. {result.Search.Message}",
            "The roots were isolated by the phase winding on a quadtree of rectangles and polished by Newton's method; the winding count is computed in floating point and not validated, so the list is numerical evidence and not a proof that no other root exists.",
        };
        if (result.Search.Unresolved.Count > 0) notes.Add($"Unresolved: {string.Join("; ", result.Search.Unresolved)}.");
        if (zeros.Length > 0)
        {
            var re = zeros[0].Location.Real;
            var tolerance = 1e-9 * (1 + Complex.Abs(zeros[0].Location));
            notes.Add(re > tolerance ? $"Unstable on this evidence: a root with real part {G(re)} > 0 was found."
                : re < -tolerance ? $"The rightmost root found has real part {G(re)} < 0, which points to asymptotic stability; the search is not validated, so stability is not certified."
                : $"{DynamicsControlCodes.Marginal}: the rightmost root found has real part zero within {G(tolerance)}, so stability is not decided.");
        }
        else if (result.X0 <= 0)
            notes.Add($"No root with real part at least {G(result.X0)} was found, which points to asymptotic stability; the search is not validated, so stability is not certified.");
        else
            notes.Add($"No root with real part at least {G(result.X0)} was found; roots further left, including any in the right half-plane left of that edge, were not searched.");
        notes.Add($"{DynamicsControlCodes.Unverified}: a truncated or unvalidated root search never certifies the stability of a system.");
        var answer = Vector(zeros.SelectMany(static z => Enumerable.Repeat(z.Location, z.Multiplicity)).Select(Num));
        return Report(DelaySystemRootsName, answer, ApproximationStatus.Unverified, notes);
    }
}
