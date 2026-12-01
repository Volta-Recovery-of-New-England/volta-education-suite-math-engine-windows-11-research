using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.FunctionSpaces;

/// <summary>
/// Calculator calls for integral equations: fredholm (the second kind, with the Fredholm alternative), fredholmeig (eigenvalues and characteristic
/// values of an integral operator), fredholm1 (the first kind, only with a Tikhonov parameter), volterra (the second kind), volterra1 (the first kind,
/// only for an Abel kernel), abel (the Abel equation of the first kind), abel2 (the Abel equation of the second kind), and the fractional calculus calls
/// fracint (the Riemann–Liouville integral), fracderiv (a fractional derivative in a named convention), fracode (the Caputo equation ᶜD^α y = f(t, y)),
/// fraclaplace (the Laplace transform of a Caputo derivative) and fracleibniz (the generalized Leibniz rule). An exact answer is given when the kernel is
/// degenerate and every moment is exact, or when a fractional operator acts on powers and exponentials; every floating-point value carries its status and is never reported as decided, and nothing is certified.
/// </summary>
internal static class IntegralEquationOperations
{
    internal const string FredholmName = "fredholm-second-kind";

    internal const string FredholmEigenName = "fredholm-eigenvalues";

    internal const string FredholmFirstName = "fredholm-first-kind";

    internal const string VolterraName = "volterra-second-kind";

    internal const string VolterraFirstName = "volterra-first-kind";

    internal const string AbelName = "abel-first-kind";

    internal const string AbelSecondName = "abel-second-kind";

    internal const string FractionalIntegralName = "fractional-integral";

    internal const string FractionalDerivativeName = "fractional-derivative";

    internal const string FractionalOdeName = "fractional-ode";

    internal const string FractionalLaplaceName = "fractional-laplace";

    internal const string FractionalLeibnizName = "fractional-leibniz";

    /// <summary>The number of eigenvalues fredholmeig lists when no count is given.</summary>
    internal const int DefaultEigenvalues = 3;

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (FredholmName, "A Fredholm equation of the second kind u(x) − λ ∫ K(x, y) u(y) dy = f(x) on [a, b]: fredholm(K, x, y, f, λ, a, b), or the same with a point x0 for the value there", (e, _) => Guard(e, FredholmName, "fredholm", 7, 8, Fredholm)),
        (FredholmEigenName, "The leading eigenvalues μ of the integral operator with kernel K on [a, b] and its characteristic values 1/μ: fredholmeig(K, x, y, a, b), or the same with the number of eigenvalues", (e, _) => Guard(e, FredholmEigenName, "fredholmeig", 5, 6, FredholmEigen)),
        (FredholmFirstName, "A Fredholm equation of the first kind ∫ K(x, y) u(y) dy = g(x), regularized: fredholm1(K, x, y, g, a, b, α) with a Tikhonov parameter α, or the same with a point x0", (e, _) => Guard(e, FredholmFirstName, "fredholm1", 6, 8, FredholmFirst)),
        (VolterraName, "A Volterra equation of the second kind u(x) = f(x) + ∫ₐˣ K(x, t) u(t) dt: volterra(K, x, t, f, a), or the same with a point x0 and a route ode, laplace or numeric", (e, _) => Guard(e, VolterraName, "volterra", 5, 7, Volterra)),
        (VolterraFirstName, "A Volterra equation of the first kind ∫₀ˣ K(x, t) u(t) dt = f(x), solved only for an Abel kernel c (x − t)^(−α): volterra1(K, x, t, f), or the same with a point x0", (e, _) => Guard(e, VolterraFirstName, "volterra1", 4, 5, VolterraFirst)),
        (AbelName, "The Abel equation of the first kind ∫₀ˣ u(t)(x − t)^(−α) dt = f(x), 0 < α < 1, inverted as u = D^(1−α) f/Γ(1 − α): abel(f, x, α), or the same with a point x0", (e, _) => Guard(e, AbelName, "abel", 3, 4, Abel)),
        (AbelSecondName, "The Abel equation of the second kind u + λ J^μ u = f, solved with Mittag-Leffler functions: abel2(f, x, μ, λ), or the same with a point x0", (e, _) => Guard(e, AbelSecondName, "abel2", 4, 5, AbelSecond)),
        (FractionalIntegralName, "The Riemann–Liouville fractional integral I^α f with base point 0: fracint(f, x, α), or the same with a point x0", (e, _) => Guard(e, FractionalIntegralName, "fracint", 3, 4, FractionalIntegral)),
        (FractionalDerivativeName, "The fractional derivative D^α f with base point 0 in a named convention rl, caputo or gl: fracderiv(f, x, α, convention), or the same with a point x0", (e, _) => Guard(e, FractionalDerivativeName, "fracderiv", 3, 5, FractionalDerivative)),
        (FractionalOdeName, "The Caputo equation ᶜD^α y = f(t, y), y(0) = y0, 0 < α ≤ 1, at t = T: fracode(f, t, y, α, y0, T), or the same with a number of steps N for the Adams method", (e, _) => Guard(e, FractionalOdeName, "fracode", 6, 7, FractionalOde)),
        (FractionalLaplaceName, "The Laplace transform of the Caputo derivative, s^α F(s) − Σ s^(α−k−1) f^(k)(0): fraclaplace(f, t, α, s)", (e, _) => Guard(e, FractionalLaplaceName, "fraclaplace", 4, 4, FractionalLaplace)),
        (FractionalLeibnizName, "The Riemann–Liouville derivative of a product by the generalized Leibniz series Σ C(α, k) D^k f D^(α−k) g: fracleibniz(f, g, x, α), or the same with the rule series and a point x0", (e, _) => Guard(e, FractionalLeibnizName, "fracleibniz", 4, 6, FractionalLeibniz)),
    ];

    /// <summary>A request this layer refuses, with the sentence that says why.</summary>
    private sealed class Stop(string message) : Exception(message);

    private static SymbolicResult Guard(ExpressionNode expression, string operation, string call, int minimum, int maximum, Func<FunctionExpression, SymbolicResult> handler)
    {
        // The arity check comes first so that a call that is not this one always names the call this operation owns.
        if (expression is not FunctionExpression f || f.Name != call || f.Arguments.Length < minimum || f.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {call} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} to {maximum}")} arguments.", operation);
        try { return handler(f); }
        catch (Stop stop) { return SymbolicResult.Failed(stop.Message, operation); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    // ---- argument reading --------------------------------------------------------------------------------------------------------------------------

    private static double Number(ExpressionNode node, string what)
        => NumericalOperations.TryConstant(node, out var value) ? value : throw new Stop($"{FunctionSpaceCodes.InvalidArgument}: the {what} must be a real number.");

    private static int Count(ExpressionNode node, string what)
    {
        if (!NumericalOperations.TryConstant(node, out var value) || value != Math.Floor(value) || value < 1)
            throw new Stop($"{FunctionSpaceCodes.InvalidArgument}: the {what} must be a whole number of at least 1.");
        return value > int.MaxValue ? int.MaxValue : (int)value;
    }

    private static string Variable(ExpressionNode node, string what)
        => node is SymbolExpression { Name: var name } ? name : throw new Stop($"{FunctionSpaceCodes.InvalidArgument}: the {what} must be a variable name.");

    private static SymbolicResult Refused<T>(string operation, IntegralOutcome<T> outcome) => SymbolicResult.Failed(outcome.RefusalText, operation);

    /// <summary>
    /// The answer for a solution u: the closed form when there is one and no point was asked for, the value at the point, or a table of 11 rows
    /// (x, u) — (x, Re u, Im u) for a complex solution — over [a, b].
    /// </summary>
    private static SymbolicResult Solution(string operation, FredholmSolution solution, ApproximationStatus status, IEnumerable<string> notes, double a, double b, double? point)
    {
        var lines = notes.ToList();
        if (solution.ClosedForm is { } closed && point is null) return ApproximationOperations.Report(operation, closed, status, lines);
        if (solution.ClosedForm is { } form) lines.Insert(0, $"Closed form: u = {ReadableMathFormatter.Format(form)}.");
        if (point is { } x0)
        {
            var value = solution.Evaluate(x0);
            if (!IntegralSupport.IsFinite(value)) throw new Stop($"{FunctionSpaceCodes.InvalidArgument}: the solution is not finite at {IntegralSupport.G(x0)}.");
            var weakest = status == ApproximationStatus.Exact ? ApproximationStatus.Numerical : status;
            return ApproximationOperations.Report(operation, IntegralSupport.Node(value), weakest, lines);
        }
        var xs = IntegralSupport.SamplePoints(a, b);
        var values = xs.Select(solution.Evaluate).ToArray();
        var complex = values.Any(z => Math.Abs(z.Imaginary) > 1e-14 * Math.Max(1, z.Magnitude));
        lines.Insert(0, complex ? "Each row is x, Re u(x) and Im u(x)." : "Each row is x and u(x).");
        var columns = complex
            ? new IReadOnlyList<double>[] { xs, values.Select(static z => z.Real).ToArray(), values.Select(static z => z.Imaginary).ToArray() }
            : [xs, values.Select(static z => z.Real).ToArray()];
        return ApproximationOperations.Report(operation, Table(xs.Length, columns), status, lines);
    }

    private static ExpressionNode Table(int rows, IReadOnlyList<double>[] columns)
    {
        var entries = new ExpressionNode[rows * columns.Length];
        for (var i = 0; i < rows; i++)
            for (var j = 0; j < columns.Length; j++)
                entries[i * columns.Length + j] = NumericalOperations.Number(columns[j][i]);
        return new MatrixExpression(rows, columns.Length, entries);
    }

    // ---- fredholm, fredholmeig and fredholm1 ------------------------------------------------------------------------------------------------------

    private static SymbolicResult Fredholm(FunctionExpression call)
    {
        var x = Variable(call.Arguments[1], "second argument");
        var y = Variable(call.Arguments[2], "third argument");
        var a = Number(call.Arguments[5], "lower end");
        var b = Number(call.Arguments[6], "upper end");
        double? point = call.Arguments.Length == 8 ? Number(call.Arguments[7], "evaluation point") : null;
        var problem = new FredholmProblem(call.Arguments[0], x, y, call.Arguments[3], call.Arguments[4], a, b, call.Arguments[5], call.Arguments[6]);
        var outcome = FredholmEquations.SolveSecondKind(problem, point);
        if (outcome.IsRefused) return Refused(FredholmName, outcome);
        return Solution(FredholmName, outcome.Value!, outcome.Status, outcome.Notes, a, b, point);
    }

    private static SymbolicResult FredholmEigen(FunctionExpression call)
    {
        var x = Variable(call.Arguments[1], "second argument");
        var y = Variable(call.Arguments[2], "third argument");
        var a = Number(call.Arguments[3], "lower end");
        var b = Number(call.Arguments[4], "upper end");
        var count = call.Arguments.Length == 6 ? Count(call.Arguments[5], "number of eigenvalues") : DefaultEigenvalues;
        var outcome = FredholmEquations.Eigenvalues(call.Arguments[0], x, y, a, b, count);
        if (outcome.IsRefused) return Refused(FredholmEigenName, outcome);
        var answer = new FunctionExpression("vector", [.. outcome.Value!.Values.Select(IntegralSupport.Node)]);
        return ApproximationOperations.Report(FredholmEigenName, answer, outcome.Status, outcome.Notes);
    }

    private static SymbolicResult FredholmFirst(FunctionExpression call)
    {
        var x = Variable(call.Arguments[1], "second argument");
        var y = Variable(call.Arguments[2], "third argument");
        var a = Number(call.Arguments[4], "lower end");
        var b = Number(call.Arguments[5], "upper end");
        double? alpha = call.Arguments.Length >= 7 ? Number(call.Arguments[6], "Tikhonov parameter α") : null;
        double? point = call.Arguments.Length == 8 ? Number(call.Arguments[7], "evaluation point") : null;
        if (point is { } p && !(p >= a && p <= b)) throw new Stop($"{FunctionSpaceCodes.InvalidArgument}: the evaluation point must lie in the interval [a, b].");
        var outcome = FredholmEquations.SolveFirstKind(call.Arguments[0], x, y, call.Arguments[3], a, b, alpha);
        if (outcome.IsRefused) return Refused(FredholmFirstName, outcome);
        return Solution(FredholmFirstName, outcome.Value!, outcome.Status, outcome.Notes, a, b, point);
    }

    // ---- volterra, volterra1, abel and abel2 ------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The answer for a Volterra or Abel solution: the closed form when there is one and no point was asked for, otherwise the value at the point (a
    /// closed form evaluated in floating point is numerical, not exact).
    /// </summary>
    private static SymbolicResult VolterraAnswer(string operation, IntegralOutcome<VolterraSolution> outcome)
    {
        if (outcome.IsRefused) return Refused(operation, outcome);
        var solution = outcome.Value!;
        var lines = outcome.Notes.ToList();
        if (solution.Value is not { } value) return ApproximationOperations.Report(operation, solution.ClosedForm!, outcome.Status, lines);
        if (solution.ClosedForm is { } form) lines.Insert(0, $"Closed form: u = {ReadableMathFormatter.Format(form)}.");
        var status = outcome.Status == ApproximationStatus.Exact ? ApproximationStatus.Numerical : outcome.Status;
        return ApproximationOperations.Report(operation, IntegralSupport.Node(value), status, lines);
    }

    private static SymbolicResult Volterra(FunctionExpression call)
    {
        var x = Variable(call.Arguments[1], "second argument");
        var t = Variable(call.Arguments[2], "third argument");
        var a = Number(call.Arguments[4], "lower limit a");
        double? point = null;
        var route = VolterraRoute.Automatic;
        for (var k = 5; k < call.Arguments.Length; k++)
        {
            if (call.Arguments[k] is SymbolExpression { Name: "ode" or "laplace" or "numeric" } name && k == call.Arguments.Length - 1)
                route = name.Name switch { "ode" => VolterraRoute.Ode, "laplace" => VolterraRoute.Laplace, _ => VolterraRoute.Numerical };
            else if (k == 5) point = Number(call.Arguments[k], "evaluation point");
            else throw new Stop($"{FunctionSpaceCodes.InvalidArgument}: the last argument must be a route: ode, laplace or numeric.");
        }
        var problem = new VolterraProblem(call.Arguments[0], x, t, call.Arguments[3], a, call.Arguments[4]);
        return VolterraAnswer(VolterraName, VolterraEquations.SolveSecondKind(problem, point, route));
    }

    private static SymbolicResult VolterraFirst(FunctionExpression call)
    {
        var x = Variable(call.Arguments[1], "second argument");
        var t = Variable(call.Arguments[2], "third argument");
        if (x == t) throw new Stop($"{FunctionSpaceCodes.InvalidArgument}: the two variables of the kernel must be different names.");
        double? point = call.Arguments.Length == 5 ? Number(call.Arguments[4], "evaluation point") : null;
        VolterraEquations.WeakSingularity? singular;
        try { singular = VolterraEquations.Singularity(call.Arguments[0], x, t); }
        catch (IntegralRefusal refusal) { throw new Stop($"{refusal.Code}: {refusal.Message}"); }
        var constant = singular is null || Ex.Mentions(singular.SmoothNode, x) || Ex.Mentions(singular.SmoothNode, t) ? null : IntegralSupport.Constant(singular.SmoothNode);
        if (singular is null || constant is not { } c || c == Complex.Zero || c.Imaginary != 0)
            throw new Stop($"{FunctionSpaceCodes.IllPosedFirstKind}: a Volterra equation of the first kind is ill-posed, and only the Abel kernel c ({x} − {t})^(−α) with a real constant c ≠ 0 and 0 < α < 1 is solved, by its inversion formula.");
        var alpha = singular.ExactExponent is { } exact ? Ex.SimplifyKeeping(Ex.Neg(exact), []) : NumericalOperations.Number(-singular.Exponent);
        var outcome = VolterraEquations.SolveAbel(Ex.SimplifyKeeping(Ex.Div(call.Arguments[3], singular.SmoothNode), []), x, alpha, point);
        if (!outcome.IsRefused)
            outcome = outcome with { Notes = [$"Equation: the kernel is {ReadableMathFormatter.Format(singular.SmoothNode)} ({x} − {t})^(−α) with α = {ReadableMathFormatter.Format(alpha)}, so this is the Abel equation for f divided by that constant.", .. outcome.Notes] };
        return VolterraAnswer(VolterraFirstName, outcome);
    }

    private static SymbolicResult Abel(FunctionExpression call)
    {
        var x = Variable(call.Arguments[1], "second argument");
        double? point = call.Arguments.Length == 4 ? Number(call.Arguments[3], "evaluation point") : null;
        return VolterraAnswer(AbelName, VolterraEquations.SolveAbel(call.Arguments[0], x, call.Arguments[2], point));
    }

    private static SymbolicResult AbelSecond(FunctionExpression call)
    {
        var x = Variable(call.Arguments[1], "second argument");
        double? point = call.Arguments.Length == 5 ? Number(call.Arguments[4], "evaluation point") : null;
        return VolterraAnswer(AbelSecondName, VolterraEquations.SolveAbelSecondKind(call.Arguments[0], x, call.Arguments[2], call.Arguments[3], point));
    }

    // ---- fracint, fracderiv, fracode, fraclaplace and fracleibniz ----------------------------------------------------------------------------------

    /// <summary>
    /// The answer for a fractional operator: the closed form when there is one and no value was asked for, otherwise the value (a closed form evaluated
    /// in floating point is numerical, not exact) with the closed form in the notes.
    /// </summary>
    private static SymbolicResult FractionalAnswer(string operation, IntegralOutcome<FractionalResult> outcome, string symbol)
    {
        if (outcome.IsRefused) return Refused(operation, outcome);
        var result = outcome.Value!;
        var lines = outcome.Notes.ToList();
        if (result.Value is not { } value) return ApproximationOperations.Report(operation, result.ClosedForm!, outcome.Status, lines);
        if (result.ClosedForm is { } form) lines.Insert(0, $"Closed form: {symbol} = {ReadableMathFormatter.Format(form)}.");
        var status = outcome.Status == ApproximationStatus.Exact ? ApproximationStatus.Numerical : outcome.Status;
        return ApproximationOperations.Report(operation, IntegralSupport.Node(value), status, lines);
    }

    private static SymbolicResult FractionalIntegral(FunctionExpression call)
    {
        var x = Variable(call.Arguments[1], "second argument");
        double? point = call.Arguments.Length == 4 ? Number(call.Arguments[3], "evaluation point") : null;
        return FractionalAnswer(FractionalIntegralName, FractionalCalculus.Integral(call.Arguments[0], x, call.Arguments[2], point), "I^α f");
    }

    private static SymbolicResult FractionalDerivative(FunctionExpression call)
    {
        const string conventions = "rl (Riemann–Liouville), caputo or gl (Grünwald–Letnikov)";
        if (call.Arguments.Length < 4 || call.Arguments[3] is not SymbolExpression { Name: var name })
            throw new Stop($"{FunctionSpaceCodes.InvalidConvention}: a fractional derivative needs its convention as the fourth argument, {conventions}; the conventions give different results, for example on a constant, so none is assumed.");
        var convention = name.ToLowerInvariant() switch
        {
            "rl" => FractionalConvention.RiemannLiouville,
            "caputo" => FractionalConvention.Caputo,
            "gl" => FractionalConvention.GrunwaldLetnikov,
            _ => throw new Stop($"{FunctionSpaceCodes.InvalidConvention}: the convention must be {conventions}, not {name}."),
        };
        var x = Variable(call.Arguments[1], "second argument");
        double? point = call.Arguments.Length == 5 ? Number(call.Arguments[4], "evaluation point") : null;
        return FractionalAnswer(FractionalDerivativeName, FractionalCalculus.Derivative(call.Arguments[0], x, call.Arguments[2], convention, point), "D^α f");
    }

    private static SymbolicResult FractionalOde(FunctionExpression call)
    {
        var t = Variable(call.Arguments[1], "second argument");
        var y = Variable(call.Arguments[2], "third argument");
        var end = Number(call.Arguments[5], "end time T");
        int? steps = call.Arguments.Length == 7 ? Count(call.Arguments[6], "number of steps N") : null;
        return FractionalAnswer(FractionalOdeName, FractionalCalculus.SolveCaputo(call.Arguments[0], t, y, call.Arguments[3], call.Arguments[4], end, steps), y);
    }

    private static SymbolicResult FractionalLaplace(FunctionExpression call)
    {
        var t = Variable(call.Arguments[1], "second argument");
        return FractionalAnswer(FractionalLaplaceName, FractionalCalculus.CaputoLaplace(call.Arguments[0], t, call.Arguments[2], call.Arguments[3]), "L[ᶜD^α f]");
    }

    private static SymbolicResult FractionalLeibniz(FunctionExpression call)
    {
        var x = Variable(call.Arguments[2], "third argument");
        double? point = null;
        for (var k = 4; k < call.Arguments.Length; k++)
        {
            if (k == 4 && call.Arguments[k] is SymbolExpression { Name: var rule })
            {
                switch (rule.ToLowerInvariant())
                {
                    case "series":
                        break;
                    case "naive" or "product" or "chain":
                        throw new Stop($"{FunctionSpaceCodes.NaiveRule}: the integer-order product and chain rules do not hold for a fractional derivative, which is nonlocal. For example, with f = g = x and α = 1/2, D^α(x·x) = 8/(3√π) x^(3/2) while (D^α x)·x + x·(D^α x) = 4/√π x^(3/2). The generalized Leibniz series, the rule series, is used instead.");
                    default:
                        throw new Stop($"{FunctionSpaceCodes.InvalidArgument}: the rule must be series, the generalized Leibniz series, not {rule}.");
                }
            }
            else if (k == call.Arguments.Length - 1) point = Number(call.Arguments[k], "evaluation point");
            else throw new Stop($"{FunctionSpaceCodes.InvalidArgument}: the fifth argument must be the rule series when a point follows it.");
        }
        return FractionalAnswer(FractionalLeibnizName, FractionalCalculus.Leibniz(call.Arguments[0], call.Arguments[1], x, call.Arguments[3], point), "D^α(f g)");
    }
}
