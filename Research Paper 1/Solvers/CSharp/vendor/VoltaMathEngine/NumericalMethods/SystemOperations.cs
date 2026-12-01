using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Calculus.AutoDiff;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra.Sparse;
using VoltaMathEngine.Symbolics;
using Ex = VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.NumericalMethods;

/// <summary>
/// Calculator calls for square nonlinear systems F(x) = 0, with derivatives from automatic differentiation (sparse with a colored Jacobian for large
/// systems). newtonsys runs globalized Newton (line search or dogleg trust region); broyden runs Broyden's good update; jfnk runs Jacobian-free
/// Newton–Krylov with an optional preconditioner, forcing term and product mode. A system that uses the imaginary unit is solved over the complex
/// numbers in real form, which needs holomorphic equations. A converged root is numerical: nothing here proves that an exact root lies nearby.
/// </summary>
internal static class SystemOperations
{
    internal const string NewtonName = "newton-system";

    internal const string BroydenName = "broyden-system";

    internal const string KrylovName = "newton-krylov-system";

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (NewtonName, "A root of a square nonlinear system by globalized Newton with automatic-differentiation Jacobians: newtonsys(vector(x^2+y^2=4, x=y), vector(x, y), vector(1, 0.5)), optionally with linesearch or trustregion", (e, _) => Guard(e, NewtonName, Newton)),
        (BroydenName, "A root of a square nonlinear system by Broyden's method: broyden(vector(x^2+y^2=4, x=y), vector(x, y), vector(1, 0.5))", (e, _) => Guard(e, BroydenName, Broyden)),
        (KrylovName, "A root of a large nonlinear system by Jacobian-free Newton–Krylov: jfnk(vector(equations), vector(unknowns), vector(start)), optionally with a preconditioner (none, jacobi, ssor, ilu0, ilut, ic0), a forcing term (ew1, ew2, constant) and products (ad or fd)", (e, _) => Guard(e, KrylovName, Krylov)),
    ];

    private static SymbolicResult Guard(ExpressionNode expression, string operation, Func<FunctionExpression, SymbolicResult> handler)
    {
        try { return expression is FunctionExpression call ? handler(call) : SymbolicResult.Failed($"The {operation} operation expects a call.", operation); }
        catch (AdException ex) { return VariationsOperations.Report(operation, VariationsOperations.Symbol("none"), VariationsDisposition.Refused, AmpStatus.Formal, [], ex.Message); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    private sealed record Problem(NonlinearSystem System, double[] Start, string[] Variables, bool Complex);

    private static Problem Read(FunctionExpression call)
    {
        var equations = AutoDiffOperations.Items(call.Arguments[0]);
        var variables = AutoDiffOperations.Names(call.Arguments[1], "unknowns");
        var startItems = AutoDiffOperations.Items(call.Arguments[2]);
        if (startItems.Count != variables.Length)
            throw new AdException(string.Create(CultureInfo.InvariantCulture, $"The starting point needs one value per unknown; there are {variables.Length} unknowns and {startItems.Count} values."));
        if (AdSystems.IsComplex([.. equations, .. startItems]))
        {
            var system = AdSystems.BuildComplex(equations, variables);
            var values = startItems.Select(s => AdSystems.ComplexNumber(s, "starting point")).ToArray();
            return new(system, [.. values.Select(static z => z.Real), .. values.Select(static z => z.Imaginary)], variables, true);
        }
        var start = AutoDiffOperations.Numbers(call.Arguments[2], "starting point", variables.Length);
        return new(AdSystems.Build(equations, variables, start), start, variables, false);
    }

    private static SymbolicResult Newton(FunctionExpression call)
    {
        if (call.Name != "newtonsys" || call.Arguments.Length is < 3 or > 4)
            return SymbolicResult.Failed($"The {NewtonName} operation expects newtonsys with 3 or 4 arguments.", NewtonName);
        var options = new SystemSolveOptions();
        if (call.Arguments.Length == 4)
            options = options with
            {
                Globalization = Word(call.Arguments[3]) switch
                {
                    "linesearch" => SystemGlobalization.LineSearch,
                    "trustregion" or "dogleg" => SystemGlobalization.TrustRegion,
                    _ => throw new AdException("The fourth argument names the globalization: linesearch or trustregion."),
                },
            };
        var problem = Read(call);
        return Answer(NewtonName, problem, GlobalizedNewton.Solve(problem.System, problem.Start, options));
    }

    private static SymbolicResult Broyden(FunctionExpression call)
    {
        if (call.Name != "broyden" || call.Arguments.Length != 3)
            return SymbolicResult.Failed($"The {BroydenName} operation expects broyden with 3 arguments.", BroydenName);
        var problem = Read(call);
        return Answer(BroydenName, problem, BroydenMethod.Solve(problem.System, problem.Start));
    }

    private static SymbolicResult Krylov(FunctionExpression call)
    {
        if (call.Name != "jfnk" || call.Arguments.Length is < 3 or > 6)
            return SymbolicResult.Failed($"The {KrylovName} operation expects jfnk with 3 to 6 arguments.", KrylovName);
        var options = new NewtonKrylovOptions();
        if (call.Arguments.Length >= 4)
            options = options with
            {
                Preconditioner = Word(call.Arguments[3]) switch
                {
                    "none" => null,
                    "jacobi" => PreconditionerKind.Jacobi,
                    "ssor" => PreconditionerKind.Ssor,
                    "ilu0" => PreconditionerKind.Ilu0,
                    "ilut" => PreconditionerKind.Ilut,
                    "ic0" => PreconditionerKind.Ic0,
                    _ => throw new AdException("The fourth argument names the preconditioner: none, jacobi, ssor, ilu0, ilut or ic0."),
                },
            };
        if (call.Arguments.Length >= 5)
            options = options with
            {
                Forcing = Word(call.Arguments[4]) switch
                {
                    "ew1" => ForcingTerm.EisenstatWalker1,
                    "ew2" => ForcingTerm.EisenstatWalker2,
                    "constant" => ForcingTerm.Constant,
                    _ => throw new AdException("The fifth argument names the forcing term: ew1, ew2 or constant."),
                },
            };
        if (call.Arguments.Length == 6)
            options = options with
            {
                Products = Word(call.Arguments[5]) switch
                {
                    "ad" => JacobianProductMode.Automatic,
                    "fd" => JacobianProductMode.FiniteDifference,
                    _ => throw new AdException("The sixth argument names the Jacobian products: ad for automatic differentiation or fd for forward differences."),
                },
            };
        var problem = Read(call);
        if (problem.Complex && options.Preconditioner is not null)
            throw new AdException("A complex system has no sparse Jacobian to build a preconditioner from; use none.");
        return Answer(KrylovName, problem, NewtonKrylov.Solve(problem.System, problem.Start, options));
    }

    private static string? Word(ExpressionNode node) => node is SymbolExpression { Name: var name } ? name.ToLowerInvariant() : null;

    private static ExpressionNode Value(Problem problem, double[] point)
    {
        if (!problem.Complex) return Ex.Fn("vector", [.. point.Select(NumericalOperations.Number)]);
        var n = problem.Variables.Length;
        return Ex.Fn("vector", [.. Enumerable.Range(0, n).Select(k => ComplexNode(Clean(point[k], point[n + k])))]);
    }

    /// <summary>A part below 10⁻¹⁴ of the modulus is rounding residue of the real form, and is shown as zero.</summary>
    private static Complex Clean(double re, double im)
    {
        var scale = 1e-14 * Math.Max(1, Math.Sqrt(re * re + im * im));
        return new(Math.Abs(re) < scale ? 0 : re, Math.Abs(im) < scale ? 0 : im);
    }

    private static ExpressionNode ComplexNode(Complex z) =>
        z.Imaginary == 0 ? NumericalOperations.Number(z.Real) : Ex.Add(NumericalOperations.Number(z.Real), Ex.Mul(NumericalOperations.Number(z.Imaginary), Ex.Sym("i")));

    private static string Text(Problem problem, double[] point)
    {
        var n = problem.Variables.Length;
        static string Num(double v) => v.ToString("G12", CultureInfo.InvariantCulture);
        return string.Join(", ", problem.Variables.Select((v, k) =>
        {
            if (!problem.Complex) return $"{v} = {Num(point[k])}";
            var z = Clean(point[k], point[n + k]);
            return $"{v} = {Num(z.Real)} {(z.Imaginary < 0 ? "−" : "+")} {Num(Math.Abs(z.Imaginary))}i";
        }));
    }

    private static SymbolicResult Answer(string operation, Problem problem, SystemSolveResult result)
    {
        if (result.Status is SystemStatus.InvalidArgument or SystemStatus.Unsupported || result.Point is null && result.Status != SystemStatus.NonFinite)
            return VariationsOperations.Report(operation, VariationsOperations.Symbol("none"),
                result.Message.StartsWith(SparseCodes.ResourceLimited, StringComparison.Ordinal) ? VariationsDisposition.ResourceLimited : VariationsDisposition.Refused,
                AmpStatus.Formal, [], result.Message);
        if (result.Point is null)
            return VariationsOperations.Report(operation, VariationsOperations.Symbol("none"), VariationsDisposition.Refused, AmpStatus.Formal, [], result.Message);
        var notes = new List<string> { $"Method: {result.Method}." };
        notes.AddRange(result.Notes.Where(static n => n != GlobalizedNewton.KantorovichNote));
        notes.Add(string.Create(CultureInfo.InvariantCulture,
            $"{result.Iterations} iterations, {result.ResidualEvaluations} residual evaluations, {result.JacobianEvaluations} Jacobian evaluations; observed rate {result.Rate}."));
        notes.Add(GlobalizedNewton.KantorovichNote);
        var at = Text(problem, result.Point);
        var residual = new VariationsCondition("residual", result.Converged ? VariationsDisposition.Proven : VariationsDisposition.Unverified, AmpStatus.Numerical,
            string.Create(CultureInfo.InvariantCulture, $"‖F‖ = {result.ResidualNorm:G3} at {at}"));
        var value = Value(problem, result.Point);
        return result.Status switch
        {
            SystemStatus.Converged => VariationsOperations.Report(operation, value, VariationsDisposition.Unverified, AmpStatus.Numerical, [residual],
                $"{result.Message} The root {at} is numerical", notes),
            SystemStatus.BudgetExhausted => VariationsOperations.Report(operation, value, VariationsDisposition.ResourceLimited, AmpStatus.Numerical, [residual],
                $"{result.Message} The last point is {at}", notes),
            SystemStatus.NonRootMinimum or SystemStatus.SingularJacobian => VariationsOperations.Report(operation, VariationsOperations.Symbol("none"), VariationsDisposition.Unverified,
                AmpStatus.Numerical, [residual, new("root", VariationsDisposition.Unverified, AmpStatus.Numerical, "no root was reached from this start; another starting point may reach one")],
                $"{result.Message} The run stopped at {at}", notes),
            _ => VariationsOperations.Report(operation, VariationsOperations.Symbol("none"), VariationsDisposition.Unverified, AmpStatus.Numerical, [residual],
                $"{result.Message} The last point is {at}", notes),
        };
    }
}
