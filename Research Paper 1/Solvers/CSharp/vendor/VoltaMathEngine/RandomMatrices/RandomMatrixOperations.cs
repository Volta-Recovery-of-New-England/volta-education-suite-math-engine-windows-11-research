using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.RandomMatrices;

/// <summary>
/// Calculator calls for random matrix theory: the classical ensembles and their limit laws, the Mehta integral and the Dyson gas, correlation kernels
/// and Fredholm determinants, the Tracy–Widom distributions and the Hastings–McLeod solution of Painlevé II, equilibrium measures, asymptotics of
/// orthogonal polynomials and their Riemann–Hilbert problem, free probability, sample covariance spectra, β-ensembles, gap probabilities and Monte
/// Carlo verdicts. Exact values (the Mehta integral, free cumulants of rational moments, moment identities) are exact; quadratures and determinants are
/// floating-point results labelled as such. Drawing random matrices needs a random number generator, which the engine does not have, so those calls
/// refuse with capability-missing:rng.
/// </summary>
internal static partial class RandomMatrixOperations
{
    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
        [.. CoreCalls, .. PolynomialCalls, .. SpectrumCalls];

    private static SymbolicResult Guard(ExpressionNode expression, string operation, string call, int minimum, int maximum, Func<FunctionExpression, SymbolicResult> handler)
    {
        if (expression is not FunctionExpression f || f.Name != call || f.Arguments.Length < minimum || f.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {call} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} to {maximum}")} arguments.", operation);
        try { return handler(f); }
        catch (RandomMatrixRefusal stop) { return SymbolicResult.Failed($"{stop.Code}: {stop.Message}", operation); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    private static SymbolicResult Report(string operation, ExpressionNode answer, ApproximationStatus status, IEnumerable<string?> notes)
        => ApproximationOperations.Report(operation, answer, status, notes.OfType<string>().Where(n => !string.IsNullOrWhiteSpace(n)).Distinct(StringComparer.Ordinal));

    /// <summary>The weaker of two labels: the one further down the list Exact, Certified, Numerical, Estimate, …</summary>
    private static ApproximationStatus Weakest(ApproximationStatus a, ApproximationStatus b) => (int)a >= (int)b ? a : b;

    private static string G(double value) => value.ToString("G10", CultureInfo.InvariantCulture);

    private static string G16(double value) => value.ToString("G16", CultureInfo.InvariantCulture);

    private static RandomMatrixRefusal Refuse(string code, string message) => new(code, message);

    /// <summary>The refusal for every call that would draw random numbers.</summary>
    private static RandomMatrixRefusal NoGenerator(string what)
        => new(RandomMatrixCodes.RngMissing, $"{what} needs a seeded random number generator, and this engine has none. No local generator is substituted; the deterministic parts of this area (limit laws, kernels, Fredholm determinants, Tracy–Widom values, exact identities) are available without one.");

    // ---- argument reading --------------------------------------------------------------------------------------------------------------------------

    private static bool IsNumber(ExpressionNode node) => NumericalOperations.TryConstant(node, out var v) && double.IsFinite(v);

    private static double Real(ExpressionNode node, string what)
        => NumericalOperations.TryConstant(node, out var value) && double.IsFinite(value)
            ? value
            : throw Refuse(RandomMatrixCodes.InvalidArgument, $"The {what} must be a finite number.");

    private static double[] Reals(ExpressionNode node, string what, int maximum = 4000)
    {
        if (node is FunctionExpression { Name: "vector", Arguments: var items })
        {
            if (items.Length == 0) throw Refuse(RandomMatrixCodes.InvalidArgument, $"The {what} is empty.");
            if (items.Length > maximum) throw Refuse(RandomMatrixCodes.InvalidArgument, $"The {what} has {items.Length} entries; at most {maximum} are accepted.");
            return [.. items.Select((item, i) => Real(item, $"entry {i + 1} of the {what}"))];
        }
        return [Real(node, what)];
    }

    private static int Whole(ExpressionNode node, string what, int minimum, int maximum)
    {
        var v = Real(node, what);
        if (v != Math.Floor(v) || v < minimum || v > maximum)
            throw Refuse(RandomMatrixCodes.InvalidArgument, $"The {what} must be a whole number from {minimum} to {maximum}.");
        return (int)v;
    }

    /// <summary>A word argument such as pdf, cdf or GUE, compared without regard to case.</summary>
    private static string Word(ExpressionNode node, string what, params string[] choices)
    {
        var name = node switch
        {
            SymbolExpression s => s.Name,
            FunctionExpression { Arguments.Length: 0 } fn => fn.Name,
            _ => null,
        };
        var match = name is null ? null : choices.FirstOrDefault(c => string.Equals(c, name, StringComparison.OrdinalIgnoreCase));
        return match ?? throw Refuse(RandomMatrixCodes.InvalidArgument, $"The {what} must be one of {string.Join(", ", choices)}.");
    }

    private static bool IsWord(ExpressionNode node, params string[] choices)
        => node is SymbolExpression s && choices.Any(c => string.Equals(c, s.Name, StringComparison.OrdinalIgnoreCase));

    private static double[,] RealMatrix(ExpressionNode node, string what)
    {
        if (node is not MatrixExpression m) throw Refuse(RandomMatrixCodes.InvalidArgument, $"The {what} must be a matrix, written matrix(row(…), …).");
        var data = new double[m.Rows, m.Columns];
        for (var i = 0; i < m.Rows; i++)
            for (var j = 0; j < m.Columns; j++)
                data[i, j] = Real(m[i, j], $"entry ({i + 1}, {j + 1}) of the {what}");
        return data;
    }

    /// <summary>The Dyson index β: positive; whole values 1, 2 and 4 are the classical ensembles.</summary>
    private static double Beta(ExpressionNode node)
    {
        var beta = Real(node, "Dyson index β");
        if (beta == 0) throw Refuse(RandomMatrixCodes.BetaZero, "β = 0 removes the eigenvalue repulsion; the joint density is then that of independent Gaussians, not a random matrix ensemble.");
        if (beta < 0) throw Refuse(RandomMatrixCodes.BetaNonpositive, $"β = {G(beta)} is negative; the Dyson index must be positive.");
        return beta;
    }

    // ---- output ------------------------------------------------------------------------------------------------------------------------------------

    private static ExpressionNode Num(double value)
    {
        if (!double.IsFinite(value))
            return value switch { double.PositiveInfinity => Ex.Sym("infinity"), double.NegativeInfinity => Ex.Neg(Ex.Sym("infinity")), _ => Ex.Sym("undefined") };
        if (value == 0) return Ex.Int(0);
        if (value == Math.Floor(value) && Math.Abs(value) < 1e15) return Ex.Int((long)value);
        return Ex.Literal(value);
    }

    private static ExpressionNode Vector(params ExpressionNode[] items) => Ex.Fn("vector", items);

    private static ExpressionNode Vector(IEnumerable<double> values) => Ex.Fn("vector", [.. values.Select(Num)]);

    private static string List(IEnumerable<double> values) => "(" + string.Join(", ", values.Select(G)) + ")";
}
