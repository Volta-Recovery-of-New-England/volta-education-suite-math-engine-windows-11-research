using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.DifferentialEquations.Analytic;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Transforms;

namespace VoltaMathEngine.Spectral;

/// <summary>
/// Calculator calls for spectral methods and numerical Laplace inversion: chebdiffmat (the Chebyshev differentiation matrix), chebdiff and
/// fourierdiff (spectral derivatives on Chebyshev and periodic grids with the observed convergence), bvpspectral (a two-point boundary value
/// problem by Chebyshev collocation), eigspectral (Sturm–Liouville eigenvalues by collocation, graded reliable or unreliable), talbot and stehfest
/// (the fixed Talbot and Gaver–Stehfest inversions with the contour check and precision report) and invlaplacen (both, cross-checked). Every value
/// is floating point and carries its status; none is certified, because no interval enclosure provider is registered.
/// </summary>
internal static class SpectralOperations
{
    internal const string MatrixName = "chebyshev-differentiation-matrix";

    internal const string ChebyshevName = "chebyshev-spectral-derivative";

    internal const string FourierName = "fourier-spectral-derivative";

    internal const string BoundaryName = "spectral-boundary-value";

    internal const string EigenName = "spectral-eigenvalues";

    internal const string TalbotName = "talbot-inversion";

    internal const string StehfestName = "stehfest-inversion";

    internal const string InversionName = "numerical-laplace-inversion";

    /// <summary>The largest N chebdiffmat lists entry by entry: the matrix has N + 1 rows, and a matrix answer has at most 16.</summary>
    internal const int MaximumListedMatrixN = MatrixExpression.MaxDimension - 1;

    /// <summary>The largest N chebdiff lists point by point.</summary>
    internal const int MaximumListedChebyshevN = 64;

    /// <summary>The largest N fourierdiff lists point by point.</summary>
    internal const int MaximumListedFourierN = 256;

    /// <summary>The most eigenvalues eigspectral returns.</summary>
    internal const int MaximumModes = 40;

    /// <summary>The points where bvpspectral tabulates the solution when no point is given.</summary>
    internal const int TabulatedPoints = 9;

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (MatrixName, "The Chebyshev differentiation matrix on the N + 1 Gauss–Lobatto points cos(πj/N): chebdiffmat(N)", (e, _) => Guard(e, MatrixName, "chebdiffmat", 1, 1, MatrixCall)),
        (ChebyshevName, "The k-th derivative of f at the Chebyshev points of [a, b] by the differentiation matrix, with the observed convergence: chebdiff(f, x, a, b, N) or chebdiff(f, x, a, b, N, k)", (e, _) => Guard(e, ChebyshevName, "chebdiff", 5, 6, ChebyshevCall)),
        (FourierName, "The k-th derivative of a 2π-periodic f at x = 2πj/N by FFT, with the observed convergence: fourierdiff(f, x, N) or fourierdiff(f, x, N, k)", (e, _) => Guard(e, FourierName, "fourierdiff", 3, 4, FourierCall)),
        (BoundaryName, "The solution of p y'' + q y' + r y = f, y(a) = ya, y(b) = yb, by Chebyshev collocation: bvpspectral(p, q, r, f, x, a, b, ya, yb) or the same with a point x0", (e, _) => Guard(e, BoundaryName, "bvpspectral", 9, 10, BoundaryCall)),
        (EigenName, "The first n eigenvalues of -(p u')' + q u = λ w u, u(a) = u(b) = 0, by Chebyshev collocation, each graded reliable or unreliable: eigspectral(p, q, w, x, a, b, n) or the same with a fixed N", (e, _) => Guard(e, EigenName, "eigspectral", 7, 8, EigenCall)),
        (TalbotName, "The inverse Laplace transform f(t) by the fixed Talbot contour, with the contour check and an error estimate: talbot(F, s, t), talbot(F, s, t, M) or talbot(F, s, t, M, digits)", (e, _) => Guard(e, TalbotName, "talbot", 3, 5, TalbotCall)),
        (StehfestName, "The inverse Laplace transform f(t) by Gaver–Stehfest on the real axis, with exact weights and an error estimate: stehfest(F, s, t), stehfest(F, s, t, N) or stehfest(F, s, t, N, digits)", (e, _) => Guard(e, StehfestName, "stehfest", 3, 5, StehfestCall)),
        (InversionName, "The inverse Laplace transform f(t) by fixed Talbot and Gaver–Stehfest, cross-checked against each other and the exact inverse: invlaplacen(F, s, t) or invlaplacen(F, s, t, digits)", (e, _) => Guard(e, InversionName, "invlaplacen", 3, 4, InversionCall)),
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
        catch (SpectralException spectral) { return SymbolicResult.Failed($"{spectral.Code}: {spectral.Message}", operation); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    // ---- argument reading --------------------------------------------------------------------------------------------------------------------------

    private static string G(double value) => SpectralFormat.G6(value);

    private static string G3(double value) => SpectralFormat.G3(value);

    private static string I(int value) => value.ToString(CultureInfo.InvariantCulture);

    private static double Number(ExpressionNode node, string what)
    {
        if (!NumericalOperations.TryConstant(node, out var value)) throw new Stop($"The {what} must be a real number.");
        if (!double.IsFinite(value)) throw new Stop($"{SpectralCodes.InvalidArgument}: the {what} must be finite.");
        return value;
    }

    private static int Whole(ExpressionNode node, string what, int minimum, int maximum)
    {
        if (!NumericalOperations.TryConstant(node, out var value) || value != Math.Floor(value))
            throw new Stop($"The {what} must be a whole number from {I(minimum)} to {I(maximum)}.");
        if (value < minimum) throw new Stop($"{SpectralCodes.InvalidArgument}: the {what} must be at least {I(minimum)}.");
        if (value > maximum) throw new Stop($"{SpectralCodes.ResourceLimited}: the {what} may be at most {I(maximum)}.");
        return (int)value;
    }

    private static string Variable(ExpressionNode node, string what)
        => node is SymbolExpression { Name: var name } ? name : throw new Stop($"The {what} must be a variable name.");

    private static bool IsInfinity(ExpressionNode node)
        => node is SymbolExpression { Name: var name } && name.ToLowerInvariant() is "inf" or "infinity" or "oo" or "∞"
            || node is UnaryExpression { Operator: "-", Operand: var inner } && IsInfinity(inner);

    /// <summary>
    /// The symbols other than the variable and the named constants. An ordinary differential equation has one independent variable, so a coefficient
    /// in a second one, or a derivative call inside a coefficient, makes the problem a partial differential equation, which is out of scope.
    /// </summary>
    private static void RequireOrdinary(ExpressionNode node, string variable, string what)
    {
        foreach (var n in node.TraversePreOrder())
        {
            if (n is FunctionExpression { Name: "diff" or "partial" or "pdiff" or "derivative" or "laplacian" or "grad" or "div" })
                throw new Stop($"{SpectralCodes.PartialDifferentialEquation}: the {what} contains a derivative, which would make this a partial differential equation; only ordinary boundary value and eigenvalue problems in {variable} are handled.");
            if (n is SymbolExpression { Name: var name } && name != variable && name is not ("pi" or "e"))
                throw new Stop($"{SpectralCodes.PartialDifferentialEquation}: the {what} depends on {name} as well as {variable}, which makes this a partial differential equation; only ordinary boundary value and eigenvalue problems in one variable are handled.");
        }
    }

    private static Func<double, double> Function(ExpressionNode body, string variable)
        => DoubleFunction.TryCompile(body, variable, out var f, out var diagnostic)
            ? f
            : throw new Stop($"The expression could not be evaluated as a real function of {variable}: {diagnostic}");

    private static ExpressionNode Table(int rows, params IReadOnlyList<double>[] columns)
    {
        var entries = new ExpressionNode[rows * columns.Length];
        for (var i = 0; i < rows; i++)
            for (var j = 0; j < columns.Length; j++)
                entries[i * columns.Length + j] = NumericalOperations.Number(columns[j][i]);
        return new MatrixExpression(rows, columns.Length, entries);
    }

    private static ExpressionNode Vector(IEnumerable<double> values) => Ex.Fn("vector", [.. values.Select(NumericalOperations.Number)]);

    private static string RigorousNote(string what)
        => $"{SpectralCodes.RigorousIntervalsMissing}: {what}; a certified result needs an interval enclosure of the discretization error, and no interval provider is registered.";

    // ---- chebdiffmat ------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult MatrixCall(FunctionExpression call)
    {
        var n = Whole(call.Arguments[0], "point count N", 1, MaximumListedMatrixN);
        if (n < SpectralDifferentiation.MinimumN)
            throw new SpectralException(SpectralCodes.InvalidArgument, "N = 1 is too small: one interval cannot carry a boundary condition at each end; N must be at least 2.");
        var d = SpectralDifferentiation.ChebyshevMatrix(n);
        var entries = new ExpressionNode[(n + 1) * (n + 1)];
        for (var i = 0; i <= n; i++) for (var j = 0; j <= n; j++) entries[i * (n + 1) + j] = NumericalOperations.Number(d[i, j]);
        var rowSum = 0.0;
        for (var i = 0; i <= n; i++)
        {
            var sum = 0.0;
            for (var j = 0; j <= n; j++) sum += d[i, j];
            rowSum = Math.Max(rowSum, Math.Abs(sum));
        }
        var norm = SpectralDifferentiation.NormInfinity(d);
        var notes = new List<string>
        {
            $"Rows and columns follow the points x_j = cos(πj/{I(n)}), j = 0..{I(n)}, from x_0 = 1 down to x_{I(n)} = −1.",
            "Off the diagonal D_ij = (c_i/c_j)(−1)^(i+j)/(x_i − x_j) with c_0 = c_N = 2 and c_j = 1 otherwise; each diagonal entry is the negative sum of the rest of its row, so constants differentiate to zero.",
            $"Largest row sum in floating point: {G3(rowSum)}. ‖D‖∞ = {G(norm)}, growing like N²; the corner entries are ±(2N² + 1)/6 = ±{G((2.0 * n * n + 1) / 6)}.",
            "The entries are decimal values, not exact: each is computed in floating point from the trigonometric form of x_i − x_j.",
        };
        return ApproximationOperations.Report(MatrixName, new MatrixExpression(n + 1, n + 1, entries), ApproximationStatus.Numerical, notes);
    }

    // ---- chebdiff and fourierdiff -----------------------------------------------------------------------------------------------------------------

    private static SymbolicResult ChebyshevCall(FunctionExpression call)
    {
        var x = Variable(call.Arguments[1], "second argument");
        var a = Number(call.Arguments[2], "lower end");
        var b = Number(call.Arguments[3], "upper end");
        if (!(a < b)) throw new Stop($"{SpectralCodes.InvalidArgument}: the interval needs a lower end below the upper end.");
        var n = Whole(call.Arguments[4], "point count N", 1, MaximumListedChebyshevN);
        if (n < SpectralDifferentiation.MinimumN)
            throw new SpectralException(SpectralCodes.InvalidArgument, "N = 1 is too small: one interval cannot carry a boundary condition at each end; N must be at least 2.");
        var order = call.Arguments.Length == 6 ? Whole(call.Arguments[5], "derivative order k", 1, SpectralDifferentiation.MaximumOrder) : 1;
        var f = Function(call.Arguments[0], x);
        var (result, convergence) = SpectralDifferentiation.ChebyshevWithConvergence(f, a, b, n, order);
        var notes = new List<string>
        {
            $"The entries are f{Prime(order)}(x_j), j = 0..{I(n)}, at the Chebyshev–Gauss–Lobatto points x_j = (a + b)/2 + (b − a)/2·cos(πj/{I(n)}), from x_0 = {G(b)} down to x_{I(n)} = {G(a)}.",
            $"The interval [{G(a)}, {G(b)}] is mapped affinely to [−1, 1]; the derivative is rescaled by the Jacobian (2/(b − a))^{I(order)} = {G(Math.Pow(2 / (b - a), order))}.",
            $"Roundoff estimate: ε·‖D^{I(order)}‖∞·max|f| = {G3(result.RoundoffEstimate)}, with ‖D^{I(order)}‖∞ = {G3(result.OperatorNorm)} (the matrix norm grows like N^{I(2 * order)}).",
            convergence.Describe(),
        };
        return Differentiated(ChebyshevName, Vector(result.Values), convergence, notes);
    }

    private static SymbolicResult FourierCall(FunctionExpression call)
    {
        var x = Variable(call.Arguments[1], "second argument");
        var n = Whole(call.Arguments[2], "point count N", 1, MaximumListedFourierN);
        if (n < SpectralDifferentiation.MinimumN)
            throw new SpectralException(SpectralCodes.InvalidArgument, "N = 1 is too small: a periodic grid needs at least two points to carry a derivative.");
        var order = call.Arguments.Length == 4 ? Whole(call.Arguments[3], "derivative order k", 1, SpectralDifferentiation.MaximumOrder) : 1;
        var f = Function(call.Arguments[0], x);
        var start = f(0);
        var end = f(2 * Math.PI);
        var scale = 1.0;
        for (var j = 0; j < 64; j++) scale = Math.Max(scale, Math.Abs(f(2 * Math.PI * j / 64)));
        if (!double.IsFinite(start) || !double.IsFinite(end) || Math.Abs(end - start) > 1e-10 * scale)
            throw new SpectralException(SpectralCodes.NotPeriodic, $"f(0) = {G(start)} and f(2π) = {G(end)} differ, so f is not 2π-periodic; Fourier differentiation would see a jump at the ends. Use chebdiff for a function on an interval.");
        var (result, convergence) = SpectralDifferentiation.FourierWithConvergence(f, n, order);
        var notes = new List<string>
        {
            $"The entries are f{Prime(order)}(x_j) at x_j = 2πj/{I(n)}, j = 0..{I(n - 1)}; the transform is multiplied by (ik)^{I(order)} in Fourier space by the transforms provider's FFT.",
            (order & 1) == 1 && (n & 1) == 0
                ? $"The derivative is odd and N is even, so the Nyquist mode k = {I(n / 2)} is set to zero; the largest imaginary part left after the inverse transform is {G3(result.LargestImaginaryPart)}."
                : $"The largest imaginary part left after the inverse transform is {G3(result.LargestImaginaryPart)}.",
            $"Roundoff estimate: ε·(N/2)^{I(order)}·log₂N·max|f| = {G3(result.RoundoffEstimate)}.",
            convergence.Describe(),
        };
        return Differentiated(FourierName, Vector(result.Values), convergence, notes);
    }

    private static string Prime(int order) => order switch { 1 => "′", 2 => "″", 3 => "‴", _ => $"⁽{I(order)}⁾" };

    private static SymbolicResult Differentiated(string operation, ExpressionNode answer, ObservedConvergence convergence, List<string> notes)
    {
        var status = ApproximationStatus.Numerical;
        switch (convergence.Kind)
        {
            case ConvergenceKind.Geometric:
                notes.Add(RigorousNote("geometric convergence for analytic data is observed here, not proven"));
                break;
            case ConvergenceKind.Resolved:
                notes.Add(RigorousNote("the data are resolved at this N to roundoff, which is observed, not proven"));
                break;
            case ConvergenceKind.Algebraic:
                notes.Add("The data are not smooth enough for spectral accuracy; the error falls only algebraically, at the observed order.");
                break;
            default:
                status = ApproximationStatus.Unverified;
                notes.Add($"{SpectralCodes.Unverified}: no convergence was observed between successive N, so the values are not checked.");
                break;
        }
        return ApproximationOperations.Report(operation, answer, status, notes);
    }

    // ---- bvpspectral ------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult BoundaryCall(FunctionExpression call)
    {
        var x = Variable(call.Arguments[4], "fifth argument");
        string[] names = ["coefficient p", "coefficient q", "coefficient r", "right side f"];
        for (var k = 0; k < 4; k++) RequireOrdinary(call.Arguments[k], x, names[k]);
        if (IsInfinity(call.Arguments[5]) || IsInfinity(call.Arguments[6]))
            throw new Stop($"{SpectralCodes.SingularSturmLiouville}: an infinite interval is a singular problem, which this collocation does not handle.");
        var a = Number(call.Arguments[5], "left end a");
        var b = Number(call.Arguments[6], "right end b");
        if (!(a < b)) throw new Stop($"{SpectralCodes.InvalidArgument}: the interval needs a left end below the right end.");
        var ya = Number(call.Arguments[7], "left value ya");
        var yb = Number(call.Arguments[8], "right value yb");
        double? point = null;
        if (call.Arguments.Length == 10)
        {
            var x0 = Number(call.Arguments[9], "point x0");
            if (x0 < a || x0 > b) throw new Stop($"{SpectralCodes.InvalidArgument}: the point x0 = {G(x0)} must lie in [{G(a)}, {G(b)}].");
            point = x0;
        }
        var (p, q, r, f) = (Function(call.Arguments[0], x), Function(call.Arguments[1], x), Function(call.Arguments[2], x), Function(call.Arguments[3], x));
        var regularity = RequireLeadingCoefficient(call.Arguments[0], x, p, a, b);
        var solution = SpectralCollocation.BoundaryValue(p, q, r, f, a, b, ya, yb);
        var notes = new List<string>();
        ExpressionNode answer;
        if (point is { } at)
        {
            answer = NumericalOperations.Number(SpectralDifferentiation.Interpolate(solution.Nodes, solution.Values, at));
            notes.Add($"The value y({G(at)}) of the solution of p y'' + q y' + r y = f, y({G(a)}) = {G(ya)}, y({G(b)}) = {G(yb)}, from the barycentric interpolant through the collocation values.");
        }
        else
        {
            var xs = new double[TabulatedPoints];
            var ys = new double[TabulatedPoints];
            for (var k = 0; k < TabulatedPoints; k++)
            {
                xs[k] = k == TabulatedPoints - 1 ? b : a + (b - a) * k / (TabulatedPoints - 1);
                ys[k] = SpectralDifferentiation.Interpolate(solution.Nodes, solution.Values, xs[k]);
            }
            answer = Table(TabulatedPoints, xs, ys);
            notes.Add($"Rows are (x, y(x)) at {I(TabulatedPoints)} equally spaced points of [{G(a)}, {G(b)}], from the barycentric interpolant through the collocation values.");
        }
        notes.Add($"Chebyshev collocation at N = {I(solution.N)}: the interior rows of p D² + q D + r on the Gauss–Lobatto points mapped to [{G(a)}, {G(b)}], with the two boundary values imposed by deleting the first and last rows and moving their columns to the right side.");
        notes.Add($"Agreement between N = {I(solution.N / 2)} and N = {I(solution.N)} on the shared nodes: {G3(solution.Agreement)}; roundoff estimate {G3(solution.RoundoffEstimate)}.");
        notes.Add(solution.Convergence.Describe());
        var status = ApproximationStatus.Numerical;
        if (!solution.Converged)
        {
            status = ApproximationStatus.ResourceLimited;
            notes.Add($"{SpectralCodes.ResourceLimited}: the solutions did not agree to the tolerance before N reached {I(SpectralCollocation.MaximumN)}, the largest N of the doubling.");
        }
        else notes.Add(RigorousNote("the agreement between successive N is observed, not an enclosure of the error"));
        if (regularity is not null)
        {
            status = ApproximationStatusesWeakest(status, ApproximationStatus.Conditional);
            notes.Add(regularity);
        }
        return ApproximationOperations.Report(BoundaryName, answer, status, notes);
    }

    /// <summary>
    /// Checks that the leading coefficient has no zero or pole on [a, b]: exactly when it is a rational function with rational ends, otherwise by
    /// sampling, in which case the condition is returned as a note and the result is conditional on it.
    /// </summary>
    private static string? RequireLeadingCoefficient(ExpressionNode node, string variable, Func<double, double> p, double a, double b)
    {
        if (AnalyticOperations.TryRationalFunction(node, variable, out var exact) && TryRationalEnd(a, out var ra) && TryRationalEnd(b, out var rb))
        {
            if (SturmLiouvilleRealRoots.CountInterior(exact.Den, ra, rb) > 0 || exact.Den.Evaluate(ra) == Rational.Zero || exact.Den.Evaluate(rb) == Rational.Zero)
                throw new Stop($"{SpectralCodes.SingularSturmLiouville}: the leading coefficient p has a pole on [{G(a)}, {G(b)}], so the problem is singular.");
            if (exact.IsZero || SturmLiouvilleRealRoots.CountInterior(exact.Num, ra, rb) > 0 || exact.Num.Evaluate(ra) == Rational.Zero || exact.Num.Evaluate(rb) == Rational.Zero)
                throw new Stop($"{SpectralCodes.SingularSturmLiouville}: the leading coefficient p vanishes on [{G(a)}, {G(b)}], so the problem is singular.");
            return null;
        }
        const int samples = 4096;
        var sign = 0;
        for (var k = 0; k <= samples; k++)
        {
            var value = p(a + (b - a) * k / samples);
            if (!double.IsFinite(value)) throw new Stop($"{SpectralCodes.SingularSturmLiouville}: the leading coefficient p is not finite at x = {G(a + (b - a) * k / samples)}, so the problem is singular.");
            var s = Math.Sign(value);
            if (s == 0 || (sign != 0 && s != sign)) throw new Stop($"{SpectralCodes.SingularSturmLiouville}: the leading coefficient p vanishes on [{G(a)}, {G(b)}], so the problem is singular.");
            sign = s;
        }
        return $"Condition: the leading coefficient p is not a rational function with rational ends, so its freedom from zeros and poles on [{G(a)}, {G(b)}] was checked at {I(samples + 1)} sample points only, not decided exactly.";
    }

    private static bool TryRationalEnd(double value, out Rational exact)
    {
        exact = Rational.Zero;
        if (value != Math.Round(value * 1024) / 1024) return false;
        exact = new Rational(new BigInteger(Math.Round(value * 1024)), 1024);
        return true;
    }

    private static ApproximationStatus ApproximationStatusesWeakest(ApproximationStatus a, ApproximationStatus b) => ApproximationStatuses.Weakest(a, b);

    // ---- eigspectral ------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult EigenCall(FunctionExpression call)
    {
        var x = Variable(call.Arguments[3], "fourth argument");
        string[] names = ["coefficient p", "coefficient q", "weight w"];
        for (var k = 0; k < 3; k++) RequireOrdinary(call.Arguments[k], x, names[k]);
        if (IsInfinity(call.Arguments[4]) || IsInfinity(call.Arguments[5]))
            throw new Stop($"{SpectralCodes.SingularSturmLiouville}: an infinite interval makes the Sturm–Liouville problem singular, which is unsupported here as in sturmliouville.");
        var a = Number(call.Arguments[4], "left end a");
        var b = Number(call.Arguments[5], "right end b");
        if (!(a < b)) throw new Stop($"{SpectralCodes.InvalidArgument}: the interval needs a left end below the right end.");
        var count = Whole(call.Arguments[6], "number of eigenvalues n", 1, MaximumModes);
        int? fixedN = call.Arguments.Length == 8 ? Whole(call.Arguments[7], "point count N", 1, SpectralCollocation.MaximumN * 4) : null;
        if (fixedN is 1)
            throw new SpectralException(SpectralCodes.InvalidArgument, "N = 1 is too small: one interval cannot carry a boundary condition at each end; N must be at least 2.");
        var regularity = Regularity(call, x, a, b);
        var (p, q, w) = (Function(call.Arguments[0], x), Function(call.Arguments[1], x), Function(call.Arguments[2], x));
        var solution = fixedN is { } n
            ? SpectralCollocation.EigenAt(p, q, w, a, b, count, n)
            : SpectralCollocation.Eigen(p, q, w, a, b, count);
        var notes = new List<string>
        {
            $"The first {I(count)} eigenvalues, in increasing order, of -(p u')' + q u = λ w u on [{G(a)}, {G(b)}] with u = 0 at both ends, by Chebyshev collocation at N = {I(solution.N)}.",
            "The operator is A = −D·diag(p)·D + diag(q) with the boundary rows and columns removed after the product, and B = diag(w); the eigenvalues of B⁻¹A come from a dense real Schur form and each eigenvector from inverse iteration.",
            $"Modes up to about 2N/π are resolved: {I(SpectralCollocation.ResolvedModes(solution.N))} at N = {I(solution.N)}.",
        };
        var status = ApproximationStatus.Numerical;
        foreach (var pair in solution.Pairs)
        {
            var residual = $"residual ‖Av − λBv‖∞ = {G3(pair.Residual)} (relative {G3(pair.RelativeResidual)})";
            if (pair.Reliable) notes.Add($"Mode {I(pair.Index)}: λ = {G(pair.Value)}, {residual}.");
            else
            {
                var why = pair.Index > SpectralCollocation.ResolvedModes(solution.N)
                    ? $"it lies beyond the {I(SpectralCollocation.ResolvedModes(solution.N))} modes resolved at N = {I(solution.N)}"
                    : Math.Abs(pair.ImaginaryPart) > 1e-8 * Math.Max(1, Math.Abs(pair.Value))
                        ? $"its imaginary part {G3(pair.ImaginaryPart)} is not negligible"
                        : "its residual is above the limit";
                notes.Add($"{SpectralCodes.Unreliable}: mode {I(pair.Index)}, λ = {G(pair.Value)}, {residual}; {why}.");
                status = ApproximationStatus.Unverified;
            }
        }
        if (fixedN is not null)
        {
            if (status == ApproximationStatus.Numerical) status = ApproximationStatus.Estimate;
            notes.Add("The N was given, so no refinement check was made: the values are not compared with a larger N, and the residual alone does not measure their error.");
        }
        else if (solution.Converged)
        {
            notes.Add($"N was doubled through {string.Join(", ", solution.Sizes.Select(I))}; the last two agree to {G3(solution.Agreement)} (relative).");
            if (status == ApproximationStatus.Numerical) notes.Add(RigorousNote("the geometric convergence of the eigenvalues is observed, not proven"));
        }
        else
        {
            status = ApproximationStatusesWeakest(status, ApproximationStatus.ResourceLimited);
            notes.Add($"{SpectralCodes.ResourceLimited}: the eigenvalues did not agree to {G3(SpectralCollocation.Tolerance)} before N reached {I(SpectralCollocation.MaximumN)} (N tried: {string.Join(", ", solution.Sizes.Select(I))}).");
        }
        if (regularity is not null)
        {
            status = ApproximationStatusesWeakest(status, ApproximationStatus.Conditional);
            notes.Add(regularity);
        }
        var answer = Ex.Fn("vector", [.. solution.Pairs.Select(static pair => NumericalOperations.Number(pair.Value))]);
        return ApproximationOperations.Report(EigenName, answer, status, notes);
    }

    /// <summary>
    /// The regularity of the Sturm–Liouville problem: decided exactly, by the same check sturmliouville uses, when p, q and w are rational functions and
    /// the ends are rational; otherwise checked by sampling, in which case the condition is returned for the notes.
    /// </summary>
    private static string? Regularity(FunctionExpression call, string x, double a, double b)
    {
        if (AnalyticOperations.TryRationalFunction(call.Arguments[0], x, out var p)
            && AnalyticOperations.TryRationalFunction(call.Arguments[1], x, out var q)
            && AnalyticOperations.TryRationalFunction(call.Arguments[2], x, out var w)
            && TryRationalEnd(a, out var ra) && TryRationalEnd(b, out var rb))
        {
            var verdict = SturmLiouvilleRegularity.Verify(SturmLiouvilleProblem.Separated(p, q, w, ra, rb, SturmLiouvilleBoundary.Dirichlet, SturmLiouvilleBoundary.Dirichlet));
            return verdict.Refusal switch
            {
                SturmLiouvilleRefusal.None => null,
                SturmLiouvilleRefusal.InfiniteInterval or SturmLiouvilleRefusal.SingularEndpoint or SturmLiouvilleRefusal.PoleInInterval
                    => throw new Stop($"{SpectralCodes.SingularSturmLiouville}: {verdict.Reason}"),
                _ => throw new Stop($"{SpectralCodes.InvalidArgument}: {verdict.Reason}"),
            };
        }
        var (pf, qf, wf) = (Function(call.Arguments[0], x), Function(call.Arguments[1], x), Function(call.Arguments[2], x));
        const int samples = 4096;
        for (var k = 0; k <= samples; k++)
        {
            var t = a + (b - a) * k / samples;
            var (pv, qv, wv) = (pf(t), qf(t), wf(t));
            if (!double.IsFinite(pv) || !double.IsFinite(qv) || !double.IsFinite(wv))
                throw new Stop($"{SpectralCodes.SingularSturmLiouville}: a coefficient is not finite at x = {G(t)}, so the problem is singular.");
            if (pv <= 0 || wv <= 0)
                throw new Stop((k == 0 || k == samples) && (pv == 0 || wv == 0)
                    ? $"{SpectralCodes.SingularSturmLiouville}: p or w vanishes at the end x = {G(t)}, so the problem is singular."
                    : $"{SpectralCodes.InvalidArgument}: p and w must be positive on the interval; one is {(pv <= 0 ? G(pv) : G(wv))} at x = {G(t)}.");
        }
        return $"Condition: the coefficients are not all rational functions with rational ends, so regularity (p > 0 and w > 0, no poles) was checked at {I(samples + 1)} sample points only, not decided exactly.";
    }

    // ---- talbot, stehfest and invlaplacen ---------------------------------------------------------------------------------------------------------

    /// <summary>The transform F(s) read from the call: its variable, the time t > 0, its complex and real evaluators and its singularity map.</summary>
    private sealed record Transform(ExpressionNode Expression, string Variable, double T, Func<Complex, Complex> Complex, Func<double, double> Real, SingularityMap Singularities);

    private static Transform ReadTransform(FunctionExpression call)
    {
        var s = Variable(call.Arguments[1], "second argument");
        foreach (var n in call.Arguments[0].TraversePreOrder())
            if (n is SymbolExpression { Name: var name } && name != s && name is not ("pi" or "e"))
                throw new Stop($"{SpectralCodes.InvalidArgument}: F may depend only on {s}; it also depends on {name}.");
        var t = Number(call.Arguments[2], "time t");
        if (!(t > 0)) throw new Stop($"{SpectralCodes.InvalidArgument}: the inverse transform is evaluated at a time t > 0; t = {G(t)} is not.");
        var complex = LaplaceInversion.Compile(call.Arguments[0], s)
            ?? throw new Stop($"The transform could not be evaluated as a complex function of {s}.");
        var real = Function(call.Arguments[0], s);
        return new Transform(call.Arguments[0], s, t, complex, real, LaplaceInversion.Analyze(call.Arguments[0], s));
    }

    /// <summary>The order argument: a whole number, or auto for the automatic choice (null).</summary>
    private static int? Order(FunctionExpression call, string what, int minimum, int maximum)
    {
        if (call.Arguments.Length < 4) return null;
        if (call.Arguments[3] is SymbolExpression { Name: "auto" }) return null;
        return Whole(call.Arguments[3], what, minimum, maximum);
    }

    private static int Digits(FunctionExpression call, int index, int fallback)
        => call.Arguments.Length > index ? Whole(call.Arguments[index], "number of digits", 1, 1000) : fallback;

    private static SymbolicResult TalbotCall(FunctionExpression call)
    {
        var transform = ReadTransform(call);
        var m = Order(call, "node count M", 1, LaplaceInversion.MaximumTalbotM);
        if (m == 1) throw new SpectralException(SpectralCodes.InvalidArgument, "M = 1 is meaningless for the Talbot sum; M must be at least 2.");
        var digits = Digits(call, 4, LaplaceInversion.DefaultTalbotDigits);
        var (result, met) = m is { } fixedM
            ? Met(LaplaceInversion.Talbot(transform.Complex, transform.Singularities, transform.T, fixedM), digits)
            : LaplaceInversion.TalbotAutomatic(transform.Complex, transform.Singularities, transform.T, digits);
        return Inverted(TalbotName, transform, result, met, m is null, digits);
    }

    private static SymbolicResult StehfestCall(FunctionExpression call)
    {
        var transform = ReadTransform(call);
        var n = Order(call, "term count N", 1, LaplaceInversion.MaximumStehfestN);
        if (n is { } given && (given < 4 || (given & 1) == 1)) LaplaceInversion.StehfestWeights(given);
        var digits = Digits(call, 4, LaplaceInversion.DefaultStehfestDigits);
        var (result, met) = n is { } fixedN
            ? Met(LaplaceInversion.Stehfest(transform.Real, transform.Singularities, transform.T, fixedN), digits)
            : LaplaceInversion.StehfestAutomatic(transform.Real, transform.Singularities, transform.T, digits);
        return Inverted(StehfestName, transform, result, met, n is null, digits);
    }

    private static (LaplaceInversionResult, bool) Met(LaplaceInversionResult result, int digits)
        => (result, result.ErrorEstimate <= LaplaceInversion.Tolerance(digits, result.Value));

    /// <summary>
    /// The report of one inversion. An invalid contour is refused. Otherwise the status is numerical when the estimate meets the tolerance; an estimate
    /// above it is an estimate at a given order and resource-limited when the automatic choice could not raise the order further; more digits than
    /// double carries is resource-limited; an unchecked contour makes the result conditional. The weakest status wins.
    /// </summary>
    private static SymbolicResult Inverted(string operation, Transform transform, LaplaceInversionResult result, bool met, bool automatic, int digits)
    {
        if (result.Contour == ContourValidity.Invalid) throw new SpectralException(SpectralCodes.InvalidContour, result.ContourReason + $" at t = {G(transform.T)}.");
        var notes = InversionNotes(transform, result, digits);
        var status = ApproximationStatus.Numerical;
        if (digits > LaplaceInversion.MaximumDoubleDigits)
        {
            status = ApproximationStatus.ResourceLimited;
            notes.Add($"{SpectralCodes.ResourceLimited}: {I(digits)} digits were asked for and double carries about {LaplaceInversion.DoubleDigits:0.##}; the value is the best double-precision one. {SpectralCodes.MultiprecisionMissing}: more digits need multiprecision arithmetic, and no multiprecision provider is registered.");
        }
        else if (!met)
        {
            if (automatic)
            {
                status = ApproximationStatus.ResourceLimited;
                notes.Add($"{SpectralCodes.ResourceLimited}: no order up to {I(result.Method == "fixed Talbot" ? LaplaceInversion.AutomaticTalbotLimit : LaplaceInversion.AutomaticStehfestLimit)} brought the estimate within the tolerance {G3(LaplaceInversion.Tolerance(digits, result.Value))}; the value is the order with the smallest estimate. {SpectralCodes.MultiprecisionMissing}: a higher order needs more working digits than double, and no multiprecision provider is registered.");
            }
            else
            {
                status = ApproximationStatus.Estimate;
                notes.Add($"The error estimate {G3(result.ErrorEstimate)} is above the tolerance {G3(LaplaceInversion.Tolerance(digits, result.Value))} for {I(digits)} digits, so the value may have fewer correct digits.");
            }
        }
        if (result.Contour == ContourValidity.Unchecked)
        {
            status = ApproximationStatuses.Weakest(status, ApproximationStatus.Conditional);
            notes.Add($"{SpectralCodes.ContourUnchecked}: {result.ContourReason}, so the contour could not be checked; the value holds only if every singularity of F lies to the left of it.");
        }
        notes.Add(RigorousNote("the error figure is the larger change between lower orders plus a roundoff allowance, an estimate rather than a bound"));
        return ApproximationOperations.Report(operation, NumericalOperations.Number(result.Value), status, notes);
    }

    private static List<string> InversionNotes(Transform transform, LaplaceInversionResult result, int digits)
    {
        var talbot = result.Method == "fixed Talbot";
        var notes = new List<string>
        {
            talbot
                ? $"Method: fixed Talbot with M = {I(result.Order)} nodes on the contour s(θ) = rθ(cot θ + i), r = 2M/(5t) = {G(2.0 * result.Order / (5 * transform.T))}, at t = {G(transform.T)}."
                : $"Method: Gaver–Stehfest with N = {I(result.Order)} terms (M = {I(result.Order / 2)} Gaver functionals) at the real nodes i·ln 2/t, at t = {G(transform.T)}; the weights are exact rationals, the largest |V_i| = {G3(result.LargestWeight)}.",
            $"Error estimate: {G3(result.ErrorEstimate)} = {G3(result.TruncationEstimate)} ({Changes(result.Order, talbot ? "M" : "N", talbot ? 2 : 4)}) + {G3(result.RoundoffEstimate)} (roundoff). It is an estimate, not a bound. Tolerance for {I(digits)} digits: {G3(LaplaceInversion.Tolerance(digits, result.Value))}.",
            $"Precision: IEEE double, about {LaplaceInversion.DoubleDigits:0.##} digits. For a good transform the Abate–Valkó rule of thumb gives about {result.DigitsRule:0.#} correct digits from this order with about {result.PrecisionRule:0.#} digits of working precision.",
            $"Contour check: {result.ContourReason}.",
        };
        if (result.PrecisionRule > LaplaceInversion.DoubleDigits)
            notes.Add($"{SpectralCodes.MultiprecisionMissing}: this order calls for about {result.PrecisionRule:0.#} working digits, more than double carries, so cancellation in the sum can cost digits; the error estimate includes the roundoff allowance. No multiprecision provider is registered.");
        if (!transform.Singularities.GoodClass)
            notes.Add($"{SpectralCodes.NoDigitGuarantee}: F is outside the good-transform class ({transform.Singularities.GoodClassReason()}), so the digit counts above do not apply; only the error estimate speaks for the value.");
        return notes;
    }

    private static string Changes(int order, string letter, int smallest)
    {
        var orders = LaplaceInversion.ComparisonOrders(order, smallest);
        return orders.Length == 1
            ? $"change from {letter} = {I(orders[0])}"
            : $"larger change from {letter} = {I(orders[0])} and from {letter} = {I(orders[0])} to {I(orders[1])}";
    }

    private static SymbolicResult InversionCall(FunctionExpression call)
    {
        var transform = ReadTransform(call);
        var digits = Digits(call, 3, LaplaceInversion.DefaultStehfestDigits);
        var (talbotRun, talbotFailure) = Attempt(() => LaplaceInversion.TalbotAutomatic(transform.Complex, transform.Singularities, transform.T, digits));
        var (stehfestRun, stehfestFailure) = Attempt(() => LaplaceInversion.StehfestAutomatic(transform.Real, transform.Singularities, transform.T, digits));
        if (talbotRun is null && stehfestRun is null) throw talbotFailure!;
        if (talbotRun is null || stehfestRun is null)
            return SingleInversion(transform, digits, (talbotRun ?? stehfestRun)!.Value, (talbotFailure ?? stehfestFailure)!);
        var (talbot, talbotMet) = talbotRun.Value;
        var (stehfest, stehfestMet) = stehfestRun.Value;
        var talbotValid = talbot.Contour != ContourValidity.Invalid;
        var stehfestValid = stehfest.Contour != ContourValidity.Invalid;
        if (!talbotValid && !stehfestValid)
            throw new SpectralException(SpectralCodes.InvalidContour, $"neither method applies at t = {G(transform.T)}: {talbot.ContourReason}; and {stehfest.ContourReason}.");
        var difference = talbotValid && stehfestValid ? Math.Abs(talbot.Value - stehfest.Value) : double.NaN;
        var tolerance = LaplaceInversion.Tolerance(digits, talbotValid ? talbot.Value : stehfest.Value);
        var agree = talbotValid && stehfestValid && difference <= Math.Max(talbot.ErrorEstimate + stehfest.ErrorEstimate, tolerance);
        LaplaceInversionResult chosen;
        bool met;
        var verdict = new List<string>();
        var unverified = false;
        if (!talbotValid || !stehfestValid)
        {
            (chosen, met) = talbotValid ? (talbot, talbotMet) : (stehfest, stehfestMet);
            var other = talbotValid ? stehfest : talbot;
            verdict.Add($"Only {chosen.Method} applies: {other.ContourReason}. No cross-check between the methods was possible.");
        }
        else if (agree)
        {
            (chosen, met) = talbot.ErrorEstimate <= stehfest.ErrorEstimate ? (talbot, talbotMet) : (stehfest, stehfestMet);
            verdict.Add($"Cross-check: fixed Talbot (M = {I(talbot.Order)}) gives {G(talbot.Value)} and Gaver–Stehfest (N = {I(stehfest.Order)}) gives {G(stehfest.Value)}; they differ by {G3(difference)}, within their estimates. The answer is the {chosen.Method} value, which has the smaller estimate.");
        }
        else if (talbotMet != stehfestMet)
        {
            // the difference exceeds the sum of the two estimates, so at least one estimate understates its error, and which one cannot be told
            // from the sums alone: the value of the method that met its tolerance is given, but the answer is unverified
            (chosen, met) = talbotMet ? (talbot, true) : (stehfest, true);
            unverified = true;
            verdict.Add($"{SpectralCodes.Unverified}: fixed Talbot (M = {I(talbot.Order)}) gives {G(talbot.Value)} with estimate {G3(talbot.ErrorEstimate)} and Gaver–Stehfest (N = {I(stehfest.Order)}) gives {G(stehfest.Value)} with estimate {G3(stehfest.ErrorEstimate)}; they differ by {G3(difference)}, more than the two estimates together, so at least one estimate is wrong. Only {chosen.Method} meets its tolerance, so its value is given, but it is not confirmed.");
        }
        else
        {
            (chosen, met) = talbot.ErrorEstimate <= stehfest.ErrorEstimate ? (talbot, talbotMet) : (stehfest, stehfestMet);
            unverified = true;
            verdict.Add($"{SpectralCodes.Unverified}: fixed Talbot (M = {I(talbot.Order)}) gives {G(talbot.Value)} with estimate {G3(talbot.ErrorEstimate)} and Gaver–Stehfest (N = {I(stehfest.Order)}) gives {G(stehfest.Value)} with estimate {G3(stehfest.ErrorEstimate)}; they differ by {G3(difference)}, beyond the tolerance, and {(talbotMet ? "both meet their own tolerances" : "neither meets its own tolerance")}, so neither can be preferred.");
        }
        unverified |= CheckExact(transform, chosen, tolerance, verdict);
        return Combined(transform, chosen, met, digits, verdict, unverified);
    }

    /// <summary>The combined report: the verdict notes, then the notes of the chosen method's report after its summary and status line; the weakest status wins.</summary>
    private static SymbolicResult Combined(Transform transform, LaplaceInversionResult chosen, bool met, int digits, List<string> verdict, bool unverified)
    {
        var result = Inverted(InversionName, transform, chosen, met, true, digits);
        // The report opens with its summary sentence and status line; the combined report writes its own, so only the notes after them are kept.
        var notes = new List<string>(verdict);
        notes.AddRange(result.Notes!.Skip(StatusIndex(result) + 1));
        var status = unverified ? ApproximationStatuses.Weakest(ApproximationStatus.Unverified, StatusOf(result)) : StatusOf(result);
        return ApproximationOperations.Report(InversionName, result.Expression!, status, notes);
    }

    /// <summary>Compares the chosen value with the exact inverse from the transforms provider when there is one; true when they disagree beyond the estimate.</summary>
    private static bool CheckExact(Transform transform, LaplaceInversionResult chosen, double tolerance, List<string> verdict)
    {
        if (ExactInverse(transform) is not { } exact) return false;
        var gap = Math.Abs(exact.Value - chosen.Value);
        if (gap <= Math.Max(chosen.ErrorEstimate, tolerance))
        {
            verdict.Add($"The exact inverse {exact.Text} from invlaplace gives {G(exact.Value)} at t = {G(transform.T)}, within {G3(gap)} of the answer.");
            return false;
        }
        verdict.Add($"{SpectralCodes.Unverified}: the exact inverse {exact.Text} from invlaplace gives {G(exact.Value)} at t = {G(transform.T)}, {G3(gap)} from the answer, beyond its estimate.");
        return true;
    }

    /// <summary>One method's automatic run, or the refusal it ended in when F was not finite at one of its nodes.</summary>
    private static ((LaplaceInversionResult, bool)? Run, SpectralException? Failure) Attempt(Func<(LaplaceInversionResult, bool)> run)
    {
        try { return (run(), null); }
        catch (SpectralException failure) when (failure.Code == SpectralCodes.NonFiniteValue) { return (null, failure); }
    }

    /// <summary>The report when only one method could evaluate F at its nodes: no cross-check between the methods is possible.</summary>
    private static SymbolicResult SingleInversion(Transform transform, int digits, (LaplaceInversionResult Result, bool Met) run, SpectralException failure)
    {
        var (chosen, met) = run;
        if (chosen.Contour == ContourValidity.Invalid)
            throw new SpectralException(SpectralCodes.InvalidContour, $"neither method applies at t = {G(transform.T)}: {failure.Message.TrimEnd('.')}; and {chosen.ContourReason}.");
        var verdict = new List<string> { $"Only {chosen.Method} applies: {failure.Message} No cross-check between the methods was possible." };
        var unverified = CheckExact(transform, chosen, LaplaceInversion.Tolerance(digits, chosen.Value), verdict);
        return Combined(transform, chosen, met, digits, verdict, unverified);
    }

    private static int StatusIndex(SymbolicResult result)
    {
        var notes = result.Notes!;
        for (var i = 0; i < notes.Count; i++)
            foreach (var status in Enum.GetValues<ApproximationStatus>())
                if (notes[i] == ApproximationStatuses.StatusLine(status)) return i;
        throw new InvalidOperationException("The inversion report has no status line.");
    }

    private static ApproximationStatus StatusOf(SymbolicResult result)
    {
        var line = result.Notes![StatusIndex(result)];
        return Enum.GetValues<ApproximationStatus>().First(status => line == ApproximationStatuses.StatusLine(status));
    }

    /// <summary>The exact inverse from the transforms provider evaluated at t, or null when that provider gives none or it cannot be evaluated.</summary>
    private static (double Value, string Text)? ExactInverse(Transform transform)
    {
        var time = "t";
        while (Ex.Mentions(transform.Expression, time) || time == transform.Variable) time += "t";
        var inverse = TransformOperations.All.First(static op => op.Name == TransformOperations.InverseLaplace).Handler(
            Ex.Fn("invlaplace", transform.Expression, Ex.Sym(transform.Variable), Ex.Sym(time)), new SymbolicContext(AssumptionContext.Empty));
        if (!inverse.IsSuccess || inverse.Expression is null) return null;
        if (!DoubleFunction.TryCompile(inverse.Expression, time, out var f, out _)) return null;
        var value = f(transform.T);
        return double.IsFinite(value) ? (value, Ui.ReadableMathFormatter.Format(inverse.Expression)) : null;
    }
}
