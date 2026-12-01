using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using System.Text.RegularExpressions;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.SpecialFunctions;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.NumericalMethods.Approximation;

/// <summary>
/// Calculator calls for quadrature rules and approximation: gaussrule (Gauss rules by Golub–Welsch), kronrod (Gauss–Kronrod extensions), quadrule
/// (an integral by adaptive Gauss–Kronrod, adaptive Clenshaw–Curtis or double-exponential quadrature), chebfit and chebroots (adaptive Chebyshev series
/// and their real roots), qmc (quasi-Monte Carlo cubature on a box), minimax (best uniform approximation by the Remez exchange), pade (Padé approximants
/// from Taylor coefficients), aaa (rational approximation of samples by AAA) and sparsegrid (Smolyak cubature on a box). A floating-point value carries
/// its status and is never reported as decided; an error figure is always labelled as an estimate. Only an exact Padé approximant is an answer.
/// </summary>
internal static class ApproximationOperations
{
    internal const string GaussName = "gauss-rule";

    internal const string KronrodName = "gauss-kronrod-rule";

    internal const string QuadratureName = "quadrature-rule";

    internal const string ChebyshevFitName = "chebyshev-fit";

    internal const string ChebyshevRootsName = "chebyshev-roots";

    internal const string QmcName = "quasi-monte-carlo";

    internal const string MinimaxName = "minimax-approximation";

    internal const string PadeName = "pade-approximant";

    internal const string AaaName = "aaa-approximation";

    internal const string SparseGridName = "sparse-grid-integral";

    /// <summary>The number of equally spaced samples aaa takes when no count is given.</summary>
    internal const int DefaultAaaSamples = 1000;

    /// <summary>The largest rule the calls list row by row. The modules accept more; a longer table is not useful in a calculator answer.</summary>
    internal const int MaximumListedPoints = 1000;

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (GaussName, "The nodes and weights of an n-point Gauss rule by Golub–Welsch: gaussrule(legendre, 3), or chebyshev, chebyshev2, jacobi with two exponents, gegenbauer with λ, laguerre with an optional exponent, hermite or hermitep", (e, _) => Guard(e, GaussName, "gaussrule", 2, 4, Gauss)),
        (KronrodName, "The nodes and weights of the Gauss–Kronrod extension of an n-point Gauss rule: kronrod(legendre, 7), with the same families as gaussrule", (e, _) => Guard(e, KronrodName, "kronrod", 2, 4, Kronrod)),
        (QuadratureName, "A numerical integral with a chosen rule family and an error estimate: quadrule(f, x, a, b) or the same with kronrod, cc or tanhsinh", (e, _) => Guard(e, QuadratureName, "quadrule", 4, 5, Quadrature)),
        (ChebyshevFitName, "An adaptive Chebyshev series for f on [a, b]: chebfit(f, x, a, b), or the same with split for a piecewise series", (e, _) => Guard(e, ChebyshevFitName, "chebfit", 4, 5, ChebyshevFit)),
        (ChebyshevRootsName, "The real roots of f on [a, b] from an adaptive Chebyshev series: chebroots(f, x, a, b), or the same with split", (e, _) => Guard(e, ChebyshevRootsName, "chebroots", 4, 5, ChebyshevRoots)),
        (QmcName, "A quasi-Monte Carlo integral over a box: qmc(f, vector(x, y), vector(a, c), vector(b, d), N), or the same with sobol, halton or lattice", (e, _) => Guard(e, QmcName, "qmc", 5, 6, Qmc)),
        (MinimaxName, "The best uniform approximation of f on [a, b] by the Remez exchange: minimax(f, x, a, b, n) for degree n, or minimax(f, x, a, b, m, n) for type (m, n)", (e, _) => Guard(e, MinimaxName, "minimax", 5, 6, MinimaxCall)),
        (PadeName, "The Padé approximant of type (m, n) at x = 0 from the Taylor coefficients of f: pade(f, x, m, n)", (e, _) => Guard(e, PadeName, "pade", 4, 4, PadeCall)),
        (AaaName, "A rational approximation of f on [a, b] by the AAA algorithm from equally spaced samples: aaa(f, x, a, b), or aaa(f, x, a, b, N) with N samples", (e, _) => Guard(e, AaaName, "aaa", 4, 5, AaaCall)),
        (SparseGridName, "A sparse grid integral over a box from nested Clenshaw–Curtis rules: sparsegrid(f, vector(x, y), vector(a, c), vector(b, d), level)", (e, _) => Guard(e, SparseGridName, "sparsegrid", 5, 5, SparseGridCall)),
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

    // ---- reporting -------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Turns a value and its status into a calculator result. Exact and certified values are answers; every floating-point status gives an incomplete
    /// result that still carries the value, with the status sentence in the notes.
    /// </summary>
    internal static SymbolicResult Report(string operation, ExpressionNode answer, ApproximationStatus status, IEnumerable<string> notes)
    {
        var (disposition, strength) = ApproximationStatuses.Report(status);
        return VariationsOperations.Report(operation, answer, disposition, strength, [], Detail(status), [ApproximationStatuses.StatusLine(status), .. notes], statusLine: false);
    }

    private static string Detail(ApproximationStatus status) => status switch
    {
        ApproximationStatus.Exact => "every step was done in exact arithmetic",
        ApproximationStatus.Certified => "an enclosure checked in exact arithmetic bounds the error",
        ApproximationStatus.Numerical => "computed in floating point, with no error bound",
        ApproximationStatus.Estimate => "computed in floating point; the error figure is an estimate, not a bound",
        ApproximationStatus.Probabilistic => "computed in floating point; the error figure is a confidence statement, not a bound",
        ApproximationStatus.Conditional => "the result holds only under the condition stated in the notes",
        ApproximationStatus.Unverified => "computed in floating point, and a check failed or could not be made",
        _ => "a size or iteration limit stopped the computation before it finished",
    };

    /// <summary>A refusal that keeps the module's code in front, so the reason can be read by a person and matched by a program.</summary>
    private static SymbolicResult Refused(string operation, string? code, string message)
    {
        var text = message.StartsWith("Refused: ", StringComparison.Ordinal) ? message["Refused: ".Length..] : message;
        text = Regex.Replace(text, @"\s*\bUse [^.]*\.", "").Trim();
        return SymbolicResult.Failed(code is null ? text : $"{code}: {text}", operation);
    }

    private static string G(double value) => value.ToString("G6", CultureInfo.InvariantCulture);

    private static string G3(double value) => value.ToString("G3", CultureInfo.InvariantCulture);

    // ---- argument reading --------------------------------------------------------------------------------------------------------------------------

    private static string? Word(ExpressionNode node) => node is SymbolExpression { Name: var name } ? name.ToLowerInvariant() : null;

    private static double Number(ExpressionNode node, string what)
        => NumericalOperations.TryConstant(node, out var value) ? value : throw new Stop($"The {what} must be a real number.");

    private static int Count(ExpressionNode node, string what, int maximum)
    {
        if (!NumericalOperations.TryConstant(node, out var value) || value != Math.Floor(value) || value < 1 || value > maximum)
            throw new Stop($"The {what} must be a whole number from 1 to {maximum.ToString(CultureInfo.InvariantCulture)}.");
        return (int)value;
    }

    /// <summary>A limit of integration: a real number, or inf, infinity, oo or ∞, with an optional minus sign.</summary>
    private static double Limit(ExpressionNode node, string what)
    {
        if (IsInfinity(node)) return double.PositiveInfinity;
        if (node is UnaryExpression { Operator: "-", Operand: var inner } && IsInfinity(inner)) return double.NegativeInfinity;
        return Number(node, what);
    }

    private static bool IsInfinity(ExpressionNode node) => Word(node) is "inf" or "infinity" or "oo" or "∞";

    private static string Variable(ExpressionNode node, string what)
        => node is SymbolExpression { Name: var name } ? name : throw new Stop($"The {what} must be a variable name.");

    private static Func<double, double> Function(ExpressionNode body, string variable)
        => DoubleFunction.TryCompile(body, variable, out var f, out var diagnostic)
            ? f
            : throw new Stop($"The expression could not be evaluated as a real function of {variable}: {diagnostic}");

    private static (double Lower, double Upper) Interval(FunctionExpression call)
    {
        var a = Number(call.Arguments[2], "lower end");
        var b = Number(call.Arguments[3], "upper end");
        if (!(a < b)) throw new Stop($"{ApproximationCodes.InvalidArgument}: the interval needs a lower end below the upper end.");
        return (a, b);
    }

    private static bool Split(FunctionExpression call)
    {
        if (call.Arguments.Length < 5) return false;
        return Word(call.Arguments[4]) == "split" ? true : throw new Stop("The fifth argument may only be split, which builds a piecewise series.");
    }

    private static ExpressionNode Vector(IEnumerable<double> values) => Ex.Fn("vector", [.. values.Select(NumericalOperations.Number)]);

    private static ExpressionNode Table(int rows, params IReadOnlyList<double>[] columns)
    {
        var entries = new ExpressionNode[rows * columns.Length];
        for (var i = 0; i < rows; i++)
            for (var j = 0; j < columns.Length; j++)
                entries[i * columns.Length + j] = NumericalOperations.Number(columns[j][i]);
        return new MatrixExpression(rows, columns.Length, entries);
    }

    // ---- gaussrule and kronrod ---------------------------------------------------------------------------------------------------------------------

    /// <summary>The recurrence coefficients of the family named by the first argument, with the parameters that follow the point count.</summary>
    private static RecurrenceCoefficients Family(FunctionExpression call, int count)
    {
        var family = Word(call.Arguments[0]) ?? throw new Stop("The first argument names the family: legendre, chebyshev, chebyshev2, jacobi, gegenbauer, laguerre, hermite or hermitep.");
        var parameters = call.Arguments.Length - 2;
        double Parameter(int k, string what) => Number(call.Arguments[2 + k], what);
        void Expect(int allowedFrom, int allowedTo, string shape)
        {
            if (parameters < allowedFrom || parameters > allowedTo) throw new Stop($"The {family} family is written {shape}.");
        }
        switch (family)
        {
            case "legendre":
                Expect(0, 0, $"{call.Name}(legendre, n)");
                return OrthogonalPolynomialRules.Legendre(count);
            case "chebyshev" or "chebyshev1":
                Expect(0, 0, $"{call.Name}(chebyshev, n)");
                return OrthogonalPolynomialRules.Jacobi(count, -0.5, -0.5);
            case "chebyshev2":
                Expect(0, 0, $"{call.Name}(chebyshev2, n)");
                return OrthogonalPolynomialRules.Jacobi(count, 0.5, 0.5);
            case "jacobi":
                Expect(2, 2, $"{call.Name}(jacobi, n, a, b) for the weight (1 − x)^a (1 + x)^b");
                return OrthogonalPolynomialRules.Jacobi(count, Parameter(0, "exponent a"), Parameter(1, "exponent b"));
            case "gegenbauer":
                Expect(1, 1, $"{call.Name}(gegenbauer, n, λ)");
                return OrthogonalPolynomialRules.Gegenbauer(count, Parameter(0, "parameter λ"));
            case "laguerre":
                Expect(0, 1, $"{call.Name}(laguerre, n) or {call.Name}(laguerre, n, a) for the weight x^a e^(−x)");
                return OrthogonalPolynomialRules.Laguerre(count, parameters == 1 ? Parameter(0, "exponent a") : 0);
            case "hermite":
                Expect(0, 0, $"{call.Name}(hermite, n) for the weight e^(−x²)");
                return OrthogonalPolynomialRules.Hermite(count, HermiteConvention.Physicists);
            case "hermitep" or "probabilists":
                Expect(0, 0, $"{call.Name}(hermitep, n) for the weight e^(−x²/2)");
                return OrthogonalPolynomialRules.Hermite(count, HermiteConvention.Probabilists);
            default:
                throw new Stop($"There is no {family} family; the families are legendre, chebyshev, chebyshev2, jacobi, gegenbauer, laguerre, hermite and hermitep.");
        }
    }

    private static SymbolicResult Gauss(FunctionExpression call)
    {
        var n = Count(call.Arguments[1], "number of points", MaximumListedPoints);
        var rule = OrthogonalPolynomialRules.Gauss(Family(call, n), n);
        if (rule.IsRefused && rule.Status != ApproximationStatus.ResourceLimited) return Refused(GaussName, rule.Refusal, rule.Message);
        var notes = new List<string>
        {
            "Each row is a node and its weight.",
            $"Weight {rule.Weight} on {rule.Interval}.",
            rule.Message,
            $"Route: {rule.Route}.",
        };
        if (rule.Count == 0) return Report(GaussName, VariationsOperations.Symbol("none"), rule.Status, notes);
        return Report(GaussName, Table(rule.Count, rule.Nodes, rule.Weights), rule.Status, notes);
    }

    private static SymbolicResult Kronrod(FunctionExpression call)
    {
        var n = Count(call.Arguments[1], "number of Gauss points", Math.Min(QuadratureRules.MaximumKronrodPoints, (MaximumListedPoints - 1) / 2));
        // Laurie's algorithm reads the first ⌊3n/2⌋ + 1 recurrence coefficients; one more is computed, as the Legendre pair does.
        var rule = QuadratureRules.GaussKronrod(Family(call, 3 * n / 2 + 2), n);
        if (rule.IsRefused && rule.Status != ApproximationStatus.ResourceLimited) return Refused(KronrodName, rule.Refusal, rule.Message);
        var notes = new List<string>
        {
            "Each row is a node, its Kronrod weight and its Gauss weight. The Gauss weight is zero at the nodes the extension added.",
            $"Weight {rule.Weight} on {rule.Interval}.",
            string.Create(CultureInfo.InvariantCulture, $"The {2 * n + 1}-point Kronrod rule is exact for polynomials of degree up to {rule.KronrodExactness}, and the embedded {n}-point Gauss rule up to {rule.GaussExactness}."),
        };
        if (!string.IsNullOrWhiteSpace(rule.Message)) notes.Add(rule.Message);
        if (rule.Nodes.Count == 0) return Report(KronrodName, VariationsOperations.Symbol("none"), rule.Status, notes);
        return Report(KronrodName, Table(rule.Nodes.Count, rule.Nodes, rule.KronrodWeights, rule.GaussWeights), rule.Status, notes);
    }

    // ---- quadrule ---------------------------------------------------------------------------------------------------------------------------------

    private const double QuadratureTolerance = 1e-12;

    private static SymbolicResult Quadrature(FunctionExpression call)
    {
        var x = Variable(call.Arguments[1], "second argument");
        var a = Limit(call.Arguments[2], "lower limit");
        var b = Limit(call.Arguments[3], "upper limit");
        var finite = double.IsFinite(a) && double.IsFinite(b);
        var family = call.Arguments.Length == 5
            ? Word(call.Arguments[4]) ?? throw new Stop("The fifth argument names the rule family: kronrod, cc, tanhsinh or romberg.")
            : finite ? "kronrod" : "tanhsinh";
        var f = Function(call.Arguments[0], x);
        if (family == "romberg") return RombergQuadrature(f, a, b, finite);
        var result = family switch
        {
            "kronrod" or "gausskronrod" or "gk" => QuadratureRules.Adaptive(f, a, b, relativeTolerance: QuadratureTolerance),
            "cc" or "clenshawcurtis" => QuadratureRules.Adaptive(f, a, b, QuadratureRules.ClenshawCurtisLocalRule(16), relativeTolerance: QuadratureTolerance),
            "tanhsinh" or "de" or "doubleexponential" => QuadratureRules.DoubleExponential(f, a, b, QuadratureTolerance),
            _ => throw new Stop($"There is no {family} rule family; the families are kronrod, cc, tanhsinh and romberg."),
        };
        // A refusal code that starts with unsupported: means no value was produced. A resource limit still carries the value reached, which is reported as incomplete.
        if (result.Refusal is { } code && code.StartsWith("unsupported:", StringComparison.Ordinal) || !double.IsFinite(result.Value))
            return Refused(QuadratureName, result.Refusal ?? ApproximationCodes.NonFiniteValue, result.Message);
        var notes = new List<string>
        {
            $"Error figure: {G3(result.ErrorEstimate)}. It is an {result.ErrorLabel}, not a bound.",
            string.Create(CultureInfo.InvariantCulture, $"Integrand evaluations: {result.Evaluations}."),
            result.Level > 0
                ? string.Create(CultureInfo.InvariantCulture, $"Rule: {result.Rule}, last level {result.Level}.")
                : string.Create(CultureInfo.InvariantCulture, $"Rule: {result.Rule}, {result.Panels} panel{(result.Panels == 1 ? "" : "s")}."),
        };
        if (!string.IsNullOrWhiteSpace(result.Message)) notes.Add(result.Message);
        return Report(QuadratureName, NumericalOperations.Number(result.Value), result.Status, notes);
    }

    private static SymbolicResult RombergQuadrature(Func<double, double> f, double a, double b, bool finite)
    {
        if (!finite) throw new Stop("The romberg family needs finite limits; tanhsinh handles an infinite interval.");
        var result = Acceleration.Extrapolation.Romberg(f, a, b);
        if (result.Refusal is { } code) return Refused(QuadratureName, code, result.Message);
        var panels = 1 << (result.Trapezoid.Length - 1);
        var notes = new List<string>
        {
            $"Error figure: {G3(result.ErrorEstimate)}. It is an estimate, not a bound.",
            string.Create(CultureInfo.InvariantCulture, $"Integrand evaluations: {panels + 1}."),
            result.Accelerated
                ? string.Create(CultureInfo.InvariantCulture, $"Rule: Romberg, {panels} panels; the ratio test gave {result.Ratio:G6}, near 4, so extrapolation applies.")
                : string.Create(CultureInfo.InvariantCulture, $"Rule: trapezoid, {panels} panels; extrapolation was not applied."),
        };
        if (!string.IsNullOrWhiteSpace(result.Message)) notes.Add(result.Message);
        var status = result.Accelerated && result.Converged ? ApproximationStatus.Numerical : result.Accelerated ? ApproximationStatus.ResourceLimited : ApproximationStatus.Unverified;
        return Report(QuadratureName, NumericalOperations.Number(result.Value), status, notes);
    }

    // ---- chebfit and chebroots ---------------------------------------------------------------------------------------------------------------------

    private static ChebyshevConstruction Construct(FunctionExpression call, out double lower, out double upper)
    {
        var x = Variable(call.Arguments[1], "second argument");
        (lower, upper) = Interval(call);
        var split = Split(call);
        return ChebyshevSeries.Construct(Function(call.Arguments[0], x), lower, upper, split: split);
    }

    private static SymbolicResult ChebyshevFit(FunctionExpression call)
    {
        var construction = Construct(call, out var lower, out var upper);
        if (construction.Refusal is { } code) return Refused(ChebyshevFitName, code, construction.Message);
        var notes = new List<string>();
        ExpressionNode answer;
        if (construction.Piecewise is { Pieces.Length: > 1 } piecewise)
        {
            answer = Ex.Fn("vector", [.. piecewise.Pieces.Select(static p => Ex.Int(p.Degree))]);
            notes.Add(string.Create(CultureInfo.InvariantCulture, $"{piecewise.Pieces.Length} pieces; the answer lists the degree of each."));
            notes.Add("Breakpoints: " + string.Join(", ", piecewise.Breakpoints.Select(G)) + ".");
        }
        else if (construction.Series is { } series)
        {
            answer = Ex.Int(series.Degree);
            notes.Add(string.Create(CultureInfo.InvariantCulture, $"The answer is the degree. The series has {series.Coefficients.Length} Chebyshev coefficients on [{G(lower)}, {G(upper)}]."));
            var shown = series.Coefficients.Take(8).Select(static (c, k) => string.Create(CultureInfo.InvariantCulture, $"c{k} = {c:G6}"));
            notes.Add((series.Coefficients.Length > 8 ? "First coefficients: " : "Coefficients: ") + string.Join(", ", shown) + ".");
        }
        else
        {
            return Refused(ChebyshevFitName, null, construction.Message);
        }
        notes.Add(string.Create(CultureInfo.InvariantCulture, $"Function samples: {construction.SampleCount}."));
        if (!string.IsNullOrWhiteSpace(construction.Message)) notes.Add(construction.Message);
        return Report(ChebyshevFitName, answer, construction.Status, notes);
    }

    private static SymbolicResult ChebyshevRoots(FunctionExpression call)
    {
        var construction = Construct(call, out _, out _);
        if (construction.Refusal is { } code) return Refused(ChebyshevRootsName, code, construction.Message);
        var roots = construction.Piecewise is { Pieces.Length: > 1 } piecewise ? piecewise.Roots()
            : construction.Series is { } series ? series.Roots()
            : null;
        if (roots is null) return Refused(ChebyshevRootsName, null, construction.Message);
        var status = ApproximationStatuses.Weakest(construction.Status, roots.Status);
        var notes = new List<string>
        {
            roots.Roots.IsEmpty ? "No real root was found on the interval." : string.Create(CultureInfo.InvariantCulture, $"{roots.Roots.Length} real root{(roots.Roots.Length == 1 ? "" : "s")}, each a polished eigenvalue of a colleague matrix."),
        };
        if (!roots.PossiblyMultiple.IsEmpty) notes.Add("Possibly multiple: " + string.Join(", ", roots.PossiblyMultiple.Select(G)) + ".");
        notes.AddRange(roots.Warnings);
        if (construction.Status != ApproximationStatus.Numerical && !string.IsNullOrWhiteSpace(construction.Message)) notes.Add(construction.Message);
        var answer = roots.Roots.IsEmpty ? VariationsOperations.Symbol("none") : Vector(roots.Roots);
        return Report(ChebyshevRootsName, answer, status, notes);
    }

    // ---- qmc --------------------------------------------------------------------------------------------------------------------------------------

    private static IReadOnlyList<ExpressionNode> Items(ExpressionNode node) => node is FunctionExpression { Name: "vector" } v ? v.Arguments : [node];

    private static SymbolicResult Qmc(FunctionExpression call)
    {
        var names = Items(call.Arguments[1]).Select(item => Variable(item, "variables")).ToArray();
        if (names.Distinct(StringComparer.Ordinal).Count() != names.Length) throw new Stop("List each variable once.");
        var lower = Items(call.Arguments[2]).Select(item => Number(item, "lower corner")).ToArray();
        var upper = Items(call.Arguments[3]).Select(item => Number(item, "upper corner")).ToArray();
        if (lower.Length != names.Length || upper.Length != names.Length)
            throw new Stop(string.Create(CultureInfo.InvariantCulture, $"Each corner of the box needs one coordinate per variable; there are {names.Length} variables."));
        var n = Count(call.Arguments[4], "number of points", QuasiMonteCarlo.MaximumPoints);
        var methodWord = call.Arguments.Length == 6 ? Word(call.Arguments[5]) ?? throw new Stop("The sixth argument names the point set: sobol, halton or lattice.") : "sobol";
        var method = methodWord switch
        {
            "sobol" => QmcMethod.Sobol,
            "halton" => QmcMethod.Halton,
            "lattice" => QmcMethod.Lattice,
            "montecarlo" or "mc" => QmcMethod.MonteCarlo,
            "scrambled" or "scrambledsobol" or "owen" => QmcMethod.ScrambledSobol,
            "randomshift" or "shiftedlattice" => QmcMethod.RandomShiftLattice,
            _ => throw new Stop($"There is no {methodWord} point set; the deterministic sets are sobol, halton and lattice."),
        };
        if (!DoubleFunction.TryCompileN(call.Arguments[0], names, out var f))
            throw new Stop($"The integrand could not be evaluated as a real function of {string.Join(", ", names)}.");
        var result = QuasiMonteCarlo.Integrate(f, lower, upper, method, n);
        if (result.Refusal == ApproximationCodes.RngUnavailable)
            return Refused(QmcName, result.Refusal, $"the {methodWord} method needs a random number generator provider, and none is registered in this engine. No local generator is substituted. The deterministic sobol, halton and lattice point sets are available.");
        if (result.Refused || !double.IsFinite(result.Value)) return Refused(QmcName, result.Refusal ?? ApproximationCodes.NonFiniteValue, result.Message);
        var notes = new List<string>
        {
            string.Create(CultureInfo.InvariantCulture, $"{result.N} {PointSet(result.Method)} points in {result.Dimension} dimension{(result.Dimension == 1 ? "" : "s")}; integrand evaluations: {result.Evaluations}."),
        };
        if (result.IntervalMapping is { } mapping) notes.Add($"Mapping: {mapping.TrimEnd('.')}.");
        if (result.HalfDifferenceEstimate is { } half)
            notes.Add($"Change from the estimate with half the points: {G3(half)}. It shows how much the value still moves; it is not an error bound.");
        if (result.WorstCaseError is { } worst)
            notes.Add($"Worst-case error of the lattice rule in its weighted Korobov space: {G3(worst)}. This describes the rule, not the error for this integrand.");
        if (!string.IsNullOrWhiteSpace(result.Message)) notes.Add(result.Message);
        return Report(QmcName, NumericalOperations.Number(result.Value), result.Status, notes);
    }

    // ---- shared by the approximation calls ------------------------------------------------------------------------------------------------------------

    private static int Whole(ExpressionNode node, string what, int maximum)
    {
        if (!NumericalOperations.TryConstant(node, out var value) || value != Math.Floor(value) || value < 0 || value > maximum)
            throw new Stop($"The {what} must be a whole number from 0 to {maximum.ToString(CultureInfo.InvariantCulture)}.");
        return (int)value;
    }

    private static string ChebyshevCoefficients(ChebyshevSeries series)
    {
        var shown = series.Coefficients.Take(8).Select(static (c, k) => string.Create(CultureInfo.InvariantCulture, $"c{k} = {c:G10}"));
        return string.Join(", ", shown) + (series.Coefficients.Length > 8 ? ", ..." : "");
    }

    /// <summary>A complex number with a part below 10⁻¹² of its modulus shown as zero, so a real pole reads as real and an imaginary one as imaginary.</summary>
    private static string ComplexText(Complex z)
    {
        var small = 1e-12 * z.Magnitude;
        var re = Math.Abs(z.Real) <= small ? 0 : z.Real;
        var im = Math.Abs(z.Imaginary) <= small ? 0 : z.Imaginary;
        if (im == 0) return G(re);
        var imaginary = $"{G(Math.Abs(im))}i";
        return re == 0 ? (im < 0 ? "−" : "") + imaginary : $"{G(re)} {(im < 0 ? "−" : "+")} {imaginary}";
    }

    private static string Listed(ImmutableArray<Complex> values)
        => string.Join(", ", values.Take(12).Select(ComplexText)) + (values.Length > 12 ? ", ..." : "");

    // ---- minimax ----------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult MinimaxCall(FunctionExpression call)
    {
        var x = Variable(call.Arguments[1], "second argument");
        var (a, b) = Interval(call);
        var rational = call.Arguments.Length == 6;
        var m = Whole(call.Arguments[4], rational ? "numerator degree" : "degree", rational ? Minimax.MaximumRationalOrder : Minimax.MaximumDegree);
        var n = rational ? Whole(call.Arguments[5], "denominator degree", Minimax.MaximumRationalOrder) : 0;
        var f = Function(call.Arguments[0], x);
        var result = rational ? Minimax.Rational(f, a, b, m, n) : Minimax.Polynomial(f, a, b, m);
        if (result.IsRefused || result.Numerator is null || !double.IsFinite(result.UpperBound))
            return Refused(MinimaxName, result.Refusal ?? ApproximationCodes.NonFiniteValue, result.Message);
        var notes = new List<string>
        {
            "The answer is the largest error found, the upper end of the bracket for the best uniform error E*.",
            "Numerator in Chebyshev form on the interval: " + ChebyshevCoefficients(result.Numerator) + ".",
        };
        if (result.Denominator is { } q) notes.Add("Denominator in Chebyshev form on the interval: " + ChebyshevCoefficients(q) + ".");
        if (rational && (result.ReducedM != result.M || result.ReducedN != result.N))
            notes.Add(string.Create(CultureInfo.InvariantCulture, $"Degenerate type: the best approximation has type ({result.ReducedM}, {result.ReducedN}), defect {result.Defect}."));
        if (!string.IsNullOrWhiteSpace(result.Message)) notes.Add(result.Message);
        return Report(MinimaxName, NumericalOperations.Number(result.UpperBound), result.Status, notes);
    }

    // ---- pade -------------------------------------------------------------------------------------------------------------------------------------

    private static ExpressionNode PowerSum(string x, IReadOnlyList<ExpressionNode> coefficients)
    {
        ExpressionNode? sum = null;
        for (var k = 0; k < coefficients.Count; k++)
        {
            if (Ex.IsZero(coefficients[k])) continue;
            var term = k == 0 ? coefficients[k] : Ex.Mul(coefficients[k], k == 1 ? Ex.Sym(x) : Ex.Pow(Ex.Sym(x), k));
            sum = sum is null ? term : Ex.Add(sum, term);
        }
        return sum ?? Ex.Int(0);
    }

    private static SymbolicResult PadeCall(FunctionExpression call)
    {
        var x = Variable(call.Arguments[1], "second argument");
        var m = Whole(call.Arguments[2], "numerator degree", TaylorRequest.MaxOrder);
        var n = Whole(call.Arguments[3], "denominator degree", TaylorRequest.MaxOrder);
        if (m + n > TaylorRequest.MaxOrder)
            throw new Stop(string.Create(CultureInfo.InvariantCulture, $"{ApproximationCodes.SizeLimit}: m + n must be at most {TaylorRequest.MaxOrder}, the highest Taylor order computed."));
        var taylor = TaylorAnalyzer.Expand(TaylorRequest.Maclaurin(call.Arguments[0], x, m + n));
        if (taylor.Status == CalculusStatus.ProviderUnavailable)
            return SymbolicResult.Failed(taylor.Diagnostic ?? "provider-unavailable: the Taylor coefficients need a provider that is not registered.", PadeName);
        if (!taylor.IsExact || taylor.Coefficients.Length < m + n + 1)
            return Refused(PadeName, ApproximationCodes.InvalidArgument, taylor.Diagnostic ?? "the Taylor coefficients at x = 0 could not be found exactly.");

        var exact = new List<Rational>();
        foreach (var row in taylor.Coefficients)
        {
            if (row.Coefficient is { } c && Ex.TryRational(c, out var r)) exact.Add(r);
            else break;
        }
        if (exact.Count == taylor.Coefficients.Length)
        {
            var pade = RationalApproximation.PadeExact(exact, m, n);
            if (pade.IsRefused) return Refused(PadeName, pade.Refusal, pade.Message);
            var answer = Ex.Div(PowerSum(x, [.. pade.Numerator.Select(Ex.Rat)]), PowerSum(x, [.. pade.Denominator.Select(Ex.Rat)]));
            var notes = new List<string>
            {
                string.Create(CultureInfo.InvariantCulture, $"Exact Padé approximant from the Taylor coefficients through x^{m + n}, with the denominator equal to 1 at x = 0."),
                string.Create(CultureInfo.InvariantCulture, $"Reduced type ({pade.ReducedM}, {pade.ReducedN}). f·Q − P starts at x^{pade.MatchedOrder}{(pade.OrderBeyondData ? " or later, past the coefficients computed" : "")}."),
            };
            if (!string.IsNullOrWhiteSpace(pade.Message)) notes.Add(pade.Message);
            var poles = RationalApproximation.PolesAndZeros(pade);
            if (!poles.Poles.IsEmpty) notes.Add("Poles, computed in floating point: " + Listed(poles.Poles) + ".");
            return Report(PadeName, answer, pade.Status, notes);
        }

        // A coefficient that is not rational (π, √2, ...) leaves the exact route; the robust floating-point method takes the coefficient values instead.
        var values = taylor.Coefficients.Select(static row => row.CoefficientValue ?? double.NaN).ToArray();
        if (values.Any(static v => !double.IsFinite(v)))
            return Refused(PadeName, ApproximationCodes.NonFiniteValue, "a Taylor coefficient has no finite value.");
        var robust = RationalApproximation.PadeRobust(values, m, n);
        if (robust.IsRefused) return Refused(PadeName, robust.Refusal, robust.Message);
        var numeric = Ex.Div(PowerSum(x, [.. robust.Numerator.Select(NumericalOperations.Number)]), PowerSum(x, [.. robust.Denominator.Select(NumericalOperations.Number)]));
        var robustNotes = new List<string>
        {
            "Some Taylor coefficients are not rational numbers, so the approximant was computed in floating point by the robust SVD method, which lowers the type when the coefficients support less.",
            string.Create(CultureInfo.InvariantCulture, $"Type ({robust.M}, {robust.N}) for the requested ({m}, {n})."),
        };
        if (!robust.PolesAndZeros.Poles.IsEmpty) robustNotes.Add("Poles: " + Listed(robust.PolesAndZeros.Poles) + ".");
        if (!string.IsNullOrWhiteSpace(robust.Message)) robustNotes.Add(robust.Message);
        return Report(PadeName, numeric, robust.Status, robustNotes);
    }

    // ---- aaa --------------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult AaaCall(FunctionExpression call)
    {
        var x = Variable(call.Arguments[1], "second argument");
        var (a, b) = Interval(call);
        var count = call.Arguments.Length == 5 ? Count(call.Arguments[4], "number of samples", RationalApproximation.MaximumAaaSamples) : DefaultAaaSamples;
        if (count < 2) throw new Stop("The number of samples must be at least 2.");
        var f = Function(call.Arguments[0], x);
        var points = Enumerable.Range(0, count).Select(i => i == count - 1 ? b : a + (b - a) * i / (count - 1)).ToArray();
        var values = points.Select(f).ToArray();
        if (values.Any(static v => !double.IsFinite(v)))
            return Refused(AaaName, ApproximationCodes.NonFiniteValue, "the function has no finite value at some sample point.");
        var result = RationalApproximation.Aaa(points, values);
        if (result.IsRefused) return Refused(AaaName, result.Refusal, result.Message);
        var notes = new List<string>
        {
            "The answer is the degree of the barycentric rational approximant.",
            $"Samples: {count.ToString(CultureInfo.InvariantCulture)} equally spaced points on [{G(a)}, {G(b)}].",
        };
        var poles = result.PolesAndZeros.Poles;
        if (!poles.IsEmpty) notes.Add(string.Create(CultureInfo.InvariantCulture, $"{poles.Length} pole{(poles.Length == 1 ? "" : "s")}: ") + Listed(poles) + ".");
        if (!result.PolesNearSamples.IsEmpty) notes.Add("Poles close to the sample points: " + Listed(result.PolesNearSamples) + ".");
        if (result.DoubletsRemoved > 0 || result.DoubletsRemaining > 0)
            notes.Add(string.Create(CultureInfo.InvariantCulture, $"Spurious pole–zero pairs removed: {result.DoubletsRemoved}; still present: {result.DoubletsRemaining}."));
        if (!string.IsNullOrWhiteSpace(result.Message)) notes.Add(result.Message);
        return Report(AaaName, Ex.Int(result.Degree), result.Status, notes);
    }

    // ---- sparsegrid -------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult SparseGridCall(FunctionExpression call)
    {
        var names = Items(call.Arguments[1]).Select(item => Variable(item, "variables")).ToArray();
        if (names.Distinct(StringComparer.Ordinal).Count() != names.Length) throw new Stop("List each variable once.");
        var lower = Items(call.Arguments[2]).Select(item => Number(item, "lower corner")).ToArray();
        var upper = Items(call.Arguments[3]).Select(item => Number(item, "upper corner")).ToArray();
        if (lower.Length != names.Length || upper.Length != names.Length)
            throw new Stop(string.Create(CultureInfo.InvariantCulture, $"Each corner of the box needs one coordinate per variable; there are {names.Length} variables."));
        var level = Whole(call.Arguments[4], "level", SparseGrid.MaximumLevel);
        if (!DoubleFunction.TryCompileN(call.Arguments[0], names, out var f))
            throw new Stop($"The integrand could not be evaluated as a real function of {string.Join(", ", names)}.");
        var result = SparseGrid.Integrate(f, lower, upper, level);
        if (result.IsRefused || !double.IsFinite(result.Value))
            return Refused(SparseGridName, result.Refusal ?? ApproximationCodes.NonFiniteValue, result.Message);
        var notes = new List<string>
        {
            string.Create(CultureInfo.InvariantCulture, $"Level {result.Level} in {result.Dimension} dimension{(result.Dimension == 1 ? "" : "s")}: {result.Points} nodes; integrand evaluations: {result.Evaluations}."),
        };
        if (double.IsNaN(result.ErrorEstimate)) notes.Add("Level 0 has no previous level, so there is no error figure.");
        if (!string.IsNullOrWhiteSpace(result.Message)) notes.Add(result.Message);
        return Report(SparseGridName, NumericalOperations.Number(result.Value), result.Status, notes);
    }

    private static string PointSet(QmcMethod method) => method switch
    {
        QmcMethod.Sobol => "Sobol'",
        QmcMethod.Halton => "Halton",
        _ => "lattice",
    };
}
