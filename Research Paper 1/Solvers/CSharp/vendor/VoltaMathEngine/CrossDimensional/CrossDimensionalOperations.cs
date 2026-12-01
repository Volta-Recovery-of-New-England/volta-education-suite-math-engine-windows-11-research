using System.Collections.Immutable;
using System.Globalization;
using System.Security.Cryptography;
using System.Text;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Groebner;
using VoltaMathEngine.MinimalSurfaces;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.PolynomialOptimization;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.CrossDimensional;

/// <summary>
/// Calculator calls that relate geometry across dimensions: singular loci and intersections of implicit surfaces, plane sections, outlines and
/// critical heights, complex function views, multivariable critical geometry, phase portraits and conservation-law waves, and the topology of
/// plane curves and surfaces. Every call states how strong each part of its answer is: exact, certified by an enclosure, or numerical. A part
/// that needs a provider which is not registered is refused with a provider-missing code, never computed by a substitute.
/// </summary>
internal static partial class CrossDimensionalOperations
{
    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        .. CriticalCalls,
        .. DynamicsCalls,
        .. SurfaceCalls,
        .. ProjectionCalls,
        .. ComplexCalls,
        .. TopologyCalls,
    ];

    private static SymbolicResult Guard(ExpressionNode expression, string operation, string call, int minimum, int maximum, Func<FunctionExpression, SymbolicResult> handler)
    {
        if (expression is not FunctionExpression f || f.Name != call || f.Arguments.Length < minimum || f.Arguments.Length > maximum)
            return SymbolicResult.Failed($"{CrossDimensionalCodes.InvalidArgument}: The {operation} operation expects {call} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} to {maximum}")} arguments.", operation);
        try { return handler(f); }
        catch (CrossDimensionalRefusal stop) { return SymbolicResult.Failed($"{stop.Code}: {stop.Message}", operation); }
        catch (GroebnerRefusal stop) { return SymbolicResult.Failed($"{CrossDimensionalCodes.DegreeLimit}: the exact algebraic solve stopped ({stop.Code}: {stop.Message}).", operation); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    private static SymbolicResult Report(string operation, ExpressionNode answer, ApproximationStatus status, IEnumerable<string?> notes)
        => ApproximationOperations.Report(operation, answer, status, notes.OfType<string>().Where(n => !string.IsNullOrWhiteSpace(n)).Distinct(StringComparer.Ordinal));

    internal static string G(double value) => Math.Abs(value) < 1e-13 ? "0" : value.ToString("G8", CultureInfo.InvariantCulture);

    internal static ExpressionNode Num(double value) => MinimalSurfaceOperations.Num(value);

    internal static ExpressionNode Vector(IEnumerable<ExpressionNode> items) => Ex.Fn("vector", [.. items]);

    internal static ExpressionNode None => Ex.Sym("none");

    internal static string Show(ExpressionNode node) => ReadableMathFormatter.Format(node);

    // ---- reading arguments ---------------------------------------------------------------------------------------------------------------------------

    /// <summary>Reads vector(x, y, …) of distinct plain symbols, with the expected count when one is given.</summary>
    internal static string[] Variables(ExpressionNode node, int? count = null, string what = "variables")
    {
        ExpressionNode[] items = node is FunctionExpression { Name: "vector" } v ? [.. v.Arguments] : [node];
        var names = new string[items.Length];
        for (var i = 0; i < items.Length; i++)
            names[i] = items[i] is SymbolExpression s && s.Name is not ("pi" or "π" or "e" or "i")
                ? s.Name
                : throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidVariables, $"The {what} must be plain symbols such as x, y and z; {Show(items[i])} is not one.");
        if (names.Distinct(StringComparer.Ordinal).Count() != names.Length)
            throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidVariables, $"The {what} must be different symbols.");
        if (count is { } c && names.Length != c)
            throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidVariables, $"This call needs {c} {what}; {names.Length} were given.");
        return names;
    }

    internal static Rational ExactNumber(ExpressionNode node, string what)
        => Ex.TryRational(node, out var r) ? r : throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, $"The {what} must be an exact number such as 2 or 3/4; {Show(node)} is not one.");

    internal static double RealNumber(ExpressionNode node, string what)
        => NumericalOperations.TryConstant(node, out var d) && double.IsFinite(d) ? d : throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, $"The {what} must be a real number; {Show(node)} is not one.");

    internal static ExpressionNode[] Items(ExpressionNode node, int count, string what)
    {
        if (node is FunctionExpression { Name: "vector" } v && v.Arguments.Length == count) return [.. v.Arguments];
        throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, $"The {what} must be vector(…) with {count} entries.");
    }

    /// <summary>Reads vector(a, b) with a &lt; b as exact rationals.</summary>
    internal static (Rational Lo, Rational Hi) ExactRange(ExpressionNode node, string what)
    {
        var items = Items(node, 2, what);
        var lo = ExactNumber(items[0], $"lower end of the {what}");
        var hi = ExactNumber(items[1], $"upper end of the {what}");
        if (lo >= hi) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, $"The {what} must have its lower end below its upper end.");
        return (lo, hi);
    }

    internal static ExpressionNode Partial(ExpressionNode expression, string variable)
    {
        try { return VariationalAlgebra.Simplify(VariationalAlgebra.D(expression, variable)); }
        catch (VariationsStop stop) { throw new CrossDimensionalRefusal(CrossDimensionalCodes.NoExactDerivative, $"No exact derivative is available: {stop.Message}."); }
    }

    internal static ExactPolynomial Poly(ExpressionNode expression, IReadOnlyList<string> names, string what)
    {
        var extra = Ex.FreeSymbols(expression).Where(s => !names.Contains(s) && s is not ("pi" or "π" or "e")).ToList();
        if (extra.Count > 0)
            throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, $"The {what} depends on {string.Join(", ", extra)} besides {string.Join(", ", names)}; give a number for it.");
        try { return ExactPolynomial.FromExpression(expression, names); }
        catch (PolynomialOptimizationRefusal stop)
        {
            throw new CrossDimensionalRefusal(CrossDimensionalCodes.NonPolynomial, $"The {what} must be a polynomial in {string.Join(", ", names)} with rational coefficients for the exact method used here ({stop.Message}).");
        }
    }

    internal static bool TryPoly(ExpressionNode expression, IReadOnlyList<string> names, out ExactPolynomial polynomial)
    {
        polynomial = ExactPolynomial.Zero(names.Count);
        if (Ex.FreeSymbols(expression).Any(s => !names.Contains(s))) return false;
        try { polynomial = ExactPolynomial.FromExpression(expression, names); return true; }
        catch (PolynomialOptimizationRefusal) { return false; }
    }

    // ---- exact algebraic solving ----------------------------------------------------------------------------------------------------------------------

    /// <summary>The real solutions of a polynomial system, or its dimension when it is not zero-dimensional.</summary>
    internal sealed record AlgebraicSolve(bool Empty, int Dimension, IReadOnlyList<RealSolution> Real, int NonReal, IReadOnlyList<int> IndependentSet, string Resources)
    {
        internal bool ZeroDimensional => !Empty && Dimension == 0;
    }

    /// <summary>
    /// One real solution: exact rational coordinates when the solver found them, otherwise a certified box from exact root isolation, narrower than
    /// 10⁻¹² in every coordinate. <see cref="Exact"/> holds the coordinates proven rational one by one (see <see cref="RationalAt"/>), null where a
    /// coordinate is irrational or not recognized.
    /// </summary>
    internal sealed record RealSolution(Rational?[] Exact, (Rational Lo, Rational Hi)[] Box, int Multiplicity, PointWitness? Witness)
    {
        internal bool AllExact => Exact.All(static e => e is not null);
        internal double[] Approx => [.. Box.Select(static b => ((b.Lo + b.Hi) / new Rational(2, 1)).ToDouble())];
        internal Rational[] Mid => [.. Box.Select(static b => (b.Lo + b.Hi) / new Rational(2, 1))];
        internal ExpressionNode CoordinateNode(int i) => Exact[i] is { } e ? Ex.Rat(e) : Num(Round12(Approx[i]));
        internal ExpressionNode Node => Vector(Enumerable.Range(0, Box.Length).Select(CoordinateNode));
        internal string CoordinateText(int i) => Exact[i] is { } e ? e.ToString() : G(Approx[i]);
        internal string Text => "(" + string.Join(", ", Enumerable.Range(0, Box.Length).Select(CoordinateText)) + ")";
        internal Rational Coordinate(int i) => Exact[i] ?? Mid[i];
        internal Rational[]? ExactPoint => AllExact ? [.. Exact.Select(static e => e!.Value)] : null;

        /// <summary>The exact value of a polynomial at this point when that value is rational, proven as for a coordinate; otherwise null.</summary>
        internal Rational? RationalAt(PolynomialOptimization.ExactPolynomial p)
        {
            if (ExactPoint is { } point) return p.Evaluate(point);
            if (Witness is not { } w) return null;
            var value = ZeroDimensional.Compose(p, w.Coordinates, w.H);
            var enclosure = Univariate.Enclose(value, w.T.Lo, w.T.Hi);
            return Recognize(value, enclosure, w);
        }
    }

    /// <summary>The algebraic description of one boxed point: x_i = g_i(T) mod h(T), with T the unique root of the square-free factor in the interval.</summary>
    internal sealed record PointWitness(IReadOnlyList<Rational[]> Coordinates, Rational[] H, Rational[] Part, (Rational Lo, Rational Hi) T);

    internal static double Round12(double value) => value == 0 || !double.IsFinite(value) ? value : double.Parse(value.ToString("G12", CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);

    /// <summary>
    /// Whether the value v(T) at this root is a rational q: q is the simplest rational in the value's enclosure, and the claim holds exactly when
    /// d = gcd(v − q, part) has a root in the isolating interval of T. Every root of d is a root of the square-free factor, which has exactly one root
    /// there, so d (square-free) has a root in the interval exactly when it changes sign across it or vanishes at an end.
    /// </summary>
    private static Rational? Recognize(Rational[] value, (Rational Lo, Rational Hi) enclosure, PointWitness w)
    {
        var q = Simplest(enclosure.Lo, enclosure.Hi);
        if (q.Denominator > 1_000_000) return null;
        var d = Univariate.Gcd(Univariate.Sub(value, [q]), w.Part);
        if (Univariate.Degree(d) < 1) return null;
        var a = Univariate.Evaluate(d, w.T.Lo);
        var b = Univariate.Evaluate(d, w.T.Hi);
        return a == Rational.Zero || b == Rational.Zero || (a > Rational.Zero) != (b > Rational.Zero) ? q : null;
    }

    /// <summary>The rational with the smallest denominator in [lo, hi], by the continued-fraction (Stern–Brocot) descent.</summary>
    internal static Rational Simplest(Rational lo, Rational hi)
    {
        if (lo <= Rational.Zero && hi >= Rational.Zero) return Rational.Zero;
        if (hi < Rational.Zero) return -Simplest(-hi, -lo);
        var fl = Floor(lo);
        if (new Rational(fl, 1) == lo) return lo;
        if (fl + 1 <= Floor(hi) || new Rational(fl + 1, 1) <= hi) return new Rational(fl + 1, 1);
        // lo and hi share the integer part n: the answer is n + 1/s with s the simplest rational in [1/(hi − n), 1/(lo − n)].
        var n = new Rational(fl, 1);
        var inner = Simplest(Rational.One / (hi - n), Rational.One / (lo - n));
        return n + Rational.One / inner;
    }

    private static System.Numerics.BigInteger Floor(Rational r)
    {
        var q = System.Numerics.BigInteger.DivRem(r.Numerator, r.Denominator, out var rem);
        return rem.Sign < 0 ? q - 1 : q;
    }

    internal const int SolveDigits = 12;

    internal static AlgebraicSolve Solve(IReadOnlyList<ExactPolynomial> equations, int variables)
    {
        var ring = new GbRing(variables, MonomialOrder.Grevlex(variables), CoefficientField.Rationals);
        var generators = equations.Where(static p => !p.IsZero).Select(ring.FromExact).ToList();
        var budget = new GroebnerBudget(GroebnerLimits.Default);
        if (generators.Count == 0) return new(false, variables, [], 0, [.. Enumerable.Range(0, variables)], budget.Record);
        var dimension = IdealOperations.Dimension(ring, generators, budget);
        if (dimension.Empty) return new(true, -1, [], 0, [], budget.Record);
        if (!dimension.ZeroDimensional) return new(false, dimension.Dimension, [], 0, dimension.IndependentSet, budget.Record);
        var analysis = ZeroDimensional.Analyze(ring, generators, budget);
        if (analysis.QuotientDimension > ZeroDimensional.MaximumQuotientDimension)
            throw new CrossDimensionalRefusal(CrossDimensionalCodes.DegreeLimit, $"The system has {analysis.QuotientDimension} solutions counted with multiplicity, above the solver's limit of {ZeroDimensional.MaximumQuotientDimension}.");
        var points = ZeroDimensional.Points(analysis, SolveDigits);
        var real = new List<RealSolution>();
        foreach (var p in points.Where(static p => p.Real))
        {
            var box = p.Box!.ToArray();
            if (box.All(static b => b.Lo == b.Hi)) { real.Add(new([.. box.Select(static b => (Rational?)b.Lo)], box, p.Multiplicity, null)); continue; }
            var witness = new PointWitness(analysis.Coordinates, analysis.H, p.Factor, p.ParameterInterval!.Value);
            var exact = new Rational?[variables];
            for (var i = 0; i < variables; i++) exact[i] = Recognize(analysis.Coordinates[i], box[i], witness);
            real.Add(new(exact, box, p.Multiplicity, witness));
        }
        return new(false, 0, real, points.Count(static p => !p.Real), [], budget.Record);
    }

    internal static string SolveNote(AlgebraicSolve solve)
        => solve.ZeroDimensional
            ? $"Solved exactly with a Gröbner basis and a rational univariate representation; {solve.Real.Count} real point(s), each exact or in a certified box narrower than 10^-{SolveDigits}{(solve.NonReal > 0 ? $", and {solve.NonReal} nonreal solution(s) not shown" : "")}. Resources: {solve.Resources}."
            : solve.Empty ? $"The Gröbner basis is {{1}}, so the system has no solutions, real or complex. Resources: {solve.Resources}." : $"The solution set has dimension {solve.Dimension}. Resources: {solve.Resources}.";

    // ---- exact inertia --------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The inertia (positive, negative, zero) of a symmetric rational matrix by symmetric Gaussian elimination, which is a congruence, so Sylvester's
    /// law of inertia makes the counts exact. A zero diagonal with a nonzero off-diagonal entry a is first made nonzero by adding row and column j to
    /// row and column i, which leaves 2a on the diagonal.
    /// </summary>
    internal static (int Positive, int Negative, int Zero) Inertia(Rational[,] source)
    {
        var n = source.GetLength(0);
        var m = (Rational[,])source.Clone();
        var active = Enumerable.Range(0, n).ToList();
        int pos = 0, neg = 0;
        while (active.Count > 0)
        {
            var pivot = active.FirstOrDefault(i => m[i, i] != Rational.Zero, -1);
            if (pivot < 0)
            {
                var pair = active.SelectMany(i => active.Where(j => j != i && m[i, j] != Rational.Zero).Select(j => (I: i, J: j))).FirstOrDefault((I: -1, J: -1));
                if (pair.I < 0) break;
                foreach (var k in active) m[pair.I, k] += m[pair.J, k];
                foreach (var k in active) m[k, pair.I] += m[k, pair.J];
                pivot = pair.I;
            }
            var p = m[pivot, pivot];
            if (p > Rational.Zero) pos++; else neg++;
            active.Remove(pivot);
            foreach (var i in active)
            {
                var factor = m[i, pivot] / p;
                if (factor == Rational.Zero) continue;
                foreach (var j in active) m[i, j] -= factor * m[pivot, j];
            }
        }
        return (pos, neg, n - pos - neg);
    }

    /// <summary>The exact Hessian of an expression at a rational point, or null when an entry is not a rational number there.</summary>
    internal static Rational[,]? ExactHessian(ExpressionNode f, IReadOnlyList<string> names, IReadOnlyList<Rational> point)
    {
        var n = names.Count;
        var h = new Rational[n, n];
        var values = point.Select(Ex.Rat).ToArray();
        for (var i = 0; i < n; i++)
        {
            var fi = Partial(f, names[i]);
            for (var j = i; j < n; j++)
            {
                var entry = VariationalAlgebra.Simplify(VariationalAlgebra.Substitute(Partial(fi, names[j]), names, values));
                if (!Ex.TryRational(entry, out var r)) return null;
                h[i, j] = h[j, i] = r;
            }
        }
        return h;
    }

    // ---- evidence -------------------------------------------------------------------------------------------------------------------------------------

    /// <summary>A short SHA-256 fingerprint of the canonical inputs and outcome, so a stored evidence record can be matched to a rerun.</summary>
    internal static string Fingerprint(params string[] parts)
        => Convert.ToHexString(SHA256.HashData(Encoding.UTF8.GetBytes(string.Join("\u001f", parts))))[..16].ToLowerInvariant();
}
