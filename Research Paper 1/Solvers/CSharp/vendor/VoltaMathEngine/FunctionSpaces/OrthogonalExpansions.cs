using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.SpecialFunctions;
using VoltaMathEngine.SpecialFunctions.Named;
using Laurent = System.Collections.Generic.SortedDictionary<int, VoltaMathEngine.Numerics.Rational>;

namespace VoltaMathEngine.FunctionSpaces;

/// <summary>The orthogonal systems with a recorded weight and normalization, and systems a user declares.</summary>
internal enum OrthogonalFamily { Fourier, Legendre, ChebyshevT, ChebyshevU, Hermite, HermiteProbabilists, Laguerre, Declared }

/// <summary>
/// An orthogonal system φ_0, φ_1, … in L²_w on an interval, with the squared norms ‖φ_n‖² of its unnormalized elements and whether a completeness
/// certificate covers it with this weight.
/// </summary>
internal sealed record OrthogonalSystem(OrthogonalFamily Family, string Variable, ExpressionNode? Lower, ExpressionNode? Upper, ExpressionNode? Weight,
    ImmutableArray<ExpressionNode> Elements, ImmutableArray<ExpressionNode> SquaredNorms, bool Complete, string Name, ImmutableArray<string> Notes)
{
    internal int Count => Elements.Length;
}

/// <summary>The generalized Fourier coefficients c_n = ⟨f, φ_n⟩/‖φ_n‖² of f and its squared norm ‖f‖²_w.</summary>
internal sealed record Expansion(OrthogonalSystem System, ImmutableArray<double> Coefficients, ImmutableArray<ExpressionNode?> Closed, double NormSquared,
    ExpressionNode? NormSquaredClosed, ApproximationStatus Status, ImmutableArray<string> Notes);

/// <summary>The partial sum S_N, the best approximation to f from the span of the system, with its squared L² error.</summary>
internal sealed record PartialSum(ExpressionNode Sum, double ErrorSquared, ExpressionNode? ErrorClosed, Expansion Expansion, ApproximationStatus Status,
    ImmutableArray<(ExpressionNode Point, double Size)> Jumps, ImmutableArray<string> Notes);

/// <summary>The Bessel sum Σ |c_n|²‖φ_n‖² through N against ‖f‖², and whether Parseval's identity is certified for the system.</summary>
internal sealed record BesselOutcome(double Sum, ExpressionNode? SumClosed, double NormSquared, ExpressionNode? NormSquaredClosed, double Gap, bool Complete,
    ApproximationStatus Status, ImmutableArray<string> Notes);

/// <summary>The best approximation from the span of a basis that need not be orthogonal, from the Gram system G·c = b.</summary>
internal sealed record GramFit(ImmutableArray<double> Coefficients, ImmutableArray<ExpressionNode?> Closed, ExpressionNode Fit, double ConditionNumber,
    double ErrorSquared, ExpressionNode? ErrorClosed, ApproximationStatus Status, ImmutableArray<string> Notes);

/// <summary>
/// Generalized Fourier expansions in weighted L²: coefficients, partial sums with their error, Bessel and Parseval sums, and best approximation
/// from a non-orthogonal basis through the Gram system. The integrals come from <see cref="PiecewiseIntegrals"/> and the norms from
/// <see cref="FunctionNorms"/>; a polynomial f against a classical polynomial family is integrated exactly from the moments of the weight. Bessel's
/// inequality always holds. Parseval's identity is claimed only for a system with a completeness certificate: the trigonometric system on a finite
/// interval with weight 1, and the classical orthogonal polynomials with their own weights. A declared system is checked for orthogonality and never
/// assumed complete.
/// </summary>
internal static class OrthogonalExpansions
{
    internal const int MaximumDegree = 40;

    internal const int MaximumHarmonic = 400;

    internal const int MaximumDeclared = 40;

    /// <summary>Gram condition numbers above this bound are refused unless a call raises it.</summary>
    internal const double DefaultConditionBound = 1e12;

    /// <summary>
    /// Off-diagonal entries of a declared system's Gram matrix computed by quadrature may be this fraction of √(G_ii·G_jj) and still count as
    /// orthogonal. Double-precision quadrature of a weight with end singularities, such as (1 − x²)^(−1/2), loses accuracy to about 1e-7 because
    /// 1 − x² is rounded near the ends, so a tighter tolerance would refuse orthogonal systems.
    /// </summary>
    internal const double OrthogonalityTolerance = 1e-6;

    /// <summary>Below this fraction of ‖f‖², the difference ‖f‖² − Σ |c_n|²‖φ_n‖² has cancelled and the error is computed directly.</summary>
    internal const double CancellationThreshold = 1e-8;

    private const string Theta = "θ";

    internal static OrthogonalFamily? Family(string word) => word.ToLowerInvariant() switch
    {
        "fourier" => OrthogonalFamily.Fourier,
        "legendre" => OrthogonalFamily.Legendre,
        "chebyshevt" => OrthogonalFamily.ChebyshevT,
        "chebyshevu" => OrthogonalFamily.ChebyshevU,
        "hermite" => OrthogonalFamily.Hermite,
        "hermitep" => OrthogonalFamily.HermiteProbabilists,
        "laguerre" => OrthogonalFamily.Laguerre,
        _ => null,
    };

    /// <summary>The Wilbraham–Gibbs overshoot of trigonometric partial sums as a fraction of the full jump: ((2/π)·Si(π) − 1)/2.</summary>
    internal static double GibbsFraction => (2 / Math.PI * SineCosineIntegrals.Si(new Complex(Math.PI, 0)).Real - 1) / 2;

    private static double D(ExpressionNode? node) => node is not null && NumericalOperations.TryConstant(node, out var v) ? v : double.NaN;

    private static ExpressionNode S(ExpressionNode node) => Ex.SimplifyKeeping(node, []);

    private static string G(double value) => value.ToString("G6", CultureInfo.InvariantCulture);

    /// <summary>The note every result computed by quadrature carries: the label stays Numerical or Estimate, never Certified.</summary>
    internal const string UncertifiedNote = FunctionSpaceCodes.RigorousIntervalsMissing
        + ": no interval arithmetic is registered, so quadrature results are labelled numerical or estimate and never certified; their error figures are estimates, not bounds.";

    /// <summary>The square of a norm's closed form, unwrapping the square root that a norm carries.</summary>
    private static ExpressionNode Square(ExpressionNode norm)
        => norm is BinaryExpression { Operator: "^" } power && Ex.TryRational(power.Right, out var r) && r == new Rational(1, 2) ? S(power.Left)
            : norm is FunctionExpression { Name: "sqrt", Arguments.Length: 1 } root ? S(root.Arguments[0])
            : S(Ex.Pow(norm, Ex.Int(2)));

    // ---- systems ---------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// A classical system: for <see cref="OrthogonalFamily.Fourier"/>, 1, cos kω(x − c), sin kω(x − c) for k up to <paramref name="degree"/> on
    /// [a, b] (default (−π, π)) with ω = 2π/(b − a) and c the midpoint; otherwise the polynomials of degree 0 to <paramref name="degree"/> on the
    /// family's own interval with its own weight. <paramref name="harmonicLimit"/> is the largest trigonometric order accepted; a caller that only reads
    /// the coefficients, not the closed-form expansion, may raise it.
    /// </summary>
    internal static OrthogonalSystem Classical(OrthogonalFamily family, string x, int degree, ExpressionNode? a = null, ExpressionNode? b = null,
        int harmonicLimit = MaximumHarmonic)
    {
        if (degree < 0) throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, "The truncation order must be a whole number, 0 or more.");
        if (family == OrthogonalFamily.Fourier)
        {
            if (degree > harmonicLimit)
                throw new FunctionSpaceRefusal(FunctionSpaceCodes.ResourceLimited, $"Trigonometric expansions are limited to harmonics up to {harmonicLimit}.");
            a ??= Ex.Neg(Ex.Pi);
            b ??= Ex.Pi;
            if (!(D(a) < D(b))) throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, "The trigonometric system needs a finite interval with its lower end below its upper end.");
            var length = S(Ex.Sub(b, a));
            var middle = S(Ex.Div(Ex.Add(a, b), Ex.Int(2)));
            var shifted = S(Ex.Sub(Ex.Sym(x), middle));
            var elements = ImmutableArray.CreateBuilder<ExpressionNode>(2 * degree + 1);
            var norms = ImmutableArray.CreateBuilder<ExpressionNode>(2 * degree + 1);
            elements.Add(Ex.Int(1));
            norms.Add(length);
            var half = S(Ex.Div(length, Ex.Int(2)));
            for (var k = 1; k <= degree; k++)
            {
                var argument = S(Ex.Mul(Frequency(k, length), shifted));
                elements.Add(Ex.Fn("cos", argument));
                elements.Add(Ex.Fn("sin", argument));
                norms.Add(half);
                norms.Add(half);
            }
            return new(family, x, a, b, null, elements.MoveToImmutable(), norms.MoveToImmutable(), true, "the trigonometric system",
            [
                $"The trigonometric system on ({Ui.ReadableMathFormatter.Format(a)}, {Ui.ReadableMathFormatter.Format(b)}) with weight 1, ordered 1, cos, sin, cos, sin, …; ‖1‖² = {Ui.ReadableMathFormatter.Format(length)} and ‖cos‖² = ‖sin‖² = {Ui.ReadableMathFormatter.Format(half)}, so a₀ = 2c₀, aₖ and bₖ are the cosine and sine coefficients.",
                "Completeness certificate: the trigonometric system is complete in L² of a finite interval with weight 1.",
            ]);
        }
        if (family == OrthogonalFamily.Declared) throw new ArgumentException("A declared system is built with Declared.", nameof(family));
        if (degree > MaximumDegree)
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.ResourceLimited, $"Polynomial expansions are limited to degree {MaximumDegree}.");
        var (word, convention, lower, upper, weight, name, certificate) = family switch
        {
            OrthogonalFamily.Legendre => ("legendre", (HermiteConvention?)null, Ex.Int(-1), (ExpressionNode?)Ex.Int(1), (ExpressionNode?)null, "Legendre P_n on [−1, 1] with weight 1, ‖P_n‖² = 2/(2n + 1)",
                "orthogonal polynomials on a compact interval are complete"),
            OrthogonalFamily.ChebyshevT => ("chebyshevt", null, Ex.Int(-1), Ex.Int(1), P("1/sqrt(1-x^2)", x), "Chebyshev T_n on [−1, 1] with weight 1/√(1 − x²), ‖T_0‖² = π and ‖T_n‖² = π/2",
                "orthogonal polynomials on a compact interval are complete"),
            OrthogonalFamily.ChebyshevU => ("chebyshevu", null, Ex.Int(-1), Ex.Int(1), P("sqrt(1-x^2)", x), "Chebyshev U_n on [−1, 1] with weight √(1 − x²), ‖U_n‖² = π/2",
                "orthogonal polynomials on a compact interval are complete"),
            OrthogonalFamily.Hermite => ("hermite", HermiteConvention.Physicists, (ExpressionNode?)null, null, P("exp(-x^2)", x),
                "physicists' Hermite H_n (H_1 = 2x) on (−∞, ∞) with weight exp(−x²), ‖H_n‖² = √π·2ⁿ·n!",
                "the Hermite polynomials are complete in L² with the Gaussian weight (polynomials are dense there; Szegő, Orthogonal Polynomials, §5.7)"),
            OrthogonalFamily.HermiteProbabilists => ("hermite", HermiteConvention.Probabilists, null, null, P("exp(-x^2/2)", x),
                "probabilists' Hermite He_n (He_1 = x) on (−∞, ∞) with weight exp(−x²/2), ‖He_n‖² = √(2π)·n!",
                "the Hermite polynomials are complete in L² with the Gaussian weight (polynomials are dense there; Szegő, Orthogonal Polynomials, §5.7)"),
            _ => ("laguerre", null, Ex.Int(0), null, P("exp(-x)", x), "Laguerre L_n on [0, ∞) with weight exp(−x), ‖L_n‖² = 1",
                "the Laguerre polynomials are complete in L² with weight exp(−x) on [0, ∞) (Szegő, Orthogonal Polynomials, §5.7)"),
        };
        var polynomials = ImmutableArray.CreateBuilder<ExpressionNode>(degree + 1);
        var squaredNorms = ImmutableArray.CreateBuilder<ExpressionNode>(degree + 1);
        var (_, constant) = Moments(family);
        for (var n = 0; n <= degree; n++)
        {
            var poly = SpecialFunctionOperations.SymbolicPolynomial(word, n, convention) ?? throw new InvalidOperationException("The polynomial family " + word + " is not registered.");
            polynomials.Add(poly.ToExpression(x));
            squaredNorms.Add(S(Ex.Mul(Ex.Rat(NormRational(family, n)), constant)));
        }
        return new(family, x, lower, upper, weight, polynomials.MoveToImmutable(), squaredNorms.MoveToImmutable(), true, name,
            ["The system is " + name + ".", "Completeness certificate: " + certificate + "."]);
    }

    /// <summary>kω with ω = 2π/L, kept rational when L is a rational multiple of π and a rational multiple of π when L is rational.</summary>
    private static ExpressionNode Frequency(int k, ExpressionNode length)
        => Ex.TryRational(S(Ex.Div(length, Ex.Pi)), out var lengthOverPi) && !lengthOverPi.Numerator.IsZero
            ? Ex.Rat(new Rational(2 * k, 1) / lengthOverPi)
            : Ex.TryRational(length, out var rationalLength) && !rationalLength.Numerator.IsZero
                ? S(Ex.Mul(Ex.Rat(new Rational(2 * k, 1) / rationalLength), Ex.Pi))
                : S(Ex.Div(Ex.Mul(Ex.Int(2 * k), Ex.Pi), length));

    private static ExpressionNode P(string text, string x)
    {
        var parsed = new Parsing.MathExpressionParser().Parse(text).Expression ?? throw new InvalidOperationException("A recorded weight did not parse: " + text);
        return x == "x" ? parsed : Ex.Substitute(parsed, "x", Ex.Sym(x));
    }

    /// <summary>
    /// A user-declared system on [a, b] with an optional weight. Its Gram matrix is computed and the system is refused unless every off-diagonal
    /// entry vanishes, exactly or within <see cref="OrthogonalityTolerance"/> of √(G_ii·G_jj). It is never treated as complete.
    /// </summary>
    internal static OrthogonalSystem Declared(IReadOnlyList<ExpressionNode> elements, string x, ExpressionNode? a, ExpressionNode? b, ExpressionNode? weight = null,
        int maximumPieces = PiecewiseIntegrals.DefaultMaximumPieces, int maximumPanels = PiecewiseIntegrals.DefaultMaximumPanels)
    {
        if (elements.Count == 0) throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, "A declared system needs at least one function.");
        if (elements.Count > MaximumDeclared)
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.ResourceLimited, $"Declared systems are limited to {MaximumDeclared} functions.");
        if (!(PiecewiseIntegrals.Bound(a, double.NegativeInfinity) < PiecewiseIntegrals.Bound(b, double.PositiveInfinity)))
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, "The interval needs a lower end below the upper end.");
        FunctionNorms.CheckWeight(weight, x, a, b);
        if (RecordedWeight(x, a, b, weight) is { } recorded && Polynomials(elements, x) is { } polynomials)
            return DeclaredPolynomials(elements, polynomials, x, a, b, weight, recorded);
        var norms = ImmutableArray.CreateBuilder<ExpressionNode>(elements.Count);
        var exact = true;
        for (var i = 0; i < elements.Count; i++)
        {
            Member(elements[i], x, a, b, weight, maximumPieces, maximumPanels, $"Function {i + 1} of the system: ");
            var square = Absolute(Weighted(Ex.Mul(elements[i], elements[i]), weight), x, a, b, maximumPieces, maximumPanels, $"‖φ_{i}‖²");
            if (square.Value <= 0)
                throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, $"Function {i + 1} of the system has norm 0, so it cannot carry a coefficient.");
            norms.Add(square.Status == ApproximationStatus.Exact && square.Closed is { } c ? S(c) : NumericalOperations.Number(square.Value));
        }
        var worst = (Ratio: 0.0, I: -1, J: -1);
        for (var i = 0; i < elements.Count; i++)
            for (var j = i + 1; j < elements.Count; j++)
            {
                var product = Absolute(Weighted(Ex.Mul(elements[i], elements[j]), weight), x, a, b, maximumPieces, maximumPanels, $"⟨φ_{i}, φ_{j}⟩");
                if (product.Status == ApproximationStatus.Exact && product.Closed is { } c && Ex.IsZero(S(c))) continue;
                exact = false;
                var ratio = Math.Abs(product.Value) / Math.Sqrt(D(norms[i]) * D(norms[j]));
                if (ratio > worst.Ratio) worst = (ratio, i, j);
            }
        if (worst.Ratio > OrthogonalityTolerance)
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.NotOrthogonal,
                $"Functions {worst.I + 1} and {worst.J + 1} of the system are not orthogonal: |⟨φ_{worst.I}, φ_{worst.J}⟩| is {G(worst.Ratio)} of √(‖φ_{worst.I}‖²·‖φ_{worst.J}‖²), above the tolerance {G(OrthogonalityTolerance)}. Use gramfit for a basis that is not orthogonal.");
        return new(OrthogonalFamily.Declared, x, a, b, weight, [.. elements], norms.MoveToImmutable(), false, "a declared system",
        [
            exact ? "Orthogonality of the declared system was checked exactly: every off-diagonal Gram entry is 0."
                  : $"Orthogonality of the declared system was checked numerically: every off-diagonal Gram entry is within {G(OrthogonalityTolerance)} of √(‖φ_i‖²·‖φ_j‖²).",
            CompletenessUnprovenNote,
        ]);
    }

    private const string CompletenessUnprovenNote = FunctionSpaceCodes.CompletenessUnproven
        + ": a declared system has no completeness certificate, even when it matches a classical family, because completeness depends on the system, the interval and the weight together.";

    private static RPoly[]? Polynomials(IReadOnlyList<ExpressionNode> elements, string x)
    {
        var polynomials = new RPoly[elements.Count];
        for (var i = 0; i < elements.Count; i++)
            if (!RPoly.TryParse(elements[i], x, out polynomials[i])) return null;
        return polynomials;
    }

    /// <summary>
    /// The classical family whose interval and weight are exactly the given ones, so that polynomial inner products can be taken from its recorded
    /// moments; the weights are compared at sample points inside the interval.
    /// </summary>
    internal static OrthogonalFamily? RecordedWeight(string x, ExpressionNode? a, ExpressionNode? b, ExpressionNode? weight)
    {
        var (lower, upper) = (PiecewiseIntegrals.Bound(a, double.NegativeInfinity), PiecewiseIntegrals.Bound(b, double.PositiveInfinity));
        double[] samples = (double.IsFinite(lower), double.IsFinite(upper)) switch
        {
            (true, true) => [-0.9, -0.35, 0.2, 0.65, 0.95],
            (true, false) => [0.2, 0.9, 2.3, 4.1, 7.5],
            (false, false) => [-2.5, -0.7, 0.3, 1.1, 3.2],
            _ => [],
        };
        if (samples.Length == 0) return null;
        foreach (var family in new[] { OrthogonalFamily.Legendre, OrthogonalFamily.ChebyshevT, OrthogonalFamily.ChebyshevU, OrthogonalFamily.Hermite,
                     OrthogonalFamily.HermiteProbabilists, OrthogonalFamily.Laguerre })
        {
            var system = Classical(family, x, 0);
            if (PiecewiseIntegrals.Bound(system.Lower, double.NegativeInfinity) != lower || PiecewiseIntegrals.Bound(system.Upper, double.PositiveInfinity) != upper) continue;
            var matches = samples.All(point =>
            {
                var expected = system.Weight is null ? 1.0 : D(Ex.Substitute(system.Weight, x, NumericalOperations.Number(point)));
                var actual = weight is null ? 1.0 : D(Ex.Substitute(weight, x, NumericalOperations.Number(point)));
                return Math.Abs(expected - actual) <= 1e-13 * Math.Abs(expected);
            });
            // The samples only screen; the recorded moments are used when the weights agree symbolically.
            if (matches && Ex.IsZero(S(Ex.Sub(weight ?? Ex.Int(1), system.Weight ?? Ex.Int(1))))) return family;
        }
        return null;
    }

    /// <summary>A declared polynomial system under a recorded classical weight: its Gram matrix is computed exactly from the weight's moments.</summary>
    private static OrthogonalSystem DeclaredPolynomials(IReadOnlyList<ExpressionNode> elements, RPoly[] polynomials, string x, ExpressionNode? a, ExpressionNode? b,
        ExpressionNode? weight, OrthogonalFamily recorded)
    {
        var (moment, constant) = Moments(recorded);
        var squares = polynomials.Select(p => Pair(p, p, moment)).ToArray();
        for (var i = 0; i < squares.Length; i++)
            if (squares[i].Numerator.IsZero)
                throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, $"Function {i + 1} of the system has norm 0, so it cannot carry a coefficient.");
        for (var i = 0; i < polynomials.Length; i++)
            for (var j = i + 1; j < polynomials.Length; j++)
            {
                var product = Pair(polynomials[i], polynomials[j], moment);
                if (product.Numerator.IsZero) continue;
                var ratio = Math.Abs(ToDouble(product)) / Math.Sqrt(ToDouble(squares[i]) * ToDouble(squares[j]));
                throw new FunctionSpaceRefusal(FunctionSpaceCodes.NotOrthogonal,
                    $"Functions {i + 1} and {j + 1} of the system are not orthogonal: ⟨φ_{i}, φ_{j}⟩ = {Ui.ReadableMathFormatter.Format(S(Ex.Mul(Ex.Rat(product), constant)))} exactly, {G(ratio)} of √(‖φ_{i}‖²·‖φ_{j}‖²). Use gramfit for a basis that is not orthogonal.");
            }
        return new(OrthogonalFamily.Declared, x, a, b, weight, [.. elements], [.. squares.Select(q => S(Ex.Mul(Ex.Rat(q), constant)))], false, "a declared system",
        [
            "Orthogonality of the declared system was checked exactly from the moments of the recorded weight: every off-diagonal Gram entry is 0.",
            CompletenessUnprovenNote,
        ]);
    }

    private static ExpressionNode Weighted(ExpressionNode integrand, ExpressionNode? weight) => weight is null ? integrand : Ex.Mul(integrand, weight);

    /// <summary>
    /// An integral already known to converge absolutely; failure to evaluate it is a resource limit. <paramref name="scale"/> bounds ∫ |integrand| (by
    /// Cauchy–Schwarz), so quadrature may stop once its error is a tiny fraction of that bound even when the value itself is far smaller.
    /// </summary>
    private static PiecewiseIntegral Absolute(ExpressionNode integrand, string x, ExpressionNode? a, ExpressionNode? b, int maximumPieces, int maximumPanels, string what,
        double scale = 0)
    {
        var tolerance = double.IsFinite(scale) && scale > 0 ? 1e-13 * scale : 0;
        var result = PiecewiseIntegrals.Integrate(PiecewiseIntegrals.Split(integrand, x, a, b, maximumPieces), x, maximumPanels, absolutelyConvergent: true, absoluteTolerance: tolerance);
        if (result.Verdict == IntegralVerdict.ResourceLimited)
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.ResourceLimited,
                string.Create(CultureInfo.InvariantCulture, $"The integral for {what} did not finish within its limits; the estimate so far is {result.Value:G10}."));
        if (!result.IsFinite)
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.ResourceLimited, $"The integral for {what} converges but was not evaluated within the limits.");
        return result;
    }

    /// <summary>
    /// The sum of the magnitudes of the terms a closed form adds, scaled through products and quotients: floating-point evaluation of the closed form
    /// has an absolute rounding error of a few units in the last place of this, however small the value itself is.
    /// </summary>
    private static double Magnitude(ExpressionNode node) => node switch
    {
        BinaryExpression { Operator: "+" or "-" } b => Magnitude(b.Left) + Magnitude(b.Right),
        BinaryExpression { Operator: "*" } b => Magnitude(b.Left) * Magnitude(b.Right),
        BinaryExpression { Operator: "/" } b => Magnitude(b.Left) / Math.Abs(D(b.Right)),
        UnaryExpression { Operator: "-" } u => Magnitude(u.Operand),
        _ => Math.Abs(D(node)),
    };

    /// <summary>True when evaluating the closed form in floating point loses more than a few digits of <paramref name="value"/> to cancellation.</summary>
    private static bool Cancels(ExpressionNode closed, double value)
        => !Ex.TryRational(closed, out _) && !(1e-15 * Magnitude(closed) <= 1e-12 * Math.Abs(value));

    /// <summary>
    /// Double-exponential quadrature of an integral already known to converge, piece by piece; its stopping test is relative to ∫ |integrand|, so a
    /// value far below that is still found to an absolute accuracy. Null when a piece cannot be evaluated or does not finish.
    /// </summary>
    private static (double Value, double Error)? Quadrature(ExpressionNode integrand, string x, ExpressionNode? a, ExpressionNode? b, double tolerance, int maximumPieces)
    {
        var split = PiecewiseIntegrals.Split(integrand, x, a, b, maximumPieces);
        double total = 0, error = 0;
        foreach (var piece in split.Pieces)
        {
            if (!DoubleFunction.TryCompile(piece.Body, x, out var compiled, out _)) return null;
            var q = QuadratureRules.DoubleExponential(compiled, piece.Lo, piece.Hi, tolerance);
            if (q.IsRefused || !double.IsFinite(q.Value)) return null;
            total += q.Value;
            error += q.ErrorEstimate;
        }
        return (total, error);
    }

    /// <summary>
    /// The integral of f·φ for a trigonometric element φ of harmonic k on the finite interval (a, b): each piece of f is cut at the half-periods
    /// (b − a)/(2k) of the harmonic and each part is integrated by double-exponential quadrature, so the number of nodes grows with k and a
    /// breakpoint or end singularity of f stays at an end of a part. A part whose last refinement still moved its value is accepted when that change is
    /// below <paramref name="absoluteTolerance"/>, a small fraction of the Cauchy–Schwarz bound on the whole integral. Null when f does not split
    /// completely or a part does not finish.
    /// </summary>
    private static (double Value, double Error)? HalfPeriods(ExpressionNode f, ExpressionNode element, string x, ExpressionNode a, ExpressionNode b, int harmonic,
        int maximumPieces, double absoluteTolerance)
    {
        if (harmonic < 1) return null;
        var split = PiecewiseIntegrals.Split(f, x, a, b, maximumPieces);
        var step = (D(b) - D(a)) / (2.0 * harmonic);
        if (!split.Complete || !(step > 0) || !double.IsFinite(step) || !DoubleFunction.TryCompile(element, x, out var phi, out _)) return null;
        double total = 0, error = 0;
        foreach (var piece in split.Pieces)
        {
            if (!DoubleFunction.TryCompile(piece.Body, x, out var body, out _) || !double.IsFinite(piece.Lo) || !double.IsFinite(piece.Hi)) return null;
            double compiled(double t) => body(t) * phi(t);
            var parts = Math.Max(1, (int)Math.Ceiling((piece.Hi - piece.Lo) / step - 1e-9));
            for (var j = 0; j < parts; j++)
            {
                var lo = piece.Lo + (piece.Hi - piece.Lo) * j / parts;
                var hi = j == parts - 1 ? piece.Hi : piece.Lo + (piece.Hi - piece.Lo) * (j + 1) / parts;
                var q = QuadratureRules.DoubleExponential(compiled, lo, hi);
                if (!double.IsFinite(q.Value) || (q.IsRefused && !(q.ErrorEstimate <= absoluteTolerance))) return null;
                total += q.Value;
                error += q.ErrorEstimate;
            }
        }
        return (total, error);
    }

    // ---- the classical polynomials by their recurrence ------------------------------------------------------------------------------------------

    /// <summary>
    /// The recurrence p_{n+1} = (A_n x + B_n) p_n − C_n p_{n−1} with p_0 = 1 and p_{−1} = 0 of a classical polynomial family, in the normalization of
    /// <see cref="Classical"/>: Legendre P_n, Chebyshev T_n and U_n, physicists' H_n, probabilists' He_n and Laguerre L_n.
    /// </summary>
    private static (double A, double B, double C) RecurrenceStep(OrthogonalFamily family, int n) => family switch
    {
        OrthogonalFamily.Legendre => ((2.0 * n + 1) / (n + 1), 0, n / (n + 1.0)),
        OrthogonalFamily.ChebyshevT => (n == 0 ? 1 : 2, 0, 1),
        OrthogonalFamily.ChebyshevU => (2, 0, 1),
        OrthogonalFamily.Hermite => (2, 0, 2.0 * n),
        OrthogonalFamily.HermiteProbabilists => (1, 0, n),
        OrthogonalFamily.Laguerre => (-1.0 / (n + 1), (2.0 * n + 1) / (n + 1), n / (n + 1.0)),
        _ => throw new ArgumentException("Only the classical polynomial families have a recorded recurrence.", nameof(family)),
    };

    /// <summary>φ_n(x) for a classical polynomial family by its forward recurrence, which is stable for these families where the expanded form is not.</summary>
    internal static double RecurrenceValue(OrthogonalFamily family, int n, double x)
    {
        double previous = 0, current = 1;
        for (var k = 0; k < n; k++)
        {
            var (a, b, c) = RecurrenceStep(family, k);
            (previous, current) = (current, (a * x + b) * current - c * previous);
        }
        return current;
    }

    /// <summary>
    /// Σ c_n φ_n(x) for a classical polynomial family by Clenshaw's backward recurrence b_k = c_k + (A_k x + B_k) b_{k+1} − C_{k+1} b_{k+2}, whose
    /// result is b_0. It never forms the expanded polynomials, so its rounding error stays near that of the largest term c_n φ_n(x).
    /// </summary>
    internal static double Clenshaw(OrthogonalFamily family, IReadOnlyList<double> coefficients, double x)
    {
        double next = 0, afterNext = 0;
        for (var k = coefficients.Count - 1; k >= 0; k--)
        {
            var (a, b, _) = RecurrenceStep(family, k);
            var c = k + 1 < coefficients.Count ? RecurrenceStep(family, k + 1).C : 0;
            (next, afterNext) = (coefficients[k] + (a * x + b) * next - c * afterNext, next);
        }
        return next;
    }

    /// <summary>
    /// The integral of g·φ_n over (a, b) for g = f·w, piece by piece by double-exponential quadrature, with φ_n evaluated by its recurrence. A piece whose
    /// last refinement still moved its value is accepted when that change is below <paramref name="absoluteTolerance"/>. Null when g does not split
    /// completely or a piece does not finish.
    /// </summary>
    private static (double Value, double Error)? ByRecurrence(ExpressionNode weighted, OrthogonalFamily family, int n, string x, ExpressionNode? a, ExpressionNode? b,
        int maximumPieces, double absoluteTolerance)
    {
        var split = PiecewiseIntegrals.Split(weighted, x, a, b, maximumPieces);
        if (!split.Complete) return null;
        double total = 0, error = 0;
        foreach (var piece in split.Pieces)
        {
            if (!DoubleFunction.TryCompile(piece.Body, x, out var body, out _)) return null;
            // Where the weight has underflowed to 0 the product is 0, however large φ_n is there.
            double integrand(double t) { var v = body(t); return v == 0 ? 0 : v * RecurrenceValue(family, n, t); }
            var q = QuadratureRules.DoubleExponential(integrand, piece.Lo, piece.Hi, 1e-12);
            if (!double.IsFinite(q.Value) || (q.IsRefused && !(q.ErrorEstimate <= absoluteTolerance))) return null;
            total += q.Value;
            error += q.ErrorEstimate;
        }
        return (total, error);
    }

    /// <summary>
    /// The squared error of S_N in L²_w for a classical polynomial system, with S_N evaluated by <see cref="Clenshaw"/> from the floating-point
    /// coefficients; the Chebyshev systems are integrated after x = cos θ as their coefficients were. Null when f does not split completely or a piece
    /// does not finish.
    /// </summary>
    private static (double Value, double Error)? ResidualByClenshaw(ExpressionNode f, OrthogonalSystem system, IReadOnlyList<double> coefficients, int maximumPieces)
    {
        var family = system.Family;
        var chebyshev = family is OrthogonalFamily.ChebyshevT or OrthogonalFamily.ChebyshevU;
        var variable = chebyshev ? Theta : system.Variable;
        var body = chebyshev ? Ex.Substitute(f, system.Variable, Ex.Fn("cos", Ex.Sym(Theta))) : f;
        Func<double, double> weight = static _ => 1;
        if (!chebyshev && system.Weight is { } w && !DoubleFunction.TryCompile(w, variable, out weight, out _)) return null;
        var split = PiecewiseIntegrals.Split(body, variable, chebyshev ? Ex.Int(0) : system.Lower, chebyshev ? Ex.Pi : system.Upper, maximumPieces);
        if (!split.Complete) return null;
        double total = 0, error = 0;
        foreach (var piece in split.Pieces)
        {
            if (!DoubleFunction.TryCompile(piece.Body, variable, out var g, out _)) return null;
            double integrand(double t)
            {
                if (chebyshev)
                {
                    var r = g(t) - Clenshaw(family, coefficients, Math.Cos(t));
                    return family == OrthogonalFamily.ChebyshevU ? r * r * Math.Sin(t) * Math.Sin(t) : r * r;
                }
                var omega = weight(t);
                if (omega == 0) return 0;
                var residual = g(t) - Clenshaw(family, coefficients, t);
                return residual * residual * omega;
            }
            var q = QuadratureRules.DoubleExponential(integrand, piece.Lo, piece.Hi, 1e-6);
            if (q.IsRefused || !double.IsFinite(q.Value)) return null;
            total += q.Value;
            error += q.ErrorEstimate;
        }
        return (total, error);
    }

    /// <summary>
    /// A degree d with |f| ≤ C·(1 + |x|)^d on the interval, read from the structure of f, or null: constants, x, bounded functions of anything (sin,
    /// cos, tanh, erf, sign, atan), exp of a polynomial that is bounded above on the interval, sums, products, quotients by constants and whole powers.
    /// <paramref name="halfLine"/> is set for [0, ∞) and clear for the whole line.
    /// </summary>
    private static int? Growth(ExpressionNode node, string x, bool halfLine)
    {
        if (!Ex.Mentions(node, x)) return double.IsFinite(D(node)) ? 0 : null;
        switch (node)
        {
            case SymbolExpression symbol when symbol.Name == x: return 1;
            case UnaryExpression { Operator: "-" } u: return Growth(u.Operand, x, halfLine);
            case FunctionExpression { Name: "sin" or "cos" or "tanh" or "erf" or "sign" or "atan", Arguments.Length: 1 }: return 0;
            case FunctionExpression { Name: "abs", Arguments.Length: 1 } f: return Growth(f.Arguments[0], x, halfLine);
            case FunctionExpression { Name: "exp", Arguments.Length: 1 } f when RPoly.TryParse(f.Arguments[0], x, out var q):
                // exp(q) is bounded where q is bounded above: a negative leading coefficient, and an even degree on the whole line.
                return q.Degree == 0 || q[q.Degree] < Rational.Zero && (halfLine || q.Degree % 2 == 0) ? 0 : null;
            case BinaryExpression { Operator: "+" or "-" } b when Growth(b.Left, x, halfLine) is { } l && Growth(b.Right, x, halfLine) is { } r: return Math.Max(l, r);
            case BinaryExpression { Operator: "*" } b when Growth(b.Left, x, halfLine) is { } l && Growth(b.Right, x, halfLine) is { } r: return l + r;
            case BinaryExpression { Operator: "/" } b when !Ex.Mentions(b.Right, x) && Math.Abs(D(b.Right)) > 0: return Growth(b.Left, x, halfLine);
            case BinaryExpression { Operator: "^" } b when Ex.TryRational(b.Right, out var n) && n.Denominator.IsOne && n.Numerator.Sign >= 0 && n.Numerator <= 64
                && Growth(b.Left, x, halfLine) is { } l:
                return l * (int)n.Numerator;
            default: return null;
        }
    }

    /// <summary>Membership of f in L²_w, refused unless it is shown; returns ‖f‖.</summary>
    private static NormOutcome Member(ExpressionNode f, string x, ExpressionNode? a, ExpressionNode? b, ExpressionNode? weight, int maximumPieces, int maximumPanels, string prefix)
    {
        var norm = FunctionNorms.Lp(f, x, a, b, new Rational(2, 1), weight, maximumPieces, maximumPanels);
        if (norm.IsMember) return norm;
        throw new FunctionSpaceRefusal(norm.Code ?? FunctionSpaceCodes.UndecidedMembership, prefix + norm.Message);
    }

    // ---- exact moments for polynomial integrands -------------------------------------------------------------------------------------------------

    private static Rational Factorial(int n)
    {
        var p = BigInteger.One;
        for (var k = 2; k <= n; k++) p *= k;
        return new Rational(p, 1);
    }

    /// <summary>(k − 1)!! for even k, the product of the odd numbers below k.</summary>
    private static Rational OddDoubleFactorial(int k)
    {
        var p = BigInteger.One;
        for (var m = k - 1; m > 1; m -= 2) p *= m;
        return new Rational(p, 1);
    }

    private static Rational EvenDoubleFactorial(int k)
    {
        var p = BigInteger.One;
        for (var m = k; m > 1; m -= 2) p *= m;
        return new Rational(p, 1);
    }

    /// <summary>The moments ∫ x^k w dx of each family's weight, as a rational times a constant shared with its squared norms.</summary>
    private static (Func<int, Rational> Moment, ExpressionNode Constant) Moments(OrthogonalFamily family) => family switch
    {
        OrthogonalFamily.Legendre => (k => k % 2 == 1 ? Rational.Zero : new Rational(2, k + 1), Ex.Int(1)),
        OrthogonalFamily.ChebyshevT => (k => k % 2 == 1 ? Rational.Zero : OddDoubleFactorial(k) / EvenDoubleFactorial(k), Ex.Pi),
        OrthogonalFamily.ChebyshevU => (k => k % 2 == 1 ? Rational.Zero : OddDoubleFactorial(k) / EvenDoubleFactorial(k + 2), Ex.Pi),
        OrthogonalFamily.Hermite => (k => k % 2 == 1 ? Rational.Zero : OddDoubleFactorial(k) / new Rational(BigInteger.Pow(2, k / 2), 1), Ex.Fn("sqrt", Ex.Pi)),
        OrthogonalFamily.HermiteProbabilists => (k => k % 2 == 1 ? Rational.Zero : OddDoubleFactorial(k), Ex.Fn("sqrt", Ex.Mul(Ex.Int(2), Ex.Pi))),
        OrthogonalFamily.Laguerre => (Factorial, Ex.Int(1)),
        _ => throw new ArgumentException("Only the classical polynomial families have recorded moments.", nameof(family)),
    };

    private static Rational NormRational(OrthogonalFamily family, int n) => family switch
    {
        OrthogonalFamily.Legendre => new Rational(2, 2 * n + 1),
        OrthogonalFamily.ChebyshevT => n == 0 ? Rational.One : new Rational(1, 2),
        OrthogonalFamily.ChebyshevU => new Rational(1, 2),
        OrthogonalFamily.Hermite => new Rational(BigInteger.Pow(2, n), 1) * Factorial(n),
        OrthogonalFamily.HermiteProbabilists => Factorial(n),
        _ => Rational.One,
    };

    private static Rational Pair(RPoly p, RPoly q, Func<int, Rational> moment)
    {
        var total = Rational.Zero;
        for (var i = 0; i <= p.Degree; i++)
        {
            if (p[i].Numerator.IsZero) continue;
            for (var j = 0; j <= q.Degree; j++)
                if (!q[j].Numerator.IsZero) total += p[i] * q[j] * moment(i + j);
        }
        return total;
    }

    // ---- exact arithmetic in powers of π -----------------------------------------------------------------------------------------------------------

    /// <summary>A rational as a double, scaled first so that numerators and denominators beyond the double range still convert.</summary>
    internal static double ToDouble(Rational q)
    {
        if (q.Numerator.IsZero) return 0;
        var shift = checked((int)(q.Denominator.GetBitLength() - BigInteger.Abs(q.Numerator).GetBitLength()) + 64);
        var scaled = shift >= 0 ? (q.Numerator << shift) / q.Denominator : q.Numerator / (q.Denominator << -shift);
        return Math.ScaleB((double)scaled, -shift);
    }

    /// <summary>The largest number of powers of π a Laurent polynomial may carry before exact arithmetic gives up.</summary>
    private const int MaximumLaurentTerms = 32;

    private static Laurent LTerm(Rational q, int power = 0) => q.Numerator.IsZero ? [] : new() { [power] = q };

    private static Laurent LAdd(Laurent a, Laurent b, Rational scale)
    {
        var sum = new Laurent(a);
        foreach (var (k, q) in b)
        {
            var next = (sum.TryGetValue(k, out var old) ? old : Rational.Zero) + scale * q;
            if (next.Numerator.IsZero) sum.Remove(k);
            else sum[k] = next;
        }
        return sum;
    }

    private static Laurent? LMul(Laurent a, Laurent b)
    {
        var product = new Laurent();
        foreach (var (i, p) in a)
            foreach (var (j, q) in b) product = LAdd(product, LTerm(p * q, i + j), Rational.One);
        return product.Count > MaximumLaurentTerms ? null : product;
    }

    /// <summary>The reciprocal of a single term r·π^k.</summary>
    private static Laurent? LInverse(Laurent a) => a.Count == 1 && a.First() is var (k, q) ? LTerm(Rational.One / q, -k) : null;

    /// <summary>A node as a Laurent polynomial in π with rational coefficients, or null: rationals, π, sums, products, quotients by a single term and whole powers.</summary>
    private static Laurent? TryLaurent(ExpressionNode node)
    {
        if (Ex.TryRational(node, out var r)) return LTerm(r);
        switch (node)
        {
            case NamedConstantExpression { Name: "pi" }: return LTerm(Rational.One, 1);
            case UnaryExpression { Operator: "-" } u: return TryLaurent(u.Operand) is { } o ? LAdd([], o, -Rational.One) : null;
            case BinaryExpression { Operator: "+" or "-" } b when TryLaurent(b.Left) is { } l && TryLaurent(b.Right) is { } rr:
                var sum = LAdd(l, rr, b.Operator == "+" ? Rational.One : -Rational.One);
                return sum.Count > MaximumLaurentTerms ? null : sum;
            case BinaryExpression { Operator: "*" } b when TryLaurent(b.Left) is { } l && TryLaurent(b.Right) is { } rr: return LMul(l, rr);
            case BinaryExpression { Operator: "/" } b when TryLaurent(b.Left) is { } l && TryLaurent(b.Right) is { } rr && LInverse(rr) is { } inverse: return LMul(l, inverse);
            case BinaryExpression { Operator: "^" } b when Ex.TryRational(b.Right, out var n) && n.Denominator.IsOne && BigInteger.Abs(n.Numerator) <= 64
                && TryLaurent(b.Left) is { } l:
                var basis = n.Numerator.Sign < 0 ? LInverse(l) : l;
                Laurent? power = LTerm(Rational.One);
                for (var i = 0; i < (int)BigInteger.Abs(n.Numerator) && power is not null && basis is not null; i++) power = LMul(power, basis);
                return basis is null ? null : power;
            default: return null;
        }
    }

    private static ExpressionNode LExpression(Laurent a)
    {
        ExpressionNode? sum = null;
        foreach (var (k, q) in a.Reverse())
        {
            var magnitude = q < Rational.Zero ? -q : q;
            ExpressionNode? pi = k == 0 ? null : Math.Abs(k) == 1 ? Ex.Pi : Ex.Pow(Ex.Pi, Ex.Int(Math.Abs(k)));
            var term = pi is null ? Ex.Rat(magnitude)
                : k < 0 ? Ex.Div(Ex.Rat(magnitude), pi)
                : magnitude == Rational.One ? pi : Ex.Mul(Ex.Rat(magnitude), pi);
            sum = sum is null ? (q < Rational.Zero ? Ex.Neg(term) : term) : q < Rational.Zero ? Ex.Sub(sum, term) : Ex.Add(sum, term);
        }
        return sum ?? Ex.Int(0);
    }

    private static double LValue(Laurent a) => a.Sum(static t => ToDouble(t.Value) * Math.Pow(Math.PI, t.Key));

    /// <summary>p(u) for u a Laurent polynomial, by Horner's rule.</summary>
    private static Laurent? LEvaluate(RPoly p, Laurent u)
    {
        Laurent? value = [];
        for (var i = p.Degree; i >= 0 && value is not null; i--)
            value = LMul(value, u) is { } scaled ? LAdd(scaled, LTerm(p[i]), Rational.One) : null;
        return value;
    }

    /// <summary>
    /// The sum of the given terms as a closed form: exact in powers of π when every term is a Laurent polynomial in π, otherwise simplified as a whole
    /// when there are few enough terms for that to be quick, otherwise null.
    /// </summary>
    private static (ExpressionNode? Closed, Laurent? Laurent) ClosedSum(IReadOnlyList<ExpressionNode?> terms)
    {
        if (terms.Any(static t => t is null)) return (null, null);
        Laurent? exact = [];
        foreach (var term in terms)
        {
            if (TryLaurent(term!) is not { } l) { exact = null; break; }
            exact = LAdd(exact, l, Rational.One);
            if (exact.Count > MaximumLaurentTerms) { exact = null; break; }
        }
        if (exact is not null) return (LExpression(exact), exact);
        if (terms.Count > 2 * MaximumDegree + 2) return (null, null);
        ExpressionNode sum = Ex.Int(0);
        foreach (var term in terms) sum = Ex.Add(sum, term!);
        return (S(sum), null);
    }

    // ---- exact trigonometric moments of piecewise polynomials ------------------------------------------------------------------------------------

    /// <summary>
    /// The trigonometric moment of <see cref="TrigMoment"/> in exact arithmetic when the ends, the centre and κ are rational multiples of powers of π
    /// and every phase κ(u − c) is a whole or half multiple of π; null otherwise.
    /// </summary>
    private static Laurent? TrigMomentLaurent(RPoly p, ExpressionNode u0, ExpressionNode u1, ExpressionNode middle, ExpressionNode kappa, bool cosine)
    {
        if (TryLaurent(kappa) is not { } k || LInverse(k) is not { } inverseKappa || TryLaurent(middle) is not { } centre) return null;
        Laurent total = [];
        foreach (var (u, sign) in new[] { (u1, 1), (u0, -1) })
        {
            if (TryLaurent(u) is not { } at || LMul(k, LAdd(at, centre, -Rational.One)) is not { } theta) return null;
            // θ/π must be a whole or half multiple: θ is 0 or a single term q·π.
            Rational q;
            if (theta.Count == 0) q = Rational.Zero;
            else if (theta.Count == 1 && theta.TryGetValue(1, out var t)) q = t;
            else return null;
            var twice = q * new Rational(2, 1);
            if (!twice.Denominator.IsOne) return null;
            var halves = (int)BigInteger.Remainder(BigInteger.Remainder(twice.Numerator, 4) + 4, 4);
            var (cos, sin) = halves switch { 0 => (1, 0), 1 => (0, 1), 2 => (-1, 0), _ => (0, -1) };
            var derivative = p;
            Laurent? scale = inverseKappa;
            for (var j = 0; j <= p.Degree && scale is not null; j++)
            {
                var (re, im) = ((j + 1) % 4) switch { 1 => (sin, -cos), 2 => (-cos, -sin), 3 => (-sin, cos), _ => (cos, sin) };
                var part = (cosine ? re : im) * (j % 2 == 0 ? 1 : -1) * sign;
                if (part != 0)
                {
                    if (LEvaluate(derivative, at) is not { } value || LMul(value, scale) is not { } term) return null;
                    total = LAdd(total, term, new Rational(part, 1));
                    if (total.Count > MaximumLaurentTerms) return null;
                }
                derivative = derivative.Derivative();
                scale = LMul(scale, inverseKappa);
            }
            if (scale is null) return null;
        }
        return total;
    }

    /// <summary>∫ p over [u0, u1] in exact arithmetic when the ends are Laurent polynomials in π; null otherwise.</summary>
    private static Laurent? PolynomialMomentLaurent(RPoly p, ExpressionNode u0, ExpressionNode u1)
    {
        var antiderivative = p.Antiderivative();
        return TryLaurent(u0) is { } a && TryLaurent(u1) is { } b && LEvaluate(antiderivative, b) is { } upper && LEvaluate(antiderivative, a) is { } lower
            ? LAdd(upper, lower, -Rational.One)
            : null;
    }

    /// <summary>cos θ and sin θ, exact when θ is a whole or half multiple of π.</summary>
    private static (ExpressionNode Cos, ExpressionNode Sin) Trig(ExpressionNode theta)
    {
        if (Ex.TryRational(S(Ex.Div(theta, Ex.Pi)), out var q))
        {
            if (q.Denominator.IsOne) return (Ex.Int(q.Numerator.IsEven ? 1 : -1), Ex.Int(0));
            if (q.Denominator == 2)
            {
                var odd = (q.Numerator - 1) / 2;
                return (Ex.Int(0), Ex.Int(odd.IsEven ? 1 : -1));
            }
        }
        if (Ex.IsZero(theta)) return (Ex.Int(1), Ex.Int(0));
        return (Ex.Fn("cos", theta), Ex.Fn("sin", theta));
    }

    private static double Horner(RPoly p, double x)
    {
        var value = 0.0;
        for (var i = p.Degree; i >= 0; i--) value = value * x + ToDouble(p[i]);
        return value;
    }

    /// <summary>
    /// ∫ p(x)·cos κ(x − c) dx or ∫ p(x)·sin κ(x − c) dx over [u0, u1] for a polynomial p, from repeated integration by parts:
    /// ∫ p·e^{iκ(x − c)} dx = e^{iκ(x − c)}·Σ_j (−1)^j p^{(j)}(x)/(iκ)^{j+1}. The decimal value is summed directly, without forming the closed form.
    /// </summary>
    private static (ExpressionNode Closed, double Value) TrigMoment(RPoly p, string x, ExpressionNode u0, ExpressionNode u1, ExpressionNode middle, ExpressionNode kappa, bool cosine)
    {
        ExpressionNode closed = Ex.Int(0);
        var value = 0.0;
        var kappaValue = D(kappa);
        foreach (var (u, sign) in new[] { (u1, 1), (u0, -1) })
        {
            var theta = S(Ex.Mul(kappa, S(Ex.Sub(u, middle))));
            var (cos, sin) = Trig(theta);
            var (cosValue, sinValue) = (D(cos), D(sin));
            var uValue = D(u);
            var derivative = p;
            for (var j = 0; j <= p.Degree; j++)
            {
                // The real and imaginary parts of (−i)^{j+1}·(cos θ + i sin θ).
                var (re, im, reValue, imValue) = ((j + 1) % 4) switch
                {
                    1 => (sin, Ex.Neg(cos), sinValue, -cosValue),
                    2 => (Ex.Neg(cos), Ex.Neg(sin), -cosValue, -sinValue),
                    3 => (Ex.Neg(sin), cos, -sinValue, cosValue),
                    _ => (cos, sin, cosValue, sinValue),
                };
                var part = cosine ? re : im;
                var partValue = cosine ? reValue : imValue;
                var factor = (j % 2 == 0 ? 1 : -1) * sign;
                var atU = S(Ex.Substitute(derivative.ToExpression(x), x, u));
                closed = Ex.Add(closed, Ex.Mul(Ex.Int(factor), Ex.Div(Ex.Mul(atU, part), Ex.Pow(kappa, Ex.Int(j + 1)))));
                value += factor * Horner(derivative, uValue) * partValue / Math.Pow(kappaValue, j + 1);
                derivative = derivative.Derivative();
            }
        }
        return (S(closed), value);
    }

    /// <summary>∫ p over [u0, u1] exactly from the antiderivative.</summary>
    private static (ExpressionNode Closed, double Value) PolynomialMoment(RPoly p, string x, ExpressionNode u0, ExpressionNode u1)
    {
        var antiderivative = p.Antiderivative();
        var closed = S(Ex.Sub(S(Ex.Substitute(antiderivative.ToExpression(x), x, u1)), S(Ex.Substitute(antiderivative.ToExpression(x), x, u0))));
        return (closed, Horner(antiderivative, D(u1)) - Horner(antiderivative, D(u0)));
    }

    /// <summary>
    /// The trigonometric coefficients of a piecewise polynomial f, integrated exactly piece by piece; null when a piece is not a polynomial or the
    /// expression cannot be split completely.
    /// </summary>
    internal static Expansion? FourierExact(ExpressionNode f, OrthogonalSystem system, int maximumPieces, List<string> notes)
    {
        var x = system.Variable;
        var split = PiecewiseIntegrals.Split(f, x, system.Lower, system.Upper, maximumPieces);
        if (!split.Complete) return null;
        var polynomials = new List<(RPoly Poly, ExpressionNode Lower, ExpressionNode Upper)>();
        foreach (var piece in split.Pieces)
        {
            if (piece.Lower is null || piece.Upper is null || !RPoly.TryParse(piece.Body, x, out var poly)) return null;
            polynomials.Add((poly, piece.Lower, piece.Upper));
        }
        var length = S(Ex.Sub(system.Upper!, system.Lower!));
        var middle = S(Ex.Div(Ex.Add(system.Lower!, system.Upper!), Ex.Int(2)));
        notes.Add("f is a polynomial on each piece, so every coefficient was integrated exactly by parts.");
        if (FourierLaurent(polynomials, system, length, middle) is { } exact) return exact with { Notes = [.. notes] };
        var values = ImmutableArray.CreateBuilder<double>(system.Count);
        var closed = ImmutableArray.CreateBuilder<ExpressionNode?>(system.Count);
        for (var n = 0; n < system.Count; n++)
        {
            ExpressionNode total = Ex.Int(0);
            var value = 0.0;
            foreach (var (poly, lower, upper) in polynomials)
            {
                var (pieceClosed, pieceValue) = n == 0
                    ? PolynomialMoment(poly, x, lower, upper)
                    : TrigMoment(poly, x, lower, upper, middle, Frequency((n + 1) / 2, length), cosine: n % 2 == 1);
                total = Ex.Add(total, pieceClosed);
                value += pieceValue;
            }
            var h = system.SquaredNorms[n];
            values.Add(value / D(h));
            closed.Add(S(Ex.Div(S(total), h)));
        }
        ExpressionNode square = Ex.Int(0);
        var squareValue = 0.0;
        foreach (var (poly, lower, upper) in polynomials)
        {
            var (c, v) = PolynomialMoment(poly.Mul(poly), x, lower, upper);
            square = Ex.Add(square, c);
            squareValue += v;
        }
        return new(system, values.MoveToImmutable(), closed.MoveToImmutable(), squareValue, S(square), ApproximationStatus.Exact, [.. notes]);
    }

    /// <summary>The exact trigonometric coefficients in powers of π, or null when a moment leaves that arithmetic.</summary>
    private static Expansion? FourierLaurent(List<(RPoly Poly, ExpressionNode Lower, ExpressionNode Upper)> polynomials, OrthogonalSystem system, ExpressionNode length,
        ExpressionNode middle)
    {
        var values = ImmutableArray.CreateBuilder<double>(system.Count);
        var closed = ImmutableArray.CreateBuilder<ExpressionNode?>(system.Count);
        for (var n = 0; n < system.Count; n++)
        {
            Laurent total = [];
            foreach (var (poly, lower, upper) in polynomials)
            {
                var moment = n == 0
                    ? PolynomialMomentLaurent(poly, lower, upper)
                    : TrigMomentLaurent(poly, lower, upper, middle, Frequency((n + 1) / 2, length), cosine: n % 2 == 1);
                if (moment is null) return null;
                total = LAdd(total, moment, Rational.One);
            }
            if (TryLaurent(system.SquaredNorms[n]) is not { } h || LInverse(h) is not { } inverse || LMul(total, inverse) is not { } coefficient) return null;
            values.Add(LValue(coefficient));
            closed.Add(LExpression(coefficient));
        }
        Laurent square = [];
        foreach (var (poly, lower, upper) in polynomials)
        {
            if (PolynomialMomentLaurent(poly.Mul(poly), lower, upper) is not { } moment) return null;
            square = LAdd(square, moment, Rational.One);
        }
        return new(system, values.MoveToImmutable(), closed.MoveToImmutable(), LValue(square), LExpression(square), ApproximationStatus.Exact, []);
    }

    // ---- coefficients ----------------------------------------------------------------------------------------------------------------------------

    internal static Expansion Coefficients(ExpressionNode f, OrthogonalSystem system, int maximumPieces = PiecewiseIntegrals.DefaultMaximumPieces,
        int maximumPanels = PiecewiseIntegrals.DefaultMaximumPanels)
    {
        var x = system.Variable;
        var notes = new List<string>(system.Notes) { FunctionNorms.ConventionNote };
        var recorded = system.Family switch
        {
            OrthogonalFamily.Fourier => null,
            OrthogonalFamily.Declared => Polynomials(system.Elements, x) is not null ? RecordedWeight(x, system.Lower, system.Upper, system.Weight) : null,
            _ => (OrthogonalFamily?)system.Family,
        };
        if (recorded is { } momentFamily && RPoly.TryParse(f, x, out var fp))
        {
            var (moment, constant) = Moments(momentFamily);
            var values = ImmutableArray.CreateBuilder<double>(system.Count);
            var closed = ImmutableArray.CreateBuilder<ExpressionNode?>(system.Count);
            for (var n = 0; n < system.Count; n++)
            {
                RPoly.TryParse(system.Elements[n], x, out var phi);
                var c = Pair(fp, phi, moment) / Pair(phi, phi, moment);
                values.Add(ToDouble(c));
                closed.Add(Ex.Rat(c));
            }
            var square = Pair(fp, fp, moment);
            var normClosed = S(Ex.Mul(Ex.Rat(square), constant));
            notes.Add("The integrand is a polynomial, so every coefficient was integrated exactly from the moments of the weight.");
            return new(system, values.MoveToImmutable(), closed.MoveToImmutable(), D(normClosed), normClosed, ApproximationStatus.Exact, [.. notes]);
        }
        if (system.Family == OrthogonalFamily.Fourier && FourierExact(f, system, maximumPieces, notes) is { } exactTrigonometric) return exactTrigonometric;

        // Each coefficient integral converges absolutely once f is in L²_w, by the Cauchy–Schwarz inequality.
        var statuses = new List<ApproximationStatus>();
        string variable;
        ExpressionNode? lower, upper, weight;
        ExpressionNode integrandBase;
        Func<int, ExpressionNode> element;
        double normSquared;
        ExpressionNode? normSquaredClosed;
        if (system.Family is OrthogonalFamily.ChebyshevT or OrthogonalFamily.ChebyshevU)
        {
            // x = cos θ turns the end singularities of the weight into a proper integral over [0, π].
            variable = Theta;
            lower = Ex.Int(0);
            upper = Ex.Pi;
            var t = Ex.Sym(Theta);
            integrandBase = Ex.Substitute(f, x, Ex.Fn("cos", t));
            weight = null;
            var membershipWeight = system.Family == OrthogonalFamily.ChebyshevU ? Ex.Pow(Ex.Fn("sin", t), Ex.Int(2)) : null;
            element = system.Family == OrthogonalFamily.ChebyshevT
                ? n => Ex.Fn("cos", Ex.Mul(Ex.Int(n), t))
                : n => Ex.Mul(Ex.Fn("sin", Ex.Mul(Ex.Int(n + 1), t)), Ex.Fn("sin", t));
            notes.Add("The integrals were taken after the substitution x = cos θ, which maps the weight onto [0, π] without end singularities.");
            var norm = Member(integrandBase, variable, lower, upper, membershipWeight, maximumPieces, maximumPanels, "");
            (normSquared, normSquaredClosed) = (norm.Value * norm.Value, norm.Status == ApproximationStatus.Exact && norm.Closed is { } c ? Square(c) : null);
            statuses.Add(norm.Status);
        }
        else
        {
            variable = x;
            lower = system.Lower;
            upper = system.Upper;
            weight = system.Weight;
            integrandBase = f;
            element = n => system.Elements[n];
            var norm = FunctionNorms.Lp(f, x, lower, upper, new Rational(2, 1), weight, maximumPieces, maximumPanels);
            if (norm.IsMember)
            {
                (normSquared, normSquaredClosed) = (norm.Value * norm.Value, norm.Status == ApproximationStatus.Exact && norm.Closed is { } c ? Square(c) : null);
                statuses.Add(norm.Status);
            }
            else if (norm.Membership == Membership.Undecided && system.Family is OrthogonalFamily.Hermite or OrthogonalFamily.HermiteProbabilists or OrthogonalFamily.Laguerre
                && (Growth(f, x, system.Family == OrthogonalFamily.Laguerre) is not null || FunctionNorms.EssentialSupremum(f, x, lower, upper, maximumPieces).IsMember))
            {
                // f grows at most polynomially and the weight has finite moments of every order, so f is in L²_w and ∫ f² w converges absolutely.
                var square = Absolute(Weighted(Ex.Mul(f, f), weight), x, lower, upper, maximumPieces, maximumPanels, "‖f‖²");
                (normSquared, normSquaredClosed) = (square.Value, square.Status == ApproximationStatus.Exact && square.Closed is { } c ? S(c) : null);
                statuses.Add(square.Status);
                notes.Add("f grows at most polynomially and the weight has finite moments of every order, so f is in L²_w.");
            }
            else throw new FunctionSpaceRefusal(norm.Code ?? FunctionSpaceCodes.UndecidedMembership, norm.Message);
        }

        var coefficients = ImmutableArray.CreateBuilder<double>(system.Count);
        var closedCoefficients = ImmutableArray.CreateBuilder<ExpressionNode?>(system.Count);
        var largestError = 0.0;
        var midpoint = ReflectionParity.MidpointOverPi(lower, upper);
        var halfPeriods = new List<int>();
        // The expanded P_n, H_n and L_n lose digits to cancellation as n grows, so a numerical inner product evaluates φ_n by its recurrence instead.
        var recurrence = system.Family is OrthogonalFamily.Legendre or OrthogonalFamily.Hermite or OrthogonalFamily.HermiteProbabilists or OrthogonalFamily.Laguerre;
        var byRecurrence = new List<int>();
        for (var n = 0; n < system.Count; n++)
        {
            var h = system.SquaredNorms[n];
            // The integral converges absolutely, so an integrand that is odd about the midpoint of a symmetric interval integrates to exactly 0.
            if (midpoint is { } m && ReflectionParity.Of(Weighted(Ex.Mul(integrandBase, element(n)), weight), variable, m) == Parity.Odd)
            {
                coefficients.Add(0);
                closedCoefficients.Add(Ex.Int(0));
                statuses.Add(ApproximationStatus.Exact);
                notes.Add($"⟨f, φ_{n}⟩ = 0 exactly: the integrand is odd about the midpoint of the interval, and its integral converges absolutely.");
                continue;
            }
            PiecewiseIntegral integral;
            try
            {
                integral = Absolute(Weighted(Ex.Mul(integrandBase, element(n)), weight), variable, lower, upper, maximumPieces,
                    system.Family == OrthogonalFamily.Fourier ? maximumPanels + 16 * ((n + 1) / 2) : maximumPanels, $"⟨f, φ_{n}⟩",
                    Math.Sqrt(normSquared * D(h)));
            }
            catch (FunctionSpaceRefusal refusal) when (refusal.Code == FunctionSpaceCodes.ResourceLimited && system.Family == OrthogonalFamily.Fourier
                && HalfPeriods(Weighted(integrandBase, weight), element(n), variable, lower!, upper!, (n + 1) / 2, maximumPieces, 1e-13 * Math.Sqrt(normSquared * D(h))) is { } split)
            {
                integral = new(IntegralVerdict.Finite, split.Value, null, ApproximationStatus.Estimate, split.Error, []);
                halfPeriods.Add(n);
            }
            catch (FunctionSpaceRefusal refusal) when (refusal.Code == FunctionSpaceCodes.ResourceLimited && recurrence
                && ByRecurrence(Weighted(integrandBase, weight), system.Family, n, variable, lower, upper, maximumPieces, 1e-13 * Math.Sqrt(normSquared * D(h))) is { } fallback)
            {
                integral = new(IntegralVerdict.Finite, fallback.Value, null, ApproximationStatus.Estimate, fallback.Error, []);
                byRecurrence.Add(n);
            }
            statuses.Add(integral.Status);
            var value = integral.Value;
            var error = integral.ErrorEstimate;
            // A closed form that carries a decimal, or that comes with an inexact status, is a rounded value, not a closed form.
            var closedIntegral = integral.Status == ApproximationStatus.Exact && integral.Closed is { } ci
                && !ci.CanonicalForm.Contains("decimal(", StringComparison.Ordinal) ? S(ci) : null;
            if (recurrence && closedIntegral is null && !byRecurrence.Contains(n)
                && ByRecurrence(Weighted(integrandBase, weight), system.Family, n, variable, lower, upper, maximumPieces, 1e-13 * Math.Sqrt(normSquared * D(h))) is { } stable)
            {
                value = stable.Value;
                error = stable.Error;
                byRecurrence.Add(n);
            }
            else if (integral.Closed is not null && (closedIntegral is null || Cancels(closedIntegral, value))
                && (recurrence
                    ? ByRecurrence(Weighted(integrandBase, weight), system.Family, n, variable, lower, upper, maximumPieces, 1e-13 * Math.Sqrt(normSquared * D(h)))
                    : Quadrature(Weighted(Ex.Mul(integrandBase, element(n)), weight), variable, lower, upper, 1e-12, maximumPieces)) is { } quadrature)
            {
                value = quadrature.Value;
                error = quadrature.Error;
                notes.Add(closedIntegral is null
                    ? $"The integrator returned ⟨f, φ_{n}⟩ only as a rounded number, so its value was recomputed by double-exponential quadrature."
                    : $"The closed form of ⟨f, φ_{n}⟩ cancels in floating point, so its decimal value was taken from double-exponential quadrature.");
            }
            coefficients.Add(value / D(h));
            closedCoefficients.Add(closedIntegral is { } c ? S(Ex.Div(c, h)) : null);
            if (double.IsFinite(error)) largestError = Math.Max(largestError, Math.Abs(error / D(h)));
            notes.AddRange(integral.Notes);
        }
        if (byRecurrence.Count > 0)
            notes.Add(byRecurrence.Count == 1
                ? $"⟨f, φ_{byRecurrence[0]}⟩ was integrated by double-exponential quadrature with φ_{byRecurrence[0]} evaluated by its three-term recurrence, which keeps the digits that the expanded polynomial loses to cancellation."
                : $"{byRecurrence.Count} coefficient integrals, from ⟨f, φ_{byRecurrence[0]}⟩ on, were integrated by double-exponential quadrature with each φ_n evaluated by its three-term recurrence, which keeps the digits that the expanded polynomials lose to cancellation.");
        if (halfPeriods.Count > 0)
            notes.Add(halfPeriods.Count == 1
                ? $"Adaptive quadrature did not finish ⟨f, φ_{halfPeriods[0]}⟩, so the interval was cut at every half-period of its harmonic and each part was integrated by double-exponential quadrature."
                : $"Adaptive quadrature did not finish {halfPeriods.Count} coefficient integrals, from ⟨f, φ_{halfPeriods[0]}⟩ on, so for each of them the interval was cut at every half-period of its harmonic and each part was integrated by double-exponential quadrature.");
        if (largestError > 0)
            notes.Add(string.Create(CultureInfo.InvariantCulture,
                $"The numerical coefficients carry absolute errors up to about {largestError:G3}; a coefficient smaller than that is not resolved."));
        var status = ApproximationStatuses.Weakest(statuses.Count == 0 ? [ApproximationStatus.Exact] : statuses);
        if (status != ApproximationStatus.Exact) notes.Add(UncertifiedNote);
        return new(system, coefficients.MoveToImmutable(), closedCoefficients.MoveToImmutable(), normSquared, normSquaredClosed, status, [.. notes.Distinct(StringComparer.Ordinal)]);
    }

    // ---- partial sums and the best-approximation error -------------------------------------------------------------------------------------------

    internal static PartialSum Partial(ExpressionNode f, OrthogonalSystem system, int maximumPieces = PiecewiseIntegrals.DefaultMaximumPieces,
        int maximumPanels = PiecewiseIntegrals.DefaultMaximumPanels)
    {
        var expansion = Coefficients(f, system, maximumPieces, maximumPanels);
        var x = system.Variable;
        var notes = new List<string>(expansion.Notes);
        var statuses = new List<ApproximationStatus> { expansion.Status };

        // S_N = Σ c_n φ_n: one polynomial when every coefficient and element is exact and polynomial, otherwise the sum term by term.
        ExpressionNode sum;
        var allClosed = expansion.Closed.All(c => c is not null);
        if (allClosed && system.Family != OrthogonalFamily.Fourier && expansion.Closed.All(c => Ex.TryRational(c!, out _))
            && system.Elements.All(e => RPoly.TryParse(e, x, out _)))
        {
            var total = RPoly.Zero;
            for (var n = 0; n < system.Count; n++)
            {
                Ex.TryRational(expansion.Closed[n]!, out var c);
                RPoly.TryParse(system.Elements[n], x, out var phi);
                total = total.Add(phi.Scale(c));
            }
            sum = total.ToExpression(x);
        }
        else
        {
            ExpressionNode? accumulated = null;
            for (var n = 0; n < system.Count; n++)
            {
                var coefficient = expansion.Closed[n] is { } c && !Cancels(c, expansion.Coefficients[n]) ? c : NumericalOperations.Number(expansion.Coefficients[n]);
                if (Ex.IsZero(coefficient)) continue;
                var term = Ex.Mul(coefficient, system.Elements[n]);
                accumulated = accumulated is null ? term : Ex.Add(accumulated, term);
            }
            sum = accumulated ?? Ex.Int(0);
        }

        // ‖f − S_N‖² = ‖f‖² − Σ |c_n|²‖φ_n‖², exactly when everything is exact, and directly when the floating-point difference cancels.
        double besselSum = 0;
        for (var n = 0; n < system.Count; n++) besselSum += expansion.Coefficients[n] * expansion.Coefficients[n] * D(system.SquaredNorms[n]);
        var (besselClosed, besselLaurent) = expansion.Status == ApproximationStatus.Exact ? BesselTerms(expansion) : (null, null);
        double error;
        ExpressionNode? errorClosed = null;
        if (besselLaurent is not null && expansion.NormSquaredClosed is { } normClosed && TryLaurent(normClosed) is { } normLaurent)
        {
            var difference = LAdd(normLaurent, besselLaurent, -Rational.One);
            errorClosed = LExpression(difference);
            error = LValue(difference);
        }
        else if (expansion.Status == ApproximationStatus.Exact && expansion.NormSquaredClosed is not null && besselClosed is not null
            && Ex.TryRational(S(Ex.Div(S(Ex.Sub(expansion.NormSquaredClosed, besselClosed)), NormConstant(system))), out var exactRatio))
        {
            errorClosed = S(Ex.Mul(Ex.Rat(exactRatio), NormConstant(system)));
            error = D(errorClosed);
        }
        else
        {
            error = expansion.NormSquared - besselSum;
            if (error <= CancellationThreshold * expansion.NormSquared)
            {
                // The residual is evaluated pointwise, where it is small without cancellation, and squared before integrating.
                var chebyshev = system.Family is OrthogonalFamily.ChebyshevT or OrthogonalFamily.ChebyshevU;
                var residual = Ex.Sub(f, sum);
                var direct = (system.Family is not (OrthogonalFamily.Fourier or OrthogonalFamily.Declared)
                    ? ResidualByClenshaw(f, system, expansion.Coefficients, maximumPieces) : null) ?? (chebyshev
                    ? Quadrature(Weighted(Ex.Pow(Ex.Substitute(residual, x, Ex.Fn("cos", Ex.Sym(Theta))), Ex.Int(2)),
                        system.Family == OrthogonalFamily.ChebyshevU ? Ex.Pow(Ex.Fn("sin", Ex.Sym(Theta)), Ex.Int(2)) : null), Theta, Ex.Int(0), Ex.Pi, 1e-6, maximumPieces)
                    : Quadrature(Weighted(Ex.Pow(residual, Ex.Int(2)), system.Weight), x, system.Lower, system.Upper, 1e-6, maximumPieces));
                notes.Add(string.Create(CultureInfo.InvariantCulture,
                    $"Warning: ‖f‖² − Σ |c_n|²‖φ_n‖² cancelled to {error:G3} against ‖f‖² = {expansion.NormSquared:G6}, so the error was computed directly as ‖f − S_N‖²."));
                if (direct is { } d)
                {
                    error = d.Value;
                    statuses.Add(ApproximationStatus.Estimate);
                }
                else
                {
                    error = Math.Max(error, 0);
                    statuses.Add(ApproximationStatus.Unverified);
                    notes.Add("The direct error could not be computed, so only the cancelled difference is reported.");
                }
            }
        }
        notes.Add(string.Create(CultureInfo.InvariantCulture,
            $"S_N is the best approximation to f from the span of the {system.Count} functions in L²_w; the squared error ‖f − S_N‖² is {(errorClosed is null ? error.ToString("G10", CultureInfo.InvariantCulture) : Ui.ReadableMathFormatter.Format(errorClosed))}."));
        notes.Add(system.Complete
            ? "Convergence: by completeness S_N → f in L²_w as N grows; pointwise and uniform convergence need more regularity of f."
            : "Convergence: the system has no completeness certificate, so S_N need not converge to f; it converges to the projection of f onto the closed span.");

        var jumps = Jumps(f, x, system.Lower, system.Upper, system.Family == OrthogonalFamily.Fourier, maximumPieces);
        foreach (var (point, size) in jumps)
        {
            var where = Ui.ReadableMathFormatter.Format(point);
            notes.Add(system.Family == OrthogonalFamily.Fourier
                ? string.Create(CultureInfo.InvariantCulture,
                    $"Gibbs phenomenon at x = {where}, a jump of {size:G6}: the partial sums converge in L² but not uniformly there, and overshoot by about {GibbsFraction:G6} of the jump ({Math.Abs(size) * GibbsFraction:G6}), the Wilbraham–Gibbs constant ((2/π)·Si(π) − 1)/2. More terms move the overshoot closer to the jump without shrinking it; it is a property of the series, not an error of the method.")
                : string.Create(CultureInfo.InvariantCulture,
                    $"Gibbs phenomenon at x = {where}, a jump of {size:G6}: the partial sums converge in L² but not uniformly there and overshoot near the jump; more terms do not remove the overshoot."));
        }
        var status = ApproximationStatuses.Weakest(statuses);
        if (status != ApproximationStatus.Exact) notes.Add(UncertifiedNote);
        return new(sum, error, errorClosed, expansion, status, jumps, [.. notes.Distinct(StringComparer.Ordinal)]);
    }

    /// <summary>The closed form of Σ |c_n|²‖φ_n‖², exact in powers of π when it can be.</summary>
    private static (ExpressionNode? Closed, Laurent? Laurent) BesselTerms(Expansion expansion)
        => ClosedSum([.. expansion.Closed.Select((c, n) => c is null ? null : (ExpressionNode?)Ex.Mul(Ex.Pow(c, Ex.Int(2)), expansion.System.SquaredNorms[n]))]);

    private static ExpressionNode NormConstant(OrthogonalSystem system) =>
        system.Family is OrthogonalFamily.Fourier or OrthogonalFamily.Declared ? Ex.Int(1) : Moments(system.Family).Constant;

    /// <summary>The jumps of f inside the interval, and for a periodic system the jump of its periodic extension at the ends.</summary>
    internal static ImmutableArray<(ExpressionNode Point, double Size)> Jumps(ExpressionNode f, string x, ExpressionNode? a, ExpressionNode? b, bool periodic,
        int maximumPieces = PiecewiseIntegrals.DefaultMaximumPieces)
    {
        var split = PiecewiseIntegrals.Split(f, x, a, b, maximumPieces);
        var jumps = ImmutableArray.CreateBuilder<(ExpressionNode, double)>();
        for (var i = 0; i + 1 < split.Pieces.Length; i++)
        {
            var point = split.Pieces[i].Upper!;
            var left = FunctionNorms.OneSided(split.Pieces[i].Body, x, point, LimitDirection.FromLeft);
            var right = FunctionNorms.OneSided(split.Pieces[i + 1].Body, x, point, LimitDirection.FromRight);
            var size = D(right) - D(left);
            if (double.IsFinite(size) && Math.Abs(size) > 1e-12) jumps.Add((point, size));
        }
        if (periodic && a is not null && b is not null)
        {
            var start = FunctionNorms.OneSided(split.Pieces[0].Body, x, a, LimitDirection.FromRight);
            var end = FunctionNorms.OneSided(split.Pieces[^1].Body, x, b, LimitDirection.FromLeft);
            var size = D(start) - D(end);
            if (double.IsFinite(size) && Math.Abs(size) > 1e-12) jumps.Add((a, size));
        }
        return jumps.ToImmutable();
    }

    // ---- Bessel and Parseval ---------------------------------------------------------------------------------------------------------------------

    internal static BesselOutcome Bessel(ExpressionNode f, OrthogonalSystem system, int maximumPieces = PiecewiseIntegrals.DefaultMaximumPieces,
        int maximumPanels = PiecewiseIntegrals.DefaultMaximumPanels)
    {
        var expansion = Coefficients(f, system, maximumPieces, maximumPanels);
        double sum = 0;
        for (var n = 0; n < system.Count; n++) sum += expansion.Coefficients[n] * expansion.Coefficients[n] * D(system.SquaredNorms[n]);
        var (closed, laurent) = BesselTerms(expansion);
        if (laurent is not null) sum = LValue(laurent);
        var normSquared = expansion.NormSquared;
        var gap = laurent is not null && expansion.NormSquaredClosed is { } normClosed && TryLaurent(normClosed) is { } normLaurent
            ? LValue(LAdd(normLaurent, laurent, -Rational.One))
            : closed is not null && expansion.NormSquaredClosed is not null
                && Ex.TryRational(S(Ex.Div(S(Ex.Sub(expansion.NormSquaredClosed, closed)), NormConstant(system))), out var gapRatio)
                ? D(S(Ex.Mul(Ex.Rat(gapRatio), NormConstant(system))))
                : normSquared - sum;
        var notes = new List<string>(expansion.Notes)
        {
            string.Create(CultureInfo.InvariantCulture, $"Bessel's inequality: Σ |c_n|²‖φ_n‖² through N = {sum:G15} ≤ ‖f‖² = {normSquared:G15}, short by {gap:G6}."),
            system.Complete
                ? "Parseval's identity holds for this system: the sum over all n equals ‖f‖², and the shortfall through N is ‖f − S_N‖²."
                : FunctionSpaceCodes.CompletenessUnproven + ": Parseval's identity is not claimed for a system without a completeness certificate; only Bessel's inequality is returned.",
        };
        return new(sum, closed, normSquared, expansion.NormSquaredClosed, gap, system.Complete, expansion.Status, [.. notes.Distinct(StringComparer.Ordinal)]);
    }

    // ---- the Gram system for a basis that is not orthogonal --------------------------------------------------------------------------------------

    /// <summary>
    /// κ₂ = λ_max(G)·λ_max(G⁻¹) for a rational symmetric positive definite Gram matrix, with G⁻¹ formed exactly, so the smallest eigenvalue of G is
    /// never read through the rounding of G itself. Null when G is singular.
    /// </summary>
    internal static double? ExactCondition(Rational[,] gram)
    {
        var n = gram.GetLength(0);
        var inverse = new double[n * n];
        for (var j = 0; j < n; j++)
        {
            var unit = new Rational[n];
            for (var i = 0; i < n; i++) unit[i] = i == j ? Rational.One : Rational.Zero;
            if (!RationalLinearSystem.TrySolve(gram, unit, out var column)) return null;
            for (var i = 0; i < n; i++) inverse[i * n + j] = ToDouble(column[i]);
        }
        var forward = new double[n * n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++) forward[i * n + j] = ToDouble(gram[i, j]);
        var large = DenseSpectral.SymmetricEigenSystem(new DenseMatrix(n, n, forward));
        var small = DenseSpectral.SymmetricEigenSystem(new DenseMatrix(n, n, inverse));
        if (large.Value is not { } l || small.Value is not { } s) return null;
        return l.Values.Max() * s.Values.Max();
    }

    internal static GramFit Gram(ExpressionNode f, IReadOnlyList<ExpressionNode> basis, string x, ExpressionNode? a, ExpressionNode? b, ExpressionNode? weight = null,
        double conditionBound = DefaultConditionBound, int maximumPieces = PiecewiseIntegrals.DefaultMaximumPieces, int maximumPanels = PiecewiseIntegrals.DefaultMaximumPanels)
    {
        var n = basis.Count;
        if (n == 0) throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, "The basis needs at least one function.");
        if (n > MaximumDeclared) throw new FunctionSpaceRefusal(FunctionSpaceCodes.ResourceLimited, $"Gram systems are limited to {MaximumDeclared} basis functions.");
        if (!(PiecewiseIntegrals.Bound(a, double.NegativeInfinity) < PiecewiseIntegrals.Bound(b, double.PositiveInfinity)))
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, "The interval needs a lower end below the upper end.");
        FunctionNorms.CheckWeight(weight, x, a, b);
        var fNorm = Member(f, x, a, b, weight, maximumPieces, maximumPanels, "");
        for (var i = 0; i < n; i++) Member(basis[i], x, a, b, weight, maximumPieces, maximumPanels, $"Basis function {i + 1}: ");
        var statuses = new List<ApproximationStatus> { fNorm.Status };
        var gram = new double[n * n];
        var gramExact = new Rational[n, n];
        var rhs = new double[n];
        var rhsExact = new Rational[n];
        var exact = true;
        var rhsIsExact = true;
        for (var i = 0; i < n; i++)
        {
            for (var j = i; j < n; j++)
            {
                var entry = Absolute(Weighted(Ex.Mul(basis[i], basis[j]), weight), x, a, b, maximumPieces, maximumPanels, $"G[{i + 1}, {j + 1}]");
                statuses.Add(entry.Status);
                gram[i * n + j] = gram[j * n + i] = entry.Value;
                if (entry.Status == ApproximationStatus.Exact && entry.Closed is { } c && Ex.TryRational(S(c), out var q)) gramExact[i, j] = gramExact[j, i] = q;
                else exact = false;
            }
            var right = Absolute(Weighted(Ex.Mul(f, basis[i]), weight), x, a, b, maximumPieces, maximumPanels, $"b[{i + 1}]");
            statuses.Add(right.Status);
            rhs[i] = right.Value;
            if (right.Status == ApproximationStatus.Exact && right.Closed is { } rc && Ex.TryRational(S(rc), out var rq)) rhsExact[i] = rq;
            else rhsIsExact = false;
        }
        var matrix = new DenseMatrix(n, n, gram);
        var condition = (exact ? ExactCondition(gramExact) : null) ?? DenseSpectral.ConditionNumber(matrix);
        var conditionText = exact || double.IsFinite(condition) && condition < 1e16
            ? condition.ToString("G3", CultureInfo.InvariantCulture)
            : "at least 1E+16 (numerically singular)";
        if (!(condition <= conditionBound))
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.IllConditioned,
                $"The Gram matrix has 2-norm condition number {conditionText}, above the bound {conditionBound.ToString("G3", CultureInfo.InvariantCulture)}, so its solution cannot be trusted in floating point. Orthogonalize the basis first, for example with an orthogonal polynomial family on the interval.");
        var notes = new List<string>
        {
            FunctionNorms.ConventionNote,
            $"The Gram matrix G_ij = ⟨ψ_j, ψ_i⟩ has 2-norm condition number {conditionText}.",
        };
        double[] solution;
        ImmutableArray<ExpressionNode?> closed;
        if (exact && rhsIsExact && RationalLinearSystem.TrySolve(gramExact, rhsExact, out var exactSolution))
        {
            solution = [.. exactSolution.Select(static q => ToDouble(q))];
            closed = [.. exactSolution.Select(static q => (ExpressionNode?)Ex.Rat(q))];
            notes.Add("Every Gram entry is rational, so the system was solved exactly.");
        }
        else
        {
            var cholesky = matrix.Cholesky();
            if (cholesky.Value is not { } l)
                throw new FunctionSpaceRefusal(FunctionSpaceCodes.IllConditioned,
                    $"The Gram matrix is not positive definite in floating point ({cholesky.Diagnostic}), so the basis is numerically dependent. Orthogonalize the basis first.");
            // L·y = b, then Lᵀ·c = y.
            var y = new double[n];
            for (var i = 0; i < n; i++)
            {
                var s = rhs[i];
                for (var k = 0; k < i; k++) s -= l[i, k] * y[k];
                y[i] = s / l[i, i];
            }
            solution = new double[n];
            for (var i = n - 1; i >= 0; i--)
            {
                var s = y[i];
                for (var k = i + 1; k < n; k++) s -= l[k, i] * solution[k];
                solution[i] = s / l[i, i];
            }
            closed = [.. Enumerable.Repeat<ExpressionNode?>(null, n)];
            statuses.Add(ApproximationStatus.Numerical);
            notes.Add("The Gram system was solved by a Cholesky factorization in floating point.");
        }
        ExpressionNode? fit = null;
        double explained = 0;
        for (var i = 0; i < n; i++)
        {
            var term = Ex.Mul(closed[i] ?? NumericalOperations.Number(solution[i]), basis[i]);
            fit = fit is null ? term : Ex.Add(fit, term);
            explained += solution[i] * rhs[i];
        }
        var error = fNorm.Value * fNorm.Value - explained;
        ExpressionNode? errorClosed = null;
        if (closed.All(static c => c is not null) && rhsIsExact && fNorm.Closed is { } normClosed && Ex.TryRational(Square(normClosed), out var normSquared))
        {
            var exactError = normSquared;
            for (var i = 0; i < n; i++)
            {
                Ex.TryRational(closed[i]!, out var ci);
                exactError -= ci * rhsExact[i];
            }
            errorClosed = Ex.Rat(exactError);
            error = ToDouble(exactError);
        }
        else if (error <= CancellationThreshold * fNorm.Value * fNorm.Value
            && Quadrature(Weighted(Ex.Pow(Ex.Sub(f, fit!), Ex.Int(2)), weight), x, a, b, 1e-6, maximumPieces) is { } direct)
        {
            notes.Add(string.Create(CultureInfo.InvariantCulture,
                $"Warning: ‖f‖² − bᵀc cancelled to {error:G3}, so the error was computed directly as ‖f − p‖²."));
            error = direct.Value;
            statuses.Add(ApproximationStatus.Estimate);
        }
        notes.Add($"The best approximation is {Ui.ReadableMathFormatter.Format(S(fit!))}.");
        notes.Add(errorClosed is not null
            ? $"Its squared error ‖f − p‖² = ‖f‖² − bᵀc is {Ui.ReadableMathFormatter.Format(errorClosed)}."
            : string.Create(CultureInfo.InvariantCulture, $"Its squared error ‖f − p‖² = ‖f‖² − bᵀc is {error:G10}."));
        var gramStatus = ApproximationStatuses.Weakest(statuses);
        if (gramStatus != ApproximationStatus.Exact) notes.Add(UncertifiedNote);
        return new([.. solution], closed, S(fit!), condition, error, errorClosed, gramStatus, [.. notes]);
    }
}
