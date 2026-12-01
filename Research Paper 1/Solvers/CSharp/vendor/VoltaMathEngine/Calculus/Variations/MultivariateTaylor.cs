using System.Numerics;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Substrate;

namespace VoltaMathEngine.Calculus.Variations;

/// <summary>Multi-index arithmetic: enumeration in graded lexicographic order, factorials, binomials and multinomial coefficients, all exact.</summary>
internal static class MultiIndices
{
    /// <summary>
    /// Every exponent vector in <paramref name="variables"/> variables of total degree at most <paramref name="maximumDegree"/>: lower total degree
    /// first, and within one degree the larger exponent of an earlier variable first (x², xy, y²).
    /// </summary>
    internal static IReadOnlyList<int[]> UpToDegree(int variables, int maximumDegree)
    {
        var result = new List<int[]>();
        for (var degree = 0; degree <= maximumDegree; degree++) result.AddRange(OfDegree(variables, degree));
        return result;
    }

    internal static IReadOnlyList<int[]> OfDegree(int variables, int degree)
    {
        var result = new List<int[]>();
        var current = new int[variables];
        void Fill(int position, int remaining)
        {
            if (position == variables - 1) { current[position] = remaining; result.Add((int[])current.Clone()); return; }
            for (var e = remaining; e >= 0; e--) { current[position] = e; Fill(position + 1, remaining - e); }
        }
        if (variables > 0) Fill(0, degree);
        return result;
    }

    /// <summary>The number of exponent vectors of total degree at most d in n variables, C(n + d, d).</summary>
    internal static BigInteger CountUpToDegree(int variables, int maximumDegree) => Binomial(variables + maximumDegree, maximumDegree);

    internal static BigInteger Factorial(int n)
    {
        var value = BigInteger.One;
        for (var k = 2; k <= n; k++) value *= k;
        return value;
    }

    internal static BigInteger Binomial(int n, int k)
    {
        if (k < 0 || k > n) return BigInteger.Zero;
        return Factorial(n) / (Factorial(k) * Factorial(n - k));
    }

    /// <summary>α! = α₁! α₂! ⋯.</summary>
    internal static BigInteger Factorial(IReadOnlyList<int> alpha) => alpha.Aggregate(BigInteger.One, static (p, a) => p * Factorial(a));

    /// <summary>(k₁ + ⋯ + kₘ)! / (k₁! ⋯ kₘ!).</summary>
    internal static BigInteger Multinomial(IReadOnlyList<int> k) => Factorial(k.Sum()) / Factorial(k);

    /// <summary>C(α, β) = α! / (β! (α − β)!), zero unless β ≤ α componentwise.</summary>
    internal static BigInteger Binomial(IReadOnlyList<int> alpha, IReadOnlyList<int> beta)
    {
        var value = BigInteger.One;
        for (var i = 0; i < alpha.Count; i++) value *= Binomial(alpha[i], beta[i]);
        return value;
    }

    /// <summary>Every β ≤ α componentwise, in graded lexicographic order.</summary>
    internal static IReadOnlyList<int[]> Below(IReadOnlyList<int> alpha) =>
        [.. UpToDegree(alpha.Count, alpha.Sum()).Where(beta => beta.Zip(alpha).All(static p => p.First <= p.Second))];

    internal static string Text(IReadOnlyList<int> alpha) => "(" + string.Join(", ", alpha) + ")";
}

/// <summary>A cache of the mixed partial derivatives ∂^α f, each obtained from one already computed by a single exact differentiation.</summary>
internal sealed class PartialDerivativeTable(ExpressionNode function, IReadOnlyList<string> variables)
{
    private readonly Dictionary<string, ExpressionNode> _cache = new(StringComparer.Ordinal) { [Key(new int[variables.Count])] = function };

    private static string Key(IReadOnlyList<int> alpha) => string.Join(",", alpha);

    internal ExpressionNode Get(IReadOnlyList<int> alpha)
    {
        var key = Key(alpha);
        if (_cache.TryGetValue(key, out var known)) return known;
        var last = -1;
        for (var i = alpha.Count - 1; i >= 0; i--) if (alpha[i] > 0) { last = i; break; }
        var lower = alpha.ToArray();
        lower[last]--;
        var value = VariationalAlgebra.D(Get(lower), variables[last]);
        _cache[key] = value;
        return value;
    }
}

internal enum RemainderState
{
    /// <summary>Every derivative of order N + 1 vanishes identically, so the polynomial is the function and the remainder is exactly zero.</summary>
    ExactlyZero,
    /// <summary>A Lagrange bound was established from certified enclosures of every derivative of order N + 1 on the declared box.</summary>
    Bounded,
    /// <summary>No neighbourhood was declared, or some derivative had no enclosure on it, so no bound is offered.</summary>
    Unverified,
}

/// <summary>The Lagrange remainder of a multivariate Taylor polynomial on a declared box, which is convex, so the mean value form applies on it.</summary>
internal sealed record MultivariateRemainder(RemainderState State, AmpStatus Status, Rational? Bound, string Detail);

internal sealed record MultivariateTaylorTerm(int[] Alpha, ExpressionNode Derivative, ExpressionNode Coefficient);

internal sealed record MultivariateTaylorResult(
    VariationsDisposition Disposition,
    AmpStatus Status,
    ExpressionNode? Polynomial,
    IReadOnlyList<MultivariateTaylorTerm> Terms,
    MultivariateRemainder? Remainder,
    string Detail);

/// <summary>
/// The Taylor polynomial T_N(x) = Σ_{|α| ≤ N} ∂^α f(a) / α! · (x − a)^α in several variables, from exact partial derivatives evaluated exactly at a.
/// Terms are in graded lexicographic order. The point must be one where f and every derivative used are defined; a derivative that has no exact rule,
/// or a value that is not finite, is a refusal. The remainder is offered only as a Lagrange bound from certified enclosures on a declared box around
/// a rational point, and only for the derivatives of order N + 1 that the bound needs; otherwise it is marked unverified.
/// </summary>
internal static class MultivariateTaylor
{
    internal const int MaximumVariables = 6;
    internal const int MaximumDegree = 16;
    internal const int MaximumTerms = 500;

    internal static MultivariateTaylorResult Expand(ExpressionNode function, IReadOnlyList<string> variables, IReadOnlyList<ExpressionNode> point, int degree, IReadOnlyList<Rational>? radii = null)
    {
        try
        {
            return ExpandCore(function, variables, point, degree, radii);
        }
        catch (VariationsStop stop)
        {
            return new(stop.Disposition, AmpStatus.Formal, null, [], null, stop.Message);
        }
    }

    private static MultivariateTaylorResult ExpandCore(ExpressionNode function, IReadOnlyList<string> variables, IReadOnlyList<ExpressionNode> point, int degree, IReadOnlyList<Rational>? radii)
    {
        if (variables.Count == 0 || variables.Count != point.Count) throw new VariationsStop(VariationsDisposition.Refused, "the point needs one coordinate per variable");
        if (degree < 0) throw new VariationsStop(VariationsDisposition.Refused, "the degree must be a nonnegative integer");
        if (variables.Count > MaximumVariables || degree > MaximumDegree || MultiIndices.CountUpToDegree(variables.Count, degree) > MaximumTerms)
            throw new VariationsStop(VariationsDisposition.ResourceLimited,
                $"the expansion is limited to {MaximumVariables} variables, degree {MaximumDegree} and {MaximumTerms} terms; this request has {MultiIndices.CountUpToDegree(variables.Count, degree)} terms");
        foreach (var coordinate in point)
            foreach (var variable in variables)
                if (Ex.Mentions(coordinate, variable)) throw new VariationsStop(VariationsDisposition.Refused, "the point must not mention the variables");

        var table = new PartialDerivativeTable(function, variables);
        var terms = new List<MultivariateTaylorTerm>();
        ExpressionNode polynomial = Ex.Int(0);
        foreach (var alpha in MultiIndices.UpToDegree(variables.Count, degree))
        {
            var value = ValueAt(table.Get(alpha), variables, point, alpha);
            var coefficient = VariationalAlgebra.Simplify(Ex.Div(value, Ex.Rat(new Rational(MultiIndices.Factorial(alpha), BigInteger.One))));
            terms.Add(new(alpha, value, coefficient));
            if (Ex.IsZero(coefficient)) continue;
            ExpressionNode monomial = coefficient;
            for (var i = 0; i < alpha.Length; i++)
            {
                if (alpha[i] == 0) continue;
                var shift = Ex.IsZero(point[i]) ? Ex.Sym(variables[i]) : Ex.Sub(Ex.Sym(variables[i]), point[i]);
                monomial = Ex.Mul(monomial, alpha[i] == 1 ? shift : Ex.Pow(shift, alpha[i]));
            }
            polynomial = Ex.IsZero(polynomial) ? monomial : Ex.Add(polynomial, monomial);
        }

        var remainder = Remainder(table, variables, point, degree, radii);
        var status = remainder.State == RemainderState.Bounded ? AmpStatus.Certified : AmpStatus.Exact;
        return new(VariationsDisposition.Proven, status, polynomial, terms, remainder, "");
    }

    /// <summary>∂^α f at the point, exactly. A value that does not evaluate to a finite number, where it has no free symbol, is a refusal.</summary>
    private static ExpressionNode ValueAt(ExpressionNode derivative, IReadOnlyList<string> variables, IReadOnlyList<ExpressionNode> point, int[] alpha)
    {
        var value = VariationalAlgebra.Simplify(VariationalAlgebra.Substitute(derivative, variables, point));
        var free = Ex.FreeSymbols(value);
        if (free.Count == 0 && (!DoubleFunction.TryCompile(value, "\u0001", out var compiled, out _) || !double.IsFinite(Safe(compiled))))
            throw new VariationsStop(VariationsDisposition.Refused,
                $"the point is a singular point: the derivative of order {MultiIndices.Text(alpha)} is not defined there");
        if (value.TraversePreOrder().Any(static n => n is FunctionExpression { Name: "diff" or "partial" }))
            throw new VariationsStop(VariationsDisposition.Refused, $"the derivative of order {MultiIndices.Text(alpha)} has no closed form at the point");
        return value;

        static double Safe(Func<double, double> f)
        {
            try { return f(0); }
            catch (ArithmeticException) { return double.NaN; }
        }
    }

    private static Rational Abs(Rational r) => r < Rational.Zero ? -r : r;

    private static Rational Max(Rational a, Rational b) => a > b ? a : b;

    private static MultivariateRemainder Remainder(PartialDerivativeTable table, IReadOnlyList<string> variables, IReadOnlyList<ExpressionNode> point, int degree, IReadOnlyList<Rational>? radii)
    {
        var next = MultiIndices.OfDegree(variables.Count, degree + 1);
        List<ExpressionNode> derivatives;
        try { derivatives = [.. next.Select(table.Get)]; }
        catch (VariationsStop stop)
        {
            return new(RemainderState.Unverified, AmpStatus.Formal, null, $"the derivatives of order {degree + 1} could not be formed exactly: {stop.Message}");
        }

        var allZero = true;
        foreach (var derivative in derivatives)
        {
            var zero = VariationalAlgebra.IsIdenticallyZero(derivative);
            if (zero == false) allZero = false;
            if (zero is null) allZero = false;
        }
        if (allZero)
            return new(RemainderState.ExactlyZero, AmpStatus.Exact, Rational.Zero, $"every derivative of order {degree + 1} is identically zero, so the polynomial equals the function and the remainder is exactly zero");

        if (radii is null)
            return new(RemainderState.Unverified, AmpStatus.Formal, null,
                "no neighbourhood was given, so the remainder is not bounded; give half-widths of a box around the point to bound it");
        var centre = new List<Rational>();
        foreach (var coordinate in point)
        {
            if (!Ex.TryRational(coordinate, out var c))
                return new(RemainderState.Unverified, AmpStatus.Formal, null, "the remainder is bounded only around a point with rational coordinates");
            centre.Add(c);
        }
        if (radii.Count != variables.Count || radii.Any(static r => r <= Rational.Zero))
            return new(RemainderState.Unverified, AmpStatus.Formal, null, "the neighbourhood needs one positive half-width per variable");

        var box = new RationalBox(variables.Select((v, i) => (v, new CertifiedEnclosure(centre[i] - radii[i], centre[i] + radii[i])))
            .ToDictionary(static p => p.v, static p => p.Item2, StringComparer.Ordinal));
        var bound = Rational.Zero;
        for (var k = 0; k < next.Count; k++)
        {
            var enclosure = BoxEnclosure.Of(derivatives[k], box);
            if (enclosure is null)
                return new(RemainderState.Unverified, AmpStatus.Formal, null,
                    $"the derivative of order {MultiIndices.Text(next[k])} has no certified enclosure on the box, so no bound is offered");
            var magnitude = Max(Abs(enclosure.Lower), Abs(enclosure.Upper));
            var term = magnitude / new Rational(MultiIndices.Factorial(next[k]), BigInteger.One);
            for (var i = 0; i < variables.Count; i++) term *= Ex.IntegerPower(radii[i], next[k][i]);
            bound += term;
        }
        return new(RemainderState.Bounded, AmpStatus.Certified, bound,
            $"on the box |{string.Join("|, |", variables.Select((v, i) => $"{v} - {centre[i]}"))}| ≤ ({string.Join(", ", radii)}), |R_{degree}| ≤ {bound} by the Lagrange form, with each derivative of order {degree + 1} bounded by a certified enclosure");
    }
}
