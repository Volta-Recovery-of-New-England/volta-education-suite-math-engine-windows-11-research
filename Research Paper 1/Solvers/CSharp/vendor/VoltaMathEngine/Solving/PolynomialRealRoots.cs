using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Solving;

/// <summary>A real root of a polynomial with rational coefficients, held exactly as a rational or as an isolated algebraic number.</summary>
public sealed record RealRoot(Rational? Rational, AlgebraicNumber? Algebraic, int Multiplicity)
{
    public bool IsRational => Rational is not null;

    /// <summary>A binary approximation. Algebraic roots are refined by bisection on the defining polynomial.</summary>
    public double Approximate(int binaryDigits = 48) => Rational is { } value ? ToDouble(value) : Algebraic!.Approximate(binaryDigits);

    /// <summary>The root as an expression: a rational literal, or a polyroot form that names the defining polynomial and the isolating interval.</summary>
    public ExpressionNode ToExpression()
    {
        if (Rational is { } value) return RationalExpression.From(value);
        var algebraic = Algebraic!;
        return new FunctionExpression("polyroot",
        [
            algebraic.DefiningPolynomial.ToExpression(),
            new SymbolExpression(algebraic.Variable),
            RationalExpression.From(algebraic.LowerBound),
            RationalExpression.From(algebraic.UpperBound)
        ]);
    }

    /// <summary>
    /// The root as a radical when its defining polynomial is a x^2 + c (so the root is plus or minus the square root of a rational), written as k·sqrt(m) with m square-free;
    /// otherwise the polyroot form. Used where roots are combined further, since radicals multiply out and polyroot objects do not.
    /// </summary>
    public ExpressionNode ToRadicalExpression()
    {
        if (Algebraic is not { } algebraic) return ToExpression();
        var coefficients = algebraic.DefiningPolynomial.CoefficientList(algebraic.Variable);
        if (coefficients.Count == 3 && coefficients[1] != Numerics.Rational.Zero && QuadraticClosedForm.Roots(coefficients[0], coefficients[1], coefficients[2]) is { Real: true } pair)
        {
            var approximation = Approximate();
            return Math.Abs(pair.PlusApproximation!.Value - approximation) <= Math.Abs(pair.MinusApproximation!.Value - approximation) ? pair.Plus : pair.Minus;
        }
        if (coefficients.Count != 3 || coefficients[1] != Numerics.Rational.Zero) return ToExpression();
        var square = -coefficients[2] / coefficients[0];
        if (square.Numerator.Sign <= 0) return ToExpression();
        // sqrt(p/q) = sqrt(p q)/q; pull the square factors out of p q.
        var radicand = BigInteger.Abs(square.Numerator) * square.Denominator;
        BigInteger outside = 1;
        for (BigInteger factor = 2; factor * factor <= radicand; factor++)
        {
            if (factor > 100_000) return ToExpression();
            while ((radicand % (factor * factor)).IsZero) { radicand /= factor * factor; outside *= factor; }
        }
        var scale = new Rational(outside, square.Denominator);
        var sign = Approximate() < 0 ? -1 : 1;
        ExpressionNode magnitude = radicand.IsOne
            ? RationalExpression.From(scale)
            : scale == Numerics.Rational.One
                ? new FunctionExpression("sqrt", [LiteralExpression.Integer(radicand)])
                : new BinaryExpression("*", RationalExpression.From(scale), new FunctionExpression("sqrt", [LiteralExpression.Integer(radicand)]));
        return sign < 0 ? new UnaryExpression("-", magnitude) : magnitude;
    }

    internal static double ToDouble(Rational value) => value.ToDouble();
}

/// <summary>All real roots of a polynomial with multiplicities, plus whether the analysis reached all of them.</summary>
public sealed record RealRootAnalysis(ImmutableArray<RealRoot> Roots, bool Complete, string? IncompleteReason)
{
    public int TotalMultiplicity => Roots.Sum(static root => root.Multiplicity);
}

/// <summary>Exact real-root isolation for polynomials with rational coefficients. It uses only exact arithmetic: no iteration on floating point.</summary>
public static class PolynomialRealRoots
{
    public static RealRootAnalysis Analyze(SparsePolynomial polynomial, string variable, Symbolics.CasResourceProfile profile)
    {
        ArgumentNullException.ThrowIfNull(polynomial);
        ArgumentNullException.ThrowIfNull(profile);
        if (polynomial.IsZero) throw new ArgumentException("The zero polynomial has every number as a root.", nameof(polynomial));
        if (polynomial.Terms.Keys.Any(monomial => monomial.Exponents.Keys.Any(name => !name.Equals(variable, StringComparison.Ordinal))))
            throw new ArgumentException("Root analysis needs a polynomial in one variable.", nameof(polynomial));
        var degree = polynomial.DegreeIn(variable);
        if (degree < 1) return new([], true, null);

        var roots = new List<RealRoot>();
        var squareFreeParts = SquareFreeDecomposition(polynomial, variable);
        foreach (var (part, multiplicity) in squareFreeParts)
        {
            var remaining = part;
            foreach (var rational in RationalRoots(remaining, variable, profile))
            {
                roots.Add(new(rational, null, multiplicity));
                remaining = remaining.DivideBy(Linear(variable, rational), variable).Quotient;
            }
            if (remaining.DegreeIn(variable) < 1) continue;
            foreach (var found in Isolate(remaining, variable))
                roots.Add(new(found.Rational, found.Algebraic, multiplicity));
        }
        return new([.. Ordered(roots)], true, null);
    }

    /// <summary>Evaluates the polynomial at an exact rational point.</summary>
    public static Rational Evaluate(SparsePolynomial polynomial, string variable, Rational at)
    {
        var result = Rational.Zero;
        foreach (var coefficient in polynomial.CoefficientList(variable)) result = result * at + coefficient;
        return result;
    }

    /// <summary>Yun's decomposition: the polynomial as a product of pairwise coprime square-free parts raised to their multiplicities.</summary>
    public static IReadOnlyList<(SparsePolynomial Part, int Multiplicity)> SquareFreeDecomposition(SparsePolynomial polynomial, string variable)
    {
        var parts = new List<(SparsePolynomial, int)>();
        var derivative = polynomial.Derivative(variable);
        if (derivative.IsZero) return [(polynomial.MakeMonic(), 1)];
        var common = polynomial.Gcd(derivative, variable);
        var b = polynomial.DivideBy(common, variable).Quotient;
        var c = derivative.DivideBy(common, variable).Quotient;
        var d = c.Subtract(b.Derivative(variable));
        var index = 1;
        while (b.DegreeIn(variable) > 0)
        {
            var a = b.Gcd(d, variable);
            if (a.DegreeIn(variable) > 0) parts.Add((a.MakeMonic(), index));
            b = b.DivideBy(a, variable).Quotient;
            c = d.DivideBy(a, variable).Quotient;
            index++;
            d = c.Subtract(b.Derivative(variable));
            if (index > 4096) throw new InvalidOperationException("Square-free decomposition did not terminate.");
        }
        return parts;
    }

    private static SparsePolynomial Linear(string variable, Rational root)
        => FromCoefficients([Rational.One, -root], variable);

    internal static SparsePolynomial FromCoefficients(IReadOnlyList<Rational> descending, string variable)
    {
        var result = SparsePolynomial.Zero;
        for (var index = 0; index < descending.Count; index++)
        {
            var power = descending.Count - 1 - index;
            var exponents = power == 0 ? new Dictionary<string, int>() : new Dictionary<string, int> { [variable] = power };
            result = result.Add(SparsePolynomial.FromTerm(new PolynomialMonomial(exponents), descending[index]));
        }
        return result;
    }

    /// <summary>Rational roots by the rational root theorem on the integer-primitive polynomial. A divisor search past the profile limit is skipped, which leaves the root to isolation.</summary>
    private static IEnumerable<Rational> RationalRoots(SparsePolynomial polynomial, string variable, Symbolics.CasResourceProfile profile)
    {
        var coefficients = polynomial.CoefficientList(variable).ToList();
        var found = new List<Rational>();
        var zeros = 0;
        while (coefficients.Count > 1 && coefficients[^1] == Rational.Zero) { coefficients.RemoveAt(coefficients.Count - 1); zeros++; }
        if (zeros > 0) found.Add(Rational.Zero);
        if (coefficients.Count < 2) return found;
        var integers = ToPrimitiveIntegers(coefficients);
        var constant = BigInteger.Abs(integers[^1]);
        var leading = BigInteger.Abs(integers[0]);
        var limit = Math.Max(1, profile.MaxCandidateSearch) * 100;
        var numerators = Divisors(constant, limit);
        var denominators = Divisors(leading, limit);
        if (numerators is null || denominators is null || (long)numerators.Count * denominators.Count * 2 > limit) return found;
        var tried = new HashSet<Rational>();
        foreach (var p in numerators)
        foreach (var q in denominators)
        foreach (var sign in new[] { 1, -1 })
        {
            var candidate = new Rational(sign * p, q);
            if (!tried.Add(candidate)) continue;
            if (Horner(coefficients, candidate) == Rational.Zero) found.Add(candidate);
        }
        return found.Distinct().OrderBy(static r => r).ToList();
    }

    private static Rational Horner(IReadOnlyList<Rational> descending, Rational at)
    {
        var result = Rational.Zero;
        foreach (var coefficient in descending) result = result * at + coefficient;
        return result;
    }

    private static List<BigInteger> ToPrimitiveIntegers(IReadOnlyList<Rational> coefficients)
    {
        var scale = coefficients.Aggregate(BigInteger.One, static (current, c) => current / BigInteger.GreatestCommonDivisor(current, c.Denominator) * c.Denominator);
        var integers = coefficients.Select(c => c.Numerator * (scale / c.Denominator)).ToList();
        var content = integers.Aggregate(BigInteger.Zero, static (g, v) => BigInteger.GreatestCommonDivisor(g, v));
        return content.IsZero ? integers : integers.Select(v => v / content).ToList();
    }

    /// <summary>Positive divisors by trial division, or null when the value is too large to factor within the limit.</summary>
    private static List<BigInteger>? Divisors(BigInteger value, int limit)
    {
        if (value.IsZero) return null;
        var divisors = new List<BigInteger>();
        for (BigInteger candidate = 1; candidate * candidate <= value; candidate++)
        {
            if (candidate > 2_000_000) return null;
            if (!(value % candidate).IsZero) continue;
            divisors.Add(candidate);
            var other = value / candidate;
            if (other != candidate) divisors.Add(other);
            if (divisors.Count > limit) return null;
        }
        return divisors;
    }

    /// <summary>Isolates every real root of a square-free polynomial with a Sturm sequence over exact rationals.</summary>
    private static IEnumerable<RealRoot> Isolate(SparsePolynomial polynomial, string variable)
    {
        var sequence = SturmSequence(polynomial, variable);
        var bound = CauchyBound(polynomial, variable);
        var lower = -bound;
        var upper = bound;
        var results = new List<RealRoot>();
        Split(polynomial, variable, sequence, lower, upper, results);
        return results;
    }

    private static void Split(SparsePolynomial polynomial, string variable, IReadOnlyList<SparsePolynomial> sequence, Rational lower, Rational upper, List<RealRoot> results)
    {
        var count = SignChanges(sequence, variable, lower) - SignChanges(sequence, variable, upper);
        if (count <= 0) return;
        if (count == 1)
        {
            if (Evaluate(polynomial, variable, lower) == Rational.Zero || Evaluate(polynomial, variable, upper) == Rational.Zero)
                throw new InvalidOperationException("An isolation endpoint landed on a root.");
            results.Add(new(null, AlgebraicNumber.FromIsolatingInterval(polynomial, variable, lower, upper), 1));
            return;
        }
        var middle = NonRootMidpoint(polynomial, variable, lower, upper);
        Split(polynomial, variable, sequence, lower, middle, results);
        Split(polynomial, variable, sequence, middle, upper, results);
    }

    private static Rational NonRootMidpoint(SparsePolynomial polynomial, string variable, Rational lower, Rational upper)
    {
        foreach (var fraction in new[] { new Rational(1, 2), new Rational(1, 3), new Rational(2, 5), new Rational(3, 7), new Rational(4, 9), new Rational(5, 11) })
        {
            var candidate = lower + (upper - lower) * fraction;
            if (Evaluate(polynomial, variable, candidate) != Rational.Zero) return candidate;
        }
        throw new InvalidOperationException("No non-root split point was found.");
    }

    private static List<SparsePolynomial> SturmSequence(SparsePolynomial polynomial, string variable)
    {
        var sequence = new List<SparsePolynomial> { polynomial, polynomial.Derivative(variable) };
        while (true)
        {
            var remainder = sequence[^2].DivideBy(sequence[^1], variable).Remainder;
            if (remainder.IsZero) break;
            sequence.Add(remainder.Scale(-Rational.One));
        }
        return sequence;
    }

    private static int SignChanges(IReadOnlyList<SparsePolynomial> sequence, string variable, Rational at)
    {
        var changes = 0;
        var previous = 0;
        foreach (var member in sequence)
        {
            var sign = Evaluate(member, variable, at).Numerator.Sign;
            if (sign == 0) continue;
            if (previous != 0 && sign != previous) changes++;
            previous = sign;
        }
        return changes;
    }

    private static Rational CauchyBound(SparsePolynomial polynomial, string variable)
    {
        var coefficients = polynomial.CoefficientList(variable);
        var leading = coefficients[0];
        var largest = Rational.Zero;
        foreach (var coefficient in coefficients.Skip(1))
        {
            var ratio = coefficient / leading;
            if (ratio.Numerator.Sign < 0) ratio = -ratio;
            if (ratio > largest) largest = ratio;
        }
        return Rational.One + largest;
    }

    /// <summary>Orders roots by value. Isolating intervals of different roots can overlap until refined, so overlapping ones are refined first.</summary>
    private static List<RealRoot> Ordered(List<RealRoot> roots)
    {
        var algebraic = roots.Where(static r => r.Algebraic is not null).ToList();
        for (var round = 0; round < 512; round++)
        {
            var overlapping = false;
            var rationals = roots.Where(static r => r.Rational is not null).Select(static r => r.Rational!.Value).ToList();
            for (var i = 0; i < algebraic.Count; i++)
            {
                var number = algebraic[i].Algebraic!;
                if (!rationals.Any(value => value >= number.LowerBound && value <= number.UpperBound)) continue;
                overlapping = true;
                algebraic[i] = algebraic[i] with { Algebraic = number.Refined() };
            }
            for (var i = 0; i < algebraic.Count; i++)
            for (var j = i + 1; j < algebraic.Count; j++)
            {
                if (!Overlap(algebraic[i].Algebraic!, algebraic[j].Algebraic!)) continue;
                overlapping = true;
                algebraic[i] = algebraic[i] with { Algebraic = algebraic[i].Algebraic!.Refined() };
                algebraic[j] = algebraic[j] with { Algebraic = algebraic[j].Algebraic!.Refined() };
            }
            if (!overlapping) break;
        }
        var all = roots.Where(static r => r.Algebraic is null).Concat(algebraic).ToList();
        all.Sort(static (a, b) => Key(a).CompareTo(Key(b)));
        return all;

        static Rational Key(RealRoot root) => root.Rational ?? (root.Algebraic!.LowerBound + root.Algebraic.UpperBound) / new Rational(2, 1);
    }

    private static bool Overlap(AlgebraicNumber a, AlgebraicNumber b) => !(a.UpperBound < b.LowerBound || b.UpperBound < a.LowerBound);

    /// <summary>A canonical decimal string for a rational, for diagnostics.</summary>
    internal static string Describe(Rational value) => value.Denominator.IsOne
        ? value.Numerator.ToString(CultureInfo.InvariantCulture)
        : value.Numerator.ToString(CultureInfo.InvariantCulture) + "/" + value.Denominator.ToString(CultureInfo.InvariantCulture);
}

/// <summary>Builds exact expressions for rational numbers.</summary>
public static class RationalExpression
{
    public static ExpressionNode From(Rational value)
    {
        ExpressionNode Whole(BigInteger number) => number.Sign < 0
            ? new UnaryExpression("-", LiteralExpression.Integer(BigInteger.Negate(number)))
            : LiteralExpression.Integer(number);
        return value.Denominator.IsOne ? Whole(value.Numerator) : new BinaryExpression("/", Whole(value.Numerator), LiteralExpression.Integer(value.Denominator));
    }
}
