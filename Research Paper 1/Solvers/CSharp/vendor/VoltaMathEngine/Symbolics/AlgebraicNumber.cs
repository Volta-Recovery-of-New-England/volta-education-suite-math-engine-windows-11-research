using System.Numerics;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Symbolics;

/// <summary>
/// An exact real algebraic number selected by an isolating rational interval.
/// The interval is required to hold exactly one real root of the defining polynomial, and that root must change sign.
/// </summary>
public sealed class AlgebraicNumber : IComparable<AlgebraicNumber>
{
    private AlgebraicNumber(SparsePolynomial polynomial, string variable, Rational lower, Rational upper)
    {
        DefiningPolynomial = polynomial;
        Variable = variable;
        LowerBound = lower;
        UpperBound = upper;
    }

    public SparsePolynomial DefiningPolynomial { get; }
    public string Variable { get; }
    public Rational LowerBound { get; private set; }
    public Rational UpperBound { get; private set; }

    public static AlgebraicNumber FromIsolatingInterval(SparsePolynomial polynomial, string variable, Rational lower, Rational upper)
    {
        ArgumentNullException.ThrowIfNull(polynomial);
        _ = new VoltaMathEngine.Expressions.SymbolExpression(variable);
        if (polynomial.IsZero || polynomial.DegreeIn(variable) < 1)
            throw new ArgumentException("An algebraic number requires a nonconstant defining polynomial.", nameof(polynomial));
        if (lower >= upper) throw new ArgumentException("An isolating interval must have positive width.", nameof(upper));
        if (polynomial.Terms.Keys.Any(monomial => monomial.Exponents.Keys.Any(name => !name.Equals(variable, StringComparison.OrdinalIgnoreCase))))
            throw new InvalidOperationException("Algebraic numbers require a declared univariate domain.");
        if (Evaluate(polynomial, variable, lower) == Rational.Zero || Evaluate(polynomial, variable, upper) == Rational.Zero)
            throw new ArgumentException("Isolating interval endpoints cannot be roots.", nameof(lower));
        if (Sign(Evaluate(polynomial, variable, lower)) == Sign(Evaluate(polynomial, variable, upper)))
            throw new ArgumentException("The interval must bracket a sign-changing root.", nameof(lower));
        var roots = DistinctRootCount(polynomial, variable, lower, upper);
        if (roots != 1)
            throw new ArgumentException($"The interval holds {roots} distinct real roots of the polynomial; an isolating interval must hold exactly one.", nameof(lower));
        return new(polynomial, variable, lower, upper);
    }

    /// <summary>
    /// A double within a relative distance of 2^-<paramref name="binaryDigits"/> of the root, before the final rounding
    /// to double. The interval is bisected until its width meets that bound, however wide the isolating interval starts.
    /// </summary>
    public double Approximate(int binaryDigits = 48)
    {
        if (binaryDigits < 1) throw new ArgumentOutOfRangeException(nameof(binaryDigits));
        var lower = LowerBound;
        var upper = UpperBound;
        // The interval holds exactly one root, so a zero of the polynomial strictly inside it is the number itself.
        if (Sign(lower) < 0 && Sign(upper) > 0 && Evaluate(DefiningPolynomial, Variable, Rational.Zero) == Rational.Zero) return 0d;
        var scale = new Rational(BigInteger.Pow(2, binaryDigits), 1);
        var two = new Rational(2, 1);
        var lowerSign = Sign(Evaluate(DefiningPolynomial, Variable, lower));
        while (true)
        {
            // The root is nonzero here, so bisection eventually leaves zero outside the closed interval, and the
            // smaller endpoint magnitude is then a positive lower bound on the root's magnitude.
            if (Sign(lower) > 0 || Sign(upper) < 0)
            {
                var magnitude = Sign(lower) > 0 ? lower : -upper;
                if ((upper - lower) * scale <= magnitude) break;
            }
            var middle = (lower + upper) / two;
            var middleValue = Evaluate(DefiningPolynomial, Variable, middle);
            if (middleValue == Rational.Zero) return ToDouble(middle);
            if (Sign(middleValue) == lowerSign) lower = middle;
            else upper = middle;
        }
        return ToDouble((lower + upper) / two);
    }

    /// <summary>
    /// Orders two algebraic numbers exactly. Equal numbers are detected through a common root of the two defining
    /// polynomials inside the overlap of the intervals; distinct numbers are refined until their intervals separate.
    /// </summary>
    public int CompareTo(AlgebraicNumber? other)
    {
        ArgumentNullException.ThrowIfNull(other);
        if (ReferenceEquals(this, other)) return 0;
        var left = this;
        var right = other;
        if (Separated(left, right) is { } early) return early;
        if (SameNumber(left, right)) return 0;
        while (true)
        {
            left = left.Refined();
            right = right.Refined();
            if (Separated(left, right) is { } order) return order;
        }
    }

    /// <summary>Halves the isolating interval, keeping the half that holds the sign change. An exact midpoint root is bracketed by a narrow interval around it.</summary>
    internal AlgebraicNumber Refined()
    {
        // Each result lies inside the current interval and still brackets its sign change, so it holds the same single root.
        var middle = (LowerBound + UpperBound) / new Rational(2, 1);
        var middleValue = Evaluate(DefiningPolynomial, Variable, middle);
        if (middleValue == Rational.Zero)
        {
            var margin = (UpperBound - LowerBound) / new Rational(8, 1);
            return new(DefiningPolynomial, Variable, middle - margin, middle + margin);
        }
        return Sign(middleValue) == Sign(Evaluate(DefiningPolynomial, Variable, LowerBound))
            ? new(DefiningPolynomial, Variable, middle, UpperBound)
            : new(DefiningPolynomial, Variable, LowerBound, middle);
    }

    /// <summary>Evaluates the defining polynomial at an exact rational point.</summary>
    internal Rational EvaluateAt(Rational value) => Evaluate(DefiningPolynomial, Variable, value);

    public override string ToString() => $"root({Variable}; {LowerBound}, {UpperBound})";

    // Interval endpoints are never roots, so touching intervals already order their roots.
    private static int? Separated(AlgebraicNumber left, AlgebraicNumber right)
    {
        if (left.UpperBound <= right.LowerBound) return -1;
        if (left.LowerBound >= right.UpperBound) return 1;
        return null;
    }

    // Each interval holds exactly one root of its own polynomial. A common root of both polynomials lying in the
    // overlap is therefore the root of each interval, and equal numbers always give such a root.
    private static bool SameNumber(AlgebraicNumber left, AlgebraicNumber right)
    {
        var variable = left.Variable;
        var otherPolynomial = InVariable(right.DefiningPolynomial, right.Variable, variable);
        var common = left.DefiningPolynomial.Gcd(otherPolynomial, variable);
        if (common.DegreeIn(variable) < 1) return false;
        var lower = left.LowerBound >= right.LowerBound ? left.LowerBound : right.LowerBound;
        var upper = left.UpperBound <= right.UpperBound ? left.UpperBound : right.UpperBound;
        // The overlap endpoints are endpoints of one interval, so neither defining polynomial, nor their gcd, vanishes there.
        return lower < upper && DistinctRootCount(common, variable, lower, upper) > 0;
    }

    private static SparsePolynomial InVariable(SparsePolynomial polynomial, string from, string to)
    {
        if (string.Equals(from, to, StringComparison.Ordinal)) return polynomial;
        var coefficients = polynomial.CoefficientList(from);
        var result = SparsePolynomial.Zero;
        for (var index = 0; index < coefficients.Count; index++)
        {
            var power = coefficients.Count - 1 - index;
            var monomial = power == 0 ? new PolynomialMonomial() : new PolynomialMonomial(new Dictionary<string, int> { [to] = power });
            result = result.Add(SparsePolynomial.FromTerm(monomial, coefficients[index]));
        }
        return result;
    }

    // Sturm's theorem: with neither endpoint a root, the drop in sign changes of the Sturm chain counts the distinct
    // real roots in the interval. The chain ends in gcd(p, p'), so repeated roots are counted once.
    private static int DistinctRootCount(SparsePolynomial polynomial, string variable, Rational lower, Rational upper)
    {
        var chain = new List<SparsePolynomial> { polynomial, polynomial.Derivative(variable) };
        while (!chain[^1].IsZero && chain[^1].DegreeIn(variable) > 0)
        {
            var remainder = chain[^2].DivideBy(chain[^1], variable).Remainder;
            if (remainder.IsZero) break;
            chain.Add(remainder.Scale(-Rational.One));
        }
        return SignChanges(chain, variable, lower) - SignChanges(chain, variable, upper);
    }

    private static int SignChanges(IReadOnlyList<SparsePolynomial> chain, string variable, Rational at)
    {
        var changes = 0;
        var previous = 0;
        foreach (var member in chain)
        {
            var sign = Sign(Evaluate(member, variable, at));
            if (sign == 0) continue;
            if (previous != 0 && sign != previous) changes++;
            previous = sign;
        }
        return changes;
    }

    private static Rational Evaluate(SparsePolynomial polynomial, string variable, Rational value)
    {
        var result = Rational.Zero;
        foreach (var power in Enumerable.Range(0, polynomial.DegreeIn(variable) + 1).Reverse())
        {
            var coefficient = polynomial.CoefficientOf(variable, power).Terms.TryGetValue(new PolynomialMonomial(), out var exact)
                ? exact
                : Rational.Zero;
            result = result * value + coefficient;
        }
        return result;
    }

    private static int Sign(Rational value) => value.Numerator.Sign;

    // Scales the quotient to about 64 significant bits before converting, so huge or tiny rationals keep their value
    // instead of becoming infinity over infinity.
    private static double ToDouble(Rational value)
    {
        if (value.Numerator.IsZero) return 0d;
        var shift = (int)(value.Denominator.GetBitLength() - BigInteger.Abs(value.Numerator).GetBitLength()) + 64;
        var scaled = shift >= 0
            ? (value.Numerator << shift) / value.Denominator
            : value.Numerator / (value.Denominator << -shift);
        return Math.ScaleB((double)scaled, -shift);
    }
}
