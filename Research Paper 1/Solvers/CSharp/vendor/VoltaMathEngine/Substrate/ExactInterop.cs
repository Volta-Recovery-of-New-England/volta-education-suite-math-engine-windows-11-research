using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Substrate;

/// <summary>Outcome of an exact conversion or comparison. A refusal carries a typed diagnostic; a value is never fabricated.</summary>
public sealed record ExactOutcome<T>(T? Value, SubstrateDiagnostic Diagnostic) where T : class
{
    public bool Succeeded => Value is not null && !Diagnostic.IsRefusal;
}

public enum AlgebraicOrder { Less, Equal, Greater, Undecided }

public sealed record AlgebraicComparison(AlgebraicOrder Order, int RefinementSteps, SubstrateDiagnostic Diagnostic);

/// <summary>Moves values between the rational and algebraic exact domains without ever inventing exactness.</summary>
public static class ExactDomainBridge
{
    private const string Variable = "x";

    /// <summary>Lifts a rational r = p/q to the algebraic number defined by q·x − p, so exact domains can be compared uniformly.</summary>
    public static AlgebraicNumber ToAlgebraic(Rational value)
    {
        var polynomial = SparsePolynomial.FromTerm(new PolynomialMonomial(new Dictionary<string, int> { [Variable] = 1 }), new Rational(value.Denominator, 1))
            .Add(SparsePolynomial.FromTerm(new PolynomialMonomial(), -new Rational(value.Numerator, 1)));
        return AlgebraicNumber.FromIsolatingInterval(polynomial, Variable, value - Rational.One, value + Rational.One);
    }

    /// <summary>Collapses an algebraic number to a rational only when its defining polynomial is linear; otherwise null.</summary>
    public static Rational? TryToRational(AlgebraicNumber number)
    {
        if (number.DefiningPolynomial.DegreeIn(number.Variable) != 1) return null;
        var coefficients = number.DefiningPolynomial.CoefficientList(number.Variable);
        return -coefficients[1] / coefficients[0];
    }

    /// <summary>Approximate values cannot be lifted to an exact domain; the refusal says so instead of rounding to a rational.</summary>
    public static ExactOutcome<AlgebraicNumber> LiftApproximate(NumericValue value)
        => new(null, new(SubstrateRefusalKind.OutsideDomain, value.ToString(), "An approximate value cannot be lifted to an exact domain."));
}

/// <summary>Orders algebraic numbers by refining isolating intervals, rather than throwing when intervals overlap.</summary>
public static class AlgebraicRefinementService
{
    public const int DefaultStepBudget = 256;

    public static AlgebraicComparison Compare(AlgebraicNumber left, AlgebraicNumber right, int stepBudget = DefaultStepBudget)
    {
        if (stepBudget < 0) throw new ArgumentOutOfRangeException(nameof(stepBudget));
        var samePolynomial = SamePolynomial(left.DefiningPolynomial, right.DefiningPolynomial) && left.Variable == right.Variable;
        for (var step = 0; ; step++)
        {
            if (left.UpperBound < right.LowerBound) return new(AlgebraicOrder.Less, step, SubstrateDiagnostic.None);
            if (left.LowerBound > right.UpperBound) return new(AlgebraicOrder.Greater, step, SubstrateDiagnostic.None);
            if (samePolynomial && ProvesSameRoot(left, right)) return new(AlgebraicOrder.Equal, step, SubstrateDiagnostic.None);
            if (step >= stepBudget)
                return new(AlgebraicOrder.Undecided, step, new(SubstrateRefusalKind.PrecisionExhausted, "algebraic-comparison", $"The intervals still overlap after {stepBudget} refinement steps."));
            left = left.Refined();
            right = right.Refined();
        }
    }

    private static bool SamePolynomial(SparsePolynomial a, SparsePolynomial b)
        => a.Terms.Count == b.Terms.Count && a.Terms.All(term => b.Terms.TryGetValue(term.Key, out var other) && other == term.Value);

    // Both intervals hold exactly one sign-changing root of the same polynomial. If the polynomial changes sign across their
    // overlap, that overlap holds a root, and it can only be the root of each interval.
    private static bool ProvesSameRoot(AlgebraicNumber left, AlgebraicNumber right)
    {
        var lower = left.LowerBound >= right.LowerBound ? left.LowerBound : right.LowerBound;
        var upper = left.UpperBound <= right.UpperBound ? left.UpperBound : right.UpperBound;
        if (lower >= upper) return false;
        var lowerValue = left.EvaluateAt(lower);
        var upperValue = left.EvaluateAt(upper);
        return lowerValue != Rational.Zero && upperValue != Rational.Zero && lowerValue.Numerator.Sign != upperValue.Numerator.Sign;
    }
}

/// <summary>Converts radicals to exact values: rational when the radicand is a perfect power, otherwise an algebraic number.</summary>
public static class RadicalConversionPolicy
{
    private const string Variable = "x";

    /// <summary>The real n-th root of a rational. Even roots of negatives are outside the real domain and are refused.</summary>
    public static ExactOutcome<ExactRadical> RealRoot(Rational radicand, int index)
    {
        if (index < 2) return new(null, new(SubstrateRefusalKind.InvalidDescriptor, "index", "A root index must be at least 2."));
        var negative = radicand.Numerator.Sign < 0;
        if (negative && index % 2 == 0)
            return new(null, new(SubstrateRefusalKind.OutsideDomain, radicand.ToString(), "An even root of a negative number is not real."));
        var numerator = BigInteger.Abs(radicand.Numerator);
        var denominator = radicand.Denominator;
        if (numerator.IsZero) return new(new ExactRadical(Rational.Zero, null), SubstrateDiagnostic.None);

        // root(p/q) = root(p * q^(n-1)) / q, so only an integer root is needed.
        var scaled = numerator * BigInteger.Pow(denominator, index - 1);
        var floor = IntegerRoot(scaled, index);
        var sign = negative ? -1 : 1;
        if (BigInteger.Pow(floor, index) == scaled)
            return new(new ExactRadical(new Rational(sign * floor, denominator), null), SubstrateDiagnostic.None);

        // q·x^n − p (or + p for negative radicands) with the isolating interval [floor/q, (floor+1)/q], mirrored for negatives.
        var polynomial = SparsePolynomial.FromTerm(new PolynomialMonomial(new Dictionary<string, int> { [Variable] = index }), new Rational(denominator, 1))
            .Add(SparsePolynomial.FromTerm(new PolynomialMonomial(), new Rational(-sign * numerator, 1)));
        var lower = new Rational(floor, denominator);
        var upper = new Rational(floor + 1, denominator);
        var number = negative
            ? AlgebraicNumber.FromIsolatingInterval(polynomial, Variable, -upper, -lower)
            : AlgebraicNumber.FromIsolatingInterval(polynomial, Variable, lower, upper);
        return new(new ExactRadical(null, number), SubstrateDiagnostic.None);
    }

    private static BigInteger IntegerRoot(BigInteger value, int index)
    {
        BigInteger low = 0, high = BigInteger.One << (int)(value.GetBitLength() / index + 1);
        while (low < high)
        {
            var middle = (low + high + 1) / 2;
            if (BigInteger.Pow(middle, index) <= value) low = middle; else high = middle - 1;
        }
        return low;
    }
}

/// <summary>An exact radical result: exactly one of the rational or algebraic forms is set.</summary>
public sealed record ExactRadical(Rational? Rational, AlgebraicNumber? Algebraic);

public enum ExactConstantClass { Rational, Algebraic, Transcendental, Unclassified }

public sealed record ExactConstantDescriptor(string Name, ExactConstantClass Class);

/// <summary>Classifies named constants so exact domains never treat a transcendental constant as algebraic.</summary>
public sealed class ExactConstantInterop
{
    private readonly Dictionary<string, ExactConstantDescriptor> constants = new(StringComparer.Ordinal);

    public static ExactConstantInterop CreateStandard()
    {
        var interop = new ExactConstantInterop();
        interop.Register(new("pi", ExactConstantClass.Transcendental));
        interop.Register(new("e", ExactConstantClass.Transcendental));
        return interop;
    }

    public SubstrateDiagnostic Register(ExactConstantDescriptor descriptor)
    {
        if (string.IsNullOrWhiteSpace(descriptor.Name))
            return new(SubstrateRefusalKind.InvalidDescriptor, descriptor.Name ?? "", "A constant needs a name.");
        return constants.TryAdd(descriptor.Name, descriptor)
            ? SubstrateDiagnostic.None
            : new(SubstrateRefusalKind.DuplicateIdentifier, descriptor.Name, "A constant can be registered once.");
    }

    public ExactConstantClass Classify(NamedConstantExpression constant)
        => constants.TryGetValue(constant.Name, out var descriptor) ? descriptor.Class : ExactConstantClass.Unclassified;

    /// <summary>Whether a constant may enter an algebraic-number computation. Transcendental and unclassified constants are refused.</summary>
    public SubstrateDiagnostic AdmitToAlgebraic(NamedConstantExpression constant) => Classify(constant) switch
    {
        ExactConstantClass.Rational or ExactConstantClass.Algebraic => SubstrateDiagnostic.None,
        ExactConstantClass.Transcendental => new(SubstrateRefusalKind.OutsideDomain, constant.Name, "A transcendental constant is not an algebraic number."),
        _ => new(SubstrateRefusalKind.UnknownIdentifier, constant.Name, "The constant has no registered classification.")
    };
}
