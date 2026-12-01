using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Substrate;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.FunctionBehavior;

/// <summary>
/// A real algebraic number held exactly: a rational, or a root of a rational polynomial with an isolating interval. Two points are ordered and
/// compared for equality exactly (<see cref="AlgebraicNumber.CompareTo"/>), and the sign of a polynomial at a point is decided exactly: it is zero
/// precisely when the point is a root of the greatest common divisor of the polynomial and the defining polynomial, and otherwise the isolating
/// interval is halved until an interval enclosure of the polynomial excludes zero, which must happen because the value is not zero.
/// </summary>
internal sealed class ExactPoint : IComparable<ExactPoint>
{
    /// <summary>The variable every defining polynomial is written in, so that two points can be compared and combined.</summary>
    internal const string Variable = "x";

    /// <summary>How many halvings a sign decision or value identification may make before it gives up.</summary>
    private const int MaximumRefinements = 400;

    private AlgebraicNumber? _algebraic;

    private ExactPoint(Rational? rational, AlgebraicNumber? algebraic)
    {
        Rational = rational;
        _algebraic = algebraic;
    }

    internal Rational? Rational { get; }

    internal bool IsRational => Rational is not null;

    /// <summary>The algebraic form; a rational r is the root of x − r isolated by (r − 1, r + 1).</summary>
    internal AlgebraicNumber Algebraic => _algebraic ??= AlgebraicNumber.FromIsolatingInterval(Linear(Rational!.Value), Variable, Rational!.Value - Numerics.Rational.One, Rational!.Value + Numerics.Rational.One);

    internal static ExactPoint Of(Rational value) => new(value, null);

    internal static ExactPoint Of(long value) => new(new Rational(value, 1), null);

    /// <summary>A root from <see cref="PolynomialRealRoots"/>, rewritten in the shared variable.</summary>
    internal static ExactPoint Of(RealRoot root)
    {
        if (root.Rational is { } value) return Of(value);
        var a = root.Algebraic!;
        var polynomial = Rename(a.DefiningPolynomial, a.Variable);
        return new(null, AlgebraicNumber.FromIsolatingInterval(polynomial, Variable, a.LowerBound, a.UpperBound));
    }

    /// <summary>The root of the polynomial in the open interval (lower, upper), which must hold exactly one root and a sign change.</summary>
    internal static ExactPoint Root(SparsePolynomial polynomial, string variable, Rational lower, Rational upper)
        => new(null, AlgebraicNumber.FromIsolatingInterval(Rename(polynomial, variable), Variable, lower, upper));

    /// <summary>The current enclosing interval, a single point for a rational.</summary>
    internal (Rational Lower, Rational Upper) Bounds => Rational is { } r ? (r, r) : (_algebraic!.LowerBound, _algebraic.UpperBound);

    internal CertifiedEnclosure Enclosure => new(Bounds.Lower, Bounds.Upper);

    /// <summary>Halves the isolating interval (no change for a rational).</summary>
    internal void Refine()
    {
        if (Rational is null) _algebraic = _algebraic!.Refined();
    }

    internal double Approximate() => Rational is { } r ? r.ToDouble() : _algebraic!.Approximate();

    public int CompareTo(ExactPoint? other)
    {
        ArgumentNullException.ThrowIfNull(other);
        if (Rational is { } a && other.Rational is { } b) return a.CompareTo(b);
        if (Rational is { } r) return -other.CompareToRational(r);
        if (other.Rational is { } s) return CompareToRational(s);
        return Algebraic.CompareTo(other.Algebraic);
    }

    private int CompareToRational(Rational value)
    {
        var p = _algebraic!.DefiningPolynomial;
        if (PolynomialRealRoots.Evaluate(p, Variable, value) == Numerics.Rational.Zero && _algebraic.LowerBound < value && value < _algebraic.UpperBound) return 0;
        for (var i = 0; i < MaximumRefinements * 4; i++)
        {
            if (_algebraic.UpperBound < value) return -1;
            if (_algebraic.LowerBound > value) return 1;
            if (_algebraic.UpperBound == value) return -1;
            if (_algebraic.LowerBound == value) return 1;
            _algebraic = _algebraic.Refined();
        }
        throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.ResourceLimited, "Two algebraic numbers could not be separated within the refinement limit.");
    }

    public bool Same(ExactPoint other) => CompareTo(other) == 0;

    /// <summary>A rational strictly between two points, which must satisfy a &lt; b.</summary>
    internal static Rational Between(ExactPoint a, ExactPoint b)
    {
        if (a.Rational is { } x && b.Rational is { } y) return (x + y) / new Rational(2, 1);
        for (var i = 0; i < MaximumRefinements * 4; i++)
        {
            var upper = a.Bounds.Upper;
            var lower = b.Bounds.Lower;
            if (upper < lower) return Simplest(upper, lower);
            a.Refine();
            b.Refine();
        }
        throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.ResourceLimited, "Two break points could not be separated within the refinement limit.");
    }

    /// <summary>A rational left of the point (point &gt; result).</summary>
    internal Rational Below()
    {
        var lower = Bounds.Lower;
        return Rational is null ? lower : lower - Numerics.Rational.One;
    }

    /// <summary>A rational right of the point.</summary>
    internal Rational Above()
    {
        var upper = Bounds.Upper;
        return Rational is null ? upper : upper + Numerics.Rational.One;
    }

    /// <summary>The integer nearest the middle of an open interval when one lies inside it, otherwise the midpoint; a short test point reads better.</summary>
    internal static Rational Simplest(Rational lower, Rational upper)
    {
        var floor = Floor(upper);
        var candidate = floor == upper ? floor - Numerics.Rational.One : floor;
        if (candidate > lower)
        {
            // Prefer the integer of least magnitude in the interval.
            if (lower < Numerics.Rational.Zero && upper > Numerics.Rational.Zero) return Numerics.Rational.Zero;
            if (lower >= Numerics.Rational.Zero) { var c = Floor(lower) + Numerics.Rational.One; return c; }
            return candidate;
        }
        return (lower + upper) / new Rational(2, 1);
    }

    private static Rational Floor(Rational value)
    {
        var q = BigInteger.DivRem(value.Numerator, value.Denominator, out var remainder);
        if (remainder.Sign < 0) q -= 1;
        return new Rational(q, 1);
    }

    /// <summary>The exact sign of a polynomial in <paramref name="variable"/> at the point.</summary>
    internal int SignOf(SparsePolynomial polynomial, string variable)
    {
        if (polynomial.IsZero) return 0;
        var q = Rename(polynomial, variable);
        if (Rational is { } r) return Sign(PolynomialRealRoots.Evaluate(q, Variable, r));
        var a = _algebraic!;
        var g = a.DefiningPolynomial.Gcd(q, Variable);
        if (g.DegreeIn(Variable) >= 1)
        {
            // The roots of g in the interval are roots of the defining polynomial there, of which there is exactly one; the square-free part of g
            // has only simple roots, so it changes sign across the interval exactly when the point is one of them.
            var squareFree = g.DivideBy(g.Gcd(g.Derivative(Variable), Variable), Variable).Quotient;
            if (squareFree.DegreeIn(Variable) >= 1
                && Sign(PolynomialRealRoots.Evaluate(squareFree, Variable, a.LowerBound)) * Sign(PolynomialRealRoots.Evaluate(squareFree, Variable, a.UpperBound)) < 0)
                return 0;
        }
        var coefficients = q.CoefficientList(Variable);
        for (var i = 0; i < MaximumRefinements; i++)
        {
            var e = Horner(coefficients, Enclosure);
            if (e.Lower > Numerics.Rational.Zero) return 1;
            if (e.Upper < Numerics.Rational.Zero) return -1;
            Refine();
        }
        throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.ResourceLimited, "The sign of a polynomial at an algebraic point was not decided within the refinement limit.");
    }

    /// <summary>An interval enclosure of a polynomial (coefficients highest degree first) over an interval.</summary>
    internal static CertifiedEnclosure Horner(IReadOnlyList<Rational> descending, CertifiedEnclosure at)
    {
        var acc = CertifiedEnclosure.Exact(descending.Count == 0 ? Numerics.Rational.Zero : descending[0]);
        for (var i = 1; i < descending.Count; i++) acc = acc.Multiply(at).Add(CertifiedEnclosure.Exact(descending[i]));
        return acc;
    }

    /// <summary>
    /// The value N/D at the point, exactly, where D is not zero there. At a rational point it is a quotient of rationals. At an algebraic point α
    /// with defining polynomial m, the value y is a root of the resultant Res_x(m(x), y·D(x) − N(x)); the roots of that resultant are isolated and the
    /// one that an interval enclosure of N/D on a refined interval around α picks out is returned.
    /// </summary>
    internal static ExactPoint ValueOf(SparsePolynomial numerator, SparsePolynomial denominator, string variable, ExactPoint at)
    {
        var n = Rename(numerator, variable);
        var d = Rename(denominator, variable);
        if (at.Rational is { } r) return Of(PolynomialRealRoots.Evaluate(n, Variable, r) / PolynomialRealRoots.Evaluate(d, Variable, r));
        var m = at._algebraic!.DefiningPolynomial;
        var nc = n.CoefficientList(Variable).Reverse().ToList();
        var dc = d.CoefficientList(Variable).Reverse().ToList();
        var length = Math.Max(nc.Count, dc.Count);
        var shifted = new BiPoly(Enumerable.Range(0, length).Select(k => new RPoly([k < nc.Count ? -nc[k] : Numerics.Rational.Zero, k < dc.Count ? dc[k] : Numerics.Rational.Zero])));
        var modulus = new BiPoly(m.CoefficientList(Variable).Reverse().Select(RPoly.Const));
        var resultant = Resultant(modulus, shifted);
        if (resultant.IsZero) throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.ResourceLimited, "The value at an algebraic point has a vanishing resultant.");
        var asPolynomial = PolynomialRealRoots.FromCoefficients([.. resultant.Coefficients.Reverse()], Variable);
        var analysis = PolynomialRealRoots.Analyze(asPolynomial, Variable, CasResourceProfile.Standard);
        if (!analysis.Complete) throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.ResourceLimited, "The roots of a resultant could not all be isolated.");
        var candidates = analysis.Roots.Select(Of).ToList();
        var ndesc = n.CoefficientList(Variable);
        var ddesc = d.CoefficientList(Variable);
        for (var i = 0; i < MaximumRefinements; i++)
        {
            var box = at.Enclosure;
            var top = Horner(ndesc, box);
            var bottom = Horner(ddesc, box);
            if (top.Divide(bottom) is { } value)
            {
                candidates = [.. candidates.Where(c => !(c.Bounds.Upper < value.Lower || c.Bounds.Lower > value.Upper))];
                if (candidates.Count == 1) return candidates[0];
                if (candidates.Count == 0) throw new InvalidOperationException("No root of the resultant matches the value enclosure.");
            }
            at.Refine();
            foreach (var c in candidates) c.Refine();
        }
        throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.ResourceLimited, "The value at an algebraic point was not identified within the refinement limit.");
    }

    internal static RPoly Resultant(BiPoly a, BiPoly b)
    {
        if (a.Degree < b.Degree) (a, b) = (b, a);
        if (a.Degree == b.Degree) b = BiPoly.PseudoRemainder(b, a);
        if (b.IsZero) return RPoly.Zero;
        if (b.Degree == 0) return b[0].Pow(Math.Max(1, a.Degree));
        return Subresultants.Chain(a, b).Resultant;
    }

    /// <summary>The point as an expression: a rational, k·√m for a root of a quadratic, otherwise polyroot(p, x, lower, upper).</summary>
    internal ExpressionNode ToExpression()
    {
        if (Rational is { } r) return RationalExpression.From(r);
        var a = _algebraic!;
        return new RealRoot(null, a, 1).ToRadicalExpression();
    }

    public override string ToString() => Rational is { } r ? PolynomialRealRoots.Describe(r) : ToExpression().CanonicalForm;

    /// <summary>A short text form: the rational, or the radical or polyroot written as calculator input.</summary>
    internal string Text => Rational is { } r ? PolynomialRealRoots.Describe(r) : Display(ToExpression());

    internal static string Display(ExpressionNode node) => Ui.ReadableMathFormatter.Format(node);

    internal static SparsePolynomial Rename(SparsePolynomial polynomial, string variable)
    {
        if (string.Equals(variable, Variable, StringComparison.OrdinalIgnoreCase)) return polynomial;
        var target = SparsePolynomial.FromTerm(new PolynomialMonomial(new Dictionary<string, int> { [Variable] = 1 }), Numerics.Rational.One);
        return polynomial.Compose(variable, target);
    }

    private static SparsePolynomial Linear(Rational root)
    {
        var x = SparsePolynomial.FromTerm(new PolynomialMonomial(new Dictionary<string, int> { [Variable] = 1 }), Numerics.Rational.One);
        return x.Subtract(SparsePolynomial.FromTerm(new PolynomialMonomial(), root));
    }

    internal static int Sign(Rational value) => value.Numerator.Sign;
}
