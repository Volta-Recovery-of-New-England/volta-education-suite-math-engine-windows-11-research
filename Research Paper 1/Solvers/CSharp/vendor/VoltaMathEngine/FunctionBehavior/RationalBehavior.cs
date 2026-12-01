using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.FunctionBehavior;

/// <summary>A real root with its multiplicity.</summary>
internal sealed record RootEntry(ExactPoint Point, int Multiplicity);

/// <summary>
/// The exact analysis of a rational function f = N/D with rational coefficients in one variable. The fraction is reduced by gcd(N, D); the real
/// roots of the reduced denominator are poles, and every other real zero of a divisor written in the input is a hole (so (x − 1)/(x − 1) is 1 with
/// a hole at 1). The derivative is f' = P/D² with P = N'D − ND' for the reduced pair, so f' has the sign of P away from the poles. All roots come
/// from <see cref="PolynomialRealRoots"/> (square-free decomposition, rational roots and Sturm isolation), so every list is complete and every
/// point exact, and each sign is read at a rational test point.
/// </summary>
internal sealed class RationalBehavior
{
    private RationalBehavior(string variable, SparsePolynomial numerator, SparsePolynomial denominator, ImmutableArray<RootEntry> poles, ImmutableArray<RootEntry> holes)
    {
        Variable = variable;
        Numerator = numerator;
        Denominator = denominator;
        Poles = poles;
        Holes = holes;
        DerivativeNumerator = numerator.Derivative(variable).Multiply(denominator).Subtract(numerator.Multiply(denominator.Derivative(variable)));
    }

    internal string Variable { get; }
    /// <summary>The reduced numerator, with the reduced denominator having leading coefficient 1.</summary>
    internal SparsePolynomial Numerator { get; }
    internal SparsePolynomial Denominator { get; }
    internal ImmutableArray<RootEntry> Poles { get; }
    internal ImmutableArray<RootEntry> Holes { get; }
    /// <summary>P = N'D − ND', the numerator of f' over D².</summary>
    internal SparsePolynomial DerivativeNumerator { get; }

    internal bool IsPolynomial => Denominator.DegreeIn(Variable) <= 0;

    /// <summary>The analysis of an expression that is a rational function of the variable alone, or null when it is not one.</summary>
    internal static RationalBehavior? TryCreate(ExpressionNode expression, string variable)
    {
        if (!SolverSupport.TryRationalFunction(expression, out var numerator, out var denominator)) return null;
        if (!OnlyIn(numerator, variable) || !OnlyIn(denominator, variable) || denominator.IsZero) return null;
        var divisors = new List<SparsePolynomial>();
        if (!Divisors(expression, divisors)) return null;
        var g = numerator.Gcd(denominator, variable);
        var n = numerator.DivideBy(g, variable).Quotient;
        var d = denominator.DivideBy(g, variable).Quotient;
        var lead = d.CoefficientList(variable)[0];
        n = n.Scale(Rational.One / lead);
        d = d.Scale(Rational.One / lead);
        var poles = Roots(d, variable);
        var holes = new List<RootEntry>();
        foreach (var divisor in divisors.Append(denominator))
            foreach (var root in Roots(divisor, variable))
                if (!poles.Any(p => p.Point.Same(root.Point)) && !holes.Any(h => h.Point.Same(root.Point))) holes.Add(root with { Multiplicity = 1 });
        holes.Sort((a, b) => a.Point.CompareTo(b.Point));
        return new RationalBehavior(variable, n, d, poles, [.. holes]);
    }

    internal static bool OnlyIn(SparsePolynomial polynomial, string variable)
        => polynomial.Terms.Keys.All(m => m.Exponents.Keys.All(name => string.Equals(name, variable, StringComparison.OrdinalIgnoreCase)));

    /// <summary>The numerators of every divisor written in the expression (the right side of a quotient, the base of a negative power), whose zeros are outside the domain.</summary>
    private static bool Divisors(ExpressionNode node, List<SparsePolynomial> divisors)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "/" } quotient:
                if (!SolverSupport.TryRationalFunction(quotient.Right, out var n, out _)) return false;
                divisors.Add(n);
                return Divisors(quotient.Left, divisors) && Divisors(quotient.Right, divisors);
            case BinaryExpression { Operator: "^", Right: var exponent } power when Ex.TryRational(exponent, out var e) && e < Rational.Zero:
                if (!SolverSupport.TryRationalFunction(power.Left, out var b, out _)) return false;
                divisors.Add(b);
                return Divisors(power.Left, divisors);
            case BinaryExpression binary:
                return Divisors(binary.Left, divisors) && Divisors(binary.Right, divisors);
            case UnaryExpression unary:
                return Divisors(unary.Operand, divisors);
            default:
                return true;
        }
    }

    /// <summary>The distinct real roots with multiplicities; the root finder is complete for rational coefficients, and an incomplete answer is refused.</summary>
    internal static ImmutableArray<RootEntry> Roots(SparsePolynomial polynomial, string variable)
    {
        if (polynomial.IsZero || polynomial.DegreeIn(variable) < 1) return [];
        var analysis = PolynomialRealRoots.Analyze(polynomial, variable, CasResourceProfile.Standard);
        if (!analysis.Complete)
            throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.ResourceLimited, "The real roots of " + ExactPoint.Display(polynomial.ToExpression()) + " could not all be isolated: " + analysis.IncompleteReason);
        return [.. analysis.Roots.Select(r => new RootEntry(ExactPoint.Of(r), r.Multiplicity))];
    }

    /// <summary>True when the point is outside the domain (a pole or a hole).</summary>
    internal bool Excluded(ExactPoint point) => Poles.Any(p => p.Point.Same(point)) || Holes.Any(h => h.Point.Same(point));

    /// <summary>f at a point of its domain, exactly.</summary>
    internal ExactPoint ValueAt(ExactPoint point) => ExactPoint.ValueOf(Numerator, Denominator, Variable, point);

    internal Rational ValueAt(Rational point) => PolynomialRealRoots.Evaluate(Numerator, Variable, point) / PolynomialRealRoots.Evaluate(Denominator, Variable, point);

    /// <summary>The sign of f at a rational point that is not a pole.</summary>
    internal int SignAt(Rational point) => ExactPoint.Sign(PolynomialRealRoots.Evaluate(Numerator, Variable, point)) * ExactPoint.Sign(PolynomialRealRoots.Evaluate(Denominator, Variable, point));

    /// <summary>The sign of f' at a rational point that is not a pole.</summary>
    internal int DerivativeSignAt(Rational point) => ExactPoint.Sign(PolynomialRealRoots.Evaluate(DerivativeNumerator, Variable, point));

    /// <summary>The limit of f at +∞ (sign 1) or −∞ (sign −1): a finite exact value, or null with the sign of the infinity in <paramref name="infinity"/>.</summary>
    internal ExactPoint? LimitAtInfinity(int sign, out int infinity)
    {
        infinity = 0;
        var dn = Numerator.IsZero ? -1 : Numerator.DegreeIn(Variable);
        var dd = Denominator.DegreeIn(Variable);
        if (dn < dd) return ExactPoint.Of(Rational.Zero);
        var ratio = Numerator.CoefficientList(Variable)[0] / Denominator.CoefficientList(Variable)[0];
        if (dn == dd) return ExactPoint.Of(ratio);
        infinity = ExactPoint.Sign(ratio) * ((dn - dd) % 2 == 0 ? 1 : sign);
        return null;
    }

    /// <summary>The sign of the infinity f tends to at a pole from the left (side −1) or right (side 1).</summary>
    internal int PoleSide(ExactPoint pole, int side)
    {
        var multiplicity = Poles.First(p => p.Point.Same(pole)).Multiplicity;
        // Just right of the pole f has the sign it has at a rational point between the pole and the next break; the side across flips by the multiplicity.
        var near = NearRight(pole);
        var right = SignAt(near);
        return side > 0 ? right : multiplicity % 2 == 0 ? right : -right;
    }

    /// <summary>A rational right of the point with no root of N or D in between.</summary>
    private Rational NearRight(ExactPoint point)
    {
        var all = Roots(Numerator.Multiply(Denominator), Variable).Select(r => r.Point).Where(p => p.CompareTo(point) > 0).ToList();
        if (all.Count == 0) return point.Above();
        var next = all.Min()!;
        return ExactPoint.Between(point, next);
    }

    /// <summary>
    /// The partition of the domain for monotonicity: the zeros of f', the poles and holes, the ends of the interval. On each open piece f' has one
    /// sign, read exactly at a rational test point; f' ≡ 0 gives constant pieces.
    /// </summary>
    internal Partition Partition(Span domain)
    {
        var breaks = new List<Break>();
        Break At(ExactPoint p)
        {
            var found = breaks.FirstOrDefault(b => b.At.Same(p));
            if (found is null) { found = new Break(p); breaks.Add(found); }
            return found;
        }
        foreach (var pole in Poles.Where(p => domain.Contains(p.Point))) At(pole.Point).Kinds.Add(BreakKind.Pole);
        foreach (var hole in Holes.Where(h => domain.Contains(h.Point))) At(hole.Point).Kinds.Add(BreakKind.Hole);
        foreach (var root in Roots(DerivativeNumerator, Variable).Where(r => domain.Contains(r.Point) && !Excluded(r.Point)))
        {
            var b = At(root.Point);
            b.Kinds.Add(BreakKind.Stationary);
            b.Multiplicity = root.Multiplicity;
        }
        if (domain.Lower is { } lo) At(lo).Kinds.Add(BreakKind.Endpoint);
        if (domain.Upper is { } hi) At(hi).Kinds.Add(BreakKind.Endpoint);
        breaks.Sort((a, b) => a.At.CompareTo(b.At));
        foreach (var b in breaks)
        {
            var inDomain = domain.Contains(b.At) && !Excluded(b.At);
            b.Defined = inDomain;
            if (inDomain)
            {
                b.Value = ValueAt(b.At);
                b.JumpLeft = 0;
                b.JumpRight = 0;
            }
        }
        var pieces = new List<Piece>();
        var cuts = breaks.Select(b => b.At).Where(p => domain.Inside(p)).ToList();
        var ends = new List<ExactPoint?> { domain.Lower };
        ends.AddRange(cuts);
        ends.Add(domain.Upper);
        for (var i = 0; i + 1 < ends.Count; i++)
        {
            var (a, c) = (ends[i], ends[i + 1]);
            var test = a is null && c is null ? Rational.Zero : a is null ? c!.Below() : c is null ? a.Above() : ExactPoint.Between(a, c);
            pieces.Add(new Piece(a, c, test, DerivativeSignAt(test)));
        }
        return new Partition { Domain = domain, Breaks = breaks, Pieces = pieces, Status = FunctionBehaviorCodes.Exact };
    }

    /// <summary>
    /// The sign chart of f itself: its real zeros with multiplicities, poles and holes, and the sign on each open piece between them. The sign changes
    /// across a zero or pole of odd multiplicity and keeps across one of even multiplicity.
    /// </summary>
    internal (List<(ExactPoint Point, string Kind, int Multiplicity)> Points, List<Piece> Pieces) SignChart(Span domain)
    {
        var points = new List<(ExactPoint Point, string Kind, int Multiplicity)>();
        foreach (var z in Roots(Numerator, Variable).Where(r => domain.Contains(r.Point) && !Excluded(r.Point))) points.Add((z.Point, "zero", z.Multiplicity));
        foreach (var p in Poles.Where(p => domain.Contains(p.Point))) points.Add((p.Point, "pole", p.Multiplicity));
        foreach (var h in Holes.Where(h => domain.Contains(h.Point))) points.Add((h.Point, "hole", 1));
        points.Sort((a, b) => a.Point.CompareTo(b.Point));
        var ends = new List<ExactPoint?> { domain.Lower };
        ends.AddRange(points.Select(p => p.Point).Where(domain.Inside));
        ends.Add(domain.Upper);
        var pieces = new List<Piece>();
        for (var i = 0; i + 1 < ends.Count; i++)
        {
            var (a, c) = (ends[i], ends[i + 1]);
            var test = a is null && c is null ? Rational.Zero : a is null ? c!.Below() : c is null ? a.Above() : ExactPoint.Between(a, c);
            pieces.Add(new Piece(a, c, test, SignAt(test)));
        }
        return (points, pieces);
    }

    /// <summary>
    /// Classifies a stationary point c of multiplicity m as a zero of P. Since P and its first m − 1 derivatives vanish at c and D(c) ≠ 0, the first
    /// nonzero derivative of f at c is f^(m+1)(c) = P^(m)(c)/D(c)². An even order gives an extremum of the sign of that derivative, an odd order none.
    /// The derivative is given exactly when c is rational.
    /// </summary>
    internal (int Order, int Sign, Rational? Value) HigherOrderTest(ExactPoint c, int multiplicity)
    {
        var p = DerivativeNumerator;
        for (var k = 0; k < multiplicity; k++) p = p.Derivative(Variable);
        var sign = c.SignOf(p, Variable);
        if (sign == 0) throw new InvalidOperationException("The derivative test met a zero where the multiplicity says there is none.");
        Rational? value = c.Rational is { } r
            ? PolynomialRealRoots.Evaluate(p, Variable, r) / (PolynomialRealRoots.Evaluate(Denominator, Variable, r) * PolynomialRealRoots.Evaluate(Denominator, Variable, r))
            : null;
        return (multiplicity + 1, sign, value);
    }
}
