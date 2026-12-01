using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Substrate;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.FunctionBehavior;

/// <summary>
/// A value of the extended real line: an exact algebraic number, an infinity (sign ±1), or an expression with a certified enclosure. Unknown values
/// (a limit the providers could not find) have <see cref="Known"/> false.
/// </summary>
internal sealed record Extended(ExactPoint? Exact, int Infinity, ExpressionNode? Expression, CertifiedEnclosure? Enclosure, bool Known)
{
    internal static Extended Of(ExactPoint value) => new(value, 0, null, null, true);
    internal static Extended Infinite(int sign) => new(null, sign, null, null, true);
    internal static Extended Unknown { get; } = new(null, 0, null, null, false);

    internal bool IsFinite => Known && Infinity == 0;

    internal static Extended FromExpression(ExpressionNode node)
    {
        if (PointParser.TryParse(node, out var exact)) return Of(exact);
        var enclosure = BoxEnclosure.Of(node, new RationalBox(new Dictionary<string, CertifiedEnclosure>()));
        // A constant whose value cannot be enclosed (ln 0, an undefined form) is not a known real value.
        return new(null, 0, node, enclosure, enclosure is not null);
    }

    internal ExpressionNode ToExpression() => Exact is { } e ? e.ToExpression() : Infinity != 0 ? (Infinity > 0 ? Ex.Sym("infinity") : Ex.Neg(Ex.Sym("infinity"))) : Expression ?? Ex.Sym("undefined");

    internal string Text => Exact is { } e ? e.Text : Infinity > 0 ? "∞" : Infinity < 0 ? "-∞" : Expression is { } x ? ExactPoint.Display(x) : "unknown";

    /// <summary>The order of two values, or null when it cannot be decided (an unknown value, or enclosures that overlap for unequal expressions).</summary>
    internal static int? Compare(Extended a, Extended b)
    {
        if (!a.Known || !b.Known) return null;
        if (a.Infinity != 0 || b.Infinity != 0) return a.Infinity == b.Infinity ? (a.Infinity == 0 ? null : 0) : a.Infinity.CompareTo(b.Infinity) is var c && c != 0 ? c : null;
        if (a.Exact is { } x && b.Exact is { } y) return x.CompareTo(y);
        if (a.Expression is { } p && b.Expression is { } q && p.CanonicalForm == q.CanonicalForm) return 0;
        var ea = a.Exact?.Enclosure ?? a.Enclosure;
        var eb = b.Exact?.Enclosure ?? b.Enclosure;
        for (var i = 0; i < 60 && ea is not null && eb is not null; i++)
        {
            if (ea.Upper < eb.Lower) return -1;
            if (eb.Upper < ea.Lower) return 1;
            if (a.Exact is null && b.Exact is null) break;
            a.Exact?.Refine();
            b.Exact?.Refine();
            ea = a.Exact?.Enclosure ?? a.Enclosure;
            eb = b.Exact?.Enclosure ?? b.Enclosure;
        }
        return null;
    }
}

/// <summary>A function to analyse, with the exact or certified operations the analyses need.</summary>
internal abstract class BehaviorSource
{
    /// <summary>The partition of the domain for monotonicity.</summary>
    internal abstract Partition Partition(Span span);

    /// <summary>The one-sided limit at a point (side −1 from the left, 1 from the right), or at −∞ (null point, side −1) or +∞ (null point, side 1).</summary>
    internal abstract Extended Limit(ExactPoint? at, int side);

    /// <summary>The value at a point of the domain, or null when the function is not defined there.</summary>
    internal abstract Extended? Value(ExactPoint at);

    /// <summary>The one-sided derivative at a point of the domain: the limit of the difference quotient from that side.</summary>
    internal abstract Extended Slope(ExactPoint at, int side);

    /// <summary>The first nonzero derivative at a stationary point: its order, sign and exact value when known, or null when no test applies.</summary>
    internal virtual (int Order, int Sign, Rational? Value)? HigherOrderTest(Break stationary) => null;

    /// <summary>How the analysis was made, for the notes.</summary>
    internal abstract string Method { get; }
}

/// <summary>A rational function of the variable, analysed exactly.</summary>
internal sealed class RationalSource(RationalBehavior behavior) : BehaviorSource
{
    internal RationalBehavior Behavior { get; } = behavior;

    internal override string Method => Behavior.IsPolynomial ? "exact polynomial arithmetic with Sturm root isolation" : "exact rational-function arithmetic with Sturm root isolation";

    internal override Partition Partition(Span span) => Behavior.Partition(span);

    internal override Extended Limit(ExactPoint? at, int side)
    {
        if (at is null)
        {
            var value = Behavior.LimitAtInfinity(side, out var infinity);
            return value is null ? Extended.Infinite(infinity) : Extended.Of(value);
        }
        if (Behavior.Poles.Any(p => p.Point.Same(at))) return Extended.Infinite(Behavior.PoleSide(at, side));
        // The reduced fraction is continuous wherever its denominator is not zero, holes included.
        return Extended.Of(Behavior.ValueAt(at));
    }

    internal override Extended? Value(ExactPoint at) => Behavior.Excluded(at) ? null : Extended.Of(Behavior.ValueAt(at));

    internal override Extended Slope(ExactPoint at, int side)
    {
        var d = Behavior.Denominator;
        return Extended.Of(ExactPoint.ValueOf(Behavior.DerivativeNumerator, d.Multiply(d), Behavior.Variable, at));
    }

    internal override (int Order, int Sign, Rational? Value)? HigherOrderTest(Break stationary)
        => stationary.Kinds.Contains(BreakKind.Stationary) ? Behavior.HigherOrderTest(stationary.At, stationary.Multiplicity) : null;
}

/// <summary>
/// A rational function g of t = e^x. Since x ↦ e^x is a strictly increasing bijection of the real line onto (0, ∞), f = g(e^x) increases, decreases
/// or is constant exactly where g does, its values are those of g on (0, ∞), and its limits at −∞ and +∞ are those of g at 0+ and +∞. The
/// analysis is made exactly in t and each point t₀ is shown as x = ln t₀. At a stationary point the order of the first nonzero derivative and its
/// sign are the same in x as in t, because t = e^x has a nonzero derivative; the value differs and is not given.
/// </summary>
internal sealed class ExponentialSource(RationalBehavior inT) : BehaviorSource
{
    private readonly RationalSource _inner = new(inT);

    internal override string Method => "the substitution t = e^x, a strictly increasing bijection onto (0, ∞), then exact rational-function arithmetic in t";

    /// <summary>x = ln t; t = 0, the open end that stands for −∞, is shown as −∞.</summary>
    internal static ExpressionNode Show(ExactPoint t) => t.Rational is { } r && r == Rational.One ? Ex.Int(0)
        : t.Rational is { } z && z == Rational.Zero ? Ex.Neg(Ex.Sym("infinity")) : Ex.Fn("ln", t.ToExpression());

    /// <summary>The span in t for a span in x whose finite ends are 0 (t = 1); other finite ends are not algebraic in t.</summary>
    internal static Span? MapSpan(Span span)
    {
        ExactPoint? Map(ExactPoint? x, ExactPoint? infinite) => x is null ? infinite : x.Rational is { } r && r == Rational.Zero ? ExactPoint.Of(Rational.One) : null;
        if (span.Lower is not null && span.Lower.Rational != Rational.Zero || span.Upper is not null && span.Upper.Rational != Rational.Zero) return null;
        return new Span(Map(span.Lower, ExactPoint.Of(Rational.Zero)), span.Lower is not null && span.LowerClosed, Map(span.Upper, null), span.Upper is not null && span.UpperClosed);
    }

    internal override Partition Partition(Span span)
    {
        var t = MapSpan(span) ?? throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.Unsupported, "Only interval ends at 0 or ±∞ can be mapped through t = e^x exactly.");
        var inner = _inner.Partition(t);
        var partition = new Partition { Domain = t, Breaks = inner.Breaks, Pieces = inner.Pieces, Status = inner.Status, ShowPoint = Show };
        return partition;
    }

    internal override Extended Limit(ExactPoint? at, int side) => _inner.Limit(at, side);

    internal override Extended? Value(ExactPoint at) => _inner.Value(at);

    internal override Extended Slope(ExactPoint at, int side) => Extended.Unknown;

    internal override (int Order, int Sign, Rational? Value)? HigherOrderTest(Break stationary)
        => _inner.HigherOrderTest(stationary) is { } test ? (test.Order, test.Sign, null) : null;

    /// <summary>The function as a rational function of t = e^x, or null when x appears other than inside e^x or exp(x).</summary>
    internal static RationalBehavior? TryCreate(ExpressionNode expression, string variable)
    {
        const string t = "t";
        if (!expression.TraversePreOrder().Any(IsExp)) return null;
        var replaced = Replace(expression);
        if (Ex.Mentions(replaced, variable)) return null;
        return RationalBehavior.TryCreate(replaced, t);

        bool IsExp(ExpressionNode n) => n is FunctionExpression { Name: "exp", Arguments: [SymbolExpression s] } && s.Name == variable
            || n is BinaryExpression { Operator: "^", Left: NamedConstantExpression { Name: "e" }, Right: SymbolExpression r } && r.Name == variable;

        ExpressionNode Replace(ExpressionNode n) => n switch
        {
            _ when IsExp(n) => Ex.Sym(t),
            BinaryExpression b => new BinaryExpression(b.Operator, Replace(b.Left), Replace(b.Right)),
            UnaryExpression u => new UnaryExpression(u.Operator, Replace(u.Operand)),
            FunctionExpression f => new FunctionExpression(f.Name, [.. f.Arguments.Select(Replace)]),
            SymbolExpression { Name: t } => Ex.Sym("t′"),
            _ => n,
        };
    }
}

/// <summary>
/// A function of the variable built from elementary functions, analysed with the calculus providers: the derivative from
/// <see cref="HigherDerivatives"/>, candidate singular points from <see cref="SingularityAnalyzer"/>, zeros of the derivative from its root search,
/// one-sided limits from <see cref="CalculusLimits"/> and signs on pieces from <see cref="IntervalSign"/>, which proves a strict sign with
/// outward-rounded enclosures. A break point must be an algebraic number written exactly; a transcendental break point is refused. A sign that
/// cannot be proven is left undecided, with a floating-point sample in the notes labelled numerical.
/// </summary>
internal sealed class GeneralSource : BehaviorSource
{
    private readonly ExpressionNode _f;
    private readonly ExpressionNode _derivative;
    private readonly string _x;

    internal GeneralSource(ExpressionNode f, string variable)
    {
        _f = f;
        _x = variable;
        var first = new HigherDerivatives().Nth(f, variable, 1);
        if (!first.IsExact || first.Expression is null)
            throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.Unsupported, "The derivative of " + ExactPoint.Display(f) + " could not be found exactly.");
        _derivative = first.Expression;
        _reduced = ExponentialFactor(_derivative, variable);
    }

    /// <summary>
    /// When f' = e^(k·u)·Q(x) for a rational function Q (every term carries the same power of the one exponential e^u), the positive factor does not
    /// change the sign, so the zeros and signs of f' are those of Q and are found exactly. Null when f' is not of that form.
    /// </summary>
    private readonly RationalBehavior? _reduced;

    private static RationalBehavior? ExponentialFactor(ExpressionNode derivative, string variable)
    {
        const string s = "exponential_factor";
        ExpressionNode? argument = null;
        var consistent = true;
        ExpressionNode Replace(ExpressionNode n)
        {
            ExpressionNode? inner = n switch
            {
                FunctionExpression { Name: "exp", Arguments: [var a] } => a,
                BinaryExpression { Operator: "^", Left: NamedConstantExpression { Name: "e" } or SymbolExpression { Name: "e" } } power => power.Right,
                _ => null,
            };
            if (inner is not null)
            {
                if (argument is null) argument = inner;
                else if (!argument.Equals(inner) && argument.CanonicalForm != inner.CanonicalForm) consistent = false;
                return Ex.Sym(s);
            }
            return n switch
            {
                BinaryExpression b => new BinaryExpression(b.Operator, Replace(b.Left), Replace(b.Right)),
                UnaryExpression u => new UnaryExpression(u.Operator, Replace(u.Operand)),
                FunctionExpression f => Fail(f),
                _ => n,
            };
        }
        ExpressionNode Fail(ExpressionNode n) { consistent = false; return n; }
        var replaced = Replace(derivative);
        if (!consistent || argument is null) return null;
        if (!SolverSupport.TryRationalFunction(replaced, out var numerator, out var denominator)) return null;
        var homogeneousNumerator = Homogeneous(numerator, s);
        var homogeneousDenominator = Homogeneous(denominator, s);
        if (homogeneousNumerator is not { } nn || homogeneousDenominator is not { } dd) return null;
        var q = Ex.Div(nn.ToExpression(), dd.ToExpression());
        return RationalBehavior.TryCreate(q, variable);

        static SparsePolynomial? Homogeneous(SparsePolynomial polynomial, string s)
        {
            int? degree = null;
            var result = SparsePolynomial.Zero;
            foreach (var (monomial, coefficient) in polynomial.Terms)
            {
                var k = monomial.Exponents.TryGetValue(s, out var e) ? e : 0;
                if (degree is null) degree = k;
                else if (degree != k) return null;
                var rest = new Dictionary<string, int>(monomial.Exponents.Where(x => x.Key != s));
                result = result.Add(SparsePolynomial.FromTerm(new PolynomialMonomial(rest), coefficient));
            }
            return result;
        }
    }

    internal ExpressionNode Derivative => _derivative;

    internal override string Method => "the calculus derivative, singularity and limit providers, with signs proven by outward-rounded interval enclosures";

    private static ExpressionNode? EndExpression(ExactPoint? p) => p?.ToExpression();

    internal override Partition Partition(Span span)
    {
        var scope = new CalculusInterval(EndExpression(span.Lower), EndExpression(span.Upper), span.LowerClosed, span.UpperClosed);
        var notes = new List<string>();
        var breaks = new List<Break>();
        var status = FunctionBehaviorCodes.Certified;
        var rootsIncomplete = false;
        var rootNotes = new List<string>();
        Break At(ExactPoint p)
        {
            var found = breaks.FirstOrDefault(b => b.At.Same(p));
            if (found is null) { found = new Break(p); breaks.Add(found); }
            return found;
        }
        ExactPoint Point(ExpressionNode node)
            => PointParser.TryParse(node, out var p) ? p : throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.Unsupported, "The break point " + ExactPoint.Display(node) + " is not an algebraic number written exactly, so it cannot be ordered exactly.");

        var own = SingularityAnalyzer.Find(_f, _x, scope);
        if (!own.IsComplete) { status = FunctionBehaviorCodes.Conditional; notes.AddRange(own.Notes); notes.Add("condition: the singular points of the function may not all have been found."); }
        var undefinedAt = new List<ExactPoint>();
        foreach (var s in own.Points)
        {
            var p = Point(s.Point);
            if (!span.Contains(p)) continue;
            // A domain boundary (sqrt at 0, ln at 0) may or may not belong to the domain; its value decides.
            if (s.Origin == SingularityOrigin.DomainBoundary && Value(p) is not null) { At(p); continue; }
            undefinedAt.Add(p);
            At(p).Kinds.Add(s.Origin == SingularityOrigin.PiecewiseBoundary ? BreakKind.Joint : BreakKind.Undefined);
        }
        var slope = SingularityAnalyzer.Find(_derivative, _x, scope);
        if (!slope.IsComplete) { status = FunctionBehaviorCodes.Conditional; notes.AddRange(slope.Notes); notes.Add("condition: the points where the derivative is undefined may not all have been found."); }
        foreach (var s in slope.Points)
        {
            var p = Point(s.Point);
            if (!span.Contains(p) || undefinedAt.Any(u => u.Same(p))) continue;
            At(p).Kinds.Add(BreakKind.NonDifferentiable);
        }
        var slopeUndefined = slope.Points.Select(x => Point(x.Point)).ToList();
        if (_reduced is { } reduced)
        {
            // f' = (positive exponential)·Q: the stationary points are the zeros of Q, found exactly with their multiplicities.
            foreach (var zero in RationalBehavior.Roots(reduced.Numerator, reduced.Variable))
            {
                if (!span.Contains(zero.Point) || undefinedAt.Any(u => u.Same(zero.Point)) || reduced.Excluded(zero.Point)) continue;
                var b = At(zero.Point);
                b.Kinds.Add(BreakKind.Stationary);
                b.Multiplicity = zero.Multiplicity;
            }
            foreach (var pole in reduced.Poles.Concat(reduced.Holes))
                if (span.Contains(pole.Point) && !undefinedAt.Any(u => u.Same(pole.Point))) At(pole.Point).Kinds.Add(BreakKind.NonDifferentiable);
            notes.Add("The derivative is a positive exponential times a rational function Q, so its zeros and signs are those of Q, found exactly.");
        }
        else
        {
            var roots = SingularityAnalyzer.RootsOf(_derivative, _x, scope);
            if (!roots.Complete) { rootsIncomplete = true; rootNotes.AddRange(roots.Notes); }
            foreach (var r in roots.Roots)
            {
                var p = Point(r.Point);
                // A point where f' is undefined is not a zero of f', whatever a solver of f' = 0 reports there.
                if (!span.Contains(p) || undefinedAt.Any(u => u.Same(p)) || slopeUndefined.Any(u => u.Same(p))) continue;
                var b = At(p);
                b.Kinds.Add(BreakKind.Stationary);
                b.Multiplicity = 0;
            }
        }
        if (span.Lower is { } lo) At(lo).Kinds.Add(BreakKind.Endpoint);
        if (span.Upper is { } hi) At(hi).Kinds.Add(BreakKind.Endpoint);
        breaks.Sort((a, b) => a.At.CompareTo(b.At));

        foreach (var b in breaks)
        {
            var inside = span.Contains(b.At);
            var value = inside && !undefinedAt.Any(u => u.Same(b.At)) ? Value(b.At) : null;
            b.Defined = value is not null;
            if (value is not null)
            {
                b.Value = value.Exact;
                b.ValueExpression = value.Exact is null ? value.Expression : null;
                if (span.Lower is null || b.At.CompareTo(span.Lower) > 0) b.JumpLeft = Jump(value, Limit(b.At, -1));
                if (span.Upper is null || b.At.CompareTo(span.Upper) < 0) b.JumpRight = Jump(Limit(b.At, 1), value);
            }
            else if (span.Inside(b.At))
            {
                var (l, r) = (Limit(b.At, -1), Limit(b.At, 1));
                b.Kinds.Remove(BreakKind.Undefined);
                b.Kinds.Add(l.Infinity != 0 || r.Infinity != 0 ? BreakKind.Pole : l.IsFinite && r.IsFinite && Extended.Compare(l, r) == 0 ? BreakKind.Hole : BreakKind.Undefined);
            }
        }

        var ends = new List<ExactPoint?> { span.Lower };
        ends.AddRange(breaks.Select(b => b.At).Where(span.Inside));
        ends.Add(span.Upper);
        var pieces = new List<Piece>();
        for (var i = 0; i + 1 < ends.Count; i++)
        {
            var (a, c) = (ends[i], ends[i + 1]);
            var test = a is null && c is null ? Rational.Zero : a is null ? c!.Below() : c is null ? a.Above() : ExactPoint.Between(a, c);
            if (OutsideDomain(test, out var provenOutside))
            {
                if (!provenOutside)
                {
                    status = status == FunctionBehaviorCodes.Certified ? FunctionBehaviorCodes.Conditional : status;
                    notes.Add($"numerical: f is taken to be undefined on {Span.Describe(a, false, c, false)} because its floating-point value at {PolynomialSolveText(test)} is not a real number.");
                }
                pieces.Add(new Piece(a, c, test, null, Outside: true));
                continue;
            }
            var sign = _reduced is { } q ? q.SignAt(test) : PieceSign(a, c);
            if (sign is null)
            {
                status = status == FunctionBehaviorCodes.Certified ? FunctionBehaviorCodes.Conditional : status;
                var sample = Sample(test);
                notes.Add($"The sign of the derivative on {Span.Describe(a, false, c, false)} was not proven; numerical sample: f'({PolynomialSolveText(test)}) ≈ {sample.ToString("G6", System.Globalization.CultureInfo.InvariantCulture)}.");
            }
            pieces.Add(new Piece(a, c, test, sign));
        }
        if (rootsIncomplete)
        {
            // A strict sign proven on an open piece rules out a zero of f' inside it, so when every piece has one the critical set is complete
            // whatever the solver of f' = 0 managed.
            if (pieces.All(x => x.Outside || x.Sign is 1 or -1))
                notes.Add("The solver of f' = 0 did not finish, but f' has a proven strict sign on every piece, so there is no further zero of f'.");
            else
            {
                status = status is FunctionBehaviorCodes.Certified or FunctionBehaviorCodes.Conditional ? FunctionBehaviorCodes.IncompleteCriticalSet : status;
                notes.AddRange(rootNotes);
            }
        }
        var partition = new Partition { Domain = span, Breaks = breaks, Pieces = pieces, Status = status };
        partition.Notes.AddRange(notes);
        return partition;
    }

    private static string PolynomialSolveText(Rational r) => Solving.PolynomialRealRoots.Describe(r);

    private static int? Jump(Extended later, Extended earlier)
    {
        if (!later.IsFinite || !earlier.IsFinite) return null;
        return Extended.Compare(later, earlier);
    }

    /// <summary>
    /// The proven strict sign of f' on the open piece, or null. Each |u| whose argument has a proven sign on the piece is first replaced by u or −u,
    /// which is equal there, so the enclosures do not have to straddle the corner of |u|.
    /// </summary>
    private int? PieceSign(ExactPoint? a, ExactPoint? c)
    {
        var (lo, hi) = (EndExpression(a), EndExpression(c));
        var subject = Specialize(_derivative, lo, hi);
        if (Ex.TryRational(subject, out var constant)) return ExactPoint.Sign(constant);
        if (IntervalSign.Proves(subject, _x, lo, hi, positiveOnly: true)) return 1;
        if (IntervalSign.Proves(Ex.Neg(subject), _x, lo, hi, positiveOnly: true)) return -1;
        return null;
    }

    private ExpressionNode Specialize(ExpressionNode node, ExpressionNode? lo, ExpressionNode? hi) => node switch
    {
        FunctionExpression { Name: "abs", Arguments: [var u] } when Ex.Mentions(u, _x) =>
            IntervalSign.Proves(u, _x, lo, hi, positiveOnly: true) ? Specialize(u, lo, hi)
            : IntervalSign.Proves(Ex.Neg(u), _x, lo, hi, positiveOnly: true) ? Ex.Neg(Specialize(u, lo, hi))
            : new FunctionExpression("abs", [Specialize(u, lo, hi)]),
        BinaryExpression b => new BinaryExpression(b.Operator, Specialize(b.Left, lo, hi), Specialize(b.Right, lo, hi)),
        UnaryExpression u => new UnaryExpression(u.Operator, Specialize(u.Operand, lo, hi)),
        FunctionExpression f => new FunctionExpression(f.Name, [.. f.Arguments.Select(a => Specialize(a, lo, hi))]),
        _ => node,
    };

    private double Sample(Rational at)
    {
        return DoubleFunction.TryCompile(_derivative, _x, out var function, out _) ? function(at.ToDouble()) : double.NaN;
    }

    internal override Extended Limit(ExactPoint? at, int side)
    {
        var request = at is null
            ? LimitRequest.AtInfinity(_f, _x, side)
            : LimitRequest.At(_f, _x, at.ToExpression(), side < 0 ? LimitDirection.FromLeft : LimitDirection.FromRight);
        return FromLimit(CalculusLimits.Evaluate(request));
    }

    private static Extended FromLimit(LimitResult result) => result.Outcome switch
    {
        LimitOutcome.Finite when result.Value is { } v => Extended.FromExpression(v),
        LimitOutcome.PositiveInfinity => Extended.Infinite(1),
        LimitOutcome.NegativeInfinity => Extended.Infinite(-1),
        _ => Extended.Unknown,
    };

    /// <summary>
    /// True when the open piece around the test point lies outside the domain of f: the limit provider reports the point outside the domain
    /// (proven), or failing that the floating-point value there is not a real number (<paramref name="proven"/> false).
    /// </summary>
    private bool OutsideDomain(Rational test, out bool proven)
    {
        proven = true;
        var at = Ex.Rat(test);
        var limit = CalculusLimits.Evaluate(LimitRequest.At(_f, _x, at, LimitDirection.FromRight));
        if (limit.Outcome == LimitOutcome.OutsideDomain) return true;
        if (limit.Outcome is LimitOutcome.Finite) return false;
        proven = false;
        return DoubleFunction.TryCompile(_f, _x, out var function, out _) && double.IsNaN(function(test.ToDouble()));
    }

    /// <summary>Functions that are continuous at every point of their (real) domain, so their compositions are too.</summary>
    private static readonly HashSet<string> ContinuousOnDomain = new(StringComparer.Ordinal)
    {
        "abs", "sqrt", "root", "cbrt", "exp", "ln", "log", "sin", "cos", "tan", "sec", "csc", "cot", "asin", "acos", "atan",
        "arcsin", "arccos", "arctan", "sinh", "cosh", "tanh", "asinh", "acosh", "atanh",
    };

    internal override Extended? Value(ExactPoint at)
    {
        var substituted = Ex.Substitute(_f, _x, at.ToExpression());
        var simplified = SymbolicEngine.Simplify(substituted, new SymbolicContext(AssumptionContext.Empty));
        if (simplified.Status == SymbolicResultStatus.Failed || simplified.Expression is not { } value) return null;
        if (value.TraversePreOrder().Any(n => n is SymbolExpression { Name: "undefined" or "infinity" })) return null;
        var direct = Extended.FromExpression(value);
        if (direct.Exact is not null) return direct;
        // A composition of functions continuous on their domains is continuous at a point of its domain, so there its value is its limit. The
        // point is in the domain when the limit provider reports the same finite limit from both sides (a one-sided domain such as sqrt at 0
        // gives one side only, and the other side is checked to be outside the domain).
        if (_f.TraversePreOrder().OfType<FunctionExpression>().All(f => ContinuousOnDomain.Contains(f.Name)) && _f is not PiecewiseExpression
            && !_f.TraversePreOrder().Any(n => n is PiecewiseExpression))
        {
            var left = CalculusLimits.Evaluate(LimitRequest.At(_f, _x, at.ToExpression(), LimitDirection.FromLeft));
            var right = CalculusLimits.Evaluate(LimitRequest.At(_f, _x, at.ToExpression(), LimitDirection.FromRight));
            var l = left.Outcome == LimitOutcome.Finite ? FromLimit(left) : null;
            var r = right.Outcome == LimitOutcome.Finite ? FromLimit(right) : null;
            if (l is not null && r is not null && Extended.Compare(l, r) == 0 && l.Exact is not null) return l;
            if (l is not null && l.Exact is not null && right.Outcome == LimitOutcome.OutsideDomain) return l;
            if (r is not null && r.Exact is not null && left.Outcome == LimitOutcome.OutsideDomain) return r;
        }
        return direct.Known ? direct : null;
    }

    /// <summary>
    /// The one-sided derivative: the limit of the difference quotient, or failing that the one-sided limit of f'. When f is continuous at the point
    /// from that side and f' tends to L (finite or infinite), the mean value theorem makes the difference quotient f'(ξ) tend to L as well.
    /// </summary>
    internal override Extended Slope(ExactPoint at, int side)
    {
        if (Value(at) is not { } value) return Extended.Unknown;
        var direction = side < 0 ? LimitDirection.FromLeft : LimitDirection.FromRight;
        var quotient = Ex.Div(Ex.Sub(_f, value.ToExpression()), Ex.Sub(Ex.Sym(_x), at.ToExpression()));
        var direct = FromLimit(CalculusLimits.Evaluate(LimitRequest.At(quotient, _x, at.ToExpression(), direction)));
        if (direct.Known) return direct;
        if (Limit(at, side) is not { IsFinite: true } near || Extended.Compare(near, value) != 0) return Extended.Unknown;
        return FromLimit(CalculusLimits.Evaluate(LimitRequest.At(_derivative, _x, at.ToExpression(), direction)));
    }
}
