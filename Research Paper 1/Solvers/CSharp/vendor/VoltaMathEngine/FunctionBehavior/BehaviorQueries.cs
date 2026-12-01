using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using Ex = VoltaMathEngine.Calculus.Ex;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Substrate;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.FunctionBehavior;

/// <summary>An exact sign with the method that decided it; <paramref name="Value"/> is null when it was not decided.</summary>
internal sealed record SignVerdict(int? Value, string Method, string Status, ImmutableArray<string> Notes);

/// <summary>The interval sign: the enclosure at depth 0, the verdict, and the depth that decided it.</summary>
internal sealed record IntervalVerdict(CertifiedEnclosure? Enclosure, string Verdict, int Depth, int Pieces);

/// <summary>Descartes' bound on positive (and negative) roots next to the exact counts from root isolation.</summary>
internal sealed record DescartesVerdict(int PositiveVariations, int PositiveRoots, int NegativeVariations, int NegativeRoots, int DistinctRealRoots);

/// <summary>A parameter region (an open interval between boundaries) or a boundary value, with the monotonicity pattern of f there.</summary>
internal sealed record ParameterCase(bool IsBoundary, ExactPoint? Lower, ExactPoint? Upper, ExactPoint? At, string Pattern, string? Whole, bool Classified);

internal sealed record ParameterVerdict(ImmutableArray<ParameterCase> Cases, string Status, ImmutableArray<string> Notes);

/// <summary>The inverse of an injective function: its domain (the images of the monotone parts) and its range (the span of f).</summary>
internal sealed record InverseVerdict(ImmutableArray<Image> Domain, string Range, string? Direction, string Status, ImmutableArray<string> Notes);

internal static class BehaviorQueries
{
    // ---------------------------------------------------------------- sign at a point

    /// <summary>
    /// The sign of an expression at an exact real algebraic point (or of a constant expression when <paramref name="variable"/> is null). An
    /// outward-rounded enclosure that excludes zero decides at once; otherwise a rational expression is reduced exactly: the sign of a polynomial Q
    /// at a root α of m is zero exactly when gcd(m, Q) vanishes at α, and otherwise the isolating interval of α is refined until an enclosure of
    /// Q excludes zero. Zero is only ever returned from that exact argument; what neither decides is unverified.
    /// </summary>
    internal static SignVerdict SignAt(ExpressionNode expression, string? variable, ExactPoint? point)
    {
        var notes = new List<string>();
        var constant = variable is null ? expression : Ex.Substitute(expression, variable, point!.ToExpression());
        var enclosure = BoxEnclosure.Of(constant, new RationalBox(new Dictionary<string, CertifiedEnclosure>()));
        if (enclosure is not null)
        {
            notes.Add($"enclosure: [{Describe(enclosure.Lower)}, {Describe(enclosure.Upper)}]");
            if (enclosure.Lower > Rational.Zero) return new SignVerdict(1, "interval enclosure excluding 0", FunctionBehaviorCodes.Exact, [.. notes]);
            if (enclosure.Upper < Rational.Zero) return new SignVerdict(-1, "interval enclosure excluding 0", FunctionBehaviorCodes.Exact, [.. notes]);
            notes.Add("The enclosure contains 0, so the sign is decided algebraically.");
        }
        if (variable is not null && SolverSupport.TryRationalFunction(expression, out var numerator, out var denominator)
            && RationalBehavior.OnlyIn(numerator, variable) && RationalBehavior.OnlyIn(denominator, variable))
        {
            var bottom = point!.SignOf(denominator, variable);
            if (bottom == 0) throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.InvalidArgument, "The expression is undefined at the point: its denominator is zero there.");
            var top = point.SignOf(numerator, variable);
            return new SignVerdict(top * bottom, "exact: gcd with the defining polynomial, then isolating-interval refinement", FunctionBehaviorCodes.Exact, [.. notes]);
        }
        if (PointParser.TryParse(constant, out var value))
            return new SignVerdict(value.CompareTo(ExactPoint.Of(0)), "exact: the value reduced to an algebraic number", FunctionBehaviorCodes.Exact, [.. notes]);
        notes.Add("Neither interval evaluation nor exact algebraic reduction decided the sign.");
        return new SignVerdict(null, "undecided", FunctionBehaviorCodes.Unverified, [.. notes]);
    }

    private static string Describe(Rational r) => PolynomialRealRoots.Describe(r);

    // ---------------------------------------------------------------- interval sign

    /// <summary>
    /// Evaluates the expression over [lo, hi] in interval arithmetic and bisects undecided parts down to the depth cap. The sign is decided only
    /// when every part's enclosure excludes 0 with one sign; an enclosure that contains 0 leaves the sign undecided, never zero.
    /// </summary>
    internal static IntervalVerdict IntervalSign(ExpressionNode expression, string variable, Rational lower, Rational upper, int depth)
    {
        CertifiedEnclosure? Over(Rational a, Rational b) => BoxEnclosure.Of(expression, new RationalBox(new Dictionary<string, CertifiedEnclosure> { [variable] = new(a, b) }));
        var whole = Over(lower, upper);
        var parts = new List<(Rational A, Rational B)> { (lower, upper) };
        for (var level = 0; level <= depth; level++)
        {
            var signs = parts.Select(p => Over(p.A, p.B) is { } e ? e.Lower > Rational.Zero ? 1 : e.Upper < Rational.Zero ? -1 : 0 : 0).ToList();
            if (signs.All(s => s == 1)) return new IntervalVerdict(whole, "positive", level, parts.Count);
            if (signs.All(s => s == -1)) return new IntervalVerdict(whole, "negative", level, parts.Count);
            if (signs.Contains(1) && signs.Contains(-1)) return new IntervalVerdict(whole, "undecided", level, parts.Count);
            if (level == depth) break;
            var next = new List<(Rational, Rational)>();
            for (var i = 0; i < parts.Count; i++)
            {
                if (signs[i] != 0) { next.Add(parts[i]); continue; }
                var mid = (parts[i].A + parts[i].B) / new Rational(2, 1);
                next.Add((parts[i].A, mid));
                next.Add((mid, parts[i].B));
            }
            parts = next;
        }
        return new IntervalVerdict(whole, "undecided", depth, parts.Count);
    }

    // ---------------------------------------------------------------- Descartes

    /// <summary>Sign variations of p(x) and p(−x) (Descartes' bound with its parity) next to the exact root counts with multiplicity.</summary>
    internal static DescartesVerdict Descartes(SparsePolynomial polynomial, string variable)
    {
        var descending = polynomial.CoefficientList(variable);
        static int Variations(IEnumerable<Rational> c)
        {
            var signs = c.Where(x => x != Rational.Zero).Select(ExactPoint.Sign).ToList();
            return signs.Zip(signs.Skip(1)).Count(p => p.First != p.Second);
        }
        var degree = descending.Count - 1;
        var mirrored = descending.Select((c, i) => (degree - i) % 2 == 1 ? -c : c);
        var roots = RationalBehavior.Roots(polynomial, variable);
        var zero = ExactPoint.Of(0);
        return new DescartesVerdict(
            Variations(descending), roots.Where(r => r.Point.CompareTo(zero) > 0).Sum(r => r.Multiplicity),
            Variations(mirrored), roots.Where(r => r.Point.CompareTo(zero) < 0).Sum(r => r.Multiplicity),
            roots.Length);
    }

    // ---------------------------------------------------------------- parameter

    /// <summary>
    /// Monotonicity of f(x; a) as a rational function of x with coefficients polynomial in one parameter a. With f' = P/D², the real roots of P
    /// and of D (and their order) can change only where a leading coefficient in x vanishes, where P or D gains a repeated root (a discriminant
    /// Res_x(P, ∂P/∂x) or Res_x(D, ∂D/∂x) vanishes), where a root of P meets a pole (Res_x(P, D) = 0), or where a root crosses a finite end of the
    /// span. The parameter line is cut at the real roots of all of these, f is analysed exactly at one rational value inside each open region, and
    /// every boundary value is classified on its own. An irrational boundary is reported unclassified and the answer is conditional.
    /// </summary>
    internal static ParameterVerdict Parameter(ExpressionNode f, string variable, string parameter, Span span)
    {
        var notes = new List<string>();
        var others = f.TraversePreOrder().OfType<SymbolExpression>().Select(s => s.Name).Where(n => n != variable && n != parameter && n is not "e" and not "pi" and not "π").Distinct().ToList();
        if (others.Count > 0) throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.MultiParameter, $"Only the one parameter {parameter} is supported; the function also contains {string.Join(", ", others)}.");
        if (!SolverSupport.TryRationalFunction(f, out var n, out var d))
            throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.Unsupported, "The function must be a rational function of " + variable + " whose coefficients are polynomials in " + parameter + ".");
        var p = n.Derivative(variable).Multiply(d).Subtract(n.Multiply(d.Derivative(variable)));
        var candidates = new List<(string Name, RPoly Poly)>();
        void Add(string name, RPoly poly)
        {
            if (poly.IsZero) throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.Unsupported, $"The {name} vanishes for every value of {parameter}, so the parameter regions cannot be found by this method.");
            if (!poly.IsConstant) candidates.Add((name, poly));
        }
        if (!p.IsZero)
        {
            var bp = ToBi(p, variable, parameter);
            Add("leading coefficient of the derivative numerator", bp.Lead);
            if (bp.Degree >= 1) Add("discriminant of the derivative numerator", ExactPoint.Resultant(bp, DerivativeX(bp)));
        }
        if (d.DegreeIn(variable) >= 1)
        {
            var bd = ToBi(d, variable, parameter);
            Add("leading coefficient of the denominator", bd.Lead);
            Add("discriminant of the denominator", ExactPoint.Resultant(bd, DerivativeX(bd)));
            if (!p.IsZero && p.DegreeIn(variable) >= 1) Add("resultant of the derivative numerator and the denominator", ExactPoint.Resultant(ToBi(p, variable, parameter), bd));
        }
        else if (ToBi(d, variable, parameter).Lead is { IsConstant: false } lead) Add("denominator", lead);
        foreach (var end in new[] { span.Lower, span.Upper })
        {
            if (end is null) continue;
            if (!end.IsRational) throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.Unsupported, "The ends of the interval must be rational for a parameter analysis.");
            var at = SparsePolynomial.FromTerm(new PolynomialMonomial(), end.Rational!.Value);
            if (!p.IsZero) Add("derivative numerator at an end of the interval", ToBi(p.Compose(variable, at), variable, parameter)[0]);
            if (d.DegreeIn(variable) >= 1) Add("denominator at an end of the interval", ToBi(d.Compose(variable, at), variable, parameter)[0]);
        }
        var boundaries = new List<ExactPoint>();
        foreach (var (_, poly) in candidates)
        {
            var asPolynomial = PolynomialRealRoots.FromCoefficients([.. poly.Coefficients.Reverse()], ExactPoint.Variable);
            foreach (var root in RationalBehavior.Roots(asPolynomial, ExactPoint.Variable))
                if (!boundaries.Any(b => b.Same(root.Point))) boundaries.Add(root.Point);
        }
        boundaries.Sort();
        notes.Add($"candidate boundaries: the real roots of {(candidates.Count == 0 ? "no polynomial in " + parameter : string.Join("; ", candidates.Select(c => c.Name)))}.");
        var status = FunctionBehaviorCodes.Exact;
        var cases = new List<ParameterCase>();
        for (var i = 0; i <= boundaries.Count; i++)
        {
            var lower = i == 0 ? null : boundaries[i - 1];
            var upper = i == boundaries.Count ? null : boundaries[i];
            var sample = lower is null && upper is null ? Rational.Zero : lower is null ? upper!.Below() : upper is null ? lower.Above() : ExactPoint.Between(lower, upper);
            var (pattern, whole) = PatternAt(f, variable, parameter, sample, span);
            cases.Add(new ParameterCase(false, lower, upper, null, pattern, whole, true));
            if (upper is null) continue;
            if (upper.Rational is { } r)
            {
                var (bp, bw) = PatternAt(f, variable, parameter, r, span);
                cases.Add(new ParameterCase(true, null, null, upper, bp, bw, true));
            }
            else
            {
                status = FunctionBehaviorCodes.Conditional;
                cases.Add(new ParameterCase(true, null, null, upper, "not classified: the boundary value is irrational", null, false));
                notes.Add($"condition: the boundary {parameter} = {upper.Text} was not classified exactly.");
            }
        }
        return new ParameterVerdict([.. cases], status, [.. notes]);
    }

    private static (string Pattern, string? Whole) PatternAt(ExpressionNode f, string variable, string parameter, Rational value, Span span)
    {
        var specialized = Ex.Substitute(f, parameter, Ex.Rat(value));
        var behavior = RationalBehavior.TryCreate(specialized, variable)
            ?? throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.Unsupported, "The function is not a rational function of " + variable + " at " + parameter + " = " + Describe(value) + ".");
        var partition = behavior.Partition(span);
        var intervals = partition.MonotoneIntervals();
        var pattern = intervals.Length == 0 ? "no monotone part" : string.Join("; ", intervals.Select(m => m.Word + " on " + partition.ShowSpan(m.Lower, m.LowerClosed, m.Upper, m.UpperClosed)));
        var single = intervals.Length == 1 && SameSpan(intervals[0], span) && partition.Pieces.All(x => !x.Outside) && behavior.Poles.Length == 0 && behavior.Holes.Length == 0;
        return (pattern, single ? intervals[0].Word : null);
    }

    private static bool SameSpan(MonotoneInterval i, Span s)
        => (i.Lower is null ? s.Lower is null : s.Lower is not null && i.Lower.Same(s.Lower) && i.LowerClosed == s.LowerClosed)
        && (i.Upper is null ? s.Upper is null : s.Upper is not null && i.Upper.Same(s.Upper) && i.UpperClosed == s.UpperClosed);

    private static BiPoly ToBi(SparsePolynomial polynomial, string variable, string parameter)
    {
        var degree = Math.Max(0, polynomial.DegreeIn(variable));
        var coefficients = new List<RPoly>();
        for (var k = 0; k <= degree; k++)
        {
            var c = polynomial.CoefficientOf(variable, k);
            coefficients.Add(c.IsZero ? RPoly.Zero : new RPoly(c.CoefficientList(parameter).Reverse()));
        }
        return new BiPoly(coefficients);
    }

    private static BiPoly DerivativeX(BiPoly p) => new(Enumerable.Range(1, Math.Max(0, p.Degree)).Select(k => p[k].Scale(new Rational(k, 1))));

    // ---------------------------------------------------------------- inverse

    /// <summary>
    /// The domain and range of the inverse of f on the span. f must be injective there; its inverse then has as domain the union of the images of
    /// the monotone parts (a single interval when f is continuous on the span) and as range the span itself, without the points where f is undefined.
    /// An end of an image is included exactly when the corresponding end of the part is included and finite.
    /// </summary>
    internal static InverseVerdict Inverse(BehaviorSource source, Partition partition, Span span)
    {
        var verdict = BehaviorAnalyzer.Injectivity(source, partition);
        if (!verdict.Injective)
        {
            var witness = verdict.WitnessA is { } a && verdict.WitnessB is { } b
                ? $" it takes the value {verdict.WitnessValue!.Text} at {partition.ShowText(a, true)} and at {partition.ShowText(b, true)}."
                : verdict.WitnessValue is { } y ? $" two parts take the value {y.Text}." : "";
            throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.NotInjective, "The function is not one-to-one on the interval, so it has no inverse there:" + witness);
        }
        var notes = new List<string>(verdict.Notes);
        var status = partition.Status;
        if (verdict.Images.Any(i => !i.Lower.Known || !i.Upper.Known))
        {
            status = FunctionBehaviorCodes.Conditional;
            notes.Add("condition: an end of the image is a limit the providers could not find.");
        }
        var sorted = verdict.Images.OrderBy(i => i.Lower.Infinity < 0 ? double.NegativeInfinity : i.Lower.Exact?.Approximate() ?? (double?)i.Lower.Enclosure?.Lower.ToDouble() ?? 0).ToList();
        var excluded = partition.Breaks.Where(x => !x.Defined && span.Contains(x.At)).Select(x => partition.ShowText(x.At, true)).ToList();
        var outside = partition.Pieces.Where(x => x.Outside).Select(x => partition.ShowSpan(x.Lower, false, x.Upper, false)).ToList();
        var range = partition.ShowSpan(span.Lower, span.LowerClosed, span.Upper, span.UpperClosed)
            + (excluded.Count > 0 ? " without " + string.Join(", ", excluded) : "")
            + (outside.Count > 0 ? " minus " + string.Join(", ", outside) : "");
        var directions = verdict.Intervals.Select(i => i.Word).Distinct().ToList();
        return new InverseVerdict([.. sorted], range, directions.Count == 1 ? directions[0] : null, status, [.. notes]);
    }
}
