using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.FunctionBehavior;

/// <summary>
/// Calculator calls for the behavior of a real function of one variable: the partition of the domain by the derivative's sign, increasing and
/// decreasing intervals, critical points and their classification, exact signs at algebraic points, sign charts with Descartes' bound, monotonicity
/// depending on a parameter, interval-arithmetic sign assessment, injectivity, and the domain and range of an inverse. An interval is given by two
/// ends after the variable (−infinity and infinity allowed) and an optional word open, closed, leftopen or rightopen; finite ends are closed by default.
/// </summary>
internal static class FunctionBehaviorOperations
{
    internal const string PartitionName = "behavior-partition";
    internal const string MonotoneName = "behavior-monotone";
    internal const string CriticalName = "behavior-critical";
    internal const string ClassifyName = "behavior-classify";
    internal const string SignName = "behavior-sign";
    internal const string SignChartName = "behavior-sign-chart";
    internal const string DescartesName = "behavior-descartes";
    internal const string ParameterName = "behavior-parameter";
    internal const string IntervalSignName = "behavior-interval-sign";
    internal const string InjectiveName = "behavior-injective";
    internal const string InverseName = "behavior-inverse";

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (PartitionName, "Splits the domain of f at the zeros of f', the points where f' is undefined, poles, holes and piecewise joints, with the sign of f' on each piece: fbpartition(f, x) or fbpartition(f, x, a, b) with an optional open, closed, leftopen or rightopen", (e, _) => Guard(e, PartitionName, "fbpartition", 2, 5, Partition)),
        (MonotoneName, "The maximal intervals where f is increasing, decreasing or constant, joined across points where f stays monotone and with each end included exactly when f is defined and attached there: fbmonotone(f, x) or fbmonotone(f, x, a, b)", (e, _) => Guard(e, MonotoneName, "fbmonotone", 2, 5, Monotone)),
        (CriticalName, "The critical points of f, where f' is zero (with the multiplicity of the zero) or undefined while f is defined, with the value of f at each: fbcritical(f, x) or fbcritical(f, x, a, b)", (e, _) => Guard(e, CriticalName, "fbcritical", 2, 5, Critical)),
        (ClassifyName, "Classifies a point as a local maximum, local minimum or neither by the first-derivative test, the higher-order derivative test, and the one-sided slopes that name a corner, cusp or vertical tangent: fbclassify(f, x, c)", (e, _) => Guard(e, ClassifyName, "fbclassify", 3, 3, Classify)),
        (SignName, "The exact sign −1, 0 or 1 of an expression at a real algebraic point, by an interval enclosure when it excludes 0 and otherwise by exact algebra, never by a tolerance: fbsign(expression, x, point) or fbsign(constant)", (e, _) => Guard(e, SignName, "fbsign", 1, 3, Sign)),
        (SignChartName, "The sign chart of a polynomial or rational function: its real zeros and poles with multiplicities, and the sign on each piece between them: fbsignchart(f, x) or fbsignchart(f, x, a, b)", (e, _) => Guard(e, SignChartName, "fbsignchart", 2, 5, SignChart)),
        (DescartesName, "Descartes' rule of signs for a polynomial: the sign variations v of p(x) and of p(−x), each a bound with the same parity, next to the exact numbers of positive and negative roots: fbdescartes(p, x)", (e, _) => Guard(e, DescartesName, "fbdescartes", 2, 2, Descartes)),
        (ParameterName, "How the monotonicity of f(x; a) depends on one parameter a: the parameter regions where the pattern is constant and each boundary value classified on its own: fbparam(f, x, a) or fbparam(f, x, a, lo, hi)", (e, _) => Guard(e, ParameterName, "fbparam", 3, 6, Parameter)),
        (IntervalSignName, "The sign of an expression over an interval by outward-rounded interval arithmetic, positive, negative or undecided (never zero), with the enclosure and optional bisection to a depth: fbintervalsign(f, x, a, b) or fbintervalsign(f, x, a, b, depth)", (e, _) => Guard(e, IntervalSignName, "fbintervalsign", 4, 5, IntervalSign)),
        (InjectiveName, "Whether f is one-to-one on an interval: the images of its monotone parts must be disjoint; otherwise a value taken twice and the two points where it is taken: fbinjective(f, x) or fbinjective(f, x, a, b)", (e, _) => Guard(e, InjectiveName, "fbinjective", 2, 5, Injective)),
        (InverseName, "The domain and range of the inverse of a one-to-one f on an interval: the domain is the image of the interval, with ends from values or one-sided limits, and the range is the interval: fbinverse(f, x) or fbinverse(f, x, a, b)", (e, _) => Guard(e, InverseName, "fbinverse", 2, 5, Inverse)),
    ];

    private static SymbolicResult Guard(ExpressionNode expression, string operation, string call, int minimum, int maximum, Func<FunctionExpression, string, SymbolicResult> handler)
    {
        if (expression is not FunctionExpression f || f.Name != call || f.Arguments.Length < minimum || f.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {call} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} to {maximum}")} arguments.", operation);
        try { return handler(f, operation); }
        catch (FunctionBehaviorRefusal stop) { return SymbolicResult.Failed($"{stop.Code}: {stop.Message}", operation); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"{FunctionBehaviorCodes.Unsupported}: {ex.Message}", operation);
        }
    }

    // ---- reporting ---------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Report(string operation, ExpressionNode answer, string status, IEnumerable<string?> notes)
    {
        var list = new List<string> { $"status: {status}" };
        list.AddRange(notes.OfType<string>().Where(static n => !string.IsNullOrWhiteSpace(n)));
        return ApproximationOperations.Report(operation, answer, Strength(status), list.Distinct(StringComparer.Ordinal));
    }

    private static ApproximationStatus Strength(string status) => status switch
    {
        FunctionBehaviorCodes.Exact or FunctionBehaviorCodes.Certified => ApproximationStatus.Exact,
        FunctionBehaviorCodes.Numerical => ApproximationStatus.Numerical,
        _ => ApproximationStatus.Unverified,
    };

    private static ExpressionNode Word(string text) => LiteralExpression.Text(text);

    // ---- arguments ---------------------------------------------------------------------------------------------------------------------------------

    private static string Variable(ExpressionNode node, string role = "variable")
        => node is SymbolExpression { Name: var name } && !IsInfinity(node, out _) ? name
            : throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.InvalidArgument, $"The {role} must be a single name, such as x.");

    private static bool IsInfinity(ExpressionNode node, out int sign)
    {
        sign = 1;
        if (node is UnaryExpression { Operator: "-", Operand: var inner } && IsInfinity(inner, out var s)) { sign = -s; return true; }
        return node is SymbolExpression { Name: "infinity" or "inf" or "oo" or "∞" } or NamedConstantExpression { Name: "infinity" or "∞" };
    }

    private static ExactPoint? End(ExpressionNode node, int expected)
    {
        if (IsInfinity(node, out var sign))
        {
            if (sign != expected) throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.InvalidArgument, expected < 0 ? "The left end cannot be +infinity." : "The right end cannot be −infinity.");
            return null;
        }
        return PointParser.TryParse(node, out var point) ? point
            : throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.InvalidArgument, "An end of the interval must be a real algebraic number written exactly (a rational, a square-root expression or polyroot), or ±infinity.");
    }

    /// <summary>The interval from arguments [start] and [start + 1], with an optional mode word after them; the whole line when they are absent.</summary>
    private static Span Interval(FunctionExpression f, int start)
    {
        if (f.Arguments.Length <= start) return Span.Real;
        if (f.Arguments.Length == start + 1) throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.InvalidArgument, "An interval needs both ends.");
        var lower = End(f.Arguments[start], -1);
        var upper = End(f.Arguments[start + 1], 1);
        var mode = f.Arguments.Length > start + 2 ? ModeWord(f.Arguments[start + 2]) : "closed";
        var (lc, uc) = mode switch
        {
            "closed" => (true, true),
            "open" => (false, false),
            "leftopen" => (false, true),
            "rightopen" => (true, false),
            _ => throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.InvalidArgument, "The interval mode must be open, closed, leftopen or rightopen."),
        };
        if (lower is not null && upper is not null && lower.CompareTo(upper) >= 0)
            throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.InvalidArgument, "The left end of the interval must be smaller than the right end.");
        return new Span(lower, lc && lower is not null, upper, uc && upper is not null);
    }

    private static string ModeWord(ExpressionNode node) => node switch
    {
        SymbolExpression { Name: var name } => name.ToLowerInvariant(),
        LiteralExpression { Value: var value } => value.ToLowerInvariant(),
        _ => "",
    };

    private static (BehaviorSource Source, Partition Partition, Span Span) Analyze(FunctionExpression f, int intervalStart)
    {
        var x = Variable(f.Arguments[1]);
        var span = Interval(f, intervalStart);
        var source = BehaviorAnalyzer.Source(f.Arguments[0], x, span);
        var partition = source.Partition(span);
        partition.Notes.Insert(0, "method: " + source.Method);
        return (source, partition, span);
    }

    private static string Kind(Break b) => b.Defined ? b.KindText : b.KindText + " (f undefined)";

    // ---- handlers ----------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Partition(FunctionExpression f, string operation)
    {
        var (_, p, span) = Analyze(f, 2);
        var notes = new List<string?> { "interval: " + p.ShowSpan(p.Domain.Lower, p.Domain.LowerClosed, p.Domain.Upper, p.Domain.UpperClosed) };
        foreach (var b in p.Interior) notes.Add($"break: {p.ShowText(b.At, true)} {Kind(b)}{(b.Multiplicity > 1 ? $", zero of f' of multiplicity {b.Multiplicity}" : "")}");
        var signs = p.Pieces.Select(x => $"{p.ShowSpan(x.Lower, false, x.Upper, false)}: {(x.Outside ? "outside the domain" : "f' " + x.SignText)}").ToList();
        notes.AddRange(signs.Select(s => "piece " + s));
        notes.AddRange(p.Notes);
        return Report(operation, Word(string.Join("; ", signs)), p.Status, notes);
    }

    private static SymbolicResult Monotone(FunctionExpression f, string operation)
    {
        var (_, p, _) = Analyze(f, 2);
        var intervals = p.MonotoneIntervals();
        var text = intervals.Length == 0 ? "no interval of monotonicity was decided" : string.Join("; ", intervals.Select(i => i.Word + " on " + p.ShowSpan(i.Lower, i.LowerClosed, i.Upper, i.UpperClosed)));
        var notes = new List<string?>();
        notes.AddRange(p.Pieces.Where(x => !x.Outside && x.Sign is null).Select(x => $"undecided: the sign of f' on {p.ShowSpan(x.Lower, false, x.Upper, false)} was not proven, so no monotonicity is claimed there."));
        notes.AddRange(p.Notes);
        return Report(operation, Word(text), p.Status, notes);
    }

    private static SymbolicResult Critical(FunctionExpression f, string operation)
    {
        var (source, p, _) = Analyze(f, 2);
        var critical = BehaviorAnalyzer.CriticalPoints(source, p);
        var notes = new List<string?>();
        foreach (var c in critical)
            notes.Add($"critical point: {p.ShowText(c.At, true)} {c.Kind}{(c.Multiplicity > 0 ? $" (zero of f' of multiplicity {c.Multiplicity})" : "")}{(c.Value is { } v ? ", f = " + v.Text : "")}{(c.At.IsRational || p.ShowPoint is not null ? "" : $", numerical ≈ {c.At.Approximate().ToString("G12", CultureInfo.InvariantCulture)}")}");
        if (p.Status == FunctionBehaviorCodes.IncompleteCriticalSet) notes.Add("condition: the list of zeros of f' may be incomplete.");
        notes.AddRange(p.Notes);
        var answer = new FunctionExpression("vector", [.. critical.Select(c => p.Show(c.At))]);
        return Report(operation, answer, p.Status, notes);
    }

    private static SymbolicResult Classify(FunctionExpression f, string operation)
    {
        var x = Variable(f.Arguments[1]);
        if (!PointParser.TryParse(f.Arguments[2], out var at))
            throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.InvalidArgument, "The point must be a real algebraic number written exactly.");
        var source = BehaviorAnalyzer.Source(f.Arguments[0], x, null);
        if (source is ExponentialSource)
        {
            // Classify in the original variable: the exponential substitution moves the point, so it is analysed through the providers instead.
            source = new GeneralSource(f.Arguments[0], x);
        }
        var p = source.Partition(Span.Real);
        var c = BehaviorAnalyzer.Classify(source, p, at);
        var notes = new List<string?> { "kind: " + c.Kind, "extremum: " + c.Extremum };
        notes.AddRange(c.Notes);
        notes.AddRange(p.Notes);
        var status = c.Extremum == "undecided" ? FunctionBehaviorCodes.Unverified : p.Status;
        var word = c.Extremum switch { "maximum" => "local maximum", "minimum" => "local minimum", "none" => "no extremum", _ => "undecided" };
        return Report(operation, Word(word + (c.Kind is "regular" or "stationary" ? "" : ", " + c.Kind)), status, notes);
    }

    private static SymbolicResult Sign(FunctionExpression f, string operation)
    {
        SignVerdict verdict;
        if (f.Arguments.Length == 1) verdict = BehaviorQueries.SignAt(f.Arguments[0], null, null);
        else
        {
            if (f.Arguments.Length != 3) throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.InvalidArgument, "Give the expression, the variable and the point, or a single constant.");
            var x = Variable(f.Arguments[1]);
            if (!PointParser.TryParse(f.Arguments[2], out var at))
                throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.InvalidArgument, "The point must be a real algebraic number written exactly (a rational, a square-root expression or polyroot).");
            verdict = BehaviorQueries.SignAt(f.Arguments[0], x, at);
        }
        var notes = new List<string?> { "method: " + verdict.Method };
        notes.AddRange(verdict.Notes);
        ExpressionNode answer = verdict.Value is { } v ? Ex.Int(v) : Word("undecided");
        return Report(operation, answer, verdict.Status, notes);
    }

    private static SymbolicResult SignChart(FunctionExpression f, string operation)
    {
        var x = Variable(f.Arguments[1]);
        var span = Interval(f, 2);
        var behavior = RationalBehavior.TryCreate(f.Arguments[0], x)
            ?? throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.Unsupported, "A sign chart needs a polynomial or rational function of " + x + ".");
        var (points, pieces) = behavior.SignChart(span);
        var notes = new List<string?> { "method: exact rational arithmetic with Sturm root isolation" };
        foreach (var (point, kind, multiplicity) in points)
            notes.Add($"{kind}: {point.Text}{(multiplicity > 1 ? $" (multiplicity {multiplicity})" : "")}{(point.IsRational ? "" : $", isolated in {Isolating(point, points.Select(q => q.Point))}, numerical ≈ {point.Approximate().ToString("G12", CultureInfo.InvariantCulture)}")}");
        var signs = pieces.Select(x => $"{x.Text}: {x.SignText}").ToList();
        return Report(operation, Word(string.Join("; ", signs)), FunctionBehaviorCodes.Exact, notes);
    }

    /// <summary>
    /// An isolating interval for an irrational point: the integer interval (n, n + 1) around it when no other listed point lies there, otherwise
    /// its refined isolating interval.
    /// </summary>
    private static string Isolating(ExactPoint point, IEnumerable<ExactPoint> all)
    {
        for (var i = 0; i < 200 && point.Bounds.Upper - point.Bounds.Lower >= Rational.One; i++) point.Refine();
        var low = point.Bounds.Lower;
        var floor = System.Numerics.BigInteger.Divide(low.Numerator, low.Denominator);
        if (low.Numerator.Sign < 0 && floor * low.Denominator != low.Numerator) floor -= 1;
        // The bounds are less than 1 apart, so the irrational point lies in (n, n + 1) or (n + 1, n + 2) for n = floor(lower bound).
        for (var shift = 0; shift < 2; shift++)
        {
            var lower = new Rational(floor + shift, 1);
            var upper = lower + Rational.One;
            var cell = new Span(ExactPoint.Of(lower), false, ExactPoint.Of(upper), false);
            if (!cell.Inside(point)) continue;
            if (!all.Any(q => !q.Same(point) && cell.Contains(q)))
                return $"({Solving.PolynomialRealRoots.Describe(lower)}, {Solving.PolynomialRealRoots.Describe(upper)})";
            break;
        }
        return $"({Solving.PolynomialRealRoots.Describe(point.Bounds.Lower)}, {Solving.PolynomialRealRoots.Describe(point.Bounds.Upper)})";
    }

    private static SymbolicResult Descartes(FunctionExpression f, string operation)
    {
        var x = Variable(f.Arguments[1]);
        if (!SparsePolynomial.TryFromExpression(f.Arguments[0], out var polynomial) || !RationalBehavior.OnlyIn(polynomial, x) || polynomial.IsZero)
            throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.Unsupported, "Descartes' rule needs a nonzero polynomial in " + x + " with rational coefficients.");
        var d = BehaviorQueries.Descartes(polynomial, x);
        string Possible(int v) => string.Join(", ", Enumerable.Range(0, v / 2 + 1).Select(k => (v - 2 * k).ToString(CultureInfo.InvariantCulture)));
        var notes = new List<string?>
        {
            $"positive roots: v = {d.PositiveVariations} sign variations, so {Possible(d.PositiveVariations)} are possible; the exact count with multiplicity is {d.PositiveRoots}",
            $"negative roots: v = {d.NegativeVariations} sign variations of p(−x), so {Possible(d.NegativeVariations)} are possible; the exact count with multiplicity is {d.NegativeRoots}",
            $"distinct real roots (Sturm): {d.DistinctRealRoots}",
            "Descartes' count is a bound with the same parity as the root count, not the root count.",
        };
        var answer = new FunctionExpression("vector", [Ex.Int(d.PositiveVariations), Ex.Int(d.PositiveRoots), Ex.Int(d.NegativeVariations), Ex.Int(d.NegativeRoots)]);
        return Report(operation, answer, FunctionBehaviorCodes.Exact, notes);
    }

    private static SymbolicResult Parameter(FunctionExpression f, string operation)
    {
        var x = Variable(f.Arguments[1]);
        var a = Variable(f.Arguments[2], "parameter");
        if (a == x) throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.InvalidArgument, "The parameter must differ from the variable.");
        var span = Interval(f, 3);
        var verdict = BehaviorQueries.Parameter(f.Arguments[0], x, a, span);
        var lines = verdict.Cases.Select(c =>
            (c.IsBoundary ? $"{a} = {c.At!.Text}" : $"{a} in {Span.Describe(c.Lower, false, c.Upper, false)}") + ": " + (c.Whole is { } w ? w + " on the whole interval" : c.Pattern)).ToList();
        var notes = new List<string?>();
        notes.AddRange(lines.Select(l => "case " + l));
        notes.AddRange(verdict.Notes);
        return Report(operation, Word(string.Join("; ", lines)), verdict.Status, notes);
    }

    private static SymbolicResult IntervalSign(FunctionExpression f, string operation)
    {
        var x = Variable(f.Arguments[1]);
        if (!Ex.TryRational(f.Arguments[2], out var lower) || !Ex.TryRational(f.Arguments[3], out var upper) || lower > upper)
            throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.InvalidArgument, "The interval ends must be rationals (decimals are read exactly) with a ≤ b.");
        var depth = 0;
        if (f.Arguments.Length == 5 && (!Ex.TryRational(f.Arguments[4], out var d) || d.Denominator != 1 || d < Rational.Zero || d > new Rational(20, 1)))
            throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.InvalidArgument, "The depth must be a whole number from 0 to 20.");
        else if (f.Arguments.Length == 5 && Ex.TryRational(f.Arguments[4], out var dd)) depth = (int)dd.Numerator;
        var verdict = BehaviorQueries.IntervalSign(f.Arguments[0], x, lower, upper, depth);
        var notes = new List<string?>
        {
            "method: outward-rounded interval arithmetic" + (depth > 0 ? $", bisection to depth {depth}" : ""),
            verdict.Enclosure is { } e ? $"enclosure: [{Show(e.Lower)}, {Show(e.Upper)}]" : "enclosure: unbounded (the expression is undefined somewhere on the interval)",
            verdict.Verdict == "undecided" ? "The enclosure contains 0, so the sign is undecided; this is not a claim that the expression is zero." : $"decided at depth {verdict.Depth} with {verdict.Pieces} part(s).",
        };
        return Report(operation, Word(verdict.Verdict), verdict.Verdict == "undecided" ? FunctionBehaviorCodes.Unverified : FunctionBehaviorCodes.Certified, notes);

        static string Show(Rational r) => Solving.PolynomialRealRoots.Describe(r);
    }

    private static SymbolicResult Injective(FunctionExpression f, string operation)
    {
        var (source, p, _) = Analyze(f, 2);
        var verdict = BehaviorAnalyzer.Injectivity(source, p);
        var notes = new List<string?>();
        foreach (var image in verdict.Images)
            notes.Add(image.Source is { } s ? $"image of {p.ShowSpan(s.Lower, s.LowerClosed, s.Upper, s.UpperClosed)} ({s.Word}): {image.Text}" : $"value at the isolated point {p.ShowText(image.Single, true)}: {image.Text}");
        if (!verdict.Injective)
            notes.Add(verdict.WitnessA is { } a && verdict.WitnessB is { } b
                ? $"witness: f({p.ShowText(a, true)}) = f({p.ShowText(b, true)}) = {verdict.WitnessValue!.Text}"
                : $"witness: the value {verdict.WitnessValue?.Text} is taken on two parts (by the intermediate value theorem).");
        notes.AddRange(verdict.Notes);
        notes.AddRange(p.Notes);
        return Report(operation, Word(verdict.Injective ? "injective" : "not injective"), verdict.Status, notes);
    }

    private static SymbolicResult Inverse(FunctionExpression f, string operation)
    {
        var (source, p, span) = Analyze(f, 2);
        var verdict = BehaviorQueries.Inverse(source, p, BehaviorAnalyzer.Native(source, span));
        var domain = string.Join(" ∪ ", verdict.Domain.Select(i => i.Text));
        var range = source is ExponentialSource ? span.Text : verdict.Range;
        var notes = new List<string?> { "domain of the inverse: " + domain, "range of the inverse: " + range };
        if (verdict.Direction is { } d) notes.Add($"The inverse is {d}, like f.");
        notes.AddRange(verdict.Notes);
        notes.AddRange(p.Notes);
        return Report(operation, new FunctionExpression("vector", [Word(domain), Word(range)]), verdict.Status, notes);
    }
}
