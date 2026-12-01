using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.FunctionSpaces;

/// <summary>An open interval on which an expression has been reduced to one smooth formula. A null end is infinite.</summary>
internal sealed record SmoothPiece(ExpressionNode? Lower, ExpressionNode? Upper, double Lo, double Hi, ExpressionNode Body)
{
    public bool IsBounded => Lower is not null && Upper is not null;
}

/// <summary>
/// The pieces of an expression on an interval. <see cref="Complete"/> is true only when every breakpoint search was proven complete, so that each
/// piece really carries one formula; otherwise the notes say what was not searched and nothing built on the pieces may be called exact.
/// </summary>
internal sealed record PieceSplit(ImmutableArray<SmoothPiece> Pieces, bool Complete, ImmutableArray<string> Notes)
{
    /// <summary>
    /// True when the search for singular points, where a denominator vanishes or a function leaves its domain, was proven complete, so that the
    /// integrand is continuous inside every piece; breakpoints of |u| or sign(u) that were not all found do not make it false.
    /// </summary>
    public bool SingularitiesFound { get; init; } = true;
}

/// <summary>How an integral over all the pieces came out.</summary>
internal enum IntegralVerdict { Finite, PositiveInfinity, Undecided, ResourceLimited }

/// <summary>
/// An integral summed over pieces. <see cref="Closed"/> is a closed form when every piece produced one, and it is proven only when the status is exact.
/// </summary>
internal sealed record PiecewiseIntegral(IntegralVerdict Verdict, double Value, ExpressionNode? Closed, ApproximationStatus Status, double ErrorEstimate, ImmutableArray<string> Notes)
{
    public bool IsFinite => Verdict == IntegralVerdict.Finite;

    /// <summary>
    /// True when a resource-limited integral was nevertheless proven finite, by comparison with a power at every improper end, so that only its
    /// value is missing.
    /// </summary>
    public bool ShownFinite { get; init; }

    /// <summary>
    /// True when the finiteness of a piece rests on comparison at its two ends, which says nothing of its inside, so that it holds only when the
    /// search for singular points that cut the pieces was complete.
    /// </summary>
    public bool ByComparison { get; init; }
}

/// <summary>A request the shared integration layer cannot finish, carrying its refusal code.</summary>
internal sealed class FunctionSpaceRefusal(string code, string message) : Exception(message)
{
    public string Code { get; } = code;
}

/// <summary>
/// Splits an expression with piecewise branches, absolute values and signs into smooth pieces, and integrates over them. Breakpoints come from the
/// singularity analyzer (piecewise boundaries and domain edges) and from the real roots of every absolute-value and sign argument, solved by the
/// relation solver. Each piece is then sent to the definite integrator; a closed form is exact only when the integrator proves it. A numerical
/// value is used only for a proper integral of a function continuous on a closed bounded piece, so quadrature never decides convergence.
/// </summary>
internal static class PiecewiseIntegrals
{
    /// <summary>The most pieces one split may produce before it stops as resource-limited.</summary>
    internal const int DefaultMaximumPieces = 256;

    /// <summary>The adaptive quadrature panel limit used when a proper piece has no proven closed form.</summary>
    internal const int DefaultMaximumPanels = 2000;

    private sealed class SplitAt(IReadOnlyList<(ExpressionNode Point, double Value)> points) : Exception("split")
    {
        public IReadOnlyList<(ExpressionNode Point, double Value)> Points { get; } = points;
    }

    internal static double Bound(ExpressionNode? node, double infinity)
    {
        if (node is null) return infinity;
        return NumericalOperations.TryConstant(node, out var value) ? value : throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, "An end of the interval is not a real number.");
    }

    internal static PieceSplit Split(ExpressionNode expression, string variable, ExpressionNode? lower, ExpressionNode? upper, int maximumPieces = DefaultMaximumPieces)
    {
        var lo = Bound(lower, double.NegativeInfinity);
        var hi = Bound(upper, double.PositiveInfinity);
        if (!(lo < hi)) throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, "The interval needs a lower end below the upper end.");
        var notes = new List<string>();
        var complete = true;
        expression = Reciprocals(expression);
        var report = SingularityAnalyzer.Find(expression, variable, new CalculusInterval(lower, upper, false, false));
        if (!report.IsComplete) { complete = false; notes.AddRange(report.Notes); }
        var cuts = Inside(report.Points.Select(p => (p.Point, p.Approximation)), lo, hi);
        var pieces = new List<SmoothPiece>();
        var queue = new Stack<(ExpressionNode? L, ExpressionNode? U, double Lo, double Hi, int Depth)>();
        var edges = new List<(ExpressionNode? Node, double Value)> { (lower, lo) };
        edges.AddRange(cuts.Select(c => ((ExpressionNode?)c.Point, c.Value)));
        edges.Add((upper, hi));
        for (var i = edges.Count - 2; i >= 0; i--) queue.Push((edges[i].Node, edges[i + 1].Node, edges[i].Value, edges[i + 1].Value, 0));
        while (queue.Count > 0)
        {
            var (l, u, a, b, depth) = queue.Pop();
            if (pieces.Count + queue.Count >= maximumPieces)
                throw new FunctionSpaceRefusal(FunctionSpaceCodes.ResourceLimited, string.Create(CultureInfo.InvariantCulture, $"The expression needs more than {maximumPieces} smooth pieces on the interval."));
            try
            {
                var context = new PieceContext(variable, l, u, a, b, notes);
                var body = Resolve(expression, context);
                if (!context.Complete) complete = false;
                pieces.Add(new SmoothPiece(l, u, a, b, body));
            }
            catch (SplitAt split)
            {
                if (depth > 12) throw new FunctionSpaceRefusal(FunctionSpaceCodes.ResourceLimited, "The breakpoints of the expression are nested too deeply to separate.");
                var inner = new List<(ExpressionNode? Node, double Value)> { (l, a) };
                inner.AddRange(split.Points.Select(p => ((ExpressionNode?)p.Point, p.Value)));
                inner.Add((u, b));
                for (var i = inner.Count - 2; i >= 0; i--) queue.Push((inner[i].Node, inner[i + 1].Node, inner[i].Value, inner[i + 1].Value, depth + 1));
            }
        }
        return new([.. pieces], complete, [.. notes.Distinct(StringComparer.Ordinal)]) { SingularitiesFound = report.IsComplete };
    }

    private static List<(ExpressionNode Point, double Value)> Inside(IEnumerable<(ExpressionNode Point, double Value)> points, double lo, double hi)
    {
        var scale = Math.Max(1, Math.Max(double.IsFinite(lo) ? Math.Abs(lo) : 0, double.IsFinite(hi) ? Math.Abs(hi) : 0));
        var kept = new List<(ExpressionNode Point, double Value)>();
        foreach (var p in points.OrderBy(static p => p.Value))
        {
            if (!(p.Value > lo + 1e-13 * scale && p.Value < hi - 1e-13 * scale)) continue;
            if (kept.Count > 0 && Math.Abs(kept[^1].Value - p.Value) <= 1e-13 * scale) continue;
            kept.Add(p);
        }
        return kept;
    }

    private sealed class PieceContext(string variable, ExpressionNode? lower, ExpressionNode? upper, double lo, double hi, List<string> notes)
    {
        public string Variable { get; } = variable;
        public ExpressionNode? Lower { get; } = lower;
        public ExpressionNode? Upper { get; } = upper;
        public double Lo { get; } = lo;
        public double Hi { get; } = hi;
        public List<string> Notes { get; } = notes;
        public bool Complete { get; set; } = true;

        /// <summary>A rational point strictly inside the piece, so that piecewise conditions can be decided exactly there.</summary>
        public Rational Sample { get; } = SampleOf(lo, hi);
        public double SampleValue => Sample.ToDouble();
    }

    internal static Rational SampleOf(double lo, double hi)
    {
        double point;
        if (double.IsNegativeInfinity(lo) && double.IsPositiveInfinity(hi)) point = 0.37;
        else if (double.IsNegativeInfinity(lo)) point = hi - 1.37;
        else if (double.IsPositiveInfinity(hi)) point = lo + 1.37;
        else point = lo + (hi - lo) * 0.4142135623730951;
        var denominator = BigInteger.Pow(2, 40);
        var width = double.IsFinite(hi - lo) ? hi - lo : 1;
        if (width < 1e-9) denominator = BigInteger.Pow(2, 60);
        var numerator = new BigInteger(Math.Round(point * (double)denominator));
        return new Rational(numerator, denominator);
    }

    /// <summary>
    /// sech u, csch u and coth u written as 1/cosh u, 1/sinh u and cosh u/sinh u, the same functions in the forms the root finder, the limit
    /// evaluator and the integrator know.
    /// </summary>
    internal static ExpressionNode Reciprocals(ExpressionNode node) => SymbolicTraversal.Replace(node, part => part switch
    {
        FunctionExpression { Name: "sech", Arguments.Length: 1 } f => Ex.Div(Ex.Int(1), Ex.Fn("cosh", Reciprocals(f.Arguments[0]))),
        FunctionExpression { Name: "csch", Arguments.Length: 1 } f => Ex.Div(Ex.Int(1), Ex.Fn("sinh", Reciprocals(f.Arguments[0]))),
        FunctionExpression { Name: "coth", Arguments.Length: 1 } f => Ex.Div(Ex.Fn("cosh", Reciprocals(f.Arguments[0])), Ex.Fn("sinh", Reciprocals(f.Arguments[0]))),
        _ => null,
    });

    /// <summary>
    /// The same function with every product sinh(u)^a·cosh(u)^b, for a whole a ≥ 1 and a + b ≤ 0, written as tanh(u)^a·cosh(u)^(a+b). The two
    /// agree wherever the first is defined, since cosh u > 0, and the second stays finite in floating point far out, where sinh and cosh both
    /// overflow and their quotient would be ∞/∞. Factors of cosh(u) are combined, since they never vanish; factors of sinh(u) are combined only
    /// when every one has a positive whole exponent, so no 0/0 is cancelled.
    /// </summary>
    internal static ExpressionNode HyperbolicRatios(ExpressionNode node) => SymbolicTraversal.Replace(node, part =>
        part is BinaryExpression { Operator: "*" or "/" or "^" } or UnaryExpression { Operator: "-" } ? RatioOfHyperbolics(part) : null);

    private static ExpressionNode? RatioOfHyperbolics(ExpressionNode cluster)
    {
        var negative = false;
        var factors = new List<(ExpressionNode Base, Rational Exponent)>();
        if (!PowerFactors(cluster, Rational.One, factors, ref negative, static _ => false)) return null;
        var argument = factors
            .Where(f => f.Base is FunctionExpression { Name: "sinh", Arguments.Length: 1 } && f.Exponent > Rational.Zero && f.Exponent.Denominator.IsOne)
            .Select(f => ((FunctionExpression)f.Base).Arguments[0])
            .FirstOrDefault(u => !factors.Any(f => f.Base is FunctionExpression { Name: "sinh", Arguments.Length: 1 } s && s.Arguments[0].CanonicalForm == u.CanonicalForm
                && !(f.Exponent > Rational.Zero && f.Exponent.Denominator.IsOne)));
        if (argument is null) return null;
        bool Is(ExpressionNode b, string name) => b is FunctionExpression { Arguments.Length: 1 } f && f.Name == name && f.Arguments[0].CanonicalForm == argument.CanonicalForm;
        var a = factors.Where(f => Is(f.Base, "sinh")).Aggregate(Rational.Zero, (sum, f) => sum + f.Exponent);
        var b = factors.Where(f => Is(f.Base, "cosh")).Aggregate(Rational.Zero, (sum, f) => sum + f.Exponent);
        if (a + b > Rational.Zero) return null;
        var kept = factors.Where(f => !Is(f.Base, "sinh") && !Is(f.Base, "cosh")).Select(f => (HyperbolicRatios(f.Base), f.Exponent)).ToList();
        var u = HyperbolicRatios(argument);
        kept.Add((Ex.Fn("tanh", u), a));
        if (a + b != Rational.Zero) kept.Add((Ex.Fn("cosh", u), a + b));
        var numerator = new List<ExpressionNode>();
        var denominator = new List<ExpressionNode>();
        foreach (var (factor, r) in kept)
        {
            var magnitude = r < Rational.Zero ? -r : r;
            var power = magnitude == Rational.One ? factor : Ex.Pow(factor, Ex.Rat(magnitude));
            (r < Rational.Zero ? denominator : numerator).Add(power);
        }
        ExpressionNode Product(List<ExpressionNode> parts) => parts.Count == 0 ? Ex.Int(1) : parts.Skip(1).Aggregate(parts[0], (left, right) => new BinaryExpression("*", left, right));
        var rebuilt = denominator.Count == 0 ? Product(numerator) : new BinaryExpression("/", Product(numerator), Product(denominator));
        return negative ? new UnaryExpression("-", rebuilt) : rebuilt;
    }

    /// <summary>Rewrites children first, so every absolute value, sign and power is seen with an argument that is already one smooth formula.</summary>
    private static ExpressionNode Resolve(ExpressionNode node, PieceContext context)
    {
        if (node is PiecewiseExpression piecewise) return Resolve(Branch(piecewise, context), context);
        if (node.Children.IsDefaultOrEmpty) return node;
        var children = node.Children.Select(child => Resolve(child, context)).ToImmutableArray();
        var rebuilt = SymbolicTraversal.Rebuild(node, children);
        switch (rebuilt)
        {
            // A sign that is not known on the whole piece leaves the function in place rather than reading it from one point.
            case FunctionExpression { Name: "abs", Arguments.Length: 1 } abs when Ex.Mentions(abs.Arguments[0], context.Variable):
                return SignOf(abs.Arguments[0], context) switch { > 0 => abs.Arguments[0], < 0 => Ex.Neg(abs.Arguments[0]), _ => rebuilt };
            case FunctionExpression { Name: "sign", Arguments.Length: 1 } sign when Ex.Mentions(sign.Arguments[0], context.Variable):
                return SignOf(sign.Arguments[0], context) switch { > 0 => Ex.Int(1), < 0 => Ex.Int(-1), _ => rebuilt };
            case FunctionExpression { Name: "hside", Arguments.Length: 1 } heaviside when Ex.Mentions(heaviside.Arguments[0], context.Variable):
                return SignOf(heaviside.Arguments[0], context) switch { > 0 => Ex.Int(1), < 0 => Ex.Int(0), _ => rebuilt };
            case FunctionExpression { Name: "floor" or "ceil" or "ceiling", Arguments.Length: 1 } step when Ex.Mentions(step.Arguments[0], context.Variable)
                && RPoly.TryParse(step.Arguments[0], context.Variable, out var affine) && affine.Degree <= 1:
                return Ex.Rat(WholeStep(step.Name != "floor", affine, step, context));
            case BinaryExpression { Operator: "^" } power when !Ex.Mentions(power.Right, context.Variable) && Ex.TryRational(power.Right, out var outer):
                return Flatten(power.Left, outer, context) ?? rebuilt;
            default:
                return rebuilt;
        }
    }

    private static ExpressionNode Branch(PiecewiseExpression piecewise, PieceContext context)
    {
        foreach (var branch in piecewise.Branches)
        {
            var set = DoubleFunction.ConditionSet(branch.Condition, context.Variable);
            if (set is null)
                throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, "A piecewise condition could not be turned into intervals of " + context.Variable + ": " + branch.Condition.CanonicalForm);
            if (set.Contains(context.Sample)) return branch.Value;
        }
        return piecewise.Otherwise ?? throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument,
            "The piecewise expression has no branch for part of the interval and no otherwise value, so the function is not defined there.");
    }

    /// <summary>
    /// The sign of a smooth expression on the piece. Its roots inside the piece become new breakpoints; when the root search is not proven
    /// complete the sign is not known, 0 is returned and the split is marked incomplete.
    /// </summary>
    private static int SignOf(ExpressionNode argument, PieceContext context)
    {
        var found = new List<(ExpressionNode Point, double Value)>();
        var known = true;
        foreach (var factor in SignFactors(argument, context.Variable).DistinctBy(static f => f.CanonicalForm))
        {
            var (roots, complete, rootNotes) = SingularityAnalyzer.RootsOf(factor, context.Variable, new CalculusInterval(context.Lower, context.Upper, false, false));
            if (!complete) { context.Complete = false; context.Notes.AddRange(rootNotes); known = false; }
            found.AddRange(roots.Select(r => (r.Point, r.Approximation)));
        }
        var inside = Inside(found, context.Lo, context.Hi);
        if (inside.Count > 0) throw new SplitAt(inside);
        if (!known) return 0;
        if (!DoubleFunction.TryCompile(argument, context.Variable, out var f, out var diagnostic))
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, "The expression could not be evaluated as a real function: " + diagnostic);
        var value = f(context.SampleValue);
        if (!double.IsFinite(value) || value == 0)
        {
            context.Complete = false;
            context.Notes.Add("The sign of " + argument.CanonicalForm + " could not be read at a sample point.");
            return 0;
        }
        return value > 0 ? 1 : -1;
    }

    /// <summary>
    /// floor(k·x + c) or ceil(k·x + c) with k and c rational, on the piece. It is constant between the points x = (n − c)/k where the argument is
    /// a whole number n, so those inside the piece become new breakpoints, and between them the value is read exactly at the rational sample point.
    /// On an unbounded piece there are infinitely many such points, which no finite split can hold.
    /// </summary>
    private static Rational WholeStep(bool ceiling, RPoly affine, ExpressionNode step, PieceContext context)
    {
        Rational k = affine[1], c = affine[0];
        if (k != Rational.Zero)
        {
            if (!double.IsFinite(context.Lo) || !double.IsFinite(context.Hi))
                throw new FunctionSpaceRefusal(FunctionSpaceCodes.UnsupportedDomain,
                    $"{step.CanonicalForm} has infinitely many steps on an unbounded interval; a step function is split into pieces only on a bounded interval.");
            double slope = k.ToDouble(), offset = c.ToDouble();
            var (atLo, atHi) = (slope * context.Lo + offset, slope * context.Hi + offset);
            var (first, last) = (Math.Ceiling(Math.Min(atLo, atHi)) - 1, Math.Floor(Math.Max(atLo, atHi)) + 1);
            if (last - first > DefaultMaximumPieces)
                throw new FunctionSpaceRefusal(FunctionSpaceCodes.ResourceLimited,
                    string.Create(CultureInfo.InvariantCulture, $"{step.CanonicalForm} has more than {DefaultMaximumPieces} steps on the interval."));
            var points = new List<(ExpressionNode Point, double Value)>();
            for (var n = first; n <= last; n++)
            {
                var point = (new Rational(new BigInteger(n), BigInteger.One) - c) / k;
                points.Add((Ex.Rat(point), point.ToDouble()));
            }
            var inside = Inside(points, context.Lo, context.Hi);
            if (inside.Count > 0) throw new SplitAt(inside);
        }
        var value = k * context.Sample + c;
        var floor = BigInteger.Divide(value.Numerator, value.Denominator);
        if (floor * value.Denominator > value.Numerator) floor -= 1;
        var whole = new Rational(floor, BigInteger.One);
        return ceiling && whole != value ? whole + Rational.One : whole;
    }

    /// <summary>
    /// The factors whose zeros or poles are the only places a product can change sign: a product or quotient splits into its parts, a rational
    /// power into its base, and an exponential never changes sign.
    /// </summary>
    private static IEnumerable<ExpressionNode> SignFactors(ExpressionNode node, string variable)
    {
        if (!Ex.Mentions(node, variable)) return [];
        return node switch
        {
            BinaryExpression { Operator: "*" or "/" } b => SignFactors(b.Left, variable).Concat(SignFactors(b.Right, variable)),
            UnaryExpression { Operator: "-" } u => SignFactors(u.Operand, variable),
            BinaryExpression { Operator: "^" } p when !Ex.Mentions(p.Right, variable) && Ex.TryRational(p.Right, out var r) && r != Rational.Zero => SignFactors(p.Left, variable),
            FunctionExpression { Name: "exp" } => [],
            FunctionExpression { Name: "sqrt", Arguments.Length: 1 } f => SignFactors(f.Arguments[0], variable),
            _ => [node],
        };
    }

    /// <summary>(b^r)^s is b^(r·s) where b is positive, and (−u)^s and |u|^s are u^s for an even whole s. Other powers are left alone.</summary>
    private static ExpressionNode? Flatten(ExpressionNode @base, Rational outer, PieceContext context)
    {
        // An absolute value left in place because its sign is not known: |u|^n is u^n for an even whole n and real u.
        if (outer.Denominator.IsOne && outer.Numerator.IsEven && @base is FunctionExpression { Name: "abs", Arguments.Length: 1 } magnitude)
            return Ex.Pow(magnitude.Arguments[0], Ex.Rat(outer));
        if (outer.Denominator.IsOne && outer.Numerator.IsEven && @base is UnaryExpression { Operator: "-" } negated)
            return Ex.Pow(negated.Operand, Ex.Rat(outer));
        if (@base is BinaryExpression { Operator: "^" } inner && !Ex.Mentions(inner.Right, context.Variable) && Ex.TryRational(inner.Right, out var r)
            && Ex.Mentions(inner.Left, context.Variable) && SignOf(inner.Left, context) > 0)
            return Ex.Pow(inner.Left, Ex.Rat(r * outer));
        return null;
    }

    /// <summary>
    /// Integrates an expression over [lower, upper] piece by piece. Divergence is reported only when the definite integrator proves it on a piece;
    /// an integral it cannot decide on an improper piece stays undecided.
    /// </summary>
    internal static PiecewiseIntegral Integrate(ExpressionNode expression, string variable, ExpressionNode? lower, ExpressionNode? upper,
        int maximumPieces = DefaultMaximumPieces, int maximumPanels = DefaultMaximumPanels, bool nonNegative = false)
    {
        var split = Split(expression, variable, lower, upper, maximumPieces);
        return Integrate(split, variable, maximumPanels, nonNegative: nonNegative);
    }

    /// <param name="absolutelyConvergent">
    /// Set when the integral is already known to converge absolutely (for instance by Cauchy–Schwarz); an improper piece without a closed form is
    /// then integrated by double-exponential quadrature instead of being left undecided.
    /// </param>
    /// <param name="absoluteTolerance">
    /// An absolute error target for adaptive quadrature on each piece, for an integral whose value may be far smaller than the integrand, such as a
    /// late expansion coefficient; 0 keeps the purely relative target.
    /// </param>
    /// <param name="nonNegative">
    /// Set when the integrand is known to be non-negative, such as |f|^p·w; an improper piece without a closed form is then decided by
    /// <see cref="PowerComparison"/> at its ends before it is left undecided.
    /// </param>
    internal static PiecewiseIntegral Integrate(PieceSplit split, string variable, int maximumPanels = DefaultMaximumPanels, bool absolutelyConvergent = false,
        double absoluteTolerance = 0, bool nonNegative = false)
    {
        var notes = new List<string>(split.Notes);
        var statuses = new List<ApproximationStatus>();
        if (!split.Complete) statuses.Add(ApproximationStatus.Estimate);
        var total = 0.0;
        var error = 0.0;
        ExpressionNode? closed = Ex.Int(0);
        var infinite = false;
        string? undecided = null;
        string? limited = null;
        var limitedShownFinite = true;
        foreach (var piece in split.Pieces)
        {
            var part = OnPiece(piece, variable, maximumPanels, absolutelyConvergent, absoluteTolerance, nonNegative);
            notes.AddRange(part.Notes);
            // A singular point the incomplete search missed may lie inside the piece, where comparison at the ends does not look.
            if (!split.SingularitiesFound && part.ByComparison && part.Verdict is IntegralVerdict.Finite or IntegralVerdict.ResourceLimited)
            {
                const string inside = "The integrand was compared with a power only at the ends of a piece, and the search for singular points inside the interval was not complete, so the integral is not shown finite.";
                notes.Add(inside);
                undecided ??= inside;
                continue;
            }
            switch (part.Verdict)
            {
                case IntegralVerdict.PositiveInfinity: infinite = true; break;
                case IntegralVerdict.Undecided: undecided ??= part.Notes.LastOrDefault() ?? "An integral on one piece was not decided."; break;
                case IntegralVerdict.ResourceLimited:
                    limited ??= part.Notes.LastOrDefault() ?? "A numerical integral did not finish.";
                    limitedShownFinite &= part.ShownFinite;
                    break;
                default:
                    total += part.Value;
                    error += part.ErrorEstimate;
                    statuses.Add(part.Status);
                    closed = closed is not null && part.Closed is not null ? Ex.Add(closed, part.Closed) : null;
                    break;
            }
        }
        var distinct = notes.Distinct(StringComparer.Ordinal).ToImmutableArray();
        if (infinite) return new(IntegralVerdict.PositiveInfinity, double.PositiveInfinity, null, ApproximationStatus.Exact, 0, distinct);
        if (undecided is not null) return new(IntegralVerdict.Undecided, double.NaN, null, ApproximationStatus.Unverified, 0, distinct);
        if (limited is not null) return new(IntegralVerdict.ResourceLimited, total, null, ApproximationStatus.ResourceLimited, error, distinct) { ShownFinite = limitedShownFinite };
        var status = ApproximationStatuses.Weakest(statuses.Count == 0 ? [ApproximationStatus.Exact] : statuses);
        if (closed is not null) closed = Ex.SimplifyKeeping(closed, []);
        return new(IntegralVerdict.Finite, total, closed, status, error, distinct);
    }

    /// <summary>
    /// One smooth piece. A proven closed form is exact. A closed form checked only at sample points is cross-checked by quadrature on a proper
    /// piece and labelled numerical. Without a closed form, a proper piece is integrated numerically; an improper one is undecided, unless the
    /// integrand is non-negative and the comparison with a power decides both ends.
    /// </summary>
    internal static PiecewiseIntegral OnPiece(SmoothPiece piece, string variable, int maximumPanels = DefaultMaximumPanels, bool absolutelyConvergent = false,
        double absoluteTolerance = 0, bool nonNegative = false)
    {
        var first = OnPieceOnce(piece, variable, maximumPanels, absolutelyConvergent, absoluteTolerance);
        if (first.Verdict != IntegralVerdict.Undecided) return first;
        // The integrator does not classify an endpoint of b^(p/q) with q odd; on a piece where b > 0 the same function is √b^(2p/q).
        var rewritten = EvenRoots(piece.Body, variable, piece);
        var second = rewritten.CanonicalForm == piece.Body.CanonicalForm ? first
            : OnPieceOnce(piece with { Body = rewritten }, variable, maximumPanels, absolutelyConvergent, absoluteTolerance);
        if (second.Verdict != IntegralVerdict.Undecided) return second;
        // A product such as √b·(x·√b)/√b leaves the limit evaluator a vanishing factor times a divergent one at a root of b. On a piece
        // where b > 0 the powers of b combine into one, so the integrand reaches the integrator without that cancellation.
        var collected = CollectPowers(piece.Body, variable, piece);
        var third = collected.CanonicalForm == piece.Body.CanonicalForm ? first
            : OnPieceOnce(piece with { Body = collected }, variable, maximumPanels, absolutelyConvergent, absoluteTolerance);
        if (third.Verdict != IntegralVerdict.Undecided) return third;
        return nonNegative && !IsProper(piece, variable) ? Compared(piece, variable, first) : first;
    }

    /// <summary>
    /// The product with every power of a common base combined: b^r·b^s is b^(r+s), √b is b^(1/2), and an integer power of a product is
    /// distributed over its factors. Powers are combined only where the rule holds on the piece: a fractional power, or √b unfolded, needs b
    /// positive inside the piece, and a cancelling negative power needs b nonzero at the sample point, so 0/0 is never cancelled to 1.
    /// </summary>
    private static ExpressionNode CollectPowers(ExpressionNode body, string variable, SmoothPiece piece)
    {
        var positive = new Dictionary<string, bool>(StringComparer.Ordinal);
        bool Positive(ExpressionNode b)
        {
            if (!Ex.Mentions(b, variable)) return Ex.TryRational(b, out var c) && c > Rational.Zero;
            if (!positive.TryGetValue(b.CanonicalForm, out var known)) positive[b.CanonicalForm] = known = PositiveOn(b, variable, piece);
            return known;
        }
        bool Nonzero(ExpressionNode b)
        {
            if (Ex.TryRational(b, out var c)) return c != Rational.Zero;
            if (!DoubleFunction.TryCompile(b, variable, out var f, out _)) return false;
            var sample = SampleOf(piece.Lo, piece.Hi);
            var value = f(sample.ToDouble());
            return double.IsFinite(value) && value != 0;
        }
        var negative = false;
        var factors = new List<(ExpressionNode Base, Rational Exponent)>();
        if (!PowerFactors(body, Rational.One, factors, ref negative, Positive)) return body;
        var groups = new List<(ExpressionNode Base, List<Rational> Exponents)>();
        foreach (var (b, r) in factors)
        {
            var at = groups.FindIndex(g => g.Base.CanonicalForm == b.CanonicalForm);
            if (at < 0) groups.Add((b, [r])); else groups[at].Exponents.Add(r);
        }
        var numerator = new List<ExpressionNode>();
        var denominator = new List<ExpressionNode>();
        foreach (var (b, exponents) in groups)
        {
            var combinable = exponents.Count == 1
                || (exponents.All(r => r.Denominator.IsOne) || Positive(b)) && (exponents.All(r => r > Rational.Zero) || Nonzero(b));
            foreach (var r in combinable ? [exponents.Aggregate(Rational.Zero, (a, x) => a + x)] : exponents)
            {
                if (r == Rational.Zero) continue;
                var magnitude = r < Rational.Zero ? -r : r;
                var power = magnitude == Rational.One ? b : magnitude == new Rational(1, 2) ? Ex.Fn("sqrt", b) : Ex.Pow(b, Ex.Rat(magnitude));
                (r < Rational.Zero ? denominator : numerator).Add(power);
            }
        }
        ExpressionNode Product(List<ExpressionNode> parts) => parts.Count == 0 ? Ex.Int(1) : parts.Skip(1).Aggregate(parts[0], (a, x) => new BinaryExpression("*", a, x));
        var rebuilt = denominator.Count == 0 ? Product(numerator) : new BinaryExpression("/", Product(numerator), Product(denominator));
        return negative ? new UnaryExpression("-", rebuilt) : rebuilt;
    }

    /// <summary>The factors of a product, quotient or power with their exponents; false when an exponent is not an exact rational.</summary>
    private static bool PowerFactors(ExpressionNode node, Rational exponent, List<(ExpressionNode Base, Rational Exponent)> factors, ref bool negative,
        Func<ExpressionNode, bool> positive)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "*" } product:
                return PowerFactors(product.Left, exponent, factors, ref negative, positive) && PowerFactors(product.Right, exponent, factors, ref negative, positive);
            case BinaryExpression { Operator: "/" } quotient:
                return PowerFactors(quotient.Left, exponent, factors, ref negative, positive) && PowerFactors(quotient.Right, -exponent, factors, ref negative, positive);
            case UnaryExpression { Operator: "-" } minus when exponent.Denominator.IsOne:
                if (!exponent.Numerator.IsEven) negative = !negative;
                return PowerFactors(minus.Operand, exponent, factors, ref negative, positive);
            case BinaryExpression { Operator: "^" } power when Ex.TryRational(power.Right, out var r):
                // Only an integer power distributes over a product without a sign condition on its factors; a power of √b is a power of b
                // where b is positive, which the √ case decides.
                if (r.Denominator.IsOne && power.Left is BinaryExpression { Operator: "*" or "/" } or UnaryExpression { Operator: "-" }
                    || power.Left is FunctionExpression { Name: "sqrt", Arguments.Length: 1 })
                    return PowerFactors(power.Left, exponent * r, factors, ref negative, positive);
                factors.Add((power.Left, exponent * r));
                return true;
            case FunctionExpression { Name: "sqrt", Arguments.Length: 1 } root when positive(root.Arguments[0]):
                factors.Add((root.Arguments[0], exponent * new Rational(1, 2)));
                return true;
            default:
                factors.Add((node, exponent));
                return true;
        }
    }

    /// <summary>An improper piece of a non-negative integrand with no closed form, decided by comparison with a power at each end.</summary>
    private static PiecewiseIntegral Compared(SmoothPiece piece, string variable, PiecewiseIntegral undecided)
    {
        var lower = PowerComparison.AtEnd(piece.Body, variable, piece, lowerEnd: true);
        var upper = PowerComparison.AtEnd(piece.Body, variable, piece, lowerEnd: false);
        // An end the comparison leaves undecided because of an oscillating factor may still diverge through averaging over its periods.
        if (lower.Verdict == TailVerdict.Undecided && OscillationAveraging.AtEnd(piece.Body, variable, piece, lowerEnd: true) is { } averagedLower) lower = averagedLower;
        if (upper.Verdict == TailVerdict.Undecided && OscillationAveraging.AtEnd(piece.Body, variable, piece, lowerEnd: false) is { } averagedUpper) upper = averagedUpper;
        foreach (var end in new[] { lower, upper })
            if (end.Verdict == TailVerdict.Diverges)
                return new(IntegralVerdict.PositiveInfinity, double.PositiveInfinity, null, ApproximationStatus.Exact, 0,
                    [end.Note, "The integral on (" + Show(piece) + ") diverges to positive infinity."]);
        if (lower.Verdict != TailVerdict.Converges || upper.Verdict != TailVerdict.Converges)
            return undecided with { Notes = [.. undecided.Notes, lower.Verdict == TailVerdict.Converges ? upper.Note : lower.Note] };
        var value = DoubleExponential(piece, variable, requireVerified: true);
        // Both ends converge, so the integral is finite even when the quadrature does not finish; an unfinished value is resource-limited.
        if (value.Verdict == IntegralVerdict.Undecided)
            value = new(IntegralVerdict.ResourceLimited, double.NaN, null, ApproximationStatus.ResourceLimited, 0, value.Notes);
        return value with { Notes = [lower.Note, upper.Note, .. value.Notes], ShownFinite = value.Verdict == IntegralVerdict.ResourceLimited, ByComparison = true };
    }

    private static ExpressionNode EvenRoots(ExpressionNode body, string variable, SmoothPiece piece) => SymbolicTraversal.Replace(body, node =>
    {
        if (node is not BinaryExpression { Operator: "^" } power || Ex.Mentions(power.Right, variable) || !Ex.TryRational(power.Right, out var r)
            || r.Denominator.IsOne || r.Denominator.IsEven || !Ex.Mentions(power.Left, variable) || !PositiveOn(power.Left, variable, piece)) return null;
        return Ex.Pow(Ex.Fn("sqrt", EvenRoots(power.Left, variable, piece)), Ex.Rat(r * new Rational(2, 1)));
    });

    /// <summary>True when b has no root inside the piece by a complete search and is positive at the sample point.</summary>
    private static bool PositiveOn(ExpressionNode b, string variable, SmoothPiece piece)
    {
        var (roots, complete, _) = SingularityAnalyzer.RootsOf(b, variable, new CalculusInterval(piece.Lower, piece.Upper, false, false));
        if (!complete || Inside(roots.Select(x => (x.Point, x.Approximation)), piece.Lo, piece.Hi).Count > 0) return false;
        if (!DoubleFunction.TryCompile(b, variable, out var f, out _)) return false;
        var sample = SampleOf(piece.Lo, piece.Hi);
        return f(sample.ToDouble()) > 0;
    }

    private static PiecewiseIntegral OnPieceOnce(SmoothPiece piece, string variable, int maximumPanels, bool absolutelyConvergent, double absoluteTolerance)
    {
        DefiniteIntegralResult? result = null;
        var failure = "no rule applied.";
        try { result = DefiniteIntegrator.Integrate(new DefiniteIntegralRequest(piece.Body, variable, piece.Lower, piece.Upper, allowImproper: true)); }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            failure = exception.Message;
        }
        if (result is not null)
        {
            if (result.Convergence == IntegralConvergence.DivergesToPositiveInfinity)
                return new(IntegralVerdict.PositiveInfinity, double.PositiveInfinity, null, ApproximationStatus.Exact, 0, ["The integral on (" + Show(piece) + ") diverges to positive infinity."]);
            if (result.ExactValue is { } exact && NumericalOperations.TryConstant(exact, out var value))
            {
                if (result.IsProven) return new(IntegralVerdict.Finite, value, exact, ApproximationStatus.Exact, 0, []);
                var note = "On (" + Show(piece) + ") the antiderivative was checked at sample points only, so the closed form is not proven.";
                if (IsProper(piece, variable) && Numeric(piece, variable, maximumPanels, absoluteTolerance) is { Verdict: IntegralVerdict.Finite } check)
                {
                    var agree = Math.Abs(check.Value - value) <= 1e-8 * Math.Max(1, Math.Abs(value));
                    if (!agree)
                        return check with { Notes = [note, "The sampled closed form disagreed with quadrature, so the quadrature value is used."] };
                    return new(IntegralVerdict.Finite, value, exact, ApproximationStatus.Numerical, check.ErrorEstimate, [note + " Quadrature agrees with it."]);
                }
                if (result.Convergence == IntegralConvergence.Convergent && DoubleExponential(piece, variable) is { Verdict: IntegralVerdict.Finite } improper)
                {
                    // At a singular end the integrand is evaluated where its own formula cancels, as 1 - x² does near x = ±1, so the
                    // quadrature can be off by far more than its error estimate. A sampled closed form within ImproperAgreement of it
                    // is the more accurate value; the gap is reported as its error.
                    var gap = Math.Abs(improper.Value - value);
                    if (gap > ImproperAgreement * Math.Max(1, Math.Abs(value)))
                        return improper with { Notes = [note, "The sampled closed form disagreed with double-exponential quadrature, so the quadrature value is used."] };
                    return new(IntegralVerdict.Finite, value, exact, ApproximationStatus.Numerical, Math.Max(gap, improper.ErrorEstimate), [note + " Double-exponential quadrature agrees with it."]);
                }
                return new(IntegralVerdict.Finite, value, exact, ApproximationStatus.Numerical, 0, [note]);
            }
            if (result.Convergence is IntegralConvergence.DivergesToNegativeInfinity or IntegralConvergence.Divergent or IntegralConvergence.Oscillatory)
                return Undecided("The integral on (" + Show(piece) + ") does not converge.");
        }
        if (IsProper(piece, variable)) return Numeric(piece, variable, maximumPanels, absoluteTolerance);
        if (absolutelyConvergent) return DoubleExponential(piece, variable);
        return Undecided("The integral on (" + Show(piece) + ") was not decided: " + (result?.Diagnostic ?? failure));
    }

    /// <summary>
    /// The relative gap within which double-exponential quadrature on an improper piece confirms a sampled closed form. Endpoint
    /// cancellation limits that quadrature to about seven digits for weights such as 1/√(1 − x²).
    /// </summary>
    private const double ImproperAgreement = 1e-6;

    private static PiecewiseIntegral Undecided(string note) => new(IntegralVerdict.Undecided, double.NaN, null, ApproximationStatus.Unverified, 0, [note]);

    internal static string Show(SmoothPiece piece)
        => (piece.Lower is null ? "-∞" : Ui.ReadableMathFormatter.Format(piece.Lower)) + ", " + (piece.Upper is null ? "∞" : Ui.ReadableMathFormatter.Format(piece.Upper));

    /// <summary>A piece is proper when it is bounded and the body has no singular point anywhere on the closed piece, by a complete search.</summary>
    internal static bool IsProper(SmoothPiece piece, string variable)
    {
        if (!piece.IsBounded) return false;
        var report = SingularityAnalyzer.Find(piece.Body, variable, new CalculusInterval(piece.Lower, piece.Upper, true, true));
        if (!report.IsComplete) return false;
        var scale = Math.Max(1, Math.Max(Math.Abs(piece.Lo), Math.Abs(piece.Hi)));
        if (report.Points.Any(p => p.Approximation >= piece.Lo - 1e-12 * scale && p.Approximation <= piece.Hi + 1e-12 * scale)) return false;
        if (!DoubleFunction.TryCompile(piece.Body, variable, out var f, out _)) return false;
        return double.IsFinite(f(piece.Lo)) && double.IsFinite(f(piece.Hi)) && double.IsFinite(f(0.5 * (piece.Lo + piece.Hi)));
    }

    /// <summary>Double-exponential quadrature for an integral already known to converge; it handles endpoint singularities and infinite ends.</summary>
    internal static PiecewiseIntegral DoubleExponential(SmoothPiece piece, string variable, bool requireVerified = false)
    {
        var body = HyperbolicRatios(piece.Body);
        if (!DoubleFunction.TryCompile(body, variable, out var direct, out var diagnostic))
            return Undecided("The integrand could not be evaluated numerically: " + diagnostic);
        // Far out on an infinite piece a factor can overflow while another underflows, as cosh x and sech x do past x ≈ 710, and their product
        // is then 0·∞ in double precision; there the integrand is found as a sign and a logarithm instead.
        var f = WideRangeFunction.WithFallback(direct, body, variable);
        var q = QuadratureRules.DoubleExponential(f, piece.Lo, piece.Hi);
        if (q.IsRefused || !double.IsFinite(q.Value))
            return new(IntegralVerdict.ResourceLimited, q.Value, null, ApproximationStatus.ResourceLimited, q.ErrorEstimate, ["Double-exponential quadrature on (" + Show(piece) + ") did not finish: " + q.Message]);
        // The rule marks a value unverified when its terms at an end do not die away: the integrand there decays too slowly for the abscissas
        // double precision can reach, as 1/(x log² x) does at 0, or its formula cancels near the end, as log x does near 1, and the level-to-level
        // change is then no measure of the error. A piece whose finiteness was decided only by comparison has no closed form to check such a
        // value against, so there it is not reported. The mark also comes from an integrand that is 0/0 at an end with a bounded limit, where
        // the value is good, so elsewhere the value is kept.
        if (requireVerified && q.Status == ApproximationStatus.Unverified)
            return Undecided("Double-exponential quadrature on (" + Show(piece) + ") gave no reliable value: " + q.Message);
        return new(IntegralVerdict.Finite, q.Value, null, ApproximationStatus.Estimate, q.ErrorEstimate,
            [string.Create(CultureInfo.InvariantCulture, $"On ({Show(piece)}) the integral converges absolutely but has no proven closed form, so double-exponential quadrature was used (error estimate {q.ErrorEstimate:G3}).")]);
    }

    internal static PiecewiseIntegral Numeric(SmoothPiece piece, string variable, int maximumPanels, double absoluteTolerance = 0)
    {
        if (!DoubleFunction.TryCompile(piece.Body, variable, out var f, out var diagnostic))
            return Undecided("The integrand could not be evaluated numerically: " + diagnostic);
        var q = QuadratureRules.Adaptive(f, piece.Lo, piece.Hi, absoluteTolerance: absoluteTolerance, maximumPanels: maximumPanels);
        if (q.Status == ApproximationStatus.ResourceLimited || (q.IsRefused && q.Refusal == "resource-limited"))
            return new(IntegralVerdict.ResourceLimited, q.Value, null, ApproximationStatus.ResourceLimited, q.ErrorEstimate,
                [string.Create(CultureInfo.InvariantCulture, $"Adaptive quadrature on ({Show(piece)}) reached its limit of {maximumPanels} panels.")]);
        if (q.IsRefused || !double.IsFinite(q.Value)) return Undecided("Quadrature on (" + Show(piece) + ") was refused: " + q.Message);
        return new(IntegralVerdict.Finite, q.Value, null, ApproximationStatus.Estimate, q.ErrorEstimate,
            [string.Create(CultureInfo.InvariantCulture, $"On ({Show(piece)}) no proven closed form was found, so adaptive Gauss–Kronrod quadrature was used (error estimate {q.ErrorEstimate:G3}).")]);
    }
}
