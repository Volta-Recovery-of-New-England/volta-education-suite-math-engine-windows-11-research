using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;
using Ex = VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.Optimization.Convex;

/// <summary>
/// The exact conjugate of a function of one variable on an interval, with what was proven along the way. <see cref="Answer"/> is the conjugate on the
/// whole line as an ordered piecewise expression (the first true condition applies), with +∞ written as infinity. <see cref="Interior"/> is the formula
/// p x(p) − f(x(p)) on the open interval of slopes <see cref="Slopes"/>.
/// </summary>
internal sealed record ConjugateOutcome(
    VariationsDisposition Disposition, AmpStatus Status, ExpressionNode? Answer, ExpressionNode? Interior, VariableRange? Slopes,
    IReadOnlyList<VariationsCondition> Conditions, string Detail, IReadOnlyList<string> Notes);

/// <summary>
/// f*(p) = sup over x of (p x − f(x)) for f convex on an interval I, proven convex by <see cref="Convexity"/> first. Then p x − f(x) is concave, so a
/// stationary point x(p) with f′(x(p)) = p inside I is the maximiser. f′ is nondecreasing, so its limits s₋ and s₊ at the ends of I bound the slopes
/// with an interior maximiser; the inverse of p = f′(x) comes from the equation solver and is checked by substitution and by a sign proof that it stays
/// inside I. Beyond a slope limit at an infinite end, p x − f(x) grows without bound, so f* = +∞; at the slope limit itself f* is the limit of
/// s x − f(x) there. Beyond a slope limit at a finite end c, the supremum is approached at c, so f*(p) = p c − f(c), finite and affine in p. The
/// involution f** = f is claimed only for a closed f (Fenchel–Moreau): at each finite end, either the end is in I or f → +∞ there. It is then checked by
/// a round trip, conjugating the finite formula again on the open interval of slopes.
/// </summary>
internal static class ConvexConjugate
{
    private static readonly ExpressionNode Infinity = new SymbolExpression("infinity");

    private readonly record struct Extended(ExpressionNode? Value, int Infinite)
    {
        internal bool IsFinite => Infinite == 0;
        internal Rational? Rational => IsFinite && Ex.TryRational(Value!, out var r) ? r : null;
    }

    internal static ConjugateOutcome Exact(ExpressionNode f, string x, string p, VariableRange range) => Exact(f, x, p, range, roundTrip: true);

    private static ConjugateOutcome Exact(ExpressionNode f, string x, string p, VariableRange range, bool roundTrip)
    {
        var domain = ConvexDomain.Box([range]);
        var (report, refusal) = Convexity.Certify(f, domain);
        if (report is null) throw new VariationsStop(VariationsDisposition.Refused, refusal!);
        var conditions = new List<VariationsCondition> { new("convex", report.Convex.Disposition, report.Convex.Status, report.Convex.Detail) };
        var notes = new List<string> { $"Domain of f: {domain.Text}." };
        if (!report.Convex.IsProven)
            return Unknown(conditions, notes, $"the exact route needs f convex on {domain.Text}, and convexity is {(report.Convex.IsFailed ? "refuted" : "undecided")}: {report.Convex.Detail}");
        var status = report.Convex.Status;
        if (AbsoluteArguments(f, x).Any()) return Kinked(f, x, p, range, status, conditions, notes, roundTrip);

        var differentiator = new CalculusDifferentiator();
        var slope = differentiator.Differentiate(f, x).Expression is { } d ? VariationalAlgebra.Simplify(d) : null;
        if (slope is null) return Unknown(conditions, notes, "f′ was not formed");
        if (Limit(slope, x, range.Lower, lower: true) is not { } low || Limit(slope, x, range.Upper, lower: false) is not { } high)
            return Unknown(conditions, notes, "a limit of f′ at an end of the domain was not decided exactly");
        if (low.IsFinite && low.Rational is null || high.IsFinite && high.Rational is null)
            return Unknown(conditions, notes, "a limit of f′ at an end of the domain is not rational, so the interval of slopes is not formed");
        var slopes = new VariableRange(p, low.Rational, false, high.Rational, false);
        notes.Add($"f′ runs over {slopes.Text} as {x} runs over {range.Text}.");

        var branches = new List<PiecewiseExpression.Branch>();
        if (slopes is { Lower: { } a, Upper: { } b } && a == b)
        {
            // f′ = a is constant, so f = a x + β and p x − f(x) = (p − a) x − β. Below the slope the supremum sits at the lower end, above it at the
            // upper end, and at p = a it is −β everywhere; an infinite end on that side gives +∞.
            var constant = VariationalAlgebra.Simplify(Ex.Sub(Ex.Mul(Ex.Rat(a), Ex.Sym(x)), f));
            if (Ex.Mentions(constant, x) && AffineForm.TryRead(constant, [x]) is { } form && form.Variables.All(v => v != x)) constant = Ex.Rat(form.Constant);
            if (Ex.Mentions(constant, x)) return Unknown(conditions, notes, "f′ is constant but p x − f(x) at that slope is not");
            var ends = new ExpressionNode?[2];
            foreach (var (end, index) in new[] { (range.Lower, 0), (range.Upper, 1) })
            {
                if (end is not { } c) continue;
                if (Limit(f, x, c, lower: index == 0) is not { IsFinite: true } fc) return Unknown(conditions, notes, $"the limit of f at {x} = {ConvexText.Number(c)} was not decided exactly");
                ends[index] = VariationalAlgebra.Display(VariationalAlgebra.Simplify(Ex.Sub(Ex.Mul(Ex.Sym(p), Ex.Rat(c)), fc.Value!)));
            }
            var affine = (ends[0], ends[1]) switch
            {
                ({ } below, var above) => new PiecewiseExpression([new(Relation("<=", p, a), below)], above ?? Infinity),
                (null, { } above) => new PiecewiseExpression([new(Relation("<", p, a), Infinity)], above),
                _ => new PiecewiseExpression([new(Relation("==", p, a), VariationalAlgebra.Display(constant))], Infinity),
            };
            notes.Add("The cases are read in order: the first condition that holds gives the value, and the last value applies otherwise. infinity means +∞, outside the effective domain of f*.");
            if (roundTrip) Involution(f, x, p, range, null, slopes, conditions, notes);
            return new(VariationsDisposition.Proven, status, affine, null, slopes, conditions, "", notes);
        }

        // The interior: invert p = f′(x).
        var (inverse, inverseFailure) = Invert(slope, x, p);
        if (inverse is null) return Unknown(conditions, notes, inverseFailure!);
        var slopeDomain = ConvexDomain.Box([slopes]);
        if (Convexity.Undefined(inverse, slopeDomain) is { } undefinedInverse)
            return Unknown(conditions, notes, $"the inverse {x}(p) = {VariationalAlgebra.Text(inverse)} is not shown to be defined for every slope in {slopes.Text}: {undefinedInverse}");
        foreach (var (end, closed, lower) in new[] { (range.Lower, range.LowerClosed, true), (range.Upper, range.UpperClosed, false) })
        {
            if (end is not { } c) continue;
            var gap = lower ? Ex.Sub(inverse, Ex.Rat(c)) : Ex.Sub(Ex.Rat(c), inverse);
            var inside = SignProver.Prove(gap, slopeDomain, strict: true);
            if (!inside.Proven) return Unknown(conditions, notes, $"the inverse {x}(p) = {VariationalAlgebra.Text(inverse)} is not shown to stay inside {range.Text} for every slope in {slopes.Text}");
            status = AmpStatusRules.Weakest(status, inside.Status);
        }
        var interior = VariationalAlgebra.Simplify(Cancel(Ex.Sub(Ex.Mul(Ex.Sym(p), inverse), Ex.Substitute(f, x, inverse))));
        conditions.Add(new("stationary point", VariationsDisposition.Proven, status,
            $"the inverse {x}(p) = {VariationalAlgebra.Text(inverse)} solves f′({x}) = p, checked by substitution, and lies inside {range.Text} for every p in {slopes.Text}"));

        // Below the slope interval.
        if (low.IsFinite)
        {
            var s = low.Rational!.Value;
            if (range.Lower is { } c)
            {
                if (Limit(f, x, c, lower: true) is not { IsFinite: true } fc) return Unknown(conditions, notes, $"the limit of f at {x} = {ConvexText.Number(c)} was not decided exactly");
                branches.Add(new(Relation("<=", p, s), VariationalAlgebra.Display(VariationalAlgebra.Simplify(Ex.Sub(Ex.Mul(Ex.Sym(p), Ex.Rat(c)), fc.Value!)))));
            }
            else
            {
                branches.Add(new(Relation("<", p, s), Infinity));
                if (Limit(Ex.Sub(Ex.Mul(Ex.Rat(s), Ex.Sym(x)), f), x, null, lower: true) is not { } edge || edge.Infinite < 0)
                    return Unknown(conditions, notes, $"the value at p = {ConvexText.Number(s)}, the limit of {ConvexText.Number(s)} {x} − f({x}) as {x} → −∞, was not decided exactly");
                branches.Add(new(Relation("==", p, s), edge.IsFinite ? VariationalAlgebra.Display(edge.Value!) : Infinity));
            }
        }
        ExpressionNode? otherwise = null;
        if (high.IsFinite)
        {
            var s = high.Rational!.Value;
            branches.Add(new(Relation("<", p, s), VariationalAlgebra.Display(interior)));
            if (range.Upper is { } c)
            {
                if (Limit(f, x, c, lower: false) is not { IsFinite: true } fc) return Unknown(conditions, notes, $"the limit of f at {x} = {ConvexText.Number(c)} was not decided exactly");
                otherwise = VariationalAlgebra.Display(VariationalAlgebra.Simplify(Ex.Sub(Ex.Mul(Ex.Sym(p), Ex.Rat(c)), fc.Value!)));
            }
            else
            {
                if (Limit(Ex.Sub(Ex.Mul(Ex.Rat(s), Ex.Sym(x)), f), x, null, lower: false) is not { } edge || edge.Infinite < 0)
                    return Unknown(conditions, notes, $"the value at p = {ConvexText.Number(s)}, the limit of {ConvexText.Number(s)} {x} − f({x}) as {x} → ∞, was not decided exactly");
                branches.Add(new(Relation("==", p, s), edge.IsFinite ? VariationalAlgebra.Display(edge.Value!) : Infinity));
                otherwise = Infinity;
            }
        }
        else otherwise = VariationalAlgebra.Display(interior);
        ExpressionNode answer = branches.Count == 0 ? otherwise : new PiecewiseExpression(branches, otherwise);
        notes.Add("The cases are read in order: the first condition that holds gives the value, and the last value applies otherwise. infinity means +∞, outside the effective domain of f*.");

        if (roundTrip) Involution(f, x, p, range, interior, slopes, conditions, notes);
        return new(VariationsDisposition.Proven, status, answer, interior, slopes, conditions, "", notes);
    }

    /// <summary>Whether f is closed on its interval, and then f** = f by Fenchel–Moreau, checked by conjugating the finite formula back.</summary>
    private static void Involution(ExpressionNode f, string x, string p, VariableRange range, ExpressionNode? interior, VariableRange slopes,
        List<VariationsCondition> conditions, List<string> notes)
    {
        VariationsCondition closed = new("closed", VariationsDisposition.Proven, AmpStatus.Exact, range.IsWhole ? "the domain is the whole line" : "");
        var reasons = new List<string>();
        foreach (var (end, isClosed, lower) in new[] { (range.Lower, range.LowerClosed, true), (range.Upper, range.UpperClosed, false) })
        {
            if (end is not { } c) continue;
            if (isClosed) { reasons.Add($"the end {x} = {ConvexText.Number(c)} is in the domain"); continue; }
            var limit = Limit(f, x, c, lower);
            if (limit is { Infinite: > 0 }) { reasons.Add($"at the open end {x} = {ConvexText.Number(c)} the function tends to +∞"); continue; }
            closed = limit is { IsFinite: true } v
                ? new("closed", VariationsDisposition.Failed, AmpStatus.Exact,
                    $"the limit at {x} = {ConvexText.Number(c)} is {VariationalAlgebra.Text(v.Value!)}, but that end is outside the domain, so the function is not closed there and f** is its closure, which takes that value at {x} = {ConvexText.Number(c)}")
                : new("closed", VariationsDisposition.Unknown, AmpStatus.Formal, $"the limit of f at the open end {x} = {ConvexText.Number(c)} was not decided");
            break;
        }
        if (closed.IsProven && reasons.Count > 0) closed = closed with { Detail = string.Join("; ", reasons) };
        conditions.Add(closed);
        if (!closed.IsProven)
        {
            conditions.Add(new("involution f** = f", closed.Disposition, closed.Status, closed.Disposition == VariationsDisposition.Failed
                ? "a convex function that is not closed has f** equal to its closure, not to f" : "the involution needs the function closed, which is undecided"));
            return;
        }

        string trip;
        if (interior is null) trip = "not run, because f* has no single formula on the interior of its domain";
        else try
        {
            var back = Exact(interior, p, x, new VariableRange(p, slopes.Lower, false, slopes.Upper, false), roundTrip: false);
            var decision = back.Interior is { } w ? VariationalAlgebra.DecideEqual(w, f) : default;
            if (back.Interior is null) trip = $"the round trip was not completed: {back.Detail}";
            else if (decision.Value == true) trip = $"conjugating f* back gives {VariationalAlgebra.Text(back.Interior)} on the interior of its domain, which equals f";
            else if (decision.Value == false)
            {
                conditions.Add(new("involution f** = f", VariationsDisposition.Unknown, AmpStatus.Formal, $"the round trip gives {VariationalAlgebra.Text(back.Interior)}, which is not f, so the claim is withheld"));
                return;
            }
            else trip = $"the round trip gives {VariationalAlgebra.Text(back.Interior)}, which is not decided equal to f";
        }
        catch (VariationsStop stop) { trip = $"the round trip was not completed: {stop.Message}"; }
        var status = AmpStatusRules.Weakest(conditions[0].Status, closed.Status);
        conditions.Add(new("involution f** = f", VariationsDisposition.Proven, status, "a closed convex function equals its biconjugate by the Fenchel–Moreau theorem"));
        notes.Add($"Round trip: {trip}.");
    }

    /// <summary>A stretch of slopes ending at <see cref="Upper"/> (+∞ when null), starting just after the previous stretch, with the value of f* there.</summary>
    private readonly record struct Segment(Rational? Upper, bool Closed, ExpressionNode Value);

    /// <summary>
    /// f with |u| for affine u, cut where each u vanishes into pieces k₀ ≤ x ≤ k₁ ≤ … on which f has no absolute value. Let bᵢ be the slope of f just
    /// left of the cut kᵢ₊₁. For p in (bᵢ₋₁, bᵢ], every piece to the left has f′ ≤ bᵢ₋₁ &lt; p, so p x − f(x) increases there, and every piece to the
    /// right has f′ ≥ bᵢ ≥ p by convexity, so it decreases there; the supremum is over piece i, and f* is that piece's conjugate.
    /// </summary>
    private static ConjugateOutcome Kinked(ExpressionNode f, string x, string p, VariableRange range, AmpStatus status, List<VariationsCondition> conditions,
        List<string> notes, bool roundTrip)
    {
        var cuts = new SortedSet<Rational>();
        foreach (var u in AbsoluteArguments(f, x))
        {
            if (AffineForm.TryRead(u, [x]) is not { } form)
                return Unknown(conditions, notes, $"f has |{VariationalAlgebra.Text(u)}|, which is not affine in {x}, so it is not cut where its argument vanishes");
            if (form.Coefficients.TryGetValue(x, out var a) && a != Rational.Zero && range.ContainsInterior(-form.Constant / a)) cuts.Add(-form.Constant / a);
        }
        var points = cuts.ToList();
        var segments = new List<Segment>();
        var pieces = new List<string>();
        Rational? previousCut = null, lowest = null, highest = null;
        for (var i = 0; i <= points.Count; i++)
        {
            var piece = new VariableRange(x, i == 0 ? range.Lower : points[i - 1], i == 0 ? range.LowerClosed : true,
                i == points.Count ? range.Upper : points[i], i == points.Count ? range.UpperClosed : true);
            var g = VariationalAlgebra.Simplify(Unfold(f, x, piece.InteriorPoint()));
            ConjugateOutcome outcome;
            try { outcome = Exact(g, x, p, piece, roundTrip: false); }
            catch (VariationsStop stop) { return Unknown(conditions, notes, $"on {piece.Text}, where f = {VariationalAlgebra.Text(g)}, the conjugate was refused: {stop.Message}"); }
            if (outcome.Answer is null || outcome.Slopes is not { } slopes)
                return Unknown(conditions, notes, $"on {piece.Text}, where f = {VariationalAlgebra.Text(g)}, the conjugate was not found: {outcome.Detail}");
            if (Segments(outcome.Answer, p) is not { } own)
                return Unknown(conditions, notes, $"the conjugate on {piece.Text} is not an ordered list of cases in {p}, so the pieces are not joined");
            if (i < points.Count && slopes.Upper is null)
                return Unknown(conditions, notes, $"the slope of f just left of {x} = {ConvexText.Number(points[i])} is not finite, so the pieces are not joined");
            if (previousCut is { } before && slopes.Lower is { } after && after < before)
                return Unknown(conditions, notes, $"the slope of f falls at {x} = {ConvexText.Number(points[i - 1])}, which a convex function cannot do, so the pieces are not joined");
            var cut = i < points.Count ? slopes.Upper : null;
            segments.AddRange(Clip(own, previousCut, cut));
            if (i == 0) lowest = slopes.Lower;
            if (i == points.Count) highest = slopes.Upper;
            previousCut = cut;
            status = AmpStatusRules.Weakest(status, outcome.Status);
            pieces.Add($"f = {VariationalAlgebra.Text(g)} on {piece.Text}");
        }
        var merged = Merge(segments);
        var answer = merged.Count == 1 ? merged[0].Value : new PiecewiseExpression(
            merged.Take(merged.Count - 1).Select((s, i) => new PiecewiseExpression.Branch(
                Relation(!s.Closed ? "<" : i > 0 && merged[i - 1] is { Closed: false } q && q.Upper == s.Upper ? "==" : "<=", p, s.Upper!.Value), s.Value)),
            merged[^1].Value);
        conditions.Add(new("pieces", VariationsDisposition.Proven, status, points.Count == 0
            ? $"no argument of |·| changes sign on {range.Text}, so {pieces[0]}"
            : $"the function is cut where an argument of |·| vanishes, at {x} = {string.Join(", ", points.Select(ConvexText.Number))}: {string.Join("; ", pieces)}. Between the slopes at each cut, convexity puts the supremum on one piece"));
        notes.Add("The cases are read in order: the first condition that holds gives the value, and the last value applies otherwise. infinity means +∞, outside the effective domain of f*.");
        var all = new VariableRange(p, lowest, false, highest, false);
        if (roundTrip) Involution(f, x, p, range, null, all, conditions, notes);
        return new(VariationsDisposition.Proven, status, answer, null, all, conditions, "", notes);
    }

    private static IEnumerable<ExpressionNode> AbsoluteArguments(ExpressionNode node, string x)
    {
        if (node is FunctionExpression { Name: "abs", Arguments: [var u] } && Ex.Mentions(u, x)) yield return u;
        foreach (var child in node.Children)
            foreach (var inner in AbsoluteArguments(child, x)) yield return inner;
    }

    /// <summary>f with each |u| replaced by u or −u, by the sign of the affine u at a point inside a piece where no u changes sign.</summary>
    private static ExpressionNode Unfold(ExpressionNode node, string x, Rational at) => node switch
    {
        FunctionExpression { Name: "abs", Arguments: [var u] } when Ex.Mentions(u, x) && AffineForm.TryRead(u, [x]) is { } form =>
            form.Constant + (form.Coefficients.TryGetValue(x, out var a) ? a : Rational.Zero) * at >= Rational.Zero ? u : Ex.Neg(u),
        UnaryExpression unary => new UnaryExpression(unary.Operator, Unfold(unary.Operand, x, at)),
        BinaryExpression binary => new BinaryExpression(binary.Operator, Unfold(binary.Left, x, at), Unfold(binary.Right, x, at)),
        FunctionExpression call => new FunctionExpression(call.Name, [.. call.Arguments.Select(a => Unfold(a, x, at))]),
        _ => node,
    };

    /// <summary>The ordered cases of a conjugate as stretches of slopes, or null when the conditions are not increasing bounds on p.</summary>
    private static List<Segment>? Segments(ExpressionNode answer, string p)
    {
        if (answer is not PiecewiseExpression piecewise) return [new(null, false, answer)];
        var list = new List<Segment>();
        foreach (var branch in piecewise.Branches)
        {
            if (branch.Condition is not BinaryExpression { Left: SymbolExpression { Name: var name }, Operator: var op, Right: var right } || name != p
                || !Ex.TryRational(right, out var s)) return null;
            Segment? previous = list.Count > 0 ? list[^1] : null;
            if (previous is { Upper: { } last } prior && (last > s || last == s && (prior.Closed || op == "<"))) return null;
            switch (op)
            {
                case "<": list.Add(new(s, false, branch.Value)); break;
                case "<=": list.Add(new(s, true, branch.Value)); break;
                case "==" when previous is { Closed: false, Upper: { } u } && u == s: list.Add(new(s, true, branch.Value)); break;
                default: return null;
            }
        }
        if (piecewise.Otherwise is not { } otherwise) return null;
        list.Add(new(null, false, otherwise));
        return list;
    }

    /// <summary>The stretches of slopes in (low, high], with a null bound unbounded.</summary>
    private static IEnumerable<Segment> Clip(List<Segment> segments, Rational? low, Rational? high)
    {
        foreach (var s in segments)
        {
            if (low is { } l && s.Upper is { } u && u <= l) continue;
            if (high is { } h && (s.Upper is not { } end || end > h || end == h && s.Closed))
            {
                yield return new(h, true, s.Value);
                yield break;
            }
            yield return s;
        }
    }

    private static List<Segment> Merge(List<Segment> segments)
    {
        var merged = new List<Segment>();
        foreach (var s in segments)
        {
            if (merged.Count > 0 && Same(merged[^1].Value, s.Value)) merged[^1] = s;
            else merged.Add(s);
        }
        return merged;
    }

    private static bool Same(ExpressionNode a, ExpressionNode b) =>
        a.CanonicalForm == b.CanonicalForm
        || a is not SymbolExpression { Name: "infinity" } && b is not SymbolExpression { Name: "infinity" } && VariationalAlgebra.DecideEqual(a, b).Value == true;

    /// <summary>The single inverse of p = f′(x) that passes the substitution check, or why there is none.</summary>
    private static (ExpressionNode? Inverse, string? Failure) Invert(ExpressionNode slope, string x, string p)
    {
        SolveResult result;
        try { result = EquationSolver.Solve(new SolverRequest(EulerLagrange.Equation(Ex.Sym(p), slope), [x])); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return (null, $"the equation solver could not invert {p} = f′({x}) = {VariationalAlgebra.Text(slope)}: {ex.Message}");
        }
        var candidates = result.Solutions switch
        {
            FiniteSolutionSet finite => finite.Entries.Select(static e => e.Value).ToList(),
            ConditionalSolutionSet conditional => conditional.Branches.SelectMany(static b => b.Solutions is FiniteSolutionSet s ? s.Entries.Select(static e => e.Value) : []).ToList(),
            _ => [],
        };
        if (result.Status != SolveStatus.Solved && candidates.Count == 0)
            return (null, $"the equation solver could not invert {p} = f′({x}) = {VariationalAlgebra.Text(slope)} ({result.FallbackReason ?? result.Status.ToString().ToLowerInvariant()})");
        var passing = candidates.Where(c => !Ex.Mentions(c, x) && VariationalAlgebra.DecideEqual(Cancel(Ex.Substitute(slope, x, c)), Ex.Sym(p)).Value == true)
            .GroupBy(static c => c.CanonicalForm).Select(static g => g.First()).ToList();
        return passing switch
        {
            [var only] => (VariationalAlgebra.Simplify(only), null),
            [] => (null, $"no solution of {p} = f′({x}) = {VariationalAlgebra.Text(slope)} from the equation solver passed the substitution check"),
            _ => (null, $"{passing.Count} solutions of {p} = f′({x}) = {VariationalAlgebra.Text(slope)} passed the substitution check, so the inverse is not single"),
        };
    }

    /// <summary>
    /// exp(ln u) → u and ln(exp(u)) → u. The first holds wherever ln u is real, which the inverse was checked for on the slope interval before f′ is
    /// composed with it; the second holds for every real u.
    /// </summary>
    private static ExpressionNode Cancel(ExpressionNode node) => node switch
    {
        FunctionExpression { Name: "exp", Arguments: [FunctionExpression { Name: "ln" or "log", Arguments: [var u] }] } => Cancel(u),
        BinaryExpression { Operator: "^", Left: SymbolExpression { Name: "e" }, Right: FunctionExpression { Name: "ln", Arguments: [var u] } } => Cancel(u),
        FunctionExpression { Name: "ln", Arguments: [FunctionExpression { Name: "exp", Arguments: [var u] }] } => Cancel(u),
        UnaryExpression unary => new UnaryExpression(unary.Operator, Cancel(unary.Operand)),
        BinaryExpression binary => new BinaryExpression(binary.Operator, Cancel(binary.Left), Cancel(binary.Right)),
        FunctionExpression call => new FunctionExpression(call.Name, [.. call.Arguments.Select(Cancel)]),
        _ => node,
    };

    /// <summary>The exact limit of g at an end of the interval, approached from inside; null when it is not decided exactly.</summary>
    private static Extended? Limit(ExpressionNode g, string x, Rational? end, bool lower)
    {
        Calculus.LimitResult result;
        try
        {
            result = CalculusLimits.Evaluate(end is { } c
                ? LimitRequest.At(g, x, Ex.Rat(c), lower ? LimitDirection.FromRight : LimitDirection.FromLeft)
                : LimitRequest.AtInfinity(g, x, lower ? -1 : 1));
        }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException) { return null; }
        Extended? found = !result.IsExact ? null : result.Outcome switch
        {
            LimitOutcome.Finite when result.Value is { } v => new Extended(VariationalAlgebra.Simplify(v), 0),
            LimitOutcome.PositiveInfinity => new Extended(null, 1),
            LimitOutcome.NegativeInfinity => new Extended(null, -1),
            _ => null,
        };
        // At an infinite end, a rational function of x and one square root is decided by degrees when the limit engine leaves it open.
        if (found is null && end is null && SignProver.LimitAtInfinity(g, x, lower ? -1 : 1) is var (infinite, value))
            found = infinite != 0 ? new Extended(null, infinite) : new Extended(Ex.Rat(value!.Value), 0);
        return found;
    }

    private static ExpressionNode Relation(string op, string p, Rational value) => new BinaryExpression(op, Ex.Sym(p), Ex.Rat(value));

    private static ConjugateOutcome Unknown(List<VariationsCondition> conditions, List<string> notes, string detail) =>
        new(VariationsDisposition.Unknown, AmpStatus.Formal, null, null, null, conditions, detail, notes);
}
