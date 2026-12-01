using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.MinimalSurfaces;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Graphing.Analysis;

internal static partial class GraphAnalysisOperations
{
    /// <summary>A point where a function or one of its derivatives breaks, with the kind of break.</summary>
    internal sealed record BreakPoint(ExpressionNode Point, double At, string Kind);

    /// <summary>The derivatives f′ … f⁽ⁿ⁾ with the breaks of each. Shared by the calculator call and the 2D graph.</summary>
    internal static (IReadOnlyList<ExpressionNode> Derivatives, IReadOnlyList<IReadOnlyList<BreakPoint>> Breaks, bool Complete) Derivatives(ExpressionNode f, string x, int n)
    {
        var derivatives = new List<ExpressionNode>();
        var breaks = new List<IReadOnlyList<BreakPoint>>();
        var complete = true;
        var current = f;
        var previous = Breaks(f, x, [], ref complete);
        for (var k = 1; k <= n; k++)
        {
            current = D(current, x);
            derivatives.Add(current);
            var found = Breaks(current, x, previous, ref complete);
            breaks.Add(found);
            previous = found;
        }
        return (derivatives, breaks, complete);
    }

    /// <summary>
    /// The breaks of g on the real line. Candidates are the singular points of g and the zeros of the argument of every |u| and sign(u) in it; each is
    /// classified from the one-sided limits and the value of g there. A point where the previous function already breaks is reported as a point where
    /// this derivative does not exist, whatever its formula does there, since a derivative cannot exist where its antiderivative is not continuous
    /// and differentiable.
    /// </summary>
    private static IReadOnlyList<BreakPoint> Breaks(ExpressionNode g, string x, IReadOnlyList<BreakPoint> inherited, ref bool complete)
    {
        var candidates = new List<(ExpressionNode Node, double At)>();
        void AddCandidate(ExpressionNode node, double at)
        {
            if (double.IsFinite(at) && !candidates.Any(c => Math.Abs(c.At - at) <= 1e-12 * Math.Max(1, Math.Abs(at)))) candidates.Add((node, at));
        }
        var report = SingularityAnalyzer.Find(Normal(SignAsQuotient(g)), x, CalculusInterval.All);
        if (!report.IsComplete) complete = false;
        foreach (var point in report.Points) AddCandidate(point.Point, point.Approximation);
        foreach (var inner in g.TraversePreOrder().OfType<FunctionExpression>().Where(static c => c.Name is "abs" or "sign" && c.Arguments.Length == 1))
        {
            if (!Ex.FreeSymbols(inner.Arguments[0]).Contains(x)) continue;
            if (SparsePolynomial.TryFromExpression(Normal(inner.Arguments[0]), out var p) && !p.IsZero)
            {
                var roots = PolynomialRealRoots.Analyze(p, x, CasResourceProfile.Standard);
                if (!roots.Complete) complete = false;
                foreach (var root in roots.Roots) AddCandidate(root.ToRadicalExpression(), root.Approximate());
            }
            else complete = false;
        }
        foreach (var point in inherited) AddCandidate(point.Point, point.At);

        var found = new List<BreakPoint>();
        foreach (var (node, at) in candidates.OrderBy(static c => c.At))
        {
            if (inherited.Any(p => Math.Abs(p.At - at) <= 1e-12 * Math.Max(1, Math.Abs(at)))) { found.Add(new(node, at, "undefined")); continue; }
            var left = OneSided(g, x, node, LimitDirection.FromLeft);
            var right = OneSided(g, x, node, LimitDirection.FromRight);
            var valueNode = Simplify(Ex.Substitute(g, x, node));
            var defined = NumericalOperationsBridge.TryConstant(valueNode, out var value);
            string kind;
            if (left.Outcome is LimitOutcome.PositiveInfinity or LimitOutcome.NegativeInfinity || right.Outcome is LimitOutcome.PositiveInfinity or LimitOutcome.NegativeInfinity) kind = "infinite";
            else if (left.Outcome == LimitOutcome.Oscillatory || right.Outcome == LimitOutcome.Oscillatory) kind = "oscillatory";
            else if (left.Outcome == LimitOutcome.Finite && right.Outcome == LimitOutcome.Finite && left.Value is { } l && right.Value is { } r)
            {
                if (!LimitEquality.SameValue(l, r)) kind = "jump";
                else if (!defined || !(NumericalOperationsBridge.TryConstant(l, out var lv) && Math.Abs(lv - value) <= 1e-12 * Math.Max(1, Math.Abs(value)))) kind = "removable";
                else continue;
            }
            else if (left.Outcome == LimitOutcome.OutsideDomain || right.Outcome == LimitOutcome.OutsideDomain) kind = "endpoint";
            else { kind = "unresolved"; complete = false; }
            found.Add(new(node, at, kind));
        }
        return found;
    }

    /// <summary>The breaks of f itself (poles, jumps, removable points, oscillation), for drawing f without joining across them.</summary>
    internal static (IReadOnlyList<BreakPoint> Breaks, bool Complete) FunctionBreaks(ExpressionNode f, string x)
    {
        var complete = true;
        var found = Breaks(f, x, [], ref complete);
        return (found, complete);
    }

    /// <summary>
    /// The accumulation function F(x) = ∫ₐˣ f for the 2D graph, as accumgraph(f, x, a) reports it, with the open interval around a on which it holds
    /// (between the nearest breaks of f) and whether F′ = f was confirmed exactly.
    /// </summary>
    internal static (ExpressionNode F, double Below, double Above, bool Exact) AccumulationCurve(ExpressionNode f, string x, ExpressionNode a)
    {
        var result = Accumulation((FunctionExpression)Ex.Fn("accumgraph", f, Ex.Sym(x), a));
        if (result.Expression is not { } closed) throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, result.Diagnostic ?? "the accumulation function was not found");
        var aValue = Number(a, "base point");
        double below = double.NegativeInfinity, above = double.PositiveInfinity;
        foreach (var point in SingularityAnalyzer.Find(f, x, CalculusInterval.All).Points)
            if (double.IsFinite(point.Approximation))
            {
                if (point.Approximation > aValue) above = Math.Min(above, point.Approximation);
                else if (point.Approximation < aValue) below = Math.Max(below, point.Approximation);
            }
        var exact = result.Notes?.Any(static n => n is not null && n.StartsWith("Status: exact", StringComparison.Ordinal)) == true;
        return (closed, below, above, exact);
    }

    /// <summary>One piece of a drawn accumulation function: F(x) = <paramref name="F"/> for x strictly between From and To.</summary>
    internal sealed record AccumulationPiece(double From, double To, ExpressionNode F, ExpressionNode? FromPoint = null, ExpressionNode? ToPoint = null);

    /// <summary>
    /// What F does at a break c of f, or at an end of the real line. Kind is one of:
    /// <list type="bullet">
    /// <item>integrable: both one-sided limits of F are finite, so F continues continuously but F′ = f can fail at c;</item>
    /// <item>principalvalue: F is unbounded on both sides, but the symmetric limit of ∫ over [a, c − ε] ∪ [c + ε, x] exists, so F continues as a principal value;</item>
    /// <item>divergent: F has no finite one-sided limit here;</item>
    /// <item>endpoint: f is not defined beyond c;</item>
    /// <item>unresolved: the limits were not decided;</item>
    /// <item>asymptote: at ±∞, F has the finite limit Limit.</item>
    /// </list>
    /// Limit is the one-sided limit of F reached from the side of a, when it is finite.
    /// </summary>
    internal sealed record AccumulationJunction(double At, ExpressionNode? Point, string Kind, ExpressionNode? Limit, int InfinitySign = 0);

    /// <summary>
    /// The accumulation function F(x) = ∫ₐˣ f on the part of [lo, hi] reachable from a, continued across every break of f where the improper integral
    /// converges (or exists only as a principal value, which is marked), and stopped where it diverges. On each piece F = G − G(a) + C with G an
    /// antiderivative; the constant changes across a break by the exact difference of the one-sided limits of G there. At an infinite end the
    /// exact limit of F is reported, and a finite limit is a horizontal asymptote.
    /// </summary>
    internal static (IReadOnlyList<AccumulationPiece> Pieces, IReadOnlyList<AccumulationJunction> Junctions, bool Exact) AccumulationPieces(ExpressionNode f, string x, ExpressionNode a, double lo, double hi)
    {
        var aValue = Number(a, "base point");
        var (breaks, complete) = FunctionBreaks(f, x);
        var exact = complete;

        // One antiderivative for the whole line when the integrator finds it. Otherwise f is split where an argument of |u| or sign(u) changes sign
        // (the jumps of sign(u), found exactly), each |u| and sign(u) is resolved on each interval, and each interval gets its own antiderivative.
        var cuts = new List<BreakPoint>();
        var global = SymbolicIntegrator.Integrate(f, x);
        var globalValid = global.Status == CalculusStatus.Exact;
        if (globalValid && !Checks(global.Antiderivative, f)) exact = false;
        if (!globalValid)
        {
            foreach (var u in SignArguments(f).DistinctBy(static u => u.CanonicalForm))
            {
                var (zeros, found) = FunctionBreaks(Ex.Fn("sign", u), x);
                complete &= found;
                exact &= found;
                foreach (var zero in zeros.Where(z => z.Kind == "jump" && !breaks.Any(b => Math.Abs(b.At - z.At) < 1e-12) && !cuts.Any(c => Math.Abs(c.At - z.At) < 1e-12)))
                    cuts.Add(zero with { Kind = "split" });
            }
        }
        var splits = breaks.Concat(cuts).OrderBy(static b => b.At).ToList();
        var cache = new Dictionary<int, ExpressionNode?>();

        // The antiderivative on the interval of splits holding t (t strictly between splits), or null when none was found there.
        ExpressionNode? G(double t)
        {
            if (globalValid) return global.Antiderivative;
            var index = splits.Count(s => s.At < t);
            if (cache.TryGetValue(index, out var known)) return known;
            ExpressionNode? result = null;
            var local = index == 0 ? f : OnSide(f, x, splits[index - 1].Point, LimitDirection.FromRight);
            if (index == 0 && splits.Count > 0) local = OnSide(f, x, splits[0].Point, LimitDirection.FromLeft);
            if (!SignArguments(local).Any())
            {
                var integral = SymbolicIntegrator.Integrate(local, x);
                if (integral.Status == CalculusStatus.Exact)
                {
                    result = integral.Antiderivative;
                    if (!Checks(result, local)) exact = false;
                }
            }
            return cache[index] = result;
        }

        bool Checks(ExpressionNode antiderivative, ExpressionNode integrand)
        {
            try
            {
                var difference = Ex.Sub(D(antiderivative, x), integrand);
                return Ex.TryRational(Normal(difference), out var r) && r.Numerator.IsZero || Ex.TryRational(Tidy(difference), out var t) && t.Numerator.IsZero;
            }
            catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException) { return false; }
        }

        double Inside(double from, double to) => double.IsNegativeInfinity(from) ? to - 1 : double.IsPositiveInfinity(to) ? from + 1 : (from + to) / 2;

        // A base point at a jump or a hole of f is allowed (f is bounded there, so F is an ordinary integral from it); at a pole, an end of the
        // domain or an undecided break, F would start as an improper integral, which accumgraph(f, x, a, b) reports instead.
        var baseBreak = splits.FirstOrDefault(s => Math.Abs(s.At - aValue) < 1e-12);
        if (baseBreak is { Kind: not ("jump" or "removable" or "split") })
            throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, $"the base point is a break of f ({baseBreak.Kind}); choose a base point where f is bounded");
        double above = splits.Where(s => s.At > aValue + 1e-12).Select(static s => s.At).DefaultIfEmpty(double.PositiveInfinity).Min();
        double underneath = splits.Where(s => s.At < aValue - 1e-12).Select(static s => s.At).DefaultIfEmpty(double.NegativeInfinity).Max();
        const string noAntiderivative = "no antiderivative of f was found near the base point, so the accumulation function has no closed form here; accumgraph(f, x, a, b) gives its value at a chosen b";
        var gUp = G(Inside(aValue, above)) ?? throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, noAntiderivative);
        var gDown = G(Inside(underneath, aValue)) ?? throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, noAntiderivative);
        var pieces = new List<AccumulationPiece>();
        var junctions = new List<AccumulationJunction>();
        double left = Math.Min(lo, aValue), right = Math.Max(hi, aValue);

        ExpressionNode? Limit(ExpressionNode node, ExpressionNode at, LimitDirection side, out int infinity)
        {
            infinity = 0;
            var result = OneSided(node, x, at, side);
            if (result.Outcome == LimitOutcome.Finite && result.Value is { } v) return Tidy(v);
            if (result.Outcome == LimitOutcome.PositiveInfinity) infinity = 1;
            else if (result.Outcome == LimitOutcome.NegativeInfinity) infinity = -1;
            else if (result.Outcome == LimitOutcome.OutsideDomain) infinity = 2;
            return null;
        }

        // Walk outward from a in one direction, crossing breaks while F stays defined. F = G_i + offset on the i-th interval.
        void Walk(int direction)
        {
            var g = direction > 0 ? gUp : gDown;
            // F(a) = 0: G at a, or its one-sided limit from this side when a is a break of f.
            ExpressionNode gA;
            if (baseBreak is null) gA = Simplify(Ex.Substitute(g, x, a));
            else gA = Limit(g, a, direction > 0 ? LimitDirection.FromRight : LimitDirection.FromLeft, out _) ?? throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, "the antiderivative has no finite limit at the base point");
            var offset = Tidy(Ex.Neg(gA));
            var ordered = direction > 0
                ? splits.Where(b => b.At > aValue + 1e-12).OrderBy(static b => b.At).ToList()
                : splits.Where(b => b.At < aValue - 1e-12).OrderByDescending(static b => b.At).ToList();
            var start = aValue;
            var startPoint = a;
            foreach (var point in ordered)
            {
                var piece = Tidy(Ex.Add(g, offset));
                if (direction > 0) pieces.Add(new(start, point.At, piece, startPoint, point.Point)); else pieces.Add(new(point.At, start, piece, point.Point, startPoint));
                var inside = direction > 0 ? LimitDirection.FromLeft : LimitDirection.FromRight;
                var outside = direction > 0 ? LimitDirection.FromRight : LimitDirection.FromLeft;
                var fromInside = Limit(piece, point.Point, inside, out var insideInfinity);
                var beyond = direction > 0 ? point.At >= right : point.At <= left;
                if (beyond) { junctions.Add(new(point.At, point.Point, fromInside is null && insideInfinity is 1 or -1 ? "divergent" : point.Kind == "split" ? "split" : "integrable", fromInside, insideInfinity is 1 or -1 ? insideInfinity : 0)); return; }
                if (point.Kind == "endpoint") { junctions.Add(new(point.At, point.Point, "endpoint", fromInside, insideInfinity is 1 or -1 ? insideInfinity : 0)); return; }
                if (point.Kind is "oscillatory" or "unresolved") { exact = false; junctions.Add(new(point.At, point.Point, "unresolved", fromInside)); return; }
                var next = ordered.SkipWhile(p => p != point).Skip(1).FirstOrDefault();
                var gNext = G(direction > 0 ? Inside(point.At, next?.At ?? double.PositiveInfinity) : Inside(next?.At ?? double.NegativeInfinity, point.At));
                if (gNext is null) { exact = false; junctions.Add(new(point.At, point.Point, "unresolved", fromInside)); return; }
                var gInside = Limit(g, point.Point, inside, out _);
                var gOutside = Limit(gNext, point.Point, outside, out var outsideInfinity);
                if (outsideInfinity == 2) { junctions.Add(new(point.At, point.Point, "endpoint", fromInside, insideInfinity is 1 or -1 ? insideInfinity : 0)); return; }
                if (gInside is not null && gOutside is not null)
                {
                    // ∫ across c converges: F(x) = F(c from inside) + G(x) − G(c from outside).
                    offset = Tidy(Ex.Add(offset, Ex.Sub(gInside, gOutside)));
                    if (point.Kind != "split") junctions.Add(new(point.At, point.Point, "integrable", fromInside));
                }
                else
                {
                    // Symmetric exclusion: lim ε→0⁺ of G(c ∓ ε) − G(c ± ε), the inside value minus the outside one.
                    const string eps = "pveps";
                    var e = Ex.Sym(eps);
                    var insideAt = direction > 0 ? Ex.Sub(point.Point, e) : Ex.Add(point.Point, e);
                    var outsideAt = direction > 0 ? Ex.Add(point.Point, e) : Ex.Sub(point.Point, e);
                    var difference = Normal(Ex.Sub(Ex.Substitute(g, x, insideAt), Ex.Substitute(gNext, x, outsideAt)));
                    var pv = CalculusLimits.Evaluate(LimitRequest.At(difference, eps, Ex.Int(0), LimitDirection.FromRight));
                    if (pv.Outcome == LimitOutcome.Finite && pv.Value is { } jump && insideInfinity is 1 or -1)
                    {
                        offset = Tidy(Ex.Add(offset, Simplify(jump)));
                        junctions.Add(new(point.At, point.Point, "principalvalue", null, insideInfinity));
                    }
                    else
                    {
                        if (pv.Outcome is LimitOutcome.Unknown && insideInfinity is not (1 or -1)) exact = false;
                        junctions.Add(new(point.At, point.Point, insideInfinity is 1 or -1 ? "divergent" : "unresolved", fromInside, insideInfinity is 1 or -1 ? insideInfinity : 0));
                        return;
                    }
                }
                g = gNext;
                start = point.At;
                startPoint = point.Point;
            }
            var last = Tidy(Ex.Add(g, offset));
            if (direction > 0) pieces.Add(new(start, double.PositiveInfinity, last, startPoint)); else pieces.Add(new(double.NegativeInfinity, start, last, null, startPoint));
            if (!complete) return;
            var atInfinity = CalculusLimits.Evaluate(LimitRequest.AtInfinity(Normal(last), x, direction));
            if (atInfinity.Outcome == LimitOutcome.Finite && atInfinity.Value is { } limit) junctions.Add(new(direction * double.PositiveInfinity, null, "asymptote", Tidy(limit)));
            else if (atInfinity.Outcome is LimitOutcome.PositiveInfinity or LimitOutcome.NegativeInfinity)
                junctions.Add(new(direction * double.PositiveInfinity, null, "divergent", null, atInfinity.Outcome == LimitOutcome.PositiveInfinity ? 1 : -1));
        }

        Walk(1);
        Walk(-1);
        // Every piece must be real where it is claimed: an antiderivative such as ln(x) is not real on the far side of 0.
        foreach (var piece in pieces.ToList())
        {
            if (!Calculus.DoubleFunction.TryCompile(piece.F, x, out var compiled, out _)) continue;
            var p = Inside(piece.From, piece.To);
            if (double.IsFinite(compiled(p))) continue;
            pieces.Remove(piece);
            exact = false;
            junctions.Add(new(p, null, "unresolved", null));
        }
        // The two walks both start at a: join the pieces on either side of it, which carry the same formula.
        var ordered = pieces.OrderBy(static p => p.From).ToList();
        var below = ordered.FindIndex(p => p.To == aValue);
        if (below >= 0 && below + 1 < ordered.Count && ordered[below + 1].From == aValue && ordered[below].F.CanonicalForm == ordered[below + 1].F.CanonicalForm)
        {
            ordered[below] = ordered[below] with { To = ordered[below + 1].To, ToPoint = ordered[below + 1].ToPoint };
            ordered.RemoveAt(below + 1);
        }
        return (ordered, junctions, exact);
    }

    /// <summary>
    /// accumgraph(f, x, a) for an f with |u| or sign(u) that the integrator does not take whole: F as a piecewise formula, one antiderivative on each
    /// interval where every |u| and sign(u) keeps its sign, joined so that F is continuous wherever the improper integral converges.
    /// </summary>
    private static SymbolicResult PiecewiseAccumulation(ExpressionNode f, string x, ExpressionNode a, List<string?> notes)
    {
        var (pieces, junctions, exact) = AccumulationPieces(f, x, a, double.NegativeInfinity, double.PositiveInfinity);
        if (pieces.Count == 0) throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, "no antiderivative of f was found on any interval, so the accumulation function has no closed form here; accumgraph(f, x, a, b) gives its value at a chosen b");
        var branches = new List<PiecewiseExpression.Branch>();
        for (var i = 0; i + 1 < pieces.Count; i++)
        {
            if (pieces[i].ToPoint is not { } end) throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, "an end of a piece of F was not found exactly");
            branches.Add(new(new BinaryExpression("<", Ex.Sym(x), end), pieces[i].F));
        }
        var closed = branches.Count == 0 ? pieces[0].F : new PiecewiseExpression(branches, pieces[^1].F);
        var lower = pieces[0].FromPoint is { } from ? Show(from) : "−∞";
        var upper = pieces[^1].ToPoint is { } to ? Show(to) : "∞";
        notes.Add($"F(x) = ∫ from {Show(a)} to x of f(t) dt, with F({Show(a)}) = 0, found interval by interval: on each, every |u| and sign(u) in f keeps its sign, and F is joined continuously across the points between them.");
        notes.Add($"F holds for x in ({lower}, {upper}).");
        foreach (var junction in junctions.Where(static j => j.Kind is "principalvalue" or "divergent" or "unresolved"))
            notes.Add(junction.Kind switch
            {
                "principalvalue" => $"Past x = {(junction.Point is { } p ? Show(p) : Show(junction.At))}, F is a Cauchy principal value.",
                "divergent" => $"divergent: F has no finite limit at x = {(junction.Point is { } q ? Show(q) : Show(junction.At))}.",
                _ => $"unresolved: what F does at x = {(junction.Point is { } r ? Show(r) : Show(junction.At))} was not decided.",
            });
        notes.Add(exact ? "Check: on every interval F′ = f symbolically." : "F′ = f was not confirmed symbolically on every interval.");
        return Report(AccumulationName, closed, exact ? ApproximationStatus.Exact : ApproximationStatus.Conditional, notes);
    }

    /// <summary>The arguments u of every |u| and sign(u) in the expression.</summary>
    private static IEnumerable<ExpressionNode> SignArguments(ExpressionNode node)
    {
        if (node is FunctionExpression { Name: "abs" or "sign", Arguments.Length: 1 } call) yield return call.Arguments[0];
        if (node.Children.IsDefaultOrEmpty) yield break;
        foreach (var child in node.Children)
            foreach (var u in SignArguments(child)) yield return u;
    }

    /// <summary>
    /// The weight of the delta in the next derivative at a jump of g: the right limit minus the left limit, exactly. The distributional derivative of a
    /// function with a jump J at c contains J·δ(x − c).
    /// </summary>
    internal static (ExpressionNode Left, ExpressionNode Right, ExpressionNode Weight)? JumpWeight(ExpressionNode g, string x, ExpressionNode at)
    {
        var left = OneSided(g, x, at, LimitDirection.FromLeft);
        var right = OneSided(g, x, at, LimitDirection.FromRight);
        return left.Outcome == LimitOutcome.Finite && right.Outcome == LimitOutcome.Finite && left.Value is { } l && right.Value is { } r ? (Simplify(l), Simplify(r), Simplify(Ex.Sub(r, l))) : null;
    }

    /// <summary>
    /// H(x) = ∫ from g(x) to h(x) of f(t) dt in closed form, with H′ from differentiating it and the Leibniz rule f(h)h′ − f(g)g′ (f does not depend
    /// on x here, so the rule has no integral term). Exact is true when H′ − (f(h)h′ − f(g)g′) simplifies to 0.
    /// The rule needs f continuous between g(x) and h(x); the breaks of f are returned so the drawer can say where that fails.
    /// </summary>
    internal static (ExpressionNode H, ExpressionNode DerivativeOfH, ExpressionNode Leibniz, bool Exact, IReadOnlyList<BreakPoint> Breaks) VariableLimits(ExpressionNode f, string x, ExpressionNode lower, ExpressionNode upper)
    {
        var antiderivative = SymbolicIntegrator.Integrate(f, x);
        if (antiderivative.Status != CalculusStatus.Exact)
            throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, "no antiderivative of f was found, so ∫ from g(x) to h(x) of f has no closed form here");
        var g = antiderivative.Antiderivative;
        var h = Tidy(Ex.Sub(Ex.Substitute(g, x, upper), Ex.Substitute(g, x, lower)));
        var dH = Tidy(D(h, x));
        var leibniz = Tidy(Ex.Sub(Ex.Mul(Ex.Substitute(f, x, upper), D(upper, x)), Ex.Mul(Ex.Substitute(f, x, lower), D(lower, x))));
        var exact = Ex.TryRational(Normal(Ex.Sub(dH, leibniz)), out var residue) && residue == Rational.Zero;
        return (h, dH, leibniz, exact, FunctionBreaks(f, x).Breaks);
    }

    /// <summary>The exact derivative, for drawers outside this class.</summary>
    internal static ExpressionNode Derivative(ExpressionNode g, string x) => D(g, x);

    /// <summary>One interval of an exact sign chart: its ends (null for ±∞) as text and as doubles, and the sign there (null when undecided).</summary>
    internal sealed record SignInterval(string? Lower, string? Upper, double From, double To, int? Sign);

    /// <summary>
    /// The exact sign chart of g on the real line, from the rational sign-chart engine (Sturm isolation, exact arithmetic), or null when g is not a
    /// rational function of x. Intervals outside the domain are left out.
    /// </summary>
    internal static IReadOnlyList<SignInterval>? SignChart(ExpressionNode g, string x)
    {
        var behavior = FunctionBehavior.RationalBehavior.TryCreate(g, x);
        if (behavior is null) return null;
        var (_, pieces) = behavior.SignChart(FunctionBehavior.Span.Real);
        return pieces.Where(static p => !p.Outside)
            .Select(static p => new SignInterval(p.Lower?.ToString(), p.Upper?.ToString(), p.Lower?.Approximate() ?? double.NegativeInfinity, p.Upper?.Approximate() ?? double.PositiveInfinity, p.Sign))
            .ToList();
    }

    /// <summary>derivgraph(f, x, n).</summary>
    private static SymbolicResult DerivativeGraph(FunctionExpression call)
    {
        var f = call.Arguments[0];
        var x = Name(call.Arguments[1], "variable");
        var n = Count(call.Arguments[2], "number of derivatives", 1, 6);
        var (derivatives, breaks, complete) = Derivatives(f, x, n);
        var notes = new List<string?> { "Read as vector(vector(f′, …, f⁽ⁿ⁾), vector(breaks of f′, …, breaks of f⁽ⁿ⁾)), each break as vector(point, kind)." };
        for (var k = 0; k < n; k++)
            notes.Add($"f^({k + 1}) = {Show(derivatives[k])}; " + (breaks[k].Count == 0 ? "continuous wherever it is defined on the real line." : "breaks at " + string.Join(", ", breaks[k].Select(b => $"x = {Show(b.Point)} ({b.Kind})")) + "."));
        if (breaks.Any(static list => list.Any(static b => b.Kind == "undefined")))
            notes.Add("“undefined” marks a point where the previous derivative already breaks, so this derivative does not exist there whatever its formula gives.");
        if (!complete) notes.Add($"{GraphAnalysisCodes.Undecided}: the search for break points was not complete, so a break may be missing.");
        var answer = Ex.Fn("vector", Ex.Fn("vector", [.. derivatives]), Ex.Fn("vector", [.. breaks.Select(list => List(list.Select(static b => Ex.Fn("vector", b.Point, Ex.Sym(b.Kind)))))]));
        return Report(DerivativeGraphName, answer, complete ? ApproximationStatus.Exact : ApproximationStatus.Unverified, notes);
    }

    private static bool IsInfinity(ExpressionNode node, out int sign)
    {
        sign = 0;
        switch (node)
        {
            case SymbolExpression { Name: "infinity" or "oo" or "inf" }: sign = 1; return true;
            case UnaryExpression { Operator: "-", Operand: SymbolExpression { Name: "infinity" or "oo" or "inf" } }: sign = -1; return true;
            default: return false;
        }
    }

    /// <summary>
    /// accumgraph(f, x, a): the accumulation function F(x) = ∫ₐˣ f(t) dt in closed form, with F′ = f checked. accumgraph(f, x, a, b): the integral over
    /// [a, b] with an infinite end or an integrand singular at an end treated as an improper integral, reported convergent with its value or divergent.
    /// </summary>
    private static SymbolicResult Accumulation(FunctionExpression call)
    {
        var f = call.Arguments[0];
        var x = Name(call.Arguments[1], "variable");
        var a = call.Arguments[2];
        var notes = new List<string?>();
        if (call.Arguments.Length == 3 && a is FunctionExpression { Name: "vector", Arguments.Length: 2 } limits)
        {
            // H(x) = ∫ from g(x) to h(x) of f, with the Leibniz rule H′ = f(h)h′ − f(g)g′ checked against the derivative of H.
            var (h, dH, leibniz, leibnizExact, limitBreaks) = VariableLimits(f, x, limits.Arguments[0], limits.Arguments[1]);
            notes.Add($"H(x) = ∫ from {Show(limits.Arguments[0])} to {Show(limits.Arguments[1])} of f(t) dt.");
            notes.Add($"H′ = {Show(dH)}; the Leibniz rule f(h)h′ − f(g)g′ = {Show(leibniz)}{(leibnizExact ? ", and the two agree symbolically." : "; the two were not shown equal symbolically.")}");
            notes.Add(limitBreaks.Count == 0 ? "f is continuous on the real line, so the rule holds for every x." : "The rule needs f continuous between g(x) and h(x), which fails where that interval contains a break of f: " + string.Join(", ", limitBreaks.Select(b => $"{Show(b.Point)} ({b.Kind})")) + ".");
            return Report(AccumulationName, h, leibnizExact && limitBreaks.Count == 0 ? ApproximationStatus.Exact : ApproximationStatus.Conditional, notes);
        }
        if (call.Arguments.Length == 3)
        {
            if (IsInfinity(a, out _)) throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, "the base point of an accumulation function must be finite");
            // F(x) = G(x) − G(a) for an antiderivative G, confirmed by differentiating it back; valid on the interval around a where f has no break.
            var antiderivative = SymbolicIntegrator.Integrate(f, x);
            if (antiderivative.Status != CalculusStatus.Exact && SignArguments(f).Any())
                return PiecewiseAccumulation(f, x, a, notes);
            if (antiderivative.Status != CalculusStatus.Exact)
                throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, "no antiderivative of f was found, so the accumulation function has no closed form here; accumgraph(f, x, a, b) gives its value at a chosen b");
            var g = antiderivative.Antiderivative;
            var atA = Simplify(Ex.Substitute(g, x, a));
            if (!NumericalOperationsBridge.TryConstant(atA, out var gA) || !double.IsFinite(gA))
                throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, $"the antiderivative is not finite at the base point {Show(a)}, so f is not integrable from there");
            var closed = Tidy(Ex.Sub(g, atA));
            var check = Normal(Ex.Sub(D(closed, x), f));
            var confirmed = Ex.TryRational(check, out var residue) && residue == Rational.Zero;
            notes.Add($"F(x) = ∫ from {Show(a)} to x of f(t) dt, with F({Show(a)}) = 0.");
            var singular = SingularityAnalyzer.Find(f, x, CalculusInterval.All);
            var below = double.NegativeInfinity; var above = double.PositiveInfinity;
            var aValue = Number(a, "base point");
            foreach (var point in singular.Points)
                if (point.Approximation is var p && double.IsFinite(p))
                {
                    if (p > aValue) above = Math.Min(above, p);
                    else if (p < aValue) below = Math.Max(below, p);
                    else throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, $"f has a break at the base point {Show(a)}; choose a base point where f is continuous");
                }
            var whole = double.IsNegativeInfinity(below) && double.IsPositiveInfinity(above);
            if (!confirmed)
            {
                // Compare F′ with f at points of the interval where F is claimed; a mismatch is a refusal, agreement is evidence but not proof.
                var dF = Compile(D(closed, x), x); var fx = Compile(f, x);
                var lo = double.IsNegativeInfinity(below) ? aValue - 5 : (below + aValue) / 2;
                var hi = double.IsPositiveInfinity(above) ? aValue + 5 : (above + aValue) / 2;
                for (var i = 0; i <= 8; i++)
                {
                    var t = lo + (hi - lo) * (i + 0.37) / 9;
                    double u = dF(t), v = fx(t);
                    if (!double.IsFinite(u) || !double.IsFinite(v)) continue;
                    if (Math.Abs(u - v) > 1e-8 * Math.Max(1, Math.Abs(v))) throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, $"the antiderivative found does not differentiate back to f at x = {Show(t)}");
                }
            }
            notes.Add(confirmed ? "Check: F′ = f symbolically, the fundamental theorem of calculus." : "F′ = f was not confirmed symbolically; it agrees with f at nine sample points of the interval.");
            notes.Add(whole && singular.IsComplete
                ? "f has no break on the real line, so F holds for every x."
                : $"F holds for x in ({(double.IsNegativeInfinity(below) ? "−∞" : Show(below))}, {(double.IsPositiveInfinity(above) ? "∞" : Show(above))}), the interval around {Show(a)} where f has no break{(singular.IsComplete ? "" : " that was found; the search for breaks was not complete")}.");
            return Report(AccumulationName, closed, confirmed && singular.IsComplete && antiderivative.Status == CalculusStatus.Exact ? ApproximationStatus.Exact : ApproximationStatus.Conditional, notes);
        }

        var b = call.Arguments[3];
        ExpressionNode? lower = IsInfinity(a, out var lowerSign) ? null : a;
        ExpressionNode? upper = IsInfinity(b, out var upperSign) ? null : b;
        if ((lower is null && lowerSign > 0) || (upper is null && upperSign < 0)) throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, "the lower end may be −infinity and the upper end +infinity, not the other way round");
        var options = new DefiniteIntegralOptions { Quadrature = new NumericalQuadratureProvider() };
        var integral = DefiniteIntegrator.Integrate(new DefiniteIntegralRequest(f, x, lower, upper, allowImproper: true), options);
        notes.Add(integral.Kind == IntegralKind.Improper ? "An improper integral: an end is infinite or f is unbounded at an end, so it is the limit of integrals over smaller intervals." : "An ordinary integral over a bounded interval where f is bounded.");
        switch (integral.Convergence)
        {
            case IntegralConvergence.DivergesToPositiveInfinity or IntegralConvergence.DivergesToNegativeInfinity or IntegralConvergence.Divergent:
                notes.Add($"{GraphAnalysisCodes.Divergent}: the integral {(integral.Convergence == IntegralConvergence.DivergesToPositiveInfinity ? "grows to +∞" : integral.Convergence == IntegralConvergence.DivergesToNegativeInfinity ? "falls to −∞" : "diverges")}, so the accumulation function has no finite limit there.");
                return Report(AccumulationName, Ex.Fn("vector", Ex.Sym("divergent"), integral.Convergence == IntegralConvergence.DivergesToNegativeInfinity ? Infinity(-1) : integral.Convergence == IntegralConvergence.DivergesToPositiveInfinity ? Infinity(1) : Ex.Sym("none")),
                    integral.Status == CalculusStatus.Exact ? ApproximationStatus.Exact : ApproximationStatus.Unverified, notes);
            case IntegralConvergence.Oscillatory:
                notes.Add($"{GraphAnalysisCodes.Divergent}: the integrals over growing intervals oscillate without a limit.");
                return Report(AccumulationName, Ex.Fn("vector", Ex.Sym("oscillatory"), Ex.Sym("none")), ApproximationStatus.Unverified, notes);
            case IntegralConvergence.PrincipalValueOnly:
                throw new GraphAnalysisRefusal(GraphAnalysisCodes.Divergent, "the integral exists only as a principal value; pvintegral gives that value");
        }
        if (integral.IsExact && integral.ExactValue is { } exact)
        {
            notes.Add("Convergent, with the exact value from an antiderivative and its limits at the ends.");
            return Report(AccumulationName, Ex.Fn("vector", Ex.Sym("convergent"), Simplify(exact)), integral.IsProven ? ApproximationStatus.Exact : ApproximationStatus.Conditional, notes);
        }
        if (integral.Numerical is { } numerical && double.IsFinite(numerical.Value) && integral.Convergence == IntegralConvergence.Convergent)
        {
            notes.Add($"Convergent; the value is from quadrature with an estimated error of {Show(numerical.AchievedError)}.");
            return Report(AccumulationName, Ex.Fn("vector", Ex.Sym("convergent"), Num(numerical.Value)), ApproximationStatus.Numerical, notes);
        }
        throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, $"whether the integral converges was not decided{(integral.Diagnostic is { } diagnostic ? $": {diagnostic}" : "")}");
    }
}
