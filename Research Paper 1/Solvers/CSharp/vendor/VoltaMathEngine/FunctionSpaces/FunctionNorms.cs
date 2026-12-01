using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.FunctionSpaces;

/// <summary>Whether a function was shown to lie in a space, shown not to, or neither.</summary>
internal enum Membership { Member, NotMember, Undecided }

/// <summary>
/// A norm, seminorm or inner product with its membership verdict. <see cref="Code"/> is null for a member with a value; otherwise it is the
/// refusal code (not-in-space, undecided:membership or resource-limited) and <see cref="Message"/> is the sentence that goes with it. A member
/// whose integral was proven finite but not evaluated carries resource-limited.
/// </summary>
internal sealed record NormOutcome(Membership Membership, double Value, ExpressionNode? Closed, ApproximationStatus Status, double ErrorEstimate,
    string? Code, string Message, ImmutableArray<string> Notes)
{
    /// <summary>True for a member whose norm was evaluated.</summary>
    public bool IsMember => Membership == Membership.Member && Code is null;

    internal static NormOutcome Refusal(Membership membership, string code, string message, IEnumerable<string> notes, double estimate = double.NaN)
        => new(membership, estimate, null, membership == Membership.NotMember ? ApproximationStatus.Exact : ApproximationStatus.Unverified, 0, code, message, [.. notes]);
}

/// <summary>
/// Norms and inner products on function spaces of one real variable: ‖f‖_p = (∫|f|^p w)^{1/p} for p ≥ 1, the essential supremum, the weighted L²
/// inner product ⟨f, g⟩ = ∫ f ḡ w (linear in the first argument, conjugate-linear in the second), and the Sobolev norm
/// ‖u‖²_{H^k} = Σ_{j ≤ k} ‖u^{(j)}‖² with the weight on every term. Every integral goes through <see cref="PiecewiseIntegrals"/>, so membership
/// is decided only by a proven divergence or a proven finite value, never by quadrature. Weak derivatives are those of a piecewise smooth
/// function: the classical derivative on each piece, valid when the lower derivatives are continuous across every breakpoint. A jump in
/// u^{(j)} puts a point mass in the next derivative, so u is not in H^{j+1}; the value of u at a single point never matters.
/// </summary>
internal static class FunctionNorms
{
    /// <summary>The highest Sobolev order accepted.</summary>
    internal const int MaximumSobolevOrder = 6;

    internal const string ConventionNote = "The inner product is linear in the first argument and conjugate-linear in the second: ⟨f, g⟩ = ∫ f·conj(g)·w.";

    // ---- Lp ----------------------------------------------------------------------------------------------------------------------------------------

    /// <summary>‖f‖_p on (a, b) with weight w (null for w = 1). A null end is infinite.</summary>
    internal static NormOutcome Lp(ExpressionNode f, string x, ExpressionNode? a, ExpressionNode? b, Rational p, ExpressionNode? weight = null,
        int maximumPieces = PiecewiseIntegrals.DefaultMaximumPieces, int maximumPanels = PiecewiseIntegrals.DefaultMaximumPanels)
    {
        if (p < Rational.One)
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidPRange,
                "Lp norms need p ≥ 1; for 0 < p < 1 the triangle inequality fails, so ‖·‖_p is not a norm.");
        CheckWeight(weight, x, a, b);
        var magnitude = p.Denominator.IsOne && p.Numerator.IsEven ? f : Ex.Fn("abs", f);
        return PowerIntegral(p == Rational.One ? magnitude : Ex.Pow(magnitude, Ex.Rat(p)), x, a, b, p, weight, maximumPieces, maximumPanels);
    }

    /// <summary>
    /// ‖f‖_p for a complex-valued f, given |f|² = (Re f)² + (Im f)²: the integrand is (|f|²)^{p/2}, which needs no branch of the square root because
    /// |f|² is non-negative.
    /// </summary>
    internal static NormOutcome LpOfSquaredModulus(ExpressionNode squaredModulus, string x, ExpressionNode? a, ExpressionNode? b, Rational p, ExpressionNode? weight = null,
        int maximumPieces = PiecewiseIntegrals.DefaultMaximumPieces, int maximumPanels = PiecewiseIntegrals.DefaultMaximumPanels)
    {
        if (p < Rational.One)
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidPRange,
                "Lp norms need p ≥ 1; for 0 < p < 1 the triangle inequality fails, so ‖·‖_p is not a norm.");
        CheckWeight(weight, x, a, b);
        var half = p / new Rational(2, 1);
        return PowerIntegral(half == Rational.One ? squaredModulus : Ex.Pow(squaredModulus, Ex.Rat(half)), x, a, b, p, weight, maximumPieces, maximumPanels);
    }

    /// <summary>(∫ |f|^p w)^{1/p} from the integrand |f|^p, with membership decided by the integral's verdict.</summary>
    private static NormOutcome PowerIntegral(ExpressionNode integrand, string x, ExpressionNode? a, ExpressionNode? b, Rational p, ExpressionNode? weight, int maximumPieces, int maximumPanels)
    {
        if (weight is not null) integrand = Ex.Mul(integrand, weight);
        var integral = PiecewiseIntegrals.Integrate(integrand, x, a, b, maximumPieces, maximumPanels, nonNegative: true);
        var space = SpaceName(p, weight);
        switch (integral.Verdict)
        {
            case IntegralVerdict.PositiveInfinity:
                return NormOutcome.Refusal(Membership.NotMember, FunctionSpaceCodes.NotInSpace, $"The integral of |f|^{Show(p)}{(weight is null ? "" : "·w")} diverges, so f is not in {space}.", integral.Notes);
            case IntegralVerdict.Undecided:
                return NormOutcome.Refusal(Membership.Undecided, FunctionSpaceCodes.UndecidedMembership, $"Whether f is in {space} was not decided: the integral of |f|^{Show(p)} could not be shown finite or infinite.", integral.Notes);
            case IntegralVerdict.ResourceLimited when integral.ShownFinite:
                return new(Membership.Member, double.NaN, null, ApproximationStatus.ResourceLimited, 0, FunctionSpaceCodes.ResourceLimited,
                    $"The integral of |f|^{Show(p)}{(weight is null ? "" : "·w")} is finite by comparison with a power, so f is in {space}, but its value did not finish within its limits.", integral.Notes);
            case IntegralVerdict.ResourceLimited:
                return NormOutcome.Refusal(Membership.Undecided, FunctionSpaceCodes.ResourceLimited,
                    string.Create(CultureInfo.InvariantCulture, $"The integral of |f|^{Show(p)} did not finish within its limits; the estimate so far is {Math.Pow(integral.Value, 1 / D(p)):G10}."), integral.Notes,
                    Math.Pow(integral.Value, 1 / D(p)));
        }
        var value = p == Rational.One ? integral.Value : Math.Pow(integral.Value, 1 / D(p));
        var closed = integral.Closed is null ? null : p == Rational.One ? integral.Closed : Ex.SimplifyKeeping(Ex.Pow(integral.Closed, Ex.Rat(Rational.One / p)), []);
        return new(Membership.Member, value, closed, integral.Status, integral.ErrorEstimate / Math.Max(1, D(p)), null, "", integral.Notes);
    }

    internal static string SpaceName(Rational p, ExpressionNode? weight)
        => ("L^" + Show(p)) + (weight is null ? "" : " with weight " + Ui.ReadableMathFormatter.Format(weight));

    internal static double D(Rational p) => p.ToDouble();

    internal static string Show(Rational p) => p.Denominator.IsOne ? p.Numerator.ToString(CultureInfo.InvariantCulture) : $"{p.Numerator}/{p.Denominator}";

    /// <summary>
    /// A weight must be non-negative. It is checked at the sample point of every piece and on a grid of interior points; a negative value refuses.
    /// </summary>
    internal static void CheckWeight(ExpressionNode? weight, string x, ExpressionNode? a, ExpressionNode? b)
    {
        if (weight is null) return;
        if (!DoubleFunction.TryCompile(weight, x, out var w, out var diagnostic))
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, "The weight could not be evaluated as a real function: " + diagnostic);
        var lo = PiecewiseIntegrals.Bound(a, double.NegativeInfinity);
        var hi = PiecewiseIntegrals.Bound(b, double.PositiveInfinity);
        for (var i = 1; i < 400; i++)
        {
            var t = i / 400.0;
            var point = double.IsFinite(lo) && double.IsFinite(hi) ? lo + (hi - lo) * t
                : double.IsFinite(lo) ? lo + t / (1 - t) : double.IsFinite(hi) ? hi - t / (1 - t) : Math.Tan(Math.PI * (t - 0.5));
            var value = w(point);
            if (value < 0) throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, string.Create(CultureInfo.InvariantCulture, $"The weight must be non-negative, but it is {value:G6} at {x} = {point:G6}."));
        }
    }

    // ---- essential supremum ----------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// ‖f‖_∞, the essential supremum of |f|. On each smooth piece the supremum of |f| is the largest of the one-sided limits at the ends and the
    /// values at interior critical points; values at single points, including breakpoints, are ignored because they form a null set.
    /// </summary>
    internal static NormOutcome EssentialSupremum(ExpressionNode f, string x, ExpressionNode? a, ExpressionNode? b, int maximumPieces = PiecewiseIntegrals.DefaultMaximumPieces)
    {
        var split = PiecewiseIntegrals.Split(Ex.Fn("abs", f), x, a, b, maximumPieces);
        var notes = new List<string>(split.Notes) { "The essential supremum ignores values on sets of measure zero, so the value of f at any single point does not count." };
        var exact = split.Complete;
        double best = 0;
        ExpressionNode? bestClosed = Ex.Int(0);
        foreach (var piece in split.Pieces)
        {
            var candidates = new List<(double Value, ExpressionNode? Closed)>();
            foreach (var (end, side) in new[] { (piece.Lower, LimitDirection.FromRight), (piece.Upper, LimitDirection.FromLeft) })
            {
                var request = end is null ? LimitRequest.AtInfinity(piece.Body, x, side == LimitDirection.FromRight ? -1 : 1) : LimitRequest.At(piece.Body, x, end, side);
                LimitResult limit;
                try { limit = CalculusLimits.Evaluate(request); }
                catch (Exception e) when (e is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException) { limit = LimitResult.Refused(request, CalculusStatus.Unevaluated, e.Message); }
                switch (limit.Outcome)
                {
                    case LimitOutcome.PositiveInfinity or LimitOutcome.NegativeInfinity:
                        return NormOutcome.Refusal(Membership.NotMember, FunctionSpaceCodes.NotInSpace,
                            $"|f| is unbounded near {x} = {(end is null ? (side == LimitDirection.FromRight ? "-∞" : "∞") : Ui.ReadableMathFormatter.Format(end))} on a set of positive measure, so f is not in L^∞.", notes);
                    case LimitOutcome.Finite when limit.Value is { } v && NumericalOperations.TryConstant(v, out var number):
                        candidates.Add((number, v));
                        break;
                    default:
                        if (end is not null && PiecewiseIntegrals.IsProper(piece, x) && DoubleFunction.TryCompile(piece.Body, x, out var g, out _))
                        {
                            exact = false;
                            notes.Add("A one-sided limit was not decided symbolically; the continuous value at the end of the piece was used.");
                            candidates.Add((g(end == piece.Lower ? piece.Lo : piece.Hi), null));
                            break;
                        }
                        return NormOutcome.Refusal(Membership.Undecided, FunctionSpaceCodes.UndecidedMembership,
                            "Whether f is essentially bounded was not decided: a one-sided limit of |f| at an end of a piece is unknown.", [.. notes, limit.Diagnostic ?? ""]);
                }
            }
            var derivative = new CalculusDifferentiator().Differentiate(piece.Body, x);
            var flat = !Ex.Mentions(piece.Body, x) || (derivative.Expression is { } dx && Ex.IsZero(Ex.SimplifyKeeping(dx, [])));
            ImmutableArray<Singularity> roots = [];
            var complete = true;
            ImmutableArray<string> rootNotes = [];
            if (!flat && derivative.Expression is { } slope) (roots, complete, rootNotes) = SingularityAnalyzer.RootsOf(slope, x, new CalculusInterval(piece.Lower, piece.Upper, false, false));
            else if (!flat) { complete = false; rootNotes = ["The derivative was not computed."]; }
            if (!flat && (!complete || !derivative.IsExact || derivative.Expression is null))
            {
                exact = false;
                notes.AddRange(rootNotes);
                if (!piece.IsBounded)
                    return NormOutcome.Refusal(Membership.Undecided, FunctionSpaceCodes.UndecidedMembership,
                        "The critical points of |f| on an unbounded piece were not found completely, so the supremum was not decided.", notes);
                if (DoubleFunction.TryCompile(piece.Body, x, out var h, out _))
                {
                    notes.Add("The critical points were not found completely, so the piece was also sampled on a grid; the value is an estimate.");
                    candidates.AddRange(GridMaxima(h, piece.Lo, piece.Hi).Select(static v => (v, (ExpressionNode?)null)));
                }
            }
            foreach (var root in roots)
            {
                if (!(root.Approximation > piece.Lo && root.Approximation < piece.Hi)) continue;
                var at = Ex.SimplifyKeeping(Ex.Substitute(piece.Body, x, root.Point), []);
                if (NumericalOperations.TryConstant(at, out var number)) candidates.Add((number, at));
                else { exact = false; if (DoubleFunction.TryCompile(piece.Body, x, out var k, out _)) candidates.Add((k(root.Approximation), null)); }
            }
            foreach (var (value, closed) in candidates)
            {
                if (value > best + 1e-14 * Math.Max(1, Math.Abs(best))) { best = value; bestClosed = closed; }
                else if (Math.Abs(value - best) <= 1e-14 * Math.Max(1, Math.Abs(best)) && bestClosed is null) bestClosed = closed;
            }
        }
        var status = exact && bestClosed is not null ? ApproximationStatus.Exact : ApproximationStatus.Estimate;
        return new(Membership.Member, best, bestClosed, status, 0, null, "", [.. notes.Where(n => n.Length > 0).Distinct(StringComparer.Ordinal)]);
    }

    /// <summary>The local maxima of a continuous function on a grid of 2000 cells, each refined by golden-section search inside its cell pair.</summary>
    private static IEnumerable<double> GridMaxima(Func<double, double> h, double lo, double hi)
    {
        const int cells = 2000;
        var xs = Enumerable.Range(0, cells + 1).Select(i => lo + (hi - lo) * i / cells).ToArray();
        var ys = xs.Select(h).ToArray();
        for (var i = 1; i < cells; i++)
        {
            if (!(ys[i] >= ys[i - 1] && ys[i] >= ys[i + 1])) continue;
            double a = xs[i - 1], b = xs[i + 1];
            var ratio = (Math.Sqrt(5) - 1) / 2;
            for (var step = 0; step < 100 && b - a > 1e-15 * Math.Max(1, Math.Abs(a)); step++)
            {
                var c = b - ratio * (b - a);
                var d = a + ratio * (b - a);
                if (h(c) >= h(d)) b = d; else a = c;
            }
            var peak = h(0.5 * (a + b));
            if (double.IsFinite(peak)) yield return Math.Max(peak, ys[i]);
        }
    }

    // ---- inner product ---------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// ⟨f, g⟩_w = ∫ f·g·w for real f and g. Both functions must be in L²_w first; then the integral converges absolutely by Cauchy–Schwarz, so a
    /// numerical value may be taken even on an improper piece.
    /// </summary>
    internal static NormOutcome Inner(ExpressionNode f, ExpressionNode g, string x, ExpressionNode? a, ExpressionNode? b, ExpressionNode? weight = null,
        int maximumPieces = PiecewiseIntegrals.DefaultMaximumPieces, int maximumPanels = PiecewiseIntegrals.DefaultMaximumPanels)
    {
        foreach (var (h, name) in new[] { (f, "first"), (g, "second") })
        {
            var norm = Lp(h, x, a, b, new Rational(2, 1), weight, maximumPieces, maximumPanels);
            if (!norm.IsMember)
                return norm with { Message = $"The {name} function: " + norm.Message, Notes = norm.Notes.Add(ConventionNote) };
        }
        return ProductIntegral(Ex.Mul(f, g), x, a, b, weight, maximumPieces, maximumPanels);
    }

    /// <summary>
    /// ∫ h·w for a product h of two functions already shown to be in L²_w, so that the integral converges absolutely and a numerical value may be
    /// taken even on an improper piece.
    /// </summary>
    internal static NormOutcome ProductIntegral(ExpressionNode product, string x, ExpressionNode? a, ExpressionNode? b, ExpressionNode? weight = null,
        int maximumPieces = PiecewiseIntegrals.DefaultMaximumPieces, int maximumPanels = PiecewiseIntegrals.DefaultMaximumPanels)
    {
        if (weight is not null) product = Ex.Mul(product, weight);
        var split = PiecewiseIntegrals.Split(product, x, a, b, maximumPieces);
        var integral = PiecewiseIntegrals.Integrate(split, x, maximumPanels, absolutelyConvergent: true);
        if (integral.Verdict == IntegralVerdict.ResourceLimited)
            return NormOutcome.Refusal(Membership.Undecided, FunctionSpaceCodes.ResourceLimited,
                string.Create(CultureInfo.InvariantCulture, $"The inner product integral did not finish within its limits; the estimate so far is {integral.Value:G10}."), integral.Notes, integral.Value);
        if (!integral.IsFinite)
            return NormOutcome.Refusal(Membership.Undecided, FunctionSpaceCodes.UndecidedMembership, "The inner product integral was not evaluated although both functions are square-integrable.", integral.Notes);
        return new(Membership.Member, integral.Value, integral.Closed, integral.Status, integral.ErrorEstimate, null, "", [ConventionNote, .. integral.Notes]);
    }

    // ---- Sobolev ---------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// ‖u‖_{H^k} (or the seminorm |u|_{H^k}, which keeps only the order-k term) on an interval, with an optional weight on every term. The value
    /// carries the squared norm in its notes.
    /// </summary>
    internal static NormOutcome Sobolev(ExpressionNode u, string x, ExpressionNode? a, ExpressionNode? b, int k, ExpressionNode? weight = null, bool seminorm = false,
        int maximumPieces = PiecewiseIntegrals.DefaultMaximumPieces, int maximumPanels = PiecewiseIntegrals.DefaultMaximumPanels)
    {
        if (k < 0 || k > MaximumSobolevOrder)
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, $"The Sobolev order must be a whole number from 0 to {MaximumSobolevOrder}.");
        CheckWeight(weight, x, a, b);
        var split = PiecewiseIntegrals.Split(u, x, a, b, maximumPieces);
        var notes = new List<string>(split.Notes);
        var derivatives = Derivatives(split, x, k, notes);
        var space = "H^" + k.ToString(CultureInfo.InvariantCulture);
        var statuses = new List<ApproximationStatus> { split.Complete ? ApproximationStatus.Exact : ApproximationStatus.Estimate };
        var total = 0.0;
        var error = 0.0;
        var valueMissing = false;
        ExpressionNode? closed = Ex.Int(0);
        for (var j = seminorm ? k : 0; j <= k; j++)
        {
            for (var i = 0; i < split.Pieces.Length; i++)
            {
                var piece = split.Pieces[i];
                var term = Ex.Pow(derivatives[i][j], 2);
                if (weight is not null) term = Ex.Mul(term, weight);
                var part = PiecewiseIntegrals.Integrate(term, x, piece.Lower, piece.Upper, maximumPieces, maximumPanels, nonNegative: true);
                notes.AddRange(part.Notes);
                switch (part.Verdict)
                {
                    case IntegralVerdict.PositiveInfinity:
                        return NormOutcome.Refusal(Membership.NotMember, FunctionSpaceCodes.NotInSpace,
                            $"The derivative of order {j} is not square-integrable on ({PiecewiseIntegrals.Show(piece)}), so u is not in H^{k}.", notes);
                    case IntegralVerdict.Undecided:
                        return NormOutcome.Refusal(Membership.Undecided, FunctionSpaceCodes.UndecidedMembership,
                            $"Whether the derivative of order {j} is square-integrable on ({PiecewiseIntegrals.Show(piece)}) was not decided.", notes);
                    case IntegralVerdict.ResourceLimited when part.ShownFinite:
                        // Finite by comparison with a power, so membership still holds; only the value is missing.
                        valueMissing = true;
                        continue;
                    case IntegralVerdict.ResourceLimited:
                        return NormOutcome.Refusal(Membership.Undecided, FunctionSpaceCodes.ResourceLimited,
                            $"The integral of the derivative of order {j} squared did not finish within its limits.", notes);
                }
                total += part.Value;
                error += part.ErrorEstimate;
                statuses.Add(part.Status);
                closed = closed is not null && part.Closed is not null ? Ex.Add(closed, part.Closed) : null;
            }
        }
        // Every lower derivative must be continuous across each breakpoint for the next weak derivative to be a function.
        for (var i = 0; i + 1 < split.Pieces.Length; i++)
        {
            var point = split.Pieces[i].Upper!;
            for (var j = 0; j < k; j++)
            {
                var jump = Jump(derivatives[i][j], derivatives[i + 1][j], x, point);
                if (jump is null)
                    return NormOutcome.Refusal(Membership.Undecided, FunctionSpaceCodes.UndecidedMembership,
                        $"The one-sided limits of the derivative of order {j} at {x} = {Ui.ReadableMathFormatter.Format(point)} were not decided, so membership in H^{k} is undecided.", notes);
                if (jump.Value)
                    return NormOutcome.Refusal(Membership.NotMember, FunctionSpaceCodes.NotInSpace,
                        $"The derivative of order {j} jumps at {x} = {Ui.ReadableMathFormatter.Format(point)}, so the weak derivative of order {j + 1} contains a point mass and u is not in H^{k}.", notes);
            }
        }
        if (split.Pieces.Length > 1 && k > 0) notes.Add("The value of u or its derivatives at a breakpoint does not affect weak derivatives.");
        if (valueMissing)
            return new(Membership.Member, double.NaN, null, ApproximationStatus.ResourceLimited, 0, FunctionSpaceCodes.ResourceLimited,
                $"Every squared derivative integral is finite, some only by comparison with a power, so u is in {space}, but the value of the {(seminorm ? "seminorm" : "norm")} did not finish within its limits.",
                [.. notes.Distinct(StringComparer.Ordinal)]);
        var status = ApproximationStatuses.Weakest(statuses);
        if (closed is not null) closed = Ex.SimplifyKeeping(closed, []);
        var squared = closed is null ? total.ToString("G15", CultureInfo.InvariantCulture) : Ui.ReadableMathFormatter.Format(closed);
        notes.Insert(0, $"The squared {(seminorm ? "seminorm" : "norm")} in {space} is {squared}.");
        var root = closed is null ? null : Ex.SimplifyKeeping(Ex.Fn("sqrt", closed), []);
        return new(Membership.Member, Math.Sqrt(total), root, status, error, null, "", [.. notes.Distinct(StringComparer.Ordinal)]);
    }

    private static List<ExpressionNode[]> Derivatives(PieceSplit split, string x, int k, List<string> notes)
    {
        var all = new List<ExpressionNode[]>();
        var differentiator = new CalculusDifferentiator();
        foreach (var piece in split.Pieces)
        {
            var row = new ExpressionNode[k + 1];
            row[0] = piece.Body;
            for (var j = 1; j <= k; j++)
            {
                var d = differentiator.Differentiate(row[j - 1], x);
                if (!d.IsExact || d.Expression is null) throw new FunctionSpaceRefusal(FunctionSpaceCodes.UndecidedMembership, "A classical derivative on one piece was not computed exactly.");
                row[j] = Ex.SimplifyKeeping(d.Expression, []);
            }
            all.Add(row);
        }
        return all;
    }

    /// <summary>True when the one-sided limits differ, false when they agree, null when either is undecided or infinite.</summary>
    internal static bool? Jump(ExpressionNode left, ExpressionNode right, string x, ExpressionNode point)
    {
        var l = OneSided(left, x, point, LimitDirection.FromLeft);
        var r = OneSided(right, x, point, LimitDirection.FromRight);
        if (l is null || r is null) return null;
        if (LimitEquality.SameValue(l, r)) return false;
        if (NumericalOperations.TryConstant(l, out var lv) && NumericalOperations.TryConstant(r, out var rv))
            return Math.Abs(lv - rv) > 1e-12 * Math.Max(1, Math.Max(Math.Abs(lv), Math.Abs(rv))) ? true : null;
        return null;
    }

    internal static ExpressionNode? OneSided(ExpressionNode body, string x, ExpressionNode point, LimitDirection side)
    {
        try
        {
            var limit = CalculusLimits.Evaluate(LimitRequest.At(body, x, point, side));
            return limit.Outcome == LimitOutcome.Finite ? limit.Value : null;
        }
        catch (Exception e) when (e is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException) { return null; }
    }

    /// <summary>
    /// The weak derivative of a piecewise smooth u on an interval, as a piecewise expression of the classical derivatives. It exists as a function
    /// only when u is continuous across every breakpoint and its derivative is integrable next to each one.
    /// </summary>
    internal static (ExpressionNode? Derivative, string? Code, string Message, ImmutableArray<string> Notes) WeakDerivative(ExpressionNode u, string x, ExpressionNode? a, ExpressionNode? b,
        int maximumPieces = PiecewiseIntegrals.DefaultMaximumPieces)
    {
        var split = PiecewiseIntegrals.Split(u, x, a, b, maximumPieces);
        var notes = new List<string>(split.Notes);
        var derivatives = Derivatives(split, x, 1, notes);
        for (var i = 0; i + 1 < split.Pieces.Length; i++)
        {
            var point = split.Pieces[i].Upper!;
            var jump = Jump(derivatives[i][0], derivatives[i + 1][0], x, point);
            var at = Ui.ReadableMathFormatter.Format(point);
            if (jump is null) return (null, FunctionSpaceCodes.UndecidedMembership, $"The one-sided limits of u at {x} = {at} were not decided, so the weak derivative was not decided.", [.. notes]);
            if (jump.Value) return (null, FunctionSpaceCodes.NotInSpace, $"u jumps at {x} = {at}, so its distributional derivative has a point mass there and is not a function.", [.. notes]);
            foreach (var (piece, d, side) in new[] { (split.Pieces[i], derivatives[i][1], 0), (split.Pieces[i + 1], derivatives[i + 1][1], 1) })
            {
                var near = Ex.Rat(PiecewiseIntegrals.SampleOf(piece.Lo, piece.Hi));
                var check = PiecewiseIntegrals.Integrate(Ex.Fn("abs", d), x, side == 0 ? near : point, side == 0 ? point : near, maximumPieces);
                if (check.Verdict == IntegralVerdict.PositiveInfinity) return (null, FunctionSpaceCodes.NotInSpace, $"The classical derivative is not integrable next to {x} = {at}, so u has no weak derivative there.", [.. notes]);
                if (check.Verdict != IntegralVerdict.Finite) return (null, FunctionSpaceCodes.UndecidedMembership, $"Whether the derivative is integrable next to {x} = {at} was not decided.", [.. notes]);
            }
        }
        if (split.Pieces.Length == 1) return (derivatives[0][1], null, "", [.. notes]);
        var branches = new List<PiecewiseExpression.Branch>();
        for (var i = 0; i + 1 < split.Pieces.Length; i++)
            branches.Add(new PiecewiseExpression.Branch(new BinaryExpression("<", Ex.Sym(x), split.Pieces[i].Upper!), derivatives[i][1]));
        notes.Add("The value of the weak derivative at a breakpoint is arbitrary; any choice gives the same function in L¹_loc.");
        return (new PiecewiseExpression(branches, derivatives[^1][1]), null, "", [.. notes]);
    }
}
