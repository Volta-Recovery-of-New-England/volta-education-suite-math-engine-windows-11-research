using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.FunctionSpaces;

/// <summary>
/// How the ends of [a, b] are treated. <see cref="RiemannStieltjes"/> uses the values α(a) and α(b) themselves, as Riemann–Stieltjes sums do.
/// The other four integrate against the Lebesgue–Stieltjes measure of α over the closed, open or half-open interval, whose atom at a point c is
/// α(c+) − α(c−) whatever value α takes at c.
/// </summary>
internal enum StieltjesConvention { RiemannStieltjes, Closed, Open, LeftOpen, RightOpen }

/// <summary>A Stieltjes integral with its total variation and the parts it was built from.</summary>
internal sealed record StieltjesOutcome(double Value, ExpressionNode? Closed, ApproximationStatus Status, double ErrorEstimate, double TotalVariation, ExpressionNode? VariationClosed,
    ImmutableArray<string> Notes);

/// <summary>
/// Riemann–Stieltjes and Lebesgue–Stieltjes integrals ∫ f dα for an integrator of bounded variation that is piecewise smooth with finitely many
/// jumps: the value is ∫ f α′ dx over the smooth pieces plus Σ f(c)·Δα(c) over the jumps, and the total variation is ∫ |α′| dx + Σ |Δα|. The
/// pieces, integrals and one-sided limits come from <see cref="PiecewiseIntegrals"/>, the definite integrator and the limit evaluator. For a
/// Riemann–Stieltjes integral, a point where f and α are both discontinuous from the same side makes the integral fail to exist. The Cantor
/// function is a declared integrator: its derivative is zero almost everywhere, so ∫ f α′ dx is never used, and polynomial integrands over an
/// interval covering [0, 1] are integrated from its exact moments.
/// </summary>
internal static class StieltjesIntegrals
{
    internal const string CantorName = "cantor";

    internal static StieltjesConvention Convention(string word) => word.ToLowerInvariant() switch
    {
        "rs" => StieltjesConvention.RiemannStieltjes,
        "closed" => StieltjesConvention.Closed,
        "open" => StieltjesConvention.Open,
        "leftopen" => StieltjesConvention.LeftOpen,
        "rightopen" => StieltjesConvention.RightOpen,
        _ => throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidEndpointConvention,
            "The endpoint convention must be rs (Riemann–Stieltjes, using α(a) and α(b)), closed for [a, b], open for (a, b), leftopen for (a, b] or rightopen for [a, b)."),
    };

    internal static string Describe(StieltjesConvention convention) => convention switch
    {
        StieltjesConvention.RiemannStieltjes => "Riemann–Stieltjes: the end terms use α(a) and α(b), so a jump at a counts α(a+) − α(a) and a jump at b counts α(b) − α(b−).",
        StieltjesConvention.Closed => "Lebesgue–Stieltjes over [a, b]: atoms at both ends count in full, α(c+) − α(c−).",
        StieltjesConvention.Open => "Lebesgue–Stieltjes over (a, b): atoms at the ends do not count.",
        StieltjesConvention.LeftOpen => "Lebesgue–Stieltjes over (a, b]: the atom at b counts in full and the atom at a does not.",
        _ => "Lebesgue–Stieltjes over [a, b): the atom at a counts in full and the atom at b does not.",
    };

    // ---- point values and one-sided limits -------------------------------------------------------------------------------------------------------

    /// <summary>The value of an expression at a point, choosing piecewise branches at that exact point; null where it is not defined.</summary>
    internal static ExpressionNode? ValueAt(ExpressionNode expression, string x, ExpressionNode point)
    {
        if (!Ex.TryRational(point, out var exact))
        {
            if (!NumericalOperations.TryConstant(point, out var approximate)) return null;
            var denominator = BigInteger.Pow(2, 60);
            exact = new Rational(new BigInteger(Math.Round(approximate * (double)denominator)), denominator);
        }
        ExpressionNode? Choose(ExpressionNode node)
        {
            if (node is PiecewiseExpression piecewise)
            {
                foreach (var branch in piecewise.Branches)
                {
                    var set = DoubleFunction.ConditionSet(branch.Condition, x);
                    if (set is null) return null;
                    if (set.Contains(exact)) return Choose(branch.Value);
                }
                return piecewise.Otherwise is null ? null : Choose(piecewise.Otherwise);
            }
            if (node.Children.IsDefaultOrEmpty) return node;
            var children = ImmutableArray.CreateBuilder<ExpressionNode>(node.Children.Length);
            foreach (var child in node.Children)
            {
                if (Choose(child) is not { } chosen) return null;
                children.Add(chosen);
            }
            var rebuilt = Symbolics.SymbolicTraversal.Rebuild(node, children.MoveToImmutable());
            // The Heaviside step H(u) is 1 for u > 0 and 0 for u < 0; at u = 0 it has no value, as for the generalized function it stands for.
            if (rebuilt is FunctionExpression { Name: "hside", Arguments.Length: 1 } heaviside)
            {
                var argument = Ex.SimplifyKeeping(Ex.Substitute(heaviside.Arguments[0], x, point), []);
                var sign = Ex.TryRational(argument, out var r) ? r.Numerator.Sign
                    : NumericalOperations.TryConstant(argument, out var u) && double.IsFinite(u) ? Math.Sign(u) : 0;
                return sign == 0 ? null : Ex.Int(sign > 0 ? 1 : 0);
            }
            // floor and ceil are read only from an exact rational argument, since a rounded one could sit on the wrong side of a whole number.
            if (rebuilt is FunctionExpression { Name: "floor" or "ceil" or "ceiling", Arguments.Length: 1 } step && Ex.Mentions(step.Arguments[0], x))
            {
                if (!Ex.TryRational(Ex.SimplifyKeeping(Ex.Substitute(step.Arguments[0], x, point), []), out var r)) return null;
                var whole = BigInteger.Divide(r.Numerator, r.Denominator);
                if (whole * r.Denominator > r.Numerator) whole -= 1;
                if (step.Name != "floor" && whole * r.Denominator != r.Numerator) whole += 1;
                return Ex.Rat(new Rational(whole, BigInteger.One));
            }
            return rebuilt;
        }
        if (Choose(expression) is not { } resolved) return null;
        var value = Ex.SimplifyKeeping(Ex.Substitute(resolved, x, point), []);
        return NumericalOperations.TryConstant(value, out _) ? value : null;
    }

    private static LimitResult Limit(ExpressionNode body, string x, ExpressionNode point, LimitDirection side)
    {
        var request = LimitRequest.At(body, x, point, side);
        try { return CalculusLimits.Evaluate(request); }
        catch (Exception e) when (e is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return LimitResult.Refused(request, CalculusStatus.Unevaluated, e.Message);
        }
    }

    /// <summary>A finite one-sided limit of α, or the refusal its outcome calls for.</summary>
    private static ExpressionNode IntegratorLimit(ExpressionNode body, string x, ExpressionNode point, LimitDirection side)
    {
        var limit = Limit(body, x, point, side);
        var where = $"{x} = {Ui.ReadableMathFormatter.Format(point)}";
        return limit.Outcome switch
        {
            LimitOutcome.Finite when limit.Value is { } v && NumericalOperations.TryConstant(v, out _) => v,
            LimitOutcome.PositiveInfinity or LimitOutcome.NegativeInfinity => throw new FunctionSpaceRefusal(FunctionSpaceCodes.NotBoundedVariation,
                $"The integrator is unbounded near {where}, so it is not of bounded variation."),
            LimitOutcome.Oscillatory => throw new FunctionSpaceRefusal(FunctionSpaceCodes.NotBoundedVariation,
                $"The integrator oscillates without a limit near {where}, so it is not of bounded variation."),
            _ => throw new FunctionSpaceRefusal(FunctionSpaceCodes.UnsupportedIntegrator,
                $"A one-sided limit of the integrator at {where} was not decided, so its jump there is unknown."),
        };
    }

    private static double D(ExpressionNode node) => NumericalOperations.TryConstant(node, out var v) ? v : double.NaN;

    private static bool Same(ExpressionNode a, ExpressionNode b) => LimitEquality.SameValue(a, b) || Math.Abs(D(a) - D(b)) <= 1e-13 * Math.Max(1, Math.Max(Math.Abs(D(a)), Math.Abs(D(b))));

    // ---- the integral ----------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// True when α becomes a smooth formula the engine can evaluate on every piece once its steps are split off: floor and ceil of an affine
    /// argument, and the sign and Heaviside steps, are constant between their jumps on a bounded interval. A refusal from the split becomes the
    /// diagnostic, except a resource limit, which stays one.
    /// </summary>
    private static bool Steps(ExpressionNode alpha, string x, ExpressionNode? a, ExpressionNode? b, int maximumPieces, ref string diagnostic)
    {
        try
        {
            var split = PiecewiseIntegrals.Split(alpha, x, a, b, maximumPieces);
            return split.Pieces.All(piece => DoubleFunction.TryCompile(piece.Body, x, out _, out _));
        }
        catch (FunctionSpaceRefusal refusal) when (refusal.Code != FunctionSpaceCodes.ResourceLimited)
        {
            diagnostic = refusal.Message;
            return false;
        }
    }

    /// <summary>
    /// ∫ f dα over [a, b]; a null end is infinite. With no convention given the Riemann–Stieltjes rules apply, but a jump of α at a finite end is
    /// refused, because its contribution depends on the convention.
    /// </summary>
    internal static StieltjesOutcome Integrate(ExpressionNode f, ExpressionNode alpha, string x, ExpressionNode? a, ExpressionNode? b,
        StieltjesConvention? convention = null, int maximumPieces = PiecewiseIntegrals.DefaultMaximumPieces,
        int maximumPanels = PiecewiseIntegrals.DefaultMaximumPanels)
    {
        var lo = PiecewiseIntegrals.Bound(a, double.NegativeInfinity);
        var hi = PiecewiseIntegrals.Bound(b, double.PositiveInfinity);
        if (!(lo < hi)) throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, "The interval needs a lower end below the upper end.");
        if (alpha.TraversePreOrder().OfType<FunctionExpression>().Any(static n => n.Name == CantorName))
            return Cantor(f, alpha, x, a, b, lo, hi);
        if (!DoubleFunction.TryCompile(alpha, x, out _, out var diagnostic) && !Steps(alpha, x, a, b, maximumPieces, ref diagnostic))
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.UnsupportedIntegrator,
                "The integrator is not a piecewise smooth function of " + x + " that the engine can evaluate: " + diagnostic);
        var bound = FunctionNorms.EssentialSupremum(f, x, a, b, maximumPieces);
        if (bound.Membership == Membership.NotMember && a is not null && b is not null)
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, "The integrand must be bounded on [a, b]: " + bound.Message);

        var rules = convention ?? StieltjesConvention.RiemannStieltjes;
        var notes = new List<string> { "Convention: " + (convention is null ? "none given, so " : "") + Describe(rules) };
        var statuses = new List<ApproximationStatus>();
        var alphaSplit = PiecewiseIntegrals.Split(alpha, x, a, b, maximumPieces);
        if (!alphaSplit.Complete) { statuses.Add(ApproximationStatus.Estimate); notes.AddRange(alphaSplit.Notes); }
        var fSplit = PiecewiseIntegrals.Split(f, x, a, b, maximumPieces);
        if (!fSplit.Complete) { statuses.Add(ApproximationStatus.Estimate); notes.AddRange(fSplit.Notes); }
        if (bound.Membership == Membership.NotMember)
        {
            // On an infinite interval f may grow at infinity, as x does in E[X] = ∫ x dF; it must still be bounded near every finite point, and
            // ∫ |f α′| dx must converge on each piece below.
            foreach (var piece in fSplit.Pieces)
                foreach (var (end, side) in new[] { (piece.Lower, LimitDirection.FromRight), (piece.Upper, LimitDirection.FromLeft) })
                    if (end is not null && FunctionNorms.OneSided(piece.Body, x, end, side) is null)
                        throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument,
                            $"The integrand must be bounded near every finite point, but its limit at {x} = {Ui.ReadableMathFormatter.Format(end)} is not finite.");
            notes.Add("The integrand is unbounded only towards infinity, so the integral is the improper one and must converge absolutely.");
        }

        // The one-sided limits of α at its breakpoints and finite ends come first: an unbounded or oscillating α is not of bounded variation.
        var breaks = new List<(ExpressionNode Point, ExpressionNode Left, ExpressionNode Right)>();
        for (var i = 0; i + 1 < alphaSplit.Pieces.Length; i++)
        {
            var point = alphaSplit.Pieces[i].Upper!;
            breaks.Add((point, IntegratorLimit(alphaSplit.Pieces[i].Body, x, point, LimitDirection.FromLeft),
                IntegratorLimit(alphaSplit.Pieces[i + 1].Body, x, point, LimitDirection.FromRight)));
        }
        var alphaAPlus = a is null ? null : IntegratorLimit(alphaSplit.Pieces[0].Body, x, a, LimitDirection.FromRight);
        var alphaBMinus = b is null ? null : IntegratorLimit(alphaSplit.Pieces[^1].Body, x, b, LimitDirection.FromLeft);

        // The absolutely continuous part: ∫ f α′ dx on each smooth piece of α, and the variation ∫ |α′| dx.
        var differentiator = new CalculusDifferentiator();
        double value = 0, variation = 0, error = 0;
        ExpressionNode? closed = Ex.Int(0), variationClosed = Ex.Int(0);
        foreach (var piece in alphaSplit.Pieces)
        {
            var slope = differentiator.Differentiate(piece.Body, x);
            if (!slope.IsExact || slope.Expression is null)
                throw new FunctionSpaceRefusal(FunctionSpaceCodes.UnsupportedIntegrator, "The derivative of the integrator on (" + PiecewiseIntegrals.Show(piece) + ") was not computed exactly.");
            var derivative = Ex.SimplifyKeeping(slope.Expression, []);
            if (Ex.IsZero(derivative)) continue;
            var length = FunctionNorms.Lp(derivative, x, piece.Lower, piece.Upper, Rational.One, null, maximumPieces, maximumPanels);
            if (length.Membership == Membership.NotMember)
                throw new FunctionSpaceRefusal(FunctionSpaceCodes.NotBoundedVariation,
                    $"The integral of |α′| diverges on ({PiecewiseIntegrals.Show(piece)}), so the integrator is not of bounded variation.");
            if (!length.IsMember && UnboundedOscillation(piece.Body, x, piece) is { } proof)
                throw new FunctionSpaceRefusal(FunctionSpaceCodes.NotBoundedVariation, proof);
            if (!length.IsMember)
                throw new FunctionSpaceRefusal(length.Code == FunctionSpaceCodes.ResourceLimited ? FunctionSpaceCodes.ResourceLimited : FunctionSpaceCodes.UnsupportedIntegrator,
                    "The variation of the integrator was not decided: " + length.Message);
            variation += length.Value;
            statuses.Add(length.Status);
            variationClosed = variationClosed is not null && length.Closed is not null ? Ex.Add(variationClosed, length.Closed) : null;
            // With f bounded and α′ integrable on the piece, f·α′ is absolutely integrable there; otherwise that is checked first.
            var absolutelyConvergent = bound.IsMember;
            if (bound.Membership == Membership.NotMember)
            {
                var weighted = FunctionNorms.Lp(Ex.Mul(f, derivative), x, piece.Lower, piece.Upper, Rational.One, null, maximumPieces, maximumPanels);
                if (weighted.Membership == Membership.NotMember)
                    throw new FunctionSpaceRefusal(FunctionSpaceCodes.DoesNotExist,
                        $"The integral of |f α′| diverges on ({PiecewiseIntegrals.Show(piece)}), so the improper Stieltjes integral does not converge absolutely and has no Lebesgue–Stieltjes value.");
                if (!weighted.IsMember)
                    throw new FunctionSpaceRefusal(weighted.Code == FunctionSpaceCodes.ResourceLimited ? FunctionSpaceCodes.ResourceLimited : FunctionSpaceCodes.UndecidedMembership,
                        "Whether the improper integral converges absolutely was not decided: " + weighted.Message);
                absolutelyConvergent = true;
            }
            var part = PiecewiseIntegrals.Integrate(PiecewiseIntegrals.Split(Ex.Mul(f, derivative), x, piece.Lower, piece.Upper, maximumPieces), x, maximumPanels,
                absolutelyConvergent);
            if (part.Verdict == IntegralVerdict.ResourceLimited)
                throw new FunctionSpaceRefusal(FunctionSpaceCodes.ResourceLimited,
                    string.Create(CultureInfo.InvariantCulture, $"The integral of f·α′ did not finish within its limits; the estimate so far for that piece is {part.Value:G10}."));
            if (!part.IsFinite)
                throw new FunctionSpaceRefusal(FunctionSpaceCodes.UnsupportedIntegrator, "The integral of f·α′ on (" + PiecewiseIntegrals.Show(piece) + ") was not evaluated.");
            value += part.Value;
            error += part.ErrorEstimate;
            statuses.Add(part.Status);
            closed = closed is not null && part.Closed is not null ? Ex.Add(closed, part.Closed) : null;
            notes.AddRange(part.Notes);
        }
        notes.Add(string.Create(CultureInfo.InvariantCulture, $"The absolutely continuous part ∫ f α′ dx is {value:G15}."));

        // The variation a point adds is |Δα| for an atom; for Riemann–Stieltjes with α(c) off the segment from α(c−) to α(c+), it is the longer
        // path |α(c) − α(c−)| + |α(c+) − α(c)|, which a value of α at the point changes although the integral does not.
        void AddJump(ExpressionNode point, ExpressionNode jump, string label, ExpressionNode? pointVariation = null)
        {
            var pathLength = pointVariation ?? Ex.Fn("abs", jump);
            if (!Same(pathLength, Ex.Int(0)))
            {
                variation += Math.Abs(D(pathLength));
                variationClosed = variationClosed is null ? null : Ex.Add(variationClosed, pathLength);
            }
            if (Same(jump, Ex.Int(0))) return;
            var fValue = ValueAt(f, x, point) ?? throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument,
                $"The integrand has no value at {x} = {Ui.ReadableMathFormatter.Format(point)}, where the integrator jumps.");
            var term = Ex.SimplifyKeeping(Ex.Mul(fValue, jump), []);
            value += D(term);
            closed = closed is null ? null : Ex.Add(closed, term);
            notes.Add($"{label} at {x} = {Ui.ReadableMathFormatter.Format(point)}: f·Δα = {Ui.ReadableMathFormatter.Format(fValue)} × {Ui.ReadableMathFormatter.Format(Ex.SimplifyKeeping(jump, []))}.");
        }

        // Interior jumps: the atom α(c+) − α(c−) under every convention.
        foreach (var (point, left, right) in breaks)
        {
            ExpressionNode? pointVariation = null;
            if (rules == StieltjesConvention.RiemannStieltjes)
            {
                var atPoint = ValueAt(alpha, x, point) ?? throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument,
                    $"A Riemann–Stieltjes integral needs α at every point, but α has no value at {x} = {Ui.ReadableMathFormatter.Format(point)}; a Lebesgue–Stieltjes convention does not.");
                var alphaLeft = !Same(left, atPoint);
                var alphaRight = !Same(right, atPoint);
                if (alphaLeft || alphaRight) CheckCommon(f, fSplit, x, point, lo, hi, alphaLeft, alphaRight, notes);
                pointVariation = Ex.Add(Ex.Fn("abs", Ex.Sub(atPoint, left)), Ex.Fn("abs", Ex.Sub(right, atPoint)));
            }
            AddJump(point, Ex.Sub(right, left), "Jump", pointVariation);
        }

        // The finite ends, according to the convention.
        if (rules == StieltjesConvention.RiemannStieltjes)
        {
            ExpressionNode EndValue(ExpressionNode end, string name) => ValueAt(alpha, x, end) ?? throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidEndpointConvention,
                $"The Riemann–Stieltjes convention uses α({name}), but α has no value at {x} = {Ui.ReadableMathFormatter.Format(end)}; choose closed, open, leftopen or rightopen.");
            void Unrecorded(ExpressionNode end)
            {
                if (convention is null)
                    throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidEndpointConvention,
                        $"The integrator jumps at the end {x} = {Ui.ReadableMathFormatter.Format(end)}, and that jump counts differently under each convention; give one of rs, closed, open, leftopen or rightopen.");
            }
            if (a is not null && alphaAPlus is not null)
            {
                var alphaA = EndValue(a, "a");
                if (!Same(alphaAPlus, alphaA))
                {
                    Unrecorded(a);
                    CheckCommon(f, fSplit, x, a, lo, hi, alphaLeft: false, alphaRight: true, notes);
                    AddJump(a, Ex.Sub(alphaAPlus, alphaA), "End term");
                }
            }
            if (b is not null && alphaBMinus is not null)
            {
                var alphaB = EndValue(b, "b");
                if (!Same(alphaBMinus, alphaB))
                {
                    Unrecorded(b);
                    CheckCommon(f, fSplit, x, b, lo, hi, alphaLeft: true, alphaRight: false, notes);
                    AddJump(b, Ex.Sub(alphaB, alphaBMinus), "End term");
                }
            }
        }
        else
        {
            if (a is not null && alphaAPlus is not null && rules is StieltjesConvention.Closed or StieltjesConvention.RightOpen)
                AddJump(a, Ex.Sub(alphaAPlus, OutsideLimit(alpha, x, a, -1, maximumPieces)), "Atom");
            if (b is not null && alphaBMinus is not null && rules is StieltjesConvention.Closed or StieltjesConvention.LeftOpen)
                AddJump(b, Ex.Sub(OutsideLimit(alpha, x, b, 1, maximumPieces), alphaBMinus), "Atom");
        }
        if (closed is not null) closed = Ex.SimplifyKeeping(closed, []);
        if (variationClosed is not null) variationClosed = Ex.SimplifyKeeping(variationClosed, []);
        notes.Add($"The total variation of α on the interval is {(variationClosed is null ? variation.ToString("G15", CultureInfo.InvariantCulture) : Ui.ReadableMathFormatter.Format(variationClosed))}.");
        var status = ApproximationStatuses.Weakest(statuses.Count == 0 ? [ApproximationStatus.Exact] : statuses);
        return new(value, closed, status, error, variation, variationClosed, [.. notes.Distinct(StringComparer.Ordinal)]);
    }

    /// <summary>
    /// A proof that α = g·sin(u) or g·cos(u) on a piece is not of bounded variation near a finite end, or null. With t the distance to the end,
    /// g ~ C·t^a and u ~ c·t^(−b) (C, c not 0, b &gt; 0) are confirmed by exact limits. Let s_k be the largest t in the piece where |u| reaches the
    /// k-th level at which sin(u) (or cos(u)) is ±1; those points move monotonically towards the end, the trigonometric factor alternates in sign
    /// across them, and g keeps one sign, so |α(s_k) − α(s_{k+1})| = |g(s_k)| + |g(s_{k+1})| with |g(s_k)| ~ |C|·(|c|/(kπ))^(a/b). The sum of those
    /// differences bounds the variation from below and diverges when a ≤ b, by comparison with Σ k^(−a/b).
    /// </summary>
    private static string? UnboundedOscillation(ExpressionNode body, string x, SmoothPiece piece)
    {
        var factors = new List<ExpressionNode>();
        void Collect(ExpressionNode node, bool divided)
        {
            switch (node)
            {
                case BinaryExpression { Operator: "*" } product: Collect(product.Left, divided); Collect(product.Right, divided); break;
                case BinaryExpression { Operator: "/" } quotient: Collect(quotient.Left, divided); Collect(quotient.Right, !divided); break;
                case UnaryExpression { Operator: "-" } negation: Collect(negation.Operand, divided); break;
                default: factors.Add(divided ? Ex.Div(Ex.Int(1), node) : node); break;
            }
        }
        Collect(body, false);
        var trig = factors.Where(f => f is FunctionExpression { Name: "sin" or "cos", Arguments.Length: 1 } call && Ex.Mentions(call.Arguments[0], x)).ToList();
        if (trig.Count != 1 || trig[0] is not FunctionExpression oscillating) return null;
        var rest = factors.Where(f => !ReferenceEquals(f, oscillating)).ToList();
        var g = rest.Count == 0 ? Ex.Int(1) : rest.Aggregate(Ex.Mul);
        foreach (var lowerEnd in new[] { true, false })
        {
            if ((lowerEnd ? piece.Lower : piece.Upper) is not { } end) continue;
            if (PowerComparison.Order(oscillating.Arguments[0], x, piece, lowerEnd) is not { } uOrder || uOrder >= Rational.Zero) continue;
            if (PowerComparison.Order(g, x, piece, lowerEnd) is not { } a || a > -uOrder) continue;
            var b = -uOrder;
            return $"Near {x} = {Ui.ReadableMathFormatter.Format(end)} the integrator is g·{oscillating.Name}(u) with g of order t^({a}) and u of order t^(−{b}), where t is the distance to the end. "
                + $"Where {oscillating.Name}(u) = ±1 it alternates in sign with size of order k^(−{a / b}) at the k-th such point, and since {a} ≤ {b} the sum of those differences diverges, so the integrator is not of bounded variation.";
        }
        return null;
    }

    /// <summary>The limit of α at an end from outside the interval, which a closed or half-open Lebesgue–Stieltjes convention needs.</summary>
    private static ExpressionNode OutsideLimit(ExpressionNode alpha, string x, ExpressionNode end, int side, int maximumPieces)
    {
        var lower = side < 0 ? Ex.SimplifyKeeping(Ex.Sub(end, Ex.Int(1)), []) : end;
        var upper = side < 0 ? end : Ex.SimplifyKeeping(Ex.Add(end, Ex.Int(1)), []);
        var refusal = $"This convention counts the atom at {x} = {Ui.ReadableMathFormatter.Format(end)}, which needs the limit of α from {(side < 0 ? "the left" : "the right")} there, outside the interval; that limit does not exist, so use rs or a convention that leaves that end open.";
        PieceSplit split;
        try { split = PiecewiseIntegrals.Split(alpha, x, lower, upper, maximumPieces); }
        catch (FunctionSpaceRefusal) { throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidEndpointConvention, refusal); }
        var piece = side < 0 ? split.Pieces[^1] : split.Pieces[0];
        var limit = Limit(piece.Body, x, end, side < 0 ? LimitDirection.FromLeft : LimitDirection.FromRight);
        if (limit.Outcome == LimitOutcome.Finite && limit.Value is { } v && NumericalOperations.TryConstant(v, out _)) return v;
        throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidEndpointConvention, refusal);
    }

    /// <summary>
    /// A Riemann–Stieltjes integral fails to exist where f and α are discontinuous from the same side of a common point. Discontinuities on
    /// opposite sides do not rule out every Riemann–Stieltjes definition, and the engine does not decide them. A side outside [a, b] does not count.
    /// </summary>
    private static void CheckCommon(ExpressionNode f, PieceSplit fSplit, string x, ExpressionNode point, double lo, double hi, bool alphaLeft, bool alphaRight, List<string> notes)
    {
        var p = D(point);
        var where = $"{x} = {Ui.ReadableMathFormatter.Format(point)}";
        var fValue = ValueAt(f, x, point);
        bool? Discontinuous(LimitDirection side)
        {
            if (side == LimitDirection.FromLeft ? p <= lo : p >= hi) return false;
            var piece = side == LimitDirection.FromLeft
                ? fSplit.Pieces.Last(q => q.Lo < p)
                : fSplit.Pieces.First(q => q.Hi > p);
            var limit = FunctionNorms.OneSided(piece.Body, x, point, side);
            return limit is null || fValue is null ? null : !Same(limit, fValue);
        }
        var fLeftOrUnknown = Discontinuous(LimitDirection.FromLeft);
        var fRightOrUnknown = Discontinuous(LimitDirection.FromRight);
        if (fLeftOrUnknown is null || fRightOrUnknown is null)
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.CommonDiscontinuity,
                $"The integrator is discontinuous at {where}, and whether the integrand is continuous there was not decided.");
        bool fLeft = fLeftOrUnknown.Value, fRight = fRightOrUnknown.Value;
        if ((fLeft && alphaLeft) || (fRight && alphaRight))
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.DoesNotExist,
                $"The integrand and the integrator are both discontinuous from the {(fLeft && alphaLeft ? "left" : "right")} at {where}, so the Riemann–Stieltjes integral does not exist.");
        if (fLeft || fRight)
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.CommonDiscontinuity,
                $"The integrand is discontinuous from the {(fLeft ? "left" : "right")} and the integrator from the {(alphaLeft ? "left" : "right")} at {where}; the engine does not decide Riemann–Stieltjes integrals with a common discontinuity on opposite sides.");
        notes.Add($"The integrand is continuous at {where}, where the integrator is discontinuous.");
    }

    // ---- integration by parts ----------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The right side of ∫_a^b f dα = f(b)α(b) − f(a)α(a) − ∫_a^b α df, as a Riemann–Stieltjes integral. The formula holds whenever either side
    /// exists; with a same-side common discontinuity neither does, and the refusal of the swapped integral says so.
    /// </summary>
    internal static StieltjesOutcome ByParts(ExpressionNode f, ExpressionNode alpha, string x, ExpressionNode a, ExpressionNode b)
    {
        var swapped = Integrate(alpha, f, x, a, b, StieltjesConvention.RiemannStieltjes);
        ExpressionNode Need(ExpressionNode e, ExpressionNode at, string name) => ValueAt(e, x, at)
            ?? throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidEndpointConvention, $"Integration by parts needs {name} at {x} = {Ui.ReadableMathFormatter.Format(at)}, where it has no value.");
        var boundary = Ex.Sub(Ex.Mul(Need(f, b, "f"), Need(alpha, b, "α")), Ex.Mul(Need(f, a, "f"), Need(alpha, a, "α")));
        var value = D(boundary) - swapped.Value;
        var closed = swapped.Closed is null ? null : Ex.SimplifyKeeping(Ex.Sub(boundary, swapped.Closed), []);
        return swapped with { Value = value, Closed = closed, Notes = ["Integration by parts: f(b)α(b) − f(a)α(a) − ∫ α df.",
            "The notes below describe ∫ α df, where f is the integrator and α the integrand; the total variation reported is that of f.", .. swapped.Notes] };
    }

    // ---- the Cantor function ---------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The moments E[X^n] of the Cantor distribution, from X = (X′ + 2B)/3 with B a fair coin independent of X′: (1 − 3^{−n}) m_n =
    /// 3^{−n} Σ_{k&lt;n} C(n, k) m_k 2^{n−k}/2.
    /// </summary>
    internal static Rational[] CantorMoments(int count)
    {
        var m = new Rational[count + 1];
        m[0] = Rational.One;
        for (var n = 1; n <= count; n++)
        {
            var sum = Rational.Zero;
            var binomial = BigInteger.One;
            for (var k = 0; k < n; k++)
            {
                sum += new Rational(binomial * BigInteger.Pow(2, n - k), 2) * m[k];
                binomial = binomial * (n - k) / (k + 1);
            }
            var scale = new Rational(1, BigInteger.Pow(3, n));
            m[n] = sum * scale / (Rational.One - scale);
        }
        return m;
    }

    private static StieltjesOutcome Cantor(ExpressionNode f, ExpressionNode alpha, string x, ExpressionNode? a, ExpressionNode? b, double lo, double hi)
    {
        if (alpha is not FunctionExpression { Name: CantorName, Arguments.Length: 1 } call || call.Arguments[0] is not SymbolExpression s || s.Name != x)
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.UnsupportedIntegrator,
                $"The Cantor function is a declared integrator only on its own, as cantor({x}); combinations with other terms are not registered.");
        var notes = new List<string>
        {
            "The Cantor function is continuous with derivative 0 almost everywhere, so ∫ f α′ dx would give 0; it is integrated against the Cantor measure instead.",
            "The Cantor function is 0 left of 0 and 1 right of 1, so the endpoint convention does not matter."
        };
        if (hi <= 0 || lo >= 1) return new(0, Ex.Int(0), ApproximationStatus.Exact, 0, 0, Ex.Int(0), [.. notes, "The interval misses (0, 1), where the Cantor measure lives."]);
        if (!RPoly.TryParse(f, x, out var polynomial))
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.UnsupportedIntegrator,
                "With the Cantor integrator only polynomial integrands are registered, integrated from the exact moments of the Cantor distribution.");
        var degree = Math.Max(0, polynomial.Degree);
        var moments = CantorMoments(degree);
        notes.Add("The moments come from the self-similarity X = (X′ + 2B)/3: E[X] = 1/2, E[X²] = 3/8, E[X³] = 5/16.");
        Rational[] Zeros() => Enumerable.Repeat(Rational.Zero, degree + 1).ToArray();
        // ∫_[0, end] t^j dC for each j, with an end at or below 0 giving 0 and one at or above 1 giving the full moments.
        Rational[] UpTo(ExpressionNode? end, double value)
        {
            if (value <= 0) return Zeros();
            if (value >= 1) return moments;
            if (end is null || !Ex.TryRational(Ex.SimplifyKeeping(end, []), out var exact))
                throw new FunctionSpaceRefusal(FunctionSpaceCodes.UnsupportedIntegrator,
                    "Inside (0, 1) the Cantor integrator is registered only with rational ends, whose ternary digits repeat and close the self-similar split.");
            return CantorPartialMoments(degree, exact, moments);
        }
        var (below, above) = (UpTo(a, lo), UpTo(b, hi));
        var total = Rational.Zero;
        for (var k = 0; k <= polynomial.Degree; k++) total += polynomial[k] * (above[k] - below[k]);
        var variation = above[0] - below[0];
        if (!(lo <= 0 && hi >= 1))
        {
            notes.Add("The Cantor function is continuous, so an end inside (0, 1) carries no mass either.");
            notes.Add("Over part of [0, 1] the integral uses the self-similar split ∫_[0, s] f dC = ½ ∫_[0, 3s] f(t/3) dC for s < 1/3, ½ ∫ f(t/3) dC for "
                + "1/3 ≤ s < 2/3, and ½ ∫ f(t/3) dC + ½ ∫_[0, 3s − 2] f((t + 2)/3) dC for s ≥ 2/3, solved exactly once the ternary digits of s repeat.");
        }
        notes.Add($"The total variation of the Cantor function on the interval is {variation}.");
        return new(total.ToDouble(), Ex.Rat(total), ApproximationStatus.Exact, 0,
            variation.ToDouble(), Ex.Rat(variation), [.. notes]);
    }

    /// <summary>The most points of the ternary orbit of an end that the exact split of the Cantor measure solves for.</summary>
    private const int MaximumCantorStates = 64;

    /// <summary>
    /// L[j] = ∫_[0, s] t^j dC(t) for j ≤ degree and s in (0, 1), exactly. With S₀(t) = t/3 and S₁(t) = (t + 2)/3 the Cantor measure is the average
    /// of its images under S₀ and S₁, so L_s(p) = ½ L_{3s}(p∘S₀) for s &lt; 1/3, ½ M(p∘S₀) for 1/3 ≤ s &lt; 2/3, and ½ M(p∘S₀) + ½ L_{3s−2}(p∘S₁) for
    /// s ≥ 2/3, where M is the full integral from the moments and L_0 = 0. The orbit of a rational s under s ↦ 3s and s ↦ 3s − 2 is finite, and
    /// t^j∘S has degree j with leading coefficient 3^(−j), so degree by degree this is a linear system over the orbit whose matrix is the identity
    /// minus a contraction; it is solved exactly by elimination.
    /// </summary>
    internal static Rational[] CantorPartialMoments(int degree, Rational s, Rational[] moments)
    {
        var three = new Rational(3, 1);
        var two = new Rational(2, 1);
        var third = new Rational(1, 3);
        var twoThirds = new Rational(2, 3);
        var states = new List<Rational>();
        var index = new Dictionary<Rational, int>();
        var queue = new Queue<Rational>();
        void Visit(Rational state)
        {
            if (state.Numerator.Sign <= 0 || index.ContainsKey(state)) return;
            if (states.Count >= MaximumCantorStates)
                throw new FunctionSpaceRefusal(FunctionSpaceCodes.ResourceLimited,
                    $"The ternary digits of the end {s} do not repeat within {MaximumCantorStates} places, so the self-similar split was not closed.");
            index[state] = states.Count;
            states.Add(state);
            queue.Enqueue(state);
        }
        Visit(s);
        while (queue.Count > 0)
        {
            var state = queue.Dequeue();
            if (state < third) Visit(three * state);
            else if (state >= twoThirds) Visit(three * state - two);
        }

        // t^j∘S₀ = 3^(−j) t^j and t^j∘S₁ = 3^(−j) Σ_i C(j, i) 2^(j−i) t^i; the terms with i < j use the degrees already solved.
        var n = states.Count;
        var solved = new Rational[n, degree + 1];
        for (var j = 0; j <= degree; j++)
        {
            var scale = new Rational(1, 2 * BigInteger.Pow(3, j));
            var shifted = new Rational[j + 1];
            var binomial = BigInteger.One;
            for (var i = 0; i <= j; i++)
            {
                shifted[i] = new Rational(binomial * BigInteger.Pow(2, j - i), 1);
                binomial = binomial * (j - i) / (i + 1);
            }
            var fullS0 = scale * moments[j];
            var matrix = new Rational[n, n + 1];
            for (var r = 0; r < n; r++)
                for (var c = 0; c <= n; c++)
                    matrix[r, c] = r == c ? Rational.One : Rational.Zero;
            for (var r = 0; r < n; r++)
            {
                var state = states[r];
                if (state < third)
                {
                    matrix[r, index[three * state]] -= scale;
                    continue;
                }
                matrix[r, n] = fullS0;
                if (state < twoThirds) continue;
                var next = three * state - two;
                if (next.Numerator.Sign <= 0) continue;
                var column = index[next];
                matrix[r, column] -= scale;
                for (var i = 0; i < j; i++) matrix[r, n] += scale * shifted[i] * solved[column, i];
            }
            var values = Solve(matrix, n);
            for (var r = 0; r < n; r++) solved[r, j] = values[r];
        }
        var result = new Rational[degree + 1];
        for (var j = 0; j <= degree; j++) result[j] = solved[0, j];
        return result;
    }

    /// <summary>Exact Gauss–Jordan elimination of an n × (n + 1) augmented matrix whose square part is invertible.</summary>
    private static Rational[] Solve(Rational[,] matrix, int n)
    {
        for (var c = 0; c < n; c++)
        {
            var pivot = c;
            while (pivot < n && matrix[pivot, c] == Rational.Zero) pivot++;
            if (pivot == n) throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, "The self-similar split of the Cantor measure gave a singular system.");
            if (pivot != c)
                for (var k = c; k <= n; k++) (matrix[c, k], matrix[pivot, k]) = (matrix[pivot, k], matrix[c, k]);
            var lead = matrix[c, c];
            for (var k = c; k <= n; k++) matrix[c, k] = matrix[c, k] / lead;
            for (var r = 0; r < n; r++)
            {
                if (r == c || matrix[r, c] == Rational.Zero) continue;
                var factor = matrix[r, c];
                for (var k = c; k <= n; k++) matrix[r, k] = matrix[r, k] - factor * matrix[c, k];
            }
        }
        var x = new Rational[n];
        for (var r = 0; r < n; r++) x[r] = matrix[r, n];
        return x;
    }
}
