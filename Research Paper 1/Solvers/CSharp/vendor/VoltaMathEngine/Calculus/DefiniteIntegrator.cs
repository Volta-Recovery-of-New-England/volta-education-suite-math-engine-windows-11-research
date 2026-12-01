using System.Collections.Immutable;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Calculus;

/// <summary>
/// Evaluates an integral over an oriented range. The exact route splits the range at the points where the integrand stops being continuous, finds one
/// verified antiderivative, and subtracts its one-sided limits segment by segment, so a point that is not in the domain is never bridged. Anything the
/// exact route cannot settle can go to a quadrature provider; with none registered the exact object is kept.
/// </summary>
public static class DefiniteIntegrator
{
    public static DefiniteIntegralResult Integrate(DefiniteIntegralRequest request, DefiniteIntegralOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(request);
        options ??= new DefiniteIntegralOptions();
        var integrand = request.Integrand;
        var variable = request.Variable;
        var steps = new List<CalculusRuleStep>();

        DefiniteIntegralResult Refuse(CalculusStatus status, string diagnostic, IntegralOrientation orientation = IntegralOrientation.Forward, IntegralKind kind = IntegralKind.Ordinary,
            ImmutableArray<IntegralSingularity>? singularities = null, AntiderivativeResult? antiderivative = null, ImmutableArray<TheoremApplication>? theorems = null)
            => new(status, request, orientation, kind, IntegralConvergence.Unknown, IntegralValueBasis.None, null, null, [], singularities ?? [], antiderivative, theorems ?? [], [.. steps], diagnostic);

        if (integrand.TraversePreOrder().Any(static n => n is MatrixExpression or CompositeExpression))
            return Refuse(CalculusStatus.Unsupported, "Integration is defined here for scalar expressions of one real variable.");
        if (request.HasInfiniteBound && !request.AllowImproper)
            return Refuse(CalculusStatus.Unevaluated, "An infinite bound makes this an improper integral, which must be requested explicitly.", kind: IntegralKind.Improper);

        var lowerValue = request.Lower is null ? double.NegativeInfinity : Numeric(request.Lower);
        var upperValue = request.Upper is null ? double.PositiveInfinity : Numeric(request.Upper);
        var symbolic = double.IsNaN(lowerValue) || double.IsNaN(upperValue);

        // Orientation: the integral from a to b is the negative of the integral from b to a, by definition.
        var orientation = IntegralOrientation.Forward;
        if (symbolic) orientation = IntegralOrientation.Symbolic;
        else if (request.Lower is not null && request.Upper is not null && (request.Lower.CanonicalForm == request.Upper.CanonicalForm || lowerValue == upperValue)) orientation = IntegralOrientation.Degenerate;
        else if (lowerValue > upperValue) orientation = IntegralOrientation.Reversed;

        if (orientation == IntegralOrientation.Degenerate)
        {
            steps.Add(new("definite-integral-degenerate", "The bounds are equal, so the integral over the empty range is zero by definition."));
            return new(CalculusStatus.Exact, request, orientation, IntegralKind.Ordinary, IntegralConvergence.Convergent, IntegralValueBasis.Degenerate, Ex.Int(0), null, [], [], null, [], [.. steps],
                "The bounds are equal, so the value is zero by definition.");
        }
        if (orientation == IntegralOrientation.Reversed) steps.Add(new("definite-integral-reversed-bounds", "The bounds are reversed, so the integral is the negative of the integral over the ordered range."));

        var sign = orientation == IntegralOrientation.Reversed ? -1 : 1;
        var low = orientation == IntegralOrientation.Reversed ? request.Upper : request.Lower;
        var high = orientation == IntegralOrientation.Reversed ? request.Lower : request.Upper;
        var lowValue = orientation == IntegralOrientation.Reversed ? upperValue : lowerValue;
        var highValue = orientation == IntegralOrientation.Reversed ? lowerValue : upperValue;

        // Singular points of the integrand over the ordered range.
        ImmutableArray<IntegralSingularity> singularities = [];
        var points = new List<ExpressionNode>();
        var searchComplete = true;
        var searchNotes = new List<string>();
        var continuityUndetermined = false;
        if (symbolic)
        {
            var report = SingularityAnalyzer.Find(integrand, variable, null);
            searchComplete = report.IsComplete && report.Points.IsEmpty;
            if (!report.IsComplete) searchNotes.AddRange(report.Notes);
            if (!report.Points.IsEmpty) searchNotes.Add("The integrand has singular points and the symbolic bounds cannot be placed against them.");
        }
        else
        {
            var interval = RangeScope(low, high, lowValue, highValue);
            var continuity = ContinuityAnalyzer.OnInterval(integrand, variable, interval);
            searchComplete = continuity.Singularities.IsComplete;
            searchNotes.AddRange(continuity.Singularities.Notes);
            continuityUndetermined = continuity.Status == IntervalContinuityStatus.Undetermined;
            var list = ImmutableArray.CreateBuilder<IntegralSingularity>();
            foreach (var candidate in continuity.Candidates)
            {
                if (candidate.Kind == ContinuityKind.Continuous) continue;
                var approximation = Numeric(candidate.Point);
                if (!(approximation >= lowValue && approximation <= highValue)) continue;
                var treatment = candidate.Kind switch
                {
                    ContinuityKind.Removable => IntegralPointTreatment.Removable,
                    ContinuityKind.Jump or ContinuityKind.ContinuousFromLeft or ContinuityKind.ContinuousFromRight => IntegralPointTreatment.Jump,
                    ContinuityKind.Infinite or ContinuityKind.Oscillatory => IntegralPointTreatment.ImproperEndpoint,
                    _ => IntegralPointTreatment.Unresolved
                };
                list.Add(new(candidate.Point, approximation, candidate.Kind, treatment, candidate.Explanation));
            }
            singularities = list.ToImmutable();
            foreach (var s in singularities) if (s.Treatment != IntegralPointTreatment.Removable || IsInterior(s.Approximation, lowValue, highValue)) points.Add(s.Point);
        }

        var improper = request.HasInfiniteBound || singularities.Any(static s => s.Treatment == IntegralPointTreatment.ImproperEndpoint);
        var kind = improper ? IntegralKind.Improper : IntegralKind.Ordinary;
        if (improper && !request.AllowImproper)
            return Refuse(CalculusStatus.Unevaluated, "The integrand is unbounded or oscillates without limit near " + string.Join(", ", singularities.Where(static s => s.Treatment == IntegralPointTreatment.ImproperEndpoint).Select(static s => s.Point.CanonicalForm))
                + ", so this is an improper integral and must be requested explicitly. It is not bridged as if it were continuous.", orientation, kind, singularities);
        if (singularities.Any(static s => s.Treatment == IntegralPointTreatment.Unresolved) || continuityUndetermined || !searchComplete)
        {
            var reason = "The singular points of the integrand over the range could not all be classified: " + string.Join(" ", searchNotes.Concat(singularities.Where(static s => s.Treatment == IntegralPointTreatment.Unresolved).Select(static s => s.Explanation)));
            return FallBack(request, options, orientation, kind, singularities, null, [], steps, reason, low, high, lowValue, highValue, points, symbolic);
        }

        if (options.NumericalOnly)
            return FallBack(request, options, orientation, kind, singularities, null, [], steps, "A numerical evaluation was requested.", low, high, lowValue, highValue, points, symbolic);

        var antiderivative = SymbolicIntegrator.Integrate(integrand, variable, options.Integration);
        if (antiderivative.Status != CalculusStatus.Exact)
            return FallBack(request, options, orientation, kind, singularities, antiderivative, [], steps, antiderivative.Diagnostic ?? "No antiderivative was found.", low, high, lowValue, highValue, points, symbolic);

        var evaluation = Evaluate(request, antiderivative, low, high, lowValue, highValue, singularities, sign, symbolic, kind);
        steps.AddRange(evaluation.Steps);
        if (evaluation.Value is null)
            return FallBack(request, options, orientation, kind, singularities, antiderivative, evaluation.Theorems, steps, evaluation.Diagnostic ?? "The antiderivative could not be evaluated at the ends.", low, high, lowValue, highValue, points, symbolic,
                evaluation.Segments, evaluation.Convergence);
        if (evaluation.Convergence != IntegralConvergence.Convergent)
        {
            if (!evaluation.Theorems.All(static t => t.IsApplicable))
                return FallBack(request, options, orientation, kind, singularities, antiderivative, evaluation.Theorems, steps, "The behaviour of the integral could not be certified: a hypothesis of the fundamental theorem was not established.", low, high, lowValue, highValue, points, symbolic, evaluation.Segments, IntegralConvergence.Unknown);
            // Nothing is evaluated, but the classification is established: the exact object is kept and the convergence says why there is no value.
            return new DefiniteIntegralResult(CalculusStatus.Unevaluated, request, orientation, kind, evaluation.Convergence, IntegralValueBasis.FundamentalTheorem, null, null, evaluation.Segments,
                singularities, antiderivative, evaluation.Theorems, [.. steps], evaluation.Diagnostic);
        }

        var basis = evaluation.Theorems.All(static t => t.IsApplicable) ? IntegralValueBasis.FundamentalTheorem
            : SampledOnly(evaluation.Theorems, antiderivative) ? IntegralValueBasis.SampledAntiderivative : IntegralValueBasis.None;
        if (basis == IntegralValueBasis.None)
            return FallBack(request, options, orientation, kind, singularities, antiderivative, evaluation.Theorems, steps, "A candidate value was found but a hypothesis of the fundamental theorem was not established: "
                + string.Join(" ", evaluation.Theorems.SelectMany(static t => t.Prerequisites).Where(static p => p.Status != PrerequisiteStatus.Verified).Select(static p => p.Hypothesis + " (" + p.Evidence + ")")), low, high, lowValue, highValue, points, symbolic,
                evaluation.Segments, IntegralConvergence.Unknown, evaluation.Value);

        var note = basis == IntegralValueBasis.SampledAntiderivative ? "The antiderivative was checked by differentiation at sample points only, so the value is exact in form but the fundamental theorem is not cited as proof." : null;
        var substitution = SubstitutionFor(options, low, high, antiderivative, steps);
        var exact = new DefiniteIntegralResult(CalculusStatus.Exact, request, orientation, kind, IntegralConvergence.Convergent, basis, evaluation.Value, null, evaluation.Segments,
            singularities, antiderivative, evaluation.Theorems, [.. steps], note, substitution);
        return options.CrossCheck ? CrossChecked(exact, options, sign, low, high, lowValue, highValue, points, symbolic) : exact;
    }

    // ---- exact route ----

    private sealed record Evaluated(ExpressionNode? Value, ImmutableArray<IntegralSegment> Segments, IntegralConvergence Convergence, ImmutableArray<TheoremApplication> Theorems, List<CalculusRuleStep> Steps, string? Diagnostic);

    private static Evaluated Evaluate(DefiniteIntegralRequest request, AntiderivativeResult antiderivative, ExpressionNode? low, ExpressionNode? high, double lowValue, double highValue,
        ImmutableArray<IntegralSingularity> singularities, int sign, bool symbolic, IntegralKind kind)
    {
        var variable = request.Variable;
        // Integration by parts can return u v - (u v - w); collapsing it first lets the limits at a cut see w alone.
        var f = TermCancellation.Collapse(antiderivative.Antiderivative);
        var steps = new List<CalculusRuleStep>();

        // Boundaries in order: the two ends and every special point strictly between them.
        var cuts = new List<ExpressionNode?> { low };
        if (!symbolic)
            foreach (var s in singularities.Where(s => IsInterior(s.Approximation, lowValue, highValue) && s.Treatment != IntegralPointTreatment.Removable).OrderBy(static s => s.Approximation))
                cuts.Add(s.Point);
        cuts.Add(high);

        var segments = ImmutableArray.CreateBuilder<IntegralSegment>();
        var parts = new List<ExpressionNode>();
        var convergences = new List<IntegralConvergence>();
        var unknownEnd = false;
        for (var i = 0; i + 1 < cuts.Count; i++)
        {
            var a = cuts[i];
            var b = cuts[i + 1];
            var atLower = Limit(f, variable, a, fromRight: true);
            var atUpper = Limit(f, variable, b, fromRight: false);
            var (convergence, value, note) = Combine(atLower, atUpper);
            segments.Add(new(a, b, convergence, value, atLower.Value, atUpper.Value, note));
            convergences.Add(convergence);
            if (convergence == IntegralConvergence.Convergent && value is not null) parts.Add(value);
            if (convergence == IntegralConvergence.Unknown) unknownEnd = true;
        }
        steps.Add(new("definite-integral-segmentation", cuts.Count > 2
            ? "The range is split at " + string.Join(", ", cuts.Skip(1).Take(cuts.Count - 2).Select(static c => c!.CanonicalForm)) + " and each piece is evaluated from the one-sided limits of the antiderivative."
            : "The range is a single piece and is evaluated from the limits of the antiderivative at its ends."));

        var theorems = Prerequisites(request, antiderivative, singularities, lowValue, highValue, symbolic, segments.ToImmutable(), kind);
        var overall = Overall(convergences);
        if (overall != IntegralConvergence.Convergent || unknownEnd)
            return new(null, segments.ToImmutable(), overall, theorems, steps, overall == IntegralConvergence.Unknown ? "A limit of the antiderivative at an end was not decided." : DivergenceNote(overall));
        var total = parts.Aggregate((ExpressionNode?)null, static (acc, part) => acc is null ? part : Ex.Add(acc, part)) ?? Ex.Int(0);
        total = Ex.SimplifyKeeping(total, []);
        if (sign < 0) total = Ex.SimplifyKeeping(Ex.Neg(total), []);
        steps.Add(new("definite-integral-ftc", "The value is F at the upper end minus F at the lower end, with F verified to differentiate to the integrand."));
        return new(total, segments.ToImmutable(), IntegralConvergence.Convergent, theorems, steps, null);
    }

    private static SubstitutionBounds? SubstitutionFor(DefiniteIntegralOptions options, ExpressionNode? low, ExpressionNode? high, AntiderivativeResult antiderivative, List<CalculusRuleStep> steps)
    {
        if (options.Integration.Substitution is not { } u || low is null || high is null || antiderivative.SelectedStrategy is not ("u-substitution" or "u-substitution (requested)")) return null;
        var variable = antiderivative.Variable;
        var transformedLow = Ex.SimplifyKeeping(Ex.Substitute(u, variable, low), []);
        var transformedHigh = Ex.SimplifyKeeping(Ex.Substitute(u, variable, high), []);
        var linear = LinearArgument.TryGet(u, variable, out _);
        var note = linear
            ? "The substitution is linear, so it is invertible on the whole range."
            : "Invertibility of the substitution on the range was not established; the value is computed from the antiderivative in the original variable, so it does not depend on it.";
        steps.Add(new("u-substitution-bounds", "With u = " + u.CanonicalForm + " the range becomes " + transformedLow.CanonicalForm + " to " + transformedHigh.CanonicalForm + ". " + note));
        return new(u, transformedLow, transformedHigh, linear, note);
    }

    /// <summary>True when the only hypothesis not established is that the antiderivative differentiates to the integrand, and that check passed by sampling.</summary>
    private static bool SampledOnly(ImmutableArray<TheoremApplication> theorems, AntiderivativeResult antiderivative)
        => antiderivative.Verification is { Verified: true, Method: AntiderivativeVerificationMethod.NumericalSpotCheck }
            && theorems.SelectMany(static t => t.Prerequisites).All(static p => p.Status == PrerequisiteStatus.Verified || p.Hypothesis == "The antiderivative differentiates to the integrand" && p.Status == PrerequisiteStatus.Unknown);

    private static string DivergenceNote(IntegralConvergence convergence) => convergence switch
    {
        IntegralConvergence.DivergesToPositiveInfinity => "The integral diverges to positive infinity.",
        IntegralConvergence.DivergesToNegativeInfinity => "The integral diverges to negative infinity.",
        IntegralConvergence.Oscillatory => "A piece of the integral has no limit because the antiderivative oscillates.",
        _ => "A piece of the integral diverges; divergent pieces are not cancelled against each other."
    };

    private static IntegralConvergence Overall(IReadOnlyList<IntegralConvergence> parts)
    {
        if (parts.All(static p => p == IntegralConvergence.Convergent)) return IntegralConvergence.Convergent;
        var diverging = parts.Where(static p => p is IntegralConvergence.DivergesToPositiveInfinity or IntegralConvergence.DivergesToNegativeInfinity or IntegralConvergence.Divergent).Distinct().ToList();
        if (diverging.Count == 1 && diverging[0] != IntegralConvergence.Divergent) return diverging[0];
        if (diverging.Count > 0) return IntegralConvergence.Divergent;
        if (parts.Contains(IntegralConvergence.Oscillatory)) return IntegralConvergence.Oscillatory;
        return IntegralConvergence.Unknown;
    }

    private enum EndKind { Finite, PositiveInfinity, NegativeInfinity, Oscillatory, Unknown }

    private sealed record End(EndKind Kind, ExpressionNode? Value);

    private static readonly HashSet<string> ClosedDomainFunctions = new(StringComparer.OrdinalIgnoreCase) { "sqrt", "asin", "acos", "atan", "sin", "cos", "exp", "sinh", "cosh", "tanh", "abs", "arcsin", "arccos", "arctan" };

    private static bool ContinuousOnClosedDomain(ExpressionNode node) => node switch
    {
        SymbolExpression or NamedConstantExpression => true,
        _ when Ex.TryRational(node, out _) => true,
        UnaryExpression { Operator: "-" or "+" } unary => ContinuousOnClosedDomain(unary.Operand),
        BinaryExpression { Operator: "+" or "-" or "*" } binary => ContinuousOnClosedDomain(binary.Left) && ContinuousOnClosedDomain(binary.Right),
        BinaryExpression { Operator: "/" } quotient => Ex.TryRational(quotient.Right, out var divisor) && divisor.Numerator != System.Numerics.BigInteger.Zero && ContinuousOnClosedDomain(quotient.Left),
        BinaryExpression { Operator: "^" } power => Ex.TryRational(power.Right, out var exponent) && exponent.Denominator == System.Numerics.BigInteger.One && exponent.Numerator >= 0 && ContinuousOnClosedDomain(power.Left),
        FunctionExpression { Arguments.Length: 1 } call => ClosedDomainFunctions.Contains(call.Name) && ContinuousOnClosedDomain(call.Arguments[0]),
        _ => false
    };

    private static End Limit(ExpressionNode f, string variable, ExpressionNode? point, bool fromRight)
    {
        LimitResult result;
        if (point is null)
        {
            // A null lower end is minus infinity; a null upper end is plus infinity.
            var sign = fromRight ? -1 : 1;
            result = CalculusLimits.Evaluate(LimitRequest.AtInfinity(f, variable, sign));
        }
        else result = CalculusLimits.Evaluate(LimitRequest.At(f, variable, point, fromRight ? LimitDirection.FromRight : LimitDirection.FromLeft));
        switch (result.Outcome)
        {
            case LimitOutcome.Finite when result.Value is not null: return new(EndKind.Finite, result.Value);
            case LimitOutcome.PositiveInfinity: return new(EndKind.PositiveInfinity, null);
            case LimitOutcome.NegativeInfinity: return new(EndKind.NegativeInfinity, null);
            case LimitOutcome.Oscillatory: return new(EndKind.Oscillatory, null);
        }
        // Where the limit solver gives no answer but the antiderivative is continuous at a finite end from the side the integral approaches it (a square root vanishing there is continuous from inside only), its value there is the limit.
        if (point is not null && ContinuityAnalyzer.AtPoint(f, variable, point) is { Kind: var kind, FunctionValue: { Status: FunctionValueStatus.Defined, Value: { } value } } && (kind == ContinuityKind.Continuous || kind == (fromRight ? ContinuityKind.ContinuousFromRight : ContinuityKind.ContinuousFromLeft)))
            return new(EndKind.Finite, value);
        // An expression built only from functions that are continuous on their whole closed domain takes its limit at a point of that domain by substitution, from whichever side the integral approaches.
        if (point is not null && ContinuousOnClosedDomain(f) && ContinuityAnalyzer.AtPoint(f, variable, point) is { FunctionValue: { Status: FunctionValueStatus.Defined, Value: { } closedValue } })
            return new(EndKind.Finite, closedValue);
        return new(EndKind.Unknown, null);
    }

    private static (IntegralConvergence Convergence, ExpressionNode? Value, string Note) Combine(End lower, End upper)
    {
        if (lower.Kind == EndKind.Unknown || upper.Kind == EndKind.Unknown) return (IntegralConvergence.Unknown, null, "A limit of the antiderivative at an end was not decided.");
        if (lower.Kind == EndKind.Oscillatory || upper.Kind == EndKind.Oscillatory) return (IntegralConvergence.Oscillatory, null, "The antiderivative has no limit at an end because it oscillates.");
        if (lower.Kind == EndKind.Finite && upper.Kind == EndKind.Finite)
            return (IntegralConvergence.Convergent, Ex.SimplifyKeeping(Ex.Sub(upper.Value!, lower.Value!), []), "Both end limits are finite.");
        // F(b) - F(a) with an infinite end: the integral is infinite when the infinite end alone fixes the direction.
        if (lower.Kind == EndKind.Finite) return upper.Kind == EndKind.PositiveInfinity
            ? (IntegralConvergence.DivergesToPositiveInfinity, null, "The antiderivative grows without bound at the upper end.")
            : (IntegralConvergence.DivergesToNegativeInfinity, null, "The antiderivative decreases without bound at the upper end.");
        if (upper.Kind == EndKind.Finite) return lower.Kind == EndKind.PositiveInfinity
            ? (IntegralConvergence.DivergesToNegativeInfinity, null, "The antiderivative grows without bound at the lower end, so the integral is minus infinity.")
            : (IntegralConvergence.DivergesToPositiveInfinity, null, "The antiderivative decreases without bound at the lower end, so the integral is plus infinity.");
        if (lower.Kind == upper.Kind) return (IntegralConvergence.Divergent, null, "Both ends diverge in the same direction; the two infinities are not cancelled.");
        return upper.Kind == EndKind.PositiveInfinity
            ? (IntegralConvergence.DivergesToPositiveInfinity, null, "The antiderivative rises at the upper end and falls at the lower end.")
            : (IntegralConvergence.DivergesToNegativeInfinity, null, "The antiderivative falls at the upper end and rises at the lower end.");
    }

    private static ImmutableArray<TheoremApplication> Prerequisites(DefiniteIntegralRequest request, AntiderivativeResult antiderivative, ImmutableArray<IntegralSingularity> singularities,
        double lowValue, double highValue, bool symbolic, ImmutableArray<IntegralSegment> segments, IntegralKind kind)
    {
        var list = ImmutableArray.CreateBuilder<TheoremPrerequisite>();
        list.Add(new("The integrand is continuous on the inside of every piece of the range",
            PrerequisiteStatus.Verified,
            symbolic ? "The integrand has no singular points at all." : "Every point of discontinuity was found and each splits the range."));
        list.Add(new("The antiderivative differentiates to the integrand",
            antiderivative.Verification is { Verified: true, Method: AntiderivativeVerificationMethod.SymbolicIdentity } ? PrerequisiteStatus.Verified : PrerequisiteStatus.Unknown,
            antiderivative.Verification.Method == AntiderivativeVerificationMethod.SymbolicIdentity ? "Differentiating the antiderivative gives the integrand as a symbolic identity."
                : "The differentiation check passed only by sampling, which is evidence and not a proof."));
        var definedOnPieces = AntiderivativeDefinedOnPieces(antiderivative, request.Variable, lowValue, highValue, symbolic);
        list.Add(new("The antiderivative is differentiable on the inside of every piece", definedOnPieces.Status, definedOnPieces.Evidence));
        var finiteEnds = segments.All(static s => s.Convergence == IntegralConvergence.Convergent);
        list.Add(new(kind == IntegralKind.Ordinary ? "The antiderivative has a finite limit at every end of every piece" : "Each piece is judged by the limits of the antiderivative at its ends",
            finiteEnds ? PrerequisiteStatus.Verified : segments.Any(static s => s.Convergence == IntegralConvergence.Unknown) ? PrerequisiteStatus.Unknown : PrerequisiteStatus.Disproven,
            finiteEnds ? "The end limits were evaluated." : "At least one end limit is infinite, oscillating or undecided."));
        return [new(kind == IntegralKind.Ordinary ? "Fundamental theorem of calculus, part 2" : "Fundamental theorem of calculus, part 2, applied to limits of proper integrals", list.ToImmutable())];
    }

    private static (PrerequisiteStatus Status, string Evidence) AntiderivativeDefinedOnPieces(AntiderivativeResult antiderivative, string variable, double lowValue, double highValue, bool symbolic)
    {
        if (symbolic)
        {
            // Symbolic bounds can sit anywhere, so the antiderivative must be free of domain boundaries on the whole real line.
            var everywhere = SingularityAnalyzer.Find(antiderivative.Antiderivative, variable, null);
            return everywhere.IsComplete && everywhere.Points.IsEmpty
                ? (PrerequisiteStatus.Verified, "The antiderivative has no domain boundary anywhere on the real line, so it is defined between any two bounds.")
                : (PrerequisiteStatus.Unknown, "The bounds are symbolic, so where the antiderivative is defined was not checked.");
        }
        var scope = new CalculusInterval(double.IsInfinity(lowValue) ? null : Ex.Literal(lowValue), double.IsInfinity(highValue) ? null : Ex.Literal(highValue), true, true);
        var report = SingularityAnalyzer.Find(antiderivative.Antiderivative, variable, scope);
        if (!report.IsComplete) return (PrerequisiteStatus.Unknown, "The domain boundaries of the antiderivative were not all found.");
        // F is smooth wherever it is defined, and its domain changes only at the points found; one finite sample in each stretch settles the stretch.
        if (!DoubleFunction.TryCompile(antiderivative.Antiderivative, variable, out var f, out _)) return (PrerequisiteStatus.Unknown, "The antiderivative could not be evaluated numerically.");
        var cuts = new List<double> { double.IsInfinity(lowValue) ? double.NegativeInfinity : lowValue };
        cuts.AddRange(report.Points.Select(static p => p.Approximation).Where(p => p > lowValue && p < highValue));
        cuts.Add(double.IsInfinity(highValue) ? double.PositiveInfinity : highValue);
        cuts = [.. cuts.Distinct().Order()];
        for (var i = 0; i + 1 < cuts.Count; i++)
        {
            var sample = double.IsInfinity(cuts[i]) && double.IsInfinity(cuts[i + 1]) ? 0.37 : double.IsInfinity(cuts[i]) ? cuts[i + 1] - 1.37 : double.IsInfinity(cuts[i + 1]) ? cuts[i] + 1.37 : (cuts[i] + cuts[i + 1]) / 2;
            if (!double.IsFinite(f(sample))) return (PrerequisiteStatus.Disproven, "The antiderivative is not defined between " + cuts[i].ToString(System.Globalization.CultureInfo.InvariantCulture) + " and " + cuts[i + 1].ToString(System.Globalization.CultureInfo.InvariantCulture) + ".");
        }
        return (PrerequisiteStatus.Verified, "The antiderivative has no domain boundary inside any piece and is defined in each.");
    }

    // ---- fallback and numerical route ----

    /// <summary>
    /// A run that settled but stopped short of the tolerance: double precision caps the accuracy near an end singularity like 1/sqrt(1 - x), and a
    /// kinked or fast oscillating integrand can exhaust the budget. Its value is still given when the error figure is within a millionth of it and no
    /// check disagrees; the figure is shown with it.
    /// </summary>
    internal static bool ShortOfTolerance(NumericalIntegralReport? numerical)
        => numerical is { Termination: QuadratureTermination.ToleranceNotReached } && numerical.Verification.Agreement != NumericalAgreement.Disagrees
            && double.IsFinite(numerical.Value) && numerical.AchievedError <= 1e-6 * Math.Max(Math.Abs(numerical.Value), 1e-300);

    private static DefiniteIntegralResult FallBack(DefiniteIntegralRequest request, DefiniteIntegralOptions options, IntegralOrientation orientation, IntegralKind kind,
        ImmutableArray<IntegralSingularity> singularities, AntiderivativeResult? antiderivative, ImmutableArray<TheoremApplication> theorems, List<CalculusRuleStep> steps, string reason,
        ExpressionNode? low, ExpressionNode? high, double lowValue, double highValue, List<ExpressionNode> points, bool symbolic,
        ImmutableArray<IntegralSegment>? segments = null, IntegralConvergence? convergence = null, ExpressionNode? candidate = null)
    {
        var numerical = Numerically(request, options, orientation, kind, lowValue, highValue, points, symbolic);
        var finished = numerical is { Converged: true } || numerical is { Termination: QuadratureTermination.FixedRuleCompleted } && numerical.Verification.Agreement != NumericalAgreement.Disagrees
            || ShortOfTolerance(numerical);
        var diagnostic = reason + (numerical is null ? string.Empty : numerical.Termination == QuadratureTermination.Unavailable ? " Numerical integration is unavailable because no quadrature provider is registered." : finished ? " A numerical value is attached." : " The numerical run did not finish: " + (numerical.Diagnostic ?? numerical.Termination.ToString()));
        if (candidate is not null) diagnostic += " The candidate exact value " + candidate.CanonicalForm + " is not asserted.";
        return new(CalculusStatus.Unevaluated, request, orientation, kind, convergence ?? IntegralConvergence.Unknown, finished ? IntegralValueBasis.Numerical : IntegralValueBasis.None, null, numerical,
            segments ?? [], singularities, antiderivative, theorems, [.. steps], diagnostic);
    }

    private static NumericalIntegralReport? Numerically(DefiniteIntegralRequest request, DefiniteIntegralOptions options, IntegralOrientation orientation, IntegralKind kind,
        double lowValue, double highValue, List<ExpressionNode> points, bool symbolic)
    {
        if (symbolic) return null;
        var breaks = points.Select(Numeric).Where(double.IsFinite).ToList();
        var report = NumericalIntegralDriver.Run(request.Integrand, request.Variable, lowValue, highValue, breaks, kind, options);
        return orientation == IntegralOrientation.Reversed ? report with { Value = -report.Value } : report;
    }

    private static DefiniteIntegralResult CrossChecked(DefiniteIntegralResult exact, DefiniteIntegralOptions options, int sign, ExpressionNode? low, ExpressionNode? high, double lowValue, double highValue, List<ExpressionNode> points, bool symbolic)
    {
        var numerical = Numerically(exact.Request, options, exact.Orientation, exact.Kind, lowValue, highValue, points, symbolic);
        if (numerical is null || numerical.Termination is QuadratureTermination.Unavailable or QuadratureTermination.UnsupportedRequest) return exact with { Numerical = numerical };
        var value = Numeric(exact.ExactValue!);
        var difference = Math.Abs(value - numerical.Value);
        var agrees = numerical.Finished() && difference <= Math.Max(options.Tolerance, 4 * numerical.AchievedError);
        if (!numerical.Finished()) return exact with { Numerical = numerical };
        return agrees
            ? exact with { Numerical = numerical }
            : exact with
            {
                Status = CalculusStatus.Unevaluated, ExactValue = null, Basis = IntegralValueBasis.None, Numerical = numerical, Convergence = IntegralConvergence.Unknown,
                Diagnostic = "The exact value " + exact.ExactValue!.CanonicalForm + " differs from the numerical value " + numerical.Value.ToString("R", System.Globalization.CultureInfo.InvariantCulture) + " by more than the numerical error allows, so it is rejected."
            };
    }

    private static bool Finished(this NumericalIntegralReport report) => report.Converged || report.Termination == QuadratureTermination.FixedRuleCompleted;

    private static CalculusInterval RangeScope(ExpressionNode? low, ExpressionNode? high, double lowValue, double highValue)
        => new(low, high, low is not null, high is not null);

    private static bool IsInterior(double value, double low, double high) => value > low && value < high;

    private static double Numeric(ExpressionNode node)
        => DoubleFunction.TryCompile(node, "\u0001", out var f, out _) ? f(0) : double.NaN;
}
