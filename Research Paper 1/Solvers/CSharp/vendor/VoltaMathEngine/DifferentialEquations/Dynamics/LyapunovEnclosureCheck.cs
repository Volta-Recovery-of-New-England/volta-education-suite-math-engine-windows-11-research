using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using Ex = VoltaMathEngine.Calculus.Ex;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Parsing;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.DifferentialEquations.Dynamics;

internal static partial class LyapunovAnalysis
{
    internal const string EnclosureRoute = "certified interval enclosure";

    /// <summary>The largest number of sub-boxes the sign of the derivative is bisected into.</summary>
    internal const int EnclosureBoxLimit = 1024;

    /// <summary>
    /// The local check for a candidate or field that is not polynomial. Every function must have a certified enclosure (exp, ln, sqrt, sin, cos, tan and
    /// rational powers) and every symbol must be a state variable: a parameter has no bounded range, so it leaves the conditions unknown.
    /// <list type="bullet">
    /// <item>The equilibrium holds when every component encloses to exactly 0 at the point.</item>
    /// <item>Positivity is <see cref="LocalDefiniteness"/>: V(c) = 0 and ∇V(c) = 0 exactly and a positive definite interval Hessian on a box c ± r. A polynomial
    /// candidate is decided by <see cref="ExactSign"/> instead.</item>
    /// <item>The orbital derivative V̇ = ∇V·F is formed symbolically and simplified. If it simplifies to 0, V is conserved and V̇ ≤ 0 holds everywhere.
    /// Otherwise V̇ &lt; 0 off c is <see cref="LocalDefiniteness"/> applied to −V̇, and failing that, V̇ ≤ 0 on the positivity box is decided by
    /// <see cref="BoxSign"/>.</item>
    /// </list>
    /// Conditions decided by enclosure are certified rather than exact, and every verdict is local, on the box where they were proven. Nothing is claimed
    /// about radial unboundedness or global stability.
    /// </summary>
    internal static LyapunovCheck CheckByEnclosure(IReadOnlyList<string> variables, IReadOnlyList<string> components, IReadOnlyList<Rational> equilibrium, string candidate, SignDomain region)
    {
        ArgumentNullException.ThrowIfNull(region);
        if (components.Count != variables.Count || equilibrium.Count != variables.Count)
            throw new ArgumentException("The field and the equilibrium need one entry per state variable.");
        var parser = new MathExpressionParser();
        var conditions = new List<DynamicsCondition>();
        LyapunovCheck Done(SparsePolynomial? polynomial = null, SparsePolynomial? translated = null, DefinitenessDecision? decision = null, LyapunovVerdict verdict = LyapunovVerdict.None) =>
            new([.. equilibrium], polynomial, null, translated, null, decision, [.. conditions], verdict);

        var parsedV = parser.Parse(candidate);
        var parsedF = components.Select(c => parser.Parse(c)).ToArray();
        if (!parsedV.IsSuccess || parsedF.Any(static r => !r.IsSuccess))
        {
            conditions.Add(new(LyapunovConditions.Equilibrium, DynamicsDisposition.Refused, AmpStatus.Exact, EnclosureRoute, "the candidate or a field component could not be parsed"));
            return Done();
        }
        var v = parsedV.Expression!;
        var f = parsedF.Select(static r => r.Expression!).ToArray();
        var state = variables.ToHashSet(StringComparer.Ordinal);
        var parameters = f.Append(v).SelectMany(static e => e.TraversePreOrder()).OfType<SymbolExpression>().Select(static s => s.Name)
            .Where(n => !state.Contains(n)).Distinct(StringComparer.Ordinal).ToArray();
        var parameterNote = parameters.Length == 0 ? "" :
            $"; the parameter(s) {string.Join(", ", parameters)} have no bounded range, so no enclosure exists until rational values are substituted";
        var point = RationalBox.Point(variables, equilibrium);

        // Equilibrium: F(c) = 0 exactly.
        var values = f.Select(component => BoxEnclosure.Of(component, point)).ToArray();
        var equilibriumCondition =
            values.All(static e => e is { } x && x.Lower == Rational.Zero && x.Upper == Rational.Zero)
                ? new DynamicsCondition(LyapunovConditions.Equilibrium, DynamicsDisposition.Proven, AmpStatus.Exact, EnclosureRoute, "every component of F is exactly 0 at the point")
            : values.Any(static e => e is { } x && !x.Contains(Rational.Zero))
                ? new DynamicsCondition(LyapunovConditions.Equilibrium, DynamicsDisposition.Failed, AmpStatus.Certified, EnclosureRoute, "a component of F is certified nonzero at the point")
                : new DynamicsCondition(LyapunovConditions.Equilibrium, DynamicsDisposition.Unknown, AmpStatus.Formal, EnclosureRoute,
                    "a component of F at the point could not be shown to be exactly 0" + parameterNote);
        conditions.Add(equilibriumCondition);
        if (!equilibriumCondition.IsProven) return Done();

        var whole = region.IsUnrestricted(variables)
            ? Proven(LyapunovConditions.WholeSpace, "sign declarations", "no state variable carries a sign restriction, so the region is a neighbourhood of the equilibrium")
            : new DynamicsCondition(LyapunovConditions.WholeSpace, DynamicsDisposition.Failed, AmpStatus.Exact, "sign declarations",
                $"the region restricts a state variable ({region}); an orthant-type region is not a neighbourhood of the equilibrium, so no stability verdict follows from it");
        conditions.Add(whole);

        // Positivity.
        SparsePolynomial? polynomial = null, translated = null;
        DefinitenessDecision? decision = null;
        DynamicsCondition positive;
        Rational? radius = null;
        if (PolynomialVectorField.TryParsePolynomial(candidate, out var vPolynomial))
        {
            polynomial = vPolynomial;
            translated = ShiftTo(vPolynomial, variables, equilibrium);
            decision = ExactSign.PositiveDefinite(translated, variables, region);
            positive = PositivityCondition(decision);
        }
        else
        {
            var local = LocalDefiniteness.Decide(v, variables, equilibrium);
            radius = local.Radius;
            positive = local.Outcome switch
            {
                LocalDefinitenessOutcome.PositiveDefinite => new(LyapunovConditions.PositiveDefinite, DynamicsDisposition.Proven, AmpStatus.Certified, EnclosureRoute, local.Detail),
                LocalDefinitenessOutcome.NotPositiveDefinite => new(LyapunovConditions.PositiveDefinite, DynamicsDisposition.Failed, AmpStatus.Certified, EnclosureRoute, local.Detail),
                _ => new(LyapunovConditions.PositiveDefinite, DynamicsDisposition.Unknown, AmpStatus.Formal, EnclosureRoute, local.Detail + parameterNote),
            };
        }
        conditions.Add(positive);

        // Orbital derivative.
        var (nonPositive, negativeDefinite) = DerivativeConditions(v, f, variables, equilibrium, radius, parameterNote);
        conditions.Add(nonPositive);
        conditions.Add(negativeDefinite);
        conditions.Add(new(LyapunovConditions.RadiallyUnbounded, DynamicsDisposition.Unknown, AmpStatus.Formal, EnclosureRoute,
            "enclosures decide the conditions on a bounded box only, so radial unboundedness and global statements are not decided"));

        static bool Certain(DynamicsCondition c) => c.IsProven && c.Status is AmpStatus.Exact or AmpStatus.Certified;
        var verdict = LyapunovVerdict.None;
        if (Certain(equilibriumCondition) && Certain(whole) && Certain(positive))
        {
            if (Certain(negativeDefinite)) verdict = LyapunovVerdict.LocallyAsymptoticallyStable;
            else if (Certain(nonPositive)) verdict = LyapunovVerdict.Stable;
        }
        return Done(polynomial, translated, decision, verdict);
    }

    private static (DynamicsCondition NonPositive, DynamicsCondition NegativeDefinite) DerivativeConditions(ExpressionNode v, IReadOnlyList<ExpressionNode> f,
        IReadOnlyList<string> variables, IReadOnlyList<Rational> centre, Rational? radius, string parameterNote)
    {
        var differentiator = new CalculusDifferentiator();
        ExpressionNode? vdot = null;
        for (var i = 0; i < variables.Count; i++)
        {
            var partial = differentiator.Differentiate(v, variables[i]);
            if (partial.Status != CalculusStatus.Exact || partial.Expression is null)
            {
                var unknown = new DynamicsCondition(LyapunovConditions.DerivativeNonPositive, DynamicsDisposition.Unknown, AmpStatus.Formal, EnclosureRoute,
                    "the gradient of the candidate was not formed exactly");
                return (unknown, unknown with { Name = LyapunovConditions.DerivativeNegativeDefinite });
            }
            var term = Ex.Mul(partial.Expression, f[i]);
            vdot = vdot is null ? term : Ex.Add(vdot, term);
        }
        vdot = Ex.SimplifyKeeping(vdot!, []);
        // Like terms are collected over the transcendental atoms, so y·(−sin x − y/2) + y·sin x becomes −y²/2. A rewrite that cancels a factor
        // assumes it is nonzero, so it is kept only when it needed no such condition.
        var normalized = AlgebraicNormalizer.Normalize(vdot);
        if (normalized.Conditions.Count == 0) vdot = normalized.Expression;
        var shown = Ui.ReadableMathFormatter.Format(vdot);
        if (Ex.TryRational(vdot, out var constant) && constant == Rational.Zero)
            return (Proven(LyapunovConditions.DerivativeNonPositive, "symbolic simplification", "V̇ simplifies to 0, so V is conserved and V̇ ≤ 0 everywhere"),
                new(LyapunovConditions.DerivativeNegativeDefinite, DynamicsDisposition.Failed, AmpStatus.Exact, "symbolic simplification",
                    "V̇ vanishes identically, so it is not negative off the equilibrium"));

        var decay = LocalDefiniteness.Decide(new UnaryExpression("-", vdot), variables, centre);
        switch (decay.Outcome)
        {
            case LocalDefinitenessOutcome.PositiveDefinite:
            {
                var proven = new DynamicsCondition(LyapunovConditions.DerivativeNegativeDefinite, DynamicsDisposition.Proven, AmpStatus.Certified, EnclosureRoute,
                    $"−V̇ for V̇ = {shown}: {decay.Detail}");
                return (proven with { Name = LyapunovConditions.DerivativeNonPositive }, proven);
            }
            case LocalDefinitenessOutcome.NotPositiveDefinite:
            {
                // At an equilibrium V̇(c) = 0, so this means ∇V̇(c) ≠ 0 or a positive second derivative along an axis: V̇ > 0 arbitrarily close to c.
                var failed = new DynamicsCondition(LyapunovConditions.DerivativeNegativeDefinite, DynamicsDisposition.Failed, AmpStatus.Certified, EnclosureRoute,
                    $"V̇ = {shown} takes positive values arbitrarily close to the equilibrium ({decay.Detail} for −V̇)");
                return (failed with { Name = LyapunovConditions.DerivativeNonPositive }, failed);
            }
            default:
                return (SignOnBox(vdot, variables, centre, radius, shown, parameterNote),
                    new(LyapunovConditions.DerivativeNegativeDefinite, DynamicsDisposition.Unknown, AmpStatus.Formal, EnclosureRoute, $"V̇ = {shown}: {decay.Detail}{parameterNote}"));
        }
    }

    /// <summary>V̇ ≤ 0 on the box c ± r where positivity was proven, by bisection. Without that radius there is no box to decide it on.</summary>
    private static DynamicsCondition SignOnBox(ExpressionNode vdot, IReadOnlyList<string> variables, IReadOnlyList<Rational> centre, Rational? radius, string shown, string parameterNote)
    {
        if (radius is not { } r)
            return new(LyapunovConditions.DerivativeNonPositive, DynamicsDisposition.Unknown, AmpStatus.Formal, EnclosureRoute,
                $"V̇ = {shown} was not decided at the equilibrium, and there is no proven positivity box to bisect{parameterNote}");
        var sign = BoxSign.Prove(vdot, RationalBox.Around(variables, centre, r), SignTarget.NonPositive, EnclosureBoxLimit);
        var where = $"on the box c ± {r}";
        return sign.Outcome switch
        {
            BoxSignOutcome.Proven => new(LyapunovConditions.DerivativeNonPositive, DynamicsDisposition.Proven, AmpStatus.Certified, EnclosureRoute, $"V̇ = {shown} ≤ 0 {where}: {sign.Detail}"),
            BoxSignOutcome.Refuted => new(LyapunovConditions.DerivativeNonPositive, DynamicsDisposition.Failed, AmpStatus.Certified, EnclosureRoute,
                $"V̇ = {shown} is positive at ({string.Join(", ", variables.Select(name => sign.Witness![name].ToString()))}) {where}"),
            BoxSignOutcome.ResourceLimited => new(LyapunovConditions.DerivativeNonPositive, DynamicsDisposition.ResourceLimited, AmpStatus.Formal, EnclosureRoute, $"V̇ = {shown} {where}: {sign.Detail}"),
            _ => new(LyapunovConditions.DerivativeNonPositive, DynamicsDisposition.Unknown, AmpStatus.Formal, EnclosureRoute, $"V̇ = {shown} {where}: {sign.Detail}{parameterNote}"),
        };
    }
}
