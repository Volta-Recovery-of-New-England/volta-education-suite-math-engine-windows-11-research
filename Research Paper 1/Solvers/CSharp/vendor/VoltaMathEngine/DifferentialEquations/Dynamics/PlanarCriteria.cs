using System.Collections.Immutable;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.DifferentialEquations.Dynamics;

/// <summary>A Dulac weight B = x^a · y^b · W(x, y) with integer exponents (possibly negative) and a polynomial factor W.</summary>
internal sealed record DulacWeight(int XExponent, int YExponent, SparsePolynomial Factor)
{
    internal static DulacWeight One { get; } = new(0, 0, PolynomialVectorField.Constant(Rational.One));
}

/// <summary>
/// div(B·F) for a Dulac weight, written as x^XPower · y^YPower · Bracket with a polynomial bracket. For B = x^a·y^b·W the bracket is
/// y·(a·W·P + x·∂(W·P)/∂x) + x·(b·W·Q + y·∂(W·Q)/∂y) and the powers are a − 1 and b − 1.
/// </summary>
internal sealed record DulacDivergence(int XPower, int YPower, SparsePolynomial Bracket);

/// <summary>A closed annulus between two concentric circles with a rational centre; an inner radius of zero makes it a closed disk.</summary>
internal sealed record Annulus(Rational CenterX, Rational CenterY, Rational InnerRadius, Rational OuterRadius);

/// <summary>One criterion's verdict and the hypotheses behind it. The verdict condition names the failing hypothesis when it is not proven.</summary>
internal sealed record CriterionVerdict(string Criterion, DynamicsCondition Verdict, ImmutableArray<DynamicsCondition> Hypotheses)
{
    internal DynamicsDisposition Disposition => Verdict.Disposition;
    internal bool IsProven => Verdict.IsProven && Verdict.Status == AmpStatus.Exact;
    internal DynamicsCondition? Hypothesis(string name) => Hypotheses.FirstOrDefault(h => h.Name == name);
}

/// <summary>
/// The three planar criteria, each reported on its own. <see cref="Combined"/> is <see cref="DynamicsDisposition.Contradiction"/> only when a
/// nonexistence criterion and the existence criterion are both proven and the annulus lies inside the nonexistence domain; otherwise it is null.
/// </summary>
internal sealed record PlanarCriteriaReport(
    CriterionVerdict Bendixson,
    CriterionVerdict? Dulac,
    CriterionVerdict PoincareBendixson,
    bool? AnnulusInsideDomain,
    DynamicsDisposition? Combined,
    string Detail);

/// <summary>The names of the planar criteria and their hypotheses.</summary>
internal static class PlanarHypotheses
{
    internal const string Bendixson = "Bendixson";
    internal const string Dulac = "Dulac";
    internal const string PoincareBendixson = "Poincaré–Bendixson";
    internal const string PlanarField = "planar field";
    internal const string NotIdenticallyZero = "divergence not identically zero";
    internal const string StrictSign = "divergence strictly of one sign on the domain";
    internal const string WeightValid = "weight smooth and nonvanishing on the domain";
    internal const string AnnulusValid = "annulus radii";
    internal const string Compact = "region compact";
    internal const string OuterFlux = "flux inward across the outer circle";
    internal const string InnerFlux = "flux outward across the inner circle";
    internal const string PositivelyInvariant = "region positively invariant";
    internal const string NoEquilibrium = "no equilibrium in the region";
    internal const string RegionValid = "region boundary";
    internal const string BoundaryFlux = "flux nowhere outward across the boundary";
}

/// <summary>
/// Bendixson's and Dulac's criteria for the nonexistence of closed orbits, and the Poincaré–Bendixson criterion for their existence, for a planar
/// polynomial field (P, Q). Each criterion is evaluated on its own and returns proven, failed (naming the hypothesis that failed) or unknown; they
/// are never merged into one result that needs all three.
/// <para>
/// The nonexistence domain D is a sign-declared region in x and y: an orthant, a half-plane or the whole plane. Every such set is convex and
/// therefore simply connected, which is what the Bendixson–Dulac argument needs (the region enclosed by a closed orbit in D lies in D).
/// The conclusion is that no closed orbit lies entirely in D. The divergence is required to be strictly of one sign on D; a divergence that
/// is only semidefinite is reported as failing that hypothesis.
/// </para>
/// <para>Every sign is decided by <see cref="ExactSign"/>; nothing is sampled or evaluated numerically.</para>
/// </summary>
internal static partial class PlanarCriteria
{
    /// <summary>Bendixson's criterion on <paramref name="domain"/>: div F strictly of one sign there rules out closed orbits lying in it.</summary>
    internal static CriterionVerdict Bendixson(PolynomialVectorField field, SignDomain domain)
    {
        ArgumentNullException.ThrowIfNull(field);
        ArgumentNullException.ThrowIfNull(domain);
        if (field.Dimension != 2) return NotPlanar(PlanarHypotheses.Bendixson);
        return DivergenceVerdict(PlanarHypotheses.Bendixson, field.Divergence(), domain, [], "div F");
    }

    /// <summary>
    /// The exact divergence of B·F in the factored form of <see cref="DulacDivergence"/>, before any common powers of x or y are cancelled.
    /// </summary>
    internal static DulacDivergence DulacDivergenceOf(PolynomialVectorField field, DulacWeight weight)
    {
        ArgumentNullException.ThrowIfNull(field);
        ArgumentNullException.ThrowIfNull(weight);
        if (field.Dimension != 2) throw new ArgumentException("Dulac's criterion needs a planar field.", nameof(field));
        var (x, y) = (field.Variables[0], field.Variables[1]);
        var wp = weight.Factor.Multiply(field.Components[0]);
        var wq = weight.Factor.Multiply(field.Components[1]);
        var a = PolynomialVectorField.Constant(new Rational(weight.XExponent, 1));
        var b = PolynomialVectorField.Constant(new Rational(weight.YExponent, 1));
        var xs = PolynomialVectorField.Variable(x);
        var ys = PolynomialVectorField.Variable(y);
        var bracket = ys.Multiply(a.Multiply(wp).Add(xs.Multiply(wp.Derivative(x))))
            .Add(xs.Multiply(b.Multiply(wq).Add(ys.Multiply(wq.Derivative(y)))));
        return new(weight.XExponent - 1, weight.YExponent - 1, bracket);
    }

    /// <summary>
    /// Dulac's criterion with the weight B = x^a·y^b·W on <paramref name="domain"/>. The weight must be C¹ and nonvanishing on the domain: a nonzero
    /// exponent needs its variable strictly signed there, and W must be strictly signed by an exact decision. Then div(B·F) strictly of one sign on
    /// the domain rules out closed orbits lying in it.
    /// </summary>
    internal static CriterionVerdict Dulac(PolynomialVectorField field, SignDomain domain, DulacWeight weight)
    {
        ArgumentNullException.ThrowIfNull(field);
        ArgumentNullException.ThrowIfNull(domain);
        ArgumentNullException.ThrowIfNull(weight);
        if (field.Dimension != 2) return NotPlanar(PlanarHypotheses.Dulac);
        var (x, y) = (field.Variables[0], field.Variables[1]);

        var weightCondition = WeightCondition(weight, x, y, domain);
        if (!weightCondition.IsProven)
            return new(PlanarHypotheses.Dulac, weightCondition with { Name = PlanarHypotheses.Dulac }, [weightCondition]);

        var raw = DulacDivergenceOf(field, weight);
        if (raw.Bracket.IsZero)
            return DivergenceVerdict(PlanarHypotheses.Dulac, raw.Bracket, domain, [weightCondition], "div(B·F)");

        // Cancel common powers of x and y between the bracket and the prefactor. Nonnegative leftover powers go back into the polynomial; a negative
        // leftover can only come from a negative exponent, whose variable the weight condition has already required to be strictly signed.
        var (bracket, xPower) = CancelPower(raw.Bracket, x, raw.XPower);
        (bracket, var yPower) = CancelPower(bracket, y, raw.YPower);
        var sign = 1;
        foreach (var (name, power) in new[] { (x, xPower), (y, yPower) })
        {
            if (power >= 0)
            {
                bracket = bracket.Multiply(PolynomialVectorField.Variable(name).Power(power));
                continue;
            }
            switch (domain[name])
            {
                case VariableSign.Positive: break;
                case VariableSign.Negative: if (-power % 2 == 1) sign = -sign; break;
                default: throw new InvalidOperationException("A negative power survived on a variable that is not strictly signed.");
            }
        }
        var decided = sign > 0 ? bracket : bracket.Scale(-Rational.One);
        return DivergenceVerdict(PlanarHypotheses.Dulac, decided, domain, [weightCondition], "div(B·F)");
    }

    /// <summary>
    /// The Poincaré–Bendixson criterion on a closed annulus: if the annulus is positively invariant and contains no equilibrium, it contains a
    /// closed orbit. Compactness is automatic. Positive invariance needs ∇g·F &lt; 0 strictly on the outer circle and &gt; 0 strictly on the inner
    /// circle, for g = (x − cx)² + (y − cy)²; each sign is decided exactly on a rational parametrization of the circle. Equilibrium absence
    /// needs the exact system solver to list every equilibrium, each decided to lie strictly outside the closed annulus.
    /// Parameters keep the signs declared in <paramref name="parameters"/>.
    /// </summary>
    internal static CriterionVerdict PoincareBendixson(PolynomialVectorField field, Annulus annulus, SignDomain parameters)
    {
        ArgumentNullException.ThrowIfNull(field);
        ArgumentNullException.ThrowIfNull(annulus);
        ArgumentNullException.ThrowIfNull(parameters);
        const string Name = PlanarHypotheses.PoincareBendixson;
        if (field.Dimension != 2) return NotPlanar(Name);
        if (annulus.InnerRadius.Numerator.Sign < 0 || annulus.InnerRadius >= annulus.OuterRadius)
        {
            var refused = new DynamicsCondition(PlanarHypotheses.AnnulusValid, DynamicsDisposition.Refused, AmpStatus.Exact, "exact comparison",
                "the radii must satisfy 0 ≤ inner radius < outer radius");
            return new(Name, refused with { Name = Name }, [refused]);
        }

        var hypotheses = new List<DynamicsCondition>
        {
            Proven(PlanarHypotheses.Compact, "closed and bounded", "a closed annulus or disk is closed and bounded, hence compact"),
        };
        var outer = FluxCondition(field, annulus, annulus.OuterRadius, inward: true, parameters);
        hypotheses.Add(outer);
        var inner = annulus.InnerRadius == Rational.Zero
            ? Proven(PlanarHypotheses.InnerFlux, "no inner boundary", "the region is a disk, so there is no inner circle")
            : FluxCondition(field, annulus, annulus.InnerRadius, inward: false, parameters);
        hypotheses.Add(inner);
        var invariantBlocker = new[] { outer, inner }.FirstOrDefault(static c => !c.IsProven);
        hypotheses.Add(invariantBlocker is null
            ? Proven(PlanarHypotheses.PositivelyInvariant, "boundary flux", "the field points strictly into the region across every boundary circle",
                AmpStatusRules.Weakest(outer.Status, inner.Status))
            : invariantBlocker with { Name = PlanarHypotheses.PositivelyInvariant, Detail = $"{invariantBlocker.Name}: {invariantBlocker.Detail}" });
        hypotheses.Add(EquilibriumAbsence(field, annulus));
        return Conclude(Name, hypotheses, "the annulus is compact, positively invariant and free of equilibria, so it contains a closed orbit");
    }

    /// <summary>
    /// Evaluates all three criteria independently on the same field: Bendixson and (when a weight is given) Dulac on <paramref name="domain"/>, and
    /// Poincaré–Bendixson on <paramref name="annulus"/> with the parameter signs declared in <paramref name="domain"/>.
    /// </summary>
    internal static PlanarCriteriaReport Evaluate(PolynomialVectorField field, SignDomain domain, DulacWeight? weight, Annulus annulus)
    {
        ArgumentNullException.ThrowIfNull(field);
        var bendixson = Bendixson(field, domain);
        var dulac = weight is null ? null : Dulac(field, domain, weight);
        var existence = PoincareBendixson(field, annulus, domain);
        bool? inside = field.Dimension == 2 ? AnnulusInside(annulus, domain, field.Variables[0], field.Variables[1]) : null;
        return Combine(bendixson, dulac, existence, inside);
    }

    /// <summary>
    /// Reports the verdicts side by side. Only when a nonexistence verdict and the existence verdict are both proven and the annulus is known to
    /// lie inside the nonexistence domain is the combined disposition a contradiction: the hypotheses (domain, weight, annulus or parameter signs)
    /// then need to be rechecked.
    /// </summary>
    internal static PlanarCriteriaReport Combine(CriterionVerdict bendixson, CriterionVerdict? dulac, CriterionVerdict poincareBendixson, bool? annulusInsideDomain)
    {
        ArgumentNullException.ThrowIfNull(bendixson);
        ArgumentNullException.ThrowIfNull(poincareBendixson);
        var nonexistence = bendixson.IsProven || dulac?.IsProven == true;
        if (nonexistence && poincareBendixson.IsProven && annulusInsideDomain == true)
        {
            var which = bendixson.IsProven ? PlanarHypotheses.Bendixson : PlanarHypotheses.Dulac;
            return new(bendixson, dulac, poincareBendixson, annulusInsideDomain, DynamicsDisposition.Contradiction,
                $"{which} rules out a closed orbit in the domain, but Poincaré–Bendixson proves one in an annulus inside it; recheck the domain, weight, annulus and parameter signs");
        }
        return new(bendixson, dulac, poincareBendixson, annulusInsideDomain, null, "the criteria are reported independently");
    }

    /// <summary>
    /// Whether the closed annulus lies inside the sign-declared domain, decided exactly. The annulus contains the points (cx ± r_out, cy) and
    /// (cx, cy ± r_out), so each coordinate's range over it is [c − r_out, c + r_out].
    /// </summary>
    internal static bool AnnulusInside(Annulus annulus, SignDomain domain, string x, string y)
    {
        ArgumentNullException.ThrowIfNull(annulus);
        ArgumentNullException.ThrowIfNull(domain);
        return Within(annulus.CenterX, annulus.OuterRadius, domain[x]) && Within(annulus.CenterY, annulus.OuterRadius, domain[y]);

        static bool Within(Rational center, Rational radius, VariableSign sign) => sign switch
        {
            VariableSign.Positive => center - radius > Rational.Zero,
            VariableSign.NonNegative => center - radius >= Rational.Zero,
            VariableSign.Negative => center + radius < Rational.Zero,
            VariableSign.NonPositive => center + radius <= Rational.Zero,
            _ => true,
        };
    }

    // ---- nonexistence ----

    private static CriterionVerdict DivergenceVerdict(string criterion, SparsePolynomial divergence, SignDomain domain, List<DynamicsCondition> hypotheses, string what)
    {
        if (divergence.IsZero)
        {
            var zero = new DynamicsCondition(PlanarHypotheses.NotIdenticallyZero, DynamicsDisposition.Failed, AmpStatus.Exact, "identically zero", $"{what} is identically zero");
            hypotheses.Add(zero);
            return new(criterion, zero with { Name = criterion, Detail = $"{PlanarHypotheses.NotIdenticallyZero}: {zero.Detail}" }, [.. hypotheses]);
        }
        var decision = ExactSign.DecideOrCertify(divergence, domain, static c => c is SignClass.Positive or SignClass.Negative);
        var condition = decision.Class switch
        {
            SignClass.Positive or SignClass.Negative => Proven(PlanarHypotheses.StrictSign, decision.Route,
                $"{what} is {decision.Class} on the domain: {decision.Detail}", decision.Status),
            SignClass.Zero => new DynamicsCondition(PlanarHypotheses.StrictSign, DynamicsDisposition.Failed, AmpStatus.Exact, decision.Route, $"{what} is identically zero"),
            SignClass.NonNegative or SignClass.NonPositive => new DynamicsCondition(PlanarHypotheses.StrictSign, DynamicsDisposition.Failed, AmpStatus.Exact, decision.Route,
                $"{what} is only {decision.Class} on the domain, so it vanishes at some of its points: {decision.Detail}"),
            SignClass.Indefinite => new DynamicsCondition(PlanarHypotheses.StrictSign, DynamicsDisposition.Failed, AmpStatus.Exact, decision.Route,
                $"{what} changes sign on the domain: {decision.Detail}"),
            _ => new DynamicsCondition(PlanarHypotheses.StrictSign, DynamicsDisposition.Unknown, AmpStatus.Formal, decision.Route,
                $"the sign of {what} on the domain is undecided: {decision.Detail}"),
        };
        hypotheses.Add(condition);
        return Conclude(criterion, hypotheses, $"{what} is strictly of one sign on the simply connected domain, so no closed orbit lies entirely in it");
    }

    private static DynamicsCondition WeightCondition(DulacWeight weight, string x, string y, SignDomain domain)
    {
        foreach (var (name, exponent) in new[] { (x, weight.XExponent), (y, weight.YExponent) })
        {
            if (exponent == 0 || domain[name] is VariableSign.Positive or VariableSign.Negative) continue;
            return new(PlanarHypotheses.WeightValid, DynamicsDisposition.Refused, AmpStatus.Exact, "sign declarations",
                $"the weight has {name}^{exponent}, but {name} is not strictly signed on the domain ({domain[name]}), so the weight vanishes or is singular there");
        }
        var decision = ExactSign.DecideOrCertify(weight.Factor, domain, static c => c is SignClass.Positive or SignClass.Negative);
        return decision.Class switch
        {
            SignClass.Positive or SignClass.Negative => Proven(PlanarHypotheses.WeightValid, decision.Route,
                $"every nonzero exponent is on a strictly signed variable and W is {decision.Class} on the domain", decision.Status),
            SignClass.Undecided => new(PlanarHypotheses.WeightValid, DynamicsDisposition.Unknown, AmpStatus.Formal, decision.Route,
                $"the sign of W on the domain is undecided: {decision.Detail}"),
            _ => new(PlanarHypotheses.WeightValid, DynamicsDisposition.Refused, AmpStatus.Exact, decision.Route,
                $"W is {decision.Class} on the domain, not strictly signed, so the weight may vanish there"),
        };
    }

    /// <summary>Divides out the largest power of <paramref name="variable"/> common to every term and adds it to the prefactor power.</summary>
    private static (SparsePolynomial Polynomial, int Power) CancelPower(SparsePolynomial polynomial, string variable, int power)
    {
        var least = polynomial.Terms.Keys.Min(m => m.Exponents.TryGetValue(variable, out var e) ? e : 0);
        if (least == 0) return (polynomial, power);
        var result = SparsePolynomial.Zero;
        foreach (var (monomial, coefficient) in polynomial.Terms)
        {
            var exponents = monomial.Exponents.ToDictionary(static p => p.Key, static p => p.Value, StringComparer.OrdinalIgnoreCase);
            var key = exponents.Keys.First(k => string.Equals(k, variable, StringComparison.OrdinalIgnoreCase));
            exponents[key] -= least;
            result = result.Add(SparsePolynomial.FromTerm(new PolynomialMonomial(exponents), coefficient));
        }
        return (result, power + least);
    }

    // ---- existence ----

    /// <summary>
    /// The strict sign of h = (x − cx)·P + (y − cy)·Q (half of ∇g·F) on one circle. The circle minus the point (cx − r, cy) is
    /// x = cx + r(1 − t²)/(1 + t²), y = cy + 2rt/(1 + t²) for real t. Every term of h is brought over the common denominator (1 + t²)^N with
    /// N even and at least the degree of h in x and y; that denominator is positive, so the numerator, a polynomial in t, has the sign of h. The missing
    /// point is decided separately by direct substitution.
    /// </summary>
    private static DynamicsCondition FluxCondition(PolynomialVectorField field, Annulus annulus, Rational radius, bool inward, SignDomain parameters)
    {
        var name = inward ? PlanarHypotheses.OuterFlux : PlanarHypotheses.InnerFlux;
        var (x, y) = (field.Variables[0], field.Variables[1]);
        var h = PolynomialVectorField.Variable(x).Subtract(PolynomialVectorField.Constant(annulus.CenterX)).Multiply(field.Components[0])
            .Add(PolynomialVectorField.Variable(y).Subtract(PolynomialVectorField.Constant(annulus.CenterY)).Multiply(field.Components[1]));
        if (h.IsZero)
            return new(name, DynamicsDisposition.Failed, AmpStatus.Exact, "identically zero", "the field is tangent to every circle about the centre");

        var t = FreshSymbol(field, parameters);
        var domain = parameters.With(x, VariableSign.Any).With(y, VariableSign.Any);
        var ts = PolynomialVectorField.Variable(t);
        var one = PolynomialVectorField.Constant(Rational.One);
        var s = one.Add(ts.Power(2));
        var r = PolynomialVectorField.Constant(radius);
        var nx = PolynomialVectorField.Constant(annulus.CenterX).Multiply(s).Add(r.Multiply(one.Subtract(ts.Power(2))));
        var ny = PolynomialVectorField.Constant(annulus.CenterY).Multiply(s).Add(r.Multiply(ts).Scale(new Rational(2, 1)));
        var degree = h.Terms.Keys.Max(m => Exponent(m, x) + Exponent(m, y));
        var n = degree % 2 == 0 ? degree : degree + 1;
        var numerator = SparsePolynomial.Zero;
        foreach (var (monomial, coefficient) in h.Terms)
        {
            var i = Exponent(monomial, x);
            var j = Exponent(monomial, y);
            var rest = monomial.Exponents.Where(p => !string.Equals(p.Key, x, StringComparison.OrdinalIgnoreCase) && !string.Equals(p.Key, y, StringComparison.OrdinalIgnoreCase))
                .ToDictionary(static p => p.Key, static p => p.Value, StringComparer.OrdinalIgnoreCase);
            numerator = numerator.Add(SparsePolynomial.FromTerm(new PolynomialMonomial(rest), coefficient)
                .Multiply(nx.Power(i)).Multiply(ny.Power(j)).Multiply(s.Power(n - i - j)));
        }
        var wanted = inward ? SignClass.Negative : SignClass.Positive;
        var circle = ExactSign.DecideOrCertify(numerator, domain, c => c == wanted);
        var point = new Dictionary<string, Rational>(StringComparer.OrdinalIgnoreCase) { [x] = annulus.CenterX - radius, [y] = annulus.CenterY };
        var missing = ExactSign.DecideOrCertify(PolynomialVectorField.Substitute(h, point), domain, c => c == wanted);

        var where = $"the circle of radius {PolynomialRealRoots.Describe(radius)}";
        if (circle.Class == wanted && missing.Class == wanted)
            return Proven(name, $"rational parametrization, {circle.Route}",
                $"(x − cx)P + (y − cy)Q is {wanted} at every point of {where}", AmpStatusRules.Weakest(circle.Status, missing.Status));
        foreach (var (decision, part) in new[] { (circle, "the parametrized arc"), (missing, $"the point ({PolynomialRealRoots.Describe(annulus.CenterX - radius)}, {PolynomialRealRoots.Describe(annulus.CenterY)})") })
        {
            if (decision.Class == wanted || decision.Class == SignClass.Undecided) continue;
            return new(name, DynamicsDisposition.Failed, AmpStatus.Exact, decision.Route,
                $"on {part} of {where} the radial flux is {decision.Class}, not strictly {wanted}: {decision.Detail}");
        }
        var open = circle.IsDecided ? missing : circle;
        return new(name, DynamicsDisposition.Unknown, AmpStatus.Formal, open.Route, $"the sign of the radial flux on {where} is undecided: {open.Detail}");
    }

    private static DynamicsCondition EquilibriumAbsence(PolynomialVectorField field, Annulus annulus)
    {
        var innerSquared = annulus.InnerRadius * annulus.InnerRadius;
        var outerSquared = annulus.OuterRadius * annulus.OuterRadius;
        return EquilibriumAbsence(field, (ex, ey) =>
        {
            var dx = ex - annulus.CenterX;
            var dy = ey - annulus.CenterY;
            var distance = dx * dx + dy * dy;
            var inHole = annulus.InnerRadius.Numerator.Sign > 0 && distance < innerSquared;
            return !inHole && distance <= outerSquared ? $" (squared distance {PolynomialRealRoots.Describe(distance)} from the centre)" : null;
        });
    }

    /// <summary>
    /// Equilibrium absence from a complete exact listing. <paramref name="inRegion"/> returns null for a point strictly outside the closed region,
    /// otherwise a note on where in the region it lies.
    /// </summary>
    private static DynamicsCondition EquilibriumAbsence(PolynomialVectorField field, Func<Rational, Rational, string?> inRegion)
    {
        const string Name = PlanarHypotheses.NoEquilibrium;
        if (field.Parameters.Length > 0)
            return new(Name, DynamicsDisposition.Unknown, AmpStatus.Formal, "polynomial system solver",
                $"the field has the parameter(s) {string.Join(", ", field.Parameters)}, and the polynomial system solver does not accept parameters");
        if (field.Components.All(static c => c.IsZero))
            return new(Name, DynamicsDisposition.Failed, AmpStatus.Exact, "identically zero", "every point is an equilibrium");

        ExpressionNode relation = new BinaryExpression("and",
            new BinaryExpression("=", field.Components[0].ToExpression(), LiteralExpression.Integer(0)),
            new BinaryExpression("=", field.Components[1].ToExpression(), LiteralExpression.Integer(0)));
        var result = SystemSolver.Solve(new SolverRequest(relation, field.Variables));
        if (!result.ClaimsAllSolutions)
            return new(Name, DynamicsDisposition.Unknown, AmpStatus.Formal, result.ProviderId ?? "polynomial system solver",
                $"the equilibria were not listed completely ({result.Status}): {result.CompletenessNote ?? result.FallbackReason ?? "no reason given"}");
        if (result.Solutions is EmptySolutionSet)
            return Proven(Name, "polynomial system solver", "the field has no real equilibrium at all, proven complete");
        if (result.Solutions is not TupleSolutionSet tuples)
            return new(Name, DynamicsDisposition.Unknown, AmpStatus.Formal, "polynomial system solver",
                "the equilibria form a curve or family, and whether it meets the annulus is not decided here");

        var outside = new List<string>();
        foreach (var tuple in tuples.Tuples)
        {
            if (!TryRational(tuple.Values[0].Value, out var ex) || !TryRational(tuple.Values[1].Value, out var ey))
                return new(Name, DynamicsDisposition.Unknown, AmpStatus.Formal, "polynomial system solver",
                    $"the equilibrium ({tuple.Values[0].Value}, {tuple.Values[1].Value}) has an irrational coordinate, and its position relative to the annulus is not decided exactly here");
            var point = field.Point([ex, ey]);
            if (!field.Components.All(c => PolynomialVectorField.Substitute(c, point).IsZero))
                return new(Name, DynamicsDisposition.Unknown, AmpStatus.Formal, "polynomial system solver",
                    "a listed equilibrium does not satisfy the field equations exactly; the solver result is not trusted");
            var label = $"({PolynomialRealRoots.Describe(ex)}, {PolynomialRealRoots.Describe(ey)})";
            if (inRegion(ex, ey) is { } where)
                return new(Name, DynamicsDisposition.Failed, AmpStatus.Exact, "exact comparison", $"the equilibrium {label} lies in the closed region{where}");
            outside.Add(label);
        }
        return Proven(Name, "polynomial system solver, exact comparison",
            $"every equilibrium, listed completely, lies strictly outside the closed region: {string.Join(", ", outside)}");
    }

    // ---- shared ----

    private static CriterionVerdict Conclude(string criterion, List<DynamicsCondition> hypotheses, string provenDetail)
    {
        var failed = hypotheses.FirstOrDefault(static h => h.Disposition is DynamicsDisposition.Failed or DynamicsDisposition.Refused);
        var open = failed ?? hypotheses.FirstOrDefault(static h => !h.IsProven);
        if (open is null)
            return new(criterion, Proven(criterion, string.Join("; ", hypotheses.Select(static h => h.Route).Distinct()), provenDetail,
                AmpStatusRules.Weakest([.. hypotheses.Select(static h => h.Status)])), [.. hypotheses]);
        var disposition = open.Disposition == DynamicsDisposition.Refused ? DynamicsDisposition.Failed : open.Disposition;
        return new(criterion, new(criterion, disposition, open.Status, open.Route, $"{open.Name}: {open.Detail}"), [.. hypotheses]);
    }

    private static CriterionVerdict NotPlanar(string criterion)
    {
        var refused = new DynamicsCondition(PlanarHypotheses.PlanarField, DynamicsDisposition.Refused, AmpStatus.Exact, "dimension", "the criterion applies only to planar fields");
        return new(criterion, refused with { Name = criterion }, [refused]);
    }

    private static DynamicsCondition Proven(string name, string route, string detail, AmpStatus status = AmpStatus.Exact)
        => new(name, DynamicsDisposition.Proven, status, route, detail);

    private static int Exponent(PolynomialMonomial monomial, string variable) => monomial.Exponents.TryGetValue(variable, out var e) ? e : 0;

    private static string FreshSymbol(PolynomialVectorField field, SignDomain domain)
    {
        var taken = new HashSet<string>(field.Variables.Concat(field.Parameters).Concat(domain.Signs.Keys), StringComparer.OrdinalIgnoreCase);
        var candidate = "t";
        for (var k = 1; taken.Contains(candidate); k++) candidate = $"t{k}";
        return candidate;
    }

    private static bool TryRational(ExpressionNode expression, out Rational value)
    {
        value = Rational.Zero;
        if (!SparsePolynomial.TryFromExpression(expression, out var polynomial)) return false;
        if (polynomial.IsZero) return true;
        if (polynomial.Terms.Count != 1 || polynomial.Terms.Keys.Single().Exponents.Count != 0) return false;
        value = polynomial.Terms.Values.Single();
        return true;
    }
}
