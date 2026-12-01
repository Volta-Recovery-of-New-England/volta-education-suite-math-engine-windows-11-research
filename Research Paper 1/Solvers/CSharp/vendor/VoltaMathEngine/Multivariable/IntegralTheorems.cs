using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Multivariable;

/// <summary>
/// Both sides of an integral theorem, evaluated separately. Whether the theorem may be cited is carried by <see cref="Application"/> and is
/// independent of whether the two numbers agree: a theorem is never named as justification unless every hypothesis is verified, and an agreement
/// of the numbers is never taken as proof of a hypothesis.
/// </summary>
public sealed record TheoremWorkflowResult(string Theorem, TheoremApplication Application, CalculusStatus Status, ExpressionNode? BoundaryExact, double? BoundaryValue,
    ExpressionNode? InteriorExact, double? InteriorValue, NumericalAgreement Agreement, string Orientation, ImmutableArray<string> Notes, string? Diagnostic = null)
{
    public bool IsApplicable => Application.IsApplicable;
    public bool BothSidesEvaluated => BoundaryValue is not null && InteriorValue is not null;
}

/// <summary>Green's theorem, Stokes' theorem and the divergence theorem as workflows that evaluate each side, check each hypothesis, and report both.</summary>
public sealed class IntegralTheorems(MultivariableOptions? options = null, MultipleIntegralProfile? profile = null)
{
    private readonly MultivariableOptions _options = options ?? MultivariableOptions.Default;
    private readonly MultipleIntegralProfile _profile = profile ?? MultipleIntegralProfile.Default;
    private readonly VectorFieldOperator _operator = new(options);
    private readonly LineSurfaceIntegrator _integrator = new(options, profile);

    private const int SamplesPerAxis = 9;

    private static NumericalAgreement Compare(double? boundary, double? interior)
    {
        if (boundary is not { } a || interior is not { } b) return NumericalAgreement.NotChecked;
        return Math.Abs(a - b) <= 1e-5 * Math.Max(1.0, Math.Max(Math.Abs(a), Math.Abs(b))) ? NumericalAgreement.Agrees : NumericalAgreement.Disagrees;
    }

    private static TheoremWorkflowResult Unsupported(string theorem, string orientation, string reason)
        => new(theorem, new(theorem, [new("The inputs describe a supported configuration", PrerequisiteStatus.Disproven, reason)]), CalculusStatus.Unsupported, null, null, null, null,
            NumericalAgreement.NotChecked, orientation, [], reason);

    // ---- hypotheses ----

    private TheoremPrerequisite FieldSmooth(VectorField field, IReadOnlyList<double[]> points, string where)
    {
        const string Hypothesis = "The field has continuous first partial derivatives on an open set containing the region";
        if (field.Restrictions.IsDefaultOrEmpty && field.Domain.IsEntireSpace && field.Components.All(RationalFunctionIdentity.IsPolynomial))
            return new(Hypothesis, PrerequisiteStatus.Verified, "Every component is a polynomial, which is continuously differentiable on the whole space.");
        var domain = field.Domain;
        foreach (var p in points)
            if (domain.Contains(p) == DomainMembership.Outside)
                return new(Hypothesis, PrerequisiteStatus.Disproven, "The field is not defined at (" + string.Join(", ", p.Select(static v => v.ToString("G6", CultureInfo.InvariantCulture))) + ") in " + where + ".");
        return new(Hypothesis, PrerequisiteStatus.Unknown, "The field was sampled at " + points.Count + " points of " + where + " and none lay outside its domain, but smoothness is not proven.");
    }

    private static TheoremPrerequisite Ordered(IReadOnlyList<IteratedLevel> levels, string hypothesis)
    {
        var verdict = RegionOrdering.Check(levels);
        return new(hypothesis, verdict.Ordered switch { true => PrerequisiteStatus.Verified, false => PrerequisiteStatus.Disproven, null => PrerequisiteStatus.Unknown }, verdict.Evidence);
    }

    private static string FreshName(string preferred, params IEnumerable<ExpressionNode>[] sources)
    {
        var used = sources.SelectMany(static s => s).SelectMany(static n => n.TraversePreOrder().OfType<SymbolExpression>()).Select(static s => s.Name).ToHashSet(StringComparer.Ordinal);
        var name = preferred;
        while (used.Contains(name)) name = "zz_" + name;
        return name;
    }

    private static ImmutableArray<ParametricCurve> RegionBoundary(IteratedLevel outer, IteratedLevel inner, string t, Func<ExpressionNode, ExpressionNode, ImmutableArray<ExpressionNode>> embed)
    {
        ExpressionNode At(ExpressionNode e, ExpressionNode v) => Ex.SimplifyKeeping(Ex.Substitute(e, outer.Variable, v), []);
        var tt = Ex.Sym(t);
        var (a, b) = (outer.Lower, outer.Upper);
        var pieces = ImmutableArray.CreateBuilder<ParametricCurve>();
        pieces.Add(new(t, embed(tt, At(inner.Lower, tt)), a, b));
        var rightGap = Ex.SimplifyKeeping(Ex.Sub(At(inner.Upper, b), At(inner.Lower, b)), []);
        if (!Ex.IsZero(rightGap)) pieces.Add(new(t, embed(b, Ex.SimplifyKeeping(Ex.Add(At(inner.Lower, b), Ex.Mul(tt, rightGap)), [])), Ex.Int(0), Ex.Int(1)));
        pieces.Add(new ParametricCurve(t, embed(tt, At(inner.Upper, tt)), a, b).Reversed());
        var leftGap = Ex.SimplifyKeeping(Ex.Sub(At(inner.Lower, a), At(inner.Upper, a)), []);
        if (!Ex.IsZero(leftGap)) pieces.Add(new(t, embed(a, Ex.SimplifyKeeping(Ex.Add(At(inner.Upper, a), Ex.Mul(tt, leftGap)), [])), Ex.Int(0), Ex.Int(1)));
        return pieces.ToImmutable();
    }

    // ---- Green ----

    /// <summary>Green's theorem for a planar field over the region x in [a, b], g1(x) &lt;= y &lt;= g2(x), with the boundary traversed counterclockwise.</summary>
    public TheoremWorkflowResult Green(VectorField field, IteratedLevel outer, IteratedLevel inner)
    {
        ArgumentNullException.ThrowIfNull(field);
        const string Theorem = "Green's theorem";
        const string Orientation = "The boundary is traversed counterclockwise with the region on the left: the lower edge left to right, the right edge upward, the upper edge right to left, the left edge downward.";
        if (field.Dimension != 2) return Unsupported(Theorem, Orientation, "Green's theorem needs a planar field with two components.");
        if (outer.Variable != field.Variables[0] || inner.Variable != field.Variables[1])
            return Unsupported(Theorem, Orientation, "The region variables must be the field variables in order, outer " + field.Variables[0] + " then inner " + field.Variables[1] + ".");
        if (Ex.Mentions(outer.Lower, outer.Variable) || Ex.Mentions(outer.Upper, outer.Variable) || Ex.Mentions(outer.Lower, inner.Variable) || Ex.Mentions(outer.Upper, inner.Variable))
            return Unsupported(Theorem, Orientation, "The outer bounds must be constants.");

        var levels = new[] { outer, inner };
        var t = FreshName("t", [outer.Lower, outer.Upper, inner.Lower, inner.Upper], field.Components);
        var boundary = new PiecewiseCurve(RegionBoundary(outer, inner, t, static (x, y) => [x, y]));
        var composition = boundary.Compose();
        var smooth = FieldSmooth(field, RegionSampling.Points(levels, SamplesPerAxis), "the region");
        var application = new TheoremApplication(Theorem,
        [
            smooth,
            Ordered(levels, "The region is bounded below and above by piecewise smooth graphs with the lower graph never above the upper"),
            new("The boundary is a closed piecewise smooth curve", composition.Closed ? PrerequisiteStatus.Verified : PrerequisiteStatus.Disproven,
                composition.Closed ? "The edges join end to start and the last edge returns to the first." : "The edges leave " + composition.Gaps.Length + " gaps."),
            new("The boundary is positively oriented", PrerequisiteStatus.Verified, "The edges are built counterclockwise from the region's bounds.")
        ]);

        var curl = _operator.Curl(field);
        var line = boundary.VectorLine(field, _integrator);
        var notes = ImmutableArray.CreateBuilder<string>();
        ExpressionNode? interiorExact = null;
        double? interiorValue = null;
        string? interiorDiagnostic = null;
        if (curl.Scalar is { } scalarCurl) (interiorExact, interiorValue, interiorDiagnostic) = Interior(scalarCurl, curl.Zero, [outer, inner]);
        else notes.Add("The scalar curl was not formed: " + curl.Diagnostic);
        return Finish(Theorem, application, Orientation, line.ExactValue, line.Approximate, interiorExact, interiorValue, notes, line.Diagnostic ?? interiorDiagnostic);
    }

    private (ExpressionNode? Exact, double? Value, string? Diagnostic) Interior(ExpressionNode integrand, ZeroCheck zero, IReadOnlyList<IteratedLevel> levels)
    {
        if (zero.IsProven) return (Ex.Int(0), 0.0, null);
        var result = new MultipleIntegrator(_options, _profile).Integrate(new IteratedIntegral(integrand, [.. levels]), MultipleIntegralMode.Auto, crossCheck: true);
        return result.Status == CalculusStatus.Exact ? (result.ExactValue, result.Approximate, null) : (null, null, result.Diagnostic);
    }

    private static TheoremWorkflowResult Finish(string theorem, TheoremApplication application, string orientation, ExpressionNode? boundaryExact, double? boundaryValue,
        ExpressionNode? interiorExact, double? interiorValue, ImmutableArray<string>.Builder notes, string? diagnostic)
    {
        var status = boundaryValue is not null && interiorValue is not null ? CalculusStatus.Exact : CalculusStatus.Unevaluated;
        return new(theorem, application, status, boundaryExact, boundaryValue, interiorExact, interiorValue, Compare(boundaryValue, interiorValue), orientation, notes.ToImmutable(),
            status == CalculusStatus.Exact ? null : diagnostic ?? "One side could not be evaluated.");
    }

    // ---- Stokes ----

    private static bool IsGraphParametrization(ParametricSurface surface)
        => surface.Components[0] is SymbolExpression a && a.Name == surface.U && surface.Components[1] is SymbolExpression b && b.Name == surface.V;

    /// <summary>Stokes' theorem for a spatial field over a parametrized surface. The boundary follows the right-hand rule with respect to the surface normal.</summary>
    public TheoremWorkflowResult Stokes(VectorField field, ParametricSurface surface)
    {
        ArgumentNullException.ThrowIfNull(field);
        ArgumentNullException.ThrowIfNull(surface);
        const string Theorem = "Stokes' theorem";
        var orientation = "The normal is " + (surface.NormalSign < 0 ? "the opposite of " : "") + "S_" + surface.U + " x S_" + surface.V + ", and the boundary runs counterclockwise about it by the right-hand rule.";
        if (field.Dimension != 3) return Unsupported(Theorem, orientation, "Stokes' theorem needs a field with three components.");
        if (Ex.Mentions(surface.Outer.Lower, surface.U) || Ex.Mentions(surface.Outer.Upper, surface.U) || Ex.Mentions(surface.Outer.Lower, surface.V) || Ex.Mentions(surface.Outer.Upper, surface.V))
            return Unsupported(Theorem, orientation, "The outer parameter bounds must be constants.");

        var levels = new[] { surface.Outer, surface.Inner };
        var surfacePoints = RegionSampling.Points(levels, SamplesPerAxis).Select(p => surface.PointAt(p[0], p[1])).Where(static p => p is not null).Select(static p => p!).ToList();
        var tangents = surface.Tangents();
        var regularity = Regularity(surface, tangents, levels);
        var t = FreshName("t", [surface.Outer.Lower, surface.Outer.Upper, surface.Inner.Lower, surface.Inner.Upper], surface.Components, field.Components);
        var pieces = RegionBoundary(surface.Outer, surface.Inner, t, (u, v) => [.. surface.Components.Select(c => SimultaneousSubstitution.Apply(c, [surface.U, surface.V], [u, v]))]);
        var ordered = surface.NormalSign < 0 ? [.. pieces.Reverse().Select(static p => p.Reversed())] : pieces;
        var boundary = new PiecewiseCurve(ordered);
        var composition = boundary.Compose();
        var application = new TheoremApplication(Theorem,
        [
            FieldSmooth(field, surfacePoints, "the surface"),
            regularity,
            Ordered(levels, "The parameter region is bounded by graphs with the lower never above the upper"),
            new("The boundary of the surface is a closed piecewise smooth curve", composition.Closed ? PrerequisiteStatus.Verified : PrerequisiteStatus.Disproven,
                composition.Closed ? "The images of the parameter region's edges join end to start." : "The boundary pieces leave " + composition.Gaps.Length + " gaps, so the surface boundary is not a single closed curve."),
            new("The boundary orientation matches the surface normal by the right-hand rule", PrerequisiteStatus.Verified, "The parameter region's boundary is taken counterclockwise in the parameters and reversed when the normal is reversed.")
        ]);

        var curl = _operator.Curl(field);
        var line = boundary.VectorLine(field, _integrator);
        var notes = ImmutableArray.CreateBuilder<string>();
        double? interiorValue = null;
        ExpressionNode? interiorExact = null;
        string? diagnostic = line.Diagnostic;
        if (curl.Vector is { } vector)
        {
            var curlField = new VectorField(field.Variables, vector.Components, field.Restrictions);
            if (curl.Zero.IsProven) (interiorExact, interiorValue) = (Ex.Int(0), 0.0);
            else
            {
                var flux = _integrator.Flux(surface, curlField);
                if (flux.IsEvaluated) { interiorValue = flux.Approximate; interiorExact = flux.ExactValue; }
                else diagnostic ??= flux.Diagnostic;
            }
        }
        else notes.Add("The curl was not formed: " + curl.Diagnostic);
        var status = line.Approximate is not null && interiorValue is not null ? CalculusStatus.Exact : CalculusStatus.Unevaluated;
        return new(Theorem, application, status, line.ExactValue, line.Approximate, interiorExact, interiorValue, Compare(line.Approximate, interiorValue), orientation, notes.ToImmutable(),
            status == CalculusStatus.Exact ? null : diagnostic ?? "One side could not be evaluated.");
    }

    private static TheoremPrerequisite Regularity(ParametricSurface surface, (ExpressionVector Tu, ExpressionVector Tv, ExpressionVector Normal)? tangents, IReadOnlyList<IteratedLevel> levels)
    {
        const string Hypothesis = "The surface is a smooth, non-self-intersecting piece with a nonvanishing normal";
        if (tangents is null) return new(Hypothesis, PrerequisiteStatus.Unknown, "The surface could not be differentiated exactly.");
        var normal = tangents.Value.Normal;
        var constants = normal.Components.Select(c => Ex.TryRational(c, out var r) ? (Numerics.Rational?)r : null).ToArray();
        if (constants.All(static c => c is not null) && constants.Any(static c => c != Numerics.Rational.Zero))
            return new(Hypothesis, PrerequisiteStatus.Verified, "The normal is a nonzero constant vector, so the parametrization is an affine one-to-one map.");
        if (IsGraphParametrization(surface))
            return new(Hypothesis, PrerequisiteStatus.Verified, "The surface is a graph over the parameter region, so it is one-to-one and its normal has a unit component.");
        var compiled = normal.Components.Select(c => DoubleFunction.TryCompileN(c, [surface.U, surface.V], out var f) ? f : null).ToArray();
        if (compiled.Any(static f => f is null)) return new(Hypothesis, PrerequisiteStatus.Unknown, "The normal could not be evaluated.");
        var points = RegionSampling.Points(levels, SamplesPerAxis);
        foreach (var p in points)
            if (compiled.Sum(f => f!(p) * f(p)) < 1e-18)
                return new(Hypothesis, PrerequisiteStatus.Disproven, "The normal vanishes at (" + string.Join(", ", p.Select(static v => v.ToString("G6", CultureInfo.InvariantCulture))) + ").");
        return new(Hypothesis, PrerequisiteStatus.Unknown, "The normal was nonzero at " + points.Count + " sampled parameters, but that is not a proof and injectivity is not established.");
    }

    // ---- divergence ----

    /// <summary>The divergence theorem for a spatial field over the solid x in [a, b], y in [h1(x), h2(x)], z in [g1(x, y), g2(x, y)] with the boundary normal pointing outward.</summary>
    public TheoremWorkflowResult Divergence(VectorField field, IteratedLevel x, IteratedLevel y, IteratedLevel z)
    {
        ArgumentNullException.ThrowIfNull(field);
        const string Theorem = "Divergence theorem";
        const string Orientation = "Every boundary face is oriented with its normal pointing out of the solid.";
        if (field.Dimension != 3) return Unsupported(Theorem, Orientation, "The divergence theorem here needs a field with three components.");
        if (x.Variable != field.Variables[0] || y.Variable != field.Variables[1] || z.Variable != field.Variables[2])
            return Unsupported(Theorem, Orientation, "The region variables must be the field variables in order.");
        if (Ex.Mentions(x.Lower, x.Variable) || Ex.Mentions(x.Upper, x.Variable) || Ex.Mentions(x.Lower, y.Variable) || Ex.Mentions(x.Upper, y.Variable) || Ex.Mentions(x.Lower, z.Variable) || Ex.Mentions(x.Upper, z.Variable)
            || Ex.Mentions(y.Lower, y.Variable) || Ex.Mentions(y.Upper, y.Variable) || Ex.Mentions(y.Lower, z.Variable) || Ex.Mentions(y.Upper, z.Variable)
            || Ex.Mentions(z.Lower, z.Variable) || Ex.Mentions(z.Upper, z.Variable))
            return Unsupported(Theorem, Orientation, "Each bound may depend only on the variables of the levels outside it.");

        var levels = new[] { x, y, z };
        var (X, Y, Z) = (Ex.Sym(x.Variable), Ex.Sym(y.Variable), Ex.Sym(z.Variable));
        ExpressionNode Fix(ExpressionNode e, string variable, ExpressionNode value) => Ex.SimplifyKeeping(Ex.Substitute(e, variable, value), []);
        var patches = new List<ParametricSurface>
        {
            new([X, Y, z.Upper], x, y, "top", 1),
            new([X, Y, z.Lower], x, y, "bottom", -1),
            new([X, Fix(y.Upper, x.Variable, X), Z], x, new(z.Variable, Fix(Fix(z.Lower, y.Variable, y.Upper), x.Variable, X), Fix(Fix(z.Upper, y.Variable, y.Upper), x.Variable, X)), "upperWall", -1),
            new([X, Fix(y.Lower, x.Variable, X), Z], x, new(z.Variable, Fix(Fix(z.Lower, y.Variable, y.Lower), x.Variable, X), Fix(Fix(z.Upper, y.Variable, y.Lower), x.Variable, X)), "lowerWall", 1)
        };
        foreach (var (cap, sign) in new[] { (x.Upper, 1), (x.Lower, -1) })
        {
            var yLow = Fix(y.Lower, x.Variable, cap);
            var yHigh = Fix(y.Upper, x.Variable, cap);
            if (Ex.IsZero(Ex.SimplifyKeeping(Ex.Sub(yHigh, yLow), []))) continue;
            patches.Add(new([cap, Y, Z], new(y.Variable, yLow, yHigh), new(z.Variable, Fix(z.Lower, x.Variable, cap), Fix(z.Upper, x.Variable, cap)), "cap", sign));
        }

        var points = RegionSampling.Points(levels, 5);
        var ordering = Ordered(levels, "The solid is bounded by graphs with each lower bound never above its upper bound");
        var application = new TheoremApplication(Theorem,
        [
            FieldSmooth(field, points, "the solid"),
            ordering,
            new("The boundary is a closed piecewise smooth surface", ordering.Status,
                ordering.Status == PrerequisiteStatus.Verified ? "The boundary is assembled from the top, bottom, two side walls and two end caps of an ordered iterated region." : ordering.Evidence),
            new("The boundary normal points outward", PrerequisiteStatus.Verified, "Each face's normal sign is fixed from the direction of increasing or decreasing coordinate it bounds.")
        ]);

        var flux = patches.Select(p => _integrator.Flux(p, field)).ToList();
        var failed = flux.FirstOrDefault(static f => !f.IsEvaluated);
        var divergence = _operator.Divergence(field);
        var notes = ImmutableArray.CreateBuilder<string>();
        ExpressionNode? interiorExact = null;
        double? interiorValue = null;
        string? interiorDiagnostic = null;
        if (divergence.IsExact) (interiorExact, interiorValue, interiorDiagnostic) = Interior(divergence.Expression!, divergence.Zero, levels);
        else notes.Add("The divergence was not formed: " + divergence.Diagnostic);
        double? boundaryValue = failed is null ? flux.Sum(static f => f.Approximate ?? 0.0) : null;
        ExpressionNode? boundaryExact = failed is null && flux.All(static f => f.ExactValue is not null) ? Ex.SimplifyKeeping(flux.Select(static f => f.ExactValue!).Aggregate(Ex.Add), []) : null;
        return Finish(Theorem, application, Orientation, boundaryExact, boundaryValue, interiorExact, interiorValue, notes, failed?.Diagnostic ?? interiorDiagnostic);
    }
}
