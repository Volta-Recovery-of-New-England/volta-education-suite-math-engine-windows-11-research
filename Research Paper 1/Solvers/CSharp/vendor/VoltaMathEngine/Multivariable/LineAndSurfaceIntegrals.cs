using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Graphing;

namespace VoltaMathEngine.Multivariable;

internal static class SimultaneousSubstitution
{
    /// <summary>Replaces every name with its value at once, so a value that mentions another name is never replaced a second time.</summary>
    public static ExpressionNode Apply(ExpressionNode expression, IReadOnlyList<string> names, IReadOnlyList<ExpressionNode> values)
    {
        var current = expression;
        for (var i = 0; i < names.Count; i++) current = Ex.Substitute(current, names[i], Ex.Sym("zz_sub" + i));
        for (var i = 0; i < names.Count; i++) current = Ex.Substitute(current, "zz_sub" + i, values[i]);
        return current;
    }

    public static ExpressionNode Parse(string text)
    {
        var parsed = new Parsing.MathExpressionParser().Parse(text);
        return parsed.IsSuccess && parsed.Expression is not null ? parsed.Expression : throw new ArgumentException("Cannot parse '" + text + "': " + parsed.Diagnostic);
    }

    public static double? Number(ExpressionNode node)
        => DoubleFunction.TryCompile(node, "\u0000", out var f, out _) && double.IsFinite(f(0)) ? f(0) : null;
}

/// <summary>A curve r(t) in two or three dimensions on [lower, upper]. The direction of increasing t is the orientation.</summary>
public sealed record ParametricCurve
{
    public ParametricCurve(string parameter, ImmutableArray<ExpressionNode> components, ExpressionNode lower, ExpressionNode upper, string? name = null)
    {
        if (string.IsNullOrWhiteSpace(parameter)) throw new ArgumentException("A curve needs a parameter name.", nameof(parameter));
        if (components.Length is not (2 or 3)) throw new ArgumentException("A curve has two or three components, not " + components.Length + ".", nameof(components));
        if (Ex.Mentions(lower, parameter) || Ex.Mentions(upper, parameter)) throw new ArgumentException("The parameter bounds cannot mention the parameter.", nameof(lower));
        Parameter = parameter;
        Components = components;
        Lower = lower;
        Upper = upper;
        Name = name;
    }

    public string Parameter { get; }
    public ImmutableArray<ExpressionNode> Components { get; }
    public ExpressionNode Lower { get; }
    public ExpressionNode Upper { get; }
    public string? Name { get; }
    public int Dimension => Components.Length;

    public static ParametricCurve Parse(IReadOnlyList<string> components, string parameter, string lower, string upper)
        => new(parameter, [.. components.Select(SimultaneousSubstitution.Parse)], SimultaneousSubstitution.Parse(lower), SimultaneousSubstitution.Parse(upper));

    public string CanonicalText => "r(" + Parameter + ")=(" + string.Join(",", Components.Select(static c => c.CanonicalForm)) + ") for " + Parameter + " in [" + Lower.CanonicalForm + "," + Upper.CanonicalForm + "]";

    public ImmutableArray<ExpressionNode> Start => [.. Components.Select(c => Ex.SimplifyKeeping(Ex.Substitute(c, Parameter, Lower), []))];
    public ImmutableArray<ExpressionNode> End => [.. Components.Select(c => Ex.SimplifyKeeping(Ex.Substitute(c, Parameter, Upper), []))];

    /// <summary>The same points traced the other way: t is replaced by lower + upper - t, so the start and end swap.</summary>
    public ParametricCurve Reversed()
    {
        var mirrored = Ex.Sub(Ex.Add(Lower, Upper), Ex.Sym(Parameter));
        return new(Parameter, [.. Components.Select(c => Ex.SimplifyKeeping(Ex.Substitute(c, Parameter, mirrored), []))], Lower, Upper, Name);
    }

    public double[]? PointAt(double t)
    {
        var values = new double[Dimension];
        for (var i = 0; i < Dimension; i++)
        {
            if (!DoubleFunction.TryCompile(Components[i], Parameter, out var f, out _)) return null;
            values[i] = f(t);
            if (!double.IsFinite(values[i])) return null;
        }
        return values;
    }

    /// <summary>The first derivative of each component with respect to the parameter, or null when one cannot be formed exactly.</summary>
    public ImmutableArray<ExpressionNode>? Velocity()
    {
        var parts = ImmutableArray.CreateBuilder<ExpressionNode>();
        foreach (var component in Components)
        {
            var d = new CalculusDifferentiator().Differentiate(component, Parameter);
            if (!d.IsExact || d.Expression is null) return null;
            parts.Add(Ex.SimplifyKeeping(d.Expression, []));
        }
        return parts.ToImmutable();
    }
}

/// <summary>
/// A surface S(u, v) in three dimensions over a parameter region. The outer parameter has constant bounds and the inner bounds may depend on it.
/// The orientation is the direction of S_u x S_v.
/// </summary>
public sealed record ParametricSurface
{
    public ParametricSurface(ImmutableArray<ExpressionNode> components, IteratedLevel outer, IteratedLevel inner, string? name = null, int normalSign = 1)
    {
        if (components.Length != 3) throw new ArgumentException("A surface has three components, not " + components.Length + ".", nameof(components));
        _ = new IteratedIntegral(Ex.Int(0), [outer, inner]);
        Components = components;
        Outer = outer;
        Inner = inner;
        NormalSign = normalSign is 1 or -1 ? normalSign : throw new ArgumentOutOfRangeException(nameof(normalSign), "The normal sign is 1 or -1.");
        Name = name;
    }

    public ImmutableArray<ExpressionNode> Components { get; }
    public IteratedLevel Outer { get; }
    public IteratedLevel Inner { get; }
    public string? Name { get; }

    /// <summary>1 when the normal is S_u x S_v and -1 when it is the opposite direction.</summary>
    public int NormalSign { get; }
    public string U => Outer.Variable;
    public string V => Inner.Variable;
    public bool IsRectangular => !Ex.Mentions(Inner.Lower, U) && !Ex.Mentions(Inner.Upper, U);

    public static ParametricSurface Parse(IReadOnlyList<string> components, string u, string uLower, string uUpper, string v, string vLower, string vUpper)
        => new([.. components.Select(SimultaneousSubstitution.Parse)],
            new(u, SimultaneousSubstitution.Parse(uLower), SimultaneousSubstitution.Parse(uUpper)),
            new(v, SimultaneousSubstitution.Parse(vLower), SimultaneousSubstitution.Parse(vUpper)));

    public string CanonicalText => "S(" + U + "," + V + ")=(" + string.Join(",", Components.Select(static c => c.CanonicalForm)) + ") for " + U + " in [" + Outer.Lower.CanonicalForm + "," + Outer.Upper.CanonicalForm
        + "], " + V + " in [" + Inner.Lower.CanonicalForm + "," + Inner.Upper.CanonicalForm + "]" + (NormalSign < 0 ? " reversed" : "");

    /// <summary>The same surface with the normal pointing the other way. The parameters and their bounds are unchanged.</summary>
    public ParametricSurface WithOppositeOrientation() => new(Components, Outer, Inner, Name, -NormalSign);

    public double[]? PointAt(double u, double v)
    {
        var values = new double[3];
        for (var i = 0; i < 3; i++)
        {
            if (!DoubleFunction.TryCompileN(Components[i], [U, V], out var f)) return null;
            values[i] = f([u, v]);
            if (!double.IsFinite(values[i])) return null;
        }
        return values;
    }

    /// <summary>S_u and S_v, and their cross product, in that order, or null when a derivative cannot be formed exactly.</summary>
    public (ExpressionVector Tu, ExpressionVector Tv, ExpressionVector Normal)? Tangents()
    {
        ImmutableArray<ExpressionNode>? Derive(string variable)
        {
            var parts = ImmutableArray.CreateBuilder<ExpressionNode>();
            foreach (var component in Components)
            {
                var d = new CalculusDifferentiator().Differentiate(component, variable);
                if (!d.IsExact || d.Expression is null) return null;
                parts.Add(Ex.SimplifyKeeping(d.Expression, []));
            }
            return parts.ToImmutable();
        }
        var tu = Derive(U);
        var tv = Derive(V);
        if (tu is null || tv is null) return null;
        var (a, b) = (new ExpressionVector(tu.Value), new ExpressionVector(tv.Value));
        var normal = a.Cross(b).Simplify();
        return (a, b, NormalSign < 0 ? normal.Map(static c => Ex.SimplifyKeeping(Ex.Neg(c), [])) : normal);
    }
}

public enum LineSurfaceKind { ScalarLine, VectorLine, Work, ScalarSurface, SurfaceArea, Flux }

/// <summary>An integral over a curve or surface, with the integrand that was actually integrated, the orientation used, and how the value was obtained.</summary>
public sealed record LineSurfaceResult(LineSurfaceKind Kind, CalculusStatus Status, ExpressionNode? Integrand, MultipleIntegralResult? Integral, string Orientation,
    ImmutableArray<string> Notes, string? Diagnostic = null)
{
    public ExpressionNode? ExactValue => Integral?.ExactValue;
    public double? Approximate => Integral?.Approximate;
    public NumericalAgreement CrossCheck => Integral?.CrossCheck ?? NumericalAgreement.NotChecked;
    public bool IsEvaluated => Status == CalculusStatus.Exact && Integral is { Status: CalculusStatus.Exact };
}

/// <summary>A work integral together with the independent value from a potential, when the field has one.</summary>
public sealed record WorkResult(LineSurfaceResult Line, double? PotentialDifference, NumericalAgreement PotentialAgreement, bool PathIndependenceEstablished, string? Diagnostic = null);

/// <summary>Scalar and vector line integrals, work, surface integrals, surface area and flux, all reduced to the multiple-integral service.</summary>
public sealed class LineSurfaceIntegrator(MultivariableOptions? options = null, MultipleIntegralProfile? profile = null)
{
    private readonly MultivariableOptions _options = options ?? MultivariableOptions.Default;
    private readonly MultipleIntegrator _integrator = new(options, profile);

    private static LineSurfaceResult Refused(LineSurfaceKind kind, CalculusStatus status, string orientation, string diagnostic, ImmutableArray<string> notes = default)
        => new(kind, status, null, null, orientation, notes.IsDefault ? [] : notes, diagnostic);

    private LineSurfaceResult Evaluate(LineSurfaceKind kind, ExpressionNode integrand, IteratedIntegral integral, string orientation, ImmutableArray<string> notes)
    {
        var result = _integrator.Integrate(integral, MultipleIntegralMode.Auto, crossCheck: true);
        return new(kind, result.Status, integrand, result, orientation, notes, result.Status == CalculusStatus.Exact ? null : result.Diagnostic);
    }

    // ---- curves ----

    private static ExpressionNode SpeedOf(ImmutableArray<ExpressionNode> velocity) => Ex.SimplifyKeeping(Ex.Fn("sqrt", new ExpressionVector(velocity).LengthSquared()), []);

    private static ImmutableArray<string> CurveNotes(ParametricCurve curve, ImmutableArray<ExpressionNode> velocity)
    {
        var notes = ImmutableArray.CreateBuilder<string>();
        var lower = SimultaneousSubstitution.Number(curve.Lower);
        var upper = SimultaneousSubstitution.Number(curve.Upper);
        if (lower is not null && upper is not null && lower >= upper) notes.Add("The parameter interval is empty or reversed, so the integral is taken from the lower to the upper bound as written.");
        if (lower is not null && upper is not null)
        {
            var compiled = velocity.Select(v => DoubleFunction.TryCompile(v, curve.Parameter, out var f, out _) ? f : null).ToArray();
            if (compiled.All(static f => f is not null))
            {
                var zeros = 0;
                for (var k = 1; k < 40; k++)
                {
                    var t = lower.Value + (upper.Value - lower.Value) * k / 40.0;
                    if (compiled.Sum(f => f!(t) * f(t)) < 1e-18) zeros++;
                }
                if (zeros > 0) notes.Add("The velocity vanishes at sampled parameters, so the parametrization is not regular there.");
            }
        }
        return notes.ToImmutable();
    }

    private static string CurveOrientation(ParametricCurve curve) => "Traced in the direction of increasing " + curve.Parameter + ", from " + curve.Lower.CanonicalForm + " to " + curve.Upper.CanonicalForm + ".";

    private static ExpressionNode OnCurve(ExpressionNode expression, IReadOnlyList<string> names, ParametricCurve curve) => SimultaneousSubstitution.Apply(expression, names, curve.Components);

    /// <summary>The integral of f along the curve with respect to arc length.</summary>
    public LineSurfaceResult ScalarLine(ParametricCurve curve, MultivariableFunction f)
    {
        ArgumentNullException.ThrowIfNull(curve);
        ArgumentNullException.ThrowIfNull(f);
        var orientation = CurveOrientation(curve);
        if (f.Arity != curve.Dimension) return Refused(LineSurfaceKind.ScalarLine, CalculusStatus.Unsupported, orientation, "The function has " + f.Arity + " variables but the curve lives in " + curve.Dimension + " dimensions.");
        var velocity = curve.Velocity();
        if (velocity is null) return Refused(LineSurfaceKind.ScalarLine, CalculusStatus.Unevaluated, orientation, "The curve cannot be differentiated exactly.");
        var integrand = Ex.SimplifyKeeping(Ex.Mul(OnCurve(f.Body, f.Variables, curve), SpeedOf(velocity.Value)), []);
        return Evaluate(LineSurfaceKind.ScalarLine, integrand, IteratedIntegral.Of(integrand, new IteratedLevel(curve.Parameter, curve.Lower, curve.Upper)), orientation, CurveNotes(curve, velocity.Value));
    }

    /// <summary>The length of the curve, which is the scalar line integral of 1.</summary>
    public LineSurfaceResult ArcLength(ParametricCurve curve) => ScalarLine(curve, new(Variables(curve.Dimension), Ex.Int(1)));

    private static ImmutableArray<string> Variables(int dimension) => dimension == 2 ? ["x", "y"] : ["x", "y", "z"];

    /// <summary>The integral of F . dr along the curve in the direction of the parameter.</summary>
    public LineSurfaceResult VectorLine(ParametricCurve curve, VectorField field) => VectorLine(curve, field, LineSurfaceKind.VectorLine);

    private LineSurfaceResult VectorLine(ParametricCurve curve, VectorField field, LineSurfaceKind kind)
    {
        ArgumentNullException.ThrowIfNull(curve);
        ArgumentNullException.ThrowIfNull(field);
        var orientation = CurveOrientation(curve);
        if (field.Dimension != curve.Dimension) return Refused(kind, CalculusStatus.Unsupported, orientation, "The field has " + field.Dimension + " components but the curve lives in " + curve.Dimension + " dimensions.");
        var velocity = curve.Velocity();
        if (velocity is null) return Refused(kind, CalculusStatus.Unevaluated, orientation, "The curve cannot be differentiated exactly.");
        var along = new ExpressionVector([.. field.Components.Select(c => OnCurve(c, field.Variables, curve))]);
        var integrand = along.Dot(new ExpressionVector(velocity.Value));
        return Evaluate(kind, integrand, IteratedIntegral.Of(integrand, new IteratedLevel(curve.Parameter, curve.Lower, curve.Upper)), orientation, CurveNotes(curve, velocity.Value));
    }

    /// <summary>
    /// The work done by a force field along a curve. When the field has a verified potential defined on its whole domain, the change in the
    /// potential between the endpoints is computed independently and compared with the integral.
    /// </summary>
    public WorkResult Work(ParametricCurve curve, VectorField force)
    {
        var line = VectorLine(curve, force, LineSurfaceKind.Work);
        var construction = new VectorFieldOperator(_options).ConstructPotential(force);
        if (!construction.IsVerified || construction.Potential is null)
            return new(line, null, NumericalAgreement.NotChecked, false, "No potential defined on the whole domain was verified, so the value is not cross-checked and path independence is not claimed.");
        var potential = construction.Potential;
        var end = curve.PointAt(SimultaneousSubstitution.Number(curve.Upper) ?? double.NaN);
        var start = curve.PointAt(SimultaneousSubstitution.Number(curve.Lower) ?? double.NaN);
        if (end is null || start is null || !DoubleFunction.TryCompileN(potential.Body, potential.Variables, out var phi))
            return new(line, null, NumericalAgreement.NotChecked, true, "The potential cannot be evaluated at the endpoints.");
        var difference = phi(end) - phi(start);
        if (!double.IsFinite(difference)) return new(line, null, NumericalAgreement.NotChecked, true, "The potential is not finite at an endpoint.");
        if (line.Approximate is not { } value) return new(line, difference, NumericalAgreement.NotChecked, true, line.Diagnostic);
        var agrees = Math.Abs(value - difference) <= 1e-5 * Math.Max(1.0, Math.Abs(difference));
        return new(line, difference, agrees ? NumericalAgreement.Agrees : NumericalAgreement.Disagrees, true, agrees ? null : "The line integral and the change in the potential disagree.");
    }

    // ---- surfaces ----

    private static string SurfaceOrientation(ParametricSurface surface) => "The normal is " + (surface.NormalSign < 0 ? "the opposite of " : "") + "S_" + surface.U + " x S_" + surface.V + ", with the parameters taken in the order (" + surface.U + ", " + surface.V + ").";

    private static ImmutableArray<string> SurfaceNotes(ParametricSurface surface, ExpressionVector normal)
    {
        var notes = ImmutableArray.CreateBuilder<string>();
        var bounds = new[] { surface.Outer.Lower, surface.Outer.Upper }.Select(SimultaneousSubstitution.Number).ToArray();
        var innerBounds = new[] { surface.Inner.Lower, surface.Inner.Upper }.Select(SimultaneousSubstitution.Number).ToArray();
        if (surface.IsRectangular && bounds.All(static b => b is not null) && innerBounds.All(static b => b is not null))
        {
            var compiled = normal.Components.Select(c => DoubleFunction.TryCompileN(c, [surface.U, surface.V], out var f) ? f : null).ToArray();
            if (compiled.All(static f => f is not null))
            {
                var zeros = 0;
                for (var i = 1; i < 12; i++)
                    for (var j = 1; j < 12; j++)
                    {
                        var p = new[] { bounds[0]!.Value + (bounds[1]!.Value - bounds[0]!.Value) * i / 12.0, innerBounds[0]!.Value + (innerBounds[1]!.Value - innerBounds[0]!.Value) * j / 12.0 };
                        if (compiled.Sum(f => f!(p) * f(p)) < 1e-18) zeros++;
                    }
                if (zeros > 0) notes.Add("The normal vanishes at sampled parameters, so the parametrization is not regular there.");
            }
        }
        return notes.ToImmutable();
    }

    private LineSurfaceResult OverSurface(LineSurfaceKind kind, ParametricSurface surface, Func<ExpressionVector, ExpressionNode> build)
    {
        var orientation = SurfaceOrientation(surface);
        var tangents = surface.Tangents();
        if (tangents is null) return Refused(kind, CalculusStatus.Unevaluated, orientation, "The surface cannot be differentiated exactly.");
        var integrand = Ex.SimplifyKeeping(build(tangents.Value.Normal), []);
        return Evaluate(kind, integrand, IteratedIntegral.Of(integrand, surface.Outer, surface.Inner), orientation, SurfaceNotes(surface, tangents.Value.Normal));
    }

    /// <summary>The integral of f over the surface with respect to area.</summary>
    public LineSurfaceResult ScalarSurface(ParametricSurface surface, MultivariableFunction f)
    {
        ArgumentNullException.ThrowIfNull(surface);
        ArgumentNullException.ThrowIfNull(f);
        if (f.Arity != 3) return Refused(LineSurfaceKind.ScalarSurface, CalculusStatus.Unsupported, SurfaceOrientation(surface), "The function must have three variables.");
        return OverSurface(LineSurfaceKind.ScalarSurface, surface, normal =>
            Ex.Mul(SimultaneousSubstitution.Apply(f.Body, f.Variables, surface.Components), Ex.Fn("sqrt", normal.LengthSquared())));
    }

    public LineSurfaceResult SurfaceArea(ParametricSurface surface)
    {
        ArgumentNullException.ThrowIfNull(surface);
        return OverSurface(LineSurfaceKind.SurfaceArea, surface, static normal => Ex.Fn("sqrt", normal.LengthSquared()));
    }

    /// <summary>The flux of F through the surface in the direction of its normal.</summary>
    public LineSurfaceResult Flux(ParametricSurface surface, VectorField field)
    {
        ArgumentNullException.ThrowIfNull(surface);
        ArgumentNullException.ThrowIfNull(field);
        if (field.Dimension != 3) return Refused(LineSurfaceKind.Flux, CalculusStatus.Unsupported, SurfaceOrientation(surface), "Flux through a surface needs a field with three components.");
        return OverSurface(LineSurfaceKind.Flux, surface, normal =>
            new ExpressionVector([.. field.Components.Select(c => SimultaneousSubstitution.Apply(c, field.Variables, surface.Components))]).Dot(normal));
    }
}

// ---- composition ----

public sealed record PathGap(int AfterPiece, double Distance);

public sealed record PathComposition(bool Connected, bool Closed, ImmutableArray<PathGap> Gaps);

public sealed record PiecewiseLineResult(ImmutableArray<LineSurfaceResult> Pieces, PathComposition Composition, CalculusStatus Status, ExpressionNode? ExactValue, double? Approximate, string? Diagnostic = null);

/// <summary>A path made of curve pieces joined end to start. A gap between pieces is reported, and the combined integral is refused when one exists.</summary>
public sealed record PiecewiseCurve
{
    public PiecewiseCurve(ImmutableArray<ParametricCurve> pieces)
    {
        if (pieces.IsDefaultOrEmpty) throw new ArgumentException("A path needs at least one piece.", nameof(pieces));
        if (pieces.Select(static p => p.Dimension).Distinct().Count() != 1) throw new ArgumentException("Every piece must lie in the same dimension.", nameof(pieces));
        Pieces = pieces;
    }

    public ImmutableArray<ParametricCurve> Pieces { get; }

    public PathComposition Compose()
    {
        var gaps = ImmutableArray.CreateBuilder<PathGap>();
        for (var i = 0; i + 1 < Pieces.Length; i++)
        {
            var distance = Distance(Pieces[i].End, Pieces[i + 1].Start);
            if (!(distance <= 1e-9)) gaps.Add(new(i, distance));
        }
        var closing = Distance(Pieces[^1].End, Pieces[0].Start);
        return new(gaps.Count == 0, gaps.Count == 0 && closing <= 1e-9, gaps.ToImmutable());
    }

    private static double Distance(ImmutableArray<ExpressionNode> a, ImmutableArray<ExpressionNode> b)
    {
        var sum = 0.0;
        for (var i = 0; i < a.Length; i++)
        {
            var difference = Ex.SimplifyKeeping(Ex.Sub(a[i], b[i]), []);
            if (Ex.IsZero(difference)) continue;
            var value = SimultaneousSubstitution.Number(difference);
            if (value is null) return double.PositiveInfinity;
            sum += value.Value * value.Value;
        }
        return Math.Sqrt(sum);
    }

    public PiecewiseLineResult VectorLine(VectorField field, LineSurfaceIntegrator integrator) => Combine(integrator, piece => integrator.VectorLine(piece, field));

    public PiecewiseLineResult ScalarLine(MultivariableFunction f, LineSurfaceIntegrator integrator) => Combine(integrator, piece => integrator.ScalarLine(piece, f));

    private PiecewiseLineResult Combine(LineSurfaceIntegrator integrator, Func<ParametricCurve, LineSurfaceResult> evaluate)
    {
        var composition = Compose();
        var results = Pieces.Select(evaluate).ToImmutableArray();
        if (!composition.Connected)
            return new(results, composition, CalculusStatus.Unevaluated, null, null,
                "The path has a gap after piece " + (composition.Gaps[0].AfterPiece + 1) + " of " + composition.Gaps[0].Distance.ToString("G6", CultureInfo.InvariantCulture) + ", so it is not a single path and no combined value is given.");
        var failed = results.FirstOrDefault(static r => !r.IsEvaluated);
        if (failed is not null) return new(results, composition, failed.Status, null, null, failed.Diagnostic);
        var exact = results.All(static r => r.ExactValue is not null) ? Ex.SimplifyKeeping(results.Select(static r => r.ExactValue!).Aggregate(Ex.Add), []) : null;
        return new(results, composition, CalculusStatus.Exact, exact, results.Sum(static r => r.Approximate ?? 0.0));
    }
}

public sealed record SurfaceComposition(int FreeEdges, bool Closed, int PieceCount);

public sealed record PiecewiseSurfaceResult(ImmutableArray<LineSurfaceResult> Pieces, SurfaceComposition Composition, CalculusStatus Status, ExpressionNode? ExactValue, double? Approximate, string? Diagnostic = null);

/// <summary>Surface pieces whose boundary edges are matched by sampling, so a closed surface is recognised and a free edge is reported.</summary>
public sealed record PiecewiseSurface
{
    public PiecewiseSurface(ImmutableArray<ParametricSurface> pieces)
    {
        if (pieces.IsDefaultOrEmpty) throw new ArgumentException("A surface needs at least one piece.", nameof(pieces));
        if (pieces.Any(static p => !p.IsRectangular)) throw new ArgumentException("Edge matching needs rectangular parameter regions.", nameof(pieces));
        Pieces = pieces;
    }

    public ImmutableArray<ParametricSurface> Pieces { get; }

    public SurfaceComposition Compose()
    {
        var edges = new List<(int Piece, double[][] Samples)>();
        for (var k = 0; k < Pieces.Length; k++)
        {
            var s = Pieces[k];
            var (u0, u1, v0, v1) = (SimultaneousSubstitution.Number(s.Outer.Lower), SimultaneousSubstitution.Number(s.Outer.Upper), SimultaneousSubstitution.Number(s.Inner.Lower), SimultaneousSubstitution.Number(s.Inner.Upper));
            if (u0 is null || u1 is null || v0 is null || v1 is null) return new(-1, false, Pieces.Length);
            double[][] Edge(Func<double, (double U, double V)> at) => [.. Enumerable.Range(0, 7).Select(i => s.PointAt(at(i / 6.0).U, at(i / 6.0).V) ?? [double.NaN, double.NaN, double.NaN])];
            edges.Add((k, Edge(t => (u0.Value + (u1.Value - u0.Value) * t, v0.Value))));
            edges.Add((k, Edge(t => (u0.Value + (u1.Value - u0.Value) * t, v1.Value))));
            edges.Add((k, Edge(t => (u0.Value, v0.Value + (v1.Value - v0.Value) * t))));
            edges.Add((k, Edge(t => (u1.Value, v0.Value + (v1.Value - v0.Value) * t))));
        }
        var free = 0;
        for (var i = 0; i < edges.Count; i++)
        {
            if (Degenerate(edges[i].Samples)) continue;
            var partners = edges.Where((e, j) => j != i && Same(edges[i].Samples, e.Samples)).Count();
            if (partners == 0) free++;
        }
        return new(free, free == 0, Pieces.Length);
    }

    private static bool Degenerate(double[][] samples) => samples.All(p => Near(p, samples[0]));

    private static bool Same(double[][] a, double[][] b)
        => a.Zip(b, Near).All(static x => x) || a.Zip(b.Reverse(), Near).All(static x => x);

    private static bool Near(double[] p, double[] q) => p.Zip(q, (x, y) => Math.Abs(x - y)).All(static d => d <= 1e-8);

    public PiecewiseSurfaceResult Flux(VectorField field, LineSurfaceIntegrator integrator) => Combine(piece => integrator.Flux(piece, field));

    public PiecewiseSurfaceResult ScalarSurface(MultivariableFunction f, LineSurfaceIntegrator integrator) => Combine(piece => integrator.ScalarSurface(piece, f));

    public PiecewiseSurfaceResult Area(LineSurfaceIntegrator integrator) => Combine(integrator.SurfaceArea);

    private PiecewiseSurfaceResult Combine(Func<ParametricSurface, LineSurfaceResult> evaluate)
    {
        var composition = Compose();
        var results = Pieces.Select(evaluate).ToImmutableArray();
        var failed = results.FirstOrDefault(static r => !r.IsEvaluated);
        if (failed is not null) return new(results, composition, failed.Status, null, null, failed.Diagnostic);
        var exact = results.All(static r => r.ExactValue is not null) ? Ex.SimplifyKeeping(results.Select(static r => r.ExactValue!).Aggregate(Ex.Add), []) : null;
        return new(results, composition, CalculusStatus.Exact, exact, results.Sum(static r => r.Approximate ?? 0.0),
            composition.Closed ? null : "The pieces leave " + composition.FreeEdges + " unmatched edges, so the combined surface has a boundary.");
    }
}

/// <summary>Hands curves and surfaces to the 3D scene as real parametric objects, so an integral's geometry is drawn with the rest of the scene.</summary>
public static class IntegralGeometryBridge
{
    private static string Text(ExpressionNode node, ImmutableArray<string> names, string[] targets)
        => ExpressionSourceSerializer.Serialize(Rename(node, names, targets));

    private static ExpressionNode Rename(ExpressionNode node, ImmutableArray<string> names, string[] targets)
    {
        var current = node;
        for (var i = 0; i < names.Length; i++) current = Ex.Substitute(current, names[i], Ex.Sym("zz_ren" + i));
        for (var i = 0; i < names.Length; i++) current = Ex.Substitute(current, "zz_ren" + i, Ex.Sym(targets[i]));
        return current;
    }

    /// <summary>A curve becomes a parametric curve object. A planar curve is lifted into the z = 0 plane. The bounds must be numeric.</summary>
    public static GradientSceneBridge.SceneHandoff<Graph3DParametricCurve> Curve(ParametricCurve curve, long revision = 0, string? id = null)
    {
        ArgumentNullException.ThrowIfNull(curve);
        var lower = SimultaneousSubstitution.Number(curve.Lower);
        var upper = SimultaneousSubstitution.Number(curve.Upper);
        if (lower is null || upper is null || lower > upper)
            return new(false, null, curve.CanonicalText, revision, "The parameter bounds must be numbers with the lower bound not above the upper bound to be drawn.");
        var parts = curve.Components.Select(c => ExpressionSourceSerializer.Serialize(c)).ToList();
        if (curve.Dimension == 2) parts.Add("0");
        var scene = new Graph3DParametricCurve(id ?? "curve:" + curve.CanonicalText, parts[0], parts[1], parts[2], curve.Parameter, Graph3DDomainInterval.FromDoubles(lower.Value, upper.Value),
            Dependencies: new HashSet<string> { curve.CanonicalText }, Revision: revision);
        return new(true, scene.Validate(), curve.CanonicalText, revision);
    }

    /// <summary>A surface over a rectangular numeric parameter region becomes a parametric surface object.</summary>
    public static GradientSceneBridge.SceneHandoff<Graph3DParametricSurface> Surface(ParametricSurface surface, long revision = 0, string? id = null)
    {
        ArgumentNullException.ThrowIfNull(surface);
        if (!surface.IsRectangular)
            return new(false, null, surface.CanonicalText, revision, "Only a rectangular parameter region can be drawn as a parametric surface.");
        var bounds = new[] { surface.Outer.Lower, surface.Outer.Upper, surface.Inner.Lower, surface.Inner.Upper }.Select(SimultaneousSubstitution.Number).ToArray();
        if (bounds.Any(static b => b is null) || bounds[0] > bounds[1] || bounds[2] > bounds[3])
            return new(false, null, surface.CanonicalText, revision, "The parameter bounds must be ordered numbers to be drawn.");
        var scene = new Graph3DParametricSurface(id ?? "surface:" + surface.CanonicalText,
            ExpressionSourceSerializer.Serialize(surface.Components[0]), ExpressionSourceSerializer.Serialize(surface.Components[1]), ExpressionSourceSerializer.Serialize(surface.Components[2]),
            surface.U, surface.V, new(Graph3DDomainInterval.FromDoubles(bounds[0]!.Value, bounds[1]!.Value), Graph3DDomainInterval.FromDoubles(bounds[2]!.Value, bounds[3]!.Value)),
            Dependencies: new HashSet<string> { surface.CanonicalText }, Revision: revision);
        return new(true, scene.Validate(), surface.CanonicalText, revision);
    }
}
