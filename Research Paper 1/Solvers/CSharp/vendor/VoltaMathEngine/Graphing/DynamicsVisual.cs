using VoltaMathEngine.DifferentialEquations;
using VoltaMathEngine.DifferentialEquations.Dynamics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Graphing;

/// <summary>
/// Invariant objects of a polynomial system, drawn on the 2D and 3D graphs. <c>stablemanifold(vector(f1, f2), vector(a, b), L)</c> and
/// <c>unstablemanifold(...)</c> draw the stable or unstable manifold of the equilibrium (a, b): a one-dimensional manifold as its two branches grown to
/// arclength L (5 when L is left out), and on the 3D page a two-dimensional one as a wireframe of its local Taylor surface.
/// <c>periodicorbit(vector(f1, f2), vector(x0, y0), T)</c> looks for a periodic orbit by shooting from (x0, y0) with the period guess T and draws one
/// period of it. The state variables are x and y, and z on the 3D page. Every picture is numerical; the note says what was checked.
/// </summary>
public static class DynamicsVisual
{
    public const string Shape = "Write it as stablemanifold(vector(f1, f2), vector(a, b)), unstablemanifold(vector(f1, f2), vector(a, b), L) or periodicorbit(vector(f1, f2), vector(x0, y0), T), with x and y as the state variables (and z on the 3D page), for example unstablemanifold(vector(y, x - x^3), vector(0, 0)).";

    internal const int SurfaceOrder = 5;
    internal const double SurfaceTolerance = 1e-3;
    internal static readonly double[] SurfaceRadii = [2, 1, 0.5, 0.25, 0.125, 0.0625];
    private const int SurfaceRings = 6;
    private const int SurfaceRays = 16;
    private const int SurfaceSteps = 48;
    private const int OrbitSamples = 600;
    private static readonly string[] Names = ["x", "y", "z"];

    public static bool IsDynamics(string? text)
    {
        var start = text?.TrimStart();
        return start is not null && (start.StartsWith("stablemanifold(", StringComparison.OrdinalIgnoreCase)
            || start.StartsWith("unstablemanifold(", StringComparison.OrdinalIgnoreCase) || start.StartsWith("periodicorbit(", StringComparison.OrdinalIgnoreCase));
    }

    /// <summary>The object as curves in the plane, one stroke with a break between branches.</summary>
    public static OdeCurveResult TryBuild2D(string text)
    {
        var built = Build(text, 2);
        if (built.Error is not null) return new(null, built.Error, null);
        var samples = new List<GraphPathSample>();
        foreach (var segment in built.Segments)
        {
            var first = true;
            foreach (var p in segment)
            {
                samples.Add(new(samples.Count, new GraphCoordinate(p[0], p[1]), IsSegmentBreak: first));
                first = false;
            }
        }
        return samples.Count < 2 ? new(null, "Nothing could be drawn. " + built.Note, null) : new(samples, null, built.Note);
    }

    /// <summary>The object as a polyline in space, one segment per branch, ring or ray.</summary>
    public static OdeTrajectoryResult TryBuild3D(string text)
    {
        var built = Build(text, 3);
        if (built.Error is not null) return new(null, built.Error, null);
        var segments = built.Segments.Where(static s => s.Count >= 2)
            .Select(static s => (IReadOnlyList<Graph3DMeshVertex>)[.. s.Select(static (p, i) => new Graph3DMeshVertex(new Graph3DPoint(p[0], p[1], p[2]), Parameter: i, SourceId: "dynamics"))])
            .ToList();
        if (segments.Count == 0) return new(null, "Nothing could be drawn. " + built.Note, null);
        return new(new Graph3DPolyline([.. segments.SelectMany(static s => s)], [], 0, segments), null, built.Note);
    }

    internal sealed record Built(IReadOnlyList<IReadOnlyList<double[]>> Segments, string? Error, string? Note);

    private static Built Fail(string error) => new([], error, null);

    internal static Built Build(string text, int dimension)
    {
        var parsed = new Parsing.MathExpressionParser().Parse(text);
        if (!parsed.IsSuccess || parsed.Expression is not FunctionExpression call || call.Arguments.Length is < 2 or > 3) return Fail(Shape);
        var name = call.Name.ToLowerInvariant();
        if (name is not ("stablemanifold" or "unstablemanifold" or "periodicorbit")) return Fail(Shape);
        if (call.Arguments[0] is not FunctionExpression { Name: "vector" } rates || rates.Arguments.Length != dimension)
            return Fail($"This page needs a field with {dimension} components, one for each of {string.Join(", ", Names.Take(dimension))}. " + Shape);
        if (call.Arguments[1] is not FunctionExpression { Name: "vector" } at || at.Arguments.Length != dimension)
            return Fail($"The point needs {dimension} coordinates. " + Shape);
        var variables = Names.Take(dimension).ToArray();
        string[] components;
        try { components = [.. rates.Arguments.Select(ExpressionSourceSerializer.Serialize)]; }
        catch (NotSupportedException) { return Fail(Shape); }
        if (!PolynomialVectorField.TryParse(variables, components, out var field, out var reason))
            return Fail($"These pictures need a polynomial field in {string.Join(", ", variables)}: {reason}");
        if (field!.Parameters.Length > 0) return Fail($"Give the parameter {field.Parameters[0]} a value first; the field may use only {string.Join(", ", variables)}.");
        double? extra = null;
        if (call.Arguments.Length == 3)
        {
            if (!OdeOperations.TryNumber(call.Arguments[2], out var value) || !(value > 0)) return Fail("The last argument must be a positive number. " + Shape);
            extra = value;
        }
        try
        {
            if (name == "periodicorbit")
            {
                if (extra is not { } period) return Fail("A periodic orbit needs a period guess: periodicorbit(vector(f1, f2), vector(x0, y0), T).");
                var guess = new double[dimension];
                for (var i = 0; i < dimension; i++)
                    if (!OdeOperations.TryNumber(at.Arguments[i], out guess[i])) return Fail("The starting point must be real numbers.");
                return Orbit(field, rates.Arguments, guess, period);
            }
            var point = new Rational[dimension];
            for (var i = 0; i < dimension; i++)
                if (!Calculus.Ex.TryRational(at.Arguments[i], out point[i])) return Fail("The equilibrium must be given exactly, as whole numbers or fractions.");
            var kind = name == "stablemanifold" ? ManifoldKind.Stable : ManifoldKind.Unstable;
            return Manifold(field, point, kind, extra ?? 5);
        }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or ArithmeticException)
        {
            return Fail("The computation stopped: " + ex.Message);
        }
    }

    private static Built Manifold(PolynomialVectorField field, Rational[] point, ManifoldKind kind, double arclength)
    {
        var label = kind == ManifoldKind.Stable ? "stable" : "unstable";
        var where = "(" + string.Join(", ", point.Select(static p => p.ToString())) + ")";
        var curve = InvariantManifolds.OneDimensional(field, point, kind, arclength);
        if (curve.Disposition == DynamicsDisposition.ResourceLimited && field.Dimension == 3) return Surface(field, point, kind, where);
        if (curve.Disposition is not (DynamicsDisposition.Proven or DynamicsDisposition.Unverified) || curve.Branches.IsDefaultOrEmpty)
            return Fail($"No {label} manifold drawn at {where}: {curve.Detail}.");
        return new([.. curve.Branches.Select(static b => (IReadOnlyList<double[]>)[.. b.Points])], null, ManifoldNote(curve, where));
    }

    /// <summary>What a drawn one-dimensional manifold rests on: how each branch ended and whether its reverse-integration check passed.</summary>
    internal static string ManifoldNote(InvariantManifold curve, string where)
    {
        var label = curve.Kind == ManifoldKind.Stable ? "stable" : "unstable";
        var branches = string.Join("; ", curve.Branches.Select(static b => $"branch {(b.Sign > 0 ? "+" : "−")}: {Termination(b.Termination)}, arclength {b.Arclength:0.###}, {(b.Verified ? "checked" : "check failed")}"));
        var verdict = curve.Disposition == DynamicsDisposition.Proven ? "Both branches passed the reverse-integration check." : "A branch failed the reverse-integration check, so the picture is not verified.";
        return $"One-dimensional {label} manifold of {where}, eigenvalue {curve.Eigenvalue:G6}. Numerical: grown from the eigenvector line by adaptive Dormand-Prince 5(4). {branches}. {verdict}";
    }

    private static Built Surface(PolynomialVectorField field, Rational[] point, ManifoldKind kind, string where)
    {
        var label = kind == ManifoldKind.Stable ? "stable" : "unstable";
        var surface = LocalInvariantSurfaces.Compute(field, point, kind, SurfaceOrder);
        if (surface.Disposition != DynamicsDisposition.Proven || surface.Graph.IsDefault || surface.Transform is null)
            return Fail($"No {label} surface drawn at {where}: {surface.Detail}.");
        if (ChooseRadius(field, surface) is not { } choice)
            return Fail($"The {label} surface of {where} was computed through order {surface.Order}, but the field is not tangent to it within {SurfaceTolerance:G2} even at tangent radius {SurfaceRadii[^1]}, so it is not drawn.");
        var (radius, residual) = choice;
        var segments = new List<IReadOnlyList<double[]>>();
        for (var k = 1; k <= SurfaceRings; k++)
        {
            var r = radius * k / SurfaceRings;
            segments.Add([.. Enumerable.Range(0, SurfaceSteps + 1).Select(j => surface.Point(r * Math.Cos(2 * Math.PI * j / SurfaceSteps), r * Math.Sin(2 * Math.PI * j / SurfaceSteps)))]);
        }
        for (var k = 0; k < SurfaceRays; k++)
        {
            var angle = 2 * Math.PI * k / SurfaceRays;
            segments.Add([.. Enumerable.Range(0, SurfaceSteps / 2 + 1).Select(j => surface.Point(radius * j / (SurfaceSteps / 2) * Math.Cos(angle), radius * j / (SurfaceSteps / 2) * Math.Sin(angle)))]);
        }
        return new(segments, null,
            $"Two-dimensional local {label} manifold of {where}, as its Taylor surface through order {surface.Order} ({surface.Status.ToString().ToLowerInvariant()}). "
            + $"Drawn out to tangent radius {radius:G3}, where the field is tangent to the surface within a relative residual of {residual:G2}; the Taylor surface is not shown farther out, and its remainder is not bounded.");
    }

    /// <summary>
    /// The largest tangent radius from <see cref="SurfaceRadii"/> at which the field is tangent to the Taylor surface within <see cref="SurfaceTolerance"/>,
    /// measured as the part of F normal to the tangent plane relative to |F| on a ring of that radius, with the worst residual found; null when none is.
    /// </summary>
    internal static (double Radius, double Residual)? ChooseRadius(PolynomialVectorField field, LocalInvariantSurface surface)
    {
        var rhs = field.CompileDouble();
        foreach (var radius in SurfaceRadii)
        {
            var worst = 0.0;
            for (var j = 0; j < SurfaceSteps && worst <= SurfaceTolerance; j++)
            {
                var (s1, s2) = (radius * Math.Cos(2 * Math.PI * j / SurfaceSteps), radius * Math.Sin(2 * Math.PI * j / SurfaceSteps));
                worst = Math.Max(worst, NormalResidual(rhs(surface.Point(s1, s2)), surface.Tangents(s1, s2)));
            }
            if (worst <= SurfaceTolerance) return (radius, worst);
        }
        return null;
    }

    /// <summary>|F − its projection onto span(t1, t2)| / |F|; infinite when a value is not finite.</summary>
    internal static double NormalResidual(double[] f, (double[] First, double[] Second) tangents)
    {
        var (a, b) = tangents;
        double Dot(double[] u, double[] v) => u.Zip(v, static (p, q) => p * q).Sum();
        var (aa, ab, bb, fa, fb) = (Dot(a, a), Dot(a, b), Dot(b, b), Dot(f, a), Dot(f, b));
        var det = aa * bb - ab * ab;
        var norm = Math.Sqrt(Dot(f, f));
        if (!(det > 0) || !double.IsFinite(norm)) return double.PositiveInfinity;
        if (norm == 0) return 0;
        var (ca, cb) = ((fa * bb - fb * ab) / det, (fb * aa - fa * ab) / det);
        var normal = f.Select((v, i) => v - ca * a[i] - cb * b[i]).ToArray();
        return Math.Sqrt(Dot(normal, normal)) / norm;
    }

    private static Built Orbit(PolynomialVectorField field, IReadOnlyList<ExpressionNode> rates, double[] guess, double period)
    {
        var found = FloquetAnalysis.FindPeriodicOrbit(field, guess, period);
        if (found.Disposition != DynamicsDisposition.Proven || found.Point.IsDefaultOrEmpty)
            return Fail($"No periodic orbit drawn: {found.Detail}.");
        var solved = OdeTrajectory.BuildFrom([.. rates], [.. found.Point], found.Period, OrbitSamples);
        if (solved.Curve is not { } curve || curve.Vertices.Count < 2) return Fail("The orbit was found but could not be followed for one period. " + solved.Error);
        var points = curve.Vertices.Select(v => field.Dimension == 2 ? new[] { v.Position.X, v.Position.Y } : [v.Position.X, v.Position.Y, v.Position.Z]).ToList();
        var floquet = found.Floquet is { } f
            ? $" Floquet multipliers {string.Join(", ", f.Multipliers.Select(static m => Math.Abs(m.Imaginary) < 1e-9 ? m.Real.ToString("G4") : $"{m.Real:G4} {(m.Imaginary < 0 ? "−" : "+")} {Math.Abs(m.Imaginary):G4}i"))}; {Stability(f.Stability)}."
            : "";
        var earlier = found.EarlierReturn ? $" The orbit came back near its start at time {found.EarlierReturnTime:G4}, so this period may be a multiple of the least period." : "";
        return new([points], null, $"Periodic orbit of period {found.Period:G6} through ({string.Join(", ", found.Point.Select(static p => p.ToString("G6")))}). Numerical: found by single shooting with Newton steps.{floquet}{earlier}");
    }

    private static string Termination(ManifoldTermination termination) => termination switch
    {
        ManifoldTermination.ArclengthReached => "full length",
        ManifoldTermination.LeftDomain => "left the domain",
        ManifoldTermination.ReturnedToEquilibrium => "returned to the equilibrium",
        ManifoldTermination.ApproachedOtherEquilibrium => "approached another equilibrium",
        _ => "integration failed",
    };

    private static string Stability(OrbitStability stability) => stability switch
    {
        OrbitStability.Stable => "the orbit is stable",
        OrbitStability.Unstable => "the orbit is unstable",
        OrbitStability.NonHyperbolic => "a multiplier other than the trivial one is on the unit circle, so stability is not decided",
        _ => "stability is undecided",
    };
}
