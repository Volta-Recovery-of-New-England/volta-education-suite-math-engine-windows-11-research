using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.MinimalSurfaces;

/// <summary>
/// Calculator calls for minimal and constant-mean-curvature surfaces. Weierstrass data are read as exact rational functions over Q(i) and every
/// minimality and regularity test on them is exact; periods at Gaussian rational poles are exact multiples of π. Point values, quadratures, level-set
/// areas, profile curves and meshes are floating-point results and are labelled as such. Anything the engine does not compute is refused with its
/// code instead of being approximated by something else.
/// </summary>
internal static partial class MinimalSurfaceOperations
{
    internal const string GateName = "weierstrass-minimality";
    internal const string PhiSquareName = "weierstrass-phi-check";
    internal const string PointName = "weierstrass-point";
    internal const string PeriodName = "weierstrass-period";
    internal const string AssociateName = "associate-family";
    internal const string TotalCurvatureName = "total-curvature";
    internal const string JorgeMeeksName = "jorge-meeks-formula";
    internal const string ClassicalName = "classical-minimal-surface";
    internal const string TpmsName = "tpms-nodal";
    internal const string PlateauName = "plateau-problem";
    internal const string CatenoidCirclesName = "catenoid-between-circles";
    internal const string BernsteinName = "bernstein-check";
    internal const string DelaunayName = "delaunay-surface";
    internal const string IndexName = "minimal-surface-index";
    internal const string FirstVariationName = "area-first-variation";
    internal const string MeshName = "minimal-surface-mesh";

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (GateName, "Decides exactly whether Weierstrass data g and dh = f dz give a regular minimal surface away from the stated ends: wminimal(g, f) or wminimal(g, f, vector(ends))", (e, _) => Guard(e, GateName, "wminimal", 2, 3, Gate)),
        (PhiSquareName, "Decides exactly whether φ₁² + φ₂² + φ₃² ≡ 0 for three rational functions of z (the conformality condition): phisquare(phi1, phi2, phi3)", (e, _) => Guard(e, PhiSquareName, "phisquare", 3, 3, PhiSquare)),
        (PointName, "The point X(z) = Re ∫Φ of a minimal surface from Weierstrass data, with its conjugate, normal and area density: wpoint(g, f, z) or wpoint(g, f, z, z0)", (e, _) => Guard(e, PointName, "wpoint", 3, 4, Point)),
        (PeriodName, "The residues of Φ at a pole and the period Re(2πi Res Φ) around it, exactly at a Gaussian rational pole: wperiod(g, f, p) or wperiod(g, f, infinity)", (e, _) => Guard(e, PeriodName, "wperiod", 3, 3, Period)),
        (AssociateName, "The associate surfaces X_θ = Re(e^{iθ}∫Φ) at a point for a list of angles, with the isometry and periods checked: associate(g, f, z, vector(θ1, …)) or associate(g, f, z, vector(θ1, …), z0)", (e, _) => Guard(e, AssociateName, "associate", 4, 5, Associate)),
        (TotalCurvatureName, "The total curvature −4π·deg g of a minimal surface with rational Gauss map, checked by a quadrature of K dA: totalcurv(g)", (e, _) => Guard(e, TotalCurvatureName, "totalcurv", 1, 2, TotalCurvature)),
        (JorgeMeeksName, "The Jorge–Meeks total curvature 2π(χ − Σ end multiplicities) for genus k with r ends, compared with the embedded value −4π(k + r − 1): jorgemeeks(k, r), jorgemeeks(k, r, vector(multiplicities)) or jorgemeeks(costa)", (e, _) => Guard(e, JorgeMeeksName, "jorgemeeks", 1, 3, JorgeMeeks)),
        (ClassicalName, "A classical minimal surface (catenoid, helicoid, enneper, scherk) with its Weierstrass data checked and its closed form compared with ∫Φ: minsurf(catenoid) or minsurf(catenoid, z)", (e, _) => Guard(e, ClassicalName, "minsurf", 1, 2, Classical)),
        (TpmsName, "The area per cell and volume fraction of a nodal approximation of the Schwarz P, Schwarz D or gyroid surface by marching tetrahedra with Richardson extrapolation: tpms(P) or tpms(G, t, N)", (e, _) => Guard(e, TpmsName, "tpms", 1, 3, Tpms)),
        (PlateauName, "Whether a closed polyline is a Jordan curve, so that Plateau's problem has a disc solution by the Douglas–Radó theorem: plateau(vector(vector(x, y, z), …))", (e, _) => Guard(e, PlateauName, "plateau", 1, 1, Plateau)),
        (CatenoidCirclesName, "The catenoids spanning two coaxial circles of radius R at heights ±h, with their areas compared with two discs: catcircles(R, h)", (e, _) => Guard(e, CatenoidCirclesName, "catcircles", 2, 2, CatenoidCircles)),
        (BernsteinName, "The minimal surface equation residual of a graph z = u(x, y) and what Bernstein's theorem says about it: bernstein(u) or bernstein(u, R2) or bernstein(u, x > 0)", (e, _) => Guard(e, BernsteinName, "bernstein", 1, 2, Bernstein)),
        (DelaunayName, "The Delaunay surface of revolution with mean curvature H and first integral c (sphere, unduloid, cylinder, nodoid, catenoid), with the unduloid period by three routes: delaunay(H, c)", (e, _) => Guard(e, DelaunayName, "delaunay", 2, 2, Delaunay)),
        (IndexName, "The Morse index of a complete minimal surface as cited from the literature, or a bound: minindex(catenoid), minindex(noid, n), minindex(hoffmanmeeks, k), minindex(genus0, d)", (e, _) => Guard(e, IndexName, "minindex", 1, 3, Index)),
        (FirstVariationName, "The first variation of area of a parametrized surface X(t, s), |t| ≤ 1, 0 ≤ s ≤ 2π, under a fixed normal test variation, compared with −∫2Hφ dA: firstvar(vector(x, y, z), t, s)", (e, _) => Guard(e, FirstVariationName, "firstvar", 3, 4, FirstVariation)),
        (MeshName, "A static mesh of a minimal surface with its area, normals and Euler characteristic checked: minmesh(catenoid, r1, r2, n), minmesh(g, f, r1, r2, n), minmesh(tpms, P) or minmesh(tpms, P, n), or minmesh(delaunay, H, c, n)", (e, _) => Guard(e, MeshName, "minmesh", 2, 5, Mesh)),
    ];

    internal static readonly ImmutableHashSet<string> Calls = ["wminimal", "phisquare", "wpoint", "wperiod", "associate", "totalcurv", "jorgemeeks", "minsurf", "tpms", "plateau", "catcircles", "bernstein", "delaunay", "minindex", "firstvar", "minmesh"];

    private static SymbolicResult Guard(ExpressionNode expression, string operation, string call, int minimum, int maximum, Func<FunctionExpression, SymbolicResult> handler)
    {
        if (expression is not FunctionExpression f || f.Name != call || f.Arguments.Length < minimum || f.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {call} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} to {maximum}")} arguments.", operation);
        try { return handler(f); }
        catch (MinimalSurfaceRefusal stop) { return SymbolicResult.Failed($"{stop.Code}: {stop.Message}", operation); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    private static SymbolicResult Report(string operation, ExpressionNode answer, ApproximationStatus status, IEnumerable<string?> notes)
        => ApproximationOperations.Report(operation, answer, status, notes.OfType<string>().Where(n => !string.IsNullOrWhiteSpace(n)).Distinct(StringComparer.Ordinal));

    internal static string G(double value) => value.ToString("G10", CultureInfo.InvariantCulture);

    private static string G(Complex value)
        => value.Imaginary == 0 ? G(value.Real) : value.Real == 0 ? $"{G(value.Imaginary)}i" : $"{G(value.Real)} {(value.Imaginary < 0 ? "−" : "+")} {G(Math.Abs(value.Imaginary))}i";

    private static string Triple(IReadOnlyList<double> v) => $"({string.Join(", ", v.Select(G))})";

    internal static ExpressionNode Num(double value)
    {
        if (!double.IsFinite(value)) return value switch { double.PositiveInfinity => Ex.Sym("infinity"), _ => Ex.Sym("undefined") };
        if (value == 0) return Ex.Int(0);
        if (value == Math.Floor(value) && Math.Abs(value) < 1e15) return Ex.Int((long)value);
        return Ex.Literal(value);
    }

    private static ExpressionNode ComplexNode(Complex value)
    {
        if (value.Imaginary == 0) return Num(value.Real);
        var im = Ex.Mul(Num(value.Imaginary), Ex.Sym("i"));
        return value.Real == 0 ? im : Ex.Add(Num(value.Real), im);
    }

    internal static ExpressionNode Vector(params ExpressionNode[] items) => Ex.Fn("vector", items);

    private static ExpressionNode Vector(IEnumerable<double> items) => Vector([.. items.Select(Num)]);

    private static ExpressionNode PiMultiple(Rational r) => r.Numerator.IsZero ? Ex.Int(0) : r == Rational.One ? Ex.Pi : Ex.Mul(Ex.Rat(r), Ex.Pi);

    private static double Real(ExpressionNode node, string what)
    {
        if (NumericalOperationsBridge.TryConstant(node, out var value)) return value;
        if (QExpression.TryComplex(node, out var z) && z.Imaginary == 0) return z.Real;
        throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, $"The {what} must be a finite real number.");
    }

    private static int Integer(ExpressionNode node, string what, int minimum, int maximum)
    {
        if (!Ex.TryRational(node, out var r) || !r.Denominator.IsOne || r.Numerator < minimum || r.Numerator > maximum)
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, $"The {what} must be a whole number from {minimum} to {maximum}.");
        return (int)r.Numerator;
    }

    private static Complex ComplexPoint(ExpressionNode node, string what)
        => QExpression.TryComplex(node, out var z) ? z : throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, $"The {what} must be a complex number such as 1/2 + i or exp(0.7 + 0.9 i).");

    private static string? Name(ExpressionNode node) => node switch
    {
        SymbolExpression s => s.Name.ToLowerInvariant(),
        NamedConstantExpression c => c.Name.ToLowerInvariant(),
        LiteralExpression { LiteralKind: LiteralKind.Text } t => t.Value.ToLowerInvariant(),
        _ => null,
    };

    private static bool IsSymbolic(ExpressionNode node) => node.TraversePreOrder().Any(n => n is SymbolExpression s && !QExpression.IsImaginaryUnit(s) && s.Name is not ("pi" or "π" or "e"));
}
