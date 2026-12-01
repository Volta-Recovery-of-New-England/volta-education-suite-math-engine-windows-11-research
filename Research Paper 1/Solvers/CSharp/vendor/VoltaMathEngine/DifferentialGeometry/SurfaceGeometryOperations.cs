using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.MinimalSurfaces;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.DifferentialGeometry;

/// <summary>
/// Calculator calls for the differential geometry of a parametrized surface r(u, v): the first and second fundamental forms, the Gaussian and mean
/// curvature, the principal curvatures and directions, and a curvature overlay sampled on a parameter grid. Every derivative is exact (a component
/// with no exact derivative is refused, never differentiated numerically), and sin² + cos² = 1 is applied so that the forms of spheres, tori and
/// cylinders come out in closed form. The unit normal is N = r_u × r_v / |r_u × r_v|, so swapping the parameters flips N and the sign of H.
/// </summary>
internal static partial class SurfaceGeometryOperations
{
    internal const string FormsName = "surface-fundamental-forms";
    internal const string CurvatureName = "surface-gauss-mean";
    internal const string PrincipalName = "surface-principal-curvatures";
    internal const string OverlayName = "surface-curvature-overlay";

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (FormsName, "The first and second fundamental forms (E, F, G, L, M, N) of a surface r(u, v), exactly, or at a point: fundforms(vector(x, y, z), u, v) or fundforms(vector(x, y, z), u, v, u0, v0)", (e, _) => Guard(e, FormsName, "fundforms", 3, 5, Forms)),
        (CurvatureName, "The Gaussian curvature K and mean curvature H of a surface r(u, v), exactly, or at a point: gaussmean(vector(x, y, z), u, v) or gaussmean(vector(x, y, z), u, v, u0, v0)", (e, _) => Guard(e, CurvatureName, "gaussmean", 3, 5, GaussMean)),
        (PrincipalName, "The principal curvatures κ1 ≤ κ2 of a surface at a point, with their directions in the (u, v) basis; at an umbilic only the curvature: principalcurv(vector(x, y, z), u, v, u0, v0)", (e, _) => Guard(e, PrincipalName, "principalcurv", 5, 5, Principal)),
        (OverlayName, "K, H, κ1 or κ2 sampled on an n × n grid over a parameter rectangle, with the true range and the non-regular vertices counted: curvoverlay(vector(x, y, z), u, v, K, vector(u0, u1), vector(v0, v1)) or with n as a seventh argument", (e, _) => Guard(e, OverlayName, "curvoverlay", 6, 7, Overlay)),
        (LociName, "The umbilics, parabolic curves (K = 0) and asymptotic curves of a surface over a parameter rectangle, as (isolated umbilics, parabolic pieces, asymptotic curves, elliptic vertices, hyperbolic vertices): curvloci(vector(x, y, z), u, v, vector(u0, u1), vector(v0, v1)) or with n as a sixth argument", (e, _) => Guard(e, LociName, "curvloci", 5, 6, Loci)),
    ];

    internal static readonly ImmutableHashSet<string> Calls = ["fundforms", "gaussmean", "principalcurv", "curvoverlay", "curvloci"];

    /// <summary>The sign convention every result states.</summary>
    internal const string NormalNote = "The unit normal is N = r_u × r_v / |r_u × r_v|; swapping u and v flips N, which changes the sign of L, M, N and H but not of K.";

    private static SymbolicResult Guard(ExpressionNode expression, string operation, string call, int minimum, int maximum, Func<FunctionExpression, SymbolicResult> handler)
    {
        if (expression is not FunctionExpression f || f.Name != call || f.Arguments.Length < minimum || f.Arguments.Length > maximum)
            return SymbolicResult.Failed($"{SurfaceGeometryCodes.InvalidArgument}: The {operation} operation expects {call} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} to {maximum}")} arguments.", operation);
        try { return handler(f); }
        catch (SurfaceGeometryRefusal stop) { return SymbolicResult.Failed($"{stop.Code}: {stop.Message}", operation); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    private static SymbolicResult Report(string operation, ExpressionNode answer, ApproximationStatus status, IEnumerable<string?> notes)
        => ApproximationOperations.Report(operation, answer, status, notes.OfType<string>().Where(n => !string.IsNullOrWhiteSpace(n)).Distinct(StringComparer.Ordinal));

    internal static string G(double value) => value.ToString("G10", CultureInfo.InvariantCulture);

    internal static ExpressionNode Num(double value) => MinimalSurfaceOperations.Num(value);

    internal static ExpressionNode Vector(params ExpressionNode[] items) => Ex.Fn("vector", items);

    internal static string Show(ExpressionNode node) => ReadableMathFormatter.Format(node);

    // ---- the surface ------------------------------------------------------------------------------------------------------------------------------

    /// <summary>A parametrized surface: its three components and the names of its two parameters.</summary>
    internal sealed record Surface(ExpressionNode[] R, string U, string V)
    {
        internal string[] Names => [U, V];
    }

    /// <summary>Reads vector(x, y, z) or a scalar f (the graph (u, v, f)) and the two parameter symbols that follow it.</summary>
    internal static Surface ReadSurface(FunctionExpression call)
    {
        var u = ParameterName(call.Arguments[1], "second");
        var v = ParameterName(call.Arguments[2], "third");
        if (u == v) throw new SurfaceGeometryRefusal(SurfaceGeometryCodes.InvalidParameter, $"The two parameters must be different symbols; both are {u}.");
        ExpressionNode[] components = call.Arguments[0] switch
        {
            FunctionExpression { Name: "vector" } vector when vector.Arguments.Length == 3 => [.. vector.Arguments],
            FunctionExpression { Name: "vector" } vector => throw new SurfaceGeometryRefusal(SurfaceGeometryCodes.InvalidArgument, $"A surface in space has three components; this vector has {vector.Arguments.Length}."),
            MatrixExpression => throw new SurfaceGeometryRefusal(SurfaceGeometryCodes.InvalidArgument, "Give the surface as vector(x(u, v), y(u, v), z(u, v)) or as a scalar f(u, v) for the graph (u, v, f)."),
            var scalar => [Ex.Sym(u), Ex.Sym(v), scalar],
        };
        var extra = components.SelectMany(Ex.FreeSymbols).Distinct().Where(n => n != u && n != v).ToList();
        if (extra.Count > 0)
            throw new SurfaceGeometryRefusal(SurfaceGeometryCodes.ExtraSymbols, $"The surface depends on {string.Join(", ", extra)} besides the parameters {u} and {v}; give a number for {(extra.Count == 1 ? "it" : "each")}.");
        return new(components, u, v);
    }

    private static string ParameterName(ExpressionNode node, string position)
        => node is SymbolExpression s && s.Name is not ("pi" or "π" or "e" or "i")
            ? s.Name
            : throw new SurfaceGeometryRefusal(SurfaceGeometryCodes.InvalidParameter, $"The {position} argument must be a parameter symbol such as u or v; {Show(node)} is not one.");

    // ---- exact forms ------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The exact forms of a surface. Lt, Mt and Nt are r_uu, r_uv and r_vv dotted with the unnormalized normal r_u × r_v, so L = Lt/√W, M = Mt/√W and
    /// N = Nt/√W with W = EG − F² = |r_u × r_v|². K = (Lt Nt − Mt²)/W² has no square root.
    /// </summary>
    internal sealed record ExactForms(Surface Surface, ExpressionNode[] Ru, ExpressionNode[] Rv, ExpressionNode E, ExpressionNode F, ExpressionNode G,
        ExpressionNode Lt, ExpressionNode Mt, ExpressionNode Nt, ExpressionNode W)
    {
        internal ExpressionNode RootW => Ex.Fn("sqrt", W);
        internal ExpressionNode L => Clean(Ex.Div(Lt, RootW));
        internal ExpressionNode M => Clean(Ex.Div(Mt, RootW));
        internal ExpressionNode N => Clean(Ex.Div(Nt, RootW));
        internal ExpressionNode K => Quotient(Clean(Ex.Sub(Ex.Mul(Lt, Nt), Ex.Pow(Mt, 2))), Clean(Ex.Pow(W, 2)));
        /// <summary>The numerator of H = (E Nt − 2F Mt + G Lt)/(2 W^(3/2)).</summary>
        internal ExpressionNode HNumerator => Clean(Ex.Add(Ex.Sub(Ex.Mul(E, Nt), Ex.Mul(Ex.Int(2), Ex.Mul(F, Mt))), Ex.Mul(G, Lt)));
        internal ExpressionNode H => Clean(Ex.Div(HNumerator, Ex.Mul(Ex.Mul(Ex.Int(2), W), RootW)));
    }

    internal static ExactForms Compute(Surface surface)
    {
        var r = surface.R;
        var ru = r.Select(c => Partial(c, surface.U)).ToArray();
        var rv = r.Select(c => Partial(c, surface.V)).ToArray();
        var ruu = ru.Select(c => Partial(c, surface.U)).ToArray();
        var ruv = ru.Select(c => Partial(c, surface.V)).ToArray();
        var rvv = rv.Select(c => Partial(c, surface.V)).ToArray();
        var normal = Cross(ru, rv);
        var e = Clean(Dot(ru, ru));
        var f = Clean(Dot(ru, rv));
        var g = Clean(Dot(rv, rv));
        // |r_u × r_v|² equals EG − F² (Lagrange's identity); the dot product form is usually smaller after trig reduction.
        var w = Smallest(Clean(Dot(normal, normal)), Clean(Ex.Sub(Ex.Mul(e, g), Ex.Pow(f, 2))));
        return new(surface, ru, rv, e, f, g, Clean(Dot(ruu, normal)), Clean(Dot(ruv, normal)), Clean(Dot(rvv, normal)), w);
    }

    private static ExpressionNode Partial(ExpressionNode expression, string variable)
    {
        try { return VariationalAlgebra.D(expression, variable); }
        catch (VariationsStop stop) { throw new SurfaceGeometryRefusal(SurfaceGeometryCodes.NoExactDerivative, $"No exact derivative is available: {stop.Message}."); }
    }

    private static ExpressionNode Dot(ExpressionNode[] a, ExpressionNode[] b)
        => Ex.Add(Ex.Add(Ex.Mul(a[0], b[0]), Ex.Mul(a[1], b[1])), Ex.Mul(a[2], b[2]));

    private static ExpressionNode[] Cross(ExpressionNode[] a, ExpressionNode[] b) =>
    [
        Ex.Sub(Ex.Mul(a[1], b[2]), Ex.Mul(a[2], b[1])),
        Ex.Sub(Ex.Mul(a[2], b[0]), Ex.Mul(a[0], b[2])),
        Ex.Sub(Ex.Mul(a[0], b[1]), Ex.Mul(a[1], b[0])),
    ];

    /// <summary>Simplifies, applies sin² + cos² = 1 and keeps the smallest of the equal forms found; every step keeps the value.</summary>
    internal static ExpressionNode Clean(ExpressionNode expression)
    {
        var simplified = VariationalAlgebra.Simplify(expression);
        var reduced = VariationalAlgebra.Simplify(TrigReduction.Reduce(simplified));
        var candidates = new List<ExpressionNode> { simplified, reduced };
        if (VariationalAlgebra.RationalOverAtoms(reduced) is { } rational) candidates.Add(rational);
        try { candidates.Add(VariationalAlgebra.Display(reduced)); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException) { }
        return Smallest([.. candidates]);
    }

    /// <summary>numerator/denominator, cancelled as a rational function of the transcendental atoms when that is smaller.</summary>
    internal static ExpressionNode Quotient(ExpressionNode numerator, ExpressionNode denominator)
    {
        var quotient = Ex.Div(numerator, denominator);
        return Smallest(Clean(quotient), VariationalAlgebra.RationalOverAtoms(quotient) is { } r ? Clean(r) : quotient);
    }

    private static ExpressionNode Smallest(params ExpressionNode[] forms) => forms.MinBy(Ex.NodeCount)!;

    // ---- values at a point ------------------------------------------------------------------------------------------------------------------------

    /// <summary>A value at a point: the exact form when the substitution simplifies to a closed-form number, and the floating-point value either way.</summary>
    internal readonly record struct PointValue(ExpressionNode? Exact, double Value)
    {
        internal ExpressionNode Node => Exact ?? Num(Value);
        internal bool IsExact => Exact is not null;
    }

    /// <summary>The largest exact form kept for a value at a point; a longer closed form is reported as its floating-point value.</summary>
    private const int MaximumExactNodes = 40;

    internal static PointValue Evaluate(ExpressionNode expression)
    {
        var simplified = Clean(expression);
        if (!NumericalOperationsBridgeTry(simplified, out var value))
            throw new SurfaceGeometryRefusal(SurfaceGeometryCodes.NonRegular, $"{Show(simplified)} has no finite real value at the point.");
        var closed = Ex.FreeSymbols(simplified).Count == 0 && !simplified.TraversePreOrder().Any(n => n is LiteralExpression { LiteralKind: LiteralKind.Decimal });
        if (!closed) return new(null, value);
        if (Ex.TryRational(simplified, out _)) return new(simplified, value);
        // A closed form such as −√3/√12 is replaced by the rational it equals, but only when that equality is decided exactly.
        if (NearbyRational(value) is { } q && VariationalAlgebra.DecideZero(Ex.Sub(simplified, Ex.Rat(q))).Value == true) return new(Ex.Rat(q), value);
        return new(Ex.NodeCount(simplified) <= MaximumExactNodes ? simplified : null, value);
    }

    /// <summary>The rational with denominator at most 10⁴ that the value agrees with to 1e-12 relatively, from its continued fraction, or null.</summary>
    private static Numerics.Rational? NearbyRational(double value)
    {
        if (!double.IsFinite(value) || Math.Abs(value) > 1e9) return null;
        long h0 = 0, h1 = 1, k0 = 1, k1 = 0;
        var x = value;
        for (var step = 0; step < 40; step++)
        {
            var a = Math.Floor(x);
            if (Math.Abs(a) > 1e12) return null;
            var h2 = (long)a * h1 + h0;
            var k2 = (long)a * k1 + k0;
            if (k2 > 10000) return null;
            (h0, h1, k0, k1) = (h1, h2, k1, k2);
            if (Math.Abs(value - (double)h1 / k1) <= 1e-12 * Math.Max(1, Math.Abs(value))) return new Numerics.Rational(h1, k1);
            var fraction = x - a;
            if (fraction == 0) return null;
            x = 1 / fraction;
        }
        return null;
    }

    internal static PointValue At(ExpressionNode expression, Surface surface, ExpressionNode u0, ExpressionNode v0)
        => Evaluate(VariationalAlgebra.Substitute(expression, surface.Names, [u0, v0]));

    private static bool NumericalOperationsBridgeTry(ExpressionNode node, out double value)
        => NumericalMethods.NumericalOperations.TryConstant(node, out value) && double.IsFinite(value);

    /// <summary>Reads a point coordinate: a real constant, exact or decimal.</summary>
    internal static ExpressionNode Coordinate(ExpressionNode node, string what)
    {
        if (Ex.FreeSymbols(node).Count > 0 || !NumericalOperationsBridgeTry(node, out _))
            throw new SurfaceGeometryRefusal(SurfaceGeometryCodes.InvalidArgument, $"The {what} must be a finite real number; {Show(node)} is not.");
        return node;
    }

    /// <summary>Combines point values exactly when every input is exact, and otherwise in floating point.</summary>
    internal static PointValue Combine(Func<ExpressionNode[], ExpressionNode> exact, Func<double[], double> numeric, params PointValue[] inputs)
    {
        var value = numeric([.. inputs.Select(i => i.Value)]);
        if (inputs.All(i => i.IsExact))
        {
            try
            {
                var combined = Evaluate(exact([.. inputs.Select(i => i.Exact!)]));
                if (combined.IsExact) return combined;
            }
            catch (SurfaceGeometryRefusal) { }
        }
        return new(null, value);
    }

    /// <summary>The regularity check at a point: EG − F² decided zero exactly, or within the stated tolerance in floating point, is refused.</summary>
    internal const double RegularityTolerance = 1e-24;

    internal static PointValue[] RegularAt(ExactForms forms, ExpressionNode u0, ExpressionNode v0, out PointValue w)
    {
        var s = forms.Surface;
        PointValue e = At(forms.E, s, u0, v0), f = At(forms.F, s, u0, v0), g = At(forms.G, s, u0, v0);
        var wNode = VariationalAlgebra.Substitute(forms.W, s.Names, [u0, v0]);
        var decision = VariationalAlgebra.DecideZero(wNode);
        var point = $"({Show(u0)}, {Show(v0)})";
        if (decision.Value == true)
            throw new SurfaceGeometryRefusal(SurfaceGeometryCodes.NonRegular, $"EG − F² = 0 at {s.U}, {s.V} = {point}: r_{s.U} and r_{s.V} are parallel or one of them vanishes, so the surface has no unit normal and no second fundamental form there.");
        if (!NumericalOperationsBridgeTry(Clean(wNode), out var wValue))
            throw new SurfaceGeometryRefusal(SurfaceGeometryCodes.NonRegular, $"EG − F² has no finite value at {point}, so the parametrization is not regular there.");
        var scale = (e.Value + g.Value) * (e.Value + g.Value);
        if (decision.Value is null && !(wValue > RegularityTolerance * scale))
            throw new SurfaceGeometryRefusal(SurfaceGeometryCodes.NonRegular, $"EG − F² = {G(wValue)} at {point}, which is zero within the tolerance {G(RegularityTolerance)}·(E + G)² (EG − F² could not be decided exactly), so the point is treated as not regular.");
        w = Evaluate(wNode);
        return [e, f, g];
    }

    internal static string ExcludedNote(ExactForms forms)
        => $"Excluded set: the points where EG − F² = {Show(forms.W)} is 0, where r_{forms.Surface.U} × r_{forms.Surface.V} = 0 and the surface is not regular; the forms and curvatures do not apply there.";

    internal static ApproximationStatus StatusOf(IEnumerable<PointValue> values) => values.All(v => v.IsExact) ? ApproximationStatus.Exact : ApproximationStatus.Numerical;
}
