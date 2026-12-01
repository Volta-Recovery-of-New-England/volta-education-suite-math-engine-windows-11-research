using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using System.Globalization;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.MinimalSurfaces;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.DifferentialGeometry;

/// <summary>
/// Calculator calls for the Euclidean geometry of plane and space curves: the Frenet frame, curvature and torsion, the osculating circle, evolutes,
/// involutes and envelopes of families, a planar overlay of these for the graph, and a verification corpus. Formulas are derived with exact
/// derivatives and simplified with sin² + cos² = 1; values at a point are exact when the substitution simplifies to an exact constant and otherwise
/// floating point, labelled as such. Where a quantity is undefined (r′ = 0, κ = 0) the call refuses with its code instead of returning a stand-in.
/// </summary>
internal static partial class CurveGeometryOperations
{
    internal const string FrenetName = "frenet-frame";
    internal const string CurvatureName = "curvature-torsion";
    internal const string OsculatingName = "osculating-circle";
    internal const string EvoluteName = "evolute";
    internal const string InvoluteName = "involute";
    internal const string EnvelopeName = "envelope";
    internal const string OverlayName = "planar-curve-overlay";
    internal const string CorpusName = "curve-surface-geometry-corpus";

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (FrenetName, "The Frenet frame T, N, B of a space curve (T and the signed normal of a plane curve), exactly or at a point, with κ = 0 and r′ = 0 excluded: frenet(vector(x, y, z), t) or frenet(vector(x, y, z), t, t0)", (e, _) => Guard(e, FrenetName, "frenet", 2, 3, Frenet)),
        (CurvatureName, "The curvature κ (signed for a plane curve) and torsion τ of a curve, exactly or at a point, or from equally spaced sample points: curvature(vector(x, y, z), t), curvature(vector(x, y), t, t0) or curvature(vector(vector(x1, y1), …))", (e, _) => Guard(e, CurvatureName, "curvature", 1, 3, Curvature)),
        (OsculatingName, "The osculating circle of a curve at a point, centre r + N/κ and radius 1/|κ|, or the tangent line where κ = 0: osccircle(vector(x, y), t, t0)", (e, _) => Guard(e, OsculatingName, "osccircle", 3, 3, Osculating)),
        (EvoluteName, "The evolute (locus of centres of curvature) of a plane curve, exactly or at a point, with κ = 0 excluded and its cusps at the vertices: evolute(vector(x, y), t) or evolute(vector(x, y), t, t0)", (e, _) => Guard(e, EvoluteName, "evolute", 2, 3, Evolute)),
        (InvoluteName, "The involute r − s·T of a curve with arc length s measured from the parameter c, exactly when the arc length has a closed form and by quadrature at a point otherwise: involute(vector(x, y), t, c) or involute(vector(x, y), t, c, t0)", (e, _) => Guard(e, InvoluteName, "involute", 3, 4, Involute)),
        (EnvelopeName, "The envelope of a family of plane curves F(x, y, c) = 0 or r(t, c), with discriminant extras separated by a tangency check: envelope(F, c) or envelope(vector(x, y), t, c)", (e, _) => Guard(e, EnvelopeName, "envelope", 2, 3, Envelope)),
        (OverlayName, "Points, unit tangents and normals, osculating circles and the evolute of a plane curve at the listed parameters, for the graph: curveoverlay(vector(x, y), t, vector(t1, …)) or curveoverlay(vector(x, y), t, vector(t1, …), vector(a, b))", (e, _) => Guard(e, OverlayName, "curveoverlay", 3, 4, Overlay)),
        (CorpusName, "Runs the curve and surface geometry verification corpus, positive and must-fail cases, and reports each outcome: geomcorpus(all), geomcorpus(curves) or geomcorpus(surfaces)", (e, _) => Guard(e, CorpusName, "geomcorpus", 1, 1, Corpus)),
    ];

    internal static readonly ImmutableHashSet<string> Calls = ["frenet", "curvature", "osccircle", "evolute", "involute", "envelope", "curveoverlay", "geomcorpus"];

    private static SymbolicResult Guard(ExpressionNode expression, string operation, string call, int minimum, int maximum, Func<FunctionExpression, SymbolicResult> handler)
    {
        if (expression is not FunctionExpression f || f.Name != call || f.Arguments.Length < minimum || f.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {call} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} to {maximum}")} arguments.", operation);
        try { return handler(f); }
        catch (CurveGeometryRefusal stop) { return SymbolicResult.Failed($"{stop.Code}: {stop.Message}", operation); }
        catch (VariationsStop stop) { return SymbolicResult.Failed($"{CurveGeometryCodes.NoExactDerivative}: {stop.Message}.", operation); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    private static SymbolicResult Report(string operation, ExpressionNode answer, ApproximationStatus status, IEnumerable<string?> notes)
        => ApproximationOperations.Report(operation, answer, status, notes.OfType<string>().Where(n => !string.IsNullOrWhiteSpace(n)).Distinct(StringComparer.Ordinal));

    internal static string G(double value) => value.ToString("G10", CultureInfo.InvariantCulture);

    private static ExpressionNode Num(double value) => MinimalSurfaceOperations.Num(value);

    // An empty list is written none, as elsewhere in the engine; a vector needs at least one entry.
    private static ExpressionNode Vector(IEnumerable<ExpressionNode> items) => items.ToArray() is { Length: > 0 } array ? Ex.Fn("vector", array) : Ex.Sym("none");

    private static ExpressionNode Vector(IEnumerable<double> items) => Vector(items.Select(Num));

    private static string Text(ExpressionNode node) => ReadableMathFormatter.Format(node);

    private static string Triple(IEnumerable<double> v) => $"({string.Join(", ", v.Select(G))})";

    private static double Real(ExpressionNode node, string what)
    {
        if (NumericalOperationsBridge.TryConstant(node, out var value) && double.IsFinite(value)) return value;
        throw new CurveGeometryRefusal(CurveGeometryCodes.InvalidArgument, $"The {what} must be a finite real number.");
    }

    /// <summary>The samples the exact formulas are checked at; points where the curve is not regular or κ vanishes are skipped.</summary>
    private static readonly double[] CheckPoints = [-1.3, -0.45, 0.35, 0.9, 1.7, 2.6];

    /// <summary>A point value: exact when every component simplifies to an exact constant, otherwise the floating-point values.</summary>
    private static (ExpressionNode[] Values, bool Exact) PointValues(ParametricCurve curve, IEnumerable<ExpressionNode> expressions, ExpressionNode point, Func<double[]> numeric)
    {
        var exact = expressions.Select(e => ParametricCurve.Display(curve.At(e, point))).ToArray();
        if (exact.All(ParametricCurve.IsExactConstant) && exact.All(e => DoubleFunction.TryCompileN(e, [], out var f) && double.IsFinite(f([]))))
            return (exact, true);
        return ([.. numeric().Select(Num)], false);
    }

    private static void RequireCurve(ParametricCurve curve)
    {
        if (curve.Zeros(curve.Speed2).Kind == ZeroKind.Everywhere)
            throw new CurveGeometryRefusal(CurveGeometryCodes.NonRegular, "r′ is identically zero: the curve is a single point and has no tangent anywhere.");
    }

    private static void RequireBent(ParametricCurve curve)
    {
        if (curve.Zeros(curve.Cross2).Kind == ZeroKind.Everywhere)
            throw new CurveGeometryRefusal(CurveGeometryCodes.ZeroCurvature, "κ is identically zero: the curve is part of a straight line, so its normal direction is not determined and it has no Frenet frame, osculating circle or evolute. A rotation-minimizing (Bishop) frame would be needed and is not computed.");
    }

    /// <summary>Exact |r′|² and |r′ × r″|² at the point when both are exact constants; the caller refuses where either is zero.</summary>
    private static (bool ExactSpeed, Rational Speed2, bool ExactCross, Rational Cross2, double SpeedValue, double KappaValue) Regularity(ParametricCurve curve, ExpressionNode point, double t)
    {
        var s = curve.At(curve.Speed2, point);
        var c = curve.At(curve.Cross2, point);
        var exactSpeed = Ex.TryRational(s, out var s2);
        var exactCross = Ex.TryRational(c, out var c2);
        var sv = exactSpeed ? s2.ToDouble() : curve.Evaluate(curve.Speed2, t);
        var cv = exactCross ? c2.ToDouble() : curve.Evaluate(curve.Cross2, t);
        if (exactSpeed ? s2 == Rational.Zero : !(Math.Abs(sv) > 1e-300))
            throw new CurveGeometryRefusal(CurveGeometryCodes.NonRegular, $"r′ = 0 at {curve.Parameter} = {Text(point)}, so the curve has no tangent direction there{(exactSpeed ? "" : " (|r′|² is zero in floating point)")}.");
        if (!double.IsFinite(sv) || !double.IsFinite(cv))
            throw new CurveGeometryRefusal(CurveGeometryCodes.NonRegular, $"The derivatives of the curve are not finite at {curve.Parameter} = {Text(point)}.");
        return (exactSpeed, s2, exactCross, c2, Math.Sqrt(sv), Math.Sqrt(Math.Max(cv, 0)) / Math.Pow(sv, 1.5));
    }

    private static bool KappaZero(bool exactCross, Rational cross2, double kappa) => exactCross ? cross2 == Rational.Zero : Math.Abs(kappa) <= 1e-12;

    private static string ZeroWording(bool exactCross) => exactCross ? "" : " (zero within 1e-12 in floating point)";

    // ---- Frenet frame

    private static SymbolicResult Frenet(FunctionExpression call)
    {
        var curve = ParametricCurve.Parse(call.Arguments[0], call.Arguments[1]);
        RequireCurve(curve);
        RequireBent(curve);
        var t = curve.Parameter;
        var speed = ParametricCurve.Sqrt(curve.Speed2);
        var T = curve.D1.Select(d => ParametricCurve.Display(Ex.Div(d, speed))).ToArray();
        ExpressionNode[] N;
        ExpressionNode[]? B = null;
        if (curve.Planar)
            N = [ParametricCurve.Display(Ex.Div(Ex.Neg(curve.D1[1]), speed)), ParametricCurve.Display(Ex.Div(curve.D1[0], speed))];
        else
        {
            var cn = ParametricCurve.Sqrt(curve.Cross2);
            B = [.. curve.CrossVector.Select(c => ParametricCurve.Display(Ex.Div(c, cn)))];
            N = [.. ParametricCurve.CrossOf(curve.CrossVector, curve.D1).Select(c => ParametricCurve.Display(Ex.Div(ParametricCurve.Clean(c), Ex.Mul(cn, speed))))];
        }
        var convention = curve.Planar
            ? "T = r′/|r′|; N is T turned a quarter turn counterclockwise (the signed normal), so N points to the centre of curvature where κ > 0 and away from it where κ < 0."
            : "T = r′/|r′|, B = (r′ × r″)/|r′ × r″|, N = B × T (right-handed: T × N = B); N points to the centre of curvature.";
        var numeric = curve.Numeric();

        if (call.Arguments.Length == 3)
        {
            var point = call.Arguments[2];
            var tv = Real(point, "point");
            var reg = Regularity(curve, point, tv);
            if (KappaZero(reg.ExactCross, reg.Cross2, reg.KappaValue))
                throw new CurveGeometryRefusal(CurveGeometryCodes.ZeroCurvature, $"κ = 0 at {t} = {Text(point)}{ZeroWording(reg.ExactCross)}, so the principal normal and binormal are not defined there and the curve has no Frenet frame at that point.");
            var frame = numeric.Frame(tv);
            var (tv1, exact1) = PointValues(curve, T, point, () => frame.T);
            var (nv, exact2) = PointValues(curve, N, point, () => frame.N);
            var parts = new List<ExpressionNode> { Vector(tv1), Vector(nv) };
            var exact = exact1 && exact2;
            if (B is not null)
            {
                var (bv, exact3) = PointValues(curve, B, point, () => frame.B!);
                parts.Add(Vector(bv));
                exact &= exact3;
            }
            if (!exact) parts = [Vector(frame.T), Vector(frame.N), .. frame.B is null ? Array.Empty<ExpressionNode>() : [Vector(frame.B)]];
            var check = Orthonormal(frame);
            return Report(FrenetName, Vector(parts), check is null ? exact ? ApproximationStatus.Exact : ApproximationStatus.Numerical : ApproximationStatus.Unverified,
            [
                convention,
                $"At {t} = {Text(point)}: T = {Triple(frame.T)}, N = {Triple(frame.N)}{(frame.B is null ? "" : $", B = {Triple(frame.B)}")}; κ = {G(frame.Kappa)}.",
                check ?? $"T, N{(frame.B is null ? "" : ", B")} are orthonormal at the point to 1e-12{(frame.B is null ? "" : " and B = T × N")}.",
            ]);
        }

        // The displayed formulas are compiled and checked at sample points against the frame computed from the derivatives directly.
        var compiled = new[] { T, N, B ?? [] }.Select(set => set.Select(curve.Compile).ToArray()).ToArray();
        var checkedAt = new List<double>();
        string? failure = null;
        foreach (var x in CheckPoints)
        {
            FrenetPoint direct;
            try { direct = numeric.Frame(x); } catch (CurveGeometryRefusal) { continue; }
            if (!double.IsFinite(direct.Kappa) || !(direct.Speed > 1e-8) || Math.Abs(direct.Kappa) < 1e-8) continue;
            double[] Eval(int k) => [.. compiled[k].Select(f => f(x))];
            var shown = new FrenetPoint(direct.Speed, direct.Kappa, 0, Eval(0), Eval(1), B is null ? null : Eval(2));
            if (shown.T.Concat(shown.N).Concat(shown.B ?? []).Any(v => !double.IsFinite(v))) continue;
            checkedAt.Add(x);
            failure ??= Orthonormal(shown);
            var gap = Distance(shown.T, direct.T) + Distance(shown.N, direct.N) + (shown.B is null ? 0 : Distance(shown.B, direct.B!));
            if (gap > 1e-9) failure ??= $"{CurveGeometryCodes.Unverified}: at {t} = {G(x)} the formulas give a frame {G(gap)} away from the one computed from r′ and r″ directly.";
        }
        if (checkedAt.Count == 0) failure ??= $"{CurveGeometryCodes.Unverified}: no sample point could be used to check the formulas numerically.";
        var answer = Vector(new[] { Vector(T), Vector(N) }.Concat(B is null ? [] : [Vector(B)]));
        return Report(FrenetName, answer, failure is null ? ApproximationStatus.Exact : ApproximationStatus.Unverified,
        [
            convention,
            $"T = {Text(Vector(T))}", $"N = {Text(Vector(N))}", B is null ? null : $"B = {Text(Vector(B))}",
            $"Excluded: κ = 0 at {curve.Zeros(curve.Planar ? curve.Cross : curve.Cross2).Text(t)}; r′ = 0 at {curve.Zeros(curve.Speed2).Text(t)}.",
            failure ?? $"The formulas were compiled and checked at {t} = {string.Join(", ", checkedAt.Select(G))}: orthonormal to 1e-12{(B is null ? "" : ", B = T × N,")} and equal to the frame from r′ and r″ to 1e-9.",
        ]);
    }

    private static double Distance(double[] a, double[] b) => Math.Sqrt(a.Zip(b, (x, y) => (x - y) * (x - y)).Sum());

    /// <summary>Null when the frame is orthonormal to 1e-12 (and B = T × N in space); otherwise the failure.</summary>
    private static string? Orthonormal(FrenetPoint f)
    {
        var vectors = new List<double[]> { f.T, f.N };
        if (f.B is not null) vectors.Add(f.B);
        var worst = 0.0;
        for (var i = 0; i < vectors.Count; i++)
            for (var j = i; j < vectors.Count; j++)
                worst = Math.Max(worst, Math.Abs(VectorMath.Dot(vectors[i], vectors[j]) - (i == j ? 1 : 0)));
        if (f.B is not null) worst = Math.Max(worst, Distance(VectorMath.Cross(f.T, f.N), f.B));
        return worst <= 1e-12 ? null : $"{CurveGeometryCodes.Unverified}: the frame is off orthonormal by {G(worst)}, more than 1e-12.";
    }

    // ---- curvature and torsion

    private static SymbolicResult Curvature(FunctionExpression call)
    {
        if (call.Arguments.Length == 1) return SampledCurvature(call.Arguments[0]);
        var curve = ParametricCurve.Parse(call.Arguments[0], call.Arguments[1]);
        RequireCurve(curve);
        var t = curve.Parameter;
        var formula = curve.Planar
            ? "κ = (x′y″ − y′x″)/(x′² + y′²)^(3/2), signed: positive where the curve turns counterclockwise. A plane curve has τ = 0 wherever κ ≠ 0."
            : "κ = |r′ × r″|/|r′|³ and τ = (r′ × r″)·r‴/|r′ × r″|²; τ is defined only where κ ≠ 0.";
        var kappaZeros = curve.Zeros(curve.Planar ? curve.Cross : curve.Cross2);
        if (call.Arguments.Length == 3) return CurvatureAt(curve, call.Arguments[2], formula);

        var kappa = curve.Kappa();
        var tau = curve.Tau();
        var notes = new List<string?> { formula, $"κ = {Text(kappa)}", curve.Planar ? null : $"τ = {Text(tau)}" };
        notes.Add($"Excluded: r′ = 0 at {curve.Zeros(curve.Speed2).Text(t)}; κ = 0 at {kappaZeros.Text(t)}{(curve.Planar ? "" : ", where τ is undefined")}.");
        if (!curve.Planar && kappaZeros.Kind != ZeroKind.Everywhere)
        {
            var torsionFree = VariationalAlgebra.IsIdenticallyZero(curve.Triple);
            if (torsionFree == true)
                notes.Add(kappaZeros is { Kind: ZeroKind.Exact, Roots.Count: 0 }
                    ? "τ ≡ 0 and κ never vanishes, so the curve lies in a plane."
                    : $"τ ≡ 0 where κ ≠ 0, so each arc on which κ ≠ 0 lies in a plane; κ = 0 at {kappaZeros.Text(t)}, and arcs on either side of such a point may lie in different planes, so planarity of the whole curve is conditional on that.");
        }
        if (kappaZeros.Kind == ZeroKind.Everywhere) notes.Add("κ ≡ 0: the curve is part of a straight line; τ is undefined everywhere.");

        // κ and τ as displayed are compiled and compared with the values from the derivatives at sample points.
        var numeric = curve.Numeric(third: !curve.Planar);
        var fk = curve.Compile(kappa);
        var ft = curve.Planar ? null : curve.Compile(tau);
        var checkedAt = new List<double>();
        string? failure = null;
        foreach (var x in CheckPoints)
        {
            FrenetPoint direct;
            try { direct = numeric.Frame(x); } catch (CurveGeometryRefusal) { continue; }
            if (!(direct.Speed > 1e-8) || !double.IsFinite(direct.Kappa)) continue;
            var k = fk(x);
            if (!double.IsFinite(k)) continue;
            checkedAt.Add(x);
            var scale = Math.Max(1, Math.Abs(direct.Kappa));
            if (Math.Abs(k - direct.Kappa) > 1e-9 * scale) failure ??= $"{CurveGeometryCodes.Unverified}: at {t} = {G(x)} the formula gives κ = {G(k)} but the derivatives give {G(direct.Kappa)}.";
            if (ft is not null && Math.Abs(direct.Kappa) > 1e-8 && Math.Abs(ft(x) - direct.Tau) > 1e-9 * Math.Max(1, Math.Abs(direct.Tau)))
                failure ??= $"{CurveGeometryCodes.Unverified}: at {t} = {G(x)} the formula gives τ = {G(ft(x))} but the derivatives give {G(direct.Tau)}.";
        }
        if (checkedAt.Count == 0) failure ??= $"{CurveGeometryCodes.Unverified}: no sample point could be used to check the formulas numerically.";
        notes.Add(failure ?? $"κ{(curve.Planar ? "" : " and τ")} as written were checked against the values from r′, r″{(curve.Planar ? "" : ", r‴")} at {t} = {string.Join(", ", checkedAt.Select(G))} to 1e-9.");
        return Report(CurvatureName, Vector([kappa, tau]), failure is null ? ApproximationStatus.Exact : ApproximationStatus.Unverified, notes);
    }

    /// <summary>κ and τ at a point. κ is exact when |r′|² and the cross product are exact constants there; τ is undefined where κ = 0.</summary>
    private static SymbolicResult CurvatureAt(ParametricCurve curve, ExpressionNode point, string formula)
    {
        var t = curve.Parameter;
        var tv = Real(point, "point");
        var reg = Regularity(curve, point, tv);
        var numeric = curve.Numeric(third: !curve.Planar).Frame(tv);
        var zero = KappaZero(reg.ExactCross, reg.Cross2, reg.KappaValue);
        ExpressionNode kappa;
        var exactKappa = false;
        if (reg.ExactSpeed && reg.ExactCross)
        {
            var magnitude = ParametricCurve.Sqrt(Ex.Rat(reg.Cross2 / (reg.Speed2 * reg.Speed2 * reg.Speed2)));
            var negative = curve.Planar && Ex.TryRational(curve.At(curve.Cross, point), out var c) && c < Rational.Zero;
            kappa = ParametricCurve.Display(negative ? Ex.Neg(magnitude) : magnitude);
            exactKappa = true;
        }
        else
        {
            var symbolic = ParametricCurve.Display(curve.At(curve.Kappa(), point));
            exactKappa = ParametricCurve.IsExactConstant(symbolic) && !zero;
            kappa = exactKappa ? symbolic : zero ? Ex.Int(0) : Num(numeric.Kappa);
        }
        ExpressionNode tau;
        var exactTau = true;
        string? undefined = null;
        if (curve.Planar) tau = Ex.Int(0);
        else if (zero)
        {
            tau = Ex.Sym("undefined");
            undefined = $"{CurveGeometryCodes.ZeroCurvature}: κ = 0 at {t} = {Text(point)}{ZeroWording(reg.ExactCross)}, so τ is undefined there.";
        }
        else
        {
            var symbolic = ParametricCurve.Display(curve.At(Ex.Div(curve.Triple, curve.Cross2), point));
            exactTau = ParametricCurve.IsExactConstant(symbolic);
            tau = exactTau ? symbolic : Num(numeric.Tau);
        }
        var exact = exactKappa && exactTau || zero && reg.ExactCross && exactTau;
        if (!exact)
        {
            kappa = zero ? Ex.Int(0) : Num(numeric.Kappa);
            if (!curve.Planar && !zero) tau = Num(numeric.Tau);
        }
        return Report(CurvatureName, Vector([kappa, tau]), exact ? ApproximationStatus.Exact : ApproximationStatus.Numerical,
        [
            formula,
            $"At {t} = {Text(point)}: κ = {G(zero ? 0 : numeric.Kappa)}{(curve.Planar ? "" : zero ? ", τ undefined" : $", τ = {G(numeric.Tau)}")}, |r′| = {G(numeric.Speed)}.",
            undefined,
        ]);
    }

    /// <summary>
    /// κ (and τ in space) from sample points taken at equal parameter steps, by central differences: r′ ≈ (r₊ − r₋)/2, r″ ≈ r₊ − 2r + r₋ and
    /// r‴ ≈ (r₊₂ − 2r₊ + 2r₋ − r₋₂)/2. The values do not depend on the step, which cancels, but the differences assume the steps are equal.
    /// </summary>
    private static SymbolicResult SampledCurvature(ExpressionNode argument)
    {
        if (argument is not FunctionExpression { Name: "vector" } list || list.Arguments.Length < 5)
            throw new CurveGeometryRefusal(CurveGeometryCodes.InvalidArgument, "Give at least five sample points as vector(vector(x1, y1), …), or a curve and its parameter.");
        var points = list.Arguments.Select(p => p is FunctionExpression { Name: "vector", Arguments.Length: 2 or 3 } v ? v.Arguments.Select(a => Real(a, "sample coordinate")).ToArray()
            : throw new CurveGeometryRefusal(CurveGeometryCodes.InvalidArgument, "Each sample point must be vector(x, y) or vector(x, y, z).")).ToArray();
        var dimension = points[0].Length;
        if (points.Any(p => p.Length != dimension)) throw new CurveGeometryRefusal(CurveGeometryCodes.InvalidArgument, "Every sample point must have the same number of coordinates.");
        var kappas = new List<double>();
        var taus = new List<double>();
        for (var i = 2; i + 2 < points.Length; i++)
        {
            var d1 = Enumerable.Range(0, dimension).Select(k => (points[i + 1][k] - points[i - 1][k]) / 2).ToArray();
            var d2 = Enumerable.Range(0, dimension).Select(k => points[i + 1][k] - 2 * points[i][k] + points[i - 1][k]).ToArray();
            var speed = VectorMath.Norm(d1);
            if (!(speed > 0)) throw new CurveGeometryRefusal(CurveGeometryCodes.NonRegular, $"Sample points {i} and {i + 2} coincide, so the curve has no tangent at sample {i + 1}.");
            if (dimension == 2) { kappas.Add((d1[0] * d2[1] - d1[1] * d2[0]) / Math.Pow(speed, 3)); continue; }
            var d3 = Enumerable.Range(0, 3).Select(k => (points[i + 2][k] - 2 * points[i + 1][k] + 2 * points[i - 1][k] - points[i - 2][k]) / 2).ToArray();
            var c = VectorMath.Cross(d1, d2);
            var cn = VectorMath.Norm(c);
            kappas.Add(cn / Math.Pow(speed, 3));
            taus.Add(cn > 1e-14 ? VectorMath.Dot(c, d3) / (cn * cn) : double.NaN);
        }
        var answer = dimension == 2 ? Vector(kappas) : Vector([Vector(kappas), Vector(taus)]);
        return Report(CurvatureName, answer, ApproximationStatus.Numerical,
        [
            $"κ{(dimension == 2 ? " (signed)" : " and τ")} at samples 3 to {points.Length - 2} from second-order central differences (five-point for r‴), assuming the samples are at equal parameter steps; no error bound is claimed.",
            dimension == 3 && taus.Any(double.IsNaN) ? $"{CurveGeometryCodes.ZeroCurvature}: τ is undefined (shown as undefined) where the differenced r′ × r″ vanishes." : null,
        ]);
    }

    // ---- osculating circle

    private static SymbolicResult Osculating(FunctionExpression call)
    {
        var curve = ParametricCurve.Parse(call.Arguments[0], call.Arguments[1]);
        RequireCurve(curve);
        var point = call.Arguments[2];
        var t = curve.Parameter;
        var tv = Real(point, "point");
        var reg = Regularity(curve, point, tv);
        var numeric = curve.Numeric();
        var frame = numeric.Frame(tv);
        var r = numeric.R(tv);
        var speed = ParametricCurve.Sqrt(curve.Speed2);
        if (KappaZero(reg.ExactCross, reg.Cross2, reg.KappaValue))
        {
            var (p, e1) = PointValues(curve, curve.R, point, () => r);
            var (d, e2) = PointValues(curve, curve.D1.Select(x => Ex.Div(x, speed)), point, () => frame.T);
            var exactLine = e1 && e2;
            return Report(OsculatingName, Vector([Vector(exactLine ? p : r.Select(Num)), Vector(exactLine ? d : frame.T.Select(Num))]), exactLine ? ApproximationStatus.Exact : ApproximationStatus.Numerical,
            [
                $"{CurveGeometryCodes.ZeroCurvature}: κ = 0 at {t} = {Text(point)}{ZeroWording(reg.ExactCross)}, so the osculating circle degenerates to the tangent line r + λT, returned as vector(point, unit direction).",
                $"Tangent line through {Triple(r)} with direction {Triple(frame.T)}.",
            ]);
        }
        // Centre r + N/κ: in the plane r + (|r′|²/(x′y″ − y′x″))(−y′, x′); in space r + |r′|²((r′ × r″) × r′)/|r′ × r″|². Radius |r′|³/|r′ × r″|.
        ExpressionNode[] offset = curve.Planar
            ? [Ex.Div(Ex.Mul(curve.Speed2, Ex.Neg(curve.D1[1])), curve.Cross), Ex.Div(Ex.Mul(curve.Speed2, curve.D1[0]), curve.Cross)]
            : [.. ParametricCurve.CrossOf(curve.CrossVector, curve.D1).Select(c => Ex.Div(Ex.Mul(curve.Speed2, c), curve.Cross2))];
        var centreExpr = curve.R.Zip(offset, Ex.Add).ToArray();
        var radiusExpr = Ex.Div(ParametricCurve.ThreeHalves(curve.Speed2), ParametricCurve.Sqrt(curve.Cross2));
        var kappa = frame.Kappa;
        var centre = r.Zip(frame.N, (x, n) => x + n / kappa).ToArray();
        var radius = 1 / Math.Abs(kappa);
        var (cv, ec) = PointValues(curve, centreExpr, point, () => centre);
        ExpressionNode radiusValue;
        bool er;
        if (reg.ExactSpeed && reg.ExactCross)
        {
            radiusValue = ParametricCurve.Display(ParametricCurve.Sqrt(Ex.Rat(reg.Speed2 * reg.Speed2 * reg.Speed2 / reg.Cross2)));
            er = true;
        }
        else
        {
            radiusValue = ParametricCurve.Display(curve.At(radiusExpr, point));
            er = ParametricCurve.IsExactConstant(radiusValue);
        }
        var exact = ec && er;
        var parts = new List<ExpressionNode> { Vector(exact ? cv : centre.Select(Num)), exact ? radiusValue : Num(radius) };
        if (frame.B is not null) parts.Add(Vector(frame.B));
        // The circle has second-order contact: its distance from r(t ± h) differs from the radius by O(h³), so halving h divides the gap by about 8
        // (16 at a vertex). A circle with only first-order contact would divide it by 4.
        double Contact(double h) => new[] { tv - h, tv + h }.Select(x => Math.Abs(Distance(numeric.R(x), centre) - radius)).Max();
        var h = 1e-3 / Math.Max(1, frame.Speed);
        var (gap1, gap2) = (Contact(h), Contact(h / 2));
        var tiny = 1e-12 * Math.Max(1, radius);
        var contactNote = gap1 <= tiny || gap2 > 0 && gap1 / gap2 >= 6
            ? $"Contact checked: |r({t} ± h) − centre| differs from the radius by {G(gap1)} at h = {G(h)} and {G(gap2)} at h/2, falling as h³ as second-order contact requires."
            : $"{CurveGeometryCodes.Unverified}: |r({t} ± h) − centre| differs from the radius by {G(gap1)} at h = {G(h)} and {G(gap2)} at h/2, which does not fall as h³.";
        return Report(OsculatingName, Vector(parts), contactNote.StartsWith(CurveGeometryCodes.Unverified, StringComparison.Ordinal) ? ApproximationStatus.Unverified : exact ? ApproximationStatus.Exact : ApproximationStatus.Numerical,
        [
            $"Centre r + N/κ and radius 1/|κ| at {t} = {Text(point)}; returned as vector(centre, radius{(frame.B is null ? "" : ", normal of the osculating plane B")}).",
            $"Centre {Triple(centre)}, radius {G(radius)}, κ = {G(kappa)}.",
            contactNote,
        ]);
    }
}
