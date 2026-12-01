using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.MinimalSurfaces;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.DifferentialGeometry;

internal static partial class CurveGeometryOperations
{
    /// <summary>
    /// The evolute E = r + N/κ = r + (|r′|²/(x′y″ − y′x″))(−y′, x′) of a plane curve, the locus of its centres of curvature. It is not defined where
    /// κ = 0 (it runs off to infinity there) and it has a cusp at each vertex, where κ′ = 0.
    /// </summary>
    internal static ExpressionNode[] EvoluteOf(ParametricCurve curve)
    {
        var factor = Ex.Div(curve.Speed2, curve.Cross);
        return [ParametricCurve.Display(Ex.Sub(curve.R[0], Ex.Mul(factor, curve.D1[1]))), ParametricCurve.Display(Ex.Add(curve.R[1], Ex.Mul(factor, curve.D1[0])))];
    }

    private static SymbolicResult Evolute(FunctionExpression call)
    {
        var curve = ParametricCurve.Parse(call.Arguments[0], call.Arguments[1]);
        if (!curve.Planar)
            throw new CurveGeometryRefusal(CurveGeometryCodes.SpaceEvolute, "The evolute is computed for plane curves. For a space curve the locus of centres of curvature is not an evolute in the classical sense (its tangents need not be normals of the curve), so it is not returned.");
        RequireCurve(curve);
        RequireBent(curve);
        var t = curve.Parameter;
        var evolute = EvoluteOf(curve);
        var numeric = curve.Numeric();
        double[] Centre(double x) { var f = numeric.Frame(x); var r = numeric.R(x); return [r[0] + f.N[0] / f.Kappa, r[1] + f.N[1] / f.Kappa]; }
        if (call.Arguments.Length == 3)
        {
            var point = call.Arguments[2];
            var tv = Real(point, "point");
            var reg = Regularity(curve, point, tv);
            if (KappaZero(reg.ExactCross, reg.Cross2, reg.KappaValue))
                throw new CurveGeometryRefusal(CurveGeometryCodes.ZeroCurvature, $"κ = 0 at {t} = {Text(point)}{ZeroWording(reg.ExactCross)}: the centre of curvature is at infinity, so the evolute has no point there.");
            var direct = Centre(tv);
            var (values, exact) = PointValues(curve, evolute, point, () => direct);
            return Report(EvoluteName, Vector(values), exact ? ApproximationStatus.Exact : ApproximationStatus.Numerical,
            [
                $"The centre of curvature r + N/κ at {t} = {Text(point)}: {Triple(direct)}.",
            ]);
        }
        // Vertices: κ′ = 0, that is (x′y″ − y′x″)′|r′|² − (3/2)(x′y″ − y′x″)(|r′|²)′ = 0.
        var vertexCondition = ParametricCurve.Clean(Ex.Sub(Ex.Mul(ParametricCurve.Derivative(curve.Cross, t), curve.Speed2),
            Ex.Mul(Ex.Rat(new Rational(3, 2)), Ex.Mul(curve.Cross, ParametricCurve.Derivative(curve.Speed2, t)))));
        var vertices = curve.Zeros(vertexCondition);
        var compiled = evolute.Select(curve.Compile).ToArray();
        var checkedAt = new List<double>();
        string? failure = null;
        foreach (var x in CheckPoints)
        {
            double[] direct;
            try { direct = Centre(x); } catch (CurveGeometryRefusal) { continue; }
            if (direct.Any(v => !double.IsFinite(v)) || Math.Abs(numeric.Frame(x).Kappa) < 1e-8) continue;
            double[] shown = [compiled[0](x), compiled[1](x)];
            if (shown.Any(v => !double.IsFinite(v))) continue;
            checkedAt.Add(x);
            if (Distance(shown, direct) > 1e-9 * Math.Max(1, VectorMath.Norm(direct)))
                failure ??= $"{CurveGeometryCodes.Unverified}: at {t} = {G(x)} the formula gives {Triple(shown)} but r + N/κ is {Triple(direct)}.";
        }
        if (checkedAt.Count == 0) failure ??= $"{CurveGeometryCodes.Unverified}: no sample point could be used to check the formula numerically.";
        return Report(EvoluteName, Vector(evolute), failure is null ? ApproximationStatus.Exact : ApproximationStatus.Unverified,
        [
            "The evolute is the locus of centres of curvature r + N/κ = r + (|r′|²/(x′y″ − y′x″))(−y′, x′).",
            $"Not defined where κ = 0, at {curve.Zeros(curve.Cross).Text(t)}: the evolute is not claimed through those points, where it runs off to infinity.",
            $"Cusps at the vertices (κ′ = 0): {(vertices.Kind == ZeroKind.Everywhere ? "κ is constant, so the evolute is a single point" : vertices.Text(t))}.",
            failure ?? $"Checked against r + N/κ computed from r′ and r″ at {t} = {string.Join(", ", checkedAt.Select(G))} to 1e-9.",
        ]);
    }

    /// <summary>Gauss–Legendre panels per quadrature, and the rule's nodes per panel; the panel count is doubled once to estimate the error.</summary>
    private const int Panels = 16;
    private const int NodesPerPanel = 20;

    /// <summary>The relative arc-length tolerance the quadrature must meet; when the doubled rule differs by more the result is unverified.</summary>
    internal const double ArcLengthTolerance = 1e-12;

    private static SymbolicResult Involute(FunctionExpression call)
    {
        var curve = ParametricCurve.Parse(call.Arguments[0], call.Arguments[1]);
        RequireCurve(curve);
        var t = curve.Parameter;
        var start = call.Arguments[2];
        var cv = Real(start, "starting parameter c");
        var speed = ParametricCurve.Sqrt(curve.Speed2);
        var tangent = curve.D1.Select(d => Ex.Div(d, speed)).ToArray();
        // Closed-form arc length s(t) = ∫_c^t |r′|: a constant speed integrates exactly; otherwise the exact integrator is tried.
        ExpressionNode? arc = null;
        string arcHow;
        if (Ex.TryRational(curve.Speed2, out var s2))
        {
            arc = ParametricCurve.Display(Ex.Mul(speed, Ex.Sub(Ex.Sym(t), start)));
            arcHow = $"the speed |r′| = {Text(speed)} is constant, so s = {Text(arc)} exactly";
        }
        else
        {
            var integrated = SymbolicIntegrator.Integrate(speed, t);
            if (integrated.Status == CalculusStatus.Exact && integrated.Conditions.Length == 0)
            {
                var candidate = ParametricCurve.Display(Ex.Sub(integrated.Antiderivative, Ex.Substitute(integrated.Antiderivative, t, start)));
                // The antiderivative is accepted only if its derivative is |r′| at sample points, so a branch error cannot pass.
                var derivative = curve.Compile(ParametricCurve.Derivative(candidate, t));
                var fs = curve.Compile(speed);
                var ok = CheckPoints.Where(x => double.IsFinite(fs(x))).Select(x => Math.Abs(derivative(x) - fs(x)) <= 1e-9 * Math.Max(1, fs(x))).ToList();
                if (ok.Count > 0 && ok.All(static b => b)) arc = candidate;
            }
            arcHow = arc is null ? "the arc length has no closed form here" : $"s = ∫|r′| = {Text(arc)} exactly, and its derivative was checked against |r′| at sample points";
        }
        var numeric = curve.Numeric();
        var fspeed = curve.Compile(speed);
        double[] Numeric(double x, double s) { var r = numeric.R(x); var f = numeric.Frame(x); return [.. r.Zip(f.T, (a, b) => a - s * b)]; }

        if (call.Arguments.Length == 4)
        {
            var point = call.Arguments[3];
            var tv = Real(point, "point");
            Regularity(curve, point, tv);
            var (sv, estimate) = ArcLength(fspeed, cv, tv);
            var direct = Numeric(tv, sv);
            var orthogonal = InvoluteNormalCheck(numeric, fspeed, cv, tv);
            if (arc is not null)
            {
                var exprs = curve.R.Zip(tangent, (r, T) => Ex.Sub(r, Ex.Mul(arc, T))).ToArray();
                var (values, exact) = PointValues(curve, exprs, point, () => direct);
                if (exact)
                    return Report(InvoluteName, Vector(values), orthogonal is null ? ApproximationStatus.Exact : ApproximationStatus.Unverified,
                    [
                        $"The involute r − s·T with s measured from {t} = {Text(start)}; {arcHow}.",
                        $"At {t} = {Text(point)}: {Triple(direct)} (s = {G(sv)}).",
                        orthogonal ?? "The involute crosses the tangent of the curve at a right angle there, as it must.",
                    ]);
            }
            var unconverged = estimate > ArcLengthTolerance * Math.Max(1, Math.Abs(sv));
            return Report(InvoluteName, Vector(direct), orthogonal is not null || unconverged ? ApproximationStatus.Unverified : ApproximationStatus.Estimate,
            [
                $"The involute r − s·T with s measured from {t} = {Text(start)}; s = {G(sv)} by Gauss–Legendre quadrature ({Panels} panels of {NodesPerPanel} nodes, checked against {2 * Panels}).",
                unconverged
                    ? $"{CurveGeometryCodes.Unverified}: doubling the panels changed s by {G(estimate)}, more than the tolerance {G(ArcLengthTolerance)} relative."
                    : $"Doubling the panels changed s by {G(estimate)}, within the tolerance {G(ArcLengthTolerance)} relative; that difference is an estimate, not a bound.",
                orthogonal ?? "The involute crosses the tangent of the curve at a right angle there, as it must.",
            ]);
        }

        if (arc is null)
            throw new CurveGeometryRefusal("unsupported:no-closed-form-arclength", $"The arc length ∫|r′| d{t} = ∫{Text(speed)} d{t} has no closed form here, so the involute has no exact formula. Give a point to evaluate it by quadrature: involute(curve, {t}, c, {t}0).");
        var involute = curve.R.Zip(tangent, (r, T) => ParametricCurve.Display(Ex.Sub(r, Ex.Mul(arc, T)))).ToArray();
        var compiled = involute.Select(curve.Compile).ToArray();
        var checkedAt = new List<double>();
        string? failure = null;
        foreach (var x in CheckPoints)
        {
            if (!(fspeed(x) > 1e-8)) continue;
            var (sv, _) = ArcLength(fspeed, cv, x);
            var direct = Numeric(x, sv);
            var shown = compiled.Select(f => f(x)).ToArray();
            if (shown.Any(v => !double.IsFinite(v))) continue;
            checkedAt.Add(x);
            if (Distance(shown, direct) > 1e-9 * Math.Max(1, VectorMath.Norm(direct)))
                failure ??= $"{CurveGeometryCodes.Unverified}: at {t} = {G(x)} the formula gives {Triple(shown)} but r − s·T with s by quadrature is {Triple(direct)}.";
            failure ??= InvoluteNormalCheck(numeric, fspeed, cv, x);
        }
        if (checkedAt.Count == 0) failure ??= $"{CurveGeometryCodes.Unverified}: no sample point could be used to check the formula numerically.";
        return Report(InvoluteName, Vector(involute), failure is null ? ApproximationStatus.Exact : ApproximationStatus.Unverified,
        [
            $"The involute r − s·T with s = ∫|r′| measured from {t} = {Text(start)}; {arcHow}.",
            "Different starting parameters c give parallel involutes; the evolute of each is the original curve wherever its curvature is nonzero.",
            failure ?? $"Checked at {t} = {string.Join(", ", checkedAt.Select(G))} against r − s·T with s by quadrature, to 1e-9, and the involute meets each tangent at a right angle.",
        ]);
    }

    /// <summary>∫_a^b f by composite Gauss–Legendre, and how much doubling the panels changed it (an estimate, not a bound).</summary>
    internal static (double Value, double Estimate) ArcLength(Func<double, double> f, double a, double b)
    {
        double Composite(int panels)
        {
            var (x, w) = Quadrature.Rule(NodesPerPanel);
            var h = (b - a) / panels;
            var sum = 0.0;
            for (var p = 0; p < panels; p++)
            {
                var mid = a + (p + 0.5) * h;
                for (var k = 0; k < x.Length; k++) sum += w[k] * f(mid + 0.5 * h * x[k]);
            }
            return sum * 0.5 * h;
        }
        if (a == b) return (0, 0);
        var coarse = Composite(Panels);
        var fine = Composite(2 * Panels);
        return (fine, Math.Abs(fine - coarse));
    }

    /// <summary>The involute's velocity is −s·T′, perpendicular to T; null when that holds by a centred difference, otherwise the failure.</summary>
    private static string? InvoluteNormalCheck(NumericCurve numeric, Func<double, double> speed, double c, double x)
    {
        var h = 1e-5;
        double[] At(double y) { var (s, _) = ArcLength(speed, c, y); var r = numeric.R(y); var f = numeric.Frame(y); return [.. r.Zip(f.T, (a, b) => a - s * b)]; }
        var a = At(x - h);
        var b = At(x + h);
        var velocity = a.Zip(b, (p, q) => (q - p) / (2 * h)).ToArray();
        var T = numeric.Frame(x).T;
        var along = Math.Abs(VectorMath.Dot(velocity, T));
        var size = Math.Max(1, VectorMath.Norm(velocity));
        return along <= 1e-6 * size ? null : $"{CurveGeometryCodes.Unverified}: at {G(x)} the involute's velocity has a component {G(along)} along the tangent of the curve; it should be perpendicular.";
    }
}
