using VoltaMathEngine.Calculus;
using VoltaMathEngine.DifferentialEquations;
using VoltaMathEngine.DifferentialEquations.Analytic;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Graphing;

/// <summary>
/// The matched-asymptotics and WKB views on the 2D page, drawn from the existing perturbation owners and adding nothing to their mathematics.
/// <c>boundarylayer(a, b, x, L, R, yL, yR, eps)</c> draws the leading-order outer solution and inner solution dashed, the composite solid, the layer
/// edge marked and the matching region bracketed. <c>wkbconnect(Q, x, a, b, eps)</c> draws Langer's uniform solution solid, the connected WKB form
/// dashed outside the region near the turning point where it is not valid, and the turning point marked. Both are formal leading-order
/// approximations whose error is not bounded, and each note says so.
/// </summary>
internal static class AsymptoticPictures2D
{
    internal const string LayerShape = "Write it as boundarylayer(a, b, x, L, R, yL, yR, eps) with a positive number eps, for example boundarylayer(1, 1, x, 0, 1, 0, 1, 0.05).";
    internal const string WkbShape = "Write it as wkbconnect(Q, x, a, b, eps) with a positive number eps, for example wkbconnect(x, x, -3, 2, 0.2).";

    /// <summary>The connected WKB form is not drawn where |ξ| &lt; this, ξ being the Airy variable of Langer's form: the inner region of the turning point.</summary>
    internal const double WkbExclusion = 1;

    /// <summary>True for the 2D-page forms these views own: boundarylayer with eight arguments and wkbconnect with five (the calculator forms take other counts).</summary>
    internal static bool Owns(FunctionExpression call) => call.Name.ToLowerInvariant() switch
    {
        "boundarylayer" => call.Arguments.Length == 8,
        "wkbconnect" => call.Arguments.Length == 5,
        _ => false,
    };

    internal static OdeCurveResult DrawLayer(FunctionExpression call, int samples)
    {
        if (call.Arguments.Length != 8 || call.Arguments[2] is not SymbolExpression { Name: var x } || x == "eps") return new(null, LayerShape, null);
        if (!RPoly.TryParse(call.Arguments[0], x, out var a) || !RPoly.TryParse(call.Arguments[1], x, out var b)) return new(null, $"a and b must be polynomials in {x} with rational coefficients. " + LayerShape, null);
        var ends = new Rational[4];
        for (var i = 0; i < 4; i++)
            if (!Ex.TryRational(call.Arguments[3 + i], out ends[i])) return new(null, "L, R, yL and yR must be exact numbers. " + LayerShape, null);
        if (!OdeOperations.TryNumber(call.Arguments[7], out var eps) || !(eps > 0)) return new(null, "eps must be a positive number. " + LayerShape, null);
        var result = PerturbationBoundaryLayer.Solve(a, b, ends[0], ends[1], ends[2], ends[3]);
        if (result.Refusal is not null || result.OuterFunction is not { } outer || result.CompositeFunction is not { } composite) return new(null, $"The boundary-layer owner refused: {result.Refusal}", null);
        var (lo, hi) = (ends[0].ToDouble(), ends[1].ToDouble());
        var edge = result.Edge.ToDouble();
        var rate = result.DecayRate.ToDouble();
        var side = result.Side == PerturbationLayerSide.Left ? 1.0 : -1.0;
        // The inner solution is the outer value at the edge plus the decaying correction: the composite less the outer, plus the common limit.
        double Inner(double t) => result.OuterAtEdge + (composite(eps, t) - outer(t));
        var thickness = eps / rate;
        var xs = Grid(lo, hi, samples, edge, thickness);
        var pen = new LinePen();
        pen.Stroke(xs.Select(t => (t, composite(eps, t))).Where(static p => double.IsFinite(p.Item2)));
        DashedCurve(pen, xs.Select(t => (t, outer(t))), hi - lo);
        // The inner solution is drawn across the layer and a little past the matching region, where it has settled onto the outer value at the edge.
        var match = Math.Sqrt(thickness * (hi - lo));
        var innerEnd = edge + side * Math.Min(hi - lo, 2 * match);
        DashedCurve(pen, Grid(Math.Min(edge, innerEnd), Math.Max(edge, innerEnd), samples, edge, thickness).Select(t => (t, Inner(t))), hi - lo);
        var values = xs.Select(t => composite(eps, t)).Concat(xs.Select(outer)).Where(double.IsFinite).ToList();
        var (ymin, ymax) = (values.Min(), values.Max());
        var size = LinePen.MarkerSize([(lo, ymin), (hi, ymax)]);
        pen.Diamond(edge, Inner(edge), size);
        foreach (var at in new[] { edge + side * thickness, edge + side * match })
            if (at > lo && at < hi) pen.Line(at, ymin - size, at, ymin + size);
        var note = $"Boundary layer at the {(side > 0 ? "left" : "right")} end x = {Text(edge)} (diamond), thickness eps/{Text(rate)} = {Text(thickness)}: composite solid; outer and inner solutions dashed. "
            + $"The ticks mark the layer thickness and x − edge = √(eps/{Text(rate)} · {Text(hi - lo)}) = {Text(match)}, the middle of the matching region eps ≪ |x − edge| ≪ 1 where inner and outer agree to leading order. "
            + "Status: formal leading-order matched asymptotics from the boundary-layer owner; the error is not bounded, and the picture is meaningful for small eps only.";
        return new(pen.Samples, null, note);
    }

    internal static OdeCurveResult DrawWkb(FunctionExpression call, int samples)
    {
        if (call.Arguments.Length != 5 || call.Arguments[1] is not SymbolExpression { Name: var x } || x == "eps") return new(null, WkbShape, null);
        if (!RPoly.TryParse(call.Arguments[0], x, out var q)) return new(null, $"Q must be a polynomial in {x} with rational coefficients. " + WkbShape, null);
        if (!Ex.TryRational(call.Arguments[2], out var left) || !Ex.TryRational(call.Arguments[3], out var right)) return new(null, "a and b must be exact numbers. " + WkbShape, null);
        if (!OdeOperations.TryNumber(call.Arguments[4], out var eps) || !(eps > 0)) return new(null, "eps must be a positive number. " + WkbShape, null);
        var result = WkbConnection.AtSimpleTurningPoint(q, left, right);
        if (result.Refusal is not null) return new(null, $"The WKB connection owner refused: {result.Refusal}", null);
        var (lo, hi) = (left.ToDouble(), right.ToDouble());
        var x0 = result.Location;
        var xs = Grid(lo, hi, samples, x0, 0);
        var pen = new LinePen();
        var uniform = xs.Select(t => (t, result.EvaluateUniform(q, eps, t))).Where(static p => double.IsFinite(p.Item2)).ToList();
        pen.Stroke(uniform);
        double Xi(double t) => Math.Pow(1.5 * WkbConnection.PhaseIntegral(q, x0, t) / eps, 2.0 / 3.0);
        var valid = xs.Where(t => Xi(t) >= WkbExclusion).ToList();
        foreach (var piece in new[] { valid.Where(t => t < x0), valid.Where(t => t > x0) })
            DashedCurve(pen, piece.Select(t => (t, result.Evaluate(q, eps, t))), hi - lo);
        var ys = uniform.Select(static p => p.Item2).ToList();
        var size = LinePen.MarkerSize([(lo, ys.DefaultIfEmpty(-1).Min()), (hi, ys.DefaultIfEmpty(1).Max())]);
        pen.Diamond(x0, result.EvaluateUniform(q, eps, x0), size);
        var gapLeft = xs.Where(t => t < x0 && Xi(t) < WkbExclusion).DefaultIfEmpty(x0).Min();
        var gapRight = xs.Where(t => t > x0 && Xi(t) < WkbExclusion).DefaultIfEmpty(x0).Max();
        var exact = ExactRoot(q, result.Point.Low, result.Point.High, x0);
        var note = $"Turning point x0 = {(exact is { } r ? r.ToString() : Text(x0))} (diamond), where Q changes sign; oscillatory on the {(result.AllowedOnLeft ? "left" : "right")}. "
            + $"Langer's uniform Airy form solid; the connected WKB form 2|Q|^(-1/4) cos(S/eps − π/4) and |Q|^(-1/4) exp(−S/eps) dashed, left out where |ξ| < {Text(WkbExclusion)} (here about [{Text(gapLeft)}, {Text(gapRight)}]), the inner region where WKB is not valid. "
            + "Status: formal leading order from the WKB connection owner; the uniform form is exact for a linear Q and otherwise has an O(eps) error that is not bounded here.";
        return new(pen.Samples, null, note);
    }

    /// <summary>
    /// The turning point as an exact rational when it is one: a continued-fraction convergent of the numerical location (denominator up to 10⁶) that lies
    /// in the owner's isolating interval and at which Q is exactly zero. Null for an irrational turning point; the check is exact, so a wrong candidate is never shown.
    /// </summary>
    private static Rational? ExactRoot(RPoly q, Rational low, Rational high, double location)
    {
        foreach (var candidate in new[] { low, high }.Concat(Convergents(location)))
            if (candidate >= low && candidate <= high && q.Evaluate(candidate).Numerator.IsZero) return candidate;
        return null;

        static IEnumerable<Rational> Convergents(double value)
        {
            if (!double.IsFinite(value)) yield break;
            System.Numerics.BigInteger p0 = 0, q0 = 1, p1 = 1, q1 = 0;
            var rest = value;
            for (var k = 0; k < 40; k++)
            {
                var a = Math.Floor(rest);
                if (Math.Abs(a) > 1e15) yield break;
                var whole = new System.Numerics.BigInteger(a);
                (p0, q0, p1, q1) = (p1, q1, whole * p1 + p0, whole * q1 + q0);
                if (q1 > 1_000_000) yield break;
                yield return new Rational(p1, q1);
                var fraction = rest - a;
                if (fraction < 1e-9) yield break;
                rest = 1 / fraction;
            }
        }
    }

    /// <summary>Evenly spaced points on [lo, hi] with extra points packed near <paramref name="focus"/> on the scale <paramref name="scale"/> (none when 0).</summary>
    private static List<double> Grid(double lo, double hi, int samples, double focus, double scale)
    {
        var xs = Enumerable.Range(0, samples + 1).Select(k => lo + (hi - lo) * k / samples).ToList();
        if (scale > 0)
            for (var k = 0; k <= samples / 4; k++)
            {
                var d = scale * 10.0 * k / Math.Max(1, samples / 4);
                foreach (var t in new[] { focus + d, focus - d }) if (t >= lo && t <= hi) xs.Add(t);
            }
        return [.. xs.Distinct().Order()];
    }

    /// <summary>A curve drawn dashed: it is cut into pieces of x-length width/60, alternately drawn and left out; a non-finite value breaks it.</summary>
    private static void DashedCurve(LinePen pen, IEnumerable<(double X, double Y)> points, double width)
    {
        var dash = width / 60;
        var run = new List<(double X, double Y)>();
        var origin = double.NaN;
        foreach (var p in points)
        {
            if (!double.IsFinite(p.Y)) { if (run.Count >= 2) pen.Stroke(run); run.Clear(); continue; }
            if (double.IsNaN(origin)) origin = p.X;
            var on = (int)Math.Floor(Math.Abs(p.X - origin) / dash) % 2 == 0;
            if (on) run.Add(p);
            else { if (run.Count >= 2) pen.Stroke(run); run.Clear(); }
        }
        if (run.Count >= 2) pen.Stroke(run);
    }

    private static string Text(double v) => v.ToString("G6", System.Globalization.CultureInfo.InvariantCulture);
}
