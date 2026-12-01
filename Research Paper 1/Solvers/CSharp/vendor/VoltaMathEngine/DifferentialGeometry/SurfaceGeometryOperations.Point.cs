using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.DifferentialGeometry;

internal static partial class SurfaceGeometryOperations
{
    /// <summary>The second fundamental form at a point, (L, M, N), with E, F, G and W = EG − F², after the regularity check.</summary>
    internal sealed record PointForms(PointValue E, PointValue F, PointValue G, PointValue W, PointValue L, PointValue M, PointValue N, PointValue K, PointValue H);

    internal static PointForms FormsAt(ExactForms forms, ExpressionNode u0, ExpressionNode v0)
    {
        var s = forms.Surface;
        var efg = RegularAt(forms, u0, v0, out var w);
        PointValue lt = At(forms.Lt, s, u0, v0), mt = At(forms.Mt, s, u0, v0), nt = At(forms.Nt, s, u0, v0);
        PointValue Over(PointValue t) => Combine(x => Ex.Div(x[0], Ex.Fn("sqrt", x[1])), x => x[0] / Math.Sqrt(x[1]), t, w);
        var k = Combine(x => Ex.Div(Ex.Sub(Ex.Mul(x[0], x[2]), Ex.Pow(x[1], 2)), Ex.Pow(x[3], 2)), x => (x[0] * x[2] - x[1] * x[1]) / (x[3] * x[3]), lt, mt, nt, w);
        var h = Combine(
            x => Ex.Div(Ex.Add(Ex.Sub(Ex.Mul(x[0], x[5]), Ex.Mul(Ex.Int(2), Ex.Mul(x[1], x[4]))), Ex.Mul(x[2], x[3])), Ex.Mul(Ex.Mul(Ex.Int(2), x[6]), Ex.Fn("sqrt", x[6]))),
            x => (x[0] * x[5] - 2 * x[1] * x[4] + x[2] * x[3]) / (2 * x[6] * Math.Sqrt(x[6])),
            efg[0], efg[1], efg[2], lt, mt, nt, w);
        return new(efg[0], efg[1], efg[2], w, Over(lt), Over(mt), Over(nt), k, h);
    }

    private static (ExpressionNode U0, ExpressionNode V0)? OptionalPoint(FunctionExpression call)
    {
        if (call.Arguments.Length == 4)
            throw new SurfaceGeometryRefusal(SurfaceGeometryCodes.InvalidArgument, $"{call.Name} takes the surface and its two parameters, optionally followed by both coordinates u0 and v0 of a point; it was given only one coordinate.");
        return call.Arguments.Length == 5 ? (Coordinate(call.Arguments[3], "coordinate u0"), Coordinate(call.Arguments[4], "coordinate v0")) : null;
    }

    private static SymbolicResult Forms(FunctionExpression call)
    {
        var surface = ReadSurface(call);
        var point = OptionalPoint(call);
        var forms = Compute(surface);
        var notes = new List<string?>
        {
            $"E = r_{surface.U}·r_{surface.U}, F = r_{surface.U}·r_{surface.V}, G = r_{surface.V}·r_{surface.V}; L = r_{surface.U}{surface.U}·N, M = r_{surface.U}{surface.V}·N, N = r_{surface.V}{surface.V}·N.",
            NormalNote,
            ExcludedNote(forms),
        };
        if (point is not { } p)
            return Report(FormsName, Vector(forms.E, forms.F, forms.G, forms.L, forms.M, forms.N), ApproximationStatus.Exact, notes);
        var at = FormsAt(forms, p.U0, p.V0);
        notes.Add($"EG − F² = {Show(at.W.Node)} > 0 at ({Show(p.U0)}, {Show(p.V0)}), so the point is regular.");
        PointValue[] values = [at.E, at.F, at.G, at.L, at.M, at.N];
        return Report(FormsName, Vector([.. values.Select(v => v.Node)]), StatusOf(values), notes);
    }

    private static SymbolicResult GaussMean(FunctionExpression call)
    {
        var surface = ReadSurface(call);
        var point = OptionalPoint(call);
        var forms = Compute(surface);
        var notes = new List<string?>
        {
            "K = (LN − M²)/(EG − F²) and H = (EN − 2FM + GL)/(2(EG − F²)).",
            NormalNote + " H is measured along that normal: a sphere with its outward normal has H < 0.",
            ExcludedNote(forms),
        };
        if (point is not { } p)
            return Report(CurvatureName, Vector(forms.K, forms.H), ApproximationStatus.Exact, notes);
        var at = FormsAt(forms, p.U0, p.V0);
        notes.Add($"EG − F² = {Show(at.W.Node)} > 0 at ({Show(p.U0)}, {Show(p.V0)}), so the point is regular.");
        return Report(CurvatureName, Vector(at.K.Node, at.H.Node), StatusOf([at.K, at.H]), notes);
    }

    /// <summary>The relative tolerance within which a floating-point H² − K is treated as an umbilic.</summary>
    internal const double UmbilicTolerance = 1e-9;

    private static SymbolicResult Principal(FunctionExpression call)
    {
        var surface = ReadSurface(call);
        var u0 = Coordinate(call.Arguments[3], "coordinate u0");
        var v0 = Coordinate(call.Arguments[4], "coordinate v0");
        var forms = Compute(surface);
        var at = FormsAt(forms, u0, v0);
        var notes = new List<string?>
        {
            "The principal curvatures are the eigenvalues of the shape operator S = I⁻¹ II, κ = H ± √(H² − K), with κ1 ≤ κ2; each direction (a, b) solves (II − κ I)(a, b) = 0 and is scaled to unit length in the first fundamental form, first nonzero component positive.",
            NormalNote,
        };
        var gap = Combine(x => Ex.Sub(Ex.Pow(x[0], 2), x[1]), x => x[0] * x[0] - x[1], at.H, at.K);
        bool umbilic;
        var conditional = false;
        var decided = gap.IsExact ? VariationalAlgebra.DecideZero(gap.Exact!).Value : null;
        if (decided is { } d) umbilic = d;
        else
        {
            umbilic = Math.Abs(gap.Value) <= UmbilicTolerance * Math.Max(1, at.H.Value * at.H.Value);
            if (umbilic) conditional = true;
        }
        if (umbilic)
        {
            notes.Insert(0, $"{SurfaceGeometryCodes.Umbilic}: H² − K = {(conditional ? G(gap.Value) : "0")} at ({Show(u0)}, {Show(v0)}), so the point is an umbilic: S is κ times the identity and every direction is principal, so no direction is returned.");
            if (conditional) notes.Add($"H² − K was not decided exactly; it is zero within {G(UmbilicTolerance)}·max(1, H²), so the point is taken as an umbilic on that condition.");
            var status = conditional ? ApproximationStatus.Conditional : StatusOf([at.H]);
            return Report(PrincipalName, Vector(at.H.Node, at.H.Node), status, notes);
        }
        var root = Combine(x => Ex.Fn("sqrt", x[0]), x => Math.Sqrt(Math.Max(0, x[0])), gap);
        var k1 = Combine(x => Ex.Sub(x[0], x[1]), x => x[0] - x[1], at.H, root);
        var k2 = Combine(x => Ex.Add(x[0], x[1]), x => x[0] + x[1], at.H, root);
        var (a1, b1) = Direction(at, k1);
        var (a2, b2) = Direction(at, k2);
        var ru = forms.Ru.Select(c => At(c, surface, u0, v0).Value).ToArray();
        var rv = forms.Rv.Select(c => At(c, surface, u0, v0).Value).ToArray();
        string Spatial(PointValue a, PointValue b)
        {
            double[] t = [a.Value * ru[0] + b.Value * rv[0], a.Value * ru[1] + b.Value * rv[1], a.Value * ru[2] + b.Value * rv[2]];
            var length = Math.Sqrt(t[0] * t[0] + t[1] * t[1] + t[2] * t[2]);
            return $"({G(t[0] / length)}, {G(t[1] / length)}, {G(t[2] / length)})";
        }
        var orthogonality = at.E.Value * a1.Value * a2.Value + at.F.Value * (a1.Value * b2.Value + a2.Value * b1.Value) + at.G.Value * b1.Value * b2.Value;
        notes.Add($"Spatial directions r_{surface.U} a + r_{surface.V} b, normalized: {Spatial(a1, b1)} for κ1 and {Spatial(a2, b2)} for κ2.");
        notes.Add($"The two directions are orthogonal in the first fundamental form: E a1 a2 + F(a1 b2 + a2 b1) + G b1 b2 = {G(orthogonality)}.");
        PointValue[] all = [k1, k2, a1, b1, a2, b2];
        return Report(PrincipalName, Vector(k1.Node, k2.Node, Vector(a1.Node, b1.Node), Vector(a2.Node, b2.Node)), StatusOf(all), notes);
    }

    /// <summary>The principal direction for κ in the (u, v) basis, unit length in the first fundamental form, first nonzero component positive.</summary>
    private static (PointValue A, PointValue B) Direction(PointForms at, PointValue kappa)
    {
        // Rows of II − κI: (L − κE, M − κF) and (M − κF, N − κG). A vector orthogonal to the larger row solves the system.
        var p = Combine(x => Ex.Sub(x[0], Ex.Mul(x[1], x[2])), x => x[0] - x[1] * x[2], at.L, kappa, at.E);
        var q = Combine(x => Ex.Sub(x[0], Ex.Mul(x[1], x[2])), x => x[0] - x[1] * x[2], at.M, kappa, at.F);
        var r = Combine(x => Ex.Sub(x[0], Ex.Mul(x[1], x[2])), x => x[0] - x[1] * x[2], at.N, kappa, at.G);
        var negate = new Func<ExpressionNode[], ExpressionNode>(x => Ex.Neg(x[0]));
        var (a, b) = p.Value * p.Value + q.Value * q.Value >= q.Value * q.Value + r.Value * r.Value
            ? (q, Combine(negate, x => -x[0], p))
            : (r, Combine(negate, x => -x[0], q));
        var length = Combine(
            x => Ex.Fn("sqrt", Ex.Add(Ex.Add(Ex.Mul(x[2], Ex.Pow(x[0], 2)), Ex.Mul(Ex.Mul(Ex.Int(2), x[3]), Ex.Mul(x[0], x[1]))), Ex.Mul(x[4], Ex.Pow(x[1], 2)))),
            x => Math.Sqrt(x[2] * x[0] * x[0] + 2 * x[3] * x[0] * x[1] + x[4] * x[1] * x[1]),
            a, b, at.E, at.F, at.G);
        var scale = Math.Abs(a.Value) > 1e-12 * (Math.Abs(a.Value) + Math.Abs(b.Value)) ? Math.Sign(a.Value) : Math.Sign(b.Value);
        var sign = new PointValue(Ex.Int(scale), scale);
        var divide = new Func<ExpressionNode[], ExpressionNode>(x => Ex.Div(Ex.Mul(x[2], x[0]), x[1]));
        return (Combine(divide, x => x[2] * x[0] / x[1], a, length, sign), Combine(divide, x => x[2] * x[0] / x[1], b, length, sign));
    }
}
