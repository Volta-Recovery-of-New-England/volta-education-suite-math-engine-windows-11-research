using VoltaMathEngine.Graphing.Analysis;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Graphing;

/// <summary>
/// Pictures of derivatives that are not classical, on the 2D graph:
/// <list type="bullet">
/// <item><c>fracview(f, x, α)</c> or <c>fracview(f, x, α, vector(a, b))</c>: f, f′ and the Riemann–Liouville and Caputo derivatives of order α with
/// lower terminal 0, each labelled, with the lower terminal marked;</item>
/// <item><c>weakdiff(u, x, a, b)</c>: u and its weak derivative on (a, b), each crease of u marked, and a test-function check of the weak identity at
/// every crease; where u jumps, the point mass J·δ(x − c) of the distributional derivative is drawn as an arrow of height J;</item>
/// <item><c>weakview(u, x, t, c, vector(xmin, xmax), vector(tmin, tmax))</c>: a solution u(x, t) of u_t + c u_x = 0 in the weak sense, drawn in the
/// (x, t) plane as its creases (marked) and the characteristics x − c t = constant, with the exact verdict and a test-function check.</item>
/// </list>
/// </summary>
public static class NonclassicalViews2D
{
    public const string FractionalShape = "Write it as fracview(f, x, α) or fracview(f, x, α, vector(a, b)), for example fracview(x, x, 1/2).";
    public const string WeakShape = "Write it as weakdiff(u, x, a, b), for example weakdiff(abs(x), x, -1, 1).";
    public const string TransportShape = "Write it as weakview(u, x, t, c, vector(xmin, xmax), vector(tmin, tmax)), for example weakview(abs(t - x), x, t, 1, vector(-2, 2), vector(0, 2)).";

    public static bool IsView(string? text)
    {
        var trimmed = text?.TrimStart();
        if (trimmed is null) return false;
        if (trimmed.StartsWith("weakview(", StringComparison.OrdinalIgnoreCase)) return true;
        if (!trimmed.StartsWith("fracview(", StringComparison.OrdinalIgnoreCase) && !trimmed.StartsWith("weakdiff(", StringComparison.OrdinalIgnoreCase)) return false;
        var parsed = new Parsing.MathExpressionParser().Parse(trimmed);
        if (!parsed.IsSuccess || parsed.Expression is not FunctionExpression call) return false;
        // fracview with three arguments is drawn over the default range, and with a range vector as the fourth; weakdiff always has its interval.
        return call.Name.Equals("weakdiff", StringComparison.OrdinalIgnoreCase) ? call.Arguments.Length == 4
            : call.Arguments.Length == 3 || call.Arguments.Length == 4 && call.Arguments[3] is FunctionExpression { Name: "vector", Arguments.Length: 2 };
    }

    public static OdeCurveResult TryBuild(string text, Graph2DDetailProfile? profile = null)
    {
        var detail = profile ?? Graph2DDetailProfile.Balanced;
        var parsed = new Parsing.MathExpressionParser().Parse(text);
        if (!parsed.IsSuccess || parsed.Expression is not FunctionExpression call) return new(null, "The call could not be read. " + FractionalShape, null);
        try
        {
            return call.Name.ToLowerInvariant() switch
            {
                "fracview" => Fractional(call, detail),
                "weakdiff" => Weak(call, detail),
                "weakview" => Transport(call, detail),
                _ => new(null, FractionalShape, null),
            };
        }
        catch (GraphAnalysisRefusal stop) { return new(null, $"{stop.Code}: {stop.Message}", null); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return new(null, ex.Message, null);
        }
    }

    private static SymbolicResult Provider(FunctionExpression call)
        => ProviderCalls.TryEvaluate(call, new SymbolicContext(AssumptionContext.Empty)) ?? SymbolicResult.Failed("no provider answered " + call.Name, call.Name);

    private static string StatusOf(SymbolicResult result)
        => result.Notes?.FirstOrDefault(static n => n is not null && n.StartsWith("Status:", StringComparison.Ordinal)) is { } status ? status.TrimEnd('.') : "Status: unresolved";

    private static (double From, double To)? Range(ExpressionNode node)
        => node is FunctionExpression { Name: "vector", Arguments.Length: 2 } v
           && NumericalMethods.NumericalOperations.TryConstant(v.Arguments[0], out var a) && NumericalMethods.NumericalOperations.TryConstant(v.Arguments[1], out var b) && a < b
            ? (a, b) : null;

    /// <summary>f, f′, the Riemann–Liouville and the Caputo derivatives of order α, all with lower terminal 0, over [a, b] ∩ [0, ∞).</summary>
    private static OdeCurveResult Fractional(FunctionExpression call, Graph2DDetailProfile detail)
    {
        if (call.Arguments.Length is not (3 or 4) || call.Arguments[1] is not SymbolExpression variable) return new(null, FractionalShape, null);
        double from = 0, to = 4;
        if (call.Arguments.Length == 4)
        {
            if (Range(call.Arguments[3]) is not { } range) return new(null, "The range must be vector(a, b) with a < b. " + FractionalShape, null);
            (from, to) = range;
        }
        if (to <= 0) return new(null, "The fractional derivatives have lower terminal 0 and are defined for x > 0, so the range must reach past 0. " + FractionalShape, null);
        from = Math.Max(from, 0);
        var result = Provider((FunctionExpression)Calculus.Ex.Fn("fracview", call.Arguments[0], call.Arguments[1], call.Arguments[2]));
        if (!result.IsSuccess || result.Expression is not FunctionExpression { Name: "vector", Arguments.Length: 3 } parts) return new(null, result.Diagnostic ?? "The fractional derivatives were not found.", null);
        var f = call.Arguments[0]; var x = variable.Name;
        var n = Math.Max(16, detail.CurveSamples * 2 / 3);
        var samples = new List<GraphPathSample>();
        var curves = new[] { f, GraphAnalysisOperations.Derivative(f, x), parts.Arguments[0], parts.Arguments[1] };
        foreach (var curve in curves)
            DerivativeGraph2D.AddCurve(samples, curve, x, GraphAnalysisOperations.FunctionBreaks(curve, x).Breaks, from, to, n, open: (from == 0, false));
        // The lower terminal: a dashed vertical line at x = 0 when it is in view.
        if (from == 0) VerticalDashes(samples, 0, curves, x, from, to);
        var alpha = DerivativeGraph2D.Show(call.Arguments[2]);
        var notes = new List<string>
        {
            $"Curves in order: f; f′; the Riemann–Liouville derivative D^{alpha} f = {DerivativeGraph2D.Show(parts.Arguments[0])}; the Caputo derivative ᶜD^{alpha} f = {DerivativeGraph2D.Show(parts.Arguments[1])}",
            $"Lower terminal 0 (dashed line): each value at x depends on f over the memory interval [0, x]",
            $"Riemann–Liouville minus Caputo = {DerivativeGraph2D.Show(parts.Arguments[2])}, the initial-value terms from f and its derivatives at 0",
            StatusOf(result),
        };
        notes.AddRange((result.Notes ?? []).Where(static n => n is not null && (n.StartsWith("Grünwald", StringComparison.Ordinal) || n.StartsWith("provider-missing:", StringComparison.Ordinal)))!);
        return new(samples, null, string.Join(". ", notes.Select(static s => s.TrimEnd('.'))) + ".");
    }

    private static void VerticalDashes(List<GraphPathSample> samples, double at, IEnumerable<ExpressionNode> curves, string x, double from, double to)
    {
        // Span the drawn curves' heights at a quarter of the range, so the line is visible without stretching the view.
        double lo = double.PositiveInfinity, hi = double.NegativeInfinity;
        foreach (var curve in curves)
            if (Calculus.DoubleFunction.TryCompile(curve, x, out var g, out _))
                for (var i = 1; i <= 16; i++) { var y = g(from + (to - from) * i / 16); if (double.IsFinite(y)) { lo = Math.Min(lo, y); hi = Math.Max(hi, y); } }
        if (!double.IsFinite(lo)) (lo, hi) = (-1, 1);
        if (hi - lo < 1e-9) (lo, hi) = (lo - 1, hi + 1);
        const int dashes = 20;
        var step = (hi - lo) / dashes;
        for (var i = 0; i < dashes; i++)
        {
            samples.Add(new(samples.Count, new GraphCoordinate(at, lo + i * step), IsSegmentBreak: true));
            samples.Add(new(samples.Count, new GraphCoordinate(at, lo + (i + 0.5) * step)));
        }
    }

    /// <summary>u and its weak derivative on (a, b), creases marked, the weak identity checked with a bump at each crease; a jump of u drawn as a δ.</summary>
    private static OdeCurveResult Weak(FunctionExpression call, Graph2DDetailProfile detail)
    {
        if (call.Arguments.Length != 4 || call.Arguments[1] is not SymbolExpression variable
            || !NumericalMethods.NumericalOperations.TryConstant(call.Arguments[2], out var from) || !NumericalMethods.NumericalOperations.TryConstant(call.Arguments[3], out var to) || !(from < to))
            return new(null, WeakShape, null);
        var u = call.Arguments[0]; var x = variable.Name;
        var n = Math.Max(16, detail.CurveSamples * 2 / 3);
        var mark = (to - from) / 150;
        var result = Provider(call);
        var du = GraphAnalysisOperations.PiecewiseDerivative(u, x);
        var (uBreaks, uComplete) = GraphAnalysisOperations.FunctionBreaks(u, x);
        var (duBreaks, duComplete) = GraphAnalysisOperations.FunctionBreaks(du, x);
        var samples = new List<GraphPathSample>();
        DerivativeGraph2D.AddCurve(samples, u, x, uBreaks, from, to, n);
        DerivativeGraph2D.AddCurve(samples, du, x, duBreaks, from, to, n);
        var notes = new List<string> { $"Curves in order: u = {DerivativeGraph2D.Show(u)}; its derivative u′ = {DerivativeGraph2D.Show(du)} on each piece, never joined across a break" };
        if (!Calculus.DoubleFunction.TryCompile(u, x, out var uf, out _) || !Calculus.DoubleFunction.TryCompile(du, x, out var duf, out _))
            return new(samples, null, string.Join(". ", notes) + ". The check needs u in floating point, which failed.");

        var inside = duBreaks.Concat(uBreaks).Where(b => b.At > from && b.At < to).DistinctBy(static b => Math.Round(b.At, 12)).OrderBy(static b => b.At).ToList();
        var worst = 0.0;
        foreach (var point in inside)
        {
            var c = point.At;
            if (uBreaks.FirstOrDefault(b => Math.Abs(b.At - c) < 1e-12) is { Kind: "jump" or "removable" or "infinite" or "endpoint" or "oscillatory" or "unresolved" or "undefined" } uBreak)
            {
                if (uBreak.Kind == "jump" && GraphAnalysisOperations.JumpWeight(u, x, uBreak.Point) is { } jump
                    && NumericalMethods.NumericalOperations.TryConstant(jump.Left, out var left) && NumericalMethods.NumericalOperations.TryConstant(jump.Right, out var right))
                {
                    DerivativeGraph2D.Circle(samples, c, left, mark);
                    DerivativeGraph2D.Circle(samples, c, right, mark);
                    DerivativeGraph2D.Arrow(samples, c, right - left, mark);
                    notes.Add($"u jumps at x = {DerivativeGraph2D.Show(uBreak.Point)} from {DerivativeGraph2D.Show(jump.Left)} to {DerivativeGraph2D.Show(jump.Right)}, so the weak derivative is not a function: the distributional derivative is u′ plus {DerivativeGraph2D.Show(jump.Weight)}·δ(x − {DerivativeGraph2D.Show(uBreak.Point)}), drawn as an arrow of height {DerivativeGraph2D.Show(jump.Weight)}, exact");
                }
                else notes.Add($"u has a {uBreak.Kind} break at x = {DerivativeGraph2D.Show(uBreak.Point)}; no weak derivative is claimed across it");
                continue;
            }
            // A crease: u continuous, u′ breaks. Mark it on u with a diamond and on u′ with open circles at the one-sided limits when they exist.
            var y = uf(c);
            if (double.IsFinite(y)) DerivativeGraph2D.Diamond(samples, c, y, mark);
            if (point.Kind == "jump" && GraphAnalysisOperations.JumpWeight(du, x, point.Point) is { } kink
                && NumericalMethods.NumericalOperations.TryConstant(kink.Left, out var l) && NumericalMethods.NumericalOperations.TryConstant(kink.Right, out var r))
            {
                DerivativeGraph2D.Circle(samples, c, l, mark);
                DerivativeGraph2D.Circle(samples, c, r, mark);
            }
            var rho = Math.Min(Math.Min(c - from, to - c), inside.Where(b => b.At != c).Select(b => Math.Abs(b.At - c)).DefaultIfEmpty(double.PositiveInfinity).Min()) * 0.9;
            var residual = GraphAnalysisOperations.WeakResidual1D(uf, duf, c, rho);
            worst = Math.Max(worst, residual);
            notes.Add($"Crease at x = {DerivativeGraph2D.Show(point.Point)} (diamond): u is continuous and u′ {(point.Kind == "jump" ? "jumps" : "breaks")} there; with the bump φ = (1 − ((x − c)/ρ)²)³, ρ = {rho:G4}, ∫u φ′ + ∫u′ φ = {residual:G3} relative to ∫|u φ′|");
        }
        var checkedCreases = inside.Count(b => !uBreaks.Any(ub => Math.Abs(ub.At - b.At) < 1e-12));
        var broken = inside.Count - checkedCreases;
        string verdict;
        if (broken > 0) verdict = "u is not continuous on (a, b), so it has no weak derivative that is a function; only the distributional derivative exists";
        else if (checkedCreases == 0) verdict = "u has no crease inside (a, b), so the weak derivative is the classical one";
        else verdict = worst <= 1e-10 ? "numerical: the weak identity holds at every crease to quadrature accuracy, which is evidence and not a proof"
            : worst <= 1e-4 ? $"{GraphAnalysisCodes.WeakCheckInconclusive}: the residual {worst:G3} is above quadrature accuracy but too small to rule the identity out"
            : $"the weak identity fails (residual {worst:G3})";
        notes.Add(verdict);
        notes.Add(result.IsSuccess ? $"weakdiff: {StatusOf(result)}" : $"weakdiff refused: {result.Diagnostic}");
        if (!uComplete || !duComplete) notes.Add("The search for breaks was not complete, so a crease may be missing");
        return new(samples, null, string.Join(". ", notes.Select(static s => s.TrimEnd('.'))) + ".");
    }

    /// <summary>weakview: creases and characteristics of u(x, t) for u_t + c u_x = 0 in the (x, t) plane, with the exact verdict and a bump check.</summary>
    private static OdeCurveResult Transport(FunctionExpression call, Graph2DDetailProfile detail)
    {
        if (call.Arguments.Length != 6 || call.Arguments[1] is not SymbolExpression xs || call.Arguments[2] is not SymbolExpression ts
            || !NumericalMethods.NumericalOperations.TryConstant(call.Arguments[3], out var c) || Range(call.Arguments[4]) is not { } xr || Range(call.Arguments[5]) is not { } tr)
            return new(null, TransportShape, null);
        var u = call.Arguments[0]; string x = xs.Name, t = ts.Name;
        var (verdict, residual, creases, reasons) = GraphAnalysisOperations.TransportWeak(u, x, t, call.Arguments[3]);
        var samples = new List<GraphPathSample>();
        var mark = Math.Max(xr.To - xr.From, tr.To - tr.From) / 150;
        var notes = new List<string> { $"The (x, t) plane, x across and t up, for u = {DerivativeGraph2D.Show(u)} and u_t + {DerivativeGraph2D.Show(call.Arguments[3])}·u_x = 0" };

        // Characteristics x − c t = k, thin lines first, at the profile's grid spacing.
        var count = Math.Clamp(detail.GridResolution / 4, 8, 64);
        for (var i = 0; i <= count; i++)
        {
            var k = xr.From - Math.Max(0, c) * (tr.To - tr.From) - Math.Abs(c) * Math.Abs(tr.From) + (xr.To - xr.From + Math.Abs(c) * (tr.To - tr.From) * 2) * i / count;
            if (Clip(1, -c, -k, xr, tr) is { } segment) Segment(samples, segment);
        }
        notes.Add($"Thin lines: the characteristics x − {DerivativeGraph2D.Show(call.Arguments[3])}·t = constant, along which a solution is constant");

        foreach (var crease in creases)
        {
            if (!crease.Linear) { notes.Add($"The crease {DerivativeGraph2D.Show(crease.W)} = 0 is not a straight line and is not drawn (unresolved)"); continue; }
            if (Clip(crease.A, crease.B, crease.C0, xr, tr) is not { } segment) { notes.Add($"The crease {DerivativeGraph2D.Show(crease.W)} = 0 does not meet the window"); continue; }
            Segment(samples, segment);
            DerivativeGraph2D.Diamond(samples, segment.X0, segment.T0, mark);
            DerivativeGraph2D.Diamond(samples, segment.X1, segment.T1, mark);
            notes.Add($"Crease {DerivativeGraph2D.Show(crease.W)} = 0 (diamonds at its ends): u {(crease.Jump ? "jumps" : "is continuous but not differentiable")} across it, exact");
        }

        notes.Add(verdict switch
        {
            "weak" => "Weak solution, exact: u_t + c u_x simplifies to 0 away from the creases, u is continuous across every |w| crease, and every jump runs along a characteristic (Rankine–Hugoniot)",
            "not-weak" => "Not a weak solution, exact: " + string.Join("; ", reasons),
            _ => "unresolved: " + string.Join("; ", reasons),
        });

        // Test-function check: a bump on the first drawn crease, or at the window centre.
        if (Calculus.DoubleFunction.TryCompile2(u, x, t, out var uf))
        {
            var centre = creases.FirstOrDefault(static k => k.Linear) is { } first && Clip(first.A, first.B, first.C0, xr, tr) is { } s
                ? ((s.X0 + s.X1) / 2, (s.T0 + s.T1) / 2) : ((xr.From + xr.To) / 2, (tr.From + tr.To) / 2);
            var rho = 0.4 * Math.Min(xr.To - xr.From, tr.To - tr.From);
            var n = Math.Clamp(detail.GridResolution * 2, 64, 512);
            var r = GraphAnalysisOperations.WeakResidualTransport(uf, c, centre.Item1, centre.Item2, rho, n);
            notes.Add(r <= 1e-6 ? $"Test-function check: ∫∫ u (φ_t + c φ_x) = {r:G3} relative to ∫∫ |u (φ_t + c φ_x)| for a bump of radius {rho:G3} at ({centre.Item1:G4}, {centre.Item2:G4}), numerical"
                : r <= 1e-2 ? $"{GraphAnalysisCodes.WeakCheckInconclusive}: the test-function residual {r:G3} at ({centre.Item1:G4}, {centre.Item2:G4}) neither confirms nor rules out the weak identity on a {2 * n}-cell grid"
                : $"Test-function check fails: residual {r:G3} at ({centre.Item1:G4}, {centre.Item2:G4}), numerical");
        }
        _ = residual;
        return new(samples, null, string.Join(". ", notes.Select(static s => s.TrimEnd('.'))) + ".");
    }

    private readonly record struct Piece(double X0, double T0, double X1, double T1);

    private static void Segment(List<GraphPathSample> samples, Piece piece)
    {
        samples.Add(new(samples.Count, new GraphCoordinate(piece.X0, piece.T0), IsSegmentBreak: true));
        samples.Add(new(samples.Count, new GraphCoordinate(piece.X1, piece.T1)));
    }

    /// <summary>The part of the line a·x + b·t + c0 = 0 inside the window, or null when it misses it.</summary>
    private static Piece? Clip(double a, double b, double c0, (double From, double To) xr, (double From, double To) tr)
    {
        var points = new List<(double X, double T)>();
        if (b != 0)
            foreach (var px in new[] { xr.From, xr.To }) { var pt = -(a * px + c0) / b; if (pt >= tr.From - 1e-12 && pt <= tr.To + 1e-12) points.Add((px, pt)); }
        if (a != 0)
            foreach (var pt in new[] { tr.From, tr.To }) { var px = -(b * pt + c0) / a; if (px >= xr.From - 1e-12 && px <= xr.To + 1e-12) points.Add((px, pt)); }
        var distinct = points.DistinctBy(static p => (Math.Round(p.X, 10), Math.Round(p.T, 10))).ToList();
        if (distinct.Count < 2) return null;
        var first = distinct[0];
        var last = distinct.MaxBy(p => (p.X - first.X) * (p.X - first.X) + (p.T - first.T) * (p.T - first.T));
        return new(first.X, first.T, last.X, last.T);
    }
}
