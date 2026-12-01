using VoltaMathEngine.DifferentialEquations.Dynamics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Graphing.Analysis;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Graphing;

/// <summary>
/// <c>cobweb(g, x, x0, n)</c> on the 2D graph: the staircase (x0, 0) → (x0, g(x0)) → (g(x0), g(x0)) → … of the iteration, drawn with the diagonal y = x
/// and the graph of g over the range the iterates cover, so the fixed point appears where the graph meets the diagonal. Fixed points and the cycle the
/// iterates settle on are marked on the diagonal with their stability: a circle attracts (|multiplier| &lt; 1), a cross repels (&gt; 1), a diamond is
/// neutral (= 1) or undecided. For a polynomial map the points and multipliers are the exact ones of the map-cycle calculation; for any other map they
/// are the numerical limit of the iteration itself.
/// </summary>
public static class Cobweb2D
{
    public const string Shape = "Write it as cobweb(g, x, x0, n), for example cobweb(cos(x), x, 1, 40).";

    /// <summary>The most steps drawn at the Balanced detail level; a longer run is drawn to this many steps, since later steps overlap on the screen. Other levels scale it.</summary>
    public const int MaximumDrawnSteps = 2000;

    /// <summary>Points on the drawn graph of g at the Balanced detail level; other levels scale it.</summary>
    public const int GraphSamples = 400;

    /// <summary>A marked point of period <see cref="Period"/> on the diagonal at (X, X), with its stability word and the status of point and multiplier.</summary>
    internal sealed record CobwebMarker(double X, int Period, string Stability, string Status, ExpressionNode? ExactPoint, ExpressionNode? ExactMultiplier, double Multiplier);

    public static bool IsCobweb(string? text) => text?.TrimStart().StartsWith("cobweb(", StringComparison.OrdinalIgnoreCase) == true;

    public static OdeCurveResult TryBuild(string text, Graph2DDetailProfile? profile = null) => Build(text, profile).Result;

    internal static (OdeCurveResult Result, IReadOnlyList<CobwebMarker> Markers) Build(string text, Graph2DDetailProfile? profile = null)
    {
        profile ??= Graph2DDetailProfile.Balanced;
        var graphSamples = profile.ScaleCurve(GraphSamples);
        var parsed = new Parsing.MathExpressionParser().Parse(text);
        if (!parsed.IsSuccess || parsed.Expression is not FunctionExpression { Arguments.Length: 4 } call || call.Arguments[1] is not SymbolExpression variable)
            return (new(null, Shape, null), []);
        try
        {
            if (!NumericalMethods.NumericalOperations.TryConstant(call.Arguments[2], out var x0)) return (new(null, "The starting value must be a number. " + Shape, null), []);
            if (!Calculus.Ex.TryRational(call.Arguments[3], out var count) || !count.Denominator.IsOne || count.Numerator < 1) return (new(null, "The number of steps must be a positive whole number. " + Shape, null), []);
            var steps = (int)Math.Min((double)count.Numerator, profile.ScaleCurve(MaximumDrawnSteps));
            var run = GraphAnalysisOperations.RunCobweb(call.Arguments[0], variable.Name, x0, steps);
            var points = run.Iterates.Where(double.IsFinite).ToArray();
            var pen = new LinePen();

            // The staircase.
            var stair = new List<(double, double)> { (points[0], 0) };
            for (var k = 0; k + 1 < points.Length; k++) { stair.Add((points[k], points[k + 1])); stair.Add((points[k + 1], points[k + 1])); }
            pen.Stroke(stair);
            // The diagonal and the graph of g over the range of the iterates, widened a little.
            var lo = points.Min(); var hi = points.Max();
            var pad = Math.Max(0.5, 0.15 * (hi - lo));
            lo -= pad; hi += pad;
            pen.Line(lo, lo, hi, hi);
            if (Calculus.DoubleFunction.TryCompile(call.Arguments[0], variable.Name, out var g, out _))
                pen.Stroke(Enumerable.Range(0, graphSamples + 1).Select(i => lo + (hi - lo) * i / graphSamples).Select(px => (px, g(px))));

            var (markers, lines) = Markers(call.Arguments[0], variable.Name, run);
            var size = 0.015 * (hi - lo);
            foreach (var m in markers.Where(m => m.X >= lo && m.X <= hi))
            {
                if (m.Stability == "attracting") pen.Circle(m.X, m.X, size);
                else if (m.Stability == "repelling") pen.Cross(m.X, m.X, size);
                else pen.Diamond(m.X, m.X, size);
            }
            var outside = markers.Count(m => m.X < lo || m.X > hi);
            var note = run.Outcome switch
            {
                "fixedpoint" => $"Settles on the fixed point {Settled(markers, run.Limit[0]) ?? run.Limit[0].ToString("G10", System.Globalization.CultureInfo.InvariantCulture)}",
                "cycle" => $"Settles on a cycle of period {run.Limit.Count}",
                "diverges" => "The iterates diverge",
                _ => $"No fixed point or cycle within {steps} steps",
            } + $"; {points.Length - 1} steps drawn with the diagonal y = x and the graph of g; the iterates are numerical. "
              + "Marks on the diagonal: circle attracting, cross repelling, diamond neutral or undecided. "
              + string.Join(" ", lines)
              + (outside > 0 ? $" {outside} marked point{(outside == 1 ? " lies" : "s lie")} outside the drawn range." : "");
            return (new(pen.Samples, null, note.TrimEnd()), markers);
        }
        catch (GraphAnalysisRefusal stop) { return (new(null, $"{stop.Code}: {stop.Message}", null), []); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException or Calculus.Variations.VariationsStop)
        {
            return (new(null, ex.Message + " " + Shape, null), []);
        }
    }

    /// <summary>
    /// The fixed points and the settled cycle. A polynomial map gets every real fixed point, and every real cycle of the period the iterates settle on,
    /// from the exact map-cycle calculation, with exact multipliers and stability when it identifies them. Any other map gets the limit the iteration
    /// reached, with the multiplier from g′, labelled numerical.
    /// </summary>
    private static (IReadOnlyList<CobwebMarker> Markers, IReadOnlyList<string> Notes) Markers(ExpressionNode g, string x, GraphAnalysisOperations.CobwebRun run)
    {
        var markers = new List<CobwebMarker>();
        var notes = new List<string>();
        if (Polynomial(g, x) is { } f)
        {
            var periods = new List<int> { 1 };
            if (run.Outcome == "cycle" && run.Limit.Count > 1)
            {
                if (run.Limit.Count <= MapDynamics.MaximumPeriod) periods.Add(run.Limit.Count);
                else notes.Add($"The settled cycle has period {run.Limit.Count}, beyond the exact map-cycle calculation's limit of {MapDynamics.MaximumPeriod}, so it is not marked.");
            }
            foreach (var period in periods)
            {
                var cycles = MapDynamics.Cycles(f, x, period);
                foreach (var cycle in cycles.Cycles)
                {
                    var status = cycle.Status == Calculus.Amp.AmpStatus.Exact ? "exact" : "numerical";
                    var word = Word(cycle.Stability);
                    for (var i = 0; i < cycle.Approximations.Length; i++)
                        markers.Add(new(cycle.Approximations[i], period, word, status, cycle.Points[i], cycle.ExactMultiplier, cycle.Multiplier));
                    var multiplier = cycle.ExactMultiplier is { } m ? ReadableMathFormatter.Format(m) : cycle.Multiplier.ToString("G10", System.Globalization.CultureInfo.InvariantCulture);
                    notes.Add($"{(period == 1 ? "Fixed point" : $"Cycle of period {period}")} {string.Join(", ", cycle.Points.Select(ReadableMathFormatter.Format))}: multiplier {multiplier}, {word} ({status}).");
                }
                if (cycles.Cycles.Length == 0)
                    notes.Add(period == 1 ? $"No real fixed point{(cycles.Complete ? "" : " was found")}{(cycles.Detail.Length > 0 ? $" ({cycles.Detail})" : "")}." : $"No real cycle of least period {period} is marked{(cycles.Detail.Length > 0 ? $": {cycles.Detail}" : "")}.");
                else if (!cycles.Complete) notes.Add($"The list of period-{period} points is not proven complete: {cycles.Detail}.");
            }
            return (markers, notes);
        }
        if (run.Outcome is "fixedpoint" or "cycle")
        {
            var word = run.Multiplier is not { } value ? "undecided" : Math.Abs(Math.Abs(value) - 1) <= 1e-9 ? "undecided" : Math.Abs(value) < 1 ? "attracting" : "repelling";
            foreach (var point in run.Limit) markers.Add(new(point, run.Limit.Count, word, "numerical", null, null, run.Multiplier ?? double.NaN));
            notes.Add($"The {(run.Limit.Count == 1 ? "fixed point" : $"cycle of period {run.Limit.Count}")} is the numerical limit of the iteration; multiplier {(run.Multiplier is { } m ? m.ToString("G10", System.Globalization.CultureInfo.InvariantCulture) : "unknown")}, {word}{(word == "undecided" && run.Multiplier is not null ? " (|multiplier| is 1 within 1e-9, which floating point cannot decide)" : "")} (numerical).");
        }
        return (markers, notes);
    }

    /// <summary>The exact fixed point the iteration settled on, when the exact calculation has one within 1e-6 of the numerical limit.</summary>
    private static string? Settled(IReadOnlyList<CobwebMarker> markers, double limit)
        => markers.Where(m => m.Period == 1 && m.ExactPoint is not null && Math.Abs(m.X - limit) <= 1e-6 * Math.Max(1, Math.Abs(limit))).MinBy(m => Math.Abs(m.X - limit)) is { } match
            ? $"{ReadableMathFormatter.Format(match.ExactPoint!)} (exact)" : null;

    private static string Word(CycleStability stability) => stability switch
    {
        CycleStability.Stable => "attracting",
        CycleStability.Unstable => "repelling",
        CycleStability.Marginal => "neutral",
        _ => "undecided",
    };

    private static SparsePolynomial? Polynomial(ExpressionNode g, string x)
    {
        string source;
        try { source = ExpressionSourceSerializer.Serialize(g); }
        catch (NotSupportedException) { return null; }
        if (!PolynomialVectorField.TryParsePolynomial(source, out var parsed)) return null;
        return parsed.Terms.Keys.SelectMany(static m => m.Exponents.Keys).Any(v => !v.Equals(x, StringComparison.OrdinalIgnoreCase)) ? null : parsed;
    }
}
