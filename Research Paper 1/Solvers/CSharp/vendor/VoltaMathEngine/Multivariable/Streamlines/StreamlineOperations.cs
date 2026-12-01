using System.Collections.Immutable;
using System.Globalization;
using System.Text;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Multivariable.Streamlines;

/// <summary>
/// Calculator calls for streamlines, stream tubes and integral curves of steady fields written vector(f1, f2) in x and y or vector(f1, f2, f3) in
/// x, y and z. Points and vectors are vector(...) of real numbers. Every traced result is numerical (adaptive Dormand-Prince 5(4), relative
/// tolerance 1e-6 and absolute 1e-9 unless stated) and says why each line stopped.
/// </summary>
internal static class StreamlineOperations
{
    internal const string LineName = "streamline";
    internal const string LengthName = "streamline-arclength";
    internal const string StopName = "streamline-stops";
    internal const string BoxName = "streamline-box";
    internal const string RakeName = "streamline-rake";
    internal const string GridName = "streamline-grid";
    internal const string PlaneName = "streamline-plane";
    internal const string EvenName = "streamline-even";
    internal const string TubeName = "stream-tube";
    internal const string RibbonName = "stream-ribbon";
    internal const string ColorName = "streamline-scalars";
    internal const string CheckName = "streamline-check";
    internal const string HandoffName = "streamline-handoff";

    /// <summary>The most lines one call traces from a seed set.</summary>
    internal const int CallSeedCap = 64;

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (LineName, "A streamline of a steady field from a seed, followed in pseudo-time for time T; d = 1 forward (default), −1 backward, 0 both: streamline(F, p, T) or streamline(F, p, T, d)", (e, _) => Guard(e, LineName, "streamline", 3, 4, c => Single(c, LineParametrization.PseudoTime).Text)),
        (LengthName, "A streamline followed by arclength for length L, dx/ds = v/|v|; d = 1 forward, −1 backward, 0 both: streamlen(F, p, L) or streamlen(F, p, L, d)", (e, _) => Guard(e, LengthName, "streamlen", 3, 4, c => Single(c, LineParametrization.Arclength).Text)),
        (StopName, "A streamline with a chosen speed threshold for the equilibrium stop and a chosen return tolerance for the closed-orbit stop: streamstop(F, p, T, eps, tol)", (e, _) => Guard(e, StopName, "streamstop", 5, 5, c => Stops(c).Text)),
        (BoxName, "A streamline that stops where it leaves a box: streambox(F, p, T, xmin, xmax, ymin, ymax) or with zmin, zmax for a spatial field", (e, _) => Guard(e, BoxName, "streambox", 7, 9, c => Box(c).Text)),
        (RakeName, "Streamlines from n seeds evenly spaced on the segment from p to q, ends included: streamrake(F, p, q, n, T)", (e, _) => Guard(e, RakeName, "streamrake", 5, 5, c => Rake(c).Text)),
        (GridName, "Streamlines from an n by n (by n) grid of seeds over a box, which also bounds the lines: streamgrid(F, xmin, xmax, ymin, ymax, n, T) or with zmin, zmax", (e, _) => Guard(e, GridName, "streamgrid", 7, 9, c => Grid(c).Text)),
        (PlaneName, "Streamlines from an n by n lattice of seeds on the parallelogram origin + s·a + t·b, s and t in [0, 1]: streamplane(F, origin, a, b, n, T)", (e, _) => Guard(e, PlaneName, "streamplane", 6, 6, c => Plane(c).Text)),
        (EvenName, "Evenly spaced streamlines of a planar field in a box with separation d and test distance r·d (r = 0.5 unless given), with the smallest spacing measured: streameven(F, xmin, xmax, ymin, ymax, d) or streameven(F, xmin, xmax, ymin, ymax, d, r)", (e, _) => Guard(e, EvenName, "streameven", 6, 7, Even)),
        (TubeName, "A stream tube from the circle of radius r about c normal to the flow, followed for time T, with the flux through each cross-section checked: streamtube(F, c, r, T)", (e, _) => Guard(e, TubeName, "streamtube", 4, 4, c => Tube(c).Text)),
        (RibbonName, "A stream ribbon from the segment p to p + w followed for time T, with its measured twist beside ½ (curl v)·v̂: streamribbon(F, p, w, T)", (e, _) => Guard(e, RibbonName, "streamribbon", 4, 4, c => Ribbon(c).Text)),
        (ColorName, "The speed, divergence and curl along a streamline with their ranges, from the field's own derivatives: streamcolor(F, p, T)", (e, _) => Guard(e, ColorName, "streamcolor", 3, 3, Color)),
        (CheckName, "Checks that a streamline keeps a first integral H, or the stream function of a planar divergence-free field: streamcheck(F, p, T, H) or streamcheck(F, p, T)", (e, _) => Guard(e, CheckName, "streamcheck", 3, 4, Check)),
        (HandoffName, "The handoff record of a streamline for the 2D or 3D graph, as JSON with its status, stop reason and tolerances: streamhandoff(F, p, T)", (e, _) => Guard(e, HandoffName, "streamhandoff", 3, 3, Handoff)),
    ];

    private static SymbolicResult Guard(ExpressionNode expression, string operation, string call, int minimum, int maximum, Func<FunctionExpression, string> handler)
    {
        if (expression is not FunctionExpression f || f.Name != call || f.Arguments.Length < minimum || f.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {call} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} to {maximum}")} arguments.", operation);
        try { return SymbolicResult.Evaluated(LiteralExpression.Text(handler(f)), operation); }
        catch (Refusal stop) { return SymbolicResult.Failed(stop.Message, operation); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    private sealed class Refusal(string message) : Exception(message);

    /// <summary>The lines one call traced, unthinned, with the text the calculator shows for them.</summary>
    internal sealed record TracedLines(StreamField Field, IReadOnlyList<FieldLine> Lines, string Text);

    /// <summary>The surface one call built, with the text the calculator shows for it.</summary>
    internal sealed record TracedSurface(StreamField Field, StreamSurface Surface, string Text);

    private static readonly Dictionary<string, (int Minimum, int Maximum, Func<FunctionExpression, TracedLines> Build)> LineCalls = new(StringComparer.OrdinalIgnoreCase)
    {
        ["streamline"] = (3, 4, c => Single(c, LineParametrization.PseudoTime)),
        ["streamlen"] = (3, 4, c => Single(c, LineParametrization.Arclength)),
        ["streamstop"] = (5, 5, Stops),
        ["streambox"] = (7, 9, Box),
        ["streamrake"] = (5, 5, Rake),
        ["streamgrid"] = (7, 9, Grid),
        ["streamplane"] = (6, 6, Plane),
    };

    private static readonly Dictionary<string, (int Minimum, int Maximum, Func<FunctionExpression, TracedSurface> Build)> SurfaceCalls = new(StringComparer.OrdinalIgnoreCase)
    {
        ["streamtube"] = (4, 4, Tube),
        ["streamribbon"] = (4, 4, Ribbon),
    };

    internal static bool IsLineCall(string name) => LineCalls.ContainsKey(name);

    internal static bool IsSurfaceCall(string name) => SurfaceCalls.ContainsKey(name);

    /// <summary>Traces a line call for a graph exactly as the calculator call does; a refusal comes back as the calculator's message.</summary>
    internal static (TracedLines? Result, string? Error) TraceLines(FunctionExpression call) => Run(call, LineCalls);

    /// <summary>Builds a tube or ribbon call for a graph exactly as the calculator call does; a refusal comes back as the calculator's message.</summary>
    internal static (TracedSurface? Result, string? Error) BuildSurface(FunctionExpression call) => Run(call, SurfaceCalls);

    private static (T? Result, string? Error) Run<T>(FunctionExpression call, Dictionary<string, (int Minimum, int Maximum, Func<FunctionExpression, T> Build)> calls) where T : class
    {
        if (!calls.TryGetValue(call.Name, out var entry)) return (null, $"{call.Name} is not a streamline call.");
        if (call.Arguments.Length < entry.Minimum || call.Arguments.Length > entry.Maximum)
            return (null, $"{call.Name} takes {(entry.Minimum == entry.Maximum ? entry.Minimum.ToString(CultureInfo.InvariantCulture) : $"{entry.Minimum} to {entry.Maximum}")} arguments.");
        try { return (entry.Build(call), null); }
        catch (Refusal stop) { return (null, stop.Message); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return (null, $"refused: {ex.Message}");
        }
    }

    // ---- arguments --------------------------------------------------------------------------------------------------------------------------------

    private static StreamField Field(ExpressionNode node)
    {
        var created = StreamField.Parse(node);
        return created.Field ?? throw new Refusal(created.Diagnostic!);
    }

    private static double Number(ExpressionNode node, string what)
    {
        var result = new NumericalEvaluator().Evaluate(node);
        var value = result.IsSuccess && result.Value!.Kind != NumericKind.Complex ? result.Value.ToDouble() : double.NaN;
        return double.IsFinite(value) ? value : throw new Refusal($"{StreamlineStatus.Seed}: the {what} must be a real number.");
    }

    private static double[] Point(ExpressionNode node, int dimension, string what)
    {
        if (node is not FunctionExpression { Name: "vector" } vector || vector.Arguments.Length != dimension)
            throw new Refusal($"{StreamlineStatus.Seed}: the {what} must be vector(...) with {dimension} real coordinates, one for each component of the field.");
        return [.. vector.Arguments.Select(a => Number(a, what))];
    }

    private static int Count(ExpressionNode node, int maximum)
    {
        var value = Number(node, "count");
        if (value != Math.Floor(value) || value < 1 || value > maximum) throw new Refusal($"{StreamlineStatus.Seed}: the count must be a whole number from 1 to {maximum}.");
        return (int)value;
    }

    private static SeedDirection Direction(ExpressionNode node)
        => Number(node, "direction") switch
        {
            1 => SeedDirection.Forward,
            -1 => SeedDirection.Backward,
            0 => SeedDirection.Both,
            _ => throw new Refusal($"{StreamlineStatus.Seed}: the direction is 1 (forward), −1 (backward) or 0 (both)."),
        };

    private static FieldBox BoxFrom(FunctionExpression call, int first, int dimension)
    {
        var bounds = new double[2 * dimension];
        for (var i = 0; i < bounds.Length; i++) bounds[i] = Number(call.Arguments[first + i], "box bound");
        var box = FieldBox.Of(bounds);
        return box.IsValid ? box : throw new Refusal($"{StreamlineStatus.Seed}: each lower bound of the box must be below its upper bound.");
    }

    private static FieldLine TraceOrRefuse(StreamField field, StreamSeed seed, StopRules? rules = null)
    {
        var line = StreamlineTracer.Trace(field, seed, rules);
        return StreamlineStatus.IsRefusal(line.Status) ? throw new Refusal(line.Diagnostic!) : line;
    }

    // ---- calls ------------------------------------------------------------------------------------------------------------------------------------

    private static TracedLines Single(FunctionExpression call, LineParametrization parametrization)
    {
        var field = Field(call.Arguments[0]);
        var seed = Point(call.Arguments[1], field.Dimension, "seed");
        var budget = Number(call.Arguments[2], parametrization == LineParametrization.Arclength ? "length" : "time");
        var direction = call.Arguments.Length == 4 ? Direction(call.Arguments[3]) : SeedDirection.Forward;
        var line = TraceOrRefuse(field, new([.. seed], direction, parametrization, budget));
        return new(field, [line], Describe(field, line, budget));
    }

    private static TracedLines Stops(FunctionExpression call)
    {
        var field = Field(call.Arguments[0]);
        var seed = Point(call.Arguments[1], field.Dimension, "seed");
        var budget = Number(call.Arguments[2], "time");
        var eps = Number(call.Arguments[3], "speed threshold");
        var tol = Number(call.Arguments[4], "return tolerance");
        if (!(eps > 0) || !(tol > 0)) throw new Refusal($"{StreamlineStatus.Seed}: the speed threshold and the return tolerance must be positive.");
        var line = TraceOrRefuse(field, new([.. seed], SeedDirection.Forward, LineParametrization.PseudoTime, budget), new StopRules(eps, tol));
        return new(field, [line], Describe(field, line, budget));
    }

    private static TracedLines Box(FunctionExpression call)
    {
        var field = Field(call.Arguments[0]);
        if (call.Arguments.Length != 3 + 2 * field.Dimension) throw new Refusal($"{StreamlineStatus.Seed}: a {field.Dimension}-component field needs {2 * field.Dimension} box bounds.");
        var seed = Point(call.Arguments[1], field.Dimension, "seed");
        var budget = Number(call.Arguments[2], "time");
        var box = BoxFrom(call, 3, field.Dimension);
        var line = TraceOrRefuse(field, new([.. seed], SeedDirection.Forward, LineParametrization.PseudoTime, budget), new StopRules(Domain: box));
        return new(field, [line], Describe(field, line, budget));
    }

    private static TracedLines Rake(FunctionExpression call)
    {
        var field = Field(call.Arguments[0]);
        var p = Point(call.Arguments[1], field.Dimension, "start of the rake");
        var q = Point(call.Arguments[2], field.Dimension, "end of the rake");
        var n = Count(call.Arguments[3], CallSeedCap);
        var budget = Number(call.Arguments[4], "time");
        var seeds = StreamSeeds.Line(p, q, n, new(Field: field, EquilibriumSpeed: StopRules.Default.SpeedThreshold, Budget: budget));
        return DescribeSet(field, seeds, null, budget);
    }

    private static TracedLines Grid(FunctionExpression call)
    {
        var field = Field(call.Arguments[0]);
        if (call.Arguments.Length != 3 + 2 * field.Dimension) throw new Refusal($"{StreamlineStatus.Seed}: a {field.Dimension}-component field needs {2 * field.Dimension} box bounds, then n and T.");
        var box = BoxFrom(call, 1, field.Dimension);
        var n = Count(call.Arguments[1 + 2 * field.Dimension], field.Dimension == 2 ? 8 : 4);
        var budget = Number(call.Arguments[2 + 2 * field.Dimension], "time");
        var seeds = StreamSeeds.Grid(box, [.. Enumerable.Repeat(n, field.Dimension)], new(Field: field, EquilibriumSpeed: StopRules.Default.SpeedThreshold, Budget: budget));
        return DescribeSet(field, seeds, box, budget);
    }

    private static TracedLines Plane(FunctionExpression call)
    {
        var field = Field(call.Arguments[0]);
        var origin = Point(call.Arguments[1], field.Dimension, "origin");
        var a = Point(call.Arguments[2], field.Dimension, "first edge vector");
        var b = Point(call.Arguments[3], field.Dimension, "second edge vector");
        var n = Count(call.Arguments[4], 8);
        var budget = Number(call.Arguments[5], "time");
        var seeds = StreamSeeds.Plane(origin, a, b, n, n, new(Field: field, EquilibriumSpeed: StopRules.Default.SpeedThreshold, Budget: budget));
        return DescribeSet(field, seeds, null, budget);
    }

    private static string Even(FunctionExpression call)
    {
        var field = Field(call.Arguments[0]);
        if (field.Dimension != 2) throw new Refusal($"{StreamlineStatus.Dimension}: even spacing is for planar fields.");
        var box = BoxFrom(call, 1, 2);
        var separation = Number(call.Arguments[5], "separation distance");
        var ratio = call.Arguments.Length == 7 ? Number(call.Arguments[6], "ratio") : 0.5;
        var placed = EvenStreamlinePlacement.Place(field, box, separation, ratio, maximumLines: 120);
        if (StreamlineStatus.IsRefusal(placed.Status) || placed.Lines.IsEmpty && placed.Diagnostic is not null) throw new Refusal(placed.Diagnostic ?? placed.Status);
        var sb = new StringBuilder();
        sb.Append($"Evenly spaced streamlines of {field.Identity} in [{G(box.Lower[0])}, {G(box.Upper[0])}] × [{G(box.Lower[1])}, {G(box.Upper[1])}]: {placed.Lines.Length} lines, ");
        sb.Append($"separation d_sep = {G(placed.SeparationDistance)}, test distance d_test = {G(placed.TestDistance)} (ratio {G(placed.Ratio)}), resampled every {G(placed.SampleSpacing)}. ");
        sb.Append(double.IsPositiveInfinity(placed.MinimumSpacing)
            ? "No two lines come within d_sep. "
            : $"The smallest distance between two lines, measured on the returned polylines, is {G(placed.MinimumSpacing)}. ");
        sb.Append("Stops: " + Tally(placed.Lines) + ". ");
        sb.Append($"Status {placed.Status}.");
        if (placed.Diagnostic is not null) sb.Append(' ').Append(placed.Diagnostic);
        return sb.ToString();
    }

    private static TracedSurface Tube(FunctionExpression call)
    {
        var field = Field(call.Arguments[0]);
        if (field.Dimension != 3) throw new Refusal($"{StreamlineStatus.Dimension}: tubes are built in spatial fields.");
        var center = Point(call.Arguments[1], 3, "centre");
        var radius = Number(call.Arguments[2], "radius");
        var time = Number(call.Arguments[3], "time");
        var surface = StreamSurfaces.Tube(field, center, radius, time);
        if (StreamlineStatus.IsRefusal(surface.Status)) throw new Refusal(surface.Diagnostic!);
        var sb = new StringBuilder();
        sb.Append($"Stream tube of {field.Identity} about ({string.Join(", ", center.Select(G))}) with radius {G(radius)}, followed for time {G(time)}: ");
        sb.Append($"{surface.Lines.Length} bounding lines, {surface.Triangles.Length} triangles. ");
        if (surface.Flux is { } flux)
        {
            sb.Append($"Flux through the first cross-section {G(flux.Fluxes.FirstOrDefault())}, through the last ({flux.Times.Length} sections, t = {G(flux.Times.LastOrDefault())}) {G(flux.Fluxes.LastOrDefault())}; ");
            sb.Append($"largest relative change {G(flux.MaximumRelativeDeviation)}; divergence {flux.Divergence}; check {(flux.Passed switch { true => "passed", false => "failed", _ => "not applicable" })}. ");
            sb.Append(flux.Note).Append(' ');
        }
        foreach (var w in surface.Warnings) sb.Append($"Warning ({w.Code}): {w.Message} ");
        sb.Append($"Status {surface.Status}.");
        return new(field, surface, sb.ToString());
    }

    private static TracedSurface Ribbon(FunctionExpression call)
    {
        var field = Field(call.Arguments[0]);
        if (field.Dimension != 3) throw new Refusal($"{StreamlineStatus.Dimension}: ribbons are built in spatial fields.");
        var p = Point(call.Arguments[1], 3, "seed");
        var w = Point(call.Arguments[2], 3, "ribbon width vector");
        var time = Number(call.Arguments[3], "time");
        var surface = StreamSurfaces.Ribbon(field, p, w, time);
        if (StreamlineStatus.IsRefusal(surface.Status)) throw new Refusal(surface.Diagnostic!);
        var sb = new StringBuilder();
        sb.Append($"Stream ribbon of {field.Identity} from ({string.Join(", ", p.Select(G))}) across ({string.Join(", ", w.Select(G))}), followed for time {G(time)}: ");
        sb.Append($"{surface.Lines.Length} lines, {surface.Triangles.Length} triangles. ");
        if (surface.Twist is { Times.Length: > 0 } twist)
        {
            sb.Append($"Twist at t = {G(twist.Times[^1])}: measured {G(twist.Measured[^1])} rad");
            sb.Append(double.IsFinite(twist.Predicted[^1]) ? $", ½∫(curl v)·v̂ dt = {G(twist.Predicted[^1])} rad. " : ". ");
            sb.Append($"Formula: {twist.Formula}. Strain also turns a finite ribbon, so the two agree only for a rigid rotation. ");
        }
        foreach (var warning in surface.Warnings) sb.Append($"Warning ({warning.Code}): {warning.Message} ");
        sb.Append($"Status {surface.Status}. {surface.Diagnostic}");
        return new(field, surface, sb.ToString().TrimEnd());
    }

    private static string Color(FunctionExpression call)
    {
        var field = Field(call.Arguments[0]);
        var seed = Point(call.Arguments[1], field.Dimension, "seed");
        var budget = Number(call.Arguments[2], "time");
        var line = TraceOrRefuse(field, new([.. seed], SeedDirection.Forward, LineParametrization.PseudoTime, budget));
        var sb = new StringBuilder($"Scalars along the streamline of {field.Identity} from ({string.Join(", ", seed.Select(G))}), {line.Points.Length} points:");
        foreach (var kind in new[] { LineScalarKind.Magnitude, LineScalarKind.Divergence, LineScalarKind.Curl })
        {
            var result = LineScalars.Evaluate(field, line, kind);
            var name = kind switch { LineScalarKind.Magnitude => "speed |v|", LineScalarKind.Divergence => "divergence", _ => field.Dimension == 2 ? "scalar curl" : "curl magnitude" };
            sb.Append($" {name} from {G(result.Minimum)} to {G(result.Maximum)} ({result.Status}, {result.Method}{(result.DifferenceStep is { } h ? $", step {G(h)}" : "")}).");
            if (result.Note is not null) sb.Append(' ').Append(result.Note);
        }
        sb.Append(" Colours are chosen by the plot.");
        return sb.ToString();
    }

    private static string Check(FunctionExpression call)
    {
        var field = Field(call.Arguments[0]);
        var seed = Point(call.Arguments[1], field.Dimension, "seed");
        var budget = Number(call.Arguments[2], "time");
        var line = TraceOrRefuse(field, new([.. seed], SeedDirection.Forward, LineParametrization.PseudoTime, budget));
        var check = call.Arguments.Length == 4 ? FieldLineChecks.Invariant(line, call.Arguments[3]) : FieldLineChecks.StreamFunction(field, line);
        if (StreamlineStatus.IsRefusal(check.Status)) throw new Refusal(check.Diagnostic!);
        if (double.IsNaN(check.MaximumDeviation)) return $"No invariant check ran on the streamline of {field.Identity}: {check.Diagnostic} Status {check.Status}; nothing is claimed.";
        return $"Invariant H = {check.Invariant} along the streamline of {field.Identity} from ({string.Join(", ", seed.Select(G))}), {line.Points.Length} points: H starts at {G(check.SeedValue)}; "
            + $"largest drift {G(check.MaximumDeviation)} against {G(check.DriftTolerance)}; {(check.Passed ? "passed" : $"failed at point {check.OffendingIndex}")}. {check.Diagnostic} Status {check.Status}; the line's verification is {check.Line?.Verification ?? StreamlineStatus.Unverified}.";
    }

    private static string Handoff(FunctionExpression call)
    {
        var field = Field(call.Arguments[0]);
        var seed = Point(call.Arguments[1], field.Dimension, "seed");
        var budget = Number(call.Arguments[2], "time");
        var line = TraceOrRefuse(field, new([.. seed], SeedDirection.Forward, LineParametrization.PseudoTime, budget));
        var record = StreamlineHandoff.Build(field, [line], field.Dimension == 2 ? HandoffConsumer.Graph2D : HandoffConsumer.Graph3D, [LineScalars.Evaluate(field, line, LineScalarKind.Magnitude)]);
        return StreamlineStatus.IsRefusal(record.Status) ? throw new Refusal(record.Diagnostic!) : record.Serialize();
    }

    // ---- text -------------------------------------------------------------------------------------------------------------------------------------

    internal static string G(double value) => double.IsPositiveInfinity(value) ? "∞" : double.IsNegativeInfinity(value) ? "−∞" : value.ToString("G10", CultureInfo.InvariantCulture).Replace("-", "−", StringComparison.Ordinal);

    private static string P(double[] point) => "(" + string.Join(", ", point.Select(G)) + ")";

    internal static string Describe(StreamField field, FieldLine line, double budget)
    {
        var sb = new StringBuilder();
        var arclength = line.Parametrization == LineParametrization.Arclength;
        var symbol = arclength ? "s" : "t";
        sb.Append($"Streamline of {field.Identity} from {P(line.Points[line.Parameters.IndexOf(0) is var z && z >= 0 ? z : 0])}, ");
        sb.Append(arclength ? $"by arclength with length budget {G(budget)}" : $"in pseudo-time with time budget {G(budget)}");
        sb.Append($": {line.Points.Length} points, length {G(line.Length)}. ");
        sb.Append($"Forward end: {(line.Parameters[^1] > 0 || line.BackwardStopReason is not null || line.Points.Length == 1 ? $"{line.StopReason} at {symbol} = {G(line.Parameters[^1])}, point {P(line.Points[^1])}" : "none")}. ");
        if (line.BackwardStopReason is not null || line.Parameters[0] < 0)
            sb.Append($"Backward end: {line.BackwardStopReason ?? line.StopReason} at {symbol} = {G(line.Parameters[0])}, point {P(line.Points[0])}. ");
        var rules = line.Rules;
        sb.Append($"Stop rules: speed below {G(rules.SpeedThreshold)}, return within {G(rules.ReturnTolerance!.Value)} after travel {G(rules.MinimumTravel!.Value)}, at most {rules.MaximumSteps} steps");
        if (rules.Domain is { } box) sb.Append($", box {string.Join(" × ", Enumerable.Range(0, box.Dimension).Select(i => $"[{G(box.Lower[i])}, {G(box.Upper[i])}]"))}");
        sb.Append($". Adaptive Dormand-Prince 5(4), relative tolerance {G(line.Tolerance.Relative)}, absolute {G(line.Tolerance.Absolute)}, {line.Steps} steps. ");
        sb.Append(line.VerifiedBy is { } invariant
            ? $"Status {line.Status}; the invariant {invariant} was kept, so its verification is {line.Verification}."
            : $"Status {line.Status}; no invariant check passed on it, so it is {line.Verification}.");
        if (line.Diagnostic is not null) sb.Append(' ').Append(line.Diagnostic);
        return sb.ToString();
    }

    private static string Tally(IEnumerable<FieldLine> lines)
    {
        var counts = new SortedDictionary<string, int>(StringComparer.Ordinal);
        foreach (var line in lines)
        {
            counts[line.StopReason] = counts.GetValueOrDefault(line.StopReason) + 1;
            if (line.BackwardStopReason is { } b) counts[b] = counts.GetValueOrDefault(b) + 1;
        }
        return counts.Count == 0 ? "none" : string.Join(", ", counts.Select(static kv => $"{kv.Key} {kv.Value}"));
    }

    private static TracedLines DescribeSet(StreamField field, SeedSet seeds, FieldBox? box, double budget)
    {
        if (StreamlineStatus.IsRefusal(seeds.Status)) throw new Refusal(seeds.Diagnostic!);
        var lines = seeds.Seeds.Take(CallSeedCap).Select(s => TraceOrRefuse(field, s, box is null ? null : new StopRules(Domain: box))).ToList();
        var status = seeds.Status == StreamlineStatus.ResourceLimited || seeds.Seeds.Length > CallSeedCap ? StreamlineStatus.ResourceLimited : StreamlineStatus.Numerical;
        foreach (var l in lines) status = StreamlineStatus.Weakest(status, l.Status);
        var sb = new StringBuilder();
        sb.Append($"Streamlines of {field.Identity} from a {seeds.Kind} of seeds, time budget {G(budget)}: {seeds.Requested} asked for, {seeds.Seeds.Length} placed, ");
        sb.Append($"{seeds.Discarded} discarded outside the domain or where the field is undefined, {seeds.NearEquilibrium} dropped at an equilibrium");
        var onBoundary = seeds.OnBoundary.Count(static b => b);
        if (onBoundary > 0) sb.Append($", {onBoundary} on the boundary");
        sb.Append($". {lines.Count} lines traced, total length {G(lines.Sum(static l => l.Length))}. Stops: {Tally(lines)}. ");
        if (seeds.Diagnostic is not null) sb.Append(seeds.Diagnostic).Append(' ');
        if (seeds.Seeds.Length > CallSeedCap) sb.Append($"Only the first {CallSeedCap} seeds were traced. ");
        sb.Append($"Status {status}.");
        return new(field, lines, sb.ToString());
    }
}
