using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Substrate;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.CrossDimensional;

/// <summary>
/// The wave diagram of a scalar conservation law u_t + f(u)_x = 0 in the (x, t) plane: characteristics, shocks and rarefaction fans for piecewise
/// constant data, and the characteristics of a smooth Burgers profile up to and past its breaking time. Shock speeds come from the exact
/// Rankine–Hugoniot condition and are checked against the Lax entropy condition; two shocks that meet merge into one, whose speed and Lax condition
/// are worked out again. A shock meeting a rarefaction fan bends inside the fan, which needs a solver for the curved shock path; that is refused
/// with a structured code at the moment it would happen, and the diagram stops there.
/// </summary>
internal static partial class CrossDimensionalOperations
{
    /// <summary>A straight piece of the diagram from (X0, T0) to (X1, T1).</summary>
    public sealed record WaveLine(double X0, double T0, double X1, double T1);

    /// <summary>A point event: where two shocks merge, where a shock reaches a fan, or where a smooth solution first breaks.</summary>
    public sealed record WaveEvent(double X, double T, string Kind, ApproximationStatus Status, string Detail);

    /// <summary>The wave diagram up to <see cref="TimeEnd"/>, with the status of its weakest part and a stop code when it ends early.</summary>
    public sealed record ConservationWaveDiagram(
        IReadOnlyList<WaveLine> Shocks,
        IReadOnlyList<WaveLine> FanRays,
        IReadOnlyList<WaveLine> Characteristics,
        IReadOnlyList<WaveEvent> Events,
        double TimeEnd,
        ApproximationStatus Status,
        string? Stop,
        IReadOnlyList<string> Notes);

    internal const string ShockFanInteraction = "unsupported:shock-rarefaction-interaction";

    /// <summary>One jump between constant states: a shock with its speed, or a fan between the two characteristic speeds.</summary>
    private readonly record struct JumpWave(bool Shock, ExpressionNode Speed, ExpressionNode LeftSpeed, ExpressionNode RightSpeed, bool Exact, bool Lax);

    /// <summary>True when f″ is certified positive between the states, false when certified negative; a flux that may change curvature is refused.</summary>
    private static bool CertifiedConvex(ExpressionNode f2, string u, Rational lo, Rational hi)
    {
        var curvature = BoxEnclosure.Of(f2, new RationalBox(new Dictionary<string, CertifiedEnclosure> { [u] = new(lo, hi) }));
        if (curvature is null || (curvature.Lower <= Rational.Zero && curvature.Upper >= Rational.Zero))
            throw new CrossDimensionalRefusal(CrossDimensionalCodes.NonConvexFlux,
                $"f″ is not shown to keep one sign between {lo} and {hi}{(curvature is null ? "" : $" (its enclosure is [{G(curvature.Lower.ToDouble())}, {G(curvature.Upper.ToDouble())}])")}; a non-convex flux gives compound waves, which this call does not construct.");
        return curvature.Lower > Rational.Zero;
    }

    private static JumpWave Jump(ExpressionNode flux, ExpressionNode f1, string u, Rational left, Rational right, bool convex)
    {
        ExpressionNode At(ExpressionNode e, Rational value) => VariationalAlgebra.Simplify(VariationalAlgebra.Substitute(e, [u], [Ex.Rat(value)]));
        var fl = At(flux, left); var fr = At(flux, right); var cl = At(f1, left); var cr = At(f1, right);
        var speed = VariationalAlgebra.Simplify(Ex.Div(Ex.Sub(fr, fl), Ex.Rat(right - left)));
        var exact = Ex.TryRational(speed, out var s) & Ex.TryRational(cl, out var al) & Ex.TryRational(cr, out var ar);
        double D(ExpressionNode e) => RealNumber(e, "value");
        var lax = exact ? al > s && s > ar : D(cl) > D(speed) && D(speed) > D(cr);
        return new(convex ? left > right : left < right, speed, cl, cr, exact, lax);
    }

    /// <summary>A number kept exact while every input is rational, and in floating point once any is not.</summary>
    private readonly record struct WaveNumber(Rational? Exact, double Value)
    {
        public static WaveNumber Of(Rational r) => new(r, r.ToDouble());
        public static WaveNumber Of(ExpressionNode e) => Ex.TryRational(e, out var r) ? Of(r) : new(null, RealNumber(e, "speed"));
        public static WaveNumber operator +(WaveNumber a, WaveNumber b) => a.Exact is { } x && b.Exact is { } y ? Of(x + y) : new(null, a.Value + b.Value);
        public static WaveNumber operator -(WaveNumber a, WaveNumber b) => a.Exact is { } x && b.Exact is { } y ? Of(x - y) : new(null, a.Value - b.Value);
        public static WaveNumber operator *(WaveNumber a, WaveNumber b) => a.Exact is { } x && b.Exact is { } y ? Of(x * y) : new(null, a.Value * b.Value);
        public static WaveNumber operator /(WaveNumber a, WaveNumber b) => a.Exact is { } x && b.Exact is { } y ? Of(x / y) : new(null, a.Value / b.Value);
        public int Sign => Exact is { } x ? x.Numerator.Sign : Math.Sign(Value);
        public string Text => Exact is { } x ? x.ToString() : G(Value);
    }

    private sealed class Wave
    {
        public required Rational Left { get; init; }
        public required Rational Right { get; init; }
        public required WaveNumber X0 { get; init; }
        public required WaveNumber T0 { get; init; }
        public required JumpWave Kind { get; init; }
        public WaveNumber? T1 { get; set; }
        public WaveNumber LeftEdge => WaveNumber.Of(Kind.Shock ? Kind.Speed : Kind.LeftSpeed);
        public WaveNumber RightEdge => WaveNumber.Of(Kind.Shock ? Kind.Speed : Kind.RightSpeed);
    }

    /// <summary>
    /// The wave diagram of piecewise constant data: states u_0, …, u_n separated by jumps at x_1 &lt; … &lt; x_n. Each jump opens a shock or a fan;
    /// shocks that meet merge and the merged shock is checked again; a shock reaching a fan stops the diagram with <see cref="ShockFanInteraction"/>.
    /// </summary>
    internal static ConservationWaveDiagram RiemannDiagram(ExpressionNode flux, string u, IReadOnlyList<Rational> states, IReadOnlyList<Rational> jumps, int characteristicCount, int fanRays)
    {
        if (states.Count < 2 || jumps.Count != states.Count - 1) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, "Give one more state than jump positions.");
        for (var i = 1; i < jumps.Count; i++)
            if (!(jumps[i] > jumps[i - 1])) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, "The jump positions must increase from left to right.");
        var extra = Ex.FreeSymbols(flux).Where(s => s != u && s is not ("pi" or "π" or "e")).ToList();
        if (extra.Count > 0) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, $"The flux depends on {string.Join(", ", extra)} besides {u}.");
        var f1 = Partial(flux, u);
        var f2 = Partial(f1, u);
        if (!DoubleFunction.TryCompile(f1, u, out var speedOf, out _)) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, "f′ could not be evaluated.");
        var lo = states.Aggregate((a, b) => a < b ? a : b); var hi = states.Aggregate((a, b) => a > b ? a : b);
        var notes = new List<string> { $"Flux f({u}) = {Show(flux)}, f′ = {Show(f1)}." };
        var convex = lo == hi || CertifiedConvex(f2, u, lo, hi);
        if (lo != hi) notes.Add($"f″ is {(convex ? "positive" : "negative")} on [{lo}, {hi}] (certified by an exact interval enclosure), so the flux is {(convex ? "convex" : "concave")} there.");

        var statuses = new List<ApproximationStatus>();
        var active = new List<Wave>();
        for (var i = 0; i < jumps.Count; i++)
        {
            if (states[i] == states[i + 1]) continue;
            var kind = Jump(flux, f1, u, states[i], states[i + 1], convex);
            statuses.Add(kind.Exact ? ApproximationStatus.Exact : ApproximationStatus.Numerical);
            active.Add(new Wave { Left = states[i], Right = states[i + 1], X0 = WaveNumber.Of(jumps[i]), T0 = WaveNumber.Of(Rational.Zero), Kind = kind });
            notes.Add(kind.Shock
                ? $"At x = {jumps[i]}: a shock from {states[i]} to {states[i + 1]} with Rankine–Hugoniot speed s = {Show(kind.Speed)}; " + (kind.Lax ? $"f′(uL) = {Show(kind.LeftSpeed)} > s > f′(uR) = {Show(kind.RightSpeed)}, so the Lax entropy condition holds." : $"{CrossDimensionalCodes.Inconsistent}: the Lax condition fails.")
                : $"At x = {jumps[i]}: a rarefaction fan from {states[i]} to {states[i + 1]} between x = {Show(kind.LeftSpeed)} t and x = {Show(kind.RightSpeed)} t, with f′(u) = (x − {jumps[i]})/t inside. {CrossDimensionalCodes.EntropyViolation}: the shock joining these states (speed {Show(kind.Speed)}) would break the Lax condition, so it is not drawn.");
        }

        var finished = new List<Wave>();
        var events = new List<WaveEvent>();
        string? stop = null;
        WaveNumber? stopTime = null;
        for (var guard = 0; guard < states.Count; guard++)
        {
            var best = -1; WaveNumber bestT = default;
            for (var i = 0; i + 1 < active.Count; i++)
            {
                var a = active[i]; var b = active[i + 1];
                var closing = a.RightEdge - b.LeftEdge;
                if (closing.Sign <= 0) continue;
                var t = (b.X0 - a.X0 + a.RightEdge * a.T0 - b.LeftEdge * b.T0) / closing;
                if (best < 0 || (t - bestT).Sign < 0) { best = i; bestT = t; }
            }
            if (best < 0) break;
            var left = active[best]; var right = active[best + 1];
            var x = left.X0 + left.RightEdge * (bestT - left.T0);
            var status = bestT.Exact is null ? ApproximationStatus.Numerical : ApproximationStatus.Exact;
            if (!left.Kind.Shock || !right.Kind.Shock)
            {
                stop = $"{ShockFanInteraction}: at t = {bestT.Text}, x = {x.Text} a shock reaches a rarefaction fan; inside the fan the shock path curves, which needs a solver for the shock ODE that is not registered, so the diagram stops there.";
                stopTime = bestT;
                events.Add(new(x.Value, bestT.Value, "shock-fan", status, stop));
                break;
            }
            var merged = Jump(flux, f1, u, left.Left, right.Right, convex);
            if (!merged.Shock) throw new CrossDimensionalRefusal(CrossDimensionalCodes.Inconsistent, "Two merging shocks gave states that do not order as a shock.");
            left.T1 = bestT; right.T1 = bestT;
            finished.Add(left); finished.Add(right);
            var wave = new Wave { Left = left.Left, Right = right.Right, X0 = x, T0 = bestT, Kind = merged };
            active[best] = wave; active.RemoveAt(best + 1);
            statuses.Add(status); statuses.Add(merged.Exact ? ApproximationStatus.Exact : ApproximationStatus.Numerical);
            var detail = $"Two shocks meet at t = {bestT.Text}, x = {x.Text} and merge into one shock from {left.Left} to {right.Right} with speed s = {Show(merged.Speed)}; "
                + (merged.Lax ? $"f′(uL) = {Show(merged.LeftSpeed)} > s > f′(uR) = {Show(merged.RightSpeed)}, so the merged shock is admissible." : $"{CrossDimensionalCodes.Inconsistent}: the merged shock breaks the Lax condition.");
            events.Add(new(x.Value, bestT.Value, "merge", status, detail));
            notes.Add(detail);
        }
        var lastEvent = events.Count == 0 ? 0 : events.Max(e => e.T);
        var timeEnd = stopTime is { } st ? st.Value : lastEvent > 0 ? 1.5 * lastEvent : 1;
        if (stop is not null) notes.Add(stop);

        var shocks = new List<WaveLine>();
        var fans = new List<WaveLine>();
        foreach (var w in finished.Concat(active))
        {
            var end = w.T1?.Value ?? timeEnd;
            if (w.Kind.Shock)
            {
                var s = WaveNumber.Of(w.Kind.Speed).Value;
                shocks.Add(new(w.X0.Value, w.T0.Value, w.X0.Value + s * (end - w.T0.Value), end));
                continue;
            }
            var rays = Math.Max(2, fanRays);
            for (var k = 0; k < rays; k++)
            {
                var state = w.Left.ToDouble() + (w.Right.ToDouble() - w.Left.ToDouble()) * k / (rays - 1);
                var c = speedOf(state);
                if (double.IsFinite(c)) fans.Add(new(w.X0.Value, w.T0.Value, w.X0.Value + c * (end - w.T0.Value), end));
            }
        }

        // Characteristics from t = 0 in each constant region, each running until it reaches a shock.
        var characteristics = new List<WaveLine>();
        var jumpValues = jumps.Select(j => j.ToDouble()).ToArray();
        var reach = Math.Max(1, states.Select(s => Math.Abs(speedOf(s.ToDouble()))).Where(double.IsFinite).DefaultIfEmpty(1).Max()) * timeEnd;
        var span = Math.Max(jumpValues[^1] - jumpValues[0], 0) + 2 * reach;
        var xFrom = jumpValues[0] - reach - 0.25 * span; var xTo = jumpValues[^1] + reach + 0.25 * span;
        var count = Math.Max(4, characteristicCount);
        for (var k = 0; k < count; k++)
        {
            var x0 = xFrom + (xTo - xFrom) * (k + 0.5) / count;
            if (jumpValues.Any(j => Math.Abs(j - x0) < 1e-12)) continue;
            var region = jumpValues.Count(j => j < x0);
            var c = speedOf(states[region].ToDouble());
            if (!double.IsFinite(c)) continue;
            var end = timeEnd;
            foreach (var s in shocks)
            {
                var slope = s.T1 > s.T0 ? (s.X1 - s.X0) / (s.T1 - s.T0) : 0;
                if (Math.Abs(c - slope) < 1e-14) continue;
                var t = (s.X0 - slope * s.T0 - x0) / (c - slope);
                if (t > 1e-12 && t >= s.T0 - 1e-12 && t <= s.T1 + 1e-12 && t < end) end = t;
            }
            characteristics.Add(new(x0, 0, x0 + c * end, end));
        }
        notes.Add($"{characteristics.Count} characteristics x = x0 + f′(u) t are drawn from t = 0, each ending where it enters a shock; the diagram runs to t = {G(timeEnd)}.");
        return new(shocks, fans, characteristics, events, timeEnd, ApproximationStatuses.Weakest(statuses.DefaultIfEmpty(ApproximationStatus.Exact)), stop, notes);
    }

    /// <summary>The status a calculator result was reported with, read back from its status line.</summary>
    internal static ApproximationStatus? ReportedStatus(SymbolicResult result)
        => result.Notes is { Count: > 0 } notes ? Enum.GetValues<ApproximationStatus>().Cast<ApproximationStatus?>().FirstOrDefault(s => notes.Contains(ApproximationStatuses.StatusLine(s!.Value))) : null;

    /// <summary>
    /// The characteristics x = x0 + u0(x0) t of the inviscid Burgers equation and the point where they first cross. The breaking time comes from the
    /// breaktime calculation with its own status; the point is placed on the characteristic where u0′ is smallest, found by sampling the window.
    /// </summary>
    internal static (ConservationWaveDiagram? Diagram, string? Error) BreakingDiagram(FunctionExpression call, int characteristicCount, int searchSamples)
    {
        var owner = Guard(call, BreakingName, "breaktime", 2, 3, Breaking);
        if (owner.Expression is null) return (null, owner.Diagnostic ?? "The breaking time could not be found.");
        try
        {
            var u0 = call.Arguments[0];
            var x = Variables(call.Arguments[1], 1, "space variable")[0];
            (double Lo, double Hi)? window = call.Arguments.Length == 3 ? (ExactRange(call.Arguments[2], "interval") is var w ? (w.Lo.ToDouble(), w.Hi.ToDouble()) : default) : null;
            if (!DoubleFunction.TryCompile(u0, x, out var profile, out _) || !DoubleFunction.TryCompile(Partial(u0, x), x, out var slope, out _))
                return (null, "The initial profile could not be evaluated.");
            var status = ReportedStatus(owner) ?? ApproximationStatus.Unverified;
            var answer = owner.Expression!;
            double? breaking = Ex.TryRational(answer, out var r) ? r.ToDouble() : answer is SymbolExpression ? null : RealNumber(answer, "breaking time");
            var (searchLo, searchHi) = window ?? (-10, 10);
            var samples = Math.Max(16, searchSamples);
            var bestX = searchLo; var best = double.PositiveInfinity;
            for (var i = 0; i <= samples; i++)
            {
                var xi = searchLo + (searchHi - searchLo) * i / samples;
                var v = slope(xi);
                if (double.IsFinite(v) && v < best - 1e-15) { best = v; bestX = xi; }
            }
            var (drawLo, drawHi) = window ?? (bestX - 3, bestX + 3);
            var timeEnd = breaking is double t && t > 0 ? 1.5 * t : 1;
            var characteristics = new List<WaveLine>();
            var count = Math.Max(4, characteristicCount);
            for (var k = 0; k < count; k++)
            {
                var x0 = drawLo + (drawHi - drawLo) * k / (count - 1);
                var c = profile(x0);
                if (double.IsFinite(c)) characteristics.Add(new(x0, 0, x0 + c * timeEnd, timeEnd));
            }
            var events = new List<WaveEvent>();
            var notes = new List<string> { $"Characteristics x = x0 + u0(x0) t for {count} starting points on [{G(drawLo)}, {G(drawHi)}], drawn to t = {G(timeEnd)}; past the breaking time they overlap, where the classical solution has stopped and a shock has formed (its path is not traced here)." };
            if (breaking is double tb && tb > 0 && double.IsFinite(tb))
            {
                var xb = bestX + profile(bestX) * tb;
                var detail = $"The first crossing is at t* = {Show(answer)} ({ApproximationStatuses.Word(status)}, from the breaktime calculation), at x ≈ {G(xb)} on the characteristic from x0 ≈ {G(bestX)} where u0′ is smallest (numerical: sampled on [{G(searchLo)}, {G(searchHi)}]).";
                events.Add(new(xb, tb, "breaking", status, detail));
                notes.Add(detail);
            }
            else notes.Add(breaking is null ? "The characteristics never cross, so the solution stays smooth." : "u0′ is unbounded below, so characteristics cross at once.");
            return (new([], [], characteristics, events, timeEnd, status, null, notes), null);
        }
        catch (CrossDimensionalRefusal stop) { return (null, $"{stop.Code}: {stop.Message}"); }
    }

    internal static (ConservationWaveDiagram? Diagram, string? Error) RiemannDiagram(FunctionExpression call, int characteristicCount, int fanRays)
    {
        try
        {
            if (call.Arguments.Length != 4) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, "Write it as riemann(f, u, uL, uR) or riemann(f, u, vector(u0, u1, …), vector(x1, …)).");
            var u = Variables(call.Arguments[1], 1, "state variable")[0];
            Rational[] states; Rational[] jumps;
            if (call.Arguments[2] is FunctionExpression { Name: "vector" } sv)
            {
                states = [.. sv.Arguments.Select((a, i) => ExactNumber(a, $"state {i + 1}"))];
                var jv = call.Arguments[3] is FunctionExpression { Name: "vector" } j ? j.Arguments : [call.Arguments[3]];
                jumps = [.. jv.Select((a, i) => ExactNumber(a, $"jump position {i + 1}"))];
            }
            else
            {
                states = [ExactNumber(call.Arguments[2], "left state"), ExactNumber(call.Arguments[3], "right state")];
                jumps = [Rational.Zero];
            }
            return (RiemannDiagram(call.Arguments[0], u, states, jumps, characteristicCount, fanRays), null);
        }
        catch (CrossDimensionalRefusal stop) { return (null, $"{stop.Code}: {stop.Message}"); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or ArithmeticException) { return (null, $"refused: {ex.Message}"); }
    }
}
