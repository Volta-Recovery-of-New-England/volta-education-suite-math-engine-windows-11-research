using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.FunctionSpaces;
using VoltaMathEngine.NumericalMethods;

namespace VoltaMathEngine.Spectral;

/// <summary>A jump of the periodic extension: the position x, the one-sided limits and the size f(x+) − f(x−).</summary>
internal sealed record JumpPoint(double X, double Left, double Right)
{
    internal double Size => Right - Left;
}

/// <summary>
/// The jumps of f over one period. It is established only when the breakpoints of f were found completely and every one-sided limit at a breakpoint
/// and at the ends of the period is finite; otherwise the points come from a scan of samples and nothing proven rests on them.
/// </summary>
internal sealed record JumpSet(bool Established, ImmutableArray<JumpPoint> Points, PieceSplit? Split, string? Reason);

/// <summary>The outcome of checking the hypotheses of the pointwise convergence theorem at a point of the periodic extension.</summary>
internal sealed record PointwiseVerdict(bool Verified, double Left, double Right, string Note);

/// <summary>The jump set, parity, observed and proven decay, and the pointwise convergence check that the convergence report is built from.</summary>
internal static class FourierSeriesReport
{
    private static string F(double value) => SpectralFormat.G6(value);

    private static string I(int value) => value.ToString(CultureInfo.InvariantCulture);

    private static double D(ExpressionNode? node) => node is not null && NumericalOperations.TryConstant(node, out var v) ? v : double.NaN;

    private static string Show(ExpressionNode node) => Ui.ReadableMathFormatter.Format(node);

    private static ExpressionNode? Derivative(ExpressionNode body, string x)
    {
        try
        {
            var d = new CalculusDifferentiator().Differentiate(body, x);
            return d.IsExact && d.Expression is { } e ? Ex.SimplifyKeeping(e, []) : null;
        }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return null;
        }
    }

    // ---- jumps --------------------------------------------------------------------------------------------------------------------------------------

    /// <summary>The jumps of the periodic extension of f, from the piecewise structure when it is complete and from a scan of samples otherwise.</summary>
    internal static JumpSet FindJumps(PeriodicSource source)
    {
        if (source.Body is null) return new(false, NumericJumps(source), null, "f was given as samples");
        string reason;
        try
        {
            var split = PiecewiseIntegrals.Split(source.Body, source.Variable, source.LowerNode, source.UpperNode);
            if (!split.Complete || split.Pieces.IsEmpty) reason = "the breakpoints of f over a period could not all be found";
            else if (Symbolic(source, split) is { } points) return new(true, points, split, null);
            else reason = "a one-sided limit of f at a breakpoint or at an end of the period is not a finite number";
        }
        catch (FunctionSpaceRefusal refusal)
        {
            reason = refusal.Message;
        }
        return new(false, NumericJumps(source), null, reason);
    }

    private static ImmutableArray<JumpPoint>? Symbolic(PeriodicSource source, PieceSplit split)
    {
        var x = source.Variable;
        var pieces = split.Pieces;
        var points = ImmutableArray.CreateBuilder<JumpPoint>();
        void Consider(double position, ExpressionNode? left, ExpressionNode? right, ref bool ok)
        {
            var (l, r) = (D(left), D(right));
            if (!double.IsFinite(l) || !double.IsFinite(r)) { ok = false; return; }
            if (Math.Abs(r - l) > 1e-12 * Math.Max(1, Math.Max(Math.Abs(l), Math.Abs(r)))) points.Add(new(position, l, r));
        }
        var valid = true;
        var order = new List<(double Position, ExpressionNode? Left, ExpressionNode? Right)>();
        order.Add((source.Lower,
            FunctionNorms.OneSided(pieces[^1].Body, x, source.UpperNode!, LimitDirection.FromLeft),
            FunctionNorms.OneSided(pieces[0].Body, x, source.LowerNode!, LimitDirection.FromRight)));
        for (var i = 0; i + 1 < pieces.Length; i++)
        {
            var point = pieces[i].Upper!;
            order.Add((D(point), FunctionNorms.OneSided(pieces[i].Body, x, point, LimitDirection.FromLeft), FunctionNorms.OneSided(pieces[i + 1].Body, x, point, LimitDirection.FromRight)));
        }
        foreach (var (position, left, right) in order) Consider(position, left, right, ref valid);
        if (!valid) return null;
        // The function-space provider's jump set must agree: the same positions and sizes, the boundary jump counted once.
        var shared = OrthogonalExpansions.Jumps(source.Body!, x, source.LowerNode, source.UpperNode, true).OrderBy(j => D(j.Point)).ToArray();
        var mine = points.OrderBy(j => j.X).ToArray();
        if (shared.Length != mine.Length) return null;
        for (var k = 0; k < shared.Length; k++)
            if (Math.Abs(D(shared[k].Point) - mine[k].X) > 1e-9 * source.Period || Math.Abs(shared[k].Size - mine[k].Size) > 1e-9 * Math.Max(1, Math.Abs(mine[k].Size)))
                return null;
        return [.. mine];
    }

    /// <summary>Jumps found by scanning samples for steps that persist as the step is bracketed more tightly; a steep smooth function is rejected because its step shrinks.</summary>
    private static ImmutableArray<JumpPoint> NumericJumps(PeriodicSource source)
    {
        if (source.Function is not { } f) return [];
        const int cells = 16384;
        var t = source.Period;
        var xs = new double[cells];
        var values = new double[cells];
        for (var j = 0; j < cells; j++)
        {
            xs[j] = source.Lower + t * (j + 0.5) / cells;
            values[j] = f(xs[j]);
            if (!double.IsFinite(values[j])) return [];
        }
        var range = values.Max() - values.Min();
        if (range <= 0) return [];
        var steps = new double[cells - 1];
        for (var j = 0; j + 1 < cells; j++) steps[j] = Math.Abs(values[j + 1] - values[j]);
        var sorted = (double[])steps.Clone();
        Array.Sort(sorted);
        var threshold = Math.Max(0.05 * range, 50 * sorted[sorted.Length / 2]);
        var found = ImmutableArray.CreateBuilder<JumpPoint>();
        for (var j = 0; j + 1 < cells; j++)
        {
            if (steps[j] <= threshold) continue;
            var (lo, hi) = (xs[j], xs[j + 1]);
            for (var iteration = 0; iteration < 60; iteration++)
            {
                var mid = (lo + hi) / 2;
                if (Math.Abs(f(mid) - f(lo)) >= Math.Abs(f(hi) - f(mid))) hi = mid; else lo = mid;
            }
            var p = (lo + hi) / 2;
            // a step at either end of the period is the one jump of the periodic extension, which the boundary test below reports
            if (Math.Abs(p - source.Lower) < 1e-6 * t || Math.Abs(p - source.Upper) < 1e-6 * t) continue;
            if (Math.Abs(p) < 1e-12 * t) p = 0;
            if (Persistent(f, p, t, range, out var left, out var right)) found.Add(new(p, left, right));
        }
        if (Persistent(f, source.Lower, t, range, out var start, out var end, boundary: true)) found.Insert(0, new(source.Lower, start, end));
        return found.ToImmutable();
    }

    private static bool Persistent(Func<double, double> f, double p, double period, double range, out double left, out double right, bool boundary = false)
    {
        double[] deltas = [1e-6, 1e-8, 1e-10];
        var sizes = new double[deltas.Length];
        for (var k = 0; k < deltas.Length; k++)
        {
            var d = deltas[k] * period;
            sizes[k] = boundary ? f(p + d) - f(p + period - d) : f(p + d) - f(p - d);
        }
        var d0 = 1e-10 * period;
        (left, right) = boundary ? (f(p + period - d0), f(p + d0)) : (f(p - d0), f(p + d0));
        var spread = sizes.Max() - sizes.Min();
        return double.IsFinite(spread) && Math.Abs(sizes[^1]) > 0.01 * range && spread <= 0.01 * Math.Abs(sizes[^1]);
    }

    // ---- parity -------------------------------------------------------------------------------------------------------------------------------------

    /// <summary>The sentence that states the parity of f about the midpoint, or null when f is neither even nor odd.</summary>
    internal static string? ParityStatement(PeriodicSource source)
    {
        if (source.IsSamples) return SampleParity(source.Samples!);
        var m = source.Origin;
        var var = source.Variable;
        var midpoint = ReflectionParity.MidpointOverPi(source.LowerNode, source.UpperNode);
        var proven = midpoint is { } r && source.Body is not null ? ReflectionParity.Of(source.Body, var, r) : FunctionSpaces.Parity.Unknown;
        var where = source.IsStandard ? $"{var} = 0" : $"{var} = {F(m)}";
        if (proven == FunctionSpaces.Parity.Even) return $"f is even about {where}, so bₙ = 0 for every n (proven from the expression).";
        if (proven == FunctionSpaces.Parity.Odd) return $"f is odd about {where}, so aₙ = 0 for every n, including a₀ (proven from the expression).";
        var f = source.Function!;
        double scale = 0, evenGap = 0, oddGap = 0;
        for (var j = 0; j < 512; j++)
        {
            var u = source.Period / 2 * (j + 0.5) / 512;
            var (p, q) = (f(m + u), f(m - u));
            if (!double.IsFinite(p) || !double.IsFinite(q)) return null;
            scale = Math.Max(scale, Math.Max(Math.Abs(p), Math.Abs(q)));
            evenGap = Math.Max(evenGap, Math.Abs(p - q));
            oddGap = Math.Max(oddGap, Math.Abs(p + q));
        }
        if (scale == 0) return null;
        if (evenGap <= 1e-9 * scale) return $"f is even about {where} at all 512 sampled pairs, so bₙ = 0 for every n (observed on the samples, not proven).";
        if (oddGap <= 1e-9 * scale) return $"f is odd about {where} at all 512 sampled pairs, so aₙ = 0 for every n, including a₀ (observed on the samples, not proven).";
        return null;
    }

    private static string? SampleParity(double[] s)
    {
        var m = s.Length;
        var scale = s.Max(Math.Abs);
        if (scale == 0) return null;
        double even = 0, odd = 0;
        for (var j = 1; j < m; j++) { even = Math.Max(even, Math.Abs(s[j] - s[m - j])); odd = Math.Max(odd, Math.Abs(s[j] + s[m - j])); }
        odd = Math.Max(odd, Math.Abs(s[0]));
        if (even <= 1e-9 * scale) return "The samples are even about the start of the period, so bₙ = 0 for every n (observed on the samples).";
        if (odd <= 1e-9 * scale) return "The samples are odd about the start of the period, so aₙ = 0 for every n, including a₀ (observed on the samples).";
        return null;
    }

    // ---- decay --------------------------------------------------------------------------------------------------------------------------------------

    /// <summary>The decay of |cₙ| read from the envelope over dyadic windows of n, below the top sixteenth of the band where folding would distort it.</summary>
    internal static string ObservedDecay(double[] magnitude)
    {
        var top = magnitude.Length - 1;
        var reference = magnitude.Max();
        if (reference <= 0) return "Observed decay: every coefficient is zero.";
        var limit = Math.Min(top / 8, 4096);
        var (xs, ys) = (new List<double>(), new List<double>());
        var lastWindow = 0;
        for (var lo = 4; 2 * lo <= limit; lo *= 2)
        {
            var envelope = 0.0;
            for (var n = lo; n < 2 * lo; n++) envelope = Math.Max(envelope, magnitude[n]);
            lastWindow = lo;
            if (envelope <= FourierSeriesCore.Roundoff * reference) break;
            xs.Add(Math.Log(lo * Math.Sqrt(2)));
            ys.Add(Math.Log(envelope));
        }
        if (xs.Count < 3)
            return $"Observed decay: the coefficients fall below {SpectralFormat.G3(FourierSeriesCore.Roundoff)} of the largest by n = {I(Math.Max(lastWindow, 4))}; no algebraic rate is read from them (a trigonometric polynomial, or a function whose coefficients decay faster than any power).";
        var (mx, my) = (xs.Average(), ys.Average());
        var slope = xs.Zip(ys, (x, y) => (x - mx) * (y - my)).Sum() / xs.Sum(x => (x - mx) * (x - mx));
        var p = -slope;
        var kind = p < 0.75 ? "slower than 1/n: the coefficients do not decay at an algebraic rate that identifies the singularity"
            : p <= 1.25 ? "O(1/n), the signature of a jump of f"
            : p <= 1.75 ? "between O(1/n) and O(1/n²), so f has no jump but a singularity sharper than a corner (such as a square-root cusp)"
            : p <= 2.25 ? "O(1/n²), the signature of a corner (a jump of f′)"
            : "faster than 1/n²: f and f′ are continuous";
        return $"Observed decay: the largest |cₙ| in dyadic windows of n from 4 to {I(2 * lastWindow)} falls like n^(−{SpectralFormat.G3(p)}), {kind}. This is read from the samples, so it is numerical, not a proof.";
    }

    /// <summary>
    /// The decay proven from the piecewise structure, as a note starting with the O-proven code, or null when the structure is not available or a
    /// one-sided limit of f, f′ or f″ at a breakpoint is not finite.
    /// </summary>
    internal static string? ProvenDecay(PeriodicSource source, JumpSet jumps)
    {
        if (!jumps.Established || jumps.Split is not { } split || source.Body is null) return null;
        var x = source.Variable;
        var pieces = split.Pieces;
        var first = new List<ExpressionNode>();
        var second = new List<ExpressionNode>();
        foreach (var piece in pieces)
        {
            if (Derivative(piece.Body, x) is not { } d1 || Derivative(d1, x) is not { } d2) return null;
            first.Add(d1);
            second.Add(d2);
        }
        // the ends of each piece: the lower end uses the right-hand limit, the upper end the left-hand limit
        double? Limit(ExpressionNode e, ExpressionNode at, LimitDirection side) => D(FunctionNorms.OneSided(e, x, at, side)) is var v && double.IsFinite(v) ? v : null;
        double derivativeJump = 0;
        for (var i = 0; i < pieces.Length; i++)
        {
            foreach (var body in new[] { first[i], second[i] })
                if (Limit(body, pieces[i].Lower!, LimitDirection.FromRight) is null || Limit(body, pieces[i].Upper!, LimitDirection.FromLeft) is null) return null;
            var next = (i + 1) % pieces.Length;
            var (left, right) = (Limit(first[i], pieces[i].Upper!, LimitDirection.FromLeft), Limit(first[next], pieces[next].Lower!, LimitDirection.FromRight));
            if (left is { } l && right is { } r) derivativeJump = Math.Max(derivativeJump, Math.Abs(r - l));
        }
        var describe = jumps.Points.IsEmpty ? "" : string.Join(", ", jumps.Points.Select(j => $"{F(j.Size)} at {source.Variable} = {F(j.X)}"));
        if (!jumps.Points.IsEmpty)
            return $"{SpectralCodes.OProven}: f is smooth on each of its {I(pieces.Length)} pieces with the finite one-sided limits of f and f′ at the breakpoints, and the periodic extension has {(jumps.Points.Length == 1 ? "a jump" : I(jumps.Points.Length) + " jumps")} ({describe}); integrating by parts once gives cₙ = O(1/n) with no explicit constant.";
        if (derivativeJump > 1e-12)
            return $"{SpectralCodes.OProven}: f is continuous across every breakpoint and the end of the period and smooth on each piece, but f′ jumps (by up to {F(derivativeJump)}); integrating by parts twice gives cₙ = O(1/n²) with no explicit constant.";
        return $"{SpectralCodes.OProven}: f and f′ are continuous across every breakpoint and the end of the period, and f″ has finite one-sided limits there, so cₙ = o(1/n²) by the Riemann–Lebesgue lemma applied to f″.";
    }

    // ---- pointwise convergence ----------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Checks the hypotheses of the pointwise convergence theorem at x0 on the periodic extension: f piecewise continuous on the whole period (its
    /// breakpoints complete and its one-sided limits finite there), finite one-sided limits of f at x0, and one-sided derivatives at x0 shown to exist
    /// as finite limits of f′. A finite limit of f′ is sufficient for the derivative to exist, so a failure to find one leaves the hypothesis unverified
    /// and says nothing about divergence.
    /// </summary>
    internal static PointwiseVerdict Pointwise(PeriodicSource source, JumpSet jumps, double x0, ExpressionNode x0Node)
    {
        var x = source.Variable;
        {
            if (!jumps.Established || jumps.Split is not { } split)
                return Unverified($"{(jumps.Reason ?? "the piecewise structure of f was not established")}, so f is not shown to be piecewise continuous on a period");
            var pieces = split.Pieces;
            var t = source.Period;
            var u = source.Lower + (x0 - source.Lower - t * Math.Floor((x0 - source.Lower) / t));
            var atEnd = Math.Abs(u - source.Lower) <= 1e-12 * t || Math.Abs(u - source.Upper) <= 1e-12 * t;
            ExpressionNode leftBody, rightBody, leftPoint, rightPoint;
            if (atEnd)
            {
                (leftBody, leftPoint, rightBody, rightPoint) = (pieces[^1].Body, source.UpperNode!, pieces[0].Body, source.LowerNode!);
            }
            else
            {
                var index = -1;
                for (var i = 0; i + 1 < pieces.Length && index < 0; i++) if (Math.Abs(u - D(pieces[i].Upper)) <= 1e-12 * t) index = i;
                if (index >= 0) (leftBody, leftPoint, rightBody, rightPoint) = (pieces[index].Body, pieces[index].Upper!, pieces[index + 1].Body, pieces[index].Upper!);
                else
                {
                    var piece = pieces.FirstOrDefault(p => p.Lo < u && u < p.Hi) ?? pieces[0];
                    var node = x0 >= source.Lower && x0 < source.Upper ? x0Node : NumericalOperations.Number(u);
                    (leftBody, leftPoint, rightBody, rightPoint) = (piece.Body, node, piece.Body, node);
                }
            }
            var (l, r) = (FunctionNorms.OneSided(leftBody, x, leftPoint, LimitDirection.FromLeft), FunctionNorms.OneSided(rightBody, x, rightPoint, LimitDirection.FromRight));
            if (l is null || r is null || !double.IsFinite(D(l)) || !double.IsFinite(D(r)))
                return Unverified("a one-sided limit of f at that point is not a finite number, or was not found");
            var (lv, rv) = (D(l), D(r));
            var dl = Derivative(leftBody, x);
            var dr = Derivative(rightBody, x);
            var left = dl is null ? null : FunctionNorms.OneSided(dl, x, leftPoint, LimitDirection.FromLeft);
            var right = dr is null ? null : FunctionNorms.OneSided(dr, x, rightPoint, LimitDirection.FromRight);
            if (left is null || right is null || !double.IsFinite(D(left)) || !double.IsFinite(D(right)))
                return Unverified("the one-sided derivatives at that point were not shown to exist: the limit of f′ from one side is not a finite number, or was not found. A finite limit of f′ is sufficient for the derivative to exist but not necessary, so this does not show that the series fails to converge there", lv, rv);
            return new(true, lv, rv,
                $"f is piecewise continuous on the period (breakpoints found completely, one-sided limits finite), f({F(x0)}−) = {F(lv)} and f({F(x0)}+) = {F(rv)}, and the one-sided derivatives exist as the finite limits of f′, {F(D(left))} from the left and {F(D(right))} from the right. By the pointwise convergence theorem (DLMF 1.8.11) the series converges there to (f(x0−) + f(x0+))/2 = {F((lv + rv) / 2)}.");
        }

        PointwiseVerdict Unverified(string why, double left = double.NaN, double right = double.NaN)
            => new(false, left, right, $"{SpectralCodes.PointwiseUnknown}: the hypotheses of the pointwise convergence theorem (DLMF 1.8.11) could not be verified at x = {F(x0)}: {why}. Nothing is claimed about the series at that point, and no almost-everywhere convergence theorem is applied in its place.");
    }
}
