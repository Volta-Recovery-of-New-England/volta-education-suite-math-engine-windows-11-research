using System.Globalization;
using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.SpecialFunctions;

namespace VoltaMathEngine.Acceleration;

/// <summary>A stationary point x₀ of the phase, φ′(x₀) = 0, with its order s: the first k ≥ 2 with φ⁽ᵏ⁾(x₀) ≠ 0.</summary>
/// <param name="X">Where φ′ vanishes.</param>
/// <param name="Order">The order s; the point's contribution falls like ω^(−1/s).</param>
/// <param name="Endpoint">Whether x₀ is an end of the interval, where only half of the neighbourhood contributes.</param>
/// <param name="Leading">The leading stationary-phase term of this point's contribution, for comparison with the computed value; NaN when ω = 0.</param>
public sealed record StationaryPoint(double X, int Order, bool Endpoint, double Leading);

/// <summary>A general-phase oscillatory integral, with the stationary points it was split at.</summary>
/// <param name="ConstantPhase">φ′ vanished at every sample, so the phase is constant and nothing oscillates.</param>
public sealed record GeneralPhaseResult(SingularIntegralResult Integral, IReadOnlyList<StationaryPoint> StationaryPoints, bool ConstantPhase = false);

/// <summary>
/// ∫ₐᵇ g(x)·cos(ωφ(x)) dx or ∫ₐᵇ g(x)·sin(ωφ(x)) dx for a general real phase φ. The interval is split at the stationary points of φ, where φ′ = 0,
/// so that φ is strictly monotone on each piece. A piece is cut at every half oscillation, the points where ω·φ moves by π, and each part is integrated
/// by adaptive Gauss–Kronrod, which converges on it because the integrand changes sign at most once there. When a piece holds too many oscillations
/// for that, the half oscillations next to each end are still done that way, and the rest is carried to u = φ(x), where it becomes ∫ h(u)·cos(ωu) du
/// with h = g/|φ′| smooth away from the ends, and is integrated by the Filon-type rule on panels refined until two degrees agree. The value is
/// therefore a convergent quadrature, not the stationary-phase asymptotic series; the leading stationary-phase term of each point is reported
/// alongside for comparison. A stationary point of order above <see cref="MaximumOrder"/> is refused, as is a phase whose stationary points cannot
/// be separated.
/// </summary>
public static class GeneralPhaseIntegrals
{
    /// <summary>The highest stationary-point order handled: the order is read from φ″ … φ⁽⁶⁾.</summary>
    public const int MaximumOrder = 6;

    /// <summary>Half oscillations a piece may hold before its interior is carried to u = φ(x) and given to the Filon-type rule.</summary>
    internal const int PanelLimit = 4000;

    /// <summary>Half oscillations next to each end of a long piece that are still integrated directly.</summary>
    internal const int Window = 400;

    /// <summary>Points at which φ′ is sampled to find its zeros.</summary>
    internal const int Samples = 4000;

    private const int FilonDegree = 8;
    private const int FilonCheckDegree = 12;

    /// <param name="g">The amplitude.</param>
    /// <param name="phase">φ, φ′, φ″, … φ⁽⁶⁾, the phase and its first six derivatives.</param>
    public static GeneralPhaseResult Integrate(Func<double, double> g, IReadOnlyList<Func<double, double>> phase, double a, double b, double omega, bool sine)
    {
        ArgumentNullException.ThrowIfNull(g);
        ArgumentNullException.ThrowIfNull(phase);
        if (phase.Count < MaximumOrder + 1) throw new ArgumentException($"The phase needs its first {MaximumOrder} derivatives.", nameof(phase));
        if (!double.IsFinite(a) || !double.IsFinite(b) || a >= b) return Refused(AccelerationCodes.InvalidArgument, "The integral needs a finite interval with a < b.");
        if (!double.IsFinite(omega)) return Refused(AccelerationCodes.InvalidArgument, "The frequency must be a finite number.");

        var phi = phase[0];
        var dphi = phase[1];
        var length = b - a;

        // Sample φ′ and the higher derivatives; their largest sampled sizes set what counts as zero.
        var grid = new double[Samples + 1];
        var slope = new double[Samples + 1];
        var scale = new double[MaximumOrder + 1];
        var amplitude = 0.0;
        for (var i = 0; i <= Samples; i++)
        {
            grid[i] = i == Samples ? b : a + length * i / Samples;
            slope[i] = dphi(grid[i]);
            if (!double.IsFinite(slope[i]) || !double.IsFinite(phi(grid[i])))
                return Refused(AccelerationCodes.InvalidDomain, $"The phase or its derivative is not finite at x = {G(grid[i])}.");
            var gi = g(grid[i]);
            if (!double.IsFinite(gi)) return Refused(AccelerationCodes.InvalidDomain, $"g is not finite at x = {G(grid[i])}.");
            amplitude = Math.Max(amplitude, Math.Abs(gi));
            for (var k = 1; k <= MaximumOrder; k++) scale[k] = Math.Max(scale[k], Math.Abs(phase[k](grid[i])));
        }
        bool Zero(int k, double value) => Math.Abs(value) <= 1e-8 * Math.Max(scale[k], 1e-300);
        var w = Math.Abs(omega);
        double Integrand(double x) => g(x) * (sine ? Math.Sin(w * phi(x)) : Math.Cos(w * phi(x)));

        // A phase whose derivative vanishes at every sample is constant: the integrand does not oscillate, and there is nothing to split.
        if (scale[1] == 0)
        {
            var flat = QuadratureRules.Adaptive(Integrand, a, b, relativeTolerance: 1e-13, absoluteTolerance: 1e-14 * Math.Max(amplitude, 1e-300) * length);
            if (!double.IsFinite(flat.Value)) return Refused(flat.Refusal ?? AccelerationCodes.InvalidDomain, flat.Message);
            var constant = omega < 0 && sine ? -flat.Value : flat.Value;
            return new(new(constant, flat.ErrorEstimate, "ordinary", "φ′ vanishes at every sample, so the phase is constant and the integrand does not oscillate; adaptive Gauss–Kronrod", null,
                $"∫ g(x)·{(sine ? "sin" : "cos")}(ωφ(x)) dx with ω = {G(omega)}."), [], ConstantPhase: true);
        }

        // ---- the stationary points
        var found = new List<double>();
        if (Zero(1, slope[0])) found.Add(a);
        if (Zero(1, slope[Samples])) found.Add(b);
        for (var i = 0; i < Samples; i++)
        {
            if (slope[i] == 0 && i > 0) { found.Add(grid[i]); continue; }
            if (Math.Sign(slope[i]) * Math.Sign(slope[i + 1]) < 0) found.Add(Bisect(dphi, grid[i], grid[i + 1]));
        }
        // A zero of even multiplicity leaves φ′ one-signed: it shows as a local minimum of |φ′| and is located as the sign change of the first
        // higher derivative that changes sign across it.
        for (var i = 1; i < Samples; i++)
        {
            if (!(Math.Abs(slope[i]) <= Math.Abs(slope[i - 1]) && Math.Abs(slope[i]) <= Math.Abs(slope[i + 1]))) continue;
            if (Math.Sign(slope[i - 1]) * Math.Sign(slope[i + 1]) <= 0) continue;
            double? x0 = null;
            for (var k = 2; k <= MaximumOrder && x0 is null; k++)
            {
                double l = phase[k](grid[i - 1]), r = phase[k](grid[i + 1]);
                if (Math.Sign(l) * Math.Sign(r) < 0) x0 = Bisect(phase[k], grid[i - 1], grid[i + 1]);
            }
            if (x0 is { } x && Zero(1, dphi(x))) found.Add(x);
        }
        found.Sort();
        var points = new List<double>();
        foreach (var x in found)
            if (points.Count == 0 || x - points[^1] > 1e-9 * length) points.Add(x);

        // ---- their orders
        var stationary = new List<StationaryPoint>();
        foreach (var x in points)
        {
            var order = 0;
            for (var k = 2; k <= MaximumOrder && order == 0; k++)
                if (!Zero(k, phase[k](x))) order = k;
            if (order == 0)
                return Refused(AccelerationCodes.StationaryPhaseHighOrder,
                    $"φ′ vanishes at x = {G(x)} together with φ″ … φ⁽⁶⁾, so the stationary point has order above {MaximumOrder}, the highest handled.");
            var endpoint = x == a || x == b;
            stationary.Add(new(x, order, endpoint, Leading(g(x), phi(x), phase[order](x), order, endpoint ? (x == a ? 1 : -1) : 0, omega, sine)));
        }

        // ---- the monotone pieces
        var cuts = new List<double> { a };
        cuts.AddRange(points.Where(x => x > a && x < b));
        cuts.Add(b);
        for (var s = 0; s + 1 < cuts.Count; s++)
        {
            int? sign = null;
            for (var i = 0; i <= Samples; i++)
            {
                var x = grid[i];
                if (x <= cuts[s] + 1e-9 * length || x >= cuts[s + 1] - 1e-9 * length || Zero(1, slope[i])) continue;
                var here = Math.Sign(slope[i]);
                if (sign is null) sign = here;
                else if (sign != here)
                    return Refused(AccelerationCodes.UnsupportedForm,
                        $"φ′ changes sign between x = {G(cuts[s])} and x = {G(cuts[s + 1])} at a zero the sampling could not isolate, so the interval cannot be split into pieces where φ is monotone.");
            }
        }

        var total = 0.0;
        var error = 0.0;
        var filonPieces = 0;
        var panels = 0;
        var tolerance = 1e-14 * Math.Max(amplitude, 1e-300) * length;
        for (var s = 0; s + 1 < cuts.Count; s++)
        {
            var piece = Piece(Integrand, g, phi, dphi, cuts[s], cuts[s + 1], w, sine, tolerance * (cuts[s + 1] - cuts[s]) / length);
            if (piece.Refusal is { } code) return Refused(code, piece.Message);
            total += piece.Value;
            error += piece.Error;
            panels += piece.Panels;
            if (piece.UsedFilon) filonPieces++;
        }
        // e^(iωφ) with ω < 0 is the conjugate of e^(i|ω|φ): the cosine part is unchanged and the sine part changes sign.
        if (omega < 0 && sine) total = -total;

        var name = sine ? "sin" : "cos";
        var split = points.Count == 0 ? "no stationary points" : $"split at the {Plural(points.Count, "stationary point")}";
        var method = filonPieces == 0
            ? $"{split}; cut at every half oscillation and integrated by adaptive Gauss–Kronrod on {panels} parts"
            : $"{split}; adaptive Gauss–Kronrod on the half oscillations next to each end and the Filon-type rule in u = φ(x) on the rest of {Plural(filonPieces, "piece")}";
        return new(new(total, error, "ordinary", method, null, $"∫ g(x)·{name}(ωφ(x)) dx with ω = {G(omega)}."), stationary);
    }

    private sealed record PieceResult(double Value, double Error, int Panels, bool UsedFilon, string? Refusal, string Message);

    /// <summary>One piece [p, q] on which φ is strictly monotone.</summary>
    private static PieceResult Piece(Func<double, double> integrand, Func<double, double> g, Func<double, double> phi, Func<double, double> dphi,
        double p, double q, double w, bool sine, double tolerance)
    {
        double u0 = phi(p), u1 = phi(q);
        var direction = Math.Sign(u1 - u0);
        var halves = w * Math.Abs(u1 - u0) / Math.PI;
        // The point of [p, q] where φ = level, by bisection on the monotone φ.
        double At(double level)
        {
            double lo = p, hi = q;
            for (var it = 0; it < 200; it++)
            {
                var mid = 0.5 * (lo + hi);
                if (!(mid > lo && mid < hi)) break;
                if ((phi(mid) - level) * direction < 0) lo = mid; else hi = mid;
            }
            return 0.5 * (lo + hi);
        }
        PieceResult Direct(double from, double to, double levelFrom, int count)
        {
            var breaks = new List<double>();
            for (var k = 1; k <= count; k++) breaks.Add(At(levelFrom + (from == p ? 1 : -1) * direction * k * Math.PI / w));
            var r = QuadratureRules.Adaptive(integrand, from, to, relativeTolerance: 1e-13, absoluteTolerance: tolerance, maximumPanels: 40 * (count + 2), breakpoints: breaks);
            if (!double.IsFinite(r.Value)) return new(double.NaN, double.NaN, 0, false, r.Refusal ?? AccelerationCodes.InvalidDomain, r.Message);
            return new(r.Value, r.ErrorEstimate, r.Panels, false, null, "");
        }

        if (halves <= PanelLimit) return Direct(p, q, u0, (int)Math.Floor(halves));

        // Many oscillations: the windows next to both ends directly, the middle in u.
        var left = At(u0 + direction * Window * Math.PI / w);
        var right = At(u1 - direction * Window * Math.PI / w);
        var first = Direct(p, left, u0, Window - 1);
        if (first.Refusal is not null) return first;
        var last = Direct(right, q, u1, Window - 1);
        if (last.Refusal is not null) return last;

        // ∫ g cos(wφ) dx over [left, right] = ∫ h(u) cos(wu) du over the u-range, with h = g/|φ′| at x(u).
        double uLeft = phi(left), uRight = phi(right);
        double lo = Math.Min(uLeft, uRight), hi = Math.Max(uLeft, uRight);
        double H(double u)
        {
            var x = At(u);
            return g(x) / Math.Abs(dphi(x));
        }
        // Panels graded geometrically from both ends, since h varies fastest near a stationary end, then refined until degrees 8 and 12 agree.
        var start = Window * Math.PI / w;
        var edges = new List<double> { lo };
        double a1 = lo, b1 = hi, width = start;
        var tail = new List<double>();
        while (b1 - a1 > 2 * width)
        {
            a1 += width;
            b1 -= width;
            edges.Add(a1);
            tail.Add(b1);
            width *= Math.Sqrt(2);
        }
        tail.Reverse();
        edges.AddRange(tail);
        edges.Add(hi);
        var value = first.Value + last.Value;
        var error = first.Error + last.Error;
        var count = first.Panels + last.Panels;
        var stack = new Stack<(double A, double B, int Depth)>();
        for (var i = edges.Count - 2; i >= 0; i--) stack.Push((edges[i], edges[i + 1], 0));
        var span = hi - lo;
        while (stack.Count > 0)
        {
            var (pa, pb, depth) = stack.Pop();
            var coarse = OscillatoryIntegrals.Rule(H, pa, pb, w, sine, FilonDegree, firstKind: true, out var failure);
            if (failure is not null) return new(double.NaN, double.NaN, 0, true, AccelerationCodes.InvalidDomain, failure);
            var fine = OscillatoryIntegrals.Rule(H, pa, pb, w, sine, FilonCheckDegree, firstKind: true, out failure);
            if (failure is not null) return new(double.NaN, double.NaN, 0, true, AccelerationCodes.InvalidDomain, failure);
            var difference = Math.Abs(fine - coarse);
            var half = 0.5 * (pa + pb);
            // Halving stops where the moment recurrence would lose accuracy (ω times the panel width below 64) or at the depth limit.
            if (difference > tolerance * (pb - pa) / span && depth < 40 && w * (pb - pa) >= 128)
            {
                stack.Push((half, pb, depth + 1));
                stack.Push((pa, half, depth + 1));
                continue;
            }
            value += fine;
            error += difference;
            count++;
        }
        return new(value, error, count, true, null, "");
    }

    /// <summary>
    /// The leading stationary-phase term of one point x₀ of order s with c = φ⁽ˢ⁾(x₀)/s!: near x₀, ∫ e^(iωc t^s) dt over the whole line is
    /// 2Γ(1 + 1/s)(|ω c|)^(−1/s) times e^(±iπ/(2s)) for even s or cos(π/(2s)) for odd s, and over a half line Γ(1 + 1/s)(|ω c|)^(−1/s) e^(±iπ/(2s)).
    /// </summary>
    /// <param name="side">0 for an interior point, +1 when the interval lies to the right of x₀ (x₀ = a), −1 when to the left (x₀ = b).</param>
    private static double Leading(double g0, double phi0, double derivative, int s, int side, double omega, bool sine)
    {
        var w = Math.Abs(omega);
        if (w == 0) return double.NaN;
        var factorial = 1.0;
        for (var k = 2; k <= s; k++) factorial *= k;
        var c = derivative / factorial;
        if (side == -1 && s % 2 == 1) c = -c;
        var magnitude = RealSpecialFunctions.Gamma(1 + 1.0 / s) * Math.Pow(w * Math.Abs(c), -1.0 / s);
        var angle = Math.Sign(c) * Math.PI / (2 * s);
        Complex local = side != 0
            ? Complex.FromPolarCoordinates(magnitude, angle)
            : s % 2 == 0 ? Complex.FromPolarCoordinates(2 * magnitude, angle) : new Complex(2 * magnitude * Math.Cos(Math.PI / (2 * s)), 0);
        var term = g0 * Complex.Exp(new Complex(0, w * phi0)) * local;
        return sine ? (omega < 0 ? -term.Imaginary : term.Imaginary) : term.Real;
    }

    private static double Bisect(Func<double, double> f, double lo, double hi)
    {
        var flo = f(lo);
        for (var it = 0; it < 200; it++)
        {
            var mid = 0.5 * (lo + hi);
            if (!(mid > lo && mid < hi)) break;
            var fm = f(mid);
            if (fm == 0) return mid;
            if (Math.Sign(fm) == Math.Sign(flo)) { lo = mid; flo = fm; } else hi = mid;
        }
        return 0.5 * (lo + hi);
    }

    private static GeneralPhaseResult Refused(string code, string message) => new(new(double.NaN, double.NaN, "ordinary", "", code, message), []);

    private static string Plural(int n, string word) => n == 1 ? $"1 {word}" : $"{n.ToString(CultureInfo.InvariantCulture)} {word}s";

    private static string G(double value) => value.ToString("G6", CultureInfo.InvariantCulture);
}
