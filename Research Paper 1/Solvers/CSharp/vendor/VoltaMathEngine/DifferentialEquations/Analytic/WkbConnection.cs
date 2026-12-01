using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.SpecialFunctions;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

/// <summary>
/// The leading-order connection of the WKB solutions across one simple turning point of ε² y″ = Q y. The solution that decays into the classically
/// forbidden side connects to 2|Q|^(−1/4) cos((1/ε)∫|Q|^(1/2) − π/4) on the allowed side. The result is structured data plus a numerical view of the connected
/// form for comparison, and Langer's uniform Airy-type form, which stays finite through the turning point where the connected form does not.
/// </summary>
internal sealed record WkbConnectionResult(
    WkbTurningPoint Point,
    double Location,
    bool AllowedOnLeft,
    AConst OscillatoryAmplitudeFactor,
    AConst PhaseShift,
    AmpStatus Status,
    string? Refusal,
    IReadOnlyList<string> Derivation)
{
    internal PerturbationDisposition Disposition => Refusal is null ? PerturbationDisposition.Accepted : PerturbationDisposition.Unsupported;

    internal static WkbConnectionResult Refuse(string reason, WkbTurningPoint? point = null) =>
        new(point ?? new(Rational.Zero, Rational.Zero, false, 0), 0, false, AConst.Zero, AConst.Zero, AmpStatus.Formal, reason, []);

    /// <summary>
    /// The connected leading-order solution for the polynomial Q at x, normalised so that the forbidden-side branch is |Q|^(−1/4) exp(−(1/ε)∫ from the turning point).
    /// A numerical view of the formal connection formula.
    /// </summary>
    internal double Evaluate(RPoly q, double epsilon, double x)
    {
        var amplitude = Math.Pow(Math.Abs(WkbNumerics.Polynomial(q, x)), -0.25);
        var phase = WkbConnection.PhaseIntegral(q, Location, x) / epsilon;
        var onAllowedSide = AllowedOnLeft ? x < Location : x > Location;
        if (!onAllowedSide) return amplitude * Math.Exp(-phase);
        return 2 * amplitude * Math.Cos(phase - Math.PI / 4);
    }

    /// <summary>
    /// Langer's uniform leading-order solution 2√π (ξ/Q)^(1/4) Ai(ξ), with ξ = ±((3/2)(1/ε)∫|Q|^(1/2))^(2/3), positive on the forbidden side. Away from the turning
    /// point it reduces to <see cref="Evaluate"/> on both sides, and at the turning point (ξ/Q)^(1/4) has the limit (ε|Q′(x₀)|)^(−1/6). For a linear Q it is an
    /// exact solution of ε² y″ = Q y; otherwise its error is O(ε) uniformly, including at the turning point. NaN when ξ is outside the Airy-function range.
    /// </summary>
    internal double EvaluateUniform(RPoly q, double epsilon, double x)
    {
        var onAllowedSide = AllowedOnLeft ? x < Location : x > Location;
        var xi = Math.Pow(1.5 * WkbConnection.PhaseIntegral(q, Location, x) / epsilon, 2.0 / 3.0);
        var qValue = Math.Abs(WkbNumerics.Polynomial(q, x));
        var slope = Math.Abs(WkbNumerics.Polynomial(q.Derivative(), Location));
        // (ξ/Q)^(1/4) loses its digits as both vanish; within a relative distance of 1e-6 of the turning point its limit is used.
        var ratio = Math.Abs(x - Location) <= 1e-6 * Math.Max(1, Math.Abs(Location)) ? Math.Pow(epsilon * slope, -2.0 / 3.0) : xi / qValue;
        var airy = RealSpecialFunctions.AiryAi(onAllowedSide ? -xi : xi);
        return 2 * Math.Sqrt(Math.PI) * Math.Pow(ratio, 0.25) * airy;
    }
}

internal static class WkbConnection
{
    /// <summary>
    /// The connection data at the single simple turning point of Q in [left, right]. A turning point of higher order, coalescing zeros, no zero, or more than
    /// one zero are refused: each needs a different treatment than the single-zero connection.
    /// </summary>
    internal static WkbConnectionResult AtSimpleTurningPoint(RPoly q, Rational left, Rational right)
    {
        if (!(left < right)) return WkbConnectionResult.Refuse("unsupported:empty-interval");
        if (q.IsZero) return WkbConnectionResult.Refuse("unsupported:potential-is-zero");
        var points = WkbApproximation.LocateTurningPoints(q, left, right);
        if (points.Count == 0) return WkbConnectionResult.Refuse("unsupported:no-turning-point-in-interval");
        if (points.Any(p => !p.Simple)) return WkbConnectionResult.Refuse("unsupported:higher-order-or-coalescing-turning-point", points.First(p => !p.Simple));
        if (points.Count > 1) return WkbConnectionResult.Refuse("unsupported:more-than-one-turning-point-in-interval", points[0]);
        var point = points[0];
        var (low, high) = point.Low == point.High ? (point.Low, point.High) : PerturbationRoots.Refine(q, (point.Low, point.High), new Rational(1, 1_000_000_000_000_000L));
        var refined = point with { Low = low, High = high };
        var derivation = new List<string>
        {
            "simple zero of Q (zero of the square-free part, none of a repeated factor)",
            point.DerivativeSign > 0
                ? "Q' > 0 at the zero: classically allowed region on the left, forbidden on the right"
                : "Q' < 0 at the zero: classically allowed region on the right, forbidden on the left",
            "decaying forbidden-side solution connects to 2|Q|^(-1/4) cos(phase - pi/4)",
            "uniform form 2 sqrt(pi) (xi/Q)^(1/4) Ai(xi) through the turning point",
        };
        return new(refined, refined.Location, point.DerivativeSign > 0, AConst.Of(2), AConst.Pi.Scale(new Rational(-1, 4)), AmpStatus.Formal, null, derivation);
    }

    /// <summary>
    /// ∫ from the turning point to x of |Q|^(1/2), as a nonnegative number. The substitution x = x0 ± u² removes the square-root singularity at the zero,
    /// leaving the smooth integrand 2u|Q(x0 ± u²)|^(1/2).
    /// </summary>
    internal static double PhaseIntegral(RPoly q, double turning, double x)
    {
        var distance = Math.Abs(x - turning);
        if (distance == 0) return 0;
        var sigma = x > turning ? 1.0 : -1.0;
        var top = Math.Sqrt(distance);
        var integral = WkbNumerics.Integrate(u => new Complex(2 * u * Math.Sqrt(Math.Abs(WkbNumerics.Polynomial(q, turning + sigma * u * u))), 0), 0, top, 96);
        return integral.Real;
    }
}

/// <summary>The Bohr–Sommerfeld level of a single quadratic well for −ε² y″ + V y = E y, as an expansion of E in ε.</summary>
internal sealed record WkbQuantizationResult(
    int Level,
    Rational MinimumPotential,
    AConst EnergyPerEpsilon,
    AsymptoticExpansion? Energy,
    AmpStatus Status,
    string? Refusal,
    IReadOnlyList<string> Derivation)
{
    internal PerturbationDisposition Disposition => Refusal is null ? PerturbationDisposition.Accepted : PerturbationDisposition.Unsupported;

    internal static WkbQuantizationResult Refuse(string reason) => new(0, Rational.Zero, AConst.Zero, null, AmpStatus.Formal, reason, []);
}

internal static class WkbQuantization
{
    internal const int MaximumLevel = 1_000_000;
    private const string Direction = "epsilon->0+ (x = 1/epsilon)";

    /// <summary>
    /// Bohr–Sommerfeld quantization ∮ p dx = 2πε(n + ½) with p² = E − V for V = αx² + βx + γ, α > 0. The enclosed area of {p² + V &lt; E} is π(E − V_min)/√α, an
    /// exact closed form, so the condition is linear in E and the level is exact: E_n = V_min + (2n + 1)ε√α. The ½ is the phase π/4 contributed by each of the
    /// two simple turning points of the connection formula.
    /// </summary>
    internal static WkbQuantizationResult QuadraticWell(Rational alpha, Rational beta, Rational gamma, int level)
    {
        if (level < 0 || level > MaximumLevel) return WkbQuantizationResult.Refuse("unsupported:level-outside-cap");
        if (alpha <= Rational.Zero) return WkbQuantizationResult.Refuse("unsupported:not-a-single-well:leading-coefficient-not-positive");
        var minimum = gamma - beta * beta / (new Rational(4, 1) * alpha);
        var sqrtAlpha = AConst.Of(alpha).Power(new Rational(1, 2));
        if (sqrtAlpha is null) return WkbQuantizationResult.Refuse("unsupported:square-root-of-leading-coefficient");
        // Area per unit of (E - V_min) is pi / sqrt(alpha); the condition area = 2 pi eps (n + 1/2) gives E - V_min = eps (2n + 1) pi / (area coefficient).
        var areaCoefficient = AConst.Pi.Multiply(sqrtAlpha.Reciprocal()!);
        var perEpsilon = AConst.Pi.Scale(new Rational(2 * level + 1, 1)).Multiply(areaCoefficient.Reciprocal()!);
        var energy = AsymptoticExpansion.Create(
            [(AScale.One, AConst.Of(minimum)), (new AScale(new Rational(-1, 1), 0), perEpsilon)],
            new AScale(new Rational(-2, 1), 0), RemainderStatus.Formal, Direction, "Bohr-Sommerfeld level");
        var derivation = new List<string>
        {
            "area of {p^2 + V < E} is pi (E - V_min) / sqrt(alpha)",
            "quantization: area = 2 pi eps (n + 1/2), linear in E",
        };
        return new(level, minimum, perEpsilon, energy, AmpStatus.Formal, null, derivation);
    }
}
