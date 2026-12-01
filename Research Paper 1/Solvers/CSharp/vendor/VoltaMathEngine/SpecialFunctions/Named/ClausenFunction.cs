using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.SpecialFunctions.Named;

/// <summary>
/// The Clausen function Cl₂(θ) = −∫ from 0 to θ of ln|2 sin(t/2)| dt = Im Li₂(e^(iθ)) for real θ: odd, with period 2π, Cl₂(0) = Cl₂(π) = 0.
/// Evaluation for real θ: θ is reduced to [−π, π] with a two-part 2π, and then Cl₂(θ) = θ(1 − ln|θ|) + Σ_{n≥1} ζ(2n) θ (θ/2π)^(2n)/(n(2n+1)), which converges for |θ| &lt; 2π
/// and has ratio at most 1/4 on the reduced range.
/// For a non-real z the same function continues analytically as Cl₂(z) = (Li₂(e^(iz)) − Li₂(e^(−iz)))/(2i), with Li₂ from <see cref="Polylogarithm"/>. On the lines
/// Re z = 2πk the continuation has a cut (the function θ ln θ has a branch point at each real multiple of 2π), so a side is required there: above means the limit from Re z &gt; 2πk.
/// </summary>
public static class ClausenFunction
{
    private const double TwoPiHigh = 6.283185307179586;
    private const double TwoPiLow = 2.4492935982947064e-16;

    private const string Convention = "Convention: Cl2(theta) = -integral from 0 to theta of ln|2 sin(t/2)| dt = Im Li2(e^(i theta)) for real theta; odd, period 2 pi. For non-real z, Cl2(z) = (Li2(e^(iz)) - Li2(e^(-iz)))/(2i), with a cut on each line Re z = 2 pi k.";

    private static readonly double[] ZetaEven = BuildZetaEven();

    private static double[] BuildZetaEven()
    {
        // The closed forms for n <= 6; larger n by direct summation, whose tail is below 1e-23.
        var table = new double[80];
        table[1] = Math.PI * Math.PI / 6;
        table[2] = Math.Pow(Math.PI, 4) / 90;
        table[3] = Math.Pow(Math.PI, 6) / 945;
        table[4] = Math.Pow(Math.PI, 8) / 9450;
        table[5] = Math.Pow(Math.PI, 10) / 93555;
        table[6] = 691 * Math.Pow(Math.PI, 12) / 638512875;
        for (var n = 7; n < table.Length; n++)
        {
            double sum = 0;
            for (var k = 40; k >= 1; k--) sum += Math.Pow(k, -2.0 * n);
            table[n] = sum;
        }
        return table;
    }

    /// <summary>Cl₂(θ) for real θ.</summary>
    public static NamedValue Cl2(double theta)
    {
        if (!double.IsFinite(theta)) return NamedValue.Refuse("domain:outside-supported", "The argument must be finite.");
        if (Math.Abs(theta) > 1e12) return NamedValue.Refuse("resource-limited", "The argument must satisfy |theta| <= 1e12 so that the period can be removed exactly.");
        var k = Math.Round(theta / TwoPiHigh);
        var r = Math.FusedMultiplyAdd(-k, TwoPiHigh, theta) - k * TwoPiLow;
        if (r == 0 || Math.Abs(Math.Abs(r) - Math.PI) < 1e-15) return NamedValue.Ok(0, ApproximationStatus.Exact, Convention, "Cl2 vanishes at every multiple of pi.");
        var sign = Math.Sign(r);
        var x = Math.Abs(r);
        var ratio = x / TwoPiHigh;
        var ratio2 = ratio * ratio;
        var power = ratio2;
        var sum = 0.0;
        for (var n = 1; n < ZetaEven.Length; n++)
        {
            var term = ZetaEven[n] * power / (n * (2.0 * n + 1));
            sum += term;
            if (term < 1e-19 * Math.Abs(sum) && n > 3) break;
            power *= ratio2;
        }
        var value = sign * x * (1 - Math.Log(x) + sum);
        return NamedValue.Ok(value, ApproximationStatus.Numerical, Convention, ApproximationStatuses.StatusLine(ApproximationStatus.Numerical), "Method: Bernoulli series about theta = 0 after reducing theta to [-pi, pi].");
    }

    /// <summary>Cl₂(z) for a complex z. A real z uses the real series; a z on a line Re z = 2πk needs <paramref name="side"/>.</summary>
    public static NamedValue Cl2(Complex z, CutSide side = CutSide.None)
    {
        if (!double.IsFinite(z.Real) || !double.IsFinite(z.Imaginary)) return NamedValue.Refuse("domain:outside-supported", "The argument must be finite.");
        if (z.Imaginary == 0) return Cl2(z.Real);
        if (Math.Abs(z.Real) > 1e12) return NamedValue.Refuse("resource-limited", "The argument must satisfy |Re z| <= 1e12.");
        var k = Math.Round(z.Real / TwoPiHigh);
        var x = Math.FusedMultiplyAdd(-k, TwoPiHigh, z.Real) - k * TwoPiLow;
        var reduced = new Complex(x, z.Imaginary);
        var onLine = x == 0;
        if (onLine && side == CutSide.None)
            return NamedValue.Refuse("ambiguous:branch-cut-side", "Cl2(z) has a cut on the line Re z = 2 pi k; give the side, above (limit from Re z > 2 pi k) or below.");
        var upper = Complex.Exp(Complex.ImaginaryOne * reduced);
        var lower = Complex.Exp(-Complex.ImaginaryOne * reduced);
        // Re z -> 0+ puts Im e^(iz) above the real axis and Im e^(-iz) below it.
        var upperSide = side == CutSide.Above ? CutSide.Above : CutSide.Below;
        var lowerSide = side == CutSide.Above ? CutSide.Below : CutSide.Above;
        var a = Polylogarithm.Li(2, upper, onLine && upper.Real > 1 ? upperSide : CutSide.None);
        if (a.IsRefusal) return a;
        var b = Polylogarithm.Li(2, lower, onLine && lower.Real > 1 ? lowerSide : CutSide.None);
        if (b.IsRefusal) return b;
        var value = (a.Value - b.Value) / new Complex(0, 2);
        var notes = new List<string> { Convention, ApproximationStatuses.StatusLine(ApproximationStatus.Numerical), "Method: Cl2(z) = (Li2(e^(iz)) - Li2(e^(-iz)))/(2i) from the polylogarithm." };
        if (onLine) notes.Add($"Side: limit from {(side == CutSide.Above ? "above (Re z -> 2 pi k from the right)" : "below (Re z -> 2 pi k from the left)")}.");
        return NamedValue.Ok(value, ApproximationStatus.Numerical, [.. notes]);
    }
}
